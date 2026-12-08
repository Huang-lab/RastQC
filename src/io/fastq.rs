use anyhow::{bail, Context, Result};
use bzip2::read::BzDecoder;
use flate2::read::MultiGzDecoder;
use std::io::{self, BufRead, BufReader};
use std::path::Path;

use super::colorspace;
use super::Sequence;

/// Compression of a stream whose name is unknown (e.g. stdin), inferred from
/// leading magic bytes.
#[derive(Clone, Copy)]
enum StreamKind {
    Gzip,
    Bzip2,
    Plain,
}

pub struct FastqReader {
    reader: Box<dyn BufRead>,
    colorspace_detected: Option<bool>,
    /// The line being read, kept across records so its capacity is reused
    /// instead of allocating four fresh `String`s for every record.
    line: String,
    /// Reusable scratch buffer for `read_line_bounded`, shared across all
    /// four per-record line reads so its capacity survives across calls.
    line_scratch: Vec<u8>,
}

impl FastqReader {
    fn new(reader: Box<dyn BufRead>) -> Self {
        FastqReader {
            reader,
            colorspace_detected: None,
            line: String::with_capacity(512),
            line_scratch: Vec::new(),
        }
    }

    /// Open a FASTQ file (optionally compressed with gzip or bzip2).
    pub fn open(path: &Path) -> Result<Self> {
        let reader = super::open_decompressed(path)?;

        Ok(Self::new(Box::new(BufReader::with_capacity(
            1024 * 1024,
            reader,
        ))))
    }

    /// Create a reader from stdin.
    ///
    /// stdin carries no filename to infer compression from, so we sniff the
    /// leading magic bytes and transparently decompress gzip (including
    /// multi-member pigz/bgzip streams) and bzip2 input — making
    /// `zcat foo.fastq.gz | rastqc -` and `rastqc - < foo.fastq.gz` behave like
    /// passing the file directly. Falls back to raw bytes otherwise.
    pub fn from_stdin() -> Self {
        let mut buf = BufReader::with_capacity(1024 * 1024, io::stdin());

        // Peek (don't consume): BufReader::fill_buf exposes buffered bytes that
        // the subsequent reads — including the decoder's — still see.
        let kind = match buf.fill_buf() {
            Ok([0x1f, 0x8b, ..]) => StreamKind::Gzip,
            Ok([b'B', b'Z', b'h', ..]) => StreamKind::Bzip2,
            _ => StreamKind::Plain,
        };

        let reader: Box<dyn BufRead> = match kind {
            StreamKind::Gzip => Box::new(BufReader::with_capacity(
                1024 * 1024,
                MultiGzDecoder::new(buf),
            )),
            StreamKind::Bzip2 => {
                Box::new(BufReader::with_capacity(1024 * 1024, BzDecoder::new(buf)))
            }
            StreamKind::Plain => Box::new(buf),
        };

        Self::new(reader)
    }

    /// Read the next line into `self.line`, returning the bytes read (0 at
    /// end of input).
    ///
    /// A compressed stream that ends early is not an error: this prints
    /// `truncated_warning` and returns `Ok(None)`, so the caller can stop and
    /// keep the records read so far.
    fn read_line(
        &mut self,
        truncated_warning: &str,
        error_context: &'static str,
    ) -> Result<Option<usize>> {
        self.line.clear();
        match super::read_line_bounded(&mut *self.reader, &mut self.line, &mut self.line_scratch) {
            Ok(n) => Ok(Some(n)),
            Err(e) if super::is_truncated_stream(&e) => {
                eprintln!("{truncated_warning}");
                Ok(None)
            }
            Err(e) => Err(e).context(error_context),
        }
    }

    pub fn next_sequence(&mut self) -> Result<Option<Sequence>> {
        // Read header line (starts with @), skipping blank lines
        loop {
            match self.read_line(
                "Warning: Unexpected end of compressed file. Processing remaining data.",
                "Error reading FASTQ header",
            )? {
                None | Some(0) => return Ok(None),
                Some(_) => {}
            }
            let trimmed = self.line.trim();
            if trimmed.is_empty() {
                continue;
            }
            if !trimmed.starts_with('@') {
                bail!("Expected FASTQ header starting with '@', got: {}", trimmed);
            }
            break;
        }

        let header = self.line.trim().to_string();
        let filtered = header.contains(":Y:");

        // Read sequence line
        if self
            .read_line(
                "Warning: File truncated during sequence read. Skipping last partial record.",
                "Error reading sequence line",
            )?
            .is_none()
        {
            return Ok(None);
        }
        let sequence = self.line.trim().as_bytes().to_vec();

        // Read separator line (+)
        if self
            .read_line(
                "Warning: File truncated during separator read. Skipping last partial record.",
                "Error reading separator line",
            )?
            .is_none()
        {
            return Ok(None);
        }
        if !self.line.trim().starts_with('+') {
            bail!("Expected '+' separator, got: {}", self.line.trim());
        }

        // Read quality line
        if self
            .read_line(
                "Warning: File truncated during quality score read. Skipping last partial record.",
                "Error reading quality line",
            )?
            .is_none()
        {
            return Ok(None);
        }
        let quality = self.line.trim().as_bytes().to_vec();

        // Auto-detect colorspace on first sequence
        if self.colorspace_detected.is_none() {
            self.colorspace_detected = Some(colorspace::is_colorspace(&sequence));
        }

        // Decode colorspace if detected
        let sequence = if self.colorspace_detected == Some(true) {
            colorspace::decode_colorspace(&sequence).unwrap_or(sequence)
        } else {
            sequence
        };

        // SOLiD colorspace quality lines carry one score per color call, not
        // per output base — the decoded sequence (primer base + N decoded
        // bases) is always exactly one longer than its N-length quality
        // line by design, not a malformed record.
        if self.colorspace_detected != Some(true) && sequence.len() != quality.len() {
            bail!(
                "Malformed FASTQ record '{}': sequence length ({}) does not match quality length ({})",
                header,
                sequence.len(),
                quality.len()
            );
        }

        Ok(Some(Sequence {
            header,
            sequence,
            quality,
            filtered,
        }))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    fn reader_for(data: &str) -> FastqReader {
        FastqReader::new(Box::new(BufReader::new(Cursor::new(
            data.as_bytes().to_vec(),
        ))))
    }

    #[test]
    fn well_formed_record_parses() {
        let mut r = reader_for("@read1\nACGT\n+\nIIII\n");
        let seq = r.next_sequence().unwrap().unwrap();
        assert_eq!(seq.sequence, b"ACGT");
        assert_eq!(seq.quality, b"IIII");
    }

    #[test]
    fn colorspace_record_with_one_shorter_quality_is_accepted() {
        // SOLiD colorspace: sequence is primer base + N color digits, and
        // decode_colorspace preserves that length (primer + N decoded
        // bases). The quality line carries one score per color call, so a
        // legitimate colorspace record's quality is always exactly one
        // shorter than its decoded sequence — not a malformed record.
        let mut r = reader_for("@read1\nA0000\n+\nIIII\n");
        let seq = r.next_sequence().unwrap().unwrap();
        assert_eq!(seq.sequence, b"AAAAA");
        assert_eq!(seq.quality, b"IIII");
    }

    #[test]
    fn mismatched_sequence_and_quality_length_is_rejected() {
        let mut r = reader_for("@read1\nACGT\n+\nIII\n");
        let err = r.next_sequence().unwrap_err();
        assert!(err.to_string().contains("does not match"));
    }

    /// A gzip stream cut short (an interrupted download) is not an error: the
    /// reads decoded before the cut are still analyzed, whichever part of a
    /// record the cut lands in.
    #[test]
    fn truncated_gzip_stream_yields_the_records_before_the_cut() {
        const TOTAL: usize = 5000;
        let bytes = crate::io::test_support::truncated_gzip_fastq(TOTAL);
        let mut r = FastqReader::new(Box::new(BufReader::new(MultiGzDecoder::new(Cursor::new(
            bytes,
        )))));

        let mut count = 0;
        while let Some(seq) = r.next_sequence().expect("truncation must not be an error") {
            assert_eq!(seq.sequence, b"ACGTACGTAC");
            count += 1;
        }
        assert!(
            0 < count && count < TOTAL,
            "expected a proper subset of the {TOTAL} records, got {count}"
        );
    }
}
