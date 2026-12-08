//! Fast5 reader for Oxford Nanopore data.
//!
//! Fast5 files are HDF5 containers that can hold basecalled FASTQ data
//! in groups like `/Analyses/Basecall_1D_*/BaseCalled_template/Fastq`.
//!
//! This module requires the `fast5` or `nanopore` feature to be enabled
//! at compile time, which pulls in the HDF5 C library dependency.

#[cfg(feature = "hdf5")]
use anyhow::{bail, Result};
#[cfg(feature = "hdf5")]
use hdf5::types::{VarLenAscii, VarLenUnicode};
#[cfg(feature = "hdf5")]
use hdf5::File as H5File;
#[cfg(feature = "hdf5")]
use std::path::Path;

#[cfg(feature = "hdf5")]
use super::Sequence;

#[cfg(feature = "hdf5")]
pub struct Fast5Reader {
    sequences: std::vec::IntoIter<Sequence>,
}

#[cfg(feature = "hdf5")]
impl Fast5Reader {
    pub fn open(path: &Path) -> Result<Self> {
        let file = H5File::open(path)?;
        let mut sequences = Vec::new();

        // Try multi-read Fast5 format first
        if let Ok(group) = file.group("/") {
            for read_name in group.member_names()? {
                if !read_name.starts_with("read_") {
                    continue;
                }

                // Look for basecalled FASTQ data
                let analyses_path = format!("{}/Analyses", read_name);
                if let Ok(analyses) = file.group(&analyses_path) {
                    if let Some(seq) =
                        extract_basecall_from_analyses(&file, &analyses_path, &analyses)?
                    {
                        sequences.push(seq);
                    }
                }
            }
        }

        // Try single-read Fast5 format
        if sequences.is_empty() {
            if let Ok(analyses) = file.group("/Analyses") {
                if let Some(seq) = extract_basecall_from_analyses(&file, "/Analyses", &analyses)? {
                    sequences.push(seq);
                }
            }
        }

        if sequences.is_empty() {
            bail!(
                "No basecalled sequences found in Fast5 file: {}. \
                 Ensure the file contains basecalled data (not raw signal only).",
                path.display()
            );
        }

        Ok(Fast5Reader {
            sequences: sequences.into_iter(),
        })
    }

    pub fn next_sequence(&mut self) -> Result<Option<Sequence>> {
        Ok(self.sequences.next())
    }
}

/// Extract basecalled FASTQ from an Analyses group.
/// Tries common basecaller output paths.
#[cfg(feature = "hdf5")]
fn extract_basecall_from_analyses(
    file: &H5File,
    analyses_path: &str,
    analyses: &hdf5::Group,
) -> Result<Option<Sequence>> {
    let mut basecall_groups: Vec<String> = analyses
        .member_names()?
        .into_iter()
        .filter(|n| n.starts_with("Basecall_1D"))
        .collect();

    // Basecallers zero-pad the suffix (`Basecall_1D_000`, `Basecall_1D_001`, ...),
    // so a lexical sort puts the newest basecall last.
    basecall_groups.sort();

    for bc_name in basecall_groups.iter().rev() {
        let fastq_path = format!("{}/{}/BaseCalled_template/Fastq", analyses_path, bc_name);

        if let Ok(dataset) = file.dataset(&fastq_path) {
            if let Some(seq) = read_fastq_dataset(&dataset) {
                return Ok(Some(seq));
            }
        }
    }

    Ok(None)
}

/// Read the scalar `Fastq` string dataset of one basecall group.
///
/// HDF5 will not convert between its ASCII and UTF-8 string types, so the read
/// has to ask for the flavor the file actually holds. Basecallers disagree on
/// that, so try the UTF-8 flavor first and fall back to ASCII. Asking for
/// UTF-8 alone made every file written with ASCII strings look like it had no
/// basecalls at all.
#[cfg(feature = "hdf5")]
fn read_fastq_dataset(dataset: &hdf5::Dataset) -> Option<Sequence> {
    if let Ok(text) = dataset.read_scalar::<VarLenUnicode>() {
        return parse_fastq_string(text.as_str());
    }
    let text = dataset.read_scalar::<VarLenAscii>().ok()?;
    parse_fastq_string(text.as_str())
}

/// Parse a FASTQ-formatted string into a Sequence.
#[cfg(feature = "hdf5")]
fn parse_fastq_string(fastq: &str) -> Option<Sequence> {
    let mut lines = fastq.lines();
    let header = lines.next()?;
    if !header.starts_with('@') {
        return None;
    }
    let sequence = lines.next()?;
    let _separator = lines.next()?;
    let quality = lines.next()?;

    Some(Sequence {
        header: header.to_string(),
        sequence: sequence.trim().as_bytes().to_vec(),
        quality: quality.trim().as_bytes().to_vec(),
        filtered: header.contains(":Y:"),
    })
}

#[cfg(all(test, feature = "hdf5"))]
mod tests {
    use super::*;
    use std::path::PathBuf;
    use std::str::FromStr;

    /// A scratch file unique to one test, removed when it goes out of scope so
    /// a failing assertion does not leave it behind.
    struct TempFast5(PathBuf);

    impl TempFast5 {
        fn new(name: &str) -> Self {
            TempFast5(std::env::temp_dir().join(format!(
                "rastqc_fast5_{}_{}.fast5",
                std::process::id(),
                name
            )))
        }
    }

    impl Drop for TempFast5 {
        fn drop(&mut self) {
            let _ = std::fs::remove_file(&self.0);
        }
    }

    const BASECALL: &str = "Analyses/Basecall_1D_000/BaseCalled_template";

    /// Store `fastq` as the scalar `Fastq` dataset of `group_path`, creating
    /// every group on the way, the way a basecaller lays out a Fast5 file.
    fn write_fastq(file: &H5File, group_path: &str, fastq: &str) {
        let group = file.create_group(group_path).unwrap();
        let dataset = group
            .new_dataset::<VarLenUnicode>()
            .shape(())
            .create("Fastq")
            .unwrap();
        dataset
            .write_scalar(&VarLenUnicode::from_str(fastq).unwrap())
            .unwrap();
    }

    fn read_all(path: &Path) -> Vec<Sequence> {
        let mut reader = Fast5Reader::open(path).unwrap();
        let mut reads = Vec::new();
        while let Some(read) = reader.next_sequence().unwrap() {
            reads.push(read);
        }
        reads
    }

    #[test]
    fn multi_read_file_yields_every_read_then_none() {
        let tmp = TempFast5::new("multi");
        {
            let file = H5File::create(&tmp.0).unwrap();
            write_fastq(
                &file,
                &format!("read_aaa/{BASECALL}"),
                "@aaa runid=1\nACGT\n+\nIIII\n",
            );
            write_fastq(
                &file,
                &format!("read_bbb/{BASECALL}"),
                "@bbb runid=1\nTTGCA\n+\n!!!!!\n",
            );
        }

        let mut reads = read_all(&tmp.0);
        reads.sort_by(|a, b| a.header.cmp(&b.header));
        assert_eq!(reads.len(), 2);
        assert_eq!(reads[0].header, "@aaa runid=1");
        assert_eq!(reads[0].sequence, b"ACGT");
        assert_eq!(reads[0].quality, b"IIII");
        assert_eq!(reads[1].header, "@bbb runid=1");
        assert_eq!(reads[1].sequence, b"TTGCA");
        assert_eq!(reads[1].quality, b"!!!!!");
        assert!(reads.iter().all(|r| !r.filtered));
    }

    #[test]
    fn exhausted_reader_keeps_returning_none() {
        let tmp = TempFast5::new("exhausted");
        {
            let file = H5File::create(&tmp.0).unwrap();
            write_fastq(&file, &format!("read_a/{BASECALL}"), "@a\nACGT\n+\nIIII\n");
        }
        let mut reader = Fast5Reader::open(&tmp.0).unwrap();
        assert!(reader.next_sequence().unwrap().is_some());
        assert!(reader.next_sequence().unwrap().is_none());
        assert!(reader.next_sequence().unwrap().is_none());
    }

    #[test]
    fn single_read_layout_is_read_from_the_root_analyses_group() {
        let tmp = TempFast5::new("single");
        {
            let file = H5File::create(&tmp.0).unwrap();
            write_fastq(&file, BASECALL, "@only\nGGCC\n+\nIIII\n");
        }
        let reads = read_all(&tmp.0);
        assert_eq!(reads.len(), 1);
        assert_eq!(reads[0].header, "@only");
        assert_eq!(reads[0].sequence, b"GGCC");
    }

    #[test]
    fn latest_basecall_group_wins() {
        let tmp = TempFast5::new("latest");
        {
            let file = H5File::create(&tmp.0).unwrap();
            let read = "read_a/Analyses";
            write_fastq(
                &file,
                &format!("{read}/Basecall_1D_000/BaseCalled_template"),
                "@old\nAAAA\n+\nIIII\n",
            );
            write_fastq(
                &file,
                &format!("{read}/Basecall_1D_001/BaseCalled_template"),
                "@new\nCCCC\n+\nIIII\n",
            );
        }
        let reads = read_all(&tmp.0);
        assert_eq!(reads.len(), 1);
        assert_eq!(reads[0].header, "@new");
    }

    #[test]
    fn illumina_style_filter_flag_in_the_header_marks_the_read_filtered() {
        let tmp = TempFast5::new("filtered");
        {
            let file = H5File::create(&tmp.0).unwrap();
            write_fastq(
                &file,
                &format!("read_a/{BASECALL}"),
                "@r 1:Y:0:ACGT\nACGT\n+\nIIII\n",
            );
        }
        assert!(read_all(&tmp.0)[0].filtered);
    }

    /// Basecallers do not agree on the string flavor of the `Fastq` dataset,
    /// so both the UTF-8 and the ASCII variable-length encodings must read.
    #[test]
    fn variable_length_ascii_fastq_dataset_is_readable() {
        let tmp = TempFast5::new("ascii");
        {
            let file = H5File::create(&tmp.0).unwrap();
            let group = file.create_group(&format!("read_a/{BASECALL}")).unwrap();
            let dataset = group
                .new_dataset::<VarLenAscii>()
                .shape(())
                .create("Fastq")
                .unwrap();
            dataset
                .write_scalar(&VarLenAscii::from_ascii("@asc\nACGT\n+\nIIII\n").unwrap())
                .unwrap();
        }
        let reads = read_all(&tmp.0);
        assert_eq!(reads.len(), 1);
        assert_eq!(reads[0].header, "@asc");
        assert_eq!(reads[0].sequence, b"ACGT");
    }

    #[test]
    fn file_with_only_raw_signal_is_a_clear_error() {
        let tmp = TempFast5::new("rawonly");
        {
            let file = H5File::create(&tmp.0).unwrap();
            let raw = file.create_group("read_a/Raw").unwrap();
            raw.new_dataset::<i16>()
                .shape(4)
                .create("Signal")
                .unwrap()
                .write(&[1i16, 2, 3, 4])
                .unwrap();
        }
        let err = Fast5Reader::open(&tmp.0).err().expect("raw-only must fail");
        assert!(
            err.to_string().contains("No basecalled sequences"),
            "unexpected error: {err}"
        );
    }

    #[test]
    fn a_file_that_is_not_hdf5_is_an_error() {
        let tmp = TempFast5::new("notahdf5");
        std::fs::write(&tmp.0, b"definitely not hdf5").unwrap();
        assert!(Fast5Reader::open(&tmp.0).is_err());
    }

    #[test]
    fn parse_fastq_string_requires_four_lines_and_an_at_header() {
        assert!(parse_fastq_string("@a\nACGT\n+\nIIII\n").is_some());
        assert!(parse_fastq_string("@a\nACGT\n+\n").is_none());
        assert!(parse_fastq_string(">a\nACGT\n+\nIIII\n").is_none());
        assert!(parse_fastq_string("").is_none());
    }
}

// Stub when feature is not enabled
#[cfg(not(feature = "hdf5"))]
pub struct Fast5Reader;

#[cfg(not(feature = "hdf5"))]
impl Fast5Reader {
    pub fn open(_path: &std::path::Path) -> anyhow::Result<Self> {
        anyhow::bail!(
            "Fast5 support requires the 'fast5' or 'nanopore' feature. \
             Rebuild with: cargo build --features fast5"
        );
    }

    pub fn next_sequence(&mut self) -> anyhow::Result<Option<super::Sequence>> {
        Ok(None)
    }
}
