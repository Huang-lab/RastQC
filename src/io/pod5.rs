//! POD5 reader for Oxford Nanopore data.
//!
//! POD5 files use Apache Arrow IPC format to store sequencing data.
//! Note: POD5 files primarily contain raw signal data. Basecalled
//! sequences may be included as metadata columns in some configurations.
//!
//! This module requires the `pod5` or `nanopore` feature to be enabled
//! at compile time.

#[cfg(feature = "arrow")]
use anyhow::{bail, Result};
#[cfg(feature = "arrow")]
use arrow::array::{Array, StringArray};
#[cfg(feature = "arrow")]
use arrow::ipc::reader::FileReader;
#[cfg(feature = "arrow")]
use std::fs::File;
#[cfg(feature = "arrow")]
use std::path::Path;

#[cfg(feature = "arrow")]
use super::Sequence;

#[cfg(feature = "arrow")]
pub struct Pod5Reader {
    sequences: std::vec::IntoIter<Sequence>,
}

/// Index of the first column whose lowercased name is one of `names`.
#[cfg(feature = "arrow")]
fn find_column(schema: &arrow::datatypes::Schema, names: &[&str]) -> Option<usize> {
    schema
        .fields()
        .iter()
        .position(|f| names.contains(&f.name().to_lowercase().as_str()))
}

#[cfg(feature = "arrow")]
impl Pod5Reader {
    pub fn open(path: &Path) -> Result<Self> {
        let file = File::open(path)?;
        let reader = FileReader::try_new(file, None)?;

        let mut sequences = Vec::new();

        // POD5 files store data in Arrow record batches.
        // Look for columns containing basecalled sequence and quality data.
        for batch_result in reader {
            let batch = batch_result?;
            let schema = batch.schema();

            let seq_col = find_column(&schema, &["sequence", "basecall", "read_sequence"]);
            let qual_col = find_column(&schema, &["quality", "basecall_quality", "read_quality"]);
            let id_col = find_column(&schema, &["read_id", "id"]);

            let (Some(si), Some(qi)) = (seq_col, qual_col) else {
                continue;
            };
            let string_column = |i: usize| batch.column(i).as_any().downcast_ref::<StringArray>();
            let (Some(seqs), Some(quals)) = (string_column(si), string_column(qi)) else {
                continue;
            };
            let ids = id_col.and_then(string_column);

            for row in 0..seqs.len() {
                if seqs.is_null(row) || quals.is_null(row) {
                    continue;
                }
                let read_id = ids
                    .filter(|a| a.is_valid(row))
                    .map_or("unknown", |a| a.value(row));

                sequences.push(Sequence {
                    header: format!("@{}", read_id),
                    sequence: seqs.value(row).as_bytes().to_vec(),
                    quality: quals.value(row).as_bytes().to_vec(),
                    filtered: false,
                });
            }
        }

        if sequences.is_empty() {
            bail!(
                "No basecalled sequences found in POD5 file: {}. \
                 POD5 files often contain raw signal only. \
                 Use 'dorado basecaller' to produce basecalled FASTQ/BAM first.",
                path.display()
            );
        }

        Ok(Pod5Reader {
            sequences: sequences.into_iter(),
        })
    }

    pub fn next_sequence(&mut self) -> Result<Option<Sequence>> {
        Ok(self.sequences.next())
    }
}

#[cfg(all(test, feature = "arrow"))]
mod tests {
    use super::*;
    use arrow::array::ArrayRef;
    use arrow::datatypes::{DataType, Field, Schema};
    use arrow::ipc::writer::FileWriter;
    use arrow::record_batch::RecordBatch;
    use std::path::PathBuf;
    use std::sync::Arc;

    /// A scratch file unique to one test, removed when it goes out of scope so
    /// a failing assertion does not leave it behind.
    struct TempPod5(PathBuf);

    impl TempPod5 {
        fn new(name: &str) -> Self {
            TempPod5(std::env::temp_dir().join(format!(
                "rastqc_pod5_{}_{}.pod5",
                std::process::id(),
                name
            )))
        }
    }

    impl Drop for TempPod5 {
        fn drop(&mut self) {
            let _ = std::fs::remove_file(&self.0);
        }
    }

    type Column<'a> = (&'a str, Vec<Option<&'a str>>);

    /// Write an Arrow IPC file with one record batch per entry of `batches`,
    /// each holding the given nullable string columns.
    fn write_ipc(path: &Path, batches: Vec<Vec<Column>>) {
        let schema = |columns: &[Column]| {
            Arc::new(Schema::new(
                columns
                    .iter()
                    .map(|(name, _)| Field::new(*name, DataType::Utf8, true))
                    .collect::<Vec<_>>(),
            ))
        };
        let first_schema = schema(&batches[0]);
        let mut writer = FileWriter::try_new(File::create(path).unwrap(), &first_schema).unwrap();
        for columns in batches {
            let arrays: Vec<ArrayRef> = columns
                .iter()
                .map(|(_, values)| Arc::new(StringArray::from(values.clone())) as ArrayRef)
                .collect();
            let batch = RecordBatch::try_new(schema(&columns), arrays).unwrap();
            writer.write(&batch).unwrap();
        }
        writer.finish().unwrap();
    }

    fn read_all(path: &Path) -> Vec<Sequence> {
        let mut reader = Pod5Reader::open(path).unwrap();
        let mut reads = Vec::new();
        while let Some(read) = reader.next_sequence().unwrap() {
            reads.push(read);
        }
        reads
    }

    #[test]
    fn reads_every_row_with_sequence_and_quality_and_skips_null_rows() {
        let tmp = TempPod5::new("rows");
        write_ipc(
            &tmp.0,
            vec![vec![
                ("read_id", vec![Some("r1"), Some("r2"), Some("r3")]),
                ("sequence", vec![Some("ACGT"), None, Some("GGCC")]),
                ("quality", vec![Some("IIII"), Some("IIII"), Some("!!!!")]),
            ]],
        );

        let reads = read_all(&tmp.0);
        assert_eq!(reads.len(), 2, "the null-sequence row must be skipped");
        assert_eq!(reads[0].header, "@r1");
        assert_eq!(reads[0].sequence, b"ACGT");
        assert_eq!(reads[0].quality, b"IIII");
        assert_eq!(reads[1].header, "@r3");
        assert_eq!(reads[1].sequence, b"GGCC");
        assert_eq!(reads[1].quality, b"!!!!");
        assert!(reads.iter().all(|r| !r.filtered));
    }

    #[test]
    fn rows_from_every_record_batch_are_read_in_order() {
        let tmp = TempPod5::new("batches");
        let batch = |id: &'static str| -> Vec<Column<'static>> {
            vec![
                ("read_id", vec![Some(id)]),
                ("sequence", vec![Some("ACGT")]),
                ("quality", vec![Some("IIII")]),
            ]
        };
        write_ipc(&tmp.0, vec![batch("first"), batch("second")]);

        let headers: Vec<String> = read_all(&tmp.0).into_iter().map(|r| r.header).collect();
        assert_eq!(headers, ["@first", "@second"]);
    }

    #[test]
    fn column_names_are_matched_case_insensitively_with_aliases() {
        let tmp = TempPod5::new("aliases");
        write_ipc(
            &tmp.0,
            vec![vec![
                ("ID", vec![Some("x")]),
                ("Read_Sequence", vec![Some("AC")]),
                ("BASECALL_QUALITY", vec![Some("II")]),
            ]],
        );
        let reads = read_all(&tmp.0);
        assert_eq!(reads.len(), 1);
        assert_eq!(reads[0].header, "@x");
        assert_eq!(reads[0].sequence, b"AC");
    }

    #[test]
    fn missing_or_null_read_id_is_reported_as_unknown() {
        let tmp = TempPod5::new("noid");
        write_ipc(
            &tmp.0,
            vec![vec![
                ("sequence", vec![Some("ACGT")]),
                ("quality", vec![Some("IIII")]),
            ]],
        );
        assert_eq!(read_all(&tmp.0)[0].header, "@unknown");

        let tmp = TempPod5::new("nullid");
        write_ipc(
            &tmp.0,
            vec![vec![
                ("read_id", vec![None]),
                ("sequence", vec![Some("ACGT")]),
                ("quality", vec![Some("IIII")]),
            ]],
        );
        assert_eq!(read_all(&tmp.0)[0].header, "@unknown");
    }

    #[test]
    fn exhausted_reader_keeps_returning_none() {
        let tmp = TempPod5::new("exhausted");
        write_ipc(
            &tmp.0,
            vec![vec![
                ("sequence", vec![Some("ACGT")]),
                ("quality", vec![Some("IIII")]),
            ]],
        );
        let mut reader = Pod5Reader::open(&tmp.0).unwrap();
        assert!(reader.next_sequence().unwrap().is_some());
        assert!(reader.next_sequence().unwrap().is_none());
        assert!(reader.next_sequence().unwrap().is_none());
    }

    #[test]
    fn file_without_sequence_columns_is_a_clear_error() {
        let tmp = TempPod5::new("signalonly");
        write_ipc(&tmp.0, vec![vec![("read_id", vec![Some("r1")])]]);
        let err = Pod5Reader::open(&tmp.0).err().expect("must fail");
        assert!(
            err.to_string().contains("No basecalled sequences"),
            "unexpected error: {err}"
        );
    }

    #[test]
    fn a_file_that_is_not_arrow_is_an_error() {
        let tmp = TempPod5::new("notarrow");
        std::fs::write(&tmp.0, b"definitely not arrow").unwrap();
        assert!(Pod5Reader::open(&tmp.0).is_err());
    }
}

// Stub when feature is not enabled
#[cfg(not(feature = "arrow"))]
pub struct Pod5Reader;

#[cfg(not(feature = "arrow"))]
impl Pod5Reader {
    pub fn open(_path: &std::path::Path) -> anyhow::Result<Self> {
        anyhow::bail!(
            "POD5 support requires the 'pod5' or 'nanopore' feature. \
             Rebuild with: cargo build --features pod5"
        );
    }

    pub fn next_sequence(&mut self) -> anyhow::Result<Option<super::Sequence>> {
        Ok(None)
    }
}
