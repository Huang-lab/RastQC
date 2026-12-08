use std::fs;
use std::net::TcpStream;
use std::path::PathBuf;
use std::process::Command;
use std::time::Duration;

fn binary_path() -> PathBuf {
    let mut path = PathBuf::from(env!("CARGO_BIN_EXE_rastqc"));
    // Fall back to target/debug if env not available
    if !path.exists() {
        path = PathBuf::from("target/debug/rastqc");
    }
    path
}

fn test_dir() -> PathBuf {
    let dir = PathBuf::from("tests/tmp");
    let _ = fs::create_dir_all(&dir);
    dir
}

fn write_fastq(path: &PathBuf, records: &[(&str, &str, &str)]) {
    let mut content = String::new();
    for (name, seq, qual) in records {
        content.push_str(&format!("@{}\n{}\n+\n{}\n", name, seq, qual));
    }
    fs::write(path, content).unwrap();
}

fn cleanup(dir: &PathBuf) {
    let _ = fs::remove_dir_all(dir);
}

// ---------------------------------------------------------------------------
// Integration tests
// ---------------------------------------------------------------------------

/// Every chart module draws its SVG into the report: nine complete charts,
/// each with its title and both axis titles. The read names carry an Illumina
/// tile, so the per-tile heat map is drawn as well.
#[test]
fn test_html_report_draws_every_chart() {
    let outdir = test_dir().join("every_chart");
    let _ = fs::create_dir_all(&outdir);
    let input = outdir.join("test.fastq");

    let bases = ["ACGTTGCAAC", "GGATCCTAGG", "TTAACCGGTA", "CATGCATGCA"];
    let records: Vec<(String, String, String)> = (0..60)
        .map(|i| {
            let seq = bases[i % 4].repeat(3);
            let qual = "I".repeat(seq.len() - i % 5) + &"5".repeat(i % 5);
            let name = format!(
                "M01:100:FLOWCELL:1:{}:{}:{} 1:N:0:ATCACG",
                1101 + i % 3,
                1000 + i,
                2000 + i
            );
            (name, seq, qual)
        })
        .collect();
    let records: Vec<(&str, &str, &str)> = records
        .iter()
        .map(|(n, s, q)| (n.as_str(), s.as_str(), q.as_str()))
        .collect();
    write_fastq(&input, &records);

    let output = Command::new(binary_path())
        .args(["--nozip", "--quiet", "-o"])
        .arg(&outdir)
        .arg(&input)
        .output()
        .expect("Failed to run rastqc");
    assert!(output.status.success(), "Exit code was not 0: {:?}", output);

    let html = fs::read_to_string(outdir.join("test_fastqc.html")).unwrap();

    for title in [
        "Quality scores across all bases",
        "Quality score distribution over all sequences",
        "Sequence content across all bases",
        "GC distribution over all sequences",
        "N content across all bases",
        "Distribution of sequence lengths over all sequences",
        "Sequence Duplication Levels",
        "Adapter Content",
        "Quality per tile",
    ] {
        assert!(
            html.contains(&format!(r#"font-weight="bold">{title}"#)),
            "the report has no chart titled {title:?}"
        );
    }

    // Each chart is a whole SVG with a y-axis title and an x-axis title.
    assert_eq!(html.matches("<svg ").count(), 9);
    assert_eq!(html.matches("</svg>").count(), 9);
    assert_eq!(html.matches("rotate(-90 15 ").count(), 9);
    assert_eq!(html.matches(r#"y="395" text-anchor="middle""#).count(), 9);

    cleanup(&outdir);
}

#[test]
fn test_single_file_nozip() {
    let outdir = test_dir().join("single_nozip");
    let _ = fs::create_dir_all(&outdir);
    let input = outdir.join("test.fastq");

    write_fastq(
        &input,
        &[
            ("read1", "ACTGACTGACTGACTGACTG", "IIIIIIIIIIIIIIIIIIII"),
            ("read2", "GCTAGCTAGCTAGCTAGCTA", "IIIIIIIIIIIIIIIIIIII"),
        ],
    );

    let output = Command::new(binary_path())
        .args(["--nozip", "--quiet", "-o"])
        .arg(&outdir)
        .arg(&input)
        .output()
        .expect("Failed to run rastqc");

    assert!(output.status.success(), "Exit code was not 0: {:?}", output);

    let html = outdir.join("test_fastqc.html");
    assert!(html.exists(), "HTML report not created");

    let content = fs::read_to_string(&html).unwrap();
    assert!(content.contains("Basic Statistics"));
    assert!(content.contains("Per base sequence quality"));
    assert!(content.contains("RastQC"));

    cleanup(&outdir);
}

#[test]
fn test_single_file_zip() {
    let outdir = test_dir().join("single_zip");
    let _ = fs::create_dir_all(&outdir);
    let input = outdir.join("sample.fastq");

    write_fastq(
        &input,
        &[("read1", "ACTGACTGACTGACTGACTG", "IIIIIIIIIIIIIIIIIIII")],
    );

    let output = Command::new(binary_path())
        .args(["--quiet", "-o"])
        .arg(&outdir)
        .arg(&input)
        .output()
        .expect("Failed to run rastqc");

    assert!(output.status.success());

    let zip_path = outdir.join("sample_fastqc.zip");
    assert!(zip_path.exists(), "ZIP not created");
    assert!(
        fs::metadata(&zip_path).unwrap().len() > 100,
        "ZIP too small"
    );

    // HTML should also be written alongside (for summary linking)
    let html_path = outdir.join("sample_fastqc.html");
    assert!(
        html_path.exists(),
        "Standalone HTML not created alongside ZIP"
    );

    cleanup(&outdir);
}

#[test]
fn test_zip_with_extract() {
    let outdir = test_dir().join("extract");
    let _ = fs::create_dir_all(&outdir);
    let input = outdir.join("sample.fastq");

    write_fastq(
        &input,
        &[("read1", "ACTGACTGACTGACTGACTG", "IIIIIIIIIIIIIIIIIIII")],
    );

    let output = Command::new(binary_path())
        .args(["--extract", "--quiet", "-o"])
        .arg(&outdir)
        .arg(&input)
        .output()
        .expect("Failed to run");

    assert!(output.status.success());

    let extract_dir = outdir.join("sample_fastqc");
    assert!(extract_dir.join("fastqc_report.html").exists());
    assert!(extract_dir.join("fastqc_data.txt").exists());

    cleanup(&outdir);
}

#[test]
fn test_multiple_files_summary() {
    let outdir = test_dir().join("multi");
    let _ = fs::create_dir_all(&outdir);

    let input1 = outdir.join("a.fastq");
    let input2 = outdir.join("b.fastq");

    write_fastq(
        &input1,
        &[
            ("r1", "ACTGACTGACTGACTGACTG", "IIIIIIIIIIIIIIIIIIII"),
            ("r2", "GCTAGCTAGCTAGCTAGCTA", "IIIIIIIIIIIIIIIIIIII"),
        ],
    );
    write_fastq(
        &input2,
        &[
            ("r1", "AAAAAAAAAAAAAAAAAAAA", "IIIIIIIIIIIIIIIIIIII"),
            ("r2", "TTTTTTTTTTTTTTTTTTTT", "IIIIIIIIIIIIIIIIIIII"),
        ],
    );

    let output = Command::new(binary_path())
        .args(["--nozip", "--summary", "--quiet", "-o"])
        .arg(&outdir)
        .arg(&input1)
        .arg(&input2)
        .output()
        .expect("Failed to run");

    assert!(output.status.success());

    // Check individual reports
    assert!(outdir.join("a_fastqc.html").exists());
    assert!(outdir.join("b_fastqc.html").exists());

    // Check summary files
    let tsv_path = outdir.join("summary.tsv");
    assert!(tsv_path.exists(), "summary.tsv not created");

    let tsv = fs::read_to_string(&tsv_path).unwrap();
    assert!(tsv.contains("a.fastq"));
    assert!(tsv.contains("b.fastq"));
    assert!(tsv.contains("PASS") || tsv.contains("WARN") || tsv.contains("FAIL"));

    let summary_html = outdir.join("summary.html");
    assert!(summary_html.exists(), "summary.html not created");

    let html = fs::read_to_string(&summary_html).unwrap();
    assert!(html.contains("RastQC Summary"));
    assert!(html.contains("a.fastq"));
    assert!(html.contains("b.fastq"));

    cleanup(&outdir);
}

#[test]
fn test_text_data_modules_present() {
    let outdir = test_dir().join("text_data");
    let _ = fs::create_dir_all(&outdir);
    let input = outdir.join("test.fastq");

    write_fastq(
        &input,
        &[
            ("r1", "ACTGACTGACTGACTGACTG", "IIIIIIIIIIIIIIIIIIII"),
            ("r2", "GCTAGCTAGCTAGCTAGCTA", "BBBBBBBBBBBBBBBBBBBB"),
            ("r3", "NNNNNACTGACTGACTGACT", "IIIIIIIIIIIIIIIIIIII"),
        ],
    );

    let output = Command::new(binary_path())
        .args(["--extract", "--quiet", "--long-read", "-o"])
        .arg(&outdir)
        .arg(&input)
        .output()
        .expect("Failed to run");

    assert!(output.status.success());

    let data_path = outdir.join("test_fastqc/fastqc_data.txt");
    let data = fs::read_to_string(&data_path).unwrap();

    // Verify all expected modules are present (12 core + 3 long-read with --long-read)
    assert!(data.contains(">>Basic Statistics"));
    assert!(data.contains(">>Per base sequence quality"));
    assert!(data.contains(">>Per tile sequence quality"));
    assert!(data.contains(">>Per sequence quality scores"));
    assert!(data.contains(">>Per base sequence content"));
    assert!(data.contains(">>Per sequence GC content"));
    assert!(data.contains(">>Per base N content"));
    assert!(data.contains(">>Sequence Length Distribution"));
    assert!(data.contains(">>Sequence Duplication Levels"));
    assert!(data.contains(">>Overrepresented sequences"));
    assert!(data.contains(">>Adapter Content"));
    assert!(data.contains(">>Kmer Content"));
    assert!(data.contains(">>Read Length N50"));
    assert!(data.contains(">>Quality Stratified Length"));
    assert!(data.contains(">>Homopolymer Content"));

    // Verify each module ends properly (12 original + 3 long-read = 15)
    let module_count = data.matches(">>END_MODULE").count();
    assert!(
        module_count >= 15,
        "Expected >=15 END_MODULE markers, got {}",
        module_count
    );

    cleanup(&outdir);
}

#[test]
fn test_gzip_input() {
    use std::io::Write;

    let outdir = test_dir().join("gzip");
    let _ = fs::create_dir_all(&outdir);
    let input = outdir.join("test.fastq.gz");

    // Write gzipped FASTQ
    let mut encoder = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
    encoder
        .write_all(b"@read1\nACTGACTGACTG\n+\nIIIIIIIIIIII\n")
        .unwrap();
    encoder
        .write_all(b"@read2\nGCTAGCTAGCTA\n+\nIIIIIIIIIIII\n")
        .unwrap();
    let compressed = encoder.finish().unwrap();
    fs::write(&input, compressed).unwrap();

    let output = Command::new(binary_path())
        .args(["--nozip", "--quiet", "-o"])
        .arg(&outdir)
        .arg(&input)
        .output()
        .expect("Failed to run");

    assert!(output.status.success());
    assert!(outdir.join("test_fastqc.html").exists());

    cleanup(&outdir);
}

/// Regression test for issue #3: multi-member gzip streams (produced by
/// pigz/bgzip or any chunked gzip) must be decoded fully. A plain GzDecoder
/// stops after the first member, silently truncating large inputs. This builds
/// a 2-member gzip stream and asserts every record is read.
#[test]
fn test_multimember_gzip_input() {
    use std::io::Write;

    let outdir = test_dir().join("gzip_multimember");
    let _ = fs::create_dir_all(&outdir);
    let input = outdir.join("multi.fastq.gz");

    // Build two independent gzip members and concatenate them, mimicking how
    // pigz/bgzip split output into multiple gzip blocks.
    let mut stream = Vec::new();
    for chunk in 0..2 {
        let mut encoder = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
        for i in 0..50 {
            let record = format!("@read_{}_{}\nACTGACTGACTG\n+\nIIIIIIIIIIII\n", chunk, i);
            encoder.write_all(record.as_bytes()).unwrap();
        }
        stream.extend_from_slice(&encoder.finish().unwrap());
    }
    fs::write(&input, &stream).unwrap();

    let output = Command::new(binary_path())
        .args(["--nozip", "--quiet", "-o"])
        .arg(&outdir)
        .arg(&input)
        .output()
        .expect("Failed to run");

    assert!(output.status.success());

    // The report must reflect all 100 records across both gzip members, not
    // just the 50 in the first member.
    let report = fs::read_to_string(outdir.join("multi_fastqc.html")).unwrap();
    assert!(
        report.contains("Total Sequences</td><td>100"),
        "Expected 100 sequences from both gzip members; multi-member stream was truncated"
    );

    cleanup(&outdir);
}

/// stdin has no filename, so compression is detected from magic bytes. Verify
/// a gzip stream piped to `rastqc -` is transparently decompressed (and that
/// multi-member streams are read in full, mirroring issue #3).
#[test]
fn test_stdin_gzip_autodetect() {
    use std::io::Write;
    use std::process::Stdio;

    let outdir = test_dir().join("stdin_gzip");
    let _ = fs::create_dir_all(&outdir);

    // Two concatenated gzip members (pigz/bgzip-style), 100 records total.
    let mut stream = Vec::new();
    for chunk in 0..2 {
        let mut encoder = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
        for i in 0..50 {
            let record = format!("@r_{}_{}\nACGTACGTACGT\n+\nIIIIIIIIIIII\n", chunk, i);
            encoder.write_all(record.as_bytes()).unwrap();
        }
        stream.extend_from_slice(&encoder.finish().unwrap());
    }

    let mut child = Command::new(binary_path())
        .args(["-", "--nozip", "--quiet", "-o"])
        .arg(&outdir)
        .stdin(Stdio::piped())
        .stdout(Stdio::null())
        .stderr(Stdio::null())
        .spawn()
        .expect("Failed to spawn");

    // Write the compressed stream, then drop stdin to signal EOF before waiting.
    {
        let mut child_stdin = child.stdin.take().expect("no stdin handle");
        child_stdin
            .write_all(&stream)
            .expect("Failed to write to stdin");
    }
    let status = child.wait().expect("Failed to wait");

    assert!(status.success());

    let report = fs::read_to_string(outdir.join("stdin_fastqc.html")).unwrap();
    assert!(
        report.contains("Total Sequences</td><td>100"),
        "Expected 100 sequences from gzip-compressed stdin; stream was not decompressed or was truncated"
    );

    cleanup(&outdir);
}

/// Companion to `test_stdin_gzip_autodetect` covering the bzip2 magic-byte
/// branch ("BZh"): a bzip2 stream piped to `rastqc -` must be transparently
/// decompressed.
#[test]
fn test_stdin_bzip2_autodetect() {
    use std::io::Write;
    use std::process::Stdio;

    let outdir = test_dir().join("stdin_bzip2");
    let _ = fs::create_dir_all(&outdir);

    let mut encoder = bzip2::write::BzEncoder::new(Vec::new(), bzip2::Compression::default());
    for i in 0..100 {
        let record = format!("@r_{}\nACGTACGTACGT\n+\nIIIIIIIIIIII\n", i);
        encoder.write_all(record.as_bytes()).unwrap();
    }
    let stream = encoder.finish().unwrap();

    let mut child = Command::new(binary_path())
        .args(["-", "--nozip", "--quiet", "-o"])
        .arg(&outdir)
        .stdin(Stdio::piped())
        .stdout(Stdio::null())
        .stderr(Stdio::null())
        .spawn()
        .expect("Failed to spawn");

    {
        let mut child_stdin = child.stdin.take().expect("no stdin handle");
        child_stdin
            .write_all(&stream)
            .expect("Failed to write to stdin");
    }
    let status = child.wait().expect("Failed to wait");

    assert!(status.success());

    let report = fs::read_to_string(outdir.join("stdin_fastqc.html")).unwrap();
    assert!(
        report.contains("Total Sequences</td><td>100"),
        "Expected 100 sequences from bzip2-compressed stdin; stream was not decompressed"
    );

    cleanup(&outdir);
}

#[test]
fn test_empty_fastq_error() {
    let outdir = test_dir().join("empty");
    let _ = fs::create_dir_all(&outdir);
    let input = outdir.join("empty.fastq");
    fs::write(&input, "").unwrap();

    let output = Command::new(binary_path())
        .args(["--nozip", "--quiet", "-o"])
        .arg(&outdir)
        .arg(&input)
        .output()
        .expect("Failed to run");

    // Should still succeed (0 sequences), not crash
    assert!(output.status.success());

    cleanup(&outdir);
}

#[test]
fn test_nonexistent_file_error() {
    let output = Command::new(binary_path())
        .args(["--quiet", "/nonexistent/file.fastq"])
        .output()
        .expect("Failed to run");

    // Should print error but not crash
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(stderr.contains("Error") || stderr.contains("error") || stderr.contains("Cannot"));
    // ...and must not report success. Exiting 0 after failing to process a
    // file lets an unreadable input pass a pipeline gate silently.
    assert_ne!(
        output.status.code(),
        Some(0),
        "a file that could not be processed must not exit 0"
    );
}

#[test]
fn test_malformed_fastq_exits_nonzero_but_valid_input_exits_zero() {
    let dir = std::env::temp_dir().join(format!("rastqc_exitcode_{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();

    let good = dir.join("good.fastq");
    fs::write(&good, "@r1\nACGT\n+\nIIII\n@r2\nACGT\n+\nIIII\n").unwrap();
    // Quality line shorter than the sequence: a corrupt record, not a
    // record RastQC is allowed to quietly analyze.
    let bad = dir.join("bad.fastq");
    fs::write(&bad, "@r1\nACGT\n+\nII\n").unwrap();

    let ok = Command::new(binary_path())
        .args(["--quiet", "--nozip", "-o"])
        .arg(&dir)
        .arg(&good)
        .output()
        .expect("Failed to run");
    assert_eq!(ok.status.code(), Some(0), "valid input should exit 0");

    let err = Command::new(binary_path())
        .args(["--quiet", "--nozip", "-o"])
        .arg(&dir)
        .arg(&bad)
        .output()
        .expect("Failed to run");
    assert_eq!(
        err.status.code(),
        Some(3),
        "malformed input should exit 3, got {:?}: {}",
        err.status.code(),
        String::from_utf8_lossy(&err.stderr)
    );

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_help_flag() {
    let output = Command::new(binary_path())
        .arg("--help")
        .output()
        .expect("Failed to run");

    let stdout = String::from_utf8_lossy(&output.stdout);
    assert!(stdout.contains("quality control tool"));
    assert!(stdout.contains("--outdir"));
    assert!(stdout.contains("--threads"));
    assert!(stdout.contains("--adapters"));
    assert!(stdout.contains("--contaminants"));
    assert!(stdout.contains("--summary"));
}

#[test]
fn test_version_flag() {
    let output = Command::new(binary_path())
        .arg("--version")
        .output()
        .expect("Failed to run");

    let stdout = String::from_utf8_lossy(&output.stdout);
    // Compare against the manifest version rather than a literal, so a
    // release bump can't leave `--version` and this assertion disagreeing.
    let expected = env!("CARGO_PKG_VERSION");
    assert!(
        stdout.contains(expected),
        "--version printed {stdout:?}, expected it to contain {expected:?}"
    );
}

#[test]
fn test_summary_tsv_format() {
    let outdir = test_dir().join("tsv_format");
    let _ = fs::create_dir_all(&outdir);

    let input = outdir.join("s1.fastq");
    write_fastq(
        &input,
        &[("r1", "ACTGACTGACTGACTGACTG", "IIIIIIIIIIIIIIIIIIII")],
    );

    Command::new(binary_path())
        .args(["--nozip", "--summary", "--quiet", "-o"])
        .arg(&outdir)
        .arg(&input)
        .output()
        .expect("Failed to run");

    let tsv = fs::read_to_string(outdir.join("summary.tsv")).unwrap();
    let lines: Vec<&str> = tsv.lines().collect();

    assert!(lines.len() >= 2, "Need header + data row");

    // Header should have Sample + modules + Total Sequences
    let header_cols: Vec<&str> = lines[0].split('\t').collect();
    assert_eq!(header_cols[0], "Sample");
    assert!(header_cols.last().unwrap().contains("Total Sequences"));

    // Data row
    let data_cols: Vec<&str> = lines[1].split('\t').collect();
    assert!(data_cols[0].contains("s1.fastq"));
    // Last col should be a number
    let seq_count: u64 = data_cols.last().unwrap().parse().unwrap();
    assert!(seq_count > 0);

    cleanup(&outdir);
}

/// `--serve` is a standalone "browse reports already on disk" mode
/// (gui::serve_index lists existing *_fastqc.html files in outdir) and must
/// work without any input files. Regression test: this used to unconditionally
/// bail with "No input files specified" before ever reaching --serve.
#[test]
fn test_serve_without_input_files_starts_server() {
    let outdir = test_dir().join("serve_no_files");
    let _ = fs::create_dir_all(&outdir);
    let port = 18_423u16;

    let mut child = Command::new(binary_path())
        .args(["--serve", "--port"])
        .arg(port.to_string())
        .arg("-o")
        .arg(&outdir)
        .spawn()
        .expect("Failed to spawn rastqc --serve");

    let mut connected = false;
    for _ in 0..20 {
        if TcpStream::connect(("127.0.0.1", port)).is_ok() {
            connected = true;
            break;
        }
        std::thread::sleep(Duration::from_millis(100));
    }

    let _ = child.kill();
    let _ = child.wait();
    cleanup(&outdir);

    assert!(
        connected,
        "rastqc --serve (no input files) never opened its port"
    );
}

#[test]
fn test_nofilter_flag_controls_whether_filtered_reads_are_counted() {
    // Illumina header filter flag: "...readNum:filterFlag:0:index". A "Y" in
    // that field means the read failed the chastity/purity filter.
    let outdir = test_dir().join("nofilter");
    let _ = fs::create_dir_all(&outdir);
    let input = outdir.join("test.fastq");

    write_fastq(
        &input,
        &[
            ("r1 1:N:0:1", "ACTGACTGACTGACTGACTG", "IIIIIIIIIIIIIIIIIIII"),
            ("r2 1:Y:0:1", "GCTAGCTAGCTAGCTAGCTA", "IIIIIIIIIIIIIIIIIIII"),
        ],
    );

    // Default: the filter-failed read is excluded from Total Sequences.
    let default_outdir = outdir.join("default");
    let _ = fs::create_dir_all(&default_outdir);
    let output = Command::new(binary_path())
        .args(["--extract", "--summary", "--quiet", "-o"])
        .arg(&default_outdir)
        .arg(&input)
        .output()
        .expect("Failed to run rastqc");
    assert!(output.status.success());
    let data = fs::read_to_string(default_outdir.join("test_fastqc/fastqc_data.txt")).unwrap();
    assert!(
        data.contains("Total Sequences\t1"),
        "default run should exclude the filter-failed read: {data}"
    );
    assert!(
        data.contains("Sequences flagged as poor quality\t1"),
        "default run should still report the filtered count: {data}"
    );

    // The TSV summary's "Total Sequences" column must agree with
    // fastqc_data.txt's — both derive from the same post-filter count, so a
    // run with filtered reads shouldn't report two different totals
    // depending on which output file you look at.
    let tsv = fs::read_to_string(default_outdir.join("summary.tsv")).unwrap();
    let data_row = tsv.lines().nth(1).expect("summary.tsv needs a data row");
    let tsv_total: u64 = data_row.split('\t').next_back().unwrap().parse().unwrap();
    assert_eq!(
        tsv_total, 1,
        "summary.tsv Total Sequences must match fastqc_data.txt's post-filter count"
    );

    // --nofilter: both reads are included.
    let nofilter_outdir = outdir.join("nofilter_on");
    let _ = fs::create_dir_all(&nofilter_outdir);
    let output = Command::new(binary_path())
        .args(["--extract", "--quiet", "--nofilter", "-o"])
        .arg(&nofilter_outdir)
        .arg(&input)
        .output()
        .expect("Failed to run rastqc");
    assert!(output.status.success());
    let data = fs::read_to_string(nofilter_outdir.join("test_fastqc/fastqc_data.txt")).unwrap();
    assert!(
        data.contains("Total Sequences\t2"),
        "--nofilter should include the filter-failed read: {data}"
    );

    cleanup(&outdir);
}

// ---------------------------------------------------------------------------
// Nanopore readers: compiled only with the `fast5` / `pod5` / `nanopore`
// features, so a default `cargo test` is unaffected.
// ---------------------------------------------------------------------------

/// The reads written by the Nanopore fixtures: (sequence, quality).
#[cfg(any(feature = "hdf5", feature = "arrow"))]
const NANOPORE_READS: [(&str, &str); 3] = [
    ("ACGTACGTAC", "IIIIIIIIII"),
    ("GGGGCCCCAA", "5555555555"),
    ("TTTTAAAACCCCGGGG", "I5I5I5I5I5I5I5I5"),
];

/// Run the binary on one Nanopore file and return its `fastqc_data.txt`.
///
/// HDF5 file locking is switched off for the spawned reader. The fixture is
/// written by this process, and any sibling test that spawns a child while the
/// file is still open lets that child inherit the descriptor. The inherited
/// descriptor keeps the writer's exclusive lock alive after the file is closed
/// here, so a locking reader fails with "unable to lock file, errno = 35" on
/// roughly two runs in three. The reader never needs the lock.
#[cfg(any(feature = "hdf5", feature = "arrow"))]
fn run_on_nanopore_file(outdir: &PathBuf, input: &PathBuf, stem: &str) -> String {
    let output = Command::new(binary_path())
        .env("HDF5_USE_FILE_LOCKING", "FALSE")
        .args(["--quiet", "--extract", "-o"])
        .arg(outdir)
        .arg(input)
        .output()
        .expect("Failed to run rastqc");
    assert!(
        output.status.success(),
        "rastqc failed on {}: {}",
        input.display(),
        String::from_utf8_lossy(&output.stderr)
    );
    fs::read_to_string(outdir.join(format!("{stem}_fastqc/fastqc_data.txt"))).unwrap()
}

/// A Fast5 file is analyzed end to end: the binary opens it through the HDF5
/// library, switches the long-read modules on by itself, and counts every
/// read. The strings are stored as variable-length ASCII, the layout that
/// reading as UTF-8 alone used to reject as "no basecalled sequences".
#[cfg(feature = "hdf5")]
#[test]
fn test_fast5_input_end_to_end() {
    use hdf5::types::VarLenAscii;

    let outdir = test_dir().join("fast5_e2e");
    let _ = fs::create_dir_all(&outdir);
    let input = outdir.join("sample.fast5");
    {
        let file = hdf5::File::create(&input).unwrap();
        for (i, (seq, qual)) in NANOPORE_READS.iter().enumerate() {
            let group = file
                .create_group(&format!(
                    "read_{i}/Analyses/Basecall_1D_000/BaseCalled_template"
                ))
                .unwrap();
            let fastq = VarLenAscii::from_ascii(&format!("@read_{i}\n{seq}\n+\n{qual}\n")).unwrap();
            group
                .new_dataset::<VarLenAscii>()
                .shape(())
                .create("Fastq")
                .unwrap()
                .write_scalar(&fastq)
                .unwrap();
        }
    }

    let data = run_on_nanopore_file(&outdir, &input, "sample");
    assert!(
        data.contains("Total Sequences\t3"),
        "all three Fast5 reads must be counted: {data}"
    );
    assert!(
        data.contains(">>Read Length N50"),
        "a .fast5 input must auto-enable the long-read modules: {data}"
    );

    cleanup(&outdir);
}

/// A POD5 file (Arrow IPC with basecall columns) is analyzed end to end.
#[cfg(feature = "arrow")]
#[test]
fn test_pod5_input_end_to_end() {
    use arrow::array::{ArrayRef, StringArray};
    use arrow::datatypes::{DataType, Field, Schema};
    use arrow::ipc::writer::FileWriter;
    use arrow::record_batch::RecordBatch;
    use std::sync::Arc;

    let outdir = test_dir().join("pod5_e2e");
    let _ = fs::create_dir_all(&outdir);
    let input = outdir.join("sample.pod5");
    {
        let schema = Arc::new(Schema::new(vec![
            Field::new("read_id", DataType::Utf8, false),
            Field::new("sequence", DataType::Utf8, false),
            Field::new("quality", DataType::Utf8, false),
        ]));
        let column = |f: fn(&(&str, &str), usize) -> String| -> ArrayRef {
            Arc::new(StringArray::from(
                NANOPORE_READS
                    .iter()
                    .enumerate()
                    .map(|(i, r)| f(r, i))
                    .collect::<Vec<_>>(),
            ))
        };
        let batch = RecordBatch::try_new(
            schema.clone(),
            vec![
                column(|_, i| format!("read_{i}")),
                column(|r, _| r.0.to_string()),
                column(|r, _| r.1.to_string()),
            ],
        )
        .unwrap();
        let mut writer = FileWriter::try_new(fs::File::create(&input).unwrap(), &schema).unwrap();
        writer.write(&batch).unwrap();
        writer.finish().unwrap();
    }

    let data = run_on_nanopore_file(&outdir, &input, "sample");
    assert!(
        data.contains("Total Sequences\t3"),
        "all three POD5 reads must be counted: {data}"
    );
    assert!(
        data.contains(">>Read Length N50"),
        "a .pod5 input must auto-enable the long-read modules: {data}"
    );

    cleanup(&outdir);
}
