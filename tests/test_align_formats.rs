//! `impg align --format paf|1aln|tpa` writes the same alignments in every
//! format, for FastGA and wfmash, with and without the sweepga filter.
//!
//! Input: the first 200 kb of each yeast chrV sequence in
//! tests/test_data/yeast.chrV.fa.gz, with a 500 bp N-run in the second one.
use std::io::Read;
use std::path::{Path, PathBuf};
use std::process::Command;
use sweepga::align_pipeline::{alignment_keys, AlignFormat};

fn input(dir: &Path) -> PathBuf {
    let mut text = String::new();
    flate2::read::MultiGzDecoder::new(
        std::fs::File::open("tests/test_data/yeast.chrV.fa.gz").unwrap(),
    )
    .read_to_string(&mut text)
    .unwrap();
    let mut out = String::new();
    for (i, record) in text.split('>').filter(|r| !r.is_empty()).enumerate() {
        let (name, seq) = record.split_once('\n').unwrap();
        let mut seq: Vec<u8> = seq
            .bytes()
            .filter(|b| !b.is_ascii_whitespace())
            .take(200_000)
            .collect();
        if i == 1 {
            seq[100_000..100_500].fill(b'N');
        }
        out.push_str(&format!(">{name}\n{}\n", String::from_utf8(seq).unwrap()));
    }
    let path = dir.join("chrV.200k.fa");
    std::fs::write(&path, out).unwrap();
    path
}

fn check(aligner: &str, no_filter: bool) {
    let dir = tempfile::tempdir().unwrap();
    let fasta = input(dir.path());
    let mut keys = Vec::new();
    for format in [AlignFormat::Paf, AlignFormat::OneAln, AlignFormat::Tpa] {
        let out = dir.path().join(format!("out.{format}"));
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_impg"));
        cmd.args([
            "align",
            "--aligner",
            aligner,
            "--sparsify",
            "none",
            "--format",
        ])
        .arg(format.to_string())
        .arg("--sequence-files")
        .arg(&fasta)
        .arg("-o")
        .arg(&out)
        .args(["-t", "2"]);
        if no_filter {
            cmd.arg("--no-filter");
        }
        let res = cmd.output().unwrap();
        assert!(
            res.status.success(),
            "impg align {aligner} --format {format} failed:\n{}",
            String::from_utf8_lossy(&res.stderr)
        );
        let file = out.join(format!("alignments.{format}"));
        keys.push((format, alignment_keys(&file, format).unwrap()));
    }
    let (_, paf) = &keys[0];
    assert!(!paf.is_empty(), "{aligner}: no alignments");
    for (format, k) in &keys[1..] {
        assert!(
            k == paf,
            "{aligner} (no_filter={no_filter}): {format} holds {} alignments, PAF {}",
            k.len(),
            paf.len()
        );
    }
}

#[test]
fn fastga_formats_hold_the_same_filtered_alignments() {
    check("fastga", false);
}

#[test]
fn fastga_formats_hold_the_same_unfiltered_alignments() {
    check("fastga", true);
}

#[test]
fn wfmash_formats_hold_the_same_filtered_alignments() {
    check("wfmash", false);
}

#[test]
fn wfmash_formats_hold_the_same_unfiltered_alignments() {
    check("wfmash", true);
}
