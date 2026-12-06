//! `impg align` and `impg graph` resolve their alignment settings in one
//! place (`AlnOpts::sweepga_config`), so with default settings they keep the
//! same alignments, for FastGA and wfmash, from one FASTA or several. With
//! the default `--num-mappings many:many`, both run wfmash with its default -n.
//!
//! Input: the first 100 kb of each yeast chrV sequence in
//! tests/test_data/yeast.chrV.fa.gz, in one file or one file per sequence.
use std::io::Read;
use std::path::{Path, PathBuf};
use std::process::Command;
use sweepga::align_pipeline::{alignment_keys, AlignFormat};

fn inputs(dir: &Path, split: bool) -> Vec<PathBuf> {
    let mut text = String::new();
    flate2::read::MultiGzDecoder::new(
        std::fs::File::open("tests/test_data/yeast.chrV.fa.gz").unwrap(),
    )
    .read_to_string(&mut text)
    .unwrap();
    let records: Vec<String> = text
        .split('>')
        .filter(|r| !r.is_empty())
        .map(|record| {
            let (name, seq) = record.split_once('\n').unwrap();
            let seq: String = seq
                .chars()
                .filter(|c| !c.is_ascii_whitespace())
                .take(100_000)
                .collect();
            format!(">{name}\n{seq}\n")
        })
        .collect();
    let write = |name: String, text: String| {
        let path = dir.join(name);
        std::fs::write(&path, text).unwrap();
        path
    };
    if split {
        records
            .into_iter()
            .enumerate()
            .map(|(i, r)| write(format!("seq{i}.fa"), r))
            .collect()
    } else {
        vec![write("all.fa".to_string(), records.concat())]
    }
}

fn run(args: &[&str], fastas: &[PathBuf]) -> String {
    let res = Command::new(env!("CARGO_BIN_EXE_impg"))
        .args(args)
        .arg("--sequence-files")
        .args(fastas)
        .args(["-t", "2"])
        .output()
        .unwrap();
    assert!(
        res.status.success(),
        "impg {args:?} failed:\n{}",
        String::from_utf8_lossy(&res.stderr)
    );
    String::from_utf8_lossy(&res.stderr).into_owned()
}

fn check(aligner: &str, split: bool) {
    let dir = tempfile::tempdir().unwrap();
    let fastas = inputs(dir.path(), split);
    let align_dir = dir.path().join("align");
    let debug_dir = dir.path().join("graph");
    let s = |p: &Path| p.to_string_lossy().into_owned();
    let align_log = run(
        &[
            "align",
            "--aligner",
            aligner,
            "--format",
            "paf",
            "-o",
            &s(&align_dir),
        ],
        &fastas,
    );
    let graph_log = run(
        &[
            "graph",
            "--aligner",
            aligner,
            "--gfa-engine",
            "seqwish",
            "-g",
            &s(&dir.path().join("graph.gfa")),
            "--debug-dir",
            &s(&debug_dir),
        ],
        &fastas,
    );
    let align = alignment_keys(&align_dir.join("alignments.paf"), AlignFormat::Paf).unwrap();
    let graph = alignment_keys(&debug_dir.join("filtered.paf"), AlignFormat::Paf).unwrap();
    assert!(!align.is_empty(), "{aligner}: no alignments");
    for log in [&align_log, &graph_log] {
        assert!(
            aligner != "wfmash" || log.contains("wfmash -n None"),
            "wfmash must run with its default -n:\n{log}"
        );
    }
    assert!(
        align == graph,
        "{aligner} (split={split}): impg align kept {} alignments, impg graph {}",
        align.len(),
        graph.len()
    );
}

#[test]
fn fastga_align_and_graph_keep_the_same_alignments() {
    check("fastga", false);
}

#[test]
fn fastga_align_and_graph_keep_the_same_alignments_from_several_files() {
    check("fastga", true);
}

#[test]
fn wfmash_align_and_graph_keep_the_same_alignments() {
    check("wfmash", false);
}

#[test]
fn wfmash_align_and_graph_keep_the_same_alignments_from_several_files() {
    check("wfmash", true);
}
