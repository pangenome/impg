use std::process::{Command, Output};

/// Two near-identical 3 kb haplotypes, optionally soft-masked.
fn write_pair(dir: &std::path::Path, lower: bool, suffix: &str) -> std::path::PathBuf {
    let mut seq = Vec::new();
    let mut x: u64 = 11;
    for _ in 0..3000 {
        x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        seq.push(b"ACGT"[(x >> 62) as usize]);
    }
    let mut other = seq.clone();
    other[1500] = if other[1500] == b'A' { b'C' } else { b'A' };
    if lower {
        seq.make_ascii_lowercase();
        other.make_ascii_lowercase();
    }
    let path = dir.join("pair.fa");
    let a = format!(">A#0#chr1{suffix}\n");
    let b = format!("\n>B#0#chr1{suffix}\n");
    std::fs::write(&path, [a.as_bytes(), &seq[..], b.as_bytes(), &other[..], b"\n"].concat())
        .unwrap();
    path
}

fn graph(dir: &std::path::Path, fasta: &std::path::Path, engine: &str) -> (Output, String) {
    let gfa = dir.join("out.gfa");
    let output = Command::new(env!("CARGO_BIN_EXE_impg"))
        .args(["graph", "--sequence-files"])
        .arg(fasta)
        .args(["--gfa-engine", engine, "-t", "1", "-v", "1", "--temp-dir"])
        .arg(dir)
        .arg("-g")
        .arg(&gfa)
        .output()
        .expect("run impg graph");
    (output, std::fs::read_to_string(&gfa).unwrap_or_default())
}

/// `impg graph` without a window ran only the engine and dropped the
/// pipeline stages; `seqwish:smooth` now smooths.
#[test]
fn graph_without_window_runs_pipeline_stages() {
    let dir = tempfile::tempdir().unwrap();
    let fasta = write_pair(dir.path(), false, "");
    let (out, gfa) = graph(dir.path(), &fasta, "seqwish:smooth");
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(out.status.success(), "{stderr}");
    assert!(stderr.contains("smooth: "), "no smooth stage log:\n{stderr}");
    assert!(gfa.lines().any(|l| l.starts_with("P\t")), "no paths");
}

/// `cut-n=` clips query intervals; on whole FASTA input it is an error,
/// not a silent no-op.
#[test]
fn graph_without_window_rejects_terminal_n_clip() {
    let dir = tempfile::tempdir().unwrap();
    let fasta = write_pair(dir.path(), false, "");
    let (out, _) = graph(dir.path(), &fasta, "cut-n=10:pggb");
    assert!(!out.status.success(), "cut-n= must be rejected without a window");
}

/// Soft-masked input kept `:start-end` names one base off (`:1-3001`).
#[test]
fn graph_pggb_keeps_names_of_soft_masked_input() {
    let dir = tempfile::tempdir().unwrap();
    let fasta = write_pair(dir.path(), true, ":1-3000");
    let (out, gfa) = graph(dir.path(), &fasta, "pggb");
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    let mut names: Vec<&str> = gfa
        .lines()
        .filter_map(|l| l.strip_prefix("P\t"))
        .map(|l| l.split('\t').next().unwrap())
        .collect();
    names.sort();
    assert_eq!(names, ["A#0#chr1:1-3000", "B#0#chr1:1-3000"]);
}

/// AGC input builds the same graph as the FASTA it was made from.
#[test]
fn graph_reads_agc_input() {
    let dir = tempfile::tempdir().unwrap();
    let (out, gfa) = graph(dir.path(), std::path::Path::new("tests/test_data/test.agc"), "seqwish");
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(out.status.success(), "{stderr}");
    assert!(stderr.contains("from 1 AGC file(s)"), "no AGC extraction log:\n{stderr}");
    // test.agc holds a.fa, b.fa, c.fa and ref.fa; chr1 is in b and ref
    let mut seg_len = std::collections::HashMap::new();
    for line in gfa.lines().filter(|l| l.starts_with("S\t")) {
        let f: Vec<&str> = line.split('\t').collect();
        seg_len.insert(f[1].to_string(), f[2].len());
    }
    let mut names = Vec::new();
    let mut path_bp = 0;
    for line in gfa.lines().filter(|l| l.starts_with("P\t")) {
        let f: Vec<&str> = line.split('\t').collect();
        names.push(f[1].to_string());
        path_bp += f[2].split(',').map(|s| seg_len[&s[..s.len() - 1]]).sum::<usize>();
    }
    names.sort();
    assert_eq!(
        names,
        ["1", "2", "3", "c", "chr1@b", "chr1@ref", "chr1a", "chr2", "chr3", "chr3a", "g", "seq", "t"]
    );
    assert_eq!(path_bp, 146, "a.fa + b.fa + c.fa + ref.fa = 146 bp");
}

/// `--poa-scoring` was ignored by the pggb engine: smoothing always used the default scores.
#[test]
fn graph_pggb_uses_poa_scoring() {
    let dir = tempfile::tempdir().unwrap();
    // two 3 kb haplotypes, one base in 12 substituted and one in 40 deleted
    let mut x: u64 = 7;
    let mut rnd = || {
        x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        x >> 33
    };
    let a: Vec<u8> = (0..3000).map(|_| b"ACGT"[(rnd() % 4) as usize]).collect();
    let mut b = Vec::new();
    for &c in &a {
        match rnd() % 120 {
            0..=9 => b.push(b"ACGT"[((c as u64 + 1 + rnd() % 3) % 4) as usize]),
            10..=12 => {}
            _ => b.push(c),
        }
    }
    let fasta = dir.path().join("pair.fa");
    std::fs::write(&fasta, [b">A#0#chr1\n", &a[..], b"\n>B#0#chr1\n", &b[..], b"\n"].concat()).unwrap();
    let run = |scoring: &str, name: &str| {
        let gfa = dir.path().join(name);
        let out = Command::new(env!("CARGO_BIN_EXE_impg"))
            .args(["graph", "--sequence-files"])
            .arg(&fasta)
            .args(["--gfa-engine", "pggb", "--poa-scoring", scoring, "-t", "1", "--temp-dir"])
            .arg(dir.path())
            .arg("-g")
            .arg(&gfa)
            .output()
            .expect("run impg graph");
        assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
        std::fs::read_to_string(&gfa).unwrap()
    };
    assert_ne!(run("5,4,6,2,24,1", "default.gfa"), run("1,19,39,3,81,1", "other.gfa"));
}

/// A sequence shorter than a FastGA k-mer (a partition of 10 bases and 5,000 N
/// on yeast) made GIXmake write past its k-mer split vector and crash.
#[test]
fn graph_of_a_sequence_shorter_than_a_kmer() {
    let dir = tempfile::tempdir().unwrap();
    let fasta = dir.path().join("short.fa");
    std::fs::write(&fasta, ">A#0#chr1\nCCATCACCCC\n").unwrap();
    let (out, gfa) = graph(dir.path(), &fasta, "pggb");
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    assert!(gfa.lines().any(|l| l.starts_with("P\t")), "no paths");
}
