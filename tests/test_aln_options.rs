use std::process::{Command, Output};

/// Two near-identical 3 kb haplotypes.
fn write_pair(dir: &std::path::Path) -> std::path::PathBuf {
    let mut seq = Vec::new();
    let mut x: u64 = 7;
    for _ in 0..3000 {
        x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        seq.push(b"ACGT"[(x >> 62) as usize]);
    }
    let mut other = seq.clone();
    other[1500] = if other[1500] == b'A' { b'C' } else { b'A' };
    let path = dir.join("pair.fa");
    std::fs::write(&path, [b">A#0#chr1\n", &seq[..], b"\n>B#0#chr1\n", &other[..], b"\n"].concat())
        .unwrap();
    path
}

fn align(dir: &std::path::Path, extra: &[&str]) -> (Output, usize) {
    let out = dir.join(format!("out{}", extra.join("_").replace(['-', ' '], "")));
    let output = Command::new(env!("CARGO_BIN_EXE_impg"))
        .args(["align", "--format", "paf", "--sequence-files"])
        .arg(write_pair(dir))
        .arg("-o")
        .arg(&out)
        .args(["-t", "1"])
        .args(extra)
        .output()
        .expect("run impg align");
    let lines = std::fs::read_to_string(out.join("alignments.paf"))
        .map(|s| s.lines().count())
        .unwrap_or(0);
    (output, lines)
}

/// `--min-aln-identity 90` means 0.9, as in impg graph; it was read as 90.0.
#[test]
fn align_min_aln_identity_percent_is_a_fraction() {
    let dir = tempfile::tempdir().unwrap();
    let (out, lines) = align(dir.path(), &["--min-aln-identity", "90"]);
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    assert!(lines > 0, "90 must keep the 99.97% identity alignments");
}

/// ANI presets need input alignments; they were silently taken as 0.
#[test]
fn align_min_aln_identity_ani_preset_is_an_error() {
    let dir = tempfile::tempdir().unwrap();
    let (out, _) = align(dir.path(), &["--min-aln-identity", "ani50-2"]);
    assert!(!out.status.success(), "ani50-2 must be rejected by impg align");
}

/// FastGA -H -f1 keeps no seed: impg align wrote an empty PAF and exited 0.
#[test]
fn align_haplotype_seeds_frequency_1_is_an_error() {
    let dir = tempfile::tempdir().unwrap();
    let (out, _) = align(
        dir.path(),
        &["--fastga-haplotype-seeds", "--fastga-frequency", "1"],
    );
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(!out.status.success(), "-H -f1 must be rejected");
    assert!(stderr.contains("at least 2"), "{stderr}");
}

/// FastGA counts seeds per haplotype by default (-H -f2) and keeps 1:1; `--fastga-global-seeds`
/// counts seeds over all haplotypes, as before.
#[test]
fn align_fastga_defaults_to_haplotype_seeds() {
    let dir = tempfile::tempdir().unwrap();
    for (extra, hap) in [(&[][..], true), (&["--fastga-global-seeds"][..], false)] {
        let (out, lines) = align(dir.path(), extra);
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(out.status.success() && lines > 0, "{stderr}");
        assert_eq!(stderr.contains(" -H -f2 "), hap, "{stderr}");
        assert!(stderr.contains("num-mappings 1:1"), "{stderr}");
    }
}

/// `impg graph -a` filters given alignments many:many; auto's 1:1 is for FastGA's own.
#[test]
fn graph_given_alignments_keep_many_to_many() {
    let dir = tempfile::tempdir().unwrap();
    let (_, lines) = align(dir.path(), &[]);
    assert!(lines > 0);
    let out = Command::new(env!("CARGO_BIN_EXE_impg"))
        .args(["graph", "--sequence-files"])
        .arg(dir.path().join("pair.fa"))
        .arg("-a")
        .arg(dir.path().join("out/alignments.paf"))
        .arg("-g")
        .arg(dir.path().join("g.gfa"))
        .args(["-t", "1", "-v", "1"])
        .output()
        .expect("run impg graph");
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(out.status.success(), "{stderr}");
    assert!(stderr.contains("num-mappings many:many"), "{stderr}");
}

/// `--map-pct-identity` reaches wfmash; it was always -p90.
#[test]
fn align_map_pct_identity_reaches_wfmash() {
    let dir = tempfile::tempdir().unwrap();
    let (out, _) = align(dir.path(), &["--aligner", "wfmash", "--map-pct-identity", "70"]);
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(out.status.success(), "{stderr}");
    assert!(stderr.contains("-p70"), "wfmash did not get -p70:\n{stderr}");
}

/// `impg graph --debug-dir` creates the directory and writes into it.
#[test]
fn graph_debug_dir_is_created() {
    let dir = tempfile::tempdir().unwrap();
    let debug = dir.path().join("dbg");
    let output = Command::new(env!("CARGO_BIN_EXE_impg"))
        .args(["graph", "--sequence-files"])
        .arg(write_pair(dir.path()))
        .args(["--gfa-engine", "seqwish", "-t", "1", "--debug-dir"])
        .arg(&debug)
        .arg("-g")
        .arg(dir.path().join("out.gfa"))
        .output()
        .expect("run impg graph");
    assert!(output.status.success(), "{}", String::from_utf8_lossy(&output.stderr));
    assert!(debug.join("combined.fa").exists(), "no combined.fa in --debug-dir");
}
