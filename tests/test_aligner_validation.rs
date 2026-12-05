use std::process::Command;

fn query_gfa(dir: &std::path::Path, extra: &[&str]) -> (Option<i32>, String) {
    let seq: String = (0..500).map(|i| b"ACGT"[(i * 7 + i / 3) % 4] as char).collect();
    let fasta = dir.join("x.fa");
    std::fs::write(&fasta, format!(">a#1#c\n{seq}\n>b#1#c\n{seq}\n")).unwrap();
    let paf = dir.join("x.paf");
    std::fs::write(&paf, "b#1#c\t500\t0\t500\t+\ta#1#c\t500\t0\t500\t500\t500\t60\tcg:Z:500=\n").unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_impg"))
        .args(["query", "-a"])
        .arg(&paf)
        .args(["-r", "a#1#c:0-500", "-d", "0", "-o", "gfa", "--sequence-files"])
        .arg(&fasta)
        .args(extra)
        .output()
        .expect("run impg query");
    (out.status.code(), String::from_utf8_lossy(&out.stderr).into_owned())
}

/// query -o gfa ran the aligner checks of impg graph only in graph;
/// now query, partition, graph and align share them.
#[test]
fn query_gfa_rejects_ignored_aligner_options() {
    let dir = tempfile::tempdir().unwrap();
    let (code, err) = query_gfa(dir.path(), &["--aligner", "wfmash", "--fastga-frequency", "5"]);
    assert_ne!(code, Some(0), "{err}");
    assert!(err.contains("--fastga-frequency is only supported with --aligner fastga"), "{err}");
    let (code, err) = query_gfa(dir.path(), &["--sparsify", "wfmash:auto"]);
    assert_ne!(code, Some(0), "{err}");
    assert!(err.contains("requires --aligner wfmash"), "{err}");
}

/// Runs `impg align --format joblist` on 11 haplotypes of 2 contigs each.
fn align_joblist(dir: &std::path::Path, extra: &[&str]) -> (Option<i32>, String) {
    let fasta = dir.join("h.fa");
    let mut x: u64 = 7;
    let mut text = String::new();
    for h in 0..11 {
        for c in 0..2 {
            text.push_str(&format!(">H{h}#1#ctg{c}\n"));
            for _ in 0..2000 {
                x = x
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                text.push(b"ACGT"[(x >> 62) as usize] as char);
            }
            text.push('\n');
        }
    }
    std::fs::write(&fasta, text).unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_impg"))
        .args([
            "align",
            "--format",
            "joblist",
            "-t",
            "1",
            "--sequence-files",
        ])
        .arg(&fasta)
        .arg("-o")
        .arg(dir.join("out"))
        .args(extra)
        .output()
        .expect("run impg align");
    (
        out.status.code(),
        String::from_utf8_lossy(&out.stderr).into_owned(),
    )
}

/// FastGA aligns all pairs in one run: a strategy that selects a subset fails
/// before any work, with or without the --fastga shorthand.
#[test]
fn align_fastga_rejects_subset_sparsify() {
    for extra in [
        &["--aligner", "fastga", "--sparsify", "giant:0.99"][..],
        &["--sparsify", "random:0.5"],
        &["--fastga", "--sparsify", "tree:2"],
        &["--sparsify", "wfmash:auto"],
    ] {
        let dir = tempfile::tempdir().unwrap();
        let (code, err) = align_joblist(dir.path(), extra);
        assert_eq!(code, Some(1), "{extra:?}: {err}");
        assert!(
            err.contains("FastGA aligns all pairs in one run"),
            "{extra:?}: {err}"
        );
        assert!(err.contains("--aligner wfmash"), "{extra:?}: {err}");
        assert!(
            !dir.path().join("out").exists(),
            "{extra:?}: output written"
        );
    }
}

/// With FastGA, none, all and auto align every pair, and auto computes no sketches.
#[test]
fn align_fastga_none_all_auto_select_all_pairs() {
    for sparsify in ["none", "all", "auto"] {
        let dir = tempfile::tempdir().unwrap();
        let (code, err) =
            align_joblist(dir.path(), &["--aligner", "fastga", "--sparsify", sparsify]);
        assert_eq!(code, Some(0), "{sparsify}: {err}");
        assert!(
            err.contains("Selected 55 of 55 haplotype pairs"),
            "{sparsify}: {err}"
        );
        assert!(!err.contains("computing sketches"), "{sparsify}: {err}");
    }
}

/// wfmash still aligns the subset that --sparsify selects.
#[test]
fn align_wfmash_sparsify_selects_subset() {
    let dir = tempfile::tempdir().unwrap();
    let (code, err) = align_joblist(
        dir.path(),
        &["--aligner", "wfmash", "--sparsify", "giant:0.99"],
    );
    assert_eq!(code, Some(0), "{err}");
    assert!(err.contains("computing sketches"), "{err}");
    let selected: usize = err
        .split("Selected ")
        .nth(1)
        .and_then(|s| s.split(' ').next())
        .and_then(|n| n.parse().ok())
        .unwrap_or_else(|| panic!("no 'Selected N' line: {err}"));
    assert!(
        selected < 55,
        "selected {selected} of 55 haplotype pairs: {err}"
    );
    let jobs = std::fs::read_to_string(dir.path().join("out/align_jobs.txt")).unwrap();
    assert!(jobs.lines().any(|l| l.contains("wfmash")), "{jobs}");
}

/// Runs `impg graph -v 1` with seqwish on 11 haplotypes of one 3 kb contig,
/// each 1% diverged from a common sequence. Returns exit code, stderr, GFA.
fn graph_seqwish(dir: &std::path::Path, extra: &[&str]) -> (Option<i32>, String, String) {
    let mut x: u64 = 7;
    let mut next = || {
        x = x
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        x >> 33
    };
    let base: Vec<u8> = (0..3000).map(|_| b"ACGT"[(next() % 4) as usize]).collect();
    let mut text = String::new();
    for h in 0..11 {
        let mut seq = base.clone();
        for _ in 0..30 {
            let i = (next() % 3000) as usize;
            seq[i] = b"ACGT"[(next() % 4) as usize];
        }
        text.push_str(&format!(
            ">H{h}#1#chr1\n{}\n",
            String::from_utf8(seq).unwrap()
        ));
    }
    let fasta = dir.join("h.fa");
    std::fs::write(&fasta, text).unwrap();
    let gfa = dir.join("out.gfa");
    let out = Command::new(env!("CARGO_BIN_EXE_impg"))
        .args(["graph", "--sequence-files"])
        .arg(&fasta)
        .args([
            "--gfa-engine",
            "seqwish",
            "-t",
            "2",
            "-v",
            "1",
            "--temp-dir",
        ])
        .arg(dir)
        .arg("-g")
        .arg(&gfa)
        .args(extra)
        .output()
        .expect("run impg graph");
    (
        out.status.code(),
        String::from_utf8_lossy(&out.stderr).into_owned(),
        std::fs::read_to_string(&gfa).unwrap_or_default(),
    )
}

/// impg graph and query -o gfa reject a FastGA subset as impg align does.
#[test]
fn graph_fastga_rejects_subset_sparsify() {
    for extra in [
        &["--aligner", "fastga", "--sparsify", "giant:0.99"][..],
        &["--sparsify", "random:0.5"],
        &["--fastga", "--sparsify", "tree:2"],
    ] {
        let dir = tempfile::tempdir().unwrap();
        let (code, err, gfa) = graph_seqwish(dir.path(), extra);
        assert_eq!(code, Some(1), "{extra:?}: {err}");
        assert!(
            err.contains("FastGA aligns all pairs in one run"),
            "{extra:?}: {err}"
        );
        assert!(
            !err.contains("Running fastga alignment"),
            "{extra:?}: {err}"
        );
        assert!(gfa.is_empty(), "{extra:?}: GFA written");
    }
    let dir = tempfile::tempdir().unwrap();
    let (code, err) = query_gfa(dir.path(), &["--sparsify", "giant:0.99"]);
    assert_ne!(code, Some(0), "{err}");
    assert!(err.contains("FastGA aligns all pairs in one run"), "{err}");
}

/// With FastGA, impg graph aligns every pair in one run for none, all and auto.
#[test]
fn graph_fastga_none_all_auto_align_all_pairs() {
    for sparsify in ["none", "all", "auto"] {
        let dir = tempfile::tempdir().unwrap();
        let (code, err, gfa) = graph_seqwish(dir.path(), &["--sparsify", sparsify]);
        assert_eq!(code, Some(0), "{sparsify}: {err}");
        assert_eq!(
            err.matches("Running fastga alignment").count(),
            1,
            "{sparsify}: {err}"
        );
        assert!(!err.contains("Sparsification:"), "{sparsify}: {err}");
        let paths = gfa.lines().filter(|l| l.starts_with("P\t")).count();
        assert_eq!(paths, 11, "{sparsify}: {paths} paths");
    }
}

/// wfmash still aligns the subset that --sparsify selects in impg graph.
#[test]
fn graph_wfmash_sparsify_selects_subset() {
    let dir = tempfile::tempdir().unwrap();
    let (code, err, gfa) = graph_seqwish(
        dir.path(),
        &["--aligner", "wfmash", "--sparsify", "giant:0.99"],
    );
    assert_eq!(code, Some(0), "{err}");
    assert!(err.contains("Sparsification: giant"), "{err}");
    assert_eq!(gfa.lines().filter(|l| l.starts_with("P\t")).count(), 11);
}
