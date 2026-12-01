use std::process::Command;

/// `impg align` with a bare relative FASTA name (no directory part).
#[test]
fn align_fastga_accepts_bare_relative_fasta_name() {
    let dir = tempfile::tempdir().expect("create test temp dir");
    let mut seq = String::new();
    let mut x: u64 = 7;
    for _ in 0..3000 {
        x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        seq.push(b"ACGT"[(x >> 62) as usize] as char);
    }
    let mut mutated = seq.clone().into_bytes();
    mutated[1500] = if mutated[1500] == b'A' { b'C' } else { b'A' };
    let mutated = String::from_utf8(mutated).unwrap();
    std::fs::write(
        dir.path().join("pair.fa"),
        format!(">A#0#chr1\n{seq}\n>B#0#chr1\n{mutated}\n"),
    )
    .expect("write FASTA");

    let output = Command::new(env!("CARGO_BIN_EXE_impg"))
        .current_dir(dir.path())
        .args(["align", "--aligner", "fastga", "--format", "paf"])
        .args(["--sequence-files", "pair.fa", "-o", "out", "-t", "1"])
        .output()
        .expect("run impg align");
    assert!(
        output.status.success(),
        "impg align failed with a bare relative FASTA name\nstderr:\n{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let paf = std::fs::read_to_string(dir.path().join("out/alignments.paf"))
        .expect("impg align wrote no PAF");
    // -f2 dropped every shared seed.
    assert!(paf.lines().count() > 0, "expected at least one alignment");
}

/// `--format 1aln` on one FASTA writes a .1aln and no `alignments.paf`.
#[test]
fn align_self_one_fasta_writes_1aln() {
    let dir = tempfile::tempdir().expect("create test temp dir");
    let mut seq = String::new();
    let mut x: u64 = 11;
    for _ in 0..3000 {
        x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        seq.push(b"ACGT"[(x >> 62) as usize] as char);
    }
    let mut mutated = seq.clone().into_bytes();
    mutated[1500] = if mutated[1500] == b'A' { b'C' } else { b'A' };
    let mutated = String::from_utf8(mutated).unwrap();
    std::fs::write(
        dir.path().join("pair.fa"),
        format!(">A#0#chr1\n{seq}\n>B#0#chr1\n{mutated}\n"),
    )
    .expect("write FASTA");

    let output = Command::new(env!("CARGO_BIN_EXE_impg"))
        .current_dir(dir.path())
        .args(["align", "--aligner", "fastga", "--format", "1aln"])
        .args(["--sequence-files", "pair.fa", "-o", "out", "-t", "1"])
        .output()
        .expect("run impg align");
    assert!(
        output.status.success(),
        "impg align --format 1aln failed\nstderr:\n{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let out = dir.path().join("out");
    assert!(!out.join("alignments.paf").exists(), "1aln output wrote alignments.paf");
    let n_1aln = std::fs::read_dir(&out)
        .unwrap()
        .filter(|e| e.as_ref().unwrap().path().extension().is_some_and(|x| x == "1aln"))
        .count();
    assert_eq!(n_1aln, 1, "expected one .1aln file in {}", out.display());
}
