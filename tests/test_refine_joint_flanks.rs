//! `impg refine` must search both edges together: here only moving both
//! edges gives a window that a homolog spans.

use std::fs;
use std::path::PathBuf;
use std::process::Command;
use tempfile::TempDir;

#[test]
fn refine_finds_a_window_that_needs_both_edges_moved() {
    // Q aligns to T 1500-8500 in three records whose gaps on T (2950-3100 and
    // 6900-7050) fall in both edges of T:3000-7000, so neither edge alone can
    // be moved to a window that Q spans with 100 bp at each edge.
    let dir = TempDir::new().unwrap();
    let paf = [
        "Q\t10000\t0\t1450\t+\tT\t10000\t1500\t2950\t1450\t1450\t60\tcg:Z:1450=",
        "Q\t10000\t1450\t5250\t+\tT\t10000\t3100\t6900\t3800\t3800\t60\tcg:Z:3800=",
        "Q\t10000\t5250\t6700\t+\tT\t10000\t7050\t8500\t1450\t1450\t60\tcg:Z:1450=",
    ];
    fs::write(dir.path().join("aln.paf"), paf.join("\n") + "\n").unwrap();
    let out = Command::new(PathBuf::from(env!("CARGO_BIN_EXE_impg")))
        .current_dir(dir.path())
        .args(["refine", "-a", "aln.paf", "-r", "T:3000-7000", "-d", "100"])
        .args(["--span-bp", "100", "--max-extension", "1000", "-t", "1"])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let stdout = String::from_utf8_lossy(&out.stdout);
    let row: Vec<&str> = stdout
        .lines()
        .find(|l| !l.starts_with('#'))
        .unwrap()
        .split('\t')
        .collect();
    // chrom, start, end, name, original support, new support, left bp, right bp
    assert_eq!(row[1..3], ["2000", "8000"], "{stdout}");
    assert_eq!(row[4..8], ["0", "1", "1000", "1000"], "{stdout}");
}
