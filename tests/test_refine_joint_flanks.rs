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

#[test]
fn refine_by_sample_counts_the_queried_sample_and_lists_every_sequence() {
    // Two more sequences of A span A#1#c:2000-3000, two of B lack 1900-2100: both
    // samples span the region from 1800 on, whether the files share one index or not.
    let dir = TempDir::new().unwrap();
    let rec = |q: &str, start: u32, end: u32, gap: u32| {
        let (n, s, e) = (end - start, start + gap, end + gap);
        format!("{q}\t10000\t{start}\t{end}\t+\tA#1#c\t10000\t{s}\t{e}\t{n}\t{n}\t60\tcg:Z:{n}=\n")
    };
    let a = ["A#2#c", "A#3#c"].map(|q| rec(q, 0, 10000, 0));
    let b = ["B#1#c", "B#2#c"].map(|q| rec(q, 0, 1900, 0) + &rec(q, 1900, 9800, 200));
    fs::write(dir.path().join("a.paf"), a.concat()).unwrap();
    fs::write(dir.path().join("b.paf"), b.concat()).unwrap();
    for mode in ["single", "per-file"] {
        let out = Command::new(env!("CARGO_BIN_EXE_impg"))
            .current_dir(dir.path())
            .args(["refine", "-a", "a.paf", "b.paf", "--index-mode", mode, "-r", "A#1#c:2000-3000"])
            .args(["-d", "500", "--span-bp", "100", "--extension-step", "100", "-t", "1"])
            .args(["--pansn-mode", "sample", "--support-output", "support.bed"])
            .output()
            .unwrap();
        assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
        let stdout = String::from_utf8_lossy(&out.stdout);
        let row = stdout.lines().last().unwrap();
        assert_eq!(row, "A#1#c\t1800\t3000\tA#1#c:2000-3000\t1\t2\t200\t0", "{mode}");
        let list = fs::read_to_string(dir.path().join("support.bed")).unwrap();
        let names: Vec<&str> = list.lines().map(|l| l.split('\t').next().unwrap()).collect();
        assert_eq!(names, ["A#2#c", "A#3#c", "B#1#c", "B#2#c"], "{mode}");
    }
}
