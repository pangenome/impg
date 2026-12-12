use std::process::Command;

/// With global seeds, the joblist FastGA -f counts haplotypes, as the PAF path
/// does; it counted sequences (11 haplotypes x 2 contigs gave -f22).
#[test]
fn align_joblist_frequency_counts_haplotypes() {
    let dir = tempfile::tempdir().unwrap();
    let fasta = dir.path().join("h.fa");
    let mut x: u64 = 5;
    let mut text = String::new();
    for h in 0..11 {
        for c in 0..2 {
            text.push_str(&format!(">H{h}#1#ctg{c}\n"));
            for _ in 0..2000 {
                x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                text.push(b"ACGT"[(x >> 62) as usize] as char);
            }
            text.push('\n');
        }
    }
    std::fs::write(&fasta, text).unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_impg"))
        .args(["align", "--format", "joblist", "--sequence-files"])
        .arg(&fasta)
        .arg("-o")
        .arg(dir.path().join("out"))
        .args(["-t", "1", "--fastga-global-seeds"])
        .output()
        .expect("run impg align");
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    let jobs = std::fs::read_to_string(dir.path().join("out/align_jobs.txt")).unwrap();
    assert!(jobs.contains(" -f11 "), "expected -f11 (11 haplotypes):\n{jobs}");
}

/// S288C chrV:443,001-444,000 (R64): FastGA self mode finds an empty local alignment in it.
const S288C_CHRV_443K: &str = concat!(
    "AGTACTGCTGCTACTAGTGTGCTGTCATACTActaatatattatcatatacaATATAAGAAGATGTCataaacattgaaa",
    "ataGTCATCAAATCtaatggaagctgaaattCAAGGgttgataatgtaataaaataaagaatgACAAAGTataaaaggaa",
    "gaagataGAGTAACATTATTATGTAGAGCTATCAATTCGCTTTTTGTAGATTCCTATTTTTTCTCGAGGAGAATTGCAGC",
    "ATATTCGTTCCACGTAATATTGCGGCCTTTAACAACAATGTaattccaacaattatctTAAAATTTGtctatatttttaa",
    "aaaagtaTGAACAATTACCAACATGTGGTACATATTGGAGGCCCGCAAAGCTGAGTTGGCATTCATTCATTCTTTAAGTT",
    "GAacaaaaagacaaaaagattttcaaaaaaaatatggtCTCTAGCGGGATCGAACCGCTGATCCCCGCGTTATTAGCACG",
    "GTGCCTTAACCAACTGGGCCAAGAGACCaaattttaatgaaatACTTTTACTGGAAAGAAGGTAACAAACCATGGAAGAT",
    "GCTTTTCTACCACCCATGAAAGTCTGAgatttttattaatgatgttggaataaaaatcaactatcatcttgagaaatggg",
    "tgaataattagataattgttgggattccattgttgataaaggctataatattaggtatacagaatatactagaagttctc",
    "ctcgaggatataggaatcctcaaaatggaatctatatttctacatactaatattacgattattcctcattccgttttata",
    "tgtttatattcattgatcctattacattatcaatccttgcgtttcagcttccactaatttagatgactatttctcatcat",
    "ttgcgtcatcttctaacaccgtatatgataatatactagtaatgtaaatactagttagtagatgatagttgatttctatt",
    "ccaacataccacccataatgtaatagatctaatgaatcca",
);

/// The joblist FastGA line runs: with -l below 51 (impg writes -l0) FastGA kept an empty local
/// alignment and exited 1 ("Cannot write overlap gather file").
#[test]
fn align_joblist_line_runs() {
    let dir = tempfile::tempdir().unwrap();
    let fasta = dir.path().join("a.fa");
    let s = S288C_CHRV_443K;
    std::fs::write(&fasta, format!(">A#0#c\n{s}\n>B#0#c\n{s}\n")).unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_impg"))
        .args(["align", "--format", "joblist", "--sequence-files"])
        .arg(&fasta)
        .arg("-o")
        .arg(dir.path().join("out"))
        .args(["-t", "1"])
        .output()
        .expect("run impg align");
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    // FastGA and its helpers sit next to the impg binary
    let bin = std::path::Path::new(env!("CARGO_BIN_EXE_impg")).parent().unwrap();
    let path = format!("{}:{}", bin.display(), std::env::var("PATH").unwrap());
    let run = Command::new("bash")
        .arg(dir.path().join("out/align_jobs.txt"))
        .env("PATH", path)
        .current_dir(dir.path())
        .output()
        .expect("run the joblist");
    assert!(run.status.success(), "{}", String::from_utf8_lossy(&run.stderr));
}
