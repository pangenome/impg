//! Target edges of a syng query stay within the `extend_budget` of each
//! chain's anchors, and never cut into them:
//! - a short shared block inside a long query is not extended to the whole
//!   target sequence (repeat chains, such as Ty elements and subtelomeres,
//!   were reported as whole chromosomes);
//! - in a tandem array, chains of shifted copies overlap the self chain on
//!   the target and must not truncate it.

fn mk_seq(len: usize, seed: u32) -> Vec<u8> {
    let bases = [b'A', b'C', b'G', b'T'];
    let mut state = seed as u64;
    (0..len)
        .map(|_| {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            bases[(state >> 62) as usize]
        })
        .collect()
}

#[test]
fn test_syng_query_edges_stay_near_chain_anchors() {
    // genome_a: 40 kb. The block a[20000..23000] is also in genome_b at
    // b[10000..13000] (forward) and in genome_c at c[10000..13000]
    // (reverse complement). Everything else is unrelated random sequence.
    let a = mk_seq(40_000, 42);
    let block = &a[20_000..23_000];
    let mut b = mk_seq(10_000, 7);
    b.extend_from_slice(block);
    b.extend_from_slice(&mk_seq(10_000, 9));
    let mut c = mk_seq(10_000, 11);
    c.extend_from_slice(&impg::graph::reverse_complement(block));
    c.extend_from_slice(&mk_seq(10_000, 13));
    // genome_t: five tandem copies of a 2 kb unit at t[5000..15000].
    let unit = mk_seq(2_000, 19);
    let mut t = mk_seq(5_000, 17);
    for _ in 0..5 {
        t.extend_from_slice(&unit);
    }
    t.extend_from_slice(&mk_seq(5_000, 23));
    let sequences = [
        ("genome_a", a),
        ("genome_b", b),
        ("genome_c", c),
        ("genome_t", t),
    ];

    let dir = std::env::temp_dir().join("impg_test_syng_query_span");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let fasta_path = dir.join("span.fa");
    let mut fasta = Vec::new();
    for (name, seq) in &sequences {
        fasta.extend_from_slice(format!(">{name}\n").as_bytes());
        fasta.extend_from_slice(seq);
        fasta.push(b'\n');
    }
    std::fs::write(&fasta_path, fasta).unwrap();

    let params = impg::syng::SyncmerParams {
        k: 8,
        w: 55,
        seed: 7,
    };
    let syng_index = impg::syng::SyngIndex::build(
        params,
        sequences
            .iter()
            .map(|(name, seq)| (name.to_string(), seq.clone())),
    );
    let sequence_index = impg::sequence_index::UnifiedSequenceIndex::from_files(&[fasta_path
        .to_string_lossy()
        .to_string()])
    .unwrap();
    let budget = impg::syng_transitive::DEFAULT_EXTEND_BUDGET_BP;
    let syncmer_len = (params.k + params.w) as u64;
    let slack = 2 * budget + syncmer_len;

    // (query, query range, target, strand, homolog on the target)
    let cases = [
        ("genome_a", (0, 40_000), "genome_b", '+', (10_000, 13_000)),
        ("genome_a", (0, 40_000), "genome_c", '-', (10_000, 13_000)),
        (
            "genome_t",
            (5_000, 15_000),
            "genome_t",
            '+',
            (5_000, 15_000),
        ),
    ];
    for (query, (qs, qe), target, strand, (hs, he)) in cases {
        let refined = impg::syng_transitive::query_transitive(
            &syng_index,
            query,
            qs,
            qe,
            120,
            1,
            &sequence_index,
        )
        .unwrap();
        let hits: Vec<_> = refined.iter().filter(|iv| iv.genome == target).collect();
        let summary: Vec<_> = hits
            .iter()
            .map(|iv| (iv.start, iv.end, iv.strand))
            .collect();
        let context = format!("{query}:{qs}-{qe} on {target}, homolog {hs}-{he}; got {summary:?}");
        let mut covered = 0;
        let mut pos = hs;
        let mut sorted = hits.clone();
        sorted.sort_by_key(|iv| iv.start);
        for iv in &sorted {
            assert_eq!(iv.strand, strand, "wrong strand: {context}");
            assert!(
                iv.start + slack >= hs && iv.end <= he + slack,
                "interval {}-{} extends more than {slack} bp beyond the homolog: {context}",
                iv.start,
                iv.end
            );
            let (lo, hi) = (iv.start.max(pos), iv.end.min(he));
            if hi > lo {
                covered += hi - lo;
                pos = hi;
            }
        }
        // Syncmer anchors can stop up to one syncmer short of each edge.
        assert!(
            covered + 2 * syncmer_len >= he - hs,
            "homolog covered {covered} of {} bp: {context}",
            he - hs
        );
    }
    std::fs::remove_dir_all(&dir).ok();
}
