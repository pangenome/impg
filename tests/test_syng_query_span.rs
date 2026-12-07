//! A short shared block inside a long syng query must not be extended to
//! the whole target sequence: the target edges stay within the
//! `extend_budget` of the outermost anchors (regression test for repeat
//! chains, such as Ty elements and subtelomeres, reported as whole
//! chromosomes).

fn mk_seq(len: usize, seed: u32) -> Vec<u8> {
    let bases = [b'A', b'C', b'G', b'T'];
    let mut state = seed;
    (0..len)
        .map(|_| {
            state = state.wrapping_mul(1103515245).wrapping_add(12345);
            bases[((state >> 16) % 4) as usize]
        })
        .collect()
}

#[test]
fn test_syng_short_shared_block_is_not_extrapolated_to_query_edges() {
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

    let dir = std::env::temp_dir().join("impg_test_syng_query_span");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let fasta_path = dir.join("span.fa");
    let mut fasta = Vec::new();
    for (name, seq) in [("genome_a", &a), ("genome_b", &b), ("genome_c", &c)] {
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
        vec![
            ("genome_a".to_string(), a.clone()),
            ("genome_b".to_string(), b.clone()),
            ("genome_c".to_string(), c.clone()),
        ]
        .into_iter(),
    );
    let sequence_index = impg::sequence_index::UnifiedSequenceIndex::from_files(&[fasta_path
        .to_string_lossy()
        .to_string()])
    .unwrap();

    // Query all of genome_a: the anchors on genome_b/genome_c cover only
    // query 20000-23000, 20 kb from the query start and 17 kb from its end.
    let refined = impg::syng_transitive::query_transitive(
        &syng_index,
        "genome_a",
        0,
        40_000,
        120,
        1,
        &sequence_index,
    )
    .unwrap();
    let budget = impg::syng_transitive::DEFAULT_EXTEND_BUDGET_BP;
    let syncmer_len = (params.k + params.w) as u64;
    let (lo, hi) = (
        10_000 - 2 * budget - syncmer_len,
        13_000 + 2 * budget + syncmer_len,
    );
    for (genome, strand) in [("genome_b", '+'), ("genome_c", '-')] {
        let hits: Vec<_> = refined.iter().filter(|iv| iv.genome == genome).collect();
        let summary: Vec<_> = hits
            .iter()
            .map(|iv| (iv.start, iv.end, iv.strand))
            .collect();
        assert!(
            !hits.is_empty(),
            "{genome}: shared block not found; got {summary:?}"
        );
        let covered: u64 = hits
            .iter()
            .map(|iv| iv.end.min(13_000).saturating_sub(iv.start.max(10_000)))
            .sum();
        assert!(
            covered >= 2_900,
            "{genome}: shared block covered {covered} bp; got {summary:?}"
        );
        for iv in &hits {
            assert_eq!(iv.strand, strand, "{genome}: wrong strand; got {summary:?}");
            assert!(
                iv.start >= lo && iv.end <= hi,
                "{genome}: interval {}-{} extends beyond {lo}-{hi} (shared block 10000-13000, extend budget {budget}); got {summary:?}",
                iv.start,
                iv.end
            );
        }
    }
    std::fs::remove_dir_all(&dir).ok();
}
