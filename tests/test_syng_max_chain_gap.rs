//! `--syng-max-chain-gap` caps the gap between syncmer blocks joined into
//! one syng chain. On a long query the query-scaled gap would otherwise
//! join two copies of a repeat lying far apart on the target (Ty elements,
//! subtelomeric Y' elements) into one chain that spans the sequence between
//! them.

/// Random sequence from the top bits of a 64-bit LCG. The low bits of a
/// 32-bit LCG repeat every 2^18 bases, so 100 kb sequences from different
/// seeds would share long substrings.
fn mk_seq(len: usize, seed: u64) -> Vec<u8> {
    let mut x = seed;
    (0..len)
        .map(|_| {
            x = x
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            b"ACGT"[(x >> 62) as usize]
        })
        .collect()
}

/// Substitute every 20th base in `range`: no exact 63-bp syncmer survives.
fn mutate(seq: &mut [u8], range: std::ops::Range<usize>) {
    for i in range.step_by(20) {
        seq[i] = match seq[i] {
            b'A' => b'C',
            b'C' => b'G',
            b'G' => b'T',
            _ => b'A',
        };
    }
}

#[test]
fn test_syng_max_chain_gap_splits_distant_repeat_copies() {
    // genome_a (query, 250 kb) holds one copy of a 5 kb repeat at
    // a[100000..105000]. genome_b holds two diverged copies 200 kb apart:
    // b[10000..15000] keeps the first half of the repeat, b[215000..220000]
    // keeps the second half. With the query-scaled gap (about 251 kb) the
    // two copies form one chain; the default 50 kb cap keeps them apart.
    let repeat = mk_seq(5_000, 3);
    let mut a = mk_seq(100_000, 42);
    a.extend_from_slice(&repeat);
    a.extend_from_slice(&mk_seq(145_000, 43));
    let mut copy1 = repeat.clone();
    mutate(&mut copy1, 2_500..5_000);
    let mut copy2 = repeat.clone();
    mutate(&mut copy2, 0..2_500);
    let mut b = mk_seq(10_000, 7);
    b.extend_from_slice(&copy1);
    b.extend_from_slice(&mk_seq(200_000, 9));
    b.extend_from_slice(&copy2);
    b.extend_from_slice(&mk_seq(10_000, 11));
    let sequences = [("genome_a", a), ("genome_b", b)];
    let (copy1_kept, copy2_kept) = ((10_000, 12_500), (217_500, 220_000));
    let between = 115_000;

    let dir = std::env::temp_dir().join("impg_test_syng_max_chain_gap");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let fasta_path = dir.join("gap.fa");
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

    let query = |max_chain_gap: u64| -> Vec<(u64, u64, char)> {
        let mut hits: Vec<_> = impg::syng_transitive::query_transitive_ext_with_seed_filter(
            &syng_index,
            "genome_a",
            0,
            250_000,
            120,
            1,
            0,
            impg::syng_transitive::DEFAULT_EXTEND_BUDGET_BP,
            impg::syng_transitive::DEFAULT_MIN_CHAIN_ANCHORS,
            0.0,
            impg::syng::SyngSeedFilter::default(),
            0,
            max_chain_gap,
            0.0,
            &sequence_index,
        )
        .unwrap()
        .into_iter()
        .filter(|iv| iv.genome == "genome_b")
        .map(|iv| (iv.start, iv.end, iv.strand))
        .collect();
        hits.sort();
        hits
    };
    let overlaps = |hits: &[(u64, u64, char)], (s, e): (u64, u64)| {
        hits.iter().any(|&(hs, he, _)| hs < e && he > s)
    };

    let capped = query(impg::syng_transitive::DEFAULT_MAX_CHAIN_GAP_BP);
    assert!(
        overlaps(&capped, copy1_kept) && overlaps(&capped, copy2_kept),
        "default cap: both repeat copies must be found; got {capped:?}"
    );
    assert!(
        !overlaps(&capped, (between, between + 1)),
        "default cap: the two copies 200 kb apart must not be chained; got {capped:?}"
    );

    let uncapped = query(1_000_000);
    assert!(
        uncapped
            .iter()
            .any(|&(s, e, strand)| strand == '+' && s < copy1_kept.1 && e > copy2_kept.0),
        "1 Mb cap: the two copies must be chained into one interval; got {uncapped:?}"
    );

    let zero = impg::syng_transitive::query_transitive_ext_with_seed_filter(
        &syng_index,
        "genome_a",
        0,
        250_000,
        120,
        1,
        0,
        impg::syng_transitive::DEFAULT_EXTEND_BUDGET_BP,
        impg::syng_transitive::DEFAULT_MIN_CHAIN_ANCHORS,
        0.0,
        impg::syng::SyngSeedFilter::default(),
        0,
        0,
        0.0,
        &sequence_index,
    );
    assert_eq!(
        zero.map(|_| ()).unwrap_err().kind(),
        std::io::ErrorKind::InvalidInput,
        "a zero cap must be rejected"
    );
    std::fs::remove_dir_all(&dir).ok();
}
