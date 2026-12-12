//! [`ImpgIndex`] view of a SYNG index through the one-hop query of `impg query`
//! (seeds, chains, edge realignment): each homolog of a queried range comes
//! with the span of the range it covers, as an alignment record would.

use crate::commands::refine::SyngRefine;
use crate::graph::reverse_complement;
use crate::impg::{
    make_self_interval, push_cigar_run, AdjustedInterval, CigarOp, QueryMetadata, SortedRanges,
};
use crate::impg_index::ImpgIndex;
use crate::seqidx::SequenceIndex;
use crate::sequence_index::{SequenceIndex as _, UnifiedSequenceIndex};
use crate::subset_filter::SubsetFilter;
use crate::syng::{Anchor, HomologousInterval};
use crate::syng_graph::anchor_seeded_cigar;
use crate::syng_transitive::one_hop_with_anchors;
use crate::SyngImpgWrapper;
use coitrees::{BasicCOITree, Interval};
use rayon::prelude::*;
use rustc_hash::FxHashMap;
use std::io;
use std::sync::Arc;

/// A SYNG index queried with the one-hop query of `impg query`.
pub struct SyngOneHopIndex<'a> {
    wrapper: &'a SyngImpgWrapper,
    params: SyngRefine<'a>,
    merge_distance: i32,
}

impl<'a> SyngOneHopIndex<'a> {
    pub fn new(wrapper: &'a SyngImpgWrapper, params: SyngRefine<'a>, merge_distance: i32) -> Self {
        Self {
            wrapper,
            params,
            merge_distance,
        }
    }

    /// Homologs of `[start, end)` on `target_id` with their sequence id, the
    /// span `(qs, qe)` of the range they cover and their chain anchors. The
    /// chain of the range onto itself (an anchor on the diagonal of the same
    /// sequence and strand) is dropped, as an alignment index has no record
    /// of a sequence onto itself in place.
    fn homologs(
        &self,
        target_id: u32,
        start: i32,
        end: i32,
    ) -> io::Result<Vec<(u32, HomologousInterval, (u64, u64), Vec<Anchor>)>> {
        let seq_index = self.wrapper.seq_index();
        let name = seq_index.name_of(target_id)?;
        let p = &self.params;
        let hits = one_hop_with_anchors(
            self.wrapper.syng_index(),
            name,
            start as u64,
            end as u64,
            p.padding,
            p.extension,
            p.extend_budget,
            p.min_chain_anchors,
            p.min_chain_fraction,
            None,
            p.seed_filter,
            self.merge_distance,
            p.max_chain_gap,
            p.sequence_index,
            true,
        )?;
        let mut out = Vec::with_capacity(hits.len());
        for (h, span, anchors) in hits {
            let id = seq_index.get_id(&h.genome).ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "syng homolog sequence '{}' missing from the index",
                        h.genome
                    ),
                )
            })?;
            let in_place = id == target_id
                && h.strand == '+'
                && anchors.iter().any(|a| a.query_pos == a.target_pos);
            if !in_place {
                out.push((id, h, span, anchors));
            }
        }
        Ok(out)
    }

    /// CIGAR of the homolog `h` (other side) against `(qs, qe)` of `query`
    /// (queried side), aligned end to end with BiWFA between the chain
    /// anchors, so the time grows with the gaps between anchors.
    fn realign(
        &self,
        query: &str,
        (qs, qe): (u64, u64),
        h: &HomologousInterval,
        anchors: &[Anchor],
    ) -> io::Result<Vec<CigarOp>> {
        let fetch = |name: &str, s: u64, e: u64| {
            self.params
                .sequence_index
                .fetch_sequence(name, s as i32, e as i32)
        };
        let q = fetch(query, qs, qe)?;
        let mut other = fetch(&h.genome, h.start, h.end)?;
        let reverse = h.strand == '-';
        if reverse {
            other = reverse_complement(&other);
        }
        // Anchors inside both spans, as (homolog, query) offsets, kept when
        // they follow the previous kept one on both sides without overlap.
        let len = (self.wrapper.syng_index().params.k + self.wrapper.syng_index().params.w) as u64;
        let mut pairs: Vec<(usize, usize)> = anchors
            .iter()
            .filter(|a| {
                a.query_pos >= qs
                    && a.query_pos + len <= qe
                    && a.target_pos >= h.start
                    && a.target_pos + len <= h.end
            })
            .map(|a| {
                let o = if reverse {
                    h.end - a.target_pos - len
                } else {
                    a.target_pos - h.start
                };
                (o as usize, (a.query_pos - qs) as usize)
            })
            .collect();
        pairs.sort_unstable_by_key(|&(o, q)| (q, o));
        let mut kept: Vec<(usize, usize)> = Vec::with_capacity(pairs.len());
        for (o, q) in pairs {
            if kept
                .last()
                .is_none_or(|&(po, pq)| o >= po + len as usize && q >= pq + len as usize)
            {
                kept.push((o, q));
            }
        }
        let ops = anchor_seeded_cigar(&other, &q, &kept, len as usize, Some(len as usize))
            .ok_or_else(|| {
                io::Error::other(format!(
                    "syng realignment failed: {}:{}-{}({}) against {query}:{qs}-{qe}",
                    h.genome, h.start, h.end, h.strand
                ))
            })?;
        // Anchor blocks and BiWFA matches are `M`: compare the bases to tell
        // matches from mismatches.
        let mut cigar = Vec::new();
        let (mut io_, mut iq, mut run, mut last) = (0usize, 0usize, 0i64, ' ');
        for op in ops {
            let c = match op {
                b'I' => {
                    io_ += 1;
                    'I'
                }
                b'D' => {
                    iq += 1;
                    'D'
                }
                _ => {
                    let same = other[io_].eq_ignore_ascii_case(&q[iq]);
                    io_ += 1;
                    iq += 1;
                    if same {
                        '='
                    } else {
                        'X'
                    }
                }
            };
            if c != last && run > 0 {
                push_cigar_run(&mut cigar, run, last);
                run = 0;
            }
            last = c;
            run += 1;
        }
        if run > 0 {
            push_cigar_run(&mut cigar, run, last);
        }
        if io_ != other.len() || iq != q.len() {
            return Err(io::Error::other(format!(
                "syng realignment of {}:{}-{} against {query}:{qs}-{qe} consumed {io_} and {iq} bp",
                h.genome, h.start, h.end
            )));
        }
        Ok(cigar)
    }
}

impl ImpgIndex for SyngOneHopIndex<'_> {
    fn seq_index(&self) -> &SequenceIndex {
        self.wrapper.seq_index()
    }

    /// The queried range first, then every homolog with the span it covers
    /// as target; with `store_cigar` or a minimum identity, each homolog is
    /// realigned to its span for the CIGAR.
    fn query(
        &self,
        target_id: u32,
        range_start: i32,
        range_end: i32,
        store_cigar: bool,
        min_gap_compressed_identity: Option<f64>,
        _: Option<&UnifiedSequenceIndex>,
        _: bool,
    ) -> io::Result<Vec<AdjustedInterval>> {
        let mut results = vec![make_self_interval(
            target_id,
            range_start,
            range_end,
            store_cigar,
        )];
        let name = self.seq_index().name_of(target_id)?;
        let align = store_cigar || min_gap_compressed_identity.is_some();
        // Homologs are realigned in parallel: a whole-sequence query has
        // chains as long as the sequence.
        let homologs = self.homologs(target_id, range_start, range_end)?;
        let records: Vec<Option<AdjustedInterval>> = homologs
            .par_iter()
            .map(|(id, h, (qs, qe), anchors)| {
                let cigar = if align {
                    self.realign(name, (*qs, *qe), h, anchors)?
                } else {
                    Vec::new()
                };
                if min_gap_compressed_identity.is_some_and(|min| {
                    crate::impg::cigar_counts(&cigar).gap_compressed_identity() < min
                }) {
                    return Ok(None);
                }
                let (first, last) = if h.strand == '-' {
                    (h.end as i32, h.start as i32)
                } else {
                    (h.start as i32, h.end as i32)
                };
                Ok(Some((
                    Interval::new(first, last, *id),
                    if store_cigar { cigar } else { Vec::new() },
                    Interval::new(*qs as i32, *qe as i32, target_id),
                )))
            })
            .collect::<io::Result<_>>()?;
        results.extend(records.into_iter().flatten());
        Ok(results)
    }

    fn query_with_cache(
        &self,
        target_id: u32,
        range_start: i32,
        range_end: i32,
        store_cigar: bool,
        min_gap_compressed_identity: Option<f64>,
        sequence_index: Option<&UnifiedSequenceIndex>,
        _: &FxHashMap<(u32, u64), Vec<CigarOp>>,
        approximate_mode: bool,
    ) -> io::Result<Vec<AdjustedInterval>> {
        self.query(
            target_id,
            range_start,
            range_end,
            store_cigar,
            min_gap_compressed_identity,
            sequence_index,
            approximate_mode,
        )
    }

    fn populate_cigar_cache(
        &self,
        _: u32,
        _: i32,
        _: i32,
        _: Option<f64>,
        _: Option<&UnifiedSequenceIndex>,
        _: &mut FxHashMap<(u32, u64), Vec<CigarOp>>,
    ) {
    }

    fn query_transitive_dfs(
        &self,
        target_id: u32,
        range_start: i32,
        range_end: i32,
        masked_regions: Option<&FxHashMap<u32, SortedRanges>>,
        max_depth: u16,
        min_transitive_len: i32,
        min_distance_between_ranges: i32,
        original_target_range: Option<i32>,
        store_cigar: bool,
        min_gap_compressed_identity: Option<f64>,
        sequence_index: Option<&UnifiedSequenceIndex>,
        approximate_mode: bool,
        subset_filter: Option<&SubsetFilter>,
        compose_strand: bool,
    ) -> io::Result<Vec<AdjustedInterval>> {
        self.wrapper.query_transitive_dfs(
            target_id,
            range_start,
            range_end,
            masked_regions,
            max_depth,
            min_transitive_len,
            min_distance_between_ranges,
            original_target_range,
            store_cigar,
            min_gap_compressed_identity,
            sequence_index,
            approximate_mode,
            subset_filter,
            compose_strand,
        )
    }

    fn query_transitive_bfs(
        &self,
        target_id: u32,
        range_start: i32,
        range_end: i32,
        masked_regions: Option<&FxHashMap<u32, SortedRanges>>,
        max_depth: u16,
        min_transitive_len: i32,
        min_distance_between_ranges: i32,
        original_target_range: Option<i32>,
        store_cigar: bool,
        min_gap_compressed_identity: Option<f64>,
        sequence_index: Option<&UnifiedSequenceIndex>,
        approximate_mode: bool,
        subset_filter: Option<&SubsetFilter>,
        compose_strand: bool,
    ) -> io::Result<Vec<AdjustedInterval>> {
        self.wrapper.query_transitive_bfs(
            target_id,
            range_start,
            range_end,
            masked_regions,
            max_depth,
            min_transitive_len,
            min_distance_between_ranges,
            original_target_range,
            store_cigar,
            min_gap_compressed_identity,
            sequence_index,
            approximate_mode,
            subset_filter,
            compose_strand,
        )
    }

    fn get_or_load_tree(&self, _: u32) -> Option<Arc<BasicCOITree<QueryMetadata, u32>>> {
        None
    }

    fn target_ids(&self) -> Vec<u32> {
        self.wrapper.target_ids()
    }

    fn remove_cached_tree(&self, _: u32) {}

    fn sequence_files(&self) -> &[String] {
        &[]
    }

    fn syng_index_ref(&self) -> Option<&crate::syng::SyngIndex> {
        Some(self.wrapper.syng_index())
    }
}
