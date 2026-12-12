//! [`ImpgIndex`] view of a SYNG index through the one-hop query of `impg query`
//! (seeds, chains, edge realignment): each homolog of a queried range comes
//! with the span of the range it covers, as an alignment record would.

use crate::commands::refine::SyngRefine;
use crate::graph::reverse_complement;
use crate::impg::{
    make_self_interval, push_cigar_run, AdjustedInterval, CigarOp, QueryMetadata, SortedRanges,
};
use crate::impg_index::{ImpgIndex, RawAlignmentInterval};
use crate::seqidx::SequenceIndex;
use crate::sequence_index::{SequenceIndex as _, UnifiedSequenceIndex};
use crate::subset_filter::SubsetFilter;
use crate::syng::{Anchor, HomologousInterval};
use crate::syng_graph::anchor_seeded_cigar;
use crate::syng_transitive::{one_hop_with_anchors, query_transitive_with_sources};
use crate::SyngImpgWrapper;
use coitrees::{BasicCOITree, Interval};
use rayon::prelude::*;
use rustc_hash::FxHashMap;
use std::io;
use std::sync::Arc;

/// The blocks of an alignment of `span` to `h` between its indels of `len`
/// bp or more, where an alignment record ends, as `((range start, end),
/// (homolog start, end))`. `I` consumes the homolog, `D` the range.
fn cigar_blocks(
    cigar: &[CigarOp],
    span: (u64, u64),
    h: &HomologousInterval,
    len: u64,
) -> Vec<((u64, u64), (u64, u64))> {
    let homolog = |a: u64, b: u64| match h.strand {
        '-' => (h.end - b, h.end - a),
        _ => (h.start + a, h.start + b),
    };
    let (mut o, mut q, mut start) = (0, 0, (0, 0));
    let mut out = Vec::new();
    for op in cigar {
        let n = op.len() as u64;
        let (d_other, dq) = match op.op() {
            'I' => (n, 0),
            'D' => (0, n),
            _ => (n, n),
        };
        if n >= len && d_other != dq {
            if q > start.1 && o > start.0 {
                out.push(((span.0 + start.1, span.0 + q), homolog(start.0, o)));
            }
            start = (o + d_other, q + dq);
        }
        o += d_other;
        q += dq;
    }
    if q > start.1 && o > start.0 {
        out.push(((span.0 + start.1, span.0 + q), homolog(start.0, o)));
    }
    out
}

/// Anchors of `h` inside both spans, as (homolog, range) offsets from the
/// span starts (the homolog in the orientation of the range), kept when they
/// follow the previous kept one on both sides without overlap.
fn colinear_anchors(
    (qs, qe): (u64, u64),
    h: &HomologousInterval,
    anchors: &[Anchor],
    len: u64,
) -> Vec<(usize, usize)> {
    let reverse = h.strand == '-';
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
    kept
}

/// CIGAR of `h` against `(qs, qe)` built from its chain anchors alone, with
/// no sequence read: each anchor is a match of `len` bp, and the stretch
/// between two anchors (or between an anchor and a span end) is a match as
/// long as its shorter side followed by an indel of the difference. It
/// places a point of one side on the other side to within the length of the
/// stretch around it.
fn anchor_cigar(
    (qs, qe): (u64, u64),
    h: &HomologousInterval,
    anchors: &[Anchor],
    len: u64,
) -> Vec<CigarOp> {
    let kept = colinear_anchors((qs, qe), h, anchors, len);
    let len = len as usize;
    let mut cigar = Vec::new();
    let gap = |cigar: &mut Vec<CigarOp>, d_other: usize, d_range: usize| {
        push_cigar_run(cigar, d_other.min(d_range) as i64, 'M');
        push_cigar_run(cigar, d_other.saturating_sub(d_range) as i64, 'I');
        push_cigar_run(cigar, d_range.saturating_sub(d_other) as i64, 'D');
    };
    let (mut o, mut q) = (0, 0);
    for (ao, aq) in kept {
        gap(&mut cigar, ao - o, aq - q);
        push_cigar_run(&mut cigar, len as i64, 'M');
        (o, q) = (ao + len, aq + len);
    }
    gap(
        &mut cigar,
        (h.end - h.start) as usize - o,
        (qe - qs) as usize - q,
    );
    cigar
}

/// The record of homolog `h` (sequence id `id`) covering `(qs, qe)` of
/// `target_id`.
fn record(
    id: u32,
    h: &HomologousInterval,
    (qs, qe): (u64, u64),
    target_id: u32,
    cigar: Vec<CigarOp>,
) -> AdjustedInterval {
    let (first, last) = if h.strand == '-' {
        (h.end as i32, h.start as i32)
    } else {
        (h.start as i32, h.end as i32)
    };
    (
        Interval::new(first, last, id),
        cigar,
        Interval::new(qs as i32, qe as i32, target_id),
    )
}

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

    fn syncmer_len(&self) -> u64 {
        let p = &self.wrapper.syng_index().params;
        (p.k + p.w) as u64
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
        if h.strand == '-' {
            other = reverse_complement(&other);
        }
        let len = self.syncmer_len();
        let kept = colinear_anchors((qs, qe), h, anchors, len);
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

    /// The transitive query of `impg query -x` on the SYNG index: the queried
    /// range first, then each homolog reached in up to `max_depth` hops with
    /// the range of the hop that reached it as target. Its homologs are not
    /// realigned, so a CIGAR or an identity filter cannot be given.
    #[allow(clippy::too_many_arguments)]
    fn transitive(
        &self,
        target_id: u32,
        range_start: i32,
        range_end: i32,
        max_depth: u16,
        masked_regions: Option<&FxHashMap<u32, SortedRanges>>,
        min_output_length: Option<i32>,
        store_cigar: bool,
        min_gap_compressed_identity: Option<f64>,
        subset_filter: Option<&SubsetFilter>,
    ) -> io::Result<Vec<AdjustedInterval>> {
        if masked_regions.is_some() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "the transitive query of a SYNG index takes no masked regions",
            ));
        }
        if store_cigar || min_gap_compressed_identity.is_some() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "the transitive query of a SYNG index gives no alignments: no CIGAR and no identity filter",
            ));
        }
        let seq_index = self.seq_index();
        let id_of = |name: &str| {
            seq_index.get_id(name).ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("syng sequence '{name}' missing from the index"),
                )
            })
        };
        let p = &self.params;
        let hits = query_transitive_with_sources(
            self.wrapper.syng_index(),
            seq_index.name_of(target_id)?,
            range_start as u64,
            range_end as u64,
            p.padding,
            max_depth.max(1),
            p.extension,
            p.extend_budget,
            p.min_chain_anchors,
            p.min_chain_fraction,
            p.seed_filter,
            self.merge_distance,
            p.max_chain_gap,
            p.sequence_index,
        )?;
        let mut results = vec![make_self_interval(target_id, range_start, range_end, false)];
        for (h, (source, s, e)) in hits {
            let id = id_of(&h.genome)?;
            let (start, end) = (h.start as i32, h.end as i32);
            // The queried range itself, found again through its own path
            let in_place =
                id == target_id && h.strand == '+' && start < range_end && range_start < end;
            if in_place
                || min_output_length.is_some_and(|min| end - start < min)
                || subset_filter.is_some_and(|f| !f.matches(&h.genome))
            {
                continue;
            }
            let (first, last) = if h.strand == '-' {
                (end, start)
            } else {
                (start, end)
            };
            results.push((
                Interval::new(first, last, id),
                Vec::new(),
                Interval::new(s as i32, e as i32, id_of(&source)?),
            ));
        }
        Ok(results)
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
                let cigar = if store_cigar { cigar } else { Vec::new() };
                Ok(Some(record(*id, h, (*qs, *qe), target_id, cigar)))
            })
            .collect::<io::Result<_>>()?;
        results.extend(records.into_iter().flatten());
        Ok(results)
    }

    /// Without a minimum identity, the CIGARs come from the chain anchors
    /// (see [`anchor_cigar`]) and no homolog is realigned.
    fn query_placement(
        &self,
        target_id: u32,
        range_start: i32,
        range_end: i32,
        min_gap_compressed_identity: Option<f64>,
        sequence_index: Option<&UnifiedSequenceIndex>,
    ) -> io::Result<Vec<AdjustedInterval>> {
        if min_gap_compressed_identity.is_some() {
            return self.query(
                target_id,
                range_start,
                range_end,
                true,
                min_gap_compressed_identity,
                sequence_index,
                false,
            );
        }
        let len = self.syncmer_len();
        let mut results = vec![make_self_interval(target_id, range_start, range_end, true)];
        for (id, h, span, anchors) in self.homologs(target_id, range_start, range_end)? {
            let cigar = anchor_cigar(span, &h, &anchors, len);
            results.push(record(id, &h, span, target_id, cigar));
        }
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
        _: i32,
        _: i32,
        min_output_length: Option<i32>,
        store_cigar: bool,
        min_gap_compressed_identity: Option<f64>,
        _: Option<&UnifiedSequenceIndex>,
        _: bool,
        subset_filter: Option<&SubsetFilter>,
        _: bool,
    ) -> io::Result<Vec<AdjustedInterval>> {
        self.transitive(
            target_id,
            range_start,
            range_end,
            max_depth,
            masked_regions,
            min_output_length,
            store_cigar,
            min_gap_compressed_identity,
            subset_filter,
        )
    }

    fn query_transitive_bfs(
        &self,
        target_id: u32,
        range_start: i32,
        range_end: i32,
        masked_regions: Option<&FxHashMap<u32, SortedRanges>>,
        max_depth: u16,
        _: i32,
        _: i32,
        min_output_length: Option<i32>,
        store_cigar: bool,
        min_gap_compressed_identity: Option<f64>,
        _: Option<&UnifiedSequenceIndex>,
        _: bool,
        subset_filter: Option<&SubsetFilter>,
        _: bool,
    ) -> io::Result<Vec<AdjustedInterval>> {
        self.transitive(
            target_id,
            range_start,
            range_end,
            max_depth,
            masked_regions,
            min_output_length,
            store_cigar,
            min_gap_compressed_identity,
            subset_filter,
        )
    }

    /// Every homolog of the range (the whole sequence with `None`) with the
    /// span it covers as target coordinates.
    fn raw_alignments(
        &self,
        target_id: u32,
        range: Option<(i32, i32)>,
    ) -> io::Result<Vec<RawAlignmentInterval>> {
        let (start, end) = match range {
            Some(r) => r,
            None => (0, self.seq_index().len_of(target_id)? as i32),
        };
        let name = self.seq_index().name_of(target_id)?;
        let len = (self.wrapper.syng_index().params.k + self.wrapper.syng_index().params.w) as u64;
        let blocks = self
            .homologs(target_id, start, end)?
            .par_iter()
            .map(|(id, h, span, anchors)| {
                let cigar = self.realign(name, *span, h, anchors)?;
                Ok(cigar_blocks(&cigar, *span, h, len)
                    .into_iter()
                    .map(|((qs, qe), (hs, he))| RawAlignmentInterval {
                        target_start: qs as i32,
                        target_end: qe as i32,
                        query_id: *id,
                        query_start: hs as i32,
                        query_end: he as i32,
                        is_reverse: h.strand == '-',
                    })
                    .collect::<Vec<_>>())
            })
            .collect::<io::Result<Vec<_>>>()?;
        Ok(blocks.into_iter().flatten().collect())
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn anchor_cigar_spans_both_sides_on_the_reverse_strand() {
        let h = HomologousInterval {
            genome: "b".into(),
            start: 1000,
            end: 1300,
            strand: '-',
            cigar: None,
        };
        // homolog offsets 40 and 150 in the orientation of the range
        let anchors = [(1250, 50), (1140, 120)].map(|(t, q)| Anchor {
            query_pos: q,
            target_pos: t,
            node_id: 0,
        });
        let ops: Vec<(i32, char)> = anchor_cigar((0, 250), &h, &anchors, 10)
            .iter()
            .map(|op| (op.len(), op.op()))
            .collect();
        let expected = [
            (40, 'M'),
            (10, 'D'),
            (10, 'M'),
            (60, 'M'),
            (40, 'I'),
            (10, 'M'),
            (120, 'M'),
            (20, 'I'),
        ];
        assert_eq!(ops, expected);
    }
}
