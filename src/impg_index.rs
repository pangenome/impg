// src/impg_index.rs
//! Trait abstraction for IMPG index operations.
//!
//! This trait allows both single-file `Impg` and multi-file `MultiImpg` to provide
//! the same interface to query commands, making the multi-index logic invisible
//! to callers.

use crate::alignment_record::Strand;
use crate::impg::{AdjustedInterval, CigarOp, Impg, QueryMetadata, SortedRanges};
use crate::multi_impg::MultiImpg;
use crate::seqidx::SequenceIndex;
use crate::sequence_index::UnifiedSequenceIndex;
use crate::subset_filter::SubsetFilter;
use coitrees::{BasicCOITree, IntervalTree};
use rustc_hash::FxHashMap;
use std::{io, sync::Arc};

/// One alignment entry of an interval tree, with the coordinates stored in the
/// index: no CIGAR is read and nothing is projected.
#[derive(Debug, Clone)]
pub struct RawAlignmentInterval {
    pub target_start: i32,
    pub target_end: i32,
    pub query_id: u32,
    pub query_start: i32,
    pub query_end: i32,
    pub is_reverse: bool,
}

/// Append the entries of `tree` that overlap `range` (all entries with `None`)
/// to `out`, translating query ids with `map_query_id`. Entries it maps to
/// `None` are left out.
pub(crate) fn push_raw_alignments(
    tree: &BasicCOITree<QueryMetadata, u32>,
    range: Option<(i32, i32)>,
    map_query_id: impl Fn(u32) -> Option<u32>,
    out: &mut Vec<RawAlignmentInterval>,
) {
    let mut push = |first: i32, last: i32, metadata: &QueryMetadata| {
        if let Some(query_id) = map_query_id(metadata.query_id()) {
            out.push(RawAlignmentInterval {
                target_start: first,
                target_end: last,
                query_id,
                query_start: metadata.query_start(),
                query_end: metadata.query_end(),
                is_reverse: metadata.strand() == Strand::Reverse,
            });
        }
    };
    match range {
        Some((start, end)) => tree.query(start, end, |iv| push(iv.first, iv.last, &iv.metadata)),
        None => tree
            .iter()
            .for_each(|iv| push(iv.first, iv.last, iv.metadata)),
    }
}

/// Trait for IMPG index operations.
///
/// Both `Impg` (single-file) and `MultiImpg` (multi-file) implement this trait,
/// allowing query commands to work transparently with either.
pub trait ImpgIndex: Send + Sync {
    /// Get a reference to the sequence index (unified for MultiImpg).
    fn seq_index(&self) -> &SequenceIndex;

    /// Query a single region without transitivity.
    fn query(
        &self,
        target_id: u32,
        range_start: i32,
        range_end: i32,
        store_cigar: bool,
        min_gap_compressed_identity: Option<f64>,
        sequence_index: Option<&UnifiedSequenceIndex>,
        approximate_mode: bool,
    ) -> io::Result<Vec<AdjustedInterval>>;

    /// Records of `[range_start, range_end)` as `query` returns them, with
    /// CIGARs used only to place points of one side on the other. An index
    /// may build them from data coarser than an alignment (a SYNG index from
    /// its chain anchors, without realigning). Defaults to `query` with
    /// CIGARs.
    fn query_placement(
        &self,
        target_id: u32,
        range_start: i32,
        range_end: i32,
        min_gap_compressed_identity: Option<f64>,
        sequence_index: Option<&UnifiedSequenceIndex>,
    ) -> io::Result<Vec<AdjustedInterval>> {
        self.query(
            target_id,
            range_start,
            range_end,
            true,
            min_gap_compressed_identity,
            sequence_index,
            false,
        )
    }

    /// Query with pre-populated CIGAR cache for efficiency.
    /// Query a range, reusing cached CIGARs. With `approximate_mode` the
    /// projection interpolates from the segment boundaries instead, and no
    /// CIGAR or sequence is read.
    #[allow(clippy::too_many_arguments)]
    fn query_with_cache(
        &self,
        target_id: u32,
        range_start: i32,
        range_end: i32,
        store_cigar: bool,
        min_gap_compressed_identity: Option<f64>,
        sequence_index: Option<&UnifiedSequenceIndex>,
        cigar_cache: &FxHashMap<(u32, u64), Vec<CigarOp>>,
        approximate_mode: bool,
    ) -> io::Result<Vec<AdjustedInterval>>;

    /// Populate CIGAR cache for a region.
    fn populate_cigar_cache(
        &self,
        target_id: u32,
        range_start: i32,
        range_end: i32,
        min_gap_compressed_identity: Option<f64>,
        sequence_index: Option<&UnifiedSequenceIndex>,
        cache: &mut FxHashMap<(u32, u64), Vec<CigarOp>>,
    );

    /// Transitive query using depth-first search.
    fn query_transitive_dfs(
        &self,
        target_id: u32,
        range_start: i32,
        range_end: i32,
        masked_regions: Option<&FxHashMap<u32, SortedRanges>>,
        max_depth: u16,
        min_transitive_len: i32,
        min_distance_between_ranges: i32,
        min_output_length: Option<i32>,
        store_cigar: bool,
        min_gap_compressed_identity: Option<f64>,
        sequence_index: Option<&UnifiedSequenceIndex>,
        approximate_mode: bool,
        subset_filter: Option<&SubsetFilter>,
        compose_strand: bool,
    ) -> io::Result<Vec<AdjustedInterval>>;

    /// Transitive query using breadth-first search.
    fn query_transitive_bfs(
        &self,
        target_id: u32,
        range_start: i32,
        range_end: i32,
        masked_regions: Option<&FxHashMap<u32, SortedRanges>>,
        max_depth: u16,
        min_transitive_len: i32,
        min_distance_between_ranges: i32,
        min_output_length: Option<i32>,
        store_cigar: bool,
        min_gap_compressed_identity: Option<f64>,
        sequence_index: Option<&UnifiedSequenceIndex>,
        approximate_mode: bool,
        subset_filter: Option<&SubsetFilter>,
        compose_strand: bool,
    ) -> io::Result<Vec<AdjustedInterval>>;

    /// Get or load an interval tree for a target sequence.
    fn get_or_load_tree(&self, target_id: u32) -> Option<Arc<BasicCOITree<QueryMetadata, u32>>>;

    /// Get all target IDs that have interval trees (for iteration).
    fn target_ids(&self) -> Vec<u32>;

    /// Remove a cached tree from memory (for memory management).
    fn remove_cached_tree(&self, target_id: u32);

    /// Whether `remove_cached_tree(target_id)` can be undone by loading the
    /// tree again.
    ///
    /// A caller that walks every tree twice (`impg stats` does) may only evict
    /// a tree it can get back. An index held in memory cannot: it has no file
    /// to read the tree from.
    fn can_reload_tree(&self, target_id: u32) -> bool {
        let _ = target_id;
        true
    }

    /// Get number of targets with trees.
    fn num_targets(&self) -> usize {
        self.target_ids().len()
    }

    /// Get the sequence files (FASTA/AGC) associated with this index.
    fn sequence_files(&self) -> &[String];

    /// Alignment entries stored for `target_id` that overlap `range` (all of
    /// them with `None`), with their indexed coordinates and query ids in this
    /// index's sequence ids. Reads no CIGAR, so it is much cheaper than `query`.
    fn raw_alignments(
        &self,
        target_id: u32,
        range: Option<(i32, i32)>,
    ) -> io::Result<Vec<RawAlignmentInterval>> {
        let mut out = Vec::new();
        if let Some(tree) = self.get_or_load_tree(target_id) {
            push_raw_alignments(&tree, range, Some, &mut out);
        }
        Ok(out)
    }

    /// Access the underlying `SyngIndex` if this implementation is
    /// backed by syng (`SyngImpgWrapper`). Used by the syng-native
    /// graph engine to re-query anchor chains for anchor-seeded
    /// gap-only BiWFA. Default returns `None` so alignment-backed
    /// implementations don't need to implement this.
    fn syng_index_ref(&self) -> Option<&crate::syng::SyngIndex> {
        None
    }
}

/// Enum wrapper that can hold either a single `Impg` or a `MultiImpg`.
///
/// This allows the CLI to work with either index type without changing
/// function signatures throughout the codebase.
pub enum ImpgWrapper {
    Single(Impg),
    Multi(MultiImpg),
}

impl ImpgWrapper {
    /// Create a wrapper from a single Impg
    pub fn from_single(impg: Impg) -> Self {
        ImpgWrapper::Single(impg)
    }

    /// Create a wrapper from a MultiImpg
    pub fn from_multi(multi: MultiImpg) -> Self {
        ImpgWrapper::Multi(multi)
    }

    /// Get a reference to the inner Impg if this is a Single variant.
    /// Returns None for Multi variant.
    pub fn as_single(&self) -> Option<&Impg> {
        match self {
            ImpgWrapper::Single(impg) => Some(impg),
            ImpgWrapper::Multi(_) => None,
        }
    }
}

impl ImpgIndex for ImpgWrapper {
    fn seq_index(&self) -> &SequenceIndex {
        match self {
            ImpgWrapper::Single(impg) => impg.seq_index(),
            ImpgWrapper::Multi(multi) => multi.seq_index(),
        }
    }

    fn query(
        &self,
        target_id: u32,
        range_start: i32,
        range_end: i32,
        store_cigar: bool,
        min_gap_compressed_identity: Option<f64>,
        sequence_index: Option<&UnifiedSequenceIndex>,
        approximate_mode: bool,
    ) -> io::Result<Vec<AdjustedInterval>> {
        match self {
            ImpgWrapper::Single(impg) => Ok(impg.query(
                target_id,
                range_start,
                range_end,
                store_cigar,
                min_gap_compressed_identity,
                sequence_index,
                approximate_mode,
            )),
            ImpgWrapper::Multi(multi) => ImpgIndex::query(
                multi,
                target_id,
                range_start,
                range_end,
                store_cigar,
                min_gap_compressed_identity,
                sequence_index,
                approximate_mode,
            ),
        }
    }

    fn query_with_cache(
        &self,
        target_id: u32,
        range_start: i32,
        range_end: i32,
        store_cigar: bool,
        min_gap_compressed_identity: Option<f64>,
        sequence_index: Option<&UnifiedSequenceIndex>,
        cigar_cache: &FxHashMap<(u32, u64), Vec<CigarOp>>,
        approximate_mode: bool,
    ) -> io::Result<Vec<AdjustedInterval>> {
        match self {
            ImpgWrapper::Single(impg) => Ok(impg.query_with_cache(
                target_id,
                range_start,
                range_end,
                store_cigar,
                min_gap_compressed_identity,
                sequence_index,
                cigar_cache,
                approximate_mode,
            )),
            ImpgWrapper::Multi(multi) => ImpgIndex::query_with_cache(
                multi,
                target_id,
                range_start,
                range_end,
                store_cigar,
                min_gap_compressed_identity,
                sequence_index,
                cigar_cache,
                approximate_mode,
            ),
        }
    }

    fn populate_cigar_cache(
        &self,
        target_id: u32,
        range_start: i32,
        range_end: i32,
        min_gap_compressed_identity: Option<f64>,
        sequence_index: Option<&UnifiedSequenceIndex>,
        cache: &mut FxHashMap<(u32, u64), Vec<CigarOp>>,
    ) {
        match self {
            ImpgWrapper::Single(impg) => impg.populate_cigar_cache(
                target_id,
                range_start,
                range_end,
                min_gap_compressed_identity,
                sequence_index,
                cache,
            ),
            ImpgWrapper::Multi(multi) => multi.populate_cigar_cache(
                target_id,
                range_start,
                range_end,
                min_gap_compressed_identity,
                sequence_index,
                cache,
            ),
        }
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
        min_output_length: Option<i32>,
        store_cigar: bool,
        min_gap_compressed_identity: Option<f64>,
        sequence_index: Option<&UnifiedSequenceIndex>,
        approximate_mode: bool,
        subset_filter: Option<&SubsetFilter>,
        compose_strand: bool,
    ) -> io::Result<Vec<AdjustedInterval>> {
        match self {
            ImpgWrapper::Single(impg) => Ok(impg.query_transitive_dfs(
                target_id,
                range_start,
                range_end,
                masked_regions,
                max_depth,
                min_transitive_len,
                min_distance_between_ranges,
                min_output_length,
                store_cigar,
                min_gap_compressed_identity,
                sequence_index,
                approximate_mode,
                subset_filter,
                compose_strand,
            )),
            ImpgWrapper::Multi(multi) => ImpgIndex::query_transitive_dfs(
                multi,
                target_id,
                range_start,
                range_end,
                masked_regions,
                max_depth,
                min_transitive_len,
                min_distance_between_ranges,
                min_output_length,
                store_cigar,
                min_gap_compressed_identity,
                sequence_index,
                approximate_mode,
                subset_filter,
                compose_strand,
            ),
        }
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
        min_output_length: Option<i32>,
        store_cigar: bool,
        min_gap_compressed_identity: Option<f64>,
        sequence_index: Option<&UnifiedSequenceIndex>,
        approximate_mode: bool,
        subset_filter: Option<&SubsetFilter>,
        compose_strand: bool,
    ) -> io::Result<Vec<AdjustedInterval>> {
        match self {
            ImpgWrapper::Single(impg) => Ok(impg.query_transitive_bfs(
                target_id,
                range_start,
                range_end,
                masked_regions,
                max_depth,
                min_transitive_len,
                min_distance_between_ranges,
                min_output_length,
                store_cigar,
                min_gap_compressed_identity,
                sequence_index,
                approximate_mode,
                subset_filter,
                compose_strand,
            )),
            ImpgWrapper::Multi(multi) => ImpgIndex::query_transitive_bfs(
                multi,
                target_id,
                range_start,
                range_end,
                masked_regions,
                max_depth,
                min_transitive_len,
                min_distance_between_ranges,
                min_output_length,
                store_cigar,
                min_gap_compressed_identity,
                sequence_index,
                approximate_mode,
                subset_filter,
                compose_strand,
            ),
        }
    }

    fn get_or_load_tree(&self, target_id: u32) -> Option<Arc<BasicCOITree<QueryMetadata, u32>>> {
        match self {
            ImpgWrapper::Single(impg) => impg.get_or_load_tree(target_id),
            ImpgWrapper::Multi(multi) => multi.get_or_load_tree(target_id),
        }
    }

    fn target_ids(&self) -> Vec<u32> {
        match self {
            ImpgWrapper::Single(impg) => impg.target_ids(),
            ImpgWrapper::Multi(multi) => multi.target_ids(),
        }
    }

    fn remove_cached_tree(&self, target_id: u32) {
        match self {
            ImpgWrapper::Single(impg) => impg.remove_cached_tree(target_id),
            ImpgWrapper::Multi(multi) => multi.remove_cached_tree(target_id),
        }
    }

    fn can_reload_tree(&self, target_id: u32) -> bool {
        // This wrapper must forward every trait method it can answer more
        // precisely than the default, or the default silently wins here.
        match self {
            ImpgWrapper::Single(impg) => ImpgIndex::can_reload_tree(impg, target_id),
            ImpgWrapper::Multi(multi) => ImpgIndex::can_reload_tree(multi, target_id),
        }
    }

    fn num_targets(&self) -> usize {
        match self {
            ImpgWrapper::Single(impg) => impg.num_targets(),
            ImpgWrapper::Multi(multi) => multi.num_targets(),
        }
    }

    fn sequence_files(&self) -> &[String] {
        match self {
            ImpgWrapper::Single(impg) => impg.sequence_files(),
            ImpgWrapper::Multi(multi) => multi.sequence_files(),
        }
    }

    fn raw_alignments(
        &self,
        target_id: u32,
        range: Option<(i32, i32)>,
    ) -> io::Result<Vec<RawAlignmentInterval>> {
        match self {
            ImpgWrapper::Single(impg) => impg.raw_alignments(target_id, range),
            ImpgWrapper::Multi(multi) => multi.raw_alignments(target_id, range),
        }
    }
}
