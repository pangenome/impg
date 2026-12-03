// src/multi_impg.rs
//! Multi-file IMPG index implementation.
//!
//! `MultiImpg` coordinates queries across multiple per-file `.impg` indices,
//! presenting a unified view while internally managing ID translation.

use crate::forest_map::ForestMap;
use crate::impg::{
    compact_sorted_ranges, compose_orientation, edge_key, make_self_interval, read_index_header,
    AdjustedInterval, CigarOp, EdgeKey, Impg, QueryMetadata, QueueRangeItem, SortedRanges,
};
use crate::impg_index::{push_raw_alignments, ImpgIndex, RawAlignmentInterval};
use crate::seqidx::SequenceIndex;
use crate::sequence_index::UnifiedSequenceIndex;
use crate::subset_filter::SubsetFilter;
use coitrees::{BasicCOITree, Interval};
use log::{debug, info, warn};
use rayon::prelude::*;
use rustc_hash::FxHashMap;
use serde::{Deserialize, Serialize};
use std::collections::VecDeque;
use std::fs::{self, File};
use std::io::{self, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::{Arc, RwLock};
use std::time::SystemTime;

/// Location of a tree within a specific sub-index.
#[derive(Debug, Clone)]
struct TreeLocation {
    /// Index into `sub_indices`
    index_idx: usize,
    /// Local target_id within that sub-index
    local_target_id: u32,
}

/// Serializable version of TreeLocation for cache.
#[derive(Debug, Clone, Serialize, Deserialize)]
struct TreeLocationSer {
    index_idx: u32,
    local_target_id: u32,
}

impl From<&TreeLocation> for TreeLocationSer {
    fn from(loc: &TreeLocation) -> Self {
        TreeLocationSer {
            index_idx: loc.index_idx as u32,
            local_target_id: loc.local_target_id,
        }
    }
}

impl From<TreeLocationSer> for TreeLocation {
    fn from(ser: TreeLocationSer) -> Self {
        TreeLocation {
            index_idx: ser.index_idx as usize,
            local_target_id: ser.local_target_id,
        }
    }
}

/// File entry for staleness detection in the cache manifest.
#[derive(Debug, Clone, Serialize, Deserialize)]
struct FileEntry {
    /// Path to the index file (relative or absolute as stored in list)
    path: String,
    /// File size in bytes
    size: u64,
    /// Modification time as duration since UNIX_EPOCH
    mtime_secs: u64,
}

/// Cache for MultiImpg unified data.
///
/// This cache stores precomputed unified sequence index, forest map, and
/// local-to-unified translation tables to speed up repeated queries with
/// the same set of per-file indices.
#[derive(Debug, Serialize, Deserialize)]
pub struct MultiImpgCache {
    /// Magic bytes for identification
    magic: [u8; 10],
    /// Version for format evolution
    version: u32,
    /// Manifest of index files for staleness detection
    manifest: Vec<FileEntry>,
    /// The alignment list file path (for auto-detection)
    list_file_path: String,
    /// Unified sequence index
    unified_seq_index: SequenceIndex,
    /// Unified forest map: target_id → list of tree locations
    unified_forest_map: Vec<(u32, Vec<TreeLocationSer>)>,
    /// Local-to-unified translation tables per index
    local_to_unified: Vec<Vec<u32>>,
}

const CACHE_MAGIC: &[u8; 10] = b"MIMPGCACH1";
const CACHE_VERSION: u32 = 1;

/// Metadata loaded from a per-file index header (seq_index + forest_map only).
struct IndexHeader {
    /// Sequence index from this file
    seq_index: SequenceIndex,
    /// Forest map from this file
    forest_map: ForestMap,
}

/// Multi-file IMPG index.
///
/// Coordinates queries across multiple per-file indices while presenting
/// a unified interface via the `ImpgIndex` trait.
pub struct MultiImpg {
    // ============ UNIFIED VIEW (what callers see) ============
    /// Unified sequence index: name ↔ unified_id
    pub seq_index: SequenceIndex,

    /// Unified forest map: unified_target_id → Vec<TreeLocation>
    /// Multiple indices may have trees for the same sequence
    forest_map: FxHashMap<u32, Vec<TreeLocation>>,

    // ============ PER-INDEX DATA (internal only) ============
    /// Per-index file paths
    index_paths: Vec<PathBuf>,

    /// Per-index alignment file paths
    alignment_files: Vec<String>,

    /// Per-index sequence files (if any)
    sequence_files: Vec<String>,

    /// Per-index ID translation: local_id → unified_id
    /// Uses Vec for O(1) indexed access since local IDs are dense 0..n
    local_to_unified: Vec<Vec<u32>>,

    /// Lazily-loaded sub-indices (only loaded when tree data is needed)
    sub_indices: RwLock<Vec<Option<Arc<Impg>>>>,
    /// Tree cache shared by all sub-indices
    tree_cache: Arc<RwLock<crate::impg::TreeCache>>,
}

impl MultiImpg {
    /// Load headers from multiple per-file indices and build unified mappings.
    ///
    /// This loads ONLY the headers (seq_index + forest_map) from each file,
    /// NOT the tree data. Trees are loaded on demand.
    pub fn load_from_files(
        index_paths: &[PathBuf],
        alignment_files: &[String],
        sequence_files: Option<&[String]>,
    ) -> std::io::Result<Self> {
        let num_indices = index_paths.len();
        // Load headers in parallel
        let headers: Vec<IndexHeader> = index_paths
            .par_iter()
            .zip(alignment_files.par_iter())
            .map(|(path, alignment_file)| {
                Self::load_header(path, alignment_file).map_err(|e| {
                    std::io::Error::new(
                        std::io::ErrorKind::InvalidData,
                        format!("Failed to load header from {:?}: {}", path, e),
                    )
                })
            })
            .collect::<std::io::Result<Vec<_>>>()?;

        // Build unified sequence index
        let mut unified_seq_index = SequenceIndex::new();
        let mut local_to_unified: Vec<Vec<u32>> = Vec::with_capacity(num_indices);

        for (header, path) in headers.iter().zip(index_paths) {
            // Pre-allocate Vec with capacity for all local IDs
            let mut l2u = Vec::with_capacity(header.seq_index.len());

            for local_id in 0..header.seq_index.len() as u32 {
                let invalid = |msg: String| {
                    std::io::Error::new(std::io::ErrorKind::InvalidData, format!("{path:?}: {msg}"))
                };
                let name = header
                    .seq_index
                    .get_name(local_id)
                    .ok_or_else(|| invalid(format!("no name for sequence id {local_id}")))?;
                let len = header
                    .seq_index
                    .get_len_from_id(local_id)
                    .ok_or_else(|| invalid(format!("sequence '{name}' has no length")))?;
                let unified_id = unified_seq_index
                    .get_or_insert_id_checked(name, len)
                    .map_err(|e| invalid(format!("disagrees with an earlier index: {e}")))?;
                l2u.push(unified_id);
            }

            local_to_unified.push(l2u);
        }

        // Build unified forest map
        let mut unified_forest_map: FxHashMap<u32, Vec<TreeLocation>> = FxHashMap::default();

        for (index_idx, header) in headers.iter().enumerate() {
            let l2u = &local_to_unified[index_idx];

            for &local_target_id in header.forest_map.entries.keys() {
                let unified_id = l2u[local_target_id as usize];
                if unified_id != u32::MAX {
                    unified_forest_map
                        .entry(unified_id)
                        .or_default()
                        .push(TreeLocation {
                            index_idx,
                            local_target_id,
                        });
                }
            }
        }

        info!(
            "Built unified index with {} sequences and {} targets",
            unified_seq_index.len(),
            unified_forest_map.len()
        );

        Ok(Self {
            seq_index: unified_seq_index,
            forest_map: unified_forest_map,
            index_paths: index_paths.to_vec(),
            alignment_files: alignment_files.to_vec(),
            sequence_files: sequence_files.map(|s| s.to_vec()).unwrap_or_default(),
            local_to_unified,
            sub_indices: RwLock::new(vec![None; num_indices]),
            tree_cache: Arc::new(RwLock::new(crate::impg::TreeCache::bounded(
                crate::impg::default_tree_cache_bytes(),
            ))),
        })
    }

    /// Load MultiImpg from a cache file if valid, or build from scratch.
    ///
    /// Auto-detects cache file as `{list_file}.multi_impg` and validates
    /// staleness before using. If cache is stale or missing, builds from
    /// scratch and saves a new cache.
    fn resolve_cache_path(alignment_files: &[String], list_file: &Path) -> PathBuf {
        let list_str = list_file.to_string_lossy();
        if list_str.starts_with("/proc/") || list_str.starts_with("/dev/fd/") {
            // Process substitution: derive deterministic cache path from alignment file paths
            use std::collections::hash_map::DefaultHasher;
            use std::hash::{Hash, Hasher};
            let mut hasher = DefaultHasher::new();
            for f in alignment_files {
                f.hash(&mut hasher);
            }
            let hash = hasher.finish();
            let dir = alignment_files
                .first()
                .and_then(|f| Path::new(f).parent())
                .unwrap_or(Path::new("."));
            let cache_file = dir.join(format!("impg_cache_{:016x}.multi_impg", hash));
            debug!(
                "Alignment list is a process substitution ({}), using deterministic cache: {}",
                list_str,
                cache_file.display()
            );
            cache_file
        } else {
            list_file.with_extension("multi_impg")
        }
    }

    pub fn load_with_cache(
        index_paths: &[PathBuf],
        alignment_files: &[String],
        sequence_files: Option<&[String]>,
        list_file: &Path,
    ) -> std::io::Result<Self> {
        let cache_path = Self::resolve_cache_path(alignment_files, list_file);

        // Try to load from cache
        if cache_path.exists() {
            match MultiImpgCache::load(&cache_path) {
                Ok(cache) => {
                    if cache.is_valid(index_paths, list_file)? {
                        return Self::from_cache(
                            cache,
                            index_paths,
                            alignment_files,
                            sequence_files,
                        );
                    } else {
                        info!("Cache stale, rebuilding...");
                    }
                }
                Err(e) => {
                    warn!(
                        "Failed to load cache {:?}: {}, rebuilding...",
                        cache_path, e
                    );
                }
            }
        }

        // Build from scratch
        let multi = Self::load_from_files(index_paths, alignment_files, sequence_files)?;

        // Save cache for next time
        if let Err(e) = multi.save_cache(&cache_path, list_file) {
            warn!("Failed to save cache {:?}: {}", cache_path, e);
        }

        Ok(multi)
    }

    /// Create MultiImpg from a validated cache.
    fn from_cache(
        cache: MultiImpgCache,
        index_paths: &[PathBuf],
        alignment_files: &[String],
        sequence_files: Option<&[String]>,
    ) -> std::io::Result<Self> {
        let num_indices = index_paths.len();

        // Convert serialized forest map back to FxHashMap<u32, Vec<TreeLocation>>
        let forest_map: FxHashMap<u32, Vec<TreeLocation>> = cache
            .unified_forest_map
            .into_iter()
            .map(|(target_id, locs)| {
                (
                    target_id,
                    locs.into_iter().map(TreeLocation::from).collect(),
                )
            })
            .collect();

        info!(
            "Loaded {} sequences and {} targets from cache",
            cache.unified_seq_index.len(),
            forest_map.len()
        );

        Ok(Self {
            seq_index: cache.unified_seq_index,
            forest_map,
            index_paths: index_paths.to_vec(),
            alignment_files: alignment_files.to_vec(),
            sequence_files: sequence_files.map(|s| s.to_vec()).unwrap_or_default(),
            local_to_unified: cache.local_to_unified,
            sub_indices: RwLock::new(vec![None; num_indices]),
            tree_cache: Arc::new(RwLock::new(crate::impg::TreeCache::bounded(
                crate::impg::default_tree_cache_bytes(),
            ))),
        })
    }

    /// Save the unified index data to a cache file.
    pub fn save_cache(&self, cache_path: &Path, list_file: &Path) -> std::io::Result<()> {
        // Build manifest from index files
        let manifest: Vec<FileEntry> = self
            .index_paths
            .iter()
            .map(|path| {
                let metadata = fs::metadata(path)?;
                let mtime = metadata
                    .modified()?
                    .duration_since(SystemTime::UNIX_EPOCH)
                    .map_err(std::io::Error::other)?;
                Ok(FileEntry {
                    path: path.to_string_lossy().to_string(),
                    size: metadata.len(),
                    mtime_secs: mtime.as_secs(),
                })
            })
            .collect::<std::io::Result<Vec<_>>>()?;

        // Convert forest_map to serializable format
        let unified_forest_map: Vec<(u32, Vec<TreeLocationSer>)> = self
            .forest_map
            .iter()
            .map(|(&target_id, locs)| (target_id, locs.iter().map(TreeLocationSer::from).collect()))
            .collect();

        let cache = MultiImpgCache {
            magic: *CACHE_MAGIC,
            version: CACHE_VERSION,
            manifest,
            list_file_path: list_file.to_string_lossy().to_string(),
            unified_seq_index: self.seq_index.clone(),
            unified_forest_map,
            local_to_unified: self.local_to_unified.clone(),
        };

        let file = File::create(cache_path)?;
        let mut writer = BufWriter::new(file);

        bincode::serde::encode_into_std_write(&cache, &mut writer, bincode::config::standard())
            .map_err(std::io::Error::other)?;

        writer.flush()?;
        Ok(())
    }

    /// Load only the header (seq_index + forest_map) from a single index file.
    fn load_header(path: &Path, alignment_file: &str) -> std::io::Result<IndexHeader> {
        let file = File::open(path)?;
        let mut reader = BufReader::new(file);
        let header = read_index_header(
            &mut reader,
            std::slice::from_ref(&alignment_file.to_string()),
            &path.to_string_lossy(),
            false,
        )?;
        Ok(IndexHeader {
            seq_index: header.seq_index,
            forest_map: header.forest_map,
        })
    }

    /// A loaded sub-index: a missing sub-index would drop homologs from the output.
    fn sub_index(&self, index_idx: usize) -> Arc<Impg> {
        self.get_sub_index(index_idx).unwrap_or_else(|e| {
            panic!("Failed to load sub-index {:?}: {e}", self.index_paths[index_idx])
        })
    }

    /// Get or load a sub-index.
    fn get_sub_index(&self, index_idx: usize) -> std::io::Result<Arc<Impg>> {
        // Fast path: check if already loaded
        {
            let indices = self.sub_indices.read().unwrap();
            if let Some(ref impg) = indices[index_idx] {
                return Ok(Arc::clone(impg));
            }
        }

        // Slow path: load the index
        let path = &self.index_paths[index_idx];
        let alignment_files = vec![self.alignment_files[index_idx].clone()];
        let seq_files = if self.sequence_files.is_empty() {
            None
        } else {
            Some(self.sequence_files.as_slice())
        };

        let file = File::open(path)?;
        let reader = BufReader::new(file);
        let impg = Impg::load_from_file(
            reader,
            &alignment_files,
            path.to_string_lossy().to_string(),
            seq_files,
        )?;
        // One cache for all sub-indices, not one budget per file
        let mut impg = impg;
        impg.share_tree_cache(Arc::clone(&self.tree_cache), index_idx as u32);
        let impg = Arc::new(impg);

        // Store in cache
        {
            let mut indices = self.sub_indices.write().unwrap();
            indices[index_idx] = Some(Arc::clone(&impg));
        }

        Ok(impg)
    }

    /// Translate an AdjustedInterval from local IDs to unified IDs.
    fn translate_to_unified(
        &self,
        interval: AdjustedInterval,
        index_idx: usize,
    ) -> Option<AdjustedInterval> {
        let (query_interval, cigar, target_interval) = interval;
        let l2u = &self.local_to_unified[index_idx];

        // Vec indexing with bounds check
        let unified_query_id = *l2u.get(query_interval.metadata as usize)?;
        let unified_target_id = *l2u.get(target_interval.metadata as usize)?;

        // Check for invalid sentinel values
        if unified_query_id == u32::MAX || unified_target_id == u32::MAX {
            return None;
        }

        Some((
            Interval {
                first: query_interval.first,
                last: query_interval.last,
                metadata: unified_query_id,
            },
            cigar,
            Interval {
                first: target_interval.first,
                last: target_interval.last,
                metadata: unified_target_id,
            },
        ))
    }

    /// Query all sub-indices that have trees for the given target.
    fn query_all_indices(
        &self,
        unified_target_id: u32,
        range_start: i32,
        range_end: i32,
        store_cigar: bool,
        min_gap_compressed_identity: Option<f64>,
        sequence_index: Option<&UnifiedSequenceIndex>,
        approximate_mode: bool,
    ) -> Vec<AdjustedInterval> {
        let locations = match self.forest_map.get(&unified_target_id) {
            Some(locs) => locs,
            None => {
                return vec![self.make_self_interval(
                    unified_target_id,
                    range_start,
                    range_end,
                    store_cigar,
                )]
            }
        };

        // Query all relevant sub-indices in parallel: every overlapping entry,
        // with its projection (None when it projects to nothing), its edge key
        // in unified ids and its sub-index
        let tagged: Vec<(Option<AdjustedInterval>, EdgeKey, usize, QueryMetadata, u32)> = locations
            .par_iter()
            .map(|loc| {
                let mut tagged = Vec::new();
                let l2u = &self.local_to_unified[loc.index_idx];
                self.sub_index(loc.index_idx).query_each(
                    loc.local_target_id,
                    range_start,
                    range_end,
                    store_cigar,
                    min_gap_compressed_identity,
                    sequence_index,
                    approximate_mode,
                    |result, metadata| {
                        let result = result.and_then(|r| self.translate_to_unified(r, loc.index_idx));
                        let mut key = edge_key(metadata);
                        key.0 = l2u[key.0 as usize];
                        tagged.push((result, key, loc.index_idx, metadata.clone(), loc.local_target_id));
                    },
                );
                tagged
            })
            .flatten()
            .collect();

        // An edge reached from two sub-indices (a reciprocal pair split across
        // two files, or one record in two files): keep the entry with the
        // lowest rank, as one index does when it builds its trees. The rank
        // covers the entries that project to nothing too: choosing among the
        // projections only found a homolog that one index does not.
        let mut by_edge: FxHashMap<EdgeKey, Vec<usize>> = FxHashMap::default();
        for (i, (_, key, _, _, _)) in tagged.iter().enumerate() {
            by_edge.entry(*key).or_default().push(i);
        }
        let mut keep = vec![true; tagged.len()];
        for entries in by_edge.values().filter(|entries| entries.len() > 1) {
            let ranks: Vec<_> = entries
                .iter()
                .map(|&i| {
                    let (_, _, index_idx, metadata, tree_id) = &tagged[i];
                    self.sub_index(*index_idx)
                        .collision_rank(metadata, *tree_id)
                        .unwrap_or_else(|e| panic!("Failed to rank an alignment entry: {e}"))
                })
                .collect();
            let best = (0..entries.len()).min_by(|&a, &b| ranks[a].cmp(&ranks[b])).unwrap();
            for (j, &i) in entries.iter().enumerate() {
                keep[i] = j == best;
            }
        }
        let mut final_results = vec![self.make_self_interval(
            unified_target_id,
            range_start,
            range_end,
            store_cigar,
        )];
        final_results.extend(
            tagged
                .into_iter()
                .zip(keep)
                .filter_map(|((result, _, _, _, _), keep)| result.filter(|_| keep)),
        );

        // Sort results for deterministic ordering (excluding the self-interval which should stay first)
        // Sort by: query_id, query_start, query_end, target_start, target_end
        if final_results.len() > 1 {
            let self_interval = final_results.remove(0);
            // The CIGAR breaks ties, so two records with the same endpoints
            // print in the same order whatever the file order
            final_results.sort_by(|a, b| {
                let a_key = (a.0.metadata, a.0.first, a.0.last, a.2.first, a.2.last);
                let b_key = (b.0.metadata, b.0.first, b.0.last, b.2.first, b.2.last);
                let ops = |c: &[CigarOp]| c.iter().map(|op| (op.len(), op.op())).collect::<Vec<_>>();
                a_key.cmp(&b_key).then_with(|| ops(&a.1).cmp(&ops(&b.1)))
            });
            final_results.insert(0, self_interval);
        }

        final_results
    }

    /// Create a self-referential interval for the query region.
    fn make_self_interval(
        &self,
        target_id: u32,
        range_start: i32,
        range_end: i32,
        store_cigar: bool,
    ) -> AdjustedInterval {
        make_self_interval(target_id, range_start, range_end, store_cigar)
    }
}

impl ImpgIndex for MultiImpg {
    fn seq_index(&self) -> &SequenceIndex {
        &self.seq_index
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
        Ok(self.query_all_indices(
            target_id,
            range_start,
            range_end,
            store_cigar,
            min_gap_compressed_identity,
            sequence_index,
            approximate_mode,
        ))
    }

    fn query_with_cache(
        &self,
        target_id: u32,
        range_start: i32,
        range_end: i32,
        store_cigar: bool,
        min_gap_compressed_identity: Option<f64>,
        sequence_index: Option<&UnifiedSequenceIndex>,
        _cigar_cache: &FxHashMap<(u32, u64), Vec<CigarOp>>,
        approximate_mode: bool,
    ) -> io::Result<Vec<AdjustedInterval>> {
        // For MultiImpg, we don't use the shared cache since each sub-index
        // has its own file offsets. Just do a normal query.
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
        _target_id: u32,
        _range_start: i32,
        _range_end: i32,
        _min_gap_compressed_identity: Option<f64>,
        _sequence_index: Option<&UnifiedSequenceIndex>,
        _cache: &mut FxHashMap<(u32, u64), Vec<CigarOp>>,
    ) {
        // For MultiImpg, CIGAR caching is not implemented since each sub-index
        // has different file offsets. This is a no-op.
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
        // Transitive query implementation using DFS with deterministic ordering
        Ok(self.transitive_query_impl(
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
            true, // use_dfs
        ))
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
        // Transitive query implementation using BFS with deterministic ordering
        Ok(self.transitive_query_impl(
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
            false, // use_dfs
        ))
    }

    fn get_or_load_tree(&self, target_id: u32) -> Option<Arc<BasicCOITree<QueryMetadata, u32>>> {
        // For MultiImpg, we can't return a single tree since multiple indices
        // may have data for the same target. Return None and let callers use query().
        // This is only used by stats and similarity commands which may need adaptation.

        // Try to get a tree from any sub-index that has this target
        let locations = self.forest_map.get(&target_id)?;

        // Get the first location and try to load its tree
        let loc = locations.first()?;
        let local_target_id = loc.local_target_id;

        let impg = self.get_sub_index(loc.index_idx).ok()?;
        impg.get_or_load_tree(local_target_id)
    }

    fn target_ids(&self) -> Vec<u32> {
        self.forest_map.keys().copied().collect()
    }

    fn remove_cached_tree(&self, _target_id: u32) {
        // For MultiImpg, we don't cache trees at this level.
        // Sub-indices manage their own tree caches.
    }

    fn num_targets(&self) -> usize {
        self.forest_map.len()
    }

    fn sequence_files(&self) -> &[String] {
        &self.sequence_files
    }

    fn raw_alignments(
        &self,
        target_id: u32,
        range: Option<(i32, i32)>,
    ) -> io::Result<Vec<RawAlignmentInterval>> {
        // Every sub-index holding a tree for this target contributes, with its
        // local query ids translated to unified ones
        let mut out = Vec::new();
        for loc in self.forest_map.get(&target_id).into_iter().flatten() {
            let impg = self.get_sub_index(loc.index_idx).map_err(|e| {
                io::Error::new(
                    e.kind(),
                    format!(
                        "Failed to load sub-index {:?}: {e}",
                        self.index_paths[loc.index_idx]
                    ),
                )
            })?;
            if let Some(tree) = impg.get_or_load_tree(loc.local_target_id) {
                let l2u = &self.local_to_unified[loc.index_idx];
                let unified = |id: u32| l2u.get(id as usize).copied().filter(|&u| u != u32::MAX);
                push_raw_alignments(&tree, range, unified, &mut out);
            }
        }
        Ok(out)
    }
}

impl MultiImpg {
    /// Internal implementation of transitive queries.
    ///
    /// Matches the behavior of `Impg::query_transitive_dfs` and `Impg::query_transitive_bfs`,
    /// including min_distance_between_ranges checks and stack merging.
    fn transitive_query_impl(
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
        use_dfs: bool,
    ) -> Vec<AdjustedInterval> {
        // Initialize visited ranges
        let mut visited_ranges: FxHashMap<u32, SortedRanges> = if let Some(m) = masked_regions {
            m.iter().map(|(&k, v)| (k, v.clone())).collect()
        } else {
            (0..self.seq_index.len() as u32)
                .into_par_iter()
                .map(|id| (id, SortedRanges::new()))
                .collect()
        };

        // Filter input range
        let filtered_input_range = visited_ranges
            .entry(target_id)
            .or_insert_with(SortedRanges::new)
            .insert((range_start, range_end));

        let mut results = Vec::new();
        let mut stack: VecDeque<(u32, i32, i32, u16, bool)> = VecDeque::new();

        // Add filtered input ranges
        for (filtered_start, filtered_end) in filtered_input_range {
            results.push(self.make_self_interval(
                target_id,
                filtered_start,
                filtered_end,
                store_cigar,
            ));

            if (filtered_start - filtered_end).abs() >= min_transitive_len {
                stack.push_back((target_id, filtered_start, filtered_end, 0, false));
            }
        }

        while let Some((
            current_target_id,
            current_start,
            current_end,
            current_depth,
            current_rev,
        )) = if use_dfs {
            stack.pop_back() // DFS: pop from back (LIFO) - O(1)
        } else {
            stack.pop_front() // BFS: pop from front (FIFO) - O(1) with VecDeque
        } {
            if max_depth > 0 && current_depth >= max_depth {
                continue;
            }

            debug!(
                "Transitive query: {}:{}-{}, depth={}",
                self.seq_index.get_name(current_target_id).unwrap_or("?"),
                current_start,
                current_end,
                current_depth
            );

            // Query all sub-indices for this region
            let step_results = self.query_all_indices(
                current_target_id,
                current_start,
                current_end,
                store_cigar,
                min_gap_compressed_identity,
                sequence_index,
                approximate_mode,
            );

            // Process results - matches original Impg behavior
            for mut result in step_results {
                let query_id = result.0.metadata;

                // Skip self-referential results
                if query_id == current_target_id {
                    continue;
                }

                // Apply subset filter if provided (always keep original target)
                if let Some(filter) = subset_filter {
                    if query_id != target_id {
                        if let Some(name) = self.seq_index.get_name(query_id) {
                            if !filter.matches(name) {
                                continue;
                            }
                        }
                    }
                }

                // Normalize coordinates
                let (adjusted_query_start, adjusted_query_end) = if result.0.first <= result.0.last
                {
                    (result.0.first, result.0.last)
                } else {
                    (result.0.last, result.0.first)
                };

                let length = (result.0.last - result.0.first).abs();
                let query_rev = compose_orientation(&mut result.0, current_rev, compose_strand);

                // Add to results only if it passes min_output_length filter
                let should_add_to_output = if let Some(min_len) = min_output_length {
                    length >= min_len
                } else {
                    true
                };
                if should_add_to_output {
                    results.push(result);
                }

                // Only add non-overlapping portions to the stack for further exploration
                let ranges = visited_ranges
                    .entry(query_id)
                    .or_insert_with(SortedRanges::new);

                let new_ranges = ranges.insert_with_boundary_snap(
                    (adjusted_query_start, adjusted_query_end),
                    min_distance_between_ranges,
                );

                // Add non-overlapping portions to stack
                for (new_start, new_end) in new_ranges {
                    if (new_end - new_start).abs() >= min_transitive_len {
                        stack.push_back((
                            query_id,
                            new_start,
                            new_end,
                            current_depth + 1,
                            query_rev,
                        ));
                    }
                }
            }

            // Merge contiguous/overlapping ranges with same sequence_id (matches original)
            let slice = stack.make_contiguous();
            slice.sort_by_key(QueueRangeItem::key_start);
            let new_len = compact_sorted_ranges(slice);
            stack.truncate(new_len);
        }

        results
    }
}

impl MultiImpgCache {
    /// Load a cache from disk.
    pub fn load(path: &Path) -> std::io::Result<Self> {
        let file = File::open(path)?;
        let mut reader = BufReader::new(file);

        let cache: MultiImpgCache =
            bincode::serde::decode_from_std_read(&mut reader, bincode::config::standard())
                .map_err(|e| {
                    std::io::Error::new(
                        std::io::ErrorKind::InvalidData,
                        format!("Failed to decode cache: {e}"),
                    )
                })?;

        // Verify magic and version
        if &cache.magic != CACHE_MAGIC {
            return Err(std::io::Error::new(
                std::io::ErrorKind::InvalidData,
                "Invalid cache magic bytes",
            ));
        }
        if cache.version != CACHE_VERSION {
            return Err(std::io::Error::new(
                std::io::ErrorKind::InvalidData,
                format!(
                    "Unsupported cache version: {} (expected {})",
                    cache.version, CACHE_VERSION
                ),
            ));
        }

        Ok(cache)
    }

    /// Check if the cache is still valid (not stale).
    ///
    /// The cache is valid if:
    /// 1. All listed index files still exist
    /// 2. No index file has been modified (mtime + size check)
    /// 3. The list of files matches exactly
    pub fn is_valid(&self, index_paths: &[PathBuf], _list_file: &Path) -> std::io::Result<bool> {
        // Check file list length matches
        if self.manifest.len() != index_paths.len() {
            debug!(
                "Cache invalid: manifest has {} files, but {} index paths provided",
                self.manifest.len(),
                index_paths.len()
            );
            return Ok(false);
        }

        // Check each file's path, mtime, and size
        for (entry, path) in self.manifest.iter().zip(index_paths) {
            let path_str = path.to_string_lossy().to_string();
            if entry.path != path_str {
                debug!(
                    "Cache invalid: path mismatch '{}' vs '{}'",
                    entry.path, path_str
                );
                return Ok(false);
            }

            let metadata = match fs::metadata(path) {
                Ok(m) => m,
                Err(_) => {
                    debug!("Cache invalid: file not found '{}'", path_str);
                    return Ok(false);
                }
            };

            if metadata.len() != entry.size {
                debug!(
                    "Cache invalid: size mismatch for '{}' ({} vs {})",
                    path_str,
                    metadata.len(),
                    entry.size
                );
                return Ok(false);
            }

            let mtime = metadata
                .modified()?
                .duration_since(SystemTime::UNIX_EPOCH)
                .map_err(std::io::Error::other)?;

            if mtime.as_secs() != entry.mtime_secs {
                debug!(
                    "Cache invalid: mtime mismatch for '{}' ({} vs {})",
                    path_str,
                    mtime.as_secs(),
                    entry.mtime_secs
                );
                return Ok(false);
            }
        }

        Ok(true)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_resolve_cache_path_empty_alignment_files_proc_path_no_panic() {
        let path = MultiImpg::resolve_cache_path(&[], Path::new("/proc/self/fd/99"));
        let name = path.file_name().unwrap().to_string_lossy();
        assert!(name.starts_with("impg_cache_"));
        assert!(name.ends_with(".multi_impg"));
    }
}
