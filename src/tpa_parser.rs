//! TPA format parsing
//!
//! Handles parsing of TracePoint Alignment format (.tpa files) using the tpa crate.

use crate::alignment_record::{AlignmentRecord, Strand};
use crate::onealn::{OneAlnAlignment, TracepointModeData};
use crate::seqidx::SequenceIndex;
use log::debug;
use tpa::{TpaReader, TracepointData};

/// TPA file parser
pub struct TpaParser {
    file_path: String,
}

/// Error type for TPA parsing
#[derive(Debug)]
pub enum ParseErr {
    InvalidFormat(String),
}

impl std::fmt::Display for ParseErr {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            ParseErr::InvalidFormat(msg) => write!(f, "{}", msg),
        }
    }
}

impl std::error::Error for ParseErr {}

impl TpaParser {
    pub fn new(file_path: String) -> Result<Self, ParseErr> {
        Ok(TpaParser { file_path })
    }

    /// Read trace spacing from TPA header (max_complexity)
    pub fn read_trace_spacing(file_path: &str) -> Result<i64, ParseErr> {
        let reader = TpaReader::new_shallow(file_path).map_err(|e| {
            ParseErr::InvalidFormat(format!("Failed to open TPA file '{}': {}", file_path, e))
        })?;
        Ok(reader.header().max_complexity() as i64)
    }

    /// Parse all alignments from TPA file into AlignmentRecords.
    /// `threads` controls BGZF decompression parallelism (1 = single-threaded).
    pub fn parse_alignments(
        &self,
        seq_index: &mut SequenceIndex,
        threads: usize,
    ) -> Result<Vec<AlignmentRecord>, ParseErr> {
        let reader = TpaReader::new_streaming(&self.file_path)
            .map_err(|e| ParseErr::InvalidFormat(format!("Failed to open TPA file: {}", e)))?;

        let num_records = reader.num_records();
        let mut records = Vec::with_capacity(num_records);

        // Use sequential iteration (much faster than per-record random access)
        // String table is already loaded by new_streaming()
        let string_table = reader.string_table_ref();

        // Pre-register all sequences from the string table to avoid lookups in the loop
        let mut name_id_to_seq_id: Vec<Option<(u32, usize)>> = vec![None; string_table.len()];
        for name_id in 0..string_table.len() as u64 {
            if let Some((name, len)) = string_table.get_name_and_len(name_id) {
                let seq_id = seq_index.get_or_insert_id(name, Some(len as usize));
                name_id_to_seq_id[name_id as usize] = Some((seq_id, len as usize));
            }
        }

        let mut metadata_iter = reader.iter_record_metadata(threads).map_err(|e| {
            ParseErr::InvalidFormat(format!("Failed to create metadata iterator: {}", e))
        })?;
        let positioned = std::iter::from_fn(|| metadata_iter.next_with_position());
        for (record_id, result) in positioned.enumerate() {
            let (position, compact) = result.map_err(|e| {
                ParseErr::InvalidFormat(format!(
                    "Failed to read record metadata {}: {}",
                    record_id, e
                ))
            })?;

            let (query_id, _) =
                name_id_to_seq_id[compact.query_name_id as usize].ok_or_else(|| {
                    ParseErr::InvalidFormat(format!(
                        "Query name ID {} not found in string table",
                        compact.query_name_id
                    ))
                })?;
            let (target_id, _) =
                name_id_to_seq_id[compact.target_name_id as usize].ok_or_else(|| {
                    ParseErr::InvalidFormat(format!(
                        "Target name ID {} not found in string table",
                        compact.target_name_id
                    ))
                })?;

            let strand = if compact.strand == '-' {
                Strand::Reverse
            } else {
                Strand::Forward
            };

            // For TPA, coordinates are already in scaffold space (like PAF)
            let query_start = compact.query_start as usize;
            let query_end = compact.query_end as usize;
            let target_start = compact.target_start as usize;
            let target_end = compact.target_end as usize;

            let mut record = AlignmentRecord {
                query_id,
                query_start,
                query_end,
                target_id,
                target_start,
                target_end,
                strand_and_data_offset: position, // Record position in the file
                data_bytes: 0,                    // Tracepoints not loaded during indexing
            };
            // The top two bits hold the strand and the reversed flag
            if position >> 62 != 0 {
                return Err(ParseErr::InvalidFormat(format!(
                    "TPA record {} position {} needs more than 62 bits",
                    record_id, position
                )));
            }
            record.set_strand(strand);

            records.push(record);
        }

        debug!(
            "Parsed {} alignment records from TPA file: {}",
            records.len(),
            self.file_path
        );

        Ok(records)
    }

    /// Fetch the alignment at `position`, a record position from `parse_alignments`
    pub fn fetch_alignment(
        reader: &mut TpaReader,
        position: u64,
    ) -> Result<OneAlnAlignment, ParseErr> {
        let header = reader.header();
        let tp_type = header.tp_type();
        let complexity_metric = header.complexity_metric();
        let max_complexity = header.max_complexity();
        let distance = header.distance();

        let compact = reader.get_compact_record_at_offset(position).map_err(|e| {
            ParseErr::InvalidFormat(format!(
                "Failed to read the TPA record at {}: {}",
                position, e
            ))
        })?;

        let strand = compact.strand;

        // TPA coordinates are scaffold coordinates (like PAF), so contig_offset = 0
        let query_start = compact.query_start as i64;
        let query_end = compact.query_end as i64;
        let target_start = compact.target_start as i64;
        let target_end = compact.target_end as i64;

        let mut tracepoints = Vec::new();
        let mut trace_diffs = Vec::new();
        let mut query_deltas = Vec::new();

        // Derive the mode from the record payload, not only from the file header.
        // The two can disagree (old writers, mixed batches); trusting the header
        // routed `FastgaNoDiff` records into `Standard` with an empty
        // `query_deltas` vector, which then panicked on `query_deltas[idx]`.
        let is_fastga = matches!(
            compact.tracepoints,
            TracepointData::Fastga(_) | TracepointData::FastgaNoDiff(_)
        );

        match compact.tracepoints {
            TracepointData::Fastga(pairs) => {
                // Fastga: (num_diffs, target_delta)
                for (diffs, target_delta) in pairs {
                    tracepoints.push(target_delta as i64);
                    trace_diffs.push(diffs as i64);
                }
                // trace_spacing = max_complexity (fixed query spacing)
            }
            TracepointData::Standard(pairs) => {
                // Standard: (query_delta, target_delta)
                for (qd, td) in pairs {
                    tracepoints.push(td as i64);
                    query_deltas.push(qd as i64);
                }
                // trace_spacing = max_complexity (used as max_value for banded alignment)
            }
            TracepointData::Variable(pairs) => {
                // Variable: `(a_len, Some(b_len))` when the two axes differ,
                // `(len, None)` when they advance together (see the
                // `tracepoints` crate). `a` is the query axis, so it feeds
                // `query_deltas`; the target axis feeds `tracepoints`.
                for (a_len, b_len) in pairs {
                    query_deltas.push(a_len as i64);
                    tracepoints.push(b_len.unwrap_or(a_len) as i64);
                }
            }
            TracepointData::Mixed(items) => {
                for item in items {
                    match item {
                        tpa::MixedRepresentation::Tracepoint(a, b) => {
                            query_deltas.push(a as i64);
                            tracepoints.push(b as i64);
                        }
                        // A preserved CIGAR op is just a segment with a known
                        // axis advance. Dropping it desynchronised the two
                        // vectors and shifted every following segment.
                        tpa::MixedRepresentation::CigarOp(len, op) => {
                            let (query_advance, target_advance) = match op {
                                '=' | 'X' | 'M' => (len, len),
                                'I' => (len, 0),
                                'D' => (0, len),
                                other => {
                                    return Err(ParseErr::InvalidFormat(format!(
                                        "TPA record at {}: unsupported CIGAR op '{}' in mixed tracepoints",
                                        position, other
                                    )));
                                }
                            };
                            // Zero-length operation: no-op
                            if len == 0 {
                                continue;
                            }
                            query_deltas.push(query_advance as i64);
                            tracepoints.push(target_advance as i64);
                        }
                    }
                }
            }
            TracepointData::FastgaNoDiff(target_deltas) => {
                // Same as Fastga with the diff counts dropped. Reconstruction
                // re-aligns each segment, so a zero diff only costs the identity
                // estimate, which reports no mismatches for these alignments.
                for target_delta in target_deltas {
                    tracepoints.push(target_delta as i64);
                    trace_diffs.push(0);
                }
            }
        }

        if !is_fastga && query_deltas.len() != tracepoints.len() {
            return Err(ParseErr::InvalidFormat(format!(
                "TPA record at {}: {} tracepoints but {} query deltas (tracepoint type '{}')",
                position,
                tracepoints.len(),
                query_deltas.len(),
                tp_type.as_str()
            )));
        }

        let mode_data = if is_fastga {
            TracepointModeData::Fastga {
                diffs: trace_diffs,
                trace_spacing: max_complexity as i64,
            }
        } else {
            TracepointModeData::Standard {
                query_deltas,
                complexity_metric,
                max_complexity: max_complexity as i64,
                distance,
            }
        };

        Ok(OneAlnAlignment {
            query_name: String::new(),
            query_length: 0,
            query_contig_start: query_start,
            query_contig_end: query_end,
            query_contig_offset: 0, // PAF-style coords = scaffold coords
            target_name: String::new(),
            target_length: 0,
            target_contig_start: target_start,
            target_contig_end: target_end,
            target_contig_offset: 0,
            target_contig_len: 0,
            strand,
            differences: compact
                .alignment_block_len
                .checked_sub(compact.residue_matches)
                .ok_or_else(|| {
                    ParseErr::InvalidFormat(format!(
                        "TPA record at {}: {} residue matches exceed alignment block length {}",
                        position, compact.residue_matches, compact.alignment_block_len
                    ))
                })? as i64,
            tracepoints,
            mode_data,
        })
    }
}
