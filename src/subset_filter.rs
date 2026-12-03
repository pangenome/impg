use crate::impg::AdjustedInterval;
use crate::impg_index::ImpgIndex;
use log::{debug, warn};
use rustc_hash::{FxHashMap, FxHashSet};
use std::io;

/// Filter for matching sequence names against a subset list
#[derive(Default)]
pub struct SubsetFilter {
    exact: FxHashSet<String>,
    normalized: FxHashSet<String>,
    sample_ids: FxHashSet<String>,
    sample_haps: FxHashMap<String, FxHashSet<String>>,
}

impl SubsetFilter {
    /// Returns the number of entries in the filter
    pub fn entry_count(&self) -> usize {
        self.exact.len()
    }

    /// Check if a sequence name matches the filter
    pub fn matches(&self, seq_name: &str) -> bool {
        if self.exact.contains(seq_name) {
            return true;
        }

        let no_coords = seq_name.split(':').next().unwrap_or(seq_name);
        if seq_name != no_coords && self.exact.contains(no_coords) {
            return true;
        }
        if self.normalized.contains(no_coords) {
            return true;
        }

        if self.matches_sample_keys(no_coords) {
            return true;
        }

        // As a fallback, try again on the raw sequence in case coordinates were not present
        self.matches_sample_keys(seq_name)
    }

    fn matches_sample_keys(&self, seq_name: &str) -> bool {
        if let Some((sample, hap)) = extract_sample_and_hap(seq_name) {
            if let Some(hap) = hap {
                if self
                    .sample_haps
                    .get(sample)
                    .is_some_and(|haps| haps.contains(hap))
                {
                    return true;
                }
            }

            if self.sample_ids.contains(sample) {
                return true;
            }
        }

        false
    }
}

/// Load a subset filter from a file
pub fn load_subset_filter(path: &str) -> io::Result<SubsetFilter> {
    let contents = std::fs::read_to_string(path).map_err(|e| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("Failed to read subset sequence list '{path}': {e}"),
        )
    })?;

    let filter = parse_subset_filter(&contents);
    if filter.entry_count() == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("Subset sequence list '{path}' did not contain any sequence names"),
        ));
    }

    Ok(filter)
}

/// Apply subset filter to overlapping intervals.
/// Retains target sequence and filters others based on the subset filter.
/// Logs statistics and warns if no comparison sequences remain.
pub fn apply_subset_filter(
    impg: &impl ImpgIndex,
    target_id: u32,
    overlaps: &mut Vec<AdjustedInterval>,
    filter: Option<&SubsetFilter>,
) {
    let Some(filter) = filter else { return };

    let before = overlaps.len();
    overlaps.retain(|(query_interval, _, _)| {
        query_interval.metadata == target_id
            || impg
                .seq_index()
                .get_name(query_interval.metadata)
                .is_some_and(|name| filter.matches(name))
    });

    let filtered_out = before.saturating_sub(overlaps.len());
    if filtered_out > 0 {
        debug!(
            "Filtered out {} sequences outside subset (target_id: {})",
            filtered_out, target_id
        );
    }

    if overlaps.len() <= 1 {
        warn!(
            "Subset filtering left no comparison sequences (target_id: {})",
            target_id
        );
    }
}

fn parse_subset_filter(contents: &str) -> SubsetFilter {
    let mut filter = SubsetFilter::default();

    for line in contents.lines() {
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }

        filter.exact.insert(trimmed.to_string());

        let no_coords = trimmed.split(':').next().unwrap_or(trimmed);
        filter.normalized.insert(no_coords.to_string());

        // A full PanSN name (sample#hap#contig) selects that contig only; a
        // shorter line selects a whole sample or haplotype.
        if no_coords.matches('#').count() >= 2 {
            continue;
        }
        if let Some((sample, hap)) = extract_sample_and_hap(no_coords) {
            if let Some(hap) = hap {
                self_insert_sample_hap(&mut filter.sample_haps, sample, hap);
            } else {
                filter.sample_ids.insert(sample.to_string());
            }
        }
    }

    filter
}

fn self_insert_sample_hap(
    sample_haps: &mut FxHashMap<String, FxHashSet<String>>,
    sample: &str,
    hap: &str,
) {
    if let Some(haps) = sample_haps.get_mut(sample) {
        haps.insert(hap.to_string());
    } else {
        let mut haps = FxHashSet::default();
        haps.insert(hap.to_string());
        sample_haps.insert(sample.to_string(), haps);
    }
}

fn extract_leading_digits(s: &str) -> Option<&str> {
    let digit_bytes = s
        .as_bytes()
        .iter()
        .take_while(|b| b.is_ascii_digit())
        .count();
    (digit_bytes > 0).then_some(&s[..digit_bytes])
}

fn extract_sample_and_hap(name: &str) -> Option<(&str, Option<&str>)> {
    if let Some(idx) = name.find("_hap") {
        let sample = &name[..idx];
        let hap = extract_leading_digits(&name[idx + 4..]);
        return Some((sample, hap));
    }

    if let Some((sample, rest)) = name.split_once('#') {
        let hap_fragment = rest.split('#').next().unwrap_or(rest);
        return Some((sample, (!hap_fragment.is_empty()).then_some(hap_fragment)));
    }

    if !name.contains(':') && !name.trim().is_empty() {
        return Some((name, None));
    }

    None
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_subset_filter_matches_variants() {
        let contents = "# comment\nchr1\nchr2\n\nchr1\t\n  chr3  \nHG00097_hap1_hprc_r2_v1.0.1\nHG00098#2#chr5\n";
        let filter = parse_subset_filter(contents);

        // Basic names and coordinate variants
        assert!(filter.matches("chr1"));
        assert!(filter.matches("chr1:10-20"));
        assert!(filter.matches("chr3"));

        // Sample + hap conversions
        assert!(filter.matches("HG00097#1#chr7"));
        assert!(filter.matches("HG00097#1"));

        // Exact hashed names
        assert!(filter.matches("HG00098#2#chr5"));
        assert!(!filter.matches("HG00098#1#chr5"));
        assert!(!filter.matches("HG00098#2#chr6"));
    }

    #[test]
    fn test_subset_filter_haplotype_names_are_exact() {
        let filter = parse_subset_filter("HG002#mat\nCHM13#0#chrX\n");
        assert!(filter.matches("HG002#mat#chr1"));
        assert!(!filter.matches("HG002#pat#chr1"));
        assert!(filter.matches("CHM13#0#chrX:0-100"));
        assert!(!filter.matches("CHM13#0#chr1"));
    }
}
