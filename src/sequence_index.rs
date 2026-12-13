use std::io;

use crate::agc_index::AgcIndex;
use crate::faidx::FastaIndex;

// Trait for sequence fetching from different sources
pub trait SequenceIndex {
    fn fetch_sequence(&self, seq_name: &str, start: i32, end: i32) -> io::Result<Vec<u8>>;
    fn get_sequence_length(&self, seq_name: &str) -> io::Result<usize>;
}

/// Validate a 0-based half-open sequence range and return the number of bases requested.
pub(crate) fn checked_range_len(
    seq_name: &str,
    start: i32,
    end: i32,
    source: &str,
) -> io::Result<usize> {
    if start < 0 || end < start {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("invalid range {start}-{end} for '{seq_name}' in {source}"),
        ));
    }
    Ok((end - start) as usize)
}

/// Format of a sequence file from its name: FASTA (.fa/.fasta/.fna, optionally .gz/.bgz) or AGC (.agc).
pub(crate) fn sequence_file_format(path: &str) -> io::Result<&'static str> {
    let plain = path
        .strip_suffix(".gz")
        .or_else(|| path.strip_suffix(".bgz"))
        .unwrap_or(path);
    if path.ends_with(".agc") {
        Ok("AGC")
    } else if [".fa", ".fasta", ".fna"].iter().any(|e| plain.ends_with(e)) {
        Ok("FASTA")
    } else {
        Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("Unsupported sequence file '{path}': expected FASTA (.fa/.fasta/.fna, optionally .gz/.bgz) or AGC (.agc)"),
        ))
    }
}

// Enum to hold either FASTA or AGC index
#[derive(Debug)]
pub enum UnifiedSequenceIndex {
    Fasta(FastaIndex),
    Agc(AgcIndex),
}

impl UnifiedSequenceIndex {
    pub fn from_files(files: &[String]) -> io::Result<Self> {
        if files.is_empty() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "No input files provided",
            ));
        }

        // Files may differ in extension (a.fa.gz, b.fasta.gz) but must share one format
        let format = sequence_file_format(&files[0])?;
        for file in &files[1..] {
            let other = sequence_file_format(file)?;
            if other != format {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!(
                        "Mixed file types not supported: '{}' is {format}, '{file}' is {other}",
                        files[0]
                    ),
                ));
            }
        }

        Ok(if format == "AGC" {
            UnifiedSequenceIndex::Agc(AgcIndex::build_from_files(files)?)
        } else {
            UnifiedSequenceIndex::Fasta(FastaIndex::build_from_files(files)?)
        })
    }
}

impl SequenceIndex for UnifiedSequenceIndex {
    fn fetch_sequence(&self, seq_name: &str, start: i32, end: i32) -> io::Result<Vec<u8>> {
        match self {
            UnifiedSequenceIndex::Fasta(index) => index.fetch_sequence(seq_name, start, end),
            UnifiedSequenceIndex::Agc(index) => index.fetch_sequence(seq_name, start, end),
        }
    }

    fn get_sequence_length(&self, seq_name: &str) -> io::Result<usize> {
        match self {
            UnifiedSequenceIndex::Fasta(index) => index.get_sequence_length(seq_name),
            UnifiedSequenceIndex::Agc(index) => index.get_sequence_length(seq_name),
        }
    }
}

// Implement for FastaIndex
impl SequenceIndex for FastaIndex {
    fn fetch_sequence(&self, seq_name: &str, start: i32, end: i32) -> io::Result<Vec<u8>> {
        FastaIndex::fetch_sequence(self, seq_name, start, end)
    }

    fn get_sequence_length(&self, seq_name: &str) -> io::Result<usize> {
        FastaIndex::get_sequence_length(self, seq_name)
    }
}

// Implement for AgcIndex
impl SequenceIndex for AgcIndex {
    fn fetch_sequence(&self, seq_name: &str, start: i32, end: i32) -> io::Result<Vec<u8>> {
        AgcIndex::fetch_sequence(self, seq_name, start, end)
    }

    fn get_sequence_length(&self, seq_name: &str) -> io::Result<usize> {
        AgcIndex::get_sequence_length(self, seq_name)
    }
}

#[cfg(test)]
mod tests {
    use super::sequence_file_format;

    #[test]
    fn sequence_file_format_ignores_fasta_extension_and_compression() {
        for path in ["a.fa", "b.fasta.gz", "c.fna.bgz", "d.fa.gz"] {
            assert_eq!(sequence_file_format(path).unwrap(), "FASTA");
        }
        assert_eq!(sequence_file_format("e.agc").unwrap(), "AGC");
        assert!(sequence_file_format("f.agc.gz").is_err());
        assert!(sequence_file_format("g.txt").is_err());
    }
}
