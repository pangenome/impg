use rustc_hash::FxHashMap;
use serde::{Deserialize, Serialize};
use std::io;

#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct SequenceIndex {
    pub name_to_id: FxHashMap<String, u32>,
    id_to_name: FxHashMap<u32, String>,
    id_to_len: FxHashMap<u32, usize>,
    next_id: u32,
}

impl SequenceIndex {
    pub fn new() -> Self {
        SequenceIndex {
            name_to_id: FxHashMap::default(),
            id_to_name: FxHashMap::default(),
            id_to_len: FxHashMap::default(),
            next_id: 0,
        }
    }

    pub fn get_or_insert_id(&mut self, name: &str, length: Option<usize>) -> u32 {
        let id = *self.name_to_id.entry(name.to_owned()).or_insert_with(|| {
            let id = self.next_id;
            self.id_to_name.insert(id, name.to_owned());
            self.next_id += 1;
            id
        });

        if let Some(len) = length {
            self.id_to_len.entry(id).or_insert(len);
        }

        id
    }

    /// `get_or_insert_id` with a known length: a name seen before with another
    /// length is an error, not a silent keep-the-first.
    pub fn get_or_insert_id_checked(&mut self, name: &str, length: usize) -> Result<u32, String> {
        let id = self.get_or_insert_id(name, Some(length));
        match self.id_to_len.get(&id) {
            Some(&known) if known != length => Err(format!(
                "sequence '{name}' has length {known} in one record and {length} in another"
            )),
            _ => Ok(id),
        }
    }

    pub fn get_id(&self, name: &str) -> Option<u32> {
        self.name_to_id.get(name).copied()
    }

    pub fn get_name(&self, id: u32) -> Option<&str> {
        self.id_to_name.get(&id).map(|s| s.as_str())
    }

    pub fn get_len_from_id(&self, id: u32) -> Option<usize> {
        self.id_to_len.get(&id).copied()
    }

    /// Name of sequence `id`; an error if the index has none.
    pub fn name_of(&self, id: u32) -> io::Result<&str> {
        self.get_name(id).ok_or_else(|| missing(id, "name"))
    }

    /// Length of sequence `id`; an error if the index has none.
    pub fn len_of(&self, id: u32) -> io::Result<usize> {
        self.get_len_from_id(id)
            .ok_or_else(|| missing(id, "length"))
    }

    pub fn is_empty(&self) -> bool {
        self.name_to_id.is_empty()
    }

    pub fn len(&self) -> usize {
        self.name_to_id.len()
    }
}

fn missing(id: u32, what: &str) -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidData,
        format!("Sequence {id} has no {what} in the index"),
    )
}
