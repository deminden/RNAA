//! What a queue does beyond counting its runs; `options.json`. Workers before 0.15.0 do
//! not know it and only count.
use super::files::{Queue, read_json};
use anyhow::Result;
use serde::{Deserialize, Serialize};
use std::path::PathBuf;

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub(super) struct Options {
    /// Runs of groups that are begun come before new groups whose priority is higher by
    /// at most this.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub complete_groups: Option<i64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub draws: Option<Draws>,
}

/// Bootstrap samples that workers draw of each counted run.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub(super) struct Draws {
    pub samples: u32,
    /// The seed of a run follows from it and the accession, as in a project.
    pub seed: u64,
}

fn path(queue: &Queue) -> PathBuf {
    queue.root.join("options.json")
}

impl Options {
    pub fn read(queue: &Queue) -> Result<Self> {
        let path = path(queue);
        match path.exists() {
            true => read_json(&path),
            false => Ok(Self::default()),
        }
    }

    pub fn write(&self, queue: &Queue) -> Result<()> {
        queue.write_json(&path(queue), self)
    }
}
