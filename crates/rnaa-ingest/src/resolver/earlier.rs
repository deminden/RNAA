//! Answers of the archives from an earlier command of the same project.
//!
//! A command that is started again after an hour would get the same answers. What is
//! known about a run hardly changes, but a study can get more runs at any time.
use anyhow::Result;
use rnaa_storage::{model::InputType, paths::ProjectPaths, util::publish_file};
use serde::{Deserialize, Serialize, de::DeserializeOwned};
use std::{
    collections::BTreeMap,
    fs,
    io::Write,
    path::PathBuf,
    sync::{Mutex, PoisonError},
};

const HOUR_MS: i64 = 3_600_000;

#[derive(Serialize, Deserialize)]
#[serde(bound = "T: Serialize + DeserializeOwned")]
struct Stored<T> {
    /// What was asked for, apart from the accession.
    question: String,
    answers: BTreeMap<String, Answer<T>>,
}

#[derive(Serialize, Deserialize, Clone)]
struct Answer<T> {
    asked_ms: i64,
    value: T,
}

pub(super) struct Earlier<T> {
    path: PathBuf,
    question: String,
    /// The answers may be used, not only replaced.
    used: bool,
    known: BTreeMap<String, Answer<T>>,
    new: Mutex<BTreeMap<String, Answer<T>>>,
}

fn now_ms() -> i64 {
    chrono::Utc::now().timestamp_millis()
}

fn hours(kind: InputType) -> i64 {
    match kind {
        InputType::Run => 24 * 7,
        _ => 24,
    }
}

impl<T: Clone + Serialize + DeserializeOwned> Earlier<T> {
    pub fn read(paths: &ProjectPaths, name: &str, question: String, used: bool) -> Self {
        let path = paths
            .manifests_dir
            .join("resolve")
            .join(format!("{name}-answers.json"));
        // It only saves time, so any problem with the file means that nothing is known.
        let stored: Option<Stored<T>> = fs::read(&path)
            .ok()
            .and_then(|text| serde_json::from_slice(&text).ok());
        let known = stored
            .filter(|stored| stored.question == question)
            .map_or_else(BTreeMap::new, |stored| stored.answers);
        Self {
            path,
            question,
            used,
            known,
            new: Mutex::default(),
        }
    }

    pub fn get(&self, id: &str, kind: InputType) -> Option<T> {
        let answer = self.known.get(id).filter(|_| self.used)?;
        let age = now_ms() - answer.asked_ms;
        (0..hours(kind) * HOUR_MS)
            .contains(&age)
            .then(|| answer.value.clone())
    }

    pub fn put(&self, id: &str, value: &T) {
        let answer = Answer {
            asked_ms: now_ms(),
            value: value.clone(),
        };
        let mut new = self.new.lock().unwrap_or_else(PoisonError::into_inner);
        new.insert(id.into(), answer);
    }

    /// Keep the answers for the next command, except those that nobody can use any more.
    pub fn save(self) {
        let new = self
            .new
            .into_inner()
            .unwrap_or_else(PoisonError::into_inner);
        if new.is_empty() {
            return;
        }
        let mut answers = self.known;
        let oldest = now_ms() - hours(InputType::Run) * HOUR_MS;
        answers.retain(|_, answer| answer.asked_ms > oldest);
        answers.extend(new);
        let stored = Stored {
            question: self.question,
            answers,
        };
        let save = || -> Result<()> {
            let text = serde_json::to_vec(&stored)?;
            publish_file(
                &self.path,
                |file| Ok(file.write_all(&text)?),
                &rnaa_storage::Fence::never(),
            )
        };
        if let Err(error) = save() {
            tracing::warn!("the answers of the archives are not kept: {error:#}");
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn answers_serve_the_next_command_until_they_are_old_or_the_question_changes() -> Result<()> {
        let root = tempfile::tempdir()?;
        let paths = ProjectPaths::new(root.path());
        paths.ensure_layout()?;
        let open = |question: &str, used| Earlier::read(&paths, "ena", question.into(), used);
        let first: Earlier<u32> = open("fields", true);
        assert_eq!(first.get("SRR1", InputType::Run), None);
        first.put("SRR1", &7);
        first.save();
        let get = |earlier: Earlier<u32>, kind| earlier.get("SRR1", kind);
        assert_eq!(get(open("fields", true), InputType::Run), Some(7));
        // `rnaa resolve` asks again.
        assert_eq!(get(open("fields", false), InputType::Run), None);
        assert_eq!(get(open("other fields", true), InputType::Run), None);

        let mut old: Earlier<u32> = open("fields", true);
        old.known.get_mut("SRR1").unwrap().asked_ms -= 25 * HOUR_MS;
        assert_eq!(old.get("SRR1", InputType::Run), Some(7));
        assert_eq!(old.get("SRR1", InputType::Study), None);
        old.known.get_mut("SRR1").unwrap().asked_ms -= 8 * 24 * HOUR_MS;
        assert_eq!(old.get("SRR1", InputType::Run), None);
        old.put("SRR2", &8);
        old.save();
        let last: Earlier<u32> = open("fields", true);
        assert_eq!(last.known.keys().collect::<Vec<_>>(), ["SRR2"]);
        Ok(())
    }
}
