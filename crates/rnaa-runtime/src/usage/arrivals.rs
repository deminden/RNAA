//! How much of each run that is being fetched is here.
use std::{
    cell::RefCell,
    collections::BTreeMap,
    sync::{Mutex, MutexGuard, PoisonError},
};

#[derive(Clone, Copy, Default)]
struct Arrival {
    /// Files of the run that are complete.
    complete: u64,
    /// Bytes of the present file, with those of earlier attempts.
    present: u64,
}

static RUNS: Mutex<BTreeMap<String, Arrival>> = Mutex::new(BTreeMap::new());

thread_local! {
    /// The run that this thread fetches.
    static RUN: RefCell<Option<String>> = const { RefCell::new(None) };
}

fn runs() -> MutexGuard<'static, BTreeMap<String, Arrival>> {
    RUNS.lock().unwrap_or_else(PoisonError::into_inner)
}

/// This thread fetches one run until this is dropped.
pub struct Fetching(String);

impl Fetching {
    pub fn begin(run: &str) -> Self {
        runs().insert(run.into(), Arrival::default());
        RUN.set(Some(run.into()));
        Self(run.into())
    }
}

impl Drop for Fetching {
    fn drop(&mut self) {
        RUN.set(None);
        runs().remove(&self.0);
    }
}

fn change(change: impl FnOnce(&mut Arrival)) {
    RUN.with_borrow(|run| {
        let mut runs = runs();
        if let Some(arrival) = run.as_ref().and_then(|run| runs.get_mut(run)) {
            change(arrival);
        }
    });
}

/// So many bytes of the present file are here.
pub fn file_has(bytes: u64) {
    change(|arrival| arrival.present = bytes);
}

/// The present file is complete.
pub fn file_is_complete(bytes: u64) {
    change(|arrival| {
        arrival.complete += bytes;
        arrival.present = 0;
    });
}

/// Bytes of all runs that are being fetched.
pub fn arrived() -> BTreeMap<String, u64> {
    let runs = runs();
    let bytes = |arrival: &Arrival| arrival.complete + arrival.present;
    let all = runs.iter();
    all.map(|(run, arrival)| (run.clone(), bytes(arrival)))
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_run_has_the_bytes_of_its_files() {
        file_has(5);
        let fetching = Fetching::begin("SRR1");
        file_has(10);
        file_is_complete(20);
        file_has(7);
        assert_eq!(arrived()["SRR1"], 27);
        drop(fetching);
        assert!(!arrived().contains_key("SRR1"));
    }
}
