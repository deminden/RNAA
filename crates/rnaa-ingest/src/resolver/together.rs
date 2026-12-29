//! Ask for many accessions at a time, and say how far it is.
use super::*;
use rnaa_storage::error::Failure;
use std::{
    collections::HashMap,
    sync::{
        Mutex,
        atomic::{AtomicUsize, Ordering},
        mpsc,
    },
    time::{Duration, Instant},
};

/// ENA answers up to 50 requests in a second, for all users of an address together.
pub(super) const ENA_REQUESTS: usize = 8;
pub(super) const NCBI_REQUESTS: usize = 4;
/// Runs in one request to ENA.
const RUNS_AT_ONCE: usize = 200;
const REPORT: Duration = Duration::from_secs(10);
/// Before the accessions that failed for a while are asked for again.
const PAUSE: Duration = if cfg!(test) {
    Duration::from_millis(5)
} else {
    Duration::from_secs(15)
};

/// Answers that were asked for before they are needed, each to be used once.
pub(super) struct Answers<T>(Mutex<HashMap<String, Result<T>>>);

impl<T> Default for Answers<T> {
    fn default() -> Self {
        Self(Mutex::new(HashMap::new()))
    }
}

impl<T: Send> Answers<T> {
    fn all(&self) -> std::sync::MutexGuard<'_, HashMap<String, Result<T>>> {
        self.0.lock().expect("answers of the archives")
    }

    pub fn take(&self, id: &str) -> Option<Result<T>> {
        self.all().remove(id)
    }

    pub fn has(&self, id: &str) -> bool {
        self.all().contains_key(id)
    }

    pub fn put(&self, id: &str, answer: T) {
        self.all().insert(id.into(), Ok(answer));
    }

    /// Ask for each accession, several at a time. Those that failed for a passing
    /// reason are asked for once more when the others are done.
    pub fn ask(
        &self,
        what: &str,
        ids: &[&str],
        requests: usize,
        fence: &Fence<'_>,
        ask: impl Fn(&str) -> Result<T> + Sync,
    ) -> Result<()> {
        self.round(what, ids, requests, fence, &ask)?;
        let again: Vec<&str> = {
            let answers = self.all();
            let passing = |id: &&str| {
                matches!(answers.get(*id), Some(Err(error))
                    if Failure::of(error).class == FailureClass::Temporary)
            };
            ids.iter().copied().filter(passing).collect()
        };
        // If nothing worked, neither will a repetition.
        if again.is_empty() || again.len() == ids.len() {
            return Ok(());
        }
        eprintln!("{what}: asking again for {} that failed", again.len());
        retry::pause(PAUSE, fence)?;
        self.round(what, &again, requests.div_ceil(2), fence, &ask)
    }

    fn round(
        &self,
        what: &str,
        ids: &[&str],
        requests: usize,
        fence: &Fence<'_>,
        ask: &(impl Fn(&str) -> Result<T> + Sync),
    ) -> Result<()> {
        let next = AtomicUsize::new(0);
        let next = &next;
        std::thread::scope(|scope| {
            let (send, answers) = mpsc::channel();
            for _ in 0..requests.min(ids.len()) {
                let send = send.clone();
                scope.spawn(move || {
                    while let Some(id) = ids.get(next.fetch_add(1, Ordering::Relaxed)) {
                        if send.send((*id, ask(id))).is_err() {
                            break;
                        }
                    }
                });
            }
            drop(send);
            let mut progress = Progress::new(what, ids.len());
            loop {
                match answers.recv_timeout(Duration::from_millis(200)) {
                    Ok((id, answer)) => {
                        self.all().insert(id.into(), answer);
                        progress.done += 1;
                    }
                    Err(mpsc::RecvTimeoutError::Timeout) => {}
                    Err(mpsc::RecvTimeoutError::Disconnected) => return Ok(()),
                }
                // Dropping the channel ends the others after their request.
                fence.poll()?;
                progress.report();
            }
        })
    }
}

/// One line now and then, but none for a command that is quick.
struct Progress<'a> {
    what: &'a str,
    all: usize,
    done: usize,
    started: Instant,
    last: Instant,
}

impl<'a> Progress<'a> {
    fn new(what: &'a str, all: usize) -> Self {
        let started = Instant::now();
        Self {
            what,
            all,
            done: 0,
            started,
            last: started,
        }
    }

    fn report(&mut self) {
        if self.last.elapsed() < REPORT || self.done == self.all {
            return;
        }
        self.last = Instant::now();
        let left = self.all - self.done;
        let time = match self.done {
            0 => String::new(),
            done => {
                let seconds = self.started.elapsed().as_secs_f64() * left as f64 / done as f64;
                format!(", about {seconds:.0} s")
            }
        };
        eprintln!(
            "{}: {} of {}, {left} left{time}",
            self.what, self.done, self.all
        );
    }
}

/// Runs that ENA describes in few answers. Those that are missing in them, or whose
/// request failed, are asked for one by one.
pub(super) fn many_runs(
    runs: &[&str],
    project_id: &str,
    fence: &Fence<'_>,
    fetch: impl Fn(&str) -> Result<String> + Sync,
) -> Result<HashMap<String, RunRecord>> {
    let lists: Vec<_> = runs
        .chunks(RUNS_AT_ONCE)
        .map(|runs| runs.join(","))
        .collect();
    let ids: Vec<_> = lists.iter().map(String::as_str).collect();
    let answers = Answers::default();
    answers.round(
        "resolve, lists of runs",
        &ids,
        ENA_REQUESTS,
        fence,
        &|list| EnaResolver::parse_report_rows_fenced(&fetch(list)?, project_id, fence),
    )?;
    let mut found = HashMap::new();
    for list in ids {
        match answers.take(list) {
            Some(Ok(rows)) => {
                found.extend(rows.into_iter().map(|run| (run.run_accession.clone(), run)));
            }
            Some(Err(error)) => {
                tracing::warn!("ENA did not describe many runs at once: {error:#}");
            }
            None => {}
        }
    }
    Ok(found)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::atomic::AtomicBool;

    #[test]
    fn every_fifth_failure_is_repaired_in_the_same_command() -> Result<()> {
        let ids: Vec<_> = (0..60).map(|run| format!("SRR{run}")).collect();
        let ids: Vec<_> = ids.iter().map(String::as_str).collect();
        let (calls, running, most) = (
            Mutex::new(HashMap::new()),
            AtomicUsize::new(0),
            AtomicUsize::new(0),
        );
        let answers = Answers::default();
        answers.ask("resolve", &ids, 6, &Fence::never(), |id| {
            most.fetch_max(running.fetch_add(1, Ordering::SeqCst) + 1, Ordering::SeqCst);
            let calls = {
                let mut calls = calls.lock().unwrap();
                let count: &mut usize = calls.entry(id.to_owned()).or_default();
                *count += 1;
                *count
            };
            std::thread::sleep(Duration::from_millis(2));
            running.fetch_sub(1, Ordering::SeqCst);
            let number: usize = id[3..].parse()?;
            match (number, calls) {
                (7, _) => Err(Condition::InvalidInput.with_message("no such run")),
                (_, 1) if number.is_multiple_of(5) => Err(retry::RemoteStatus(500).into()),
                _ => Ok(number),
            }
        })?;
        for (number, id) in ids.iter().enumerate() {
            let answer = answers.take(id).unwrap();
            assert_eq!(answer.ok(), (number != 7).then_some(number));
        }
        assert!((2..=6).contains(&most.into_inner()));
        let calls = calls.into_inner().unwrap();
        assert_eq!((calls["SRR5"], calls["SRR6"], calls["SRR7"]), (2, 1, 1));

        // A service that is away is not asked for everything twice.
        let asked = AtomicUsize::new(0);
        answers.ask("resolve", &ids, 6, &Fence::never(), |_| {
            asked.fetch_add(1, Ordering::Relaxed);
            Err(retry::RemoteStatus(500).into())
        })?;
        assert_eq!(asked.into_inner(), 60);
        Ok(())
    }

    #[test]
    fn a_cancelled_command_asks_for_no_more() {
        let ids = vec!["SRR1"; 1000];
        let cancelled = AtomicBool::new(false);
        let probe = || {
            if cancelled.load(Ordering::Relaxed) {
                return Err(Condition::Cancelled.into());
            }
            Ok(())
        };
        let fence = Fence::with_interval(&probe, Duration::ZERO);
        let asked = AtomicUsize::new(0);
        let result = Answers::default().ask("resolve", &ids, 4, &fence, |_| {
            asked.fetch_add(1, Ordering::Relaxed);
            cancelled.store(true, Ordering::Relaxed);
            std::thread::sleep(Duration::from_millis(1));
            Ok(())
        });
        assert!(result.is_err());
        assert!(asked.into_inner() < 900);
    }
}
