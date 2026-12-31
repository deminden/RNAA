//! Commands that draw the bootstrap samples of single runs, and jobs that only draw.
use super::{
    draws::{self, Shelf},
    files::{Life, Limits, Outcome, Queue, Worker},
    options::Options,
    project::last_error,
    pulse::Pulse,
    worker::{TICK, identity, sleep},
};
use anyhow::{Context, Result};
use rnaa_storage::{
    signals::{drain_requested, note_termination, termination_requested},
    util::now_rfc3339,
};
use std::{
    collections::BTreeMap,
    fs::File,
    os::unix::process::ExitStatusExt,
    path::{Path, PathBuf},
    process::{Child, Command, Stdio},
    time::{Duration, Instant},
};

/// `rnaa queue draw QUEUE RUN` for one run, whose claim it holds.
pub(super) struct Drawing {
    pub run: String,
    pub threads: usize,
    child: Child,
    log: PathBuf,
    /// Where its part of the log begins.
    from: u64,
    paused: Option<Instant>,
}

impl Drawing {
    pub fn start(
        queue: &Queue,
        (run, worker): (&str, &str),
        threads: usize,
        log: &Path,
    ) -> Result<Self> {
        draws::claim(queue, run, worker)?;
        let output = File::options().create(true).append(true).open(log)?;
        let from = output.metadata()?.len();
        let child = Command::new(std::env::current_exe()?)
            .args(["queue", "draw"])
            .arg(&queue.root)
            .arg(run)
            .args(["--cpu-threads", &threads.to_string()])
            .stdin(Stdio::null())
            .stdout(output.try_clone()?)
            .stderr(output)
            .spawn()?;
        Ok(Self {
            run: run.into(),
            threads,
            child,
            log: log.into(),
            from,
            paused: None,
        })
    }

    pub fn id(&self) -> u32 {
        self.child.id()
    }

    /// Whether it ended. Then the outcome is written and told.
    pub fn ended(&mut self, queue: &Queue) -> Result<bool> {
        let Some(status) = self.child.try_wait()? else {
            return Ok(false);
        };
        // A request to end reaches all programs of a job, and says nothing about the run.
        let asked = matches!(
            status.signal(),
            Some(libc::SIGTERM | libc::SIGINT | libc::SIGHUP)
        );
        let run = &self.run;
        if status.success() {
            println!("drawn\t{run}");
            draws::leave(queue, run, None)?;
        } else if asked {
            draws::sweep(queue, run, Duration::ZERO)?;
            draws::leave(queue, run, None)?;
        } else {
            let reason = last_error(&self.log, self.from)
                .unwrap_or_else(|| format!("`rnaa queue draw` ended with {status}"));
            println!("not_drawn\t{run}\t{reason}");
            draws::leave(queue, run, Some(&reason))?;
        }
        Ok(true)
    }

    fn signal(&self, signal: i32) {
        if let Ok(pid) = i32::try_from(self.child.id()) {
            // SAFETY: the child was not waited for, so that the number is still its own.
            unsafe { libc::kill(pid, signal) };
        }
    }

    /// Let it rest while the processors are wanted, or go on. Returns since when it rests.
    pub fn pause(&mut self, wanted: bool) -> Option<Instant> {
        match (wanted, self.paused) {
            (true, None) => {
                self.signal(libc::SIGSTOP);
                self.paused = Some(Instant::now());
            }
            (false, Some(_)) => {
                self.signal(libc::SIGCONT);
                self.paused = None;
            }
            _ => {}
        }
        self.paused
    }

    pub fn rests(&self) -> bool {
        self.paused.is_some()
    }

    /// End it. Another worker begins the run again.
    pub fn stop(mut self, queue: &Queue) {
        let _ = self.child.kill();
        let _ = self.child.wait();
        let left = draws::sweep(queue, &self.run, Duration::ZERO)
            .and_then(|()| draws::leave(queue, &self.run, None));
        if let Err(error) = left {
            tracing::warn!("{error:#}");
        }
    }
}

/// The counted runs without samples that nobody draws now. Workers that look at the same
/// time begin at different places.
pub(super) fn undrawn(
    queue: &Queue,
    worker: &str,
    living: &BTreeMap<String, Life>,
    most: usize,
) -> Result<Vec<String>> {
    let shelf = Shelf::look(queue)?;
    let snapshot = queue.snapshot()?;
    let units = queue.units()?;
    let start = worker.bytes().map(usize::from).sum::<usize>() % units.len().max(1);
    let order = units[start..].iter().chain(&units[..start]);
    let free = order.filter(|unit| {
        snapshot.of(&unit.run).outcome() == Some(Outcome::Done)
            && shelf.is_free(queue, &unit.run, living)
    });
    Ok(free.take(most).map(|unit| unit.run.clone()).collect())
}

pub(super) fn next(
    queue: &Queue,
    worker: &str,
    living: &BTreeMap<String, Life>,
) -> Result<Option<String>> {
    Ok(undrawn(queue, worker, living, 1)?.pop())
}

/// A job that only draws: until no counted run is left, or with `follow` until no worker
/// counts either.
pub(super) fn work(directory: &Path, cpu_threads: Option<usize>, follow: bool) -> Result<()> {
    note_termination();
    let (queue, _) = Queue::open(directory)?;
    Options::read(&queue)?.draws.context(draws::NOT_WANTED)?;
    let threads = cpu_threads.unwrap_or_else(rnaa_runtime::usage::available_threads);
    let (id, node, job) = identity();
    let log = queue.directory("logs").join(format!("{id}.log"));
    println!("worker\t{id}\t{threads} threads, only for draws");
    let pulse = Pulse::start(
        &queue,
        Worker {
            id: id.clone(),
            node,
            job,
            started_at: now_rfc3339(),
            limits: Limits {
                cpu_threads: threads as u64,
                ..Limits::default()
            },
            rnaa_version: env!("CARGO_PKG_VERSION").into(),
            can_drain: true,
            only_draws: true,
            ..Worker::default()
        },
    )?;
    let mut now: Option<Drawing> = None;
    let mut drawn = 0;
    loop {
        if termination_requested() {
            break;
        }
        if let Some(drawing) = &mut now {
            if !drawing.ended(&queue)? {
                sleep(TICK / 10);
                continue;
            }
            now = None;
            drawn += 1;
        }
        let ends =
            queue.stop_file().exists() || drain_requested() || queue.drain_file(&id).exists();
        if ends {
            break;
        }
        let workers = queue.workers(queue.now()?)?;
        let counts = |(worker, life): &(Worker, Life)| *life != Life::Gone && !worker.only_draws;
        let counting = workers.iter().any(counts);
        let living = workers.into_iter().map(|(worker, life)| (worker.id, life));
        match next(&queue, &id, &living.collect())? {
            Some(run) => {
                now = Some(Drawing::start(&queue, (&run, &id), threads, &log)?);
                pulse.change(|worker| {
                    worker.live.get_or_insert_default().drawing = Some(run);
                });
            }
            None if follow && counting => sleep(10 * TICK),
            None => break,
        }
    }
    if let Some(drawing) = now {
        drawing.stop(&queue);
    }
    // Failed ones count too; the queue has the reasons.
    println!("draws_ended\t{drawn}");
    Ok(())
}
