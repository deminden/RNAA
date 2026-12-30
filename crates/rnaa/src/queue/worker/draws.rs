//! Drawing bootstrap samples with processors that counting leaves free.
use super::*;
use crate::queue::{
    draws::{self, Shelf},
    options::Draws,
    project::last_error,
};
use rnaa_storage::resources::{
    Admission, ReservationOwner, ResourceConfig, ResourcePool, ResourceRequest, ResourceReservation,
};
use std::{
    os::unix::process::ExitStatusExt,
    process::{Child, ExitStatus},
};

/// How often a worker that waits for runs to count looks for runs without samples.
const LOOK: Duration = Duration::from_secs(30);

pub(super) struct Drawer {
    wanted: Draws,
    /// Runs that this worker counted and nobody has drawn.
    pub own: Vec<String>,
    now: Option<Drawing>,
    looked: Option<Instant>,
}

struct Drawing {
    run: String,
    child: Child,
    /// Where its part of the log begins.
    from: u64,
    _memory: Option<ResourceReservation>,
}

impl Drawer {
    pub fn new(wanted: Draws) -> Self {
        Self {
            wanted,
            own: Vec::new(),
            now: None,
            looked: None,
        }
    }

    pub fn run(&self) -> Option<&str> {
        self.now.as_ref().map(|now| now.run.as_str())
    }
}

impl Work<'_> {
    /// Go on with the samples. Returns whether some are drawn now, or soon. A problem here
    /// is told and never stops the counting.
    pub(super) fn draw(&mut self) -> bool {
        let Some(mut drawer) = self.drawer.take() else {
            return false;
        };
        let more = self.go_on(&mut drawer).unwrap_or_else(|error| {
            tracing::warn!("no bootstrap samples at the moment: {error:#}");
            false
        });
        self.drawer = Some(drawer);
        more
    }

    fn go_on(&self, drawer: &mut Drawer) -> Result<bool> {
        if let Some(now) = &mut drawer.now {
            let Some(status) = now.child.try_wait()? else {
                return Ok(true);
            };
            // A request to end reaches all programs of a job, and says nothing about the run.
            let asked = matches!(
                status.signal(),
                Some(libc::SIGTERM | libc::SIGINT | libc::SIGHUP)
            );
            let reason = (!status.success() && !asked).then(|| self.why(now, status));
            let run = now.run.clone();
            drawer.now = None;
            draws::leave(self.queue, &run, reason.as_deref())?;
            match reason {
                None if asked => {}
                None => println!("drawn\t{run}"),
                Some(reason) => println!("not_drawn\t{run}\t{reason}"),
            }
        }
        if self.ends() {
            return Ok(false);
        }
        let Some(run) = self.next_to_draw(drawer)? else {
            return Ok(false);
        };
        // The command itself tells what is wrong with damaged files.
        let bytes = draws::bytes(self.queue, &run, drawer.wanted).unwrap_or(0);
        let Some(memory) = self.memory(&run, bytes)? else {
            // The runs in work need it now.
            drawer.own.push(run);
            return Ok(true);
        };
        draws::claim(self.queue, &run, &self.id)?;
        let from = fs::metadata(&self.project.log).map_or(0, |log| log.len());
        let child = self
            .project
            .beside()?
            .args(["queue", "draw"])
            .arg(&self.queue.root)
            .arg(&run)
            .args(["--threads", &self.plan.limits.cpu_threads.to_string()])
            .spawn()?;
        drawer.now = Some(Drawing {
            run,
            child,
            from,
            _memory: memory,
        });
        Ok(true)
    }

    /// One of its own runs, or with nothing left to count, one that any worker counted.
    fn next_to_draw(&self, drawer: &mut Drawer) -> Result<Option<String>> {
        let idle =
            self.owned.is_empty() && drawer.looked.is_none_or(|looked| looked.elapsed() >= LOOK);
        if drawer.own.is_empty() && !idle {
            return Ok(None);
        }
        let living = self.living(self.queue.now()?)?;
        let shelf = Shelf::look(self.queue)?;
        let free = |run: &str| shelf.is_free(self.queue, run, &living);
        while let Some(run) = drawer.own.pop() {
            if free(&run) {
                return Ok(Some(run));
            }
        }
        if !idle {
            return Ok(None);
        }
        let snapshot = self.queue.snapshot()?;
        let units = self.queue.units()?;
        // Several workers that look at the same time begin at different places.
        let start = self.id.bytes().map(usize::from).sum::<usize>() % units.len().max(1);
        let mut order = units[start..].iter().chain(&units[..start]);
        let done = |run: &str| snapshot.of(run).outcome() == Some(Outcome::Done);
        let found = order.find(|unit| done(&unit.run) && free(&unit.run));
        drawer.looked = found.is_none().then(Instant::now);
        Ok(found.map(|unit| unit.run.clone()))
    }

    /// Memory beside that of the runs in work, or nothing while they need all.
    fn memory(&self, run: &str, bytes: u64) -> Result<Option<Option<ResourceReservation>>> {
        let resources: &ResourceConfig = &self.project.config.resources;
        let pool = ResourcePool::open(&self.plan.local.join("pool"))?;
        let owner = ReservationOwner::new(&self.plan.local, "draws", run, Some(run));
        let request = ResourceRequest::compute(0, bytes);
        match pool.try_reserve(resources.limits()?, owner, request) {
            Ok(Admission::Granted(held)) => Ok(Some(Some(held))),
            Ok(Admission::Wait(_)) => Ok(None),
            // It is more than the whole limit, which is an estimate from above.
            Err(_) if self.owned.is_empty() => Ok(Some(None)),
            Err(error) => Err(error),
        }
    }

    fn why(&self, now: &Drawing, status: ExitStatus) -> String {
        last_error(&self.project.log, now.from)
            .unwrap_or_else(|| format!("`rnaa queue draw` ended with {status}"))
    }

    /// End the present drawing. Another worker begins it again.
    pub(super) fn stop_drawing(&mut self) {
        if let Some(mut now) = self.drawer.take().and_then(|drawer| drawer.now) {
            let _ = now.child.kill();
            let _ = now.child.wait();
            if let Err(error) = draws::leave(self.queue, &now.run, None) {
                tracing::warn!("{error:#}");
            }
        }
    }
}
