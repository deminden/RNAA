//! Drawing bootstrap samples with processors that counting leaves idle.
use super::{turn::Turn, *};
use crate::queue::{
    drawing::{self, Drawing},
    draws::{self, Shelf},
    options::Draws,
};
use rnaa_storage::resources::{
    Admission, ReservationOwner, ResourceConfig, ResourcePool, ResourceRequest, ResourceReservation,
};

/// How often a worker that waits for runs to count looks for runs without samples.
pub(super) const LOOK: Duration = Duration::from_secs(30);
/// Processors must be idle for so long. Between two runs they are for a moment.
const IDLE: Duration = Duration::from_secs(6);
/// The memory of a drawing that rests is worth more after this time.
const REST: Duration = Duration::from_secs(600);

pub(super) struct Drawer {
    wanted: Draws,
    /// Runs that this worker counted and nobody has drawn.
    pub own: Vec<String>,
    now: Option<(Drawing, Option<ResourceReservation>)>,
    looked: Option<Instant>,
    idle_since: Option<Instant>,
    /// When the present drawing was seen at work.
    seen: Option<Instant>,
    pub turn: Option<Turn>,
}

impl Drawer {
    pub fn new(wanted: Draws, max_undrawn: Option<usize>) -> Self {
        Self {
            wanted,
            own: Vec::new(),
            now: None,
            looked: None,
            idle_since: None,
            seen: None,
            turn: max_undrawn.map(Turn::new),
        }
    }

    /// The command that draws now.
    pub fn command(&self) -> Option<u32> {
        self.now.as_ref().map(|(now, _)| now.id())
    }

    pub fn run(&self) -> Option<&str> {
        let next = self.turn.as_ref().and_then(|turn| turn.run.as_deref());
        self.now.as_ref().map(|(now, _)| now.run.as_str()).or(next)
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
            self.count_again(&mut drawer);
            false
        });
        let now = Instant::now();
        let threads = match &drawer.now {
            Some((drawing, _)) if !drawing.rests() => Some(drawing.threads),
            _ => None,
        };
        if let (Some(threads), Some(seen)) = (threads, drawer.seen) {
            self.effort.drew(threads, now - seen);
        }
        drawer.seen = threads.map(|_| now);
        self.drawer = Some(drawer);
        more
    }

    /// Threads of this worker that no run uses.
    fn idle_threads(&self) -> usize {
        let used = match self.owned.is_empty() {
            true => 0,
            false => self.project.threads_used(),
        };
        (self.plan.limits.cpu_threads as usize).saturating_sub(used)
    }

    fn go_on(&self, drawer: &mut Drawer) -> Result<bool> {
        let idle = self.idle_threads();
        if let Some((now, _)) = &mut drawer.now {
            if !now.ended(self.queue)? {
                let rests = now.pause(idle < now.threads);
                if rests.is_some_and(|since| since.elapsed() > REST)
                    && let Some((now, _)) = drawer.now.take()
                {
                    drawer.own.push(now.run.clone());
                    now.stop(self.queue);
                }
                return Ok(true);
            }
            drawer.now = None;
        }
        if self.ends() {
            self.count_again(drawer);
            return Ok(false);
        }
        if self.draws_first(drawer)? {
            // The runs in work come to their end before.
            if 2 * idle >= self.plan.limits.cpu_threads as usize
                && let Some(run) = drawer.turn.as_ref().and_then(|turn| turn.run.clone())
                && self.begin(drawer, &run, idle)?
                && let Some(turn) = &mut drawer.turn
            {
                turn.run = None;
            }
            return Ok(true);
        }
        if idle == 0 {
            drawer.idle_since = None;
            return Ok(false);
        }
        let since = *drawer.idle_since.get_or_insert_with(Instant::now);
        if since.elapsed() < IDLE && !self.owned.is_empty() {
            return Ok(false);
        }
        let Some(run) = self.next_to_draw(drawer)? else {
            return Ok(false);
        };
        if !self.begin(drawer, &run, idle)? {
            drawer.own.push(run);
        }
        Ok(true)
    }

    /// Draw a run, or not as long as the runs in work need the memory.
    fn begin(&self, drawer: &mut Drawer, run: &str, threads: usize) -> Result<bool> {
        // The command itself tells what is wrong with damaged files.
        let bytes = draws::bytes(self.queue, run, drawer.wanted).unwrap_or(0);
        let Some(memory) = self.memory(run, bytes)? else {
            return Ok(false);
        };
        let drawing = Drawing::start(self.queue, (run, &self.id), threads, &self.project.log)?;
        drawer.now = Some((drawing, memory));
        Ok(true)
    }

    /// One of its own runs, or with nothing left to count, one that any worker counted.
    fn next_to_draw(&self, drawer: &mut Drawer) -> Result<Option<String>> {
        let look =
            self.owned.is_empty() && drawer.looked.is_none_or(|looked| looked.elapsed() >= LOOK);
        if drawer.own.is_empty() && !look {
            return Ok(None);
        }
        let living = self.living(self.queue.now()?)?;
        let shelf = Shelf::look(self.queue)?;
        while let Some(run) = drawer.own.pop() {
            if shelf.is_free(self.queue, &run, &living) {
                return Ok(Some(run));
            }
        }
        if !look {
            return Ok(None);
        }
        let found = drawing::next(self.queue, &self.id, &living)?;
        drawer.looked = found.is_none().then(Instant::now);
        Ok(found)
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

    /// End the present drawing. Another worker begins it again.
    pub(super) fn stop_drawing(&mut self) {
        let Some(mut drawer) = self.drawer.take() else {
            return;
        };
        self.count_again(&mut drawer);
        if let Some((now, _)) = drawer.now {
            now.stop(self.queue);
        }
    }
}
