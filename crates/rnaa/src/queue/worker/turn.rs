//! Whether a worker draws samples before it counts the next run, for `--max-undrawn`.
use super::{
    draws::{Drawer, LOOK},
    *,
};
use crate::queue::{drawing, draws};

pub(super) struct Turn {
    most: usize,
    /// It draws, and its counting command begins no run.
    drawing: bool,
    /// Claimed already, so that not all workers turn to drawing for the same runs.
    pub run: Option<String>,
    pub looked: Option<Instant>,
}

impl Turn {
    pub fn new(most: usize) -> Self {
        Self {
            most,
            drawing: false,
            run: None,
            looked: None,
        }
    }

    pub fn draws(&self) -> bool {
        self.drawing
    }

    /// As many undrawn runs are too many. Who draws goes on for a little longer, as each
    /// change costs time in which the last run uses only some of the processors.
    fn limit(&self) -> usize {
        match self.drawing {
            true => self.most.saturating_sub((self.most / 4).max(1)),
            false => self.most,
        }
    }
}

impl Work<'_> {
    /// Whether the samples of a run come before the next count. The run is claimed then.
    pub(super) fn draws_first(&self, drawer: &mut Drawer) -> Result<bool> {
        let Some(turn) = &mut drawer.turn else {
            return Ok(false);
        };
        // Another worker may have claimed it at the same moment.
        if let Some(run) = &turn.run
            && !draws::holds(self.queue, run, &self.id)
        {
            turn.run = None;
        }
        if turn.run.is_none() {
            let recently = turn.looked.is_some_and(|looked| looked.elapsed() < LOOK);
            if !turn.drawing && recently {
                return Ok(false);
            }
            turn.looked = Some(Instant::now());
            let living = self.living(self.queue.now()?)?;
            let limit = turn.limit();
            let mut undrawn = drawing::undrawn(self.queue, &self.id, &living, limit + 1)?;
            turn.drawing = undrawn.len() > limit;
            if turn.drawing {
                let run = undrawn.swap_remove(0);
                draws::claim(self.queue, &run, &self.id)?;
                turn.run = Some(run);
            }
        }
        self.project.hold(turn.drawing)?;
        Ok(turn.drawing)
    }

    /// Leave the drawing to others, as this worker ends or something is wrong.
    pub(super) fn count_again(&self, drawer: &mut Drawer) {
        let Some(turn) = &mut drawer.turn else {
            return;
        };
        turn.drawing = false;
        if let Some(run) = turn.run.take()
            && draws::holds(self.queue, &run, &self.id)
            && let Err(error) = draws::leave(self.queue, &run, None)
        {
            tracing::warn!("{error:#}");
        }
        if let Err(error) = self.project.hold(false) {
            tracing::warn!("the counting command may not go on: {error:#}");
        }
    }
}
