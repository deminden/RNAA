//! CPUs that no work waits for. A run can borrow them for a step whose results do
//! not depend on the number of threads.
use std::sync::Mutex;

#[derive(Clone, Copy, Default)]
struct Spare {
    offered: usize,
    /// Most CPUs for one borrower.
    share: usize,
    borrowed: usize,
}

static SPARE: Mutex<Spare> = Mutex::new(Spare {
    offered: 0,
    share: 0,
    borrowed: 0,
});

fn change<T>(change: impl FnOnce(&mut Spare) -> T) -> T {
    change(
        &mut SPARE
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner),
    )
}

/// Say how many CPUs are idle now, and how many runs could borrow them.
pub fn offer(idle: usize, runs: usize) {
    change(|spare| {
        spare.offered = idle;
        spare.share = idle.div_ceil(runs.max(1));
    });
}

/// CPUs on loan, which cannot be given to new work.
pub fn borrowed() -> usize {
    change(|spare| spare.borrowed)
}

/// CPUs on loan until this is dropped.
#[derive(Debug)]
pub struct Loan(pub usize);

/// Borrow a fair part of the idle CPUs, but no more than `most`.
pub fn borrow(most: usize) -> Loan {
    change(|spare| {
        let taken = spare.offered.min(spare.share).min(most);
        spare.offered -= taken;
        spare.borrowed += taken;
        Loan(taken)
    })
}

impl Drop for Loan {
    fn drop(&mut self) {
        change(|spare| spare.borrowed = spare.borrowed.saturating_sub(self.0));
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn idle_cpus_are_shared_and_come_back() {
        offer(5, 2);
        let (first, second, third) = (borrow(16), borrow(16), borrow(16));
        assert_eq!((first.0, second.0, third.0), (3, 2, 0));
        assert_eq!(borrowed(), 5);
        drop(first);
        assert_eq!(borrowed(), 2);
        offer(3, 1);
        assert_eq!(borrow(1).0, 1);
        drop(second);
        assert_eq!(borrowed(), 0);
        offer(0, 1);
        assert_eq!(borrow(4).0, 0);
    }
}
