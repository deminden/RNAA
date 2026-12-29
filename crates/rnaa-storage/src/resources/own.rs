//! CPUs among the tasks of one command.
//!
//! The scheduler of a command decides how many threads its tasks use, and starts no
//! more than fit. Its tasks never wait here for the CPUs of each other: that would
//! count them twice, and a short step beside long ones could wait until it fails.
//! Between commands, the pool divides the CPUs. The catalog never holds more than
//! there are, so a task that finds fewer left is entered with these.
use super::{PoolLimits, PoolSnapshot, ReservationClaim};
use std::{collections::BTreeSet, sync::Mutex};

static OWN: Mutex<BTreeSet<String>> = Mutex::new(BTreeSet::new());

fn own<T>(look: impl FnOnce(&mut BTreeSet<String>) -> T) -> T {
    look(
        &mut OWN
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner),
    )
}

pub(super) fn add(id: &str) {
    own(|ids| ids.insert(id.to_owned()));
}

pub(super) fn remove(id: &str) {
    own(|ids| ids.remove(id));
}

/// Live claims of tasks that this process schedules.
pub(super) fn count(usage: &PoolSnapshot) -> usize {
    own(|ids| {
        let rows = usage.reservations.iter();
        rows.filter(|row| ids.contains(&row.reservation_id)).count()
    })
}

/// Enter fewer CPUs for `claims` if only this process holds the others.
pub(super) fn narrow(usage: &PoolSnapshot, limits: PoolLimits, claims: &mut [ReservationClaim]) {
    let capacity = usage
        .effective_limits
        .map_or(limits, |active| limits.intersect(active))
        .cpu_threads;
    let wanted: u64 = claims.iter().map(|claim| claim.request.cpu_threads).sum();
    let others: u64 = own(|ids| {
        let rows = usage.reservations.iter();
        rows.filter(|row| !ids.contains(&row.reservation_id))
            .map(|row| row.requested.cpu_threads)
            .sum()
    });
    let mut free = capacity.saturating_sub(usage.cpu_threads);
    if wanted <= free || others.saturating_add(wanted) > capacity {
        return;
    }
    for request in claims.iter_mut().map(|claim| &mut claim.request) {
        request.cpu_threads = request.cpu_threads.min(free);
        free -= request.cpu_threads;
        // The catalog has no empty claims.
        if request.cpu_threads == 0 && request.memory_bytes == 0 && request.disks.is_empty() {
            request.memory_bytes = 1;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::super::{
        Admission, DiskRequest, PoolLimits, ReservationOwner, ResourcePool, ResourceRequest,
    };
    use anyhow::{Result, bail};
    use std::time::Duration;

    #[test]
    fn tasks_of_one_command_share_its_cpus_and_other_commands_are_waited_for() -> Result<()> {
        let root = tempfile::tempdir()?;
        let limits = PoolLimits {
            cpu_threads: 8,
            memory_bytes: 100,
            disk_headroom_bytes: 0,
        };
        let mut pool = ResourcePool::open(&root.path().join("pool"))?;
        pool.scheduled = true;
        let take = |cpu, memory| {
            let owner = ReservationOwner::new(root.path(), "stage", "attempt", None);
            pool.try_reserve(limits, owner, ResourceRequest::compute(cpu, memory))
        };
        let granted = |cpu, memory| match take(cpu, memory)? {
            Admission::Granted(guard) => Ok(guard),
            Admission::Wait(wait) => bail!("{wait}"),
        };
        // A download, a long extraction that takes the whole budget, and a checksum.
        let transfer = granted(1, 10)?;
        let mut long = granted(8, 10)?;
        let checksum = granted(1, 0)?;
        let claims = pool.snapshot()?;
        assert_eq!((claims.cpu_threads, claims.reservations.len()), (8, 3));
        assert_eq!(long.snapshot().requested.cpu_threads, 8);
        assert_eq!(checksum.snapshot().requested.cpu_threads, 1);
        // Claims can still change, and memory stays strict.
        let disk = DiskRequest::new(root.path(), 1);
        assert!(
            long.try_resize(ResourceRequest::new(8, 20, vec![disk]))?
                .is_none()
        );
        assert!(matches!(take(1, 90)?, Admission::Wait(wait) if wait.resource == "memory"));

        // On any number of CPUs, short steps go on beside runs that take many times the
        // configured wait, as on a slow processor.
        for cpus in [2, 4, 8, 16, 32] {
            let limits = PoolLimits {
                cpu_threads: cpus,
                ..limits
            };
            let mut pool = ResourcePool::open(&root.path().join(format!("slow{cpus}")))?;
            pool.scheduled = true;
            let step = |threads, time| {
                let owner = ReservationOwner::new(root.path(), "stage", "attempt", None);
                let request = ResourceRequest::compute(threads, 0);
                let wait = Duration::from_millis(1);
                let claim = pool.reserve(limits, owner, request, wait, &crate::Fence::never());
                std::thread::sleep(Duration::from_millis(time));
                claim.map(drop)
            };
            std::thread::scope(|scope| -> Result<()> {
                let runs = (0..cpus / 2).map(|_| scope.spawn(|| step(2, 200)));
                let short = (0..4).map(|_| scope.spawn(|| (0..5).try_for_each(|_| step(1, 5))));
                let steps: Vec<_> = runs.collect::<Vec<_>>().into_iter().chain(short).collect();
                steps.into_iter().try_for_each(|step| step.join().unwrap())
            })?;
        }

        // The same claims, seen from another command.
        for guard in [&transfer, &long, &checksum] {
            super::remove(&guard.snapshot().reservation_id);
        }
        assert!(matches!(take(1, 0)?, Admission::Wait(wait) if wait.resource == "CPU"));
        long.release()?;
        let mine = granted(7, 0)?;
        assert!(matches!(take(8, 0)?, Admission::Wait(_)));
        drop((transfer, checksum, mine));
        assert!(pool.snapshot()?.reservations.is_empty());
        Ok(())
    }
}
