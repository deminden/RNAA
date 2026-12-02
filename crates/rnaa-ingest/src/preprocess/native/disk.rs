//! Reserve encoded output before it reaches either staging file.
use super::{ResourceReservation, resources};
use anyhow::{Context, Result};
use rnaa_storage::{Fence, error::Condition};
use std::{
    fs::File,
    io::{self, BufWriter, Write},
    sync::Mutex,
    time::{Duration, Instant},
};

const WRITE_WINDOW: u64 = 1024 * 1024;
const WRITE_WAIT_POLL: Duration = Duration::from_millis(50);

pub(super) struct Disk {
    pub guard: ResourceReservation,
    metadata_bytes: u64,
    // Both mates share the same allowance. File writes consume it while
    // holding the lock, so an input-side resize cannot count those bytes twice.
    remaining: u64,
    write_wait_started: Option<Instant>,
}

impl Disk {
    pub fn new(guard: ResourceReservation, metadata_bytes: u64) -> Self {
        Self {
            guard,
            metadata_bytes,
            remaining: 0,
            write_wait_started: None,
        }
    }

    /// Return memory without changing the outstanding compressed-output promise.
    pub fn release_memory(&mut self, bytes: u64) -> Result<bool> {
        let mut request = self.guard.snapshot().requested.clone();
        debug_assert!(bytes < request.memory_bytes);
        request.memory_bytes = bytes;
        request.disks[0].bytes = self.promise(self.remaining)?;
        Ok(self.guard.try_resize_retaining_disk(request)?.is_none())
    }

    fn promise(&self, payload: u64) -> Result<u64> {
        self.metadata_bytes
            .checked_add(payload)
            .context("preprocessing disk estimate overflows")
    }

    pub fn resize(
        &mut self,
        estimate: &resources::Estimate,
        wait: Option<(Duration, &Fence<'_>)>,
    ) -> Result<bool> {
        let current = &self.guard.snapshot().requested;
        if current.memory_bytes == estimate.memory_bytes
            && current.cpu_threads == estimate.native_threads as u64
            && self.metadata_bytes == estimate.metadata_bytes
        {
            return Ok(true);
        }
        let request = estimate.request(&current.disks[0].path, self.remaining)?;
        let mut denied = if let Some((timeout, fence)) = wait {
            // The reader has drained submitted batches. Keep one slot for the
            // parallel writer to finish its gzip stream if the reader aborts.
            let idle_cpu_threads = request.cpu_threads - u64::from(estimate.native_threads > 1);
            self.guard
                .try_grow_memory(request, timeout, fence, idle_cpu_threads)?
        } else {
            self.guard.try_resize_retaining_disk(request)?
        };
        if self.remaining > 0 && denied.as_ref().is_some_and(|wait| wait.resource == "disk") {
            let request = estimate.request(&self.guard.snapshot().requested.disks[0].path, 0)?;
            denied = self.guard.try_resize_retaining_disk(request)?;
            if denied.is_none() {
                self.remaining = 0;
            }
        }
        if denied.as_ref().is_some_and(|wait| wait.resource == "disk") {
            return Err(Condition::ResourceRefused
                .with_message("insufficient admitted disk for preprocessing metadata"));
        }
        if denied.is_none() {
            self.metadata_bytes = estimate.metadata_bytes;
        }
        Ok(denied.is_none())
    }

    fn admit_write(&mut self, bytes: u64, timeout: Duration, fence: &Fence<'_>) -> Result<()> {
        if bytes <= self.remaining {
            return Ok(());
        }
        let mut request = self.guard.snapshot().requested.clone();
        let window = WRITE_WINDOW.max(bytes);
        request.disks[0].bytes = self.promise(window)?;
        let next = if let Some(mut wait) = self.guard.try_resize(request.clone())? {
            let needed = self.promise(bytes)?;
            request.disks[0].bytes = needed;
            loop {
                if wait.resource != "disk" {
                    return Err(output_disk_refused());
                }
                if wait.available < needed {
                    // A gzip flush or drop may retry the same denied write.
                    let start = self.write_wait_started.get_or_insert_with(Instant::now);
                    let remaining = timeout.saturating_sub(start.elapsed());
                    if remaining.is_zero() || wait.live_reservations == 0 {
                        return Err(output_disk_refused());
                    }
                    std::thread::sleep(remaining.min(WRITE_WAIT_POLL));
                    fence.check_now()?;
                }
                let Some(denied) = self.guard.try_resize(request.clone())? else {
                    break;
                };
                if timeout.is_zero() || denied.available >= needed {
                    return Err(output_disk_refused());
                }
                wait = denied;
            }
            bytes
        } else {
            window
        };
        self.remaining = next;
        self.write_wait_started = None;
        Ok(())
    }
}

fn output_disk_refused() -> anyhow::Error {
    Condition::ResourceRefused
        .with_message("insufficient admitted disk for compressed preprocessing output")
}

pub(super) struct Sink<'a> {
    pub file: File,
    pub disk: &'a Mutex<Disk>,
    pub timeout: Duration,
    pub fence: &'a Fence<'a>,
}

impl Write for Sink<'_> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        let mut disk = self
            .disk
            .lock()
            .map_err(|_| io::Error::other("preprocessing disk allowance lock poisoned"))?;
        disk.admit_write(buf.len() as u64, self.timeout, self.fence)
            .map_err(|error| rnaa_storage::error::io_error(io::ErrorKind::Other, error))?;
        let written = self.file.write(buf)?;
        disk.remaining -= written as u64;
        Ok(written)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.file.flush()
    }
}

pub(super) fn write_buffered<'a, T>(
    (first, second): (Sink<'a>, Option<Sink<'a>>),
    write: impl FnOnce((&mut BufWriter<Sink<'a>>, Option<&mut BufWriter<Sink<'a>>>)) -> Result<T>,
) -> Result<T> {
    let buffer = |sink| BufWriter::with_capacity(resources::COMPRESSED_OUTPUT_BUFFER_BYTES, sink);
    let mut first = buffer(first);
    let mut second = second.map(buffer);
    let result = write((&mut first, second.as_mut())).and_then(|output| {
        for sink in std::iter::once(&mut first).chain(second.as_mut()) {
            sink.flush()?;
        }
        Ok(output)
    });
    // Drop buffered bytes without retrying a failed or skipped file write.
    for sink in std::iter::once(first).chain(second) {
        drop(sink.into_parts());
    }
    result
}

#[cfg(test)]
#[test]
fn gzip_output_waits_for_temporary_disk_pressure_and_keeps_its_typed_refusal() -> Result<()> {
    use crate::test_resources;
    use rnaa_storage::{
        Fence,
        error::condition,
        resources::{PoolLimits, ResourcePool, ResourceRequest},
    };
    use std::time::Duration;

    let root = tempfile::tempdir()?;
    let pool = ResourcePool::open(&root.path().join("pool"))?;
    let limits = PoolLimits {
        cpu_threads: 2,
        memory_bytes: 1024,
        disk_headroom_bytes: 0,
    };
    let owner = |phase| test_resources::owner(root.path(), phase, "attempt", None);
    let fence = Fence::never();
    let guard = pool.reserve(
        limits,
        owner("preprocess.engine"),
        ResourceRequest::on_disk(2, 1, root.path().into(), 1),
        Duration::ZERO,
        &fence,
    )?;
    let held = test_resources::hold_disk_headroom(
        &pool,
        limits,
        owner("blocker"),
        ResourceRequest::compute(0, 1),
    )?;
    let disk = Mutex::new(Disk::new(guard, 1));
    let estimate = resources::Estimate {
        memory_bytes: 2,
        staging_bytes: 0,
        read_output_bytes: 1,
        metadata_bytes: 1,
        native_threads: 2,
        model: "fixture",
    };
    {
        let mut disk = disk.lock().unwrap();
        assert!(disk.resize(&estimate, Some((Duration::from_secs(1), &fence)))?);
        assert_eq!(disk.guard.snapshot().requested.disk_bytes()?, 1);
        let larger = resources::Estimate {
            metadata_bytes: 2,
            ..estimate
        };
        let denied = disk.resize(&larger, None).unwrap_err();
        assert_eq!(condition(&denied), Some(Condition::ResourceRefused));
        assert_eq!(disk.guard.snapshot().requested.disk_bytes()?, 1);
    }
    let held = Mutex::new(Some(held));
    let release = std::sync::atomic::AtomicBool::new(false);
    let check = || {
        if release.load(std::sync::atomic::Ordering::Relaxed)
            && let Some(peer) = held.lock().unwrap().take()
        {
            peer.release()?;
        }
        Ok(())
    };
    let writer_fence = Fence::unthrottled(&check);
    let open = |name: &str, timeout| -> Result<Sink<'_>> {
        Ok(Sink {
            file: File::create_new(root.path().join(name))?,
            disk: &disk,
            timeout,
            fence: &writer_fence,
        })
    };
    let input = format!("@read\n{}\n+\n{}\n", "ACGT".repeat(25), "I".repeat(100));
    let options = fasterp::NativeProcessOptions::for_threads(2);
    let run = |first_path, second_path, timeout| -> Result<_> {
        let mut first = input.as_bytes();
        let mut second = first;
        let window = fasterp::NativeBatchWindow::new(options.max_in_flight_batches);
        let outputs = (
            open(first_path, timeout)?,
            Some(open(second_path, timeout)?),
        );
        let result = write_buffered(outputs, |outputs| {
            fasterp::process_readers_to_gzip_with_window(
                (&mut first, Some(&mut second)),
                outputs,
                options,
                &window,
            )
        })?;
        assert!(first.is_empty() && second.is_empty());
        Ok(result)
    };
    let error = run("first", "second", Duration::from_millis(60)).unwrap_err();
    assert_eq!(condition(&error), Some(Condition::ResourceRefused));
    for name in ["first", "second"] {
        assert_eq!(root.path().join(name).metadata()?.len(), 0);
    }
    let started = disk.lock().unwrap().write_wait_started.unwrap();
    let retry = run("expired.1", "expired.2", Duration::from_millis(60)).unwrap_err();
    assert_eq!(condition(&retry), Some(Condition::ResourceRefused));
    assert_eq!(disk.lock().unwrap().write_wait_started, Some(started));
    release.store(true, std::sync::atomic::Ordering::Relaxed);
    let resumed = run("resumed.1", "resumed.2", Duration::from_secs(2))?;
    assert!(held.lock().unwrap().is_none());
    let control = run("control.1", "control.2", Duration::ZERO)?;
    assert_eq!(resumed.passed_reads, control.passed_reads);
    assert!(resumed.passed_reads > 0);
    for (resumed, control) in [("resumed.1", "control.1"), ("resumed.2", "control.2")] {
        assert_eq!(
            std::fs::read(root.path().join(resumed))?,
            std::fs::read(root.path().join(control))?
        );
    }
    drop(disk);
    assert!(pool.snapshot()?.reservations.is_empty());
    Ok(())
}
