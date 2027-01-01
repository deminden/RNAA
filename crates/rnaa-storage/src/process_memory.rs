//! Memory of this process, as the operating system reports it.
#[cfg(any(target_os = "linux", target_os = "macos"))]
use anyhow::{Context, Result};

#[cfg(target_os = "linux")]
fn rss() -> Result<u64> {
    resident().map(|[total, _]| total)
}

/// Resident memory, in total and of file mappings such as the executable.
#[cfg(target_os = "linux")]
fn resident() -> Result<[u64; 2]> {
    let data = std::fs::read_to_string("/proc/self/statm")?;
    let mut pages = data.split_whitespace().skip(1).map(str::parse::<u64>);
    let size = unsafe { libc::sysconf(libc::_SC_PAGESIZE) };
    if size <= 0 {
        anyhow::bail!("cannot determine the memory page size");
    }
    let mut bytes = || -> Result<u64> {
        pages
            .next()
            .context("missing resident memory")??
            .checked_mul(size as u64)
            .context("resident memory overflows")
    };
    Ok([bytes()?, bytes()?])
}
#[cfg(target_os = "macos")]
fn rss() -> Result<u64> {
    let mut info = std::mem::MaybeUninit::<libc::proc_taskinfo>::uninit();
    let size = std::mem::size_of::<libc::proc_taskinfo>();
    let read = unsafe {
        libc::proc_pidinfo(
            std::process::id() as i32,
            libc::PROC_PIDTASKINFO,
            0,
            info.as_mut_ptr().cast(),
            size as i32,
        )
    };
    if read != size as i32 {
        return Err(std::io::Error::last_os_error()).context("cannot observe resident memory");
    }
    Ok(unsafe { info.assume_init() }.pti_resident_size)
}
/// Current resident memory of this process, when the platform reports it.
pub fn current_process_rss() -> Option<u64> {
    #[cfg(any(target_os = "linux", target_os = "macos"))]
    {
        rss().ok().filter(|&bytes| bytes != 0)
    }
    #[cfg(not(any(target_os = "linux", target_os = "macos")))]
    {
        None
    }
}

/// glibc gives each new thread its own store of freed memory, up to eight for each processor
/// of the machine. A command starts many threads for each run, and what one run frees would
/// stay in stores that the next one does not look into.
const MOST_STORES: i32 = 8;

/// Keep the memory of a long command small. Call this before any thread starts.
pub fn limit_stores() {
    #[cfg(all(target_os = "linux", target_env = "gnu"))]
    if std::env::var_os("MALLOC_ARENA_MAX").is_none() {
        // SAFETY: it only sets a number of the allocator.
        unsafe {
            libc::mallopt(libc::M_ARENA_MAX, MOST_STORES);
        }
    }
    #[cfg(not(all(target_os = "linux", target_env = "gnu")))]
    let _ = MOST_STORES;
}

/// Return freed memory to the operating system, where the allocator keeps it.
pub fn give_back() {
    #[cfg(all(target_os = "linux", target_env = "gnu"))]
    // SAFETY: it only gives back memory that is free, and locks what it looks at.
    unsafe {
        libc::malloc_trim(0);
    }
}

/// Resident memory of this process without the code pages of its executable,
/// where the platform tells them apart. A debug build can map over 64 MiB of code.
pub fn current_process_data_rss() -> Option<u64> {
    #[cfg(target_os = "linux")]
    {
        let [total, files] = resident().ok()?;
        total.checked_sub(files).filter(|&bytes| bytes != 0)
    }
    #[cfg(not(target_os = "linux"))]
    {
        current_process_rss()
    }
}

/// Processor seconds that this process used, or its ended children.
pub fn processor_seconds(children: bool) -> Option<f64> {
    #[cfg(unix)]
    {
        let who = if children {
            libc::RUSAGE_CHILDREN
        } else {
            libc::RUSAGE_SELF
        };
        // SAFETY: the structure is plain numbers, and the call fills it.
        let usage = unsafe {
            let mut usage = std::mem::zeroed::<libc::rusage>();
            (libc::getrusage(who, &raw mut usage) == 0).then_some(usage)
        }?;
        let seconds = |time: libc::timeval| time.tv_sec as f64 + time.tv_usec as f64 / 1e6;
        Some(seconds(usage.ru_utime) + seconds(usage.ru_stime))
    }
    #[cfg(not(unix))]
    {
        let _ = children;
        None
    }
}

/// Peak resident memory since process start on the supported calibration hosts.
pub fn current_process_peak_rss() -> Option<u64> {
    #[cfg(any(target_os = "linux", target_os = "macos"))]
    {
        let mut usage = std::mem::MaybeUninit::<libc::rusage>::uninit();
        if unsafe { libc::getrusage(libc::RUSAGE_SELF, usage.as_mut_ptr()) } != 0 {
            return None;
        }
        let peak = u64::try_from(unsafe { usage.assume_init() }.ru_maxrss).ok()?;
        let bytes = if cfg!(target_os = "linux") {
            peak.checked_mul(1024)?
        } else {
            peak
        };
        Some(bytes).filter(|&bytes| bytes != 0)
    }
    #[cfg(not(any(target_os = "linux", target_os = "macos")))]
    {
        None
    }
}

/// Whether a process of this computer still exists.
pub(crate) fn is_alive(pid: u32) -> bool {
    #[cfg(unix)]
    {
        let Ok(pid) = libc::pid_t::try_from(pid) else {
            return false;
        };
        // SAFETY: signal 0 only asks whether the process exists.
        let sent = unsafe { libc::kill(pid, 0) } == 0;
        sent || std::io::Error::last_os_error().raw_os_error() == Some(libc::EPERM)
    }
    #[cfg(not(unix))]
    {
        let _ = pid;
        true
    }
}
