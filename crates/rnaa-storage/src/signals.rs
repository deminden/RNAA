//! Notice a request to end, such as that of a batch system before it kills a job.
use std::{
    sync::atomic::{AtomicBool, AtomicI32, Ordering},
    time::Duration,
};

/// The signal, or 0.
static REQUESTED: AtomicI32 = AtomicI32::new(0);

#[cfg(unix)]
extern "C" fn request(signal: libc::c_int) {
    // A second signal ends the process at once.
    if REQUESTED.swap(signal, Ordering::Relaxed) != 0 {
        // SAFETY: _exit may be called from a signal handler.
        unsafe { libc::_exit(130) };
    }
}

/// Set a flag at SIGTERM, SIGINT and SIGHUP from now on instead of ending.
pub fn note_termination() {
    #[cfg(unix)]
    for signal in [libc::SIGTERM, libc::SIGINT, libc::SIGHUP] {
        // SAFETY: the handler only touches an atomic flag or ends the process.
        unsafe { libc::signal(signal, request as *const () as libc::sighandler_t) };
    }
}

/// How long the last work may take after a request to end.
const LONGEST_END: Duration = Duration::from_secs(90);

/// From now on, end the process if the work after a signal hangs, such as at a cluster filesystem that
/// does not answer.
pub(crate) fn end_in_time() {
    static WATCH: std::sync::Once = std::sync::Once::new();
    WATCH.call_once(|| {
        let watch = std::thread::Builder::new().name("rnaa-end".into());
        // Without this thread, the command still ends as before.
        let _ = watch.spawn(watch_end);
    });
}

fn watch_end() {
    while !termination_requested() {
        std::thread::sleep(Duration::from_millis(500));
    }
    std::thread::sleep(LONGEST_END);
    eprintln!(
        "error: the command did not end within {} s of the signal and is stopped. The next command goes on from the last state on this computer",
        LONGEST_END.as_secs()
    );
    end_by_signal()
}

static DRAIN: AtomicBool = AtomicBool::new(false);

#[cfg(unix)]
extern "C" fn drain(_: libc::c_int) {
    DRAIN.store(true, Ordering::Relaxed);
}

/// Note SIGUSR1 from now on, which ends other programs. A batch system can send it to
/// all processes of a job, and only a worker of a queue acts on it.
pub fn note_drain() {
    #[cfg(unix)]
    // SAFETY: the handler only touches an atomic flag.
    unsafe {
        libc::signal(libc::SIGUSR1, drain as *const () as libc::sighandler_t);
    }
}

pub fn drain_requested() -> bool {
    DRAIN.load(Ordering::Relaxed)
}

/// Let this worker end, whichever queue it works on.
pub fn request_drain() {
    DRAIN.store(true, Ordering::Relaxed);
}

pub fn termination_requested() -> bool {
    REQUESTED.load(Ordering::Relaxed) != 0
}

/// End as the signal would have ended the process at once.
pub(crate) fn end_by_signal() -> ! {
    #[cfg(unix)]
    {
        let signal = REQUESTED.load(Ordering::Relaxed);
        // SAFETY: the default action ends the process, and _exit does if it does not.
        unsafe {
            libc::signal(signal, libc::SIG_DFL);
            libc::raise(signal);
            libc::_exit(128 + signal)
        }
    }
    #[cfg(not(unix))]
    std::process::exit(1)
}
