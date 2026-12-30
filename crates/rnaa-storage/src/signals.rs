//! Notice a request to end, such as that of a batch system before it kills a job.
use std::sync::atomic::{AtomicI32, Ordering};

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
