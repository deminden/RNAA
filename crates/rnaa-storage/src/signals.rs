//! Notice a request to end, such as that of a batch system before it kills a job.
use std::sync::atomic::{AtomicBool, Ordering};

static REQUESTED: AtomicBool = AtomicBool::new(false);

#[cfg(unix)]
extern "C" fn request(_: libc::c_int) {
    // A second signal ends the process at once.
    if REQUESTED.swap(true, Ordering::Relaxed) {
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
    REQUESTED.load(Ordering::Relaxed)
}
