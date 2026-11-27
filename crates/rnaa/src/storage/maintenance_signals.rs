//! Cooperative maintenance cancellation without a worker lease that would pin
//! the same generations this command must exclusively maintain.
use anyhow::Result;
use rnaa_runtime::FenceProbe;
use rnaa_storage::error::Condition;
use std::sync::atomic::{AtomicBool, Ordering};
static CANCELLED: AtomicBool = AtomicBool::new(false);
extern "C" fn cancel(_: libc::c_int) {
    CANCELLED.store(true, Ordering::Relaxed);
}
pub(super) struct Signals(Vec<(libc::c_int, libc::sigaction)>);
impl Signals {
    pub fn install() -> Result<Self> {
        CANCELLED.store(false, Ordering::Relaxed);
        let mut guard = Self(Vec::new());
        for signal in [libc::SIGINT, libc::SIGTERM] {
            // sigaction is initialized completely before installation; the
            // signal handler performs only a lock-free atomic store.
            let mut action: libc::sigaction = unsafe { std::mem::zeroed() };
            action.sa_sigaction = cancel as *const () as usize;
            unsafe {
                libc::sigemptyset(&mut action.sa_mask);
            }
            let mut old = unsafe { std::mem::zeroed() };
            if unsafe { libc::sigaction(signal, &action, &mut old) } != 0 {
                return Err(std::io::Error::last_os_error().into());
            }
            guard.0.push((signal, old));
        }
        Ok(guard)
    }
}
impl FenceProbe for Signals {
    fn probe(&self, _force: bool) -> Result<()> {
        if CANCELLED.load(Ordering::Relaxed) {
            return Err(Condition::Cancelled.with_message("storage maintenance cancelled"));
        }
        Ok(())
    }
}
impl Drop for Signals {
    fn drop(&mut self) {
        for (signal, old) in self.0.iter().rev() {
            unsafe {
                libc::sigaction(*signal, old, std::ptr::null_mut());
            }
        }
    }
}
