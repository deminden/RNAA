//! Shared actual CLI process ownership and controlled boundary waits.
use super::*;
use std::{
    process::{Child, Command, Stdio},
    thread,
    time::{Duration, Instant},
};

pub(super) struct Worker {
    pub(super) child: Child,
    pub(super) log: std::path::PathBuf,
    pub(super) trace: std::path::PathBuf,
}
impl Worker {
    pub(super) fn spawn(f: &Fixture, label: &str) -> Self {
        let log = f.root().join(format!("{label}.log"));
        let trace = f.root().join(format!("{label}.trace"));
        let file = fs::File::create(&log).unwrap();
        let child = Command::new(env!("CARGO_BIN_EXE_rnaa"))
            .arg("--root")
            .arg(f.root())
            .arg("--log-file")
            .arg(&trace)
            .arg("quant")
            .env("RUST_LOG", "info")
            .stdout(Stdio::from(file.try_clone().unwrap()))
            .stderr(Stdio::from(file))
            .spawn()
            .unwrap();
        Self { child, log, trace }
    }
    pub(super) fn finish(&mut self, ok: bool) {
        let start = Instant::now();
        loop {
            if let Some(status) = self.child.try_wait().unwrap() {
                assert_eq!(
                    status.success(),
                    ok,
                    "{}",
                    fs::read_to_string(&self.log).unwrap()
                );
                return;
            }
            assert!(
                start.elapsed() < Duration::from_secs(100),
                "{}",
                fs::read_to_string(&self.log).unwrap()
            );
            thread::sleep(Duration::from_millis(20));
        }
    }
}
impl Drop for Worker {
    fn drop(&mut self) {
        let _ = self.child.kill();
        let _ = self.child.wait();
    }
}
pub(super) fn wait(mut ready: impl FnMut() -> bool, seconds: u64) {
    let start = Instant::now();
    while !ready() {
        assert!(
            start.elapsed() < Duration::from_secs(seconds),
            "controlled SRA boundary timed out"
        );
        thread::sleep(Duration::from_millis(10));
    }
}
pub(super) fn quote(path: &Path) -> String {
    format!("'{}'", path.display().to_string().replace('\'', "'\\''"))
}
