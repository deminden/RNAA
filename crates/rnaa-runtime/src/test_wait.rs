//! The one place RNAA's tests let wall-clock time pass.
//!
//! Integration-test binaries deny direct calls to `std::thread::sleep`.
//! Use readiness messages for controllable operations and bounded polling
//! for external state.
//!
//! * [`poll`] — observing state with no notification hook, such as an
//!   `rnaa` process's catalog or resource claims. Prefer channels for
//!   threads and [`child_ready`] for controlled subprocesses. A fixture that
//!   exercises a real HTTP deadline can use this cadence to pace its peer.
//!
//! Keeping this here makes the remaining waits countable and lets the poll
//! interval be tuned in one place.
#![allow(clippy::disallowed_methods)]

use anyhow::Context;
use std::{
    fs,
    io::{self, BufRead, BufReader, Write},
    path::Path,
    process::{Child, Command, ExitStatus, Stdio},
    sync::mpsc,
    thread,
    time::{Duration, Instant},
};

const READY: &str = "RNAA-TEST-READY ";

/// Reap a test subprocess even when a readiness check or assertion fails.
pub struct KillOnDrop(pub Child);

impl KillOnDrop {
    pub fn terminate(&mut self) -> io::Result<ExitStatus> {
        self.0.kill()?;
        self.0.wait()
    }
}

impl Drop for KillOnDrop {
    fn drop(&mut self) {
        let _ = self.0.kill();
        let _ = self.0.wait();
    }
}

/// Run one named test in a subprocess that can report readiness.
pub fn test_command(name: &str) -> io::Result<Command> {
    let mut command = Command::new(std::env::current_exe()?);
    command
        .args(["--exact", name, "--nocapture"])
        .stdout(Stdio::piped());
    Ok(command)
}

/// Run exactly one test with a fixture environment setting.
pub fn run_exact_test(name: &str, variable: &str, value: &str) -> anyhow::Result<()> {
    let output = test_command(name)?.env(variable, value).output()?;
    let stdout = String::from_utf8_lossy(&output.stdout);
    anyhow::ensure!(
        output.status.success() && stdout.contains("1 passed;"),
        "{name} did not pass in its own process\n{stdout}\n{}",
        String::from_utf8_lossy(&output.stderr)
    );
    Ok(())
}

/// Run the fixture in a subprocess unless this is already that subprocess.
pub fn ran_in_own_process(module: &str, test: &str) -> anyhow::Result<bool> {
    const VARIABLE: &str = "RNAA_ISOLATED_TEST";
    let (_, module) = module.split_once("::").context("isolated test module")?;
    let name = format!("{module}::{test}");
    if std::env::var(VARIABLE).as_deref() == Ok(&name) {
        return Ok(false);
    }
    run_exact_test(&name, VARIABLE, &name)?;
    Ok(true)
}

/// Keep the child running after its first signal, and reap it if readiness fails.
pub fn spawn_ready(command: &mut Command, timeout: Duration) -> io::Result<(KillOnDrop, String)> {
    let mut child = KillOnDrop(command.spawn()?);
    let value = child_ready(&mut child.0, timeout)?;
    Ok((child, value))
}

/// Start a parked test worker and retain its diagnostics in the fixture directory.
pub fn spawn_logged(
    root: &Path,
    name: &str,
    configure: impl FnOnce(&mut Command),
) -> anyhow::Result<(KillOnDrop, String)> {
    let stderr = root.join("worker.stderr");
    let mut command = test_command(name)?;
    command
        .stdin(Stdio::null())
        .stderr(fs::File::create(&stderr)?);
    configure(&mut command);
    spawn_ready(&mut command, Duration::from_secs(15))
        .with_context(|| format!("{name}: {}", fs::read_to_string(stderr).unwrap_or_default()))
}

type Observer = (&'static str, Box<dyn FnMut() -> bool>);

thread_local! {
    static OBSERVER: std::cell::Cell<Option<Observer>> = const { std::cell::Cell::new(None) };
}

/// Observe one named boundary on this worker thread.
pub fn observe(name: &'static str, reached: mpsc::Sender<()>) {
    observe_while(name, move || {
        let _ = reached.send(());
        false
    });
}

/// Observe a worker boundary until the callback returns false.
pub fn observe_while(name: &'static str, notify: impl FnMut() -> bool + 'static) {
    OBSERVER.set(Some((name, Box::new(notify))));
}

/// Signal an observer registered on this thread, if any.
pub fn reached(name: &'static str) {
    if let Some((expected, mut notify)) = OBSERVER.take()
        && (expected != name || notify())
    {
        OBSERVER.set(Some((expected, notify)));
    }
}

/// Interval between observations of another process's state.
pub const POLL: Duration = Duration::from_millis(10);

/// Pause for one polling interval inside a bounded observation loop.
pub fn poll() {
    std::thread::sleep(POLL);
}

/// Poll `ready` until it returns true, panicking with `what` after `timeout`.
#[track_caller]
pub fn until(timeout: Duration, what: &str, mut ready: impl FnMut() -> bool) {
    until_some(
        timeout,
        || format!("timed out waiting for {what}"),
        || ready().then_some(()),
    );
}

/// Return an observed value, constructing its diagnostic only on timeout.
#[track_caller]
pub fn until_some<T>(
    timeout: Duration,
    diagnostic: impl FnOnce() -> String,
    mut ready: impl FnMut() -> Option<T>,
) -> T {
    let started = Instant::now();
    loop {
        if let Some(value) = ready() {
            return value;
        }
        if started.elapsed() >= timeout {
            panic!("{}", diagnostic());
        }
        poll();
    }
}

/// Report the reached boundary to a parent reading the worker's piped stdout.
pub fn announce_ready(value: &str) -> io::Result<()> {
    let mut stdout = io::stdout().lock();
    writeln!(stdout, "{READY}{value}")?;
    stdout.flush()
}

/// Signal the completed boundary and keep its owned resources live.
pub fn park_ready(value: &str) -> anyhow::Result<()> {
    announce_ready(value)?;
    park_forever()
}

/// Wait for a worker boundary without polling files or assuming launch time.
/// The caller owns the child and must reap it on failure.
pub fn child_ready(child: &mut Child, timeout: Duration) -> io::Result<String> {
    let (send, receive) = mpsc::channel();
    watch_child_ready(child, move |boundary| {
        let _ = send.send(boundary);
        false
    })?;
    match receive.recv_timeout(timeout) {
        Ok(Ok(Some(value))) => Ok(value),
        Ok(Err(error)) => Err(error),
        Err(mpsc::RecvTimeoutError::Timeout) => Err(io::Error::new(
            io::ErrorKind::TimedOut,
            "test worker did not signal readiness",
        )),
        Ok(Ok(None)) | Err(mpsc::RecvTimeoutError::Disconnected) => {
            let mut message = "test worker closed stdout before signaling readiness".to_owned();
            if let Some(status) = child.try_wait()? {
                message.push_str(&format!(" ({status})"));
            }
            Err(io::Error::new(io::ErrorKind::UnexpectedEof, message))
        }
    }
}

/// Forward readiness messages from one child, with `Ok(None)` at EOF.
/// Return false from the listener to stop reading the pipe.
pub fn watch_child_ready(
    child: &mut Child,
    mut listen: impl FnMut(io::Result<Option<String>>) -> bool + Send + 'static,
) -> io::Result<()> {
    let stdout = child
        .stdout
        .take()
        .ok_or_else(|| io::Error::other("test worker stdout must be piped"))?;
    thread::spawn(move || {
        for line in BufReader::new(stdout).lines() {
            match line {
                Ok(line) => {
                    if let Some((_, value)) = line.split_once(READY)
                        && !listen(Ok(Some(value.to_owned())))
                    {
                        return;
                    }
                }
                Err(error) => {
                    listen(Err(error));
                    return;
                }
            }
        }
        listen(Ok(None));
    });
    Ok(())
}

/// Keep process-held resources alive until the parent terminates the worker.
pub fn park_forever() -> ! {
    loop {
        thread::park();
    }
}
