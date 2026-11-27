//! Scoped controls for fake native execution and immediate cleanup assertions.
use anyhow::{Context, Result, bail, ensure};
use rnaa_storage::{Fence, generations::GenerationHead, subprocess as child};
use std::time::{Duration, Instant};
use std::{
    fs::{File, OpenOptions},
    io::{Read, Write},
    path::Path,
    process::Command,
};

// An unrelated concurrent fork can retain this project's CLOEXEC descriptors
// until exec. Run cases that require immediate lock release in a fresh process,
// where other cases cannot inherit its locks.
pub(super) fn isolated_extraction_case(name: &str) -> Result<bool> {
    const WORKER: &str = "RNAA_EXTRACT_ISOLATED_CASE";
    const ENTRY: &str = "RNAA_EXTRACT_ISOLATED_ENTRY";
    if std::env::var_os(WORKER).as_deref() == Some(std::ffi::OsStr::new(name)) {
        let entry = std::env::var_os(ENTRY).context("missing isolated test entry receipt")?;
        std::fs::write(entry, name)?;
        return Ok(true);
    }
    let receipt = tempfile::tempdir()?;
    let entry = receipt.path().join("entered");
    let owner = File::create(receipt.path().join("test.lock"))?;
    owner.lock()?;
    let mut command = child::GuardedCommand::new(std::env::current_exe()?);
    command
        .args(["--exact", &format!("extract::{name}"), "--nocapture"])
        .env(WORKER, name)
        .env(ENTRY, &entry);
    let deadline = Duration::from_secs(60);
    let fence = Fence::never();
    let fence = fence.with_deadline(Instant::now(), deadline, &|| {
        anyhow::anyhow!("isolated extraction test exceeded its outer deadline")
    });
    let mut output = Vec::new();
    child::supervise_guarded(
        &command,
        &crate::extract::guardian_launcher()?,
        &[&owner],
        512 * 1024 * 1024,
        deadline,
        &fence,
        |chunk| {
            if output.len().saturating_add(chunk.len()) > 64 * 1024 {
                bail!("isolated extraction test exceeded its diagnostic allowance");
            }
            output.extend_from_slice(chunk);
            Ok(())
        },
    )
    .with_context(|| {
        format!(
            "isolated extraction case {name}: {}",
            String::from_utf8_lossy(&output)
        )
    })?;
    if std::fs::read(&entry)
        .with_context(|| format!("isolated extraction case {name} did not enter its test"))?
        != name.as_bytes()
    {
        bail!("isolated extraction test entry differs from its requested case");
    }
    Ok(false)
}

#[test]
fn an_unknown_isolated_case_cannot_pass_by_running_zero_tests() -> Result<()> {
    let error = isolated_extraction_case("__rnaa_missing_extraction_case__")
        .expect_err("a zero-test child must not satisfy an isolated case");
    assert_eq!(
        error
            .downcast_ref::<std::io::Error>()
            .map(std::io::Error::kind),
        Some(std::io::ErrorKind::NotFound),
        "{error:#}"
    );
    Ok(())
}

fn quote(path: &std::path::Path) -> String {
    format!("'{}'", path.display().to_string().replace('\'', "'\\''"))
}
fn open_gate(fifo: &Path) -> Result<File> {
    let result = Command::new("mkfifo").arg(fifo).output()?;
    ensure!(
        result.status.success(),
        "cannot create decoder gate: {}",
        String::from_utf8_lossy(&result.stderr)
    );
    Ok(OpenOptions::new().read(true).write(true).open(fifo)?)
}

pub(super) struct DecoderGate {
    reader: File,
    ready: File,
    release: File,
}

impl DecoderGate {
    pub(super) fn new(root: &Path, script: &str) -> Result<(Self, String)> {
        let ready_path = root.join("native-started");
        let release_path = root.join("release-native");
        let ready = open_gate(&ready_path)?;
        let reader = File::open(&ready_path)?;
        let release = open_gate(&release_path)?;
        let original = "dump) for last do :; done; /bin/cat \"$last\";;";
        ensure!(
            script.contains(original),
            "fake extractor is missing its decode command"
        );
        let script = script.replace(original, &format!(
            "dump) for last do :; done; printf S > {}; IFS= read -r release < {} && /bin/cat \"$last\";;",
            quote(&ready_path), quote(&release_path)
        ));
        Ok((
            Self {
                reader,
                ready,
                release,
            },
            script,
        ))
    }

    /// Run the action after the decoder starts. It may release the decoder or
    /// leave it blocked for the supervisor to kill. An early exit closes the
    /// readiness writer so the control thread immediately receives EOF.
    pub(super) fn during(
        self,
        extract: impl FnOnce() -> Result<GenerationHead>,
        on_start: impl FnOnce() -> Result<bool> + Send,
    ) -> Result<Result<GenerationHead>> {
        std::thread::scope(move |scope| {
            let Self {
                mut reader,
                ready,
                release,
            } = self;
            let mut release_writer = release.try_clone()?;
            let control = scope.spawn(move || -> Result<()> {
                let mut signal = [0];
                reader
                    .read_exact(&mut signal)
                    .context("fake extractor did not reach its controlled boundary")?;
                ensure!(&signal == b"S", "unexpected decoder readiness signal");
                if on_start()? {
                    release_writer.write_all(b"continue\n")?;
                }
                Ok(())
            });
            let extraction = extract();
            drop(ready);
            if let Err(control_error) = control.join().expect("decoder control thread") {
                return match extraction {
                    Err(error) => Err(error.context(control_error)),
                    Ok(head) => Err(control_error.context(format!(
                        "extraction completed generation {} before test control completed",
                        head.generation_id
                    ))),
                };
            }
            Ok(extraction)
        })
    }
}
