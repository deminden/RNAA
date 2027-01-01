//! Trimming and mapping the reads of an archive as they are decoded.
use super::*;

impl Trimming<'_> {
    /// Process the reads that `decode` writes. Its end, good or bad, also ends the rest.
    pub(super) fn beside<T>(
        self,
        run: &RunRecord,
        survey: &Survey,
        (readers, decoded): (Vec<MateReader>, Written),
        decode: impl FnOnce() -> Result<T>,
        fence: &Fence<'_>,
    ) -> Result<(T, Processed)> {
        let Some(mapping) = self.mapping else {
            let trim = move || {
                self.trimmer
                    .run(readers, &self.directory, self.guard, self.disk_wait, fence)
            };
            let joined = || join(trim, decode, fence);
            let (decoded, trimmed) = stall::watched(&[&decoded], fence, joined)?;
            let mapped = None;
            return Ok((decoded, Processed { trimmed, mapped }));
        };
        let mates = readers.len();
        let (writers, readers_of_trimmed, written) = pipe(Link::TO_MAPPING, mates);
        let reads = Arriving {
            readers: readers_of_trimmed,
            fragments: survey.records / mates as u64,
            text_bytes: survey.text_bytes,
            one_thread: mapping.config.quant.threads == 1
                || mapping.resources.limits().cpu_threads == 1,
        };
        let trim = || {
            self.trimmer
                .run_live(readers, writers, &written, &self.guard)
        };
        let joined = || {
            std::thread::scope(|scope| {
                let mapper = std::thread::Builder::new()
                    .name("rnaa-map".into())
                    .spawn_scoped(scope, || mapping.run(run, reads, fence))?;
                let processed = join(trim, decode, fence);
                let mapped = mapper
                    .join()
                    .map_err(|_| anyhow::anyhow!("mapping thread panicked"))?;
                match (processed, mapped) {
                    (Ok((decoded, trimmed)), Ok(mapped)) => {
                        let mapped = Some(mapped);
                        Ok((decoded, Processed { trimmed, mapped }))
                    }
                    // The mapping only saw that its reads ended too early.
                    (Err(error), Err(cause)) if has_io_error(&cause, ErrorKind::UnexpectedEof) => {
                        Err(error)
                    }
                    (_, Err(cause)) => {
                        fence.check_now()?;
                        // With files instead of memory it would need even longer.
                        if rnaa_storage::memory_turn::stepped_aside(
                            mapping.root,
                            &run.run_accession,
                        ) {
                            return Err(cause);
                        }
                        Err(StreamingFailed::Mapping(format!("{cause:#}")).into())
                    }
                    (Err(error), Ok(_)) => Err(error),
                }
            })
        };
        stall::watched(&[&decoded, &written], fence, joined)
    }
}

impl Mapping<'_> {
    fn run(self, run: &RunRecord, reads: Arriving, fence: &Fence<'_>) -> Result<Direct> {
        self.direct.map(
            run,
            self.extraction,
            reads,
            self.config,
            (self.resources, self.root),
            fence,
        )
    }
}

fn join<T>(
    trim: impl FnOnce() -> Result<Trimmed> + Send,
    decode: impl FnOnce() -> Result<T>,
    fence: &Fence<'_>,
) -> Result<(T, Trimmed)> {
    std::thread::scope(|scope| {
        let engine = std::thread::Builder::new()
            .name("rnaa-trim".into())
            .spawn_scoped(scope, trim)?;
        let decoded = decode();
        let trimmed = engine
            .join()
            .map_err(|_| anyhow::anyhow!("trimming thread panicked"))?;
        match (decoded, trimmed) {
            (Ok(decoded), Ok(trimmed)) => Ok((decoded, trimmed)),
            // The decoder only saw that its reader had gone.
            (Err(error), Err(cause)) if has_io_error(&error, ErrorKind::BrokenPipe) => {
                Err(trimming_failed(cause, fence))
            }
            (Err(error), _) => Err(error),
            (Ok(_), Err(cause)) => Err(trimming_failed(cause, fence)),
        }
    })
}

/// Missing disk space and lost ownership would also stop the longer way.
fn trimming_failed(cause: anyhow::Error, fence: &Fence<'_>) -> anyhow::Error {
    if let Err(stopped) = fence.check_now() {
        return stopped;
    }
    if rnaa_storage::error::condition(&cause) == Some(Condition::ResourceRefused) {
        return cause.context("trimming during extraction failed");
    }
    StreamingFailed::Trimming(format!("{cause:#}")).into()
}

fn has_io_error(error: &anyhow::Error, kind: ErrorKind) -> bool {
    error.chain().any(|cause| {
        cause
            .downcast_ref::<std::io::Error>()
            .is_some_and(|error| error.kind() == kind)
    })
}
