//! Decoding an archive into FASTQ files.
use super::*;

/// Keep the admitted CPU and memory while updating the phase's disk promise.
pub(super) fn resize_phase(
    claim: &mut ResourceReservation,
    request: ResourceRequest,
    disk_wait: Duration,
    fence: &Fence<'_>,
) -> Result<()> {
    fence.poll()?;
    let mut next = claim.snapshot().requested.clone();
    if request.cpu_threads > next.cpu_threads || request.memory_bytes > next.memory_bytes {
        return Err(Condition::ResourceRefused
            .with_message("extraction exceeds its admitted execution envelope"));
    }
    next.disks = request.disks;
    if let Some(wait) = claim.resize_when_disk_allows(next, disk_wait, fence)? {
        return Err(needs(
            Condition::ResourceRefused.with_message(format_args!(
                "extraction cannot go on: its next step {wait}, and waiting for up to {} s did not help",
                disk_wait.as_secs(),
            )),
            Need::resource(wait.resource),
        ));
    }
    fence.poll()
}

/// Say how much disk the run needs beside the results of other runs.
pub(super) fn announce_disk(run: &RunRecord, archive: u64, text: u64, streamed: bool, trims: bool) {
    use rnaa_runtime::usage::gigabytes;
    let mut parts = vec![(archive, "archive")];
    if !streamed {
        parts.push((text, "extracted reads"));
    }
    if streamed || trims {
        parts.push(((text as f64 * TRIMMED_RATIO) as u64, "trimmed reads"));
    }
    let total: u64 = parts.iter().map(|(bytes, _)| bytes).sum();
    // Small runs would only fill the screen.
    if total < 1_000_000_000 {
        return;
    }
    eprintln!(
        "disk: {} needs about {} at its peak ({})",
        run.run_accession,
        gigabytes(total),
        parts
            .iter()
            .map(|(bytes, name)| format!("{} {name}", gigabytes(*bytes)))
            .collect::<Vec<_>>()
            .join(", "),
    );
}

/// Decode every biological read of the archive in its stored order.
pub(super) fn write_reads(
    source: &Source,
    survey: &Survey,
    fastq: Fastq<'_>,
    decoding: Decoding,
    mut output: Output,
    fence: &Fence<'_>,
) -> Result<output::FinishedOutput> {
    source
        .archive
        .read(
            decoding.threads as usize,
            |batch| Ok(fastq.write(batch)),
            |texts| {
                fence.poll()?;
                for (file, text) in texts.iter().enumerate() {
                    if !text.is_empty() {
                        output.write(file, text, fence)?;
                    }
                }
                Ok(())
            },
        )
        .map_err(explain)?;
    let finished = output.finish(
        survey.joined.map_or([0, 1], JoinedMates::block_mates),
        fence,
    )?;
    anyhow::ensure!(
        finished.bytes == survey.text_bytes,
        "the extracted reads have {} bytes instead of {}",
        finished.bytes,
        survey.text_bytes
    );
    Ok(finished)
}

impl Extractor<'_> {
    /// Separate the mates of a FASTQ file that holds them one after the other.
    pub(super) fn split(
        &self,
        run: &RunRecord,
        output_dir: &Path,
        claim: ResourceReservation,
        fence: &Fence<'_>,
    ) -> Result<Extracted> {
        let split::Split { finished, joined } =
            split::run(run, self.archive, self.options, output_dir, claim, fence)?;
        let records = 2 * joined.reads_per_mate;
        Ok(Extracted {
            reads: finished.artifacts,
            joined: Some(joined),
            references: Vec::new(),
            streamed: false,
            execution: ExtractExecution {
                records,
                spots: records,
                output_bytes: finished.bytes,
                skipped_spots: SkippedSpots::default(),
                max_output_bytes: self.options.max_output_bytes,
            },
            claim: finished.claim,
        })
    }

    pub(super) fn decode(
        &self,
        run: &RunRecord,
        output_dir: &Path,
        mut claim: ResourceReservation,
        decoding: Decoding,
        trimming: Option<Trimming<'_>>,
        fence: &Fence<'_>,
    ) -> Result<(Extracted, Option<Trimmed>)> {
        let source = Source::open(self.archive, self.options, fence)?;
        let rules = Rules {
            skip_incomplete: self.options.skip_incomplete_spots,
            max_line: self.options.max_line_bytes,
        };
        let survey = Survey::read(&source.archive, run, rules, fence).map_err(explain)?;
        if !survey.skipped.is_empty() {
            self.report_skipped(&run.run_accession, &survey)?;
        }
        if let Some(BeforeDecoding(act)) = &self.options.before_decoding {
            act();
            fence.check_now()?;
        }
        // Longer reads than trimming reserved memory for go to files first.
        let trimming = trimming.filter(|_| Trimmer::suits(survey.longest_mean));
        announce_disk(
            run,
            self.archive.bytes,
            survey.text_bytes,
            trimming.is_some(),
            self.trims,
        );
        let mut fastq = Fastq::new(run);
        if run.library_layout == LibraryLayout::PairedJoined {
            fastq = fastq.separate(survey.joined);
        }
        let streamed = trimming.is_some();
        let (finished, trimmed) = if let Some(trimming) = trimming {
            let (output, readers) = Output::stream(run, output_dir, claim)?;
            let (finished, trimmed) = std::thread::scope(|scope| {
                let engine = std::thread::Builder::new()
                    .name("rnaa-trim".into())
                    .spawn_scoped(scope, || trimming.run(readers, fence))?;
                // The end of the decoder, good or bad, also ends the engine.
                let decoded = write_reads(&source, &survey, fastq, decoding, output, fence);
                let trimmed = engine
                    .join()
                    .map_err(|_| anyhow::anyhow!("trimming thread panicked"))?;
                match (decoded, trimmed) {
                    (Ok(decoded), Ok(trimmed)) => Ok((decoded, trimmed)),
                    // The decoder only saw that its reader had gone.
                    (Err(error), Err(cause)) if reader_gone(&error) => {
                        Err(trimming_failed(cause, fence))
                    }
                    (Err(error), _) => Err(error),
                    (Ok(_), Err(cause)) => Err(trimming_failed(cause, fence)),
                }
            })?;
            (finished, Some(trimmed))
        } else {
            let limits = self.output_limits(run, &survey)?;
            let root = output_dir
                .parent()
                .context("extraction output has no parent")?;
            let bytes = limits
                .initial()
                .checked_add(META)
                .context("extraction size overflows")?;
            resize_phase(
                &mut claim,
                request(decoding.threads, decoding.memory, root, bytes),
                self.options.disk_wait,
                fence,
            )
            .with_context(|| {
                format!(
                    "{} needs about {} GB for its extracted reads",
                    run.run_accession,
                    survey.text_bytes.div_ceil(1_000_000_000)
                )
            })?;
            let limits = (limits, self.options.disk_wait);
            let output = Output::open(run, output_dir, claim, limits, fence)?;
            let finished = write_reads(&source, &survey, fastq, decoding, output, fence)?;
            (finished, None)
        };
        source.verify(fence)?;
        let extracted = Extracted {
            reads: finished.artifacts,
            joined: survey.joined,
            references: source.references,
            streamed,
            execution: ExtractExecution {
                records: survey.records,
                spots: survey.spots,
                output_bytes: finished.bytes,
                skipped_spots: survey.skipped,
                max_output_bytes: self.options.max_output_bytes,
            },
            claim: finished.claim,
        };
        Ok((extracted, trimmed))
    }

    pub(super) fn output_limits(&self, run: &RunRecord, survey: &Survey) -> Result<OutputLimits> {
        let expected = survey.text_bytes;
        let maximum = (self.options.max_output_bytes > 0).then_some(self.options.max_output_bytes);
        if let Some(maximum) = maximum
            && expected > maximum
        {
            return Err(needs(Condition::ResourceRefused.with_message(format_args!(
                "{} needs {expected} bytes for its extracted reads, above extract.max_output_bytes = {maximum}; raise it, or set it to 0 for no fixed limit",
                run.run_accession
            )), Need::Setting("extract.max_output_bytes")));
        }
        Ok(OutputLimits {
            maximum,
            expected: Some(expected),
        })
    }

    pub(super) fn report_skipped(&self, run: &str, survey: &Survey) -> Result<()> {
        let (skipped, spots) = (survey.skipped, survey.spots);
        eprintln!(
            "note: {run}: left out {} of {spots} spots: {} with a read of only one mate, {} without a read",
            skipped.total(),
            skipped.one_mate,
            skipped.absent,
        );
        self.db.append_event(
            "extract",
            Some(run),
            "left out incomplete spots",
            serde_json::json!({"spots": spots, "skipped_spots": skipped}),
        )
    }
}
