//! Structural phase/output estimates, bounded staging and native shape checks.
use super::*;

impl Plan {
    pub fn write_decoded_fasta(
        &self,
        source: &Path,
        mut output: impl io::Write,
        fence: &Fence<'_>,
    ) -> Result<()> {
        fence.poll()?;
        let mut reader = open_decoded(File::open(source)?)?.take(self.fasta.decoded_bytes);
        let mut buffer = [0_u8; 65536];
        let mut hash = Sha256::new();
        let mut written = 0_u64;
        loop {
            fence.poll()?;
            let n = reader.read(&mut buffer)?;
            if n == 0 {
                break;
            }
            let bytes = &buffer[..n];
            output.write_all(bytes)?;
            hash.update(bytes);
            rnaa_runtime::metrics::add(rnaa_runtime::metrics::Counter::Sha256Bytes, n as u64);
            written += n as u64;
        }
        if written != self.fasta.decoded_bytes || reader.into_inner().read(&mut [0_u8; 1])? != 0 {
            return Err(Condition::InputChanged
                .with_message("decoded FASTA changed beyond its staging promise"));
        }
        if hex::encode(hash.finalize()) != self.fasta.decoded_sha256 {
            return Err(
                Condition::InputChanged.with_message("decoded FASTA changed after planning")
            );
        }
        fence.poll()
    }
    pub fn validate_outputs(
        &self,
        bundle: &rnaa_storage::ReferenceBundle,
        report: &kallistors::index::IndexBuildReport,
    ) -> Result<()> {
        if report.transcripts as u64 != self.fasta.transcripts
            || report.kmers as u64 > self.fasta.unique_kmers_upper
            || report.unitigs as u64 > self.fasta.unique_kmers_upper
        {
            return Err(Condition::ResourceRefused
                .with_message("native reference build exceeded its planned graph shape"));
        }
        if std::fs::metadata(&bundle.kallisto_index_path)?.len() > self.index_bytes {
            return Err(Condition::ResourceRefused
                .with_message("native reference index exceeded its serialized output promise"));
        }
        let table_bytes = std::fs::metadata(&bundle.tx2gene_path)?
            .len()
            .checked_add(
                std::fs::metadata(
                    bundle
                        .gene_annotation_path
                        .as_ref()
                        .context("missing annotation output")?,
                )?
                .len(),
            )
            .context("reference table bytes overflow")?;
        if table_bytes > self.table_bytes {
            return Err(Condition::ResourceRefused
                .with_message("reference tables exceeded their output promise"));
        }
        Ok(())
    }
    pub fn inspect(
        [cdna, gtf]: [SourceCopy<'_>; 2],
        config: &RefsConfig,
        context: &ExecutionResources,
        workspace: &Path,
        fence: &Fence<'_>,
    ) -> Result<Self> {
        let limits = Limits::try_from(config)?;
        let scan_memory = (limits.line as u64)
            .checked_mul(16)
            .and_then(|n| n.checked_add(64 * MIB))
            .context("reference scan memory overflows")?;
        let mut unique = UniqueWords::new(context, scan_memory, workspace, Some(cdna), fence)?;
        let (mut fasta, multiple_members) = cdna.parse(fence, |source| {
            scan_fasta(source, limits, config.index_k, &mut unique, fence)
        })?;
        fasta.clean_unique_kmers = unique.finish()?;
        fasta.unique_kmers_upper = fasta
            .clean_unique_kmers
            .saturating_add(fasta.uncertain_kmers)
            .min(fasta.kmer_positions);
        if fasta.unique_kmers_upper > u32::MAX as u64 {
            return Err(Condition::ResourceRefused
                .with_message("reference graph upper bound exceeds the engine's node width"));
        }
        let gtf_limits = Limits {
            decoded: limits
                .decoded
                .map(|n| n.saturating_sub(fasta.decoded_bytes)),
            ..limits
        };
        let guard = context.reserve(
            "gtf_plan",
            ResourceRequest::new(1, scan_memory, gtf.disk_remaining().into_iter().collect()),
            fence,
        )?;
        let gtf_plan = gtf.parse(fence, |source| scan_gtf(source, gtf_limits, fence))?;
        drop(guard);
        let u = u128::from(fasta.unique_kmers_upper);
        let p = u128::from(fasta.kmer_positions);
        let t = u128::from(fasta.transcripts);
        let names = u128::from(fasta.name_bytes);
        let rows = u128::from(gtf_plan.rows);
        let strings = u128::from(gtf_plan.string_bytes);
        let budget = usize::try_from(context.limits().cpu_threads).unwrap_or(usize::MAX);
        let threads = if config.index_threads == 0 {
            budget
        } else {
            config.index_threads.min(budget)
        };
        // FASTA loading is serial in the native builder. While decoding over
        // a pipe, the producer can use a second CPU until the graph build.
        let stream_fasta = multiple_members && threads >= 2 && fasta_pipe().is_ok();
        let inventory = serde_json::to_vec(&(cdna.input, gtf.input))?.len() as u128;
        let metadata = 16 * u128::from(MIB) + inventory * 32;
        // Collection and radix sort need at most two u64 words per position
        // plus bounded worker scratch. Charge 18 bytes per position, with
        // separate allowances for the compacted graph and loaded transcripts.
        // Calibrated on synthetic and human references in review/reports/WP6.md.
        let native = 64 * u128::from(MIB)
            + u * 32
            + p * 18
            + u128::from(fasta.decoded_bytes) * 8
            + t * 1024
            + names * 8
            + (threads as u128) * (16 * u128::from(MIB) + p / 2);
        let annotation = 64 * u128::from(MIB)
            + rows * 512
            + strings * 8
            + t * 512
            + names * 8
            + gtf_plan.max_line as u128 * 16;
        Ok(Self {
            model: "kallistors-reference-build-v2",
            staging_bytes: if multiple_members && !stream_fasta {
                fasta.decoded_bytes
            } else {
                0
            },
            stream_fasta,
            memory_bytes: u64::try_from(
                native.max(annotation).max(u128::from(scan_memory)) + metadata * 4,
            )?,
            copy_bytes: cdna
                .input
                .bytes
                .checked_add(gtf.input.bytes)
                .context("reference copy bytes overflow")?,
            // Serialized index: measured at most 13 bytes per unique k-mer
            // (short unitigs) and 133 per transcript; the bound is about four
            // times that. A larger index fails `validate_outputs`.
            index_bytes: u64::try_from(
                64 * u128::from(MIB) + u * 48 + p * 4 + t * 256 + names * 8,
            )?,
            table_bytes: u64::try_from(65536 + strings * 4 + rows * 128)?,
            metadata_bytes: u64::try_from(metadata)?,
            threads,
            fasta,
            gtf: gtf_plan,
        })
    }
    pub fn request(
        &self,
        generations: &Path,
        catalog: &Path,
        workspace: &Path,
    ) -> Result<ResourceRequest> {
        let future = self
            .index_bytes
            .checked_add(self.table_bytes)
            .and_then(|n| n.checked_add(self.metadata_bytes))
            .context("reference disk promises overflow")?;
        let mut disks = vec![
            DiskRequest::new(generations, future),
            DiskRequest::new(catalog, self.metadata_bytes),
        ];
        if self.staging_bytes > 0 {
            disks.push(DiskRequest::new(workspace, self.staging_bytes));
        }
        Ok(ResourceRequest::new(
            self.threads as u64,
            self.memory_bytes,
            disks,
        ))
    }
}
