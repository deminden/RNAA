//! Structural phase/output estimates and native shape checks.
use super::*;

impl Plan {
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
        let mut fasta = cdna.parse(fence, |source| {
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
        let inventory = serde_json::to_vec(&(cdna.input, gtf.input))?.len() as u128;
        let metadata = 16 * u128::from(MIB) + inventory * 32;
        // Collection and radix sort need at most two u64 words per position
        // plus bounded worker scratch. Charge 18 bytes per position, with
        // separate allowances for the compacted graph and loaded transcripts.
        // Calibrated on synthetic and human references in review/reports/WP6.md.
        let text = u128::from(fasta.decoded_bytes);
        let small = 64 * u128::from(MIB)
            + u * 32
            + p * 18
            + text * 8
            + t * 1024
            + names * 8
            + (threads as u128) * (16 * u128::from(MIB) + p / 2);
        // Several workers remove repeated k-mers before the common sort, so
        // large references need far less than that. One worker keeps them all.
        let collected = if threads == 1 { 8 } else { 3 };
        let large = 3 * 1024 * u128::from(MIB)
            + u * 16
            + p * collected
            + text * 2
            + t * 1024
            + names * 8
            + (threads as u128) * 16 * u128::from(MIB);
        let native = small.min(large);
        let annotation = 64 * u128::from(MIB)
            + rows * 512
            + strings * 8
            + t * 512
            + names * 8
            + gtf_plan.max_line as u128 * 16;
        Ok(Self {
            model: "kallistors-reference-build-v3",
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
            // Disk to keep free for it. GENCODE v50 needs 6.6 bytes per unique
            // k-mer and the least favourable measured reference 13.
            index_reserved_bytes: u64::try_from(
                64 * u128::from(MIB) + u * 20 + p + t * 256 + names * 8,
            )?,
            table_bytes: u64::try_from(65536 + strings * 4 + rows * 128)?,
            metadata_bytes: u64::try_from(metadata)?,
            threads,
            fasta,
            gtf: gtf_plan,
        })
    }
    pub fn request(&self, generations: &Path, catalog: &Path) -> Result<ResourceRequest> {
        let future = self
            .index_reserved_bytes
            .checked_add(self.table_bytes)
            .and_then(|n| n.checked_add(self.metadata_bytes))
            .context("reference disk promises overflow")?;
        let disks = vec![
            DiskRequest::new(generations, future),
            DiskRequest::new(catalog, self.metadata_bytes),
        ];
        Ok(ResourceRequest::new(
            self.threads as u64,
            self.memory_bytes,
            disks,
        ))
    }
}
