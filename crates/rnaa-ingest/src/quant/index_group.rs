//! One lazy, immutable counting index for a compatible group of quant workers.
use super::QuantIndexPlan;
mod admission;
pub(super) use admission::{ResidentIndex, RunLease, wait};
use anyhow::{Context, Result, bail};
use kallistors::pseudoalign::BifrostIndex;
use rnaa_storage::{Fence, ManifestArtifact, config::QuantStrand};
use std::{
    path::Path,
    sync::{
        Arc, Mutex, OnceLock,
        atomic::{AtomicUsize, Ordering},
    },
};

static NEXT_GROUP: AtomicUsize = AtomicUsize::new(1);

/// Execution-only observations; these do not participate in scientific reuse.
#[derive(Debug, Clone, serde::Serialize)]
pub struct QuantIndexStats {
    pub group_id: String,
    pub loader: &'static str,
    pub engine_version: &'static str,
    pub index_sha256: String,
    pub index_bytes: u64,
    pub load_attempts: usize,
    pub successful_loads: usize,
    pub layout_plan: Option<QuantIndexPlan>,
    pub evictions: usize,
}

/// A group owns exactly one frozen index identity. Construction does not load it.
/// All mapping/EM state remains local to each quantification call; only the
/// engine's read-only graph, transcript metadata and lookup tables are shared.
pub struct QuantIndexGroup {
    input: ManifestArtifact,
    positional: bool,
    id: String,
    index: Mutex<Option<Arc<ResidentIndex>>>,
    resident_overhead: u64,
    genes: Mutex<Option<Arc<super::unique::GeneGroups>>>,
    attempts: AtomicUsize,
    loads: AtomicUsize,
    plan: OnceLock<QuantIndexPlan>,
    evictions: AtomicUsize,
}

impl QuantIndexGroup {
    pub fn new(input: ManifestArtifact, strand: QuantStrand) -> Result<Self> {
        if input.kind != "REFERENCE_INDEX"
            || input.path.is_empty()
            || input.checksum_type != "sha256"
            || input.checksum.len() != 64
            || !input.checksum.bytes().all(|byte| byte.is_ascii_hexdigit())
            || input.bytes == 0
        {
            bail!("quant worker group requires a frozen SHA-256 reference index descriptor");
        }
        Ok(Self {
            input,
            positional: strand != QuantStrand::Unstranded,
            id: format!(
                "{}-{}",
                std::process::id(),
                NEXT_GROUP.fetch_add(1, Ordering::Relaxed)
            ),
            index: Mutex::new(None),
            resident_overhead: 0,
            genes: Mutex::new(None),
            attempts: AtomicUsize::new(0),
            loads: AtomicUsize::new(0),
            plan: OnceLock::new(),
            evictions: AtomicUsize::new(0),
        })
    }

    /// Load strand annotations for unique fragments whatever the strand setting.
    pub fn with_unique_counts(mut self, requested: bool) -> Self {
        self.positional |= requested;
        self
    }

    /// Genes of the index's transcripts, read once for all runs of the group.
    pub(super) fn genes(
        &self,
        index: &BifrostIndex,
        mapping: &ManifestArtifact,
        fence: &Fence<'_>,
    ) -> Result<Arc<super::unique::GeneGroups>> {
        let mut genes = self.genes.lock().expect("gene groups lock");
        if let Some(genes) = genes.as_ref().filter(|genes| genes.matches(mapping)) {
            return Ok(Arc::clone(genes));
        }
        let names = index.transcript_names.iter().map(String::as_str);
        let read = Arc::new(super::unique::GeneGroups::read(mapping, names, fence)?);
        *genes = Some(Arc::clone(&read));
        Ok(read)
    }

    /// Additional process memory measured before the workers start.
    pub fn with_resident_overhead(mut self, resident_bytes: u64) -> Self {
        self.resident_overhead = resident_bytes;
        self
    }

    /// Process memory that can outlive the work preceding the scheduler.
    pub fn resident_overhead(&self) -> u64 {
        self.resident_overhead
    }

    pub fn stats(&self) -> QuantIndexStats {
        QuantIndexStats {
            group_id: self.id.clone(),
            loader: if self.positional {
                "kallistors-positional-v1"
            } else {
                "kallistors-counting-v1"
            },
            engine_version: rnaa_storage::engines::KALLISTORS,
            index_sha256: self.input.checksum.clone(),
            index_bytes: self.input.bytes,
            load_attempts: self.attempts.load(Ordering::Relaxed),
            successful_loads: self.loads.load(Ordering::Relaxed),
            layout_plan: self.plan.get().cloned(),
            evictions: self.evictions.load(Ordering::Relaxed),
        }
    }

    pub fn index_input(&self) -> &ManifestArtifact {
        &self.input
    }

    pub(super) fn index_path(&self) -> &Path {
        Path::new(&self.input.path)
    }

    /// Inspect the frozen index layout before loading its mapping graph.
    pub fn preflight(&self, fence: &Fence<'_>) -> Result<QuantIndexPlan> {
        fence.poll()?;
        self.verify(fence)?;
        if let Some(plan) = self.plan.get() {
            fence.poll()?;
            return Ok(plan.clone());
        }
        let plan = QuantIndexPlan::inspect(self.index_path(), self.positional, fence)
            .context("quant index preflight failed")?;
        self.verify(fence)?;
        fence.check_now()?;
        let _ = self.plan.set(plan);
        Ok(self.plan.get().expect("installed layout plan").clone())
    }

    pub(super) fn verify(&self, fence: &Fence<'_>) -> Result<()> {
        self.input.require_current(
            fence,
            "quant worker group's frozen reference index changed; retry with the current reference",
        )
    }

    fn build(&self, threads: usize, fence: &Fence<'_>) -> Result<BifrostIndex> {
        let planned = self.plan.get().is_some();
        if planned {
            self.verify(fence)?;
        }
        fence.check_now()?;
        self.attempts.fetch_add(1, Ordering::Relaxed);
        if !planned {
            self.preflight(fence)?;
            fence.check_now()?;
        }
        // The packed loaders build the read-mapping k-mer filter once and keep
        // it with the index. The other loaders leave each run to build its own.
        let (path, threads) = (self.index_path(), threads.max(1));
        let mut index = if self.positional {
            kallistors::pseudoalign::build_bifrost_index_positional_packed_threaded(
                path, threads, false,
            )
        } else {
            kallistors::pseudoalign::build_bifrost_index_quant_packed_threaded(path, threads)
        }
        .map_err(|error| anyhow::anyhow!("failed to load kallistors index: {error}"))?;
        index.prepare_read_mapping(Default::default(), threads);
        // Loading a file does not establish that it is still the frozen input.
        self.verify(fence)?;
        Ok(index)
    }
}

#[cfg(test)]
mod tests;
#[cfg(test)]
pub(super) use tests::{admission::context as test_context, reference as test_reference};
