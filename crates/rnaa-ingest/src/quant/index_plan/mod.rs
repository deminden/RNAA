//! Bounded layout inspection of the current counting and positional loaders' kallisto v13 input.
mod bitmap;
mod intersections;
mod reader;
#[cfg(test)]
mod tests;
use anyhow::{Context, Result, bail};
use intersections::Intersections;
use reader::{Reader, add};
use rnaa_storage::Fence;
use std::path::Path;

const PAIR_CACHE_MINIMUM_CARDINALITY: u64 = 128;

#[derive(PartialEq, Eq)]
enum Inspection {
    Names,
    Counting,
    Positional,
}

#[derive(Debug, Default, Clone, serde::Serialize)]
pub struct QuantIndexPlan {
    pub model: &'static str,
    pub file_bytes: u64,
    pub index_version: u64,
    pub k: u32,
    pub g: u32,
    pub graph_header: u64,
    pub metadata_header: u64,
    pub unitigs: u64,
    pub kmer_nodes: u64,
    pub abundant_nodes: u64,
    pub decoded_graph_bases: u64,
    pub max_unitig_bases: u64,
    pub minimizer_buckets: u64,
    pub graph_bitmap_values: u64,
    pub special_minimizers: u64,
    pub special_bitmap_values: u64,
    pub mphf_words: u64,
    pub mphf_levels: u64,
    pub mphf_elements: u64,
    pub mphf_serialized_bytes: u64,
    pub mphf_final_entries: u64,
    pub dlist_entries: u64,
    pub nodes: u64,
    pub ec_blocks: u64,
    pub ec_values_upper: u64,
    pub max_ec_cardinality: u64,
    pub pair_cache_candidate_blocks: u64,
    pub non_single_subset_classes_upper: u64,
    pub non_single_subset_members_upper: u64,
    pub max_ec_target: Option<u32>,
    pub max_node_payload_bytes: u64,
    pub max_bitmap_payload_bytes: u64,
    /// Bootstrap samples that each run draws beside this index.
    pub bootstraps: u32,
    pub keep_bootstraps: bool,
    pub transcripts: u64,
    pub transcript_name_bytes: u64,
    pub max_transcript_name_bytes: u64,
    pub has_shade_names: bool,
    pub onlist_values: u64,
    pub orientation_bitmap_count: u64,
    pub orientation_bitmap_bytes: u64,
    pub orientation_bitmap_values: u64,
    #[serde(skip)]
    pub(super) positional: bool,
    pub resident_estimate_bytes: u64,
    pub load_peak_estimate_bytes: u64,
}
impl QuantIndexPlan {
    pub(super) fn annotation_pair_cache_bytes(&self, workers: u128) -> u128 {
        let blocks = u128::from(self.pair_cache_candidate_blocks);
        if blocks < 2 {
            return 0;
        }
        // Kallistors keys the cache by two distinct, borrowed index slices.
        // Each worker can store at most one intersection per unordered pair.
        let pairs = blocks * (blocks - 1) / 2;
        let entry_bytes = 4 * u128::from(self.max_ec_cardinality.min(4096));
        let mib = 1024 * 1024;
        let owned = pairs.saturating_mul(entry_bytes).saturating_mul(workers);
        // Slot tables allocate on first use. Allow for replacement entries
        // alongside the engine's 6 MiB of slots and 64 MiB of stored values.
        8 * mib + owned.min(64 * mib)
    }

    pub(super) fn intersection_classes_upper(&self) -> u64 {
        // The default counting path intersects nonempty index blocks, then
        // applies the same on-list mask to every result. Mates intersect too.
        // Positional filters, shade expansion and D-list cases retain the
        // original transcript-subset bound in the caller.
        if !self.positional && !self.has_shade_names && self.dlist_entries == 0 {
            (1_u64 << self.ec_blocks.min(32)) - 1
        } else {
            u64::MAX
        }
    }

    /// The engine's k-mer membership filter: 12 bits per graph k-mer in
    /// 64-byte blocks over 1,024 partitions, for at most 2^29 k-mers.
    /// Decoded graph bases bound the k-mers from above.
    fn kmer_filter_bytes(&self) -> u128 {
        const PARTITIONS: u128 = 1024;
        let kmers = u128::from(self.decoded_graph_bases).min(1 << 29);
        (kmers * 12).div_ceil(512 * PARTITIONS).max(1) * PARTITIONS * 64
    }

    /// Buckets that sort a quarter of the k-mers at a time while the filter
    /// is built, with the engine's 25% headroom.
    fn kmer_filter_build_bytes(&self) -> u128 {
        u128::from(self.decoded_graph_bases).min(1 << 29) * 5 / 2
    }

    /// Filter memory of one mapping run. The packed loader attaches the filter
    /// to the shared index for the standard k-mer and minimizer lengths. For
    /// others each run builds its own. Serial mapping uses none.
    pub(super) fn run_kmer_filter_bytes(&self, threads: usize) -> u128 {
        if threads <= 1 || (self.k == 31 && self.g == 23) {
            0
        } else {
            self.kmer_filter_bytes() + self.kmer_filter_build_bytes()
        }
    }

    pub(super) fn orientation_memory_bytes(&self) -> u128 {
        if self.positional {
            // Includes both retained, byte-limited FASTQ replay prefixes.
            16 * 1024 * 1024 + u128::from(self.transcripts) * 8
        } else {
            0
        }
    }

    /// Include loader worker stack allowances. This checks one job's capacity;
    /// it does not reserve resources against concurrent producers.
    pub fn load_memory_bytes(&self, threads: usize) -> Result<u64> {
        (threads.max(1) as u64)
            .checked_mul(super::worker_stack_bytes())
            .and_then(|stacks| self.load_peak_estimate_bytes.checked_add(stacks))
            .context("index loader memory allowance overflows")
    }
    pub fn check_memory_limit(&self, capacity: u64, threads: usize) -> Result<()> {
        let requested = self.load_memory_bytes(threads)?;
        if requested > capacity {
            return Err(rnaa_storage::resources::ResourceAdmissionError::new(rnaa_storage::error::needs(anyhow::anyhow!(
                "loading the reference index needs about {} MB, above the {} MB in resources.memory_mb",
                requested.div_ceil(1024 * 1024),
                capacity / (1024 * 1024)
            ), rnaa_storage::error::Need::Resource("memory"))).into());
        }
        Ok(())
    }
    pub fn inspect(path: &Path, positional: bool, fence: &Fence<'_>) -> Result<Self> {
        let inspection = if positional {
            Inspection::Positional
        } else {
            Inspection::Counting
        };
        Self::inspect_layout(path, inspection, fence, |reader, bytes| {
            reader.contains(bytes, b"_shade_")
        })
    }

    /// Visit the names during the same validation pass. The reference build's
    /// admitted FASTA inventory bounds the encoded names and scratch buffer.
    pub(crate) fn visit_transcript_names(
        path: &Path,
        name_bytes: u64,
        fence: &Fence<'_>,
        mut visit: impl FnMut(&str) -> Result<()>,
    ) -> Result<()> {
        let mut name = Vec::new();
        let mut remaining = name_bytes;
        Self::inspect_layout(path, Inspection::Names, fence, |reader, bytes| {
            remaining = remaining
                .checked_sub(bytes)
                .context("index transcript names exceed the planned FASTA inventory")?;
            reader.read_into(bytes, &mut name)?;
            let name = std::str::from_utf8(&name).context("index transcript name is not UTF-8")?;
            visit(name)?;
            Ok(name.contains("_shade_"))
        })?;
        Ok(())
    }

    fn inspect_layout(
        path: &Path,
        inspection: Inspection,
        fence: &Fence<'_>,
        mut inspect_name: impl FnMut(&mut Reader<'_>, u64) -> Result<bool>,
    ) -> Result<Self> {
        let positional = inspection == Inspection::Positional;
        let mut r = Reader::open(path, fence)?;
        let mut s = Self {
            model: if positional {
                "kallistors-positional-v2-layout"
            } else {
                "kallistors-counting-v1-layout"
            },
            file_bytes: r.end,
            positional,
            ..Self::default()
        };
        s.index_version = r.u64()?;
        if s.index_version != 13 {
            bail!(
                "index preflight supports kallisto v13, found {}",
                s.index_version
            );
        }
        let graph = r.u64()?;
        r.section(graph, |r| s.graph(r))?;
        let mphf = r.u64()?;
        s.mphf_serialized_bytes = mphf;
        r.section(mphf, |r| s.mphf(r))?;
        s.dlist_entries = r.u64()?;
        r.u64()?; // D-list overhang
        r.skip(r.fits(s.dlist_entries, 8)?)?;
        s.nodes = r.u64()?;
        if s.nodes
            != s.unitigs
                .checked_add(s.kmer_nodes)
                .and_then(|n| n.checked_add(s.abundant_nodes))
                .context("index node count overflows")?
        {
            bail!("index graph and node counts differ");
        }
        r.fits(s.nodes, u64::from(s.k) + 4)?;
        let mut intersections = (inspection == Inspection::Counting && s.dlist_entries == 0)
            .then(Intersections::default);
        for _ in 0..s.nodes {
            r.skip(u64::from(s.k))?;
            let size = u64::from(r.u32()?);
            s.max_node_payload_bytes = s.max_node_payload_bytes.max(size);
            r.section(size, |r| s.node(r, &mut intersections, fence))?;
        }
        let transcripts = r.u32()?;
        if transcripts == 0 || transcripts > i32::MAX as u32 {
            bail!("invalid index transcript count");
        }
        s.transcripts = u64::from(transcripts);
        r.fits(s.transcripts, 4)?;
        for _ in 0..s.transcripts {
            if r.u32()? > i32::MAX as u32 {
                bail!("negative index transcript length");
            }
        }
        r.fits(s.transcripts, 8)?;
        for _ in 0..s.transcripts {
            let bytes = r.u64()?;
            s.has_shade_names |= inspect_name(&mut r, bytes)?;
            add(&mut s.transcript_name_bytes, bytes)?;
            s.max_transcript_name_bytes = s.max_transcript_name_bytes.max(bytes);
        }
        let onlist = r.u64()?;
        s.max_bitmap_payload_bytes = s.max_bitmap_payload_bytes.max(onlist);
        if onlist > 0 {
            s.onlist_values = bitmap::compatible(&mut r, onlist)?.values;
        }
        if s.max_ec_target
            .is_some_and(|id| u64::from(id) >= s.transcripts)
        {
            bail!("index equivalence-class target exceeds its transcript table");
        }
        if let Some(intersections) = intersections.filter(|_| !s.has_shade_names) {
            // The common on-list mask can only merge or shrink these classes.
            let (classes, members) = intersections.bounds();
            s.non_single_subset_classes_upper = s.non_single_subset_classes_upper.min(classes);
            s.non_single_subset_members_upper = s.non_single_subset_members_upper.min(members);
        }
        s.estimate()?;
        fence.poll()?;
        Ok(s)
    }
    fn graph(&mut self, r: &mut Reader<'_>) -> Result<()> {
        self.graph_header = r.u64()?;
        self.k = r.u32()?;
        self.g = r.u32()?;
        if self.k == 0 || self.k > 32 || self.g == 0 || self.g > self.k {
            bail!("invalid index k/g");
        }
        self.unitigs = r.u64()?;
        r.fits(self.unitigs, 8)?;
        for _ in 0..self.unitigs {
            let bases = r.u64()?;
            if bases < u64::from(self.k) {
                bail!("index unitig is shorter than k");
            }
            r.skip(bases.div_ceil(4))?;
            add(&mut self.decoded_graph_bases, bases)?;
            self.max_unitig_bases = self.max_unitig_bases.max(bases);
        }
        self.kmer_nodes = r.u64()?;
        r.skip(r.fits(self.kmer_nodes, 8)?)?;
        self.abundant_nodes = r.u64()?;
        r.skip(r.fits(self.abundant_nodes, 8)?)?;
        let singleton = self
            .kmer_nodes
            .checked_add(self.abundant_nodes)
            .and_then(|n| n.checked_mul(u64::from(self.k)))
            .context("index decoded graph size overflows")?;
        add(&mut self.decoded_graph_bases, singleton)?;
        self.metadata_header = r.u64()?;
        r.u64()?; // checksum
        if r.u64()? != self.unitigs
            || r.u64()? != self.kmer_nodes
            || r.u64()? != self.abundant_nodes
        {
            bail!("index graph metadata counts differ");
        }
        self.minimizer_buckets = r.u64()?;
        for _ in 0..2 {
            let bitmaps = r.u64()?;
            r.fits(bitmaps, 8)?;
            for _ in 0..bitmaps {
                let values = self.graph_bitmap(r)?;
                add(&mut self.graph_bitmap_values, values)?;
            }
        }
        self.special_minimizers = r.u64()?;
        let pages = (self.special_minimizers >> 32) + 1;
        r.fits(pages, 16)?;
        for _ in 0..pages {
            let values = self.graph_bitmap(r)?;
            add(&mut self.special_bitmap_values, values)?;
        }
        for _ in 0..pages {
            let values = self.graph_bitmap(r)?;
            add(&mut self.special_bitmap_values, values)?;
        }
        // Every special entry owns one (minimizer, position) pair after loading.
        // Its serialized minimizer alone takes 8 bytes. Optional 0/4/8-byte
        // marker fields do not change allocation size. The declared graph end
        // locates the next section without materializing membership sets.
        r.fits(self.special_minimizers, 8)?;
        r.skip(r.end - r.pos)?;
        Ok(())
    }
    fn graph_bitmap(&mut self, r: &mut Reader<'_>) -> Result<u64> {
        let start = r.pos;
        let values = bitmap::bitcontainer(r)?.values;
        self.max_bitmap_payload_bytes = self.max_bitmap_payload_bytes.max(r.pos - start);
        Ok(values)
    }
    fn mphf(&mut self, r: &mut Reader<'_>) -> Result<()> {
        r.u64()?; // gamma f64 bits
        let levels = r.u32()?;
        if levels > i32::MAX as u32 {
            bail!("negative index MPHF level count");
        }
        self.mphf_levels = u64::from(levels);
        r.u64()?; // last bitset rank
        self.mphf_elements = r.u64()?;
        r.fits(self.mphf_levels, 24)?;
        for _ in 0..levels {
            r.u64()?; // bit domain
            let words = r.u64()?;
            r.skip(r.fits(words, 8)?)?;
            add(&mut self.mphf_words, words)?;
            let ranks = r.u64()?;
            r.skip(r.fits(ranks, 8)?)?;
            add(&mut self.mphf_words, ranks)?;
        }
        self.mphf_final_entries = r.u64()?;
        r.skip(r.fits(self.mphf_final_entries, 16)?)?;
        Ok(())
    }
    fn node(
        &mut self,
        r: &mut Reader<'_>,
        intersections: &mut Option<Intersections>,
        fence: &Fence<'_>,
    ) -> Result<()> {
        r.u32()?; // node identity
        let blocks = match r.u8()? {
            0 => 0,
            1 => 1,
            2 => r.u64()?,
            _ => bail!("invalid index EC block flag"),
        };
        r.fits(blocks, 24)?;
        add(&mut self.ec_blocks, blocks)?;
        for _ in 0..blocks {
            let lower = r.u32()?;
            let upper = r.u32()?;
            if upper < lower {
                bail!("index EC block bounds are reversed");
            }
            let bytes = r.u64()?;
            let ec = bitmap::native_members(
                r,
                bytes,
                intersections.as_mut().map(Intersections::next_block),
            )?;
            if let Some(known) = intersections
                && !known.observe(ec.values, fence)?
            {
                *intersections = None;
            }
            add(&mut self.ec_values_upper, ec.values)?;
            self.max_ec_cardinality = self.max_ec_cardinality.max(ec.values);
            self.pair_cache_candidate_blocks +=
                u64::from(ec.values >= PAIR_CACHE_MINIMUM_CARDINALITY);
            let variants = if ec.values >= 64 {
                u64::MAX
            } else {
                (1_u64 << ec.values).saturating_sub(ec.values + 1)
            };
            let members = if ec.values >= 64 {
                u64::MAX
            } else if ec.values > 1 {
                ec.values.saturating_mul((1_u64 << (ec.values - 1)) - 1)
            } else {
                0
            };
            self.non_single_subset_classes_upper = self
                .non_single_subset_classes_upper
                .saturating_add(variants);
            self.non_single_subset_members_upper =
                self.non_single_subset_members_upper.saturating_add(members);
            if let Some(id) = ec.maximum {
                self.max_ec_target = Some(self.max_ec_target.map_or(id, |old| old.max(id)));
            }
            let positions = r.u64()?;
            r.fits(positions, 8)?;
            add(&mut self.orientation_bitmap_count, positions)?;
            for _ in 0..positions {
                let size = r.u64()?;
                add(&mut self.orientation_bitmap_bytes, size)?;
                if self.positional {
                    let values = bitmap::native(r, size)?.values;
                    if values == 0 {
                        bail!("empty index position bitmap");
                    }
                    add(&mut self.orientation_bitmap_values, values)?;
                } else {
                    r.skip(size)?;
                }
            }
        }
        Ok(())
    }
    fn estimate(&mut self) -> Result<()> {
        // Explicit per-structure allowances for the current packed counting
        // loader, including Vec growth and hash table slack. Not an RSS ceiling.
        let dna = u128::from(self.decoded_graph_bases);
        let nodes = u128::from(self.nodes);
        let positions = u128::from(self.graph_bitmap_values) + u128::from(self.special_minimizers);
        let position_data = u128::from(self.orientation_bitmap_values) * 4;
        // The packed loader keeps position sets in shared pages with small
        // directory entries. For GENCODE v50 (48.7 million sets in 3.1 million
        // blocks) they added 0.36 GB to the counting index. This allows 1.9 GB.
        let positional_metadata = if self.positional {
            u128::from(self.orientation_bitmap_bytes)
                + u128::from(self.orientation_bitmap_count) * 16
                + u128::from(self.ec_blocks) * 128
                + u128::from(self.ec_values_upper) * 8
        } else {
            0
        };
        let resident = 32 * 1024 * 1024_u128
            + dna
            + self.kmer_filter_bytes()
            + nodes * 128
            + positions * 32
            + u128::from(self.minimizer_buckets) * 32
            + u128::from(self.ec_blocks) * 64
            + u128::from(self.ec_values_upper) * 8
            + u128::from(self.mphf_words) * 48
            + (u128::from(self.mphf_final_entries) + u128::from(self.dlist_entries)) * 64
            + u128::from(self.transcript_name_bytes) * 6
            + u128::from(self.transcripts) * 128
            + positional_metadata
            + position_data;
        // Loading has the same fixed process allowance as mapping. The
        // remaining temporary terms belong to the loader's data structures.
        let temporary = super::PROCESS_MEMORY_BYTES
            + self.kmer_filter_build_bytes()
            + u128::from(self.mphf_serialized_bytes) * 2
            + u128::from(self.max_bitmap_payload_bytes) * 2
            + (u128::from(self.graph_bitmap_values)
                + u128::from(self.onlist_values))
                * 16
            // Special markers are inserted into growing hash sets while their
            // decoded vectors still live. Include old/new tables during growth.
            + u128::from(self.special_bitmap_values)*48
            // EC arena growth and the optional shade-name hash table may also
            // overlap their old allocation before it is released.
            + u128::from(self.ec_values_upper)*4
            + u128::from(self.transcripts)*128
            + u128::from(self.max_node_payload_bytes) * 2
            + u128::from(self.max_unitig_bases) * 2
            + u128::from(self.special_minimizers) * 80
            + u128::from(self.max_transcript_name_bytes) * 6
            // Decoded position sets coexist with the packed arena during loading.
            + position_data;
        self.resident_estimate_bytes =
            u64::try_from(resident).context("index resident memory estimate overflows")?;
        self.load_peak_estimate_bytes =
            u64::try_from(resident + temporary).context("index load memory estimate overflows")?;
        Ok(())
    }
}
