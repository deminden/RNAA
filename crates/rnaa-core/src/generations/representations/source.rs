use super::*;
use crate::{ArtifactKind, StageManifest};
use sha2::{Digest, Sha256};
use std::collections::BTreeSet;

fn digest(bytes: impl AsRef<[u8]>) -> String {
    hex::encode(Sha256::digest(bytes.as_ref()))
}
impl RepresentationSession {
    pub fn source(
        &self,
        generation: &str,
        path: &Path,
        check: &impl Fn() -> Result<()>,
    ) -> Result<RepresentationSource<'_>> {
        self.guard.validate(&self.db)?;
        Ok(RepresentationSource {
            session: self,
            proof: authenticate(&self.db, self.plan, generation, path, check)?,
        })
    }
}

// Authentication produces only a DTO. Publication still requires a separate
// live maintenance source; ordinary readers cannot acquire that capability.
pub(super) fn authenticate(
    db: &Database,
    plan: RepresentationMetadataPlan,
    generation: &str,
    path: &Path,
    check: &impl Fn() -> Result<()>,
) -> Result<RepresentationSourceProof> {
    Inspection { db, plan }.source(generation, path, check)
}
struct Inspection<'a> {
    db: &'a Database,
    plan: RepresentationMetadataPlan,
}
impl Inspection<'_> {
    fn source(
        &self,
        generation: &str,
        path: &Path,
        check: &impl Fn() -> Result<()>,
    ) -> Result<RepresentationSourceProof> {
        check()?;
        let observed = self.db.representation_observed_metadata_plan()?;
        if observed.memory_bytes > self.plan.metadata.memory_bytes
            || observed.limits.max_json_bytes > self.plan.metadata.limits.max_json_bytes
        {
            bail!("representation catalog grew beyond its admitted metadata envelope");
        }
        if self.db.generation_retired(generation)? {
            bail!("retired or purged generation is unavailable as a live representation source");
        }
        let seal = self
            .db
            .committed_seal(generation)?
            .context("representation source is not a committed generation")?;
        let coherent=self.db.read(|conn|Ok(conn.query_row(
            "SELECT EXISTS(SELECT 1 FROM artifact_generations WHERE project_id=?1 AND generation_id=?2 AND output_group=?3 AND stage=?4 AND subject=?5 AND attempt_id=?6 AND payload_path=?7 AND request_sha256=?8 AND state='COMMITTED')",
            params![self.db.project_id(),seal.head.generation_id,seal.head.output_group.as_str(),seal.head.stage,seal.head.subject,seal.head.attempt_id,seal.head.payload_path.to_string_lossy(),seal.head.request_sha256],|row|row.get::<_,bool>(0))?))?;
        if !coherent {
            bail!("representation source generation row differs from its original sealed head");
        }
        if !matches!(
            seal.head.output_group,
            OutputGroup::Quant | OutputGroup::De | OutputGroup::Corr
        ) {
            bail!("representation source is not a numerical generation");
        }
        if !self.db.verify_seal_checked(&seal, check)? {
            bail!("representation source failed original seal/lineage verification");
        }
        let (inventory, registry) = self.db.read(|conn| {
            retained_views::catalog::documents(
                conn,
                self.db.project_id(),
                generation,
                usize::try_from(self.plan.metadata.limits.max_json_bytes)?,
            )
        })?;
        let records: Vec<ArtifactRecord> = serde_json::from_str(&registry)?;
        let mut unique = BTreeSet::new();
        for record in &records {
            check()?;
            if record.project_id != self.db.project_id()
                || !unique.insert(&record.path)
                || !seal.files.iter().any(|file| same_bytes(file, record))
            {
                bail!("representation source registry differs from its original seal");
            }
        }
        let record = records
            .iter()
            .find(|record| Path::new(&record.path) == path)
            .context("representation source has no original scientific registration")?;
        let expected_stage = match seal.head.output_group {
            OutputGroup::Quant => "quant",
            OutputGroup::De => "deseq2",
            OutputGroup::Corr => "corr",
            _ => unreachable!(),
        };
        let mut native = None;
        for record in records.iter().filter(|r| r.kind == ArtifactKind::Manifest) {
            check()?;
            let file = ManifestArtifact {
                kind: "ORIGINAL_PRODUCER".into(),
                path: record.path.clone(),
                checksum_type: record.checksum_type.clone(),
                checksum: record.checksum.clone(),
                bytes: record.bytes,
            };
            let manifest: serde_json::Value = self.read_json(&file, check)?;
            if manifest.get("stage").and_then(|v| v.as_str()) != Some(expected_stage)
                || manifest.get("id").and_then(|v| v.as_str()) != Some(seal.head.subject.as_str())
            {
                continue;
            }
            let manifest: StageManifest = serde_json::from_value(manifest)?;
            if manifest.schema_version != 1 || native.is_some() {
                bail!("representation source needs one unambiguous original producer manifest");
            }
            native = Some((file, manifest));
        }
        let (producer, manifest) =
            native.context("representation source has no original native producer manifest")?;
        let catalog_request = self.db.scientific_request(&seal.head.request_sha256)?;
        let producer_request = manifest
            .parameters
            .get("request")
            .map(super::super::requests::canonical_request)
            .transpose()?;
        for request in catalog_request.iter().chain(producer_request.iter()) {
            if request.stage != seal.head.stage || request.digest()? != seal.head.request_sha256 {
                bail!(
                    "representation scientific request differs from its original sealed identity"
                );
            }
        }
        if manifest
            .parameters
            .get("request_sha256")
            .is_some_and(|value| value.as_str() != Some(seal.head.request_sha256.as_str()))
        {
            bail!("original producer request witness differs from its sealed identity");
        }
        let request_evidence = match (catalog_request.is_some(), producer_request.is_some()) {
            (true, true) => RepresentationRequestEvidence::CatalogAndProducer,
            (true, false) => RepresentationRequestEvidence::Catalog,
            (false, true) => RepresentationRequestEvidence::SealedProducer,
            // An older opaque identity stays opaque; conversion cannot invent
            // the missing metadata required for current scientific cache reuse.
            (false, false) => RepresentationRequestEvidence::OpaqueOriginalSeal,
        };
        drop(catalog_request);
        drop(producer_request);
        let layout = layout(&seal, record, &manifest)?;
        let source = ManifestArtifact {
            kind: record.kind.as_str().into(),
            path: record.path.clone(),
            checksum_type: record.checksum_type.clone(),
            checksum: record.checksum.clone(),
            bytes: record.bytes,
        };
        let witness_path = seal.head.payload_path.parent().unwrap().join("seal.json");
        let witness = self
            .db
            .read_inspection_document(&witness_path, "original representation seal")?;
        if serde_json::from_slice::<Seal>(&witness)? != seal {
            bail!("original representation seal changed");
        }
        let seal_file = ManifestArtifact {
            kind: "ORIGINAL_SEAL".into(),
            path: witness_path.display().to_string(),
            checksum_type: "sha256".into(),
            checksum: digest(&witness),
            bytes: witness.len() as u64,
        };
        if !seal_file.matches_file_checked(check)?
            || !source.matches_file_checked(check)?
            || !producer.matches_file_checked(check)?
        {
            bail!("original representation source changed during authentication");
        }
        check()?;
        Ok(RepresentationSourceProof {
            schema_version: 1,
            project_id: self.db.project_id().into(),
            head: seal.head,
            inventory_sha256: digest(inventory),
            registry_sha256: digest(registry),
            seal_file,
            source,
            layout,
            request_evidence,
            producer,
            producer_tool_versions: manifest.tool_versions,
        })
    }
    fn read_json<T: serde::de::DeserializeOwned>(
        &self,
        file: &ManifestArtifact,
        check: &impl Fn() -> Result<()>,
    ) -> Result<T> {
        if file.bytes > self.plan.metadata.limits.max_json_bytes {
            bail!("original producer exceeds admitted representation metadata");
        }
        let mut reader = std::io::BufReader::with_capacity(64 * 1024, file.reader_checked(check)?);
        let value = serde_json::from_reader(&mut reader)?;
        reader.into_inner().finish()?;
        Ok(value)
    }
}
fn same_bytes(file: &ManifestArtifact, record: &ArtifactRecord) -> bool {
    file.path == record.path
        && file.checksum_type == record.checksum_type
        && file.checksum == record.checksum
        && file.bytes == record.bytes
}
fn layout(
    seal: &Seal,
    record: &ArtifactRecord,
    manifest: &StageManifest,
) -> Result<RepresentationTextLayout> {
    use ArtifactKind::*;
    use RepresentationTextLayout::*;
    let name = Path::new(&record.path)
        .file_name()
        .and_then(|s| s.to_str())
        .context("representation source name is not UTF-8")?;
    let native_engine = match seal.head.output_group {
        OutputGroup::Quant => {
            manifest.parameters.get("engine").and_then(|v| v.as_str()) == Some("kallistors")
                && manifest
                    .tool_versions
                    .get("kallistors")
                    .is_some_and(|version| {
                        manifest
                            .parameters
                            .get("engine_version")
                            .and_then(|v| v.as_str())
                            == Some(version)
                    })
        }
        OutputGroup::De => {
            manifest
                .parameters
                .get("de_engine")
                .and_then(|v| v.as_str())
                == Some("rsdeseq2")
                && manifest
                    .tool_versions
                    .get("rsdeseq2")
                    .is_some_and(|version| {
                        manifest
                            .parameters
                            .get("de_engine_version")
                            .and_then(|v| v.as_str())
                            == Some(version)
                    })
        }
        OutputGroup::Corr => {
            manifest
                .parameters
                .get("algorithm_version")
                .and_then(|v| v.as_u64())
                .is_some()
                && manifest
                    .parameters
                    .get("method")
                    .and_then(|v| v.as_str())
                    .is_some()
        }
        _ => false,
    };
    if !native_engine {
        bail!("representation conversion needs explicit original native producer evidence");
    }
    let result = match (seal.head.output_group, record.kind, name) {
        (OutputGroup::Quant, QuantAbundanceTsv, "abundance.tsv") => Some(Plain),
        (OutputGroup::De, Counts, "gene_counts.tsv")
        | (OutputGroup::De, NormalizedCounts, "gene_norm_counts.tsv")
        | (OutputGroup::De, Vst, "vst.tsv")
        | (OutputGroup::De, SizeFactors, "size_factors.tsv") => Some(Plain),
        (OutputGroup::De, Counts, "gene_counts_annotated.tsv")
        | (OutputGroup::De, NormalizedCounts, "gene_norm_counts_annotated.tsv")
        | (OutputGroup::De, Vst, "vst_annotated.tsv") => Some(GeneAnnotations),
        (OutputGroup::Corr, CorrDense, "corr_dense.tsv")
        | (OutputGroup::Corr, AdjustedMatrix, "adjusted_matrix.tsv")
        | (OutputGroup::Corr, SelectedMatrix, "selected_matrix.tsv") => Some(Plain),
        (OutputGroup::De, DeTable, _) => {
            // The original contrast keys, not reserved header words or an
            // arbitrary filename suffix, determine plain/annotated meaning.
            let policies = manifest
                .parameters
                .get("result_policies")
                .and_then(|v| v.as_object())
                .context("original DE producer has no contrast output policy")?;
            let mut found = None;
            for contrast in policies.keys() {
                for (expected, layout) in [
                    (format!("de_{contrast}.tsv"), Plain),
                    (format!("de_{contrast}_annotated.tsv"), GeneAnnotations),
                ] {
                    if name == expected && found.replace(layout).is_some() {
                        bail!("original DE output name has ambiguous annotation meaning");
                    }
                }
            }
            found
        }
        _ => None,
    };
    result.context("original artifact has no supported native retained text layout")
}
