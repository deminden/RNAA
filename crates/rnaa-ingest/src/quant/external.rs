//! Explicit external abundance inputs. A declaration records supplied data and
//! reference binding; it never claims that RNAA quantified the underlying reads.
use anyhow::{Result, bail};
use rnaa_formats::quant_h5::{QuantRow, visit_tsv};
use rnaa_storage::{
    Fence, ManifestArtifact, QuantArtifacts, ReferenceBundle, StageManifest,
    error::Condition,
    fingerprint::{InputIdentity, StageRequest},
    util::{now_rfc3339, write_json_pretty},
};
use serde::{Deserialize, Serialize};
use std::{collections::BTreeMap, fs, io::Read, path::Path};
const FILE: &str = QuantArtifacts::EXTERNAL_DECLARATION;
#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct ExternalOptions {
    run: String,
    provenance: String,
    format: String,
}

#[derive(Serialize)]
struct ImportParameters<'a> {
    request_sha256: String,
    request: &'a StageRequest<ExternalOptions>,
    reference_index_sha256: &'a str,
}

#[derive(Deserialize)]
struct ReferenceIndexIdentity<'a> {
    reference_index_sha256: &'a str,
}
fn request(
    run: &str,
    provenance: &str,
    inputs: &[ManifestArtifact],
) -> StageRequest<ExternalOptions> {
    StageRequest::new(
        "quant_import",
        1,
        ExternalOptions {
            run: run.into(),
            provenance: provenance.into(),
            format: "kallisto_abundance_tsv_v1".into(),
        },
    )
    .with_inputs(inputs.iter().map(InputIdentity::from).collect())
}
/// Atomically declare external kallisto-compatible TSV data and its reference.
/// The caller supplies provenance explicitly. This does not create a native quant
/// generation, assert FASTQ lineage, or turn external data into a quant cache hit.
pub fn declare_external_quant(
    run: &str,
    dir: &Path,
    index_path: &Path,
    provenance: &str,
) -> Result<()> {
    declare_external_quant_batch([(run, dir)], index_path, provenance)
}

struct ExternalReference {
    index: ManifestArtifact,
    targets: BTreeMap<String, u32>,
}

impl ExternalReference {
    fn load(path: &Path, fence: &Fence<'_>) -> Result<Self> {
        let index = ManifestArtifact::snapshot_checked("REFERENCE_INDEX", path, fence)?;
        let metadata = kallistors::index::Index::load(path)
            .map_err(|error| anyhow::anyhow!("invalid reference index: {error}"))?;
        let targets = metadata
            .transcripts
            .into_iter()
            .map(|target| (target.name, target.length))
            .collect();
        Ok(Self { index, targets })
    }
}

/// Validate a cohort against one reference transcript map. Each declaration
/// is written atomically after verifying its abundance and reference witness.
pub fn declare_external_quant_batch<'a, P: AsRef<Path>>(
    runs: impl IntoIterator<Item = (&'a str, P)>,
    index_path: &Path,
    provenance: &str,
) -> Result<()> {
    let mut reference = None;
    let fence = &Fence::never();
    for (run, dir) in runs {
        let dir = dir.as_ref();
        let measurement = rnaa_runtime::metrics::Measurement::start();
        if run.trim().is_empty() || provenance.trim().is_empty() {
            bail!("external quantification requires a run ID and explicit provenance");
        }
        if dir.join(QuantArtifacts::MANIFEST).exists() {
            bail!(
                "native quantification provenance already exists; declare external data in a separate directory"
            );
        }
        let reference = match reference {
            Some(ref reference) => reference,
            None => reference.insert(ExternalReference::load(index_path, fence)?),
        };
        let (abundance, ()) = ManifestArtifact::snapshot_parsed_checked(
            "EXTERNAL_ABUNDANCE",
            &dir.join(QuantArtifacts::EXTERNAL_ABUNDANCE),
            None,
            fence,
            |input| validate_abundance(input, reference.targets.clone(), fence),
        )?;
        if !reference.index.matches_file_checked(fence)? {
            return Err(Condition::InputChanged
                .with_message("reference index changed while validating external abundance"));
        }
        write_declaration(
            run,
            dir,
            provenance,
            [reference.index.clone(), abundance],
            &measurement,
        )?;
    }
    Ok(())
}

fn write_declaration(
    run: &str,
    dir: &Path,
    provenance: &str,
    inputs: [ManifestArtifact; 2],
    measurement: &rnaa_runtime::metrics::Measurement,
) -> Result<()> {
    let request = request(run, provenance, &inputs);
    let envelope = StageManifest::completed("quant_import", run, now_rfc3339());
    let mut manifest = StageManifest {
        parameters: serde_json::to_value(ImportParameters {
            request_sha256: request.digest()?,
            request: &request,
            reference_index_sha256: &inputs[0].checksum,
        })?,
        output_artifacts: vec![inputs[1].clone()],
        input_artifacts: inputs.into(),
        notes: vec!["Externally supplied transcript abundances; FASTQ/quantifier provenance is supplied by the caller, not reconstructed by RNAA.".into()],
        ..envelope
    };
    manifest.set_execution_metrics(measurement)?;
    write_json_pretty(&dir.join(FILE), &manifest)
}
fn validate_abundance(
    input: &mut dyn Read,
    mut expected: BTreeMap<String, u32>,
    fence: &Fence<'_>,
) -> Result<()> {
    visit_tsv(input, None, fence, |row: QuantRow<u32, &str>| {
        if expected.remove(row.target_id) != Some(row.length) {
            bail!(
                "external abundance target or length does not match reference: {}",
                row.target_id
            );
        }
        if [row.eff_length, row.est_counts, row.tpm]
            .into_iter()
            .any(|value| !value.is_finite() || value < 0.0)
        {
            bail!("external abundance contains invalid quantitative values");
        }
        Ok(())
    })?;
    if !expected.is_empty() {
        bail!("external abundance transcript set does not match reference");
    }
    Ok(())
}

pub fn external_quant_matches(
    run: &str,
    dir: &Path,
    reference: &ReferenceBundle,
    fence: &Fence<'_>,
) -> Result<bool> {
    fence.poll()?;
    if dir.join(QuantArtifacts::MANIFEST).exists() {
        return Ok(false);
    }
    let Some(manifest) = fs::read(dir.join(FILE))
        .ok()
        .and_then(|bytes| serde_json::from_slice::<StageManifest>(&bytes).ok())
    else {
        return Ok(false);
    };
    let ([index, abundance], [output]) = (
        manifest.input_artifacts.as_slice(),
        manifest.output_artifacts.as_slice(),
    ) else {
        return Ok(false);
    };
    let Some(saved) = manifest.verified_request::<ExternalOptions>()? else {
        return Ok(false);
    };
    let Ok(identity) = manifest.decode_parameters::<ReferenceIndexIdentity<'_>>() else {
        return Ok(false);
    };
    let declared_index = Path::new(&index.path);
    let current_index = &reference.kallisto_index_path;
    if manifest.schema_version != 1
        || manifest.stage != "quant_import"
        || manifest.id != run
        || saved.parameters.provenance.trim().is_empty()
        || index.kind != "REFERENCE_INDEX"
        || declared_index.file_name() != current_index.file_name()
        || identity.reference_index_sha256 != index.checksum
        || abundance.kind != "EXTERNAL_ABUNDANCE"
        || Path::new(&abundance.path) != dir.join(QuantArtifacts::EXTERNAL_ABUNDANCE)
        || output != abundance
    {
        return Ok(false);
    }
    let expected_digest =
        request(run, &saved.parameters.provenance, &manifest.input_artifacts).digest()?;
    if manifest.request_sha256() != Some(expected_digest.as_str())
        || !index.matches_file_checked(fence)?
        || !abundance.matches_file_checked(fence)?
    {
        return Ok(false);
    }
    if declared_index == current_index {
        return Ok(true);
    }
    index.at_path(current_index).matches_file_checked(fence)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn declarations_bind_payload_and_reference_without_claiming_native_quantification() -> Result<()>
    {
        let root = tempfile::tempdir()?;
        let cdna = root.path().join("source.fa");
        fs::write(&cdna, format!(">tx1\n{}\n", "ACGT".repeat(25)))?;
        let build_index = |k| -> Result<_> {
            let index = root.path().join(format!("reference-{k}.idx"));
            crate::quant::build_fixture_index(&index, std::slice::from_ref(&cdna), k)?;
            Ok(index)
        };
        let reference = ReferenceBundle {
            id: "fixture".into(),
            organism: "synthetic".into(),
            ensembl_release: "none".into(),
            kallisto_index_path: build_index(31)?,
            cdna_path: cdna.clone(),
            gtf_path: root.path().join("unused.gtf"),
            tx2gene_path: root.path().join("unused-mapping.tsv"),
            gene_annotation_path: None,
            manifest_path: root.path().join("unused-manifest.json"),
        };
        let dir = root.path().join("provided");
        fs::create_dir_all(&dir)?;
        let abundance = dir.join("abundance.tsv");
        let data = "target_id\tlength\ttpm\test_counts\teff_length\ntx1\t100\t1000000\t10\t50\n";
        fs::write(&abundance, data)?;
        let index = &reference.kallisto_index_path;
        assert!(declare_external_quant("RUN1", &dir, index, "").is_err());
        declare_external_quant("RUN1", &dir, index, "explicit external fixture")?;
        assert!(external_quant_matches(
            "RUN1",
            &dir,
            &reference,
            &Fence::never()
        )?);
        assert!(!external_quant_matches(
            "OTHER",
            &dir,
            &reference,
            &Fence::never()
        )?);
        let probes = std::sync::atomic::AtomicUsize::new(0);
        let cancel = || {
            if probes.fetch_add(1, std::sync::atomic::Ordering::Relaxed) > 0 {
                return Err(Condition::Cancelled.into());
            }
            Ok(())
        };
        let error = external_quant_matches("RUN1", &dir, &reference, &Fence::unthrottled(&cancel))
            .unwrap_err();
        assert_eq!(
            rnaa_storage::error::condition(&error),
            Some(Condition::Cancelled)
        );
        let mut forged: serde_json::Value = serde_json::from_slice(&fs::read(dir.join(FILE))?)?;
        forged["parameters"]["request"]["parameters"]["provenance"] =
            serde_json::json!("changed declaration without digest");
        write_json_pretty(&dir.join(FILE), &forged)?;
        assert!(!external_quant_matches(
            "RUN1",
            &dir,
            &reference,
            &Fence::never()
        )?);
        declare_external_quant("RUN1", &dir, index, "explicit external fixture")?;
        let original = fs::read(dir.join(FILE))?;
        fs::write(&abundance, data.replace("\t10\t", "\t11\t"))?;
        assert!(!external_quant_matches(
            "RUN1",
            &dir,
            &reference,
            &Fence::never()
        )?);
        declare_external_quant("RUN1", &dir, index, "explicit revised external fixture")?;
        assert_ne!(fs::read(dir.join(FILE))?, original);
        let changed = ReferenceBundle {
            kallisto_index_path: build_index(29)?,
            ..reference
        };
        assert!(!external_quant_matches(
            "RUN1",
            &dir,
            &changed,
            &Fence::never()
        )?);
        fs::write(&abundance, data.replace("tx1\t", "unknown\t"))?;
        let index = &changed.kallisto_index_path;
        assert!(declare_external_quant("RUN1", &dir, index, "wrong targets").is_err());
        for malformed in [
            data.replace("\t10\t", "\tNaN\t"),
            data.replace("\t100\t", "\t100.0\t"),
            data.replace("\t100\t", "\t0x64\t"),
            data.replace("\tlength\t", "\teff_length\t"),
        ] {
            fs::write(&abundance, malformed)?;
            assert!(declare_external_quant("RUN1", &dir, index, "invalid table").is_err());
        }
        fs::write(&abundance, data)?;
        let second = root.path().join("second");
        fs::create_dir(&second)?;
        fs::write(second.join(QuantArtifacts::EXTERNAL_ABUNDANCE), data)?;
        let copied_index = root.path().join("input.idx");
        let mut index_bytes = fs::read(index)?;
        fs::write(&copied_index, &index_bytes)?;
        *index_bytes.last_mut().unwrap() ^= 1;
        let runs = [("RUN1", dir.as_path()), ("RUN2", second.as_path())]
            .into_iter()
            .inspect(|(run, _)| {
                if *run == "RUN2" {
                    fs::write(&copied_index, &index_bytes).unwrap();
                }
            });
        let error = declare_external_quant_batch(runs, &copied_index, "batch fixture").unwrap_err();
        assert_eq!(
            rnaa_storage::error::condition(&error),
            Some(Condition::InputChanged)
        );
        let first: StageManifest = serde_json::from_slice(&fs::read(dir.join(FILE))?)?;
        assert_eq!(
            first.parameters["request"]["parameters"]["provenance"],
            "batch fixture"
        );
        assert!(!second.join(FILE).exists());
        Ok(())
    }
}
