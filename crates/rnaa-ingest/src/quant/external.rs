//! Explicit external abundance inputs. A declaration records supplied data and
//! reference binding; it never claims that RNAA quantified the underlying reads.
use anyhow::{Result, bail};
use rnaa_formats::quant_h5::{QuantRow, visit_tsv};
use rnaa_storage::{
    Fence, ManifestArtifact, QuantArtifacts, StageManifest,
    fingerprint::{InputIdentity, StageRequest},
    util::{now_rfc3339, write_json_pretty},
};
use serde::{Deserialize, Serialize};
use std::{collections::HashMap, fs, io::Read, path::Path};
const FILE: &str = QuantArtifacts::EXTERNAL_DECLARATION;
#[derive(Serialize, Deserialize)]
struct ExternalOptions<'a> {
    run: &'a str,
    provenance: &'a str,
    format: &'a str,
}

#[derive(Serialize, Deserialize)]
struct DeclarationParameters<'a> {
    reference_index_sha256: &'a str,
    request_sha256: &'a str,
    #[serde(borrow)]
    request: StageRequest<ExternalOptions<'a>>,
}
fn request<'a>(
    run: &'a str,
    provenance: &'a str,
    inputs: &[ManifestArtifact],
) -> StageRequest<ExternalOptions<'a>> {
    StageRequest::new(
        "quant_import",
        1,
        ExternalOptions {
            run,
            provenance,
            format: "kallisto_abundance_tsv_v1",
        },
    )
    .with_inputs(inputs.iter().map(InputIdentity::from).collect())
}

struct ExternalReference {
    index: ManifestArtifact,
    targets: HashMap<String, Target>,
}

struct Target {
    length: u32,
    last_run: Option<usize>,
}

impl ExternalReference {
    fn load(path: &Path, fence: &Fence<'_>) -> Result<Self> {
        let index = ManifestArtifact::snapshot_checked("REFERENCE_INDEX", path, fence)?;
        let metadata = kallistors::index::Index::load(path)
            .map_err(|error| anyhow::anyhow!("invalid reference index: {error}"))?;
        let targets = metadata
            .transcripts
            .into_iter()
            .map(|target| {
                (
                    target.name,
                    Target {
                        length: target.length,
                        last_run: None,
                    },
                )
            })
            .collect();
        Ok(Self { index, targets })
    }
}

/// Declare external abundance with explicit provenance and one reference map.
/// Each declaration is atomic and carries the abundance and reference witnesses.
pub fn declare_external_quant_batch<'a, P: AsRef<Path>>(
    runs: impl IntoIterator<Item = (&'a str, P)>,
    index_path: &Path,
    provenance: &str,
) -> Result<()> {
    let mut reference = None;
    let fence = &Fence::never();
    for (run_index, (run, dir)) in runs.into_iter().enumerate() {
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
            Some(ref mut reference) => reference,
            None => reference.insert(ExternalReference::load(index_path, fence)?),
        };
        let (abundance, ()) = ManifestArtifact::snapshot_parsed_checked(
            "EXTERNAL_ABUNDANCE",
            &dir.join(QuantArtifacts::EXTERNAL_ABUNDANCE),
            None,
            fence,
            |input| validate_abundance(input, &mut reference.targets, run_index, fence),
        )?;
        reference.index.require_current(
            fence,
            "reference index changed while validating external abundance",
        )?;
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
        parameters: serde_json::to_value(DeclarationParameters {
            reference_index_sha256: &inputs[0].checksum,
            request_sha256: &request.digest()?,
            request,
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
    expected: &mut HashMap<String, Target>,
    run_index: usize,
    fence: &Fence<'_>,
) -> Result<()> {
    let mut matched = 0;
    visit_tsv(input, fence, |row: QuantRow<'_, u32>| {
        let Some(target) = expected
            .get_mut(row.target_id)
            .filter(|target| target.length == row.length && target.last_run != Some(run_index))
        else {
            bail!(
                "external abundance target or length does not match reference: {}",
                row.target_id
            );
        };
        if [row.eff_length, row.est_counts, row.tpm]
            .into_iter()
            .any(|value| !value.is_finite() || value < 0.0)
        {
            bail!("external abundance contains invalid quantitative values");
        }
        target.last_run = Some(run_index);
        matched += 1;
        Ok(())
    })?;
    if matched != expected.len() {
        bail!("external abundance transcript set does not match reference");
    }
    Ok(())
}

pub fn external_quant_matches(
    run: &str,
    dir: &Path,
    current_index: &ManifestArtifact,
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
    let Ok(declaration) = manifest.decode_parameters::<DeclarationParameters<'_>>() else {
        return Ok(false);
    };
    let provenance = declaration.request.parameters.provenance;
    let declared_index = index.path();
    let current_index_path = current_index.path();
    let target = dir.join(QuantArtifacts::EXTERNAL_ABUNDANCE);
    if !manifest.matches_identity("quant_import", run)
        || provenance.trim().is_empty()
        || index.kind != "REFERENCE_INDEX"
        || declared_index.file_name() != current_index_path.file_name()
        || !index.same_content(current_index)
        || declaration.reference_index_sha256 != index.checksum
        || abundance.kind != "EXTERNAL_ABUNDANCE"
        || output != abundance
    {
        return Ok(false);
    }
    // Alternative spellings of the same run directory can reach its declaration.
    // The destination still has to supply the declared bytes under the exact name.
    let through_alias;
    let input = if abundance.path() == target {
        abundance
    } else {
        let canonical = |path: &Path| {
            let path = if path.as_os_str().is_empty() {
                Path::new(".")
            } else {
                path
            };
            path.canonicalize().ok()
        };
        if abundance.path().file_name() != target.file_name()
            || !abundance
                .path()
                .parent()
                .and_then(canonical)
                .zip(canonical(dir))
                .is_some_and(|(declared, current)| declared == current)
        {
            return Ok(false);
        }
        through_alias = abundance.at_path(&target);
        &through_alias
    };
    let expected = request(run, provenance, &manifest.input_artifacts);
    if !manifest.records_request(&expected, &expected.digest()?)?
        || !index.matches_file_checked(fence)?
        || !input.matches_file_checked(fence)?
    {
        return Ok(false);
    }
    Ok(declared_index == current_index_path || current_index.matches_file_checked(fence)?)
}

#[cfg(test)]
mod tests {
    use super::*;
    use rnaa_storage::error::Condition;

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
        let index = build_index(31)?;
        let witness = |path: &Path| ManifestArtifact::snapshot("REFERENCE_INDEX", path);
        let selected = witness(&index)?;
        let dir = root.path().join("provided");
        fs::create_dir_all(&dir)?;
        let abundance = dir.join("abundance.tsv");
        let data = "target_id\tlength\ttpm\test_counts\teff_length\ntx1\t100\t1000000\t10\t50\n";
        fs::write(&abundance, data)?;
        let declare =
            |index, provenance| declare_external_quant_batch([("RUN1", &dir)], index, provenance);
        let matches = |run, index: &ManifestArtifact| {
            external_quant_matches(run, &dir, index, &Fence::never())
        };
        assert!(declare(&index, "").is_err());
        declare(&index, "explicit external fixture")?;
        assert!(matches("RUN1", &selected)?);
        assert!(!matches("OTHER", &selected)?);
        #[cfg(unix)]
        {
            let alias = root.path().join("alias");
            std::os::unix::fs::symlink(&dir, &alias)?;
            assert!(external_quant_matches(
                "RUN1",
                &alias,
                &selected,
                &Fence::never()
            )?);
            let other = root.path().join("other-run");
            fs::create_dir(&other)?;
            fs::copy(dir.join(FILE), other.join(FILE))?;
            fs::hard_link(&abundance, other.join(QuantArtifacts::EXTERNAL_ABUNDANCE))?;
            assert!(!external_quant_matches(
                "RUN1",
                &other,
                &selected,
                &Fence::never()
            )?);
        }
        let probes = std::sync::atomic::AtomicUsize::new(0);
        let cancel = || {
            if probes.fetch_add(1, std::sync::atomic::Ordering::Relaxed) > 0 {
                return Err(Condition::Cancelled.into());
            }
            Ok(())
        };
        let error = external_quant_matches("RUN1", &dir, &selected, &Fence::unthrottled(&cancel))
            .unwrap_err();
        assert_eq!(
            rnaa_storage::error::condition(&error),
            Some(Condition::Cancelled)
        );
        let mut forged: serde_json::Value = serde_json::from_slice(&fs::read(dir.join(FILE))?)?;
        forged["parameters"]["request"]["parameters"]["provenance"] =
            serde_json::json!("changed declaration without digest");
        write_json_pretty(&dir.join(FILE), &forged)?;
        assert!(!matches("RUN1", &selected)?);
        declare(&index, "explicit external fixture")?;
        let original = fs::read(dir.join(FILE))?;
        fs::write(&abundance, data.replace("\t10\t", "\t11\t"))?;
        assert!(!matches("RUN1", &selected)?);
        declare(&index, "explicit revised external fixture")?;
        assert_ne!(fs::read(dir.join(FILE))?, original);
        let changed = build_index(29)?;
        assert!(!matches("RUN1", &witness(&changed)?)?);
        fs::copy(&changed, &index)?;
        declare(&index, "different index at the selected path")?;
        assert!(!matches("RUN1", &selected)?);
        assert!(matches("RUN1", &witness(&index)?)?);
        fs::write(&abundance, data.replace("tx1\t", "unknown\t"))?;
        let index = changed;
        assert!(declare(&index, "wrong targets").is_err());
        for malformed in [
            data.replace("\t10\t", "\tNaN\t"),
            data.replace("\t100\t", "\t100.0\t"),
            data.replace("\t100\t", "\t0x64\t"),
            data.replace("\tlength", "").replace("\t100\t", "\t"),
            data.replace("\tlength\t", "\teff_length\t"),
            format!("{data}{}", data.lines().nth(1).unwrap()),
            data.lines().next().unwrap().to_owned(),
        ] {
            fs::write(&abundance, malformed)?;
            assert!(declare(&index, "invalid table").is_err());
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
