//! Read-only, machine-readable provenance inspection with optional payload checks.
use crate::cli::LineageArgs;
use anyhow::{Context, Result, bail};
use rnaa_storage::{ArtifactKind, Database, generations::OutputGroup};
use std::collections::{BTreeMap, BTreeSet, VecDeque};

pub(crate) fn inspect(db: &Database, args: LineageArgs) -> Result<()> {
    if args.verify {
        return rnaa_storage::manifest::with_uncached_digests(|| inspect_lineage(db, args));
    }
    inspect_lineage(db, args)
}

fn inspect_lineage(db: &Database, args: LineageArgs) -> Result<()> {
    let fence = &rnaa_storage::Fence::never();
    let _pin = rnaa_storage::generations::GenerationStorePin::acquire(db.path(), fence)?;
    let heads = db.generation_heads()?;
    let selected_ids = heads
        .iter()
        .map(|head| head.generation_id.clone())
        .collect::<BTreeSet<_>>();
    let mut queue = heads
        .into_iter()
        .filter(|head| {
            args.group.is_none_or(|group| group == head.output_group)
                && args
                    .subject
                    .as_ref()
                    .is_none_or(|subject| *subject == head.subject)
        })
        .collect::<VecDeque<_>>();
    if args.all_requests {
        let selected = queue.iter().cloned().collect::<Vec<_>>();
        for head in selected {
            queue.extend(db.committed_generation_history(head.output_group, &head.subject)?);
        }
    }
    let mut queued = BTreeSet::new();
    queue.retain(|head| queued.insert(head.generation_id.clone()));
    let mut entries = BTreeMap::new();
    let mut failed = false;
    while let Some(head) = queue.pop_front() {
        let (lineage, verified) =
            db.generation_lineage_with_payload(&head, args.verify.then_some(fence))?;
        let selected = selected_ids.contains(&head.generation_id);
        let input_binding = if selected {
            db.generation_input_binding(head.output_group, &head.subject)?
        } else {
            None
        };
        if args.history {
            for parent in lineage.dependencies.iter().chain(
                input_binding
                    .iter()
                    .flat_map(|binding| &binding.dependencies),
            ) {
                if queued.insert(parent.producer_generation_id.clone()) {
                    queue.push_back(
                        db.committed_generation_head(&parent.producer_generation_id)?
                            .context(
                                "recorded producer is missing from this project's committed history",
                            )?,
                    );
                }
            }
        }
        let unique_counts = if head.output_group == OutputGroup::Quant {
            db.generation_output_artifacts(&head)?
                .into_iter()
                .find(|file| file.kind == ArtifactKind::QuantUniqueCounts.as_str())
        } else {
            None
        };
        let (library, references) = recorded_inputs(db, &head)?;
        failed |= verified == Some(false);
        let binding_verified = input_binding.as_ref().and_then(|binding| {
            args.verify
                .then(|| db.verify_input_binding(binding, fence).is_ok())
        });
        failed |= binding_verified == Some(false);
        let mut entry = serde_json::json!({"lineage":lineage,"payload_verified":verified,"selected":selected,"input_binding":input_binding,"input_binding_verified":binding_verified});
        if let Some(table) = unique_counts {
            entry["unique_counts"] = serde_json::to_value(table)?;
        }
        if let Some(library) = library {
            entry["library"] = library;
        }
        if let Some(references) = references {
            entry["reference_sequences"] = references;
        }
        entries.insert(head.generation_id.clone(), entry);
    }
    crate::print_json(&serde_json::json!({
        "schema_version":1,"generations":entries.into_values().collect::<Vec<_>>()
    }))?;
    if failed {
        bail!("one or more generation payloads failed verification; inspect the JSON report");
    }
    Ok(())
}

/// How a run with joined mates was recognised and used, from the manifests of
/// its download, extraction and counts, and the reference sequences that aligned
/// reads were rebuilt from. Other runs record nothing.
fn recorded_inputs(
    db: &Database,
    head: &rnaa_storage::generations::GenerationHead,
) -> Result<(Option<serde_json::Value>, Option<serde_json::Value>)> {
    #[derive(serde::Deserialize, Default)]
    struct Parameters {
        library: Option<serde_json::Value>,
    }
    #[derive(serde::Deserialize)]
    struct Manifest {
        library: Option<serde_json::Value>,
        references: Option<serde_json::Value>,
        #[serde(default)]
        parameters: Parameters,
    }
    if !matches!(
        head.output_group,
        OutputGroup::Download | OutputGroup::Extract | OutputGroup::Quant
    ) {
        return Ok((None, None));
    }
    let manifest = db
        .generation_output_artifacts(head)?
        .into_iter()
        .find(|file| file.kind == ArtifactKind::Manifest.as_str());
    // A damaged manifest is reported by the payload check.
    Ok(manifest
        .and_then(|file| std::fs::File::open(&file.path).ok())
        .and_then(|file| serde_json::from_reader::<_, Manifest>(std::io::BufReader::new(file)).ok())
        .map_or((None, None), |manifest| {
            let library = manifest.library.or(manifest.parameters.library);
            (library, manifest.references)
        }))
}
