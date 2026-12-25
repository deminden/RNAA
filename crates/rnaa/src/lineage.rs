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
