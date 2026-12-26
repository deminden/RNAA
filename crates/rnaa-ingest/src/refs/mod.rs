//! Verified reference preparation and immutable bundle publication.
mod annotation;
mod build;
mod bundle;
mod lock;
mod planning;
mod reuse;
mod source;
mod transcripts;
use crate::config_observation::ConfigObservation;
pub use bundle::{ExportedReference, export_reference, import_reference};
use reuse::{current_reference, reuse_reference};
#[cfg(test)]
mod tests;
use annotation::{build_annotation_tables, validate_index_mapping};
use anyhow::{Context, Result, anyhow};
use rnaa_storage::config::ProjectConfig;
use rnaa_storage::fingerprint::{InputIdentity, StageRequest};
use rnaa_storage::generations::{Generation, OutputGroup};
use rnaa_storage::jobs::{JobLease, JobOutcome};
use rnaa_storage::manifest::{ManifestArtifact, StageManifest};
use rnaa_storage::model::ReferenceBundle;
use rnaa_storage::paths::ProjectPaths;
use rnaa_storage::references::{ReferenceChoiceToken, ReferencePolicy, ReferenceSelection};
use rnaa_storage::util::now_rfc3339;
use rnaa_storage::{ArtifactKind, Database, Fence};
use serde_json::json;
use source::{ReferenceSpec, acquire_source, resolve_reference_spec};
use std::fs;
use std::path::PathBuf;

struct Preparation<'a> {
    config: &'a ProjectConfig,
    spec: &'a ReferenceSpec,
    expected: Option<&'a ReferenceChoiceToken>,
    observation: ConfigObservation<ReferencePolicy>,
    parent_fence: &'a Fence<'a>,
}

fn observe_reference(
    db: &Database,
    config: &ProjectConfig,
    fence: &Fence<'_>,
) -> Result<ConfigObservation<ReferencePolicy>> {
    let observation = ConfigObservation::capture(
        db,
        config,
        ReferencePolicy::from_config,
        "reference settings",
        fence,
    )?;
    observation.verify_current(db, fence)?;
    Ok(observation)
}

/// The project's prepared reference, or a new one. A preset reference that is
/// already prepared is used as it is, without asking its provider again.
pub fn ensure_reference(
    paths: &ProjectPaths,
    parent: &Database,
    config: &ProjectConfig,
) -> Result<ReferenceBundle> {
    config.refs.validate()?;
    if let Some(bundle) = prepared_preset(paths, parent, config)? {
        return Ok(bundle);
    }
    prepare_reference(paths, parent, config)
}

/// Verify the selected preset reference against its own recorded sources.
fn prepared_preset(
    paths: &ProjectPaths,
    db: &Database,
    config: &ProjectConfig,
) -> Result<Option<ReferenceBundle>> {
    if !config.refs.custom_cdna.is_empty() {
        return Ok(None);
    }
    let fence = db.job_fence();
    fence.poll()?;
    let Some(selected) = db.selected_reference()? else {
        return Ok(None);
    };
    let observation = observe_reference(db, config, &fence)?;
    let Some(spec) = reuse::recorded_preset(db, config, &selected, &fence)? else {
        return Ok(None);
    };
    let expected = selected.selection_token()?;
    let preparation = Preparation {
        config,
        spec: &spec,
        expected: Some(&expected),
        observation,
        parent_fence: &fence,
    };
    current_reference(paths, db, &preparation, &selected, &fence)
}

/// Resolve the configured reference with its provider, and build it if needed.
pub fn prepare_reference(
    paths: &ProjectPaths,
    parent: &Database,
    config: &ProjectConfig,
) -> Result<ReferenceBundle> {
    config.download.validate()?;
    prepare_with(paths, parent, config, None)
}

/// Select the reference in the project, building or importing it if it is new.
fn prepare_with(
    paths: &ProjectPaths,
    parent: &Database,
    config: &ProjectConfig,
    import: Option<&ExportedReference>,
) -> Result<ReferenceBundle> {
    config.refs.validate()?;
    let parent_fence = parent.job_fence();
    parent_fence.poll()?;
    let observation = observe_reference(parent, config, &parent_fence)?;
    let selected = parent.selected_reference()?;
    let expected = selected
        .as_ref()
        .map(ReferenceSelection::selection_token)
        .transpose()?;
    let spec = match import {
        Some(exported) => exported.spec(config, &parent_fence)?,
        None => resolve_reference_spec(config, &parent_fence)?,
    };
    parent_fence.check_now()?;
    lock::check_or_pin(
        &paths.root,
        &lock::Resolution {
            requested_latest: config.refs.ensembl.trim().eq_ignore_ascii_case("latest"),
            provider: &spec.provider,
            organism: &spec.organism,
            release: &spec.release,
        },
    )?;
    let preparation = Preparation {
        config,
        spec: &spec,
        expected: expected.as_ref(),
        observation,
        parent_fence: &parent_fence,
    };
    loop {
        parent_fence.poll()?;
        preparation
            .observation
            .verify_current(parent, &parent_fence)?;
        // A no-change read needs no new attempt. Changing the project choice
        // or its observations uses the owned atomic reuse path.
        if let Some(selected) = &selected
            && let Some(bundle) =
                current_reference(paths, parent, &preparation, selected, &parent_fence)?
        {
            return Ok(bundle);
        }
        let Some(mut lease) = JobLease::try_acquire_reference(parent, &spec.reference_id)? else {
            std::thread::sleep(std::time::Duration::from_millis(100));
            continue;
        };
        let result = match import {
            Some(exported) => {
                let stage = bundle::Import {
                    preparation: &preparation,
                    exported,
                };
                build::run_reference(paths, &lease, &preparation, stage)
            }
            None => build::run_reference(paths, &lease, &preparation, &preparation),
        };
        return lease.finish_result(result, |_| JobOutcome::Succeeded);
    }
}

#[derive(Debug, Clone, serde::Serialize)]
struct IndexSettings {
    k: usize,
    g: usize,
    make_unique: bool,
    ec_max_size: i32,
    aa: bool,
}
impl IndexSettings {
    fn from_config(config: &ProjectConfig) -> Self {
        Self {
            k: config.refs.index_k,
            g: kallistors::index::builder::default_minimizer_len(config.refs.index_k),
            make_unique: false,
            ec_max_size: -1,
            aa: false,
        }
    }
    fn options(&self, threads: usize) -> kallistors::index::IndexBuildOptions {
        kallistors::index::IndexBuildOptions {
            k: self.k,
            g: Some(self.g),
            threads,
            make_unique: self.make_unique,
            ec_max_size: self.ec_max_size,
            aa: self.aa,
        }
    }
}
#[derive(serde::Serialize)]
struct ReferenceSettings<'a> {
    source_decode_contract: &'static str,
    provider: &'a str,
    organism: &'a str,
    release: &'a str,
    id_policy: &'a str,
    #[serde(skip_serializing_if = "Option::is_none")]
    transcripts: Option<&'static str>,
    annotation_schema: u32,
    index: IndexSettings,
}
fn reference_request<'a, 'input>(
    spec: &'a ReferenceSpec,
    config: &ProjectConfig,
    inputs: impl IntoIterator<Item = &'input ManifestArtifact>,
) -> StageRequest<ReferenceSettings<'a>> {
    StageRequest::new(
        "refs",
        2,
        ReferenceSettings {
            source_decode_contract: "complete_multimember_fasta_gtf_v1",
            provider: &spec.provider,
            organism: &spec.organism,
            release: &spec.release,
            id_policy: "numeric_version_preserve_par_y_v1",
            transcripts: spec.transcripts,
            annotation_schema: 1,
            index: IndexSettings::from_config(config),
        },
    )
    .with_engines(crate::engines::kallistors_identity())
    .with_inputs(inputs.into_iter().map(InputIdentity::from_role).collect())
    .with_dependencies(
        [
            ("transcriptome", &spec.transcript_source),
            ("annotations", &spec.gtf_source),
        ]
        .into_iter()
        .filter_map(|(role, source)| {
            source
                .md5
                .as_ref()
                .map(|md5| (format!("provider_md5:{role}"), md5.clone()))
        })
        .collect(),
    )
}
fn bundle_paths(paths: &ProjectPaths, spec: &ReferenceSpec) -> ReferenceBundle {
    let dir = paths.reference_dir(&spec.reference_id);
    ReferenceBundle {
        id: spec.reference_id.clone(),
        organism: spec.organism.clone(),
        ensembl_release: spec.release.clone(),
        cdna_path: dir.join(if spec.transcript_source.gzip {
            "transcriptome.fa.gz"
        } else {
            "transcriptome.fa"
        }),
        gtf_path: dir.join(if spec.gtf_source.gzip {
            "annotations.gtf.gz"
        } else {
            "annotations.gtf"
        }),
        kallisto_index_path: dir.join("kallisto.index"),
        tx2gene_path: dir.join("tx2gene.tsv"),
        gene_annotation_path: Some(dir.join("gene_annotation.tsv")),
        manifest_path: paths.manifest_path("refs", &spec.reference_id),
    }
}
