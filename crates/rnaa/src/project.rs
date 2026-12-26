//! Project membership, metadata resolution and reference preparation commands.
use crate::bootstrap::init_logging;
use crate::cli::{
    AddArgs, InitArgs, RefsArgs, RefsCommand, RefsPrepareArgs, ResolveArgs,
    validate_where_predicate,
};
use anyhow::{Result, bail};
use rnaa_ingest::local::{self, LocalReads};
use rnaa_ingest::refs::{ExportedReference, export_reference, import_reference, prepare_reference};
use rnaa_ingest::resolver::EnaResolver;
use rnaa_storage::Database;
use rnaa_storage::config::ProjectConfig;
use rnaa_storage::model::InputType;
use rnaa_storage::paths::ProjectPaths;
use rnaa_storage::util::sanitize_basename;
use std::fs;
use std::path::Path;

pub(crate) fn cmd_init(root: &Path, args: InitArgs, log_file: Option<&Path>) -> Result<()> {
    let paths = ProjectPaths::new(root);
    if paths.db_path.exists() {
        bail!("RNAA project already exists at {}", root.display());
    }
    paths.ensure_layout()?;
    let _log_guard = init_logging(&paths, "init", log_file)?;

    let config = if paths.config_path.try_exists()? {
        if let Some(source) = args.config
            && source.canonicalize()? != paths.config_path.canonicalize()?
        {
            bail!(
                "{} already exists; edit it to configure this project",
                paths.config_path.display()
            );
        }
        ProjectConfig::load(&paths.config_path)?
    } else {
        let mut config = if let Some(path) = args.config {
            ProjectConfig::load(&path)?
        } else {
            ProjectConfig::default()
        };
        if config.project.name == "rnaa-project"
            && let Some(name) = root.file_name().and_then(|value| value.to_str())
        {
            config.project.name = name.to_string();
        }
        config.create_file(&paths.config_path)?;
        config
    };
    let db = Database::create(root, &config)?;

    if let Some(warning) = rnaa_storage::filesystem::network_warning(root) {
        eprintln!("warning: {warning}");
        tracing::warn!("{warning}");
    }
    println!("project_id\t{}", db.project_id());
    println!("root\t{}", root.display());
    println!("config\t{}", paths.config_path.display());
    println!("database\t{}", paths.db_path.display());
    Ok(())
}

/// Runs from local files. Returns their number.
fn add_local_runs(paths: &ProjectPaths, db: &Database, args: &mut AddArgs) -> Result<usize> {
    let mut runs = Vec::new();
    if let Some(run) = args.run.take() {
        // With local files, --sample is a name instead of an accession.
        let sample = args.samples.pop().unwrap_or_default();
        if !args.samples.is_empty() {
            bail!("--fastq takes one --sample; add other samples with another command");
        }
        let mut files = std::mem::take(&mut args.fastq).into_iter();
        runs.push(LocalReads {
            run,
            sample,
            first: files.next().into_iter().collect(),
            second: files.collect(),
            metadata: Default::default(),
        });
    }
    for table in &args.fastq_table {
        runs.extend(local::read_table(table)?);
    }
    if args.copy && runs.is_empty() {
        bail!("--copy needs --fastq or --fastq-table");
    }
    let count = runs.len();
    if count > 0 {
        eprintln!("Checking the FASTQ files of {count} run(s)");
        local::add(db, paths, runs, args.copy, &db.job_fence())?;
    }
    Ok(count)
}

pub(crate) fn cmd_add(paths: &ProjectPaths, db: &Database, args: AddArgs) -> Result<()> {
    let merge_strategy = args.merge_strategy;
    let mut args = args;
    let local = add_local_runs(paths, db, &mut args)?;
    let mut total_inputs = local;
    for input_id in &args.ids {
        let input_type = InputType::from_accession(input_id)?;
        db.add_input(input_id, input_type)?;
        total_inputs += 1;
    }
    for (inputs, kind) in [
        (&args.samples, InputType::Sample),
        (&args.include_samples, InputType::SampleInclude),
        (&args.exclude_samples, InputType::SampleExclude),
        (&args.where_predicates, InputType::FilterInclude),
        (&args.exclude_where_predicates, InputType::FilterExclude),
    ] {
        for input in inputs {
            if matches!(kind, InputType::FilterInclude | InputType::FilterExclude) {
                validate_where_predicate(input)?;
            }
            db.add_input(input, kind)?;
        }
        total_inputs += inputs.len();
    }
    if total_inputs == 0 && args.metadata.is_empty() {
        bail!(
            "nothing to add; provide at least one --id/--sample/--include-sample/--exclude-sample/--where/--exclude-where, --fastq, --fastq-table or --metadata"
        );
    }

    for metadata_path in &args.metadata {
        let file_name = metadata_path
            .file_name()
            .and_then(|value| value.to_str())
            .ok_or_else(|| {
                anyhow::anyhow!("invalid metadata file name {}", metadata_path.display())
            })?;
        let observed =
            rnaa_storage::ManifestArtifact::snapshot("METADATA_OVERRIDE", metadata_path)?;
        let mut staged = tempfile::Builder::new()
            .prefix("override-")
            .suffix(&format!("-{}", sanitize_basename(file_name)))
            .tempfile_in(&paths.overrides_dir)?;
        observed.copy_into(staged.as_file_mut(), &db.job_fence())?;
        staged.as_file().sync_all()?;
        let (_file, dest) = staged.keep()?;
        #[cfg(unix)]
        fs::File::open(&paths.overrides_dir)?.sync_all()?;
        db.add_metadata_override(metadata_path, &dest, merge_strategy)?;
    }

    println!("added_inputs\t{}", total_inputs);
    println!("added_local_runs\t{local}");
    if local > 0 {
        eprintln!("note: run `rnaa resolve` to make the local runs part of the project");
    }
    println!("added_accessions\t{}", args.ids.len());
    println!("added_samples\t{}", args.samples.len());
    println!("added_include_samples\t{}", args.include_samples.len());
    println!("added_exclude_samples\t{}", args.exclude_samples.len());
    println!("added_where_predicates\t{}", args.where_predicates.len());
    println!(
        "added_exclude_where_predicates\t{}",
        args.exclude_where_predicates.len()
    );
    println!("metadata_overrides\t{}", args.metadata.len());
    Ok(())
}

pub(crate) fn cmd_resolve(
    paths: &ProjectPaths,
    db: &Database,
    config: &ProjectConfig,
    args: ResolveArgs,
) -> Result<()> {
    let resolver = EnaResolver::new(config.resolver.fields.clone())?
        .with_metadata_conflicts(args.metadata_conflicts);
    db.set_project_config(config)?;
    if args.force {
        tracing::info!(
            "force flag set; resolver will refresh ENA metadata and upsert existing runs"
        );
    }
    eprintln!("Looking up accessions in the European Nucleotide Archive");
    let resolved = resolver.resolve_project(db, paths, config)?;
    println!("resolved_runs\t{}", resolved.runs.len());
    println!("samplesheet\t{}", paths.samplesheet_path().display());
    Ok(())
}

pub(crate) fn cmd_refs(
    paths: &ProjectPaths,
    db: &Database,
    config: ProjectConfig,
    args: RefsArgs,
) -> Result<()> {
    match args.command {
        RefsCommand::Prepare(prepare) => cmd_refs_prepare(paths, db, config, prepare),
        RefsCommand::Export { directory } => {
            let reference = export_reference(db, &config, &directory)?;
            println!("reference_id\t{reference}");
            println!("directory\t{}", directory.display());
            Ok(())
        }
        RefsCommand::Import { directory } => cmd_refs_import(paths, db, config, &directory),
    }
}

fn cmd_refs_import(
    paths: &ProjectPaths,
    db: &Database,
    mut config: ProjectConfig,
    directory: &std::path::Path,
) -> Result<()> {
    let exported = ExportedReference::open(directory, &rnaa_storage::Fence::never())?;
    let before = config.refs.clone();
    exported.apply(&mut config.refs)?;
    config.validate()?;
    if config.refs != before {
        for (key, value) in rnaa_storage::config::save_refs(&paths.config_path, &config.refs)? {
            println!("setting\trefs.{key} = {value}");
        }
    }
    db.set_project_config(&config)?;
    let disk = ProjectConfig::load(&paths.config_path)?;
    let db = &db.clone().with_config_file_baseline(&disk);
    let reference = import_reference(paths, db, &config, &exported)?;
    print_reference(&reference);
    Ok(())
}

fn print_reference(reference: &rnaa_storage::ReferenceBundle) {
    println!("reference_id\t{}", reference.id);
    println!("cdna\t{}", reference.cdna_path.display());
    println!("gtf\t{}", reference.gtf_path.display());
    println!("index\t{}", reference.kallisto_index_path.display());
    println!("manifest\t{}", reference.manifest_path.display());
}

fn cmd_refs_prepare(
    paths: &ProjectPaths,
    db: &Database,
    mut config: ProjectConfig,
    args: RefsPrepareArgs,
) -> Result<()> {
    if let Some(organism) = args.organism {
        config.refs.organism = organism;
    }
    if let Some(ensembl) = args.ensembl {
        config.refs.ensembl = ensembl;
    }
    config.refs.include_alt |= args.include_alt;
    match (args.gtf, args.cdna) {
        (Some(gtf), Some(cdna)) => {
            config.refs.custom_gtf = gtf.display().to_string();
            config.refs.custom_cdna = cdna.display().to_string();
        }
        (None, None) => {}
        _ => bail!("--gtf and --cdna must be provided together"),
    }

    config.validate()?;
    db.set_project_config(&config)?;

    let reference = prepare_reference(paths, db, &config)?;
    print_reference(&reference);
    Ok(())
}
