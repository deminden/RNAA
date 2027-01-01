//! Project membership, metadata resolution and reference preparation commands.
use crate::bootstrap::init_logging;
use crate::cli::{
    AddArgs, InitArgs, RefsArgs, RefsCommand, RefsPrepareArgs, RemoveArgs, ResolveArgs,
    validate_where_predicate,
};
use anyhow::{Result, bail};
use rnaa_ingest::local::{self, LocalReads};
use rnaa_ingest::refs::{ExportedReference, export_reference, import_reference, prepare_reference};
use rnaa_ingest::resolver::{
    EnaResolver, Reuse, check_metadata_table, excluded_run, excluding_run,
};
use rnaa_storage::Database;
use rnaa_storage::config::ProjectConfig;
use rnaa_storage::model::InputType;
use rnaa_storage::paths::ProjectPaths;
use std::path::Path;
mod filters;
pub(crate) mod tables;

pub(crate) fn cmd_init(root: &Path, args: InitArgs, log_file: Option<&Path>) -> Result<()> {
    let paths = ProjectPaths::new(root);
    if paths.db_path.exists() {
        bail!("RNAA project already exists at {}", root.display());
    }
    let chosen = [Some(&paths.config_path), args.config.as_ref()]
        .into_iter()
        .flatten()
        .find(|path| path.exists());
    let chosen = chosen.map(|path| ProjectConfig::load(path)).transpose()?;
    let network =
        rnaa_storage::catalog_home::warning(&existing_part(root), &chosen.unwrap_or_default());
    if let Some(warning) = &network
        && !args.allow_network_filesystem
    {
        bail!(
            "{warning}. Remove storage.catalog_dir from the configuration, so that commands work on a local copy, or use this place all the same with `rnaa init --allow-network-filesystem`"
        );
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

    if let Some(warning) = network {
        eprintln!("warning: {warning}");
        tracing::warn!("{warning}");
    }
    println!("project_id\t{}", db.project_id());
    println!("root\t{}", root.display());
    println!("config\t{}", paths.config_path.display());
    println!("database\t{}", paths.db_path.display());
    Ok(())
}

/// The project directory, or the one that it will be created in.
fn existing_part(root: &Path) -> std::path::PathBuf {
    let root = std::path::absolute(root).unwrap_or_else(|_| root.into());
    let existing = root.ancestors().find(|path| path.exists());
    existing.unwrap_or(&root).to_path_buf()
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
    // Check everything first, so that a refused command changes nothing.
    args.ids.append(&mut args.accessions);
    let mut accessions = Vec::with_capacity(args.ids.len());
    for input_id in &args.ids {
        let input_type = InputType::from_accession(input_id).map_err(|error| {
            if Path::new(input_id).is_file() {
                error.context("to add a file, use --metadata, --fastq or --fastq-table")
            } else {
                error
            }
        })?;
        accessions.push((input_id.to_ascii_uppercase(), input_type));
    }
    for filter in args
        .where_predicates
        .iter()
        .chain(&args.exclude_where_predicates)
    {
        validate_where_predicate(filter)?;
    }
    for table in &args.metadata {
        check_metadata_table(table)?;
    }
    let filters = filters::of(&args);
    if !args.force {
        let adds_runs = !(accessions.is_empty()
            && args.samples.is_empty()
            && args.metadata.is_empty()
            && args.fastq.is_empty()
            && args.fastq_table.is_empty());
        filters::check(db, &filters, adds_runs)?;
    }
    let local = add_local_runs(paths, db, &mut args)?;
    let mut total_inputs = local;
    for (input_id, input_type) in accessions {
        db.add_input(&input_id, input_type)?;
        total_inputs += 1;
    }
    for sample in &args.samples {
        db.add_input(sample, InputType::Sample)?;
    }
    let known = db.list_inputs()?;
    for (kind, filter) in &filters {
        // Filters do not mind capital letters, so this would be the same one twice.
        let is_known = known
            .iter()
            .any(|input| input.input_type == *kind && input.input_id.eq_ignore_ascii_case(filter));
        if !is_known {
            db.add_input(filter, *kind)?;
        }
    }
    total_inputs += args.samples.len() + filters.len();
    if total_inputs == 0 && args.metadata.is_empty() {
        bail!(
            "nothing to add; give an accession or at least one --sample/--include-sample/--exclude-run/--exclude-sample/--where/--exclude-where, --fastq, --fastq-table or --metadata"
        );
    }

    let mut replaced = 0;
    for metadata_path in &args.metadata {
        if tables::add(paths, db, metadata_path, merge_strategy)? {
            replaced += 1;
            eprintln!(
                "note: {} replaces the version that was added before",
                metadata_path.display()
            );
        }
    }

    println!("added_inputs\t{}", total_inputs);
    println!("added_local_runs\t{local}");
    if local > 0 {
        eprintln!("note: run `rnaa resolve` to make the local runs part of the project");
    }
    if !filters.is_empty() {
        eprintln!("note: `rnaa resolve` or `rnaa run` selects the runs with these filters");
    }
    println!("added_accessions\t{}", args.ids.len());
    println!("added_samples\t{}", args.samples.len());
    println!("added_include_samples\t{}", args.include_samples.len());
    println!("added_exclude_runs\t{}", args.exclude_runs.len());
    println!("added_exclude_samples\t{}", args.exclude_samples.len());
    println!("added_where_predicates\t{}", args.where_predicates.len());
    println!(
        "added_exclude_where_predicates\t{}",
        args.exclude_where_predicates.len()
    );
    println!("metadata_overrides\t{}", args.metadata.len());
    println!("replaced_metadata_overrides\t{replaced}");
    Ok(())
}

pub(crate) fn cmd_remove(db: &Database, mut args: RemoveArgs) -> Result<()> {
    args.accessions.append(&mut args.ids);
    let inputs = db.list_inputs()?;
    let tables = db.list_metadata_overrides()?;
    let runs = args.exclude_runs.iter().map(|run| excluding_run(run));
    let options = [
        (InputType::FilterExclude, "--exclude-run", runs.collect()),
        (
            InputType::SampleInclude,
            "--include-sample",
            args.include_samples,
        ),
        (
            InputType::SampleExclude,
            "--exclude-sample",
            args.exclude_samples,
        ),
        (InputType::FilterInclude, "--where", args.where_predicates),
        (
            InputType::FilterExclude,
            "--exclude-where",
            args.exclude_where_predicates,
        ),
    ];
    let nothing = args.accessions.is_empty()
        && args.metadata.is_empty()
        && options.iter().all(|(_, _, values)| values.is_empty());
    if nothing {
        println!("kind\tvalue\tadded_at");
        for input in inputs {
            let run = excluded_run(&input.input_id)
                .filter(|_| input.input_type == InputType::FilterExclude);
            // The first option of this kind is for a single run.
            let kind = options[usize::from(run.is_none())..]
                .iter()
                .find(|(kind, _, _)| *kind == input.input_type)
                .map_or(input.input_type.as_str(), |(_, option, _)| option);
            let value = run.unwrap_or(&input.input_id);
            println!("{kind}\t{value}\t{}", input.added_at);
        }
        for table in tables {
            let gone = if Path::new(&table.stored_path).try_exists()? {
                ""
            } else {
                " (the project's copy is gone)"
            };
            println!(
                "--metadata {}\t{}{gone}\t{}",
                table.id, table.source_path, table.added_at
            );
        }
        return Ok(());
    }

    let mut chosen = Vec::new();
    for (kind, option, values) in &options {
        for value in values {
            chosen.push(
                inputs
                    .iter()
                    .find(|input| {
                        input.input_type == *kind
                            && input.input_id.trim().eq_ignore_ascii_case(value.trim())
                    })
                    .ok_or_else(|| {
                        let shown = excluded_run(value)
                            .filter(|_| *option == "--exclude-run")
                            .unwrap_or(value);
                        missing(&format!("{option} {shown}"))
                    })?,
            );
        }
    }
    for value in &args.accessions {
        let before = chosen.len();
        chosen.extend(inputs.iter().filter(|input| {
            input.input_type.adds_runs() && input.input_id.eq_ignore_ascii_case(value)
        }));
        if chosen.len() == before {
            return Err(match filters::known_otherwise(db, &inputs, value) {
                Some(known) => anyhow::anyhow!(known),
                None => missing(value),
            });
        }
    }
    let mut forgotten = Vec::new();
    for value in &args.metadata {
        let found: Vec<_> = tables
            .iter()
            .filter(|table| {
                let source = Path::new(&table.source_path);
                table.id.to_string() == *value
                    || source == Path::new(value)
                    || std::path::absolute(value).is_ok_and(|value| source == value)
                    || source
                        .file_name()
                        .is_some_and(|name| name == value.as_str())
                    || Path::new(&table.stored_path)
                        .file_name()
                        .is_some_and(|name| name == value.as_str())
            })
            .collect();
        match found[..] {
            [table] => forgotten.push(table),
            [] => return Err(missing(&format!("metadata table {value:?}"))),
            _ => bail!(
                "{} metadata tables are called {value:?}; choose one by its number, which `rnaa remove` lists",
                found.len()
            ),
        }
    }

    for input in &chosen {
        db.remove_input(&input.input_id, input.input_type)?;
        println!("removed\t{}\t{}", input.input_type, input.input_id);
    }
    for table in &forgotten {
        db.remove_metadata_override(table.id)?;
        println!("removed\tMETADATA\t{}", table.source_path);
    }
    eprintln!("note: run `rnaa resolve` to select the runs again; finished results stay on disk");
    Ok(())
}

fn missing(what: &str) -> anyhow::Error {
    anyhow::anyhow!("this project has no {what}; `rnaa remove` without arguments lists what it has")
}

pub(crate) fn cmd_resolve(
    paths: &ProjectPaths,
    db: &Database,
    config: &ProjectConfig,
    args: ResolveArgs,
) -> Result<()> {
    let unresolved = resolve_runs(paths, db, config, args)?;
    crate::design::warn(paths, config);
    crate::assay::warn(db, config);
    crate::failures::with_unresolved(Ok(()), unresolved)
}

/// Resolve the project. Accessions that cannot be used are returned as the error to
/// end the command with; the others can go on.
pub(crate) fn resolve_runs(
    paths: &ProjectPaths,
    db: &Database,
    config: &ProjectConfig,
    args: ResolveArgs,
) -> Result<Option<crate::failures::RunFailures>> {
    let before = db.active_cohort()?;
    tables::follow(paths, db)?;
    let reuse = match (args.force, args.by_run) {
        (true, _) => Reuse::Nothing,
        (false, true) => Reuse::All,
        (false, false) => Reuse::Runs,
    };
    let resolver = EnaResolver::new(config.resolver.fields.clone())?
        .with_metadata_conflicts(args.metadata_conflicts)
        .with_earlier_answers(reuse);
    // Beside a command that downloads or counts, its settings hold: with others, the
    // runs that it works on would get other sources.
    let at_work;
    let config = if rnaa_storage::jobs::ingest_session(db)?.is_some() {
        db.set_project_config(config)?;
        config
    } else {
        at_work = db.catalog_config()?;
        &at_work
    };
    let known = args.known.as_deref().map(rnaa_ingest::resolver::read_known);
    let known = known.transpose()?;
    let mut attempts = 1..5;
    let resolved = loop {
        let resolved = match &known {
            Some(known) => resolver.adopt_runs(db, paths, config, known),
            None => resolver.resolve_project(db, paths, config),
        };
        match resolved {
            // Something was added in the meantime, so the answer is incomplete.
            Err(error)
                if attempts.next().is_some()
                    && rnaa_storage::error::condition(&error)
                        == Some(rnaa_storage::error::Condition::InputChanged) =>
            {
                tracing::info!("{error:#}; resolving again");
            }
            resolved => break resolved?,
        }
    };
    println!("resolved_runs\t{}", resolved.runs.len());
    println!("samplesheet\t{}", paths.samplesheet_path().display());
    if let Some(before) = before {
        note_changed_runs(&before, &resolved.runs);
    }
    Ok(crate::failures::report_unresolved(config, &resolved))
}

/// Say when runs left or joined the project: a filter on a column of a metadata
/// table can do that without a word about it.
fn note_changed_runs(
    before: &rnaa_storage::cohorts::ActiveCohort,
    runs: &[rnaa_storage::RunRecord],
) {
    use std::collections::BTreeSet;
    let before: BTreeSet<&str> = before.members.iter().map(|run| run.run.as_str()).collect();
    let now: BTreeSet<&str> = runs.iter().map(|run| run.run_accession.as_str()).collect();
    let list = |runs: Vec<&str>| {
        let more = if runs.len() > 5 { ", ..." } else { "" };
        let shown = &runs[..runs.len().min(5)];
        format!("{} ({}{more})", runs.len(), shown.join(", "))
    };
    let changes: Vec<String> = [
        ("left", before.difference(&now)),
        ("joined", now.difference(&before)),
    ]
    .into_iter()
    .filter_map(|(what, runs)| {
        let runs: Vec<&str> = runs.copied().collect();
        (!runs.is_empty()).then(|| format!("{what}: {}", list(runs)))
    })
    .collect();
    if !changes.is_empty() {
        eprintln!(
            "note: the project has {} run(s) now and had {} before; {}. Accessions, filters and metadata tables decide this; `rnaa remove` lists them",
            now.len(),
            before.len(),
            changes.join("; ")
        );
    }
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
    let fence = &rnaa_storage::Fence::never();
    let exported = if ProjectPaths::new(directory).config_path.exists()
        && !directory.join("reference.json").exists()
    {
        ExportedReference::of_project(directory, paths, fence)?
    } else {
        ExportedReference::open(directory, fence)?
    };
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
    let saved = ProjectConfig::load(&paths.config_path)?.refs;
    if saved != config.refs {
        eprintln!(
            "warning: `rnaa quant` and `rnaa run` will not use this reference. The options of this command are not saved, and [refs] in {} selects {}. To use it, set {} there",
            paths.config_path.display(),
            describe_refs(&saved),
            changed_refs(&saved, &config.refs).join(", ")
        );
    }
    Ok(())
}

fn describe_refs(refs: &rnaa_storage::config::RefsConfig) -> String {
    if refs.custom_cdna.is_empty() {
        format!(
            "the GENCODE preset for {}, release {}",
            refs.organism, refs.ensembl
        )
    } else {
        refs.custom_cdna.clone()
    }
}

/// The settings that would make `wanted` the reference of the project.
fn changed_refs(
    saved: &rnaa_storage::config::RefsConfig,
    wanted: &rnaa_storage::config::RefsConfig,
) -> Vec<String> {
    let text = [
        ("organism", &saved.organism, &wanted.organism),
        ("ensembl", &saved.ensembl, &wanted.ensembl),
        ("custom_gtf", &saved.custom_gtf, &wanted.custom_gtf),
        ("custom_cdna", &saved.custom_cdna, &wanted.custom_cdna),
    ];
    let mut changed: Vec<_> = text
        .into_iter()
        .filter(|(_, saved, wanted)| saved != wanted)
        .map(|(name, _, wanted)| format!("{name} = {wanted:?}"))
        .collect();
    if saved.include_alt != wanted.include_alt {
        changed.push(format!("include_alt = {}", wanted.include_alt));
    }
    changed
}
