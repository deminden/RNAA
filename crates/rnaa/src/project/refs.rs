//! Preparing, exporting and importing references.
use super::*;
use crate::cli::{RefsArgs, RefsCommand, RefsPrepareArgs};
use rnaa_ingest::refs::{ExportedReference, export_reference, import_reference, prepare_reference};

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
