//! Adding accessions, local files, filters and metadata tables.
use super::*;
use crate::cli::{AddArgs, validate_where_predicate};
use rnaa_ingest::{
    local::{self, LocalReads},
    resolver::check_metadata_table,
};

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
