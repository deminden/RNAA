//! Listing and removing what was added.
use super::*;
use crate::cli::RemoveArgs;
use rnaa_ingest::resolver::{excluded_run, excluding_run};
use rnaa_storage::model::{InputRecord, MetadataOverrideRecord};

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
        return list(&inputs, &tables, &options);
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
    let forgotten = args
        .metadata
        .iter()
        .map(|value| find_table(&tables, value))
        .collect::<Result<Vec<_>>>()?;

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

/// The kind of an input, its option, and the values that are to be removed.
type Chosen = (InputType, &'static str, Vec<String>);

/// Print what was added.
fn list(
    inputs: &[InputRecord],
    tables: &[MetadataOverrideRecord],
    options: &[Chosen],
) -> Result<()> {
    println!("kind\tvalue\tadded_at");
    for input in inputs {
        let run =
            excluded_run(&input.input_id).filter(|_| input.input_type == InputType::FilterExclude);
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
    Ok(())
}

/// A metadata table by its number, its path or its name.
fn find_table<'a>(
    tables: &'a [MetadataOverrideRecord],
    value: &str,
) -> Result<&'a MetadataOverrideRecord> {
    let found: Vec<_> = tables
        .iter()
        .filter(|table| {
            let source = Path::new(&table.source_path);
            table.id.to_string() == *value
                || source == Path::new(value)
                || std::path::absolute(value).is_ok_and(|value| source == value)
                || source.file_name().is_some_and(|name| name == value)
                || Path::new(&table.stored_path)
                    .file_name()
                    .is_some_and(|name| name == value)
        })
        .collect();
    match found[..] {
        [table] => Ok(table),
        [] => Err(missing(&format!("metadata table {value:?}"))),
        _ => bail!(
            "{} metadata tables are called {value:?}; choose one by its number, which `rnaa remove` lists",
            found.len()
        ),
    }
}
