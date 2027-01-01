//! Counting runs again: what a plan says about it, and what asks for it.
use crate::support::catalog::generation_head;
use crate::support::commands::{checked_output, command, json_output, success};
use crate::support::project::configure_project;
use crate::support::tables::read_json;
use crate::unique_counts_integration::{files, setup};
use anyhow::Result;
use rnaa_storage::generations::OutputGroup;
use std::{fs, path::Path};

fn plan(root: &Path, arguments: &[&str]) -> String {
    let output = command(root, &[arguments, &["--dry-run"]].concat());
    let text = String::from_utf8(output.stdout).unwrap();
    let line = text.lines().find(|line| line.starts_with("plan\truns\t"));
    line.unwrap_or_else(|| panic!("{text}")).to_owned()
}

#[test]
fn plans_name_counted_runs_that_are_counted_again_and_why() -> Result<()> {
    let root = tempfile::tempdir()?;
    let (paths, db) = setup(root.path())?;
    let root = root.path();
    assert!(plan(root, &["quant"]).contains("1 selected, 0 to download, 1 to count, 0 failed"));
    configure_project(&paths, &db, |config| config.quant.keep_classes = false);
    success(root, &["quant"]);
    assert!(!files(&paths, &db)?.classes.exists());
    configure_project(&paths, &db, |config| config.quant.keep_classes = true);
    let head = || generation_head(&db, OutputGroup::Quant, "RUN1");
    let first = head();

    // Without a special wish, the counts are good as they are.
    let current = plan(root, &["quant"]);
    assert!(current.contains("0 to count, 0 failed"), "{current}");
    for (arguments, reason) in [
        (&["quant", "--bootstraps", "0"][..], "no read classes"),
        (
            &["quant", "--bootstraps", "5"],
            "not the bootstraps asked for",
        ),
        (&["quant", "--unique-counts"], "no unique counts"),
        (&["quant", "--strand", "reverse"], "other settings"),
        (&["quant", "--recount"], "as asked for"),
        (
            &["run", "--until", "quant", "--bootstraps", "5"],
            "not the bootstraps asked for",
        ),
    ] {
        let plan = plan(root, arguments);
        assert!(
            plan.contains(&format!("0 to count, 1 to count again ({reason})")),
            "{plan}"
        );
        assert!(plan.contains(" 0 to download,"), "{plan}");
    }
    assert_eq!(head(), first, "a plan changes nothing");

    // Each of them does what the plan says, and only once.
    success(root, &["quant", "--bootstraps", "0"]);
    let second = head();
    assert_ne!(second, first);
    let kept = files(&paths, &db)?;
    assert!(kept.classes.exists() && !kept.bootstrap_summary.exists());
    assert!(plan(root, &["quant", "--bootstraps", "0"]).contains("0 to count, 0 failed"));
    success(root, &["quant", "--bootstraps", "0"]);
    assert_eq!(head(), second);
    Ok(())
}

#[test]
fn recount_counts_valid_runs_again_with_the_same_result() -> Result<()> {
    let root = tempfile::tempdir()?;
    let (paths, db) = setup(root.path())?;
    let root = root.path();
    success(root, &["quant"]);
    let head = || generation_head(&db, OutputGroup::Quant, "RUN1");
    let first = head();
    let abundance = fs::read(files(&paths, &db)?.abundance_h5)?;
    let output = command(root, &["quant", "--recount"]);
    let message = String::from_utf8(output.stderr)?;
    assert!(output.status.success(), "{message}");
    assert!(
        message.contains("counted again as asked for: 1."),
        "{message}"
    );
    assert_ne!(head(), first);
    assert_eq!(fs::read(files(&paths, &db)?.abundance_h5)?, abundance);
    // The next command keeps them.
    let second = head();
    success(root, &["quant"]);
    assert_eq!(head(), second);

    // Runs whose reads are gone keep their counts.
    fs::remove_file(paths.raw_run_dir("RUN1").join("reads.fastq"))?;
    let gone = plan(root, &["quant", "--recount"]);
    assert!(gone.contains(" 1 to download,"), "{gone}");
    Ok(())
}

#[test]
fn draws_of_a_sample_are_one_compact_matrix() -> Result<()> {
    let root = tempfile::tempdir()?;
    let (paths, db) = setup(root.path())?;
    let root = root.path();
    configure_project(&paths, &db, |config| config.quant.keep_bootstraps = true);
    success(root, &["quant", "--bootstraps", "21"]);
    let counted = files(&paths, &db)?;
    let [draws, runs, other] = ["draws", "runs", "other"].map(|name| root.join(name));
    let [draws, runs, other] = [&draws, &runs, &other].map(|path| path.to_str().unwrap());
    success(root, &["export", "--draws", draws, "--bootstraps", "21"]);
    let index = fs::read_to_string(Path::new(draws).join("samples.tsv"))?;
    let rows: Vec<Vec<_>> = index
        .lines()
        .map(|line| line.split('\t').collect())
        .collect();
    assert_eq!(
        rows[0],
        ["sample", "file", "draws", "reads", "runs", "sha256"]
    );
    assert_eq!(
        (rows.len(), rows[1][2], rows[1][3], rows[1][4]),
        (2, "21", "11", "RUN1")
    );

    let matrix = |path: &Path| -> Result<_> {
        let file = hdf5_pure::File::open(path)?;
        let rows = file
            .dataset("bootstrap_matrix/transcripts")?
            .read::<i32>()?;
        let values = file.dataset("bootstrap_matrix/est_counts")?.read::<f32>()?;
        Ok((rows, values, file.dataset("est_counts")?.read::<f64>()?))
    };
    let (rows_, values, counts) = matrix(&Path::new(draws).join(rows[1][1]))?;
    let all = hdf5_pure::File::open(&counted.bootstraps)?;
    assert_eq!(all.dataset("est_counts")?.read::<f64>()?, counts);
    for draw in 0..21 {
        let full = all.dataset(&format!("bootstrap/bs{draw}"))?.read::<f64>()?;
        for (place, row) in rows_.iter().enumerate() {
            let (kept, value) = (f64::from(values[place * 21 + draw]), full[*row as usize]);
            assert!((kept - value).abs() <= 1e-5 * value, "{kept} {value}");
        }
    }

    // The file says what it is of, and is not written again.
    let file = Path::new(draws).join(rows[1][1]);
    let described = hdf5_pure::File::open(&file)?
        .dataset("aux/call")?
        .read_string()?;
    let inside: serde_json::Value = serde_json::from_str(&described[0])?;
    let beside: serde_json::Value = read_json(file.with_extension("json"));
    assert_eq!(beside["sha256"], rows[1][5]);
    for name in [
        "draws",
        "runs",
        "transcripts_sha256",
        "reference_index_sha256",
    ] {
        assert!(
            !inside[name].is_null() && inside[name] == beside[name],
            "{name}"
        );
    }
    let again = ["export", "--draws", draws, "--bootstraps", "21"];
    let output = String::from_utf8(checked_output(root, &again).stdout)?;
    assert!(output.contains("already_there\t1"), "{output}");
    // More draws continue those that were there.
    let longer = root.join("longer");
    let longer = longer.to_str().unwrap();
    success(root, &["export", "--draws", longer, "--bootstraps", "30"]);
    let (more_rows, more, _) = matrix(&Path::new(longer).join(rows[1][1]))?;
    for (place, row) in rows_.iter().enumerate() {
        let wide = more_rows.iter().position(|other| other == row).unwrap();
        assert_eq!(more[wide * 30..][..21], values[place * 21..][..21]);
    }

    // Exported runs need no project, and a table pools them.
    success(root, &["export", "--per-run", runs]);
    let elsewhere = tempfile::tempdir()?;
    let table = root.join("samples.tsv");
    fs::write(&table, "sample\trun\nS/1\tRUN1\n")?;
    let table = table.to_str().unwrap();
    let from = [
        "export",
        "--draws",
        other,
        "--bootstraps",
        "21",
        "--runs",
        runs,
        "--samples",
    ];
    success(elsewhere.path(), &[&from[..], &[table]].concat());
    let pooled = fs::read_dir(other)?
        .filter_map(|entry| Some(entry.ok()?.path()))
        .find(|path| path.extension().is_some_and(|ext| ext == "h5"))
        .unwrap();
    assert!(matrix(&pooled)? == (rows_, values, counts));
    // Another job of two has nothing to do for one sample.
    let shard = [&from[..], &[table, "--shard", "2/2"]].concat();
    let output = String::from_utf8(checked_output(elsewhere.path(), &shard).stdout)?;
    assert!(output.contains("samples\t0"), "{output}");
    assert!(Path::new(other).join("samples.2-of-2.tsv").exists());
    fs::write(table, "sample\trun\nS1\tRUN1\nS1\tRUN2\n")?;
    let failed = command(elsewhere.path(), &[&from[..], &[table]].concat());
    assert!(String::from_utf8(failed.stderr)?.contains("no directory has run RUN2"));
    Ok(())
}

#[test]
fn status_tells_states_without_a_worker_from_work() -> Result<()> {
    let root = tempfile::tempdir()?;
    let (paths, db) = setup(root.path())?;
    let root = root.path();
    let status = json_output(root, &["status", "--json"]);
    assert_eq!(status["states_are_stale"], false);
    assert!(status["now"].is_null() && status["catalog_copy"].is_null());
    assert_eq!(status["active_runs"][0]["state"], "VERIFIED");
    // As a killed command leaves it.
    db.set_run_state("RUN1", rnaa_storage::RunState::Downloading, None)?;
    let text = String::from_utf8(command(root, &["status"]).stdout)?;
    if text.contains("last state") {
        assert!(
            text.contains("no command has reported for a minute"),
            "{text}"
        );
        assert!(!text.contains("\neta\t"), "{text}");
    }
    let record = serde_json::json!({
        "command":"run", "host":"node1", "pid":1, "started_ms":0,
        "updated_ms":chrono::Utc::now().timestamp_millis(),
        "step":"verifying files", "done":412, "total":1942
    });
    fs::write(paths.logs_dir.join("activity.json"), record.to_string())?;
    let text = String::from_utf8(command(root, &["status"]).stdout)?;
    assert!(
        text.contains("now\t`rnaa run` on node1: verifying files 412/1942 ("),
        "{text}"
    );
    Ok(())
}

#[test]
fn a_catalog_on_local_disk_works_for_all_commands() -> Result<()> {
    let root = tempfile::tempdir()?;
    let local = tempfile::tempdir()?;
    let (paths, db) = setup(root.path())?;
    let root = root.path();
    let place = local.path().display().to_string();
    configure_project(&paths, &db, |config| {
        config.storage.catalog_dir = place.clone()
    });
    drop(db);
    rnaa_storage::close_idle_connections();
    success(root, &["quant"]);
    // The project has one complete file and no log beside it.
    assert!(!root.join("state.sqlite-wal").exists());
    let db = rnaa_storage::Database::open(root)?;
    let counted = files(&paths, &db)?;
    assert!(counted.abundance_h5.starts_with(fs::canonicalize(root)?));
    drop(db);
    rnaa_storage::close_idle_connections();
    let status = json_output(root, &["status", "--json"]);
    assert_eq!(status["state_counts"]["QUANT_DONE"], 1);
    let counts = root.join("counts").display().to_string();
    for arguments in [
        &["doctor"][..],
        &["lineage", "--verify"],
        &["storage", "usage"],
        &["jobs", "list"],
        &["export", "--per-run", &counts],
        &["quant", "--dry-run"],
    ] {
        success(root, arguments);
    }
    // Nothing is in use any more, and another place works as well.
    let elsewhere = tempfile::tempdir()?;
    let config = fs::read_to_string(&paths.config_path)?;
    fs::write(
        &paths.config_path,
        config.replace(&place, &elsewhere.path().display().to_string()),
    )?;
    success(root, &["quant", "--recount"]);
    Ok(())
}
