use super::*;

fn queue() -> Result<(tempfile::TempDir, Queue)> {
    let root = tempfile::tempdir()?;
    for name in ["claims", "records", "workers"] {
        fs::create_dir(root.path().join(name))?;
    }
    let queue = Queue {
        root: root.path().into(),
    };
    Ok((root, queue))
}

fn record(run: &str, attempt: u32, outcome: Outcome) -> Record {
    Record {
        schema_version: VERSION,
        run: run.into(),
        attempt,
        outcome,
        stage: None,
        reason: None,
        needs: None,
        worker: "w".into(),
        limits: Limits {
            cpu_threads: 4,
            memory_mb: 8000,
            disk_mb: 100_000,
        },
        rnaa_version: "0".into(),
        claimed_at: String::new(),
        finished_at: String::new(),
        seconds: 1.0,
        steps: None,
        download_bytes: 1,
    }
}

#[test]
fn an_attempt_has_one_owner_and_failures_are_tried_again_by_class() -> Result<()> {
    let (_root, queue) = queue()?;
    let living = BTreeMap::from([("w".to_owned(), Life::Working)]);
    let limits = record("", 1, Outcome::Done).limits;
    let look = |run: &str, living: &BTreeMap<String, Life>| {
        let attempts = queue.snapshot().unwrap().of(run);
        let state = queue.state(run, &attempts, living, 4);
        (attempts, state)
    };
    let free = |run: &str, limits, later: u64| {
        let (attempts, state) = look(run, &living);
        let now = SystemTime::now() + Duration::from_secs(later);
        queue.is_free(run, &attempts, &state, (limits, 3), now)
    };
    assert!(free("R1", limits, 0));
    let (attempts, _) = look("R1", &living);
    assert_eq!(queue.claim("R1", &attempts, "w")?, Some(1));
    assert_eq!(queue.claim("R1", &attempts, "other")?, None);
    assert_eq!(look("R1", &living).1, State::Running);
    assert!(!free("R1", limits, 100_000));

    let silent = BTreeMap::from([("w".to_owned(), Life::Silent)]);
    assert_eq!(look("R1", &silent).1, State::Uncertain);

    // A worker that is gone loses the run after a while.
    let gone = BTreeMap::new();
    let (attempts, state) = look("R1", &gone);
    assert_eq!(state, State::Abandoned);
    for (later, expected) in [(0, false), (2 * LEASE.as_secs(), true)] {
        let now = SystemTime::now() + Duration::from_secs(later);
        assert_eq!(
            queue.is_free("R1", &attempts, &state, (limits, 3), now),
            expected
        );
    }
    assert!(queue.still_owns("R1", 1));
    assert_eq!(queue.claim("R1", &attempts, "x")?, Some(2));
    assert!(!queue.still_owns("R1", 1));

    // The lost attempt counts, or a run that kills its workers would go round.
    // Temporary failures wait longer each time, up to the last attempt.
    queue.finish(&record("R1", 2, Outcome::Temporary))?;
    assert_eq!(look("R1", &living).1, State::Failed(Outcome::Temporary));
    assert!(!free("R1", limits, 200));
    assert!(free("R1", limits, 400));
    queue.finish(&record("R1", 3, Outcome::Temporary))?;
    assert!(!free("R1", limits, 1000));
    assert!(free("R1", limits, 2000));
    // An interrupted worker is not held against the run.
    queue.finish(&record("R1", 4, Outcome::Returned))?;
    assert!(free("R1", limits, 0));
    queue.finish(&record("R1", 5, Outcome::Temporary))?;
    assert_eq!(look("R1", &living).1, State::Given(Outcome::Temporary));
    assert!(!free("R1", limits, 1_000_000));
    queue.put_back("R1", &look("R1", &living).0)?;
    assert!(free("R1", limits, 0));

    // A worker that cannot count uses up no attempts, unless every one ends so.
    for attempt in 1..=MOST_EXCUSED + 3 {
        queue.finish(&record("R4", attempt, Outcome::WorkerFailed))?;
        assert!(free("R4", limits, 0), "{attempt}");
    }
    queue.finish(&record("R4", MOST_EXCUSED + 4, Outcome::WorkerFailed))?;
    assert_eq!(look("R4", &living).1, State::Given(Outcome::WorkerFailed));

    // More memory or disk is worth another attempt, the same is not.
    queue.finish(&record("R2", 1, Outcome::NeedsResources))?;
    assert!(!free("R2", limits, 1_000_000));
    let larger = Limits {
        memory_mb: 16_000,
        ..limits
    };
    assert!(free("R2", larger, 0));
    // Workers before 0.15.1 could blame a small run for the memory of earlier ones.
    for (version, again) in [("0.14.2", true), ("0.15.0", true), ("0.15.1", false)] {
        let record = Record {
            reason: Some("quantification reached its memory limit: ...".into()),
            rnaa_version: version.into(),
            ..record("R5", 1, Outcome::NeedsResources)
        };
        queue.finish(&record)?;
        assert_eq!(free("R5", limits, 0), again, "{version}");
    }
    for outcome in [Outcome::PermanentData, Outcome::NeedsSetting, Outcome::Done] {
        queue.finish(&record("R3", 1, outcome))?;
        assert!(!free("R3", larger, 1_000_000), "{outcome:?}");
        fs::remove_file(queue.record_path("R3", 1, outcome))?;
    }
    Ok(())
}

#[test]
fn many_workers_never_share_an_attempt() -> Result<()> {
    let (_root, queue) = queue()?;
    let queue = &queue;
    let claimed: usize = std::thread::scope(|scope| {
        let workers: Vec<_> = (0..16)
            .map(|worker| {
                scope.spawn(move || {
                    (0..40)
                        .filter(|run| {
                            let claim = queue.claim(
                                &format!("R{run}"),
                                &Attempts::default(),
                                &worker.to_string(),
                            );
                            claim.unwrap().is_some()
                        })
                        .count()
                })
            })
            .collect();
        workers.into_iter().map(|w| w.join().unwrap()).sum()
    });
    assert_eq!(claimed, 40);
    Ok(())
}

#[test]
fn names_with_dots_and_foreign_files_are_understood() {
    assert_eq!(split("SRR1.12.done.json"), Some(("SRR1", 12, "done.json")));
    assert_eq!(split("a.b.3.retry"), Some(("a.b", 3, "retry")));
    for name in ["notes.txt", "SRR1.json", "SRR1.x.done.json"] {
        assert_eq!(split(name), None, "{name}");
    }
}
