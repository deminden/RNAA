//! Bounded metadata retries; invalid complete reports remain hard failures.
use super::*;
use std::time::{Duration, Instant};

fn retryable(error: &anyhow::Error) -> bool {
    if let Some(error) = error.downcast_ref::<serde_json::Error>() {
        return error.is_eof();
    }
    if let Some(status) = error.downcast_ref::<RemoteStatus>() {
        return status.0 == 429 || status.0 >= 500;
    }
    error
        .chain()
        .find_map(|cause| cause.downcast_ref::<reqwest::Error>())
        .is_some_and(|error| {
            error
                .status()
                .is_none_or(|status| status.is_server_error() || status.as_u16() == 429)
        })
}

/// Pauses between attempts after a transient failure.
const TRANSIENT_WAITS: [Duration; 4] = if cfg!(test) {
    [Duration::from_millis(250), SHORT, SHORT, SHORT]
} else {
    [
        Duration::from_millis(250),
        Duration::from_secs(1),
        Duration::from_secs(4),
        Duration::from_secs(10),
    ]
};
/// Pauses while ENA returns no rows for a run. NCBI is asked whether the run
/// exists after the first group, so a mistyped accession fails within seconds.
const EMPTY_WAITS: [[Duration; 3]; 2] = if cfg!(test) {
    [[SHORT; 3]; 2]
} else {
    [
        [
            Duration::from_secs(2),
            Duration::from_secs(5),
            Duration::from_secs(8),
        ],
        [
            Duration::from_secs(20),
            Duration::from_secs(40),
            Duration::from_secs(60),
        ],
    ]
};
const SHORT: Duration = Duration::from_millis(5);

/// Resolve one input with ENA. ENA sometimes returns no rows for a run that it
/// does have. Wait for it, then use NCBI's description of the run.
pub(super) fn resolve(
    input: &InputRecord,
    mut fetch: impl FnMut() -> Result<String>,
    mut fetch_ncbi: impl FnMut() -> Result<String>,
    fence: &Fence<'_>,
) -> Result<Vec<RunRecord>> {
    let id = &input.input_id;
    let mut ask_ena = || {
        operation(
            &format!("ENA {id}"),
            || {
                let body = fetch()?;
                // Some empty answers have no body at all instead of an empty list.
                if body.trim().is_empty() {
                    return Ok(Vec::new());
                }
                EnaResolver::parse_report_rows_fenced(&body, &input.project_id, fence)
            },
            fence,
        )
    };
    let rows = ask_ena()?;
    if !rows.is_empty() {
        return Ok(rows);
    }
    if input.input_type != InputType::Run {
        return Err(Condition::InvalidInput.with_message(format_args!(
            "ENA returned no runs for {id}; check the accession, or retry later if it is correct"
        )));
    }
    let mut from_ncbi = None;
    for waits in EMPTY_WAITS {
        for wait in waits {
            tracing::warn!(run = %id, "ENA returned no rows; asking again in {} s", wait.as_secs());
            pause(wait, fence)?;
            let rows = ask_ena()?;
            if !rows.is_empty() {
                return Ok(rows);
            }
        }
        if from_ncbi.is_none() {
            from_ncbi = operation(&format!("NCBI {id}"), &mut fetch_ncbi, fence)
                .and_then(|body| runinfo::parse(&body, &input.project_id, id))
                .with_context(|| {
                    format!("ENA returned no rows for {id}, and NCBI could not be asked")
                })?;
            if from_ncbi.is_none() {
                return Err(Condition::InvalidInput
                    .with_message(format_args!("neither ENA nor NCBI has a public run {id}")));
            }
        }
    }
    tracing::warn!(run = %id, "ENA still returns no rows; using NCBI's description of the run");
    Ok(from_ncbi.into_iter().collect())
}

pub(super) fn pause(wait: Duration, fence: &Fence<'_>) -> Result<()> {
    let until = Instant::now() + wait;
    while Instant::now() < until {
        fence.poll()?;
        std::thread::sleep(
            Duration::from_millis(50).min(until.saturating_duration_since(Instant::now())),
        );
    }
    Ok(())
}

#[derive(Debug)]
pub(super) struct RemoteStatus(pub u16);
impl std::fmt::Display for RemoteStatus {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "archive metadata service returned status {}", self.0)
    }
}
impl std::error::Error for RemoteStatus {}

pub(super) fn operation<T>(
    label: &str,
    mut request: impl FnMut() -> Result<T>,
    fence: &Fence<'_>,
) -> Result<T> {
    let mut waits = TRANSIENT_WAITS.into_iter();
    loop {
        fence.poll()?;
        match request() {
            Ok(value) => {
                fence.poll()?;
                return Ok(value);
            }
            Err(error) => {
                let Some(wait) = waits.next().filter(|_| retryable(&error)) else {
                    return Err(error);
                };
                fence.poll()?;
                tracing::warn!(source=%label, %error, "transient metadata response; retrying request");
                pause(wait, fence)?;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::OnceLock;

    fn input() -> InputRecord {
        InputRecord {
            project_id: "project".into(),
            input_id: "SRR1".into(),
            input_type: InputType::Run,
            added_at: "qualification".into(),
        }
    }
    const ROW: &str =
        r#"[{"run_accession":"SRR1","study_accession":"SRP1","library_layout":"SINGLE"}]"#;

    fn no_ncbi() -> Result<String> {
        bail!("NCBI must not be asked")
    }

    #[test]
    fn empty_answers_for_a_known_run_wait_for_ena_and_then_use_ncbi() -> Result<()> {
        const NCBI: &str = "Run,SRAStudy,LibraryLayout\nSRR1,SRP1,PAIRED\n";
        // The number of empty ENA answers before a complete one.
        for (empty, asked_ncbi, layout) in [
            (1, 0, LibraryLayout::Single),
            (5, 1, LibraryLayout::Single),
            (usize::MAX, 1, LibraryLayout::Paired),
        ] {
            for body in ["[]", "", "[\n\n]\n"] {
                let (mut ena, mut ncbi) = (0, 0);
                let rows = resolve(
                    &input(),
                    || {
                        ena += 1;
                        Ok(if ena <= empty { body } else { ROW }.into())
                    },
                    || {
                        ncbi += 1;
                        Ok(NCBI.into())
                    },
                    &Fence::never(),
                )?;
                assert_eq!(rows.len(), 1);
                assert_eq!((ncbi, rows[0].library_layout), (asked_ncbi, layout));
            }
        }
        Ok(())
    }

    #[test]
    fn unknown_accessions_fail_with_the_sources_that_were_asked() {
        let error = resolve(
            &input(),
            || Ok("[]".into()),
            || Ok("\n".into()),
            &Fence::never(),
        )
        .unwrap_err();
        assert_eq!(
            error.to_string(),
            "neither ENA nor NCBI has a public run SRR1"
        );
        let study = InputRecord {
            input_id: "SRP1".into(),
            input_type: InputType::Study,
            ..input()
        };
        let mut calls = 0;
        let error = resolve(
            &study,
            || {
                calls += 1;
                Ok("[]".into())
            },
            no_ncbi,
            &Fence::never(),
        )
        .unwrap_err();
        assert_eq!(calls, 1);
        assert!(error.to_string().contains("SRP1"));
    }

    #[test]
    fn truncated_reports_retry_before_returning_complete_valid_metadata() -> Result<()> {
        let mut calls = 0;
        let rows = resolve(
            &input(),
            || {
                calls += 1;
                Ok(if calls == 1 { "[\n".into() } else { ROW.into() })
            },
            no_ncbi,
            &Fence::never(),
        )?;
        assert_eq!(calls, 2);
        assert_eq!(rows.len(), 1);
        assert_eq!(rows[0].run_accession, "SRR1");
        Ok(())
    }
    #[test]
    fn exhausted_truncation_is_bounded_and_permanent_reports_do_not_retry() {
        for (body, attempts) in [("[\n", 5), ("not JSON", 1), (r#"[{"run_accession":4}]"#, 1)] {
            let mut calls = 0;
            assert!(
                resolve(
                    &input(),
                    || {
                        calls += 1;
                        Ok(body.into())
                    },
                    no_ncbi,
                    &Fence::never()
                )
                .is_err()
            );
            assert_eq!(calls, attempts, "{body}");
        }
    }
    #[test]
    fn cancellation_after_response_or_during_backoff_prevents_another_fetch() {
        for after_response in [false, true] {
            let cancel_at = OnceLock::new();
            let probe = || {
                if cancel_at.get().is_some_and(|at| Instant::now() >= *at) {
                    return Err(Condition::Cancelled.into());
                }
                Ok(())
            };
            let delay = if after_response {
                Duration::ZERO
            } else {
                Duration::from_millis(75)
            };
            let mut calls = 0;
            let error = resolve(
                &input(),
                || {
                    calls += 1;
                    cancel_at.set(Instant::now() + delay).unwrap();
                    Ok("[\n".into())
                },
                no_ncbi,
                &Fence::with_interval(&probe, Duration::ZERO),
            )
            .unwrap_err();
            assert_eq!(
                rnaa_storage::error::condition(&error),
                Some(Condition::Cancelled),
            );
            assert_eq!(calls, 1);
        }
    }

    #[test]
    fn server_failures_and_rate_limits_retry_but_client_errors_do_not() -> Result<()> {
        use crate::test_http::{accept, respond, serve};
        use std::io::Write;
        for (status, expected) in [(503, 2), (429, 2), (404, 1)] {
            let (url, server) = serve("/metadata", move |listener| {
                for call in 0..expected {
                    let (mut stream, _) = accept(&listener, 5);
                    let code = if call == 0 { status } else { 200 };
                    let body = r#"[{"run_accession":"SRR1","study_accession":"SRP1","library_layout":"SINGLE"}]"#;
                    respond(
                        &mut stream,
                        &format!("{code} Test"),
                        &format!("Content-Length: {}\r\n", body.len()),
                    );
                    stream.write_all(body.as_bytes()).unwrap();
                }
            })?;
            let client = crate::http::client()?
                .timeout(Duration::from_secs(5))
                .build()?;
            let mut calls = 0;
            let result = resolve(
                &input(),
                || {
                    calls += 1;
                    Ok(client.get(&url).send()?.error_for_status()?.text()?)
                },
                no_ncbi,
                &Fence::never(),
            );
            server.join().unwrap();
            assert_eq!(calls, expected);
            assert_eq!(result.is_ok(), status != 404);
        }
        Ok(())
    }
}
