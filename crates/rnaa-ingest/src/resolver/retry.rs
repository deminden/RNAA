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

pub(super) fn resolve(
    input: &InputRecord,
    mut fetch: impl FnMut() -> Result<String>,
    fence: &Fence<'_>,
) -> Result<Vec<RunRecord>> {
    operation(
        &format!("ENA {}", input.input_id),
        || {
            let body = fetch()?;
            let rows = EnaResolver::parse_report_rows_fenced(&body, &input.project_id, fence)?;
            if rows.is_empty() {
                bail!("ENA returned no runs for {}", input.input_id);
            }
            Ok(rows)
        },
        fence,
    )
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
    for attempt in 0..3 {
        fence.poll()?;
        match request() {
            Ok(value) => {
                fence.poll()?;
                return Ok(value);
            }
            Err(error) if attempt < 2 && retryable(&error) => {
                fence.poll()?;
                tracing::warn!(source=%label, attempt=attempt+1, %error,
                               "transient metadata response; retrying request");
                let until = Instant::now() + Duration::from_millis(250 * (1 << attempt));
                while Instant::now() < until {
                    fence.poll()?;
                    std::thread::sleep(
                        Duration::from_millis(50)
                            .min(until.saturating_duration_since(Instant::now())),
                    );
                }
            }
            Err(error) => return Err(error),
        }
    }
    unreachable!("final attempt always returns")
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
    #[test]
    fn truncated_reports_retry_before_returning_complete_valid_metadata() -> Result<()> {
        let mut calls = 0;
        let rows = resolve(
            &input(),
            || {
                calls += 1;
                Ok(if calls == 1 {
                    "[\n".into()
                } else {
                    r#"[{"run_accession":"SRR1","study_accession":"SRP1","library_layout":"SINGLE"}]"#.into()
                })
            },
            &Fence::never(),
        )?;
        assert_eq!(calls, 2);
        assert_eq!(rows.len(), 1);
        assert_eq!(rows[0].run_accession, "SRR1");
        Ok(())
    }
    #[test]
    fn exhausted_truncation_is_bounded_and_permanent_reports_do_not_retry() {
        for (body, attempts) in [
            ("[\n", 3),
            ("not JSON", 1),
            ("[]", 1),
            (r#"[{"run_accession":4}]"#, 1),
        ] {
            let mut calls = 0;
            assert!(
                resolve(
                    &input(),
                    || {
                        calls += 1;
                        Ok(body.into())
                    },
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
            let client = Client::builder().timeout(Duration::from_secs(5)).build()?;
            let mut calls = 0;
            let result = resolve(
                &input(),
                || {
                    calls += 1;
                    Ok(client.get(&url).send()?.error_for_status()?.text()?)
                },
                &Fence::never(),
            );
            server.join().unwrap();
            assert_eq!(calls, expected);
            assert_eq!(result.is_ok(), status != 404);
        }
        Ok(())
    }
}
