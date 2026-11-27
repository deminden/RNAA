//! Real HTTP transport for retries, bounded reads and cancellation.
use super::*;
use crate::test_http::{accept, respond, serve};
use std::{io::Write, sync::Arc, thread::JoinHandle, time::Duration};
struct Reply {
    status: u16,
    body: Vec<u8>,
    length: Option<usize>,
    cancel_on_reply: Option<Arc<AtomicBool>>,
}
impl Reply {
    fn json(status: u16, value: &Value) -> Self {
        let body = serde_json::to_vec(value).unwrap();
        Self {
            status,
            length: Some(body.len()),
            body,
            cancel_on_reply: None,
        }
    }
}
fn server(replies: Vec<Reply>) -> Result<(String, JoinHandle<()>)> {
    Ok(serve("/retrieve", move |listener| {
        for reply in replies {
            let (mut stream, request) = accept(&listener, 5);
            let mut lines = request.lines();
            let target = lines.next().unwrap().split_whitespace().nth(1).unwrap();
            let url = reqwest::Url::parse(&format!("http://localhost{target}")).unwrap();
            let query = url.query_pairs().collect::<BTreeMap<_, _>>();
            assert_eq!(query.get("acc").map(|v| v.as_ref()), Some("SRR1"));
            assert_eq!(query.get("capability").map(|v| v.as_ref()), Some("zqa:r"));
            assert!(!query.contains_key("accept-charges"));
            for line in lines {
                assert!(!line.to_ascii_lowercase().starts_with("authorization:"));
            }
            let length = reply
                .length
                .map(|n| format!("Content-Length: {n}\r\n"))
                .unwrap_or_default();
            if let Some(cancelled) = reply.cancel_on_reply {
                cancelled.store(true, Ordering::Relaxed);
            }
            respond(&mut stream, &format!("{} Test", reply.status), &length);
            // Correct bounded readers may close before the oversized body ends.
            let _ = stream.write_all(&reply.body);
        }
    })?)
}

#[test]
fn transient_http_body_status_and_truncation_retry_to_a_verified_descriptor() -> Result<()> {
    for case in [
        "http503",
        "http429",
        "body500",
        "json-truncated",
        "transport-truncated",
    ] {
        let mut bad = Reply::json(200, &descriptor());
        match case {
            "http503" => bad.status = 503,
            "http429" => bad.status = 429,
            "body500" => {
                let mut value = descriptor();
                value["result"][0]["status"] = json!(500);
                bad = Reply::json(200, &value);
            }
            "json-truncated" => {
                bad.body.truncate(bad.body.len() - 3);
                bad.length = Some(bad.body.len());
            }
            "transport-truncated" => bad.length = Some(bad.body.len() + 10),
            _ => unreachable!(),
        }
        let (url, worker) = server(vec![bad, Reply::json(200, &descriptor())])?;
        let result = fetch(&Client::new(), "SRR1", &url, &Fence::never());
        worker.join().unwrap();
        assert_eq!(result?.unwrap().bytes, Some(123), "{case}");
    }
    Ok(())
}

#[test]
fn both_declared_and_streamed_oversized_descriptors_stop_at_the_response_bound() -> Result<()> {
    for declared in [false, true] {
        let (url, worker) = server(vec![Reply {
            status: 200,
            body: if declared {
                vec![]
            } else {
                vec![b'x'; MAX_BODY + 1]
            },
            length: declared.then_some(MAX_BODY + 1),
            cancel_on_reply: None,
        }])?;
        let error = fetch(&Client::new(), "SRR1", &url, &Fence::never()).unwrap_err();
        worker.join().unwrap();
        assert_eq!(condition(&error), Some(Condition::ResourceRefused));
    }
    Ok(())
}

#[test]
fn cancellation_when_response_arrives_prevents_descriptor_use_or_retry() -> Result<()> {
    let cancelled = Arc::new(AtomicBool::new(false));
    let mut reply = Reply::json(200, &descriptor());
    reply.cancel_on_reply = Some(cancelled.clone());
    let (url, worker) = server(vec![reply])?;
    let probe = || {
        if cancelled.load(Ordering::Relaxed) {
            return Err(Condition::Cancelled.into());
        }
        Ok(())
    };
    let fence = Fence::with_interval(&probe, Duration::ZERO);
    let result = fetch(&Client::new(), "SRR1", &url, &fence);
    worker.join().unwrap();
    assert_eq!(condition(&result.unwrap_err()), Some(Condition::Cancelled));
    Ok(())
}
