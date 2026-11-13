//! Real HTTP transport for retries, bounded reads and cancellation.
use super::*;
use std::{
    io::{BufRead, BufReader, Write},
    net::TcpListener,
    thread,
    time::{Duration, Instant},
};
struct Reply {
    status: u16,
    body: Vec<u8>,
    length: Option<usize>,
}
impl Reply {
    fn json(status: u16, value: &Value) -> Self {
        let body = serde_json::to_vec(value).unwrap();
        Self {
            status,
            length: Some(body.len()),
            body,
        }
    }
}
fn server(replies: Vec<Reply>) -> Result<(String, thread::JoinHandle<()>)> {
    let listener = TcpListener::bind("127.0.0.1:0")?;
    listener.set_nonblocking(true)?;
    let endpoint = format!("http://{}/retrieve", listener.local_addr()?);
    let worker = thread::spawn(move || {
        for reply in replies {
            let start = Instant::now();
            let mut stream = loop {
                match listener.accept() {
                    Ok((stream, _)) => break stream,
                    Err(error) if error.kind() == std::io::ErrorKind::WouldBlock => {
                        assert!(start.elapsed() < Duration::from_secs(5));
                        thread::sleep(Duration::from_millis(5));
                    }
                    Err(error) => panic!("{error}"),
                }
            };
            stream.set_nonblocking(false).unwrap();
            stream
                .set_read_timeout(Some(Duration::from_secs(5)))
                .unwrap();
            let mut reader = BufReader::new(&stream);
            let mut first = String::new();
            reader.read_line(&mut first).unwrap();
            let target = first.split_whitespace().nth(1).unwrap();
            let url = reqwest::Url::parse(&format!("http://localhost{target}")).unwrap();
            let query = url.query_pairs().collect::<BTreeMap<_, _>>();
            assert_eq!(query.get("acc").map(|v| v.as_ref()), Some("SRR1"));
            assert_eq!(query.get("capability").map(|v| v.as_ref()), Some("zqa:r"));
            assert!(!query.contains_key("accept-charges"));
            loop {
                let mut line = String::new();
                assert!(reader.read_line(&mut line).unwrap() > 0);
                assert!(!line.to_ascii_lowercase().starts_with("authorization:"));
                if line == "\r\n" {
                    break;
                }
            }
            let length = reply
                .length
                .map(|n| format!("Content-Length: {n}\r\n"))
                .unwrap_or_default();
            write!(
                stream,
                "HTTP/1.1 {} Test\r\n{}Connection: close\r\n\r\n",
                reply.status, length
            )
            .unwrap();
            // Correct bounded readers may close before the oversized body ends.
            let _ = stream.write_all(&reply.body);
        }
    });
    Ok((endpoint, worker))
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
        let result = fetch(&Client::new(), "SRR1", &url, &|| Ok(()));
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
        }])?;
        let error = fetch(&Client::new(), "SRR1", &url, &|| Ok(())).unwrap_err();
        worker.join().unwrap();
        assert!(
            format!("{error:#}").contains("exceeds the response limit"),
            "{error:#}"
        );
    }
    Ok(())
}

#[test]
fn cancellation_during_response_reads_prevents_descriptor_use_or_retry() -> Result<()> {
    let (url, worker) = server(vec![Reply::json(200, &descriptor())])?;
    let calls = Cell::new(0);
    let result = fetch(&Client::new(), "SRR1", &url, &|| {
        calls.set(calls.get() + 1);
        if calls.get() >= 3 {
            bail!("cancelled descriptor read");
        }
        Ok(())
    });
    worker.join().unwrap();
    assert!(format!("{:#}", result.unwrap_err()).contains("cancelled descriptor read"));
    Ok(())
}
