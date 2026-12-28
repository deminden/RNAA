//! Transfers divided over several connections.
use super::*;
use crate::http_transfer::blocks::Split;
use std::{collections::BTreeSet, sync::Mutex};

const SPLIT: Split = Split {
    block: 100_000,
    minimum: 1,
    probe: Duration::from_secs(3),
};

#[derive(Clone, Copy, PartialEq, Eq)]
enum Behaviour {
    Ranges,
    /// Always send the complete file.
    NoRanges,
    /// Close the connection halfway through the first answer for each block.
    CutsOnce,
    /// Return another entity tag for blocks.
    Changes,
    /// Leave other connections waiting until the current one is finished.
    OneAtATime,
}

struct RangeServer {
    url: String,
    ranges: Arc<Mutex<Vec<(usize, usize)>>>,
    stop: Arc<AtomicBool>,
    thread: Option<thread::JoinHandle<()>>,
}

impl Drop for RangeServer {
    fn drop(&mut self) {
        self.stop.store(true, Ordering::SeqCst);
        if let Some(thread) = self.thread.take() {
            let _ = thread.join();
        }
    }
}

fn range_server(body: Vec<u8>, behaviour: Behaviour) -> RangeServer {
    let ranges = Arc::new(Mutex::new(Vec::new()));
    let stop = Arc::new(AtomicBool::new(false));
    let (seen, stopping) = (Arc::clone(&ranges), Arc::clone(&stop));
    let cut = Arc::new(Mutex::new(BTreeSet::new()));
    let body = Arc::new(body);
    let (url, thread) = serve("/file", move |listener| {
        listener.set_nonblocking(true).unwrap();
        let mut clients = Vec::new();
        while !stopping.load(Ordering::SeqCst) {
            let Ok((mut stream, _)) = listener.accept() else {
                thread::sleep(Duration::from_millis(1));
                continue;
            };
            stream.set_nonblocking(false).unwrap();
            let (body, seen, cut) = (Arc::clone(&body), Arc::clone(&seen), Arc::clone(&cut));
            let mut client = move || {
                let request = crate::test_http::read_request(&mut stream).to_ascii_lowercase();
                let range = request
                    .lines()
                    .find_map(|line| line.strip_prefix("range: bytes="))
                    .and_then(|range| range.trim().split_once('-'))
                    .map(|(start, end)| {
                        (
                            start.parse::<usize>().unwrap(),
                            end.parse().map_or(body.len(), |end: usize| end + 1),
                        )
                    });
                let Some((start, end)) = range.filter(|_| behaviour != Behaviour::NoRanges) else {
                    respond(
                        &mut stream,
                        "200 OK",
                        &format!("Content-Length: {}\r\nETag: \"v1\"\r\n", body.len()),
                    );
                    let _ = stream.write_all(&body[..SPLIT.block as usize]);
                    if behaviour != Behaviour::OneAtATime {
                        thread::sleep(Duration::from_millis(100));
                    }
                    let _ = stream.write_all(&body[SPLIT.block as usize..]);
                    return;
                };
                seen.lock().unwrap().push((start, end));
                let mut headers = range_headers(start, end - start, body.len());
                if behaviour == Behaviour::Changes {
                    headers = headers.replace("v1", "v2");
                }
                respond(&mut stream, "206 Partial Content", &headers);
                let mut end = end;
                if behaviour == Behaviour::CutsOnce && cut.lock().unwrap().insert(end) {
                    end = start + (end - start) / 2;
                }
                let _ = stream.write_all(&body[start..end]);
            };
            if behaviour == Behaviour::OneAtATime {
                client();
            } else {
                clients.push(thread::spawn(client));
            }
        }
        for client in clients {
            client.join().unwrap();
        }
    })
    .unwrap();
    RangeServer {
        url,
        ranges,
        stop,
        thread: Some(thread),
    }
}

fn body() -> Vec<u8> {
    (0..1_234_567_u32)
        .map(|n| (n.wrapping_mul(2_654_435_761) >> 24) as u8)
        .collect()
}

fn fetch(url: &str, part: &Path, parts: usize, fence: &Fence<'_>) -> Result<CompletedTransfer> {
    let config = DownloadConfig { parts, ..config() };
    let target = Target {
        split: SPLIT,
        ..Target::new(url, part, None, None)
    };
    download_with_test_pool(target, &config, fence)
}

#[test]
fn several_connections_write_the_same_file_as_one() -> Result<()> {
    let expected = body();
    for behaviour in [Behaviour::Ranges, Behaviour::CutsOnce] {
        let server = range_server(expected.clone(), behaviour);
        let root = tempfile::tempdir()?;
        let single = fetch(&server.url, &root.path().join("single"), 1, &Fence::never())?;
        assert!(server.ranges.lock().unwrap().is_empty());
        let part = root.path().join("several");
        let several = fetch(&server.url, &part, 4, &Fence::never())?;
        assert_eq!(fs::read(&part)?, expected);
        assert_eq!(
            several.receipt().prefix_sha256,
            single.receipt().prefix_sha256
        );
        let ranges = server.ranges.lock().unwrap();
        assert!(ranges.len() >= 10, "{ranges:?}");
        assert!(ranges.iter().all(|(start, end)| end - start <= 100_000));
    }
    Ok(())
}

#[test]
fn a_server_without_ranges_is_read_over_its_first_connection() -> Result<()> {
    let server = range_server(body(), Behaviour::NoRanges);
    let root = tempfile::tempdir()?;
    let part = root.path().join("part");
    fetch(&server.url, &part, 4, &Fence::never())?;
    assert_eq!(fs::read(&part)?, body());
    Ok(())
}

#[test]
fn a_server_that_serves_one_connection_at_a_time_does_not_stall() -> Result<()> {
    // More than the socket buffers hold, so the server waits for its reader.
    let expected = body().repeat(24);
    let server = range_server(expected.clone(), Behaviour::OneAtATime);
    let root = tempfile::tempdir()?;
    let part = root.path().join("part");
    let config = DownloadConfig {
        parts: 4,
        read_timeout_seconds: 60,
        max_transfer_seconds: 20,
        ..config()
    };
    let target = Target {
        split: SPLIT,
        ..Target::new(&server.url, &part, None, None)
    };
    download_with_test_pool(target, &config, &Fence::never())?;
    assert_eq!(fs::read(&part)?, expected);
    Ok(())
}

#[test]
fn blocks_of_another_version_are_never_written() -> Result<()> {
    let server = range_server(body(), Behaviour::Changes);
    let root = tempfile::tempdir()?;
    let part = root.path().join("part");
    // Every block fails its version check, so the first response continues.
    fetch(&server.url, &part, 4, &Fence::never())?;
    assert_eq!(fs::read(&part)?, body());
    Ok(())
}

#[test]
fn an_interrupted_transfer_resumes_after_its_written_prefix() -> Result<()> {
    let expected = body();
    let server = range_server(expected.clone(), Behaviour::Ranges);
    let root = tempfile::tempdir()?;
    let part = root.path().join("part");
    prefix(
        &server.url,
        &part,
        &expected[..345_678],
        expected.len() as u64,
        Some("\"v1\""),
    );
    let config = DownloadConfig {
        parts: 4,
        ..config()
    };
    let target = Target {
        split: SPLIT,
        ..Target::new(&server.url, &part, None, Some(expected.len() as u64))
    };
    let resumed = download_with_test_pool(target, &config, &Fence::never())?;
    assert_eq!(fs::read(&part)?, expected);
    assert_eq!(
        resumed.receipt().prefix_sha256,
        hex::encode(Sha256::digest(&expected))
    );
    let ranges = server.ranges.lock().unwrap();
    assert!(
        ranges.iter().all(|(start, _)| *start >= 345_678),
        "{ranges:?}"
    );
    Ok(())
}

#[test]
fn cancellation_stops_every_connection() -> Result<()> {
    let server = range_server(body(), Behaviour::Ranges);
    let root = tempfile::tempdir()?;
    let part = root.path().join("part");
    let calls = AtomicUsize::new(0);
    let probe = || {
        if calls.fetch_add(1, Ordering::SeqCst) > 20 {
            return Err(Condition::Cancelled.into());
        }
        Ok(())
    };
    let fence = Fence::with_interval(&probe, Duration::ZERO);
    let error = fetch(&server.url, &part, 4, &fence).unwrap_err();
    assert_eq!(condition(&error), Some(Condition::Cancelled));
    Ok(())
}

#[test]
fn ena_files_with_an_md5_alternate_between_https_and_http() {
    let config = config();
    let ena = "https://ftp.sra.ebi.ac.uk/vol1/a.fastq.gz";
    let part = Path::new("part");
    let checked = Target::new(ena, part, Some("0"), None);
    let mut route = Route::new(&checked, &config);
    route.plain_http = false;
    assert_eq!(route.url(&checked), ena);
    route.after_failure(&checked);
    assert_eq!(route.url(&checked), ena.replace("https", "http"));
    assert_eq!(route.parts, config.parts / 2);
    route.after_failure(&checked);
    assert_eq!(route.url(&checked), ena);
    for target in [
        Target::new(ena, part, None, None),
        Target::new("https://example.org/a.sra", part, Some("0"), None),
    ] {
        let mut route = Route::new(&target, &config);
        route.after_failure(&target);
        assert_eq!(route.url(&target), target.url);
    }
}

/// A server that sends each response slowly, and counts the open ones.
struct SlowServer {
    server: RangeServer,
    open: Arc<AtomicUsize>,
    most: Arc<AtomicUsize>,
}

/// What limits the speed of a [`SlowServer`].
#[derive(Clone, Copy, PartialEq, Eq)]
enum Limit {
    /// Each connection gets 1 MB/s.
    Connection,
    /// All connections together get 4 MB/s.
    Client,
    /// Each connection gets 1 MB/s, and more than four are refused.
    Refuses,
}

fn slow_server(body: Vec<u8>, limit: Limit) -> SlowServer {
    const PIECE: usize = 10_000;
    let open = Arc::new(AtomicUsize::new(0));
    let most = Arc::new(AtomicUsize::new(0));
    let stop = Arc::new(AtomicBool::new(false));
    let turn = Arc::new(Mutex::new(Instant::now()));
    let (count, highest, stopping) = (Arc::clone(&open), Arc::clone(&most), Arc::clone(&stop));
    let body = Arc::new(body);
    let (url, thread) = serve("/file", move |listener| {
        listener.set_nonblocking(true).unwrap();
        let mut clients = Vec::new();
        while !stopping.load(Ordering::SeqCst) {
            let Ok((mut stream, _)) = listener.accept() else {
                thread::sleep(Duration::from_millis(1));
                continue;
            };
            stream.set_nonblocking(false).unwrap();
            let (body, count, highest) = (body.clone(), count.clone(), highest.clone());
            let turn = turn.clone();
            clients.push(thread::spawn(move || {
                let request = crate::test_http::read_request(&mut stream).to_ascii_lowercase();
                let now = count.fetch_add(1, Ordering::SeqCst) + 1;
                highest.fetch_max(now, Ordering::SeqCst);
                let range = request
                    .lines()
                    .find_map(|line| line.strip_prefix("range: bytes="))
                    .and_then(|range| range.trim().split_once('-'));
                let (start, end) = range.map_or((0, body.len()), |(start, end)| {
                    let end = end.parse().map_or(body.len(), |end: usize| end + 1);
                    (start.parse().unwrap(), end)
                });
                if limit == Limit::Refuses && now > 4 {
                    let status = ["503 Slow Down", "403 Forbidden"][now % 2];
                    respond(&mut stream, status, "Content-Length: 0\r\n");
                } else {
                    let headers = range_headers(start, end - start, body.len());
                    if range.is_some() {
                        respond(&mut stream, "206 Partial Content", &headers);
                    } else {
                        let headers = format!("Content-Length: {}\r\nETag: \"v1\"\r\n", body.len());
                        respond(&mut stream, "200 OK", &headers);
                    }
                    let mut due = Instant::now();
                    for piece in body[start..end].chunks(PIECE) {
                        if limit == Limit::Client {
                            let mut turn = turn.lock().unwrap();
                            // A pause between two requests does not lower the total.
                            let earliest = Instant::now() - Duration::from_millis(100);
                            *turn = (*turn).max(earliest) + Duration::from_micros(2500);
                            due = *turn;
                        } else {
                            due += Duration::from_millis(10);
                        }
                        thread::sleep(due.saturating_duration_since(Instant::now()));
                        if stream.write_all(piece).is_err() {
                            break;
                        }
                    }
                }
                count.fetch_sub(1, Ordering::SeqCst);
            }));
        }
        for client in clients {
            client.join().unwrap();
        }
    })
    .unwrap();
    SlowServer {
        server: RangeServer {
            url,
            ranges: Arc::default(),
            stop,
            thread: Some(thread),
        },
        open,
        most,
    }
}

/// Fetch with a budget of 4 files with 2 connections each.
fn fetch_alone(server: &SlowServer, expected: &[u8]) -> Result<Network> {
    let root = tempfile::tempdir()?;
    let part = root.path().join("part");
    let config = DownloadConfig {
        concurrency: 4,
        parts: 2,
        read_timeout_seconds: 60,
        max_transfer_seconds: 60,
        ..config()
    };
    let target = Target {
        split: Split {
            // Long enough that opening a connection for each block does not count.
            block: 400_000,
            minimum: 1,
            probe: Duration::from_millis(400),
        },
        ..Target::new(&server.server.url, &part, None, Some(expected.len() as u64))
    };
    let fetched = download_with_test_pool(target, &config, &Fence::never())?;
    assert_eq!(
        fetched.receipt().prefix_sha256,
        hex::encode(Sha256::digest(expected))
    );
    Ok(fetched.execution.network.unwrap())
}

#[test]
fn one_file_alone_gets_the_connections_of_the_idle_slots() -> Result<()> {
    let expected = body().repeat(20);
    let server = slow_server(expected.clone(), Limit::Connection);
    let network = fetch_alone(&server, &expected)?;
    assert_eq!(network.connections, 8);
    assert_eq!(network.bytes, expected.len() as u64);
    // One connection gets 1 MB/s. The first second uses two and then four.
    assert!(network.megabytes_per_second > 4.0, "{network:?}");
    Ok(())
}

#[test]
fn a_limit_for_the_client_stops_the_growth() -> Result<()> {
    let expected = body().repeat(12);
    let server = slow_server(expected.clone(), Limit::Client);
    let open = Arc::clone(&server.open);
    let network = fetch_alone(&server, &expected)?;
    assert!(network.connections <= 4, "{network:?}");
    // The response that was opened first can stay unread at the start.
    assert!(server.most.load(Ordering::SeqCst) <= 6);
    assert!(open.load(Ordering::SeqCst) <= 3);
    Ok(())
}

#[test]
fn a_server_that_refuses_connections_gets_fewer_and_loses_no_block() -> Result<()> {
    // Long enough for a busy machine to open more than four connections.
    let expected = body().repeat(12);
    let server = slow_server(expected.clone(), Limit::Refuses);
    fetch_alone(&server, &expected)?;
    assert!(server.most.load(Ordering::SeqCst) > 4);
    Ok(())
}
