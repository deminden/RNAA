//! Blocking loopback origin shared by the download and recovery fixtures.
use std::path::Path;
use std::{
    io::{self, BufRead, BufReader, Read, Write},
    net::{SocketAddr, TcpListener, TcpStream},
    sync::{
        Arc, Mutex, MutexGuard,
        atomic::{AtomicBool, Ordering},
        mpsc::{Receiver, Sender},
    },
    thread::{self, JoinHandle},
    time::Duration,
};

#[derive(Debug, PartialEq, Eq)]
pub enum RequestProgress {
    Accepted,
    RequestLine,
}

pub(super) struct Request {
    pub line: String,
    pub if_none_match: Option<String>,
}

pub fn response_headers(status: u16, length: usize, etag: Option<&str>) -> String {
    let reason = match status {
        200 => "OK",
        304 => "Not Modified",
        405 => "Method Not Allowed",
        503 => "Unavailable",
        _ => "Not Found",
    };
    let mut headers =
        format!("HTTP/1.1 {status} {reason}\r\nContent-Length: {length}\r\nConnection: close\r\n");
    if let Some(etag) = etag {
        headers.push_str(&format!("ETag: {etag}\r\n"));
    }
    headers.push_str("\r\n");
    headers
}

fn read_request(
    stream: &mut TcpStream,
    progress: Option<&Sender<RequestProgress>>,
) -> io::Result<Option<Request>> {
    let notify = |stage| {
        if let Some(progress) = progress {
            let _ = progress.send(stage);
        }
    };
    stream.set_read_timeout(Some(Duration::from_secs(10)))?;
    notify(RequestProgress::Accepted);
    let mut reader = BufReader::new(stream);
    let mut request_line = String::new();
    if reader.read_line(&mut request_line)? == 0 || !request_line.ends_with("\r\n") {
        return Ok(None);
    }
    notify(RequestProgress::RequestLine);
    let mut if_none_match = None;
    let mut line = String::new();
    loop {
        line.clear();
        match reader.read_line(&mut line)? {
            0 => return Ok(None),
            _ if line == "\r\n" => break,
            _ => {}
        }
        if let Some((name, value)) = line.split_once(':')
            && name.eq_ignore_ascii_case("if-none-match")
        {
            if_none_match = Some(value.trim().to_owned());
        }
    }
    Ok(Some(Request {
        line: request_line.trim_end().to_owned(),
        if_none_match,
    }))
}

pub fn serve_once(
    respond: impl FnOnce(TcpStream, String) + Send + 'static,
) -> (String, JoinHandle<()>) {
    let listener = TcpListener::bind("127.0.0.1:0").unwrap();
    let base = format!("http://{}", listener.local_addr().unwrap());
    let worker = thread::spawn(move || {
        let mut stream = rnaa_storage::test_io::accept_tcp(&listener, Duration::from_secs(15))
            .expect("download test request");
        let request = read_request(&mut stream, None)
            .expect("read the test request")
            .expect("complete request headers");
        respond(stream, request.line);
    });
    (base, worker)
}

pub fn assert_complete_request(
    url: &str,
    path: &str,
    progress: Receiver<RequestProgress>,
    count: impl Fn() -> usize,
    body: &[u8],
) {
    let address = url
        .strip_prefix("http://")
        .unwrap()
        .split('/')
        .next()
        .unwrap();
    let mut stream = TcpStream::connect(address).unwrap();
    stream
        .set_read_timeout(Some(Duration::from_secs(2)))
        .unwrap();
    let stage = || progress.recv_timeout(Duration::from_secs(5)).unwrap();
    assert_eq!(stage(), RequestProgress::Accepted);
    assert_eq!(count(), 0);
    write!(stream, "GET {path} HTTP/1.1\r\n").unwrap();
    assert_eq!(stage(), RequestProgress::RequestLine);
    assert_eq!(count(), 0);
    stream
        .write_all(b"Host: localhost\r\nConnection: close\r\n\r\n")
        .unwrap();
    let mut response = Vec::new();
    stream.read_to_end(&mut response).unwrap();
    assert!(response.starts_with(b"HTTP/1.1 200 OK\r\n"));
    assert!(response.ends_with(body));
    assert_eq!(count(), 1);
}

pub(super) struct OriginListener {
    pub address: SocketAddr,
    requests: Arc<Mutex<Vec<String>>>,
    stop: Arc<AtomicBool>,
    worker: Option<JoinHandle<()>>,
}

impl OriginListener {
    pub fn start(
        progress: Option<Sender<RequestProgress>>,
        mut respond: impl FnMut(TcpStream, Request) + Send + 'static,
    ) -> Self {
        let listener = TcpListener::bind("127.0.0.1:0").unwrap();
        let address = listener.local_addr().unwrap();
        let stop = Arc::new(AtomicBool::new(false));
        let stopped = Arc::clone(&stop);
        let requests = Arc::new(Mutex::new(Vec::new()));
        let log = requests.clone();
        let worker = thread::spawn(move || {
            loop {
                let (mut stream, _) = listener.accept().expect("accept fixture connection");
                if stopped.load(Ordering::SeqCst) {
                    return;
                }
                if let Ok(Some(request)) = read_request(&mut stream, progress.as_ref()) {
                    log.lock().unwrap().push(request.line.clone());
                    respond(stream, request);
                }
            }
        });
        Self {
            address,
            requests,
            stop,
            worker: Some(worker),
        }
    }

    pub fn requests(&self) -> MutexGuard<'_, Vec<String>> {
        self.requests.lock().unwrap()
    }

    pub fn count(&self, method: &str) -> usize {
        let prefix = format!("{method} ");
        self.requests()
            .iter()
            .filter(|line| line.starts_with(&prefix))
            .count()
    }
}

pub fn publisher_md5(root: &Path, body: &[u8]) -> String {
    let mut file = tempfile::NamedTempFile::new_in(root).unwrap();
    file.write_all(body).unwrap();
    rnaa_storage::util::file_checksum::<rnaa_storage::util::Md5>(file.path()).unwrap()
}

impl Drop for OriginListener {
    fn drop(&mut self) {
        self.stop.store(true, Ordering::SeqCst);
        // Wake the blocked accept even when no client is sending requests.
        let _ = TcpStream::connect(self.address);
        self.worker.take().unwrap().join().unwrap();
    }
}
