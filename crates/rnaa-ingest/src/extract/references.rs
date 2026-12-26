//! Reference sequences of archives that store reads as alignments.
//!
//! The decoder asks a resolver for each sequence when it needs it. RNAA answers
//! on a loopback address: it fetches the sequence from NCBI, checks it against
//! the published size and MD5, keeps it for later runs and records it. The
//! decoder itself has no other network address.
use anyhow::{Context, Result, bail};
use md5::{Digest, Md5};
use reqwest::blocking::Client;
use rnaa_storage::error::{Condition, tag};
use serde::{Deserialize, Serialize};
use std::{
    collections::BTreeMap,
    fs::{self, File},
    io::{BufRead, BufReader, Read, Seek, SeekFrom, Write},
    net::{Ipv4Addr, SocketAddr, TcpListener, TcpStream},
    path::{Path, PathBuf},
    sync::{
        Arc, Mutex, MutexGuard,
        atomic::{AtomicBool, Ordering},
    },
    thread::JoinHandle,
    time::Duration,
};

pub(super) const RESOLVER: &str = "https://locate.ncbi.nlm.nih.gov/sdl/2/retrieve";
const MAX_REQUEST: u64 = 64 * 1024;
const MAX_ANSWER: u64 = 1024 * 1024;
const ATTEMPTS: u32 = 5;

/// A sequence that the decoder read, as published by NCBI.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub(super) struct ReferenceSequence {
    accession: String,
    url: String,
    bytes: u64,
    md5: String,
}

/// Whether a KAR archive holds alignments. The table of contents at its start
/// lists the names of its tables.
pub(super) fn is_aligned(archive: &Path) -> Result<bool> {
    const HEADER: usize = 24;
    const LARGEST_CONTENTS: u64 = 64 * 1024 * 1024;
    let mut file = File::open(archive)?;
    let mut header = [0; HEADER];
    if file.read_exact(&mut header).is_err() || !header.starts_with(b"NCBI.sra") {
        return Ok(false);
    }
    let end = u64::from_le_bytes(header[16..].try_into().expect("eight bytes"));
    let mut contents = Vec::new();
    file.take(end.saturating_sub(HEADER as u64).min(LARGEST_CONTENTS))
        .read_to_end(&mut contents)?;
    Ok(memchr::memmem::find(&contents, b"PRIMARY_ALIGNMENT").is_some())
}

/// Serves sequences to one decoder until it is dropped.
pub(super) struct References {
    shared: Arc<Shared>,
    address: SocketAddr,
    server: Option<JoinHandle<()>>,
}

struct Shared {
    client: Client,
    resolver: String,
    cache: PathBuf,
    /// Part of every address, so that other local programs cannot use them.
    token: String,
    base: String,
    state: Mutex<State>,
    stopped: AtomicBool,
}

#[derive(Default)]
struct State {
    served: BTreeMap<String, ReferenceSequence>,
    failure: Option<anyhow::Error>,
}

impl References {
    pub(super) fn start(resolver: &str, cache: &Path) -> Result<Self> {
        fs::create_dir_all(cache)
            .with_context(|| format!("cannot create the reference cache {}", cache.display()))?;
        let listener = TcpListener::bind((Ipv4Addr::LOCALHOST, 0))
            .context("cannot serve reference sequences to the decoder")?;
        listener.set_nonblocking(true)?;
        let address = listener.local_addr()?;
        let token = uuid::Uuid::new_v4().simple().to_string();
        let shared = Arc::new(Shared {
            client: Client::builder()
                .connect_timeout(Duration::from_secs(30))
                .timeout(Duration::from_secs(60))
                .user_agent(concat!("RNAA/", env!("CARGO_PKG_VERSION")))
                .build()?,
            resolver: resolver.into(),
            cache: cache.into(),
            base: format!("http://{address}/{token}"),
            token,
            state: Mutex::default(),
            stopped: AtomicBool::new(false),
        });
        let serving = Arc::clone(&shared);
        let server = std::thread::Builder::new()
            .name("rnaa-references".into())
            .spawn(move || serving.accept(&listener))?;
        Ok(Self {
            shared,
            address,
            server: Some(server),
        })
    }

    /// The address that replaces NCBI's resolver in the decoder's settings.
    pub(super) fn resolver(&self) -> String {
        format!("{}/retrieve", self.shared.base)
    }

    /// Why a sequence could not be served, if that happened.
    pub(super) fn take_failure(&self) -> Option<anyhow::Error> {
        self.shared.lock().failure.take()
    }

    pub(super) fn served(&self) -> Vec<ReferenceSequence> {
        self.shared.lock().served.values().cloned().collect()
    }
}

impl Drop for References {
    fn drop(&mut self) {
        self.shared.stopped.store(true, Ordering::Release);
        // The accept loop wakes at once instead of after its next poll.
        let _ = TcpStream::connect_timeout(&self.address, Duration::from_millis(100));
        if let Some(server) = self.server.take() {
            let _ = server.join();
        }
    }
}

struct Request {
    method: String,
    path: String,
    range: Option<(u64, Option<u64>)>,
    body: String,
}

impl Shared {
    fn lock(&self) -> MutexGuard<'_, State> {
        self.state
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner())
    }

    fn stopped(&self) -> bool {
        self.stopped.load(Ordering::Acquire)
    }

    fn accept(self: &Arc<Self>, listener: &TcpListener) {
        let mut clients = Vec::new();
        while !self.stopped() {
            let Ok((stream, _)) = listener.accept() else {
                std::thread::sleep(Duration::from_millis(5));
                continue;
            };
            clients.retain(|client: &JoinHandle<()>| !client.is_finished());
            let shared = Arc::clone(self);
            let client = std::thread::Builder::new()
                .name("rnaa-reference".into())
                .spawn(move || {
                    // The decoder reports a connection that ends early.
                    let _ = shared.serve(&stream);
                });
            clients.extend(client);
        }
        for client in clients {
            let _ = client.join();
        }
    }

    fn serve(&self, stream: &TcpStream) -> Result<()> {
        stream.set_nonblocking(false)?;
        stream.set_nodelay(true)?;
        stream.set_read_timeout(Some(Duration::from_millis(200)))?;
        stream.set_write_timeout(Some(Duration::from_secs(60)))?;
        let mut reader = BufReader::new(stream);
        let mut output = stream;
        loop {
            // An idle connection stays open until the decoder ends.
            match reader.fill_buf() {
                Ok([]) => return Ok(()),
                Ok(_) => {}
                Err(error)
                    if matches!(
                        error.kind(),
                        std::io::ErrorKind::WouldBlock | std::io::ErrorKind::TimedOut
                    ) =>
                {
                    if self.stopped() {
                        return Ok(());
                    }
                    continue;
                }
                Err(error) => return Err(error.into()),
            }
            let request = read_request(&mut reader)?;
            self.answer(&request, &mut output)?;
        }
    }

    fn answer(&self, request: &Request, output: &mut impl Write) -> Result<()> {
        let path = request
            .path
            .strip_prefix('/')
            .and_then(|path| path.strip_prefix(self.token.as_str()));
        match path {
            Some("/retrieve") => {
                let accession = accession(&request.body);
                let answer = match accession.map(|name| self.sequence(name)) {
                    Some(Ok(sequence)) => self.descriptor(&sequence),
                    other => {
                        if let Some(Err(error)) = other {
                            self.lock().failure.get_or_insert(error);
                        }
                        serde_json::json!({"version":"2","result":[{
                            "bundle":accession.unwrap_or("archive"),"status":404,
                            "msg":"not served by RNAA"
                        }]})
                    }
                };
                let answer = serde_json::to_vec(&answer)?;
                write!(
                    output,
                    "HTTP/1.1 200 OK\r\nContent-Type: application/json\r\nContent-Length: {}\r\n\r\n",
                    answer.len()
                )?;
                output.write_all(&answer)?;
            }
            Some(path) if self.is_served(path) => {
                let mut file = File::open(self.cache.join(&path[1..]))?;
                let total = file.metadata()?.len();
                let (start, end) = match request.range {
                    Some((start, end)) => (
                        start,
                        end.map_or(total, |end| end.saturating_add(1)).min(total),
                    ),
                    None => (0, total),
                };
                if start >= end {
                    write!(
                        output,
                        "HTTP/1.1 416 Range Not Satisfiable\r\nContent-Range: bytes */{total}\r\nContent-Length: 0\r\n\r\n"
                    )?;
                    return Ok(());
                }
                let (status, range) = if request.range.is_some() {
                    let range = format!("Content-Range: bytes {start}-{}/{total}\r\n", end - 1);
                    ("206 Partial Content", range)
                } else {
                    ("200 OK", String::new())
                };
                write!(
                    output,
                    "HTTP/1.1 {status}\r\nAccept-Ranges: bytes\r\n{range}Content-Length: {}\r\n\r\n",
                    end - start
                )?;
                if request.method != "HEAD" {
                    file.seek(SeekFrom::Start(start))?;
                    std::io::copy(&mut file.take(end - start), output)?;
                }
            }
            _ => write!(
                output,
                "HTTP/1.1 404 Not Found\r\nContent-Length: 0\r\n\r\n"
            )?,
        }
        Ok(output.flush()?)
    }

    fn is_served(&self, path: &str) -> bool {
        path.strip_prefix('/')
            .is_some_and(|name| self.lock().served.contains_key(name))
    }

    /// NCBI's answer with the local address.
    fn descriptor(&self, sequence: &ReferenceSequence) -> serde_json::Value {
        let name = &sequence.accession;
        serde_json::json!({"version":"2","result":[{
            "bundle":name,"status":200,"msg":"ok","files":[{
                "object":format!("refseq|{name}"),"accession":name,"type":"sra","name":name,
                "size":sequence.bytes,"md5":sequence.md5,
                "locations":[{"service":"sra-ncbi","region":"public",
                    "link":format!("{}/{name}", self.base)}]
            }]
        }]})
    }

    fn sequence(&self, accession: &str) -> Result<ReferenceSequence> {
        // The lock also stops two connections from fetching the same sequence.
        let mut state = self.lock();
        if let Some(sequence) = state.served.get(accession) {
            return Ok(sequence.clone());
        }
        let sequence = match self.cached(accession)? {
            Some(sequence) => sequence,
            None => self
                .fetch(accession)
                .with_context(|| format!("cannot fetch the reference sequence {accession}"))?,
        };
        state.served.insert(accession.into(), sequence.clone());
        Ok(sequence)
    }

    fn receipt(&self, accession: &str) -> PathBuf {
        self.cache.join(format!("{accession}.json"))
    }

    fn cached(&self, accession: &str) -> Result<Option<ReferenceSequence>> {
        let Some(sequence) = fs::read(self.receipt(accession))
            .ok()
            .and_then(|receipt| serde_json::from_slice::<ReferenceSequence>(&receipt).ok())
        else {
            return Ok(None);
        };
        let Ok(mut file) = File::open(self.cache.join(accession)) else {
            return Ok(None);
        };
        let (bytes, md5) = self.copy(&mut file, &mut std::io::sink())?;
        Ok(
            (sequence.accession == accession && bytes == sequence.bytes && md5 == sequence.md5)
                .then_some(sequence),
        )
    }

    fn fetch(&self, accession: &str) -> Result<ReferenceSequence> {
        let mut attempt = 0;
        loop {
            attempt += 1;
            let error = match self.fetch_once(accession) {
                Ok(sequence) => return Ok(sequence),
                Err(error) => error,
            };
            if attempt == ATTEMPTS
                || self.stopped()
                || rnaa_storage::error::condition(&error) == Some(Condition::InvalidInput)
            {
                return Err(error);
            }
            tracing::warn!(accession, attempt, "reference sequence retry: {error:#}");
            for _ in 0..10 << attempt {
                if self.stopped() {
                    return Err(error);
                }
                std::thread::sleep(Duration::from_millis(100));
            }
        }
    }

    fn fetch_once(&self, accession: &str) -> Result<ReferenceSequence> {
        let mut resolver = reqwest::Url::parse(&self.resolver)?;
        resolver.query_pairs_mut().append_pair("acc", accession);
        let mut answer = Vec::new();
        self.client
            .get(resolver)
            .send()?
            .error_for_status()?
            .take(MAX_ANSWER)
            .read_to_end(&mut answer)?;
        let sequence = published(&answer, accession)?;
        tracing::info!(
            accession,
            bytes = sequence.bytes,
            "fetching a reference sequence"
        );
        let mut staged = tempfile::Builder::new()
            .prefix(".fetch-")
            .tempfile_in(&self.cache)?;
        let mut body = self.client.get(&sequence.url).send()?.error_for_status()?;
        let (bytes, md5) = self.copy(&mut body, staged.as_file_mut())?;
        if bytes != sequence.bytes || md5 != sequence.md5 {
            bail!("the reference sequence {accession} differs from its published size or MD5");
        }
        staged.as_file().sync_all()?;
        staged.persist(self.cache.join(accession))?;
        let mut receipt = tempfile::Builder::new()
            .prefix(".receipt-")
            .tempfile_in(&self.cache)?;
        serde_json::to_writer(receipt.as_file_mut(), &sequence)?;
        receipt.persist(self.receipt(accession))?;
        Ok(sequence)
    }

    fn copy(&self, input: &mut impl Read, output: &mut impl Write) -> Result<(u64, String)> {
        let mut hash = Md5::new();
        let mut bytes = 0;
        let mut buffer = vec![0; 256 * 1024];
        loop {
            if self.stopped() {
                bail!("the extraction ended");
            }
            let count = input.read(&mut buffer)?;
            if count == 0 {
                return Ok((bytes, hex::encode(hash.finalize())));
            }
            hash.update(&buffer[..count]);
            output.write_all(&buffer[..count])?;
            bytes += count as u64;
        }
    }
}

fn read_request(reader: &mut BufReader<&TcpStream>) -> Result<Request> {
    reader
        .get_ref()
        .set_read_timeout(Some(Duration::from_secs(30)))?;
    let mut head = reader.by_ref().take(MAX_REQUEST);
    let mut line = String::new();
    head.read_line(&mut line)?;
    let mut words = line.split_whitespace().map(str::to_owned);
    let method = words.next().context("empty request")?;
    let path = words.next().context("request without a path")?;
    let (mut length, mut range) = (0, None);
    loop {
        let mut line = String::new();
        if head.read_line(&mut line)? == 0 {
            bail!("incomplete request");
        }
        let Some((name, value)) = line.trim_end().split_once(':') else {
            break;
        };
        let value = value.trim();
        match name.to_ascii_lowercase().as_str() {
            "content-length" => length = value.parse::<u64>()?.min(MAX_REQUEST),
            "range" => {
                range = value
                    .strip_prefix("bytes=")
                    .and_then(|range| range.split_once('-'))
                    .and_then(|(start, end)| Some((start.parse().ok()?, end.parse().ok())));
            }
            _ => {}
        }
    }
    let mut body = String::new();
    reader.by_ref().take(length).read_to_string(&mut body)?;
    reader
        .get_ref()
        .set_read_timeout(Some(Duration::from_millis(200)))?;
    Ok(Request {
        method,
        path,
        range,
        body,
    })
}

/// The accession in a form body. The decoder also asks for the archive itself,
/// which has a private name. Some sequences, such as the decoy hs37d5 of the
/// 1000 Genomes Project, have no version number.
fn accession(body: &str) -> Option<&str> {
    let name = body.split('&').find_map(|pair| pair.strip_prefix("acc="))?;
    let plain = (4..=40).contains(&name.len())
        && name.starts_with(|first: char| first.is_ascii_alphanumeric())
        && name
            .bytes()
            .all(|byte| byte.is_ascii_alphanumeric() || matches!(byte, b'_' | b'.'));
    (plain && !name.contains("..") && !name.starts_with("archive")).then_some(name)
}

fn published(answer: &[u8], accession: &str) -> Result<ReferenceSequence> {
    #[derive(Deserialize)]
    struct Answer {
        #[serde(default)]
        result: Vec<Bundle>,
    }
    #[derive(Deserialize)]
    struct Bundle {
        status: u16,
        #[serde(default)]
        msg: String,
        #[serde(default)]
        files: Vec<Published>,
    }
    #[derive(Deserialize)]
    struct Published {
        object: String,
        size: Option<u64>,
        md5: Option<String>,
        #[serde(default)]
        locations: Vec<Location>,
    }
    #[derive(Deserialize)]
    struct Location {
        link: Option<String>,
    }
    let answer: Answer = serde_json::from_slice(answer).context("NCBI's answer is not valid")?;
    let object = format!("refseq|{accession}");
    for bundle in &answer.result {
        if bundle.status == 404 {
            return Err(Condition::InvalidInput.with_message(format_args!(
                "NCBI does not publish the reference sequence {accession}: {}",
                bundle.msg
            )));
        }
        for file in bundle.files.iter().filter(|file| file.object == object) {
            let link = file.locations.iter().find_map(|place| place.link.clone());
            if let (Some(bytes), Some(md5), Some(url)) = (file.size, &file.md5, link) {
                return Ok(ReferenceSequence {
                    accession: accession.into(),
                    url,
                    bytes,
                    md5: md5.to_ascii_lowercase(),
                });
            }
        }
    }
    Err(tag(
        anyhow::anyhow!("NCBI gave no public address for the reference sequence {accession}"),
        Condition::InvalidInput,
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::atomic::AtomicUsize;

    /// Stands in for NCBI: one resolver and one sequence of 100,000 bytes.
    fn ncbi(md5: Option<&str>) -> (String, Arc<AtomicUsize>, Vec<u8>) {
        let sequence = (0..100_000_u32)
            .map(|n| (n % 251) as u8)
            .collect::<Vec<_>>();
        let digest = md5.map_or_else(|| hex::encode(Md5::digest(&sequence)), str::to_owned);
        let requests = Arc::new(AtomicUsize::new(0));
        let (count, body) = (Arc::clone(&requests), sequence.clone());
        let (url, _) = crate::test_http::serve("", move |listener| {
            let base = format!("http://{}", listener.local_addr().unwrap());
            while let Ok((mut stream, _)) = listener.accept() {
                let request = crate::test_http::read_request(&mut stream);
                count.fetch_add(1, Ordering::SeqCst);
                let (status, answer) = if request.starts_with("GET /NC_1.1 ") {
                    ("200 OK", body.clone())
                } else if request.contains("acc=NC_1.1") {
                    let answer = format!("{{\"result\":[{{\"status\":200,\"files\":[{{\"object\":\"refseq|NC_1.1\",\"size\":{},\"md5\":\"{digest}\",\"locations\":[{{\"link\":\"{base}/NC_1.1\"}}]}}]}}]}}", body.len());
                    ("200 OK", answer.into_bytes())
                } else {
                    let answer = "{\"result\":[{\"status\":404,\"msg\":\"unknown\"}]}";
                    ("200 OK", answer.into())
                };
                let length = format!("Content-Length: {}\r\n", answer.len());
                crate::test_http::respond(&mut stream, status, &length);
                let _ = stream.write_all(&answer);
            }
        })
        .unwrap();
        (url, requests, sequence)
    }

    fn ask(references: &References, accession: &str) -> serde_json::Value {
        let answer = Client::new()
            .post(references.resolver())
            .body(format!("acc={accession}&accept-proto=http,https"))
            .send()
            .unwrap();
        serde_json::from_slice(&answer.bytes().unwrap()).unwrap()
    }

    #[test]
    fn a_sequence_is_fetched_once_checked_recorded_and_served_by_range() -> Result<()> {
        let (ncbi, requests, sequence) = ncbi(None);
        let cache = tempfile::tempdir()?;
        for start in 0..2 {
            let references = References::start(&ncbi, cache.path())?;
            let answer = ask(&references, "NC_1.1");
            let file = &answer["result"][0]["files"][0];
            assert_eq!(file["size"], 100_000);
            let link = file["locations"][0]["link"].as_str().unwrap();
            assert!(link.starts_with("http://127.0.0.1:"));
            let part = Client::new()
                .get(link)
                .header("Range", "bytes=500-1499")
                .send()?;
            assert_eq!(part.status(), 206);
            assert_eq!(part.bytes()?, sequence[500..1500]);
            assert_eq!(Client::new().get(link).send()?.bytes()?, sequence[..]);
            let elsewhere = link.replace(&references.shared.token, "other");
            assert_eq!(Client::new().get(elsewhere).send()?.status(), 404);
            assert_eq!(references.served()[0].bytes, 100_000);
            // The second decoder uses the stored copy without a request.
            assert_eq!(requests.load(Ordering::SeqCst), 2, "decoder {start}");
        }
        // A damaged copy is fetched again.
        fs::write(cache.path().join("NC_1.1"), b"damaged")?;
        let references = References::start(&ncbi, cache.path())?;
        assert_eq!(ask(&references, "NC_1.1")["result"][0]["status"], 200);
        assert_eq!(requests.load(Ordering::SeqCst), 4);
        Ok(())
    }

    #[test]
    fn unknown_and_changed_sequences_are_never_served() -> Result<()> {
        let cache = tempfile::tempdir()?;
        let references = References::start(&ncbi(None).0, cache.path())?;
        // The decoder asks for the archive itself too. That is not a failure.
        assert_eq!(ask(&references, "archive")["result"][0]["status"], 404);
        assert!(references.take_failure().is_none());
        assert_eq!(ask(&references, "NC_2.1")["result"][0]["status"], 404);
        let failure = references.take_failure().unwrap();
        assert_eq!(
            rnaa_storage::error::condition(&failure),
            Some(Condition::InvalidInput)
        );
        assert!(references.served().is_empty());
        let changed = Shared {
            client: Client::new(),
            resolver: ncbi(Some("0")).0,
            cache: cache.path().into(),
            token: String::new(),
            base: String::new(),
            state: Mutex::default(),
            stopped: AtomicBool::new(false),
        };
        let error = changed.fetch_once("NC_1.1").unwrap_err();
        assert!(error.to_string().contains("published size or MD5"));
        assert!(!cache.path().join("NC_1.1").exists());
        Ok(())
    }

    #[test]
    fn archives_with_alignments_are_recognised_from_their_contents() -> Result<()> {
        let file = tempfile::NamedTempFile::new()?;
        for (tables, aligned) in [
            ("SEQUENCE PRIMARY_ALIGNMENT REFERENCE", true),
            ("SEQUENCE", false),
        ] {
            let mut archive = b"NCBI.sra".to_vec();
            archive.extend([0; 8]);
            archive.extend((24 + tables.len() as u64).to_le_bytes());
            archive.extend(tables.as_bytes());
            archive.extend(b"data that says PRIMARY_ALIGNMENT");
            fs::write(file.path(), &archive)?;
            assert_eq!(is_aligned(file.path())?, aligned);
        }
        fs::write(file.path(), b"short")?;
        assert!(!is_aligned(file.path())?);
        Ok(())
    }

    #[test]
    fn only_accessions_are_looked_up() {
        assert_eq!(accession("acc=hs37d5&x=y"), Some("hs37d5"));
        assert_eq!(accession("acc=NC_000001.10&x=y"), Some("NC_000001.10"));
        assert_eq!(accession("x=y&acc=KI270757.1"), Some("KI270757.1"));
        for body in ["acc=archive", "acc=../a.1", "acc=.abc", "", "acc=a/b.1"] {
            assert_eq!(accession(body), None, "{body}");
        }
    }
}
