//! Reference sequences of archives that store reads as alignments.
//!
//! RNAA fetches each sequence from NCBI before it decodes such an archive. It
//! checks the published size and MD5, and keeps the sequence for later runs.
use anyhow::{Context, Result, bail};
use md5::{Digest, Md5};
use reqwest::blocking::Client;
use rnaa_storage::{
    Fence,
    error::{Condition, tag},
};
use serde::{Deserialize, Serialize};
use std::{
    fs::{self, File},
    io::{Read, Write},
    path::{Path, PathBuf},
    time::Duration,
};

pub(super) const RESOLVER: &str = "https://locate.ncbi.nlm.nih.gov/sdl/2/retrieve";
const MAX_ANSWER: u64 = 1024 * 1024;
const ATTEMPTS: u32 = 5;

/// A sequence that reads were rebuilt from.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub(super) struct ReferenceSequence {
    accession: String,
    url: String,
    bytes: u64,
    md5: String,
}

/// What NCBI says about a sequence.
#[derive(Debug)]
struct Published {
    url: String,
    /// Size and MD5.
    expected: Option<(u64, String)>,
}

/// Fetched sequences, each in a file named after its accession.
pub(super) struct References<'a> {
    client: Client,
    resolver: &'a str,
    cache: &'a Path,
    fence: &'a Fence<'a>,
}

impl<'a> References<'a> {
    pub(super) fn open(resolver: &'a str, cache: &'a Path, fence: &'a Fence<'a>) -> Result<Self> {
        fs::create_dir_all(cache)
            .with_context(|| format!("cannot create the reference cache {}", cache.display()))?;
        Ok(Self {
            client: crate::http::client()?
                .connect_timeout(Duration::from_secs(30))
                .timeout(Duration::from_secs(60))
                .user_agent(concat!("RNAA/", env!("CARGO_PKG_VERSION")))
                .build()?,
            resolver,
            cache,
            fence,
        })
    }

    /// Fetch what the cache does not have yet, and check the rest.
    pub(super) fn require(&self, accessions: &[&str]) -> Result<Vec<ReferenceSequence>> {
        let mut sequences = Vec::with_capacity(accessions.len());
        for accession in accessions {
            self.fence.check_now()?;
            if !is_accession(accession) {
                return Err(Condition::InvalidInput.with_message(format_args!(
                    "the archive names an impossible reference sequence: {accession:?}"
                )));
            }
            sequences.push(match self.cached(accession)? {
                Some(sequence) => sequence,
                None => self
                    .fetch(accession)
                    .with_context(|| format!("cannot fetch the reference sequence {accession}"))?,
            });
        }
        Ok(sequences)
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
                || rnaa_storage::error::condition(&error) == Some(Condition::InvalidInput)
            {
                return Err(error);
            }
            tracing::warn!(accession, attempt, "reference sequence retry: {error:#}");
            for _ in 0..10 << attempt {
                self.fence.poll()?;
                std::thread::sleep(Duration::from_millis(100));
            }
        }
    }

    fn fetch_once(&self, accession: &str) -> Result<ReferenceSequence> {
        let mut resolver = reqwest::Url::parse(self.resolver)?;
        resolver.query_pairs_mut().append_pair("acc", accession);
        let mut answer = Vec::new();
        self.client
            .get(resolver)
            .send()?
            .error_for_status()?
            .take(MAX_ANSWER)
            .read_to_end(&mut answer)?;
        let published = published(&answer, accession)?;
        tracing::info!(accession, "fetching a reference sequence");
        let mut staged = tempfile::Builder::new()
            .prefix(".fetch-")
            .tempfile_in(self.cache)?;
        let mut body = self.client.get(&published.url).send()?.error_for_status()?;
        let complete = body.content_length();
        let (bytes, md5) = self.copy(&mut body, staged.as_file_mut())?;
        if complete.is_some_and(|complete| complete != bytes)
            || published
                .expected
                .is_some_and(|expected| expected != (bytes, md5.clone()))
        {
            bail!("the reference sequence {accession} differs from its published size or MD5");
        }
        let sequence = ReferenceSequence {
            accession: accession.into(),
            url: published.url,
            bytes,
            md5,
        };
        staged.as_file().sync_all()?;
        staged.persist(self.cache.join(accession))?;
        let mut receipt = tempfile::Builder::new()
            .prefix(".receipt-")
            .tempfile_in(self.cache)?;
        serde_json::to_writer(receipt.as_file_mut(), &sequence)?;
        receipt.persist(self.receipt(accession))?;
        Ok(sequence)
    }

    fn copy(&self, input: &mut impl Read, output: &mut impl Write) -> Result<(u64, String)> {
        let mut hash = Md5::new();
        let mut bytes = 0;
        let mut buffer = vec![0; 256 * 1024];
        loop {
            self.fence.poll()?;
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

/// Some sequences, such as the decoy hs37d5 of the 1000 Genomes Project, have
/// no version number.
fn is_accession(name: &str) -> bool {
    (4..=40).contains(&name.len())
        && name.starts_with(|first: char| first.is_ascii_alphanumeric())
        && name
            .bytes()
            .all(|byte| byte.is_ascii_alphanumeric() || matches!(byte, b'_' | b'.'))
        && !name.contains("..")
}

fn published(answer: &[u8], accession: &str) -> Result<Published> {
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
        files: Vec<Candidate>,
    }
    #[derive(Deserialize)]
    struct Candidate {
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
    let names = [format!("refseq|{accession}"), format!("wgs|{accession}")];
    for bundle in &answer.result {
        if bundle.status == 404 {
            return Err(Condition::InvalidInput.with_message(format_args!(
                "NCBI does not publish the reference sequence {accession}: {}",
                bundle.msg
            )));
        }
        for file in bundle
            .files
            .iter()
            .filter(|file| names.contains(&file.object))
        {
            let link = file.locations.iter().find_map(|place| place.link.clone());
            let expected = file.size.zip(file.md5.as_deref());
            // NCBI gives no checksum for the contigs of sequencing projects.
            if let Some(url) = link
                && (expected.is_some() || file.object == names[1])
            {
                return Ok(Published {
                    url,
                    expected: expected.map(|(bytes, md5)| (bytes, md5.to_ascii_lowercase())),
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
    use std::sync::{
        Arc,
        atomic::{AtomicUsize, Ordering},
    };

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
                } else if request.contains("acc=AAAA01") {
                    let answer = format!("{{\"result\":[{{\"status\":200,\"files\":[{{\"object\":\"wgs|AAAA01\",\"locations\":[{{\"link\":\"{base}/NC_1.1\"}}]}}]}}]}}");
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

    #[test]
    fn a_sequence_is_fetched_once_checked_and_recorded() -> Result<()> {
        let (ncbi, requests, sequence) = ncbi(None);
        let cache = tempfile::tempdir()?;
        let fence = Fence::never();
        let references = References::open(&ncbi, cache.path(), &fence)?;
        let first = references.require(&["NC_1.1"])?;
        assert_eq!(first[0].bytes, 100_000);
        assert_eq!(fs::read(cache.path().join("NC_1.1"))?, sequence);
        // Another archive uses the stored copy without a request.
        assert_eq!(references.require(&["NC_1.1"])?, first);
        assert_eq!(requests.load(Ordering::SeqCst), 2);
        // A damaged copy is fetched again.
        fs::write(cache.path().join("NC_1.1"), b"damaged")?;
        assert_eq!(references.require(&["NC_1.1"])?, first);
        assert_eq!(requests.load(Ordering::SeqCst), 4);
        // Sequencing projects have no published checksum.
        let project = references.require(&["AAAA01"])?;
        assert_eq!(project[0].md5, first[0].md5);
        assert_eq!(references.require(&["AAAA01"])?, project);
        assert_eq!(requests.load(Ordering::SeqCst), 6);
        Ok(())
    }

    #[test]
    fn unknown_and_changed_sequences_are_errors() -> Result<()> {
        let cache = tempfile::tempdir()?;
        let fence = Fence::never();
        let resolver = ncbi(None).0;
        let references = References::open(&resolver, cache.path(), &fence)?;
        for accession in ["NC_2.1", "../a.1", "a/b.1", ".abc", ""] {
            let failure = references.require(&[accession]).unwrap_err();
            assert_eq!(
                rnaa_storage::error::condition(&failure),
                Some(Condition::InvalidInput),
                "{accession}: {failure:#}"
            );
        }
        let resolver = ncbi(Some("0")).0;
        let changed = References::open(&resolver, cache.path(), &fence)?;
        let error = changed.fetch_once("NC_1.1").unwrap_err();
        assert!(error.to_string().contains("published size or MD5"));
        assert!(!cache.path().join("NC_1.1").exists());
        Ok(())
    }

    #[test]
    fn accessions_can_lack_a_version() {
        // hs37d5 is the decoy of the 1000 Genomes Project.
        for name in ["hs37d5", "NC_000001.10", "KI270757.1", "JTFH01"] {
            assert!(is_accession(name), "{name}");
        }
    }
}
