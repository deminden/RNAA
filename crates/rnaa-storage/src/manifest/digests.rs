//! Checksums of files that may change while they are read.
use super::*;

/// Compute a stable lowercase checksum with `Sha256` or `Md5`.
pub fn file_checksum<D: FileDigest>(path: &Path) -> Result<String> {
    stable_digest::<D>(path, None, None, &Fence::never())?
        .map(|(digest, _)| digest)
        .with_context(|| {
            format!(
                "could not checksum a stable regular file: {}",
                path.display()
            )
        })
}

pub(crate) fn matches_sha256_checked(
    path: &Path,
    checksum: &str,
    bytes: Option<u64>,
    fence: &Fence<'_>,
) -> Result<bool> {
    Ok(stable_digest::<Sha256>(path, bytes, Some(KnownDigest::Sha256(checksum)), fence)?.is_some())
}

#[derive(Clone, Copy)]
pub(super) enum KnownDigest<'a> {
    Sha256(&'a str),
    PublisherMd5(&'a str),
}

pub(super) fn stable_digest<D: FileDigest>(
    path: &Path,
    expected: Option<u64>,
    known_digest: Option<KnownDigest<'_>>,
    fence: &Fence<'_>,
) -> Result<Option<(String, u64)>> {
    let identity = || fs::metadata(path).ok().as_ref().and_then(FileIdentity::of);
    let mut attempts = 1..5;
    loop {
        let before = identity();
        let digest = digest_once::<D>(path, expected, known_digest, fence)?;
        // Another command that shares the file by a hard link changes a time of it, but
        // not its content. That is no reason to call the file a different one.
        let linked = digest.is_none()
            && before
                .zip(identity())
                .is_some_and(|(before, now)| before != now && before.is_same_file_renamed(&now));
        if !linked || attempts.next().is_none() {
            return Ok(digest);
        }
    }
}

pub(super) fn digest_once<D: FileDigest>(
    path: &Path,
    expected: Option<u64>,
    known_digest: Option<KnownDigest<'_>>,
    fence: &Fence<'_>,
) -> Result<Option<(String, u64)>> {
    fence.poll()?;
    let before_path = match fs::metadata(path) {
        Ok(metadata) if metadata.is_file() => metadata,
        Ok(_) => return Ok(None),
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => return Ok(None),
        Err(error) => {
            return Err(error).with_context(|| format!("failed to inspect {}", path.display()));
        }
    };
    if expected.is_some_and(|size| size != before_path.len()) {
        return Ok(None);
    }
    if let Some(cached) = digest_cache::lookup(path, D::ALGORITHM, &before_path) {
        let matches = match known_digest {
            Some(KnownDigest::PublisherMd5(known)) => {
                digest_cache::lookup(path, Algorithm::Md5, &before_path)
                    .map(|md5| md5.eq_ignore_ascii_case(known))
            }
            Some(KnownDigest::Sha256(known)) => Some(known == cached),
            None => Some(true),
        };
        if let Some(matches) = matches {
            return Ok(matches.then_some((cached, before_path.len())));
        }
    }
    let read_started = digest_cache::settled(&before_path);
    let mut input =
        File::open(path).with_context(|| format!("failed to open {}", path.display()))?;
    let before = input.metadata()?;
    if !same_observation(&before_path, &before) {
        return Ok(None);
    }
    Ok(
        digest_opened::<D>(&mut input, path, &before, read_started, known_digest, fence)?
            .map(|checksum| (checksum, before.len())),
    )
}

pub(super) fn digest_opened<D: FileDigest>(
    input: &mut File,
    path: &Path,
    before: &Metadata,
    read_started: digest_cache::DigestStart,
    known_digest: Option<KnownDigest<'_>>,
    fence: &Fence<'_>,
) -> Result<Option<String>> {
    let mut md5 = matches!(known_digest, Some(KnownDigest::PublisherMd5(_))).then(Md5::new);
    let Some(checksum) = digest_pass::<D>(input, path, before.len(), fence, md5.as_mut())? else {
        return Ok(None);
    };
    let identity = digest_cache::reusable_identity(path, before, read_started);
    let md5 = md5.map(|md5| hex::encode(md5.finalize()));
    if let Some(expected) = known_digest {
        let matches = match expected {
            KnownDigest::Sha256(known) => checksum == known,
            KnownDigest::PublisherMd5(known) => md5
                .as_ref()
                .is_some_and(|found| found.eq_ignore_ascii_case(known)),
        };
        if !matches {
            return Ok(None);
        }
    } else if identity.is_none()
        && !confirm_digest::<D>(input, path, before.len(), &checksum, fence)?
    {
        return Ok(None);
    }
    if !observation_is_current(input, path, before)? {
        return Ok(None);
    }
    if let Some(identity) = identity {
        digest_cache::remember(path, D::ALGORITHM, identity, &checksum);
        if let Some(md5) = md5 {
            digest_cache::remember(path, Algorithm::Md5, identity, &md5);
        }
    }
    Ok(Some(checksum))
}

pub(super) fn confirm_digest<D: FileDigest>(
    input: &mut File,
    path: &Path,
    bytes: u64,
    checksum: &str,
    fence: &Fence<'_>,
) -> Result<bool> {
    input.rewind()?;
    Ok(digest_pass::<D>(input, path, bytes, fence, None)?.is_some_and(|digest| digest == checksum))
}

pub(super) fn digest_pass<D: FileDigest>(
    input: &mut File,
    path: &Path,
    bytes: u64,
    fence: &Fence<'_>,
    mut md5: Option<&mut Md5>,
) -> Result<Option<String>> {
    let mut hash = D::new();
    let class = metrics::digest_byte_counter(path);
    let mut remaining = bytes;
    let mut buffer = [0_u8; 64 * 1024];
    metrics::inc(Counter::WholeFileDigests);
    while remaining > 0 {
        let limit = usize::try_from(remaining.min(buffer.len() as u64))?;
        let read = input
            .read(&mut buffer[..limit])
            .with_context(|| format!("failed to read {}", path.display()))?;
        if read == 0 {
            return Ok(None);
        }
        if let Some(counter) = class {
            metrics::add(counter, read as u64);
        }
        remaining -= read as u64;
        fence.poll()?;
        let chunk = &buffer[..read];
        hash.update(chunk);
        metrics::add(D::COUNTER, read as u64);
        if let Some(md5) = md5.as_deref_mut() {
            md5.update(chunk);
            metrics::add(Counter::Md5Bytes, read as u64);
        }
    }
    let finished = input.read(&mut buffer[..1])? == 0;
    fence.poll()?;
    Ok(finished.then(|| hex::encode(hash.finalize())))
}

pub(super) fn observation_is_current(input: &File, path: &Path, before: &Metadata) -> Result<bool> {
    let named = match fs::metadata(path) {
        Ok(metadata) => metadata,
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => return Ok(false),
        Err(error) => {
            return Err(error).with_context(|| format!("failed to inspect {}", path.display()));
        }
    };
    Ok(same_observation(before, &named) && same_observation(before, &input.metadata()?))
}
