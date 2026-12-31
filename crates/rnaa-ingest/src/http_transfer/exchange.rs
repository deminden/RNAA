//! One request of a transfer: its headers, the checked response and the body.
use super::*;

#[derive(Debug, PartialEq, Eq)]
pub(super) struct ContentRange {
    pub(super) start: u64,
    pub(super) end: u64,
    pub(super) total: u64,
}

pub(super) fn content_range(raw: &str) -> Result<ContentRange> {
    let (span, total) = raw
        .strip_prefix("bytes ")
        .context("invalid Content-Range unit")?
        .split_once('/')
        .context("invalid Content-Range")?;
    let (start, end) = span.split_once('-').context("invalid Content-Range span")?;
    let (start, end, total): (u64, u64, u64) = (start.parse()?, end.parse()?, total.parse()?);
    if start > end || end >= total {
        bail!("invalid Content-Range bounds");
    }
    Ok(ContentRange { start, end, total })
}

pub(super) fn response(
    url: &str,
    config: &DownloadConfig,
    control: &Transfer<'_>,
    offset: u64,
    previous: Option<&Checkpoint>,
) -> Result<Response> {
    let remaining = control.deadline.saturating_duration_since(Instant::now());
    if remaining.is_zero() {
        bail!("HTTP transfer deadline reached");
    }
    let mut request = identity_request(Method::GET, url, config, remaining)?;
    if offset > 0 {
        request = request.header(RANGE, format!("bytes={offset}-"));
        if let Some(validator) = previous.and_then(Checkpoint::validator) {
            request = request.header(IF_RANGE, validator);
        }
    }
    control.poll()?;
    let response = request.send();
    control.poll()?;
    response.with_context(|| format!("failed to request {url}"))
}

#[derive(PartialEq, Eq)]
pub(super) struct ClientSettings {
    origin: String,
    connect: Duration,
    read: Duration,
}

pub(super) fn identity_request(
    method: Method,
    url: &str,
    config: &DownloadConfig,
    remaining: Duration,
) -> Result<RequestBuilder> {
    let url = Url::parse(url).with_context(|| format!("invalid HTTP source URL {url}"))?;
    let settings = ClientSettings {
        origin: url.origin().ascii_serialization(),
        connect: Duration::from_secs(config.connect_timeout_seconds).min(remaining),
        read: Duration::from_secs(config.read_timeout_seconds).min(remaining),
    };
    TRANSFER_CLIENT.with_borrow_mut(|cached| {
        // A shorter remaining deadline needs its own blocking read timeout.
        if cached
            .as_ref()
            .is_none_or(|(current, _)| *current != settings)
        {
            let client = crate::http::client()?
                .connect_timeout(settings.connect)
                .timeout(settings.read)
                .pool_max_idle_per_host(1)
                .pool_idle_timeout(Duration::from_secs(10))
                .no_gzip()
                .no_brotli()
                .no_deflate()
                .no_zstd()
                .build()?;
            *cached = Some((settings, client));
        }
        let (_, client) = cached.as_ref().expect("HTTP client is initialized");
        Ok(client
            .request(method, url)
            .header(ACCEPT_ENCODING, "identity"))
    })
}

pub(super) fn prove_completed_range(
    response: &Response,
    etag: Option<&str>,
    target: &Target<'_>,
    saved: Checkpoint,
    mut state: TransferState,
    budget: &mut TransferBudget<'_>,
    control: &Transfer<'_>,
) -> Result<CompletedTransfer> {
    let offset = saved.committed_bytes;
    let total: Option<u64> = response
        .headers()
        .get(CONTENT_RANGE)
        .and_then(|value| value.to_str().ok())
        .and_then(|value| value.strip_prefix("bytes */"))
        .and_then(|value| value.parse().ok());
    let unchanged = same_location(response.url().as_str(), &saved.effective_url)
        && saved.strong_etag().is_some_and(|tag| Some(tag) == etag);
    if total != Some(offset)
        || target
            .expected_bytes
            .is_some_and(|expected| expected != offset)
        || saved.total_bytes != total
        || (!unchanged && target.md5.is_none())
    {
        reset(target.part, control)?;
        bail!("HTTP 416 did not prove that the partial file is complete");
    }
    if !state.hash.matches_md5(target.md5) {
        reset(target.part, control)?;
        bail!("completed range has the wrong MD5");
    }
    if let Some(output) = &mut state.output {
        output.checkpoint(target.part, offset, control.fence)?;
    }
    CompletedTransfer::finish(saved, state.output, budget)
}

pub(super) fn response_body_bounds(
    response: &Response,
    (etag, modified): (Option<&str>, Option<&str>),
    previous: Option<&Checkpoint>,
    part: &Path,
    control: &Transfer<'_>,
) -> Result<(u64, Option<u64>, Option<u64>)> {
    if response.status() != StatusCode::PARTIAL_CONTENT {
        let length = response.content_length();
        return Ok((0, length, length));
    }
    let raw = response
        .headers()
        .get(CONTENT_RANGE)
        .context("206 response lacks Content-Range")?
        .to_str()?;
    let range = content_range(raw)?;
    let offset = previous.map_or(0, |saved| saved.committed_bytes);
    if range.start != offset {
        bail!("HTTP range starts at {}, expected {offset}", range.start);
    }
    if let Some(saved) = previous
        && (saved.total_bytes.is_some_and(|total| total != range.total)
            || saved.etag.is_some() && saved.etag.as_deref() != etag
            || saved.etag.is_none()
                && saved.last_modified.is_some()
                && saved.last_modified.as_deref() != modified
            || !same_location(&saved.effective_url, response.url().as_str()))
    {
        reset(part, control)?;
        bail!("HTTP entity changed during resume");
    }
    let length = range.end - range.start + 1;
    if response
        .content_length()
        .is_some_and(|value| value != length)
    {
        bail!("Content-Length disagrees with Content-Range");
    }
    Ok((range.start, Some(range.total), Some(length)))
}

pub(super) fn request(
    target: &Target<'_>,
    config: &DownloadConfig,
    control: &Transfer<'_>,
    pending: &mut PendingPrefix,
    budget: &mut TransferBudget<'_>,
    route: &mut Route,
) -> Result<Option<CompletedTransfer>> {
    let Target {
        url,
        part,
        md5,
        expected_bytes,
        ..
    } = *target;
    let (previous, mut state) = pending
        .take()
        .context("HTTP request has no prepared prefix")?;
    let offset = previous.as_ref().map_or(0, |saved| saved.committed_bytes);
    let response = response(
        &route.url(target),
        config,
        control,
        offset,
        previous.as_ref(),
    )?;
    if response
        .headers()
        .get(CONTENT_ENCODING)
        .is_some_and(|value| value != "identity")
    {
        bail!("HTTP download requires an unencoded representation for byte verification");
    }
    let etag = response
        .headers()
        .get(ETAG)
        .map(|value| value.to_str().map(str::to_owned))
        .transpose()?;
    let modified = response
        .headers()
        .get(LAST_MODIFIED)
        .map(|value| value.to_str().map(str::to_owned))
        .transpose()?;
    if response.status() == StatusCode::RANGE_NOT_SATISFIABLE && offset > 0 {
        return prove_completed_range(
            &response,
            etag.as_deref(),
            target,
            previous.context("HTTP 416 has no saved checkpoint")?,
            state,
            budget,
            control,
        )
        .map(Some);
    }
    if !matches!(
        response.status(),
        StatusCode::OK | StatusCode::PARTIAL_CONTENT
    ) {
        return Err(Refused::error(url, response.status()));
    }
    let (start, total, expected_body) = response_body_bounds(
        &response,
        (etag.as_deref(), modified.as_deref()),
        previous.as_ref(),
        part,
        control,
    )?;
    if expected_bytes.is_some() && total.is_some() && expected_bytes != total {
        bail!("remote size disagrees with the expected file size");
    }
    if start == 0 {
        state = TransferState::empty(part, md5);
        // A full response replaces the private prefix. Reclaim its actual
        // storage before reserving the replacement's complete future writes.
        if offset > 0 {
            reset(part, control)?;
        }
    }
    budget.begin(start, total.or(expected_bytes))?;
    let saved = Checkpoint {
        schema_version: 1,
        url: url.into(),
        expected_md5: md5.map(str::to_owned),
        expected_bytes,
        effective_url: response.url().to_string(),
        etag,
        last_modified: modified,
        total_bytes: total.or(expected_bytes),
        committed_bytes: start,
        prefix_sha256: digest(&state.hash.sha256),
    };
    let remaining = saved.total_bytes.map_or(0, |total| total - start);
    // Blocks from several responses must belong to one version of the file.
    let parts = if remaining >= target.split.minimum && saved.validator().or(md5).is_some() {
        budget.admit_parts(target.split, route.parts.min(route.limit()))?
    } else {
        1
    };
    let mut body = if parts > 1 {
        Body::parallel(response, &saved, target.split, parts, config, control)?
    } else {
        Body::single(response)
    };
    let written = write_body(
        target,
        (&mut body, expected_body),
        (saved, state),
        budget,
        control,
        pending,
        route,
    );
    route.connections = route.connections.max(body.connections);
    if route.plain_http && matches!(written, Ok(Some(_))) {
        ENA_NEEDS_HTTP.store(true, Ordering::Relaxed);
    }
    written
}

pub(super) fn write_body(
    target: &Target<'_>,
    body: (&mut Body, Option<u64>),
    (mut saved, state): (Checkpoint, TransferState),
    budget: &mut TransferBudget<'_>,
    control: &Transfer<'_>,
    pending: &mut PendingPrefix,
    route: &mut Route,
) -> Result<Option<CompletedTransfer>> {
    let (response, expected_body) = body;
    let part = target.part;
    let start = saved.committed_bytes;
    if start == 0 {
        control.check_now()?;
    }
    let TransferState { mut hash, output } = state;
    let mut output = match output {
        Some(output) => output,
        None => TransferOutput::open(
            part,
            target.private_output,
            budget.publication_copy(),
            start == 0 && target.track_hfs_writes(),
            control.fence,
        )?,
    };
    let mut durable_offset = None;
    let mut checkpoint =
        |output: &mut TransferOutput, saved: &mut Checkpoint, hash: &Sha256, bytes| -> Result<()> {
            control.fence.poll()?;
            if durable_offset == Some(bytes) {
                return Ok(());
            }
            output.checkpoint(part, bytes, control.fence)?;
            saved.committed_bytes = bytes;
            saved.prefix_sha256 = digest(hash);
            write_json_pretty_fenced(
                &sidecar(part),
                saved,
                Some(CHECKPOINT_METADATA_LIMIT),
                control.fence,
            )?;
            durable_offset = Some(bytes);
            Ok(())
        };
    checkpoint(&mut output, &mut saved, &hash.sha256, start)?;
    let mut buffer = [0_u8; 65536];
    let mut written = start;
    let mut last_checkpoint = Instant::now();
    loop {
        control.poll()?;
        response.tune(route.limit(), budget)?;
        let count = match response.read(&mut buffer, control) {
            Ok(count) => count,
            Err(error) => {
                checkpoint(&mut output, &mut saved, &hash.sha256, written)?;
                keep_private_prefix(pending, saved, hash, output);
                return Err(error).context("HTTP body was interrupted or stalled");
            }
        };
        control.poll()?;
        if count == 0 {
            break;
        }
        let next_written = written
            .checked_add(count as u64)
            .context("HTTP byte count overflow")?;
        if expected_body.is_some_and(|total| next_written - start > total)
            || saved.total_bytes.is_some_and(|total| next_written > total)
        {
            reset(part, control)?;
            bail!("HTTP body exceeds its declared bounds");
        }
        if let Err(error) = budget.before_write(written, next_written) {
            checkpoint(&mut output, &mut saved, &hash.sha256, written)?;
            return Err(error);
        }
        output.write_all(&buffer[..count])?;
        hash.update(&buffer[..count]);
        written = next_written;
        route.bytes += count as u64;
        let pace = &control.pace;
        pace.bytes.set(pace.bytes.get() + count as u64);
        rnaa_runtime::usage::received(count as u64);
        if written - saved.committed_bytes >= CHECKPOINT_BYTES
            || last_checkpoint.elapsed() >= Duration::from_secs(1)
        {
            checkpoint(&mut output, &mut saved, &hash.sha256, written)?;
            budget.progress(written)?;
            rnaa_runtime::usage::arrivals::file_has(written);
            last_checkpoint = Instant::now();
        }
    }
    checkpoint(&mut output, &mut saved, &hash.sha256, written)?;
    if expected_body.is_some_and(|total| written - start != total) {
        keep_private_prefix(pending, saved, hash, output);
        bail!("HTTP body was truncated");
    }
    if saved.total_bytes.is_some_and(|total| written < total) {
        keep_private_prefix(pending, saved, hash, output);
        return Ok(None);
    }
    if !hash.matches_md5(saved.expected_md5.as_deref()) {
        reset(part, control)?;
        bail!("downloaded MD5 differs from the expected digest");
    }
    CompletedTransfer::finish(saved, Some(output), budget).map(Some)
}
