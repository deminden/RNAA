//! Where a transfer reads from, and with how many connections.
use super::*;

/// What one transfer took from the network, over all of its attempts.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct Network {
    /// Received bytes, without a prefix from an earlier command.
    pub(super) bytes: u64,
    pub(super) seconds: f64,
    pub(super) megabytes_per_second: f64,
    /// The highest number of connections that were open together.
    pub(super) connections: usize,
}

/// The address and connection count that the next attempt uses.
pub(super) struct Route {
    pub(super) parts: usize,
    pub(super) plain_http: bool,
    /// A failed attempt lowers the number of connections for the rest.
    failed: bool,
    share: Share,
    pub(super) bytes: u64,
    pub(super) connections: usize,
}

/// ENA serves the same files over both protocols, and some networks reset or
/// drop its HTTPS connections. Remember that for the following files.
pub(super) static ENA_NEEDS_HTTP: AtomicBool = AtomicBool::new(false);

impl Route {
    pub(super) fn new(target: &Target<'_>, config: &DownloadConfig) -> Self {
        let own;
        let connections = match target.connections {
            Some(shared) => shared,
            None => {
                own = Connections::new(config);
                &own
            }
        };
        Self {
            parts: config.parts,
            plain_http: Self::may_use_http(target) && ENA_NEEDS_HTTP.load(Ordering::Relaxed),
            failed: false,
            share: connections.join(
                target
                    .expected_bytes
                    .is_none_or(|bytes| bytes >= target.split.minimum),
            ),
            bytes: 0,
            connections: 1,
        }
    }

    pub(super) fn limit(&self) -> usize {
        let share = self.share.limit();
        if self.failed {
            share.min(self.parts)
        } else {
            share
        }
    }

    pub(super) fn network(&self, started: Instant) -> Network {
        let seconds = started.elapsed().as_secs_f64();
        let round = |value: f64| (value * 1000.0).round() / 1000.0;
        Network {
            bytes: self.bytes,
            seconds: round(seconds),
            megabytes_per_second: round(self.bytes as f64 / 1e6 / seconds.max(1e-6)),
            connections: self.connections,
        }
    }

    /// Plain HTTP is acceptable only for bytes checked against an MD5 that was
    /// obtained separately.
    fn may_use_http(target: &Target<'_>) -> bool {
        target.md5.is_some() && target.url.starts_with("https://ftp.sra.ebi.ac.uk/")
    }

    pub(super) fn url(&self, target: &Target<'_>) -> String {
        match target.url.strip_prefix("https://") {
            Some(rest) if self.plain_http => format!("http://{rest}"),
            _ => target.url.to_owned(),
        }
    }

    pub(super) fn after_failure(&mut self, target: &Target<'_>) {
        // A server that limits connections gets fewer of them.
        self.parts = (self.parts / 2).max(1);
        self.failed = true;
        if Self::may_use_http(target) {
            self.plain_http = !self.plain_http;
            if self.plain_http {
                tracing::warn!(
                    url = target.url,
                    "HTTPS failed; trying HTTP. The MD5 from ENA is still checked"
                );
            }
        }
    }
}

/// Whether two addresses name the same file, apart from HTTP or HTTPS.
pub(super) fn same_location(left: &str, right: &str) -> bool {
    let location = |url: &str| url.split_once("://").map(|(_, rest)| rest.to_owned());
    left == right || location(left).is_some_and(|left| Some(left) == location(right))
}
