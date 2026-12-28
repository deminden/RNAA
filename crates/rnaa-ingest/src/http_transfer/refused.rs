//! A server that answers without the file.
use super::*;

/// A server answered, but not with the file.
#[derive(Debug)]
pub(crate) struct Refused {
    pub url: String,
    pub status: u16,
}

impl Refused {
    pub(super) fn error(url: &str, status: StatusCode) -> anyhow::Error {
        let refused = Self {
            url: url.into(),
            status: status.as_u16(),
        };
        if refused.is_final() {
            let error = anyhow::Error::new(refused);
            rnaa_storage::error::tag(error, rnaa_storage::error::Condition::InvalidInput)
        } else {
            refused.into()
        }
    }

    /// Whether asking again is pointless. ENA answers 403 to too many connections,
    /// but NCBI and its copy on AWS do so for files that are not public.
    pub(super) fn is_final(&self) -> bool {
        match self.status {
            404 | 410 => true,
            403 => Url::parse(&self.url).is_ok_and(|url| {
                url.host_str().is_some_and(|host| {
                    host.ends_with(".ncbi.nlm.nih.gov") || host.ends_with(".amazonaws.com")
                })
            }),
            _ => false,
        }
    }
}

impl std::fmt::Display for Refused {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let status = StatusCode::from_u16(self.status)
            .map_or_else(|_| self.status.to_string(), |status| status.to_string());
        write!(
            f,
            "HTTP download failed for {} with status {status}",
            self.url
        )
    }
}

impl std::error::Error for Refused {}
