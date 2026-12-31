//! Project-backed read ingestion and reference preparation.
#![forbid(unsafe_code)]
#[macro_use(eprintln)]
extern crate rnaa_runtime;

mod bounded_line;
mod config_observation;
mod http_transfer;
mod joined;
#[cfg(test)]
#[path = "../tests/support/run_attempt.rs"]
mod run_attempt;
#[cfg(test)]
mod test_http;
#[cfg(test)]
mod test_resources;
#[cfg(test)]
#[path = "../tests/support/run.rs"]
mod test_support;

pub mod cleanup;
pub mod download;
mod engines;
pub mod extract;
pub mod fastq;
mod http;
pub mod layout;
pub mod local;
pub mod payload_publication;
pub mod preprocess;
pub mod quant;
pub mod refs;
pub mod resolver;

fn metadata_http_client() -> anyhow::Result<reqwest::blocking::Client> {
    use anyhow::Context;

    http::client()?
        // Fail soon when a server or a local firewall never answers.
        .connect_timeout(std::time::Duration::from_secs(15))
        .timeout(std::time::Duration::from_secs(90))
        .build()
        .context("failed to construct HTTP client")
}
