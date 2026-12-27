//! HTTP clients with TLS from graviola, which needs no C library.
use anyhow::{Result, ensure};
use reqwest::blocking::{Client, ClientBuilder};
use std::sync::OnceLock;

/// The processor features that graviola checks before its first operation.
fn missing_feature() -> Option<&'static str> {
    macro_rules! first_missing {
        ($detected:ident: $($feature:tt)*) => {
            [$(($feature, std::arch::$detected!($feature))),*]
                .into_iter()
                .find_map(|(name, present)| (!present).then_some(name))
        };
    }
    #[cfg(target_arch = "x86_64")]
    return first_missing!(
        is_x86_feature_detected: "aes" "ssse3" "avx" "avx2" "adx" "bmi2" "pclmulqdq"
    );
    #[cfg(target_arch = "aarch64")]
    return first_missing!(is_aarch64_feature_detected: "neon" "aes" "pmull" "sha2");
}

/// A client builder. Set the time limits that suit the requests.
pub(crate) fn client() -> Result<ClientBuilder> {
    static MISSING: OnceLock<Option<&str>> = OnceLock::new();
    let missing = MISSING.get_or_init(|| {
        let missing = missing_feature();
        if missing.is_none() {
            // Another library of the process may have chosen a provider first.
            let _ = rustls_graviola::default_provider().install_default();
        }
        missing
    });
    ensure!(
        missing.is_none(),
        "encrypted connections need a processor with the {} instructions (from about 2015 or \
         later); download the reads and the reference on another computer and add the files",
        missing.unwrap_or_default()
    );
    Ok(Client::builder())
}
