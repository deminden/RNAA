//! SHA-256 from the library that also encrypts the downloads.
//!
//! Processors without instructions for SHA-256, such as many server Xeons, compute
//! it almost twice as fast as with the `sha2` crate, and reads are hashed as they
//! are extracted. The digests are the same.
use ring::digest::{Context, SHA256};
pub use sha2::digest::Digest;
use sha2::digest::{FixedOutput, HashMarker, Output, OutputSizeUser, Reset, Update, consts::U32};

#[derive(Clone)]
pub struct Sha256(Context);

impl Default for Sha256 {
    fn default() -> Self {
        Self(Context::new(&SHA256))
    }
}

impl std::fmt::Debug for Sha256 {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        formatter.write_str("Sha256")
    }
}

impl Update for Sha256 {
    fn update(&mut self, bytes: &[u8]) {
        self.0.update(bytes);
    }
}

impl OutputSizeUser for Sha256 {
    type OutputSize = U32;
}

impl FixedOutput for Sha256 {
    fn finalize_into(self, out: &mut Output<Self>) {
        out.copy_from_slice(self.0.finish().as_ref());
    }
}

impl Reset for Sha256 {
    fn reset(&mut self) {
        *self = Self::default();
    }
}

impl HashMarker for Sha256 {}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn digests_equal_those_of_the_reference_implementation() {
        let bytes: Vec<u8> = (0..200_000_u32).map(|i| ((i * 7) >> 3) as u8).collect();
        for length in [0, 1, 55, 56, 64, 65, 4096, bytes.len()] {
            let bytes = &bytes[..length];
            let mut parts = Sha256::new();
            for part in bytes.chunks(77) {
                Digest::update(&mut parts, part);
            }
            let expected = sha2::Sha256::digest(bytes);
            assert_eq!(parts.finalize(), expected);
            assert_eq!(Sha256::digest(bytes), expected);
        }
    }
}
