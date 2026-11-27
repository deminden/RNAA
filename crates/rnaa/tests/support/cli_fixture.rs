//! Small compressed inputs for native workflow integration tests.
use flate2::{Compression, write::GzEncoder};

use std::{fs, io::Write, path::Path};

pub fn write_gzip(path: &Path, contents: impl AsRef<[u8]>) {
    let file = fs::File::create(path).expect("failed to create gzip fixture");
    let mut encoder = GzEncoder::new(file, Compression::default());
    encoder
        .write_all(contents.as_ref())
        .expect("failed to write gzip fixture");
    encoder.finish().expect("failed to finish gzip fixture");
}
