//! Native matrix random access starts only after consumed-byte authentication.
use anyhow::{Context, Result, bail};
use rnaa_core::{
    ManifestArtifact,
    resources::{DiskRequest, ResourceRequest},
};
use rnaa_formats::matrix_h5::MatrixReader;
use std::{
    io::Read,
    path::{Path, PathBuf},
};

/// Matches the existing bounded startup/cache matrix envelope. Larger matrices
/// use an admitted disk-backed copy instead of retaining their complete bytes.
pub const MEMORY_COPY_BYTES: u64 = 16 * 1024 * 1024;

pub fn is_hdf5(path: &Path) -> bool {
    path.extension().is_some_and(|ext| ext == "h5")
}

/// The index enumerator briefly holds both raw and curated chunk records. The
/// native source guard bounds their count by physical bytes / one u32 chunk;
/// this allowance is deliberately larger than those vectors plus parser caches.
pub fn inspection_memory(bytes: u64) -> Result<u64> {
    (64_u64 * 1024 * 1024)
        .checked_add(bytes / 64)
        .context("matrix inspection memory overflow")
}
/// Only physical metadata is observed before admission. Hashing and HDF parsing
/// happen after the claim, with the exact observed length enforced while hashing.
#[derive(Debug, Clone)]
pub struct MatrixReadAdmission {
    path: PathBuf,
    bytes: u64,
}
impl MatrixReadAdmission {
    pub fn capture(path: &Path) -> Result<Self> {
        rnaa_core::codec_scratch::ensure_scientific_source(path)?;
        Ok(Self {
            path: path.into(),
            bytes: std::fs::metadata(path)?.len(),
        })
    }
    pub fn request(&self) -> Result<ResourceRequest> {
        request_for(&self.path, self.bytes)
    }
    pub fn snapshot_checked(
        &self,
        kind: &str,
        check: &impl Fn() -> Result<()>,
    ) -> Result<ManifestArtifact> {
        ManifestArtifact::snapshot_exact_checked(kind, &self.path, self.bytes, check)
    }
    pub fn bytes(&self) -> u64 {
        self.bytes
    }
}
fn request_for(path: &Path, bytes: u64) -> Result<ResourceRequest> {
    let hdf = is_hdf5(path);
    Ok(ResourceRequest {
        cpu_threads: 1,
        memory_bytes: if hdf {
            inspection_memory(bytes)?
        } else {
            64 * 1024 * 1024
        },
        disks: scratch_request(path, bytes).into_iter().collect(),
    })
}
pub fn inspection_request(input: &ManifestArtifact) -> Result<ResourceRequest> {
    rnaa_core::codec_scratch::ensure_scientific_source(Path::new(&input.path))?;
    request_for(Path::new(&input.path), input.bytes)
}
fn scratch_request(path: &Path, bytes: u64) -> Option<DiskRequest> {
    (is_hdf5(path) && bytes > MEMORY_COPY_BYTES).then(|| DiskRequest {
        path: std::env::temp_dir(),
        bytes,
    })
}
pub fn scratch_bytes(input: &ManifestArtifact) -> u64 {
    scratch_request(Path::new(&input.path), input.bytes).map_or(0, |request| request.bytes)
}
pub fn scratch_disks(input: &ManifestArtifact) -> Vec<DiskRequest> {
    scratch_request(Path::new(&input.path), input.bytes)
        .into_iter()
        .collect()
}

/// Admission must cover inspection memory and the complete private file's disk
/// lifetime. `MatrixReader` owns that file, never a mutable project-path handle.
pub fn open_hdf5(
    input: &ManifestArtifact,
    check: &impl Fn() -> Result<()>,
) -> Result<MatrixReader> {
    rnaa_core::codec_scratch::ensure_scientific_source(Path::new(&input.path))?;
    if input.bytes <= MEMORY_COPY_BYTES {
        let mut source = input.reader_checked(check)?;
        let mut bytes = Vec::new();
        bytes.try_reserve_exact(
            input
                .bytes
                .try_into()
                .context("matrix copy exceeds address space")?,
        )?;
        let mut buffer = [0_u8; 64 * 1024];
        loop {
            check()?;
            let count = source.read(&mut buffer)?;
            if count == 0 {
                break;
            }
            if bytes.len() as u64 + count as u64 > input.bytes {
                bail!("matrix grew beyond its bounded private-copy allowance");
            }
            bytes.extend_from_slice(&buffer[..count]);
            rnaa_runtime::metrics::add(
                rnaa_runtime::metrics::Counter::PrivateCopyBytes,
                count as u64,
            );
        }
        source.finish()?;
        MatrixReader::from_frozen_bytes(bytes, check)
    } else {
        MatrixReader::from_frozen_file(crate::frozen_hdf5::freeze(input, check)?, check)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rnaa_formats::matrix_h5::{MatrixKind, MatrixPlan, MatrixWriter};

    fn matrix(path: &Path, rows: usize, columns: usize) -> Result<()> {
        let row_ids: Vec<_> = (0..rows).map(|i| format!("gene{i}")).collect();
        let col_ids: Vec<_> = (0..columns).map(|i| format!("sample{i}")).collect();
        let plan = MatrixPlan::new(
            rows as u64,
            columns as u64,
            MatrixKind::Expression,
            false,
            MatrixPlan::labels_size(&row_ids, &col_ids, None)?,
        )?;
        let mut writer = MatrixWriter::create(path, plan, plan.output_bytes, &|| Ok(()))?;
        let row = vec![1.25; columns];
        for _ in 0..rows {
            writer.push_f64(&row, &|| Ok(()))?;
        }
        writer.finish(&row_ids, &col_ids, None, &|| Ok(()))
    }

    #[test]
    fn memory_and_disk_copies_authenticate_then_isolate_random_access() -> Result<()> {
        let root = tempfile::tempdir()?;
        for (rows, columns, disk) in [(2, 2, false), (2048, 1024, true)] {
            let path = root.path().join("matrix.h5");
            matrix(&path, rows, columns)?;
            let admission = MatrixReadAdmission::capture(&path)?;
            let request = admission.request()?;
            let witness = admission.snapshot_checked("MATRIX", &|| Ok(()))?;
            assert_eq!(request.cpu_threads, 1);
            assert_eq!(request.memory_bytes, inspection_memory(witness.bytes)?);
            assert_eq!(!request.disks.is_empty(), disk);
            assert_eq!(
                scratch_bytes(&witness),
                if disk { witness.bytes } else { 0 }
            );
            let reader = open_hdf5(&witness, &|| Ok(()))?;
            std::fs::write(&path, b"replaced after authentication")?;
            assert_eq!(
                reader.row_values(rows as u64 - 1, &|| Ok(()))?,
                vec![1.25; columns]
            );
            assert!(!witness.matches_file()?);
            assert!(open_hdf5(&witness, &|| Ok(())).is_err());
        }
        Ok(())
    }

    #[test]
    fn growth_while_waiting_is_rejected_before_hdf5_copy_or_decode() -> Result<()> {
        let root = tempfile::tempdir()?;
        let path = root.path().join("matrix.h5");
        std::fs::write(&path, b"small admitted observation")?;
        let admission = MatrixReadAdmission::capture(&path)?;
        let file = std::fs::OpenOptions::new().write(true).open(&path)?;
        file.set_len(MEMORY_COPY_BYTES + 1)?;
        assert!(admission.snapshot_checked("MATRIX", &|| Ok(())).is_err());
        assert!(
            admission.request()?.disks.is_empty(),
            "the original claim must remain the small one"
        );
        Ok(())
    }
}
