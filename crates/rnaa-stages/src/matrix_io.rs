//! Native matrix random access starts only after consumed-byte authentication.
use anyhow::Result;
use rnaa_formats::matrix_h5::{MatrixProjection, MatrixReader};
use rnaa_storage::{
    Fence, ManifestArtifact, generations::GenerationMetadataPlan, resources::ResourceRequest,
};
use std::path::{Path, PathBuf};

pub fn is_hdf5(path: &Path) -> bool {
    path.extension().is_some_and(|ext| ext == "h5")
}

/// The index enumerator briefly holds both raw and curated chunk records. The
/// native source guard bounds their count by physical bytes / one u32 chunk;
/// this allowance is deliberately larger than those vectors plus parser caches.
pub const fn inspection_memory(bytes: u64) -> u64 {
    GenerationMetadataPlan::PROCESS_MEMORY_BYTES + inspection_buffer_bytes(bytes)
}

/// Additional reader space when an existing claim already covers the process.
pub const fn inspection_buffer_bytes(bytes: u64) -> u64 {
    bytes / 64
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
        Ok(Self {
            path: path.into(),
            bytes: std::fs::metadata(path)?.len(),
        })
    }
    pub fn request(&self) -> ResourceRequest {
        ResourceRequest::compute(1, inspection_memory(self.native_bytes().unwrap_or(0)))
    }
    pub fn snapshot_checked(&self, kind: &str, fence: &Fence<'_>) -> Result<ManifestArtifact> {
        ManifestArtifact::snapshot_exact_checked(kind, &self.path, self.bytes, fence)
    }
    pub fn bytes(&self) -> u64 {
        self.bytes
    }
    pub fn native_bytes(&self) -> Option<u64> {
        is_hdf5(&self.path).then_some(self.bytes)
    }
}
/// Admission covers inspection memory. The reader pins the authenticated input
/// descriptor for bounded positional reads.
pub fn open_hdf5(input: &ManifestArtifact, fence: &Fence<'_>) -> Result<MatrixReader> {
    let (file, observed) = input.open_verified_file(fence)?;
    MatrixReader::open(file, Some(&observed), fence)
}

pub fn verified_columns_match(
    input: &ManifestArtifact,
    samples: &[String],
    fence: &Fence<'_>,
) -> Result<bool> {
    let reader = open_hdf5(input, fence)?;
    let matches = reader.columns_match(samples, fence)?;
    finish_hdf5(reader, input, fence)?;
    Ok(matches)
}

/// Check both the open descriptor and the source named in the scientific plan.
pub(crate) fn finish_hdf5(
    reader: MatrixReader,
    input: &ManifestArtifact,
    fence: &Fence<'_>,
) -> Result<()> {
    reader.verify_input()?;
    input.require_current(fence, "scientific matrix changed after admission")
}

pub fn inspect_projection(
    input: &ManifestArtifact,
    anndata: bool,
    fence: &Fence<'_>,
) -> Result<MatrixProjection> {
    let (file, observed) = input.open_verified_file(fence)?;
    MatrixProjection::from_verified_file(file, &observed, anndata, fence)
}

#[cfg(test)]
mod tests {
    use super::*;
    use rnaa_formats::matrix_h5::{MatrixKind, MatrixPlan, MatrixWriter};
    use rnaa_storage::error::{Condition, condition};

    fn matrix(path: &Path, rows: usize, columns: usize) -> Result<()> {
        let row_ids: Vec<_> = (0..rows).map(|i| format!("gene{i}")).collect();
        let col_ids: Vec<_> = (0..columns).map(|i| format!("sample{i}")).collect();
        let plan = MatrixPlan::from_labels(MatrixKind::Expression, &row_ids, &col_ids, None)?;
        let mut writer = MatrixWriter::create(path, plan, plan.output_bytes, &Fence::never())?;
        let row = vec![1.25; columns];
        for _ in 0..rows {
            writer.push_f64(&row, &Fence::never())?;
        }
        writer.finish(&row_ids, &col_ids, None, &Fence::never())
    }

    #[test]
    fn authenticated_column_check_requires_the_recorded_order() -> Result<()> {
        let root = tempfile::tempdir()?;
        let path = root.path().join("matrix.h5");
        let fence = &Fence::never();
        matrix(&path, 2, 2)?;
        let witness = ManifestArtifact::snapshot_checked("MATRIX", &path, fence)?;
        let mut samples = ["sample0".into(), "sample1".into()];
        assert!(verified_columns_match(&witness, &samples, fence)?);
        samples.reverse();
        assert!(!verified_columns_match(&witness, &samples, fence)?);
        Ok(())
    }

    #[test]
    fn authenticated_reads_never_return_content_changed_after_opening() -> Result<()> {
        let root = tempfile::tempdir()?;
        for (rows, columns) in [(2, 2), (2048, 1024)] {
            let path = root.path().join("matrix.h5");
            matrix(&path, rows, columns)?;
            let admission = MatrixReadAdmission::capture(&path)?;
            let request = admission.request();
            let witness = admission.snapshot_checked("MATRIX", &Fence::never())?;
            assert_eq!(request.cpu_threads, 1);
            assert_eq!(request.memory_bytes, inspection_memory(witness.bytes));
            assert!(request.disks.is_empty());
            let reader = open_hdf5(&witness, &Fence::never())?;
            std::fs::write(&path, b"replaced after authentication")?;
            let error = reader
                .row_values(rows as u64 - 1, &Fence::never())
                .unwrap_err();
            assert_eq!(condition(&error), Some(Condition::InputChanged));
            assert!(!witness.matches_file()?);
            assert!(open_hdf5(&witness, &Fence::never()).is_err());
        }
        Ok(())
    }

    #[test]
    fn growth_while_waiting_is_rejected_before_hdf5_decode() -> Result<()> {
        let root = tempfile::tempdir()?;
        let path = root.path().join("matrix.h5");
        std::fs::write(&path, b"small admitted observation")?;
        let admission = MatrixReadAdmission::capture(&path)?;
        let file = std::fs::OpenOptions::new().write(true).open(&path)?;
        file.set_len(admission.bytes() + 1)?;
        assert!(
            admission
                .snapshot_checked("MATRIX", &Fence::never())
                .is_err()
        );
        assert!(
            admission.request().disks.is_empty(),
            "the original claim must remain the small one"
        );
        Ok(())
    }
}
