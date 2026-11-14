//! Authenticated legacy text -> canonical HDF5 conversion primitives.
//!
//! These produce privately staged derived data, never a replacement for the
//! original artifact or a new scientific fit. The project maintenance layer must
//! authenticate the original generation and durably publish a separate receipt.
mod admission;
pub mod projection;
mod semantic;
mod text;
mod writer;

use anyhow::{Context, Result, bail};
pub use rnaa_core::generations::representations::{ConversionKind, ConversionReceipt};
use rnaa_core::{
    ManifestArtifact,
    resources::{DiskRequest, ResourceRequest, ResourceReservation},
};
use rnaa_formats::{
    matrix_h5::{MatrixKind, MatrixPlan},
    table_h5::TableKind,
};
use std::path::Path;

const BASE_MEMORY: u64 = 64 * 1024 * 1024;
const STAGING_BYTES: u64 = 64 * 1024;

/// Selected from authenticated producer evidence, never guessed from names that
/// could also be valid sample IDs in a plain matrix.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TextLayout {
    Plain,
    GeneAnnotations,
}
trait FormatContract {
    fn for_input(input: &ManifestArtifact) -> Result<Self>
    where
        Self: Sized;
    fn matrix(self) -> Option<MatrixKind>;
    fn table(self) -> Option<TableKind>;
    fn tag(self) -> u8;
}
impl FormatContract for ConversionKind {
    fn for_input(input: &ManifestArtifact) -> Result<Self> {
        let kind = match input.kind.as_str() {
            "ABUNDANCE_TSV" => Self::Quant,
            "COUNTS" => Self::Counts,
            "NORM_COUNTS" | "VST" | "ADJUSTED_MATRIX" | "SELECTED_MATRIX" => Self::Expression,
            "CORR_DENSE" => Self::DenseCorrelation,
            "DE_TABLE" => Self::DeResults,
            "SIZE_FACTORS" => Self::SizeFactors,
            _ => bail!("artifact role does not have a retained text conversion contract"),
        };
        let extension = Path::new(&input.path).extension().and_then(|s| s.to_str());
        if !matches!(extension, Some("tsv"))
            && !(kind == Self::SizeFactors && extension == Some("csv"))
        {
            bail!("retained conversion requires an original TSV or size-factor CSV artifact");
        }
        Ok(kind)
    }
    fn matrix(self) -> Option<MatrixKind> {
        match self {
            Self::Counts => Some(MatrixKind::Counts),
            Self::Expression => Some(MatrixKind::Expression),
            Self::DenseCorrelation => Some(MatrixKind::DenseCorrelation),
            _ => None,
        }
    }
    fn table(self) -> Option<TableKind> {
        match self {
            Self::DeResults => Some(TableKind::DeResults),
            Self::SizeFactors => Some(TableKind::SizeFactors),
            _ => None,
        }
    }
    fn tag(self) -> u8 {
        match self {
            Self::Quant => 1,
            Self::Counts => 2,
            Self::Expression => 3,
            Self::DenseCorrelation => 4,
            Self::DeResults => 5,
            Self::SizeFactors => 6,
        }
    }
}

/// Fixed-size scan results; no decoded source table survives an admission wait.
#[derive(Debug, Clone)]
pub struct TextInspection {
    source: ManifestArtifact,
    kind: ConversionKind,
    delimiter: u8,
    layout: TextLayout,
    extent: text::Extent,
}
impl TextInspection {
    pub fn request(input: &ManifestArtifact) -> Result<ResourceRequest> {
        ConversionKind::for_input(input)?;
        Ok(ResourceRequest {
            cpu_threads: 1,
            memory_bytes: BASE_MEMORY,
            disks: vec![DiskRequest {
                path: std::env::temp_dir(),
                bytes: input.bytes.max(1),
            }],
        })
    }
    pub fn capture(
        input: &ManifestArtifact,
        layout: TextLayout,
        work: &ResourceReservation,
        project: &Path,
        check: &impl Fn() -> Result<()>,
    ) -> Result<Self> {
        let request = Self::request(input)?;
        admission::validate(work, project, &request)?;
        check()?;
        let kind = ConversionKind::for_input(input)?;
        if layout == TextLayout::GeneAnnotations
            && matches!(kind, ConversionKind::Quant | ConversionKind::SizeFactors)
        {
            bail!("this retained artifact role has no gene-annotation layout");
        }
        let delimiter = if Path::new(&input.path)
            .extension()
            .is_some_and(|s| s == "csv")
        {
            b','
        } else {
            b'\t'
        };
        let file = crate::frozen_hdf5::freeze(input, check)?;
        let extent = text::extent(file, delimiter, check)?;
        if extent.records < 2 {
            bail!("retained text contains no data rows");
        }
        Ok(Self {
            source: input.clone(),
            kind,
            delimiter,
            layout,
            extent,
        })
    }
    pub fn planning_request(&self) -> Result<ResourceRequest> {
        let memory = self
            .extent
            .max_record_bytes
            .checked_mul(8)
            // Includes both CSV records, copied header axes, per-field offsets,
            // parsed values and independent-reader row buffers.
            .and_then(|n| n.checked_add(self.extent.max_fields.checked_mul(256)?))
            .and_then(|n| n.checked_add(BASE_MEMORY))
            .context("text conversion parsing memory overflow")?;
        Ok(ResourceRequest {
            memory_bytes: memory,
            ..Self::request(&self.source)?
        })
    }
    pub fn plan(
        &self,
        work: &ResourceReservation,
        project: &Path,
        check: &impl Fn() -> Result<()>,
    ) -> Result<ConversionPlan> {
        admission::validate(work, project, &self.planning_request()?)?;
        let file = crate::frozen_hdf5::freeze(&self.source, check)?;
        let summary = text::visit(file, self, check, |_, _| Ok(()))?;
        Ok(ConversionPlan {
            inspection: self.clone(),
            summary,
        })
    }
}

#[derive(Debug, Clone)]
pub struct ConversionPlan {
    inspection: TextInspection,
    summary: semantic::Summary,
}
impl ConversionPlan {
    pub fn kind(&self) -> ConversionKind {
        self.inspection.kind
    }
    pub fn source(&self) -> &ManifestArtifact {
        &self.inspection.source
    }
    pub fn rows(&self) -> u64 {
        self.summary.rows
    }
    pub fn columns(&self) -> u64 {
        self.summary.columns
    }
    pub fn semantic_sha256(&self) -> &str {
        &self.summary.sha256
    }
    fn matrix_plan(&self) -> Result<Option<MatrixPlan>> {
        self.kind()
            .matrix()
            .map(|kind| {
                MatrixPlan::new(
                    self.rows(),
                    self.columns(),
                    kind,
                    self.summary.annotated,
                    self.summary.label_bytes,
                )
            })
            .transpose()
    }
    pub fn request(&self, staging_directory: &Path) -> Result<ResourceRequest> {
        let mut request = self.inspection.planning_request()?;
        let labels = self
            .summary
            .label_bytes
            .checked_mul(8)
            .context("conversion label memory overflow")?;
        let rows = self
            .rows()
            .checked_mul(512)
            .context("conversion row memory overflow")?;
        let matrix = self.matrix_plan()?;
        let writer = matrix.map_or(Ok(BASE_MEMORY), MatrixPlan::working_bytes)?;
        let output = self.output_bytes()?;
        // Source decoding finishes before independent HDF5 verification starts.
        // The latter authenticates a second private copy, never a mutable path.
        request.disks[0].bytes = self.source().bytes.max(output).max(1);
        request.memory_bytes = request
            .memory_bytes
            .checked_add(labels)
            .and_then(|n| n.checked_add(rows))
            .and_then(|n| n.checked_add(writer))
            .and_then(|n| n.checked_add(output / 64))
            .context("conversion working memory overflow")?;
        request.disks.push(DiskRequest {
            path: staging_directory.into(),
            bytes: output
                .checked_add(STAGING_BYTES)
                .context("conversion staging disk overflow")?,
        });
        Ok(request)
    }
    pub fn output_bytes(&self) -> Result<u64> {
        if let Some(plan) = self.matrix_plan()? {
            return Ok(plan.output_bytes);
        }
        self.rows()
            .checked_mul(128)
            .and_then(|n| n.checked_add(self.summary.label_bytes.checked_mul(3)?))
            .and_then(|n| n.checked_add(2 * 1024 * 1024))
            .context("conversion output size overflow")
    }
    /// All decode/write/independent-read work is inside the supplied allowance.
    /// The returned staging owner borrows it until publication or cancellation.
    pub fn convert<'a>(
        &self,
        work: &'a ResourceReservation,
        project: &Path,
        staging_directory: &Path,
        check: &impl Fn() -> Result<()>,
    ) -> Result<VerifiedConversion<'a>> {
        admission::validate(work, project, &self.request(staging_directory)?)?;
        let source = crate::frozen_hdf5::freeze(self.source(), check)?;
        let directory = tempfile::Builder::new()
            .prefix("retained-format-")
            .tempdir_in(staging_directory)?;
        let path = directory.path().join("values.h5");
        let observed = writer::convert(source, self, &path, check)?;
        if observed != self.summary {
            bail!("retained text differs from its planned semantic witness");
        }
        check()?;
        let derived = ManifestArtifact::snapshot_checked(
            if self.kind() == ConversionKind::Quant {
                "ABUNDANCE_H5"
            } else {
                &self.source().kind
            },
            &path,
            check,
        )?;
        if derived.bytes > self.output_bytes()? {
            bail!("converted HDF5 exceeded its planned output allowance");
        }
        let verified = semantic::read_hdf5(
            crate::frozen_hdf5::freeze(&derived, check)?,
            self.kind(),
            check,
        )?;
        if verified != self.summary {
            bail!("converted HDF5 values differ from the original text contract");
        }
        if !self.source().matches_file_checked(check)? {
            bail!("original artifact changed before derived publication");
        }
        if !derived.matches_file_checked(check)? {
            bail!("derived staging file changed after verification");
        }
        check()?;
        Ok(VerifiedConversion {
            receipt: ConversionReceipt {
                contract: "rnaa-retained-text-to-hdf5-v1".into(),
                converter_version: env!("CARGO_PKG_VERSION").into(),
                dependency_lock_sha256: crate::engines::DEPENDENCY_LOCK_SHA256.into(),
                converter_build_sha256: crate::engines::RETAINED_CONVERTER_BUILD_SHA256.into(),
                kind: self.kind(),
                source: self.source().clone(),
                derived,
                rows: self.rows(),
                columns: self.columns(),
                annotated: self.summary.annotated,
                semantic_sha256: self.summary.sha256.clone(),
            },
            _request: self.request(staging_directory)?,
            _output_limit: self.output_bytes()?,
            _directory: directory,
            _work: work,
        })
    }
}

pub struct VerifiedConversion<'a> {
    receipt: ConversionReceipt,
    _request: ResourceRequest,
    _output_limit: u64,
    _directory: tempfile::TempDir,
    _work: &'a ResourceReservation,
}
impl VerifiedConversion<'_> {
    pub fn publish(
        &self,
        source: &rnaa_core::generations::representations::RepresentationSource<'_>,
        check: &impl Fn() -> Result<()>,
    ) -> Result<rnaa_core::generations::representations::PublishedRepresentation> {
        source.publish_verified(self, check)
    }

    pub fn receipt(&self) -> &ConversionReceipt {
        &self.receipt
    }
}

impl rnaa_core::generations::representations::VerifiedRepresentation for VerifiedConversion<'_> {
    fn receipt(&self) -> &ConversionReceipt {
        &self.receipt
    }
    fn work(&self) -> &ResourceReservation {
        self._work
    }
    fn request(&self) -> ResourceRequest {
        self._request.clone()
    }
    fn maximum_output_bytes(&self) -> u64 {
        self._output_limit
    }
    fn reauthenticate(&self, check: &dyn Fn() -> Result<()>) -> Result<()> {
        if !self.receipt.source.matches_file_checked(check)?
            || !self.receipt.derived.matches_file_checked(check)?
        {
            bail!("verified conversion source or staged bytes changed before publication");
        }
        check()
    }
}

#[cfg(test)]
mod tests;
