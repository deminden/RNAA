//! Authenticated legacy text -> canonical HDF5 conversion primitives.
//!
//! These produce privately staged derived data, never a replacement for the
//! original artifact or a new scientific fit. The project maintenance layer must
//! authenticate the original generation and durably publish a separate receipt.
mod admission;
mod locations;
pub use locations::ConversionIo;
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
const STAGING_BYTES: u64 = rnaa_core::codec_scratch::JOURNAL_BYTES;

/// Selected from authenticated producer evidence, never guessed from names that
/// could also be valid sample IDs in a plain matrix.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TextLayout {
    Plain,
    GeneAnnotations,
}
trait FormatContract {
    fn matrix(self) -> Option<MatrixKind>;
    fn table(self) -> Option<TableKind>;
    fn tag(self) -> u8;
}
impl FormatContract for ConversionKind {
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
    locations: ConversionIo,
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
    pub fn request_with_io(input: &ManifestArtifact, io: &ConversionIo) -> Result<ResourceRequest> {
        io.validate()?;
        let mut request = Self::request(input)?;
        request.disks[0].path = io.private().into();
        Ok(request)
    }
    pub fn capture(
        input: &ManifestArtifact,
        layout: TextLayout,
        work: &ResourceReservation,
        project: &Path,
        check: &impl Fn() -> Result<()>,
    ) -> Result<Self> {
        Self::capture_with_io(
            input,
            layout,
            work,
            &ConversionIo::capture(project, project)?,
            check,
        )
    }
    pub fn capture_with_io(
        input: &ManifestArtifact,
        layout: TextLayout,
        work: &ResourceReservation,
        io: &ConversionIo,
        check: &impl Fn() -> Result<()>,
    ) -> Result<Self> {
        let request = Self::request_with_io(input, io)?;
        admission::validate(work, io.project(), &request)?;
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
        let file = io.freeze(input, check)?;
        let extent = text::extent(file, delimiter, check)?;
        io.validate()?;
        if extent.records < 2 {
            bail!("retained text contains no data rows");
        }
        Ok(Self {
            locations: io.clone(),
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
            ..Self::request_with_io(&self.source, &self.locations)?
        })
    }
    pub fn plan(
        &self,
        work: &ResourceReservation,
        project: &Path,
        check: &impl Fn() -> Result<()>,
    ) -> Result<ConversionPlan> {
        admission::validate(work, project, &self.planning_request()?)?;
        if std::fs::canonicalize(project)? != self.locations.project() {
            bail!("conversion planning project changed");
        }
        let checked = || {
            check()?;
            self.locations.check_io()
        };
        let file = self.locations.freeze(&self.source, &checked)?;
        let summary = text::visit(file, self, &checked, |_, _| Ok(()))?;
        self.locations.validate()?;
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
    pub fn encoding(&self) -> rnaa_core::generations::representations::RepresentationEncoding<'_> {
        rnaa_core::generations::representations::RepresentationEncoding {
            contract: "rnaa-retained-text-to-hdf5-v1",
            converter_version: env!("CARGO_PKG_VERSION"),
            dependency_lock_sha256: crate::engines::DEPENDENCY_LOCK_SHA256,
            converter_build_sha256: crate::engines::RETAINED_CONVERTER_BUILD_SHA256,
            source: self.source(),
            kind: self.kind(),
            semantic_sha256: self.semantic_sha256(),
            rows: self.rows(),
            columns: self.columns(),
            annotated: self.annotated(),
        }
    }
    pub fn annotated(&self) -> bool {
        self.summary.annotated
    }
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
        self.request_with_io(&self.inspection.locations.with_staging(staging_directory)?)
    }
    pub fn request_with_io(&self, io: &ConversionIo) -> Result<ResourceRequest> {
        self.inspection.locations.inputs_match(io)?;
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
            path: io.staging().into(),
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
        if std::fs::canonicalize(project)? != self.inspection.locations.project() {
            bail!("conversion execution project changed");
        }
        self.convert_with_io(
            work,
            &self.inspection.locations.with_staging(staging_directory)?,
            check,
        )
    }
    pub fn convert_with_io<'a>(
        &self,
        work: &'a ResourceReservation,
        io: &ConversionIo,
        check: &impl Fn() -> Result<()>,
    ) -> Result<VerifiedConversion<'a>> {
        let request = self.request_with_io(io)?;
        admission::validate(work, io.project(), &request)?;
        let checked = || {
            check()?;
            io.check_io()
        };
        let source = io.freeze(self.source(), &checked)?;
        let output = io.output(work, self.output_bytes()?)?;
        let path = output.path().join("values.h5");
        let writing = || {
            checked()?;
            output.validate(&path)
        };
        let observed =
            writer::convert(source, self, &path, &|file| output.created(file), &writing)?;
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
            &writing,
        )?;
        if derived.bytes > self.output_bytes()? {
            bail!("converted HDF5 exceeded its planned output allowance");
        }
        let verified = semantic::read_hdf5(io.freeze(&derived, &writing)?, self.kind(), &writing)?;
        if verified != self.summary {
            bail!("converted HDF5 values differ from the original text contract");
        }
        if !self.source().matches_file_checked(&writing)? {
            bail!("original artifact changed before derived publication");
        }
        if !derived.matches_file_checked(&writing)? {
            bail!("derived staging file changed after verification");
        }
        writing()?;
        output.finish(&path)?;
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
            _request: request,
            _output_limit: self.output_bytes()?,
            _io: output,
            _work: work,
        })
    }
}

pub struct VerifiedConversion<'a> {
    receipt: ConversionReceipt,
    _request: ResourceRequest,
    _output_limit: u64,
    _io: locations::StagedIo<'a>,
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
        self._io.finish(Path::new(&self.receipt.derived.path))?;
        let checked = || {
            check()?;
            self._io.validate(Path::new(&self.receipt.derived.path))
        };
        checked()?;
        if !self.receipt.source.matches_file_checked(&checked)?
            || !self.receipt.derived.matches_file_checked(&checked)?
        {
            bail!("verified conversion source or staged bytes changed before publication");
        }
        check()
    }
}

#[cfg(test)]
mod tests;
