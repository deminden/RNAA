//! Explicit format selection for a live logical/physical view. Content-addressed
//! blob names have no format extension and never determine scientific roles.
use super::*;
use rnaa_core::generations::representations::{RepresentationReadPlan, RepresentationReadView};
use std::io::{Seek, SeekFrom, Write};

pub fn request(plan: &RepresentationReadPlan) -> Result<ResourceRequest> {
    let mut request = plan.pin_request();
    request.memory_bytes = BASE_MEMORY
        .checked_add(
            plan.original()
                .bytes
                .checked_mul(32)
                .context("representation decoded source size overflow")?,
        )
        .and_then(|m| {
            plan.physical()
                .bytes
                .checked_mul(32)
                .and_then(|physical| m.checked_add(physical))
        })
        .and_then(|m| {
            plan.columns()
                .checked_mul(512)
                .and_then(|row| m.checked_add(row))
        })
        .context("representation projection memory overflow")?;
    request.disks.push(DiskRequest {
        path: plan.private_copy_directory().into(),
        bytes: plan
            .physical()
            .bytes
            .checked_add(STAGING_BYTES)
            .context("representation private-copy size overflow")?,
    });
    Ok(request)
}

/// Writes the original logical table layout. An annotated historical source is
/// still one annotated logical artifact, rather than two invented exports.
pub fn project(
    view: &RepresentationReadView<'_>,
    output: impl Write,
    delimiter: u8,
    check: &impl Fn() -> Result<()>,
) -> Result<(u64, u64)> {
    let file = freeze_verified(view, check)?;
    let checked = || {
        check()?;
        view.plan().validate_locations()
    };
    let conversion = view.conversion();
    let result = if let Some(expected) = conversion.kind.matrix() {
        let reader = rnaa_formats::matrix_h5::MatrixReader::from_frozen_file(file, &checked)?;
        let shape = reader.shape();
        if shape.kind != expected
            || shape.rows != conversion.rows
            || shape.columns != conversion.columns
            || shape.annotated != conversion.annotated
        {
            bail!("representation matrix layout changed before projection");
        }
        reader.export(output, delimiter, conversion.annotated, &checked)?;
        (
            shape.rows,
            1 + shape.columns + if shape.annotated { 2 } else { 0 },
        )
    } else if let Some(expected) = conversion.kind.table() {
        let reader = rnaa_formats::table_h5::TableReader::from_frozen_file(file)?;
        let shape = reader.shape();
        if shape.kind != expected
            || shape.rows != conversion.rows
            || shape.annotated != conversion.annotated
            || expected.columns().len() as u64 != conversion.columns
        {
            bail!("representation table layout changed before projection");
        }
        reader.export(output, delimiter, conversion.annotated, &checked)?;
        (
            shape.rows,
            1 + conversion.columns + if shape.annotated { 2 } else { 0 },
        )
    } else {
        let reader = rnaa_formats::quant_h5::QuantReader::from_frozen_file(file)?;
        if reader.shape().transcripts != conversion.rows
            || conversion.columns != 4
            || conversion.annotated
        {
            bail!("representation abundance layout changed before projection");
        }
        reader.export(output, delimiter, &checked)?;
        (conversion.rows, 5)
    };
    view.verify(check)?;
    Ok(result)
}

/// Independently decode and authenticate retained values without producing an
/// exchange export. Preview/reuse needs the same semantic checks as projection.
pub fn verify(view: &RepresentationReadView<'_>, check: &impl Fn() -> Result<()>) -> Result<()> {
    drop(freeze_verified(view, check)?);
    view.verify(check)
}

pub(crate) fn freeze_verified(
    view: &RepresentationReadView<'_>,
    check: &impl Fn() -> Result<()>,
) -> Result<std::fs::File> {
    view.work_for(request(view.plan())?)?;
    view.verify(check)?;
    let checked = || {
        check()?;
        view.plan().validate_locations()
    };
    let mut file = crate::frozen_hdf5::freeze_in(
        view.physical(),
        view.plan().private_copy_directory(),
        &|file| view.plan().validate_private_file(file),
        &checked,
    )?;
    // Verify exact parsed values, presence bits, axes and labels from the frozen
    // private bytes before writing any export. Decimal round trips are avoided.
    let conversion = view.conversion();
    let values = semantic::read_hdf5(file.try_clone()?, conversion.kind, &checked)?;
    if values.rows != conversion.rows
        || values.columns != conversion.columns
        || values.annotated != conversion.annotated
        || values.sha256 != conversion.semantic_sha256
    {
        bail!("representation values differ from its verified original conversion contract");
    }
    file.seek(SeekFrom::Start(0))?;
    Ok(file)
}
