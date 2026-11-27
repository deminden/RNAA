//! Native and AnnData fixtures for the Python and R reader checks.
use anyhow::Result;
use rnaa_formats::{
    anndata::write_h5ad,
    matrix_h5::{MatrixKind, MatrixPlan, MatrixReader, MatrixWriter},
};
use rnaa_runtime::Fence;
use std::{fs, path::Path};

pub(super) fn write(directory: &Path) -> Result<()> {
    fs::create_dir_all(directory)?;
    let rows = (0..4).map(|r| format!("gene{r}")).collect::<Vec<_>>();
    let columns = (0..3).map(|c| format!("S{c}")).collect::<Vec<_>>();
    let annotations = [
        ("A1BG", "protein_coding"),
        ("MALAT1", "lncRNA"),
        ("", ""),
        ("MT-ND1", "protein_coding"),
    ];
    let fence = &Fence::never();
    for (name, kind) in [
        ("counts", MatrixKind::Counts),
        ("expression", MatrixKind::Expression),
    ] {
        let path = directory.join(format!("{name}.h5"));
        let plan = MatrixPlan::from_labels(kind, &rows, &columns, Some(&annotations))?;
        let mut writer = MatrixWriter::create(&path, plan, plan.output_bytes, fence)?;
        for r in 0..4_u32 {
            if kind == MatrixKind::Counts {
                writer.push_u32(&[10 * r, 10 * r + 1, 10 * r + 2], fence)?;
            } else {
                let r = f64::from(r);
                writer.push_f64(&[r, r + 0.25, r + 0.5], fence)?;
            }
        }
        writer.finish(&rows, &columns, Some(&annotations), fence)?;
        let reader = MatrixReader::open(fs::File::open(path)?, None, fence)?;
        write_h5ad(
            &reader,
            fs::File::create(directory.join(format!("{name}.h5ad")))?,
            fence,
        )?;
    }
    Ok(())
}
