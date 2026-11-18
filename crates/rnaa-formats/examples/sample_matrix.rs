//! Write a small native matrix for checking the reader snippets in
//! `docs/reading-matrices.md`:
//!
//!     cargo run -p rnaa-formats --example sample_matrix -- out.h5 [counts|expression]
//!
//! Rows are `gene0..gene3` (annotated with symbols and biotypes), columns are
//! `S0..S2`, and the value at row r, column c is `10 * r + c` (counts) or
//! `r + c / 4` (expression).
use anyhow::{Context, Result, bail};
use rnaa_formats::matrix_h5::{MatrixKind, MatrixPlan, MatrixWriter};

fn main() -> Result<()> {
    let mut args = std::env::args().skip(1);
    let path = args
        .next()
        .context("usage: sample_matrix OUT.h5 [counts|expression]")?;
    let kind = match args.next().as_deref().unwrap_or("counts") {
        "counts" => MatrixKind::Counts,
        "expression" => MatrixKind::Expression,
        other => bail!("unknown matrix kind {other}"),
    };
    let rows = (0..4).map(|r| format!("gene{r}")).collect::<Vec<_>>();
    let columns = (0..3).map(|c| format!("S{c}")).collect::<Vec<_>>();
    let annotations = [
        ("A1BG", "protein_coding"),
        ("MALAT1", "lncRNA"),
        ("", ""),
        ("MT-ND1", "protein_coding"),
    ];
    let labels = MatrixPlan::labels_size(&rows, &columns, Some(&annotations))?;
    let plan = MatrixPlan::new(4, 3, kind, true, labels)?;
    let mut writer = MatrixWriter::create(path.as_ref(), plan, plan.output_bytes, &|| Ok(()))?;
    for r in 0..4_u32 {
        if kind == MatrixKind::Counts {
            writer.push_u32(&[10 * r, 10 * r + 1, 10 * r + 2], &|| Ok(()))?;
        } else {
            let r = f64::from(r);
            writer.push_f64(&[r, r + 0.25, r + 0.5], &|| Ok(()))?;
        }
    }
    writer.finish(&rows, &columns, Some(&annotations), &|| Ok(()))
}
