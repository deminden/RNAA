//! Convert a native RNAA counts or expression matrix to AnnData:
//!
//!     cargo run -p rnaa-formats --example to_h5ad -- matrix.h5 matrix.h5ad
//!
//! `rnaa export --format h5ad` does the same for sealed project matrices.
use anyhow::{Context, Result};
use rnaa_formats::{anndata::write_h5ad, matrix_h5::MatrixReader};

fn main() -> Result<()> {
    let mut args = std::env::args().skip(1);
    let input = args.next().context("usage: to_h5ad IN.h5 OUT.h5ad")?;
    let output = args.next().context("usage: to_h5ad IN.h5 OUT.h5ad")?;
    let reader = MatrixReader::from_frozen_file(std::fs::File::open(input)?, &|| Ok(()))?;
    let (genes, samples) = write_h5ad(&reader, std::fs::File::create(output)?, &|| Ok(()))?;
    println!("{genes} genes x {samples} samples");
    Ok(())
}
