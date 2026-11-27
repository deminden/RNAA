//! Standardized first-component scores with reproducible sign and tied-space policy.
use anyhow::{Result, bail};
use nalgebra::{DMatrix, DVector, SymmetricEigen};
use ndarray::ArrayView2;
use rnaa_runtime::Fence;
use serde::Serialize;

#[derive(Debug, Serialize)]
pub struct ModuleScore {
    pub values: Vec<f64>,
    pub variance_explained: f64,
    pub leading_multiplicity: usize,
    pub orientation: &'static str,
}

/// Rows are module genes, columns are samples. Every gene must be variable.
/// Scores have mean zero and sample variance one. A tied leading eigenspace uses
/// the first nonzero projection of a canonical sample axis before sign alignment.
pub fn standardized_module_score(
    rows: &[impl AsRef<[f64]>],
    fence: &Fence<'_>,
) -> Result<ModuleScore> {
    fence.poll()?;
    let samples = rows.first().map_or(0, |row| row.as_ref().len());
    if rows.len() < 2 || samples < 3 {
        bail!("module PCA requires at least two genes and three samples");
    }
    let mut standardized = DMatrix::zeros(samples, rows.len());
    let mut average = DVector::<f64>::zeros(samples);
    for (gene, row) in rows.iter().enumerate() {
        fence.check()?;
        let row = row.as_ref();
        if row.len() != samples || row.iter().any(|value| !value.is_finite()) {
            bail!("module PCA rows must have equal length and finite values");
        }
        let scale = row.iter().map(|value| value.abs()).fold(0.0_f64, f64::max);
        if scale == 0.0 {
            bail!("module PCA cannot include a constant gene");
        }
        let mut centered = DVector::from_iterator(samples, row.iter().map(|value| value / scale));
        let mean = centered.iter().sum::<f64>() / samples as f64;
        centered.add_scalar_mut(-mean);
        let norm = centered.norm();
        if norm == 0.0 || !norm.is_finite() {
            bail!("module PCA cannot include a constant or numerically degenerate gene");
        }
        centered *= ((samples - 1) as f64).sqrt() / norm;
        average += &centered;
        standardized.set_column(gene, &centered);
    }
    let (mut score, variance_explained, leading_multiplicity) =
        leading_component(&standardized, fence)?;
    let alignment = score.dot(&average);
    let orientation = if alignment.abs() > 64.0 * f64::EPSILON * average.norm() * score.norm() {
        if alignment < 0.0 {
            score *= -1.0;
        }
        "along_standardized_average"
    } else {
        let largest_coordinate = score
            .iter()
            .map(|value| value.abs())
            .fold(0.0_f64, f64::max);
        let coordinate_tolerance = largest_coordinate * 64.0 * f64::EPSILON * samples as f64;
        let anchor = score
            .iter()
            .position(|value| value.abs() >= largest_coordinate - coordinate_tolerance)
            .unwrap();
        if score[anchor] < 0.0 {
            score *= -1.0;
        }
        "first_maximal_sample_coordinate_positive"
    };
    let mean = score.iter().sum::<f64>() / samples as f64;
    score.add_scalar_mut(-mean);
    score *= ((samples - 1) as f64).sqrt() / score.norm();
    Ok(ModuleScore {
        values: score.iter().copied().collect(),
        variance_explained,
        leading_multiplicity,
        orientation,
    })
}

/// Return a sample-space axis from the smaller symmetric eigenproblem.
fn leading_component(
    standardized: &DMatrix<f64>,
    fence: &Fence<'_>,
) -> Result<(DVector<f64>, f64, usize)> {
    let samples = standardized.nrows();
    let gene_space = standardized.ncols() < samples;
    fence.poll()?;
    // The original columns are contiguous sample vectors. View the same
    // storage as row-major gene rows and transpose it through strides.
    let genes = standardized.ncols();
    let gene_rows = ArrayView2::from_shape((genes, samples), standardized.as_slice())?;
    let gram = if gene_space {
        gene_rows.dot(&gene_rows.t())
    } else {
        gene_rows.t().dot(&gene_rows)
    };
    let dimension = genes.min(samples);
    let gram = DMatrix::from_fn(dimension, dimension, |row, column| gram[(row, column)]);
    let trace = gram.trace();
    fence.poll()?;
    let eig = SymmetricEigen::try_new(gram, 1e-14, 20_000)
        .ok_or_else(|| anyhow::anyhow!("module PCA eigendecomposition did not converge"))?;
    fence.poll()?;
    let largest = eig
        .eigenvalues
        .iter()
        .copied()
        .fold(f64::NEG_INFINITY, f64::max);
    if !largest.is_finite() || largest <= 0.0 {
        bail!("module PCA has no positive finite component");
    }
    let tolerance = 64.0 * f64::EPSILON * samples as f64 * largest;
    let leading = eig
        .eigenvalues
        .iter()
        .enumerate()
        .filter_map(|(i, value)| (largest - *value <= tolerance).then_some(i))
        .collect::<Vec<_>>();
    // Lift gene-space axes into sample space. The singular value rescales
    // each lifted vector to unit length, including a tied leading basis.
    let mut sample_axes = leading
        .iter()
        .map(|&i| {
            let axis = eig.eigenvectors.column(i);
            if gene_space {
                (standardized * axis) / eig.eigenvalues[i].sqrt()
            } else {
                axis.into_owned()
            }
        })
        .collect::<Vec<_>>();
    let score = if leading.len() == 1 {
        sample_axes.pop().expect("one leading axis")
    } else {
        let mut selected = None;
        for axis in 0..samples {
            fence.poll()?;
            let mut projection = DVector::zeros(samples);
            for vector in &sample_axes {
                projection += vector * vector[axis];
            }
            if projection.norm() > 64.0 * f64::EPSILON * samples as f64 {
                selected = Some(projection.normalize());
                break;
            }
        }
        selected
            .ok_or_else(|| anyhow::anyhow!("module PCA leading eigenspace has no stable axis"))?
    };
    Ok((score, (largest / trace).clamp(0.0, 1.0), leading.len()))
}
