use super::*;
use rnaa_stages::tximport::{
    ImportedCounts, QuantifiedSample, RunAbundance, complete_length_offsets,
    import_kallisto_abundances,
};
use rnaa_storage::{Fence, ManifestArtifact};
use std::{borrow::Cow, path::Path};

const CASES: [&str; 2] = ["fractional_and_zero_abundance", "zero_length_without_mass"];
const MODES: [&str; 3] = ["no", "scaledTPM", "lengthScaledTPM"];

fn single_samples(directory: &Path) -> Result<Vec<QuantifiedSample<'static>>> {
    (1..=4)
        .map(|index| {
            let id = format!("sample{index}");
            let input =
                ManifestArtifact::snapshot("ABUNDANCE", &directory.join(format!("{id}.tsv")))?;
            Ok(QuantifiedSample::single(id, input))
        })
        .collect()
}

fn compare_oracle_matrix<T>(
    actual: &ImportedCounts,
    values: &[T],
    path: &Path,
    mut check: impl FnMut(&T, &str, &str) -> Result<()>,
) -> Result<()> {
    let expected = read_table(path)?;
    let columns = actual.sample_ids.len();
    assert!(columns > 0);
    assert_eq!(actual.gene_ids.len(), expected.len());
    assert_eq!(values.len(), expected.len() * columns);
    for ((values, gene), oracle) in values
        .chunks_exact(columns)
        .zip(&actual.gene_ids)
        .zip(expected)
    {
        assert_eq!(gene, &oracle["gene_id"]);
        assert_eq!(oracle.len(), columns + 1);
        for (value, id) in values.iter().zip(&actual.sample_ids) {
            check(
                value,
                &oracle[id],
                &format!("{} {gene} {id}", path.display()),
            )?;
        }
    }
    Ok(())
}

fn assert_oracle_counts(actual: &ImportedCounts, directory: &Path, mode: &str) -> Result<()> {
    compare_oracle_matrix(
        actual,
        &actual.counts,
        &directory.join(format!("{mode}_counts.tsv")),
        |count, expected, label| {
            assert_eq!(*count, expected.parse::<u32>()?, "{label}");
            Ok(())
        },
    )
}

fn assert_oracle_floats(
    actual: &ImportedCounts,
    values: &[f64],
    path: &Path,
    absolute_tolerance: f64,
) -> Result<()> {
    compare_oracle_matrix(actual, values, path, |value, expected, label| {
        assert_close(*value, expected.parse()?, absolute_tolerance, 1e-10, label);
        Ok(())
    })
}

fn assert_oracle_length_factors<'a>(
    actual: &'a ImportedCounts,
    directory: &Path,
    mode: &str,
) -> Result<Option<&'a [f64]>> {
    let factors = actual.normalization_factors.as_deref();
    if mode != "no" {
        assert!(factors.is_none());
        return Ok(None);
    }
    let factors = factors.context("missing length factors")?;
    assert_oracle_floats(
        actual,
        factors,
        &directory.join("length_factors.tsv"),
        1e-10,
    )?;
    Ok(Some(factors))
}

#[test]
fn split_technical_runs_preserve_r_import_counts_and_lengths() -> Result<()> {
    let oracle = reference("tximport")?;
    for case in CASES {
        let directory = oracle.join(case);
        let root = tempfile::tempdir()?;
        let mut samples = Vec::new();
        for sample in 1..=4 {
            let rows = read_table(&directory.join(format!("sample{sample}.tsv")))?;
            let mut runs = Vec::new();
            for lane in 1..=2 {
                let run_id = format!("sample{sample}_lane{lane}");
                let path = root.path().join(format!("{run_id}.tsv"));
                let mut writer = csv::WriterBuilder::new()
                    .delimiter(b'\t')
                    .from_path(&path)?;
                writer.write_record(["target_id", "length", "eff_length", "est_counts", "tpm"])?;
                for row in &rows {
                    writer.write_record([
                        row["target_id"].clone(),
                        row["length"].clone(),
                        row["eff_length"].clone(),
                        (row["est_counts"].parse::<f64>()? / 2.0).to_string(),
                        row["tpm"].clone(),
                    ])?;
                }
                writer.flush()?;
                runs.push(RunAbundance {
                    run_id,
                    input: Cow::Owned(ManifestArtifact::snapshot("ABUNDANCE", &path)?),
                });
            }
            samples.push(QuantifiedSample {
                sample_id: format!("sample{sample}"),
                runs,
            });
        }
        let mapping = ManifestArtifact::snapshot("TX2GENE", &directory.join("tx2gene.tsv"))?;
        for mode in MODES {
            let actual =
                import_kallisto_abundances(&samples, &mapping, mode.parse()?, &Fence::never())?;
            assert_oracle_counts(&actual, &directory, mode)?;
            assert_oracle_length_factors(&actual, &directory, mode)?;
        }
    }
    Ok(())
}

#[test]
fn all_gene_import_modes_rounding_and_offsets_match_pinned_tximport_deseq2() -> Result<()> {
    let oracle = reference("tximport")?;
    for case in CASES {
        let directory = oracle.join(case);
        let samples = single_samples(&directory)?;
        let mapping = ManifestArtifact::snapshot("TX2GENE", &directory.join("tx2gene.tsv"))?;
        for mode in MODES {
            let imported =
                import_kallisto_abundances(&samples, &mapping, mode.parse()?, &Fence::never())?;
            assert_oracle_counts(&imported, &directory, mode)?;
            if let Some(factors) = assert_oracle_length_factors(&imported, &directory, mode)? {
                let mut factors = factors.to_vec();
                complete_length_offsets(&imported.counts, &mut factors, samples.len())?;
                assert_oracle_floats(
                    &imported,
                    &factors,
                    &directory.join("normalization_factors.tsv"),
                    1e-10,
                )?;
                let normalized: Vec<_> = imported
                    .counts
                    .iter()
                    .zip(factors)
                    .map(|(&count, factor)| f64::from(count) / factor)
                    .collect();
                assert_oracle_floats(
                    &imported,
                    &normalized,
                    &directory.join("normalized_counts.tsv"),
                    1e-9,
                )?;
            }
        }
    }
    Ok(())
}

fn canonical_copy(path: &std::path::Path, output: &std::path::Path) -> Result<()> {
    use rnaa_formats::quant_h5::{QuantRow, QuantValues, visit_tsv};
    let mut ids = Vec::new();
    let mut lengths = Vec::new();
    let mut effective = Vec::new();
    let mut counts = Vec::new();
    let mut tpm = Vec::new();
    visit_tsv(
        fs::File::open(path)?,
        &Fence::never(),
        |row: QuantRow<'_, u32>| {
            ids.push(row.target_id.to_owned());
            lengths.push(row.length);
            effective.push(row.eff_length);
            counts.push(row.est_counts);
            tpm.push(row.tpm);
            Ok(())
        },
    )?;
    let ids = ids.iter().map(String::as_str).collect::<Vec<_>>();
    rnaa_formats::quant_h5::write(
        fs::File::create(output)?,
        QuantValues {
            ids: &ids,
            lengths: &lengths,
            effective_lengths: &effective,
            counts: &counts,
            tpm: &tpm,
        },
        &rnaa_storage::Fence::never(),
    )
}

#[test]
fn public_yeast_kallisto_abundances_match_r_tximport() -> Result<()> {
    let oracle = reference("yeast_reads")?;
    let kallisto = oracle.join("kallisto");
    let work = tempfile::tempdir()?;
    let samples = read_table(&oracle.join("samples.tsv"))?
        .into_iter()
        .map(|row| {
            let id = &row["run_accession"];
            let native = work.path().join(format!("{id}.h5"));
            canonical_copy(&kallisto.join(format!("{id}.tsv")), &native)?;
            Ok(QuantifiedSample::single(
                id.clone(),
                ManifestArtifact::snapshot("ABUNDANCE", &native)?,
            ))
        })
        .collect::<Result<Vec<_>>>()?;
    let diagnostics = std::env::var_os("RNAA_TXIMPORT_ACTUAL").map(std::path::PathBuf::from);
    if let Some(directory) = &diagnostics {
        fs::create_dir_all(directory)?;
    }
    let mapping = ManifestArtifact::snapshot("TX2GENE", &kallisto.join("tx2gene.tsv"))?;
    for mode in MODES {
        let actual =
            import_kallisto_abundances(&samples, &mapping, mode.parse()?, &Fence::never())?;
        assert_oracle_counts(&actual, &kallisto, mode)?;
        if let Some(directory) = &diagnostics {
            let values = actual
                .counts
                .chunks_exact(samples.len())
                .map(|row| row.iter().copied().map(f64::from).collect())
                .collect();
            write_import_diagnostics(
                &directory.join(format!("{mode}_counts.tsv")),
                &actual,
                values,
            )?;
        }
        if let Some(factors) = assert_oracle_length_factors(&actual, &kallisto, mode)?
            && let Some(directory) = &diagnostics
        {
            write_import_diagnostics(
                &directory.join("length_factors.tsv"),
                &actual,
                factors
                    .chunks_exact(samples.len())
                    .map(<[f64]>::to_vec)
                    .collect(),
            )?;
        }
    }
    Ok(())
}

fn write_import_diagnostics(
    path: &std::path::Path,
    actual: &rnaa_stages::tximport::ImportedCounts,
    values: Vec<Vec<f64>>,
) -> Result<()> {
    use rnaa_formats::matrix::fixture::{MatrixData, write_matrix_tsv};
    write_matrix_tsv(
        path,
        &MatrixData {
            row_ids: actual.gene_ids.clone(),
            col_ids: actual.sample_ids.clone(),
            values,
        },
    )
}

#[test]
fn canonical_hdf5_preserves_all_import_modes_offsets_and_technical_pooling_exactly() -> Result<()> {
    let oracle = reference("tximport")?;
    for case in CASES {
        let directory = oracle.join(case);
        let scratch = tempfile::tempdir()?;
        let tsv = single_samples(&directory)?;
        let mut hdf = Vec::new();
        for sample in &tsv {
            let id = &sample.sample_id;
            let path = scratch.path().join(format!("{id}.h5"));
            canonical_copy(sample.runs[0].input.path(), &path)?;
            hdf.push(QuantifiedSample::single(
                id.clone(),
                ManifestArtifact::snapshot("ABUNDANCE", &path)?,
            ));
        }
        let groups = |samples: &[QuantifiedSample<'static>]| {
            let mut samples = samples.to_vec();
            let input = samples[0].runs[0].input.clone();
            samples[0].runs.push(RunAbundance {
                run_id: "second".into(),
                input,
            });
            samples
        };
        let mapping = ManifestArtifact::snapshot("TX2GENE", &directory.join("tx2gene.tsv"))?;
        for name in MODES {
            let mode = name.parse()?;
            let original = import_kallisto_abundances(&tsv, &mapping, mode, &Fence::never())?;
            let canonical = import_kallisto_abundances(&hdf, &mapping, mode, &Fence::never())?;
            assert_eq!(canonical.gene_ids, original.gene_ids);
            assert_eq!(canonical.counts, original.counts, "{case} {name}");
            assert_eq!(
                canonical.normalization_factors,
                original.normalization_factors
            );
            let mut original_offsets = original.normalization_factors;
            let mut canonical_offsets = canonical.normalization_factors;
            if let (Some(a), Some(b)) = (&mut original_offsets, &mut canonical_offsets) {
                complete_length_offsets(&original.counts, a, 4)?;
                complete_length_offsets(&canonical.counts, b, 4)?;
                assert_eq!(a, b);
            }
            let original =
                import_kallisto_abundances(&groups(&tsv), &mapping, mode, &Fence::never())?;
            let canonical =
                import_kallisto_abundances(&groups(&hdf), &mapping, mode, &Fence::never())?;
            assert_eq!(canonical.counts, original.counts, "{case} pooled {name}");
            assert_eq!(
                canonical.normalization_factors,
                original.normalization_factors
            );
        }
    }
    Ok(())
}
