use super::*;
use std::path::{Path, PathBuf};

fn abundances<const N: usize>(dir: &Path, tables: [&str; N]) -> Result<[PathBuf; N]> {
    let paths = std::array::from_fn(|index| dir.join(format!("{index}.tsv")));
    for (path, rows) in paths.iter().zip(tables) {
        write_rows(path, rows)?;
    }
    Ok(paths)
}
fn write_rows(path: &Path, rows: &str) -> Result<()> {
    std::fs::write(
        path,
        format!("target_id\tlength\teff_length\test_counts\ttpm\n{rows}"),
    )?;
    Ok(())
}
fn sample<const N: usize>(id: &str, runs: [(&str, &Path); N]) -> Result<QuantifiedSample<'static>> {
    Ok(QuantifiedSample {
        sample_id: id.into(),
        runs: runs
            .into_iter()
            .map(|(run_id, path)| {
                Ok(RunAbundance {
                    run_id: run_id.into(),
                    input: Cow::Owned(ManifestArtifact::snapshot("ABUNDANCE", path)?),
                })
            })
            .collect::<Result<_>>()?,
    })
}

#[test]
fn pools_fractional_counts_and_length_exposure_before_rounding_and_scaling() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let [a, b, c] = abundances(
        dir.path(),
        [
            "t1\t1000\t100\t0.25\t1\nt2\t1000\t200\t1.25\t1\nt3\t1000\t100\t10\t1\n",
            "t1\t1000\t50\t0.25\t1\nt2\t1000\t300\t0.75\t1\nt3\t1000\t200\t20\t1\n",
            "t1\t1000\t100\t5\t181818.18181818182\nt2\t1000\t200\t5\t90909.09090909091\nt3\t1000\t150\t30\t727272.7272727273\n",
        ],
    )?;
    let mapping = dir.path().join("mapping.tsv");
    std::fs::write(&mapping, "transcript_id\tgene_id\nt1\tG1\nt2\tG1\nt3\tG2\n")?;
    let mapping = ManifestArtifact::snapshot("TX2GENE", &mapping)?;
    let samples = [
        sample("A", [("R2", &b), ("R1", &a)])?,
        sample("B", [("R3", &c)])?,
    ];
    let import =
        |samples: &[_], mode| import_kallisto_abundances(samples, &mapping, mode, &Fence::never());
    let raw = import(&samples, CountMode::No)?;
    assert_eq!(raw.sample_ids, ["A", "B"]);
    assert_eq!(
        raw.counts,
        [2, 10, 30, 30],
        "round only after pooling fractional transcript and gene counts"
    );
    let factors = raw.normalization_factors.unwrap();
    assert!((factors[0] - (15.0_f64 / 13.0).sqrt()).abs() < 1e-10);
    assert!((factors[1] - (13.0_f64 / 15.0).sqrt()).abs() < 1e-10);
    assert!(factors[2..].iter().all(|value| (value - 1.0).abs() < 1e-12));
    for mode in [CountMode::ScaledTpm, CountMode::LengthScaledTpm] {
        assert_eq!(import(&samples, mode)?.counts, [2, 11, 30, 29], "{mode:?}");
    }
    // Technical run order leaves each sample's counts intact. The caller
    // controls how the biological sample columns are arranged.
    let mut reordered = samples.clone();
    reordered.reverse();
    reordered[1].runs.reverse();
    let reverse = import(&reordered, CountMode::LengthScaledTpm)?;
    assert_eq!(reverse.sample_ids, ["B", "A"]);
    assert_eq!(reverse.counts, [11, 2, 29, 30]);
    Ok(())
}

#[test]
fn pooling_rejects_duplicate_runs_mismatched_references_and_invalid_abundances() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let a = dir.path().join("a.tsv");
    let b = dir.path().join("b.tsv");
    let mapping = dir.path().join("mapping.tsv");
    std::fs::write(&mapping, "transcript_id\tgene_id\nt1\tG1\n")?;
    let mapping = ManifestArtifact::snapshot("TX2GENE", &mapping)?;
    write_rows(&a, "t1\t1000\t100\t1\t1000000\n")?;
    for rows in [
        "other\t1000\t100\t1\t1000000\n",
        "t1\t999\t100\t1\t1000000\n",
        "t1\t1000\t100\tNaN\t1\n",
        "t1\t1000\t0\t1\t1\n",
    ] {
        write_rows(&b, rows)?;
        assert!(
            pool(
                &sample("A", [("R1", &a), ("R2", &b)])?,
                &Fence::never(),
                |_| Ok(())
            )
            .is_err()
        );
    }
    let sample = sample("A", [("R1", &a), ("R2", &b)])?;
    let mut duplicate = sample.clone();
    duplicate.sample_id = "B".into();
    let error = import_kallisto_abundances(
        &[sample, duplicate],
        &mapping,
        CountMode::No,
        &Fence::never(),
    )
    .unwrap_err();
    assert_eq!(
        rnaa_storage::error::condition(&error),
        Some(Condition::InvalidInput)
    );
    Ok(())
}

#[test]
fn splitting_a_library_across_runs_does_not_change_the_biological_import() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let [full, a, b, other] = abundances(
        dir.path(),
        [
            "t1\t1000\t100\t2\t333333.3333333333\nt2\t1000\t200\t8\t666666.6666666666\n",
            "t1\t1000\t100\t0.5\t333333.3333333333\nt2\t1000\t200\t2\t666666.6666666666\n",
            "t1\t1000\t100\t1.5\t333333.3333333333\nt2\t1000\t200\t6\t666666.6666666666\n",
            "t1\t1000\t100\t6\t750000\nt2\t1000\t200\t4\t250000\n",
        ],
    )?;
    let mapping = dir.path().join("mapping.tsv");
    std::fs::write(&mapping, "transcript_id\tgene_id\nt1\tG1\nt2\tG2\n")?;
    let mapping = ManifestArtifact::snapshot("TX2GENE", &mapping)?;
    let reference = [
        sample("A", [("FULL", &full)])?,
        sample("B", [("OTHER", &other)])?,
    ];
    let mut split = reference.clone();
    split[0] = sample("A", [("R1", &a), ("R2", &b)])?;
    for mode in [
        CountMode::No,
        CountMode::ScaledTpm,
        CountMode::LengthScaledTpm,
    ] {
        let expected = import_kallisto_abundances(&reference, &mapping, mode, &Fence::never())?;
        let actual = import_kallisto_abundances(&split, &mapping, mode, &Fence::never())?;
        assert_eq!(actual.sample_ids, expected.sample_ids);
        assert_eq!(actual.counts, expected.counts);
        assert_eq!(
            actual.normalization_factors.is_some(),
            expected.normalization_factors.is_some()
        );
        if let (Some(a), Some(b)) = (actual.normalization_factors, expected.normalization_factors) {
            assert_eq!(a.len(), b.len());
            assert!(a.iter().zip(b).all(|(a, b)| (a - b).abs() < 1e-12));
        }
    }
    Ok(())
}

#[test]
fn unexpressed_targets_keep_positive_effective_lengths_without_inventing_mass() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let [a, b] = abundances(
        dir.path(),
        ["t1\t1000\t100\t0\t0\n", "t1\t1000\t300\t0\t0\n"],
    )?;
    let mut pooled = false;
    pool(
        &sample("A", [("R1", &a), ("R2", &b)])?,
        &Fence::never(),
        |row| {
            assert!(!pooled);
            assert_eq!(row.eff_length, 200.0);
            assert_eq!(row.est_counts, 0.0);
            assert_eq!(row.tpm, 0.0);
            pooled = true;
            Ok(())
        },
    )?;
    assert!(pooled, "zero-count transcript must still be imported");
    Ok(())
}

#[test]
fn one_run_is_summed_by_gene_without_rounding() -> Result<()> {
    use super::super::{GeneCount, gene_counts};
    let dir = tempfile::tempdir()?;
    let rows = "t2.1\t1000\t100\t0.25\t1\nt1.3\t1000\t200\t1.5\t2\nt3\t1000\t100\t10\t4\nt4\t9\t9\t0.5\t1\n";
    let [table] = abundances(dir.path(), [rows])?;
    let table = ManifestArtifact::snapshot("ABUNDANCE", &table)?;
    let mapping = dir.path().join("mapping.tsv");
    std::fs::write(
        &mapping,
        "transcript_id\tgene_id\nt1\tG2\nt2\tG2\nt3\tG1\nt9\tG9\n",
    )?;
    let mapping = ManifestArtifact::snapshot("TX2GENE", &mapping)?;
    let (genes, without_gene) = gene_counts(&table, &mapping, &Fence::never())?;
    let gene = |id: &str, est_counts, tpm| GeneCount {
        gene_id: id.into(),
        est_counts,
        tpm,
    };
    assert_eq!(genes, [gene("G1", 10.0, 4.0), gene("G2", 1.75, 3.0)]);
    assert_eq!(without_gene, 0.5);
    Ok(())
}
