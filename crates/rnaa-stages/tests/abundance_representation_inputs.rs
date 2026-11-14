//! Genuine storage authority with controlled rows; not a native DE qualification.
#[path = "abundance_representation_inputs/fixture.rs"]
mod fixture;
use anyhow::{Context, Result, bail};
use fixture::Fixture;
use rnaa_core::{ManifestArtifact, generations::OutputGroup};
use rnaa_formats::quant_h5::QuantRow;
use rnaa_stages::{
    abundance_source::{AbundanceInputPlan, AbundanceSource, AbundanceSources},
    format_conversion::projection,
    tximport::{
        ImportedCounts, QuantifiedSample, RunAbundance, import_grouped_kallisto_abundances_checked,
        import_grouped_kallisto_abundances_with_sources_checked,
    },
};
use std::{cell::Cell, fs};

fn bits(rows: &[QuantRow]) -> Vec<(&str, [u64; 4])> {
    rows.iter()
        .map(|row| {
            (
                row.target_id.as_str(),
                [
                    row.length.to_bits(),
                    row.eff_length.to_bits(),
                    row.est_counts.to_bits(),
                    row.tpm.to_bits(),
                ],
            )
        })
        .collect()
}
fn equal(actual: &ImportedCounts, expected: &ImportedCounts) {
    assert_eq!(actual.gene_ids, expected.gene_ids);
    assert_eq!(actual.sample_ids, expected.sample_ids);
    assert_eq!(actual.counts, expected.counts);
    assert_eq!(
        actual
            .normalization_factors
            .as_ref()
            .map(|x| x.iter().map(|v| v.to_bits()).collect::<Vec<_>>()),
        expected
            .normalization_factors
            .as_ref()
            .map(|x| x.iter().map(|v| v.to_bits()).collect::<Vec<_>>())
    );
    assert_eq!(actual.diagnostics.len(), expected.diagnostics.len());
    for (a, b) in actual.diagnostics.iter().zip(&expected.diagnostics) {
        assert_eq!(a.sample_id, b.sample_id);
        assert_eq!(a.mapped_transcripts, b.mapped_transcripts);
        assert_eq!(a.unmapped_transcripts, b.unmapped_transcripts);
        assert_eq!(
            a.mapped_count_fraction.to_bits(),
            b.mapped_count_fraction.to_bits()
        );
    }
}

#[test]
fn local_and_extensionless_shared_abundance_preserve_rows_plans_and_frozen_roles() -> Result<()> {
    for shared in [false, true] {
        let f = Fixture::new(shared, 1)?;
        let heads = f.db.generation_heads_for_group(OutputGroup::Quant)?;
        assert_eq!(f.choices[0].physical().path.ends_with(".h5"), !shared);
        f.with_sources(f.request()?, |sources| {
            let input = &f.inputs[0];
            let source = sources.source(input)?;
            assert_eq!(source.identity(), input);
            let plan = AbundanceInputPlan::capture_checked(source, &|| Ok(()))?;
            assert_eq!(plan.logical(), input);
            assert!(plan.exact_shape());
            assert_eq!(plan.transcripts_bound(), 4);
            assert!(
                plan.verify_source(AbundanceSource::Original(input))
                    .is_err(),
                "converted plans cannot silently use original bytes"
            );
            let mut original = Vec::new();
            AbundanceSource::Original(input).visit(&|| Ok(()), |row| {
                original.push(row);
                Ok(())
            })?;
            let mut converted = Vec::new();
            source.visit(&|| Ok(()), |row| {
                converted.push(row);
                Ok(())
            })?;
            assert_eq!(bits(&converted), bits(&original));
            assert_eq!(
                converted
                    .last()
                    .context("last row missing")?
                    .est_counts
                    .to_bits(),
                (-0.0_f64).to_bits()
            );
            Ok(())
        })?;
        assert_eq!(f.db.generation_heads_for_group(OutputGroup::Quant)?, heads);
        assert!(
            f.inputs
                .iter()
                .all(|input| input.matches_file().unwrap_or(false))
        );
        assert!(f.resources.pool().snapshot()?.reservations.is_empty());
    }
    Ok(())
}

#[test]
fn all_import_modes_and_fractional_pooling_match_the_original_reader_exactly() -> Result<()> {
    for shared in [false, true] {
        let f = Fixture::new(shared, 3)?;
        let paths = f
            .inputs
            .iter()
            .filter(|input| input.kind.starts_with("ABUNDANCE:"))
            .map(|input| std::path::PathBuf::from(&input.path))
            .collect::<Vec<_>>();
        let samples = [
            QuantifiedSample {
                sample_id: "A".into(),
                runs: vec![
                    RunAbundance {
                        run_id: "R2".into(),
                        path: paths[1].clone(),
                    },
                    RunAbundance {
                        run_id: "R1".into(),
                        path: paths[0].clone(),
                    },
                ],
            },
            QuantifiedSample {
                sample_id: "B".into(),
                runs: vec![RunAbundance {
                    run_id: "R3".into(),
                    path: paths[2].clone(),
                }],
            },
        ];
        let heads = f.db.generation_heads_for_group(OutputGroup::Quant)?;
        f.with_sources(f.request()?, |sources| {
            for mode in ["no", "scaledTPM", "lengthScaledTPM"] {
                let original = import_grouped_kallisto_abundances_checked(
                    &samples,
                    &f.mapping,
                    mode,
                    Some(&f.inputs),
                    &|| Ok(()),
                )?;
                let converted = import_grouped_kallisto_abundances_with_sources_checked(
                    &samples,
                    &f.mapping,
                    mode,
                    Some(&f.inputs),
                    sources,
                    &|| Ok(()),
                )?;
                equal(&converted, &original);
                assert_eq!(
                    converted.counts,
                    if mode == "no" {
                        vec![2, 10, 30, 30, 0, 0]
                    } else {
                        vec![2, 11, 30, 29, 0, 0]
                    }
                );
            }
            Ok(())
        })?;
        assert_eq!(f.db.generation_heads_for_group(OutputGroup::Quant)?, heads);
        assert!(
            f.inputs
                .iter()
                .all(|input| input.matches_file().unwrap_or(false))
        );
        assert!(f.resources.pool().snapshot()?.reservations.is_empty());
    }
    Ok(())
}

#[test]
fn decoder_shortfall_cancellation_and_wrong_logical_witness_cannot_emit_rows() -> Result<()> {
    let f = Fixture::new(true, 1)?;
    let mut short = projection::request(&f.choices[0])?;
    short.memory_bytes -= 1;
    f.with_sources(short, |sources| {
        let rows = Cell::new(0);
        let error = sources
            .source(&f.inputs[0])?
            .visit(&|| Ok(()), |_| {
                rows.set(rows.get() + 1);
                Ok(())
            })
            .unwrap_err();
        assert!(
            format!("{error:#}").contains("complete decoder memory"),
            "{error:#}"
        );
        assert_eq!(rows.get(), 0);
        Ok(())
    })?;
    f.with_sources(f.request()?, |sources| {
        let rows = Cell::new(0);
        assert!(
            sources
                .source(&f.inputs[0])?
                .visit(&|| bail!("cancelled abundance"), |_| {
                    rows.set(rows.get() + 1);
                    Ok(())
                })
                .is_err()
        );
        assert_eq!(rows.get(), 0);
        let alias = f.root.path().join("alias.tsv");
        fs::write(&alias, fs::read(&f.inputs[0].path)?)?;
        let alias = ManifestArtifact::snapshot(&f.inputs[0].kind, &alias)?;
        assert!(
            sources.source(&alias).is_err(),
            "matching bytes at another path are not the frozen logical witness"
        );
        let changed = ManifestArtifact {
            bytes: f.inputs[0].bytes + 1,
            ..f.inputs[0].clone()
        };
        assert!(sources.source(&changed).is_err());
        Ok(())
    })?;
    assert!(
        f.inputs
            .iter()
            .all(|input| input.matches_file().unwrap_or(false))
    );
    assert!(f.resources.pool().snapshot()?.reservations.is_empty());
    Ok(())
}
