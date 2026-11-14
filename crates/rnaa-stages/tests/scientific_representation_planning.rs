//! Converted header/model/selection paths keep logical source identity and science.
#[path = "scientific_representation_inputs/fixture.rs"]
mod fixture;
use anyhow::{Result, bail};
use fixture::Fixture;
use rnaa_core::{ManifestArtifact, metadata::MetadataConfig};
use rnaa_stages::{
    corr::{
        CorrelationHeaderPlan, CorrelationModelPreparationPlan,
        preflight_gene_selection_annotated_checked, preflight_gene_selection_read_source_checked,
        preflight_model_inputs_read_source_checked, prepare_residualization,
        select_genes_read_source_with_plan_checked, select_genes_with_plan_checked,
    },
    design::CorrelationModelLimits,
    format_conversion::projection,
    matrix_source::MatrixSource,
};
use std::fs;

#[test]
fn converted_headers_and_native_models_match_original_sample_contracts() -> Result<()> {
    for annotated in [false, true] {
        for shared in [false, true] {
            let f = Fixture::new(annotated, shared)?;
            let schema = MetadataConfig::default();
            let baseline = prepare_residualization(&f.plain, &f.sheet, "~ condition", &schema)?;
            let decoder = projection::request(&f.choice)?;
            let header = f.with_view(decoder.clone(), |view| {
                CorrelationHeaderPlan::capture_read_source_checked(
                    MatrixSource::Converted(view),
                    &|| Ok(()),
                )
            })?;
            assert_eq!(header.source().path, f.original.path);
            assert_eq!(header.source().checksum, f.original.checksum);
            assert_eq!(header.source().bytes, f.original.bytes);
            assert!(header.samples_checked(&|| Ok(())).is_err());
            let mut header_work = decoder.clone();
            header_work.memory_bytes += header.memory_bytes();
            f.with_view(header_work, |view| {
                assert_eq!(
                    header
                        .samples_read_source_checked(MatrixSource::Converted(view), &|| Ok(()))?,
                    ["S1", "S2", "S3", "S4"]
                );
                Ok(())
            })?;
            let inputs = f.with_view(decoder.clone(), |view| {
                preflight_model_inputs_read_source_checked(
                    MatrixSource::Converted(view),
                    &f.sheet,
                    &|| Ok(()),
                )
            })?;
            assert_eq!(inputs.matrix_input(), header.source());
            let mut planning = decoder.clone();
            planning.memory_bytes += inputs.input_memory_bytes();
            let plan = f.with_view(planning, |view| {
                CorrelationModelPreparationPlan::capture_read_source_checked(
                    &inputs,
                    MatrixSource::Converted(view),
                    "~ condition",
                    &schema,
                    CorrelationModelLimits::default(),
                    &|| Ok(()),
                )
            })?;
            assert!(
                plan.prepare_checked("~ condition", &schema, &|| Ok(()))
                    .is_err()
            );
            let mut execution = decoder;
            execution.memory_bytes += plan.input_memory_bytes() + plan.expansion().memory_bytes;
            f.with_view(execution, |view| {
                let actual = plan.prepare_read_source_checked(
                    MatrixSource::Converted(view),
                    "~ condition",
                    &schema,
                    &|| Ok(()),
                )?;
                assert_eq!(actual.contract, baseline.contract);
                assert!(
                    plan.prepare_read_source_checked(
                        MatrixSource::Converted(view),
                        "~ condition",
                        &schema,
                        &|| bail!("cancelled")
                    )
                    .is_err()
                );
                Ok(())
            })?;
            assert!(f.original.matches_file()?);
            assert!(f.resources.pool().snapshot()?.reservations.is_empty());
        }
    }
    Ok(())
}

#[test]
fn all_selection_policies_preserve_converted_values_and_annotation_precedence() -> Result<()> {
    for annotated in [false, true] {
        for shared in [false, true] {
            let f = Fixture::new(annotated, shared)?;
            let baseline = ManifestArtifact::snapshot_checked("MATRIX", &f.plain, &|| Ok(()))?;
            let genes = f.root.path().join("genes.txt");
            fs::write(&genes, "b\ng\tλ\n")?;
            let annotations = f.root.path().join("annotations.tsv");
            fs::write(
                &annotations,
                "gene_id\tgene_symbol\tgene_biotype\n\"g\tλ\"\ts\tprotein\nb\t\tother\n\"d\nquoted\"\tn\tprotein\n",
            )?;
            let annotation =
                ManifestArtifact::snapshot_checked("ANNOTATION", &annotations, &|| Ok(()))?;
            let policies = [
                "topvar:2".into(),
                "mean_gt:2".into(),
                "regex:^(b|g)".into(),
                format!("genes:{}", genes.display()),
                "biotype:protein".into(),
            ];
            for (index, spec) in policies.iter().enumerate() {
                let expected_path = f.root.path().join(format!("expected-{index}.h5"));
                let actual_path = f.root.path().join(format!("actual-{index}.h5"));
                let old = preflight_gene_selection_annotated_checked(
                    &baseline,
                    Some(&annotation),
                    spec,
                    &|| Ok(()),
                )?
                .unwrap();
                select_genes_with_plan_checked(&old, spec, &expected_path, &|| Ok(()))?;
                // Embedded metadata supplies the same witnessed biotypes when
                // no explicit sidecar was requested. Other policies ignore it.
                let sidecar = (!annotated).then_some(&annotation);
                let plan = f
                    .with_view(projection::request(&f.choice)?, |view| {
                        preflight_gene_selection_read_source_checked(
                            MatrixSource::Converted(view),
                            sidecar,
                            spec,
                            &|| Ok(()),
                        )
                    })?
                    .unwrap();
                assert_eq!(plan.matrix_input().path, f.original.path);
                assert!(
                    select_genes_with_plan_checked(&plan, spec, &actual_path, &|| Ok(())).is_err()
                );
                let request = f.with_view(projection::request(&f.choice)?, |view| {
                    plan.execution_request(MatrixSource::Converted(view), &actual_path)
                })?;
                f.with_view(request, |view| {
                    select_genes_read_source_with_plan_checked(
                        &plan,
                        MatrixSource::Converted(view),
                        spec,
                        &actual_path,
                        &|| Ok(()),
                    )
                })?;
                assert_eq!(
                    fs::read(&actual_path)?,
                    fs::read(&expected_path)?,
                    "{spec}, annotated={annotated}, shared={shared}"
                );
            }
            if annotated {
                // An explicitly supplied annotation remains authoritative even
                // when the converted matrix has different embedded biotypes.
                fs::write(
                    &annotations,
                    "gene_id\tgene_symbol\tgene_biotype\n\"g\tλ\"\ts\tprotein\nb\t\tprotein\n",
                )?;
                let override_annotation =
                    ManifestArtifact::snapshot_checked("ANNOTATION", &annotations, &|| Ok(()))?;
                let destination = f.root.path().join("override.h5");
                let plan = f
                    .with_view(projection::request(&f.choice)?, |view| {
                        preflight_gene_selection_read_source_checked(
                            MatrixSource::Converted(view),
                            Some(&override_annotation),
                            "biotype:protein",
                            &|| Ok(()),
                        )
                    })?
                    .unwrap();
                let request = f.with_view(projection::request(&f.choice)?, |view| {
                    plan.execution_request(MatrixSource::Converted(view), &destination)
                })?;
                f.with_view(request, |view| {
                    select_genes_read_source_with_plan_checked(
                        &plan,
                        MatrixSource::Converted(view),
                        "biotype:protein",
                        &destination,
                        &|| Ok(()),
                    )
                })?;
                let source =
                    ManifestArtifact::snapshot_checked("MATRIX", &destination, &|| Ok(()))?;
                let reader = rnaa_stages::matrix_io::open_hdf5(&source, &|| Ok(()))?;
                assert_eq!(reader.shape().rows, 2);
                assert_eq!(reader.row_id(0, &|| Ok(()))?, "g\tλ");
                assert_eq!(reader.row_id(1, &|| Ok(()))?, "b");
            }
            assert!(f.original.matches_file()?);
            assert!(f.resources.pool().snapshot()?.reservations.is_empty());
        }
    }
    Ok(())
}

#[test]
fn decoder_only_and_one_byte_short_claims_cannot_construct_models_or_replace_selection()
-> Result<()> {
    let f = Fixture::new(false, true)?;
    let decoder = projection::request(&f.choice)?;
    let header = f.with_view(decoder.clone(), |view| {
        CorrelationHeaderPlan::capture_read_source_checked(
            MatrixSource::Converted(view),
            &|| Ok(()),
        )
    })?;
    let inputs = f.with_view(decoder.clone(), |view| {
        preflight_model_inputs_read_source_checked(MatrixSource::Converted(view), &f.sheet, &|| {
            Ok(())
        })
    })?;
    for mut request in [decoder.clone(), {
        let mut r = decoder.clone();
        r.memory_bytes += inputs.input_memory_bytes() - 1;
        r
    }] {
        f.with_view(request.clone(), |view| {
            assert!(
                CorrelationModelPreparationPlan::capture_read_source_checked(
                    &inputs,
                    MatrixSource::Converted(view),
                    "~ condition",
                    &MetadataConfig::default(),
                    CorrelationModelLimits::default(),
                    &|| Ok(())
                )
                .is_err()
            );
            Ok(())
        })?;
        request.memory_bytes = decoder.memory_bytes + header.memory_bytes() - 1;
        f.with_view(request, |view| {
            assert!(
                header
                    .samples_read_source_checked(MatrixSource::Converted(view), &|| Ok(()))
                    .is_err()
            );
            Ok(())
        })?;
    }
    let output = f.root.path().join("prior.h5");
    fs::write(&output, b"prior scientific output")?;
    let plan = f
        .with_view(decoder.clone(), |view| {
            preflight_gene_selection_read_source_checked(
                MatrixSource::Converted(view),
                None,
                "topvar:2",
                &|| Ok(()),
            )
        })?
        .unwrap();
    let mut short = f.with_view(decoder.clone(), |view| {
        plan.execution_request(MatrixSource::Converted(view), &output)
    })?;
    short.memory_bytes -= 1;
    for request in [decoder, short] {
        f.with_view(request, |view| {
            assert!(
                select_genes_read_source_with_plan_checked(
                    &plan,
                    MatrixSource::Converted(view),
                    "topvar:2",
                    &output,
                    &|| Ok(())
                )
                .is_err()
            );
            Ok(())
        })?;
        assert_eq!(fs::read(&output)?, b"prior scientific output");
    }
    assert!(f.resources.pool().snapshot()?.reservations.is_empty());
    Ok(())
}
