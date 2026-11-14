//! Actual numerical consumers of authenticated local/shared converted HDF5.
#[path = "scientific_representation_inputs/fixture.rs"]
mod fixture;
use anyhow::{Result, bail};
use fixture::Fixture;
use rnaa_core::{ManifestArtifact, ProjectPaths, metadata::MetadataConfig};
use rnaa_stages::{
    corr::{
        adjust_matrix_read_source_with_plan_checked, adjust_matrix_with_plan_checked,
        preflight_adjustment_checked, preflight_adjustment_read_source_checked,
        prepare_residualization,
    },
    format_conversion::projection,
    matrix_source::{MatrixSource, ScientificMatrixReader},
};
use std::{cell::Cell, fs};

fn paths(f: &Fixture, name: &str) -> Result<ProjectPaths> {
    let paths = ProjectPaths::new(f.root.path().join(name));
    fs::create_dir_all(&paths.corr_dir)?;
    Ok(paths)
}

#[test]
fn local_and_extensionless_shared_matrices_preserve_adjustment_values_and_model() -> Result<()> {
    for annotated in [false, true] {
        for shared in [false, true] {
            let f = Fixture::new(annotated, shared)?;
            let schema = MetadataConfig::default();
            let model = prepare_residualization(&f.plain, &f.sheet, "~ condition", &schema)?
                .contract
                .scientific();
            assert_eq!(f.choice.physical().path.ends_with(".h5"), !shared);
            for model in [None, Some(&model)] {
                let previous = paths(&f, "previous")?;
                let output = paths(&f, "converted")?;
                let old =
                    preflight_adjustment_checked(&f.plain, &f.sheet, model, &schema, &|| Ok(()))?;
                adjust_matrix_with_plan_checked(&old, model, &schema, &previous, &|| Ok(()))?;
                let plan = f.with_view(projection::request(&f.choice)?, |view| {
                    preflight_adjustment_read_source_checked(
                        MatrixSource::Converted(view),
                        &f.sheet,
                        model,
                        &schema,
                        &|| Ok(()),
                    )
                })?;
                assert_eq!(plan.matrix_input().path, f.original.path);
                assert_eq!(plan.matrix_input().checksum, f.original.checksum);
                assert_eq!(plan.matrix_input().bytes, f.original.bytes);
                assert_ne!(plan.matrix_input().checksum, f.choice.physical().checksum);
                let request = plan.execution_request(&output)?;
                assert!(
                    request.memory_bytes
                        >= plan.memory_bytes() + projection::request(&f.choice)?.memory_bytes
                );
                f.with_view(request, |view| {
                    adjust_matrix_read_source_with_plan_checked(
                        &plan,
                        MatrixSource::Converted(view),
                        model,
                        &schema,
                        &output,
                        &|| Ok(()),
                    )?;
                    Ok(())
                })?;
                assert_eq!(
                    fs::read(output.corr_dir.join("adjusted_matrix.h5"))?,
                    fs::read(previous.corr_dir.join("adjusted_matrix.h5"))?
                );
                if model.is_some() {
                    assert_eq!(
                        fs::read(output.corr_dir.join("model_design.json"))?,
                        fs::read(previous.corr_dir.join("model_design.json"))?
                    );
                }
            }
            assert!(f.original.matches_file()?);
            assert_eq!(f.resources.pool().snapshot()?.memory_bytes, 0);
            assert_eq!(f.resources.pool().snapshot()?.cpu_threads, 0);
        }
    }
    Ok(())
}

#[test]
fn decoder_only_or_one_byte_short_claim_cannot_pay_for_live_adjustment() -> Result<()> {
    let f = Fixture::new(false, true)?;
    let schema = MetadataConfig::default();
    let output = paths(&f, "output")?;
    let destination = output.corr_dir.join("adjusted_matrix.h5");
    fs::write(&destination, b"prior result")?;
    let decoder = projection::request(&f.choice)?;
    let plan = f.with_view(decoder.clone(), |view| {
        preflight_adjustment_read_source_checked(
            MatrixSource::Converted(view),
            &f.sheet,
            None,
            &schema,
            &|| Ok(()),
        )
    })?;
    for request in [decoder, {
        let mut r = plan.execution_request(&output)?;
        r.memory_bytes -= 1;
        r
    }] {
        f.with_view(request, |view| {
            let error = adjust_matrix_read_source_with_plan_checked(
                &plan,
                MatrixSource::Converted(view),
                None,
                &schema,
                &output,
                &|| Ok(()),
            )
            .unwrap_err();
            assert!(
                format!("{error:#}").contains("complete decoder memory"),
                "{error:#}"
            );
            assert_eq!(fs::read(&destination)?, b"prior result");
            Ok(())
        })?;
    }
    assert_eq!(f.resources.pool().snapshot()?.memory_bytes, 0);
    Ok(())
}

#[test]
fn a_converted_plan_cannot_silently_fall_back_to_the_original() -> Result<()> {
    let f = Fixture::new(false, false)?;
    let schema = MetadataConfig::default();
    let output = paths(&f, "output")?;
    let plan = f.with_view(projection::request(&f.choice)?, |view| {
        preflight_adjustment_read_source_checked(
            MatrixSource::Converted(view),
            &f.sheet,
            None,
            &schema,
            &|| Ok(()),
        )
    })?;
    let error =
        adjust_matrix_with_plan_checked(&plan, None, &schema, &output, &|| Ok(())).unwrap_err();
    assert!(format!("{error:#}").contains("read format or authority changed"));
    assert!(fs::read_dir(&output.corr_dir)?.next().is_none());
    Ok(())
}

#[test]
fn original_mutation_after_private_decode_prevents_atomic_output_replacement() -> Result<()> {
    let f = Fixture::new(false, true)?;
    let schema = MetadataConfig::default();
    let output = paths(&f, "output")?;
    let destination = output.corr_dir.join("adjusted_matrix.h5");
    fs::write(&destination, b"prior result")?;
    let plan = f.with_view(projection::request(&f.choice)?, |view| {
        preflight_adjustment_read_source_checked(
            MatrixSource::Converted(view),
            &f.sheet,
            None,
            &schema,
            &|| Ok(()),
        )
    })?;
    let changed = Cell::new(false);
    f.with_view(plan.execution_request(&output)?, |view| {
        let check = || {
            if !changed.get()
                && fs::read_dir(&output.corr_dir)?.any(|entry| {
                    entry.is_ok_and(|e| {
                        e.path() != destination
                            && e.metadata().is_ok_and(|m| m.is_file() && m.len() > 0)
                    })
                })
            {
                let before = fs::read_to_string(&f.original.path)?;
                fs::write(&f.original.path, before.replace("1e-300", "2e-300"))?;
                changed.set(true);
            }
            Ok(())
        };
        assert!(
            adjust_matrix_read_source_with_plan_checked(
                &plan,
                MatrixSource::Converted(view),
                None,
                &schema,
                &output,
                &check
            )
            .is_err()
        );
        Ok(())
    })?;
    assert!(
        changed.get(),
        "test must mutate an original after real output bytes exist"
    );
    assert_eq!(fs::read(&destination)?, b"prior result");
    assert_eq!(fs::read_dir(&output.corr_dir)?.count(), 1);
    assert_eq!(f.resources.pool().snapshot()?.memory_bytes, 0);
    Ok(())
}

#[test]
fn scientific_reader_keeps_typed_axes_and_observes_cancellation_and_late_authority_changes()
-> Result<()> {
    let f = Fixture::new(true, true)?;
    f.with_view(projection::request(&f.choice)?, |view| {
        let reader = ScientificMatrixReader::open(MatrixSource::Converted(view), &|| Ok(()))?;
        assert_eq!(reader.columns(&|| Ok(()))?, ["S1", "S2", "S3", "S4"]);
        assert_eq!(reader.row_id(0, &|| Ok(()))?, "g\tλ");
        assert_eq!(
            reader.row_values(0, &|| Ok(()))?[1].to_bits(),
            (-0.0_f64).to_bits()
        );
        assert!(
            reader
                .row_values(0, &|| bail!("cancelled scientific consumer"))
                .is_err()
        );
        fs::write(&f.original.path, b"changed original authority")?;
        assert!(reader.finish(&|| Ok(())).is_err());
        Ok(())
    })?;
    assert_eq!(f.resources.pool().snapshot()?.memory_bytes, 0);
    // Ordinary source identity is unchanged by the new typed API.
    let original = ManifestArtifact::snapshot("MATRIX", &f.plain)?;
    assert_eq!(MatrixSource::Original(&original).identity(), original);
    Ok(())
}
