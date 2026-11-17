use super::*;
use rnaa_core::resources::{Admission, PoolLimits, ReservationOwner, ResourcePool};
use std::{cell::Cell, fs};

struct Fixture {
    root: tempfile::TempDir,
    pool: ResourcePool,
}
impl Fixture {
    fn new() -> Result<Self> {
        let root = tempfile::tempdir()?;
        let pool = ResourcePool::open(&root.path().join("pool"))?;
        fs::create_dir(root.path().join("staging"))?;
        Ok(Self { root, pool })
    }
    fn project(&self) -> &Path {
        self.root.path()
    }
    fn staging(&self) -> std::path::PathBuf {
        self.root.path().join("staging")
    }
    fn source(&self, kind: &str, name: &str, bytes: impl AsRef<[u8]>) -> Result<ManifestArtifact> {
        let path = self.root.path().join(name);
        fs::write(&path, bytes)?;
        ManifestArtifact::snapshot(kind, &path)
    }
    fn reserve(&self, request: ResourceRequest) -> Result<ResourceReservation> {
        let owner = ReservationOwner {
            project_root: fs::canonicalize(self.project())?,
            attempt_id: uuid_like(),
            stage: "RETAINED_FORMAT_CONVERSION".into(),
            run_accession: None,
        };
        match self.pool.try_reserve(
            PoolLimits {
                cpu_threads: 2,
                memory_bytes: 2 * 1024 * 1024 * 1024,
                disk_headroom_bytes: 0,
            },
            owner,
            request,
        )? {
            Admission::Granted(work) => Ok(work),
            Admission::Wait(wait) => bail!("unexpected test admission wait: {wait:?}"),
        }
    }
    fn inspection(&self, input: &ManifestArtifact) -> Result<TextInspection> {
        let work = self.reserve(TextInspection::request(input)?)?;
        TextInspection::capture(input, TextLayout::Plain, &work, self.project(), &|| Ok(()))
    }
    fn plan(&self, input: &ManifestArtifact) -> Result<ConversionPlan> {
        self.plan_layout(input, TextLayout::Plain)
    }
    fn plan_layout(&self, input: &ManifestArtifact, layout: TextLayout) -> Result<ConversionPlan> {
        let work = self.reserve(TextInspection::request(input)?)?;
        let inspection = TextInspection::capture(input, layout, &work, self.project(), &|| Ok(()))?;
        drop(work);
        let work = self.reserve(inspection.planning_request()?)?;
        inspection.plan(&work, self.project(), &|| Ok(()))
    }
    fn empty_staging(&self) -> Result<bool> {
        use rnaa_core::codec_scratch::{NAMESPACE, ScratchCleanupOptions, ScratchMaintenancePlan};
        // Durable metadata is expected; no payload, unknown path or unfinished
        // owner may survive cooperative cleanup. Validate the journals through
        // the public admitted inspection path rather than ignoring the new tree.
        let entries = fs::read_dir(self.staging())?.collect::<std::io::Result<Vec<_>>>()?;
        if entries.is_empty() {
            return Ok(true);
        }
        if entries.len() != 1 || entries[0].file_name() != NAMESPACE {
            return Ok(false);
        }
        let work = self.reserve(ScratchMaintenancePlan::inspection_request(&self.staging()))?;
        let plan =
            ScratchMaintenancePlan::capture(self.project(), &self.staging(), &work, &|| Ok(()))?
                .context("scratch remains live after conversion")?;
        drop(work);
        let work = self.reserve(plan.request()?)?;
        let report = plan.execute(
            &work,
            ScratchCleanupOptions {
                apply: false,
                purge_expired: false,
                trash_days: 7,
                restore: None,
            },
            &|| Ok(()),
        )?;
        Ok(report.complete
            && report
                .entries
                .iter()
                .all(|e| e.state == "discarded" && e.action == "already_removed")
            && fs::read_dir(self.staging().join(NAMESPACE).join("live"))?
                .next()
                .is_none()
            && fs::read_dir(self.staging().join(NAMESPACE).join("trash"))?
                .next()
                .is_none())
    }
}
fn uuid_like() -> String {
    format!("conversion-test-{:?}", std::thread::current().id())
}

const DE: &str = "gene_id\tgene_symbol\tgene_biotype\tbaseMean\tlog2FoldChange\tlfcSE\tstat\tpvalue\tpadj\n\"g\tλ\"\t\"multi\nline\"\t\"type\"\"1\"\t1e-300\t-0\tNaN\tinf\tNA\t\ng2\t\t\t0\t2\t\t-inf\t0\t1\n";

#[test]
fn de_validity_ieee_bits_annotations_and_original_authority_survive_conversion() -> Result<()> {
    let f = Fixture::new()?;
    let source = f.source("DE_TABLE", "de.tsv", DE)?;
    let plan = f.plan_layout(&source, TextLayout::GeneAnnotations)?;
    assert_eq!(
        (plan.kind(), plan.rows(), plan.columns()),
        (ConversionKind::DeResults, 2, 6)
    );
    let work = f.reserve(plan.request(&f.staging())?)?;
    let converted = plan.convert(&work, f.project(), &f.staging(), &|| Ok(()))?;
    let receipt = converted.receipt();
    assert_eq!(receipt.source.checksum, source.checksum);
    assert_ne!(receipt.derived.checksum, source.checksum);
    assert_eq!(receipt.semantic_sha256, plan.semantic_sha256());
    assert_eq!(receipt.contract, "rnaa-retained-text-to-hdf5-v1");
    assert!(source.matches_file()?);
    assert_eq!(fs::read(&source.path)?, DE.as_bytes());
    let reader = rnaa_formats::table_h5::TableReader::from_frozen_file(
        crate::frozen_hdf5::freeze(&receipt.derived, &|| Ok(()))?,
    )?;
    let mut rows = Vec::new();
    reader.visit(&|| Ok(()), |row| {
        rows.push(row);
        Ok(())
    })?;
    assert_eq!(rows[0].id, "g\tλ");
    assert_eq!(
        rows[0].annotations,
        Some(("multi\nline".into(), "type\"1".into()))
    );
    assert_eq!(rows[0].values[0].unwrap().to_bits(), 1e-300_f64.to_bits());
    assert_eq!(rows[0].values[1].unwrap().to_bits(), (-0.0_f64).to_bits());
    assert_eq!(
        rows[0].values[2].unwrap().to_bits(),
        "NaN".parse::<f64>()?.to_bits()
    );
    assert_eq!(rows[0].values[3], Some(f64::INFINITY));
    assert_eq!(rows[0].values[4..], [None, None]);
    assert_eq!(rows[1].values[2], None);
    assert_eq!(rows[1].values[3], Some(f64::NEG_INFINITY));
    assert_eq!(rows[1].values[4..], [Some(0.0), Some(1.0)]);
    let path = receipt.derived.path.clone();
    drop(reader);
    drop(converted);
    assert!(!Path::new(&path).exists());
    assert!(f.empty_staging()?);
    Ok(())
}

#[test]
fn quant_reordered_headers_keep_witnessed_length_fractional_counts_and_tpm() -> Result<()> {
    let f = Fixture::new()?;
    let source=f.source("ABUNDANCE_TSV","abundance.tsv","tpm\ttarget_id\test_counts\tlength\teff_length\n1.25\t\"tx\"\"λ\"\t0.5\t999\t18.25\n0\ttx2\t-0\t12\t0\n")?;
    let plan = f.plan(&source)?;
    let work = f.reserve(plan.request(&f.staging())?)?;
    let result = plan.convert(&work, f.project(), &f.staging(), &|| Ok(()))?;
    assert_eq!(result.receipt().derived.kind, "ABUNDANCE_H5");
    let reader = rnaa_formats::quant_h5::QuantReader::from_frozen_file(
        crate::frozen_hdf5::freeze(&result.receipt().derived, &|| Ok(()))?,
    )?;
    let mut rows = Vec::new();
    reader.visit(&|| Ok(()), |row| {
        rows.push(row);
        Ok(())
    })?;
    assert_eq!(rows[0].target_id, "tx\"λ");
    assert_eq!(
        (
            rows[0].length,
            rows[0].eff_length,
            rows[0].est_counts,
            rows[0].tpm
        ),
        (999.0, 18.25, 0.5, 1.25)
    );
    assert_eq!(rows[1].est_counts.to_bits(), (-0.0_f64).to_bits());
    Ok(())
}

#[test]
fn counts_stream_over_chunk_boundaries_and_preserve_annotations_and_sample_order() -> Result<()> {
    let f = Fixture::new()?;
    let mut text =
        String::from("gene_id\tgene_symbol\tgene_biotype\tsampleB\tsampleA\tsampleC\tsampleD\n");
    for row in 0..2053 {
        text.push_str(&format!(
            "g{row}\ts{row}\tprotein\t{}\t0\t4294967295\t7\n",
            row + 1
        ));
    }
    let source = f.source("COUNTS", "counts.tsv", &text)?;
    let plan = f.plan_layout(&source, TextLayout::GeneAnnotations)?;
    let work = f.reserve(plan.request(&f.staging())?)?;
    let result = plan.convert(&work, f.project(), &f.staging(), &|| Ok(()))?;
    let diagnostic = crate::matrix_source::MatrixSource::Original(&result.receipt().derived);
    assert!(
        diagnostic
            .inspection_request()
            .err()
            .context("codec scratch gained a scientific matrix allowance")?
            .to_string()
            .contains("codec scratch")
    );
    assert!(
        crate::matrix_source::ScientificMatrixReader::open(diagnostic, &|| Ok(()))
            .err()
            .context("codec scratch gained a scientific reader")?
            .to_string()
            .contains("codec scratch")
    );
    let reader = rnaa_formats::matrix_h5::MatrixReader::from_frozen_file(
        crate::frozen_hdf5::freeze(&result.receipt().derived, &|| Ok(()))?,
        &|| Ok(()),
    )?;
    assert_eq!(
        reader.columns(&|| Ok(()))?,
        ["sampleB", "sampleA", "sampleC", "sampleD"]
    );
    for row in [0, 2047, 2048, 2052] {
        assert_eq!(reader.row_id(row, &|| Ok(()))?, format!("g{row}"));
        assert_eq!(
            reader.annotation(row, &|| Ok(()))?,
            (format!("s{row}"), "protein".into())
        );
        assert_eq!(
            reader.row_values(row, &|| Ok(()))?,
            [row as f64 + 1.0, 0.0, u32::MAX as f64, 7.0]
        );
    }
    assert!(reader.annotation(2053, &|| Ok(())).is_err());
    assert_eq!(fs::read(&source.path)?, text.as_bytes());
    Ok(())
}

#[test]
fn expression_dense_and_csv_size_factors_have_distinct_checked_contracts() -> Result<()> {
    let f = Fixture::new()?;
    for (kind, name, text, expected) in [
        (
            "VST",
            "expression.tsv",
            "gene_id\ts2\ts1\ng1\t-0\t1e-300\ng2\t-2.5\t1e300\n",
            ConversionKind::Expression,
        ),
        (
            "CORR_DENSE",
            "dense.tsv",
            "gene_id\tg2\tg1\ng2\tNaN\t-0\ng1\tinf\t1\n",
            ConversionKind::DenseCorrelation,
        ),
        (
            "SIZE_FACTORS",
            "factors.csv",
            "sample,size_factor\r\n\"s,λ\",1.25\r\ns2,2",
            ConversionKind::SizeFactors,
        ),
    ] {
        let source = f.source(kind, name, text)?;
        let plan = f.plan(&source)?;
        assert_eq!(plan.kind(), expected);
        let work = f.reserve(plan.request(&f.staging())?)?;
        let result = plan.convert(&work, f.project(), &f.staging(), &|| Ok(()))?;
        assert_eq!(result.receipt().rows, 2);
        assert!(source.matches_file()?);
    }
    assert!(f.empty_staging()?);
    Ok(())
}

#[test]
fn plain_sample_names_cannot_be_mistaken_for_annotation_or_identifier_headers() -> Result<()> {
    let f = Fixture::new()?;
    let source = f.source(
        "COUNTS",
        "counts.tsv",
        "gene_id\tgene_symbol\tgene_biotype\tgene_id\ng\t1\t2\t3\n",
    )?;
    let plan = f.plan_layout(&source, TextLayout::Plain)?;
    assert_eq!(plan.columns(), 3);
    let work = f.reserve(plan.request(&f.staging())?)?;
    let result = plan.convert(&work, f.project(), &f.staging(), &|| Ok(()))?;
    let reader = rnaa_formats::matrix_h5::MatrixReader::from_frozen_file(
        crate::frozen_hdf5::freeze(&result.receipt().derived, &|| Ok(()))?,
        &|| Ok(()),
    )?;
    assert!(!reader.shape().annotated);
    assert_eq!(
        reader.columns(&|| Ok(()))?,
        ["gene_symbol", "gene_biotype", "gene_id"]
    );
    assert_eq!(reader.row_values(0, &|| Ok(()))?, [1.0, 2.0, 3.0]);
    assert!(reader.annotation(0, &|| Ok(())).is_err());
    assert!(reader.annotation(1, &|| Ok(())).is_err());
    drop(reader);
    drop(result);
    drop(work);
    let annotated = f.plan_layout(&source, TextLayout::GeneAnnotations)?;
    assert_eq!(annotated.columns(), 1);
    assert_ne!(
        annotated.semantic_sha256(),
        plan.semantic_sha256(),
        "the same lexical header admits two meanings; producer evidence must choose explicitly"
    );
    Ok(())
}

#[test]
fn unsupported_or_lossy_inputs_are_refused_without_modifying_originals() -> Result<()> {
    let f = Fixture::new()?;
    for (kind, text) in [
        ("COUNTS", "gene_id\ts\ng\t-0\n"),
        ("COUNTS", "gene_id\ts\ng\t0.5\n"),
        ("COUNTS", "gene_id\ts\ng\t4294967296\n"),
        ("COUNTS", "gene_id\ts\ng\tNaN\n"),
        ("VST", "gene_id\ts\ng\tinf\n"),
        ("SIZE_FACTORS", "sample\tsize_factor\ns\t0\n"),
        (
            "DE_TABLE",
            "gene_id\tbaseMean\tlog2FoldChange\tlfcSE\tstat\tpvalue\tpadj\ng\tNA\t0\t1\t0\t1\t1\n",
        ),
        (
            "ABUNDANCE_TSV",
            "target_id\teff_length\test_counts\ttpm\ntx\t10\t1\t1\n",
        ),
        (
            "ABUNDANCE_TSV",
            "target_id\tlength\teff_length\test_counts\ttpm\ntx\t1.5\t1\t1\t1\n",
        ),
        (
            "ABUNDANCE_TSV",
            "target_id\tlength\teff_length\test_counts\ttpm\ntx\t10\t0\t1\t1\n",
        ),
        ("COUNTS", "gene_id\ts\ts\ng\t1\t2\n"),
        ("COUNTS", "gene_id\tgene_symbol\ts\ng\tsym\t1\n"),
        ("COUNTS", "gene_id\ts\ng\t1\t2\n"),
        ("CORR_DENSE", "gene_id\tg1\tg2\ng1\t1\t0\n"),
        ("COUNTS", "gene_id\ts\n\t1\n"),
        ("COUNTS", "gene_id\ts\n"),
    ] {
        let source = f.source(kind, "invalid.tsv", text)?;
        assert!(
            f.plan(&source).is_err(),
            "accepted lossy/invalid source {text:?}"
        );
        assert!(source.matches_file()?);
        assert!(f.empty_staging()?);
    }
    for (kind, name) in [
        ("CORR_EDGES", "edges.tsv"),
        ("COUNTS", "counts.rds"),
        ("ABUNDANCE_H5", "abundance.h5"),
    ] {
        let source = f.source(kind, name, b"not a supported conversion")?;
        assert!(TextInspection::request(&source).is_err());
    }
    Ok(())
}

#[test]
fn duplicate_rows_and_mismatched_dense_axes_cannot_create_derived_authority() -> Result<()> {
    let f = Fixture::new()?;
    for (kind, text) in [
        ("COUNTS", "gene_id\ts\ng\t1\ng\t2\n"),
        ("SIZE_FACTORS", "sample\tsize_factor\ns\t1\ns\t2\n"),
        (
            "ABUNDANCE_TSV",
            "target_id\tlength\teff_length\test_counts\ttpm\ntx\t10\t5\t1\t1\ntx\t10\t5\t2\t2\n",
        ),
        ("CORR_DENSE", "gene_id\tg1\tg2\ng2\t1\t0\ng1\t0\t1\n"),
    ] {
        let source = f.source(kind, "duplicate.tsv", text)?;
        let plan = f.plan(&source)?;
        let work = f.reserve(plan.request(&f.staging())?)?;
        assert!(
            plan.convert(&work, f.project(), &f.staging(), &|| Ok(()))
                .is_err()
        );
        assert!(f.empty_staging()?);
        assert!(source.matches_file()?);
    }
    Ok(())
}

#[test]
fn changed_sources_are_reauthenticated_after_each_resource_wait() -> Result<()> {
    let f = Fixture::new()?;
    let original = "gene_id\ts\ng\t1\n";
    let source = f.source("COUNTS", "counts.tsv", original)?;
    let inspection = f.inspection(&source)?;
    fs::write(&source.path, original.replace("\t1", "\t2"))?;
    let work = f.reserve(inspection.planning_request()?)?;
    assert!(inspection.plan(&work, f.project(), &|| Ok(())).is_err());
    drop(work);
    fs::write(&source.path, original)?;
    let plan = f.plan(&source)?;
    fs::write(&source.path, original.replace("\t1", "\t2"))?;
    let work = f.reserve(plan.request(&f.staging())?)?;
    assert!(
        plan.convert(&work, f.project(), &f.staging(), &|| Ok(()))
            .is_err()
    );
    assert!(f.empty_staging()?);
    Ok(())
}

#[test]
fn complete_memory_cpu_project_and_two_destination_disk_promises_are_required() -> Result<()> {
    let f = Fixture::new()?;
    let source = f.source("DE_TABLE", "de.tsv", DE)?;
    let plan = f.plan_layout(&source, TextLayout::GeneAnnotations)?;
    let required = plan.request(&f.staging())?;
    for invalid in 0..5 {
        let mut request = required.clone();
        match invalid {
            0 => request.cpu_threads = 0,
            1 => request.memory_bytes -= 1,
            2 => request.disks.pop().map(|_| ()).unwrap(),
            3 => {
                request.disks = vec![DiskRequest {
                    path: Path::new("/").into(),
                    bytes: required.disks.iter().map(|d| d.bytes).max().unwrap(),
                }];
            }
            _ => {
                request.disks[1].path = f.pool.root().into();
            }
        }
        let work = f.reserve(request)?;
        assert!(
            plan.convert(&work, f.project(), &f.staging(), &|| Ok(()))
                .is_err(),
            "accepted incomplete allowance {invalid}"
        );
        assert!(f.empty_staging()?);
    }
    let work = f.reserve(required)?;
    assert!(
        plan.convert(&work, &f.staging(), &f.staging(), &|| Ok(()))
            .is_err()
    );
    Ok(())
}

#[test]
fn cancellation_cleans_only_owned_staging_and_preserves_original_bytes() -> Result<()> {
    let f = Fixture::new()?;
    let source = f.source("DE_TABLE", "de.tsv", DE)?;
    let plan = f.plan_layout(&source, TextLayout::GeneAnnotations)?;
    let work = f.reserve(plan.request(&f.staging())?)?;
    // Count checkpoints on a warm run: files hashed once are answered from the
    // digest cache afterwards, so the first run passes more checkpoints.
    let calls = Cell::new(0);
    for _ in 0..2 {
        calls.set(0);
        drop(plan.convert(&work, f.project(), &f.staging(), &|| {
            calls.set(calls.get() + 1);
            Ok(())
        })?);
    }
    let total = calls.get();
    assert!(total > 20);
    for stop in [1, 2, 8, 20, total / 2, total - 1, total] {
        let calls = Cell::new(0);
        let error = plan
            .convert(&work, f.project(), &f.staging(), &|| {
                calls.set(calls.get() + 1);
                if calls.get() == stop {
                    bail!("controlled conversion cancellation");
                }
                Ok(())
            })
            .err()
            .context("cancellation was lost")?;
        assert!(format!("{error:#}").contains("controlled conversion cancellation"));
        assert!(
            f.empty_staging()?,
            "owned staging leaked at checkpoint {stop}"
        );
        assert_eq!(fs::read(&source.path)?, DE.as_bytes());
    }
    Ok(())
}

#[test]
fn bounded_extent_handles_long_quoted_utf8_empty_fields_bom_and_crlf() -> Result<()> {
    let f = Fixture::new()?;
    let id = "λ\"\n\t".repeat(40_000);
    let mut bytes = vec![0xef, 0xbb, 0xbf];
    {
        let mut writer = csv::WriterBuilder::new()
            .terminator(csv::Terminator::CRLF)
            .from_writer(&mut bytes);
        writer.write_record(["sample", "size_factor"])?;
        writer.write_record([&id, "1.25"])?;
        writer.flush()?;
    }
    let source = f.source("SIZE_FACTORS", "large.csv", &bytes)?;
    let inspection = f.inspection(&source)?;
    assert_eq!(inspection.extent.records, 2);
    assert_eq!(inspection.extent.max_fields, 2);
    assert_eq!(inspection.extent.max_record_bytes, id.len() as u64 + 4);
    let work = f.reserve(inspection.planning_request()?)?;
    let plan = inspection.plan(&work, f.project(), &|| Ok(()))?;
    drop(work);
    let work = f.reserve(plan.request(&f.staging())?)?;
    let result = plan.convert(&work, f.project(), &f.staging(), &|| Ok(()))?;
    assert_eq!(result.receipt().rows, 1);
    Ok(())
}

#[test]
fn independently_read_values_detect_same_length_ieee_bit_corruption() -> Result<()> {
    let f = Fixture::new()?;
    let source = f.source("DE_TABLE", "de.tsv", DE)?;
    let plan = f.plan_layout(&source, TextLayout::GeneAnnotations)?;
    let work = f.reserve(plan.request(&f.staging())?)?;
    let result = plan.convert(&work, f.project(), &f.staging(), &|| Ok(()))?;
    // Alter a valid number without changing layout or length. Byte authority
    // and the independent semantic witness must each detect it.
    let path = &result.receipt().derived.path;
    let mut bytes = fs::read(path)?;
    let pattern = (-0.0_f64).to_bits().to_le_bytes();
    let offsets = bytes
        .windows(8)
        .enumerate()
        .filter_map(|(index, part)| (part == pattern).then_some(index))
        .collect::<Vec<_>>();
    assert_eq!(
        offsets.len(),
        1,
        "fixture must identify one exact negative-zero payload"
    );
    bytes[offsets[0] + 7] = 0;
    fs::write(path, &bytes)?;
    assert!(!result.receipt().derived.matches_file()?);
    let changed = ManifestArtifact::snapshot("DE_TABLE", Path::new(path))?;
    let observed = semantic::read_hdf5(
        crate::frozen_hdf5::freeze(&changed, &|| Ok(()))?,
        plan.kind(),
        &|| Ok(()),
    )?;
    assert_ne!(
        observed, plan.summary,
        "signed zero is part of the exact semantic witness"
    );
    assert_eq!(fs::read(&source.path)?, DE.as_bytes());
    Ok(())
}
