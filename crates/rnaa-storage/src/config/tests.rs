use super::*;
use crate::model::{CorrelationMethod, GeneSet, OutputMode};

mod quant_validation_tests {
    use super::*;
    #[test]
    fn decoded_fastq_limits_are_checked_and_legacy_configs_get_bounded_lines() {
        let mut config = QuantConfig::default();
        assert_eq!(config.fastq_max_line_bytes().unwrap(), 1024 * 1024);
        assert_eq!(config.fastq_max_decoded_bytes().unwrap(), None);
        config.fastq_max_decoded_mb = 2;
        config.preprocess_max_input_mb = 1;
        assert_eq!(
            config.preprocess_max_decoded_bytes().unwrap(),
            Some(1024 * 1024)
        );
        config.preprocess_max_input_mb = 0;
        assert_eq!(
            config.preprocess_max_decoded_bytes().unwrap(),
            Some(2 * 1024 * 1024)
        );
        for (line, decoded, preprocess) in [
            (0, 0, 0),
            (usize::MAX, 0, 0),
            (1, usize::MAX, 0),
            (1, 0, usize::MAX),
        ] {
            let mut bad = config.clone();
            bad.fastq_max_line_mb = line;
            bad.fastq_max_decoded_mb = decoded;
            bad.preprocess_max_input_mb = preprocess;
            assert!(bad.validate().is_err());
        }
        let mut saved = serde_json::to_value(QuantConfig::default()).unwrap();
        saved.as_object_mut().unwrap().remove("fastq_max_line_mb");
        saved
            .as_object_mut()
            .unwrap()
            .remove("fastq_max_decoded_mb");
        let loaded: QuantConfig = serde_json::from_value(saved).unwrap();
        assert_eq!(loaded.fastq_max_line_mb, 1);
        assert_eq!(loaded.fastq_max_decoded_mb, 0);
    }
    #[test]
    fn mapping_cache_defaults_and_invalid_allowances_are_checked_before_allocation() {
        let config = QuantConfig::default();
        assert_eq!(config.match_cache_bytes().unwrap(), 256 * 1024 * 1024);
        for mb in [0, usize::MAX] {
            let invalid = QuantConfig {
                match_cache_mb: mb,
                ..config.clone()
            };
            assert!(invalid.validate().is_err());
        }
        let mut legacy = serde_json::to_value(&config).unwrap();
        legacy.as_object_mut().unwrap().remove("match_cache_mb");
        let legacy: QuantConfig = serde_json::from_value(legacy).unwrap();
        assert_eq!(legacy.match_cache_mb, 256);
    }
    #[test]
    fn scientific_parameters_must_be_positive_and_finite() {
        let mut config = QuantConfig::default();
        for value in [0.0, -1.0, f64::NAN, f64::INFINITY] {
            config.single_fragment_length = value;
            assert!(config.validate().is_err());
        }
        config.single_fragment_length = 250.0;
        config.single_fragment_sd = 30.0;
        assert!(config.validate().is_ok());
        config.qc_gate.min_pass_rate = Some(1.5);
        assert!(config.validate().is_err());
    }
    #[test]
    fn shipped_configuration_parses_and_typoed_sections_or_fields_fail() {
        let example = include_str!("../../../../configs/rnaa.example.toml");
        let config: ProjectConfig = toml::from_str(example).unwrap();
        config.validate().unwrap();
        for bad in [
            example.replace("[metadata]", "[metdata]"),
            example.replace("minimum_replicates", "minumum_replicates"),
            example.replace("[deseq2]\ndesign", "[deseq2]\ndesgin"),
            example.replace("read_timeout_seconds", "read_timout_seconds"),
        ] {
            assert!(
                toml::from_str::<ProjectConfig>(&bad).is_err(),
                "configuration typo must not be silently ignored"
            );
        }
        let mut future = config;
        future.project.schema_version = 2;
        assert_eq!(
            crate::error::condition(&future.validate().unwrap_err()),
            Some(crate::error::Condition::InvalidConfiguration)
        );
    }

    #[test]
    fn load_rejects_invalid_options_before_execution() -> Result<()> {
        let root = tempfile::tempdir()?;
        let config = root.path().join("rnaa.toml");
        for invalid in [
            "[resolver]\nprovider = 'unsupported'",
            "[resolver]\nfields = ['study_accession']",
            "[resolver]\nfields = ['run_accession']",
            "[resolver]\nfields = ['run_accession', 'study_accession', '']",
            "[resolver]\nfields = ['run_accession', 'study_accession', 'sample_accession,experiment_accession']",
            "[resolver]\nfields = ['run_accession', 'study_accession', 'run_accession']",
            "[download]\nmethod = 'unsupported'",
            "[download]\nmax_transfer_seconds = 9223372036854775807",
            "[refs]\ncustom_cdna = 'reference.fa'",
            "[refs]\ncustom_cdna = 'reference.fa'\ncustom_gtf = \"bad\\u0000.gtf\"",
            "[refs]\norganism = 'unsupported'",
            "[refs]\nensembl = '../../invalid'",
            "[refs]\norganism = 'human'\nensembl = 'M38'",
            "[refs]\nmax_source_line_mb = 8796093022208",
            "[quant]\ntrash_days = 9223372036854775807",
            "[corr]\noutput = 'edges:threshold=1.1'",
            "[corr]\noutput = 'edges:topk=0'",
            "[corr]\ngeneset = 'topvar:0'",
            "[corr]\ngeneset = 'mean_gt:NaN'",
            "[corr]\ngeneset = 'regex:['",
            "[corr]\ngeneset = 'genes:  '",
            "[corr]\nmodel = '~ condition +'",
            "[corr]\nmodel = '~ offset(age) + condition'",
            "[corr]\nmatrix = ''",
            "[corr]\nmatrix = \"bad\\u0000.h5\"",
            "[corr]\ngeneset = \"genes:bad\\u0000.tsv\"",
            "[corr]\nmax_memory_mb = 9223372036854775807",
            "[corr]\nadjust = 'none'\nmax_memory_mb = 9223372036854775807",
            "[corr.modules]\ngmt_path = ''\ntop_genes = 10\nmin_module_size = 2\nneighbors = 20\npermutations = 100\nseed = 42\npathway_min_size = 1",
            "[corr.modules]\ngmt_path = \"bad\\u0000.gmt\"\ntop_genes = 10\nmin_module_size = 2\nneighbors = 20\npermutations = 100\nseed = 42\npathway_min_size = 1",
            "[corr.modules]\ngmt_path = 'pathways.gmt'\ntop_genes = 10\nmin_module_size = 2\npermutations = 100\nseed = 42\npathway_min_size = 1",
            "[deseq2]\ntransform = 'rlog'",
            "[deseq2]\nindependent_filter_alpha = 1.0",
            "[deseq2]\ndesign = '~'",
            "[deseq2]\ndesign = '~ condition ~ batch'",
            "[deseq2]\nreduced_design = '~ (batch'",
        ] {
            fs::write(
                &config,
                format!("[project]\nname = 'test'\nschema_version = 1\n{invalid}"),
            )?;
            let error = ProjectConfig::load(&config).unwrap_err();
            assert_eq!(
                crate::error::condition(&error),
                Some(crate::error::Condition::InvalidConfiguration),
                "{invalid}: {error:#}",
            );
        }
        fs::write(
            &config,
            "[project]\nname = 'test'\nschema_version = 1\n[resolver]\nfields = ['run_accession', 'secondary_study_accession', 'sample_title']",
        )?;
        ProjectConfig::load(&config)?;
        Ok(())
    }

    #[test]
    fn parsed_correlation_specs_keep_request_spelling() -> Result<()> {
        let config: CorrConfig = toml::from_str(
            "method = 'SPEARMAN'\noutput = ' edges:topk=5 '\ngeneset = 'genes: genes.tsv'",
        )?;
        assert_eq!(*config.method.value(), CorrelationMethod::Spearman);
        assert_eq!(*config.output.value(), OutputMode::TopK { k: 5 });
        assert_eq!(*config.geneset.value(), GeneSet::Genes("genes.tsv".into()),);
        let json = serde_json::to_value(config)?;
        assert_eq!(json["method"], "SPEARMAN");
        assert_eq!(json["output"], " edges:topk=5 ");
        assert_eq!(json["geneset"], "genes: genes.tsv");
        Ok(())
    }

    #[test]
    fn gencode_presets_normalize_active_releases_and_preserve_custom_organisms() -> Result<()> {
        let mut config = RefsConfig::default();
        assert_eq!(config.gencode_source()?, (GencodeOrganism::Human, None));
        config.ensembl = "49".into();
        assert_eq!(
            config.gencode_source()?,
            (GencodeOrganism::Human, Some("v49".into()))
        );
        config.organism = "mouse".into();
        config.ensembl = "vM38".into();
        assert_eq!(
            config.gencode_source()?,
            (GencodeOrganism::Mouse, Some("M38".into()))
        );
        config.organism = "custom species".into();
        config.custom_cdna = "custom.fa".into();
        config.custom_gtf = "custom.gtf".into();
        config.validate()?;
        Ok(())
    }
}

mod nuisance_model_tests {
    use super::*;

    #[test]
    fn correlation_nuisance_model_defaults_explicitly_and_ignores_the_de_design() -> Result<()> {
        // A config that omits [corr] keeps the documented nuisance model,
        // whatever the DE design says.
        let mut config = ProjectConfig::default();
        config.deseq2.design = "~ condition".into();
        let corr: CorrConfig = toml::from_str("")?;
        assert_eq!(corr.adjust, Adjustment::Residualize);
        assert_eq!(corr.model, "~ batch + condition");
        assert_eq!(config.corr.model, corr.model);
        assert_ne!(config.corr.model, config.deseq2.design);
        config.corr.adjust = Adjustment::None;
        config.corr.model = "unused when adjustment is none".into();
        config.deseq2.design = "~ offset(age) + relevel(condition, ref='~control')".into();
        config.validate()?;
        Ok(())
    }
}

mod initialization_tests {
    use super::*;

    #[test]
    fn configuration_creation_refuses_an_existing_destination() -> Result<()> {
        let root = tempfile::tempdir()?;
        let path = root.path().join("rnaa.toml");
        let config = ProjectConfig::default();
        config.create_file(&path)?;
        assert_eq!(
            ProjectConfig::load(&path)?.project.name,
            config.project.name
        );
        let edited = b"# My project\n[project]\nname = 'local fixture'\nschema_version = 1\n";
        fs::write(&path, edited)?;
        assert!(config.create_file(&path).is_err());
        assert_eq!(fs::read(&path)?, edited);
        assert_eq!(fs::read_dir(root.path())?.count(), 1);
        Ok(())
    }
}
