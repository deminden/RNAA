use super::*;

#[test]
fn partial_sections_keep_defaults_without_enabling_omitted_qc_thresholds() -> Result<()> {
    let defaults: QuantConfig = toml::from_str("threads = 3")?;
    assert_eq!(defaults.threads, 3);
    assert_eq!(defaults.match_cache_mb, 256);
    assert_eq!(defaults.qc_gate.min_pass_rate, Some(0.60));

    let explicit: QuantConfig = toml::from_str("[qc_gate]\nmin_pass_rate = 0.75")?;
    assert_eq!(explicit.threads, 2);
    assert_eq!(explicit.qc_gate.min_pass_rate, Some(0.75));
    assert_eq!(explicit.qc_gate.max_low_quality_rate, None);
    assert!(toml::from_str::<QuantConfig>("unknown = 1").is_err());
    assert!(toml::from_str::<ProjectConfig>("[quant]\nthreads = 3").is_err());
    Ok(())
}
use crate::{
    Fence,
    error::{Condition, condition},
};

#[test]
fn admitted_configuration_matches_normal_loading_and_rejects_growth() -> Result<()> {
    let root = tempfile::tempdir()?;
    let path = root.path().join("config.toml");
    ProjectConfig::default().save(&path)?;
    let bytes = fs::metadata(&path)?.len();
    assert_eq!(
        serde_json::to_value(ProjectConfig::load_checked(&path, bytes, &Fence::never())?)?,
        serde_json::to_value(ProjectConfig::load(&path)?)?
    );
    use std::io::Write;
    fs::OpenOptions::new()
        .append(true)
        .open(&path)?
        .write_all(b"\n# changed after admission\n")?;
    assert!(ProjectConfig::load_checked(&path, bytes, &Fence::never()).is_err());
    assert!(ProjectConfig::load(&path).is_ok());
    Ok(())
}

#[test]
fn admitted_configuration_preserves_validation_and_cancellation() -> Result<()> {
    let root = tempfile::tempdir()?;
    let path = root.path().join("config.toml");
    let mut config = ProjectConfig::default();
    config.quant.fastq_max_line_mb = 0;
    fs::write(&path, toml::to_string(&config)?)?;
    let bytes = fs::metadata(&path)?.len();
    assert!(ProjectConfig::load_checked(&path, bytes, &Fence::never()).is_err());
    assert!(ProjectConfig::load(&path).is_err());
    ProjectConfig::default().save(&path)?;
    let bytes = fs::metadata(&path)?.len();
    let fence = Fence::new(&|| Err(Condition::Cancelled.into()));
    let error = ProjectConfig::load_checked(&path, bytes, &fence).unwrap_err();
    assert_eq!(condition(&error), Some(Condition::Cancelled));
    assert!(ProjectConfig::load(&path).is_ok());
    Ok(())
}
