use super::*;

#[test]
fn admitted_configuration_matches_normal_loading_and_rejects_growth() -> Result<()> {
    let root = tempfile::tempdir()?;
    let path = root.path().join("config.toml");
    ProjectConfig::default().save(&path)?;
    let bytes = fs::metadata(&path)?.len();
    assert_eq!(
        serde_json::to_value(ProjectConfig::load_checked(&path, bytes, &|| Ok(()))?)?,
        serde_json::to_value(ProjectConfig::load(&path)?)?
    );
    use std::io::Write;
    fs::OpenOptions::new()
        .append(true)
        .open(&path)?
        .write_all(b"\n# changed after admission\n")?;
    assert!(ProjectConfig::load_checked(&path, bytes, &|| Ok(())).is_err());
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
    assert!(ProjectConfig::load_checked(&path, bytes, &|| Ok(())).is_err());
    assert!(ProjectConfig::load(&path).is_err());
    ProjectConfig::default().save(&path)?;
    let bytes = fs::metadata(&path)?.len();
    let error =
        ProjectConfig::load_checked(&path, bytes, &|| anyhow::bail!("cancelled config reload"))
            .unwrap_err();
    assert!(format!("{error:#}").contains("cancelled config reload"));
    assert!(ProjectConfig::load(&path).is_ok());
    Ok(())
}
