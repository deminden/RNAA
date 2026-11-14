use super::*;
use rnaa_core::config::MaintenanceConfig;

#[test]
fn unrelated_legacy_settings_do_not_block_valid_historical_conversion() -> Result<()> {
    let f = fixture(true)?;
    let path = ProjectPaths::new(f.root.path()).config_path;
    let mut text = fs::read_to_string(&path)?;
    text = text.replace("workers = 1", "workers = 0");
    text.push_str("\n[retired_scientific_setting]\nengine = 'old-native-engine'\n");
    fs::write(&path, text)?;
    assert!(ProjectConfig::load(&path).is_err());
    let before = fs::read(f.db.path())?;
    report(f.root.path(), &[])?;
    assert_eq!(fs::read(f.db.path())?, before);
    let value = report(f.root.path(), &["--apply"])?;
    assert_eq!(conversions(&value).len(), 2);
    assert!(
        conversions(&value)
            .iter()
            .all(|entry| entry["status"] == "converted")
    );
    assert!(f.db.verify_generation_head(&f.head)?);
    Ok(())
}

#[test]
fn missing_toml_uses_saved_pool_and_store_without_backfilling_old_settings() -> Result<()> {
    let f = fixture(false)?;
    let path = ProjectPaths::new(f.root.path()).config_path;
    let mut saved = serde_json::to_value(ProjectConfig::load(&path)?)?;
    let shared = f.root.path().join("saved-shared");
    saved["storage"]["shared_root"] = shared.display().to_string().into();
    saved["quant"]["workers"] = 0.into();
    saved["old_science"] = serde_json::json!({"engine":"legacy"});
    let raw = serde_json::to_string(&saved)?;
    let conn = Connection::open(f.db.path())?;
    conn.execute("UPDATE projects SET config_json=?1", [&raw])?;
    fs::remove_file(path)?;
    let inspector = Database::open_representation_inspection(f.root.path())?;
    let config: MaintenanceConfig = inspector.maintenance_config(&|| Ok(()))?;
    assert_eq!(
        config.resources.pool_root,
        f.root.path().join("pool").display().to_string()
    );
    assert_eq!(config.shared_root, shared.display().to_string());
    let value = report(f.root.path(), &["--apply"])?;
    assert!(
        conversions(&value)
            .iter()
            .all(|entry| entry["shared"] == true)
    );
    assert_eq!(
        conn.query_row("SELECT config_json FROM projects", [], |r| r
            .get::<_, String>(0))?,
        raw
    );
    assert!(f.db.verify_generation_head(&f.head)?);
    assert_eq!(
        producer::resources(f.root.path())?
            .pool()
            .snapshot()?
            .memory_bytes,
        0
    );
    Ok(())
}

#[test]
fn invalid_operational_settings_and_oversized_or_symlink_configs_cannot_publish() -> Result<()> {
    let f = fixture(false)?;
    let path = ProjectPaths::new(f.root.path()).config_path;
    let original = fs::read_to_string(&path)?;
    for invalid in [
        original.replace("wait_seconds = 30", "wait_seconds = 0"),
        original.replace("schema_version = 1", "schema_version = 2"),
        format!("{}\n{}", original, "#".repeat(1024 * 1024)),
    ] {
        fs::write(&path, invalid)?;
        assert!(!command(f.root.path(), &["--apply"])?.status.success());
        assert!(local_rows(&f.db)?.is_empty());
    }
    fs::remove_file(&path)?;
    let target = f.root.path().join("other.toml");
    fs::write(&target, &original)?;
    #[cfg(unix)]
    {
        std::os::unix::fs::symlink(&target, &path)?;
        assert!(!command(f.root.path(), &["--apply"])?.status.success());
        fs::remove_file(&path)?;
    }
    let conn = Connection::open(f.db.path())?;
    conn.execute(
        "UPDATE projects SET config_json=?1",
        [" ".repeat(1024 * 1024 + 1)],
    )?;
    let out = command(f.root.path(), &["--apply"])?;
    assert!(!out.status.success());
    assert!(
        String::from_utf8_lossy(&out.stderr).contains("saved maintenance configuration exceeds")
    );
    assert!(local_rows(&f.db)?.is_empty());
    assert!(f.db.verify_generation_head(&f.head)?);
    Ok(())
}
