//! Catalog authority must remain identical across capacity admission.
use super::*;
#[test]
fn catalog_fingerprint_rejects_a_path_boundary_change_before_cleanup() -> Result<()> {
    let root = tempfile::tempdir()?;
    let id = abandon(root.path(), "writer")?;
    let namespace = Namespace::load(root.path())?.unwrap();
    let original = namespace.live(&namespace.read(&id)?).join("values.h5");
    let bytes = fs::read(&original)?;
    let extra = namespace.root.join("recordsforeign");
    fs::write(&extra, b"unknown journal bytes")?;
    let inspection = claim(
        root.path(),
        ScratchMaintenancePlan::inspection_request(root.path()),
    )?;
    let plan = ScratchMaintenancePlan::capture(root.path(), root.path(), &inspection, &|| Ok(()))?
        .unwrap();
    drop(inspection);
    fs::rename(&extra, namespace.root.join("records/foreign"))?;
    let work = claim(root.path(), plan.request()?)?;
    assert!(
        plan.execute(&work, options(true), &|| Ok(())).is_err(),
        "moved unindexed metadata crossed a path-boundary fingerprint"
    );
    assert_eq!(fs::read(original)?, bytes);
    Ok(())
}

#[test]
fn catalog_fingerprint_rejects_changed_namespace_directory_authority() -> Result<()> {
    use sha2::{Digest, Sha256};
    let root = tempfile::tempdir()?;
    let id = abandon(root.path(), "writer")?;
    let namespace = Namespace::load(root.path())?.unwrap();
    let original = namespace.live(&namespace.read(&id)?).join("values.h5");
    let bytes = fs::read(&original)?;
    let inspection = claim(
        root.path(),
        ScratchMaintenancePlan::inspection_request(root.path()),
    )?;
    let plan = ScratchMaintenancePlan::capture(root.path(), root.path(), &inspection, &|| Ok(()))?
        .unwrap();
    drop(inspection);
    let records = namespace.root.join("records");
    let saved = root.path().join("old-records");
    fs::rename(&records, &saved)?;
    io::create_directory(&records)?;
    for entry in fs::read_dir(&saved)? {
        let entry = entry?;
        fs::rename(entry.path(), records.join(entry.file_name()))?;
    }
    // Controlled header substitution: even a self-consistent new directory and
    // checksummed header cannot replace the authority admitted by the old plan.
    let mut header = serde_json::to_value(&namespace.header)?;
    header["records"] = serde_json::to_value(Identity::capture(&records, true)?)?;
    let header: io::Header = serde_json::from_value(header)?;
    let checksum = hex::encode(Sha256::digest(serde_json::to_vec(&header)?));
    fs::write(
        namespace.root.join("namespace.json"),
        serde_json::to_vec(&serde_json::json!({"sha256":checksum,"value":header}))?,
    )?;
    let work = claim(root.path(), plan.request()?)?;
    assert!(
        plan.execute(&work, options(true), &|| Ok(())).is_err(),
        "namespace authority changed after inspection"
    );
    assert_eq!(fs::read(original)?, bytes);
    Ok(())
}
