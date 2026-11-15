//! Diagnostic byte verification and durable move/delete recovery.
use super::*;
pub(super) fn observe(
    namespace: &Namespace,
    record: &Record,
    trash: bool,
    check: &impl Fn() -> Result<()>,
) -> Result<Option<Payload>> {
    namespace.verify_directory(record, trash, false)?;
    let path = namespace.location(record, trash).join("values.h5");
    let Some(identity) = record.file else {
        return Ok(None);
    };
    if Identity::capture(&path, false)? != identity {
        bail!("scratch payload identity changed");
    }
    let file = crate::ManifestArtifact::snapshot_checked("CODEC_SCRATCH", &path, check)?;
    if file.bytes > record.maximum_output || Identity::capture(&path, false)? != identity {
        bail!("scratch payload exceeds its recorded bound or changed");
    }
    Ok(Some(Payload {
        identity,
        bytes: file.bytes,
        sha256: file.checksum,
    }))
}
pub(super) fn verify_payload(
    namespace: &Namespace,
    record: &Record,
    trash: bool,
    partial: bool,
    check: &impl Fn() -> Result<()>,
) -> Result<()> {
    if !namespace.verify_directory(record, trash, partial)? {
        return Ok(());
    }
    let path = namespace.location(record, trash).join("values.h5");
    if partial
        && path
            .symlink_metadata()
            .is_err_and(|e| e.kind() == std::io::ErrorKind::NotFound)
    {
        return Ok(());
    }
    if observe(namespace, record, trash, check)? != record.payload {
        bail!("scratch diagnostic bytes differ from the trash receipt");
    }
    Ok(())
}
pub(super) fn recover(
    namespace: &Namespace,
    record: &mut Record,
    check: &impl Fn() -> Result<()>,
) -> Result<()> {
    check()?;
    match record.state {
        State::Discarding => {
            namespace.remove_owned(record, false, true, check)?;
            record.state = State::Discarded;
            namespace.write(record)?;
        }
        State::Trashing | State::Restoring => {
            let trash = record.state == State::Restoring;
            let source = namespace.location(record, trash);
            let target = namespace.location(record, !trash);
            match (io::present(&source)?, io::present(&target)?) {
                (true, false) => {
                    verify_payload(namespace, record, trash, false, check)?;
                    check()?;
                    namespace.validate()?;
                    namespace.verify_directory(record, trash, false)?;
                    io::move_new(&source, &target)?;
                    io::sync_directory(source.parent().unwrap())?;
                    io::sync_directory(target.parent().unwrap())?;
                }
                (false, true) => {
                    verify_payload(namespace, record, !trash, false, check)?;
                }
                _ => bail!("scratch move has ambiguous or missing paths; preserve both"),
            }
            verify_payload(namespace, record, !trash, false, check)?;
            record.state = if trash {
                State::Abandoned
            } else {
                State::Trashed
            };
            namespace.write(record)?;
        }
        State::Purging => {
            verify_payload(namespace, record, true, true, check)?;
            check()?;
            namespace.remove_owned(record, true, true, check)?;
            record.state = State::Purged;
            namespace.write(record)?;
        }
        _ => {}
    }
    Ok(())
}
