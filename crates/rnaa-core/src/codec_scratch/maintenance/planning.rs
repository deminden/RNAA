//! Fixed-memory catalog witnesses and admitted metadata/report bounds.
use super::*;
use sha2::{Digest, Sha256, Sha512};
use std::io::Read;
#[cfg(unix)]
use std::os::unix::fs::{MetadataExt, OpenOptionsExt};
#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) struct Snapshot {
    pub(super) sha256: String,
    pub(super) entries: u64,
    pub(super) bytes: u64,
}

pub(super) fn validate_work(work: &ResourceReservation, request: &ResourceRequest) -> Result<()> {
    let snapshot = work.snapshot();
    if snapshot.requested.cpu_threads < request.cpu_threads
        || snapshot.requested.memory_bytes < request.memory_bytes
    {
        bail!("codec scratch requires its complete admitted metadata allowance");
    }
    crate::resources::validate_disk_destinations(&snapshot.requested.disks, &request.disks)
}
pub(super) fn snapshot(
    namespace: Option<&Namespace>,
    check: &impl Fn() -> Result<()>,
) -> Result<Snapshot> {
    let mut hasher = Sha256::new();
    framed(&mut hasher, b"rnaa-codec-scratch-catalog-v1");
    let mut bytes = 0_u64;
    let mut entries = 0_u64;
    // Hash each entry independently and combine commutatively: read_dir order
    // is not stable, and an inspection must not retain an unadmitted name list.
    let mut combined = [0_u8; 64];
    if let Some(namespace) = namespace {
        namespace.validate()?;
        // Bind the complete admitted namespace, including directory/lock
        // identities. A self-consistent replacement header is still new authority.
        framed(&mut hasher, &serde_json::to_vec(&namespace.header)?);
        for directory in ["", "records", "live", "trash"] {
            for entry in fs::read_dir(namespace.root.join(directory))? {
                check()?;
                let entry = entry?;
                if directory.is_empty() && known_root(&entry.file_name()) {
                    continue;
                }
                let m = entry.path().symlink_metadata()?;
                let mut item = Sha512::new();
                framed(&mut item, directory.as_bytes());
                let name = entry.file_name();
                framed(&mut item, name.as_encoded_bytes());
                item.update(m.len().to_le_bytes());
                framed(&mut item, format!("{:?}", m.modified()?).as_bytes());
                item.update([
                    u8::from(m.is_dir()),
                    u8::from(m.is_file()),
                    u8::from(m.file_type().is_symlink()),
                ]);
                #[cfg(unix)]
                {
                    item.update(m.dev().to_le_bytes());
                    item.update(m.ino().to_le_bytes());
                    item.update(m.nlink().to_le_bytes());
                }
                if matches!(directory, "" | "records") && m.is_file() && !m.file_type().is_symlink()
                {
                    bytes = bytes
                        .checked_add(m.len().min(RECORD_BYTES))
                        .context("scratch metadata size overflow")?;
                    #[cfg(unix)]
                    let single_link = m.nlink() == 1;
                    #[cfg(not(unix))]
                    let single_link = false;
                    if single_link {
                        let mut options = fs::OpenOptions::new();
                        options.read(true);
                        #[cfg(unix)]
                        options.custom_flags(libc::O_NOFOLLOW);
                        let mut input = options.open(entry.path())?;
                        let identity = Identity::from_metadata(&m, false)?;
                        if Identity::from_metadata(&input.metadata()?, false)? != identity {
                            bail!("codec metadata changed before inspection");
                        }
                        let mut buffer = [0_u8; 64 * 1024];
                        let mut limited =
                            Read::by_ref(&mut input).take(m.len().min(RECORD_BYTES) + 1);
                        loop {
                            check()?;
                            let n = limited.read(&mut buffer)?;
                            if n == 0 {
                                break;
                            }
                            item.update(&buffer[..n]);
                        }
                        let after = input.metadata()?;
                        if Identity::from_metadata(&after, false)? != identity
                            || Identity::capture(&entry.path(), false)? != identity
                            || after.len() != m.len()
                            || after.modified()? != m.modified()?
                        {
                            bail!("codec metadata changed during inspection");
                        }
                    }
                }
                let digest = item.finalize();
                let mut carry = 0_u16;
                for (a, b) in combined.iter_mut().rev().zip(digest.iter().rev()) {
                    let sum = u16::from(*a) + u16::from(*b) + carry;
                    *a = sum as u8;
                    carry = sum >> 8;
                }
                entries = entries
                    .checked_add(1)
                    .context("scratch entry count overflow")?;
            }
        }
    }
    hasher.update(combined);
    hasher.update(entries.to_le_bytes());
    Ok(Snapshot {
        sha256: hex::encode(hasher.finalize()),
        entries,
        bytes,
    })
}
fn framed<D: Digest>(hash: &mut D, bytes: &[u8]) {
    hash.update((bytes.len() as u64).to_le_bytes());
    hash.update(bytes);
}
pub(super) fn known_root(name: &std::ffi::OsStr) -> bool {
    matches!(
        name.to_str(),
        Some("records" | "live" | "trash" | "namespace.json" | "lock")
    )
}
