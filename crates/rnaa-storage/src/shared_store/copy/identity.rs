//! On-disk inode identity and the device observed for one recovery attempt.
use super::{File, InodeIdentity, Result, fs, private_identity};
use serde::{Deserialize, Serialize};
use std::time::{SystemTime, UNIX_EPOCH};

#[derive(Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub(super) struct RecordedInode {
    pub(super) device: u64,
    inode: u64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub(super) durable: Option<DurableInode>,
}

#[derive(Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub(super) struct DurableInode {
    pub(super) volume: VolumeId,
    created: SystemTime,
}

impl RecordedInode {
    pub(super) fn capture(
        id: InodeIdentity,
        meta: &fs::Metadata,
        volume: Option<VolumeId>,
    ) -> Self {
        let durable = volume.and_then(|volume| {
            let created = meta.created().ok()?;
            created.duration_since(UNIX_EPOCH).ok()?;
            Some(DurableInode { volume, created })
        });
        Self {
            device: id.device,
            inode: id.inode,
            durable,
        }
    }

    pub(super) fn matches(
        &self,
        meta: &fs::Metadata,
        directory: bool,
        device: u64,
    ) -> Result<bool> {
        let current = private_identity(meta, directory)?;
        Ok(current.device == device
            && current.inode == self.inode
            && self
                .durable
                .as_ref()
                .is_none_or(|id| meta.created().ok() == Some(id.created)))
    }
}

#[derive(Clone, Copy, Debug, Deserialize, PartialEq, Eq, Serialize)]
pub(super) enum VolumeId {
    Darwin([u8; 16]),
    Ext([i32; 2]),
}

#[cfg(any(target_os = "macos", target_os = "linux"))]
fn filesystem(file: &File) -> Option<libc::statfs> {
    use std::{mem::MaybeUninit, os::fd::AsRawFd};
    let mut stat = MaybeUninit::uninit();
    // SAFETY: the descriptor is live and stat is writable for the syscall.
    if unsafe { libc::fstatfs(file.as_raw_fd(), stat.as_mut_ptr()) } != 0 {
        return None;
    }
    // SAFETY: fstatfs initialized stat on success.
    Some(unsafe { stat.assume_init() })
}

#[cfg(target_os = "linux")]
pub(super) fn volume_id(file: &File) -> Option<VolumeId> {
    let stat = filesystem(file)?;
    if stat.f_type as u64 != libc::EXT4_SUPER_MAGIC as u64 {
        return None;
    }
    // The ext filesystem derives f_fsid from the on-disk UUID. Linux fsid_t
    // contains two 32-bit integers, which libc does not expose by name.
    // SAFETY: both representations have the same size and valid bit patterns.
    let id: [i32; 2] = unsafe { std::mem::transmute(stat.f_fsid) };
    (id != [0; 2]).then_some(VolumeId::Ext(id))
}

#[cfg(target_os = "macos")]
pub(super) fn volume_id(file: &File) -> Option<VolumeId> {
    use std::{ffi::CStr, mem::size_of_val, os::fd::AsRawFd};
    let stat = filesystem(file)?;
    // SAFETY: statfs returns a terminated filesystem name.
    let name = unsafe { CStr::from_ptr(stat.f_fstypename.as_ptr()) };
    if !matches!(name.to_bytes(), b"hfs" | b"apfs") {
        return None;
    }
    let mut attributes = libc::attrlist {
        bitmapcount: libc::ATTR_BIT_MAP_COUNT,
        reserved: 0,
        commonattr: 0,
        volattr: libc::ATTR_VOL_INFO | libc::ATTR_VOL_UUID,
        dirattr: 0,
        fileattr: 0,
        forkattr: 0,
    };
    #[repr(C)]
    struct Volume {
        size: u32,
        uuid: [u8; 16],
    }
    let mut volume = Volume {
        size: 0,
        uuid: [0; 16],
    };
    // SAFETY: both structures are initialized and the buffer is the declared size.
    let result = unsafe {
        libc::fgetattrlist(
            file.as_raw_fd(),
            std::ptr::from_mut(&mut attributes).cast(),
            std::ptr::from_mut(&mut volume).cast(),
            size_of_val(&volume),
            0,
        )
    };
    (result == 0 && volume.size as usize == size_of_val(&volume) && volume.uuid != [0; 16])
        .then_some(VolumeId::Darwin(volume.uuid))
}

#[cfg(not(any(target_os = "macos", target_os = "linux")))]
pub(super) fn volume_id(_: &File) -> Option<VolumeId> {
    None
}
