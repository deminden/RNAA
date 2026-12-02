//! Account for the writes to a fresh journaled HFS+ archive using its live vnode.
use std::{
    fs::{File, Metadata, OpenOptions},
    io::{self, Write},
    os::{
        fd::AsRawFd,
        unix::fs::{MetadataExt, OpenOptionsExt},
    },
    path::Path,
    time::{Duration, Instant},
};

// Revalidate during transfer checkpoints and long copies. A counter advances
// once per kernel write, skips zero, and cannot wrap during a short epoch.
const MAX_EPOCH: Duration = Duration::from_secs(10);

#[derive(Debug)]
pub struct HfsWriteProof {
    device: u64,
    inode: u64,
    count: u32,
    checked: Instant,
}

impl HfsWriteProof {
    /// Begin from a new inode whose generation count is one. The caller must
    /// route every write on this descriptor through `write_all`.
    pub fn create(path: &Path, mode: u32) -> io::Result<(File, Option<Self>)> {
        let checked = Instant::now();
        let file = OpenOptions::new()
            .read(true)
            .write(true)
            .create_new(true)
            .mode(mode)
            .open(path)?;
        let proof = (|| {
            if !journaled_hfs(&file) {
                return None;
            }
            let metadata = file.metadata().ok()?;
            let proof = Self {
                device: metadata.dev(),
                inode: metadata.ino(),
                count: 1,
                checked,
            };
            proof.matches(&file, path, 0).then_some(proof)
        })();
        Ok((file, proof))
    }

    pub fn write_all(&mut self, mut file: &File, mut bytes: &[u8]) -> io::Result<()> {
        while !bytes.is_empty() {
            match file.write(bytes) {
                Ok(0) => return Err(io::ErrorKind::WriteZero.into()),
                Ok(written) => {
                    self.count = self
                        .count
                        .checked_add(1)
                        .filter(|_| self.count != 0)
                        .unwrap_or(0);
                    bytes = &bytes[written..];
                }
                Err(error) if error.kind() == io::ErrorKind::Interrupted => continue,
                Err(error) => return Err(error),
            }
        }
        Ok(())
    }

    pub fn refresh(&mut self, file: &File, path: &Path, bytes: u64) -> bool {
        let checked = Instant::now();
        if !self.matches(file, path, bytes) {
            return false;
        }
        self.checked = checked;
        true
    }

    pub fn matches(&self, file: &File, path: &Path, bytes: u64) -> bool {
        let same_binding = |metadata: Metadata| {
            metadata.is_file()
                && metadata.dev() == self.device
                && metadata.ino() == self.inode
                && metadata.nlink() == 1
                && metadata.len() == bytes
        };
        self.count != 0
            && self.checked.elapsed() < MAX_EPOCH
            && writer_barrier(file)
            && path.symlink_metadata().is_ok_and(same_binding)
            && file.metadata().is_ok_and(same_binding)
            && generation(file) == Some(self.count)
            && self.checked.elapsed() < MAX_EPOCH
    }
}

fn journaled_hfs(file: &File) -> bool {
    let mut stat = std::mem::MaybeUninit::<libc::statfs>::uninit();
    // SAFETY: fstatfs writes into the supplied storage on success.
    if unsafe { libc::fstatfs(file.as_raw_fd(), stat.as_mut_ptr()) } != 0 {
        return false;
    }
    // SAFETY: successful fstatfs initialized stat, including the fixed-size type name.
    let stat = unsafe { stat.assume_init() };
    stat.f_fstypename
        .starts_with(&[b'h' as _, b'f' as _, b's' as _, 0])
        && stat.f_flags & libc::MNT_JOURNALED as u32 != 0
}

fn writer_barrier(file: &File) -> bool {
    let mut allocation = libc::fstore_t {
        fst_flags: libc::F_ALLOCATEALL,
        fst_posmode: libc::F_PEOFPOSMODE,
        fst_offset: 0,
        fst_length: 0,
        fst_bytesalloc: 0,
    };
    // SAFETY: F_PREALLOCATE takes a pointer to a writable fstore_t.
    // HFS+ takes its exclusive truncate lock before checking the zero-byte
    // request. In-flight writes hold that lock through their counter updates.
    let result = unsafe { libc::fcntl(file.as_raw_fd(), libc::F_PREALLOCATE, &mut allocation) };
    result == 0 && allocation.fst_bytesalloc == 0
}

fn generation(file: &File) -> Option<u32> {
    let mut attributes = libc::attrlist {
        bitmapcount: libc::ATTR_BIT_MAP_COUNT,
        reserved: 0,
        commonattr: libc::ATTR_CMN_GEN_COUNT,
        volattr: 0,
        dirattr: 0,
        fileattr: 0,
        forkattr: 0,
    };
    // Size and generation count are two consecutive 32-bit words. A writable
    // shared mapping makes the kernel report a generation count of zero.
    let mut output = [0_u32; 2];
    let size = std::mem::size_of_val(&output);
    // SAFETY: the attrlist selects one u32, and the output has room for both words.
    let result = unsafe {
        libc::fgetattrlist(
            file.as_raw_fd(),
            std::ptr::from_mut(&mut attributes).cast(),
            output.as_mut_ptr().cast(),
            size,
            libc::FSOPT_ATTR_CMN_EXTENDED,
        )
    };
    (result == 0 && output[0] as usize == size).then_some(output[1])
}
