use crate::error::Condition;
use anyhow::{Result, bail};
use serde::{Deserialize, Serialize};
use std::path::PathBuf;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
/// Cooperative capacities. A new admission must honor both its own limits and
/// every live reservation's limits; these are not operating-system RSS caps.
pub struct PoolLimits {
    pub cpu_threads: u64,
    pub memory_bytes: u64,
    pub disk_headroom_bytes: u64,
}
impl PoolLimits {
    pub(super) fn validate(self) -> Result<()> {
        if self.cpu_threads == 0 || self.memory_bytes == 0 {
            bail!("resource pool CPU and memory capacities must be positive");
        }
        Ok(())
    }
    pub(super) fn intersect(self, other: Self) -> Self {
        Self {
            cpu_threads: self.cpu_threads.min(other.cpu_threads),
            memory_bytes: self.memory_bytes.min(other.memory_bytes),
            disk_headroom_bytes: self.disk_headroom_bytes.max(other.disk_headroom_bytes),
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct DiskRequest {
    pub path: PathBuf,
    pub bytes: u64,
}

impl DiskRequest {
    pub fn new(path: impl Into<PathBuf>, bytes: u64) -> Self {
        Self {
            path: path.into(),
            bytes,
        }
    }
}

#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
/// CPU and memory held for the lifetime of work, plus additional bytes still to
/// be written. Callers must bound their work and reserve before allocation/growth.
pub struct ResourceRequest {
    pub cpu_threads: u64,
    pub memory_bytes: u64,
    pub disks: Vec<DiskRequest>,
}
impl ResourceRequest {
    /// Reserve work and additional bytes at the given destinations.
    pub fn new(cpu_threads: u64, memory_bytes: u64, disks: Vec<DiskRequest>) -> Self {
        Self {
            cpu_threads,
            memory_bytes,
            disks,
        }
    }

    /// Reserve CPU and memory for work that needs no additional disk space.
    pub fn compute(cpu_threads: u64, memory_bytes: u64) -> Self {
        Self::new(cpu_threads, memory_bytes, Vec::new())
    }

    /// Reserve work and additional bytes on one filesystem.
    pub fn on_disk(cpu_threads: u64, memory_bytes: u64, path: PathBuf, bytes: u64) -> Self {
        Self::new(
            cpu_threads,
            memory_bytes,
            vec![DiskRequest::new(path, bytes)],
        )
    }

    /// Ask for no more CPUs than there are. Work whose result depends on its number of
    /// threads starts them all the same.
    pub fn within_cpus(mut self, limits: PoolLimits) -> Self {
        self.cpu_threads = self.cpu_threads.min(limits.cpu_threads);
        self
    }

    pub fn disk_bytes(&self) -> Result<u64> {
        self.disks.iter().try_fold(0_u64, |sum, disk| {
            sum.checked_add(disk.bytes)
                .ok_or_else(|| anyhow::anyhow!("disk reservation total overflows"))
        })
    }

    pub(super) fn normalize_disk_paths(&mut self) -> Result<()> {
        for disk in &mut self.disks {
            disk.path = super::files::existing_path(&disk.path)?;
        }
        Ok(())
    }

    pub(super) fn validate(&self, limits: PoolLimits) -> Result<()> {
        limits.validate()?;
        if self.cpu_threads > limits.cpu_threads || self.memory_bytes > limits.memory_bytes {
            let resource = if self.cpu_threads > limits.cpu_threads {
                "cpu"
            } else {
                "memory"
            };
            return Err(crate::error::needs(Condition::ResourceRefused.with_message(
                "resource request exceeds its own CPU or memory capacity; reduce the request or increase its declared limit"
            ), crate::error::Need::Resource(resource)));
        }
        if self.cpu_threads == 0 && self.memory_bytes == 0 && self.disk_bytes()? == 0 {
            bail!("resource request must reserve CPU, memory or disk");
        }
        if self
            .disks
            .iter()
            .any(|disk| disk.path.as_os_str().is_empty() || disk.bytes == 0)
        {
            bail!("disk reservation paths and byte allowances must be nonempty");
        }
        Ok(())
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ReservationOwner {
    pub project_root: PathBuf,
    pub attempt_id: String,
    pub stage: String,
    pub run_accession: Option<String>,
}

/// All claims are admitted together, but each returned owner can release or
/// resize its allocation independently after the shared preparation finishes.
#[derive(Debug, Clone)]
pub struct ReservationClaim {
    pub owner: ReservationOwner,
    pub request: ResourceRequest,
}
pub type BundleAdmission = Admission<Vec<super::ResourceReservation>>;
impl ReservationOwner {
    pub fn new(
        project_root: impl Into<PathBuf>,
        stage: impl Into<String>,
        attempt_id: impl Into<String>,
        run_accession: Option<&str>,
    ) -> Self {
        Self {
            project_root: project_root.into(),
            attempt_id: attempt_id.into(),
            stage: stage.into(),
            run_accession: run_accession.map(str::to_owned),
        }
    }

    pub(super) fn validate(&self) -> Result<()> {
        if !self.project_root.is_absolute() || self.attempt_id.is_empty() || self.stage.is_empty() {
            bail!(
                "resource reservation requires an absolute project root, attempt identity and stage"
            );
        }
        Ok(())
    }
}
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ReservationSnapshot {
    pub reservation_id: String,
    pub owner: ReservationOwner,
    pub limits: PoolLimits,
    pub requested: ResourceRequest,
    pub created_at: String,
    pub owner_file_identity: OwnerFileIdentity,
    /// The host boot that admitted this claim, empty where it is unknown.
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub boot_session: String,
}

impl ReservationSnapshot {
    /// No process outlives the boot it started in, so neither does its claim.
    pub(super) fn predates(&self, boot_session: &str) -> bool {
        !self.boot_session.is_empty()
            && !boot_session.is_empty()
            && self.boot_session != boot_session
    }
}

pub use rnaa_runtime::file_identity::InodeIdentity as OwnerFileIdentity;

#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct PoolSnapshot {
    pub reservations: Vec<ReservationSnapshot>,
    pub cpu_threads: u64,
    pub memory_bytes: u64,
    pub pending_disk_bytes: u64,
    pub effective_limits: Option<PoolLimits>,
}
impl PoolSnapshot {
    pub(super) fn from_rows(reservations: Vec<ReservationSnapshot>) -> Result<Self> {
        let mut value = Self {
            reservations: vec![],
            cpu_threads: 0,
            memory_bytes: 0,
            pending_disk_bytes: 0,
            effective_limits: None,
        };
        for row in &reservations {
            row.owner.validate()?;
            row.requested.validate(row.limits)?;
            value.cpu_threads = value
                .cpu_threads
                .checked_add(row.requested.cpu_threads)
                .ok_or_else(|| anyhow::anyhow!("CPU reservation total overflows"))?;
            value.memory_bytes = value
                .memory_bytes
                .checked_add(row.requested.memory_bytes)
                .ok_or_else(|| anyhow::anyhow!("memory reservation total overflows"))?;
            value.pending_disk_bytes = value
                .pending_disk_bytes
                .checked_add(row.requested.disk_bytes()?)
                .ok_or_else(|| anyhow::anyhow!("disk reservation total overflows"))?;
            value.effective_limits = Some(
                value
                    .effective_limits
                    .map_or(row.limits, |limits| limits.intersect(row.limits)),
            );
        }
        if value.effective_limits.is_some_and(|limits| {
            value.cpu_threads > limits.cpu_threads || value.memory_bytes > limits.memory_bytes
        }) {
            bail!("resource catalog contains reservations beyond its live capacities");
        }
        value.reservations = reservations;
        Ok(value)
    }

    pub(super) fn mark(&self) -> u64 {
        use std::hash::{DefaultHasher, Hash, Hasher};
        let mut mark = DefaultHasher::new();
        for row in &self.reservations {
            row.reservation_id.hash(&mut mark);
            row.requested.memory_bytes.hash(&mut mark);
            for disk in &row.requested.disks {
                disk.bytes.hash(&mut mark);
            }
        }
        mark.finish()
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct AdmissionWait {
    pub resource: &'static str,
    pub requested: u64,
    pub available: u64,
    pub live_reservations: usize,
    /// How many of these this command holds.
    #[serde(skip)]
    pub own_reservations: usize,
    /// Changes whenever a task of RNAA starts, ends or uses up its share.
    #[serde(skip)]
    pub mark: u64,
    /// Where disk space is missing.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub path: Option<PathBuf>,
}

impl AdmissionWait {
    /// Other work ends by itself. Without any, more capacity is needed.
    pub fn need(&self) -> crate::error::Need {
        if self.live_reservations > 0 {
            crate::error::Need::Turn
        } else {
            crate::error::Need::resource(self.resource)
        }
    }
}

pub enum Admission<T = super::ResourceReservation> {
    Granted(T),
    Wait(AdmissionWait),
}

impl<T> Admission<T> {
    pub(super) fn map<U>(self, granted: impl FnOnce(T) -> U) -> Admission<U> {
        match self {
            Self::Granted(value) => Admission::Granted(granted(value)),
            Self::Wait(wait) => Admission::Wait(wait),
        }
    }
}
