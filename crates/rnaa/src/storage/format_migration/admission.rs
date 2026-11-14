//! One resizable claim owns thin report state across phase boundaries. Decoded
//! catalogs and OS pins leave scope before any capacity or exclusion wait.
use anyhow::{Context, Result, bail};
use rnaa_core::{
    Database,
    generations::representations::{
        RepresentationMetadataPlan, RepresentationReadSession, RepresentationSession,
    },
    resources::{DiskRequest, ExecutionResources, ResourceRequest, ResourceReservation},
};
use std::{path::PathBuf, sync::Arc, time::Instant};

pub(super) struct Phases<'a, F> {
    pub io: rnaa_stages::format_conversion::ConversionIo,
    pub db: Database,
    pub resources: ExecutionResources,
    pub root: PathBuf,
    pub frames: u64,
    pub check: &'a F,
    work: Option<ResourceReservation>,
}
impl<'a, F: Fn() -> Result<()>> Phases<'a, F> {
    pub fn new(
        db: Database,
        resources: ExecutionResources,
        frames: u64,
        check: &'a F,
    ) -> Result<Self> {
        let root = db
            .path()
            .parent()
            .context("migration root missing")?
            .to_path_buf();
        let mut value = Self {
            io: rnaa_stages::format_conversion::ConversionIo::capture(&root, &root)?,
            db,
            resources,
            root,
            frames,
            check,
            work: None,
        };
        value.work = Some(
            value
                .resources
                .reserve("frames", value.idle_request(), &|| value.validate())?,
        );
        Ok(value)
    }
    fn idle_request(&self) -> ResourceRequest {
        ResourceRequest {
            cpu_threads: 0,
            memory_bytes: self.frames,
            disks: vec![DiskRequest {
                path: self.root.clone(),
                bytes: 64 * 1024,
            }],
        }
    }
    fn validate(&self) -> Result<()> {
        (self.check)()?;
        self.io.validate()
    }
    pub fn idle(&mut self) -> Result<()> {
        self.validate()?;
        let request = self.idle_request();
        if self
            .work
            .as_mut()
            .context("migration work missing")?
            .try_resize(request)?
            .is_some()
        {
            bail!("migration cannot retain its report allowance after releasing compute");
        }
        self.validate()?;
        Ok(())
    }
    pub fn retain(&mut self, frames: u64) -> Result<()> {
        if frames
            > self
                .work
                .as_ref()
                .context("migration work missing")?
                .snapshot()
                .requested
                .memory_bytes
        {
            bail!("migration report exceeds its admitted discovery frames");
        }
        self.frames = frames;
        self.idle()
    }
    fn admit(&mut self, mut request: ResourceRequest) -> Result<()> {
        request.memory_bytes = request
            .memory_bytes
            .checked_add(self.frames)
            .context("migration report and phase memory overflow")?;
        request.disks.push(DiskRequest {
            path: self.root.clone(),
            bytes: 64 * 1024,
        });
        if request.memory_bytes > self.resources.limits().memory_bytes {
            bail!("migration report and complete phase exceed configured memory capacity");
        }
        // No decoded data or pin can reach this method. Keep only admitted
        // report/plan frames while retrying the complete atomic resize.
        self.idle()?;
        let started = Instant::now();
        let mut announced = false;
        loop {
            self.validate()?;
            let wait = self
                .work
                .as_mut()
                .context("migration work missing")?
                .try_resize(request.clone())?;
            if let Some(wait) = wait {
                if !announced {
                    eprintln!("waiting for format migration {} capacity", wait.resource);
                    announced = true;
                }
            } else {
                self.validate()?;
                return Ok(());
            }
            self.pause(started)?;
        }
    }
    fn pause(&self, started: Instant) -> Result<()> {
        self.validate()?;
        if started.elapsed() >= self.resources.timeout() {
            bail!("format migration capacity or source remains busy; retry");
        }
        std::thread::sleep(std::time::Duration::from_millis(25));
        self.validate()
    }
    pub fn read<T>(
        &mut self,
        extra: ResourceRequest,
        mut operation: impl FnMut(&RepresentationReadSession, &ResourceReservation) -> Result<T>,
    ) -> Result<T> {
        let started = Instant::now();
        loop {
            self.validate()?;
            let metadata = self.db.representation_metadata_plan()?;
            self.admit(metadata.with_work(extra.clone())?)?;
            let work = Arc::new(self.work.take().context("migration work missing")?);
            let checked = || self.validate();
            let result = (|| {
                let Some(reader) =
                    self.db
                        .representation_read_session(metadata, work.clone(), &checked)?
                else {
                    return Ok(None);
                };
                operation(&reader, &work).map(Some)
            })();
            self.work =
                Some(Arc::try_unwrap(work).map_err(|_| {
                    anyhow::anyhow!("migration retained read authority across phases")
                })?);
            match result? {
                Some(value) => return Ok(value),
                None => {
                    self.idle()?;
                    self.pause(started)?;
                }
            }
        }
    }
    pub fn write<T>(
        &mut self,
        mut request: impl FnMut(RepresentationMetadataPlan) -> Result<ResourceRequest>,
        mut operation: impl FnMut(&RepresentationSession, &ResourceReservation) -> Result<T>,
    ) -> Result<T> {
        let started = Instant::now();
        loop {
            self.validate()?;
            let metadata = self.db.representation_metadata_plan()?;
            self.admit(request(metadata)?)?;
            let work = Arc::new(self.work.take().context("migration work missing")?);
            let checked = || self.validate();
            let result = (|| {
                let Some(session) =
                    self.db
                        .representation_migration_session(metadata, work.clone(), &checked)?
                else {
                    return Ok(None);
                };
                operation(&session, &work).map(Some)
            })();
            self.work =
                Some(Arc::try_unwrap(work).map_err(|_| {
                    anyhow::anyhow!("migration retained maintenance across phases")
                })?);
            match result? {
                Some(value) => return Ok(value),
                None => {
                    self.idle()?;
                    self.pause(started)?;
                }
            }
        }
    }
    pub fn wait_blob(
        &mut self,
        key: rnaa_core::generations::representations::RepresentationReadWait,
    ) -> Result<()> {
        self.validate()?;
        let mut request = key.request();
        request.memory_bytes = request
            .memory_bytes
            .checked_add(self.frames)
            .context("migration blob wait overflow")?;
        request.disks.push(DiskRequest {
            path: self.root.clone(),
            bytes: 64 * 1024,
        });
        if self
            .work
            .as_mut()
            .context("migration work missing")?
            .try_resize(request)?
            .is_some()
        {
            bail!("migration cannot release full work before its blob wait");
        }
        let started = Instant::now();
        while !key.available(&|| self.validate())? {
            self.pause(started)?;
        }
        Ok(())
    }
}
