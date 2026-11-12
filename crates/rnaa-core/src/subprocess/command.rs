//! Explicit guardian launch and native command description.
#[cfg(unix)]
use super::{DATA_ENV, FD_ENV};
use anyhow::Result;
use serde::{Deserialize, Serialize};
#[cfg(unix)]
use std::process::Command;
use std::{ffi::OsString, path::PathBuf};

#[derive(Clone, Debug)]
pub struct GuardianLaunch {
    pub executable: PathBuf,
    pub arguments: Vec<OsString>,
}
impl GuardianLaunch {
    pub fn current() -> Result<Self> {
        Ok(Self {
            executable: std::env::current_exe()?,
            arguments: Vec::new(),
        })
    }
}

/// A tool command with explicit environment overlays and inherited base environment.
/// Programs embedding this API must dispatch guardian mode before normal startup.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct GuardedCommand {
    program: OsString,
    arguments: Vec<OsString>,
    environment: Vec<(OsString, Option<OsString>)>,
}
impl GuardedCommand {
    pub fn new(program: impl Into<OsString>) -> Self {
        Self {
            program: program.into(),
            arguments: Vec::new(),
            environment: Vec::new(),
        }
    }
    pub fn arg(&mut self, value: impl AsRef<std::ffi::OsStr>) -> &mut Self {
        self.arguments.push(value.as_ref().to_owned());
        self
    }
    pub fn args<I, S>(&mut self, values: I) -> &mut Self
    where
        I: IntoIterator<Item = S>,
        S: AsRef<std::ffi::OsStr>,
    {
        for value in values {
            self.arg(value);
        }
        self
    }
    pub fn env(&mut self, key: impl Into<OsString>, value: impl Into<OsString>) -> &mut Self {
        self.environment.push((key.into(), Some(value.into())));
        self
    }
    pub fn env_remove(&mut self, key: impl Into<OsString>) -> &mut Self {
        self.environment.push((key.into(), None));
        self
    }
    #[cfg(unix)]
    pub(super) fn command(&self) -> Command {
        let mut command = Command::new(&self.program);
        command.args(&self.arguments);
        for (key, value) in &self.environment {
            match value {
                Some(value) => {
                    command.env(key, value);
                }
                None => {
                    command.env_remove(key);
                }
            }
        }
        command.env_remove(FD_ENV).env_remove(DATA_ENV);
        command
    }
}
