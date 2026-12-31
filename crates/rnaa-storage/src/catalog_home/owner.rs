//! Which computer has a project, told by files alone.
//!
//! - `use.N` is created once, by the computer that takes the project the Nth time.
//!   Only one can create it. The one with the largest number counts.
//! - `sign.N` is written again and again while its owner lives, and says when it ended.
//!
//! Clocks of computers differ, so a waiting command looks whether the sign changes.
use super::copies::Copies;
use crate::{
    error::Condition, filesystem::rename_replacing, resources::boot_session, util::host_name,
};
use anyhow::{Context, Result};
use serde::{Deserialize, Serialize};
use std::{
    fs,
    io::{ErrorKind, Write},
    path::{Path, PathBuf},
    time::{Duration, Instant, SystemTime},
};

/// How long to look for signs of a computer that may be gone.
#[derive(Clone, Copy)]
pub(super) struct Patience {
    pub gone: Duration,
    pub interval: Duration,
    /// How long to wait for a command on this computer that has the project only for itself.
    pub beside: Duration,
    /// The user's own limit for all of this.
    pub longest: Duration,
}

/// Someone else has the project now.
#[derive(Debug)]
pub(super) struct InUse(pub String);

impl InUse {
    pub fn error(message: String) -> anyhow::Error {
        crate::error::tag(Self(message).into(), Condition::ResourceRefused)
    }
}

impl std::fmt::Display for InUse {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        formatter.write_str(&self.0)
    }
}

impl std::error::Error for InUse {}

impl Default for Patience {
    fn default() -> Self {
        Self {
            // A cluster filesystem can stand still for a minute.
            gone: Duration::from_secs(120),
            interval: Duration::from_secs(1),
            // Copying a large catalog can take minutes.
            beside: Duration::from_secs(600),
            longest: Duration::MAX,
        }
    }
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
struct Sign {
    /// The local directory that has the catalog.
    home: String,
    host: String,
    boot: String,
    pid: u32,
    command: String,
    /// Grows with every sign.
    count: u64,
    ended: bool,
}

pub(super) struct Owner {
    number: u64,
    /// Nothing while the file is being written.
    sign: Option<Sign>,
}

pub(super) enum Seen {
    Free,
    Ours,
    Taken(Owner),
}

pub(super) fn directory(root: &Path) -> PathBuf {
    root.join(".rnaa_catalog")
}

fn numbers(root: &Path) -> Result<Vec<u64>> {
    let entries = match fs::read_dir(directory(root)) {
        Ok(entries) => entries,
        Err(error) if error.kind() == ErrorKind::NotFound => return Ok(Vec::new()),
        Err(error) => return Err(error.into()),
    };
    let mut numbers = Vec::new();
    for entry in entries {
        let name = entry?.file_name();
        let number = name.to_str().and_then(|name| name.strip_prefix("use."));
        numbers.extend(number.and_then(|number| number.parse::<u64>().ok()));
    }
    numbers.sort_unstable();
    Ok(numbers)
}

impl Owner {
    fn last(root: &Path) -> Result<Option<Self>> {
        let Some(number) = numbers(root)?.pop() else {
            return Ok(None);
        };
        let read = |name: &str| {
            let text = fs::read(directory(root).join(format!("{name}.{number}"))).ok()?;
            serde_json::from_slice(&text).ok()
        };
        Ok(Some(Self {
            number,
            sign: read("sign").or_else(|| read("use")),
        }))
    }

    pub fn look(copies: &Copies) -> Result<Seen> {
        Ok(match Self::last(copies.root())? {
            None => Seen::Free,
            Some(owner) => match &owner.sign {
                Some(sign) if sign.ended => Seen::Free,
                Some(sign) if sign.home == copies.id() => Seen::Ours,
                _ => Seen::Taken(owner),
            },
        })
    }

    /// Whether this computer has the project now.
    pub fn is(copies: &Copies) -> Result<bool> {
        Ok(matches!(Self::look(copies)?, Seen::Ours))
    }

    /// Take a free project, or wait for the one who was faster.
    pub fn claim(copies: &Copies, command: &str) -> Result<()> {
        let number = Self::last(copies.root())?.map_or(1, |owner| owner.number + 1);
        if Self::try_claim(copies, command, number)? {
            return Ok(());
        }
        match Self::last(copies.root())? {
            Some(other) => other.wait_until_free(copies, command, Patience::default()),
            None => Err(Condition::ResourceRefused.with_message("the project changes hands")),
        }
    }

    fn try_claim(copies: &Copies, command: &str, number: u64) -> Result<bool> {
        let directory = directory(copies.root());
        fs::create_dir_all(&directory)?;
        let path = directory.join(format!("use.{number}"));
        let mut file = match fs::File::create_new(&path) {
            Ok(file) => file,
            Err(error) if error.kind() == ErrorKind::AlreadyExists => return Ok(false),
            Err(error) => return Err(error).context("cannot take the project"),
        };
        file.write_all(&serde_json::to_vec(&Sign::now(copies, command, 0))?)?;
        file.sync_all()?;
        // Someone who looked long ago may create a number that is no longer the next.
        let all = numbers(copies.root())?;
        if all.last() != Some(&number) {
            fs::remove_file(&path)?;
            return Ok(false);
        }
        for old in all.into_iter().filter(|old| *old < number) {
            for name in ["sign", "use"] {
                let _ = fs::remove_file(directory.join(format!("{name}.{old}")));
            }
        }
        Ok(true)
    }

    /// Say that this computer still works on the project. Returns false if it lost it.
    pub fn sign(copies: &Copies, command: &str) -> Result<bool> {
        Self::write(copies, command, false)
    }

    pub fn release(copies: &Copies) -> Result<()> {
        Self::write(copies, "", true).map(drop)
    }

    fn write(copies: &Copies, command: &str, ended: bool) -> Result<bool> {
        let Some(owner) = Self::last(copies.root())? else {
            // Someone removed the files. That is no reason to stop.
            return Self::try_claim(copies, command, 1);
        };
        let before = owner
            .sign
            .context("the owner of the project is not readable")?;
        if before.home != copies.id() {
            return Ok(false);
        }
        let command = if ended { &before.command } else { command };
        let sign = Sign {
            ended,
            ..Sign::now(copies, command, before.count + 1)
        };
        let target = directory(copies.root()).join(format!("sign.{}", owner.number));
        let staged = target.with_extension(format!("{}.new", owner.number));
        fs::write(&staged, serde_json::to_vec(&sign)?)?;
        rename_replacing(&staged, &target)?;
        Ok(true)
    }

    /// The process ended on this computer without a word.
    pub fn is_dead_here(&self) -> bool {
        self.sign.as_ref().is_some_and(|sign| {
            sign.host == host_name()
                && (sign.boot != boot_session() || !crate::process_memory::is_alive(sign.pid))
        })
    }

    /// Wait for an owner that says nothing any more, and take its place.
    pub fn wait_until_free(
        &self,
        copies: &Copies,
        command: &str,
        patience: Patience,
    ) -> Result<()> {
        let who = self.sign.as_ref().map_or_else(String::new, Sign::name);
        let started = Instant::now();
        let mut told = false;
        while !self.is_dead_here() && started.elapsed() < patience.gone {
            if started.elapsed() >= patience.longest {
                return Err(InUse::error(format!(
                    "this project was last used {who}, and it is not known yet whether that ended"
                )));
            }
            std::thread::sleep(patience.interval);
            let now = Self::last(copies.root())?;
            let same = now
                .as_ref()
                .is_some_and(|now| now.number == self.number && now.sign == self.sign);
            if !same {
                if let Seen::Taken(other) = Self::look(copies)? {
                    let who = other.sign.as_ref().map_or(who, Sign::name);
                    return Err(InUse::error(format!(
                        "this project is in use {who}. One computer at a time can change it; `rnaa status` works meanwhile"
                    )));
                }
                break;
            }
            if !std::mem::replace(&mut told, true) {
                eprintln!(
                    "waiting: this project was last used {who}. It is taken over if there is no sign of that for {} s",
                    patience.gone.as_secs()
                );
            }
        }
        // Between two of these, someone else may have been faster.
        let number = Self::last(copies.root())?.map_or(1, |owner| owner.number + 1);
        if !Self::try_claim(copies, command, number)? {
            return Err(Condition::ResourceRefused
                .with_message("another computer took this project just now; try again"));
        }
        Ok(())
    }

    /// Who uses the project on another computer, if there was a sign lately.
    pub fn describe(root: &Path) -> Result<Option<String>> {
        let Some(owner) = Self::last(root)? else {
            return Ok(None);
        };
        let Some(sign) = owner.sign.as_ref().filter(|sign| !sign.ended) else {
            return Ok(None);
        };
        if owner.is_dead_here() {
            return Ok(None);
        }
        let file = |name: &str| directory(root).join(format!("{name}.{}", owner.number));
        let changed = fs::metadata(file("sign"))
            .or_else(|_| fs::metadata(file("use")))
            .and_then(|data| data.modified());
        // Here the clocks matter, so this allows for some minutes between them.
        let age = changed.map_or(Duration::ZERO, |time| {
            SystemTime::now().duration_since(time).unwrap_or_default()
        });
        let silent = age > Duration::from_secs(300);
        Ok((!silent).then(|| format!("{}, last sign {} s ago", sign.name(), age.as_secs())))
    }
}

impl Sign {
    fn now(copies: &Copies, command: &str, count: u64) -> Self {
        Self {
            home: copies.id().into(),
            host: host_name(),
            boot: boot_session().into(),
            pid: std::process::id(),
            command: command.into(),
            count,
            ended: false,
        }
    }

    fn name(&self) -> String {
        format!("on {} by `rnaa {}`", self.host, self.command)
    }
}
