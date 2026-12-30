//! Arguments of `rnaa storage` and `rnaa jobs`.
use clap::{Args, Subcommand};
use rnaa_storage::config::CleanupMode;
use std::path::PathBuf;

#[derive(Args, Debug)]
pub(crate) struct StorageArgs {
    /// Override the configured shared store location.
    #[arg(long, global = true)]
    pub(crate) shared_root: Option<PathBuf>,
    #[command(subcommand)]
    pub(crate) command: StorageCommand,
}

#[derive(Subcommand, Debug)]
pub(crate) enum StorageCommand {
    /// Measure project bytes and distinguish incomplete generations and trash.
    Usage {
        /// Also measure the shared store.
        #[arg(long)]
        include_shared: bool,
        /// List the individual entries.
        #[arg(long)]
        details: bool,
    },
    /// Inspect, trash, restore or expire count-backed FASTQ/SRA inputs.
    Files {
        #[command(subcommand)]
        command: FileStorageCommand,
    },
    /// Inspect and collect unreachable project generations.
    Generations {
        #[command(subcommand)]
        command: GenerationStorageCommand,
    },
    /// Show store-wide catalog ownership and durable pins as JSON.
    Status,
    /// Preview collection; --apply moves unowned blobs to reversible trash.
    Gc(GcArgs),
    /// Restore a blob by SHA-256 or sha256:<digest> identity.
    Restore {
        /// SHA-256 of the blob.
        blob: String,
    },
}

impl StorageCommand {
    /// The others work on the shared store only.
    pub(crate) fn needs_project(&self) -> bool {
        matches!(
            self,
            Self::Usage { .. } | Self::Files { .. } | Self::Generations { .. }
        )
    }

    pub(crate) fn only_reads(&self) -> bool {
        matches!(self, Self::Usage { .. })
    }
}

#[derive(Args, Debug)]
pub(crate) struct GcArgs {
    /// Make the change; without this only a preview is shown.
    #[arg(long)]
    pub(crate) apply: bool,
    /// Also delete trash whose original retention deadline has passed.
    #[arg(long)]
    pub(crate) purge_expired: bool,
    /// Retention for newly trashed items; cannot shorten existing deadlines.
    #[arg(long)]
    pub(crate) trash_days: Option<u64>,
}

#[derive(Subcommand, Debug)]
pub(crate) enum FileStorageCommand {
    /// List trashed FASTQ and SRA files as JSON.
    Status,
    /// Preview input cleanup. Explicit --apply moves complete run groups to trash.
    Clean {
        /// Which inputs to clean.
        #[arg(long, value_enum)]
        mode: Option<CleanupMode>,
        /// Only this run accession.
        #[arg(long)]
        run: Option<String>,
        /// Make the change; without this only a preview is shown.
        #[arg(long)]
        apply: bool,
        /// Days to keep the trashed files.
        #[arg(long)]
        trash_days: Option<u64>,
    },
    /// Preview expiration of existing trash without selecting new input files.
    Gc {
        /// Make the change; without this only a preview is shown.
        #[arg(long)]
        apply: bool,
        /// Permanently delete trash past its deadline.
        #[arg(long)]
        purge_expired: bool,
        /// Only this run accession.
        #[arg(long)]
        run: Option<String>,
    },
    /// Restore the complete run operation containing this file trash identity.
    Restore {
        /// Trash identity shown by `storage files status`.
        trash_id: String,
    },
}

#[derive(Subcommand, Debug)]
pub(crate) enum GenerationStorageCommand {
    /// List project generations and trash as JSON.
    Status,
    /// Reversible cleanup of tracked unpublished data from stopped jobs.
    Unpublished {
        #[command(subcommand)]
        command: UnpublishedStorageCommand,
    },
    /// Preview collection; --apply moves unused generations to trash.
    Gc(GcArgs),
    /// Restore a trashed generation.
    Restore {
        /// Generation identity.
        generation: String,
    },
    /// Protect a generation from collection.
    Keep {
        /// Generation identity.
        generation: String,
        /// Name for this protection.
        #[arg(long, default_value = "manual")]
        label: String,
    },
    /// Remove that protection.
    Unkeep {
        /// Generation identity.
        generation: String,
    },
}

#[derive(Subcommand, Debug)]
pub(crate) enum UnpublishedStorageCommand {
    /// List unpublished generations as JSON.
    Status,
    /// Preview collection; --apply moves unpublished data to trash.
    Gc(GcArgs),
    /// Restore diagnostic files; the generation remains unpublished.
    Restore {
        /// Generation identity.
        generation: String,
    },
}

#[derive(Args, Debug)]
pub(crate) struct JobsArgs {
    #[command(subcommand)]
    pub(crate) command: JobsCommand,
}

#[derive(Subcommand, Debug)]
pub(crate) enum JobsCommand {
    /// List recent job attempts.
    List {
        /// Emit JSON.
        #[arg(long)]
        json: bool,
    },
    /// Ask a running job to stop.
    Cancel {
        /// Attempt identity shown by `jobs list`.
        attempt: String,
    },
}
