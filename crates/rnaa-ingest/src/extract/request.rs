//! What an extraction reads, and by what its result is known.
use super::*;

/// Reads of an archive while it is decoded.
pub(super) struct Source {
    pub(super) archive: Archive,
    pub(super) path: PathBuf,
    /// The archive's identity between its verification and its decoding.
    pub(super) observed: fs::Metadata,
    pub(super) references: Vec<ReferenceSequence>,
}

impl Source {
    /// Verify the archive, which can have tens of gigabytes, and read it in
    /// place. It is checked again after decoding.
    pub(super) fn open(
        witness: &ManifestArtifact,
        options: &ExtractOptions,
        fence: &Fence<'_>,
    ) -> Result<Self> {
        let path = fs::canonicalize(&witness.path)?;
        witness.require_current(fence, "archive changed before extraction")?;
        let observed = fs::metadata(&path)?;
        let mut archive = open(&path)?;
        let mut references = Vec::new();
        let needed = archive.references();
        if !needed.is_empty() {
            if !options.fetch_references {
                return Err(needs(
                    Condition::InvalidInput.with_message(
                        "this archive stores its reads as alignments and needs reference sequences from NCBI. Set fetch_references = true under [extract] in rnaa.toml to let RNAA fetch them, or download FASTQ instead",
                    ),
                    Need::Setting("extract.fetch_references"),
                ));
            }
            let cache = options.reference_cache.clone().ok_or_else(|| {
                needs(
                    Condition::InvalidConfiguration.with_message(
                        "HOME is not set; name a directory for extract.reference_cache in rnaa.toml",
                    ),
                    Need::Setting("extract.reference_cache"),
                )
            })?;
            references = References::open(&options.reference_resolver, &cache, fence)?
                .require(&needed)
                .context("this archive stores its reads as alignments")?;
            archive.set_references(Arc::new(cache));
        }
        archive.set_alignment_memory(ALIGNMENT_MEMORY as usize);
        Ok(Self {
            archive,
            path,
            observed,
            references,
        })
    }

    /// An unchanged identity proves that the verified bytes were decoded.
    pub(super) fn verify(&self, fence: &Fence<'_>) -> Result<()> {
        let unchanged = fs::metadata(&self.path).is_ok_and(|current| {
            rnaa_runtime::file_identity::same_observation(&self.observed, &current)
        });
        if !unchanged {
            return Err(Condition::InputChanged.with_message(format_args!(
                "archive changed during extraction: {}",
                self.path.display()
            )));
        }
        fence.poll()
    }
}

pub(super) fn validate_inputs(run: &RunRecord, archive: &ManifestArtifact) -> Result<()> {
    if run.run_accession.is_empty()
        || run.run_accession.len() > 240
        || !run
            .run_accession
            .bytes()
            .all(|b| b.is_ascii_alphanumeric() || b"_.-".contains(&b))
        || !matches!(
            run.library_layout,
            LibraryLayout::Single | LibraryLayout::Paired | LibraryLayout::PairedJoined
        )
        || !matches!(
            Path::new(&run.run_accession).components().next(),
            Some(Component::Normal(_))
        )
        || Path::new(&run.run_accession).components().count() != 1
    {
        return Err(Condition::InvalidInput.with_message(
            "extraction requires a safe run ID and a declared single/paired layout",
        ));
    }
    if archive.kind != "SRA"
        || archive.bytes == 0
        || archive.checksum_type != "sha256"
        || !fs::metadata(&archive.path)?.is_file()
    {
        return Err(Condition::InvalidInput
            .with_message("extraction requires one witnessed local SRA file"));
    }
    Ok(())
}

/// Whether RNAA 0.9 or earlier made these reads with the xsra program. RNAA's
/// own reader gives the same bytes, so finished extractions stay valid.
pub(super) fn from_xsra(
    request: &StageRequest<ExtractSettings>,
    stored: &StageRequest<serde_json::Value>,
) -> Result<bool> {
    let mut stored = stored.clone();
    if stored.engines.get("xsra").map(String::as_str) != Some("0.2.29") {
        return Ok(false);
    }
    stored.engines.clone_from(&request.engines);
    if let Some(parameters) = stored.parameters.as_object_mut() {
        parameters.remove("remote_references");
    }
    Ok(stored.digest()? == request.digest()?)
}

pub(super) fn scientific_request(
    run: &RunRecord,
    archive: &ManifestArtifact,
    split: bool,
) -> StageRequest<ExtractSettings> {
    let mut input = InputIdentity::from(archive);
    input.name = "archive.sra".into(); // Filename aliases do not change the decoded source.
    StageRequest::new(
        "extract",
        1,
        ExtractSettings {
            layout: run.library_layout,
            biological_only: true,
            all_spots: true,
            threads: 1,
            header_revision: 1,
            read_name_prefix: run.run_accession.clone(),
        },
    )
    .with_engines(if split {
        split::engines()
    } else {
        BTreeMap::from([("rnaa_sra_reader".into(), READER_VERSION.into())])
    })
    .with_inputs(vec![input])
}
