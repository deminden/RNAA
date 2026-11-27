use anyhow::{Context, Result, anyhow};
use rnaa_storage::{
    LibraryLayout,
    error::{Condition, tag},
    model::{ArtifactKind, VerifiedFile},
};
use std::{
    collections::{BTreeMap, BTreeSet},
    fs,
    path::{Path, PathBuf},
};

#[derive(Debug)]
pub(super) struct Lane {
    pub first: PathBuf,
    pub second: Option<PathBuf>,
}
#[derive(Debug)]
pub(super) struct Layout {
    pub lanes: Vec<Lane>,
}
pub(super) fn inspect(layout: LibraryLayout, files: &[VerifiedFile]) -> Result<Layout> {
    let (mut singles, mut first, mut second) = (Vec::new(), Vec::new(), Vec::new());
    let mut paths = BTreeSet::new();
    let trimmed = files
        .first()
        .is_some_and(|file| file.artifact_kind.is_trimmed_fastq());
    let mut mixed = false;
    for file in files {
        let path = fs::canonicalize(&file.path)
            .with_context(|| format!("missing FASTQ {}", file.path.display()))?;
        if !fs::metadata(&path)?.is_file() {
            return Err(tag(
                anyhow!(
                    "FASTQ inputs must be regular files: {}",
                    file.path.display()
                ),
                Condition::InvalidInput,
            ));
        }
        if !paths.insert(path) {
            return Err(tag(
                anyhow!("duplicate FASTQ input {}", file.path.display()),
                Condition::InvalidInput,
            ));
        }
        let group = match file.artifact_kind {
            ArtifactKind::FastqSingle | ArtifactKind::FastqTrimmedSingle => &mut singles,
            ArtifactKind::FastqR1 | ArtifactKind::FastqTrimmedR1 => &mut first,
            ArtifactKind::FastqR2 | ArtifactKind::FastqTrimmedR2 => &mut second,
            other => {
                return Err(tag(
                    anyhow!("unsupported FASTQ artifact {}", other.as_str()),
                    Condition::InvalidInput,
                ));
            }
        };
        group.push(file);
        mixed |= trimmed != file.artifact_kind.is_trimmed_fastq();
    }
    if mixed {
        return Err(tag(
            anyhow!("cannot mix original and preprocessed FASTQs"),
            Condition::InvalidInput,
        ));
    }
    Ok(Layout {
        lanes: pair_lanes(layout, singles, first, second)?,
    })
}

fn pair_lanes(
    layout: LibraryLayout,
    mut singles: Vec<&VerifiedFile>,
    mut first: Vec<&VerifiedFile>,
    second: Vec<&VerifiedFile>,
) -> Result<Vec<Lane>> {
    if LibraryLayout::from_fastq_counts(singles.len(), first.len(), second.len()) != Some(layout) {
        return Err(Condition::InvalidInput.with_message(format_args!(
            "FASTQ files do not match declared {} layout: require single-end files or complete R1/R2 lane pairs",
            layout.as_str()
        )));
    }
    let lane = |first: &VerifiedFile, second: Option<&VerifiedFile>| Lane {
        first: first.path.clone(),
        second: second.map(|file| file.path.clone()),
    };
    if layout == LibraryLayout::Single {
        singles.sort_by_key(|file| &file.path);
        return Ok(singles.into_iter().map(|file| lane(file, None)).collect());
    }
    if first.len() == 1 {
        return Ok(vec![lane(first[0], Some(second[0]))]);
    }
    let first_marker = regex::Regex::new(r"(?i)(^|[._-])R?1([._-]|$)")?;
    let second_marker = regex::Regex::new(r"(?i)(^|[._-])R?2([._-]|$)")?;
    let mut mates = BTreeMap::new();
    for file in second {
        if mates
            .insert(lane_key(&file.path, &second_marker)?, file)
            .is_some()
        {
            return Err(Condition::InvalidInput.with_message("ambiguous R2 lane names"));
        }
    }
    first.sort_by_key(|file| &file.path);
    first
        .into_iter()
        .map(|file| {
            let key = lane_key(&file.path, &first_marker)?;
            let mate = mates.remove(&key).ok_or_else(|| {
                Condition::InvalidInput.with_message(format_args!("missing R2 for lane {key}"))
            })?;
            Ok(lane(file, Some(mate)))
        })
        .collect()
}

fn lane_key(path: &Path, expression: &regex::Regex) -> Result<String> {
    let name = path
        .file_name()
        .and_then(|name| name.to_str())
        .ok_or_else(|| {
            tag(
                anyhow!("FASTQ basename must be UTF-8"),
                Condition::InvalidInput,
            )
        })?;
    if expression.find_iter(name).count() != 1 {
        return Err(tag(
            anyhow!("ambiguous mate marker in multi-lane FASTQ {name}"),
            Condition::InvalidInput,
        ));
    }
    Ok(expression.replace(name, "${1}MATE${2}").into_owned())
}
