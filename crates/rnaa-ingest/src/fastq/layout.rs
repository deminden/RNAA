use anyhow::{Context, Result};
use rnaa_storage::{
    ArtifactKind, LibraryLayout, ManifestArtifact,
    error::{Condition, tag},
};
use std::{
    collections::{BTreeMap, BTreeSet},
    fs,
    path::Path,
};

#[derive(Debug)]
pub(super) struct Lane {
    pub first: usize,
    pub second: Option<usize>,
}
#[derive(Debug)]
pub(super) struct Layout {
    pub lanes: Vec<Lane>,
}
pub(super) fn inspect(layout: LibraryLayout, files: &[ManifestArtifact]) -> Result<Layout> {
    let layout = layout.of_reads();
    let (mut singles, mut first, mut second) = (Vec::new(), Vec::new(), Vec::new());
    let mut paths = BTreeSet::new();
    let mut trimmed = None;
    let mut mixed = false;
    for (index, file) in files.iter().enumerate() {
        let path = file.path();
        let canonical =
            fs::canonicalize(path).with_context(|| format!("missing FASTQ {}", path.display()))?;
        if !fs::metadata(&canonical)?.is_file() {
            return Err(Condition::InvalidInput.with_message(format_args!(
                "FASTQ inputs must be regular files: {}",
                path.display()
            )));
        }
        if !paths.insert(canonical) {
            return Err(Condition::InvalidInput
                .with_message(format_args!("duplicate FASTQ input {}", path.display())));
        }
        let kind: ArtifactKind = file
            .kind
            .parse()
            .map_err(|error| tag(error, Condition::InvalidInput))?;
        let group = match kind {
            ArtifactKind::FastqSingle | ArtifactKind::FastqTrimmedSingle => &mut singles,
            ArtifactKind::FastqR1 | ArtifactKind::FastqTrimmedR1 => &mut first,
            ArtifactKind::FastqR2 | ArtifactKind::FastqTrimmedR2 => &mut second,
            other => {
                return Err(Condition::InvalidInput.with_message(format_args!(
                    "unsupported FASTQ artifact {}",
                    other.as_str()
                )));
            }
        };
        group.push((path, index));
        mixed |= *trimmed.get_or_insert(kind.is_trimmed_fastq()) != kind.is_trimmed_fastq();
    }
    if mixed {
        return Err(
            Condition::InvalidInput.with_message("cannot mix original and preprocessed FASTQs")
        );
    }
    Ok(Layout {
        lanes: pair_lanes(layout, singles, first, second)?,
    })
}

fn pair_lanes(
    layout: LibraryLayout,
    mut singles: Vec<(&Path, usize)>,
    mut first: Vec<(&Path, usize)>,
    second: Vec<(&Path, usize)>,
) -> Result<Vec<Lane>> {
    if LibraryLayout::from_fastq_counts(singles.len(), first.len(), second.len()) != Some(layout) {
        return Err(Condition::InvalidInput.with_message(format_args!(
            "FASTQ files do not match declared {} layout: require single-end files or complete R1/R2 lane pairs",
            layout.as_str()
        )));
    }
    let lane = |first, second| Lane { first, second };
    if layout == LibraryLayout::Single {
        singles.sort_unstable_by_key(|&(path, _)| path);
        return Ok(singles
            .into_iter()
            .map(|(_, index)| lane(index, None))
            .collect());
    }
    if first.len() == 1 {
        return Ok(vec![lane(first[0].1, Some(second[0].1))]);
    }
    let first_marker = regex::Regex::new(r"(?i)(^|[._-])R?1([._-]|$)")?;
    let second_marker = regex::Regex::new(r"(?i)(^|[._-])R?2([._-]|$)")?;
    let mut mates = BTreeMap::new();
    for (path, index) in second {
        if mates
            .insert(lane_key(path, &second_marker)?, index)
            .is_some()
        {
            return Err(Condition::InvalidInput.with_message("ambiguous R2 lane names"));
        }
    }
    first.sort_unstable_by_key(|&(path, _)| path);
    first
        .into_iter()
        .map(|(path, index)| {
            let key = lane_key(path, &first_marker)?;
            let mate = mates.remove(&key).ok_or_else(|| {
                Condition::InvalidInput.with_message(format_args!("missing R2 for lane {key}"))
            })?;
            Ok(lane(index, Some(mate)))
        })
        .collect()
}

fn lane_key(path: &Path, expression: &regex::Regex) -> Result<String> {
    let name = path
        .file_name()
        .and_then(|name| name.to_str())
        .ok_or_else(|| Condition::InvalidInput.with_message("FASTQ basename must be UTF-8"))?;
    if expression.find_iter(name).count() != 1 {
        return Err(Condition::InvalidInput.with_message(format_args!(
            "ambiguous mate marker in multi-lane FASTQ {name}"
        )));
    }
    Ok(expression.replace(name, "${1}MATE${2}").into_owned())
}
