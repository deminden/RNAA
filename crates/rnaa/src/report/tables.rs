//! One set of report summaries for portable tables and sealed native results.
use super::{find, number};
use anyhow::{Context, Result, bail};
use csv::StringRecord;
use rnaa_formats::table_h5::TableRow;
use rnaa_stages::analysis_tables::{TableFormat, open_table};
use rnaa_storage::{Fence, ManifestArtifact};
use std::{
    fs, io,
    path::{Path, PathBuf},
};

pub(super) fn cell(value: &str) -> String {
    value
        .replace('\\', "\\\\")
        .replace('|', "\\|")
        .replace(['\r', '\n'], " ")
}

pub(super) enum Tables<'a> {
    Export(&'a Path),
    Sealed(&'a [ManifestArtifact], &'a Fence<'a>),
}

pub(super) enum Input<'a> {
    Export(PathBuf),
    Sealed(&'a ManifestArtifact, &'a Fence<'a>),
}

pub(super) enum Row<'a> {
    Text(&'a StringRecord),
    Native(TableRow),
}

impl Row<'_> {
    pub fn text(&self, column: usize) -> Option<&str> {
        match self {
            Self::Text(row) => row.get(column),
            Self::Native(row) => (column == 0).then_some(row.id.as_str()),
        }
    }

    pub fn number(&self, column: usize) -> Option<f64> {
        match self {
            Self::Text(row) => row.get(column).and_then(number),
            Self::Native(row) => row
                .values
                .get(column.checked_sub(1)?)?
                .filter(|v| v.is_finite()),
        }
    }

    pub fn into_record(self) -> StringRecord {
        match self {
            Self::Text(row) => row.clone(),
            Self::Native(row) => std::iter::once(row.id)
                .chain(
                    row.values
                        .into_iter()
                        .map(|value| value.map_or_else(String::new, |v| v.to_string())),
                )
                .collect(),
        }
    }
}

impl<'a> Tables<'a> {
    pub fn find(&self, stem: &str) -> Option<Input<'a>> {
        match self {
            Self::Export(directory) => find(directory, stem).map(Input::Export),
            Self::Sealed(files, fence) => files
                .iter()
                .find(|source| {
                    Path::new(&source.path)
                        .file_stem()
                        .is_some_and(|name| name == stem)
                })
                .map(|source| Input::Sealed(source, fence)),
        }
    }

    pub fn scan<T>(
        &self,
        stem: &str,
        start: impl FnOnce(&StringRecord) -> T,
        visit: impl FnMut(&mut T, Row<'_>),
    ) -> Result<Option<T>> {
        self.find(stem)
            .map(|input| input.scan(start, visit))
            .transpose()
    }

    pub fn contrasts(&self) -> Result<Vec<Input<'a>>> {
        let contrast = |path: &Path| {
            path.file_stem()
                .and_then(|stem| stem.to_str())
                .is_some_and(|stem| stem.starts_with("de_") && !stem.ends_with("_annotated"))
        };
        match self {
            Self::Export(directory) => {
                let entries = match fs::read_dir(directory) {
                    Ok(entries) => entries,
                    Err(error) if error.kind() == io::ErrorKind::NotFound => return Ok(Vec::new()),
                    Err(error) => return Err(error.into()),
                };
                let mut inputs = Vec::new();
                for entry in entries {
                    let path = entry?.path();
                    if contrast(&path)
                        && path
                            .extension()
                            .is_some_and(|ext| ext == "tsv" || ext == "csv")
                    {
                        inputs.push(Input::Export(path));
                    }
                }
                Ok(inputs)
            }
            Self::Sealed(files, fence) => Ok(files
                .iter()
                .filter(|file| file.kind == "DE_TABLE" && contrast(Path::new(&file.path)))
                .map(|file| Input::Sealed(file, fence))
                .collect()),
        }
    }
}

impl Input<'_> {
    pub fn path(&self) -> &Path {
        match self {
            Self::Export(path) => path,
            Self::Sealed(file, _) => Path::new(&file.path),
        }
    }

    pub fn scan<T>(
        &self,
        start: impl FnOnce(&StringRecord) -> T,
        mut visit: impl FnMut(&mut T, Row<'_>),
    ) -> Result<T> {
        let Self::Sealed(source, fence) = self else {
            return scan_export(self.path(), start, |state, row| {
                visit(state, Row::Text(row))
            });
        };
        if self.path().extension().is_some_and(|ext| ext == "h5") {
            let TableFormat::Table(kind) = TableFormat::for_artifact(source) else {
                bail!("unsupported native report table {}", source.path);
            };
            let input = open_table(source, kind, fence)?;
            let headers = std::iter::once(kind.row_header())
                .chain(kind.columns().iter().copied())
                .collect();
            let mut state = start(&headers);
            input.visit(fence, |row| {
                visit(&mut state, Row::Native(row));
                Ok(())
            })?;
            return Ok(state);
        }
        let mut input = source.reader_checked(fence)?;
        let state = scan_text(&mut input, b'\t', start, |state, row| {
            visit(state, Row::Text(row));
        })?;
        input.finish()?;
        Ok(state)
    }

    pub fn scan_columns<T, const N: usize>(
        &self,
        names: [&str; N],
        initial: T,
        mut visit: impl FnMut(&mut T, [usize; N], Row<'_>),
    ) -> Result<Option<T>> {
        self.scan(
            |header| {
                let mut indices = [0; N];
                for (index, name) in indices.iter_mut().zip(names) {
                    *index = header.iter().position(|field| field == name)?;
                }
                Some((indices, initial))
            },
            |state, row| {
                if let Some((indices, values)) = state {
                    visit(values, *indices, row);
                }
            },
        )
        .map(|state| state.map(|(_, values)| values))
    }
}

pub(super) fn scan_export<T>(
    path: &Path,
    start: impl FnOnce(&StringRecord) -> T,
    visit: impl FnMut(&mut T, &StringRecord),
) -> Result<T> {
    let delimiter = if path.extension().is_some_and(|ext| ext == "csv") {
        b','
    } else {
        b'\t'
    };
    let file =
        fs::File::open(path).with_context(|| format!("failed to read {}", path.display()))?;
    scan_text(file, delimiter, start, visit)
}

fn scan_text<T>(
    input: impl io::Read,
    delimiter: u8,
    start: impl FnOnce(&StringRecord) -> T,
    mut visit: impl FnMut(&mut T, &StringRecord),
) -> Result<T> {
    let mut reader = csv::ReaderBuilder::new()
        .delimiter(delimiter)
        .flexible(true)
        .from_reader(input);
    let mut state = start(reader.headers()?);
    let mut row = StringRecord::new();
    while reader.read_record(&mut row)? {
        visit(&mut state, &row);
    }
    Ok(state)
}
