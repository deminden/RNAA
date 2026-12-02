//! Retain only the normalized ID, first symbol and biotype for each gene.
use super::plan::InputTable;
use anyhow::{Context, Result, anyhow};
use rnaa_storage::Fence;
use std::collections::{BTreeSet, HashMap};

pub(super) type AnnotationMap = HashMap<String, (String, String)>;
pub(super) fn load(input: &InputTable, fence: &Fence<'_>) -> Result<AnnotationMap> {
    read_genes(
        input,
        fence,
        ["gene_name", "gene_biotype"],
        false,
        |[symbol, biotype]| (symbol.to_owned(), biotype.to_owned()),
    )
}

pub(in crate::corr) fn matching_genes(
    input: &InputTable,
    expected: &str,
    fence: &Fence<'_>,
) -> Result<BTreeSet<String>> {
    let rows = read_genes(input, fence, ["gene_biotype"], true, |[biotype]| {
        biotype == expected
    })?;
    fence.poll()?;
    Ok(rows
        .into_iter()
        .filter_map(|(id, matches)| matches.then_some(id))
        .collect())
}

fn read_genes<T, const N: usize>(
    input: &InputTable,
    fence: &Fence<'_>,
    fields: [&str; N],
    unique_columns: bool,
    value: impl Fn([&str; N]) -> T,
) -> Result<HashMap<String, T>> {
    let mut reader = input.reader(fence)?;
    let header = reader.headers()?;
    let column = |name: &str| {
        let label = if unique_columns {
            "biotype annotation"
        } else {
            "gene annotation"
        };
        let mut positions = header
            .iter()
            .enumerate()
            .filter(|(_, field)| *field == name);
        let first = if unique_columns {
            rnaa_runtime::at_most_one(positions, || {
                anyhow!("{label} has ambiguous {name} columns")
            })?
        } else {
            positions.next()
        };
        first
            .map(|(index, _)| index)
            .with_context(|| format!("{label} missing {name} column"))
    };
    let id = column("gene_id")?;
    let mut columns = [0; N];
    for (index, name) in columns.iter_mut().zip(fields) {
        *index = column(name)?;
    }
    let mut map = HashMap::new();
    let mut row = csv::StringRecord::new();
    while reader.read_record(&mut row)? {
        fence.check()?;
        let key = rnaa_storage::util::normalize_feature_id(row.get(id).unwrap_or_default());
        if !key.is_empty() {
            map.entry(key.into_owned())
                .or_insert_with(|| value(columns.map(|index| row.get(index).unwrap_or_default())));
        }
    }
    reader.into_inner().into_inner().finish()?;
    Ok(map)
}
