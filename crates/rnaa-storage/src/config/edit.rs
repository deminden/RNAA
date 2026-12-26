//! Change settings in a user's `rnaa.toml` without touching the rest of it.
use super::{ProjectConfig, RefsConfig};
use anyhow::{Context, Result, bail};
use std::{fs, path::Path};

/// Set the reference in the file, and return each changed key with its value.
pub fn save_refs(path: &Path, refs: &RefsConfig) -> Result<Vec<(&'static str, String)>> {
    let text =
        fs::read_to_string(path).with_context(|| format!("failed to read {}", path.display()))?;
    let current = ProjectConfig::parse(&text, path)?.refs;
    let quoted = |value: &str| toml::Value::from(value).to_string();
    let values = |refs: &RefsConfig| {
        [
            ("organism", quoted(&refs.organism)),
            ("ensembl", quoted(&refs.ensembl)),
            ("custom_gtf", quoted(&refs.custom_gtf)),
            ("custom_cdna", quoted(&refs.custom_cdna)),
            ("include_alt", refs.include_alt.to_string()),
            ("index_k", refs.index_k.to_string()),
        ]
    };
    let changed: Vec<_> = values(refs)
        .into_iter()
        .zip(values(&current))
        .filter(|(new, old)| new != old)
        .map(|(new, _)| new)
        .collect();
    let edited = set_in_table(&text, "refs", &changed);
    if ProjectConfig::parse(&edited, path)?.refs != *refs {
        bail!(
            "cannot change [refs] in {}; set {} there and repeat the command",
            path.display(),
            changed
                .iter()
                .map(|(key, value)| format!("{key} = {value}"))
                .collect::<Vec<_>>()
                .join(", ")
        );
    }
    crate::util::publish_file(
        path,
        |staged| Ok(std::io::Write::write_all(staged, edited.as_bytes())?),
        &crate::Fence::never(),
    )?;
    Ok(changed)
}

/// Replace the lines of these keys, or add them below the table's header.
fn set_in_table(text: &str, table: &str, values: &[(&str, String)]) -> String {
    let header = format!("[{table}]");
    let mut lines: Vec<String> = text.lines().map(Into::into).collect();
    let start = lines
        .iter()
        .position(|line| {
            line.split('#')
                .next()
                .is_some_and(|line| line.trim() == header)
        })
        .unwrap_or_else(|| {
            lines.extend([String::new(), header]);
            lines.len() - 1
        });
    let end = lines[start + 1..]
        .iter()
        .position(|line| line.trim_start().starts_with('['))
        .map_or(lines.len(), |offset| start + 1 + offset);
    let mut added = Vec::new();
    for (key, value) in values {
        let line = format!("{key} = {value}");
        match lines[start + 1..end].iter_mut().find(|line| {
            line.split('=')
                .next()
                .is_some_and(|name| name.trim() == *key)
        }) {
            Some(current) => *current = line,
            None => added.push(line),
        }
    }
    lines.splice(start + 1..start + 1, added);
    lines.join("\n") + "\n"
}

#[cfg(test)]
#[test]
fn reference_settings_change_in_place_and_keep_comments() -> Result<()> {
    let root = tempfile::tempdir()?;
    let path = root.path().join("rnaa.toml");
    for text in [
        "# mine\n[project]\nname = \"p\"\nschema_version = 1\n\n[refs] # reference\nindex_k = 29\norganism = \"mouse\"\n\n[quant]\nthreads = 3 # keep\n",
        "# mine\n[project]\nname = \"p\"\nschema_version = 1\n[quant]\nthreads = 3 # keep\n",
    ] {
        fs::write(&path, text)?;
        let refs = RefsConfig {
            ensembl: "v50".into(),
            custom_cdna: "/a \"b\"/t.fa".into(),
            custom_gtf: "/a/t.gtf".into(),
            ..Default::default()
        };
        assert!(!save_refs(&path, &refs)?.is_empty());
        assert!(save_refs(&path, &refs)?.is_empty());
        let saved = fs::read_to_string(&path)?;
        assert_eq!(ProjectConfig::parse(&saved, &path)?.refs, refs);
        assert!(saved.starts_with("# mine\n") && saved.contains("threads = 3 # keep"));
    }
    Ok(())
}
