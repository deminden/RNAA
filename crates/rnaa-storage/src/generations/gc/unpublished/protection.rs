//! Protection is independent of trash eligibility and rebuilt for each maintenance pass.
use super::*;

pub(super) struct Protection {
    paths: BTreeSet<PathBuf>,
    unresolved_retained_inputs: bool,
}
impl Protection {
    pub fn capture(db: &Database) -> Result<Self> {
        let project = fs::canonicalize(db.path().parent().context("project root missing")?)?;
        let mut value = Self {
            paths: BTreeSet::new(),
            unresolved_retained_inputs: false,
        };
        value.unresolved_retained_inputs =
            Graph::capture(db, |path| value.add(&project, path))?.unresolved_retained_inputs;
        for record in db.list_artifacts()? {
            value.add(&project, &record.path)?;
            if let Some(path) = record.shared_path {
                value.add(&project, &path)?;
            }
        }
        // Check both persisted settings and the current on-disk configuration.
        // Generic string traversal also covers newly added path settings.
        value.json(&project, &serde_json::from_str(&db.project()?.config_json)?)?;
        let config = project.join("rnaa.toml");
        if config.exists() {
            let parsed: toml::Value = toml::from_str(&fs::read_to_string(config)?)?;
            value.json(&project, &serde_json::to_value(parsed)?)?;
        }
        Ok(value)
    }
    fn json(&mut self, project: &Path, value: &serde_json::Value) -> Result<()> {
        match value {
            serde_json::Value::String(path) => self.add(project, path)?,
            serde_json::Value::Array(values) => {
                for value in values {
                    self.json(project, value)?;
                }
            }
            serde_json::Value::Object(values) => {
                for value in values.values() {
                    self.json(project, value)?;
                }
            }
            _ => {}
        }
        Ok(())
    }
    fn add(&mut self, project: &Path, raw: &str) -> Result<()> {
        if raw.is_empty() || (!Path::new(raw).is_absolute() && raw.contains("://")) {
            return Ok(());
        }
        let path = Path::new(raw);
        let path = if path.is_absolute() {
            path.to_path_buf()
        } else {
            project.join(path)
        };
        self.paths
            .insert(super::super::super::canonical_missing_path(&path)?);
        Ok(())
    }
    pub fn reasons(&self, db: &Database, id: &str) -> Result<Vec<String>> {
        let mut reasons = Vec::new();
        if self.unresolved_retained_inputs {
            reasons.push("unresolved_retained_inputs".into());
        }
        for container in [
            tree::container(db, id, false, false)?,
            tree::container(db, id, true, false)?,
        ] {
            let descendants = self
                .paths
                .range(container.clone()..)
                .take_while(|path| path.starts_with(&container))
                .map(PathBuf::as_path);
            let ancestors = container
                .ancestors()
                .skip(1)
                .filter(|path| self.paths.contains(*path));
            reasons.extend(
                descendants
                    .chain(ancestors)
                    .map(|path| format!("referenced_path:{}", path.display())),
            );
        }
        reasons.sort();
        reasons.dedup();
        Ok(reasons)
    }
}
