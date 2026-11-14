//! Path lookup discovers a generation namespace, never a physical-format alias.
use super::*;

impl RepresentationReadSession {
    /// Resolve a current or retained project payload by its original canonical
    /// path. Validate every bounded catalog key before filtering in the same
    /// read-only snapshot. Changing an operational source or generation column
    /// cannot hide a damaged association and silently select original bytes.
    pub fn plan_selection_for_path(
        &self,
        original_path: &Path,
        check: &impl Fn() -> Result<()>,
    ) -> Result<Option<RepresentationReadPlan>> {
        check()?;
        if fs::canonicalize(original_path)? != original_path {
            bail!("representation lookup requires the original canonical path");
        }
        let root = self
            .db
            .path()
            .parent()
            .context("reader project root missing")?;
        let namespace = root.join(".rnaa_generations");
        let Ok(relative) = original_path.strip_prefix(&namespace) else {
            return Ok(None);
        };
        let mut components = relative.components();
        let Some(std::path::Component::Normal(generation)) = components.next() else {
            return Ok(None);
        };
        let Some(generation) = generation.to_str() else {
            bail!("generation namespace is not UTF-8");
        };
        if uuid::Uuid::parse_str(generation).is_err()
            || components.next() != Some(std::path::Component::Normal("payload".as_ref()))
            || components.clone().next().is_none()
            || components.any(|part| !matches!(part, std::path::Component::Normal(_)))
        {
            return Ok(None);
        }
        let rows = self.catalog_rows(generation, check)?;
        let original = rows
            .iter()
            .find(|row| {
                row.state == "COMMITTED"
                    && Path::new(&row.descriptor.source.source.path) == original_path
            })
            .map(|row| row.descriptor.source.source.clone());
        let Some(original) = original else {
            return Ok(None);
        };
        self.plan_selection(generation, &original, check)
    }
}
