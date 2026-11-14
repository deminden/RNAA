//! Dependency-free encoding provenance shared with concrete numerical codecs.
use super::*;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ConversionKind {
    Quant,
    Counts,
    Expression,
    DenseCorrelation,
    DeResults,
    SizeFactors,
}

impl ConversionKind {
    /// The original registered role and its explicit exchange format select a
    /// contract. This is format discovery, not authority to read or publish data.
    pub fn for_input(input: &ManifestArtifact) -> Result<Self> {
        let kind = match input.kind.as_str() {
            "ABUNDANCE_TSV" => Self::Quant,
            "COUNTS" => Self::Counts,
            "NORM_COUNTS" | "VST" | "ADJUSTED_MATRIX" | "SELECTED_MATRIX" => Self::Expression,
            "CORR_DENSE" => Self::DenseCorrelation,
            "DE_TABLE" => Self::DeResults,
            "SIZE_FACTORS" => Self::SizeFactors,
            _ => bail!("artifact role does not have a retained text conversion contract"),
        };
        let extension = Path::new(&input.path).extension().and_then(|s| s.to_str());
        if !matches!(extension, Some("tsv"))
            && !(kind == Self::SizeFactors && extension == Some("csv"))
        {
            bail!("retained conversion requires an original TSV or size-factor CSV artifact");
        }
        Ok(kind)
    }
}

/// Conversion provenance, separate from the original producer/request/engine.
/// Paths are operational staging witnesses until durable project publication.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ConversionReceipt {
    pub contract: String,
    pub converter_version: String,
    pub dependency_lock_sha256: String,
    pub converter_build_sha256: String,
    pub kind: ConversionKind,
    pub source: ManifestArtifact,
    pub derived: ManifestArtifact,
    pub rows: u64,
    pub columns: u64,
    pub annotated: bool,
    pub semantic_sha256: String,
}

/// Planned encoding parameters, with no invented derived file or publication
/// capability. Used to diagnose pending operations before performing a conversion.
pub struct RepresentationEncoding<'a> {
    pub contract: &'a str,
    pub converter_version: &'a str,
    pub dependency_lock_sha256: &'a str,
    pub converter_build_sha256: &'a str,
    pub source: &'a ManifestArtifact,
    pub kind: ConversionKind,
    pub semantic_sha256: &'a str,
    pub rows: u64,
    pub columns: u64,
    pub annotated: bool,
}
impl<'a> From<&'a ConversionReceipt> for RepresentationEncoding<'a> {
    fn from(receipt: &'a ConversionReceipt) -> Self {
        Self {
            contract: &receipt.contract,
            converter_version: &receipt.converter_version,
            dependency_lock_sha256: &receipt.dependency_lock_sha256,
            converter_build_sha256: &receipt.converter_build_sha256,
            source: &receipt.source,
            kind: receipt.kind,
            semantic_sha256: &receipt.semantic_sha256,
            rows: receipt.rows,
            columns: receipt.columns,
            annotated: receipt.annotated,
        }
    }
}
impl RepresentationEncoding<'_> {
    pub(super) fn key(&self, executable: &ManifestArtifact) -> Result<String> {
        Ok(catalog::digest(serde_json::to_vec(&(
            "rnaa-representation-encoder-v1",
            self.contract,
            self.converter_version,
            self.dependency_lock_sha256,
            self.converter_build_sha256,
            &executable.checksum,
            executable.bytes,
            self.kind,
            &self.source.checksum,
            self.source.bytes,
            self.semantic_sha256,
            self.rows,
            self.columns,
            self.annotated,
        ))?))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn encoder_key_matches_recorded_older_publisher_protocol() -> Result<()> {
        // Recorded before this refactor by an older retained publisher. Paths
        // are deliberately portable; only protocol inputs bind this key.
        let source = ManifestArtifact {
            kind: "SIZE_FACTORS".into(),
            path: "/data/size_factors.tsv".into(),
            checksum_type: "sha256".into(),
            checksum: "97416f9096e4c5d25cc776fc374e37d129a62795b4dbe6cd963ee806e57388e4".into(),
            bytes: 128,
        };
        let executable = ManifestArtifact {
            kind: "REPRESENTATION_CONVERTER_EXECUTABLE".into(),
            path: "/data/converter".into(),
            checksum_type: "sha256".into(),
            checksum: "0790f7e1363ef53a1cffa50138c21757a485cba910791a43aefa29c6f0ba1b62".into(),
            bytes: 11_673_008,
        };
        let encoding = RepresentationEncoding {
            contract: "rnaa-retained-text-to-hdf5-v1",
            converter_version: "0.3.1",
            dependency_lock_sha256: "9c20f07fb2281a41ba201ad99533114632207cc6cdffca3b0ac0816583272cc9",
            converter_build_sha256: "ddfa8c612a7ebc5d909f1112c2f110a39e931502c9f41d82730f4584a3c2365c",
            source: &source,
            kind: ConversionKind::SizeFactors,
            semantic_sha256: "df93f31bfea88a091c557ae70e4976359229572a18534dda46fbedd4150b7f12",
            rows: 4,
            columns: 1,
            annotated: false,
        };
        assert_eq!(
            encoding.key(&executable)?,
            "bfa21cc9674969da06e20678812f6a552c647cbde61bcf9a2e4badcfa29ff4d5"
        );
        Ok(())
    }
}
