//! What a correlation writes, and for which genes.
use super::*;

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub enum OutputMode {
    TopK { k: usize },
    Threshold { min_abs_r: f64 },
    Dense,
}

impl OutputMode {
    pub fn validate(self) -> Result<()> {
        use crate::error::Condition;
        match self {
            Self::TopK { k: 0 } => Err(Condition::InvalidInput
                .with_message("top-k correlation requires k greater than zero")),
            Self::Threshold { min_abs_r } if !(0.0..=1.0).contains(&min_abs_r) => {
                Err(Condition::InvalidInput
                    .with_message("correlation threshold must be finite and within [0, 1]"))
            }
            _ => Ok(()),
        }
    }
}

impl FromStr for OutputMode {
    type Err = anyhow::Error;

    /// Parse `dense`, `edges:topk=N` or `edges:threshold=R` (case-insensitive).
    fn from_str(spec: &str) -> Result<Self> {
        use anyhow::Context;
        let normalized = spec.trim().to_ascii_lowercase();
        let mode = if normalized == "dense" {
            Self::Dense
        } else if let Some(value) = normalized.strip_prefix("edges:topk=") {
            let k = value
                .parse::<usize>()
                .with_context(|| format!("invalid topk value in output spec '{spec}'"))?;
            Self::TopK { k }
        } else if let Some(value) = normalized.strip_prefix("edges:threshold=") {
            let min_abs_r = value
                .parse::<f64>()
                .with_context(|| format!("invalid threshold value in output spec '{spec}'"))?;
            Self::Threshold { min_abs_r }
        } else {
            bail!(
                "unsupported output spec '{spec}'; expected dense | edges:topk=N | edges:threshold=R"
            );
        };
        mode.validate()
            .with_context(|| format!("invalid output spec '{spec}'"))?;
        Ok(mode)
    }
}

#[derive(Debug, Clone, PartialEq)]
pub enum GeneSet {
    All,
    TopVariance(usize),
    MeanGreater(f64),
    Genes(PathBuf),
    Pattern(String),
    Biotype(String),
}

impl GeneSet {
    pub const REGEX_BYTES: usize = 10 * 1024 * 1024;
    pub const REGEX_CACHE_BYTES: usize = 2 * 1024 * 1024;

    pub fn compile_pattern(pattern: &str) -> Result<regex::Regex, regex::Error> {
        regex::RegexBuilder::new(pattern)
            .size_limit(Self::REGEX_BYTES)
            .dfa_size_limit(Self::REGEX_CACHE_BYTES)
            .build()
    }
}

impl FromStr for GeneSet {
    type Err = anyhow::Error;

    fn from_str(spec: &str) -> Result<Self> {
        use anyhow::Context;
        let spec = spec.trim();
        if spec.is_empty() || spec.eq_ignore_ascii_case("all") {
            return Ok(Self::All);
        }
        let (kind, value) = spec
            .split_once(':')
            .with_context(|| format!("unsupported geneset spec '{spec}'"))?;
        let value = value.trim();
        match kind {
            "topvar" => {
                let n: usize = value
                    .parse()
                    .with_context(|| format!("invalid topvar geneset: '{spec}'"))?;
                if n == 0 {
                    bail!("topvar geneset must select at least one gene");
                }
                Ok(Self::TopVariance(n))
            }
            "mean_gt" => {
                let minimum: f64 = value
                    .parse()
                    .with_context(|| format!("invalid mean_gt geneset: '{spec}'"))?;
                if !minimum.is_finite() {
                    bail!("mean_gt geneset threshold must be finite");
                }
                Ok(Self::MeanGreater(minimum))
            }
            "genes" if !value.is_empty() => Ok(Self::Genes(value.into())),
            "genes" => bail!("genes: geneset requires a path"),
            "regex" => {
                Self::compile_pattern(value)
                    .with_context(|| format!("invalid regex geneset '{spec}'"))?;
                Ok(Self::Pattern(value.into()))
            }
            "biotype" if !value.is_empty() => Ok(Self::Biotype(value.into())),
            "biotype" => bail!("biotype selection requires a nonempty gene biotype"),
            _ => bail!("unsupported geneset spec '{spec}'"),
        }
    }
}
