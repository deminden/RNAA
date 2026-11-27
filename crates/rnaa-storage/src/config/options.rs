//! Finite configuration values shared by the CLI and numerical stages.
use anyhow::Result;
use serde::{Deserialize, Serialize};
use std::str::FromStr;

pub use rnaa_analysis::deseq2::{LfcAlternative, LfcShrinkage, WaldThreshold};

#[derive(Debug, Default, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, clap::ValueEnum)]
#[serde(rename_all = "lowercase")]
pub enum Adjustment {
    #[default]
    Residualize,
    None,
}

impl Adjustment {
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Residualize => "residualize",
            Self::None => "none",
        }
    }
}

/// Transform recorded in native DE requests and result manifests.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum Transform {
    Vst,
}

/// Parse a setting at the boundary while retaining its spelling in request digests.
#[derive(Debug, Clone)]
pub struct ParsedSpec<T> {
    source: String,
    value: T,
}

impl<T> ParsedSpec<T> {
    pub fn as_str(&self) -> &str {
        &self.source
    }

    pub fn value(&self) -> &T {
        &self.value
    }
}

impl<T> PartialEq for ParsedSpec<T> {
    fn eq(&self, other: &Self) -> bool {
        self.source == other.source
    }
}

impl<T: FromStr<Err = anyhow::Error>> FromStr for ParsedSpec<T> {
    type Err = anyhow::Error;

    fn from_str(source: &str) -> Result<Self> {
        Ok(Self {
            value: source.parse()?,
            source: source.to_owned(),
        })
    }
}

impl<T> Serialize for ParsedSpec<T> {
    fn serialize<S: serde::Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        serializer.serialize_str(&self.source)
    }
}

impl<'de, T: FromStr<Err = anyhow::Error>> Deserialize<'de> for ParsedSpec<T> {
    fn deserialize<D: serde::Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        let source = String::deserialize(deserializer)?;
        Self::from_str(&source).map_err(serde::de::Error::custom)
    }
}
