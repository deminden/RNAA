//! What a failed run needs, for people and for scripts that repeat commands.
use super::{Condition, Need, condition, find, need};
use crate::layout::{LayoutAdvice, LayoutMismatch};
use serde::{Deserialize, Serialize};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum FailureClass {
    /// The data cannot be used. The same data fails again.
    PermanentData,
    /// The run fails again until a setting or its metadata changes.
    NeedsSetting,
    /// Memory, disk or time ran out. More of it, or a quieter machine, can help.
    NeedsResources,
    /// An interruption, a network or server error, or an unknown cause.
    Temporary,
}

impl FailureClass {
    /// Whether the unchanged command can succeed later.
    pub fn may_succeed_on_retry(self) -> bool {
        matches!(self, Self::NeedsResources | Self::Temporary)
    }
}

/// The class of one failure, with the setting or resource when it is known.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct Failure {
    pub class: FailureClass,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub setting: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub resource: Option<String>,
    /// The reads of a run whose declared layout does not fit them.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub layout: Option<LayoutAdvice>,
}

impl Failure {
    pub fn of(error: &anyhow::Error) -> Self {
        let class = |class| Self {
            class,
            setting: None,
            resource: None,
            layout: None,
        };
        let mut failure = match need(error) {
            Some(Need::Setting(name)) => Self {
                setting: Some(name.into()),
                ..class(FailureClass::NeedsSetting)
            },
            Some(Need::Resource(name)) => Self {
                resource: Some(name.into()),
                ..class(FailureClass::NeedsResources)
            },
            // Any worker can repeat it, not only a larger one.
            Some(Need::Turn) => class(FailureClass::Temporary),
            None if disk_is_full(error) => Self {
                resource: Some("disk".into()),
                ..class(FailureClass::NeedsResources)
            },
            None => Self::from_condition(condition(error)),
        };
        failure.layout = find::<LayoutMismatch>(error).map(|mismatch| mismatch.advice.clone());
        failure
    }

    /// Events of RNAA 0.8.1 and earlier recorded only the condition.
    pub(crate) fn from_condition(condition: Option<Condition>) -> Self {
        Self {
            class: match condition {
                Some(Condition::InvalidInput) => FailureClass::PermanentData,
                Some(Condition::InvalidConfiguration) => FailureClass::NeedsSetting,
                Some(Condition::ResourceRefused) => FailureClass::NeedsResources,
                Some(Condition::Cancelled | Condition::InputChanged) | None => {
                    FailureClass::Temporary
                }
            },
            setting: None,
            resource: None,
            layout: None,
        }
    }
}

impl std::fmt::Display for Failure {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match (self.class, &self.setting, &self.resource) {
            (FailureClass::PermanentData, ..) => f.write_str("the same data will fail again"),
            (FailureClass::NeedsSetting, Some(setting), _) => {
                write!(f, "change {setting} before repeating")
            }
            (FailureClass::NeedsSetting, ..) => f.write_str("change the settings before repeating"),
            (FailureClass::NeedsResources, _, Some(resource)) => {
                write!(f, "needs more {resource} or a higher limit")
            }
            (FailureClass::NeedsResources, ..) => {
                f.write_str("needs more resources or higher limits")
            }
            (FailureClass::Temporary, ..) => f.write_str("may succeed when repeated"),
        }
    }
}

fn disk_is_full(error: &anyhow::Error) -> bool {
    error.chain().any(|cause| {
        cause.downcast_ref::<std::io::Error>().is_some_and(|io| {
            matches!(
                io.kind(),
                std::io::ErrorKind::StorageFull | std::io::ErrorKind::QuotaExceeded
            )
        })
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::error::needs;

    #[test]
    fn each_kind_of_error_has_one_class_and_names_its_need() {
        let class = |error: anyhow::Error| Failure::of(&error.context("quantification failed"));
        let bad_data = Condition::InvalidInput.with_message("truncated");
        assert_eq!(class(bad_data).class, FailureClass::PermanentData);
        assert_eq!(
            class(anyhow::anyhow!("connection reset")).class,
            FailureClass::Temporary
        );
        let layout = needs(
            Condition::InvalidInput.with_message("one read per spot"),
            Need::Setting("library_layout"),
        );
        assert_eq!(condition(&layout), Some(Condition::InvalidInput));
        let layout = class(layout);
        assert_eq!(layout.class, FailureClass::NeedsSetting);
        assert_eq!(layout.setting.as_deref(), Some("library_layout"));
        let disk = class(needs(
            Condition::ResourceRefused.with_message("refused"),
            Need::resource("disk"),
        ));
        assert_eq!(disk.class, FailureClass::NeedsResources);
        assert_eq!(disk.resource.as_deref(), Some("disk"));
        let full = class(std::io::Error::from(std::io::ErrorKind::StorageFull).into());
        assert_eq!(full, disk);
        assert!(full.class.may_succeed_on_retry() && !layout.class.may_succeed_on_retry());
    }
}
