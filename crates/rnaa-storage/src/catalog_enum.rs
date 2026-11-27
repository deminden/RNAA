//! Catalog labels are independent of the enum variants used by Serde.

macro_rules! catalog_enum {
    (
        $(#[$meta:meta])*
        $vis:vis enum $name:ident {
            $($(#[$variant_meta:meta])* $variant:ident => $label:literal,)+
        }
        invalid = $invalid:literal $(, all = $all:ident)?
    ) => {
        $(#[$meta])*
        $vis enum $name {
            $($(#[$variant_meta])* $variant,)+
        }

        impl $name {
            $crate::catalog_enum::catalog_enum!(@all $($all)?; $($variant),+);

            pub const fn as_str(self) -> &'static str {
                match self {
                    $(Self::$variant => $label,)+
                }
            }
        }

        impl std::fmt::Display for $name {
            fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
                f.write_str(self.as_str())
            }
        }

        impl std::str::FromStr for $name {
            type Err = anyhow::Error;

            fn from_str(value: &str) -> anyhow::Result<Self> {
                match value {
                    $($label => Ok(Self::$variant),)+
                    _ => anyhow::bail!("{}{}", $invalid, value),
                }
            }
        }
    };
    (@all $all:ident; $($variant:ident),+) => {
        pub const $all: [Self; [$(stringify!($variant)),+].len()] = [$(Self::$variant),+];
    };
    (@all; $($variant:ident),+) => {};
}

pub(crate) use catalog_enum;
