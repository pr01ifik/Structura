//! Language selection shared by every crate (UI + generated explanations).
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default, Serialize, Deserialize)]
pub enum Lang {
    #[default]
    En,
    Fr,
    Es,
}

impl Lang {
    pub const ALL: [Lang; 3] = [Lang::En, Lang::Fr, Lang::Es];
    pub fn code(self) -> &'static str {
        match self {
            Lang::En => "en",
            Lang::Fr => "fr",
            Lang::Es => "es",
        }
    }
    pub fn native_name(self) -> &'static str {
        match self {
            Lang::En => "English",
            Lang::Fr => "Français",
            Lang::Es => "Español",
        }
    }
    /// Pick one of three strings.
    pub fn pick<'a>(self, en: &'a str, fr: &'a str, es: &'a str) -> &'a str {
        match self {
            Lang::En => en,
            Lang::Fr => fr,
            Lang::Es => es,
        }
    }
    /// From a locale string like "fr_FR.UTF-8" or "es-ES".
    pub fn from_locale(s: &str) -> Lang {
        let s = s.to_ascii_lowercase();
        if s.starts_with("fr") {
            Lang::Fr
        } else if s.starts_with("es") {
            Lang::Es
        } else {
            Lang::En
        }
    }
}
