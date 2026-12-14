use serde::{Deserialize, Serialize};
use structura_core::Lang;

/// Physical / biochemical conditions.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Environment {
    /// Kelvin. Default 310.15 (37 °C, physiological).
    pub temperature_k: f64,
    /// Default 7.4.
    pub ph: f64,
    /// Relative permittivity of the solvent (water ≈ 78.4).
    pub dielectric: f64,
    /// Ionic strength, mol/L (default 0.15).
    pub ionic_strength: f64,
    /// Enzymes present (EC names or common names, e.g. "hexokinase").
    /// Enzymes lower activation energies of the reaction rules that list them.
    pub enzymes: Vec<String>,
    /// Mg2+ present (needed by kinases with ATP).
    pub magnesium: bool,
    /// Language of generated explanations / reaction names.
    #[serde(default)]
    pub lang: Lang,
}

impl Default for Environment {
    fn default() -> Self {
        Self {
            temperature_k: 310.15,
            ph: 7.4,
            dielectric: 78.4,
            ionic_strength: 0.15,
            enzymes: vec![],
            magnesium: true,
            lang: Lang::default(),
        }
    }
}
