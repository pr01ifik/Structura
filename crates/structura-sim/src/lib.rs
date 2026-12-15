//! Structura simulation engine: descriptors, functional groups, probabilistic
//! intra/intermolecular interactions and reaction prediction.
//!
//! PUBLIC API CONTRACT — the GUI and the language crate depend on these exact
//! names and signatures. Implementations may add items but must not rename these.

pub mod chem;
pub mod env;
pub mod events;
pub mod groups;
pub mod interactions;
pub mod montecarlo;
pub mod properties;
pub mod reactions;
pub mod ruleset;
pub mod smiles_lite;

pub use env::Environment;
pub use groups::{canonical_key, detect_groups, FunctionalGroup, GroupKind};
pub use interactions::{analyze_pair, intramolecular, Interaction, InteractionKind, InteractionReport};
pub use events::{BondDiff, RAtom};
pub use montecarlo::{simulate, SimEvent, Species, SimConfig, SimResult};
pub use properties::Descriptors;
pub use reactions::{builtin_rules, predict, predict_with, rule_description, rule_name, ReactionOutcome, ReactionRule};

/// Gas constant, kJ/(mol·K).
pub const R_KJ: f64 = 0.008_314_462_618;
/// Boltzmann constant, J/K.
pub const K_B: f64 = 1.380_649e-23;
/// Planck constant, J·s.
pub const H_PLANCK: f64 = 6.626_070_15e-34;
pub use ruleset::{RuleError, RuleSet};
