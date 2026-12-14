//! Structura languages:
//! * `equation` — chemical equations in LaTeX **mhchem** syntax (`\ce{...}`),
//!   parsing, balancing, rendering (LaTeX, Unicode, rich text runs).
//! * `script` — "Structura-Pipe", a pipe language inspired by Sculta-Pipe for
//!   building molecules from bricks and running reactions.
//!
//! PUBLIC API CONTRACT — the GUI depends on these names/signatures.

/// `tr!("en", "fr", "es", args...)`: message in the current language (see `equation::with_lang`).
macro_rules! tr {
    ($en:literal, $fr:literal, $es:literal $(, $a:expr)* $(,)?) => {
        $crate::equation::tr_str(&format!($en $(, $a)*), &format!($fr $(, $a)*), &format!($es $(, $a)*))
    };
}

pub mod equation;
pub mod script;

pub use equation::{parse_equation, parse_equation_lang, Lang, Arrow, Equation, RichRun, Script, Term};
pub use script::{run_script, ScriptError, ScriptOutput, Workspace};

pub mod network;
pub use network::{
    from_outcomes, parse_antimony, parse_antimony_lang, parse_sbml, simulate_ode, simulate_ssa, write_antimony,
    write_sbml, Expr, NetError, ReactionNetwork, Trajectory,
};
