//! Data model of a reaction network (SBML-like, concentrations in mM, time in s).

use super::expr::Expr;
use serde::{Deserialize, Serialize};
use std::collections::BTreeSet;

/// Error of the network parsers / simulators. `line` is 1-based (0 = no line info).
#[derive(Debug, Clone, PartialEq, thiserror::Error)]
#[error("line {line}: {msg}")]
pub struct NetError {
    pub line: usize,
    pub msg: String,
}

impl NetError {
    pub fn new(line: usize, msg: impl Into<String>) -> Self {
        NetError { line, msg: msg.into() }
    }
}

pub const DEFAULT_COMPARTMENT: &str = "default_compartment";

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Compartment {
    pub id: String,
    pub size: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SpeciesDef {
    pub id: String,
    /// Display name (may be empty).
    pub name: String,
    pub compartment: String,
    /// Initial concentration, mM.
    pub initial_concentration: f64,
    /// Boundary / constant species: never changed by reactions.
    pub boundary: bool,
    pub smiles: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Param {
    pub id: String,
    pub value: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ReactionDef {
    pub id: String,
    pub name: String,
    pub reactants: Vec<(String, f64)>,
    pub products: Vec<(String, f64)>,
    pub modifiers: Vec<String>,
    pub reversible: bool,
    /// Rate law, amount/time (SBML convention; species ids denote concentrations).
    pub rate: Expr,
}

#[derive(Debug, Clone, PartialEq, Default, Serialize, Deserialize)]
pub struct ReactionNetwork {
    pub name: String,
    pub compartments: Vec<Compartment>,
    pub species: Vec<SpeciesDef>,
    pub parameters: Vec<Param>,
    pub reactions: Vec<ReactionDef>,
}

impl ReactionNetwork {
    pub fn species_index(&self, id: &str) -> Option<usize> {
        self.species.iter().position(|s| s.id == id)
    }
    pub fn species_by_id(&self, id: &str) -> Option<&SpeciesDef> {
        self.species.iter().find(|s| s.id == id)
    }
    pub fn param(&self, id: &str) -> Option<f64> {
        self.parameters.iter().find(|p| p.id == id).map(|p| p.value)
    }
    pub fn compartment_size(&self, id: &str) -> f64 {
        self.compartments.iter().find(|c| c.id == id).map(|c| c.size).unwrap_or(1.0)
    }

    /// Ensure a compartment exists.
    pub(crate) fn ensure_compartment(&mut self, id: &str) {
        if !self.compartments.iter().any(|c| c.id == id) {
            self.compartments.push(Compartment { id: id.to_string(), size: 1.0 });
        }
    }

    /// Ensure a species exists (in the default compartment).
    pub(crate) fn ensure_species(&mut self, id: &str) -> usize {
        if let Some(i) = self.species_index(id) {
            return i;
        }
        self.ensure_compartment(DEFAULT_COMPARTMENT);
        self.species.push(SpeciesDef {
            id: id.to_string(),
            name: String::new(),
            compartment: DEFAULT_COMPARTMENT.to_string(),
            initial_concentration: 0.0,
            boundary: false,
            smiles: None,
        });
        self.species.len() - 1
    }

    /// Fill `modifiers` of each reaction with the species used in the rate law that are
    /// neither reactants nor products.
    pub fn infer_modifiers(&mut self) {
        let sp: BTreeSet<String> = self.species.iter().map(|s| s.id.clone()).collect();
        for r in &mut self.reactions {
            let mut vars = BTreeSet::new();
            r.rate.variables(&mut vars);
            for v in vars {
                let inrp = r.reactants.iter().chain(r.products.iter()).any(|(s, _)| *s == v);
                if sp.contains(&v) && !inrp && !r.modifiers.contains(&v) {
                    r.modifiers.push(v);
                }
            }
        }
    }

    /// Check that every identifier used is defined and all rate laws compile.
    pub fn validate(&self) -> Result<(), String> {
        let mut seen = BTreeSet::new();
        for s in &self.species {
            if !seen.insert(s.id.as_str()) {
                return Err(format!("duplicate id '{}'", s.id));
            }
            if !self.compartments.iter().any(|c| c.id == s.compartment) {
                return Err(format!("species '{}': unknown compartment '{}'", s.id, s.compartment));
            }
        }
        for r in &self.reactions {
            for (s, _) in r.reactants.iter().chain(r.products.iter()) {
                if self.species_index(s).is_none() {
                    return Err(format!("reaction '{}': unknown species '{}'", r.id, s));
                }
            }
        }
        super::ode::Compiled::new(self).map(|_| ())
    }

    /// mhchem equation lines (`\ce{A + 2 B -> C}` / `<=>` for reversible), one per reaction.
    pub fn to_equations(&self) -> Vec<String> {
        let side = |v: &[(String, f64)]| -> String {
            v.iter()
                .map(|(s, n)| {
                    if (*n - 1.0).abs() < 1e-12 {
                        s.clone()
                    } else if n.fract() == 0.0 {
                        format!("{} {}", *n as i64, s)
                    } else {
                        format!("{} {}", n, s)
                    }
                })
                .collect::<Vec<_>>()
                .join(" + ")
        };
        self.reactions
            .iter()
            .map(|r| {
                let arrow = if r.reversible { "<=>" } else { "->" };
                let (l, rr) = (side(&r.reactants), side(&r.products));
                format!("\\ce{{{} {} {}}}", l, arrow, rr).replace("{ ", "{").replace(" }", "}")
            })
            .collect()
    }
}
