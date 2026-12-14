//! Reaction networks: model, rate-law expressions, Antimony and SBML I/O, ODE and SSA simulation.

mod antimony;
mod expr;
mod model;
mod ode;
mod sbml;
mod ssa;

pub use antimony::{parse_antimony, parse_antimony_lang, write_antimony};
pub use expr::Expr;
pub use model::{Compartment, NetError, Param, ReactionDef, ReactionNetwork, SpeciesDef, DEFAULT_COMPARTMENT};
pub use ode::{simulate_ode, Trajectory};
pub use sbml::{parse_sbml, parse_sbml_lang, write_sbml, STRUCTURA_NS};
pub use ssa::{simulate_ssa, AVOGADRO};

use structura_sim::ReactionOutcome;

fn sanitize(name: &str) -> String {
    let mut o: String = name.trim().chars().map(|c| if c.is_alphanumeric() || c == '_' { c } else { '_' }).collect();
    if o.is_empty() || o.chars().next().unwrap().is_ascii_digit() {
        o.insert(0, '_');
    }
    o
}

fn parse_side(s: &str) -> Vec<(String, f64)> {
    let mut v: Vec<(String, f64)> = vec![];
    for t in s.split(" + ") {
        let t = t.trim();
        if t.is_empty() {
            continue;
        }
        let d = t.chars().take_while(|c| c.is_ascii_digit()).count();
        let (n, nm) = if d > 0 && t[d..].starts_with(' ') { (t[..d].parse().unwrap_or(1.0), t[d..].trim()) } else { (1.0, t) };
        v.push((nm.to_string(), n));
    }
    v
}

/// Build a mass-action network from predicted reaction outcomes. Species names come from
/// each outcome's mhchem `equation`; `initial` gives starting concentrations (mM) by name.
/// Each outcome `i` gives parameters `kf_i` (the outcome's rate constant) and, when `k_eq`
/// is finite and positive, `kr_i = kf_i / k_eq` (reversible mass action). Product SMILES are
/// attached when the number of products matches the equation's right-hand side.
pub fn from_outcomes(outcomes: &[ReactionOutcome], initial: &[(String, f64)]) -> ReactionNetwork {
    let mut net = ReactionNetwork { name: "predicted".into(), ..Default::default() };
    net.ensure_compartment(DEFAULT_COMPARTMENT);
    let mut ids: std::collections::HashMap<String, String> = Default::default();
    let mut get = |net: &mut ReactionNetwork, name: &str| -> String {
        if let Some(i) = ids.get(name) {
            return i.clone();
        }
        let base = sanitize(name);
        let mut id = base.clone();
        let mut k = 2;
        while net.species_index(&id).is_some() {
            id = format!("{}_{}", base, k);
            k += 1;
        }
        net.ensure_species(&id);
        let i = net.species_index(&id).unwrap();
        net.species[i].name = name.to_string();
        ids.insert(name.to_string(), id.clone());
        id
    };
    for (i, o) in outcomes.iter().enumerate() {
        let (l, r) = match o.equation.split_once("->") {
            Some((l, r)) => (l, r),
            None => (o.equation.as_str(), ""),
        };
        let (l, r) = (l.trim().trim_start_matches("\\ce{"), r.trim().trim_end_matches('}'));
        let reactants: Vec<(String, f64)> = parse_side(l).into_iter().map(|(n, c)| (get(&mut net, &n), c)).collect();
        let rsides = parse_side(r);
        let mut products = vec![];
        for (j, (n, c)) in rsides.iter().enumerate() {
            let id = get(&mut net, n);
            if rsides.len() == o.products.len() {
                let si = net.species_index(&id).unwrap();
                if net.species[si].smiles.is_none() {
                    net.species[si].smiles = Some(structura_core::io::smiles::to_smiles(&o.products[j]));
                }
            }
            products.push((id, *c));
        }
        let kf = format!("kf_{}", i + 1);
        net.parameters.push(Param { id: kf.clone(), value: o.rate_constant });
        let mut fwd = Expr::Var(kf);
        for (s, c) in &reactants {
            for _ in 0..(*c as usize).max(1) {
                fwd = Expr::Bin('*', Box::new(fwd), Box::new(Expr::Var(s.clone())));
            }
        }
        let reversible = o.k_eq.is_finite() && o.k_eq > 0.0 && !products.is_empty();
        let rate = if reversible {
            let kr = format!("kr_{}", i + 1);
            net.parameters.push(Param { id: kr.clone(), value: o.rate_constant / o.k_eq });
            let mut rev = Expr::Var(kr);
            for (s, c) in &products {
                for _ in 0..(*c as usize).max(1) {
                    rev = Expr::Bin('*', Box::new(rev), Box::new(Expr::Var(s.clone())));
                }
            }
            Expr::Bin('-', Box::new(fwd), Box::new(rev))
        } else {
            fwd
        };
        net.reactions.push(ReactionDef {
            id: format!("R{}", i + 1),
            name: o.rule_name.clone(),
            reactants,
            products,
            modifiers: vec![],
            reversible,
            rate,
        });
    }
    for (n, c) in initial {
        let id = get(&mut net, n);
        let i = net.species_index(&id).unwrap();
        net.species[i].initial_concentration = *c;
    }
    net
}
