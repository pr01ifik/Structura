//! Stochastic kinetics: Gillespie's direct method (SSA).
//!
//! Gillespie, J. Phys. Chem. 81 (1977) 2340. Species are identified by canonical key;
//! reaction channels come from `reactions::predict` (Eyring rate constants). Propensities:
//! unimolecular a = k·n ; bimolecular a = k·n₁·n₂/(N_A·V) (k in M⁻¹s⁻¹, V in litres),
//! homodimerisation a = k·n(n−1)/(2·N_A·V). New species are added dynamically when a
//! reaction first produces them; predictions are cached per reactant combination.
use crate::env::Environment;
use crate::groups::canonical_key;
use crate::reactions::predict;
use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};
use std::collections::HashMap;
use serde::{Deserialize, Serialize};
use structura_core::Molecule;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Species {
    pub molecule: Molecule,
    pub count: u64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SimConfig {
    pub max_time_s: f64,
    pub max_steps: usize,
    pub seed: u64,
    /// Number of samples recorded in the time series.
    pub samples: usize,
    /// Reaction volume in litres (default 1 fL ≈ a bacterial cell).
    pub volume_l: f64,
    /// Rate constants below this value (s⁻¹ or M⁻¹s⁻¹) are ignored.
    pub min_rate: f64,
    /// Maximum number of distinct species (guards against network explosion).
    pub max_species: usize,
}

impl Default for SimConfig {
    fn default() -> Self {
        Self { max_time_s: 10.0, max_steps: 200_000, seed: 42, samples: 200, volume_l: 1e-15, min_rate: 1e-12, max_species: 200 }
    }
}

#[derive(Debug, Clone, PartialEq, Default, Serialize, Deserialize)]
pub struct SimResult {
    /// Names (formula or molecule name) of all species, including produced ones.
    pub species: Vec<String>,
    /// Sampled times, s.
    pub times: Vec<f64>,
    /// counts[sample][species]
    pub counts: Vec<Vec<u64>>,
    /// Number of times each reaction fired, keyed by rule id.
    pub firings: Vec<(String, u64)>,
}

const N_A: f64 = 6.022_140_76e23;

struct Rxn {
    reactants: Vec<usize>,
    products: Vec<(String, Molecule)>,
    k: f64,
    rule_id: String,
}

struct Network<'a> {
    env: &'a Environment,
    cfg: &'a SimConfig,
    mols: Vec<Molecule>,
    keys: Vec<String>,
    index: HashMap<String, usize>,
    processed: Vec<bool>,
    rxns: Vec<Rxn>,
    /// predictions cached per (key, key) pair (second key empty for unary)
    cache: HashMap<(String, String), Vec<(Vec<usize>, Vec<(String, Molecule)>, f64, String)>>,
}

impl<'a> Network<'a> {
    fn add_species(&mut self, m: &Molecule, key: String) -> Option<usize> {
        if let Some(&i) = self.index.get(&key) {
            return Some(i);
        }
        if self.mols.len() >= self.cfg.max_species {
            return None;
        }
        let i = self.mols.len();
        self.mols.push(m.clone());
        self.keys.push(key.clone());
        self.index.insert(key, i);
        self.processed.push(false);
        Some(i)
    }

    /// Cached channels for the combination (`a`) or (`a`,`b`): (local reactant positions,
    /// products with keys, k, rule id).
    fn channels(&mut self, a: usize, b: Option<usize>) -> Vec<(Vec<usize>, Vec<(String, Molecule)>, f64, String)> {
        let ck = (self.keys[a].clone(), b.map(|x| self.keys[x].clone()).unwrap_or_default());
        if let Some(c) = self.cache.get(&ck) {
            return c.clone();
        }
        let mols: Vec<Molecule> = match b {
            Some(b) => vec![self.mols[a].clone(), self.mols[b].clone()],
            None => vec![self.mols[a].clone()],
        };
        let want = mols.len();
        let res: Vec<_> = predict(&mols, self.env)
            .into_iter()
            .filter(|o| o.reactant_indices.len() == want && o.rate_constant >= self.cfg.min_rate)
            .filter(|o| want == 1 || {
                let mut r = o.reactant_indices.clone();
                r.sort();
                r == vec![0, 1]
            })
            .map(|o| {
                let prods = o.products.iter().map(|p| (canonical_key(p), p.clone())).collect();
                (o.reactant_indices, prods, o.rate_constant, o.rule_id)
            })
            .collect();
        self.cache.insert(ck, res.clone());
        res
    }

    /// Register every reaction channel involving species `s` and the already processed ones.
    fn process(&mut self, s: usize) {
        if self.processed[s] {
            return;
        }
        self.processed[s] = true;
        let partners: Vec<usize> = (0..self.mols.len()).filter(|&t| self.processed[t]).collect();
        for (r, p, k, id) in self.channels(s, None) {
            let _ = r;
            self.rxns.push(Rxn { reactants: vec![s], products: p, k, rule_id: id });
        }
        for t in partners {
            // channel reactant order refers to the (a,b) call order
            let (a, b) = if t == s { (s, s) } else { (s, t) };
            for (r, p, k, id) in self.channels(a, Some(b)) {
                // map reactant positions back to species ids (roles matter for the products only)
                let _ = r;
                self.rxns.push(Rxn { reactants: vec![a, b], products: p, k, rule_id: id });
            }
        }
    }

    fn propensity(&self, r: &Rxn, counts: &[u64]) -> f64 {
        let nv = N_A * self.cfg.volume_l;
        match r.reactants.as_slice() {
            [a] => r.k * counts[*a] as f64,
            [a, b] if a == b => {
                let n = counts[*a] as f64;
                r.k * n * (n - 1.0).max(0.0) / (2.0 * nv)
            }
            [a, b] => r.k * counts[*a] as f64 * counts[*b] as f64 / nv,
            _ => 0.0,
        }
    }
}

fn species_name(m: &Molecule) -> String {
    if m.name.is_empty() { m.formula() } else { m.name.clone() }
}

/// Gillespie direct-method simulation of `initial` species under `env`.
pub fn simulate(initial: &[Species], env: &Environment, cfg: &SimConfig) -> SimResult {
    let mut net = Network { env, cfg, mols: vec![], keys: vec![], index: HashMap::new(), processed: vec![], rxns: vec![], cache: HashMap::new() };
    let mut counts: Vec<u64> = vec![];
    for s in initial {
        let key = canonical_key(&s.molecule);
        if let Some(i) = net.add_species(&s.molecule, key) {
            if i >= counts.len() {
                counts.resize(i + 1, 0);
            }
            counts[i] += s.count;
        }
    }
    for i in 0..net.mols.len() {
        net.process(i);
    }
    let mut rng = StdRng::seed_from_u64(cfg.seed);
    let nsamp = cfg.samples.max(1);
    let dt_sample = if nsamp > 1 { cfg.max_time_s / (nsamp - 1) as f64 } else { cfg.max_time_s };
    let mut times = Vec::with_capacity(nsamp);
    let mut rows: Vec<Vec<u64>> = Vec::with_capacity(nsamp);
    let mut firings: HashMap<String, u64> = HashMap::new();
    let mut order: Vec<String> = vec![];
    let mut t = 0.0;
    let mut next_sample = 0usize;
    let mut steps = 0usize;
    loop {
        // propensities
        counts.resize(net.mols.len(), 0);
        let props: Vec<f64> = net.rxns.iter().map(|r| net.propensity(r, &counts)).collect();
        let a0: f64 = props.iter().sum();
        let tau = if a0 > 0.0 { -(1.0 - rng.random::<f64>()).ln() / a0 } else { f64::INFINITY };
        let t_next = t + tau;
        // record samples that fall before the next event
        while next_sample < nsamp && (next_sample as f64 * dt_sample) <= t_next.min(cfg.max_time_s) + 1e-12 * cfg.max_time_s {
            times.push(next_sample as f64 * dt_sample);
            rows.push(counts.clone());
            next_sample += 1;
        }
        if a0 <= 0.0 || t_next > cfg.max_time_s || steps >= cfg.max_steps || next_sample >= nsamp {
            break;
        }
        t = t_next;
        steps += 1;
        // choose reaction
        let target = rng.random::<f64>() * a0;
        let mut acc = 0.0;
        let mut chosen = props.len() - 1;
        for (i, p) in props.iter().enumerate() {
            acc += p;
            if acc >= target && *p > 0.0 {
                chosen = i;
                break;
            }
        }
        let reactants = net.rxns[chosen].reactants.clone();
        let rule_id = net.rxns[chosen].rule_id.clone();
        let products = net.rxns[chosen].products.clone();
        for &r in &reactants {
            counts[r] = counts[r].saturating_sub(1);
        }
        let mut new_species = vec![];
        for (key, mol) in products {
            let before = net.mols.len();
            if let Some(i) = net.add_species(&mol, key) {
                if i >= counts.len() {
                    counts.resize(i + 1, 0);
                }
                counts[i] += 1;
                if i >= before {
                    new_species.push(i);
                }
            }
        }
        for i in new_species {
            net.process(i);
        }
        if !firings.contains_key(&rule_id) {
            order.push(rule_id.clone());
        }
        *firings.entry(rule_id).or_insert(0) += 1;
    }
    // fill remaining samples with the final state
    while next_sample < nsamp {
        times.push(next_sample as f64 * dt_sample);
        rows.push(counts.clone());
        next_sample += 1;
    }
    let ns = net.mols.len();
    for r in &mut rows {
        r.resize(ns, 0);
    }
    SimResult {
        species: net.mols.iter().map(species_name).collect(),
        times,
        counts: rows,
        firings: order.into_iter().map(|k| { let v = firings[&k]; (k, v) }).collect(),
    }
}
