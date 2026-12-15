//! Bond-level bookkeeping of reaction events: which bonds break, form or change order.
//!
//! Reactant atoms are tagged (`Atom::map`) with their provenance before a reaction is predicted;
//! SMIRKS products keep these tags, so every product atom can be traced back to the reactant atom
//! it came from. Comparing the bond sets on both sides gives the exact bond changes. Curated
//! whole-molecule steps rebuild their products from scratch, so they carry no tags: for them
//! `BondDiff::mapped` is false and only the reactants/products are known.
use serde::{Deserialize, Serialize};
use std::collections::HashMap;
use structura_core::{BondOrder, Molecule};

const SLOT: u32 = 100_000;

/// `(slot, atom)`: a reactant atom, `slot` being the position of its molecule in the reaction.
pub type RAtom = (usize, usize);

#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct BondDiff {
    /// False when the products could not be traced back to reactant atoms.
    pub mapped: bool,
    /// Bonds of the reactants that disappear, in reactant coordinates.
    pub broken: Vec<(RAtom, RAtom)>,
    /// Bonds present on both sides whose order changes, in reactant coordinates.
    pub changed: Vec<(RAtom, RAtom)>,
    /// New bonds between two reactant atoms, in reactant coordinates.
    pub formed: Vec<(RAtom, RAtom)>,
    /// All new bonds in product coordinates: (product slot, atom a, atom b).
    pub formed_products: Vec<(usize, usize, usize)>,
}

impl BondDiff {
    /// Reactant atoms taking part in a bond change.
    pub fn atoms(&self) -> Vec<RAtom> {
        let mut v: Vec<RAtom> = self.broken.iter().chain(&self.changed).chain(&self.formed).flat_map(|&(a, b)| [a, b]).collect();
        v.sort();
        v.dedup();
        v
    }
    pub fn is_empty(&self) -> bool {
        self.broken.is_empty() && self.changed.is_empty() && self.formed.is_empty() && self.formed_products.is_empty()
    }
}

/// Clones of `mols` with every atom tagged by its provenance (see module docs).
pub fn tag_reactants(mols: &[Molecule]) -> Vec<Molecule> {
    mols.iter()
        .enumerate()
        .map(|(s, m)| {
            let mut m = m.clone();
            for (i, a) in m.atoms.iter_mut().enumerate() {
                a.map = (s as u32 + 1) * SLOT + i as u32 + 1;
            }
            m
        })
        .collect()
}

fn decode(map: u32) -> Option<RAtom> {
    if map < SLOT {
        None
    } else {
        Some(((map / SLOT - 1) as usize, (map % SLOT) as usize - 1))
    }
}

fn key(a: RAtom, b: RAtom) -> (RAtom, RAtom) {
    if a <= b { (a, b) } else { (b, a) }
}

fn same_order(a: BondOrder, b: BondOrder) -> bool {
    a == b || a == BondOrder::Aromatic || b == BondOrder::Aromatic
}

/// Bond changes between `reactants` (as passed to `tag_reactants`, in the same order) and the
/// tagged `products`.
pub fn bond_diff(reactants: &[Molecule], products: &[Molecule]) -> BondDiff {
    let src = |p: usize, a: usize| decode(products[p].atoms[a].map).filter(|&(s, i)| reactants.get(s).map_or(false, |m| i < m.atoms.len()));
    let mapped = products.iter().enumerate().any(|(p, m)| (0..m.atoms.len()).any(|a| src(p, a).is_some()));
    let mut d = BondDiff { mapped, ..Default::default() };
    if !mapped {
        return d;
    }
    let mut rb: HashMap<(RAtom, RAtom), BondOrder> = HashMap::new();
    for (s, m) in reactants.iter().enumerate() {
        for b in &m.bonds {
            rb.insert(key((s, b.a), (s, b.b)), b.order);
        }
    }
    let mut pb: HashMap<(RAtom, RAtom), BondOrder> = HashMap::new();
    for (p, m) in products.iter().enumerate() {
        for b in &m.bonds {
            match (src(p, b.a), src(p, b.b)) {
                (Some(x), Some(y)) => {
                    pb.insert(key(x, y), b.order);
                    if !rb.contains_key(&key(x, y)) {
                        d.formed.push(key(x, y));
                        d.formed_products.push((p, b.a, b.b));
                    }
                }
                _ => d.formed_products.push((p, b.a, b.b)),
            }
        }
    }
    for (k, &o) in &rb {
        match pb.get(k) {
            None => d.broken.push(*k),
            Some(&po) if !same_order(o, po) => d.changed.push(*k),
            _ => {}
        }
    }
    d.broken.sort();
    d.changed.sort();
    d.formed.sort();
    d
}

/// Strips the provenance tags from `m`.
pub fn untag(m: &mut Molecule) {
    for a in &mut m.atoms {
        a.map = 0;
    }
}

// ---------------------------------------------------------------------------------------
// Atom mapping inference for products that carry no provenance (curated whole-molecule steps)

struct G {
    z: Vec<u8>,
    adj: Vec<Vec<Option<BondOrder>>>,
    nb: Vec<Vec<usize>>,
}

fn graph(m: &Molecule) -> G {
    let n = m.atoms.len();
    let mut adj = vec![vec![None; n]; n];
    let mut nb = vec![vec![]; n];
    for b in &m.bonds {
        adj[b.a][b.b] = Some(b.order);
        adj[b.b][b.a] = Some(b.order);
        nb[b.a].push(b.b);
        nb[b.b].push(b.a);
    }
    G { z: m.atoms.iter().map(|a| a.z).collect(), adj, nb }
}

struct Search<'a> {
    p: &'a G,
    r: &'a G,
    pa: &'a [bool],
    ra: &'a [bool],
    budget: usize,
    best: Vec<(usize, usize)>,
    perfect: usize,
    seen: std::collections::HashSet<Vec<(usize, usize)>>,
}

impl Search<'_> {
    fn grow(&mut self, state: &Vec<(usize, usize)>) {
        if self.budget == 0 || self.best.len() >= self.perfect {
            return;
        }
        self.budget -= 1;
        if state.len() > self.best.len() {
            self.best = state.clone();
        }
        let (mut pm, mut rm) = (std::collections::HashSet::new(), std::collections::HashSet::new());
        for &(a, b) in state {
            pm.insert(a);
            rm.insert(b);
        }
        let mut cands: Vec<(usize, usize, u8)> = vec![];
        for &(pi, ri) in state {
            for &pj in &self.p.nb[pi] {
                if pm.contains(&pj) || !self.pa[pj] {
                    continue;
                }
                for &rj in &self.r.nb[ri] {
                    if rm.contains(&rj) || !self.ra[rj] || self.p.z[pj] != self.r.z[rj] {
                        continue;
                    }
                    // induced: adjacency to every already mapped pair must agree
                    if state.iter().any(|&(pk, rk)| self.p.adj[pj][pk].is_some() != self.r.adj[rj][rk].is_some()) {
                        continue;
                    }
                    let same = (self.p.adj[pj][pi] == self.r.adj[rj][ri]) as u8;
                    if !cands.iter().any(|c| c.0 == pj && c.1 == rj) {
                        cands.push((pj, rj, same));
                    }
                }
            }
        }
        cands.sort_by_key(|c| std::cmp::Reverse(c.2));
        for (pj, rj, _) in cands {
            let mut s = state.clone();
            s.push((pj, rj));
            s.sort();
            if !self.seen.insert(s.clone()) {
                continue;
            }
            self.grow(&s);
            if self.budget == 0 || self.best.len() >= self.perfect {
                return;
            }
        }
    }
}

/// Largest connected common induced substructure between the available atoms of `p` and `r`.
fn mcs(p: &G, pa: &[bool], r: &G, ra: &[bool]) -> Vec<(usize, usize)> {
    let np = pa.iter().filter(|&&x| x).count();
    let nr = ra.iter().filter(|&&x| x).count();
    let mut s = Search { p, r, pa, ra, budget: 60_000, best: vec![], perfect: np.min(nr), seen: Default::default() };
    for pi in 0..p.z.len() {
        if !pa[pi] {
            continue;
        }
        for ri in 0..r.z.len() {
            if !ra[ri] || p.z[pi] != r.z[ri] {
                continue;
            }
            let seed = vec![(pi, ri)];
            s.seen.insert(seed.clone());
            s.grow(&seed);
            if s.budget == 0 || s.best.len() >= s.perfect {
                return s.best;
            }
        }
    }
    s.best
}

/// Tags the atoms of `products` with the reactant atoms they most plausibly come from (largest
/// common substructures first, each reactant atom used once). `reactants` must be tagged.
pub fn infer_tags(reactants: &[Molecule], products: &mut [Molecule]) {
    let rg: Vec<G> = reactants.iter().map(graph).collect();
    let pg: Vec<G> = products.iter().map(graph).collect();
    let mut ra: Vec<Vec<bool>> = reactants.iter().map(|m| vec![true; m.atoms.len()]).collect();
    let mut pa: Vec<Vec<bool>> = products.iter().map(|m| vec![true; m.atoms.len()]).collect();
    loop {
        let mut best: Option<(usize, usize, Vec<(usize, usize)>)> = None;
        for p in 0..products.len() {
            for s in 0..reactants.len() {
                let m = mcs(&pg[p], &pa[p], &rg[s], &ra[s]);
                if m.len() >= 2 && best.as_ref().map_or(true, |b| m.len() > b.2.len()) {
                    best = Some((p, s, m));
                }
            }
        }
        let Some((p, s, m)) = best else { break };
        for (pi, ri) in m {
            products[p].atoms[pi].map = reactants[s].atoms[ri].map;
            pa[p][pi] = false;
            ra[s][ri] = false;
        }
    }
}
