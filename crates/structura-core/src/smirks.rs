//! SMIRKS reaction transforms: `reactants>>products` (an optional `>agents>` part is ignored).
//!
//! Semantics (Daylight-like): atoms mapped on both sides are carried over and updated
//! (element, charge, H count, aromaticity); bonds between mapped atoms are created,
//! removed or changed per the product template; unmapped reactant atoms are deleted;
//! unmapped product atoms are created. A product bond written without a symbol keeps the
//! existing bond order when the reactant template left that bond unspecified too,
//! otherwise it is a single bond. Hydrogens are implicit: `explicit_h` is reset on every
//! atom whose bonding changed, unless the product template gives an H count.

use crate::io::layout::compute_2d_coords;
use crate::io::smiles::kekulize;
use crate::molecule::{Atom, BondOrder, Molecule};
use crate::rings::bond_in_ring;
use crate::smarts::{find_matches_ctx, AtomExpr, AtomPrim, MatchOptions, MolContext, Smarts, SmartsError};
use std::collections::{hash_map::DefaultHasher, HashMap, HashSet};
use std::hash::{Hash, Hasher};

#[derive(Debug, Clone, PartialEq, thiserror::Error)]
pub enum SmirksError {
    #[error("SMIRKS syntax error: {0}")]
    Syntax(String),
    #[error(transparent)]
    Smarts(#[from] SmartsError),
}

#[derive(Debug, Clone, Default)]
struct Props {
    z: Option<u8>,
    aromatic: Option<bool>,
    charge: Option<i32>,
    h: Option<u32>,
    iso: Option<u16>,
}

fn props(e: &AtomExpr, out: &mut Props) {
    match e {
        AtomExpr::And(v) => v.iter().for_each(|x| props(x, out)),
        AtomExpr::Or(v) => {
            if let Some(x) = v.first() {
                props(x, out)
            }
        }
        AtomExpr::Prim(p) => match p {
            AtomPrim::Element { z, aromatic } => {
                out.z = Some(*z);
                out.aromatic = Some(*aromatic);
            }
            AtomPrim::Atomic(n) => out.z = Some(*n),
            AtomPrim::Aromatic => out.aromatic = Some(true),
            AtomPrim::Aliphatic => out.aromatic = Some(false),
            AtomPrim::Charge(c) => out.charge = Some(*c),
            AtomPrim::TotalH(n) | AtomPrim::ImplH(n) => out.h = Some(*n),
            AtomPrim::Isotope(i) => out.iso = Some(*i),
            _ => {}
        },
        _ => {}
    }
}

#[derive(Debug, Clone)]
struct TAtom {
    map: u32,
    props: Props,
}
#[derive(Debug, Clone)]
struct TBond {
    a: usize,
    b: usize,
    def: Option<BondOrder>,
}
#[derive(Debug, Clone, Default)]
struct Graph {
    atoms: Vec<TAtom>,
    bonds: Vec<TBond>,
}

fn graph_of(list: &[Smarts]) -> Graph {
    let mut g = Graph::default();
    for s in list {
        let off = g.atoms.len();
        for a in &s.atoms {
            let mut p = Props::default();
            props(&a.expr, &mut p);
            g.atoms.push(TAtom { map: a.map, props: p });
        }
        for b in &s.bonds {
            g.bonds.push(TBond { a: off + b.a, b: off + b.b, def: b.expr.definite_order() });
        }
    }
    g
}

#[derive(Debug, Clone)]
pub struct Smirks {
    pub reactants: Vec<Smarts>,
    pub products: Vec<Smarts>,
    rgraphs: Vec<Graph>,
    pgraph: Graph,
}

/// Splits at top-level dots (outside `[]` and `()`), so `(A.B).C` has two parts.
fn split_top(s: &str) -> Vec<&str> {
    let mut out = Vec::new();
    let (mut depth, mut st) = (0i32, 0usize);
    for (i, c) in s.char_indices() {
        match c {
            '[' | '(' => depth += 1,
            ']' | ')' => depth -= 1,
            '.' if depth == 0 => {
                out.push(&s[st..i]);
                st = i + 1;
            }
            _ => {}
        }
    }
    out.push(&s[st..]);
    out.into_iter().filter(|p| !p.is_empty()).collect()
}

impl Smirks {
    pub fn parse(s: &str) -> Result<Smirks, SmirksError> {
        let s = s.trim();
        let Some((r, rest)) = s.split_once('>') else {
            return Err(SmirksError::Syntax("missing '>>'".into()));
        };
        let p = if let Some(p) = rest.strip_prefix('>') {
            p
        } else {
            match rest.split_once('>') {
                Some((_agent, p)) => p,
                None => return Err(SmirksError::Syntax("missing second '>'".into())),
            }
        };
        if p.contains('>') {
            return Err(SmirksError::Syntax("too many '>'".into()));
        }
        let reactants = split_top(r).into_iter().map(Smarts::parse).collect::<Result<Vec<_>, _>>()?;
        let products = split_top(p).into_iter().map(Smarts::parse).collect::<Result<Vec<_>, _>>()?;
        if reactants.is_empty() || products.is_empty() {
            return Err(SmirksError::Syntax("empty reactant or product side".into()));
        }
        let rgraphs: Vec<Graph> = reactants.iter().map(|x| graph_of(std::slice::from_ref(x))).collect();
        let pgraph = graph_of(&products);
        for (what, maps) in [
            ("reactant", rgraphs.iter().flat_map(|g| g.atoms.iter()).map(|a| a.map).collect::<Vec<_>>()),
            ("product", pgraph.atoms.iter().map(|a| a.map).collect()),
        ] {
            let mut seen = HashSet::new();
            for m in maps.into_iter().filter(|&m| m != 0) {
                if !seen.insert(m) {
                    return Err(SmirksError::Syntax(format!("duplicate {what} atom map :{m}")));
                }
            }
        }
        Ok(Smirks { reactants, products, rgraphs, pgraph })
    }

    pub fn reactant_count(&self) -> usize {
        self.reactants.len()
    }

    /// Applies the transform. `mols` are assigned to the reactant templates in every possible
    /// way (permutations), every match combination yields one outcome (list of product
    /// molecules); identical outcomes are removed.
    pub fn apply(&self, mols: &[&Molecule]) -> Vec<Vec<Molecule>> {
        let n = self.reactants.len();
        if mols.len() != n {
            return Vec::new();
        }
        const CAP: usize = 5000;
        let ctxs: Vec<MolContext> = mols.iter().map(|m| MolContext::new(m)).collect();
        let opts = MatchOptions { unique: false, max_matches: CAP };
        let mut cache: HashMap<(usize, usize), Vec<Vec<usize>>> = HashMap::new();
        let mut outcomes = Vec::new();
        let mut seen = HashSet::new();
        let mut perm: Vec<usize> = (0..n).collect();
        let mut perms = Vec::new();
        permute(&mut perm, 0, &mut perms);
        let mut budget = CAP;
        for perm in perms {
            for (t, &mi) in perm.iter().enumerate() {
                cache
                    .entry((t, mi))
                    .or_insert_with(|| find_matches_ctx(&self.reactants[t], mols[mi], &ctxs[mi], opts));
            }
            if perm.iter().enumerate().any(|(t, &mi)| cache[&(t, mi)].is_empty()) {
                continue;
            }
            let lists: Vec<&Vec<Vec<usize>>> = perm.iter().enumerate().map(|(t, &mi)| &cache[&(t, mi)]).collect();
            let mut idx = vec![0usize; n];
            'combo: loop {
                if budget == 0 {
                    break;
                }
                budget -= 1;
                let ordered: Vec<&Molecule> = perm.iter().map(|&mi| mols[mi]).collect();
                let ms: Vec<&Vec<usize>> = (0..n).map(|t| &lists[t][idx[t]]).collect();
                if let Some(prods) = self.apply_one(&ordered, &ms) {
                    let mut keys: Vec<String> = prods.iter().map(mol_key).collect();
                    keys.sort();
                    if seen.insert(keys.join("|")) {
                        outcomes.push(prods);
                    }
                }
                // odometer
                let mut k = n;
                loop {
                    if k == 0 {
                        break 'combo;
                    }
                    k -= 1;
                    idx[k] += 1;
                    if idx[k] < lists[k].len() {
                        break;
                    }
                    idx[k] = 0;
                }
            }
        }
        outcomes
    }

    fn apply_one(&self, mols: &[&Molecule], ms: &[&Vec<usize>]) -> Option<Vec<Molecule>> {
        let mut w = Molecule::new("");
        let mut off = Vec::new();
        for m in mols {
            off.push(w.merge(m));
        }
        // reactant mapping
        let pmap: HashMap<u32, usize> =
            self.pgraph.atoms.iter().enumerate().filter(|(_, a)| a.map != 0).map(|(i, a)| (a.map, i)).collect();
        let mut rmap: HashMap<u32, usize> = HashMap::new(); // map -> W id
        let mut rprops: HashMap<u32, &Props> = HashMap::new();
        let mut matched: Vec<(usize, u32)> = Vec::new();
        for (t, g) in self.rgraphs.iter().enumerate() {
            for (q, a) in g.atoms.iter().enumerate() {
                let id = off[t] + ms[t][q];
                matched.push((id, a.map));
                if a.map != 0 {
                    rmap.insert(a.map, id);
                    rprops.insert(a.map, &a.props);
                }
            }
        }
        let n0 = w.atoms.len();
        let mut deleted = vec![false; n0];
        for &(id, map) in &matched {
            if map == 0 || !pmap.contains_key(&map) {
                deleted[id] = true;
            }
        }
        let sig = |w: &Molecule, del: &[bool], i: usize| -> (usize, i64) {
            let mut d = 0;
            let mut v = 0.0;
            for (_, b) in w.bonds_of(i) {
                let o = b.other(i);
                if o < del.len() && del[o] {
                    continue;
                }
                d += 1;
                v += b.order.valence();
            }
            (d, (v * 2.0) as i64)
        };
        let none = vec![false; n0];
        let orig: Vec<(usize, i64)> = (0..n0).map(|i| sig(&w, &none, i)).collect();

        // reactant template bonds between mapped atoms: (map a, map b) -> definite
        let mut rbonds: HashMap<(u32, u32), Option<BondOrder>> = HashMap::new();
        for g in &self.rgraphs {
            for b in &g.bonds {
                let (ma, mb) = (g.atoms[b.a].map, g.atoms[b.b].map);
                if ma != 0 && mb != 0 {
                    rbonds.insert((ma.min(mb), ma.max(mb)), b.def);
                }
            }
        }
        // product atoms -> W ids (create new atoms)
        let mut pid: Vec<usize> = Vec::with_capacity(self.pgraph.atoms.len());
        let mut created = vec![false; self.pgraph.atoms.len()];
        for (pi, pa) in self.pgraph.atoms.iter().enumerate() {
            if pa.map != 0 {
                if let Some(&id) = rmap.get(&pa.map) {
                    pid.push(id);
                    continue;
                }
            }
            let mut at = Atom::new(pa.props.z.unwrap_or(0));
            at.aromatic = pa.props.aromatic.unwrap_or(false);
            at.charge = pa.props.charge.unwrap_or(0) as i8;
            at.isotope = pa.props.iso;
            at.explicit_h = pa.props.h.map(|h| h as u8);
            created[pi] = true;
            pid.push(w.add_atom(at));
        }
        let total = w.atoms.len();
        deleted.resize(total, false);

        // bond removal
        let mut pbonds: HashMap<(usize, usize), Option<BondOrder>> = HashMap::new();
        for b in &self.pgraph.bonds {
            let (x, y) = (pid[b.a], pid[b.b]);
            pbonds.insert((x.min(y), x.max(y)), b.def);
        }
        let mut remove: HashSet<(usize, usize)> = HashSet::new();
        for g in &self.rgraphs {
            for b in &g.bonds {
                let (ma, mb) = (g.atoms[b.a].map, g.atoms[b.b].map);
                if ma == 0 || mb == 0 {
                    continue;
                }
                if let (Some(&x), Some(&y)) = (rmap.get(&ma), rmap.get(&mb)) {
                    if pmap.contains_key(&ma) && pmap.contains_key(&mb) && !pbonds.contains_key(&(x.min(y), x.max(y))) {
                        remove.insert((x.min(y), x.max(y)));
                    }
                }
            }
        }
        w.bonds.retain(|b| !remove.contains(&(b.a.min(b.b), b.a.max(b.b))));
        // bond creation / change
        for b in &self.pgraph.bonds {
            let (x, y) = (pid[b.a], pid[b.b]);
            let (ma, mb) = (self.pgraph.atoms[b.a].map, self.pgraph.atoms[b.b].map);
            let existing = w.bond_between(x, y);
            let order = if let Some(o) = b.def {
                o
            } else {
                let rdef = if ma != 0 && mb != 0 { rbonds.get(&(ma.min(mb), ma.max(mb))).copied() } else { None };
                match (rdef, existing) {
                    (Some(Some(_)), _) => BondOrder::Single,
                    (_, Some(bi)) => w.bonds[bi].order,
                    _ => {
                        let pa = &self.pgraph.atoms[b.a].props;
                        let pb = &self.pgraph.atoms[b.b].props;
                        if pa.aromatic == Some(true) && pb.aromatic == Some(true) {
                            BondOrder::Aromatic
                        } else {
                            BondOrder::Single
                        }
                    }
                }
            };
            if x == y {
                return None;
            }
            w.add_bond(x, y, order);
        }
        // atom updates
        let mut spec_h: Vec<Option<u8>> = vec![None; total];
        let mut changed = vec![false; total];
        for (pi, pa) in self.pgraph.atoms.iter().enumerate() {
            let id = pid[pi];
            if created[pi] {
                spec_h[id] = pa.props.h.map(|h| h as u8);
                continue;
            }
            let rp = rprops.get(&pa.map).cloned().cloned().unwrap_or_default();
            let at = &mut w.atoms[id];
            if let Some(z) = pa.props.z {
                if z != at.z {
                    at.z = z;
                    changed[id] = true;
                }
            }
            if let Some(a) = pa.props.aromatic {
                if pa.props.z.is_some() {
                    at.aromatic = a;
                }
            }
            let newc = match pa.props.charge {
                Some(c) => Some(c),
                None if rp.charge.is_some() => Some(0),
                None => None,
            };
            if let Some(c) = newc {
                if c as i8 != at.charge {
                    at.charge = c as i8;
                    changed[id] = true;
                }
            }
            if let Some(i) = pa.props.iso {
                at.isotope = Some(i);
            }
            spec_h[id] = pa.props.h.map(|h| h as u8);
        }
        for i in 0..n0 {
            if deleted[i] {
                continue;
            }
            if changed[i] || sig(&w, &deleted, i) != orig[i] {
                w.atoms[i].explicit_h = None;
            }
        }
        for i in 0..total {
            if !deleted[i] {
                if let Some(h) = spec_h[i] {
                    w.atoms[i].explicit_h = Some(h);
                }
            }
        }
        // rebuild without deleted atoms
        let mut newid = vec![usize::MAX; total];
        let mut nm = Molecule::new("");
        for i in 0..total {
            if !deleted[i] {
                let mut a = w.atoms[i].clone();
                a.map = 0;
                newid[i] = nm.add_atom(a);
            }
        }
        for b in &w.bonds {
            if newid[b.a] != usize::MAX && newid[b.b] != usize::MAX {
                let mut nb = b.clone();
                nb.a = newid[b.a];
                nb.b = newid[b.b];
                nm.bonds.push(nb);
            }
        }
        let mut rank = vec![usize::MAX; nm.atoms.len()];
        for (pi, &id) in pid.iter().enumerate() {
            if newid[id] != usize::MAX {
                rank[newid[id]] = pi;
            }
        }
        if nm.atoms.is_empty() {
            return None;
        }
        let mut comps = nm.components();
        comps.sort_by_key(|c| c.iter().map(|&a| rank[a]).min().unwrap_or(usize::MAX));
        let mut out = Vec::new();
        for c in comps {
            let mut m = nm.submolecule(&c);
            if m.bonds.iter().any(|b| b.order == BondOrder::Aromatic) {
                kekulize(&mut m);
            }
            for a in 0..m.atoms.len() {
                if m.atoms[a].aromatic && !m.bonds.iter().enumerate().any(|(bi, b)| b.touches(a) && bond_in_ring(&m, bi)) {
                    m.atoms[a].aromatic = false;
                }
            }
            compute_2d_coords(&mut m);
            m.name = m.formula();
            out.push(m);
        }
        Some(out)
    }
}

fn permute(v: &mut Vec<usize>, k: usize, out: &mut Vec<Vec<usize>>) {
    if k >= v.len() {
        out.push(v.clone());
        return;
    }
    for i in k..v.len() {
        v.swap(k, i);
        permute(v, k + 1, out);
        v.swap(k, i);
    }
}

fn h64<T: Hash>(t: T) -> u64 {
    let mut h = DefaultHasher::new();
    t.hash(&mut h);
    h.finish()
}

/// Small Weisfeiler-Lehman based canonical-ish string used to dedupe outcomes.
fn mol_key(m: &Molecule) -> String {
    let n = m.atoms.len();
    let mut lab: Vec<u64> = (0..n)
        .map(|i| {
            let a = &m.atoms[i];
            h64((a.z, a.charge, m.implicit_h(i), a.isotope))
        })
        .collect();
    let adj = crate::rings::adjacency_list(m);
    for _ in 0..5 {
        let next: Vec<u64> = (0..n)
            .map(|i| {
                let mut nb: Vec<(u8, u64)> = adj[i]
                    .iter()
                    .map(|&(o, bi)| {
                        let code = match m.bonds[bi].order {
                            BondOrder::Single => 1,
                            BondOrder::Double => 2,
                            BondOrder::Triple => 3,
                            BondOrder::Aromatic => 4,
                        };
                        (code, lab[o])
                    })
                    .collect();
                nb.sort();
                h64((lab[i], nb))
            })
            .collect();
        lab = next;
    }
    lab.sort();
    format!("{}:{}", m.formula(), lab.iter().map(|l| format!("{l:x}")).collect::<Vec<_>>().join(","))
}

/// True when reactants and products have identical element counts (implicit H included).
pub fn is_balanced(reactants: &[&Molecule], products: &[Molecule]) -> bool {
    let mut l: HashMap<u8, i64> = HashMap::new();
    for m in reactants {
        for (z, c) in m.element_counts() {
            *l.entry(z).or_insert(0) += c as i64;
        }
    }
    for m in products {
        for (z, c) in m.element_counts() {
            *l.entry(z).or_insert(0) -= c as i64;
        }
    }
    l.values().all(|&v| v == 0)
}
