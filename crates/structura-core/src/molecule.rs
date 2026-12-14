//! Core molecular graph: atoms, bonds, molecules.
//!
//! This is the shared contract every other crate builds on. Keep it stable.

use crate::elements::{element, ElementData};
use serde::{Deserialize, Serialize};

/// 2D drawing coordinates (Ångström-like units; ~1.5 per bond).
#[derive(Debug, Clone, Copy, PartialEq, Default, Serialize, Deserialize)]
pub struct Vec2 {
    pub x: f64,
    pub y: f64,
}

impl Vec2 {
    pub const fn new(x: f64, y: f64) -> Self {
        Self { x, y }
    }
    pub fn len(self) -> f64 {
        (self.x * self.x + self.y * self.y).sqrt()
    }
    pub fn add(self, o: Vec2) -> Vec2 {
        Vec2::new(self.x + o.x, self.y + o.y)
    }
    pub fn sub(self, o: Vec2) -> Vec2 {
        Vec2::new(self.x - o.x, self.y - o.y)
    }
    pub fn scale(self, s: f64) -> Vec2 {
        Vec2::new(self.x * s, self.y * s)
    }
}

/// Index of an atom inside a [`Molecule`].
pub type AtomId = usize;
/// Index of a bond inside a [`Molecule`].
pub type BondId = usize;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Atom {
    /// Atomic number (1 = H, 6 = C, ...). 0 = dummy / R-group / attachment point.
    pub z: u8,
    pub charge: i8,
    pub isotope: Option<u16>,
    /// Explicit hydrogen count (from SMILES brackets or files). `None` = compute implicit H.
    pub explicit_h: Option<u8>,
    pub aromatic: bool,
    /// Number of radical electrons.
    pub radical: u8,
    pub pos: Vec2,
    /// Optional 3D coordinates.
    pub pos3: Option<[f64; 3]>,
    /// Atom-atom mapping number used in reactions (0 = none).
    pub map: u32,
    /// Free label (R-group name, alias like "OPO3H2", ...).
    pub label: Option<String>,
}

impl Atom {
    pub fn new(z: u8) -> Self {
        Self {
            z,
            charge: 0,
            isotope: None,
            explicit_h: None,
            aromatic: false,
            radical: 0,
            pos: Vec2::default(),
            pos3: None,
            map: 0,
            label: None,
        }
    }
    pub fn at(mut self, x: f64, y: f64) -> Self {
        self.pos = Vec2::new(x, y);
        self
    }
    pub fn data(&self) -> &'static ElementData {
        element(self.z)
    }
    pub fn symbol(&self) -> &'static str {
        self.data().symbol
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum BondOrder {
    Single,
    Double,
    Triple,
    Aromatic,
}

impl BondOrder {
    /// Contribution to valence. Aromatic counts as 1.5 (rounded by callers).
    pub fn valence(self) -> f64 {
        match self {
            BondOrder::Single => 1.0,
            BondOrder::Double => 2.0,
            BondOrder::Triple => 3.0,
            BondOrder::Aromatic => 1.5,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
pub enum BondStereo {
    #[default]
    None,
    /// Wedge (towards viewer), from `a` to `b`.
    Up,
    /// Hash (away from viewer), from `a` to `b`.
    Down,
    Either,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Bond {
    pub a: AtomId,
    pub b: AtomId,
    pub order: BondOrder,
    pub stereo: BondStereo,
}

impl Bond {
    pub fn other(&self, x: AtomId) -> AtomId {
        if self.a == x {
            self.b
        } else {
            self.a
        }
    }
    pub fn touches(&self, x: AtomId) -> bool {
        self.a == x || self.b == x
    }
}

/// A molecular graph. Hydrogens are usually implicit (see [`Molecule::implicit_h`]).
#[derive(Debug, Clone, PartialEq, Default, Serialize, Deserialize)]
pub struct Molecule {
    pub name: String,
    pub atoms: Vec<Atom>,
    pub bonds: Vec<Bond>,
}

impl Molecule {
    pub fn new(name: impl Into<String>) -> Self {
        Self {
            name: name.into(),
            ..Default::default()
        }
    }

    pub fn add_atom(&mut self, atom: Atom) -> AtomId {
        self.atoms.push(atom);
        self.atoms.len() - 1
    }

    /// Adds a bond; returns the existing bond id if the pair is already bonded.
    pub fn add_bond(&mut self, a: AtomId, b: AtomId, order: BondOrder) -> BondId {
        assert!(a != b && a < self.atoms.len() && b < self.atoms.len());
        if let Some(id) = self.bond_between(a, b) {
            self.bonds[id].order = order;
            return id;
        }
        self.bonds.push(Bond {
            a,
            b,
            order,
            stereo: BondStereo::None,
        });
        self.bonds.len() - 1
    }

    pub fn bond_between(&self, a: AtomId, b: AtomId) -> Option<BondId> {
        self.bonds
            .iter()
            .position(|bd| (bd.a == a && bd.b == b) || (bd.a == b && bd.b == a))
    }

    pub fn bonds_of(&self, a: AtomId) -> impl Iterator<Item = (BondId, &Bond)> + '_ {
        self.bonds.iter().enumerate().filter(move |(_, b)| b.touches(a))
    }

    pub fn neighbors(&self, a: AtomId) -> Vec<AtomId> {
        self.bonds_of(a).map(|(_, b)| b.other(a)).collect()
    }

    pub fn degree(&self, a: AtomId) -> usize {
        self.bonds_of(a).count()
    }

    /// Sum of explicit bond orders (aromatic = 1.5) around an atom.
    pub fn bond_valence(&self, a: AtomId) -> f64 {
        self.bonds_of(a).map(|(_, b)| b.order.valence()).sum()
    }

    /// Number of implicit hydrogens using the element's default valences.
    pub fn implicit_h(&self, a: AtomId) -> u8 {
        let atom = &self.atoms[a];
        if let Some(h) = atom.explicit_h {
            return h;
        }
        let data = atom.data();
        if data.valences.is_empty() || atom.z == 0 {
            return 0;
        }
        let mut used = self.bond_valence(a);
        if atom.aromatic {
            // aromatic atoms: 1.5+1.5 -> treat as 3 (one double-equivalent)
            used = used.ceil();
        }
        let used = used.round() as i32 + atom.radical as i32;
        // charge shifts valence: N+ behaves like C (4), O- like 1, C- like 3...
        let charge = atom.charge as i32;
        let shift = if data.group == 15 || data.group == 16 || data.group == 17 {
            charge
        } else {
            -charge.abs()
        };
        for &v in data.valences {
            let v = v as i32 + shift;
            if v >= used {
                return (v - used).max(0) as u8;
            }
        }
        0
    }

    pub fn total_h(&self, a: AtomId) -> u32 {
        let explicit_h_neighbors = self
            .neighbors(a)
            .iter()
            .filter(|&&n| self.atoms[n].z == 1)
            .count() as u32;
        self.implicit_h(a) as u32 + explicit_h_neighbors
    }

    /// Element counts including implicit hydrogens, keyed by atomic number.
    pub fn element_counts(&self) -> std::collections::BTreeMap<u8, u32> {
        let mut m = std::collections::BTreeMap::new();
        for (i, at) in self.atoms.iter().enumerate() {
            if at.z == 0 {
                continue;
            }
            *m.entry(at.z).or_insert(0) += 1;
            let h = self.implicit_h(i) as u32;
            if h > 0 {
                *m.entry(1).or_insert(0) += h;
            }
        }
        m
    }

    /// Molecular formula in Hill order (C, H, then alphabetical), e.g. "C6H12O6".
    pub fn formula(&self) -> String {
        let counts = self.element_counts();
        let mut parts: Vec<(String, u32)> = Vec::new();
        let has_c = counts.contains_key(&6);
        if has_c {
            parts.push(("C".into(), counts[&6]));
            if let Some(&h) = counts.get(&1) {
                parts.push(("H".into(), h));
            }
        }
        let mut rest: Vec<(String, u32)> = counts
            .iter()
            .filter(|(z, _)| !(has_c && (**z == 6 || **z == 1)))
            .map(|(z, n)| (element(*z).symbol.to_string(), *n))
            .collect();
        rest.sort();
        parts.extend(rest);
        let mut s = String::new();
        for (sym, n) in parts {
            s.push_str(&sym);
            if n > 1 {
                s.push_str(&n.to_string());
            }
        }
        let q = self.net_charge();
        if q != 0 {
            let mag = q.unsigned_abs();
            if mag > 1 {
                s.push_str(&mag.to_string());
            }
            s.push(if q > 0 { '+' } else { '-' });
        }
        s
    }

    pub fn molar_mass(&self) -> f64 {
        self.element_counts()
            .iter()
            .map(|(z, n)| element(*z).mass * *n as f64)
            .sum()
    }

    pub fn net_charge(&self) -> i32 {
        self.atoms.iter().map(|a| a.charge as i32).sum()
    }

    /// Removes an atom and its bonds, re-indexing everything after it.
    pub fn remove_atom(&mut self, a: AtomId) {
        self.bonds.retain(|b| !b.touches(a));
        for b in &mut self.bonds {
            if b.a > a {
                b.a -= 1;
            }
            if b.b > a {
                b.b -= 1;
            }
        }
        self.atoms.remove(a);
    }

    pub fn remove_bond(&mut self, b: BondId) {
        self.bonds.remove(b);
    }

    /// Appends `other` (atoms + bonds) and returns the index offset of its atoms.
    pub fn merge(&mut self, other: &Molecule) -> usize {
        let off = self.atoms.len();
        self.atoms.extend(other.atoms.iter().cloned());
        for b in &other.bonds {
            let mut nb = b.clone();
            nb.a += off;
            nb.b += off;
            self.bonds.push(nb);
        }
        off
    }

    /// Connected components as lists of atom ids.
    pub fn components(&self) -> Vec<Vec<AtomId>> {
        let n = self.atoms.len();
        let mut seen = vec![false; n];
        let mut out = Vec::new();
        for s in 0..n {
            if seen[s] {
                continue;
            }
            let mut comp = vec![];
            let mut stack = vec![s];
            seen[s] = true;
            while let Some(x) = stack.pop() {
                comp.push(x);
                for y in self.neighbors(x) {
                    if !seen[y] {
                        seen[y] = true;
                        stack.push(y);
                    }
                }
            }
            comp.sort();
            out.push(comp);
        }
        out
    }

    /// Extracts a sub-molecule made of the given atoms (bonds between them kept).
    pub fn submolecule(&self, ids: &[AtomId]) -> Molecule {
        let mut map = vec![usize::MAX; self.atoms.len()];
        let mut m = Molecule::new(self.name.clone());
        for &i in ids {
            map[i] = m.add_atom(self.atoms[i].clone());
        }
        for b in &self.bonds {
            if map[b.a] != usize::MAX && map[b.b] != usize::MAX {
                let mut nb = b.clone();
                nb.a = map[b.a];
                nb.b = map[b.b];
                m.bonds.push(nb);
            }
        }
        m
    }

    /// Splits into one molecule per connected component.
    pub fn split_components(&self) -> Vec<Molecule> {
        self.components()
            .iter()
            .map(|c| self.submolecule(c))
            .collect()
    }

    /// Axis-aligned bounding box of 2D coordinates: (min, max).
    pub fn bounds(&self) -> (Vec2, Vec2) {
        let mut lo = Vec2::new(f64::INFINITY, f64::INFINITY);
        let mut hi = Vec2::new(f64::NEG_INFINITY, f64::NEG_INFINITY);
        for a in &self.atoms {
            lo.x = lo.x.min(a.pos.x);
            lo.y = lo.y.min(a.pos.y);
            hi.x = hi.x.max(a.pos.x);
            hi.y = hi.y.max(a.pos.y);
        }
        if self.atoms.is_empty() {
            (Vec2::default(), Vec2::default())
        } else {
            (lo, hi)
        }
    }

    pub fn translate(&mut self, d: Vec2) {
        for a in &mut self.atoms {
            a.pos = a.pos.add(d);
        }
    }

    /// True if every atom has 2D coordinates that are not all zero.
    pub fn has_coords(&self) -> bool {
        self.atoms.len() <= 1 || self.atoms.iter().any(|a| a.pos.len() > 1e-9)
    }
}
