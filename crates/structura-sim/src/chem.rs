//! Small graph helpers shared by the simulation modules (neighbourhood queries,
//! BFS distances, ring perception with a self-contained fallback).

use std::collections::VecDeque;
use structura_core::{AtomId, BondOrder, Molecule};

/// Neighbours that are not (explicit) hydrogens.
pub fn heavy_neighbors(m: &Molecule, a: AtomId) -> Vec<AtomId> {
    m.neighbors(a).into_iter().filter(|&n| m.atoms[n].z != 1).collect()
}

/// Order of the bond between two atoms, if bonded.
pub fn bond_order(m: &Molecule, a: AtomId, b: AtomId) -> Option<BondOrder> {
    m.bond_between(a, b).map(|id| m.bonds[id].order)
}

/// Neighbour of `a` with atomic number `z` joined by a double bond.
pub fn double_bonded_to(m: &Molecule, a: AtomId, z: u8) -> Option<AtomId> {
    m.bonds_of(a)
        .find(|(_, b)| b.order == BondOrder::Double && m.atoms[b.other(a)].z == z)
        .map(|(_, b)| b.other(a))
}

/// Number of double bonds on an atom.
pub fn n_double(m: &Molecule, a: AtomId) -> usize {
    m.bonds_of(a).filter(|(_, b)| b.order == BondOrder::Double).count()
}

pub fn has_triple(m: &Molecule, a: AtomId) -> bool {
    m.bonds_of(a).any(|(_, b)| b.order == BondOrder::Triple)
}

pub fn has_aromatic_bond(m: &Molecule, a: AtomId) -> bool {
    m.atoms[a].aromatic || m.bonds_of(a).any(|(_, b)| b.order == BondOrder::Aromatic)
}

/// True when every bond of the atom is a single bond (and it is not aromatic).
pub fn only_single(m: &Molecule, a: AtomId) -> bool {
    !m.atoms[a].aromatic && m.bonds_of(a).all(|(_, b)| b.order == BondOrder::Single)
}

/// Is the carbon a carbonyl carbon (C=O)?
pub fn is_carbonyl(m: &Molecule, c: AtomId) -> bool {
    m.atoms[c].z == 6 && double_bonded_to(m, c, 8).is_some()
}

/// BFS bond distances from `src` (None = unreachable).
pub fn bfs(m: &Molecule, src: AtomId) -> Vec<Option<u32>> {
    let adj = adjacency(m);
    let mut d = vec![None; m.atoms.len()];
    d[src] = Some(0);
    let mut q = VecDeque::from([src]);
    while let Some(x) = q.pop_front() {
        for &y in &adj[x] {
            if d[y].is_none() {
                d[y] = Some(d[x].unwrap() + 1);
                q.push_back(y);
            }
        }
    }
    d
}

pub fn adjacency(m: &Molecule) -> Vec<Vec<AtomId>> {
    let mut adj = vec![Vec::new(); m.atoms.len()];
    for b in &m.bonds {
        adj[b.a].push(b.b);
        adj[b.b].push(b.a);
    }
    adj
}

/// Shortest path (atom ids, inclusive) between two atoms, if any.
pub fn shortest_path(m: &Molecule, from: AtomId, to: AtomId) -> Option<Vec<AtomId>> {
    let adj = adjacency(m);
    let mut prev = vec![usize::MAX; m.atoms.len()];
    let mut seen = vec![false; m.atoms.len()];
    seen[from] = true;
    let mut q = VecDeque::from([from]);
    while let Some(x) = q.pop_front() {
        if x == to {
            break;
        }
        for &y in &adj[x] {
            if !seen[y] {
                seen[y] = true;
                prev[y] = x;
                q.push_back(y);
            }
        }
    }
    if !seen[to] {
        return None;
    }
    let mut p = vec![to];
    let mut c = to;
    while c != from {
        c = prev[c];
        p.push(c);
    }
    p.reverse();
    Some(p)
}

/// Ring perception. Uses `structura_core::rings::sssr`; when it returns fewer rings
/// than the cyclomatic number (e.g. while the core implementation is a stub) a
/// self-contained SSSR (shortest cycle through every edge + GF(2) independence) is used.
pub fn rings(m: &Molecule) -> Vec<Vec<AtomId>> {
    let n = m.atoms.len();
    if n == 0 {
        return vec![];
    }
    let ncomp = m.components().len();
    let cyc = (m.bonds.len() + ncomp).saturating_sub(n);
    if cyc == 0 {
        return vec![];
    }
    let core = structura_core::rings::sssr(m);
    if core.len() >= cyc {
        return core;
    }
    own_sssr(m, cyc)
}

fn own_sssr(m: &Molecule, cyc: usize) -> Vec<Vec<AtomId>> {
    let n = m.atoms.len();
    let nb = m.bonds.len();
    // adjacency with bond ids
    let mut adj: Vec<Vec<(AtomId, usize)>> = vec![Vec::new(); n];
    for (i, b) in m.bonds.iter().enumerate() {
        adj[b.a].push((b.b, i));
        adj[b.b].push((b.a, i));
    }
    // candidate cycles: shortest cycle through each bond
    let mut cands: Vec<(Vec<AtomId>, Vec<usize>)> = Vec::new();
    for (bi, bd) in m.bonds.iter().enumerate() {
        let (u, v) = (bd.a, bd.b);
        let mut prev: Vec<Option<(AtomId, usize)>> = vec![None; n];
        let mut seen = vec![false; n];
        seen[u] = true;
        let mut q = VecDeque::from([u]);
        while let Some(x) = q.pop_front() {
            if x == v {
                break;
            }
            for &(y, e) in &adj[x] {
                if e == bi || seen[y] {
                    continue;
                }
                seen[y] = true;
                prev[y] = Some((x, e));
                q.push_back(y);
            }
        }
        if !seen[v] {
            continue;
        }
        let mut atoms = vec![v];
        let mut bonds = vec![bi];
        let mut c = v;
        while let Some((p, e)) = prev[c] {
            bonds.push(e);
            atoms.push(p);
            c = p;
        }
        bonds.sort_unstable();
        if !cands.iter().any(|(_, b)| *b == bonds) {
            cands.push((atoms, bonds));
        }
    }
    cands.sort_by(|a, b| a.1.len().cmp(&b.1.len()).then_with(|| a.1.cmp(&b.1)));
    // GF(2) elimination
    let words = nb.div_ceil(64).max(1);
    let mut basis: Vec<(usize, Vec<u64>)> = Vec::new(); // (pivot bit, vector)
    let mut out = Vec::new();
    for (atoms, bonds) in cands {
        let mut v = vec![0u64; words];
        for &b in &bonds {
            v[b / 64] |= 1 << (b % 64);
        }
        for (p, bv) in &basis {
            if v[p / 64] >> (p % 64) & 1 == 1 {
                for (x, y) in v.iter_mut().zip(bv) {
                    *x ^= *y;
                }
            }
        }
        if let Some(p) = (0..nb).find(|&p| v[p / 64] >> (p % 64) & 1 == 1) {
            basis.push((p, v));
            out.push(atoms);
            if out.len() == cyc {
                break;
            }
        }
    }
    out
}

/// Ring ids (indices in `rings`) an atom belongs to.
pub fn ring_membership(rings: &[Vec<AtomId>], a: AtomId) -> Vec<usize> {
    rings.iter().enumerate().filter(|(_, r)| r.contains(&a)).map(|(i, _)| i).collect()
}

/// Is the bond (a,b) inside some ring?
pub fn bond_in_ring(rings: &[Vec<AtomId>], a: AtomId, b: AtomId) -> bool {
    rings.iter().any(|r| {
        let n = r.len();
        (0..n).any(|i| {
            let (x, y) = (r[i], r[(i + 1) % n]);
            (x == a && y == b) || (x == b && y == a)
        })
    })
}

/// Aromatic rings (all atoms flagged aromatic or all ring bonds aromatic).
pub fn aromatic_rings(m: &Molecule, rings: &[Vec<AtomId>]) -> Vec<Vec<AtomId>> {
    rings
        .iter()
        .filter(|r| {
            r.iter().all(|&a| m.atoms[a].aromatic)
                || (0..r.len()).all(|i| {
                    bond_order(m, r[i], r[(i + 1) % r.len()]) == Some(BondOrder::Aromatic)
                })
        })
        .cloned()
        .collect()
}

/// Euclidean distance in Å using 3D coordinates when both atoms have them, else 2D.
pub fn dist(m: &Molecule, a: AtomId, b: AtomId) -> f64 {
    match (m.atoms[a].pos3, m.atoms[b].pos3) {
        (Some(p), Some(q)) => ((p[0] - q[0]).powi(2) + (p[1] - q[1]).powi(2) + (p[2] - q[2]).powi(2)).sqrt(),
        _ => m.atoms[a].pos.sub(m.atoms[b].pos).len(),
    }
}

/// Short label for an atom used in French explanations, e.g. "O3".
pub fn atom_label(m: &Molecule, a: AtomId) -> String {
    format!("{}{}", m.atoms[a].symbol(), a + 1)
}

/// Is a (heavy) atom a halogen?
pub fn is_halogen(z: u8) -> bool {
    matches!(z, 9 | 17 | 35 | 53)
}

/// Reset the explicit hydrogen override of an atom so implicit H follow the new valence.
pub fn reset_h(m: &mut Molecule, a: AtomId) {
    if !m.atoms[a].aromatic {
        m.atoms[a].explicit_h = None;
    }
}
