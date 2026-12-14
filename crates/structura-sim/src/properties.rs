//! Molecular descriptors.
//!
//! Methods and sources:
//! * Formula / mass / charge: from the graph (implicit hydrogens included).
//! * H-bond donors / acceptors: Lipinski et al., Adv. Drug Deliv. Rev. 23 (1997) 3 —
//!   donors = N/O atoms carrying at least one H, acceptors = all N and O atoms.
//! * Rotatable bonds: acyclic single bonds between two non-terminal heavy atoms,
//!   excluding amide C–N bonds and bonds to sp carbons.
//! * TPSA: Ertl, Rohde, Selzer, J. Med. Chem. 43 (2000) 3714 (fragment contributions
//!   for N and O; S and P contributions from the same authors' extended table).
//! * logP: atom-typed contributions after Wildman & Crippen, J. Chem. Inf. Comput.
//!   Sci. 39 (1999) 868, simplified (carbon typed by heteroatom neighbours and H count).
//! * Partial charges: Gasteiger & Marsili, Tetrahedron 36 (1980) 3219 (PEOE):
//!   χ(q) = a + b·q + c·q², charge flows along each bond from the less to the more
//!   electronegative atom, Δq = (χ_hi − χ_lo)/χ⁺_lo with χ⁺ = a+b+c (20.02 for H),
//!   damped by 0.5^k at iteration k, 6 iterations; implicit H are virtual nodes.
//! * Dipole: μ = |Σ qᵢ rᵢ| with 1 e·Å = 4.803 D (charges of implicit H are lumped
//!   on the heavy atom; origin = geometric centre, so charged species are origin-dependent).

use crate::chem::*;
use serde::{Deserialize, Serialize};
use structura_core::{AtomId, BondOrder, Molecule};

#[derive(Debug, Clone, PartialEq, Default, Serialize, Deserialize)]
pub struct Descriptors {
    pub formula: String,
    pub molar_mass: f64,
    pub net_charge: i32,
    pub heavy_atoms: usize,
    pub h_bond_donors: usize,
    pub h_bond_acceptors: usize,
    pub rotatable_bonds: usize,
    pub rings: usize,
    pub aromatic_rings: usize,
    /// Topological polar surface area, Å².
    pub tpsa: f64,
    /// Crippen-like logP estimate.
    pub logp: f64,
    /// Gasteiger partial charges, one per atom.
    pub partial_charges: Vec<f64>,
    /// Approximate dipole magnitude in Debye (from 2D/3D coordinates + partial charges).
    pub dipole_debye: f64,
    /// Lipinski rule-of-five violations.
    pub lipinski_violations: u8,
}

/// 1 e·Å in Debye.
pub const E_ANGSTROM_IN_DEBYE: f64 = 4.803;

impl Descriptors {
    pub fn compute(m: &Molecule) -> Self {
        let rings = rings(m);
        let arom = aromatic_rings(m, &rings);
        let (q_heavy, q_lumped) = gasteiger(m);
        let hbd = m
            .atoms
            .iter()
            .enumerate()
            .filter(|(i, a)| matches!(a.z, 7 | 8) && m.total_h(*i) > 0)
            .count();
        let hba = m.atoms.iter().filter(|a| matches!(a.z, 7 | 8)).count();
        let mass = m.molar_mass();
        let logp = logp(m);
        let mut v = 0u8;
        if mass > 500.0 {
            v += 1;
        }
        if logp > 5.0 {
            v += 1;
        }
        if hbd > 5 {
            v += 1;
        }
        if hba > 10 {
            v += 1;
        }
        Descriptors {
            formula: m.formula(),
            molar_mass: mass,
            net_charge: m.net_charge(),
            heavy_atoms: m.atoms.iter().filter(|a| a.z > 1).count(),
            h_bond_donors: hbd,
            h_bond_acceptors: hba,
            rotatable_bonds: rotatable_bonds(m, &rings),
            rings: rings.len(),
            aromatic_rings: arom.len(),
            tpsa: tpsa(m),
            logp,
            dipole_debye: dipole_debye(m, &q_lumped),
            partial_charges: q_heavy,
            lipinski_violations: v,
        }
    }
}

/// Is the bond rotatable (acyclic single bond between non-terminal heavy atoms,
/// not an amide C–N, not next to a triple bond)?
pub fn is_rotatable(m: &Molecule, rings: &[Vec<AtomId>], bond: usize) -> bool {
    let b = &m.bonds[bond];
    if b.order != BondOrder::Single || bond_in_ring(rings, b.a, b.b) {
        return false;
    }
    let (a, c) = (b.a, b.b);
    if m.atoms[a].z <= 1 || m.atoms[c].z <= 1 {
        return false;
    }
    if heavy_neighbors(m, a).len() < 2 || heavy_neighbors(m, c).len() < 2 {
        return false;
    }
    if has_triple(m, a) || has_triple(m, c) {
        return false;
    }
    let amide = |x: AtomId, y: AtomId| {
        m.atoms[x].z == 6 && m.atoms[y].z == 7 && (double_bonded_to(m, x, 8).is_some() || double_bonded_to(m, x, 16).is_some())
    };
    !(amide(a, c) || amide(c, a))
}

/// Rotatable bond count (see module docs).
pub fn rotatable_bonds(m: &Molecule, rings: &[Vec<AtomId>]) -> usize {
    (0..m.bonds.len()).filter(|&i| is_rotatable(m, rings, i)).count()
}

/// Ertl topological polar surface area (Å²), N, O, S, P contributions.
pub fn tpsa(m: &Molecule) -> f64 {
    let mut sum = 0.0;
    for i in 0..m.atoms.len() {
        let at = &m.atoms[i];
        if !matches!(at.z, 7 | 8 | 15 | 16) {
            continue;
        }
        let nh = m.total_h(i);
        let nd = n_double(m, i);
        let tr = has_triple(m, i);
        let ch = at.charge;
        let arom = at.aromatic;
        sum += match at.z {
            7 => {
                if arom {
                    match (ch > 0, nh > 0) {
                        (true, true) => 14.14,
                        (true, false) => 3.88,
                        (false, true) => 15.79,
                        _ => 12.89,
                    }
                } else if ch > 0 {
                    match (nh, nd > 0, tr) {
                        (3, _, _) => 27.64,
                        (2, true, _) => 25.59,
                        (2, _, _) => 16.61,
                        (1, true, _) => 13.97,
                        (1, _, _) => 4.44,
                        (_, _, true) => 4.36,
                        (_, true, _) => 3.01,
                        _ => 0.0,
                    }
                } else if ch < 0 {
                    23.06
                } else if tr {
                    23.79
                } else if nd > 0 {
                    if nh > 0 { 23.85 } else { 12.36 }
                } else {
                    match nh {
                        0 => 3.24,
                        1 => 12.03,
                        _ => 26.02,
                    }
                }
            }
            8 => {
                if arom {
                    13.14
                } else if ch < 0 {
                    23.06
                } else if nd > 0 {
                    17.07
                } else if nh > 0 {
                    20.23
                } else {
                    9.23
                }
            }
            16 => {
                if arom {
                    28.24
                } else if nh > 0 {
                    38.80
                } else if nd >= 2 {
                    8.38
                } else if nd == 1 {
                    if heavy_neighbors(m, i).len() == 1 { 32.09 } else { 19.21 }
                } else {
                    25.30
                }
            }
            _ => {
                // phosphorus
                if nd > 0 { 9.81 } else if nh > 0 { 8.01 } else { 13.59 }
            }
        };
    }
    sum
}

/// Simplified Wildman–Crippen logP.
pub fn logp(m: &Molecule) -> f64 {
    let mut total = 0.0;
    for i in 0..m.atoms.len() {
        let at = &m.atoms[i];
        if at.z == 1 || at.z == 0 {
            continue;
        }
        let nh = m.total_h(i) as usize;
        let nbrs = heavy_neighbors(m, i);
        let n_het = nbrs.iter().filter(|&&n| !matches!(m.atoms[n].z, 6 | 1)).count();
        let nd = n_double(m, i);
        let tr = has_triple(m, i);
        let arom = at.aromatic;
        // contribution of the atom itself
        let (c_atom, h_val) = match at.z {
            6 => {
                let c = if arom {
                    if nh == 1 { 0.1581 } else if n_het > 0 { 0.10 } else { 0.136 }
                } else if tr {
                    0.10
                } else if nd > 0 {
                    if double_bonded_to(m, i, 8).is_some() {
                        // carbonyl: acids/esters/amides vs ketones/aldehydes
                        if n_het > 1 { -0.90 } else { -0.2783 }
                    } else if double_bonded_to(m, i, 7).is_some() {
                        0.0
                    } else {
                        0.10
                    }
                } else {
                    match (n_het, nh) {
                        (0, h) if h >= 2 => 0.1441,
                        (0, _) => 0.0,
                        (1, 3) => -0.2035,
                        (1, 2) => -0.2051,
                        (1, 1) => 0.1551,
                        (1, _) => -0.1444,
                        (2, 2) => -0.2783,
                        (2, 1) => 0.0017,
                        (2, _) => -0.0516,
                        (3, 1) => 0.0845,
                        (3, _) => 0.1193,
                        _ => -0.0967,
                    }
                };
                (c, 0.1230)
            }
            7 => {
                let c = if arom {
                    if nh > 0 { -0.5188 } else { -0.3239 }
                } else if at.charge > 0 {
                    if nh > 0 { -1.95 } else { -0.2 }
                } else if tr {
                    -0.1
                } else if nd > 0 {
                    -0.3
                } else {
                    match nh {
                        0 => -0.3187,
                        1 => -0.7096,
                        _ => -1.019,
                    }
                };
                (c, 0.2142)
            }
            8 => {
                let acid_like = nbrs.iter().any(|&n| {
                    matches!(m.atoms[n].z, 6 | 15 | 16)
                        && (double_bonded_to(m, n, 8).is_some() || double_bonded_to(m, n, 16).is_some())
                });
                let c = if arom {
                    -0.4195
                } else if at.charge < 0 {
                    -1.326
                } else if nd > 0 {
                    let cn = nbrs.first().copied();
                    match cn {
                        Some(c) if m.atoms[c].z == 15 => 0.0335,
                        Some(c) => {
                            let het = heavy_neighbors(m, c).iter().filter(|&&x| !matches!(m.atoms[x].z, 6)).count();
                            if m.atoms[c].aromatic { 0.1129 } else if het > 1 { 0.4833 } else { -0.1526 }
                        }
                        None => -0.1526,
                    }
                } else if nh > 0 {
                    -0.2893
                } else {
                    -0.0684
                };
                (c, if nh > 0 && acid_like { 0.2980 } else { -0.2677 })
            }
            15 => (0.8612, 0.1230),
            16 => (if arom { 0.6237 } else { 0.6482 }, 0.1230),
            9 => (0.4202, 0.0),
            17 => (0.6895, 0.0),
            35 => (0.8456, 0.0),
            53 => (0.8857, 0.0),
            _ => (0.0, 0.1230),
        };
        total += c_atom + nh as f64 * h_val;
    }
    total
}

/// Gasteiger–Marsili (a, b, c) parameters; None for hydrogen handled separately.
fn gm_params(z: u8, hyb: u8) -> (f64, f64, f64) {
    match z {
        1 => (7.17, 6.24, -0.56),
        6 => match hyb {
            1 => (10.39, 9.45, 0.73),
            2 => (8.79, 9.32, 1.51),
            _ => (7.98, 9.18, 1.88),
        },
        7 => match hyb {
            1 => (15.68, 11.70, -0.27),
            2 => (12.87, 11.15, 0.85),
            _ => (11.54, 10.82, 1.36),
        },
        8 => match hyb {
            2 | 1 => (17.07, 13.79, 0.47),
            _ => (14.18, 12.92, 1.39),
        },
        9 => (14.66, 13.85, 2.31),
        15 => (8.90, 8.24, 0.96),
        16 => (10.14, 9.13, 1.38),
        17 => (11.00, 9.69, 1.35),
        35 => (10.08, 8.47, 1.16),
        53 => (9.90, 7.96, 0.96),
        _ => (8.5, 8.5, 1.0),
    }
}

fn hybridization(m: &Molecule, a: AtomId) -> u8 {
    if has_triple(m, a) || n_double(m, a) >= 2 {
        1
    } else if n_double(m, a) == 1 || has_aromatic_bond(m, a) {
        2
    } else {
        3
    }
}

/// PEOE charges. Returns (charge of each atom, charge of each atom including the
/// charges of its implicit hydrogens).
pub fn gasteiger(m: &Molecule) -> (Vec<f64>, Vec<f64>) {
    let n = m.atoms.len();
    // nodes: atoms then virtual hydrogens
    let mut params: Vec<(f64, f64, f64)> = Vec::new();
    let mut q: Vec<f64> = Vec::new();
    for i in 0..n {
        let at = &m.atoms[i];
        params.push(gm_params(at.z, hybridization(m, i)));
        q.push(at.charge as f64);
    }
    let mut edges: Vec<(usize, usize)> = m.bonds.iter().map(|b| (b.a, b.b)).collect();
    let mut parent: Vec<usize> = (0..n).collect();
    for i in 0..n {
        if m.atoms[i].z == 0 {
            continue;
        }
        for _ in 0..m.implicit_h(i) {
            let id = params.len();
            params.push(gm_params(1, 1));
            q.push(0.0);
            parent.push(i);
            edges.push((i, id));
        }
    }
    let chi_plus: Vec<f64> = params
        .iter()
        .enumerate()
        .map(|(i, &(a, b, c))| if i >= n || m.atoms[i].z == 1 { 20.02 } else { a + b + c })
        .collect();
    for it in 1..=6 {
        let damp = 0.5f64.powi(it);
        let chi: Vec<f64> = params.iter().zip(&q).map(|(&(a, b, c), &x)| a + b * x + c * x * x).collect();
        let mut dq = vec![0.0; q.len()];
        for &(i, j) in &edges {
            let (lo, hi) = if chi[i] <= chi[j] { (i, j) } else { (j, i) };
            let t = (chi[hi] - chi[lo]) / chi_plus[lo] * damp;
            dq[lo] += t;
            dq[hi] -= t;
        }
        for (x, d) in q.iter_mut().zip(dq) {
            *x += d;
        }
    }
    let heavy: Vec<f64> = q[..n].to_vec();
    let mut lumped = heavy.clone();
    for (k, &p) in parent.iter().enumerate().skip(n) {
        lumped[p] += q[k];
    }
    (heavy, lumped)
}

/// Gasteiger partial charges (heavy atoms; implicit H not listed).
pub fn gasteiger_charges(m: &Molecule) -> Vec<f64> {
    gasteiger(m).0
}

fn coords(m: &Molecule) -> Vec<[f64; 3]> {
    let all3 = !m.atoms.is_empty() && m.atoms.iter().all(|a| a.pos3.is_some());
    m.atoms
        .iter()
        .map(|a| if all3 { a.pos3.unwrap() } else { [a.pos.x, a.pos.y, 0.0] })
        .collect()
}

/// Dipole (Debye) from lumped partial charges and the coordinates.
pub fn dipole_debye(m: &Molecule, lumped: &[f64]) -> f64 {
    if m.atoms.len() < 2 {
        return 0.0;
    }
    let xs = coords(m);
    let n = xs.len() as f64;
    let c = [
        xs.iter().map(|p| p[0]).sum::<f64>() / n,
        xs.iter().map(|p| p[1]).sum::<f64>() / n,
        xs.iter().map(|p| p[2]).sum::<f64>() / n,
    ];
    let mut d = [0.0; 3];
    for (p, &q) in xs.iter().zip(lumped) {
        for k in 0..3 {
            d[k] += q * (p[k] - c[k]);
        }
    }
    (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt() * E_ANGSTROM_IN_DEBYE
}
