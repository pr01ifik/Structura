//! Functional group perception by graph pattern matching (hydrogens implicit),
//! plus an order-independent canonical key (Weisfeiler–Lehman / Morgan hashing).
use serde::{Deserialize, Serialize};
use crate::chem::*;
use structura_core::{AtomId, BondOrder, Molecule};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum GroupKind {
    PrimaryAlcohol, SecondaryAlcohol, TertiaryAlcohol, Phenol,
    Aldehyde, Ketone, CarboxylicAcid, Carboxylate, Ester, Amide,
    PrimaryAmine, SecondaryAmine, TertiaryAmine, Ammonium,
    Ether, Hemiacetal, Acetal, Thiol, Thioester, Disulfide,
    PhosphateMonoester, PhosphateDiester, Phosphoanhydride,
    Alkene, Alkyne, AromaticRing, Halide, Nitrile, Imine,
}

impl GroupKind {
    /// French display name.
    pub fn label_fr(self) -> &'static str {
        format_kind(self)
    }
}

impl GroupKind {
    /// Display name in the requested language.
    pub fn label(self, lang: structura_core::Lang) -> &'static str {
        use GroupKind::*;
        match lang {
            structura_core::Lang::Fr => format_kind(self),
            structura_core::Lang::En => match self {
                PrimaryAlcohol => "Primary alcohol", SecondaryAlcohol => "Secondary alcohol", TertiaryAlcohol => "Tertiary alcohol",
                Phenol => "Phenol", Aldehyde => "Aldehyde", Ketone => "Ketone", CarboxylicAcid => "Carboxylic acid",
                Carboxylate => "Carboxylate", Ester => "Ester", Amide => "Amide", PrimaryAmine => "Primary amine",
                SecondaryAmine => "Secondary amine", TertiaryAmine => "Tertiary amine", Ammonium => "Ammonium",
                Ether => "Ether", Hemiacetal => "Hemiacetal", Acetal => "Acetal", Thiol => "Thiol", Thioester => "Thioester",
                Disulfide => "Disulfide", PhosphateMonoester => "Phosphate monoester", PhosphateDiester => "Phosphate diester",
                Phosphoanhydride => "Phosphoanhydride", Alkene => "Alkene", Alkyne => "Alkyne", AromaticRing => "Aromatic ring",
                Halide => "Halide", Nitrile => "Nitrile", Imine => "Imine",
            },
            structura_core::Lang::Es => match self {
                PrimaryAlcohol => "Alcohol primario", SecondaryAlcohol => "Alcohol secundario", TertiaryAlcohol => "Alcohol terciario",
                Phenol => "Fenol", Aldehyde => "Aldehído", Ketone => "Cetona", CarboxylicAcid => "Ácido carboxílico",
                Carboxylate => "Carboxilato", Ester => "Éster", Amide => "Amida", PrimaryAmine => "Amina primaria",
                SecondaryAmine => "Amina secundaria", TertiaryAmine => "Amina terciaria", Ammonium => "Amonio",
                Ether => "Éter", Hemiacetal => "Hemiacetal", Acetal => "Acetal", Thiol => "Tiol", Thioester => "Tioéster",
                Disulfide => "Disulfuro", PhosphateMonoester => "Monoéster de fosfato", PhosphateDiester => "Diéster de fosfato",
                Phosphoanhydride => "Fosfoanhídrido", Alkene => "Alqueno", Alkyne => "Alquino", AromaticRing => "Anillo aromático",
                Halide => "Haluro", Nitrile => "Nitrilo", Imine => "Imina",
            },
        }
    }
}

fn format_kind(k: GroupKind) -> &'static str {
    use GroupKind::*;
    match k {
        PrimaryAlcohol => "Alcool primaire", SecondaryAlcohol => "Alcool secondaire",
        TertiaryAlcohol => "Alcool tertiaire", Phenol => "Phénol", Aldehyde => "Aldéhyde",
        Ketone => "Cétone", CarboxylicAcid => "Acide carboxylique", Carboxylate => "Carboxylate",
        Ester => "Ester", Amide => "Amide", PrimaryAmine => "Amine primaire",
        SecondaryAmine => "Amine secondaire", TertiaryAmine => "Amine tertiaire",
        Ammonium => "Ammonium", Ether => "Éther", Hemiacetal => "Hémiacétal", Acetal => "Acétal",
        Thiol => "Thiol", Thioester => "Thioester", Disulfide => "Disulfure",
        PhosphateMonoester => "Phosphate monoester", PhosphateDiester => "Phosphate diester",
        Phosphoanhydride => "Phosphoanhydride", Alkene => "Alcène", Alkyne => "Alcyne",
        AromaticRing => "Cycle aromatique", Halide => "Halogénure", Nitrile => "Nitrile",
        Imine => "Imine",
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct FunctionalGroup {
    pub kind: GroupKind,
    /// All atoms of the group.
    pub atoms: Vec<AtomId>,
    /// The key (reactive) atom, e.g. the O of an alcohol, the C of a carbonyl.
    pub center: AtomId,
}

/// Single-bonded oxygen neighbours of an atom.
fn single_o(m: &Molecule, a: AtomId) -> Vec<AtomId> {
    m.bonds_of(a)
        .filter(|(_, b)| b.order == BondOrder::Single && m.atoms[b.other(a)].z == 8)
        .map(|(_, b)| b.other(a))
        .collect()
}

/// Oxygen with two heavy neighbours, no H, no charge (ether-like bridge).
fn bridging_o(m: &Molecule, o: AtomId) -> bool {
    m.atoms[o].z == 8 && m.atoms[o].charge == 0 && m.total_h(o) == 0 && heavy_neighbors(m, o).len() == 2 && !m.atoms[o].aromatic
}

fn other_nbr(m: &Molecule, o: AtomId, not: AtomId) -> Option<AtomId> {
    heavy_neighbors(m, o).into_iter().find(|&x| x != not)
}

/// Detects all [`GroupKind`]s in a molecule.
pub fn detect_groups(m: &Molecule) -> Vec<FunctionalGroup> {
    use GroupKind::*;
    let n = m.atoms.len();
    let rings = rings(m);
    let mut out: Vec<FunctionalGroup> = Vec::new();
    let mut push = |kind, atoms: Vec<AtomId>, center| out.push(FunctionalGroup { kind, atoms, center });

    // sp3 carbons that are (hemi)acetal centres
    let mut acetal_c = vec![false; n];
    let mut hemi_c = vec![false; n];
    for c in 0..n {
        let at = &m.atoms[c];
        if at.z != 6 || !only_single(m, c) {
            continue;
        }
        let os = single_o(m, c);
        let oh: Vec<_> = os.iter().copied().filter(|&o| m.total_h(o) > 0 && m.atoms[o].charge == 0 && heavy_neighbors(m, o).len() == 1).collect();
        let or: Vec<_> = os
            .iter()
            .copied()
            .filter(|&o| bridging_o(m, o) && other_nbr(m, o, c).map(|x| m.atoms[x].z == 6).unwrap_or(false))
            .collect();
        if !oh.is_empty() && !or.is_empty() {
            hemi_c[c] = true;
            push(Hemiacetal, vec![c, oh[0], or[0]], c);
        } else if or.len() >= 2 && oh.is_empty() {
            acetal_c[c] = true;
            push(Acetal, vec![c, or[0], or[1]], c);
        }
    }

    for a in 0..n {
        let at = &m.atoms[a];
        let nh = m.total_h(a);
        let hv = heavy_neighbors(m, a);
        match at.z {
            6 if !at.aromatic => {
                if let Some(o2) = double_bonded_to(m, a, 8) {
                    // carbonyl carbon
                    let mut hetero = false;
                    for (_, b) in m.bonds_of(a) {
                        let x = b.other(a);
                        if x == o2 || b.order != BondOrder::Single {
                            continue;
                        }
                        match m.atoms[x].z {
                            8 => {
                                hetero = true;
                                if m.atoms[x].charge < 0 {
                                    push(Carboxylate, vec![a, o2, x], a);
                                } else if m.total_h(x) > 0 {
                                    push(CarboxylicAcid, vec![a, o2, x], a);
                                } else if let Some(r) = other_nbr(m, x, a) {
                                    if m.atoms[r].z == 6 {
                                        push(Ester, vec![a, o2, x, r], a);
                                    }
                                }
                            }
                            7 => {
                                hetero = true;
                                push(Amide, vec![a, o2, x], a);
                            }
                            16 => {
                                hetero = true;
                                if let Some(r) = other_nbr(m, x, a) {
                                    if m.atoms[r].z == 6 {
                                        push(Thioester, vec![a, o2, x, r], a);
                                    }
                                }
                            }
                            _ => {}
                        }
                    }
                    if !hetero {
                        if nh > 0 {
                            push(Aldehyde, vec![a, o2], a);
                        } else if hv.len() == 3 {
                            push(Ketone, vec![a, o2], a);
                        }
                    }
                }
                if let Some(nn) = double_bonded_to(m, a, 7) {
                    if !m.atoms[nn].aromatic {
                        push(Imine, vec![a, nn], a);
                    }
                }
                if let Some((_, b)) = m.bonds_of(a).find(|(_, b)| b.order == BondOrder::Triple && m.atoms[b.other(a)].z == 7) {
                    push(Nitrile, vec![a, b.other(a)], a);
                }
                for (_, b) in m.bonds_of(a) {
                    let x = b.other(a);
                    if x > a && m.atoms[x].z == 6 && !m.atoms[x].aromatic {
                        match b.order {
                            BondOrder::Double => push(Alkene, vec![a, x], a),
                            BondOrder::Triple => push(Alkyne, vec![a, x], a),
                            _ => {}
                        }
                    }
                }
            }
            6 => {}
            8 if !at.aromatic && at.charge == 0 => {
                if nh > 0 && hv.len() == 1 {
                    let c = hv[0];
                    if m.atoms[c].z == 6 && n_double(m, a) == 0 {
                        if m.atoms[c].aromatic {
                            push(Phenol, vec![c, a], a);
                        } else if only_single(m, c) && !hemi_c[c] {
                            let nc = heavy_neighbors(m, c).iter().filter(|&&x| m.atoms[x].z == 6).count();
                            let kind = match nc {
                                0 | 1 => PrimaryAlcohol,
                                2 => SecondaryAlcohol,
                                _ => TertiaryAlcohol,
                            };
                            push(kind, vec![c, a], a);
                        }
                    }
                } else if bridging_o(m, a) && hv.iter().all(|&x| m.atoms[x].z == 6) {
                    let ok = hv.iter().all(|&c| !is_carbonyl(m, c) && !acetal_c[c] && !hemi_c[c]);
                    if ok {
                        push(Ether, vec![hv[0], a, hv[1]], a);
                    }
                }
            }
            7 if !at.aromatic => {
                let amide_like = hv.iter().any(|&x| {
                    m.atoms[x].z != 6
                        || double_bonded_to(m, x, 8).is_some()
                        || double_bonded_to(m, x, 16).is_some()
                        || double_bonded_to(m, x, 7).is_some()
                });
                if at.charge == 1 && only_single(m, a) && hv.len() as u32 + nh == 4 && hv.iter().all(|&x| m.atoms[x].z == 6) {
                    let mut atoms = vec![a];
                    atoms.extend(&hv);
                    push(Ammonium, atoms, a);
                } else if at.charge == 0 && only_single(m, a) && !amide_like {
                    let kind = match hv.len() {
                        1 => Some(PrimaryAmine),
                        2 => Some(SecondaryAmine),
                        3 => Some(TertiaryAmine),
                        _ => None,
                    };
                    if let Some(k) = kind {
                        let mut atoms = vec![a];
                        atoms.extend(&hv);
                        push(k, atoms, a);
                    }
                }
            }
            16 => {
                if nh > 0 && hv.len() == 1 && m.atoms[hv[0]].z == 6 {
                    push(Thiol, vec![a, hv[0]], a);
                }
                for &x in &hv {
                    if x > a && m.atoms[x].z == 16 {
                        push(Disulfide, vec![a, x], a);
                    }
                }
            }
            15 => {
                let mut n_c = 0;
                let mut atoms = vec![a];
                let mut has_terminal = false;
                for (_, b) in m.bonds_of(a) {
                    let o = b.other(a);
                    if m.atoms[o].z != 8 {
                        continue;
                    }
                    atoms.push(o);
                    if b.order == BondOrder::Double || m.atoms[o].charge < 0 || m.total_h(o) > 0 {
                        has_terminal = true;
                    } else if let Some(x) = other_nbr(m, o, a) {
                        match m.atoms[x].z {
                            6 => {
                                n_c += 1;
                                atoms.push(x);
                            }
                            15 => {
                                if x > a {
                                    push(Phosphoanhydride, vec![a, o, x], o);
                                }
                            }
                            _ => {}
                        }
                    }
                }
                let _ = has_terminal;
                if n_c == 1 {
                    push(PhosphateMonoester, atoms, a);
                } else if n_c >= 2 {
                    push(PhosphateDiester, atoms, a);
                }
            }
            z if is_halogen(z) => {
                if let Some(&c) = hv.first() {
                    if m.atoms[c].z == 6 {
                        push(Halide, vec![c, a], c);
                    }
                }
            }
            _ => {}
        }
    }
    for r in crate::chem::aromatic_rings(m, &rings) {
        let c = r[0];
        push(AromaticRing, r, c);
    }
    out
}

/// Count of groups of a given kind.
pub fn count_kind(groups: &[FunctionalGroup], kind: GroupKind) -> usize {
    groups.iter().filter(|g| g.kind == kind).count()
}

fn mix(a: u64, b: u64) -> u64 {
    let mut x = a ^ b.wrapping_mul(0x9E37_79B9_7F4A_7C15).wrapping_add(0x1234_5678_9ABC_DEF1);
    x = x.rotate_left(27).wrapping_mul(0x94D0_49BB_1331_11EB);
    x ^= x >> 31;
    x = x.wrapping_mul(0xBF58_476D_1CE4_E5B9);
    x ^ (x >> 29)
}

/// Canonical key of a molecular graph, identical for the same molecule whatever the
/// atom order (Morgan / Weisfeiler–Lehman iterated hashing of atom invariants:
/// element, charge, aromaticity, total H count, isotope, degree, bond orders).
/// Explicit terminal hydrogens are folded into the H count; stereochemistry and
/// coordinates are ignored. Format: `<formula>:<64-bit hash hex>`.
pub fn canonical_key(m: &Molecule) -> String {
    let n = m.atoms.len();
    let keep: Vec<bool> = (0..n)
        .map(|i| {
            let a = &m.atoms[i];
            !(a.z == 1 && m.degree(i) == 1 && m.neighbors(i).iter().all(|&x| m.atoms[x].z != 1))
        })
        .collect();
    let mut idx = vec![usize::MAX; n];
    let mut nodes = Vec::new();
    for i in 0..n {
        if keep[i] {
            idx[i] = nodes.len();
            nodes.push(i);
        }
    }
    let mut adj: Vec<Vec<(u64, usize)>> = vec![Vec::new(); nodes.len()];
    let mut nedges = 0u64;
    // bonds of aromatic rings count as aromatic whether written Kekulé or aromatic
    let mut arom_bond = std::collections::HashSet::new();
    if m.atoms.iter().any(|a| a.aromatic) {
        let rs = rings(m);
        for r in aromatic_rings(m, &rs) {
            for i in 0..r.len() {
                let (x, y) = (r[i], r[(i + 1) % r.len()]);
                arom_bond.insert((x.min(y), x.max(y)));
            }
        }
    }
    for b in &m.bonds {
        if keep[b.a] && keep[b.b] {
            let code = if arom_bond.contains(&(b.a.min(b.b), b.a.max(b.b))) {
                4
            } else {
                match b.order {
                    BondOrder::Single => 1,
                    BondOrder::Double => 2,
                    BondOrder::Triple => 3,
                    BondOrder::Aromatic => 4,
                }
            };
            adj[idx[b.a]].push((code, idx[b.b]));
            adj[idx[b.b]].push((code, idx[b.a]));
            nedges += 1;
        }
    }
    let mut h: Vec<u64> = nodes
        .iter()
        .enumerate()
        .map(|(k, &i)| {
            let a = &m.atoms[i];
            let mut x = mix(0xABCD, a.z as u64);
            x = mix(x, (a.charge as i64 + 16) as u64);
            x = mix(x, a.aromatic as u64);
            x = mix(x, m.total_h(i) as u64);
            x = mix(x, a.isotope.unwrap_or(0) as u64);
            x = mix(x, adj[k].len() as u64);
            if let Some(l) = &a.label {
                for byte in l.bytes() {
                    x = mix(x, byte as u64);
                }
            }
            x
        })
        .collect();
    let classes = |h: &[u64]| {
        let mut v = h.to_vec();
        v.sort_unstable();
        v.dedup();
        v.len()
    };
    let mut nc = classes(&h);
    for _ in 0..nodes.len().max(1) {
        let new: Vec<u64> = (0..nodes.len())
            .map(|k| {
                let mut nb: Vec<u64> = adj[k].iter().map(|&(c, j)| mix(c, h[j])).collect();
                nb.sort_unstable();
                nb.iter().fold(mix(h[k], 0x77), |acc, &x| mix(acc, x))
            })
            .collect();
        let c2 = classes(&new);
        h = new;
        if c2 <= nc {
            break;
        }
        nc = c2;
    }
    let mut sorted = h.clone();
    sorted.sort_unstable();
    let total = sorted.iter().fold(mix(nedges, nodes.len() as u64), |acc, &x| mix(acc, x));
    format!("{}:{:016x}", m.formula(), total)
}
