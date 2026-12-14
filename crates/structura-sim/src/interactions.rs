//! Probabilistic inter- and intramolecular non-covalent interactions.
//!
//! Physics used (energies in kJ/mol, distances in Å, k = 1389.35 kJ·Å/(mol·e²)):
//! * Screened Coulomb (Debye–Hückel): E = k q₁q₂/(ε r) · exp(−r/λ_D),
//!   λ_D = sqrt(ε ε₀ k_B T /(2 N_A e² I)).
//! * Ion–dipole: E = −k |q| μ /(ε r²) (aligned, ×0.7 orientational average).
//! * Keesom (orientation-averaged dipole–dipole): E = −(2/3) μ₁²μ₂² /((4πε₀ε)² k_B T r⁶).
//! * London dispersion: E = −(3/4) I α'₁ α'₂ / r⁶ (I ≈ 10 eV, α' polarizability volumes
//!   from additive bonded-atom increments, Miller 1990).
//! * H-bonds −5…−25 kJ/mol from donor/acceptor strengths (charge-assisted ones strongest),
//!   weakened in water by competition with the solvent.
//! * π–π stacking ≈ −10, cation–π ≈ −12 kJ/mol in water (larger in apolar media),
//!   hydrophobic effect ≈ −0.1 kJ/mol per Å² of buried non-polar surface.
//! * Protonation states from Henderson–Hasselbalch with typical pKa values
//!   (carboxylic acid 4.2, phosphate 1.5/6.7, amines 9.8–10.5, imidazole 6.0,
//!   guanidinium 12.5, phenol 10, thiol 8.3).
//! * Probability of a specific contact: Boltzmann two-state p = 1/(1+exp(ΔG/RT)) with
//!   ΔG = E + entropic penalty (−TΔS ≈ 0.0268 kJ/mol/K·T per frozen contact), multiplied by
//!   the availability (ionisation fraction) of the participating groups. Non-specific
//!   terms use the Boltzmann excess p = 1 − exp(−|E|/RT).
//! * Binding: ΔG_bind = Σ ⟨E⟩ over the best few mutually exclusive contacts (cap 1 + n_polar/3, ≤ 8)
//!   + non-specific terms + ΔG_assoc (0.08 kJ/mol/K·T ≈ 25 kJ/mol: translational/rotational
//!   entropy loss at 1 M) + 1 kJ/mol per extra contact; K_d = exp(ΔG/RT) mol/L;
//!   binding_probability = c/(c+K_d) at c = 1 mM. In water H-bonds are desolvation-limited (≈ −2…−4 kJ/mol net).
use crate::env::Environment;
use serde::{Deserialize, Serialize};
use crate::chem::*;
use crate::groups::{detect_groups, GroupKind};
use crate::properties::{dipole_debye, gasteiger, is_rotatable};
use crate::R_KJ;
use std::collections::HashMap;
use structura_core::{AtomId, Lang, Molecule};

macro_rules! tr3 {
    ($lang:expr, $en:literal, $fr:literal, $es:literal, $($arg:expr),* $(,)?) => {
        match $lang {
            Lang::En => format!($en, $($arg),*),
            Lang::Fr => format!($fr, $($arg),*),
            Lang::Es => format!($es, $($arg),*),
        }
    };
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum InteractionKind {
    HydrogenBond, IonicSaltBridge, IonDipole, DipoleDipole, VanDerWaals,
    PiStacking, CationPi, Hydrophobic, MetalCoordination,
}

impl InteractionKind {
    pub fn label_fr(self) -> &'static str {
        use InteractionKind::*;
        match self {
            HydrogenBond => "Liaison hydrogène", IonicSaltBridge => "Pont salin (ionique)",
            IonDipole => "Ion–dipôle", DipoleDipole => "Dipôle–dipôle (Keesom)",
            VanDerWaals => "Van der Waals (London)", PiStacking => "Empilement π",
            CationPi => "Cation–π", Hydrophobic => "Effet hydrophobe",
            MetalCoordination => "Coordination métallique",
        }
    }
}

impl InteractionKind {
    /// Display name in the requested language.
    pub fn label(self, lang: Lang) -> &'static str {
        use InteractionKind::*;
        match self {
            HydrogenBond => lang.pick("Hydrogen bond", "Liaison hydrogène", "Enlace de hidrógeno"),
            IonicSaltBridge => lang.pick("Salt bridge (ionic)", "Pont salin (ionique)", "Puente salino (iónico)"),
            IonDipole => lang.pick("Ion–dipole", "Ion–dipôle", "Ion–dipolo"),
            DipoleDipole => lang.pick("Dipole–dipole (Keesom)", "Dipôle–dipôle (Keesom)", "Dipolo–dipolo (Keesom)"),
            VanDerWaals => lang.pick("Van der Waals (London)", "Van der Waals (London)", "Van der Waals (London)"),
            PiStacking => lang.pick("π stacking", "Empilement π", "Apilamiento π"),
            CationPi => lang.pick("Cation–π", "Cation–π", "Catión–π"),
            Hydrophobic => lang.pick("Hydrophobic effect", "Effet hydrophobe", "Efecto hidrofóbico"),
            MetalCoordination => lang.pick("Metal coordination", "Coordination métallique", "Coordinación metálica"),
        }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Interaction {
    pub kind: InteractionKind,
    /// Atoms in molecule A (or the only molecule for intramolecular).
    pub atoms_a: Vec<AtomId>,
    /// Atoms in molecule B (same molecule for intramolecular).
    pub atoms_b: Vec<AtomId>,
    /// Typical interaction free energy, kJ/mol (negative = favourable).
    pub energy_kj: f64,
    /// Boltzmann probability that the interaction is formed at equilibrium, 0..1.
    pub probability: f64,
    pub explanation: String,
}

#[derive(Debug, Clone, PartialEq, Default, Serialize, Deserialize)]
pub struct InteractionReport {
    pub interactions: Vec<Interaction>,
    /// Sum of probability-weighted energies, kJ/mol.
    pub expected_energy_kj: f64,
    /// Probability that A and B form a bound complex at 1 mM (two-state, c/(c+Kd)).
    pub binding_probability: f64,
    /// Estimated dissociation constant, mol/L.
    pub kd_molar: f64,
}

/// Typical pKa of an aliphatic carboxylic acid (acetic acid 4.76).
const PKA_CARBOXYL: f64 = 4.76;
/// Reference ligand concentration for `binding_probability` (1 mM).
pub const REF_CONC_M: f64 = 1e-3;
const K_COULOMB: f64 = 1389.35;
const E_ANG_D: f64 = 4.803;
const IONIZATION_KJ: f64 = 964.85; // 10 eV

/// Fraction of an acid in its deprotonated (anionic) form at `ph`.
pub fn frac_deprotonated(pka: f64, ph: f64) -> f64 {
    1.0 / (1.0 + 10f64.powf(pka - ph))
}

/// Fraction of a base in its protonated (cationic) form at `ph`.
pub fn frac_protonated(pka: f64, ph: f64) -> f64 {
    1.0 / (1.0 + 10f64.powf(ph - pka))
}

/// Debye screening length (Å) for a 1:1 electrolyte.
pub fn debye_length_angstrom(env: &Environment) -> f64 {
    let eps0 = 8.854_187_8128e-12;
    let kb = crate::K_B;
    let na = 6.022_140_76e23;
    let e = 1.602_176_634e-19;
    let i = (env.ionic_strength * 1000.0).max(1e-9); // mol/m^3
    ((eps0 * env.dielectric.max(1.0) * kb * env.temperature_k) / (2.0 * na * e * e * i)).sqrt() * 1e10
}

fn boltz(dg: f64, rt: f64) -> f64 {
    1.0 / (1.0 + (dg / rt).clamp(-60.0, 60.0).exp())
}

fn mol_label(m: &Molecule) -> String {
    if m.name.is_empty() { m.formula() } else { m.name.clone() }
}

/// An ionisable / charged site with its expected (pH-dependent) charge.
#[derive(Debug, Clone, PartialEq)]
pub struct IonSite {
    pub atoms: Vec<AtomId>,
    /// Expected charge in e (negative for anions).
    pub charge: f64,
    pub label: &'static str,
    pub pka: Option<f64>,
}

#[derive(Debug, Clone)]
struct Donor {
    atom: AtomId,
    strength: f64,
    avail: f64,
    cap: usize,
}

#[derive(Debug, Clone)]
struct Acceptor {
    atom: AtomId,
    strength: f64,
    avail: f64,
    cap: usize,
}

struct Profile {
    donors: Vec<Donor>,
    acceptors: Vec<Acceptor>,
    sites: Vec<IonSite>,
    metals: Vec<(AtomId, f64)>,
    arom: Vec<Vec<AtomId>>,
    apolar: Vec<(AtomId, f64)>,
    polar_atoms: Vec<AtomId>,
    alpha: f64,
    radius: f64,
    mu_debye: f64,
    net_q: f64,
}

/// pKa of the conjugate acid by number of carbon substituents (NH3/NH4+ 9.25,
/// primary 10.4, secondary 10.5, tertiary 9.8, anilines 4.6).
fn amine_pka(n_subst: usize, aryl: bool) -> f64 {
    if aryl {
        return 4.6;
    }
    match n_subst {
        0 => 9.25,
        1 => 10.4,
        2 => 10.5,
        _ => 9.8,
    }
}

fn is_metal(z: u8) -> bool {
    matches!(z, 3 | 11 | 12 | 13 | 19 | 20 | 25 | 26 | 27 | 28 | 29 | 30 | 47 | 55 | 56)
}

/// Ionisation sites of a molecule at the pH of `env` (public for the GUI / reports).
pub fn ionization_sites(m: &Molecule, env: &Environment) -> Vec<IonSite> {
    profile(m, env).sites
}

fn profile(m: &Molecule, env: &Environment) -> Profile {
    let n = m.atoms.len();
    let ph = env.ph;
    let rings = rings(m);
    let groups = detect_groups(m);
    let mut handled = vec![false; n];
    let mut in_site = vec![false; n];
    let mut donors: Vec<Donor> = vec![];
    let mut acceptors: Vec<Acceptor> = vec![];
    let mut sites: Vec<IonSite> = vec![];
    let mut metals = vec![];

    // --- carboxylic acids / carboxylates (pKa 4.2)
    for g in groups.iter().filter(|g| matches!(g.kind, GroupKind::CarboxylicAcid | GroupKind::Carboxylate)) {
        let (o1, o2) = (g.atoms[1], g.atoms[2]);
        let q = frac_deprotonated(PKA_CARBOXYL, ph); // pH-driven, independent of the drawn protonation state
        sites.push(IonSite { atoms: vec![o1, o2], charge: -q, label: "carboxylate", pka: Some(PKA_CARBOXYL) });
        for o in [o1, o2] {
            handled[o] = true;
            in_site[o] = true;
            acceptors.push(Acceptor { atom: o, strength: 1.0 + 0.8 * q, avail: 1.0, cap: 2 });
        }
        donors.push(Donor { atom: o2, strength: 1.2, avail: 1.0 - q, cap: 1 });
    }
    // --- phosphates (pKa 1.5 / 6.7 / 12.3)
    for p in (0..n).filter(|&i| m.atoms[i].z == 15) {
        let mut term: Vec<AtomId> = vec![];
        let (mut n_neg, mut n_oh) = (0usize, 0usize);
        for (_, b) in m.bonds_of(p) {
            let o = b.other(p);
            if m.atoms[o].z != 8 {
                continue;
            }
            if m.atoms[o].charge < 0 {
                n_neg += 1;
                term.push(o);
            } else if b.order == structura_core::BondOrder::Double {
                term.push(o);
            } else if m.total_h(o) > 0 && heavy_neighbors(m, o).len() == 1 {
                n_oh += 1;
                term.push(o);
            }
        }
        if term.is_empty() {
            continue;
        }
        const PKAS: [f64; 3] = [1.5, 6.7, 12.3];
        // every single-bonded terminal O (drawn OH or O-) is ionised by pKa, not by drawing
        let n_ion = n_oh + n_neg;
        let mut q = 0.0;
        for k in 0..n_ion {
            q += frac_deprotonated(PKAS[k.min(2)], ph);
        }
        let share = q / term.len() as f64;
        sites.push(IonSite { atoms: term.clone(), charge: -q, label: "phosphate", pka: Some(PKAS[0]) });
        let h_loss = if n_ion > 0 { (q / n_ion as f64).clamp(0.0, 1.0) } else { 0.0 };
        for &o in &term {
            handled[o] = true;
            in_site[o] = true;
            acceptors.push(Acceptor { atom: o, strength: 1.0 + 0.8 * (2.0 * share).min(1.0), avail: 1.0, cap: 2 });
            if m.bonds_of(o).all(|(_, b)| b.order != structura_core::BondOrder::Double) {
                donors.push(Donor { atom: o, strength: 1.2, avail: 1.0 - h_loss, cap: 1 });
            }
        }
    }
    // --- amines (primary 10.4, secondary 10.5, tertiary 9.8), ammonium, guanidinium
    for g in &groups {
        match g.kind {
            GroupKind::PrimaryAmine | GroupKind::SecondaryAmine | GroupKind::TertiaryAmine => {
                let a = g.center;
                let aryl = heavy_neighbors(m, a).iter().any(|&x| m.atoms[x].aromatic);
                let pka = amine_pka(heavy_neighbors(m, a).len(), aryl);
                let q = frac_protonated(pka, ph);
                handled[a] = true;
                in_site[a] = true;
                sites.push(IonSite { atoms: vec![a], charge: q, label: "amine", pka: Some(pka) });
                acceptors.push(Acceptor { atom: a, strength: 1.0, avail: 1.0 - q, cap: 1 });
                let nh = m.total_h(a) as usize;
                if nh > 0 {
                    donors.push(Donor { atom: a, strength: 0.8 * (1.0 - q) + 1.7 * q, avail: 1.0, cap: nh });
                } else {
                    donors.push(Donor { atom: a, strength: 1.7, avail: q, cap: 1 });
                }
            }
            GroupKind::Ammonium => {
                let a = g.center;
                handled[a] = true;
                in_site[a] = true;
                let nh = m.total_h(a) as usize;
                if nh == 0 {
                    // quaternary ammonium: permanent charge
                    sites.push(IonSite { atoms: vec![a], charge: 1.0, label: "ammonium", pka: None });
                } else {
                    let pka = amine_pka(heavy_neighbors(m, a).len(), false);
                    let q = frac_protonated(pka, ph);
                    sites.push(IonSite { atoms: vec![a], charge: q, label: "ammonium", pka: Some(pka) });
                    acceptors.push(Acceptor { atom: a, strength: 1.0, avail: 1.0 - q, cap: 1 });
                    donors.push(Donor { atom: a, strength: 0.8 * (1.0 - q) + 1.7 * q, avail: 1.0, cap: nh });
                }
            }
            GroupKind::Phenol => {
                let o = g.center;
                let q = frac_deprotonated(10.0, ph);
                handled[o] = true;
                in_site[o] = true;
                sites.push(IonSite { atoms: vec![o], charge: -q, label: "phenolate", pka: Some(10.0) });
                donors.push(Donor { atom: o, strength: 1.1, avail: 1.0 - q, cap: 1 });
                acceptors.push(Acceptor { atom: o, strength: 0.8 + 0.8 * q, avail: 1.0, cap: 2 });
            }
            GroupKind::Thiol => {
                let s = g.center;
                let q = frac_deprotonated(8.3, ph);
                handled[s] = true;
                in_site[s] = true;
                sites.push(IonSite { atoms: vec![s], charge: -q, label: "thiolate", pka: Some(8.3) });
            }
            _ => {}
        }
    }
    // ammonia / ammonium without carbon substituents (pKa 9.25)
    let bare_n: Vec<AtomId> = (0..n).filter(|&i| m.atoms[i].z == 7 && !m.atoms[i].aromatic && !handled[i] && heavy_neighbors(m, i).is_empty() && m.atoms[i].charge >= 0).collect();
    for a in bare_n {
        let nh = m.total_h(a) as usize;
        let q = frac_protonated(9.25, ph);
        handled[a] = true;
        in_site[a] = true;
        sites.push(IonSite { atoms: vec![a], charge: q, label: "ammonium", pka: Some(9.25) });
        acceptors.push(Acceptor { atom: a, strength: 1.0, avail: 1.0 - q, cap: 1 });
        donors.push(Donor { atom: a, strength: 0.8 * (1.0 - q) + 1.7 * q, avail: 1.0, cap: nh.max(1) });
    }
    // guanidinium: C with three N neighbours, one double bond
    for c in (0..n).filter(|&i| m.atoms[i].z == 6 && !m.atoms[i].aromatic) {
        let ns = heavy_neighbors(m, c);
        if ns.len() == 3 && ns.iter().all(|&x| m.atoms[x].z == 7) && n_double(m, c) == 1 {
            let q = frac_protonated(12.5, ph);
            sites.push(IonSite { atoms: ns.clone(), charge: q, label: "guanidinium", pka: Some(12.5) });
            for &x in &ns {
                handled[x] = true;
                in_site[x] = true;
                let nh = m.total_h(x) as usize;
                if nh > 0 {
                    donors.push(Donor { atom: x, strength: 0.8 * (1.0 - q) + 1.7 * q, avail: 1.0, cap: nh });
                }
                acceptors.push(Acceptor { atom: x, strength: 0.9, avail: 1.0 - q, cap: 1 });
            }
        }
    }
    // imidazole (pKa 6.0): 5-ring with an aromatic pyridine-like n and an n-H
    for r in rings.iter().filter(|r| r.len() == 5) {
        let ns: Vec<AtomId> = r.iter().copied().filter(|&a| m.atoms[a].z == 7 && m.atoms[a].aromatic).collect();
        if ns.len() == 2 {
            let pyr = ns.iter().copied().find(|&a| m.total_h(a) == 0 && m.atoms[a].charge == 0 && m.degree(a) == 2);
            let nhn = ns.iter().copied().find(|&a| m.total_h(a) > 0 || m.atoms[a].charge > 0 || m.degree(a) == 3);
            if let (Some(p), Some(h)) = (pyr, nhn) {
                if handled[p] {
                    continue;
                }
                let q = frac_protonated(6.0, ph);
                sites.push(IonSite { atoms: vec![p, h], charge: q, label: "imidazole", pka: Some(6.0) });
                handled[p] = true;
                handled[h] = true;
                in_site[p] = true;
                in_site[h] = true;
                acceptors.push(Acceptor { atom: p, strength: 1.0, avail: 1.0 - q, cap: 1 });
                donors.push(Donor { atom: p, strength: 1.7, avail: q, cap: 1 });
                if m.total_h(h) > 0 {
                    donors.push(Donor { atom: h, strength: 0.9 * (1.0 - q) + 1.7 * q, avail: 1.0, cap: 1 });
                }
            }
        }
    }
    // --- remaining atoms
    for a in 0..n {
        if handled[a] {
            continue;
        }
        let at = &m.atoms[a];
        let nh = m.total_h(a) as usize;
        let hv = heavy_neighbors(m, a);
        match at.z {
            8 => {
                if at.charge < 0 {
                    let nitro = hv.iter().any(|&x| m.atoms[x].charge > 0);
                    if !nitro {
                        sites.push(IonSite { atoms: vec![a], charge: -1.0, label: "anion", pka: None });
                        in_site[a] = true;
                    }
                    acceptors.push(Acceptor { atom: a, strength: if nitro { 0.9 } else { 1.8 }, avail: 1.0, cap: 2 });
                } else if n_double(m, a) > 0 {
                    acceptors.push(Acceptor { atom: a, strength: 1.0, avail: 1.0, cap: 2 });
                } else if nh > 0 {
                    donors.push(Donor { atom: a, strength: 1.0, avail: 1.0, cap: nh });
                    acceptors.push(Acceptor { atom: a, strength: 0.8, avail: 1.0, cap: 2 });
                } else {
                    let s = if at.aromatic { 0.3 } else { 0.5 };
                    acceptors.push(Acceptor { atom: a, strength: s, avail: 1.0, cap: 2 });
                }
            }
            7 => {
                if at.charge > 0 {
                    if nh > 0 {
                        donors.push(Donor { atom: a, strength: 1.7, avail: 1.0, cap: nh });
                    }
                    sites.push(IonSite { atoms: vec![a], charge: at.charge as f64, label: "cation", pka: None });
                    in_site[a] = true;
                } else if at.aromatic {
                    if nh > 0 {
                        donors.push(Donor { atom: a, strength: 0.9, avail: 1.0, cap: nh });
                    } else if m.degree(a) == 2 {
                        acceptors.push(Acceptor { atom: a, strength: 1.0, avail: 1.0, cap: 1 });
                    }
                } else {
                    let acyl = hv.iter().any(|&x| {
                        double_bonded_to(m, x, 8).is_some() || double_bonded_to(m, x, 16).is_some() || m.atoms[x].aromatic
                    });
                    if has_triple(m, a) {
                        acceptors.push(Acceptor { atom: a, strength: 0.5, avail: 1.0, cap: 1 });
                    } else if n_double(m, a) > 0 {
                        acceptors.push(Acceptor { atom: a, strength: 0.9, avail: 1.0, cap: 1 });
                        if nh > 0 {
                            donors.push(Donor { atom: a, strength: 0.8, avail: 1.0, cap: nh });
                        }
                    } else {
                        if nh > 0 {
                            donors.push(Donor { atom: a, strength: if acyl { 0.9 } else { 0.8 }, avail: 1.0, cap: nh });
                        }
                        if !acyl {
                            acceptors.push(Acceptor { atom: a, strength: 0.9, avail: 1.0, cap: 1 });
                        }
                    }
                }
            }
            z if at.charge != 0 && (is_metal(z) || is_halogen(z) || z == 16) => {
                sites.push(IonSite { atoms: vec![a], charge: at.charge as f64, label: if at.charge > 0 { "cation" } else { "anion" }, pka: None });
                in_site[a] = true;
                if at.charge > 0 {
                    metals.push((a, at.charge as f64));
                } else {
                    acceptors.push(Acceptor { atom: a, strength: 1.2, avail: 1.0, cap: 3 });
                }
            }
            _ => {}
        }
    }
    let formal_rest: f64 = (0..n).filter(|&i| !in_site[i]).map(|i| m.atoms[i].charge as f64).sum();
    let net_q = sites.iter().map(|s| s.charge).sum::<f64>() + formal_rest;

    // --- geometry-independent size, polarizability, apolar surface
    let heavy = m.atoms.iter().filter(|a| a.z > 1).count();
    let hcount: u32 = (0..n).map(|i| m.total_h(i)).sum::<u32>() + m.atoms.iter().filter(|a| a.z == 1).count() as u32;
    let vol = 16.0 * heavy as f64 + 6.0 * hcount as f64;
    let radius = (3.0 * vol.max(10.0) / (4.0 * std::f64::consts::PI)).cbrt();
    let mut alpha = 0.387 * hcount as f64;
    let mut apolar = vec![];
    for (i, at) in m.atoms.iter().enumerate() {
        alpha += match at.z {
            1 => 0.0,
            6 => if at.aromatic { 1.35 } else { 1.061 },
            7 => 0.96,
            8 => 0.637,
            9 => 0.296,
            15 => 3.0,
            16 => 2.2,
            17 => 2.18,
            35 => 3.05,
            53 => 5.35,
            0 => 0.0,
            _ => 1.0,
        };
        if at.z == 6 {
            let nh = m.total_h(i);
            let mut area = if at.aromatic {
                if nh > 0 { 17.0 } else { 6.0 }
            } else {
                match nh { 0 => 6.0, 1 => 12.0, 2 => 18.0, _ => 24.0 }
            };
            if heavy_neighbors(m, i).iter().any(|&x| !matches!(m.atoms[x].z, 6)) {
                area *= 0.5;
            }
            if is_carbonyl(m, i) || at.charge != 0 {
                area *= 0.3;
            }
            apolar.push((i, area));
        }
    }
    // polarity
    let (_, lumped) = gasteiger(m);
    let mu = if m.has_coords() && m.atoms.len() > 1 {
        dipole_debye(m, &lumped)
    } else {
        // topological estimate: RMS bond-dipole sum with a 0.8 Å arm
        E_ANG_D * 0.8 * lumped.iter().map(|q| q * q).sum::<f64>().sqrt()
    };
    let mut pol: Vec<(AtomId, f64)> = lumped.iter().enumerate().map(|(i, q)| (i, q.abs())).filter(|(_, q)| *q > 0.1).collect();
    pol.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap_or(std::cmp::Ordering::Equal));
    let polar_atoms = pol.iter().take(4).map(|x| x.0).collect();
    Profile {
        donors,
        acceptors,
        sites,
        metals,
        arom: aromatic_rings(m, &rings),
        apolar,
        polar_atoms,
        alpha,
        radius,
        mu_debye: mu,
        net_q,
    }
}

#[derive(Debug, Clone)]
struct HbCand {
    e: f64,
    avail: f64,
    d_in_a: bool,
    d: AtomId,
    x: AtomId,
    d_strength: f64,
    x_strength: f64,
}

/// Net H-bond free energy in the medium: intrinsic −5…−25 kJ/mol, weakened by solvent
/// competition (×0.75 in water) plus a desolvation penalty of ≈ 6 kJ/mol in water (reduced to
/// 40 % for charge-assisted bonds), so neutral O–H···O contacts end up at ≈ −2…−4 kJ/mol.
fn hb_energy(sd: f64, sa: f64, eps: f64) -> f64 {
    let water = ((eps - 10.0) / 68.0).clamp(0.0, 1.0);
    let desolv = 6.0 * water * if sd >= 1.5 || sa >= 1.5 { 0.4 } else { 1.0 };
    (-12.0 * sd * sa).clamp(-25.0, -5.0) * solv_factor(eps) + desolv
}

fn hb_kind(sd: f64, sa: f64, lang: Lang) -> &'static str {
    match (sd >= 1.5, sa >= 1.5) {
        (true, true) => lang.pick("charge-assisted hydrogen bond (ion–ion)", "pont hydrogène assisté par charges (ion–ion)", "enlace de hidrógeno asistido por cargas (ion–ion)"),
        (true, false) => lang.pick("hydrogen bond assisted by a cationic donor", "liaison hydrogène assistée par un donneur cationique", "enlace de hidrógeno asistido por un donante catiónico"),
        (false, true) => lang.pick("hydrogen bond assisted by an anionic acceptor", "liaison hydrogène assistée par un accepteur anionique", "enlace de hidrógeno asistido por un aceptor aniónico"),
        _ => lang.pick("neutral hydrogen bond", "liaison hydrogène neutre", "enlace de hidrógeno neutro"),
    }
}

/// Localised name of an ionisation-site type.
fn site_lbl(label: &str, lang: Lang) -> &'static str {
    match label {
        "carboxylate" => lang.pick("carboxylate", "carboxylate", "carboxilato"),
        "phosphate" => lang.pick("phosphate", "phosphate", "fosfato"),
        "amine" => lang.pick("amine", "amine", "amina"),
        "ammonium" => lang.pick("ammonium", "ammonium", "amonio"),
        "phenolate" => lang.pick("phenolate", "phénolate", "fenolato"),
        "thiolate" => lang.pick("thiolate", "thiolate", "tiolato"),
        "guanidinium" => lang.pick("guanidinium", "guanidinium", "guanidinio"),
        "imidazole" => lang.pick("imidazole", "imidazole", "imidazol"),
        "cation" => lang.pick("cation", "cation", "catión"),
        "anion" => lang.pick("anion", "anion", "anión"),
        _ => "?",
    }
}

/// Greedy capacity-limited matching, strongest first.
fn match_hbonds(mut c: Vec<HbCand>, da: &Profile, db: &Profile) -> Vec<HbCand> {
    c.sort_by(|a, b| a.e.partial_cmp(&b.e).unwrap_or(std::cmp::Ordering::Equal));
    let mut used: HashMap<(bool, bool, AtomId), usize> = HashMap::new();
    let mut out = vec![];
    for h in c {
        let (dp, xp) = if h.d_in_a { (da, db) } else { (db, da) };
        let dcap = dp.donors.iter().find(|d| d.atom == h.d).map(|d| d.cap).unwrap_or(1);
        let xcap = xp.acceptors.iter().find(|x| x.atom == h.x).map(|x| x.cap).unwrap_or(1);
        let kd = (h.d_in_a, true, h.d);
        let kx = (!h.d_in_a, false, h.x);
        let ud = *used.get(&kd).unwrap_or(&0);
        let ux = *used.get(&kx).unwrap_or(&0);
        if h.e < 0.0 && ud < dcap && ux < xcap {
            used.insert(kd, ud + 1);
            used.insert(kx, ux + 1);
            out.push(h);
        }
    }
    out
}

fn hb_candidates(pd: &Profile, px: &Profile, d_in_a: bool, eps: f64, same_mol: bool) -> Vec<HbCand> {
    let mut v = vec![];
    for d in &pd.donors {
        if d.avail < 0.02 {
            continue;
        }
        for x in &px.acceptors {
            if x.avail < 0.02 || (same_mol && x.atom == d.atom) {
                continue;
            }
            v.push(HbCand {
                e: hb_energy(d.strength, x.strength, eps),
                avail: d.avail * x.avail,
                d_in_a,
                d: d.atom,
                x: x.atom,
                d_strength: d.strength,
                x_strength: x.strength,
            });
        }
    }
    v
}

fn coulomb(qa: f64, qb: f64, r: f64, eps: f64, lambda: f64) -> f64 {
    K_COULOMB * qa * qb / (eps * r) * (-r / lambda).exp()
}

fn solv_factor(eps: f64) -> f64 {
    1.0 - 0.25 * ((eps - 2.0) / 76.4).clamp(0.0, 1.0)
}

/// Non-covalent interactions between two molecules.
pub fn analyze_pair(a: &Molecule, b: &Molecule, env: &Environment) -> InteractionReport {
    if a.atoms.is_empty() || b.atoms.is_empty() {
        return InteractionReport { kd_molar: f64::INFINITY, ..Default::default() };
    }
    let pa = profile(a, env);
    let pb = profile(b, env);
    let t = env.temperature_k;
    let rt = R_KJ * t;
    let eps = env.dielectric.max(1.0);
    let lambda = debye_length_angstrom(env);
    let pen = 0.0268 * t;
    let (na, nb) = (mol_label(a), mol_label(b));
    let mut list: Vec<Interaction> = vec![];
    let mut sum_e = 0.0; // expected energy entering ΔG_bind
    // net contributions of specific contacts, only the best few can coexist (see below)
    let mut contacts: Vec<f64> = vec![];

    // 1. hydrogen bonds
    let mut c = hb_candidates(&pa, &pb, true, eps, false);
    c.extend(hb_candidates(&pb, &pa, false, eps, false));
    for h in match_hbonds(c, &pa, &pb) {
        let p = boltz(h.e + pen, rt) * h.avail;
        let (ma, mb) = if h.d_in_a { (a, b) } else { (b, a) };
        let (nd, nx) = if h.d_in_a { (&na, &nb) } else { (&nb, &na) };
        let expl = tr3!(env.lang, "{} between donor {} of {} and acceptor {} of {}: ΔH ≈ {:.1} kJ/mol, entropic penalty +{:.1} kJ/mol, availability (pH {:.1}) {:.0} %, probability {:.0} %.", "{} entre le donneur {} de {} et l'accepteur {} de {} : ΔH ≈ {:.1} kJ/mol, pénalité entropique +{:.1} kJ/mol, disponibilité (pH {:.1}) {:.0} %, probabilité {:.0} %.", "{} entre el donante {} de {} y el aceptor {} de {}: ΔH ≈ {:.1} kJ/mol, penalización entrópica +{:.1} kJ/mol, disponibilidad (pH {:.1}) {:.0} %, probabilidad {:.0} %.",
            hb_kind(h.d_strength, h.x_strength, env.lang),
            atom_label(ma, h.d), nd, atom_label(mb, h.x), nx, h.e, pen, env.ph, h.avail * 100.0, p * 100.0
        );
        contacts.push(h.e * h.avail);
        let (aa, ab) = if h.d_in_a { (h.d, h.x) } else { (h.x, h.d) };
        list.push(Interaction { kind: InteractionKind::HydrogenBond, atoms_a: vec![aa], atoms_b: vec![ab], energy_kj: h.e, probability: p, explanation: expl });
    }

    // 2. ion pairs (screened Coulomb) and repulsion
    let r_ion = 2.8;
    let mut ion_c: Vec<(f64, usize, usize)> = vec![];
    let mut repulsion = 0.0;
    for (i, sa) in pa.sites.iter().enumerate() {
        for (j, sb) in pb.sites.iter().enumerate() {
            if sa.charge.abs() < 0.02 || sb.charge.abs() < 0.02 {
                continue;
            }
            let e = coulomb(sa.charge, sb.charge, r_ion, eps, lambda);
            if e < 0.0 {
                ion_c.push((e, i, j));
            } else {
                repulsion += e;
            }
        }
    }
    ion_c.sort_by(|x, y| x.0.partial_cmp(&y.0).unwrap_or(std::cmp::Ordering::Equal));
    let (mut ua, mut ub) = (vec![false; pa.sites.len()], vec![false; pb.sites.len()]);
    for (e, i, j) in ion_c {
        if ua[i] || ub[j] {
            continue;
        }
        ua[i] = true;
        ub[j] = true;
        let (sa, sb) = (&pa.sites[i], &pb.sites[j]);
        let avail = sa.charge.abs().min(1.0) * sb.charge.abs().min(1.0);
        let p = boltz(e + pen, rt) * avail;
        let expl = tr3!(env.lang, "Salt bridge {} ({:+.2} e) of {} / {} ({:+.2} e) of {}: E = k·q₁q₂/(ε·r)·exp(−r/λD) with ε = {:.1}, r = {:.1} Å, λD = {:.1} Å (ionic strength {:.2} M) → {:.1} kJ/mol; ionised fraction at pH {:.1}: {:.0} %, probability {:.0} %.", "Pont salin {} ({:+.2} e) de {} / {} ({:+.2} e) de {} : E = k·q₁q₂/(ε·r)·exp(−r/λD) avec ε = {:.1}, r = {:.1} Å, λD = {:.1} Å (force ionique {:.2} M) → {:.1} kJ/mol ; fraction ionisée au pH {:.1} : {:.0} %, probabilité {:.0} %.", "Puente salino {} ({:+.2} e) de {} / {} ({:+.2} e) de {}: E = k·q₁q₂/(ε·r)·exp(−r/λD) con ε = {:.1}, r = {:.1} Å, λD = {:.1} Å (fuerza iónica {:.2} M) → {:.1} kJ/mol; fracción ionizada a pH {:.1}: {:.0} %, probabilidad {:.0} %.",
            site_lbl(sa.label, env.lang), sa.charge, na, site_lbl(sb.label, env.lang), sb.charge, nb, eps, r_ion, lambda, env.ionic_strength, e, env.ph, avail * 100.0, p * 100.0
        );
        sum_e += e * avail; // long-range electrostatics, not capped
        list.push(Interaction { kind: InteractionKind::IonicSaltBridge, atoms_a: sa.atoms.clone(), atoms_b: sb.atoms.clone(), energy_kj: e, probability: p, explanation: expl });
    }
    sum_e += repulsion;

    let r_c = pa.radius + pb.radius;
    let nonspec = |e: f64| 1.0 - (-(e.abs()) / rt).exp();

    // 3. ion–dipole
    for (pi, pj, ni, nj, flip) in [(&pa, &pb, &na, &nb, false), (&pb, &pa, &nb, &na, true)] {
        if pi.net_q.abs() >= 0.3 && pj.mu_debye >= 0.5 {
            let r = pi.radius + pj.radius;
            let e = -0.7 * K_COULOMB * pi.net_q.abs() * (pj.mu_debye / E_ANG_D) / (eps * r * r);
            if e.abs() > 0.05 {
                let ion_atoms: Vec<AtomId> = pi.sites.iter().flat_map(|s| s.atoms.clone()).collect();
                let (aa, ab) = if flip { (pj.polar_atoms.clone(), ion_atoms) } else { (ion_atoms, pj.polar_atoms.clone()) };
                sum_e += e;
                list.push(Interaction {
                    kind: InteractionKind::IonDipole,
                    atoms_a: aa,
                    atoms_b: ab,
                    energy_kj: e,
                    probability: nonspec(e),
                    explanation: tr3!(env.lang, "Ion–dipole: net charge {:+.2} e of {} with the dipole ({:.2} D) of {} at r = {:.1} Å, ε = {:.1}: E = −k|q|μ/(ε r²) ≈ {:.2} kJ/mol.", "Ion–dipôle : charge nette {:+.2} e de {} avec le dipôle ({:.2} D) de {} à r = {:.1} Å, ε = {:.1} : E = −k|q|μ/(ε r²) ≈ {:.2} kJ/mol.", "Ion–dipolo: carga neta {:+.2} e de {} con el dipolo ({:.2} D) de {} a r = {:.1} Å, ε = {:.1}: E = −k|q|μ/(ε r²) ≈ {:.2} kJ/mol.", pi.net_q, ni, pj.mu_debye, nj, r, eps, e),
                });
            }
        }
    }
    // 4. Keesom dipole–dipole
    if pa.mu_debye >= 0.5 && pb.mu_debye >= 0.5 {
        let (ma, mb) = (pa.mu_debye / E_ANG_D, pb.mu_debye / E_ANG_D);
        let e = -(2.0 / 3.0) * K_COULOMB * K_COULOMB * ma * ma * mb * mb / (rt * r_c.powi(6) * eps * eps);
        if e.abs() > 0.02 {
            sum_e += e;
            list.push(Interaction {
                kind: InteractionKind::DipoleDipole,
                atoms_a: pa.polar_atoms.clone(),
                atoms_b: pb.polar_atoms.clone(),
                energy_kj: e,
                probability: nonspec(e),
                explanation: tr3!(env.lang, "Dipole–dipole (Keesom) between {} ({:.2} D) and {} ({:.2} D): E = −(2/3)μ₁²μ₂²/((4πε₀ε)² kT r⁶) at T = {:.0} K, r = {:.1} Å, ε = {:.1} → {:.2} kJ/mol (decreases as 1/T).", "Dipôle–dipôle (Keesom) entre {} ({:.2} D) et {} ({:.2} D) : E = −(2/3)μ₁²μ₂²/((4πε₀ε)² kT r⁶) à T = {:.0} K, r = {:.1} Å, ε = {:.1} → {:.2} kJ/mol (décroît en 1/T).", "Dipolo–dipolo (Keesom) entre {} ({:.2} D) y {} ({:.2} D): E = −(2/3)μ₁²μ₂²/((4πε₀ε)² kT r⁶) a T = {:.0} K, r = {:.1} Å, ε = {:.1} → {:.2} kJ/mol (decrece como 1/T).", na, pa.mu_debye, nb, pb.mu_debye, t, r_c, eps, e),
            });
        }
    }
    // 5. London dispersion
    {
        let e = (-0.75 * IONIZATION_KJ * pa.alpha * pb.alpha / r_c.powi(6)).max(-30.0);
        if e.abs() > 0.02 {
            sum_e += e;
            list.push(Interaction {
                kind: InteractionKind::VanDerWaals,
                atoms_a: (0..a.atoms.len()).filter(|&i| a.atoms[i].z > 1).collect(),
                atoms_b: (0..b.atoms.len()).filter(|&i| b.atoms[i].z > 1).collect(),
                energy_kj: e,
                probability: nonspec(e),
                explanation: tr3!(env.lang, "London dispersion: polarizabilities α' = {:.1} Å³ ({}) and {:.1} Å³ ({}), r = {:.1} Å: E = −¾·I·α'₁α'₂/r⁶ ≈ {:.2} kJ/mol.", "Dispersion de London : polarisabilités α' = {:.1} Å³ ({}) et {:.1} Å³ ({}), r = {:.1} Å : E = −¾·I·α'₁α'₂/r⁶ ≈ {:.2} kJ/mol.", "Dispersión de London: polarizabilidades α' = {:.1} Å³ ({}) y {:.1} Å³ ({}), r = {:.1} Å: E = −¾·I·α'₁α'₂/r⁶ ≈ {:.2} kJ/mol.", pa.alpha, na, pb.alpha, nb, r_c, e),
            });
        }
    }
    // 6. π–π stacking (greedy ring pairing)
    let mut used_b = vec![false; pb.arom.len()];
    for ra in &pa.arom {
        let best = (0..pb.arom.len()).find(|&j| !used_b[j]);
        if let Some(j) = best {
            used_b[j] = true;
            let rb = &pb.arom[j];
            let hetero = ra.iter().chain(rb.iter()).any(|&x| x < a.atoms.len() && false) || ra.iter().any(|&x| a.atoms[x].z != 6) || rb.iter().any(|&x| b.atoms[x].z != 6);
            let e = -10.0 * if hetero { 1.2 } else { 1.0 };
            let p = boltz(e + pen, rt);
            contacts.push(e);
            list.push(Interaction {
                kind: InteractionKind::PiStacking,
                atoms_a: ra.clone(),
                atoms_b: rb.clone(),
                energy_kj: e,
                probability: p,
                explanation: tr3!(env.lang, "π–π stacking between an aromatic ring of {} ({} atoms) and one of {} ({} atoms), parallel-displaced: E ≈ {:.1} kJ/mol, entropic penalty +{:.1} kJ/mol, probability {:.0} %.", "Empilement π–π entre un cycle aromatique de {} ({} atomes) et un de {} ({} atomes), décalé-parallèle : E ≈ {:.1} kJ/mol, pénalité entropique +{:.1} kJ/mol, probabilité {:.0} %.", "Apilamiento π–π entre un anillo aromático de {} ({} átomos) y uno de {} ({} átomos), paralelo desplazado: E ≈ {:.1} kJ/mol, penalización entrópica +{:.1} kJ/mol, probabilidad {:.0} %.", na, ra.len(), nb, rb.len(), e, pen, p * 100.0),
            });
        }
    }
    // 7. cation–π
    for (cat, ar, nc, nr, flip) in [(&pa, &pb, &na, &nb, false), (&pb, &pa, &nb, &na, true)] {
        for s in cat.sites.iter().filter(|s| s.charge > 0.2 && site_lbl(s.label, env.lang) != "cation métallique") {
            if let Some(ring) = ar.arom.first() {
                let enh = 1.0 + 3.0 * (1.0 - ((eps - 2.0) / 76.4).clamp(0.0, 1.0));
                let e = -12.0 * s.charge.min(1.0) * enh;
                let p = boltz(e + pen, rt) * s.charge.min(1.0);
                contacts.push(e * s.charge.min(1.0));
                let (aa, ab) = if flip { (ring.clone(), s.atoms.clone()) } else { (s.atoms.clone(), ring.clone()) };
                list.push(Interaction {
                    kind: InteractionKind::CationPi,
                    atoms_a: aa,
                    atoms_b: ab,
                    energy_kj: e,
                    probability: p,
                    explanation: tr3!(env.lang, "Cation–π: {} group ({:+.2} e at pH {:.1}) of {} against the aromatic ring of {}: E ≈ {:.1} kJ/mol (stronger outside water), probability {:.0} %.", "Cation–π : groupe {} ({:+.2} e au pH {:.1}) de {} contre le cycle aromatique de {} : E ≈ {:.1} kJ/mol (amplifié hors de l'eau), probabilité {:.0} %.", "Catión–π: grupo {} ({:+.2} e a pH {:.1}) de {} frente al anillo aromático de {}: E ≈ {:.1} kJ/mol (más fuerte fuera del agua), probabilidad {:.0} %.", site_lbl(s.label, env.lang), s.charge, env.ph, nc, nr, e, p * 100.0),
                });
            }
        }
    }
    // 8. hydrophobic effect
    {
        let (aa, ab): (f64, f64) = (pa.apolar.iter().map(|x| x.1).sum(), pb.apolar.iter().map(|x| x.1).sum());
        let buried = 0.4 * aa.min(ab);
        let water = ((eps - 10.0) / 68.0).clamp(0.0, 1.0);
        let e = -0.1 * buried * water;
        if e < -0.2 {
            sum_e += e;
            list.push(Interaction {
                kind: InteractionKind::Hydrophobic,
                atoms_a: pa.apolar.iter().map(|x| x.0).collect(),
                atoms_b: pb.apolar.iter().map(|x| x.0).collect(),
                energy_kj: e,
                probability: nonspec(e),
                explanation: tr3!(env.lang, "Hydrophobic effect: estimated non-polar surface {:.0} Å² ({}) and {:.0} Å² ({}), ≈ {:.0} Å² buried × −0.1 kJ/mol/Å² → {:.1} kJ/mol (polar solvent, ε = {:.1}).", "Effet hydrophobe : surface apolaire estimée {:.0} Å² ({}) et {:.0} Å² ({}), ≈ {:.0} Å² enfouis × −0,1 kJ/mol/Å² → {:.1} kJ/mol (solvant polaire, ε = {:.1}).", "Efecto hidrofóbico: superficie apolar estimada {:.0} Å² ({}) y {:.0} Å² ({}), ≈ {:.0} Å² enterrados × −0,1 kJ/mol/Å² → {:.1} kJ/mol (disolvente polar, ε = {:.1}).", aa, na, ab, nb, buried, e, eps),
            });
        }
    }
    // 9. metal coordination
    for (mc, ml, nmc, nml, flip) in [(&pa, &pb, &na, &nb, false), (&pb, &pa, &nb, &na, true)] {
        for &(ion, q) in &mc.metals {
            let mut ligs: Vec<&Acceptor> = ml.acceptors.iter().filter(|x| x.avail > 0.05).collect();
            ligs.sort_by(|x, y| y.strength.partial_cmp(&x.strength).unwrap_or(std::cmp::Ordering::Equal));
            for l in ligs.into_iter().take(4) {
                let e = -(10.0 + 8.0 * (q - 1.0)) * l.strength;
                let p = boltz(e + pen, rt) * l.avail;
                contacts.push(e * l.avail);
                let (aa, ab) = if flip { (vec![l.atom], vec![ion]) } else { (vec![ion], vec![l.atom]) };
                list.push(Interaction {
                    kind: InteractionKind::MetalCoordination,
                    atoms_a: aa,
                    atoms_b: ab,
                    energy_kj: e,
                    probability: p,
                    explanation: tr3!(env.lang, "Coordination: ion {:+} of {} bound to a donor ligand of {}: E ≈ {:.1} kJ/mol, probability {:.0} %.", "Coordination : ion {:+} de {} lié à un ligand donneur de {} : E ≈ {:.1} kJ/mol, probabilité {:.0} %.", "Coordinación: ion {:+} de {} unido a un ligando donador de {}: E ≈ {:.1} kJ/mol, probabilidad {:.0} %.", q as i32, nmc, nml, e, p * 100.0),
                });
            }
        }
    }

    // binding free energy
    // contacts are mutually exclusive per atom (matching above) and geometrically limited:
    // a few for small molecules, more for large ones (polar-surface overlap proxy)
    let npol = |p: &Profile| {
        let mut v: Vec<AtomId> = p.donors.iter().map(|d| d.atom).chain(p.acceptors.iter().map(|x| x.atom)).collect();
        v.sort_unstable();
        v.dedup();
        v.len() + 3 * p.arom.len()
    };
    let cap = (1 + npol(&pa).min(npol(&pb)) / 3).clamp(1, 8);
    contacts.sort_by(|x, y| x.partial_cmp(y).unwrap_or(std::cmp::Ordering::Equal));
    let taken: Vec<f64> = contacts.into_iter().filter(|e| *e < 0.0).take(cap).collect();
    sum_e += taken.iter().sum::<f64>();
    let n_contacts = taken.len();
    // association penalty: loss of translational + rotational entropy at the 1 M standard state
    let dg_assoc = 0.08 * t + (n_contacts.saturating_sub(1)) as f64 * 1.0;
    let dg = sum_e + dg_assoc;
    // availability-weighted energy of the bound complex (capped, mutually exclusive contact set)
    let expected = sum_e;
    list.sort_by(|x, y| x.energy_kj.partial_cmp(&y.energy_kj).unwrap_or(std::cmp::Ordering::Equal));
    InteractionReport {
        interactions: list,
        expected_energy_kj: expected,
        // two-state occupancy at the reference concentration of 1 mM: c/(c+K_d)
        binding_probability: {
            let kd = (dg / rt).clamp(-80.0, 80.0).exp();
            REF_CONC_M / (REF_CONC_M + kd)
        },
        kd_molar: (dg / rt).clamp(-80.0, 80.0).exp(),
    }
}

/// Intramolecular non-covalent contacts (H-bonds across the chain, salt bridges...).
pub fn intramolecular(m: &Molecule, env: &Environment) -> InteractionReport {
    if m.atoms.len() < 4 {
        return InteractionReport { kd_molar: f64::INFINITY, ..Default::default() };
    }
    let p = profile(m, env);
    let t = env.temperature_k;
    let rt = R_KJ * t;
    let eps = env.dielectric.max(1.0);
    let lambda = debye_length_angstrom(env);
    let pen0 = 0.5 * 0.0268 * t;
    let rings = rings(m);
    let have_xyz = m.has_coords() && m.atoms.len() > 1;
    let has3d = m.atoms.iter().all(|a| a.pos3.is_some());
    let mut list: Vec<Interaction> = vec![];
    let mut dg_sum = 0.0;

    // frozen rotors on the shortest path
    let rotors = |a: AtomId, b: AtomId| -> usize {
        shortest_path(m, a, b)
            .map(|path| path.windows(2).filter(|w| m.bond_between(w[0], w[1]).map(|bid| is_rotatable(m, &rings, bid)).unwrap_or(false)).count())
            .unwrap_or(0)
    };

    // H-bonds
    let mut cands = hb_candidates(&p, &p, true, eps, true);
    let mut dist_cache: HashMap<AtomId, Vec<Option<u32>>> = HashMap::new();
    cands.retain_mut(|h| {
        let dm = dist_cache.entry(h.d).or_insert_with(|| bfs(m, h.d));
        let Some(dt) = dm[h.x] else { return false };
        if dt < 3 {
            return false;
        }
        let ring_size = dt + 2;
        let mut f: f64 = match ring_size {
            5 => 0.6,
            6 => 1.0,
            7 => 0.8,
            8 => 0.5,
            _ => 0.3,
        };
        if dt > 9 {
            return false;
        }
        if have_xyz {
            let d = dist(m, h.d, h.x);
            if d <= 3.6 {
                f = f.max(0.9);
            } else if has3d && d > 6.0 {
                f *= 0.4;
            }
        }
        h.e *= f;
        true
    });
    for h in match_hbonds(cands, &p, &p) {
        let rt_rot = rotors(h.d, h.x);
        let pen = pen0 + 2.0 * rt_rot as f64;
        let dgi = h.e + pen;
        let prob = boltz(dgi, rt) * h.avail;
        let dt = dist_cache[&h.d][h.x].unwrap_or(0);
        dg_sum += dgi * h.avail.max(0.05);
        list.push(Interaction {
            kind: InteractionKind::HydrogenBond,
            atoms_a: vec![h.d],
            atoms_b: vec![h.x],
            energy_kj: h.e,
            probability: prob,
            explanation: tr3!(env.lang, "Intramolecular hydrogen bond {}–H···{} closing a {}-membered ring (topological separation: {} bonds, {} frozen rotors): ΔH ≈ {:.1} kJ/mol, conformational penalty +{:.1} kJ/mol, probability {:.0} %.", "Liaison hydrogène intramoléculaire {}–H···{} fermant un cycle à {} chaînons (séparation topologique : {} liaisons, {} rotors gelés) : ΔH ≈ {:.1} kJ/mol, pénalité conformationnelle +{:.1} kJ/mol, probabilité {:.0} %.", "Enlace de hidrógeno intramolecular {}–H···{} que cierra un anillo de {} miembros (separación topológica: {} enlaces, {} rotores congelados): ΔH ≈ {:.1} kJ/mol, penalización conformacional +{:.1} kJ/mol, probabilidad {:.0} %.",
                atom_label(m, h.d), atom_label(m, h.x), dt + 2, dt, rt_rot, h.e, pen, prob * 100.0
            ),
        });
    }
    // salt bridges
    let mut used = vec![false; p.sites.len()];
    let mut pairs: Vec<(f64, usize, usize, f64, u32)> = vec![];
    for i in 0..p.sites.len() {
        for j in i + 1..p.sites.len() {
            let (si, sj) = (&p.sites[i], &p.sites[j]);
            if si.charge * sj.charge >= 0.0 || si.charge.abs() < 0.02 || sj.charge.abs() < 0.02 {
                continue;
            }
            let dm = dist_cache.entry(si.atoms[0]).or_insert_with(|| bfs(m, si.atoms[0]));
            let Some(dt) = dm[sj.atoms[0]] else { continue };
            if dt < 3 || si.atoms.iter().any(|a| sj.atoms.contains(a)) {
                continue;
            }
            let r = if has3d { dist(m, si.atoms[0], sj.atoms[0]) } else { (2.8 + 0.8 * (dt as f64 - 3.0)).min(10.0) };
            pairs.push((coulomb(si.charge, sj.charge, r.max(2.5), eps, lambda), i, j, r, dt));
        }
    }
    pairs.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
    for (e, i, j, r, dt) in pairs {
        if used[i] || used[j] {
            continue;
        }
        used[i] = true;
        used[j] = true;
        let (si, sj) = (&p.sites[i], &p.sites[j]);
        let rot = rotors(si.atoms[0], sj.atoms[0]);
        let pen = pen0 + 2.0 * rot as f64;
        let avail = si.charge.abs().min(1.0) * sj.charge.abs().min(1.0);
        let prob = boltz(e + pen, rt) * avail;
        dg_sum += (e + pen) * avail;
        list.push(Interaction {
            kind: InteractionKind::IonicSaltBridge,
            atoms_a: si.atoms.clone(),
            atoms_b: sj.atoms.clone(),
            energy_kj: e,
            probability: prob,
            explanation: tr3!(env.lang, "Intramolecular salt bridge {} ({:+.2} e) / {} ({:+.2} e), separated by {} bonds (r ≈ {:.1} Å, ε = {:.1}, λD = {:.1} Å): E ≈ {:.1} kJ/mol, penalty +{:.1} kJ/mol, probability {:.0} %.", "Pont salin intramoléculaire {} ({:+.2} e) / {} ({:+.2} e), séparés par {} liaisons (r ≈ {:.1} Å, ε = {:.1}, λD = {:.1} Å) : E ≈ {:.1} kJ/mol, pénalité +{:.1} kJ/mol, probabilité {:.0} %.", "Puente salino intramolecular {} ({:+.2} e) / {} ({:+.2} e), separados por {} enlaces (r ≈ {:.1} Å, ε = {:.1}, λD = {:.1} Å): E ≈ {:.1} kJ/mol, penalización +{:.1} kJ/mol, probabilidad {:.0} %.", site_lbl(si.label, env.lang), si.charge, site_lbl(sj.label, env.lang), sj.charge, dt, r, eps, lambda, e, pen, prob * 100.0),
        });
    }
    // π–π and cation–π
    for i in 0..p.arom.len() {
        for j in i + 1..p.arom.len() {
            let (ra, rb) = (&p.arom[i], &p.arom[j]);
            if ra.iter().any(|x| rb.contains(x)) {
                continue;
            }
            let dm = bfs(m, ra[0]);
            let dmin = rb.iter().filter_map(|&x| dm[x]).min().unwrap_or(0);
            if dmin < 2 {
                continue; // fused / directly bonded rings cannot stack
            }
            let rot = rotors(ra[0], rb[0]);
            let pen = pen0 + 2.0 * rot as f64 + 2.0;
            let e = -8.0;
            let prob = boltz(e + pen, rt);
            dg_sum += e + pen;
            list.push(Interaction {
                kind: InteractionKind::PiStacking,
                atoms_a: ra.clone(),
                atoms_b: rb.clone(),
                energy_kj: e,
                probability: prob,
                explanation: tr3!(env.lang, "Intramolecular π–π stacking between two aromatic rings separated by {} bonds ({} frozen rotors): E ≈ {:.1} kJ/mol, penalty +{:.1} kJ/mol, probability {:.0} %.", "Empilement π–π intramoléculaire entre deux cycles aromatiques séparés par {} liaisons ({} rotors gelés) : E ≈ {:.1} kJ/mol, pénalité +{:.1} kJ/mol, probabilité {:.0} %.", "Apilamiento π–π intramolecular entre dos anillos aromáticos separados por {} enlaces ({} rotores congelados): E ≈ {:.1} kJ/mol, penalización +{:.1} kJ/mol, probabilidad {:.0} %.", dmin, rot, e, pen, prob * 100.0),
            });
        }
    }
    for s in p.sites.iter().filter(|s| s.charge > 0.2) {
        for ring in &p.arom {
            if ring.iter().any(|x| s.atoms.contains(x)) {
                continue;
            }
            let dm = bfs(m, s.atoms[0]);
            let dmin = ring.iter().filter_map(|&x| dm[x]).min().unwrap_or(0);
            if dmin < 3 {
                continue;
            }
            let rot = rotors(s.atoms[0], ring[0]);
            let enh = 1.0 + 3.0 * (1.0 - ((eps - 2.0) / 76.4).clamp(0.0, 1.0));
            let e = -12.0 * s.charge.min(1.0) * enh;
            let pen = pen0 + 2.0 * rot as f64 + 2.0;
            let prob = boltz(e + pen, rt) * s.charge.min(1.0);
            dg_sum += (e + pen) * s.charge.min(1.0);
            list.push(Interaction {
                kind: InteractionKind::CationPi,
                atoms_a: s.atoms.clone(),
                atoms_b: ring.clone(),
                energy_kj: e,
                probability: prob,
                explanation: tr3!(env.lang, "Intramolecular cation–π: {} group ({:+.2} e) {} bonds away from an aromatic ring: E ≈ {:.1} kJ/mol, probability {:.0} %.", "Cation–π intramoléculaire : groupe {} ({:+.2} e) à {} liaisons d'un cycle aromatique : E ≈ {:.1} kJ/mol, probabilité {:.0} %.", "Catión–π intramolecular: grupo {} ({:+.2} e) a {} enlaces de un anillo aromático: E ≈ {:.1} kJ/mol, probabilidad {:.0} %.", site_lbl(s.label, env.lang), s.charge, dmin, e, prob * 100.0),
            });
        }
    }

    let expected: f64 = list.iter().map(|i| i.probability * i.energy_kj).sum();
    let p_any = 1.0 - list.iter().map(|i| 1.0 - i.probability).product::<f64>();
    list.sort_by(|x, y| x.energy_kj.partial_cmp(&y.energy_kj).unwrap_or(std::cmp::Ordering::Equal));
    InteractionReport {
        interactions: list,
        expected_energy_kj: expected,
        // probability that at least one stabilising intramolecular contact is formed
        binding_probability: p_any,
        // effective equilibrium constant open/closed (dimensionless, reported as K)
        kd_molar: (dg_sum / rt).clamp(-80.0, 80.0).exp(),
    }
}
