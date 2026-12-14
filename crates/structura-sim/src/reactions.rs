//! Reaction rules and probabilistic prediction.
//!
//! Two mechanisms feed [`predict`]:
//! 1. generic graph-transformation rules over functional groups (phosphorylation by ATP,
//!    hydrolyses, condensations, alcohol oxidation, keto–enol, aldose↔ketose, retro-aldol,
//!    hemiacetal cyclisation / opening). The molecular graph is edited (bonds cut/added,
//!    bond orders changed) and the implicit hydrogens re-balance automatically;
//! 2. a curated table of known biochemical steps (glycolysis, preparatory phase), matched
//!    by canonical key or by name, with literature ΔG°' values (Berg, Tymoczko & Stryer,
//!    Biochemistry; Nelson & Cox, Lehninger).
//!
//! Catalysed rates are *effective* constants, not microscopic ones: enzyme concentration is
//! not modelled, so bimolecular catalysed steps (kinases) use ΔG‡ ≈ 46.5 kJ/mol, i.e. an
//! effective k = kcat/KM ≈ 1e5 M⁻¹s⁻¹ (typical 1e4–1e6), and unimolecular catalysed steps
//! (isomerases, aldolase) ΔG‡ ≈ 66–70 kJ/mol, i.e. pseudo-first-order k ≈ 1–10 s⁻¹ at an
//! enzyme level of ~10 µM. Uncatalysed barriers are all ≥ ~95–130 kJ/mol. Generic isomerase /
//! aldolase catalysis only applies to phosphorylated sugars, as in glycolysis; enzyme names
//! must match exactly (no substring matching).
//!
//! Kinetics: Eyring, k = (k_B T / h)·exp(−ΔG‡/RT) (second-order M⁻¹s⁻¹ for bimolecular
//! channels, standard state 1 M). ΔG‡ is the catalysed barrier when a listed enzyme is in
//! `env.enzymes` (plus Mg²⁺ for kinases), the uncatalysed one otherwise, and never lower
//! than the endergonicity. ΔG = ΔG°' + RT ln Q with every non-solvent species at 1 mM.
//! Channel probability = k_i/Σk · 1/(1+exp(ΔG/RT)) (competing parallel reactions weighted
//! by thermodynamic feasibility), so Σp ≤ 1.

use crate::smiles_lite;
use crate::env::Environment;
use crate::groups::{canonical_key, detect_groups, FunctionalGroup, GroupKind};
use crate::ruleset::{builtin_ref, RuleSet};
use crate::{H_PLANCK, K_B, R_KJ};
use serde::{Deserialize, Serialize};
use std::sync::OnceLock;
use structura_core::{Atom, Lang, Molecule};


#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ReactionRule {
    pub id: String,
    /// French name, e.g. "Phosphorylation par l'ATP".
    pub name: String,
    /// Short mechanism description.
    pub description: String,
    /// Reaction class (e.g. "Kinase", "Isomérase", "Aldolase", "Condensation", "Hydrolyse").
    pub class: String,
    /// Enzymes that catalyse it (lowercase common names).
    pub enzymes: Vec<String>,
    /// Uncatalysed activation free energy, kJ/mol.
    pub ea_uncatalyzed: f64,
    /// Catalysed activation free energy, kJ/mol.
    pub ea_catalyzed: f64,
    /// Standard reaction free energy ΔG°', kJ/mol.
    pub delta_g0: f64,
    /// SMIRKS of the transformation (None for the curated whole-molecule steps).
    #[serde(default)]
    pub smirks: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ReactionOutcome {
    pub rule_id: String,
    pub rule_name: String,
    /// Indices into the `reactants` slice passed to `predict`.
    pub reactant_indices: Vec<usize>,
    pub products: Vec<Molecule>,
    /// mhchem-style equation, e.g. "C6H12O6 + ATP -> C6H13O9P + ADP".
    pub equation: String,
    pub delta_g_kj: f64,
    pub activation_kj: f64,
    pub catalyzed: bool,
    /// Eyring rate constant, s^-1.
    pub rate_constant: f64,
    /// Equilibrium constant K = exp(-ΔG°'/RT) (standard free energy of the rule).
    pub k_eq: f64,
    /// Probability of this channel among all competing outcomes (sums to ≤ 1).
    pub probability: f64,
}

// ---------------------------------------------------------------------------
// Species library (curated molecules defined by SMILES)
// ---------------------------------------------------------------------------

struct SpeciesDef {
    abbr: &'static str,
    name: &'static str,
    smiles: &'static str,
    aliases: &'static [&'static str],
}

const ADENOSINE_TAIL: &str = "Nc1ncnc2c1ncn2C1OC(COP(=O)(O)";
const SPECIES: &[SpeciesDef] = &[
    SpeciesDef { abbr: "H2O", name: "Water", smiles: "O", aliases: &["water", "eau", "h2o"] },
    SpeciesDef { abbr: "Pi", name: "Inorganic phosphate", smiles: "OP(=O)(O)O", aliases: &["pi", "phosphateinorganique", "fosfatoinorganico", "phosphate", "orthophosphate", "h3po4", "phosphoricacid"] },
    SpeciesDef { abbr: "PPi", name: "Pyrophosphate", smiles: "OP(=O)(O)OP(=O)(O)O", aliases: &["ppi", "pyrophosphate"] },
    SpeciesDef { abbr: "Glc", name: "D-Glucose", smiles: "OCC1OC(O)C(O)C(O)C1O", aliases: &["glc", "glucose", "dglucose", "alphadglucose", "betadglucose", "dglucopyranose", "glucopyranose"] },
    SpeciesDef { abbr: "Fru", name: "D-Fructose", smiles: "OCC1(O)OC(CO)C(O)C1O", aliases: &["fru", "fructose", "dfructose", "dfructofuranose", "fructofuranose"] },
    SpeciesDef { abbr: "G6P", name: "Glucose-6-phosphate", smiles: "OC1OC(COP(=O)(O)O)C(O)C(O)C1O", aliases: &["g6p", "glucose6phosphate", "dglucose6phosphate", "glc6p"] },
    SpeciesDef { abbr: "G1P", name: "Glucose-1-phosphate", smiles: "OCC1OC(OP(=O)(O)O)C(O)C(O)C1O", aliases: &["g1p", "glucose1phosphate", "dglucose1phosphate", "glc1p"] },
    SpeciesDef { abbr: "F6P", name: "Fructose-6-phosphate", smiles: "OCC1(O)OC(COP(=O)(O)O)C(O)C1O", aliases: &["f6p", "fructose6phosphate", "dfructose6phosphate", "fru6p"] },
    SpeciesDef { abbr: "F16BP", name: "Fructose-1,6-bisphosphate", smiles: "O=P(O)(O)OCC1(O)OC(COP(=O)(O)O)C(O)C1O", aliases: &["f16bp", "fbp", "fructose16bisphosphate", "dfructose16bisphosphate", "fru16bp", "f16p2"] },
    SpeciesDef { abbr: "DHAP", name: "Dihydroxyacetone phosphate", smiles: "OCC(=O)COP(=O)(O)O", aliases: &["dhap", "dihydroxyacétonephosphate", "dihydroxyacetonephosphate", "dihydroxyacetonephosphate"] },
    SpeciesDef { abbr: "GAP", name: "Glyceraldehyde-3-phosphate", smiles: "O=CC(O)COP(=O)(O)O", aliases: &["gap", "glycéraldéhyde3phosphate", "g3p", "glyceraldehyde3phosphate", "dglyceraldehyde3phosphate"] },
];

/// ATP / ADP / AMP are built from the adenosine tail.
fn adenylate(n_phosphates: usize) -> String {
    let tail = match n_phosphates {
        1 => "O)O".to_string(),
        2 => "OP(=O)(O)O)".to_string(),
        _ => "OP(=O)(O)OP(=O)(O)O)".to_string(),
    };
    // AMP: ...COP(=O)(O)O) ; ADP: ...COP(=O)(O)OP(=O)(O)O) ; ATP: three phosphates.
    let _ = tail;
    let phos = match n_phosphates {
        1 => "O",
        2 => "OP(=O)(O)O",
        _ => "OP(=O)(O)OP(=O)(O)O",
    };
    format!("{}{})C(O)C1O", ADENOSINE_TAIL, phos)
}

pub(crate) struct LibEntry {
    pub abbr: &'static str,
    pub name: &'static str,
    pub mol: Molecule,
    pub key: String,
    aliases: Vec<&'static str>,
}

fn placeholder(label: &str) -> Molecule {
    let mut m = Molecule::new(label);
    let mut a = Atom::new(0);
    a.label = Some(label.to_string());
    m.add_atom(a);
    m
}

pub(crate) fn library() -> &'static Vec<LibEntry> {
    static LIB: OnceLock<Vec<LibEntry>> = OnceLock::new();
    LIB.get_or_init(|| {
        let mut v = Vec::new();
        let mut add = |abbr: &'static str, name: &'static str, mol: Molecule, aliases: Vec<&'static str>| {
            let key = canonical_key(&mol);
            v.push(LibEntry { abbr, name, mol, key, aliases });
        };
        for s in SPECIES {
            if let Some(m) = smiles_lite::named(s.smiles, s.name) {
                add(s.abbr, s.name, m, s.aliases.to_vec());
            }
        }
        for (abbr, name, n, al) in [
            ("ATP", "ATP", 3usize, vec!["atp", "adenosinetriphosphate", "adenosine5triphosphate"]),
            ("ADP", "ADP", 2, vec!["adp", "adenosinediphosphate"]),
            ("AMP", "AMP", 1, vec!["amp", "adenosinemonophosphate"]),
        ] {
            if let Some(m) = smiles_lite::named(&adenylate(n), name) {
                add(abbr, name, m, al);
            }
        }
        add("NAD+", "NAD+", placeholder("NAD+"), vec!["nad+", "nad", "nicotinamideadeninedinucleotide"]);
        add("NADH", "NADH", placeholder("NADH"), vec!["nadh"]);
        v
    })
}

fn norm(s: &str) -> String {
    s.chars().filter(|c| c.is_alphanumeric() || *c == '+').flat_map(|c| c.to_lowercase()).collect()
}

fn lib_get(abbr: &str) -> Option<&'static LibEntry> {
    library().iter().find(|e| e.abbr == abbr)
}

/// Library entry with the same canonical key.
pub(crate) fn lib_match_key(m: &Molecule) -> Option<&'static LibEntry> {
    let key = canonical_key(m);
    library().iter().find(|e| e.key == key)
}

/// Library entry matching a molecule (by canonical key, else by name). Names are only
/// trusted for user-supplied reactants, never for computed products.
pub(crate) fn lib_match(m: &Molecule) -> Option<&'static LibEntry> {
    if let Some(e) = lib_match_key(m) {
        return Some(e);
    }
    if m.name.is_empty() {
        return None;
    }
    let n = norm(&m.name);
    library().iter().find(|e| e.aliases.iter().any(|a| *a == n) || norm(e.name) == n)
}

fn is_species(m: &Molecule, abbr: &str) -> bool {
    lib_match(m).map(|e| e.abbr == abbr).unwrap_or(false)
}

/// Localised display name of a library species.
pub(crate) fn lib_name(e: &LibEntry, lang: Lang) -> String {
    match e.abbr {
        "H2O" => lang.pick("Water", "Eau", "Agua"),
        "Pi" => lang.pick("Inorganic phosphate", "Phosphate inorganique", "Fosfato inorgánico"),
        "PPi" => lang.pick("Pyrophosphate", "Pyrophosphate", "Pirofosfato"),
        "DHAP" => lang.pick("Dihydroxyacetone phosphate", "Dihydroxyacétone phosphate", "Dihidroxiacetona fosfato"),
        "GAP" => lang.pick("Glyceraldehyde-3-phosphate", "Glycéraldéhyde-3-phosphate", "Gliceraldehído-3-fosfato"),
        _ => e.name,
    }
    .to_string()
}

/// Parent name used to build product names: the molecule name with any trailing
/// parenthesised suffix(es) removed (so suffixes never stack), else the formula.
fn base_name(m: &Molecule) -> String {
    let mut n = m.name.trim().to_string();
    while n.ends_with(')') {
        match n.rfind(" (") {
            Some(i) if i > 0 => n.truncate(i),
            _ => break,
        }
    }
    if n.is_empty() {
        m.formula()
    } else {
        n
    }
}

/// Names from the core library of named molecules, keyed by canonical key.
fn core_named(m: &Molecule) -> Option<&'static str> {
    static N: OnceLock<Vec<(String, &'static str)>> = OnceLock::new();
    let v = N.get_or_init(|| {
        structura_core::library::named_molecules()
            .into_iter()
            .filter_map(|(name, smi)| smiles_lite::parse_any(smi).map(|mol| (canonical_key(&mol), name)))
            .collect()
    });
    let k = canonical_key(m);
    v.iter().find(|(key, _)| *key == k).map(|(_, n)| *n)
}

/// mhchem label of a molecule: library abbreviation, else the formula with `^` charges.
fn label(m: &Molecule, trust_name: bool) -> String {
    let hit = if trust_name { lib_match(m) } else { lib_match_key(m) };
    if let Some(e) = hit {
        return e.abbr.to_string();
    }
    let f = m.formula();
    let q = m.net_charge();
    if q == 0 {
        return f;
    }
    let suffix_len = 1 + if q.unsigned_abs() > 1 { q.unsigned_abs().to_string().len() } else { 0 };
    let base = &f[..f.len().saturating_sub(suffix_len)];
    let mag = if q.unsigned_abs() > 1 { q.unsigned_abs().to_string() } else { String::new() };
    format!("{}^{}{}", base, mag, if q > 0 { '+' } else { '-' })
}

// ---------------------------------------------------------------------------
// Rules
// ---------------------------------------------------------------------------

fn rule(id: &str, name: &str, desc: &str, class: &str, enz: &[&str], unc: f64, cat: f64, dg: f64) -> ReactionRule {
    ReactionRule {
        id: id.into(),
        name: name.into(),
        description: desc.into(),
        class: class.into(),
        enzymes: enz.iter().map(|s| s.to_string()).collect(),
        ea_uncatalyzed: unc,
        ea_catalyzed: cat,
        delta_g0: dg,
        smirks: None,
    }
}

fn step_names(id: &str) -> Option<[&'static str; 3]> {
    Some(match id {
        "glc_hexokinase" => ["Hexokinase: glucose + ATP → glucose-6-phosphate + ADP", "Hexokinase : glucose + ATP → glucose-6-phosphate + ADP", "Hexoquinasa: glucosa + ATP → glucosa-6-fosfato + ADP"],
        "fru_hexokinase" => ["Hexokinase / fructokinase: fructose + ATP → fructose-6-phosphate + ADP", "Hexokinase / fructokinase : fructose + ATP → fructose-6-phosphate + ADP", "Hexoquinasa / fructoquinasa: fructosa + ATP → fructosa-6-fosfato + ADP"],
        "pgm_g1p_g6p" => ["Phosphoglucomutase: glucose-1-phosphate ⇌ glucose-6-phosphate", "Phosphoglucomutase : glucose-1-phosphate ⇌ glucose-6-phosphate", "Fosfoglucomutasa: glucosa-1-fosfato ⇌ glucosa-6-fosfato"],
        "pgi_g6p_f6p" => ["Phosphoglucose isomerase: glucose-6-phosphate ⇌ fructose-6-phosphate", "Phosphoglucose isomérase : glucose-6-phosphate ⇌ fructose-6-phosphate", "Fosfoglucosa isomerasa: glucosa-6-fosfato ⇌ fructosa-6-fosfato"],
        "pfk1_f6p_f16bp" => ["Phosphofructokinase-1: fructose-6-phosphate + ATP → fructose-1,6-bisphosphate + ADP", "Phosphofructokinase-1 : fructose-6-phosphate + ATP → fructose-1,6-bisphosphate + ADP", "Fosfofructoquinasa-1: fructosa-6-fosfato + ATP → fructosa-1,6-bisfosfato + ADP"],
        "aldolase_f16bp" => ["Aldolase: fructose-1,6-bisphosphate ⇌ DHAP + glyceraldehyde-3-phosphate", "Aldolase : fructose-1,6-bisphosphate ⇌ DHAP + glycéraldéhyde-3-phosphate", "Aldolasa: fructosa-1,6-bisfosfato ⇌ DHAP + gliceraldehído-3-fosfato"],
        "tpi_dhap_gap" => ["Triose phosphate isomerase: DHAP ⇌ glyceraldehyde-3-phosphate", "Triose phosphate isomérase : DHAP ⇌ glycéraldéhyde-3-phosphate", "Triosa fosfato isomerasa: DHAP ⇌ gliceraldehído-3-fosfato"],
        _ => return None,
    })
}

fn step_desc(id: &str) -> Option<[&'static str; 3]> {
    Some(match id {
        "glc_hexokinase" => ["Glycolysis step 1a (Mg²⁺-ATP), irreversible.", "Étape 1a de la glycolyse (Mg²⁺-ATP), irréversible.", "Paso 1a de la glucólisis (Mg²⁺-ATP), irreversible."],
        "fru_hexokinase" => ["Step 1b: entry of fructose into glycolysis.", "Étape 1b : entrée du fructose dans la glycolyse.", "Paso 1b: entrada de la fructosa en la glucólisis."],
        "pgm_g1p_g6p" => ["Step 1c: intramolecular phosphate transfer (glucose-1,6-bisphosphate intermediate).", "Étape 1c : transfert intramoléculaire du phosphate (intermédiaire glucose-1,6-bisphosphate).", "Paso 1c: transferencia intramolecular del fosfato (intermediario glucosa-1,6-bisfosfato)."],
        "pgi_g6p_f6p" => ["Step 2: aldose → ketose isomerisation through an enediol.", "Étape 2 : isomérisation aldose → cétose via un énediol.", "Paso 2: isomerización aldosa → cetosa a través de un enodiol."],
        "pfk1_f6p_f16bp" => ["Step 3: committed step of glycolysis, irreversible and regulated.", "Étape 3 : étape d'engagement de la glycolyse, irréversible et régulée.", "Paso 3: paso de compromiso de la glucólisis, irreversible y regulado."],
        "aldolase_f16bp" => ["Step 4: retro-aldol cleavage (C3–C4), Schiff base with Lys229.", "Étape 4 : rétro-aldolisation (clivage C3–C4), base de Schiff avec Lys229.", "Paso 4: retro-aldolización (ruptura C3–C4), base de Schiff con Lys229."],
        "tpi_dhap_gap" => ["Step 5: interconversion of the triose phosphates (a 'perfect' enzyme).", "Étape 5 : interconversion des trioses phosphates (enzyme « parfaite »).", "Paso 5: interconversión de las triosas fosfato (enzima «perfecta»)."],
        _ => return None,
    })
}

fn idx(lang: Lang) -> usize {
    match lang { Lang::En => 0, Lang::Fr => 1, Lang::Es => 2 }
}

/// Rule name in the requested language (built-in rules are translated; others keep `rule.name`).
pub fn rule_name(rule: &ReactionRule, lang: Lang) -> String {
    let (id, rev) = match rule.id.strip_suffix("_rev") { Some(b) => (b, true), None => (rule.id.as_str(), false) };
    if let Some(r) = builtin_ref().get(&rule.id) {
        return r.name(lang);
    }
    match step_names(id).map(|n| n[idx(lang)]) {
        Some(b) if rev => format!("{} ({})", b, lang.pick("reverse direction", "sens inverse", "sentido inverso")),
        Some(b) => b.to_string(),
        None => rule.name.clone(),
    }
}

/// Rule description in the requested language.
pub fn rule_description(rule: &ReactionRule, lang: Lang) -> String {
    if let Some(r) = builtin_ref().get(&rule.id) {
        return r.description(lang);
    }
    let id = rule.id.strip_suffix("_rev").unwrap_or(&rule.id);
    step_desc(id).map(|d| d[idx(lang)].to_string()).unwrap_or_else(|| rule.description.clone())
}

struct Step {
    id: &'static str,
    name: &'static str,
    desc: &'static str,
    class: &'static str,
    enzymes: &'static [&'static str],
    ea_unc: f64,
    ea_cat: f64,
    dg0: f64,
    subs: &'static [&'static str],
    prods: &'static [&'static str],
    reversible: bool,
}

/// Glycolysis, preparatory phase (ΔG°' in kJ/mol at pH 7, Berg et al.).
const STEPS: &[Step] = &[
    Step { id: "glc_hexokinase", name: "Hexokinase : glucose + ATP → glucose-6-phosphate + ADP", desc: "Glycolysis step 1a (Mg²⁺-ATP), irreversible.", class: "Kinase", enzymes: &["hexokinase", "glucokinase"], ea_unc: 110.0, ea_cat: 46.5, dg0: -16.7, subs: &["Glc", "ATP"], prods: &["G6P", "ADP"], reversible: false },
    Step { id: "fru_hexokinase", name: "Hexokinase / fructokinase : fructose + ATP → fructose-6-phosphate + ADP", desc: "Step 1b: entry of fructose into glycolysis.", class: "Kinase", enzymes: &["hexokinase", "fructokinase"], ea_unc: 110.0, ea_cat: 47.5, dg0: -14.6, subs: &["Fru", "ATP"], prods: &["F6P", "ADP"], reversible: false },
    Step { id: "pgm_g1p_g6p", name: "Phosphoglucomutase : glucose-1-phosphate ⇌ glucose-6-phosphate", desc: "Step 1c: intramolecular phosphate transfer (glucose-1,6-bisphosphate intermediate).", class: "Isomérase", enzymes: &["phosphoglucomutase"], ea_unc: 120.0, ea_cat: 70.0, dg0: -7.3, subs: &["G1P"], prods: &["G6P"], reversible: true },
    Step { id: "pgi_g6p_f6p", name: "Phosphoglucose isomérase : glucose-6-phosphate ⇌ fructose-6-phosphate", desc: "Step 2: aldose → ketose isomerisation through an enediol.", class: "Isomérase", enzymes: &["phosphoglucose isomerase", "glucose-6-phosphate isomerase", "phosphoglucoisomerase", "pgi"], ea_unc: 115.0, ea_cat: 70.0, dg0: 1.7, subs: &["G6P"], prods: &["F6P"], reversible: true },
    Step { id: "pfk1_f6p_f16bp", name: "Phosphofructokinase-1 : fructose-6-phosphate + ATP → fructose-1,6-bisphosphate + ADP", desc: "Step 3: committed step of glycolysis, irreversible and regulated.", class: "Kinase", enzymes: &["phosphofructokinase", "phosphofructokinase-1", "pfk-1", "pfk1", "pfk"], ea_unc: 110.0, ea_cat: 46.5, dg0: -14.2, subs: &["F6P", "ATP"], prods: &["F16BP", "ADP"], reversible: false },
    Step { id: "aldolase_f16bp", name: "Aldolase : fructose-1,6-bisphosphate ⇌ DHAP + glycéraldéhyde-3-phosphate", desc: "Step 4: retro-aldol cleavage (C3–C4), Schiff base with Lys229.", class: "Aldolase", enzymes: &["aldolase", "fructose-bisphosphate aldolase"], ea_unc: 120.0, ea_cat: 70.0, dg0: 23.8, subs: &["F16BP"], prods: &["DHAP", "GAP"], reversible: true },
    Step { id: "tpi_dhap_gap", name: "Triose phosphate isomérase : DHAP ⇌ glycéraldéhyde-3-phosphate", desc: "Step 5: interconversion of the triose phosphates (a 'perfect' enzyme).", class: "Isomérase", enzymes: &["triose phosphate isomerase", "triosephosphate isomerase", "tpi"], ea_unc: 110.0, ea_cat: 68.0, dg0: 7.5, subs: &["DHAP"], prods: &["GAP"], reversible: true },
];

fn steps_as_rules() -> Vec<(ReactionRule, &'static Step, bool)> {
    let mut out = vec![];
    for s in STEPS {
        out.push((
            rule(s.id, s.name, s.desc, s.class, s.enzymes, s.ea_unc, s.ea_cat, s.dg0),
            s,
            false,
        ));
        if s.reversible {
            let id: &'static str = Box::leak(format!("{}_rev", s.id).into_boxed_str());
            out.push((
                rule(id, &format!("{} (sens inverse)", s.name), s.desc, s.class, s.enzymes, (s.ea_unc - s.dg0).max(40.0), (s.ea_cat - s.dg0).max(25.0), -s.dg0),
                s,
                true,
            ));
        }
    }
    out
}

fn curated_rules() -> &'static Vec<(ReactionRule, &'static Step, bool)> {
    static C: OnceLock<Vec<(ReactionRule, &'static Step, bool)>> = OnceLock::new();
    C.get_or_init(steps_as_rules)
}

/// All built-in rules: the SMIRKS rules of `rules/biochem.rules`, then the curated glycolysis steps.
pub fn builtin_rules() -> Vec<ReactionRule> {
    let mut v = builtin_ref().metadata();
    v.extend(curated_rules().iter().map(|(r, _, _)| r.clone()));
    // stored names/descriptions are English; use `rule_name` / `rule_description` for FR/ES
    for r in &mut v {
        r.name = rule_name(r, Lang::En);
        r.description = rule_description(r, Lang::En);
    }
    v
}

// ---------------------------------------------------------------------------
// Candidates
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
struct Cand {
    rule_id: String,
    reactants: Vec<usize>,
    products: Vec<Molecule>,
    hints: Vec<String>,
    extra_in: Vec<String>,
    extra_out: Vec<String>,
    ea_adj: f64,
    dg0: Option<f64>,
    /// Class of the curated step (family suppression of generic channels).
    class: String,
}

impl Cand {
    fn new(rule_id: &str, reactants: Vec<usize>, products: Vec<Molecule>, hints: Vec<String>) -> Self {
        Cand { rule_id: rule_id.into(), reactants, products, hints, extra_in: vec![], extra_out: vec![], ea_adj: 0.0, dg0: None, class: String::new() }
    }
}

/// Candidates of the SMIRKS rules (the generic mechanisms).
fn smirks_candidates(lang: Lang, reactants: &[Molecule], rules: &RuleSet, out: &mut Vec<Cand>) {
    let n = reactants.len();
    let cofactor = |name: &str| (0..n).find(|&i| is_species(&reactants[i], name));
    let is_cofactor = |m: &Molecule| is_species(m, "NAD+") || is_species(m, "NADH");
    for r in rules.rules() {
        let k = r.n_reactants();
        let combos: Vec<Vec<usize>> = match k {
            1 => (0..n).filter(|&i| !is_cofactor(&reactants[i])).map(|i| vec![i]).collect(),
            2 => (0..n).flat_map(|i| ((i + 1)..n).map(move |j| vec![i, j])).collect(),
            _ => continue,
        };
        for combo in combos {
            let mols: Vec<&Molecule> = combo.iter().map(|&i| &reactants[i]).collect();
            let outcomes = r.run(&mols);
            if outcomes.is_empty() {
                continue;
            }
            let assign: Vec<usize> = r.assign(&mols).iter().map(|&a| combo[a]).collect();
            let names: Vec<String> = assign.iter().map(|&i| base_name(&reactants[i])).collect();
            for (mut products, n_water) in outcomes {
                let mut hints: Vec<String> = (0..products.len())
                    .map(|pi| {
                        let mut h = r.product_hint(pi, lang).unwrap_or_default();
                        for (t, nm) in names.iter().enumerate() {
                            h = h.replace(&format!("{{{}}}", t + 1), nm);
                        }
                        h
                    })
                    .collect();
                let mut idxs = assign.clone();
                let mut c_in = vec![];
                let mut c_out = vec![];
                for _ in 0..r.n_water_in() {
                    c_in.push("H2O".to_string());
                }
                for _ in 0..n_water {
                    c_out.push("H2O".to_string());
                }
                if let Some(cf) = &r.def.cofactor_in {
                    match cofactor(cf) {
                        Some(j) if !idxs.contains(&j) => idxs.push(j),
                        _ => c_in.push(cf.clone()),
                    }
                }
                if let Some(cf) = &r.def.cofactor_out {
                    if let Some(e) = lib_get(cf) {
                        products.push(e.mol.clone());
                        hints.push(cf.clone());
                    }
                }
                c_out.extend(r.def.extra_out.iter().cloned());
                let mut c = Cand::new(&r.def.id, idxs, products, hints);
                c.extra_in = c_in;
                c.extra_out = c_out;
                out.push(c);
            }
        }
    }
}

// --- curated templates ----------------------------------------------------------

fn find_reactant(reactants: &[Molecule], abbr: &str, used: &[usize]) -> Option<usize> {
    (0..reactants.len()).find(|i| !used.contains(i) && is_species(&reactants[*i], abbr))
}

fn curated_candidates(lang: Lang, reactants: &[Molecule], out: &mut Vec<Cand>) {
    for (rule, step, rev) in curated_rules().iter() {
        let (subs, prods) = if *rev { (step.prods, step.subs) } else { (step.subs, step.prods) };
        let mut used = vec![];
        let mut ok = true;
        for s in subs {
            match find_reactant(reactants, s, &used) {
                Some(i) => used.push(i),
                None => {
                    ok = false;
                    break;
                }
            }
        }
        if !ok {
            continue;
        }
        let products: Vec<Molecule> = prods.iter().filter_map(|p| lib_get(p).map(|e| e.mol.clone())).collect();
        if products.len() != prods.len() {
            continue;
        }
        let hints = prods.iter().map(|p| lib_get(p).map(|e| lib_name(e, lang)).unwrap_or_default()).collect();
        let mut c = Cand::new(&rule.id, used, products, hints);
        c.class = rule.class.clone();
        out.push(c);
    }
}

// ---------------------------------------------------------------------------
// Kinetics
// ---------------------------------------------------------------------------

fn env_has(env: &Environment, enzyme: &str) -> bool {
    let e = norm(enzyme);
    env.enzymes.iter().any(|x| {
        let x = norm(x);
        x == e
    })
}

/// Eyring rate constant for an activation free energy in kJ/mol at temperature `t`.
pub fn eyring_rate(ea_kj: f64, t: f64) -> f64 {
    (K_B * t / H_PLANCK) * (-ea_kj / (R_KJ * t)).exp()
}

fn is_counted(label: &str) -> bool {
    label != "H2O" && label != "H+"
}

/// Enumerate possible reactions among `reactants` with the built-in rules and rank them.
pub fn predict(reactants: &[Molecule], env: &Environment) -> Vec<ReactionOutcome> {
    predict_with(reactants, env, builtin_ref())
}

/// Like [`predict`] with a custom [`RuleSet`] (curated glycolysis steps always apply and keep priority).
pub fn predict_with(reactants: &[Molecule], env: &Environment, ruleset: &RuleSet) -> Vec<ReactionOutcome> {
    let groups: Vec<Vec<FunctionalGroup>> = reactants.iter().map(detect_groups).collect();
    let mut cands: Vec<Cand> = Vec::new();
    smirks_candidates(env.lang, reactants, ruleset, &mut cands);
    let n_generic = cands.len();
    curated_candidates(env.lang, reactants, &mut cands);

    // products keys, for de-duplication (curated wins over the generic duplicate)
    let keyset = |c: &Cand| -> Vec<String> {
        let mut k: Vec<String> = c.products.iter().map(canonical_key).collect();
        k.sort();
        k
    };
    let curated_keys: Vec<(Vec<usize>, Vec<String>)> = cands[n_generic..]
        .iter()
        .map(|c| {
            let mut r = c.reactants.clone();
            r.sort();
            (r, keyset(c))
        })
        .collect();
    // a matching curated step suppresses generic channels of the same family on the same reactants
    let curated_fam: Vec<(Vec<usize>, &'static [&'static str])> = cands[n_generic..]
        .iter()
        .map(|c| {
            let mut r = c.reactants.clone();
            r.sort();
            let fam: &'static [&'static str] = match c.class.as_str() {
                "Kinase" => &["phosphorylation_atp"],
                "Aldolase" => &["retro_aldol"],
                _ => &["aldose_ketose", "keto_enol"],
            };
            (r, fam)
        })
        .collect();
    let mut seen: Vec<(String, Vec<usize>, Vec<String>)> = vec![];
    let mut kept: Vec<Cand> = vec![];
    for (idx, c) in cands.into_iter().enumerate() {
        let mut r = c.reactants.clone();
        r.sort();
        let ks = keyset(&c);
        if idx < n_generic && curated_fam.iter().any(|(cr, fam)| *cr == r && fam.iter().any(|f| c.rule_id.starts_with(f))) {
            continue;
        }
        if idx < n_generic && curated_keys.iter().any(|(cr, ck)| *cr == r && *ck == ks) {
            continue;
        }
        let dup = seen.iter().any(|(rid, sr, sk)| *rid == c.rule_id && *sr == r && *sk == ks);
        if dup {
            continue;
        }
        seen.push((c.rule_id.clone(), r, ks));
        kept.push(c);
    }

    let t = env.temperature_k;
    let rt = R_KJ * t;
    let mut outs: Vec<ReactionOutcome> = Vec::new();
    for c in kept {
        let sm = ruleset.get(&c.rule_id);
        let curated_rule = curated_rules().iter().find(|(r, _, _)| r.id == c.rule_id).map(|(r, _, _)| r);
        let Some(rule) = sm.map(|r| &r.rule).or(curated_rule) else { continue };
        let cat_enzyme = rule.enzymes.iter().find(|e| env_has(env, e));
        let needs_mg = rule.class == "Kinase";
        let phos = c.reactants.iter().any(|&i| groups[i].iter().any(|g| g.kind == GroupKind::PhosphateMonoester));
        let needs_phos = sm.map(|r| r.def.catalysis_needs.as_deref() == Some("phosphate")).unwrap_or(false);
        let catalyzed = cat_enzyme.is_some() && (!needs_mg || env.magnesium) && (!needs_phos || phos);
        if let Some(sr) = sm {
            // cofactor-dependent rules (e.g. NAD+ oxidations) need the cofactor itself or a catalysing enzyme
            let cofactor_present = sr.def.cofactor_in.as_ref().map(|cf| c.extra_in.iter().all(|x| x != cf)).unwrap_or(true);
            if !cofactor_present && !catalyzed {
                continue;
            }
        }
        let dg0 = c.dg0.unwrap_or(rule.delta_g0);
        // labels and species count
        let react_labels: Vec<String> = c.reactants.iter().map(|&i| label(&reactants[i], true)).chain(c.extra_in.iter().cloned()).collect();
        let mut prod_labels: Vec<String> = c.products.iter().map(|p| label(p, false)).collect();
        prod_labels.extend(c.extra_out.iter().cloned());
        let n_r = react_labels.iter().filter(|l| is_counted(l)).count() as f64;
        let n_p = prod_labels.iter().filter(|l| is_counted(l)).count() as f64;
        // every non-solvent species at 1 mM (standard state 1 M)
        let dg = dg0 + rt * (1e-3f64).ln() * (n_p - n_r);
        let ea_base = if catalyzed { rule.ea_catalyzed } else { rule.ea_uncatalyzed };
        let activation = (ea_base + c.ea_adj).max(dg).max(0.0);
        let k = eyring_rate(activation, t);
        let arrow = match (catalyzed, cat_enzyme, needs_mg) {
            (true, Some(e), true) => format!("->[{}][Mg^2+]", e),
            (true, Some(e), false) => format!("->[{}]", e),
            _ => "->".to_string(),
        };
        let equation = format!("{} {} {}", react_labels.join(" + "), arrow, prod_labels.join(" + "));
        // names
        let mut products = c.products;
        for (pi, p) in products.iter_mut().enumerate() {
            if let Some(e) = lib_match_key(p) {
                p.name = lib_name(e, env.lang);
            } else if let Some(n) = core_named(p) {
                p.name = n.to_string();
            } else {
                let hint = c.hints.get(pi).cloned().unwrap_or_default();
                p.name = if hint.is_empty() { p.formula() } else { hint };
            }
        }
        outs.push(ReactionOutcome {
            rule_id: rule.id.clone(),
            rule_name: sm.map(|r| r.name(env.lang)).unwrap_or_else(|| rule_name(rule, env.lang)),
            reactant_indices: c.reactants,
            products,
            equation,
            delta_g_kj: dg,
            activation_kj: activation,
            catalyzed,
            rate_constant: k,
            k_eq: (-dg0 / rt).clamp(-600.0, 600.0).exp(),
            probability: 0.0,
        });
    }
    let total: f64 = outs.iter().map(|o| o.rate_constant).sum();
    for o in &mut outs {
        let feas = 1.0 / (1.0 + (o.delta_g_kj / rt).clamp(-60.0, 60.0).exp());
        o.probability = if total > 0.0 { o.rate_constant / total * feas } else { 0.0 };
    }
    outs.sort_by(|a, b| b.probability.partial_cmp(&a.probability).unwrap_or(std::cmp::Ordering::Equal));
    outs
}
