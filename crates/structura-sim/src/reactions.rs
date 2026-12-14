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

use crate::chem::*;
use crate::env::Environment;
use crate::groups::{canonical_key, detect_groups, FunctionalGroup, GroupKind};
use crate::smiles_lite;
use crate::{H_PLANCK, K_B, R_KJ};
use serde::{Deserialize, Serialize};
use std::sync::OnceLock;
use structura_core::{Atom, AtomId, BondOrder, Lang, Molecule, Vec2};

macro_rules! tr3 {
    ($lang:expr, $en:literal, $fr:literal, $es:literal, $($arg:expr),* $(,)?) => {
        match $lang {
            Lang::En => format!($en, $($arg),*),
            Lang::Fr => format!($fr, $($arg),*),
            Lang::Es => format!($es, $($arg),*),
        }
    };
}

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
    }
}

/// (id, [name en, fr, es], [description en, fr, es]) for the generic rules.
fn generic_text(id: &str) -> Option<([&'static str; 3], [&'static str; 3])> {
    Some(match id {
        "phosphorylation_atp" => (["Phosphorylation of an alcohol by ATP", "Phosphorylation d'un alcool par l'ATP", "Fosforilación de un alcohol por ATP"],
            ["Nucleophilic attack of the alcohol on the γ-phosphate of ATP (Mg²⁺): ROH + ATP → ROPO₃ + ADP. Primary alcohols preferred.", "Attaque nucléophile de l'alcool sur le phosphate γ de l'ATP (Mg²⁺) : ROH + ATP → ROPO₃ + ADP. Alcools primaires favorisés.", "Ataque nucleófilo del alcohol sobre el fosfato γ del ATP (Mg²⁺): ROH + ATP → ROPO₃ + ADP. Se favorecen los alcoholes primarios."]),
        "dephosphorylation" => (["Dephosphorylation of a phosphate monoester", "Déphosphorylation d'un phosphomonoester", "Desfosforilación de un monoéster de fosfato"],
            ["Hydrolysis of the P–O–C bond: ROPO₃ + H₂O → ROH + Pi.", "Hydrolyse de la liaison P–O–C : ROPO₃ + H₂O → ROH + Pi.", "Hidrólisis del enlace P–O–C: ROPO₃ + H₂O → ROH + Pi."]),
        "ester_hydrolysis" => (["Ester hydrolysis", "Hydrolyse d'un ester", "Hidrólisis de un éster"],
            ["RCOOR' + H₂O → RCOOH + R'OH.", "RCOOR' + H₂O → RCOOH + R'OH.", "RCOOR' + H₂O → RCOOH + R'OH."]),
        "amide_hydrolysis" => (["Amide (peptide bond) hydrolysis", "Hydrolyse d'un amide (liaison peptidique)", "Hidrólisis de una amida (enlace peptídico)"],
            ["RCONHR' + H₂O → RCOOH + R'NH₂.", "RCONHR' + H₂O → RCOOH + R'NH₂.", "RCONHR' + H₂O → RCOOH + R'NH₂."]),
        "glycoside_hydrolysis" => (["Glycosidic bond hydrolysis", "Hydrolyse d'une liaison glycosidique", "Hidrólisis de un enlace glucosídico"],
            ["Anomeric acetal + H₂O → hemiacetal + alcohol.", "Acétal anomérique + H₂O → hémiacétal + alcool.", "Acetal anomérico + H₂O → hemiacetal + alcohol."]),
        "anhydride_hydrolysis" => (["Phosphoanhydride hydrolysis", "Hydrolyse d'un phosphoanhydride", "Hidrólisis de un fosfoanhídrido"],
            ["P–O–P + H₂O → 2 P–OH (e.g. ATP + H₂O → ADP + Pi).", "P–O–P + H₂O → 2 P–OH (ex. ATP + H₂O → ADP + Pi).", "P–O–P + H₂O → 2 P–OH (p. ej. ATP + H₂O → ADP + Pi)."]),
        "esterification" => (["Esterification", "Estérification", "Esterificación"],
            ["RCOOH + R'OH → RCOOR' + H₂O.", "RCOOH + R'OH → RCOOR' + H₂O.", "RCOOH + R'OH → RCOOR' + H₂O."]),
        "amide_formation" => (["Amide (peptide) bond formation", "Formation d'une liaison amide (peptidique)", "Formación de un enlace amida (peptídico)"],
            ["RCOOH + R'NH₂ → RCONHR' + H₂O.", "RCOOH + R'NH₂ → RCONHR' + H₂O.", "RCOOH + R'NH₂ → RCONHR' + H₂O."]),
        "alcohol_oxidation" => (["Alcohol oxidation (NAD⁺ → NADH)", "Oxydation d'un alcool (NAD⁺ → NADH)", "Oxidación de un alcohol (NAD⁺ → NADH)"],
            ["Hydride transfer: primary alcohol → aldehyde, secondary → ketone; NAD⁺ cofactor.", "Transfert d'hydrure : alcool primaire → aldéhyde, secondaire → cétone ; cofacteur NAD⁺.", "Transferencia de hidruro: alcohol primario → aldehído, secundario → cetona; cofactor NAD⁺."]),
        "keto_enol" => (["Keto–enol tautomerism", "Tautomérie céto-énolique", "Tautomería ceto-enólica"],
            ["C(=O)–CH ⇌ C(OH)=C.", "C(=O)–CH ⇌ C(OH)=C.", "C(=O)–CH ⇌ C(OH)=C."]),
        "aldose_ketose" => (["Aldose ⇌ ketose isomerisation (enediol)", "Isomérisation aldose ⇌ cétose (énediol)", "Isomerización aldosa ⇌ cetosa (enodiol)"],
            ["Carbonyl shift through an enediol: CHO–CHOH ⇌ CH₂OH–C=O.", "Déplacement du carbonyle via un énediol : CHO–CHOH ⇌ CH₂OH–C=O.", "Desplazamiento del carbonilo vía un enodiol: CHO–CHOH ⇌ CH₂OH–C=O."]),
        "retro_aldol" => (["Retro-aldol cleavage of a β-hydroxy ketone", "Rétro-aldolisation d'une β-hydroxycétone", "Retro-aldolización de una β-hidroxicetona"],
            ["C(=O)–C–C(OH) → C(=O)–CH + O=C (Cα–Cβ cleavage).", "C(=O)–C–C(OH) → C(=O)–CH + O=C (coupure Cα–Cβ).", "C(=O)–C–C(OH) → C(=O)–CH + O=C (ruptura Cα–Cβ)."]),
        "hemiacetal_cyclization" => (["Open chain → hemiacetal cyclisation", "Cyclisation chaîne ouverte → hémiacétal", "Ciclación de cadena abierta → hemiacetal"],
            ["Intramolecular addition of an OH to C=O (5- or 6-membered rings).", "Addition intramoléculaire d'un OH sur C=O (cycles à 5 ou 6 chaînons).", "Adición intramolecular de un OH al C=O (anillos de 5 o 6 miembros)."]),
        "hemiacetal_opening" => (["Hemiacetal ring opening", "Ouverture d'un hémiacétal", "Apertura de un hemiacetal"],
            ["Hemiacetal → carbonyl + alcohol (mutarotation).", "Hémiacétal → carbonyle + alcool (mutarotation).", "Hemiacetal → carbonilo + alcohol (mutarrotación)."]),
        _ => return None,
    })
}

/// Names of the curated steps in [en, fr, es].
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

/// Rule name in the requested language (falls back to `rule.name`).
pub fn rule_name(rule: &ReactionRule, lang: Lang) -> String {
    let (id, rev) = match rule.id.strip_suffix("_rev") { Some(b) => (b, true), None => (rule.id.as_str(), false) };
    let base = generic_text(id).map(|(n, _)| n[idx(lang)]).or_else(|| step_names(id).map(|n| n[idx(lang)]));
    match base {
        Some(b) if rev => format!("{} ({})", b, lang.pick("reverse direction", "sens inverse", "sentido inverso")),
        Some(b) => b.to_string(),
        None => rule.name.clone(),
    }
}

/// Rule description in the requested language (generic rules translated; steps keep their text).
pub fn rule_description(rule: &ReactionRule, lang: Lang) -> String {
    let id = rule.id.strip_suffix("_rev").unwrap_or(&rule.id);
    generic_text(id).map(|(_, d)| d[idx(lang)]).or_else(|| step_desc(id).map(|d| d[idx(lang)])).map(str::to_string).unwrap_or_else(|| rule.description.clone())
}

fn generic_rules() -> Vec<ReactionRule> {
    vec![
        rule("phosphorylation_atp", "Phosphorylation d'un alcool par l'ATP", "Attaque nucléophile de l'alcool sur le phosphate γ de l'ATP (Mg²⁺) : ROH + ATP → ROPO₃ + ADP. Alcools primaires favorisés.", "Kinase",
            &["hexokinase", "glucokinase", "fructokinase", "galactokinase"], 110.0, 48.0, -16.7),
        rule("dephosphorylation", "Déphosphorylation d'un phosphomonoester", "Hydrolyse de la liaison P–O–C : ROPO₃ + H₂O → ROH + Pi.", "Hydrolyse",
            &["phosphatase", "alkaline phosphatase", "glucose-6-phosphatase", "fructose-1,6-bisphosphatase"], 120.0, 60.0, -13.8),
        rule("ester_hydrolysis", "Hydrolyse d'un ester", "RCOOR' + H₂O → RCOOH + R'OH.", "Hydrolyse", &["esterase", "lipase"], 105.0, 55.0, -20.0),
        rule("amide_hydrolysis", "Hydrolyse d'un amide (liaison peptidique)", "RCONHR' + H₂O → RCOOH + R'NH₂.", "Hydrolyse", &["protease", "peptidase", "trypsin", "chymotrypsin", "amidase"], 135.0, 70.0, -10.0),
        rule("glycoside_hydrolysis", "Hydrolyse d'une liaison glycosidique", "Acétal anomérique + H₂O → hémiacétal + alcool.", "Hydrolyse", &["glycosidase", "amylase", "maltase", "sucrase", "invertase", "lactase"], 130.0, 55.0, -16.0),
        rule("anhydride_hydrolysis", "Hydrolyse d'un phosphoanhydride", "P–O–P + H₂O → 2 P–OH (ex. ATP + H₂O → ADP + Pi).", "Hydrolyse", &["atpase", "pyrophosphatase", "apyrase"], 115.0, 60.0, -30.5),
        rule("esterification", "Estérification", "RCOOH + R'OH → RCOOR' + H₂O.", "Condensation", &["lipase", "esterase"], 110.0, 60.0, 20.0),
        rule("amide_formation", "Formation d'une liaison amide (peptidique)", "RCOOH + R'NH₂ → RCONHR' + H₂O.", "Condensation", &["peptidyl transferase", "ligase"], 130.0, 70.0, 10.0),
        rule("alcohol_oxidation", "Oxydation d'un alcool (NAD⁺ → NADH)", "Transfert d'hydrure : alcool primaire → aldéhyde, secondaire → cétone ; cofacteur NAD⁺.", "Oxydoréductase", &["alcohol dehydrogenase", "dehydrogenase", "lactate dehydrogenase"], 125.0, 65.0, 24.0),
        rule("keto_enol", "Tautomérie céto-énolique", "C(=O)–CH ⇌ C(OH)=C.", "Tautomérisation", &["tautomerase", "enolase"], 130.0, 70.0, 40.0),
        rule("aldose_ketose", "Isomérisation aldose ⇌ cétose (énediol)", "Déplacement du carbonyle via un énediol : CHO–CHOH ⇌ CH₂OH–C=O.", "Isomérase", &["isomerase", "xylose isomerase", "glucose isomerase"], 115.0, 58.0, 2.0),
        rule("retro_aldol", "Rétro-aldolisation d'une β-hydroxycétone", "C(=O)–C–C(OH) → C(=O)–CH + O=C (coupure Cα–Cβ).", "Aldolase", &["aldolase", "fructose-bisphosphate aldolase"], 120.0, 70.0, 23.8),
        rule("hemiacetal_cyclization", "Cyclisation chaîne ouverte → hémiacétal", "Addition intramoléculaire d'un OH sur C=O (cycles à 5 ou 6 chaînons).", "Cyclisation", &["mutarotase", "aldose 1-epimerase"], 75.0, 45.0, -20.0),
        rule("hemiacetal_opening", "Ouverture d'un hémiacétal", "Hémiacétal → carbonyle + alcool (mutarotation).", "Cyclisation", &["mutarotase", "aldose 1-epimerase"], 95.0, 65.0, 20.0),
    ]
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

/// All built-in rules: generic graph transformations then the curated glycolysis steps.
pub fn builtin_rules() -> Vec<ReactionRule> {
    let mut v = generic_rules();
    v.extend(curated_rules().iter().map(|(r, _, _)| r.clone()));
    // stored names/descriptions are English; use `rule_name` / `rule_description` for FR/ES
    for r in &mut v {
        r.name = rule_name(r, Lang::En);
        r.description = rule_description(r, Lang::En);
    }
    v
}

fn find_rule(id: &str) -> ReactionRule {
    generic_rules().into_iter().find(|r| r.id == id).expect("known rule id")
}

// ---------------------------------------------------------------------------
// Graph editing helpers
// ---------------------------------------------------------------------------

fn merged(a: &Molecule, b: &Molecule) -> (Molecule, usize) {
    let mut m = a.clone();
    let off = m.merge(b);
    (m, off)
}

fn cut(m: &mut Molecule, a: AtomId, b: AtomId) {
    if let Some(id) = m.bond_between(a, b) {
        m.remove_bond(id);
    }
    reset_h(m, a);
    reset_h(m, b);
}

fn set_order(m: &mut Molecule, a: AtomId, b: AtomId, o: BondOrder) {
    if let Some(id) = m.bond_between(a, b) {
        m.bonds[id].order = o;
    }
    reset_h(m, a);
    reset_h(m, b);
}

fn join(m: &mut Molecule, a: AtomId, b: AtomId, o: BondOrder) {
    m.add_bond(a, b, o);
    reset_h(m, a);
    reset_h(m, b);
}

fn add_oh(m: &mut Molecule, at: AtomId) -> AtomId {
    let mut o = Atom::new(8);
    o.pos = m.atoms[at].pos.add(Vec2::new(0.9, 0.9));
    let id = m.add_atom(o);
    m.add_bond(at, id, BondOrder::Single);
    reset_h(m, at);
    id
}

/// Split into components; lone O atoms (leaving water) are dropped.
fn split_products(m: &Molecule) -> Vec<Molecule> {
    m.split_components()
        .into_iter()
        .filter(|c| !(c.atoms.len() == 1 && c.atoms[0].z == 8 && c.atoms[0].charge == 0))
        .collect()
}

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
    curated: bool,
    /// For curated steps: forced catalysis class check uses the rule.
    class: String,
}

impl Cand {
    fn new(rule_id: &str, reactants: Vec<usize>, products: Vec<Molecule>, hints: Vec<String>) -> Self {
        Cand { rule_id: rule_id.into(), reactants, products, hints, extra_in: vec![], extra_out: vec![], ea_adj: 0.0, dg0: None, curated: false, class: String::new() }
    }
}

fn alcohol_o(groups: &[FunctionalGroup]) -> Vec<(AtomId, GroupKind)> {
    groups
        .iter()
        .filter(|g| matches!(g.kind, GroupKind::PrimaryAlcohol | GroupKind::SecondaryAlcohol | GroupKind::TertiaryAlcohol))
        .map(|g| (g.center, g.kind))
        .collect()
}

/// Terminal phosphate units of a phosphoanhydride: (P, bridging O).
fn terminal_phosphates(m: &Molecule) -> Vec<(AtomId, AtomId)> {
    let mut out = vec![];
    for p in (0..m.atoms.len()).filter(|&i| m.atoms[i].z == 15) {
        let mut bridging = vec![];
        let mut terminal = 0;
        let mut other = 0;
        for (_, b) in m.bonds_of(p) {
            let o = b.other(p);
            if m.atoms[o].z != 8 {
                other += 1;
                continue;
            }
            let hv = heavy_neighbors(m, o);
            if hv.len() == 2 && hv.iter().all(|&x| m.atoms[x].z == 15) {
                bridging.push(o);
            } else if hv.len() == 1 {
                terminal += 1;
            } else {
                other += 1;
            }
        }
        // only the γ-phosphate of a triphosphate (ATP, GTP...) is a kinase donor
        let tri = bridging.first().map_or(false, |&ob| {
            heavy_neighbors(m, ob).into_iter().filter(|&x| x != p).any(|pb| {
                m.neighbors(pb).into_iter().filter(|&o| m.atoms[o].z == 8 && heavy_neighbors(m, o).len() == 2 && heavy_neighbors(m, o).iter().all(|&x| m.atoms[x].z == 15)).count() == 2
            })
        });
        if bridging.len() == 1 && terminal == 3 && other == 0 && tri {
            out.push((p, bridging[0]));
        }
    }
    out
}

fn bridging_c_o(m: &Molecule, p: AtomId) -> Vec<(AtomId, AtomId)> {
    // (ester O, carbon)
    m.neighbors(p)
        .into_iter()
        .filter(|&o| m.atoms[o].z == 8)
        .filter_map(|o| {
            let hv = heavy_neighbors(m, o);
            if hv.len() == 2 && m.atoms[o].charge == 0 {
                hv.into_iter().find(|&x| x != p && m.atoms[x].z == 6).map(|c| (o, c))
            } else {
                None
            }
        })
        .collect()
}

fn class_penalty(k: GroupKind) -> f64 {
    match k {
        GroupKind::PrimaryAlcohol => 0.0,
        GroupKind::SecondaryAlcohol => 12.0,
        _ => 20.0,
    }
}

// --- unary generic rules ---------------------------------------------------

fn unary_candidates(i: usize, m: &Molecule, g: &[FunctionalGroup], env: &Environment, out: &mut Vec<Cand>) {
    let lang = env.lang;
    let base = base_name(m);

    // dephosphorylation of phosphomonoesters
    for gr in g.iter().filter(|gr| gr.kind == GroupKind::PhosphateMonoester) {
        let p = gr.center;
        if m.neighbors(p).iter().any(|&o| m.atoms[o].z == 8 && heavy_neighbors(m, o).iter().any(|&x| m.atoms[x].z == 15)) {
            continue; // part of a phosphoanhydride: handled by anhydride hydrolysis
        }
        for (o, _c) in bridging_c_o(m, p) {
            let mut mm = m.clone();
            cut(&mut mm, p, o);
            add_oh(&mut mm, p);
            let parts = split_products(&mm);
            if parts.len() == 2 {
                let mut c = Cand::new("dephosphorylation", vec![i], parts, vec![tr3!(lang, "{} dephosphorylated", "{} déphosphorylé", "{} desfosforilado", base), "Pi".into()]);
                c.extra_in.push("H2O".into());
                out.push(c);
            }
        }
    }
    for gr in g {
        match gr.kind {
            GroupKind::Ester => {
                let (c, o) = (gr.atoms[0], gr.atoms[2]);
                let mut mm = m.clone();
                cut(&mut mm, c, o);
                add_oh(&mut mm, c);
                let parts = split_products(&mm);
                let n = parts.len();
                let mut cd = Cand::new("ester_hydrolysis", vec![i], parts, vec![lang.pick("Carboxylic acid", "Acide carboxylique", "Ácido carboxílico").to_string(), lang.pick("Alcohol", "Alcool", "Alcohol").to_string()][..n.min(2)].to_vec());
                cd.extra_in.push("H2O".into());
                out.push(cd);
            }
            GroupKind::Amide => {
                let (c, n) = (gr.atoms[0], gr.atoms[2]);
                let mut mm = m.clone();
                cut(&mut mm, c, n);
                add_oh(&mut mm, c);
                let parts = split_products(&mm);
                let k = parts.len();
                let mut cd = Cand::new("amide_hydrolysis", vec![i], parts, vec![lang.pick("Carboxylic acid", "Acide carboxylique", "Ácido carboxílico").to_string(), lang.pick("Amine", "Amine", "Amina").to_string()][..k.min(2)].to_vec());
                cd.extra_in.push("H2O".into());
                out.push(cd);
            }
            GroupKind::Acetal => {
                let c = gr.center;
                for &o in &gr.atoms[1..] {
                    let mut mm = m.clone();
                    let before = mm.components().len();
                    cut(&mut mm, c, o);
                    add_oh(&mut mm, c);
                    let parts = split_products(&mm);
                    if mm.components().len() > before {
                        let mut cd = Cand::new("glycoside_hydrolysis", vec![i], parts, vec![tr3!(lang, "{} (hemiacetal)", "{} (hémiacétal)", "{} (hemiacetal)", base), lang.pick("Alcohol", "Alcool", "Alcohol").to_string()]);
                        cd.extra_in.push("H2O".into());
                        out.push(cd);
                    }
                }
            }
            GroupKind::Phosphoanhydride => {
                let (p1, o, p2) = (gr.atoms[0], gr.atoms[1], gr.atoms[2]);
                let mut mm = m.clone();
                cut(&mut mm, p1, o);
                add_oh(&mut mm, p1);
                let _ = p2;
                let parts = split_products(&mm);
                let k = parts.len();
                let is_pi = parts.iter().any(|x| is_species(x, "Pi"));
                let mut cd = Cand::new("anhydride_hydrolysis", vec![i], parts, vec![lang.pick("Phosphate", "Phosphate", "Fosfato").to_string(), lang.pick("Phosphate", "Phosphate", "Fosfato").to_string()][..k.min(2)].to_vec());
                if is_pi {
                    cd.ea_adj = -5.0; // terminal phosphate release is the usual ATPase channel
                }
                cd.extra_in.push("H2O".into());
                out.push(cd);
            }
            GroupKind::Hemiacetal => {
                // ring opening: break C–O(R), C–OH becomes C=O
                let (c, oh, or) = (gr.atoms[0], gr.atoms[1], gr.atoms[2]);
                let mut mm = m.clone();
                cut(&mut mm, c, or);
                set_order(&mut mm, c, oh, BondOrder::Double);
                let parts = split_products(&mm);
                let nm = tr3!(lang, "{} (open chain)", "{} (chaîne ouverte)", "{} (cadena abierta)", base);
                out.push(Cand::new("hemiacetal_opening", vec![i], parts, vec![nm.clone(), nm]));
            }
            GroupKind::Ketone | GroupKind::Aldehyde => {
                let c = gr.center;
                let o = gr.atoms[1];
                // keto–enol
                for a in heavy_neighbors(m, c) {
                    if a != o && m.atoms[a].z == 6 && only_single(m, a) && m.total_h(a) > 0 {
                        let mut mm = m.clone();
                        set_order(&mut mm, c, o, BondOrder::Single);
                        set_order(&mut mm, c, a, BondOrder::Double);
                        out.push(Cand::new("keto_enol", vec![i], vec![mm], vec![tr3!(lang, "{} (enol)", "{} (énol)", "{} (enol)", base)]));
                    }
                }
                // aldose ⇌ ketose : α-hydroxy carbonyl
                for b in heavy_neighbors(m, c) {
                    if b == o || m.atoms[b].z != 6 || !only_single(m, b) || m.total_h(b) == 0 {
                        continue;
                    }
                    for ob in heavy_neighbors(m, b) {
                        if m.atoms[ob].z == 8 && m.total_h(ob) > 0 && heavy_neighbors(m, ob).len() == 1 && m.bond_between(b, ob).map(|id| m.bonds[id].order == BondOrder::Single).unwrap_or(false) {
                            let mut mm = m.clone();
                            set_order(&mut mm, c, o, BondOrder::Single);
                            set_order(&mut mm, b, ob, BondOrder::Double);
                            let nm = if gr.kind == GroupKind::Aldehyde { tr3!(lang, "{} (ketose)", "{} (cétose)", "{} (cetosa)", base) } else { tr3!(lang, "{} (aldose)", "{} (aldose)", "{} (aldosa)", base) };
                            out.push(Cand::new("aldose_ketose", vec![i], vec![mm], vec![nm]));
                        }
                    }
                }
                // retro-aldol: C(=O)–Cα–Cβ(OH)
                for alpha in heavy_neighbors(m, c) {
                    if alpha == o || m.atoms[alpha].z != 6 || !only_single(m, alpha) {
                        continue;
                    }
                    for beta in heavy_neighbors(m, alpha) {
                        if beta == c || m.atoms[beta].z != 6 || !only_single(m, beta) || m.total_h(beta) == 0 {
                            continue;
                        }
                        for ob in heavy_neighbors(m, beta) {
                            if m.atoms[ob].z == 8 && m.total_h(ob) > 0 && heavy_neighbors(m, ob).len() == 1 {
                                let mut mm = m.clone();
                                let before = mm.components().len();
                                cut(&mut mm, alpha, beta);
                                set_order(&mut mm, beta, ob, BondOrder::Double);
                                if mm.components().len() > before {
                                    let parts = split_products(&mm);
                                    out.push(Cand::new("retro_aldol", vec![i], parts, vec![tr3!(lang, "{} (ketone fragment)", "{} (fragment cétonique)", "{} (fragmento cetónico)", base), tr3!(lang, "{} (carbonyl fragment)", "{} (fragment carbonylé)", "{} (fragmento carbonílico)", base)]));
                                }
                            }
                        }
                    }
                }
                // cyclisation into a hemiacetal (5 or 6 membered ring)
                for (oa, kind) in alcohol_o(g) {
                    if let Some(path) = shortest_path(m, oa, c) {
                        let ring = path.len();
                        if (ring == 5 || ring == 6) && !path.contains(&o) {
                            let mut mm = m.clone();
                            set_order(&mut mm, c, o, BondOrder::Single);
                            join(&mut mm, c, oa, BondOrder::Single);
                            let mut cd = Cand::new("hemiacetal_cyclization", vec![i], vec![mm], vec![tr3!(lang, "{} (cyclic hemiacetal)", "{} (hémiacétal cyclique)", "{} (hemiacetal cíclico)", base)]);
                            cd.dg0 = Some(if ring == 6 { -20.0 } else { -10.0 });
                            cd.ea_adj = class_penalty(kind) * 0.25;
                            out.push(cd);
                        }
                    }
                }
            }
            _ => {}
        }
    }
    // alcohol oxidation with NAD+ supplied by a dehydrogenase present in the environment
    let rule = find_rule("alcohol_oxidation");
    if rule.enzymes.iter().any(|e| env_has(env, e)) {
        for (o, kind) in alcohol_o(g) {
            if let Some(cd) = oxidation_cand(lang, i, None, m, o, kind, &base) {
                out.push(cd);
            }
        }
    }
}

fn oxidation_cand(lang: Lang, i: usize, nad: Option<usize>, m: &Molecule, o: AtomId, kind: GroupKind, base: &str) -> Option<Cand> {
    if kind == GroupKind::TertiaryAlcohol {
        return None;
    }
    let c = heavy_neighbors(m, o).first().copied()?;
    let mut mm = m.clone();
    set_order(&mut mm, c, o, BondOrder::Double);
    let nm = if kind == GroupKind::PrimaryAlcohol { tr3!(lang, "{} (aldehyde)", "{} (aldéhyde)", "{} (aldehído)", base) } else { tr3!(lang, "{} (ketone)", "{} (cétone)", "{} (cetona)", base) };
    let mut products = vec![mm];
    products.push(lib_get("NADH")?.mol.clone());
    let mut cd = Cand::new("alcohol_oxidation", match nad { Some(j) => vec![i, j], None => vec![i] }, products, vec![nm, "NADH".into()]);
    cd.dg0 = Some(if kind == GroupKind::PrimaryAlcohol { 24.0 } else { 21.0 });
    if nad.is_none() {
        cd.extra_in.push("NAD+".into());
    }
    cd.extra_out.push("H+".into());
    Some(cd)
}

// --- binary generic rules -----------------------------------------------------

fn binary_candidates(lang: Lang, i: usize, j: usize, a: &Molecule, ga: &[FunctionalGroup], b: &Molecule, gb: &[FunctionalGroup], out: &mut Vec<Cand>) {
    let (na, nb) = (base_name(a), base_name(b));
    // phosphorylation: i = ATP-like donor, j = alcohol
    // acceptors are not already phosphorylated (curated steps cover phosphosugar kinases)
    let b_has_p = b.atoms.iter().any(|x| x.z == 15);
    for (p, ob) in terminal_phosphates(a) {
        if b_has_p {
            break;
        }
        for (oa, kind) in alcohol_o(gb) {
            let (mut mm, off) = merged(b, a);
            let (p, ob) = (p + off, ob + off);
            join(&mut mm, oa, p, BondOrder::Single);
            cut(&mut mm, p, ob);
            let parts = split_products(&mm);
            if parts.len() == 2 {
                let mut c = Cand::new("phosphorylation_atp", vec![j, i], parts, vec![tr3!(lang, "{} (O{}-phosphate)", "{} (O{}-phosphate)", "{} (O{}-fosfato)", nb, oa + 1), tr3!(lang, "{} (dephosphorylated)", "{} (déphosphorylé)", "{} (desfosforilado)", na)]);
                c.ea_adj = class_penalty(kind);
                out.push(c);
            }
        }
    }
    // condensations: i = carboxylic acid, j = alcohol / amine
    for ga_ in ga.iter().filter(|x| x.kind == GroupKind::CarboxylicAcid) {
        let (cc, oh) = (ga_.atoms[0], ga_.atoms[2]);
        for (oa, kind) in alcohol_o(gb) {
            let (mut mm, off) = merged(a, b);
            cut(&mut mm, cc, oh);
            join(&mut mm, cc, oa + off, BondOrder::Single);
            let parts = split_products(&mm);
            if parts.len() == 1 {
                let mut c = Cand::new("esterification", vec![i, j], parts, vec![tr3!(lang, "Ester of {} and {}", "Ester de {} et {}", "Éster de {} y {}", na, nb)]);
                c.extra_out.push("H2O".into());
                c.ea_adj = class_penalty(kind) * 0.5;
                out.push(c);
            }
        }
        for gn in gb.iter().filter(|x| matches!(x.kind, GroupKind::PrimaryAmine | GroupKind::SecondaryAmine)) {
            let nn = gn.center;
            if b.total_h(nn) == 0 {
                continue;
            }
            let (mut mm, off) = merged(a, b);
            cut(&mut mm, cc, oh);
            join(&mut mm, cc, nn + off, BondOrder::Single);
            let parts = split_products(&mm);
            if parts.len() == 1 {
                let mut c = Cand::new("amide_formation", vec![i, j], parts, vec![tr3!(lang, "Amide of {} and {}", "Amide de {} et {}", "Amida de {} y {}", na, nb)]);
                c.extra_out.push("H2O".into());
                out.push(c);
            }
        }
    }
    // oxidation with an explicit NAD+ reactant (i = alcohol, j = NAD+)
    if is_species(b, "NAD+") {
        for (o, kind) in alcohol_o(ga) {
            if let Some(c) = oxidation_cand(lang, i, Some(j), a, o, kind, &na) {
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
        c.curated = true;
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

fn all_rules_map() -> &'static Vec<ReactionRule> {
    static R: OnceLock<Vec<ReactionRule>> = OnceLock::new();
    R.get_or_init(builtin_rules)
}

/// Eyring rate constant for an activation free energy in kJ/mol at temperature `t`.
pub fn eyring_rate(ea_kj: f64, t: f64) -> f64 {
    (K_B * t / H_PLANCK) * (-ea_kj / (R_KJ * t)).exp()
}

fn is_counted(label: &str) -> bool {
    label != "H2O" && label != "H+"
}

/// Enumerate possible reactions among `reactants` and rank them probabilistically.
pub fn predict(reactants: &[Molecule], env: &Environment) -> Vec<ReactionOutcome> {
    let n = reactants.len();
    let groups: Vec<Vec<FunctionalGroup>> = reactants.iter().map(detect_groups).collect();
    let mut cands: Vec<Cand> = Vec::new();
    for i in 0..n {
        unary_candidates(i, &reactants[i], &groups[i], env, &mut cands);
    }
    for i in 0..n {
        for j in 0..n {
            if i != j {
                binary_candidates(env.lang, i, j, &reactants[i], &groups[i], &reactants[j], &groups[j], &mut cands);
            }
        }
    }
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
        if idx < n_generic && curated_fam.iter().any(|(cr, fam)| *cr == r && fam.contains(&c.rule_id.as_str())) {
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
    let rules = all_rules_map();
    let mut outs: Vec<ReactionOutcome> = Vec::new();
    for c in kept {
        let Some(rule) = rules.iter().find(|r| r.id == c.rule_id) else { continue };
        let cat_enzyme = rule.enzymes.iter().find(|e| env_has(env, e));
        let needs_mg = rule.class == "Kinase";
        let phos = c.reactants.iter().any(|&i| groups[i].iter().any(|g| g.kind == GroupKind::PhosphateMonoester));
        let needs_phos = matches!(rule.id.as_str(), "aldose_ketose" | "retro_aldol");
        let catalyzed = cat_enzyme.is_some() && (!needs_mg || env.magnesium) && (!needs_phos || phos);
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
            rule_name: rule_name(rule, env.lang),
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
