//! mhchem-style chemical equations: parsing, balancing, rendering.
//!
//! # Syntax accepted
//! `\ce{...}` or the bare inner text. Terms are separated by `+` (a `+` that is
//! preceded by a space, or that is neither directly after `^` nor followed by a
//! space/end, so `NAD+ + H2O` and `2H2+O2` both work). Arrows: `->`, `<-`, `<=>`,
//! `<->`, `→`, `←`, `⇌`, `↔`, optionally followed by `[above][below]` (the
//! content may be wrapped in braces). Coefficients: integers, fractions (`1/2`) or
//! decimals (`0.5`); non-integer coefficients are scaled to integers.
//!
//! Species: formulas (`Ca(OH)2`, `[Fe(CN)6]^4-`, `CuSO4.5H2O`, `CuSO4*5H2O`),
//! charges (`^2-`, `^{2-}`, `^-`, `^+`, `^3+`, or shorthand trailing `+`/`-` as in
//! `H+`, `OH-`, `NAD+`), states `(s) (l) (g) (aq)`, electrons `e-`, and names
//! (`ATP`, `G6P`, `"D-Glucose"`) resolved through an alias table and the
//! named-molecule library of `structura-core`.
//!
//! # Ionization convention for aliases
//! The alias table (see [`alias_names`]) uses the neutral, fully protonated forms
//! (ATP = C10H16N5O13P3, Pi = H3PO4, NAD+ keeps its +1 on the pyridinium). If the
//! user writes an explicit charge on an alias (`ATP^4-`), hydrogens are removed to
//! match (C10H12N5O13P3, charge -4).
//!
//! # Rendering of arrows with labels
//! * mhchem: `->[above][below]`; LaTeX: `\xrightarrow[below]{above}`;
//! * Unicode text: `→[above][below]`;
//! * rich runs: the arrow is a `Normal` run, then the above-text is a `Super` run
//!   and the below-text a `Sub` run (each only if present).

use serde::{Deserialize, Serialize};
use std::cell::Cell;
pub use structura_core::Lang;

thread_local! {
    static LANG: Cell<Lang> = const { Cell::new(Lang::En) };
}

/// Run `f` with the message language set to `lang` (thread-local, restored after).
pub(crate) fn with_lang<T>(lang: Lang, f: impl FnOnce() -> T) -> T {
    let old = LANG.with(|l| l.replace(lang));
    let r = f();
    LANG.with(|l| l.set(old));
    r
}

/// Change the thread-local message language until the enclosing `with_lang` ends.
pub(crate) fn set_lang(l: Lang) {
    LANG.with(|c| c.set(l));
}

pub(crate) fn cur_lang() -> Lang {
    LANG.with(|l| l.get())
}

/// Pick a message according to the current thread-local language.
pub fn tr_str(en: &str, fr: &str, es: &str) -> String {
    cur_lang().pick(en, fr, es).to_string()
}
use std::collections::{BTreeMap, BTreeSet};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum Arrow {
    /// `->`
    Forward,
    /// `<-`
    Backward,
    /// `<=>`
    Equilibrium,
    /// `<->` resonance
    Resonance,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Term {
    pub coefficient: u32,
    /// Formula or name as written (e.g. "C6H12O6", "ATP", "SO4^2-", "H2O(l)").
    pub species: String,
    /// Element counts if the species is a parsable formula or a known name.
    pub composition: Option<std::collections::BTreeMap<String, i64>>,
    pub charge: i32,
    /// "(s)", "(aq)", ... if present.
    pub state: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Equation {
    pub reactants: Vec<Term>,
    pub products: Vec<Term>,
    pub arrow: Arrow,
    /// Text above the arrow (`->[{above}][{below}]`), e.g. an enzyme name.
    pub above: Option<String>,
    pub below: Option<String>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum Script {
    Normal,
    Sub,
    Super,
}

/// A run of text with a vertical position, for rendering in the GUI.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct RichRun {
    pub text: String,
    pub script: Script,
}

// ---------------------------------------------------------------------------
// Elements
// ---------------------------------------------------------------------------

const SYMBOLS: [&str; 118] = [
    "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg", "Al", "Si", "P", "S", "Cl",
    "Ar", "K", "Ca", "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge", "As",
    "Se", "Br", "Kr", "Rb", "Sr", "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In",
    "Sn", "Sb", "Te", "I", "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb",
    "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg", "Tl",
    "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th", "Pa", "U", "Np", "Pu", "Am", "Cm", "Bk",
    "Cf", "Es", "Fm", "Md", "No", "Lr", "Rf", "Db", "Sg", "Bh", "Hs", "Mt", "Ds", "Rg", "Cn", "Nh",
    "Fl", "Mc", "Lv", "Ts", "Og",
];

/// True for any of the 118 element symbols (checks core's table, then a built-in list).
pub fn is_element(sym: &str) -> bool {
    structura_core::by_symbol(sym).is_some_and(|e| e.z != 0) || SYMBOLS.contains(&sym)
}

// ---------------------------------------------------------------------------
// Aliases (biochemical species)
// ---------------------------------------------------------------------------

struct Alias {
    names: &'static [&'static str],
    /// Neutral, fully protonated formula (parsed by the formula parser).
    formula: &'static str,
    charge: i32,
    smiles: &'static str,
}

macro_rules! al {
    ([$($n:expr),+], $f:expr, $q:expr, $s:expr) => {
        Alias { names: &[$($n),+], formula: $f, charge: $q, smiles: $s }
    };
}

static ALIASES: &[Alias] = &[
    al!(["Glc", "Glucose", "Glucose-pyranose"], "C6H12O6", 0, "OCC1OC(O)C(O)C(O)C1O"),
    al!(["Fru", "Fructose"], "C6H12O6", 0, "OCC1(O)OC(CO)C(O)C1O"),
    al!(["G6P"], "C6H13O9P", 0, "OC1OC(COP(=O)(O)O)C(O)C(O)C1O"),
    al!(["F6P"], "C6H13O9P", 0, "OCC1(O)OC(COP(=O)(O)O)C(O)C1O"),
    al!(["G1P"], "C6H13O9P", 0, "OCC1OC(OP(=O)(O)O)C(O)C(O)C1O"),
    al!(["F16BP", "FBP", "F1,6BP"], "C6H14O12P2", 0, "OP(=O)(O)OCC1(O)OC(COP(=O)(O)O)C(O)C1O"),
    al!(["DHAP"], "C3H7O6P", 0, "OCC(=O)COP(=O)(O)O"),
    al!(["GAP", "G3P"], "C3H7O6P", 0, "O=CC(O)COP(=O)(O)O"),
    al!(["BPG", "1,3BPG"], "C3H8O10P2", 0, "OP(=O)(O)OC(=O)C(O)COP(=O)(O)O"),
    al!(["3PG"], "C3H7O7P", 0, "OC(=O)C(O)COP(=O)(O)O"),
    al!(["2PG"], "C3H7O7P", 0, "OC(=O)C(CO)OP(=O)(O)O"),
    al!(["PEP"], "C3H5O6P", 0, "C=C(OP(=O)(O)O)C(=O)O"),
    al!(["Pyr", "Pyruvate"], "C3H4O3", 0, "CC(=O)C(=O)O"),
    al!(["Lac", "Lactate"], "C3H6O3", 0, "CC(O)C(=O)O"),
    al!(["Cit", "Citrate"], "C6H8O7", 0, "OC(=O)CC(O)(CC(=O)O)C(=O)O"),
    al!(["OAA", "Oxaloacetate"], "C4H4O5", 0, "OC(=O)CC(=O)C(=O)O"),
    al!(["Suc", "Succinate"], "C4H6O4", 0, "OC(=O)CCC(=O)O"),
    al!(["Fum", "Fumarate"], "C4H4O4", 0, "OC(=O)C=CC(=O)O"),
    al!(["Mal", "Malate"], "C4H6O5", 0, "OC(=O)CC(O)C(=O)O"),
    al!(["aKG", "AKG"], "C5H6O5", 0, "OC(=O)CCC(=O)C(=O)O"),
    al!(["Pi", "Phosphate"], "H3O4P", 0, "OP(=O)(O)O"),
    al!(["PPi", "Pyrophosphate"], "H4O7P2", 0, "OP(=O)(O)OP(=O)(O)O"),
    al!(["ATP"], "C10H16N5O13P3", 0,
        "Nc1ncnc2c1ncn2C1OC(COP(=O)(O)OP(=O)(O)OP(=O)(O)O)C(O)C1O"),
    al!(["ADP"], "C10H15N5O10P2", 0, "Nc1ncnc2c1ncn2C1OC(COP(=O)(O)OP(=O)(O)O)C(O)C1O"),
    al!(["AMP"], "C10H14N5O7P", 0, "Nc1ncnc2c1ncn2C1OC(COP(=O)(O)O)C(O)C1O"),
    al!(["NAD+", "NAD"], "C21H28N7O14P2", 1,
        "NC(=O)c1ccc[n+](c1)C1OC(COP(=O)(O)OP(=O)(O)OCC2OC(C(O)C2O)n2cnc3c(N)ncnc23)C(O)C1O"),
    al!(["NADH"], "C21H29N7O14P2", 0,
        "NC(=O)C1=CN(C=CC1)C1OC(COP(=O)(O)OP(=O)(O)OCC2OC(C(O)C2O)n2cnc3c(N)ncnc23)C(O)C1O"),
    al!(["NADP+", "NADP"], "C21H29N7O17P3", 1,
        "NC(=O)c1ccc[n+](c1)C1OC(COP(=O)(O)OP(=O)(O)OCC2OC(C(OP(=O)(O)O)C2O)n2cnc3c(N)ncnc23)C(O)C1O"),
    al!(["NADPH"], "C21H30N7O17P3", 0,
        "NC(=O)C1=CN(C=CC1)C1OC(COP(=O)(O)OP(=O)(O)OCC2OC(C(OP(=O)(O)O)C2O)n2cnc3c(N)ncnc23)C(O)C1O"),
    al!(["FAD"], "C27H33N9O15P2", 0,
        "CC1=CC2=C(C=C1C)N(C3=NC(=O)NC(=O)C3=N2)CC(C(C(COP(=O)(O)OP(=O)(O)OCC4C(C(C(O4)N5C=NC6=C(N=CN=C65)N)O)O)O)O)O"),
    al!(["FADH2"], "C27H35N9O15P2", 0,
        "CC1=CC2=C(C=C1C)N(C3=C(N2)C(=O)NC(=O)N3)CC(C(C(COP(=O)(O)OP(=O)(O)OCC4C(C(C(O4)N5C=NC6=C(N=CN=C65)N)O)O)O)O)O"),
    al!(["CoA", "CoASH"], "C21H36N7O16P3S", 0,
        "CC(C)(COP(=O)(O)OP(=O)(O)OCC1OC(C(C1OP(=O)(O)O)O)n1cnc2c(N)ncnc12)C(O)C(=O)NCCC(=O)NCCS"),
    al!(["acetyl-CoA", "AcCoA", "Acetyl-CoA"], "C23H38N7O17P3S", 0,
        "CC(=O)SCCNC(=O)CCNC(=O)C(O)C(C)(C)COP(=O)(O)OP(=O)(O)OCC1OC(C(C1OP(=O)(O)O)O)n1cnc2c(N)ncnc12"),
];

fn find_alias(name: &str) -> Option<&'static Alias> {
    ALIASES.iter().find(|a| a.names.contains(&name))
}

/// All alias names known to the equation parser (ATP, ADP, Pi, NAD+, G6P...).
pub fn alias_names() -> Vec<&'static str> {
    ALIASES.iter().flat_map(|a| a.names.iter().copied()).collect()
}

/// SMILES for an alias (exact name, then case-insensitive).
pub fn alias_smiles(name: &str) -> Option<&'static str> {
    find_alias(name)
        .or_else(|| {
            ALIASES
                .iter()
                .find(|a| a.names.iter().any(|n| n.eq_ignore_ascii_case(name)))
        })
        .map(|a| a.smiles)
}

/// Neutral molecular formula string and charge of an alias.
pub fn alias_formula(name: &str) -> Option<(&'static str, i32)> {
    find_alias(name).map(|a| (a.formula, a.charge))
}

fn library_composition(name: &str) -> Option<(BTreeMap<String, i64>, i32)> {
    let (_, smi) = structura_core::library::named_molecules()
        .into_iter()
        .find(|(n, _)| n.eq_ignore_ascii_case(name))?;
    let m = structura_core::io::smiles::parse_smiles(smi).ok()?;
    let mut comp = BTreeMap::new();
    for (z, n) in m.element_counts() {
        comp.insert(structura_core::element(z).symbol.to_string(), n as i64);
    }
    Some((comp, m.net_charge()))
}

// ---------------------------------------------------------------------------
// Species parsing
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, PartialEq)]
enum Tok {
    Text(String),
    Sub(String),
    Lead(String),
    Dot,
}

#[derive(Debug, Clone)]
struct Species {
    toks: Vec<Tok>,
    charge: i32,
    state: Option<String>,
    composition: Option<BTreeMap<String, i64>>,
}

fn split_state(s: &str) -> (&str, Option<String>) {
    for st in ["(aq)", "(s)", "(l)", "(g)"] {
        if s.len() > st.len() && s.ends_with(st) {
            return (&s[..s.len() - st.len()], Some(st.to_string()));
        }
    }
    (s, None)
}

fn parse_charge_spec(spec: &str) -> Option<i32> {
    let spec: String = spec.trim().chars().map(|c| if c == '−' { '-' } else { c }).collect();
    let spec = spec.strip_prefix('{').and_then(|x| x.strip_suffix('}')).unwrap_or(&spec);
    if spec.is_empty() {
        return None;
    }
    if spec.chars().all(|c| c == '+') {
        return Some(spec.len() as i32);
    }
    if spec.chars().all(|c| c == '-') {
        return Some(-(spec.len() as i32));
    }
    // 2- / 3+
    let digits: String = spec.chars().take_while(|c| c.is_ascii_digit()).collect();
    let rest = &spec[digits.len()..];
    if !digits.is_empty() && (rest == "+" || rest == "-") {
        let n: i32 = digits.parse().ok()?;
        return Some(if rest == "+" { n } else { -n });
    }
    // +2 / -3
    if let Some(r) = spec.strip_prefix('+') {
        return r.parse::<i32>().ok();
    }
    if let Some(r) = spec.strip_prefix('-') {
        return r.parse::<i32>().ok().map(|n| -n);
    }
    None
}

/// Returns (body, charge, explicit_caret).
fn split_charge(s: &str) -> Result<(&str, i32, bool), String> {
    if let Some(idx) = s.rfind('^') {
        let body = &s[..idx];
        let spec = &s[idx + 1..];
        if body.is_empty() {
            return Err(tr!("charge \"^{spec}\" without a species", "charge « ^{spec} » sans espèce", "carga \"^{spec}\" sin especie"));
        }
        let q = parse_charge_spec(spec).ok_or_else(|| tr!("invalid charge \"^{spec}\"", "charge invalide « ^{spec} »", "carga no válida \"^{spec}\""))?;
        return Ok((body, q, true));
    }
    let trimmed = s.trim_end_matches(['+', '-', '−']);
    let tail = &s[trimmed.len()..];
    if !trimmed.is_empty() && !tail.is_empty() {
        let plus = tail.chars().filter(|&c| c == '+').count() as i32;
        let minus = tail.chars().count() as i32 - plus;
        if minus == 0 {
            return Ok((trimmed, plus, false));
        }
        if plus == 0 {
            return Ok((trimmed, -minus, false));
        }
    }
    Ok((s, 0, false))
}

struct FormulaParser {
    c: Vec<char>,
    i: usize,
    toks: Vec<Tok>,
}

fn add_scaled(into: &mut BTreeMap<String, i64>, from: &BTreeMap<String, i64>, k: i64) {
    for (e, n) in from {
        *into.entry(e.clone()).or_insert(0) += n * k;
    }
}

impl FormulaParser {
    fn peek(&self) -> Option<char> {
        self.c.get(self.i).copied()
    }
    fn number(&mut self) -> Result<Option<i64>, String> {
        let start = self.i;
        while self.peek().is_some_and(|c| c.is_ascii_digit()) {
            self.i += 1;
        }
        if start == self.i {
            return Ok(None);
        }
        let s: String = self.c[start..self.i].iter().collect();
        let n: i64 = s.parse().map_err(|_| tr!("number too large", "nombre trop grand", "número demasiado grande"))?;
        if n > 100_000 {
            return Err(tr!("number too large", "nombre trop grand", "número demasiado grande"));
        }
        Ok(Some(n))
    }
    fn is_dot(c: char) -> bool {
        matches!(c, '.' | '*' | '·' | '•')
    }
    fn seq(&mut self, close: Option<char>) -> Result<BTreeMap<String, i64>, String> {
        let mut out = BTreeMap::new();
        let mut any = false;
        loop {
            let Some(c) = self.peek() else {
                if close.is_some() {
                    return Err(tr!("unclosed parenthesis", "parenthèse non fermée", "paréntesis sin cerrar"));
                }
                break;
            };
            if c == ')' || c == ']' {
                if close == Some(c) {
                    break;
                }
                return Err(tr!("unexpected \"{c}\"", "« {c} » inattendu", "\"{c}\" inesperado"));
            }
            if Self::is_dot(c) {
                if close.is_some() {
                    return Err(tr!("unexpected hydrate dot inside parentheses", "point de coordination inattendu dans une parenthèse", "punto de hidratación inesperado entre paréntesis"));
                }
                break;
            }
            if c == '(' || c == '[' {
                let cl = if c == '(' { ')' } else { ']' };
                self.i += 1;
                self.toks.push(Tok::Text(c.to_string()));
                let inner = self.seq(Some(cl))?;
                self.i += 1; // consume close
                self.toks.push(Tok::Text(cl.to_string()));
                let n = self.number()?;
                if let Some(n) = n {
                    self.toks.push(Tok::Sub(n.to_string()));
                }
                add_scaled(&mut out, &inner, n.unwrap_or(1));
                any = true;
            } else if c.is_ascii_uppercase() {
                self.i += 1;
                let mut sym = c.to_string();
                if let Some(l) = self.peek().filter(|l| l.is_ascii_lowercase()) {
                    let two = format!("{c}{l}");
                    if is_element(&two) {
                        sym = two;
                        self.i += 1;
                    }
                }
                if !is_element(&sym) {
                    return Err(tr!("unknown element \"{sym}\"", "élément inconnu « {sym} »", "elemento desconocido \"{sym}\""));
                }
                self.toks.push(Tok::Text(sym.clone()));
                let n = self.number()?;
                if let Some(n) = n {
                    self.toks.push(Tok::Sub(n.to_string()));
                }
                *out.entry(sym).or_insert(0) += n.unwrap_or(1);
                any = true;
            } else {
                return Err(tr!("unexpected character \"{c}\"", "caractère inattendu « {c} »", "carácter inesperado \"{c}\""));
            }
        }
        if !any {
            return Err(tr!("empty formula", "formule vide", "fórmula vacía"));
        }
        Ok(out)
    }
}

fn parse_formula_body(s: &str) -> Result<(Vec<Tok>, BTreeMap<String, i64>), String> {
    let mut p = FormulaParser { c: s.chars().collect(), i: 0, toks: vec![] };
    let mut total = BTreeMap::new();
    loop {
        let mult = p.number()?;
        if let Some(m) = mult {
            p.toks.push(Tok::Lead(m.to_string()));
        }
        let part = p.seq(None)?;
        add_scaled(&mut total, &part, mult.unwrap_or(1));
        match p.peek() {
            Some(c) if FormulaParser::is_dot(c) => {
                p.i += 1;
                p.toks.push(Tok::Dot);
            }
            _ => break,
        }
    }
    Ok((p.toks, total))
}

fn parse_species(raw: &str, resolve: bool) -> Result<Species, String> {
    let t = raw.trim();
    if t.is_empty() {
        return Err(tr!("empty species", "espèce vide", "especie vacía"));
    }
    let (body0, state) = split_state(t);
    let (body, charge, explicit) = split_charge(body0)?;

    // electron
    if body == "e" && charge < 0 {
        return Ok(Species {
            toks: vec![Tok::Text("e".into())],
            charge,
            state,
            composition: Some(BTreeMap::new()),
        });
    }

    // alias (before formulas: "F6P" would otherwise parse as fluorine/phosphorus)
    if let Some(a) = find_alias(body0) {
        return Ok(alias_species(a, body, a.charge, state, resolve));
    }
    if explicit || charge != 0 {
        if let Some(a) = find_alias(body) {
            return Ok(alias_species(a, body, charge, state, resolve));
        }
    }

    if let Ok((toks, comp)) = parse_formula_body(body) {
        return Ok(Species { toks, charge, state, composition: Some(comp) });
    }

    // free name: try the library
    let mut composition = None;
    let mut q = charge;
    if resolve {
        if let Some((mut comp, q0)) = library_composition(body0) {
            q = q0;
            composition = Some({
                comp.retain(|_, n| *n != 0);
                comp
            });
        } else if explicit || charge != 0 {
            if let Some((mut comp, q0)) = library_composition(body) {
                adjust_h(&mut comp, (charge - q0) as i64);
                composition = Some(comp);
            }
        }
    }
    Ok(Species { toks: vec![Tok::Text(body.to_string())], charge: q, state, composition })
}

fn adjust_h(comp: &mut BTreeMap<String, i64>, delta: i64) {
    let h = comp.entry("H".into()).or_insert(0);
    *h = (*h + delta).max(0);
    if *h == 0 {
        comp.remove("H");
    }
}

fn alias_species(
    a: &Alias,
    body: &str,
    charge: i32,
    state: Option<String>,
    resolve: bool,
) -> Species {
    let composition = if resolve {
        parse_formula_body(a.formula).ok().map(|(_, mut comp)| {
            adjust_h(&mut comp, (charge - a.charge) as i64);
            comp
        })
    } else {
        None
    };
    Species { toks: vec![Tok::Text(body.to_string())], charge, state, composition }
}

fn charge_str(q: i32) -> String {
    let sign = if q > 0 { '+' } else { '-' };
    if q.abs() == 1 {
        sign.to_string()
    } else {
        format!("{}{}", q.abs(), sign)
    }
}

#[derive(Debug, Clone, PartialEq)]
enum Piece {
    Text(String),
    Sub(String),
    Super(String),
    Dot,
}

fn pieces_of(raw: &str) -> Vec<Piece> {
    match parse_species(raw, false) {
        Ok(sp) => {
            let mut v: Vec<Piece> = sp
                .toks
                .into_iter()
                .map(|t| match t {
                    Tok::Text(s) | Tok::Lead(s) => Piece::Text(s),
                    Tok::Sub(s) => Piece::Sub(s),
                    Tok::Dot => Piece::Dot,
                })
                .collect();
            if sp.charge != 0 {
                v.push(Piece::Super(charge_str(sp.charge)));
            }
            if let Some(st) = sp.state {
                v.push(Piece::Text(st));
            }
            v
        }
        Err(_) => vec![Piece::Text(raw.to_string())],
    }
}

// ---------------------------------------------------------------------------
// Equation parsing
// ---------------------------------------------------------------------------

fn strip_ce(s: &str) -> Result<&str, String> {
    let mut t = s.trim();
    if t.len() >= 2 && t.starts_with('$') && t.ends_with('$') {
        t = t[1..t.len() - 1].trim();
    }
    if let Some(r) = t.strip_prefix("\\ce") {
        let r = r.trim_start();
        let inner = r
            .strip_prefix('{')
            .and_then(|x| x.strip_suffix('}'))
            .ok_or_else(|| tr!("\\ce must be followed by {{…}}", "« \\ce » doit être suivi de {{…}}", "\\ce debe ir seguido de {{…}}"))?;
        return Ok(inner.trim());
    }
    Ok(t)
}

fn find_arrow(s: &str) -> Result<Option<(usize, usize, Arrow)>, String> {
    const ARROWS: [(&str, Arrow); 9] = [
        ("<=>", Arrow::Equilibrium),
        ("<->", Arrow::Resonance),
        ("->", Arrow::Forward),
        ("<-", Arrow::Backward),
        ("→", Arrow::Forward),
        ("←", Arrow::Backward),
        ("⇌", Arrow::Equilibrium),
        ("↔", Arrow::Resonance),
        ("⟶", Arrow::Forward),
    ];
    let mut depth = 0i32;
    let mut quote = false;
    let mut found = None;
    let mut skip = 0usize;
    for (i, c) in s.char_indices() {
        match c {
            '"' => quote = !quote,
            '(' | '[' | '{' if !quote => depth += 1,
            ')' | ']' | '}' if !quote => depth -= 1,
            _ => {}
        }
        if quote || depth > 0 || i < skip {
            continue;
        }
        if let Some((txt, a)) = ARROWS.iter().find(|(t, _)| s[i..].starts_with(t)) {
            if found.is_some() {
                return Err(tr!("several arrows in the equation", "plusieurs flèches dans l'équation", "varias flechas en la ecuación"));
            }
            found = Some((i, i + txt.len(), *a));
            skip = i + txt.len();
        }
    }
    Ok(found)
}

/// Parse optional `[above][below]` immediately after the arrow. Returns
/// (above, below, rest).
fn parse_labels(s: &str) -> Result<(Option<String>, Option<String>, &str), String> {
    let mut rest = s;
    let mut labels: Vec<Option<String>> = vec![];
    for _ in 0..2 {
        if !rest.starts_with('[') {
            break;
        }
        let mut depth = 0i32;
        let mut end = None;
        for (i, c) in rest.char_indices() {
            match c {
                '[' | '{' => depth += 1,
                ']' | '}' => {
                    depth -= 1;
                    if depth == 0 {
                        end = Some(i);
                        break;
                    }
                }
                _ => {}
            }
        }
        let end = end.ok_or_else(|| tr!("unclosed arrow text \"[\"", "texte de flèche « [ » non fermé", "texto de flecha \"[\" sin cerrar"))?;
        let mut inner = rest[1..end].trim();
        if inner.starts_with('{') && inner.ends_with('}') && inner.len() >= 2 {
            inner = inner[1..inner.len() - 1].trim();
        }
        labels.push(if inner.is_empty() { None } else { Some(inner.to_string()) });
        rest = &rest[end + 1..];
    }
    let mut it = labels.into_iter();
    Ok((it.next().flatten(), it.next().flatten(), rest))
}

fn split_terms(side: &str) -> Vec<String> {
    let chars: Vec<char> = side.chars().collect();
    let mut out = vec![];
    let mut cur = String::new();
    let mut depth = 0i32;
    let mut quote = false;
    for (i, &c) in chars.iter().enumerate() {
        match c {
            '"' => quote = !quote,
            '(' | '[' | '{' if !quote => depth += 1,
            ')' | ']' | '}' if !quote => depth -= 1,
            _ => {}
        }
        if c == '+' && depth <= 0 && !quote {
            let prev = if i > 0 { Some(chars[i - 1]) } else { None };
            let next = chars.get(i + 1).copied();
            let prev_ws = prev.is_none_or(|p| p.is_whitespace());
            let next_ws = next.is_none_or(|n| n.is_whitespace());
            let state_follows = ["(aq)", "(s)", "(l)", "(g)"]
                .iter()
                .any(|st| chars[i + 1..].iter().collect::<String>().starts_with(st));
            let sep = if prev_ws {
                true
            } else if prev == Some('^') || state_follows {
                false
            } else {
                !next_ws
            };
            if sep {
                out.push(std::mem::take(&mut cur));
                continue;
            }
        }
        cur.push(c);
    }
    out.push(cur);
    out
}

type Rat = (i64, i64);

fn gcd_i(a: i128, b: i128) -> i128 {
    let (mut a, mut b) = (a.abs(), b.abs());
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
}

fn split_coeff(t: &str) -> Result<(Rat, &str), String> {
    let t = t.trim();
    let b = t.as_bytes();
    if b.is_empty() || !b[0].is_ascii_digit() {
        return Ok(((1, 1), t));
    }
    let mut i = 0;
    while i < b.len() && b[i].is_ascii_digit() {
        i += 1;
    }
    let int: i64 = t[..i].parse().map_err(|_| tr!("coefficient too large", "coefficient trop grand", "coeficiente demasiado grande"))?;
    let mut num = int;
    let mut den = 1i64;
    if i + 1 < b.len() && b[i] == b'.' && b[i + 1].is_ascii_digit() {
        let st = i + 1;
        let mut j = st;
        while j < b.len() && b[j].is_ascii_digit() {
            j += 1;
        }
        let frac = &t[st..j];
        if frac.len() > 6 {
            return Err(tr!("decimal coefficient too precise", "coefficient décimal trop précis", "coeficiente decimal demasiado preciso"));
        }
        den = 10i64.pow(frac.len() as u32);
        num = int * den + frac.parse::<i64>().unwrap_or(0);
        i = j;
    } else if i + 1 < b.len() && b[i] == b'/' && b[i + 1].is_ascii_digit() {
        let st = i + 1;
        let mut j = st;
        while j < b.len() && b[j].is_ascii_digit() {
            j += 1;
        }
        den = t[st..j].parse().map_err(|_| tr!("invalid denominator", "dénominateur invalide", "denominador no válido"))?;
        i = j;
    }
    if num == 0 || den == 0 {
        return Err(tr!("zero coefficient or denominator", "coefficient nul ou dénominateur nul", "coeficiente o denominador nulo"));
    }
    let g = gcd_i(num as i128, den as i128) as i64;
    Ok(((num / g, den / g), t[i..].trim()))
}

fn parse_side(side: &str) -> Result<Vec<(Rat, Term)>, String> {
    let side = side.trim();
    if side.is_empty() {
        return Ok(vec![]);
    }
    let mut out = vec![];
    for raw in split_terms(side) {
        let raw = raw.trim();
        if raw.is_empty() {
            return Err(tr!("empty term (extra \"+\"?)", "terme vide (« + » en trop ?)", "término vacío (¿\"+\" de más?)"));
        }
        let (coef, rest) = split_coeff(raw)?;
        if rest.is_empty() {
            return Err(tr!("coefficient \"{raw}\" without a species", "coefficient « {raw} » sans espèce", "coeficiente \"{raw}\" sin especie"));
        }
        let rest = if rest.len() >= 2 && rest.starts_with('"') && rest.ends_with('"') {
            &rest[1..rest.len() - 1]
        } else {
            rest
        };
        let sp = parse_species(rest, true).map_err(|e| tr!("species \"{rest}\": {e}", "espèce « {rest} » : {e}", "especie \"{rest}\": {e}"))?;
        out.push((
            coef,
            Term {
                coefficient: 1,
                species: rest.to_string(),
                composition: sp.composition,
                charge: sp.charge,
                state: sp.state,
            },
        ));
    }
    Ok(out)
}

/// Parse `\ce{2H2 + O2 -> 2H2O}` or the bare inner text `2H2 + O2 -> 2H2O`.
pub fn parse_equation(s: &str) -> Result<Equation, String> {
    parse_equation_lang(s, Lang::default())
}

/// Like [`parse_equation`], with error messages in `lang`.
pub fn parse_equation_lang(s: &str, lang: Lang) -> Result<Equation, String> {
    with_lang(lang, || parse_equation_inner(s))
}

fn parse_equation_inner(s: &str) -> Result<Equation, String> {
    let inner = strip_ce(s)?;
    if inner.is_empty() {
        return Err(tr!("empty equation", "équation vide", "ecuación vacía"));
    }
    let (left, right, arrow, above, below) = match find_arrow(inner)? {
        Some((a, b, arrow)) => {
            let (above, below, rest) = parse_labels(&inner[b..])?;
            (&inner[..a], rest, arrow, above, below)
        }
        None => (inner, "", Arrow::Forward, None, None),
    };
    let mut l = parse_side(left)?;
    let mut r = parse_side(right)?;
    if l.is_empty() && r.is_empty() {
        return Err(tr!("empty equation", "équation vide", "ecuación vacía"));
    }
    // scale fractional coefficients to integers
    let mut lcm: i128 = 1;
    for ((_, d), _) in l.iter().chain(r.iter()) {
        let d = *d as i128;
        lcm = lcm / gcd_i(lcm, d) * d;
    }
    if lcm > 1 {
        let mut g: i128 = 0;
        for ((n, d), _) in l.iter().chain(r.iter()) {
            g = gcd_i(g, *n as i128 * (lcm / *d as i128));
        }
        for ((n, d), t) in l.iter_mut().chain(r.iter_mut()) {
            let v = *n as i128 * (lcm / *d as i128) / g.max(1);
            t.coefficient = u32::try_from(v).map_err(|_| tr!("coefficient too large", "coefficient trop grand", "coeficiente demasiado grande"))?;
        }
    } else {
        for ((n, _), t) in l.iter_mut().chain(r.iter_mut()) {
            t.coefficient = u32::try_from(*n).map_err(|_| tr!("coefficient too large", "coefficient trop grand", "coeficiente demasiado grande"))?;
        }
    }
    Ok(Equation {
        reactants: l.into_iter().map(|x| x.1).collect(),
        products: r.into_iter().map(|x| x.1).collect(),
        arrow,
        above,
        below,
    })
}

// ---------------------------------------------------------------------------
// Balancing
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, PartialEq, Debug)]
struct Fr {
    n: i128,
    d: i128,
}

impl Fr {
    fn new(n: i128, d: i128) -> Fr {
        let g = gcd_i(n, d).max(1);
        let s = if d < 0 { -1 } else { 1 };
        Fr { n: s * n / g, d: s * d / g }
    }
    fn int(n: i128) -> Fr {
        Fr { n, d: 1 }
    }
    fn is_zero(self) -> bool {
        self.n == 0
    }
    fn sub(self, o: Fr) -> Fr {
        Fr::new(self.n * o.d - o.n * self.d, self.d * o.d)
    }
    fn add(self, o: Fr) -> Fr {
        Fr::new(self.n * o.d + o.n * self.d, self.d * o.d)
    }
    fn mul(self, o: Fr) -> Fr {
        Fr::new(self.n * o.n, self.d * o.d)
    }
    fn div(self, o: Fr) -> Fr {
        Fr::new(self.n * o.d, self.d * o.n)
    }
}

fn rref(m: &mut [Vec<Fr>], ncols: usize) -> Vec<usize> {
    let mut piv = vec![];
    let mut r = 0;
    for c in 0..ncols {
        if r >= m.len() {
            break;
        }
        let Some(p) = (r..m.len()).find(|&i| !m[i][c].is_zero()) else {
            continue;
        };
        m.swap(r, p);
        let inv = m[r][c];
        for j in 0..ncols {
            m[r][j] = m[r][j].div(inv);
        }
        let prow = m[r].clone();
        for (i, row) in m.iter_mut().enumerate() {
            if i != r && !row[c].is_zero() {
                let f = row[c];
                for j in 0..ncols {
                    row[j] = row[j].sub(prow[j].mul(f));
                }
            }
        }
        piv.push(c);
        r += 1;
    }
    piv
}

/// Scale a rational vector to the smallest positive integer vector, if all
/// entries have the same strict sign.
fn to_positive_ints(v: &[Fr]) -> Option<Vec<i128>> {
    let mut lcm: i128 = 1;
    for x in v {
        lcm = lcm / gcd_i(lcm, x.d) * x.d;
    }
    let mut ints: Vec<i128> = v.iter().map(|x| x.n * (lcm / x.d)).collect();
    if ints.iter().all(|&x| x <= 0) {
        ints.iter_mut().for_each(|x| *x = -*x);
    }
    if ints.iter().any(|&x| x <= 0) {
        return None;
    }
    let g = ints.iter().fold(0, |g, &x| gcd_i(g, x)).max(1);
    Some(ints.into_iter().map(|x| x / g).collect())
}

fn side_totals(terms: &[Term]) -> Result<BTreeMap<String, i64>, String> {
    let mut tot: BTreeMap<String, i64> = BTreeMap::new();
    for t in terms {
        let comp = t
            .composition
            .as_ref()
            .ok_or_else(|| tr!("unknown composition for \"{}\"", "composition inconnue pour « {} »", "composición desconocida para \"{}\"", t.species))?;
        let k = t.coefficient as i64;
        for (e, n) in comp {
            *tot.entry(e.clone()).or_insert(0) += n * k;
        }
        *tot.entry("charge".into()).or_insert(0) += t.charge as i64 * k;
    }
    Ok(tot)
}

impl Equation {
    /// Net imbalance (reactants − products) per element, plus the key `"charge"`.
    /// Only non-zero entries are returned. Fails if a composition is unknown.
    pub fn imbalance(&self) -> Result<BTreeMap<String, i64>, String> {
        let l = side_totals(&self.reactants)?;
        let r = side_totals(&self.products)?;
        let mut keys: BTreeSet<&String> = l.keys().collect();
        keys.extend(r.keys());
        let mut out = BTreeMap::new();
        for k in keys {
            let d = l.get(k).copied().unwrap_or(0) - r.get(k).copied().unwrap_or(0);
            if d != 0 {
                out.insert(k.clone(), d);
            }
        }
        Ok(out)
    }

    /// Like [`Equation::balance`] but also returns an explanatory note when the
    /// system is underdetermined (several independent solutions).
    pub fn balance_with_note(&mut self) -> Result<Option<String>, String> {
        if self.reactants.is_empty() || self.products.is_empty() {
            return Err(tr!("at least one species is needed on each side of the arrow", "il faut au moins une espèce de chaque côté de la flèche", "hace falta al menos una especie a cada lado de la flecha"));
        }
        let nr = self.reactants.len();
        let terms: Vec<&Term> = self.reactants.iter().chain(self.products.iter()).collect();
        let n = terms.len();
        let mut elems: BTreeSet<String> = BTreeSet::new();
        for t in &terms {
            let comp = t.composition.as_ref().ok_or_else(|| {
                tr!("unknown composition for \"{}\": cannot balance", "composition inconnue pour « {} » : impossible d'équilibrer", "composición desconocida para \"{}\": no se puede equilibrar", t.species)
            })?;
            elems.extend(comp.keys().cloned());
        }
        let mut rows: Vec<Vec<Fr>> = vec![];
        for e in &elems {
            rows.push(
                terms
                    .iter()
                    .enumerate()
                    .map(|(j, t)| {
                        let c = t.composition.as_ref().unwrap().get(e).copied().unwrap_or(0);
                        Fr::int(if j < nr { c as i128 } else { -(c as i128) })
                    })
                    .collect(),
            );
        }
        rows.push(
            terms
                .iter()
                .enumerate()
                .map(|(j, t)| Fr::int(if j < nr { t.charge as i128 } else { -(t.charge as i128) }))
                .collect(),
        );
        let piv = rref(&mut rows, n);
        let free: Vec<usize> = (0..n).filter(|c| !piv.contains(c)).collect();
        if free.is_empty() {
            return Err(tr!("equation cannot be balanced (no non-trivial solution): check the formulas and charges", "équation impossible à équilibrer (aucune solution non triviale) : vérifiez les formules et les charges", "ecuación imposible de equilibrar (sin solución no trivial): revise las fórmulas y las cargas"));
        }
        // null-space basis, one vector per free column
        let basis: Vec<Vec<Fr>> = free
            .iter()
            .map(|&f| {
                let mut v = vec![Fr::int(0); n];
                v[f] = Fr::int(1);
                for (r, &pc) in piv.iter().enumerate() {
                    v[pc] = Fr::new(-rows[r][f].n, rows[r][f].d);
                }
                v
            })
            .collect();
        let neg_msg = || tr!("no solution with strictly positive coefficients: the reaction cannot be balanced as written (a species may be on the wrong side)", "aucune solution à coefficients strictement positifs : la réaction n'est pas équilibrable telle qu'écrite (une espèce est peut-être du mauvais côté)", "ninguna solución con coeficientes estrictamente positivos: la reacción no se puede equilibrar tal como está escrita (quizá una especie esté en el lado equivocado)");
        let (ints, note) = if basis.len() == 1 {
            (to_positive_ints(&basis[0]).ok_or_else(neg_msg)?, None)
        } else {
            if basis.len() > 4 {
                return Err(tr!("underdetermined system ({} independent solutions): specify the equation", "système sous-déterminé ({} solutions indépendantes) : précisez l'équation", "sistema subdeterminado ({} soluciones independientes): precise la ecuación", basis.len()));
            }
            let k = basis.len();
            let maxf = 6i128;
            let mut best: Option<(i128, Vec<i128>)> = None;
            let mut f = vec![1i128; k];
            loop {
                let mut x = vec![Fr::int(0); n];
                for (b, &fi) in basis.iter().zip(&f) {
                    for j in 0..n {
                        x[j] = x[j].add(b[j].mul(Fr::int(fi)));
                    }
                }
                if let Some(ints) = to_positive_ints(&x) {
                    let s: i128 = ints.iter().sum();
                    if best.as_ref().is_none_or(|(bs, _)| s < *bs) {
                        best = Some((s, ints));
                    }
                }
                // next combination
                let mut i = 0;
                while i < k {
                    f[i] += 1;
                    if f[i] <= maxf {
                        break;
                    }
                    f[i] = 1;
                    i += 1;
                }
                if i == k {
                    break;
                }
            }
            let (_, ints) = best.ok_or_else(neg_msg)?;
            (
                ints,
                Some(tr!("Underdetermined system ({} independent solutions): the solution with the smallest coefficients was kept.", "Système sous-déterminé ({} solutions indépendantes) : la solution aux plus petits coefficients a été retenue.", "Sistema subdeterminado ({} soluciones independientes): se eligió la solución de menores coeficientes.", k)),
            )
        };
        if ints.iter().any(|&x| x > 1_000_000) {
            return Err(tr!("coefficients too large", "coefficients trop grands", "coeficientes demasiado grandes"));
        }
        for (t, c) in self.reactants.iter_mut().chain(self.products.iter_mut()).zip(ints) {
            t.coefficient = c as u32;
        }
        Ok(note)
    }

    /// Find the smallest positive integer coefficients balancing atoms and charge.
    pub fn balance(&mut self) -> Result<(), String> {
        self.balance_lang(Lang::default())
    }

    /// Like [`Equation::balance`], with error messages in `lang`.
    pub fn balance_lang(&mut self, lang: Lang) -> Result<(), String> {
        self.balance_with_note_lang(lang).map(|_| ())
    }

    /// Like [`Equation::balance_with_note`], with messages in `lang`.
    pub fn balance_with_note_lang(&mut self, lang: Lang) -> Result<Option<String>, String> {
        with_lang(lang, || self.balance_with_note())
    }

    pub fn is_balanced(&self) -> bool {
        if self.reactants.is_empty() || self.products.is_empty() {
            return false;
        }
        if self.reactants.iter().chain(self.products.iter()).any(|t| t.coefficient == 0) {
            return false;
        }
        matches!(self.imbalance(), Ok(m) if m.is_empty())
    }

    // -----------------------------------------------------------------------
    // Rendering
    // -----------------------------------------------------------------------

    fn arrow_mhchem(&self) -> String {
        let a = match self.arrow {
            Arrow::Forward => "->",
            Arrow::Backward => "<-",
            Arrow::Equilibrium => "<=>",
            Arrow::Resonance => "<->",
        };
        match (&self.above, &self.below) {
            (None, None) => a.to_string(),
            (Some(x), None) => format!("{a}[{x}]"),
            (None, Some(y)) => format!("{a}[][{y}]"),
            (Some(x), Some(y)) => format!("{a}[{x}][{y}]"),
        }
    }

    /// `\ce{...}` mhchem source.
    pub fn to_mhchem(&self) -> String {
        let side = |ts: &[Term]| -> String {
            ts.iter()
                .map(|t| {
                    let sp = if t.species.chars().any(char::is_whitespace) {
                        format!("\"{}\"", t.species)
                    } else {
                        t.species.clone()
                    };
                    if t.coefficient > 1 {
                        format!("{} {}", t.coefficient, sp)
                    } else {
                        sp
                    }
                })
                .collect::<Vec<_>>()
                .join(" + ")
        };
        let mut s = side(&self.reactants);
        if !(self.products.is_empty() && self.above.is_none() && self.below.is_none()) {
            s.push(' ');
            s.push_str(&self.arrow_mhchem());
            if !self.products.is_empty() {
                s.push(' ');
                s.push_str(&side(&self.products));
            }
        }
        format!("\\ce{{{s}}}")
    }

    /// Plain LaTeX without mhchem (`\mathrm{C_6H_{12}O_6} \rightarrow ...`).
    ///
    /// Arrows with labels use `\xrightarrow[below]{above}` (amsmath/mathtools).
    pub fn to_latex(&self) -> String {
        fn esc(s: &str) -> String {
            let mut o = String::new();
            for c in s.chars() {
                match c {
                    '_' | '&' | '%' | '#' | '$' | '{' | '}' => {
                        o.push('\\');
                        o.push(c);
                    }
                    '\\' => o.push_str("\\textbackslash{}"),
                    '~' => o.push_str("\\textasciitilde{}"),
                    '^' => o.push_str("\\textasciicircum{}"),
                    ' ' => o.push_str("\\ "),
                    c => o.push(c),
                }
            }
            o
        }
        fn species(raw: &str) -> String {
            let mut o = String::new();
            for p in pieces_of(raw) {
                match p {
                    Piece::Text(t) => o.push_str(&esc(&t)),
                    Piece::Sub(t) => o.push_str(&format!("_{{{t}}}")),
                    Piece::Super(t) => o.push_str(&format!("^{{{t}}}")),
                    Piece::Dot => o.push_str("\\cdot "),
                }
            }
            o
        }
        let side = |ts: &[Term]| -> String {
            ts.iter()
                .map(|t| {
                    let sp = species(&t.species);
                    if t.coefficient > 1 {
                        format!("{}\\,{}", t.coefficient, sp)
                    } else {
                        sp
                    }
                })
                .collect::<Vec<_>>()
                .join(" + ")
        };
        let (plain, x) = match self.arrow {
            Arrow::Forward => ("\\longrightarrow", "\\xrightarrow"),
            Arrow::Backward => ("\\longleftarrow", "\\xleftarrow"),
            Arrow::Equilibrium => ("\\rightleftharpoons", "\\xrightleftharpoons"),
            Arrow::Resonance => ("\\longleftrightarrow", "\\xleftrightarrow"),
        };
        let arrow = if self.above.is_none() && self.below.is_none() {
            plain.to_string()
        } else {
            let mut a = x.to_string();
            if let Some(b) = &self.below {
                a.push_str(&format!("[{}]", species(b)));
            }
            a.push_str(&format!("{{{}}}", self.above.as_deref().map(species).unwrap_or_default()));
            a
        };
        let mut s = side(&self.reactants);
        if !(self.products.is_empty() && self.above.is_none() && self.below.is_none()) {
            s.push_str(&format!(" {arrow}"));
            if !self.products.is_empty() {
                s.push(' ');
                s.push_str(&side(&self.products));
            }
        }
        format!("\\mathrm{{{s}}}")
    }

    fn arrow_unicode(&self) -> &'static str {
        match self.arrow {
            Arrow::Forward => "→",
            Arrow::Backward => "←",
            Arrow::Equilibrium => "⇌",
            Arrow::Resonance => "↔",
        }
    }

    /// Unicode with sub/superscripts: "C₆H₁₂O₆ + 6 O₂ → 6 CO₂ + 6 H₂O".
    /// Arrow labels are written `→[above][below]`.
    pub fn to_unicode(&self) -> String {
        self.runs_inner(true)
            .into_iter()
            .map(|r| match r.script {
                Script::Normal => r.text,
                Script::Sub => r.text.chars().map(subscript_char).collect(),
                Script::Super => r.text.chars().map(superscript_char).collect(),
            })
            .collect()
    }

    /// Rich runs for GUI rendering (see the module docs for arrow labels).
    pub fn to_runs(&self) -> Vec<RichRun> {
        self.runs_inner(false)
    }

    fn runs_inner(&self, flat_labels: bool) -> Vec<RichRun> {
        let mut runs: Vec<RichRun> = vec![];
        let mut push = |text: String, script: Script| {
            if text.is_empty() {
                return;
            }
            if let Some(last) = runs.last_mut() {
                if last.script == script {
                    last.text.push_str(&text);
                    return;
                }
            }
            runs.push(RichRun { text, script });
        };
        let side = |ts: &[Term], push: &mut dyn FnMut(String, Script)| {
            for (i, t) in ts.iter().enumerate() {
                if i > 0 {
                    push(" + ".into(), Script::Normal);
                }
                if t.coefficient > 1 {
                    push(format!("{} ", t.coefficient), Script::Normal);
                }
                for p in pieces_of(&t.species) {
                    match p {
                        Piece::Text(s) => push(s, Script::Normal),
                        Piece::Sub(s) => push(s, Script::Sub),
                        Piece::Super(s) => push(s, Script::Super),
                        Piece::Dot => push("·".into(), Script::Normal),
                    }
                }
            }
        };
        side(&self.reactants, &mut push);
        if !(self.products.is_empty() && self.above.is_none() && self.below.is_none()) {
            push(format!(" {}", self.arrow_unicode()), Script::Normal);
            if flat_labels {
                if let Some(a) = &self.above {
                    push(format!("[{a}]"), Script::Normal);
                }
                if let Some(b) = &self.below {
                    if self.above.is_none() {
                        push("[]".into(), Script::Normal);
                    }
                    push(format!("[{b}]"), Script::Normal);
                }
            } else {
                if let Some(a) = &self.above {
                    push(a.clone(), Script::Super);
                }
                if let Some(b) = &self.below {
                    push(b.clone(), Script::Sub);
                }
            }
            if !self.products.is_empty() {
                push(" ".into(), Script::Normal);
                side(&self.products, &mut push);
            }
        }
        runs
    }
}

fn subscript_char(c: char) -> char {
    match c {
        '0'..='9' => char::from_u32('₀' as u32 + (c as u32 - '0' as u32)).unwrap(),
        '+' => '₊',
        '-' => '₋',
        '(' => '₍',
        ')' => '₎',
        c => c,
    }
}

fn superscript_char(c: char) -> char {
    match c {
        '0' => '⁰',
        '1' => '¹',
        '2' => '²',
        '3' => '³',
        '4' => '⁴',
        '5' => '⁵',
        '6' => '⁶',
        '7' => '⁷',
        '8' => '⁸',
        '9' => '⁹',
        '+' => '⁺',
        '-' | '−' => '⁻',
        '(' => '⁽',
        ')' => '⁾',
        c => c,
    }
}

// ---------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;

    fn coefs(e: &Equation) -> Vec<u32> {
        e.reactants.iter().chain(e.products.iter()).map(|t| t.coefficient).collect()
    }

    fn balanced(s: &str) -> Vec<u32> {
        let mut e = parse_equation(s).unwrap();
        e.balance().unwrap();
        assert!(e.is_balanced(), "{s}");
        coefs(&e)
    }

    #[test]
    fn balance_glucose() {
        assert_eq!(balanced("C6H12O6 + O2 -> CO2 + H2O"), vec![1, 6, 6, 6]);
    }

    #[test]
    fn balance_iron() {
        assert_eq!(balanced("Fe + O2 -> Fe2O3"), vec![4, 3, 2]);
    }

    #[test]
    fn balance_permanganate() {
        assert_eq!(
            balanced("MnO4^- + Fe^2+ + H+ -> Mn^2+ + Fe^3+ + H2O"),
            vec![1, 5, 8, 1, 5, 4]
        );
    }

    #[test]
    fn balance_copper() {
        assert_eq!(
            balanced("\\ce{Cu + HNO3 -> Cu(NO3)2 + NO + H2O}"),
            vec![3, 8, 3, 2, 4]
        );
    }

    #[test]
    fn balance_errors() {
        let mut e = parse_equation("H2 -> O2").unwrap();
        assert!(e.balance().is_err());
        let mut e = parse_equation("H2 + O2 -> H2O + ATPX").unwrap();
        let err = e.balance().unwrap_err();
        assert!(err.contains("ATPX"), "{err}");
        // wrong side: no positive solution
        let mut e = parse_equation("H2O + O2 -> H2").unwrap();
        assert!(e.balance().is_err());
    }

    #[test]
    fn errors_follow_language() {
        let mut eq = parse_equation("H2 -> O2").unwrap();
        assert!(eq.balance_lang(Lang::En).unwrap_err().contains("cannot be balanced"));
        assert!(eq.balance_lang(Lang::Fr).unwrap_err().contains("impossible à équilibrer"));
        assert!(eq.balance_lang(Lang::Es).unwrap_err().contains("imposible de equilibrar"));
        assert!(parse_equation_lang("", Lang::Es).unwrap_err().contains("vacía"));
        assert!(parse_equation_lang("A + + B", Lang::Fr).unwrap_err().contains("terme vide"));
    }

    #[test]
    fn balance_underdetermined() {
        let mut e = parse_equation("H2 + O2 -> H2O + H2O2").unwrap();
        let note = e.balance_with_note().unwrap();
        assert!(note.is_some());
        assert!(e.is_balanced());
        assert_eq!(coefs(&e), vec![3, 2, 2, 1]);
    }

    #[test]
    fn balance_biochem_aliases() {
        // glucose + ATP -> G6P + ADP already balanced with neutral forms
        let mut e = parse_equation("Glc + ATP -> G6P + ADP").unwrap();
        assert!(e.is_balanced(), "{:?}", e.imbalance());
        e.balance().unwrap();
        assert_eq!(coefs(&e), vec![1, 1, 1, 1]);
        // ATP hydrolysis
        let mut e = parse_equation("ATP + H2O -> ADP + Pi").unwrap();
        e.balance().unwrap();
        assert_eq!(coefs(&e), vec![1, 1, 1, 1]);
        // F6P is an alias, not fluorine-phosphorus
        let e = parse_equation("F6P").unwrap();
        assert_eq!(e.reactants[0].composition.as_ref().unwrap()["C"], 6);
        assert_eq!(e.to_unicode(), "F6P");
    }

    #[test]
    fn alias_ionization() {
        let e = parse_equation("ATP^4-").unwrap();
        let t = &e.reactants[0];
        assert_eq!(t.charge, -4);
        assert_eq!(t.composition.as_ref().unwrap()["H"], 12);
        let e = parse_equation("NAD+ + H2O").unwrap();
        assert_eq!(e.reactants.len(), 2);
        assert_eq!(e.reactants[0].charge, 1);
    }

    #[test]
    fn alias_formulas_parse() {
        for n in alias_names() {
            assert!(alias_formula(n).is_some());
            assert!(parse_formula_body(alias_formula(n).unwrap().0).is_ok(), "{n}");
        }
    }

    #[test]
    fn alias_smiles_consistent_when_parser_available() {
        for n in alias_names() {
            let smi = alias_smiles(n).unwrap();
            let Ok(m) = structura_core::io::smiles::parse_smiles(smi) else { continue };
            let (f, q) = alias_formula(n).unwrap();
            let (_, want) = parse_formula_body(f).unwrap();
            let mut got = BTreeMap::new();
            for (z, c) in m.element_counts() {
                got.insert(structura_core::element(z).symbol.to_string(), c as i64);
            }
            assert_eq!(got, want, "composition of {n}");
            assert_eq!(m.net_charge(), q, "charge of {n}");
        }
    }

    #[test]
    fn parse_charges() {
        for (s, q) in [
            ("SO4^2-", -2),
            ("SO4^{2-}", -2),
            ("Cl^-", -1),
            ("Na^+", 1),
            ("Fe^3+", 3),
            ("H+", 1),
            ("OH-", -1),
            ("Fe^{3+}", 3),
            ("e-", -1),
        ] {
            let e = parse_equation(s).unwrap();
            assert_eq!(e.reactants[0].charge, q, "{s}");
        }
        assert!(parse_equation("Fe^x").is_err());
    }

    #[test]
    fn parse_hydrates_brackets() {
        let e = parse_equation("CuSO4.5H2O").unwrap();
        let c = e.reactants[0].composition.as_ref().unwrap();
        assert_eq!((c["Cu"], c["S"], c["O"], c["H"]), (1, 1, 9, 10));
        let e = parse_equation("CuSO4*5H2O").unwrap();
        assert_eq!(e.reactants[0].composition.as_ref().unwrap()["O"], 9);
        let e = parse_equation("[Fe(CN)6]^4-").unwrap();
        let t = &e.reactants[0];
        assert_eq!(t.charge, -4);
        let c = t.composition.as_ref().unwrap();
        assert_eq!((c["Fe"], c["C"], c["N"]), (1, 6, 6));
        let e = parse_equation("Ca(OH)2").unwrap();
        let c = e.reactants[0].composition.as_ref().unwrap();
        assert_eq!((c["Ca"], c["O"], c["H"]), (1, 2, 2));
        let e = parse_equation("H2O(l) + NaCl(aq) + Fe^3+(aq) + CaCO3(s)").unwrap();
        assert_eq!(e.reactants[0].state.as_deref(), Some("(l)"));
        assert_eq!(e.reactants[1].state.as_deref(), Some("(aq)"));
        assert_eq!(e.reactants[2].charge, 3);
        assert_eq!(e.reactants[3].state.as_deref(), Some("(s)"));
    }

    #[test]
    fn parse_arrows_and_labels() {
        let e = parse_equation("\\ce{Glc + ATP ->[hexokinase][Mg^2+] G6P + ADP}").unwrap();
        assert_eq!(e.above.as_deref(), Some("hexokinase"));
        assert_eq!(e.below.as_deref(), Some("Mg^2+"));
        assert_eq!(e.products.len(), 2);
        let e = parse_equation("A ->[{a b}] B").unwrap();
        assert_eq!(e.above.as_deref(), Some("a b"));
        assert_eq!(e.below, None);
        for (s, a) in [
            ("A <=> B", Arrow::Equilibrium),
            ("A <-> B", Arrow::Resonance),
            ("A <- B", Arrow::Backward),
            ("A → B", Arrow::Forward),
            ("A ⇌ B", Arrow::Equilibrium),
        ] {
            assert_eq!(parse_equation(s).unwrap().arrow, a, "{s}");
        }
        assert!(parse_equation("A -> B -> C").is_err());
        assert!(parse_equation("A + + B").is_err());
        assert!(parse_equation("").is_err());
    }

    #[test]
    fn parse_coefficients() {
        let e = parse_equation("2H2 + O2 -> 2 H2O").unwrap();
        assert_eq!(coefs(&e), vec![2, 1, 2]);
        let e = parse_equation("H2 + 1/2O2 -> H2O").unwrap();
        assert_eq!(coefs(&e), vec![2, 1, 2]);
        let e = parse_equation("H2 + 0.5 O2 -> H2O").unwrap();
        assert_eq!(coefs(&e), vec![2, 1, 2]);
        let e = parse_equation("2H2+O2->2H2O").unwrap();
        assert_eq!(coefs(&e), vec![2, 1, 2]);
        assert!(parse_equation("0 H2 -> H2").is_err());
    }

    #[test]
    fn parse_electrons_and_plus_rules() {
        let e = parse_equation("Fe^3+ + e- -> Fe^2+").unwrap();
        assert_eq!(e.reactants.len(), 2);
        assert_eq!(e.reactants[1].charge, -1);
        assert!(e.is_balanced());
        let e = parse_equation("H+ + OH- -> H2O").unwrap();
        assert_eq!(e.reactants.len(), 2);
        assert!(e.is_balanced());
    }

    #[test]
    fn unknown_name_has_no_composition() {
        let e = parse_equation("Foo + H2O -> Bar").unwrap();
        assert!(e.reactants[0].composition.is_none());
        assert!(!e.is_balanced());
    }

    #[test]
    fn render_mhchem() {
        let e = parse_equation("2H2 + O2 -> 2H2O").unwrap();
        assert_eq!(e.to_mhchem(), "\\ce{2 H2 + O2 -> 2 H2O}");
        let e = parse_equation("Glc + ATP ->[hexokinase][Mg^2+] G6P + ADP").unwrap();
        assert_eq!(e.to_mhchem(), "\\ce{Glc + ATP ->[hexokinase][Mg^2+] G6P + ADP}");
        let e = parse_equation("A ->[][below] B").unwrap();
        assert_eq!(e.to_mhchem(), "\\ce{A ->[][below] B}");
    }

    #[test]
    fn render_latex() {
        let e = parse_equation("2H2 + O2 -> 2H2O").unwrap();
        assert_eq!(e.to_latex(), "\\mathrm{2\\,H_{2} + O_{2} \\longrightarrow 2\\,H_{2}O}");
        let e = parse_equation("SO4^2- + Ca^2+ <=> CaSO4(s)").unwrap();
        assert_eq!(
            e.to_latex(),
            "\\mathrm{SO_{4}^{2-} + Ca^{2+} \\rightleftharpoons CaSO_{4}(s)}"
        );
        let e = parse_equation("A ->[up][down] B").unwrap();
        assert!(e.to_latex().contains("\\xrightarrow[down]{up}"));
        let e = parse_equation("CuSO4.5H2O").unwrap();
        assert!(e.to_latex().contains("\\cdot 5H_{2}O"));
    }

    #[test]
    fn render_unicode_and_runs() {
        let e = parse_equation("C6H12O6 + 6 O2 -> 6 CO2 + 6 H2O").unwrap();
        assert_eq!(e.to_unicode(), "C₆H₁₂O₆ + 6 O₂ → 6 CO₂ + 6 H₂O");
        let e = parse_equation("[Fe(CN)6]^4- <=> Fe^2+ + e-").unwrap();
        assert_eq!(e.to_unicode(), "[Fe(CN)₆]⁴⁻ ⇌ Fe²⁺ + e⁻");
        let runs = e.to_runs();
        assert!(runs.iter().any(|r| r.script == Script::Super && r.text == "4-"));
        assert!(runs.iter().any(|r| r.script == Script::Sub && r.text == "6"));
        let e = parse_equation("A ->[hexokinase][Mg^2+] B").unwrap();
        let runs = e.to_runs();
        assert!(runs
            .iter()
            .any(|r| r.script == Script::Super && r.text == "hexokinase"));
        assert!(runs.iter().any(|r| r.script == Script::Sub && r.text == "Mg^2+"));
    }

    #[test]
    fn round_trip() {
        for s in [
            "\\ce{2 H2 + O2 -> 2 H2O}",
            "\\ce{ATP + H2O <=> ADP + HPO4^2- + H+}",
            "\\ce{Glc + ATP ->[hexokinase][Mg^2+] G6P + ADP}",
            "\\ce{CuSO4.5H2O -> CuSO4 + 5 H2O(g)}",
            "\\ce{[Fe(CN)6]^4- + e- <- Fe^3+}",
            "\\ce{A <-> B}",
            "\\ce{SO4^2-}",
            "\\ce{3 NAD+ + 2 H2O -> NADH}",
        ] {
            let e = parse_equation(s).unwrap();
            assert_eq!(e.to_mhchem(), s);
            assert_eq!(parse_equation(&e.to_mhchem()).unwrap(), e);
        }
    }
}
