//! Reaction rules written in SMIRKS, loaded from a simple text format (see the header of
//! `rules/biochem.rules`, which is embedded in the binary and is the built-in rule set).
//!
//! Chemists can add their own rules: write a block in the same format, load it with
//! [`RuleSet::parse`], [`RuleSet::merge`] it into the built-in set (same id = override) and
//! call [`crate::reactions::predict_with`].

use crate::reactions::ReactionRule;
use std::sync::OnceLock;
use structura_core::smarts::Smarts;
use structura_core::smirks::Smirks;
use structura_core::{Lang, Molecule};

/// Kind of a rule-file error (for localised messages).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RuleErrorCode {
    Syntax,
    OutsideBlock,
    UnknownKey,
    MissingKey,
    BadNumber,
    BadSmirks,
    BadSmarts,
    DuplicateId,
}

/// Error while reading a rules file. `msg` is English; use [`RuleError::message`] for FR/ES.
#[derive(Debug, Clone, PartialEq)]
pub struct RuleError {
    /// 1-based line number (the rule header line for missing keys).
    pub line: usize,
    pub code: RuleErrorCode,
    /// Offending key / id / parser message.
    pub detail: String,
    pub msg: String,
}

impl RuleError {
    fn new(line: usize, code: RuleErrorCode, detail: impl Into<String>) -> Self {
        let detail = detail.into();
        let msg = Self::text(Lang::En, code, &detail);
        RuleError { line, code, detail, msg }
    }
    fn text(lang: Lang, code: RuleErrorCode, d: &str) -> String {
        use RuleErrorCode::*;
        match code {
            Syntax => lang.pick(&format!("expected `key = value` or `[rule_id]`: {d}"), &format!("attendu `clé = valeur` ou `[id_règle]` : {d}"), &format!("se esperaba `clave = valor` o `[id_regla]`: {d}")).to_string(),
            OutsideBlock => lang.pick("line outside of any [rule] block", "ligne en dehors d'un bloc [règle]", "línea fuera de un bloque [regla]").to_string(),
            UnknownKey => lang.pick(&format!("unknown key `{d}`"), &format!("clé inconnue `{d}`"), &format!("clave desconocida `{d}`")).to_string(),
            MissingKey => lang.pick(&format!("missing key `{d}`"), &format!("clé manquante `{d}`"), &format!("falta la clave `{d}`")).to_string(),
            BadNumber => lang.pick(&format!("`{d}` is not a number"), &format!("`{d}` n'est pas un nombre"), &format!("`{d}` no es un número")).to_string(),
            BadSmirks => lang.pick(&format!("invalid SMIRKS: {d}"), &format!("SMIRKS invalide : {d}"), &format!("SMIRKS no válido: {d}")).to_string(),
            BadSmarts => lang.pick(&format!("invalid SMARTS: {d}"), &format!("SMARTS invalide : {d}"), &format!("SMARTS no válido: {d}")).to_string(),
            DuplicateId => lang.pick(&format!("duplicate rule id `{d}`"), &format!("identifiant de règle en double `{d}`"), &format!("identificador de regla duplicado `{d}`")).to_string(),
        }
    }
    /// Message in the requested language.
    pub fn message(&self, lang: Lang) -> String {
        format!("{}: {}", self.line, Self::text(lang, self.code, &self.detail))
    }
}

impl std::fmt::Display for RuleError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "line {}: {}", self.line, self.msg)
    }
}
impl std::error::Error for RuleError {}

/// Textual definition of a rule (what the file contains).
#[derive(Debug, Clone, PartialEq)]
pub struct RuleDef {
    pub id: String,
    /// names / descriptions in [en, fr, es]
    pub names: [String; 3],
    pub descs: [String; 3],
    pub class: String,
    pub enzymes: Vec<String>,
    pub ea_uncatalyzed: f64,
    pub ea_catalyzed: f64,
    pub delta_g0: f64,
    pub smirks: String,
    /// 1-based reactant template used as `{}`-parent for naming
    pub parent: Option<usize>,
    /// product name templates [en, fr, es], product order
    pub prods: Vec<[String; 3]>,
    pub cofactor_in: Option<String>,
    pub cofactor_out: Option<String>,
    pub extra_out: Vec<String>,
    pub product_exclude: Vec<String>,
    pub catalysis_needs: Option<String>,
    pub reversible: bool,
    /// true for the automatically generated `_rev` rule
    pub derived: bool,
}

/// A compiled rule.
#[derive(Debug, Clone)]
pub struct SmirksRule {
    pub def: RuleDef,
    /// Metadata (English name/description).
    pub rule: ReactionRule,
    smirks: Smirks,
    excludes: Vec<Smarts>,
    /// reactant template indices that are solvent water
    water: Vec<bool>,
}

fn lang_idx(l: Lang) -> usize {
    match l {
        Lang::En => 0,
        Lang::Fr => 1,
        Lang::Es => 2,
    }
}

impl SmirksRule {
    fn compile(def: RuleDef, line: usize) -> Result<SmirksRule, RuleError> {
        let smirks = Smirks::parse(&def.smirks).map_err(|e| RuleError::new(line, RuleErrorCode::BadSmirks, e.to_string()))?;
        let excludes = def
            .product_exclude
            .iter()
            .map(|s| Smarts::parse(s).map_err(|e| RuleError::new(line, RuleErrorCode::BadSmarts, e.to_string())))
            .collect::<Result<Vec<_>, _>>()?;
        let water = smirks
            .reactants
            .iter()
            .map(|t| t.atoms.len() == 1 && t.source.starts_with("[OH2"))
            .collect();
        let rule = ReactionRule {
            id: def.id.clone(),
            name: def.names[0].clone(),
            description: def.descs[0].clone(),
            class: def.class.clone(),
            enzymes: def.enzymes.clone(),
            ea_uncatalyzed: def.ea_uncatalyzed,
            ea_catalyzed: def.ea_catalyzed,
            delta_g0: def.delta_g0,
            smirks: Some(def.smirks.clone()),
        };
        Ok(SmirksRule { def, rule, smirks, excludes, water })
    }

    /// The compiled SMIRKS transform.
    pub fn smirks(&self) -> &Smirks {
        &self.smirks
    }
    /// Number of non-solvent reactant templates.
    pub fn n_reactants(&self) -> usize {
        self.water.iter().filter(|w| !**w).count()
    }
    /// Number of solvent-water reactants consumed.
    pub fn n_water_in(&self) -> usize {
        self.water.iter().filter(|w| **w).count()
    }
    pub fn name(&self, lang: Lang) -> String {
        let n = &self.def.names[lang_idx(lang)];
        if n.is_empty() { self.def.names[0].clone() } else { n.clone() }
    }
    pub fn description(&self, lang: Lang) -> String {
        let n = &self.def.descs[lang_idx(lang)];
        if n.is_empty() { self.def.descs[0].clone() } else { n.clone() }
    }

    /// Applies the rule to `mols` (non-solvent reactants; water is supplied automatically).
    /// Returns product lists (lone water products removed) and the number of water
    /// molecules released; outcomes with excluded or valence-violating products are dropped.
    pub fn run(&self, mols: &[&Molecule]) -> Vec<(Vec<Molecule>, usize)> {
        if mols.len() != self.n_reactants() {
            return vec![];
        }
        let water = {
            let mut w = Molecule::new("H2O");
            w.add_atom(structura_core::Atom::new(8));
            w
        };
        let mut args: Vec<&Molecule> = mols.to_vec();
        for _ in 0..self.n_water_in() {
            args.push(&water);
        }
        let mut out = Vec::new();
        for prods in self.smirks.apply(&args) {
            let (waters, rest): (Vec<_>, Vec<_>) = prods.into_iter().partition(|p| p.atoms.len() == 1 && p.atoms[0].z == 8 && p.total_h(0) == 2);
            if rest.iter().any(|p| !p.valence_issues().is_empty()) {
                continue;
            }
            if rest.iter().any(|p| self.excludes.iter().any(|x| x.has_match(p))) {
                continue;
            }
            out.push((rest, waters.len()));
        }
        out
    }

    /// Which molecule (index in `mols`) matches each non-solvent reactant template.
    pub fn assign(&self, mols: &[&Molecule]) -> Vec<usize> {
        let templates: Vec<&Smarts> = self.smirks.reactants.iter().zip(&self.water).filter(|(_, w)| !**w).map(|(t, _)| t).collect();
        let k = templates.len();
        let mut best: Vec<usize> = (0..k.min(mols.len())).collect();
        let mut perm: Vec<usize> = (0..mols.len()).collect();
        fn rec(i: usize, k: usize, perm: &mut Vec<usize>, templates: &[&Smarts], mols: &[&Molecule], best: &mut Vec<usize>) -> bool {
            if i == k {
                *best = perm[..k].to_vec();
                return true;
            }
            for j in i..perm.len() {
                perm.swap(i, j);
                if templates[i].has_match(mols[perm[i]]) && rec(i + 1, k, perm, templates, mols, best) {
                    return true;
                }
                perm.swap(i, j);
            }
            false
        }
        if k <= mols.len() {
            rec(0, k, &mut perm, &templates, mols, &mut best);
        }
        best
    }

    /// Product name templates in the language (with `{}`, `{1}`, `{2}` placeholders).
    pub fn product_hint(&self, i: usize, lang: Lang) -> Option<String> {
        self.def.prods.get(i).map(|p| {
            let t = &p[lang_idx(lang)];
            if t.is_empty() { p[0].clone() } else { t.clone() }
        })
    }
}

/// An ordered collection of SMIRKS rules.
#[derive(Debug, Clone, Default)]
pub struct RuleSet {
    rules: Vec<SmirksRule>,
}

const BUILTIN_TEXT: &str = include_str!("../rules/biochem.rules");

struct Builder {
    id: String,
    line: usize,
    kv: Vec<(usize, String, String)>,
}

fn num(line: usize, k: &str, v: &str) -> Result<f64, RuleError> {
    v.trim().parse::<f64>().map_err(|_| RuleError::new(line, RuleErrorCode::BadNumber, format!("{k} = {v}")))
}

fn list(v: &str) -> Vec<String> {
    v.split(',').map(|s| s.trim().to_string()).filter(|s| !s.is_empty()).collect()
}

fn build(b: Builder) -> Result<Vec<SmirksRule>, RuleError> {
    let get = |k: &str| b.kv.iter().rev().find(|(_, key, _)| key == k);
    let need = |k: &str| get(k).map(|(l, _, v)| (*l, v.clone())).ok_or_else(|| RuleError::new(b.line, RuleErrorCode::MissingKey, k));
    let mut def = RuleDef {
        id: b.id.clone(),
        names: Default::default(),
        descs: Default::default(),
        class: String::new(),
        enzymes: vec![],
        ea_uncatalyzed: 0.0,
        ea_catalyzed: 0.0,
        delta_g0: 0.0,
        smirks: String::new(),
        parent: None,
        prods: vec![],
        cofactor_in: None,
        cofactor_out: None,
        extra_out: vec![],
        product_exclude: vec![],
        catalysis_needs: None,
        reversible: false,
        derived: false,
    };
    let mut prods: Vec<[String; 3]> = vec![];
    for (line, k, v) in &b.kv {
        let v = v.trim();
        match k.as_str() {
            "name.en" => def.names[0] = v.into(),
            "name.fr" => def.names[1] = v.into(),
            "name.es" => def.names[2] = v.into(),
            "desc.en" => def.descs[0] = v.into(),
            "desc.fr" => def.descs[1] = v.into(),
            "desc.es" => def.descs[2] = v.into(),
            "class" => def.class = v.into(),
            "enzymes" => def.enzymes = list(v),
            "ea_uncatalyzed" => def.ea_uncatalyzed = num(*line, k, v)?,
            "ea_catalyzed" => def.ea_catalyzed = num(*line, k, v)?,
            "delta_g0" => def.delta_g0 = num(*line, k, v)?,
            "smirks" => def.smirks = v.into(),
            "parent" => def.parent = Some(num(*line, k, v)? as usize),
            "cofactor_in" => def.cofactor_in = Some(v.into()),
            "cofactor_out" => def.cofactor_out = Some(v.into()),
            "extra_out" => def.extra_out = list(v),
            "product_exclude" => def.product_exclude.push(v.into()),
            "catalysis_needs" => def.catalysis_needs = Some(v.into()),
            "reversible" => def.reversible = matches!(v.to_ascii_lowercase().as_str(), "true" | "yes" | "1"),
            other => {
                // prodN.lang
                let parsed = other.strip_prefix("prod").and_then(|r| r.split_once('.')).and_then(|(n, l)| Some((n.parse::<usize>().ok()?, l)));
                match parsed {
                    Some((n, l)) if n >= 1 && matches!(l, "en" | "fr" | "es") => {
                        while prods.len() < n {
                            prods.push(Default::default());
                        }
                        prods[n - 1][match l { "en" => 0, "fr" => 1, _ => 2 }] = v.into();
                    }
                    _ => return Err(RuleError::new(*line, RuleErrorCode::UnknownKey, other)),
                }
            }
        }
    }
    def.prods = prods;
    if def.names[0].is_empty() {
        def.names[0] = need("name.en")?.1;
    }
    need("smirks")?;
    need("ea_uncatalyzed")?;
    need("ea_catalyzed")?;
    need("delta_g0")?;
    if def.class.is_empty() {
        def.class = need("class")?.1;
    }
    let line = b.line;
    let mut out = vec![];
    if def.reversible {
        if let Some((l, r)) = def.smirks.split_once(">>") {
            let mut rev = def.clone();
            rev.id = format!("{}_rev", def.id);
            rev.smirks = format!("{}>>{}", r.trim(), l.trim());
            for (i, suf) in ["reverse direction", "sens inverse", "sentido inverso"].iter().enumerate() {
                if !def.names[i].is_empty() {
                    rev.names[i] = format!("{} ({})", def.names[i], suf);
                }
            }
            rev.ea_uncatalyzed = (def.ea_uncatalyzed - def.delta_g0).max(40.0);
            rev.ea_catalyzed = (def.ea_catalyzed - def.delta_g0).max(25.0);
            rev.delta_g0 = -def.delta_g0;
            rev.prods = vec![];
            rev.parent = None;
            rev.cofactor_in = None;
            rev.cofactor_out = None;
            rev.extra_out = vec![];
            rev.product_exclude = vec![];
            rev.reversible = false;
            rev.derived = true;
            out.push(SmirksRule::compile(def.clone(), line)?);
            out.push(SmirksRule::compile(rev, line)?);
            return Ok(out);
        }
    }
    out.push(SmirksRule::compile(def, line)?);
    Ok(out)
}

impl RuleSet {
    /// The built-in biochemical rules (`rules/biochem.rules`).
    pub fn builtin() -> RuleSet {
        builtin_ref().clone()
    }

    /// Parses the rule text format.
    pub fn parse(text: &str) -> Result<RuleSet, RuleError> {
        let mut rules: Vec<SmirksRule> = vec![];
        let mut cur: Option<Builder> = None;
        let flush = |cur: &mut Option<Builder>, rules: &mut Vec<SmirksRule>| -> Result<(), RuleError> {
            if let Some(b) = cur.take() {
                for r in build(b)? {
                    if rules.iter().any(|x| x.def.id == r.def.id) {
                        return Err(RuleError::new(0, RuleErrorCode::DuplicateId, r.def.id.clone()));
                    }
                    rules.push(r);
                }
            }
            Ok(())
        };
        for (i, raw) in text.lines().enumerate() {
            let ln = i + 1;
            let line = raw.trim();
            if line.is_empty() || line.starts_with('#') {
                continue;
            }
            if let Some(id) = line.strip_prefix('[').and_then(|r| r.strip_suffix(']')) {
                flush(&mut cur, &mut rules).map_err(|mut e| {
                    if e.code == RuleErrorCode::DuplicateId {
                        e.line = ln;
                    }
                    e
                })?;
                cur = Some(Builder { id: id.trim().to_string(), line: ln, kv: vec![] });
                continue;
            }
            let Some((k, v)) = line.split_once('=') else {
                return Err(RuleError::new(ln, RuleErrorCode::Syntax, line));
            };
            match cur.as_mut() {
                None => return Err(RuleError::new(ln, RuleErrorCode::OutsideBlock, "")),
                Some(b) => b.kv.push((ln, k.trim().to_string(), v.trim().to_string())),
            }
        }
        flush(&mut cur, &mut rules)?;
        Ok(RuleSet { rules })
    }

    /// Adds the rules of `other`; a rule with the same id replaces the existing one.
    pub fn merge(&mut self, other: RuleSet) {
        for r in other.rules {
            if let Some(slot) = self.rules.iter_mut().find(|x| x.def.id == r.def.id) {
                *slot = r;
            } else {
                self.rules.push(r);
            }
        }
    }

    pub fn rules(&self) -> &[SmirksRule] {
        &self.rules
    }
    pub fn len(&self) -> usize {
        self.rules.len()
    }
    pub fn is_empty(&self) -> bool {
        self.rules.is_empty()
    }
    pub fn get(&self, id: &str) -> Option<&SmirksRule> {
        self.rules.iter().find(|r| r.def.id == id)
    }
    /// Metadata of every rule (English names).
    pub fn metadata(&self) -> Vec<ReactionRule> {
        self.rules.iter().map(|r| r.rule.clone()).collect()
    }

    /// Serialises back to the text format (round-trips through [`RuleSet::parse`]).
    pub fn to_text(&self) -> String {
        let mut s = String::from("# Structura reaction rules (SMIRKS). Format: see rules/biochem.rules\n");
        for r in self.rules.iter().filter(|r| !r.def.derived) {
            let d = &r.def;
            s.push_str(&format!("\n[{}]\n", d.id));
            for (i, l) in ["en", "fr", "es"].iter().enumerate() {
                if !d.names[i].is_empty() {
                    s.push_str(&format!("name.{l} = {}\n", d.names[i]));
                }
            }
            for (i, l) in ["en", "fr", "es"].iter().enumerate() {
                if !d.descs[i].is_empty() {
                    s.push_str(&format!("desc.{l} = {}\n", d.descs[i]));
                }
            }
            s.push_str(&format!("class = {}\nenzymes = {}\nea_uncatalyzed = {}\nea_catalyzed = {}\ndelta_g0 = {}\nsmirks = {}\n", d.class, d.enzymes.join(", "), d.ea_uncatalyzed, d.ea_catalyzed, d.delta_g0, d.smirks));
            if let Some(p) = d.parent {
                s.push_str(&format!("parent = {p}\n"));
            }
            for (n, p) in d.prods.iter().enumerate() {
                for (i, l) in ["en", "fr", "es"].iter().enumerate() {
                    if !p[i].is_empty() {
                        s.push_str(&format!("prod{}.{l} = {}\n", n + 1, p[i]));
                    }
                }
            }
            if let Some(c) = &d.cofactor_in {
                s.push_str(&format!("cofactor_in = {c}\n"));
            }
            if let Some(c) = &d.cofactor_out {
                s.push_str(&format!("cofactor_out = {c}\n"));
            }
            if !d.extra_out.is_empty() {
                s.push_str(&format!("extra_out = {}\n", d.extra_out.join(", ")));
            }
            for e in &d.product_exclude {
                s.push_str(&format!("product_exclude = {e}\n"));
            }
            if let Some(c) = &d.catalysis_needs {
                s.push_str(&format!("catalysis_needs = {c}\n"));
            }
            if d.reversible {
                s.push_str("reversible = true\n");
            }
        }
        s
    }
}

/// Shared compiled built-in rule set.
pub fn builtin_ref() -> &'static RuleSet {
    static B: OnceLock<RuleSet> = OnceLock::new();
    B.get_or_init(|| RuleSet::parse(BUILTIN_TEXT).expect("built-in rules file is valid"))
}
