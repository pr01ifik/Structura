//! Structura-Pipe scripting language.
//!
//! Line-oriented, `#` comments. Grammar (see `script/parse.rs` for details):
//!
//! ```text
//! stmt   := 'env' key=value ...            conditions (temp, temp_c, ph, dielectric,
//!                                           ionic, enzymes=[a, b], mg)
//!         | ident '=' expr                 assignment (molecules are also stored in
//!                                           the `Workspace`)
//!         | expr                           evaluated, result printed
//!         | '\ce{...}'                     chemical equation (parsed, balanced)
//! expr   := primary ('|' call)* ['as' "Name"]       a | f(x)  ==  f(a, x)
//! ```
//!
//! Functions: `smiles(s)`, `named(name)`, `brick(id)`, `snap(asm, port_a, other, port_b)`,
//! `react(a[, b])`, `info(m)`, `groups(m)`, `interact(a[, b])`, `predict(a[, b...])`,
//! `balance("eq")`, `simulate(name=count..., t=s [, seed=, samples=, steps=])`,
//! `export(m, "smiles"|"mol"|"mrv")`, `formula(m)`, `mass(m)`, `bricks()`, `library()`.
//!
//! Variables seen by a script are pre-seeded from `Workspace::molecules`, so molecules
//! persist from one run to the next. Error messages are in French and carry the line.

mod ast;
mod parse;

use ast::*;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use structura_core::brick::{Assembly, Brick};
use structura_core::io::{layout, molfile, mrv, smiles};
use structura_core::Molecule;
pub use structura_core::Lang;
use crate::equation::{cur_lang, with_lang};

#[derive(Debug, Clone, Default)]
pub struct Workspace {
    pub molecules: BTreeMap<String, Molecule>,
    /// Reaction networks (Antimony/SBML/predicted), by variable name.
    pub networks: BTreeMap<String, crate::network::ReactionNetwork>,
    pub env: structura_sim::Environment,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub enum ScriptOutput {
    /// A molecule bound to a name.
    Molecule { name: String, molecule: Molecule },
    /// Free text (descriptors, interaction report...).
    Text(String),
    /// A (balanced) equation in mhchem.
    Equation(String),
    /// Predicted reactions (JSON-like text lines).
    Reactions(Vec<structura_sim::ReactionOutcome>),
    /// A simulated time course (concentrations in mM), for plotting.
    Trajectory {
        name: String,
        times: Vec<f64>,
        species: Vec<String>,
        /// values[sample][species]
        values: Vec<Vec<f64>>,
    },
}

#[derive(Debug, Clone, PartialEq, thiserror::Error)]
#[error("line {line}: {msg}")]
pub struct ScriptError {
    pub line: usize,
    pub msg: String,
}

/// Run a script. The whole source is parsed first (syntax errors abort before
/// anything is executed), then statements run in order.
pub fn run_script(src: &str, ws: &mut Workspace) -> Result<Vec<ScriptOutput>, ScriptError> {
    let lang = ws.env.lang;
    with_lang(lang, || run_script_inner(src, ws))
}

fn run_script_inner(src: &str, ws: &mut Workspace) -> Result<Vec<ScriptOutput>, ScriptError> {
    let mut stmts = vec![];
    // Logical lines: a `"""` string may span several physical lines.
    let mut logical: Vec<(usize, String)> = vec![];
    let mut cur: Option<(usize, String)> = None;
    for (i, line) in src.lines().enumerate() {
        match cur.as_mut() {
            Some((_, acc)) => {
                acc.push('\n');
                acc.push_str(line);
            }
            None => cur = Some((i + 1, line.to_string())),
        }
        if cur.as_ref().is_some_and(|(_, a)| a.matches("\"\"\"").count() % 2 == 0) {
            logical.push(cur.take().unwrap());
        }
    }
    if let Some((line, _)) = cur {
        return Err(ScriptError {
            line,
            msg: tr!(
                "unterminated triple-quoted string",
                "chaîne entre triples guillemets non terminée",
                "cadena entre comillas triples sin terminar"
            ),
        });
    }
    for (n, text) in &logical {
        if let Some(s) = parse::parse_line(*n, text)? {
            stmts.push(s);
        }
    }
    let mut it = Interp {
        vars: ws
            .molecules
            .iter()
            .map(|(k, v)| (k.clone(), Value::Mol(v.clone())))
            .chain(ws.networks.iter().map(|(k, v)| (k.clone(), Value::Network(v.clone()))))
            .collect(),
        ws,
        out: vec![],
    };
    for s in &stmts {
        it.exec(s).map_err(|msg| ScriptError { line: s.line, msg })?;
    }
    Ok(it.out)
}

#[derive(Debug, Clone)]
enum Value {
    Mol(Molecule),
    Asm(Assembly),
    Num(f64),
    Str(String),
    List(Vec<Value>),
    Eq(crate::Equation),
    Reactions(Vec<structura_sim::ReactionOutcome>),
    Network(crate::network::ReactionNetwork),
}

impl Value {
    fn kind(&self) -> String {
        match self {
            Value::Mol(_) => tr!("a molecule", "une molécule", "una molécula"),
            Value::Asm(_) => tr!("an assembly", "un assemblage", "un ensamblaje"),
            Value::Num(_) => tr!("a number", "un nombre", "un número"),
            Value::Str(_) => tr!("a text", "un texte", "un texto"),
            Value::List(_) => tr!("a list", "une liste", "una lista"),
            Value::Eq(_) => tr!("an equation", "une équation", "una ecuación"),
            Value::Network(_) => tr!("a reaction network", "un réseau réactionnel", "una red de reacciones"),
            Value::Reactions(_) => tr!("a list of reactions", "une liste de réactions", "una lista de reacciones"),
        }
    }
}

const FUNCTIONS: &[&str] = &[
    "smiles", "named", "brick", "snap", "react", "info", "groups", "interact", "predict",
    "balance", "simulate", "export", "formula", "mass", "bricks", "library",
];

struct Interp<'a> {
    ws: &'a mut Workspace,
    vars: BTreeMap<String, Value>,
    out: Vec<ScriptOutput>,
}

/// French decimal formatting (comma).
fn fr(x: f64, decimals: usize) -> String {
    let s = format!("{x:.decimals$}");
    if crate::equation::cur_lang() == Lang::En { s } else { s.replace('.', ",") }
}

fn ensure_coords(m: &mut Molecule) {
    if !m.has_coords() {
        layout::compute_2d_coords(m);
    }
}

impl Interp<'_> {
    fn exec(&mut self, s: &Stmt) -> Result<(), String> {
        match &s.kind {
            StmtKind::Equation(src) => self.exec_equation(src),
            StmtKind::Env(kv) => self.exec_env(kv),
            StmtKind::Assign(name, e) => {
                let v = self.eval(e)?;
                match &v {
                    Value::Mol(m) => {
                        self.ws.molecules.insert(name.clone(), m.clone());
                        self.out.push(ScriptOutput::Molecule { name: name.clone(), molecule: m.clone() });
                    }
                    Value::Asm(a) => {
                        self.ws.molecules.insert(name.clone(), a.molecule.clone());
                        self.out.push(ScriptOutput::Molecule {
                            name: name.clone(),
                            molecule: a.molecule.clone(),
                        });
                    }
                    Value::Network(n) => {
                        self.ws.networks.insert(name.clone(), n.clone());
                        self.emit(Value::Network(n.clone()), Some(name));
                    }
                    other => {
                        if matches!(e, Expr::Call(_) | Expr::As(..)) {
                            self.emit(other.clone(), None);
                        }
                    }
                }
                self.vars.insert(name.clone(), v);
                Ok(())
            }
            StmtKind::Expr(e) => {
                let v = self.eval(e)?;
                self.emit(v, None);
                Ok(())
            }
        }
    }

    fn emit(&mut self, v: Value, name: Option<&str>) {
        match v {
            Value::Mol(m) => {
                let n = name.map(str::to_string).unwrap_or_else(|| {
                    if m.name.is_empty() { tr!("result", "résultat", "resultado") } else { m.name.clone() }
                });
                self.out.push(ScriptOutput::Molecule { name: n, molecule: m });
            }
            Value::Asm(a) => self.emit(Value::Mol(a.molecule), name),
            Value::Num(n) => self.out.push(ScriptOutput::Text(trim_num(n))),
            Value::Str(s) => self.out.push(ScriptOutput::Text(s)),
            Value::List(items) => {
                for i in items {
                    self.emit(i, None);
                }
            }
            Value::Eq(e) => self.out.push(ScriptOutput::Equation(e.to_mhchem())),
            Value::Reactions(r) => self.out.push(ScriptOutput::Reactions(r)),
            Value::Network(n) => {
                let label = name.map(str::to_string).unwrap_or_else(|| n.name.clone());
                self.out.push(ScriptOutput::Text(tr!(
                    "Network {}: {} species, {} reactions, {} parameters.",
                    "Réseau {} : {} espèces, {} réactions, {} paramètres.",
                    "Red {}: {} especies, {} reacciones, {} parámetros.",
                    label,
                    n.species.len(),
                    n.reactions.len(),
                    n.parameters.len()
                )));
            }
        }
    }

    fn exec_equation(&mut self, src: &str) -> Result<(), String> {
        let mut eq = crate::parse_equation_lang(src, cur_lang()).map_err(|e| tr!("invalid equation: {e}", "équation invalide : {e}", "ecuación no válida: {e}"))?;
        if !eq.is_balanced() {
            match eq.balance_with_note_lang(cur_lang()) {
                Ok(note) => {
                    self.out.push(ScriptOutput::Equation(eq.to_mhchem()));
                    if let Some(n) = note {
                        self.out.push(ScriptOutput::Text(n));
                    }
                    return Ok(());
                }
                Err(e) => {
                    // keep the equation as written, but say why it was not balanced
                    self.out.push(ScriptOutput::Equation(eq.to_mhchem()));
                    self.out.push(ScriptOutput::Text(tr!("Equation not balanced: {e}.", "Équation non équilibrée : {e}.", "Ecuación no equilibrada: {e}.")));
                    return Ok(());
                }
            }
        }
        self.out.push(ScriptOutput::Equation(eq.to_mhchem()));
        Ok(())
    }

    fn exec_env(&mut self, kv: &[(String, Expr)]) -> Result<(), String> {
        for (k, e) in kv {
            let v = self.eval_env_value(e)?;
            let num = |v: &Value| match v {
                Value::Num(n) => Ok(*n),
                other => Err(tr!("\"{k}\" expects a number, not {}", "« {k} » attend un nombre, pas {}", "\"{k}\" espera un número, no {}", other.kind())),
            };
            let env = &mut self.ws.env;
            match k.to_lowercase().as_str() {
                "temp" | "t" | "temperature" => {
                    let t = num(&v)?;
                    if t <= 0.0 {
                        return Err(tr!("temperature must be > 0 K", "la température doit être > 0 K", "la temperatura debe ser > 0 K"));
                    }
                    env.temperature_k = t;
                }
                "temp_c" | "tempc" | "celsius" => {
                    let t = num(&v)? + 273.15;
                    if t <= 0.0 {
                        return Err(tr!("temperature must be > 0 K", "la température doit être > 0 K", "la temperatura debe ser > 0 K"));
                    }
                    env.temperature_k = t;
                }
                "ph" => {
                    let p = num(&v)?;
                    if !(0.0..=14.0).contains(&p) {
                        return Err(tr!("pH outside [0, 14]: {p}", "pH hors de [0, 14] : {p}", "pH fuera de [0, 14]: {p}"));
                    }
                    env.ph = p;
                }
                "lang" | "langue" | "idioma" | "language" => {
                    let code = match &v {
                        Value::Str(s) => s.clone(),
                        other => return Err(tr!("\"lang\" expects en, fr or es, not {}", "« lang » attend en, fr ou es, pas {}", "\"lang\" espera en, fr o es, no {}", other.kind())),
                    };
                    let l = match code.to_lowercase().as_str() {
                        "en" | "english" | "anglais" | "inglés" | "ingles" => Lang::En,
                        "fr" | "french" | "français" | "francais" | "francés" | "frances" => Lang::Fr,
                        "es" | "spanish" | "espagnol" | "español" | "espanol" => Lang::Es,
                        _ => return Err(tr!("unknown language \"{code}\" (en, fr, es)", "langue inconnue « {code} » (en, fr, es)", "idioma desconocido \"{code}\" (en, fr, es)")),
                    };
                    env.lang = l;
                    crate::equation::set_lang(l);
                }
                "dielectric" | "epsilon" => env.dielectric = num(&v)?,
                "ionic" | "ionic_strength" | "i" => {
                    let i = num(&v)?;
                    if i < 0.0 {
                        return Err(tr!("ionic strength must be >= 0", "la force ionique doit être ≥ 0", "la fuerza iónica debe ser >= 0"));
                    }
                    env.ionic_strength = i;
                }
                "mg" | "magnesium" => {
                    env.magnesium = match &v {
                        Value::Num(n) => *n != 0.0,
                        Value::Str(s) => matches!(
                            s.to_lowercase().as_str(),
                            "true" | "vrai" | "oui" | "yes" | "on" | "1"
                        ),
                        other => return Err(tr!("\"mg\" expects true/false, not {}", "« mg » attend vrai/faux, pas {}", "\"mg\" espera verdadero/falso, no {}", other.kind())),
                    }
                }
                "enzymes" | "enzyme" => {
                    let items = match v {
                        Value::List(l) => l,
                        single => vec![single],
                    };
                    let mut names = vec![];
                    for it in items {
                        match it {
                            Value::Str(s) => names.push(s.to_lowercase()),
                            other => {
                                return Err(tr!("enzymes: a name is expected, not {}", "enzymes : nom attendu, pas {}", "enzimas: se espera un nombre, no {}", other.kind()))
                            }
                        }
                    }
                    env.enzymes = names;
                }
                other => {
                    return Err(tr!("unknown environment parameter \"{other}\" (expected: temp, temp_c, ph, dielectric, ionic, enzymes, mg, lang)", "paramètre d'environnement inconnu « {other} » (attendus : temp, temp_c, ph, dielectric, ionic, enzymes, mg, lang)", "parámetro de entorno desconocido \"{other}\" (esperados: temp, temp_c, ph, dielectric, ionic, enzymes, mg, lang)"))
                }
            }
        }
        let e = &self.ws.env;
        self.out.push(ScriptOutput::Text(
            tr!(
                "Environment: T = {} K ({} °C), pH {}, ε = {}, I = {} mol/L, Mg²⁺: {}, enzymes: {}",
                "Environnement : T = {} K ({} °C), pH {}, ε = {}, I = {} mol/L, Mg²⁺ : {}, enzymes : {}",
                "Entorno: T = {} K ({} °C), pH {}, ε = {}, I = {} mol/L, Mg²⁺: {}, enzimas: {}",
                fr(e.temperature_k, 2),
                fr(e.temperature_k - 273.15, 1),
                fr(e.ph, 1),
                fr(e.dielectric, 1),
                fr(e.ionic_strength, 2),
                if e.magnesium { tr!("yes", "oui", "sí") } else { tr!("no", "non", "no") },
                if e.enzymes.is_empty() { tr!("none", "aucune", "ninguna") } else { e.enzymes.join(", ") }
            )));
        Ok(())
    }

    /// In `env`, bare words are strings (`enzymes=[hexokinase]`, `mg=true`).
    fn eval_env_value(&mut self, e: &Expr) -> Result<Value, String> {
        match e {
            Expr::Ident(s) => Ok(Value::Str(s.clone())),
            Expr::List(items) => {
                Ok(Value::List(items.iter().map(|i| self.eval_env_value(i)).collect::<Result<_, _>>()?))
            }
            other => self.eval(other),
        }
    }

    fn eval(&mut self, e: &Expr) -> Result<Value, String> {
        match e {
            Expr::Num(n) => Ok(Value::Num(*n)),
            Expr::Str(s) => Ok(Value::Str(s.clone())),
            Expr::Ident(n) => self.vars.get(n).cloned().ok_or_else(|| {
                let known: Vec<&str> = self.vars.keys().map(String::as_str).collect();
                if FUNCTIONS.contains(&n.as_str()) {
                    tr!("\"{n}\" is a function: write {n}(…)", "« {n} » est une fonction : écrivez {n}(…)", "\"{n}\" es una función: escriba {n}(…)")
                } else if known.is_empty() {
                    tr!("unknown identifier \"{n}\" (no variable defined)", "identifiant inconnu « {n} » (aucune variable définie)", "identificador desconocido \"{n}\" (ninguna variable definida)")
                } else {
                    tr!("unknown identifier \"{n}\" (variables: {})", "identifiant inconnu « {n} » (variables : {})", "identificador desconocido \"{n}\" (variables: {})", known.join(", "))
                }
            }),
            Expr::List(items) => {
                Ok(Value::List(items.iter().map(|i| self.eval(i)).collect::<Result<_, _>>()?))
            }
            Expr::As(inner, name) => match self.eval(inner)? {
                Value::Mol(mut m) => {
                    m.name = name.clone();
                    Ok(Value::Mol(m))
                }
                Value::Asm(mut a) => {
                    a.molecule.name = name.clone();
                    Ok(Value::Asm(a))
                }
                other => Err(tr!("\"as\" only applies to a molecule, not to {}", "« as » ne s'applique qu'à une molécule, pas à {}", "\"as\" solo se aplica a una molécula, no a {}", other.kind())),
            },
            Expr::Call(c) => self.call(c),
        }
    }

    // ---------------------------------------------------------------- helpers

    fn mol(v: &Value, f: &str, i: usize) -> Result<Molecule, String> {
        match v {
            Value::Mol(m) => Ok(m.clone()),
            Value::Asm(a) => Ok(a.molecule.clone()),
            other => Err(tr!(
                "{}: argument {} must be a molecule, not {}",
                "{} : l'argument {} doit être une molécule, pas {}",
                "{}: el argumento {} debe ser una molécula, no {}",
                f,
                i + 1,
                other.kind()
            )),
        }
    }

    fn text(v: &Value, f: &str, i: usize) -> Result<String, String> {
        match v {
            Value::Str(s) => Ok(s.clone()),
            other => Err(tr!(
                "{}: argument {} must be a quoted text, not {}",
                "{} : l'argument {} doit être un texte entre guillemets, pas {}",
                "{}: el argumento {} debe ser un texto entre comillas, no {}",
                f,
                i + 1,
                other.kind()
            )),
        }
    }

    fn call(&mut self, c: &Call) -> Result<Value, String> {
        let f = c.name.to_lowercase();
        if f == "simulate" || f == "simuler" || f == "simular" {
            return self.simulate(c);
        }
        match f.as_str() {
            "simulate_network" | "simulate_net" | "simulate_reseau" | "simulate_red" => {
                return self.simulate_network(c)
            }
            "to_network" | "network" | "reseau" | "red" => return self.to_network(c),
            _ => {}
        }
        let mut args = vec![];
        for a in &c.args {
            if let Some(n) = &a.name {
                return Err(tr!(
                    "{}: named argument \"{}\" is not supported (reserved for simulate)",
                    "{} : argument nommé « {} » non pris en charge (réservé à simulate)",
                    "{}: argumento con nombre \"{}\" no admitido (reservado a simulate)",
                    c.name,
                    n
                ));
            }
            args.push(self.eval(&a.value)?);
        }
        let n = args.len();
        let arity = |min: usize, max: usize| -> Result<(), String> {
            if n < min || n > max {
                let want = if min == max { format!("{min}") } else { format!("{min}–{max}") };
                Err(tr!(
                    "{}: {} argument(s) expected, {} received",
                    "{} : {} argument(s) attendu(s), {} reçu(s)",
                    "{}: se esperaban {} argumento(s), se recibieron {}",
                    c.name,
                    want,
                    n
                ))
            } else {
                Ok(())
            }
        };
        match f.as_str() {
            "smiles" => {
                arity(1, 1)?;
                let s = Self::text(&args[0], "smiles", 0)?;
                let mut m = smiles::parse_smiles(&s)
                    .map_err(|e| tr!("smiles: invalid SMILES \"{s}\" ({e})", "smiles : SMILES invalide « {s} » ({e})", "smiles: SMILES no válido \"{s}\" ({e})"))?;
                if m.name.is_empty() {
                    m.name = s;
                }
                ensure_coords(&mut m);
                Ok(Value::Mol(m))
            }
            "named" | "nom" | "nombrado" | "nombre" => {
                arity(1, 1)?;
                let s = Self::text(&args[0], "named", 0)?;
                Ok(Value::Mol(lookup_named(&s)?))
            }
            "brick" | "brique" | "bloque" => {
                arity(1, 1)?;
                let s = Self::text(&args[0], "brick", 0)?;
                let b = lookup_brick(&s)?;
                let mut a = Assembly::from(&b);
                a.molecule.name = b.name.clone();
                Ok(Value::Asm(a))
            }
            "snap" => {
                arity(4, 4)?;
                let Value::Asm(a) = &args[0] else {
                    return Err(tr!(
                        "snap: the first argument must be an assembly (brick(…) or a snap result), not {}",
                        "snap : le premier argument doit être un assemblage (brick(…) ou résultat de snap), pas {}",
                        "snap: el primer argumento debe ser un ensamblaje (brick(…) o resultado de snap), no {}",
                        args[0].kind()
                    ));
                };
                let Value::Asm(b) = &args[2] else {
                    return Err(tr!(
                        "snap: the third argument must be an assembly (brick(…)), not {}",
                        "snap : le troisième argument doit être un assemblage (brick(…)), pas {}",
                        "snap: el tercer argumento debe ser un ensamblaje (brick(…)), no {}",
                        args[2].kind()
                    ));
                };
                let pa = port_index(a, &args[1], 1)?;
                let pb = port_index(b, &args[3], 2)?;
                let r = a.snap(pa, b, pb).map_err(|e| match e {
                    structura_core::brick::SnapError::BadPort => tr!("snap: no such port", "snap : port inexistant", "snap: puerto inexistente"),
                    structura_core::brick::SnapError::Incompatible(x, y) => tr!(
                        "snap: incompatible ports ({x:?} with {y:?}); a condensation needs a nucleophile and an electrophile",
                        "snap : ports incompatibles ({x:?} avec {y:?}) ; une condensation exige un nucléophile et un électrophile",
                        "snap: puertos incompatibles ({x:?} con {y:?}); una condensación exige un nucleófilo y un electrófilo"
                    ),
                    structura_core::brick::SnapError::NoHydrogen => {
                        tr!("snap: the attachment atom has no hydrogen left to give", "snap : l'atome d'attache n'a plus d'hydrogène à céder", "snap: el átomo de enlace no tiene hidrógeno que ceder")
                    }
                })?;
                if let Some(bp) = &r.byproduct {
                    self.out.push(ScriptOutput::Text(tr!(
                        "Condensation: {} released.",
                        "Condensation : {} libéré(e).",
                        "Condensación: {} liberado.",
                        bp.formula()
                    )));
                }
                let mut asm = r.assembly;
                ensure_coords(&mut asm.molecule);
                Ok(Value::Asm(asm))
            }
            "react" | "reagir" | "réagir" | "reaccionar" => {
                arity(1, 2)?;
                let reactants: Vec<Molecule> = args
                    .iter()
                    .enumerate()
                    .map(|(i, v)| Self::mol(v, "react", i))
                    .collect::<Result<_, _>>()?;
                let outcomes = structura_sim::predict(&reactants, &self.ws.env);
                let best = outcomes
                    .iter()
                    .max_by(|x, y| x.probability.partial_cmp(&y.probability).unwrap_or(std::cmp::Ordering::Equal))
                    .ok_or_else(|| tr!("react: no reaction predicted for these reactants under these conditions", "react : aucune réaction prédite pour ces réactifs dans ces conditions", "react: ninguna reacción prevista para estos reactivos en estas condiciones"))?;
                let mut p = best
                    .products
                    .first()
                    .cloned()
                    .ok_or_else(|| tr!("react: the selected reaction produces no molecule", "react : la réaction retenue ne produit aucune molécule", "react: la reacción elegida no produce ninguna molécula"))?;
                ensure_coords(&mut p);
                self.out.push(ScriptOutput::Text(tr!(
                    "Selected reaction: {} — {} (probability {} %).",
                    "Réaction retenue : {} — {} (probabilité {} %).",
                    "Reacción elegida: {} — {} (probabilidad {} %).",
                    best.rule_name,
                    best.equation,
                    fr(best.probability * 100.0, 1)
                )));
                Ok(Value::Mol(p))
            }
            "info" => {
                arity(1, 1)?;
                Ok(Value::Str(info_text(&Self::mol(&args[0], "info", 0)?)))
            }
            "groups" | "groupes" | "grupos" => {
                arity(1, 1)?;
                Ok(Value::Str(groups_text(&Self::mol(&args[0], "groups", 0)?)))
            }
            "interact" | "interactions" | "interactuar" | "interacciones" => {
                arity(1, 2)?;
                let a = Self::mol(&args[0], "interact", 0)?;
                if n == 2 {
                    let b = Self::mol(&args[1], "interact", 1)?;
                    let rep = structura_sim::analyze_pair(&a, &b, &self.ws.env);
                    Ok(Value::Str(interact_text(&rep, &format!("{} + {}", disp(&a), disp(&b)))))
                } else {
                    let rep = structura_sim::intramolecular(&a, &self.ws.env);
                    Ok(Value::Str(interact_text(&rep, &tr!("{} (intramolecular)", "{} (intramoléculaire)", "{} (intramolecular)", disp(&a)))))
                }
            }
            "predict" | "predire" | "prédire" | "predecir" => {
                arity(1, 8)?;
                let reactants: Vec<Molecule> = args
                    .iter()
                    .enumerate()
                    .map(|(i, v)| Self::mol(v, "predict", i))
                    .collect::<Result<_, _>>()?;
                Ok(Value::Reactions(structura_sim::predict(&reactants, &self.ws.env)))
            }
            "balance" | "equilibrer" | "équilibrer" | "equilibrar" => {
                arity(1, 1)?;
                let s = Self::text(&args[0], "balance", 0)?;
                let mut eq = crate::parse_equation_lang(&s, cur_lang()).map_err(|e| format!("balance: {e}"))?;
                let note = eq.balance_with_note_lang(cur_lang()).map_err(|e| format!("balance: {e}"))?;
                if let Some(note) = note {
                    self.out.push(ScriptOutput::Equation(eq.to_mhchem()));
                    self.out.push(ScriptOutput::Text(note));
                    // already emitted: return an empty list so it is not printed twice
                    return Ok(Value::List(vec![]));
                }
                Ok(Value::Eq(eq))
            }
            "export" | "exporter" | "exportar" => {
                arity(2, 2)?;
                let m = Self::mol(&args[0], "export", 0)?;
                let fmt = Self::text(&args[1], "export", 1)?;
                let txt = match fmt.to_lowercase().as_str() {
                    "smiles" | "smi" => smiles::to_smiles(&m),
                    "mol" | "molfile" => molfile::write_molfile(&m),
                    "mrv" | "marvin" => mrv::write_mrv(&[m]),
                    other => {
                        return Err(tr!(
                            "export: unknown format \"{other}\" (expected: smiles, mol, mrv)",
                            "export : format inconnu « {other} » (attendus : smiles, mol, mrv)",
                            "export: formato desconocido \"{other}\" (esperados: smiles, mol, mrv)"
                        ))
                    }
                };
                Ok(Value::Str(txt))
            }
            "formula" | "formule" | "fórmula" => {
                arity(1, 1)?;
                Ok(Value::Str(Self::mol(&args[0], "formula", 0)?.formula()))
            }
            "mass" | "masse" | "masa" => {
                arity(1, 1)?;
                let m = Self::mol(&args[0], "mass", 0)?;
                Ok(Value::Str(format!("{} g/mol", fr(m.molar_mass(), 3))))
            }
            "antimony" => {
                arity(1, 1)?;
                let src = Self::text(&args[0], "antimony", 0)?;
                let net = crate::network::parse_antimony_lang(&src, cur_lang())
                    .map_err(|e| format!("antimony: {e}"))?;
                Ok(Value::Network(net))
            }
            "load" | "charger" | "cargar" => {
                arity(1, 1)?;
                let path = Self::text(&args[0], "load", 0)?;
                let txt = std::fs::read_to_string(&path).map_err(|e| {
                    tr!("load: cannot read \"{path}\" ({e})", "load : lecture de « {path} » impossible ({e})", "load: no se puede leer \"{path}\" ({e})")
                })?;
                let ext = std::path::Path::new(&path)
                    .extension()
                    .and_then(|e| e.to_str())
                    .unwrap_or("")
                    .to_lowercase();
                let is_sbml = match ext.as_str() {
                    "xml" | "sbml" => true,
                    "ant" | "antimony" => false,
                    _ => txt.trim_start().starts_with('<'),
                };
                let net = if is_sbml {
                    crate::network::parse_sbml_lang(&txt, cur_lang())
                } else {
                    crate::network::parse_antimony_lang(&txt, cur_lang())
                }
                .map_err(|e| format!("load ({path}): {e}"))?;
                Ok(Value::Network(net))
            }
            "export_network" | "export_net" | "exporter_reseau" | "exportar_red" => {
                arity(2, 2)?;
                let Value::Network(net) = &args[0] else {
                    return Err(Self::not_network("export_network", &args[0]));
                };
                let fmt = Self::text(&args[1], "export_network", 1)?;
                Ok(Value::Str(match fmt.to_lowercase().as_str() {
                    "antimony" | "ant" => crate::network::write_antimony(net),
                    "sbml" | "xml" => crate::network::write_sbml(net),
                    other => {
                        return Err(tr!(
                            "export_network: unknown format \"{other}\" (expected: antimony, sbml)",
                            "export_network : format inconnu « {other} » (attendus : antimony, sbml)",
                            "export_network: formato desconocido \"{other}\" (esperados: antimony, sbml)"
                        ))
                    }
                }))
            }
            "equations" | "ecuaciones" => {
                arity(1, 1)?;
                let Value::Network(net) = &args[0] else {
                    return Err(Self::not_network("equations", &args[0]));
                };
                for line in net.to_equations() {
                    match crate::parse_equation_lang(&line, cur_lang()) {
                        Ok(eq) => self.out.push(ScriptOutput::Equation(eq.to_mhchem())),
                        Err(_) => self.out.push(ScriptOutput::Equation(line)),
                    }
                }
                Ok(Value::List(vec![]))
            }
            "bricks" | "briques" | "bloques" => {
                arity(0, 0)?;
                let bs = structura_core::library::builtin_bricks();
                if bs.is_empty() {
                    return Ok(Value::Str(tr!("Brick library is empty.", "Bibliothèque de briques vide.", "La biblioteca de bloques está vacía.")));
                }
                let lines: Vec<String> = bs
                    .iter()
                    .map(|b| {
                        let ports: Vec<&str> = b.ports.iter().map(|p| p.name.as_str()).collect();
                        format!("  {} — {} [{}] ports: {}", b.id, b.name, b.category, ports.join(", "))
                    })
                    .collect();
                Ok(Value::Str(tr!("Available bricks ({}):\n{}", "Briques disponibles ({}) :\n{}", "Bloques disponibles ({}):\n{}", bs.len(), lines.join("\n"))))
            }
            "library" | "bibliotheque" | "bibliothèque" | "biblioteca" => {
                arity(0, 0)?;
                let mut names: Vec<String> = structura_core::library::named_molecules()
                    .iter()
                    .map(|(n, _)| n.to_string())
                    .collect();
                names.extend(crate::equation::alias_names().iter().map(|s| s.to_string()));
                Ok(Value::Str(tr!("Named molecules ({}): {}", "Molécules nommées ({}) : {}", "Moléculas con nombre ({}): {}", names.len(), names.join(", "))))
            }
            _ => Err(tr!(
                "unknown function \"{}\" (available: {})",
                "fonction inconnue « {} » (disponibles : {})",
                "función desconocida \"{}\" (disponibles: {})",
                c.name,
                FUNCTIONS.join(", ")
            )),
        }
    }

    fn not_network(f: &str, v: &Value) -> String {
        tr!(
            "{}: a reaction network is expected, not {}",
            "{} : un réseau réactionnel est attendu, pas {}",
            "{}: se espera una red de reacciones, no {}",
            f,
            v.kind()
        )
    }

    fn eval_args(&mut self, c: &Call) -> Result<(Vec<Value>, Vec<(String, Value)>), String> {
        let mut pos = vec![];
        let mut named = vec![];
        for a in &c.args {
            let v = self.eval(&a.value)?;
            match &a.name {
                Some(n) => named.push((n.clone(), v)),
                None => pos.push(v),
            }
        }
        Ok((pos, named))
    }

    fn simulate_network(&mut self, c: &Call) -> Result<Value, String> {
        let (pos, named) = self.eval_args(c)?;
        let Some(Value::Network(net)) = pos.first() else {
            return Err(match pos.first() {
                Some(v) => Self::not_network("simulate_network", v),
                None => tr!(
                    "simulate_network: a reaction network is expected as first argument",
                    "simulate_network : un réseau réactionnel est attendu en premier argument",
                    "simulate_network: se espera una red de reacciones como primer argumento"
                ),
            });
        };
        let (mut t, mut samples, mut volume, mut seed) = (10.0f64, 50usize, 1e-15f64, 42u64);
        let mut method = "ode".to_string();
        for (k, v) in &named {
            let num = || match v {
                Value::Num(n) => Ok(*n),
                _ => Err(tr!("simulate_network: \"{k}\" expects a number", "simulate_network : « {k} » attend un nombre", "simulate_network: \"{k}\" espera un número")),
            };
            match k.as_str() {
                "t" | "time" | "temps" | "tiempo" => t = num()?,
                "samples" | "echantillons" | "muestras" => samples = num()?.max(2.0) as usize,
                "volume" | "volumen" => volume = num()?,
                "seed" | "graine" | "semilla" => seed = num()? as u64,
                "method" | "methode" | "método" | "metodo" => match v {
                    Value::Str(s) => method = s.to_lowercase(),
                    _ => return Err(tr!("simulate_network: \"method\" expects \"ode\" or \"ssa\"", "simulate_network : « method » attend \"ode\" ou \"ssa\"", "simulate_network: \"method\" espera \"ode\" o \"ssa\"")),
                },
                other => {
                    return Err(tr!(
                        "simulate_network: unknown argument \"{other}\" (t, samples, method, volume, seed)",
                        "simulate_network : argument inconnu « {other} » (t, samples, method, volume, seed)",
                        "simulate_network: argumento desconocido \"{other}\" (t, samples, method, volume, seed)"
                    ))
                }
            }
        }
        let traj = match method.as_str() {
            "ode" => crate::network::simulate_ode(net, t, samples),
            "ssa" => crate::network::simulate_ssa(net, volume, t, samples, seed),
            other => {
                return Err(tr!(
                    "simulate_network: unknown method \"{other}\" (ode, ssa)",
                    "simulate_network : méthode inconnue « {other} » (ode, ssa)",
                    "simulate_network: método desconocido \"{other}\" (ode, ssa)"
                ))
            }
        }
        .map_err(|e| format!("simulate_network: {e}"))?;
        let mut s = tr!(
            "Network simulation {} ({}, t = {} s), concentrations in mM:\n",
            "Simulation du réseau {} ({}, t = {} s), concentrations en mM :\n",
            "Simulación de la red {} ({}, t = {} s), concentraciones en mM:\n",
            net.name,
            method.to_uppercase(),
            fr(t, 2)
        );
        s.push_str(&format!(
            "  {:<16} {:>12} {:>12}\n",
            tr!("Species", "Espèce", "Especie"),
            tr!("initial", "initial", "inicial"),
            tr!("final", "final", "final")
        ));
        for (i, id) in traj.species.iter().enumerate() {
            let a = traj.values.first().and_then(|r| r.get(i)).copied().unwrap_or(0.0);
            let b = traj.values.last().and_then(|r| r.get(i)).copied().unwrap_or(0.0);
            s.push_str(&format!("  {:<16} {:>12} {:>12}\n", id, fr(a, 4), fr(b, 4)));
        }
        self.out.push(ScriptOutput::Trajectory {
            name: net.name.clone(),
            times: traj.times.clone(),
            species: traj.species.clone(),
            values: traj.values.clone(),
        });
        Ok(Value::Str(s.trim_end().to_string()))
    }

    fn to_network(&mut self, c: &Call) -> Result<Value, String> {
        let (pos, named) = self.eval_args(c)?;
        let outcomes = match pos.as_slice() {
            [Value::Reactions(r)] => r.clone(),
            _ => {
                return Err(tr!(
                    "network: expected predict(…) results, e.g. network(predict(a, b), glc=5)",
                    "network : résultats de predict(…) attendus, ex. network(predict(a, b), glc=5)",
                    "network: se esperan resultados de predict(…), p. ej. network(predict(a, b), glc=5)"
                ))
            }
        };
        let base = crate::network::from_outcomes(&outcomes, &[]);
        let mut initial: Vec<(String, f64)> = vec![];
        for (k, v) in named {
            let Value::Num(conc) = v else {
                return Err(tr!(
                    "network: \"{k}\" expects a concentration (mM)",
                    "network : « {k} » attend une concentration (mM)",
                    "network: \"{k}\" espera una concentración (mM)"
                ));
            };
            let mut cands = vec![k.clone()];
            if let Some(Value::Mol(m)) = self.vars.get(&k) {
                cands.push(m.name.clone());
                cands.push(m.formula());
            }
            // only names that exist in the network (case-insensitive)
            for sp in &base.species {
                if cands.iter().any(|c| c.eq_ignore_ascii_case(&sp.name) || c.eq_ignore_ascii_case(&sp.id)) {
                    initial.push((sp.name.clone(), conc));
                }
            }
        }
        Ok(Value::Network(crate::network::from_outcomes(&outcomes, &initial)))
    }

    fn simulate(&mut self, c: &Call) -> Result<Value, String> {
        let mut cfg = structura_sim::SimConfig::default();
        let mut species: Vec<structura_sim::Species> = vec![];
        for a in &c.args {
            let Some(key) = &a.name else {
                return Err(tr!("simulate: use the name=count form, e.g. simulate(glc=1000, t=10)", "simulate : utilisez la forme nom=quantité, par ex. simulate(glc=1000, t=10)", "simulate: use la forma nombre=cantidad, p. ej. simulate(glc=1000, t=10)"));
            };
            let v = self.eval(&a.value)?;
            let num = |what: &str| match &v {
                Value::Num(n) if *n >= 0.0 => Ok(*n),
                _ => Err(tr!("simulate: \"{what}\" expects a positive number", "simulate : « {what} » attend un nombre positif", "simulate: \"{what}\" espera un número positivo")),
            };
            match key.as_str() {
                "t" | "time" | "temps" => {
                    let t = num("t")?;
                    if t <= 0.0 {
                        return Err(tr!("simulate: t must be > 0", "simulate : t doit être > 0", "simulate: t debe ser > 0"));
                    }
                    cfg.max_time_s = t;
                }
                "seed" | "graine" => cfg.seed = num("seed")? as u64,
                "samples" | "echantillons" => cfg.samples = (num("samples")? as usize).max(2),
                "steps" | "pas" => cfg.max_steps = num("steps")? as usize,
                name => {
                    let count = num(name)?;
                    let mol = match self.vars.get(name) {
                        Some(Value::Mol(m)) => m.clone(),
                        Some(Value::Asm(a)) => a.molecule.clone(),
                        Some(other) => {
                            return Err(tr!(
                                "simulate: \"{}\" is {}, a molecule is expected",
                                "simulate : « {} » est {}, une molécule est attendue",
                                "simulate: \"{}\" es {}, se espera una molécula",
                                name,
                                other.kind()
                            ))
                        }
                        None => {
                            return Err(tr!(
                                "simulate: \"{name}\" is neither t/seed/samples/steps nor a defined molecule",
                                "simulate : « {name} » n'est ni t/seed/samples/steps ni une molécule définie",
                                "simulate: \"{name}\" no es t/seed/samples/steps ni una molécula definida"
                            ))
                        }
                    };
                    let mut mol = mol;
                    if mol.name.is_empty() {
                        mol.name = name.to_string();
                    }
                    species.push(structura_sim::Species { molecule: mol, count: count as u64 });
                }
            }
        }
        if species.is_empty() {
            return Err(tr!("simulate: no species (e.g. simulate(glc=1000, atp=1000, t=10))", "simulate : aucune espèce (ex. simulate(glc=1000, atp=1000, t=10))", "simulate: ninguna especie (p. ej. simulate(glc=1000, atp=1000, t=10))"));
        }
        let res = structura_sim::simulate(&species, &self.ws.env, &cfg);
        let mut s = tr!(
            "Stochastic simulation (Gillespie): t = {} s, T = {} K, pH {}\n",
            "Simulation stochastique (Gillespie) : t = {} s, T = {} K, pH {}\n",
            "Simulación estocástica (Gillespie): t = {} s, T = {} K, pH {}\n",
            fr(cfg.max_time_s, 2),
            fr(self.ws.env.temperature_k, 2),
            fr(self.ws.env.ph, 1)
        );
        if res.counts.is_empty() || res.species.is_empty() {
            s.push_str(&tr!("No event: no reaction applies to the given species.\n", "Aucun événement : aucune réaction applicable aux espèces fournies.\n", "Ningún evento: ninguna reacción aplicable a las especies dadas.\n"));
            for sp in &species {
                s.push_str(&format!("  {:<24} {}\n", disp(&sp.molecule), sp.count));
            }
        } else {
            let first = &res.counts[0];
            let last = res.counts.last().unwrap();
            s.push_str(&format!("  {:<24} {:>10} {:>10}\n", tr!("Species", "Espèce", "Especie"), tr!("initial", "initial", "inicial"), tr!("final", "final", "final")));
            for (i, name) in res.species.iter().enumerate() {
                s.push_str(&format!(
                    "  {:<24} {:>10} {:>10}\n",
                    name,
                    first.get(i).copied().unwrap_or(0),
                    last.get(i).copied().unwrap_or(0)
                ));
            }
            let fired: Vec<String> =
                res.firings.iter().filter(|(_, n)| *n > 0).map(|(id, n)| format!("{id} ×{n}")).collect();
            if fired.is_empty() {
                s.push_str(&tr!("No reaction took place.\n", "Aucune réaction n'a eu lieu.\n", "No tuvo lugar ninguna reacción.\n"));
            } else {
                s.push_str(&tr!("Reactions: {}\n", "Réactions : {}\n", "Reacciones: {}\n", fired.join(", ")));
            }
        }
        Ok(Value::Str(s.trim_end().to_string()))
    }
}

fn trim_num(n: f64) -> String {
    let s = format!("{n:.4}");
    let s = s.trim_end_matches('0').trim_end_matches('.');
    s.to_string()
}

fn disp(m: &Molecule) -> String {
    if m.name.is_empty() { m.formula() } else { m.name.clone() }
}

fn lookup_named(name: &str) -> Result<Molecule, String> {
    let lib = structura_core::library::named_molecules();
    let found = lib
        .iter()
        .find(|(n, _)| n.eq_ignore_ascii_case(name))
        .map(|(n, s)| (n.to_string(), s.to_string()))
        .or_else(|| {
            crate::equation::alias_smiles(name).map(|s| (name.to_string(), s.to_string()))
        })
        .or_else(|| {
            // built-in PubChem catalog (~600 molecules): exact name or CID
            structura_core::library::search_catalog(name)
                .into_iter()
                .find(|e| e.name.eq_ignore_ascii_case(name) || e.cid.to_string() == name.trim())
                .map(|e| (e.name.to_string(), e.smiles.to_string()))
        })
        .or_else(|| {
            let low = name.to_lowercase();
            let hits: Vec<_> = lib.iter().filter(|(n, _)| n.to_lowercase().contains(&low)).collect();
            if hits.len() == 1 { Some((hits[0].0.to_string(), hits[0].1.to_string())) } else { None }
        });
    let Some((n, smi)) = found else {
        let low = name.to_lowercase();
        let near: Vec<String> = lib
            .iter()
            .map(|(n, _)| n.to_string())
            .chain(crate::equation::alias_names().iter().map(|s| s.to_string()))
            .filter(|n| {
                let nl = n.to_lowercase();
                nl.contains(&low) || low.contains(&nl)
            })
            .take(8)
            .collect();
        return Err(if near.is_empty() {
            tr!("unknown named molecule \"{name}\" (see library())", "molécule nommée inconnue « {name} » (voir library())", "molécula con nombre desconocida \"{name}\" (véase library())")
        } else {
            tr!("unknown named molecule \"{name}\"; close matches: {}", "molécule nommée inconnue « {name} » ; proches : {}", "molécula con nombre desconocida \"{name}\"; parecidas: {}", near.join(", "))
        });
    };
    let mut m = smiles::parse_smiles(&smi)
        .map_err(|e| tr!("named: the SMILES of \"{n}\" is unreadable ({e})", "named : le SMILES de « {n} » est illisible ({e})", "named: el SMILES de \"{n}\" es ilegible ({e})"))?;
    m.name = n;
    ensure_coords(&mut m);
    Ok(m)
}

fn lookup_brick(key: &str) -> Result<Brick, String> {
    if let Some(b) = structura_core::library::find_brick(key) {
        return Ok(b);
    }
    let bricks = structura_core::library::builtin_bricks();
    let ids: Vec<&str> = bricks.iter().map(|b| b.id.as_str()).take(12).collect();
    Err(if ids.is_empty() {
        tr!("unknown brick \"{key}\" (the brick library is empty)", "brique inconnue « {key} » (la bibliothèque de briques est vide)", "bloque desconocido \"{key}\" (la biblioteca de bloques está vacía)")
    } else {
        tr!("unknown brick \"{key}\" (examples: {}; see bricks())", "brique inconnue « {key} » (exemples : {} ; voir bricks())", "bloque desconocido \"{key}\" (ejemplos: {}; véase bricks())", ids.join(", "))
    })
}

fn port_index(a: &Assembly, sel: &Value, which: usize) -> Result<usize, String> {
    match sel {
        Value::Num(n) if *n >= 0.0 && (*n as usize) < a.ports.len() && n.fract() == 0.0 => Ok(*n as usize),
        Value::Str(s) => a
            .ports
            .iter()
            .position(|p| p.name == *s)
            .or_else(|| a.ports.iter().position(|p| p.name.eq_ignore_ascii_case(s)))
            .ok_or_else(|| {
                let names: Vec<&str> = a.ports.iter().map(|p| p.name.as_str()).collect();
                tr!(
                    "snap: assembly #{} has no port \"{}\" (free ports: {})",
                    "snap : l'assemblage n°{} n'a pas de port « {} » (ports libres : {})",
                    "snap: el ensamblaje n.º {} no tiene el puerto \"{}\" (puertos libres: {})",
                    which,
                    s,
                    if names.is_empty() { tr!("none", "aucun", "ninguno") } else { names.join(", ") }
                )
            }),
        other => Err(tr!(
            "snap: invalid port for assembly #{} ({}); give a quoted port name",
            "snap : port invalide pour l'assemblage n°{} ({}) ; donnez un nom de port entre guillemets",
            "snap: puerto no válido para el ensamblaje n.º {} ({}); dé un nombre de puerto entre comillas",
            which,
            other.kind()
        )),
    }
}

fn info_text(m: &Molecule) -> String {
    let d = structura_sim::Descriptors::compute(m);
    let mut s = String::new();
    s.push_str(&tr!("Molecule: {}\n", "Molécule : {}\n", "Molécula: {}\n", disp(m)));
    s.push_str(&tr!(
        "Formula: {} — molar mass {} g/mol\n",
        "Formule : {} — masse molaire {} g/mol\n",
        "Fórmula: {} — masa molar {} g/mol\n",
        d.formula,
        fr(d.molar_mass, 3)
    ));
    s.push_str(&tr!("Net charge: {:+}\n", "Charge nette : {:+}\n", "Carga neta: {:+}\n", d.net_charge));
    s.push_str(&tr!(
        "Heavy atoms: {} | H-bond donors: {} | Acceptors: {}\n",
        "Atomes lourds : {} | Donneurs de liaison H : {} | Accepteurs : {}\n",
        "Átomos pesados: {} | Donadores de enlace H: {} | Aceptores: {}\n",
        d.heavy_atoms,
        d.h_bond_donors,
        d.h_bond_acceptors
    ));
    s.push_str(&tr!(
        "Rotatable bonds: {} | Rings: {} (aromatic: {})\n",
        "Liaisons rotatives : {} | Cycles : {} (aromatiques : {})\n",
        "Enlaces rotables: {} | Anillos: {} (aromáticos: {})\n",
        d.rotatable_bonds,
        d.rings,
        d.aromatic_rings
    ));
    s.push_str(&tr!(
        "TPSA: {} Å² | logP: {} | Dipole moment: {} D\n",
        "TPSA : {} Å² | logP : {} | Moment dipolaire : {} D\n",
        "TPSA: {} Å² | logP: {} | Momento dipolar: {} D\n",
        fr(d.tpsa, 1),
        fr(d.logp, 2),
        fr(d.dipole_debye, 2)
    ));
    s.push_str(&tr!(
        "Lipinski rule: {} violation(s)",
        "Règle de Lipinski : {} violation(s)",
        "Regla de Lipinski: {} violación(es)",
        d.lipinski_violations
    ));
    s
}

fn group_label(k: structura_sim::GroupKind, lang: Lang) -> &'static str {
    use structura_sim::GroupKind::*;
    if lang == Lang::Fr {
        return k.label_fr();
    }
    let (en, es) = match k {
        PrimaryAlcohol => ("Primary alcohol", "Alcohol primario"),
        SecondaryAlcohol => ("Secondary alcohol", "Alcohol secundario"),
        TertiaryAlcohol => ("Tertiary alcohol", "Alcohol terciario"),
        Phenol => ("Phenol", "Fenol"),
        Aldehyde => ("Aldehyde", "Aldehído"),
        Ketone => ("Ketone", "Cetona"),
        CarboxylicAcid => ("Carboxylic acid", "Ácido carboxílico"),
        Carboxylate => ("Carboxylate", "Carboxilato"),
        Ester => ("Ester", "Éster"),
        Amide => ("Amide", "Amida"),
        PrimaryAmine => ("Primary amine", "Amina primaria"),
        SecondaryAmine => ("Secondary amine", "Amina secundaria"),
        TertiaryAmine => ("Tertiary amine", "Amina terciaria"),
        Ammonium => ("Ammonium", "Amonio"),
        Ether => ("Ether", "Éter"),
        Hemiacetal => ("Hemiacetal", "Hemiacetal"),
        Acetal => ("Acetal", "Acetal"),
        Thiol => ("Thiol", "Tiol"),
        Thioester => ("Thioester", "Tioéster"),
        Disulfide => ("Disulfide", "Disulfuro"),
        PhosphateMonoester => ("Phosphate monoester", "Fosfato monoéster"),
        PhosphateDiester => ("Phosphate diester", "Fosfato diéster"),
        Phosphoanhydride => ("Phosphoanhydride", "Fosfoanhídrido"),
        Alkene => ("Alkene", "Alqueno"),
        Alkyne => ("Alkyne", "Alquino"),
        AromaticRing => ("Aromatic ring", "Anillo aromático"),
        Halide => ("Halide", "Haluro"),
        Nitrile => ("Nitrile", "Nitrilo"),
        Imine => ("Imine", "Imina"),
    };
    lang.pick(en, k.label_fr(), es)
}

fn interaction_label(k: structura_sim::InteractionKind, lang: Lang) -> &'static str {
    use structura_sim::InteractionKind::*;
    if lang == Lang::Fr {
        return k.label_fr();
    }
    let (en, es) = match k {
        HydrogenBond => ("Hydrogen bond", "Enlace de hidrógeno"),
        IonicSaltBridge => ("Salt bridge (ionic)", "Puente salino (iónico)"),
        IonDipole => ("Ion–dipole", "Ion–dipolo"),
        DipoleDipole => ("Dipole–dipole (Keesom)", "Dipolo–dipolo (Keesom)"),
        VanDerWaals => ("Van der Waals (London)", "Van der Waals (London)"),
        PiStacking => ("π-stacking", "Apilamiento π"),
        CationPi => ("Cation–π", "Catión–π"),
        Hydrophobic => ("Hydrophobic effect", "Efecto hidrofóbico"),
        MetalCoordination => ("Metal coordination", "Coordinación metálica"),
    };
    lang.pick(en, k.label_fr(), es)
}

fn groups_text(m: &Molecule) -> String {
    let lang = cur_lang();
    let gs = structura_sim::detect_groups(m);
    if gs.is_empty() {
        return tr!(
            "{}: no functional group detected.",
            "{} : aucun groupe fonctionnel détecté.",
            "{}: ningún grupo funcional detectado.",
            disp(m)
        );
    }
    let mut counts: Vec<(&'static str, usize)> = vec![];
    for g in &gs {
        let l = group_label(g.kind, lang);
        match counts.iter_mut().find(|(k, _)| *k == l) {
            Some(e) => e.1 += 1,
            None => counts.push((l, 1)),
        }
    }
    let mut s = tr!(
        "Functional groups of {} ({}):\n",
        "Groupes fonctionnels de {} ({}) :\n",
        "Grupos funcionales de {} ({}):\n",
        disp(m),
        gs.len()
    );
    for (l, n) in &counts {
        s.push_str(&format!("  • {l} × {n}\n"));
    }
    s.push_str(&tr!("Details:\n", "Détail :\n", "Detalle:\n"));
    for g in &gs {
        let c = g.center;
        let sym = m.atoms.get(c).map(|a| a.symbol()).unwrap_or("?");
        s.push_str(&tr!(
            "  - {}: key atom {}{} ({} atoms)\n",
            "  - {} : atome clé {}{} ({} atomes)\n",
            "  - {}: átomo clave {}{} ({} átomos)\n",
            group_label(g.kind, lang),
            sym,
            c + 1,
            g.atoms.len()
        ));
    }
    s.trim_end().to_string()
}

fn interact_text(rep: &structura_sim::InteractionReport, title: &str) -> String {
    let lang = cur_lang();
    let mut s = tr!(
        "Non-covalent interactions: {}\n",
        "Interactions non covalentes : {}\n",
        "Interacciones no covalentes: {}\n",
        title
    );
    if rep.interactions.is_empty() {
        s.push_str(&tr!(
            "No non-covalent interaction detected.",
            "Aucune interaction non covalente détectée.",
            "No se detectó ninguna interacción no covalente."
        ));
        return s;
    }
    s.push_str(&tr!(
        "Binding probability: {} % | Estimated Kd: {:.2e} mol/L | Expected energy: {} kJ/mol\n",
        "Probabilité de liaison : {} % | Kd estimé : {:.2e} mol/L | Énergie attendue : {} kJ/mol\n",
        "Probabilidad de unión: {} % | Kd estimada: {:.2e} mol/L | Energía esperada: {} kJ/mol\n",
        fr(rep.binding_probability * 100.0, 1),
        rep.kd_molar,
        fr(rep.expected_energy_kj, 1)
    ));
    let mut v: Vec<&structura_sim::Interaction> = rep.interactions.iter().collect();
    v.sort_by(|a, b| b.probability.partial_cmp(&a.probability).unwrap_or(std::cmp::Ordering::Equal));
    for i in v {
        s.push_str(&format!(
            "  • {}: ΔG = {} kJ/mol, p = {} %{}\n",
            interaction_label(i.kind, lang),
            fr(i.energy_kj, 1),
            fr(i.probability * 100.0, 1),
            if i.explanation.is_empty() { String::new() } else { format!(" — {}", i.explanation) }
        ));
    }
    s.trim_end().to_string()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ws_fr() -> Workspace {
        let mut ws = Workspace::default();
        ws.env.lang = Lang::Fr;
        ws
    }

    #[test]
    fn messages_follow_language() {
        let run_l = |l: Lang, src: &str| {
            let mut ws = Workspace::default();
            ws.env.lang = l;
            run_script(src, &mut ws)
        };
        assert!(run_l(Lang::En, "x = nope").unwrap_err().msg.contains("unknown identifier"));
        assert!(run_l(Lang::Fr, "x = nope").unwrap_err().msg.contains("identifiant inconnu"));
        assert!(run_l(Lang::Es, "x = nope").unwrap_err().msg.contains("identificador desconocido"));
        assert!(run_l(Lang::Es, "x = (").unwrap_err().msg.contains("columna"));
        assert!(run_l(Lang::En, "balance(\"H2 -> O2\")").unwrap_err().msg.contains("cannot be balanced"));
        // `env lang=` switches language for the rest of the script (and persists in the workspace)
        let mut ws = Workspace::default();
        let e = run_script("env lang=es\ny = nope", &mut ws).unwrap_err();
        assert!(e.msg.contains("desconocido"), "{}", e.msg);
        assert_eq!(ws.env.lang, Lang::Es);
        assert!(run_script("env lang=xx", &mut ws).is_err());
        // decimal separator: dot in English
        let mut ws = Workspace::default();
        let out = run_script("env temp=298.15", &mut ws).unwrap();
        assert!(matches!(&out[0], ScriptOutput::Text(t) if t.contains("298.15 K")));
    }

    fn run(src: &str) -> Result<Vec<ScriptOutput>, ScriptError> {
        run_script(src, &mut ws_fr())
    }

    #[test]
    fn env_sets_conditions() {
        let mut ws = ws_fr();
        let out = run_script(
            "# conditions\nenv temp=298.15 ph=6.5 enzymes=[hexokinase, PFK] mg=false\n",
            &mut ws,
        )
        .unwrap();
        assert_eq!(ws.env.temperature_k, 298.15);
        assert_eq!(ws.env.ph, 6.5);
        assert_eq!(ws.env.enzymes, vec!["hexokinase", "pfk"]);
        assert!(!ws.env.magnesium);
        assert!(matches!(&out[0], ScriptOutput::Text(t) if t.contains("298,15")));
        run_script("env temp_c=37", &mut ws).unwrap();
        assert!((ws.env.temperature_k - 310.15).abs() < 1e-9);
    }

    #[test]
    fn env_errors() {
        let e = run("env ph=20").unwrap_err();
        assert_eq!(e.line, 1);
        assert!(e.msg.contains("pH"));
        let e = run("\nenv foo=1").unwrap_err();
        assert_eq!(e.line, 2);
        assert!(e.msg.contains("inconnu"));
    }

    #[test]
    fn equation_lines_are_balanced() {
        let out = run("\\ce{C6H12O6 + O2 -> CO2 + H2O}   # combustion").unwrap();
        assert_eq!(out, vec![ScriptOutput::Equation("\\ce{C6H12O6 + 6 O2 -> 6 CO2 + 6 H2O}".into())]);
        let out = run("\\ce{2 H2 + O2 -> 2 H2O}").unwrap();
        assert_eq!(out, vec![ScriptOutput::Equation("\\ce{2 H2 + O2 -> 2 H2O}".into())]);
        // unknown composition: kept as written + warning
        let out = run("\\ce{Foo + O2 -> Bar}").unwrap();
        assert!(matches!(&out[0], ScriptOutput::Equation(e) if e == "\\ce{Foo + O2 -> Bar}"));
        assert!(matches!(&out[1], ScriptOutput::Text(t) if t.contains("Foo")));
        let e = run("x = 1\n\\ce{A + -> B}").unwrap_err();
        assert_eq!(e.line, 2);
    }

    #[test]
    fn balance_function() {
        let out = run("balance(\"Fe + O2 -> Fe2O3\")").unwrap();
        assert_eq!(out, vec![ScriptOutput::Equation("\\ce{4 Fe + 3 O2 -> 2 Fe2O3}".into())]);
        let out = run("\"Cu + HNO3 -> Cu(NO3)2 + NO + H2O\" | balance()").unwrap();
        assert_eq!(
            out,
            vec![ScriptOutput::Equation("\\ce{3 Cu + 8 HNO3 -> 3 Cu(NO3)2 + 2 NO + 4 H2O}".into())]
        );
        let e = run("balance(\"H2 -> O2\")").unwrap_err();
        assert!(e.msg.starts_with("balance"));
        let out = run("balance(\"H2 + O2 -> H2O + H2O2\")").unwrap();
        assert_eq!(out.len(), 2);
    }

    #[test]
    fn errors_with_line_numbers() {
        let e = run("# c\n\nx = nope").unwrap_err();
        assert_eq!(e.line, 3);
        assert!(e.msg.contains("identifiant inconnu"));
        let e = run("x = frobnicate(1)").unwrap_err();
        assert!(e.msg.contains("fonction inconnue"));
        let e = run("x = 1\ny = (2").unwrap_err();
        assert_eq!(e.line, 2);
        let e = run("info(3)").unwrap_err();
        assert!(e.msg.contains("molécule"));
        let e = run("export(1, \"mol\")").unwrap_err();
        assert!(e.msg.contains("molécule"));
        let e = run("named(\"définitivement inconnu\")").unwrap_err();
        assert!(e.msg.contains("inconnue"));
        let e = run("brick(\"zzz\")").unwrap_err();
        assert!(e.msg.contains("brique"));
        // syntax errors abort before executing anything
        let mut ws = ws_fr();
        assert!(run_script("env ph=3\nx = (", &mut ws).is_err());
        assert_eq!(ws.env.ph, 7.4);
    }

    #[test]
    fn molecules_persist_in_workspace() {
        let mut ws = ws_fr();
        let mut m = Molecule::new("test");
        m.add_atom(structura_core::Atom::new(8));
        ws.molecules.insert("w".into(), m);
        let out = run_script("formula(w)\nx = w as \"Eau\"\nmass(x)", &mut ws).unwrap();
        assert_eq!(out[0], ScriptOutput::Text("H2O".into()));
        assert!(matches!(&out[1], ScriptOutput::Molecule { name, molecule } if name == "x" && molecule.name == "Eau"));
        assert!(matches!(&out[2], ScriptOutput::Text(t) if t.starts_with("18,015")));
        assert_eq!(ws.molecules["x"].name, "Eau");
    }

    #[test]
    fn smiles_when_parser_available() {
        // tolerant: the SMILES parser is implemented by another module
        let r = run("e = smiles(\"CCO\") as \"Éthanol\"\ninfo(e)\ngroups(e)\ninteract(e, e)\nexport(e, \"smiles\")");
        match r {
            Ok(out) => {
                assert!(matches!(&out[0], ScriptOutput::Molecule { name, .. } if name == "e"));
                assert!(matches!(&out[1], ScriptOutput::Text(t) if t.contains("Éthanol")));
            }
            Err(e) => assert!(e.msg.contains("SMILES"), "{e}"),
        }
    }

    #[test]
    fn simulate_argument_errors() {
        let e = run("simulate(t=10)").unwrap_err();
        assert!(e.msg.contains("aucune espèce"));
        let e = run("simulate(glc=10)").unwrap_err();
        assert!(e.msg.contains("glc"));
    }

    const ANT: &str = "model m()\n  compartment c = 1;\n  species A in c, B in c;\n  A = 10; B = 0;\n  k = 0.5;\n  R1: A -> B; k*A;\nend";

    #[test]
    fn network_functions() {
        let src = format!("n = antimony(\"\"\"\n{ANT}\n\"\"\")\nsimulate_network(n, t=4, samples=5)\nexport_network(n, \"antimony\")\nexport_network(n, \"sbml\")\nequations(n)\nn | simulate_network(t=2, method=\"ssa\", volume=1e-15)");
        let mut ws = ws_fr();
        let out = run_script(&src, &mut ws).unwrap();
        assert!(ws.networks.contains_key("n"));
        assert!(matches!(&out[0], ScriptOutput::Text(t) if t.contains("2 espèces")));
        let traj = out.iter().find_map(|o| match o {
            ScriptOutput::Trajectory { times, values, .. } => Some((times.len(), values.len())),
            _ => None,
        });
        assert_eq!(traj, Some((5, 5)));
        assert!(out.iter().any(|o| matches!(o, ScriptOutput::Equation(e) if e.contains("A") && e.contains("B"))));
        assert!(out.iter().any(|o| matches!(o, ScriptOutput::Text(t) if t.contains("<sbml"))));
        // network persists across runs
        let out = run_script("simulate_network(n, t=1)", &mut ws).unwrap();
        assert!(out.iter().any(|o| matches!(o, ScriptOutput::Trajectory { .. })));
    }

    #[test]
    fn network_errors_and_load() {
        assert!(run("simulate_network(3)").is_err());
        assert!(run("antimony(\"R1: A -> B; k*(\")").is_err());
        let e = run("load(\"/definitely/missing.ant\")").unwrap_err();
        assert!(e.msg.contains("missing.ant"));
        let e = run("x = 1\ny = \"\"\"abc").unwrap_err();
        assert_eq!(e.line, 2);
        let e = run("network(1)").unwrap_err();
        assert!(e.msg.contains("predict"));
        // triple-quoted string keeps `#` and newlines
        let out = run("\"\"\"a # b\nc\"\"\"").unwrap();
        assert_eq!(out, vec![ScriptOutput::Text("a # b\nc".into())]);
    }

    #[test]
    fn listing_functions() {
        assert!(run("library()").is_ok());
        assert!(run("bricks()").is_ok());
    }
}
