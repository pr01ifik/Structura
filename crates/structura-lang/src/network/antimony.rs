//! Antimony text format (subset): parser and writer.
//!
//! Supported: `model name()` / `end` wrapper (optional), comments `//` and `#`,
//! reactions `J1: A + 2 B -> C; k1*A*B` (rate law after `;` or on the next line),
//! `$X` boundary species, `species`/`const species`/`var species`, `compartment c = 1;`,
//! `A in cell`, assignments `k1 = 0.1; A = 5`, `const k = 2`, display names `A is "Name"`,
//! comma-separated declarations, and the Structura extension `// @smiles A "OC..."`.
//!
//! Arrow semantics (as in Antimony): `->` is a **reversible** reaction, `=>` an
//! **irreversible** one; `<->` and `<=>` are accepted as reversible aliases. The flag is
//! informational (SBML `reversible`): the rate law is always taken verbatim.
//! Assignments are evaluated in order and must be numeric (may use earlier values).
//! Species values are initial concentrations in mM.

use super::expr::Expr;
use super::model::*;
use crate::equation::with_lang;
use crate::Lang;
use std::collections::HashMap;

pub fn parse_antimony(src: &str) -> Result<ReactionNetwork, NetError> {
    parse_antimony_lang(src, Lang::default())
}

pub fn parse_antimony_lang(src: &str, lang: Lang) -> Result<ReactionNetwork, NetError> {
    with_lang(lang, || parse_inner(src))
}

struct Piece {
    line: usize,
    text: String,
}

fn strip_comment(l: &str) -> &str {
    let mut cut = l.len();
    let mut in_str = false;
    let b = l.as_bytes();
    for (i, &c) in b.iter().enumerate() {
        if c == b'"' {
            in_str = !in_str;
        } else if !in_str && (c == b'#' || (c == b'/' && b.get(i + 1) == Some(&b'/'))) {
            cut = i;
            break;
        }
    }
    &l[..cut]
}

fn split_top(s: &str, sep: char) -> Vec<&str> {
    let mut out = vec![];
    let (mut depth, mut in_str, mut st) = (0i32, false, 0);
    for (i, c) in s.char_indices() {
        match c {
            '"' => in_str = !in_str,
            '(' if !in_str => depth += 1,
            ')' if !in_str => depth -= 1,
            c if c == sep && depth == 0 && !in_str => {
                out.push(&s[st..i]);
                st = i + c.len_utf8();
            }
            _ => {}
        }
    }
    out.push(&s[st..]);
    out
}

fn is_ident(s: &str) -> bool {
    let mut c = s.chars();
    matches!(c.next(), Some(x) if x.is_alphabetic() || x == '_') && c.all(|x| x.is_alphanumeric() || x == '_')
}

fn find_arrow(s: &str) -> Option<(usize, usize, bool)> {
    // returns (start, end, reversible)
    for (i, _) in s.char_indices() {
        let r = &s[i..];
        for (a, rev) in [("<->", true), ("<=>", true), ("->", true), ("=>", false)] {
            if r.starts_with(a) {
                return Some((i, i + a.len(), rev));
            }
        }
    }
    None
}

enum Stmt {
    Reaction { label: Option<String>, left: String, right: String, reversible: bool, rate: Option<String> },
    Decl { kind: DeclKind, constant: bool, body: String },
    Smiles { id: String, smiles: String },
}

#[derive(Clone, Copy, PartialEq)]
enum DeclKind {
    Species,
    Compartment,
    Plain,
}

fn parse_inner(src: &str) -> Result<ReactionNetwork, NetError> {
    let mut net = ReactionNetwork::default();
    // --- split into statement pieces
    let mut pieces: Vec<Piece> = vec![];
    let mut smiles_ann: Vec<(usize, String, String)> = vec![];
    for (i, raw) in src.lines().enumerate() {
        let ln = i + 1;
        let t = raw.trim_start();
        for pre in ["//", "#"] {
            if let Some(rest) = t.strip_prefix(pre) {
                let rest = rest.trim();
                if let Some(a) = rest.strip_prefix("@smiles") {
                    let a = a.trim();
                    let (id, q) = a.split_once(char::is_whitespace).unwrap_or((a, ""));
                    let q = q.trim();
                    if q.len() >= 2 && q.starts_with('"') && q.ends_with('"') && is_ident(id.trim_start_matches('$')) {
                        smiles_ann.push((ln, id.trim_start_matches('$').to_string(), q[1..q.len() - 1].to_string()));
                    } else {
                        return Err(NetError::new(ln, tr!("malformed @smiles annotation (expected: @smiles ID \"SMILES\")", "annotation @smiles mal formée (attendu : @smiles ID \"SMILES\")", "anotación @smiles mal formada (se esperaba: @smiles ID \"SMILES\")")));
                    }
                }
            }
        }
        let l = strip_comment(raw);
        for p in split_top(l, ';') {
            let p = p.trim();
            if !p.is_empty() {
                pieces.push(Piece { line: ln, text: p.to_string() });
            }
        }
    }
    // --- classify
    let mut stmts: Vec<(usize, Stmt)> = vec![];
    let mut k = 0;
    while k < pieces.len() {
        let Piece { line, text } = &pieces[k];
        let line = *line;
        k += 1;
        let low = text.to_lowercase();
        if low == "end" {
            break;
        }
        if low.starts_with("model ") || low == "model" || low.starts_with("module ") {
            let rest = text.split_whitespace().nth(1).unwrap_or("");
            let name = rest.split('(').next().unwrap_or("").trim();
            if net.name.is_empty() {
                net.name = name.to_string();
            }
            continue;
        }
        {
            let first = low.split(|c: char| c.is_whitespace() || c == '(').next().unwrap_or("");
            if ["import", "function", "unit", "event", "at"].contains(&first) {
                return Err(NetError::new(line, tr!("unsupported Antimony construct '{}'", "construction Antimony non gérée « {} »", "construcción Antimony no soportada '{}'", first)));
            }
        }
        if let Some((a0, a1, rev)) = find_arrow(text) {
            let (head, left) = {
                let l = &text[..a0];
                match l.split_once(':') {
                    Some((lab, rest)) if is_ident(lab.trim()) => (Some(lab.trim().to_string()), rest.to_string()),
                    _ => (None, l.to_string()),
                }
            };
            let right = text[a1..].to_string();
            // the rate law is the next piece
            let mut rate = None;
            if k < pieces.len() && find_arrow(&pieces[k].text).is_none() {
                let nt = &pieces[k].text;
                let first = nt.split_whitespace().next().unwrap_or("").to_lowercase();
                let looks_decl = ["species", "var", "const", "compartment", "end", "model"].contains(&first.as_str());
                let is_assign = !looks_decl && nt.contains('=') && !nt.contains("==");
                if !looks_decl && !is_assign {
                    rate = Some(nt.clone());
                    k += 1;
                }
            }
            stmts.push((line, Stmt::Reaction { label: head, left, right, reversible: rev, rate }));
            continue;
        }
        // declarations / assignments
        let mut words = text.as_str();
        let (mut kind, mut constant) = (DeclKind::Plain, false);
        loop {
            let t = words.trim_start();
            let w = t.split_whitespace().next().unwrap_or("");
            match w {
                "species" | "ext" => kind = DeclKind::Species,
                "compartment" => kind = DeclKind::Compartment,
                "const" => constant = true,
                "var" | "substanceOnly" | "formula" => {}
                _ => break,
            }
            words = &t[w.len()..];
        }
        stmts.push((line, Stmt::Decl { kind, constant, body: words.to_string() }));
    }
    for (ln, id, s) in smiles_ann {
        stmts.push((ln, Stmt::Smiles { id, smiles: s }));
    }

    // --- pass 1: entities
    let mut display: Vec<(usize, String, String)> = vec![];
    let mut assigns: Vec<(usize, String, String, DeclKind)> = vec![];
    let mut counter = 0;
    let mut boundary_decl: Vec<String> = vec![];
    for (line, st) in &stmts {
        let line = *line;
        match st {
            Stmt::Reaction { label, left, right, reversible, rate } => {
                let id = label.clone().unwrap_or_else(|| {
                    let id = format!("_J{}", counter);
                    id
                });
                counter += 1;
                let rate_s = rate.as_ref().ok_or_else(|| NetError::new(line, tr!("reaction '{}' has no rate law", "la réaction « {} » n'a pas de loi de vitesse", "la reacción '{}' no tiene ley de velocidad", id)))?;
                let rate = Expr::parse(rate_s).map_err(|e| NetError::new(line, e))?;
                let side = |s: &str, net: &mut ReactionNetwork, bd: &mut Vec<String>| -> Result<Vec<(String, f64)>, NetError> {
                    let mut v: Vec<(String, f64)> = vec![];
                    let s = s.trim();
                    if s.is_empty() || s == "0" {
                        return Ok(v);
                    }
                    for term in split_top(s, '+') {
                        let (coef, name) = parse_term(term).map_err(|e| NetError::new(line, e))?;
                        let (name, b) = match name.strip_prefix('$') {
                            Some(n) => (n.to_string(), true),
                            None => (name, false),
                        };
                        if b {
                            bd.push(name.clone());
                        }
                        net.ensure_species(&name);
                        if let Some(e) = v.iter_mut().find(|e| e.0 == name) {
                            e.1 += coef;
                        } else {
                            v.push((name, coef));
                        }
                    }
                    Ok(v)
                };
                let reactants = side(left, &mut net, &mut boundary_decl)?;
                let products = side(right, &mut net, &mut boundary_decl)?;
                if net.reactions.iter().any(|r| r.id == id) {
                    return Err(NetError::new(line, tr!("duplicate reaction id '{}'", "identifiant de réaction dupliqué « {} »", "id de reacción duplicado '{}'", id)));
                }
                net.reactions.push(ReactionDef { id, name: String::new(), reactants, products, modifiers: vec![], reversible: *reversible, rate });
            }
            Stmt::Smiles { .. } => {}
            Stmt::Decl { kind, constant, body } => {
                for item in split_top(body, ',') {
                    let item = item.trim();
                    if item.is_empty() {
                        continue;
                    }
                    // display name
                    let (item, disp) = match item.find(" is ") {
                        Some(p) if item.trim_end().ends_with('"') => {
                            let q = item[p + 4..].trim();
                            if q.len() >= 2 && q.starts_with('"') {
                                (item[..p].trim(), Some(q[1..q.len() - 1].to_string()))
                            } else {
                                (item, None)
                            }
                        }
                        _ => (item, None),
                    };
                    let (lhs, rhs) = match item.split_once('=') {
                        Some((l, r)) => (l.trim(), Some(r.trim())),
                        None => (item, None),
                    };
                    // `A in cell`
                    let mut parts = lhs.split_whitespace();
                    let nm = parts.next().unwrap_or("");
                    let (nm, bnd) = match nm.strip_prefix('$') {
                        Some(n) => (n, true),
                        None => (nm, false),
                    };
                    if !is_ident(nm) {
                        return Err(NetError::new(line, tr!("cannot understand '{}'", "« {} » incompréhensible", "no se entiende '{}'", item)));
                    }
                    let comp = match (parts.next(), parts.next(), parts.next()) {
                        (None, _, _) => None,
                        (Some("in"), Some(c), None) if is_ident(c) => Some(c.to_string()),
                        _ => return Err(NetError::new(line, tr!("cannot understand '{}'", "« {} » incompréhensible", "no se entiende '{}'", item))),
                    };
                    if let Some(c) = &comp {
                        net.ensure_compartment(c);
                    }
                    let k = *kind;
                    if k == DeclKind::Compartment {
                        net.ensure_compartment(nm);
                    }
                    if k == DeclKind::Species || net.species_index(nm).is_some() {
                        let i = net.ensure_species(nm);
                        if let Some(c) = comp {
                            net.species[i].compartment = c;
                        }
                        if bnd || (k == DeclKind::Species && *constant) {
                            net.species[i].boundary = true;
                        }
                    } else if comp.is_some() && k == DeclKind::Plain {
                        // `A in cell` for a not-yet-known species: declare it
                        let i = net.ensure_species(nm);
                        net.species[i].compartment = comp.unwrap();
                    }
                    if bnd {
                        boundary_decl.push(nm.to_string());
                    }
                    if let Some(d) = disp {
                        display.push((line, nm.to_string(), d));
                    }
                    if let Some(r) = rhs {
                        assigns.push((line, nm.to_string(), r.to_string(), k));
                    }
                }
            }
        }
    }
    for b in boundary_decl {
        if let Some(i) = net.species_index(&b) {
            net.species[i].boundary = true;
        }
    }
    for (line, id, d) in display {
        match net.species_index(&id) {
            Some(i) => net.species[i].name = d,
            None => match net.reactions.iter_mut().find(|r| r.id == id) {
                Some(r) => r.name = d,
                None => {} // display name of a parameter/compartment: ignored
            },
        }
        let _ = line;
    }
    // --- pass 2: assignments in order
    for (line, id, rhs, kind) in assigns {
        let e = Expr::parse(&rhs).map_err(|e| NetError::new(line, e))?;
        let v = {
            let env = |n: &str| -> Option<f64> {
                net.param(n)
                    .or_else(|| net.compartments.iter().find(|c| c.id == n).map(|c| c.size))
                    .or_else(|| net.species_by_id(n).map(|s| s.initial_concentration))
            };
            e.eval(&env).map_err(|m| NetError::new(line, m))?
        };
        if let Some(c) = net.compartments.iter_mut().find(|c| c.id == id) {
            c.size = v;
        } else if let Some(i) = net.species_index(&id) {
            net.species[i].initial_concentration = v;
        } else if kind == DeclKind::Compartment {
            net.compartments.push(Compartment { id, size: v });
        } else if let Some(p) = net.parameters.iter_mut().find(|p| p.id == id) {
            p.value = v;
        } else {
            net.parameters.push(Param { id, value: v });
        }
    }
    // --- annotations
    for (line, st) in &stmts {
        if let Stmt::Smiles { id, smiles } = st {
            match net.species_index(id) {
                Some(i) => net.species[i].smiles = Some(smiles.clone()),
                None => return Err(NetError::new(*line, tr!("@smiles: unknown species '{}'", "@smiles : espèce inconnue « {} »", "@smiles: especie desconocida '{}'", id))),
            }
        }
    }
    // --- validation with line numbers
    let reaction_lines: HashMap<String, usize> = {
        let mut m = HashMap::new();
        let mut cnt = 0;
        for (l, s) in &stmts {
            if let Stmt::Reaction { label, .. } = s {
                m.insert(label.clone().unwrap_or_else(|| format!("_J{}", cnt)), *l);
                cnt += 1;
            }
        }
        m
    };
    for r in &net.reactions {
        let mut vars = std::collections::BTreeSet::new();
        r.rate.variables(&mut vars);
        for v in vars {
            let known = net.species_index(&v).is_some()
                || net.param(&v).is_some()
                || net.compartments.iter().any(|c| c.id == v)
                || matches!(v.as_str(), "time" | "pi" | "exponentiale");
            if !known {
                return Err(NetError::new(
                    reaction_lines.get(&r.id).copied().unwrap_or(0),
                    tr!("undefined identifier '{}' in rate law of '{}'", "identifiant « {} » non défini dans la loi de vitesse de « {} »", "identificador '{}' no definido en la ley de velocidad de '{}'", v, r.id),
                ));
            }
        }
    }
    net.infer_modifiers();
    Ok(net)
}

fn parse_term(t: &str) -> Result<(f64, String), String> {
    let t = t.trim();
    let digits = t.chars().take_while(|c| c.is_ascii_digit() || *c == '.').count();
    let (coef, rest) = if digits > 0 {
        let c: f64 = t[..digits].parse().map_err(|_| tr!("bad stoichiometry '{}'", "stœchiométrie invalide « {} »", "estequiometría inválida '{}'", t))?;
        (c, t[digits..].trim_start().trim_start_matches('*').trim())
    } else {
        (1.0, t)
    };
    let nm = rest.strip_prefix('$').unwrap_or(rest);
    if !is_ident(nm) {
        return Err(tr!("bad species name '{}'", "nom d'espèce invalide « {} »", "nombre de especie inválido '{}'", rest));
    }
    Ok((coef, rest.to_string()))
}

/// Write the network as Antimony text (`->` reversible, `=>` irreversible).
pub fn write_antimony(net: &ReactionNetwork) -> String {
    let mut s = String::new();
    let name = if net.name.is_empty() { "network" } else { &net.name };
    s.push_str(&format!("model {}()\n", name));
    let sd = |v: &[(String, f64)], net: &ReactionNetwork| -> String {
        v.iter()
            .map(|(id, n)| {
                let d = if net.species_by_id(id).map(|x| x.boundary).unwrap_or(false) { "$" } else { "" };
                if (*n - 1.0).abs() < 1e-12 {
                    format!("{}{}", d, id)
                } else {
                    format!("{} {}{}", n, d, id)
                }
            })
            .collect::<Vec<_>>()
            .join(" + ")
    };
    for c in &net.compartments {
        s.push_str(&format!("  compartment {} = {};\n", c.id, c.size));
    }
    for sp in &net.species {
        let d = if sp.boundary { "$" } else { "" };
        s.push_str(&format!("  species {}{} in {};\n", d, sp.id, sp.compartment));
    }
    for sp in &net.species {
        s.push_str(&format!("  {} = {};\n", sp.id, sp.initial_concentration));
    }
    for sp in &net.species {
        if !sp.name.is_empty() {
            s.push_str(&format!("  {} is \"{}\";\n", sp.id, sp.name.replace('"', "'")));
        }
    }
    for p in &net.parameters {
        s.push_str(&format!("  {} = {};\n", p.id, p.value));
    }
    for r in &net.reactions {
        let arrow = if r.reversible { "->" } else { "=>" };
        let (l, rr) = (sd(&r.reactants, net), sd(&r.products, net));
        let body = [l.as_str(), arrow, rr.as_str()].iter().filter(|x| !x.is_empty()).cloned().collect::<Vec<_>>().join(" ");
        s.push_str(&format!("  {}: {}; {};\n", r.id, body, r.rate));
        if !r.name.is_empty() {
            s.push_str(&format!("  {} is \"{}\";\n", r.id, r.name.replace('"', "'")));
        }
    }
    for sp in &net.species {
        if let Some(sm) = &sp.smiles {
            s.push_str(&format!("  // @smiles {} \"{}\"\n", sp.id, sm));
        }
    }
    s.push_str("end\n");
    s
}
