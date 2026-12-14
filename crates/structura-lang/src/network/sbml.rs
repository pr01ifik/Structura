//! SBML Level 3 Version 2 export; import of L3 (any version) and L2 (V4 and friends).
//!
//! Imported: compartments, species (initialConcentration / initialAmount, boundaryCondition,
//! constant, name), global and local (prefixed `reactionId_`) parameters, reactions with
//! stoichiometry, modifiers, `reversible` and kinetic-law MathML. Ignored: function
//! definitions, rules, events, initial assignments, units, conversion factors,
//! `hasOnlySubstanceUnits` (species symbols are treated as concentrations).
//! Structura extension: `<annotation><structura:smiles>` in namespace `https://structura.app/ns`.

use super::expr::Expr;
use super::model::*;
use crate::equation::with_lang;
use crate::Lang;
use quick_xml::events::Event;
use quick_xml::Reader;
use std::collections::HashMap;

pub const STRUCTURA_NS: &str = "https://structura.app/ns";

// ------------------------------------------------------------------ DOM

#[derive(Debug, Default)]
struct Node {
    name: String,
    attrs: Vec<(String, String)>,
    text: String,
    children: Vec<Node>,
}

impl Node {
    fn attr(&self, k: &str) -> Option<&str> {
        self.attrs.iter().find(|(a, _)| a == k).map(|(_, v)| v.as_str())
    }
    fn child(&self, n: &str) -> Option<&Node> {
        self.children.iter().find(|c| c.name == n)
    }
    fn kids<'a>(&'a self, n: &'a str) -> impl Iterator<Item = &'a Node> {
        self.children.iter().filter(move |c| c.name == n)
    }
}

fn local(s: &str) -> String {
    match s.rfind(':') {
        Some(i) => s[i + 1..].to_string(),
        None => s.to_string(),
    }
}

fn mknode(e: &quick_xml::events::BytesStart) -> Node {
    let mut n = Node { name: local(e.name().as_ref()), ..Default::default() };
    for a in e.attributes().flatten() {
        let key = local(a.key.as_ref());
        let v = a.normalized_value(quick_xml::XmlVersion::Implicit1_0).map(|c| c.to_string()).unwrap_or_default();
        n.attrs.push((key, v));
    }
    n
}

fn parse_dom(src: &str) -> Result<Node, String> {
    let mut rd = Reader::from_str(src);
    let mut stack: Vec<Node> = vec![Node { name: "#root".into(), ..Default::default() }];
    loop {
        match rd.read_event() {
            Err(e) => return Err(e.to_string()),
            Ok(Event::Eof) => break,
            Ok(Event::Start(e)) => stack.push(mknode(&e)),
            Ok(Event::Empty(e)) => {
                let n = mknode(&e);
                if n.name == "sep" {
                    stack.last_mut().unwrap().text.push('\u{1}');
                } else {
                    stack.last_mut().unwrap().children.push(n);
                }
            }
            Ok(Event::End(_)) => {
                if stack.len() > 1 {
                    let n = stack.pop().unwrap();
                    let top = stack.last_mut().unwrap();
                    if n.name == "sep" {
                        top.text.push('\u{1}');
                    } else {
                        top.children.push(n);
                    }
                }
            }
            Ok(Event::Text(t)) => stack.last_mut().unwrap().text.push_str(&t.xml10_content()),
            Ok(Event::CData(t)) => stack.last_mut().unwrap().text.push_str(&t),
            Ok(Event::GeneralRef(r)) => {
                let top = stack.last_mut().unwrap();
                match r.resolve_char_ref() {
                    Ok(Some(c)) => top.text.push(c),
                    _ => match &*r {
                        "amp" => top.text.push('&'),
                        "lt" => top.text.push('<'),
                        "gt" => top.text.push('>'),
                        "quot" => top.text.push('"'),
                        "apos" => top.text.push('\''),
                        _ => {}
                    },
                }
            }
            Ok(_) => {}
        }
    }
    while stack.len() > 1 {
        let n = stack.pop().unwrap();
        stack.last_mut().unwrap().children.push(n);
    }
    stack.pop().ok_or_else(|| "empty".to_string())
}

// ------------------------------------------------------------------ MathML -> Expr

fn mathml_to_expr(n: &Node) -> Result<Expr, String> {
    match n.name.as_str() {
        "math" => {
            let c = n.children.first().ok_or_else(|| tr!("empty MathML", "MathML vide", "MathML vacío"))?;
            mathml_to_expr(c)
        }
        "cn" => {
            let t = n.text.trim();
            let ty = n.attr("type").unwrap_or("real");
            let v = match ty {
                "e-notation" => t.replace('\u{1}', "e").replace(char::is_whitespace, "").parse::<f64>().ok(),
                "rational" => {
                    let mut p = t.split('\u{1}').map(|x| x.trim().parse::<f64>());
                    match (p.next(), p.next()) {
                        (Some(Ok(a)), Some(Ok(b))) => Some(a / b),
                        _ => None,
                    }
                }
                _ => t.parse::<f64>().ok(),
            };
            v.map(Expr::Num).ok_or_else(|| tr!("bad number '{}'", "nombre invalide « {} »", "número inválido '{}'", t))
        }
        "ci" => Ok(Expr::Var(n.text.trim().to_string())),
        "csymbol" => match n.attr("definitionURL") {
            Some(u) if u.ends_with("/time") => Ok(Expr::Var("time".into())),
            _ => Ok(Expr::Var(n.text.trim().to_string())),
        },
        "pi" => Ok(Expr::Num(std::f64::consts::PI)),
        "exponentiale" => Ok(Expr::Num(std::f64::consts::E)),
        "true" => Ok(Expr::Num(1.0)),
        "false" => Ok(Expr::Num(0.0)),
        "apply" => {
            let op = n.children.first().ok_or_else(|| tr!("empty <apply>", "<apply> vide", "<apply> vacío"))?;
            let args: Vec<&Node> = n.children[1..].iter().filter(|c| c.name != "logbase" && c.name != "degree").collect();
            let conv = |v: &[&Node]| -> Result<Vec<Expr>, String> { v.iter().map(|c| mathml_to_expr(c)).collect() };
            let fold = |o: char, a: Vec<Expr>, unit: f64| -> Expr {
                let mut it = a.into_iter();
                match it.next() {
                    None => Expr::Num(unit),
                    Some(f) => it.fold(f, |l, r| Expr::Bin(o, Box::new(l), Box::new(r))),
                }
            };
            let bad = || tr!("unsupported MathML operator '{}'", "opérateur MathML non géré « {} »", "operador MathML no soportado '{}'", op.name);
            match op.name.as_str() {
                "plus" => Ok(fold('+', conv(&args)?, 0.0)),
                "times" => Ok(fold('*', conv(&args)?, 1.0)),
                "minus" => {
                    let mut a = conv(&args)?;
                    match a.len() {
                        1 => Ok(Expr::Neg(Box::new(a.remove(0)))),
                        2 => Ok(fold('-', a, 0.0)),
                        _ => Err(bad()),
                    }
                }
                "divide" | "power" => {
                    let a = conv(&args)?;
                    if a.len() != 2 {
                        return Err(bad());
                    }
                    Ok(fold(if op.name == "divide" { '/' } else { '^' }, a, 0.0))
                }
                "exp" | "ln" | "abs" | "floor" | "sin" | "cos" | "tan" => {
                    let a = conv(&args)?;
                    if a.len() != 1 {
                        return Err(bad());
                    }
                    Ok(Expr::Call(op.name.clone(), a))
                }
                "ceiling" => Ok(Expr::Call("ceil".into(), conv(&args)?)),
                "min" | "max" => Ok(Expr::Call(op.name.clone(), conv(&args)?)),
                "log" => {
                    let base = n.child("logbase").and_then(|b| b.children.first()).map(mathml_to_expr).transpose()?;
                    let a = conv(&args)?;
                    if a.len() != 1 {
                        return Err(bad());
                    }
                    match base {
                        None | Some(Expr::Num(10.0)) => Ok(Expr::Call("log10".into(), a)),
                        Some(b) => Ok(Expr::Bin('/', Box::new(Expr::Call("ln".into(), a)), Box::new(Expr::Call("ln".into(), vec![b])))),
                    }
                }
                "root" => {
                    let deg = n.child("degree").and_then(|b| b.children.first()).map(mathml_to_expr).transpose()?;
                    let a = conv(&args)?;
                    if a.len() != 1 {
                        return Err(bad());
                    }
                    match deg {
                        None | Some(Expr::Num(2.0)) => Ok(Expr::Call("sqrt".into(), a)),
                        Some(d) => Ok(Expr::Bin('^', Box::new(a.into_iter().next().unwrap()), Box::new(Expr::Bin('/', Box::new(Expr::Num(1.0)), Box::new(d))))),
                    }
                }
                _ => Err(bad()),
            }
        }
        other => Err(tr!("unsupported MathML element '{}'", "élément MathML non géré « {} »", "elemento MathML no soportado '{}'", other)),
    }
}

// ------------------------------------------------------------------ Expr -> MathML

fn esc(s: &str) -> String {
    s.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;").replace('"', "&quot;")
}

fn expr_to_mathml(e: &Expr, out: &mut String) {
    match e {
        Expr::Num(x) => out.push_str(&format!("<cn> {} </cn>", x)),
        Expr::Var(v) if v == "time" => out.push_str("<csymbol encoding=\"text\" definitionURL=\"http://www.sbml.org/sbml/symbols/time\"> time </csymbol>"),
        Expr::Var(v) => out.push_str(&format!("<ci> {} </ci>", esc(v))),
        Expr::Neg(a) => {
            out.push_str("<apply><minus/>");
            expr_to_mathml(a, out);
            out.push_str("</apply>");
        }
        Expr::Bin(o, a, b) => {
            let t = match o {
                '+' => "plus",
                '-' => "minus",
                '*' => "times",
                '/' => "divide",
                _ => "power",
            };
            out.push_str(&format!("<apply><{}/>", t));
            expr_to_mathml(a, out);
            expr_to_mathml(b, out);
            out.push_str("</apply>");
        }
        Expr::Call(n, a) => {
            out.push('<');
            out.push_str("apply>");
            match n.as_str() {
                "log10" => out.push_str("<log/><logbase><cn> 10 </cn></logbase>"),
                "sqrt" => out.push_str("<root/>"),
                "pow" => out.push_str("<power/>"),
                "ceil" => out.push_str("<ceiling/>"),
                o => out.push_str(&format!("<{}/>", o)),
            }
            for x in a {
                expr_to_mathml(x, out);
            }
            out.push_str("</apply>");
        }
    }
}

// ------------------------------------------------------------------ import

pub fn parse_sbml(src: &str) -> Result<ReactionNetwork, NetError> {
    parse_sbml_lang(src, Lang::default())
}

pub fn parse_sbml_lang(src: &str, lang: Lang) -> Result<ReactionNetwork, NetError> {
    with_lang(lang, || parse_sbml_inner(src))
}

fn num(n: &Node, k: &str) -> Option<f64> {
    n.attr(k).and_then(|v| v.trim().parse::<f64>().ok())
}
fn flag(n: &Node, k: &str, default: bool) -> bool {
    match n.attr(k) {
        Some("true") | Some("1") => true,
        Some("false") | Some("0") => false,
        _ => default,
    }
}

fn parse_sbml_inner(src: &str) -> Result<ReactionNetwork, NetError> {
    let root = parse_dom(src).map_err(|e| NetError::new(0, tr!("XML error: {}", "erreur XML : {}", "error XML: {}", e)))?;
    let sbml = root.child("sbml").ok_or_else(|| NetError::new(0, tr!("no <sbml> element", "pas d'élément <sbml>", "no hay elemento <sbml>")))?;
    let model = sbml.child("model").ok_or_else(|| NetError::new(0, tr!("no <model> element", "pas d'élément <model>", "no hay elemento <model>")))?;
    let mut net = ReactionNetwork { name: model.attr("name").or(model.attr("id")).unwrap_or("").to_string(), ..Default::default() };
    if let Some(l) = model.child("listOfCompartments") {
        for c in l.kids("compartment") {
            if let Some(id) = c.attr("id") {
                net.compartments.push(Compartment { id: id.to_string(), size: num(c, "size").or(num(c, "volume")).unwrap_or(1.0) });
            }
        }
    }
    if let Some(l) = model.child("listOfSpecies") {
        for s in l.kids("species") {
            let Some(id) = s.attr("id") else { continue };
            let comp = s.attr("compartment").unwrap_or(DEFAULT_COMPARTMENT).to_string();
            if !net.compartments.iter().any(|c| c.id == comp) {
                net.compartments.push(Compartment { id: comp.clone(), size: 1.0 });
            }
            let size = net.compartment_size(&comp);
            let conc = num(s, "initialConcentration").or_else(|| num(s, "initialAmount").map(|a| if size != 0.0 { a / size } else { a })).unwrap_or(0.0);
            let smiles = s
                .child("annotation")
                .and_then(|a| a.child("smiles"))
                .map(|n| n.text.trim().to_string())
                .filter(|t| !t.is_empty());
            net.species.push(SpeciesDef {
                id: id.to_string(),
                name: s.attr("name").unwrap_or("").to_string(),
                compartment: comp,
                initial_concentration: conc,
                boundary: flag(s, "boundaryCondition", false) || flag(s, "constant", false),
                smiles,
            });
        }
    }
    if let Some(l) = model.child("listOfParameters") {
        for p in l.kids("parameter") {
            if let Some(id) = p.attr("id") {
                net.parameters.push(Param { id: id.to_string(), value: num(p, "value").unwrap_or(0.0) });
            }
        }
    }
    if let Some(l) = model.child("listOfReactions") {
        for (k, r) in l.kids("reaction").enumerate() {
            let id = r.attr("id").map(str::to_string).unwrap_or_else(|| format!("_J{}", k));
            let refs = |tag: &str, item: &str| -> Result<Vec<(String, f64)>, NetError> {
                let mut v: Vec<(String, f64)> = vec![];
                if let Some(l) = r.child(tag) {
                    for sr in l.kids(item) {
                        let sp = sr.attr("species").ok_or_else(|| NetError::new(0, tr!("reaction '{}': speciesReference without species", "réaction « {} » : speciesReference sans species", "reacción '{}': speciesReference sin species", id)))?;
                        let st = num(sr, "stoichiometry").unwrap_or(1.0);
                        if let Some(e) = v.iter_mut().find(|e| e.0 == sp) {
                            e.1 += st;
                        } else {
                            v.push((sp.to_string(), st));
                        }
                    }
                }
                Ok(v)
            };
            let reactants = refs("listOfReactants", "speciesReference")?;
            let products = refs("listOfProducts", "speciesReference")?;
            let mut modifiers = vec![];
            if let Some(l) = r.child("listOfModifiers") {
                for m in l.kids("modifierSpeciesReference") {
                    if let Some(s) = m.attr("species") {
                        modifiers.push(s.to_string());
                    }
                }
            }
            let kl = r.child("kineticLaw").ok_or_else(|| NetError::new(0, tr!("reaction '{}' has no kineticLaw", "la réaction « {} » n'a pas de kineticLaw", "la reacción '{}' no tiene kineticLaw", id)))?;
            let math = kl.child("math").ok_or_else(|| NetError::new(0, tr!("reaction '{}': kineticLaw without math", "réaction « {} » : kineticLaw sans math", "reacción '{}': kineticLaw sin math", id)))?;
            let mut rename = HashMap::new();
            for lst in ["listOfLocalParameters", "listOfParameters"] {
                if let Some(l) = kl.child(lst) {
                    for p in l.children.iter().filter(|c| c.name == "localParameter" || c.name == "parameter") {
                        if let Some(pid) = p.attr("id") {
                            let new = format!("{}_{}", id, pid);
                            rename.insert(pid.to_string(), new.clone());
                            net.parameters.push(Param { id: new, value: num(p, "value").unwrap_or(0.0) });
                        }
                    }
                }
            }
            let rate = mathml_to_expr(math).map_err(|e| NetError::new(0, tr!("reaction '{}': {}", "réaction « {} » : {}", "reacción '{}': {}", id, e)))?.rename(&rename);
            net.reactions.push(ReactionDef {
                id,
                name: r.attr("name").unwrap_or("").to_string(),
                reactants,
                products,
                modifiers,
                reversible: flag(r, "reversible", true),
                rate,
            });
        }
    }
    net.validate().map_err(|e| NetError::new(0, e))?;
    Ok(net)
}

// ------------------------------------------------------------------ export

fn sid(s: &str) -> String {
    let mut o: String = s.chars().map(|c| if c.is_ascii_alphanumeric() || c == '_' { c } else { '_' }).collect();
    if o.is_empty() || o.chars().next().unwrap().is_ascii_digit() {
        o.insert(0, '_');
    }
    o
}

/// Export as SBML Level 3 Version 2.
pub fn write_sbml(net: &ReactionNetwork) -> String {
    let mut s = String::new();
    s.push_str("<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n");
    s.push_str(&format!(
        "<sbml xmlns=\"http://www.sbml.org/sbml/level3/version2/core\" xmlns:structura=\"{}\" level=\"3\" version=\"2\">\n",
        STRUCTURA_NS
    ));
    let mid = if net.name.is_empty() { "network".to_string() } else { sid(&net.name) };
    s.push_str(&format!("  <model id=\"{}\" name=\"{}\">\n", esc(&mid), esc(&net.name)));
    s.push_str("    <listOfCompartments>\n");
    for c in &net.compartments {
        s.push_str(&format!("      <compartment id=\"{}\" spatialDimensions=\"3\" size=\"{}\" constant=\"true\"/>\n", esc(&c.id), c.size));
    }
    s.push_str("    </listOfCompartments>\n    <listOfSpecies>\n");
    for sp in &net.species {
        let name = if sp.name.is_empty() { String::new() } else { format!(" name=\"{}\"", esc(&sp.name)) };
        s.push_str(&format!(
            "      <species id=\"{}\"{} compartment=\"{}\" initialConcentration=\"{}\" hasOnlySubstanceUnits=\"false\" boundaryCondition=\"{}\" constant=\"{}\"",
            esc(&sp.id), name, esc(&sp.compartment), sp.initial_concentration, sp.boundary, sp.boundary
        ));
        match &sp.smiles {
            Some(sm) => s.push_str(&format!(">\n        <annotation><structura:smiles>{}</structura:smiles></annotation>\n      </species>\n", esc(sm))),
            None => s.push_str("/>\n"),
        }
    }
    s.push_str("    </listOfSpecies>\n");
    if !net.parameters.is_empty() {
        s.push_str("    <listOfParameters>\n");
        for p in &net.parameters {
            s.push_str(&format!("      <parameter id=\"{}\" value=\"{}\" constant=\"true\"/>\n", esc(&p.id), p.value));
        }
        s.push_str("    </listOfParameters>\n");
    }
    if !net.reactions.is_empty() {
        s.push_str("    <listOfReactions>\n");
        for r in &net.reactions {
            let name = if r.name.is_empty() { String::new() } else { format!(" name=\"{}\"", esc(&r.name)) };
            s.push_str(&format!("      <reaction id=\"{}\"{} reversible=\"{}\" fast=\"false\">\n", esc(&r.id), name, r.reversible));
            for (tag, v) in [("listOfReactants", &r.reactants), ("listOfProducts", &r.products)] {
                if v.is_empty() {
                    continue;
                }
                s.push_str(&format!("        <{}>\n", tag));
                for (sp, n) in v.iter() {
                    s.push_str(&format!("          <speciesReference species=\"{}\" stoichiometry=\"{}\" constant=\"true\"/>\n", esc(sp), n));
                }
                s.push_str(&format!("        </{}>\n", tag));
            }
            if !r.modifiers.is_empty() {
                s.push_str("        <listOfModifiers>\n");
                for m in &r.modifiers {
                    s.push_str(&format!("          <modifierSpeciesReference species=\"{}\"/>\n", esc(m)));
                }
                s.push_str("        </listOfModifiers>\n");
            }
            let mut m = String::new();
            expr_to_mathml(&r.rate, &mut m);
            s.push_str(&format!("        <kineticLaw>\n          <math xmlns=\"http://www.w3.org/1998/Math/MathML\">{}</math>\n        </kineticLaw>\n      </reaction>\n", m));
        }
        s.push_str("    </listOfReactions>\n");
    }
    s.push_str("  </model>\n</sbml>\n");
    s
}
