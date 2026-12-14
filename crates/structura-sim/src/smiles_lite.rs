//! A tiny self-contained SMILES reader (organic subset, brackets, rings, branches,
//! aromatic lowercase atoms). It exists so the simulation crate can define its
//! molecule templates (ATP, glucose-6-phosphate, ...) even when the full parser of
//! `structura-core` is unavailable. Stereochemistry is ignored.

use structura_core::{Atom, BondOrder, Molecule};

fn z_of(sym: &str) -> Option<u8> {
    const T: &[(&str, u8)] = &[
        ("H", 1), ("Li", 3), ("B", 5), ("C", 6), ("N", 7), ("O", 8), ("F", 9), ("Na", 11),
        ("Mg", 12), ("Al", 13), ("Si", 14), ("P", 15), ("S", 16), ("Cl", 17), ("K", 19),
        ("Ca", 20), ("Mn", 25), ("Fe", 26), ("Co", 27), ("Cu", 29), ("Zn", 30), ("Se", 34),
        ("Br", 35), ("I", 53),
    ];
    T.iter().find(|(s, _)| *s == sym).map(|(_, z)| *z)
}

/// Parse a SMILES string. Returns an error message on malformed input.
pub fn parse(s: &str) -> Result<Molecule, String> {
    let ch: Vec<char> = s.chars().collect();
    let mut m = Molecule::new("");
    let mut i = 0;
    let mut prev: Option<usize> = None;
    let mut stack: Vec<Option<usize>> = vec![];
    let mut pending: Option<BondOrder> = None;
    let mut rings: std::collections::HashMap<u32, (usize, Option<BondOrder>)> = Default::default();
    while i < ch.len() {
        let c = ch[i];
        match c {
            '(' => stack.push(prev),
            ')' => prev = stack.pop().ok_or("unbalanced )")?,
            '.' => prev = None,
            '-' | '/' | '\\' => pending = Some(BondOrder::Single),
            '=' => pending = Some(BondOrder::Double),
            '#' => pending = Some(BondOrder::Triple),
            ':' => pending = Some(BondOrder::Aromatic),
            '0'..='9' | '%' => {
                let n = if c == '%' {
                    let d: String = ch[i + 1..(i + 3).min(ch.len())].iter().collect();
                    i += 2;
                    d.parse::<u32>().map_err(|_| "bad ring number")?
                } else {
                    c.to_digit(10).unwrap()
                };
                let cur = prev.ok_or("ring closure without atom")?;
                if let Some((other, ob)) = rings.remove(&n) {
                    let ord = pending.take().or(ob).unwrap_or_else(|| {
                        if m.atoms[cur].aromatic && m.atoms[other].aromatic {
                            BondOrder::Aromatic
                        } else {
                            BondOrder::Single
                        }
                    });
                    m.add_bond(other, cur, ord);
                } else {
                    rings.insert(n, (cur, pending.take()));
                }
            }
            '[' => {
                let end = ch[i..].iter().position(|&x| x == ']').ok_or("missing ]")? + i;
                let body: Vec<char> = ch[i + 1..end].to_vec();
                let mut j = 0;
                let mut iso = String::new();
                while j < body.len() && body[j].is_ascii_digit() {
                    iso.push(body[j]);
                    j += 1;
                }
                // element symbol
                let mut sym = String::new();
                if j < body.len() && body[j] == '*' {
                    sym.push('*');
                    j += 1;
                } else {
                    sym.push(*body.get(j).ok_or("empty bracket")?);
                    j += 1;
                    if j < body.len() && body[j].is_ascii_lowercase() {
                        let two: String = [sym.chars().next().unwrap(), body[j]].iter().collect();
                        let cap: String = two[..1].to_uppercase() + &two[1..];
                        if z_of(&cap).is_some() {
                            sym = two;
                            j += 1;
                        }
                    }
                }
                let aromatic = sym.chars().next().unwrap().is_lowercase();
                let z = if sym == "*" {
                    0
                } else {
                    let cap = sym[..1].to_uppercase() + &sym[1..];
                    z_of(&cap).ok_or_else(|| format!("unknown element {sym}"))?
                };
                let mut atom = Atom::new(z);
                atom.aromatic = aromatic;
                if !iso.is_empty() {
                    atom.isotope = iso.parse().ok();
                }
                let mut h = 0u8;
                let mut charge = 0i8;
                while j < body.len() {
                    match body[j] {
                        '@' => {}
                        'H' => {
                            h = 1;
                            if j + 1 < body.len() && body[j + 1].is_ascii_digit() {
                                h = body[j + 1].to_digit(10).unwrap() as u8;
                                j += 1;
                            }
                        }
                        '+' | '-' => {
                            let sgn = if body[j] == '+' { 1 } else { -1 };
                            let mut mag = 1;
                            if j + 1 < body.len() && body[j + 1].is_ascii_digit() {
                                mag = body[j + 1].to_digit(10).unwrap() as i8;
                                j += 1;
                            } else {
                                while j + 1 < body.len() && body[j + 1] == body[j] {
                                    mag += 1;
                                    j += 1;
                                }
                            }
                            charge = sgn * mag;
                        }
                        ':' => break,
                        _ => {}
                    }
                    j += 1;
                }
                atom.charge = charge;
                atom.explicit_h = Some(h);
                let id = m.add_atom(atom);
                connect(&mut m, prev, id, pending.take());
                prev = Some(id);
                i = end;
            }
            _ => {
                // organic subset
                let two: String = ch[i..(i + 2).min(ch.len())].iter().collect();
                let (sym, adv) = if two == "Cl" || two == "Br" { (two, 2) } else { (c.to_string(), 1) };
                let aromatic = sym.chars().next().unwrap().is_lowercase();
                let z = if sym == "*" {
                    0
                } else {
                    let cap = sym[..1].to_uppercase() + &sym[1..];
                    z_of(&cap).ok_or_else(|| format!("unexpected character {c}"))?
                };
                let mut atom = Atom::new(z);
                atom.aromatic = aromatic;
                let id = m.add_atom(atom);
                connect(&mut m, prev, id, pending.take());
                prev = Some(id);
                i += adv - 1;
            }
        }
        i += 1;
    }
    if !stack.is_empty() || !rings.is_empty() {
        return Err("unclosed branch or ring".into());
    }
    // aromatic N/P with three connections carry no hydrogen (e.g. N9 of adenine)
    for i in 0..m.atoms.len() {
        if m.atoms[i].aromatic && matches!(m.atoms[i].z, 7 | 15) && m.atoms[i].explicit_h.is_none() && m.degree(i) >= 3 {
            m.atoms[i].explicit_h = Some(0);
        }
    }
    Ok(m)
}

fn connect(m: &mut Molecule, prev: Option<usize>, id: usize, ord: Option<BondOrder>) {
    if let Some(p) = prev {
        let o = ord.unwrap_or_else(|| {
            if m.atoms[p].aromatic && m.atoms[id].aromatic {
                BondOrder::Aromatic
            } else {
                BondOrder::Single
            }
        });
        m.add_bond(p, id, o);
    }
}

/// Parse with the core parser first (when available), falling back to the lite parser.
pub fn parse_any(s: &str) -> Option<Molecule> {
    structura_core::io::smiles::parse_smiles(s).ok().or_else(|| parse(s).ok())
}

/// Like [`parse_any`], also sets the molecule name.
pub fn named(s: &str, name: &str) -> Option<Molecule> {
    parse_any(s).map(|mut m| {
        m.name = name.to_string();
        m
    })
}
