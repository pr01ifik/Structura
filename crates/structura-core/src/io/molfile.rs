//! MDL Molfile V2000/V3000 and SDF.
use super::smiles::kekulize;
use super::FormatError;
use crate::elements::{by_symbol, element};
use crate::molecule::{Atom, Bond, BondOrder, BondStereo, Molecule};
use std::collections::HashMap;

fn perr<T>(pos: usize, msg: impl Into<String>) -> Result<T, FormatError> {
    Err(FormatError::Parse {
        pos,
        msg: msg.into(),
    })
}

fn field(line: &str, a: usize, b: usize) -> Option<&str> {
    let e = b.min(line.len());
    if a >= e {
        return None;
    }
    line.get(a..e).map(str::trim)
}

fn num<T: std::str::FromStr>(s: Option<&str>) -> Option<T> {
    s.and_then(|x| x.parse().ok())
}

/// Resolve an atom symbol; returns (z, label, isotope).
pub(super) fn symbol_to_atom(sym: &str) -> Option<(u8, Option<String>, Option<u16>)> {
    match sym {
        "D" => return Some((1, None, Some(2))),
        "T" => return Some((1, None, Some(3))),
        "*" | "R" | "R#" | "A" | "Q" | "X" | "L" | "LP" | "AH" | "QH" | "XH" | "M" | "MH" => {
            return Some((0, Some(sym.to_string()), None))
        }
        _ => {}
    }
    if let Some(e) = by_symbol(sym) {
        return Some((e.z, None, None));
    }
    // R1, R2, ... Rn style labels
    if sym.len() > 1 && sym.starts_with('R') && sym[1..].chars().all(|c| c.is_ascii_digit()) {
        return Some((0, Some(sym.to_string()), None));
    }
    None
}

fn charge_from_code(c: i32) -> i8 {
    match c {
        1 => 3,
        2 => 2,
        3 => 1,
        5 => -1,
        6 => -2,
        7 => -3,
        _ => 0,
    }
}

fn bond_type(t: i32) -> BondOrder {
    match t {
        2 => BondOrder::Double,
        3 => BondOrder::Triple,
        4 | 6 | 7 => BondOrder::Aromatic,
        _ => BondOrder::Single,
    }
}

fn finish(mut m: Molecule) -> Molecule {
    if m.bonds.iter().any(|b| b.order == BondOrder::Aromatic) {
        kekulize(&mut m);
    }
    crate::rings::perceive_aromaticity(&mut m);
    m
}

/// Parse a single molfile (V2000 or V3000). Parsing stops at `M  END`.
pub fn parse_molfile(s: &str) -> Result<Molecule, FormatError> {
    let lines: Vec<&str> = s.lines().collect();
    // locate counts line (normally index 3)
    let mut ci = None;
    for (i, l) in lines.iter().enumerate().take(8) {
        if l.contains("V2000") || l.contains("V3000") {
            ci = Some(i);
            break;
        }
    }
    let ci = match ci {
        Some(i) => i,
        None => {
            if lines.len() > 3 {
                3
            } else {
                return perr(0, "molfile: missing counts line");
            }
        }
    };
    let name = if ci >= 3 { lines[ci - 3].trim() } else { "" };
    let counts = lines[ci];
    if counts.contains("V3000") {
        return parse_v3000(&lines, ci + 1, name);
    }
    let (na, nb): (usize, usize) = match (num(field(counts, 0, 3)), num(field(counts, 3, 6))) {
        (Some(a), Some(b)) => (a, b),
        _ => {
            let mut it = counts.split_whitespace();
            match (it.next().and_then(|x| x.parse().ok()), it.next().and_then(|x| x.parse().ok())) {
                (Some(a), Some(b)) => (a, b),
                _ => return perr(ci, "molfile: invalid counts line"),
            }
        }
    };
    if lines.len() < ci + 1 + na + nb {
        return perr(lines.len(), "molfile: truncated atom/bond block");
    }
    let mut m = Molecule::new(name);
    for k in 0..na {
        let ln = ci + 1 + k;
        let l = lines[ln];
        let (x, y, z, sym, rest): (f64, f64, f64, String, &str);
        if let (Some(xx), Some(yy), Some(zz), Some(ss)) = (
            num::<f64>(field(l, 0, 10)),
            num::<f64>(field(l, 10, 20)),
            num::<f64>(field(l, 20, 30)),
            field(l, 31, 34).filter(|s| !s.is_empty()),
        ) {
            x = xx;
            y = yy;
            z = zz;
            sym = ss.to_string();
            rest = l.get(34..).unwrap_or("");
        } else {
            let t: Vec<&str> = l.split_whitespace().collect();
            if t.len() < 4 {
                return perr(ln, "molfile: invalid atom line");
            }
            match (t[0].parse(), t[1].parse(), t[2].parse()) {
                (Ok(a), Ok(b), Ok(c)) => {
                    x = a;
                    y = b;
                    z = c;
                }
                _ => return perr(ln, "molfile: invalid atom coordinates"),
            }
            sym = t[3].to_string();
            rest = "";
        }
        let Some((zn, label, iso)) = symbol_to_atom(&sym) else {
            return perr(ln, format!("molfile: unknown element '{}'", sym));
        };
        let mut a = Atom::new(zn);
        a.pos = crate::molecule::Vec2::new(x, y);
        if z != 0.0 {
            a.pos3 = Some([x, y, z]);
        }
        a.label = label;
        a.isotope = iso;
        // rest: dd ccc sss hhh bbb vvv ... (2-char mass diff, 3-char charge code)
        if let Some(code) = num::<i32>(field(rest, 2, 5)) {
            a.charge = charge_from_code(code);
        } else {
            let t: Vec<&str> = rest.split_whitespace().collect();
            if let Some(code) = t.get(1).and_then(|x| x.parse::<i32>().ok()) {
                a.charge = charge_from_code(code);
            }
        }
        let dd = num::<i32>(field(rest, 0, 2)).unwrap_or(0);
        if dd != 0 && zn != 0 {
            let iso = element(zn).mass.round() as i32 + dd;
            if iso > 0 {
                a.isotope = Some(iso as u16);
            }
        }
        m.atoms.push(a);
    }
    for k in 0..nb {
        let ln = ci + 1 + na + k;
        let l = lines[ln];
        let (a, b, t, st) = match (
            num::<usize>(field(l, 0, 3)),
            num::<usize>(field(l, 3, 6)),
            num::<i32>(field(l, 6, 9)),
        ) {
            (Some(a), Some(b), Some(t)) => (a, b, t, num::<i32>(field(l, 9, 12)).unwrap_or(0)),
            _ => {
                let t: Vec<i32> = l.split_whitespace().filter_map(|x| x.parse().ok()).collect();
                if t.len() < 3 {
                    return perr(ln, "molfile: invalid bond line");
                }
                (t[0] as usize, t[1] as usize, t[2], t.get(3).copied().unwrap_or(0))
            }
        };
        if a == 0 || b == 0 || a > na || b > na || a == b {
            return perr(ln, "molfile: bond references an invalid atom");
        }
        let stereo = match st {
            1 => BondStereo::Up,
            6 => BondStereo::Down,
            4 => BondStereo::Either,
            _ => BondStereo::None,
        };
        m.bonds.push(Bond {
            a: a - 1,
            b: b - 1,
            order: bond_type(t),
            stereo,
        });
    }
    // properties
    let mut i = ci + 1 + na + nb;
    let mut chg_seen = false;
    while i < lines.len() {
        let l = lines[i];
        if l.starts_with("M  END") {
            break;
        }
        if l.starts_with("A  ") {
            if let (Some(id), Some(alias)) = (num::<usize>(field(l, 3, 6)), lines.get(i + 1)) {
                if id >= 1 && id <= na {
                    m.atoms[id - 1].label = Some(alias.trim().to_string());
                }
            }
            i += 2;
            continue;
        }
        if l.starts_with("M  CHG") || l.starts_with("M  ISO") || l.starts_with("M  RAD") {
            let kind = &l[3..6];
            let t: Vec<&str> = l[6..].split_whitespace().collect();
            let n: usize = t.first().and_then(|x| x.parse().ok()).unwrap_or(0);
            if kind == "CHG" && !chg_seen {
                chg_seen = true;
                for a in &mut m.atoms {
                    a.charge = 0;
                }
            }
            for p in 0..n {
                let (Some(ai), Some(vi)) = (t.get(1 + 2 * p), t.get(2 + 2 * p)) else {
                    break;
                };
                let (Ok(ai), Ok(vi)) = (ai.parse::<usize>(), vi.parse::<i32>()) else {
                    continue;
                };
                if ai == 0 || ai > na {
                    continue;
                }
                let a = &mut m.atoms[ai - 1];
                match kind {
                    "CHG" => a.charge = vi.clamp(-100, 100) as i8,
                    "ISO" => a.isotope = if vi > 0 { Some(vi as u16) } else { None },
                    _ => {
                        a.radical = match vi {
                            1 => 2,
                            2 => 1,
                            3 => 2,
                            _ => 0,
                        }
                    }
                }
            }
        }
        i += 1;
    }
    Ok(finish(m))
}

fn parse_v3000(lines: &[&str], start: usize, name: &str) -> Result<Molecule, FormatError> {
    // join continuation lines
    let mut recs: Vec<(usize, String)> = Vec::new();
    let mut acc = String::new();
    let mut acc_line = 0;
    for (i, l) in lines.iter().enumerate().skip(start) {
        let Some(body) = l.strip_prefix("M  V30 ") else {
            if l.starts_with("M  END") {
                break;
            }
            continue;
        };
        if acc.is_empty() {
            acc_line = i;
        }
        let body = body.trim_end();
        if let Some(b) = body.strip_suffix('-') {
            acc.push_str(b);
            continue;
        }
        acc.push_str(body);
        recs.push((acc_line, std::mem::take(&mut acc)));
    }
    let mut m = Molecule::new(name);
    let mut ids: HashMap<usize, usize> = HashMap::new();
    #[derive(PartialEq)]
    enum S {
        None,
        Atom,
        Bond,
        Other,
    }
    let mut state = S::None;
    for (ln, r) in recs {
        let t: Vec<&str> = r.split_whitespace().collect();
        if t.is_empty() {
            continue;
        }
        if t[0] == "BEGIN" {
            state = match t.get(1) {
                Some(&"ATOM") => S::Atom,
                Some(&"BOND") => S::Bond,
                Some(&"CTAB") => S::None,
                _ => S::Other,
            };
            continue;
        }
        if t[0] == "END" {
            state = S::None;
            continue;
        }
        match state {
            S::Atom => {
                if t.len() < 6 {
                    return perr(ln, "molfile V3000: invalid atom line");
                }
                let id: usize = t[0].parse().map_err(|_| FormatError::Parse { pos: ln, msg: "V3000: bad atom index".into() })?;
                let sym = t[1].trim_matches(|c| c == '[' || c == ']');
                let sym = sym.split(',').next().unwrap_or(sym);
                let Some((zn, label, iso)) = symbol_to_atom(sym) else {
                    return perr(ln, format!("molfile V3000: unknown element '{}'", sym));
                };
                let mut a = Atom::new(zn);
                let xyz: Vec<f64> = (2..5).map(|k| t[k].parse().unwrap_or(0.0)).collect();
                a.pos = crate::molecule::Vec2::new(xyz[0], xyz[1]);
                if xyz[2] != 0.0 {
                    a.pos3 = Some([xyz[0], xyz[1], xyz[2]]);
                }
                a.label = label;
                a.isotope = iso;
                a.map = t[5].parse().unwrap_or(0);
                for kv in &t[6..] {
                    if let Some((k, v)) = kv.split_once('=') {
                        match k {
                            "CHG" => a.charge = v.parse::<i32>().unwrap_or(0).clamp(-100, 100) as i8,
                            "MASS" => {
                                if let Ok(x) = v.parse::<f64>() {
                                    a.isotope = Some(x.round() as u16)
                                }
                            }
                            "RAD" => {
                                a.radical = match v {
                                    "1" => 2,
                                    "2" => 1,
                                    "3" => 2,
                                    _ => 0,
                                }
                            }
                            _ => {}
                        }
                    }
                }
                ids.insert(id, m.atoms.len());
                m.atoms.push(a);
            }
            S::Bond => {
                if t.len() < 4 {
                    return perr(ln, "molfile V3000: invalid bond line");
                }
                let ty: i32 = t[1].parse().unwrap_or(1);
                let look = |x: &str| x.parse::<usize>().ok().and_then(|k| ids.get(&k).copied());
                let (Some(a), Some(b)) = (look(t[2]), look(t[3])) else {
                    return perr(ln, "molfile V3000: bond references an unknown atom");
                };
                if a == b {
                    return perr(ln, "molfile V3000: bond to itself");
                }
                let mut stereo = BondStereo::None;
                for kv in &t[4..] {
                    if let Some(("CFG", v)) = kv.split_once('=') {
                        stereo = match v {
                            "1" => BondStereo::Up,
                            "3" => BondStereo::Down,
                            "2" => BondStereo::Either,
                            _ => BondStereo::None,
                        };
                    }
                }
                m.bonds.push(Bond {
                    a,
                    b,
                    order: bond_type(ty),
                    stereo,
                });
            }
            _ => {}
        }
    }
    Ok(finish(m))
}

/// Parse an SDF: records separated by `$$$$`. The molecule name is the first header line;
/// data fields are ignored.
pub fn parse_sdf(s: &str) -> Result<Vec<Molecule>, FormatError> {
    let mut out = Vec::new();
    let mut cur: Vec<&str> = Vec::new();
    let flush = |cur: &mut Vec<&str>, out: &mut Vec<Molecule>| -> Result<(), FormatError> {
        if cur.iter().any(|l| !l.trim().is_empty()) {
            let text = cur.join("\n");
            out.push(parse_molfile(&text)?);
        }
        cur.clear();
        Ok(())
    };
    for l in s.lines() {
        if l.trim_end().starts_with("$$$$") {
            flush(&mut cur, &mut out)?;
        } else {
            cur.push(l);
        }
    }
    flush(&mut cur, &mut out)?;
    Ok(out)
}

fn charge_code(c: i8) -> i32 {
    match c {
        3 => 1,
        2 => 2,
        1 => 3,
        -1 => 5,
        -2 => 6,
        -3 => 7,
        _ => 0,
    }
}

fn mol_symbol(a: &Atom) -> String {
    if a.z == 0 {
        match a.label.as_deref() {
            Some(l) if !l.is_empty() && l.len() <= 3 => l.to_string(),
            _ => "R".to_string(),
        }
    } else {
        element(a.z).symbol.to_string()
    }
}

/// Write a V2000 molfile (V3000 when there are more than 999 atoms or bonds).
pub fn write_molfile(m: &Molecule) -> String {
    let mut s = String::new();
    s.push_str(m.name.lines().next().unwrap_or("").trim());
    s.push('\n');
    s.push_str("  Structura          2D\n\n");
    if m.atoms.len() > 999 || m.bonds.len() > 999 {
        return write_v3000(m, s);
    }
    s.push_str(&format!("{:>3}{:>3}  0  0  0  0  0  0  0  0999 V2000\n", m.atoms.len(), m.bonds.len()));
    for a in &m.atoms {
        s.push_str(&format!(
            "{:>10.4}{:>10.4}{:>10.4} {:<3} 0{:>3}  0  0  0  0  0  0  0  0  0\n",
            a.pos.x,
            a.pos.y,
            a.pos3.map_or(0.0, |p| p[2]),
            mol_symbol(a),
            charge_code(a.charge)
        ));
    }
    for b in &m.bonds {
        let t = match b.order {
            BondOrder::Single => 1,
            BondOrder::Double => 2,
            BondOrder::Triple => 3,
            BondOrder::Aromatic => 4,
        };
        let st = match b.stereo {
            BondStereo::None => 0,
            BondStereo::Up => 1,
            BondStereo::Down => 6,
            BondStereo::Either => 4,
        };
        s.push_str(&format!("{:>3}{:>3}{:>3}{:>3}\n", b.a + 1, b.b + 1, t, st));
    }
    let props = |s: &mut String, tag: &str, items: Vec<(usize, i32)>| {
        for chunk in items.chunks(8) {
            s.push_str(&format!("M  {}{:>3}", tag, chunk.len()));
            for (a, v) in chunk {
                s.push_str(&format!(" {:>3} {:>3}", a, v));
            }
            s.push('\n');
        }
    };
    props(
        &mut s,
        "CHG",
        m.atoms.iter().enumerate().filter(|(_, a)| a.charge != 0).map(|(i, a)| (i + 1, a.charge as i32)).collect(),
    );
    props(
        &mut s,
        "RAD",
        m.atoms
            .iter()
            .enumerate()
            .filter(|(_, a)| a.radical != 0)
            .map(|(i, a)| (i + 1, if a.radical == 1 { 2 } else { 3 }))
            .collect(),
    );
    props(
        &mut s,
        "ISO",
        m.atoms.iter().enumerate().filter_map(|(i, a)| a.isotope.map(|x| (i + 1, x as i32))).collect(),
    );
    s.push_str("M  END\n");
    s
}

fn write_v3000(m: &Molecule, mut s: String) -> String {
    s.push_str("  0  0  0     0  0            999 V3000\n");
    s.push_str("M  V30 BEGIN CTAB\n");
    s.push_str(&format!("M  V30 COUNTS {} {} 0 0 0\n", m.atoms.len(), m.bonds.len()));
    s.push_str("M  V30 BEGIN ATOM\n");
    for (i, a) in m.atoms.iter().enumerate() {
        s.push_str(&format!("M  V30 {} {} {:.4} {:.4} {:.4} {}", i + 1, mol_symbol(a), a.pos.x, a.pos.y, a.pos3.map_or(0.0, |p| p[2]), a.map));
        if a.charge != 0 {
            s.push_str(&format!(" CHG={}", a.charge));
        }
        if let Some(iso) = a.isotope {
            s.push_str(&format!(" MASS={}", iso));
        }
        if a.radical != 0 {
            s.push_str(&format!(" RAD={}", if a.radical == 1 { 2 } else { 3 }));
        }
        s.push('\n');
    }
    s.push_str("M  V30 END ATOM\nM  V30 BEGIN BOND\n");
    for (i, b) in m.bonds.iter().enumerate() {
        let t = match b.order {
            BondOrder::Single => 1,
            BondOrder::Double => 2,
            BondOrder::Triple => 3,
            BondOrder::Aromatic => 4,
        };
        s.push_str(&format!("M  V30 {} {} {} {}", i + 1, t, b.a + 1, b.b + 1));
        match b.stereo {
            BondStereo::Up => s.push_str(" CFG=1"),
            BondStereo::Down => s.push_str(" CFG=3"),
            BondStereo::Either => s.push_str(" CFG=2"),
            BondStereo::None => {}
        }
        s.push('\n');
    }
    s.push_str("M  V30 END BOND\nM  V30 END CTAB\nM  END\n");
    s
}
