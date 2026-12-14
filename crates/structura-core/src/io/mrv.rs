//! ChemAxon Marvin MRV (MDocument / CML-like XML).
//!
//! Reader: atoms/bonds in the verbose (`<atom .../>`) and compact (`atomID="a1 a2"`)
//! forms, charges, isotopes, atom maps, radicals, wedge/hash bond stereo, `title`,
//! several molecules and reactions (all molecules are returned). Marvin coordinates
//! (Å, Y up) are kept as is. Nested `<molecule>` elements (S-groups) are ignored.
use super::molfile::symbol_to_atom;
use super::smiles::kekulize;
use super::FormatError;
use crate::elements::element;
use crate::molecule::{Atom, Bond, BondOrder, BondStereo, Molecule, Vec2};
use quick_xml::events::{BytesStart, Event};
use quick_xml::Reader;
use std::collections::HashMap;

fn perr<T>(pos: usize, msg: impl Into<String>) -> Result<T, FormatError> {
    Err(FormatError::Parse {
        pos,
        msg: msg.into(),
    })
}

type Attrs = HashMap<String, String>;

fn attrs(e: &BytesStart, pos: usize) -> Result<Attrs, FormatError> {
    let mut m = HashMap::new();
    for a in e.attributes() {
        let a = a.map_err(|er| FormatError::Parse {
            pos,
            msg: format!("bad XML attribute: {er}"),
        })?;
        let key = a.key.as_ref().to_string();
        let val = a
            .normalized_value(quick_xml::XmlVersion::Explicit1_0)
            .map_err(|er| FormatError::Parse {
                pos,
                msg: format!("bad XML attribute value: {er}"),
            })?
            .to_string();
        m.insert(key, val);
    }
    Ok(m)
}

#[derive(Default)]
struct RawAtom {
    id: String,
    attrs: Attrs,
}

#[derive(Default)]
struct RawBond {
    refs: Vec<String>,
    order: String,
    stereo: BondStereo,
}

#[derive(Default)]
struct RawMol {
    title: String,
    atoms: Vec<RawAtom>,
    bonds: Vec<RawBond>,
}

fn words(a: &Attrs, k: &str) -> Vec<String> {
    a.get(k)
        .map(|s| s.split_whitespace().map(str::to_string).collect())
        .unwrap_or_default()
}

fn stereo_from(text: &str, a: &Attrs) -> BondStereo {
    match text.trim() {
        "W" | "w" if text.trim() == "W" => return BondStereo::Up,
        "H" => return BondStereo::Down,
        "w" => return BondStereo::Either,
        _ => {}
    }
    match a.get("conventionValue").map(String::as_str) {
        Some("1") => BondStereo::Up,
        Some("6") => BondStereo::Down,
        Some("4") | Some("3") => BondStereo::Either,
        _ => BondStereo::None,
    }
}

fn build(raw: RawMol, pos: usize) -> Result<Molecule, FormatError> {
    let mut m = Molecule::new(raw.title);
    let mut ids: HashMap<String, usize> = HashMap::new();
    for (k, ra) in raw.atoms.iter().enumerate() {
        let a = &ra.attrs;
        let sym = a.get("elementType").map(String::as_str).unwrap_or("C");
        let Some((z, label, iso)) = symbol_to_atom(sym) else {
            return perr(pos, format!("MRV: unknown element '{sym}'"));
        };
        let mut at = Atom::new(z);
        at.label = label;
        at.isotope = iso;
        if let Some(l) = a.get("mrvAlias") {
            at.label = Some(l.clone());
        }
        let f = |key: &str| a.get(key).and_then(|v| v.parse::<f64>().ok());
        if let (Some(x), Some(y)) = (f("x2"), f("y2")) {
            at.pos = Vec2::new(x, y);
        }
        if let (Some(x), Some(y), Some(z3)) = (f("x3"), f("y3"), f("z3")) {
            at.pos3 = Some([x, y, z3]);
        }
        if let Some(c) = f("formalCharge") {
            at.charge = c.round().clamp(-100.0, 100.0) as i8;
        }
        if let Some(i) = a.get("isotope").and_then(|v| v.parse::<u16>().ok()) {
            if i > 0 {
                at.isotope = Some(i);
            }
        }
        if let Some(mp) = a.get("mrvMap").and_then(|v| v.parse::<u32>().ok()) {
            at.map = mp;
        }
        if let Some(h) = a.get("hydrogenCount").and_then(|v| v.parse::<u8>().ok()) {
            at.explicit_h = Some(h);
        }
        if let Some(r) = a.get("radical") {
            at.radical = match r.as_str() {
                "monovalent" => 1,
                r if r.starts_with("divalent") => 2,
                "trivalent" => 3,
                "tetravalent" => 4,
                _ => 0,
            };
        }
        let id = if ra.id.is_empty() { format!("a{}", k + 1) } else { ra.id.clone() };
        ids.insert(id, m.atoms.len());
        m.atoms.push(at);
    }
    for rb in raw.bonds {
        if rb.refs.len() != 2 {
            return perr(pos, "MRV: bond needs exactly two atom references");
        }
        let (Some(&a), Some(&b)) = (ids.get(&rb.refs[0]), ids.get(&rb.refs[1])) else {
            return perr(pos, format!("MRV: bond references unknown atom '{}' or '{}'", rb.refs[0], rb.refs[1]));
        };
        if a == b {
            return perr(pos, "MRV: bond joins an atom to itself");
        }
        let order = match rb.order.as_str() {
            "2" | "D" | "d" => BondOrder::Double,
            "3" | "T" | "t" => BondOrder::Triple,
            "A" | "a" => BondOrder::Aromatic,
            _ => BondOrder::Single,
        };
        m.bonds.push(Bond {
            a,
            b,
            order,
            stereo: rb.stereo,
        });
    }
    if m.bonds.iter().any(|b| b.order == BondOrder::Aromatic) {
        kekulize(&mut m);
    }
    crate::rings::perceive_aromaticity(&mut m);
    Ok(m)
}

pub fn parse_mrv(s: &str) -> Result<Vec<Molecule>, FormatError> {
    let mut reader = Reader::from_str(s);
    let mut out: Vec<Molecule> = Vec::new();
    let mut depth = 0usize; // molecule nesting depth
    let mut cur: Option<RawMol> = None;
    let mut in_stereo = false;
    let mut stereo_attrs = Attrs::new();
    let mut stereo_text = String::new();
    loop {
        let pos = reader.buffer_position() as usize;
        let ev = reader.read_event().map_err(|e| FormatError::Parse {
            pos,
            msg: format!("XML error: {e}"),
        })?;
        let (e, empty) = match ev {
            Event::Eof => break,
            Event::Start(e) => (e, false),
            Event::Empty(e) => (e, true),
            Event::End(e) => {
                let name = e.local_name().as_ref().to_ascii_lowercase();
                match name.as_str() {
                    "molecule" => {
                        if depth == 1 {
                            if let Some(raw) = cur.take() {
                                out.push(build(raw, pos)?);
                            }
                        }
                        depth = depth.saturating_sub(1);
                    }
                    "bondstereo" if in_stereo => {
                        in_stereo = false;
                        if let Some(b) = cur.as_mut().and_then(|r| r.bonds.last_mut()) {
                            b.stereo = stereo_from(&stereo_text, &stereo_attrs);
                        }
                    }
                    _ => {}
                }
                continue;
            }
            Event::Text(t) => {
                if in_stereo {
                    stereo_text.push_str(&t.xml10_content());
                }
                continue;
            }
            _ => continue,
        };
        let name = e.local_name().as_ref().to_ascii_lowercase();
        match name.as_str() {
            "molecule" => {
                if depth == 0 {
                    let a = attrs(&e, pos)?;
                    let title = a
                        .get("title")
                        .or_else(|| a.get("name"))
                        .cloned()
                        .unwrap_or_default();
                    cur = Some(RawMol {
                        title,
                        ..Default::default()
                    });
                }
                if empty {
                    if depth == 0 {
                        if let Some(raw) = cur.take() {
                            out.push(build(raw, pos)?);
                        }
                    }
                } else {
                    depth += 1;
                }
            }
            _ if depth != 1 || cur.is_none() => {}
            "atomarray" => {
                let a = attrs(&e, pos)?;
                let ids = words(&a, "atomID");
                let elems = words(&a, "elementType");
                let n = ids.len().max(elems.len());
                let raw = cur.as_mut().unwrap();
                for k in 0..n {
                    let mut at = Attrs::new();
                    for (key, vals) in a.iter().map(|(k, v)| (k, v.split_whitespace().collect::<Vec<_>>())) {
                        if key == "atomID" {
                            continue;
                        }
                        if let Some(v) = vals.get(k) {
                            at.insert(key.clone(), v.to_string());
                        }
                    }
                    raw.atoms.push(RawAtom {
                        id: ids.get(k).cloned().unwrap_or_default(),
                        attrs: at,
                    });
                }
            }
            "atom" => {
                let a = attrs(&e, pos)?;
                let id = a.get("id").cloned().unwrap_or_default();
                cur.as_mut().unwrap().atoms.push(RawAtom { id, attrs: a });
            }
            "bondarray" => {
                let a = attrs(&e, pos)?;
                let r1 = words(&a, "atomRef1");
                let r2 = words(&a, "atomRef2");
                let ord = words(&a, "order");
                let raw = cur.as_mut().unwrap();
                for k in 0..r1.len().min(r2.len()) {
                    raw.bonds.push(RawBond {
                        refs: vec![r1[k].clone(), r2[k].clone()],
                        order: ord.get(k).cloned().unwrap_or_else(|| "1".into()),
                        stereo: BondStereo::None,
                    });
                }
            }
            "bond" => {
                let a = attrs(&e, pos)?;
                cur.as_mut().unwrap().bonds.push(RawBond {
                    refs: words(&a, "atomRefs2"),
                    order: a.get("order").cloned().unwrap_or_else(|| "1".into()),
                    stereo: BondStereo::None,
                });
            }
            "bondstereo" => {
                let a = attrs(&e, pos)?;
                if empty {
                    if let Some(b) = cur.as_mut().and_then(|r| r.bonds.last_mut()) {
                        b.stereo = stereo_from("", &a);
                    }
                } else {
                    in_stereo = true;
                    stereo_attrs = a;
                    stereo_text.clear();
                }
            }
            _ => {}
        }
    }
    if out.is_empty() {
        return perr(s.len(), "MRV: no <molecule> element found");
    }
    Ok(out)
}

fn esc(s: &str) -> String {
    let mut o = String::with_capacity(s.len());
    for c in s.chars() {
        match c {
            '&' => o.push_str("&amp;"),
            '<' => o.push_str("&lt;"),
            '>' => o.push_str("&gt;"),
            '"' => o.push_str("&quot;"),
            _ => o.push(c),
        }
    }
    o
}

/// Write an MRV document (one `MChemicalStruct` per molecule) that Marvin / Marvin JS can open.
pub fn write_mrv(mols: &[Molecule]) -> String {
    let mut s = String::new();
    s.push_str("<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n");
    s.push_str("<cml xmlns=\"http://www.chemaxon.com\" xmlns:xsi=\"http://www.w3.org/2001/XMLSchema-instance\" xsi:schemaLocation=\"http://www.chemaxon.com http://www.chemaxon.com/marvin/schema/mrvSchema_20_20_0.xsd\" version=\"ChemAxon file format v20.20.0, generated by Structura\">\n");
    s.push_str("<MDocument>\n");
    for (mi, m) in mols.iter().enumerate() {
        s.push_str("<MChemicalStruct>\n");
        s.push_str(&format!("<molecule molID=\"m{}\"", mi + 1));
        if !m.name.is_empty() {
            s.push_str(&format!(" title=\"{}\"", esc(&m.name)));
        }
        s.push_str(">\n<atomArray>\n");
        for (i, a) in m.atoms.iter().enumerate() {
            let sym = if a.z == 0 { "R" } else { element(a.z).symbol };
            s.push_str(&format!("<atom id=\"a{}\" elementType=\"{}\" x2=\"{:.4}\" y2=\"{:.4}\"", i + 1, sym, a.pos.x, a.pos.y));
            if let Some(p) = a.pos3 {
                s.push_str(&format!(" x3=\"{:.4}\" y3=\"{:.4}\" z3=\"{:.4}\"", p[0], p[1], p[2]));
            }
            if a.charge != 0 {
                s.push_str(&format!(" formalCharge=\"{}\"", a.charge));
            }
            if let Some(iso) = a.isotope {
                s.push_str(&format!(" isotope=\"{}\"", iso));
            }
            if a.map != 0 {
                s.push_str(&format!(" mrvMap=\"{}\"", a.map));
            }
            if let Some(h) = a.explicit_h {
                s.push_str(&format!(" hydrogenCount=\"{}\"", h));
            }
            match a.radical {
                0 => {}
                1 => s.push_str(" radical=\"monovalent\""),
                2 => s.push_str(" radical=\"divalent\""),
                3 => s.push_str(" radical=\"trivalent\""),
                _ => s.push_str(" radical=\"tetravalent\""),
            }
            if let Some(l) = a.label.as_deref().filter(|_| a.z == 0) {
                if l != "R" && l != "*" {
                    s.push_str(&format!(" mrvAlias=\"{}\"", esc(l)));
                }
            }
            s.push_str("/>\n");
        }
        s.push_str("</atomArray>\n");
        if !m.bonds.is_empty() {
            s.push_str("<bondArray>\n");
            for (i, b) in m.bonds.iter().enumerate() {
                let o = match b.order {
                    BondOrder::Single => "1",
                    BondOrder::Double => "2",
                    BondOrder::Triple => "3",
                    BondOrder::Aromatic => "A",
                };
                s.push_str(&format!("<bond id=\"b{}\" atomRefs2=\"a{} a{}\" order=\"{}\"", i + 1, b.a + 1, b.b + 1, o));
                match b.stereo {
                    BondStereo::None => s.push_str("/>\n"),
                    BondStereo::Up => s.push_str("><bondStereo>W</bondStereo></bond>\n"),
                    BondStereo::Down => s.push_str("><bondStereo>H</bondStereo></bond>\n"),
                    BondStereo::Either => {
                        s.push_str("><bondStereo convention=\"MDL\" conventionValue=\"4\"/></bond>\n")
                    }
                }
            }
            s.push_str("</bondArray>\n");
        }
        s.push_str("</molecule>\n</MChemicalStruct>\n");
    }
    s.push_str("</MDocument>\n</cml>\n");
    s
}
