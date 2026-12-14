//! SMILES reader/writer.
//!
//! Aromaticity strategy: lowercase atoms set `Atom::aromatic`; after parsing, aromatic
//! bonds are *kekulized* (assigned Single/Double through a matching) so that
//! `Molecule::implicit_h` and the formula are exact. If kekulization fails the bonds stay
//! `BondOrder::Aromatic`. The `aromatic` flag is kept on atoms so the writer can emit
//! lowercase symbols again.
use super::FormatError;
use crate::elements::{by_symbol, element};
use crate::molecule::{Atom, Bond, BondOrder, BondStereo, Molecule};
use crate::rings::{adjacency_list, sssr};
use std::collections::BTreeMap as HashMap;

fn perr<T>(pos: usize, msg: impl Into<String>) -> Result<T, FormatError> {
    Err(FormatError::Parse {
        pos,
        msg: msg.into(),
    })
}

struct Parser<'a> {
    b: &'a [u8],
    i: usize,
    off: usize,
    m: Molecule,
    prev: Option<usize>,
    stack: Vec<usize>,
    pending: Option<BondOrder>,
    pending_pos: usize,
    rings: HashMap<u32, (usize, Option<BondOrder>, usize)>,
}

fn aromatic_symbol(c: u8) -> Option<u8> {
    match c {
        b'b' => Some(5),
        b'c' => Some(6),
        b'n' => Some(7),
        b'o' => Some(8),
        b'p' => Some(15),
        b's' => Some(16),
        _ => None,
    }
}

impl<'a> Parser<'a> {
    fn pos(&self) -> usize {
        self.off + self.i
    }
    fn peek(&self) -> Option<u8> {
        self.b.get(self.i).copied()
    }
    fn peek_at(&self, k: usize) -> Option<u8> {
        self.b.get(self.i + k).copied()
    }

    fn connect(&mut self, a: usize, b: usize, explicit: Option<BondOrder>, pos: usize) -> Result<(), FormatError> {
        if a == b {
            return perr(pos, "atom bonded to itself");
        }
        if self.m.bond_between(a, b).is_some() {
            return perr(pos, "duplicate bond between the same two atoms");
        }
        let order = explicit.unwrap_or_else(|| {
            if self.m.atoms[a].aromatic && self.m.atoms[b].aromatic {
                BondOrder::Aromatic
            } else {
                BondOrder::Single
            }
        });
        self.m.bonds.push(Bond {
            a,
            b,
            order,
            stereo: BondStereo::None,
        });
        Ok(())
    }

    fn add_atom(&mut self, atom: Atom, pos: usize) -> Result<(), FormatError> {
        let idx = self.m.add_atom(atom);
        if let Some(p) = self.prev {
            let sym = self.pending.take();
            self.connect(p, idx, sym, pos)?;
        } else if self.pending.is_some() {
            return perr(self.pending_pos, "bond symbol without a preceding atom");
        }
        self.prev = Some(idx);
        Ok(())
    }

    fn number(&mut self) -> Option<u32> {
        let st = self.i;
        let mut v: u32 = 0;
        while let Some(c) = self.peek() {
            if c.is_ascii_digit() {
                v = v.saturating_mul(10).saturating_add((c - b'0') as u32);
                self.i += 1;
            } else {
                break;
            }
        }
        if self.i == st {
            None
        } else {
            Some(v)
        }
    }

    fn ring_closure(&mut self, num: u32, sym: Option<BondOrder>, pos: usize) -> Result<(), FormatError> {
        let Some(cur) = self.prev else {
            return perr(pos, "ring closure without a preceding atom");
        };
        if let Some((other, osym, _)) = self.rings.remove(&num) {
            let order = match (osym, sym) {
                (Some(x), Some(y)) if x != y => {
                    return perr(pos, "conflicting bond symbols on ring closure")
                }
                (Some(x), _) => Some(x),
                (_, y) => y,
            };
            self.connect(other, cur, order, pos)
        } else {
            self.rings.insert(num, (cur, sym, pos));
            Ok(())
        }
    }

    fn organic(&mut self) -> Result<bool, FormatError> {
        let pos = self.pos();
        let c = match self.peek() {
            Some(c) => c,
            None => return Ok(false),
        };
        let (z, arom, len) = match c {
            b'*' => (0u8, false, 1),
            b'C' if self.peek_at(1) == Some(b'l') => (17, false, 2),
            b'B' if self.peek_at(1) == Some(b'r') => (35, false, 2),
            b'B' => (5, false, 1),
            b'C' => (6, false, 1),
            b'N' => (7, false, 1),
            b'O' => (8, false, 1),
            b'P' => (15, false, 1),
            b'S' => (16, false, 1),
            b'F' => (9, false, 1),
            b'I' => (53, false, 1),
            b'b' | b'c' | b'n' | b'o' | b'p' | b's' => (aromatic_symbol(c).unwrap(), true, 1),
            _ => return Ok(false),
        };
        if z != 0 && by_symbol(element(z).symbol).map(|e| e.z) != Some(z) {
            return perr(pos, format!("unknown element '{}'", &String::from_utf8_lossy(&self.b[self.i..self.i + len])));
        }
        self.i += len;
        let mut a = Atom::new(z);
        a.aromatic = arom;
        self.add_atom(a, pos)?;
        Ok(true)
    }

    fn bracket(&mut self) -> Result<(), FormatError> {
        let start = self.pos();
        self.i += 1; // [
        let mut atom;
        let isotope = self.number();
        if let Some(iso) = isotope {
            if iso > u16::MAX as u32 {
                return perr(start, "isotope out of range");
            }
        }
        let c = match self.peek() {
            Some(c) => c,
            None => return perr(self.pos(), "unterminated bracket atom"),
        };
        let spos = self.pos();
        let mut arom = false;
        if c == b'*' {
            atom = Atom::new(0);
            self.i += 1;
        } else if c.is_ascii_uppercase() {
            let mut found = None;
            if let Some(c2) = self.peek_at(1) {
                if c2.is_ascii_lowercase() {
                    let s = [c, c2];
                    if let Some(e) = by_symbol(std::str::from_utf8(&s).unwrap()) {
                        found = Some((e.z, 2));
                    }
                }
            }
            if found.is_none() {
                let s = [c];
                if let Some(e) = by_symbol(std::str::from_utf8(&s).unwrap()) {
                    found = Some((e.z, 1));
                }
            }
            match found {
                Some((z, l)) => {
                    atom = Atom::new(z);
                    self.i += l;
                }
                None => return perr(spos, "unknown element in bracket atom"),
            }
        } else if c.is_ascii_lowercase() {
            let mut found = None;
            if let Some(c2) = self.peek_at(1) {
                if c2.is_ascii_lowercase() {
                    let s = [c.to_ascii_uppercase(), c2];
                    if matches!(&s, b"Se" | b"As" | b"Te") {
                        if let Some(e) = by_symbol(std::str::from_utf8(&s).unwrap()) {
                            found = Some((e.z, 2));
                        }
                    }
                }
            }
            if found.is_none() {
                if let Some(z) = aromatic_symbol(c) {
                    found = Some((z, 1));
                }
            }
            match found {
                Some((z, l)) => {
                    if by_symbol(element(z).symbol).is_none() {
                        return perr(spos, "unknown element in bracket atom");
                    }
                    atom = Atom::new(z);
                    arom = true;
                    self.i += l;
                }
                None => return perr(spos, "invalid aromatic symbol in bracket atom"),
            }
        } else {
            return perr(spos, "expected element symbol in bracket atom");
        }
        atom.aromatic = arom;
        atom.isotope = isotope.map(|x| x as u16);
        // chirality (parsed and dropped)
        if self.peek() == Some(b'@') {
            self.i += 1;
            if self.peek() == Some(b'@') {
                self.i += 1;
            } else if matches!((self.peek(), self.peek_at(1)), (Some(a), Some(b)) if a.is_ascii_uppercase() && b.is_ascii_uppercase())
            {
                self.i += 2;
                self.number();
            }
        }
        // hydrogens
        let mut h = 0u32;
        if self.peek() == Some(b'H') {
            self.i += 1;
            h = self.number().unwrap_or(1);
            if h > 255 {
                return perr(self.pos(), "too many hydrogens");
            }
        }
        // charge
        if let Some(sign) = self.peek().filter(|c| *c == b'+' || *c == b'-') {
            self.i += 1;
            let mut ch: i32 = 1;
            if let Some(n) = self.number() {
                ch = n as i32;
            } else {
                while self.peek() == Some(sign) {
                    ch += 1;
                    self.i += 1;
                }
            }
            if ch > 100 {
                return perr(self.pos(), "charge out of range");
            }
            atom.charge = if sign == b'+' { ch as i8 } else { -(ch as i8) };
        }
        // atom class / map
        if self.peek() == Some(b':') {
            self.i += 1;
            match self.number() {
                Some(n) => atom.map = n,
                None => return perr(self.pos(), "expected atom map number after ':'"),
            }
        }
        if self.peek() != Some(b']') {
            return perr(self.pos(), "expected ']' to close bracket atom");
        }
        self.i += 1;
        atom.explicit_h = Some(h as u8);
        self.add_atom(atom, start)
    }

    fn run(&mut self) -> Result<(), FormatError> {
        while let Some(c) = self.peek() {
            let pos = self.pos();
            match c {
                b'[' => self.bracket()?,
                b'(' => {
                    let Some(p) = self.prev else {
                        return perr(pos, "branch without a preceding atom");
                    };
                    if self.pending.is_some() {
                        return perr(self.pending_pos, "bond symbol before '('");
                    }
                    self.stack.push(p);
                    self.i += 1;
                    if self.peek() == Some(b')') {
                        return perr(self.pos(), "empty branch");
                    }
                }
                b')' => {
                    if self.pending.is_some() {
                        return perr(self.pending_pos, "dangling bond symbol before ')'");
                    }
                    match self.stack.pop() {
                        Some(p) => self.prev = Some(p),
                        None => return perr(pos, "unbalanced ')'"),
                    }
                    self.i += 1;
                }
                b'.' => {
                    if self.pending.is_some() {
                        return perr(self.pending_pos, "dangling bond symbol before '.'");
                    }
                    self.prev = None;
                    self.i += 1;
                }
                b'-' | b'=' | b'#' | b':' | b'/' | b'\\' | b'$' | b'~' => {
                    if self.pending.is_some() {
                        return perr(pos, "two consecutive bond symbols");
                    }
                    let o = match c {
                        b'-' | b'/' | b'\\' => BondOrder::Single,
                        b'=' => BondOrder::Double,
                        b'#' => BondOrder::Triple,
                        b':' => BondOrder::Aromatic,
                        _ => return perr(pos, format!("unsupported bond symbol '{}'", c as char)),
                    };
                    self.pending = Some(o);
                    self.pending_pos = pos;
                    self.i += 1;
                }
                b'0'..=b'9' | b'%' => {
                    let num = if c == b'%' {
                        self.i += 1;
                        let paren = self.peek() == Some(b'(');
                        if paren {
                            self.i += 1;
                        }
                        let st = self.i;
                        let n = self.number();
                        let ok = if paren {
                            let ok = n.is_some() && self.peek() == Some(b')');
                            if ok {
                                self.i += 1;
                            }
                            ok
                        } else {
                            n.is_some() && self.i - st == 2
                        };
                        if !ok {
                            return perr(pos, "invalid '%' ring closure (expected %nn)");
                        }
                        n.unwrap()
                    } else {
                        self.i += 1;
                        (c - b'0') as u32
                    };
                    let sym = self.pending.take();
                    self.ring_closure(num, sym, pos)?;
                }
                c if c.is_ascii_whitespace() => {
                    return perr(pos, "unexpected whitespace");
                }
                _ => {
                    if !self.organic()? {
                        return perr(pos, format!("unexpected character '{}'", c as char));
                    }
                }
            }
        }
        if self.pending.is_some() {
            return perr(self.pending_pos, "dangling bond symbol at end");
        }
        if !self.stack.is_empty() {
            return perr(self.pos(), "unclosed '('");
        }
        if let Some((_, _, p)) = self.rings.values().next() {
            return perr(*p, "unclosed ring bond");
        }
        Ok(())
    }
}

/// Parse a SMILES string (organic subset, brackets, charges, isotopes, rings,
/// branches, aromatic lowercase atoms, '.' disconnections; chirality and `/` `\` are
/// parsed and dropped). Text after the first whitespace becomes the molecule name.
/// Aromatic bonds are kekulized when possible (see module docs).
pub fn parse_smiles(s: &str) -> Result<Molecule, FormatError> {
    let lead = s.len() - s.trim_start().len();
    let body = s.trim_start();
    let end = body.find(char::is_whitespace).unwrap_or(body.len());
    let smi = &body[..end];
    if let Some(p) = smi.bytes().position(|c| !c.is_ascii()) {
        return perr(lead + p, "non-ASCII character");
    }
    let mut p = Parser {
        b: smi.as_bytes(),
        i: 0,
        off: lead,
        m: Molecule::new(body[end..].trim()),
        prev: None,
        stack: Vec::new(),
        pending: None,
        pending_pos: 0,
        rings: HashMap::new(),
    };
    p.run()?;
    let mut m = p.m;
    kekulize(&mut m);
    crate::rings::perceive_aromaticity(&mut m);
    Ok(m)
}

// ---------------------------------------------------------------- kekulize

/// Free valence an atom could still use for one extra bond order, counting aromatic
/// bonds as single bonds and unspecified hydrogens as absent.
fn free_valence(m: &Molecule, i: usize) -> i32 {
    let a = &m.atoms[i];
    let data = a.data();
    if data.valences.is_empty() || a.z == 0 {
        return 0;
    }
    let mut used = 0i32;
    for (_, b) in m.bonds_of(i) {
        used += match b.order {
            BondOrder::Aromatic => 1,
            o => o.valence() as i32,
        };
    }
    used += a.explicit_h.unwrap_or(0) as i32 + a.radical as i32;
    let charge = a.charge as i32;
    let shift = if data.group == 15 || data.group == 16 || data.group == 17 {
        charge
    } else {
        -charge.abs()
    };
    for &v in data.valences {
        let v = v as i32 + shift;
        if v >= used {
            return v - used;
        }
    }
    0
}

fn match_rec(adj: &[Vec<usize>], mate: &mut [Option<usize>], steps: &mut usize) -> bool {
    *steps += 1;
    if *steps > 500_000 {
        return false;
    }
    // most constrained unmatched node
    let mut best: Option<(usize, usize)> = None;
    for u in 0..adj.len() {
        if mate[u].is_some() {
            continue;
        }
        let c = adj[u].iter().filter(|&&v| mate[v].is_none()).count();
        if c == 0 {
            return false;
        }
        if best.map_or(true, |(_, bc)| c < bc) {
            best = Some((u, c));
        }
    }
    let Some((u, _)) = best else {
        return true;
    };
    for &v in &adj[u] {
        if mate[v].is_none() {
            mate[u] = Some(v);
            mate[v] = Some(u);
            if match_rec(adj, mate, steps) {
                return true;
            }
            mate[u] = None;
            mate[v] = None;
        }
    }
    false
}

/// Converts `BondOrder::Aromatic` bonds into alternating Single/Double bonds (perfect
/// matching of the atoms that need a double bond). Atoms in aromatic bonds get
/// `aromatic = true`. Returns `false` (leaving the bond orders untouched) when no
/// Kekulé structure exists. Returns `true` when there was nothing to do.
pub fn kekulize(m: &mut Molecule) -> bool {
    let n = m.atoms.len();
    let arom_bonds: Vec<usize> = (0..m.bonds.len())
        .filter(|&i| {
            let b = &m.bonds[i];
            b.order == BondOrder::Aromatic && b.a < n && b.b < n && b.a != b.b
        })
        .collect();
    if arom_bonds.is_empty() {
        return true;
    }
    for &bi in &arom_bonds {
        let (a, b) = (m.bonds[bi].a, m.bonds[bi].b);
        m.atoms[a].aromatic = true;
        m.atoms[b].aromatic = true;
    }
    let mut node_of = vec![usize::MAX; n];
    let mut nodes: Vec<usize> = Vec::new();
    for &bi in &arom_bonds {
        for x in [m.bonds[bi].a, m.bonds[bi].b] {
            if node_of[x] == usize::MAX && free_valence(m, x) >= 1 {
                node_of[x] = nodes.len();
                nodes.push(x);
            }
        }
    }
    let mut adj = vec![Vec::new(); nodes.len()];
    for &bi in &arom_bonds {
        let (a, b) = (node_of[m.bonds[bi].a], node_of[m.bonds[bi].b]);
        if a != usize::MAX && b != usize::MAX {
            adj[a].push(b);
            adj[b].push(a);
        }
    }
    let mut mate = vec![None; nodes.len()];
    let mut steps = 0;
    if !match_rec(&adj, &mut mate, &mut steps) {
        return false;
    }
    for &bi in &arom_bonds {
        let (a, b) = (node_of[m.bonds[bi].a], node_of[m.bonds[bi].b]);
        let double = a != usize::MAX && b != usize::MAX && mate[a] == Some(b);
        m.bonds[bi].order = if double { BondOrder::Double } else { BondOrder::Single };
    }
    true
}

// ------------------------------------------------------------------ writer

fn organic_subset(z: u8) -> bool {
    matches!(z, 0 | 5 | 6 | 7 | 8 | 9 | 15 | 16 | 17 | 35 | 53)
}

fn arom_capable(z: u8) -> bool {
    matches!(z, 5 | 6 | 7 | 8 | 15 | 16 | 33 | 34)
}

fn digit_str(out: &mut String, d: usize) {
    if d < 10 {
        out.push((b'0' + d as u8) as char);
    } else {
        out.push('%');
        out.push_str(&d.to_string());
    }
}

struct Writer<'a> {
    m: &'a Molecule,
    adj: Vec<Vec<(usize, usize)>>,
    atom_txt: Vec<String>,
    bond_arom: Vec<bool>,
    atom_arom: Vec<bool>,
    visited: Vec<bool>,
    tree: Vec<bool>,
    closure: Vec<bool>,
    children: Vec<Vec<(usize, usize)>>,
    closures: Vec<Vec<usize>>,
    size: Vec<usize>,
    open: HashMap<usize, usize>,
    used: Vec<bool>,
}

impl<'a> Writer<'a> {
    fn dfs(&mut self, v: usize, parent: Option<usize>) {
        self.visited[v] = true;
        self.size[v] = 1;
        let nbrs = self.adj[v].clone();
        for (u, b) in nbrs {
            if Some(b) == parent || self.tree[b] || self.closure[b] {
                continue;
            }
            if self.visited[u] {
                self.closure[b] = true;
                self.closures[v].push(b);
                self.closures[u].push(b);
            } else {
                self.tree[b] = true;
                self.children[v].push((u, b));
                self.dfs(u, Some(b));
                self.size[v] += self.size[u];
            }
        }
    }

    fn bond_sym(&self, b: usize) -> &'static str {
        let bd = &self.m.bonds[b];
        let both_arom_atoms = self.atom_arom[bd.a] && self.atom_arom[bd.b];
        match bd.order {
            BondOrder::Double => {
                if self.bond_arom[b] {
                    ""
                } else {
                    "="
                }
            }
            BondOrder::Triple => "#",
            BondOrder::Aromatic => {
                if both_arom_atoms {
                    ""
                } else {
                    ":"
                }
            }
            BondOrder::Single => {
                if both_arom_atoms && !self.bond_arom[b] {
                    "-"
                } else {
                    ""
                }
            }
        }
    }

    fn write(&mut self, v: usize, out: &mut String) {
        out.push_str(&self.atom_txt[v].clone());
        let cl = self.closures[v].clone();
        for b in cl {
            if let Some(d) = self.open.remove(&b) {
                digit_str(out, d);
                self.used[d] = false;
            } else {
                let d = (1..self.used.len()).find(|&d| !self.used[d]).unwrap_or(99);
                self.used[d] = true;
                self.open.insert(b, d);
                out.push_str(self.bond_sym(b));
                digit_str(out, d);
            }
        }
        let mut ch = self.children[v].clone();
        ch.sort_by_key(|&(u, _)| (self.size[u], u));
        let last = ch.len().saturating_sub(1);
        for (k, (u, b)) in ch.into_iter().enumerate() {
            if k != last {
                out.push('(');
            }
            out.push_str(self.bond_sym(b));
            self.write(u, out);
            if k != last {
                out.push(')');
            }
        }
    }
}

fn atom_text(m: &Molecule, probe: &mut Molecule, i: usize, lower: bool) -> String {
    let a = &m.atoms[i];
    let h = m.implicit_h(i) as u32;
    let saved = probe.atoms[i].clone();
    {
        let p = &mut probe.atoms[i];
        p.explicit_h = None;
        p.charge = 0;
        p.radical = 0;
    }
    let default_h = probe.implicit_h(i) as u32;
    probe.atoms[i] = saved;
    let sym = element(a.z).symbol;
    let lower_ok = lower && arom_capable(a.z);
    let needs_bracket = a.charge != 0
        || a.isotope.is_some()
        || a.map != 0
        || a.radical != 0
        || !organic_subset(a.z)
        || (a.z != 0 && h != default_h)
        || (lower && h > 0 && a.z != 6)
        || (lower && !matches!(a.z, 5 | 6 | 7 | 8 | 15 | 16));
    let symtxt = if lower_ok { sym.to_ascii_lowercase() } else { sym.to_string() };
    if !needs_bracket {
        return symtxt;
    }
    let mut s = String::from("[");
    if let Some(iso) = a.isotope {
        s.push_str(&iso.to_string());
    }
    s.push_str(&symtxt);
    if a.z != 0 && h > 0 {
        s.push('H');
        if h > 1 {
            s.push_str(&h.to_string());
        }
    }
    if a.charge != 0 {
        s.push(if a.charge > 0 { '+' } else { '-' });
        let mag = (a.charge as i32).unsigned_abs();
        if mag > 1 {
            s.push_str(&mag.to_string());
        }
    }
    if a.map != 0 {
        s.push(':');
        s.push_str(&a.map.to_string());
    }
    s.push(']');
    s
}

/// Write a (non-canonical but valid, deterministic) SMILES string.
/// Components are joined by '.'. Aromatic rings (all atoms flagged aromatic) are written
/// with lowercase atoms; everything else uses explicit bond symbols.
pub fn to_smiles(m: &Molecule) -> String {
    let n = m.atoms.len();
    if n == 0 {
        return String::new();
    }
    let adj = adjacency_list(m);
    // aromatic rings
    let mut atom_arom = vec![false; n];
    let mut bond_arom = vec![false; m.bonds.len()];
    for ring in sssr(m) {
        if ring.iter().all(|&a| m.atoms[a].aromatic && arom_capable(m.atoms[a].z)) {
            let k = ring.len();
            for j in 0..k {
                atom_arom[ring[j]] = true;
                if let Some(b) = m.bond_between(ring[j], ring[(j + 1) % k]) {
                    bond_arom[b] = true;
                }
            }
        }
    }
    let mut probe = m.clone();
    let atom_txt: Vec<String> = (0..n).map(|i| atom_text(m, &mut probe, i, atom_arom[i])).collect();
    let mut w = Writer {
        m,
        adj,
        atom_txt,
        bond_arom,
        atom_arom,
        visited: vec![false; n],
        tree: vec![false; m.bonds.len()],
        closure: vec![false; m.bonds.len()],
        children: vec![Vec::new(); n],
        closures: vec![Vec::new(); n],
        size: vec![0; n],
        open: HashMap::new(),
        used: vec![false; 100],
    };
    let mut parts = Vec::new();
    for s in 0..n {
        if w.visited[s] {
            continue;
        }
        w.dfs(s, None);
        let mut out = String::new();
        w.write(s, &mut out);
        parts.push(out);
    }
    parts.join(".")
}
