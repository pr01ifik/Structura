//! Daylight SMARTS parser and a VF2-style backtracking substructure matcher.
//!
//! Supported atom primitives: element symbols (aliphatic upper / aromatic lower case),
//! `*`, `a`, `A`, `#n`, `D<n>`, `X<n>`, `H<n>`, `h<n>`, `v<n>`, `R`/`R<n>`, `r`/`r<n>`,
//! `x`/`x<n>`, `+`/`-`/`+n`/`-n`/`++`/`--`, `@`/`@@` (parsed, ignored), isotope prefix,
//! atom map `:n`, operators `!` `&` `,` `;`, and recursive `$(...)`.
//! Bond primitives: `-` `=` `#` `:` `~` `@` (ring) `/` `\` (as single), with `!` `&` `,` `;`.
//! The implicit bond is "single or aromatic". Branches, ring closures (`1`, `%12`),
//! `.` components and component grouping `(C.C)` are supported.

use crate::elements::by_symbol;
use crate::molecule::{AtomId, BondOrder, Molecule};
use crate::rings::{adjacency_list, is_aromatic_ring, sssr};
use std::collections::{HashMap, HashSet};

#[derive(Debug, Clone, PartialEq, thiserror::Error)]
#[error("SMARTS error at position {pos}: {msg}")]
pub struct SmartsError {
    pub pos: usize,
    pub msg: String,
}

#[derive(Debug, Clone, PartialEq)]
pub enum AtomPrim {
    Element { z: u8, aromatic: bool },
    Any,
    Aromatic,
    Aliphatic,
    Atomic(u8),
    Degree(u32),
    TotalConn(u32),
    TotalH(u32),
    ImplH(u32),
    Valence(u32),
    /// `R` (None = any ring) / `R<n>` (number of SSSR rings).
    Ring(Option<u32>),
    RingSize(Option<u32>),
    RingConn(Option<u32>),
    Charge(i32),
    Isotope(u16),
    Recursive(Box<Smarts>),
}

#[derive(Debug, Clone, PartialEq)]
pub enum AtomExpr {
    True,
    Not(Box<AtomExpr>),
    And(Vec<AtomExpr>),
    Or(Vec<AtomExpr>),
    Prim(AtomPrim),
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BondPrim {
    Single,
    Double,
    Triple,
    Aromatic,
    Any,
    Ring,
}

#[derive(Debug, Clone, PartialEq)]
pub enum BondExpr {
    /// Implicit bond: single or aromatic.
    Default,
    Not(Box<BondExpr>),
    And(Vec<BondExpr>),
    Or(Vec<BondExpr>),
    Prim(BondPrim),
}

impl BondExpr {
    /// The concrete bond order this expression names, if it names exactly one.
    pub fn definite_order(&self) -> Option<BondOrder> {
        match self {
            BondExpr::Prim(BondPrim::Single) => Some(BondOrder::Single),
            BondExpr::Prim(BondPrim::Double) => Some(BondOrder::Double),
            BondExpr::Prim(BondPrim::Triple) => Some(BondOrder::Triple),
            BondExpr::Prim(BondPrim::Aromatic) => Some(BondOrder::Aromatic),
            BondExpr::And(v) => v.iter().find_map(|e| e.definite_order()),
            _ => None,
        }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct QAtom {
    pub expr: AtomExpr,
    /// Atom map number (0 = none).
    pub map: u32,
    /// Component group id for `(C.C)` grouping.
    pub group: Option<usize>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct QBond {
    pub a: usize,
    pub b: usize,
    pub expr: BondExpr,
}

/// A parsed SMARTS query graph.
#[derive(Debug, Clone, PartialEq)]
pub struct Smarts {
    pub source: String,
    pub atoms: Vec<QAtom>,
    pub bonds: Vec<QBond>,
    order: Vec<usize>,
    parent: Vec<Option<usize>>,
    back: Vec<Vec<(usize, usize)>>,
}

#[derive(Debug, Clone, Copy)]
pub struct MatchOptions {
    /// Deduplicate matches covering the same atom set.
    pub unique: bool,
    /// Stop after this many matches (0 = unlimited).
    pub max_matches: usize,
}

impl Default for MatchOptions {
    fn default() -> Self {
        Self { unique: true, max_matches: 0 }
    }
}

/// Cached per-molecule perception data (rings, aromaticity, hydrogens).
#[derive(Debug, Clone)]
pub struct MolContext {
    pub adj: Vec<Vec<(usize, usize)>>,
    pub ring_count: Vec<u32>,
    pub ring_sizes: Vec<Vec<u32>>,
    pub ring_bonds: Vec<u32>,
    pub bond_ring: Vec<bool>,
    pub bond_arom: Vec<bool>,
    pub arom: Vec<bool>,
    pub total_h: Vec<u32>,
    pub impl_h: Vec<u32>,
    pub valence: Vec<u32>,
    pub comp: Vec<usize>,
}

impl MolContext {
    pub fn new(m: &Molecule) -> Self {
        let n = m.atoms.len();
        let adj = adjacency_list(m);
        let rings = sssr(m);
        let mut ring_count = vec![0u32; n];
        let mut ring_sizes = vec![Vec::new(); n];
        let mut ring_bonds = vec![0u32; n];
        let mut bond_ring = vec![false; m.bonds.len()];
        let mut bond_arom: Vec<bool> = m.bonds.iter().map(|b| b.order == BondOrder::Aromatic).collect();
        let mut arom: Vec<bool> = m.atoms.iter().map(|a| a.aromatic).collect();
        for r in &rings {
            let aro = r.iter().all(|&a| m.atoms[a].aromatic) || is_aromatic_ring(m, r);
            for &a in r {
                ring_count[a] += 1;
                ring_sizes[a].push(r.len() as u32);
                if aro {
                    arom[a] = true;
                }
            }
            for k in 0..r.len() {
                let (x, y) = (r[k], r[(k + 1) % r.len()]);
                if let Some(&(_, bi)) = adj[x].iter().find(|&&(o, _)| o == y) {
                    bond_ring[bi] = true;
                    if aro {
                        bond_arom[bi] = true;
                    }
                }
            }
        }
        for (bi, b) in m.bonds.iter().enumerate() {
            if bond_ring[bi] && b.a < n && b.b < n {
                ring_bonds[b.a] += 1;
                ring_bonds[b.b] += 1;
            }
        }
        let impl_h: Vec<u32> = (0..n).map(|a| m.implicit_h(a) as u32).collect();
        let total_h: Vec<u32> = (0..n).map(|a| m.total_h(a)).collect();
        let valence: Vec<u32> =
            (0..n).map(|a| m.bond_valence(a).round() as u32 + impl_h[a]).collect();
        let mut comp = vec![usize::MAX; n];
        let mut nc = 0;
        for s in 0..n {
            if comp[s] != usize::MAX {
                continue;
            }
            let mut st = vec![s];
            comp[s] = nc;
            while let Some(x) = st.pop() {
                for &(y, _) in &adj[x] {
                    if comp[y] == usize::MAX {
                        comp[y] = nc;
                        st.push(y);
                    }
                }
            }
            nc += 1;
        }
        MolContext { adj, ring_count, ring_sizes, ring_bonds, bond_ring, bond_arom, arom, total_h, impl_h, valence, comp }
    }
}

// ------------------------------------------------------------------ evaluation

pub fn atom_matches(e: &AtomExpr, mol: &Molecule, ctx: &MolContext, a: usize) -> bool {
    match e {
        AtomExpr::True => true,
        AtomExpr::Not(x) => !atom_matches(x, mol, ctx, a),
        AtomExpr::And(v) => v.iter().all(|x| atom_matches(x, mol, ctx, a)),
        AtomExpr::Or(v) => v.iter().any(|x| atom_matches(x, mol, ctx, a)),
        AtomExpr::Prim(p) => {
            let at = &mol.atoms[a];
            match p {
                AtomPrim::Element { z, aromatic } => at.z == *z && ctx.arom[a] == *aromatic,
                AtomPrim::Any => true,
                AtomPrim::Aromatic => ctx.arom[a],
                AtomPrim::Aliphatic => !ctx.arom[a],
                AtomPrim::Atomic(n) => at.z == *n,
                AtomPrim::Degree(n) => ctx.adj[a].len() as u32 == *n,
                AtomPrim::TotalConn(n) => ctx.adj[a].len() as u32 + ctx.impl_h[a] == *n,
                AtomPrim::TotalH(n) => ctx.total_h[a] == *n,
                AtomPrim::ImplH(n) => ctx.impl_h[a] == *n,
                AtomPrim::Valence(n) => ctx.valence[a] == *n,
                AtomPrim::Ring(None) | AtomPrim::RingSize(None) => ctx.ring_count[a] > 0,
                AtomPrim::Ring(Some(n)) => ctx.ring_count[a] == *n,
                AtomPrim::RingSize(Some(n)) => ctx.ring_sizes[a].contains(n),
                AtomPrim::RingConn(None) => ctx.ring_bonds[a] > 0,
                AtomPrim::RingConn(Some(n)) => ctx.ring_bonds[a] == *n,
                AtomPrim::Charge(c) => at.charge as i32 == *c,
                AtomPrim::Isotope(i) => at.isotope == Some(*i),
                AtomPrim::Recursive(q) => matches_at(q, mol, ctx, a),
            }
        }
    }
}

fn bond_matches(e: &BondExpr, mol: &Molecule, ctx: &MolContext, bi: usize) -> bool {
    match e {
        BondExpr::Default => ctx.bond_arom[bi] || mol.bonds[bi].order == BondOrder::Single,
        BondExpr::Not(x) => !bond_matches(x, mol, ctx, bi),
        BondExpr::And(v) => v.iter().all(|x| bond_matches(x, mol, ctx, bi)),
        BondExpr::Or(v) => v.iter().any(|x| bond_matches(x, mol, ctx, bi)),
        BondExpr::Prim(p) => {
            let arom = ctx.bond_arom[bi];
            let o = mol.bonds[bi].order;
            match p {
                BondPrim::Single => !arom && o == BondOrder::Single,
                BondPrim::Double => !arom && o == BondOrder::Double,
                BondPrim::Triple => !arom && o == BondOrder::Triple,
                BondPrim::Aromatic => arom,
                BondPrim::Any => true,
                BondPrim::Ring => ctx.bond_ring[bi],
            }
        }
    }
}

struct Search<'a> {
    q: &'a Smarts,
    mol: &'a Molecule,
    ctx: &'a MolContext,
    map: Vec<usize>,
    used: Vec<bool>,
    out: Vec<Vec<usize>>,
    seen: HashSet<Vec<usize>>,
    opts: MatchOptions,
    forced: Option<usize>,
    done: bool,
}

impl<'a> Search<'a> {
    fn rec(&mut self, pos: usize) {
        if self.done {
            return;
        }
        let q = self.q;
        if pos == q.order.len() {
            // component grouping
            let mut gc: HashMap<usize, usize> = HashMap::new();
            for (i, qa) in q.atoms.iter().enumerate() {
                if let Some(g) = qa.group {
                    let c = self.ctx.comp[self.map[i]];
                    if *gc.entry(g).or_insert(c) != c {
                        return;
                    }
                }
            }
            if self.opts.unique {
                let mut key = self.map.clone();
                key.sort_unstable();
                if !self.seen.insert(key) {
                    return;
                }
            }
            self.out.push(self.map.clone());
            if self.opts.max_matches > 0 && self.out.len() >= self.opts.max_matches {
                self.done = true;
            }
            return;
        }
        let qi = q.order[pos];
        let cands: Vec<usize> = if pos == 0 && self.forced.is_some() {
            vec![self.forced.unwrap()]
        } else if let Some(p) = q.parent[qi] {
            self.ctx.adj[self.map[p]].iter().map(|&(n, _)| n).collect()
        } else {
            (0..self.mol.atoms.len()).collect()
        };
        for c in cands {
            if self.used[c] || !atom_matches(&q.atoms[qi].expr, self.mol, self.ctx, c) {
                continue;
            }
            let mut ok = true;
            for &(other, bidx) in &q.back[qi] {
                let mo = self.map[other];
                match self.ctx.adj[c].iter().find(|&&(n, _)| n == mo) {
                    Some(&(_, mb)) if bond_matches(&q.bonds[bidx].expr, self.mol, self.ctx, mb) => {}
                    _ => {
                        ok = false;
                        break;
                    }
                }
            }
            if !ok {
                continue;
            }
            self.map[qi] = c;
            self.used[c] = true;
            self.rec(pos + 1);
            self.used[c] = false;
            self.map[qi] = usize::MAX;
            if self.done {
                return;
            }
        }
    }
}

fn run(q: &Smarts, mol: &Molecule, ctx: &MolContext, opts: MatchOptions, forced: Option<usize>) -> Vec<Vec<usize>> {
    if q.atoms.is_empty() || q.atoms.len() > mol.atoms.len() {
        return Vec::new();
    }
    let mut s = Search {
        q,
        mol,
        ctx,
        map: vec![usize::MAX; q.atoms.len()],
        used: vec![false; mol.atoms.len()],
        out: Vec::new(),
        seen: HashSet::new(),
        opts,
        forced,
        done: false,
    };
    s.rec(0);
    s.out
}

fn matches_at(q: &Smarts, mol: &Molecule, ctx: &MolContext, a: usize) -> bool {
    !run(q, mol, ctx, MatchOptions { unique: false, max_matches: 1 }, Some(a)).is_empty()
}

/// All matches of `query` in `mol`; entry `i` of each match is the molecule atom for query atom `i`.
pub fn find_matches(query: &Smarts, mol: &Molecule, opts: MatchOptions) -> Vec<Vec<AtomId>> {
    let ctx = MolContext::new(mol);
    run(query, mol, &ctx, opts, None)
}

/// Like [`find_matches`] with a precomputed [`MolContext`].
pub fn find_matches_ctx(query: &Smarts, mol: &Molecule, ctx: &MolContext, opts: MatchOptions) -> Vec<Vec<AtomId>> {
    run(query, mol, ctx, opts, None)
}

impl Smarts {
    pub fn parse(s: &str) -> Result<Smarts, SmartsError> {
        let mut p = Parser { b: s.as_bytes(), i: 0, atoms: Vec::new(), bonds: Vec::new(), first: usize::MAX };
        p.parse_main()?;
        let Parser { atoms, bonds, .. } = p;
        let n = atoms.len();
        let mut qadj = vec![Vec::new(); n];
        for (bi, b) in bonds.iter().enumerate() {
            qadj[b.a].push((b.b, bi));
            qadj[b.b].push((b.a, bi));
        }
        let mut order = Vec::with_capacity(n);
        let mut parent = vec![None; n];
        let mut pos = vec![usize::MAX; n];
        for s0 in 0..n {
            if pos[s0] != usize::MAX {
                continue;
            }
            pos[s0] = order.len();
            order.push(s0);
            let mut head = order.len() - 1;
            while head < order.len() {
                let x = order[head];
                head += 1;
                for &(y, _) in &qadj[x] {
                    if pos[y] == usize::MAX {
                        pos[y] = order.len();
                        order.push(y);
                        parent[y] = Some(x);
                    }
                }
            }
        }
        let mut back = vec![Vec::new(); n];
        for (bi, b) in bonds.iter().enumerate() {
            let (late, early) = if pos[b.a] > pos[b.b] { (b.a, b.b) } else { (b.b, b.a) };
            back[late].push((early, bi));
        }
        Ok(Smarts { source: s.to_string(), atoms, bonds, order, parent, back })
    }

    pub fn matches(&self, mol: &Molecule) -> Vec<Vec<AtomId>> {
        find_matches(self, mol, MatchOptions::default())
    }

    pub fn has_match(&self, mol: &Molecule) -> bool {
        !find_matches(self, mol, MatchOptions { unique: false, max_matches: 1 }).is_empty()
    }

    /// Non-zero atom map numbers in atom order.
    pub fn atom_map_numbers(&self) -> Vec<u32> {
        self.atoms.iter().map(|a| a.map).filter(|&m| m != 0).collect()
    }
}

// ------------------------------------------------------------------ parser

enum Frame {
    Branch(Option<usize>),
    Group(Option<usize>),
}

struct Parser<'a> {
    b: &'a [u8],
    i: usize,
    atoms: Vec<QAtom>,
    bonds: Vec<QBond>,
    first: usize,
}

type R<T> = Result<T, SmartsError>;

impl<'a> Parser<'a> {
    fn err<T>(&self, msg: &str) -> R<T> {
        Err(SmartsError { pos: self.i, msg: msg.to_string() })
    }
    fn peek(&self) -> Option<u8> {
        self.b.get(self.i).copied()
    }
    fn peek_at(&self, k: usize) -> Option<u8> {
        self.b.get(self.i + k).copied()
    }
    fn num(&mut self) -> Option<u32> {
        let st = self.i;
        while matches!(self.peek(), Some(c) if c.is_ascii_digit()) {
            self.i += 1;
        }
        if st == self.i {
            None
        } else {
            std::str::from_utf8(&self.b[st..self.i]).ok()?.parse().ok()
        }
    }

    fn parse_main(&mut self) -> R<()> {
        let mut prev: Option<usize> = None;
        let mut pending: Option<BondExpr> = None;
        let mut stack: Vec<Frame> = Vec::new();
        let mut rings: HashMap<u32, (usize, Option<BondExpr>)> = HashMap::new();
        let mut next_group = 0usize;
        let mut cur_group: Option<usize> = None;
        while let Some(c) = self.peek() {
            match c {
                b'(' => {
                    if prev.is_none() && pending.is_none() {
                        stack.push(Frame::Group(cur_group));
                        cur_group = Some(next_group);
                        next_group += 1;
                    } else {
                        stack.push(Frame::Branch(prev));
                    }
                    self.i += 1;
                }
                b')' => {
                    if pending.is_some() {
                        return self.err("dangling bond before ')'");
                    }
                    match stack.pop() {
                        Some(Frame::Branch(p)) => prev = p,
                        Some(Frame::Group(old)) => {
                            cur_group = old;
                            prev = None;
                        }
                        None => return self.err("unmatched ')'"),
                    }
                    self.i += 1;
                }
                b'.' => {
                    if pending.is_some() {
                        return self.err("dangling bond before '.'");
                    }
                    prev = None;
                    self.i += 1;
                }
                b'0'..=b'9' | b'%' => {
                    let Some(pa) = prev else { return self.err("ring closure without atom") };
                    let n = if c == b'%' {
                        self.i += 1;
                        let d1 = self.peek().filter(|d| d.is_ascii_digit());
                        let d2 = self.peek_at(1).filter(|d| d.is_ascii_digit());
                        match (d1, d2) {
                            (Some(a), Some(b)) => {
                                self.i += 2;
                                ((a - b'0') * 10 + (b - b'0')) as u32
                            }
                            _ => return self.err("'%' needs two digits"),
                        }
                    } else {
                        self.i += 1;
                        (c - b'0') as u32
                    };
                    let spec = pending.take();
                    if let Some((oa, ospec)) = rings.remove(&n) {
                        let e = ospec.or(spec).unwrap_or(BondExpr::Default);
                        if oa == pa {
                            return self.err("ring closure to same atom");
                        }
                        self.bonds.push(QBond { a: oa, b: pa, expr: e });
                    } else {
                        rings.insert(n, (pa, spec));
                    }
                }
                b'-' | b'=' | b'#' | b':' | b'~' | b'@' | b'!' | b'/' | b'\\' => {
                    if pending.is_some() {
                        return self.err("two bond expressions in a row");
                    }
                    pending = Some(self.bond_low()?);
                }
                _ => {
                    let expr_map = self.parse_atom()?;
                    let idx = self.atoms.len();
                    self.atoms.push(QAtom { expr: expr_map.0, map: expr_map.1, group: cur_group });
                    if let Some(p) = prev {
                        let e = pending.take().unwrap_or(BondExpr::Default);
                        self.bonds.push(QBond { a: p, b: idx, expr: e });
                    } else if pending.is_some() {
                        return self.err("bond before first atom of component");
                    }
                    prev = Some(idx);
                }
            }
        }
        if !stack.is_empty() {
            return self.err("unclosed '('");
        }
        if !rings.is_empty() {
            return self.err("unclosed ring bond");
        }
        if pending.is_some() {
            return self.err("dangling bond at end");
        }
        if self.atoms.is_empty() {
            return self.err("empty SMARTS");
        }
        Ok(())
    }

    // ---- bonds
    fn is_bond_char(c: u8) -> bool {
        matches!(c, b'-' | b'=' | b'#' | b':' | b'~' | b'@' | b'!' | b'/' | b'\\')
    }
    fn bond_low(&mut self) -> R<BondExpr> {
        let mut parts = vec![self.bond_or()?];
        while self.peek() == Some(b';') {
            self.i += 1;
            parts.push(self.bond_or()?);
        }
        Ok(if parts.len() == 1 { parts.pop().unwrap() } else { BondExpr::And(parts) })
    }
    fn bond_or(&mut self) -> R<BondExpr> {
        let mut parts = vec![self.bond_and()?];
        while self.peek() == Some(b',') {
            self.i += 1;
            parts.push(self.bond_and()?);
        }
        Ok(if parts.len() == 1 { parts.pop().unwrap() } else { BondExpr::Or(parts) })
    }
    fn bond_and(&mut self) -> R<BondExpr> {
        let mut parts = vec![self.bond_not()?];
        loop {
            match self.peek() {
                Some(b'&') => {
                    self.i += 1;
                    parts.push(self.bond_not()?);
                }
                Some(c) if Self::is_bond_char(c) => parts.push(self.bond_not()?),
                _ => break,
            }
        }
        Ok(if parts.len() == 1 { parts.pop().unwrap() } else { BondExpr::And(parts) })
    }
    fn bond_not(&mut self) -> R<BondExpr> {
        let Some(c) = self.peek() else { return self.err("bond expression expected") };
        self.i += 1;
        Ok(match c {
            b'!' => BondExpr::Not(Box::new(self.bond_not()?)),
            b'-' | b'/' | b'\\' => BondExpr::Prim(BondPrim::Single),
            b'=' => BondExpr::Prim(BondPrim::Double),
            b'#' => BondExpr::Prim(BondPrim::Triple),
            b':' => BondExpr::Prim(BondPrim::Aromatic),
            b'~' => BondExpr::Prim(BondPrim::Any),
            b'@' => BondExpr::Prim(BondPrim::Ring),
            _ => {
                self.i -= 1;
                return self.err("bond primitive expected");
            }
        })
    }

    // ---- atoms
    fn parse_atom(&mut self) -> R<(AtomExpr, u32)> {
        let c = self.peek().unwrap();
        if c == b'[' {
            return self.parse_bracket();
        }
        let two = |p: &Self, a: u8, b: u8| p.peek() == Some(a) && p.peek_at(1) == Some(b);
        let prim = if two(self, b'C', b'l') {
            self.i += 2;
            AtomPrim::Element { z: 17, aromatic: false }
        } else if two(self, b'B', b'r') {
            self.i += 2;
            AtomPrim::Element { z: 35, aromatic: false }
        } else {
            self.i += 1;
            match c {
                b'*' => AtomPrim::Any,
                b'a' => AtomPrim::Aromatic,
                b'A' => AtomPrim::Aliphatic,
                b'B' | b'C' | b'N' | b'O' | b'P' | b'S' | b'F' | b'I' => {
                    let z = by_symbol(&(c as char).to_string()).map(|e| e.z).unwrap();
                    AtomPrim::Element { z, aromatic: false }
                }
                b'b' | b'c' | b'n' | b'o' | b'p' | b's' => {
                    let z = by_symbol(&(c.to_ascii_uppercase() as char).to_string()).map(|e| e.z).unwrap();
                    AtomPrim::Element { z, aromatic: true }
                }
                _ => {
                    self.i -= 1;
                    return self.err("unexpected character");
                }
            }
        };
        Ok((AtomExpr::Prim(prim), 0))
    }

    fn parse_bracket(&mut self) -> R<(AtomExpr, u32)> {
        self.i += 1; // [
        let iso = self.num();
        self.first = self.i;
        let mut e = self.atom_low()?;
        if let Some(n) = iso {
            e = AtomExpr::And(vec![AtomExpr::Prim(AtomPrim::Isotope(n as u16)), e]);
        }
        let mut map = 0;
        if self.peek() == Some(b':') {
            self.i += 1;
            map = match self.num() {
                Some(n) => n,
                None => return self.err("atom map number expected"),
            };
        }
        if self.peek() != Some(b']') {
            return self.err("expected ']'");
        }
        self.i += 1;
        Ok((e, map))
    }

    fn atom_low(&mut self) -> R<AtomExpr> {
        let mut parts = vec![self.atom_or()?];
        while self.peek() == Some(b';') {
            self.i += 1;
            parts.push(self.atom_or()?);
        }
        Ok(if parts.len() == 1 { parts.pop().unwrap() } else { AtomExpr::And(parts) })
    }
    fn atom_or(&mut self) -> R<AtomExpr> {
        let mut parts = vec![self.atom_and()?];
        while self.peek() == Some(b',') {
            self.i += 1;
            parts.push(self.atom_and()?);
        }
        Ok(if parts.len() == 1 { parts.pop().unwrap() } else { AtomExpr::Or(parts) })
    }
    fn atom_and(&mut self) -> R<AtomExpr> {
        let mut parts = vec![self.atom_not()?];
        loop {
            match self.peek() {
                None | Some(b';') | Some(b',') | Some(b']') | Some(b':') => break,
                Some(b'&') => {
                    self.i += 1;
                    parts.push(self.atom_not()?);
                }
                Some(_) => parts.push(self.atom_not()?),
            }
        }
        Ok(if parts.len() == 1 { parts.pop().unwrap() } else { AtomExpr::And(parts) })
    }
    fn atom_not(&mut self) -> R<AtomExpr> {
        if self.peek() == Some(b'!') {
            self.i += 1;
            return Ok(AtomExpr::Not(Box::new(self.atom_not()?)));
        }
        self.atom_prim()
    }

    fn atom_prim(&mut self) -> R<AtomExpr> {
        let Some(c) = self.peek() else { return self.err("unexpected end in atom") };
        let start = self.i;
        let p = |x| Ok(AtomExpr::Prim(x));
        // two-letter element symbols (e.g. Cl, Br, Na, Si)
        if c.is_ascii_uppercase() {
            if let Some(d) = self.peek_at(1).filter(|d| d.is_ascii_lowercase()) {
                let sym = format!("{}{}", c as char, d as char);
                if let Some(e) = by_symbol(&sym) {
                    self.i += 2;
                    return p(AtomPrim::Element { z: e.z, aromatic: false });
                }
            }
        }
        self.i += 1;
        match c {
            b'*' => p(AtomPrim::Any),
            b'a' if self.peek() != Some(b's') => p(AtomPrim::Aromatic),
            b'A' => p(AtomPrim::Aliphatic),
            b'#' => match self.num() {
                Some(n) => p(AtomPrim::Atomic(n as u8)),
                None => self.err("atomic number expected after '#'"),
            },
            b'0'..=b'9' => {
                self.i -= 1;
                let n = self.num().unwrap();
                p(AtomPrim::Isotope(n as u16))
            }
            b'H' if start == self.first && matches!(self.peek(), Some(b']') | Some(b':') | Some(b'+') | Some(b'-')) => {
                p(AtomPrim::Element { z: 1, aromatic: false })
            }
            b'D' => {
                let n = self.num().unwrap_or(1);
                p(AtomPrim::Degree(n))
            }
            b'X' => {
                let n = self.num().unwrap_or(1);
                p(AtomPrim::TotalConn(n))
            }
            b'H' => {
                let n = self.num().unwrap_or(1);
                p(AtomPrim::TotalH(n))
            }
            b'h' => {
                let n = self.num().unwrap_or(1);
                p(AtomPrim::ImplH(n))
            }
            b'v' => {
                let n = self.num().unwrap_or(1);
                p(AtomPrim::Valence(n))
            }
            b'R' => {
                let n = self.num();
                p(AtomPrim::Ring(n))
            }
            b'r' => {
                let n = self.num();
                p(AtomPrim::RingSize(n))
            }
            b'x' => {
                let n = self.num();
                p(AtomPrim::RingConn(n))
            }
            b'+' | b'-' => {
                let sign = if c == b'+' { 1 } else { -1 };
                if let Some(n) = self.num() {
                    p(AtomPrim::Charge(sign * n as i32))
                } else {
                    let mut k = 1;
                    while self.peek() == Some(c) {
                        self.i += 1;
                        k += 1;
                    }
                    p(AtomPrim::Charge(sign * k))
                }
            }
            b'@' => {
                while self.peek() == Some(b'@') {
                    self.i += 1;
                }
                Ok(AtomExpr::True)
            }
            b'$' => {
                if self.peek() != Some(b'(') {
                    return self.err("'(' expected after '$'");
                }
                let open = self.i + 1;
                let mut depth = 0;
                let mut j = self.i;
                loop {
                    match self.b.get(j) {
                        Some(b'(') => depth += 1,
                        Some(b')') => {
                            depth -= 1;
                            if depth == 0 {
                                break;
                            }
                        }
                        None => return self.err("unclosed '$('"),
                        _ => {}
                    }
                    j += 1;
                }
                let inner = std::str::from_utf8(&self.b[open..j]).map_err(|_| SmartsError { pos: open, msg: "bad utf8".into() })?;
                let sub = Smarts::parse(inner).map_err(|e| SmartsError { pos: open + e.pos, msg: e.msg })?;
                self.i = j + 1;
                p(AtomPrim::Recursive(Box::new(sub)))
            }
            b'b' | b'c' | b'n' | b'o' | b'p' | b's' | b'a' => {
                let two = if self.peek().is_some() {
                    let s = format!("{}{}", c as char, self.peek().unwrap() as char);
                    (s == "se" || s == "as").then_some(s)
                } else {
                    None
                };
                if let Some(s) = two {
                    self.i += 1;
                    let z = if s == "se" { 34 } else { 33 };
                    return p(AtomPrim::Element { z, aromatic: true });
                }
                let z = by_symbol(&(c.to_ascii_uppercase() as char).to_string()).map(|e| e.z).unwrap();
                p(AtomPrim::Element { z, aromatic: true })
            }
            c if c.is_ascii_uppercase() => match by_symbol(&(c as char).to_string()) {
                Some(e) => p(AtomPrim::Element { z: e.z, aromatic: false }),
                None => {
                    self.i -= 1;
                    self.err("unknown element")
                }
            },
            _ => {
                self.i -= 1;
                self.err("unexpected character in atom expression")
            }
        }
    }
}
