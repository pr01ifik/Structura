//! Éditeur de structures : barre d'outils, outils atomes / liaisons / cycles, gomme, clavier.

use egui::{Color32, CornerRadius, Painter, Pos2, Rect, RichText, Sense, Shape, Stroke, StrokeKind, Ui};
use std::f64::consts::PI;
use structura_core::{Atom, BondOrder, BondStereo, Molecule, Vec2};

use super::render::{hit_atom, Xf};
use super::{BondTool, Drag, Hover, Mode, RingTpl, Tool};
use crate::app::{StructuraApp, ToastKind};
use crate::document::Piece;
use crate::theme::{self, Colors};

const BOND_LEN: f64 = 1.5;
/// Étirement maximal d'une liaison lors d'un déplacement manuel, relatif à la somme des rayons
/// covalents des deux éléments (au-delà, ce n'est plus chimique). Unités du canevas ≈ Å.
const MAX_STRETCH: f64 = 1.3;

fn max_bond_len(za: u8, zb: u8) -> f64 {
    let r = |z: u8| match structura_core::element(z).covalent_radius {
        r if r > 0.0 => r,
        _ => BOND_LEN / 2.0, // atome factice / groupe R
    };
    (r(za) + r(zb)) * MAX_STRETCH
}

// ------------------------------------------------------------------ géométrie

fn angle_diff(a: f64, b: f64) -> f64 {
    let mut d = (a - b) % (2.0 * PI);
    if d > PI {
        d -= 2.0 * PI;
    }
    if d < -PI {
        d += 2.0 * PI;
    }
    d.abs()
}

/// Direction libre (angle en radians) pour un nouvel atome lié à `a`.
pub fn free_angle(m: &Molecule, a: usize) -> f64 {
    let p = m.atoms[a].pos;
    let nb: Vec<f64> = m
        .neighbors(a)
        .into_iter()
        .map(|n| {
            let d = m.atoms[n].pos.sub(p);
            d.y.atan2(d.x)
        })
        .collect();
    let crowd = |ang: f64| -> f64 {
        let t = Vec2::new(p.x + BOND_LEN * ang.cos(), p.y + BOND_LEN * ang.sin());
        let mut pen = 0.0;
        for (i, o) in m.atoms.iter().enumerate() {
            if i != a && o.pos.sub(t).len() < 1.0 {
                pen += 200.0;
            }
        }
        pen
    };
    let mut cands: Vec<f64> = Vec::new();
    match nb.len() {
        0 => return PI / 6.0,
        1 => {
            cands.push(nb[0] + 2.0 * PI / 3.0);
            cands.push(nb[0] - 2.0 * PI / 3.0);
        }
        _ => {
            for k in 0..24 {
                cands.push(k as f64 * PI / 12.0);
            }
        }
    }
    let mut best = cands[0];
    let mut best_score = f64::NEG_INFINITY;
    for c in cands {
        let gap = nb.iter().map(|n| angle_diff(c, *n)).fold(f64::INFINITY, f64::min).to_degrees();
        // préférence légère pour aller vers la droite (zigzag lisible)
        let score = gap.min(150.0) - crowd(c) + 0.5 * c.cos() + 0.01 * c.sin();
        if score > best_score {
            best_score = score;
            best = c;
        }
    }
    best
}

fn snap_end(start: Vec2, end: Vec2) -> Vec2 {
    let d = end.sub(start);
    let ang = d.y.atan2(d.x);
    let step = PI / 6.0;
    let s = (ang / step).round() * step;
    Vec2::new(start.x + BOND_LEN * s.cos(), start.y + BOND_LEN * s.sin())
}

fn tpl_info(t: RingTpl) -> (usize, Vec<u8>, bool) {
    match t {
        RingTpl::Cyclopropane => (3, vec![6; 3], false),
        RingTpl::Cyclobutane => (4, vec![6; 4], false),
        RingTpl::Cyclopentane => (5, vec![6; 5], false),
        RingTpl::Cyclohexane => (6, vec![6; 6], false),
        RingTpl::Benzene => (6, vec![6; 6], true),
        RingTpl::Pyranose => (6, vec![6, 6, 8, 6, 6, 6], false),
        RingTpl::Furanose => (5, vec![6, 6, 8, 6, 6], false),
    }
}

pub enum Anchor {
    Free(Vec2),
    Atom(usize),
    Bond(usize, usize),
}

fn has_double(m: &Molecule, a: usize) -> bool {
    m.bonds_of(a).any(|(_, b)| matches!(b.order, BondOrder::Double | BondOrder::Triple))
}

/// Ajoute un cycle régulier à la molécule selon l'ancrage.
pub fn add_ring(m: &mut Molecule, tpl: RingTpl, anchor: Anchor) {
    let (n, zs, benz) = tpl_info(tpl);
    let nf = n as f64;
    let r = BOND_LEN / (2.0 * (PI / nf).sin());
    let apothem = BOND_LEN / (2.0 * (PI / nf).tan());
    let (center, a0, step, existing): (Vec2, f64, f64, Vec<usize>) = match anchor {
        Anchor::Free(c) => (c, PI / 2.0, 2.0 * PI / nf, vec![]),
        Anchor::Atom(a) => {
            let ang = free_angle(m, a);
            let p = m.atoms[a].pos;
            let c = Vec2::new(p.x + r * ang.cos(), p.y + r * ang.sin());
            (c, ang + PI, 2.0 * PI / nf, vec![a])
        }
        Anchor::Bond(a, b) => {
            let (pa, pb) = (m.atoms[a].pos, m.atoms[b].pos);
            let mid = Vec2::new((pa.x + pb.x) / 2.0, (pa.y + pb.y) / 2.0);
            let d = pb.sub(pa);
            let l = d.len().max(1e-9);
            let mut nrm = Vec2::new(-d.y / l, d.x / l);
            let mut score = 0.0;
            for (i, at) in m.atoms.iter().enumerate() {
                if i != a && i != b {
                    let v = at.pos.sub(mid);
                    score += (v.x * nrm.x + v.y * nrm.y).signum();
                }
            }
            if score > 0.0 {
                nrm = nrm.scale(-1.0);
            }
            let c = mid.add(nrm.scale(apothem));
            let ang_a = (pa.y - c.y).atan2(pa.x - c.x);
            let ang_b = (pb.y - c.y).atan2(pb.x - c.x);
            let mut diff = ang_b - ang_a;
            while diff > PI {
                diff -= 2.0 * PI;
            }
            while diff < -PI {
                diff += 2.0 * PI;
            }
            (c, ang_a, diff.signum() * 2.0 * PI / nf, vec![a, b])
        }
    };
    let mut idx: Vec<usize> = Vec::with_capacity(n);
    for k in 0..n {
        if k < existing.len() {
            idx.push(existing[k]);
        } else {
            let ang = a0 + k as f64 * step;
            let at = Atom::new(zs[k]).at(center.x + r * ang.cos(), center.y + r * ang.sin());
            idx.push(m.add_atom(at));
        }
    }
    for k in 0..n {
        let (u, v) = (idx[k], idx[(k + 1) % n]);
        if m.bond_between(u, v).is_some() {
            continue;
        }
        let dbl = benz && m.atoms[u].z == 6 && m.atoms[v].z == 6 && !has_double(m, u) && !has_double(m, v);
        m.add_bond(u, v, if dbl { BondOrder::Double } else { BondOrder::Single });
    }
}

fn apply_bond_tool(m: &mut Molecule, a: usize, b: usize, tool: BondTool) {
    let Some(bi) = m.bond_between(a, b) else { return };
    let cur = m.bonds[bi].clone();
    match tool {
        BondTool::Single | BondTool::Double | BondTool::Triple => {
            let want = match tool {
                BondTool::Single => BondOrder::Single,
                BondTool::Double => BondOrder::Double,
                _ => BondOrder::Triple,
            };
            m.bonds[bi].stereo = BondStereo::None;
            m.bonds[bi].order = if cur.order == want || cur.order == BondOrder::Aromatic {
                match cur.order {
                    BondOrder::Single => BondOrder::Double,
                    BondOrder::Double => BondOrder::Triple,
                    _ => BondOrder::Single,
                }
            } else {
                want
            };
        }
        BondTool::Wedge | BondTool::Hash => {
            let (first, second) = if tool == BondTool::Wedge {
                (BondStereo::Up, BondStereo::Down)
            } else {
                (BondStereo::Down, BondStereo::Up)
            };
            m.bonds[bi].order = BondOrder::Single;
            m.bonds[bi].stereo = if cur.stereo == BondStereo::None {
                first
            } else if cur.stereo == first {
                second
            } else {
                BondStereo::None
            };
        }
    }
}

fn order_of(tool: BondTool) -> BondOrder {
    match tool {
        BondTool::Double => BondOrder::Double,
        BondTool::Triple => BondOrder::Triple,
        _ => BondOrder::Single,
    }
}

fn stereo_of(tool: BondTool) -> BondStereo {
    match tool {
        BondTool::Wedge => BondStereo::Up,
        BondTool::Hash => BondStereo::Down,
        _ => BondStereo::None,
    }
}

// ------------------------------------------------------------------ actions sur l'état

type EditFn = Box<dyn FnOnce(&mut Molecule)>;

/// Modification (sur une molécule) produite par un outil sur la cible survolée.
pub fn edit_for(tool: Tool, h: Hover) -> Option<EditFn> {
    match (tool, h) {
        (Tool::Atom(z), Hover::Atom(_, a)) => Some(Box::new(move |m: &mut Molecule| {
            if let Some(at) = m.atoms.get_mut(a) {
                at.z = z;
                at.label = None;
                at.aromatic = false;
                at.explicit_h = None;
            }
        })),
        (Tool::Bond(bt), Hover::Atom(_, a)) => Some(Box::new(move |m: &mut Molecule| {
            let ang = free_angle(m, a);
            let pos = m.atoms[a].pos;
            let n = m.add_atom(Atom::new(6).at(pos.x + BOND_LEN * ang.cos(), pos.y + BOND_LEN * ang.sin()));
            let bi = m.add_bond(a, n, order_of(bt));
            m.bonds[bi].stereo = stereo_of(bt);
        })),
        (Tool::Bond(bt), Hover::Bond(_, b)) => Some(Box::new(move |m: &mut Molecule| {
            if let Some(bd) = m.bonds.get(b).cloned() {
                apply_bond_tool(m, bd.a, bd.b, bt);
            }
        })),
        (Tool::Ring(t), Hover::Atom(_, a)) => Some(Box::new(move |m: &mut Molecule| add_ring(m, t, Anchor::Atom(a)))),
        (Tool::Ring(t), Hover::Bond(_, b)) => Some(Box::new(move |m: &mut Molecule| {
            if let Some(bd) = m.bonds.get(b).cloned() {
                add_ring(m, t, Anchor::Bond(bd.a, bd.b));
            }
        })),
        (Tool::Charge(d), Hover::Atom(_, a)) => Some(Box::new(move |m: &mut Molecule| {
            if let Some(at) = m.atoms.get_mut(a) {
                at.charge = (at.charge + d).clamp(-4, 4);
            }
        })),
        _ => None,
    }
}

impl StructuraApp {
    fn new_atom_piece(&mut self, z: u8, at: Vec2) -> u64 {
        let mut m = Molecule::new("");
        m.add_atom(Atom::new(z).at(at.x, at.y));
        let id = self.doc.add_molecule(m);
        self.active = Some(id);
        id
    }

    fn tool_atom_z(&self) -> u8 {
        match self.tool {
            Tool::Atom(z) => z,
            _ => 6,
        }
    }

    /// Refus d'une modification illégale : toast rouge + clignotement des atomes fautifs.
    pub fn refuse_edit(&mut self, pid: u64, issues: &[structura_core::valence::ValenceIssue]) {
        let lang = crate::i18n::get();
        if let Some(i) = issues.first() {
            let extra = if issues.len() > 1 { format!(" (+{})", issues.len() - 1) } else { String::new() };
            self.toast(ToastKind::Err, format!("{}{}", i.message(lang), extra));
        }
        for i in issues {
            self.bad_flash.push((pid, i.atom, self.now));
        }
    }

    /// Applique une édition à une pièce uniquement si elle respecte les valences.
    /// L'étape d'annulation n'est créée qu'en cas de succès.
    pub fn guarded_edit(&mut self, pid: u64, f: impl FnOnce(&mut Molecule)) -> bool {
        let Some(p) = self.doc.piece(pid) else { return false };
        let mut trial = p.molecule.clone();
        match trial.try_edit(f) {
            Ok(()) => {
                self.checkpoint();
                if let Some(p) = self.doc.piece_mut(pid) {
                    p.molecule = trial;
                }
                true
            }
            Err(iss) => {
                self.refuse_edit(pid, &iss);
                false
            }
        }
    }

    /// Atomes qui deviendraient illégaux si l'outil courant était appliqué sous le curseur.
    pub fn illegal_preview(&self) -> Vec<(u64, usize)> {
        if self.mode != Mode::Structure {
            return vec![];
        }
        let pid = match self.hover {
            Hover::Atom(p, _) | Hover::Bond(p, _) => p,
            _ => return vec![],
        };
        let Some(f) = edit_for(self.tool, self.hover) else { return vec![] };
        let Some(pc) = self.doc.piece(pid) else { return vec![] };
        let mut t = pc.molecule.clone();
        match t.try_edit(f) {
            Ok(()) => vec![],
            Err(v) => v.into_iter().map(|i| (pid, i.atom)).collect(),
        }
    }

    pub fn fix_active(&mut self) {
        if self.active.map(|a| self.doc.piece(a).is_none()).unwrap_or(false) {
            self.active = self.doc.pieces.first().map(|p| p.id);
        }
    }

    pub fn erase_atom(&mut self, pid: u64, a: usize) {
        self.checkpoint();
        if let Some(p) = self.doc.piece_mut(pid) {
            p.remove_atom(a);
        }
        self.sel.retain(|(p, _)| *p != pid);
        self.doc.normalize_piece(pid);
        self.hover = Hover::None;
        self.fix_active();
    }

    /// Fusionne la pièce `from` dans `into` ; renvoie le décalage d'indices.
    fn merge_pieces(&mut self, into: u64, from: u64) -> Option<usize> {
        let src = self.doc.piece(from)?.clone();
        let off = {
            let dst = self.doc.piece_mut(into)?;
            let off = dst.molecule.merge(&src.molecule);
            for mut port in src.ports.clone() {
                port.attach += off;
                for l in &mut port.leaving {
                    *l += off;
                }
                dst.ports.push(port);
            }
            off
        };
        self.doc.remove_piece(from);
        self.sel.retain(|(p, _)| *p != from);
        Some(off)
    }

    // ------------------------------------------------------------ clic

    pub fn on_click(&mut self, xf: &Xf, p: Pos2, shift: bool) {
        let h = self.pick(xf, p);
        if self.mode == Mode::Lego {
            self.lego_click(h);
            return;
        }
        let world = xf.to_world(p);
        match (self.tool, h) {
            (Tool::Select, Hover::Atom(pid, a)) => {
                if shift {
                    if !self.sel.remove(&(pid, a)) {
                        self.sel.insert((pid, a));
                    }
                } else {
                    self.sel.clear();
                    self.sel.insert((pid, a));
                }
                self.active = Some(pid);
            }
            (Tool::Select, Hover::Bond(pid, b)) => {
                if !shift {
                    self.sel.clear();
                }
                if let Some(bd) = self.doc.piece(pid).and_then(|pc| pc.molecule.bonds.get(b)) {
                    self.sel.insert((pid, bd.a));
                    self.sel.insert((pid, bd.b));
                }
                self.active = Some(pid);
            }
            (Tool::Select, _) => {
                if !shift {
                    self.sel.clear();
                }
            }
            (Tool::Atom(z), Hover::None) => {
                self.checkpoint();
                self.new_atom_piece(z, world);
            }
            (Tool::Bond(_), Hover::None) => {
                self.checkpoint();
                self.new_atom_piece(6, world);
            }
            (Tool::Ring(t), Hover::None) => {
                self.checkpoint();
                let mut m = Molecule::new("");
                add_ring(&mut m, t, Anchor::Free(world));
                let id = self.doc.add_molecule(m);
                self.active = Some(id);
            }
            (tool, Hover::Atom(pid, _)) | (tool, Hover::Bond(pid, _)) if edit_for(tool, h).is_some() => {
                if let Some(f) = edit_for(tool, h) {
                    if self.guarded_edit(pid, f) {
                        self.active = Some(pid);
                    }
                }
            }
            (Tool::Erase, Hover::Atom(pid, a)) => self.erase_atom(pid, a),
            (Tool::Erase, Hover::Bond(pid, b)) => {
                self.checkpoint();
                if let Some(pc) = self.doc.piece_mut(pid) {
                    if b < pc.molecule.bonds.len() {
                        pc.molecule.remove_bond(b);
                    }
                }
                self.doc.normalize_piece(pid);
                self.fix_active();
            }
            _ => {}
        }
    }

    // ------------------------------------------------------------ glisser

    pub fn begin_drag(&mut self, xf: &Xf, origin: Pos2, shift: bool) {
        let h = self.pick(xf, origin);
        if self.mode == Mode::Lego {
            self.drag = match h {
                Hover::Atom(pid, _) | Hover::Bond(pid, _) | Hover::Piece(pid) => {
                    self.checkpoint();
                    self.active = Some(pid);
                    Drag::MovePiece(pid)
                }
                Hover::Stud(..) => Drag::None,
                Hover::None => Drag::Pan,
            };
            return;
        }
        match self.tool {
            Tool::Select => match h {
                Hover::Atom(pid, a) => {
                    if !self.sel.contains(&(pid, a)) {
                        if !shift {
                            self.sel.clear();
                        }
                        self.sel.insert((pid, a));
                    }
                    self.checkpoint();
                    self.active = Some(pid);
                    self.drag = Drag::MoveAtoms;
                }
                Hover::Bond(pid, b) => {
                    if let Some(bd) = self.doc.piece(pid).and_then(|pc| pc.molecule.bonds.get(b)).cloned() {
                        if !self.sel.contains(&(pid, bd.a)) || !self.sel.contains(&(pid, bd.b)) {
                            if !shift {
                                self.sel.clear();
                            }
                            self.sel.insert((pid, bd.a));
                            self.sel.insert((pid, bd.b));
                        }
                        self.checkpoint();
                        self.active = Some(pid);
                        self.drag = Drag::MoveAtoms;
                    }
                }
                _ => {
                    if !shift {
                        self.sel.clear();
                    }
                    self.drag = Drag::Marquee(origin);
                }
            },
            Tool::Atom(_) | Tool::Bond(_) => match h {
                Hover::Atom(pid, a) => {
                    self.active = Some(pid);
                    self.drag = Drag::BondFromAtom { piece: pid, atom: a };
                }
                Hover::None => {
                    self.drag = Drag::BondNew { start: xf.to_world(origin) };
                }
                _ => {}
            },
            _ => {}
        }
    }

    pub fn update_drag(&mut self, xf: &Xf, _p: Pos2, delta: egui::Vec2) {
        let d = Vec2::new((delta.x / xf.scale) as f64, (-delta.y / xf.scale) as f64);
        match self.drag.clone() {
            Drag::Pan => {
                self.view.center = self.view.center.sub(d);
            }
            Drag::MoveAtoms => {
                let sel: Vec<(u64, usize)> = self.sel.iter().copied().collect();
                for &(pid, a) in &sel {
                    let in_sel = |pp: u64, x: usize| sel.contains(&(pp, x));
                    if let Some(pc) = self.doc.piece_mut(pid) {
                        let m = &mut pc.molecule;
                        let Some((old, za)) = m.atoms.get(a).map(|x| (x.pos, x.z)) else { continue };
                        let mut np = old.add(d);
                        // Une liaison ne peut pas s'étirer au-delà de MAX_STRETCH × la somme des rayons
                        // covalents : on ramène l'atome sur le cercle autorisé autour de son voisin fixe.
                        for nb in m.neighbors(a) {
                            if in_sel(pid, nb) {
                                continue;
                            }
                            let Some((c, zb)) = m.atoms.get(nb).map(|x| (x.pos, x.z)) else { continue };
                            let v = np.sub(c);
                            let l = v.len();
                            let max = max_bond_len(za, zb);
                            if l > max {
                                np = c.add(v.scale(max / l));
                            }
                        }
                        m.atoms[a].pos = np;
                    }
                }
            }
            Drag::MovePiece(pid) => {
                if let Some(pc) = self.doc.piece_mut(pid) {
                    pc.translate(d);
                }
            }
            _ => {}
        }
    }

    pub fn end_drag(&mut self, xf: &Xf, p: Pos2, shift: bool) {
        let _ = shift;
        match self.drag.clone() {
            Drag::Marquee(start) => {
                let r = Rect::from_two_pos(start, p);
                if r.width() > 3.0 || r.height() > 3.0 {
                    for pc in &self.doc.pieces {
                        for (i, at) in pc.molecule.atoms.iter().enumerate() {
                            if r.contains(xf.to_screen(at.pos)) {
                                self.sel.insert((pc.id, i));
                            }
                        }
                    }
                }
            }
            Drag::BondFromAtom { piece, atom } => {
                let target = self.pick(xf, p);
                let bt = match self.tool {
                    Tool::Bond(b) => b,
                    _ => BondTool::Single,
                };
                let z = self.tool_atom_z();
                let start_world = self.doc.piece(piece).and_then(|pc| pc.molecule.atoms.get(atom)).map(|a| a.pos);
                match (target, start_world) {
                    (Hover::Atom(p2, a2), Some(_)) if p2 == piece && a2 != atom => {
                        self.guarded_edit(piece, move |m| {
                            let bi = m.add_bond(atom, a2, order_of(bt));
                            m.bonds[bi].stereo = stereo_of(bt);
                        });
                    }
                    (Hover::Atom(p2, a2), Some(_)) if p2 != piece => {
                        let (Some(pa), Some(pb)) = (self.doc.piece(piece), self.doc.piece(p2)) else { return };
                        let (mut trial, other) = (pa.molecule.clone(), pb.molecule.clone());
                        let r = trial.try_edit(|m| {
                            let off = m.merge(&other);
                            m.add_bond(atom, a2 + off, order_of(bt));
                        });
                        match r {
                            Ok(()) => {
                                self.checkpoint();
                                if let Some(off) = self.merge_pieces(piece, p2) {
                                    if let Some(pc) = self.doc.piece_mut(piece) {
                                        let bi = pc.molecule.add_bond(atom, a2 + off, order_of(bt));
                                        pc.molecule.bonds[bi].stereo = stereo_of(bt);
                                    }
                                }
                            }
                            Err(iss) => self.refuse_edit(piece, &iss),
                        }
                    }
                    (_, Some(sw)) => {
                        let sp = xf.to_screen(sw);
                        if sp.distance(p) > 12.0 {
                            let end = snap_end(sw, xf.to_world(p));
                            self.guarded_edit(piece, move |m| {
                                let n = m.add_atom(Atom::new(z).at(end.x, end.y));
                                let bi = m.add_bond(atom, n, order_of(bt));
                                m.bonds[bi].stereo = stereo_of(bt);
                            });
                        }
                    }
                    _ => {}
                }
            }
            Drag::BondNew { start } => {
                let sp = xf.to_screen(start);
                if sp.distance(p) > 12.0 {
                    let bt = match self.tool {
                        Tool::Bond(b) => b,
                        _ => BondTool::Single,
                    };
                    let z = self.tool_atom_z();
                    let end = snap_end(start, xf.to_world(p));
                    let mut m = Molecule::new("");
                    let a = m.add_atom(Atom::new(z).at(start.x, start.y));
                    let b = m.add_atom(Atom::new(z).at(end.x, end.y));
                    let bi = m.add_bond(a, b, order_of(bt));
                    m.bonds[bi].stereo = stereo_of(bt);
                    self.checkpoint();
                    let id = self.doc.add_molecule(m);
                    self.active = Some(id);
                }
            }
            _ => {}
        }
    }

    pub fn paint_drag_preview(&self, painter: &Painter, xf: &Xf, ptr: Option<Pos2>, c: &Colors) {
        let Some(p) = ptr else { return };
        match &self.drag {
            Drag::Marquee(start) => {
                let r = Rect::from_two_pos(*start, p);
                painter.rect_filled(r, CornerRadius::same(3), c.accent.gamma_multiply(0.12));
                painter.rect_stroke(r, CornerRadius::same(3), Stroke::new(1.0, c.accent), StrokeKind::Inside);
            }
            Drag::BondFromAtom { piece, atom } => {
                if let Some(a) = self.doc.piece(*piece).and_then(|pc| pc.molecule.atoms.get(*atom)) {
                    let sp = xf.to_screen(a.pos);
                    let target = self.pick(xf, p);
                    let end = match target {
                        Hover::Atom(p2, a2) if !(p2 == *piece && a2 == *atom) => self
                            .doc
                            .piece(p2)
                            .and_then(|pc| pc.molecule.atoms.get(a2))
                            .map(|x| xf.to_screen(x.pos))
                            .unwrap_or(p),
                        _ => xf.to_screen(snap_end(a.pos, xf.to_world(p))),
                    };
                    painter.line_segment([sp, end], Stroke::new(2.5, c.accent));
                    painter.circle_stroke(end, 6.0, Stroke::new(2.0, c.accent));
                }
            }
            Drag::BondNew { start } => {
                let sp = xf.to_screen(*start);
                let end = xf.to_screen(snap_end(*start, xf.to_world(p)));
                painter.line_segment([sp, end], Stroke::new(2.5, c.accent));
                painter.circle_filled(sp, 3.5, c.accent);
                painter.circle_stroke(end, 6.0, Stroke::new(2.0, c.accent));
            }
            _ => {}
        }
        let _ = Shape::Noop;
    }

    pub fn tool_hint(&self) -> String {
        if self.mode == Mode::Lego {
            return if self.pending_port.is_some() {
                crate::i18n::tr("Cliquez sur un plot compatible d'une autre pièce pour assembler (Échap pour annuler)").into()
            } else {
                crate::i18n::tr("Mode Lego : cliquez un plot, puis un plot compatible ; glissez pour déplacer une pièce").into()
            };
        }
        match self.tool {
            Tool::Select => crate::i18n::tr("Sélection : glissez pour sélectionner ou déplacer · double-clic = molécule entière").into(),
            Tool::Atom(_) => crate::i18n::tr("Atome : cliquez un atome pour le remplacer, le vide pour en créer un, glissez pour tracer une liaison").into(),
            Tool::Bond(_) => crate::i18n::tr("Liaison : cliquez un atome pour prolonger, une liaison pour changer son ordre, glissez pour tracer").into(),
            Tool::Ring(_) => crate::i18n::tr("Cycle : cliquez le vide, un atome ou une liaison (fusion)").into(),
            Tool::Charge(_) => crate::i18n::tr("Charge : cliquez un atome").into(),
            Tool::Erase => crate::i18n::tr("Gomme : cliquez un atome ou une liaison").into(),
        }
    }

    // ------------------------------------------------------------ clavier

    pub fn editor_keys(&mut self, ctx: &egui::Context) {
        use egui::Key;
        let pressed = |k: Key| ctx.input(|i| i.key_pressed(k) && !i.modifiers.command && !i.modifiers.alt);
        if pressed(Key::Delete) || pressed(Key::Backspace) {
            self.delete_selection();
            return;
        }
        if self.mode != Mode::Structure {
            return;
        }
        match self.hover {
            Hover::Atom(pid, a) => {
                let table = [
                    (Key::C, 6u8),
                    (Key::N, 7),
                    (Key::O, 8),
                    (Key::S, 16),
                    (Key::P, 15),
                    (Key::F, 9),
                    (Key::I, 53),
                    (Key::H, 1),
                    (Key::B, 35),
                    (Key::L, 17),
                ];
                for (k, z) in table {
                    if pressed(k) {
                        self.guarded_edit(pid, move |m| {
                            if let Some(at) = m.atoms.get_mut(a) {
                                at.z = z;
                                at.label = None;
                                at.explicit_h = None;
                                at.aromatic = false;
                            }
                        });
                        return;
                    }
                }
                let dq = if pressed(Key::Plus) || pressed(Key::Equals) {
                    1
                } else if pressed(Key::Minus) {
                    -1
                } else {
                    0
                };
                if dq != 0 {
                    self.guarded_edit(pid, move |m| {
                        if let Some(at) = m.atoms.get_mut(a) {
                            at.charge = (at.charge + dq).clamp(-4, 4);
                        }
                    });
                }
            }
            Hover::Bond(pid, b) => {
                for (k, bt) in [(Key::Num1, BondTool::Single), (Key::Num2, BondTool::Double), (Key::Num3, BondTool::Triple)] {
                    if pressed(k) {
                        self.guarded_edit(pid, move |m| {
                            if let Some(bd) = m.bonds.get_mut(b) {
                                bd.order = order_of(bt);
                                bd.stereo = BondStereo::None;
                            }
                        });
                        return;
                    }
                }
            }
            _ => {}
        }
    }

    // ------------------------------------------------------------ barre d'outils

    pub fn toolbar_ui(&mut self, ui: &mut Ui) {
        let c = theme::colors_of(ui);
        ui.spacing_mut().item_spacing = egui::vec2(2.0, 2.0);
        egui::ScrollArea::vertical().id_salt("toolbar_scroll").auto_shrink([false, false]).show(ui, |ui| {
            if self.mode == Mode::ThreeD {
                ui.add_space(4.0);
                ui.label(RichText::new("🧊").size(22.0));
                ui.label(RichText::new("3D").size(11.0).color(c.text_dim));
                ui.add_space(8.0);
            } else if self.mode == Mode::Lego {
                ui.add_space(4.0);
                ui.label(RichText::new("🧱").size(22.0));
                ui.label(RichText::new(crate::i18n::tr("Mode\nLego")).size(11.0).color(c.text_dim));
                ui.add_space(8.0);
            } else {
                self.tools_section(ui, &c);
            }
            ui.add_space(6.0);
            ui.separator();
            ui.add_space(4.0);
            ui.horizontal_wrapped(|ui| {
                if icon_button(ui, false, crate::i18n::tr("Annuler (Ctrl+Z)"), |p, r, col| text_icon(p, r, col, "↶")).clicked() {
                    self.undo();
                }
                if icon_button(ui, false, crate::i18n::tr("Rétablir (Maj+Ctrl+Z)"), |p, r, col| text_icon(p, r, col, "↷")).clicked() {
                    self.redo();
                }
                if icon_button(ui, false, crate::i18n::tr("Nettoyer 2D"), |p, r, col| text_icon(p, r, col, "✨")).clicked() {
                    self.clean_2d();
                }
                if icon_button(ui, false, crate::i18n::tr("Ajuster à la vue (F)"), |p, r, col| text_icon(p, r, col, "⤢")).clicked() {
                    self.fit_request = true;
                }
                if icon_button(ui, false, crate::i18n::tr("Détecter les ports (Lego)"), |p, r, col| text_icon(p, r, col, "🔌")).clicked() {
                    self.detect_ports_active();
                }
                if icon_button(ui, false, crate::i18n::tr("Supprimer la sélection"), |p, r, col| text_icon(p, r, col, "🗑")).clicked() {
                    self.delete_selection();
                }
            });
        });
    }

    fn tools_section(&mut self, ui: &mut Ui, _c: &Colors) {
        ui.add_space(2.0);
        let mut set = None;
        ui.horizontal_wrapped(|ui| {
            let sel = self.tool == Tool::Select;
            if icon_button(ui, sel, crate::i18n::tr("Sélection / déplacement"), |p, r, col| {
                let c = r.center();
                let pts = vec![
                    c + egui::vec2(-5.0, -8.0),
                    c + egui::vec2(-5.0, 7.0),
                    c + egui::vec2(-1.5, 3.5),
                    c + egui::vec2(1.5, 9.0),
                    c + egui::vec2(3.8, 8.0),
                    c + egui::vec2(1.2, 2.6),
                    c + egui::vec2(6.0, 2.6),
                ];
                p.add(Shape::convex_polygon(pts, col, Stroke::NONE));
            })
            .clicked()
            {
                set = Some(Tool::Select);
            }
            if icon_button(ui, self.tool == Tool::Erase, crate::i18n::tr("Gomme"), |p, r, col| {
                let rr = Rect::from_center_size(r.center(), egui::vec2(14.0, 9.0));
                p.rect_stroke(rr, CornerRadius::same(2), Stroke::new(1.8, col), StrokeKind::Inside);
                p.line_segment([rr.left_center() + egui::vec2(5.0, 0.0), rr.right_center() - egui::vec2(0.0, 0.0)], Stroke::new(1.8, col));
            })
            .clicked()
            {
                set = Some(Tool::Erase);
            }
        });
        theme::section_title(ui, crate::i18n::tr("Atomes"));
        ui.horizontal_wrapped(|ui| {
            for (sym, z) in [("C", 6u8), ("H", 1), ("N", 7), ("O", 8), ("P", 15), ("S", 16), ("F", 9), ("Cl", 17), ("Br", 35), ("I", 53)] {
                let col = super::render::atom_color(z, ui.visuals().dark_mode, ui.visuals().text_color());
                let sel = self.tool == Tool::Atom(z);
                let name = crate::i18n::element_name(structura_core::element(z));
                if icon_button(ui, sel, &format!("{} ({sym})", name), |p, r, _| {
                    p.text(r.center(), egui::Align2::CENTER_CENTER, sym, egui::FontId::proportional(15.0), col);
                })
                .clicked()
                {
                    set = Some(Tool::Atom(z));
                }
            }
            let is_other = matches!(self.tool, Tool::Atom(z) if ![6,1,7,8,15,16,9,17,35,53].contains(&z));
            if icon_button(ui, is_other, crate::i18n::tr("Tableau périodique…"), |p, r, col| {
                p.text(r.center(), egui::Align2::CENTER_CENTER, "⋯", egui::FontId::proportional(16.0), col);
            })
            .clicked()
            {
                self.dialogs.ptable = true;
            }
        });
        theme::section_title(ui, crate::i18n::tr("Liaisons"));
        ui.horizontal_wrapped(|ui| {
            for (bt, tip) in [
                (BondTool::Single, crate::i18n::tr("Liaison simple")),
                (BondTool::Double, crate::i18n::tr("Liaison double")),
                (BondTool::Triple, crate::i18n::tr("Liaison triple")),
                (BondTool::Wedge, crate::i18n::tr("Liaison en coin (vers l'avant)")),
                (BondTool::Hash, crate::i18n::tr("Liaison hachurée (vers l'arrière)")),
            ] {
                let sel = self.tool == Tool::Bond(bt);
                if icon_button(ui, sel, tip, |p, r, col| bond_icon(p, r, col, bt)).clicked() {
                    set = Some(Tool::Bond(bt));
                }
            }
        });
        theme::section_title(ui, crate::i18n::tr("Cycles"));
        ui.horizontal_wrapped(|ui| {
            for (t, n, tip) in [
                (RingTpl::Cyclopropane, 3, crate::i18n::tr("Cyclopropane")),
                (RingTpl::Cyclobutane, 4, crate::i18n::tr("Cyclobutane")),
                (RingTpl::Cyclopentane, 5, crate::i18n::tr("Cyclopentane")),
                (RingTpl::Cyclohexane, 6, crate::i18n::tr("Cyclohexane")),
                (RingTpl::Benzene, 6, crate::i18n::tr("Benzène")),
                (RingTpl::Pyranose, 6, crate::i18n::tr("Pyranose (cycle à 6 avec O)")),
                (RingTpl::Furanose, 5, crate::i18n::tr("Furanose (cycle à 5 avec O)")),
            ] {
                let sel = self.tool == Tool::Ring(t);
                if icon_button(ui, sel, tip, |p, r, col| ring_icon(p, r, col, n, t)).clicked() {
                    set = Some(Tool::Ring(t));
                }
            }
        });
        theme::section_title(ui, crate::i18n::tr("Charge"));
        ui.horizontal_wrapped(|ui| {
            if icon_button(ui, self.tool == Tool::Charge(1), crate::i18n::tr("Charge +1"), |p, r, col| text_icon(p, r, col, "⊕")).clicked() {
                set = Some(Tool::Charge(1));
            }
            if icon_button(ui, self.tool == Tool::Charge(-1), crate::i18n::tr("Charge −1"), |p, r, col| text_icon(p, r, col, "⊖")).clicked() {
                set = Some(Tool::Charge(-1));
            }
        });
        if let Some(t) = set {
            self.tool = t;
        }
    }

    pub fn periodic_table_window(&mut self, ctx: &egui::Context) {
        let mut open = true;
        let mut chosen: Option<u8> = None;
        let dark = self.dark();
        egui::Window::new(crate::i18n::tr("Tableau périodique"))
            .open(&mut open)
            .collapsible(false)
            .resizable(false)
            .anchor(egui::Align2::CENTER_CENTER, [0.0, 0.0])
            .show(ctx, |ui| {
                let mut grid: Vec<Vec<Option<&'static structura_core::ElementData>>> = vec![vec![None; 18]; 10];
                for e in structura_core::elements::ELEMENTS.iter() {
                    if e.z == 0 {
                        continue;
                    }
                    let (row, col) = if (57..=71).contains(&e.z) {
                        (8, (e.z - 57) as usize + 2)
                    } else if (89..=103).contains(&e.z) {
                        (9, (e.z - 89) as usize + 2)
                    } else if e.group >= 1 && e.group <= 18 && e.period >= 1 && e.period <= 7 {
                        (e.period as usize - 1, e.group as usize - 1)
                    } else {
                        continue;
                    };
                    if row < 10 && col < 18 {
                        grid[row][col] = Some(e);
                    }
                }
                ui.spacing_mut().item_spacing = egui::vec2(3.0, 3.0);
                for (ri, row) in grid.iter().enumerate() {
                    if ri == 7 {
                        ui.add_space(8.0);
                        continue;
                    }
                    if ri >= 8 && row.iter().all(|e| e.is_none()) {
                        continue;
                    }
                    ui.horizontal(|ui| {
                        for cell in row.iter() {
                            match cell {
                                Some(e) => {
                                    let col = Color32::from_rgb(e.cpk[0], e.cpk[1], e.cpk[2]);
                                    let fill = if dark { col.gamma_multiply(0.28) } else { theme::lighten(col, 0.65) };
                                    let btn = egui::Button::new(RichText::new(e.symbol).strong().size(13.0))
                                        .fill(fill)
                                        .min_size(egui::vec2(34.0, 30.0))
                                        .corner_radius(CornerRadius::same(5));
                                    let r = ui.add(btn).on_hover_text(format!("{} — {} (Z={})", crate::i18n::element_name(e), e.symbol, e.z));
                                    if r.clicked() {
                                        chosen = Some(e.z);
                                    }
                                }
                                None => {
                                    ui.add_space(34.0);
                                }
                            }
                        }
                    });
                }
            });
        if let Some(z) = chosen {
            self.tool = Tool::Atom(z);
            open = false;
            self.toast(ToastKind::Info, crate::i18n::trn("Outil atome : {n}", &[("n", crate::i18n::element_name(structura_core::element(z)).to_string())]));
        }
        self.dialogs.ptable = open;
    }

    /// Utilitaire pour d'autres modules : test de survol d'atome.
    #[allow(dead_code)]
    pub fn atom_at(&self, xf: &Xf, p: Pos2) -> Option<(u64, usize)> {
        for pc in self.doc.pieces.iter().rev() {
            if let Some(a) = hit_atom(&pc.molecule, xf, p, 12.0) {
                return Some((pc.id, a));
            }
        }
        None
    }
}

#[allow(dead_code)]
fn unused(_: &Piece) {}

// ------------------------------------------------------------------ icônes

fn icon_button(ui: &mut Ui, selected: bool, tip: &str, draw: impl FnOnce(&Painter, Rect, Color32)) -> egui::Response {
    let c = theme::colors_of(ui);
    let (rect, resp) = ui.allocate_exact_size(egui::vec2(28.0, 28.0), Sense::click());
    let hv = ui.ctx().animate_bool_with_time(resp.id.with("hv"), resp.hovered(), 0.12);
    let pr = ui.ctx().animate_bool_with_time(resp.id.with("pr"), resp.is_pointer_button_down_on(), 0.06);
    let bg = if selected {
        c.accent.gamma_multiply(0.30 + 0.15 * hv)
    } else {
        c.bg_card.gamma_multiply(hv * (1.0 - 0.3 * pr))
    };
    let rect = rect.shrink(1.5 * pr);
    ui.painter().rect_filled(rect, CornerRadius::same(7), bg);
    if selected {
        ui.painter().rect_stroke(rect, CornerRadius::same(7), Stroke::new(1.4, c.accent), StrokeKind::Inside);
    }
    let col = if selected { c.accent } else { c.text };
    draw(ui.painter(), rect, col);
    resp.on_hover_text(tip)
}

fn text_icon(p: &Painter, r: Rect, col: Color32, t: &str) {
    p.text(r.center(), egui::Align2::CENTER_CENTER, t, egui::FontId::proportional(16.0), col);
}

fn bond_icon(p: &Painter, r: Rect, col: Color32, bt: BondTool) {
    let c = r.center();
    let a = c + egui::vec2(-8.0, 6.0);
    let b = c + egui::vec2(8.0, -6.0);
    let d = (b - a).normalized();
    let n = egui::vec2(-d.y, d.x);
    let s = Stroke::new(1.8, col);
    match bt {
        BondTool::Single => {
            p.line_segment([a, b], s);
        }
        BondTool::Double => {
            p.line_segment([a + n * 2.5, b + n * 2.5], s);
            p.line_segment([a - n * 2.5, b - n * 2.5], s);
        }
        BondTool::Triple => {
            p.line_segment([a, b], s);
            p.line_segment([a + n * 4.0, b + n * 4.0], s);
            p.line_segment([a - n * 4.0, b - n * 4.0], s);
        }
        BondTool::Wedge => {
            p.add(Shape::convex_polygon(vec![a, b + n * 4.0, b - n * 4.0], col, Stroke::NONE));
        }
        BondTool::Hash => {
            for k in 1..=6 {
                let t = k as f32 / 6.0;
                let m = a + (b - a) * t;
                p.line_segment([m - n * (4.0 * t), m + n * (4.0 * t)], Stroke::new(1.4, col));
            }
        }
    }
}

fn ring_icon(p: &Painter, r: Rect, col: Color32, n: usize, t: RingTpl) {
    let c = r.center();
    let rad = 8.5;
    let pts: Vec<Pos2> = (0..n)
        .map(|k| {
            let ang = -std::f32::consts::FRAC_PI_2 + k as f32 * std::f32::consts::TAU / n as f32;
            c + egui::vec2(ang.cos(), ang.sin()) * rad
        })
        .collect();
    p.add(Shape::closed_line(pts.clone(), Stroke::new(1.6, col)));
    match t {
        RingTpl::Benzene => {
            p.circle_stroke(c, rad * 0.55, Stroke::new(1.3, col));
        }
        RingTpl::Pyranose | RingTpl::Furanose => {
            p.circle_filled(pts[2 % n], 3.2, Color32::from_rgb(255, 80, 80));
        }
        _ => {}
    }
}
