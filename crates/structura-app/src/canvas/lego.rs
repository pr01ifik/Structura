//! Mode Lego : tuiles colorées, plots (ports), assemblage par clic sur deux plots compatibles.

use egui::{Align2, Color32, CornerRadius, FontId, Painter, Pos2, Rect, Shape, Stroke, StrokeKind};
use structura_core::brick::SnapError;
use structura_core::{BondOrder, Molecule, Port, PortKind, Vec2};

use super::render::Xf;
use super::{rgb, Hover};
use crate::app::{StructuraApp, ToastKind};
use crate::document::{Doc, Piece};
use crate::palette::DragPayload;
use crate::theme::{self, Colors};

const NEUTRAL: [u8; 3] = [112, 128, 166];

pub fn tile_rect(piece: &Piece, xf: &Xf) -> Rect {
    let (lo, hi) = piece.bounds();
    let pad = 0.95;
    Rect::from_two_pos(
        xf.to_screen(Vec2::new(lo.x - pad, lo.y - pad)),
        xf.to_screen(Vec2::new(hi.x + pad, hi.y + pad)),
    )
}

/// Direction « vers l'extérieur » de l'atome d'attache (loin des voisins hors groupe partant).
fn outward(piece: &Piece, port: &Port) -> Vec2 {
    let m = &piece.molecule;
    let Some(at) = m.atoms.get(port.attach) else { return Vec2::new(1.0, 0.0) };
    let mut c = Vec2::default();
    let mut n = 0.0;
    for nb in m.neighbors(port.attach) {
        if port.leaving.contains(&nb) {
            continue;
        }
        c = c.add(m.atoms[nb].pos);
        n += 1.0;
    }
    if n == 0.0 {
        for nb in m.neighbors(port.attach) {
            c = c.add(m.atoms[nb].pos);
            n += 1.0;
        }
    }
    if n == 0.0 {
        return Vec2::new(0.0, 1.0);
    }
    let d = at.pos.sub(c.scale(1.0 / n));
    let l = d.len();
    if l < 1e-6 {
        Vec2::new(0.0, 1.0)
    } else {
        d.scale(1.0 / l)
    }
}

pub fn stud_pos(piece: &Piece, port_idx: usize, xf: &Xf) -> Option<Pos2> {
    let port = piece.ports.get(port_idx)?;
    let at = piece.molecule.atoms.get(port.attach)?;
    let d = outward(piece, port);
    Some(xf.to_screen(at.pos.add(d.scale(0.78))))
}

pub fn draw_tile(painter: &Painter, xf: &Xf, piece: &Piece, c: &Colors, dark: bool, hovered: bool, flash: Option<f32>) {
    let col = rgb(piece.color.unwrap_or(NEUTRAL));
    let r = tile_rect(piece, xf);
    let radius = CornerRadius::same(16);
    painter.add(
        egui::epaint::Shadow { offset: [0, 6], blur: 18, spread: 0, color: Color32::from_black_alpha(if dark { 90 } else { 34 }) }
            .as_shape(r, radius),
    );
    let a = if dark { 42 } else { 66 };
    painter.rect_filled(r, radius, Color32::from_rgba_unmultiplied(col.r(), col.g(), col.b(), if hovered { a + 22 } else { a }));
    painter.rect_stroke(
        r,
        radius,
        Stroke::new(if hovered { 2.2 } else { 1.5 }, Color32::from_rgba_unmultiplied(col.r(), col.g(), col.b(), 190)),
        StrokeKind::Inside,
    );
    // pastille du nom
    let name = piece.display_name();
    let font = FontId::proportional(12.5);
    let galley = painter.layout_no_wrap(name, font, theme::readable_on(col));
    let chip = Rect::from_min_size(
        r.left_top() + egui::vec2(12.0, -11.0),
        galley.size() + egui::vec2(16.0, 6.0),
    );
    painter.rect_filled(chip, CornerRadius::same(255), col);
    painter.galley(chip.center() - galley.size() / 2.0, galley, c.text);
    if let Some(f) = flash {
        draw_flash(painter, xf, piece, c, f);
    }
}

pub fn draw_flash(painter: &Painter, xf: &Xf, piece: &Piece, c: &Colors, f: f32) {
    let r = tile_rect(piece, xf).expand(f * 14.0);
    painter.rect_stroke(
        r,
        CornerRadius::same(18),
        Stroke::new(3.0 * (1.0 - f) + 0.5, c.accent.gamma_multiply(1.0 - f)),
        StrokeKind::Outside,
    );
}

#[allow(clippy::too_many_arguments)]
pub fn draw_studs(
    painter: &Painter,
    xf: &Xf,
    piece: &Piece,
    c: &Colors,
    pending: Option<(u64, usize)>,
    hover: &Hover,
    doc: &Doc,
    time: f64,
) {
    let bl = xf.bond_px();
    let r = (bl * 0.11).clamp(5.0, 10.0);
    let pending_kind = pending.and_then(|(p, i)| doc.piece(p).and_then(|pc| pc.ports.get(i)).map(|po| po.kind));
    let pulse = (0.5 + 0.5 * (time * 6.0).sin()) as f32;
    for (i, port) in piece.ports.iter().enumerate() {
        let Some(sp) = stud_pos(piece, i, xf) else { continue };
        let attach = xf.to_screen(piece.molecule.atoms[port.attach].pos);
        painter.line_segment([attach, sp], Stroke::new(1.5, c.text_dim.gamma_multiply(0.6)));
        let (fill, line) = match port.kind {
            PortKind::Nucleophile => (c.accent2, Color32::WHITE),
            PortKind::Electrophile => (c.bg_canvas, c.accent),
            PortKind::Generic => (c.text_dim, c.bg_canvas),
        };
        let is_pending = pending == Some((piece.id, i));
        let is_hover = *hover == Hover::Stud(piece.id, i);
        // guides de compatibilité
        let mut ring: Option<Color32> = None;
        if let (Some(pk), false) = (pending_kind, is_pending) {
            if pending.map(|(p, _)| p != piece.id).unwrap_or(false) {
                let ok = pk.compatible(port.kind);
                if is_hover {
                    ring = Some(if ok { c.good } else { c.bad });
                } else if ok {
                    ring = Some(c.good.gamma_multiply(0.35 + 0.4 * pulse));
                }
            }
        } else if is_hover {
            ring = Some(c.accent);
        }
        if is_pending {
            painter.circle_stroke(sp, r + 3.0 + 4.0 * pulse, Stroke::new(2.0, c.accent.gamma_multiply(0.9)));
        }
        if let Some(rc) = ring {
            painter.circle_stroke(sp, r + 4.0, Stroke::new(2.5, rc));
        }
        match port.kind {
            PortKind::Nucleophile => {
                painter.circle_filled(sp, r, fill);
                painter.circle_stroke(sp, r, Stroke::new(1.5, line));
            }
            PortKind::Electrophile => {
                painter.circle_filled(sp, r, fill);
                painter.circle_stroke(sp, r, Stroke::new(2.4, line));
            }
            PortKind::Generic => {
                let rr = Rect::from_center_size(sp, egui::vec2(r * 1.8, r * 1.8));
                painter.rect_filled(rr, CornerRadius::same(2), fill);
                painter.rect_stroke(rr, CornerRadius::same(2), Stroke::new(1.5, line), StrokeKind::Inside);
            }
        }
        if xf.scale > 16.0 || is_hover {
            let font = FontId::proportional(10.5);
            let g = painter.layout_no_wrap(port.name.clone(), font, c.text);
            let pos = sp + egui::vec2(r + 5.0, -g.size().y / 2.0);
            let bg = Rect::from_min_size(pos - egui::vec2(3.0, 1.0), g.size() + egui::vec2(6.0, 2.0));
            painter.rect_filled(bg, CornerRadius::same(4), c.bg_canvas.gamma_multiply(0.82));
            painter.galley(pos, g, c.text);
        }
    }
    let _ = Align2::LEFT_TOP;
    let _ = Shape::Noop;
}

fn kind_fr(k: PortKind) -> &'static str {
    match k {
        PortKind::Nucleophile => crate::i18n::tr("nucléophile"),
        PortKind::Electrophile => crate::i18n::tr("électrophile"),
        PortKind::Generic => crate::i18n::tr("générique"),
    }
}

impl StructuraApp {
    pub fn lego_click(&mut self, h: Hover) {
        match h {
            Hover::Stud(pid, i) => {
                self.active = Some(pid);
                match self.pending_port {
                    None => self.pending_port = Some((pid, i)),
                    Some((p0, i0)) if p0 == pid && i0 == i => self.pending_port = None,
                    Some((p0, _)) if p0 == pid => self.pending_port = Some((pid, i)),
                    Some((p0, i0)) => self.try_snap(p0, i0, pid, i),
                }
            }
            Hover::Atom(pid, _) | Hover::Bond(pid, _) | Hover::Piece(pid) => {
                self.active = Some(pid);
                self.pending_port = None;
            }
            Hover::None => self.pending_port = None,
        }
    }

    pub fn try_snap(&mut self, pa: u64, ia: usize, pb: u64, ib: usize) {
        self.pending_port = None;
        let (Some(a), Some(b)) = (self.doc.piece(pa).cloned(), self.doc.piece(pb).cloned()) else { return };
        let (Some(porta), Some(portb)) = (a.ports.get(ia), b.ports.get(ib)) else { return };
        if !porta.kind.compatible(portb.kind) {
            self.toast(
                ToastKind::Err,
                crate::i18n::trn("Ports incompatibles : {a} / {b}.", &[("a", kind_fr(porta.kind).to_string()), ("b", kind_fr(portb.kind).to_string())]),
            );
            return;
        }
        match a.assembly().snap(ia, &b.assembly(), ib) {
            Ok(res) if res.assembly.molecule.valence_issues().len() > a.molecule.valence_issues().len() + b.molecule.valence_issues().len() => {
                let iss = res.assembly.molecule.valence_issues();
                self.refuse_edit(pa, &iss);
            }
            Ok(res) => {
                self.checkpoint();
                let pos = self.doc.index_of(pa).unwrap_or(0);
                let color = a.color.or(b.color);
                self.doc.remove_piece(pa);
                self.doc.remove_piece(pb);
                let id = self.doc.add_piece(Piece {
                    id: 0,
                    name: String::new(),
                    molecule: res.assembly.molecule,
                    ports: res.assembly.ports,
                    history: res.assembly.history,
                    color,
                });
                // conserver l'ordre d'empilement approximatif
                if let Some(cur) = self.doc.index_of(id) {
                    let p = self.doc.pieces.remove(cur);
                    let at = pos.min(self.doc.pieces.len());
                    self.doc.pieces.insert(at, p);
                }
                self.sel.clear();
                self.active = Some(id);
                self.flash.push((id, self.now));
                match res.byproduct {
                    Some(bp) => {
                        let f = if bp.name.is_empty() { bp.formula() } else { bp.name.clone() };
                        self.toast_formula(ToastKind::Ok, crate::i18n::tr("Assemblage réussi  +"), crate::i18n::trn("{f} libérée", &[("f", f.clone())]));
                    }
                    None => self.toast(ToastKind::Ok, crate::i18n::tr("Assemblage réussi.")),
                }
            }
            Err(e) => {
                let msg = match e {
                    SnapError::BadPort => crate::i18n::tr("Port invalide.").to_string(),
                    SnapError::Incompatible(x, y) => crate::i18n::trn("Ports incompatibles : {a} / {b}.", &[("a", kind_fr(x).to_string()), ("b", kind_fr(y).to_string())]),
                    SnapError::NoHydrogen => crate::i18n::tr("L'atome d'ancrage n'a plus d'hydrogène à céder.").to_string(),
                };
                self.toast(ToastKind::Err, msg);
            }
        }
    }

    pub fn detect_ports_active(&mut self) {
        let Some(id) = self.active_id() else { return };
        let ports = self.doc.piece(id).map(|p| detect_ports(&p.molecule)).unwrap_or_default();
        if ports.is_empty() {
            self.toast(ToastKind::Warn, crate::i18n::tr("Aucun groupe –OH, –NH₂, –SH, carboxyle ou phosphate détecté."));
            return;
        }
        self.checkpoint();
        let n = ports.len();
        if let Some(p) = self.doc.piece_mut(id) {
            p.ports = ports;
            if p.color.is_none() {
                p.color = Some([86, 140, 200]);
            }
        }
        self.toast(ToastKind::Ok, crate::i18n::trn("{n} port(s) détecté(s). Passez en mode Lego pour les voir.", &[("n", n.to_string())]));
    }

    pub fn drop_payload(&mut self, payload: &DragPayload, at: Vec2) {
        match payload {
            DragPayload::Brick(id) => {
                if let Some(b) = self.lib.bricks.iter().find(|b| &b.id == id).cloned() {
                    self.checkpoint();
                    let pid = self.doc.add_brick(&b);
                    self.doc.center_piece_on(pid, at);
                    self.active = Some(pid);
                    self.flash.push((pid, self.now));
                }
            }
            DragPayload::Catalog(cid) => {
                let m = structura_core::library::catalog().iter().find(|e| e.cid == *cid).and_then(|e| e.molecule());
                match m {
                    Some(m) => {
                        self.checkpoint();
                        let pid = self.doc.add_molecule(m);
                        self.doc.center_piece_on(pid, at);
                        self.active = Some(pid);
                        self.flash.push((pid, self.now));
                    }
                    None => self.toast(ToastKind::Warn, crate::i18n::tr("Cette molécule n'a pas pu être lue (analyseur SMILES indisponible ?).")),
                }
            }
            DragPayload::Named(i) => {
                if let Some(m) = self.lib.named_molecule(*i) {
                    self.checkpoint();
                    let pid = self.doc.add_molecule(m);
                    self.doc.center_piece_on(pid, at);
                    self.active = Some(pid);
                    self.flash.push((pid, self.now));
                }
            }
        }
    }
}

fn is_oh(m: &Molecule, o: usize) -> bool {
    m.atoms[o].z == 8 && m.atoms[o].charge == 0 && m.degree(o) == 1 && m.implicit_h(o) >= 1
}

fn has_double_to(m: &Molecule, a: usize, z: u8) -> bool {
    m.bonds_of(a).any(|(_, b)| b.order == BondOrder::Double && m.atoms[b.other(a)].z == z)
}

/// Détection simple de ports : nucléophiles sur OH / NH2 / SH, électrophiles sur
/// carboxyle (C), phosphore portant un OH et hémiacétal (C anomérique).
pub fn detect_ports(m: &Molecule) -> Vec<Port> {
    let mut out = Vec::new();
    for i in 0..m.atoms.len() {
        let at = &m.atoms[i];
        let sym = at.symbol();
        match at.z {
            8 if is_oh(m, i) => {
                let nb = m.neighbors(i)[0];
                let nz = m.atoms[nb].z;
                let carboxyl = nz == 6 && has_double_to(m, nb, 8);
                if !carboxyl {
                    out.push(Port { name: format!("{sym}{}", i + 1), kind: PortKind::Nucleophile, attach: i, leaving: vec![] });
                }
            }
            7 if at.charge == 0 && m.degree(i) == 1 && m.implicit_h(i) >= 2 => {
                let nb = m.neighbors(i)[0];
                if !(m.atoms[nb].z == 6 && has_double_to(m, nb, 8)) {
                    out.push(Port { name: format!("{sym}{}", i + 1), kind: PortKind::Nucleophile, attach: i, leaving: vec![] });
                }
            }
            16 if at.charge == 0 && m.degree(i) == 1 && m.implicit_h(i) >= 1 => {
                out.push(Port { name: format!("{sym}{}", i + 1), kind: PortKind::Nucleophile, attach: i, leaving: vec![] });
            }
            6 => {
                let ohs: Vec<usize> = m.neighbors(i).into_iter().filter(|&n| is_oh(m, n)).collect();
                if ohs.is_empty() {
                    continue;
                }
                let carboxyl = has_double_to(m, i, 8);
                let ether_o = m.neighbors(i).into_iter().any(|n| m.atoms[n].z == 8 && m.degree(n) == 2);
                if carboxyl {
                    out.push(Port { name: format!("C{} ({})", i + 1, crate::i18n::tr("acyle")), kind: PortKind::Electrophile, attach: i, leaving: vec![ohs[0]] });
                } else if ether_o {
                    out.push(Port { name: format!("C{} ({})", i + 1, crate::i18n::tr("anomère")), kind: PortKind::Electrophile, attach: i, leaving: vec![ohs[0]] });
                }
            }
            15 => {
                let ohs: Vec<usize> = m.neighbors(i).into_iter().filter(|&n| is_oh(m, n)).collect();
                if !ohs.is_empty() {
                    out.push(Port { name: format!("P{}", i + 1), kind: PortKind::Electrophile, attach: i, leaving: vec![ohs[0]] });
                }
            }
            _ => {}
        }
    }
    out
}
