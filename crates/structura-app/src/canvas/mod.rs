//! Canevas infini : navigation, picking, dessin des pièces, interactions.

pub mod editor;
pub mod lego;
pub mod render;

use egui::{Align2, Color32, CornerRadius, FontId, PointerButton, Pos2, Rect, Sense, Shape, Stroke, StrokeKind, Ui};
use std::collections::{HashMap, HashSet};
use structura_core::Vec2;

use crate::app::StructuraApp;
use crate::theme;
use render::{Hl, RenderOpts, Xf};

pub const BASE_SCALE: f32 = 32.0;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Mode {
    Structure,
    Lego,
    ThreeD,
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum BondTool {
    Single,
    Double,
    Triple,
    Wedge,
    Hash,
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum RingTpl {
    Cyclopropane,
    Cyclobutane,
    Cyclopentane,
    Cyclohexane,
    Benzene,
    Pyranose,
    Furanose,
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Tool {
    Select,
    Atom(u8),
    Bond(BondTool),
    Ring(RingTpl),
    Charge(i8),
    Erase,
}

#[derive(Clone, Copy, PartialEq, Eq, Debug, Default)]
pub enum Hover {
    #[default]
    None,
    Atom(u64, usize),
    Bond(u64, usize),
    Stud(u64, usize),
    Piece(u64),
}

#[derive(Clone, Debug)]
pub enum Drag {
    None,
    Pan,
    MoveAtoms,
    MovePiece(u64),
    Marquee(Pos2),
    BondFromAtom { piece: u64, atom: usize },
    BondNew { start: Vec2 },
}

#[derive(Clone, Copy)]
pub struct View {
    pub center: Vec2,
    pub zoom: f32,
}

impl Default for View {
    fn default() -> Self {
        View { center: Vec2::new(0.0, 0.0), zoom: 1.0 }
    }
}

impl StructuraApp {
    pub fn xf(&self) -> Xf {
        Xf { origin: self.canvas_rect.center(), center: self.view.center, scale: BASE_SCALE * self.view.zoom }
    }

    pub fn fit_view(&mut self) {
        let rect = self.canvas_rect;
        let mut lo = Vec2::new(f64::INFINITY, f64::INFINITY);
        let mut hi = Vec2::new(f64::NEG_INFINITY, f64::NEG_INFINITY);
        for p in &self.doc.pieces {
            if p.molecule.atoms.is_empty() {
                continue;
            }
            let (l, h) = p.bounds();
            lo.x = lo.x.min(l.x);
            lo.y = lo.y.min(l.y);
            hi.x = hi.x.max(h.x);
            hi.y = hi.y.max(h.y);
        }
        if !lo.x.is_finite() || rect.width() < 10.0 {
            self.view = View::default();
            return;
        }
        let pad = if self.mode == Mode::Lego { 1.4 } else { 0.9 };
        lo = lo.sub(Vec2::new(pad, pad));
        hi = hi.add(Vec2::new(pad, pad));
        let xf = Xf::fit(rect, lo, hi, 40.0, BASE_SCALE * 2.0);
        self.view = View { center: xf.center, zoom: (xf.scale / BASE_SCALE).clamp(0.05, 12.0) };
    }

    fn navigate(&mut self, ui: &Ui, resp: &egui::Response, rect: Rect) {
        let space = ui.input(|i| i.key_down(egui::Key::Space)) && !ui.ctx().egui_wants_keyboard_input();
        let scale = BASE_SCALE * self.view.zoom;
        if resp.dragged_by(PointerButton::Middle)
            || resp.dragged_by(PointerButton::Secondary)
            || (space && resp.dragged_by(PointerButton::Primary))
        {
            let d = resp.drag_delta();
            self.view.center.x -= (d.x / scale) as f64;
            self.view.center.y += (d.y / scale) as f64;
        }
        if resp.hovered() {
            let (scroll, pinch) = ui.input(|i| (i.smooth_scroll_delta.y, i.zoom_delta()));
            let mut factor = pinch;
            if scroll.abs() > 0.0 {
                factor *= (scroll * 0.0025).exp();
            }
            if (factor - 1.0).abs() > 1e-4 {
                let old = self.view.zoom;
                let new = (old * factor).clamp(0.05, 12.0);
                if let Some(p) = ui.input(|i| i.pointer.hover_pos()) {
                    // zoom centré sur le curseur
                    let xf0 = Xf { origin: rect.center(), center: self.view.center, scale: BASE_SCALE * old };
                    let w = xf0.to_world(p);
                    self.view.zoom = new;
                    let xf1 = Xf { origin: rect.center(), center: self.view.center, scale: BASE_SCALE * new };
                    let w2 = xf1.to_world(p);
                    self.view.center = self.view.center.add(w.sub(w2));
                } else {
                    self.view.zoom = new;
                }
            }
        }
    }

    /// Objet sous le curseur.
    pub fn pick(&self, xf: &Xf, p: Pos2) -> Hover {
        let bl = xf.bond_px();
        if self.mode == Mode::Lego {
            for piece in self.doc.pieces.iter().rev() {
                for i in 0..piece.ports.len() {
                    if let Some(sp) = lego::stud_pos(piece, i, xf) {
                        if sp.distance(p) <= (bl * 0.16).clamp(8.0, 14.0) {
                            return Hover::Stud(piece.id, i);
                        }
                    }
                }
            }
        }
        let ra = (bl * 0.28).clamp(9.0, 18.0);
        for piece in self.doc.pieces.iter().rev() {
            if let Some(a) = render::hit_atom(&piece.molecule, xf, p, ra) {
                return Hover::Atom(piece.id, a);
            }
        }
        for piece in self.doc.pieces.iter().rev() {
            if let Some(b) = render::hit_bond(&piece.molecule, xf, p, 7.0) {
                return Hover::Bond(piece.id, b);
            }
        }
        if self.mode == Mode::Lego {
            for piece in self.doc.pieces.iter().rev() {
                if lego::tile_rect(piece, xf).contains(p) {
                    return Hover::Piece(piece.id);
                }
            }
        }
        Hover::None
    }

    pub fn show_canvas(&mut self, ui: &mut Ui) {
        if self.mode == Mode::ThreeD {
            self.show_view3d(ui);
            return;
        }
        let rect = ui.available_rect_before_wrap();
        let resp = ui.allocate_rect(rect, Sense::click_and_drag());
        self.canvas_rect = rect;
        if self.fit_request && rect.width() > 50.0 {
            self.fit_view();
            self.fit_request = false;
        }
        if resp.clicked() || resp.drag_started() {
            egui::Popup::close_all(ui.ctx());
        }
        if self.startup_fit {
            if (rect.size() - self.startup_size).length() > 2.0 && rect.width() > 50.0 {
                self.startup_size = rect.size();
                self.fit_view();
            }
            if resp.dragged() || ui.input(|i| i.smooth_scroll_delta.y != 0.0) || self.now > 6.0 {
                self.startup_fit = false;
            }
        }
        self.navigate(ui, &resp, rect);
        let xf = self.xf();
        let ptr = ui.input(|i| i.pointer.latest_pos());
        let dragging = !matches!(self.drag, Drag::None);
        self.hover = match ptr {
            Some(p) if (resp.hovered() || dragging) && rect.contains(p) => self.pick(&xf, p),
            _ => Hover::None,
        };

        self.canvas_input(ui, &resp, &xf);
        let xf = self.xf();

        // dépôt depuis la palette
        if let Some(payload) = resp.dnd_release_payload::<crate::palette::DragPayload>() {
            if let Some(p) = ui.input(|i| i.pointer.interact_pos()) {
                let at = xf.to_world(p);
                self.drop_payload(&payload, at);
            }
        }

        self.paint_canvas(ui, &xf, rect, ptr);
        self.canvas_overlays(ui, rect);

        // menu contextuel
        let target = self.hover;
        resp.context_menu(|ui| self.context_menu(ui, target));
    }

    fn context_menu(&mut self, ui: &mut Ui, target: Hover) {
        let pid = match target {
            Hover::Atom(p, _) | Hover::Bond(p, _) | Hover::Piece(p) | Hover::Stud(p, _) => Some(p),
            Hover::None => None,
        };
        if let Some(pid) = pid {
            self.active = Some(pid);
            if let Hover::Atom(p, a) = target {
                if ui.button(crate::i18n::tr("Supprimer l'atome")).clicked() {
                    self.erase_atom(p, a);
                    ui.close();
                }
            }
            if ui.button(crate::i18n::tr("Supprimer la molécule")).clicked() {
                self.checkpoint();
                self.doc.remove_piece(pid);
                self.sel.retain(|(p, _)| *p != pid);
                ui.close();
            }
            if ui.button(crate::i18n::tr("Dupliquer")).clicked() {
                self.duplicate_active();
                ui.close();
            }
            if ui.button(crate::i18n::tr("Nettoyer 2D")).clicked() {
                self.clean_2d();
                ui.close();
            }
            if ui.button(crate::i18n::tr("Détecter les ports (Lego)")).clicked() {
                self.detect_ports_active();
                ui.close();
            }
            if ui.button(crate::i18n::tr("Copier le SMILES")).clicked() {
                if let Some(p) = self.doc.piece(pid) {
                    let s = crate::io::smiles_of(&p.molecule);
                    if !s.is_empty() {
                        ui.ctx().copy_text(s);
                    }
                }
                ui.close();
            }
            ui.separator();
        }
        if ui.button(crate::i18n::tr("Ajuster à la vue")).clicked() {
            self.fit_request = true;
            ui.close();
        }
        if ui.button(crate::i18n::tr("Tout sélectionner")).clicked() {
            self.select_all();
            ui.close();
        }
    }

    fn canvas_input(&mut self, ui: &Ui, resp: &egui::Response, xf: &Xf) {
        let ctx = ui.ctx();
        let space = ui.input(|i| i.key_down(egui::Key::Space)) && !ctx.egui_wants_keyboard_input();
        let ptr = ui.input(|i| i.pointer.latest_pos());
        let shift = ui.input(|i| i.modifiers.shift);
        if ui.input(|i| i.key_pressed(egui::Key::Escape)) {
            self.pending_port = None;
            self.drag = Drag::None;
            self.sel.clear();
            self.tool = Tool::Select;
        }
        if resp.drag_started_by(PointerButton::Primary) && !space {
            let origin = ui.input(|i| i.pointer.press_origin()).or(ptr);
            if let Some(o) = origin {
                self.begin_drag(xf, o, shift);
            }
        }
        if resp.dragged_by(PointerButton::Primary) && !space {
            if let Some(p) = ptr {
                self.update_drag(xf, p, resp.drag_delta());
            }
        }
        if resp.drag_stopped_by(PointerButton::Primary) && !matches!(self.drag, Drag::None) {
            if let Some(p) = ptr {
                self.end_drag(xf, p, shift);
            }
            self.drag = Drag::None;
        }
        if resp.clicked_by(PointerButton::Primary) && !space {
            if let Some(p) = ptr {
                self.on_click(xf, p, shift);
            }
        }
        if resp.double_clicked_by(PointerButton::Primary) && self.mode == Mode::Structure && self.tool == Tool::Select {
            if let Hover::Atom(pid, _) | Hover::Bond(pid, _) = self.hover {
                self.sel.clear();
                if let Some(p) = self.doc.piece(pid) {
                    for a in 0..p.molecule.atoms.len() {
                        self.sel.insert((pid, a));
                    }
                }
            }
        }
    }

    fn paint_canvas(&mut self, ui: &Ui, xf: &Xf, rect: Rect, ptr: Option<Pos2>) {
        let dark = self.dark();
        let c = theme::colors(dark);
        let painter = ui.painter_at(rect);
        painter.rect_filled(rect, CornerRadius::ZERO, c.bg_canvas);
        theme::vignette(&painter, rect, dark);

        // grille de points
        if self.opts.grid {
            let mut step = 0.75f32;
            while step * xf.scale < 14.0 {
                step *= 2.0;
            }
            let sp = step * xf.scale;
            let w0 = xf.to_world(rect.left_top());
            let w1 = xf.to_world(rect.right_bottom());
            let x_start = (w0.x / step as f64).floor() as i64;
            let x_end = (w1.x / step as f64).ceil() as i64;
            let y_start = (w1.y / step as f64).floor() as i64;
            let y_end = (w0.y / step as f64).ceil() as i64;
            if (x_end - x_start) * (y_end - y_start) < 40_000 {
                let mut shapes = Vec::new();
                let r = if sp > 30.0 { 1.4 } else { 1.0 };
                for ix in x_start..=x_end {
                    for iy in y_start..=y_end {
                        let p = xf.to_screen(Vec2::new(ix as f64 * step as f64, iy as f64 * step as f64));
                        shapes.push(Shape::circle_filled(p, r, c.grid));
                    }
                }
                painter.extend(shapes);
            }
        }

        // préparation : sélection par pièce, charges partielles
        let mut sel_by: HashMap<u64, HashSet<usize>> = HashMap::new();
        for (p, a) in &self.sel {
            sel_by.entry(*p).or_default().insert(*a);
        }
        if self.opts.partial {
            for piece in &self.doc.pieces {
                let h = crate::document::topo_hash(&piece.molecule);
                let ok = self.charge_cache.get(&piece.id).map(|(k, _)| *k == h).unwrap_or(false);
                if !ok {
                    let d = structura_sim::Descriptors::compute(&piece.molecule);
                    self.charge_cache.insert(piece.id, (h, d.partial_charges));
                }
            }
        }
        let opts = RenderOpts {
            show_h: self.opts.show_h,
            numbers: self.opts.numbers,
            aromatic_circle: self.opts.aromatic_circle,
            dark,
            bond_color: c.bond,
        };
        let empty: Vec<usize> = vec![];
        let screen_rect = rect.expand(200.0);
        let mut ids_drawn: Vec<u64> = vec![];
        let mut preview_bad = self.illegal_preview();
        if !preview_bad.is_empty() {
            if let Hover::Atom(p, a) = self.hover {
                preview_bad.push((p, a));
            }
        }
        for piece in &self.doc.pieces {
            if piece.molecule.atoms.is_empty() {
                continue;
            }
            // culling
            let (lo, hi) = piece.bounds();
            let r = Rect::from_two_pos(xf.to_screen(lo), xf.to_screen(hi));
            if !screen_rect.intersects(r) {
                continue;
            }
            ids_drawn.push(piece.id);
            let flash = self.flash.iter().find(|(id, _)| *id == piece.id).map(|(_, t)| ((self.now - t) / 1.2).clamp(0.0, 1.0) as f32);
            if self.mode == Mode::Lego {
                lego::draw_tile(&painter, xf, piece, &c, dark, matches!(self.hover, Hover::Piece(p) if p == piece.id), flash);
            } else if let Some(f) = flash {
                lego::draw_flash(&painter, xf, piece, &c, f);
            }
            let hover_atom = match self.hover {
                Hover::Atom(p, a) if p == piece.id => Some(a),
                _ => None,
            };
            let hover_bond = match self.hover {
                Hover::Bond(p, b) if p == piece.id => Some(b),
                _ => None,
            };
            let group: &[usize] = match &self.group_hl {
                Some((p, g)) if *p == piece.id => g,
                _ => &empty,
            };
            let ov_atoms: Vec<usize> = match &self.overlay {
                Some((pa, aa, pb, ab)) => {
                    let mut v = vec![];
                    if *pa == piece.id {
                        v.extend(aa.iter().copied());
                    }
                    if *pb == piece.id {
                        v.extend(ab.iter().copied());
                    }
                    v
                }
                None => vec![],
            };
            let group_all: Vec<usize> = group.iter().copied().chain(ov_atoms.iter().copied()).collect();
            let charges = if self.opts.partial { self.charge_cache.get(&piece.id).map(|(_, v)| v.as_slice()) } else { None };
            let hl = Hl {
                hover_atom,
                hover_bond,
                sel: sel_by.get(&piece.id),
                group: &group_all,
                charges,
                alpha: 1.0,
                accent: c.accent,
                accent2: c.accent2,
            };
            render::draw_molecule(&painter, xf, &piece.molecule, &opts, &hl);
            for (_, ai, t) in self.bad_flash.iter().filter(|(p, _, _)| *p == piece.id) {
                if let Some(at) = piece.molecule.atoms.get(*ai) {
                    let k = (1.0 - ((self.now - t) / 1.0).clamp(0.0, 1.0)) as f32;
                    let pos = xf.to_screen(at.pos);
                    painter.circle_filled(pos, 16.0, c.bad.gamma_multiply(0.45 * k));
                    painter.circle_stroke(pos, 16.0, Stroke::new(2.0, c.bad.gamma_multiply(k)));
                }
            }
            for (_, ai) in preview_bad.iter().filter(|(p, _)| *p == piece.id) {
                if let Some(at) = piece.molecule.atoms.get(*ai) {
                    let pos = xf.to_screen(at.pos);
                    painter.circle_filled(pos, 15.0, c.bad.gamma_multiply(0.35));
                    painter.circle_stroke(pos, 15.0, Stroke::new(1.5, c.bad));
                }
            }
            if self.mode == Mode::Lego {
                lego::draw_studs(&painter, xf, piece, &c, self.pending_port, &self.hover, &self.doc, self.now);
            }
        }

        // lignes d'interaction
        if let Some((pa, aa, pb, ab)) = &self.overlay {
            if let (Some(a), Some(b)) = (self.doc.piece(*pa), self.doc.piece(*pb)) {
                let ca = centroid(&a.molecule, aa);
                let cb = centroid(&b.molecule, ab);
                if let (Some(ca), Some(cb)) = (ca, cb) {
                    let pa = xf.to_screen(ca);
                    let pb = xf.to_screen(cb);
                    painter.add(Shape::dashed_line(&[pa, pb], Stroke::new(2.5, c.accent2), 7.0, 5.0));
                    painter.circle_filled(pa, 4.0, c.accent2);
                    painter.circle_filled(pb, 4.0, c.accent2);
                }
            }
        }
        let _ = ids_drawn;
        if self.inspector.tab == crate::inspector::Tab::Simulation {
            self.paint_sim_event(&painter, xf);
        }

        // aperçu de dessin / marquee / port en attente
        self.paint_drag_preview(&painter, xf, ptr, &c);
        if let (Some((pid, port)), Some(p)) = (self.pending_port, ptr) {
            if let Some(piece) = self.doc.piece(pid) {
                if let Some(sp) = lego::stud_pos(piece, port, xf) {
                    painter.add(Shape::dashed_line(&[sp, p], Stroke::new(2.0, c.accent), 6.0, 4.0));
                }
            }
        }

        if self.doc.pieces.iter().all(|p| p.molecule.atoms.is_empty()) {
            // illustration : hexagone (cycle) + tenon Lego en pointillés
            let o = rect.center() - egui::vec2(0.0, 90.0);
            let col = c.accent.gamma_multiply(0.55);
            let hex: Vec<Pos2> = (0..6).map(|i| {
                let a = std::f32::consts::TAU * i as f32 / 6.0 + std::f32::consts::FRAC_PI_6;
                o + egui::vec2(a.cos(), a.sin()) * 34.0
            }).collect();
            painter.add(Shape::closed_line(hex.clone(), Stroke::new(3.0, col)));
            for (i, p) in hex.iter().enumerate() {
                if i % 2 == 0 {
                    painter.circle_filled(*p, 4.5, c.accent2.gamma_multiply(0.8));
                }
            }
            painter.add(Shape::circle_stroke(o, 20.0, Stroke::new(1.5, col.gamma_multiply(0.7))));
            painter.add(Shape::dashed_line(&[o + egui::vec2(60.0, 0.0), o + egui::vec2(100.0, 0.0)], Stroke::new(2.0, c.text_dim.gamma_multiply(0.5)), 5.0, 4.0));
            painter.rect_stroke(Rect::from_center_size(o + egui::vec2(122.0, 0.0), egui::vec2(36.0, 24.0)), CornerRadius::same(5), Stroke::new(2.0, c.accent2.gamma_multiply(0.7)), StrokeKind::Inside);
            painter.circle_filled(o + egui::vec2(122.0, -16.0), 5.0, c.accent2.gamma_multiply(0.7));
            painter.text(
                rect.center(),
                Align2::CENTER_CENTER,
                crate::i18n::tr("Canevas vide"),
                FontId::proportional(26.0),
                c.text_dim.gamma_multiply(0.7),
            );
            painter.text(
                rect.center() + egui::vec2(0.0, 30.0),
                Align2::CENTER_CENTER,
                crate::i18n::tr("Glissez une brique depuis la palette, déposez un fichier .mol / .mrv / .smi,\nou dessinez avec les outils de gauche."),
                FontId::proportional(14.0),
                c.text_dim.gamma_multiply(0.6),
            );
        }
    }

    /// Surligne sur les molécules du canevas les liaisons de l'événement de simulation affiché.
    fn paint_sim_event(&self, painter: &egui::Painter, xf: &render::Xf) {
        let Some(e) = self.current_sim_event() else { return };
        let Some(res) = &self.inspector.sim_result else { return };
        let pulse = ((self.now * 5.0).sin() * 0.5 + 0.5) as f32;
        // position écran d'un atome d'un réactif (slot, atome) s'il est sur le canevas
        let locate = |slot: usize, atom: usize| -> Option<egui::Pos2> {
            let sp = *e.reactants.get(slot)?;
            let (pid, _) = self.inspector.sim_piece_species.iter().find(|(_, s)| *s == sp)?;
            let piece = self.doc.piece(*pid)?;
            if piece.molecule.atoms.len() != res.molecules.get(sp)?.atoms.len() {
                return None;
            }
            piece.molecule.atoms.get(atom).map(|a| xf.to_screen(a.pos))
        };
        let green = egui::Color32::from_rgb(34, 197, 94);
        let red = egui::Color32::from_rgb(239, 68, 68);
        let amber = egui::Color32::from_rgb(245, 158, 11);
        let width = 3.0 + 2.0 * pulse;
        let line = |a: (usize, usize), b: (usize, usize), col: egui::Color32, dashed: bool| {
            if let (Some(pa), Some(pb)) = (locate(a.0, a.1), locate(b.0, b.1)) {
                let st = Stroke::new(width, col);
                if dashed {
                    painter.add(Shape::dashed_line(&[pa, pb], st, 8.0, 5.0));
                } else {
                    painter.line_segment([pa, pb], st);
                }
            }
        };
        for &(a, b) in &e.diff.broken {
            line(a, b, red, true);
        }
        for &(a, b) in &e.diff.changed {
            line(a, b, amber, false);
        }
        for &(a, b) in &e.diff.formed {
            line(a, b, green, true);
        }
        let formed_atoms: Vec<(usize, usize)> = e.diff.formed.iter().flat_map(|&(a, b)| [a, b]).collect();
        for at in e.diff.atoms() {
            if let Some(p) = locate(at.0, at.1) {
                let col = if formed_atoms.contains(&at) { green } else { red };
                painter.circle_stroke(p, 13.0 + 3.0 * pulse, Stroke::new(2.0, col));
            }
        }
    }

    fn canvas_overlays(&mut self, ui: &mut Ui, rect: Rect) {
        if self.inspector.tab == crate::inspector::Tab::Simulation && self.sim_event_count() > 0 {
            self.advance_sim_play(ui.ctx());
            self.sim_event_card(ui, rect);
        }
        // boutons de zoom
        let mut fit = false;
        egui::Area::new(egui::Id::unique("zoom_overlay"))
            .pivot(Align2::RIGHT_TOP)
            .fixed_pos(rect.right_top() + egui::vec2(-10.0, 10.0))
            .order(egui::Order::Foreground)
            .show(ui.ctx(), |ui| {
                theme::card(ui).inner_margin(egui::Margin::symmetric(6, 4)).show(ui, |ui| {
                    ui.horizontal(|ui| {
                        if ui.small_button("➖").clicked() {
                            self.view.zoom = (self.view.zoom / 1.25).max(0.05);
                        }
                        if ui.small_button(format!("{:.0} %", self.view.zoom * 100.0)).on_hover_text(crate::i18n::tr("Revenir à 100 %")).clicked() {
                            self.view.zoom = 1.0;
                        }
                        if ui.small_button("➕").clicked() {
                            self.view.zoom = (self.view.zoom * 1.25).min(12.0);
                        }
                        if ui.small_button("⤢").on_hover_text(crate::i18n::tr("Ajuster à la vue")).clicked() {
                            fit = true;
                        }
                    });
                });
            });
        if fit {
            self.fit_request = true;
        }
        // indication d'outil
        let hint = self.tool_hint();
        let c = theme::colors(self.dark());
        ui.painter_at(rect).text(
            rect.left_bottom() + egui::vec2(14.0, -12.0),
            Align2::LEFT_BOTTOM,
            hint,
            FontId::proportional(12.5),
            c.text_dim,
        );
    }
}

fn centroid(m: &structura_core::Molecule, atoms: &[usize]) -> Option<Vec2> {
    let pts: Vec<Vec2> = atoms.iter().filter_map(|&a| m.atoms.get(a).map(|x| x.pos)).collect();
    if pts.is_empty() {
        return None;
    }
    let mut s = Vec2::default();
    for p in &pts {
        s = s.add(*p);
    }
    Some(s.scale(1.0 / pts.len() as f64))
}

pub fn rgb(c: [u8; 3]) -> Color32 {
    Color32::from_rgb(c[0], c[1], c[2])
}
