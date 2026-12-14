//! Vue 3D : rendu logiciel (painter egui) d'un `Model3D`, orbite / zoom / déplacement.

use egui::{Align2, Color32, CornerRadius, FontId, PointerButton, Pos2, Sense, Stroke, Ui};
use std::collections::HashSet;
use std::sync::mpsc::{Receiver, TryRecvError};
use std::sync::Arc;
use structura_core::geom3d::{embed_3d, Model3D};
use structura_core::{element, BondOrder};

use crate::app::{StructuraApp, ToastKind};
use crate::document::topo_hash;
use crate::i18n::{tr, trn};
use crate::theme;

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum Style3 {
    BallStick,
    SpaceFill,
    Wire,
}

struct Cache3 {
    piece: u64,
    hash: u64,
    model: Arc<Model3D>,
}

struct Pending3 {
    piece: u64,
    hash: u64,
    rx: Receiver<Model3D>,
}

pub struct View3d {
    pub yaw: f32,
    pub pitch: f32,
    pub zoom: f32,
    pub pan: egui::Vec2,
    pub style: Style3,
    pub show_h: bool,
    pub labels: bool,
    pub perspective: bool,
    pub auto_rotate: bool,
    cache: Option<Cache3>,
    pending: Option<Pending3>,
}

impl Default for View3d {
    fn default() -> Self {
        Self {
            yaw: 0.6,
            pitch: -0.35,
            zoom: 1.0,
            pan: egui::Vec2::ZERO,
            style: Style3::BallStick,
            show_h: true,
            labels: false,
            perspective: true,
            auto_rotate: false,
            cache: None,
            pending: None,
        }
    }
}

impl View3d {
    fn reset(&mut self) {
        let keep = (self.style, self.show_h, self.labels, self.perspective, self.auto_rotate);
        let cache = self.cache.take();
        let pending = self.pending.take();
        *self = View3d { style: keep.0, show_h: keep.1, labels: keep.2, perspective: keep.3, auto_rotate: keep.4, ..Default::default() };
        self.cache = cache;
        self.pending = pending;
    }
}

fn shade(c: Color32, k: f32) -> Color32 {
    Color32::from_rgb(
        (c.r() as f32 * k).clamp(0.0, 255.0) as u8,
        (c.g() as f32 * k).clamp(0.0, 255.0) as u8,
        (c.b() as f32 * k).clamp(0.0, 255.0) as u8,
    )
}

fn mix(a: Color32, b: Color32, t: f32) -> Color32 {
    let m = |x: u8, y: u8| (x as f32 + (y as f32 - x as f32) * t) as u8;
    Color32::from_rgb(m(a.r(), b.r()), m(a.g(), b.g()), m(a.b(), b.b()))
}

fn sphere(p: &egui::Painter, c: Pos2, r: f32, col: Color32, k: f32) {
    let base = shade(col, k);
    let steps = if r > 14.0 {9} else if r > 6.0 {5} else {3};
    for i in 0..steps {
        let t = i as f32 / (steps - 1) as f32;
        let rr = r * (1.0 - 0.8 * t);
        let off = egui::vec2(-0.32, -0.34) * r * t;
        let ci = mix(shade(base, 0.42), theme::lighten(base, 0.55), t.powf(1.2));
        p.circle_filled(c + off, rr.max(0.8), ci);
    }
    p.circle_stroke(c, r, Stroke::new(1.0, shade(base, 0.45)));
}

fn stick(p: &egui::Painter, a: Pos2, b: Pos2, w: f32, col: Color32) {
    p.line_segment([a, b], Stroke::new(w + 2.0, shade(col, 0.4)));
    p.line_segment([a, b], Stroke::new(w, col));
    if w > 4.0 {
        p.line_segment([a, b], Stroke::new(w * 0.3, theme::lighten(col, 0.45).gamma_multiply(0.7)));
    }
}

enum Item {
    Atom { idx: usize, p: Pos2, r: f32 },
    Half { a: Pos2, b: Pos2, w: f32, col: Color32, order: BondOrder },
}

fn cpk(z: u8) -> Color32 {
    let c = element(z).cpk;
    Color32::from_rgb(c[0], c[1], c[2])
}

fn write_xyz(m: &Model3D, name: &str) -> String {
    let mut s = format!("{}\n{}\n", m.atoms.len(), name);
    for a in &m.atoms {
        s.push_str(&format!("{:<2} {:>12.6} {:>12.6} {:>12.6}\n", element(a.z).symbol, a.pos[0], a.pos[1], a.pos[2]));
    }
    s
}

fn write_pdb(m: &Model3D, name: &str) -> String {
    let mut s = format!("HEADER    {name}\nCOMPND    {name}\n");
    for (i, a) in m.atoms.iter().enumerate() {
        let sym = element(a.z).symbol;
        s.push_str(&format!(
            "HETATM{:>5} {:<4} MOL A   1    {:>8.3}{:>8.3}{:>8.3}  1.00  0.00          {:>2}\n",
            i + 1,
            format!("{sym}{}", i + 1),
            a.pos[0],
            a.pos[1],
            a.pos[2],
            sym
        ));
    }
    for b in &m.bonds {
        let n = match b.order {
            BondOrder::Double | BondOrder::Aromatic => 2,
            BondOrder::Triple => 3,
            _ => 1,
        };
        for _ in 0..n {
            s.push_str(&format!("CONECT{:>5}{:>5}\n", b.a + 1, b.b + 1));
        }
    }
    s.push_str("END\n");
    s
}

impl StructuraApp {
    fn poll_3d(&mut self) {
        let v = &mut self.view3d;
        if let Some(p) = &v.pending {
            match p.rx.try_recv() {
                Ok(m) => {
                    let (piece, hash) = (p.piece, p.hash);
                    v.cache = Some(Cache3 { piece, hash, model: Arc::new(m) });
                    v.pending = None;
                }
                Err(TryRecvError::Disconnected) => v.pending = None,
                Err(TryRecvError::Empty) => {}
            }
        }
    }

    pub fn show_view3d(&mut self, ui: &mut Ui) {
        let c = theme::colors(self.dark());
        let rect = ui.available_rect_before_wrap();
        let resp = ui.allocate_rect(rect, Sense::click_and_drag());
        self.canvas_rect = rect;
        if resp.clicked() || resp.drag_started() {
            egui::Popup::close_all(ui.ctx());
        }
        self.hover = crate::canvas::Hover::None;
        let painter = ui.painter_at(rect);
        painter.rect_filled(rect, CornerRadius::ZERO, c.bg_canvas);

        self.poll_3d();
        // modèle de la pièce active
        let active = self.active_piece().map(|p| (p.id, topo_hash(&p.molecule), p.molecule.clone(), p.display_name()));
        let Some((pid, hash, mol, name)) = active else {
            painter.text(rect.center(), Align2::CENTER_CENTER, tr("Aucune molécule à afficher en 3D."), FontId::proportional(18.0), c.text_dim);
            self.view3d_controls(ui, rect, None, "");
            return;
        };
        let fresh = self.view3d.cache.as_ref().map(|k| k.piece == pid && k.hash == hash).unwrap_or(false);
        let computing = self.view3d.pending.as_ref().map(|p| p.piece == pid && p.hash == hash).unwrap_or(false);
        if !fresh && !computing {
            let (tx, rx) = std::sync::mpsc::channel();
            let ctx = ui.ctx().clone();
            std::thread::spawn(move || {
                if let Ok(m) = std::panic::catch_unwind(|| embed_3d(&mol, 42)) {
                    let _ = tx.send(m);
                }
                ctx.request_repaint();
            });
            self.view3d.pending = Some(Pending3 { piece: pid, hash, rx });
        }
        if self.view3d.pending.is_some() {
            ui.ctx().request_repaint_after(std::time::Duration::from_millis(60));
        }

        // interactions
        let v = &mut self.view3d;
        if resp.dragged_by(PointerButton::Primary) {
            let d = resp.drag_delta();
            v.yaw += d.x * 0.01;
            v.pitch = (v.pitch + d.y * 0.01).clamp(-1.55, 1.55);
        }
        if resp.dragged_by(PointerButton::Secondary) || resp.dragged_by(PointerButton::Middle) {
            v.pan += resp.drag_delta();
        }
        if resp.hovered() {
            let (scroll, pinch) = ui.input(|i| (i.smooth_scroll_delta.y, i.zoom_delta()));
            v.zoom = (v.zoom * pinch * (scroll * 0.0025).exp()).clamp(0.15, 10.0);
        }
        if v.auto_rotate && !resp.dragged() {
            let dt = ui.input(|i| i.stable_dt).min(0.1);
            v.yaw += dt * 0.6;
            ui.ctx().request_repaint();
        }

        let model = self.view3d.cache.as_ref().filter(|k| k.piece == pid).map(|k| k.model.clone());
        match &model {
            Some(m) if !m.atoms.is_empty() => self.draw_model(&painter, rect, m, pid, &c),
            Some(_) => {
                painter.text(rect.center(), Align2::CENTER_CENTER, tr("Géométrie 3D indisponible pour l'instant."), FontId::proportional(18.0), c.text_dim);
            }
            None => {}
        }
        if self.view3d.pending.is_some() {
            let r = egui::Rect::from_center_size(rect.center(), egui::vec2(260.0, 40.0));
            painter.rect_filled(r, CornerRadius::same(10), c.bg_card.gamma_multiply(0.92));
            painter.text(r.center(), Align2::CENTER_CENTER, tr("Calcul de la géométrie 3D…"), FontId::proportional(14.0), c.text);
            egui::Spinner::new().paint_at(ui, egui::Rect::from_center_size(r.left_center() + egui::vec2(22.0, 0.0), egui::vec2(18.0, 18.0)));
        }
        painter.text(
            rect.left_bottom() + egui::vec2(14.0, -12.0),
            Align2::LEFT_BOTTOM,
            tr("Orbite : glisser · Zoom : molette · Déplacer : clic droit/milieu"),
            FontId::proportional(12.5),
            c.text_dim,
        );
        if let Some(m) = &model {
            if m.energy.abs() > 1e-9 {
                painter.text(
                    rect.right_bottom() + egui::vec2(-14.0, -12.0),
                    Align2::RIGHT_BOTTOM,
                    trn("Énergie : {e} kcal/mol", &[("e", format!("{:.1}", m.energy))]),
                    FontId::proportional(12.5),
                    c.text_dim,
                );
            }
        }
        self.view3d_controls(ui, rect, model, &name);
    }

    fn draw_model(&self, painter: &egui::Painter, rect: egui::Rect, m: &Model3D, pid: u64, c: &theme::Colors) {
        let v = &self.view3d;
        let ctr = m.center();
        let rad = m.radius().max(1.0) as f32 + 1.6;
        let base = rect.width().min(rect.height()) * 0.45 / rad * v.zoom;
        let (sy, cy) = v.yaw.sin_cos();
        let (sp, cp) = v.pitch.sin_cos();
        let cam = rad * 3.0 + 4.0;
        let center = rect.center() + v.pan;
        // projection : (écran, profondeur, facteur d'échelle)
        let proj: Vec<(Pos2, f32, f32)> = m
            .atoms
            .iter()
            .map(|a| {
                let x = (a.pos[0] - ctr[0]) as f32;
                let y = (a.pos[1] - ctr[1]) as f32;
                let z = (a.pos[2] - ctr[2]) as f32;
                let x1 = x * cy + z * sy;
                let z1 = -x * sy + z * cy;
                let y1 = y * cp - z1 * sp;
                let z2 = y * sp + z1 * cp;
                let f = if v.perspective { cam / (cam - z2).max(1.0) } else { 1.0 };
                (Pos2::new(center.x + x1 * base * f, center.y - y1 * base * f), z2, base * f)
            })
            .collect();
        let visible: Vec<bool> = m.atoms.iter().map(|a| v.show_h || a.z != 1).collect();
        let (zmin, zmax) = proj.iter().fold((f32::INFINITY, f32::NEG_INFINITY), |(lo, hi), p| (lo.min(p.1), hi.max(p.1)));
        let cue = |z: f32| 0.6 + 0.4 * ((z - zmin) / (zmax - zmin).max(1e-3));

        let mut items: Vec<(f32, Item)> = Vec::new();
        for (i, a) in m.atoms.iter().enumerate() {
            if !visible[i] {
                continue;
            }
            let (p, z, s) = proj[i];
            let e = element(a.z);
            let r = match v.style {
                Style3::BallStick => (e.vdw_radius as f32 * 0.3).max(0.2) * s,
                Style3::SpaceFill => e.vdw_radius as f32 * s,
                Style3::Wire => 0.0,
            };
            items.push((z, Item::Atom { idx: i, p, r }));
        }
        if v.style != Style3::SpaceFill {
            for b in &m.bonds {
                if b.a >= proj.len() || b.b >= proj.len() || !visible[b.a] || !visible[b.b] {
                    continue;
                }
                let (pa, za, sa) = proj[b.a];
                let (pb, zb, sb) = proj[b.b];
                let mid = pa + (pb - pa) * 0.5;
                let s = (sa + sb) / 2.0;
                let w = if v.style == Style3::Wire { 1.8 } else { (0.11 * s).max(2.0) };
                let ca = shade(cpk(m.atoms[b.a].z), cue(za));
                let cb = shade(cpk(m.atoms[b.b].z), cue(zb));
                items.push(((3.0 * za + zb) / 4.0, Item::Half { a: pa, b: mid, w, col: ca, order: b.order }));
                items.push(((za + 3.0 * zb) / 4.0, Item::Half { a: pb, b: mid, w, col: cb, order: b.order }));
            }
        }
        items.sort_by(|x, y| x.0.partial_cmp(&y.0).unwrap_or(std::cmp::Ordering::Equal));

        let sel: HashSet<usize> = self.sel.iter().filter(|(p, _)| *p == pid).map(|(_, a)| *a).collect();
        let mut hl: HashSet<usize> = HashSet::new();
        if let Some((p, g)) = &self.group_hl {
            if *p == pid {
                hl.extend(g.iter().copied());
            }
        }
        if let Some((pa, aa, pb, ab)) = &self.overlay {
            if *pa == pid {
                hl.extend(aa.iter().copied());
            }
            if *pb == pid {
                hl.extend(ab.iter().copied());
            }
        }

        // légende des éléments présents
        {
            let mut zs: Vec<u8> = m.atoms.iter().enumerate().filter(|(i, _)| visible[*i]).map(|(_, a)| a.z).collect();
            zs.sort_unstable();
            zs.dedup();
            let mut x = rect.right() - 14.0;
            let y = rect.top() + 24.0;
            for z in zs.into_iter().rev() {
                let sym = element(z).symbol;
                let g = painter.layout_no_wrap(sym.to_string(), FontId::proportional(13.0), c.text);
                let w = g.size().x + 34.0;
                let r = egui::Rect::from_min_size(Pos2::new(x - w, y - 13.0), egui::vec2(w, 26.0));
                painter.rect_filled(r, CornerRadius::same(13), c.bg_card.gamma_multiply(0.92));
                painter.rect_stroke(r, CornerRadius::same(13), Stroke::new(1.0, c.border), egui::StrokeKind::Inside);
                sphere(painter, Pos2::new(r.left() + 14.0, y), 7.0, cpk(z), 1.0);
                painter.galley(Pos2::new(r.left() + 26.0, y - g.size().y / 2.0), g, c.text);
                x -= w + 6.0;
            }
        }

        for (z, it) in items {
            match it {
                Item::Half { a, b, w, col, order } => {
                    let d = b - a;
                    let l = d.length().max(1e-3);
                    let n = egui::vec2(-d.y, d.x) / l;
                    let offs: &[f32] = match order {
                        BondOrder::Single => &[0.0],
                        BondOrder::Double | BondOrder::Aromatic => &[-0.5, 0.5],
                        BondOrder::Triple => &[-1.0, 0.0, 1.0],
                    };
                    let (ww, sp) = if order == BondOrder::Single { (w, 0.0) } else { (w * 0.7, w * 1.35) };
                    for o in offs {
                        stick(painter, a + n * (o * sp), b + n * (o * sp), ww, col);
                    }
                }
                Item::Atom { idx, p, r } => {
                    let at = &m.atoms[idx];
                    let k = cue(z);
                    let col = cpk(at.z);
                    let src = at.source;
                    let highlighted = src.map(|s| hl.contains(&s)).unwrap_or(false);
                    let selected = src.map(|s| sel.contains(&s)).unwrap_or(false);
                    if v.style == Style3::Wire {
                        if at.z != 6 && at.z != 1 {
                            painter.circle_filled(p, 3.5, shade(col, k));
                        }
                    } else {
                        sphere(painter, p, r.max(1.5), col, k);
                    }
                    let rr = r.max(5.0);
                    if highlighted {
                        painter.circle_stroke(p, rr + 4.0, Stroke::new(3.0, c.accent2));
                    }
                    if selected {
                        painter.circle_stroke(p, rr + 2.0, Stroke::new(2.5, c.accent));
                    }
                    if v.labels {
                        let sym = element(at.z).symbol;
                        painter.text(p, Align2::CENTER_CENTER, sym, FontId::proportional((r * 0.9).clamp(10.0, 18.0)), theme::readable_on(shade(col, k)));
                    }
                }
            }
        }
    }

    fn view3d_controls(&mut self, ui: &mut Ui, rect: egui::Rect, model: Option<Arc<Model3D>>, name: &str) {
        let mut export: Option<&'static str> = None;
        egui::Area::new(egui::Id::unique("view3d_controls"))
            .fixed_pos(rect.left_top() + egui::vec2(12.0, 10.0))
            .order(egui::Order::Foreground)
            .show(ui.ctx(), |ui| {
                theme::card(ui).inner_margin(egui::Margin::symmetric(10, 8)).show(ui, |ui| {
                    let v = &mut self.view3d;
                    ui.label(egui::RichText::new(tr("Vue 3D")).strong());
                    ui.horizontal(|ui| {
                        ui.selectable_value(&mut v.style, Style3::BallStick, tr("Boule et bâton"));
                        ui.selectable_value(&mut v.style, Style3::SpaceFill, tr("Remplissage spatial (CPK)"));
                        ui.selectable_value(&mut v.style, Style3::Wire, tr("Fil de fer"));
                    });
                    ui.horizontal_wrapped(|ui| {
                        ui.checkbox(&mut v.show_h, tr("Afficher les H"));
                        ui.checkbox(&mut v.labels, tr("Étiquettes"));
                        ui.checkbox(&mut v.perspective, tr("Perspective"));
                        ui.checkbox(&mut v.auto_rotate, tr("Rotation auto"));
                    });
                    ui.horizontal(|ui| {
                        if ui.button(tr("Réinitialiser la vue")).clicked() {
                            v.reset();
                        }
                        let has = model.as_ref().map(|m| !m.atoms.is_empty()).unwrap_or(false);
                        if ui.add_enabled(has, egui::Button::new(tr("Exporter XYZ"))).clicked() {
                            export = Some("xyz");
                        }
                        if ui.add_enabled(has, egui::Button::new(tr("Exporter PDB"))).clicked() {
                            export = Some("pdb");
                        }
                    });
                });
            });
        if let (Some(fmt), Some(m)) = (export, model) {
            let nm = if name.is_empty() { "molecule" } else { name };
            let text = if fmt == "xyz" { write_xyz(&m, nm) } else { write_pdb(&m, nm) };
            let fname = format!("{}.{fmt}", nm.replace(' ', "_"));
            if let Some(path) = rfd::FileDialog::new().set_file_name(&fname).add_filter(fmt.to_uppercase(), &[fmt]).save_file() {
                match std::fs::write(&path, text) {
                    Ok(()) => self.toast(ToastKind::Ok, trn("Fichier exporté : {p}", &[("p", path.display().to_string())])),
                    Err(e) => self.toast(ToastKind::Err, trn("Écriture impossible : {e}", &[("e", e.to_string())])),
                }
            }
        }
    }
}
