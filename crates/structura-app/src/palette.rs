//! Palette de briques (panneau gauche) et bibliothèque de molécules nommées.

use egui::{Color32, CornerRadius, FontId, Rect, RichText, Sense, Stroke, StrokeKind, Ui};
use structura_core::{Brick, Molecule};

use crate::app::{StructuraApp, ToastKind};
use crate::canvas::{self, render};
use crate::theme;

pub struct NamedMol {
    pub name: String,
    pub smiles: String,
    pub mol: Option<Molecule>,
}

pub struct Library {
    pub bricks: Vec<Brick>,
    pub named: Vec<NamedMol>,
}

pub enum DragPayload {
    Brick(String),
    Named(usize),
}

#[derive(Default)]
pub struct PaletteState {
    pub search: String,
}

impl Library {
    pub fn load() -> Self {
        let bricks = structura_core::library::builtin_bricks();
        let named = structura_core::library::named_molecules()
            .into_iter()
            .map(|(name, smiles)| {
                let mol = structura_core::io::smiles::parse_smiles(smiles).ok().map(|mut m| {
                    if !m.has_coords() || m.atoms.len() > 1 {
                        structura_core::io::layout::compute_2d_coords(&mut m);
                    }
                    m.name = name.to_string();
                    m
                });
                NamedMol { name: name.to_string(), smiles: smiles.to_string(), mol }
            })
            .collect();
        Library { bricks, named }
    }

    pub fn named_by_name(&self, name: &str) -> Option<Molecule> {
        let n = name.to_lowercase();
        self.named.iter().find(|x| x.name.to_lowercase() == n).and_then(|x| x.mol.clone())
    }

    pub fn named_molecule(&self, i: usize) -> Option<Molecule> {
        self.named.get(i).and_then(|x| x.mol.clone())
    }

    pub fn is_empty(&self) -> bool {
        self.bricks.is_empty() && self.named.is_empty()
    }
}

impl StructuraApp {
    pub fn palette_ui(&mut self, ui: &mut Ui) {
        let c = theme::colors_of(ui);
        ui.horizontal(|ui| {
            ui.label(RichText::new(crate::i18n::tr("🧱 Briques")).strong().size(15.0));
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                if ui.small_button("⟳").on_hover_text(crate::i18n::tr("Recharger la bibliothèque")).clicked() {
                    self.lib = Library::load();
                }
            });
        });
        ui.add(
            egui::TextEdit::singleline(&mut self.palette.search)
                .hint_text(crate::i18n::tr("🔍 Rechercher une brique…"))
                .desired_width(f32::INFINITY),
        );
        ui.add_space(4.0);

        if self.lib.is_empty() {
            theme::card(ui).show(ui, |ui| {
                ui.vertical_centered(|ui| {
                    ui.label(RichText::new("📦").size(30.0));
                    ui.label(RichText::new(crate::i18n::tr("La bibliothèque est vide pour l'instant")).strong());
                    ui.label(theme::dim(ui, crate::i18n::tr("Les briques (sucres, acides aminés, phosphates…) apparaîtront ici dès que la bibliothèque sera disponible. Vous pouvez déjà dessiner une molécule avec les outils de gauche, ou importer un fichier.")));
                    if ui.button(crate::i18n::tr("Recharger")).clicked() {
                        self.lib = Library::load();
                    }
                });
            });
            return;
        }

        let q = self.palette.search.trim().to_lowercase();
        let dark = self.dark();
        let mut add_brick: Option<String> = None;
        let mut add_named: Option<usize> = None;
        let mut pending_payload: Option<DragPayload> = None;

        egui::ScrollArea::vertical().auto_shrink([false, false]).show(ui, |ui| {
            // catégories dans l'ordre d'apparition
            let mut cats: Vec<String> = Vec::new();
            for b in &self.lib.bricks {
                if !cats.contains(&b.category) {
                    cats.push(b.category.clone());
                }
            }
            for cat in cats {
                let items: Vec<&Brick> = self
                    .lib
                    .bricks
                    .iter()
                    .filter(|b| b.category == cat)
                    .filter(|b| q.is_empty() || b.name.to_lowercase().contains(&q) || b.id.to_lowercase().contains(&q) || b.category.to_lowercase().contains(&q))
                    .collect();
                if items.is_empty() {
                    continue;
                }
                let id = ui.make_persistent_id(("cat", &cat));
                egui::CollapsingHeader::new(RichText::new(format!("{}  ({})", crate::i18n::category(&cat), items.len())).strong())
                    .id_salt(id)
                    .default_open(true)
                    .open(if q.is_empty() { None } else { Some(true) })
                    .show(ui, |ui| {
                        for b in items {
                            let resp = brick_card(ui, b, dark, &c);
                            if resp.clicked() {
                                add_brick = Some(b.id.clone());
                            }
                            if resp.drag_started() {
                                resp.dnd_set_drag_payload(DragPayload::Brick(b.id.clone()));
                            }
                            if resp.dragged() {
                                drag_ghost(ui, &crate::i18n::domain_text(&b.name), canvas::rgb(b.color));
                            }
                        }
                    });
            }

            // molécules nommées
            let named_filtered: Vec<(usize, &NamedMol)> = self
                .lib
                .named
                .iter()
                .enumerate()
                .filter(|(_, n)| q.is_empty() || n.name.to_lowercase().contains(&q))
                .collect();
            if !named_filtered.is_empty() {
                egui::CollapsingHeader::new(RichText::new(format!("{}  ({})", crate::i18n::tr("Molécules nommées"), named_filtered.len())).strong())
                    .id_salt("named_header")
                    .default_open(false)
                    .open(if q.is_empty() { None } else { Some(true) })
                    .show(ui, |ui| {
                        for (i, n) in named_filtered {
                            let resp = named_card(ui, n, dark, &c);
                            if resp.clicked() {
                                add_named = Some(i);
                            }
                            if resp.drag_started() {
                                resp.dnd_set_drag_payload(DragPayload::Named(i));
                            }
                            if resp.dragged() {
                                drag_ghost(ui, &n.name, c.accent);
                            }
                        }
                    });
            }
        });
        let _ = &mut pending_payload;

        let center = self.view.center;
        if let Some(id) = add_brick {
            self.drop_payload(&DragPayload::Brick(id), center);
            self.toast(ToastKind::Info, crate::i18n::tr("Brique ajoutée au canevas."));
        }
        if let Some(i) = add_named {
            if self.lib.named_molecule(i).is_none() {
                self.toast(ToastKind::Warn, crate::i18n::tr("Cette molécule n'a pas pu être lue (analyseur SMILES indisponible ?)."));
            } else {
                self.drop_payload(&DragPayload::Named(i), center);
            }
        }
    }
}

fn drag_ghost(ui: &Ui, text: &str, col: Color32) {
    if let Some(p) = ui.ctx().pointer_latest_pos() {
        let painter = ui.ctx().layer_painter(egui::LayerId::new(egui::Order::Tooltip, egui::Id::unique("drag_ghost")));
        let g = painter.layout_no_wrap(text.to_string(), FontId::proportional(13.0), theme::readable_on(col));
        let r = Rect::from_min_size(p + egui::vec2(14.0, 10.0), g.size() + egui::vec2(18.0, 8.0));
        painter.rect_filled(r, CornerRadius::same(255), col.gamma_multiply(0.92));
        painter.galley(r.center() - g.size() / 2.0, g, Color32::WHITE);
        ui.ctx().set_cursor_icon(egui::CursorIcon::Grabbing);
    }
}

fn card_base(ui: &mut Ui, c: &theme::Colors, swatch: Color32) -> (egui::Response, Rect) {
    let w = ui.available_width();
    let (rect, resp) = ui.allocate_exact_size(egui::vec2(w, 64.0), Sense::click_and_drag());
    let hovered = resp.hovered();
    ui.painter().rect_filled(rect, CornerRadius::same(10), if hovered { theme::lighten(c.bg_card, 0.05) } else { c.bg_card });
    ui.painter().rect_stroke(
        rect,
        CornerRadius::same(10),
        Stroke::new(if hovered { 1.5 } else { 1.0 }, if hovered { c.accent } else { c.border }),
        StrokeKind::Inside,
    );
    let sw = Rect::from_min_size(rect.min + egui::vec2(0.0, 0.0), egui::vec2(7.0, rect.height()));
    ui.painter().rect_filled(sw, CornerRadius { nw: 10, sw: 10, ne: 0, se: 0 }, swatch);
    (resp, rect)
}

fn brick_card(ui: &mut Ui, b: &Brick, dark: bool, c: &theme::Colors) -> egui::Response {
    let (resp, rect) = card_base(ui, c, canvas::rgb(b.color));
    if ui.is_rect_visible(rect) {
        let thumb = Rect::from_min_size(rect.min + egui::vec2(12.0, 5.0), egui::vec2(70.0, 54.0));
        render::draw_thumbnail(ui.painter(), thumb, &b.molecule, dark, c.bond);
        let tx = thumb.right() + 8.0;
        ui.painter().text(
            egui::pos2(tx, rect.top() + 14.0),
            egui::Align2::LEFT_CENTER,
            truncate(&crate::i18n::domain_text(&b.name), ((rect.right() - tx) / 7.5) as usize),
            FontId::proportional(13.5),
            c.text,
        );
        let ports = b.ports.len();
        ui.painter().text(
            egui::pos2(tx, rect.top() + 32.0),
            egui::Align2::LEFT_CENTER,
            crate::i18n::trn(if ports > 1 { "{n} ports" } else { "{n} port" }, &[("n", ports.to_string())]),
            FontId::proportional(11.5),
            c.text_dim,
        );
        ui.painter().text(
            egui::pos2(tx, rect.top() + 48.0),
            egui::Align2::LEFT_CENTER,
            truncate(&b.molecule.formula(), ((rect.right() - tx) / 6.5) as usize),
            FontId::monospace(11.0),
            c.accent.gamma_multiply(0.9),
        );
    }
    resp.on_hover_text(format!("{}\n{}", b.smiles, crate::i18n::tr("Cliquer : ajouter · Glisser : déposer sur le canevas")))
}

fn named_card(ui: &mut Ui, n: &NamedMol, dark: bool, c: &theme::Colors) -> egui::Response {
    let (resp, rect) = card_base(ui, c, c.accent);
    if ui.is_rect_visible(rect) {
        let thumb = Rect::from_min_size(rect.min + egui::vec2(12.0, 5.0), egui::vec2(70.0, 54.0));
        if let Some(m) = &n.mol {
            render::draw_thumbnail(ui.painter(), thumb, m, dark, c.bond);
        } else {
            ui.painter().text(thumb.center(), egui::Align2::CENTER_CENTER, "?", FontId::proportional(22.0), c.text_dim);
        }
        let tx = thumb.right() + 8.0;
        ui.painter().text(
            egui::pos2(tx, rect.top() + 20.0),
            egui::Align2::LEFT_CENTER,
            truncate(&n.name, ((rect.right() - tx) / 7.5) as usize),
            FontId::proportional(13.5),
            c.text,
        );
        ui.painter().text(
            egui::pos2(tx, rect.top() + 42.0),
            egui::Align2::LEFT_CENTER,
            truncate(&n.smiles, ((rect.right() - tx) / 6.5) as usize),
            FontId::monospace(10.5),
            c.text_dim,
        );
    }
    resp.on_hover_text(crate::i18n::tr("Cliquer : ajouter · Glisser : déposer sur le canevas"))
}

fn truncate(s: &str, n: usize) -> String {
    if s.chars().count() <= n.max(4) {
        s.to_string()
    } else {
        let t: String = s.chars().take(n.max(4) - 1).collect();
        format!("{t}…")
    }
}
