//! Onglet « En ligne » de la palette : recherche PubChem / ChEMBL / ChEBI (threads d'arrière-plan).

use std::collections::HashMap;
use std::sync::mpsc::{channel, Receiver, Sender};

use egui::{CornerRadius, FontId, Rect, RichText, Sense, Stroke, StrokeKind, Ui};
use structura_core::Molecule;
use structura_net::{describe_error, Hit, NetError, Source};

use crate::app::{StructuraApp, ToastKind};
use crate::canvas::render;
use crate::theme;

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum Mode {
    Name,
    Formula,
    Similar,
    Substructure,
}

enum Msg {
    Hits(u64, Result<Vec<Hit>, NetError>),
    Suggest(String, Vec<String>),
    Fetched(Result<Molecule, NetError>),
}

pub struct OnlineState {
    pub query: String,
    pub mode: Mode,
    pub sources: [bool; 3],
    pub threshold: u8,
    pub hits: Vec<Hit>,
    pub selected: Option<usize>,
    pub suggestions: Vec<String>,
    pub error: Option<String>,
    thumbs: HashMap<String, Option<Molecule>>,
    seq: u64,
    searching: bool,
    fetching: bool,
    edit_at: f64,
    last_suggest: String,
    tx: Sender<Msg>,
    rx: Receiver<Msg>,
}

impl Default for OnlineState {
    fn default() -> Self {
        let (tx, rx) = channel();
        OnlineState {
            query: String::new(),
            mode: Mode::Name,
            sources: [true, false, false],
            threshold: 90,
            hits: vec![],
            selected: None,
            suggestions: vec![],
            error: None,
            thumbs: HashMap::new(),
            seq: 0,
            searching: false,
            fetching: false,
            edit_at: 0.0,
            last_suggest: String::new(),
            tx,
            rx,
        }
    }
}

impl StructuraApp {
    fn online_search(&mut self, ctx: &egui::Context) {
        let q = self.online.query.trim().to_string();
        let mode = self.online.mode;
        let active_smiles = self.active_piece().map(|p| crate::io::smiles_of(&p.molecule));
        if q.is_empty() && matches!(mode, Mode::Name | Mode::Formula) {
            return;
        }
        if matches!(mode, Mode::Similar | Mode::Substructure) && active_smiles.as_deref().map(|s| s.is_empty()).unwrap_or(true) {
            self.online.error = Some(crate::i18n::tr("Sélectionnez d'abord une molécule sur le canevas.").into());
            return;
        }
        let sources: Vec<Source> = Source::ALL.iter().zip(self.online.sources).filter(|(_, on)| *on).map(|(s, _)| *s).collect();
        let sources = if sources.is_empty() { vec![Source::PubChem] } else { sources };
        self.online.seq += 1;
        let seq = self.online.seq;
        self.online.searching = true;
        self.online.error = None;
        self.online.suggestions.clear();
        let (tx, ctx, thr) = (self.online.tx.clone(), ctx.clone(), self.online.threshold);
        std::thread::spawn(move || {
            let r = match mode {
                Mode::Name => structura_net::search(&q, &sources, 25),
                Mode::Formula => structura_net::search_by_formula(&q, 25),
                Mode::Similar => structura_net::similar_to(&active_smiles.unwrap_or_default(), thr, 25),
                Mode::Substructure => structura_net::substructure(&active_smiles.unwrap_or_default(), 25),
            };
            let _ = tx.send(Msg::Hits(seq, r));
            ctx.request_repaint();
        });
    }

    fn online_poll(&mut self) {
        let lang = crate::i18n::get();
        while let Ok(m) = self.online.rx.try_recv() {
            match m {
                Msg::Hits(seq, r) => {
                    if seq != self.online.seq {
                        continue;
                    }
                    self.online.searching = false;
                    match r {
                        Ok(h) => {
                            self.online.hits = h;
                            self.online.selected = if self.online.hits.is_empty() { None } else { Some(0) };
                        }
                        Err(e) => {
                            self.online.hits.clear();
                            self.online.selected = None;
                            let mut s = describe_error(&e, lang);
                            if matches!(e, NetError::Network(_)) {
                                s.push_str("\n");
                                s.push_str(crate::i18n::tr("Hors ligne ? Le catalogue local (onglet Molécules) reste disponible."));
                            }
                            self.online.error = Some(s);
                        }
                    }
                }
                Msg::Suggest(q, v) => {
                    if q == self.online.query.trim() {
                        self.online.suggestions = v;
                    }
                }
                Msg::Fetched(r) => {
                    self.online.fetching = false;
                    match r {
                        Ok(mut m) => {
                            if !m.has_coords() {
                                structura_core::io::layout::compute_2d_coords(&mut m);
                            }
                            let name = m.name.clone();
                            self.add_molecules(vec![m]);
                            self.toast(ToastKind::Ok, crate::i18n::trn("« {n} » ajouté au canevas.", &[("n", name)]));
                        }
                        Err(e) => self.toast(ToastKind::Err, describe_error(&e, lang)),
                    }
                }
            }
        }
    }

    pub fn online_ui(&mut self, ui: &mut Ui) {
        self.online_poll();
        let c = theme::colors_of(ui);
        let dark = self.dark();
        let ctx = ui.ctx().clone();
        let now = ui.input(|i| i.time);

        ui.horizontal(|ui| {
            let te = ui.add(
                egui::TextEdit::singleline(&mut self.online.query)
                    .hint_text(crate::i18n::tr("🔍 Nom, formule, identifiant…"))
                    .desired_width(ui.available_width() - 34.0),
            );
            if te.changed() {
                self.online.edit_at = now;
            }
            let go = te.lost_focus() && ui.input(|i| i.key_pressed(egui::Key::Enter));
            let click = ui.button("⏎").on_hover_text(crate::i18n::tr("Rechercher")).clicked();
            if go || click {
                self.online_search(&ctx);
            }
        });
        // autocomplétion avec anti-rebond
        let q = self.online.query.trim().to_string();
        if self.online.mode == Mode::Name && q.chars().count() >= 3 && q != self.online.last_suggest {
            if now - self.online.edit_at > 0.4 {
                self.online.last_suggest = q.clone();
                let (tx, cx) = (self.online.tx.clone(), ctx.clone());
                std::thread::spawn(move || {
                    if let Ok(v) = structura_net::autocomplete(&q, 6) {
                        let _ = tx.send(Msg::Suggest(q, v));
                        cx.request_repaint();
                    }
                });
            } else {
                ctx.request_repaint_after(std::time::Duration::from_millis(150));
            }
        }
        let mut pick: Option<String> = None;
        if !self.online.suggestions.is_empty() {
            ui.horizontal_wrapped(|ui| {
                for s in self.online.suggestions.iter().take(6) {
                    if ui.small_button(s).clicked() {
                        pick = Some(s.clone());
                    }
                }
            });
        }
        if let Some(s) = pick {
            self.online.query = s;
            self.online.last_suggest = self.online.query.clone();
            self.online_search(&ctx);
        }

        ui.horizontal_wrapped(|ui| {
            for (m, l) in [
                (Mode::Name, crate::i18n::tr("Nom")),
                (Mode::Formula, crate::i18n::tr("Formule")),
                (Mode::Similar, crate::i18n::tr("Similaire")),
                (Mode::Substructure, crate::i18n::tr("Sous-structure")),
            ] {
                ui.selectable_value(&mut self.online.mode, m, l);
            }
            ui.separator();
            for (i, s) in Source::ALL.iter().enumerate() {
                ui.add_enabled(self.online.mode == Mode::Name, egui::Checkbox::new(&mut self.online.sources[i], s.label()));
            }
        });
        if self.online.mode == Mode::Similar {
            ui.add(egui::Slider::new(&mut self.online.threshold, 50..=100).text(crate::i18n::tr("seuil %")));
        }
        if matches!(self.online.mode, Mode::Similar | Mode::Substructure) {
            let nm = self.active_piece().map(|p| p.display_name());
            ui.label(theme::dim(ui, match nm {
                Some(n) => crate::i18n::trn("Molécule de référence : {n}", &[("n", n)]),
                None => crate::i18n::tr("Sélectionnez d'abord une molécule sur le canevas.").to_string(),
            }));
        }
        if self.online.searching {
            ui.horizontal(|ui| {
                ui.spinner();
                ui.label(theme::dim(ui, crate::i18n::tr("Recherche en cours…")));
            });
        }
        if let Some(e) = &self.online.error {
            ui.colored_label(c.bad, e);
        }
        ui.add_space(4.0);

        let mut add: Option<Hit> = None;
        let mut sel = self.online.selected;
        let h = ui.available_height();
        egui::ScrollArea::vertical().auto_shrink([false, false]).max_height(h).show(ui, |ui| {
            for (i, hit) in self.online.hits.iter().enumerate() {
                let mol = self.online.thumbs.entry(hit.id.clone()).or_insert_with(|| {
                    hit.smiles.as_deref().and_then(|s| structura_core::io::smiles::parse_smiles(s).ok()).map(|mut m| {
                        structura_core::io::layout::compute_2d_coords(&mut m);
                        m
                    })
                });
                let w = ui.available_width();
                let (rect, resp) = ui.allocate_exact_size(egui::vec2(w, 56.0), Sense::click());
                let on = sel == Some(i);
                ui.painter().rect_filled(rect, CornerRadius::same(10), if on { theme::lighten(c.bg_card, 0.06) } else { c.bg_card });
                ui.painter().rect_stroke(rect, CornerRadius::same(10), Stroke::new(if on || resp.hovered() { 1.5 } else { 1.0 }, if on { c.accent } else { c.border }), StrokeKind::Inside);
                let th = Rect::from_min_size(rect.min + egui::vec2(6.0, 3.0), egui::vec2(60.0, 50.0));
                if let Some(m) = mol {
                    render::draw_thumbnail(ui.painter(), th, m, dark, c.bond);
                }
                let tx = th.right() + 8.0;
                let name: String = hit.name.chars().take(((rect.right() - tx) / 7.3) as usize).collect();
                ui.painter().text(egui::pos2(tx, rect.top() + 16.0), egui::Align2::LEFT_CENTER, name, FontId::proportional(13.0), c.text);
                ui.painter().text(
                    egui::pos2(tx, rect.top() + 36.0),
                    egui::Align2::LEFT_CENTER,
                    format!("{} · {}", hit.source.label(), hit.formula.clone().unwrap_or_default()),
                    FontId::proportional(11.0),
                    c.text_dim,
                );
                if resp.clicked() {
                    sel = Some(i);
                }
                if resp.double_clicked() {
                    add = Some(hit.clone());
                }
                ui.add_space(3.0);
            }
            // détails
            if let Some(hit) = sel.and_then(|i| self.online.hits.get(i)) {
                egui::CollapsingHeader::new(RichText::new(crate::i18n::tr("Détails")).strong()).id_salt("online_details").default_open(true).show(ui, |ui| {
                  theme::card(ui).show(ui, |ui| {
                    ui.set_max_width(ui.available_width());
                    ui.label(RichText::new(&hit.name).strong().size(15.0));
                    if let Some(f) = &hit.formula {
                        ui.label(crate::rich::formula_job(f, 14.0, c.accent));
                    }
                    if let Some(m) = hit.mass {
                        ui.label(format!("{m:.3} g/mol"));
                    }
                    ui.label(theme::dim(ui, format!("{} · {}", hit.source.label(), hit.id)));
                    if let Some(i) = &hit.iupac {
                        ui.label(RichText::new(crate::i18n::tr("Nom IUPAC")).small().color(c.text_dim));
                        ui.label(i);
                    }
                    if !hit.synonyms.is_empty() {
                        ui.label(RichText::new(crate::i18n::tr("Synonymes")).small().color(c.text_dim));
                        ui.label(hit.synonyms.iter().take(8).cloned().collect::<Vec<_>>().join(", "));
                    }
                    if let Some(d) = &hit.description {
                        ui.label(theme::dim(ui, d));
                    }
                    ui.hyperlink_to(crate::i18n::tr("Ouvrir la page"), &hit.url);
                    ui.horizontal(|ui| {
                        if ui.add_enabled(!self.online.fetching, egui::Button::new(crate::i18n::tr("＋ Ajouter au canevas"))).clicked() {
                            add = Some(hit.clone());
                        }
                        if self.online.fetching {
                            ui.spinner();
                        }
                    });
                  });
                });
            } else if !self.online.searching && self.online.error.is_none() && self.online.hits.is_empty() {
                theme::card(ui).show(ui, |ui| {
                    ui.vertical_centered(|ui| {
                        ui.label(RichText::new("🌐").size(28.0));
                        ui.label(theme::dim(ui, crate::i18n::tr("Cherchez une molécule sur PubChem, ChEMBL ou ChEBI. Nécessite une connexion Internet.")));
                    });
                });
            }
        });
        self.online.selected = sel;
        if let Some(hit) = add {
            self.online.fetching = true;
            let (tx, cx) = (self.online.tx.clone(), ctx);
            std::thread::spawn(move || {
                let _ = tx.send(Msg::Fetched(structura_net::fetch_molecule(&hit)));
                cx.request_repaint();
            });
        }
    }
}
