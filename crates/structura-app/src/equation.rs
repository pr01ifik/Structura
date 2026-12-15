//! Éditeur d'équations mhchem : saisie, rendu en direct, équilibrage, bilan des éléments.

use egui::{RichText, Ui};
use std::collections::BTreeMap;
use structura_lang::{parse_equation, Equation};

use crate::app::{StructuraApp, ToastKind};
use crate::rich;
use crate::theme;

pub struct EqState {
    pub input: String,
    pub saved: Vec<String>,
}

impl Default for EqState {
    fn default() -> Self {
        Self {
            input: r"\ce{C6H12O6 + 6 O2 -> 6 CO2 + 6 H2O}".to_string(),
            saved: vec![
                r"\ce{ATP + H2O <=> ADP + HPO4^2- + H+}".to_string(),
                r"\ce{Glc + ATP ->[hexokinase][Mg^2+] G6P + ADP}".to_string(),
            ],
        }
    }
}

fn terms_ui(ui: &mut Ui, terms: &[structura_lang::Term], size: f32, color: egui::Color32) {
    for (i, t) in terms.iter().enumerate() {
        let mut job = egui::text::LayoutJob::default();
        if t.coefficient > 1 {
            rich::push(&mut job, &format!("{} ", t.coefficient), rich::Sc::Normal, size, color);
        }
        let f = rich::formula_job(&t.species, size, color);
        job.sections.extend(f.sections.iter().map(|sec| {
            let mut sec = sec.clone();
            sec.byte_range = sec.byte_range.start + job.text.len()..sec.byte_range.end + job.text.len();
            sec
        }));
        job.text.push_str(&f.text);
        // le « + » fait partie de la même ligne de texte : même ligne de base que l'espèce
        if i + 1 < terms.len() {
            rich::push(&mut job, " +", rich::Sc::Normal, size, color);
        }
        ui.add(egui::Label::new(job).wrap_mode(egui::TextWrapMode::Extend));
    }
}

fn arrow_ui(ui: &mut Ui, eq: &Equation, size: f32, color: egui::Color32) {
    use structura_lang::Arrow;
    let ls = size * 0.52;
    let lay = |t: &Option<String>| t.as_ref().filter(|s| !s.trim().is_empty()).map(|s| ui.painter().layout_job(rich::formula_job(s, ls, color)));
    let ga = lay(&eq.above);
    let gb = lay(&eq.below);
    let wl = ga.as_ref().map(|g| g.size().x).unwrap_or(0.0).max(gb.as_ref().map(|g| g.size().x).unwrap_or(0.0));
    let hl = ga.as_ref().map(|g| g.size().y).unwrap_or(0.0).max(gb.as_ref().map(|g| g.size().y).unwrap_or(0.0));
    let w = (wl + 18.0).max(size * 2.0);
    let h = 2.0 * hl + size * 0.9;
    let (rect, _) = ui.allocate_exact_size(egui::vec2(w, h), egui::Sense::hover());
    let p = ui.painter();
    let y = rect.center().y;
    let (x0, x1) = (rect.left() + 3.0, rect.right() - 3.0);
    let st = egui::Stroke::new(1.6, color);
    let head = |tip: egui::Pos2, dir: f32, upper: bool, half: bool| {
        let k = size * 0.28;
        let a = egui::pos2(tip.x - dir * k, tip.y - k * 0.6);
        let b = egui::pos2(tip.x - dir * k, tip.y + k * 0.6);
        if half {
            p.line_segment([tip, if upper { a } else { b }], st);
        } else {
            p.line_segment([tip, a], st);
            p.line_segment([tip, b], st);
        }
    };
    match eq.arrow {
        Arrow::Forward => {
            p.line_segment([egui::pos2(x0, y), egui::pos2(x1, y)], st);
            head(egui::pos2(x1, y), 1.0, true, false);
        }
        Arrow::Backward => {
            p.line_segment([egui::pos2(x0, y), egui::pos2(x1, y)], st);
            head(egui::pos2(x0, y), -1.0, true, false);
        }
        Arrow::Resonance => {
            p.line_segment([egui::pos2(x0, y), egui::pos2(x1, y)], st);
            head(egui::pos2(x1, y), 1.0, true, false);
            head(egui::pos2(x0, y), -1.0, true, false);
        }
        Arrow::Equilibrium => {
            let d = size * 0.12;
            p.line_segment([egui::pos2(x0, y - d), egui::pos2(x1, y - d)], st);
            head(egui::pos2(x1, y - d), 1.0, true, true);
            p.line_segment([egui::pos2(x0, y + d), egui::pos2(x1, y + d)], st);
            head(egui::pos2(x0, y + d), -1.0, false, true);
        }
    }
    if let Some(g) = ga {
        p.galley(egui::pos2(rect.center().x - g.size().x / 2.0, rect.top() + hl - g.size().y), g, color);
    }
    if let Some(g) = gb {
        p.galley(egui::pos2(rect.center().x - g.size().x / 2.0, rect.bottom() - hl), g, color);
    }
}

/// Rend une équation analysée : espèces formatées, flèche avec étiquettes empilées.
pub fn render_equation(ui: &mut Ui, eq: &Equation, size: f32, color: egui::Color32) {
    if eq.reactants.is_empty() && eq.products.is_empty() {
        ui.label(RichText::new(eq.to_mhchem()).size(size).monospace().color(color));
        return;
    }
    ui.horizontal_wrapped(|ui| {
        ui.spacing_mut().item_spacing.x = size * 0.3;
        terms_ui(ui, &eq.reactants, size, color);
        arrow_ui(ui, eq, size, color);
        terms_ui(ui, &eq.products, size, color);
    });
}

/// Analyse + rend un texte mhchem ; en cas d'échec, affiche le texte brut et l'erreur.
pub fn render_mhchem(ui: &mut Ui, src: &str, size: f32) {
    let c = theme::colors_of(ui);
    match parse_equation(src) {
        Ok(eq) => render_equation(ui, &eq, size, c.text),
        Err(e) => {
            ui.label(RichText::new(src).monospace().size(size * 0.8));
            ui.colored_label(c.bad, crate::i18n::trn("Équation illisible : {e}", &[("e", e.to_string())]));
        }
    }
}

fn tally(terms: &[structura_lang::Term]) -> (BTreeMap<String, i64>, i32, Vec<String>) {
    let mut m: BTreeMap<String, i64> = BTreeMap::new();
    let mut charge = 0;
    let mut unknown = vec![];
    for t in terms {
        match &t.composition {
            Some(c) => {
                for (el, n) in c {
                    *m.entry(el.clone()).or_insert(0) += n * t.coefficient as i64;
                }
            }
            None => unknown.push(t.species.clone()),
        }
        charge += t.charge * t.coefficient as i32;
    }
    (m, charge, unknown)
}

impl StructuraApp {
    pub fn equation_ui(&mut self, ui: &mut Ui) {
        let c = theme::colors_of(ui);
        let parsed = parse_equation(&self.eq.input);

        ui.horizontal(|ui| {
            ui.label(RichText::new(crate::i18n::tr("mhchem")).monospace().color(c.accent));
            ui.add(
                egui::TextEdit::singleline(&mut self.eq.input)
                    .hint_text(r"\ce{2H2 + O2 -> 2H2O}")
                    .font(egui::TextStyle::Monospace)
                    .desired_width(ui.available_width()),
            );
        });
        ui.add_space(2.0);
        ui.horizontal_wrapped(|ui| {
            if ui.button(crate::i18n::tr("⚖ Équilibrer")).clicked() {
                match &parsed {
                    Ok(eq) => {
                        let mut eq = eq.clone();
                        match eq.balance() {
                            Ok(()) => {
                                let s = eq.to_mhchem();
                                if !s.is_empty() {
                                    self.eq.input = s;
                                }
                                self.toast(ToastKind::Ok, crate::i18n::tr("Équation équilibrée."));
                            }
                            Err(e) => self.toast(ToastKind::Err, crate::i18n::trn("Équilibrage impossible : {e}", &[("e", e.to_string())])),
                        }
                    }
                    Err(e) => self.toast(ToastKind::Err, crate::i18n::trn("Équation illisible : {e}", &[("e", e.to_string())])),
                }
            }
            if ui.button(crate::i18n::tr("Copier LaTeX")).clicked() {
                if let Ok(eq) = &parsed {
                    let s = eq.to_latex();
                    if s.is_empty() {
                        self.toast(ToastKind::Warn, crate::i18n::tr("Export LaTeX indisponible pour l'instant."));
                    } else {
                        ui.ctx().copy_text(s);
                        self.toast(ToastKind::Ok, crate::i18n::tr("LaTeX copié."));
                    }
                }
            }
            if ui.button(crate::i18n::tr("Copier Unicode")).clicked() {
                if let Ok(eq) = &parsed {
                    let s = eq.to_unicode();
                    if s.is_empty() {
                        self.toast(ToastKind::Warn, crate::i18n::tr("Export Unicode indisponible pour l'instant."));
                    } else {
                        ui.ctx().copy_text(s);
                        self.toast(ToastKind::Ok, crate::i18n::tr("Texte Unicode copié."));
                    }
                }
            }
            if ui.button(crate::i18n::tr("💾 Garder")).on_hover_text(crate::i18n::tr("Ajouter à la liste des équations enregistrées")).clicked()
                && parsed.is_ok()
                && !self.eq.saved.contains(&self.eq.input)
            {
                self.eq.saved.push(self.eq.input.clone());
            }
        });
        ui.add_space(4.0);

        let mut load: Option<String> = None;
        let mut remove: Option<usize> = None;
        ui.columns(2, |cols| {
            // colonne gauche : rendu + bilan
            let ui = &mut cols[0];
            egui::ScrollArea::vertical().id_salt("eq_left").auto_shrink([false, false]).show(ui, |ui| {
                theme::card(ui).show(ui, |ui| {
                    ui.set_min_width(ui.available_width());
                    match &parsed {
                        Ok(eq) => {
                            render_equation(ui, eq, 26.0, c.text);
                            ui.add_space(6.0);
                            ui.horizontal(|ui| {
                                if eq.is_balanced() {
                                    theme::chip(ui, crate::i18n::tr("✔ Équilibrée"), c.good);
                                } else {
                                    theme::chip(ui, crate::i18n::tr("✖ Non équilibrée"), c.accent2);
                                }
                            });
                        }
                        Err(e) => {
                            ui.label(RichText::new(&self.eq.input).monospace().size(18.0));
                            ui.colored_label(c.bad, crate::i18n::trn("✖ Équation illisible : {e}", &[("e", e.to_string())]));
                        }
                    }
                });
                if let Ok(eq) = &parsed {
                    let (l, lq, lu) = tally(&eq.reactants);
                    let (r, rq, ru) = tally(&eq.products);
                    let mut els: Vec<&String> = l.keys().chain(r.keys()).collect();
                    els.sort();
                    els.dedup();
                    if !els.is_empty() {
                        ui.add_space(6.0);
                        theme::section_title(ui, crate::i18n::tr("Bilan des éléments"));
                        egui::Grid::new("tally").striped(true).num_columns(4).spacing([18.0, 3.0]).show(ui, |ui| {
                            ui.label(RichText::new(crate::i18n::tr("Élément")).strong());
                            ui.label(RichText::new(crate::i18n::tr("Réactifs")).strong());
                            ui.label(RichText::new(crate::i18n::tr("Produits")).strong());
                            ui.label("");
                            ui.end_row();
                            for el in els {
                                let a = l.get(el).copied().unwrap_or(0);
                                let b = r.get(el).copied().unwrap_or(0);
                                ui.label(el);
                                ui.label(a.to_string());
                                ui.label(b.to_string());
                                ui.label(if a == b { RichText::new("✔").color(c.good) } else { RichText::new("✖").color(c.bad) });
                                ui.end_row();
                            }
                            ui.label(crate::i18n::tr("charge"));
                            ui.label(lq.to_string());
                            ui.label(rq.to_string());
                            ui.label(if lq == rq { RichText::new("✔").color(c.good) } else { RichText::new("✖").color(c.bad) });
                            ui.end_row();
                        });
                    }
                    let unknown: Vec<&String> = lu.iter().chain(ru.iter()).collect();
                    if !unknown.is_empty() {
                        ui.label(
                            RichText::new(crate::i18n::trn(
                                "Composition inconnue : {s}",
                                &[("s", unknown.iter().map(|s| s.as_str()).collect::<Vec<_>>().join(", "))],
                            ))
                            .small()
                            .color(c.text_dim),
                        );
                    }
                }
            });

            // colonne droite : équations enregistrées
            let ui = &mut cols[1];
            theme::section_title(ui, crate::i18n::tr("Équations enregistrées"));
            egui::ScrollArea::vertical().id_salt("eq_right").auto_shrink([false, false]).show(ui, |ui| {
                if self.eq.saved.is_empty() {
                    ui.label(theme::dim(ui, crate::i18n::tr("Aucune équation enregistrée. Utilisez « Garder ».")));
                }
                for (i, s) in self.eq.saved.iter().enumerate() {
                    theme::card(ui).inner_margin(egui::Margin::symmetric(10, 8)).show(ui, |ui| {
                        ui.set_min_width(ui.available_width());
                        render_mhchem(ui, s, 18.0);
                        ui.add_space(4.0);
                        ui.horizontal(|ui| {
                            if ui.small_button(crate::i18n::tr("↩ Charger")).on_hover_text(crate::i18n::tr("Charger dans l'éditeur")).clicked() {
                                load = Some(s.clone());
                            }
                            if ui.small_button("×").on_hover_text(crate::i18n::tr("Supprimer")).clicked() {
                                remove = Some(i);
                            }
                        });
                    });
                    ui.add_space(4.0);
                }
            });
        });
        if let Some(s) = load {
            self.eq.input = s;
        }
        if let Some(i) = remove {
            self.eq.saved.remove(i);
        }
    }
}
