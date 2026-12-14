use egui::{RichText, Ui};
use structura_sim::{builtin_rules, predict};

use super::{fmt_sci, MolSrc};
use crate::app::{StructuraApp, ToastKind};
use crate::theme;

impl StructuraApp {
    fn reactant_sources(&self) -> Vec<MolSrc> {
        let mut v: Vec<MolSrc> = self
            .doc
            .pieces
            .iter()
            .filter(|p| self.inspector.react_pieces.contains(&p.id))
            .map(|p| MolSrc::Piece(p.id))
            .collect();
        v.extend(self.inspector.react_named.iter().map(|i| MolSrc::Named(*i)));
        v
    }

    pub(super) fn tab_reactions(&mut self, ui: &mut Ui) {
        let c = theme::colors_of(ui);
        let known = self.enzyme_list();
        super::env_editor(ui, &mut self.inspector.env, &known, &mut self.inspector.enzyme_text);

        theme::section_title(ui, crate::i18n::tr("Réactifs (1 à 3)"));
        let total = self.reactant_sources().len();
        let mut toggles: Vec<(u64, bool)> = vec![];
        theme::card(ui).show(ui, |ui| {
            ui.set_min_width(ui.available_width());
            if self.doc.pieces.is_empty() {
                ui.label(theme::dim(ui, crate::i18n::tr("Le canevas est vide : ajoutez des molécules ou choisissez-en ci-dessous.")));
            }
            for (i, p) in self.doc.pieces.iter().enumerate() {
                let mut on = self.inspector.react_pieces.contains(&p.id);
                let before = on;
                let enabled = on || total < 3;
                ui.add_enabled_ui(enabled, |ui| {
                    ui.checkbox(&mut on, crate::i18n::trn("Canevas {i} · {n}", &[("i", (i + 1).to_string()), ("n", p.display_name())]));
                });
                if on != before {
                    toggles.push((p.id, on));
                }
            }
        });
        for (id, on) in toggles {
            if on {
                self.inspector.react_pieces.insert(id);
            } else {
                self.inspector.react_pieces.remove(&id);
            }
        }
        self.inspector.react_pieces.retain(|id| self.doc.piece(*id).is_some());

        // molécules nommées
        let mut remove_named = None;
        for (k, i) in self.inspector.react_named.iter().enumerate() {
            ui.horizontal(|ui| {
                ui.label(RichText::new("📚").color(c.accent));
                ui.label(self.lib.named.get(*i).map(|n| n.name.as_str()).unwrap_or("?"));
                if ui.small_button("✕").clicked() {
                    remove_named = Some(k);
                }
            });
        }
        if let Some(k) = remove_named {
            self.inspector.react_named.remove(k);
        }
        let total = self.reactant_sources().len();
        if total < 3 {
            ui.horizontal(|ui| {
                ui.add(egui::TextEdit::singleline(&mut self.inspector.react_filter).hint_text(crate::i18n::tr("🔍 filtrer…")).desired_width(90.0));
                let f = self.inspector.react_filter.to_lowercase();
                egui::ComboBox::from_id_salt("react_named_combo").selected_text(crate::i18n::tr("＋ molécule nommée (ATP, H₂O…)")).width(190.0).show_ui(ui, |ui| {
                    for (i, n) in self.lib.named.iter().enumerate() {
                        if n.mol.is_none() || (!f.is_empty() && !n.name.to_lowercase().contains(&f)) {
                            continue;
                        }
                        if ui.selectable_label(false, &n.name).clicked() {
                            self.inspector.react_named.push(i);
                        }
                    }
                });
            });
        }

        ui.add_space(6.0);
        let srcs = self.reactant_sources();
        let can_run = !srcs.is_empty();
        ui.horizontal(|ui| {
            let b = ui.add_enabled(can_run, egui::Button::new(RichText::new(crate::i18n::tr("⚡ Prédire les réactions")).strong()).fill(c.accent.gamma_multiply(0.85)));
            if b.clicked() {
                let mols: Vec<_> = srcs.iter().filter_map(|s| self.resolve(*s).map(|(_, m)| m)).collect();
                self.inspector.outcomes = predict(&mols, &self.inspector.env);
                self.inspector
                    .outcomes
                    .sort_by(|a, b| b.probability.partial_cmp(&a.probability).unwrap_or(std::cmp::Ordering::Equal));
                self.inspector.react_ran = true;
            }
            if !can_run {
                ui.label(theme::dim(ui, crate::i18n::tr("Sélectionnez au moins un réactif.")));
            }
        });

        ui.add_space(4.0);
        if self.inspector.outcomes.is_empty() {
            if self.inspector.react_ran {
                theme::card(ui).show(ui, |ui| {
                    ui.label(crate::i18n::tr("Aucune réaction plausible trouvée pour ces réactifs."));
                    ui.label(theme::dim(ui, crate::i18n::tr("Essayez d'ajouter un partenaire (ATP, eau…) ou une enzyme dans l'environnement.")));
                });
            }
            return;
        }
        let mut to_net = false;
        ui.horizontal(|ui| {
            if ui.button(crate::i18n::tr("🕸 Exporter en réseau")).on_hover_text(crate::i18n::tr("Ouvrir ces réactions dans l'onglet Réseau (1 mM par réactif)")).clicked() {
                to_net = true;
            }
        });
        if to_net {
            let mut reac: Vec<String> = vec![];
            let mut prod: Vec<String> = vec![];
            for o in &self.inspector.outcomes {
                if let Ok(eq) = structura_lang::parse_equation(&o.equation) {
                    reac.extend(eq.reactants.iter().map(|t| t.species.trim().to_string()));
                    prod.extend(eq.products.iter().map(|t| t.species.trim().to_string()));
                }
            }
            reac.sort();
            reac.dedup();
            let initial: Vec<(String, f64)> = reac.into_iter().filter(|n| !prod.contains(n)).map(|n| (n, 1.0)).collect();
            let net = structura_lang::network::from_outcomes(&self.inspector.outcomes, &initial);
            self.open_network(&net);
        }
        let classes: std::collections::HashMap<String, String> = builtin_rules().into_iter().map(|r| (r.id, r.class)).collect();
        let mut apply: Option<usize> = None;
        for (i, o) in self.inspector.outcomes.iter().enumerate() {
            theme::card(ui).show(ui, |ui| {
                ui.set_min_width(ui.available_width());
                ui.horizontal(|ui| {
                    ui.label(RichText::new(crate::i18n::rule_name(&o.rule_id, &o.rule_name)).strong());
                    if let Some(cl) = classes.get(&o.rule_id) {
                        theme::chip(ui, &crate::i18n::domain_text(cl), c.text_dim.gamma_multiply(0.7));
                    }
                });
                ui.horizontal(|ui| {
                    theme::prob_bar(ui, o.probability, c.accent, (ui.available_width() - 60.0).max(40.0));
                    ui.label(RichText::new(format!("{:.1} %", o.probability * 100.0)).strong().monospace());
                });
                ui.add_space(2.0);
                crate::equation::render_mhchem(ui, &o.equation, 17.0);
                ui.add_space(2.0);
                egui::Grid::new(("rx_grid", i)).num_columns(4).spacing([12.0, 2.0]).show(ui, |ui| {
                    ui.label(theme::dim(ui, "ΔG"));
                    ui.label(RichText::new(format!("{:+.1} kJ/mol", o.delta_g_kj)).monospace().color(if o.delta_g_kj < 0.0 { c.good } else { c.accent2 }));
                    ui.label(theme::dim(ui, "Ea"));
                    ui.label(RichText::new(format!("{:.1} kJ/mol", o.activation_kj)).monospace());
                    ui.end_row();
                    ui.label(theme::dim(ui, "k"));
                    ui.label(RichText::new(format!("{} s⁻¹", fmt_sci(o.rate_constant))).monospace());
                    ui.label(theme::dim(ui, "Keq"));
                    ui.label(RichText::new(fmt_sci(o.k_eq)).monospace());
                    ui.end_row();
                });
                ui.horizontal(|ui| {
                    if o.catalyzed {
                        theme::chip(ui, crate::i18n::tr("✔ Catalysée"), c.good);
                    } else {
                        theme::chip(ui, crate::i18n::tr("Non catalysée"), c.text_dim.gamma_multiply(0.7));
                    }
                    ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                        if ui.add_enabled(!o.products.is_empty(), egui::Button::new(crate::i18n::tr("＋ Appliquer"))).on_hover_text(crate::i18n::tr("Ajouter les produits au canevas")).clicked() {
                            apply = Some(i);
                        }
                    });
                });
            });
        }
        if let Some(i) = apply {
            let mut prods = self.inspector.outcomes[i].products.clone();
            for m in &mut prods {
                if !m.has_coords() || m.atoms.len() > 1 && m.atoms.iter().all(|a| a.pos.len() < 1e-9) {
                    structura_core::io::layout::compute_2d_coords(m);
                }
            }
            let n = prods.len();
            self.add_molecules(prods);
            self.toast(ToastKind::Ok, crate::i18n::trn("{n} produit(s) ajouté(s) au canevas.", &[("n", n.to_string())]));
        }
    }
}
