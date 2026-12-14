use egui::{RichText, Sense, Ui};
use std::hash::{Hash, Hasher};
use structura_sim::{analyze_pair, intramolecular, InteractionReport};

use super::{env_key, fmt_sci, mol_picker, InteractionCache, MolSrc};
use crate::app::StructuraApp;
use crate::document::topo_hash;
use crate::theme::{self, Colors};

/// Affiche les lignes d'un rapport ; renvoie l'indice de la ligne survolée.
fn report_rows(ui: &mut Ui, rep: &InteractionReport, c: &Colors, id: &str) -> Option<usize> {
    let mut hovered = None;
    if rep.interactions.is_empty() {
        ui.label(theme::dim(ui, crate::i18n::tr("Aucune interaction significative détectée.")));
        return None;
    }
    for (i, it) in rep.interactions.iter().enumerate() {
        let resp = theme::card(ui)
            .inner_margin(egui::Margin::symmetric(10, 7))
            .show(ui, |ui| {
                ui.set_min_width(ui.available_width());
                ui.push_id((id, i), |ui| {
                    ui.horizontal(|ui| {
                        ui.label(RichText::new(crate::i18n::interaction_label(it.kind)).strong());
                        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                            ui.label(RichText::new(format!("{:+.1} kJ/mol", it.energy_kj)).monospace().color(if it.energy_kj < 0.0 { c.good } else { c.accent2 }));
                        });
                    });
                    ui.horizontal(|ui| {
                        theme::prob_bar(ui, it.probability, c.accent, (ui.available_width() - 56.0).max(40.0));
                        ui.label(RichText::new(format!("{:.0} %", it.probability * 100.0)).monospace());
                    });
                    if !it.explanation.is_empty() {
                        ui.label(RichText::new(&it.explanation).small().color(c.text_dim));
                    }
                });
            })
            .response
            .interact(Sense::hover());
        if resp.hovered() {
            hovered = Some(i);
        }
    }
    hovered
}

impl StructuraApp {
    pub(super) fn tab_interactions(&mut self, ui: &mut Ui) {
        let c = theme::colors_of(ui);
        let known = self.enzyme_list();
        super::env_editor(ui, &mut self.inspector.env, &known, &mut self.inspector.enzyme_text);

        let Some(a_id) = self.active_id() else {
            ui.label(theme::dim(ui, crate::i18n::tr("Aucune molécule active.")));
            return;
        };
        let choices = self.mol_choices();
        // partenaire par défaut : une autre molécule du canevas, sinon l'eau
        // new active molecule -> pick a fresh default partner (not itself)
        if self.inspector.partner_for != Some(a_id) {
            self.inspector.partner_for = Some(a_id);
            if self.inspector.partner == Some(MolSrc::Piece(a_id)) {
                self.inspector.partner = None;
            }
        }
        if self.inspector.partner.is_none() {
            self.inspector.partner = self
                .doc
                .pieces
                .iter()
                .find(|p| p.id != a_id)
                .map(|p| MolSrc::Piece(p.id))
                .or_else(|| self.lib.named.iter().position(|n| n.name.to_lowercase() == "water" && n.mol.is_some()).map(MolSrc::Named));
        }
        if let Some(MolSrc::Piece(id)) = self.inspector.partner {
            if self.doc.piece(id).is_none() {
                self.inspector.partner = None;
            }
        }

        theme::section_title(ui, crate::i18n::tr("Partenaire"));
        let mut partner = self.inspector.partner;
        mol_picker(ui, "partner_combo", &mut partner, &choices);
        self.inspector.partner = partner;

        let a_mol = self.doc.piece(a_id).map(|p| p.molecule.clone());
        let a_name = self.doc.piece(a_id).map(|p| p.display_name()).unwrap_or_default();
        let Some(a_mol) = a_mol else { return };
        let partner_res = partner.and_then(|p| self.resolve(p));

        // calcul (avec cache)
        let b_hash = partner_res.as_ref().map(|(_, m)| topo_hash(m)).unwrap_or(0);
        let key = {
            let mut h = std::collections::hash_map::DefaultHasher::new();
            (a_id, topo_hash(&a_mol), b_hash, env_key(&self.inspector.env)).hash(&mut h);
            h.finish()
        };
        if self.inspector.inter.as_ref().map(|c| c.key != key).unwrap_or(true) {
            let env = self.inspector.env.clone();
            let inter = partner_res.as_ref().map(|(_, b)| analyze_pair(&a_mol, b, &env)).unwrap_or_default();
            let intra = intramolecular(&a_mol, &env);
            self.inspector.inter = Some(InteractionCache { key, inter, intra });
        }
        let Some(cache) = self.inspector.inter.as_ref() else { return };

        let mut hover_inter: Option<usize> = None;
        let mut hover_intra: Option<usize> = None;

        ui.add_space(6.0);
        ui.label(RichText::new(match &partner_res {
            Some((bn, _)) => format!("{a_name}  ⇄  {bn}"),
            None => crate::i18n::tr("Choisissez un partenaire").to_string(),
        })
        .strong()
        .size(15.0));

        if partner_res.is_some() {
            let rep = &cache.inter;
            theme::card(ui).show(ui, |ui| {
                ui.set_min_width(ui.available_width());
                ui.label(theme::dim(ui, crate::i18n::tr("Probabilité de liaison (complexe formé)")));
                ui.horizontal(|ui| {
                    theme::prob_bar(ui, rep.binding_probability, c.accent2, (ui.available_width() - 62.0).max(40.0));
                    ui.label(RichText::new(format!("{:.1} %", rep.binding_probability * 100.0)).strong().monospace());
                });
                ui.horizontal(|ui| {
                    ui.label(RichText::new(format!("Kd ≈ {} mol/L", fmt_sci(rep.kd_molar))).monospace());
                    ui.label(theme::dim(ui, crate::i18n::trn("· énergie espérée {e} kJ/mol", &[("e", format!("{:+.1}", rep.expected_energy_kj))])));
                });
            });
            ui.add_space(4.0);
            hover_inter = report_rows(ui, rep, &c, "inter");
        }

        theme::section_title(ui, crate::i18n::tr("Intramoléculaire"));
        hover_intra = report_rows(ui, &cache.intra, &c, "intra").or(hover_intra);

        // surbrillance sur le canevas
        if let Some(i) = hover_inter {
            let it = &cache.inter.interactions[i];
            match partner {
                Some(MolSrc::Piece(pb)) => self.overlay = Some((a_id, it.atoms_a.clone(), pb, it.atoms_b.clone())),
                _ => self.group_hl = Some((a_id, it.atoms_a.clone())),
            }
        } else if let Some(i) = hover_intra {
            let it = &cache.intra.interactions[i];
            self.overlay = Some((a_id, it.atoms_a.clone(), a_id, it.atoms_b.clone()));
        }

        // partenaire de la bibliothèque : l'ajouter au canevas
        if let (Some(MolSrc::Named(i)), Some((_, m))) = (partner, &partner_res) {
            ui.add_space(6.0);
            if ui.button(crate::i18n::tr("＋ Ajouter le partenaire au canevas")).clicked() {
                let mut m = m.clone();
                if m.name.is_empty() {
                    m.name = self.lib.named[i].name.clone();
                }
                let ids = self.add_molecules(vec![m]);
                if let Some(id) = ids.first() {
                    self.inspector.partner = Some(MolSrc::Piece(*id));
                }
                self.active = Some(a_id);
            }
        }
    }
}
