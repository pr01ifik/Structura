use egui::{RichText, Ui};

use crate::app::{StructuraApp, ToastKind};
use crate::rich;
use crate::theme;

impl StructuraApp {
    pub(super) fn tab_properties(&mut self, ui: &mut Ui) {
        let c = theme::colors_of(ui);
        self.refresh_props();
        let Some(piece) = self.active_piece() else {
            theme::card(ui).show(ui, |ui| {
                ui.vertical_centered(|ui| {
                    ui.label(RichText::new("⬡").size(34.0).color(c.accent));
                    ui.label(crate::i18n::tr("Aucune molécule"));
                    ui.label(theme::dim(ui, crate::i18n::tr("Ajoutez une brique, dessinez ou importez une structure.")));
                });
            });
            return;
        };
        let pid = piece.id;
        let mol = piece.molecule.clone();
        let name = piece.display_name();
        let ports = piece.ports.clone();
        let desc = self.inspector.props.as_ref().map(|p| p.desc.clone());

        // en-tête
        ui.label(RichText::new(&name).heading());
        ui.label(rich::formula_job(&mol.formula(), 24.0, c.accent));
        ui.horizontal(|ui| {
            ui.label(RichText::new(format!("{:.3} g/mol", mol.molar_mass())).strong());
            let q = mol.net_charge();
            let (txt, col) = match q {
                0 => (crate::i18n::tr("neutre").to_string(), c.text_dim),
                q if q > 0 => (crate::i18n::trn("charge +{q}", &[("q", q.to_string())]), c.accent2),
                q => (crate::i18n::trn("charge {q}", &[("q", q.to_string())]), c.accent2),
            };
            theme::chip(ui, &txt, col.gamma_multiply(0.8));
        });
        let vi = mol.valence_issues();
        if !vi.is_empty() {
            let lang = crate::i18n::get();
            let tip: Vec<String> = vi.iter().take(6).map(|i| i.message(lang)).collect();
            theme::chip(ui, crate::i18n::tr("⚠ valence"), c.bad).on_hover_text(tip.join("\n"));
        }
        let mut rename = name.clone();
        ui.horizontal(|ui| {
            ui.label(theme::dim(ui, crate::i18n::tr("Nom")));
            if ui.add(egui::TextEdit::singleline(&mut rename).desired_width(f32::INFINITY)).changed() {
                if let Some(p) = self.doc.piece_mut(pid) {
                    p.name = rename.clone();
                }
            }
        });

        // descripteurs
        theme::section_title(ui, crate::i18n::tr("Descripteurs"));
        match desc {
            Some(d) => {
                theme::card(ui).show(ui, |ui| {
                    egui::Grid::new("desc_grid").num_columns(2).striped(true).spacing([16.0, 4.0]).show(ui, |ui| {
                        let row = |ui: &mut Ui, k: &str, v: String| {
                            ui.label(theme::dim(ui, k));
                            ui.label(RichText::new(v).monospace());
                            ui.end_row();
                        };
                        row(ui, crate::i18n::tr("Atomes lourds"), d.heavy_atoms.to_string());
                        row(ui, crate::i18n::tr("Donneurs de liaison H"), d.h_bond_donors.to_string());
                        row(ui, crate::i18n::tr("Accepteurs de liaison H"), d.h_bond_acceptors.to_string());
                        row(ui, crate::i18n::tr("Liaisons rotatives"), d.rotatable_bonds.to_string());
                        row(ui, crate::i18n::tr("Cycles"), d.rings.to_string());
                        row(ui, crate::i18n::tr("Cycles aromatiques"), d.aromatic_rings.to_string());
                        row(ui, crate::i18n::tr("TPSA (Å²)"), format!("{:.1}", d.tpsa));
                        row(ui, crate::i18n::tr("logP (estimé)"), format!("{:.2}", d.logp));
                        row(ui, crate::i18n::tr("Moment dipolaire (D)"), format!("{:.2}", d.dipole_debye));
                    });
                });
                ui.add_space(4.0);
                ui.horizontal(|ui| {
                    let v = d.lipinski_violations;
                    if v == 0 {
                        theme::chip(ui, crate::i18n::tr("✔ Lipinski : 0 violation"), c.good);
                    } else if v == 1 {
                        theme::chip(ui, crate::i18n::tr("● Lipinski : 1 violation"), c.accent2);
                    } else {
                        theme::chip(ui, &crate::i18n::trn("✖ Lipinski : {v} violations", &[("v", v.to_string())]), c.bad);
                    }
                });
            }
            None => {
                ui.label(theme::dim(ui, crate::i18n::tr("Descripteurs indisponibles.")));
            }
        }

        // SMILES
        theme::section_title(ui, crate::i18n::tr("SMILES"));
        let smi = crate::io::smiles_of(&mol);
        theme::card(ui).inner_margin(egui::Margin::symmetric(8, 6)).show(ui, |ui| {
            ui.horizontal(|ui| {
                if smi.is_empty() {
                    ui.label(theme::dim(ui, crate::i18n::tr("indisponible pour l'instant")));
                } else {
                    ui.add(egui::Label::new(RichText::new(&smi).monospace().size(12.5)).wrap());
                    ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                        if ui.button(crate::i18n::tr("📋 Copier")).clicked() {
                            ui.ctx().copy_text(smi.clone());
                            self.toast(ToastKind::Ok, crate::i18n::tr("SMILES copié."));
                        }
                    });
                }
            });
        });

        // ports
        if !ports.is_empty() {
            theme::section_title(ui, crate::i18n::tr("Ports Lego"));
            theme::card(ui).show(ui, |ui| {
                for p in &ports {
                    let (sym, col) = match p.kind {
                        structura_core::PortKind::Nucleophile => ("●", c.accent2),
                        structura_core::PortKind::Electrophile => ("◯", c.accent),
                        structura_core::PortKind::Generic => ("■", c.text_dim),
                    };
                    ui.horizontal(|ui| {
                        ui.label(RichText::new(sym).color(col));
                        ui.label(&p.name);
                        ui.label(theme::dim(
                            ui,
                            match p.kind {
                                structura_core::PortKind::Nucleophile => crate::i18n::tr("nucléophile"),
                                structura_core::PortKind::Electrophile => crate::i18n::tr("électrophile"),
                                structura_core::PortKind::Generic => crate::i18n::tr("générique"),
                            },
                        ));
                    });
                }
            });
        }

        // export
        theme::section_title(ui, crate::i18n::tr("Exporter"));
        ui.horizontal_wrapped(|ui| {
            for (label, fmt) in [("MOL", "mol"), ("MRV", "mrv"), ("SMILES", "smi"), ("SVG", "svg")] {
                if ui.button(label).clicked() {
                    self.export_selection(fmt);
                }
            }
        });
        ui.add_space(4.0);
        ui.horizontal_wrapped(|ui| {
            if ui.button(crate::i18n::tr("Nettoyer 2D")).clicked() {
                self.clean_2d();
            }
            if ui.button(crate::i18n::tr("Détecter les ports")).clicked() {
                self.detect_ports_active();
            }
            if ui.button(crate::i18n::tr("Dupliquer")).clicked() {
                self.duplicate_active();
            }
        });
    }
}
