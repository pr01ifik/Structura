use egui::{RichText, Ui};
use egui_plot::{Legend, Line, Plot, PlotPoints};
use structura_sim::{simulate, Species};

use super::{mol_picker, MolSrc, SimRow};
use crate::app::{StructuraApp, ToastKind};
use crate::theme;

impl StructuraApp {
    pub fn poll_simulation(&mut self, ctx: &egui::Context) {
        let Some(rx) = &self.inspector.sim_rx else { return };
        match rx.try_recv() {
            Ok(r) => {
                self.inspector.sim_rx = None;
                self.inspector.sim_error = None;
                let empty = r.times.is_empty();
                self.inspector.sim_result = Some(r);
                if empty {
                    self.toast(ToastKind::Warn, crate::i18n::tr("Simulation terminée, mais sans données."));
                } else {
                    self.toast(ToastKind::Ok, crate::i18n::tr("Simulation terminée."));
                }
            }
            Err(std::sync::mpsc::TryRecvError::Empty) => {
                ctx.request_repaint_after(std::time::Duration::from_millis(80));
            }
            Err(std::sync::mpsc::TryRecvError::Disconnected) => {
                self.inspector.sim_rx = None;
                self.inspector.sim_error = Some(crate::i18n::tr("La simulation s'est interrompue de façon inattendue.").into());
                self.toast(ToastKind::Err, crate::i18n::tr("La simulation a échoué."));
            }
        }
    }

    pub(super) fn tab_simulation(&mut self, ui: &mut Ui) {
        let c = theme::colors_of(ui);
        let known = self.enzyme_list();
        super::env_editor(ui, &mut self.inspector.env, &known, &mut self.inspector.enzyme_text);

        theme::section_title(ui, crate::i18n::tr("Espèces initiales"));
        let choices = self.mol_choices();
        let mut remove = None;
        theme::card(ui).show(ui, |ui| {
            ui.set_min_width(ui.available_width());
            if self.inspector.sim_rows.is_empty() {
                ui.label(theme::dim(ui, crate::i18n::tr("Ajoutez des espèces avec leur nombre de molécules.")));
            }
            for (i, row) in self.inspector.sim_rows.iter_mut().enumerate() {
                ui.horizontal(|ui| {
                    let mut cur = Some(row.src);
                    ui.push_id(("simrow", i), |ui| {
                        ui.scope(|ui| {
                            ui.set_max_width(ui.available_width() - 130.0);
                            mol_picker(ui, &format!("sim_sp_{i}"), &mut cur, &choices);
                        });
                    });
                    if let Some(s) = cur {
                        row.src = s;
                    }
                    ui.add(egui::DragValue::new(&mut row.count).range(0..=10_000_000u64).speed(10.0));
                    if ui.small_button("✕").clicked() {
                        remove = Some(i);
                    }
                });
            }
        });
        if let Some(i) = remove {
            self.inspector.sim_rows.remove(i);
        }
        ui.horizontal(|ui| {
            if ui.button(crate::i18n::tr("＋ Espèce")).clicked() {
                if let Some((s, _)) = choices.first() {
                    self.inspector.sim_rows.push(SimRow { src: *s, count: 1000 });
                }
            }
            if ui.button(crate::i18n::tr("＋ Tout le canevas")).clicked() {
                for p in &self.doc.pieces {
                    if !self.inspector.sim_rows.iter().any(|r| r.src == MolSrc::Piece(p.id)) {
                        self.inspector.sim_rows.push(SimRow { src: MolSrc::Piece(p.id), count: 1000 });
                    }
                }
            }
            if ui.button(crate::i18n::tr("Vider")).clicked() {
                self.inspector.sim_rows.clear();
            }
        });

        theme::section_title(ui, crate::i18n::tr("Paramètres"));
        theme::card(ui).show(ui, |ui| {
            egui::Grid::new("sim_cfg").num_columns(2).spacing([12.0, 6.0]).show(ui, |ui| {
                let cfg = &mut self.inspector.sim_cfg;
                ui.label(crate::i18n::tr("Durée max (s)"));
                ui.add(egui::DragValue::new(&mut cfg.max_time_s).range(0.001..=1.0e7).speed(0.1));
                ui.end_row();
                ui.label(crate::i18n::tr("Pas max"));
                ui.add(egui::DragValue::new(&mut cfg.max_steps).range(100..=50_000_000usize).speed(1000.0));
                ui.end_row();
                ui.label(crate::i18n::tr("Graine aléatoire"));
                ui.add(egui::DragValue::new(&mut cfg.seed));
                ui.end_row();
                ui.label(crate::i18n::tr("Échantillons"));
                ui.add(egui::DragValue::new(&mut cfg.samples).range(10..=5000usize));
                ui.end_row();
            });
        });

        ui.add_space(6.0);
        let running = self.inspector.sim_rx.is_some();
        ui.horizontal(|ui| {
            let b = ui.add_enabled(!running && !self.inspector.sim_rows.is_empty(), egui::Button::new(RichText::new(crate::i18n::tr("▶ Lancer la simulation")).strong()).fill(c.accent.gamma_multiply(0.85)));
            if b.clicked() {
                let species: Vec<Species> = self
                    .inspector
                    .sim_rows
                    .iter()
                    .filter_map(|r| self.resolve(r.src).map(|(_, m)| Species { molecule: m, count: r.count }))
                    .collect();
                let env = self.inspector.env.clone();
                let cfg = self.inspector.sim_cfg.clone();
                let (tx, rx) = std::sync::mpsc::channel();
                let ctx = ui.ctx().clone();
                std::thread::spawn(move || {
                    let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| simulate(&species, &env, &cfg)));
                    if let Ok(r) = r {
                        let _ = tx.send(r);
                    }
                    ctx.request_repaint();
                });
                self.inspector.sim_rx = Some(rx);
                self.inspector.sim_error = None;
            }
            if running {
                ui.spinner();
                ui.label(theme::dim(ui, crate::i18n::tr("Calcul en cours…")));
            }
        });
        if let Some(e) = &self.inspector.sim_error {
            ui.colored_label(c.bad, e);
        }

        if let Some(res) = &self.inspector.sim_result {
            theme::section_title(ui, crate::i18n::tr("Résultats"));
            if res.times.is_empty() || res.species.is_empty() {
                theme::card(ui).show(ui, |ui| {
                    ui.label(crate::i18n::tr("Aucune donnée : aucune réaction possible entre ces espèces, ou le moteur n'a rien renvoyé."));
                });
                return;
            }
            Plot::new("sim_plot")
                .height(260.0)
                .legend(Legend::default())
                .x_axis_label(crate::i18n::tr("temps (s)"))
                .y_axis_label(crate::i18n::tr("nombre de molécules"))
                .allow_scroll(false)
                .show(ui, |plot_ui| {
                    for (si, name) in res.species.iter().enumerate() {
                        let pts: Vec<[f64; 2]> = res
                            .times
                            .iter()
                            .enumerate()
                            .filter_map(|(k, t)| res.counts.get(k).and_then(|row| row.get(si)).map(|v| [*t, *v as f64]))
                            .collect();
                        plot_ui.line(Line::new(name.clone(), PlotPoints::from(pts)));
                    }
                });
            if !res.firings.is_empty() {
                theme::section_title(ui, crate::i18n::tr("Réactions déclenchées"));
                theme::card(ui).show(ui, |ui| {
                    egui::Grid::new("firings").striped(true).num_columns(2).spacing([16.0, 3.0]).show(ui, |ui| {
                        for (id, n) in &res.firings {
                            ui.label(id);
                            ui.label(RichText::new(n.to_string()).monospace());
                            ui.end_row();
                        }
                    });
                });
            }
            if let Some(last) = res.counts.last() {
                theme::section_title(ui, crate::i18n::tr("Comptes finaux"));
                theme::card(ui).show(ui, |ui| {
                    for (name, n) in res.species.iter().zip(last.iter()) {
                        ui.horizontal(|ui| {
                            ui.label(crate::rich::formula_job(name, 13.5, c.text));
                            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                                ui.label(RichText::new(n.to_string()).monospace());
                            });
                        });
                    }
                });
            }
        }
    }
}
