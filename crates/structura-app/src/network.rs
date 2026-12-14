//! Réseau de réactions : éditeur Antimony, tables espèces/réactions, simulation ODE/SSA.

use std::collections::BTreeSet;
use std::sync::mpsc::{Receiver, TryRecvError};

use egui::text::{LayoutJob, TextFormat};
use egui::{Color32, FontId, RichText, Ui};
use egui_plot::{Legend, Line, Plot, PlotPoints};
use structura_lang::network::{
    parse_antimony_lang, parse_sbml_lang, simulate_ode, simulate_ssa, write_antimony, write_sbml, ReactionNetwork, Trajectory,
};

use crate::app::{BottomTab, StructuraApp, ToastKind};
use crate::theme;

const EXAMPLE: &str = include_str!("../../../examples/glycolysis.ant");

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum Method {
    Ode,
    Ssa,
}

pub struct NetState {
    pub src: String,
    parsed_src: String,
    pub net: Option<ReactionNetwork>,
    pub err: Option<(usize, String)>,
    pub method: Method,
    pub t_end: f64,
    pub samples: usize,
    pub volume: f64,
    pub traj: Option<Trajectory>,
    pub hidden: BTreeSet<String>,
    rx: Option<Receiver<Result<Trajectory, String>>>,
    pub sim_err: Option<String>,
}

impl Default for NetState {
    fn default() -> Self {
        NetState {
            src: String::new(),
            parsed_src: String::from("\u{0}"),
            net: None,
            err: None,
            method: Method::Ode,
            t_end: 60.0,
            samples: 200,
            volume: 1e-15,
            traj: None,
            hidden: BTreeSet::new(),
            rx: None,
            sim_err: None,
        }
    }
}

fn highlight(text: &str, dark: bool, size: f32) -> LayoutJob {
    let (cm, arrow, num, bnd, ann, plain) = if dark {
        (
            Color32::from_rgb(107, 122, 153),
            Color32::from_rgb(34, 211, 197),
            Color32::from_rgb(224, 175, 104),
            Color32::from_rgb(251, 146, 60),
            Color32::from_rgb(187, 154, 247),
            Color32::from_rgb(220, 226, 240),
        )
    } else {
        (
            Color32::from_rgb(120, 130, 150),
            Color32::from_rgb(8, 145, 178),
            Color32::from_rgb(161, 98, 7),
            Color32::from_rgb(194, 65, 12),
            Color32::from_rgb(126, 34, 206),
            Color32::from_rgb(30, 41, 59),
        )
    };
    let font = FontId::monospace(size);
    let fmt = |c: Color32| TextFormat::simple(font.clone(), c);
    let mut job = LayoutJob::default();
    for (li, line) in text.split_inclusive('\n').enumerate() {
        let _ = li;
        // commentaire (// ou #), avec annotation @smiles mise en évidence
        let cpos = {
            let a = line.find("//");
            let b = line.find('#');
            match (a, b) {
                (Some(x), Some(y)) => Some(x.min(y)),
                (x, y) => x.or(y),
            }
        };
        let (code, comment) = match cpos {
            Some(p) => (&line[..p], &line[p..]),
            None => (line, ""),
        };
        let chars: Vec<(usize, char)> = code.char_indices().collect();
        let mut i = 0;
        while i < chars.len() {
            let (bi, ch) = chars[i];
            let rest = &code[bi..];
            if rest.starts_with("->") || rest.starts_with("=>") || rest.starts_with("<->") || rest.starts_with("<=>") {
                let n = if rest.starts_with('<') { 3 } else { 2 };
                job.append(&rest[..n], 0.0, fmt(arrow));
                i += n;
            } else if ch == ';' {
                job.append(";", 0.0, fmt(arrow));
                i += 1;
            } else if ch == '$' {
                let mut j = i + 1;
                while j < chars.len() && (chars[j].1.is_alphanumeric() || chars[j].1 == '_') {
                    j += 1;
                }
                let end = chars.get(j).map(|c| c.0).unwrap_or(code.len());
                job.append(&code[bi..end], 0.0, fmt(bnd));
                i = j;
            } else if ch.is_ascii_digit() {
                let mut j = i;
                while j < chars.len() && (chars[j].1.is_ascii_digit() || chars[j].1 == '.' || chars[j].1 == 'e') {
                    j += 1;
                }
                let end = chars.get(j).map(|c| c.0).unwrap_or(code.len());
                job.append(&code[bi..end], 0.0, fmt(num));
                i = j;
            } else if ch.is_alphabetic() || ch == '_' {
                let mut j = i;
                while j < chars.len() && (chars[j].1.is_alphanumeric() || chars[j].1 == '_') {
                    j += 1;
                }
                let end = chars.get(j).map(|c| c.0).unwrap_or(code.len());
                job.append(&code[bi..end], 0.0, fmt(plain));
                i = j;
            } else {
                let end = chars.get(i + 1).map(|c| c.0).unwrap_or(code.len());
                job.append(&code[bi..end], 0.0, fmt(plain));
                i += 1;
            }
        }
        if !comment.is_empty() {
            let col = if comment.contains("@smiles") { ann } else { cm };
            job.append(comment, 0.0, fmt(col));
        }
    }
    job
}

impl StructuraApp {
    /// Charge un texte Antimony/SBML dans l'onglet Réseau.
    pub fn load_network_text(&mut self, ext: &str, text: &str) {
        let lang = crate::i18n::get();
        let src = if ext == "ant" || ext == "txt" {
            text.to_string()
        } else {
            match parse_sbml_lang(text, lang) {
                Ok(n) => write_antimony(&n),
                Err(e) => {
                    self.toast(ToastKind::Err, crate::i18n::trn("SBML illisible (ligne {l}) : {m}", &[("l", e.line.to_string()), ("m", e.msg)]));
                    return;
                }
            }
        };
        self.net.src = src;
        self.net.traj = None;
        self.net.sim_err = None;
        self.show_bottom = true;
        self.bottom_tab = BottomTab::Network;
        self.reparse_network();
        if self.net.err.is_none() {
            self.toast(ToastKind::Ok, crate::i18n::tr("Réseau chargé."));
        }
    }

    /// Ouvre le réseau décrit par des prédictions de réaction.
    pub fn open_network(&mut self, net: &ReactionNetwork) {
        self.net.src = write_antimony(net);
        self.net.traj = None;
        self.net.sim_err = None;
        self.show_bottom = true;
        self.bottom_tab = BottomTab::Network;
        self.reparse_network();
    }

    fn reparse_network(&mut self) {
        self.net.parsed_src = self.net.src.clone();
        if self.net.src.trim().is_empty() {
            self.net.net = None;
            self.net.err = None;
            return;
        }
        match parse_antimony_lang(&self.net.src, crate::i18n::get()) {
            Ok(n) => {
                self.net.net = Some(n);
                self.net.err = None;
            }
            Err(e) => {
                self.net.net = None;
                self.net.err = Some((e.line, e.msg));
            }
        }
    }

    pub fn poll_network(&mut self, ctx: &egui::Context) {
        let Some(rx) = &self.net.rx else { return };
        match rx.try_recv() {
            Ok(r) => {
                self.net.rx = None;
                match r {
                    Ok(t) => {
                        self.net.traj = Some(t);
                        self.net.sim_err = None;
                        self.toast(ToastKind::Ok, crate::i18n::tr("Simulation terminée."));
                    }
                    Err(e) => {
                        self.net.sim_err = Some(e);
                        self.toast(ToastKind::Err, crate::i18n::tr("La simulation a échoué."));
                    }
                }
            }
            Err(TryRecvError::Empty) => ctx.request_repaint_after(std::time::Duration::from_millis(80)),
            Err(TryRecvError::Disconnected) => {
                self.net.rx = None;
                self.net.sim_err = Some(crate::i18n::tr("La simulation s'est interrompue de façon inattendue.").into());
            }
        }
    }

    fn start_network_sim(&mut self) {
        let Some(net) = self.net.net.clone() else { return };
        let (method, t, n, vol) = (self.net.method, self.net.t_end, self.net.samples, self.net.volume);
        let (tx, rx) = std::sync::mpsc::channel();
        std::thread::spawn(move || {
            let r = match method {
                Method::Ode => simulate_ode(&net, t, n),
                Method::Ssa => simulate_ssa(&net, vol, t, n, 42),
            };
            let _ = tx.send(r.map_err(|e| e.msg));
        });
        self.net.rx = Some(rx);
        self.net.sim_err = None;
    }

    fn add_species_to_canvas(&mut self, smiles: &str, name: &str) {
        match structura_core::io::smiles::parse_smiles(smiles) {
            Ok(mut m) => {
                structura_core::io::layout::compute_2d_coords(&mut m);
                m.name = name.to_string();
                self.add_molecules(vec![m]);
                self.toast(ToastKind::Ok, crate::i18n::trn("« {n} » ajouté au canevas.", &[("n", name.to_string())]));
            }
            Err(e) => self.toast(ToastKind::Err, crate::i18n::trn("SMILES invalide : {e}", &[("e", e.to_string())])),
        }
    }

    pub fn network_ui(&mut self, ui: &mut Ui) {
        if self.net.src != self.net.parsed_src {
            self.reparse_network();
        }
        let c = theme::colors_of(ui);
        let dark = self.dark();
        let mut regen = false;
        let mut to_canvas: Vec<(String, String)> = vec![];

        ui.columns(3, |cols| {
            // ───── colonne 1 : éditeur ─────
            cols[0].push_id("net_edit", |ui| {
                ui.horizontal_wrapped(|ui| {
                    if ui.button(crate::i18n::tr("📂 Charger")).clicked() {
                        let picked = rfd::FileDialog::new().add_filter("Antimony / SBML", &["ant", "sbml", "xml"]).pick_file();
                        if let Some(p) = picked {
                            self.open_path(&p);
                        }
                    }
                    if ui.button(crate::i18n::tr("Exemple")).on_hover_text(crate::i18n::tr("Glycolyse (phase préparatoire)")).clicked() {
                        self.net.src = EXAMPLE.to_string();
                        self.net.traj = None;
                    }
                    let ok = self.net.net.is_some();
                    if ui.add_enabled(ok, egui::Button::new(crate::i18n::tr("Exporter Antimony"))).clicked() {
                        if let Some(n) = &self.net.net {
                            let txt = write_antimony(n);
                            self.save_text_dialog("network.ant", "ant", &txt);
                        }
                    }
                    if ui.add_enabled(ok, egui::Button::new(crate::i18n::tr("Exporter SBML"))).clicked() {
                        if let Some(n) = &self.net.net {
                            let txt = write_sbml(n);
                            self.save_text_dialog("network.sbml", "sbml", &txt);
                        }
                    }
                });
                let h = (ui.available_height() - 40.0).max(60.0);
                egui::ScrollArea::vertical().id_salt("net_src_scroll").max_height(h).show(ui, |ui| {
                    let mut layouter = |ui: &Ui, text: &dyn egui::TextBuffer, wrap: f32| {
                        let mut job = highlight(text.as_str(), dark, 12.5);
                        job.wrap.max_width = wrap;
                        ui.fonts_mut(|f| f.layout_job(job))
                    };
                    ui.add(
                        egui::TextEdit::multiline(&mut self.net.src)
                            .code_editor()
                            .desired_width(f32::INFINITY)
                            .desired_rows(8)
                            .hint_text(crate::i18n::tr("Collez un modèle Antimony ici…"))
                            .layouter(&mut layouter),
                    );
                });
                if let Some((ln, msg)) = &self.net.err {
                    ui.colored_label(c.bad, crate::i18n::trn("Ligne {l} : {m}", &[("l", ln.to_string()), ("m", msg.clone())]));
                }
            });

            // ───── colonne 2 : espèces + réactions ─────
            cols[1].push_id("net_tables", |ui| {
                egui::ScrollArea::vertical().id_salt("net_tab_scroll").auto_shrink([false, false]).show(ui, |ui| {
                    let Some(net) = self.net.net.as_mut() else {
                        ui.label(theme::dim(ui, crate::i18n::tr("Aucun réseau valide. Chargez un fichier ou l'exemple.")));
                        return;
                    };
                    theme::section_title(ui, crate::i18n::tr("Espèces"));
                    egui::Grid::new("net_species").num_columns(5).spacing([8.0, 3.0]).striped(true).show(ui, |ui| {
                        for h in ["id", "nom", "mM", "$", ""] {
                            ui.label(theme::dim(ui, if h == "nom" { crate::i18n::tr("nom") } else { h }));
                        }
                        ui.end_row();
                        for sp in net.species.iter_mut() {
                            ui.label(RichText::new(&sp.id).monospace());
                            if ui.add(egui::TextEdit::singleline(&mut sp.name).desired_width(90.0)).changed() {
                                regen = true;
                            }
                            if ui.add(egui::DragValue::new(&mut sp.initial_concentration).speed(0.05).range(0.0..=1e6)).changed() {
                                regen = true;
                            }
                            if ui.checkbox(&mut sp.boundary, "").on_hover_text(crate::i18n::tr("Espèce frontière (concentration fixe)")).changed() {
                                regen = true;
                            }
                            if let Some(s) = &sp.smiles {
                                if ui.small_button("＋").on_hover_text(crate::i18n::tr("Ajouter au canevas")).clicked() {
                                    let nm = if sp.name.is_empty() { sp.id.clone() } else { sp.name.clone() };
                                    to_canvas.push((s.clone(), nm));
                                }
                            } else {
                                ui.label("");
                            }
                            ui.end_row();
                        }
                    });
                    theme::section_title(ui, crate::i18n::tr("Réactions"));
                    let eqs = net.to_equations();
                    for (r, eq) in net.reactions.iter().zip(&eqs) {
                        theme::card(ui).inner_margin(egui::Margin::same(6)).show(ui, |ui| {
                            ui.set_max_width(ui.available_width());
                            ui.label(RichText::new(&r.id).small().color(c.text_dim));
                            crate::equation::render_mhchem(ui, eq, 15.0);
                            ui.label(RichText::new(r.rate.to_string()).monospace().size(11.5).color(c.text_dim));
                        });
                    }
                });
            });

            // ───── colonne 3 : simulation ─────
            cols[2].push_id("net_sim", |ui| {
                let running = self.net.rx.is_some();
                ui.horizontal_wrapped(|ui| {
                    ui.selectable_value(&mut self.net.method, Method::Ode, "ODE");
                    ui.selectable_value(&mut self.net.method, Method::Ssa, "SSA");
                    ui.label("t");
                    ui.add(egui::DragValue::new(&mut self.net.t_end).range(0.001..=1e7).speed(1.0).suffix(" s"));
                    ui.label(crate::i18n::tr("points"));
                    ui.add(egui::DragValue::new(&mut self.net.samples).range(10..=5000));
                    if self.net.method == Method::Ssa {
                        ui.label(crate::i18n::tr("volume"));
                        ui.add(egui::DragValue::new(&mut self.net.volume).range(1e-21..=1.0).speed(1e-16).custom_formatter(|v, _| format!("{v:.1e}")).suffix(" L"));
                    }
                    let ok = self.net.net.is_some() && !running;
                    if ui.add_enabled(ok, egui::Button::new(RichText::new(crate::i18n::tr("▶ Simuler")).strong()).fill(c.accent.gamma_multiply(0.85))).clicked() {
                        self.start_network_sim();
                    }
                    if running {
                        ui.spinner();
                    }
                    if ui.add_enabled(self.net.traj.is_some(), egui::Button::new("CSV")).clicked() {
                        if let Some(t) = &self.net.traj {
                            let csv = t.to_csv();
                            self.save_text_dialog("trajectory.csv", "csv", &csv);
                        }
                    }
                });
                if let Some(e) = &self.net.sim_err {
                    ui.colored_label(c.bad, e);
                }
                if let Some(t) = &self.net.traj {
                    ui.horizontal_wrapped(|ui| {
                        for sp in &t.species {
                            let mut on = !self.net.hidden.contains(sp);
                            if ui.checkbox(&mut on, sp).changed() {
                                if on {
                                    self.net.hidden.remove(sp);
                                } else {
                                    self.net.hidden.insert(sp.clone());
                                }
                            }
                        }
                    });
                    let hidden = &self.net.hidden;
                    Plot::new("net_plot")
                        .legend(Legend::default())
                        .x_axis_label("t (s)")
                        .y_axis_label("mM")
                        .height(ui.available_height().max(120.0))
                        .show(ui, |p| {
                            for (j, sp) in t.species.iter().enumerate() {
                                if hidden.contains(sp) {
                                    continue;
                                }
                                let pts: Vec<[f64; 2]> = t.times.iter().zip(&t.values).filter_map(|(x, row)| row.get(j).map(|v| [*x, *v])).collect();
                                p.line(Line::new(sp.as_str(), PlotPoints::from(pts)));
                            }
                        });
                } else {
                    ui.add_space(8.0);
                    ui.label(theme::dim(ui, crate::i18n::tr("Lancez une simulation pour voir les concentrations en fonction du temps.")));
                }
            });
        });

        if regen {
            if let Some(n) = &self.net.net {
                self.net.src = write_antimony(n);
                self.net.parsed_src = self.net.src.clone();
            }
        }
        for (s, n) in to_canvas {
            self.add_species_to_canvas(&s, &n);
        }
    }

    fn save_text_dialog(&mut self, default: &str, ext: &str, text: &str) {
        if let Some(p) = rfd::FileDialog::new().set_file_name(default).add_filter(ext, &[ext]).save_file() {
            match std::fs::write(&p, text) {
                Ok(()) => self.toast(ToastKind::Ok, crate::i18n::trn("Fichier exporté : {p}", &[("p", p.display().to_string())])),
                Err(e) => self.toast(ToastKind::Err, crate::i18n::trn("Écriture impossible : {e}", &[("e", e.to_string())])),
            }
        }
    }
}
