use egui::{RichText, Ui};
use egui_plot::{Legend, Line, Plot, PlotPoints};
use structura_sim::{canonical_key, simulate, SimEvent, Species};

use super::{mol_picker, MolSrc, SimRow};
use crate::canvas::render::{draw_marked_thumbnail, BondMark};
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
                self.inspector.sim_play = super::SimPlay { playing: !r.events.is_empty(), ..Default::default() };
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
                let resolved: Vec<(MolSrc, Species)> = self
                    .inspector
                    .sim_rows
                    .iter()
                    .filter_map(|r| self.resolve(r.src).map(|(_, m)| (r.src, Species { molecule: m, count: r.count })))
                    .collect();
                // mêmes indices d'espèces que le moteur : un index par clé canonique, dans l'ordre
                let mut keys: Vec<String> = vec![];
                let mut links = vec![];
                for (src, sp) in &resolved {
                    let k = canonical_key(&sp.molecule);
                    let i = keys.iter().position(|x| *x == k).unwrap_or_else(|| {
                        keys.push(k);
                        keys.len() - 1
                    });
                    if let MolSrc::Piece(id) = src {
                        links.push((*id, i));
                    }
                }
                self.inspector.sim_piece_species = links;
                let species: Vec<Species> = resolved.into_iter().map(|(_, sp)| sp).collect();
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

        self.sim_playback_section(ui);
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

// ------------------------------------------------------------------ lecture des événements

fn short_name(s: &str, n: usize) -> String {
    if s.chars().count() <= n {
        s.to_string()
    } else {
        s.chars().take(n - 1).collect::<String>() + "…"
    }
}

const COL_BREAK: egui::Color32 = egui::Color32::from_rgb(239, 68, 68);
const COL_FORM: egui::Color32 = egui::Color32::from_rgb(34, 197, 94);
const COL_CHANGE: egui::Color32 = egui::Color32::from_rgb(245, 158, 11);

impl StructuraApp {
    pub fn sim_event_count(&self) -> usize {
        self.inspector.sim_result.as_ref().map_or(0, |r| r.events.len())
    }

    pub fn current_sim_event(&self) -> Option<&SimEvent> {
        let res = self.inspector.sim_result.as_ref()?;
        res.events.get(self.inspector.sim_play.idx.min(res.events.len().saturating_sub(1)))
    }

    /// Fait avancer la lecture (appelé à chaque image tant que l'onglet Simulation est ouvert).
    pub fn advance_sim_play(&mut self, ctx: &egui::Context) {
        let n = self.sim_event_count();
        if n == 0 {
            return;
        }
        let play = &mut self.inspector.sim_play;
        play.idx = play.idx.min(n - 1);
        if !play.playing {
            return;
        }
        play.acc += ctx.input(|i| i.stable_dt) * play.speed;
        while play.acc >= 1.0 {
            play.acc -= 1.0;
            if play.idx + 1 < n {
                play.idx += 1;
            } else {
                play.playing = false;
                play.acc = 0.0;
                break;
            }
        }
        ctx.request_repaint();
    }

    fn sim_species_name(&self, sp: usize) -> String {
        self.inspector.sim_result.as_ref().and_then(|r| r.species.get(sp).cloned()).unwrap_or_default()
    }

    fn sim_atom_sym(&self, sp: usize, a: usize) -> String {
        self.inspector
            .sim_result
            .as_ref()
            .and_then(|r| r.molecules.get(sp))
            .and_then(|m| m.atoms.get(a))
            .map(|at| structura_core::element(at.z).symbol.to_string())
            .unwrap_or_else(|| "?".into())
    }

    /// Lignes « liaison cassée / formée / modifiée » de l'événement.
    fn sim_bond_lines(&self, e: &SimEvent) -> Vec<(egui::Color32, String)> {
        let mut out = vec![];
        let pair = |a: structura_sim::RAtom, b: structura_sim::RAtom| -> String {
            let (sa, sb) = (e.reactants.get(a.0).copied().unwrap_or(usize::MAX), e.reactants.get(b.0).copied().unwrap_or(usize::MAX));
            if sa == sb {
                format!("{}–{}  ({})", self.sim_atom_sym(sa, a.1), self.sim_atom_sym(sb, b.1), self.sim_species_name(sa))
            } else {
                format!(
                    "{} ({}) – {} ({})",
                    self.sim_atom_sym(sa, a.1),
                    self.sim_species_name(sa),
                    self.sim_atom_sym(sb, b.1),
                    self.sim_species_name(sb)
                )
            }
        };
        for &(a, b) in &e.diff.broken {
            out.push((COL_BREAK, format!("✂ {}  {}", crate::i18n::tr("liaison cassée"), pair(a, b))));
        }
        for &(p, a, b) in &e.diff.formed_products {
            let sp = e.products.get(p).copied().unwrap_or(usize::MAX);
            out.push((COL_FORM, format!("＋ {}  {}–{}  ({})", crate::i18n::tr("liaison formée"), self.sim_atom_sym(sp, a), self.sim_atom_sym(sp, b), self.sim_species_name(sp))));
        }
        for &(a, b) in &e.diff.changed {
            out.push((COL_CHANGE, format!("↔ {}  {}", crate::i18n::tr("ordre de liaison modifié"), pair(a, b))));
        }
        if out.is_empty() {
            out.push((egui::Color32::GRAY, crate::i18n::tr("Aucun changement de liaison détecté (réarrangement d'atomes non tracé).").into()));
        }
        out
    }

    /// Boutons de lecture, curseur d'événements et vitesse.
    pub fn sim_controls(&mut self, ui: &mut Ui, collapsible: bool) {
        let n = self.sim_event_count();
        if n == 0 {
            return;
        }
        let t = self.current_sim_event().map_or(0.0, |e| e.t);
        let play = &mut self.inspector.sim_play;
        ui.horizontal(|ui| {
            if ui.small_button("⏮").on_hover_text(crate::i18n::tr("Début")).clicked() {
                play.idx = 0;
                play.playing = false;
            }
            let label = if play.playing { "⏸" } else { "▶" };
            if ui.button(label).clicked() {
                if !play.playing && play.idx + 1 >= n {
                    play.idx = 0;
                }
                play.playing = !play.playing;
            }
            if ui.small_button("⏭").on_hover_text(crate::i18n::tr("Événement suivant")).clicked() {
                play.idx = (play.idx + 1).min(n - 1);
                play.playing = false;
            }
            let mut i = play.idx;
            ui.spacing_mut().slider_width = 150.0;
            let rail = ui.visuals().widgets.noninteractive.bg_stroke.color;
            ui.visuals_mut().widgets.inactive.bg_fill = rail;
            ui.visuals_mut().widgets.hovered.bg_fill = rail;
            ui.visuals_mut().widgets.active.bg_fill = rail;
            if ui.add(egui::Slider::new(&mut i, 0..=n - 1).show_value(false).trailing_fill(true)).changed() {
                play.idx = i;
                play.playing = false;
            }
            ui.label(egui::RichText::new(format!("{}/{}", play.idx + 1, n)).monospace());
            ui.label(egui::RichText::new(format!("t = {t:.3} s")).monospace());
            ui.add(egui::DragValue::new(&mut play.speed).range(0.2..=60.0).speed(0.1).suffix(" év/s"));
            if collapsible {
                let (icon, tip) = if play.collapsed { ("▴", "Déplier la carte") } else { ("▾", "Replier la carte") };
                if ui.small_button(icon).on_hover_text(crate::i18n::tr(tip)).clicked() {
                    play.collapsed = !play.collapsed;
                }
            }
        });
    }

    fn sim_playback_section(&mut self, ui: &mut Ui) {
        if self.sim_event_count() == 0 {
            return;
        }
        theme::section_title(ui, crate::i18n::tr("Lecture sur le canevas"));
        theme::card(ui).show(ui, |ui| {
            ui.label(theme::dim(ui, crate::i18n::tr("Chaque événement montre sur le canevas les liaisons cassées (rouge), formées (vert) et modifiées (orange).")));
            self.sim_controls(ui, false);
            if self.inspector.sim_result.as_ref().is_some_and(|r| r.events_truncated) {
                ui.label(theme::dim(ui, crate::i18n::tr("Seuls les premiers événements sont conservés pour la lecture.")));
            }
        });
    }

    /// Carte d'événement posée en bas du canevas.
    pub fn sim_event_card(&mut self, ui: &mut Ui, rect: egui::Rect) {
        let Some(e) = self.current_sim_event().cloned() else { return };
        let lines = self.sim_bond_lines(&e);
        let dark = self.dark();
        let c = theme::colors(dark);
        let mols: Vec<(Vec<structura_core::Molecule>, Vec<String>)> = {
            let res = self.inspector.sim_result.as_ref();
            let get = |ids: &[usize]| -> (Vec<structura_core::Molecule>, Vec<String>) {
                let ms = ids.iter().map(|&i| res.and_then(|r| r.molecules.get(i).cloned()).unwrap_or_default()).collect();
                let ns = ids.iter().map(|&i| res.and_then(|r| r.species.get(i).cloned()).unwrap_or_default()).collect();
                (ms, ns)
            };
            vec![get(&e.reactants), get(&e.products)]
        };
        let width = (rect.width() - 40.0).clamp(280.0, 700.0);
        egui::Area::new(egui::Id::unique("sim_event_card"))
            .pivot(egui::Align2::CENTER_BOTTOM)
            .fixed_pos(rect.center_bottom() + egui::vec2(0.0, -34.0))
            .order(egui::Order::Foreground)
            .show(ui.ctx(), |ui| {
                theme::card(ui).show(ui, |ui| {
                    ui.set_width(width);
                    self.sim_controls(ui, true);
                    if self.inspector.sim_play.collapsed {
                        ui.label(egui::RichText::new(&e.rule_name).strong());
                        return;
                    }
                    ui.label(egui::RichText::new(&e.rule_name).strong());
                    // miniatures : réactifs → produits
                    let thumb = egui::vec2(100.0, 70.0);
                    let (reactants, rnames) = &mols[0];
                    let (products, pnames) = &mols[1];
                    let n_items = reactants.len() + products.len();
                    let total_w = thumb.x * n_items as f32 + 26.0 * (n_items as f32);
                    let (area, _) = ui.allocate_exact_size(egui::vec2(total_w.max(width.min(total_w)), thumb.y + 14.0), egui::Sense::hover());
                    let painter = ui.painter_at(area);
                    let mut x = area.left();
                    let involved = e.diff.atoms();
                    for (j, m) in reactants.iter().enumerate() {
                        let r = egui::Rect::from_min_size(egui::pos2(x, area.top()), thumb);
                        let mut marks = vec![];
                        for &(a, b) in &e.diff.broken {
                            if a.0 == j && b.0 == j {
                                marks.push(BondMark { a: a.1, b: b.1, color: COL_BREAK, dashed: false });
                            }
                        }
                        for &(a, b) in &e.diff.changed {
                            if a.0 == j && b.0 == j {
                                marks.push(BondMark { a: a.1, b: b.1, color: COL_CHANGE, dashed: false });
                            }
                        }
                        for &(a, b) in &e.diff.formed {
                            if a.0 == j && b.0 == j {
                                marks.push(BondMark { a: a.1, b: b.1, color: COL_FORM, dashed: true });
                            }
                        }
                        let formed_atoms: Vec<(usize, usize)> = e.diff.formed.iter().flat_map(|&(a, b)| [a, b]).collect();
                        let rings: Vec<(usize, egui::Color32)> = involved
                            .iter()
                            .filter(|a| a.0 == j)
                            .map(|a| (a.1, if formed_atoms.contains(a) { COL_FORM } else { COL_BREAK }))
                            .collect();
                        painter.rect_filled(r, 6.0, c.bg_input);
                        draw_marked_thumbnail(&painter, r, m, dark, c.bond, &marks, &rings);
                        painter.text(r.center_bottom() + egui::vec2(0.0, 12.0), egui::Align2::CENTER_CENTER, short_name(&rnames[j], 17), egui::FontId::proportional(10.5), c.text_dim);
                        x += thumb.x;
                        let sep = if j + 1 < reactants.len() { "+" } else { "→" };
                        painter.text(egui::pos2(x + 13.0, r.center().y), egui::Align2::CENTER_CENTER, sep, egui::FontId::proportional(18.0), c.text);
                        x += 26.0;
                    }
                    for (j, m) in products.iter().enumerate() {
                        let r = egui::Rect::from_min_size(egui::pos2(x, area.top()), thumb);
                        let marks: Vec<BondMark> = e
                            .diff
                            .formed_products
                            .iter()
                            .filter(|f| f.0 == j)
                            .map(|&(_, a, b)| BondMark { a, b, color: COL_FORM, dashed: false })
                            .collect();
                        let rings: Vec<(usize, egui::Color32)> = marks.iter().flat_map(|mk| [mk.a, mk.b]).map(|a| (a, COL_FORM)).collect();
                        painter.rect_filled(r, 6.0, c.bg_input);
                        draw_marked_thumbnail(&painter, r, m, dark, c.bond, &marks, &rings);
                        painter.text(r.center_bottom() + egui::vec2(0.0, 12.0), egui::Align2::CENTER_CENTER, short_name(&pnames[j], 17), egui::FontId::proportional(10.5), c.text_dim);
                        x += thumb.x;
                        if j + 1 < products.len() {
                            painter.text(egui::pos2(x + 13.0, r.center().y), egui::Align2::CENTER_CENTER, "+", egui::FontId::proportional(18.0), c.text);
                        }
                        x += 26.0;
                    }
                    for (col, text) in lines {
                        ui.label(egui::RichText::new(text).color(col).size(12.5));
                    }
                });
            });
    }
}
