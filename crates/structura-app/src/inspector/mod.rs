//! Inspecteur (panneau droit) : onglets Propriétés, Groupes, Interactions, Réactions, Simulation.

mod groups;
mod interactions;
mod properties;
mod reactions;
mod simulation;

use egui::{RichText, Ui};
use std::collections::BTreeSet;
use std::hash::{Hash, Hasher};
use structura_core::Molecule;
use structura_sim::{Descriptors, Environment, FunctionalGroup, InteractionReport, ReactionOutcome, SimConfig, SimResult};

use crate::app::StructuraApp;
use crate::theme;

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum Tab {
    Properties,
    Groups,
    Interactions,
    Reactions,
    Simulation,
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum MolSrc {
    Piece(u64),
    Named(usize),
}

pub struct SimRow {
    pub src: MolSrc,
    pub count: u64,
}

/// Lecture des événements de réaction sur le canevas.
pub struct SimPlay {
    /// Événement affiché.
    pub idx: usize,
    pub playing: bool,
    /// Événements par seconde.
    pub speed: f32,
    pub acc: f32,
    /// Carte du canevas réduite à sa barre de lecture.
    pub collapsed: bool,
}

impl Default for SimPlay {
    fn default() -> Self {
        Self { idx: 0, playing: false, speed: 1.5, acc: 0.0, collapsed: false }
    }
}

pub struct PropsCache {
    pub piece: u64,
    pub hash: u64,
    pub desc: Descriptors,
    pub groups: Vec<FunctionalGroup>,
}

pub struct InteractionCache {
    pub key: u64,
    pub inter: InteractionReport,
    pub intra: InteractionReport,
}

pub struct InspectorState {
    pub tab: Tab,
    pub env: Environment,
    pub enzyme_text: String,
    pub props: Option<PropsCache>,
    pub partner: Option<MolSrc>,
    /// Active piece the partner was chosen for (re-pick the default when it changes).
    pub partner_for: Option<u64>,
    pub inter: Option<InteractionCache>,
    pub react_pieces: BTreeSet<u64>,
    pub react_named: Vec<usize>,
    pub react_filter: String,
    pub outcomes: Vec<ReactionOutcome>,
    pub react_ran: bool,
    pub sim_rows: Vec<SimRow>,
    pub sim_cfg: SimConfig,
    pub sim_result: Option<SimResult>,
    pub sim_rx: Option<std::sync::mpsc::Receiver<SimResult>>,
    pub sim_error: Option<String>,
    pub sim_play: SimPlay,
    /// (pièce du canevas, espèce de la simulation) pour les espèces initiales.
    pub sim_piece_species: Vec<(u64, usize)>,
    pub known_enzymes: Option<Vec<String>>,
}

impl Default for InspectorState {
    fn default() -> Self {
        Self {
            tab: Tab::Properties,
            env: Environment::default(),
            enzyme_text: String::new(),
            props: None,
            partner: None,
            partner_for: None,
            inter: None,
            react_pieces: BTreeSet::new(),
            react_named: vec![],
            react_filter: String::new(),
            outcomes: vec![],
            react_ran: false,
            sim_rows: vec![],
            sim_cfg: SimConfig::default(),
            sim_result: None,
            sim_rx: None,
            sim_play: SimPlay::default(),
            sim_piece_species: vec![],
            sim_error: None,
            known_enzymes: None,
        }
    }
}

pub fn env_key(e: &Environment) -> u64 {
    let mut h = std::collections::hash_map::DefaultHasher::new();
    e.temperature_k.to_bits().hash(&mut h);
    e.ph.to_bits().hash(&mut h);
    e.dielectric.to_bits().hash(&mut h);
    e.ionic_strength.to_bits().hash(&mut h);
    e.enzymes.hash(&mut h);
    e.magnesium.hash(&mut h);
    h.finish()
}

/// Décimale localisée.
fn loc_dec(s: String) -> String {
    match crate::i18n::get() {
        structura_core::Lang::En => s,
        _ => s.replace('.', ","),
    }
}

/// Concentration/constante : notation scientifique « 3.48 × 10³ » hors de [1e-3, 1e3[.
pub fn fmt_kd(x: f64) -> String {
    if x == 0.0 || !x.is_finite() {
        return if x.is_finite() { "0".into() } else { "—".into() };
    }
    let a = x.abs();
    if (1e-3..1e3).contains(&a) {
        return loc_dec(format!("{x:.3}"));
    }
    let e = a.log10().floor() as i32;
    let mut m = x / 10f64.powi(e);
    let mut e = e;
    if (m.abs() * 100.0).round() >= 1000.0 {
        m /= 10.0;
        e += 1;
    }
    const SUP: [char; 10] = ['⁰', '¹', '²', '³', '⁴', '⁵', '⁶', '⁷', '⁸', '⁹'];
    let mut ex = String::new();
    if e < 0 {
        ex.push('⁻');
    }
    for ch in e.abs().to_string().chars() {
        ex.push(SUP[ch.to_digit(10).unwrap_or(0) as usize]);
    }
    loc_dec(format!("{m:.2} × 10{ex}"))
}

pub fn fmt_sci(x: f64) -> String {
    if x == 0.0 || !x.is_finite() {
        return if x.is_finite() { "0".into() } else { "—".into() };
    }
    let a = x.abs();
    if (0.01..10000.0).contains(&a) {
        format!("{x:.3}")
    } else {
        format!("{x:.2e}")
    }
}

impl StructuraApp {
    pub fn inspector_ui(&mut self, ui: &mut Ui) {
        let c = theme::colors_of(ui);
        // Content must never be wider than the panel: otherwise the resizable
        // panel adopts the content width and grows a little on every frame.
        let panel_w = ui.available_width();
        ui.set_max_width(panel_w);
        ui.horizontal_wrapped(|ui| {
            ui.spacing_mut().item_spacing.x = 4.0;
            for (t, label) in [
                (Tab::Properties, crate::i18n::tr("Propriétés")),
                (Tab::Groups, crate::i18n::tr("Groupes")),
                (Tab::Interactions, crate::i18n::tr("Interactions")),
                (Tab::Reactions, crate::i18n::tr("Réactions")),
                (Tab::Simulation, crate::i18n::tr("Simulation")),
            ] {
                let sel = self.inspector.tab == t;
                let txt = RichText::new(label).size(13.0).color(if sel { c.accent } else { c.text_dim });
                let txt = if sel { txt.strong() } else { txt };
                if ui.selectable_label(sel, txt).clicked() {
                    self.inspector.tab = t;
                }
            }
        });
        ui.separator();
        egui::ScrollArea::vertical().auto_shrink([false, false]).show(ui, |ui| {
            let w = (panel_w - ui.spacing().scroll.bar_width - ui.spacing().scroll.bar_outer_margin - 2.0).max(100.0);
            ui.set_max_width(w);
            ui.set_min_width(w);
            match self.inspector.tab {
            Tab::Properties => self.tab_properties(ui),
            Tab::Groups => self.tab_groups(ui),
            Tab::Interactions => self.tab_interactions(ui),
            Tab::Reactions => self.tab_reactions(ui),
            Tab::Simulation => self.tab_simulation(ui),
            }
        });
    }

    /// Met à jour (si besoin) les descripteurs et groupes de la pièce active.
    pub fn refresh_props(&mut self) {
        let Some(p) = self.active_piece() else {
            self.inspector.props = None;
            return;
        };
        let hash = crate::document::topo_hash(&p.molecule);
        let id = p.id;
        let ok = self.inspector.props.as_ref().map(|c| c.piece == id && c.hash == hash).unwrap_or(false);
        if !ok {
            let m = p.molecule.clone();
            let desc = Descriptors::compute(&m);
            let groups = structura_sim::detect_groups(&m);
            self.inspector.props = Some(PropsCache { piece: id, hash, desc, groups });
        }
    }

    /// Liste (source, libellé) des molécules disponibles pour les sélecteurs.
    pub fn mol_choices(&self) -> Vec<(MolSrc, String)> {
        let mut v = Vec::new();
        for (i, p) in self.doc.pieces.iter().enumerate() {
            v.push((MolSrc::Piece(p.id), crate::i18n::trn("Canevas {i} · {n}", &[("i", (i + 1).to_string()), ("n", p.display_name())])));
        }
        for (i, n) in self.lib.named.iter().enumerate() {
            if n.mol.is_some() {
                v.push((MolSrc::Named(i), crate::i18n::trn("Bibliothèque · {n}", &[("n", n.name.clone())])));
            }
        }
        v
    }

    pub fn resolve(&self, src: MolSrc) -> Option<(String, Molecule)> {
        match src {
            MolSrc::Piece(id) => self.doc.piece(id).map(|p| (p.display_name(), p.molecule.clone())),
            MolSrc::Named(i) => self.lib.named.get(i).and_then(|n| n.mol.clone().map(|m| (n.name.clone(), m))),
        }
    }

    pub fn enzyme_list(&mut self) -> Vec<String> {
        if self.inspector.known_enzymes.is_none() || self.inspector.known_enzymes.as_ref().map(|v| v.is_empty()).unwrap_or(false) {
            let mut v: Vec<String> = structura_sim::builtin_rules().into_iter().flat_map(|r| r.enzymes).collect();
            v.sort();
            v.dedup();
            self.inspector.known_enzymes = Some(v);
        }
        self.inspector.known_enzymes.clone().unwrap_or_default()
    }
}

/// Sélecteur de molécule (liste déroulante avec recherche simple).
pub fn mol_picker(ui: &mut Ui, id: &str, current: &mut Option<MolSrc>, choices: &[(MolSrc, String)]) {
    let label = current
        .and_then(|c| choices.iter().find(|(s, _)| *s == c).map(|(_, l)| l.clone()))
        .unwrap_or_else(|| crate::i18n::tr("— choisir une molécule —").to_string());
    egui::ComboBox::from_id_salt(id)
        .width(ui.available_width() - 8.0)
        .selected_text(label)
        .show_ui(ui, |ui| {
            for (src, l) in choices {
                ui.selectable_value(current, Some(*src), l);
            }
        });
}

/// Éditeur de l'environnement (T, pH, diélectrique, force ionique, enzymes, Mg²⁺).
pub fn env_editor(ui: &mut Ui, env: &mut Environment, known: &[String], text: &mut String) {
    let c = theme::colors_of(ui);
    egui::CollapsingHeader::new(RichText::new(crate::i18n::tr("⚙ Environnement")).strong())
        .default_open(false)
        .show(ui, |ui| {
            theme::card(ui).show(ui, |ui| {
                egui::Grid::new("env_grid").num_columns(2).spacing([10.0, 6.0]).show(ui, |ui| {
                    ui.label(crate::i18n::tr("Température"));
                    let mut tc = env.temperature_k - 273.15;
                    if ui.add(egui::Slider::new(&mut tc, 0.0..=100.0).suffix(" °C").fixed_decimals(1)).changed() {
                        env.temperature_k = tc + 273.15;
                    }
                    ui.end_row();
                    ui.label("pH");
                    ui.add(egui::Slider::new(&mut env.ph, 0.0..=14.0).fixed_decimals(1));
                    ui.end_row();
                    ui.label(crate::i18n::tr("Constante diélectrique"));
                    ui.add(egui::DragValue::new(&mut env.dielectric).range(1.0..=200.0).speed(0.5));
                    ui.end_row();
                    ui.label(crate::i18n::tr("Force ionique (mol/L)"));
                    ui.add(egui::DragValue::new(&mut env.ionic_strength).range(0.0..=5.0).speed(0.01).fixed_decimals(3));
                    ui.end_row();
                    ui.label(crate::i18n::tr("Mg²⁺ présent"));
                    ui.checkbox(&mut env.magnesium, "");
                    ui.end_row();
                });
                ui.add_space(4.0);
                ui.label(RichText::new(crate::i18n::tr("Enzymes")).color(c.text_dim));
                let mut remove = None;
                ui.horizontal_wrapped(|ui| {
                    for (i, e) in env.enzymes.iter().enumerate() {
                        if ui.add(egui::Button::new(format!("{e}  ✕")).small()).clicked() {
                            remove = Some(i);
                        }
                    }
                    if env.enzymes.is_empty() {
                        ui.label(theme::dim(ui, crate::i18n::tr("aucune")));
                    }
                });
                if let Some(i) = remove {
                    env.enzymes.remove(i);
                }
                if !known.is_empty() {
                    egui::ComboBox::from_id_salt("enzyme_combo").selected_text(crate::i18n::tr("＋ Ajouter une enzyme connue")).show_ui(ui, |ui| {
                        for k in known {
                            let has = env.enzymes.contains(k);
                            if ui.selectable_label(has, k).clicked() && !has {
                                env.enzymes.push(k.clone());
                            }
                        }
                    });
                }
                ui.horizontal(|ui| {
                    ui.add(egui::TextEdit::singleline(text).hint_text(crate::i18n::tr("autre enzyme…")).desired_width(140.0));
                    if ui.button(crate::i18n::tr("Ajouter")).clicked() && !text.trim().is_empty() {
                        let t = text.trim().to_lowercase();
                        if !env.enzymes.contains(&t) {
                            env.enzymes.push(t);
                        }
                        text.clear();
                    }
                });
                if ui.button(crate::i18n::tr("Conditions physiologiques")).clicked() {
                    *env = Environment { enzymes: env.enzymes.clone(), ..Environment::default() };
                }
            });
        });
}
