//! État global de l'application, disposition des panneaux, menus, barre d'état, toasts.

use egui::{Align2, Color32, CornerRadius, Margin, RichText, Ui};
use std::collections::{BTreeSet, HashMap};
use structura_core::{Molecule, Vec2};

use crate::canvas::{Drag, Hover, Mode, Tool, View};
use crate::console::ConsoleState;
use crate::document::{Doc, History, Piece};
use crate::equation::EqState;
use crate::inspector::InspectorState;
use crate::palette::{Library, PaletteState};
use crate::theme::{self, Theme};

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum ToastKind {
    Info,
    Ok,
    Warn,
    Err,
}

pub struct Toast {
    pub text: String,
    pub formula: Option<String>,
    pub kind: ToastKind,
    pub born: f64,
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum BottomTab {
    Equations,
    Script,
    Network,
}

pub struct ViewOpts {
    pub show_h: bool,
    pub numbers: bool,
    pub partial: bool,
    pub aromatic_circle: bool,
    pub grid: bool,
}

#[derive(Default)]
pub struct Dialogs {
    pub marvin: bool,
    pub marvin_text: String,
    pub marvin_cache: Option<(u64, Result<Vec<Molecule>, String>)>,
    pub ptable: bool,
    pub about: bool,
    pub shortcuts: bool,
    pub welcome: bool,
}

/// Surbrillance de contacts d'interaction sur le canevas : (pièce A, atomes A, pièce B, atomes B).
pub type OverlayPair = (u64, Vec<usize>, u64, Vec<usize>);

pub struct StructuraApp {
    pub theme: Theme,
    pub doc: Doc,
    pub hist: History,
    pub view: View,
    pub mode: Mode,
    pub view3d: crate::view3d::View3d,
    pub tool: Tool,
    pub sel: BTreeSet<(u64, usize)>,
    pub active: Option<u64>,
    pub hover: Hover,
    pub drag: Drag,
    pub opts: ViewOpts,
    pub lib: Library,
    pub palette: PaletteState,
    pub inspector: InspectorState,
    pub eq: EqState,
    pub console: ConsoleState,
    pub toasts: Vec<Toast>,
    pub dialogs: Dialogs,
    pub bottom_tab: BottomTab,
    pub net: crate::network::NetState,
    pub online: crate::online::OnlineState,
    pub show_bottom: bool,
    pub show_palette: bool,
    pub show_inspector: bool,
    pub pending_port: Option<(u64, usize)>,
    pub flash: Vec<(u64, f64)>,
    pub bad_flash: Vec<(u64, usize, f64)>,
    pub canvas_rect: egui::Rect,
    pub charge_cache: HashMap<u64, (u64, Vec<f64>)>,
    pub overlay: Option<OverlayPair>,
    pub group_hl: Option<(u64, Vec<usize>)>,
    pub fit_request: bool,
    pub startup_fit: bool,
    pub startup_size: egui::Vec2,
    pub awaiting_paste: bool,
    pub now: f64,
    pub status_msg: String,
}

impl StructuraApp {
    pub fn new(cc: &eframe::CreationContext<'_>) -> Self {
        let theme = Theme::Dark;
        let lang = cc
            .storage
            .and_then(|s| s.get_string("lang"))
            .map(|c| crate::i18n::Lang::from_locale(&c))
            .unwrap_or_else(crate::i18n::detect);
        crate::i18n::set(lang);
        theme::apply(&cc.egui_ctx, theme);
        let lib = Library::load();
        let mut app = StructuraApp {
            theme,
            doc: Doc::default(),
            hist: History::default(),
            view: View::default(),
            mode: Mode::Structure,
            view3d: Default::default(),
            tool: Tool::Select,
            sel: BTreeSet::new(),
            active: None,
            hover: Hover::None,
            drag: Drag::None,
            opts: ViewOpts { show_h: false, numbers: false, partial: false, aromatic_circle: true, grid: true },
            lib,
            palette: PaletteState::default(),
            inspector: InspectorState::default(),
            eq: EqState::default(),
            console: ConsoleState::default(),
            toasts: Vec::new(),
            dialogs: Dialogs { welcome: cc.storage.map(|s| s.get_string("welcomed").is_none()).unwrap_or(true), ..Default::default() },
            bottom_tab: BottomTab::Equations,
            net: Default::default(),
            online: Default::default(),
            show_bottom: cc.storage.and_then(|s| s.get_string("show_bottom")).map(|v| v != "false").unwrap_or(true),
            show_palette: true,
            show_inspector: true,
            pending_port: None,
            flash: Vec::new(),
            bad_flash: Vec::new(),
            canvas_rect: egui::Rect::NOTHING,
            charge_cache: HashMap::new(),
            overlay: None,
            group_hl: None,
            fit_request: true,
            startup_fit: true,
            startup_size: egui::Vec2::ZERO,
            awaiting_paste: false,
            now: 0.0,
            status_msg: String::new(),
        };
        app.load_demo();
        app
    }

    // ------------------------------------------------------------ document

    pub fn load_demo(&mut self) {
        self.doc = Doc::default();
        self.hist.clear();
        let mut x = 0.0;
        let add = |app: &mut StructuraApp, id: Option<u64>, x: &mut f64| {
            if let Some(id) = id {
                if let Some(p) = app.doc.piece_mut(id) {
                    let (lo, hi) = p.bounds();
                    let c = p.center();
                    let w = hi.x - lo.x;
                    p.translate(Vec2::new(*x + w / 2.0 - c.x, -c.y));
                    *x += w + 5.0;
                }
            }
        };
        for bid in ["glucose", "fructose"] {
            if let Some(b) = self.lib.bricks.iter().find(|b| b.id == bid).cloned() {
                let id = self.doc.add_brick(&b);
                add(self, Some(id), &mut x);
            }
        }
        if let Some(m) = self.lib.named_by_name("ATP") {
            let id = self.doc.add_molecule(m);
            add(self, Some(id), &mut x);
        }
        if self.doc.pieces.is_empty() {
            if let Some(m) = self.lib.named_by_name("D-Glucose") {
                let id = self.doc.add_molecule(m);
                add(self, Some(id), &mut x);
            }
        }
        if self.doc.pieces.is_empty() {
            self.doc.add_molecule(demo_ethanol());
        }
        self.active = self.doc.pieces.first().map(|p| p.id);
        self.fit_request = true;
        self.startup_fit = true;
    }

    /// Détecte les ports des pièces qui n'en ont pas (entrée en mode Lego).
    pub fn ensure_ports(&mut self) {
        for p in &mut self.doc.pieces {
            if p.ports.is_empty() {
                p.ports = crate::canvas::lego::detect_ports(&p.molecule);
                if !p.ports.is_empty() && p.color.is_none() {
                    p.color = Some([86, 140, 200]);
                }
            }
        }
    }

    pub fn checkpoint(&mut self) {
        self.hist.checkpoint(&self.doc);
    }

    pub fn undo(&mut self) {
        if self.hist.undo(&mut self.doc) {
            self.after_history();
        }
    }

    pub fn redo(&mut self) {
        if self.hist.redo(&mut self.doc) {
            self.after_history();
        }
    }

    fn after_history(&mut self) {
        self.sel.retain(|(id, a)| self.doc.piece(*id).map(|p| *a < p.molecule.atoms.len()).unwrap_or(false));
        self.pending_port = None;
        if self.active.map(|a| self.doc.piece(a).is_none()).unwrap_or(true) {
            self.active = self.doc.pieces.first().map(|p| p.id);
        }
    }

    pub fn active_piece(&self) -> Option<&Piece> {
        self.active
            .and_then(|id| self.doc.piece(id))
            .or_else(|| self.doc.pieces.last())
    }

    pub fn active_id(&self) -> Option<u64> {
        self.active_piece().map(|p| p.id)
    }

    pub fn toast(&mut self, kind: ToastKind, text: impl Into<String>) {
        let text = text.into();
        self.status_msg = text.clone();
        self.toasts.push(Toast { text, formula: None, kind, born: self.now });
    }

    pub fn toast_formula(&mut self, kind: ToastKind, text: impl Into<String>, formula: impl Into<String>) {
        let text = text.into();
        let formula = formula.into();
        self.status_msg = format!("{text} {formula}");
        self.toasts.push(Toast { text, formula: Some(formula), kind, born: self.now });
    }

    /// Ajoute des molécules sur le canevas, à droite du contenu, et les sélectionne.
    pub fn add_molecules(&mut self, mols: Vec<Molecule>) -> Vec<u64> {
        if mols.is_empty() {
            return vec![];
        }
        self.checkpoint();
        let mut ids = Vec::new();
        let mut x = self.doc.free_x();
        for m in mols {
            let id = self.doc.add_molecule(m);
            let (lo, hi) = self.doc.piece(id).map(|p| p.bounds()).unwrap_or_default();
            let w = hi.x - lo.x;
            let c = self.doc.piece(id).map(|p| p.center()).unwrap_or_default();
            if let Some(p) = self.doc.piece_mut(id) {
                p.translate(Vec2::new(x + w / 2.0 - c.x, -c.y));
            }
            x += w + 3.5;
            ids.push(id);
        }
        self.active = ids.first().copied();
        self.fit_request = true;
        ids
    }

    pub fn dark(&self) -> bool {
        self.theme == Theme::Dark
    }

    pub fn set_theme(&mut self, ctx: &egui::Context, t: Theme) {
        self.theme = t;
        theme::apply(ctx, t);
    }

    // ------------------------------------------------------------ frame

    fn begin_frame(&mut self, ctx: &egui::Context) {
        self.now = ctx.input(|i| i.time);
        self.inspector.env.lang = crate::i18n::get();
        self.overlay = None;
        self.group_hl = None;
        self.handle_dropped(ctx);
        self.handle_paste_events(ctx);
        self.handle_shortcuts(ctx);
        self.poll_simulation(ctx);
        self.poll_network(ctx);
        self.toasts.retain(|t| self.now - t.born < 5.5);
        self.flash.retain(|(_, t)| self.now - *t < 1.2);
        self.bad_flash.retain(|(_, _, t)| self.now - *t < 1.0);
        if !self.toasts.is_empty() || !self.flash.is_empty() || !self.bad_flash.is_empty() {
            ctx.request_repaint_after(std::time::Duration::from_millis(60));
        }
    }

    fn handle_shortcuts(&mut self, ctx: &egui::Context) {
        let typing = ctx.egui_wants_keyboard_input();
        let (undo, redo, all, copy, save, open, fit) = ctx.input(|i| {
            let cmd = i.modifiers.command;
            (
                cmd && !i.modifiers.shift && i.key_pressed(egui::Key::Z),
                (cmd && i.modifiers.shift && i.key_pressed(egui::Key::Z)) || (cmd && i.key_pressed(egui::Key::Y)),
                cmd && i.key_pressed(egui::Key::A),
                cmd && i.key_pressed(egui::Key::C),
                cmd && i.key_pressed(egui::Key::S),
                cmd && i.key_pressed(egui::Key::O),
                i.key_pressed(egui::Key::F) && !i.modifiers.command && !i.modifiers.alt,
            )
        });
        if typing {
            return;
        }
        if undo {
            self.undo();
        }
        if redo {
            self.redo();
        }
        if all {
            self.select_all();
        }
        if copy {
            self.copy_smiles(ctx);
        }
        if save {
            self.save_project();
        }
        if open {
            self.open_file_dialog();
        }
        if fit && self.hover == Hover::None && ctx.input(|i| !i.modifiers.any()) {
            // 'F' sans survol d'atome : ajuster à la vue
            self.fit_request = true;
        }
        self.editor_keys(ctx);
    }

    pub fn select_all(&mut self) {
        self.sel.clear();
        for p in &self.doc.pieces {
            for a in 0..p.molecule.atoms.len() {
                self.sel.insert((p.id, a));
            }
        }
    }

    fn copy_smiles(&mut self, ctx: &egui::Context) {
        if let Some(p) = self.active_piece() {
            let smi = crate::io::smiles_of(&p.molecule);
            if smi.is_empty() {
                self.toast(ToastKind::Warn, crate::i18n::tr("SMILES indisponible pour l'instant."));
            } else {
                ctx.copy_text(smi);
                self.toast(ToastKind::Ok, crate::i18n::tr("SMILES copié dans le presse-papiers."));
            }
        }
    }

    // ------------------------------------------------------------ menus

    fn menu_bar(&mut self, ui: &mut Ui) {
        let c = theme::colors_of(ui);
        egui::MenuBar::new()
            .config(egui::containers::menu::MenuConfig::new().close_behavior(egui::PopupCloseBehavior::CloseOnClick))
            .ui(ui, |ui| {
            ui.label(RichText::new(crate::i18n::tr("⬡ Structura")).strong().size(16.0).color(c.accent));
            ui.add_space(8.0);
            ui.menu_button(crate::i18n::tr("Fichier"), |ui| {
                if ui.button(crate::i18n::tr("Nouveau projet")).clicked() {
                    self.checkpoint();
                    self.doc = Doc::default();
                    self.sel.clear();
                    self.active = None;
                    ui.close();
                }
                if ui.button(crate::i18n::tr("Ouvrir…    Ctrl+O")).clicked() {
                    self.open_file_dialog();
                    ui.close();
                }
                if ui.button(crate::i18n::tr("Enregistrer le projet…    Ctrl+S")).clicked() {
                    self.save_project();
                    ui.close();
                }
                ui.separator();
                if ui.button(crate::i18n::tr("Importer depuis le presse-papiers")).clicked() {
                    self.awaiting_paste = true;
                    ui.ctx().send_viewport_cmd(egui::ViewportCommand::RequestPaste);
                    ui.close();
                }
                if ui.button(crate::i18n::tr("Importer depuis Marvin JS…")).clicked() {
                    self.dialogs.marvin = true;
                    ui.close();
                }
                ui.separator();
                ui.menu_button(crate::i18n::tr("Exporter la sélection"), |ui| {
                    for (label, fmt) in [("MOL", "mol"), ("MRV (Marvin)", "mrv"), ("SMILES", "smi"), ("SVG", "svg")] {
                        if ui.button(label).clicked() {
                            self.export_selection(fmt);
                            ui.close();
                        }
                    }
                });
                ui.separator();
                if ui.button(crate::i18n::tr("Quitter")).clicked() {
                    ui.ctx().send_viewport_cmd(egui::ViewportCommand::Close);
                }
            });
            ui.menu_button(crate::i18n::tr("Édition"), |ui| {
                if ui.add_enabled(self.hist.can_undo(), egui::Button::new(crate::i18n::tr("Annuler    Ctrl+Z"))).clicked() {
                    self.undo();
                    ui.close();
                }
                if ui.add_enabled(self.hist.can_redo(), egui::Button::new(crate::i18n::tr("Rétablir    Maj+Ctrl+Z"))).clicked() {
                    self.redo();
                    ui.close();
                }
                ui.separator();
                if ui.button(crate::i18n::tr("Tout sélectionner    Ctrl+A")).clicked() {
                    self.select_all();
                    ui.close();
                }
                if ui.button(crate::i18n::tr("Supprimer la sélection    Suppr")).clicked() {
                    self.delete_selection();
                    ui.close();
                }
                if ui.button(crate::i18n::tr("Dupliquer la molécule active")).clicked() {
                    self.duplicate_active();
                    ui.close();
                }
                ui.separator();
                if ui.button(crate::i18n::tr("Nettoyer 2D")).clicked() {
                    self.clean_2d();
                    ui.close();
                }
                if ui.button(crate::i18n::tr("Détecter les ports (Lego)")).clicked() {
                    self.detect_ports_active();
                    ui.close();
                }
            });
            ui.menu_button(crate::i18n::tr("Affichage"), |ui| {
                if ui.checkbox(&mut self.opts.show_h, crate::i18n::tr("Afficher les H")).clicked() {
                    ui.close();
                }
                if ui.checkbox(&mut self.opts.numbers, crate::i18n::tr("Numéros d'atomes")).clicked() {
                    ui.close();
                }
                if ui.checkbox(&mut self.opts.partial, crate::i18n::tr("Charges partielles")).clicked() {
                    ui.close();
                }
                if ui.checkbox(&mut self.opts.aromatic_circle, crate::i18n::tr("Cycles aromatiques en cercle")).clicked() {
                    ui.close();
                }
                if ui.checkbox(&mut self.opts.grid, crate::i18n::tr("Grille de points")).clicked() {
                    ui.close();
                }
                ui.separator();
                if ui.button(crate::i18n::tr("Ajuster à la vue    F")).clicked() {
                    self.fit_request = true;
                    ui.close();
                }
                ui.separator();
                if ui.checkbox(&mut self.show_palette, crate::i18n::tr("Palette de briques")).clicked() {
                    ui.close();
                }
                if ui.checkbox(&mut self.show_inspector, crate::i18n::tr("Inspecteur")).clicked() {
                    ui.close();
                }
                if ui.checkbox(&mut self.show_bottom, crate::i18n::tr("Panneau Équations / Script")).clicked() {
                    ui.close();
                }
                ui.separator();
                let dark = self.dark();
                if ui.button(if dark { crate::i18n::tr("☀ Thème clair") } else { crate::i18n::tr("🌙 Thème sombre") }).clicked() {
                    let ctx = ui.ctx().clone();
                    self.set_theme(&ctx, if dark { Theme::Light } else { Theme::Dark });
                    ui.close();
                }
            });
            ui.menu_button(crate::i18n::tr("Exemples"), |ui| {
                self.examples_menu(ui);
            });
            ui.menu_button(crate::i18n::tr("Aide"), |ui| {
                if ui.button(crate::i18n::tr("Raccourcis clavier")).clicked() {
                    self.dialogs.shortcuts = true;
                    ui.close();
                }
                if ui.button(crate::i18n::tr("Afficher l'accueil")).clicked() {
                    self.dialogs.welcome = true;
                    ui.close();
                }
                if ui.button(crate::i18n::tr("À propos de Structura")).clicked() {
                    self.dialogs.about = true;
                    ui.close();
                }
            });

            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                let dark = self.dark();
                let cur = crate::i18n::get();
                egui::ComboBox::from_id_salt("lang_combo")
                    .selected_text(format!("🌐 {}", cur.native_name()))
                    .width(120.0)
                    .show_ui(ui, |ui| {
                        for l in crate::i18n::Lang::ALL {
                            if ui.selectable_label(cur == l, l.native_name()).clicked() {
                                crate::i18n::set(l);
                            }
                        }
                    })
                    .response
                    .on_hover_text(crate::i18n::tr("Langue"));
                if ui.button(if dark { "☀" } else { "🌙" }).on_hover_text(crate::i18n::tr("Basculer le thème clair / sombre")).clicked() {
                    let ctx = ui.ctx().clone();
                    self.set_theme(&ctx, if dark { Theme::Light } else { Theme::Dark });
                }
                ui.add_space(6.0);
                // sélecteur de mode
                let mut mode = self.mode;
                ui.selectable_value(&mut mode, Mode::Lego, crate::i18n::tr("🧱 Lego"));
                ui.selectable_value(&mut mode, Mode::ThreeD, crate::i18n::tr("🧊 3D"));
                ui.selectable_value(&mut mode, Mode::Structure, crate::i18n::tr("✏ Structure"));
                if mode != self.mode {
                    self.mode = mode;
                    self.pending_port = None;
                    if mode == Mode::Lego {
                        self.ensure_ports();
                    }
                    self.fit_request = true;
                }
                ui.label(theme::dim(ui, crate::i18n::tr("Mode :")));
            });
        });
    }

    fn examples_menu(&mut self, ui: &mut Ui) {
        let examples = crate::console::list_examples();
        for (name, src) in examples {
            if ui.button(&name).clicked() {
                self.console.src = src;
                self.show_bottom = true;
                self.bottom_tab = BottomTab::Script;
                ui.close();
            }
        }
    }

    pub fn delete_selection(&mut self) {
        if self.sel.is_empty() {
            if let Hover::Atom(pid, a) = self.hover {
                self.erase_atom(pid, a);
            }
            return;
        }
        self.checkpoint();
        let mut by_piece: std::collections::BTreeMap<u64, Vec<usize>> = Default::default();
        for (p, a) in &self.sel {
            by_piece.entry(*p).or_default().push(*a);
        }
        for (pid, mut atoms) in by_piece {
            atoms.sort_unstable();
            for a in atoms.into_iter().rev() {
                if let Some(p) = self.doc.piece_mut(pid) {
                    p.remove_atom(a);
                }
            }
            self.doc.normalize_piece(pid);
        }
        self.sel.clear();
        self.hover = Hover::None;
        if self.active.map(|a| self.doc.piece(a).is_none()).unwrap_or(false) {
            self.active = self.doc.pieces.first().map(|p| p.id);
        }
    }

    pub fn duplicate_active(&mut self) {
        let Some(p) = self.active_piece().cloned() else { return };
        self.checkpoint();
        let x = self.doc.free_x();
        let mut np = p.clone();
        np.id = 0;
        let (lo, hi) = np.bounds();
        np.translate(Vec2::new(x - lo.x, 0.0));
        let _ = hi;
        let id = self.doc.add_piece(np);
        self.active = Some(id);
        self.fit_request = true;
    }

    pub fn clean_2d(&mut self) {
        let Some(id) = self.active_id() else { return };
        self.checkpoint();
        if let Some(p) = self.doc.piece_mut(id) {
            let c = p.center();
            structura_core::io::layout::compute_2d_coords(&mut p.molecule);
            let c2 = p.center();
            p.translate(c.sub(c2));
        }
        self.toast(ToastKind::Ok, crate::i18n::tr("Géométrie 2D nettoyée."));
    }

    // ------------------------------------------------------------ status bar

    fn status_bar(&mut self, ui: &mut Ui) {
        let c = theme::colors_of(ui);
        ui.horizontal(|ui| {
            ui.label(RichText::new(format!("🔍 {:.0} %", self.view.zoom * 100.0)).color(c.text_dim));
            ui.separator();
            let (na, nb): (usize, usize) = self
                .doc
                .pieces
                .iter()
                .fold((0, 0), |(a, b), p| (a + p.molecule.atoms.len(), b + p.molecule.bonds.len()));
            ui.label(RichText::new(crate::i18n::trn("{m} molécule(s) · {a} atomes · {b} liaisons", &[("m", self.doc.pieces.len().to_string()), ("a", na.to_string()), ("b", nb.to_string())])).color(c.text_dim));
            if let Some(p) = self.active_piece() {
                ui.separator();
                ui.label(RichText::new(crate::i18n::tr("Sélection :")).color(c.text_dim));
                let job = crate::rich::formula_job(&p.molecule.formula(), 13.5, c.accent);
                ui.label(job);
                ui.label(RichText::new(format!("{:.2} g/mol", p.molecule.molar_mass())).color(c.text_dim));
            }
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                if !self.status_msg.is_empty() {
                    ui.label(RichText::new(&self.status_msg).color(c.text_dim).italics());
                }
            });
        });
    }

    fn toasts_ui(&mut self, ctx: &egui::Context) {
        if self.toasts.is_empty() {
            return;
        }
        let dark = self.dark();
        let c = theme::colors(dark);
        egui::Area::new(egui::Id::unique("toasts"))
            .anchor(Align2::CENTER_BOTTOM, [0.0, -48.0])
            .order(egui::Order::Foreground)
            .interactable(false)
            .show(ctx, |ui| {
                for t in self.toasts.iter().rev().take(4) {
                    let age = (self.now - t.born) as f32;
                    let alpha = if age > 4.5 { (5.5 - age).clamp(0.0, 1.0) } else { 1.0 };
                    let col = match t.kind {
                        ToastKind::Info => c.accent,
                        ToastKind::Ok => c.good,
                        ToastKind::Warn => c.accent2,
                        ToastKind::Err => c.bad,
                    };
                    egui::Frame::new()
                        .fill(c.bg_card.gamma_multiply(alpha))
                        .stroke(egui::Stroke::new(1.5, col.gamma_multiply(alpha)))
                        .corner_radius(CornerRadius::same(10))
                        .inner_margin(Margin::symmetric(14, 8))
                        .shadow(egui::epaint::Shadow { offset: [0, 4], blur: 14, spread: 0, color: Color32::from_black_alpha((90.0 * alpha) as u8) })
                        .show(ui, |ui| {
                            ui.horizontal(|ui| {
                                let icon = match t.kind {
                                    ToastKind::Info => "ℹ",
                                    ToastKind::Ok => "✔",
                                    ToastKind::Warn => "⚠",
                                    ToastKind::Err => "✖",
                                };
                                ui.label(RichText::new(icon).color(col.gamma_multiply(alpha)));
                                ui.label(RichText::new(&t.text).color(c.text.gamma_multiply(alpha)));
                                if let Some(f) = &t.formula {
                                    ui.label(crate::rich::formula_job(f, 14.0, col.gamma_multiply(alpha)));
                                }
                            });
                        });
                    ui.add_space(4.0);
                }
            });
    }

    // ------------------------------------------------------------ dialogs

    fn dialogs_ui(&mut self, ctx: &egui::Context) {
        if self.dialogs.welcome {
            let c = theme::colors(self.dark());
            let mut close = false;
            egui::Window::new(crate::i18n::tr("Bienvenue dans Structura"))
                .collapsible(false)
                .resizable(false)
                .anchor(egui::Align2::CENTER_CENTER, [0.0, 0.0])
                .show(ctx, |ui| {
                    ui.set_max_width(420.0);
                    ui.add_space(theme::S1);
                    for (icon, t, d) in [
                        ("✏", crate::i18n::tr("Dessinez"), crate::i18n::tr("Utilisez les outils de gauche ; les modifications qui violeraient les valences sont refusées.")),
                        ("🧱", crate::i18n::tr("Assemblez"), crate::i18n::tr("Glissez des briques ou des molécules depuis la palette, puis passez en mode Lego pour les assembler.")),
                        ("⚗", crate::i18n::tr("Prédisez"), crate::i18n::tr("Le panneau de droite prédit les réactions, les interactions et simule les réseaux.")),
                    ] {
                        ui.horizontal(|ui| {
                            ui.label(RichText::new(icon).size(26.0).color(c.accent));
                            ui.vertical(|ui| {
                                ui.label(RichText::new(t).strong());
                                ui.label(theme::dim(ui, d));
                            });
                        });
                        ui.add_space(theme::S2);
                    }
                    ui.add_space(theme::S4);
                    ui.vertical_centered(|ui| {
                        if theme::primary_button(ui, crate::i18n::tr("Commencer")).clicked() {
                            close = true;
                        }
                    });
                });
            if close {
                self.dialogs.welcome = false;
            }
        }
        if self.dialogs.marvin {
            self.marvin_dialog(ctx);
        }
        if self.dialogs.ptable {
            self.periodic_table_window(ctx);
        }
        if self.dialogs.about {
            let mut open = true;
            egui::Window::new(crate::i18n::tr("À propos de Structura"))
                .open(&mut open)
                .collapsible(false)
                .resizable(false)
                .anchor(Align2::CENTER_CENTER, [0.0, 0.0])
                .show(ctx, |ui| {
                    ui.label(RichText::new(crate::i18n::tr("Structura")).heading().color(theme::colors_of(ui).accent));
                    ui.label(crate::i18n::tr("Chimie par briques Lego : molécules, interactions probabilistes,"));
                    ui.label(crate::i18n::tr("réactions, simulation stochastique et équations mhchem."));
                    ui.add_space(6.0);
                    ui.label(theme::dim(ui, crate::i18n::tr("Application 100 % Rust (egui/eframe). Version 0.1.")));
                });
            self.dialogs.about = open;
        }
        if self.dialogs.shortcuts {
            let mut open = true;
            egui::Window::new(crate::i18n::tr("Raccourcis clavier"))
                .open(&mut open)
                .collapsible(false)
                .anchor(Align2::CENTER_CENTER, [0.0, 0.0])
                .show(ctx, |ui| {
                    egui::Grid::new("shortcuts").num_columns(2).spacing([24.0, 4.0]).show(ui, |ui| {
                        for (k, d) in [
                            (crate::i18n::tr("Ctrl/Cmd + Z / Maj+Z"), crate::i18n::tr("Annuler / rétablir")),
                            (crate::i18n::tr("Ctrl/Cmd + A"), crate::i18n::tr("Tout sélectionner")),
                            (crate::i18n::tr("Ctrl/Cmd + C / V"), crate::i18n::tr("Copier SMILES / coller une structure")),
                            (crate::i18n::tr("Ctrl/Cmd + O / S"), crate::i18n::tr("Ouvrir / enregistrer")),
                            (crate::i18n::tr("Ctrl/Cmd + Entrée"), crate::i18n::tr("Exécuter le script")),
                            (crate::i18n::tr("Molette / pincement"), crate::i18n::tr("Zoom")),
                            (crate::i18n::tr("Clic milieu/droit ou Espace + glisser"), crate::i18n::tr("Déplacer la vue")),
                            ("F", crate::i18n::tr("Ajuster à la vue")),
                            ("C N O S P F I H B L", crate::i18n::tr("Sur un atome : change l'élément (B = Br, L = Cl)")),
                            ("1 2 3", crate::i18n::tr("Sur une liaison : ordre simple / double / triple")),
                            ("+ / -", crate::i18n::tr("Sur un atome : charge")),
                            (crate::i18n::tr("Suppr / Retour"), crate::i18n::tr("Supprimer la sélection ou l'élément survolé")),
                            (crate::i18n::tr("Échap"), crate::i18n::tr("Annuler l'action en cours")),
                        ] {
                            ui.label(RichText::new(k).strong().monospace());
                            ui.label(d);
                            ui.end_row();
                        }
                    });
                });
            self.dialogs.shortcuts = open;
        }
    }

    fn marvin_dialog(&mut self, ctx: &egui::Context) {
        let mut open = true;
        let dark = self.dark();
        let c = theme::colors(dark);
        let mut do_import: Option<Vec<Molecule>> = None;
        egui::Window::new(crate::i18n::tr("Importer depuis Marvin JS"))
            .open(&mut open)
            .default_size([620.0, 560.0])
            .anchor(Align2::CENTER_CENTER, [0.0, 0.0])
            .show(ctx, |ui| {
                theme::card(ui).show(ui, |ui| {
                    ui.label(RichText::new(crate::i18n::tr("Comment faire ?")).strong().color(c.accent));
                    ui.label(crate::i18n::tr("1. Dans Marvin JS (ou Ketcher, JSME, ChemDraw) : menu Fichier → Exporter / « Copy as » → MRV, MOL ou SMILES."));
                    ui.label(crate::i18n::tr("2. Copiez le texte obtenu, puis collez-le dans la zone ci-dessous (Ctrl/Cmd + V)."));
                    ui.label(crate::i18n::tr("3. L'aperçu se met à jour automatiquement ; cliquez sur « Importer »."));
                });
                ui.add_space(6.0);
                ui.horizontal(|ui| {
                    if ui.button(crate::i18n::tr("📋 Coller depuis le presse-papiers")).clicked() {
                        self.awaiting_paste = true;
                        ui.ctx().send_viewport_cmd(egui::ViewportCommand::RequestPaste);
                    }
                    if ui.button(crate::i18n::tr("Effacer")).clicked() {
                        self.dialogs.marvin_text.clear();
                    }
                });
                egui::ScrollArea::vertical().id_salt("marvin_scroll").max_height(200.0).show(ui, |ui| {
                    ui.add(
                        egui::TextEdit::multiline(&mut self.dialogs.marvin_text)
                            .code_editor()
                            .desired_rows(10)
                            .desired_width(f32::INFINITY)
                            .hint_text(crate::i18n::tr("<MDocument>…</MDocument>  ou  M  END  ou  CC(=O)O")),
                    );
                });
                ui.add_space(6.0);
                let key = {
                    use std::hash::{Hash, Hasher};
                    let mut h = std::collections::hash_map::DefaultHasher::new();
                    self.dialogs.marvin_text.hash(&mut h);
                    h.finish()
                };
                if self.dialogs.marvin_cache.as_ref().map(|c| c.0 != key).unwrap_or(true) {
                    let r = if self.dialogs.marvin_text.trim().is_empty() {
                        Ok(vec![])
                    } else {
                        crate::io::import_text(&self.dialogs.marvin_text)
                    };
                    self.dialogs.marvin_cache = Some((key, r));
                }
                match &self.dialogs.marvin_cache.as_ref().unwrap().1 {
                    Err(e) => {
                        ui.colored_label(c.bad, format!("✖ {e}"));
                    }
                    Ok(v) if v.is_empty() => {
                        ui.label(theme::dim(ui, crate::i18n::tr("Aperçu : rien à importer pour l'instant.")));
                    }
                    Ok(v) => {
                        ui.label(RichText::new(crate::i18n::trn("Aperçu : {n} molécule(s) reconnue(s)", &[("n", v.len().to_string())])).color(c.good));
                        egui::ScrollArea::horizontal().id_salt("marvin_prev").show(ui, |ui| {
                            ui.horizontal(|ui| {
                                for m in v.iter().take(12) {
                                    theme::card(ui).show(ui, |ui| {
                                        let (rect, _) = ui.allocate_exact_size(egui::vec2(150.0, 120.0), egui::Sense::hover());
                                        crate::canvas::render::draw_thumbnail(ui.painter(), rect, m, dark, c.bond);
                                        ui.label(crate::rich::formula_job(&m.formula(), 13.0, c.text));
                                    });
                                }
                            });
                        });
                        if theme::primary_button(ui, crate::i18n::tr("Importer sur le canevas")).clicked() {
                            do_import = Some(v.clone());
                        }
                    }
                }
            });
        if let Some(v) = do_import {
            let n = v.len();
            self.add_molecules(v);
            self.toast(ToastKind::Ok, crate::i18n::trn("{n} molécule(s) importée(s).", &[("n", n.to_string())]));
            open = false;
        }
        self.dialogs.marvin = open;
    }
}

fn demo_ethanol() -> Molecule {
    use structura_core::{Atom, BondOrder};
    let mut m = Molecule::new(crate::i18n::tr("Éthanol"));
    let c1 = m.add_atom(Atom::new(6).at(0.0, 0.0));
    let c2 = m.add_atom(Atom::new(6).at(1.3, 0.75));
    let o = m.add_atom(Atom::new(8).at(2.6, 0.0));
    m.add_bond(c1, c2, BondOrder::Single);
    m.add_bond(c2, o, BondOrder::Single);
    m
}

impl eframe::App for StructuraApp {
    fn save(&mut self, storage: &mut dyn eframe::Storage) {
        storage.set_string("lang", crate::i18n::get().code().to_string());
        storage.set_string("show_bottom", self.show_bottom.to_string());
        if !self.dialogs.welcome {
            storage.set_string("welcomed", "1".into());
        }
    }

    fn ui(&mut self, ui: &mut Ui, _frame: &mut eframe::Frame) {
        let ctx = ui.ctx().clone();
        self.begin_frame(&ctx);
        let c = theme::colors(self.dark());
        let panel_frame = egui::Frame::new().fill(c.bg_panel).inner_margin(Margin::symmetric(10, 8));

        egui::Panel::top("menu").frame(panel_frame).show(ui, |ui| self.menu_bar(ui));
        egui::Panel::bottom("status")
            .frame(egui::Frame::new().fill(c.bg_panel).inner_margin(Margin::symmetric(12, 4)))
            .show(ui, |ui| self.status_bar(ui));

        if self.show_palette {
            egui::Panel::left("palette")
                .resizable(true)
                .default_size(250.0)
                .size_range(190.0..=420.0)
                .frame(panel_frame)
                .show(ui, |ui| self.palette_ui(ui));
        }
        egui::Panel::left("tools")
            .resizable(false)
            .exact_size(70.0)
            .frame(egui::Frame::new().fill(c.bg_panel).inner_margin(Margin::symmetric(6, 8)))
            .show(ui, |ui| self.toolbar_ui(ui));
        if self.show_inspector {
            egui::Panel::right("inspector")
                .resizable(true)
                .default_size(360.0)
                .size_range(280.0..=640.0)
                .frame(panel_frame)
                .show(ui, |ui| self.inspector_ui(ui));
        }
        if self.show_bottom {
            egui::Panel::bottom("bottom")
                .resizable(true)
                .default_size(200.0)
                .size_range(100.0..=600.0)
                .frame(panel_frame)
                .show(ui, |ui| self.bottom_panel(ui));
        }
        else {
            egui::Panel::bottom("bottom_collapsed")
                .frame(egui::Frame::new().fill(c.bg_panel).inner_margin(Margin::symmetric(10, 2)))
                .show(ui, |ui| {
                    if ui.small_button(crate::i18n::tr("▲ Équations · Script · Réseau")).clicked() {
                        self.show_bottom = true;
                    }
                });
        }
        egui::CentralPanel::default()
            .frame(egui::Frame::new().fill(c.bg_canvas))
            .show(ui, |ui| self.show_canvas(ui));

        self.dialogs_ui(&ctx);
        self.toasts_ui(&ctx);
    }
}

impl StructuraApp {
    fn bottom_panel(&mut self, ui: &mut Ui) {
        ui.horizontal(|ui| {
            ui.selectable_value(&mut self.bottom_tab, BottomTab::Equations, crate::i18n::tr("⚗ Équations"));
            ui.selectable_value(&mut self.bottom_tab, BottomTab::Script, crate::i18n::tr("⌨ Script"));
            ui.selectable_value(&mut self.bottom_tab, BottomTab::Network, crate::i18n::tr("🕸 Réseau"));
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                if ui.small_button("×").on_hover_text(crate::i18n::tr("Masquer le panneau")).clicked() {
                    self.show_bottom = false;
                }
            });
        });
        ui.separator();
        match self.bottom_tab {
            BottomTab::Equations => self.equation_ui(ui),
            BottomTab::Script => self.console_ui(ui),
            BottomTab::Network => self.network_ui(ui),
        }
    }
}
