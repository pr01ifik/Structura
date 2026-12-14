//! Console de script (Structura-Pipe) : éditeur coloré, exécution, sorties riches.

use egui::text::{LayoutJob, TextFormat};
use egui::{Color32, FontId, Key, Modifiers, RichText, Ui};
use structura_lang::{run_script, ScriptOutput, Workspace};

use crate::app::{StructuraApp, ToastKind};
use crate::canvas::render;
use crate::theme;

pub struct ConsoleState {
    pub src: String,
    pub outputs: Vec<ScriptOutput>,
    pub error: Option<String>,
    pub ran: bool,
}

impl Default for ConsoleState {
    fn default() -> Self {
        Self {
            src: DEFAULT_SCRIPT.lines().map(crate::i18n::tr_dyn).collect::<Vec<_>>().join("\n") + "\n",
            outputs: vec![],
            error: None,
            ran: false,
        }
    }
}

const DEFAULT_SCRIPT: &str = r#"# Structura-Pipe : une instruction par ligne, # pour commenter
env temp=310.15 ph=7.4 enzymes=[hexokinase]

glc = named("D-Glucose")
atp = named("ATP")
g6p = react(glc, atp)
info(g6p)
\ce{C6H12O6 + ATP -> C6H13O9P + ADP}
"#;

const BUILTIN_EXAMPLES: &[(&str, &str)] = &[
    ("Phosphorylation du glucose", DEFAULT_SCRIPT),
    (
        "Équilibrer une combustion",
        "# Équilibrage automatique\nbalance(\"C6H12O6 + O2 -> CO2 + H2O\")\nbalance(\"Fe + O2 -> Fe2O3\")\n\\ce{CH4 + O2 -> CO2 + H2O}\n",
    ),
    (
        "Maltose (liaison α-1,4)",
        "# Deux glucoses assemblés avec libération d'eau\nmal = brick(\"glucose\") | snap(\"O4\", brick(\"glucose\"), \"C1\")\ninfo(mal)\ngroups(mal)\n",
    ),
    (
        "Interaction glucose / eau",
        "env temp=298.15 ph=7.0\nglc = named(\"D-Glucose\")\ninteract(glc, named(\"Water\"))\n",
    ),
    (
        "Simulation stochastique",
        "env temp=310.15 ph=7.4 enzymes=[hexokinase]\nglc = named(\"D-Glucose\")\natp = named(\"ATP\")\npredict(glc, atp)\nsimulate(glc=1000, atp=1000, t=10)\n",
    ),
];

/// Exemples : dossier `examples/` s'il existe, sinon exemples intégrés.
pub fn list_examples() -> Vec<(String, String)> {
    let mut out: Vec<(String, String)> = Vec::new();
    let mut dirs: Vec<std::path::PathBuf> = vec!["examples".into(), "../examples".into()];
    dirs.push(std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples"));
    if let Ok(exe) = std::env::current_exe() {
        if let Some(d) = exe.parent() {
            dirs.push(d.join("examples"));
            dirs.push(d.join("../examples"));
        }
    }
    for d in dirs {
        if let Ok(rd) = std::fs::read_dir(&d) {
            let mut files: Vec<_> = rd.filter_map(|e| e.ok()).map(|e| e.path()).filter(|p| p.extension().map(|x| x == "sp").unwrap_or(false)).collect();
            files.sort();
            for f in files {
                if let Ok(src) = std::fs::read_to_string(&f) {
                    let name = f.file_stem().and_then(|s| s.to_str()).unwrap_or("exemple").to_string();
                    if !out.iter().any(|(n, _)| *n == name) {
                        out.push((name, src));
                    }
                }
            }
            if !out.is_empty() {
                break;
            }
        }
    }
    if out.is_empty() {
        out = BUILTIN_EXAMPLES
            .iter()
            .map(|(n, s)| (crate::i18n::tr(n).to_string(), s.lines().map(crate::i18n::tr_dyn).collect::<Vec<_>>().join("\n") + "\n"))
            .collect();
    }
    out
}

const KEYWORDS: &[&str] = &["env", "as", "let", "export"];
const BUILTINS: &[&str] = &[
    "named", "smiles", "brick", "react", "info", "groups", "interact", "predict", "balance", "simulate", "snap", "export", "mol", "mrv",
];

/// Coloration syntaxique simple.
pub fn highlight(text: &str, dark: bool, size: f32) -> LayoutJob {
    let (kw, func, st, cm, num, ce, plain, op) = if dark {
        (
            Color32::from_rgb(34, 211, 197),
            Color32::from_rgb(122, 162, 247),
            Color32::from_rgb(251, 146, 60),
            Color32::from_rgb(107, 122, 153),
            Color32::from_rgb(224, 175, 104),
            Color32::from_rgb(187, 154, 247),
            Color32::from_rgb(220, 226, 240),
            Color32::from_rgb(150, 160, 185),
        )
    } else {
        (
            Color32::from_rgb(8, 145, 178),
            Color32::from_rgb(37, 99, 235),
            Color32::from_rgb(194, 65, 12),
            Color32::from_rgb(120, 130, 150),
            Color32::from_rgb(161, 98, 7),
            Color32::from_rgb(126, 34, 206),
            Color32::from_rgb(30, 41, 59),
            Color32::from_rgb(100, 110, 130),
        )
    };
    let mut job = LayoutJob::default();
    let font = FontId::monospace(size);
    let mut add = |s: &str, c: Color32| {
        if !s.is_empty() {
            job.append(s, 0.0, TextFormat { font_id: font.clone(), color: c, ..Default::default() });
        }
    };
    let chars: Vec<char> = text.chars().collect();
    let n = chars.len();
    let mut i = 0;
    while i < n {
        let ch = chars[i];
        if ch == '#' {
            let mut j = i;
            while j < n && chars[j] != '\n' {
                j += 1;
            }
            add(&chars[i..j].iter().collect::<String>(), cm);
            i = j;
        } else if ch == '"' {
            let mut j = i + 1;
            while j < n && chars[j] != '"' && chars[j] != '\n' {
                j += 1;
            }
            let end = if j < n && chars[j] == '"' { j + 1 } else { j };
            add(&chars[i..end].iter().collect::<String>(), st);
            i = end;
        } else if ch == '\\' && chars[i..].iter().take(4).collect::<String>() == "\\ce{" {
            let mut depth = 0;
            let mut j = i + 3;
            while j < n {
                if chars[j] == '{' {
                    depth += 1;
                } else if chars[j] == '}' {
                    depth -= 1;
                    if depth == 0 {
                        j += 1;
                        break;
                    }
                } else if chars[j] == '\n' {
                    break;
                }
                j += 1;
            }
            add(&chars[i..j.min(n)].iter().collect::<String>(), ce);
            i = j.min(n);
        } else if ch.is_alphabetic() || ch == '_' {
            let mut j = i;
            while j < n && (chars[j].is_alphanumeric() || chars[j] == '_' || chars[j] == '-' && false) {
                j += 1;
            }
            let w: String = chars[i..j].iter().collect();
            let next = chars[j..].iter().find(|c| !c.is_whitespace() || **c == '\n');
            let col = if KEYWORDS.contains(&w.as_str()) {
                kw
            } else if BUILTINS.contains(&w.as_str()) && next == Some(&'(') || BUILTINS.contains(&w.as_str()) && w == "env" {
                func
            } else if next == Some(&'(') {
                func
            } else {
                plain
            };
            add(&w, col);
            i = j;
        } else if ch.is_ascii_digit() {
            let mut j = i;
            while j < n && (chars[j].is_ascii_digit() || chars[j] == '.' || chars[j] == 'e') {
                j += 1;
            }
            add(&chars[i..j].iter().collect::<String>(), num);
            i = j;
        } else if "|=<>-+(),[]".contains(ch) {
            add(&ch.to_string(), op);
            i += 1;
        } else {
            add(&ch.to_string(), plain);
            i += 1;
        }
    }
    job
}

impl StructuraApp {
    pub fn run_console(&mut self) {
        let mut ws = Workspace::default();
        ws.env.lang = crate::i18n::get();
        match run_script(&self.console.src, &mut ws) {
            Ok(outs) => {
                self.console.outputs = outs;
                self.console.error = None;
                if self.console.outputs.is_empty() {
                    self.toast(ToastKind::Info, crate::i18n::tr("Script exécuté : aucune sortie."));
                }
            }
            Err(e) => {
                self.console.outputs.clear();
                self.console.error = Some(if e.line > 0 { crate::i18n::trn("Ligne {l} : {m}", &[("l", e.line.to_string()), ("m", e.msg.clone())]) } else { e.msg.clone() });
            }
        }
        self.console.ran = true;
    }

    pub fn console_ui(&mut self, ui: &mut Ui) {
        let c = theme::colors_of(ui);
        let dark = ui.visuals().dark_mode;
        let editor_id = egui::Id::unique("console_editor");
        let focused = ui.memory(|m| m.has_focus(editor_id));
        let mut run = false;
        if focused && ui.input_mut(|i| i.consume_key(Modifiers::COMMAND, Key::Enter)) {
            run = true;
        }
        ui.horizontal(|ui| {
            if theme::primary_button(ui, crate::i18n::tr("▶ Exécuter")).on_hover_text(crate::i18n::tr("Ctrl/Cmd + Entrée")).clicked() {
                run = true;
            }
            if ui.button(crate::i18n::tr("Effacer la sortie")).clicked() {
                self.console.outputs.clear();
                self.console.error = None;
            }
            ui.menu_button(crate::i18n::tr("Exemples ▾"), |ui| {
                for (name, src) in list_examples() {
                    if ui.button(&name).clicked() {
                        self.console.src = src;
                        ui.close();
                    }
                }
            });
            ui.label(theme::dim(ui, crate::i18n::tr("Structura-Pipe · Ctrl/Cmd + Entrée pour exécuter")));
        });
        if run {
            self.run_console();
        }
        ui.add_space(4.0);

        let mut to_add: Vec<structura_core::Molecule> = vec![];
        ui.columns(2, |cols| {
            // éditeur
            let ui = &mut cols[0];
            egui::ScrollArea::vertical().id_salt("console_src").auto_shrink([false, false]).show(ui, |ui| {
                let mut layouter = |ui: &Ui, text: &dyn egui::TextBuffer, wrap: f32| {
                    let mut job = highlight(text.as_str(), dark, 13.0);
                    job.wrap.max_width = wrap;
                    ui.painter().layout_job(job)
                };
                ui.add(
                    egui::TextEdit::multiline(&mut self.console.src)
                        .id(editor_id)
                        .code_editor()
                        .desired_width(f32::INFINITY)
                        .desired_rows(8)
                        .layouter(&mut layouter),
                );
            });
            // sorties
            let ui = &mut cols[1];
            egui::ScrollArea::vertical().id_salt("console_out").auto_shrink([false, false]).show(ui, |ui| {
                if let Some(e) = &self.console.error {
                    theme::card(ui).stroke(egui::Stroke::new(1.0, c.bad)).show(ui, |ui| {
                        ui.colored_label(c.bad, RichText::new(format!("✖ {e}")).monospace());
                    });
                }
                if self.console.outputs.is_empty() && self.console.error.is_none() {
                    ui.label(theme::dim(ui, if self.console.ran { crate::i18n::tr("Aucune sortie.") } else { crate::i18n::tr("Les résultats du script apparaîtront ici.") }));
                }
                for out in &self.console.outputs {
                    match out {
                        ScriptOutput::Molecule { name, molecule } => {
                            theme::card(ui).inner_margin(egui::Margin::same(8)).show(ui, |ui| {
                                ui.horizontal(|ui| {
                                    let (rect, _) = ui.allocate_exact_size(egui::vec2(96.0, 72.0), egui::Sense::hover());
                                    render::draw_thumbnail(ui.painter(), rect, molecule, dark, c.bond);
                                    ui.vertical(|ui| {
                                        ui.label(RichText::new(name).strong());
                                        ui.label(crate::rich::formula_job(&molecule.formula(), 14.0, c.accent));
                                        ui.label(theme::dim(ui, format!("{:.2} g/mol", molecule.molar_mass())));
                                        if ui.button(crate::i18n::tr("＋ Ajouter au canevas")).clicked() {
                                            let mut m = molecule.clone();
                                            if m.name.is_empty() {
                                                m.name = name.clone();
                                            }
                                            to_add.push(m);
                                        }
                                    });
                                });
                            });
                        }
                        ScriptOutput::Text(t) => {
                            ui.label(RichText::new(t).monospace().size(12.5));
                        }
                        ScriptOutput::Trajectory { name, times, species, values } => {
                            theme::card(ui).inner_margin(egui::Margin::same(8)).show(ui, |ui| {
                                ui.label(RichText::new(name).strong());
                                egui_plot::Plot::new(("traj", name.as_str()))
                                    .height(200.0)
                                    .legend(egui_plot::Legend::default())
                                    .x_axis_label("t (s)")
                                    .y_axis_label("mM")
                                    .show(ui, |plot| {
                                        for (j, sp) in species.iter().enumerate() {
                                            let pts: Vec<[f64; 2]> = times
                                                .iter()
                                                .zip(values.iter())
                                                .filter_map(|(t, row)| row.get(j).map(|v| [*t, *v]))
                                                .collect();
                                            plot.line(egui_plot::Line::new(sp.as_str(), egui_plot::PlotPoints::from(pts)));
                                        }
                                    });
                            });
                        }
                        ScriptOutput::Equation(s) => {
                            theme::card(ui).inner_margin(egui::Margin::same(8)).show(ui, |ui| {
                                crate::equation::render_mhchem(ui, s, 20.0);
                            });
                        }
                        ScriptOutput::Reactions(v) => {
                            for r in v {
                                theme::card(ui).inner_margin(egui::Margin::same(8)).show(ui, |ui| {
                                    ui.label(RichText::new(crate::i18n::rule_name(&r.rule_id, &r.rule_name)).strong());
                                    ui.horizontal(|ui| {
                                        theme::prob_bar(ui, r.probability, c.accent, 120.0);
                                        ui.label(format!("{:.1} %   ΔG = {:.1} kJ/mol", r.probability * 100.0, r.delta_g_kj));
                                    });
                                    crate::equation::render_mhchem(ui, &r.equation, 16.0);
                                });
                            }
                        }
                    }
                    ui.add_space(2.0);
                }
            });
        });
        if !to_add.is_empty() {
            let n = to_add.len();
            self.add_molecules(to_add);
            self.toast(ToastKind::Ok, crate::i18n::trn("{n} molécule(s) ajoutée(s) au canevas.", &[("n", n.to_string())]));
        }
    }
}
