//! Import / export : fichiers, presse-papiers, glisser-déposer, projets, SVG.

use std::path::Path;
use structura_core::io::{self, FormatError};
use structura_core::{BondOrder, BondStereo, Molecule};

use crate::app::{BottomTab, StructuraApp, ToastKind};
use crate::canvas::render::{atom_color, find_rings};
use crate::document::{Doc, Project};

// ------------------------------------------------------------------ erreurs & formats

pub fn fr_err(e: &FormatError) -> String {
    match e {
        FormatError::Parse { pos, msg } => crate::i18n::trn("Erreur de lecture à la position {pos} : {msg}", &[("pos", pos.to_string()), ("msg", msg.clone())]),
        FormatError::Unsupported(s) => crate::i18n::trn("Format non pris en charge pour l'instant ({s}).", &[("s", s.clone())]),
    }
}

/// Importe n'importe quel texte (MRV, MOL, SDF, SMILES) ; messages en français.
pub fn import_text(text: &str) -> Result<Vec<Molecule>, String> {
    if text.trim().is_empty() {
        return Err(crate::i18n::tr("Le texte est vide.").into());
    }
    match io::import_auto(text) {
        Ok(v) if v.is_empty() => Err(crate::i18n::tr("Aucune molécule trouvée dans ce texte.").into()),
        Ok(v) => Ok(v),
        Err(e) => Err(fr_err(&e)),
    }
}

pub fn smiles_of(m: &Molecule) -> String {
    io::smiles::to_smiles(m)
}

pub fn molfile_of(m: &Molecule) -> String {
    io::molfile::write_molfile(m)
}

pub fn mrv_of(mols: &[Molecule]) -> String {
    io::mrv::write_mrv(mols)
}

// ------------------------------------------------------------------ SVG

fn esc(s: &str) -> String {
    s.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;")
}

fn hex(c: egui::Color32) -> String {
    format!("#{:02x}{:02x}{:02x}", c.r(), c.g(), c.b())
}

/// Exporte le dessin 2D (formule topologique) en SVG.
pub fn svg_of(mols: &[Molecule]) -> String {
    let s = 40.0f64; // pixels par unité
    let fs = 15.0f64;
    let mut lo = (f64::INFINITY, f64::INFINITY);
    let mut hi = (f64::NEG_INFINITY, f64::NEG_INFINITY);
    for m in mols {
        for a in &m.atoms {
            lo.0 = lo.0.min(a.pos.x);
            lo.1 = lo.1.min(a.pos.y);
            hi.0 = hi.0.max(a.pos.x);
            hi.1 = hi.1.max(a.pos.y);
        }
    }
    if !lo.0.is_finite() {
        return String::new();
    }
    let pad = 30.0;
    let w = (hi.0 - lo.0) * s + 2.0 * pad;
    let h = (hi.1 - lo.1) * s + 2.0 * pad;
    let tx = |x: f64| (x - lo.0) * s + pad;
    let ty = |y: f64| (hi.1 - y) * s + pad;
    let mut o = String::new();
    o.push_str(&format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{w:.0}\" height=\"{h:.0}\" viewBox=\"0 0 {w:.0} {h:.0}\">\n<rect width=\"100%\" height=\"100%\" fill=\"white\"/>\n"
    ));
    let black = egui::Color32::from_rgb(30, 30, 30);
    for m in mols {
        let rings = find_rings(m);
        let labelled: Vec<bool> = (0..m.atoms.len())
            .map(|i| {
                let a = &m.atoms[i];
                a.z != 6 || a.charge != 0 || a.label.is_some() || m.degree(i) == 0
            })
            .collect();
        let pos: Vec<(f64, f64)> = m.atoms.iter().map(|a| (tx(a.pos.x), ty(a.pos.y))).collect();
        for (bi, b) in m.bonds.iter().enumerate() {
            let (mut x1, mut y1) = pos[b.a];
            let (mut x2, mut y2) = pos[b.b];
            let (dx, dy) = (x2 - x1, y2 - y1);
            let len = (dx * dx + dy * dy).sqrt().max(1e-6);
            let (ux, uy) = (dx / len, dy / len);
            let r = fs * 0.75;
            if labelled[b.a] {
                x1 += ux * r;
                y1 += uy * r;
            }
            if labelled[b.b] {
                x2 -= ux * r;
                y2 -= uy * r;
            }
            let (nx, ny) = (-uy, ux);
            let col = hex(black);
            let line = |o: &mut String, ax: f64, ay: f64, bx: f64, by: f64, dash: bool| {
                o.push_str(&format!(
                    "<line x1=\"{ax:.1}\" y1=\"{ay:.1}\" x2=\"{bx:.1}\" y2=\"{by:.1}\" stroke=\"{col}\" stroke-width=\"1.8\" stroke-linecap=\"round\"{}/>\n",
                    if dash { " stroke-dasharray=\"4 3\"" } else { "" }
                ));
            };
            // côté intérieur
            let ring_side = rings.bond_cycle[bi].map(|ci| {
                let cyc = &rings.cycles[ci];
                let (mut cx, mut cy) = (0.0, 0.0);
                for &a in cyc {
                    cx += pos[a].0;
                    cy += pos[a].1;
                }
                cx /= cyc.len() as f64;
                cy /= cyc.len() as f64;
                let mx = (pos[b.a].0 + pos[b.b].0) / 2.0;
                let my = (pos[b.a].1 + pos[b.b].1) / 2.0;
                if nx * (cx - mx) + ny * (cy - my) >= 0.0 {
                    1.0
                } else {
                    -1.0
                }
            });
            let off = 4.5;
            match (b.order, b.stereo) {
                (_, BondStereo::Up) => {
                    o.push_str(&format!(
                        "<polygon points=\"{x1:.1},{y1:.1} {:.1},{:.1} {:.1},{:.1}\" fill=\"{col}\"/>\n",
                        x2 + nx * 4.0,
                        y2 + ny * 4.0,
                        x2 - nx * 4.0,
                        y2 - ny * 4.0
                    ));
                }
                (_, BondStereo::Down) => {
                    for k in 1..=6 {
                        let t = k as f64 / 6.0;
                        let (cx, cy) = (x1 + (x2 - x1) * t, y1 + (y2 - y1) * t);
                        line(&mut o, cx - nx * 4.0 * t, cy - ny * 4.0 * t, cx + nx * 4.0 * t, cy + ny * 4.0 * t, false);
                    }
                }
                (BondOrder::Single, _) | (_, BondStereo::Either) => line(&mut o, x1, y1, x2, y2, false),
                (BondOrder::Double, _) => match ring_side.or_else(|| {
                    if m.degree(b.a) == 1 || m.degree(b.b) == 1 {
                        None
                    } else {
                        Some(1.0)
                    }
                }) {
                    Some(sd) => {
                        line(&mut o, x1, y1, x2, y2, false);
                        let sh = 0.1;
                        line(
                            &mut o,
                            x1 + nx * off * sd + (x2 - x1) * sh,
                            y1 + ny * off * sd + (y2 - y1) * sh,
                            x2 + nx * off * sd - (x2 - x1) * sh,
                            y2 + ny * off * sd - (y2 - y1) * sh,
                            false,
                        );
                    }
                    None => {
                        line(&mut o, x1 + nx * off / 2.0, y1 + ny * off / 2.0, x2 + nx * off / 2.0, y2 + ny * off / 2.0, false);
                        line(&mut o, x1 - nx * off / 2.0, y1 - ny * off / 2.0, x2 - nx * off / 2.0, y2 - ny * off / 2.0, false);
                    }
                },
                (BondOrder::Triple, _) => {
                    line(&mut o, x1, y1, x2, y2, false);
                    line(&mut o, x1 + nx * off, y1 + ny * off, x2 + nx * off, y2 + ny * off, false);
                    line(&mut o, x1 - nx * off, y1 - ny * off, x2 - nx * off, y2 - ny * off, false);
                }
                (BondOrder::Aromatic, _) => {
                    line(&mut o, x1, y1, x2, y2, false);
                    let sd = ring_side.unwrap_or(1.0);
                    line(&mut o, x1 + nx * off * sd, y1 + ny * off * sd, x2 + nx * off * sd, y2 + ny * off * sd, true);
                }
            }
        }
        for (i, a) in m.atoms.iter().enumerate() {
            if !labelled[i] {
                continue;
            }
            let (x, y) = pos[i];
            let col = hex(atom_color(a.z, false, black));
            let sym = a.label.clone().unwrap_or_else(|| if a.z == 0 { "R".into() } else { a.symbol().to_string() });
            let h = if a.z == 1 { 0 } else { m.implicit_h(i) as u32 };
            let mut dir = (0.0f64, 0.0f64);
            for n in m.neighbors(i) {
                let d = (m.atoms[n].pos.x - a.pos.x, m.atoms[n].pos.y - a.pos.y);
                let l = (d.0 * d.0 + d.1 * d.1).sqrt().max(1e-9);
                dir.0 += d.0 / l;
            }
            let h_left = h > 0 && dir.0 > 0.35;
            let sw = fs * 0.62 * sym.chars().count() as f64;
            o.push_str(&format!(
                "<text x=\"{x:.1}\" y=\"{y:.1}\" text-anchor=\"middle\" dominant-baseline=\"central\" font-family=\"Helvetica, Arial, sans-serif\" font-size=\"{fs}\" fill=\"{col}\">{}</text>\n",
                esc(&sym)
            ));
            if h > 0 {
                let hs = if h > 1 { format!("H<tspan baseline-shift=\"sub\" font-size=\"{:.0}\">{h}</tspan>", fs * 0.7) } else { "H".to_string() };
                let (hx, anchor) = if h_left { (x - sw / 2.0, "end") } else { (x + sw / 2.0, "start") };
                o.push_str(&format!(
                    "<text x=\"{hx:.1}\" y=\"{y:.1}\" text-anchor=\"{anchor}\" dominant-baseline=\"central\" font-family=\"Helvetica, Arial, sans-serif\" font-size=\"{fs}\" fill=\"{col}\">{hs}</text>\n"
                ));
            }
            if a.charge != 0 {
                let mag = a.charge.unsigned_abs();
                let t = format!("{}{}", if mag > 1 { mag.to_string() } else { String::new() }, if a.charge > 0 { "+" } else { "−" });
                o.push_str(&format!(
                    "<text x=\"{:.1}\" y=\"{:.1}\" font-family=\"Helvetica, Arial, sans-serif\" font-size=\"{:.0}\" fill=\"{col}\">{t}</text>\n",
                    x + sw / 2.0 + 1.0,
                    y - fs * 0.45,
                    fs * 0.7
                ));
            }
        }
    }
    o.push_str("</svg>\n");
    o
}

// ------------------------------------------------------------------ application

impl StructuraApp {
    /// Molécules à exporter : sélection (sous-molécules) sinon molécule active.
    fn export_set(&self) -> Vec<Molecule> {
        let mut out = Vec::new();
        if !self.sel.is_empty() {
            let mut by: std::collections::BTreeMap<u64, Vec<usize>> = Default::default();
            for (p, a) in &self.sel {
                by.entry(*p).or_default().push(*a);
            }
            for (pid, mut atoms) in by {
                atoms.sort_unstable();
                if let Some(p) = self.doc.piece(pid) {
                    let mut m = p.molecule.submolecule(&atoms);
                    m.name = p.display_name();
                    out.push(m);
                }
            }
        } else if let Some(p) = self.active_piece() {
            let mut m = p.molecule.clone();
            if m.name.is_empty() {
                m.name = p.display_name();
            }
            out.push(m);
        }
        out
    }

    pub fn export_selection(&mut self, fmt: &str) {
        let mols = self.export_set();
        if mols.is_empty() {
            self.toast(ToastKind::Warn, crate::i18n::tr("Rien à exporter : le canevas est vide."));
            return;
        }
        let (text, ext, filter) = match fmt {
            "mol" => {
                let t = mols.iter().map(molfile_of).collect::<Vec<_>>().join("$$$$\n");
                (t, "mol", "MOL")
            }
            "mrv" => (mrv_of(&mols), "mrv", "Marvin MRV"),
            "smi" => (
                mols.iter()
                    .map(|m| format!("{}\t{}", smiles_of(m), m.name))
                    .collect::<Vec<_>>()
                    .join("\n")
                    + "\n",
                "smi",
                "SMILES",
            ),
            _ => (svg_of(&mols), "svg", "SVG"),
        };
        if text.trim().is_empty() || (ext == "smi" && text.trim().starts_with('\t')) {
            self.toast(ToastKind::Warn, crate::i18n::trn("L'export {f} n'est pas encore disponible.", &[("f", filter.to_string())]));
            return;
        }
        let name = mols[0].name.clone();
        let fname = if name.is_empty() { format!("molecule.{ext}") } else { format!("{}.{ext}", name.replace(' ', "_")) };
        if let Some(path) = rfd::FileDialog::new().set_file_name(&fname).add_filter(filter, &[ext]).save_file() {
            match std::fs::write(&path, text) {
                Ok(()) => self.toast(ToastKind::Ok, crate::i18n::trn("Exporté : {p}", &[("p", path.display().to_string())])),
                Err(e) => self.toast(ToastKind::Err, crate::i18n::trn("Écriture impossible : {e}", &[("e", e.to_string())])),
            }
        }
    }

    pub fn open_file_dialog(&mut self) {
        let picked = rfd::FileDialog::new()
            .add_filter(crate::i18n::tr("Tous les formats"), &["structura", "mrv", "mol", "sdf", "smi", "smiles", "sp", "ant", "sbml", "xml"])
            .add_filter(crate::i18n::tr("Structures (MRV, MOL, SDF, SMILES)"), &["mrv", "mol", "sdf", "smi", "smiles"])
            .add_filter(crate::i18n::tr("Projet Structura"), &["structura"])
            .add_filter(crate::i18n::tr("Script Structura-Pipe"), &["sp"])
            .add_filter(crate::i18n::tr("Réseau (Antimony, SBML)"), &["ant", "sbml", "xml"])
            .pick_files();
        if let Some(paths) = picked {
            for p in paths {
                self.open_path(&p);
            }
        }
    }

    pub fn open_path(&mut self, path: &Path) {
        let ext = path.extension().and_then(|e| e.to_str()).unwrap_or("").to_lowercase();
        let stem = path.file_stem().and_then(|s| s.to_str()).unwrap_or("").to_string();
        let text = match std::fs::read_to_string(path) {
            Ok(t) => t,
            Err(e) => {
                self.toast(ToastKind::Err, crate::i18n::trn("Lecture impossible de {p} : {e}", &[("p", path.display().to_string()), ("e", e.to_string())]));
                return;
            }
        };
        self.open_text(&ext, &stem, &text);
    }

    pub fn open_text(&mut self, ext: &str, stem: &str, text: &str) {
        match ext {
            "structura" => match serde_json::from_str::<Project>(text) {
                Ok(p) => {
                    self.doc = p.doc;
                    self.hist.clear();
                    self.sel.clear();
                    self.eq.saved = p.equations;
                    if !p.script.is_empty() {
                        self.console.src = p.script;
                    }
                    self.active = self.doc.pieces.first().map(|p| p.id);
                    self.fit_request = true;
                    self.toast(ToastKind::Ok, crate::i18n::tr("Projet ouvert."));
                }
                Err(e) => self.toast(ToastKind::Err, crate::i18n::trn("Projet illisible : {e}", &[("e", e.to_string())])),
            },
            "sp" => {
                self.console.src = text.to_string();
                self.show_bottom = true;
                self.bottom_tab = BottomTab::Script;
                self.toast(ToastKind::Ok, crate::i18n::trn("Script « {s} » chargé (Ctrl/Cmd+Entrée pour l'exécuter).", &[("s", stem.to_string())]));
            }
            "ant" | "sbml" => self.load_network_text(ext, text),
            "xml" if text.contains("<sbml") => self.load_network_text("sbml", text),
            _ => self.import_and_add(text, stem),
        }
    }

    /// Analyse un texte et ajoute les molécules (avec messages en français).
    pub fn import_and_add(&mut self, text: &str, default_name: &str) {
        match import_text(text) {
            Ok(mut mols) => {
                for m in &mut mols {
                    if m.name.is_empty() && !default_name.is_empty() {
                        m.name = default_name.to_string();
                    }
                }
                let n = mols.len();
                self.add_molecules(mols);
                self.toast(ToastKind::Ok, crate::i18n::trn("{n} molécule(s) importée(s).", &[("n", n.to_string())]));
            }
            Err(e) => self.toast(ToastKind::Err, crate::i18n::trn("Import impossible : {e}", &[("e", e.to_string())])),
        }
    }

    pub fn handle_dropped(&mut self, ctx: &egui::Context) {
        let hovering = ctx.input(|i| !i.raw.hovered_files.is_empty());
        if hovering {
            let painter = ctx.layer_painter(egui::LayerId::new(egui::Order::Foreground, egui::Id::unique("drop_overlay")));
            let r = ctx.content_rect();
            let c = crate::theme::colors(self.dark());
            painter.rect_filled(r, 0.0, c.accent.gamma_multiply(0.18));
            painter.text(
                r.center(),
                egui::Align2::CENTER_CENTER,
                crate::i18n::tr("Déposez le fichier pour l'importer"),
                egui::FontId::proportional(26.0),
                c.accent,
            );
        }
        let files = ctx.input(|i| i.raw.dropped_files.clone());
        for f in files {
            let path = f.path().to_path_buf();
            self.open_path(&path);
        }
    }

    pub fn handle_paste_events(&mut self, ctx: &egui::Context) {
        let pasted: Vec<String> = ctx.input(|i| {
            i.events
                .iter()
                .filter_map(|e| if let egui::Event::Paste(s) = e { Some(s.clone()) } else { None })
                .collect()
        });
        if pasted.is_empty() {
            return;
        }
        let typing = ctx.egui_wants_keyboard_input();
        if !self.awaiting_paste && typing {
            return;
        }
        for text in pasted {
            if self.awaiting_paste && self.dialogs.marvin {
                self.dialogs.marvin_text = text;
            } else {
                self.import_and_add(&text, "");
            }
        }
        self.awaiting_paste = false;
    }

    pub fn save_project(&mut self) {
        let proj = Project { doc: self.doc.clone(), equations: self.eq.saved.clone(), script: self.console.src.clone() };
        let json = match serde_json::to_string_pretty(&proj) {
            Ok(j) => j,
            Err(e) => {
                self.toast(ToastKind::Err, crate::i18n::trn("Sérialisation impossible : {e}", &[("e", e.to_string())]));
                return;
            }
        };
        if let Some(path) = rfd::FileDialog::new().set_file_name("projet.structura").add_filter(crate::i18n::tr("Projet Structura"), &["structura"]).save_file() {
            match std::fs::write(&path, json) {
                Ok(()) => self.toast(ToastKind::Ok, crate::i18n::trn("Projet enregistré : {p}", &[("p", path.display().to_string())])),
                Err(e) => self.toast(ToastKind::Err, crate::i18n::trn("Écriture impossible : {e}", &[("e", e.to_string())])),
            }
        }
    }
}

#[allow(dead_code)]
fn _doc_type(_: &Doc) {}
