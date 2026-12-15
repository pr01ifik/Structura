//! Dessin d'une molécule en formule topologique (style Marvin JS / ChemDraw).

use egui::epaint::PathStroke;
use egui::{Align2, Color32, FontId, Painter, Pos2, Rect, Shape, Stroke, Vec2 as V};
use std::collections::HashSet;
use structura_core::{BondOrder, BondStereo, Molecule, Vec2};

use crate::rich;

/// Transformation monde (Y vers le haut) -> écran (Y vers le bas).
#[derive(Clone, Copy, Debug)]
pub struct Xf {
    /// Point écran correspondant à `center`.
    pub origin: Pos2,
    pub center: Vec2,
    /// Pixels par unité de longueur monde.
    pub scale: f32,
}

impl Xf {
    pub fn to_screen(&self, w: Vec2) -> Pos2 {
        Pos2::new(
            self.origin.x + ((w.x - self.center.x) as f32) * self.scale,
            self.origin.y - ((w.y - self.center.y) as f32) * self.scale,
        )
    }
    pub fn to_world(&self, p: Pos2) -> Vec2 {
        Vec2::new(
            self.center.x + ((p.x - self.origin.x) / self.scale) as f64,
            self.center.y - ((p.y - self.origin.y) / self.scale) as f64,
        )
    }
    /// Transformation qui centre la boîte `lo..hi` dans `rect` (avec marge).
    pub fn fit(rect: Rect, lo: Vec2, hi: Vec2, pad: f32, max_scale: f32) -> Xf {
        let w = ((hi.x - lo.x) as f32).max(0.5);
        let h = ((hi.y - lo.y) as f32).max(0.5);
        let sx = (rect.width() - 2.0 * pad).max(4.0) / w;
        let sy = (rect.height() - 2.0 * pad).max(4.0) / h;
        Xf {
            origin: rect.center(),
            center: Vec2::new((lo.x + hi.x) / 2.0, (lo.y + hi.y) / 2.0),
            scale: sx.min(sy).min(max_scale),
        }
    }
    pub fn bond_px(&self) -> f32 {
        self.scale * 1.5
    }
}

#[derive(Clone)]
pub struct RenderOpts {
    pub show_h: bool,
    pub numbers: bool,
    pub aromatic_circle: bool,
    pub dark: bool,
    pub bond_color: Color32,
}

impl Default for RenderOpts {
    fn default() -> Self {
        Self { show_h: false, numbers: false, aromatic_circle: true, dark: true, bond_color: Color32::from_rgb(214, 222, 238) }
    }
}

#[derive(Default)]
pub struct Hl<'a> {
    pub hover_atom: Option<usize>,
    pub hover_bond: Option<usize>,
    pub sel: Option<&'a HashSet<usize>>,
    pub group: &'a [usize],
    pub charges: Option<&'a [f64]>,
    pub alpha: f32,
    pub accent: Color32,
    pub accent2: Color32,
}

// ---------------------------------------------------------------- anneaux

pub struct Rings {
    /// Cycles ordonnés (atomes).
    pub cycles: Vec<Vec<usize>>,
    /// Pour chaque liaison : index du plus petit cycle qui la contient.
    pub bond_cycle: Vec<Option<usize>>,
}

fn shortest_cycle(m: &Molecule, adj: &[Vec<(usize, usize)>], bi: usize) -> Option<Vec<usize>> {
    let b = &m.bonds[bi];
    let (s, t) = (b.a, b.b);
    let mut prev: Vec<Option<usize>> = vec![None; m.atoms.len()];
    let mut seen = vec![false; m.atoms.len()];
    let mut q = std::collections::VecDeque::new();
    q.push_back((s, 0usize));
    seen[s] = true;
    while let Some((x, d)) = q.pop_front() {
        if d > 7 {
            continue;
        }
        for &(y, bj) in &adj[x] {
            if bj == bi || seen[y] {
                continue;
            }
            seen[y] = true;
            prev[y] = Some(x);
            if y == t {
                let mut path = vec![t];
                let mut cur = t;
                while let Some(p) = prev[cur] {
                    path.push(p);
                    cur = p;
                }
                path.reverse();
                return Some(path);
            }
            q.push_back((y, d + 1));
        }
    }
    None
}

pub fn find_rings(m: &Molecule) -> Rings {
    let mut adj: Vec<Vec<(usize, usize)>> = vec![vec![]; m.atoms.len()];
    for (i, b) in m.bonds.iter().enumerate() {
        if b.a < adj.len() && b.b < adj.len() {
            adj[b.a].push((b.b, i));
            adj[b.b].push((b.a, i));
        }
    }
    let mut cycles: Vec<Vec<usize>> = Vec::new();
    let mut keys: Vec<Vec<usize>> = Vec::new();
    let mut bond_cycle = vec![None; m.bonds.len()];
    for bi in 0..m.bonds.len() {
        if let Some(c) = shortest_cycle(m, &adj, bi) {
            let mut k = c.clone();
            k.sort_unstable();
            let idx = match keys.iter().position(|x| *x == k) {
                Some(i) => i,
                None => {
                    keys.push(k);
                    cycles.push(c);
                    cycles.len() - 1
                }
            };
            bond_cycle[bi] = Some(idx);
        }
    }
    Rings { cycles, bond_cycle }
}

// ---------------------------------------------------------------- couleurs

pub fn atom_color(z: u8, dark: bool, bond: Color32) -> Color32 {
    if z == 6 {
        return bond;
    }
    let c = structura_core::element(z).cpk;
    let col = Color32::from_rgb(c[0], c[1], c[2]);
    let l = crate::theme::luminance(col);
    if dark {
        if l < 0.42 {
            crate::theme::lighten(col, (0.42 - l) * 1.6)
        } else {
            col
        }
    } else if l > 0.5 {
        crate::theme::darken(col, ((l - 0.5) * 1.4 + 0.25).min(0.8))
    } else {
        col
    }
}

fn exit_t(r: Rect, p: Pos2, d: V) -> f32 {
    let mut t = f32::INFINITY;
    if d.x > 1e-6 {
        t = t.min((r.max.x - p.x) / d.x);
    } else if d.x < -1e-6 {
        t = t.min((r.min.x - p.x) / d.x);
    }
    if d.y > 1e-6 {
        t = t.min((r.max.y - p.y) / d.y);
    } else if d.y < -1e-6 {
        t = t.min((r.min.y - p.y) / d.y);
    }
    if t.is_finite() {
        t.max(0.0)
    } else {
        0.0
    }
}

fn seg(painter: &Painter, a: Pos2, b: Pos2, ca: Color32, cb: Color32, w: f32) {
    if ca == cb {
        painter.line_segment([a, b], Stroke::new(w, ca));
    } else {
        let m = a + (b - a) * 0.5;
        painter.line_segment([a, m], Stroke::new(w, ca));
        painter.line_segment([m, b], Stroke::new(w, cb));
    }
}

struct Label {
    rect: Rect,
}

/// Le label doit-il être affiché pour l'atome `i` ?
fn needs_label(m: &Molecule, i: usize, opts: &RenderOpts) -> bool {
    let a = &m.atoms[i];
    if a.z != 6 || a.label.is_some() || a.charge != 0 || a.isotope.is_some() || a.radical > 0 {
        return true;
    }
    m.degree(i) == 0 || opts.show_h
}

// ---------------------------------------------------------------- dessin

pub fn draw_molecule(painter: &Painter, xf: &Xf, m: &Molecule, opts: &RenderOpts, hl: &Hl) {
    let n = m.atoms.len();
    if n == 0 {
        return;
    }
    let bl = xf.bond_px();
    let lw = (bl * 0.04).clamp(1.2, 3.2);
    let font = (bl * 0.36).clamp(8.0, 26.0);
    let pos: Vec<Pos2> = m.atoms.iter().map(|a| xf.to_screen(a.pos)).collect();
    let alpha = if hl.alpha > 0.0 { hl.alpha } else { 1.0 };
    let fade = |c: Color32| c.gamma_multiply(alpha);
    let rings = find_rings(m);

    // --- partial charges halos
    if let Some(q) = hl.charges {
        for (i, p) in pos.iter().enumerate() {
            let v = q.get(i).copied().unwrap_or(0.0) as f32;
            let t = (v.abs() / 0.35).clamp(0.0, 1.0);
            if t > 0.03 {
                let col = if v > 0.0 { Color32::from_rgb(70, 130, 255) } else { Color32::from_rgb(255, 80, 80) };
                painter.circle_filled(*p, bl * 0.36, col.gamma_multiply(0.15 + 0.55 * t));
            }
        }
    }

    // --- highlights (groupe)
    if !hl.group.is_empty() {
        let gs: HashSet<usize> = hl.group.iter().copied().collect();
        for b in &m.bonds {
            if gs.contains(&b.a) && gs.contains(&b.b) {
                painter.line_segment([pos[b.a], pos[b.b]], Stroke::new(bl * 0.3, hl.accent2.gamma_multiply(0.35)));
            }
        }
        for &a in hl.group {
            if a < n {
                painter.circle_filled(pos[a], bl * 0.2, hl.accent2.gamma_multiply(0.45));
            }
        }
    }
    if let Some(bi) = hl.hover_bond {
        if let Some(b) = m.bonds.get(bi) {
            painter.line_segment([pos[b.a], pos[b.b]], Stroke::new(bl * 0.22, hl.accent.gamma_multiply(0.35)));
        }
    }

    // --- labels
    let mut labels: Vec<Option<Label>> = Vec::with_capacity(n);
    let mut galleys = Vec::with_capacity(n);
    for i in 0..n {
        let at = &m.atoms[i];
        if !needs_label(m, i, opts) {
            labels.push(None);
            galleys.push(None);
            continue;
        }
        let col = fade(atom_color(at.z, opts.dark, opts.bond_color));
        // direction moyenne des voisins -> H à gauche si les liaisons partent vers la droite
        let mut dir = Vec2::default();
        for nb in m.neighbors(i) {
            let d = m.atoms[nb].pos.sub(at.pos);
            let l = d.len().max(1e-9);
            dir = dir.add(d.scale(1.0 / l));
        }
        let h = if at.z == 1 { 0 } else { m.implicit_h(i) as u32 };
        let h_left = h > 0 && dir.x > 0.35;
        let (sym, job) = if let Some(l) = &at.label {
            (l.clone(), rich::atom_label_job(l, 0, at.charge as i32, false, font, col))
        } else {
            let mut sym = at.symbol().to_string();
            if at.z == 0 {
                sym = "R".into();
            }
            if let Some(iso) = at.isotope {
                sym = format!("{iso}{sym}");
            }
            (sym.clone(), rich::atom_label_job(&sym, h, at.charge as i32, h_left, font, col))
        };
        let g = painter.layout_job(job);
        let sym_w = painter
            .layout_no_wrap(sym.clone(), FontId::proportional(font), col)
            .size()
            .x;
        // aligner le symbole principal sur l'atome
        let x0 = if h_left {
            let hw = painter.layout_no_wrap("H".into(), FontId::proportional(font), col).size().x
                + if h > 1 {
                    painter.layout_no_wrap(h.to_string(), FontId::proportional(font * 0.68), col).size().x
                } else {
                    0.0
                };
            pos[i].x - hw - sym_w / 2.0
        } else {
            pos[i].x - sym_w / 2.0
        };
        let top_left = Pos2::new(x0, pos[i].y - g.size().y / 2.0);
        let rect = Rect::from_min_size(top_left, g.size()).expand2(V::new(2.0, 0.0));
        labels.push(Some(Label { rect }));
        galleys.push(Some((g, top_left)));
    }

    // --- cercles aromatiques
    let mut circled: HashSet<usize> = HashSet::new();
    if opts.aromatic_circle {
        for (ci, cyc) in rings.cycles.iter().enumerate() {
            if cyc.len() >= 5 && cyc.len() <= 7 && ring_bonds(m, cyc).iter().all(|b| b.map(|b| m.bonds[b].order == BondOrder::Aromatic).unwrap_or(false)) {
                let mut c = Pos2::ZERO;
                for &a in cyc {
                    c += pos[a].to_vec2();
                }
                let c = Pos2::new(c.x / cyc.len() as f32, c.y / cyc.len() as f32);
                let r = pos[cyc[0]].distance(c);
                painter.add(Shape::circle_stroke(c, r * 0.58, Stroke::new(lw * 0.8, fade(opts.bond_color))));
                circled.insert(ci);
            }
        }
    }

    // --- liaisons
    for (bi, b) in m.bonds.iter().enumerate() {
        if b.a >= n || b.b >= n {
            continue;
        }
        let (pa, pb) = (pos[b.a], pos[b.b]);
        let d = pb - pa;
        let len = d.length();
        if len < 1.0 {
            continue;
        }
        let u = d / len;
        let nrm = V::new(-u.y, u.x);
        let ta = labels[b.a].as_ref().map(|l| exit_t(l.rect.expand(2.0), pa, d)).unwrap_or(0.0);
        let tb = labels[b.b].as_ref().map(|l| exit_t(l.rect.expand(2.0), pb, -d)).unwrap_or(0.0);
        if ta + tb >= 0.95 {
            continue;
        }
        let a1 = pa + d * ta;
        let b1 = pb - d * tb;
        let ca = fade(atom_color(m.atoms[b.a].z, opts.dark, opts.bond_color));
        let cb = fade(atom_color(m.atoms[b.b].z, opts.dark, opts.bond_color));
        let off = bl * 0.115;
        let mid = pa + d * 0.5;

        // côté intérieur pour double / aromatique
        let ring_idx = rings.bond_cycle[bi];
        let ring_side = ring_idx.map(|ci| {
            let cyc = &rings.cycles[ci];
            let mut c = Pos2::ZERO;
            for &a in cyc {
                c += pos[a].to_vec2();
            }
            let c = Pos2::new(c.x / cyc.len() as f32, c.y / cyc.len() as f32);
            if nrm.dot(c - mid) >= 0.0 {
                1.0f32
            } else {
                -1.0
            }
        });
        let nb_side = || -> f32 {
            let mut s = 0.0f32;
            for end in [b.a, b.b] {
                for nb in m.neighbors(end) {
                    if nb != b.a && nb != b.b {
                        s += nrm.dot(pos[nb] - mid).signum();
                    }
                }
            }
            s.signum()
        };

        match (b.order, b.stereo) {
            (_, BondStereo::Up) => {
                let w = bl * 0.085;
                let poly = vec![a1, b1 + nrm * w, b1 - nrm * w];
                painter.add(Shape::convex_polygon(poly, fade(opts.bond_color), PathStroke::NONE));
            }
            (_, BondStereo::Down) => {
                let steps = 7;
                for k in 1..=steps {
                    let t = k as f32 / steps as f32;
                    let c = a1 + (b1 - a1) * t;
                    let w = bl * 0.085 * t + 0.5;
                    painter.line_segment([c - nrm * w, c + nrm * w], Stroke::new(lw * 0.8, fade(opts.bond_color)));
                }
            }
            (_, BondStereo::Either) => {
                let steps = 8;
                let mut pts = Vec::new();
                for k in 0..=steps {
                    let t = k as f32 / steps as f32;
                    let c = a1 + (b1 - a1) * t;
                    let s = if k % 2 == 0 { 1.0 } else { -1.0 };
                    pts.push(c + nrm * (bl * 0.05 * s));
                }
                painter.add(Shape::line(pts, Stroke::new(lw, fade(opts.bond_color))));
            }
            (BondOrder::Single, _) => seg(painter, a1, b1, ca, cb, lw),
            (BondOrder::Double, _) => {
                let side = ring_side.or_else(|| {
                    let ends_terminal = m.degree(b.a) == 1 || m.degree(b.b) == 1;
                    let s = nb_side();
                    if ends_terminal || s == 0.0 {
                        None
                    } else {
                        Some(s)
                    }
                });
                match side {
                    Some(s) => {
                        seg(painter, a1, b1, ca, cb, lw);
                        let shrink = if ring_side.is_some() { (b1 - a1) * 0.1 } else { V::ZERO };
                        let o = nrm * (off * s);
                        seg(painter, a1 + o + shrink, b1 + o - shrink, ca, cb, lw);
                    }
                    None => {
                        let o = nrm * (off * 0.5);
                        seg(painter, a1 + o, b1 + o, ca, cb, lw);
                        seg(painter, a1 - o, b1 - o, ca, cb, lw);
                    }
                }
            }
            (BondOrder::Triple, _) => {
                let o = nrm * off;
                seg(painter, a1, b1, ca, cb, lw);
                seg(painter, a1 + o, b1 + o, ca, cb, lw);
                seg(painter, a1 - o, b1 - o, ca, cb, lw);
            }
            (BondOrder::Aromatic, _) => {
                seg(painter, a1, b1, ca, cb, lw);
                if ring_idx.map(|c| circled.contains(&c)).unwrap_or(false) {
                    // cercle déjà dessiné
                } else if let (Some(s), Some(ci)) = (ring_side, ring_idx) {
                    // Kékulé : double sur une liaison sur deux du cycle
                    let cyc = &rings.cycles[ci];
                    let k = cyc.iter().position(|&x| x == b.a);
                    let k2 = cyc.iter().position(|&x| x == b.b);
                    let double = match (k, k2) {
                        (Some(i), Some(j)) => {
                            let lo = if (i + 1) % cyc.len() == j { i } else { j };
                            lo % 2 == 0
                        }
                        _ => false,
                    };
                    if double {
                        let shrink = (b1 - a1) * 0.1;
                        let o = nrm * (off * s);
                        seg(painter, a1 + o + shrink, b1 + o - shrink, ca, cb, lw);
                    }
                } else {
                    let o = nrm * off;
                    painter.add(Shape::dashed_line(&[a1 + o, b1 + o], Stroke::new(lw, fade(opts.bond_color)), 4.0, 3.0));
                }
            }
        }
    }

    // --- sélection / survol d'atomes
    for (i, p) in pos.iter().enumerate() {
        if hl.sel.map(|s| s.contains(&i)).unwrap_or(false) {
            painter.circle_filled(*p, bl * 0.2, hl.accent.gamma_multiply(0.28));
            painter.circle_stroke(*p, bl * 0.2, Stroke::new(1.5, hl.accent));
        }
        if hl.hover_atom == Some(i) {
            painter.circle_filled(*p, bl * 0.22, hl.accent.gamma_multiply(0.3));
            painter.circle_stroke(*p, bl * 0.22, Stroke::new(1.5, hl.accent));
        }
    }

    // --- labels (par-dessus les liaisons)
    for (i, g) in galleys.iter().enumerate() {
        if let Some((g, tl)) = g {
            painter.galley(*tl, g.clone(), opts.bond_color);
            let _ = i;
        }
    }

    // --- numéros
    if opts.numbers {
        for (i, p) in pos.iter().enumerate() {
            painter.text(
                *p + V::new(bl * 0.16, -bl * 0.2),
                Align2::LEFT_BOTTOM,
                (i + 1).to_string(),
                FontId::proportional((font * 0.62).max(8.0)),
                hl.accent2.gamma_multiply(0.95),
            );
        }
    }
}

fn ring_bonds(m: &Molecule, cyc: &[usize]) -> Vec<Option<usize>> {
    (0..cyc.len()).map(|i| m.bond_between(cyc[i], cyc[(i + 1) % cyc.len()])).collect()
}

// ---------------------------------------------------------------- hit-testing

pub fn hit_atom(m: &Molecule, xf: &Xf, p: Pos2, radius: f32) -> Option<usize> {
    let mut best: Option<(usize, f32)> = None;
    for (i, a) in m.atoms.iter().enumerate() {
        let d = xf.to_screen(a.pos).distance(p);
        if d <= radius && best.map(|b| d < b.1).unwrap_or(true) {
            best = Some((i, d));
        }
    }
    best.map(|b| b.0)
}

pub fn hit_bond(m: &Molecule, xf: &Xf, p: Pos2, radius: f32) -> Option<usize> {
    let mut best: Option<(usize, f32)> = None;
    for (i, b) in m.bonds.iter().enumerate() {
        if b.a >= m.atoms.len() || b.b >= m.atoms.len() {
            continue;
        }
        let a = xf.to_screen(m.atoms[b.a].pos);
        let c = xf.to_screen(m.atoms[b.b].pos);
        let d = dist_to_segment(p, a, c);
        if d <= radius && best.map(|x| d < x.1).unwrap_or(true) {
            best = Some((i, d));
        }
    }
    best.map(|b| b.0)
}

pub fn dist_to_segment(p: Pos2, a: Pos2, b: Pos2) -> f32 {
    let ab = b - a;
    let l2 = ab.length_sq();
    if l2 < 1e-6 {
        return p.distance(a);
    }
    let t = ((p - a).dot(ab) / l2).clamp(0.0, 1.0);
    p.distance(a + ab * t)
}

/// Miniature d'une molécule dans `rect`.
pub fn draw_thumbnail(painter: &Painter, rect: Rect, m: &Molecule, dark: bool, bond: Color32) {
    if m.atoms.is_empty() {
        return;
    }
    let (lo, hi) = m.bounds();
    let xf = Xf::fit(rect, lo, hi, 6.0, 26.0);
    let opts = RenderOpts { dark, bond_color: bond, ..Default::default() };
    let painter = painter.with_clip_rect(rect);
    draw_molecule(&painter, &xf, m, &opts, &Hl::default());
}

/// Marque posée sur une liaison (ou entre deux atomes) d'une miniature.
pub struct BondMark {
    pub a: usize,
    pub b: usize,
    pub color: Color32,
    pub dashed: bool,
}

/// Miniature avec liaisons surlignées et atomes cerclés (lecture des réactions).
pub fn draw_marked_thumbnail(painter: &Painter, rect: Rect, m: &Molecule, dark: bool, bond: Color32, marks: &[BondMark], rings: &[(usize, Color32)]) {
    if m.atoms.is_empty() {
        return;
    }
    let (lo, hi) = m.bounds();
    let xf = Xf::fit(rect, lo, hi, 8.0, 30.0);
    let painter = painter.with_clip_rect(rect.expand(2.0));
    let opts = RenderOpts { dark, bond_color: bond, ..Default::default() };
    draw_molecule(&painter, &xf, m, &opts, &Hl::default());
    for mk in marks {
        let (Some(a), Some(b)) = (m.atoms.get(mk.a), m.atoms.get(mk.b)) else { continue };
        let (pa, pb) = (xf.to_screen(a.pos), xf.to_screen(b.pos));
        let st = Stroke::new(3.2, mk.color);
        if mk.dashed {
            painter.add(Shape::dashed_line(&[pa, pb], st, 5.0, 3.0));
        } else {
            painter.line_segment([pa, pb], st);
        }
    }
    for (i, col) in rings {
        if let Some(a) = m.atoms.get(*i) {
            painter.circle_stroke(xf.to_screen(a.pos), 8.0, Stroke::new(2.0, *col));
        }
    }
}
