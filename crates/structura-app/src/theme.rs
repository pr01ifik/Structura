//! Thème visuel : sombre (marine/graphite) et clair, couleurs d'accent, petits widgets.

use egui::{Color32, CornerRadius, FontFamily, FontId, Margin, Stroke, TextStyle, Ui};

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Theme {
    Dark,
    Light,
}

#[derive(Clone, Copy)]
pub struct Colors {
    pub bg_canvas: Color32,
    pub bg_panel: Color32,
    pub bg_card: Color32,
    pub bg_input: Color32,
    pub text: Color32,
    pub text_dim: Color32,
    pub bond: Color32,
    pub accent: Color32,
    pub accent2: Color32,
    pub good: Color32,
    pub bad: Color32,
    pub grid: Color32,
    pub border: Color32,
}

pub fn colors(dark: bool) -> Colors {
    if dark {
        Colors {
            bg_canvas: Color32::from_rgb(15, 20, 32),
            bg_panel: Color32::from_rgb(22, 28, 42),
            bg_card: Color32::from_rgb(31, 39, 58),
            bg_input: Color32::from_rgb(12, 16, 26),
            text: Color32::from_rgb(226, 232, 244),
            text_dim: Color32::from_rgb(138, 150, 176),
            bond: Color32::from_rgb(214, 222, 238),
            accent: Color32::from_rgb(34, 211, 197),
            accent2: Color32::from_rgb(251, 146, 60),
            good: Color32::from_rgb(74, 222, 128),
            bad: Color32::from_rgb(248, 113, 113),
            grid: Color32::from_rgba_unmultiplied(120, 140, 190, 28),
            border: Color32::from_rgb(48, 58, 82),
        }
    } else {
        Colors {
            bg_canvas: Color32::from_rgb(247, 249, 252),
            bg_panel: Color32::from_rgb(240, 243, 249),
            bg_card: Color32::from_rgb(255, 255, 255),
            bg_input: Color32::from_rgb(255, 255, 255),
            text: Color32::from_rgb(25, 32, 48),
            text_dim: Color32::from_rgb(100, 112, 134),
            bond: Color32::from_rgb(40, 48, 66),
            accent: Color32::from_rgb(8, 145, 178),
            accent2: Color32::from_rgb(234, 88, 12),
            good: Color32::from_rgb(22, 163, 74),
            bad: Color32::from_rgb(220, 38, 38),
            grid: Color32::from_rgba_unmultiplied(60, 80, 130, 26),
            border: Color32::from_rgb(215, 222, 234),
        }
    }
}

pub fn colors_of(ui: &Ui) -> Colors {
    colors(ui.visuals().dark_mode)
}

/// Échelle d'espacement (px).
pub const S1: f32 = 4.0;
pub const S2: f32 = 8.0;
pub const S3: f32 = 12.0;
pub const S4: f32 = 16.0;

/// Vignettage subtil : dégradés sombres sur les bords.
pub fn vignette(painter: &egui::Painter, rect: egui::Rect, dark: bool) {
    let edge = if dark { Color32::from_black_alpha(70) } else { Color32::from_rgba_unmultiplied(40, 60, 110, 22) };
    let clear = Color32::TRANSPARENT;
    let d = (rect.width().min(rect.height()) * 0.22).clamp(40.0, 160.0);
    let mut mesh = egui::epaint::Mesh::default();
    let mut quad = |a: egui::Pos2, b: egui::Pos2, c2: egui::Pos2, d2: egui::Pos2, ca: Color32, cb: Color32, cc: Color32, cd: Color32| {
        let i = mesh.vertices.len() as u32;
        for (p, col) in [(a, ca), (b, cb), (c2, cc), (d2, cd)] {
            mesh.vertices.push(egui::epaint::Vertex { pos: p, uv: egui::epaint::WHITE_UV, color: col });
        }
        mesh.indices.extend_from_slice(&[i, i + 1, i + 2, i, i + 2, i + 3]);
    };
    let (l, r, t, b) = (rect.left(), rect.right(), rect.top(), rect.bottom());
    let p = |x, y| egui::pos2(x, y);
    quad(p(l, t), p(r, t), p(r, t + d), p(l, t + d), edge, edge, clear, clear);
    quad(p(l, b - d), p(r, b - d), p(r, b), p(l, b), clear, clear, edge, edge);
    quad(p(l, t), p(l + d, t), p(l + d, b), p(l, b), edge, clear, clear, edge);
    quad(p(r - d, t), p(r, t), p(r, b), p(r - d, b), clear, edge, edge, clear);
    painter.add(egui::Shape::mesh(mesh));
}

pub fn apply(ctx: &egui::Context, theme: Theme) {
    let dark = theme == Theme::Dark;
    let c = colors(dark);
    let mut v = if dark { egui::Visuals::dark() } else { egui::Visuals::light() };
    v.panel_fill = c.bg_panel;
    v.window_fill = c.bg_card;
    v.extreme_bg_color = c.bg_input;
    v.faint_bg_color = if dark { Color32::from_rgb(26, 33, 49) } else { Color32::from_rgb(243, 246, 250) };
    v.override_text_color = Some(c.text);
    v.hyperlink_color = c.accent;
    v.window_corner_radius = CornerRadius::same(10);
    v.menu_corner_radius = CornerRadius::same(8);
    v.window_stroke = Stroke::new(1.0, c.border);
    v.window_shadow = egui::epaint::Shadow {
        offset: [0, 8],
        blur: 24,
        spread: 0,
        color: Color32::from_black_alpha(if dark { 110 } else { 40 }),
    };
    v.popup_shadow = v.window_shadow;
    v.selection.bg_fill = c.accent.linear_multiply(0.45);
    v.selection.stroke = Stroke::new(1.0, c.accent);
    let r = CornerRadius::same(8);
    for w in [
        &mut v.widgets.noninteractive,
        &mut v.widgets.inactive,
        &mut v.widgets.hovered,
        &mut v.widgets.active,
        &mut v.widgets.open,
    ] {
        w.corner_radius = r;
    }
    v.widgets.noninteractive.bg_stroke = Stroke::new(1.0, c.border);
    v.widgets.noninteractive.fg_stroke = Stroke::new(1.0, c.text);
    v.widgets.inactive.bg_fill = c.bg_card;
    v.widgets.inactive.weak_bg_fill = if dark { Color32::from_rgb(36, 45, 66) } else { Color32::from_rgb(228, 233, 242) };
    v.widgets.inactive.bg_stroke = Stroke::new(1.0, c.border);
    v.widgets.inactive.fg_stroke = Stroke::new(1.0, c.text);
    v.widgets.hovered.weak_bg_fill = if dark { Color32::from_rgb(46, 58, 84) } else { Color32::from_rgb(214, 224, 238) };
    v.widgets.hovered.bg_stroke = Stroke::new(1.0, c.accent);
    v.widgets.hovered.fg_stroke = Stroke::new(1.5, c.text);
    v.widgets.active.weak_bg_fill = c.accent.linear_multiply(0.5);
    v.widgets.active.bg_stroke = Stroke::new(1.0, c.accent);
    v.widgets.active.fg_stroke = Stroke::new(1.5, c.text);
    ctx.set_visuals_of(if dark { egui::Theme::Dark } else { egui::Theme::Light }, v);
    ctx.set_theme(if dark { egui::ThemePreference::Dark } else { egui::ThemePreference::Light });

    ctx.all_styles_mut(|s| {
        s.spacing.item_spacing = egui::vec2(S2, 6.0);
        s.spacing.button_padding = egui::vec2(S3, 5.0);
        s.spacing.window_margin = Margin::same(S3 as i8);
        s.spacing.interact_size.y = 28.0;
        s.animation_time = 0.12;
        s.spacing.scroll.floating = true;
        s.text_styles.insert(TextStyle::Heading, FontId::new(18.0, FontFamily::Proportional));
        s.text_styles.insert(TextStyle::Body, FontId::new(14.0, FontFamily::Proportional));
        s.text_styles.insert(TextStyle::Button, FontId::new(14.0, FontFamily::Proportional));
        s.text_styles.insert(TextStyle::Small, FontId::new(11.5, FontFamily::Proportional));
        s.text_styles.insert(TextStyle::Monospace, FontId::new(13.0, FontFamily::Monospace));
    });
}

/// Cadre « carte » utilisé dans les panneaux.
pub fn card(ui: &Ui) -> egui::Frame {
    let c = colors_of(ui);
    egui::Frame::new()
        .fill(c.bg_card)
        .stroke(Stroke::new(1.0, c.border))
        .corner_radius(CornerRadius::same(10))
        .inner_margin(Margin::same(S3 as i8 - 2))
        .shadow(egui::epaint::Shadow {
            offset: [0, 2],
            blur: 8,
            spread: 0,
            color: Color32::from_black_alpha(if ui.visuals().dark_mode { 60 } else { 14 }),
        })
}

pub fn section_title(ui: &mut Ui, text: &str) {
    let c = colors_of(ui);
    ui.add_space(4.0);
    ui.label(egui::RichText::new(text.to_uppercase()).size(11.0).strong().color(c.text_dim));
}

pub fn dim(ui: &Ui, text: impl Into<String>) -> egui::RichText {
    egui::RichText::new(text.into()).color(colors_of(ui).text_dim)
}

/// Petite pastille colorée avec texte.
pub fn chip(ui: &mut Ui, text: &str, color: Color32) -> egui::Response {
    let font = FontId::proportional(12.0);
    let galley = ui.painter().layout_no_wrap(text.to_owned(), font, readable_on(color));
    let size = galley.size() + egui::vec2(14.0, 6.0);
    let (rect, resp) = ui.allocate_exact_size(size, egui::Sense::hover());
    ui.painter().rect_filled(rect, CornerRadius::same(255), color);
    ui.painter().galley(rect.center() - galley.size() / 2.0, galley, Color32::WHITE);
    resp
}

pub fn readable_on(bg: Color32) -> Color32 {
    let l = luminance(bg);
    if l > 0.55 {
        Color32::from_rgb(20, 24, 34)
    } else {
        Color32::WHITE
    }
}

pub fn luminance(c: Color32) -> f32 {
    (0.2126 * c.r() as f32 + 0.7152 * c.g() as f32 + 0.0722 * c.b() as f32) / 255.0
}

/// Barre de probabilité horizontale (0..1).
pub fn prob_bar(ui: &mut Ui, p: f64, color: Color32, width: f32) -> egui::Response {
    let c = colors_of(ui);
    let h = 10.0;
    let (rect, resp) = ui.allocate_exact_size(egui::vec2(width, h), egui::Sense::hover());
    ui.painter().rect_filled(rect, CornerRadius::same(5), c.bg_input);
    let p = p.clamp(0.0, 1.0) as f32;
    if p > 0.0 {
        let mut r = rect;
        r.set_width((rect.width() * p).max(4.0));
        ui.painter().rect_filled(r, CornerRadius::same(5), color);
    }
    resp
}

/// Bouton d'accent (action principale).
pub fn primary_button(ui: &mut Ui, text: &str) -> egui::Response {
    let c = colors_of(ui);
    ui.add(
        egui::Button::new(egui::RichText::new(text).strong().color(readable_on(c.accent)))
            .fill(c.accent)
            .corner_radius(CornerRadius::same(8)),
    )
}

pub fn lighten(c: Color32, t: f32) -> Color32 {
    let m = |a: u8| (a as f32 + (255.0 - a as f32) * t) as u8;
    Color32::from_rgb(m(c.r()), m(c.g()), m(c.b()))
}

pub fn darken(c: Color32, t: f32) -> Color32 {
    let m = |a: u8| (a as f32 * (1.0 - t)) as u8;
    Color32::from_rgb(m(c.r()), m(c.g()), m(c.b()))
}
