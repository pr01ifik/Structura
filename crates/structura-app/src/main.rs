//! Structura — application de bureau (egui/eframe).

mod app;
mod canvas;
mod console;
mod document;
mod equation;
mod i18n;
mod inspector;
mod io;
mod network;
mod online;
mod palette;
mod rich;
mod theme;
mod view3d;

fn app_icon() -> egui::IconData {
    // Icône 64x64 générée : hexagone (benzène) turquoise sur fond marine.
    let n = 64usize;
    let mut rgba = vec![0u8; n * n * 4];
    let c = (n as f32 - 1.0) / 2.0;
    for y in 0..n {
        for x in 0..n {
            let (dx, dy) = (x as f32 - c, y as f32 - c);
            let i = (y * n + x) * 4;
            // coins arrondis
            let r = 14.0;
            let ax = (dx.abs() - (c - r)).max(0.0);
            let ay = (dy.abs() - (c - r)).max(0.0);
            if (ax * ax + ay * ay).sqrt() > r {
                continue;
            }
            let mut col = [18u8, 26, 44, 255];
            let d = (dx * dx + dy * dy).sqrt();
            // anneau hexagonal
            let ang = dy.atan2(dx);
            let sector = std::f32::consts::PI / 3.0;
            let a = ((ang + sector / 2.0).rem_euclid(sector)) - sector / 2.0;
            let hex_r = 22.0 / (a.cos());
            let diff = (d - hex_r).abs();
            if diff < 2.6 {
                col = [34, 211, 197, 255];
            } else if d < 3.0 {
                col = [251, 146, 60, 255];
            }
            rgba[i..i + 4].copy_from_slice(&col);
        }
    }
    egui::IconData { rgba, width: n as u32, height: n as u32 }
}

fn main() -> eframe::Result<()> {
    let options = eframe::NativeOptions {
        viewport: egui::ViewportBuilder::default()
            .with_inner_size([1440.0, 900.0])
            .with_min_inner_size([900.0, 600.0])
            .with_title("Structura")
            .with_icon(std::sync::Arc::new(app_icon()))
            .with_drag_and_drop(true),
        ..Default::default()
    };
    eframe::run_native(
        "Structura",
        options,
        Box::new(|cc| Ok(Box::new(app::StructuraApp::new(cc)))),
    )
}
