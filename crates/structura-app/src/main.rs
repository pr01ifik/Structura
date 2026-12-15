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
    // Icône de l'app (benzène en billes sur fond marine), voir assets/.
    eframe::icon_data::from_png_bytes(include_bytes!("../../../assets/icon-256.png"))
        .expect("icône PNG valide")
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
