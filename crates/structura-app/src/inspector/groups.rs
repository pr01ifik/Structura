use egui::{RichText, Sense, Ui};

use crate::app::StructuraApp;
use crate::theme;

impl StructuraApp {
    pub(super) fn tab_groups(&mut self, ui: &mut Ui) {
        let c = theme::colors_of(ui);
        self.refresh_props();
        let Some(pid) = self.active_id() else {
            ui.label(theme::dim(ui, crate::i18n::tr("Aucune molécule sur le canevas.")));
            return;
        };
        let groups = self.inspector.props.as_ref().map(|p| p.groups.clone()).unwrap_or_default();
        ui.label(RichText::new(crate::i18n::tr("Groupes fonctionnels")).strong().size(15.0));
        ui.label(theme::dim(ui, crate::i18n::tr("Survolez une ligne pour la repérer sur le canevas.")));
        ui.add_space(4.0);
        if groups.is_empty() {
            theme::card(ui).show(ui, |ui| {
                ui.label(crate::i18n::tr("Aucun groupe fonctionnel détecté."));
                ui.label(theme::dim(ui, crate::i18n::tr("La molécule est peut-être un simple hydrocarbure saturé, ou la détection n'est pas encore disponible.")));
            });
            return;
        }
        let mut hovered: Option<Vec<usize>> = None;
        for g in &groups {
            let resp = theme::card(ui)
                .inner_margin(egui::Margin::symmetric(10, 7))
                .show(ui, |ui| {
                    ui.set_min_width(ui.available_width());
                    ui.horizontal(|ui| {
                        ui.label(RichText::new("●").color(c.accent2));
                        ui.label(RichText::new(crate::i18n::group_label(g.kind)).strong());
                        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                            ui.label(theme::dim(ui, crate::i18n::trn("{n} atome(s) · clé n°{k}", &[("n", g.atoms.len().to_string()), ("k", (g.center + 1).to_string())])));
                        });
                    });
                })
                .response
                .interact(Sense::hover());
            if resp.hovered() {
                hovered = Some(g.atoms.clone());
                ui.ctx().request_repaint();
            }
        }
        if let Some(atoms) = hovered {
            self.group_hl = Some((pid, atoms));
        }
    }
}
