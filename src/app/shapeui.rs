//! The Shape tab of the side panel: colour, width, dashes and line ends of shapes, and their
//! stacking order.

use super::*;

impl App {
    pub(super) fn shape_ui(&mut self, ui: &mut egui::Ui) {
        let targets: Vec<usize> = self.sel.shapes.iter().copied().filter(|&i| i < self.doc.shapes.len()).collect();
        // What the panel shows: the first selected shape, or the settings for new shapes.
        let mut look = match targets.first().map(|&i| &self.doc.shapes[i]) {
            Some(s) => ShapeLook { color: s.color, width: s.width, dash: s.dash, round: s.round },
            None => self.shape_look,
        };
        let before = (look.color, look.width.map(f32::to_bits), look.dash, look.round);
        ui.label(egui::RichText::new("Lines and shapes").strong());
        ui.label(
            egui::RichText::new(match targets.len() {
                0 => "Settings for new lines and shapes. Select shapes to change them.".to_string(),
                1 => "Changes apply to the selected shape and to new ones.".to_string(),
                n => format!("Changes apply to the {n} selected shapes and to new ones."),
            })
            .color(Color32::GRAY),
        );
        ui.add_space(6.0);
        let mut edit_started = false;

        // Colour.
        ui.label("Colour");
        ui.horizontal_wrapped(|ui| {
            let ink = self.doc.style.ink();
            let swatches = std::iter::once(("Black", None)).chain(menus::MENU_COLORS.iter().copied());
            for (name, c) in swatches {
                let (resp, painter) = ui.allocate_painter(vec2(20.0, 20.0), Sense::click());
                let on = look.color == c || (c.is_none() && look.color == Some([0, 0, 0]));
                painter.rect_filled(resp.rect.shrink(3.0), 3.0, render::rgb(c, ink));
                if on {
                    painter.rect_stroke(resp.rect.shrink(1.0), 4.0, Stroke::new(1.5, ACCENT), egui::StrokeKind::Middle);
                }
                if resp.on_hover_text(name).clicked() {
                    look.color = c;
                }
            }
        });
        ui.add_space(6.0);

        // Width, shown in points.
        let k = self.doc.style.bond_length.max(1.0) / BOND_LEN;
        let doc_w = self.doc.style.line_width;
        ui.horizontal(|ui| {
            ui.label("Width");
            let mut pt = look.width.unwrap_or(doc_w) * k;
            let r = ui.add(egui::DragValue::new(&mut pt).range(0.1..=20.0).speed(0.05).max_decimals(2).suffix(" pt"));
            edit_started |= r.drag_started();
            if r.changed() {
                look.width = Some(pt / k);
            }
            if ui.add_enabled(look.width.is_some(), egui::Button::new("Document width")).on_hover_text("Use the document's line width (Document tab)").clicked() {
                look.width = None;
            }
        });
        ui.add_space(6.0);

        // Line type.
        ui.label("Line type");
        for d in LineDash::ALL {
            if line_choice(ui, look.dash == d, d.name(), d, look.round) {
                look.dash = d;
            }
        }
        ui.add_space(6.0);

        // Line ends.
        ui.label("Line ends");
        ui.horizontal(|ui| {
            for (round, name) in [(false, "Straight"), (true, "Rounded")] {
                let (resp, painter) = ui.allocate_painter(vec2(100.0, 26.0), Sense::click());
                let on = look.round == round;
                painter.rect_filled(resp.rect, 4.0, if on { Color32::from_rgb(200, 220, 250) } else if resp.hovered() { Color32::from_rgb(225, 225, 228) } else { Color32::TRANSPARENT });
                let y = resp.rect.center().y;
                let a = pos2(resp.rect.min.x + 12.0, y);
                let b = pos2(resp.rect.min.x + 38.0, y);
                let mut cv = EguiCanvas { painter: &painter, origin: Pos2::ZERO, zoom: 1.0 };
                render::styled_path(&mut cv, &[a, b], 7.0, Color32::from_gray(40), LineDash::Solid, round);
                painter.text(pos2(resp.rect.min.x + 48.0, y), egui::Align2::LEFT_CENTER, name, egui::FontId::proportional(13.0), ui.visuals().text_color());
                if resp.clicked() {
                    look.round = round;
                }
            }
        });

        let after = (look.color, look.width.map(f32::to_bits), look.dash, look.round);
        if after != before {
            self.shape_look = look;
            if !targets.is_empty() {
                // One undo step per change; a dragged width is one change.
                let dragging = ui.ctx().input(|i| i.pointer.is_decidedly_dragging());
                if !dragging || edit_started {
                    self.checkpoint();
                }
                for &i in &targets {
                    let s = &mut self.doc.shapes[i];
                    s.color = look.color;
                    s.width = look.width;
                    s.dash = look.dash;
                    s.round = look.round;
                }
                self.dirty = true;
            }
        }

        ui.add_space(10.0);
        ui.label(egui::RichText::new("Order").strong());
        ui.horizontal(|ui| {
            let any = !self.sel.is_empty();
            if ui.add_enabled(any, egui::Button::new("Bring to Front")).on_hover_text(keys("In front of the other shapes, arrows and text (⌘[)")).clicked() {
                self.restack(true);
            }
            if ui.add_enabled(any, egui::Button::new("Send to Back")).on_hover_text(keys("Behind the other shapes, arrows and text (⌘])")).clicked() {
                self.restack(false);
            }
        });
        ui.add_space(10.0);
        ui.label(
            egui::RichText::new("Draw a line with the Shape tool (first button). Select one shape and drag the squares on its sides and corners to resize it; Shift at a corner keeps the proportions. A selected line has a square at each end.")
                .color(Color32::GRAY)
                .size(11.5),
        );
    }
}

/// One row of the line-type list: a sample of the line and its name. True when clicked.
fn line_choice(ui: &mut egui::Ui, on: bool, name: &str, dash: LineDash, round: bool) -> bool {
    let (resp, painter) = ui.allocate_painter(vec2(ui.available_width().min(260.0), 22.0), Sense::click());
    painter.rect_filled(resp.rect, 4.0, if on { Color32::from_rgb(200, 220, 250) } else if resp.hovered() { Color32::from_rgb(225, 225, 228) } else { Color32::TRANSPARENT });
    let y = resp.rect.center().y;
    let a = pos2(resp.rect.min.x + 10.0, y);
    let b = pos2(resp.rect.min.x + 100.0, y);
    let mut cv = EguiCanvas { painter: &painter, origin: Pos2::ZERO, zoom: 1.0 };
    render::styled_path(&mut cv, &[a, b], 2.0, Color32::from_gray(40), dash, round);
    painter.text(pos2(resp.rect.min.x + 112.0, y), egui::Align2::LEFT_CENTER, name, egui::FontId::proportional(13.0), ui.visuals().text_color());
    resp.clicked()
}
