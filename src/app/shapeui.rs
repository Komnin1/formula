//! The Shape tab of the side panel: the kinds of shapes, the colour, width, dashes and line ends of shapes, and their
//! stacking order.

use super::*;

impl App {
    pub(super) fn shape_ui(&mut self, ui: &mut egui::Ui) {
        // The kinds of shapes: a click picks one and takes up the Shape tool.
        ui.label(egui::RichText::new(tr("Shapes and Brackets")).strong());
        ui.horizontal_wrapped(|ui| {
            for k in [ShapeKind::Line, ShapeKind::Rect, ShapeKind::RoundRect, ShapeKind::Ellipse, ShapeKind::Brackets, ShapeKind::Parens] {
                let (resp, painter) = ui.allocate_painter(vec2(40.0, 28.0), Sense::click());
                let on = self.tool == Tool::Shape && self.shape_kind == k;
                painter.rect_filled(resp.rect, 4.0, look::cell(ui, on, &resp, look::button(ui)));
                if on {
                    painter.rect_stroke(resp.rect, 4.0, Stroke::new(1.0, look::accent()), egui::StrokeKind::Inside);
                }
                icons::shape_icon(&painter, resp.rect.shrink2(vec2(3.0, 2.0)), k, look::ink(ui));
                look::describe(ui, &resp, Role::RadioButton, on, shape_name(k));
                if resp.on_hover_text(shape_name(k)).clicked() {
                    self.commit_edit();
                    self.shape_kind = k;
                    if self.tool != Tool::Shape {
                        self.tool = Tool::Shape;
                        self.hotspot = None;
                        self.sel.clear();
                    }
                }
            }
        });
        ui.horizontal(|ui| self.bracket_index_ui(ui));
        ui.add_space(8.0);
        let targets: Vec<usize> = self.sel.shapes.iter().copied().filter(|&i| i < self.doc.shapes.len()).collect();
        // What the panel shows: the first selected shape, or the settings for new shapes.
        let mut current = match targets.first().map(|&i| &self.doc.shapes[i]) {
            Some(s) => ShapeLook { color: s.color, width: s.width, dash: s.dash, round: s.round },
            None => self.shape_look,
        };
        let before = (current.color, current.width.map(f32::to_bits), current.dash, current.round);
        ui.label(egui::RichText::new(tr("Lines and shapes")).strong());
        ui.label(
            egui::RichText::new(match targets.len() {
                0 => tr("Settings for new lines and shapes. Select shapes to change them.").to_string(),
                1 => tr("Changes apply to the selected shape and to new ones.").to_string(),
                n => trn!(n, "Changes apply to the {} selected shape and to new ones.", "Changes apply to the {} selected shapes and to new ones.", n),
            })
            .color(look::muted(ui)),
        );
        ui.add_space(6.0);
        let mut edit_started = false;

        // Colour.
        ui.label(tr("Color"));
        ui.horizontal_wrapped(|ui| {
            let ink = self.doc.style.ink();
            // A colour from the colour window gets a square of its own.
            let own = current.color.filter(|c| *c != [0, 0, 0] && !menus::MENU_COLORS.iter().any(|m| m.1 == Some(*c)));
            let swatches = std::iter::once((tr("Black"), None)).chain(menus::MENU_COLORS.iter().copied()).chain(own.map(|c| (tr("Own color"), Some(c))));
            for (name, c) in swatches {
                let (resp, painter) = ui.allocate_painter(vec2(20.0, 20.0), Sense::click());
                let on = current.color == c || (c.is_none() && current.color == Some([0, 0, 0]));
                painter.rect_filled(resp.rect.shrink(3.0), 3.0, render::rgb(c, ink));
                if on {
                    painter.rect_stroke(resp.rect.shrink(1.0), 4.0, Stroke::new(1.5, look::accent()), egui::StrokeKind::Middle);
                }
                look::describe(ui, &resp, Role::RadioButton, on, tr(name));
                if resp.on_hover_text(tr(name)).clicked() {
                    current.color = c;
                }
            }
            if colorpick::wheel_button(ui).on_hover_text(tr("Any other color: color wheel and numbers")).clicked() {
                self.color_pick = colorpick::ColorPick::new(current.color.unwrap_or([ink.r(), ink.g(), ink.b()]));
                self.open_dialog_box(Dialog::Color { shapes: true });
            }
        });
        ui.add_space(6.0);

        // Width, shown in points.
        let k = self.doc.style.bond_length.max(1.0) / BOND_LEN;
        let doc_w = self.doc.style.line_width;
        ui.horizontal(|ui| {
            ui.label(tr("Width"));
            let mut pt = current.width.unwrap_or(doc_w) * k;
            let r = ui.add(egui::DragValue::new(&mut pt).range(0.1..=20.0).speed(0.05).max_decimals(2).suffix(tr(" pt")));
            edit_started |= r.drag_started();
            if r.changed() {
                current.width = Some(pt / k);
            }
            if ui.add_enabled(current.width.is_some(), egui::Button::new(tr("Document width"))).on_hover_text(tr("Use the document's line width (Document tab)")).clicked() {
                current.width = None;
            }
        });
        ui.add_space(6.0);

        // Line type.
        ui.label(tr("Line type"));
        for d in LineDash::ALL {
            if line_choice(ui, current.dash == d, d.name(), d, current.round) {
                current.dash = d;
            }
        }
        ui.add_space(6.0);

        // Line ends.
        ui.label(tr("Line ends"));
        ui.horizontal(|ui| {
            for (round, name) in [(false, tr("Straight")), (true, tr("Rounded"))] {
                // As wide as the word needs, whatever the language.
                let word = ui.painter().layout_no_wrap(name.to_string(), egui::FontId::proportional(13.0), ui.visuals().text_color());
                let (resp, painter) = ui.allocate_painter(vec2((word.size().x + 58.0).max(100.0), 26.0), Sense::click());
                let on = current.round == round;
                painter.rect_filled(resp.rect, 4.0, look::cell(ui, on, &resp, Color32::TRANSPARENT));
                let y = resp.rect.center().y;
                let a = pos2(resp.rect.min.x + 12.0, y);
                let b = pos2(resp.rect.min.x + 38.0, y);
                let mut cv = EguiCanvas { painter: &painter, origin: Pos2::ZERO, zoom: 1.0 };
                render::styled_path(&mut cv, &[a, b], 7.0, look::ink(ui), LineDash::Solid, round);
                painter.galley(pos2(resp.rect.min.x + 48.0, y - word.size().y / 2.0), word, ui.visuals().text_color());
                look::describe(ui, &resp, Role::RadioButton, on, name);
                if resp.clicked() {
                    current.round = round;
                }
            }
        });

        let after = (current.color, current.width.map(f32::to_bits), current.dash, current.round);
        if after != before {
            self.shape_look = current;
            if !targets.is_empty() {
                // One undo step per change; a dragged width is one change.
                let dragging = ui.ctx().input(|i| i.pointer.is_decidedly_dragging());
                if !dragging || edit_started {
                    self.checkpoint();
                }
                for &i in &targets {
                    let s = &mut self.doc.shapes[i];
                    s.color = current.color;
                    s.width = current.width;
                    s.dash = current.dash;
                    s.round = current.round;
                }
                self.dirty = true;
            }
        }

        ui.add_space(10.0);
        ui.label(egui::RichText::new(trc("stacking", "Order")).strong());
        ui.horizontal(|ui| {
            let any = !self.sel.is_empty();
            if ui.add_enabled(any, egui::Button::new(tr("Bring to Front"))).on_hover_text(keys(tr("In front of the other shapes, arrows and text (⌘[)"))).clicked() {
                self.restack(true);
            }
            if ui.add_enabled(any, egui::Button::new(tr("Send to Back"))).on_hover_text(keys(tr("Behind the other shapes, arrows and text (⌘])"))).clicked() {
                self.restack(false);
            }
        });
        ui.add_space(10.0);
        ui.label(
            egui::RichText::new(tr("Pick a shape above and drag in the drawing. Select one shape and drag the squares on its sides and corners to resize it; Shift at a corner keeps the proportions. A selected line has a square at each end."))
                .color(look::muted(ui))
                .size(11.5),
        );
    }
}

impl App {
    /// The colour of new shapes, and of the selected ones.
    pub(super) fn set_shape_color(&mut self, c: Option<Rgb>) {
        self.shape_look.color = c;
        let targets: Vec<usize> = self.sel.shapes.iter().copied().filter(|&i| i < self.doc.shapes.len()).collect();
        if !targets.is_empty() {
            self.checkpoint();
            for i in targets {
                self.doc.shapes[i].color = c;
            }
            self.dirty = true;
        }
    }
}

/// One row of the line-type list: a sample of the line and its name. True when clicked.
fn line_choice(ui: &mut egui::Ui, on: bool, name: &str, dash: LineDash, round: bool) -> bool {
    let word = ui.painter().layout_no_wrap(name.to_string(), egui::FontId::proportional(13.0), ui.visuals().text_color());
    let (resp, painter) = ui.allocate_painter(vec2(ui.available_width().min((word.size().x + 122.0).max(260.0)), 22.0), Sense::click());
    painter.rect_filled(resp.rect, 4.0, look::cell(ui, on, &resp, Color32::TRANSPARENT));
    let y = resp.rect.center().y;
    let a = pos2(resp.rect.min.x + 10.0, y);
    let b = pos2(resp.rect.min.x + 100.0, y);
    let mut cv = EguiCanvas { painter: &painter, origin: Pos2::ZERO, zoom: 1.0 };
    render::styled_path(&mut cv, &[a, b], 2.0, look::ink(ui), dash, round);
    painter.galley(pos2(resp.rect.min.x + 112.0, y - word.size().y / 2.0), word, ui.visuals().text_color());
    look::describe(ui, &resp, Role::RadioButton, on, name);
    resp.clicked()
}
