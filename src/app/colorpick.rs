//! The colour window: a wheel of hues around a square of saturation and brightness, the numbers
//! (hue, saturation and brightness; red, green and blue; hex code), and the ready-made colours.

use super::*;

/// The colour being picked. Hue and saturation are kept apart from the colour itself, so that
/// they aren't lost on the way through grey or black.
pub(super) struct ColorPick {
    /// Hue, saturation and brightness, each 0–1.
    hsv: [f32; 3],
    /// The colour before the change, shown next to the new one.
    pub old: Rgb,
    hex: String,
    /// The pointer went down in the wheel (or else in the square).
    on_wheel: bool,
}

impl Default for ColorPick {
    fn default() -> Self {
        ColorPick::new([0, 128, 128])
    }
}

impl ColorPick {
    pub fn new(c: Rgb) -> Self {
        ColorPick { hsv: to_hsv(c), old: c, hex: hex(c), on_wheel: false }
    }
    pub fn rgb(&self) -> Rgb {
        to_rgb(self.hsv)
    }
    /// Take over a colour given as red, green and blue.
    fn set(&mut self, c: Rgb) {
        if c == self.rgb() {
            return;
        }
        let [h, s, v] = to_hsv(c);
        self.hsv = [if s == 0.0 || v == 0.0 { self.hsv[0] } else { h }, if v == 0.0 { self.hsv[1] } else { s }, v];
    }
}

pub(crate) fn to_hsv(c: Rgb) -> [f32; 3] {
    let [r, g, b] = c.map(|x| x as f32 / 255.0);
    let (max, min) = (r.max(g).max(b), r.min(g).min(b));
    let d = max - min;
    let h = if d == 0.0 {
        0.0
    } else if max == r {
        ((g - b) / d).rem_euclid(6.0)
    } else if max == g {
        (b - r) / d + 2.0
    } else {
        (r - g) / d + 4.0
    };
    [h / 6.0, if max == 0.0 { 0.0 } else { d / max }, max]
}

pub(crate) fn to_rgb([h, s, v]: [f32; 3]) -> Rgb {
    let part = |n: f32| {
        let k = (n + h * 6.0).rem_euclid(6.0);
        let x = v - v * s * k.min(4.0 - k).clamp(0.0, 1.0);
        (x * 255.0).round().clamp(0.0, 255.0) as u8
    };
    [part(5.0), part(3.0), part(1.0)]
}

pub(crate) fn hex(c: Rgb) -> String {
    format!("{:02X}{:02X}{:02X}", c[0], c[1], c[2])
}

/// "1A2B3C", "#1a2b3c" or the short "#abc".
pub(crate) fn read_hex(t: &str) -> Option<Rgb> {
    let t = t.trim().trim_start_matches('#');
    if !t.chars().all(|c| c.is_ascii_hexdigit()) {
        return None;
    }
    let full = match t.len() {
        3 => t.chars().flat_map(|c| [c, c]).collect(),
        6 => t.to_string(),
        _ => return None,
    };
    let n = u32::from_str_radix(&full, 16).ok()?;
    Some([(n >> 16) as u8, (n >> 8) as u8, n as u8])
}

fn col(c: Rgb) -> Color32 {
    Color32::from_rgb(c[0], c[1], c[2])
}

/// A ring of all hues, red on the right, running anticlockwise.
fn wheel(painter: &egui::Painter, centre: Pos2, outer: f32, inner: f32) {
    const N: u32 = 180;
    let mut m = egui::Mesh::default();
    for k in 0..=N {
        let h = k as f32 / N as f32;
        let d = direction(h);
        let c = col(to_rgb([h, 1.0, 1.0]));
        m.colored_vertex(centre + d * inner, c);
        m.colored_vertex(centre + d * outer, c);
        if k < N {
            let i = k * 2;
            m.add_triangle(i, i + 1, i + 2);
            m.add_triangle(i + 1, i + 2, i + 3);
        }
    }
    painter.add(egui::Shape::mesh(m));
    // Thin rims hide the jagged edges of the ring.
    for r in [inner, outer] {
        painter.circle_stroke(centre, r, Stroke::new(1.0, Color32::from_gray(150)));
    }
}

/// Where a hue lies on the wheel, seen from its centre.
fn direction(h: f32) -> Vec2 {
    let a = h * std::f32::consts::TAU;
    vec2(a.cos(), -a.sin())
}

/// A small wheel as a button.
pub(super) fn wheel_button(ui: &mut egui::Ui) -> egui::Response {
    let (resp, painter) = ui.allocate_painter(vec2(22.0, 20.0), Sense::click());
    painter.rect_filled(resp.rect, 4.0, look::cell(ui, false, &resp, Color32::TRANSPARENT));
    look::describe(ui, &resp, egui::accesskit::Role::Button, false, tr("Any other color: color wheel and numbers"));
    wheel(&painter, resp.rect.center(), 8.0, 3.5);
    resp
}

/// The colour window's contents.
pub(super) fn ui(ui: &mut egui::Ui, p: &mut ColorPick, ink: Rgb) {
    const OUTER: f32 = 100.0;
    const INNER: f32 = 80.0;
    const HALF: f32 = 53.0;
    ui.horizontal_top(|ui| {
        let (rect, resp) = ui.allocate_exact_size(Vec2::splat(OUTER * 2.0 + 4.0), Sense::click_and_drag());
        let centre = rect.center();
        let square = Rect::from_center_size(centre, Vec2::splat(HALF * 2.0));
        if let Some(at) = resp.interact_pointer_pos() {
            if ui.input(|i| i.pointer.any_pressed()) {
                p.on_wheel = (at - centre).length() > (INNER + HALF * std::f32::consts::SQRT_2) / 2.0 || !square.expand(6.0).contains(at);
                // Black, white and grey look the same at every hue: start from the pure colour.
                if p.on_wheel && (p.hsv[1] < 0.02 || p.hsv[2] < 0.02) {
                    (p.hsv[1], p.hsv[2]) = (1.0, 1.0);
                }
            }
            if p.on_wheel {
                let d = at - centre;
                if d.length() > 1.0 {
                    p.hsv[0] = ((-d.y).atan2(d.x) / std::f32::consts::TAU).rem_euclid(1.0);
                }
            } else {
                p.hsv[1] = ((at.x - square.min.x) / square.width()).clamp(0.0, 1.0);
                p.hsv[2] = ((square.max.y - at.y) / square.height()).clamp(0.0, 1.0);
            }
        }
        let painter = ui.painter_at(rect);
        wheel(&painter, centre, OUTER, INNER);
        // Saturation to the right, brightness upwards.
        const N: u32 = 24;
        let mut m = egui::Mesh::default();
        for y in 0..=N {
            for x in 0..=N {
                let (s, v) = (x as f32 / N as f32, 1.0 - y as f32 / N as f32);
                m.colored_vertex(square.min + vec2(x as f32, y as f32) * (square.width() / N as f32), col(to_rgb([p.hsv[0], s, v])));
                if x < N && y < N {
                    let i = y * (N + 1) + x;
                    m.add_triangle(i, i + 1, i + N + 1);
                    m.add_triangle(i + 1, i + N + 1, i + N + 2);
                }
            }
        }
        painter.add(egui::Shape::mesh(m));
        painter.rect_stroke(square, 0.0, Stroke::new(1.0, Color32::from_gray(150)), egui::StrokeKind::Outside);
        let mark = |at: Pos2, fill: Color32| {
            painter.circle(at, 7.0, fill, Stroke::new(3.0, Color32::from_gray(60)));
            painter.circle_stroke(at, 7.0, Stroke::new(1.5, Color32::WHITE));
        };
        mark(centre + direction(p.hsv[0]) * ((OUTER + INNER) / 2.0), col(to_rgb([p.hsv[0], 1.0, 1.0])));
        mark(pos2(square.min.x + p.hsv[1] * square.width(), square.max.y - p.hsv[2] * square.height()), col(p.rgb()));

        ui.add_space(8.0);
        ui.vertical(|ui| {
            // The new colour above the old one; a click on the old one goes back to it.
            let (r, resp) = ui.allocate_exact_size(vec2(150.0, 44.0), Sense::click());
            let old = Rect::from_min_max(pos2(r.min.x, r.center().y), r.max);
            ui.painter().rect_filled(r, 0.0, col(p.rgb()));
            ui.painter().rect_filled(old, 0.0, col(p.old));
            ui.painter().rect_stroke(r, 0.0, Stroke::new(1.0, Color32::from_gray(150)), egui::StrokeKind::Outside);
            let on_old = resp.hover_pos().is_some_and(|h| old.contains(h));
            let back = resp.clicked() && resp.interact_pointer_pos().is_some_and(|h| old.contains(h));
            look::describe(ui, &resp, egui::accesskit::Role::Button, false, tr("The color before: click to go back to it"));
            resp.on_hover_text(if on_old { tr("The color before: click to go back to it") } else { tr("The new color") });
            if back {
                p.set(p.old);
            }
            ui.add_space(6.0);
            egui::Grid::new("color-numbers").num_columns(4).spacing(vec2(6.0, 4.0)).show(ui, |ui| {
                let mut rgb = p.rgb();
                for k in 0..3 {
                    let (name, long, max, unit) = [("H", tr("Hue"), 360.0, "°"), ("S", tr("Saturation"), 100.0, " %"), ("B", tr("Brightness"), 100.0, " %")][k];
                    ui.label(name).on_hover_text(long);
                    let mut v = (p.hsv[k] * max).round();
                    if ui.add(egui::DragValue::new(&mut v).range(0.0..=max).speed(1.0).max_decimals(0).suffix(unit)).on_hover_text(long).changed() {
                        p.hsv[k] = v / max;
                        rgb = p.rgb();
                    }
                    let (name, long) = [("R", tr("Red")), ("G", tr("Green")), ("B", tr("Blue"))][k];
                    ui.label(name).on_hover_text(long);
                    if ui.add(egui::DragValue::new(&mut rgb[k]).range(0..=255).speed(1.0)).on_hover_text(long).changed() {
                        p.set(rgb);
                    }
                    ui.end_row();
                }
            });
            ui.add_space(2.0);
            ui.horizontal(|ui| {
                ui.label("#");
                let r = ui.add(egui::TextEdit::singleline(&mut p.hex).desired_width(70.0).char_limit(7)).on_hover_text(tr("Hex code of the color, as on web pages"));
                if r.changed() {
                    if let Some(c) = read_hex(&p.hex) {
                        p.set(c);
                    }
                } else if !r.has_focus() {
                    p.hex = hex(p.rgb());
                }
            });
        });
    });
    ui.add_space(4.0);
    ui.horizontal(|ui| {
        for (name, c) in std::iter::once((tr("Black"), None)).chain(menus::MENU_COLORS.iter().copied()) {
            let (resp, painter) = ui.allocate_painter(vec2(20.0, 20.0), Sense::click());
            let c = c.unwrap_or(ink);
            painter.rect_filled(resp.rect.shrink(3.0), 3.0, col(c));
            look::describe(ui, &resp, egui::accesskit::Role::Button, false, tr(name));
            if resp.on_hover_text(tr(name)).clicked() {
                p.set(c);
            }
        }
    });
}
