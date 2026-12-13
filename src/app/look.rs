//! The look of the windows: light and dark colours, the accent colour, the system's font, and
//! the names that screen readers (VoiceOver) read for the controls Formula draws itself.
//!
//! Only the window around the drawing turns dark. The page keeps the colours of the document.

use egui::{Color32, Response, Theme, ThemePreference, Ui, Visuals, accesskit::Role, text::FontDefinitions};
use std::sync::Arc;
use std::sync::atomic::{AtomicU32, Ordering};

/// The blue of selections on the page, and of the controls where the system has no accent colour.
pub(super) const ACCENT: Color32 = Color32::from_rgb(40, 110, 220);

/// The accent colour in use (RGB); the Mac's comes from System Settings ▸ Appearance.
static SYSTEM_ACCENT: AtomicU32 = AtomicU32::new(u32::from_be_bytes([0, 40, 110, 220]));

pub(super) fn accent() -> Color32 {
    let [_, r, g, b] = SYSTEM_ACCENT.load(Ordering::Relaxed).to_be_bytes();
    Color32::from_rgb(r, g, b)
}

/// `k` of colour `a` over colour `b`.
fn mix(a: Color32, b: Color32, k: f32) -> Color32 {
    let m = |x: u8, y: u8| (x as f32 * k + y as f32 * (1.0 - k)).round() as u8;
    Color32::from_rgb(m(a.r(), b.r()), m(a.g(), b.g()), m(a.b(), b.b()))
}

fn pick(dark: bool, light_color: Color32, dark_color: Color32) -> Color32 {
    if dark { dark_color } else { light_color }
}

/// Toolbar, tool palette and status bar.
pub(super) fn bar(dark: bool) -> Color32 {
    pick(dark, Color32::from_rgb(236, 236, 238), Color32::from_rgb(44, 44, 46))
}

/// The side panel.
pub(super) fn side(dark: bool) -> Color32 {
    pick(dark, Color32::from_rgb(246, 246, 247), Color32::from_rgb(36, 36, 38))
}

/// Boxes with results in the side panel.
pub(super) fn card(ui: &Ui) -> Color32 {
    pick(ui.visuals().dark_mode, Color32::WHITE, Color32::from_rgb(50, 50, 53))
}

/// Lines and symbols on buttons.
pub(super) fn ink(ui: &Ui) -> Color32 {
    pick(ui.visuals().dark_mode, Color32::from_gray(30), Color32::from_gray(225))
}

/// Explanations and other secondary text: at least 4.5 : 1 against every background above.
pub(super) fn muted_in(dark: bool) -> Color32 {
    pick(dark, Color32::from_gray(96), Color32::from_gray(170))
}

pub(super) fn muted(ui: &Ui) -> Color32 {
    muted_in(ui.visuals().dark_mode)
}

/// Problems.
pub(super) fn bad(ui: &Ui) -> Color32 {
    pick(ui.visuals().dark_mode, Color32::from_rgb(190, 0, 0), Color32::from_rgb(255, 125, 115))
}

/// Things to note.
pub(super) fn warn(ui: &Ui) -> Color32 {
    pick(ui.visuals().dark_mode, Color32::from_rgb(150, 75, 0), Color32::from_rgb(255, 180, 90))
}

/// The accent colour for text.
pub(super) fn accent_text(ui: &Ui) -> Color32 {
    if ui.visuals().dark_mode { mix(accent(), Color32::WHITE, 0.5) } else { mix(accent(), Color32::BLACK, 0.75) }
}

fn chosen(dark: bool) -> Color32 {
    if dark { mix(accent(), Color32::from_gray(40), 0.55) } else { mix(accent(), Color32::WHITE, 0.28) }
}

/// Behind a button Formula draws itself: chosen, under the pointer, or `rest`.
pub(super) fn cell(ui: &Ui, on: bool, resp: &Response, rest: Color32) -> Color32 {
    let dark = ui.visuals().dark_mode;
    if on {
        chosen(dark)
    } else if resp.hovered() {
        pick(dark, Color32::from_rgb(222, 222, 226), Color32::from_gray(78))
    } else {
        rest
    }
}

/// The background at rest of the buttons in the tool palette.
pub(super) fn button(ui: &Ui) -> Color32 {
    pick(ui.visuals().dark_mode, Color32::from_rgb(248, 248, 249), Color32::from_gray(58))
}

/// Tell screen readers what a drawn control is. Also marks it when it has the keyboard.
pub(super) fn describe(ui: &Ui, resp: &Response, role: Role, on: bool, name: &str) {
    resp.widget_info(|| match role {
        Role::Button | Role::Image => egui::WidgetInfo::labeled(role, ui.is_enabled(), name),
        _ => egui::WidgetInfo::selected(role, ui.is_enabled(), on, name),
    });
    if resp.has_focus() {
        ui.painter().rect_stroke(resp.rect, 4.0, egui::Stroke::new(2.0, accent()), egui::StrokeKind::Inside);
    }
}

/// A fuller name for a control whose own text is a symbol or a number.
pub(super) fn named(resp: Response, name: &str) -> Response {
    if resp.ctx.has_accesskit_node(resp.id) {
        resp.ctx.accesskit_node_builder(resp.id, |n| n.set_label(name.to_string()));
    }
    resp
}

/// The appearance chosen in Settings: "light", "dark", or none for the system's.
pub(super) fn set_appearance(ctx: &egui::Context, choice: Option<&str>) {
    ctx.set_theme(match choice {
        Some("light") => ThemePreference::Light,
        Some("dark") => ThemePreference::Dark,
        // Windows and Linux keep the light look they have always had.
        _ if cfg!(target_os = "macos") => ThemePreference::System,
        _ => ThemePreference::Light,
    });
    crate::macapp::set_appearance(choice);
}

/// Colours, spacing and text sizes of both appearances.
pub(super) fn apply(ctx: &egui::Context) {
    if let Some([r, g, b]) = crate::macapp::accent_color() {
        SYSTEM_ACCENT.store(u32::from_be_bytes([0, r, g, b]), Ordering::Relaxed);
    }
    for theme in [Theme::Light, Theme::Dark] {
        let dark = theme == Theme::Dark;
        let mut v = if dark { Visuals::dark() } else { Visuals::light() };
        v.weak_text_color = Some(muted_in(dark));
        if dark {
            v.widgets.noninteractive.fg_stroke.color = Color32::from_gray(215);
            v.widgets.inactive.fg_stroke.color = Color32::from_gray(225);
            v.widgets.inactive.weak_bg_fill = Color32::from_gray(70);
            v.widgets.inactive.bg_fill = Color32::from_gray(82);
            v.widgets.hovered.weak_bg_fill = Color32::from_gray(88);
            v.widgets.hovered.bg_fill = Color32::from_gray(100);
            v.window_fill = Color32::from_rgb(44, 44, 46);
            v.panel_fill = side(true);
        }
        if cfg!(target_os = "macos") {
            v.selection.bg_fill = chosen(dark);
            v.selection.stroke.color = if dark { Color32::WHITE } else { Color32::from_gray(20) };
            v.hyperlink_color = if dark { mix(accent(), Color32::WHITE, 0.5) } else { mix(accent(), Color32::BLACK, 0.75) };
        }
        ctx.style_mut_of(theme, |s| {
            s.visuals = v;
            s.spacing.item_spacing = egui::vec2(6.0, 4.0);
            s.spacing.button_padding = egui::vec2(6.0, 2.0);
            if let Some(f) = s.text_styles.get_mut(&egui::TextStyle::Small) {
                f.size = 11.0;
            }
        });
    }
}

/// Take up a new accent colour, chosen in System Settings while Formula runs.
pub(super) fn follow_accent(ctx: &egui::Context) {
    if let Some(c) = crate::macapp::accent_color() {
        if Color32::from_rgb(c[0], c[1], c[2]) != accent() {
            apply(ctx);
        }
    }
}

/// The Mac's own font (San Francisco) for the interface, read from the system. The drawing
/// keeps its fonts.
pub(super) fn add_system_font(fonts: &mut FontDefinitions) {
    if !cfg!(target_os = "macos") {
        return;
    }
    if let Ok(bytes) = std::fs::read("/System/Library/Fonts/SFNS.ttf") {
        // The variant drawn for small text; the font starts with the one for large titles, which
        // is spaced too tightly here.
        let tweak = egui::FontTweak { coords: egui::epaint::text::VariationCoords::new([(b"opsz", 17.0)]), ..Default::default() };
        fonts.font_data.insert("system-ui".into(), Arc::new(egui::FontData::from_owned(bytes).tweak(tweak)));
        if let Some(f) = fonts.families.get_mut(&egui::FontFamily::Proportional) {
            f.insert(0, "system-ui".into());
        }
    }
}
