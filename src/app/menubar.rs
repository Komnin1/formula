//! The menus are written once, against `Menu`, and shown two ways: as egui menus in the
//! window (Windows and Linux), or as the Mac's own menu bar at the top of the screen.

use egui::{Color32, Rect, Sense, vec2};

/// One menu item as the menu code describes it.
pub(crate) struct Entry<'a> {
    pub label: &'a str,
    pub keys: &'a str,
    pub enabled: bool,
    /// A tick-able item, ticked or not.
    pub checked: Option<bool>,
    pub tip: &'a str,
    /// A colour sample shown before the label.
    pub swatch: Option<Color32>,
}

pub(crate) trait Menu {
    /// A submenu.
    fn sub(&mut self, label: &str, f: &mut dyn FnMut(&mut dyn Menu));
    /// An item; true when it was chosen.
    fn entry(&mut self, e: Entry) -> bool;
    fn separator(&mut self);
    /// A grey line of explanation.
    fn note(&mut self, text: &str);
    /// The egui menu being drawn, for controls only egui menus have.
    fn egui(&mut self) -> Option<&mut egui::Ui> {
        None
    }
    /// The Mac menu bar: Quit and About live in the program's own menu there.
    fn mac_bar(&self) -> bool {
        false
    }
}

impl dyn Menu + '_ {
    pub fn item(&mut self, label: &str, keys: &str) -> bool {
        self.entry(Entry { label, keys, enabled: true, checked: None, tip: "", swatch: None })
    }
    pub fn item_on(&mut self, enabled: bool, label: &str, keys: &str) -> bool {
        self.entry(Entry { label, keys, enabled, checked: None, tip: "", swatch: None })
    }
    pub fn button(&mut self, label: &str) -> bool {
        self.item(label, "")
    }
    pub fn check(&mut self, on: bool, label: &str, keys: &str) -> bool {
        self.entry(Entry { label, keys, enabled: true, checked: Some(on), tip: "", swatch: None })
    }
    pub fn item_tip(&mut self, enabled: bool, label: &str, keys: &str, tip: &str) -> bool {
        self.entry(Entry { label, keys, enabled, checked: None, tip, swatch: None })
    }
}

/// egui menus, in the window.
pub(crate) struct EguiMenu<'a> {
    pub ui: &'a mut egui::Ui,
}

impl Menu for EguiMenu<'_> {
    fn sub(&mut self, label: &str, f: &mut dyn FnMut(&mut dyn Menu)) {
        self.ui.menu_button(label, |ui| f(&mut EguiMenu { ui }));
    }
    fn entry(&mut self, e: Entry) -> bool {
        let ui = &mut *self.ui;
        let r = if let Some(col) = e.swatch {
            let (rect, resp) = ui.allocate_exact_size(vec2(200.0, 20.0), Sense::click());
            if resp.hovered() {
                ui.painter().rect_filled(rect, 3.0, ui.visuals().widgets.hovered.weak_bg_fill);
            }
            ui.painter().rect_filled(Rect::from_min_size(rect.min + vec2(4.0, 4.0), vec2(22.0, 12.0)), 2.0, col);
            ui.painter().text(rect.min + vec2(34.0, 10.0), egui::Align2::LEFT_CENTER, e.label, egui::FontId::proportional(13.0), ui.visuals().text_color());
            resp
        } else {
            let b = match e.checked {
                Some(on) => egui::Button::selectable(on, e.label),
                None => egui::Button::new(e.label),
            };
            ui.add_enabled(e.enabled, b.shortcut_text(super::keys(e.keys)))
        };
        let r = if e.tip.is_empty() {
            r
        } else if e.enabled {
            r.on_hover_text(e.tip)
        } else {
            r.on_disabled_hover_text(e.tip)
        };
        if r.clicked() {
            ui.close();
            true
        } else {
            false
        }
    }
    fn separator(&mut self) {
        self.ui.separator();
    }
    fn note(&mut self, text: &str) {
        self.ui.label(egui::RichText::new(text).size(11.0).color(Color32::GRAY));
    }
    fn egui(&mut self) -> Option<&mut egui::Ui> {
        Some(self.ui)
    }
}

/// What a menu item is, for the Mac menu bar.
#[derive(Clone, PartialEq, Debug)]
pub(crate) enum Kind {
    Item,
    Sub,
    End,
    Separator,
    Note,
}

/// A menu item written down, for the Mac menu bar: the items of all menus in order, a submenu's
/// items between its `Sub` and `End`.
#[derive(Clone, PartialEq, Debug)]
pub(crate) struct Spec {
    pub kind: Kind,
    pub label: String,
    pub keys: String,
    pub enabled: bool,
    pub checked: Option<bool>,
    pub tip: String,
    pub swatch: Option<[u8; 3]>,
}

impl Spec {
    /// Items that look the same are the same item (state aside).
    pub fn same_place(&self, o: &Spec) -> bool {
        self.kind == o.kind && self.label == o.label && self.keys == o.keys && self.swatch == o.swatch
    }
}

/// Writes the menus down, and reports item `fire` as chosen.
pub(crate) struct Recorder {
    pub out: Vec<Spec>,
    pub fire: Option<usize>,
}

impl Recorder {
    fn push(&mut self, kind: Kind, label: &str) -> usize {
        self.out.push(Spec { kind, label: label.to_string(), keys: String::new(), enabled: true, checked: None, tip: String::new(), swatch: None });
        self.out.len() - 1
    }
}

impl Menu for Recorder {
    fn sub(&mut self, label: &str, f: &mut dyn FnMut(&mut dyn Menu)) {
        self.push(Kind::Sub, label);
        f(self);
        self.push(Kind::End, "");
    }
    fn entry(&mut self, e: Entry) -> bool {
        let i = self.push(Kind::Item, e.label);
        let s = &mut self.out[i];
        s.keys = e.keys.to_string();
        s.enabled = e.enabled;
        s.checked = e.checked;
        s.tip = e.tip.to_string();
        s.swatch = e.swatch.map(|c| [c.r(), c.g(), c.b()]);
        e.enabled && self.fire == Some(i)
    }
    fn separator(&mut self) {
        self.push(Kind::Separator, "");
    }
    fn note(&mut self, text: &str) {
        self.push(Kind::Note, text);
    }
    fn mac_bar(&self) -> bool {
        true
    }
}
