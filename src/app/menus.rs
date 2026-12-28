//! The menu bar, laid out like a desktop chemistry drawing program, and the commands that only
//! the menus reach (recent files, printing, frames, stacking order, text styles).

use super::*;

/// Every menu command that has a key, for the Shortcuts cheat sheet.
pub(super) const SHORTCUTS: &[(&str, &str)] = &[
    (txt!("New Document"), "⌘N"),
    (txt!("Open…"), "⌘O"),
    (txt!("Close"), "⌘W"),
    (txt!("Save"), "⌘S"),
    (txt!("Save As…"), "⇧⌘S"),
    (txt!("Print…"), "⌘P"),
    (txt!("Undo"), "⌘Z"),
    (txt!("Redo"), "⇧⌘Z"),
    (txt!("Cut / Copy / Paste"), "⌘X / ⌘C / ⌘V"),
    (txt!("Copy for LibreOffice / for Word (the other one from ⌘C, Windows)"), "⇧⌘C"),
    (txt!("Select All"), "⌘A"),
    (txt!("Invert Selection"), "⇧⌘I"),
    (txt!("Show Crosshair"), "⌥⌘X"),
    (txt!("Show Rulers"), "⌘;"),
    (txt!("Show Document"), "⌘/"),
    (txt!("Magnify / Reduce"), "⇧⌘> / ⇧⌘<"),
    (txt!("Zoom In / Out"), "⌘+ / ⌘−"),
    (txt!("Fit to Window"), "⌘0"),
    (txt!("Fixed Lengths"), "⌘L"),
    (txt!("Fixed Angles"), "⌘E"),
    (txt!("Scale…"), "⌘K"),
    (txt!("Bring to Front / Send to Back"), "⌘[ / ⌘]"),
    (txt!("Group / Ungroup"), "⌘G / ⇧⌘G"),
    (txt!("Move selection by 1 pt / 10 pt"), txt!("arrow keys / ⇧ arrow keys")),
    (txt!("Align Left / L-R Centers / Right"), "⌥⇧⌘L / ⌥⇧⌘C / ⌥⇧⌘R"),
    (txt!("Align Top / T-B Centers / Bottom"), "⌥⇧⌘T / ⌥⇧⌘M / ⌥⇧⌘B"),
    (txt!("Distribute Horizontally / Vertically"), "⌥⇧⌘H / ⌥⇧⌘V"),
    (txt!("Rotate…"), "⌘R"),
    (txt!("Rotate 180° Horizontal / Vertical"), "⇧⌘H / ⇧⌘V"),
    (txt!("Clean Up Structure"), "⇧⌘K"),
    (txt!("Convert Name to Structure"), "⇧⌘N"),
    (txt!("Convert Structure to Name"), "⌥⌘N"),
    (txt!("Plain / Bold / Italic / Formula text"), "⌘T / ⌘B / ⌘I / ⌘F"),
    (txt!("Underline text"), "⌘U"),
];

/// The id of the box where caption text is edited.
pub(super) const CAPTION_EDIT: &str = "caption-edit";

const TEXT_SIZES: [f32; 10] = [5.0, 6.0, 7.0, 8.0, 9.0, 10.0, 12.0, 14.0, 18.0, 24.0];

/// The paper with the NMR shifts of common impurities.
const IMPURITIES: &str = "G. R. Fulmer, A. J. M. Miller, N. H. Sherden, H. E. Gottlieb, A. Nudelman, B. M. Stoltz, J. E. Bercaw, K. I. Goldberg, “NMR Chemical Shifts of Trace Impurities: Common Laboratory Solvents, Organics, and Gases in Deuterated Solvents Relevant to the Organometallic Chemist”, Organometallics 2010, 29, 2176–2179.";

/// Colours of the Colors menu: name and colour (None = the foreground colour).
pub(super) const MENU_COLORS: &[(&str, Option<Rgb>)] = &[
    (txt!("Red"), Some([230, 0, 0])),
    (txt!("Yellow"), Some([230, 200, 0])),
    (txt!("Green"), Some([0, 160, 0])),
    (txt!("Cyan"), Some([0, 170, 200])),
    (txt!("Blue"), Some([0, 0, 230])),
    (txt!("Magenta"), Some([200, 0, 200])),
    (txt!("Orange"), Some([235, 130, 0])),
    (txt!("Purple"), Some([130, 40, 180])),
    (txt!("Gray"), Some([120, 120, 120])),
];

#[derive(Clone, Copy)]
pub(super) enum TextStyle {
    Plain,
    Bold,
    Italic,
    Formula,
}

fn recent_file() -> Option<PathBuf> {
    Some(crate::recover::data_dir()?.join("recent.json"))
}

pub(super) fn load_recent() -> Vec<PathBuf> {
    recent_file().and_then(|f| std::fs::read_to_string(f).ok()).and_then(|t| serde_json::from_str(&t).ok()).unwrap_or_default()
}

fn save_recent(list: &[PathBuf]) {
    if let Some(f) = recent_file() {
        if let Some(d) = f.parent() {
            let _ = std::fs::create_dir_all(d);
        }
        let _ = std::fs::write(f, serde_json::to_string(list).unwrap_or_default());
    }
}

/// Choices remembered between runs (settings.json next to the recent files).
#[derive(Default, serde::Serialize, serde::Deserialize)]
pub(super) struct Settings {
    /// Copy puts only the editable object on the clipboard (Windows).
    #[serde(default)]
    pub copy_object: bool,
    /// The interface language chosen in View ▸ Language; none is English.
    #[serde(default)]
    pub language: Option<String>,
    /// "light" or "dark"; none follows the system (Mac).
    #[serde(default)]
    pub appearance: Option<String>,
    /// The language chosen for compound names, used while the interface is in it; none is English.
    #[serde(default)]
    pub name_language: Option<String>,
}

fn settings_file() -> Option<PathBuf> {
    Some(crate::recover::data_dir()?.join("settings.json"))
}

pub(super) fn load_settings() -> Settings {
    settings_file().and_then(|f| std::fs::read_to_string(f).ok()).and_then(|t| serde_json::from_str(&t).ok()).unwrap_or_default()
}

/// The command that brings the English interface back. It is never translated.
pub(super) const BACK_TO_ENGLISH: &str = "Switch to English UI";

fn save_settings(s: &Settings) {
    if let Some(f) = settings_file() {
        if let Some(d) = f.parent() {
            let _ = std::fs::create_dir_all(d);
        }
        let _ = std::fs::write(f, serde_json::to_string_pretty(s).unwrap_or_default());
    }
}


impl App {
    /// Change the language of the interface, now and for the next start.
    pub(super) fn set_language(&mut self, code: Option<&str>, ctx: &egui::Context) {
        lang::choose(code);
        super::setup_fonts(ctx, None);
        save_settings(&Settings { language: code.map(str::to_string), ..load_settings() });
        // The last message is still in the other language.
        self.status(tr("Ready"));
        ctx.request_repaint();
    }

    /// Compound names in the language of the interface, or in English again: a warning first, if
    /// no native speaker has checked them.
    pub(super) fn ask_name_language(&mut self, on: bool) {
        let checked = crate::localname::available().is_some_and(|g| crate::localname::CHECKED.contains(&g.code));
        if on && !checked {
            self.open_dialog_box(Dialog::NameLanguage);
        } else {
            self.set_name_language(on);
        }
    }

    pub(super) fn set_name_language(&mut self, on: bool) {
        let code = crate::localname::available().filter(|_| on).map(|g| g.code.to_string());
        crate::localname::choose(code.as_deref());
        save_settings(&Settings { name_language: code, ..load_settings() });
    }

    pub(super) fn remember_recent(&mut self, p: &std::path::Path) {
        let p = p.canonicalize().unwrap_or_else(|_| p.to_path_buf());
        // Another window may have added files since this one read the list.
        self.recent = load_recent();
        self.recent.retain(|q| *q != p);
        self.recent.insert(0, p.clone());
        self.recent.truncate(10);
        save_recent(&self.recent);
        crate::access::remember(&self.recent, Some(&p));
    }

    pub(super) fn invert_selection(&mut self) {
        let all = self.doc.select_all();
        let inv = |a: &std::collections::BTreeSet<usize>, b: &std::collections::BTreeSet<usize>| a.difference(b).copied().collect();
        self.sel = Selection { atoms: inv(&all.atoms, &self.sel.atoms), arrows: inv(&all.arrows, &self.sel.arrows), captions: inv(&all.captions, &self.sel.captions), shapes: inv(&all.shapes, &self.sel.shapes) };
        if !matches!(self.tool, Tool::Lasso | Tool::Marquee) {
            self.tool = Tool::Marquee;
        }
    }

    /// Insert a structure or drawing from a file into this document.
    pub(super) fn insert_file(&mut self) {
        let f = rfd::FileDialog::new()
            .add_filter(tr("Chemical structures"), &["cdx", "cdxml", "ctp", "mol", "sdf", "rxn", "cml", "smi", "json"])
            .pick_file();
        if let Some(p) = f {
            match read_any(&p) {
                Ok(d) => self.insert_doc(d, &trf!("Inserted {}", file_name(&p))),
                Err(e) => self.status(trf!("Could not read {}: {}", file_name(&p), e)),
            }
        }
    }

    /// Draw a frame (box, brackets…) around the selection.
    pub(super) fn add_frame(&mut self, kind: ShapeKind, ctx: &egui::Context) {
        let sel = self.selection_or_all();
        let Some(b) = arrange::visual_bounds(&self.doc, &sel, ctx).or_else(|| self.doc.bounds_of(Some(&sel))) else {
            self.status(tr("Draw or select something to frame"));
            return;
        };
        let m = BOND_LEN * 0.3;
        let r = b.expand(m);
        self.checkpoint();
        let lk = self.shape_look;
        self.doc.shapes.push(Shape { color: lk.color, width: lk.width, dash: lk.dash, round: lk.round, ..Shape::new(r.min, r.max, kind) });
        self.sel.shapes.insert(self.doc.shapes.len() - 1);
        self.status(tr("Added a frame"));
    }

    /// Bring the selected shapes, arrows and captions in front of the others (or send them behind).
    pub(super) fn restack(&mut self, front: bool) {
        fn reorder<T>(v: &mut Vec<T>, picked: &std::collections::BTreeSet<usize>, front: bool) -> std::collections::BTreeSet<usize> {
            let mut a = Vec::new();
            let mut b = Vec::new();
            for (i, x) in std::mem::take(v).into_iter().enumerate() {
                if picked.contains(&i) { a.push(x) } else { b.push(x) }
            }
            let n = a.len();
            let start = if front { b.len() } else { 0 };
            if front {
                b.extend(a);
                *v = b;
            } else {
                a.extend(b);
                *v = a;
            }
            (start..start + n).collect()
        }
        if self.sel.shapes.is_empty() && self.sel.arrows.is_empty() && self.sel.captions.is_empty() {
            self.status(tr("Select shapes, arrows or text to change their stacking order"));
            return;
        }
        self.checkpoint();
        self.sel.shapes = reorder(&mut self.doc.shapes, &self.sel.shapes, front);
        self.sel.arrows = reorder(&mut self.doc.arrows, &self.sel.arrows, front);
        self.sel.captions = reorder(&mut self.doc.captions, &self.sel.captions, front);
        self.status(if front { tr("Brought to front") } else { tr("Sent to back") });
    }

    /// Object ▸ Group: the selected objects (whole structures) become one group, selected and
    /// moved together. Ungroup takes the selected groups apart.
    pub(super) fn group_selection(&mut self, group: bool) {
        if self.sel.is_empty() {
            self.status(tr("Select the objects to group or ungroup"));
            return;
        }
        let mut sel = self.sel.clone();
        // Whole structures.
        for f in self.doc.fragments() {
            if f.iter().any(|a| sel.atoms.contains(a)) {
                sel.atoms.extend(f);
            }
        }
        if group {
            let pieces = self.doc.fragments().iter().filter(|f| f.iter().any(|a| sel.atoms.contains(a))).count() + sel.arrows.len() + sel.captions.len() + sel.shapes.len();
            if pieces < 2 {
                self.status(tr("Select two or more objects to group"));
                return;
            }
        }
        self.checkpoint();
        let id = if group { self.doc.max_group() + 1 } else { 0 };
        for &i in &sel.atoms {
            self.doc.atoms[i].grouped = id;
        }
        for &i in &sel.arrows {
            self.doc.arrows[i].grouped = id;
        }
        for &i in &sel.captions {
            self.doc.captions[i].grouped = id;
        }
        for &i in &sel.shapes {
            self.doc.shapes[i].grouped = id;
        }
        self.sel = sel;
        self.status(if group { tr("Grouped: the objects are now selected and moved together") } else { tr("Ungrouped") });
    }

    /// The printed size of the first selected atom's label.
    pub(super) fn label_pt(&self) -> Option<f32> {
        let &i = self.sel.atoms.iter().next()?;
        let k = self.doc.style.bond_length.max(1.0) / BOND_LEN;
        Some(self.doc.atoms.get(i)?.label_size(self.doc.style.label_size) * k)
    }

    /// Structure ▸ Atom Label Size: the labels of the selected atoms in points, or (None) as
    /// the document style sets them.
    pub(super) fn set_label_pt(&mut self, pt: Option<f32>) {
        if self.sel.atoms.is_empty() {
            self.status(tr("Select atoms or a structure to change its label size"));
            return;
        }
        self.checkpoint();
        self.set_label_pt_quiet(pt);
    }

    fn set_label_pt_quiet(&mut self, pt: Option<f32>) {
        let k = self.doc.style.bond_length.max(1.0) / BOND_LEN;
        let base = self.doc.style.label_size.max(0.01);
        for &i in &self.sel.atoms {
            if let Some(a) = self.doc.atoms.get_mut(i) {
                a.font = match pt {
                    Some(pt) => (pt / k / (base * a.size.max(0.01))).clamp(0.1, 20.0),
                    None => 1.0,
                };
            }
        }
        self.dirty = true;
    }

    /// Toolbar box for the label size of the selected atoms.
    pub(super) fn label_ribbon(&mut self, ui: &mut egui::Ui) {
        let Some(cur) = self.label_pt() else { return };
        ui.label(tr("Atom labels:"));
        let mut pt = (cur * 10.0).round() / 10.0;
        let r = look::named(ui.add(egui::DragValue::new(&mut pt).range(3.0..=72.0).speed(0.2).suffix(tr(" pt"))), tr("Font size of the labels of the selected atoms")).on_hover_text(tr("Font size of the labels of the selected atoms"));
        if r.changed() {
            if r.drag_started() || !r.dragged() {
                self.checkpoint();
            }
            self.set_label_pt_quiet(Some(pt));
        }
    }

    /// The captions the text settings act on: the one being edited, else the selected ones.
    pub(super) fn text_targets(&self) -> Vec<usize> {
        if let Some(Editing::Caption { idx, .. }) = &self.editing {
            return if *idx < self.doc.captions.len() { vec![*idx] } else { vec![] };
        }
        self.sel.captions.iter().copied().filter(|&i| i < self.doc.captions.len() && self.doc.captions[i].seq.is_none()).collect()
    }

    /// The text settings show the text being edited or selected (its size, style and
    /// alignment), and new text takes them.
    pub(super) fn sync_text_settings(&mut self) {
        let Some(&i) = self.text_targets().first() else { return };
        let c = &self.doc.captions[i];
        self.caption_size = c.size;
        self.caption_bold = c.bold;
        self.caption_italic = c.italic;
        self.caption_formula = c.formula;
        self.caption_align = c.align;
    }

    /// Sub- or superscript, or underline: for the characters selected in the text being
    /// edited, or for all of the selected captions.
    pub(super) fn apply_mark(&mut self, bit: u8, ctx: &egui::Context) {
        let targets = self.text_targets();
        if targets.is_empty() {
            self.status(tr("Select text, or characters in the text being edited"));
            return;
        }
        self.checkpoint();
        if let Some(Editing::Caption { idx, text, .. }) = &self.editing {
            let (idx, text) = (*idx, text.clone());
            let range = egui::TextEdit::load_state(ctx, egui::Id::new(CAPTION_EDIT)).and_then(|s| s.cursor.char_range());
            let (a, b) = range.map(|r| (r.primary.index.0, r.secondary.index.0)).unwrap_or((0, 0));
            let c = &mut self.doc.captions[idx];
            c.set_text(text);
            c.toggle_mark(bit, a, b);
        } else {
            for i in targets {
                self.doc.captions[i].toggle_mark(bit, 0, 0);
            }
        }
        self.dirty = true;
    }

    /// Line up the lines of the selected captions (and of new ones).
    pub(super) fn set_text_align(&mut self, a: crate::doc::TextAlign) {
        self.caption_align = a;
        let targets = self.text_targets();
        if targets.is_empty() {
            return;
        }
        self.checkpoint();
        for i in targets {
            self.doc.captions[i].align = a;
        }
        self.dirty = true;
    }

    /// Text options in the toolbar: size, style, sub- and superscript, underline, alignment.
    pub(super) fn text_ribbon(&mut self, ui: &mut egui::Ui, ctx: &egui::Context) {
        use crate::doc::{MARK_SUB, MARK_SUP, MARK_UNDER, TextAlign};
        let targets = self.text_targets();
        ui.label(tr("Text:"));
        let mut pt = (self.caption_pt() * 10.0).round() / 10.0;
        let r = look::named(ui.add(egui::DragValue::new(&mut pt).range(3.0..=96.0).speed(0.2).suffix(tr(" pt"))), tr("Font size of the selected text and of new text")).on_hover_text(tr("Font size of the selected text and of new text"));
        if r.changed() {
            if r.drag_started() || !r.dragged() {
                self.set_text_size(pt);
            } else {
                // While dragging: one undo step for the whole drag.
                let units = pt * BOND_LEN / self.doc.style.bond_length.max(1.0);
                self.caption_size = units;
                for &i in &targets {
                    self.doc.captions[i].size = units;
                }
            }
            self.dirty = true;
        }
        let toggle = |ui: &mut egui::Ui, on: bool, text: egui::RichText, tip: &str| look::named(ui.selectable_label(on, text), &keys(tip)).on_hover_text(keys(tip)).clicked();
        if toggle(ui, self.caption_bold, egui::RichText::new("B").strong(), tr("Bold (⌘B)")) {
            self.set_text_style(TextStyle::Bold);
        }
        if toggle(ui, self.caption_italic, egui::RichText::new("I").italics(), tr("Italic (⌘I)")) {
            self.set_text_style(TextStyle::Italic);
        }
        // Marks: on when every character of the targets has them.
        let all = |bit: u8| -> bool {
            !targets.is_empty()
                && targets.iter().all(|&i| {
                    let c = &self.doc.captions[i];
                    let n = c.text.chars().count();
                    n > 0 && (0..n).all(|k| c.mark(k) & bit != 0)
                })
        };
        let (u, sub, sup) = (all(MARK_UNDER), all(MARK_SUB), all(MARK_SUP));
        if toggle(ui, u, egui::RichText::new("U").underline(), tr("Underline (⌘U); in text being edited, the selected characters")) {
            self.apply_mark(MARK_UNDER, ctx);
        }
        if toggle(ui, sub, egui::RichText::new("x₂"), tr("Subscript; in text being edited, the selected characters")) {
            self.apply_mark(MARK_SUB, ctx);
        }
        if toggle(ui, sup, egui::RichText::new("x²"), tr("Superscript; in text being edited, the selected characters")) {
            self.apply_mark(MARK_SUP, ctx);
        }
        if toggle(ui, self.caption_formula, egui::RichText::new(trc("text style", "Formula")), tr("Numbers after letters become subscripts (⌘F)")) {
            self.set_text_style(TextStyle::Formula);
        }
        ui.separator();
        for (a, tip) in [(TextAlign::Left, tr("Align left")), (TextAlign::Center, tr("Center")), (TextAlign::Right, tr("Align right")), (TextAlign::Justify, tr("Justify"))] {
            let (resp, painter) = ui.allocate_painter(vec2(24.0, 20.0), Sense::click());
            let on = self.caption_align == a;
            painter.rect_filled(resp.rect, 3.0, look::cell(ui, on, &resp, Color32::TRANSPARENT));
            look::describe(ui, &resp, Role::RadioButton, on, tip);
            let r = resp.rect.shrink2(vec2(5.0, 4.0));
            for (k, frac) in [1.0f32, 0.6, 0.85, 0.5].iter().enumerate() {
                let w = if a == TextAlign::Justify && k < 3 { r.width() } else { r.width() * frac };
                let x0 = match a {
                    TextAlign::Left | TextAlign::Justify => r.min.x,
                    TextAlign::Center => r.center().x - w / 2.0,
                    TextAlign::Right => r.max.x - w,
                };
                let y = r.min.y + k as f32 * r.height() / 3.0;
                painter.line_segment([pos2(x0, y), pos2(x0 + w, y)], Stroke::new(1.3, look::ink(ui)));
            }
            if resp.on_hover_text(tip).clicked() {
                self.set_text_align(a);
            }
        }
    }

    /// Text ▸ Style: change the selected captions and the style of new ones.
    pub(super) fn set_text_style(&mut self, st: TextStyle) {
        match st {
            TextStyle::Plain => {
                self.caption_bold = false;
                self.caption_italic = false;
                self.caption_formula = false;
            }
            TextStyle::Bold => self.caption_bold = !self.caption_bold,
            TextStyle::Italic => self.caption_italic = !self.caption_italic,
            TextStyle::Formula => self.caption_formula = !self.caption_formula,
        }
        let s = self.text_targets();
        if s.is_empty() {
            return;
        }
        self.checkpoint();
        self.dirty = true;
        for i in s {
            let c = &mut self.doc.captions[i];
            match st {
                TextStyle::Plain => {
                    c.bold = false;
                    c.italic = false;
                    c.formula = false;
                }
                TextStyle::Bold => c.bold = self.caption_bold,
                TextStyle::Italic => c.italic = self.caption_italic,
                TextStyle::Formula => c.formula = self.caption_formula,
            }
        }
    }

    /// Text ▸ Size in points (as printed).
    fn set_text_size(&mut self, pt: f32) {
        let units = pt * BOND_LEN / self.doc.style.bond_length.max(1.0);
        self.caption_size = units;
        let s = self.text_targets();
        if !s.is_empty() {
            self.checkpoint();
            self.dirty = true;
            for i in s {
                self.doc.captions[i].size = units;
            }
        }
    }

    fn caption_pt(&self) -> f32 {
        self.caption_size * self.doc.style.bond_length.max(1.0) / BOND_LEN
    }

    /// Pick the arrow drawn next; selected arrows change to it too.
    pub(super) fn set_arrow_kind(&mut self, k: ArrowKind, style: ArrowStyle) {
        self.arrow_kind = k;
        self.arrow_style = style;
        let s = self.sel.arrows.clone();
        if s.is_empty() {
            self.tool = Tool::Arrow;
            return;
        }
        self.checkpoint();
        for i in s {
            let a = &mut self.doc.arrows[i];
            a.kind = k;
            a.style = style;
        }
        self.dirty = true;
    }

    /// Add a caption under the selected structure (or the whole drawing).
    pub(super) fn caption_below(&mut self, text: String, formula: bool, ctx: &egui::Context) {
        let sel = if self.sel.atoms.is_empty() { self.doc.select_all() } else { Selection { atoms: self.sel.atoms.clone(), ..Default::default() } };
        let b = arrange::visual_bounds(&self.doc, &sel, ctx).or_else(|| self.doc.bounds_of(Some(&sel)));
        let size = self.doc.style.caption_size.max(4.0);
        let pos = match b {
            Some(b) => pos2(b.min.x, b.max.y + size * 0.8),
            None => self.view_center(),
        };
        self.checkpoint();
        self.doc.captions.push(Caption { pos, text, size, bold: false, italic: false, serif: self.doc.style.caption_font == crate::doc::LabelFont::Serif, formula, color: None, extra: None, seq: None, align: Default::default(), marks: Vec::new(), grouped: 0 });
        self.sel = Selection { captions: [self.doc.captions.len() - 1].into_iter().collect(), ..Default::default() };
        self.dirty = true;
    }

    pub(super) fn structure_to_name(&mut self, ctx: &egui::Context) {
        let names: Vec<String> = match &self.analysis.salt {
            // Ions drawn apart are one salt, named as the Name ↔ Structure tab shows it.
            Some(s) => vec![s.clone()],
            None => self.analysis.lines.iter().filter_map(|f| f.name.clone()).collect(),
        };
        if names.is_empty() {
            self.status(tr("No name found for this structure (names come from a built-in list and rules for simple compounds)"));
            return;
        }
        let text = names.join("\n");
        let italic = crate::names::italic_positions(&text);
        self.caption_below(text, false, ctx);
        // The "H" of indicated hydrogen in italics: "5-phenyl-2H-tetrazole".
        if let Some(c) = self.doc.captions.last_mut().filter(|_| !italic.is_empty()) {
            let mut m = vec![0u8; c.text.chars().count()];
            for k in italic {
                m[k] = crate::doc::MARK_ITALIC;
            }
            c.marks = m;
        }
        self.status(tr("Added the name under the structure"));
    }

    /// Print: the drawing goes to a PDF that opens in the system viewer, which prints it.
    pub(super) fn print(&mut self, ctx: &egui::Context) {
        if self.doc.is_empty() {
            self.status(tr("Nothing to print"));
            return;
        }
        #[cfg(target_os = "macos")]
        {
            let pdf = export::to_pdf(&self.doc, ctx, self.color_atoms);
            match crate::macapp::print_pdf(&pdf, &self.title) {
                Ok(true) => self.status(tr("Sent to the printer")),
                Ok(false) => {}
                Err(e) => self.problem(tr("The drawing could not be printed.").to_string(), &e),
            }
            return;
        }
        #[allow(unreachable_code)]
        let path = std::env::temp_dir().join(format!("{} print.pdf", APP_NAME));
        if let Err(e) = std::fs::write(&path, export::to_pdf(&self.doc, ctx, self.color_atoms)) {
            self.status(trf!("Could not prepare printing: {}", e));
            return;
        }
        let r = if cfg!(target_os = "macos") {
            std::process::Command::new("open").arg(&path).spawn()
        } else if cfg!(windows) {
            std::process::Command::new("cmd").args(["/C", "start", ""]).arg(&path).spawn()
        } else {
            std::process::Command::new("xdg-open").arg(&path).spawn()
        };
        self.status(match r {
            Ok(_) => tr("Opened the drawing in the system viewer; print from there").to_string(),
            Err(e) => trf!("Could not open the viewer: {}", e),
        });
    }

    fn panel_on(&self, t: Tab) -> bool {
        self.show_panel && self.tab == t
    }

    fn toggle_panel(&mut self, t: Tab) {
        if self.panel_on(t) {
            self.show_panel = false;
        } else {
            self.show_panel = true;
            self.tab = t;
        }
    }

    fn zoom_by(&mut self, k: f32) {
        let c = self.canvas.center();
        self.set_zoom(self.zoom * k, c);
    }

    pub(super) fn menus(&mut self, m: &mut dyn Menu, ctx: &egui::Context) {
        m.sub(tr("File"), &mut |m| {
            if m.item(tr("New Document"), "⌘N") {
                self.new_window(None);
            }
            m.sub(tr("New from Stationery"), &mut |m| {
                for p in styles::PRESETS {
                    if m.button(p.name) {
                        self.new_window(Some(p.name));
                    }
                }
            });
            m.sub(tr("Open Templates"), &mut |m| {
                for (k, c) in crate::templates::all().iter().enumerate() {
                    if m.button(tr(c.name)) {
                        self.template_window = Some(k);
                        self.tool = Tool::Template;
                    }
                }
            });
            if m.item(tr("Open…"), "⌘O") {
                self.open_dialog(ctx);
            }
            m.sub(tr("Open Recent"), &mut |m| {
                if self.recent.is_empty() {
                    m.item_on(false, tr("No recent documents"), "");
                }
                for p in self.recent.clone() {
                    if m.item_tip(true, &file_name(&p), "", &p.display().to_string()) {
                        let now = crate::access::regain(&p);
                        if now != p {
                            // Renamed or moved since: it goes back on the list where it is now.
                            self.recent = load_recent();
                            self.recent.retain(|q| *q != p);
                            save_recent(&self.recent);
                        }
                        self.open_file(now, ctx);
                    }
                }
                m.separator();
                if m.item_on(!self.recent.is_empty(), tr("Clear Menu"), "") {
                    self.recent.clear();
                    save_recent(&self.recent);
                    crate::access::remember(&self.recent, None);
                }
            });
            m.separator();
            if m.item(tr("Close"), "⌘W") {
                self.request_close(ctx);
            }
            if m.item(tr("Save"), "⌘S") {
                self.save(ctx);
            }
            if m.item(tr("Save As…"), "⇧⌘S") {
                self.save_as(ctx);
            }
            m.sub(tr("Export"), &mut |m| {
                let items: [(&str, &str, bool); 18] = [
                    (tr("CDXML document (*.cdxml)"), "cdxml", false),
                    (tr("CDX stationery (*.ctp)"), "ctp", false),
                    (tr("MDL Molfile V2000 (*.mol)"), "mol", false),
                    (tr("MDL Molfile V3000 (*.mol)"), "mol", true),
                    (tr("SDfile (*.sdf)"), "sdf", false),
                    (tr("Reaction Molfile V2000 (*.rxn)"), "rxn", false),
                    (tr("Reaction Molfile V3000 (*.rxn)"), "rxn", true),
                    (tr("Chemical Markup Language (*.cml)"), "cml", false),
                    ("SMILES (*.smi)", "smi", false),
                    (tr("FASTA sequences (*.fasta)"), "fasta", false),
                    ("PDF (*.pdf)", "pdf", false),
                    (tr("Encapsulated PostScript (*.eps)"), "eps", false),
                    ("SVG (*.svg)", "svg", false),
                    ("PNG (*.png)", "png", false),
                    ("JPEG (*.jpg)", "jpg", false),
                    ("GIF (*.gif)", "gif", false),
                    ("TIFF (*.tif)", "tif", false),
                    ("BMP (*.bmp)", "bmp", false),
                ];
                for (label, ext, v3) in items {
                    if m.button(label) {
                        self.export_variant(ctx, label, ext, v3);
                    }
                }
            });
            m.separator();
            if m.button(&tr("Document Settings")) {
                self.show_panel = true;
                self.tab = Tab::Style;
            }
            m.sub(tr("Apply Document Settings from"), &mut |m| {
                self.style_menu(m);
            });
            m.separator();
            if m.button(&tr("List Nicknames")) {
                self.show_nicknames = true;
            }
            m.separator();
            if m.item(tr("Print…"), "⌘P") {
                self.print(ctx);
            }
            if !m.mac_bar() && {
                m.separator();
                m.item(tr("Quit"), "⌘Q")
            } {
                // Every window closes (each asks to save its changes first).
                if self.embedded {
                    ctx.send_viewport_cmd(egui::ViewportCommand::Close);
                } else {
                    self.quit_request = true;
                }
            }
        });
        m.sub(tr("Edit"), &mut |m| {
            if m.item_on(!self.undo.is_empty(), tr("Undo"), "⌘Z") {
                self.do_undo();
            }
            if m.item_on(!self.redo.is_empty(), tr("Redo"), "⇧⌘Z") {
                self.do_redo();
            }
            m.separator();
            let has = !self.sel.is_empty();
            if m.item_on(has, tr("Cut"), "⌘X") {
                self.copy(ctx, true);
            }
            if m.item_on(has, tr("Copy"), "⌘C") {
                self.copy(ctx, false);
            }
            if cfg!(windows) {
                // ⇧⌘C copies the other way from ⌘C.
                let (label, tip) = if self.copy_object {
                    (tr("Copy for Word and Other Programs"), tr("The object with its pictures: Word, PowerPoint and Excel paste an object you can double-click to edit here; programs that can't hold objects (WordCraft, DeckCraft, image editors) paste the picture. LibreOffice pastes a picture."))
                } else {
                    (tr("Copy for LibreOffice"), tr("Only the object, no pictures: LibreOffice (Writer, Calc, Impress, Draw) pastes an object you can double-click to edit here. Word can't paste this copy; use the normal Copy for Word."))
                };
                if m.item_tip(has, label, "⇧⌘C", tip) {
                    self.copy_as(ctx, false, !self.copy_object);
                }
                if m.entry(Entry {
                    label: tr("Copy for LibreOffice by Default"),
                    keys: "",
                    enabled: true,
                    checked: Some(self.copy_object),
                    tip: tr("On: Copy (Ctrl+C) makes the copy for LibreOffice (an object you can double-click to edit here), and Ctrl+Shift+C the copy for Word and other programs. Off: the other way round. Word can't paste the LibreOffice copy. Remembered."),
                    swatch: None,
                }) {
                    self.copy_object = !self.copy_object;
                    save_settings(&Settings { copy_object: self.copy_object, ..load_settings() });
                    self.status(if self.copy_object {
                        tr("Copy now makes the copy for LibreOffice (Ctrl+Shift+C makes the one for Word and other programs)")
                    } else {
                        tr("Copy now makes the copy for Word and other programs (Ctrl+Shift+C makes the one for LibreOffice)")
                    });
                }
            }
            m.sub(tr("Copy As"), &mut |m| {
                // Worked out only when an item is chosen (the Mac menu bar is written down often).
                let part = |a: &App| if a.sel.is_empty() { a.doc.clone() } else { a.doc.extract(&a.sel) };
                if m.button(&"SMILES") {
                    ctx.copy_text(formats::write_smiles_stereo(&part(self)));
                    self.status(tr("Copied SMILES"));
                }
                if m.button(&tr("Molfile")) {
                    ctx.copy_text(formats::write_molfile_v2000(&part(self), ""));
                    self.status(tr("Copied molfile text"));
                }
                if m.button(&tr("CDXML Text")) {
                    let mut p = part(self);
                    p.file = None;
                    ctx.copy_text(cdx::write_cdxml(&p));
                    self.status(tr("Copied CDXML text"));
                }
                if m.button(&tr("Name")) {
                    let n: Vec<String> = self.analysis.lines.iter().filter_map(|f| f.name.clone()).collect();
                    if n.is_empty() {
                        self.status(tr("No name found for this structure"));
                    } else {
                        ctx.copy_text(n.join("\n"));
                        self.status(tr("Copied the name"));
                    }
                }
            });
            if m.item_on(clip::NATIVE || self.clipboard.is_some(), tr("Paste"), "⌘V") {
                self.paste();
            }
            m.sub(tr("Paste Special"), &mut |m| {
                let text = || if clip::NATIVE { clip::read_text() } else { None };
                if m.button(&tr("Structure from Text (SMILES, Molfile, CDXML or Name)")) {
                    match text() {
                        Some(t) => self.paste_text(&t),
                        None => self.status(tr("There is no text on the clipboard")),
                    }
                }
                if m.button(&tr("Text as Caption")) {
                    match text() {
                        Some(t) if !t.trim().is_empty() => {
                            let size = self.caption_size;
                            self.checkpoint();
                            self.doc.captions.push(Caption { pos: self.view_center(), text: t.trim().to_string(), size, bold: false, italic: false, serif: self.doc.style.caption_font == crate::doc::LabelFont::Serif, formula: false, color: None, extra: None, seq: None, align: Default::default(), marks: Vec::new(), grouped: 0 });
                            self.sel = Selection { captions: [self.doc.captions.len() - 1].into_iter().collect(), ..Default::default() };
                        }
                        _ => self.status(tr("There is no text on the clipboard")),
                    }
                }
            });
            if m.item_on(has, tr("Clear"), "⌫") {
                self.checkpoint();
                let s = self.sel.clone();
                self.doc.delete_selection(&s);
                self.sel.clear();
            }
            m.separator();
            if m.item(tr("Select All"), "⌘A") {
                self.sel = self.doc.select_all();
            }
            if m.item(tr("Invert Selection"), "⇧⌘I") {
                self.invert_selection();
            }
            m.separator();
            if m.item_tip(true, tr("Insert File…"), "", tr("Add the drawing from another file to this one (ChemDraw, MOL, SDF, RXN, CML or SMILES)")) {
                self.insert_file();
            }
        });
        m.sub(tr("View"), &mut |m| {
            if m.check(self.show_crosshair, tr("Show Crosshair"), "⌥⌘X") {
                self.show_crosshair = !self.show_crosshair;
            }
            if m.check(self.show_rulers, tr("Show Rulers"), "⌘;") {
                self.show_rulers = !self.show_rulers;
            }
            if m.check(self.show_page, tr("Show Page"), "") {
                self.show_page = !self.show_page;
            }
            if m.check(self.show_grid, tr("Show Grid"), "") {
                self.show_grid = !self.show_grid;
            }
            m.separator();
            if m.item(tr("Actual Size"), "") {
                let c = self.canvas.center();
                self.set_zoom(1.0, c);
            }
            if m.item(tr("Show Document"), "⌘/") {
                if self.show_page {
                    self.fit_pages();
                } else {
                    self.fit_view();
                }
            }
            if m.item(tr("Magnify"), "⇧⌘>") {
                self.zoom_by(2.0);
            }
            if m.item(tr("Reduce"), "⇧⌘<") {
                self.zoom_by(0.5);
            }
            if m.item(tr("Zoom In"), "⌘+") {
                self.zoom_by(1.25);
            }
            if m.item(tr("Zoom Out"), "⌘−") {
                self.zoom_by(0.8);
            }
            m.separator();
            for (t, name) in [
                (Tab::Analysis, tr("Show Analysis Window")),
                (Tab::Properties, tr("Show Chemical Properties Window")),
                (Tab::Info, tr("Show Info Window")),
                (Tab::Elements, tr("Show Periodic Table Window")),
                (Tab::Names, tr("Show Name ↔ Structure Window")),
                (Tab::Sequence, tr("Show Biopolymer Window")),
                (Tab::Nmr, tr("Show NMR Window")),
                (Tab::Style, tr("Show Document Settings")),
            ] {
                if m.check(self.panel_on(t), name, "") {
                    self.toggle_panel(t);
                }
            }
            if m.mac_bar() {
                m.separator();
                let full = ctx.input(|i| i.viewport().fullscreen).unwrap_or(false);
                if m.item(if full { tr("Exit Full Screen") } else { tr("Enter Full Screen") }, "⌃⌘F") {
                    self.toggle_full_screen(ctx);
                }
            }
            m.separator();
            if m.check(self.color_atoms, tr("Color Atoms by Element"), "") {
                self.color_atoms = !self.color_atoms;
            }
            if m.check(self.doc.style.show_carbons, tr("Show Carbon Labels"), "") {
                self.doc.style.show_carbons = !self.doc.style.show_carbons;
            }
            if m.check(self.doc.style.show_warnings, tr("Show Chemical Warnings"), "") {
                self.doc.style.show_warnings = !self.doc.style.show_warnings;
            }
            // Only with a choice to make.
            if !lang::LANGUAGES.is_empty() {
                m.separator();
                m.sub(tr("Language"), &mut |m| {
                    let current = lang::code();
                    if m.check(current == lang::ENGLISH, "English", "") {
                        self.set_language(None, ctx);
                    }
                    for &(code, name, _) in lang::LANGUAGES.iter().filter(|l| lang::can_show(l.0)) {
                        if m.check(current == code, name, "") && current != code {
                            self.ask_language(code, name, ctx);
                        }
                    }
                });
                if crate::localname::available().is_some() {
                    let on = crate::localname::current().is_some();
                    if m.check(on, tr("Compound Names in This Language"), "") {
                        self.ask_name_language(!on);
                    }
                }
                // In English on purpose, for whoever can't read the language in use.
                if lang::code() != lang::ENGLISH && m.item(BACK_TO_ENGLISH, "") {
                    self.set_language(None, ctx);
                }
            }
        });
        m.sub(tr("Object"), &mut |m| {
            if m.check(self.fixed_lengths, tr("Fixed Lengths"), "⌘L") {
                self.fixed_lengths = !self.fixed_lengths;
            }
            if m.check(self.fixed_angles, tr("Fixed Angles"), "⌘E") {
                self.fixed_angles = !self.fixed_angles;
            }
            m.separator();
            if m.item(tr("Scale…"), "⌘K") {
                self.open_dialog_box(Dialog::Scale);
            }
            if m.button(&tr("Center on Page")) {
                let sel = self.selection_or_all();
                if let Some(b) = self.doc.bounds_of(Some(&sel)) {
                    self.checkpoint();
                    let d = self.view_center() - b.center();
                    self.doc.translate(&sel, d);
                }
            }
            m.sub(tr("Add Frame"), &mut |m| {
                for k in [ShapeKind::Brackets, ShapeKind::Parens, ShapeKind::Rect, ShapeKind::RoundRect, ShapeKind::Ellipse] {
                    if m.button(super::shape_name(k)) {
                        self.add_frame(k, ctx);
                    }
                }
            });
            m.separator();
            if m.item(tr("Bring to Front"), "⌘[") {
                self.restack(true);
            }
            if m.item(tr("Send to Back"), "⌘]") {
                self.restack(false);
            }
            m.separator();
            if m.item(trc("verb", "Group"), "⌘G") {
                self.group_selection(true);
            }
            if m.item(tr("Ungroup"), "⇧⌘G") {
                self.group_selection(false);
            }
            m.separator();
            m.sub(tr("Align"), &mut |m| {
                for (e, keys) in [(Edge::Left, "⌥⇧⌘L"), (Edge::CentreX, "⌥⇧⌘C"), (Edge::Right, "⌥⇧⌘R")] {
                    if m.item(e.label(), keys) {
                        self.align(e, ctx);
                    }
                }
                m.separator();
                for (e, keys) in [(Edge::Top, "⌥⇧⌘T"), (Edge::CentreY, "⌥⇧⌘M"), (Edge::Bottom, "⌥⇧⌘B")] {
                    if m.item(e.label(), keys) {
                        self.align(e, ctx);
                    }
                }
            });
            m.sub(tr("Distribute"), &mut |m| {
                for (axis, horizontal, keys) in [(tr("Horizontally"), true, "⌥⇧⌘H"), (tr("Vertically"), false, "⌥⇧⌘V")] {
                    m.sub(axis, &mut |m| {
                        if m.item(tr("Evenly"), keys) {
                            self.distribute(horizontal, None, ctx);
                        }
                        if m.item_tip(true, tr("Gap…"), "", tr("A fixed distance in millimeters between objects")) {
                            self.open_dialog_box(Dialog::Gap { horizontal });
                        }
                    });
                }
            });
            m.separator();
            if m.button(&tr("Flip Horizontal")) {
                self.flip(true);
            }
            if m.button(&tr("Flip Vertical")) {
                self.flip(false);
            }
            if m.item_tip(true, tr("Rotate 180° Horizontal"), "⇧⌘H", tr("Turn over left-to-right, keeping the stereochemistry. A selected part joined by one bond turns about that bond.")) {
                self.rotate_180(true);
            }
            if m.item_tip(true, tr("Rotate 180° Vertical"), "⇧⌘V", tr("Turn over top-to-bottom, keeping the stereochemistry. A selected part joined by one bond turns about that bond.")) {
                self.rotate_180(false);
            }
            if m.item(tr("Rotate…"), "⌘R") {
                self.open_dialog_box(Dialog::Rotate);
            }
            m.sub(tr("Rotate by"), &mut |m| {
                for (label, deg) in [(tr("90° Clockwise"), 90.0f32), (tr("90° Counter-clockwise"), -90.0), (tr("15° Clockwise"), 15.0), (tr("15° Counter-clockwise"), -15.0), ("180°", 180.0)] {
                    if m.button(label) {
                        self.rotate_by(deg);
                    }
                }
            });
        });
        m.sub(tr("Structure"), &mut |m| {
            if m.item(tr("Clean Up Structure"), "⇧⌘K") {
                self.clean_up();
            }
            m.sub(tr("Isotope"), &mut |m| match m.egui() {
                Some(ui) => self.isotope_menu(ui, None),
                None => self.isotope_items(m),
            });
            if m.button(&tr("Expand Label")) {
                self.expand_labels();
            }
            if m.item_tip(true, tr("Add Variable Attachment"), "", tr("For a group on a ring at an unknown place (chlorobenzoic acid): select the ring; an asterisk appears in its middle. Draw a bond from the asterisk with a bond tool and write the group at its end.")) {
                self.add_variable_attachment();
            }
            m.sub(tr("Atom Label Size"), &mut |m| {
                let cur = self.label_pt();
                for pt in TEXT_SIZES {
                    if m.check(cur.is_some_and(|c| (c - pt).abs() < 0.05), &trf!("{} pt", pt), "") {
                        self.set_label_pt(Some(pt));
                    }
                }
                m.separator();
                if m.button(&tr("As in the Document Style")) {
                    self.set_label_pt(None);
                }
                m.note(tr("Applies to the labels of the selected atoms."));
            });
            m.separator();
            if m.item(tr("Convert Name to Structure"), "⇧⌘N") {
                self.tab = Tab::Names;
                self.show_panel = true;
            }
            if m.item(tr("Convert Structure to Name"), "⌥⌘N") {
                self.structure_to_name(ctx);
            }
            if m.button(&tr("Insert SMILES…")) {
                self.tab = Tab::Names;
                self.show_panel = true;
            }
            m.separator();
            if m.button(&tr("Check Structure")) {
                let n = self.analysis.warnings;
                self.status(if n == 0 { tr("No problems found").to_string() } else { trn!(n, "{} atom has too many bonds (marked with a red box)", "{} atoms have too many bonds (marked with red boxes)", n) });
            }
            if m.button(&tr("Analysis")) {
                self.tab = Tab::Analysis;
                self.show_panel = true;
            }
            m.separator();
            if m.button(&tr("Predict ¹H-NMR Shifts")) {
                self.nmr_nucleus = 1;
                self.tab = Tab::Nmr;
                self.show_panel = true;
            }
            if m.button(&tr("Predict ¹³C-NMR Shifts")) {
                self.nmr_nucleus = 13;
                self.tab = Tab::Nmr;
                self.show_panel = true;
            }
            // ¹⁵N only when a nitrogen is marked as ¹⁵N.
            let has_15n = self.doc.atoms.iter().any(|a| a.isotope == 15 && a.el == 7);
            if m.item_tip(has_15n, tr("Predict ¹⁵N-NMR Shifts"), "", if has_15n { "" } else { tr("Mark a nitrogen as ¹⁵N first (right-click ▸ Isotope, or type 15N)") }) {
                self.nmr_nucleus = 15;
                self.tab = Tab::Nmr;
                self.show_panel = true;
            }
            for (n, label) in [(19u8, tr("Predict ¹⁹F-NMR Shifts")), (31, tr("Predict ³¹P-NMR Shifts"))] {
                if m.button(label) {
                    self.nmr_nucleus = n;
                    self.tab = Tab::Nmr;
                    self.show_panel = true;
                }
            }
            if m.button(&tr("Chemical Properties")) {
                self.tab = Tab::Properties;
                self.show_panel = true;
            }
        });
        m.sub(tr("Text"), &mut |m| {
            m.sub(tr("Style"), &mut |m| {
                let plain = !self.caption_bold && !self.caption_italic && !self.caption_formula;
                for (st, on, name, keys) in [
                    (TextStyle::Plain, plain, tr("Plain"), "⌘T"),
                    (TextStyle::Bold, self.caption_bold, tr("Bold"), "⌘B"),
                    (TextStyle::Italic, self.caption_italic, tr("Italic"), "⌘I"),
                    (TextStyle::Formula, self.caption_formula, trc("text style", "Formula"), "⌘F"),
                ] {
                    if m.check(on, name, keys) {
                        self.set_text_style(st);
                    }
                }
            });
            m.sub(tr("Underline, Sub- and Superscript"), &mut |m| {
                for (bit, name, k) in [(crate::doc::MARK_UNDER, tr("Underline"), "⌘U"), (crate::doc::MARK_SUB, tr("Subscript"), ""), (crate::doc::MARK_SUP, tr("Superscript"), "")] {
                    if m.check(false, name, k) {
                        self.apply_mark(bit, ctx);
                    }
                }
            });
            m.sub(tr("Alignment"), &mut |m| {
                for (a, name) in [(crate::doc::TextAlign::Left, tr("Left")), (crate::doc::TextAlign::Center, tr("Center")), (crate::doc::TextAlign::Right, tr("Right")), (crate::doc::TextAlign::Justify, tr("Justified"))] {
                    if m.check(self.caption_align == a, name, "") {
                        self.set_text_align(a);
                    }
                }
            });
            m.sub(tr("Size"), &mut |m| {
                let cur = self.caption_pt();
                for pt in TEXT_SIZES {
                    if m.check((cur - pt).abs() < 0.05, &trf!("{} pt", pt), "") {
                        self.set_text_size(pt);
                    }
                }
            });
            m.separator();
            m.note(tr("Applies to the selected captions and to new ones; underline and sub- and superscript also to the characters selected in text being edited."));
        });
        m.sub(tr("Curves"), &mut |m| {
            for (k, name) in [
                (ArrowKind::Reaction, tr("Reaction Arrow")),
                (ArrowKind::Equilibrium, tr("Equilibrium Arrow")),
                (ArrowKind::Retro, tr("Retrosynthetic Arrow")),
                (ArrowKind::Resonance, tr("Resonance Arrow")),
                (ArrowKind::Curved, tr("Curved Arrow")),
                (ArrowKind::Dashed, tr("Dashed Arrow")),
                (ArrowKind::NoGo, tr("No-Go Arrow")),
                (ArrowKind::Line, tr("Plain Line")),
            ] {
                if m.check(self.arrow_kind == k && self.arrow_style.is_default(), name, "") {
                    self.set_arrow_kind(k, ArrowStyle::default());
                }
            }
            m.separator();
            if m.button(&tr("All Arrow Styles…")) {
                self.arrow_menu = true;
                self.arrow_menu_fresh = true;
                self.arrow_menu_at = self.canvas.min + vec2(8.0, 8.0);
            }
            m.separator();
            m.note(tr("Changes the selected arrows, or picks the arrow drawn next."));
        });
        m.sub(tr("Colors"), &mut |m| {
            if m.button(&tr("Foreground (Black)")) {
                self.apply_color(None);
            }
            m.separator();
            for (name, c) in MENU_COLORS {
                let col = c.map(|c| Color32::from_rgb(c[0], c[1], c[2])).unwrap_or(Color32::BLACK);
                if m.entry(Entry { label: tr(name), keys: "", enabled: true, checked: None, tip: "", swatch: Some(col) }) {
                    self.apply_color(*c);
                }
            }
            m.separator();
            if m.button(&tr("Other…")) {
                self.open_color_window();
            }
            if m.check(self.color_atoms, tr("By Element"), "") {
                self.color_atoms = !self.color_atoms;
            }
        });
        m.sub(tr("Help"), &mut |m| {
            if m.button(&tr("Hot Keys Cheat Sheet")) {
                self.tab = Tab::Help;
                self.show_panel = true;
            }
            if m.button(&tr("Shortcuts Cheat Sheet")) {
                self.show_shortcuts = true;
            }
            if m.button(tr("NMR Shifts of Impurities")) {
                self.show_impurities = true;
            }
            m.separator();
            for (name, url) in [(tr("User Manual"), super::MANUAL_URL), (tr("Support"), super::SUPPORT_URL), (tr("Privacy Policy"), super::PRIVACY_URL)] {
                if m.item_tip(true, name, "", tr("Opens in your web browser")) {
                    ctx.open_url(egui::OpenUrl::new_tab(url));
                }
            }
            if !m.mac_bar() && {
                m.separator();
                m.button(&trf!("About {}", APP_NAME))
            } {
                self.show_about = true;
            }
        });
    }

    /// Switch the language, after a warning if nobody has checked the translation.
    fn ask_language(&mut self, code: &'static str, name: &'static str, ctx: &egui::Context) {
        if lang::CHECKED.contains(&code) {
            self.set_language(Some(code), ctx);
        } else {
            // The warning shows the language's own name.
            super::setup_fonts(ctx, Some(code));
            self.open_dialog_box(Dialog::Language { code, name });
        }
    }

    /// Formula ▸ Settings… (Mac): what stays the same from one document to the next.
    pub(super) fn settings_window(&mut self, ctx: &egui::Context) {
        if !self.show_settings {
            return;
        }
        let mut open = true;
        egui::Window::new(tr("Settings")).open(&mut open).collapsible(false).resizable(false).pivot(egui::Align2::CENTER_CENTER).default_pos(ctx.content_rect().center()).show(ctx, |ui| {
            let saved = load_settings();
            egui::Grid::new("settings").num_columns(2).spacing(vec2(12.0, 10.0)).show(ui, |ui| {
                ui.label(tr("Appearance:"));
                ui.horizontal(|ui| {
                    for (code, name) in [(None, tr("Same as the Mac")), (Some("light"), tr("Light")), (Some("dark"), tr("Dark"))] {
                        if ui.radio(saved.appearance.as_deref() == code, name).clicked() {
                            look::set_appearance(ctx, code);
                            save_settings(&Settings { appearance: code.map(str::to_string), ..load_settings() });
                        }
                    }
                });
                ui.end_row();
                ui.label(tr("Language:"));
                let current = lang::code();
                let shown = lang::LANGUAGES.iter().find(|l| l.0 == current).map_or("English", |l| l.1);
                egui::ComboBox::from_id_salt("settings-language").selected_text(shown).show_ui(ui, |ui| {
                    if ui.selectable_label(current == lang::ENGLISH, "English").clicked() {
                        self.set_language(None, ctx);
                    }
                    for &(code, name, _) in lang::LANGUAGES.iter().filter(|l| lang::can_show(l.0)) {
                        if ui.selectable_label(current == code, name).clicked() && current != code {
                            self.ask_language(code, name, ctx);
                        }
                    }
                });
                ui.end_row();
            });
            ui.add_space(4.0);
            ui.label(egui::RichText::new(tr("The page itself keeps the colors of the document.")).size(11.0).color(look::muted(ui)));
        });
        if ctx.input(|i| i.key_pressed(Key::Escape)) && self.dialog.is_none() {
            open = false;
        }
        self.show_settings = open;
    }

    /// Small windows opened from the menus: shortcuts, nicknames, property report.
    pub(super) fn extra_windows(&mut self, ctx: &egui::Context) {
        if self.show_shortcuts {
            let mut open = true;
            egui::Window::new(tr("Shortcuts Cheat Sheet")).open(&mut open).default_width(420.0).show(ctx, |ui| {
                egui::ScrollArea::vertical().max_height(480.0).show(ui, |ui| {
                    egui::Grid::new("sc").striped(true).num_columns(2).show(ui, |ui| {
                        // The copy for LibreOffice exists only on Windows.
                        for (a, k) in SHORTCUTS.iter().filter(|s| cfg!(windows) || !s.0.starts_with("Copy for LibreOffice")) {
                            ui.label(super::keys(tr(a)));
                            ui.label(egui::RichText::new(super::keys(tr(k))).monospace());
                            ui.end_row();
                        }
                    });
                });
            });
            self.show_shortcuts = open;
        }
        if self.show_impurities {
            let mut open = true;
            egui::Window::new(tr("NMR Shifts of Impurities")).open(&mut open).default_pos(self.canvas.min + vec2(24.0, 24.0)).default_width(400.0).show(ctx, |ui| {
                ui.label(tr("Leftover solvents, water, grease and other common impurities give known peaks in ¹H and ¹³C spectra. This paper lists them in 12 deuterated solvents, CDCl₃, DMSO-d₆ and CD₂Cl₂ among them:"));
                ui.add_space(4.0);
                ui.label(IMPURITIES);
                ui.add_space(4.0);
                ui.hyperlink_to(tr("The paper at the publisher (ACS)"), "https://doi.org/10.1021/om100106e");
                ui.hyperlink_to(tr("Its tables, also sorted by shift (free PDF at the Caltech library)"), "https://authors.library.caltech.edu/records/q3m5b-fec90");
                ui.add_space(4.0);
                ui.label(egui::RichText::new(tr("The links open in your web browser. The tables belong to the publisher, so they are not copied into Formula.")).size(11.0).color(look::muted(ui)));
            });
            self.show_impurities = open;
        }
        if self.show_nicknames {
            let mut open = true;
            let mut insert = None;
            egui::Window::new(tr("Nicknames")).open(&mut open).default_width(340.0).show(ctx, |ui| {
                ui.label(tr("Click an atom with the Text tool and type a nickname. Some also have a hot key: press it over an atom. Click a nickname below to add it to the drawing."));
                egui::ScrollArea::vertical().max_height(420.0).show(ui, |ui| {
                    egui::Grid::new("nn").striped(true).num_columns(2).show(ui, |ui| {
                        ui.label(egui::RichText::new(tr("Nickname")).strong());
                        ui.label(egui::RichText::new(tr("Formula")).strong());
                        ui.end_row();
                        for (names, smi) in crate::labels::GROUPS {
                            ui.horizontal(|ui| {
                                for n in *names {
                                    if ui.link(*n).clicked() {
                                        insert = Some((*n, *smi));
                                    }
                                }
                            });
                            ui.label(crate::labels::group_formula(names[0]).map(|f| chem::formula_string(f, 0)).unwrap_or_default());
                            ui.end_row();
                        }
                    });
                });
            });
            self.show_nicknames = open;
            if let Some((n, smi)) = insert {
                if let Ok(d) = formats::parse_smiles(smi) {
                    self.insert_doc(d, &trf!("Inserted {}", n));
                }
            }
        }
        if self.show_report {
            let text = self.properties_report();
            let mut open = true;
            egui::Window::new(tr("Chemical Properties Report")).open(&mut open).default_width(420.0).show(ctx, |ui| {
                let mut t = text.clone();
                ui.add(egui::TextEdit::multiline(&mut t).font(egui::TextStyle::Monospace).desired_width(f32::INFINITY).desired_rows(16));
                if ui.button(tr("Copy")).clicked() {
                    ctx.copy_text(text.clone());
                    self.status(tr("Copied the report"));
                }
            });
            self.show_report = open;
        }
    }
}
