//! Drawing a document, either on screen (egui) or into an SVG file.

use crate::chem;
use crate::doc::*;
use crate::elements;
use crate::labels;
use crate::lettering::{self, Ink};
use egui::{Color32, Pos2, Rect, Vec2, pos2, vec2};
use std::cell::OnceCell;
use std::collections::HashSet;

#[derive(Clone, Copy, PartialEq)]
pub enum Face {
    Regular,
    Bold,
    Italic,
    Serif,
    SerifBold,
    /// Fixed width, for sequences.
    Mono,
}

/// Face for atom labels in a style.
pub fn label_face(st: &Style) -> Face {
    match (st.label_font, st.label_bold) {
        (LabelFont::Sans, false) => Face::Regular,
        (LabelFont::Sans, true) => Face::Bold,
        (LabelFont::Serif, false) => Face::Serif,
        (LabelFont::Serif, true) => Face::SerifBold,
    }
}

pub trait Canvas {
    fn line(&mut self, a: Pos2, b: Pos2, w: f32, c: Color32);
    fn polyline(&mut self, pts: &[Pos2], w: f32, c: Color32);
    fn poly(&mut self, pts: &[Pos2], fill: Color32);
    fn circle(&mut self, c: Pos2, r: f32, fill: Option<Color32>, stroke: Option<(f32, Color32)>);
    fn rect(&mut self, r: Rect, w: f32, c: Color32, rounding: f32);
    fn ellipse(&mut self, r: Rect, w: f32, c: Color32);
    /// Text with its top-left corner at `pos`.
    fn text(&mut self, pos: Pos2, s: &str, size: f32, c: Color32, face: Face);
    fn measure(&mut self, s: &str, size: f32, face: Face) -> Vec2;

    fn dashed(&mut self, a: Pos2, b: Pos2, w: f32, c: Color32, dash: f32, gap: f32) {
        let d = b - a;
        let len = d.length();
        if len < 1e-3 {
            return;
        }
        let dir = d / len;
        let mut t = 0.0;
        while t < len {
            let e = (t + dash).min(len);
            self.line(a + dir * t, a + dir * e, w, c);
            t = e + gap;
        }
    }
}

/// A canvas that leaves a gap along the bonds that pass over what is drawn on it: the sides of a
/// ring that the bond of a variable attachment crosses (IUPAC 2008, GR-9.4).
struct Cut<'a> {
    inner: &'a mut dyn Canvas,
    over: Vec<(Pos2, Pos2)>,
    half: f32,
}

impl Canvas for Cut<'_> {
    fn line(&mut self, a: Pos2, b: Pos2, w: f32, c: Color32) {
        let d = b - a;
        // The parts of the line, as fractions of it, that lie under a bond.
        let mut gaps: Vec<(f32, f32)> = self
            .over
            .iter()
            .filter_map(|&(p, q)| {
                let v = (q - p).normalized();
                let off = |x: Pos2| (x - p).x * v.y - (x - p).y * v.x;
                let (f0, f1) = (off(a), off(b));
                if (f1 - f0).abs() < 1e-4 {
                    return None;
                }
                let (t1, t2) = ((-self.half - f0) / (f1 - f0), (self.half - f0) / (f1 - f0));
                let along = (a + d * (-f0 / (f1 - f0)) - p).dot(v);
                (along > 0.0 && along < (q - p).length()).then_some((t1.min(t2), t1.max(t2)))
            })
            .collect();
        gaps.sort_by(|x, y| x.0.total_cmp(&y.0));
        let mut from = 0.0f32;
        for (s, e) in gaps {
            if s > from && from < 1.0 {
                self.inner.line(a + d * from, a + d * s.min(1.0), w, c);
            }
            from = from.max(e);
        }
        if from < 1.0 {
            self.inner.line(a + d * from, b, w, c);
        }
    }
    fn polyline(&mut self, pts: &[Pos2], w: f32, c: Color32) {
        for p in pts.windows(2) {
            self.line(p[0], p[1], w, c);
        }
    }
    fn poly(&mut self, pts: &[Pos2], fill: Color32) {
        self.inner.poly(pts, fill);
    }
    fn circle(&mut self, c: Pos2, r: f32, fill: Option<Color32>, stroke: Option<(f32, Color32)>) {
        self.inner.circle(c, r, fill, stroke);
    }
    fn rect(&mut self, r: Rect, w: f32, c: Color32, rounding: f32) {
        self.inner.rect(r, w, c, rounding);
    }
    fn ellipse(&mut self, r: Rect, w: f32, c: Color32) {
        self.inner.ellipse(r, w, c);
    }
    fn text(&mut self, pos: Pos2, s: &str, size: f32, c: Color32, face: Face) {
        self.inner.text(pos, s, size, c, face);
    }
    fn measure(&mut self, s: &str, size: f32, face: Face) -> Vec2 {
        self.inner.measure(s, size, face)
    }
}

/// The asterisk at the point of a variable attachment, with its middle at the point.
pub fn draw_star(at: Pos2, size: f32, cv: &mut dyn Canvas, w: f32, c: Color32) {
    let r = STAR_REACH * size;
    for k in 0..3 {
        let v = crate::doc::rot(vec2(0.0, r), k as f32 * std::f32::consts::FRAC_PI_3);
        cv.line(at - v, at + v, w, c);
    }
}

/// Half the height of that asterisk.
pub const STAR_REACH: f32 = BOND_LEN * 0.15;

pub fn rgb(c: Option<Rgb>, default: Color32) -> Color32 {
    match c {
        // Black follows the drawing colour, so it stays visible on a dark background.
        Some([0, 0, 0]) => default,
        Some(c) => Color32::from_rgb(c[0], c[1], c[2]),
        None => default,
    }
}

pub fn element_color(z: u8) -> Color32 {
    match z {
        7 => Color32::from_rgb(30, 60, 220),
        8 => Color32::from_rgb(220, 20, 20),
        9 | 17 => Color32::from_rgb(20, 150, 40),
        35 => Color32::from_rgb(150, 40, 30),
        53 => Color32::from_rgb(120, 20, 160),
        15 => Color32::from_rgb(230, 120, 0),
        16 => Color32::from_rgb(190, 160, 0),
        5 => Color32::from_rgb(200, 110, 90),
        14 => Color32::from_rgb(140, 120, 90),
        _ => Color32::BLACK,
    }
}

#[derive(Clone, Copy, PartialEq)]
enum PartKind {
    Normal,
    Sub,
    Sup,
    /// The place of a radical dot, which is drawn, not written.
    Dot,
}

struct Part {
    text: String,
    kind: PartKind,
    mark: Option<AtomMark>,
}

pub struct RenderOpts {
    pub color_atoms: bool,
    pub warnings: bool,
    /// A caption not drawn: the one being edited, which its editor shows.
    pub hide_caption: Option<usize>,
}

/// Measured label for an atom: where its parts go and how big the box around the symbol is.
pub struct LabelLayout {
    pieces: Vec<(Pos2, String, f32)>, // top-left, text, size
    pub symbol_box: Rect,
    pub full_box: Rect,
    /// Where the charge sign and isotope number are drawn (they can be dragged).
    pub marks: Vec<(AtomMark, Rect)>,
    /// Centre of the radical dot, which follows the symbol and its hydrogens, raised.
    pub radical: Option<Pos2>,
    /// The raised marks (charge, dot) after the symbol: a double or triple bond leaving on
    /// that side stops short of them.
    raised: Option<Rect>,
    /// The line of a group label, which no bond runs through.
    line: Option<Rect>,
    /// Where the second bond of a label between two others leads: the middle of its last symbol
    /// (GR-2.3.2), "CONH": the nitrogen.
    tail: Option<Pos2>,
    /// The letters as drawn, and which of them are the symbol the bonds point at (first and
    /// one past the last), for the styles with `lettering`.
    letters: Vec<Ink>,
    core: (usize, usize),
    /// The mass number before the symbol, which a bond may run close under.
    number: Vec<Ink>,
    /// The signs, until they have found their place.
    sign: Option<Signs>,
    /// How far the charge sign stands from its usual place, which a bond took.
    pub moved: Vec2,
}

pub fn shows_label(doc: &Doc, i: usize) -> bool {
    let a = &doc.atoms[i];
    if crate::variable::is_point(doc, i) {
        return false;
    }
    a.label.is_some()
        || a.show
        || a.el != elements::C
        || a.isotope != 0
        || doc.degree(i) == 0
        || doc.style.show_carbons
        || (doc.style.show_terminal_carbons && doc.degree(i) == 1)
        || carbon_needs_label(doc, i)
}

/// Carbons that are written out even in a skeletal drawing (IUPAC 2008, GR-2.1.2): the middle
/// carbon of two double bonds in a line, which would otherwise read as one long double bond,
/// and a charged carbon at the end of a bond, where the sign would hang at a bare line end.
/// (The carbons of ethane, ethene and ethyne are written out by `chem::layout`, in drawings
/// Formula makes itself: a single bond drawn by hand is the start of something larger.)
fn carbon_needs_label(doc: &Doc, i: usize) -> bool {
    let (mut deg, mut doubles) = (0, 0);
    for b in &doc.bonds {
        if b.a == i || b.b == i {
            deg += 1;
            if b.order == 2 {
                doubles += 1;
            }
        }
    }
    match deg {
        2 => doubles == 2,
        1 => doc.atoms[i].charge != 0,
        _ => false,
    }
}

/// Where the hydrogens of an atom's symbol are written.
#[derive(Clone, Copy, PartialEq)]
enum HSide {
    Right,
    Left,
    Above,
    Below,
}

/// The side for the hydrogens: after the symbol, before it when the bonds leave to the right,
/// and on a line of their own above or below when bonds leave to both sides (IUPAC 2008,
/// GR-2.1.6 and GR-2.1.7). An atom on its own writes the hydrogens first where a formula does
/// (H2O, HCl), not for an anion (OH−).
fn h_side(doc: &Doc, i: usize) -> HSide {
    let a = &doc.atoms[i];
    let dirs: Vec<Vec2> = doc.neighbors(i).iter().map(|&n| (doc.atoms[n].pos - a.pos).normalized()).filter(|v| v.length() > 0.5).collect();
    if dirs.is_empty() {
        let first = matches!(a.el, 8 | 16 | 34 | 52 | 9 | 17 | 35 | 53) && a.charge >= 0 && doc.degree(i) == 0;
        return if first { HSide::Left } else { HSide::Right };
    }
    let dx: f32 = doc.neighbors(i).iter().map(|&n| doc.atoms[n].pos.x - a.pos.x).sum();
    let usual = if dx > 1.0 { HSide::Left } else { HSide::Right };
    if dirs.len() < 2 {
        return usual;
    }
    let blocked = |v: Vec2, limit: f32| dirs.iter().any(|d| d.dot(v) > limit);
    let (right, left) = (vec2(1.0, 0.0), vec2(-1.0, 0.0));
    let (first, second) = if usual == HSide::Left { ((HSide::Left, left), (HSide::Right, right)) } else { ((HSide::Right, right), (HSide::Left, left)) };
    if !blocked(first.1, 0.5) {
        return first.0;
    }
    if !blocked(second.1, 0.5) {
        return second.0;
    }
    let sum: Vec2 = dirs.iter().copied().fold(Vec2::ZERO, |s, v| s + v);
    let (up, down) = ((HSide::Above, vec2(0.0, -1.0)), (HSide::Below, vec2(0.0, 1.0)));
    let (first, second) = if sum.y > 0.0 { (up, down) } else { (down, up) };
    if !blocked(first.1, 0.6) {
        return first.0;
    }
    if !blocked(second.1, 0.6) {
        return second.0;
    }
    usual
}

/// The parts of a label in a line, the part the bonds point at, and the hydrogens written on
/// a line of their own.
struct LabelParts {
    parts: Vec<Part>,
    /// The symbol the bonds point at: first part and one past the last.
    anchor: (usize, usize),
    /// Hydrogens above (true) or below the symbol.
    stack: Option<(Vec<Part>, bool)>,
    /// The bonds point at one letter of a two-letter symbol: its first (false) or its last.
    letter: Option<bool>,
    /// The part the second bond of a label between two others points at.
    tail: Option<usize>,
    /// Written from the bond to the left: "H3N", "HOOC".
    reversed: bool,
}

fn label_parts(doc: &Doc, i: usize) -> LabelParts {
    let a = &doc.atoms[i];
    let mut stack = None;
    let mut letter = None;
    let p = a.pos;
    let dx: f32 = doc.neighbors(i).iter().map(|&n| doc.atoms[n].pos.x - p.x).sum();
    let attach_right = dx > 1.0;
    let mut parts = Vec::new();
    let (s, e);
    let mut tail = None;
    let mut reversed = false;
    if let Some(l) = &a.label {
        // (A label between two others is read from left to right.)
        let spans = labels::spans(doc, i);
        reversed = labels::bond_on_right(doc, i) && !spans;
        match labels::shown(l, labels::bond_on_right(doc, i) && !spans) {
            Some((toks, anchor_tok)) => {
                let mut anchor = (0, 0);
                let last = toks.iter().rposition(|t| t.text != "H" && matches!(t.kind, labels::Kind::Element | labels::Kind::Group));
                for (k, t) in toks.iter().enumerate() {
                    if k == anchor_tok {
                        anchor.0 = parts.len();
                    }
                    if spans && Some(k) == last {
                        tail = Some(parts.len());
                    }
                    parts.push(Part { text: t.text.clone(), kind: PartKind::Normal, mark: None });
                    if k == anchor_tok {
                        anchor.1 = parts.len();
                    }
                    if t.count > 1 || (t.text == ")" && t.count > 1) {
                        parts.push(Part { text: t.count.to_string(), kind: PartKind::Sub, mark: None });
                    }
                }
                s = anchor.0;
                e = anchor.1;
            }
            _ => {
                parts.push(Part { text: l.clone(), kind: PartKind::Normal, mark: None });
                s = 0;
                e = 1;
            }
        }
    } else {
        let sym = elements::symbol(a.el).to_string();
        let h = if doc.style.hide_implicit_h { 0 } else { doc.implicit_h(i) };
        let side = if h > 0 { h_side(doc, i) } else if attach_right && doc.degree(i) > 0 { HSide::Left } else { HSide::Right };
        let h_left = side == HSide::Left;
        reversed = h_left && h > 0 && doc.degree(i) > 0;
        if matches!(side, HSide::Above | HSide::Below) {
            let mut line = vec![Part { text: "H".into(), kind: PartKind::Normal, mark: None }];
            if h > 1 {
                line.push(Part { text: h.to_string(), kind: PartKind::Sub, mark: None });
            }
            stack = Some((line, side == HSide::Above));
        }
        // A two-letter symbol at the end of a bond: the bond points at the letter next to it.
        if sym.chars().count() == 2 && doc.degree(i) == 1 {
            letter = Some(attach_right);
        }
        if a.isotope != 0 && !h_left {
            parts.push(Part { text: a.isotope.to_string(), kind: PartKind::Sup, mark: Some(AtomMark::Isotope) });
        }
        if h_left && h > 0 {
            parts.push(Part { text: "H".into(), kind: PartKind::Normal, mark: None });
            if h > 1 {
                parts.push(Part { text: h.to_string(), kind: PartKind::Sub, mark: None });
            }
        }
        if a.isotope != 0 && h_left {
            parts.push(Part { text: a.isotope.to_string(), kind: PartKind::Sup, mark: Some(AtomMark::Isotope) });
        }
        s = parts.len();
        parts.push(Part { text: sym, kind: PartKind::Normal, mark: None });
        e = parts.len();
        if side == HSide::Right && h > 0 {
            parts.push(Part { text: "H".into(), kind: PartKind::Normal, mark: None });
            if h > 1 {
                parts.push(Part { text: h.to_string(), kind: PartKind::Sub, mark: None });
            }
        }
    }
    // The radical dot follows the symbol and its hydrogens, raised, and the charge follows
    // the dot (IUPAC 2008, GR-5.3 and GR-5.5); two unpaired electrons are "2•", since two
    // dots side by side would read as a lone pair.
    if a.radical != 0 {
        if a.radical > 1 {
            parts.push(Part { text: a.radical.to_string(), kind: PartKind::Sup, mark: None });
        }
        parts.push(Part { text: String::new(), kind: PartKind::Dot, mark: None });
    }
    if a.charge != 0 {
        let mut t = String::new();
        if a.charge.abs() > 1 {
            t.push_str(&a.charge.abs().to_string());
        }
        t.push(if a.charge > 0 { '+' } else { '−' });
        parts.push(Part { text: t, kind: PartKind::Sup, mark: Some(AtomMark::Charge) });
    }
    LabelParts { parts, anchor: (s, e), stack, letter, tail, reversed }
}

/// Where an atom's radical dot goes: straight out from the atom on the side away from its
/// bonds (as the original places it: N• of N=O sits to the left of the N), clear of any H or
/// charge written next to the symbol. Returns the centre of the dot (or of the pair).
pub fn radical_spot(doc: &Doc, i: usize, lab: Option<&LabelLayout>) -> (Pos2, Vec2) {
    // Beside a written symbol the dot has its place in the label.
    if let Some(p) = lab.and_then(|l| l.radical) {
        return (p, vec2(0.71, -0.71));
    }
    let a = &doc.atoms[i];
    let size = a.label_size(doc.style.label_size);
    let bonds: Vec<Vec2> = doc.neighbors(i).iter().map(|&n| (doc.atoms[n].pos - a.pos).normalized()).filter(|v| v.length() > 0.5).collect();
    let mut cands: Vec<Vec2> = Vec::new();
    let sum: Vec2 = bonds.iter().copied().fold(Vec2::ZERO, |s, v| s + v);
    if sum.length() > 0.3 {
        cands.push(-sum.normalized());
    }
    cands.extend([vec2(0.0, -1.0), vec2(0.0, 1.0), vec2(-1.0, 0.0), vec2(1.0, 0.0), vec2(0.71, -0.71), vec2(-0.71, -0.71)]);
    let gap = size * 0.25;
    let place = |d: Vec2| -> Pos2 {
        match lab {
            Some(l) => {
                // Just beyond the symbol's box in that direction.
                let hw = l.symbol_box.width() / 2.0;
                let hh = l.symbol_box.height() / 2.0;
                let tx = if d.x.abs() > 1e-4 { hw / d.x.abs() } else { f32::MAX };
                let ty = if d.y.abs() > 1e-4 { hh / d.y.abs() } else { f32::MAX };
                a.pos + d * (tx.min(ty) + gap)
            }
            None => a.pos + d * size * 0.45,
        }
    };
    for d in &cands {
        // Keep away from bonds…
        if bonds.iter().any(|b| b.dot(*d) > 0.64) {
            continue;
        }
        let p = place(*d);
        // …and from H, counts and charges written beside the symbol.
        if let Some(l) = lab {
            let others = l.full_box.width() > l.symbol_box.width() + 1.0;
            if others && l.full_box.expand(size * 0.08).contains(p) && !l.symbol_box.expand(gap * 0.9).contains(p) {
                continue;
            }
        }
        return (p, *d);
    }
    (place(vec2(0.0, -1.0)), vec2(0.0, -1.0))
}

/// Draw one dot (doublet) or two side by side (triplet / diradical).
fn draw_radical(doc: &Doc, i: usize, lab: Option<&LabelLayout>, cv: &mut dyn Canvas, col: Color32) {
    let n = doc.atoms[i].radical;
    if n == 0 {
        return;
    }
    let (c, d) = radical_spot(doc, i, lab);
    let r = doc.atoms[i].label_size(doc.style.label_size) * 0.09;
    if n == 1 || lab.is_some_and(|l| l.radical.is_some()) {
        cv.circle(c, r, Some(col), None);
    } else {
        // Two unpaired electrons on a carbon that is not written: the dots stand well apart,
        // so they are not taken for a lone pair.
        let across = vec2(-d.y, d.x) * r * 3.2;
        cv.circle(c + across, r, Some(col), None);
        cv.circle(c - across, r, Some(col), None);
    }
}

pub fn layout_label(doc: &Doc, i: usize, cv: &mut dyn Canvas) -> LabelLayout {
    layout_beside(doc, i, cv, &OnceCell::new(), 2)
}

/// The boxes of the letters and signs of an atom's label, measured without a window.
pub(crate) fn letter_boxes(doc: &Doc, i: usize, rings: &OnceCell<Vec<Vec<usize>>>) -> Vec<Rect> {
    let l = layout_beside(doc, i, &mut lettering::Ruler, rings, 2);
    l.letters.iter().map(|k| k.at).chain(l.marks.iter().map(|m| m.1)).collect()
}

/// The rings of a drawing, looked for once and only when a label needs them.
type Rings = OnceCell<Vec<Vec<usize>>>;

/// A label with its signs beside those of the atoms written before it (looking `deep` atoms
/// back: their places depend on others in turn).
fn layout_beside(doc: &Doc, i: usize, cv: &mut dyn Canvas, rings: &Rings, deep: usize) -> LabelLayout {
    let mut l = layout_parts(doc, i, cv);
    if let Some(sign) = l.sign.take() {
        place_sign(doc, i, sign, &mut l, cv, rings, deep);
    }
    l
}

/// The charge sign and the radical dot of a label, at their usual place: their pieces, the box
/// of their ink, and how the label is written.
struct Signs {
    pieces: Vec<usize>,
    ink: Rect,
    full: Rect,
    line: Rect,
    reversed: bool,
}

/// Put the signs of a label at a free place beside it (`lettering::free_place`).
fn place_sign(doc: &Doc, i: usize, s: Signs, l: &mut LabelLayout, cv: &mut dyn Canvas, rings: &Rings, deep: usize) {
    let a = &doc.atoms[i];
    let near = |j: usize, by: f32| j != i && (doc.atoms[j].pos - a.pos).length() < BOND_LEN * by * a.size;
    let mut others: Vec<Ink> = Vec::new();
    for j in (0..doc.atoms.len()).filter(|&j| near(j, 3.0) && doc.atoms[j].monomer.is_none() && shows_label(doc, j)) {
        if deep > 0 && j < i && near(j, 2.2) && doc.atoms[j].charge != 0 {
            let b = layout_beside(doc, j, cv, rings, deep - 1);
            others.extend(b.marks.iter().filter(|m| m.0 == AtomMark::Charge).map(|m| Ink { at: m.1, round: false, small: true }));
            others.extend(b.letters);
        } else {
            others.extend(layout_parts(doc, j, cv).letters);
        }
    }
    let symbol = l.letters[l.core.0..l.core.1].iter().fold(Rect::NOTHING, |r, k| r.union(k.at));
    // (A typed label may have nothing to see at its atom.)
    let symbol = if symbol.is_positive() { symbol } else { l.symbol_box };
    let own: Vec<Ink> = l.letters.iter().chain(&l.number).copied().collect();
    let sign = lettering::Sign {
        at: s.ink,
        symbol,
        line: s.line,
        own: &own,
        others: &others,
        reversed: s.reversed,
        charge: a.charge as i32,
        dot: a.radical != 0,
        isotope: a.isotope != 0 && !s.reversed,
    };
    let by = lettering::free_place(doc, i, rings.get_or_init(|| chem::sssr(doc)), &sign);
    for &k in &s.pieces {
        l.pieces[k].0 += by;
    }
    for (m, r) in &mut l.marks {
        if *m == AtomMark::Charge && a.charge_off == [0.0; 2] {
            *r = r.translate(by);
        }
    }
    l.radical = l.radical.map(|p| p + by);
    l.full_box = l.full_box.union(s.full.translate(by));
    l.moved = by;
}

/// A label with its signs at their usual place.
fn layout_parts(doc: &Doc, i: usize, cv: &mut dyn Canvas) -> LabelLayout {
    // Scaled structures carry their own size (Object ▸ Scale, the selection's corners).
    let size = doc.atoms[i].label_size(doc.style.label_size);
    let face = label_face(&doc.style);
    let fitted = doc.style.lettering;
    let serif = doc.style.label_font == LabelFont::Serif;
    let LabelParts { parts, anchor: (s, e), stack, letter, tail, reversed } = label_parts(doc, i);
    let small = size * 0.68;
    let mut width = |p: &Part| match p.kind {
        PartKind::Dot => size * 0.3,
        PartKind::Normal => cv.measure(&p.text, size, face).x,
        _ => cv.measure(&p.text, small, face).x,
    };
    let widths: Vec<f32> = parts.iter().map(&mut width).collect();
    let stack_widths: Vec<f32> = stack.iter().flat_map(|(line, _)| line.iter()).map(&mut width).collect();
    let h = cv.measure("C", size, face).y;
    let pre: f32 = widths[..s].iter().sum();
    let anchor_w: f32 = widths[s..e].iter().sum();
    let pos = doc.atoms[i].pos;
    // How far into the symbol the point lies that the bonds aim at: its middle, or the middle
    // of the letter next to the bond (IUPAC 2008, GR-2.1.5).
    let aim = match letter {
        Some(last) if e == s + 1 && parts[s].text.chars().count() == 2 => {
            let mut cs = parts[s].text.chars();
            let (c1, c2) = (cs.next().unwrap(), cs.next().unwrap());
            if last {
                anchor_w - cv.measure(&c2.to_string(), size, face).x / 2.0
            } else {
                cv.measure(&c1.to_string(), size, face).x / 2.0
            }
        }
        _ => anchor_w / 2.0,
    };
    let mut x = pos.x - pre - aim;
    let symbol_mid = x + pre + anchor_w / 2.0;
    // The middle of the letters lies at the atom, or that of the line of text.
    let top = pos.y - if fitted { lettering::middle(h, size, serif) } else { h * 0.5 };
    let (mut letters, mut number): (Vec<Ink>, Vec<Ink>) = (Vec::new(), Vec::new());
    let mut core = (0, 0);
    let mut sign = Signs { pieces: Vec::new(), ink: Rect::NOTHING, full: Rect::NOTHING, line: Rect::NOTHING, reversed };
    let ink = |t: &str, at: Pos2, w: f32, sz: f32| if fitted { lettering::inks(t, at, vec2(w, h * sz / size), sz, serif) } else { Vec::new() };
    let mut pieces = Vec::new();
    let mut marks = Vec::new();
    let mut full = Rect::NOTHING;
    let mut radical = None;
    let mut raised: Option<Rect> = None;
    let start = x;
    let tail = tail.map(|k| pos2(x + widths[..k].iter().sum::<f32>() + widths[k] / 2.0, pos.y));
    // Hydrogens on their own line, the H under or over the symbol.
    if let Some((line, above)) = &stack {
        let y0 = if *above { top - h * 0.8 } else { top + h * 0.8 };
        let mut hx = pos.x - stack_widths[0] / 2.0;
        for (k, p) in line.iter().enumerate() {
            let (y, sz, hh) = if p.kind == PartKind::Normal { (y0, size, h) } else { (y0 + h * 0.42, small, h * 0.7) };
            pieces.push((pos2(hx, y), p.text.clone(), sz));
            letters.extend(ink(&p.text, pos2(hx, y), stack_widths[k], sz).into_iter().map(|l| Ink { small: p.kind != PartKind::Normal, ..l }));
            full.extend_with(pos2(hx, y + hh * 0.12));
            full.extend_with(pos2(hx + stack_widths[k], y + hh * 0.92));
            hx += stack_widths[k];
        }
    }
    let in_line = letters.len();
    for (k, p) in parts.iter().enumerate() {
        let (y, sz) = match p.kind {
            PartKind::Normal => (top, size),
            PartKind::Sub => (top + h * 0.42, small),
            PartKind::Sup => (top - h * 0.22, small),
            PartKind::Dot => {
                let at = pos2(x + widths[k] / 2.0, top + h * 0.24);
                radical = Some(at);
                let r = Rect::from_min_max(pos2(x, top + h * 0.12), pos2(x + widths[k], top + h * 0.36));
                if fitted {
                    sign.ink = sign.ink.union(Rect::from_center_size(at, Vec2::splat(size * 0.18)));
                    sign.full = sign.full.union(r);
                } else {
                    full = full.union(r);
                }
                x += widths[k];
                continue;
            }
        };
        let hh = if p.kind == PartKind::Normal { h } else { h * 0.7 };
        // A sign written after the symbol looks for its place; a dragged one has found it.
        let looks = fitted && p.kind == PartKind::Sup && k >= e && (p.mark.is_none() || doc.atoms[i].charge_off == [0.0; 2]);
        if looks {
            sign.pieces.push(pieces.len());
            sign.ink = ink(&p.text, pos2(x, y), widths[k], sz).iter().fold(sign.ink, |r, l| r.union(l.at));
        } else if p.mark == Some(AtomMark::Isotope) {
            number.extend(ink(&p.text, pos2(x, y), widths[k], sz));
        } else if p.mark.is_none() {
            if k == s {
                core.0 = letters.len();
            }
            letters.extend(ink(&p.text, pos2(x, y), widths[k], sz).into_iter().map(|l| Ink { small: p.kind != PartKind::Normal, ..l }));
            if k + 1 == e {
                core.1 = letters.len();
            }
        }
        if let Some(mk) = p.mark {
            let a = &doc.atoms[i];
            let o = match mk {
                AtomMark::Charge => a.charge_off,
                AtomMark::Isotope => a.iso_off,
            };
            let at = pos2(x + o[0], y + o[1]);
            pieces.push((at, p.text.clone(), sz));
            marks.push((mk, Rect::from_min_size(pos2(at.x, at.y + hh * 0.12), vec2(widths[k], hh * 0.8))));
            if o != [0.0, 0.0] {
                // A dragged mark doesn't widen the label's box.
                x += widths[k];
                continue;
            }
        } else {
            pieces.push((pos2(x, y), p.text.clone(), sz));
        }
        let r = Rect::from_min_max(pos2(x, y + hh * 0.12), pos2(x + widths[k], y + hh * 0.92));
        if looks {
            sign.full = sign.full.union(r);
            x += widths[k];
            continue;
        }
        full = full.union(r);
        if p.kind == PartKind::Sup && k >= e {
            let r = Rect::from_min_max(pos2(x, y + hh * 0.3), pos2(x + widths[k], y + hh * 0.8));
            raised = Some(raised.map_or(r, |q| q.union(r)));
        }
        x += widths[k];
    }
    let cap = h * 0.36;
    let symbol_box = Rect::from_center_size(pos2(symbol_mid, pos.y), vec2(anchor_w.max(size * 0.55), cap * 2.0));
    let line = doc.atoms[i].label.is_some().then(|| symbol_box.union(Rect::from_min_max(pos2(start, symbol_box.min.y), pos2(x, symbol_box.max.y))));
    // The line of text the signs stand in, without hydrogens on a line of their own.
    sign.line = letters[in_line..].iter().chain(&number).fold(Rect::NOTHING, |r, l| r.union(l.at));
    let sign = (fitted && sign.ink.is_positive()).then_some(sign);
    LabelLayout { pieces, symbol_box, full_box: full, marks, radical, raised, line, tail, letters, core, number, sign, moved: Vec2::ZERO }
}

/// Where a charge on an unlabelled carbon goes before it is dragged: beside the corner,
/// away from the bonds.
pub fn carbon_charge_spot(doc: &Doc, i: usize) -> Pos2 {
    let a = &doc.atoms[i];
    let d = if doc.degree(i) > 0 { doc.free_direction(i) } else { -doc.free_direction(i) };
    a.pos + d * a.label_size(doc.style.label_size) * 0.55
}

/// The charge sign and isotope number of atom `i` as drawn, for picking them up.
pub fn atom_marks(doc: &Doc, i: usize, cv: &mut dyn Canvas) -> Vec<(AtomMark, Rect)> {
    let a = &doc.atoms[i];
    if a.monomer.is_some() {
        return vec![];
    }
    if shows_label(doc, i) {
        return layout_label(doc, i, cv).marks;
    }
    if a.charge == 0 {
        return vec![];
    }
    let c = carbon_charge_spot(doc, i) + vec2(a.charge_off[0], a.charge_off[1]);
    let s = a.label_size(doc.style.label_size) * 0.75;
    vec![(AtomMark::Charge, Rect::from_center_size(c, vec2(s * 0.9, s * 0.9)))]
}

/// How far from the atom centre a bond should stop in direction `dir`.
fn clip_dist(lab: &Option<LabelLayout>, from: Pos2, dir: Vec2, margin: f32) -> f32 {
    match lab {
        None => 0.0,
        Some(l) => {
            // The symbol's box need not be centred on the atom (a bond can aim at one letter).
            let r = l.line.unwrap_or(l.symbol_box).expand(margin);
            let tx = if dir.x > 1e-4 {
                (r.max.x - from.x) / dir.x
            } else if dir.x < -1e-4 {
                (r.min.x - from.x) / dir.x
            } else {
                f32::MAX
            };
            let ty = if dir.y > 1e-4 {
                (r.max.y - from.y) / dir.y
            } else if dir.y < -1e-4 {
                (r.min.y - from.y) / dir.y
            } else {
                f32::MAX
            };
            tx.min(ty).max(0.0)
        }
    }
}

/// How far from its two atoms a bond begins, clear of the letters of their labels
/// (`lettering::ends`).
#[allow(clippy::too_many_arguments)]
fn clear_of_letters(doc: &Doc, b: &Bond, bi: usize, labels: &[Option<LabelLayout>], rings: &[Vec<usize>], (pa, pb): (Pos2, Pos2), st: &Style, k: f32) -> (f32, f32) {
    let side = if b.order == 2 { double_side(doc, bi, rings) } else { 0.0 };
    let (sa, sb) = lettering::sides(b, side, st, k);
    let all = |at: usize| labels[at].as_ref().map_or(&[][..], |l| &l.letters[..]);
    let (mut ca, mut cb) = lettering::ends(all(b.a), all(b.b), pa, pb, &sa, &sb, st.margin);
    let len = (pb - pa).length();
    if len - ca - cb > len * 0.1 {
        // It ends before a mass number in its way (GR-2.1.3), if a piece of it is left.
        let dir = (pb - pa) / len.max(1e-3);
        let past = |at: usize, p: Pos2, d: Vec2, s: &[f32]| labels[at].as_ref().map_or(0.0, |l| lettering::past_number(&l.number, p, d, s, st.margin));
        let (na, nb) = (ca.max(past(b.a, pa, dir, &sa)), cb.max(past(b.b, pb, -dir, &sb)));
        if len - na - nb > len * 0.08 {
            (ca, cb) = (na, nb);
        }
        return (ca, cb);
    }
    // Hydrogens in its way, or the numbers of a typed label ("SO2"), would hide the bond: it
    // ends at the symbols.
    let symbols = |at: usize| -> Vec<Ink> {
        match &labels[at] {
            Some(l) if doc.atoms[at].label.is_none() => l.letters[l.core.0..l.core.1].to_vec(),
            Some(l) => l.letters.iter().filter(|k| !k.small).copied().collect(),
            None => Vec::new(),
        }
    };
    lettering::ends(&symbols(b.a), &symbols(b.b), pa, pb, &sa, &sb, st.margin)
}

/// How far along `dir` from the atom the raised marks of its label reach, widened by `reach`
/// (0 when a line that way misses them).
fn clear_of_raised(lab: &Option<LabelLayout>, from: Pos2, dir: Vec2, reach: f32) -> f32 {
    let Some(r) = lab.as_ref().and_then(|l| l.raised) else { return 0.0 };
    let r = r.expand(reach);
    let (mut t0, mut t1) = (0.0f32, f32::MAX);
    for (o, d, lo, hi) in [(from.x, dir.x, r.min.x, r.max.x), (from.y, dir.y, r.min.y, r.max.y)] {
        if d.abs() < 1e-4 {
            if o < lo || o > hi {
                return 0.0;
            }
        } else {
            let (a, b) = ((lo - o) / d, (hi - o) / d);
            t0 = t0.max(a.min(b));
            t1 = t1.min(a.max(b));
        }
    }
    if t1 > t0 && t1 < f32::MAX { t1 } else { 0.0 }
}

// ---------------------------------------------------------------------------
// Biopolymer monomers: coloured shapes with their codes, as the original's HELM editor
// draws them (amino acids round, sugars heptagons, phosphates diamonds, bases trapezoids).

/// Shape radius for the monomers of a drawing: 0.4 of the usual distance between linked
/// monomers.
pub fn monomer_radius(doc: &Doc) -> f32 {
    let mut d: Vec<f32> = doc
        .bonds
        .iter()
        .filter(|b| is_unit(doc, b.a) && is_unit(doc, b.b))
        .map(|b| (doc.atoms[b.a].pos - doc.atoms[b.b].pos).length())
        .filter(|l| *l > 1.0)
        .collect();
    d.sort_by(|a, b| a.partial_cmp(b).unwrap());
    d.get(d.len() / 2).copied().unwrap_or(BOND_LEN) * 0.38
}

fn is_unit(doc: &Doc, i: usize) -> bool {
    doc.atoms[i].monomer.as_ref().is_some_and(|m| m.role == MonomerRole::Unit)
}

/// The cap on an unused side attachment: not drawn (the original hides it too).
pub fn is_hidden_cap(doc: &Doc, i: usize) -> bool {
    doc.atoms[i].monomer.as_ref().is_some_and(|m| m.role == MonomerRole::Branch)
}

/// Colour of a monomer, by its natural analog (the original's palette, read off its drawings).
pub fn monomer_color(m: &Monomer) -> Color32 {
    let key = if m.analog.is_empty() { m.symbol.as_str() } else { m.analog.as_str() };
    let hex = |v: u32| Color32::from_rgb((v >> 16) as u8, (v >> 8) as u8, v as u8);
    match m.polymer {
        Polymer::Peptide => hex(match key {
            "A" | "G" => 0xcdb8d9,
            "R" => 0xb08cbd,
            "K" => 0x8f9a92,
            "H" => 0x6fa6c2,
            "I" | "V" => 0x80b4ae,
            "L" => 0x8cbfa2,
            "M" => 0xa7c582,
            "F" => 0xcbc86c,
            "W" => 0xe29a55,
            "Y" => 0xe0844c,
            "S" => 0xe2b45c,
            "T" => 0xe3a055,
            "C" => 0xe6d070,
            "P" => 0xd8c070,
            "N" => 0xe6b080,
            "D" => 0xe08a60,
            "Q" => 0x7189c9,
            "E" => 0x6f97cd,
            "U" => 0x9ec991,
            "O" => 0x777777,
            _ => 0xbdbdbd,
        }),
        Polymer::Nucleic if m.branch => hex(match key {
            "A" => 0x9a6fad,
            "G" => 0xc9b8d9,
            "C" => 0x6f8fcf,
            "T" | "U" => 0xd5bd55,
            "I" => 0xb39acb,
            _ => 0x8a8a8a,
        }),
        Polymer::Nucleic if m.is_phosphate() => hex(0xb2dca8),
        Polymer::Nucleic => hex(0xc2c09e),
        Polymer::Chem => hex(0xd9d0c0),
    }
}

/// Outline of a monomer's shape (not for circles).
fn monomer_outline(shape: MonomerShape, c: Pos2, r: f32) -> Vec<Pos2> {
    match shape {
        MonomerShape::Heptagon => (0..7)
            .map(|k| {
                let a = -std::f32::consts::FRAC_PI_2 + k as f32 * std::f32::consts::TAU / 7.0;
                c + vec2(a.cos(), a.sin()) * r
            })
            .collect(),
        MonomerShape::Diamond => vec![c + vec2(0.0, -r), c + vec2(r, 0.0), c + vec2(0.0, r), c + vec2(-r, 0.0)],
        MonomerShape::Trapezoid => vec![c + vec2(-0.55 * r, -0.75 * r), c + vec2(0.55 * r, -0.75 * r), c + vec2(r, 0.75 * r), c + vec2(-r, 0.75 * r)],
        MonomerShape::Rect => vec![c + vec2(-1.2 * r, -0.7 * r), c + vec2(1.2 * r, -0.7 * r), c + vec2(1.2 * r, 0.7 * r), c + vec2(-1.2 * r, 0.7 * r)],
        MonomerShape::Circle => vec![],
    }
}

/// The box bonds stop at.
fn monomer_box(m: &Monomer, c: Pos2, r: f32) -> Rect {
    match m.shape() {
        MonomerShape::Trapezoid => Rect::from_center_size(c, vec2(2.0 * r, 1.5 * r)),
        MonomerShape::Rect => Rect::from_center_size(c, vec2(2.4 * r, 1.4 * r)),
        _ => Rect::from_center_size(c, vec2(2.0 * r, 2.0 * r)),
    }
}

fn draw_monomer(m: &Monomer, c: Pos2, r: f32, label_size: f32, cv: &mut dyn Canvas, face: Face) {
    let fill = monomer_color(m);
    let shape = m.shape();
    if shape == MonomerShape::Circle {
        cv.circle(c, r, Some(fill), None);
    } else {
        cv.poly(&monomer_outline(shape, c, r), fill);
    }
    // The code, shrunk to fit the shape and cut short with "…" when even that is too long.
    let room = match shape {
        MonomerShape::Diamond => r * 1.1,
        MonomerShape::Trapezoid => r * 1.5,
        MonomerShape::Rect => r * 2.2,
        _ => r * 1.75,
    };
    let full = m.symbol.as_str();
    let base = (label_size * 1.1).min(r * 0.8);
    let mut size = base;
    let mut text = full.to_string();
    let w = cv.measure(&text, size, face).x;
    if w > room {
        size = (base * room / w).max(base * 0.3);
        let mut n = text.chars().count();
        while cv.measure(&text, size, face).x > room && n > 2 {
            n -= 1;
            text = format!("{}…", full.chars().take(n).collect::<String>());
        }
    }
    let dark = {
        let [r8, g8, b8, _] = fill.to_array();
        0.299 * r8 as f32 + 0.587 * g8 as f32 + 0.114 * b8 as f32 <= 120.0
    };
    let col = if dark { Color32::WHITE } else { Color32::BLACK };
    let ms = cv.measure(&text, size, face);
    cv.text(c - ms / 2.0, &text, size, col, face);
}

pub fn draw_doc(doc: &Doc, cv: &mut dyn Canvas, opts: &RenderOpts) {
    let st = &doc.style;
    let lw = st.line_width;
    let ink = st.ink();
    let face = label_face(st);
    // Shapes go under everything.
    for s in &doc.shapes {
        draw_shape(s, cv, lw, ink, st.label_size);
    }
    let has_monomers = doc.atoms.iter().any(|a| a.monomer.is_some());
    let mr = if has_monomers { monomer_radius(doc) } else { 0.0 };
    let rings: Rings = OnceCell::from(chem::sssr(doc));
    let labels: Vec<Option<LabelLayout>> = (0..doc.atoms.len())
        .map(|i| match doc.atoms[i].monomer.as_ref().filter(|m| m.role == MonomerRole::Unit) {
            // Bonds stop at a monomer's shape.
            Some(m) => {
                let bx = monomer_box(m, doc.atoms[i].pos, mr);
                let letters = vec![Ink { at: bx, round: false, small: false }];
                Some(LabelLayout { pieces: vec![], symbol_box: bx, full_box: bx, marks: vec![], radical: None, raised: None, line: None, tail: None, letters, core: (0, 1), number: vec![], sign: None, moved: Vec2::ZERO })
            }
            None if shows_label(doc, i) => Some(layout_beside(doc, i, cv, &rings, 2)),
            None => None,
        })
        .collect();
    let rings = rings.into_inner().unwrap_or_default();
    let margin = st.margin;
    // The bonds of variable attachments pass over the sides of their rings.
    let opens = crate::variable::opens(doc);
    for (bi, b) in doc.bonds.iter().enumerate() {
        if has_monomers && (is_hidden_cap(doc, b.a) || is_hidden_cap(doc, b.b)) {
            continue;
        }
        let over = crate::variable::crossing(doc, &opens, bi);
        if over.is_empty() {
            draw_bond(doc, bi, b, &labels, &rings, cv, margin, opts);
        } else {
            let half = BOND_LEN * 0.11 * doc.atoms[b.a].size;
            draw_bond(doc, bi, b, &labels, &rings, &mut Cut { inner: cv, over, half }, margin, opts);
        }
    }
    for (i, a) in doc.atoms.iter().enumerate() {
        if let Some(m) = &a.monomer {
            match m.role {
                MonomerRole::Branch => continue,
                MonomerRole::Unit => {
                    draw_monomer(m, a.pos, mr, st.label_size, cv, face);
                    continue;
                }
                MonomerRole::Terminus => {}
            }
        }
        let col = if let Some(c) = a.color {
            Color32::from_rgb(c[0], c[1], c[2])
        } else if opts.color_atoms {
            let c = element_color(if a.label.is_some() { labels::main_element(a.label.as_ref().unwrap()) } else { a.el });
            if c == Color32::BLACK { ink } else { c }
        } else {
            ink
        };
        let col = if col == Color32::BLACK { ink } else { col };
        if crate::variable::is_point(doc, i) {
            if !crate::variable::hidden(doc, i) {
                draw_star(a.pos, a.size, cv, lw * a.size, col);
            }
            if opts.warnings && st.show_warnings && opens.iter().any(|o| o.point == i && o.places.is_empty()) {
                cv.rect(Rect::from_center_size(a.pos, vec2(10.0, 10.0)), 1.0, Color32::from_rgb(230, 0, 0), 0.0);
            }
            continue;
        }
        draw_radical(doc, i, labels[i].as_ref(), cv, col);
        if let Some(l) = &labels[i] {
            for (p, t, sz) in &l.pieces {
                cv.text(*p, t, *sz, col, face);
            }
        } else if a.charge != 0 {
            // Charge on a plain carbon: small symbol next to the corner.
            let mut d = -doc.free_direction(i);
            if doc.degree(i) > 0 {
                d = doc.free_direction(i);
            }
            let c = carbon_charge_spot(doc, i) + vec2(a.charge_off[0], a.charge_off[1]);
            let _ = d;
            let mut t = String::new();
            if a.charge.abs() > 1 {
                t.push_str(&a.charge.abs().to_string());
            }
            t.push(if a.charge > 0 { '+' } else { '−' });
            let sz = a.label_size(st.label_size) * 0.75;
            let m = cv.measure(&t, sz, face);
            cv.text(c - m / 2.0, &t, sz, col, face);
        }
        if opts.warnings && st.show_warnings && doc.valence_error(i) {
            let r = labels[i].as_ref().map(|l| l.full_box.expand(2.0)).unwrap_or(Rect::from_center_size(a.pos, vec2(10.0, 10.0)));
            cv.rect(r, 1.0, Color32::from_rgb(230, 0, 0), 0.0);
        }
    }
    for a in &doc.arrows {
        draw_arrow(a, cv, lw, ink);
    }
    for (i, c) in doc.captions.iter().enumerate() {
        if opts.hide_caption != Some(i) {
            draw_caption(c, cv, ink);
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn draw_bond(
    doc: &Doc,
    bi: usize,
    b: &Bond,
    labels: &[Option<LabelLayout>],
    rings: &[Vec<usize>],
    cv: &mut dyn Canvas,
    margin: f32,
    _opts: &RenderOpts,
) {
    // A scaled structure: line widths, wedges, hashes, double-bond gaps and margins follow its
    // size, so it keeps its proportions.
    let k = (doc.atoms[b.a].size + doc.atoms[b.b].size) * 0.5;
    let scaled;
    let st = if (k - 1.0).abs() > 1e-4 {
        scaled = doc.style.scaled(k);
        &scaled
    } else {
        &doc.style
    };
    let margin = margin * k;
    let lw = st.line_width;
    let col = rgb(b.color, st.ink());
    // The second bond of a label between two others leads to its last symbol.
    let end = |at: usize, other: usize| match labels[at].as_ref().and_then(|l| l.tail) {
        Some(t) if labels::right_of(doc, at) == Some(other) => t,
        _ => doc.atoms[at].pos,
    };
    let pa0 = end(b.a, b.b);
    let pb0 = end(b.b, b.a);
    let d = pb0 - pa0;
    let len = d.length();
    if len < 1e-3 {
        return;
    }
    let dir = d / len;
    let (la, lb) = if st.lettering {
        clear_of_letters(doc, b, bi, labels, rings, (pa0, pb0), st, k)
    } else {
        (clip_dist(&labels[b.a], pa0, dir, margin), clip_dist(&labels[b.b], pb0, -dir, margin))
    };
    let mut ca = la + crate::variable::clip(doc, b.a, dir);
    let mut cb = lb + crate::variable::clip(doc, b.b, -dir);
    // The outer lines of a double or triple bond would run through a charge written after
    // the symbol on the bond's side: the bond starts beyond it. (With `lettering` the charge
    // keeps out of the way.)
    if b.order >= 2 && !st.lettering {
        let reach = doc.style.dbl_spacing * BOND_LEN * k + margin * 0.5;
        ca = ca.max(clear_of_raised(&labels[b.a], pa0, dir, reach));
        cb = cb.max(clear_of_raised(&labels[b.b], pb0, -dir, reach));
    }
    if ca + cb >= len {
        return;
    }
    let pa = pa0 + dir * ca;
    let pb = pb0 - dir * cb;
    let nrm = vec2(-dir.y, dir.x);
    let spacing = st.dbl_spacing * BOND_LEN * k;
    match b.order {
        2 => {
            let side = double_side(doc, bi, rings);
            if side == 0.0 {
                // A bold or dashed double bond keeps one line plain.
                let (p1, p2) = (pa + nrm * spacing * 0.5, pb + nrm * spacing * 0.5);
                match b.stereo {
                    Stereo::Bold => cv.line(p1, p2, st.bold_width, col),
                    Stereo::Dashed => cv.dashed(p1, p2, lw, col, 3.0, 2.5),
                    _ => cv.line(p1, p2, lw, col),
                }
                cv.line(pa - nrm * spacing * 0.5, pb - nrm * spacing * 0.5, lw, col);
            } else {
                // Dashed double: the main line stays solid, the inner one is dashed.
                if b.stereo == Stereo::Dashed {
                    cv.line(pa, pb, lw, col);
                } else {
                    draw_single(b, pa, pb, cv, st, col);
                }
                let off = nrm * spacing * side;
                let short = BOND_LEN * 0.12;
                // At a sharp corner the inner line stops where it would meet the next bond's
                // inner side, so it never pokes past it (norbornene drawn in perspective).
                // An end with nothing on the inner line's side is not shortened: the line runs
                // to the end of the bond (IUPAC 2008, GR-1.10).
                let trim = |at: usize, along: Vec2| -> f32 {
                    let p0 = doc.atoms[at].pos;
                    doc.neighbors(at)
                        .into_iter()
                        .filter(|&n| n != b.a && n != b.b)
                        .map(|n| (doc.atoms[n].pos - p0).normalized())
                        .filter(|v| v.dot(nrm * side) > 0.0)
                        .map(|v| {
                            let half = v.dot(along).clamp(-1.0, 1.0).acos() / 2.0;
                            (spacing * side.abs() / half.tan().max(0.05)).max(short)
                        })
                        .fold(0.0, f32::max)
                };
                let sa = if labels[b.a].is_some() { 0.0 } else { trim(b.a, dir) };
                let sb = if labels[b.b].is_some() { 0.0 } else { trim(b.b, -dir) };
                let p1 = pa + off + dir * sa;
                let p2 = pb + off - dir * sb;
                if (p2 - p1).dot(dir) > 0.0 {
                    if b.stereo == Stereo::Dashed {
                        cv.dashed(p1, p2, lw, col, 3.0, 2.5);
                    } else {
                        cv.line(p1, p2, lw, col);
                    }
                }
            }
        }
        3 => {
            cv.line(pa, pb, lw, col);
            cv.line(pa + nrm * spacing, pb + nrm * spacing, lw, col);
            cv.line(pa - nrm * spacing, pb - nrm * spacing, lw, col);
        }
        1 if b.stereo == Stereo::None => {
            // A bond that passes behind another (bridged rings drawn in perspective) is broken
            // where they cross.
            let gaps = behind_crossings(doc, bi);
            if gaps.is_empty() {
                draw_single(b, pa, pb, cv, st, col);
            } else {
                let g = BOND_LEN * 0.13 * k;
                let (s0, s1) = (ca, len - cb);
                let mut from = s0;
                for t in gaps {
                    let at = t * len;
                    if at - g > from {
                        cv.line(pa0 + dir * from, pa0 + dir * (at - g).min(s1), lw, col);
                    }
                    from = from.max(at + g);
                }
                if from < s1 {
                    cv.line(pa0 + dir * from, pa0 + dir * s1, lw, col);
                }
            }
        }
        _ => draw_single(b, pa, pb, cv, st, col),
    }
}

/// Where bond `bi` crosses another bond it is drawn behind (fractions along it, sorted). Of
/// two crossing bonds the steeper one is in front, as in a perspective drawing of norbornane
/// or adamantane.
fn behind_crossings(doc: &Doc, bi: usize) -> Vec<f32> {
    if doc.bonds.len() > 400 {
        return vec![];
    }
    let b = &doc.bonds[bi];
    // (The bond of a variable attachment is always in front: see `Cut`.)
    let open = |b: &Bond| crate::variable::is_point(doc, b.a) || crate::variable::is_point(doc, b.b);
    if open(b) {
        return vec![];
    }
    let (p, q) = (doc.atoms[b.a].pos, doc.atoms[b.b].pos);
    let r = q - p;
    let steep = |v: Vec2| v.y.abs() / v.length().max(1e-6);
    let mut out = Vec::new();
    for (oi, o) in doc.bonds.iter().enumerate() {
        if oi == bi || o.a == b.a || o.a == b.b || o.b == b.a || o.b == b.b || open(o) {
            continue;
        }
        let (c, e) = (doc.atoms[o.a].pos, doc.atoms[o.b].pos);
        let s = e - c;
        let den = r.x * s.y - r.y * s.x;
        if den.abs() < 1e-6 {
            continue;
        }
        let t = ((c - p).x * s.y - (c - p).y * s.x) / den;
        let u = ((c - p).x * r.y - (c - p).y * r.x) / den;
        if !(0.05..=0.95).contains(&t) || !(0.05..=0.95).contains(&u) {
            continue;
        }
        let (mine, theirs) = (steep(r), steep(s));
        if mine < theirs || (mine == theirs && bi < oi) {
            out.push(t);
        }
    }
    out.sort_by(|a, b| a.partial_cmp(b).unwrap());
    out
}

fn draw_single(b: &Bond, pa: Pos2, pb: Pos2, cv: &mut dyn Canvas, st: &Style, col: Color32) {
    let (lw, bw) = (st.line_width, st.bold_width);
    let d = pb - pa;
    let len = d.length();
    let dir = d / len.max(1e-3);
    let nrm = vec2(-dir.y, dir.x);
    let wide = st.wedge_width * 0.5;
    match b.stereo {
        Stereo::Wedge => {
            cv.poly(&[pa + nrm * (lw * 0.5), pb + nrm * wide, pb - nrm * wide, pa - nrm * (lw * 0.5)], col);
        }
        Stereo::Hash => {
            let n = ((len / (st.hash_spacing + lw).max(0.5)).floor() as usize).max(3);
            for k in 0..=n {
                let t = k as f32 / n as f32;
                let w = lw * 0.5 + (wide - lw * 0.5) * t;
                let c = pa + d * t;
                cv.line(c + nrm * w, c - nrm * w, lw, col);
            }
        }
        Stereo::Hashed => {
            let n = ((len / (st.hash_spacing + lw).max(0.5)).floor() as usize).max(3);
            let w = (bw * 0.5).max(lw);
            for k in 0..=n {
                let c = pa + d * (k as f32 / n as f32);
                cv.line(c + nrm * w, c - nrm * w, lw, col);
            }
        }
        Stereo::Bold => cv.line(pa, pb, bw, col),
        Stereo::Dashed => cv.dashed(pa, pb, lw, col, 3.0, 2.5),
        Stereo::Wavy => {
            // (Enough points for round waves in the styles after IUPAC's pictures, GR-1.3.)
            let n = ((len / if st.lettering { 0.4 } else { 2.0 }) as usize).max(8);
            let waves = (len / 6.0).max(2.0);
            let pts: Vec<Pos2> = (0..=n)
                .map(|k| {
                    let t = k as f32 / n as f32;
                    pa + d * t + nrm * (t * waves * std::f32::consts::TAU).sin() * 2.2
                })
                .collect();
            cv.polyline(&pts, lw, col);
        }
        Stereo::None => cv.line(pa, pb, lw, col),
    }
}

/// Which side the second line of a double bond goes: +1, -1 or 0 (centred).
pub fn double_side(doc: &Doc, bi: usize, rings: &[Vec<usize>]) -> f32 {
    let b = &doc.bonds[bi];
    match b.dbl {
        DblPos::Center => return 0.0,
        DblPos::Left => return -1.0,
        DblPos::Right => return 1.0,
        DblPos::Auto => {}
    }
    let pa = doc.atoms[b.a].pos;
    let pb = doc.atoms[b.b].pos;
    let d = (pb - pa).normalized();
    let nrm = vec2(-d.y, d.x);
    let mid = pa + (pb - pa) * 0.5;
    // In a ring: towards the ring centre (prefer rings with more double bonds).
    let mut best: Option<(i32, usize, Pos2)> = None;
    for r in rings {
        let n = r.len();
        let has = (0..n).any(|k| {
            let (x, y) = (r[k], r[(k + 1) % n]);
            (x == b.a && y == b.b) || (x == b.b && y == b.a)
        });
        if !has {
            continue;
        }
        let dbls = (0..n)
            .filter(|&k| doc.find_bond(r[k], r[(k + 1) % n]).map(|x| doc.bonds[x].order == 2).unwrap_or(false))
            .count() as i32;
        let c = chem::centroid(doc, r);
        let score = dbls * 10 - n as i32;
        if best.map(|x| score > x.0).unwrap_or(true) {
            best = Some((score, n, c));
        }
    }
    if let Some((_, _, c)) = best {
        return if (c - mid).dot(nrm) >= 0.0 { 1.0 } else { -1.0 };
    }
    let da = doc.degree(b.a);
    let db = doc.degree(b.b);
    // Cumulated double bonds (azide N=N+=N−, allene C=C=C, O=C=O, ketene) run in a straight
    // line through the middle atom and are all drawn centred, so they line up.
    let multiple = |i: usize| doc.bonds.iter().filter(|x| (x.a == i || x.b == i) && x.order >= 2).count();
    if multiple(b.a) >= 2 || multiple(b.b) >= 2 {
        return 0.0;
    }
    // Terminal double bonds (C=O, C=CH2 on a branch point) are centred.
    if (da == 1 && db != 2) || (db == 1 && da != 2) || (da == 1 && db == 1) {
        return 0.0;
    }
    if (da == 1 && shows_label(doc, b.a)) || (db == 1 && shows_label(doc, b.b)) {
        return 0.0;
    }
    let mut side = 0.0;
    for (i, p) in [(b.a, pa), (b.b, pb)] {
        for n in doc.neighbors(i) {
            if n == b.a || n == b.b {
                continue;
            }
            side += (doc.atoms[n].pos - p).normalized().dot(nrm);
        }
    }
    if side.abs() < 1e-3 {
        // Trans chain: follow the first atom's neighbour.
        if let Some(n) = doc.neighbors(b.a).into_iter().find(|&n| n != b.b) {
            return if (doc.atoms[n].pos - pa).dot(nrm) >= 0.0 { 1.0 } else { -1.0 };
        }
        return 0.0;
    }
    side.signum()
}

pub fn draw_arrow(a: &Arrow, cv: &mut dyn Canvas, lw: f32, ink: Color32) {
    let col = rgb(a.color, ink);
    let d = a.to - a.from;
    let len = d.length();
    if len < 1.0 {
        return;
    }
    let dir = d / len;
    let nrm = vec2(-dir.y, dir.x);
    let st = a.style;
    let k = st.size.scale();
    let (hl, hw) = if st.wide { (BOND_LEN * 0.5 * k, BOND_LEN * 0.22 * k) } else { (BOND_LEN * 0.36 * k, BOND_LEN * 0.13 * k) };
    // `nrm` points to the right of the direction of travel on screen (y grows downwards).
    let head = |cv: &mut dyn Canvas, tip: Pos2, dir: Vec2, half: Half| {
        let nrm = vec2(-dir.y, dir.x);
        let base = tip - dir * hl;
        let inner = tip - dir * (hl * 0.7);
        match half {
            Half::Full => cv.poly(&[tip, base + nrm * hw, inner, base - nrm * hw], col),
            Half::Left => cv.poly(&[tip, base - nrm * hw, inner], col),
            Half::Right => cv.poly(&[tip, base + nrm * hw, inner], col),
        }
    };
    let back = hl * 0.6;
    match a.kind {
        ArrowKind::Reaction => {
            cv.line(a.from, a.to - dir * back, lw, col);
            head(cv, a.to, dir, st.half);
        }
        ArrowKind::Line => cv.line(a.from, a.to, lw, col),
        ArrowKind::Dashed => {
            cv.dashed(a.from, a.to - dir * back, lw, col, 5.0 * k.max(0.7), 3.5 * k.max(0.7));
            head(cv, a.to, dir, st.half);
        }
        ArrowKind::NoGo | ArrowKind::NoGoHash => {
            cv.line(a.from, a.to - dir * back, lw, col);
            head(cv, a.to, dir, st.half);
            let m = a.from + (d - dir * hl) * 0.45;
            let s = BOND_LEN * 0.2 * k.max(0.7);
            if a.kind == ArrowKind::NoGo {
                cv.line(m + (dir + nrm) * s, m - (dir + nrm) * s, lw * 1.3, col);
                cv.line(m + (dir - nrm) * s, m - (dir - nrm) * s, lw * 1.3, col);
            } else {
                // Two parallel slashes.
                for off in [-0.45f32, 0.45] {
                    let c = m + dir * (s * off);
                    cv.line(c + (nrm * -1.0 + dir * 0.55) * s, c - (nrm * -1.0 + dir * 0.55) * s, lw * 1.3, col);
                }
            }
        }
        ArrowKind::Resonance => {
            cv.line(a.from + dir * back, a.to - dir * back, lw, col);
            head(cv, a.to, dir, Half::Full);
            head(cv, a.from, -dir, Half::Full);
        }
        ArrowKind::Equilibrium | ArrowKind::Unbalanced => {
            let o = nrm * (BOND_LEN * 0.09 * k.max(0.75));
            // Upper: forward with the upper barb; lower: backward with the lower barb.
            let t1 = a.from - o;
            let t2 = a.to - o;
            cv.line(t1, t2 - dir * back * 0.3, lw, col);
            head(cv, t2, dir, Half::Left);
            // An unbalanced equilibrium has a shorter reverse arrow, centred under the forward one.
            let shrink = if a.kind == ArrowKind::Unbalanced { len * 0.22 } else { 0.0 };
            let b1 = a.to + o - dir * shrink;
            let b2 = a.from + o + dir * shrink;
            cv.line(b1, b2 + dir * back * 0.3, lw, col);
            head(cv, b2, -dir, Half::Left);
        }
        ArrowKind::Retro => {
            let o = nrm * (BOND_LEN * 0.09 * k.max(0.75));
            let end = a.to - dir * (hl * 0.55);
            cv.line(a.from + o, end + o, lw, col);
            cv.line(a.from - o, end - o, lw, col);
            let w = BOND_LEN * 0.22 * k;
            cv.polyline(&[a.to - dir * hl * 0.9 + nrm * w, a.to, a.to - dir * hl * 0.9 - nrm * w], lw, col);
        }
        ArrowKind::Hollow => {
            // An outlined block arrow.
            let sw = BOND_LEN * 0.12 * k;
            let bw = BOND_LEN * 0.3 * k;
            let bl = (BOND_LEN * 0.5 * k).min(len * 0.6);
            let base = a.to - dir * bl;
            let pts = [
                a.from + nrm * sw,
                base + nrm * sw,
                base + nrm * bw,
                a.to,
                base - nrm * bw,
                base - nrm * sw,
                a.from - nrm * sw,
                a.from + nrm * sw,
            ];
            cv.polyline(&pts, lw, col);
        }
        ArrowKind::Curved | ArrowKind::Rotation => {
            let pts = a.path(48);
            let n = pts.len();
            if n < 3 {
                return;
            }
            let tip = pts[n - 1];
            let tdir = (pts[n - 1] - pts[n - 3]).normalized();
            let tail = pts[0];
            let sdir = (pts[0] - pts[2]).normalized();
            // Trim the line under the heads.
            let mut body: Vec<Pos2> = pts.iter().copied().filter(|p| (tip - *p).length() > back && (!st.both || (tail - *p).length() > back)).collect();
            if st.both {
                body.insert(0, tail - sdir * back);
            }
            body.push(tip - tdir * back);
            cv.polyline(&body, lw, col);
            head(cv, tip, tdir, st.half);
            if st.both {
                let other = match st.half {
                    Half::Left => Half::Right,
                    Half::Right => Half::Left,
                    Half::Full => Half::Full,
                };
                head(cv, tail, sdir, other);
            }
        }
    }
}

/// Position (top-left) and size of a bracket's index text.
pub fn bracket_label_box(s: &Shape, cv: &mut dyn Canvas, text_size: f32) -> Option<(Pos2, f32, Vec2)> {
    let label = s.label.as_deref().filter(|l| !l.trim().is_empty() && s.is_bracket())?;
    let r = Rect::from_two_pos(s.min, s.max);
    let sz = text_size * 0.75;
    let m = cv.measure(label, sz, Face::Regular);
    // The text itself stays upright when the brackets are turned.
    let mid = s.turned(pos2(r.max.x + sz * 0.3, r.max.y - m.y * 0.45) + m / 2.0);
    Some((mid - m / 2.0, sz, m))
}

pub fn draw_shape(s: &Shape, cv: &mut dyn Canvas, lw: f32, ink: Color32, text_size: f32) {
    let col = rgb(s.color, ink);
    let lw = s.width.filter(|w| *w > 0.0).unwrap_or(lw);
    let r = Rect::from_two_pos(s.min, s.max);
    if let Some((p, sz, _)) = bracket_label_box(s, cv, text_size) {
        cv.text(p, s.label.as_deref().unwrap_or(""), sz, col, Face::Regular);
    }
    // Plain outlines use the canvas's own rectangles and ovals (cleaner in exported files).
    if s.dash == LineDash::Solid && !s.round && s.angle == 0.0 {
        match s.kind {
            ShapeKind::Rect => return cv.rect(r, lw, col, 0.0),
            ShapeKind::RoundRect => return cv.rect(r, lw, col, round_radius(r)),
            ShapeKind::Ellipse => return cv.ellipse(r, lw, col),
            ShapeKind::Line => return cv.line(s.min, s.max, lw, col),
            _ => {}
        }
    }
    for path in shape_paths(s) {
        styled_path(cv, &path, lw, col, s.dash, s.round);
    }
}

fn round_radius(r: Rect) -> f32 {
    (r.width().min(r.height()) * 0.15).min(12.0)
}

/// A shape's outline as polylines (closed ones end where they start).
pub fn shape_paths(s: &Shape) -> Vec<Vec<Pos2>> {
    let mut paths = upright_paths(s);
    if s.angle != 0.0 {
        for p in paths.iter_mut().flatten() {
            *p = s.turned(*p);
        }
        // A solid box starts in the middle of a side, so its four corners are drawn alike.
        if s.kind == ShapeKind::Rect && s.dash == LineDash::Solid {
            let p = &mut paths[0];
            let mid = p[0] + (p[1] - p[0]) / 2.0;
            p[0] = mid;
            p.push(p[4]);
            p[4] = s.turned(s.min);
            p[5] = mid;
        }
    }
    paths
}

fn upright_paths(s: &Shape) -> Vec<Vec<Pos2>> {
    let r = Rect::from_two_pos(s.min, s.max);
    let arc = |c: Pos2, rx: f32, ry: f32, a0: f32, a1: f32, n: usize| -> Vec<Pos2> {
        (0..=n)
            .map(|k| {
                let a = (a0 + (a1 - a0) * k as f32 / n as f32).to_radians();
                pos2(c.x + rx * a.cos(), c.y + ry * a.sin())
            })
            .collect()
    };
    match s.kind {
        ShapeKind::Line => vec![vec![s.min, s.max]],
        ShapeKind::Rect => vec![vec![r.left_top(), r.right_top(), r.right_bottom(), r.left_bottom(), r.left_top()]],
        ShapeKind::RoundRect => {
            let k = round_radius(r);
            let mut pts = Vec::new();
            pts.extend(arc(pos2(r.min.x + k, r.min.y + k), k, k, 180.0, 270.0, 8));
            pts.extend(arc(pos2(r.max.x - k, r.min.y + k), k, k, 270.0, 360.0, 8));
            pts.extend(arc(pos2(r.max.x - k, r.max.y - k), k, k, 0.0, 90.0, 8));
            pts.extend(arc(pos2(r.min.x + k, r.max.y - k), k, k, 90.0, 180.0, 8));
            pts.push(pts[0]);
            vec![pts]
        }
        ShapeKind::Ellipse => vec![arc(r.center(), r.width() / 2.0, r.height() / 2.0, 0.0, 360.0, 96)],
        ShapeKind::Brackets => {
            let t = (r.height() * 0.08).clamp(4.0, 10.0);
            vec![
                vec![pos2(r.min.x + t, r.min.y), r.min, pos2(r.min.x, r.max.y), pos2(r.min.x + t, r.max.y)],
                vec![pos2(r.max.x - t, r.min.y), pos2(r.max.x, r.min.y), r.max, pos2(r.max.x - t, r.max.y)],
            ]
        }
        ShapeKind::Parens => {
            let bulge = (r.height() * 0.12).clamp(4.0, 14.0);
            [(r.min.x, -1.0f32), (r.max.x, 1.0)]
                .into_iter()
                .map(|(x, side)| {
                    (0..=20)
                        .map(|k| {
                            let t = k as f32 / 20.0;
                            pos2(x + (t * std::f32::consts::PI).sin() * bulge * side, r.min.y + r.height() * t)
                        })
                        .collect()
                })
                .collect()
        }
    }
}

/// Dash lengths (on, off, on, off…) for a line `w` wide, measured from end to end of each
/// dash with straight ends.
pub fn dash_pattern(dash: LineDash, w: f32) -> Vec<f32> {
    let u = w.max(0.6);
    match dash {
        LineDash::Solid => vec![],
        LineDash::Dashed => vec![6.0 * u, 3.5 * u],
        LineDash::Short => vec![2.5 * u, 2.5 * u],
        LineDash::LongShort => vec![6.0 * u, 2.5 * u, 1.8 * u, 2.5 * u],
        LineDash::Dotted => vec![u, 2.0 * u],
    }
}

/// Cut a polyline into dashes; `pattern` alternates on and off lengths (off ones above zero).
pub fn dash_runs(pts: &[Pos2], pattern: &[f32]) -> Vec<Vec<Pos2>> {
    if pts.len() < 2 || pattern.len() < 2 || pattern.iter().skip(1).step_by(2).any(|x| *x <= 0.0) {
        return vec![pts.to_vec()];
    }
    let mut out = Vec::new();
    let mut cur = vec![pts[0]];
    let mut on = true;
    let mut k = 0;
    let mut left = pattern[0];
    for w in pts.windows(2) {
        let (a, b) = (w[0], w[1]);
        let seg = (b - a).length();
        if seg < 1e-6 {
            continue;
        }
        let dir = (b - a) / seg;
        let mut t = 0.0;
        while seg - t >= left {
            t += left;
            let p = a + dir * t;
            if on {
                cur.push(p);
                out.push(std::mem::take(&mut cur));
            } else {
                cur = vec![p];
            }
            on = !on;
            k = (k + 1) % pattern.len();
            left = pattern[k];
        }
        left -= seg - t;
        if on && cur.last().is_none_or(|l| (*l - b).length() > 1e-6) {
            cur.push(b);
        }
    }
    // The last dash, unless it only just started (a dash pattern, not dots).
    if on && !cur.is_empty() && (cur.len() > 1 || pattern[0] <= 0.0) {
        out.push(cur);
    }
    out
}

/// A polyline drawn solid or dashed, with straight or rounded ends.
pub fn styled_path(cv: &mut dyn Canvas, pts: &[Pos2], w: f32, col: Color32, dash: LineDash, round: bool) {
    let closed = pts.len() > 2 && (pts[0] - pts[pts.len() - 1]).length() < 1e-4;
    let mut pattern = dash_pattern(dash, w);
    // Rounded ends reach half a width past each dash: shorten the dashes to match.
    if round {
        for (i, x) in pattern.iter_mut().enumerate() {
            *x = if i % 2 == 0 { (*x - w).max(0.0) } else { *x + w };
        }
        if dash == LineDash::Dotted {
            pattern[0] = 0.0;
        }
    }
    let runs = if pattern.is_empty() { vec![pts.to_vec()] } else { dash_runs(pts, &pattern) };
    for run in runs {
        let len: f32 = run.windows(2).map(|p| (p[1] - p[0]).length()).sum();
        if len > 1e-4 {
            cv.polyline(&run, w, col);
        }
        if round && !(closed && pattern.is_empty()) {
            for p in [run[0], run[run.len() - 1]] {
                cv.circle(p, w / 2.0, Some(col), None);
            }
        }
    }
}

/// Split caption text into runs (text, subscript?) – digits after letters become subscripts.
pub fn caption_runs(text: &str, formula: bool) -> Vec<(String, bool)> {
    if !formula {
        return vec![(text.to_string(), false)];
    }
    let mut out: Vec<(String, bool)> = Vec::new();
    let mut prev_letter = false;
    for ch in text.chars() {
        let sub = ch.is_ascii_digit() && (prev_letter || out.last().map(|x| x.1).unwrap_or(false));
        match out.last_mut() {
            Some(last) if last.1 == sub => last.0.push(ch),
            _ => out.push((ch.to_string(), sub)),
        }
        prev_letter = ch.is_alphabetic() || ch == ')';
    }
    out
}

pub fn caption_face(c: &Caption) -> Face {
    match (c.serif, c.bold, c.italic) {
        (true, true, _) => Face::SerifBold,
        (true, false, false) => Face::Serif,
        (_, true, _) => Face::Bold,
        (_, _, true) => Face::Italic,
        _ => Face::Regular,
    }
}

pub fn draw_caption(c: &Caption, cv: &mut dyn Canvas, ink: Color32) {
    let col = rgb(c.color, ink);
    if c.seq.is_some() {
        // A sequence: bold header, then numbered lines of 50 letters in blocks of 10.
        let h = cv.measure("Hg", c.size, Face::Mono).y * 1.1;
        let mut y = c.pos.y;
        for l in crate::sequence::shown_lines(&c.text) {
            if l.header {
                cv.text(pos2(c.pos.x, y), &l.text, c.size, col, Face::Bold);
            } else {
                cv.text(pos2(c.pos.x, y), &l.number, c.size, col.gamma_multiply(0.5), Face::Mono);
                let w = cv.measure(&l.number, c.size, Face::Mono).x;
                cv.text(pos2(c.pos.x + w, y), &l.text, c.size, col, Face::Mono);
            }
            y += h;
        }
        return;
    }
    let face = caption_face(c);
    let (pieces, _) = caption_layout(c, cv);
    for p in pieces {
        cv.text(c.pos + p.at, &p.text, p.size, col, if p.italic { Face::Italic } else { face });
        if let Some((y, x0, x1)) = p.under {
            cv.line(c.pos + vec2(x0, y), c.pos + vec2(x1, y), (c.size * 0.06).max(0.5), col);
        }
    }
}

/// A piece of a caption drawn in one go: its place (from the caption's corner), text, size and
/// underline (height, from, to).
pub struct Piece {
    pub at: Vec2,
    pub text: String,
    pub size: f32,
    pub under: Option<(f32, f32, f32)>,
    /// In italics: the "H" of indicated hydrogen in a name ("2H-pyran").
    pub italic: bool,
}

/// Lay out a caption: lines lined up as the caption says, runs in sub- and superscript, and
/// underlines. Also the size of the whole.
pub fn caption_layout(c: &Caption, cv: &mut dyn Canvas) -> (Vec<Piece>, Vec2) {
    use crate::doc::{MARK_ITALIC, MARK_SUB, MARK_SUP, MARK_UNDER, TextAlign};
    let face = caption_face(c);
    let h = cv.measure("Hg", c.size, face).y;
    let justify = c.align == TextAlign::Justify;
    // Each line: pieces of (text, kind: 0 plain, 1 sub, 2 sup; underline; ends in a space).
    let mut lines: Vec<Vec<(String, u8, bool, bool, bool)>> = Vec::new();
    let mut i = 0;
    for line in c.text.split('\n') {
        let mut out: Vec<(String, u8, bool, bool, bool)> = Vec::new();
        let mut k = 0;
        for (run, auto_sub) in caption_runs(line, c.formula) {
            for ch in run.chars() {
                let m = c.mark(i + k);
                let kind = if auto_sub || m & MARK_SUB != 0 { 1 } else if m & MARK_SUP != 0 { 2 } else { 0 };
                let under = m & MARK_UNDER != 0;
                let it = m & MARK_ITALIC != 0;
                match out.last_mut() {
                    Some(last) if last.1 == kind && last.2 == under && last.4 == it && !(justify && last.3) => last.0.push(ch),
                    _ => out.push((ch.to_string(), kind, under, false, it)),
                }
                if ch == ' ' {
                    out.last_mut().unwrap().3 = true;
                }
                k += 1;
            }
        }
        i += line.chars().count() + 1;
        lines.push(out);
    }
    let widths: Vec<Vec<f32>> = lines.iter().map(|l| l.iter().map(|p| cv.measure(&p.0, if p.1 == 0 { c.size } else { c.size * 0.7 }, if p.4 { Face::Italic } else { face }).x).collect()).collect();
    let line_w: Vec<f32> = widths.iter().map(|w| w.iter().sum()).collect();
    let full = line_w.iter().copied().fold(4.0f32, f32::max);
    let mut pieces = Vec::new();
    let n = lines.len();
    let mut bottom = h * n.max(1) as f32;
    for (li, (line, ws)) in lines.into_iter().zip(&widths).enumerate() {
        let spare = full - line_w[li];
        let gaps = line.iter().filter(|p| p.3).count() - usize::from(line.last().is_some_and(|p| p.3));
        let (mut x, gap) = match c.align {
            TextAlign::Left => (0.0, 0.0),
            TextAlign::Center => (spare / 2.0, 0.0),
            TextAlign::Right => (spare, 0.0),
            TextAlign::Justify if li + 1 < n && gaps > 0 => (0.0, spare / gaps as f32),
            TextAlign::Justify => (0.0, 0.0),
        };
        let y = li as f32 * h;
        let count = line.len();
        for (pi, ((text, kind, under, space, italic), w)) in line.into_iter().zip(ws).enumerate() {
            let (size, dy) = match kind {
                1 => (c.size * 0.7, h * 0.4),
                2 => (c.size * 0.7, -h * 0.1),
                _ => (c.size, 0.0),
            };
            let extra = if space && pi + 1 < count { gap } else { 0.0 };
            // The underline follows the piece's own baseline, so it clears a lowered subscript.
            let ph = h * size / c.size;
            bottom = bottom.max(y + dy + ph);
            pieces.push(Piece { at: vec2(x, y + dy), text, size, under: under.then_some((y + dy + ph * 0.92, x, x + w + extra)), italic });
            x += w + extra;
        }
    }
    (pieces, vec2(full, bottom))
}

pub fn caption_size(c: &Caption, cv: &mut dyn Canvas) -> Vec2 {
    if c.seq.is_some() {
        let lines = crate::sequence::shown_lines(&c.text);
        let h = cv.measure("Hg", c.size, Face::Mono).y * 1.1;
        let w = lines
            .iter()
            .map(|l| if l.header { cv.measure(&l.text, c.size, Face::Bold).x } else { cv.measure(&format!("{}{}", l.number, l.text), c.size, Face::Mono).x })
            .fold(4.0f32, f32::max);
        return vec2(w, h * lines.len().max(1) as f32);
    }
    caption_layout(c, cv).1
}

// ---------------------------------------------------------------------------
// On-screen canvas

pub struct EguiCanvas<'a> {
    pub painter: &'a egui::Painter,
    pub origin: Pos2,
    pub zoom: f32,
}

pub fn font_family(face: Face) -> egui::FontFamily {
    match face {
        Face::Regular => egui::FontFamily::Name("chem".into()),
        Face::Bold => egui::FontFamily::Name("chem-bold".into()),
        Face::Italic => egui::FontFamily::Name("chem-italic".into()),
        Face::Serif => egui::FontFamily::Name("chem-serif".into()),
        Face::SerifBold => egui::FontFamily::Name("chem-serif-bold".into()),
        Face::Mono => egui::FontFamily::Monospace,
    }
}

impl EguiCanvas<'_> {
    pub fn to_screen(&self, p: Pos2) -> Pos2 {
        self.origin + p.to_vec2() * self.zoom
    }
}

impl Canvas for EguiCanvas<'_> {
    fn line(&mut self, a: Pos2, b: Pos2, w: f32, c: Color32) {
        self.painter.line_segment([self.to_screen(a), self.to_screen(b)], (w * self.zoom, c));
    }
    fn polyline(&mut self, pts: &[Pos2], w: f32, c: Color32) {
        let p: Vec<Pos2> = pts.iter().map(|p| self.to_screen(*p)).collect();
        self.painter.add(egui::Shape::line(p, egui::Stroke::new(w * self.zoom, c)));
    }
    fn poly(&mut self, pts: &[Pos2], fill: Color32) {
        let p: Vec<Pos2> = pts.iter().map(|p| self.to_screen(*p)).collect();
        // Triangulate as a fan (shapes here are convex or nearly).
        let mut mesh = egui::Mesh::default();
        for q in &p {
            mesh.colored_vertex(*q, fill);
        }
        for k in 1..p.len().saturating_sub(1) {
            mesh.add_triangle(0, k as u32, k as u32 + 1);
        }
        self.painter.add(egui::Shape::mesh(mesh));
    }
    fn circle(&mut self, c: Pos2, r: f32, fill: Option<Color32>, stroke: Option<(f32, Color32)>) {
        let c = self.to_screen(c);
        if let Some(f) = fill {
            self.painter.circle_filled(c, r * self.zoom, f);
        }
        if let Some((w, col)) = stroke {
            self.painter.circle_stroke(c, r * self.zoom, (w * self.zoom, col));
        }
    }
    fn rect(&mut self, r: Rect, w: f32, c: Color32, rounding: f32) {
        let r = Rect::from_two_pos(self.to_screen(r.min), self.to_screen(r.max));
        self.painter.rect_stroke(r, rounding * self.zoom, (w * self.zoom, c), egui::StrokeKind::Middle);
    }
    fn ellipse(&mut self, r: Rect, w: f32, c: Color32) {
        let r = Rect::from_two_pos(self.to_screen(r.min), self.to_screen(r.max));
        self.painter.add(egui::Shape::ellipse_stroke(r.center(), r.size() / 2.0, (w * self.zoom, c)));
    }
    fn text(&mut self, pos: Pos2, s: &str, size: f32, c: Color32, face: Face) {
        if size * self.zoom < 1.0 {
            return;
        }
        let g = self.painter.layout_no_wrap(s.to_string(), egui::FontId::new(size * self.zoom, font_family(face)), c);
        self.painter.galley(self.to_screen(pos), g, c);
    }
    fn measure(&mut self, s: &str, size: f32, face: Face) -> Vec2 {
        let z = self.zoom.max(0.05);
        let g = self.painter.layout_no_wrap(s.to_string(), egui::FontId::new(size * z, font_family(face)), Color32::BLACK);
        g.size() / z
    }
}

// ---------------------------------------------------------------------------
// SVG canvas

pub struct SvgCanvas<'a> {
    pub out: String,
    pub ctx: &'a egui::Context,
    pub offset: Vec2,
}

fn hex(c: Color32) -> String {
    format!("#{:02x}{:02x}{:02x}", c.r(), c.g(), c.b())
}

fn esc(s: &str) -> String {
    s.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;")
}

impl SvgCanvas<'_> {
    fn p(&self, p: Pos2) -> Pos2 {
        p + self.offset
    }
}

impl Canvas for SvgCanvas<'_> {
    fn line(&mut self, a: Pos2, b: Pos2, w: f32, c: Color32) {
        let (a, b) = (self.p(a), self.p(b));
        self.out.push_str(&format!(
            "<line x1=\"{:.2}\" y1=\"{:.2}\" x2=\"{:.2}\" y2=\"{:.2}\" stroke=\"{}\" stroke-width=\"{:.2}\" stroke-linecap=\"round\"/>\n",
            a.x, a.y, b.x, b.y, hex(c), w
        ));
    }
    fn polyline(&mut self, pts: &[Pos2], w: f32, c: Color32) {
        let s: Vec<String> = pts.iter().map(|p| { let p = self.p(*p); format!("{:.2},{:.2}", p.x, p.y) }).collect();
        self.out.push_str(&format!(
            "<polyline points=\"{}\" fill=\"none\" stroke=\"{}\" stroke-width=\"{:.2}\" stroke-linejoin=\"round\"/>\n",
            s.join(" "), hex(c), w
        ));
    }
    fn poly(&mut self, pts: &[Pos2], fill: Color32) {
        let s: Vec<String> = pts.iter().map(|p| { let p = self.p(*p); format!("{:.2},{:.2}", p.x, p.y) }).collect();
        self.out.push_str(&format!("<polygon points=\"{}\" fill=\"{}\"/>\n", s.join(" "), hex(fill)));
    }
    fn circle(&mut self, c: Pos2, r: f32, fill: Option<Color32>, stroke: Option<(f32, Color32)>) {
        let c = self.p(c);
        let f = fill.map(hex).unwrap_or("none".into());
        let (sw, sc) = stroke.map(|(w, c)| (w, hex(c))).unwrap_or((0.0, "none".into()));
        self.out.push_str(&format!("<circle cx=\"{:.2}\" cy=\"{:.2}\" r=\"{:.2}\" fill=\"{}\" stroke=\"{}\" stroke-width=\"{:.2}\"/>\n", c.x, c.y, r, f, sc, sw));
    }
    fn rect(&mut self, r: Rect, w: f32, c: Color32, rounding: f32) {
        let m = self.p(r.min);
        self.out.push_str(&format!(
            "<rect x=\"{:.2}\" y=\"{:.2}\" width=\"{:.2}\" height=\"{:.2}\" rx=\"{:.2}\" fill=\"none\" stroke=\"{}\" stroke-width=\"{:.2}\"/>\n",
            m.x, m.y, r.width(), r.height(), rounding, hex(c), w
        ));
    }
    fn ellipse(&mut self, r: Rect, w: f32, c: Color32) {
        let ce = self.p(r.center());
        self.out.push_str(&format!(
            "<ellipse cx=\"{:.2}\" cy=\"{:.2}\" rx=\"{:.2}\" ry=\"{:.2}\" fill=\"none\" stroke=\"{}\" stroke-width=\"{:.2}\"/>\n",
            ce.x, ce.y, r.width() / 2.0, r.height() / 2.0, hex(c), w
        ));
    }
    fn text(&mut self, pos: Pos2, s: &str, size: f32, c: Color32, face: Face) {
        let p = self.p(pos);
        let h = self.measure("C", size, face).y;
        let weight = if matches!(face, Face::Bold | Face::SerifBold) { " font-weight=\"bold\"" } else { "" };
        let style = if face == Face::Italic { " font-style=\"italic\"" } else { "" };
        let family = match face {
            Face::Serif | Face::SerifBold => "Times New Roman, Times, serif",
            Face::Mono => "Courier New, Courier, monospace",
            _ => "Arial, Helvetica, sans-serif",
        };
        self.out.push_str(&format!(
            "<text x=\"{:.2}\" y=\"{:.2}\" font-family=\"{}\" font-size=\"{:.2}\" fill=\"{}\"{}{}>{}</text>\n",
            p.x, p.y + h * 0.78, family, size, hex(c), weight, style, esc(s)
        ));
    }
    fn measure(&mut self, s: &str, size: f32, face: Face) -> Vec2 {
        self.ctx.fonts_mut(|f| f.layout_no_wrap(s.to_string(), egui::FontId::new(size, font_family(face)), Color32::BLACK).size())
    }
}

/// What a picture of the drawing shows: everything drawn with `margin` around it, and every
/// atom label whole, also one that reaches beyond the margin.
pub fn picture_bounds(doc: &Doc, margin: f32) -> Rect {
    let b = doc.bounds_of(None).unwrap_or(Rect::from_min_size(Pos2::ZERO, vec2(100.0, 100.0))).expand(margin);
    let rings = OnceCell::new();
    (0..doc.atoms.len())
        .filter(|&i| doc.atoms[i].monomer.is_none() && shows_label(doc, i))
        .fold(b, |r, i| r.union(layout_beside(doc, i, &mut lettering::Ruler, &rings, 2).full_box.expand(BOND_LEN * 0.1)))
}

pub fn to_svg(doc: &Doc, ctx: &egui::Context, color_atoms: bool) -> String {
    let bounds = picture_bounds(doc, BOND_LEN);
    let mut cv = SvgCanvas { out: String::new(), ctx, offset: -bounds.min.to_vec2() };
    draw_doc(doc, &mut cv, &RenderOpts { color_atoms, warnings: false, hide_caption: None });
    // Printed size follows the style's bond length.
    let k = doc.style.bond_length / BOND_LEN;
    format!(
        "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{:.1}pt\" height=\"{:.1}pt\" viewBox=\"0 0 {:.2} {:.2}\">\n<rect width=\"100%\" height=\"100%\" fill=\"{}\"/>\n{}</svg>\n",
        bounds.width() * k, bounds.height() * k, bounds.width(), bounds.height(), hex(doc.style.paper()), cv.out
    )
}

#[allow(dead_code)]
pub fn bond_set(doc: &Doc, sel: &Selection) -> HashSet<usize> {
    doc.bonds
        .iter()
        .enumerate()
        .filter(|(_, b)| sel.atoms.contains(&b.a) && sel.atoms.contains(&b.b))
        .map(|(i, _)| i)
        .collect()
}
