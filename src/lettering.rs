//! Bonds and signs beside atom labels, as the IUPAC drawing recommendations of 2008 ask for
//! them: a bond points at the middle of the letter and stops close to the letter itself
//! (GR-2.1.5), a label never hides a bond (GR-1.1, GR-2.1.6), and a charge takes a free place
//! beside its atom, while the bonds are not changed to make room for it (GR-5.1).
//!
//! For the styles that ask for it (`Style::lettering`). The others stop a bond at a box
//! around the label, which in a style with short bonds can hide a bond between two letters.

use crate::doc::*;
use crate::render::{Canvas, Face, double_side};
use egui::{Color32, Pos2, Rect, Vec2, pos2, vec2};

/// The part of a bond between two written atoms that stays visible where the style's margin
/// would leave less.
const SEEN: f32 = 0.3;
/// The least gap between a letter and a bond, as a part of the style's margin.
const TIGHT: f32 = 0.5;
/// Where the letters stand in a line of text: the baseline, as a part of the line's height.
const BASE: f32 = 0.78;

/// Arial's letters A–Z, a–z and digits, and those of Times New Roman, in thousandths of the
/// font size: advance, then left, right, bottom and top of the ink.
#[rustfmt::skip]
const SANS: [[i16; 5]; 62] = [
    [667, -1, 668, 0, 716], [667, 73, 614, 0, 716], [722, 50, 683, -12, 728], [722, 77, 669, 0, 716], [667, 79, 613, 0, 716], [611, 82, 565, 0, 716],
    [778, 53, 715, -12, 728], [722, 80, 642, 0, 716], [278, 93, 188, 0, 716], [500, 27, 422, -12, 716], [667, 73, 665, 0, 716], [556, 73, 521, 0, 716],
    [833, 74, 757, 0, 716], [722, 76, 640, 0, 716], [778, 48, 733, -12, 729], [667, 77, 624, 0, 716], [778, 43, 741, -56, 729], [722, 79, 709, 0, 716],
    [667, 45, 615, -12, 728], [611, 23, 591, 0, 716], [722, 79, 642, -12, 716], [667, 4, 659, 0, 716], [944, 12, 933, 0, 716], [667, 4, 661, 0, 716],
    [667, 3, 659, 0, 716], [611, 20, 586, 0, 716], [556, 36, 514, -12, 530], [556, 65, 515, -12, 716], [500, 39, 491, -12, 530], [556, 34, 484, -12, 716],
    [556, 37, 515, -12, 530], [278, 9, 312, 0, 728], [556, 32, 489, -210, 530], [556, 66, 488, 0, 716], [222, 66, 154, 0, 716], [222, -46, 153, -210, 716],
    [500, 66, 496, 0, 716], [222, 64, 152, 0, 716], [833, 66, 769, 0, 530], [556, 66, 487, 0, 530], [556, 33, 519, -12, 530], [556, 66, 516, -199, 530],
    [556, 35, 484, -199, 530], [333, 65, 347, 0, 530], [500, 31, 461, -12, 530], [278, 18, 271, -7, 700], [556, 64, 484, -12, 519], [500, 13, 488, 0, 519],
    [722, 3, 714, 0, 519], [500, 7, 493, 0, 519], [500, 16, 491, -210, 519], [500, 20, 479, 0, 519], [556, 42, 508, -12, 719], [556, 109, 373, 0, 719],
    [556, 29, 503, 0, 719], [556, 42, 511, -13, 719], [556, 13, 508, 0, 716], [556, 42, 516, -12, 706], [556, 38, 510, -12, 719], [556, 47, 511, 0, 707],
    [556, 41, 512, -12, 719], [556, 42, 512, -12, 719],
];
#[rustfmt::skip]
const SERIF: [[i16; 5]; 62] = [
    [722, 8, 711, 0, 677], [667, 17, 612, 0, 662], [667, 36, 632, -15, 677], [722, 17, 684, 0, 662], [611, 21, 588, 0, 662], [556, 16, 515, 0, 662],
    [722, 35, 708, -15, 677], [722, 17, 702, 0, 662], [333, 25, 309, 0, 662], [389, 21, 383, -15, 662], [722, 17, 730, 0, 662], [611, 20, 589, 0, 662],
    [889, 17, 868, 0, 662], [722, -13, 708, -11, 662], [722, 35, 684, -15, 677], [556, 17, 521, 0, 662], [722, 35, 684, -196, 677], [667, 17, 676, 0, 662],
    [556, 62, 502, -15, 677], [611, 30, 586, 0, 662], [722, 5, 711, -16, 662], [722, 9, 710, -15, 662], [944, 13, 936, -15, 662], [722, 7, 710, 0, 662],
    [722, 9, 708, 0, 662], [611, 13, 583, 0, 662], [444, 36, 442, -9, 460], [500, -2, 465, -14, 694], [444, 34, 411, -14, 460], [500, 33, 502, -14, 694],
    [444, 37, 416, -14, 461], [333, 39, 435, 0, 693], [500, 30, 482, -216, 460], [500, 6, 494, 0, 694], [278, 29, 253, 0, 694], [278, -77, 195, -216, 695],
    [500, 8, 506, 0, 694], [278, 30, 257, 0, 694], [778, 8, 773, 0, 460], [500, 6, 496, 0, 460], [500, 34, 465, -14, 460], [500, -3, 466, -214, 460],
    [500, 33, 500, -214, 460], [333, 6, 339, 0, 460], [389, 49, 354, -14, 460], [278, 10, 279, -7, 594], [500, 1, 499, -14, 447], [500, 8, 491, -14, 447],
    [722, 6, 713, -14, 447], [500, 13, 488, 0, 447], [500, 6, 494, -216, 447], [444, 20, 428, 0, 447], [500, 36, 464, -12, 676], [500, 117, 378, 0, 676],
    [500, 21, 458, 0, 676], [500, 41, 417, -12, 676], [500, 16, 465, 0, 676], [500, 48, 434, -12, 662], [500, 43, 461, -12, 676], [500, 37, 456, -14, 662],
    [500, 61, 442, -12, 676], [500, 40, 457, -14, 676],
];

/// Advance and ink box of a character, in parts of the font size.
fn glyph(c: char, serif: bool) -> [f32; 5] {
    let table = if serif { &SERIF } else { &SANS };
    let k = match c {
        'A'..='Z' => c as usize - 'A' as usize,
        'a'..='z' => 26 + c as usize - 'a' as usize,
        '0'..='9' => 52 + c as usize - '0' as usize,
        _ => {
            let g: [i16; 5] = match c {
                ' ' => [278, 0, 0, 0, 0],
                '+' => [584, 56, 528, 116, 589],
                '−' | '–' => [584, 56, 528, 312, 394],
                '-' => [333, 32, 302, 215, 303],
                '•' => [350, 53, 301, 227, 474],
                '(' | ')' | '[' | ']' => [333, 40, 297, -210, 728],
                '\'' | '′' => [190, 60, 194, 462, 716],
                ',' | '.' => [278, 83, 191, -142, 100],
                _ => [600, 50, 550, 0, 716],
            };
            return g.map(|v| v as f32 / 1000.0);
        }
    };
    table[k].map(|v| v as f32 / 1000.0)
}

/// How far below the top of a line of text the middle of a capital letter lies.
pub fn middle(height: f32, size: f32, serif: bool) -> f32 {
    height * BASE - size * if serif { 0.331 } else { 0.358 }
}

/// One letter as it is drawn: the box of its ink, whether its corners are empty (O, C, S), and
/// whether it is a small one below the line or raised.
#[derive(Clone, Copy, Debug)]
pub struct Ink {
    pub at: Rect,
    pub round: bool,
    pub small: bool,
}

/// The letters of a text written at `pos` (its top-left corner), with its measured width and
/// height.
pub fn inks(text: &str, pos: Pos2, extent: Vec2, size: f32, serif: bool) -> Vec<Ink> {
    let all: f32 = text.chars().map(|c| glyph(c, serif)[0]).sum::<f32>() * size;
    // (Another font than expected: the letters share the width it takes.)
    let wide = if all > 0.0 { extent.x / all } else { 1.0 };
    let base = pos.y + extent.y * BASE;
    let mut x = pos.x;
    let mut out = Vec::new();
    for c in text.chars() {
        let [adv, l, r, b, t] = glyph(c, serif);
        if r > l {
            let at = Rect::from_min_max(pos2(x + l * size * wide, base - t * size), pos2(x + r * size * wide, base - b * size));
            out.push(Ink { at, round: "OCGQSaceosg03689".contains(c), small: false });
        }
        x += adv * size * wide;
    }
    out
}

/// Where the line from `p` along `d` leaves an ellipse about the origin (0: it misses it, or
/// has it behind).
fn leaves_round(p: Vec2, d: Vec2, a: f32, b: f32) -> f32 {
    let (px, py, dx, dy) = (p.x / a, p.y / b, d.x / a, d.y / b);
    let (q, h, c) = (dx * dx + dy * dy, px * dx + py * dy, px * px + py * py - 1.0);
    let disc = h * h - q * c;
    if q <= 0.0 || disc < 0.0 { 0.0 } else { ((disc.sqrt() - h) / q).max(0.0) }
}

/// The same for a box, `a` and `b` its half width and half height.
fn leaves_box(p: Vec2, d: Vec2, a: f32, b: f32) -> f32 {
    let (mut t0, mut t1) = (0.0f32, f32::MAX);
    for (o, v, h) in [(p.x, d.x, a), (p.y, d.y, b)] {
        if v.abs() < 1e-5 {
            if o.abs() > h {
                return 0.0;
            }
        } else {
            let (s, e) = ((-h - o) / v, (h - o) / v);
            t0 = t0.max(s.min(e));
            t1 = t1.min(s.max(e));
        }
    }
    if t1 > t0 && t1 < f32::MAX { t1 } else { 0.0 }
}

impl Ink {
    /// How far a line from `from` along `dir` has to run to be clear of the letter by `gap`
    /// (0 when it does not come that close to it).
    fn reach(&self, from: Pos2, dir: Vec2, gap: f32) -> f32 {
        let (a, b) = (self.at.width() / 2.0, self.at.height() / 2.0);
        let p = from - self.at.center();
        if self.round {
            return leaves_round(p, dir, a + gap, b + gap);
        }
        // A box with round corners about it: two boxes and four discs.
        let mut t = leaves_box(p, dir, a + gap, b).max(leaves_box(p, dir, a, b + gap));
        for c in [vec2(a, b), vec2(a, -b), vec2(-a, b), vec2(-a, -b)] {
            t = t.max(leaves_round(p - c, dir, gap, gap));
        }
        t
    }
}

/// How far the lines of a bond lie beside its middle line, at its first and at its second atom.
/// `side`: where the second line of a double bond goes (`double_side`); `st`: the style at the
/// size of the structure.
pub fn sides(b: &Bond, side: f32, st: &Style, k: f32) -> (Vec<f32>, Vec<f32>) {
    let gap = st.dbl_spacing * BOND_LEN * k;
    let same = |v: Vec<f32>| (v.clone(), v);
    match (b.order, b.stereo) {
        (2, _) if side == 0.0 => same(vec![-gap / 2.0, gap / 2.0]),
        (2, _) => same(vec![0.0, gap * side]),
        (3, _) => same(vec![-gap, 0.0, gap]),
        (_, Stereo::Wedge | Stereo::Hash) => {
            let w = st.wedge_width / 2.0;
            (vec![0.0], vec![-w, 0.0, w])
        }
        (_, Stereo::Bold | Stereo::Hashed) => {
            let w = st.bold_width / 2.0;
            same(vec![-w, 0.0, w])
        }
        _ => same(vec![0.0]),
    }
}

/// How far from its two atoms the lines of a bond begin: clear of the letters there by the
/// style's margin. The gaps close up, to half of it, when the bond would show less than `SEEN`
/// of its length.
pub fn ends(a: &[Ink], b: &[Ink], pa: Pos2, pb: Pos2, sa: &[f32], sb: &[f32], margin: f32) -> (f32, f32) {
    let len = (pb - pa).length();
    let dir = (pb - pa) / len.max(1e-3);
    let nrm = vec2(-dir.y, dir.x);
    let end = |ink: &[Ink], p: Pos2, d: Vec2, at: &[f32], gap: f32| -> f32 {
        at.iter().flat_map(|s| ink.iter().map(move |l| l.reach(p + nrm * *s, d, gap))).fold(0.0, f32::max)
    };
    let both = |gap: f32| (end(a, pa, dir, sa, gap), end(b, pb, -dir, sb, gap));
    let seen = |(ca, cb): (f32, f32)| len - ca - cb;
    let usual = both(margin);
    if seen(usual) >= SEEN * len {
        return usual;
    }
    let (mut lo, mut hi) = (margin * TIGHT, margin);
    if seen(both(lo)) >= SEEN * len {
        for _ in 0..8 {
            let mid = (lo + hi) / 2.0;
            if seen(both(mid)) >= SEEN * len { lo = mid } else { hi = mid }
        }
    }
    both(lo)
}

/// How far a bond has to run from its atom to be clear of the mass number before the symbol
/// (0: it passes under it). It may come closer to the number than to a letter.
pub fn past_number(number: &[Ink], p: Pos2, dir: Vec2, at: &[f32], margin: f32) -> f32 {
    let nrm = vec2(-dir.y, dir.x);
    at.iter().flat_map(|s| number.iter().map(move |l| l.reach(p + nrm * *s, dir, margin * TIGHT))).fold(0.0, f32::max)
}

/// The distance of a box from the line between two points (0 when it crosses the box).
fn apart(r: Rect, p: Pos2, q: Pos2) -> f32 {
    let v = q - p;
    let len = v.length();
    let hit = leaves_box(p - r.center(), v / len.max(1e-3), r.width() / 2.0, r.height() / 2.0);
    if r.contains(p) || r.contains(q) || (hit > 0.0 && entry(p - r.center(), v / len.max(1e-3), r.size() / 2.0) <= len) {
        return 0.0;
    }
    let to_line = |c: Pos2| {
        let t = ((c - p).dot(v) / (len * len).max(1e-6)).clamp(0.0, 1.0);
        (c - (p + v * t)).length()
    };
    [r.left_top(), r.right_top(), r.left_bottom(), r.right_bottom()].into_iter().map(to_line).chain([r.distance_to_pos(p), r.distance_to_pos(q)]).fold(f32::MAX, f32::min)
}

/// Where the line from `p` along `d` enters a box about the origin.
fn entry(p: Vec2, d: Vec2, half: Vec2) -> f32 {
    let mut t = 0.0f32;
    for (o, v, h) in [(p.x, d.x, half.x), (p.y, d.y, half.y)] {
        if v.abs() > 1e-5 {
            t = t.max(((-h - o) / v).min((h - o) / v));
        }
    }
    t
}

/// A charge sign (with the radical dot before it) that looks for its place.
pub struct Sign<'a> {
    /// The box of its ink where it is usually written: raised after the label.
    pub at: Rect,
    /// The atom's symbol, and the line of text it stands in.
    pub symbol: Rect,
    pub line: Rect,
    /// The label's letters, and those (with some of the signs) of the atoms nearby.
    pub own: &'a [Ink],
    pub others: &'a [Ink],
    /// The label is written from the bond to the left ("H3N", "HOOC"): so is its sign.
    pub reversed: bool,
    /// 0: it is a radical dot alone.
    pub charge: i32,
    /// With a radical dot, which never stands before the symbol (GR-5.3).
    pub dot: bool,
    /// With a mass number before the symbol, which a sign must not touch.
    pub isotope: bool,
}

/// How far the sign of atom `i` moves from its usual place to one that is free: at the top
/// right if it can be, else above the symbol, at the top left, below it (GR-5.1).
pub fn free_place(doc: &Doc, i: usize, rings: &[Vec<usize>], s: &Sign) -> Vec2 {
    let size = doc.atoms[i].label_size(doc.style.label_size);
    let (usual, half) = (s.at.center(), s.at.size() / 2.0);
    let left = s.line.min.x - (s.at.min.x - s.line.max.x).max(size * 0.08) - half.x;
    let mid = s.symbol.center();
    // (A minus sign close over a letter reads as a bar on it.)
    let lift = size * if s.charge < 0 { 0.16 } else { 0.09 };
    let higher = usual.y - size * 0.15;
    let right_up = [usual, pos2(usual.x, higher), pos2(usual.x + size * 0.15, usual.y), pos2(usual.x + size * 0.15, higher)];
    // Above the symbol, as near to its middle as the bonds let it.
    let above = [0.0, -0.1, 0.1, -0.2, 0.2, -0.3, 0.3, -0.4, 0.4].map(|x| pos2(mid.x + x * size, s.symbol.min.y - lift - half.y));
    let left_up = [pos2(left, usual.y), pos2(left, higher)];
    let below = [pos2(mid.x, s.symbol.max.y + lift + half.y)];
    let low = 2.0 * mid.y - usual.y;
    let rest_right = [pos2(usual.x, low), pos2(usual.x, mid.y)];
    let rest_left = [pos2(left, low), pos2(left, mid.y)];
    let end = doc.degree(i) <= 1;
    let no_left = s.dot || s.isotope;
    // At the left end of a level bond the sign goes to the left, as hydrogens do ("⁻O–C").
    let first = end && doc.neighbors(i).iter().any(|&n| (doc.atoms[n].pos - doc.atoms[i].pos).normalized().x > 0.9);
    let mut places: Vec<Pos2> = Vec::new();
    if first && !no_left {
        places.extend(left_up);
    }
    if !s.reversed {
        places.extend(right_up);
    }
    if end && !no_left {
        places.extend(left_up);
    }
    places.extend(above);
    if !end && !no_left {
        places.extend(left_up);
    }
    places.extend(below);
    if s.reversed {
        places.extend(right_up);
    }
    places.extend(rest_right);
    if !no_left {
        places.extend(rest_left);
    }
    let lines = strokes(doc, i, rings, s);
    // How well a place is clear of everything near it (1: enough).
    let clear = |c: Pos2| -> f32 {
        let r = Rect::from_center_size(c, half * 2.0);
        let mut worst = 9.0f32;
        for (p, q, w) in &lines {
            let v = *q - *p;
            // Close over a level line a minus sign reads as a second line of the bond, and a
            // plus sign as "±".
            let level = s.charge != 0 && v.y.abs() < 0.4 * v.x.abs() && r.max.x > p.x.min(q.x) && r.min.x < p.x.max(q.x);
            worst = worst.min((apart(r, *p, *q) - w) / (size * if level { 0.3 } else { 0.1 }));
        }
        let gap = |o: &Ink| {
            let (dx, dy) = ((o.at.min.x - r.max.x).max(r.min.x - o.at.max.x).max(0.0), (o.at.min.y - r.max.y).max(r.min.y - o.at.max.y).max(0.0));
            dx.hypot(dy)
        };
        for o in s.own {
            // (At its usual place it follows the letters of its own line.)
            let other_line = o.at.max.y < s.symbol.min.y || o.at.min.y > s.symbol.max.y;
            if c != usual || other_line {
                worst = worst.min(gap(o) / (size * 0.07));
            }
        }
        for o in s.others {
            // (Close after another symbol, or before one, the sign would read as that symbol's.)
            let beside = o.at.min.y < r.max.y && o.at.max.y > r.min.y;
            let need = if beside && c.x < s.symbol.min.x && o.at.max.x < r.min.x {
                0.7
            } else if beside && c.x > s.symbol.max.x && o.at.min.x > r.max.x {
                // (More where it stands before the middle of the other symbol.)
                if (c.y - o.at.center().y).abs() < size * 0.25 { 0.45 } else { 0.3 }
            } else {
                0.12
            };
            worst = worst.min(gap(o) / (size * need));
        }
        worst
    };
    let mut best = (usual, f32::MIN);
    for c in places {
        let w = clear(c);
        if w >= 1.0 {
            return c - usual;
        }
        if w > best.1 + 1e-3 {
            best = (c, w);
        }
    }
    best.0 - usual
}

/// The lines of the bonds near atom `i`, with half their width.
fn strokes(doc: &Doc, i: usize, rings: &[Vec<usize>], s: &Sign) -> Vec<(Pos2, Pos2, f32)> {
    let at = doc.atoms[i].pos;
    let k = doc.atoms[i].size;
    let st = &doc.style.scaled(k);
    let near = BOND_LEN * 3.0 * k;
    let mut out = Vec::new();
    for (bi, b) in doc.bonds.iter().enumerate() {
        let (mut p, mut q) = (doc.atoms[b.a].pos, doc.atoms[b.b].pos);
        let len = (q - p).length();
        if len < 1e-3 || (p - at).length() > near + len || apart(Rect::from_center_size(at, vec2(1.0, 1.0)), p, q) > near {
            continue;
        }
        let dir = (q - p) / len;
        let nrm = vec2(-dir.y, dir.x);
        let side = if b.order == 2 { double_side(doc, bi, rings) } else { 0.0 };
        let (sa, sb) = sides(b, side, st, k);
        // Its own bonds are seen from where they leave the symbol.
        let from = |d: Vec2| s.own.iter().filter(|l| s.symbol.contains(l.at.center())).map(|l| l.reach(at, d, st.margin * TIGHT)).fold(0.0, f32::max).min(len * 0.6);
        if b.a == i {
            p += dir * from(dir);
        } else if b.b == i {
            q -= dir * from(-dir);
        }
        for n in 0..sa.len().max(sb.len()) {
            let (x, y) = (sa[n.min(sa.len() - 1)], sb[n.min(sb.len() - 1)]);
            out.push((p + nrm * x, q + nrm * y, st.line_width * 0.5));
        }
    }
    out
}

/// Measures text without a window, with the widths of the letters above: for what is worked
/// out where nothing is drawn, such as the places of the signs in a file.
pub struct Ruler;

impl Canvas for Ruler {
    fn line(&mut self, _: Pos2, _: Pos2, _: f32, _: Color32) {}
    fn polyline(&mut self, _: &[Pos2], _: f32, _: Color32) {}
    fn poly(&mut self, _: &[Pos2], _: Color32) {}
    fn circle(&mut self, _: Pos2, _: f32, _: Option<Color32>, _: Option<(f32, Color32)>) {}
    fn rect(&mut self, _: Rect, _: f32, _: Color32, _: f32) {}
    fn ellipse(&mut self, _: Rect, _: f32, _: Color32) {}
    fn text(&mut self, _: Pos2, _: &str, _: f32, _: Color32, _: Face) {}
    fn measure(&mut self, s: &str, size: f32, face: Face) -> Vec2 {
        let serif = matches!(face, Face::Serif | Face::SerifBold);
        vec2(s.chars().map(|c| glyph(c, serif)[0]).sum::<f32>() * size, size * 1.15)
    }
}
