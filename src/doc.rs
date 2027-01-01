//! The drawing: atoms, bonds, arrows, captions and shapes, plus editing helpers.

use egui::{Pos2, Vec2, pos2, vec2};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeSet, HashSet};

pub const BOND_LEN: f32 = 30.0;

/// Metals that bind ligands through donor atoms: the d block, lanthanides and actinides, and
/// the main-group metals.
pub fn is_metal_el(z: u8) -> bool {
    matches!(z, 3 | 4 | 11 | 12 | 13 | 19 | 20 | 21..=31 | 37 | 38 | 39..=50 | 55 | 56 | 57..=83 | 87..=103)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize, Default)]
pub enum Stereo {
    #[default]
    None,
    Wedge,
    Hash,
    Wavy,
    Bold,
    Dashed,
    /// Hashed bond of even width (not a wedge).
    Hashed,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize, Default)]
pub enum DblPos {
    #[default]
    Auto,
    Left,
    Right,
    Center,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum ArrowKind {
    Reaction,
    Line,
    Equilibrium,
    Retro,
    Resonance,
    Curved,
    Dashed,
    NoGo,
    /// An outlined block arrow.
    Hollow,
    /// Equilibrium lying to one side: the reverse arrow is shorter.
    Unbalanced,
    /// A reaction arrow crossed by two slashes.
    NoGoHash,
    /// Rotation about an axis: an elliptical loop with a head.
    Rotation,
}

/// How big an arrowhead is (the three columns of the arrow palette).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize, Default)]
pub enum HeadSize {
    #[default]
    Large,
    Medium,
    Small,
}

impl HeadSize {
    pub fn scale(self) -> f32 {
        match self {
            HeadSize::Large => 1.0,
            HeadSize::Medium => 0.78,
            HeadSize::Small => 0.58,
        }
    }
}

/// Which side of the arrowhead is drawn: both (full) or one barb (a half head, as for
/// one-electron "fishhook" arrows).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize, Default)]
pub enum Half {
    #[default]
    Full,
    /// The barb on the left of the direction of travel (above a left-to-right arrow).
    Left,
    Right,
}

/// Extra look of an arrow beyond its kind. All default values give the plain arrow.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize, Default)]
pub struct ArrowStyle {
    #[serde(default)]
    pub size: HeadSize,
    /// A long, wide head.
    #[serde(default)]
    pub wide: bool,
    #[serde(default)]
    pub half: Half,
    /// Curved arrows: the angle the arc turns through, in degrees; the sign picks the side it
    /// bulges to. 0 is the gentle default curve. Rotation arrows: the sign is the direction.
    #[serde(default)]
    pub arc: f32,
    /// A head at the tail end as well (curved arrows).
    #[serde(default)]
    pub both: bool,
}

impl ArrowStyle {
    pub fn is_default(&self) -> bool {
        *self == ArrowStyle::default()
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize, Default)]
pub enum ShapeKind {
    #[default]
    Rect,
    RoundRect,
    Ellipse,
    Brackets,
    Parens,
    /// A straight line from `min` to `max` (the two ends, in drawing order; not a box).
    Line,
}

/// How a shape's outline is drawn.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize, Default)]
pub enum LineDash {
    #[default]
    Solid,
    /// Long dashes.
    Dashed,
    /// Short dashes.
    Short,
    /// Long and short dashes in turn.
    LongShort,
    Dotted,
}

impl LineDash {
    pub const ALL: [LineDash; 5] = [LineDash::Solid, LineDash::Dashed, LineDash::Short, LineDash::LongShort, LineDash::Dotted];
    pub fn name(self) -> &'static str {
        match self {
            LineDash::Solid => crate::lang::tr("Solid"),
            LineDash::Dashed => crate::lang::tr("Long dashes"),
            LineDash::Short => crate::lang::tr("Short dashes"),
            LineDash::LongShort => crate::lang::tr("Long and short dashes"),
            LineDash::Dotted => crate::lang::tr("Dotted"),
        }
    }
    pub fn key(self) -> &'static str {
        match self {
            LineDash::Solid => "solid",
            LineDash::Dashed => "dashed",
            LineDash::Short => "short",
            LineDash::LongShort => "longshort",
            LineDash::Dotted => "dotted",
        }
    }
    pub fn from_key(k: &str) -> Option<LineDash> {
        LineDash::ALL.into_iter().find(|d| d.key() == k)
    }
    fn is_solid(&self) -> bool {
        *self == LineDash::Solid
    }
}

pub type Rgb = [u8; 3];

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Atom {
    pub pos: Pos2,
    /// Atomic number; 0 means a free-text label (see `label`).
    pub el: u8,
    #[serde(default)]
    pub charge: i8,
    #[serde(default)]
    pub isotope: u16,
    /// The name reader's own marks: which stereodescriptors of the name being read point at
    /// this atom, one bit each. They live only while a name is read and are never saved.
    #[serde(skip)]
    pub tags: u32,
    #[serde(default)]
    pub radical: u8,
    /// Group label such as "OMe" or "CO2H" (formula comes from the label).
    #[serde(default)]
    pub label: Option<String>,
    #[serde(default)]
    pub color: Option<Rgb>,
    /// Data from the opened file that this app does not edit, written back on save.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub extra: Option<Box<Extra>>,
    /// Hydrogens the drawing states, where they take the atom past its usual bonding number
    /// (λ⁴ sulfur, λ⁵ phosphorus): "[SH2]" in a ring, written in a name as "1λ⁴". Where the
    /// count is the usual one it is left out and the bonds say it.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub hydrogens: Option<u8>,
    /// Show this atom's symbol with its hydrogens (a carbon written "CH3"), the count
    /// following its bonds: CH4 → CH3 → CH2 → CH as bonds are added.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub show: bool,
    /// A unit of a biopolymer sequence (amino acid, sugar, base, phosphate, linker), or one
    /// of the sequence's end caps: drawn as a coloured shape with its code.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub monomer: Option<Box<Monomer>>,
    /// Size relative to the document style (1: as set): a structure scaled with Object ▸ Scale
    /// or the selection's corners draws its labels, bond widths and spacing this much larger.
    #[serde(default = "one", skip_serializing_if = "is_one")]
    pub size: f32,
    /// Size of the atom's label relative to the document's label size (1: as set), on top of
    /// `size`; set with Structure ▸ Atom Label Size.
    #[serde(default = "one", skip_serializing_if = "is_one")]
    pub font: f32,
    /// How far the charge sign was dragged from its usual place (drawing units).
    #[serde(default, skip_serializing_if = "is_zero2")]
    pub charge_off: [f32; 2],
    /// How far the isotope number was dragged from its usual place.
    #[serde(default, skip_serializing_if = "is_zero2")]
    pub iso_off: [f32; 2],
    /// Group number (0: not in a group): objects of a group are selected together.
    #[serde(default, skip_serializing_if = "is_zero")]
    pub grouped: u32,
    /// The point of a variable attachment (label "*"): its bond goes to one of the atoms of the
    /// ring the point lies in, or of those listed here (see `variable`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub among: Option<Box<Vec<usize>>>,
}

fn is_zero2(v: &[f32; 2]) -> bool {
    v[0] == 0.0 && v[1] == 0.0
}

/// A mark written beside an atom's symbol that can be dragged on its own.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AtomMark {
    Charge,
    Isotope,
}

fn one() -> f32 {
    1.0
}

fn is_one(v: &f32) -> bool {
    (*v - 1.0).abs() < 1e-6
}

/// What a monomer of a biopolymer is, as the original's HELM editor stores it.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct Monomer {
    pub role: MonomerRole,
    /// Polymer type: peptide (amino acids), nucleic acid (sugars, bases, phosphates), or a
    /// chemical linker.
    pub polymer: Polymer,
    /// Backbone unit (amino acid, sugar, phosphate) or branch (nucleobase).
    #[serde(default)]
    pub branch: bool,
    pub symbol: String,
    #[serde(default)]
    pub name: String,
    /// The natural monomer it is a variant of ("A" for N-methylalanine); picks the colour.
    #[serde(default)]
    pub analog: String,
    /// Formula of the residue without its attachment caps ("C3H5NO" for alanine); empty when
    /// it has none (ambiguity codes such as X).
    #[serde(default)]
    pub formula: String,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum MonomerRole {
    #[default]
    Unit,
    /// The cap at either end of a chain ("H", "OH").
    Terminus,
    /// The cap on an unused side attachment (hidden, as the original does).
    Branch,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum Polymer {
    #[default]
    Peptide,
    Nucleic,
    Chem,
}

impl Monomer {
    /// The shape it is drawn as.
    pub fn shape(&self) -> MonomerShape {
        match (self.polymer, self.branch) {
            (Polymer::Peptide, _) => MonomerShape::Circle,
            (Polymer::Nucleic, true) => MonomerShape::Trapezoid,
            (Polymer::Nucleic, false) if self.is_phosphate() => MonomerShape::Diamond,
            (Polymer::Nucleic, false) => MonomerShape::Heptagon,
            (Polymer::Chem, _) => MonomerShape::Rect,
        }
    }
    /// Phosphates and other linkers of the nucleic-acid backbone.
    pub fn is_phosphate(&self) -> bool {
        let n = self.name.to_ascii_lowercase();
        self.symbol == "P" || self.symbol == "sP" || n.contains("phosph") || n.contains("linker")
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum MonomerShape {
    Circle,
    Heptagon,
    Diamond,
    Trapezoid,
    Rect,
}

impl Atom {
    /// The label's font size in drawing units, for the given document label size.
    pub fn label_size(&self, style_size: f32) -> f32 {
        style_size * self.size * self.font
    }

    pub fn new(pos: Pos2, el: u8) -> Self {
        Atom { pos, el, charge: 0, isotope: 0, tags: 0, radical: 0, label: None, color: None, extra: None, hydrogens: None, show: false, monomer: None, size: 1.0, charge_off: [0.0; 2], iso_off: [0.0; 2], grouped: 0, font: 1.0, among: None }
    }

    /// A label that only names one element and its hydrogens ("CH3", "H3C", "CH2", "NH2",
    /// "OH") becomes that element, shown, so the number of hydrogens follows the bonds
    /// instead of staying as written.
    pub fn simplify_label(&mut self) {
        let Some(mut l) = self.label.as_deref().map(|l| l.trim().to_string()) else { return };
        // Monomer codes ("I" is isoleucine, not iodine) and sequence caps stay as they are.
        if l == "D" || l == "T" || self.monomer.is_some() {
            return;
        }
        // A charge written at the end: "NH3+", "PH4+", "O-", "Fe3+" (a digit right after an
        // H counts hydrogens, so "NH3+" is +1, not +3).
        let mut charge = 0i8;
        if l.chars().count() > 1 && l.ends_with(['+', '-', '−']) {
            let sign: i8 = if l.ends_with('+') { 1 } else { -1 };
            l.pop();
            let mut digits = String::new();
            while l.len() > 1 && l.ends_with(|c: char| c.is_ascii_digit()) && !l[..l.len() - 1].ends_with('H') {
                digits.insert(0, l.pop().unwrap());
            }
            charge = sign * digits.parse::<i8>().unwrap_or(1);
        }
        let (z, rest) = crate::cdx::interpret_label(&l);
        if rest.is_none() && z > 0 {
            self.el = z;
            self.label = None;
            self.show = l != "C" || self.show;
            if charge != 0 && self.charge == 0 {
                self.charge = charge;
            }
        }
    }
}

/// Pass-through data kept from an opened CDX or CDXML document.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct Extra {
    pub id: u32,
    /// Fragment the atom belonged to in the file.
    pub frag: u32,
    pub cdx_props: Vec<(u16, Vec<u8>)>,
    pub cdx_children: Vec<Vec<u8>>,
    pub xml_attrs: Vec<(String, String)>,
    pub xml_children: Vec<String>,
    /// Label (or arrow kind) at load time; nested data is only reused if it is unchanged.
    pub source_label: Option<String>,
    /// Id of the atom's label text in the file, so saving again keeps the same ids.
    #[serde(default)]
    pub text_id: u32,
    /// The structure that the file keeps behind the label is not what its text says ("Tol", a
    /// nickname of the user's own): the label stands for that structure.
    #[serde(default)]
    pub behind: bool,
    /// How wide the file says a caption is, in letter sizes; 0 if it does not say.
    #[serde(default)]
    pub text_width: f32,
}

/// File-level pass-through data.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct FileExtra {
    /// Our coordinates = file coordinates * scale.
    pub scale: f32,
    pub colors: Vec<Rgb>,
    pub cdx_doc_props: Vec<(u16, Vec<u8>)>,
    pub cdx_doc_children: Vec<Vec<u8>>,
    pub cdx_page_props: Vec<(u16, Vec<u8>)>,
    pub cdx_page_children: Vec<Vec<u8>>,
    pub cdx_frags: Vec<(u32, Vec<(u16, Vec<u8>)>, Vec<Vec<u8>>)>,
    pub xml_doc_attrs: Vec<(String, String)>,
    pub xml_doc_children: Vec<String>,
    pub xml_page_attrs: Vec<(String, String)>,
    pub xml_page_children: Vec<String>,
    pub xml_frags: Vec<(u32, Vec<(String, String)>, Vec<String>)>,
    pub max_id: u32,
    #[serde(default)]
    pub page_id: u32,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Bond {
    pub a: usize,
    pub b: usize,
    pub order: u8,
    #[serde(default)]
    pub stereo: Stereo,
    #[serde(default)]
    pub dbl: DblPos,
    #[serde(default)]
    pub color: Option<Rgb>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub extra: Option<Box<Extra>>,
}

impl Bond {
    pub fn other(&self, i: usize) -> usize {
        if self.a == i { self.b } else { self.a }
    }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Arrow {
    pub from: Pos2,
    pub to: Pos2,
    pub kind: ArrowKind,
    #[serde(default)]
    pub color: Option<Rgb>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub extra: Option<Box<Extra>>,
    #[serde(default, skip_serializing_if = "ArrowStyle::is_default")]
    pub style: ArrowStyle,
    /// Group number (0: not in a group): objects of a group are selected together.
    #[serde(default, skip_serializing_if = "is_zero")]
    pub grouped: u32,
}

impl Arrow {
    pub fn new(from: Pos2, to: Pos2, kind: ArrowKind, style: ArrowStyle) -> Arrow {
        Arrow { from, to, kind, color: None, extra: None, style, grouped: 0 }
    }

    /// Points along the arrow's line (its centre line for curved and rotation arrows).
    pub fn path(&self, n: usize) -> Vec<Pos2> {
        match self.kind {
            ArrowKind::Curved if self.style.arc.abs() > 1.0 => arc_points(self.from, self.to, self.style.arc, n),
            ArrowKind::Curved => curved_points(self.from, self.to, n),
            ArrowKind::Rotation => rotation_points(self.from, self.to, self.style.arc < 0.0, n),
            _ => vec![self.from, self.to],
        }
    }
}

/// A circular arc from `from` to `to` turning through `deg` degrees (sign: which side it bulges).
pub fn arc_points(from: Pos2, to: Pos2, deg: f32, n: usize) -> Vec<Pos2> {
    let d = to - from;
    let c = d.length();
    let th = deg.abs().clamp(5.0, 340.0).to_radians();
    if c < 1e-3 {
        return vec![from, to];
    }
    // Bulge on the same side as the default curve for positive angles.
    let side = rot(d, -std::f32::consts::FRAC_PI_2).normalized() * deg.signum();
    let r = c / (2.0 * (th / 2.0).sin());
    let centre = from + d * 0.5 - side * (r * (th / 2.0).cos());
    let v0 = from - centre;
    // Turn whichever way passes through the bulge: halfway round, the arc points straight along `side`.
    let sgn = if rot(v0, th / 2.0).dot(side) >= rot(v0, -th / 2.0).dot(side) { 1.0 } else { -1.0 };
    (0..=n).map(|k| centre + rot(v0, sgn * th * k as f32 / n as f32)).collect()
}

/// A rotation arrow: most of a narrow ellipse whose long axis runs from `from` to `to`.
pub fn rotation_points(from: Pos2, to: Pos2, reverse: bool, n: usize) -> Vec<Pos2> {
    let d = to - from;
    let a = d.length() / 2.0;
    if a < 1e-3 {
        return vec![from, to];
    }
    let u = d / (2.0 * a);
    let w = vec2(-u.y, u.x);
    let b = a * 0.42;
    let c = from + d * 0.5;
    let (t0, t1) = (35f32.to_radians(), 325f32.to_radians());
    (0..=n)
        .map(|k| {
            let mut t = t0 + (t1 - t0) * k as f32 / n as f32;
            if reverse {
                t = -t;
            }
            // Start near the `from` end and go round.
            c - u * (a * t.cos()) + w * (b * t.sin())
        })
        .collect()
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Caption {
    pub pos: Pos2,
    pub text: String,
    pub size: f32,
    #[serde(default)]
    pub bold: bool,
    #[serde(default)]
    pub italic: bool,
    /// Times New Roman instead of Arial.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub serif: bool,
    /// Digits after letters drawn as subscripts.
    #[serde(default)]
    pub formula: bool,
    #[serde(default)]
    pub color: Option<Rgb>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub extra: Option<Box<Extra>>,
    /// A protein, DNA or RNA sequence: `text` is then FASTA and is shown in numbered blocks.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub seq: Option<crate::sequence::SeqKind>,
    /// How the lines line up with each other.
    #[serde(default, skip_serializing_if = "TextAlign::is_left")]
    pub align: TextAlign,
    /// Per character of `text`: MARK_SUB, MARK_SUP, MARK_UNDER and MARK_ITALIC bits (empty: none).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub marks: Vec<u8>,
    /// Group number (0: not in a group): objects of a group are selected together.
    #[serde(default, skip_serializing_if = "is_zero")]
    pub grouped: u32,
}

fn is_zero(x: &u32) -> bool {
    *x == 0
}

pub const MARK_SUB: u8 = 1;
pub const MARK_SUP: u8 = 2;
pub const MARK_UNDER: u8 = 4;
/// Italic letters inside a plain caption: the "H" of indicated hydrogen in a compound name.
pub const MARK_ITALIC: u8 = 8;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum TextAlign {
    #[default]
    Left,
    Center,
    Right,
    Justify,
}

impl TextAlign {
    pub fn is_left(&self) -> bool {
        *self == TextAlign::Left
    }
}

impl Caption {
    /// The marks of character i.
    pub fn mark(&self, i: usize) -> u8 {
        self.marks.get(i).copied().unwrap_or(0)
    }

    /// Everything that decides how the caption looks, to tell whether it changed.
    pub fn look(&self) -> String {
        format!("{}|{}{}{}{}|{:?}|{:?}|{:.2}|{:?}", self.text, self.bold, self.italic, self.formula, self.serif, self.align, self.marks, self.size, self.color)
    }

    /// New text: the marks follow the characters kept; typed characters take the marks of
    /// the one before them.
    pub fn set_text(&mut self, new: String) {
        if !self.marks.is_empty() {
            let old: Vec<char> = self.text.chars().collect();
            let nw: Vec<char> = new.chars().collect();
            let p = old.iter().zip(&nw).take_while(|(a, b)| a == b).count();
            let s = old[p..].iter().rev().zip(nw[p..].iter().rev()).take_while(|(a, b)| a == b).count();
            let mut m: Vec<u8> = (0..p).map(|i| self.mark(i)).collect();
            let fill = if p > 0 { self.mark(p - 1) } else { 0 };
            m.extend(std::iter::repeat_n(fill, nw.len() - p - s));
            m.extend((old.len() - s..old.len()).map(|i| self.mark(i)));
            self.marks = if m.iter().all(|&x| x == 0) { Vec::new() } else { m };
        }
        self.text = new;
    }

    /// Turn a mark on or off for characters a..b (all characters when a == b); sub- and
    /// superscript exclude each other.
    pub fn toggle_mark(&mut self, bit: u8, a: usize, b: usize) {
        let n = self.text.chars().count();
        let (a, b) = if a == b { (0, n) } else { (a.min(b).min(n), a.max(b).min(n)) };
        let on = !(a..b).all(|i| self.mark(i) & bit != 0);
        let mut m: Vec<u8> = (0..n).map(|i| self.mark(i)).collect();
        for x in &mut m[a..b] {
            if on {
                *x |= bit;
                if bit == MARK_SUB {
                    *x &= !MARK_SUP;
                }
                if bit == MARK_SUP {
                    *x &= !MARK_SUB;
                }
            } else {
                *x &= !bit;
            }
        }
        self.marks = if m.iter().all(|&x| x == 0) { Vec::new() } else { m };
    }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Shape {
    pub min: Pos2,
    pub max: Pos2,
    pub kind: ShapeKind,
    #[serde(default)]
    pub color: Option<Rgb>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub extra: Option<Box<Extra>>,
    /// Brackets: index shown at the lower right ("n" for a repeating unit, "2" for a repeat count).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub label: Option<String>,
    /// Brackets read from a file as two one-sided brackets: file data of the right-hand one
    /// (the left-hand one is in `extra`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pair: Option<Box<Extra>>,
    /// The file's bracketed-group record for these brackets (which atoms repeat).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub group: Option<Box<Extra>>,
    /// Group number (0: not in a group): objects of a group are selected together.
    #[serde(default, skip_serializing_if = "is_zero")]
    pub grouped: u32,
    /// Line width in drawing units (None: the document's line width).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub width: Option<f32>,
    #[serde(default, skip_serializing_if = "LineDash::is_solid")]
    pub dash: LineDash,
    /// Rounded line ends (and dots); otherwise straight (square-cut).
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub round: bool,
    /// How far the box from `min` to `max` is turned about its centre (radians, clockwise on
    /// screen; more than -90° and at most 90°). Always 0 for lines.
    #[serde(default, skip_serializing_if = "is_zero_f32")]
    pub angle: f32,
}

fn is_zero_f32(v: &f32) -> bool {
    *v == 0.0
}

impl Shape {
    pub fn new(min: Pos2, max: Pos2, kind: ShapeKind) -> Self {
        Shape { min, max, kind, color: None, extra: None, label: None, pair: None, group: None, grouped: 0, width: None, dash: LineDash::Solid, round: false, angle: 0.0 }
    }
    pub fn is_line(&self) -> bool {
        self.kind == ShapeKind::Line
    }
    pub fn is_bracket(&self) -> bool {
        matches!(self.kind, ShapeKind::Brackets | ShapeKind::Parens)
    }
    pub fn center(&self) -> Pos2 {
        self.min + (self.max - self.min) / 2.0
    }
    /// A point of the upright box, turned with the shape.
    pub fn turned(&self, p: Pos2) -> Pos2 {
        if self.angle == 0.0 { p } else { self.center() + rot(p - self.center(), self.angle) }
    }
    /// The opposite: where a point of the drawing lies on the upright box.
    pub fn unturned(&self, p: Pos2) -> Pos2 {
        if self.angle == 0.0 { p } else { self.center() + rot(p - self.center(), -self.angle) }
    }
    /// The corners of the box grown by `grow` on every side, as they are on the page: top left,
    /// top right, bottom right, bottom left of the upright box.
    pub fn corners(&self, grow: f32) -> [Pos2; 4] {
        let r = egui::Rect::from_two_pos(self.min, self.max).expand(grow);
        [r.left_top(), r.right_top(), r.right_bottom(), r.left_bottom()].map(|p| self.turned(p))
    }
    /// The upright rectangle the shape takes up on the page.
    pub fn bounds(&self) -> egui::Rect {
        if self.angle == 0.0 || self.is_line() {
            return egui::Rect::from_two_pos(self.min, self.max);
        }
        if self.kind == ShapeKind::Ellipse {
            let (h, (s, c)) = ((self.max - self.min) / 2.0, self.angle.sin_cos());
            return egui::Rect::from_center_size(self.center(), vec2((h.x * c).hypot(h.y * s), (h.x * s).hypot(h.y * c)) * 2.0);
        }
        egui::Rect::from_points(&self.corners(0.0))
    }
    /// Set the box from its centre and the two half axes (centre to the middle of the right and
    /// of the bottom side), which need not be upright. A quarter turn of anything but brackets
    /// is an upright box again.
    pub fn set_axes(&mut self, c: Pos2, u: Vec2, v: Vec2) {
        use std::f32::consts::{FRAC_PI_2, PI};
        let (lu, lv) = (u.length(), v.length());
        // The longer axis gives the angle; the other one is taken square to it.
        let (mut a, mut h) = if lu >= lv {
            let a = u.y.atan2(u.x);
            (a, vec2(lu, rot(v, -a).y.abs()))
        } else {
            let a = v.y.atan2(v.x) - FRAC_PI_2;
            (a, vec2(rot(u, -a).x.abs(), lv))
        };
        const NEAR: f32 = 2e-4;
        while a > FRAC_PI_2 + NEAR {
            a -= PI;
        }
        while a <= -FRAC_PI_2 + NEAR {
            a += PI;
        }
        if a.abs() < NEAR {
            a = 0.0;
        } else if (a - FRAC_PI_2).abs() <= NEAR {
            a = FRAC_PI_2;
            if !self.is_bracket() {
                a = 0.0;
                h = vec2(h.y, h.x);
            }
        }
        self.min = c - h;
        self.max = c + h;
        self.angle = a;
    }
    /// The half axes of the box as they are on the page.
    pub fn axes(&self) -> (Vec2, Vec2) {
        let h = (self.max - self.min) / 2.0;
        (rot(vec2(h.x, 0.0), self.angle), rot(vec2(0.0, h.y), self.angle))
    }
}

/// Font used for atom labels.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize, Default)]
pub enum LabelFont {
    #[default]
    Sans,
    Serif,
}

/// The printed page, in centimetres: paper size (already turned for landscape) and margins.
/// The drawing area of one page is the paper less the margins.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Page {
    pub paper_w: f32,
    pub paper_h: f32,
    pub left: f32,
    pub right: f32,
    pub top: f32,
    pub bottom: f32,
}

pub const LETTER: (f32, f32) = (21.59, 27.94);
pub const A4: (f32, f32) = (21.0, 29.7);

impl Default for Page {
    fn default() -> Self {
        Page { paper_w: LETTER.0, paper_h: LETTER.1, left: 1.27, right: 1.27, top: 1.27, bottom: 1.27 }
    }
}

impl Page {
    /// Drawing area of one page (cm), never smaller than 1 cm.
    pub fn area_cm(&self) -> (f32, f32) {
        ((self.paper_w - self.left - self.right).max(1.0), (self.paper_h - self.top - self.bottom).max(1.0))
    }
    pub fn landscape(&self) -> bool {
        self.paper_w > self.paper_h
    }
    /// "Letter", "A4" or "Custom", whichever way round.
    pub fn paper_name(&self) -> &'static str {
        let (a, b) = (self.paper_w.min(self.paper_h), self.paper_w.max(self.paper_h));
        let near = |s: (f32, f32)| (a - s.0).abs() < 0.05 && (b - s.1).abs() < 0.05;
        if near(LETTER) {
            txt!("Letter")
        } else if near(A4) {
            "A4"
        } else {
            txt!("Custom")
        }
    }
}

/// How a drawing looks. Sizes are in drawing units, where a standard bond is
/// `BOND_LEN` long; `bond_length` says how long that bond is on paper (points).
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(default)]
pub struct Style {
    pub line_width: f32,
    pub bold_width: f32,
    pub dbl_spacing: f32, // fraction of bond length
    pub label_size: f32,
    pub caption_size: f32,
    pub show_carbons: bool,
    pub show_warnings: bool,
    /// Name of the settings set this style came from.
    pub name: String,
    /// Printed bond length in points.
    pub bond_length: f32,
    pub hash_spacing: f32,
    /// Gap between a bond end and an atom label.
    pub margin: f32,
    /// Width of the wide end of a wedge.
    pub wedge_width: f32,
    pub label_font: LabelFont,
    pub label_bold: bool,
    pub show_terminal_carbons: bool,
    /// Light drawing on a dark background.
    pub dark: bool,
    /// Font of new captions.
    pub caption_font: LabelFont,
    /// Atom labels without their implicit hydrogens ("N" rather than "NH").
    pub hide_implicit_h: bool,
    /// Bonds stop at the letters themselves and always keep a visible part, and charge signs
    /// keep out of their way (`lettering`).
    pub lettering: bool,
    pub page: Page,
}

impl Default for Style {
    fn default() -> Self {
        Style {
            line_width: 1.0,
            bold_width: 4.0,
            dbl_spacing: 0.18,
            label_size: 10.0,
            caption_size: 12.0,
            show_carbons: false,
            show_warnings: true,
            name: "New Document".into(),
            bond_length: BOND_LEN,
            hash_spacing: 2.7,
            margin: 2.0,
            wedge_width: 6.0,
            label_font: LabelFont::Sans,
            label_bold: false,
            show_terminal_carbons: false,
            dark: false,
            caption_font: LabelFont::Sans,
            hide_implicit_h: false,
            lettering: false,
            page: Page::default(),
        }
    }
}

impl Style {
    /// The style at the size of a scaled structure: line widths, wedges, hashes and margins
    /// follow it, so the structure keeps its proportions.
    pub fn scaled(&self, k: f32) -> Style {
        let mut s = self.clone();
        s.line_width *= k;
        s.bold_width *= k;
        s.hash_spacing *= k;
        s.wedge_width *= k;
        s.margin *= k;
        s
    }
    /// Drawing colour for lines and text without their own colour.
    pub fn ink(&self) -> egui::Color32 {
        if self.dark { egui::Color32::from_rgb(235, 235, 235) } else { egui::Color32::BLACK }
    }
    pub fn paper(&self) -> egui::Color32 {
        if self.dark { egui::Color32::from_rgb(30, 30, 34) } else { egui::Color32::WHITE }
    }
}

#[derive(Clone, Debug, Serialize, Deserialize, Default)]
pub struct Doc {
    pub atoms: Vec<Atom>,
    pub bonds: Vec<Bond>,
    #[serde(default)]
    pub arrows: Vec<Arrow>,
    #[serde(default)]
    pub captions: Vec<Caption>,
    #[serde(default)]
    pub shapes: Vec<Shape>,
    #[serde(default)]
    pub style: Style,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub file: Option<Box<FileExtra>>,
}

/// What is selected (bonds are selected when both ends are).
#[derive(Clone, Debug, Default)]
pub struct Selection {
    pub atoms: BTreeSet<usize>,
    pub arrows: BTreeSet<usize>,
    pub captions: BTreeSet<usize>,
    pub shapes: BTreeSet<usize>,
}

/// How far from the corner of the page a point may be, in points (about 70 m).
const REACH: f32 = 2.0e5;

impl Doc {
    /// The drawing with every point within reach, as it has to be after reading a file: a damaged
    /// one can hold any number, and the strokes of a hashed or dashed line take as much memory
    /// as the line is long.
    pub fn within_reach(mut self) -> Doc {
        let near = |p: &mut Pos2| {
            for v in [&mut p.x, &mut p.y] {
                *v = if v.is_finite() { v.clamp(-REACH, REACH) } else { 0.0 };
            }
        };
        self.atoms.iter_mut().for_each(|a| near(&mut a.pos));
        self.captions.iter_mut().for_each(|c| near(&mut c.pos));
        for a in &mut self.arrows {
            near(&mut a.from);
            near(&mut a.to);
        }
        for s in &mut self.shapes {
            near(&mut s.min);
            near(&mut s.max);
        }
        self
    }
}

impl Selection {
    pub fn is_empty(&self) -> bool {
        self.atoms.is_empty() && self.arrows.is_empty() && self.captions.is_empty() && self.shapes.is_empty()
    }
    pub fn clear(&mut self) {
        *self = Selection::default();
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Hit {
    Atom(usize),
    Bond(usize),
    Arrow(usize),
    Caption(usize),
    Shape(usize),
}

pub fn rot(v: Vec2, ang: f32) -> Vec2 {
    let (s, c) = ang.sin_cos();
    vec2(v.x * c - v.y * s, v.x * s + v.y * c)
}

pub fn dist_to_segment(p: Pos2, a: Pos2, b: Pos2) -> f32 {
    let ab = b - a;
    let l2 = ab.length_sq();
    if l2 < 1e-6 {
        return (p - a).length();
    }
    let t = ((p - a).dot(ab) / l2).clamp(0.0, 1.0);
    (p - (a + ab * t)).length()
}

pub fn angle_of(v: Vec2) -> f32 {
    v.y.atan2(v.x)
}

pub fn norm_angle(mut a: f32) -> f32 {
    use std::f32::consts::TAU;
    while a < 0.0 {
        a += TAU;
    }
    while a >= TAU {
        a -= TAU;
    }
    a
}

impl Doc {
    pub fn is_empty(&self) -> bool {
        self.atoms.is_empty() && self.arrows.is_empty() && self.captions.is_empty() && self.shapes.is_empty()
    }

    pub fn neighbors(&self, i: usize) -> Vec<usize> {
        self.bonds.iter().filter(|b| b.a == i || b.b == i).map(|b| b.other(i)).collect()
    }

    pub fn adjacency(&self) -> Vec<Vec<(usize, usize)>> {
        let mut adj = vec![Vec::new(); self.atoms.len()];
        for (bi, b) in self.bonds.iter().enumerate() {
            adj[b.a].push((b.b, bi));
            adj[b.b].push((b.a, bi));
        }
        adj
    }

    pub fn find_bond(&self, a: usize, b: usize) -> Option<usize> {
        self.bonds.iter().position(|x| (x.a == a && x.b == b) || (x.a == b && x.b == a))
    }

    pub fn bond_order_sum(&self, i: usize) -> i32 {
        self.bonds.iter().filter(|b| b.a == i || b.b == i).map(|b| b.order as i32).sum()
    }

    pub fn degree(&self, i: usize) -> usize {
        self.bonds.iter().filter(|b| b.a == i || b.b == i).count()
    }

    /// Implicit hydrogens on an atom (0 for group labels and metals).
    pub fn implicit_h(&self, i: usize) -> i32 {
        let a = &self.atoms[i];
        if a.label.is_some() || a.el == 0 {
            return 0;
        }
        let used = self.bond_order_sum(i) + a.radical as i32;
        let vals = crate::elements::charged_valences(a.el, a.charge as i32);
        // A stated count of hydrogens, kept only where it takes the atom past its usual bonding
        // number; the usual counts follow the bonds, as they always have.
        if let Some(h) = a.hydrogens {
            return h as i32;
        }
        // A bond to a metal that takes an atom past its usual valence is a donor bond (the
        // amine nitrogens of a chelator, a pyridine on copper): it adds no hydrogen to reach
        // a higher valence.
        if let Some(&low) = vals.first()
            && used > low
            && !is_metal_el(a.el)
        {
            let to_metal: i32 = self.bonds.iter().filter(|b| (b.a == i || b.b == i) && is_metal_el(self.atoms[b.other(i)].el)).map(|b| b.order as i32).sum();
            if to_metal > 0 && used - to_metal <= low {
                return low - (used - to_metal);
            }
        }
        for v in vals {
            if v >= used {
                return v - used;
            }
        }
        0
    }

    /// The hydrogens that a label states, kept where the atom holds a metal and has its usual
    /// bonds without it: "NH3", "H2O", "NH2" of an amine. All others follow the bonds.
    pub fn state_hydrogens(&mut self, i: usize, stated: Option<u8>) {
        self.atoms[i].hydrogens = None;
        let a = &self.atoms[i];
        let usual = match a.el {
            7 | 15 | 33 => 3,
            8 | 16 | 34 => 2,
            _ => return,
        };
        let Some(h) = stated.filter(|_| a.label.is_none() && a.charge == 0 && a.radical == 0) else { return };
        let (mut metal, mut others) = (false, 0);
        for b in self.bonds.iter().filter(|b| b.a == i || b.b == i) {
            if is_metal_el(self.atoms[b.other(i)].el) {
                metal = true;
            } else {
                others += b.order as i32;
            }
        }
        if metal && others + h as i32 == usual {
            self.atoms[i].hydrogens = Some(h);
        }
    }

    /// True when an atom has more bonds than any normal valence allows.
    pub fn valence_error(&self, i: usize) -> bool {
        let a = &self.atoms[i];
        if a.label.is_some() || a.el == 0 {
            return false;
        }
        let vals = crate::elements::charged_valences(a.el, a.charge as i32);
        if vals.is_empty() {
            return false;
        }
        let used = self.bond_order_sum(i) + a.radical as i32;
        used > *vals.iter().max().unwrap()
    }

    pub fn atom_at(&self, p: Pos2, tol: f32, skip: Option<usize>) -> Option<usize> {
        let mut best = None;
        let mut bd = tol;
        for (i, a) in self.atoms.iter().enumerate() {
            if Some(i) == skip {
                continue;
            }
            let d = (a.pos - p).length();
            if d < bd {
                bd = d;
                best = Some(i);
            }
        }
        best
    }

    pub fn hit(&self, p: Pos2, tol: f32) -> Option<Hit> {
        if let Some(i) = self.atom_at(p, tol * 1.4, None) {
            return Some(Hit::Atom(i));
        }
        let mut best = None;
        let mut bd = tol;
        for (i, b) in self.bonds.iter().enumerate() {
            let d = dist_to_segment(p, self.atoms[b.a].pos, self.atoms[b.b].pos);
            if d < bd {
                bd = d;
                best = Some(Hit::Bond(i));
            }
        }
        if best.is_some() {
            return best;
        }
        for (i, c) in self.captions.iter().enumerate() {
            if caption_rect(c).expand(3.0).contains(p) {
                return Some(Hit::Caption(i));
            }
        }
        for (i, a) in self.arrows.iter().enumerate() {
            let d = a.path(32).windows(2).map(|w| dist_to_segment(p, w[0], w[1])).fold(f32::MAX, f32::min);
            if d < tol {
                return Some(Hit::Arrow(i));
            }
        }
        for (i, s) in self.shapes.iter().enumerate() {
            if s.is_line() {
                if dist_to_segment(p, s.min, s.max) < tol {
                    return Some(Hit::Shape(i));
                }
                continue;
            }
            let r = egui::Rect::from_two_pos(s.min, s.max);
            let p = s.unturned(p);
            if r.expand(tol).contains(p) && !r.shrink(tol).contains(p) {
                return Some(Hit::Shape(i));
            }
        }
        None
    }

    pub fn add_atom(&mut self, pos: Pos2, el: u8) -> usize {
        self.atoms.push(Atom::new(pos, el));
        self.atoms.len() - 1
    }

    /// Reuse an atom already at `pos`, otherwise add a carbon there.
    pub fn atom_or_new(&mut self, pos: Pos2) -> usize {
        if let Some(i) = self.atom_at(pos, BOND_LEN * 0.2, None) {
            i
        } else {
            self.add_atom(pos, crate::elements::C)
        }
    }

    pub fn add_bond(&mut self, a: usize, b: usize, order: u8, stereo: Stereo) -> Option<usize> {
        if a == b {
            return None;
        }
        if let Some(i) = self.find_bond(a, b) {
            return Some(i);
        }
        self.bonds.push(Bond { a, b, order, stereo, dbl: DblPos::Auto, color: None, extra: None });
        Some(self.bonds.len() - 1)
    }

    /// Remove atoms (and their bonds), keeping indices of the rest consistent.
    pub fn remove_atoms(&mut self, set: &HashSet<usize>) {
        if set.is_empty() {
            return;
        }
        let mut map = vec![usize::MAX; self.atoms.len()];
        let mut new_atoms = Vec::new();
        for (i, a) in self.atoms.iter().enumerate() {
            if !set.contains(&i) {
                map[i] = new_atoms.len();
                new_atoms.push(a.clone());
            }
        }
        self.atoms = new_atoms;
        for list in self.atoms.iter_mut().filter_map(|a| a.among.as_mut()) {
            list.retain_mut(|i| {
                *i = map.get(*i).copied().unwrap_or(usize::MAX);
                *i != usize::MAX
            });
        }
        self.bonds.retain(|b| map[b.a] != usize::MAX && map[b.b] != usize::MAX);
        for b in &mut self.bonds {
            b.a = map[b.a];
            b.b = map[b.b];
        }
    }

    pub fn remove_bond(&mut self, bi: usize) {
        let b = self.bonds.remove(bi);
        // Remove atoms left alone, unless they carry a label.
        let mut lonely = HashSet::new();
        for i in [b.a, b.b] {
            if self.degree(i) == 0 && self.atoms[i].el == crate::elements::C && self.atoms[i].label.is_none() {
                lonely.insert(i);
            }
        }
        self.remove_atoms(&lonely);
    }

    pub fn delete_selection(&mut self, sel: &Selection) {
        let set: HashSet<usize> = sel.atoms.iter().copied().collect();
        self.remove_atoms(&set);
        for i in sel.arrows.iter().rev() {
            self.arrows.remove(*i);
        }
        for i in sel.captions.iter().rev() {
            self.captions.remove(*i);
        }
        for i in sel.shapes.iter().rev() {
            self.shapes.remove(*i);
        }
    }

    /// Connected pieces of the structure, as lists of atom indices. A group on a ring at a place
    /// that is not stated belongs to the ring's piece.
    pub fn fragments(&self) -> Vec<Vec<usize>> {
        let mut out = self.pieces();
        if self.atoms.iter().any(|a| a.among.is_some()) {
            for (point, place) in crate::variable::links(self) {
                let at = |i: usize| out.iter().position(|f| f.binary_search(&i).is_ok());
                if let (Some(x), Some(y)) = (at(point), at(place))
                    && x != y
                {
                    let more = out[x.max(y)].clone();
                    out[x.min(y)].extend(more);
                    out[x.min(y)].sort_unstable();
                    out.remove(x.max(y));
                }
            }
        }
        out
    }

    /// The pieces that are held together by drawn bonds.
    pub fn pieces(&self) -> Vec<Vec<usize>> {
        let adj = self.adjacency();
        let mut seen = vec![false; self.atoms.len()];
        let mut out = Vec::new();
        for s in 0..self.atoms.len() {
            if seen[s] {
                continue;
            }
            let mut comp = vec![];
            let mut stack = vec![s];
            seen[s] = true;
            while let Some(u) = stack.pop() {
                comp.push(u);
                for &(v, _) in &adj[u] {
                    if !seen[v] {
                        seen[v] = true;
                        stack.push(v);
                    }
                }
            }
            comp.sort();
            out.push(comp);
        }
        out
    }

    pub fn fragment_of(&self, i: usize) -> Vec<usize> {
        self.fragments().into_iter().find(|f| f.contains(&i)).unwrap_or_default()
    }

    /// Copy of the selected part as a separate drawing.
    pub fn extract(&self, sel: &Selection) -> Doc {
        let mut d = Doc { style: self.style.clone(), ..Default::default() };
        let mut map = std::collections::HashMap::new();
        for &i in &sel.atoms {
            map.insert(i, d.atoms.len());
            d.atoms.push(self.atoms[i].clone());
        }
        for list in d.atoms.iter_mut().filter_map(|a| a.among.as_mut()) {
            list.retain_mut(|i| map.get(i).map(|&k| *i = k).is_some());
        }
        for b in &self.bonds {
            if let (Some(&a), Some(&bb)) = (map.get(&b.a), map.get(&b.b)) {
                let mut nb = b.clone();
                nb.a = a;
                nb.b = bb;
                d.bonds.push(nb);
            }
        }
        for &i in &sel.arrows {
            d.arrows.push(self.arrows[i].clone());
        }
        for &i in &sel.captions {
            d.captions.push(self.captions[i].clone());
        }
        for &i in &sel.shapes {
            d.shapes.push(self.shapes[i].clone());
        }
        d
    }

    /// Add another drawing into this one; returns a selection of what was added.
    /// The largest group number in use.
    pub fn max_group(&self) -> u32 {
        let a = self.atoms.iter().map(|x| x.grouped);
        let b = self.arrows.iter().map(|x| x.grouped);
        let c = self.captions.iter().map(|x| x.grouped);
        let d = self.shapes.iter().map(|x| x.grouped);
        a.chain(b).chain(c).chain(d).max().unwrap_or(0)
    }

    /// Add every object of a group that has a member in the selection.
    pub fn widen_to_groups(&self, sel: &mut Selection) {
        let mut ids: HashSet<u32> = HashSet::new();
        ids.extend(sel.atoms.iter().filter_map(|&i| self.atoms.get(i)).map(|x| x.grouped));
        ids.extend(sel.arrows.iter().filter_map(|&i| self.arrows.get(i)).map(|x| x.grouped));
        ids.extend(sel.captions.iter().filter_map(|&i| self.captions.get(i)).map(|x| x.grouped));
        ids.extend(sel.shapes.iter().filter_map(|&i| self.shapes.get(i)).map(|x| x.grouped));
        ids.remove(&0);
        if ids.is_empty() {
            return;
        }
        sel.atoms.extend((0..self.atoms.len()).filter(|&i| ids.contains(&self.atoms[i].grouped)));
        sel.arrows.extend((0..self.arrows.len()).filter(|&i| ids.contains(&self.arrows[i].grouped)));
        sel.captions.extend((0..self.captions.len()).filter(|&i| ids.contains(&self.captions[i].grouped)));
        sel.shapes.extend((0..self.shapes.len()).filter(|&i| ids.contains(&self.shapes[i].grouped)));
    }

    pub fn merge(&mut self, other: &Doc, offset: Vec2) -> Selection {
        let mut sel = Selection::default();
        // Groups of the added objects get new numbers, apart from the ones here.
        let shift = self.max_group();
        let regroup = |g: u32| if g == 0 { 0 } else { g + shift };
        let base = self.atoms.len();
        for a in &other.atoms {
            let mut a = a.clone();
            a.extra = None;
            a.grouped = regroup(a.grouped);
            a.pos += offset;
            if let Some(list) = a.among.as_mut() {
                list.iter_mut().for_each(|i| *i += base);
            }
            sel.atoms.insert(self.atoms.len());
            self.atoms.push(a);
        }
        for b in &other.bonds {
            let mut b = b.clone();
            b.extra = None;
            b.a += base;
            b.b += base;
            self.bonds.push(b);
        }
        for a in &other.arrows {
            let mut a = a.clone();
            a.extra = None;
            a.grouped = regroup(a.grouped);
            a.from += offset;
            a.to += offset;
            sel.arrows.insert(self.arrows.len());
            self.arrows.push(a);
        }
        for c in &other.captions {
            let mut c = c.clone();
            c.extra = None;
            c.grouped = regroup(c.grouped);
            c.pos += offset;
            sel.captions.insert(self.captions.len());
            self.captions.push(c);
        }
        for s in &other.shapes {
            let mut s = s.clone();
            s.extra = None;
            s.grouped = regroup(s.grouped);
            s.min += offset;
            s.max += offset;
            sel.shapes.insert(self.shapes.len());
            self.shapes.push(s);
        }
        sel
    }

    pub fn bounds_of(&self, sel: Option<&Selection>) -> Option<egui::Rect> {
        let mut r = egui::Rect::NOTHING;
        let inc_atom = |i: usize| sel.map(|s| s.atoms.contains(&i)).unwrap_or(true);
        for (i, a) in self.atoms.iter().enumerate() {
            if inc_atom(i) {
                r.extend_with(a.pos);
            }
        }
        for (i, a) in self.arrows.iter().enumerate() {
            if sel.map(|s| s.arrows.contains(&i)).unwrap_or(true) {
                r.extend_with(a.from);
                r.extend_with(a.to);
                for p in a.path(16) {
                    r.extend_with(p);
                }
            }
        }
        for (i, c) in self.captions.iter().enumerate() {
            if sel.map(|s| s.captions.contains(&i)).unwrap_or(true) {
                let cr = caption_rect(c);
                r.extend_with(cr.min);
                r.extend_with(cr.max);
            }
        }
        for (i, s) in self.shapes.iter().enumerate() {
            if sel.map(|x| x.shapes.contains(&i)).unwrap_or(true) {
                let b = s.bounds();
                r.extend_with(b.min);
                r.extend_with(b.max);
            }
        }
        if r.is_positive() || (r.min.x <= r.max.x && r.min.y <= r.max.y) { Some(r) } else { None }
    }

    pub fn translate(&mut self, sel: &Selection, d: Vec2) {
        // (The point of a variable attachment goes with its ring.)
        for i in crate::variable::carried(self, &sel.atoms) {
            self.atoms[i].pos += d;
        }
        for &i in &sel.atoms {
            self.atoms[i].pos += d;
        }
        for &i in &sel.arrows {
            self.arrows[i].from += d;
            self.arrows[i].to += d;
        }
        for &i in &sel.captions {
            self.captions[i].pos += d;
        }
        for &i in &sel.shapes {
            self.shapes[i].min += d;
            self.shapes[i].max += d;
        }
    }

    /// Apply a point transform to the selection.
    pub fn transform(&mut self, sel: &Selection, f: impl Fn(Pos2) -> Pos2) {
        for i in crate::variable::carried(self, &sel.atoms) {
            self.atoms[i].pos = f(self.atoms[i].pos);
        }
        for &i in &sel.atoms {
            self.atoms[i].pos = f(self.atoms[i].pos);
        }
        // A mirror image turns curves and one-sided heads the other way.
        let (o, ex, ey) = (f(Pos2::ZERO), f(pos2(1.0, 0.0)), f(pos2(0.0, 1.0)));
        let mirrored = (ex - o).x * (ey - o).y - (ex - o).y * (ey - o).x < 0.0;
        for &i in &sel.arrows {
            let a = &mut self.arrows[i];
            a.from = f(a.from);
            a.to = f(a.to);
            if mirrored {
                a.style.arc = -a.style.arc;
                a.style.half = match a.style.half {
                    Half::Left => Half::Right,
                    Half::Right => Half::Left,
                    h => h,
                };
            }
        }
        for &i in &sel.captions {
            let c = &mut self.captions[i];
            let r = caption_rect(c);
            let nc = f(r.center());
            c.pos += nc - r.center();
        }
        for &i in &sel.shapes {
            let s = &mut self.shapes[i];
            let (a, b) = (f(s.min), f(s.max));
            // A line keeps its two ends.
            if s.is_line() {
                s.min = a;
                s.max = b;
                continue;
            }
            let (u, v) = s.axes();
            let (c, fc) = (s.center(), f(s.center()));
            let (fu, fv) = (f(c + u) - fc, f(c + v) - fc);
            // An upright box that stays upright.
            if s.angle == 0.0 && fu.y.abs() < 1e-3 && fv.x.abs() < 1e-3 {
                s.min = pos2(a.x.min(b.x), a.y.min(b.y));
                s.max = pos2(a.x.max(b.x), a.y.max(b.y));
                continue;
            }
            s.set_axes(fc, fu, fv);
        }
    }

    pub fn select_all(&self) -> Selection {
        Selection {
            atoms: (0..self.atoms.len()).collect(),
            arrows: (0..self.arrows.len()).collect(),
            captions: (0..self.captions.len()).collect(),
            shapes: (0..self.shapes.len()).collect(),
        }
    }

    /// Best direction for a new bond leaving atom `i`.
    pub fn free_direction(&self, i: usize) -> Vec2 {
        let p = self.atoms[i].pos;
        let nbrs = self.neighbors(i);
        let dirs: Vec<Vec2> = nbrs.iter().map(|&n| (self.atoms[n].pos - p).normalized()).collect();
        let deg30 = 30f32.to_radians();
        match dirs.len() {
            0 => vec2(deg30.cos(), -deg30.sin()),
            1 => {
                let d = dirs[0];
                let n = nbrs[0];
                // Straight line after a triple bond or a cumulated double.
                if let Some(bi) = self.find_bond(i, n) {
                    let o = self.bonds[bi].order;
                    if o == 3 || (o == 2 && self.bonds.iter().any(|b| (b.a == n || b.b == n) && b.order == 2 && b.other(n) != i)) {
                        return -d;
                    }
                }
                let c1 = rot(d, 120f32.to_radians());
                let c2 = rot(d, -120f32.to_radians());
                // Zig-zag: go away from the neighbour's other neighbours.
                let others: Vec<Pos2> = self.neighbors(n).into_iter().filter(|&x| x != i).map(|x| self.atoms[x].pos).collect();
                if others.is_empty() {
                    if c1.x > c2.x || (c1.x == c2.x && c1.y < c2.y) { c1 } else { c2 }
                } else {
                    let score = |c: Vec2| {
                        let q = p + c * BOND_LEN;
                        others.iter().map(|o| (*o - q).length()).sum::<f32>()
                    };
                    if score(c1) >= score(c2) { c1 } else { c2 }
                }
            }
            _ => {
                let mut angs: Vec<f32> = dirs.iter().map(|d| norm_angle(angle_of(*d))).collect();
                angs.sort_by(|a, b| a.partial_cmp(b).unwrap());
                let mut best_gap = -1.0;
                let mut best_mid = 0.0;
                for k in 0..angs.len() {
                    let a = angs[k];
                    let b = if k + 1 < angs.len() { angs[k + 1] } else { angs[0] + std::f32::consts::TAU };
                    if b - a > best_gap {
                        best_gap = b - a;
                        best_mid = (a + b) / 2.0;
                    }
                }
                vec2(best_mid.cos(), best_mid.sin())
            }
        }
    }

    /// Add a ring of `n` atoms (aromatic for benzene-like templates) attached by a click.
    pub fn add_ring(&mut self, n: usize, aromatic: bool, at: RingAnchor) -> Vec<usize> {
        self.add_ring_toward(n, aromatic, at, None)
    }

    /// Where a new ring's atoms go. `toward`: the mouse while the button is held, which steers
    /// it: in empty space the ring follows it; on an atom the ring turns about that atom to
    /// face it (and, pulled further than the ring is wide, hangs from the atom by a new bond);
    /// on a bond it goes to the mouse's side. Returns the ring's points and, when it hangs by
    /// a bond, the atom it hangs from.
    pub fn ring_layout(&self, n: usize, at: RingAnchor, toward: Option<Pos2>) -> (Vec<Pos2>, Option<usize>) {
        use std::f32::consts::PI;
        let l = BOND_LEN;
        let r = l / (2.0 * (PI / n as f32).sin());
        let apothem = l / (2.0 * (PI / n as f32).tan());
        let step = 2.0 * PI / n as f32;
        let mut pts = Vec::with_capacity(n);
        let mut hang = None;
        match at {
            RingAnchor::Point(c) => {
                // Even rings: flat sides left/right (pointy top) like the usual hexagon.
                let c = toward.unwrap_or(c);
                let start = -PI / 2.0;
                for k in 0..n {
                    let a = start + step * k as f32;
                    pts.push(c + vec2(a.cos(), a.sin()) * r);
                }
            }
            RingAnchor::Atom(i) => {
                let p = self.atoms[i].pos;
                let nbrs = self.neighbors(i);
                let usual = match nbrs.len() {
                    0 => vec2(0.0, -1.0),
                    // At the end of a bond the ring continues straight on, so the line
                    // through the bond cuts the ring into two mirror halves.
                    1 => (p - self.atoms[nbrs[0]].pos).normalized(),
                    _ => self.free_direction(i),
                };
                let (dir, far) = match toward {
                    Some(t) if (t - p).length() > l * 0.3 => ((t - p).normalized(), (t - p).length() > 2.0 * r + l * 0.6),
                    _ => (usual, false),
                };
                // Pulled well away: the ring hangs from the atom by a bond (a phenyl group).
                let base = if far {
                    hang = Some(i);
                    p + dir * l
                } else {
                    p
                };
                let c = base + dir * r;
                let a0 = angle_of(base - c);
                for k in 0..n {
                    let a = a0 + step * k as f32;
                    pts.push(c + vec2(a.cos(), a.sin()) * r);
                }
                pts[0] = base;
            }
            RingAnchor::Bond(bi) => {
                let (ia, ib) = (self.bonds[bi].a, self.bonds[bi].b);
                let pa = self.atoms[ia].pos;
                let pb = self.atoms[ib].pos;
                let mid = pa + (pb - pa) * 0.5;
                let mut nrm = rot((pb - pa).normalized(), PI / 2.0);
                match toward {
                    // The side the mouse is on.
                    Some(t) if (t - mid).dot(nrm).abs() > l * 0.1 => {
                        if (t - mid).dot(nrm) < 0.0 {
                            nrm = -nrm;
                        }
                    }
                    _ => {
                        // Put the ring on the side with fewer atoms.
                        let mut side = 0.0;
                        for k in self.neighbors(ia).into_iter().chain(self.neighbors(ib)) {
                            if k != ia && k != ib {
                                side += (self.atoms[k].pos - mid).dot(nrm);
                            }
                        }
                        if side > 0.0 {
                            nrm = -nrm;
                        }
                    }
                }
                let c = mid + nrm * apothem;
                let a0 = angle_of(pa - c);
                let a1 = angle_of(pb - c);
                let mut dirn = norm_angle(a1 - a0);
                dirn = if dirn < PI { 1.0 } else { -1.0 };
                for k in 0..n {
                    let a = a0 + dirn * step * k as f32;
                    pts.push(c + vec2(a.cos(), a.sin()) * r);
                }
                pts[0] = pa;
                pts[1] = pb;
            }
        }
        (pts, hang)
    }

    /// `add_ring`, steered by the mouse (see `ring_layout`).
    pub fn add_ring_toward(&mut self, n: usize, aromatic: bool, at: RingAnchor, toward: Option<Pos2>) -> Vec<usize> {
        let (pts, hang) = self.ring_layout(n, at, toward);
        let idx: Vec<usize> = pts.iter().map(|p| self.atom_or_new(*p)).collect();
        if let Some(h) = hang {
            self.add_bond(h, idx[0], 1, Stereo::None);
        }
        let mut ring_bonds = Vec::new();
        for k in 0..n {
            let a = idx[k];
            let b = idx[(k + 1) % n];
            if let Some(bi) = self.add_bond(a, b, 1, Stereo::None) {
                ring_bonds.push(bi);
            }
        }
        if aromatic && ring_bonds.len() == n {
            let has_double = |d: &Doc, i: usize, except: usize| {
                d.bonds.iter().enumerate().any(|(k, b)| k != except && (b.a == i || b.b == i) && b.order >= 2)
            };
            // Try both alternations and use the one that fits existing double bonds best.
            let mut best = (0usize, i32::MIN);
            for start in 0..2 {
                let mut score = 0;
                for k in (start..n).step_by(2) {
                    let bi = ring_bonds[k];
                    let b = &self.bonds[bi];
                    if b.order == 2 {
                        score += 2;
                    } else if has_double(self, b.a, bi) || has_double(self, b.b, bi) {
                        score -= 3;
                    }
                }
                if score > best.1 {
                    best = (start, score);
                }
            }
            for k in (best.0..n).step_by(2) {
                if n % 2 == 1 && k == n - 1 {
                    break;
                }
                let bi = ring_bonds[k];
                let (a, b) = (self.bonds[bi].a, self.bonds[bi].b);
                if self.bonds[bi].order == 1 && !has_double(self, a, bi) && !has_double(self, b, bi) {
                    self.bonds[bi].order = 2;
                }
            }
        }
        idx
    }

    /// Zig-zag chain points from `start` towards `toward`.
    pub fn chain_points(start: Pos2, toward: Pos2) -> Vec<Pos2> {
        let d = toward - start;
        let len = d.length();
        let step = BOND_LEN * (30f32.to_radians()).cos();
        let n = ((len / step).round() as usize).max(1);
        let dir = if len > 1e-3 { d / len } else { vec2(1.0, 0.0) };
        let mut perp = rot(dir, -std::f32::consts::FRAC_PI_2);
        if perp.y > 0.0 {
            perp = -perp;
        }
        let mut pts = vec![start];
        for k in 1..=n {
            let off = if k % 2 == 1 { perp * (BOND_LEN * 0.5) } else { Vec2::ZERO };
            pts.push(start + dir * (step * k as f32) + off);
        }
        pts
    }
}

#[derive(Clone, Copy, Debug)]
pub enum RingAnchor {
    Point(Pos2),
    Atom(usize),
    Bond(usize),
}

/// The app's egui context, for measuring text outside drawing code (set once fonts exist).
static MEASURE: std::sync::OnceLock<egui::Context> = std::sync::OnceLock::new();

/// Let caption boxes be measured with the real fonts from now on.
pub fn set_measure_context(ctx: &egui::Context) {
    let _ = MEASURE.set(ctx.clone());
}

/// Box of a caption: measured with the fonts in the running app (so selection frames, hit
/// tests and alignment fit the text), estimated elsewhere.
pub fn caption_rect(c: &Caption) -> egui::Rect {
    if let Some(ctx) = MEASURE.get() {
        let painter = egui::Painter::new(ctx.clone(), egui::LayerId::background(), egui::Rect::EVERYTHING);
        let mut cv = crate::render::EguiCanvas { painter: &painter, origin: Pos2::ZERO, zoom: 1.0 };
        let size = crate::render::caption_size(c, &mut cv as &mut dyn crate::render::Canvas);
        return egui::Rect::from_min_size(c.pos, size);
    }
    if c.seq.is_some() {
        let lines = crate::sequence::shown_lines(&c.text);
        let w = lines.iter().map(|l| l.number.chars().count() + l.text.chars().count()).max().unwrap_or(1).max(1) as f32 * c.size * 0.6;
        let h = lines.len().max(1) as f32 * c.size * 1.25;
        return egui::Rect::from_min_size(c.pos, vec2(w, h));
    }
    let lines: Vec<&str> = c.text.split('\n').collect();
    // Chinese, Japanese and Korean characters are as wide as they are high.
    let width = |l: &&str| l.chars().map(|c| if c >= '\u{1100}' && !('\u{2000}'..'\u{2E80}').contains(&c) { 1.0 } else { 0.55 }).sum::<f32>();
    let w = lines.iter().map(width).fold(0.55, f32::max) * c.size;
    let h = lines.len().max(1) as f32 * c.size * 1.2;
    egui::Rect::from_min_size(c.pos, vec2(w, h))
}

pub fn curved_points(from: Pos2, to: Pos2, n: usize) -> Vec<Pos2> {
    let d = to - from;
    let ctrl = from + d * 0.5 + rot(d, -std::f32::consts::FRAC_PI_2) * 0.45;
    (0..=n)
        .map(|k| {
            let t = k as f32 / n as f32;
            let a = from.to_vec2() * (1.0 - t) * (1.0 - t) + ctrl.to_vec2() * 2.0 * (1.0 - t) * t + to.to_vec2() * t * t;
            a.to_pos2()
        })
        .collect()
}
