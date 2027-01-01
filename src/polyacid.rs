//! Acids with two or more acid atoms alike in a row (P-67.2): diphosphoric, triphosphoric,
//! disulfuric, hypodiphosphorous, diboric, disilicic acid and the others, with all that can take
//! the place of their oxygen atoms and acid groups, and their esters, salts, halides, amides and
//! hydrazides: "methyl trihydrogen diphosphate", "O¹,O³-dimethyl dihydrogen diphosphate",
//! "1,3-dithiodiphosphonic O¹,S³-acid", "2-thiodiphosphoric tetrachloride",
//! "octamethyldiphosphoric tetraamide".
//!
//! One description of such an acid, `Chain`, serves both ways. A name says a part of it, `Said`,
//! and `fits` finds every acid a name can stand for. The namer leaves out letters and numbers
//! only where one acid is left; the reader takes the one that is left, or the one usually meant.

use std::collections::{BTreeMap, BTreeSet};

use crate::doc::{Doc, Selection, Stereo};
use crate::formats;
use crate::iupac::{alpha_cmp, assemble_list, atom_in_ring, ester_words, name_part, sides_of};
use crate::phosphorus::{bare, groups, split_words};
use crate::thiocarbonic::{after_letter, checked, marked, on_nitrogen, order};

#[path = "dicarbonic.rs"]
mod dicarbonic;

/// –O–O– and –S–S– in the place of one oxygen atom; beside the atomic numbers of the others.
const OO: u8 = 1;
const SS: u8 = 2;

/// A mononuclear acid whose centres make a row.
struct Kind {
    acid: &'static str,
    ion: &'static str,
    el: u8,
    /// Oxygen atoms on double bonds.
    twos: usize,
    /// Acid groups of the acid with one centre.
    own: usize,
    /// Whether the centre has a hydrogen atom that a group can replace.
    carbon: bool,
}

const fn kind(acid: &'static str, ion: &'static str, el: u8, twos: usize, own: usize, carbon: bool) -> Kind {
    Kind { acid, ion, el, twos, own, carbon }
}

const KINDS: &[Kind] = &[
    kind("phosphoric", "phosphate", 15, 1, 3, false),
    kind("phosphorous", "phosphite", 15, 0, 3, false),
    kind("phosphonic", "phosphonate", 15, 1, 2, true),
    kind("phosphonous", "phosphonite", 15, 0, 2, true),
    kind("arsoric", "arsorate", 33, 1, 3, false),
    kind("arsorous", "arsorite", 33, 0, 3, false),
    kind("arsonic", "arsonate", 33, 1, 2, true),
    kind("arsonous", "arsonite", 33, 0, 2, true),
    kind("stiboric", "stiborate", 51, 1, 3, false),
    kind("stiborous", "stiborite", 51, 0, 3, false),
    kind("stibonic", "stibonate", 51, 1, 2, true),
    kind("stibonous", "stibonite", 51, 0, 2, true),
    kind("boric", "borate", 5, 0, 3, false),
    kind("boronic", "boronate", 5, 0, 2, true),
    kind("silicic", "silicate", 14, 0, 4, false),
    kind("sulfuric", "sulfate", 16, 2, 2, false),
    kind("sulfurous", "sulfite", 16, 1, 2, false),
    kind("selenic", "selenate", 34, 2, 2, false),
    kind("selenous", "selenite", 34, 1, 2, false),
    kind("telluric", "tellurate", 52, 2, 2, false),
    kind("tellurous", "tellurite", 52, 1, 2, false),
    kind("carbonic", "carbonate", 6, 1, 2, false),
];

/// Whether a row of `KINDS` is the acid of carbon, whose chains have rules of their own (P-65.2.3).
fn of_carbon(kind: usize) -> bool {
    KINDS[kind].el == 6
}

/// What takes the place of a whole acid group: the word of its class, its prefix, and its SMILES;
/// in the order in which one is senior to the next (P-67.2.3, P-67.2.4), the halogens being of
/// one rank.
const CLASSES: &[(&str, &str, &str)] = &[
    ("bromide", "bromo", "Br"),
    ("chloride", "chloro", "Cl"),
    ("fluoride", "fluoro", "F"),
    ("iodide", "iodo", "I"),
    ("azide", "azido", "N=[N+]=[N-]"),
    ("cyanide", "cyano", "C#N"),
    ("isocyanide", "isocyano", "[N+]#[C-]"),
    ("isocyanate", "isocyanato", "N=C=O"),
    ("isothiocyanate", "isothiocyanato", "N=C=S"),
    ("isoselenocyanate", "isoselenocyanato", "N=C=[Se]"),
    ("amide", "amido", "N"),
    ("hydrazide", "hydrazido", "NN"),
    // (Of cyanic acid and the like, as prefixes only.)
    ("", "cyanato", "OC#N"),
    ("", "thiocyanato", "SC#N"),
    ("", "selenocyanato", "[Se]C#N"),
];
const AMIDE: usize = 10;
const HYDRAZIDE: usize = 11;

const MULT: [&str; 15] = ["", "", "di", "tri", "tetra", "penta", "hexa", "hepta", "octa", "nona", "deca", "undeca", "dodeca", "trideca", "tetradeca"];

/// What stands on a double bond of a centre.
#[derive(Clone, PartialEq, Eq, PartialOrd, Ord, Debug)]
enum Two {
    Y(u8),
    /// =NH, with the group it may have.
    N(Option<String>),
    /// =N–NH₂.
    Hydrazono,
    /// ≡N, in place of =O and of an acid group.
    Nitrido,
}

/// What stands on a single bond of a centre in place of an acid group, or on one.
#[derive(Clone, PartialEq, Eq, PartialOrd, Ord, Debug)]
enum One {
    /// A row of `CLASSES` other than the amide.
    Class(usize),
    /// An amide's nitrogen atom with its groups.
    N(Vec<String>),
    /// An acid group with its group; none for a hydrogen atom whose place is said, which is
    /// one on sulfur, selenium or tellurium.
    Y(u8, Option<String>),
}

#[derive(Clone, PartialEq, Eq, PartialOrd, Ord, Debug, Default)]
struct Centre {
    twos: Vec<Two>,
    ones: Vec<One>,
    /// The acid groups that have nothing on them: a hydrogen atom or a charge, both counted for
    /// the whole acid, whose hydrogen atoms have no place of their own.
    free: Vec<u8>,
    /// The group on the centre of a phosphonic acid or its like; empty for a hydrogen atom.
    carbon: Option<String>,
    /// What a name says of the centre itself: its nuclide or the mark of a stereodescriptor, as
    /// SMILES ("[!32P]", "[!3*]").
    beside: Vec<String>,
}

#[derive(Clone, PartialEq, Eq, PartialOrd, Ord, Debug)]
enum Link {
    Y(u8),
    N(Option<String>),
}

#[derive(Clone, PartialEq, Eq, PartialOrd, Ord, Debug)]
struct Chain {
    kind: usize,
    /// The centres bound to one another: "hypodi…".
    hypo: bool,
    centres: Vec<Centre>,
    links: Vec<Link>,
    /// Hydrogen atoms on the free acid groups.
    hydrogens: usize,
}

impl Chain {
    fn plain(kind: usize, hypo: bool, n: usize) -> Option<Chain> {
        let k = &KINDS[kind];
        let centres = (0..n)
            .map(|i| {
                let links = usize::from(i > 0) + usize::from(i + 1 < n);
                Some(Centre { twos: vec![Two::Y(8); k.twos], ones: Vec::new(), free: vec![8; k.own.checked_sub(links)?], carbon: k.carbon.then(String::new), beside: Vec::new() })
            })
            .collect::<Option<Vec<Centre>>>()?;
        Some(Chain { kind, hypo, centres, links: if hypo { Vec::new() } else { vec![Link::Y(8); n - 1] }, hydrogens: 0 })
    }

    /// The number of a centre: 1, 3, 5 …, or 1 and 2 where nothing stands between them.
    fn number(&self, i: usize) -> usize {
        if self.hypo { i + 1 } else { 2 * i + 1 }
    }

    /// The centre with a number.
    fn centre_at(&self, place: usize) -> Option<usize> {
        let i = if self.hypo { place.checked_sub(1)? } else if place % 2 == 1 { place / 2 } else { return None };
        (i < self.centres.len()).then_some(i)
    }

    /// The link with a number.
    fn link_at(&self, place: usize) -> Option<usize> {
        let i = if self.hypo || place % 2 == 1 { return None } else { (place / 2).checked_sub(1)? };
        (i < self.links.len()).then_some(i)
    }

    fn last(&self) -> usize {
        if self.hypo { self.centres.len() } else { 2 * self.centres.len() - 1 }
    }

    fn mirror(&self) -> Chain {
        let mut m = self.clone();
        m.centres.reverse();
        m.links.reverse();
        m
    }

    fn free(&self) -> usize {
        self.centres.iter().map(|c| c.free.len()).sum()
    }

    /// The same acid with what stands on each centre in order, and the charge of P(=O)–S⁻ on the
    /// oxygen atom, as these two are one ion; that of C(=O)–S⁻ on the sulfur atom.
    fn settled(mut self) -> Chain {
        let ion = self.hydrogens < self.free();
        let carbon = of_carbon(self.kind);
        for c in &mut self.centres {
            while ion && carbon {
                let (Some(f), Some(t)) = (c.free.iter().position(|&e| e == 8), c.twos.iter().position(|t| matches!(t, Two::Y(e) if *e > 8))) else { break };
                let Two::Y(e) = c.twos[t] else { break };
                c.twos[t] = Two::Y(8);
                c.free[f] = e;
            }
            while ion && !carbon {
                let (Some(f), Some(t)) = (c.free.iter().position(|&e| e > 8), c.twos.iter().position(|t| *t == Two::Y(8))) else { break };
                c.twos[t] = Two::Y(c.free[f]);
                c.free[f] = 8;
            }
            for o in &mut c.ones {
                if let One::N(gs) = o {
                    gs.sort();
                }
            }
            c.twos.sort();
            c.ones.sort();
            c.free.sort_unstable();
        }
        self
    }

    /// The one of the two ways to write the row that comes first.
    fn canonical(self) -> Chain {
        let a = self.settled();
        let b = a.mirror();
        a.min(b)
    }

    /// The nitrogen atoms a letter can stand for: the number of the centre, how many primes
    /// follow the letter, and where it is. The atoms between centres have numbers of their own.
    fn nitrogens(&self) -> Vec<(usize, usize, At)> {
        let mut out = Vec::new();
        for (i, c) in self.centres.iter().enumerate() {
            let amides = c.ones.iter().enumerate().filter(|o| matches!(o.1, One::N(_))).map(|o| At::Amide(i, o.0));
            let imides = c.twos.iter().enumerate().filter(|t| matches!(t.1, Two::N(_))).map(|t| At::Imide(i, t.0));
            out.extend(amides.chain(imides).enumerate().map(|(p, at)| (self.number(i), p, at)));
        }
        out
    }

    /// A group put on a nitrogen atom, where it has room for one more.
    fn with_group(&self, at: At, group: &str) -> Option<Chain> {
        let mut c = self.clone();
        match at {
            At::Amide(i, k) => match c.centres[i].ones.get_mut(k)? {
                One::N(gs) if gs.len() < 2 => {
                    gs.push(group.to_string());
                    gs.sort();
                }
                _ => return None,
            },
            At::Imide(i, k) => match c.centres[i].twos.get_mut(k)? {
                Two::N(g @ None) => *g = Some(group.to_string()),
                _ => return None,
            },
            At::Link(i) => match c.links.get_mut(i)? {
                Link::N(g @ None) => *g = Some(group.to_string()),
                _ => return None,
            },
        }
        Some(c)
    }

    /// Every chain that comes of one replacement at a place, or at any place.
    fn replaced(&self, op: Op, place: Option<usize>, out: &mut BTreeSet<Chain>) {
        let places = match place {
            Some(p) => p..=p,
            None => 1..=self.last(),
        };
        for p in places {
            if let Some(i) = self.link_at(p) {
                let new = match op {
                    Op::Y(e) => Link::Y(e),
                    Op::Imido => Link::N(None),
                    _ => continue,
                };
                if self.links[i] == Link::Y(8) {
                    let mut c = self.clone();
                    c.links[i] = new;
                    out.insert(c);
                }
                continue;
            }
            let Some(i) = self.centre_at(p) else { continue };
            let two = self.centres[i].twos.iter().position(|t| *t == Two::Y(8));
            let free = self.centres[i].free.iter().position(|&f| f == 8);
            let mut put = |f: &dyn Fn(&mut Centre)| {
                let mut c = self.clone();
                f(&mut c.centres[i]);
                out.insert(c);
            };
            match op {
                Op::Y(e) => {
                    if let Some(t) = two.filter(|_| e > 8) {
                        put(&|c| c.twos[t] = Two::Y(e));
                    }
                    if let Some(f) = free {
                        put(&|c| c.free[f] = e);
                    }
                }
                Op::Imido | Op::Hydrazono => {
                    if let Some(t) = two {
                        put(&|c| c.twos[t] = if op == Op::Imido { Two::N(None) } else { Two::Hydrazono });
                    }
                }
                Op::Nitrido => {
                    if let (Some(t), Some(f)) = (two, free) {
                        put(&|c| {
                            c.twos[t] = Two::Nitrido;
                            c.free.remove(f);
                        });
                    }
                }
                Op::Class(k) => {
                    if let Some(f) = free {
                        put(&|c| {
                            c.free.remove(f);
                            c.ones.push(if k == AMIDE { One::N(Vec::new()) } else { One::Class(k) });
                        });
                    }
                }
            }
        }
    }

    /// The free acid groups in the order in which they lose their hydrogen atoms, each as its
    /// centre and its place there: one on each centre first, those with fewer acid groups before
    /// the others.
    fn charge_order(&self) -> Vec<(usize, usize)> {
        let mut charged = vec![0usize; self.centres.len()];
        let mut out = Vec::new();
        while let Some(i) = (0..self.centres.len()).filter(|&i| charged[i] < self.centres[i].free.len()).min_by_key(|&i| (charged[i], self.centres[i].free.len(), i)) {
            out.push((i, charged[i]));
            charged[i] += 1;
        }
        out
    }

    /// The structure as SMILES.
    fn smiles(&self) -> String {
        self.written(false)
    }

    /// The same; `numbered`: with every hydrogen atom, the atoms that can lose one being marked
    /// with numbers from 201 on, as nuclides, in the order in which they lose it.
    fn written(&self, numbered: bool) -> String {
        let places = self.charge_order();
        let charges = if numbered { 0 } else { self.free().saturating_sub(self.hydrogens) };
        let symbol = match KINDS[self.kind].el {
            6 => "C",
            5 => "B",
            15 => "P",
            16 => "S",
            14 => "Si",
            33 => "As",
            51 => "Sb",
            34 => "Se",
            _ => "Te",
        };
        let y = |e: u8| match e {
            8 => "O",
            16 => "S",
            34 => "[Se]",
            52 => "[Te]",
            OO => "OO",
            _ => "SS",
        };
        let end = |e: u8, minus: bool| match (e, minus) {
            (8, false) => "O",
            (8, true) => "[O-]",
            (16, false) => "S",
            (16, true) => "[S-]",
            (34, false) => "[SeH]",
            (34, true) => "[Se-]",
            (52, false) => "[TeH]",
            (52, true) => "[Te-]",
            (OO, false) => "OO",
            (OO, true) => "O[O-]",
            (_, false) => "SS",
            (_, true) => "S[S-]",
        };
        let mut out = String::new();
        for (i, c) in self.centres.iter().enumerate() {
            let hydrogen = c.carbon.as_deref() == Some("");
            out += &if hydrogen { format!("[{symbol}H]") } else if symbol.len() == 1 { symbol.to_string() } else { format!("[{symbol}]") };
            c.beside.iter().for_each(|b| out += &format!("({b})"));
            for t in &c.twos {
                out += &match t {
                    Two::Y(e) => format!("(={})", y(*e)),
                    Two::N(None) => "(=N)".to_string(),
                    Two::N(Some(g)) => format!("(=N({g}))"),
                    Two::Hydrazono => "(=NN)".to_string(),
                    Two::Nitrido => "(#N)".to_string(),
                };
            }
            if let Some(g) = c.carbon.as_deref().filter(|g| !g.is_empty()) {
                out += &format!("({g})");
            }
            for o in &c.ones {
                out += &match o {
                    One::Class(k) => format!("({})", CLASSES[*k].2),
                    One::N(gs) => format!("(N{})", gs.iter().map(|g| format!("({g})")).collect::<String>()),
                    One::Y(e, None) => format!("({})", end(*e, false)),
                    One::Y(e, Some(g)) => format!("({}({g}))", y(*e)),
                };
            }
            for (k, &e) in c.free.iter().enumerate() {
                let at = places.iter().position(|p| *p == (i, k)).unwrap_or(0);
                out += &if !numbered {
                    format!("({})", end(e, at < charges))
                } else if e == OO || e == SS {
                    format!("({}[{}{}H])", if e == OO { "O" } else { "S" }, 201 + at, if e == OO { "O" } else { "S" })
                } else {
                    format!("([{}{}H])", 201 + at, letter(e))
                };
            }
            match self.links.get(i) {
                Some(Link::Y(e)) => out += y(*e),
                Some(Link::N(None)) => out += "N",
                Some(Link::N(Some(g))) => out += &format!("N({g})"),
                None => {}
            }
        }
        out
    }
}

/// Where a nitrogen atom is.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum At {
    Amide(usize, usize),
    Imide(usize, usize),
    Link(usize),
}

/// What a prefix puts in place of oxygen.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Debug)]
enum Op {
    Y(u8),
    Imido,
    Hydrazono,
    Nitrido,
    Class(usize),
}

impl Op {
    fn word(self) -> &'static str {
        match self {
            Op::Y(OO) => "peroxy",
            Op::Y(SS) => "(dithioperoxy)",
            Op::Y(16) => "thio",
            Op::Y(34) => "seleno",
            Op::Y(_) => "telluro",
            Op::Imido => "imido",
            Op::Hydrazono => "hydrazono",
            Op::Nitrido => "nitrido",
            Op::Class(k) => CLASSES[k].1,
        }
    }
}

/// How a group on a nitrogen atom is placed: by nothing, by a letter with its primes, or by the
/// letter with the number of its centre as well.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Debug)]
enum OnN {
    Any,
    Letter(usize),
    Number(usize, usize),
}

/// A group of an ester or a hydrogen atom of an acid group: the letter (an atomic number, `OO`
/// or `SS`), the number of the centre, and the group.
type Ester = (Option<u8>, Option<usize>, Option<String>);

/// What a name says.
#[derive(Clone, Debug, Default)]
struct Said {
    kind: usize,
    hypo: bool,
    n: usize,
    ops: Vec<(Op, Option<usize>)>,
    /// Groups on centres, and on the nitrogen atoms between them, by number.
    on_centre: Vec<(Option<usize>, String)>,
    on_n: Vec<(OnN, String)>,
    esters: Vec<Ester>,
    /// Hydrogen atoms said without a letter.
    hydrogens: usize,
    /// Class words: the row, how many, and where.
    classes: Vec<(usize, usize, Vec<usize>)>,
    /// "…ic acid", with the letters it may have: every acid group left has its hydrogen atom.
    acid: Option<Vec<(u8, usize)>>,
    /// =NH or =N–NH₂ on every centre, said by an infix: "dicarbonimidic", "dicarbonohydrazonic".
    every: Option<Op>,
    /// The descriptors of the double bonds of centres, "1Ξ,3Ξ".
    ez: String,
}

/// No name has more acids to choose from.
const MOST: usize = 3000;

/// Every acid the words can stand for, each once.
fn fits(s: &Said) -> Option<Vec<Chain>> {
    let mut start = Chain::plain(s.kind, s.hypo, s.n)?;
    if let Some(op) = s.every {
        let two = if op == Op::Hydrazono { Two::Hydrazono } else { Two::N(None) };
        start.centres.iter_mut().flat_map(|c| &mut c.twos).for_each(|t| *t = two.clone());
    }
    fits_from(s, start)
}

fn fits_from(s: &Said, start: Chain) -> Option<Vec<Chain>> {
    let mut now: BTreeSet<Chain> = BTreeSet::from([start]);
    let step = |now: BTreeSet<Chain>, f: &dyn Fn(&Chain, &mut BTreeSet<Chain>)| -> Option<BTreeSet<Chain>> {
        let mut out = BTreeSet::new();
        for c in &now {
            f(c, &mut out);
            if out.len() > MOST {
                return None;
            }
        }
        (!out.is_empty()).then_some(out)
    };
    for &(op, place) in &s.ops {
        now = step(now, &|c, out| c.replaced(op, place, out))?;
    }
    for (place, g) in &s.on_centre {
        now = step(now, &|c, out| {
            for p in place.map_or(1..=c.last(), |p| p..=p) {
                let mut new = c.clone();
                if let Some(i) = c.centre_at(p) {
                    if c.centres[i].carbon.as_deref() == Some("") {
                        new.centres[i].carbon = Some(g.clone());
                        out.insert(new);
                    }
                } else if let Some(i) = c.link_at(p) {
                    if c.links[i] == Link::N(None) {
                        new.links[i] = Link::N(Some(g.clone()));
                        out.insert(new);
                    }
                }
            }
        })?;
    }
    for (row, count, places) in &s.classes {
        if !places.is_empty() && places.len() != *count {
            return None;
        }
        for k in 0..*count {
            now = step(now, &|c, out| c.replaced(Op::Class(*row), places.get(k).copied(), out))?;
        }
    }
    if !s.classes.is_empty() {
        now.retain(|c| c.free() == 0);
    }
    // The letters of an acid: those with sulfur and the like have the hydrogen atom there.
    let heavy = |c: &Chain| c.centres.iter().flat_map(|x| &x.free).filter(|&&e| e > 8).count();
    if let Some(letters) = &s.acid {
        for &(e, place) in letters.iter().filter(|l| l.0 != 8) {
            now = step(now, &|c, out| {
                let Some(i) = c.centre_at(place) else { return };
                if let Some(f) = c.centres[i].free.iter().position(|&x| x == e) {
                    let mut new = c.clone();
                    new.centres[i].free.remove(f);
                    new.centres[i].ones.push(One::Y(e, None));
                    out.insert(new);
                }
            })?;
        }
        if !letters.is_empty() {
            now.retain(|c| heavy(c) == 0);
        }
    }
    for (letter, place, group) in s.esters.iter().filter(|e| e.0.is_some()).chain(s.esters.iter().filter(|e| e.0.is_none())) {
        now = step(now, &|c, out| {
            for i in 0..c.centres.len() {
                if place.is_some_and(|p| c.number(i) != p) {
                    continue;
                }
                let mut kinds = c.centres[i].free.clone();
                kinds.dedup();
                for e in kinds.into_iter().filter(|e| letter.is_none_or(|l| l == *e)) {
                    let mut new = c.clone();
                    let f = c.centres[i].free.iter().position(|&x| x == e).unwrap_or(0);
                    new.centres[i].free.remove(f);
                    new.centres[i].ones.push(One::Y(e, group.clone()));
                    out.insert(new);
                }
            }
        })?;
    }
    // Sulfur with nothing said of it is on a double bond as far as there is room for it. (In an
    // acid of carbon and its ion it is the atom of the acid group, as in every thioic acid.)
    let least = if of_carbon(s.kind) { now.iter().map(heavy).max()? } else { now.iter().map(heavy).min()? };
    if !without_letter(s) {
        now.retain(|c| heavy(c) == least);
    }
    let mut out: BTreeSet<Chain> = BTreeSet::new();
    for mut c in now {
        if s.acid.is_none() && s.hydrogens > c.free() {
            continue;
        }
        // Every acid group has its hydrogen atom: that on sulfur has its place there.
        if s.acid.is_some() || s.hydrogens == c.free() {
            for x in &mut c.centres {
                for k in (0..x.free.len()).rev().filter(|&k| x.free[k] > 8).collect::<Vec<_>>() {
                    let e = x.free.remove(k);
                    x.ones.push(One::Y(e, None));
                }
            }
            c.hydrogens = c.free();
        } else {
            c.hydrogens = s.hydrogens;
        }
        for c in with_n_groups(&c, &s.on_n) {
            out.insert(c.canonical());
            if out.len() > MOST {
                return None;
            }
        }
    }
    (!out.is_empty()).then(|| out.into_iter().collect())
}

/// Whether a group of an acid of carbon has no letter: with sulfur in the acid group it could be
/// on either atom.
fn without_letter(s: &Said) -> bool {
    of_carbon(s.kind) && s.esters.iter().any(|e| e.0.is_none() && e.2.is_some())
}

/// The groups of a name put on the nitrogen atoms of an acid in every way it allows.
fn with_n_groups(c: &Chain, said: &[(OnN, String)]) -> Vec<Chain> {
    let mut now = vec![c.clone()];
    for (at, g) in said.iter().filter(|s| matches!(s.0, OnN::Number(..))) {
        let OnN::Number(primes, place) = *at else { continue };
        now = now.iter().filter_map(|c| c.with_group(c.nitrogens().into_iter().find(|n| (n.0, n.1) == (place, primes))?.2, g)).collect();
    }
    let every = |c: &Chain| -> Vec<At> { c.nitrogens().into_iter().map(|n| n.2).chain((0..c.links.len()).filter(|&i| matches!(c.links[i], Link::N(_))).map(At::Link)).collect() };
    let labels: BTreeSet<usize> = said.iter().filter_map(|s| if let OnN::Letter(p) = s.0 { Some(p) } else { None }).collect();
    // Each chain on the way with the atoms that have a letter already: another letter is another
    // atom.
    let mut lettered: Vec<(Chain, Vec<At>)> = now.into_iter().map(|c| (c, Vec::new())).collect();
    for label in labels {
        let gs: Vec<&String> = said.iter().filter(|s| s.0 == OnN::Letter(label)).map(|s| &s.1).collect();
        let mut next: Vec<(Chain, Vec<At>)> = Vec::new();
        for (c, used) in lettered {
            for at in every(&c).into_iter().filter(|a| !used.contains(a)) {
                if let Some(new) = gs.iter().try_fold(c.clone(), |c, g| c.with_group(at, g)) {
                    next.push((new, used.iter().copied().chain([at]).collect()));
                }
            }
        }
        next.truncate(MOST);
        lettered = next;
    }
    let mut now: Vec<Chain> = lettered.into_iter().map(|l| l.0).collect();
    for (_, g) in said.iter().filter(|s| s.0 == OnN::Any) {
        let next: BTreeSet<Chain> = now.iter().flat_map(|c| every(c).into_iter().filter_map(|at| c.with_group(at, g)).collect::<Vec<_>>()).collect();
        now = next.into_iter().take(MOST).collect();
    }
    now
}

// ---------------------------------------------------------------- structure to name

/// A row of centres in a structure; the groups are marks, `@` and the number of the bond to the
/// group in `bonds`.
struct Found {
    chain: Chain,
    bonds: Vec<Bond>,
    atoms: Vec<usize>,
    /// The centres in their order in the chain.
    row: Vec<usize>,
}

/// What a group of the acid is on.
#[derive(Clone, Copy, PartialEq, Debug)]
enum On {
    Acid,
    Nitrogen,
    Centre,
}

/// The bond from an atom of the acid to one of a group.
type Bond = (usize, usize, On);

fn mark(bonds: &mut Vec<Bond>, from: usize, to: usize, on: On) -> String {
    bonds.push((from, to, on));
    format!("@{:04}", bonds.len() - 1)
}

/// Every row of two or more centres alike, of other elements than carbon.
fn find(d: &Doc) -> Vec<Found> {
    find_of(d, None)
}

/// The same; `carbon`: the carbon atoms that make such rows instead.
fn find_of(d: &Doc, carbon: Option<&[usize]>) -> Vec<Found> {
    let plain = |i: usize| d.atoms[i].charge == 0 && d.atoms[i].label.is_none();
    let end = |i: usize| d.neighbors(i).len() == 1;
    let two = |c: usize, x: usize| order(d, c, x) == 2 && plain(x) && (matches!(d.atoms[x].el, 8 | 16 | 34 | 52) && end(x) || d.atoms[x].el == 7);
    let is_centre = |i: usize| {
        if let Some(c) = carbon {
            return c.contains(&i);
        }
        plain(i)
            && match d.atoms[i].el {
                5 | 14 | 15 | 33 | 51 => true,
                16 | 34 | 52 => d.neighbors(i).iter().any(|&x| two(i, x)),
                _ => false,
            }
    };
    if (0..d.atoms.len()).filter(|&i| is_centre(i)).count() < 2 {
        return Vec::new();
    }
    let centres: Vec<usize> = (0..d.atoms.len()).filter(|&i| is_centre(i) && !atom_in_ring(d, i)).collect();
    // The next centres of one: what stands between, and the centre.
    let next = |c: usize| -> Vec<(Vec<usize>, usize)> {
        let mut out = Vec::new();
        for a in d.neighbors(c).into_iter().filter(|&a| order(d, c, a) == 1) {
            if centres.contains(&a) && d.atoms[a].el == d.atoms[c].el {
                out.push((Vec::new(), a));
                continue;
            }
            if !plain(a) || is_centre(a) || !matches!(d.atoms[a].el, 7 | 8 | 16 | 34 | 52) {
                continue;
            }
            for b in d.neighbors(a).into_iter().filter(|&b| b != c && order(d, a, b) == 1) {
                if centres.contains(&b) && d.atoms[b].el == d.atoms[c].el {
                    out.push((vec![a], b));
                } else if matches!(d.atoms[a].el, 8 | 16) && d.atoms[b].el == d.atoms[a].el && plain(b) && !is_centre(b) {
                    out.extend(d.neighbors(b).into_iter().filter(|&e| e != a && order(d, b, e) == 1 && centres.contains(&e) && d.atoms[e].el == d.atoms[c].el).map(|e| (vec![a, b], e)));
                }
            }
        }
        out
    };
    let mut seen: BTreeSet<usize> = BTreeSet::new();
    let mut out = Vec::new();
    for &start in &centres {
        if seen.contains(&start) {
            continue;
        }
        // All centres joined to this one, and the ends of their row.
        let mut row = vec![start];
        let mut k = 0;
        while k < row.len() {
            for (_, b) in next(row[k]) {
                if !row.contains(&b) {
                    row.push(b);
                }
            }
            k += 1;
        }
        seen.extend(row.iter().copied());
        if row.len() < 2 || row.iter().any(|&c| next(c).len() > 2) {
            continue;
        }
        let Some(&first) = row.iter().find(|&&c| next(c).len() == 1) else { continue };
        if let Some(f) = row_at(d, first, row.len(), &next, &two) {
            out.push(f);
        }
    }
    out
}

fn row_at(d: &Doc, first: usize, n: usize, next: &dyn Fn(usize) -> Vec<(Vec<usize>, usize)>, two: &dyn Fn(usize, usize) -> bool) -> Option<Found> {
    let mut bonds = Vec::new();
    let mut atoms = Vec::new();
    let mut centres = Vec::new();
    let mut links = Vec::new();
    let mut hydrogens = 0;
    let mut direct = 0;
    let mut kind: Option<usize> = None;
    let (mut now, mut before): (usize, Option<usize>) = (first, None);
    let mut done = vec![first];
    loop {
        let on = next(now);
        let onward = on.iter().find(|x| Some(x.1) != before);
        let mut c = Centre::default();
        let bridge: Vec<usize> = on.iter().flat_map(|x| if x.0.is_empty() { vec![x.1] } else { x.0.clone() }).collect();
        atoms.push(now);
        for a in d.neighbors(now).into_iter().filter(|a| !bridge.contains(a)) {
            // (The nitrogen atom of a ring is a part of the group it is in.)
            let ring_n = d.atoms[a].el == 7 && d.atoms[a].charge == 0 && atom_in_ring(d, a) && !atom_in_ring(d, now);
            if d.atoms[a].el != 6 && !ring_n || d.neighbors(a).len() == 2 && d.neighbors(a).iter().any(|&x| order(d, a, x) == 3) {
                atoms.push(a);
            }
            let far: Vec<usize> = d.neighbors(a).into_iter().filter(|&x| x != now).collect();
            if two(now, a) {
                c.twos.push(match (d.atoms[a].el, &far[..]) {
                    (7, []) => Two::N(None),
                    (7, [r]) if order(d, a, *r) == 1 && d.atoms[*r].el == 7 && d.atoms[*r].charge == 0 && d.neighbors(*r).len() == 1 => {
                        atoms.push(*r);
                        Two::Hydrazono
                    }
                    (7, [r]) if order(d, a, *r) == 1 && (d.atoms[*r].el == 6 || d.atoms[now].el == 6) => Two::N(Some(mark(&mut bonds, a, *r, On::Nitrogen))),
                    (7, _) => return None,
                    (e, _) => Two::Y(e),
                });
                continue;
            }
            if d.atoms[a].el == 7 && order(d, now, a) == 3 && far.is_empty() {
                c.twos.push(Two::Nitrido);
                continue;
            }
            if order(d, now, a) != 1 {
                return None;
            }
            single(d, now, a, &far, &mut c, &mut bonds, &mut atoms, &mut hydrogens)?;
        }
        if c.carbon.is_none() && d.implicit_h(now) == 1 {
            c.carbon = Some(String::new());
        } else if d.implicit_h(now) > 0 {
            return None;
        }
        // The acid these are the parts of.
        let twos = c.twos.len();
        let ones = c.ones.len() + c.free.len() + on.len() + usize::from(c.twos.contains(&Two::Nitrido));
        let k = KINDS.iter().position(|k| k.el == d.atoms[now].el && k.twos == twos && k.own == ones && k.carbon == c.carbon.is_some())?;
        if *kind.get_or_insert(k) != k {
            return None;
        }
        centres.push(c);
        let Some((between, b)) = onward else { break };
        atoms.extend(between);
        match between[..] {
            [] => direct += 1,
            [a] if d.atoms[a].el == 7 => {
                let far: Vec<usize> = d.neighbors(a).into_iter().filter(|&x| x != now && x != *b).collect();
                links.push(match far[..] {
                    [] => Link::N(None),
                    [r] if (d.atoms[r].el == 6 || d.atoms[now].el == 6) && order(d, a, r) == 1 => Link::N(Some(mark(&mut bonds, a, r, On::Nitrogen))),
                    _ => return None,
                });
            }
            [a] if d.neighbors(a).len() == 2 => links.push(Link::Y(d.atoms[a].el)),
            [a, _] => links.push(Link::Y(if d.atoms[a].el == 8 { OO } else { SS })),
            _ => return None,
        }
        if done.contains(b) {
            return None;
        }
        done.push(*b);
        before = Some(now);
        now = *b;
    }
    // ("Hypodi…" is of two centres only.)
    if centres.len() != n || direct > 0 && (n != 2 || !links.is_empty()) {
        return None;
    }
    atoms.sort_unstable();
    atoms.dedup();
    Some(Found { chain: Chain { kind: kind?, hypo: direct > 0, centres, links, hydrogens }, bonds, atoms, row: done })
}

/// What stands on a single bond of a centre.
#[allow(clippy::too_many_arguments)]
fn single(d: &Doc, c: usize, a: usize, far: &[usize], out: &mut Centre, bonds: &mut Vec<Bond>, atoms: &mut Vec<usize>, hydrogens: &mut usize) -> Option<()> {
    let charge = |i: usize| d.atoms[i].charge;
    let el = |i: usize| d.atoms[i].el;
    // An atom an ester's group is bound by. (An acyl group makes an anhydride.)
    // (On carbonic acid also a ring's nitrogen atom, that of an activated ester.)
    let holds = |y: usize, r: usize| (matches!(el(r), 6 | 14 | 32 | 50) && charge(r) == 0 && order(d, y, r) == 1 && (atom_in_ring(d, r) || !d.neighbors(r).iter().any(|&z| el(z) != 6 && order(d, r, z) > 1))) || el(c) == 6 && el(r) == 7 && charge(r) == 0 && atom_in_ring(d, r);
    match (el(a), far) {
        (9 | 17 | 35 | 53, []) => out.ones.push(One::Class([35, 17, 9, 53].iter().position(|&e| e == el(a))?)),
        (8 | 16 | 34 | 52, []) => match (charge(a), d.implicit_h(a)) {
            (-1, 0) => out.free.push(el(a)),
            (0, 1) if el(a) == 8 => {
                out.free.push(8);
                *hydrogens += 1;
            }
            (0, 1) => out.ones.push(One::Y(el(a), None)),
            _ => return None,
        },
        (8 | 16 | 34 | 52, [r]) if charge(a) == 0 => {
            // –O–C≡N and its like.
            let ends = d.neighbors(*r);
            if el(a) != 52 && el(*r) == 6 && ends.len() == 2 && ends.iter().any(|&n| el(n) == 7 && order(d, *r, n) == 3) {
                atoms.extend(ends.into_iter().filter(|&x| x != a));
                atoms.push(*r);
                out.ones.push(One::Class(CLASSES.len() - 3 + [8, 16, 34].iter().position(|&e| e == el(a))?));
            } else if holds(a, *r) {
                out.ones.push(One::Y(el(a), Some(mark(bonds, a, *r, On::Acid))));
            } else if el(*r) == el(a) && matches!(el(a), 8 | 16) {
                // –O–OH, –O–OR, –S–SR.
                atoms.push(*r);
                let pair = if el(a) == 8 { OO } else { SS };
                match ends.into_iter().find(|&x| x != a) {
                    None if charge(*r) == -1 => out.free.push(pair),
                    None if d.implicit_h(*r) == 1 => {
                        out.free.push(pair);
                        *hydrogens += 1;
                    }
                    Some(g) if charge(*r) == 0 && holds(*r, g) => out.ones.push(One::Y(pair, Some(mark(bonds, *r, g, On::Acid)))),
                    _ => return None,
                }
            } else {
                return None;
            }
        }
        (7, _) => {
            // Azide and isocyanate.
            if let [m] = far {
                let past = d.neighbors(*m).into_iter().find(|&x| x != a);
                if el(*m) == 7 && charge(*m) == 1 && order(d, a, *m) == 2 && charge(a) == 0 {
                    let e = past.filter(|&e| el(e) == 7 && charge(e) == -1 && d.neighbors(e).len() == 1)?;
                    atoms.extend([*m, e]);
                    out.ones.push(One::Class(4));
                    return Some(());
                }
                if el(*m) == 6 && order(d, a, *m) == 3 && charge(a) == 1 && charge(*m) == -1 {
                    atoms.push(*m);
                    out.ones.push(One::Class(6));
                    return Some(());
                }
                if el(*m) == 6 && order(d, a, *m) == 2 {
                    let e = past.filter(|&e| order(d, *m, e) == 2 && d.neighbors(e).len() == 1)?;
                    atoms.extend([*m, e]);
                    out.ones.push(One::Class(7 + [8, 16, 34].iter().position(|&x| x == el(e))?));
                    return Some(());
                }
            }
            // (A ring joined by its nitrogen atom is a group on the centre: "1,3-di(morpholin-4-
            // yl)diphosphonic acid", P-67.1.2.4.2.)
            if charge(a) == 0 && el(c) != 6 && atom_in_ring(d, a) && !atom_in_ring(d, c) && out.carbon.is_none() {
                out.carbon = Some(mark(bonds, c, a, On::Centre));
                return Some(());
            }
            if charge(a) != 0 || atom_in_ring(d, a) || far.iter().any(|&r| order(d, a, r) != 1) {
                return None;
            }
            if let [m] = far {
                if el(*m) == 7 && charge(*m) == 0 && d.neighbors(*m).len() == 1 {
                    atoms.push(*m);
                    out.ones.push(One::Class(HYDRAZIDE));
                    return Some(());
                }
            }
            if far.iter().any(|&r| el(c) != 6 && (el(r) != 6 || charge(r) != 0)) {
                return None;
            }
            let gs = far.iter().map(|&r| mark(bonds, a, r, On::Nitrogen)).collect();
            out.ones.push(One::N(gs));
        }
        (6, _) => {
            if let [n] = far {
                if el(*n) == 7 && order(d, a, *n) == 3 && charge(*n) == 0 {
                    atoms.push(*n);
                    out.ones.push(One::Class(5));
                    return Some(());
                }
            }
            if charge(a) != 0 || out.carbon.is_some() || el(c) == 6 {
                return None;
            }
            out.carbon = Some(mark(bonds, c, a, On::Centre));
        }
        _ => return None,
    }
    Some(())
}

/// The class a compound is named in: the acid with its esters and salts, or what has taken the
/// place of every acid group.
#[derive(Clone, Copy, PartialEq, Debug)]
enum Class {
    Acid,
    Halide,
    /// The rows of `CLASSES` below the halogens.
    Row(usize),
}

fn class_of(c: &Chain) -> Option<Class> {
    let ones = || c.centres.iter().flat_map(|x| &x.ones);
    if c.free() > 0 || ones().any(|o| matches!(o, One::Y(..))) {
        return Some(Class::Acid);
    }
    let rows: Vec<usize> = ones().map(|o| if let One::Class(k) = o { *k } else { AMIDE }).collect();
    if rows.iter().any(|&k| k < 4) {
        return Some(Class::Halide);
    }
    rows.into_iter().min().filter(|&k| k <= HYDRAZIDE).map(Class::Row)
}

/// All that can be said of an acid, everything with its letter and number.
fn say(c: &Chain, class: Class) -> Said {
    let mut s = Said { kind: c.kind, hypo: c.hypo, n: c.centres.len(), hydrogens: c.hydrogens, ..Default::default() };
    let mut classes: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    let mut letters: Vec<(u8, usize)> = Vec::new();
    for (i, x) in c.centres.iter().enumerate() {
        let k = c.number(i);
        if let Some(g) = x.carbon.as_ref().filter(|g| !g.is_empty()) {
            s.on_centre.push((Some(k), g.clone()));
        }
        let mut primes = 0;
        let mut replaced = false;
        // (The letter without primes is of the nitrogen atom with more groups.)
        let mut ones: Vec<&One> = x.ones.iter().collect();
        ones.sort_by_key(|o| if let One::N(gs) = o { std::cmp::Reverse(gs.len()) } else { std::cmp::Reverse(0) });
        for o in ones {
            match o {
                One::N(gs) => {
                    s.on_n.extend(gs.iter().map(|g| (OnN::Number(primes, k), g.clone())));
                    primes += 1;
                    if class == Class::Row(AMIDE) { classes.entry(AMIDE).or_default().push(k) } else { s.ops.push((Op::Class(AMIDE), Some(k))) }
                }
                One::Class(r) => {
                    let own = match class {
                        Class::Acid => false,
                        Class::Halide => *r < 4,
                        Class::Row(p) => p == *r,
                    };
                    if own { classes.entry(*r).or_default().push(k) } else { s.ops.push((Op::Class(*r), Some(k))) }
                }
                One::Y(e, g) => {
                    if *e != 8 {
                        s.ops.push((Op::Y(*e), Some(k)));
                    }
                    s.esters.push((Some(*e), Some(k), g.clone()));
                    if g.is_none() {
                        letters.push((*e, k));
                    }
                }
            }
        }
        for &e in &x.free {
            if e != 8 {
                s.ops.push((Op::Y(e), Some(k)));
                replaced |= e > 8;
            }
        }
        for t in &x.twos {
            match t {
                Two::Y(8) => {}
                Two::Y(e) => {
                    s.ops.push((Op::Y(*e), Some(k)));
                    replaced = true;
                }
                Two::N(g) => {
                    s.ops.push((Op::Imido, Some(k)));
                    s.on_n.extend(g.iter().map(|g| (OnN::Number(primes, k), g.clone())));
                    primes += 1;
                }
                Two::Hydrazono => s.ops.push((Op::Hydrazono, Some(k))),
                Two::Nitrido => s.ops.push((Op::Nitrido, Some(k))),
            }
        }
        // (An oxygen atom's letter beside those of others, where that centre has sulfur too.)
        if replaced && !x.free.is_empty() && !letters.iter().any(|l| l.1 == k) {
            letters.push((8, k));
        }
        match c.links.get(i) {
            Some(Link::Y(8)) | None => {}
            Some(Link::Y(e)) => s.ops.push((Op::Y(*e), Some(k + 1))),
            Some(Link::N(g)) => {
                s.ops.push((Op::Imido, Some(k + 1)));
                s.on_centre.extend(g.iter().map(|g| (Some(k + 1), g.clone())));
            }
        }
    }
    s.classes = classes.into_iter().map(|(r, at)| (r, at.len(), at)).collect();
    if of_carbon(c.kind) {
        dicarbonic::say_more(&mut s, c, class);
    }
    let acid = class == Class::Acid && c.hydrogens == c.free() && !s.esters.iter().any(|e| e.2.is_some());
    if acid {
        s.esters.clear();
        s.hydrogens = 0;
        if of_carbon(c.kind) {
            letters.retain(|l| dicarbonic::unlike(c, l.1));
        }
        if !of_carbon(c.kind) && letters.iter().all(|l| l.0 == 8) {
            letters.clear();
        }
        letters.sort_by_key(|l| (letter(l.0), l.1));
        s.acid = Some(letters);
    }
    s
}

fn letter(e: u8) -> &'static str {
    match e {
        8 => "O",
        16 => "S",
        34 => "Se",
        52 => "Te",
        OO => "OO",
        _ => "SS",
    }
}

impl Said {
    /// The numbers in the order in which each lower set decides (P-67.2.2.1, P-31.1.4).
    fn key(&self, c: &Chain) -> Vec<Vec<usize>> {
        let mut k = self.key_of_acid(c);
        if of_carbon(self.kind) {
            // (What takes the place of oxygen before the acid groups, "1-amido-2-thiodicarbonic
            // acid", P-65.2.3.1.4, and before the class words, P-65.5.3.2.)
            k[..4].rotate_left(2);
        }
        k
    }

    fn key_of_acid(&self, c: &Chain) -> Vec<Vec<usize>> {
        let sorted = |mut v: Vec<usize>| {
            v.sort_unstable();
            v
        };
        let mut principal: Vec<usize> = self.classes.iter().flat_map(|x| x.2.clone()).collect();
        if self.classes.is_empty() {
            for (i, x) in c.centres.iter().enumerate() {
                let acids = x.free.len() + x.ones.iter().filter(|o| matches!(o, One::Y(..))).count();
                principal.extend(vec![c.number(i); acids]);
            }
        }
        let mut ops: Vec<(&str, usize)> = self.ops.iter().filter_map(|o| Some((o.0.word().trim_start_matches('('), o.1?))).collect();
        ops.sort();
        let mut letters: Vec<(&str, usize)> = self.acid.iter().flatten().map(|l| (letter(l.0), l.1)).collect();
        letters.sort();
        // (A letter is lower than a number, and one without primes lower than the primed,
        // P-14.3.5.)
        let mut groups: Vec<(&String, usize)> = self.on_centre.iter().filter_map(|g| Some((&g.1, 10_000 + 10 * g.0?))).collect();
        groups.extend(self.on_n.iter().filter_map(|g| if let OnN::Number(p, k) = g.0 { Some((&g.1, 10 * k + p)) } else { None }));
        groups.sort_by(|a, b| alpha_cmp(a.0, b.0).then(a.1.cmp(&b.1)));
        let mut esters: Vec<(&String, usize)> = self.esters.iter().filter_map(|e| Some((e.2.as_ref()?, e.1?))).collect();
        esters.sort_by(|a, b| alpha_cmp(a.0, b.0).then(a.1.cmp(&b.1)));
        // (Like groups at both ends by their letters: "O¹,S³-diethyl", not "O³,S¹-diethyl"; then the
        // hydrogen atoms that have a letter.)
        let mut lettered: Vec<(&String, &str, usize)> = self.esters.iter().filter_map(|e| Some((e.2.as_ref()?, e.0.map_or("", letter), e.1?))).collect();
        lettered.sort_by(|a, b| alpha_cmp(a.0, b.0).then((a.1, a.2).cmp(&(b.1, b.2))));
        let mut held: Vec<(&str, usize)> = self.esters.iter().filter(|e| e.2.is_none()).filter_map(|e| Some((e.0.map_or("", letter), e.1?))).collect();
        held.sort_unstable();
        vec![
            sorted(principal),
            self.classes.iter().flat_map(|x| x.2.clone()).collect(),
            sorted(ops.iter().map(|o| o.1).collect()),
            ops.iter().map(|o| o.1).collect(),
            letters.iter().map(|l| l.1).collect(),
            sorted(groups.iter().map(|g| g.1).collect()),
            groups.iter().map(|g| g.1).collect(),
            sorted(esters.iter().map(|g| g.1).collect()),
            esters.iter().map(|g| g.1).collect(),
            lettered.iter().map(|g| g.2).collect(),
            held.iter().map(|g| g.1).collect(),
        ]
    }

    /// The name.
    fn text(&self) -> String {
        let up = |k: usize| crate::elements::superscript_number(k as u16);
        let mut words: Vec<String> = Vec::new();
        let mut groups: Vec<&String> = self.esters.iter().filter_map(|e| e.2.as_ref()).collect();
        groups.sort_by(|a, b| alpha_cmp(a, b));
        groups.dedup();
        for g in groups {
            let mut at: Vec<(&str, usize)> = self.esters.iter().filter(|e| e.2.as_ref() == Some(g)).map(|e| (e.0.map_or("", letter), e.1.unwrap_or(0))).collect();
            at.sort();
            let word = ester_words(vec![g.clone(); at.len()]).concat();
            if of_carbon(self.kind) {
                words.push(dicarbonic::ester_word(&at, g, word));
                continue;
            }
            if at.iter().all(|a| a.0.is_empty()) {
                words.push(word);
                continue;
            }
            let locants: Vec<String> = at.iter().map(|a| format!("{}{}", a.0, if a.1 == 0 { String::new() } else { up(a.1) })).collect();
            words.push(if at.len() == 1 { after_letter(&locants[0], g) } else { format!("{}-{word}", locants.join(",")) });
        }
        // The hydrogen atoms with a letter of their own, then the others.
        let mut own: Vec<(&str, usize)> = self.esters.iter().filter(|e| e.2.is_none()).map(|e| (e.0.map_or("", letter), e.1.unwrap_or(0))).collect();
        own.sort();
        if !own.is_empty() {
            // ("3-phenyl 1-S-hydrogen 1-thiodicarbonate", P-65.6.3.3.7.2.1.)
            let first = of_carbon(self.kind);
            if first {
                own.sort_by_key(|a| a.1);
            }
            let place = |a: &(&str, usize)| match a.1 {
                0 => a.0.to_string(),
                k if first => format!("{k}-{}", a.0),
                k => format!("{}{}", a.0, up(k)),
            };
            let locants: Vec<String> = own.iter().map(place).collect();
            words.push(format!("{}-{}hydrogen", locants.join(","), MULT[own.len().min(14)]));
        }
        if self.hydrogens > 0 {
            words.push(format!("{}hydrogen", MULT[self.hydrogens.min(14)]));
        }
        // The groups, then what takes the place of oxygen, then the acid.
        let mut prefixes: Vec<(String, String)> = Vec::new();
        for (k, g) in &self.on_centre {
            prefixes.push((k.map_or("1".to_string(), |k| k.to_string()), if of_carbon(self.kind) { dicarbonic::in_marks(g) } else { marked(g) }));
        }
        for (at, g) in &self.on_n {
            let l = match at {
                OnN::Any => "1".to_string(),
                OnN::Letter(p) => format!("N{}", "′".repeat(*p)),
                OnN::Number(p, k) => format!("N{}{}", "′".repeat(*p), up(*k)),
            };
            prefixes.push((l, if of_carbon(self.kind) { dicarbonic::in_marks(g) } else { marked(g) }));
        }
        let bare_locants = self.on_centre.iter().all(|g| g.0.is_none());
        let mut core = assemble_list(&prefixes, bare_locants);
        let mut ops: Vec<(Op, Vec<Option<usize>>)> = Vec::new();
        for &(op, k) in &self.ops {
            match ops.iter_mut().find(|o| o.0 == op) {
                Some(o) => o.1.push(k),
                None => ops.push((op, vec![k])),
            }
        }
        ops.sort_by_key(|o| o.0.word().trim_start_matches('('));
        for (op, mut at) in ops {
            at.sort_unstable();
            let k = at.len();
            let word = if op == Op::Y(SS) && of_carbon(self.kind) && k == 1 { "dithioperoxy".to_string() } else if op == Op::Y(SS) && k > 1 { format!("{}{}", ["", "", "bis", "tris", "tetrakis"][k.min(4)], op.word()) } else { format!("{}{}", MULT[k.min(14)], op.word()) };
            let places: Vec<String> = at.iter().flatten().map(|k| k.to_string()).collect();
            if !places.is_empty() {
                if !core.is_empty() {
                    core.push('-');
                }
                core += &format!("{}-", places.join(","));
            }
            core += &word;
        }
        let kind = &KINDS[self.kind];
        // Dithionic and dithionous acid have names of their own.
        let own = self.hypo && kind.el == 16;
        let stem = |t: &str| if let Some(op) = self.every { dicarbonic::infixed(op, self.n, t) } else if own { t.replace("sulfuric", "dithionic").replace("sulfurous", "dithionous").replace("sulfate", "dithionate").replace("sulfite", "dithionite") } else { format!("{}{}{t}", if self.hypo { "hypo" } else { "" }, MULT[self.n.min(12)]) };
        let acid = self.acid.as_ref().map(|letters| {
            let l: Vec<String> = letters.iter().map(|l| format!("{}{}", letter(l.0), up(l.1))).collect();
            if l.is_empty() { "acid".to_string() } else { format!("{}-acid", l.join(",")) }
        });
        if let Some(acid) = acid {
            core += &format!("{} {acid}", stem(kind.acid));
        } else if self.classes.is_empty() {
            core += &stem(kind.ion);
        } else {
            core += &stem(kind.acid);
            for (r, k, at) in &self.classes {
                let at: Vec<String> = at.iter().map(|k| k.to_string()).collect();
                core += &format!(" {}{}{}{}", at.join(","), if at.is_empty() { "" } else { "-" }, MULT[(*k).min(14)], CLASSES[*r].0);
            }
        }
        if !self.ez.is_empty() {
            core = format!("({})-{core}", self.ez);
        }
        words.push(core);
        words.join(" ")
    }

    /// The same said with less: letters and numbers left out.
    fn with(&self, l: &Less) -> Said {
        let mut s = self.clone();
        for e in &mut s.esters {
            // (A hydrogen atom on sulfur keeps its letter, which is why it is named apart.)
            if !l.letters && e.2.is_some() {
                e.0 = None;
            }
            if !l.numbers {
                e.1 = None;
            }
        }
        if !l.ops {
            s.ops.iter_mut().for_each(|o| o.1 = None);
        }
        if !l.centres {
            s.on_centre.iter_mut().for_each(|g| g.0 = None);
        }
        if !l.classes {
            s.classes.iter_mut().for_each(|c| c.2.clear());
        }
        match l.nitrogens {
            2 => {}
            0 => s.on_n.iter_mut().for_each(|g| g.0 = OnN::Any),
            _ => {
                let mut at: Vec<OnN> = s.on_n.iter().map(|g| g.0).collect();
                at.sort_by_key(|a| if let OnN::Number(p, k) = a { (*k, *p) } else { (0, 0) });
                at.dedup();
                for g in &mut s.on_n {
                    g.0 = OnN::Letter(at.iter().position(|a| *a == g.0).unwrap_or(0));
                }
            }
        }
        s
    }
}

/// What a name says beside its words.
#[derive(Clone, Copy)]
struct Less {
    /// The letters of an ester's groups, and the numbers with them.
    letters: bool,
    numbers: bool,
    /// The numbers of the prefixes that take the place of oxygen, of the groups on centres, and
    /// of class words.
    ops: bool,
    centres: bool,
    classes: bool,
    /// Letters of groups on nitrogen atoms: none, the letter alone, the letter with its number.
    nitrogens: u8,
}

/// The shortest way to say it that says it all.
fn shortest(s: &Said, me: &Chain, numbered: bool) -> Option<Said> {
    if of_carbon(s.kind) {
        return dicarbonic::shortest(s, me);
    }
    // Sulfur and oxygen for the groups to be on, and hydrogen atoms or charges beside them: the
    // letter says which atom the group has ("S-methyl hydrogen thiohypodiphosphonite").
    let mixed = me.free() > 0 && {
        let kinds: BTreeSet<u8> = me.centres.iter().flat_map(|c| c.free.iter().copied().chain(c.ones.iter().filter_map(|o| if let One::Y(e, _) = o { Some(*e) } else { None })).chain(c.twos.iter().filter_map(|t| if let Two::Y(e) = t { Some(*e).filter(|e| *e > 8) } else { None }))).collect();
        kinds.len() > 1 && kinds.iter().any(|&e| e > 8)
    };
    let sulfur_only = me.free() == 0 && me.centres.iter().all(|c| !c.twos.contains(&Two::Y(8)) && c.ones.iter().all(|o| !matches!(o, One::Y(e, _) if *e <= 8)));
    // A group on an atom between centres, which has a number.
    let linked = !s.hypo && s.on_centre.iter().any(|g| g.0.is_some_and(|k| k % 2 == 0));
    let one = |l: &Less| -> Option<Said> {
        if mixed && !l.letters || linked && !(l.centres && l.ops) {
            return None;
        }
        let mut said = s.with(l);
        // (With sulfur in every acid group, and no oxygen atom on a double bond, a hydrogen atom
        // can be nowhere else: "methyl hydrogen dithiohypodiphosphonite".)
        if sulfur_only {
            let own = said.esters.iter().filter(|e| e.2.is_none()).count();
            said.esters.retain(|e| e.2.is_some());
            said.hydrogens += own;
        }
        // ("Methylthio…" would be a group.)
        if !(said.on_centre.is_empty() && said.on_n.is_empty()) && said.ops.iter().any(|o| o.1.is_none() && matches!(o.0, Op::Y(e) if e > 8)) {
            return None;
        }
        let all = fits(&said)?;
        let sole = all.len() == 1 && all[0] == *me;
        // One group on an acid of three or more centres is at its end, if no place is said, as
        // on that of a nucleotide (P-106.2).
        let end = || said.esters.len() == 1 && s.n > 2 && usual(&said, all.clone()).as_ref() == Some(me);
        (sole || end()).then_some(said)
    };
    let all_n = {
        // (Every hydrogen atom of the nitrogen atoms replaced alike.)
        let room: usize = me.nitrogens().iter().map(|n| if matches!(n.2, At::Amide(..)) { 2 } else { 1 }).sum();
        s.classes.iter().any(|c| c.0 == AMIDE) && s.on_centre.is_empty() && s.on_n.len() > 1 && s.on_n.len() == room && s.on_n.iter().all(|g| g.1 == s.on_n[0].1)
    };
    let everywhere = {
        // One kind of atom in every place it can have, and no group that needs a number.
        let places = me.links.len() + me.centres.iter().map(|c| c.twos.len()).sum::<usize>();
        let sulfur = me.centres.iter().map(|c| c.free.len() + c.ones.iter().filter(|o| matches!(o, One::Y(..))).count()).sum::<usize>();
        s.ops.len() > 1 && s.ops.iter().all(|o| o.0 == s.ops[0].0) && (s.ops[0].0 == Op::Imido && s.ops.len() == places || matches!(s.ops[0].0, Op::Y(e) if e > 8) && s.ops.len() == places + sulfur) && (all_n || s.on_n.is_empty()) && s.on_centre.is_empty()
    };
    // (One group in place of one of four hydroxy groups alike.)
    let lone = s.n == 2 && s.ops.len() == 1 && matches!(s.ops[0].0, Op::Class(_)) && s.on_centre.is_empty();
    // (The centres need no numbers where all have the same group, or one of two has one, and
    // nothing else has a number, P-14.3.4.3 and P-14.3.4.5.)
    let alike = s.ops.is_empty() && s.on_n.is_empty() && !linked && (s.on_centre.len() == s.n && s.on_centre.iter().all(|g| g.1 == s.on_centre[0].1) || s.on_centre.len() == 1 && s.n == 2);
    let mut ways: Vec<Less> = Vec::new();
    if s.acid.is_some() || !s.classes.is_empty() {
        // (The numbers of class words stand where there are two of them, and on amides beside
        // hydrazides, P-67.2.3 and P-67.2.4.)
        let plain = s.classes.len() < 2 && !(s.classes.iter().any(|c| c.0 == AMIDE) && s.ops.iter().any(|o| o.0 == Op::Class(HYDRAZIDE)));
        for classes in [!plain, true] {
            for (ops, centres) in [(!(everywhere || lone), !alike), (true, !alike), (true, true)] {
                // ("N-methylamidodiphosphoric acid": no number on the letter either.)
                for nitrogens in [if all_n { 0 } else if ops { 2 } else { 1 }, 2] {
                    ways.push(Less { letters: true, numbers: true, ops, centres, classes, nitrogens });
                }
            }
        }
    } else {
        // (A salt keeps the numbers of its prefixes, an ester has those it needs.)
        let ester = s.esters.iter().any(|e| e.2.is_some());
        let on_sulfur = s.esters.iter().any(|e| e.2.is_some() && e.0.is_some_and(|e| e > 8));
        let two = if on_sulfur { [(true, false, false), (false, false, true)] } else { [(false, false, true), (true, false, false)] };
        for (letters, numbers, ops) in [(false, false, false), two[0], two[1], (true, false, true), (true, true, true)] {
            if !ops && !ester && !(everywhere || lone) {
                continue;
            }
            for centres in [!alike, true] {
                for nitrogens in [1, 2] {
                    ways.push(Less { letters, numbers, ops, centres, classes: true, nitrogens });
                }
            }
        }
    }
    ways.iter().filter(|l| !numbered || l.ops && l.centres && l.classes).find_map(one)
}

/// The acid usually meant where a name leaves its places open: sulfur on the double bonds, one
/// on each centre, =NH and –O–O– between the centres, the one group of an ester at an end.
/// (Where two groups or more go, "diethyl diphosphate", the name does not say.)
fn usual(s: &Said, all: Vec<Chain>) -> Option<Chain> {
    let loose = s.esters.iter().filter(|e| e.1.is_none() && e.2.is_some()).count();
    let open = without_letter(s);
    let score = |c: &Chain| -> Vec<usize> {
        let (mut off, mut thio, mut inner) = (0, 0, 0);
        for (i, x) in c.centres.iter().enumerate() {
            off += x.twos.iter().filter(|t| matches!(t, Two::N(_))).count() + x.free.iter().filter(|&&e| e == OO || e == SS).count();
            let s = x.twos.iter().filter(|t| matches!(t, Two::Y(e) if *e > 8)).count();
            thio += s * s;
            // (A group on a nitrogen atom of carbonic acid's amides is on that of an amino group.)
            if of_carbon(c.kind) {
                off += x.twos.iter().filter(|t| matches!(t, Two::N(Some(_)))).count();
            }
            let g = x.ones.iter().filter(|o| matches!(o, One::Y(_, Some(_)))).count();
            inner += if i > 0 && i + 1 < c.centres.len() && loose == 1 { g } else { 0 };
        }
        if of_carbon(c.kind) && c.centres.iter().flat_map(|x| &x.ones).any(|o| matches!(o, One::N(_))) {
            off += c.links.iter().filter(|l| matches!(l, Link::N(Some(_)))).count();
        }
        let lone = c.links.iter().filter(|l| matches!(l, Link::Y(e) if *e > 8)).count() + c.centres.iter().flat_map(|x| &x.ones).filter(|o| matches!(o, One::Y(e, _) if *e > 8)).count();
        if open { vec![off] } else { vec![off, lone, thio, inner] }
    };
    let best = all.iter().map(score).min()?;
    let mut first = all.into_iter().filter(|c| score(c) == best);
    let one = first.next()?;
    first.next().is_none().then_some(one)
}

/// The name of an acid with several centres, its esters, ions, halides and amides.
pub(crate) fn name(d: &Doc) -> Option<String> {
    if d.atoms.len() > 400 || crate::smallacids::off() || crate::iupac::names_a_unit() || d.atoms.iter().any(|a| a.radical != 0) || d.fragments().len() != 1 {
        return None;
    }
    if d.atoms.iter().any(|a| a.isotope != 0) {
        return labelled_name(d);
    }
    if d.bonds.iter().any(|b| matches!(b.stereo, Stereo::Wedge | Stereo::Hash) && d.atoms[b.a].el != 6 && KINDS.iter().any(|k| k.el == d.atoms[b.a].el)) {
        return configured_name(d);
    }
    named(d, false)
}

/// The name of a compound without nuclides and configurations on the acid's centres. `numbered`:
/// the acid's own prefixes keep their numbers, as something else needs a number (P-14.3.3).
fn named(d: &Doc, numbered: bool) -> Option<String> {
    if let Some(n) = dicarbonic::name(d) {
        return Some(n);
    }
    let found = find(d);
    // The senior acid of several (P-42.4); two alike each give a name.
    let best = found.iter().map(|f| rank(&f.chain)).min()?;
    let mut names: Vec<String> = found.iter().filter(|f| rank(&f.chain) == best).take(4).filter_map(|f| name_as(d, f, numbered)).collect();
    names.sort_by(|a, b| alpha_cmp(a, b));
    names.into_iter().next()
}

/// Where in a name the acid's own words begin: "triphosphate", "diphosphoric acid".
fn own_words(n: &str) -> Option<usize> {
    let words = split_words(n);
    let i = words.iter().rposition(|w| CENTRE_STEMS.iter().any(|s| w.contains(s)))?;
    Some(words[..i].iter().map(|w| w.len() + 1).sum())
}

/// The name where some of the acid's centres have a configuration, which stands before the acid's
/// words with their numbers: "ethyl trihydrogen (1R)-1-thiodiphosphate" (P-91.3).
fn configured_name(d: &Doc) -> Option<String> {
    let found = find(d);
    let f = found.iter().min_by_key(|f| rank(&f.chain))?;
    let ds = crate::cip::descriptors(d);
    let mut own: Vec<(char, usize)> = ds.centres.iter().filter(|x| f.atoms.contains(x.0) && d.atoms[*x.0].el == KINDS[f.chain.kind].el).map(|x| (*x.1, *x.0)).collect();
    own.sort_unstable();
    let mut plain = d.clone();
    plain.bonds.iter_mut().filter(|b| KINDS[f.chain.kind].el == d.atoms[b.a].el && f.atoms.contains(&b.a)).for_each(|b| b.stereo = Stereo::None);
    if own.is_empty() {
        // (A centre with "=O" beside "OH" or "O⁻" has no configuration to name.)
        return named(&plain, false);
    }
    if own.len() > 4 {
        return None;
    }
    let n = named(&plain, true)?;
    let at = own_words(&n)?;
    let (s, c) = (said(&n.to_lowercase())?, read(&n.to_lowercase())?);
    // Which centre has which number: tried with marks on them. The lower numbers come first, and
    // R before S.
    let sign = crate::elements::symbol(KINDS[c.kind].el);
    let mut marked = plain.clone();
    own.iter().enumerate().for_each(|(i, o)| marked.atoms[o.1].isotope = 101 + i as u16);
    let marked = formats::expand_labels(&marked);
    let right = |w: &Vec<usize>| -> bool {
        let marks: Marks = w.iter().enumerate().map(|(i, &k)| (vec![c.number(k)], format!("[!{}{sign}]", 101 + i), 1)).collect();
        with_marks(&s, c.clone(), &marks).and_then(|c| formats::parse_smiles(&c.smiles()).ok()).is_some_and(|b| crate::names::same_labelled(&formats::expand_labels(&b), &marked))
    };
    let mut ways: Vec<Vec<usize>> = vec![Vec::new()];
    for _ in 0..own.len() {
        ways = ways.iter().flat_map(|w| (0..c.centres.len()).filter(|i| !w.contains(i)).map(|i| w.iter().copied().chain([i]).collect::<Vec<_>>()).collect::<Vec<_>>()).collect();
    }
    let mut texts: Vec<(Vec<usize>, Vec<char>)> = ways
        .into_iter()
        .take(400)
        .filter(right)
        .map(|w| {
            let mut x: Vec<(usize, char)> = w.into_iter().zip(&own).map(|(i, o)| (c.number(i), o.0)).collect();
            x.sort_unstable();
            x.into_iter().unzip()
        })
        .collect();
    texts.sort();
    texts.dedup();
    texts.into_iter().take(60).find_map(|(numbers, letters)| {
        let items: Vec<String> = numbers.iter().zip(&letters).map(|(k, c)| format!("{k}{c}")).collect();
        checked(d, format!("{}({})-{}", &n[..at], items.join(","), &n[at..]))
    })
}

/// The name where some of the acid's centres are labelled: "ethyl trihydrogen (3-³²P)diphosphate"
/// (P-82.2.1, P-82.2.2). The numbers are those that give the compound back.
fn labelled_name(d: &Doc) -> Option<String> {
    let mut bare = d.clone();
    bare.atoms.iter_mut().for_each(|a| a.isotope = 0);
    let found = find(&bare);
    let f = found.iter().min_by_key(|f| rank(&f.chain))?;
    let el = KINDS[f.chain.kind].el;
    let mut own: Vec<(u16, usize)> = (0..d.atoms.len()).filter(|&i| d.atoms[i].isotope != 0 && d.atoms[i].el == el && found.iter().any(|g| g.atoms.contains(&i))).map(|i| (d.atoms[i].isotope, i)).collect();
    own.sort_unstable();
    let k = own.len();
    if k == 0 {
        // Of the sulfur atoms in place of its oxygen atoms: "S¹-ethyl trihydrogen 1-(³⁵S)thio-
        // diphosphate".
        let labelled: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].isotope != 0).collect();
        let (e, mass) = labelled.first().map(|&i| (d.atoms[i].el, d.atoms[i].isotope))?;
        let ours = |&i: &usize| (d.atoms[i].el, d.atoms[i].isotope) == (e, mass) && found.iter().any(|g| d.neighbors(i).iter().any(|x| g.atoms.contains(x) && d.atoms[*x].el == el));
        if !matches!(e, 16 | 34 | 52) || !labelled.iter().all(ours) {
            return None;
        }
        let marked = d.bonds.iter().any(|b| matches!(b.stereo, Stereo::Wedge | Stereo::Hash) && d.atoms[b.a].el == el);
        let n = if marked { configured_name(&bare)? } else { named(&bare, false)? };
        let front = format!("({}{}{}){n}", crate::elements::superscript_number(mass), crate::elements::symbol(e), low_number(labelled.len()));
        return Some(label_on_acid(d, front.clone())).filter(|x| *x != front);
    }
    // The name without these labels: other nuclides and the configurations are in it.
    let mut plain = d.clone();
    own.iter().for_each(|&(_, i)| plain.atoms[i].isotope = 0);
    let n = if plain.atoms.iter().any(|a| a.isotope != 0) {
        crate::iupac::structure_to_name(&plain)?
    } else if plain.bonds.iter().any(|b| matches!(b.stereo, Stereo::Wedge | Stereo::Hash) && d.atoms[b.a].el == el) {
        configured_name(&plain)?
    } else {
        named(&plain, found.iter().all(|f| f.chain.centres.len() != k))?
    };
    // (The label stands before the acid's own words, "triphosphate", "diphosphoric acid", after
    // their stereodescriptors: "(1R)-(3-³²P)-1-thiodiphosphate".)
    let mut at = own_words(&n)?;
    while let Some(e) = n[at..].strip_prefix('(').and_then(|r| r.find(")-")) {
        at += e + 3;
    }
    let c = read(&format!("{}{}", &n[..own_words(&n)?], &n[at..]).to_lowercase()).or_else(|| read(&n[at..].to_lowercase()))?;
    let all = c.centres.len();
    if k > all || all > 12 {
        return None;
    }
    // Each nuclide with how many atoms have it.
    let mut kinds: Vec<(u16, usize)> = Vec::new();
    for &(mass, _) in &own {
        match kinds.last_mut().filter(|x| x.0 == mass) {
            Some(x) => x.1 += 1,
            None => kinds.push((mass, 1)),
        }
    }
    let sign = |mass: u16, count: usize| -> String {
        format!("{}{}{}", crate::elements::superscript_number(mass), crate::elements::symbol(el), low_number(count))
    };
    let hyphen = if n[at..].starts_with(|c: char| c.is_ascii_digit()) { "-" } else { "" };
    let whole = formats::expand_labels(d);
    let right = |cand: &String| crate::iupac::p8_back(cand).is_some_and(|b| crate::names::same_labelled(&b, &whole));
    if let ([(mass, count)], true) = (&kinds[..], k == all) {
        return Some(format!("{}({}){hyphen}{}", &n[..at], sign(*mass, *count), &n[at..])).filter(right);
    }
    // The sets of that many centres, the lower numbers first, and of those the lower ones for the
    // heavier nuclide.
    let mut ways: Vec<Vec<Vec<usize>>> = vec![Vec::new()];
    for &(_, count) in &kinds {
        let sets: Vec<Vec<usize>> = (0u32..1 << all).filter(|m| m.count_ones() as usize == count).map(|m| (0..all).filter(|&i| m >> i & 1 == 1).collect()).collect();
        ways = ways.iter().flat_map(|w| sets.iter().filter(|s| !s.iter().any(|i| w.iter().any(|x| x.contains(i)))).map(|s| w.iter().cloned().chain([s.clone()]).collect::<Vec<_>>()).collect::<Vec<_>>()).collect();
    }
    ways.sort_by_cached_key(|w| {
        let mut every: Vec<usize> = w.iter().flatten().copied().collect();
        every.sort_unstable();
        (every, w.iter().rev().cloned().collect::<Vec<_>>())
    });
    ways.into_iter()
        .take(120)
        .map(|w| {
            let items: Vec<String> = w.iter().zip(&kinds).map(|(s, (mass, count))| format!("{}-{}", s.iter().map(|&i| c.number(i).to_string()).collect::<Vec<_>>().join(","), sign(*mass, *count))).collect();
            format!("{}({}){hyphen}{}", &n[..at], items.join(","), &n[at..])
        })
        .find(right)
}

/// How many atoms have a nuclide, "₂"; nothing for one.
fn low_number(count: usize) -> String {
    if count < 2 {
        return String::new();
    }
    count.to_string().chars().filter_map(|c| c.to_digit(10)).filter_map(|v| char::from_u32(0x2080 + v)).collect()
}

/// A nuclide that stands before the whole name of an ester or an ion but is one of the acid's
/// atoms, before the acid's own words: "O,O-diethyl hydrogen (³⁵S)phosphorothioate",
/// "O-ethyl hydrogen methyl(³⁵S)phosphonothioate", "… 1-(³⁵S)thiotriphosphate" (P-82.2.1).
pub(crate) fn label_on_acid(d: &Doc, n: String) -> String {
    let front = || -> Option<String> {
        let end = n.strip_prefix('(')?.find(')')? + 2;
        let (label, rest) = (&n[..end], n[end..].trim_start_matches('-'));
        // (Of sulfur, selenium or tellurium alone, with no number of its own.)
        if !["S", "Se", "Te"].iter().any(|e| label.trim_start_matches(|c| "(⁰¹²³⁴⁵⁶⁷⁸⁹".contains(c)).trim_end_matches(|c| ")₂₃₄".contains(c)) == *e) || !rest.contains(' ') || rest.contains("anhydride") {
            return None;
        }
        let word = own_words(rest)?;
        let stem = CENTRE_STEMS.iter().filter_map(|s| rest[word..].rfind(s)).max()? + word;
        const INSTEAD: [&str; 7] = ["thio", "seleno", "telluro", "dithio", "diseleno", "trithio", "tetrathio"];
        let infix = INSTEAD.iter().filter_map(|w| rest[word..].find(&format!("-{w}")).map(|k| k + 1).or(rest[word..].starts_with(w).then_some(0))).min().map(|k| k + word);
        let whole = formats::expand_labels(d);
        // ("di(³⁵S)phosphate" would be a label of the acid's centres.)
        let several = MULT.iter().skip(2).any(|m| rest[..stem].ends_with(m));
        [infix, Some(stem).filter(|_| !several), Some(word)].into_iter().flatten().map(|at| format!("{}{label}{}{}", &rest[..at], if rest[at..].starts_with(|c: char| c.is_ascii_digit()) { "-" } else { "" }, &rest[at..])).find(|cand| {
            crate::iupac::p8_back(cand).is_some_and(|b| crate::names::same_labelled(&b, &whole))
        })
    };
    if crate::smallacids::off() { n } else { front().unwrap_or(n) }
}

/// The stems of these acids' words.
const CENTRE_STEMS: [&str; 9] = ["phosph", "ars", "stib", "bor", "silic", "sulf", "thion", "selen", "tellur"];

/// The place of an acid among the others (P-42.3, P-42.4): those with a hydrogen atom or a carbon
/// group on the centre first, then by the element, the number of centres, the acids joined by
/// oxygen before those joined directly, the number of acid groups and of oxygen atoms.
fn rank(c: &Chain) -> (bool, usize, usize, bool, usize, usize) {
    let k = &KINDS[c.kind];
    let element = [15u8, 33, 51, 14, 5, 16, 34, 52].iter().position(|e| *e == k.el).unwrap_or(9);
    (!k.carbon, element, usize::MAX - c.centres.len(), c.hypo, usize::MAX - k.own, usize::MAX - k.twos)
}

/// The name of the compound as the acid of one row, or its ester or the like.
fn name_as(d: &Doc, f: &Found, numbered: bool) -> Option<String> {
    let class = class_of(&f.chain)?;
    // RO–SO–O–SO–OR has another name (P-67.3.2): one of the class of ketones.
    if KINDS[f.chain.kind].acid == "sulfurous" && !f.chain.hypo {
        if f.chain.hydrogens < f.chain.free() || !f.bonds.iter().all(|&b| junior_to_ketone(d, b)) {
            return None;
        }
        return checked(d, crate::iupac::sulfurous_row_name(d)?);
    }
    // (The halides and amides of boric and silicic acid have names of hydrides, P-67.1.2.6.2.)
    if matches!(KINDS[f.chain.kind].el, 5 | 14) && f.chain.centres.iter().flat_map(|c| &c.ones).any(|o| !matches!(o, One::Y(..))) {
        return None;
    }
    let ion = f.chain.hydrogens < f.chain.free();
    let mut names: Vec<String> = Vec::new();
    for &bond in &f.bonds {
        names.push(if of_carbon(f.chain.kind) { dicarbonic::group(d, f, bond, class, ion)? } else { group(d, f, bond, class, ion)? });
    }
    let c = with_names(&f.chain, &names);
    let a = c.settled();
    let b = a.mirror();
    let (sa, sb) = (say(&a, class), say(&b, class));
    let (ka, kb) = (sa.key(&a), sb.key(&b));
    if of_carbon(f.chain.kind) {
        let n = f.row.len();
        // (Of two ways to number it alike, the one with the lower numbers for its descriptors.)
        let (ea, eb) = (dicarbonic::descriptors(d, f, &|i| 2 * i + 1), dicarbonic::descriptors(d, f, &|i| 2 * (n - 1 - i) + 1));
        let turned = (&kb, &eb) < (&ka, &ea);
        let mut s = shortest(if turned { &sb } else { &sa }, &a.canonical(), numbered)?;
        s.ez = if turned { eb } else { ea };
        return checked(d, s.text());
    }
    let s = if kb < ka { sb } else { sa };
    checked(d, shortest(&s, &a.canonical(), numbered)?.text())
}

/// The chain with the names of its groups in place of their marks.
fn with_names(c: &Chain, names: &[String]) -> Chain {
    let known = |g: &String| -> String { g.strip_prefix('@').and_then(|k| k.parse::<usize>().ok()).and_then(|k| names.get(k)).unwrap_or(g).clone() };
    let mut c = c.clone();
    for x in &mut c.centres {
        x.carbon = x.carbon.as_ref().map(known);
        for t in &mut x.twos {
            if let Two::N(g) = t {
                *g = g.as_ref().map(known);
            }
        }
        for o in &mut x.ones {
            match o {
                One::N(gs) => gs.iter_mut().for_each(|g| *g = known(g)),
                One::Y(_, g) => *g = g.as_ref().map(known),
                One::Class(_) => {}
            }
        }
    }
    for l in &mut c.links {
        if let Link::N(g) = l {
            *g = g.as_ref().map(known);
        }
    }
    c
}

/// Whether nothing in the group on one bond of the acid is senior to a ketone: tried with
/// –CH2–CO–CH3 on it.
fn junior_to_ketone(d: &Doc, (from, to, _): Bond) -> bool {
    let named = || -> Option<String> {
        let (_, side) = sides_of(d, from, to)?;
        let mut kept = side.clone();
        kept.push(from);
        kept.sort_unstable();
        let mut g = d.extract(&Selection { atoms: kept.iter().copied().collect(), ..Default::default() });
        let at = kept.iter().position(|&i| i == from)?;
        g.atoms[at].el = 6;
        g.atoms[at].charge = 0;
        g.atoms[at].hydrogens = None;
        let pos = g.atoms[at].pos;
        let mut last = at;
        for (k, el, order) in [(1.0, 6, 1), (2.0, 8, 2)] {
            let a = g.add_atom(pos + egui::vec2(k * crate::doc::BOND_LEN, (k - 1.0) * crate::doc::BOND_LEN), el);
            g.add_bond(last, a, order, Stereo::None)?;
            if el == 6 {
                last = a;
            }
        }
        let a = g.add_atom(pos + egui::vec2(2.0 * crate::doc::BOND_LEN, 2.0 * crate::doc::BOND_LEN), 6);
        g.add_bond(last, a, 1, Stereo::None)?;
        name_part(d, &g, &kept)
    };
    named().is_some_and(|n| n.ends_with("one") && !n.contains(' '))
}

/// The groups of other noncarbon acids in a part of the structure, by the bond of each from the
/// part's oxygen atom (or its like) to the acid's centre: those that end the part, not the acid
/// that `from` belongs to.
fn smaller_acids(d: &Doc, side: &[usize], from: usize) -> Vec<(usize, usize)> {
    let mut out: Vec<(usize, usize, Vec<usize>)> = Vec::new();
    for &o in side.iter().filter(|&&o| matches!(d.atoms[o].el, 8 | 16 | 34 | 52)) {
        let [a, b] = d.neighbors(o)[..] else { continue };
        for (p, r) in [(a, b), (b, a)] {
            if d.atoms[r].el != 6 || !side.contains(&p) || !crate::polyesters::acid_centre(d, p) || order(d, o, p) != 1 || d.neighbors(p).iter().any(|&c| d.atoms[c].el == 6) || matches!(d.atoms[p].el, 5 | 15 | 33 | 51) && d.implicit_h(p) > 0 {
                continue;
            }
            if let Some((beyond, _)) = sides_of(d, p, o).filter(|s| !s.0.contains(&from)) {
                out.push((o, p, beyond));
            }
        }
    }
    let inner: Vec<bool> = out.iter().map(|a| out.iter().any(|b| b.0 != a.0 && b.2.contains(&a.0))).collect();
    out.into_iter().zip(inner).filter(|x| !x.1).map(|x| (x.0 .0, x.0 .1)).collect()
}

/// The name of the group on one bond of the acid. The compound is named as the acid only where
/// nothing in the group is senior to it: tried with phosphoric acid in its place, or with its
/// chloride or amide.
fn group(d: &Doc, f: &Found, (from, to, on): Bond, class: Class, ion: bool) -> Option<String> {
    let (_, side) = sides_of(d, from, to)?;
    if side.iter().any(|i| f.atoms.contains(i)) {
        return None;
    }
    // The groups of smaller acids in it, "(phosphonooxy)": the tests are made with methoxy groups
    // in their places, and on what these acids have besides.
    let small = smaller_acids(d, &side, from);
    for &(o, p) in &small {
        let (beyond, _) = sides_of(d, p, o)?;
        for y in beyond.iter().copied().filter(|&y| crate::polyesters::acid_centre(d, y)) {
            for a in d.neighbors(y).into_iter().filter(|&a| a != o && beyond.contains(&a) && d.atoms[a].el != 6) {
                for r in d.neighbors(a).into_iter().filter(|&r| r != y && d.atoms[r].el == 6 && order(d, a, r) == 1) {
                    let plain = Found { chain: f.chain.clone(), bonds: Vec::new(), atoms: vec![a], row: Vec::new() };
                    group(d, &plain, (a, r, On::Acid), Class::Acid, false)?;
                }
            }
            for r in d.neighbors(y).into_iter().filter(|&r| beyond.contains(&r) && d.atoms[r].el == 6) {
                let plain = Found { chain: f.chain.clone(), bonds: Vec::new(), atoms: vec![y], row: Vec::new() };
                group(d, &plain, (y, r, On::Centre), Class::Acid, false)?;
            }
        }
    }
    let gone: Vec<usize> = small.iter().filter_map(|&(o, p)| Some(sides_of(d, p, o)?.0)).flatten().collect();
    let on_centre = on == On::Centre;
    let on_n = on == On::Nitrogen;
    let mut kept: Vec<usize> = side.iter().copied().filter(|i| !gone.contains(i)).collect();
    kept.push(from);
    kept.sort_unstable();
    let mut g = d.extract(&Selection { atoms: kept.iter().copied().collect(), ..Default::default() });
    for &(o, p) in &small {
        let c = g.add_atom(d.atoms[p].pos, 6);
        g.add_bond(kept.iter().position(|&i| i == o)?, c, 1, Stereo::None)?;
    }
    let at = kept.iter().position(|&i| i == from)?;
    let pos = g.atoms[at].pos;
    let place = |k: f32| pos + egui::vec2(k * crate::doc::BOND_LEN, (k - 1.0) * crate::doc::BOND_LEN);
    g.atoms[at].charge = 0;
    g.atoms[at].hydrogens = None;
    let put = |g: &mut Doc, on: usize, el: u8, k: u8, step: f32| -> Option<usize> {
        let a = g.add_atom(place(step), el);
        g.add_bond(on, a, k, Stereo::None)?;
        Some(a)
    };
    // The phosphorus atom with its double bond and two more groups alike.
    let ends = match class {
        Class::Acid => 8,
        Class::Row(AMIDE | HYDRAZIDE) => 7,
        _ => 17,
    };
    let p = if on_centre {
        g.atoms[at].el = 15;
        at
    } else {
        g.atoms[at].el = if on_n && class != Class::Acid { 7 } else { 8 };
        put(&mut g, at, 15, 1, 1.0)?
    };
    put(&mut g, p, 8, 2, 2.0)?;
    let last = put(&mut g, p, ends, 1, 3.0)?;
    put(&mut g, p, ends, 1, 4.0)?;
    if class == Class::Acid && ion {
        g.atoms[last].charge = -1;
    }
    // (Of an ion the acid with the charge is the parent, whatever other acid the group has:
    // "sodium 2-phosphonoethyl dihydrogen diphosphate".)
    let name = || crate::iupac::name_part_with_nuclides(d, &g, &kept);
    let beside = ion && class == Class::Acid && side.iter().any(|&i| matches!(d.atoms[i].el, 5 | 15 | 33 | 51) && crate::polyesters::acid_centre(d, i));
    let n = if beside { crate::iupac::named_from_centre(&g, p, name) } else { name() }?;
    let g = match (class, on_centre) {
        (Class::Acid, false) if ion => n.strip_suffix(" hydrogen phosphate")?.to_string(),
        (Class::Acid, false) => n.strip_suffix(" dihydrogen phosphate")?.to_string(),
        (Class::Acid, true) if ion => n.strip_prefix("hydrogen ")?.strip_suffix("phosphonate")?.to_string(),
        (Class::Acid, true) => n.strip_suffix("phosphonic acid")?.to_string(),
        (Class::Row(AMIDE | HYDRAZIDE), false) => n.strip_suffix("phosphoric triamide")?.strip_prefix("N-")?.to_string(),
        (Class::Row(AMIDE | HYDRAZIDE), true) => n.strip_suffix("phosphonic diamide").map(|n| n.strip_prefix("P-").unwrap_or(n))?.to_string(),
        (_, false) => n.strip_suffix("phosphoramidic dichloride")?.strip_prefix("N-")?.to_string(),
        (_, true) => n.strip_suffix("phosphonic dichloride")?.to_string(),
    };
    let g = bare(&g).to_string();
    if g.is_empty() || g.contains(' ') || !g.ends_with("yl") {
        return None;
    }
    if !small.is_empty() {
        // (By its ester of acetic acid, which is senior to those of all these acids.)
        let mut g = d.extract(&Selection { atoms: side.iter().copied().collect(), ..Default::default() });
        let pos = d.atoms[from].pos;
        let on = side.iter().position(|&i| i == to)?;
        let mut last = on;
        for (k, el, order) in [(0.0, 8, 1), (1.0, 6, 1), (2.0, 8, 2), (3.0, 6, 1)] {
            let a = g.add_atom(pos + egui::vec2(k * crate::doc::BOND_LEN, (k * 0.5) * crate::doc::BOND_LEN), el);
            g.add_bond(last, a, order, Stereo::None)?;
            if k < 2.0 {
                last = a;
            }
        }
        // (With charges of its own, "2-(phosphonatooxy)ethyl", by an ion that is senior to all of
        // these: "{[2-(phosphonatooxy)ethyl]sulfanyl}acetate".)
        if ion && side.iter().any(|&i| d.atoms[i].charge < 0) {
            let mut g = d.extract(&Selection { atoms: side.iter().copied().collect(), ..Default::default() });
            let place = |k: f32| pos + egui::vec2(k * crate::doc::BOND_LEN, (k * 0.5) * crate::doc::BOND_LEN);
            let [s, c, a, o, e] = [(0.0, 16u8), (1.0, 6), (2.0, 6), (3.0, 8), (4.0, 8)].map(|(k, el)| g.add_atom(place(k), el));
            for (a, b, k) in [(on, s, 1), (s, c, 1), (c, a, 1), (a, o, 2), (a, e, 1)] {
                g.add_bond(a, b, k, Stereo::None)?;
            }
            g.atoms[e].charge = -1;
            let n = crate::iupac::name_part_with_nuclides(d, &g, &side)?;
            let n = bare(n.strip_suffix("acetate")?).strip_suffix("sulfanyl")?;
            return Some(bare(n).to_string()).filter(|n| !n.contains(' ') && n.ends_with("yl"));
        }
        let n = crate::iupac::name_part_with_nuclides(d, &g, &side)?;
        return n.strip_suffix(" acetate").map(|n| bare(n).to_string()).filter(|n| !n.contains(' ') && n.ends_with("yl"));
    }
    // (On a nitrogen atom a group can have another name: "cyano".)
    if on_n { on_nitrogen(d, from, to).map(|n| bare(&n).to_string()) } else { Some(g) }
}

/// The structure with the charges of its acids with several centres where a name puts them, as
/// "hydrogen diphosphate" does not say which oxygen atom has the hydrogen: one on each centre
/// first, on those with fewer acid groups before the others. None where there is no choice.
pub(crate) fn settled(d: &Doc) -> Option<Doc> {
    if !d.atoms.iter().any(|a| a.charge == -1) {
        return None;
    }
    let mut out = d.clone();
    let mut any = false;
    for f in find(d) {
        if f.chain.hydrogens == 0 || f.chain.hydrogens == f.chain.free() {
            continue;
        }
        // (P(=O)–S⁻ and P(=S)–O⁻ are one ion.)
        for &c in f.atoms.iter().filter(|&&c| d.atoms[c].el == KINDS[f.chain.kind].el && d.neighbors(c).len() > 2) {
            let one = d.neighbors(c).into_iter().find(|&y| d.atoms[y].el > 8 && d.atoms[y].charge == -1 && d.neighbors(y).len() == 1);
            let two = d.neighbors(c).into_iter().find(|&y| d.atoms[y].el == 8 && order(d, c, y) == 2);
            if let (Some(s), Some(o)) = (one, two) {
                let (Some(ks), Some(ko)) = (d.find_bond(c, s), d.find_bond(c, o)) else { continue };
                out.bonds[ks].order = 2;
                out.bonds[ko].order = 1;
                out.atoms[s].charge = 0;
                out.atoms[o].charge = -1;
                out.atoms[o].hydrogens = None;
                any = true;
            }
        }
        let d = &out.clone();
        // The oxygen atoms with nothing on them, each with its centre.
        let centres: Vec<usize> = f.atoms.iter().copied().filter(|&c| d.atoms[c].el == KINDS[f.chain.kind].el && d.atoms[c].charge == 0 && d.neighbors(c).len() > 2).collect();
        let places: Vec<(usize, usize)> = centres.iter().flat_map(|&c| d.neighbors(c).into_iter().filter(|&o| d.atoms[o].el == 8 && order(d, c, o) == 1 && d.neighbors(o).len() == 1).map(|o| (c, o)).collect::<Vec<_>>()).collect();
        let charges = places.iter().filter(|p| d.atoms[p.1].charge == -1).count();
        if charges == 0 || charges == places.len() {
            continue;
        }
        for &(_, o) in &places {
            out.atoms[o].charge = 0;
            out.atoms[o].hydrogens = None;
        }
        for _ in 0..charges {
            let like = kinds_of_atoms(&out);
            let on = |c: usize, q: i8| places.iter().filter(|p| p.0 == c && out.atoms[p.1].charge == q).count();
            let next = places.iter().filter(|p| out.atoms[p.1].charge == 0).min_by_key(|p| (on(p.0, -1), on(p.0, 0) + on(p.0, -1), like[p.1]))?.1;
            out.atoms[next].charge = -1;
        }
        any = true;
    }
    any.then_some(out)
}

/// A number for each atom that is the same for atoms alike in a structure and in every drawing of it.
pub(crate) fn kinds_of_atoms(d: &Doc) -> Vec<u64> {
    use std::hash::{Hash, Hasher};
    let hash = |x: &dyn Fn(&mut std::collections::hash_map::DefaultHasher)| {
        let mut h = std::collections::hash_map::DefaultHasher::new();
        x(&mut h);
        h.finish()
    };
    let adj = d.adjacency();
    let mut now: Vec<u64> = (0..d.atoms.len()).map(|i| hash(&|h| (d.atoms[i].el, d.atoms[i].isotope, d.atoms[i].charge, adj[i].len()).hash(h))).collect();
    for _ in 0..d.atoms.len().min(24) {
        now = (0..d.atoms.len())
            .map(|i| {
                let mut around: Vec<u64> = adj[i].iter().map(|x| now[x.0]).collect();
                around.sort_unstable();
                hash(&|h| (now[i], &around).hash(h))
            })
            .collect();
    }
    now
}

// ---------------------------------------------------------------- name to structure

/// A place as a name gives it.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Place {
    None,
    /// "O³": the number in the chain. "P2": the number of the phosphorus atom.
    Number(usize),
    Ordinal(usize),
    /// "O′": the primes tell the centres apart.
    Primes(usize),
}

/// The structure of an acid with several centres, its esters, ions, halides and amides.
/// (Not "disulfurous acid", its ions, halides and amides, the names of HO–SO–SO₂–OH and its kin:
/// P-67.3.2.)
pub(crate) fn structure(plain: &str) -> Option<Doc> {
    if matches!(plain, "disulfite" | "hydrogen disulfite") || plain.starts_with("disulfurous ") {
        return None;
    }
    if let Some(d) = dicarbonic::older(plain).or_else(|| dicarbonic::multiplied(plain)) {
        return Some(d);
    }
    if let Some(c) = read(plain) {
        return formats::parse_smiles(&c.smiles()).ok();
    }
    // (With the letters of its places as they are written, "N¹,N¹-dimethyl…".)
    let small = dicarbonic::small_letters(plain)?;
    structure(&small)
}

/// Whether an atom is the carbon atom of carbonic acid or of a derivative of it that can be a part
/// of dicarbonic acid.
pub(crate) fn carbonic_centre(d: &Doc, c: usize) -> bool {
    dicarbonic::centre(d, c)
}

/// Whether the preferred name of a compound is one of a carbamic acid, not of dicarbonic acid.
pub(crate) fn is_allophanic(d: &Doc) -> bool {
    dicarbonic::is_allophanic(d)
}

/// Whether a name has groups on the centres of such an acid or something in place of its oxygen
/// atoms, with their numbers, so that no group of it is without a place.
pub(crate) fn numbered(name: &str) -> bool {
    let low = name.to_lowercase();
    said(&low).is_some_and(|s| s.on_centre.iter().any(|g| g.0.is_some()) || s.ops.iter().any(|o| o.1.is_some())) && read(&low).is_some()
}

/// The acid a name stands for.
fn read(plain: &str) -> Option<Chain> {
    let (bare, marks) = marks_apart(plain)?;
    let s = said(&bare)?;
    let all = fits(&s)?;
    let c = if all.len() == 1 { all.into_iter().next() } else { usual(&s, all) }?;
    if marks.is_empty() { Some(c) } else { with_marks(&s, c, &marks) }
}

/// What a name says of the centres: their numbers (none: all of them, or any one of like centres),
/// what stands beside the atom in SMILES, and how many atoms have it (0: a stereodescriptor).
type Marks = Vec<(Vec<usize>, String, usize)>;

/// A name without the nuclides and the stereodescriptors of the acid's centres, which stand before
/// the acid's word, and those: "ethyl trihydrogen (3-³²p)diphosphate". (The descriptors come as
/// characters that stand for them.)
fn marks_apart(plain: &str) -> Option<(String, Marks)> {
    let marked = |t: &str| t.starts_with(crate::iupac::is_nuc_char) || label(t).is_some();
    let mut from = 0;
    let mut at = marked(plain).then_some(0);
    for w in split_words(plain) {
        let i = from + plain[from..].find(w)?;
        from = i + w.len();
        if marked(w) && CENTRE_STEMS.iter().any(|s| w.contains(s)) {
            at = Some(i);
        }
    }
    let Some(at) = at else { return Some((plain.to_string(), Vec::new())) };
    let mut out: Marks = Vec::new();
    let mut rest = &plain[at..];
    loop {
        if let Some(c) = rest.chars().next().filter(|&c| crate::iupac::is_nuc_char(c)) {
            for (locs, text, el, count) in crate::iupac::marks_of_char(c)? {
                if el != 0 && (el == 6 || !KINDS.iter().any(|k| k.el == el)) {
                    return None;
                }
                out.push((locs.iter().map(|l| l.parse().ok()).collect::<Option<_>>()?, text, if el == 0 { 0 } else { count.max(1) }));
            }
            rest = &rest[c.len_utf8()..];
        } else if let Some((numbers, text, count, after)) = label(rest) {
            out.push((numbers, text, count));
            rest = after;
        } else {
            break;
        }
        rest = rest.strip_prefix('-').unwrap_or(rest);
    }
    Some((format!("{}{rest}", &plain[..at]), out))
}

/// A nuclide of an acid's centres at the start of a text, "(1,5-³²p₂)": their numbers, the nuclide
/// as SMILES, how many there are, and what follows.
fn label(t: &str) -> Option<(Vec<usize>, String, usize, &str)> {
    let (inner, after) = t.strip_prefix('(')?.split_once(')')?;
    let (numbers, nuclide) = inner.rsplit_once('-').unwrap_or(("", inner));
    let (mass, symbol) = {
        let digits = nuclide.char_indices().find(|c| !("⁰¹²³⁴⁵⁶⁷⁸⁹".contains(c.1) || c.1.is_ascii_digit()))?.0;
        (number(&nuclide[..digits]).map(|x| x.0).filter(|_| nuclide[..digits].chars().count() <= 2).or_else(|| nuclide[..digits].chars().map(|c| c.to_digit(10).or_else(|| "⁰¹²³⁴⁵⁶⁷⁸⁹".chars().position(|u| u == c).map(|k| k as u32))).try_fold(0usize, |n, v| Some(n * 10 + v? as usize)))?, &nuclide[digits..])
    };
    let low = symbol.trim_end_matches(|c: char| "₀₁₂₃₄₅₆₇₈₉".contains(c));
    let count = symbol[low.len()..].chars().filter_map(|c| "₀₁₂₃₄₅₆₇₈₉".chars().position(|u| u == c)).fold(0, |n, v| n * 10 + v);
    let sign = KINDS.iter().filter(|k| k.el != 6).map(|k| crate::elements::symbol(k.el)).find(|s| s.eq_ignore_ascii_case(low))?;
    if mass == 0 || mass > 300 {
        return None;
    }
    let numbers: Vec<usize> = if numbers.is_empty() { Vec::new() } else { numbers.split(',').map(|x| x.parse().ok()).collect::<Option<_>>()? };
    let count = if count == 0 { numbers.len().max(1) } else { count };
    (numbers.is_empty() || numbers.len() == count).then(|| (numbers, format!("[!{mass}{sign}]"), count, after))
}

/// The acid with what a name says of its centres, which go by their numbers in the name.
fn with_marks(s: &Said, c: Chain, marks: &Marks) -> Option<Chain> {
    let a = c.settled();
    let b = a.mirror();
    let put = |c: &Chain| -> Option<Chain> {
        let mut new = c.clone();
        for (at, text, count) in marks {
            let places: Vec<usize> = if !at.is_empty() {
                at.iter().map(|&k| c.centre_at(k)).collect::<Option<_>>()?
            } else if *count == 0 || *count == c.centres.len() {
                (0..c.centres.len()).collect()
            } else if *count == 1 && c.centres.len() == 2 && a == b {
                vec![0]
            } else {
                return None;
            };
            places.into_iter().for_each(|i| new.centres[i].beside.push(text.clone()));
        }
        Some(new)
    };
    // Of the two ways to number the acid the one that fits the name; if both do, the lower
    // numbers are those of its groups.
    let class = class_of(&a)?;
    // (The groups are SMILES here: their order in the name is that of the alphabet.)
    let key = |c: &Chain| -> Vec<Vec<usize>> {
        let said = say(c, class);
        let mut k = said.key(c);
        let groups: Vec<&String> = s.on_centre.iter().map(|g| &g.1).chain(s.on_n.iter().map(|g| &g.1)).collect();
        let esters: Vec<&String> = s.esters.iter().filter_map(|e| e.2.as_ref()).collect();
        let nth = |g: &String, list: &[&String]| list.iter().position(|x| *x == g).unwrap_or(list.len());
        let in_order = |mut v: Vec<(usize, usize)>| -> Vec<usize> {
            v.sort_unstable();
            v.into_iter().map(|x| x.1).collect()
        };
        let on_centre = said.on_centre.iter().filter_map(|g| Some((nth(&g.1, &groups), 10_000 + 10 * g.0?)));
        let on_n = said.on_n.iter().filter_map(|g| if let OnN::Number(p, k) = g.0 { Some((nth(&g.1, &groups), 10 * k + p)) } else { None });
        k[6] = in_order(on_centre.chain(on_n).collect());
        k[8] = in_order(said.esters.iter().filter_map(|e| Some((nth(e.2.as_ref()?, &esters), e.1?))).collect());
        k
    };
    let ways = if key(&b) < key(&a) { [b.clone(), a.clone()] } else { [a.clone(), b.clone()] };
    let all = fits_from(s, put(&Chain::plain(s.kind, s.hypo, s.n)?)?)?;
    ways.iter().filter_map(put).find(|c| all.contains(&c.clone().canonical()))
}

/// Whether an anion's name is that of a borate or silicate of several centres, which are minerals'
/// and have other structures than these acids: "tetraborate", "disilicate".
pub(crate) fn mineral(name: &str) -> bool {
    name.strip_suffix("borate").or_else(|| name.strip_suffix("silicate")).is_some_and(|m| MULT.iter().skip(2).any(|x| *x == m))
}

/// The acid of an ion's name with the hydrogen atoms it says ("hydrogen diphosphate"): the acid,
/// the atoms that lose a hydrogen atom in the order in which they do, and how many keep theirs.
pub(crate) fn acid_of_ion(text: &str) -> Option<(Doc, Vec<usize>, usize)> {
    if matches!(text, "disulfite" | "hydrogen disulfite") {
        return None;
    }
    let c = read(&text.to_lowercase())?;
    if c.free() <= c.hydrogens {
        return None;
    }
    let mut d = formats::parse_smiles(&c.written(true)).ok()?;
    let mut sites: Vec<(u16, usize)> = d.atoms.iter().enumerate().filter(|a| a.1.isotope > 200).map(|a| (a.1.isotope, a.0)).collect();
    sites.sort_unstable();
    for &(_, i) in &sites {
        d.atoms[i].isotope = 0;
        d.atoms[i].hydrogens = None;
    }
    (sites.len() == c.free()).then(|| (d, sites.into_iter().map(|s| s.1).collect(), c.hydrogens))
}

/// The digits of a raised or plain number at the start of a text, and what follows.
fn number(t: &str) -> Option<(usize, &str)> {
    const UP: &str = "⁰¹²³⁴⁵⁶⁷⁸⁹";
    let mut n = None;
    let mut rest = t;
    while let Some(c) = rest.chars().next() {
        let Some(v) = c.to_digit(10).or_else(|| UP.chars().position(|u| u == c).map(|k| k as u32)) else { break };
        n = Some(n.unwrap_or(0) * 10 + v as usize);
        rest = &rest[c.len_utf8()..];
    }
    n.filter(|&n| n > 0 && n < 100).map(|n| (n, rest))
}

/// A run of locants before a hyphen: each letter (empty for a bare number) with its place; and
/// how long the run is with the hyphen.
fn locants(t: &str) -> Option<(Vec<(&str, Place)>, usize)> {
    let k = t.find('-')?;
    let mut out = Vec::new();
    for l in t[..k].split(',') {
        let l = l.trim();
        let name = ["oo", "ss", "se", "te", "o", "s", "n", "p"].iter().find_map(|w| l.strip_prefix(w).map(|r| (&l[..w.len()], r))).filter(|x| x.1.is_empty() || x.1.starts_with(|c: char| c == '′' || c.is_ascii_digit() || "¹²³⁴⁵⁶⁷⁸⁹".contains(c)));
        let (name, rest) = name.unwrap_or(("", l));
        let primes = rest.chars().take_while(|&c| c == '′').count();
        let rest = &rest[primes * '′'.len_utf8()..];
        let place = if rest.is_empty() {
            if name.is_empty() {
                return None;
            }
            if primes > 0 { Place::Primes(primes) } else { Place::None }
        } else {
            let (n, more) = number(rest)?;
            // (The primes can follow the number too.)
            let late = more.chars().take_while(|&c| c == '′').count();
            if !more[late * '′'.len_utf8()..].is_empty() || name.is_empty() && primes + late > 0 {
                return None;
            }
            if name == "n" && primes + late > 0 {
                Place::Number(n + 1000 * (primes + late))
            } else if name == "p" {
                Place::Ordinal(n)
            } else {
                Place::Number(n)
            }
        };
        out.push((name, place));
    }
    (!out.is_empty()).then_some((out, k + 1))
}

/// A text cut at the locants outside brackets: each piece with its locants, the first maybe
/// without any. A bare number is a locant only where `numbers` says so: that of "2-aminoethyl"
/// belongs to the group.
fn pieces(text: &str, numbers: bool) -> Vec<(Vec<(&str, Place)>, String)> {
    let mut out: Vec<(Vec<(&str, Place)>, String)> = Vec::new();
    let mut now: (Vec<(&str, Place)>, String) = Default::default();
    let mut depth = 0i32;
    let mut i = 0;
    while i < text.len() {
        let c = text[i..].chars().next().unwrap_or(' ');
        if depth == 0 && (i == 0 || text[..i].ends_with('-')) {
            if let Some((ls, n)) = locants(&text[i..]).filter(|l| numbers || l.0.iter().all(|l| !l.0.is_empty())) {
                if !now.1.is_empty() {
                    out.push(std::mem::take(&mut now));
                }
                now.0 = ls;
                i += n;
                continue;
            }
        }
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            _ => {}
        }
        now.1.push(c);
        i += c.len_utf8();
    }
    if !now.1.is_empty() {
        out.push(now);
    }
    for p in &mut out {
        p.1 = p.1.trim_matches('-').to_string();
    }
    out
}

/// The acid of the last word: its row in `KINDS`, whether the word is an ion's, "hypo", how many
/// centres, and what stands before.
fn core(word: &str) -> Option<(usize, bool, bool, usize, &str)> {
    for (t, k, ion) in [("dithionic", "sulfuric", false), ("dithionous", "sulfurous", false), ("dithionate", "sulfuric", true), ("dithionite", "sulfurous", true)] {
        if let Some(h) = word.strip_suffix(t) {
            return Some((KINDS.iter().position(|x| x.acid == k)?, ion, true, 2, h));
        }
    }
    if let Some(x) = dicarbonic::core_with_infix(word) {
        return Some(x);
    }
    let (k, ion, h) = KINDS.iter().enumerate().find_map(|(k, x)| word.strip_suffix(x.acid).map(|h| (k, false, h)).or_else(|| word.strip_suffix(x.ion).map(|h| (k, true, h))))?;
    let (n, h) = (2..=12).rev().find_map(|n| h.strip_suffix(MULT[n]).map(|h| (n, h)))?;
    let (hypo, h) = h.strip_suffix("hypo").map_or((false, h), |h| (true, h));
    (!hypo || n == 2).then_some((k, ion, hypo, n, h))
}

/// The older words for these acids as the rules write them now.
fn renamed(plain: &str) -> String {
    let mut t = plain.replace('\'', "′").replace("sulph", "sulf");
    for (old, new) in [
        ("pyrophosph", "diphosph"),
        ("tripolyphosph", "triphosph"),
        ("pyrosulfur", "disulfur"),
        ("pyrosulfate", "disulfate"),
        ("pyroarsen", "diarsen"),
        ("diarsenic", "diarsoric"),
        ("diarsenous", "diarsorous"),
        ("diarsenate", "diarsorate"),
        ("diarsenite", "diarsorite"),
        ("imidobis(phosphoric acid)", "imidodiphosphoric acid"),
        ("iminobis(phosphoric acid)", "imidodiphosphoric acid"),
        ("iminodiphosph", "imidodiphosph"),
        ("hypophosphoric", "hypodiphosphoric"),
        ("hypophosphate", "hypodiphosphate"),
        ("diphosphoramide", "diphosphoric amide"),
        ("diphosphoryl ", "diphosphoric "),
        ("disulfuryl ", "disulfuric "),
    ] {
        t = t.replace(old, new);
    }
    t
}

/// Whether what stands before the acid's word is a ring or chain that carries two acid groups
/// apart, with their places: "biphenyl-4,4′-diboronic acid", "4,4′-biphenyldiboronic acid".
fn of_ring(head: &str) -> bool {
    let places = |l: &str| l.contains(',') && l.split(',').all(|x| x.starts_with(|c: char| c.is_ascii_digit()));
    if head.strip_suffix('-').is_some_and(|h| h.rsplit('-').next().is_some_and(places)) {
        return true;
    }
    ["biphenyl", "terphenyl", "bipyridyl", "binaphthyl", "bithienyl"].iter().any(|w| head.ends_with(w)) && head.split_once('-').is_some_and(|x| places(x.0))
}

/// What a name says, the groups as SMILES from their free valence.
fn said(plain: &str) -> Option<Said> {
    let text = dicarbonic::renamed(&renamed(plain));
    let mut words = split_words(&text);
    let mut s = Said::default();
    let last = *words.last()?;
    // "acid", "S¹,S³-acid"; the words of halides and amides; or an ion's own word.
    let mut classes = Vec::new();
    if last == "acid" {
        words.pop();
        s.acid = Some(Vec::new());
    } else if last.ends_with("-acid") {
        words.pop();
        let (ls, n) = locants(last)?;
        if last[n..] != *"acid" {
            return None;
        }
        s.acid = Some(ls.into_iter().map(|(l, p)| if let Place::Number(k) = p { Some((element(l)?, k)) } else { None }).collect::<Option<Vec<_>>>()?);
    } else {
        while words.len() > 1 {
            let Some(c) = class_word(words[words.len() - 1]) else { break };
            classes.insert(0, c);
            words.pop();
        }
    }
    let core_word = words.pop()?;
    let (k, ion, hypo, n, head) = core(core_word)?;
    s.every = dicarbonic::infix_of(core_word);
    if ion != (s.acid.is_none() && classes.is_empty()) || of_ring(head) {
        return None;
    }
    (s.kind, s.hypo, s.n) = (k, hypo, n);
    // What takes the place of oxygen, from the acid outwards.
    let mut head = head.trim_end_matches('-');
    while let Some((op, count, places, rest)) = replacement(head) {
        if places.is_empty() {
            s.ops.extend(vec![(op, None); count]);
        } else {
            s.ops.extend(places.into_iter().map(|p| (op, Some(p))));
        }
        head = rest;
    }
    // A class word without a number of its kind is for every acid group that is left.
    let left = {
        let c = Chain::plain(k, hypo, n)?;
        c.free().checked_sub(s.ops.iter().filter(|o| matches!(o.0, Op::Class(_) | Op::Nitrido)).count())?
    };
    let alone = classes.len() == 1;
    for (r, count, places) in classes {
        let count = count.unwrap_or(if places.is_empty() && alone { left } else { places.len().max(1) });
        s.classes.push((r, count, places));
    }
    let nitrogen = s.every == Some(Op::Imido) || s.ops.iter().any(|o| matches!(o.0, Op::Imido | Op::Class(AMIDE))) || s.classes.iter().any(|c| c.0 == AMIDE);
    let mut esters: Vec<(Option<u8>, Place, Option<String>)> = Vec::new();
    for (ls, t) in pieces(head, true) {
        if ls.is_empty() {
            for g in one_bond(&t, None)? {
                if KINDS[k].carbon {
                    s.on_centre.push((None, g));
                } else if nitrogen {
                    s.on_n.push((OnN::Any, g));
                } else if ion {
                    esters.push((None, Place::None, Some(g)));
                } else {
                    return None;
                }
            }
            continue;
        }
        // (On a nitrogen atom of carbonic acid's amides also "hydroxy", "benzenesulfonyl", "nitroso".)
        let on_n = of_carbon(k) && ls.iter().all(|l| l.0 == "n" || l.0.is_empty() && matches!(l.1, Place::Number(k) if k % 2 == 0));
        let gs = if on_n { groups(&t, Some(ls.len())).filter(|gs| gs.iter().all(|g| !g.starts_with(['=', '#', '-'])))? } else { one_bond(&t, Some(ls.len()))? };
        if gs.len() != ls.len() {
            return None;
        }
        let primed = ls.iter().any(|l| matches!(l.1, Place::Primes(_)));
        for ((l, p), g) in ls.into_iter().zip(gs) {
            match (l, p) {
                ("", Place::Number(k)) => s.on_centre.push((Some(k), g)),
                ("n", Place::None) => s.on_n.push((OnN::Letter(0), g)),
                ("n", Place::Primes(k)) => s.on_n.push((OnN::Letter(k), g)),
                ("n", Place::Number(k)) => s.on_n.push((OnN::Number(k / 1000, k % 1000), g)),
                ("p", Place::None) if !primed => s.on_centre.push((None, g)),
                // ("P,P′-dimethyldiphosphonic acid": the first of them has no prime.)
                ("p", Place::None) => s.on_centre.push((Some(1), g)),
                ("p", p) => s.on_centre.push((Some(centre_number(p, hypo, true)?), g)),
                (l, p) if ion => esters.push((Some(element(l)?), p, Some(g))),
                _ => return None,
            }
        }
    }
    for w in words {
        let hydrogens = (1..=14).find(|&k| w.strip_suffix("hydrogen") == Some(MULT[k]));
        if let Some(k) = hydrogens {
            s.hydrogens += k;
            continue;
        }
        if !ion {
            return None;
        }
        let w = if w.starts_with(['(', '[', '{']) { bare(w) } else { w };
        let turned = of_carbon(k).then(|| dicarbonic::letter_first(w)).flatten();
        let w = turned.as_deref().unwrap_or(w);
        for (ls, t) in pieces(w, of_carbon(k) && dicarbonic::numbered(w)) {
            let hydrogen = (1..=14).find(|&k| t.strip_suffix("hydrogen") == Some(MULT[k]));
            if ls.is_empty() {
                esters.extend(one_bond(&t, None)?.into_iter().map(|g| (None, Place::None, Some(g))));
                continue;
            }
            let gs: Vec<Option<String>> = match hydrogen {
                Some(k) => vec![None; k],
                None => one_bond(&t, Some(ls.len()))?.into_iter().map(Some).collect(),
            };
            if gs.len() != ls.len() {
                return None;
            }
            for ((l, p), g) in ls.into_iter().zip(gs) {
                // ("P1,P2-diphenyl diphosphate": the phosphorus atoms.)
                let el = match l {
                    "p" => None,
                    // ("3-ethyl 1-S-methyl 1-thiodicarbonate".)
                    "" if of_carbon(k) => None,
                    "" => return None,
                    l => Some(element(l)?),
                };
                // (A hydrogen atom on oxygen has no place of its own.)
                if g.is_none() && el == Some(8) {
                    s.hydrogens += 1;
                } else {
                    esters.push((el, if l == "p" && p == Place::None { Place::Primes(0) } else { p }, g));
                }
            }
        }
    }
    // An even number is no centre of a chain with links: the numbers count the centres.
    let count = !hypo && esters.iter().any(|e| matches!(e.1, Place::Number(k) if k % 2 == 0));
    let primed = esters.iter().any(|e| matches!(e.1, Place::Primes(_)));
    for (l, p, g) in esters {
        let place = match p {
            Place::None if primed && l.is_some() => Some(1),
            Place::None => None,
            Place::Number(k) if count => Some(2 * k - 1),
            p => Some(centre_number(p, hypo, false)?),
        };
        s.esters.push((l, place, g));
    }
    // (Borates and silicates of metals are other ions, "sodium tetraborate", and the acids of more
    // than two centres are theirs.)
    let salt = matches!(KINDS[k].el, 5 | 14) && s.esters.is_empty() && (ion || s.n > 2);
    (!salt && s.ops.len() + s.on_centre.len() + s.on_n.len() + s.esters.len() <= 40).then_some(s)
}

fn centre_number(p: Place, hypo: bool, _on: bool) -> Option<usize> {
    let of = |i: usize| if hypo { i + 1 } else { 2 * i + 1 };
    match p {
        Place::None => None,
        Place::Number(k) => Some(k),
        Place::Ordinal(k) => Some(of(k - 1)),
        Place::Primes(k) => Some(of(k)),
    }
}

/// Groups with one free valence each, on carbon, silicon or their like.
/// The groups a run of prefixes names, `want` of them where that is known, each with one bond to
/// the acid. ("([1,1′-biphenyl]-4,4′-diyl)diboronic acid" has an acid at either end of its group.)
fn one_bond(text: &str, want: Option<usize>) -> Option<Vec<String>> {
    let end = text.trim_end_matches([')', ']', '}']);
    if ["diyl", "triyl", "tetrayl", "ylene", "ylidene", "ylidyne"].iter().any(|e| end.ends_with(e)) {
        return None;
    }
    let gs = groups(text, want)?;
    // (A ring's own nitrogen atom: "N1CCOCC1".)
    let ring_n = |g: &str| g.strip_prefix('N').is_some_and(|r| r.starts_with(|c: char| c.is_ascii_digit() || c == '%'));
    gs.iter().all(|g| !g.starts_with(['=', '#', '-', 'O', 'N', 'S', 'P']) || g.starts_with("[Si") || g.starts_with("[Sn") || ring_n(g)).then_some(gs)
}

fn element(l: &str) -> Option<u8> {
    Some(match l {
        "o" => 8,
        "s" => 16,
        "se" => 34,
        "te" => 52,
        "oo" => OO,
        "ss" => SS,
        _ => return None,
    })
}

/// "tetrachloride", "1-bromide", "1,3-diamide": the row, how many if the word says it, and where.
fn class_word(w: &str) -> Option<(usize, Option<usize>, Vec<usize>)> {
    let (places, w) = match w.split_once('-').filter(|x| x.0.starts_with(|c: char| c.is_ascii_digit())) {
        Some((l, w)) => (l.split(',').map(|x| x.parse().ok()).collect::<Option<Vec<usize>>>()?, w),
        None => (Vec::new(), w),
    };
    CLASSES.iter().enumerate().filter(|c| !c.1.0.is_empty()).find_map(|(r, c)| {
        let h = w.strip_suffix(c.0)?;
        if h.is_empty() {
            return Some((r, (!places.is_empty()).then_some(places.len()), places.clone()));
        }
        // ("Tetramide".)
        let k = (2..=14).find(|&k| h == MULT[k] || r == AMIDE && k > 3 && MULT[k].strip_suffix('a') == Some(h))?;
        (places.is_empty() || places.len() == k).then(|| (r, Some(k), places.clone()))
    })
}

/// The last prefix of a text where it is one that takes the place of oxygen: "1,3-dithio",
/// "2-imido", "chloro".
fn replacement(t: &str) -> Option<(Op, usize, Vec<usize>, &str)> {
    const PLAIN: &[(&str, Op)] = &[
        ("(dithioperoxy)", Op::Y(SS)),
        ("dithioperoxy", Op::Y(SS)),
        ("peroxy", Op::Y(OO)),
        ("thio", Op::Y(16)),
        ("seleno", Op::Y(34)),
        ("telluro", Op::Y(52)),
        ("imido", Op::Imido),
        ("hydrazono", Op::Hydrazono),
        ("nitrido", Op::Nitrido),
    ];
    let mut rows: Vec<(&str, Op)> = CLASSES.iter().enumerate().map(|(k, c)| (c.1, Op::Class(k))).collect();
    rows.sort_by_key(|r| std::cmp::Reverse(r.0.len()));
    let (op, h) = PLAIN.iter().chain(rows.iter()).find_map(|(w, op)| t.strip_suffix(w).map(|h| (*op, h)))?;
    let (count, h) = if let Some((k, h)) = [("tetrakis", 4), ("tris", 3), ("bis", 2)].iter().find_map(|(m, k)| h.strip_suffix(m).map(|h| (*k, h))) {
        (k, h)
    } else {
        (2..=14).rev().find_map(|k| h.strip_suffix(MULT[k]).map(|h| (k, h))).unwrap_or((1, h))
    };
    if h.is_empty() {
        return Some((op, count, Vec::new(), h));
    }
    let Some(b) = h.strip_suffix('-') else {
        // ("Methylthio" is a group's name, "methyldithio…" on an acid is not.)
        let group = h.ends_with(['l', ')', ']', '}']) || op == Op::Imido && ["oxy", "nitro", "nitroso", "cyano"].iter().any(|e| h.ends_with(e));
        return (replacement(h).is_some() || group && (op != Op::Y(16) || count > 1)).then_some((op, count, Vec::new(), h));
    };
    // ("N¹-cyano": a group on a nitrogen atom.)
    if b.rsplit('-').next().is_some_and(|l| l.strip_prefix('n').is_some_and(|r| r.chars().all(|c| c.is_ascii_digit() || "n′,¹²³⁴⁵⁶⁷⁸⁹".contains(c)))) {
        return None;
    }
    let from = b.len() - b.chars().rev().take_while(|c| c.is_ascii_digit() || *c == ',').count();
    let places: Option<Vec<usize>> = b[from..].split(',').map(|x| x.parse().ok()).collect();
    match places {
        Some(p) if p.len() == count && (from == 0 || b[..from].ends_with('-')) => Some((op, count, p, b[..from].trim_end_matches('-'))),
        _ if from == b.len() => Some((op, count, Vec::new(), b)),
        _ => None,
    }
}
