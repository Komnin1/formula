//! Group labels: what "CO2Me", "NHCbz", "OTBS", "SO2NH2", "t-Bu" or "(EtO)2P(O)" written at the
//! end of a bond stands for.
//!
//! A label is read outwards from its bond, each symbol filling the free bonds of the atom before it
//! (IUPAC 2008, GR-2.3.4). Every way to take the text apart is tried, and one counts only where
//! all atoms come out with their usual number of bonds, those drawn to the label among them.
//! "SO2" is always a sulfone; "NO2", "N3" and their like have charges nobody writes (Table III).
//! Where two different groups fit equally well ("PO2H2"), or the text does not say which isomer is
//! meant ("C4H9", "C6H4Cl"; GR-2.3.9), the label is not read: the drawing keeps its formula and
//! mass, which the text gives, and gets no name.
//!
//! A label is kept with the bonded atom first. "MeO" and "HOCH2", written for a bond on their
//! right, become "OMe" and "CH2OH" and are shown turned round where the bond is on the right.

use crate::chem::Formula;
use crate::doc::Doc;
use crate::elements;
use std::cell::RefCell;
use std::collections::{BTreeMap, HashMap};
use std::rc::Rc;
use std::sync::OnceLock;

/// Groups with a name of their own: the ways it is written, and its atoms, the bonded one first.
/// Names that chemists use for more than one group ("Tol", "Ns", "DMB", "PNB", "Im") are left out.
pub const GROUPS: &[(&[&str], &str)] = &[
    (&["Me"], "C"),
    (&["Et"], "CC"),
    (&["Pr", "nPr", "n-Pr"], "CCC"),
    (&["iPr", "i-Pr", "Pr-i", "Pri"], "C(C)C"),
    (&["Bu", "nBu", "n-Bu", "Bu-n"], "CCCC"),
    (&["iBu", "i-Bu"], "CC(C)C"),
    (&["sBu", "s-Bu", "sec-Bu"], "C(C)CC"),
    (&["tBu", "t-Bu", "tert-Bu", "Bu-t", "But"], "C(C)(C)C"),
    (&["nPent", "n-Pent", "Pent"], "CCCCC"),
    (&["tAm", "t-Am", "tert-Am"], "C(C)(C)CC"),
    (&["neoPent", "neo-Pent"], "CC(C)(C)C"),
    (&["nHex", "n-Hex", "Hex"], "CCCCCC"),
    (&["nHept", "n-Hept", "Hept"], "CCCCCCC"),
    (&["nOct", "n-Oct", "Oct"], "CCCCCCCC"),
    (&["nDec", "n-Dec", "Dec"], "CCCCCCCCCC"),
    (&["cPr", "c-Pr"], "C1CC1"),
    (&["cBu", "c-Bu"], "C1CCC1"),
    (&["cPent", "c-Pent", "Cyp"], "C1CCCC1"),
    (&["Cy", "cHex", "c-Hex"], "C1CCCCC1"),
    (&["Ad", "1-Ad"], "C12CC3CC(CC(C3)C1)C2"),
    (&["2-Ad"], "C1C2CC3CC1CC(C2)C3"),
    (&["Vi", "Vin", "vinyl"], "C=C"),
    (&["All", "Allyl", "allyl"], "CC=C"),
    (&["Ph"], "c1ccccc1"),
    (&["Bn", "Bzl"], "Cc1ccccc1"),
    (&["o-Tol", "oTol"], "c1ccccc1C"),
    (&["m-Tol", "mTol"], "c1cccc(C)c1"),
    (&["p-Tol", "pTol"], "c1ccc(C)cc1"),
    (&["Mes"], "c1c(C)cc(C)cc1C"),
    (&["Dipp"], "c1c(C(C)C)cccc1C(C)C"),
    (&["Tipp"], "c1c(C(C)C)cc(C(C)C)cc1C(C)C"),
    (&["1-Naph"], "c1cccc2ccccc12"),
    (&["2-Naph"], "c1ccc2ccccc2c1"),
    (&["2-Py", "2-py"], "c1ccccn1"),
    (&["3-Py", "3-py"], "c1cccnc1"),
    (&["4-Py", "4-py"], "c1ccncc1"),
    (&["PMP"], "c1ccc(OC)cc1"),
    (&["PNP", "pNP"], "c1ccc([N+](=O)[O-])cc1"),
    (&["Dnp", "DNP"], "c1ccc([N+](=O)[O-])cc1[N+](=O)[O-]"),
    (&["Pfp"], "c1c(F)c(F)c(F)c(F)c1F"),
    (&["PMB", "MPM"], "Cc1ccc(OC)cc1"),
    (&["DMPM"], "Cc1ccc(OC)c(OC)c1"),
    (&["NAP"], "Cc1ccc2ccccc2c1"),
    (&["Bzh"], "C(c1ccccc1)c1ccccc1"),
    (&["Tr", "Trt"], "C(c1ccccc1)(c1ccccc1)c1ccccc1"),
    (&["MMT", "MMTr"], "C(c1ccccc1)(c1ccccc1)c1ccc(OC)cc1"),
    (&["DMT", "DMTr", "DMTrt"], "C(c1ccccc1)(c1ccc(OC)cc1)c1ccc(OC)cc1"),
    (&["Ac"], "C(C)=O"),
    (&["Bz"], "C(=O)c1ccccc1"),
    (&["Piv"], "C(=O)C(C)(C)C"),
    (&["TFA", "Tfa"], "C(=O)C(F)(F)F"),
    (&["Lev"], "C(=O)CCC(C)=O"),
    (&["Boc", "BOC", "tBoc", "t-Boc", "tBOC", "t-BOC"], "C(=O)OC(C)(C)C"),
    (&["Cbz", "CBz", "CBZ"], "C(=O)OCc1ccccc1"),
    (&["Fmoc", "FMOC"], "C(=O)OCC1c2ccccc2-c2ccccc12"),
    (&["Alloc", "Aloc"], "C(=O)OCC=C"),
    (&["Troc"], "C(=O)OCC(Cl)(Cl)Cl"),
    (&["Teoc"], "C(=O)OCC[Si](C)(C)C"),
    (&["Moz"], "C(=O)OCc1ccc(OC)cc1"),
    (&["MOM"], "COC"),
    (&["MEM"], "COCCOC"),
    (&["BOM"], "COCc1ccccc1"),
    (&["SEM"], "COCC[Si](C)(C)C"),
    (&["MTM"], "CSC"),
    (&["POM"], "COC(=O)C(C)(C)C"),
    (&["THP", "Thp"], "C1CCCCO1"),
    (&["EE"], "C(C)OCC"),
    (&["TMS"], "[Si](C)(C)C"),
    (&["TES"], "[Si](CC)(CC)CC"),
    (&["TBS", "TBDMS"], "[Si](C)(C)C(C)(C)C"),
    (&["TIPS"], "[Si](C(C)C)(C(C)C)C(C)C"),
    (&["TBDPS"], "[Si](c1ccccc1)(c1ccccc1)C(C)(C)C"),
    (&["TDS"], "[Si](C)(C)C(C)(C)C(C)C"),
    (&["DEIPS"], "[Si](CC)(CC)C(C)C"),
    (&["IPDMS"], "[Si](C)(C)C(C)C"),
    (&["Ts", "Tos"], "S(=O)(=O)c1ccc(C)cc1"),
    (&["Ms"], "S(C)(=O)=O"),
    (&["Tf"], "S(=O)(=O)C(F)(F)F"),
    (&["Nf"], "S(=O)(=O)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F"),
    (&["Bs"], "S(=O)(=O)c1ccc(Br)cc1"),
    (&["o-Ns", "oNs", "2-Ns"], "S(=O)(=O)c1ccccc1[N+](=O)[O-]"),
    (&["p-Ns", "pNs", "4-Ns"], "S(=O)(=O)c1ccc([N+](=O)[O-])cc1"),
    (&["Dns"], "S(=O)(=O)c1cccc2c(N(C)C)cccc12"),
    (&["SES"], "S(=O)(=O)CC[Si](C)(C)C"),
    (&["Pbf"], "S(=O)(=O)c1c(C)c(C)c2OC(C)(C)Cc2c1C"),
    (&["Pmc"], "S(=O)(=O)c1c(C)c(C)c2OC(C)(C)CCc2c1C"),
    (&["Mtr"], "S(=O)(=O)c1c(C)cc(OC)c(C)c1C"),
    (&["Bpin", "BPin", "B(pin)", "B(Pin)", "pinB", "PinB", "(pin)B"], "B1OC(C)(C)C(C)(C)O1"),
    (&["Bcat", "BCat", "B(cat)", "catB"], "B1Oc2ccccc2O1"),
    (&["Bneo", "B(neo)", "neoB"], "B1OCC(C)(C)CO1"),
    (&["Bdan", "B(dan)", "danB"], "B1Nc2cccc3cccc(N1)c23"),
    (&["BMIDA", "B(MIDA)", "(MIDA)B"], "[B-]12OC(=O)C[N+]1(C)CC(=O)O2"),
    (&["9-BBN"], "B1C2CCCC1CCC2"),
    (&["Bt"], "N1N=NC2=CC=CC=C21"),
    (&["Su"], "N1C(=O)CCC1=O"),
    (&["NPhth", "N(Phth)", "PhthN"], "N1C(=O)c2ccccc2C1=O"),
    (&["OAt"], "On1nnc2cccnc12"),
];

/// Ligands with a name of their own, read only on a metal.
const LIGANDS: &[(&[&str], &str)] = &[(&["py", "Py"], "n1ccccc1"), (&["thf", "THF"], "O1CCCC1")];

/// Symbols that stand for a kind of group or atom, not for one (GR-9.2).
const GENERIC: &[&str] = &["R", "X", "Ar", "Aryl", "Alk", "Alkyl", "Nu", "E", "EWG", "EDG", "M", "Q", "PG", "LG"];

/// Whether a label stands for a kind of group: "R", "Ar", "X".
pub fn is_generic(label: &str) -> bool {
    GENERIC.contains(&label.trim())
}

/// What a piece of a label is.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Kind {
    /// An element's symbol, D and T among them.
    Element,
    /// A group with a name of its own: "Me", "Boc", "t-Bu".
    Group,
    Open,
    Close,
    /// A bond written out: "-", "=", "≡".
    Bond,
    /// A place on a ring, or the kind of a chain: "4", "3,5", "p", "n".
    Place,
}

/// One piece of a written label: text and how many times it repeats.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct LabelToken {
    pub text: String,
    pub count: u32,
    pub kind: Kind,
}

/// What the bonds around a label ask of it.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Site {
    /// The orders of the bonds to its first atom, added up.
    pub bonds: u8,
    /// The order of a bond to its last atom, for a label written between two others ("CONH").
    pub right: u8,
    /// The charge written after it.
    pub charge: i8,
    /// It is bonded to a metal, which a lone pair may do.
    pub metal: bool,
}

impl Site {
    /// At the end of a single bond.
    pub const SINGLE: Site = Site { bonds: 1, right: 0, charge: 0, metal: false };
}

/// A label as atoms.
#[derive(Clone, Debug)]
pub struct Reading {
    /// The atoms, the bonded one first. The label's charge is on the atom that bears it.
    pub frag: Doc,
    /// The atom the second bond goes to, for a label between two others.
    pub end: Option<usize>,
    /// Hydrogens of each atom, where the label says how many.
    pub hydrogens: Vec<Option<u8>>,
    /// Which way the bond leads from the first atom, where the atoms have places of their own.
    pub bond: Option<egui::Vec2>,
}

fn group(text: &str) -> Option<&'static str> {
    GROUPS.iter().find(|g| g.0.contains(&text)).map(|g| g.1)
}

fn is_chalcogen(z: u8) -> bool {
    matches!(z, 8 | 16 | 34 | 52)
}

fn is_halogen(z: u8) -> bool {
    matches!(z, 9 | 17 | 35 | 53)
}

fn is_alkali(z: u8) -> bool {
    matches!(z, 3 | 11 | 19 | 37 | 55)
}

// ---------------------------------------------------------------------------
// Taking the text apart

/// Subscript digits and the other hyphens as plain ones.
pub fn plain(text: &str) -> String {
    text.trim()
        .chars()
        .filter(|c| !c.is_whitespace())
        .map(|c| match c {
            '₀'..='₉' => char::from(b'0' + (c as u32 - '₀' as u32) as u8),
            '‐' | '‑' | '–' | '−' => '-',
            '#' => '≡',
            _ => c,
        })
        .collect()
}

/// The ways to take a label apart, the usual one first: "SnBu" is Sn and Bu, or S and nBu.
fn splits(label: &str) -> Vec<Vec<LabelToken>> {
    let c: Vec<char> = label.chars().collect();
    if c.is_empty() || c.len() > 80 {
        return Vec::new();
    }
    let mut out = Vec::new();
    let mut dead = vec![false; c.len() + 1];
    split_from(&c, 0, &mut Vec::new(), &mut dead, &mut out);
    out
}

const MOST_SPLITS: usize = 12;

/// The largest number that counts atoms or groups in a label.
const MOST_OF_ONE: u32 = 99_999;

fn split_from(c: &[char], i: usize, done: &mut Vec<LabelToken>, dead: &mut [bool], out: &mut Vec<Vec<LabelToken>>) {
    if i >= c.len() {
        if done.iter().any(|t| matches!(t.kind, Kind::Element | Kind::Group)) {
            out.push(done.clone());
        }
        return;
    }
    if out.len() >= MOST_SPLITS || dead[i] {
        return;
    }
    let before = out.len();
    let last = done.last().map(|t| t.kind);
    // The number from `k` on (1 where there is none), and where it ends. Zero ("CO0H" typed for
    // "COOH") and an absurd one are none: the label can't be read then.
    let number = |mut k: usize| {
        let s = k;
        while k < c.len() && c[k].is_ascii_digit() {
            k += 1;
        }
        let n = if s == k { Some(1) } else { c[s..k].iter().collect::<String>().parse::<u32>().ok().filter(|n| (1..=MOST_OF_ONE).contains(n)) };
        (n, k)
    };
    let mut go = |text: String, kind: Kind, count: u32, next: usize, done: &mut Vec<LabelToken>, dead: &mut [bool], out: &mut Vec<Vec<LabelToken>>| {
        done.push(LabelToken { text, count, kind });
        split_from(c, next, done, dead, out);
        done.pop();
    };
    // Groups first, the longest first.
    let mut named: Vec<&str> = GROUPS.iter().flat_map(|g| g.0.iter().copied()).filter(|g| starts(c, i, g)).collect();
    named.sort_by_key(|g| std::cmp::Reverse(g.len()));
    for g in &named {
        if let (Some(n), next) = number(i + g.chars().count()) {
            go(g.to_string(), Kind::Group, n, next, done, dead, out);
        }
    }
    match c[i] {
        '(' | '[' => go("(".into(), Kind::Open, 1, i + 1, done, dead, out),
        ')' | ']' => {
            if let (Some(n), next) = number(i + 1) {
                go(")".into(), Kind::Close, n, next, done, dead, out);
            }
        }
        '-' | '=' | '≡' if i + 1 < c.len() && last != Some(Kind::Bond) && (c[i] != '-' || i > 0) => {
            go(c[i].to_string(), Kind::Bond, 1, i + 1, done, dead, out);
        }
        // Places on a ring: at the start, after "(" and after a hyphen; a hyphen or the end follows.
        x if x.is_ascii_digit() || matches!(x, 'o' | 'm' | 'p' | 'n' | 'i' | 's' | 't' | 'c') => {
            let mut k = i + 1;
            if x.is_ascii_digit() {
                while k < c.len() && (c[k].is_ascii_digit() || c[k] == ',') {
                    k += 1;
                }
            }
            // The kind of a chain may stand anywhere: "On-C8H17", "nC8H17".
            let carbons = |k: usize| c.get(k) == Some(&'C') && c.get(k + 1).is_some_and(|d| d.is_ascii_digit());
            let chain = matches!(x, 'n' | 'i' | 's' | 't' | 'c') && (carbons(k) || c.get(k) == Some(&'-') && carbons(k + 1));
            let closes = matches!(last, None | Some(Kind::Bond) | Some(Kind::Open)) && (k >= c.len() || c[k] == '-' || c[k] == ')');
            if (chain || closes) && c[k - 1] != ',' {
                go(c[i..k].iter().collect(), Kind::Place, 1, k, done, dead, out);
            }
        }
        x if x.is_ascii_uppercase() => {
            let two: String = c[i..(i + 2).min(c.len())].iter().collect();
            for sym in [two, x.to_string()] {
                let long = sym.chars().count() == 2;
                if long && !sym.ends_with(|y: char| y.is_ascii_lowercase()) {
                    continue;
                }
                // (A symbol that is a group's name too stands for the group: "Ac", "Pr", "Ts".)
                let known = elements::by_symbol(&sym).is_some() || (!long && matches!(x, 'D' | 'T'));
                if known && !named.contains(&sym.as_str()) {
                    if let (Some(n), next) = number(i + sym.len()) {
                        go(sym, Kind::Element, n, next, done, dead, out);
                    }
                }
            }
        }
        _ => {}
    }
    if out.len() == before && out.len() < MOST_SPLITS {
        // Places depend on what stands before them, so only the plain dead ends are remembered.
        dead[i] = !(c[i].is_ascii_digit() || c[i].is_ascii_lowercase());
    }
}

fn starts(c: &[char], i: usize, g: &str) -> bool {
    let mut k = i;
    for x in g.chars() {
        if c.get(k) != Some(&x) {
            return false;
        }
        k += 1;
    }
    true
}

/// Split a label such as "CO2Me" into its pieces: C, O2, Me. None where some of it is no symbol.
pub fn tokenize(label: &str) -> Option<Vec<LabelToken>> {
    let label = plain(label);
    let mut all = splits(&label);
    if all.len() > 1 {
        // The way that makes sense: "NiPr2" is N(iPr)2, not nickel.
        let sites = [Site::SINGLE, Site { bonds: 2, ..Site::SINGLE }, Site { bonds: 0, ..Site::SINGLE }, Site { charge: 1, ..Site::SINGLE }, Site { charge: -1, ..Site::SINGLE }];
        if let Some(k) = sites.iter().find_map(|s| found(&label, *s).map(|f| f.split)) {
            return Some(all.swap_remove(k));
        }
    }
    all.into_iter().next()
}

// ---------------------------------------------------------------------------
// The pieces as units

#[derive(Clone, Debug)]
enum Unit {
    H(u32),
    /// Element, mass number (0: the natural mixture), count.
    Atom(u8, u16, u32),
    /// A group with one bond: as written, its atoms, count.
    Group(String, String, u32),
    Nested(Vec<Unit>, u32),
    /// The order of the bond to what comes next.
    Bond(u8),
}

/// The index of the ")" that closes the "(" at `i`.
fn closing(t: &[LabelToken], i: usize) -> Option<usize> {
    let mut depth = 0;
    for (k, x) in t.iter().enumerate().skip(i) {
        match x.kind {
            Kind::Open => depth += 1,
            Kind::Close => {
                depth -= 1;
                if depth == 0 {
                    return Some(k);
                }
            }
            _ => {}
        }
    }
    None
}

fn is_el(t: Option<&LabelToken>, sym: &str) -> bool {
    t.is_some_and(|t| t.kind == Kind::Element && t.text == sym)
}

fn written(t: &[LabelToken]) -> String {
    t.iter().map(|x| if x.count > 1 { format!("{}{}", x.text, x.count) } else { x.text.clone() }).collect()
}

fn units(t: &[LabelToken]) -> Option<Vec<Unit>> {
    let mut out = Vec::new();
    let mut i = 0;
    while i < t.len() {
        if let Some((g, next)) = counted_carbons(t, i) {
            out.push(g?);
            i = next;
            continue;
        }
        // The nitro group is written without its charges, "NO2" or "O2N" (Table III).
        let two = |k: usize| is_el(t.get(k), "O") && t[k].count == 2;
        let one = |k: usize| is_el(t.get(k), "N") && t[k].count == 1;
        let ends = |k: usize| t.get(k).is_none_or(|x| matches!(x.kind, Kind::Close | Kind::Bond));
        let begins = i == 0 || matches!(t[i - 1].kind, Kind::Open | Kind::Bond | Kind::Place);
        if one(i) && two(i + 1) && ends(i + 2) || begins && two(i) && one(i + 1) && !is_el(t.get(i + 2), "H") {
            out.push(Unit::Group("NO2".into(), "[N+](=O)[O-]".into(), 1));
            i += 2;
            continue;
        }
        let x = &t[i];
        match x.kind {
            Kind::Open => {
                let e = closing(t, i)?;
                out.push(Unit::Nested(units(&t[i + 1..e])?, t[e].count));
                i = e + 1;
                continue;
            }
            Kind::Close | Kind::Place => return None,
            Kind::Bond => out.push(Unit::Bond(match x.text.as_str() {
                "=" => 2,
                "≡" => 3,
                _ => 1,
            })),
            Kind::Group => out.push(Unit::Group(x.text.clone(), group(&x.text)?.to_string(), x.count)),
            Kind::Element => out.push(match x.text.as_str() {
                "H" => Unit::H(x.count),
                "D" => Unit::Atom(1, 2, x.count),
                "T" => Unit::Atom(1, 3, x.count),
                "N" if x.count == 3 => Unit::Group("N3".into(), "N=[N+]=[N-]".into(), 1),
                s => Unit::Atom(elements::by_symbol(s)?, 0, x.count),
            }),
        }
        i += 1;
    }
    (!out.is_empty()).then_some(out)
}

/// Carbons given only by their number, from `i` on: "C2H5", "C6H5", "C6F5", "n-C8H17", and the ring
/// with its groups placed, "C6H4-4-OMe" or "4-MeOC6H4". The unit, None in it where the text leaves
/// the isomer open, and the index of what follows.
fn counted_carbons(t: &[LabelToken], i: usize) -> Option<(Option<Unit>, usize)> {
    let carbons = |k: usize| t.get(k).filter(|x| x.kind == Kind::Element && x.text == "C" && x.count > 1).map(|x| x.count);
    let unit = |from: usize, to: usize, smi: String| Some((Some(Unit::Group(written(&t[from..to]), smi, 1)), to));
    if t[i].kind == Kind::Place {
        let dash = usize::from(t.get(i + 1).is_some_and(|x| x.text == "-"));
        // "n-C8H17", "i-C3H7", "c-C6H11".
        if let ("n" | "i" | "s" | "t" | "c", Some(n)) = (t[i].text.as_str(), carbons(i + 1 + dash)) {
            let h = t.get(i + 2 + dash)?;
            return match alkyl(&t[i].text, n, h) {
                Some(smi) => unit(i, i + 3 + dash, smi),
                None => Some((None, t.len())),
            };
        }
        // "4-MeOC6H4": the groups stand between the places and the ring.
        let mut depth = 0;
        for k in i + 1 + dash..t.len() {
            match t[k].kind {
                Kind::Open => depth += 1,
                Kind::Close => depth -= 1,
                _ => {}
            }
            if depth == 0 && carbons(k) == Some(6) && is_el(t.get(k + 1), "H") {
                let left = t[k + 1].count;
                let inner = &t[i + 1 + dash..k];
                // "p-C6H4OMe": what follows the ring is the group.
                if inner.is_empty() {
                    return Some(match aryl(&t[i].text, left, &t[k + 2..], false) {
                        Some(smi) => (Some(Unit::Group(written(&t[i..]), smi, 1)), t.len()),
                        None => (None, t.len()),
                    });
                }
                return match aryl(&t[i].text, left, inner, true) {
                    Some(smi) => unit(i, k + 2, smi),
                    None => Some((None, t.len())),
                };
            }
        }
        return Some((None, t.len()));
    }
    let n = carbons(i)?;
    let Some(next) = t.get(i + 1).filter(|x| x.kind == Kind::Element) else { return Some((None, t.len())) };
    // "C8H17-n"
    if t.get(i + 2).is_some_and(|x| x.text == "-") && t.get(i + 3).is_some_and(|x| x.kind == Kind::Place && x.text == "n") {
        return match alkyl("n", n, next) {
            Some(smi) => unit(i, i + 4, smi),
            None => Some((None, t.len())),
        };
    }
    match (n, next.text.as_str(), next.count) {
        (2, "H", 5) => unit(i, i + 2, "CC".into()),
        (2, "F", 5) => unit(i, i + 2, "C(F)(F)C(F)(F)F".into()),
        (6, "H", 5) => unit(i, i + 2, "c1ccccc1".into()),
        (6, "F" | "Cl" | "Br", 5) => unit(i, i + 2, "c1c(X)c(X)c(X)c(X)c1X".replace('X', &next.text)),
        (6, "D", 5) => unit(i, i + 2, "c1c([2H])c([2H])c([2H])c([2H])c1[2H]".into()),
        (6, "H", left @ 1..=4) => {
            // "C6H4-4-OMe", "C6H4(4-OMe)", "C6H4OMe-4": to the end of this stretch.
            let rest = &t[i + 2..];
            let inner = match (rest.first().map(|x| x.kind), rest.last().map(|x| x.kind)) {
                (Some(Kind::Open), _) if closing(rest, 0) == Some(rest.len() - 1) && rest.last().is_some_and(|x| x.count == 1) => &rest[1..rest.len() - 1],
                (Some(Kind::Bond), _) => &rest[1..],
                _ => rest,
            };
            let placed = match (inner.first(), inner.last()) {
                (Some(p), _) if p.kind == Kind::Place && inner.get(1).is_some_and(|x| x.text == "-") => aryl(&p.text, left, &inner[2..], false),
                (_, Some(p)) if p.kind == Kind::Place && inner.len() > 2 && inner[inner.len() - 2].text == "-" => aryl(&p.text, left, &inner[..inner.len() - 2], false),
                _ => None,
            };
            Some(match placed {
                Some(smi) => (Some(Unit::Group(written(&t[i..]), smi, 1)), t.len()),
                None => (None, t.len()),
            })
        }
        _ => Some((None, t.len())),
    }
}

/// An alkyl group given by its kind and formula: "n", 8 and "H17".
fn alkyl(kind: &str, n: u32, h: &LabelToken) -> Option<String> {
    if h.kind != Kind::Element || !(2..=40).contains(&n) {
        return None;
    }
    let full = h.count == 2 * n + 1;
    Some(match (kind, n, h.text.as_str()) {
        ("n", _, "H") if full => "C".repeat(n as usize),
        ("n", _, "F") if full => format!("{}C(F)(F)F", "C(F)(F)".repeat(n as usize - 1)),
        ("i", 3, "H") if full => "C(C)C".into(),
        ("i", 4, "H") if full => "CC(C)C".into(),
        ("s", 4, "H") if full => "C(C)CC".into(),
        ("t", 4, "H") if full => "C(C)(C)C".into(),
        ("c", 3..=8, "H") if h.count == 2 * n - 1 => format!("C1{}C1", "C".repeat(n as usize - 2)),
        _ => return None,
    })
}

/// A benzene ring with groups at stated places: `places` "4", "3,5" or "p", `left` the hydrogens
/// that stay, `inner` the group with its count. `ends`: the group is written before the ring, its
/// bonded atom last ("4-MeOC6H4").
fn aryl(places: &str, left: u32, inner: &[LabelToken], ends: bool) -> Option<String> {
    let at: Vec<usize> = match places {
        "o" => vec![2],
        "m" => vec![3],
        "p" => vec![4],
        _ => places.split(',').map(|p| p.parse().ok()).collect::<Option<_>>()?,
    };
    if at.is_empty() || at.len() as u32 + left != 5 || at.iter().any(|p| !(2..=6).contains(p)) || (1..at.len()).any(|k| at[..k].contains(&at[k])) {
        return None;
    }
    // "(CF3)2", "Me3", "Cl2": the count belongs to the groups, one for each place.
    let (one, count): (Vec<LabelToken>, u32) = match inner {
        [x] if x.count > 1 && at.len() > 1 => (vec![LabelToken { count: 1, ..x.clone() }], x.count),
        [first, .., last] if first.kind == Kind::Open && closing(inner, 0) == Some(inner.len() - 1) => (inner[1..inner.len() - 1].to_vec(), last.count),
        _ => (inner.to_vec(), 1),
    };
    if count as usize != at.len() || one.is_empty() {
        return None;
    }
    let smi = best(&units(&one)?, Site::SINGLE, if ends { Way::Inward } else { Way::Outward })?.smiles;
    if smi.contains('.') {
        return None;
    }
    let mut s = "c1".to_string();
    for p in 2..=6 {
        s.push('c');
        if p == 6 {
            s.push('1');
        }
        if at.contains(&p) {
            s.push_str(&format!("({})", spare_ring_numbers(&smi)));
        }
    }
    Some(s)
}

/// A SMILES to be put inside a ring whose number is 1: its own ring numbers are raised past it.
fn spare_ring_numbers(smi: &str) -> String {
    let mut out = String::new();
    let mut inside = false;
    for c in smi.chars() {
        match c {
            '[' => inside = true,
            ']' => inside = false,
            '1'..='4' if !inside => {
                out.push((c as u8 + 5) as char);
                continue;
            }
            _ => {}
        }
        out.push(c);
    }
    out
}

// ---------------------------------------------------------------------------
// The units as atoms

#[derive(Clone, Debug, PartialEq)]
enum What {
    Atom(u8, u16),
    /// As written, and its atoms.
    Group(String, String),
    /// =N₂ of a diazo compound.
    Diazo,
}

#[derive(Clone, Debug)]
struct Node {
    what: What,
    h: u32,
    up: Option<usize>,
    /// The order written for the bond to `up` (0: none written).
    link: u8,
    /// The least order of that bond: "=O" standing beside its atom, not in the chain.
    least: u8,
}

/// Atoms put together so far.
#[derive(Clone, Debug, Default)]
struct Tree {
    nodes: Vec<Node>,
    /// The atom that takes what comes next.
    cur: Option<usize>,
    /// The atoms of a counted symbol ("O3" in "PO3Et2"), which may take what follows, one each.
    spread: Vec<usize>,
    /// The order written for the next bond.
    link: u8,
    /// The order written before the first atom: "(=O)".
    lead: u8,
    /// What stands before the first atom and belongs to it: "Me2" of "Me2N".
    wait: Vec<Wait>,
    cost: u32,
}

#[derive(Clone, Debug)]
enum Wait {
    H(u32),
    Kid(Tree, u32),
    /// Counted chalcogens: element, number, all of them double-bonded.
    Chalcogens(u8, u32, bool),
}

impl Tree {
    fn single(what: What) -> Tree {
        Tree { nodes: vec![Node { what, h: 0, up: None, link: 0, least: 1 }], cur: Some(0), ..Default::default() }
    }

    fn is_atom(&self, i: usize) -> Option<u8> {
        match self.nodes[i].what {
            What::Atom(z, _) => Some(z),
            _ => None,
        }
    }

    /// The next atom of the chain. What waited for a first atom goes on it.
    fn chain(&mut self, what: What) {
        let i = self.nodes.len();
        let link = std::mem::take(&mut self.link);
        self.nodes.push(Node { what, h: 0, up: self.cur, link, least: 1 });
        self.cur = Some(i);
        self.spread.clear();
        for w in std::mem::take(&mut self.wait) {
            match w {
                Wait::H(n) => self.nodes[i].h += n,
                Wait::Kid(t, n) => {
                    for _ in 0..n {
                        self.graft(i, &t);
                    }
                }
                Wait::Chalcogens(z, n, double) => {
                    if double && self.is_atom(i).is_some_and(|y| is_chalcogen(y) || y == 7) {
                        self.cost += 2;
                    }
                    for _ in 0..n {
                        self.leaf(i, What::Atom(z, 0), 0, if double { 2 } else { 1 });
                    }
                }
            }
        }
    }

    /// One more atom beside the chain.
    fn leaf(&mut self, to: usize, what: What, link: u8, least: u8) -> usize {
        self.nodes.push(Node { what, h: 0, up: Some(to), link, least });
        self.nodes.len() - 1
    }

    /// Put another tree on atom `to`; where its own last atom is now.
    fn graft(&mut self, to: usize, t: &Tree) -> Option<usize> {
        let base = self.nodes.len();
        for (k, n) in t.nodes.iter().enumerate() {
            let mut n = n.clone();
            if k == 0 {
                n.up = Some(to);
                n.link = t.lead;
                // "(O)" alone in its parentheses is =O (GR-2.3.5).
                if t.nodes.len() == 1 && n.h == 0 && t.lead == 0 && matches!(n.what, What::Atom(z, _) if is_chalcogen(z)) {
                    n.least = 2;
                }
            } else {
                n.up = n.up.map(|u| u + base);
            }
            self.nodes.push(n);
        }
        self.cost += t.cost;
        t.cur.map(|c| c + base)
    }

    /// The same atoms seen from the last one: its bond outwards is the label's.
    fn from_the_end(&self) -> Option<Tree> {
        let e = self.cur?;
        let mut path = vec![e];
        while let Some(u) = self.nodes[*path.last().unwrap()].up {
            path.push(u);
        }
        let mut t = self.clone();
        for w in path.windows(2) {
            let (a, b) = (w[0], w[1]);
            t.nodes[b].up = Some(a);
            t.nodes[b].link = self.nodes[a].link;
            t.nodes[b].least = self.nodes[a].least;
        }
        t.nodes[e].up = None;
        t.nodes[e].link = 0;
        t.nodes[e].least = 1;
        // The first atom of a tree is the bonded one.
        let mut order: Vec<usize> = vec![e];
        order.extend((0..t.nodes.len()).filter(|&k| k != e));
        let place: HashMap<usize, usize> = order.iter().enumerate().map(|(k, &o)| (o, k)).collect();
        t.nodes = order.iter().map(|&o| Node { up: t.nodes[o].up.map(|u| place[&u]), ..t.nodes[o].clone() }).collect();
        t.cur = Some(0);
        t.spread.clear();
        t.lead = 0;
        Some(t)
    }

    /// Whether an atom of the chain has all the bonds it usually has.
    fn filled(&self, i: usize) -> bool {
        let n = &self.nodes[i];
        if n.up.is_none() {
            return false;
        }
        let usual = match self.is_atom(i) {
            Some(6 | 14 | 32 | 50) => 4,
            Some(7 | 5) => 3,
            Some(8) => 2,
            // (Only thiols and phosphanes: their atoms may take more.)
            Some(16 | 34 | 52) if n.h > 0 => 2,
            Some(15 | 33) if n.h > 0 => 3,
            Some(_) => return false,
            None => return true,
        };
        let below: u32 = self.nodes.iter().filter(|x| x.up == Some(i)).map(|x| x.link.max(x.least) as u32).sum();
        n.h + below + n.link.max(n.least) as u32 >= usual
    }

    /// Whether an atom already has more bonds than it can have.
    fn overfull(&self) -> bool {
        let mut used: Vec<u32> = self.nodes.iter().map(|n| n.h).collect();
        for n in &self.nodes {
            if let Some(u) = n.up {
                used[u] += n.link.max(n.least) as u32;
            }
        }
        self.nodes.iter().enumerate().any(|(i, n)| {
            let up = if n.up.is_some() { n.link.max(n.least) as u32 } else { 0 };
            let most = match n.what {
                What::Atom(z, _) => match z {
                    1 | 9 => 1,
                    6 | 14 | 32 | 50 | 82 => 4,
                    7 => 5,
                    5 | 13 => 5,
                    8 => 3,
                    12 | 30 | 48 | 80 => 2,
                    _ if is_alkali(z) => 1,
                    _ => 7,
                },
                What::Group(..) => 1,
                What::Diazo => 2,
            };
            used[i] + up > most
        })
    }
}

#[derive(Clone, Copy, PartialEq)]
enum Way {
    /// Read outwards from the bond, the bonded atom first: "OCH3".
    Outward,
    /// Written towards the bond, the bonded atom last: "CH3O", "H3CO".
    Inward,
}

const MOST_TREES: usize = 500;

/// The atoms a row of units may stand for, the first one bonded (`Outward`) or the last one. `turned`:
/// the units have been put in reverse order, and what stands in parentheses is written towards its
/// bond.
fn grow(us: &[Unit], way: Way, turned: bool) -> Vec<Tree> {
    let mut all = vec![Tree::default()];
    for (k, u) in us.iter().enumerate() {
        let last = k + 1 == us.len();
        let mut next: Vec<Tree> = Vec::new();
        for t in &all {
            step(t, u, last, turned, &mut next);
        }
        // Read outwards, the first symbol is the bonded atom.
        if way == Way::Outward && k == 0 {
            next.retain(|t| t.cur.is_some() || t.lead != 0);
        }
        next.retain(|t| !t.overfull());
        // An atom that has all its bonds hands on to the one before it: "CHOHCH3".
        for i in 0..next.len() {
            let mut t = next[i].clone();
            while let Some(c) = t.cur.filter(|&c| t.link == 0 && t.filled(c)) {
                t.cur = t.nodes[c].up;
                t.spread.clear();
                next.push(t.clone());
            }
        }
        if next.is_empty() || next.len() > MOST_TREES {
            return Vec::new();
        }
        all = next;
    }
    all.retain(|t| t.cur.is_some() && t.wait.is_empty() && t.link == 0);
    all
}

/// Units in the opposite order, a written bond staying between the same two.
fn turned(us: &[Unit]) -> Vec<Unit> {
    us.iter().rev().cloned().collect()
}

/// The trees of what stands in parentheses, by where its bond is.
fn nested(inner: &[Unit], inward: bool) -> Vec<Tree> {
    if !inward {
        return grow(inner, Way::Outward, false);
    }
    let mut v: Vec<Tree> = grow(inner, Way::Inward, false).iter().filter_map(Tree::from_the_end).collect();
    v.extend(grow(&turned(inner), Way::Inward, true));
    v
}

fn step(t: &Tree, u: &Unit, last: bool, inward: bool, out: &mut Vec<Tree>) {
    let mut add = |f: &dyn Fn(&mut Tree)| {
        let mut x = t.clone();
        f(&mut x);
        out.push(x);
    };
    match u {
        Unit::Bond(o) => {
            if t.link != 0 {
                return;
            }
            if t.cur.is_none() && t.nodes.is_empty() && t.wait.is_empty() {
                if t.lead == 0 {
                    add(&|x| x.lead = *o);
                }
            } else if t.cur.is_some() {
                add(&|x| x.link = *o);
            } else if *o == 1 {
                // "Me-O": a hyphen that says nothing new.
                add(&|_| {});
            }
        }
        Unit::H(n) => match t.cur {
            None => {
                if !last {
                    add(&|x| x.wait.push(Wait::H(*n)));
                }
            }
            Some(c) => {
                if t.link != 0 {
                    return;
                }
                for k in 0..=(*n as usize).min(t.spread.len()) {
                    let rest = *n - k as u32;
                    if rest > 0 && t.is_atom(c).is_none() {
                        continue;
                    }
                    add(&|x| {
                        for s in x.spread.drain(..k).collect::<Vec<_>>() {
                            x.nodes[s].h += 1;
                        }
                        x.nodes[c].h += rest;
                    });
                }
            }
        },
        Unit::Group(text, smi, n) => {
            let what = What::Group(text.clone(), smi.clone());
            match t.cur {
                None => {
                    if !last {
                        add(&|x| x.wait.push(Wait::Kid(Tree::single(what.clone()), *n)));
                    }
                    if *n == 1 && t.wait.is_empty() {
                        add(&|x| x.chain(what.clone()));
                    }
                }
                Some(c) => kids(t, c, &[Tree::single(what)], *n, false, out),
            }
        }
        Unit::Nested(inner, n) => match t.cur {
            None => {
                for s in nested(inner, true).into_iter().chain(nested(inner, false)) {
                    if !last {
                        add(&|x| x.wait.push(Wait::Kid(s.clone(), *n)));
                    }
                }
                // "(CH2)3OH": the chain begins in the parentheses.
                if t.wait.is_empty() && t.lead == 0 && *n > 1 {
                    for s in if inward { grow(&turned(inner), Way::Inward, true) } else { grow(inner, Way::Inward, false) } {
                        if s.lead != 0 || *n > 60 {
                            continue;
                        }
                        let mut x = s.clone();
                        let mut fine = true;
                        for _ in 1..*n {
                            let Some(c) = x.cur else {
                                fine = false;
                                break;
                            };
                            x.cur = x.graft(c, &s);
                        }
                        x.spread.clear();
                        if fine {
                            out.push(x);
                        }
                    }
                }
            }
            Some(c) => kids(t, c, &nested(inner, inward), *n, *n > 1, out),
        },
        Unit::Atom(z, mass, n) => atoms(t, *z, *mass, *n, last, out),
    }
}

/// Groups that follow atom `c`: all on it; one on each atom of the counted symbol before them; or,
/// for a repeated piece with two free bonds, one after the other ("O(CH2)2OH").
fn kids(t: &Tree, c: usize, ways: &[Tree], n: u32, chained: bool, out: &mut Vec<Tree>) {
    if t.link > 1 && n > 1 || n > 60 {
        return;
    }
    for s in ways {
        // A bond written before the group is the group's.
        let mut s = s.clone();
        if t.link != 0 {
            if s.lead != 0 {
                continue;
            }
            s.lead = t.link;
        }
        let mut x = t.clone();
        x.link = 0;
        if n <= 7 {
            let mut a = x.clone();
            for _ in 0..n {
                a.graft(c, &s);
            }
            out.push(a);
        }
        if n as usize <= t.spread.len() && t.link == 0 {
            let mut a = x.clone();
            // "SO2" followed by a group is a sulfone (GR-2.3.4); followed by a metal ion, a sulfinate.
            if a.spread.len() == 2 && a.is_atom(c).is_some_and(is_chalcogen) && !s.is_atom(0).is_some_and(is_alkali) {
                a.cost += 2;
            }
            for k in a.spread.drain(..n as usize).collect::<Vec<_>>() {
                a.graft(k, &s);
            }
            out.push(a);
        }
        if chained && s.lead <= 1 {
            let mut a = x;
            a.spread.clear();
            for _ in 0..n {
                let Some(e) = a.cur else { break };
                a.cur = a.graft(e, &s);
            }
            out.push(a);
        }
    }
}

fn atoms(t: &Tree, z: u8, mass: u16, n: u32, last: bool, out: &mut Vec<Tree>) {
    let what = What::Atom(z, mass);
    let mut add = |f: &dyn Fn(&mut Tree)| {
        let mut x = t.clone();
        f(&mut x);
        out.push(x);
    };
    if is_halogen(z) || z == 1 || is_alkali(z) {
        match t.cur {
            None => {
                if !last && n <= 7 {
                    add(&|x| x.wait.push(Wait::Kid(Tree::single(what.clone()), n)));
                }
                // Chlorine, bromine and iodine as the central atom: "ClO3", "I(OAc)2".
                if n == 1 && is_halogen(z) {
                    add(&|x| {
                        x.cost += 1;
                        x.chain(what.clone());
                    });
                }
            }
            Some(c) => {
                if t.link <= 1 {
                    kids(t, c, &[Tree::single(what.clone())], n, false, out);
                }
                if n == 1 && matches!(z, 17 | 35 | 53) && !last {
                    let mut x = t.clone();
                    x.cost += 1;
                    x.chain(what);
                    out.push(x);
                }
            }
        }
        return;
    }
    if is_chalcogen(z) {
        // Atoms that hold a =O beside the chain.
        let holds = |c: usize| t.is_atom(c).is_some_and(|z| matches!(z, 6 | 7 | 15 | 16 | 17 | 33 | 34 | 35 | 51 | 52 | 53));
        match (t.cur, n) {
            (_, 1) => {
                if let Some(c) = t.cur.filter(|&c| holds(c) && t.link != 1) {
                    add(&|x| {
                        x.link = 0;
                        x.leaf(c, what.clone(), 0, 2);
                        x.spread.clear();
                    });
                }
                add(&|x| {
                    // "SOMe" is a sulfoxide rather than a sulfenate, "POPh" a phosphane oxide.
                    if z == 8 && !last && x.cur.is_some_and(|c| x.is_atom(c).is_some_and(|y| is_chalcogen(y) && y != 8 || matches!(y, 15 | 33))) {
                        x.cost += 2;
                    }
                    x.chain(what.clone());
                });
            }
            (None, _) if !last && n <= 4 => {
                add(&|x| x.wait.push(Wait::Chalcogens(z, n, false)));
                // "O2CMe": the first oxygen is the bonded one.
                if t.wait.is_empty() {
                    add(&|x| {
                        x.chain(what.clone());
                        x.wait.push(Wait::Chalcogens(z, n - 1, true));
                    });
                }
            }
            (Some(c), _) if n <= 4 && t.link == 0 => {
                add(&|x| {
                    x.spread.clear();
                    for _ in 0..n {
                        let k = x.leaf(c, what.clone(), 0, 1);
                        x.spread.push(k);
                    }
                });
                add(&|x| {
                    for _ in 1..n {
                        x.leaf(c, what.clone(), 0, 2);
                    }
                    if n == 2 && x.is_atom(c).is_some_and(is_chalcogen) {
                        x.cost += 2;
                    }
                    x.chain(what.clone());
                });
                // A peroxide: "CH2O2H".
                if n == 2 && !last {
                    add(&|x| {
                        x.cost += 2;
                        x.chain(what.clone());
                        x.chain(what.clone());
                    });
                }
            }
            _ => {}
        }
        return;
    }
    if z == 7 {
        match n {
            1 => {
                add(&|x| x.chain(what.clone()));
                // The =NH or ≡N beside the chain: "CNHNH2".
                if let Some(c) = t.cur.filter(|&c| t.is_atom(c).is_some_and(|y| matches!(y, 6 | 16)) && t.link != 1 && !last) {
                    add(&|x| {
                        x.link = 0;
                        x.cost += 1;
                        let k = x.leaf(c, what.clone(), 0, 2);
                        x.spread = vec![k];
                    });
                }
            }
            2 => {
                if let Some(c) = t.cur.filter(|_| t.link != 1) {
                    add(&|x| {
                        x.link = 0;
                        x.leaf(c, What::Diazo, 0, 2);
                        x.spread.clear();
                    });
                } else if t.cur.is_none() && last && t.wait.is_empty() {
                    add(&|x| x.chain(What::Diazo));
                }
                add(&|x| {
                    x.chain(what.clone());
                    x.chain(what.clone());
                });
            }
            _ => {}
        }
        return;
    }
    if n == 1 && matches!(z, 5 | 6 | 12 | 13 | 14 | 15 | 30 | 32 | 33 | 48 | 50 | 51 | 80 | 82 | 83) {
        add(&|x| {
            // Rarer elements give way: "BiPr2" is B(iPr)2.
            if matches!(z, 51 | 83 | 82) {
                x.cost += 1;
            }
            x.chain(what.clone());
        });
    }
}

// ---------------------------------------------------------------------------
// The bond orders

/// The numbers of bonds an atom of this element may have with this charge, each with how unusual
/// it is.
fn bonding(z: u8, charge: i8) -> &'static [(u32, u32)] {
    match (z, charge) {
        (1, 0) => &[(1, 0)],
        (6, 0) | (14, 0) | (32, 0) | (50, 0) | (82, 0) => &[(4, 0)],
        (7, 0) => &[(3, 0), (5, 1)],
        (8, 0) => &[(2, 0)],
        (16, 0) | (34, 0) | (52, 0) => &[(2, 0), (4, 0), (6, 0)],
        (15, 0) | (33, 0) | (51, 0) | (83, 0) => &[(3, 0), (5, 0)],
        (5, 0) | (13, 0) => &[(3, 0)],
        (9, 0) => &[(1, 0)],
        (17, 0) | (35, 0) | (53, 0) => &[(1, 0), (3, 1), (5, 1), (7, 1)],
        (12, 0) | (30, 0) | (48, 0) | (80, 0) => &[(2, 0)],
        (z, 0) if is_alkali(z) => &[(1, 0)],
        (8, -1) | (16, -1) | (34, -1) | (52, -1) => &[(1, 0)],
        (7, -1) => &[(2, 3)],
        (6, -1) => &[(3, 6)],
        (5, -1) | (13, -1) => &[(4, 0)],
        // Hexafluorophosphate and its like.
        (15, -1) | (33, -1) | (51, -1) => &[(6, 0)],
        (14, -2) => &[(6, 0)],
        (7, 1) | (15, 1) | (33, 1) => &[(4, 0)],
        (16, 1) | (34, 1) | (52, 1) => &[(3, 0), (5, 1)],
        (8, 1) => &[(3, 3)],
        (53, 1) => &[(2, 1)],
        _ => &[],
    }
}

/// One way to give a node and what hangs on it their bond orders and charges.
#[derive(Clone, Debug)]
struct Fit {
    up: u8,
    charge: i8,
    cost: u32,
    /// Node, order of its bond upwards, its own charge.
    set: Vec<(usize, u8, i8)>,
}

fn fits(t: &Tree, kids: &[Vec<usize>], i: usize, site: Site) -> Vec<Fit> {
    let n = &t.nodes[i];
    let root = n.up.is_none();
    let upward = |rest: u32| -> bool {
        if root {
            rest == site.bonds as u32
        } else {
            (1..=3).contains(&rest) && rest >= n.least as u32 && (n.link == 0 || n.link as u32 == rest)
        }
    };
    let (z, h) = match &n.what {
        What::Atom(z, _) => (*z, n.h),
        What::Group(..) | What::Diazo => {
            let rest = if n.what == What::Diazo { 2 } else { 1 };
            return if n.h == 0 && kids[i].is_empty() && upward(rest) { vec![Fit { up: rest as u8, charge: 0, cost: 0, set: vec![(i, rest as u8, 0)] }] } else { vec![] };
        }
    };
    // All the ways of what hangs on it.
    let mut rows = vec![Fit { up: 0, charge: 0, cost: 0, set: vec![] }];
    // A counter-ion beside a borate or its like ("BF3K") is no bond of it.
    let mut counter = 0;
    for &k in &kids[i] {
        if matches!(z, 5 | 13) && t.is_atom(k).is_some_and(is_alkali) {
            counter += 1;
            continue;
        }
        let ways = fits(t, kids, k, site);
        let mut next = Vec::new();
        // "CHCH2", "NCH2": a double bond between two of a chain is mostly written; not so that to a
        // lone O, S or N, nor that of an isocyanate.
        let end = |k: usize| kids[k].is_empty() && t.nodes[k].h == 0 && t.is_atom(k).is_some_and(|y| y == 7 || is_chalcogen(y));
        let cumulated = z == 7 && kids[k].iter().any(|&o| end(o) && t.is_atom(o) != Some(7));
        let unsaid = t.nodes[k].link == 0 && t.nodes[k].least < 2 && !end(k) && !cumulated && t.nodes[k].what != What::Diazo;
        // "SSMe" is a disulfide, not a sulfur atom with another one on it.
        let sulfur_on_sulfur = is_chalcogen(z) && z != 8 && t.is_atom(k).is_some_and(|y| is_chalcogen(y) && y != 8) && t.nodes[k].link == 0;
        let triple = matches!(z, 6 | 7 | 15) && t.is_atom(k).is_some_and(|y| matches!(y, 6 | 7 | 15));
        for r in &rows {
            for w in ways.iter().filter(|w| w.up < 3 || triple) {
                let mut set = r.set.clone();
                set.extend(w.set.iter().copied());
                next.push(Fit { up: r.up + w.up, charge: r.charge + w.charge, cost: r.cost + w.cost + u32::from(unsaid && w.up > 1) + 3 * u32::from(sulfur_on_sulfur && w.up > 1), set });
            }
        }
        rows = next;
        if rows.is_empty() || rows.len() > 4000 {
            return vec![];
        }
    }
    let far = if site.right > 0 && t.cur == Some(i) { site.right as u32 } else { 0 };
    let charges: &[i8] = if site.charge > 0 { &[0, 1] } else if site.charge < 0 { &[0, -1] } else { &[0] };
    let mut out: Vec<Fit> = Vec::new();
    for r in &rows {
        if r.charge.abs() > site.charge.abs() {
            continue;
        }
        let sum = r.up as u32 + h + far;
        for &q in charges {
            if counter > 0 && q != 0 || counter > 1 {
                continue;
            }
            for &(w, dear) in bonding(z, if counter > 0 { -1 } else { q }) {
                if w < sum {
                    continue;
                }
                // Six bonds on an ion are for halides: hexafluorophosphate.
                if w == 6 && q < 0 && !kids[i].iter().all(|&k| t.is_atom(k).is_some_and(is_halogen)) {
                    continue;
                }
                let mut rest = w - sum;
                let mut cost = r.cost + dear;
                // The oxygen of an N-oxide or nitro group is what lets nitrogen have five.
                if z == 7 && w == 5 && !kids[i].iter().any(|&k| oxide(t, kids, k, &r.set)) {
                    continue;
                }
                // Hydrogen on sulfur(IV) or (VI), or a metal ion on it, is not what is meant.
                if is_chalcogen(z) && w > 2 && q == 0 && (h > 0 || kids[i].iter().any(|&k| t.is_atom(k).is_some_and(is_alkali))) {
                    continue;
                }
                // More than the usual bonds without a double bond is for halides: "SF5", but
                // "SnBu3" is tin.
                let highest = if is_chalcogen(z) { 2 } else { 3 };
                if (is_chalcogen(z) || matches!(z, 15 | 33 | 51)) && w > highest && q == 0 {
                    let multiple = kids[i].iter().any(|k| r.set.iter().any(|x| x.0 == *k && x.1 > 1));
                    let halide = !kids[i].is_empty() && kids[i].iter().all(|&k| t.is_atom(k).is_some_and(is_halogen)) && h == 0;
                    if !multiple && !halide {
                        cost += if rest >= 2 { 1 } else { 3 };
                    }
                }
                // A lone pair given to a metal is one bond more.
                if root && site.metal && rest + 1 == site.bonds as u32 && matches!(z, 7 | 8 | 15 | 16 | 33 | 34 | 51 | 52) && w <= 3 && q == 0 {
                    rest += 1;
                    cost += 1;
                }
                if !upward(rest) {
                    continue;
                }
                let mut set = r.set.clone();
                set.push((i, rest as u8, if counter > 0 { -1 } else { q }));
                out.push(Fit { up: rest as u8, charge: r.charge + q, cost, set });
            }
        }
    }
    out
}

/// Whether node `k` is a =O with nothing on it.
fn oxide(t: &Tree, kids: &[Vec<usize>], k: usize, set: &[(usize, u8, i8)]) -> bool {
    kids[k].is_empty() && t.nodes[k].h == 0 && t.is_atom(k) == Some(8) && set.iter().any(|x| x.0 == k && x.1 == 2)
}

/// A label's atoms with everything decided.
#[derive(Clone, Debug)]
struct Found {
    cost: u32,
    smiles: String,
    /// The atom of the second bond, counted as the SMILES has them.
    end: Option<usize>,
    hydrogens: Vec<Option<u8>>,
    /// The label written outwards.
    text: String,
    /// Which way to take the text apart gave it.
    split: usize,
    /// It was written towards its bond.
    inward: bool,
}

struct Writer<'a> {
    t: &'a Tree,
    kids: &'a [Vec<usize>],
    order: HashMap<usize, u8>,
    charge: HashMap<usize, i8>,
    out: String,
    hydrogens: Vec<Option<u8>>,
    /// Ions that stand apart.
    apart: Vec<u8>,
    end: Option<usize>,
}

impl Writer<'_> {
    fn node(&mut self, i: usize, first: bool) {
        let n = &self.t.nodes[i];
        let up = self.order[&i];
        if !first {
            self.out.push_str(match up {
                2 => "=",
                3 => "#",
                _ => "",
            });
        }
        let (z, mass) = match &n.what {
            What::Group(_, smi) => {
                self.out.push_str(smi);
                self.hydrogens.extend(std::iter::repeat_n(None, atoms_in(smi)));
                return;
            }
            What::Diazo => {
                self.out.push_str("[N+]=[N-]");
                self.hydrogens.extend([None, None]);
                return;
            }
            What::Atom(z, mass) => (*z, *mass),
        };
        let mut q = self.charge[&i];
        // Nitrogen with five bonds is written with charges, one =O as –O⁻.
        let sum: u32 = self.kids[i].iter().map(|k| self.order.get(k).copied().unwrap_or(0) as u32).sum::<u32>() + n.h + up as u32;
        let mut opened = None;
        if z == 7 && sum == 5 && q == 0 {
            q = 1;
            opened = self.kids[i].iter().copied().rfind(|&k| self.t.is_atom(k) == Some(8) && self.kids[k].is_empty() && self.t.nodes[k].h == 0 && self.order[&k] == 2);
        }
        // Oxygen, sulfur or nitrogen on an alkali metal is an ion.
        let ionic: Vec<usize> = self.kids[i].iter().copied().filter(|&k| self.t.is_atom(k).is_some_and(is_alkali) && !matches!(z, 6 | 14 | 32 | 50)).collect();
        for &k in &ionic {
            self.apart.push(self.t.is_atom(k).unwrap());
            if !matches!(z, 5 | 13) {
                q -= 1;
            }
        }
        if self.t.cur == Some(i) {
            self.end = Some(self.hydrogens.len());
        }
        let sym = elements::symbol(z);
        let organic = matches!(z, 5 | 6 | 7 | 8 | 9 | 15 | 16 | 17 | 35 | 53);
        // Above the lowest usual number the hydrogens have to be stated.
        let plain = organic && mass == 0 && q == 0 && (n.h == 0 || matches!(z, 5 | 6 | 7 | 8) || (z == 16 && sum == 2) || (z == 15 && sum == 3));
        if plain {
            self.out.push_str(sym);
        } else {
            self.out.push('[');
            if mass != 0 {
                self.out.push_str(&mass.to_string());
            }
            self.out.push_str(sym);
            if n.h > 0 {
                self.out.push('H');
                if n.h > 1 {
                    self.out.push_str(&n.h.to_string());
                }
            }
            match q {
                0 => {}
                1 => self.out.push('+'),
                -1 => self.out.push('-'),
                q => self.out.push_str(&format!("{q:+}")),
            }
            self.out.push(']');
        }
        self.hydrogens.push(Some(n.h as u8));
        let bonded: Vec<usize> = self.kids[i].iter().copied().filter(|k| !ionic.contains(k)).collect();
        for (k, &c) in bonded.iter().enumerate() {
            let branch = k + 1 < bonded.len();
            if branch {
                self.out.push('(');
            }
            if Some(c) == opened {
                self.out.push_str("[O-]");
                self.hydrogens.push(Some(0));
            } else {
                self.node(c, false);
            }
            if branch {
                self.out.push(')');
            }
        }
    }
}

/// Atoms in a SMILES of this file's kind.
fn atoms_in(smi: &str) -> usize {
    let mut n = 0;
    let mut inside = false;
    for c in smi.chars() {
        match c {
            '[' => {
                inside = true;
                n += 1;
            }
            ']' => inside = false,
            // (The second letters are "l" and "r".)
            'B' | 'C' | 'N' | 'O' | 'P' | 'S' | 'F' | 'I' | 'c' | 'n' | 'o' | 's' if !inside => n += 1,
            _ => {}
        }
    }
    n
}

/// A structure told from another by this text, whatever order its parts were written in.
fn key(t: &Tree, kids: &[Vec<usize>], order: &HashMap<usize, u8>, charge: &HashMap<usize, i8>, i: usize) -> String {
    let n = &t.nodes[i];
    let own = match &n.what {
        What::Atom(z, m) => format!("{z}.{m}.{}.{}", n.h, charge.get(&i).copied().unwrap_or(0)),
        What::Group(_, s) => s.clone(),
        What::Diazo => "N2".into(),
    };
    let mut below: Vec<String> = kids[i].iter().map(|&k| key(t, kids, order, charge, k)).collect();
    below.sort();
    format!("{}{own}({})", order.get(&i).copied().unwrap_or(0), below.join(","))
}

/// The one reading of these units that fits the site best. None where nothing fits, or two
/// different structures do so equally well.
fn best(us: &[Unit], site: Site, way: Way) -> Option<Found> {
    let mut all: BTreeMap<String, Found> = BTreeMap::new();
    collect(us, site, way, 0, &mut all);
    choose(all, site)
}

fn choose(all: BTreeMap<String, Found>, site: Site) -> Option<Found> {
    let least = all.values().map(|f| f.cost).min()?;
    let mut it = all.into_values().filter(|f| f.cost == least);
    let one = it.next()?;
    // In a compound of its own it makes no difference which atom is written first.
    let whole = |f: &Found| crate::formats::parse_smiles(&f.smiles).ok();
    it.all(|f| site.bonds == 0 && matches!((whole(&one), whole(&f)), (Some(a), Some(b)) if crate::names::same_structure(&a, &b))).then_some(one)
}

fn collect(us: &[Unit], site: Site, way: Way, split: usize, all: &mut BTreeMap<String, Found>) {
    let trees = nested(us, way == Way::Inward);
    for t in &trees {
        if t.lead != 0 && t.lead != site.bonds {
            continue;
        }
        // A label between two others needs two ends.
        if site.right > 0 && t.cur == Some(0) {
            continue;
        }
        let mut kids: Vec<Vec<usize>> = vec![Vec::new(); t.nodes.len()];
        for (k, n) in t.nodes.iter().enumerate() {
            if let Some(u) = n.up {
                kids[u].push(k);
            }
        }
        for f in fits(t, &kids, 0, site) {
            if f.charge != site.charge {
                continue;
            }
            let order: HashMap<usize, u8> = f.set.iter().map(|x| (x.0, x.1)).collect();
            let charge: HashMap<usize, i8> = f.set.iter().map(|x| (x.0, x.2)).collect();
            let cost = f.cost + t.cost;
            let k = key(t, &kids, &order, &charge, 0);
            if all.get(&k).is_some_and(|o| o.cost <= cost) {
                continue;
            }
            let text = text_of(t, &kids, &order, 0);
            let mut w = Writer { t, kids: &kids, order, charge, out: String::new(), hydrogens: Vec::new(), apart: Vec::new(), end: None };
            w.node(0, true);
            for z in &w.apart {
                w.out.push_str(&format!(".[{}+]", elements::symbol(*z)));
            }
            all.insert(k, Found { cost, smiles: w.out, end: w.end.filter(|_| site.right > 0), hydrogens: w.hydrogens, text, split, inward: way == Way::Inward });
        }
    }
}

/// The label of a structure, written outwards from its bond.
fn text_of(t: &Tree, kids: &[Vec<usize>], order: &HashMap<usize, u8>, i: usize) -> String {
    let n = &t.nodes[i];
    let counted = |s: &str, k: usize| if k > 1 { format!("{s}{k}") } else { s.to_string() };
    let (z, mut s) = match &n.what {
        What::Group(text, _) => return text.clone(),
        What::Diazo => return "N2".into(),
        What::Atom(1, 2) => return "D".into(),
        What::Atom(1, _) => return "T".into(),
        What::Atom(z, _) => (*z, elements::symbol(*z).to_string()),
    };
    if n.h > 0 {
        s.push_str(&counted("H", n.h as usize));
    }
    let bare = |k: usize| kids[k].is_empty() && t.nodes[k].h == 0 && t.is_atom(k).is_some();
    // =O and =S beside the chain, then single atoms, then named groups, then the rest.
    let mut rest: Vec<usize> = kids[i].clone();
    let mut doubles: BTreeMap<u8, usize> = BTreeMap::new();
    rest.retain(|&k| {
        let beside = bare(k) && t.is_atom(k).is_some_and(is_chalcogen) && order.get(&k) == Some(&2);
        if beside {
            *doubles.entry(t.is_atom(k).unwrap()).or_default() += 1;
        }
        !beside
    });
    for (o, k) in doubles {
        // "CO2Me", "SO3H": the oxygen in the chain is counted with them.
        let chained: Vec<usize> = rest.iter().copied().filter(|&r| t.is_atom(r) == Some(o)).collect();
        if chained.len() == 1 && rest.len() == 1 && (z == 6 || k > 1) {
            let c = chained[0];
            s.push_str(&counted(elements::symbol(o), k + 1));
            let tail = text_of(t, kids, order, c);
            s.push_str(&tail[elements::symbol(o).len()..]);
            return s;
        }
        if z == 6 || z == 7 || (is_chalcogen(z) && k == 2) {
            s.push_str(&counted(elements::symbol(o), k));
        } else {
            s.push_str(&counted(&format!("({})", elements::symbol(o)), k));
        }
    }
    let texts: Vec<(usize, String)> = rest.iter().map(|&k| (k, text_of(t, kids, order, k))).collect();
    let simple = |k: usize| bare(k) && t.is_atom(k) != Some(7) || matches!(t.nodes[k].what, What::Group(..));
    let mut done: Vec<String> = Vec::new();
    let (first, second): (Vec<_>, Vec<_>) = texts.iter().partition(|x| simple(x.0));
    let list: Vec<&(usize, String)> = first.into_iter().chain(second).collect();
    for (at, (k, x)) in list.iter().enumerate() {
        if done.contains(x) {
            continue;
        }
        done.push(x.clone());
        let many = list.iter().filter(|y| y.1 == *x).count();
        let bond = match order.get(k) {
            Some(2) if *x != "N2" => "=",
            Some(3) if t.is_atom(*k) != Some(7) => "≡",
            _ => "",
        };
        let last = list[at..].iter().all(|y| y.1 == *x);
        if simple(*k) && bond.is_empty() {
            s.push_str(&counted(x, many));
        } else if last && many == 1 {
            s.push_str(bond);
            s.push_str(x);
        } else {
            s.push_str(&counted(&format!("({bond}{x})"), many));
        }
    }
    s
}

// ---------------------------------------------------------------------------
// What the rest of the program asks

thread_local! {
    static FOUND: RefCell<HashMap<(String, Site), Option<Rc<Found>>>> = RefCell::new(HashMap::new());
    static READ: RefCell<HashMap<(String, Site), Option<Rc<Reading>>>> = RefCell::new(HashMap::new());
}

/// Entries kept of labels already read.
const MOST_KEPT: usize = 4096;

/// The most atoms besides hydrogen, a group taken for one, with which a label is written out as a
/// structure: "BF41000" would keep the app busy for minutes.
const MOST_ATOMS: u64 = 1_000;

/// How many atoms besides hydrogen a label stands for, a group taken for one.
fn heavy(t: &[LabelToken]) -> u64 {
    let mut level = vec![0u64];
    for x in t {
        let n = match x.kind {
            Kind::Open => {
                level.push(0);
                continue;
            }
            Kind::Close if level.len() > 1 => level.pop().unwrap_or(0),
            Kind::Element if !matches!(x.text.as_str(), "H" | "D" | "T") => 1,
            Kind::Group => 1,
            _ => continue,
        };
        if let Some(l) = level.last_mut() {
            *l = l.saturating_add(n.saturating_mul(x.count as u64));
        }
    }
    level.iter().fold(0, |a, b| a.saturating_add(*b))
}

/// The reading of a label (already plain): outwards, and only where nothing comes of that towards
/// its bond.
fn found(label: &str, site: Site) -> Option<Rc<Found>> {
    let k = (label.to_string(), site);
    if let Some(f) = FOUND.with(|m| m.borrow().get(&k).cloned()) {
        return f;
    }
    let mut out = None;
    if site.metal && site.right == 0 && site.charge == 0 && site.bonds == 1 {
        // Ligands: carbon monoxide, and those with a name of their own.
        let named = LIGANDS.iter().find(|l| l.0.contains(&label)).map(|l| l.1).or((matches!(label, "CO" | "OC")).then_some("C#O"));
        if let Some(smi) = named {
            let text = if label == "OC" { "CO" } else { label };
            out = Some(Found { cost: 0, smiles: smi.into(), end: None, hydrogens: vec![None; atoms_in(smi)], text: text.into(), split: 0, inward: label == "OC" });
        }
    }
    // An isocyanide needs charges no counting of bonds gives, and so do an azide and a trihalide
    // as ions of their own. "O2N" is a nitro group.
    let alone = Site { bonds: 0, right: 0, charge: -1, metal: false };
    let odd = match label {
        "NC" if site == Site::SINGLE => Some("[N+]#[C-]"),
        "O2N" if site == Site::SINGLE => Some("[N+](=O)[O-]"),
        "CNO" if site == Site::SINGLE => Some("C#[N+][O-]"),
        "NO2" if site == alone => Some("N(=O)[O-]"),
        "N3" if site == alone => Some("[N-]=[N+]=[N-]"),
        "I3" if site == alone => Some("[I-](I)I"),
        "Br3" if site == alone => Some("[Br-](Br)Br"),
        _ => None,
    };
    if let Some(smi) = odd {
        let text = if label == "O2N" { "NO2" } else { label };
        out = Some(Found { cost: 0, smiles: smi.into(), end: None, hydrogens: vec![Some(0); atoms_in(smi)], text: text.into(), split: 0, inward: text != label });
    }
    let texts: Vec<Vec<LabelToken>> = splits(label).into_iter().filter(|t| heavy(t) <= MOST_ATOMS).collect();
    if out.is_none() && site.bonds == 0 {
        // The oxygens of an acid take its hydrogens: "HSO4".
        out = texts.iter().find_map(|t| acid(t)).and_then(|t| best(&units(&t)?, site, Way::Outward));
    }
    if out.is_none() {
        let parts: Vec<Vec<Unit>> = texts.iter().map(|t| units(t).unwrap_or_default()).collect();
        let mut least = u32::MAX;
        for way in [Way::Outward, Way::Inward] {
            // A label between two others is read from left to right only.
            if way == Way::Inward && site.right > 0 {
                break;
            }
            let mut all = BTreeMap::new();
            for (split, us) in parts.iter().enumerate().filter(|x| !x.1.is_empty()) {
                collect(us, site, way, split, &mut all);
            }
            // "H5C2O": carbons given by their number, their hydrogens before them.
            if way == Way::Inward && all.is_empty() {
                for (split, t) in texts.iter().enumerate() {
                    if let Some(us) = units(&turned_tokens(t).0) {
                        collect(&us, site, Way::Outward, split, &mut all);
                    }
                }
                all.values_mut().for_each(|f| f.inward = true);
            }
            // Outwards goes before towards its bond, unless that asks for less that is unusual.
            // (Two groups that fit equally well are not settled by reading the other way.)
            if let Some(cost) = all.values().map(|f| f.cost).min().filter(|&c| c < least) {
                least = cost;
                out = choose(all, site);
            }
        }
    }
    let out = out.map(Rc::new);
    FOUND.with(|m| {
        let mut m = m.borrow_mut();
        if m.len() >= MOST_KEPT {
            m.clear();
        }
        m.insert(k, out.clone());
    });
    out
}

/// "HSO4" as "S(OH)O3"; none for a formula that is no oxoacid's.
fn acid(t: &[LabelToken]) -> Option<Vec<LabelToken>> {
    let [h, x, o] = t else { return None };
    let central = elements::by_symbol(&x.text).filter(|_| x.kind == Kind::Element && x.count == 1)?;
    let least = if central == elements::C { 3 } else { 2 };
    if h.text != "H" || o.text != "O" || o.count < least || h.count > o.count || !matches!(central, 5 | 6 | 7 | 15 | 16 | 17 | 33 | 34 | 35 | 53) {
        return None;
    }
    let one = |text: &str, count: u32, kind: Kind| LabelToken { text: text.into(), count, kind };
    let mut out = vec![x.clone(), one("(", 1, Kind::Open), one("O", 1, Kind::Element), one("H", 1, Kind::Element), one(")", h.count, Kind::Close)];
    if o.count > h.count {
        out.push(one("O", o.count - h.count, Kind::Element));
    }
    Some(out)
}

/// What a label at this place stands for.
pub fn read(label: &str, site: Site) -> Option<Rc<Reading>> {
    let label = plain(label);
    let k = (label, site);
    if let Some(r) = READ.with(|m| m.borrow().get(&k).cloned()) {
        return r;
    }
    let out = found(&k.0, site).and_then(|f| {
        let mut frag = crate::formats::parse_smiles(&f.smiles).ok()?;
        // (What the atoms at the open bonds were taken to lack is their bond.)
        for a in [Some(0), f.end].into_iter().flatten().filter(|_| site.bonds > 0) {
            (frag.atoms[a].hydrogens, frag.atoms[a].radical) = (None, 0);
        }
        (frag.atoms.len() >= f.hydrogens.len()).then(|| Rc::new(Reading { frag, end: f.end, hydrogens: f.hydrogens.clone(), bond: None }))
    });
    READ.with(|m| {
        let mut m = m.borrow_mut();
        if m.len() >= MOST_KEPT {
            m.clear();
        }
        m.insert(k, out.clone());
    });
    out
}

/// The site of a labelled atom, and for one between two others, left and right of it, the site of a
/// label with a bond at each end.
pub fn sites(d: &Doc, i: usize) -> Vec<Site> {
    let a = &d.atoms[i];
    let near = d.neighbors(i);
    let one = Site { bonds: d.bond_order_sum(i).clamp(0, 9) as u8, right: 0, charge: a.charge, metal: near.iter().any(|&n| crate::complex::is_metal(d.atoms[n].el) && d.atoms[n].label.is_none()) };
    let mut out = vec![one];
    if let Some((l, r)) = between(d, i) {
        out.push(Site { bonds: l, right: r, ..one });
    }
    out
}

/// The orders of the bonds left and right of an atom that has one on either side.
fn between(d: &Doc, i: usize) -> Option<(u8, u8)> {
    let near = d.neighbors(i);
    let [a, b] = near.as_slice() else { return None };
    let dx = |n: usize| d.atoms[n].pos.x - d.atoms[i].pos.x;
    let (l, r) = if dx(*a) < dx(*b) { (*a, *b) } else { (*b, *a) };
    if dx(l) > -3.0 || dx(r) < 3.0 {
        return None;
    }
    Some((d.bonds[d.find_bond(l, i)?].order, d.bonds[d.find_bond(r, i)?].order))
}

/// Of the sites a label may have, the one it is read at with the least that is unusual: "SS"
/// between two others is a disulfide, not one sulfur with another on it.
fn best_site(label: &str, sites: &[Site]) -> Option<(Site, Rc<Found>)> {
    let mut out: Option<(Site, Rc<Found>)> = None;
    for s in sites {
        if let Some(f) = found(label, *s)
            && out.as_ref().is_none_or(|o| f.cost < o.1.cost)
        {
            out = Some((*s, f));
        }
    }
    out
}

/// The atoms the label of atom `i` stands for. Where a file keeps a structure behind the label that
/// its text does not tell, and nobody has changed the label since, it stands for that.
pub fn at(d: &Doc, i: usize) -> Option<Rc<Reading>> {
    let a = &d.atoms[i];
    let label = a.label.as_deref()?;
    // (A unit of a biopolymer has a code; the caps of its chain are groups.)
    if a.monomer.as_ref().is_some_and(|m| m.role == crate::doc::MonomerRole::Unit) || is_generic(label) {
        return None;
    }
    if let Some(r) = crate::cdx::structure_behind(d, i) {
        return Some(r);
    }
    let sites = sites(d, i);
    let label = plain(label);
    if let Some((s, _)) = best_site(&label, &sites) {
        return read(&label, s);
    }
    None
}

/// The right-hand neighbour of a label that has a bond at each end, where it is read so.
pub fn right_of(d: &Doc, i: usize) -> Option<usize> {
    let near = d.neighbors(i);
    near.into_iter().max_by(|a, b| d.atoms[*a].pos.x.total_cmp(&d.atoms[*b].pos.x))
}

/// Whether the label of atom `i` has a bond at each end: it is never turned round.
pub fn spans(d: &Doc, i: usize) -> bool {
    let Some(label) = d.atoms[i].label.as_deref() else { return false };
    d.degree(i) == 2 && best_site(&plain(label), &sites(d, i)).is_some_and(|x| x.0.right > 0)
}

/// Whether the bonds of atom `i` are on its right and none on its left, so that a label is written
/// towards them.
pub fn bond_on_right(d: &Doc, i: usize) -> bool {
    let dx: Vec<f32> = d.neighbors(i).iter().map(|&n| d.atoms[n].pos.x - d.atoms[i].pos.x).collect();
    dx.iter().sum::<f32>() > 1.0 && dx.iter().all(|x| *x > -1.0)
}

/// A label as it is kept, the bonded atom first: "MeO" becomes "OMe". One that is read outwards
/// from its bond stays as written, and so does one that cannot be read at all.
///
/// `right`: its bond is on its right. "NC" and "OCN" typed there are a nitrile and an isocyanate, as
/// they look (Table III), not the rare groups they are when read from the left.
pub fn outward(text: &str, sites: &[Site], right: bool) -> String {
    let label = plain(text);
    match label.as_str() {
        "NC" if right => return "CN".into(),
        "OCN" if right => return "NCO".into(),
        l => {
            // ("AtO" could be astatine.)
            if let Some(p) = FROM_ATOM.iter().find(|p| p.1 == l && l != "AtO") {
                return p.0.into();
            }
        }
    }
    let charge = sites.first().map_or(0, |s| s.charge);
    // Written before its bond is drawn, it will most likely have one single bond.
    let guess = [Site { charge, ..Site::SINGLE }, Site { bonds: 2, charge, ..Site::SINGLE }];
    let Some((s, f)) = best_site(&label, sites).or_else(|| guess.iter().find_map(|g| best_site(&label, &[*g]))) else {
        // One that says too little to be read ("H9C4") starts with its carbon all the same.
        let back = reversed(&label);
        return if right && label.starts_with('H') && !back.starts_with('H') { back } else { label };
    };
    // "4-MeOC6H4" is a ring with its groups before it.
    let ring_last = || {
        let t = tokenize(&label).unwrap_or_default();
        t.len() > 3 && t[0].kind == Kind::Place && t[t.len() - 2].text == "C" && t[t.len() - 2].count == 6 && t[t.len() - 1].text == "H"
    };
    if !f.inward && !ring_last() {
        return label;
    }
    // Turned round piece by piece it is shown the way it was typed, but for hydrogens: "HOCH2"
    // is shown as "HOH2C", whose bond points at the carbon (GR-2.1.6).
    let back = reversed(&label);
    if found(&back, s).is_some_and(|g| !g.inward && g.smiles == f.smiles) {
        return back;
    }
    if found(&f.text, s).is_some_and(|g| !g.inward) { f.text.clone() } else { label }
}

/// Whether two readings are the same group bonded at the same atoms.
pub fn same(a: &Reading, b: &Reading, bonds: u8) -> bool {
    // Atoms no group has stand at the ends of the bonds.
    let whole = |r: &Reading| {
        let mut d = r.frag.clone();
        for (at, z, order) in [Some((0, 85, bonds)), r.end.map(|e| (e, 86, 1))].into_iter().flatten() {
            let p = d.atoms[at].pos;
            let k = d.add_atom(p + egui::vec2(3.0, 7.0), z);
            d.atoms[k].hydrogens = Some(0);
            d.add_bond(at, k, order.clamp(1, 3), crate::doc::Stereo::None);
        }
        d
    };
    a.end.is_some() == b.end.is_some() && crate::names::same_structure(&whole(a), &whole(b))
}

/// A label's text and the charge written at its end: "NMe3+", "CO2-", "Fe3+", "SO42-". A digit
/// before the sign counts the atoms before it where that makes a group or an ion ("N2+" is a
/// diazonium group), and the charge where it does not. `known`: the charge, where it is known (0:
/// it is not).
pub fn split_charge(text: &str, known: i8, sites: &[Site]) -> (String, i8) {
    let is_sign = |c: char| matches!(c, '+' | '-' | '−' | '–' | '⁺' | '⁻');
    let text = text.trim();
    let Some(last) = text.chars().last().filter(|&c| is_sign(c)) else { return (text.to_string(), 0) };
    let body = text.trim_end_matches(is_sign);
    let signs = text[body.len()..].chars().count() as i8;
    let sign: i8 = if matches!(last, '+' | '⁺') { 1 } else { -1 };
    let body = body.trim_end();
    if body.is_empty() || signs > 4 {
        return (text.to_string(), 0);
    }
    let whole = (body.to_string(), sign * signs);
    let digits = body.chars().rev().take_while(|c| c.is_ascii_digit() || "²³⁴⁵⁶".contains(*c)).count();
    if digits == 0 || signs > 1 {
        return whole;
    }
    let digit = body.chars().last().unwrap();
    let rest = &body[..body.len() - digit.len_utf8()];
    let many = "⁰¹²³⁴⁵⁶".chars().position(|c| c == digit).map(|k| k as i8).or(digit.to_digit(10).map(|k| k as i8)).unwrap_or(1);
    let fewer = (rest.trim_end().to_string(), sign * many);
    if rest.is_empty() {
        return whole;
    }
    if known != 0 && (known == whole.1) != (known == fewer.1) {
        return if known == whole.1 { whole } else { fewer };
    }
    // "SO42-", "CO3²⁻": no group has 42 of anything.
    if digits > 1 || !digit.is_ascii_digit() {
        return fewer;
    }
    // One element and its hydrogens: "NH4+", "H3O+".
    let hydride = |x: &(String, i8)| {
        let t = tokenize(&x.0).unwrap_or_default();
        let heavy: Vec<&LabelToken> = t.iter().filter(|x| x.text != "H").collect();
        t.iter().any(|x| x.text == "H") && heavy.len() == 1 && heavy[0].count == 1 && heavy[0].kind == Kind::Element
    };
    let reads = |x: &(String, i8), at: &[Site]| at.iter().any(|s| found(&plain(&x.0), Site { charge: x.1, ..*s }).is_some());
    let ion = elements::by_symbol(rest).is_some_and(|z| crate::doc::is_metal_el(z) || is_chalcogen(z) && sign < 0);
    if hydride(&whole) || reads(&whole, sites) {
        return whole;
    }
    if ion || reads(&fewer, sites) {
        return fewer;
    }
    if reads(&whole, &[Site::SINGLE]) || group(rest).is_some() { whole } else { fewer }
}

/// Put the label of atom `i` as it is kept, the bonded atom first, once its bonds and charge are
/// known.
pub fn settle(d: &mut Doc, i: usize) {
    let a = &d.atoms[i];
    let Some(label) = a.label.clone().filter(|_| a.monomer.is_none()) else { return };
    if is_generic(&label) {
        // Argon stands alone; on a bond "Ar" is an aryl group.
        if label.trim() == "Ar" && d.degree(i) == 0 {
            let a = &mut d.atoms[i];
            (a.el, a.label, a.show) = (18, None, true);
        }
        return;
    }
    let text = outward(&label, &sites(d, i), bond_on_right(d, i));
    let a = &mut d.atoms[i];
    if text != label {
        a.el = main_element(&text);
        a.label = Some(text);
    }
}

/// The element a label is coloured by: the first one written in it, "OMe": oxygen. 0 for a group
/// with a name of its own.
pub fn main_element(label: &str) -> u8 {
    let first = tokenize(label).and_then(|t| t.into_iter().find(|x| matches!(x.kind, Kind::Element | Kind::Group)));
    match first {
        Some(t) if t.kind == Kind::Element => elements::by_symbol(&t.text).unwrap_or(0),
        _ => 0,
    }
}

/// Pieces that belong together when a label is turned round.
enum Piece {
    One(LabelToken),
    Nest(Vec<Piece>, u32),
    /// A ring with its groups placed: "C6H4-4-OMe".
    Ring(Vec<LabelToken>),
}

fn pieces(t: &[LabelToken]) -> Option<Vec<Piece>> {
    let mut out = Vec::new();
    let mut i = 0;
    while i < t.len() {
        if t[i].kind == Kind::Open {
            let e = closing(t, i)?;
            out.push(Piece::Nest(pieces(&t[i + 1..e])?, t[e].count));
            i = e + 1;
        } else if let Some((Some(_), next)) = counted_carbons(t, i) {
            out.push(Piece::Ring(t[i..next].to_vec()));
            i = next;
        } else {
            out.push(Piece::One(t[i].clone()));
            i += 1;
        }
    }
    Some(out)
}

fn turn(p: Vec<Piece>, first: bool, out: &mut Vec<LabelToken>, anchor: &mut usize) {
    let n = p.len();
    for (k, x) in p.into_iter().enumerate().rev() {
        let bonded = first && k == 0;
        debug_assert!(k < n);
        match x {
            Piece::One(t) => {
                if bonded {
                    *anchor = out.len();
                }
                out.push(t);
            }
            Piece::Nest(inner, count) => {
                out.push(LabelToken { text: "(".into(), count: 1, kind: Kind::Open });
                turn(inner, bonded, out, anchor);
                out.push(LabelToken { text: ")".into(), count, kind: Kind::Close });
            }
            Piece::Ring(t) => {
                let ring = turned_ring(&t);
                // (The bond leads to the end of "4-MeOC6H4", not to the carbons before the hydrogens.)
                if bonded {
                    *anchor = out.len() + ring.len() - 1;
                }
                out.extend(ring);
            }
        }
    }
}

/// "C6H4-4-OMe" as "4-MeOC6H4", and the other way round; "C6H5" and "n-C8H17" as they are.
fn turned_ring(t: &[LabelToken]) -> Vec<LabelToken> {
    let dash = || LabelToken { text: "-".into(), count: 1, kind: Kind::Bond };
    if t.len() > 4 && t[0].text == "C" && t[2].text == "-" && t[3].kind == Kind::Place && t[4].text == "-" {
        let mut out = vec![t[3].clone(), dash()];
        let mut at = 0;
        turn(pieces(&t[5..]).unwrap_or_default(), true, &mut out, &mut at);
        out.extend(t[..2].iter().cloned());
        return out;
    }
    if t.len() > 4 && t[0].kind == Kind::Place && t[1].text == "-" && t[t.len() - 2].text == "C" {
        let mut out = t[t.len() - 2..].to_vec();
        out.extend([dash(), t[0].clone(), dash()]);
        let mut at = 0;
        turn(pieces(&t[2..t.len() - 2]).unwrap_or_default(), true, &mut out, &mut at);
        return out;
    }
    t.to_vec()
}

/// Groups whose name begins with the bonded atom, and how they are written from the other side.
const FROM_ATOM: &[(&str, &str)] = &[
    ("Bpin", "pinB"), ("BPin", "PinB"), ("B(pin)", "(pin)B"), ("B(Pin)", "(Pin)B"), ("Bcat", "catB"), ("BCat", "CatB"), ("B(cat)", "(cat)B"), ("Bneo", "neoB"),
    ("B(neo)", "(neo)B"), ("Bdan", "danB"), ("B(dan)", "(dan)B"), ("BMIDA", "(MIDA)B"), ("B(MIDA)", "(MIDA)B"), ("NPhth", "PhthN"), ("N(Phth)", "(Phth)N"), ("OAt", "AtO"),
];

/// A label's pieces as they are shown, and which of them the bonds point at. `right`: the bond is
/// on its right, and it is written towards it ("CO2H" as "HO2C").
pub fn shown(label: &str, right: bool) -> Option<(Vec<LabelToken>, usize)> {
    // "Bpin" has its bond at the boron atom, and is "pinB" from the other side.
    let t: Vec<LabelToken> = tokenize(label)?
        .into_iter()
        .flat_map(|x| match FROM_ATOM.iter().find(|p| x.kind == Kind::Group && x.count == 1 && p.0 == x.text) {
            Some((from, back)) => {
                let rest = if right { &back[..back.len() - 1] } else { &from[1..] };
                vec![LabelToken { text: from[..1].to_string(), count: 1, kind: Kind::Element }, LabelToken { text: rest.to_string(), count: 1, kind: Kind::Group }]
            }
            None => vec![x],
        })
        .collect();
    if right {
        return Some(turned_tokens(&t));
    }
    let anchor = t.iter().position(|x| matches!(x.kind, Kind::Element | Kind::Group)).unwrap_or(0);
    Some((t, anchor))
}

/// The pieces in reverse order, and the bonded one among them. As they are where parentheses do
/// not match.
fn turned_tokens(t: &[LabelToken]) -> (Vec<LabelToken>, usize) {
    let Some(p) = pieces(t) else { return (t.to_vec(), 0) };
    let (mut out, mut anchor) = (Vec::new(), 0);
    turn(p, true, &mut out, &mut anchor);
    (out, anchor)
}

/// The label written the other way round, for groups attached on their right.
pub fn reversed(label: &str) -> String {
    match shown(label, true) {
        Some((t, _)) => written(&t),
        None => label.to_string(),
    }
}

/// The formula of a group with a name of its own.
pub fn group_formula(text: &str) -> Option<&'static Formula> {
    static ALL: OnceLock<HashMap<&'static str, Formula>> = OnceLock::new();
    ALL.get_or_init(|| {
        let mut m = HashMap::new();
        for (names, smi) in GROUPS.iter().chain(LIGANDS) {
            let Ok(mut d) = crate::formats::parse_smiles(smi) else { continue };
            (d.atoms[0].hydrogens, d.atoms[0].radical) = (None, 0);
            let mut f = Formula::new();
            for (i, a) in d.atoms.iter().enumerate() {
                *f.entry(a.el).or_default() += 1;
                *f.entry(elements::H).or_default() += d.implicit_h(i);
            }
            // One hydrogen stands where the group's bond is (none on a ligand or a borate).
            if d.implicit_h(0) > 0 {
                *f.entry(elements::H).or_default() -= 1;
            }
            f.retain(|_, n| *n != 0);
            for n in names.iter() {
                m.insert(*n, f.clone());
            }
        }
        m
    })
    .get(text)
}

#[cfg(test)]
mod tests {
    use super::*;

    const fn at(bonds: u8, charge: i8) -> Site {
        Site { bonds, right: 0, charge, metal: false }
    }

    /// The group a SMILES stands for, its first atom bonded, and the one before "*" at its end too.
    fn wanted(smiles: &str) -> Reading {
        let mut frag = crate::formats::parse_smiles(smiles).unwrap_or_else(|e| panic!("{smiles}: {e}"));
        let mut end = None;
        if smiles.ends_with('*') {
            let star = frag.atoms.len() - 1;
            end = Some(frag.neighbors(star)[0]);
            frag.bonds.retain(|b| b.a != star && b.b != star);
            frag.atoms.pop();
        }
        for a in [Some(0), end].into_iter().flatten() {
            (frag.atoms[a].hydrogens, frag.atoms[a].radical) = (None, 0);
        }
        Reading { hydrogens: vec![None; frag.atoms.len()], frag, end, bond: None }
    }

    /// What is wrong with the reading of a label at a site; "-" is wanted for no reading.
    fn fault(label: &str, site: Site, want: &str) -> Option<String> {
        let got = found(&plain(label), site);
        let shown = |f: &Option<Rc<Found>>| f.as_ref().map_or("nothing".to_string(), |f| format!("{} ({})", f.smiles, f.cost));
        if want == "-" {
            return got.is_some().then(|| format!("{label} {site:?}: {} for nothing", shown(&got)));
        }
        let fine = read(label, site).is_some_and(|r| match site.bonds {
            0 => crate::names::same_structure(&r.frag, &crate::formats::parse_smiles(want).unwrap()),
            n => same(&r, &wanted(want), n),
        });
        (!fine).then(|| format!("{label} {}/{}/{}: {} for {want}", site.bonds, site.right, site.charge, shown(&got)))
    }

    fn check(rows: &[(&str, &str)], site: Site) {
        let faults: Vec<String> = rows.iter().filter_map(|(l, w)| fault(l, site, w)).collect();
        assert!(faults.is_empty(), "{} of {}:\n{}", faults.len(), rows.len(), faults.join("\n"));
    }

    /// The labels Formula knew before it could read them: each stands for the group it did.
    const KNOWN: &[(&str, &str)] = &[
        ("Me", "C"), ("Et", "CC"), ("Pr", "CCC"), ("nPr", "CCC"), ("iPr", "C(C)C"), ("Bu", "CCCC"), ("nBu", "CCCC"), ("iBu", "CC(C)C"),
        ("sBu", "C(C)CC"), ("tBu", "C(C)(C)C"), ("Ph", "c1ccccc1"), 
        ("PPh2", "P(c1ccccc1)c1ccccc1"), ("P(Ph)2", "P(c1ccccc1)c1ccccc1"), ("Bn", "Cc1ccccc1"),
        ("Cy", "C1CCCCC1"), ("Ac", "C(C)=O"), ("Bz", "C(=O)c1ccccc1"), ("Boc", "C(=O)OC(C)(C)C"), ("Cbz", "C(=O)OCc1ccccc1"),
        ("Fmoc", "C(=O)OCC1c2ccccc2-c2ccccc12"), ("Ts", "S(=O)(=O)c1ccc(C)cc1"), ("Ms", "S(C)(=O)=O"), ("Tf", "S(=O)(=O)C(F)(F)F"),
        ("TMS", "[Si](C)(C)C"), ("TBS", "[Si](C)(C)C(C)(C)C"), ("TBDMS", "[Si](C)(C)C(C)(C)C"), ("OH", "O"), ("NH2", "N"), ("SH", "S"), ("CH3", "C"),
        ("OMe", "OC"), ("OEt", "OCC"), ("OAc", "OC(C)=O"), ("OBn", "OCc1ccccc1"), ("OPh", "Oc1ccccc1"), ("OTf", "OS(=O)(=O)C(F)(F)F"),
        ("OTs", "OS(=O)(=O)c1ccc(C)cc1"), ("OCF3", "OC(F)(F)F"), ("NHAc", "NC(C)=O"), ("NHBoc", "NC(=O)OC(C)(C)C"), ("NMe2", "N(C)C"),
        ("NEt2", "N(CC)CC"), ("NHMe", "NC"), ("CO2H", "C(=O)O"), ("COOH", "C(=O)O"), ("CO2Me", "C(=O)OC"), ("COOMe", "C(=O)OC"),
        ("CO2Et", "C(=O)OCC"), ("COOEt", "C(=O)OCC"), ("CONH2", "C(N)=O"), ("COMe", "C(C)=O"), ("CHO", "C=O"), ("CN", "C#N"), ("NO2", "[N+](=O)[O-]"),
        ("CF3", "C(F)(F)F"), ("CCl3", "C(Cl)(Cl)Cl"), ("SO3H", "S(=O)(=O)O"), ("SO2Me", "S(C)(=O)=O"), ("SMe", "SC"), ("CH2OH", "CO"),
        ("N3", "N=[N+]=[N-]"), ("SiH3", "[SiH3]"), ("PH2", "P"), ("BH2", "B"), ("MgBr", "[Mg]Br"),
    ];

    const OUTWARD: &[(&str, &str)] = &[
        ("OtBu", "OC(C)(C)C"), ("Ot-Bu", "OC(C)(C)C"), ("O-t-Bu", "OC(C)(C)C"), ("OBu-t", "OC(C)(C)C"), ("OiPr", "OC(C)C"), ("Oi-Pr", "OC(C)C"),
        ("OnBu", "OCCCC"), ("OsBu", "OC(C)CC"), ("OCy", "OC1CCCCC1"), ("NHCbz", "NC(=O)OCc1ccccc1"), ("OTBS", "O[Si](C)(C)C(C)(C)C"),
        ("OTBDPS", "O[Si](c1ccccc1)(c1ccccc1)C(C)(C)C"), ("OTIPS", "O[Si](C(C)C)(C(C)C)C(C)C"), ("OTES", "O[Si](CC)(CC)CC"), ("OTMS", "O[Si](C)(C)C"),
        ("OMOM", "OCOC"), ("OMEM", "OCOCCOC"), ("OSEM", "OCOCC[Si](C)(C)C"), ("OTHP", "OC1CCCCO1"), ("OPMB", "OCc1ccc(OC)cc1"),
        ("OBz", "OC(=O)c1ccccc1"), ("OPiv", "OC(=O)C(C)(C)C"), ("OBoc", "OC(=O)OC(C)(C)C"), ("OMs", "OS(C)(=O)=O"),
        ("OTrt", "OC(c1ccccc1)(c1ccccc1)c1ccccc1"), ("NHFmoc", "NC(=O)OCC1c2ccccc2-c2ccccc12"), ("NHTs", "NS(=O)(=O)c1ccc(C)cc1"),
        ("NTf2", "N(S(=O)(=O)C(F)(F)F)S(=O)(=O)C(F)(F)F"), ("NBn2", "N(Cc1ccccc1)Cc1ccccc1"), ("N(Me)Boc", "N(C)C(=O)OC(C)(C)C"),
        ("NMeBoc", "N(C)C(=O)OC(C)(C)C"), ("NBocMe", "N(C)C(=O)OC(C)(C)C"), ("N(Boc)2", "N(C(=O)OC(C)(C)C)C(=O)OC(C)(C)C"), ("NHPh", "Nc1ccccc1"),
        ("NHtBu", "NC(C)(C)C"), ("NHiPr", "NC(C)C"), ("NiPr2", "N(C(C)C)C(C)C"), ("N(iPr)2", "N(C(C)C)C(C)C"), ("N(i-Pr)2", "N(C(C)C)C(C)C"),
        ("NHOH", "NO"), ("NHNH2", "NN"), ("NHOMe", "NOC"), ("N(OMe)Me", "N(C)OC"), ("N(Me)OMe", "N(C)OC"), ("NHCOMe", "NC(C)=O"),
        ("NHCOCF3", "NC(=O)C(F)(F)F"), ("NHCO2Me", "NC(=O)OC"), ("NHC(O)Me", "NC(C)=O"), ("NHC(=O)Me", "NC(C)=O"), ("NHCONH2", "NC(N)=O"),
        ("NHSO2Me", "NS(C)(=O)=O"), ("NHC(=NH)NH2", "NC(N)=N"), ("NCO", "N=C=O"), ("NCS", "N=C=S"), ("N3", "N=[N+]=[N-]"), ("NO", "N=O"),
        ("NPhth", "N1C(=O)c2ccccc2C1=O"), ("OBt", "On1nnc2ccccc12"), ("OSu", "ON1C(=O)CCC1=O"), ("SPh", "Sc1ccccc1"), ("SAc", "SC(C)=O"),
        ("StBu", "SC(C)(C)C"), ("SO3Me", "S(=O)(=O)OC"), ("SO2Cl", "S(=O)(=O)Cl"), ("SO2F", "S(=O)(=O)F"), ("SO2NH2", "S(N)(=O)=O"),
        ("SO2NMe2", "S(=O)(=O)N(C)C"), ("SO2Ph", "S(=O)(=O)c1ccccc1"), ("S(O)Me", "S(C)=O"), ("SOMe", "S(C)=O"), ("S(O)2Me", "S(C)(=O)=O"),
        ("S(O)CF3", "S(=O)C(F)(F)F"), ("SO2CF3", "S(=O)(=O)C(F)(F)F"), ("SCF3", "SC(F)(F)F"), ("SF5", "S(F)(F)(F)(F)F"), ("SCN", "SC#N"),
        ("SSMe", "SSC"), ("SO2H", "S(=O)O"), ("SO2Na", "S(=O)[O-].[Na+]"), ("SO3Na", "S(=O)(=O)[O-].[Na+]"), ("SO2NHC(O)Me", "S(=O)(=O)NC(C)=O"),
        ("SMe", "SC"), ("CO2tBu", "C(=O)OC(C)(C)C"), ("CO2t-Bu", "C(=O)OC(C)(C)C"), ("CO2iPr", "C(=O)OC(C)C"), ("CO2Bn", "C(=O)OCc1ccccc1"),
        ("CO2Na", "C(=O)[O-].[Na+]"), ("COCl", "C(=O)Cl"), ("CONMe2", "C(=O)N(C)C"), ("CONHMe", "C(=O)NC"), ("CONHOH", "C(=O)NO"),
        ("CON(OMe)Me", "C(=O)N(C)OC"), ("C(O)N(OMe)Me", "C(=O)N(C)OC"), ("CONHNH2", "C(=O)NN"), ("COCH3", "C(C)=O"), ("COPh", "C(=O)c1ccccc1"),
        ("COCF3", "C(=O)C(F)(F)F"), ("COCH2Cl", "C(=O)CCl"), ("C(O)CH3", "C(C)=O"), ("C(=O)NH2", "C(N)=O"), ("COSEt", "C(=O)SCC"),
        ("CSNH2", "C(N)=S"), ("C(S)NH2", "C(N)=S"), ("CS2Me", "C(=S)SC"), ("CH=CH2", "C=C"), ("CH=NOH", "C=NO"), ("C≡CH", "C#C"), ("C#CH", "C#C"),
        ("CCH", "C#C"), ("C≡CPh", "C#Cc1ccccc1"), ("CCPh", "C#Cc1ccccc1"), ("C≡CTMS", "C#C[Si](C)(C)C"), ("CH2Ph", "Cc1ccccc1"), ("CH2OMe", "COC"),
        ("CH2OAc", "COC(C)=O"), ("CH2OTBS", "CO[Si](C)(C)C(C)(C)C"), ("CH2NMe2", "CN(C)C"), ("CH2CN", "CC#N"), ("CH2Cl", "CCl"), ("CHF2", "C(F)F"),
        ("CF2H", "C(F)F"), ("CBr3", "C(Br)(Br)Br"), ("CF2CF3", "C(F)(F)C(F)(F)F"), ("C2F5", "C(F)(F)C(F)(F)F"), ("CF2CO2Et", "C(F)(F)C(=O)OCC"),
        ("CH2CF3", "CC(F)(F)F"), ("CH2CH2OH", "CCO"), ("CH2CH2NH2", "CCN"), ("CH2CO2H", "CC(=O)O"), ("CH(OMe)2", "C(OC)OC"), ("CH(CH3)2", "C(C)C"),
        ("CHMe2", "C(C)C"), ("C(CH3)3", "C(C)(C)C"), ("CMe3", "C(C)(C)C"), ("CMe2OH", "C(C)(C)O"), ("C(CH3)2OH", "C(C)(C)O"),
        ("C(OH)Me2", "C(C)(C)O"), ("CPh3", "C(c1ccccc1)(c1ccccc1)c1ccccc1"), ("CH(OH)CH3", "C(C)O"), ("CHOHCH3", "C(C)O"),
        ("CH(OH)Ph", "C(O)c1ccccc1"), ("CHOHPh", "C(O)c1ccccc1"), ("CH(NH2)CO2H", "C(N)C(=O)O"), ("CH2CH=CH2", "CC=C"), ("CH2C≡CH", "CC#C"),
        ("(CH2)3OH", "CCCO"), ("(CH2)5CH3", "CCCCCC"), ("(CH2)2NH2", "CCN"), ("(CH2)3CO2H", "CCCC(=O)O"), ("CH2(CH2)2CH3", "CCCC"),
        ("CH2CH2CH3", "CCC"), ("CH(Me)Et", "C(C)CC"), ("C(Me)2Et", "C(C)(C)CC"), ("CH(CO2Et)2", "C(C(=O)OCC)C(=O)OCC"), ("CH2CH(CH3)2", "CC(C)C"),
        ("C(=NH)NH2", "C(N)=N"), ("C(NH)NH2", "C(N)=N"), ("C(OEt)3", "C(OCC)(OCC)OCC"), ("C2H5", "CC"), ("C6H5", "c1ccccc1"),
        ("C6F5", "c1c(F)c(F)c(F)c(F)c1F"), ("n-C8H17", "CCCCCCCC"), ("nC8H17", "CCCCCCCC"), ("C8H17-n", "CCCCCCCC"), ("On-C6H13", "OCCCCCC"),
        ("c-C6H11", "C1CCCCC1"), ("n-C4F9", "C(F)(F)C(F)(F)C(F)(F)C(F)(F)F"), ("C6H4-4-OMe", "c1ccc(OC)cc1"), ("C6H4-p-OMe", "c1ccc(OC)cc1"),
        ("C6H4(4-OMe)", "c1ccc(OC)cc1"), ("4-MeOC6H4", "c1ccc(OC)cc1"), ("p-MeOC6H4", "c1ccc(OC)cc1"), ("4-ClC6H4", "c1ccc(Cl)cc1"),
        ("C6H4Cl-4", "c1ccc(Cl)cc1"), ("C6H4-2-Me", "c1ccccc1C"), ("4-O2NC6H4", "c1ccc([N+](=O)[O-])cc1"), ("C6H4-4-NO2", "c1ccc([N+](=O)[O-])cc1"),
        ("3,5-(CF3)2C6H3", "c1cc(C(F)(F)F)cc(C(F)(F)F)c1"), ("3,5-Me2C6H3", "c1cc(C)cc(C)c1"), ("2,6-iPr2C6H3", "c1c(C(C)C)cccc1C(C)C"),
        ("C6H3-3,5-(CF3)2", "c1cc(C(F)(F)F)cc(C(F)(F)F)c1"), ("2,4,6-Me3C6H2", "c1c(C)cc(C)cc1C"), ("C6H4-4-Ph", "c1ccc(-c2ccccc2)cc1"),
        ("OC6H4-4-Me", "Oc1ccc(C)cc1"), ("C6H4-4-CO2Me", "c1ccc(C(=O)OC)cc1"), ("B(OH)2", "B(O)O"), ("B(OMe)2", "B(OC)OC"),
        ("B(OiPr)2", "B(OC(C)C)OC(C)C"), ("Bpin", "B1OC(C)(C)C(C)(C)O1"), ("B(pin)", "B1OC(C)(C)C(C)(C)O1"), ("BF3K", "[B-](F)(F)F.[K+]"),
        ("BiPr2", "B(C(C)C)C(C)C"), ("BMIDA", "[B-]12OC(=O)C[N+]1(C)CC(=O)O2"), ("SiMe3", "[Si](C)(C)C"),
        ("SiPh3", "[Si](c1ccccc1)(c1ccccc1)c1ccccc1"), ("SiMe2tBu", "[Si](C)(C)C(C)(C)C"), ("SitBuPh2", "[Si](c1ccccc1)(c1ccccc1)C(C)(C)C"),
        ("SitBuMe2", "[Si](C)(C)C(C)(C)C"), ("Si(iPr)3", "[Si](C(C)C)(C(C)C)C(C)C"), ("SiiPr3", "[Si](C(C)C)(C(C)C)C(C)C"),
        ("Si(OEt)3", "[Si](OCC)(OCC)OCC"), ("SiCl3", "[Si](Cl)(Cl)Cl"), ("SiMe2H", "[SiH](C)C"), ("SiHMe2", "[SiH](C)C"), ("SiPr", "SC(C)C"),
        ("SnBu3", "[Sn](CCCC)(CCCC)CCCC"), ("SnMe3", "[Sn](C)(C)C"), ("Sn(nBu)3", "[Sn](CCCC)(CCCC)CCCC"), ("SnnBu3", "[Sn](CCCC)(CCCC)CCCC"),
        ("GeMe3", "[Ge](C)(C)C"), ("MgCl", "[Mg]Cl"), ("ZnCl", "[Zn]Cl"), ("HgOAc", "[Hg]OC(C)=O"), ("PCy2", "P(C1CCCCC1)C1CCCCC1"),
        ("PtBu2", "P(C(C)(C)C)C(C)(C)C"), ("PiPr2", "P(C(C)C)C(C)C"), ("P(O)Ph2", "P(=O)(c1ccccc1)c1ccccc1"), ("POPh2", "P(=O)(c1ccccc1)c1ccccc1"),
        ("P(=O)(OEt)2", "P(=O)(OCC)OCC"), ("P(O)(OEt)2", "P(=O)(OCC)OCC"), ("PO(OEt)2", "P(=O)(OCC)OCC"), ("PO3Et2", "P(=O)(OCC)OCC"),
        ("PO3H2", "P(=O)(O)O"), ("P(O)(OH)2", "P(=O)(O)O"), ("OPO3H2", "OP(=O)(O)O"), ("OP(O)(OEt)2", "OP(=O)(OCC)OCC"),
        ("OPO(OEt)2", "OP(=O)(OCC)OCC"), ("P(OEt)2", "P(OCC)OCC"), ("PCl2", "P(Cl)Cl"), ("P(S)Ph2", "P(=S)(c1ccccc1)c1ccccc1"),
        ("P(O)Cl2", "P(=O)(Cl)Cl"), ("POCl2", "P(=O)(Cl)Cl"), ("P(O)(OMe)Ph", "P(=O)(OC)c1ccccc1"), ("OCH3", "OC"), ("OCH2Ph", "OCc1ccccc1"),
        ("OC2H5", "OCC"), ("OCHF2", "OC(F)F"), ("OCH2CF3", "OCC(F)(F)F"), ("OCO2Me", "OC(=O)OC"), ("OCOMe", "OC(C)=O"), ("OCOCH3", "OC(C)=O"),
        ("OC(O)CH3", "OC(C)=O"), ("OC(=O)CH3", "OC(C)=O"), ("OCONH2", "OC(N)=O"), ("OCN", "OC#N"), ("ONO2", "O[N+](=O)[O-]"), ("ONO", "ON=O"),
        ("OOH", "OO"), ("OOtBu", "OOC(C)(C)C"), ("OSO2CF3", "OS(=O)(=O)C(F)(F)F"), ("OSO2Me", "OS(C)(=O)=O"), ("OSO3H", "OS(=O)(=O)O"),
        ("OCH2CH=CH2", "OCC=C"), ("OAllyl", "OCC=C"), ("OCH2CO2Et", "OCC(=O)OCC"), ("OCH2CH2OMe", "OCCOC"), ("O(CH2)2OH", "OCCO"),
        ("O(CH2)3CH3", "OCCCC"), ("O(CH2CH2O)3Me", "OCCOCCOCCOC"), ("ONa", "[O-].[Na+]"), ("ONH2", "ON"), ("OSiMe3", "O[Si](C)(C)C"),
        ("OCD3", "OC([2H])([2H])[2H]"), ("CD3", "C([2H])([2H])[2H]"), ("OD", "O[2H]"), ("CH2D", "C[2H]"), ("CD2OD", "C([2H])([2H])O[2H]"),
        ("C6D5", "c1c([2H])c([2H])c([2H])c([2H])c1[2H]"), ("ND2", "N([2H])[2H]"), ("SePh", "[Se]c1ccccc1"), ("SeMe", "[Se]C"),
        ("TePh", "[Te]c1ccccc1"), ("SeCN", "[Se]C#N"), ("CNO", "C#[N+][O-]"), ("N=NPh", "N=Nc1ccccc1"), ("N=CHPh", "N=Cc1ccccc1"),
        ("N=CPh2", "N=C(c1ccccc1)c1ccccc1"), ("N=C=O", "N=C=O"), ("N=PPh3", "N=P(c1ccccc1)(c1ccccc1)c1ccccc1"), ("NHCH2CO2H", "NCC(=O)O"),
        ("N(CH2CH2Cl)2", "N(CCCl)CCCl"), ("N(CH2CH3)2", "N(CC)CC"), ("N(C2H5)2", "N(CC)CC"), ("N(CH3)2", "N(C)C"), ("NCH3Ph", "N(C)c1ccccc1"),
        ("NHN=CMe2", "NN=C(C)C"), ("NHC6H5", "Nc1ccccc1"), ("NHCH3", "NC"), ("NH(CH2)3NH2", "NCCCN"), ("I(OAc)2", "I(OC(C)=O)OC(C)=O"),
        ("ICl2", "I(Cl)Cl"), ("NHNHBoc", "NNC(=O)OC(C)(C)C"), ("NHCSNH2", "NC(N)=S"), ("2-Py", "c1ccccn1"), ("NC", "[N+]#[C-]"),
        ("COOtBu", "C(=O)OC(C)(C)C"), ("COOH", "C(=O)O"), ("CHCl2", "C(Cl)Cl"), ("Ad", "C12CC3CC(CC(C3)C1)C2"),
    ];

    const INWARD: &[(&str, &str)] = &[
        ("MeO", "OC"), ("EtO", "OCC"), ("tBuO", "OC(C)(C)C"), ("t-BuO", "OC(C)(C)C"), ("AcO", "OC(C)=O"), ("BnO", "OCc1ccccc1"),
        ("TBSO", "O[Si](C)(C)C(C)(C)C"), ("HO2C", "C(=O)O"), ("HOOC", "C(=O)O"), ("MeO2C", "C(=O)OC"), ("tBuO2C", "C(=O)OC(C)(C)C"),
        ("EtOOC", "C(=O)OCC"), ("O2N", "[N+](=O)[O-]"), ("Me2N", "N(C)C"), ("BocHN", "NC(=O)OC(C)(C)C"), ("BocNH", "NC(=O)OC(C)(C)C"),
        ("AcNH", "NC(C)=O"), ("MeHN", "NC"), ("Boc2N", "N(C(=O)OC(C)(C)C)C(=O)OC(C)(C)C"), ("F3C", "C(F)(F)F"), ("F2HC", "C(F)F"), ("HF2C", "C(F)F"),
        ("H3CO", "OC"), ("CH3O", "OC"), ("F3CO", "OC(F)(F)F"), ("CF3O", "OC(F)(F)F"), ("HOCH2", "CO"), ("HOH2C", "CO"), ("MeOCH2", "COC"),
        ("ClCH2", "CCl"), ("BrH2C", "CBr"), ("NCCH2", "CC#N"), ("H2NCH2", "CN"), ("Me2NCH2", "CN(C)C"), ("EtO2CCH2", "CC(=O)OCC"),
        ("HO2CCH2", "CC(=O)O"), ("PhCH2", "Cc1ccccc1"), ("PhH2C", "Cc1ccccc1"), ("PhS", "Sc1ccccc1"), ("TsO", "OS(=O)(=O)c1ccc(C)cc1"),
        ("MeSO2", "S(C)(=O)=O"), ("MeO2S", "S(C)(=O)=O"), ("PhSO2", "S(=O)(=O)c1ccccc1"), ("TsNH", "NS(=O)(=O)c1ccc(C)cc1"),
        ("PhCO", "C(=O)c1ccccc1"), ("MeCO", "C(C)=O"), ("H3COC", "C(C)=O"), ("MeOC", "C(C)=O"), ("OHC", "C=O"), ("H2NOC", "C(N)=O"),
        ("H2NCO", "C(N)=O"), ("MeHNOC", "C(=O)NC"), ("Me2NOC", "C(=O)N(C)C"), ("ClOC", "C(=O)Cl"), ("(EtO)2P(O)", "P(=O)(OCC)OCC"),
        ("(EtO)2OP", "P(=O)(OCC)OCC"), ("H2O3P", "P(=O)(O)O"), ("HO3S", "S(=O)(=O)O"), ("NaO3S", "S(=O)(=O)[O-].[Na+]"), ("NaO2C", "C(=O)[O-].[Na+]"),
        ("H2NO2S", "S(N)(=O)=O"), ("H2NSO2", "S(N)(=O)=O"), ("ClO2S", "S(=O)(=O)Cl"), ("(HO)2B", "B(O)O"), ("Me3Si", "[Si](C)(C)C"),
        ("TMSO", "O[Si](C)(C)C"), ("Ph3C", "C(c1ccccc1)(c1ccccc1)c1ccccc1"), ("Ph2P", "P(c1ccccc1)c1ccccc1"), ("Ph2P(O)", "P(=O)(c1ccccc1)c1ccccc1"),
        ("Bu3Sn", "[Sn](CCCC)(CCCC)CCCC"), ("nBu3Sn", "[Sn](CCCC)(CCCC)CCCC"), ("BrMg", "[Mg]Br"), ("KF3B", "[B-](F)(F)F.[K+]"),
        ("tBuMe2Si", "[Si](C)(C)C(C)(C)C"), ("iPr3Si", "[Si](C(C)C)(C(C)C)C(C)C"), ("(iPr)3Si", "[Si](C(C)C)(C(C)C)C(C)C"), ("H2C=CH", "C=C"),
        ("CH2=CHCH2", "CC=C"), ("HC≡C", "C#C"), ("HC≡CCH2", "CC#C"), ("PhC≡C", "C#Cc1ccccc1"), ("HOCH2CH2", "CCO"), ("HO(CH2)2", "CCO"),
        ("H2N(CH2)3", "CCCN"), ("CH3(CH2)5", "CCCCCC"), ("CH3CH2CH2", "CCC"), ("(CH3)2CH", "C(C)C"), ("(CH3)3C", "C(C)(C)C"),
        ("(CH3)3CO", "OC(C)(C)C"), ("(CH3)2N", "N(C)C"), ("Me2HC", "C(C)C"), ("iPr2N", "N(C(C)C)C(C)C"), ("i-Pr2N", "N(C(C)C)C(C)C"),
        ("C6H5O", "Oc1ccccc1"), ("C6H5CH2O", "OCc1ccccc1"), ("C2H5O", "OCC"), ("C2H5O2C", "C(=O)OCC"), ("H5C2O", "OCC"), ("H5C6", "c1ccccc1"),
        ("PhCONH", "NC(=O)c1ccccc1"), ("PhOCNH", "NC(=O)c1ccccc1"), ("CH3CONH", "NC(C)=O"), ("CH3CO2", "OC(C)=O"), ("MeCO2", "OC(C)=O"),
        ("MeCOO", "OC(C)=O"), ("4-MeOC6H4O", "Oc1ccc(OC)cc1"), ("HOHNOC", "C(=O)NO"), ("NCCMe2", "C(C)(C)C#N"), ("HSCH2", "CS"),
        ("MeSCH2", "CSC"), ("H2NHN", "NN"), ("N≡C", "C#N"), ("NCS", "N=C=S"),
    ];

    const DOUBLE: &[(&str, &str)] = &[
        ("NOH", "NO"), ("NOMe", "NOC"), ("NOBn", "NOCc1ccccc1"), ("NNH2", "NN"), ("NNHTs", "NNS(=O)(=O)c1ccc(C)cc1"), ("NNMe2", "NN(C)C"),
        ("NPh", "Nc1ccccc1"), ("NBn", "NCc1ccccc1"), ("NtBu", "NC(C)(C)C"), ("CHPh", "Cc1ccccc1"), ("CHCH3", "CC"), ("CMe2", "C(C)C"),
        ("C(CH3)2", "C(C)C"), ("CHCO2Et", "CC(=O)OCC"), ("C(CN)2", "C(C#N)C#N"), ("CF2", "C(F)F"), ("CBr2", "C(Br)Br"), ("N2", "[N+]=[N-]"),
        ("PPh3", "P(c1ccccc1)(c1ccccc1)c1ccccc1"), ("C=O", "C=O"), ("CO", "C=O"), ("CHNMe2", "CN(C)C"), ("NCN", "NC#N"), ("SO", "S=O"), ("HON", "NO"),
        ("MeON", "NOC"), ("PhHC", "Cc1ccccc1"), ("H3CHC", "CC"),
    ];

    /// One atom with two bonds.
    const MIDDLE: &[(&str, &str)] = &[
        ("NBoc", "NC(=O)OC(C)(C)C"), ("NMe", "NC"), ("NTs", "NS(=O)(=O)c1ccc(C)cc1"), ("NCO2Et", "NC(=O)OCC"), ("SO2", "S(=O)=O"),
        ("S(O)2", "S(=O)=O"), ("SO", "S=O"), ("S(O)", "S=O"), ("CO", "C=O"), ("C=O", "C=O"), ("C(O)", "C=O"), ("O=C", "C=O"), ("CMe2", "C(C)C"),
        ("CHOH", "CO"), ("CHMe", "CC"), ("CF2", "C(F)F"), ("CHOAc", "COC(C)=O"), ("C=CH2", "C=C"), ("C(OMe)2", "C(OC)OC"),
        ("P(O)Ph", "P(=O)c1ccccc1"), ("PPh", "Pc1ccccc1"), ("SiMe2", "[Si](C)C"), ("CHCO2Me", "CC(=O)OC"), ("C=NOH", "C=NO"),
        ("BocN", "NC(=O)OC(C)(C)C"), ("Me2C", "C(C)C"), ("CHNHBoc", "CNC(=O)OC(C)(C)C"), ("C(CO2Et)2", "C(C(=O)OCC)C(=O)OCC"),
        ("NCH2Ph", "NCc1ccccc1"), ("BPh", "Bc1ccccc1"), ("SnBu2", "[Sn](CCCC)CCCC"), ("POEt", "P(=O)CC"), ("NNH2", "NN"), ("CHC≡N", "CC#N"),
    ];

    /// The second bond is on the atom before "*".
    const BETWEEN: &[(&str, &str)] = &[
        ("CONH", "C(=O)N*"), ("NHCO", "NC(=O)*"), ("CO2", "C(=O)O*"), ("OCO", "OC(=O)*"), ("OC(O)", "OC(=O)*"), ("C(O)O", "C(=O)O*"),
        ("COO", "C(=O)O*"), ("SO2NH", "S(=O)(=O)N*"), ("NHSO2", "NS(=O)(=O)*"), ("CH2CH2", "CC*"), ("(CH2)3", "CCC*"), ("(CH2)2", "CC*"),
        ("OCH2CH2O", "OCCO*"), ("CH2O", "CO*"), ("OCH2", "OC*"), ("C≡C", "C#C*"), ("N=N", "N=N*"), ("SS", "SS*"), ("S-S", "SS*"), ("CH2NH", "CN*"),
        ("CONMe", "C(=O)N(C)*"), ("N(Me)CO", "N(C)C(=O)*"), ("CH2OCH2", "COC*"), ("NHCONH", "NC(=O)N*"), ("OCONH", "OC(=O)N*"), ("NHCO2", "NC(=O)O*"),
        ("CH2S", "CS*"), ("(CH2)4O", "CCCCO*"), ("CH2CH(OH)CH2", "CC(O)C*"), ("CH=CH", "C=C*"), ("CHCH", "C=C*"), ("COCH2", "C(=O)C*"),
        ("CH2CO", "CC(=O)*"), ("OSiMe2O", "O[Si](C)(C)O*"), ("OP(O)(OMe)O", "OP(=O)(OC)O*"), ("CONHCH2", "C(=O)NC*"), ("O(CH2CH2O)2", "OCCOCCO*"),
        ("C(O)NMe", "C(=O)N(C)*"), ("SO3", "S(=O)(=O)O*"), ("NHCSNH", "NC(=S)N*"), ("CH=N", "C=N*"), ("NHN=CH", "NN=C*"),
        ("CF2CF2", "C(F)(F)C(F)(F)*"),
    ];

    const UNREAD: &[&str] = &["C4H9", "C8H17", "C6H4Cl", "C6H4OMe", "Tol", "R", "X", "Ar", "Ns", "DMB", "PNB", "H9C4", "C3H7", "C6H13", "CO", "CO2", "SO2", "SO3", "CF2", "NMe", "(EtO)2PO", "N(O)Me", "CH2CH2", "C10H7", "C7H15", "Foo", "OO", "HO2", "C5H11", "C6H4", "OC4H9", "Hal", "Py", "Xyl", "(CH2)n", "CH2CH2CH2", "C12H25", "C", "NHR", "OR", "C4H8", "O2", "S2", "CNC", "P(O)(OEt)"];

    const CHARGED: &[(&str, i8, &str)] = &[
        ("CO2", -1, "C(=O)[O-]"), ("COO", -1, "C(=O)[O-]"), ("SO3", -1, "S(=O)(=O)[O-]"), ("OSO3", -1, "OS(=O)(=O)[O-]"), ("NMe3", 1, "[N+](C)(C)C"),
        ("N2", 1, "[N+]#N"), ("PPh3", 1, "[P+](c1ccccc1)(c1ccccc1)c1ccccc1"), ("P(Ph)3", 1, "[P+](c1ccccc1)(c1ccccc1)c1ccccc1"),
        ("BF3", -1, "[B-](F)(F)F"), ("SMe2", 1, "[S+](C)C"), ("N(CH3)3", 1, "[N+](C)(C)C"), ("CH2CO2", -1, "CC(=O)[O-]"),
        ("PO3H", -1, "P(=O)(O)[O-]"), ("PO3", -2, "P(=O)([O-])[O-]"), ("OPO3", -2, "OP(=O)([O-])[O-]"), ("IPh", 1, "[I+]c1ccccc1"),
        ("NH2Me", 1, "[NH2+]C"), ("SO2", -1, "S(=O)[O-]"), ("CH2NMe3", 1, "C[N+](C)(C)C"), ("Me3N", 1, "[N+](C)(C)C"), ("O2C", -1, "C(=O)[O-]"),
        ("O3S", -1, "S(=O)(=O)[O-]"), ("OOC", -1, "C(=O)[O-]"), ("NTf", -1, "[N-]S(=O)(=O)C(F)(F)F"), ("CO2H", -1, "-"),
        ("CH2PPh3", 1, "C[P+](c1ccccc1)(c1ccccc1)c1ccccc1"),
    ];

    const ALONE: &[(&str, i8, &str)] = &[
        ("BF4", -1, "[B-](F)(F)(F)F"), ("PF6", -1, "[P-](F)(F)(F)(F)(F)F"), ("HSO4", -1, "OS(=O)(=O)[O-]"), ("ClO4", -1, "[O-]Cl(=O)(=O)=O"),
        ("NO3", -1, "[N+](=O)([O-])[O-]"), ("SO4", -2, "S(=O)(=O)([O-])[O-]"), ("CO3", -2, "C(=O)([O-])[O-]"), ("HCO3", -1, "OC(=O)[O-]"),
        ("H2PO4", -1, "OP(=O)(O)[O-]"), ("HPO4", -2, "OP(=O)([O-])[O-]"), ("PO4", -3, "P(=O)([O-])([O-])[O-]"), ("OAc", -1, "[O-]C(C)=O"),
        ("AcO", -1, "[O-]C(C)=O"), ("OTf", -1, "[O-]S(=O)(=O)C(F)(F)F"), ("TfO", -1, "[O-]S(=O)(=O)C(F)(F)F"),
        ("OTs", -1, "[O-]S(=O)(=O)c1ccc(C)cc1"), ("CF3CO2", -1, "C(=O)([O-])C(F)(F)F"), ("CF3COO", -1, "C(=O)([O-])C(F)(F)F"),
        ("BPh4", -1, "[B-](c1ccccc1)(c1ccccc1)(c1ccccc1)c1ccccc1"), ("N3", -1, "[N-]=[N+]=[N-]"), ("I3", -1, "I[I-]I"), ("CN", -1, "[C-]#N"),
        ("SCN", -1, "[S-]C#N"), ("OMe", -1, "[O-]C"), ("MeO", -1, "[O-]C"), ("NEt4", 1, "[N+](CC)(CC)(CC)CC"),
        ("Bu4N", 1, "[N+](CCCC)(CCCC)(CCCC)CCCC"), ("nBu4N", 1, "[N+](CCCC)(CCCC)(CCCC)CCCC"),
        ("PPh4", 1, "[P+](c1ccccc1)(c1ccccc1)(c1ccccc1)c1ccccc1"), ("Et3NH", 1, "[NH+](CC)(CC)CC"), ("HNEt3", 1, "[NH+](CC)(CC)CC"),
        ("MeOH", 0, "CO"), ("Et3N", 0, "N(CC)(CC)CC"), ("CH2Cl2", 0, "C(Cl)Cl"), ("CHCl3", 0, "C(Cl)(Cl)Cl"), ("H2SO4", 0, "OS(=O)(=O)O"),
        ("HNO3", 0, "O[N+](=O)[O-]"), ("H3PO4", 0, "OP(=O)(O)O"), ("NaOMe", 0, "[O-]C.[Na+]"), ("SbF6", -1, "[Sb-](F)(F)(F)(F)(F)F"),
        ("NTf2", -1, "[N-](S(=O)(=O)C(F)(F)F)S(=O)(=O)C(F)(F)F"), ("TFA", 0, "-"), ("Ac", 0, "-"), ("HOAc", 0, "OC(C)=O"), ("AcOH", 0, "OC(C)=O"),
        ("HCO2H", 0, "C(=O)O"), ("SO3", 0, "S(=O)(=O)=O"), ("NO2", -1, "N(=O)[O-]"), ("H3BO3", 0, "B(O)(O)O"), ("HCO2", -1, "C(=O)[O-]"), ("AlCl4", -1, "[Al-](Cl)(Cl)(Cl)Cl"), ("NMe4", 1, "[N+](C)(C)(C)C"), ("CH3CO2", -1, "[O-]C(C)=O"),
    ];

    const ON_METAL: &[(&str, &str)] = &[
        ("CO", "C#O"), ("OC", "C#O"), ("PPh3", "P(c1ccccc1)(c1ccccc1)c1ccccc1"), ("NEt3", "N(CC)(CC)CC"), ("NCMe", "N#CC"), ("OAc", "OC(C)=O"),
        ("py", "n1ccccc1"), ("P(OMe)3", "P(OC)(OC)OC"), ("SMe2", "S(C)C"), ("PPh2", "P(c1ccccc1)c1ccccc1"), ("Cp", "-"), ("OH2", "O"),
        ("NHMe2", "N(C)C"),
    ];

    #[test]
    fn the_known_labels_stand_for_the_same_groups() {
        check(KNOWN, Site::SINGLE);
    }

    #[test]
    fn labels_are_read_from_their_bond() {
        check(OUTWARD, Site::SINGLE);
        check(DOUBLE, at(2, 0));
        check(MIDDLE, at(2, 0));
    }

    #[test]
    fn labels_written_towards_their_bond_are_turned() {
        check(INWARD, Site::SINGLE);
        // Kept with the bonded atom first, it reads the same and looks as it was typed.
        for (l, w) in INWARD {
            let kept = outward(l, &[Site::SINGLE], true);
            assert!(fault(&kept, Site::SINGLE, w).is_none(), "{l} kept as {kept}");
            assert!(found(&plain(&kept), Site::SINGLE).is_some_and(|f| !f.inward), "{l} kept as {kept}");
        }
    }

    /// The bond points at the bonded atom, on either side of the label.
    #[test]
    fn labels_are_shown_towards_their_bond() {
        for (l, left, right) in [
            ("Bpin", "B|pin", "pin|B|"),
            ("NPhth", "N|Phth", "Phth|N|"),
            ("CH2Bpin", "C|H2Bpin", "pinBH2|C|"),
            ("CO2H", "C|O2H", "HO2|C|"),
            ("OMe", "O|Me", "Me|O|"),
            ("SO2NH2", "S|O2NH2", "H2NO2|S|"),
            ("tBu", "tBu|", "|tBu|"),
            ("Ph", "Ph|", "|Ph|"),
            ("C6H4-4-OMe", "C|6H4-4-OMe", "4-MeOC6|H4|"),
        ] {
            let at = |right: bool| {
                let (t, k) = shown(l, right).unwrap();
                (written(&t[..k]), written(&t[k..=k]), written(&t[k + 1..]))
            };
            let (a, b, c) = at(false);
            assert_eq!(format!("{a}{}|{c}", b.trim_end_matches(|x: char| x.is_ascii_digit())), left.replace("|6", "|"), "{l}");
            let (a, b, c) = at(true);
            assert_eq!(format!("{a}|{b}|{c}"), right, "{l}");
        }
        // Typed from the other side they are kept the usual way round.
        assert_eq!(outward("pinB", &[Site::SINGLE], true), "Bpin");
        assert_eq!(outward("PhthN", &[Site::SINGLE], true), "NPhth");
    }

    #[test]
    fn labels_between_two_others_have_two_ends() {
        check(BETWEEN, Site { bonds: 1, right: 1, charge: 0, metal: false });
    }

    #[test]
    fn labels_that_leave_the_group_open_are_not_read() {
        let faults: Vec<String> = UNREAD.iter().filter_map(|l| fault(l, Site::SINGLE, "-")).collect();
        assert!(faults.is_empty(), "{}", faults.join("\n"));
    }

    #[test]
    fn charges_go_where_they_belong() {
        let mut faults: Vec<String> = CHARGED.iter().filter_map(|(l, q, w)| fault(l, at(1, *q), w)).collect();
        faults.extend(ALONE.iter().filter_map(|(l, q, w)| fault(l, at(0, *q), w)));
        assert!(faults.is_empty(), "{}", faults.join("\n"));
    }

    /// A chain with this label drawn at its end, the bond on the label's left or right.
    fn drawn(label: &str, right: bool) -> (Doc, usize) {
        let mut d = Doc::default();
        let x = if right { -1.0 } else { 1.0 };
        let a = d.add_atom(egui::pos2(0.0, 0.0), 6);
        let b = d.add_atom(egui::pos2(12.0 * x, 7.0), 6);
        let c = d.add_atom(egui::pos2(24.0 * x, 0.0), 0);
        d.add_bond(a, b, 1, crate::doc::Stereo::None);
        d.add_bond(b, c, 1, crate::doc::Stereo::None);
        d.atoms[c].label = Some(label.into());
        (d, c)
    }

    fn files(d: &Doc) -> [Doc; 2] {
        [crate::cdx::read_cdxml(&crate::cdx::write_cdxml(d)).unwrap(), crate::cdx::read_cdx(&crate::cdx::write_cdx(d)).unwrap()]
    }

    #[test]
    fn labels_come_back_from_files() {
        let charged = CHARGED.iter().filter(|x| x.2 != "-").map(|x| (x.0, x.1));
        for (l, q) in OUTWARD.iter().map(|x| (x.0, 0)).chain(charged) {
            for right in [false, true] {
                let (mut d, c) = drawn(l, right);
                d.atoms[c].charge = q;
                d.atoms[c].label = Some(outward(l, &sites(&d, c), false));
                let want = crate::formats::expand_labels(&d);
                assert!(want.atoms.iter().all(|a| a.label.is_none()), "{l}");
                for (k, back) in files(&d).into_iter().enumerate() {
                    let a = &back.atoms[c];
                    assert_eq!((a.label.as_ref(), a.charge), (d.atoms[c].label.as_ref(), q), "{l}, bond on the right: {right}, file {k}");
                    assert!(!a.extra.as_ref().unwrap().behind, "{l}: the file's structure is another, file {k}");
                    assert!(crate::names::same_structure(&crate::formats::expand_labels(&back), &want), "{l}, file {k}");
                }
            }
        }
    }

    /// What ChemDraw writes at the left of a structure is turned to begin with the bonded atom; a
    /// nickname of the user's own stands for the structure the file keeps behind it.
    #[test]
    fn labels_of_other_programs_are_understood() {
        let file = |text: &str, charge: &str, inner: &str| {
            format!(
                r#"<CDXML BondLength="14.4"><page><fragment id="1"><n id="2" p="24 7"/><n id="3" p="36 14"/><n id="4" p="12 14" NodeType="Fragment"{charge}><fragment id="5">{inner}</fragment><t id="6" p="4 18" LabelJustification="Right"><s font="3" size="10" face="96">{text}</s></t></n><b id="7" B="2" E="3"/><b id="8" B="2" E="4"/></fragment></page></CDXML>"#
            )
        };
        let end = r#"<n id="20" p="24 7" NodeType="ExternalConnectionPoint"/><b id="21" B="20" E="10"/>"#;
        let nitrile = format!(r#"<n id="10" p="12 14"/><n id="11" p="0 21" Element="7"/><b id="12" B="10" E="11" Order="3"/>{end}"#);
        let methoxy = format!(r#"<n id="10" p="12 14" Element="8"/><n id="11" p="0 7"/><b id="12" B="10" E="11"/>{end}"#);
        let thiol = format!(r#"<n id="10" p="12 14" Element="16"/><n id="11" p="0 7"/><b id="12" B="10" E="11"/>{end}"#);
        let onium = format!(r#"<n id="10" p="12 14" Element="7" Charge="1"/><n id="11" p="0 7"/><n id="13" p="0 21"/><n id="14" p="6 28"/><b id="12" B="10" E="11"/><b id="15" B="10" E="13"/><b id="16" B="10" E="14"/>{end}"#);
        for (text, charge, inner, label, q, whole) in [
            ("NC", "", &nitrile, "CN", 0, "CCC#N"),
            ("MeO", "", &methoxy, "OMe", 0, "CCOC"),
            ("OMe", "", &methoxy, "OMe", 0, "CCOC"),
            ("Zzz", "", &thiol, "Zzz", 0, "CCSC"),
            ("Me3N+", "", &onium, "NMe3", 1, "CC[N+](C)(C)C"),
            ("Me3N", "", &onium, "NMe3", 1, "CC[N+](C)(C)C"),
        ] {
            let d = crate::cdx::read_cdxml(&file(text, charge, inner)).unwrap();
            let a = d.atoms.iter().find(|a| a.label.is_some()).unwrap();
            assert_eq!((a.label.as_deref(), a.charge), (Some(label), q), "{text}");
            let plain = crate::formats::expand_labels(&d);
            assert!(crate::names::same_structure(&plain, &crate::formats::parse_smiles(whole).unwrap()), "{text}: {}", crate::formats::write_smiles(&plain));
            // The same after saving in either format.
            for back in files(&d) {
                assert!(crate::names::same_structure(&crate::formats::expand_labels(&back), &plain), "{text}");
            }
            let atoms: Vec<usize> = (0..d.atoms.len()).collect();
            let all: Vec<usize> = (0..plain.atoms.len()).collect();
            assert_eq!(crate::chem::atoms_formula(&d, &atoms), crate::chem::atoms_formula(&plain, &all), "{text}");
        }
    }

    #[test]
    fn labels_stand_between_two_others() {
        // (Methyl on the left, ethyl on the right.)
        for (l, want) in [
            ("CONH", "CC(=O)NCC"),
            ("NHCO", "CNC(=O)CC"),
            ("SS", "CSSCC"),
            ("SO2", "CS(=O)(=O)CC"),
            ("NBoc", "CN(CC)C(=O)OC(C)(C)C"),
            ("C(OMe)2", "CC(OC)(OC)CC"),
            ("CH=CH", "CC=CCC"),
            ("CO2", "CC(=O)OCC"),
        ] {
            let mut d = crate::formats::parse_smiles("C*CC").unwrap();
            let s = d.atoms.iter().position(|a| a.label.is_some()).unwrap();
            if d.atoms[0].pos.x > d.atoms[2].pos.x {
                d.atoms.iter_mut().for_each(|a| a.pos.x = -a.pos.x);
            }
            d.atoms[s].label = Some(l.into());
            settle(&mut d, s);
            assert_eq!(d.atoms[s].label.as_deref(), Some(l));
            let e = crate::formats::expand_labels(&d);
            assert!(crate::names::same_structure(&e, &crate::formats::parse_smiles(want).unwrap()), "{l}: {}", crate::formats::write_smiles(&e));
            for back in files(&d) {
                assert!(crate::names::same_structure(&crate::formats::expand_labels(&back), &e), "{l}");
            }
        }
        // The configuration of a double bond in a label is not stated.
        let mut d = crate::formats::parse_smiles("C*CC").unwrap();
        let s = d.atoms.iter().position(|a| a.label.is_some()).unwrap();
        d.atoms[s].label = Some("CH=CH".into());
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some("(2Ξ)-pent-2-ene"));
    }

    /// The structure behind a label with two bonds is saved with a connection point for each of
    /// them, and one from a file is written back as it was.
    #[test]
    fn structures_of_labels_between_two_others_are_saved() {
        let ends = r#"<n id="20" p="0 7" NodeType="ExternalConnectionPoint"/><n id="22" p="24 7" NodeType="ExternalConnectionPoint"/><b id="21" B="20" E="10"/><b id="23" B="22" E="10"/>"#;
        let file = format!(
            r#"<CDXML BondLength="14.4"><page><fragment id="1"><n id="2" p="0 7"/><n id="3" p="12 14" NodeType="Fragment"><fragment id="5"><n id="10" p="12 14" Element="7"/><n id="11" p="12 28"/><b id="12" B="10" E="11"/>{ends}</fragment><t id="6" p="8 18"><s font="3" size="10" face="96">Zzz</s></t></n><n id="4" p="24 7"/><b id="7" B="2" E="3"/><b id="8" B="3" E="4"/></fragment></page></CDXML>"#
        );
        let d = crate::cdx::read_cdxml(&file).unwrap();
        let amine = crate::formats::parse_smiles("CN(C)C").unwrap();
        assert!(crate::names::same_structure(&crate::formats::expand_labels(&d), &amine));
        // (Each of the two formats, and from the one into the other.)
        for back in files(&d) {
            for again in files(&back) {
                assert!(crate::names::same_structure(&crate::formats::expand_labels(&again), &amine));
            }
        }
        // Labels typed in Formula, methyl on the left and ethyl on the right.
        for (l, count) in [("NMe", 2), ("CONH", 2), ("NHCO", 2), ("CH2CH2", 2)] {
            let mut d = crate::formats::parse_smiles("C*CC").unwrap();
            let s = d.atoms.iter().position(|a| a.label.is_some()).unwrap();
            if d.atoms[0].pos.x > d.atoms[2].pos.x {
                d.atoms.iter_mut().for_each(|a| a.pos.x = -a.pos.x);
            }
            d.atoms[s].label = Some(l.into());
            let out = crate::cdx::write_cdxml(&d);
            assert!(out.contains("NodeType=\"Fragment\"") && out.contains("BondOrdering") && out.contains("ConnectionOrder"), "{out}");
            assert_eq!(out.matches("\"ExternalConnectionPoint\"").count(), count, "{l}");
            for back in files(&d) {
                assert!(!back.atoms[s].extra.as_ref().unwrap().behind, "{l}: the file's structure is another");
                assert!(crate::names::same_structure(&crate::formats::expand_labels(&back), &crate::formats::expand_labels(&d)), "{l}");
            }
        }
    }

    /// A label gives the same spectra, properties and formula as its group drawn out.
    #[test]
    fn labels_count_as_their_groups() {
        let mut faults = Vec::new();
        for (l, _) in OUTWARD.iter().chain(KNOWN).chain(INWARD) {
            let (mut d, c) = drawn(l, false);
            settle(&mut d, c);
            let e = crate::formats::expand_labels(&d);
            let (of_d, of_e): (Vec<usize>, Vec<usize>) = ((0..d.atoms.len()).collect(), (0..e.atoms.len()).collect());
            if crate::chem::atoms_formula(&d, &of_d) != crate::chem::atoms_formula(&e, &of_e) {
                faults.push(format!("{l}: formula"));
            }
            let peaks = |x: &Doc, all: &[usize]| {
                let p = crate::nmr::predict(x, all);
                let round = |v: &[crate::nmr::Peak]| {
                    let mut v: Vec<(i64, usize)> = v.iter().map(|p| ((p.shift * 100.0).round() as i64, p.count as usize)).collect();
                    v.sort();
                    v
                };
                (round(&p.h), round(&p.c), p.skipped.clone())
            };
            if peaks(&d, &of_d) != peaks(&e, &of_e) {
                faults.push(format!("{l}: {:?} and {:?}", peaks(&d, &of_d), peaks(&e, &of_e)));
            }
            let rows = |x: &Doc, all: &[usize]| crate::props::rows(&crate::props::compute(x, all)).into_iter().map(|r| (r.0, r.1)).collect::<Vec<_>>();
            if rows(&d, &of_d) != rows(&e, &of_e) {
                faults.push(format!("{l}: properties"));
            }
            let some = |x: &Doc, all: &[usize]| { let p = crate::chem::properties(x, all); (p.heavy_atoms, p.rings, p.donors, p.acceptors, p.rotatable) };
            if some(&d, &of_d) != some(&e, &of_e) {
                faults.push(format!("{l}: counts"));
            }
        }
        assert!(faults.is_empty(), "{}", faults.join("\n"));
    }

    #[test]
    fn charges_are_told_from_counts() {
        for (text, bonds, want) in [
            ("NMe3+", 1, ("NMe3", 1)),
            ("N2+", 1, ("N2", 1)),
            ("N2+", 0, ("N2", 1)),
            ("CO2-", 1, ("CO2", -1)),
            ("SO3\u{2212}", 1, ("SO3", -1)),
            ("SO42-", 0, ("SO4", -2)),
            ("CO32-", 0, ("CO3", -2)),
            ("PO43-", 0, ("PO4", -3)),
            ("Fe3+", 0, ("Fe", 3)),
            ("Ca2+", 0, ("Ca", 2)),
            ("Ca++", 0, ("Ca", 2)),
            ("Na+", 0, ("Na", 1)),
            ("O2-", 0, ("O", -2)),
            ("S2-", 0, ("S", -2)),
            ("NH4+", 0, ("NH4", 1)),
            ("H3O+", 0, ("H3O", 1)),
            ("NH3+", 1, ("NH3", 1)),
            ("BF4-", 0, ("BF4", -1)),
            ("PF6-", 0, ("PF6", -1)),
            ("I3-", 0, ("I3", -1)),
            ("N3-", 0, ("N3", -1)),
            ("O-", 1, ("O", -1)),
            ("Hg22+", 0, ("Hg2", 2)),
            ("NEt4+", 0, ("NEt4", 1)),
        ] {
            let (t, q) = split_charge(text, 0, &[at(bonds, 0)]);
            assert_eq!((t.as_str(), q), want, "{text}");
        }
    }

    #[test]
    fn ligands_give_a_lone_pair_to_a_metal() {
        check(ON_METAL, Site { metal: true, ..Site::SINGLE });
    }
}
