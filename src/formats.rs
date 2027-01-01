//! Open chemistry formats: SMILES, MDL molfile (V2000/V3000), SDfile,
//! reaction molfile (RXN V2000/V3000) and Chemical Markup Language (CML).

use crate::chem;
use crate::doc::*;
use crate::elements;
use crate::lang::tr;
use crate::xml;
use egui::{Vec2, pos2, vec2};
use std::collections::HashMap;

// ---------------------------------------------------------------------------
// SMILES

/// Neighbours of an atom in the order they are written, for its @ / @@ mark.
#[derive(Clone, Copy, PartialEq)]
enum Slot {
    Atom(usize),
    H,
    Ring(u32),
}

pub fn parse_smiles(s: &str) -> Result<Doc, String> {
    parse_smiles_with(s, None)
}

/// Read SMILES, let `orient` turn or mirror the laid-out drawing, then draw @ / @@ centres
/// with a wedged or hashed bond so the drawing has the written handedness.
pub fn parse_smiles_oriented(s: &str, orient: &dyn Fn(&mut Doc)) -> Result<Doc, String> {
    parse_smiles_with(s, Some(orient))
}

/// The other way round: these atoms with the hydrogens that fill their usual bonding number
/// written, where nothing is said of them. An ion, a radical and an atom alone stay as they are.
pub(crate) fn usual_h_stated(mut d: Doc) -> Doc {
    for i in 0..d.atoms.len() {
        let a = &d.atoms[i];
        if !matches!(a.el, 50 | 51 | 82 | 83) || !matches!(a.charge, 0 | -1) || a.radical != 0 || a.label.is_some() || a.hydrogens.is_some() {
            continue;
        }
        let used = d.bond_order_sum(i);
        // (The anion of a hydride is a hydrogen short: "stannanide", "stibanide".)
        let usual = match (a.el, a.charge) {
            (50 | 82, 0) => 4,
            (50 | 82, _) => 3,
            (_, 0) if used <= 3 => 3,
            (_, 0) => 5,
            _ => 2,
        };
        if (used > 0 || a.charge < 0) && used < usual {
            d.atoms[i].hydrogens = Some((usual - used) as u8);
        }
    }
    d
}

/// The drawing with the hydrogens of tin, lead, antimony and bismuth left unsaid where they fill
/// the atom's usual bonding number (4 and 3, 5 with four bonds or more), as the names take them to
/// be there. None where no atom has such hydrogens stated, and for a hydride with nothing or only
/// halogens on it ("distannane", "dichlorostannane"), whose hydrogens tell it from the bare atoms
/// and from the salts of the metal.
pub(crate) fn usual_h_unsaid(d: &Doc) -> Option<Doc> {
    if d.atoms.iter().all(|a| matches!(a.el, 8 | 9 | 16 | 17 | 34 | 35 | 50..=53 | 82 | 83)) {
        return None;
    }
    let fills = |i: usize| {
        let a = &d.atoms[i];
        let used = d.bond_order_sum(i) + a.radical as i32;
        let usual = match a.el {
            50 | 82 => 4,
            51 | 83 if used <= 3 => 3,
            51 | 83 => 5,
            _ => return false,
        };
        // (A bond to another metal becomes a charge: "CCCC[SnH2][Li]" is a stannanide.)
        let to_metal = || d.neighbors(i).iter().any(|&j| !matches!(d.atoms[j].el, 50 | 51 | 82 | 83) && crate::doc::is_metal_el(d.atoms[j].el));
        a.charge == 0 && a.label.is_none() && used > 0 && a.hydrogens.is_some_and(|h| h > 0 && used + h as i32 == usual) && !to_metal()
    };
    let at: Vec<usize> = (0..d.atoms.len()).filter(|&i| fills(i)).collect();
    if at.is_empty() {
        return None;
    }
    let mut out = d.clone();
    for i in at {
        out.atoms[i].hydrogens = None;
    }
    Some(out)
}

fn parse_smiles_with(s: &str, orient: Option<&dyn Fn(&mut Doc)>) -> Result<Doc, String> {
    let s = s.trim();
    // "*Cl.OC(=O)c1ccccc1 |m:0:5.6.7.8.9|": the group at atom 0 is on one of the atoms after it.
    if let Some((text, places)) = s.split_once(char::is_whitespace).and_then(|(t, x)| Some((t, open_places(x)?))) {
        let mut d = parse_smiles_with(text, orient)?;
        for (at, list) in places {
            if at < d.atoms.len() && d.degree(at) == 1 && list.iter().all(|&i| i < d.atoms.len()) && matches!(d.atoms[at].label.as_deref(), Some("R" | "*")) {
                d.atoms[at].label = Some("*".into());
                d.atoms[at].among = Some(Box::new(list));
            }
        }
        crate::variable::gather(&mut d);
        return Ok(d);
    }
    let s = s.split_whitespace().next().unwrap_or("");
    if s.is_empty() {
        return Err(tr("empty SMILES").into());
    }
    let mut d = Doc::default();
    let mut arom: Vec<bool> = Vec::new();
    let mut bond_arom: Vec<bool> = Vec::new();
    let mut explicit_h: Vec<Option<i32>> = Vec::new();
    let mut stack: Vec<usize> = Vec::new();
    let mut prev: Option<usize> = None;
    let mut pending: Option<(u8, Stereo)> = None;
    let mut rings: HashMap<u32, (usize, Option<u8>)> = HashMap::new();
    let mut chir: Vec<u8> = Vec::new();
    let mut slots: Vec<Vec<Slot>> = Vec::new();
    // "/" and "\": the direction of single bonds next to double bonds, as written:
    // (atom written first, atom written second, +1 for "/", -1 for "\").
    let mut dirs: Vec<(usize, usize, i8)> = Vec::new();
    let mut pending_dir: Option<i8> = None;
    let mut ring_dir: HashMap<u32, i8> = HashMap::new();
    // The atoms an arrow leads away from, and an arrow to be drawn (true: from the atom before it).
    let mut donors: Vec<usize> = Vec::new();
    let mut arrow: Option<bool> = None;
    let mut ring_arrow: HashMap<u32, bool> = HashMap::new();
    let ch: Vec<char> = s.chars().collect();
    let mut i = 0;
    let connect = |d: &mut Doc, bond_arom: &mut Vec<bool>, arom: &Vec<bool>, a: usize, b: usize, ord: Option<u8>| {
        let o = ord.unwrap_or(1);
        if d.add_bond(a, b, o, Stereo::None).is_some() && d.bonds.len() > bond_arom.len() {
            bond_arom.push(ord.is_none() && arom[a] && arom[b]);
        }
    };
    while i < ch.len() {
        let c = ch[i];
        match c {
            '(' => {
                stack.push(prev.ok_or(tr("branch before atom"))?);
                i += 1;
            }
            ')' => {
                prev = Some(stack.pop().ok_or(tr("unbalanced )"))?);
                i += 1;
            }
            // "[N]->[Pt]", "[Pt]<-[N]": the arrow of a donor's bond to a metal, drawn as a line.
            '-' if ch.get(i + 1) == Some(&'>') => { pending = Some((1, Stereo::None)); arrow = Some(true); i += 2; }
            '<' if ch.get(i + 1) == Some(&'-') => { pending = Some((1, Stereo::None)); arrow = Some(false); i += 2; }
            '-' => { pending = Some((1, Stereo::None)); i += 1; }
            '=' => { pending = Some((2, Stereo::None)); i += 1; }
            '#' => { pending = Some((3, Stereo::None)); i += 1; }
            '$' => { pending = Some((3, Stereo::None)); i += 1; }
            ':' => { pending = None; i += 1; }
            '/' | '\\' => {
                pending = Some((1, Stereo::None));
                pending_dir = Some(if c == '/' { 1 } else { -1 });
                i += 1;
            }
            '.' => { prev = None; pending = None; pending_dir = None; i += 1; }
            '%' | '0'..='9' => {
                let num: u32 = if c == '%' && ch.get(i + 1) == Some(&'(') {
                    // "%(123)": ring numbers past 99.
                    let close = ch[i..].iter().position(|&x| x == ')').ok_or(tr("bad ring number"))? + i;
                    let n: String = ch[i + 2..close].iter().collect();
                    i = close + 1;
                    n.parse().map_err(|_| tr("bad ring number"))?
                } else if c == '%' {
                    let n: String = ch[i + 1..(i + 3).min(ch.len())].iter().collect();
                    i += 3;
                    n.parse().map_err(|_| tr("bad ring number"))?
                } else {
                    i += 1;
                    c.to_digit(10).unwrap()
                };
                let cur = prev.ok_or(tr("ring bond before atom"))?;
                let ord = pending.take().map(|p| p.0);
                let dir = pending_dir.take();
                let from_here = arrow.take();
                if let Some((other, o2)) = rings.remove(&num) {
                    match (ring_arrow.remove(&num), from_here) {
                        (Some(from), _) => donors.push(if from { other } else { cur }),
                        (None, Some(from)) => donors.push(if from { cur } else { other }),
                        _ => {}
                    }
                    // A mark at the opening digit reads from there; one here, from this atom.
                    match (ring_dir.remove(&num), dir) {
                        (Some(dd), _) => dirs.push((other, cur, dd)),
                        (None, Some(dd)) => dirs.push((cur, other, dd)),
                        _ => {}
                    }
                    connect(&mut d, &mut bond_arom, &arom, other, cur, ord.or(o2));
                    slots[cur].push(Slot::Atom(other));
                    if let Some(sl) = slots[other].iter_mut().find(|x| **x == Slot::Ring(num)) {
                        *sl = Slot::Atom(cur);
                    }
                } else {
                    if let Some(dd) = dir {
                        ring_dir.insert(num, dd);
                    }
                    if let Some(from) = from_here {
                        ring_arrow.insert(num, from);
                    }
                    rings.insert(num, (cur, ord));
                    slots[cur].push(Slot::Ring(num));
                }
            }
            '[' => {
                let j = ch[i..].iter().position(|&x| x == ']').ok_or(tr("unclosed ["))? + i;
                let inner: String = ch[i + 1..j].iter().collect();
                i = j + 1;
                // "[!13C]": no atom, but the nuclide of the atom it is written beside. The name
                // reader's own notation for a nuclide descriptor ("(1-¹³C)"), which says what an
                // atom is without knowing how many hydrogens it has.
                if let Some(mark) = inner.strip_prefix('!') {
                    let digits: String = mark.chars().take_while(|c| c.is_ascii_digit()).collect();
                    // "[!3*]": the atom is one that the name's stereodescriptor number 3 names.
                    if &mark[digits.len()..] == "*" {
                        let at = prev.ok_or(tr("branch before atom"))?;
                        let k: u32 = digits.parse().map_err(|_| tr("unknown element"))?;
                        if k < 32 {
                            d.atoms[at].tags |= 1 << k;
                        }
                        pending = None;
                        pending_dir = None;
                        continue;
                    }
                    let z = elements::by_symbol(&mark[digits.len()..]).ok_or(tr("unknown element"))?;
                    let at = prev.ok_or(tr("branch before atom"))?;
                    if d.atoms[at].el != z || d.atoms[at].isotope != 0 {
                        return Err(tr("unknown element").into());
                    }
                    d.atoms[at].isotope = digits.parse().map_err(|_| tr("unknown element"))?;
                    pending = None;
                    pending_dir = None;
                    continue;
                }
                let (z, is_arom, hcount, charge, iso, chirality) = parse_bracket(&inner)?;
                let idx = d.add_atom(pos2(0.0, 0.0), z);
                d.atoms[idx].charge = charge as i8;
                d.atoms[idx].isotope = iso;
                arom.push(is_arom);
                explicit_h.push(Some(hcount));
                chir.push(chirality);
                slots.push(Vec::new());
                if let Some(p) = prev {
                    let ord = pending.take().map(|x| x.0);
                    if let Some(dd) = pending_dir.take() {
                        dirs.push((p, idx, dd));
                    }
                    if let Some(from) = arrow.take() {
                        donors.push(if from { p } else { idx });
                    }
                    connect(&mut d, &mut bond_arom, &arom, p, idx, ord);
                    slots[idx].push(Slot::Atom(p));
                    slots[p].push(Slot::Atom(idx));
                }
                if hcount == 1 {
                    slots[idx].push(Slot::H);
                }
                prev = Some(idx);
            }
            '*' => {
                let idx = d.add_atom(pos2(0.0, 0.0), 0);
                d.atoms[idx].label = Some("R".into());
                arom.push(false);
                explicit_h.push(None);
                chir.push(0);
                slots.push(Vec::new());
                if let Some(p) = prev {
                    let ord = pending.take().map(|x| x.0);
                    if let Some(dd) = pending_dir.take() {
                        dirs.push((p, idx, dd));
                    }
                    if let Some(from) = arrow.take() {
                        donors.push(if from { p } else { idx });
                    }
                    connect(&mut d, &mut bond_arom, &arom, p, idx, ord);
                    slots[idx].push(Slot::Atom(p));
                    slots[p].push(Slot::Atom(idx));
                }
                prev = Some(idx);
                i += 1;
            }
            _ if c.is_ascii_alphabetic() => {
                let two: String = ch[i..(i + 2).min(ch.len())].iter().collect();
                let (sym, len, is_arom) = if two == "Cl" || two == "Br" {
                    (two.clone(), 2, false)
                } else if "BCNOPSFI".contains(c) {
                    (c.to_string(), 1, false)
                } else if "bcnops".contains(c) {
                    (c.to_ascii_uppercase().to_string(), 1, true)
                } else {
                    return Err(trf!("unexpected '{}'", c));
                };
                let z = elements::by_symbol(&sym).ok_or(tr("unknown element"))?;
                let idx = d.add_atom(pos2(0.0, 0.0), z);
                arom.push(is_arom);
                explicit_h.push(None);
                chir.push(0);
                slots.push(Vec::new());
                if let Some(p) = prev {
                    let ord = pending.take().map(|x| x.0);
                    if let Some(dd) = pending_dir.take() {
                        dirs.push((p, idx, dd));
                    }
                    if let Some(from) = arrow.take() {
                        donors.push(if from { p } else { idx });
                    }
                    connect(&mut d, &mut bond_arom, &arom, p, idx, ord);
                    slots[idx].push(Slot::Atom(p));
                    slots[p].push(Slot::Atom(idx));
                }
                prev = Some(idx);
                i += len;
            }
            _ => return Err(trf!("unexpected '{}'", c)),
        }
    }
    if !rings.is_empty() {
        return Err(tr("unclosed ring").into());
    }
    kekulize(&mut d, &arom, &bond_arom, &explicit_h, &donors)?;
    // Bracket atoms with unusual hydrogen counts: show as radicals so the count matches.
    for (k, h) in explicit_h.iter().enumerate() {
        if let Some(h) = h {
            let imp = d.implicit_h(k);
            // More hydrogens than the bonds leave room for, on an atom that has a higher
            // bonding number of its own: the count is kept, and a name says it with a λ mark
            // ("[SH2]" in a ring is a λ⁴ sulfur). Nitrogen, oxygen and the ions are left out —
            // a stated count on those is usually the writer's shorthand, and the bonds say it.
            let el = d.atoms[k].el;
            let used = d.bond_order_sum(k) + d.atoms[k].radical as i32;
            // (Tin, lead, antimony and bismuth hold no hydrogens that are not written:
            // "[SnH](C)(C)C", tributyltin hydride.)
            let usual: &[i32] = match el {
                50 | 82 => &[2, 4],
                51 | 83 => &[3, 5],
                _ => elements::valences(el),
            };
            if imp < *h
                && d.atoms[k].label.is_none()
                && (1..=8).contains(h)
                && d.atoms[k].charge == 0
                && matches!(el, 14 | 15 | 16 | 32 | 33 | 34 | 50 | 51 | 52 | 82 | 83 | 17 | 35 | 53)
                && usual.contains(&(used + *h))
            {
                d.atoms[k].hydrogens = Some(*h as u8);
            }
            // The hydrogens written on a metal ("Cl[ZnH]"), and those written on a donor atom
            // beside one, which tell water from hydroxide and a thiol from its anion ("[OH2][Fe]").
            let beside_metal = || d.neighbors(k).iter().any(|&j| crate::doc::is_metal_el(d.atoms[j].el));
            if imp < *h
                && d.atoms[k].label.is_none()
                && d.atoms[k].charge == 0
                && (1..=8).contains(h)
                && (crate::doc::is_metal_el(el) && !matches!(el, 50 | 82 | 83) || matches!(el, 7 | 8 | 15 | 16 | 33 | 34) && *h <= 3 && beside_metal())
            {
                d.atoms[k].hydrogens = Some(*h as u8);
            }
            // An amine oxide with its oxygen atom drawn by a double bond, and the hydrogens written:
            // "CC[NH2]=O" is no nitroso compound.
            if el == 7 && *h > 0 && d.atoms[k].charge == 0 && d.atoms[k].label.is_none() && used + *h == 5 {
                let oxo = d.neighbors(k).into_iter().find(|&o| d.atoms[o].el == 8 && d.atoms[o].charge == 0 && d.neighbors(o).len() == 1 && d.find_bond(k, o).is_some_and(|b| d.bonds[b].order == 2));
                if let Some((o, b)) = oxo.and_then(|o| Some((o, d.find_bond(k, o)?))) {
                    d.bonds[b].order = 1;
                    d.atoms[k].charge = 1;
                    d.atoms[o].charge = -1;
                    continue;
                }
            }
            // The hydrogens of a metal hydride ion: "[MgH+]".
            if imp == 0 && d.atoms[k].charge > 0 && (1..=3).contains(h) && matches!(el, 4 | 12 | 13 | 20 | 30 | 31 | 38 | 48 | 49 | 50 | 56 | 80 | 81 | 82) {
                d.atoms[k].hydrogens = Some(*h as u8);
            }
            // A cation of carbon with two hydrogens more than its own count is no "-ylium" ion:
            // the count is kept ("[CH5+]").
            if el == 6 && *h > imp && d.atoms[k].charge == 1 && d.atoms[k].label.is_none() && d.atoms[k].radical == 0 {
                d.atoms[k].hydrogens = Some(*h as u8);
                continue;
            }
            // A bare ion of a half-metal, which holds no hydrogens: "[Ge+2]".
            if *h == 0 && d.atoms[k].charge >= 2 && d.neighbors(k).is_empty() && matches!(el, 5 | 14 | 32 | 33 | 34 | 51 | 52) {
                d.atoms[k].hydrogens = Some(0);
                continue;
            }
            // An anion written with two hydrogens more than its own count has taken a hydride
            // ion: "[PH4-]" is the phosphanuide ion and "[SiH5-]" the silanuide ion (P-72.3).
            // The stated count is kept, so the bonds say it.
            if *h == imp + 2 && d.atoms[k].charge == -1 && d.atoms[k].radical == 0 && d.atoms[k].label.is_none() && (0..=6).contains(h) {
                d.atoms[k].hydrogens = Some(*h as u8);
                continue;
            }
            // A cation written with two hydrogens fewer than its onium count is a centre short
            // of a bond, not a radical: "C[O+]" is the methoxylium ion, named "-ylium"
            // (P-73.2). The stated count is kept, so the bonds say it.
            if imp - *h == 2 && d.atoms[k].charge == 1 && d.atoms[k].radical == 0 && d.atoms[k].label.is_none() && (0..=6).contains(h) {
                d.atoms[k].hydrogens = Some(*h as u8);
                continue;
            }
            // Two charges on one atom that is short of two bonds, four hydrogens fewer than
            // its count: "CC[N+2]" is the ethylazanebis(ylium) ion (P-73.2.3.4).
            if imp - *h == 4 && d.atoms[k].charge == 2 && d.atoms[k].radical == 0 && d.atoms[k].label.is_none() && (0..=4).contains(h) && matches!(d.atoms[k].el, 7 | 15 | 33) {
                d.atoms[k].hydrogens = Some(*h as u8);
                continue;
            }
            if imp > *h && d.atoms[k].label.is_none() {
                let diff = imp - h;
                // (Two short on a half-metal or phosphorus that holds something: "C[Si]C".)
                let held = diff == 2 && matches!(el, 5 | 14 | 15 | 32 | 33) && (*h > 0 || !d.neighbors(k).is_empty());
                if matches!(el, elements::C | elements::N | elements::O) || held || (diff == 1 && !elements::valences(el).is_empty()) {
                    d.atoms[k].radical = diff.min(2) as u8;
                }
            }
        }
    }
    let bare = (orient.is_none() && !dirs.is_empty()).then(|| d.clone());
    chem::layout(&mut d);
    if let Some(orient) = orient {
        orient(&mut d);
    }
    let before: Vec<egui::Pos2> = d.atoms.iter().map(|a| a.pos).collect();
    let mut otherwise = set_double_bond_geometry(&mut d, &dirs);
    // Turning a double bond to its written configuration changes the shape of the drawing:
    // it is oriented again (unless the caller has its own orientation).
    if orient.is_none() && d.atoms.iter().zip(&before).any(|(a, p)| (a.pos - *p).length() > 0.5) {
        chem::reorient(&mut d, true);
        // (Letters were parted before the turn; where they meet again, the drawing made without
        // that may have more room.)
        if let Some(mut plain) = bare.filter(|_| crate::rows::crowded(&d)) {
            chem::layout_plainly(&mut plain);
            let other = set_double_bond_geometry(&mut plain, &dirs);
            chem::reorient(&mut plain, false);
            if crate::rows::roomier(&mut d, plain) {
                otherwise = other;
            }
        }
    }
    // The lone pair of a sulfoxide or a phosphane stands where an unwritten hydrogen would.
    for c in 0..d.atoms.len() {
        if chir[c] != 0 && slots[c].len() == 3 && !slots[c].contains(&Slot::H) && crate::cip::hetero_centre(&d, c) == Some(true) {
            let after = matches!(slots[c][0], Slot::Atom(p) if p < c) as usize;
            slots[c].insert(after, Slot::H);
        }
    }
    let implied = imply_bridgeheads(&d, &mut chir, &mut slots);
    assign_wedges(&mut d, &chir, &slots);
    if !implied.is_empty() {
        // A wedge only where it tells something: an implied bridgehead that is no centre keeps
        // its plain bonds.
        let centres = crate::cip::descriptors(&d).centres;
        for c in implied {
            if !centres.contains_key(&c) {
                for b in d.bonds.iter_mut().filter(|b| b.a == c && matches!(b.stereo, Stereo::Wedge | Stereo::Hash)) {
                    b.stereo = Stereo::None;
                }
            }
        }
    }
    mark_unstated_double_bonds(&mut d, &dirs, &otherwise);
    Ok(d)
}

/// A double bond that could be E or Z and has no "/" or "\" on both sides is of
/// unspecified configuration, and is drawn so, with a wavy bond: the layout had to put it one way
/// or the other, and that is not something the SMILES said. So is one of those in `otherwise`,
/// which the ring could not be drawn with as they are written, and what stands beside it.
fn mark_unstated_double_bonds(d: &mut Doc, dirs: &[(usize, usize, i8)], otherwise: &[usize]) {
    if !d.bonds.iter().any(|b| b.order == 2) {
        return;
    }
    let stated = |c: usize, other: usize| {
        d.neighbors(c).into_iter().filter(|&x| x != other).any(|x| dirs.iter().any(|&(p, q, _)| (p, q) == (x, c) || (p, q) == (c, x)))
    };
    let next = |x: usize, y: usize| {
        let (x, y) = (&d.bonds[x], &d.bonds[y]);
        d.bonds.iter().any(|b| b.order == 1 && ((b.a == x.a || b.a == x.b) && (b.b == y.a || b.b == y.b) || (b.b == x.a || b.b == x.b) && (b.a == y.a || b.a == y.b)))
    };
    let open: Vec<usize> = (0..d.bonds.len())
        .filter(|&bi| d.bonds[bi].order == 2)
        .filter(|&bi| !(stated(d.bonds[bi].a, d.bonds[bi].b) && stated(d.bonds[bi].b, d.bonds[bi].a)) || otherwise.iter().any(|&o| o == bi || next(o, bi)))
        .collect();
    if !open.is_empty() {
        crate::cip::mark_undefined(d, &open);
    }
}

/// Draw each double bond marked with "/" and "\" cis or trans as written: where the layout
/// put it the other way, one side is mirrored across the bond (only for bonds outside rings).
/// Returns those that could not be drawn as written.
fn set_double_bond_geometry(d: &mut Doc, dirs: &[(usize, usize, i8)]) -> Vec<usize> {
    if dirs.is_empty() {
        return Vec::new();
    }
    // The side of neighbour x as seen from atom a: + or − (SMILES rules: "x/a" is +, "a/x" −).
    let side = |a: usize, x: usize| -> Option<i8> {
        dirs.iter().find_map(|&(p, q, s)| if (p, q) == (x, a) { Some(s) } else if (p, q) == (a, x) { Some(-s) } else { None })
    };
    let rings = chem::sssr(d);
    let ring_bonds = chem::ring_bonds(d, &rings);
    let pick = |d: &Doc, c: usize, other: usize| d.neighbors(c).into_iter().filter(|&x| x != other).find_map(|x| side(c, x).map(|s| (x, s)));
    let turn_open = |d: &mut Doc| {
        for bi in 0..d.bonds.len() {
            let (a, b) = (d.bonds[bi].a, d.bonds[bi].b);
            if d.bonds[bi].order != 2 || ring_bonds.contains(&bi) {
                continue;
            }
            let (Some((x, sx)), Some((y, sy))) = (pick(d, a, b), pick(d, b, a)) else { continue };
            // Equal sides: cis; opposite: trans.
            let want_cis = sx == sy;
            // Where the layout, making room, has pulled a substituent into line with the double bond,
            // it is bent back to the usual angle first: in line, the bond would show no configuration
            // at all, and the SMILES states one.
            for (c, other, sub) in [(a, b, x), (b, a, y)] {
                let (pc, po, ps) = (d.atoms[c].pos, d.atoms[other].pos, d.atoms[sub].pos);
                let (v, w) = (po - pc, ps - pc);
                let angle = (v.x * w.y - v.y * w.x).atan2(v.x * w.x + v.y * w.y);
                if angle.abs().to_degrees() <= 150.0 {
                    continue;
                }
                let mut branch = vec![sub];
                let mut k = 0;
                while k < branch.len() {
                    for n in d.neighbors(branch[k]) {
                        if n != c && !branch.contains(&n) {
                            branch.push(n);
                        }
                    }
                    k += 1;
                }
                // Part of a ring with the double-bond atom: it cannot be turned on its own.
                if branch.contains(&other) || d.neighbors(c).iter().any(|n| *n != sub && branch.contains(n)) {
                    continue;
                }
                let turn = 120f32.to_radians().copysign(angle) - angle;
                let (sin, cos) = turn.sin_cos();
                for &u in &branch {
                    let p = d.atoms[u].pos - pc;
                    d.atoms[u].pos = pc + egui::vec2(p.x * cos - p.y * sin, p.x * sin + p.y * cos);
                }
            }
            let (pa, pb) = (d.atoms[a].pos, d.atoms[b].pos);
            let axis = pb - pa;
            let (Some(cx), Some(cy)) = (crate::cip::drawn_side(d, a, b, x), crate::cip::drawn_side(d, b, a, y)) else { continue };
            if (cx == cy) == want_cis {
                continue;
            }
            // Mirror b's side (everything reached from b without crossing a) across the axis.
            let mut side_atoms = vec![b];
            let mut k = 0;
            while k < side_atoms.len() {
                let u = side_atoms[k];
                for v in d.neighbors(u) {
                    if v != a && !side_atoms.contains(&v) {
                        side_atoms.push(v);
                    }
                }
                k += 1;
            }
            if side_atoms.contains(&a) {
                continue;
            }
            let len2 = axis.length_sq();
            if len2 < 1e-6 {
                continue;
            }
            for &u in &side_atoms {
                let p = d.atoms[u].pos - pa;
                let t = (p.x * axis.x + p.y * axis.y) / len2;
                let foot = axis * t;
                let m = foot * 2.0 - p;
                d.atoms[u].pos = pa + m;
            }
        }
    };
    turn_open(d);
    // A ring of eight and more can hold a trans double bond. The ring cannot be turned over, so
    // the neighbours of one end are set across the bond, as such a bond is drawn: of the end that
    // leaves more double bonds as they were written, since two of them may stand side by side.
    let as_written = |d: &Doc, bi: usize| -> Option<bool> {
        let (a, b) = (d.bonds[bi].a, d.bonds[bi].b);
        let ((x, sx), (y, sy)) = (pick(d, a, b)?, pick(d, b, a)?);
        Some((crate::cip::drawn_side(d, a, b, x)? == crate::cip::drawn_side(d, b, a, y)?) == (sx == sy))
    };
    let large: Vec<usize> = (0..d.bonds.len())
        .filter(|bi| d.bonds[*bi].order == 2 && ring_bonds.contains(bi))
        .filter(|&bi| rings.iter().filter(|r| r.contains(&d.bonds[bi].a) && r.contains(&d.bonds[bi].b)).all(|r| r.len() >= 8))
        .collect();
    // (A double bond of a small ring has one form only, whatever marks its neighbours put beside it.)
    let marked: Vec<usize> = (0..d.bonds.len())
        .filter(|bi| d.bonds[*bi].order == 2 && (!ring_bonds.contains(bi) || large.contains(bi)))
        .filter(|&bi| pick(d, d.bonds[bi].a, d.bonds[bi].b).is_some() && pick(d, d.bonds[bi].b, d.bonds[bi].a).is_some())
        .collect();
    let large: Vec<usize> = large.into_iter().filter(|bi| marked.contains(bi)).collect();
    let otherwise = |d: &Doc| -> Vec<usize> { marked.iter().copied().filter(|&bi| as_written(d, bi) != Some(true)).collect() };
    if large.iter().all(|&bi| as_written(d, bi) == Some(true)) {
        return otherwise(d);
    }
    // One move changes how a neighbouring double bond is seen, so the best few drawings of each
    // round are taken further: those with more double bonds as written, fewer that show nothing,
    // and fewer atoms of small rings moved.
    let small: Vec<usize> = rings.iter().filter(|r| r.len() < 8).flatten().copied().collect();
    let score = |d: &Doc, spoilt: usize| {
        let seen: Vec<Option<bool>> = marked.iter().map(|&bi| as_written(d, bi)).collect();
        (seen.iter().filter(|x| **x != Some(true)).count(), seen.iter().filter(|x| x.is_none()).count(), spoilt)
    };
    let mut best = (score(d, 0), d.clone());
    let mut beam = vec![best.clone()];
    for _ in 0..(2 * large.len()).min(12) {
        if best.0.0 == 0 {
            break;
        }
        let mut next: Vec<((usize, usize, usize), Doc)> = Vec::new();
        for (was, from) in &beam {
            for &bi in &large {
                let (a, b) = (d.bonds[bi].a, d.bonds[bi].b);
                for (keep, end) in [(a, b), (b, a)] {
                    let spoilt = was.2 + d.neighbors(end).into_iter().filter(|q| *q != keep && small.contains(q)).count();
                    for bend in [None, Some(0.5), Some(-0.5)] {
                        let mut t = from.clone();
                        crate::cip::set_across(&mut t, keep, end, bend);
                        next.push((score(&t, spoilt + bend.is_some() as usize), t));
                    }
                }
            }
        }
        next.sort_by_key(|x| x.0);
        next.truncate(16);
        if next.first().is_some_and(|x| x.0 < best.0) {
            best = next[0].clone();
        }
        beam = next;
    }
    *d = best.1;
    // (What was moved may be the group beside a double bond outside the ring.)
    if best.0.0 != 0 {
        turn_open(d);
    }
    otherwise(d)
}

/// The three bridges from `a` to `b`: for each, the neighbour of `a` and of `b` on it and its
/// length in atoms. None unless the two are joined by exactly three separate bridges.
fn bridges(d: &Doc, a: usize, b: usize) -> Option<Vec<(usize, usize, usize)>> {
    let n = d.atoms.len();
    let mut comp = vec![usize::MAX; n];
    let mut found = Vec::new();
    for start in d.neighbors(a) {
        if start == b {
            return None;
        }
        if comp[start] != usize::MAX {
            return None; // two neighbours of `a` on one bridge
        }
        let id = start;
        let mut dist = vec![usize::MAX; n];
        let mut queue = vec![start];
        comp[start] = id;
        dist[start] = 1;
        let mut k = 0;
        let mut end: Option<(usize, usize)> = None;
        let mut ends = 0;
        while k < queue.len() {
            let u = queue[k];
            k += 1;
            for v in d.neighbors(u) {
                if v == b {
                    ends += 1;
                    if end.is_none() {
                        end = Some((u, dist[u]));
                    }
                } else if v != a && comp[v] == usize::MAX {
                    comp[v] = id;
                    dist[v] = dist[u] + 1;
                    queue.push(v);
                }
            }
        }
        match (end, ends) {
            (Some((last, len)), 1) => found.push((start, last, len)),
            (None, _) => {}
            _ => return None,
        }
    }
    (found.len() == 3).then_some(found)
}

/// The bridges of a small bridged system between two bridgeheads that the ring holds in one
/// configuration to each other, the shortest first. None where they are not that.
pub(crate) fn small_bridges(d: &Doc, a: usize, b: usize) -> Option<Vec<(usize, usize, usize)>> {
    let mut br = bridges(d, a, b)?;
    br.sort_by_key(|x| x.2);
    (br[1].2 + br[2].2 + 2 <= 8).then_some(br)
}

/// The two bridgeheads of a small bridged bicycle are not independent: the ring fixes one once
/// the other is given. A SMILES that marks only one of them therefore states both, and the
/// unmarked one gets the mark that follows. Returns the atoms so marked.
fn imply_bridgeheads(d: &Doc, chir: &mut [u8], slots: &mut [Vec<Slot>]) -> Vec<usize> {
    let n = d.atoms.len();
    let stated: Vec<u8> = chir.to_vec();
    let mut out = Vec::new();
    let flip = |c: u8| if c == 1 { 2 } else { 1 };
    // Is the order `have` an odd rearrangement of `want`?
    let odd = |have: &[Slot], want: &[Slot]| -> Option<bool> {
        let mut p: Vec<usize> = Vec::new();
        for h in have {
            p.push(want.iter().position(|w| w == h)?);
        }
        let mut swaps = 0;
        for i in 0..p.len() {
            while p[i] != i {
                let j = p[i];
                p.swap(i, j);
                swaps += 1;
            }
        }
        Some(swaps % 2 == 1)
    };
    for b in 0..n {
        if stated.get(b).copied().unwrap_or(0) != 0 || d.neighbors(b).len() < 3 {
            continue;
        }
        if d.bonds.iter().any(|x| (x.a == b || x.b == b) && x.order != 1) {
            continue;
        }
        let mut mine: Vec<Slot> = slots[b].clone();
        if mine.iter().any(|x| matches!(x, Slot::Ring(_))) {
            continue;
        }
        if mine.len() == 3 && d.implicit_h(b) == 1 {
            mine.insert(0, Slot::H);
        }
        if mine.len() != 4 {
            continue;
        }
        for a in 0..n {
            if stated.get(a).copied().unwrap_or(0) == 0 || slots[a].len() != 4 || d.neighbors(a).len() < 3 {
                continue;
            }
            // Only where the ring is small enough to leave no choice.
            let Some(br) = small_bridges(d, a, b) else { continue };
            let on_a: Vec<usize> = br.iter().map(|x| x.0).collect();
            let on_b: Vec<usize> = br.iter().map(|x| x.1).collect();
            let rest = |sl: &[Slot], on: &[usize]| sl.iter().find(|x| !matches!(x, Slot::Atom(j) if on.contains(j))).cloned();
            let (Some(xa), Some(xb)) = (rest(&slots[a], &on_a), rest(&mine, &on_b)) else { continue };
            let want_a: Vec<Slot> = std::iter::once(xa).chain(on_a.iter().map(|&j| Slot::Atom(j))).collect();
            let want_b: Vec<Slot> = std::iter::once(xb).chain(on_b.iter().map(|&j| Slot::Atom(j))).collect();
            let (Some(odd_a), Some(odd_b)) = (odd(&slots[a], &want_a), odd(&mine, &want_b)) else { continue };
            // Seen from outside along the axis, the bridges run one way round at one end and the
            // other way round at the other.
            let canon_a = if odd_a { flip(stated[a]) } else { stated[a] };
            let canon_b = flip(canon_a);
            chir[b] = if odd_b { flip(canon_b) } else { canon_b };
            slots[b] = mine.clone();
            out.push(b);
            break;
        }
    }
    out
}

/// Draw each @ / @@ centre with one wedged or hashed bond. The bond goes to an outside
/// substituent (not a ring bond, preferably a small end group) and is wedged or hashed so the
/// drawing has the handedness written in the SMILES.
fn assign_wedges(d: &mut Doc, chir: &[u8], slots: &[Vec<Slot>]) {
    let ring_bonds = chem::ring_bonds(d, &chem::sssr(d));
    for c in 0..d.atoms.len() {
        let want = chir.get(c).copied().unwrap_or(0);
        let order = &slots[c];
        if want == 0 || order.len() != 4 || order.iter().any(|s| matches!(s, Slot::Ring(_))) {
            continue;
        }
        let cp = d.atoms[c].pos;
        let unit = |v: Vec2| if v.length() > 1e-4 { v / v.length() } else { v };
        let atoms: Vec<usize> = order.iter().filter_map(|s| if let Slot::Atom(j) = s { Some(*j) } else { None }).collect();
        let sum: Vec2 = atoms.iter().map(|&j| unit(d.atoms[j].pos - cp)).fold(Vec2::ZERO, |a, b| a + b);
        let h2d = if sum.length() > 0.2 { -unit(sum) } else { vec2(0.0, 1.0) };
        // Candidates: single, not yet drawn as wedges, outside rings, not ending at another centre.
        let mut best: Option<(usize, (u8, u8, usize, usize))> = None;
        for &j in &atoms {
            let Some(bi) = d.find_bond(c, j) else { continue };
            let b = &d.bonds[bi];
            if b.order != 1 || b.stereo != Stereo::None {
                continue;
            }
            let in_ring = ring_bonds.contains(&bi) as u8;
            let other_centre = (chir.get(j).copied().unwrap_or(0) != 0) as u8;
            let rank = (in_ring, other_centre, d.neighbors(j).len(), j);
            if best.as_ref().is_none_or(|(_, r)| rank < *r) {
                best = Some((j, rank));
            }
        }
        let Some((w, _)) = best else { continue };
        let det_for = |zw: f32| {
            let v: Vec<[f32; 3]> = order
                .iter()
                .map(|s| match s {
                    Slot::Atom(j) => {
                        let u = unit(d.atoms[*j].pos - cp);
                        [u.x, u.y, if *j == w { zw } else { 0.0 }]
                    }
                    _ => [h2d.x, h2d.y, -zw],
                })
                .collect();
            let r = |k: usize| [v[k][0] - v[0][0], v[k][1] - v[0][1], v[k][2] - v[0][2]];
            let (a, b, cc) = (r(1), r(2), r(3));
            a[0] * (b[1] * cc[2] - b[2] * cc[1]) - a[1] * (b[0] * cc[2] - b[2] * cc[0]) + a[2] * (b[0] * cc[1] - b[1] * cc[0])
        };
        // In drawing coordinates (y down, z toward the viewer) "@" gives a positive volume.
        let ok = |det: f32| if want == 1 { det > 0.0 } else { det < 0.0 };
        let stereo = if ok(det_for(1.0)) {
            Stereo::Wedge
        } else if ok(det_for(-1.0)) {
            Stereo::Hash
        } else {
            continue;
        };
        if let Some(bi) = d.find_bond(c, w) {
            let b = &mut d.bonds[bi];
            if b.a != c {
                std::mem::swap(&mut b.a, &mut b.b);
            }
            b.stereo = stereo;
        }
    }
}

fn parse_bracket(s: &str) -> Result<(u8, bool, i32, i32, u16, u8), String> {
    let ch: Vec<char> = s.chars().collect();
    let mut i = 0;
    let mut iso = String::new();
    while i < ch.len() && ch[i].is_ascii_digit() {
        iso.push(ch[i]);
        i += 1;
    }
    if i >= ch.len() {
        return Err(tr("empty bracket atom").into());
    }
    let (z, arom) = if ch[i].is_ascii_lowercase() {
        let two: String = ch[i..(i + 2).min(ch.len())].iter().collect();
        if ["se", "as", "te"].contains(&two.as_str()) {
            i += 2;
            (elements::by_symbol_loose(&two).unwrap(), true)
        } else {
            let z = elements::by_symbol(&ch[i].to_ascii_uppercase().to_string()).ok_or(tr("bad aromatic atom"))?;
            i += 1;
            (z, true)
        }
    } else if ch[i] == '*' {
        i += 1;
        (0, false)
    } else {
        let mut sym = ch[i].to_string();
        if i + 1 < ch.len() && ch[i + 1].is_ascii_lowercase() && elements::by_symbol(&format!("{}{}", ch[i], ch[i + 1])).is_some() {
            sym.push(ch[i + 1]);
            i += 2;
        } else {
            i += 1;
        }
        (elements::by_symbol(&sym).ok_or_else(|| trf!("unknown element {}", sym))?, false)
    };
    // (Numbers without sense, "[99999CH4]", "[13C2]", are an error in the text. The namer and the
    // reader mark atoms with mass numbers that no nucleus has, so these are taken as they are.)
    let wrong = || trf!("unknown element {}", s);
    let mass: u16 = if iso.is_empty() { 0 } else { iso.parse().map_err(|_| wrong())? };
    if ch.get(i).is_some_and(|c| c.is_ascii_digit()) {
        return Err(wrong());
    }
    let mut chirality = 0u8;
    while i < ch.len() && ch[i] == '@' {
        chirality += 1;
        i += 1;
    }
    let mut h = 0;
    if i < ch.len() && ch[i] == 'H' {
        i += 1;
        h = 1;
        let mut n = String::new();
        while i < ch.len() && ch[i].is_ascii_digit() {
            n.push(ch[i]);
            i += 1;
        }
        if !n.is_empty() {
            // (A count without sense, "[NH99999999999]", is an error in the text, not in the app.)
            h = n.parse().ok().filter(|&k: &i32| k < 100).ok_or_else(|| trf!("unknown element {}", s))?;
        }
    }
    let mut charge = 0;
    while i < ch.len() && (ch[i] == '+' || ch[i] == '-') {
        let sign = if ch[i] == '+' { 1 } else { -1 };
        i += 1;
        let mut n = String::new();
        while i < ch.len() && ch[i].is_ascii_digit() {
            n.push(ch[i]);
            i += 1;
        }
        charge += if n.is_empty() { sign } else { sign * n.parse().ok().filter(|&k: &i32| k < 100).ok_or_else(wrong)? };
    }
    Ok((z, arom, h, charge, mass, chirality.min(2)))
}

fn kekulize(d: &mut Doc, arom: &[bool], bond_arom: &[bool], explicit_h: &[Option<i32>], donors: &[usize]) -> Result<(), String> {
    let n = d.atoms.len();
    // Atoms that need a double bond.
    let mut need = vec![false; n];
    for i in 0..n {
        if !arom[i] {
            continue;
        }
        let a = &d.atoms[i];
        let has_double = d.bonds.iter().any(|b| (b.a == i || b.b == i) && b.order == 2);
        if has_double {
            continue;
        }
        // (A bond given by the atom's lone pair takes none of its own.)
        let deg = d.degree(i) as i32 - donors.iter().filter(|&&x| x == i).count() as i32;
        let h = explicit_h[i].unwrap_or(0);
        need[i] = match a.el {
            6 => a.charge == 0 || (deg + h) < 3,
            7 | 15 => (a.charge == 0 && deg + h == 2) || (a.charge == 1 && deg + h == 3),
            5 => false,
            8 | 16 | 34 | 52 => a.charge == 1 && deg == 2,
            _ => false,
        };
        // Aromatic carbon written in brackets with an H already has its 3 connections.
        if a.el == 6 && explicit_h[i].is_some() && a.charge != 0 {
            need[i] = false;
        }
    }
    let cand: Vec<usize> = (0..d.bonds.len()).filter(|&k| bond_arom.get(k).copied().unwrap_or(false)).collect();
    let mut matched = vec![false; n];
    fn solve(d: &Doc, need: &[bool], matched: &mut Vec<bool>, cand: &[usize], chosen: &mut Vec<usize>, steps: &mut usize) -> bool {
        *steps += 1;
        if *steps > 200_000 {
            return false;
        }
        // Pick the unmatched needing atom with fewest options.
        let mut best: Option<(usize, Vec<usize>)> = None;
        for i in 0..need.len() {
            if !need[i] || matched[i] {
                continue;
            }
            let opts: Vec<usize> = cand
                .iter()
                .copied()
                .filter(|&k| {
                    let b = &d.bonds[k];
                    (b.a == i || b.b == i) && need[b.other(i)] && !matched[b.other(i)]
                })
                .collect();
            if best.as_ref().map(|x| opts.len() < x.1.len()).unwrap_or(true) {
                best = Some((i, opts));
            }
        }
        let Some((i, opts)) = best else { return true };
        if opts.is_empty() {
            return false;
        }
        for k in opts {
            let j = d.bonds[k].other(i);
            matched[i] = true;
            matched[j] = true;
            chosen.push(k);
            if solve(d, need, matched, cand, chosen, steps) {
                return true;
            }
            chosen.pop();
            matched[i] = false;
            matched[j] = false;
        }
        false
    }
    let mut chosen = Vec::new();
    let mut steps = 0;
    let mut done = solve(d, &need, &mut matched, &cand, &mut chosen, &mut steps);
    // A charge in the plane of the ring, on a carbon atom without hydrogen and without a group,
    // leaves that atom its double bond: "[c-]1ccccc1", the phenyl anion.
    let in_plane: Vec<usize> = (0..n).filter(|&i| arom[i] && !need[i] && d.atoms[i].el == 6 && d.atoms[i].charge != 0 && explicit_h[i] == Some(0) && d.degree(i) == 2).collect();
    if !done && !in_plane.is_empty() {
        let mut with = need.clone();
        in_plane.iter().for_each(|&i| with[i] = true);
        matched = vec![false; n];
        chosen.clear();
        steps = 0;
        done = solve(d, &with, &mut matched, &cand, &mut chosen, &mut steps);
        if !done {
            matched = vec![false; n];
            chosen.clear();
            steps = 0;
        }
    }
    // A ring nitrogen that holds a metal by its lone pair has a double bond like any other of its
    // kind, also where no arrow says so: "c1cc[n]([Pt])cc1".
    let holding: Vec<usize> = (0..n)
        .filter(|&i| !need[i] && d.atoms[i].el == 7 && d.atoms[i].charge == 0 && explicit_h[i].unwrap_or(0) == 0 && cand.iter().any(|&k| d.bonds[k].a == i || d.bonds[k].b == i))
        .filter(|&i| {
            let metals = d.neighbors(i).into_iter().filter(|&j| crate::doc::is_metal_el(d.atoms[j].el)).count();
            metals > 0 && d.degree(i) as usize - metals == 2
        })
        .collect();
    if !done && !holding.is_empty() {
        let mut with = need.clone();
        holding.iter().for_each(|&i| with[i] = true);
        matched = vec![false; n];
        chosen.clear();
        steps = 0;
        done = solve(d, &with, &mut matched, &cand, &mut chosen, &mut steps);
        if !done {
            matched = vec![false; n];
            chosen.clear();
            steps = 0;
        }
    }
    if !done {
        // Retry allowing pyrrole-type nitrogens to stay single-bonded.
        for i in 0..n {
            if need[i] && d.atoms[i].el == 7 {
                need[i] = false;
            }
        }
        matched = vec![false; n];
        chosen.clear();
        steps = 0;
        if !solve(d, &need, &mut matched, &cand, &mut chosen, &mut steps) {
            return Err(tr("could not assign aromatic double bonds").into());
        }
    }
    for k in chosen {
        d.bonds[k].order = 2;
    }
    Ok(())
}

/// Replace group labels by real atoms (used before writing chemistry formats).
pub fn expand_labels(d: &Doc) -> Doc {
    if d.atoms.iter().all(|a| a.label.is_none()) {
        return d.clone();
    }
    expand_owned(d, &|_, _| true).0
}

/// The drawing with the labels of the atoms `which` replaced by real atoms, and for each of its
/// atoms the one of `d` that it is or comes from.
pub fn expand_owned(d: &Doc, which: &dyn Fn(&Doc, usize) -> bool) -> (Doc, Vec<usize>) {
    let mut out = d.clone();
    let mut owner: Vec<usize> = (0..d.atoms.len()).collect();
    for i in 0..d.atoms.len() {
        if d.atoms[i].label.is_some() && which(d, i) && expand_atom(&mut out, i) {
            owner.resize(out.atoms.len(), i);
        }
    }
    (out, owner)
}

/// The drawing as plain atoms, for SMILES and CML: known groups drawn out, and "H", "D" and "T"
/// written as labels turned into hydrogen atoms of that mass.
fn plain_atoms(d: &Doc) -> Doc {
    let mut out = expand_labels(d);
    for a in &mut out.atoms {
        let mass = match a.label.as_deref() {
            Some("H") => 0,
            Some("D") => 2,
            Some("T") => 3,
            _ => continue,
        };
        a.label = None;
        a.el = elements::H;
        if a.isotope == 0 {
            a.isotope = mass;
        }
    }
    out
}

/// Expand one labelled atom in place. Returns false if the label isn't known.
pub fn expand_atom(d: &mut Doc, i: usize) -> bool {
    let Some(r) = crate::labels::at(d, i) else { return false };
    let mut frag = r.frag.clone();
    let p = d.atoms[i].pos;
    let near = d.neighbors(i);
    let right = r.end.and_then(|_| crate::labels::right_of(d, i));
    // Away from the bonds, or towards the second of two.
    let dir = match right {
        Some(n) => (d.atoms[n].pos - p).normalized(),
        None => {
            let sum = near.iter().fold(Vec2::ZERO, |s, &n| s + (d.atoms[n].pos - p).normalized());
            if sum.length() > 0.1 { -sum.normalized() } else { vec2(1.0, 0.0) }
        }
    };
    // Orient the group: first atom at p, its own neighbours pointing away.
    let first = frag.atoms[0].pos;
    let c = chem::centroid(&frag, &(0..frag.atoms.len()).collect::<Vec<_>>());
    let fdir = match r.bond {
        Some(v) if v.length() > 1e-3 && right.is_none() => -v.normalized(),
        _ if (c - first).length() > 1e-3 => (c - first).normalized(),
        _ => vec2(1.0, 0.0),
    };
    let mut ang = dir.y.atan2(dir.x) - fdir.y.atan2(fdir.x);
    // (Out of line with both its neighbours, for a double bond in line with them shows no sides.)
    if let Some(n) = right
        && let Some(&l) = near.iter().find(|&&x| x != n)
    {
        let v = (d.atoms[l].pos - p).normalized();
        let sine = |turn: f32| {
            let w = rot(dir, turn);
            (v.x * w.y - v.y * w.x).abs()
        };
        ang += if sine(0.45) >= sine(-0.45) { 0.45 } else { -0.45 };
    }
    for a in &mut frag.atoms {
        let v = rot(a.pos - first, ang);
        a.pos = p + v;
    }
    // Replace atom i by frag atom 0.
    let (a, one) = (&mut d.atoms[i], &frag.atoms[0]);
    a.el = one.el;
    a.label = None;
    a.charge = one.charge;
    a.show = false;
    if one.isotope != 0 {
        a.isotope = one.isotope;
    }
    let base = d.atoms.len();
    for a in frag.atoms.iter().skip(1) {
        d.atoms.push(a.clone());
    }
    let map = |k: usize| if k == 0 { i } else { base + k - 1 };
    let bonds = d.bonds.len();
    for b in &frag.bonds {
        let mut nb = b.clone();
        nb.a = map(b.a);
        nb.b = map(b.b);
        d.bonds.push(nb);
    }
    if let (Some(e), Some(n)) = (r.end, right)
        && let Some(b) = d.bonds.iter_mut().take(bonds).find(|b| (b.a, b.b) == (i, n) || (b.a, b.b) == (n, i))
    {
        if b.a == i {
            b.a = map(e);
        } else {
            b.b = map(e);
        }
    }
    // The hydrogens the label gives, where the atom would not take as many by itself.
    for (k, h) in r.hydrogens.iter().enumerate() {
        let k = map(k);
        if let Some(h) = h.filter(|_| near.len() + frag.bonds.len() > 0)
            && d.implicit_h(k) != h as i32
            && d.atoms[k].radical == 0
        {
            d.atoms[k].hydrogens = Some(h);
        }
    }
    // A label says nothing of the configuration of its double bonds.
    let in_label = |k: usize| k == i || k >= base;
    let bound = |d: &Doc, k: usize| d.degree(k) > 1 || (d.atoms[k].el == elements::N && d.implicit_h(k) > 0);
    let open: Vec<usize> = (0..d.bonds.len())
        .filter(|&k| d.bonds[k].order == 2 && (in_label(d.bonds[k].a) || in_label(d.bonds[k].b)))
        .filter(|&k| bound(d, d.bonds[k].a) && bound(d, d.bonds[k].b))
        .collect();
    if !open.is_empty() {
        let rings = chem::ring_bonds(d, &chem::sssr(d));
        let open: Vec<usize> = open.into_iter().filter(|k| !rings.contains(k)).collect();
        if !open.is_empty() && r.bond.is_none() {
            crate::cip::mark_undefined(d, &open);
        }
    }
    true
}

/// The groups at unstated places in the extension of a SMILES, "|m:0:5.6.7|" or
/// "|$;;R$,m:0:5.6.7,9:1.2|": the atom of each, and the atoms it may be on.
fn open_places(ext: &str) -> Option<Vec<(usize, Vec<usize>)>> {
    let ext = ext.trim().strip_prefix('|')?;
    let ext = &ext[..ext.find('|')?];
    let from = if ext.starts_with("m:") { 2 } else { ext.find(",m:")? + 3 };
    let mut out = Vec::new();
    for part in ext[from..].split(',') {
        let Some((at, list)) = part.split_once(':') else { break };
        let Ok(at) = at.parse::<usize>() else { break };
        let list: Option<Vec<usize>> = list.split('.').map(|x| x.parse().ok()).collect();
        out.push((at, list?));
    }
    (!out.is_empty()).then_some(out)
}

pub fn write_smiles(d0: &Doc) -> String {
    write_smiles_with(d0, false, &HashMap::new()).0
}

thread_local! {
    /// The atom the writer starts from, where one is asked for.
    static ROOT: std::cell::Cell<Option<usize>> = const { std::cell::Cell::new(None) };
}

/// SMILES that starts with the atom `root`, for a group to be put on another atom.
pub(crate) fn write_smiles_from(d: &Doc, root: usize) -> String {
    let before = ROOT.with(|r| r.replace(Some(root)));
    let text = write_smiles(d);
    ROOT.with(|r| r.set(before));
    text
}

/// SMILES that states, with "/" and "\\", the configuration of each double bond the drawing
/// shows as E or Z. A double bond drawn as unspecified gets no marks, which is what their absence
/// means. This is the SMILES that leaves the program; the plain one is for its own workings, where
/// a structure put together from parts has no layout to speak of.
pub fn write_smiles_stereo(d0: &Doc) -> String {
    if !crate::variable::any(d0) {
        return smiles_and_order(d0).0;
    }
    // Groups at unstated places of a ring: each is written apart, on an atom "*", and the
    // extension after the SMILES says which atoms it may be on.
    let mut d = crate::variable::stated(d0);
    let lists: Vec<(usize, Vec<usize>)> = d.atoms.iter_mut().enumerate().filter_map(|(i, a)| Some((i, *a.among.take()?))).collect();
    let (text, order) = smiles_and_order(&d);
    let at = |i: usize| order.iter().position(|&x| x == i);
    let said: Vec<String> = lists
        .iter()
        .filter_map(|(i, l)| {
            let mut to: Vec<usize> = l.iter().filter_map(|&k| at(k)).collect();
            to.sort_unstable();
            Some(format!("{}:{}", at(*i)?, to.iter().map(|k| k.to_string()).collect::<Vec<_>>().join(".")))
        })
        .collect();
    if said.is_empty() { text } else { format!("{} |m:{}|", text, said.join(",")) }
}

fn smiles_and_order(d0: &Doc) -> (String, Vec<usize>) {
    let none = HashMap::new();
    let (plain, order) = write_smiles_with(d0, true, &none);
    // The centres: "@" or "@@" is whichever of the two reads back with the groups arranged as
    // the drawing has them, so the writer cannot disagree with the reader about what the marks
    // mean. Each centre's mark stands on its own, so one trial with "@" everywhere settles them all.
    let shown = match crate::iupac::delocalized_kekule(d0) {
        Some(k) => plain_atoms(&k),
        None => plain_atoms(d0),
    };
    let cited = crate::cip::descriptors(&shown).centres;
    if cited.is_empty() {
        return (plain, order);
    }
    let mut want = crate::cip::arrangement(&shown);
    want.retain(|a, _| cited.contains_key(a));
    let read = |text: &str| -> Option<HashMap<usize, ([usize; 4], bool)>> {
        let got = crate::cip::arrangement(&parse_smiles(text).ok()?);
        // Atoms are read in the order they are written.
        Some(got.into_iter().filter_map(|(k, (l, c))| Some((*order.get(k)?, (l.map(|x| order.get(x).copied().unwrap_or(x)), c)))).collect())
    };
    let same = |a: usize, got: &HashMap<usize, ([usize; 4], bool)>| got.get(&a).map(|g| crate::cip::same_arrangement(&want[&a], g));
    let mut marks: HashMap<usize, &'static str> = want.keys().map(|&a| (a, "@")).collect();
    let Some(got) = read(&write_smiles_with(d0, true, &marks).0) else { return (plain, order) };
    for &a in want.keys() {
        match same(a, &got) {
            Some(true) => {}
            Some(false) => {
                marks.insert(a, "@@");
            }
            // The reader makes nothing of a mark here, so none is written.
            None => {
                marks.remove(&a);
            }
        }
    }
    // What goes out is what was checked: a centre that still reads otherwise loses its mark.
    for _ in 0..2 {
        let text = write_smiles_with(d0, true, &marks).0;
        let Some(got) = read(&text) else { return (plain, order) };
        let wrong: Vec<usize> = marks.keys().copied().filter(|&a| same(a, &got) != Some(true)).collect();
        if wrong.is_empty() {
            return (text, order);
        }
        for a in wrong {
            marks.remove(&a);
        }
    }
    (plain, order)
}

/// A double bond as the marks beside it are chosen: its two atoms, and at each of them the single
/// bonds a mark can stand on, with the group they lead to and the side it is drawn on.
struct MarkedBond {
    ends: [usize; 2],
    groups: [Vec<(usize, usize, bool)>; 2],
    kind: MarkKind,
}

#[derive(Clone, Copy, PartialEq)]
enum MarkKind {
    /// E or Z: a mark at each end says so.
    Stated,
    /// It could be E or Z and is not to look so: no marks at both ends.
    Open,
    /// Held by its ring: where marks for other bonds stand at both ends, they agree with it.
    Held,
}

/// The "/" and "\\" of the single bonds next to the double bonds that are E or Z, by bond. `parent`
/// is the atom each atom is written after. The marks of a run of double bonds hang together, for a
/// single bond between two of them has one mark for both, and are found together. A double bond
/// that cannot be stated without saying something false of another is left without.
fn direction_marks(d: &Doc, parent: &[Option<usize>], mine: &[bool]) -> HashMap<usize, char> {
    let desc = crate::cip::descriptors(d);
    let in_chain = |x: usize, c: usize| parent[x] == Some(c) || parent[c] == Some(x);
    // Whether x stands before c in the text their mark is read in: the atom before it in the
    // chain, or the one with the number that closes the ring, the later of the two
    // ("C1=C\\CCCCCC/1").
    let before = |x: usize, c: usize| {
        if in_chain(x, c) {
            return parent[c] == Some(x);
        }
        let mut at = parent[x];
        while let Some(p) = at.filter(|&p| p != c) {
            at = parent[p];
        }
        at.is_some()
    };
    let mut doubles: Vec<MarkedBond> = Vec::new();
    for b in d.bonds.iter().filter(|b| mine[b.a] && b.order == 2) {
        // (A cumulene's configuration is not written: its marks would stand at the far end.)
        if [b.a, b.b].iter().any(|&e| d.bonds.iter().filter(|x| x.order == 2 && (x.a == e || x.b == e)).count() > 1) {
            continue;
        }
        // Those written in the chain itself come first, then one that closes a ring.
        let groups = |end: usize, other: usize| -> Option<Vec<(usize, usize, bool)>> {
            let mut v = Vec::new();
            for (k, x) in d.bonds.iter().enumerate().filter(|(_, x)| x.order == 1 && (x.a == end || x.b == end)) {
                let g = x.other(end);
                v.push((g, k, crate::cip::drawn_side(d, end, other, g)?));
            }
            v.sort_by_key(|x| !in_chain(x.0, end));
            Some(v)
        };
        let sides = (groups(b.a, b.b), groups(b.b, b.a));
        let kind = match desc.bond(b.a, b.b) {
            Some(c) if crate::cip::is_double(c) => MarkKind::Stated,
            Some(_) => MarkKind::Open,
            None => MarkKind::Held,
        };
        match sides {
            // (The two marks at the first atom of C=CH₂ agree as well, though they say nothing.)
            (Some(x), Some(y)) if !x.is_empty() && !y.is_empty() || kind == MarkKind::Held && d.atoms[b.a].el == 6 && d.atoms[b.b].el == 6 => {
                doubles.push(MarkedBond { ends: [b.a, b.b], groups: [x, y], kind })
            }
            // (Nothing is drawn that a mark could say.)
            _ if kind != MarkKind::Held => {
                let bare = |end: usize| d.bonds.iter().enumerate().filter(|(_, x)| x.order == 1 && (x.a == end || x.b == end)).map(|(k, x)| (x.other(end), k, true)).collect();
                doubles.push(MarkedBond { ends: [b.a, b.b], groups: [bare(b.a), bare(b.b)], kind: MarkKind::Open });
            }
            _ => {}
        }
    }
    // The double bonds a single bond stands beside, with the end of each.
    let mut beside: HashMap<usize, Vec<(usize, usize)>> = HashMap::new();
    for (i, x) in doubles.iter().enumerate() {
        for e in 0..2 {
            for g in &x.groups[e] {
                beside.entry(g.1).or_default().push((i, e));
            }
        }
    }
    // The sign of the mark on a bond is that of its group's side and of the double bond as a
    // whole, one way round or the other: "x/c" is + for x, "c/x" is -.
    let sign_of = |i: usize, e: usize, k: usize| -> bool {
        let g = doubles[i].groups[e].iter().find(|g| g.1 == k).unwrap();
        g.2 == before(g.0, doubles[i].ends[e])
    };
    let mut kinds: Vec<MarkKind> = doubles.iter().map(|x| x.kind).collect();
    let mut apart = false;
    for _ in 0..=2 * doubles.len() + 1 {
        // Which bonds have a mark: at each end one that has a mark already, or the first of
        // those that do not lead to a double bond that must stay open.
        let mut marked: Vec<usize> = Vec::new();
        for i in (0..doubles.len()).filter(|&i| kinds[i] == MarkKind::Stated) {
            for e in 0..2 {
                let own = &doubles[i].groups[e];
                if own.iter().any(|g| marked.contains(&g.1)) {
                    continue;
                }
                let rank = |g: &(usize, usize, bool)| {
                    let near: Vec<MarkKind> = beside[&g.1].iter().filter(|x| x.0 != i).map(|x| kinds[x.0]).collect();
                    (near.contains(&MarkKind::Open), apart && !near.is_empty())
                };
                marked.extend(own.iter().min_by_key(|g| rank(g)).map(|g| g.1));
            }
        }
        // Open double bonds with marks at both ends: a neighbour has to go without its marks.
        let has = |i: usize, e: usize| doubles[i].groups[e].iter().find(|g| marked.contains(&g.1));
        let false_one = (0..doubles.len()).filter(|&i| kinds[i] == MarkKind::Open).find_map(|i| {
            has(i, 0)?;
            let k = has(i, 1)?.1;
            beside[&k].iter().map(|x| x.0).find(|&j| j != i && kinds[j] == MarkKind::Stated)
        });
        if let Some(j) = false_one {
            kinds[j] = MarkKind::Open;
            continue;
        }
        // Which way round each double bond is, first with the stated ones, then with those a
        // ring holds.
        let mut turned: Vec<(usize, bool)> = (0..doubles.len()).map(|i| (i, false)).collect();
        let mut wrong = None;
        for held in [false, true] {
            for &k in &marked {
                let at = &beside[&k];
                let [(i, e), (j, f)] = at[..] else { continue };
                if kinds[i] == MarkKind::Open || kinds[j] == MarkKind::Open || (kinds[i] == MarkKind::Held || kinds[j] == MarkKind::Held) != held {
                    continue;
                }
                let differ = sign_of(i, e, k) != sign_of(j, f, k);
                let ((ri, ti), (rj, tj)) = (turned[i], turned[j]);
                if ri == rj {
                    if (ti != tj) != differ && !held {
                        wrong = wrong.or(Some(i));
                    }
                    continue;
                }
                let flip = (ti != tj) != differ;
                for t in turned.iter_mut().filter(|t| t.0 == rj) {
                    *t = (ri, t.1 != flip);
                }
            }
        }
        if let Some(i) = wrong {
            // Once more with marks that do not serve two double bonds, where there are such.
            if apart {
                kinds[i] = MarkKind::Open;
            }
            apart = true;
            continue;
        }
        // Each run begins with "/".
        let mut first: HashMap<usize, bool> = HashMap::new();
        let mut out = HashMap::new();
        for i in (0..doubles.len()).filter(|&i| kinds[i] == MarkKind::Stated) {
            for e in 0..2 {
                for g in doubles[i].groups[e].iter().filter(|g| marked.contains(&g.1)) {
                    let s = sign_of(i, e, g.1) != turned[i].1;
                    let up = *first.entry(turned[i].0).or_insert(s);
                    out.insert(g.1, if s == up { '/' } else { '\\' });
                }
            }
        }
        return out;
    }
    HashMap::new()
}

/// The SMILES and the atoms in the order they are written. `chir` gives the "@" or "@@" of the
/// atoms that are to carry one.
fn write_smiles_with(d0: &Doc, stereo: bool, chir: &HashMap<usize, &'static str>) -> (String, Vec<usize>) {
    // A delocalized drawing is written in its localized form: SMILES has no way to say that the
    // centre belongs to no one place of the ring or chain (P-76).
    if let Some(k) = crate::iupac::delocalized_kekule(d0) {
        return write_smiles_with(&k, stereo, chir);
    }
    let mut order: Vec<usize> = Vec::new();
    let d = plain_atoms(d0);
    let adj = d.adjacency();
    let mut parts = Vec::new();
    for frag in d.fragments() {
        // A ring is closed at the atom the writing starts from. The mark of a double bond is
        // easiest to read in the chain: so the start is, where it can be, an atom away from the
        // double bonds.
        let dbl = |i: usize| d.bonds.iter().any(|b| b.order == 2 && (b.a == i || b.b == i));
        let near = |i: usize| dbl(i) || d.neighbors(i).into_iter().any(dbl);
        let root = ROOT.with(|r| r.get());
        let start = frag.iter().copied().min_by_key(|&i| (Some(i) != root, adj[i].len(), near(i))).unwrap();
        let mut visited = vec![false; d.atoms.len()];
        let mut tree_bond = vec![false; d.bonds.len()];
        // DFS to find tree edges.
        fn dfs(u: usize, adj: &[Vec<(usize, usize)>], visited: &mut Vec<bool>, tree: &mut Vec<bool>) {
            visited[u] = true;
            for &(v, b) in &adj[u] {
                if !visited[v] {
                    tree[b] = true;
                    dfs(v, adj, visited, tree);
                }
            }
        }
        dfs(start, &adj, &mut visited, &mut tree_bond);
        // The atom each atom is written after, for the direction of the "/" marks.
        let mut marks: HashMap<usize, char> = HashMap::new();
        if stereo && d.bonds.iter().any(|b| b.order == 2) {
            let mut parent: Vec<Option<usize>> = vec![None; d.atoms.len()];
            let mut seen = vec![false; d.atoms.len()];
            let mut stack = vec![start];
            seen[start] = true;
            while let Some(u) = stack.pop() {
                for &(v, b) in &adj[u] {
                    if tree_bond[b] && !seen[v] {
                        seen[v] = true;
                        parent[v] = Some(u);
                        stack.push(v);
                    }
                }
            }
            marks = direction_marks(&d, &parent, &seen);
        }
        let mut out = String::new();
        let mut open: HashMap<usize, u32> = HashMap::new();
        let mut used_digits: Vec<bool> = vec![false; 100];
        let mut done = vec![false; d.atoms.len()];
        fn bond_sym(o: u8) -> &'static str {
            match o {
                2 => "=",
                3 => "#",
                _ => "",
            }
        }
        #[allow(clippy::too_many_arguments)]
        fn write(
            u: usize,
            from_bond: Option<usize>,
            d: &Doc,
            adj: &[Vec<(usize, usize)>],
            tree: &[bool],
            done: &mut Vec<bool>,
            open: &mut HashMap<usize, u32>,
            used: &mut Vec<bool>,
            out: &mut String,
            marks: &HashMap<usize, char>,
            chir: &HashMap<usize, &'static str>,
            order: &mut Vec<usize>,
        ) {
            done[u] = true;
            order.push(u);
            out.push_str(&atom_smiles(d, u, chir.get(&u).copied().unwrap_or("")));
            // Ring closures.
            for &(_, b) in &adj[u] {
                if tree[b] || Some(b) == from_bond {
                    continue;
                }
                if let Some(dg) = open.remove(&b) {
                    out.extend(marks.get(&b));
                    out.push_str(bond_sym(d.bonds[b].order));
                    out.push_str(&ring_label(dg));
                    used[dg as usize] = false;
                } else {
                    let dg = (1..100).find(|&k| !used[k]).unwrap_or(99) as u32;
                    used[dg as usize] = true;
                    open.insert(b, dg);
                    out.push_str(bond_sym(d.bonds[b].order));
                    out.push_str(&ring_label(dg));
                }
            }
            // The name reader's own marks stay with the atom when a part of a compound is
            // written out to be put together with others (a salt's ions, a name's units).
            let tags = d.atoms[u].tags;
            for k in (0..32).filter(|k| tags >> k & 1 == 1) {
                out.push_str(&format!("([!{k}*])"));
            }
            let kids: Vec<(usize, usize)> = adj[u].iter().copied().filter(|&(v, b)| tree[b] && !done[v]).collect();
            for (k, (v, b)) in kids.iter().enumerate() {
                let last = k + 1 == kids.len();
                if !last {
                    out.push('(');
                }
                if let Some(m) = marks.get(b) {
                    out.push(*m);
                }
                out.push_str(bond_sym(d.bonds[*b].order));
                write(*v, Some(*b), d, adj, tree, done, open, used, out, marks, chir, order);
                if !last {
                    out.push(')');
                }
            }
        }
        write(start, None, &d, &adj, &tree_bond, &mut done, &mut open, &mut used_digits, &mut out, &marks, chir, &mut order);
        parts.push(out);
    }
    (parts.join("."), order)
}

fn ring_label(d: u32) -> String {
    if d < 10 { d.to_string() } else { format!("%{}", d) }
}

fn atom_smiles(d: &Doc, i: usize, chir: &str) -> String {
    let a = &d.atoms[i];
    if let Some(l) = &a.label {
        let _ = l;
        return "*".into();
    }
    if a.el == 0 {
        return "*".into();
    }
    let sym = elements::symbol(a.el);
    let organic = matches!(a.el, 5 | 6 | 7 | 8 | 9 | 15 | 16 | 17 | 35 | 53);
    if organic && a.charge == 0 && a.isotope == 0 && a.radical == 0 && a.hydrogens.is_none() && chir.is_empty() {
        return sym.to_string();
    }
    let h = d.implicit_h(i);
    let mut s = String::from("[");
    if a.isotope != 0 {
        s.push_str(&a.isotope.to_string());
    }
    s.push_str(sym);
    s.push_str(chir);
    if h == 1 {
        s.push('H');
    } else if h > 1 {
        s.push_str(&format!("H{}", h));
    }
    if a.charge != 0 {
        s.push(if a.charge > 0 { '+' } else { '-' });
        if a.charge.abs() > 1 {
            s.push_str(&a.charge.abs().to_string());
        }
    }
    s.push(']');
    s
}

// ---------------------------------------------------------------------------
// Molfiles

const MOL_SCALE: f32 = 1.5 / BOND_LEN; // file Å per drawing unit

fn mol_symbol(d: &Doc, i: usize) -> String {
    let a = &d.atoms[i];
    if let Some(l) = &a.label {
        return if l.len() <= 3 { l.clone() } else { "R".into() };
    }
    if a.el == 0 { "R".into() } else { elements::symbol(a.el).into() }
}

fn stereo_code(b: &Bond) -> u8 {
    match b.stereo {
        Stereo::Wedge => 1,
        Stereo::Hash => 6,
        Stereo::Wavy => 4,
        _ => 0,
    }
}

pub fn write_molfile_v2000(d0: &Doc, title: &str) -> String {
    // Only the newer form can say that a group is on one of several atoms.
    if crate::variable::any(d0) {
        return write_molfile_v3000(d0, title);
    }
    let d = expand_labels(d0);
    let mut s = String::new();
    s.push_str(title);
    s.push('\n');
    s.push_str("  Bondwrite 2D\n\n");
    s.push_str(&format!("{:>3}{:>3}  0  0  0  0  0  0  0  0999 V2000\n", d.atoms.len(), d.bonds.len()));
    let c = mol_center(&d);
    for (i, a) in d.atoms.iter().enumerate() {
        let x = (a.pos.x - c.x) * MOL_SCALE;
        let y = -(a.pos.y - c.y) * MOL_SCALE;
        s.push_str(&format!("{:>10.4}{:>10.4}{:>10.4} {:<3} 0  0  0  0  0  0  0  0  0  0  0  0\n", x, y, 0.0, mol_symbol(&d, i)));
    }
    for b in &d.bonds {
        s.push_str(&format!("{:>3}{:>3}{:>3}{:>3}\n", b.a + 1, b.b + 1, b.order, stereo_code(b)));
    }
    let charged: Vec<(usize, i8)> = d.atoms.iter().enumerate().filter(|(_, a)| a.charge != 0).map(|(i, a)| (i, a.charge)).collect();
    for chunk in charged.chunks(8) {
        s.push_str(&format!("M  CHG{:>3}", chunk.len()));
        for (i, c) in chunk {
            s.push_str(&format!(" {:>3} {:>3}", i + 1, c));
        }
        s.push('\n');
    }
    let iso: Vec<(usize, u16)> = d.atoms.iter().enumerate().filter(|(_, a)| a.isotope != 0).map(|(i, a)| (i, a.isotope)).collect();
    for chunk in iso.chunks(8) {
        s.push_str(&format!("M  ISO{:>3}", chunk.len()));
        for (i, m) in chunk {
            s.push_str(&format!(" {:>3} {:>3}", i + 1, m));
        }
        s.push('\n');
    }
    let rad: Vec<(usize, u8)> = d.atoms.iter().enumerate().filter(|(_, a)| a.radical != 0).map(|(i, a)| (i, if a.radical == 1 { 2 } else { 1 })).collect();
    for chunk in rad.chunks(8) {
        s.push_str(&format!("M  RAD{:>3}", chunk.len()));
        for (i, m) in chunk {
            s.push_str(&format!(" {:>3} {:>3}", i + 1, m));
        }
        s.push('\n');
    }
    s.push_str("M  END\n");
    s
}

pub fn write_molfile_v3000(d0: &Doc, title: &str) -> String {
    let d = expand_labels(&crate::variable::stated(d0));
    let mut s = String::new();
    s.push_str(title);
    s.push_str("\n  Bondwrite 2D\n\n  0  0  0     0  0            999 V3000\n");
    s.push_str(&v3000_ctab(&d));
    s.push_str("M  END\n");
    s
}

fn v3000_ctab(d: &Doc) -> String {
    let c = mol_center(d);
    let mut s = String::new();
    s.push_str("M  V30 BEGIN CTAB\n");
    s.push_str(&format!("M  V30 COUNTS {} {} 0 0 0\n", d.atoms.len(), d.bonds.len()));
    s.push_str("M  V30 BEGIN ATOM\n");
    for (i, a) in d.atoms.iter().enumerate() {
        let x = (a.pos.x - c.x) * MOL_SCALE;
        let y = -(a.pos.y - c.y) * MOL_SCALE;
        let mut line = format!("M  V30 {} {} {:.4} {:.4} 0 0", i + 1, mol_symbol(d, i), x, y);
        if a.charge != 0 {
            line.push_str(&format!(" CHG={}", a.charge));
        }
        if a.isotope != 0 {
            line.push_str(&format!(" MASS={}", a.isotope));
        }
        if a.radical != 0 {
            line.push_str(&format!(" RAD={}", if a.radical == 1 { 2 } else { 1 }));
        }
        s.push_str(&line);
        s.push('\n');
    }
    s.push_str("M  V30 END ATOM\nM  V30 BEGIN BOND\n");
    for (k, b) in d.bonds.iter().enumerate() {
        let cfg = match b.stereo {
            Stereo::Wedge => " CFG=1",
            Stereo::Wavy => " CFG=2",
            Stereo::Hash => " CFG=3",
            _ => "",
        };
        // A group on one of several atoms: "ENDPTS=(5 1 2 3 4 5) ATTACH=ANY".
        let ends = [b.a, b.b].into_iter().find_map(|i| d.atoms[i].among.as_ref()).map_or(String::new(), |l| {
            format!(" ENDPTS=({}{}) ATTACH=ANY", l.len(), l.iter().map(|i| format!(" {}", i + 1)).collect::<String>())
        });
        s.push_str(&v30_line(&format!("{} {} {} {}{}{}", k + 1, b.order, b.a + 1, b.b + 1, cfg, ends)));
    }
    s.push_str("M  V30 END BOND\nM  V30 END CTAB\n");
    s
}

/// A line of a V3000 block, broken with "-" where it is longer than the format allows.
fn v30_line(text: &str) -> String {
    let mut out = String::from("M  V30 ");
    let mut n = 7;
    for (k, word) in text.split(' ').enumerate() {
        if n + word.len() + 2 > 80 {
            out.push_str(" -\nM  V30 ");
            n = 7;
        } else if k > 0 {
            out.push(' ');
            n += 1;
        }
        out.push_str(word);
        n += word.len();
    }
    out.push('\n');
    out
}

fn mol_center(d: &Doc) -> egui::Pos2 {
    d.bounds_of(None).map(|r| r.center()).unwrap_or_default()
}

fn atom_from_symbol(sym: &str, pos: egui::Pos2) -> Atom {
    let mut a = Atom::new(pos, elements::C);
    match elements::by_symbol(sym) {
        Some(z) => a.el = z,
        None => {
            a.el = 0;
            a.label = Some(sym.to_string());
        }
    }
    a
}

/// Read a molfile (V2000 or V3000). Coordinates are rescaled to the drawing bond length.
pub fn read_molfile(text: &str) -> Result<Doc, String> {
    molfile_as_written(text).map(Doc::within_reach)
}

fn molfile_as_written(text: &str) -> Result<Doc, String> {
    let lines: Vec<&str> = text.lines().collect();
    if lines.len() < 4 {
        return Err(tr("molfile too short").into());
    }
    let counts = lines[3];
    let mut d = Doc::default();
    let mut raw: Vec<(f32, f32)> = Vec::new();
    if counts.contains("V3000") {
        let mut in_atoms = false;
        let mut in_bonds = false;
        let mut joined: Vec<String> = Vec::new();
        let mut cont = String::new();
        for l in &lines[4..] {
            if let Some(rest) = l.strip_prefix("M  V30 ") {
                if let Some(r) = rest.strip_suffix('-') {
                    cont.push_str(r);
                    continue;
                }
                cont.push_str(rest);
                joined.push(std::mem::take(&mut cont));
            }
        }
        for l in joined {
            let t = l.trim();
            if t.starts_with("BEGIN ATOM") { in_atoms = true; continue; }
            if t.starts_with("END ATOM") { in_atoms = false; continue; }
            if t.starts_with("BEGIN BOND") { in_bonds = true; continue; }
            if t.starts_with("END BOND") { in_bonds = false; continue; }
            let f: Vec<&str> = t.split_whitespace().collect();
            if in_atoms && f.len() >= 5 {
                let x: f32 = f[2].parse().unwrap_or(0.0);
                let y: f32 = f[3].parse().unwrap_or(0.0);
                raw.push((x, y));
                let mut a = atom_from_symbol(f[1], pos2(0.0, 0.0));
                for kv in &f[5..] {
                    if let Some(v) = kv.strip_prefix("CHG=") { a.charge = v.parse().unwrap_or(0); }
                    if let Some(v) = kv.strip_prefix("MASS=") { a.isotope = v.parse().unwrap_or(0); }
                    if let Some(v) = kv.strip_prefix("RAD=") { a.radical = if v == "2" { 1 } else { 2 }; }
                }
                d.atoms.push(a);
            } else if in_bonds && f.len() >= 4 {
                let order: u8 = f[1].parse().unwrap_or(1);
                let a: usize = f[2].parse::<usize>().map_err(|_| tr("bad bond"))? - 1;
                let b: usize = f[3].parse::<usize>().map_err(|_| tr("bad bond"))? - 1;
                let mut st = Stereo::None;
                for kv in &f[4..] {
                    if let Some(v) = kv.strip_prefix("CFG=") {
                        st = match v { "1" => Stereo::Wedge, "2" => Stereo::Wavy, "3" => Stereo::Hash, _ => Stereo::None };
                    }
                }
                if a < d.atoms.len() && b < d.atoms.len() {
                    d.bonds.push(Bond { a, b, order: order.clamp(1, 3), stereo: st, dbl: DblPos::Auto, color: None, extra: None });
                    // "ENDPTS=(5 1 2 3 4 5) ATTACH=ANY": the group is on one of these atoms.
                    if let Some((_, list)) = t.split_once("ENDPTS=(").filter(|_| t.contains("ATTACH=ANY")) {
                        let list: Vec<usize> = list.split(')').next().unwrap_or("").split_whitespace().skip(1).filter_map(|x| x.parse::<usize>().ok()?.checked_sub(1)).collect();
                        if let Some(&star) = [a, b].iter().find(|&&i| d.atoms[i].label.as_deref() == Some("*") && !list.is_empty()) {
                            d.atoms[star].among = Some(Box::new(list));
                        }
                    }
                }
            }
        }
    } else {
        let na: usize = counts.get(0..3).unwrap_or("0").trim().parse().map_err(|_| tr("bad counts line"))?;
        let nb: usize = counts.get(3..6).unwrap_or("0").trim().parse().map_err(|_| tr("bad counts line"))?;
        for k in 0..na {
            let l = lines.get(4 + k).ok_or(tr("missing atom line"))?;
            let x: f32 = l.get(0..10).unwrap_or("0").trim().parse().unwrap_or(0.0);
            let y: f32 = l.get(10..20).unwrap_or("0").trim().parse().unwrap_or(0.0);
            let sym = l.get(31..34).unwrap_or("C").trim();
            raw.push((x, y));
            let mut a = atom_from_symbol(sym, pos2(0.0, 0.0));
            let cc: i32 = l.get(36..39).unwrap_or("0").trim().parse().unwrap_or(0);
            if cc != 0 && cc != 4 {
                a.charge = (4 - cc) as i8;
            }
            d.atoms.push(a);
        }
        for k in 0..nb {
            let l = lines.get(4 + na + k).ok_or(tr("missing bond line"))?;
            let a: usize = l.get(0..3).unwrap_or("0").trim().parse::<usize>().map_err(|_| tr("bad bond"))?;
            let b: usize = l.get(3..6).unwrap_or("0").trim().parse::<usize>().map_err(|_| tr("bad bond"))?;
            let order: u8 = l.get(6..9).unwrap_or("1").trim().parse().unwrap_or(1);
            let st: u8 = l.get(9..12).unwrap_or("0").trim().parse().unwrap_or(0);
            if a == 0 || b == 0 || a > na || b > na {
                continue;
            }
            let stereo = match st { 1 => Stereo::Wedge, 6 => Stereo::Hash, 4 => Stereo::Wavy, _ => Stereo::None };
            d.bonds.push(Bond { a: a - 1, b: b - 1, order: if order == 4 { 1 } else { order.clamp(1, 3) }, stereo, dbl: DblPos::Auto, color: None, extra: None });
        }
        let mut charges_reset = false;
        for l in &lines[4 + na + nb..] {
            if l.starts_with("M  END") {
                break;
            }
            let key = l.get(0..6).unwrap_or("");
            if key == "M  CHG" || key == "M  ISO" || key == "M  RAD" {
                if key == "M  CHG" && !charges_reset {
                    for a in &mut d.atoms {
                        a.charge = 0;
                    }
                    charges_reset = true;
                }
                let f: Vec<&str> = l[6..].split_whitespace().collect();
                let n: usize = f.first().and_then(|x| x.parse().ok()).unwrap_or(0);
                for k in 0..n {
                    let idx: usize = f.get(1 + 2 * k).and_then(|x| x.parse().ok()).unwrap_or(0);
                    let v: i32 = f.get(2 + 2 * k).and_then(|x| x.parse().ok()).unwrap_or(0);
                    if idx == 0 || idx > d.atoms.len() {
                        continue;
                    }
                    let a = &mut d.atoms[idx - 1];
                    match key {
                        "M  CHG" => a.charge = v as i8,
                        "M  ISO" => a.isotope = v as u16,
                        _ => a.radical = if v == 2 { 1 } else if v > 0 { 2 } else { 0 },
                    }
                }
            }
        }
    }
    place_raw(&mut d, &raw);
    Ok(d)
}

/// Turn file coordinates (y up) into drawing coordinates with the usual bond length.
fn place_raw(d: &mut Doc, raw: &[(f32, f32)]) {
    let mut lens: Vec<f32> = d
        .bonds
        .iter()
        .map(|b| {
            let (x1, y1) = raw[b.a];
            let (x2, y2) = raw[b.b];
            ((x1 - x2).powi(2) + (y1 - y2).powi(2)).sqrt()
        })
        .filter(|l| *l > 1e-4)
        .collect();
    lens.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let all_zero = raw.iter().all(|(x, y)| x.abs() < 1e-4 && y.abs() < 1e-4);
    let med = lens.get(lens.len() / 2).copied().unwrap_or(1.5);
    let s = BOND_LEN / med;
    for (k, a) in d.atoms.iter_mut().enumerate() {
        a.pos = pos2(raw[k].0 * s, -raw[k].1 * s);
    }
    if all_zero && d.atoms.len() > 1 {
        chem::layout(d);
    }
    crate::variable::forget_lists(d);
}

/// Read an SD file: every record, placed side by side.
pub fn read_sdf(text: &str) -> Result<Doc, String> {
    let mut out = Doc::default();
    let mut x = 0.0;
    // Records end with a line "$$$$". The first line of a record is its title and is often empty,
    // so it has to stay; a record that can't be read that way may have extra empty lines before it.
    let mut records = vec![String::new()];
    for l in text.lines() {
        if l.trim_end() == "$$$$" {
            records.push(String::new());
        } else if let Some(r) = records.last_mut() {
            r.push_str(l);
            r.push('\n');
        }
    }
    for rec in records {
        if rec.trim().is_empty() {
            continue;
        }
        let d = read_molfile(&rec).or_else(|e| read_molfile(rec.trim_start_matches('\n')).map_err(|_| e))?;
        let b = d.bounds_of(None).unwrap_or(egui::Rect::from_min_size(egui::Pos2::ZERO, vec2(0.0, 0.0)));
        out.merge(&d, vec2(x - b.min.x, -b.center().y));
        x += b.width() + BOND_LEN * 2.0;
    }
    if out.atoms.is_empty() {
        return Err(tr("no structures found").into());
    }
    Ok(out)
}

pub fn write_sdf(d: &Doc) -> String {
    let mut s = String::new();
    for f in d.fragments() {
        let sel = Selection { atoms: f.into_iter().collect(), ..Default::default() };
        let part = d.extract(&sel);
        s.push_str(&write_molfile_v2000(&part, ""));
        s.push_str("$$$$\n");
    }
    s
}

// ---------------------------------------------------------------------------
// Reactions: fragments left of the first arrow are reactants, right are products.

pub fn split_reaction(d: &Doc) -> (Vec<Doc>, Vec<Doc>) {
    let frags = d.fragments();
    let arrow = d.arrows.iter().find(|a| a.kind != ArrowKind::Line && a.kind != ArrowKind::Curved);
    let mut re = Vec::new();
    let mut pr = Vec::new();
    for f in frags {
        let c = chem::centroid(d, &f);
        let sel = Selection { atoms: f.into_iter().collect(), ..Default::default() };
        let part = d.extract(&sel);
        let is_product = match arrow {
            Some(a) => {
                let dir = (a.to - a.from).normalized();
                let mid = a.from + (a.to - a.from) * 0.5;
                (c - mid).dot(dir) > 0.0
            }
            None => false,
        };
        if is_product { pr.push(part) } else { re.push(part) }
    }
    (re, pr)
}

pub fn write_rxn_v2000(d: &Doc) -> String {
    if crate::variable::any(d) {
        return write_rxn_v3000(d);
    }
    let (re, pr) = split_reaction(d);
    let mut s = String::from("$RXN\n\n  Bondwrite\n\n");
    s.push_str(&format!("{:>3}{:>3}\n", re.len(), pr.len()));
    for m in re.iter().chain(pr.iter()) {
        s.push_str("$MOL\n");
        s.push_str(&write_molfile_v2000(m, ""));
    }
    s
}

pub fn write_rxn_v3000(d: &Doc) -> String {
    let (re, pr) = split_reaction(d);
    let mut s = String::from("$RXN V3000\n\n  Bondwrite\n\n");
    s.push_str(&format!("M  V30 COUNTS {} {}\n", re.len(), pr.len()));
    s.push_str("M  V30 BEGIN REACTANT\n");
    for m in &re {
        s.push_str(&v3000_ctab(&expand_labels(&crate::variable::stated(m))));
    }
    s.push_str("M  V30 END REACTANT\nM  V30 BEGIN PRODUCT\n");
    for m in &pr {
        s.push_str(&v3000_ctab(&expand_labels(&crate::variable::stated(m))));
    }
    s.push_str("M  V30 END PRODUCT\nM  END\n");
    s
}

fn lay_out_reaction(re: Vec<Doc>, pr: Vec<Doc>) -> Doc {
    let mut out = Doc::default();
    let mut x = 0.0;
    let place = |out: &mut Doc, m: &Doc, x: &mut f32| {
        let b = m.bounds_of(None).unwrap_or(egui::Rect::from_min_size(egui::Pos2::ZERO, vec2(0.0, 0.0)));
        out.merge(m, vec2(*x - b.min.x, -b.center().y));
        *x += b.width() + BOND_LEN;
    };
    for (k, m) in re.iter().enumerate() {
        if k > 0 {
            out.captions.push(Caption { pos: pos2(x - BOND_LEN * 0.75, -8.0), text: "+".into(), size: 14.0, bold: false, italic: false, serif: false, formula: false, color: None, extra: None, seq: None, align: Default::default(), marks: Vec::new(), grouped: 0 });
        }
        place(&mut out, m, &mut x);
    }
    out.arrows.push(Arrow { from: pos2(x, 0.0), to: pos2(x + BOND_LEN * 2.5, 0.0), kind: ArrowKind::Reaction, color: None, extra: None, style: Default::default(), grouped: 0 });
    x += BOND_LEN * 3.5;
    for (k, m) in pr.iter().enumerate() {
        if k > 0 {
            out.captions.push(Caption { pos: pos2(x - BOND_LEN * 0.75, -8.0), text: "+".into(), size: 14.0, bold: false, italic: false, serif: false, formula: false, color: None, extra: None, seq: None, align: Default::default(), marks: Vec::new(), grouped: 0 });
        }
        place(&mut out, m, &mut x);
    }
    out
}

pub fn read_rxn(text: &str) -> Result<Doc, String> {
    let lines: Vec<&str> = text.lines().collect();
    if lines.is_empty() || !lines[0].starts_with("$RXN") {
        return Err(tr("not a reaction file").into());
    }
    if lines[0].contains("V3000") {
        // Split into CTAB blocks.
        let mut re = Vec::new();
        let mut pr = Vec::new();
        let mut section = 0;
        let mut block: Vec<String> = Vec::new();
        for l in &lines {
            let t = l.trim();
            if t.contains("BEGIN REACTANT") { section = 1; continue; }
            if t.contains("BEGIN PRODUCT") { section = 2; continue; }
            if t.contains("BEGIN AGENT") { section = 3; continue; }
            if t.contains("BEGIN CTAB") { block.clear(); }
            block.push(l.to_string());
            if t.contains("END CTAB") {
                let molfile = format!("\n\n\n  0  0  0     0  0            999 V3000\n{}\nM  END\n", block.join("\n"));
                let m = read_molfile(&molfile)?;
                match section { 1 => re.push(m), 2 => pr.push(m), _ => {} }
                block.clear();
            }
        }
        return Ok(lay_out_reaction(re, pr));
    }
    let counts = lines.get(4).ok_or(tr("missing counts"))?;
    let nr: usize = counts.get(0..3).unwrap_or("0").trim().parse().unwrap_or(0);
    let np: usize = counts.get(3..6).unwrap_or("0").trim().parse().unwrap_or(0);
    let mols: Vec<&str> = text.split("$MOL").skip(1).collect();
    let mut re = Vec::new();
    let mut pr = Vec::new();
    for (k, m) in mols.iter().enumerate() {
        let m = m.strip_prefix('\n').or_else(|| m.strip_prefix("\r\n")).unwrap_or(m);
        let d = read_molfile(m)?;
        if k < nr { re.push(d) } else if k < nr + np { pr.push(d) }
    }
    Ok(lay_out_reaction(re, pr))
}

// ---------------------------------------------------------------------------
// CML

pub fn write_cml(d0: &Doc) -> String {
    let d = plain_atoms(d0);
    let mut s = String::from("<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n<cml xmlns=\"http://www.xml-cml.org/schema\">\n");
    for (fi, f) in d.fragments().iter().enumerate() {
        s.push_str(&format!(" <molecule id=\"m{}\">\n  <atomArray>\n", fi + 1));
        for &i in f {
            let a = &d.atoms[i];
            // A label that can't be drawn out as atoms ("R1", "X") is a dummy atom with that title.
            let sym = if a.el == 0 || a.label.is_some() { "R" } else { elements::symbol(a.el) };
            let mut extra = String::new();
            if let Some(l) = &a.label {
                extra.push_str(&format!(" title=\"{}\"", xml::escape(l)));
            }
            if a.radical != 0 {
                // One unpaired electron is a doublet; two electrons are written as a singlet, as in a Molfile.
                extra.push_str(&format!(" spinMultiplicity=\"{}\"", if a.radical == 1 { 2 } else { 1 }));
            }
            if a.charge != 0 {
                extra.push_str(&format!(" formalCharge=\"{}\"", a.charge));
            }
            if a.isotope != 0 {
                extra.push_str(&format!(" isotopeNumber=\"{}\"", a.isotope));
            }
            if a.label.is_none() {
                extra.push_str(&format!(" hydrogenCount=\"{}\"", d.implicit_h(i)));
            }
            s.push_str(&format!(
                "   <atom id=\"a{}\" elementType=\"{}\" x2=\"{:.4}\" y2=\"{:.4}\"{}/>\n",
                i + 1, sym, a.pos.x * MOL_SCALE, -a.pos.y * MOL_SCALE, extra
            ));
        }
        s.push_str("  </atomArray>\n  <bondArray>\n");
        for (bi, b) in d.bonds.iter().enumerate() {
            if !f.contains(&b.a) {
                continue;
            }
            let st = match b.stereo { Stereo::Wedge => "<bondStereo>W</bondStereo>", Stereo::Hash => "<bondStereo>H</bondStereo>", _ => "" };
            if st.is_empty() {
                s.push_str(&format!("   <bond id=\"b{}\" atomRefs2=\"a{} a{}\" order=\"{}\"/>\n", bi + 1, b.a + 1, b.b + 1, b.order));
            } else {
                s.push_str(&format!("   <bond id=\"b{}\" atomRefs2=\"a{} a{}\" order=\"{}\">{}</bond>\n", bi + 1, b.a + 1, b.b + 1, b.order, st));
            }
        }
        s.push_str("  </bondArray>\n </molecule>\n");
    }
    s.push_str("</cml>\n");
    s
}

pub fn read_cml(text: &str) -> Result<Doc, String> {
    cml_as_written(text).map(Doc::within_reach)
}

fn cml_as_written(text: &str) -> Result<Doc, String> {
    let root = xml::parse(text)?;
    let mut d = Doc::default();
    let mut raw = Vec::new();
    let mut ids: HashMap<String, usize> = HashMap::new();
    fn walk<'a>(n: &'a xml::Node, out: &mut Vec<&'a xml::Node>, name: &str) {
        if n.local() == name {
            out.push(n);
        }
        for c in n.elements() {
            walk(c, out, name);
        }
    }
    let mut atoms = Vec::new();
    walk(&root, &mut atoms, "atom");
    for a in atoms {
        let sym = a.attr("elementType").unwrap_or("C");
        let x: f32 = a.attr("x2").or(a.attr("x3")).and_then(|v| v.parse().ok()).unwrap_or(0.0);
        let y: f32 = a.attr("y2").or(a.attr("y3")).and_then(|v| v.parse().ok()).unwrap_or(0.0);
        let sym = if matches!(sym, "R" | "Du" | "Dummy") { a.attr("title").unwrap_or(sym) } else { sym };
        let mut at = atom_from_symbol(sym, pos2(0.0, 0.0));
        at.radical = match a.attr("spinMultiplicity").and_then(|v| v.parse::<u8>().ok()) {
            Some(2) => 1,
            Some(1 | 3) => 2,
            _ => 0,
        };
        at.charge = a.attr("formalCharge").and_then(|v| v.parse().ok()).unwrap_or(0);
        at.isotope = a.attr("isotopeNumber").and_then(|v| v.parse().ok()).unwrap_or(0);
        if let Some(id) = a.attr("id") {
            ids.insert(id.to_string(), d.atoms.len());
        }
        raw.push((x, y));
        d.atoms.push(at);
    }
    let mut bonds = Vec::new();
    walk(&root, &mut bonds, "bond");
    for b in bonds {
        let refs: Vec<&str> = b.attr("atomRefs2").unwrap_or("").split_whitespace().collect();
        if refs.len() != 2 {
            continue;
        }
        let (Some(&x), Some(&y)) = (ids.get(refs[0]), ids.get(refs[1])) else { continue };
        let order = match b.attr("order").unwrap_or("1") {
            "2" | "D" | "d" => 2,
            "3" | "T" | "t" => 3,
            _ => 1,
        };
        let st = b.elements().find(|c| c.local() == "bondStereo").map(|c| c.text());
        let stereo = match st.as_deref() { Some("W") => Stereo::Wedge, Some("H") => Stereo::Hash, _ => Stereo::None };
        d.bonds.push(Bond { a: x, b: y, order, stereo, dbl: DblPos::Auto, color: None, extra: None });
    }
    if d.atoms.is_empty() {
        return Err(tr("no atoms in CML").into());
    }
    place_raw(&mut d, &raw);
    Ok(d)
}
