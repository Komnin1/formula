//! Variable attachment (IUPAC 2008, GR-9.4): a group on a ring at a place that is not stated, or
//! not known. The bond from the group crosses the middle of a side of the ring and ends inside
//! it, at a point that is no atom (an asterisk, until the bond is drawn). The drawing stands for
//! every compound that has the group in place of a hydrogen on one of the ring's atoms; several
//! such groups are independent of one another.
//!
//! What a point means follows from the drawing: the ring it lies in, and any ring fused to that
//! one which the bond passes through on its way. Only a choice of places that the drawing does
//! not show (some atoms of a ring, as other programs can store) is kept as a list, `Atom::among`.

use crate::doc::{BOND_LEN, Doc, Selection, angle_of, rot};
use crate::{chem, elements, names};
use egui::{Pos2, Vec2, vec2};
use std::collections::{BTreeSet, HashMap, HashSet};

#[cfg(test)]
mod tests;
mod text;
pub use text::{Said, each_alternative, from_name, from_variant, joined, structure_name};

const STAR: &str = "*";
/// How far beyond the side of the ring the group stands (in a drawing of the usual size).
const BEYOND: f32 = BOND_LEN * 0.8;
/// How far from the point its bond ends, alone in the ring and beside others.
const SHORT: f32 = BOND_LEN * 0.14;
const SHORT_BESIDE: f32 = BOND_LEN * 0.36;
/// The mark in place of the ring where a group is compared with another.
const MARK: u8 = 118;

/// Is this atom the point of a variable attachment?
pub fn is_point(d: &Doc, i: usize) -> bool {
    d.atoms.get(i).is_some_and(|a| a.among.is_some() && a.label.as_deref() == Some(STAR))
}

pub fn any(d: &Doc) -> bool {
    d.atoms.iter().any(|a| a.among.is_some()) && (0..d.atoms.len()).any(|i| is_point(d, i))
}

fn polygon(d: &Doc, ring: &[usize]) -> Vec<Pos2> {
    ring.iter().map(|&i| d.atoms[i].pos).collect()
}

fn inside(p: Pos2, poly: &[Pos2]) -> bool {
    let n = poly.len();
    (0..n).filter(|&k| {
        let (a, b) = (poly[k], poly[(k + 1) % n]);
        (a.y > p.y) != (b.y > p.y) && p.x < (b.x - a.x) * (p.y - a.y) / (b.y - a.y) + a.x
    })
    .count()
        % 2
        == 1
}

fn area(poly: &[Pos2]) -> f32 {
    let n = poly.len();
    ((0..n).map(|k| poly[k].x * poly[(k + 1) % n].y - poly[(k + 1) % n].x * poly[k].y).sum::<f32>() / 2.0).abs()
}

/// How much of a line lies in a ring.
fn length_inside(poly: &[Pos2], a: Pos2, b: Pos2) -> f32 {
    const N: usize = 48;
    let hits = (0..N).filter(|&k| inside(a + (b - a) * ((k as f32 + 0.5) / N as f32), poly)).count();
    (b - a).length() * hits as f32 / N as f32
}

/// The ring a point of the drawing lies in: the smallest of those around it.
fn home<'a>(d: &Doc, rings: &'a [Vec<usize>], p: Pos2) -> Option<&'a Vec<usize>> {
    rings
        .iter()
        .map(|r| (r, polygon(d, r)))
        .filter(|(_, poly)| inside(p, poly))
        .min_by(|x, y| area(&x.1).total_cmp(&area(&y.1)))
        .map(|x| x.0)
}

fn fused(a: &[usize], b: &[usize]) -> bool {
    a.iter().filter(|i| b.contains(i)).count() >= 2
}

/// The rings a point speaks of, its own first and the farthest from it last, for a bond that
/// comes from `group`.
fn rings_for(d: &Doc, rings: &[Vec<usize>], point: usize, group: Option<usize>) -> Vec<Vec<usize>> {
    let p = d.atoms[point].pos;
    if let Some(list) = listed(d, point) {
        // As few rings as hold the places listed.
        let mut left = list.clone();
        let mut of: Vec<Vec<usize>> = Vec::new();
        while let Some((n, r)) = rings.iter().map(|r| (r.iter().filter(|i| left.contains(i)).count(), r)).max_by_key(|x| x.0)
            && n > 0
        {
            left.retain(|i| !r.contains(i));
            of.push(r.clone());
        }
        // The point's own: the one it lies in, else one at the end of the system.
        let Some(own) = of.iter().find(|r| inside(p, &polygon(d, r))).or_else(|| of.iter().min_by_key(|r| of.iter().filter(|x| fused(x, r)).count())).cloned() else { return Vec::new() };
        let c = chem::centroid(d, &own);
        of.sort_by(|a, b| (chem::centroid(d, a) - c).length().total_cmp(&(chem::centroid(d, b) - c).length()));
        return of;
    }
    let Some(own) = home(d, rings, p) else { return Vec::new() };
    let mut out = vec![own.clone()];
    if let Some(g) = group {
        let q = d.atoms[g].pos;
        while let Some(r) = rings.iter().find(|r| !out.contains(r) && out.iter().any(|o| fused(o, r)) && length_inside(&polygon(d, r), q, p) > BOND_LEN * 0.4) {
            out.push(r.clone());
        }
    }
    out
}

/// The places a point lists, where it does.
fn listed(d: &Doc, point: usize) -> Option<Vec<usize>> {
    let list: Vec<usize> = d.atoms[point].among.as_ref()?.iter().copied().filter(|&i| i < d.atoms.len() && !is_point(d, i)).collect();
    (!list.is_empty()).then_some(list)
}

/// The ring atoms a point speaks of: those of its rings, or the ones it lists.
fn ring_atoms(d: &Doc, rings: &[Vec<usize>], point: usize, group: Option<usize>) -> Vec<usize> {
    if let Some(list) = listed(d, point) {
        return list;
    }
    let mut out: Vec<usize> = Vec::new();
    for i in rings_for(d, rings, point, group).into_iter().flatten() {
        if !out.contains(&i) {
            out.push(i);
        }
    }
    out
}

/// Hydrogen atoms that are drawn on an atom.
fn drawn_h(d: &Doc, k: usize) -> Vec<usize> {
    d.neighbors(k)
        .into_iter()
        .filter(|&h| {
            let a = &d.atoms[h];
            a.el == elements::H && a.label.is_none() && a.isotope == 0 && a.charge == 0 && d.degree(h) == 1
        })
        .collect()
}

/// The hydrogens an atom can give for groups.
fn room(d: &Doc, k: usize) -> i32 {
    let a = &d.atoms[k];
    if a.label.is_some() || a.el == 0 || a.monomer.is_some() { 0 } else { d.implicit_h(k) + drawn_h(d, k).len() as i32 }
}

/// One end of a bond that is at no stated atom.
#[derive(Clone, Debug)]
pub struct Open {
    pub bond: usize,
    pub point: usize,
    /// The atom at the other end of the bond.
    pub group: usize,
    pub order: i32,
    /// The ring the point lies in, and the fused rings the bond passes through (none: the point
    /// lies in no ring).
    pub rings: Vec<Vec<usize>>,
    /// The ring atoms the drawing speaks of.
    pub ring: Vec<usize>,
    /// Those of them that have a hydrogen to give.
    pub places: Vec<usize>,
}

/// The bonds of a drawing that end at a point.
pub fn opens(d: &Doc) -> Vec<Open> {
    if !any(d) {
        return Vec::new();
    }
    let rings = chem::sssr(d);
    let mut out = Vec::new();
    for (bond, b) in d.bonds.iter().enumerate() {
        for (point, group) in [(b.a, b.b), (b.b, b.a)] {
            if !is_point(d, point) {
                continue;
            }
            let mut ring = ring_atoms(d, &rings, point, Some(group));
            let own = rings_for(d, &rings, point, Some(group));
            // (A bond from the point to an atom of the ring itself says nothing.)
            if ring.contains(&group) || own.iter().any(|r| r.contains(&group)) {
                ring.clear();
            }
            let places = ring.iter().copied().filter(|&k| room(d, k) >= b.order as i32).collect();
            out.push(Open { bond, point, group, order: b.order as i32, rings: own, ring, places });
        }
    }
    out
}

/// The places a point stands for, with or without a bond: what is shown while the mouse is on it.
pub fn places(d: &Doc, point: usize) -> Vec<usize> {
    let with: Vec<Open> = opens(d).into_iter().filter(|o| o.point == point).collect();
    if let Some(o) = with.first() {
        return o.places.clone();
    }
    ring_atoms(d, &chem::sssr(d), point, None).into_iter().filter(|&k| room(d, k) > 0).collect()
}

/// Each point with an atom of its ring, which it belongs together with.
pub fn links(d: &Doc) -> Vec<(usize, usize)> {
    if !any(d) {
        return Vec::new();
    }
    let rings = chem::sssr(d);
    (0..d.atoms.len()).filter(|&i| is_point(d, i)).filter_map(|i| Some((i, *ring_atoms(d, &rings, i, None).iter().find(|&&k| !is_point(d, k))?))).collect()
}

/// A point with a bond whose ring is there is drawn without its asterisk.
pub fn hidden(d: &Doc, i: usize) -> bool {
    is_point(d, i) && d.degree(i) > 0 && !ring_atoms(d, &chem::sssr(d), i, None).is_empty()
}

/// How far from the point `i` a bond that leaves it in the direction `dir` ends (0: `i` is no
/// point): a little for one alone, more for several in a ring, which are not joined.
pub fn clip(d: &Doc, i: usize, dir: Vec2) -> f32 {
    if !is_point(d, i) {
        return 0.0;
    }
    let (p, size) = (d.atoms[i].pos, d.atoms[i].size);
    if !hidden(d, i) {
        return (crate::render::STAR_REACH + d.style.margin) * size;
    }
    let others = d.degree(i) > 1 || (0..d.atoms.len()).any(|k| k != i && is_point(d, k) && d.degree(k) > 0 && (d.atoms[k].pos - p).length() < BOND_LEN * 0.4 * size);
    let most = home(d, &chem::sssr(d), p).map_or(f32::MAX, |r| to_side(&polygon(d, r), p, dir) * 0.5);
    (if others { SHORT_BESIDE } else { SHORT } * size).min(most)
}

/// The bonds of variable attachments that pass over the bond `bi`, each from its end inside the
/// ring to its group.
pub fn crossing(d: &Doc, opens: &[Open], bi: usize) -> Vec<(Pos2, Pos2)> {
    let b = &d.bonds[bi];
    if opens.is_empty() || is_point(d, b.a) || is_point(d, b.b) {
        return Vec::new();
    }
    let (a, e) = (d.atoms[b.a].pos, d.atoms[b.b].pos);
    let turn = |p: Pos2, q: Pos2, r: Pos2| (q - p).x * (r - p).y - (q - p).y * (r - p).x;
    opens
        .iter()
        .filter(|o| !o.ring.is_empty() && o.group != b.a && o.group != b.b)
        .filter_map(|o| {
            let (p, q) = (d.atoms[o.point].pos, d.atoms[o.group].pos);
            let p = p + (q - p).normalized() * clip(d, o.point, (q - p).normalized());
            (turn(p, q, a) * turn(p, q, e) < 0.0 && turn(a, e, p) * turn(a, e, q) < 0.0).then_some((p, q))
        })
        .collect()
}

/// How far it is from a point inside a ring to its side, in the direction `dir`.
fn to_side(poly: &[Pos2], p: Pos2, dir: Vec2) -> f32 {
    let n = poly.len();
    (0..n)
        .filter_map(|k| {
            let (a, b) = (poly[k], poly[(k + 1) % n]);
            let s = b - a;
            let den = dir.x * s.y - dir.y * s.x;
            if den.abs() < 1e-6 {
                return None;
            }
            let t = ((a - p).x * s.y - (a - p).y * s.x) / den;
            let u = ((a - p).x * dir.y - (a - p).y * dir.x) / den;
            (t > 0.0 && (-1e-3..=1.001).contains(&u)).then_some(t)
        })
        .fold(f32::MAX, f32::min)
}

// ---------------------------------------------------------------------------
// The compounds a drawing stands for

/// The atoms of the group at an open bond, its own atom first.
fn group_atoms(d: &Doc, o: &Open) -> Vec<usize> {
    let mut seen = vec![o.group];
    let mut k = 0;
    while k < seen.len() {
        for n in d.neighbors(seen[k]) {
            if n != o.point && !seen.contains(&n) {
                seen.push(n);
            }
        }
        k += 1;
    }
    seen
}

/// Whether two open bonds hold the same group for the same places.
fn alike(d: &Doc, a: &Open, b: &Open) -> bool {
    if a.order != b.order || a.places != b.places || is_point(d, a.group) || is_point(d, b.group) {
        return false;
    }
    let (x, y) = (group_atoms(d, a), group_atoms(d, b));
    if x.len() != y.len() || x.iter().any(|i| y.contains(i)) {
        return false;
    }
    let marked = |atoms: &[usize], o: &Open| {
        let set: BTreeSet<usize> = atoms.iter().copied().collect();
        let at = set.iter().position(|&i| i == o.group).unwrap_or(0);
        let mut g = d.extract(&Selection { atoms: set, ..Default::default() });
        let m = g.add_atom(d.atoms[o.point].pos, MARK);
        g.add_bond(at, m, o.order as u8, crate::doc::Stereo::None);
        g
    };
    names::same_structure(&marked(&x, a), &marked(&y, b))
}

/// The ways to put the groups on places, each place as often as it has hydrogens to give; like
/// groups are not told apart. None where there are more than `limit`.
fn assignments(d: &Doc, opens: &[Open], limit: usize) -> Option<Vec<Vec<usize>>> {
    let before: Vec<Option<usize>> = (0..opens.len()).map(|j| (0..j).rev().find(|&i| alike(d, &opens[i], &opens[j]))).collect();
    let mut left: HashMap<usize, i32> = opens.iter().flat_map(|o| &o.places).map(|&k| (k, room(d, k))).collect();
    let mut out = Vec::new();
    fn go(opens: &[Open], before: &[Option<usize>], left: &mut HashMap<usize, i32>, at: &mut Vec<usize>, out: &mut Vec<Vec<usize>>, limit: usize) -> bool {
        let k = at.len();
        if k == opens.len() {
            out.push(at.clone());
            return out.len() <= limit;
        }
        let o = &opens[k];
        // (The indices of the places taken by like groups rise.)
        let from = before[k].and_then(|b| o.places.iter().position(|&p| p == at[b])).unwrap_or(0);
        for &p in &o.places[from..] {
            if left[&p] < o.order {
                continue;
            }
            *left.get_mut(&p).unwrap() -= o.order;
            at.push(p);
            let go_on = go(opens, before, left, at, out, limit);
            at.pop();
            *left.get_mut(&p).unwrap() += o.order;
            if !go_on {
                return false;
            }
        }
        true
    }
    go(opens, &before, &mut left, &mut Vec::new(), &mut out, limit).then_some(out)
}

/// The drawing with each group on the place chosen for it and without its points, and the atom
/// of `d` that each of its atoms is.
fn placed(d: &Doc, opens: &[Open], at: &[usize]) -> (Doc, Vec<usize>) {
    let mut out = d.clone();
    let mut gone: HashSet<usize> = (0..d.atoms.len()).filter(|&i| is_point(d, i) && (d.degree(i) == 0 || opens.iter().any(|o| o.point == i))).collect();
    let mut taken: HashMap<usize, i32> = HashMap::new();
    for (o, &k) in opens.iter().zip(at) {
        let b = &mut out.bonds[o.bond];
        if b.a == o.point {
            b.a = k;
        } else {
            b.b = k;
        }
        *taken.entry(k).or_default() += o.order;
        if let Some(h) = out.atoms[k].hydrogens.as_mut() {
            *h = h.saturating_sub(o.order as u8);
        }
    }
    // (A hydrogen that is drawn goes where the others are not enough.)
    for (k, n) in taken {
        gone.extend(drawn_h(d, k).into_iter().take((n - d.implicit_h(k)).max(0) as usize));
    }
    let owner = (0..d.atoms.len()).filter(|i| !gone.contains(i)).collect();
    out.remove_atoms(&gone);
    for a in &mut out.atoms {
        a.among = None;
    }
    (out, owner)
}

/// One of the compounds a drawing stands for, with the atom of `d` that each of its atoms is: what
/// its formula, mass and like properties are taken from. A group that finds no place stays apart.
pub fn settled(d: &Doc) -> (Doc, Vec<usize>) {
    let able: Vec<Open> = opens(d).into_iter().filter(|o| !o.places.is_empty()).collect();
    // (More than the limit is no failure here: the first way is all that is needed.)
    let mut left: HashMap<usize, i32> = HashMap::new();
    let mut taken = Vec::new();
    let mut at = Vec::new();
    for o in able {
        let free = |k: &usize| room(d, *k) - left.get(k).copied().unwrap_or(0) >= o.order;
        if let Some(&k) = o.places.iter().find(|k| free(k)) {
            *left.entry(k).or_default() += o.order;
            at.push(k);
            taken.push(o);
        }
    }
    placed(d, &taken, &at)
}

/// `settled` for some atoms of a drawing: the compound, and which of its atoms those are. None
/// where the drawing has no such group.
pub fn settled_part(d: &Doc, atoms: &[usize]) -> Option<(Doc, Vec<usize>)> {
    if !any(d) {
        return None;
    }
    let set: HashSet<usize> = atoms.iter().copied().collect();
    let (one, owner) = settled(d);
    let part = (0..owner.len()).filter(|&k| set.contains(&owner[k])).collect();
    Some((one, part))
}

/// The groups among these atoms that have no place: no hydrogen is left on the ring for them.
pub fn placeless(d: &Doc, atoms: &HashSet<usize>) -> usize {
    if !any(d) {
        return 0;
    }
    let (_, owner) = settled(d);
    opens(d).iter().filter(|o| !o.ring.is_empty() && atoms.contains(&o.group) && owner.contains(&o.point)).count()
}

/// A structure and what tells it from most others, to find it among many.
struct Known {
    d: Doc,
    key: Vec<u64>,
}

impl Known {
    fn new(d: Doc) -> Known {
        let key = names::label_invariants(&d);
        Known { d, key }
    }
    fn same(&self, o: &Known) -> bool {
        self.key == o.key && names::same_structure(&self.d, &o.d)
    }
}

fn known_compounds(d: &Doc, limit: usize) -> Option<Vec<Known>> {
    let all = opens(d);
    if all.iter().any(|o| o.places.is_empty()) {
        return None;
    }
    let mut out: Vec<Known> = Vec::new();
    for at in assignments(d, &all, limit * 12)? {
        let one = Known::new(placed(d, &all, &at).0);
        if !out.iter().any(|x| x.same(&one)) {
            out.push(one);
            if out.len() > limit {
                return None;
            }
        }
    }
    (!out.is_empty()).then_some(out)
}

/// Every compound a drawing stands for, each once. None where a group has no place, or where
/// there are more than `limit`.
pub fn compounds(d: &Doc, limit: usize) -> Option<Vec<Doc>> {
    Some(known_compounds(d, limit)?.into_iter().map(|k| k.d).collect())
}

// ---------------------------------------------------------------------------
// Drawing

/// Why no point was added.
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum No {
    /// No ring is selected.
    Ring,
    /// More than one ring, not fused, is selected.
    Several,
    /// No atom of the ring has a hydrogen to give.
    Hydrogen,
}

/// Put the point of a variable attachment in the middle of the selected ring (or of the only one
/// there is, where nothing is selected). Where some atoms of a ring are selected, the group may be
/// on those alone. The number of the point's atom.
pub fn add(d: &mut Doc, sel: &BTreeSet<usize>) -> Result<usize, No> {
    let rings = chem::sssr(d);
    let (mut whole, mut some): (Vec<&Vec<usize>>, Option<Vec<usize>>) = (rings.iter().filter(|r| r.iter().all(|i| sel.contains(i))).collect(), None);
    if whole.is_empty() {
        let picked = |r: &Vec<usize>| r.iter().copied().filter(|i| sel.contains(i)).collect::<Vec<usize>>();
        let all_in_one = |r: &&Vec<usize>| sel.iter().filter(|i| rings.iter().any(|x| x.contains(i))).all(|i| r.contains(i));
        match rings.iter().filter(all_in_one).find(|r| picked(r).len() >= 2) {
            Some(r) => {
                some = Some(picked(r));
                whole = vec![r];
            }
            None if sel.is_empty() && rings.len() == 1 => whole = vec![&rings[0]],
            None => return Err(if sel.is_empty() && rings.len() > 1 { No::Several } else { No::Ring }),
        }
    }
    // Rings fused to one another: the point goes in the one at the end, and speaks of them all.
    let joined = {
        let mut set = vec![whole[0]];
        while let Some(r) = whole.iter().find(|r| !set.contains(r) && set.iter().any(|s| fused(s, r))) {
            set.push(r);
        }
        set.len() == whole.len()
    };
    if !joined {
        return Err(No::Several);
    }
    let own = whole.iter().copied().min_by_key(|r| whole.iter().filter(|x| fused(x, r)).count()).unwrap();
    if whole.len() > 1 {
        let mut all: Vec<usize> = whole.iter().copied().flatten().copied().collect();
        all.sort_unstable();
        all.dedup();
        some = Some(all);
    }
    let places: Vec<usize> = some.as_ref().unwrap_or(own).iter().copied().filter(|&k| room(d, k) > 0).collect();
    if places.is_empty() {
        return Err(No::Hydrogen);
    }
    let c = chem::centroid(d, own);
    // One that is there and still without a bond will do.
    if let Some(i) = (0..d.atoms.len()).find(|&i| is_point(d, i) && d.degree(i) == 0 && (d.atoms[i].pos - c).length() < BOND_LEN * 0.3) {
        d.atoms[i].among = Some(Box::new(some.map_or(Vec::new(), |_| places)));
        return Ok(i);
    }
    let size = d.atoms[own[0]].size;
    let grouped = d.atoms[own[0]].grouped;
    Ok(put_point(d, c, some.map_or(Vec::new(), |_| places), size, grouped))
}

fn put_point(d: &mut Doc, at: Pos2, among: Vec<usize>, size: f32, grouped: u32) -> usize {
    let i = d.add_atom(at, 0);
    let a = &mut d.atoms[i];
    a.label = Some(STAR.into());
    a.among = Some(Box::new(among));
    a.size = size;
    a.grouped = grouped;
    i
}

/// The atom a new bond from `i` starts at: a point that has a bond already gets another beside
/// it, for the groups of a ring are independent of one another.
pub fn start(d: &mut Doc, i: usize) -> usize {
    if !is_point(d, i) || d.degree(i) == 0 {
        return i;
    }
    let a = d.atoms[i].clone();
    put_point(d, a.pos, a.among.map_or(Vec::new(), |l| *l), a.size, a.grouped)
}

/// The ways out of the ring `own` from a point in it, through the middle of each side: the
/// direction, how far it is to the side, and whether another ring lies beyond.
fn ways(d: &Doc, rings: &[Vec<usize>], own: &[usize], from: Pos2) -> Vec<(Vec2, f32, bool)> {
    let n = own.len();
    (0..n)
        .map(|k| {
            let (a, b) = (own[k], own[(k + 1) % n]);
            let v = d.atoms[a].pos + (d.atoms[b].pos - d.atoms[a].pos) * 0.5 - from;
            let shared = rings.iter().any(|r| r.contains(&a) && r.contains(&b) && !r.iter().all(|i| own.contains(i)));
            (v / v.length().max(1e-3), v.length(), shared)
        })
        .collect()
}

/// Where the group of a new bond from the point `i` goes: through the side of the ring with the
/// most room beyond it, a side at the left or right first. `but`: atoms that do not count.
pub fn way_out(d: &Doc, i: usize, but: &[usize]) -> Option<Pos2> {
    let rings = chem::sssr(d);
    let p = d.atoms[i].pos;
    let own = home(d, &rings, p)?;
    // Other points' bonds take their sides.
    let used: Vec<Vec2> = opens(d).iter().filter(|o| o.point != i && !but.contains(&o.group) && (d.atoms[o.point].pos - p).length() < BOND_LEN * 0.4).map(|o| (d.atoms[o.group].pos - p).normalized()).collect();
    let mut best: Option<(f32, Pos2)> = None;
    for (dir, far, shared) in ways(d, &rings, own, p) {
        let q = p + dir * (far + BEYOND * d.atoms[i].size);
        let near = (0..d.atoms.len()).filter(|&a| !is_point(d, a) && !own.contains(&a) && !but.contains(&a)).map(|a| (d.atoms[a].pos - q).length()).fold(BOND_LEN * 2.2, f32::min) / BOND_LEN;
        // (Next to it on the ring are groups that lean over the side.)
        let score = near + dir.x.abs() * 0.3 - if dir.x < 0.0 { 0.0 } else { 0.05 } - if shared { 4.0 } else { 0.0 } - if used.iter().any(|u| u.dot(dir) > 0.9) { 3.0 } else { 0.0 };
        if best.is_none_or(|b| score > b.0 + 1e-3) {
            best = Some((score, q));
        }
    }
    best.map(|b| b.1)
}

/// The end of a bond that is dragged from the point `i` to `cur`: through the middle of the side
/// nearest to that direction where angles are fixed, and out of the ring where lengths are.
pub fn drag_end(d: &Doc, i: usize, cur: Pos2, fixed_angles: bool, fixed_lengths: bool) -> Option<Pos2> {
    let p = d.atoms[i].pos;
    let rings = chem::sssr(d);
    let own = home(d, &rings, p)?;
    let v = cur - p;
    let mut dir = if v.length() > 1e-3 { v.normalized() } else { vec2(-1.0, 0.0) };
    if fixed_angles {
        dir = ways(d, &rings, own, p).into_iter().map(|w| w.0).max_by(|a, b| a.dot(dir).total_cmp(&b.dot(dir)))?;
    }
    let beyond = BEYOND * d.atoms[i].size;
    let mut out = to_side(&polygon(d, own), p, dir) + beyond;
    // Through a ring fused to this one, where the mouse is on its other side.
    for r in rings.iter().filter(|r| *r != own && fused(r, own)) {
        let poly = polygon(d, r);
        if length_inside(&poly, p, p + dir * v.length()) > BOND_LEN * 0.8 {
            let c = chem::centroid(d, r);
            out = out.max((c - p).dot(dir) + to_side(&poly, c, dir) + beyond);
        }
    }
    Some(p + dir * if fixed_lengths { out } else { v.length().max(out - beyond * 0.6) })
}

/// The atoms of a chain that is dragged from the point `i` to `cur`: the first beyond the side of
/// the ring, the others in a zigzag that turns off there by 60°, for in line with the bond from
/// the ring its first atom would not be seen.
pub fn chain(d: &Doc, i: usize, cur: Pos2, fixed_angles: bool) -> Option<Vec<Pos2>> {
    use std::f32::consts::{FRAC_PI_2, FRAC_PI_6, PI, TAU};
    let q = drag_end(d, i, cur, fixed_angles, true)?;
    let mut out = vec![q];
    let v = cur - q;
    if v.length() < BOND_LEN * 0.5 {
        return Some(out);
    }
    let u = (q - d.atoms[i].pos).normalized();
    let turn = (u.x * v.y - u.y * v.x).atan2(u.dot(v));
    // Turns from the bond before: that of the zigzag's line, and from there that of its first bond.
    let s = FRAC_PI_6;
    let ways = if fixed_angles { vec![(s, s), (-s, -s), (3.0 * s, -s), (-3.0 * s, s)] } else { vec![(turn, s), (turn, -s)] };
    let off = |w: &(f32, f32)| ((w.0 - turn + PI).rem_euclid(TAU) - PI).abs() + ((w.0 + w.1).abs() - 2.0 * s).abs();
    let (line, first) = ways.into_iter().min_by(|a, b| off(a).total_cmp(&off(b)))?;
    let dir = rot(u, line);
    let side = rot(dir, FRAC_PI_2 * first.signum());
    let step = BOND_LEN * s.cos();
    for k in 1..=((v.length() / step).round() as usize).max(1) {
        out.push(q + dir * (step * k as f32) + if k % 2 == 1 { side * (BOND_LEN * 0.5) } else { Vec2::ZERO });
    }
    Some(out)
}

/// Which rings the points of a drawing belong to: taken before the atoms are moved, for the
/// drawing alone says it.
pub struct Held {
    opens: Vec<Open>,
    /// Points that have no bond, with their rings.
    bare: Vec<(usize, Vec<usize>)>,
}

pub fn held(d: &Doc) -> Held {
    if !any(d) {
        return Held { opens: Vec::new(), bare: Vec::new() };
    }
    let rings = chem::sssr(d);
    let bare = (0..d.atoms.len()).filter(|&i| is_point(d, i) && d.degree(i) == 0).filter_map(|i| Some((i, home(d, &rings, d.atoms[i].pos)?.clone()))).collect();
    Held { opens: opens(d), bare }
}

/// Put the points in the middle of their rings again and the groups beyond the sides their bonds
/// cross; `atoms` are those that may move. Rings and groups keep their shapes. `new`: the parts
/// have never stood together, so each group goes where there is most room for it.
pub fn tidy(d: &mut Doc, atoms: &[usize], held: &Held, new: bool) {
    let may: HashSet<usize> = atoms.iter().copied().collect();
    let rings = chem::sssr(d);
    // From the largest piece outwards, each piece once. (A point goes with its group.)
    let pieces = d.pieces();
    let piece = |i: usize| pieces.iter().position(|p| p.contains(&i)).unwrap_or(0);
    let mut left: Vec<&Open> = held.opens.iter().filter(|o| !o.rings.is_empty()).collect();
    // (The larger groups choose first.)
    left.sort_by_key(|o| std::cmp::Reverse(pieces[piece(o.group)].len()));
    let mut done: HashSet<usize> = HashSet::new();
    let mut order: Vec<usize> = (0..pieces.len()).collect();
    // (The rings that carry the groups before the groups.)
    order.sort_by_key(|&k| (held.opens.iter().any(|o| pieces[k].contains(&o.group)), std::cmp::Reverse(pieces[k].len())));
    for root in order {
        if !done.insert(root) {
            continue;
        }
        while let Some(k) = left.iter().position(|o| done.contains(&piece(o.group)) != done.contains(&piece(o.rings[0][0]))) {
            let o = left.remove(k);
            let (g, r) = (piece(o.group), piece(o.rings[0][0]));
            let from = d.atoms[o.group].pos;
            // The group moves to the ring, or the ring to the group, whichever stands already.
            let group: Vec<usize> = pieces[g].iter().copied().filter(|&i| i != o.point).collect();
            let ring_stays = done.contains(&r);
            let moves = if ring_stays { &group } else { &pieces[r] };
            let able = moves.iter().all(|i| may.contains(i));
            // The directions, as the group stands, that its bond to the ring may take: at 120° to
            // the other bond of its first atom, or away from them all.
            let others: Vec<Vec2> = d.neighbors(o.group).into_iter().filter(|&n| n != o.point).map(|n| (d.atoms[n].pos - from).normalized()).collect();
            let straight = d.bonds.iter().any(|b| (b.a == o.group || b.b == o.group) && b.order == 3);
            let away = -others.iter().fold(Vec2::ZERO, |s, v| s + *v);
            let now = d.atoms[o.point].pos - from;
            let bonds: Vec<Vec2> = match others[..] {
                [] if now.length() > 1e-3 => vec![now],
                [] => vec![vec2(1.0, 0.0)],
                [v] if !straight => vec![rot(v, 120f32.to_radians()), rot(v, -120f32.to_radians())],
                _ if away.length() < 0.1 => vec![rot(others[0], 90f32.to_radians()), rot(others[0], -90f32.to_radians())],
                _ => vec![away],
            };
            // The bond ends in the first of the rings it speaks of and comes in over the last one,
            // or the other way round.
            let mut ends = vec![(&o.rings[0], o.rings.last().filter(|x| *x != &o.rings[0]))];
            if let (true, Some(x)) = (new, ends[0].1) {
                ends.push((x, Some(&o.rings[0])));
            }
            let standing: Vec<Pos2> = (0..d.atoms.len()).filter(|&i| done.contains(&piece(i)) && !is_point(d, i) && !o.ring.contains(&i) && !o.rings.iter().any(|r| r.contains(&i))).map(|i| d.atoms[i].pos).collect();
            // The ring's middle, the way out of it and the bond's direction at the group, and how
            // good that is: near to how it was, or, for a new drawing, with room around it.
            let mut best: Option<(f32, Pos2, Vec2, Vec2)> = None;
            for (own, through) in ends {
                let c = chem::centroid(d, own);
                let used: Vec<Vec2> = held.opens.iter().filter(|x| x.bond != o.bond && x.rings.first() == Some(own) && done.contains(&piece(x.group))).map(|x| (d.atoms[x.group].pos - c).normalized()).collect();
                let sides = match through {
                    Some(x) => {
                        let m = chem::centroid(d, x);
                        let dir = (m - c).normalized();
                        vec![(dir, (m - c).length() + to_side(&polygon(d, x), m, dir), false)]
                    }
                    None => ways(d, &rings, own, c),
                };
                for (dir, far, shared) in sides {
                    let out = dir * (far + BEYOND * d.atoms[own[0]].size);
                    let taken = if used.iter().any(|u| u.dot(dir) > 0.9) { 4.0 } else if new && used.iter().any(|u| u.dot(dir) > 0.4) { 0.4 } else { 0.0 };
                    for b in bonds.iter().map(|b| b.normalized()) {
                        let turn = if ring_stays { angle_of(-dir) - angle_of(b) } else { angle_of(-b) - angle_of(dir) };
                        let good = if new && ring_stays {
                            let near = group.iter().map(|&i| c + out + rot(d.atoms[i].pos - from, turn)).flat_map(|p| standing.iter().map(move |q| (p - *q).length())).fold(BOND_LEN * 2.2, f32::min) / BOND_LEN;
                            near + dir.x.abs() * 0.3 + if dir.x < 0.0 { 0.05 } else { 0.0 }
                        } else if new {
                            turn.cos()
                        } else {
                            dir.dot((from - c).normalized()) + turn.cos() * 0.1
                        } - taken
                            - if new && shared { 4.0 } else { 0.0 };
                        if best.is_none_or(|x| good > x.0 + 1e-3) {
                            best = Some((good, c, out, b));
                        }
                    }
                }
            }
            if let Some((_, c, out, b)) = best {
                if ring_stays {
                    let turn = angle_of(-out) - angle_of(b);
                    for &i in group.iter().filter(|_| able) {
                        d.atoms[i].pos = c + out + rot(d.atoms[i].pos - from, turn);
                    }
                    d.atoms[o.point].pos = c;
                } else {
                    let (at, turn) = if able { (from + b * out.length(), angle_of(-b) - angle_of(out)) } else { (c, 0.0) };
                    for &i in pieces[r].iter().filter(|_| able) {
                        d.atoms[i].pos = at + rot(d.atoms[i].pos - c, turn);
                    }
                    d.atoms[o.point].pos = at;
                }
            }
            done.insert(g);
            done.insert(r);
        }
    }
    for (i, r) in &held.bare {
        d.atoms[*i].pos = chem::centroid(d, r);
    }
}

/// The points that move with these atoms: those of the rings that are wholly among them.
pub fn carried(d: &Doc, atoms: &BTreeSet<usize>) -> Vec<usize> {
    if !any(d) {
        return Vec::new();
    }
    let rings = chem::sssr(d);
    (0..d.atoms.len())
        .filter(|&i| !atoms.contains(&i) && is_point(d, i) && home(d, &rings, d.atoms[i].pos).is_some_and(|r| r.iter().all(|k| atoms.contains(k))))
        .collect()
}

/// A drawing whose points list their places and whose parts were laid out one by one (from
/// SMILES), put together.
pub fn gather(d: &mut Doc) {
    if !any(d) {
        return;
    }
    let held = held(d);
    let all: Vec<usize> = (0..d.atoms.len()).collect();
    tidy(d, &all, &held, true);
    forget_lists(d);
    // A methyl group is written out: its bare line would read as one drawn into the ring.
    for o in held.opens {
        let a = &mut d.atoms[o.group];
        if a.el == elements::C && a.label.is_none() && d.bonds.iter().filter(|b| b.a == o.group || b.b == o.group).count() == 1 {
            d.atoms[o.group].show = true;
        }
    }
}

/// Lay out a drawing that has points: the parts by themselves, then put together.
pub fn lay_out(d: &mut Doc) {
    let lists: Vec<(usize, Vec<usize>)> = (0..d.atoms.len()).filter(|&i| is_point(d, i)).map(|i| (i, places(d, i))).collect();
    for (i, _) in &lists {
        d.atoms[*i].among = None;
    }
    chem::layout(d);
    for (i, list) in lists {
        d.atoms[i].among = Some(Box::new(list));
    }
    gather(d);
}

/// The drawing with the places of each group listed at its point, whatever the drawing shows: for
/// files, which say it in words. Points alone, with no bond, are left out.
pub fn stated(d: &Doc) -> Doc {
    let mut out = d.clone();
    let mut lists: HashMap<usize, Vec<usize>> = HashMap::new();
    for o in opens(d) {
        lists.insert(o.point, if o.places.is_empty() { o.ring } else { o.places });
    }
    for (i, a) in out.atoms.iter_mut().enumerate() {
        if a.among.is_some() {
            a.among = lists.get(&i).filter(|l| !l.is_empty()).map(|l| Box::new(l.clone()));
        }
    }
    let bare: HashSet<usize> = (0..d.atoms.len()).filter(|&i| is_point(d, i) && d.degree(i) == 0).collect();
    out.remove_atoms(&bare);
    out
}

/// Take the group at the other end of bond `bi` off the ring atom `k` and draw it at any place of
/// `rings`, the first of which the point is put in. The list of places is kept where the
/// drawing by itself would say others.
fn open_bond(d: &mut Doc, bi: usize, k: usize, rings: &[Vec<usize>]) -> usize {
    let c = chem::centroid(d, &rings[0]);
    let (size, grouped) = (d.atoms[k].size, d.atoms[k].grouped);
    let mut all: Vec<usize> = rings.iter().flatten().copied().collect();
    all.sort_unstable();
    all.dedup();
    let p = put_point(d, c, all, size, grouped);
    let b = &mut d.bonds[bi];
    if b.a == k {
        b.a = p;
    } else {
        b.b = p;
    }
    b.stereo = crate::doc::Stereo::None;
    p
}

/// Forget the lists of places that say no more than the drawing does.
pub fn forget_lists(d: &mut Doc) {
    for i in (0..d.atoms.len()).filter(|&i| is_point(d, i)).collect::<Vec<_>>() {
        let list = d.atoms[i].among.as_ref().map_or(0, |l| l.len());
        if list == 0 {
            continue;
        }
        let sorted = |mut v: Vec<usize>| {
            v.sort_unstable();
            v
        };
        let was = sorted(places(d, i));
        let kept = d.atoms[i].among.replace(Box::default());
        if was.is_empty() || sorted(places(d, i)) != was {
            d.atoms[i].among = kept;
        }
    }
}
