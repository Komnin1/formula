//! Rows of acid centres in a drawing, and end atoms whose letters would fall on others.
//!
//! The chain of a di- or triphosphate is drawn straight, HO–P(=O)(OH)–O–P(=O)(OH)–OH with the
//! double bonds above it and the other groups below, as the Blue Book draws such acids and the
//! nucleotides (P-67.2, P-106.2). In a zigzag chain all the phosphorus atoms stand on one side,
//! and the groups of two neighbours fall on each other, which is never acceptable (IUPAC 2008,
//! GR-4.3). Where that happens at other atoms with four bonds, as in the bisphosphonates, the
//! end atoms take other places about their own atom (GR-4.3.2, GR-4.3.3, GR-4.3.9).

use crate::doc::{BOND_LEN, Doc, rot};
use egui::{Pos2, Rect, Vec2, vec2};
use std::collections::{HashMap, HashSet};

#[derive(Clone, Copy, PartialEq)]
enum Part {
    /// P, As, Sb, S, Se, Te, Si or Ge with four bonds.
    Centre,
    /// The atom between two of them.
    Link,
}

/// The rows of a structure: what each atom of them is.
#[derive(Default)]
pub struct Rows {
    part: HashMap<usize, Part>,
    ringed: HashSet<usize>,
}

/// The rows of a structure. Each holds at least two centres, one of them P, As or Sb, or Si or
/// Ge with two OH groups or other hetero atoms at its ends (a silicic acid, not a siloxane);
/// atoms of rings and typed labels take no part.
pub fn find(doc: &Doc, rings: &[Vec<usize>]) -> Rows {
    if !doc.atoms.iter().any(|a| matches!(a.el, 14 | 15 | 32 | 33 | 51)) {
        return Rows::default();
    }
    let ringed: HashSet<usize> = rings.iter().flatten().copied().collect();
    let adj = doc.adjacency();
    let acid = |i: usize| match doc.atoms[i].el {
        15 | 33 | 51 => true,
        14 | 32 => {
            let ends: Vec<usize> = adj[i].iter().map(|x| x.0).filter(|&n| adj[n].len() == 1).collect();
            ends.len() >= 2 && ends.iter().all(|&n| doc.atoms[n].el != crate::elements::C)
        }
        _ => false,
    };
    let plain = |i: usize| doc.atoms[i].label.is_none() && doc.atoms[i].monomer.is_none() && !ringed.contains(&i);
    let centre = |i: usize| plain(i) && adj[i].len() == 4 && (matches!(doc.atoms[i].el, 15 | 16 | 33 | 34 | 51 | 52) || acid(i));
    let joints: Vec<(usize, usize, usize)> = (0..adj.len())
        .filter(|&i| plain(i) && adj[i].len() == 2 && matches!(doc.atoms[i].el, 7 | 8 | 16 | 34 | 52) && adj[i].iter().all(|x| doc.bonds[x.1].order == 1))
        .map(|i| (i, adj[i][0].0, adj[i][1].0))
        .filter(|&(_, a, b)| centre(a) && centre(b))
        .collect();
    let mut part = HashMap::new();
    let mut seen: HashSet<usize> = HashSet::new();
    for &(_, first, _) in &joints {
        if !seen.insert(first) {
            continue;
        }
        let mut row = vec![first];
        let mut k = 0;
        while k < row.len() {
            for &(x, a, b) in &joints {
                if a == row[k] || b == row[k] {
                    let other = if a == row[k] { b } else { a };
                    if seen.insert(other) {
                        row.push(other);
                    }
                    seen.insert(x);
                }
            }
            k += 1;
        }
        if row.iter().any(|&i| acid(i)) {
            part.extend(joints.iter().filter(|j| row.contains(&j.1)).map(|j| (j.0, Part::Link)));
            part.extend(row.into_iter().map(|i| (i, Part::Centre)));
        }
    }
    Rows { part, ringed }
}

impl Rows {
    pub fn is_empty(&self) -> bool {
        self.part.is_empty()
    }

    fn is(&self, i: usize, p: Part) -> bool {
        self.part.get(&i) == Some(&p)
    }

    /// The four neighbours of a centre: the two on the line of the row, then the one above it
    /// and the one below it. On the line stand the joints, then the larger groups, carbon and
    /// OH; the double bond stands above.
    fn places(&self, doc: &Doc, c: usize) -> [usize; 4] {
        let mut n: Vec<(u8, usize, usize)> = doc
            .neighbors(c)
            .into_iter()
            .map(|x| {
                let double = doc.find_bond(c, x).is_some_and(|b| doc.bonds[b].order == 2);
                let a = &doc.atoms[x];
                let rank = if double {
                    6
                } else if self.is(x, Part::Link) {
                    0
                } else if doc.degree(x) > 1 {
                    1
                } else if a.el == crate::elements::C {
                    2
                } else if a.charge == 0 && doc.implicit_h(x) > 0 {
                    3
                } else {
                    4
                };
                (rank, if rank == 1 { 40 - crate::chem::branch_size(doc, c, x).min(40) } else { 0 }, x)
            })
            .collect();
        n.sort_by_key(|x| (x.0, x.1));
        [n[0].2, n[1].2, n[3].2, n[2].2]
    }

    /// The angle that Clean Up gives two neighbours of an atom of a row that is drawn straight, or
    /// of the atom it hangs on: none where nothing is special, as in a zigzag chain.
    pub fn angle(&self, doc: &Doc, c: usize, i: usize, j: usize) -> Option<f32> {
        use std::f32::consts::PI;
        match self.part.get(&c) {
            Some(_) => self.on_line(doc, c).filter(|l| l.contains(&i) == l.contains(&j)).map(|_| PI),
            None => {
                let foot = !self.part.is_empty() && doc.degree(c) == 2 && doc.atoms[c].el != crate::elements::C && !self.ringed.contains(&c) && opening(doc, c, i, j) < -0.7;
                (foot && [i, j].into_iter().any(|n| self.is(n, Part::Centre) && self.on_line(doc, n).is_some_and(|l| l.contains(&c)))).then_some(PI * 5.0 / 6.0)
            }
        }
    }

    /// The two neighbours of an atom of a row that stand on its line, where it is drawn straight:
    /// a joint and what is opposite to it.
    fn on_line(&self, doc: &Doc, c: usize) -> Option<[usize; 2]> {
        let near = doc.neighbors(c);
        let line = match self.part.get(&c)? {
            Part::Link => [near[0], near[1]],
            Part::Centre => {
                let joints: Vec<usize> = near.iter().copied().filter(|&n| self.is(n, Part::Link)).collect();
                let on = *joints.first()?;
                [on, *near.iter().filter(|n| **n != on).min_by(|x, y| opening(doc, c, **x, on).total_cmp(&opening(doc, c, **y, on)))?]
            }
        };
        (opening(doc, c, line[0], line[1]) < -0.85).then_some(line)
    }

    /// The straight lines in the rows of a drawing: the atoms on each from end to end, and what
    /// stands above and below each centre.
    pub fn lines(&self, doc: &Doc, atoms: &[usize]) -> Vec<Vec<usize>> {
        let mut out: Vec<Vec<usize>> = Vec::new();
        let mut done: HashSet<usize> = HashSet::new();
        for &c in atoms.iter().filter(|&&c| self.is(c, Part::Centre)) {
            let Some(on) = self.on_line(doc, c) else { continue };
            let across: Vec<usize> = doc.neighbors(c).into_iter().filter(|n| !on.contains(n)).collect();
            if let [over, under] = across[..] {
                out.push(vec![over, c, under]);
            }
            if done.contains(&c) {
                continue;
            }
            let mut line = vec![c];
            for side in on {
                line.reverse();
                let (mut last, mut next) = (c, Some(side));
                while let Some(n) = next.filter(|n| !line.contains(n)) {
                    line.push(n);
                    next = self.on_line(doc, n).filter(|l| l.contains(&last)).map(|l| if l[0] == last { l[1] } else { l[0] });
                    last = n;
                }
            }
            done.extend(&line);
            out.push(line);
        }
        out
    }

    /// The directions of the neighbours `todo` of atom `u`, if it belongs to a row or carries
    /// one; `near` are those already drawn, `flip` is the side to which its chain bends.
    #[allow(clippy::too_many_arguments)]
    pub fn dirs(&self, doc: &Doc, u: usize, near: &[usize], pdirs: &[Vec2], todo: &[usize], placed: &[bool], flip: bool) -> Option<Vec<Vec2>> {
        use std::f32::consts::FRAC_PI_2;
        if self.part.is_empty() || near.len() > 1 {
            return None;
        }
        let (right, up) = (vec2(1.0, 0.0), vec2(0.0, -1.0));
        match self.part.get(&u) {
            Some(Part::Link) => match pdirs.first() {
                Some(d) => Some(vec![-*d]),
                None => Some(vec![-right, right]),
            },
            Some(Part::Centre) => {
                let [on, on2, over, under] = self.places(doc, u);
                let way: HashMap<usize, Vec2> = match (near.first(), pdirs.first()) {
                    (Some(&n), Some(&d)) => {
                        let across = rot(d, FRAC_PI_2);
                        if n == on || n == on2 {
                            // The double bonds of a row all stand on one side.
                            let before = doc.neighbors(n).into_iter().find(|&w| w != u && placed[w] && self.is(n, Part::Link) && self.is(w, Part::Centre));
                            let side = match before {
                                Some(w) => Some(doc.atoms[self.places(doc, w)[2]].pos - doc.atoms[w].pos),
                                // (A large group below stands clear of the chain, which bends up.)
                                None if doc.degree(under) > 1 => doc.neighbors(n).into_iter().find(|&w| w != u && placed[w]).map(|w| doc.atoms[w].pos - doc.atoms[n].pos),
                                None => None,
                            };
                            let s = if side.is_some_and(|v| v.dot(across) < 0.0) { -across } else { across };
                            HashMap::from([(if n == on { on2 } else { on }, -d), (over, s), (under, -s)])
                        } else {
                            HashMap::from([(if n == over { under } else { over }, -d), (on, across), (on2, -across)])
                        }
                    }
                    _ => HashMap::from([(on, right), (on2, -right), (over, up), (under, -up)]),
                };
                todo.iter().map(|v| way.get(v).copied()).collect()
            }
            // The atom that carries a row: its chain and the row both lie level.
            None if near.len() == 1 && todo.len() == 1 && doc.atoms[u].el != crate::elements::C && !self.ringed.contains(&u) => {
                let holds = |c: usize| self.is(c, Part::Centre) && self.places(doc, c)[..2].contains(&u);
                let turn = |deg: f32| rot(pdirs[0], if flip { deg } else { -deg }.to_radians());
                let c = near[0];
                if !self.is(c, Part::Centre) {
                    return holds(todo[0]).then(|| vec![turn(150.0)]);
                }
                let from = |x: usize| if placed[x] { doc.atoms[x].pos - doc.atoms[c].pos } else { Vec2::ZERO };
                let [on, on2, over, under] = self.places(doc, c);
                // Out of a row: the group on its line bends away from a large one below, and
                // that one away from the row.
                let away = |deg: f32, v: Vec2| {
                    let (a, b) = (rot(pdirs[0], deg.to_radians()), rot(pdirs[0], -deg.to_radians()));
                    if (a.dot(v) - b.dot(v)).abs() < 0.1 { turn(deg) } else if a.dot(v) < b.dot(v) { a } else { b }
                };
                if u == on || u == on2 {
                    Some(vec![if doc.degree(under) > 1 { away(150.0, from(under)) } else { turn(150.0) }])
                } else if (u == under || u == over) && self.is(on, Part::Link) && !self.is(on2, Part::Link) {
                    Some(vec![away(120.0, from(on))])
                } else {
                    None
                }
            }
            None => None,
        }
    }

    /// A row at the end of a drawing is turned about the atom it hangs on until it lies level,
    /// or upright where it cannot, if that atom keeps an open angle and nothing is in the way.
    pub fn level(&self, doc: &mut Doc, comp: &[usize]) {
        let mut done: HashSet<usize> = HashSet::new();
        for &first in comp.iter().filter(|&&i| self.is(i, Part::Centre)) {
            if done.contains(&first) {
                continue;
            }
            // The row, and what hangs on it.
            let mut row = vec![first];
            let mut k = 0;
            while k < row.len() {
                for n in doc.neighbors(row[k]) {
                    if self.part.contains_key(&n) && !row.contains(&n) {
                        row.push(n);
                    }
                }
                k += 1;
            }
            done.extend(&row);
            // The atom it hangs on, and all that lies on its side of that atom: no ring.
            let feet: Vec<(usize, usize)> = row.iter().flat_map(|&c| doc.neighbors(c).into_iter().map(move |n| (n, c))).filter(|x| !row.contains(&x.0) && doc.degree(x.0) == 2 && !self.ringed.contains(&x.0) && doc.atoms[x.0].el != crate::elements::C && self.places(doc, x.1)[..2].contains(&x.0)).collect();
            let beyond = |foot: usize, c: usize| {
                let mut seen = vec![foot, c];
                let mut k = 1;
                while k < seen.len() {
                    for n in doc.neighbors(seen[k]) {
                        if !seen.contains(&n) {
                            seen.push(n);
                        }
                    }
                    k += 1;
                }
                seen.remove(0);
                seen
            };
            let Some((foot, c, moved)) = feet.into_iter().map(|(f, c)| (f, c, beyond(f, c))).filter(|x| !x.2.iter().any(|a| self.ringed.contains(a))).min_by_key(|x| x.2.len()) else { continue };
            let Some(back) = doc.neighbors(foot).into_iter().find(|&n| n != c) else { continue };
            let at = doc.atoms[foot].pos;
            let (d, b) = ((doc.atoms[c].pos - at).normalized(), (doc.atoms[back].pos - at).normalized());
            let ways = [vec2(d.x.signum(), 0.0), vec2(0.0, d.y.signum())];
            // (On the same side of the bond before it, which may be a double bond.)
            let side = |v: Vec2| b.x * v.y - b.y * v.x > 0.0;
            let Some(way) = ways.into_iter().find(|w| w.dot(b) < 0.0 && w.dot(b) > -0.985 && w.dot(d) > 0.7 && side(*w) == side(d)) else { continue };
            let turn = (d.x * way.y - d.y * way.x).atan2(d.dot(way));
            if turn.abs() < 0.01 {
                continue;
            }
            let to: Vec<Pos2> = moved.iter().map(|&i| at + rot(doc.atoms[i].pos - at, turn)).collect();
            let free = to.iter().all(|p| comp.iter().all(|x| *x == foot || moved.contains(x) || (doc.atoms[*x].pos - *p).length() > BOND_LEN * 0.95));
            if free {
                moved.into_iter().zip(to).for_each(|(i, p)| doc.atoms[i].pos = p);
            }
        }
    }
}

/// The cosine of the angle between two bonds of an atom, as they are drawn.
fn opening(doc: &Doc, c: usize, i: usize, j: usize) -> f32 {
    let at = |n: usize| (doc.atoms[n].pos - doc.atoms[c].pos).normalized();
    at(i).dot(at(j))
}

/// How far two boxes of letters lie in each other, with a little room about them.
fn in_each_other(a: &[Rect], b: &[Rect]) -> f32 {
    a.iter()
        .flat_map(|r| b.iter().map(move |s| r.expand(0.8).intersect(s.expand(0.8))))
        .filter(|r| r.width() > 0.0 && r.height() > 0.0)
        .map(|r| r.area())
        .sum()
}

/// How much of a line runs through a box.
fn through(r: Rect, p: Pos2, q: Pos2) -> f32 {
    let d = q - p;
    let (mut t0, mut t1) = (0.0f32, 1.0f32);
    for (o, v, lo, hi) in [(p.x, d.x, r.min.x, r.max.x), (p.y, d.y, r.min.y, r.max.y)] {
        if v.abs() < 1e-4 {
            if o < lo || o > hi {
                return 0.0;
            }
        } else {
            let (a, b) = ((lo - o) / v, (hi - o) / v);
            t0 = t0.max(a.min(b));
            t1 = t1.min(a.max(b));
        }
    }
    (t1 - t0).max(0.0) * d.length()
}

/// Whether letters, atoms or lines of a drawing lie on each other.
pub fn crowded(doc: &Doc) -> bool {
    crowding(doc) > 4.0
}

/// Take the drawing `other` of the same structure if it has clearly more room.
pub fn roomier(doc: &mut Doc, other: Doc) -> bool {
    let more = crowding(&other) < crowding(doc) * 0.8;
    if more {
        *doc = other;
    }
    more
}

/// How crowded a drawing is: atoms on each other, letters on letters, and lines through letters.
fn crowding(doc: &Doc) -> f32 {
    let mut d = doc.clone();
    if let Some(p) = crate::styles::find("ACS Document 1996") {
        d.style = crate::styles::to_style(p, false);
    }
    let known = std::cell::OnceCell::new();
    let boxes: Vec<Vec<Rect>> = (0..d.atoms.len()).map(|i| if d.atoms[i].monomer.is_none() && crate::render::shows_label(&d, i) { crate::render::letter_boxes(&d, i, &known) } else { Vec::new() }).collect();
    let mut sum = 0.0;
    for i in 0..boxes.len() {
        for j in 0..i {
            let far = (d.atoms[i].pos - d.atoms[j].pos).length() / BOND_LEN;
            sum += if far < 0.5 { 300.0 } else { 0.0 } + if far < 2.5 { in_each_other(&boxes[i], &boxes[j]) } else { 0.0 };
        }
    }
    for b in &d.bonds {
        let (p, q) = (d.atoms[b.a].pos, d.atoms[b.b].pos);
        sum += (0..boxes.len()).filter(|&x| x != b.a && x != b.b).map(|x| boxes[x].iter().map(|r| through(*r, p, q)).sum::<f32>() * 4.0).sum::<f32>();
    }
    sum
}

/// End atoms of an atom with four bonds whose letters fall on other letters take other places
/// about it (IUPAC 2008, GR-4.3): the group is turned about its bond, neighbours change
/// places, or a lone end atom goes between two others. Measured with the letters of the ACS
/// style, which are large for its bonds.
pub fn settle(doc: &mut Doc, comp: &[usize], rings: &[Vec<usize>], adj: &[Vec<(usize, usize)>]) {
    if comp.len() < 5 {
        return;
    }
    let mut shown = vec![false; doc.atoms.len()];
    comp.iter().for_each(|&i| shown[i] = doc.atoms[i].monomer.is_none() && crate::render::shows_label(doc, i));
    let ringed = |i: usize| rings.iter().any(|r| r.contains(&i));
    let ends = |u: usize| -> Vec<usize> { adj[u].iter().map(|x| x.0).filter(|&n| adj[n].len() == 1).collect() };
    let centres: Vec<usize> = comp.iter().copied().filter(|&u| adj[u].len() == 4 && ends(u).iter().any(|&e| shown[e]) && ends(u).len() < 4 && !ringed(u)).collect();
    if centres.is_empty() {
        return;
    }
    // A first look without letters: how far a symbol reaches to its sides.
    let reach = |i: usize| if doc.atoms[i].label.is_some() || doc.atoms[i].charge != 0 || doc.implicit_h(i) > 0 { 0.8 } else { 0.32 };
    let written: Vec<(usize, f32)> = comp.iter().copied().filter(|&i| shown[i]).map(|i| (i, reach(i))).collect();
    let close = |e: usize, r: f32| {
        written.iter().any(|&(x, s)| {
            let d = doc.atoms[x].pos - doc.atoms[e].pos;
            x != e && d.y.abs() < 0.6 * BOND_LEN && d.x.abs() < (r + s) * BOND_LEN
        })
    };
    if !centres.iter().any(|&u| ends(u).into_iter().filter(|&e| shown[e]).any(|e| close(e, reach(e)))) {
        return;
    }
    let mut d = doc.clone();
    if let Some(p) = crate::styles::find("ACS Document 1996") {
        d.style = crate::styles::to_style(p, false);
    }
    let known = std::cell::OnceCell::from(rings.to_vec());
    let write = |d: &Doc, i: usize| if shown[i] { crate::render::letter_boxes(d, i, &known) } else { Vec::new() };
    let mut boxes: Vec<Vec<Rect>> = (0..d.atoms.len()).map(|i| if comp.contains(&i) { write(&d, i) } else { Vec::new() }).collect();
    let bonds: Vec<(usize, usize)> = d.bonds.iter().map(|b| (b.a, b.b)).filter(|b| comp.contains(&b.0)).collect();
    let letters = |boxes: &[Vec<Rect>], own: &[usize]| -> f32 {
        own.iter().enumerate().map(|(k, &i)| comp.iter().filter(|x| **x != i && !own[..k].contains(x)).map(|&x| in_each_other(&boxes[i], &boxes[x])).sum::<f32>()).sum()
    };
    // What the end atoms `own` meet: letters and lines, and how near they come to other atoms.
    let cost = |d: &Doc, boxes: &[Vec<Rect>], own: &[usize]| -> (f32, f32) {
        let mut met = letters(boxes, own);
        let mut near = 0.0;
        for &(a, b) in &bonds {
            let (p, q) = (d.atoms[a].pos, d.atoms[b].pos);
            let meets = |x: usize| if x == a || x == b { 0.0 } else { boxes[x].iter().map(|r| through(r.expand(0.5), p, q)).sum::<f32>() * 4.0 };
            // (A bond that has moved meets any letter, the others only those that have.)
            let moved = own.contains(&a) || own.contains(&b);
            met += if moved { comp } else { own }.iter().map(|&x| meets(x)).sum::<f32>();
        }
        for (k, &i) in own.iter().enumerate() {
            for &x in comp.iter().filter(|x| **x != i && !own[..k].contains(x) && !adj[i].iter().any(|n| n.0 == **x)) {
                let far = (d.atoms[i].pos - d.atoms[x].pos).length() / BOND_LEN;
                near += (0.7 - far).max(0.0) * 900.0 + (1.35 - far).max(0.0) * 4.0;
            }
        }
        (met, near)
    };
    let mut turned: HashSet<usize> = HashSet::new();
    for _ in 0..4 {
        let mut changed = false;
        for &u in &centres {
            let e = ends(u);
            if letters(&boxes, &e) < 4.0 {
                continue;
            }
            let mut own = e.clone();
            own.push(u);
            let now = cost(&d, &boxes, &own);
            let was: Vec<Pos2> = own.iter().map(|&i| d.atoms[i].pos).collect();
            let mut best: Option<(f32, Vec<Pos2>)> = None;
            for (extra, places) in choices(&d, u, &e, &adj, &ringed) {
                own.iter().zip(&places).for_each(|(&i, p)| d.atoms[i].pos = *p);
                own.iter().for_each(|&i| boxes[i] = write(&d, i));
                let (met, near) = cost(&d, &boxes, &own);
                let c = met + near + extra;
                if met <= now.0 && best.as_ref().is_none_or(|x| c < x.0 - 0.01) {
                    best = Some((c, places));
                }
            }
            let to = match best {
                Some((c, places)) if c < now.0 + now.1 - 2.0 => {
                    changed = true;
                    turned.insert(u);
                    places
                }
                _ => was,
            };
            own.iter().zip(&to).for_each(|(&i, p)| d.atoms[i].pos = *p);
            own.iter().for_each(|&i| boxes[i] = write(&d, i));
        }
        if !changed {
            break;
        }
    }
    // Two like groups on one atom, one of which was moved, are drawn as each other's mirror
    // images where both have room, and so are two phosphonic groups.
    let twin = |u: usize| turned.contains(&u) || matches!(doc.atoms[u].el, 15 | 33 | 51);
    let kind = |i: usize, u: usize| {
        let a = &doc.atoms[i];
        (a.el, a.label.clone(), a.charge, a.isotope, doc.implicit_h(i), doc.find_bond(u, i).map(|b| doc.bonds[b].order))
    };
    for &u in &centres {
        for &(f, _) in &adj[u] {
            for v in adj[f].iter().map(|x| x.0).filter(|v| *v != u && centres.contains(v) && adj[*v].len() == adj[u].len() && (twin(u) || twin(*v))) {
                let o = d.atoms[f].pos;
                let (a, b) = ((d.atoms[u].pos - o).normalized(), (d.atoms[v].pos - o).normalized());
                let m = if (a + b).length() > 0.2 { (a + b).normalized() } else { rot(a, std::f32::consts::FRAC_PI_2) };
                let image = |p: Pos2| o + m * (2.0 * (p - o).dot(m)) - (p - o);
                let (eu, ev) = (ends(u), ends(v));
                let mut pairs: Vec<(usize, Pos2)> = Vec::new();
                for &i in &eu {
                    let other = ev.iter().copied().find(|&j| kind(i, u) == kind(j, v) && !pairs.iter().any(|x| x.0 == j));
                    if let Some(j) = other {
                        pairs.push((j, image(d.atoms[i].pos)));
                    }
                }
                let meets = |i: usize| adj[v].iter().any(|x| (d.atoms[x.0].pos - image(d.atoms[i].pos)).length() < 0.1 * BOND_LEN);
                let same = pairs.len() == eu.len() && eu.len() == ev.len() && adj[u].iter().filter(|x| x.0 != f && !eu.contains(&x.0)).all(|x| meets(x.0));
                if !same || (image(d.atoms[u].pos) - d.atoms[v].pos).length() > 0.1 * BOND_LEN || pairs.iter().all(|(j, p)| (d.atoms[*j].pos - *p).length() < 0.1 * BOND_LEN) {
                    continue;
                }
                let now = cost(&d, &boxes, &ev);
                let was: Vec<Pos2> = pairs.iter().map(|x| d.atoms[x.0].pos).collect();
                pairs.iter().for_each(|&(j, p)| d.atoms[j].pos = p);
                ev.iter().for_each(|&j| boxes[j] = write(&d, j));
                let then = cost(&d, &boxes, &ev);
                if then.0 > now.0 + 0.5 || then.0 + then.1 > now.0 + now.1 + 6.0 {
                    pairs.iter().zip(was).for_each(|(x, p)| d.atoms[x.0].pos = p);
                    ev.iter().for_each(|&j| boxes[j] = write(&d, j));
                }
            }
        }
    }
    comp.iter().for_each(|&i| doc.atoms[i].pos = d.atoms[i].pos);
}

/// Where the end atoms `e` of `u` can stand, each with the place of `u` at the end, and how
/// little it is liked beside the usual one.
fn choices(d: &Doc, u: usize, e: &[usize], adj: &[Vec<(usize, usize)>], ringed: &dyn Fn(usize) -> bool) -> Vec<(f32, Vec<Pos2>)> {
    let at = d.atoms[u].pos;
    let far: Vec<usize> = adj[u].iter().map(|x| x.0).filter(|n| !e.contains(n)).collect();
    let dir = |n: usize, at: Pos2| (d.atoms[n].pos - at).normalized();
    let mut out = Vec::new();
    match far[..] {
        [f] => {
            let double = |i: usize| d.find_bond(u, i).is_some_and(|b| d.bonds[b].order == 2);
            let mut seats = vec![(0.0, at)];
            // The whole group on the other side of the chain it hangs on. (Not across a double
            // bond, which would become E where it was Z.)
            if let [x, y] = adj[f][..]
                && d.bonds[x.1].order == 1
                && d.bonds[y.1].order == 1
            {
                let w = if x.0 == u { y.0 } else { x.0 };
                let (o, v) = (d.atoms[f].pos, at - d.atoms[f].pos);
                let line = dir(w, o);
                let over = line * (2.0 * v.dot(line)) - v;
                if !ringed(f) && (over - v).length() > 1.0 {
                    seats.push((6.0, o + over));
                }
            }
            for (more, seat) in seats {
                let a = dir(f, seat);
                for (less, slots) in [(0.0, [120.0f32, -90.0, -150.0]), (0.0, [-120.0, 90.0, 150.0]), (3.0, [180.0, 120.0, -120.0]), (5.0, [180.0, 90.0, -90.0])] {
                    for (i, j, k) in [(0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)] {
                        // (The double bond goes the chain's way on, or upwards.)
                        let first = if less < 1.0 && !double(e[i]) && e.iter().any(|&x| double(x)) { 1.0 } else { 0.0 };
                        let mut p = vec![Pos2::ZERO; 3];
                        for (n, s) in [i, j, k].into_iter().zip(slots) {
                            p[n] = seat + rot(a, s.to_radians()) * BOND_LEN;
                        }
                        let up = e.iter().zip(&p).filter(|x| double(*x.0)).map(|x| (x.1.y - seat.y) / BOND_LEN).sum::<f32>();
                        p.push(seat);
                        out.push((more + less + first + 0.5 * up, p));
                    }
                }
            }
        }
        [f, g] => {
            let sum = dir(f, at) + dir(g, at);
            let ways = if sum.length() < 0.2 {
                let v = rot(dir(f, at), std::f32::consts::FRAC_PI_2);
                [v, -v]
            } else {
                let v = -sum.normalized();
                [rot(v, 30f32.to_radians()), rot(v, -30f32.to_radians())]
            };
            for (k, l) in [(0, 1), (1, 0)] {
                out.push((0.0, vec![at + ways[k] * BOND_LEN, at + ways[l] * BOND_LEN, at]));
            }
        }
        [_, _, _] => {
            let mut turns: Vec<f32> = far.iter().map(|&n| dir(n, at)).map(|v| v.y.atan2(v.x)).collect();
            turns.sort_by(f32::total_cmp);
            for k in 0..3 {
                let (a, b) = (turns[k], if k < 2 { turns[k + 1] } else { turns[0] + std::f32::consts::TAU });
                let m = (a + b) / 2.0;
                out.push((if b - a < 1.5 { 20.0 } else { 0.0 }, vec![at + vec2(m.cos(), m.sin()) * BOND_LEN, at]));
            }
        }
        _ => {}
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn drawn(smi: &str) -> Doc {
        let mut d = crate::formats::parse_smiles(smi).unwrap();
        d.style = crate::styles::to_style(crate::styles::find("ACS Document 1996").unwrap(), false);
        d
    }

    fn dir(d: &Doc, a: usize, b: usize) -> Vec2 {
        (d.atoms[b].pos - d.atoms[a].pos).normalized()
    }

    /// The chain of a di- or triphosphate is straight and level, with the double bonds above it.
    #[test]
    fn rows_of_acid_centres_are_straight() {
        // The structure, and the centres of its row in their order.
        for (smi, row) in [
            ("OP(=O)(O)OP(=O)(O)O", &[1, 5][..]),
            ("OP(=O)(O)OP(=O)(O)OP(=O)(O)O", &[1, 5, 9]),
            ("CCCCOP(=O)(O)OP(=O)(O)O", &[5, 9]),
            ("CCOP(=O)(OCC)OP(=O)(OCC)OCC", &[3, 9]),
            ("OC1CCCCC1OP(=O)(O)OP(=O)(O)O", &[8, 12]),
            ("OP(=O)(O)OS(=O)(=O)O", &[1, 5]),
            ("OP(=O)(O)NP(=O)(O)O", &[1, 5]),
            ("O[As](=O)(O)O[As](=O)(O)O", &[1, 5]),
        ] {
            let d = drawn(smi);
            for p in row.windows(2) {
                let link = d.neighbors(p[0]).into_iter().find(|n| d.find_bond(*n, p[1]).is_some()).unwrap();
                let (a, b) = (dir(&d, p[0], link), dir(&d, link, p[1]));
                assert!(a.dot(b) > 0.999 && a.y.abs() < 0.02, "{smi}: {a:?} {b:?}");
            }
            for &c in row {
                let up = d.neighbors(c).into_iter().any(|n| d.bonds[d.find_bond(c, n).unwrap()].order == 2 && dir(&d, c, n).y < -0.99);
                assert!(up, "{smi}: no double bond above");
            }
            // Clean Up keeps it straight, and leaves a chain that is drawn as a zigzag its angles.
            let all: Vec<usize> = (0..d.atoms.len()).collect();
            let mut clean = d.clone();
            crate::chem::clean(&mut clean, &all);
            for p in row.windows(2) {
                let link = d.neighbors(p[0]).into_iter().find(|n| d.find_bond(*n, p[1]).is_some()).unwrap();
                assert!(opening(&clean, link, p[0], p[1]) < -0.99, "{smi} is bent by Clean Up");
            }
        }
        let mut bent = drawn("OP(=O)(O)OP(=O)(O)O");
        let at = bent.atoms[4].pos;
        for i in 5..9 {
            bent.atoms[i].pos = at + rot(bent.atoms[i].pos - at, -1.0);
        }
        crate::chem::clean(&mut bent, &(0..9).collect::<Vec<_>>());
        assert!(opening(&bent, 4, 1, 5) > -0.8, "a zigzag chain is made straight by Clean Up");
        // Siloxanes and the anhydrides of sulfonic acids keep the zigzag of their chain.
        for (smi, a, link, b) in [("C[Si](C)(C)O[Si](C)(C)C", 1, 4, 5), ("CS(=O)(=O)OS(C)(=O)=O", 1, 4, 5)] {
            let d = drawn(smi);
            assert!(dir(&d, a, link).dot(dir(&d, link, b)) < 0.9, "{smi} is straight");
        }
    }

    /// Clean Up changes the drawing and not the compound: an E double bond in a large ring or in a
    /// crowded place stays E, and the ring gets even bonds all the same.
    #[test]
    fn clean_up_keeps_the_compound() {
        for (smi, even) in [
            ("O=C1CCCC/C=C/CCCCO1", true),
            ("C1CCCCCC/C=C/CCCCC1", true),
            ("O=C1/C=C/CCCC(O)CC(=O)NCCO1", true),
            ("CC1=C/CC/C(C)=C/CC/C(C)=C/CC1", true),
            ("C1CCC/C=C/CC1", false),
            ("C/C=C/C(O)(P(=O)(OCC)OCC)P(=O)(OCC)OCC", true),
            ("C/C=C\\C(O)(P(=O)(OCC)OCC)P(=O)(OCC)OCC", false),
            ("C/C=N/C(O)(P(=O)(OCC)OCC)P(=O)(OCC)OCC", true),
        ] {
            let mut d = drawn(smi);
            let before = crate::formats::write_smiles_stereo(&d);
            let all: Vec<usize> = (0..d.atoms.len()).collect();
            crate::chem::clean(&mut d, &all);
            assert_eq!(crate::formats::write_smiles_stereo(&d), before, "{smi}");
            for b in d.bonds.iter().filter(|_| even) {
                let l = (d.atoms[b.a].pos - d.atoms[b.b].pos).length() / BOND_LEN;
                assert!((0.85..1.15).contains(&l), "{smi}: a bond of {l}");
            }
        }
    }

    /// A chain drawn in one line says nothing of its double bond. Clean Up makes a zigzag of it,
    /// although the double bond has a configuration then; and a wavy bond keeps its meaning.
    #[test]
    fn clean_up_shapes_a_chain_drawn_in_one_line() {
        let mut d = drawn("CCC=CCC");
        for (i, a) in d.atoms.iter_mut().enumerate() {
            a.pos = Pos2::new(i as f32 * BOND_LEN, 0.0);
        }
        d.bonds.iter_mut().for_each(|b| b.stereo = crate::doc::Stereo::None);
        let letter = |d: &Doc| crate::cip::descriptors(d).bonds.values().copied().collect::<Vec<_>>();
        assert_eq!(letter(&d), [crate::cip::UNDEFINED]);
        let all: Vec<usize> = (0..d.atoms.len()).collect();
        crate::chem::clean(&mut d, &all);
        let bent = (1..d.atoms.len() - 1).all(|i| {
            let (p, q) = (d.atoms[i - 1].pos - d.atoms[i].pos, d.atoms[i + 1].pos - d.atoms[i].pos);
            (p.x * q.y - p.y * q.x).abs() > 0.7 * BOND_LEN * BOND_LEN
        });
        // (In one line the double bond said nothing of its configuration, and it still does not.)
        let wavy = d.bonds.iter().any(|b| b.stereo == crate::doc::Stereo::Wavy);
        assert!(bent && wavy && letter(&d) == [crate::cip::UNDEFINED], "{:?} {:?}", letter(&d), d.atoms.iter().map(|a| a.pos).collect::<Vec<_>>());
        let mut d = drawn("CCC=CCC");
        assert_eq!(letter(&d), [crate::cip::UNDEFINED]);
        crate::chem::clean(&mut d, &all);
        assert_eq!(letter(&d), [crate::cip::UNDEFINED]);
    }

    /// A group that takes another place stays on its side of a double bond: Z does not become E.
    #[test]
    fn double_bonds_keep_their_configuration() {
        let groups = ["P(=O)(O)O", "P(=O)(OCC)OCC", "P(=S)(O)OC", "[As](=O)(O)O", "S(=O)(=O)O", "C(F)(F)F", "[Si](O)(O)O", "P(=O)(O)OP(=O)(O)O", "NP(=O)(O)OP(=O)(O)O", "C(C)(P(=O)(O)O)P(=O)(O)O"];
        for left in ["C", "OP(=O)(O)", "OC(=O)", "FC(F)(F)", "Cl"] {
            for right in groups {
                for (middle, second) in [("C=C", 1), ("C(C)=C", 2), ("C=N", 1), ("C=C(C)", 1)] {
                    for (mark, cis) in [("/", false), ("\\", true)] {
                        let smi = format!("{left}/{middle}{mark}{right}");
                        let d = drawn(&smi);
                        // (The double bond in question is the first between chain atoms.)
                        let k = (0..d.bonds.len()).find(|&k| d.bonds[k].order == 2 && [d.bonds[k].a, d.bonds[k].b].iter().all(|&i| d.degree(i) > 1 && matches!(d.atoms[i].el, 6 | 7))).unwrap();
                        let (a, b) = (d.bonds[k].a, d.bonds[k].b);
                        assert_eq!(b - a, second);
                        let (x, y) = (d.neighbors(a).into_iter().filter(|&n| n < a).max().unwrap(), b + if middle.ends_with("(C)") { 2 } else { 1 });
                        let axis = d.atoms[b].pos - d.atoms[a].pos;
                        let side = |p: Pos2, q: Pos2| axis.x * (p - q).y - axis.y * (p - q).x > 0.0;
                        assert_eq!(side(d.atoms[x].pos, d.atoms[a].pos) == side(d.atoms[y].pos, d.atoms[b].pos), cis, "{smi}");
                    }
                }
            }
        }
    }

    /// No letter lies on a letter of another atom (IUPAC 2008, GR-4.3).
    #[test]
    fn letters_of_end_atoms_do_not_overlap() {
        for smi in [
            "OP(=O)(O)OP(=O)(O)OP(=O)(O)O",
            "OP(=O)(O)CP(=O)(O)O",
            "CCC(O)(P(=O)(O)O)P(=O)(O)O",
            "CCC(O)(P(=O)(OCC)OCC)P(=O)(OCC)OCC",
            "NCCC(O)(P(=O)(O)O)P(=O)(O)O",
            "CCN(P(=O)(O)O)P(=O)(O)O",
            "OP(=O)(O)CN(CP(=O)(O)O)CP(=O)(O)O",
            "OP(=O)(O)CS(=O)(=O)O",
            "CC(O)(C(F)(F)F)CC(=O)OC",
            "OP(=O)(O)c1ccccc1P(=O)(O)O",
            "[Na+].[Na+].OP(=O)([O-])CCCP(=O)(O)[O-]",
            "Nc1ncnc2c1ncn2C1OC(COP(=O)(O)OP(=O)(O)O)C(O)C1O",
        ] {
            let d = drawn(smi);
            let rings = std::cell::OnceCell::from(crate::chem::sssr(&d));
            let boxes: Vec<Vec<Rect>> = (0..d.atoms.len()).map(|i| if crate::render::shows_label(&d, i) { crate::render::letter_boxes(&d, i, &rings).into_iter().map(|r| r.shrink(1.0)).collect() } else { Vec::new() }).collect();
            for i in 0..boxes.len() {
                for j in 0..i {
                    assert!(in_each_other(&boxes[i], &boxes[j]) == 0.0, "{smi}: letters of the atoms {j} and {i}");
                }
            }
        }
    }
}
