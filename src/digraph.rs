//! The sequence rules of P-92 in full, for the stereogenic units that atomic numbers alone do
//! not settle: a hierarchical digraph (P-92.1.4) in which every other unit of the compound has
//! an auxiliary descriptor, worked out from the outside in, and then the rules in order —
//!
//! * 1a higher atomic number, 1b nearer duplicate atom, 2 higher mass number;
//! * 3 Z before E before no configuration;
//! * 4a chiral before pseudoasymmetric before no unit, 4b like pairs before unlike ones,
//!   4c r before s;
//! * 5 R before S, M before P, seqCis before seqTrans.
//!
//! A unit whose order needs rule 5 once has a descriptor that a mirror leaves as it is: r, s, m,
//! p (P-92.6); for a double bond it is the other way round, seqCis and seqTrans. Where two equal
//! pairs are left at a spiro atom, one of the senior pair is taken as the first and what is
//! nearest to it goes before the other (P-93.5.3.2).

use crate::doc::Doc;
use std::cmp::Ordering;
use std::collections::{HashMap, HashSet};
use std::rc::Rc;

/// A ligand that is no atom of the drawing: a hydrogen that is not drawn, a lone pair.
pub const HYDROGEN: usize = usize::MAX;
pub const LONE_PAIR: usize = usize::MAX - 1;

/// The descriptors of a double bond whose two forms are mirror images: "seqCis", "seqTrans".
pub const SEQ_CIS: char = 'C';
pub const SEQ_TRANS: char = 'T';

/// A stereogenic unit as it is drawn.
#[derive(Clone, Debug)]
pub enum Shape {
    /// An atom with four ligands. Looked at with the last one away from the viewer, the first
    /// three run clockwise, or not.
    Centre { at: usize, ligands: [usize; 4], clockwise: bool },
    /// A double bond, or a run of an odd number of them: its atoms from end to end, the ligands
    /// of each end, and whether the first ligand of one end is on the side of the first of the other.
    Plane { run: Vec<usize>, near: Vec<usize>, far: Vec<usize>, same: bool },
    /// An axis (an allene's, a biaryl's): the same, and whether the turn from the first ligand of
    /// the near end to the first of the far end is clockwise.
    Axis { run: Vec<usize>, near: Vec<usize>, far: Vec<usize>, clockwise: bool },
}

/// The compound as the digraphs need it.
pub struct Skeleton {
    pub z: Vec<u8>,
    /// Neighbours with bond orders; a bond to a sulfur or phosphorus atom beyond its usual number
    /// counts as single (P-93.2.4).
    pub adj: Vec<Vec<(usize, u8)>>,
    pub h: Vec<u8>,
    /// Rule 2: ranks by mass number, and that of a hydrogen that is not drawn.
    pub mass: Vec<u16>,
    pub h_mass: u16,
    /// Six times the atomic number a duplicate atom on this atom of a mancude ring has
    /// (P-92.1.4.4), 0 elsewhere.
    pub mean: Vec<u16>,
    /// The atoms drawn with the charge of such a ring: each has a duplicate atom as the others
    /// have, though no double bond is drawn on it.
    pub charged: Vec<bool>,
}

const NONE: u32 = u32::MAX;
/// Beyond this a digraph is given up and the unit left without a descriptor.
const MOST_NODES: usize = 60_000;

#[derive(Clone)]
struct Node {
    atom: usize,
    /// Six times the atomic number.
    z: u16,
    mass: u16,
    dup: bool,
    /// For a duplicate that closes a ring: one more than the sphere of the atom it stands for.
    closes: u16,
    parent: u32,
    kids: (u32, u32),
    open: bool,
    depth: u16,
    /// Auxiliary descriptors: of the atom, and of the bond between it and its parent.
    own: char,
    edge: char,
}

const PLAIN: char = ' ';

/// The rules by number, in the order they are applied.
const R1A: u8 = 0;
const R1B: u8 = 1;
const R2: u8 = 2;
const R3: u8 = 3;
const R4A: u8 = 4;
const R4B: u8 = 5;
const R4C: u8 = 6;
const R5: u8 = 7;
/// Nearness to the reference ligand (P-93.5.3.2).
const NEAR: u8 = 8;
/// Rule 4b with R, or with S, as the reference descriptor.
const LIKE_R: u8 = 9;
const LIKE_S: u8 = 10;

fn right(c: char) -> bool {
    matches!(c, 'R' | 'M' | SEQ_CIS)
}
fn left(c: char) -> bool {
    matches!(c, 'S' | 'P' | SEQ_TRANS)
}

type Ranked = Rc<Vec<(u32, u32)>>;

struct Digraph<'a> {
    s: &'a Skeleton,
    nodes: Vec<Node>,
    /// The neighbours of a node seen from another, in order, with their group numbers: those
    /// that depend on the constitution alone, and those that depend on auxiliary descriptors.
    fixed: HashMap<(u32, u32, u8), Ranked>,
    moving: HashMap<(u32, u32, u8), Ranked>,
    reference: usize,
    full: bool,
}

impl<'a> Digraph<'a> {
    fn new(s: &'a Skeleton, root: usize) -> Digraph<'a> {
        let node = Node { atom: root, z: 6 * s.z[root] as u16, mass: s.mass[root], dup: false, closes: 0, parent: NONE, kids: (0, 0), open: false, depth: 0, own: PLAIN, edge: PLAIN };
        Digraph { s, nodes: vec![node], fixed: HashMap::new(), moving: HashMap::new(), reference: usize::MAX, full: false }
    }

    fn open(&mut self, n: u32) {
        let nd = self.nodes[n as usize].clone();
        if nd.open {
            return;
        }
        self.nodes[n as usize].open = true;
        if nd.dup || nd.atom >= LONE_PAIR {
            return;
        }
        if self.nodes.len() > MOST_NODES {
            self.full = true;
            return;
        }
        let a = nd.atom;
        let from = self.nodes.len() as u32;
        let up = if nd.parent == NONE { usize::MAX } else { self.nodes[nd.parent as usize].atom };
        let blank = Node { atom: 0, z: 0, mass: 0, dup: true, closes: 0, parent: n, kids: (0, 0), open: false, depth: nd.depth + 1, own: PLAIN, edge: PLAIN };
        let s = self.s;
        for &(b, order) in &s.adj[a] {
            let twin = |nodes: &mut Vec<Node>| {
                for _ in 1..order {
                    // (Nor does its mass number say where the double bonds of a ring are drawn: two
                    // pyridin-2-yl groups are the same.)
                    let (z, mass) = if s.mean[a] != 0 && s.mean[b] != 0 { (s.mean[a], 0) } else { (6 * s.z[b] as u16, crate::cip::mass_rank(s.z[b], 0)) };
                    nodes.push(Node { atom: b, z, mass, ..blank.clone() });
                }
            };
            if b == up {
                twin(&mut self.nodes);
                continue;
            }
            // An atom of the path already: a duplicate closes the ring.
            let (mut p, mut seen) = (nd.parent, None);
            while p != NONE {
                let x = &self.nodes[p as usize];
                if x.atom == b {
                    seen = Some(x.depth + 1);
                    break;
                }
                p = x.parent;
            }
            let real = Node { atom: b, z: 6 * s.z[b] as u16, mass: s.mass[b], dup: seen.is_some(), closes: seen.unwrap_or(0), ..blank.clone() };
            self.nodes.push(real);
            twin(&mut self.nodes);
        }
        for _ in 0..s.h[a] {
            self.nodes.push(Node { atom: HYDROGEN, z: 6, mass: s.h_mass, dup: false, ..blank.clone() });
        }
        if s.charged[a] {
            self.nodes.push(Node { atom: a, z: s.mean[a], mass: s.mass[a], ..blank.clone() });
        }
        self.nodes[n as usize].kids = (from, self.nodes.len() as u32);
    }

    /// The neighbours of `n` in the tree, but not `from`.
    fn around(&mut self, n: u32, from: u32) -> Vec<u32> {
        self.open(n);
        let nd = &self.nodes[n as usize];
        let mut out: Vec<u32> = (nd.kids.0..nd.kids.1).filter(|&k| k != from).collect();
        if nd.parent != NONE && nd.parent != from {
            out.push(nd.parent);
        }
        out
    }

    fn edge_label(&self, n: u32, from: u32) -> char {
        if self.nodes[n as usize].parent == from { self.nodes[n as usize].edge } else { self.nodes[from as usize].edge }
    }

    /// What a rule sees of node `n`, reached from `from`: the higher goes first.
    fn worth(&self, rule: u8, n: u32, from: u32) -> i32 {
        let x = &self.nodes[n as usize];
        let e = self.edge_label(n, from);
        // (A descriptor of the atom goes before one of the bond that leads to it.)
        let two = |f: &dyn Fn(char) -> i32| 4 * f(x.own) + f(e);
        match rule {
            R1A => x.z as i32,
            R1B => if x.closes > 0 { 4096 - x.closes as i32 } else { 0 },
            R2 => x.mass as i32,
            R3 => match e {
                'Z' => 2,
                'E' => 1,
                _ => 0,
            },
            R4A => two(&|c| if right(c) || left(c) { 2 } else { i32::from(c != PLAIN) }),
            R4C => two(&|c| match c {
                'r' | 'm' => 2,
                's' | 'p' => 1,
                _ => 0,
            }),
            R5 | LIKE_R => two(&|c| if right(c) { 2 } else { i32::from(left(c)) }),
            LIKE_S => two(&|c| if left(c) { 2 } else { i32::from(right(c)) }),
            NEAR => i32::from(x.atom == self.reference),
            _ => 0,
        }
    }

    /// The neighbours of `n` seen from `from`, by every rule up to this one.
    fn ranked(&mut self, n: u32, from: u32, rule: u8) -> Ranked {
        let key = (n, from, rule);
        let kept = if rule <= R2 { self.fixed.get(&key) } else { self.moving.get(&key) };
        if let Some(v) = kept {
            return v.clone();
        }
        let out: Ranked = if rule == R1A {
            let v: Vec<u32> = self.around(n, from);
            Rc::new(self.split(v.into_iter().map(|k| (k, 0)).collect(), n, rule))
        } else {
            // (Rule 4b compares the ligands of the unit itself, not what stands further out.)
            let before = match rule {
                R4C => R4A,
                LIKE_R | LIKE_S => R4A,
                r => r - 1,
            };
            let v = self.ranked(n, from, before);
            if v.last().is_none_or(|x| x.1 as usize + 1 == v.len()) { v } else { Rc::new(self.split(v.to_vec(), n, rule)) }
        };
        if rule <= R2 {
            self.fixed.insert(key, out.clone());
        } else {
            self.moving.insert(key, out.clone());
        }
        out
    }

    /// Groups of equals parted further by one rule.
    fn split(&mut self, v: Vec<(u32, u32)>, n: u32, rule: u8) -> Vec<(u32, u32)> {
        let mut out: Vec<(u32, u32)> = Vec::with_capacity(v.len());
        let (mut i, mut next) = (0, 0);
        while i < v.len() {
            let mut j = i;
            while j < v.len() && v[j].1 == v[i].1 {
                j += 1;
            }
            // Insertion, the higher first; equals side by side.
            let mut row: Vec<(u32, bool)> = Vec::new();
            for &(k, _) in &v[i..j] {
                let mut at = row.len();
                let mut equal = false;
                for (p, &(o, _)) in row.iter().enumerate() {
                    match self.compare(rule, k, n, rule, o, n) {
                        Ordering::Greater => {
                            at = p;
                            break;
                        }
                        Ordering::Equal => {
                            at = p + 1;
                            equal = true;
                            // (Past the others of its group.)
                            while at < row.len() && row[at].1 {
                                at += 1;
                            }
                            break;
                        }
                        Ordering::Less => {}
                    }
                }
                row.insert(at, (k, equal));
            }
            for (p, &(k, equal)) in row.iter().enumerate() {
                if !(p == 0 || equal) {
                    next += 1;
                }
                out.push((k, next));
            }
            next += 1;
            i = j;
        }
        out
    }

    /// Two branches by one rule, sphere by sphere. (`ra` and `rb` differ only for rule 4b, where
    /// each branch has a reference descriptor of its own.)
    fn compare(&mut self, ra: u8, a: u32, fa: u32, rb: u8, b: u32, fb: u32) -> Ordering {
        let c = self.worth(ra, a, fa).cmp(&self.worth(rb, b, fb));
        if c != Ordering::Equal {
            return c;
        }
        let mut queue = vec![(a, fa, b, fb)];
        let mut at = 0;
        while at < queue.len() && !self.full {
            let (a, fa, b, fb) = queue[at];
            at += 1;
            let (ka, kb) = (self.ranked(a, fa, ra), self.ranked(b, fb, rb));
            for i in 0..ka.len().max(kb.len()) {
                let wa = ka.get(i).map_or(-1, |k| self.worth(ra, k.0, a));
                let wb = kb.get(i).map_or(-1, |k| self.worth(rb, k.0, b));
                if wa != wb {
                    return wa.cmp(&wb);
                }
            }
            for (x, y) in ka.iter().zip(kb.iter()) {
                queue.push((x.0, a, y.0, b));
            }
        }
        Ordering::Equal
    }

    /// The reference descriptors of a branch (P-92.5.2.1): that of the highest-ranked nodes that
    /// have one, the more frequent there, or both.
    fn references(&mut self, a: u32, from: u32) -> Vec<u8> {
        let mut level: Vec<Vec<(u32, u32)>> = vec![vec![(a, from)]];
        while !level.is_empty() && !self.full {
            for group in &level {
                let (mut r, mut l) = (0, 0);
                for &(n, f) in group {
                    for c in [self.nodes[n as usize].own, self.edge_label(n, f)] {
                        r += usize::from(right(c));
                        l += usize::from(left(c));
                    }
                }
                match (r + l, r.cmp(&l)) {
                    (0, _) => {}
                    (_, Ordering::Greater) => return vec![LIKE_R],
                    (_, Ordering::Less) => return vec![LIKE_S],
                    _ => return vec![LIKE_R, LIKE_S],
                }
            }
            let mut next: Vec<Vec<(u32, u32)>> = Vec::new();
            for group in &level {
                let mut by_rank: Vec<Vec<(u32, u32)>> = Vec::new();
                for &(n, f) in group {
                    for &(k, g) in self.ranked(n, f, R4A).iter() {
                        while by_rank.len() <= g as usize {
                            by_rank.push(Vec::new());
                        }
                        by_rank[g as usize].push((k, n));
                    }
                }
                next.extend(by_rank);
            }
            level = next;
        }
        Vec::new()
    }

    /// Rule 4b.
    fn like_before_unlike(&mut self, a: u32, b: u32, n: u32) -> Ordering {
        let (mut ra, mut rb) = (self.references(a, n), self.references(b, n));
        if ra.is_empty() || rb.is_empty() || ra.len() != rb.len() {
            // (One reference descriptor goes before two.)
            return if ra.is_empty() || rb.is_empty() { Ordering::Equal } else { rb.len().cmp(&ra.len()) };
        }
        for (x, r) in [(a, &mut ra), (b, &mut rb)] {
            if r.len() == 2 && self.compare(r[0], x, n, r[1], x, n) == Ordering::Less {
                r.swap(0, 1);
            }
        }
        for (x, y) in ra.into_iter().zip(rb) {
            let c = self.compare(x, a, n, y, b, n);
            if c != Ordering::Equal {
                return c;
            }
        }
        Ordering::Equal
    }

    /// The ligands of node `n`, but not towards `aside`: its neighbours, without the duplicate
    /// atoms of its own multiple bonds.
    fn ligands(&mut self, n: u32, aside: u32) -> Vec<u32> {
        self.around(n, aside).into_iter().filter(|&k| !self.nodes[k as usize].dup || self.nodes[k as usize].closes > 0).collect()
    }

    /// Ligands in order, by the rules up to `last`. Whether they are all different, and how
    /// many pairs rule 5 had to part.
    fn order(&mut self, n: u32, ligands: Vec<u32>, last: u8) -> (Vec<(u32, u32)>, usize) {
        let mut v: Vec<(u32, u32)> = ligands.into_iter().map(|k| (k, 0)).collect();
        let groups = |v: &Vec<(u32, u32)>| v.last().map_or(0, |x| x.1 as usize + 1);
        let mut by_five = 0;
        for rule in R1A..=last {
            if groups(&v) == v.len() || self.full {
                break;
            }
            let before = groups(&v);
            v = if rule == R4B { self.split_like(v, n) } else { self.split(v, n, rule) };
            if rule == R5 {
                by_five = groups(&v) - before;
            }
        }
        (v, by_five)
    }

    fn split_like(&mut self, v: Vec<(u32, u32)>, n: u32) -> Vec<(u32, u32)> {
        let mut out: Vec<(u32, u32)> = Vec::new();
        let (mut i, mut next) = (0, 0);
        while i < v.len() {
            let j = (i..v.len()).find(|&j| v[j].1 != v[i].1).unwrap_or(v.len());
            let mut row: Vec<u32> = v[i..j].iter().map(|x| x.0).collect();
            for p in 1..row.len() {
                let mut q = p;
                while q > 0 && self.like_before_unlike(row[q], row[q - 1], n) == Ordering::Greater {
                    row.swap(q, q - 1);
                    q -= 1;
                }
            }
            for p in 0..row.len() {
                if p > 0 && self.like_before_unlike(row[p - 1], row[p], n) != Ordering::Equal {
                    next += 1;
                }
                out.push((row[p], next));
            }
            next += 1;
            i = j;
        }
        out
    }

    /// The descriptor of an atom from node `n`, which stands for it.
    fn centre(&mut self, n: u32, ligands: &[usize; 4], clockwise: bool, last: u8) -> Option<char> {
        let around = self.ligands(n, NONE);
        let real = ligands.iter().filter(|&&l| l != LONE_PAIR).count();
        if around.len() != real {
            return None;
        }
        let (v, by_five) = self.order(n, around, last);
        if self.full {
            return None;
        }
        let read = |g: &Digraph, v: &Vec<(u32, u32)>| -> Option<bool> {
            let mut order: Vec<usize> = v.iter().map(|x| g.nodes[x.0 as usize].atom).collect();
            if real < 4 {
                order.push(LONE_PAIR);
            }
            let mut at: Vec<usize> = Vec::new();
            for l in ligands {
                at.push(order.iter().position(|o| o == l)?);
            }
            // The number of pairs out of order says whether the sense is turned round.
            let turns = (0..4).flat_map(|i| (i + 1..4).map(move |j| (i, j))).filter(|&(i, j)| at[i] > at[j]).count();
            Some(clockwise == (turns % 2 == 0))
        };
        let parted = |v: &Vec<(u32, u32)>| v.last().is_some_and(|x| x.1 as usize + 1 == v.len());
        if parted(&v) {
            let r = read(self, &v)?;
            return Some(match (r, by_five == 1) {
                (true, false) => 'R',
                (false, false) => 'S',
                (true, true) => 'r',
                (false, true) => 's',
            });
        }
        if last < R5 {
            return None;
        }
        // Equal ligands: each of the first equal ones in turn as the reference. A centre is one
        // whose sense does not depend on which of them is taken.
        let first = v.iter().find(|x| v.iter().filter(|y| y.1 == x.1).count() > 1)?.1;
        let candidates: Vec<u32> = v.iter().filter(|x| x.1 == first).map(|x| x.0).collect();
        let mut sense: Option<bool> = None;
        for c in candidates {
            self.reference = self.nodes[c as usize].atom;
            self.moving.retain(|k, _| k.2 != NEAR);
            let w = self.split(v.clone(), n, NEAR);
            let r = if parted(&w) && !self.full { read(self, &w) } else { None };
            self.reference = usize::MAX;
            self.moving.retain(|k, _| k.2 != NEAR);
            match (r, sense) {
                (None, _) => return None,
                (Some(r), None) => sense = Some(r),
                (Some(r), Some(s)) if r != s => return None,
                _ => {}
            }
        }
        sense.map(|r| if r { 'R' } else { 'S' })
    }

    /// The first ligand of one end of a double bond or an axis, and whether rule 5 chose it.
    fn first(&mut self, n: u32, aside: u32, last: u8) -> Option<(usize, bool)> {
        let around = self.ligands(n, aside);
        match around[..] {
            [] => None,
            [k] => Some((self.nodes[k as usize].atom, false)),
            _ => {
                let (v, by_five) = self.order(n, around, last);
                (v.len() < 2 || v[1].1 > 0).then(|| (self.nodes[v[0].0 as usize].atom, by_five > 0)).filter(|_| !self.full)
            }
        }
    }

    /// The nodes that stand for a run of atoms, from node `n` outwards.
    fn along(&mut self, n: u32, run: &[usize]) -> Option<Vec<u32>> {
        let mut at = vec![n];
        for &a in &run[1..] {
            let k = *at.last()?;
            self.open(k);
            let (from, to) = self.nodes[k as usize].kids;
            at.push((from..to).find(|&c| self.nodes[c as usize].atom == a && !self.nodes[c as usize].dup)?);
        }
        Some(at)
    }

    /// The auxiliary descriptors for ranking these ligands of the root, where they can matter:
    /// where a unit stands in one of the branches that the constitution leaves equal.
    fn label_for(&mut self, ligands: Vec<u32>, units: &[Shape]) -> bool {
        let (v, _) = self.order(0, ligands, R2);
        let mut at: HashSet<usize> = HashSet::new();
        for x in units {
            match x {
                Shape::Centre { at: a, .. } => {
                    at.insert(*a);
                }
                Shape::Plane { run, .. } | Shape::Axis { run, .. } => at.extend([run[0], run[run.len() - 1]]),
            }
        }
        let mut todo: Vec<u32> = v.iter().filter(|x| v.iter().filter(|y| y.1 == x.1).count() > 1).map(|x| x.0).collect();
        let mut i = 0;
        let mut any = false;
        while i < todo.len() && !any && !self.full {
            let n = todo[i];
            i += 1;
            let nd = &self.nodes[n as usize];
            any = !nd.dup && nd.atom < LONE_PAIR && at.contains(&nd.atom);
            self.open(n);
            let (from, to) = self.nodes[n as usize].kids;
            todo.extend(from..to);
        }
        if any {
            self.label(units);
        }
        any && !self.full
    }

    /// Give every unit that shows in the digraph its auxiliary descriptor, the outermost first.
    fn label(&mut self, units: &[Shape]) {
        // The whole digraph.
        let mut i = 0;
        while i < self.nodes.len() && !self.full {
            self.open(i as u32);
            i += 1;
        }
        if self.full {
            return;
        }
        // (An atom's descriptor stands at the atom, a bond's at the bond, half a sphere on.)
        let mut todo: Vec<(u32, u32, usize, bool)> = Vec::new();
        let (mut by_centre, mut by_end): (HashMap<usize, Vec<usize>>, HashMap<usize, Vec<(usize, bool)>>) = (HashMap::new(), HashMap::new());
        for (u, shape) in units.iter().enumerate() {
            match shape {
                Shape::Centre { at, .. } => by_centre.entry(*at).or_default().push(u),
                Shape::Plane { run, .. } | Shape::Axis { run, .. } => {
                    by_end.entry(run[0]).or_default().push((u, false));
                    by_end.entry(run[run.len() - 1]).or_default().push((u, true));
                }
            }
        }
        for n in 1..self.nodes.len() as u32 {
            let nd = &self.nodes[n as usize];
            if nd.dup || nd.atom >= LONE_PAIR {
                continue;
            }
            let depth = nd.depth as u32;
            for &u in by_centre.get(&nd.atom).into_iter().flatten() {
                todo.push((2 * depth, n, u, false));
            }
        }
        for n in 0..self.nodes.len() as u32 {
            let nd = &self.nodes[n as usize];
            if nd.dup || nd.atom >= LONE_PAIR {
                continue;
            }
            let depth = nd.depth as u32;
            for &(u, back) in by_end.get(&nd.atom).into_iter().flatten() {
                todo.push((2 * depth + 1, n, u, back));
            }
        }
        todo.sort_by(|a, b| b.0.cmp(&a.0));
        let mut i = 0;
        while i < todo.len() && !self.full {
            let j = (i..todo.len()).find(|&j| todo[j].0 != todo[i].0).unwrap_or(todo.len());
            self.moving.clear();
            let mut found: Vec<(u32, bool, char)> = Vec::new();
            for &(_, n, u, back) in &todo[i..j] {
                match &units[u] {
                    Shape::Centre { ligands, clockwise, .. } => {
                        if let Some(c) = self.centre(n, ligands, *clockwise, R5) {
                            found.push((n, false, c));
                        }
                    }
                    Shape::Plane { run, .. } | Shape::Axis { run, .. } => {
                        let mut run = run.clone();
                        if back {
                            run.reverse();
                        }
                        let Some(at) = self.along(n, &run) else { continue };
                        let (l, r) = (at[at.len() - 1], at[at.len() - 2]);
                        let (Some(a), Some(b)) = (self.first(n, at[1], R5), self.first(l, r, R5)) else { continue };
                        let (a, b) = if back { (b, a) } else { (a, b) };
                        if let Some(c) = letter(&units[u], a, b) {
                            found.push((at[1], true, c));
                        }
                    }
                }
            }
            for (n, edge, c) in found {
                if edge {
                    self.nodes[n as usize].edge = c;
                } else {
                    self.nodes[n as usize].own = c;
                }
            }
            i = j;
        }
        self.moving.clear();
    }
}

/// The letter of a double bond or an axis from the first ligands of its two ends.
fn letter(shape: &Shape, a: (usize, bool), b: (usize, bool)) -> Option<char> {
    let (near, far, sense, plane) = match shape {
        Shape::Plane { near, far, same, .. } => (near, far, *same, true),
        Shape::Axis { near, far, clockwise, .. } => (near, far, *clockwise, false),
        _ => return None,
    };
    let turned = |v: &Vec<usize>, x: usize| v.iter().position(|&y| y == x).map(|k| k > 0);
    let sense = sense ^ turned(near, a.0)? ^ turned(far, b.0)?;
    // Whether a mirror changes which ligand comes first at just one of the ends.
    let one = a.1 != b.1;
    Some(match (plane, sense, one) {
        (true, true, false) => 'Z',
        (true, false, false) => 'E',
        (true, true, true) => SEQ_CIS,
        (true, false, true) => SEQ_TRANS,
        (false, true, false) => 'P',
        (false, false, false) => 'M',
        (false, true, true) => 'p',
        (false, false, true) => 'm',
    })
}

impl Skeleton {
    /// The compound of a drawing; `aro` its aromatic bonds.
    pub fn new(d: &Doc, aro: &HashSet<usize>) -> Skeleton {
        let n = d.atoms.len();
        let z: Vec<u8> = d.atoms.iter().map(|a| a.el).collect();
        // A sulfur or phosphorus atom beyond its usual bonding number: its bonds are single ones
        // for the rules, whatever they are drawn as (P-93.2.4).
        let mut sum = vec![0u8; n];
        for b in &d.bonds {
            sum[b.a] += b.order.clamp(1, 3);
            sum[b.b] += b.order.clamp(1, 3);
        }
        let beyond = |a: usize| match z[a] {
            16 | 34 | 52 => sum[a] > 2,
            15 | 33 => sum[a] > 3,
            _ => false,
        };
        let mut adj = vec![Vec::new(); n];
        for b in &d.bonds {
            let o = if beyond(b.a) || beyond(b.b) { 1 } else { b.order.clamp(1, 3) };
            adj[b.a].push((b.b, o));
            adj[b.b].push((b.a, o));
        }
        let mass: Vec<u16> = d.atoms.iter().map(|a| crate::cip::mass_rank(a.el, a.isotope)).collect();
        let h: Vec<u8> = (0..n).map(|i| crate::cip::hydrogens(d, i)).collect();
        let (mean, charged) = means(d, &z, aro);
        Skeleton { z, adj, h, mass, h_mass: crate::cip::mass_rank(1, 0), mean, charged }
    }

    /// The order of two ligands of an atom by the rules that need no descriptors: Greater where
    /// the first goes before.
    pub fn compare(&self, centre: usize, a: usize, b: usize) -> Ordering {
        let mut g = Digraph::new(self, centre);
        g.open(0);
        let (from, to) = g.nodes[0].kids;
        let node = |g: &Digraph, x: usize| (from..to).find(|&k| g.nodes[k as usize].atom == x);
        let (Some(a), Some(b)) = (node(&g, a), node(&g, b)) else { return Ordering::Equal };
        for rule in R1A..=R2 {
            let c = g.compare(rule, a, 0, rule, b, 0);
            if c != Ordering::Equal {
                return c;
            }
        }
        Ordering::Equal
    }

    /// The senior ligand of one end of a double bond or an axis, `next` being the atom the unit
    /// goes on with; and whether only rule 5 makes it so.
    pub fn first_ligand(&self, units: &[Shape], end: usize, next: usize) -> Option<(usize, bool)> {
        let mut g = Digraph::new(self, end);
        g.open(0);
        let (from, to) = g.nodes[0].kids;
        let aside = (from..to).find(|&k| g.nodes[k as usize].atom == next && !g.nodes[k as usize].dup)?;
        if let Some(x) = g.first(0, aside, R2) {
            return Some(x);
        }
        let around = g.ligands(0, aside);
        g.label_for(around, units).then(|| g.first(0, aside, R5)).flatten()
    }
}

/// Six times the mean atomic number of the atoms each atom of a mancude ring may have its double
/// bond to, over the Kekulé structures of its ring system (P-92.1.4.4): 0 where all are carbon.
/// In a ring with a charge that every atom of it can carry ("cyclopenta-2,4-dien-1-ide") the atom
/// that carries it counts 0; the second list has the atoms it is drawn on.
fn means(d: &Doc, z: &[u8], aro: &HashSet<usize>) -> (Vec<u16>, Vec<bool>) {
    let n = z.len();
    let mut out = vec![0u16; n];
    let mut charged = vec![false; n];
    let around = charged_rings(d);
    if around.is_empty() && !aro.iter().any(|&bi| z[d.bonds[bi].a] != 6 || z[d.bonds[bi].b] != 6) {
        return (out, charged);
    }
    let bonds: HashSet<usize> = aro.iter().copied().chain(around.iter().flat_map(|r| r.1.iter().copied())).collect();
    let mut near: Vec<Vec<usize>> = vec![Vec::new(); n];
    // Only the atoms that have a double bond of the ring system, and those with its charge.
    let mut has = vec![false; n];
    for r in &around {
        has[r.0] = true;
        charged[r.0] = true;
    }
    for &bi in &bonds {
        let b = &d.bonds[bi];
        if b.order == 2 {
            has[b.a] = true;
            has[b.b] = true;
        }
    }
    for &bi in &bonds {
        let b = &d.bonds[bi];
        if has[b.a] && has[b.b] {
            near[b.a].push(b.b);
            near[b.b].push(b.a);
        }
    }
    let mut seen = vec![false; n];
    for s in 0..n {
        if !has[s] || seen[s] {
            continue;
        }
        let mut sys = vec![s];
        seen[s] = true;
        let mut i = 0;
        while i < sys.len() {
            for &v in &near[sys[i]] {
                if !seen[v] {
                    seen[v] = true;
                    sys.push(v);
                }
            }
            i += 1;
        }
        let charges = sys.iter().filter(|&&a| charged[a]).count();
        if charges == 0 && sys.iter().all(|&a| z[a] == 6) {
            continue;
        }
        // The Kekulé structures: every way to pair the atoms, but for those with a charge.
        let (mut count, mut total) = (0u32, vec![0u32; n]);
        let mut pair: Vec<usize> = vec![usize::MAX; n];
        let mut steps = 0u32;
        pairings(&sys, &near, z, charges, &mut pair, &mut count, &mut total, &mut steps);
        if count == 0 || steps > 50_000 {
            sys.iter().for_each(|&a| charged[a] = false);
            continue;
        }
        for &a in &sys {
            out[a] = (((6 * total[a] + count / 2) / count) as u16).max(1);
        }
    }
    (out, charged)
}

/// The charges that rings have in common, by the place of the atom they are drawn on.
pub fn ring_charges(d: &Doc) -> Vec<((u32, u32), i8)> {
    if d.atoms.iter().all(|a| a.charge == 0) {
        return Vec::new();
    }
    charged_rings(d).into_iter().map(|x| (crate::cip::place_key(d.atoms[x.0].pos), d.atoms[x.0].charge)).collect()
}

/// The atoms with a charge that a ring has in common: an atom with one charge and no double bond
/// in a ring whose other atoms all have one in a ring; with the bonds of the ring.
fn charged_rings(d: &Doc) -> Vec<(usize, Vec<usize>)> {
    let candidates: Vec<usize> = (0..d.atoms.len()).filter(|&a| d.atoms[a].charge.abs() == 1 && matches!(d.atoms[a].el, 6 | 7) && d.neighbors(a).len() >= 2 && !d.bonds.iter().any(|b| (b.a == a || b.b == a) && b.order != 1)).collect();
    if candidates.is_empty() {
        return Vec::new();
    }
    let rings = crate::chem::sssr(d);
    let double = |i: usize| d.bonds.iter().any(|b| (b.a == i || b.b == i) && b.order == 2 && rings.iter().any(|r| r.contains(&i) && r.contains(&b.other(i))));
    let mut out = Vec::new();
    for a in candidates {
        // (A nitrogen atom with a positive charge and no double bond has no room for one.)
        if d.atoms[a].el == 7 && d.atoms[a].charge > 0 {
            continue;
        }
        for r in rings.iter().filter(|r| r.contains(&a) && r.iter().all(|&x| x == a || double(x))) {
            out.push((a, (0..r.len()).filter_map(|k| d.find_bond(r[k], r[(k + 1) % r.len()])).collect()));
        }
    }
    out
}

/// Every way to pair the atoms, with `free` of them left over: how many ways, and for each atom
/// the sum of the atomic numbers of its partners.
#[allow(clippy::too_many_arguments)]
fn pairings(sys: &[usize], near: &[Vec<usize>], z: &[u8], free: usize, pair: &mut Vec<usize>, count: &mut u32, total: &mut [u32], steps: &mut u32) {
    *steps += 1;
    if *steps > 50_000 {
        return;
    }
    // The atom with the fewest partners left.
    let next = sys.iter().copied().filter(|&a| pair[a] == usize::MAX).min_by_key(|&a| near[a].iter().filter(|&&b| pair[b] == usize::MAX).count());
    let Some(a) = next else {
        if free == 0 {
            *count += 1;
            for &x in sys.iter().filter(|&&x| pair[x] != x) {
                total[x] += z[pair[x]] as u32;
            }
        }
        return;
    };
    for &b in &near[a] {
        if pair[b] == usize::MAX {
            pair[a] = b;
            pair[b] = a;
            pairings(sys, near, z, free, pair, count, total, steps);
            pair[a] = usize::MAX;
            pair[b] = usize::MAX;
        }
    }
    if free > 0 {
        pair[a] = a;
        pairings(sys, near, z, free - 1, pair, count, total, steps);
        pair[a] = usize::MAX;
    }
}

/// The descriptor of unit `u`, with the others of the compound for the auxiliary descriptors.
pub fn descriptor(s: &Skeleton, units: &[Shape], u: usize) -> Option<char> {
    match &units[u] {
        Shape::Centre { at, ligands, clockwise } => {
            let mut g = Digraph::new(s, *at);
            if let Some(c) = g.centre(0, ligands, *clockwise, R2) {
                return Some(c);
            }
            g.open(0);
            let around = g.ligands(0, NONE);
            g.label_for(around, units);
            g.centre(0, ligands, *clockwise, R5)
        }
        Shape::Plane { run, .. } | Shape::Axis { run, .. } => {
            let (a, b) = (s.first_ligand(units, run[0], run[1])?, s.first_ligand(units, run[run.len() - 1], run[run.len() - 2])?);
            letter(&units[u], a, b)
        }
    }
}
