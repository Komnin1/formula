//! Stereodescriptors by the Cahn–Ingold–Prelog (CIP) rules, worked out from the drawing:
//! R/S for stereocentres drawn with a wedged or hashed bond, E/Z for double bonds.
//!
//! Priorities follow rule 1 (higher atomic number first), explored sphere by sphere through
//! the hierarchical digraph: multiple bonds add duplicate atoms, ring closures end in
//! duplicates, and implicit hydrogens count as atomic number 1.

use crate::chem;
use crate::doc::{Doc, Stereo};
use std::cmp::Ordering;
use std::collections::{HashMap, HashSet};

/// The letter of a double bond that could be E or Z and is drawn as neither (P-91.2.1.2.1).
pub const UNDEFINED: char = '\u{39e}';

/// R/S for atoms and E/Z for double bonds (keyed by the smaller atom index first); a double bond
/// drawn with unspecified configuration has `UNDEFINED`.
#[derive(Default, Debug, Clone)]
pub struct Descriptors {
    pub centres: HashMap<usize, char>,
    pub bonds: HashMap<(usize, usize), char>,
}

impl Descriptors {
    pub fn count(&self) -> usize {
        self.centres.len() + self.bonds.len()
    }
    pub fn bond(&self, a: usize, b: usize) -> Option<char> {
        self.bonds.get(&(a.min(b), a.max(b))).copied()
    }
}

struct Graph {
    z: Vec<u8>,
    adj: Vec<Vec<(usize, u8)>>,
    h: Vec<u8>,
}

#[derive(Clone)]
struct Node {
    /// usize::MAX for a hydrogen.
    atom: usize,
    z: u8,
    dup: bool,
    /// The path from the centre, ending with this atom.
    path: Vec<usize>,
    /// Its rank among the atoms of its sphere: what stands on the way to it from the centre,
    /// sphere by sphere, so that the atoms of a sphere are looked at in the order the hierarchy
    /// gives them and not in the order they happen to be stored.
    key: Vec<u8>,
}

impl Graph {
    fn new(d: &Doc) -> Graph {
        let n = d.atoms.len();
        let mut adj = vec![Vec::new(); n];
        for b in &d.bonds {
            let o = b.order.clamp(1, 3);
            adj[b.a].push((b.b, o));
            adj[b.b].push((b.a, o));
        }
        let z = d.atoms.iter().map(|a| a.el).collect();
        let h = (0..n).map(|i| d.implicit_h(i).max(0) as u8).collect();
        Graph { z, adj, h }
    }

    fn children(&self, node: &Node) -> Vec<Node> {
        if node.dup || node.atom == usize::MAX {
            return Vec::new();
        }
        let a = node.atom;
        let parent = if node.path.len() >= 2 { Some(node.path[node.path.len() - 2]) } else { None };
        let mut out = Vec::new();
        let dup = |x: usize| Node { atom: x, z: self.z[x], dup: true, path: Vec::new(), key: Vec::new() };
        for &(nb, ord) in &self.adj[a] {
            if Some(nb) == parent {
                // The other half of a multiple bond to the parent.
                for _ in 1..ord {
                    out.push(dup(nb));
                }
                continue;
            }
            if node.path.contains(&nb) {
                out.push(dup(nb));
            } else {
                let mut p = node.path.clone();
                p.push(nb);
                out.push(Node { atom: nb, z: self.z[nb], dup: false, path: p, key: Vec::new() });
            }
            for _ in 1..ord {
                out.push(dup(nb));
            }
        }
        for _ in 0..self.h[a] {
            out.push(Node { atom: usize::MAX, z: 1, dup: false, path: Vec::new(), key: Vec::new() });
        }
        out.sort_by(|x, y| y.z.cmp(&x.z));
        out
    }

    /// Compare the branches starting at `a` and `b` (both attached to `centre`).
    /// `None` for a branch means an implicit hydrogen.
    fn compare(&self, centre: usize, a: Option<usize>, b: Option<usize>) -> Ordering {
        let root = |x: Option<usize>| match x {
            Some(x) => Node { atom: x, z: self.z[x], dup: false, path: vec![centre, x], key: Vec::new() },
            None => Node { atom: usize::MAX, z: 1, dup: false, path: Vec::new(), key: Vec::new() },
        };
        let (ra, rb) = (root(a), root(b));
        if ra.z != rb.z {
            return ra.z.cmp(&rb.z);
        }
        let mut la = vec![ra];
        let mut lb = vec![rb];
        for _ in 0..20 {
            // Each atom of the sphere with the set of atoms on it, the sets in order: by the rank
            // of the atom they are on and, among atoms that rank alike so far, the higher set
            // first - the ester carbon's (O,O,O) before a ring carbon's (C,C,H).
            let with_sets = |nodes: Vec<Node>| -> (Vec<Node>, Vec<Vec<Node>>) {
                let mut both: Vec<(Node, Vec<Node>)> = nodes.into_iter().map(|n| { let c = self.children(&n); (n, c) }).collect();
                both.sort_by(|x, y| {
                    y.0.key.cmp(&x.0.key).then_with(|| {
                        let (zx, zy): (Vec<u8>, Vec<u8>) = (x.1.iter().map(|n| n.z).collect(), y.1.iter().map(|n| n.z).collect());
                        zy.cmp(&zx)
                    })
                });
                both.into_iter().unzip()
            };
            let (la_sorted, ca) = with_sets(std::mem::take(&mut la));
            let (lb_sorted, cb) = with_sets(std::mem::take(&mut lb));
            la = la_sorted;
            lb = lb_sorted;
            let k = ca.len().max(cb.len());
            for i in 0..k {
                let za: Vec<u8> = ca.get(i).map(|v| v.iter().map(|n| n.z).collect()).unwrap_or_default();
                let zb: Vec<u8> = cb.get(i).map(|v| v.iter().map(|n| n.z).collect()).unwrap_or_default();
                let m = za.len().max(zb.len());
                for j in 0..m {
                    let x = za.get(j).copied().unwrap_or(0);
                    let y = zb.get(j).copied().unwrap_or(0);
                    if x != y {
                        return x.cmp(&y);
                    }
                }
            }
            // The next sphere, in rank order: the atoms on a higher-ranked atom first, and of two
            // atoms that ranked alike so far, the one with the higher set of its own first.
            let next = |parents: &[Node], groups: Vec<Vec<Node>>| -> Vec<Node> {
                let mut out: Vec<Node> = Vec::new();
                for (p, group) in parents.iter().zip(groups) {
                    let mut set: Vec<u8> = group.iter().map(|n| n.z).collect();
                    set.resize(set.len().max(6), 0);
                    for mut n in group {
                        n.key = p.key.clone();
                        n.key.extend_from_slice(&set);
                        n.key.push(n.z);
                        // A duplicate atom has nothing on it, which the next sphere shows; here it
                        // only must not change places with a real one from run to run.
                        n.key.push(u8::from(!n.dup));
                        out.push(n);
                    }
                }
                out.sort_by(|x, y| y.key.cmp(&x.key));
                out
            };
            la = next(&la, ca);
            lb = next(&lb, cb);
            if la.is_empty() && lb.is_empty() || la.len() > 4000 || lb.len() > 4000 {
                break;
            }
        }
        Ordering::Equal
    }
}

/// Work out every R/S and E/Z descriptor the drawing defines.
pub fn descriptors(d: &Doc) -> Descriptors {
    let g = Graph::new(d);
    let mut out = Descriptors::default();
    // Stereocentres: the narrow end of a wedged or hashed bond.
    let mut z_of: HashMap<(usize, usize), f32> = HashMap::new();
    let mut centres: Vec<usize> = Vec::new();
    for b in &d.bonds {
        let z = match b.stereo {
            Stereo::Wedge => 1.0,
            Stereo::Hash => -1.0,
            _ => continue,
        };
        z_of.insert((b.a, b.b), z);
        if !centres.contains(&b.a) {
            centres.push(b.a);
        }
    }
    for &c in &centres {
        if let Some(desc) = centre_descriptor(d, &g, c, &z_of) {
            out.centres.insert(c, desc);
        }
    }
    // Double bonds outside small rings.
    let aro = chem::aromatic_bonds(d);
    let rings = chem::sssr(d);
    for (bi, b) in d.bonds.iter().enumerate() {
        if b.order != 2 || aro.contains(&bi) {
            continue;
        }
        // A ring of three to seven members holds its double bonds in one configuration, so no
        // name cites it; an eight-membered ring cites the one it has, but not several
        // ("(Z)-cyclooctene", "cycloocta-1,3,5,7-tetraene", P-91.2.2).
        let ring_doubles = |r: &Vec<usize>| {
            d.bonds.iter().enumerate().filter(|(i, x)| x.order == 2 && !aro.contains(i) && r.contains(&x.a) && r.contains(&x.b)).count()
        };
        let in_small_ring = rings
            .iter()
            .any(|r| (r.len() < 8 || (r.len() == 8 && ring_doubles(r) > 1)) && r.contains(&b.a) && r.contains(&b.b));
        if in_small_ring {
            continue;
        }
        if let Some(desc) = bond_descriptor(d, &g, b.a, b.b) {
            out.bonds.insert((b.a.min(b.b), b.a.max(b.b)), desc);
        }
    }
    out
}

fn centre_descriptor(d: &Doc, g: &Graph, c: usize, z_of: &HashMap<(usize, usize), f32>) -> Option<char> {
    let nbs: Vec<usize> = g.adj[c].iter().map(|x| x.0).collect();
    let h = g.h[c] as usize;
    if nbs.len() + h != 4 || h > 1 || g.adj[c].iter().any(|x| x.1 != 1) {
        return None;
    }
    // Neighbour vectors: x right, y up, z towards the viewer for a wedge.
    let p = d.atoms[c].pos;
    let mut items: Vec<(Option<usize>, [f32; 3])> = Vec::new();
    let (mut sx, mut sy, mut sz) = (0.0, 0.0, 0.0);
    for &n in &nbs {
        let v = d.atoms[n].pos - p;
        let len = v.length().max(1e-3);
        let z = z_of.get(&(c, n)).copied().unwrap_or(0.0);
        let vec = [v.x / len, -v.y / len, z];
        sx += vec[0];
        sy += vec[1];
        sz += vec[2];
        items.push((Some(n), vec));
    }
    if h == 1 {
        // The hydrogen points away from the other three: opposite their sum, in the plane and
        // out of it alike, so that the sense of the three drawn bonds alone decides and a wedge
        // drawn between two plain bonds reads as surely as one drawn apart from them.
        items.push((None, [-sx, -sy, -sz]));
    }
    // Highest priority first; all four must differ.
    items.sort_by(|x, y| g.compare(c, y.0, x.0));
    for w in items.windows(2) {
        if g.compare(c, w[0].0, w[1].0) == Ordering::Equal {
            return None;
        }
    }
    let sub = |a: [f32; 3], b: [f32; 3]| [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
    let d4 = items[3].1;
    let (a, b, cc) = (sub(items[0].1, d4), sub(items[1].1, d4), sub(items[2].1, d4));
    let det = a[0] * (b[1] * cc[2] - b[2] * cc[1]) - a[1] * (b[0] * cc[2] - b[2] * cc[0]) + a[2] * (b[0] * cc[1] - b[1] * cc[0]);
    if det.abs() < 1e-4 {
        return None;
    }
    Some(if det < 0.0 { 'R' } else { 'S' })
}

fn bond_descriptor(d: &Doc, g: &Graph, x: usize, y: usize) -> Option<char> {
    // The higher-priority group on each end.
    let top = |end: usize, other: usize| -> Option<usize> {
        let subs: Vec<usize> = g.adj[end].iter().map(|n| n.0).filter(|&n| n != other).collect();
        match (subs.len(), g.h[end]) {
            (1, _) => Some(subs[0]),
            (2, 0) => match g.compare(end, Some(subs[0]), Some(subs[1])) {
                Ordering::Greater => Some(subs[0]),
                Ordering::Less => Some(subs[1]),
                Ordering::Equal => None,
            },
            _ => None,
        }
    };
    let tx = top(x, y)?;
    let ty = top(y, x)?;
    // A cumulated double bond has no E or Z of its own, however it is drawn: an azide, an
    // isocyanate, an allene (whose configuration, where it has one, is axial).
    if [x, y].iter().any(|&e| g.adj[e].iter().filter(|n| n.1 >= 2).count() > 1) {
        return None;
    }
    // A wavy bond next to the double bond says its configuration is not specified (ST-4.4 of the
    // IUPAC recommendations on the graphical representation of configuration).
    let wavy = d.bonds.iter().any(|b| {
        b.stereo == Stereo::Wavy && b.order == 1 && [x, y].iter().any(|&e| (b.a == e || b.b == e) && !(b.a == x && b.b == y) && !(b.a == y && b.b == x))
    });
    if wavy {
        return Some(UNDEFINED);
    }
    // An end whose other group is the same as the top one has no E/Z.
    let px = d.atoms[x].pos;
    let py = d.atoms[y].pos;
    let axis = py - px;
    let side = |p: egui::Pos2, from: egui::Pos2| {
        let v = p - from;
        axis.x * v.y - axis.y * v.x
    };
    let sx = side(d.atoms[tx].pos, px);
    let sy = side(d.atoms[ty].pos, py);
    // So does drawing the bond and its substituents in one line. The sine of the angle is what
    // counts, not the length of the bonds. A cumulated double bond is in line by nature.
    // (A substituent with no place of its own, set down on its atom, says nothing either way.)
    if (d.atoms[tx].pos - px).length() < 1e-3 || (d.atoms[ty].pos - py).length() < 1e-3 {
        return None;
    }
    let sine = |s: f32, p: egui::Pos2, from: egui::Pos2| s.abs() / (axis.length() * (p - from).length()).max(1e-6);
    if sine(sx, d.atoms[tx].pos, px) < 0.1 || sine(sy, d.atoms[ty].pos, py) < 0.1 {
        let one_each = g.adj[x].len() == 2 && g.adj[y].len() == 2;
        return one_each.then_some(UNDEFINED);
    }
    let _ = HashSet::<usize>::new();
    Some(if (sx > 0.0) == (sy > 0.0) { 'Z' } else { 'E' })
}

/// The double bonds of the drawing that have a configuration to state, E, Z or undefined.
fn stereo_double_bonds(d: &Doc) -> Vec<usize> {
    let desc = descriptors(d);
    (0..d.bonds.len()).filter(|&bi| d.bonds[bi].order == 2 && desc.bond(d.bonds[bi].a, d.bonds[bi].b).is_some()).collect()
}

/// Draw the double bonds `which` (indices of bonds) as of unspecified configuration, each with a
/// wavy bond to a substituent (ST-4.4): on the end that has one substituent where it can be, on
/// both substituents of an end that has two, and never on a bond that leads to a stereocentre or
/// to another double bond whose configuration is stated. A bond with no such place is left as it
/// is drawn. Bonds that have no configuration to state are passed over.
pub fn mark_undefined(d: &mut Doc, which: &[usize]) {
    let stereo = stereo_double_bonds(d);
    let todo: Vec<usize> = which.iter().copied().filter(|bi| stereo.contains(bi)).collect();
    // In a ring the wavy bond goes on a substituent of the ring, not on the ring itself.
    let ring_bonds = chem::ring_bonds(d, &chem::sssr(d));
    for pass in 0..2 {
        for &bi in &todo {
            let (a, b) = (d.bonds[bi].a, d.bonds[bi].b);
            if descriptors(d).bond(a, b) == Some(UNDEFINED) {
                continue;
            }
            // The single plain bonds at one end that a wavy line may be drawn on.
            let free = |d: &Doc, end: usize| -> (usize, Vec<usize>) {
                let all: Vec<usize> = (0..d.bonds.len()).filter(|&k| k != bi && (d.bonds[k].a == end || d.bonds[k].b == end)).collect();
                let ok = all
                    .iter()
                    .copied()
                    .filter(|&k| {
                        let s = if d.bonds[k].a == end { d.bonds[k].b } else { d.bonds[k].a };
                        d.bonds[k].order == 1
                            && d.bonds[k].stereo == Stereo::None
                            && !(ring_bonds.contains(&bi) && ring_bonds.contains(&k))
                            && !d.bonds.iter().any(|x| (x.a == s || x.b == s) && matches!(x.stereo, Stereo::Wedge | Stereo::Hash))
                            && !d.bonds.iter().enumerate().any(|(j, x)| {
                                (x.a == s || x.b == s) && stereo.contains(&j) && j != bi && !(pass == 1 && todo.contains(&j))
                            })
                    })
                    .collect();
                (all.len(), ok)
            };
            let (na, fa) = free(d, a);
            let (nb, fb) = free(d, b);
            // The size of what hangs on a bond, seen from the double-bond atom: where either end
            // would do, the wavy bond goes on the smaller group, a methyl before a carboxyl.
            let size = |d: &Doc, k: usize, end: usize| -> usize {
                let first = if d.bonds[k].a == end { d.bonds[k].b } else { d.bonds[k].a };
                let mut seen = vec![end, first];
                let mut i = 1;
                while i < seen.len() && seen.len() < 60 {
                    for v in d.neighbors(seen[i]) {
                        if !seen.contains(&v) {
                            seen.push(v);
                        }
                    }
                    i += 1;
                }
                seen.len()
            };
            let pick: Vec<usize> = if na == 1 && nb == 1 && !fa.is_empty() && !fb.is_empty() {
                if size(d, fb[0], b) < size(d, fa[0], a) { fb } else { fa }
            } else if na == 1 && !fa.is_empty() {
                fa
            } else if nb == 1 && !fb.is_empty() {
                fb
            } else if !fa.is_empty() {
                fa
            } else {
                fb
            };
            for k in pick {
                d.bonds[k].stereo = Stereo::Wavy;
            }
        }
    }
}

/// Take away what makes the double bond between `a` and `b` of unspecified configuration, so that
/// its layout states E or Z; the other double bonds that the same wavy bonds spoke for are marked
/// again.
pub fn define_double_bond(d: &mut Doc, a: usize, b: usize) {
    let this = |x: &crate::doc::Bond| x.a.min(x.b) == a.min(b) && x.a.max(x.b) == a.max(b);
    if !d.bonds.iter().any(|x| x.stereo == Stereo::Wavy && x.order == 1 && [a, b].iter().any(|&e| x.a == e || x.b == e)) {
        return;
    }
    let desc = descriptors(d);
    let before: Vec<usize> =
        (0..d.bonds.len()).filter(|&bi| d.bonds[bi].order == 2 && !this(&d.bonds[bi]) && desc.bond(d.bonds[bi].a, d.bonds[bi].b) == Some(UNDEFINED)).collect();
    for x in d.bonds.iter_mut() {
        if x.stereo == Stereo::Wavy && x.order == 1 && [a, b].iter().any(|&e| x.a == e || x.b == e) {
            x.stereo = Stereo::None;
        }
    }
    if !before.is_empty() {
        mark_undefined(d, &before);
    }
}
