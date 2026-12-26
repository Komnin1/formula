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
    /// What an implicit hydrogen counts as (its atomic number, 1; in `masses`, its rank).
    hz: u8,
    /// The same graph with each atom ranked by atomic number and then by mass number, for
    /// rule 2: of two atoms alike by rule 1, the higher mass number comes first. Only where
    /// the drawing has isotope labels.
    masses: Option<Box<Graph>>,
}

/// A hydrogen isotope set aside while its compound is named: the atom it is on (by its place
/// in the drawing, which every drawing cut from that one keeps), its mass number, where it was
/// drawn and the bond it was drawn with.
#[derive(Clone)]
pub struct HydrogenIsotope {
    pub on: (u32, u32),
    pub mass: u16,
    pub pos: egui::Pos2,
    pub stereo: Stereo,
    /// The bond was drawn from the atom to the hydrogen (its narrow end on the atom).
    pub from_atom: bool,
}

/// The nuclides of the compound being named, which the namer works on without them: the
/// hydrogen isotopes and, by the place of its atom, each other nuclide's mass number.
#[derive(Clone, Default)]
pub struct Nuclides {
    pub hydrogens: Vec<HydrogenIsotope>,
    pub others: Vec<((u32, u32), u16)>,
}

thread_local! {
    /// The descriptors are still those of the labelled compound, which a nuclide may give a
    /// stereocentre ("(1R)-(1-²H₁)ethan-1-ol").
    static SET_ASIDE: std::cell::RefCell<Nuclides> = std::cell::RefCell::new(Nuclides::default());
}

pub fn place_key(p: egui::Pos2) -> (u32, u32) {
    (p.x.to_bits(), p.y.to_bits())
}

/// Runs `f` with these nuclides set aside.
pub fn with_nuclides_aside<T>(ns: Nuclides, f: impl FnOnce() -> T) -> T {
    struct Back(Nuclides);
    impl Drop for Back {
        fn drop(&mut self) {
            SET_ASIDE.with(|l| *l.borrow_mut() = std::mem::take(&mut self.0));
        }
    }
    let _back = Back(SET_ASIDE.with(|l| std::mem::replace(&mut *l.borrow_mut(), ns)));
    f()
}

/// The mass numbers of the hydrogen isotopes set aside from the atom drawn at `p`.
pub fn hydrogen_isotopes_at(p: egui::Pos2) -> Vec<u16> {
    let k = place_key(p);
    SET_ASIDE.with(|l| l.borrow().hydrogens.iter().filter(|h| h.on == k).map(|h| h.mass).collect())
}

/// The mass number set aside from the atom drawn at `p`, 0 when it has none.
pub fn nuclide_at(p: egui::Pos2) -> u16 {
    let k = place_key(p);
    SET_ASIDE.with(|l| l.borrow().others.iter().find(|x| x.0 == k).map_or(0, |x| x.1))
}

/// The drawing with the nuclides set aside from its atoms put back, the hydrogen isotopes
/// drawn again after its own atoms. None when it has none of them.
pub fn with_set_aside(d: &Doc) -> Option<Doc> {
    let ns: Nuclides = SET_ASIDE.with(|l| l.borrow().clone());
    if ns.hydrogens.is_empty() && ns.others.is_empty() {
        return None;
    }
    let mut full = d.clone();
    let mut any = false;
    for (i, a) in d.atoms.iter().enumerate() {
        let k = place_key(a.pos);
        if let Some(x) = ns.others.iter().find(|x| x.0 == k).filter(|_| a.isotope == 0) {
            full.atoms[i].isotope = x.1;
            any = true;
        }
        for h in ns.hydrogens.iter().filter(|h| h.on == k) {
            let j = full.add_atom(h.pos, 1);
            full.atoms[j].isotope = h.mass;
            let (x, y) = if h.from_atom { (i, j) } else { (j, i) };
            full.add_bond(x, y, 1, h.stereo);
            any = true;
        }
    }
    any.then_some(full)
}

/// Twice the mass number of a labelled atom; for an unlabelled one, the same from its atomic
/// weight, set just above or below the nearest mass number as the weight is.
fn mass_rank(el: u8, isotope: u16) -> u16 {
    if isotope != 0 {
        return isotope * 2;
    }
    let w = crate::elements::ELEMENTS.get(el as usize).map_or(0.0, |e| e.mass);
    let r = w.round();
    (2.0 * r) as u16 + u16::from(w > r) - u16::from(w < r && r > 0.0)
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
        let z: Vec<u8> = d.atoms.iter().map(|a| a.el).collect();
        let h: Vec<u8> = (0..n).map(|i| d.implicit_h(i).max(0) as u8).collect();
        let mut masses = None;
        if d.atoms.iter().any(|a| a.isotope != 0) {
            let pair = |a: &crate::doc::Atom| (a.el, mass_rank(a.el, a.isotope));
            let mut all: Vec<(u8, u16)> = d.atoms.iter().map(pair).chain(std::iter::once((1, mass_rank(1, 0)))).collect();
            all.sort();
            all.dedup();
            if all.len() < 250 {
                let rank = |p: (u8, u16)| all.iter().position(|x| *x == p).map_or(0, |k| k as u8 + 1);
                masses = Some(Box::new(Graph { z: d.atoms.iter().map(|a| rank(pair(a))).collect(), adj: adj.clone(), h: h.clone(), hz: rank((1, mass_rank(1, 0))), masses: None }));
            }
        }
        Graph { z, adj, h, hz: 1, masses }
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
            out.push(Node { atom: usize::MAX, z: self.hz, dup: false, path: Vec::new(), key: Vec::new() });
        }
        out.sort_by(|x, y| y.z.cmp(&x.z));
        out
    }

    /// Compare the branches starting at `a` and `b` (both attached to `centre`).
    /// `None` for a branch means an implicit hydrogen.
    fn compare(&self, centre: usize, a: Option<usize>, b: Option<usize>) -> Ordering {
        // Rule 1 through the whole digraph; then rule 2, the mass numbers, in the same way.
        self.compare_by(centre, a, b).then_with(|| self.masses.as_ref().map_or(Ordering::Equal, |g| g.compare_by(centre, a, b)))
    }

    fn compare_by(&self, centre: usize, a: Option<usize>, b: Option<usize>) -> Ordering {
        let root = |x: Option<usize>| match x {
            Some(x) => Node { atom: x, z: self.z[x], dup: false, path: vec![centre, x], key: Vec::new() },
            None => Node { atom: usize::MAX, z: self.hz, dup: false, path: Vec::new(), key: Vec::new() },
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
/// How the branches that start at `a` and at `b`, both on `centre`, come in the CIP order:
/// Greater where the one at `a` comes first.
pub fn branch_order(d: &Doc, centre: usize, a: usize, b: usize) -> Ordering {
    Graph::new(d).compare(centre, Some(a), Some(b))
}

pub fn descriptors(d: &Doc) -> Descriptors {
    // The drawing the namer works on stands for one with hydrogen isotopes: the descriptors
    // are those of that one, for the atoms the two share.
    if let Some(full) = with_set_aside(d) {
        let n = d.atoms.len();
        let mut out = descriptors_of(&full);
        out.centres.retain(|&c, _| c < n);
        out.bonds.retain(|&(a, b), _| a < n && b < n);
        return out;
    }
    descriptors_of(d)
}

fn descriptors_of(d: &Doc) -> Descriptors {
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
    let (mut small, mut cited): (Vec<usize>, Vec<usize>) = (Vec::new(), Vec::new());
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
            small.push(bi);
            continue;
        }
        // A bridged system up to bicyclo[3.3.3]undecane holds its double bonds as a small ring
        // does (P-93.5.2.3).
        let shares = |r: &Vec<usize>, q: &Vec<usize>| r.iter().filter(|a| q.contains(a)).count();
        let tight = rings.iter().filter(|r| r.contains(&b.a) && r.contains(&b.b)).all(|r| {
            let mut sys: Vec<usize> = r.clone();
            let mut bridged = false;
            for q in rings.iter().filter(|q| *q != r && shares(r, q) >= 2) {
                bridged = true;
                sys.extend(q.iter().filter(|a| !r.contains(a)));
            }
            sys.sort();
            sys.dedup();
            bridged && sys.len() <= 11
        });
        if tight && rings.iter().any(|r| r.contains(&b.a) && r.contains(&b.b)) {
            continue;
        }
        if let Some(desc) = bond_descriptor(d, &g, b.a, b.b) {
            out.bonds.insert((b.a.min(b.b), b.a.max(b.b)), desc);
            if rings.iter().any(|r| r.contains(&b.a) && r.contains(&b.b)) {
                cited.push(bi);
            }
        }
    }
    // A cumulene with an odd number of double bonds is planar and has E and Z forms like one
    // double bond (P-93.4.2.3). The descriptor is kept at the end bond whose end atom comes first.
    let doubles = |a: usize| g.adj[a].iter().filter(|n| n.1 == 2).map(|n| n.0).collect::<Vec<usize>>();
    let in_ring = |a: usize| rings.iter().any(|r| r.contains(&a));
    for c0 in 0..d.atoms.len() {
        if doubles(c0).len() != 1 || doubles(doubles(c0)[0]).len() != 2 {
            continue;
        }
        let mut path = vec![c0, doubles(c0)[0]];
        while doubles(path[path.len() - 1]).len() == 2 && path.len() <= d.atoms.len() {
            let (last, prev) = (path[path.len() - 1], path[path.len() - 2]);
            let Some(&next) = doubles(last).iter().find(|&&n| n != prev) else { break };
            path.push(next);
        }
        let cn = path[path.len() - 1];
        if path.len() % 2 != 0 || path.len() < 4 || doubles(cn).len() != 1 || cn < c0 || path.iter().any(|&a| in_ring(a) || d.atoms[a].el != 6) {
            continue;
        }
        if let Some(desc) = ends_descriptor(d, &g, c0, path[1], cn, path[path.len() - 2]) {
            out.bonds.insert((c0.min(path[1]), c0.max(path[1])), desc);
        }
    }
    // Where one ring of a spiro or bridged system needs its double bond cited, the system's
    // other ring double bonds are cited too, the small rings' with them ("(2Z,6Z)-spiro[4.7]
    // dodeca-2,6-diene", P-93.5.3.3; "(1S,4E,12R,13Z)-bicyclo[10.2.2]hexadeca-4,13-diene",
    // P-93.5.2.3). A small ring holds its ring atoms cis, whatever the drawing looks like.
    if !cited.is_empty() && !small.is_empty() {
        // Ring systems: rings joined through shared atoms.
        let mut sys_of: Vec<usize> = (0..rings.len()).collect();
        loop {
            let mut changed = false;
            for i in 0..rings.len() {
                for j in 0..i {
                    if sys_of[i] != sys_of[j] && rings[i].iter().any(|a| rings[j].contains(a)) {
                        let (from, to) = (sys_of[i].max(sys_of[j]), sys_of[i].min(sys_of[j]));
                        for x in sys_of.iter_mut().filter(|x| **x == from) {
                            *x = to;
                        }
                        changed = true;
                    }
                }
            }
            if !changed {
                break;
            }
        }
        let sys_of_bond = |bi: usize| (0..rings.len()).find(|&k| rings[k].contains(&d.bonds[bi].a) && rings[k].contains(&d.bonds[bi].b)).map(|k| sys_of[k]);
        let aromatic_sys = |sy: usize| aro.iter().any(|&bi| sys_of_bond(bi) == Some(sy));
        for &bi in &small {
            let Some(sy) = sys_of_bond(bi) else { continue };
            if aromatic_sys(sy) || !cited.iter().any(|&c| sys_of_bond(c) == Some(sy)) {
                continue;
            }
            let (x, y) = (d.bonds[bi].a, d.bonds[bi].b);
            if [x, y].iter().any(|&e| g.adj[e].iter().filter(|n| n.1 >= 2).count() > 1) {
                continue;
            }
            let Some(r) = rings.iter().filter(|r| r.contains(&x) && r.contains(&y)).min_by_key(|r| r.len()) else { continue };
            let (Some(tx), Some(ty)) = (top_group(&g, x, y), top_group(&g, y, x)) else { continue };
            let desc = if r.contains(&tx) == r.contains(&ty) { 'Z' } else { 'E' };
            out.bonds.insert((x.min(y), x.max(y)), desc);
        }
    }
    out
}

/// Whether `c`=`s` is the C=S bond of a sulfine or its selenium kin: a carbon with this one
/// double bond, and a sulfur with just one more, to a chalcogen that ends there.
pub fn is_sulfine(d: &Doc, c: usize, s: usize) -> bool {
    let doubles = |a: usize| d.bonds.iter().filter(|b| b.order == 2 && (b.a == a || b.b == a)).count();
    let nb = d.neighbors(s);
    d.atoms[c].el == 6
        && matches!(d.atoms[s].el, 16 | 34)
        && d.atoms[s].charge == 0
        && doubles(c) == 1
        && doubles(s) == 2
        && nb.len() == 2
        && nb.iter().all(|&o| o == c || (matches!(d.atoms[o].el, 8 | 16 | 34) && d.neighbors(o).len() == 1 && d.atoms[o].charge == 0))
}

/// The higher-priority group on one end of a double bond, where the end has two that differ.
fn top_group(g: &Graph, end: usize, other: usize) -> Option<usize> {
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
    ends_descriptor(d, g, x, y, y, x)
}

/// E, Z or undefined for the two ends `x` and `y` of a planar unit: a double bond (then `xn` is
/// `y` and `yn` is `x`), or a cumulene with an odd number of double bonds, where `xn` and `yn`
/// are the ends' neighbours in the chain (P-93.4.2.3).
fn ends_descriptor(d: &Doc, g: &Graph, x: usize, xn: usize, y: usize, yn: usize) -> Option<char> {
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
    // A nitrogen whose only other ligands are a hydrogen that is not drawn and its lone pair
    // still has two configurations (the pair counts as atomic number 0, P-93.4.2.1.3), but the
    // drawing does not say which: the bond is of unspecified configuration.
    let bare_nh = |end: usize| g.adj[end].len() == 1 && g.h[end] == 1 && matches!(d.atoms[end].el, 7 | 15 | 33) && d.atoms[end].charge == 0;
    // On a carbon the two forms change places too readily to be told apart, and the Blue Book
    // cites none there (the amidine of the P-93 example "(1S,3R)-3-amino-N-(3-amino-3-
    // iminopropyl)cyclopentane-1-carboxamide" has no descriptor): C=NH states nothing.
    let on_carbon = |n: usize, other: usize| bare_nh(n) && d.atoms[other].el == 6;
    if on_carbon(x, y) || on_carbon(y, x) {
        return None;
    }
    if (bare_nh(x) && (bare_nh(y) || top(y, yn).is_some())) || (bare_nh(y) && top(x, xn).is_some()) {
        if xn == y && [x, y].iter().any(|&e| g.adj[e].iter().filter(|n| n.1 >= 2).count() > 1) {
            return None;
        }
        return Some(UNDEFINED);
    }
    let tx = top(x, xn)?;
    let ty = top(y, yn)?;
    // A cumulated double bond has no E or Z of its own, however it is drawn: an azide, an
    // isocyanate, an allene (whose configuration, where it has one, is axial).
    // Not so a sulfine, R₂C=S=O: its sulfur keeps a lone pair, the group is bent, and the oxygen
    // stands on one side of the C=S bond or the other.
    let sulfine = xn == y && (is_sulfine(d, x, y) || is_sulfine(d, y, x));
    if xn == y && !sulfine && [x, y].iter().any(|&e| g.adj[e].iter().filter(|n| n.1 >= 2).count() > 1) {
        return None;
    }
    // A wavy bond next to the double bond says its configuration is not specified (ST-4.4 of the
    // IUPAC recommendations on the graphical representation of configuration).
    let wavy = d.bonds.iter().any(|b| {
        b.stereo == Stereo::Wavy && b.order == 1 && [x, y].iter().any(|&e| (b.a == e || b.b == e) && !(b.a == x && b.b == xn) && !(b.a == xn && b.b == x) && !(b.a == y && b.b == yn) && !(b.a == yn && b.b == y))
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
        // (A sulfine drawn in one line states nothing: that is how one is drawn whose
        // configuration is open.)
        let one_each = g.adj[x].len() == 2 && g.adj[y].len() == 2;
        return (one_each || sulfine).then_some(UNDEFINED);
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
            // (A cumulene's substituents are at its two end atoms.)
            let (a, b) = cumulene_ends(d, a, b);
            let inner = |d: &Doc, x: usize| d.bonds.iter().filter(|y| y.order == 2 && (y.a == x || y.b == x)).count() > 1;
            // The single plain bonds at one end that a wavy line may be drawn on.
            let free = |d: &Doc, end: usize, in_ring: bool| -> (usize, Vec<usize>) {
                let all: Vec<usize> = (0..d.bonds.len())
                    .filter(|&k| k != bi && (d.bonds[k].a == end || d.bonds[k].b == end) && !(d.bonds[k].order == 2 && (inner(d, d.bonds[k].a) || inner(d, d.bonds[k].b))))
                    .collect();
                let ok = all
                    .iter()
                    .copied()
                    .filter(|&k| {
                        let s = if d.bonds[k].a == end { d.bonds[k].b } else { d.bonds[k].a };
                        d.bonds[k].order == 1
                            && d.bonds[k].stereo == Stereo::None
                            && (in_ring || !(ring_bonds.contains(&bi) && ring_bonds.contains(&k)))
                            && !d.bonds.iter().any(|x| (x.a == s || x.b == s) && matches!(x.stereo, Stereo::Wedge | Stereo::Hash))
                            && !d.bonds.iter().enumerate().any(|(j, x)| {
                                (x.a == s || x.b == s) && stereo.contains(&j) && j != bi && !(pass == 1 && todo.contains(&j))
                            })
                    })
                    .collect();
                (all.len(), ok)
            };
            let (na, mut fa) = free(d, a, false);
            let (nb, mut fb) = free(d, b, false);
            // A ring atom with no substituent has only its ring bond to carry the wavy line.
            if fa.is_empty() && fb.is_empty() && ring_bonds.contains(&bi) {
                fa = free(d, a, true).1;
                fb = free(d, b, true).1;
                fa.truncate(1);
                fb.truncate(1);
            }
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

/// The two end atoms of the run of cumulated double bonds that the bond between `a` and `b` is
/// part of; `a` and `b` themselves for a double bond on its own.
fn cumulene_ends(d: &Doc, a: usize, b: usize) -> (usize, usize) {
    let walk = |mut prev: usize, mut at: usize| {
        for _ in 0..d.atoms.len() {
            let next = d.bonds.iter().filter(|x| x.order == 2 && (x.a == at || x.b == at)).map(|x| x.other(at)).find(|&n| n != prev);
            match next {
                Some(n) => (prev, at) = (at, n),
                None => break,
            }
        }
        at
    };
    (walk(b, a), walk(a, b))
}

/// Take away what makes the double bond between `a` and `b` of unspecified configuration, so that
/// its layout states E or Z; the other double bonds that the same wavy bonds spoke for are marked
/// again.
pub fn define_double_bond(d: &mut Doc, a: usize, b: usize) {
    let (ea, eb) = cumulene_ends(d, a, b);
    if (ea, eb) != (a, b) {
        for x in d.bonds.iter_mut() {
            if x.stereo == Stereo::Wavy && x.order == 1 && [ea, eb].iter().any(|&e| x.a == e || x.b == e) {
                x.stereo = Stereo::None;
            }
        }
        return;
    }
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
