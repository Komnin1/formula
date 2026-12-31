//! Stereodescriptors by the Cahn–Ingold–Prelog (CIP) rules, worked out from the drawing:
//! R/S (r/s) for stereocentres drawn with a wedged or hashed bond, E/Z for double bonds.
//!
//! This module reads what the drawing says of each centre and each double bond; the order of
//! the groups on them, by all five rules, is worked out in `digraph`.

use crate::chem;
use crate::digraph::{self, Shape, Skeleton};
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
    /// The axes of chirality with M or P (m, p): the atoms from one end to the other, of a run
    /// of an even number of double bonds or of the bond between two rings.
    pub axes: Vec<(Vec<usize>, char)>,
}

impl Descriptors {
    pub fn count(&self) -> usize {
        self.centres.len() + self.bonds.len() + self.axes.len()
    }
    /// Every letter there is.
    pub fn all(&self) -> impl Iterator<Item = &char> {
        self.centres.values().chain(self.bonds.values()).chain(self.axes.iter().map(|x| &x.1))
    }
    /// The letter of the axis that has these two end atoms.
    pub fn axis(&self, run: &[usize]) -> Option<char> {
        let (a, b) = (run[0], run[run.len() - 1]);
        self.axes.iter().find(|x| (x.0[0], x.0[x.0.len() - 1]) == (a, b) || (x.0[x.0.len() - 1], x.0[0]) == (a, b)).map(|x| x.1)
    }
    pub fn bond(&self, a: usize, b: usize) -> Option<char> {
        self.bonds.get(&(a.min(b), a.max(b))).copied()
    }
}

/// Whether a letter is that of a stereocentre: R, S, or r and s where it is pseudoasymmetric.
pub fn is_centre(c: char) -> bool {
    matches!(c, 'R' | 'S' | 'r' | 's')
}

/// Whether a letter states the configuration of a double bond: E, Z, or the two that stand for
/// "seqCis" and "seqTrans".
pub fn is_double(c: char) -> bool {
    matches!(c, 'E' | 'Z' | digraph::SEQ_CIS | digraph::SEQ_TRANS)
}

/// Whether a letter is that of an axis of chirality: M, P, or m and p where it is
/// pseudoasymmetric (P-92.1.2.2.1).
pub fn is_axis(c: char) -> bool {
    matches!(c, 'M' | 'P' | 'm' | 'p')
}

/// The letter of an axis that a name states in the older way, by R or S (P-93.4.2.2: Ra is M,
/// Sa is P).
pub fn axis_letter(c: char) -> char {
    match c {
        'R' => 'M',
        'S' => 'P',
        'r' => 'm',
        's' => 'p',
        c => c,
    }
}

/// A descriptor as a name writes it.
pub fn written(c: char) -> String {
    match c {
        digraph::SEQ_CIS => "seqCis".into(),
        digraph::SEQ_TRANS => "seqTrans".into(),
        c => c.to_string(),
    }
}

/// One item of a descriptor group cut into its locant and its letter: "2R", "4as", "1seqCis",
/// "1′\u{39e}". None where it ends in no descriptor.
pub fn split_item(item: &str) -> Option<(&str, char)> {
    for (w, c) in [("seqCis", digraph::SEQ_CIS), ("seqTrans", digraph::SEQ_TRANS), ("seqcis", 'Z'), ("seqtrans", 'E')] {
        if let Some(loc) = item.strip_suffix(w) {
            return Some((loc, c));
        }
    }
    // The older descriptors of an axis: "Ra", "1Sa", "aR".
    for (w, c) in [("Ra", 'M'), ("Sa", 'P'), ("R\u{2090}", 'M'), ("S\u{2090}", 'P')] {
        if let Some(loc) = item.strip_suffix(w) {
            return Some((loc, c));
        }
    }
    match item {
        "aR" => return Some(("", 'M')),
        "aS" => return Some(("", 'P')),
        _ => {}
    }
    let letter = item.chars().last()?;
    let loc = &item[..item.len() - letter.len_utf8()];
    match letter {
        '\u{3be}' => Some((loc, UNDEFINED)),
        UNDEFINED | 'R' | 'S' | 'r' | 's' | 'E' | 'Z' | 'M' | 'P' => Some((loc, letter)),
        // (Not without a locant: "(m)-", "(p)-" are the places on a ring.)
        'm' | 'p' if !loc.is_empty() => Some((loc, letter)),
        _ => None,
    }
}

/// Whether a stated letter is the one found. Many authors write R and S for a pseudoasymmetric
/// centre too, and a name typed in small letters has r and s for any.
pub fn agrees(stated: char, found: char) -> bool {
    stated == found || usual(stated) == usual(found)
}

/// The letter most authors would write: R and S for r and s, Z and E for "seqCis" and
/// "seqTrans".
pub fn usual(c: char) -> char {
    match c {
        'r' => 'R',
        's' => 'S',
        'm' => 'M',
        'p' => 'P',
        digraph::SEQ_CIS => 'Z',
        digraph::SEQ_TRANS => 'E',
        c => c,
    }
}

/// The order of descriptors where the lower locant is open (P-31.1.4.3.4): R, Z, M and r come
/// before S, E, P and s.
pub fn rank(c: char) -> u32 {
    match c {
        'R' | 'Z' | 'M' => 0,
        'r' | 'm' | digraph::SEQ_CIS => 1,
        'S' | 'E' | 'P' => 2,
        's' | 'p' | digraph::SEQ_TRANS => 3,
        _ => 4,
    }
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

thread_local! {
    /// The charges that rings of the compound being named have in common, by the place of the
    /// atom they are drawn on.
    static RING_CHARGES: std::cell::RefCell<Vec<((u32, u32), i8)>> = const { std::cell::RefCell::new(Vec::new()) };
}

/// Runs `f` with these charges on rings kept in mind.
pub fn with_ring_charges<T>(list: Vec<((u32, u32), i8)>, f: impl FnOnce() -> T) -> T {
    struct Back(Vec<((u32, u32), i8)>);
    impl Drop for Back {
        fn drop(&mut self) {
            RING_CHARGES.with(|l| *l.borrow_mut() = std::mem::take(&mut self.0));
        }
    }
    let _back = Back(RING_CHARGES.with(|l| std::mem::replace(&mut *l.borrow_mut(), list)));
    f()
}

/// Runs `f` for another structure than the one being named.
pub fn without_ring_charges<T>(f: impl FnOnce() -> T) -> T {
    match RING_CHARGES.with(|l| l.borrow().is_empty()) {
        true => f(),
        false => with_ring_charges(Vec::new(), f),
    }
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
pub fn mass_rank(el: u8, isotope: u16) -> u16 {
    if isotope != 0 {
        return isotope * 2;
    }
    let w = crate::elements::ELEMENTS.get(el as usize).map_or(0.0, |e| e.mass);
    let r = w.round();
    (2.0 * r) as u16 + u16::from(w > r) - u16::from(w < r && r > 0.0)
}

/// How the branches that start at `a` and at `b`, both on `centre`, come in the CIP order:
/// Greater where the one at `a` comes first.
pub fn branch_order(d: &Doc, centre: usize, a: usize, b: usize) -> Ordering {
    Skeleton::new(d, &chem::aromatic_bonds(d)).compare(centre, a, b)
}

/// Every descriptor the drawing defines.
pub fn descriptors(d: &Doc) -> Descriptors {
    // The neutral drawing an ion is named through: a ring that has a charge in common keeps it
    // for the order of the groups.
    let charged = RING_CHARGES.with(|r| r.borrow().clone());
    if !charged.is_empty() {
        let mut told = d.clone();
        let mut any = false;
        for i in 0..d.atoms.len() {
            if d.atoms[i].charge != 0 || d.bonds.iter().any(|b| (b.a == i || b.b == i) && b.order != 1) {
                continue;
            }
            if let Some(c) = charged.iter().find(|c| c.0 == place_key(d.atoms[i].pos)) {
                told.atoms[i].charge = c.1;
                any = true;
            }
        }
        if any {
            return without_ring_charges(|| descriptors(&told));
        }
    }
    // The drawing the namer works on stands for one with hydrogen isotopes: the descriptors
    // are those of that one, for the atoms the two share.
    if let Some(full) = with_set_aside(d) {
        let n = d.atoms.len();
        let mut out = descriptors_of(&full);
        out.centres.retain(|&c, _| c < n);
        out.bonds.retain(|&(a, b), _| a < n && b < n);
        out.axes.retain(|x| x.0.iter().all(|&a| a < n));
        return out;
    }
    descriptors_of(d)
}

fn descriptors_of(d: &Doc) -> Descriptors {
    let mut out = Descriptors::default();
    let aro = chem::aromatic_bonds(d);
    let rings = chem::sssr(d);
    // What the drawing says of each unit, before any order of the groups on it.
    let mut units: Vec<Shape> = Vec::new();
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
    let g = Around::new(d);
    let mut ends: Vec<usize> = Vec::new();
    for &c in &centres {
        match centre_shape(d, &g, c, &z_of) {
            Some(u) => units.push(u),
            None => ends.push(c),
        }
    }
    // Axes of chirality: a wedged or hashed bond with its narrow end at an end of the axis.
    let mut axes: Vec<(Vec<usize>, usize)> = Vec::new();
    for &e in &ends {
        let Some(run) = axis_at(d, &g, &rings, &aro, e, false) else { continue };
        if axes.iter().any(|x| x.0[0] == run[0]) {
            continue;
        }
        if let Some(u) = axis_shape(d, &g, &run, &z_of) {
            units.push(u);
            axes.push((run, units.len() - 1));
        }
    }
    // Double bonds outside small rings.
    let (mut small, mut large): (Vec<usize>, Vec<usize>) = (Vec::new(), Vec::new());
    for (bi, b) in d.bonds.iter().enumerate() {
        if b.order != 2 || aro.contains(&bi) {
            continue;
        }
        // (The "Z" of one that its ring holds is not cited by itself.)
        let around = holding_rings(d, &rings, &aro, bi);
        if in_small_ring(d, &rings, bi) || !around.is_empty() && !around.iter().all(|r| drawn_across(d, &g, r, b.a, b.b)) {
            small.push(bi);
            continue;
        }
        large.push(bi);
    }
    // A cumulene with an odd number of double bonds is planar and has E and Z forms like one
    // double bond (P-93.4.2.3). The descriptor is kept at the end bond whose end atom comes first.
    let doubles = |a: usize| g.adj[a].iter().filter(|n| n.1 == 2).map(|n| n.0).collect::<Vec<usize>>();
    let mut runs: Vec<(Vec<usize>, Option<usize>)> = large.iter().map(|&bi| (vec![d.bonds[bi].a, d.bonds[bi].b], Some(bi))).collect();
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
        // (Not one held in a small ring; it may lie in a large one, or end on a ring.)
        let held = path.windows(2).any(|w| rings.iter().any(|r| r.len() < 10 && r.contains(&w[0]) && r.contains(&w[1])));
        if path.len() % 2 != 0 || path.len() < 4 || doubles(cn).len() != 1 || cn < c0 || held || path.iter().any(|&a| d.atoms[a].el != 6) {
            continue;
        }
        runs.push((path, None));
    }
    let drawn: Vec<Drawn> = runs.iter().map(|(run, _)| double_bond_drawn(d, &g, run)).collect();
    let unit_of: Vec<Option<usize>> = runs
        .iter()
        .zip(&drawn)
        .map(|((run, _), x)| {
            let Drawn::Sides(near, far, same) = x else { return None };
            units.push(Shape::Plane { run: run.clone(), near: near.clone(), far: far.clone(), same: *same });
            Some(units.len() - 1)
        })
        .collect();
    if units.is_empty() && drawn.iter().all(|x| matches!(x, Drawn::Nothing)) && (small.is_empty() || large.is_empty()) {
        return out;
    }
    let s = Skeleton::new(d, &aro);
    for u in 0..units.len() {
        if let Shape::Centre { at, .. } = &units[u] {
            if let Some(c) = digraph::descriptor(&s, &units, u) {
                out.centres.insert(*at, c);
            }
        }
    }
    for (run, u) in axes {
        if let Some(c) = digraph::descriptor(&s, &units, u) {
            out.axes.push((run, c));
        }
    }
    // The two bridgeheads of a small bridged system hold each other in place: where neither is
    // anything but the other's mirror image, there is one form only and nothing to cite
    // ("bicyclo[2.2.1]heptane").
    let mut held: Vec<usize> = out.centres.iter().filter(|x| matches!(x.1, 'r' | 's')).map(|x| *x.0).collect();
    held.sort();
    for (k, &a) in held.iter().enumerate() {
        for &b in &held[k + 1..] {
            if crate::formats::small_bridges(d, a, b).is_some() {
                out.centres.remove(&a);
                out.centres.remove(&b);
            }
        }
    }
    let mut cited: Vec<usize> = Vec::new();
    for (k, (run, bi)) in runs.iter().enumerate() {
        let (x, y) = (run[0], run[run.len() - 1]);
        let key = (x.min(run[1]), x.max(run[1]));
        let has_first = |end: usize, next: usize| s.first_ligand(&units, end, next).is_some();
        let desc = match (&drawn[k], unit_of[k]) {
            (_, Some(u)) => digraph::descriptor(&s, &units, u),
            (Drawn::Open(bare_x, bare_y), _) => ((*bare_x || has_first(x, run[1])) && (*bare_y || has_first(y, run[run.len() - 2]))).then_some(UNDEFINED),
            _ => None,
        };
        if let Some(c) = desc {
            out.bonds.insert(key, c);
            if let Some(bi) = bi {
                if rings.iter().any(|r| r.contains(&x) && r.contains(&y)) {
                    cited.push(*bi);
                }
            }
        }
    }
    // Double bonds left open that have two forms only by one another: 1,4-diethylidenecyclohexane.
    // Drawn as anything they show whether they are such.
    let tied: Vec<(usize, Vec<usize>, Vec<usize>)> = (0..runs.len())
        .filter(|&k| matches!(drawn[k], Drawn::Open(false, false)) && out.bond(runs[k].0[0], runs[k].0[1]).is_none())
        .filter_map(|k| run_ends(&g, &runs[k].0).map(|(near, far)| (k, near, far)))
        .collect();
    if (2..=6).contains(&tied.len()) {
        for round in 0..3usize {
            let mut trial = units.clone();
            for (i, (k, near, far)) in tied.iter().enumerate() {
                trial.push(Shape::Plane { run: runs[*k].0.clone(), near: near.clone(), far: far.clone(), same: round == 0 || i % 2 == round % 2 });
            }
            for (i, (k, ..)) in tied.iter().enumerate() {
                if digraph::descriptor(&s, &trial, units.len() + i).is_some() {
                    let (a, b) = (runs[*k].0[0], runs[*k].0[1]);
                    out.bonds.insert((a.min(b), a.max(b)), UNDEFINED);
                }
            }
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
            // (Beside aromatic rings only those of the larger ring itself: "(5Z,11E)-dibenzo
            // [a,e][8]annulene".)
            if aromatic_sys(sy) && in_small_ring(d, &rings, bi) || !cited.iter().any(|&c| sys_of_bond(c) == Some(sy)) {
                continue;
            }
            let (x, y) = (d.bonds[bi].a, d.bonds[bi].b);
            if [x, y].iter().any(|&e| g.adj[e].iter().filter(|n| n.1 >= 2).count() > 1) {
                continue;
            }
            let Some(r) = rings.iter().filter(|r| r.contains(&x) && r.contains(&y)).min_by_key(|r| r.len()) else { continue };
            let (Some((tx, _)), Some((ty, _))) = (s.first_ligand(&units, x, y), s.first_ligand(&units, y, x)) else { continue };
            let desc = if r.contains(&tx) == r.contains(&ty) { 'Z' } else { 'E' };
            out.bonds.insert((x.min(y), x.max(y)), desc);
        }
    }
    out
}

/// The bonds and hydrogen atoms around each atom, as they are drawn.
struct Around {
    adj: Vec<Vec<(usize, u8)>>,
    h: Vec<u8>,
}

/// The hydrogens of an atom that are not drawn. Tin and lead with three groups and nothing said of
/// a hydrogen are taken by the names as the hydride: "(R)-butyl(methyl)(phenyl)stannane".
pub fn hydrogens(d: &Doc, i: usize) -> u8 {
    let a = &d.atoms[i];
    if matches!(a.el, 50 | 82) && a.hydrogens.is_none() && a.charge == 0 && a.radical == 0 && a.label.is_none() {
        let on: Vec<&crate::doc::Bond> = d.bonds.iter().filter(|b| b.a == i || b.b == i).collect();
        if on.len() == 3 && on.iter().all(|b| b.order == 1 && !(crate::doc::is_metal_el(d.atoms[b.other(i)].el) && !matches!(d.atoms[b.other(i)].el, 50 | 82))) {
            return 1;
        }
    }
    d.implicit_h(i).max(0) as u8
}

impl Around {
    fn new(d: &Doc) -> Around {
        let mut adj = vec![Vec::new(); d.atoms.len()];
        for b in &d.bonds {
            let o = b.order.clamp(1, 3);
            adj[b.a].push((b.b, o));
            adj[b.b].push((b.a, o));
        }
        let h = (0..d.atoms.len()).map(|i| hydrogens(d, i)).collect();
        Around { adj, h }
    }
}

/// Whether an atom of the sulfur or phosphorus group is a tetrahedral centre by its bonds: four
/// groups on it, a double bond to one counted as a single bond, or three and a lone pair, which
/// goes last (P-93.2.3, P-93.2.4, P-93.3.3.2: phosphane oxides, phosphates, sulfoxides,
/// sulfinates, phosphanes). Some(true) where it has the lone pair.
pub fn hetero_centre(d: &Doc, c: usize) -> Option<bool> {
    let el = d.atoms[c].el;
    let (sulfur, phosphorus) = (matches!(el, 16 | 34 | 52), matches!(el, 15 | 33 | 51));
    if !sulfur && !phosphorus {
        return None;
    }
    let on: Vec<(usize, u8)> = d.bonds.iter().filter(|b| b.a == c || b.b == c).map(|b| (b.other(c), b.order)).collect();
    let h = d.implicit_h(c).max(0) as usize;
    if on.iter().any(|x| !(1..=2).contains(&x.1)) || !on.iter().any(|x| x.1 == 1) || h > 1 {
        return None;
    }
    let (sum, charge) = (on.iter().map(|x| x.1 as i32).sum::<i32>() + h as i32, d.atoms[c].charge as i32);
    // The oxygens of an acid change places: P(=O)(OH) has no configuration of its own.
    let ends = |x: usize| d.neighbors(x).len() == 1;
    let open = on.iter().any(|x| x.1 == 2 && ends(x.0) && on.iter().any(|y| y.1 == 1 && ends(y.0) && d.atoms[y.0].el == d.atoms[x.0].el && d.atoms[y.0].isotope == d.atoms[x.0].isotope && matches!(d.atoms[y.0].el, 8 | 16 | 34)));
    if open {
        return None;
    }
    match on.len() + h {
        4 if phosphorus => Some(false),
        4 if sum > 4 || charge > 0 => Some(false),
        3 if h == 0 && sulfur && sum - charge == if charge > 0 { 2 } else { 4 } => Some(true),
        3 if h == 0 && phosphorus && sum == 3 && charge == 0 => Some(true),
        _ => None,
    }
}

/// Whether an atom may be a centre that a name is built on without giving it a locant: sulfur,
/// phosphorus and their kin, silicon, germanium, tin and lead ("(R)-ethyl(methyl)phenylsilane").
pub fn own_centre(d: &Doc, c: usize) -> bool {
    hetero_centre(d, c).is_some() || matches!(d.atoms[c].el, 14 | 32 | 50 | 82)
}

/// An atom with four groups, one of them on a wedged or hashed bond, as a unit: which way its
/// groups are arranged.
fn centre_shape(d: &Doc, g: &Around, c: usize, z_of: &HashMap<(usize, usize), f32>) -> Option<Shape> {
    let nbs: Vec<usize> = g.adj[c].iter().map(|x| x.0).collect();
    let h = g.h[c] as usize;
    let hetero = hetero_centre(d, c);
    if hetero.is_none() && (nbs.len() + h != 4 || h > 1 || g.adj[c].iter().any(|x| x.1 != 1) || matches!(d.atoms[c].el, 15 | 16 | 33 | 34 | 51 | 52)) {
        return None;
    }
    let pair = hetero == Some(true);
    // Neighbour vectors: x right, y up, z towards the viewer for a wedge.
    let p = d.atoms[c].pos;
    let mut ligands = [if pair { digraph::LONE_PAIR } else { digraph::HYDROGEN }; 4];
    let mut at = [[0.0f32; 3]; 4];
    for (k, &n) in nbs.iter().enumerate() {
        let v = d.atoms[n].pos - p;
        let len = v.length().max(1e-3);
        ligands[k] = n;
        at[k] = [v.x / len, -v.y / len, z_of.get(&(c, n)).copied().unwrap_or(0.0)];
    }
    if h == 1 || pair {
        // The hydrogen, or a lone pair, points away from the other three: opposite their sum, in the plane and
        // out of it alike, so that the sense of the three drawn bonds alone decides and a wedge
        // drawn between two plain bonds reads as surely as one drawn apart from them.
        at[3] = [0, 1, 2].map(|x| -(at[0][x] + at[1][x] + at[2][x]));
    }
    let sub = |a: [f32; 3], b: [f32; 3]| [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
    let (a, b, cc) = (sub(at[0], at[3]), sub(at[1], at[3]), sub(at[2], at[3]));
    let det = a[0] * (b[1] * cc[2] - b[2] * cc[1]) - a[1] * (b[0] * cc[2] - b[2] * cc[0]) + a[2] * (b[0] * cc[1] - b[1] * cc[0]);
    (det.abs() >= 1e-4).then_some(Shape::Centre { at: c, ligands, clockwise: det < 0.0 })
}

/// How the groups on each centre are arranged, whatever its letter: looked at with the last one
/// away from the viewer, whether the first three run clockwise.
pub fn arrangement(d: &Doc) -> HashMap<usize, ([usize; 4], bool)> {
    let mut z_of: HashMap<(usize, usize), f32> = HashMap::new();
    for b in &d.bonds {
        match b.stereo {
            Stereo::Wedge => z_of.insert((b.a, b.b), 1.0),
            Stereo::Hash => z_of.insert((b.a, b.b), -1.0),
            _ => None,
        };
    }
    let g = Around::new(d);
    let at: HashSet<usize> = z_of.keys().map(|k| k.0).collect();
    at.into_iter()
        .filter_map(|c| match centre_shape(d, &g, c, &z_of)? {
            Shape::Centre { ligands, clockwise, .. } => Some((c, (ligands, clockwise))),
            _ => None,
        })
        .collect()
}

/// Whether two arrangements of the same four groups are the same one.
pub fn same_arrangement(a: &([usize; 4], bool), b: &([usize; 4], bool)) -> bool {
    let mut v = b.0;
    let mut odd = false;
    for i in 0..4 {
        let Some(j) = (i..4).find(|&j| v[j] == a.0[i]) else { return false };
        if j != i {
            v.swap(i, j);
            odd = !odd;
        }
    }
    a.1 == (b.1 ^ odd)
}

/// Whether a second drawing of a structure says of its centres and double bonds all that the first
/// one says. It may say more.
pub fn still_says(was: &Doc, now: &Doc) -> bool {
    let (centres, now_centres) = (arrangement(was), arrangement(now));
    let (said, now_said) = (descriptors(was), descriptors(now));
    centres.iter().all(|(c, x)| now_centres.get(c).is_some_and(|y| same_arrangement(x, y)))
        && said.bonds.iter().all(|(b, l)| *l == UNDEFINED || now_said.bonds.get(b) == Some(l))
        && said.axes.iter().all(|x| now_said.axes.contains(x))
}

/// Marks in a second drawing of a structure the double bonds whose configuration the first one
/// left open, where the second would state one.
pub fn keep_open(was: &Doc, now: &mut Doc) {
    let said = descriptors(was);
    if !said.bonds.values().any(|l| *l == UNDEFINED) {
        return;
    }
    let states = descriptors(now);
    let open: Vec<usize> = (0..now.bonds.len())
        .filter(|&k| {
            let (a, b) = (now.bonds[k].a, now.bonds[k].b);
            said.bond(a, b) == Some(UNDEFINED) && states.bond(a, b).is_some_and(|l| l != UNDEFINED)
        })
        .collect();
    mark_undefined(now, &open);
}

/// The groups on the two ends of a double bond or of a run of them: one or two atoms on each,
/// with a hydrogen that is not drawn. None where an end has other than two.
fn run_ends(g: &Around, run: &[usize]) -> Option<(Vec<usize>, Vec<usize>)> {
    let groups = |end: usize, other: usize| -> Option<Vec<usize>> {
        let mut v: Vec<usize> = g.adj[end].iter().map(|n| n.0).filter(|&n| n != other).collect();
        match (v.len(), g.h[end]) {
            (1, 0) | (2, 0) => {}
            (1, _) => v.push(digraph::HYDROGEN),
            _ => return None,
        }
        Some(v)
    };
    Some((groups(run[0], run[1])?, groups(run[run.len() - 1], run[run.len() - 2])?))
}

/// The axis of chirality that ends at an atom, from its end with the lower place in the drawing
/// to the other: a run of an even number of cumulated double bonds (P-93.4.2.2), or the bond
/// between two aromatic rings with groups beside it on both (P-93.5.7.1); `hindered` asks for
/// three such groups, which keep the rings from turning past each other.
fn axis_at(d: &Doc, g: &Around, rings: &[Vec<usize>], aro: &HashSet<usize>, end: usize, hindered: bool) -> Option<Vec<usize>> {
    let small = |a: usize, b: usize, n: usize| rings.iter().any(|r| r.len() < n && r.contains(&a) && r.contains(&b));
    let doubles = |a: usize| g.adj[a].iter().filter(|n| n.1 == 2).map(|n| n.0).collect::<Vec<usize>>();
    let run = if doubles(end).len() == 1 && doubles(doubles(end)[0]).len() == 2 {
        let mut path = vec![end, doubles(end)[0]];
        while path.len() <= d.atoms.len() {
            let (last, prev) = (path[path.len() - 1], path[path.len() - 2]);
            let on = doubles(last);
            let Some(&next) = on.iter().find(|&&n| n != prev).filter(|_| on.len() == 2) else { break };
            path.push(next);
        }
        if path.len() % 2 == 0 || path.iter().any(|&a| d.atoms[a].el != 6) || path.windows(2).any(|w| small(w[0], w[1], 9)) {
            return None;
        }
        path
    } else {
        // An atom of an aromatic ring with one bond out of it.
        let out_of = |a: usize| -> Option<usize> {
            let on: Vec<(usize, usize)> = d.bonds.iter().enumerate().filter(|(_, b)| b.a == a || b.b == a).map(|(bi, b)| (bi, b.other(a))).collect();
            let out: Vec<usize> = on.iter().filter(|x| !aro.contains(&x.0)).map(|x| x.1).collect();
            (on.len() == 3 && out.len() == 1).then(|| out[0])
        };
        let other = out_of(end)?;
        if out_of(other) != Some(end) || small(end, other, 6) {
            return None;
        }
        let beside = |x: usize, y: usize| g.adj[x].iter().filter(|n| n.0 != y && g.adj[n.0].len() >= 3).count();
        let (m, k) = (beside(end, other), beside(other, end));
        if m == 0 || k == 0 || hindered && m + k < 3 {
            return None;
        }
        vec![end, other]
    };
    run_ends(g, &run)?;
    Some(if run[0] < run[run.len() - 1] { run } else { run.into_iter().rev().collect() })
}

/// The axes of chirality a compound can have, drawn or not. Two rings with one group each beside
/// the bond between them turn past each other, so `hindered` leaves those out; a name that
/// states the configuration of such a pair is taken at its word.
pub fn possible_axes(d: &Doc, hindered: bool) -> Vec<Vec<usize>> {
    let (g, rings, aro) = (Around::new(d), chem::sssr(d), chem::aromatic_bonds(d));
    (0..d.atoms.len()).filter_map(|a| axis_at(d, &g, &rings, &aro, a, hindered).filter(|r| r[0] == a)).collect()
}

/// How an axis is drawn: the groups on one end lie in the plane of the drawing, one on the
/// other end is on a wedged or hashed bond.
fn axis_shape(d: &Doc, g: &Around, run: &[usize], z_of: &HashMap<(usize, usize), f32>) -> Option<Shape> {
    let (near, far) = run_ends(g, run)?;
    // From the second group of an end to the first: x right, y up, z towards the viewer.
    let across = |end: usize, v: &[usize]| -> [f32; 3] {
        let at = |x: Option<&usize>| match x {
            Some(&x) if x != digraph::HYDROGEN => {
                let p = d.atoms[x].pos - d.atoms[end].pos;
                let len = p.length().max(1e-3);
                [p.x / len, -p.y / len, z_of.get(&(end, x)).copied().unwrap_or(0.0)]
            }
            _ => [0.0; 3],
        };
        let (a, b) = (at(v.first()), at(v.get(1)));
        [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
    };
    let (first, last) = (run[0], run[run.len() - 1]);
    let (n, f) = (across(first, &near), across(last, &far));
    let along = d.atoms[last].pos - d.atoms[first].pos;
    let len = along.length().max(1e-3);
    let u = [along.x / len, -along.y / len];
    // Seen along the axis from the first end, whether the way from its first group to that of
    // the other end is clockwise.
    let turn = (n[1] * f[2] - n[2] * f[1]) * u[0] + (n[2] * f[0] - n[0] * f[2]) * u[1];
    (turn.abs() >= 0.1).then(|| Shape::Axis { run: run.to_vec(), near, far, clockwise: turn > 0.0 })
}

/// Draw an axis so that it has the letter stated: one bond at one of its ends as a wedge or a
/// hashed bond, for two rings the bond to an atom beside the axis that carries a group.
pub fn draw_axis(d: &mut Doc, run: &[usize], letter: char) -> bool {
    let is = |d: &Doc| descriptors(d).axis(run).is_some_and(|c| agrees(letter, c));
    if is(d) {
        return true;
    }
    let ends = [(run[0], run[1]), (run[run.len() - 1], run[run.len() - 2])];
    // One that is drawn is turned over.
    let drawn: Vec<usize> = (0..d.bonds.len()).filter(|&bi| matches!(d.bonds[bi].stereo, Stereo::Wedge | Stereo::Hash) && ends.iter().any(|e| e.0 == d.bonds[bi].a)).collect();
    if !drawn.is_empty() {
        let before = d.clone();
        for bi in drawn {
            d.bonds[bi].stereo = if matches!(d.bonds[bi].stereo, Stereo::Wedge) { Stereo::Hash } else { Stereo::Wedge };
        }
        if is(d) {
            return true;
        }
        *d = before;
        return false;
    }
    let before = d.clone();
    if [Stereo::Wedge, Stereo::Hash].into_iter().any(|mark| axis_wedge(d, run, mark) && is(d)) {
        return true;
    }
    *d = before;
    false
}

/// Draw the bond of an axis that shows its configuration as a wedge or a hashed bond, whatever
/// letter that gives. False where it has no bond to draw so.
pub fn axis_wedge(d: &mut Doc, run: &[usize], mark: Stereo) -> bool {
    let ends = [(run[0], run[1]), (run[run.len() - 1], run[run.len() - 2])];
    if let Some(b) = d.bonds.iter_mut().find(|b| matches!(b.stereo, Stereo::Wedge | Stereo::Hash) && ends.iter().any(|e| e.0 == b.a)) {
        b.stereo = mark;
        return true;
    }
    let rings = chem::sssr(d);
    let size: Vec<usize> = (0..d.atoms.len()).map(|i| d.neighbors(i).len()).collect();
    let pick = (0..d.bonds.len())
        .filter_map(|bi| {
            let b = &d.bonds[bi];
            let &(end, _) = ends.iter().find(|e| (b.a == e.0 || b.b == e.0) && b.other(e.0) != e.1)?;
            let x = b.other(end);
            (b.order == 1 && matches!(b.stereo, Stereo::None)).then_some((bi, end, x))
        })
        .min_by_key(|&(bi, end, x)| if run.len() == 2 { (size[x] < 3, 0, bi) } else { (rings.iter().any(|r| r.contains(&end) && r.contains(&x)), size[x], bi) });
    let Some((bi, end, x)) = pick else { return false };
    d.bonds[bi].a = end;
    d.bonds[bi].b = x;
    d.bonds[bi].stereo = mark;
    true
}

/// What a drawing says of the configuration of a double bond.
enum Drawn {
    /// Nothing: no unit, or one drawn in a way that shows neither form nor that it is open.
    Nothing,
    /// Of unspecified configuration, if its ends have two configurations: a wavy bond, or an
    /// NH end (true for that end) whose hydrogen is not drawn.
    Open(bool, bool),
    /// The groups on its two ends, and whether the first ones are on the same side.
    Sides(Vec<usize>, Vec<usize>, bool),
}

/// Whether a double bond is in a ring of three to seven members, which holds it in one
/// configuration, so no name cites it (P-93.5.1.4.1).
fn in_small_ring(d: &Doc, rings: &[Vec<usize>], bi: usize) -> bool {
    let b = &d.bonds[bi];
    rings.iter().any(|r| r.len() < 8 && r.contains(&b.a) && r.contains(&b.b))
}

/// The smallest rings of a double bond whose "Z" is not cited, though its ring could hold the
/// "E" form too; none for any other bond. These are an eight-membered ring with several double
/// bonds ("(Z)-cyclooctene", but "cycloocta-1,3,5,7-tetraene", P-91.2.2) and a bridged or fused
/// system up to bicyclo[3.3.3]undecane (P-93.5.2.3). A bond drawn with its ring on two sides is
/// cited: "(1Z,5E)-cycloocta-1,5-diene", "(4E)-bicyclo[6.1.0]non-4-ene".
fn holding_rings<'a>(d: &Doc, rings: &'a [Vec<usize>], aro: &HashSet<usize>, bi: usize) -> Vec<&'a Vec<usize>> {
    let b = &d.bonds[bi];
    let around: Vec<&Vec<usize>> = rings.iter().filter(|r| r.contains(&b.a) && r.contains(&b.b)).collect();
    let doubles = |r: &Vec<usize>| d.bonds.iter().enumerate().filter(|(i, x)| x.order == 2 && !aro.contains(i) && r.contains(&x.a) && r.contains(&x.b)).count();
    let eight: Vec<&Vec<usize>> = around.iter().copied().filter(|r| r.len() == 8 && doubles(r) > 1).collect();
    if !eight.is_empty() {
        return eight;
    }
    let shares = |r: &Vec<usize>, q: &Vec<usize>| r.iter().filter(|a| q.contains(a)).count();
    let tight = around.iter().all(|&r| {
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
    let least = around.iter().map(|r| r.len()).min().unwrap_or(0);
    if tight { around.into_iter().filter(|r| r.len() == least).collect() } else { Vec::new() }
}

/// The double bonds that have no descriptor as they are drawn, but have one once their ring
/// stands on two sides of them: "(1Z,5E)-cycloocta-1,5-diene",
/// "[(4E)-bicyclo[6.1.0]non-4-en-9-yl]methanol".
pub fn held_double_bonds(d: &Doc) -> Vec<(usize, usize)> {
    let (aro, rings) = (chem::aromatic_bonds(d), chem::sssr(d));
    let g = Around::new(d);
    (0..d.bonds.len())
        .filter(|&bi| d.bonds[bi].order == 2 && !aro.contains(&bi) && !in_small_ring(d, &rings, bi))
        .map(|bi| (holding_rings(d, &rings, &aro, bi), d.bonds[bi].a, d.bonds[bi].b))
        .filter(|(r, a, b)| !r.is_empty() && !r.iter().all(|r| drawn_across(d, &g, r, *a, *b)))
        .map(|(_, a, b)| (a.min(b), a.max(b)))
        .collect()
}

/// The double bonds, none of them aromatic, that are drawn trans in the smallest ring that holds
/// them, a ring of eight or more atoms.
pub fn trans_in_ring(d: &Doc) -> Vec<(usize, usize)> {
    let (aro, rings) = (chem::aromatic_bonds(d), chem::sssr(d));
    let g = Around::new(d);
    (0..d.bonds.len())
        .filter(|&bi| d.bonds[bi].order == 2 && !aro.contains(&bi) && !in_small_ring(d, &rings, bi))
        .filter_map(|bi| {
            let (a, b) = (d.bonds[bi].a, d.bonds[bi].b);
            let r = rings.iter().filter(|r| r.contains(&a) && r.contains(&b)).min_by_key(|r| r.len())?;
            drawn_across(d, &g, r, a, b).then_some((a.min(b), a.max(b)))
        })
        .collect()
}

/// Whether the ring `r` leaves its double bond a=b on two sides, as a trans double bond does.
fn drawn_across(d: &Doc, g: &Around, r: &[usize], a: usize, b: usize) -> bool {
    let axis = d.atoms[b].pos - d.atoms[a].pos;
    let side = |at: usize, other: usize| {
        let &(n, _) = g.adj[at].iter().find(|n| n.0 != other && r.contains(&n.0))?;
        let w = d.atoms[n].pos - d.atoms[at].pos;
        let sine = (axis.x * w.y - axis.y * w.x) / (axis.length() * w.length()).max(1e-6);
        (sine.abs() >= 0.1).then_some(sine > 0.0)
    };
    matches!((side(a, b), side(b, a)), (Some(x), Some(y)) if x != y)
}

/// A double bond, or a cumulene with an odd number of double bonds (P-93.4.2.3), as it is drawn.
fn double_bond_drawn(d: &Doc, g: &Around, run: &[usize]) -> Drawn {
    let (x, xn, y, yn) = (run[0], run[1], run[run.len() - 1], run[run.len() - 2]);
    let ends_known = |end: usize| matches!((g.adj[end].len(), g.h[end]), (2, 0) | (3, 0) | (2, _));
    // A nitrogen whose only other ligands are a hydrogen that is not drawn and its lone pair
    // still has two configurations (the pair counts as atomic number 0, P-93.4.2.1.3), but the
    // drawing does not say which: the bond is of unspecified configuration.
    let bare_nh = |end: usize| g.adj[end].len() == 1 && g.h[end] == 1 && matches!(d.atoms[end].el, 7 | 15 | 33) && d.atoms[end].charge == 0;
    // On a carbon the two forms change places too readily to be told apart, and the Blue Book
    // cites none there (the amidine of the P-93 example "(1S,3R)-3-amino-N-(3-amino-3-
    // iminopropyl)cyclopentane-1-carboxamide" has no descriptor): C=NH states nothing.
    let on_carbon = |n: usize, other: usize| bare_nh(n) && d.atoms[other].el == 6;
    if on_carbon(x, y) || on_carbon(y, x) {
        return Drawn::Nothing;
    }
    let cumulated = |e: usize| g.adj[e].iter().filter(|n| n.1 >= 2).count() > 1;
    if bare_nh(x) || bare_nh(y) {
        // (Nor is there anything to tell apart at a phosphorus with three other groups, or at a
        // sulfur with two others.)
        if three_bonded_sulfur(d, g, x) || three_bonded_sulfur(d, g, y) || xn == y && (cumulated(x) || cumulated(y)) || (!bare_nh(x) && !ends_known(x)) || (!bare_nh(y) && !ends_known(y)) {
            return Drawn::Nothing;
        }
        return Drawn::Open(bare_nh(x), bare_nh(y));
    }
    let Some((near, far)) = run_ends(g, run) else { return Drawn::Nothing };
    // Sulfur with three groups and a lone pair is a centre of its own, not the flat end of a
    // double bond: the S=N of a sulfinimidate or a sulfanimine has no E or Z (P-93.3.3.2).
    if [x, y].iter().any(|&e| three_bonded_sulfur(d, g, e)) {
        return Drawn::Nothing;
    }
    // A cumulated double bond has no E or Z of its own, however it is drawn: an azide, an
    // isocyanate, an allene (whose configuration, where it has one, is axial).
    // Not so a sulfine, R₂C=S=O: its sulfur keeps a lone pair, the group is bent, and the oxygen
    // stands on one side of the C=S bond or the other.
    let sulfine = xn == y && (is_sulfine(d, x, y) || is_sulfine(d, y, x));
    if xn == y && !sulfine && (cumulated(x) || cumulated(y)) {
        return Drawn::Nothing;
    }
    // A wavy bond next to the double bond says its configuration is not specified (ST-4.4 of the
    // IUPAC recommendations on the graphical representation of configuration).
    let wavy = d.bonds.iter().any(|b| {
        b.stereo == Stereo::Wavy && b.order == 1 && [x, y].iter().any(|&e| (b.a == e || b.b == e) && !(b.a == x && b.b == xn) && !(b.a == xn && b.b == x) && !(b.a == y && b.b == yn) && !(b.a == yn && b.b == y))
    });
    if wavy {
        return Drawn::Open(false, false);
    }
    let (px, py) = (d.atoms[x].pos, d.atoms[y].pos);
    let axis = py - px;
    // The side of the axis the first group of an end is on. Drawing the bond and its groups in
    // one line shows none: the sine of the angle is what counts, not the length of the bonds. A
    // cumulated double bond is in line by nature. Where one group is in line, the other tells.
    // (A group with no place of its own, set down on its atom, says nothing either way.)
    let side = |v: &[usize], from: egui::Pos2| -> Result<bool, bool> {
        let mut on_it = false;
        for (k, &n) in v.iter().enumerate().filter(|x| *x.1 != digraph::HYDROGEN) {
            let w = d.atoms[n].pos - from;
            if w.length() < 1e-3 {
                on_it = true;
                continue;
            }
            let c = axis.x * w.y - axis.y * w.x;
            if c.abs() / (axis.length() * w.length()).max(1e-6) >= 0.1 {
                return Ok((c > 0.0) ^ (k > 0));
            }
        }
        Err(on_it)
    };
    match (side(&near, px), side(&far, py)) {
        (Ok(a), Ok(b)) => Drawn::Sides(near, far, a == b),
        (Err(true), _) | (_, Err(true)) => Drawn::Nothing,
        // (Drawn in one line with the only group of an end it states nothing: that is how one is
        // drawn whose configuration is open, a sulfine too. A crowded layout may come out so.)
        _ if (g.adj[x].len() == 2 && g.adj[y].len() == 2) || sulfine || xn == y => Drawn::Open(false, false),
        _ => Drawn::Nothing,
    }
}

/// A sulfur, selenium or tellurium atom with one double and two single bonds, whose fourth place
/// a lone pair has.
fn three_bonded_sulfur(d: &Doc, g: &Around, e: usize) -> bool {
    matches!(d.atoms[e].el, 16 | 34 | 52) && d.atoms[e].charge == 0 && g.adj[e].len() == 3
}

/// The side of a double bond that the group `x` at its end `at` is on, as the configuration is read
/// from the drawing: the first group that is not in line with the bond tells its side, and the
/// other group of that end is opposite to it, wherever it stands.
pub fn drawn_side(d: &Doc, at: usize, other: usize, x: usize) -> Option<bool> {
    let axis = d.atoms[at.max(other)].pos - d.atoms[at.min(other)].pos;
    let groups: Vec<usize> = d.neighbors(at).into_iter().filter(|&n| n != other).collect();
    let place = groups.iter().position(|&n| n == x)?;
    groups.iter().enumerate().find_map(|(k, &n)| {
        let w = d.atoms[n].pos - d.atoms[at].pos;
        let sine = (axis.x * w.y - axis.y * w.x) / (axis.length() * w.length()).max(1e-6);
        (w.length() >= 1e-3 && sine.abs() >= 0.1).then_some((sine > 0.0) ^ (k > 0) ^ (place > 0))
    })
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

/// Set the groups at one end of a ring's double bond across the line of the bond: the ring atom
/// next to it, with the side groups it carries, and a side group with all that hangs on it. That
/// is how a trans double bond in a large ring is drawn, since the ring cannot be turned over.
/// With `bend`, the ring atom is set that far to one side instead: for one in line with the bond.
pub fn set_across(d: &mut Doc, keep: usize, end: usize, bend: Option<f32>) {
    let (pa, axis) = (d.atoms[keep].pos, d.atoms[end].pos - d.atoms[keep].pos);
    let len2 = axis.length_sq();
    if len2 < 1e-6 {
        return;
    }
    let foot = |p: egui::Pos2| pa + axis * ((p - pa).dot(axis) / len2);
    // What hangs on `x`, away from `from`; none where a ring leads back.
    let branch = |d: &Doc, x: usize, from: usize| -> Option<Vec<usize>> {
        let mut out = vec![x];
        let mut i = 0;
        while i < out.len() {
            for n in d.neighbors(out[i]) {
                if n == from {
                    if i > 0 {
                        return None;
                    }
                } else if !out.contains(&n) {
                    out.push(n);
                }
            }
            i += 1;
        }
        Some(out)
    };
    let mut places: Vec<(usize, egui::Pos2)> = Vec::new();
    for q in d.neighbors(end).into_iter().filter(|&q| q != keep) {
        let p = d.atoms[q].pos;
        if let Some(all) = branch(d, q, end) {
            if bend.is_none() {
                places.extend(all.into_iter().map(|u| {
                    let p = d.atoms[u].pos;
                    (u, p + (foot(p) - p) * 2.0)
                }));
            }
            continue;
        }
        let to = match bend {
            Some(k) => foot(p) + egui::vec2(-axis.y, axis.x) * k,
            None => p + (foot(p) - p) * 2.0,
        };
        places.push((q, to));
        for s in d.neighbors(q).into_iter().filter(|&s| s != end) {
            for u in branch(d, s, q).unwrap_or_default() {
                places.push((u, d.atoms[u].pos + (to - p)));
            }
        }
    }
    for (u, p) in places {
        d.atoms[u].pos = p;
    }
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

/// Whether an atom is an end of the run of cumulated double bonds that a double bond is part of.
pub fn ends_there(d: &Doc, bond: (usize, usize), a: usize) -> bool {
    let (x, y) = cumulene_ends(d, bond.0, bond.1);
    x == a || y == a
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
