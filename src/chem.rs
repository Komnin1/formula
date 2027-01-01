//! Chemistry: label formulas, molecular formula, masses, isotope pattern, rings,
//! aromaticity, 2D layout and structure clean-up.

use crate::doc::{BOND_LEN, Doc, rot};
use crate::elements;
use crate::labels::{self, Kind};
use egui::{Pos2, Vec2, pos2, vec2};
use std::collections::{BTreeMap, HashMap, HashSet, VecDeque};

pub type Formula = BTreeMap<u8, i32>;

/// Formula of a written label (hydrogens as written; D and T count as hydrogen).
pub fn label_formula(s: &str) -> Option<Formula> {
    label_formula_iso(s, false)
}

/// Same, with D and T kept as the isotopes ²H and ³H (`iso`), for masses.
pub fn label_formula_iso(s: &str, iso: bool) -> Option<Formula> {
    if labels::is_generic(s) {
        return None;
    }
    let mut stack: Vec<Formula> = vec![Formula::new()];
    for t in labels::tokenize(s)? {
        let f = match t.kind {
            Kind::Open => {
                stack.push(Formula::new());
                continue;
            }
            Kind::Bond | Kind::Place => continue,
            Kind::Close => stack.pop()?,
            Kind::Group => labels::group_formula(&t.text)?.clone(),
            Kind::Element => {
                let k = match t.text.as_str() {
                    "D" if iso => elements::iso_key(elements::H, 2).unwrap_or(elements::H),
                    "T" if iso => elements::iso_key(elements::H, 3).unwrap_or(elements::H),
                    "D" | "T" => elements::H,
                    x => elements::by_symbol(x)?,
                };
                Formula::from([(k, 1)])
            }
        };
        let top = stack.last_mut()?;
        for (k, v) in f {
            *top.entry(k).or_default() += v * t.count as i32;
        }
    }
    if stack.len() != 1 {
        return None;
    }
    stack.pop()
}

pub fn atoms_formula(doc: &Doc, atoms: &[usize]) -> (Formula, i32) {
    // A delocalized drawing (dashed conjugation, P-76) carries the hydrogen of its localized
    // form: dashed bonds left as single ones would count two hydrogens on every place.
    if let Some(k) = crate::iupac::delocalized_kekule(doc) {
        return atoms_formula(&k, atoms);
    }
    // Groups at unstated places of a ring: any of the compounds meant has the formula.
    if let Some((d, part)) = crate::variable::settled_part(doc, atoms) {
        return atoms_formula(&d, &part);
    }
    // A label that stands for a structure kept behind it, not for what it says, counts as that.
    if atoms.iter().any(|&i| crate::cdx::structure_behind(doc, i).is_some()) {
        let (d, owner) = crate::formats::expand_owned(doc, &|d, i| crate::cdx::structure_behind(d, i).is_some());
        let set: HashSet<usize> = atoms.iter().copied().collect();
        return atoms_formula(&d, &(0..d.atoms.len()).filter(|&k| set.contains(&owner[k])).collect::<Vec<_>>());
    }
    let mut f = Formula::new();
    let mut charge = 0;
    for &i in atoms {
        let a = &doc.atoms[i];
        charge += a.charge as i32;
        // A monomer of a biopolymer: its residue formula (the caps are atoms of their own).
        if let Some(m) = a.monomer.as_ref().filter(|m| m.role == crate::doc::MonomerRole::Unit) {
            if let Some(lf) = label_formula(&m.formula) {
                for (k, v) in lf {
                    *f.entry(k).or_default() += v;
                }
            }
            continue;
        }
        if let Some(l) = &a.label {
            if let Some(mut lf) = label_formula_iso(l, true) {
                // An isotope set on a label applies to its first element ("¹³CH3").
                if a.isotope != 0 {
                    let z = labels::main_element(l);
                    if let (Some(k), Some(n)) = (elements::iso_key(z, a.isotope), lf.get(&z).copied()) {
                        if n > 0 {
                            *lf.entry(z).or_default() -= 1;
                            *lf.entry(k).or_default() += 1;
                        }
                    }
                }
                for (k, v) in lf {
                    *f.entry(k).or_default() += v;
                }
            }
            continue;
        }
        if a.el == 0 {
            continue;
        }
        // A labelled atom (¹³C, ¹⁵N, ²H...) is counted as its isotope.
        let key = if a.isotope != 0 { elements::iso_key(a.el, a.isotope).unwrap_or(a.el) } else { a.el };
        *f.entry(key).or_default() += 1;
        let h = doc.implicit_h(i);
        if h > 0 {
            *f.entry(elements::H).or_default() += h;
        }
    }
    f.retain(|_, v| *v != 0);
    (f, charge)
}

/// Hill order: C, H, then alphabetical (alphabetical throughout without carbon). A labelled
/// isotope follows its element ("C₈¹³CH₁₂").
pub fn hill_order(f: &Formula) -> Vec<(u8, i32)> {
    let mut v: Vec<(u8, i32)> = f.iter().map(|(k, v)| (*k, *v)).collect();
    let has_c = f.keys().any(|k| elements::key_element(*k) == elements::C);
    v.sort_by(|a, b| {
        let key = |k: u8| -> (u8, &'static str, u16) {
            let z = elements::key_element(k);
            let iso = elements::iso_of_key(k).map(|x| x.1).unwrap_or(0);
            if has_c && z == elements::C {
                (0, "", iso)
            } else if has_c && z == elements::H {
                (1, "", iso)
            } else {
                (2, elements::symbol(z), iso)
            }
        };
        key(a.0).cmp(&key(b.0))
    });
    v
}

pub fn formula_string(f: &Formula, charge: i32) -> String {
    let mut s = String::new();
    for (z, n) in hill_order(f) {
        s.push_str(&elements::key_symbol(z));
        if n != 1 {
            s.push_str(&n.to_string());
        }
    }
    if charge != 0 {
        if charge.abs() > 1 {
            s.push_str(&charge.abs().to_string());
        }
        s.push(if charge > 0 { '+' } else { '-' });
    }
    s
}

pub const ELECTRON: f64 = 0.000548579909;

pub fn mol_weight(f: &Formula) -> f64 {
    f.iter().map(|(z, n)| elements::key_mass(*z) * *n as f64).sum()
}

pub fn exact_mass(f: &Formula, charge: i32) -> f64 {
    f.iter().map(|(z, n)| elements::key_mono(*z) * *n as f64).sum::<f64>() - charge as f64 * ELECTRON
}

/// Isotope pattern: (m/z, relative intensity %) for the strongest peaks.
pub fn isotope_pattern(f: &Formula, charge: i32) -> Vec<(f64, f64)> {
    isotope_peaks(f, charge, 0.5, 6)
}

/// The ion a mass spectrometer measures: a charged molecule as it is (m/z = mass / |z|), a
/// neutral one with a proton added ([M+H]⁺, positive electrospray).
pub struct Ion {
    pub label: String,
    pub formula: Formula,
    pub charge: i32,
}

fn superscript(n: i32) -> String {
    const SUP: [char; 10] = ['⁰', '¹', '²', '³', '⁴', '⁵', '⁶', '⁷', '⁸', '⁹'];
    let digits = if n.abs() > 1 { n.abs().to_string().chars().map(|c| SUP[c as usize - '0' as usize]).collect() } else { String::new() };
    format!("{}{}", digits, if n > 0 { '⁺' } else { '⁻' })
}

pub fn ms_ion(f: &Formula, charge: i32) -> Ion {
    if charge != 0 {
        return Ion { label: format!("M{}", superscript(charge)), formula: f.clone(), charge };
    }
    let mut g = f.clone();
    *g.entry(elements::H).or_default() += 1;
    Ion { label: "[M+H]⁺".into(), formula: g, charge: 1 }
}

impl Ion {
    /// Monoisotopic m/z.
    pub fn mz(&self) -> f64 {
        exact_mass(&self.formula, self.charge) / self.charge.abs().max(1) as f64
    }
    /// Predicted spectrum: the isotope peaks down to 0.1 % of the strongest.
    pub fn spectrum(&self) -> Vec<(f64, f64)> {
        isotope_peaks(&self.formula, self.charge, 0.1, 16)
    }
}

/// Beyond this many atoms ("C1000000" in a damaged file) no isotope pattern is worked out: it
/// goes atom by atom and would keep the window waiting.
const MOST_ATOMS: i64 = 20_000;

/// Isotope peaks (m/z, % of the strongest) at least `min_pct` high, the `max` strongest, by m/z.
pub fn isotope_peaks(f: &Formula, charge: i32, min_pct: f64, max: usize) -> Vec<(f64, f64)> {
    if f.values().map(|&n| n.max(0) as i64).sum::<i64>() > MOST_ATOMS {
        return vec![];
    }
    // Distribution by nominal mass offset: (probability, weighted mass sum).
    let mut dist: Vec<(f64, f64)> = vec![(1.0, 0.0)];
    for (&z, &n) in f {
        if n <= 0 {
            continue;
        }
        // A labelled atom is taken as fully enriched in its isotope.
        let iso = match elements::iso_of_key(z) {
            Some(x) => vec![(x.2, 100.0)],
            None => elements::isotopes(z),
        };
        let base = iso[0].0.round();
        let el_dist: Vec<(usize, f64, f64)> = iso
            .iter()
            .map(|(m, ab)| (((m.round() - base).max(0.0)) as usize, ab / 100.0, *m))
            .collect();
        // Room for the heaviest isotope (selenium's span 8 mass units).
        let span = el_dist.iter().map(|x| x.0).max().unwrap_or(0) + 1;
        for _ in 0..n {
            let mut next: Vec<(f64, f64)> = vec![(0.0, 0.0); dist.len() + span];
            for (k, (p, ms)) in dist.iter().enumerate() {
                if *p < 1e-12 {
                    continue;
                }
                let mean = if *p > 0.0 { ms / p } else { 0.0 };
                for (off, pa, ma) in &el_dist {
                    let np = p * pa;
                    next[k + off].0 += np;
                    next[k + off].1 += np * (mean + ma);
                }
            }
            while next.len() > 1 && next.last().unwrap().0 < 1e-9 {
                next.pop();
            }
            // (The light end fades too where the heavier isotope prevails, as in boron. What is
            // left out above adds nothing here either.)
            let gone = next.iter().take_while(|x| x.0 < 1e-12).count();
            if gone < next.len() {
                next.drain(..gone);
            }
            dist = next;
        }
    }
    let maxp = dist.iter().map(|d| d.0).fold(0.0, f64::max);
    if maxp <= 0.0 {
        return vec![];
    }
    let q = charge.abs().max(1) as f64;
    let mut out: Vec<(f64, f64)> = dist
        .iter()
        .filter(|d| d.0 / maxp >= min_pct / 100.0)
        .map(|(p, ms)| ((ms / p - charge as f64 * ELECTRON) / q, p / maxp * 100.0))
        .collect();
    out.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap());
    out.truncate(max);
    out.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
    out
}

pub fn elemental_analysis(f: &Formula) -> Vec<(u8, f64)> {
    let mw = mol_weight(f);
    if mw <= 0.0 {
        return vec![];
    }
    // By element: a labelled isotope counts towards its element.
    let mut out: Vec<(u8, f64)> = Vec::new();
    for (k, n) in hill_order(f) {
        let z = elements::key_element(k);
        let pct = elements::key_mass(k) * n as f64 / mw * 100.0;
        match out.iter_mut().find(|x| x.0 == z) {
            Some(x) => x.1 += pct,
            None => out.push((z, pct)),
        }
    }
    out
}

/// What the rings depend on: how many atoms there are, and the two ends of every bond.
type RingKey = (usize, Vec<(u32, u32)>);

thread_local! {
    /// The rings found before. One molecule is asked for them hundreds of times while it is named,
    /// and the search took most of that time.
    static RINGS: std::cell::RefCell<HashMap<RingKey, Vec<Vec<usize>>>> = std::cell::RefCell::new(HashMap::new());
}

/// Smallest set of smallest rings, as lists of atoms in ring order.
pub fn sssr(doc: &Doc) -> Vec<Vec<usize>> {
    let key: RingKey = (doc.atoms.len(), doc.bonds.iter().map(|b| (b.a as u32, b.b as u32)).collect());
    if let Some(rings) = RINGS.with(|c| c.borrow().get(&key).cloned()) {
        return rings;
    }
    let rings = smallest_rings(doc);
    RINGS.with(|c| {
        let mut c = c.borrow_mut();
        if c.len() >= 2000 {
            c.clear();
        }
        c.insert(key, rings.clone());
    });
    rings
}

fn smallest_rings(doc: &Doc) -> Vec<Vec<usize>> {
    let adj = doc.adjacency();
    let nb = doc.bonds.len();
    let comps = doc.pieces().len();
    let target = (nb + comps).saturating_sub(doc.atoms.len());
    if target == 0 {
        return vec![];
    }
    let mut cands: Vec<(Vec<usize>, Vec<usize>)> = Vec::new(); // (atoms, bonds)
    let mut seen: HashSet<Vec<usize>> = HashSet::new();
    for (ei, e) in doc.bonds.iter().enumerate() {
        // Shortest path from e.a to e.b avoiding e.
        let mut prev: HashMap<usize, (usize, usize)> = HashMap::new();
        let mut q = VecDeque::new();
        q.push_back(e.a);
        prev.insert(e.a, (usize::MAX, usize::MAX));
        while let Some(u) = q.pop_front() {
            if u == e.b {
                break;
            }
            for &(v, bi) in &adj[u] {
                if bi == ei || prev.contains_key(&v) {
                    continue;
                }
                prev.insert(v, (u, bi));
                q.push_back(v);
            }
        }
        if !prev.contains_key(&e.b) {
            continue;
        }
        let mut atoms = vec![e.b];
        let mut bonds = vec![ei];
        let mut cur = e.b;
        while cur != e.a {
            let (p, bi) = prev[&cur];
            bonds.push(bi);
            atoms.push(p);
            cur = p;
        }
        let mut key = bonds.clone();
        key.sort();
        if seen.insert(key) {
            cands.push((atoms, bonds));
        }
    }
    cands.sort_by_key(|c| c.1.len());
    let words = nb.div_ceil(64).max(1);
    let mut basis: Vec<Vec<u64>> = Vec::new();
    let mut out = Vec::new();
    for (atoms, bonds) in cands {
        let mut v = vec![0u64; words];
        for b in &bonds {
            v[b / 64] ^= 1 << (b % 64);
        }
        // Reduce against basis (kept in echelon form by leading bit).
        let mut r = v.clone();
        for bv in &basis {
            let lead = leading_bit(bv);
            if let Some(l) = lead {
                if r[l / 64] >> (l % 64) & 1 == 1 {
                    for k in 0..words {
                        r[k] ^= bv[k];
                    }
                }
            }
        }
        if r.iter().any(|x| *x != 0) {
            basis.push(r);
            basis.sort_by_key(|b| std::cmp::Reverse(leading_bit(b)));
            out.push(atoms);
            if out.len() >= target {
                break;
            }
        }
    }
    out
}

fn leading_bit(v: &[u64]) -> Option<usize> {
    for k in (0..v.len()).rev() {
        if v[k] != 0 {
            return Some(k * 64 + 63 - v[k].leading_zeros() as usize);
        }
    }
    None
}

pub fn ring_bonds(doc: &Doc, rings: &[Vec<usize>]) -> HashSet<usize> {
    let mut s = HashSet::new();
    for r in rings {
        for k in 0..r.len() {
            if let Some(b) = doc.find_bond(r[k], r[(k + 1) % r.len()]) {
                s.insert(b);
            }
        }
    }
    s
}

/// Bonds that are part of aromatic rings (simple Hückel-style check on the drawn
/// alternating double bonds, plus 5-rings with a lone-pair heteroatom).
pub fn aromatic_bonds(doc: &Doc) -> HashSet<usize> {
    let rings = sssr(doc);
    let mut arom_rings: Vec<bool> = vec![false; rings.len()];
    let in_ring_double = |i: usize| -> bool {
        doc.bonds.iter().any(|b| (b.a == i || b.b == i) && b.order == 2 && {
            let o = b.other(i);
            rings.iter().any(|r| r.contains(&o) && r.contains(&i))
        })
    };
    for (k, r) in rings.iter().enumerate() {
        let n = r.len();
        let all_sp2 = r.iter().all(|&i| in_ring_double(i));
        if n == 6 && all_sp2 {
            arom_rings[k] = true;
        } else if n == 5 {
            let non: Vec<usize> = r.iter().copied().filter(|&i| !in_ring_double(i)).collect();
            if non.len() == 1 && matches!(doc.atoms[non[0]].el, 7 | 8 | 16 | 34) {
                arom_rings[k] = true;
            }
        }
    }
    let mut out = HashSet::new();
    for (k, r) in rings.iter().enumerate() {
        if arom_rings[k] {
            for j in 0..r.len() {
                if let Some(b) = doc.find_bond(r[j], r[(j + 1) % r.len()]) {
                    out.insert(b);
                }
            }
        }
    }
    out
}

// ---------------------------------------------------------------------------
// Layout and clean-up

/// Give a structure (with no useful coordinates) a 2D drawing.
pub fn layout(doc: &mut Doc) {
    let n = doc.atoms.len();
    if n == 0 {
        return;
    }
    if crate::variable::any(doc) {
        return crate::variable::lay_out(doc);
    }
    let rings = sssr(doc);
    let rows = crate::rows::find(doc, &rings);
    place_atoms(doc, &rings, &rows, true);
    // (Large groups side by side on a straight row: they may have more room on a zigzag chain.)
    if !rows.is_empty() && crate::rows::crowded(doc) {
        let mut plain = doc.clone();
        place_atoms(&mut plain, &rings, &Default::default(), true);
        crate::rows::roomier(doc, plain);
    }
}

/// The same with no care for letters that meet: the second choice where they meet all the same.
pub fn layout_plainly(doc: &mut Doc) {
    if doc.atoms.is_empty() || crate::variable::any(doc) {
        return layout(doc);
    }
    let rings = sssr(doc);
    place_atoms(doc, &rings, &Default::default(), false);
}

/// Give all atoms their places; the chains of `rows` are drawn straight, and letters that meet
/// are parted if `part` says so.
fn place_atoms(doc: &mut Doc, rings: &[Vec<usize>], rows: &crate::rows::Rows, part: bool) {
    let n = doc.atoms.len();
    let adj = doc.adjacency();
    let mut placed = vec![false; n];
    let mut ring_done = vec![false; rings.len()];
    let units = bicycles(doc, rings);
    // One-atom bridges drawn inside a ring with two groups on them: the groups go out side by
    // side through the far edge of the ring, closer together than elsewhere.
    let mut narrow: std::collections::HashSet<usize> = std::collections::HashSet::new();
    let x_offset = 0.0f32;
    let comps = doc.fragments();
    for comp in &comps {
        let start = comp
            .iter()
            .copied()
            .find(|i| rings.iter().any(|r| r.contains(i)))
            .unwrap_or(comp[0]);
        // Place the starting point (a whole ring if it is in one).
        let mut queue: VecDeque<usize> = VecDeque::new();
        if let Some((unit, k)) = units.iter().find(|u| u.atoms().contains(&start)).and_then(|u| u.choice(None).map(|k| (u, k))) {
            let (base, inside) = unit.drawing(k);
            place_polygon(doc, &base, None, &mut placed, pos2(x_offset, 0.0));
            place_bridges(doc, &inside, &mut placed, unit.crowded(k));
            if unit.crowded(k) {
                narrow.insert(unit.bridges[k][0]);
            }
            ring_done[unit.rings.0] = true;
            ring_done[unit.rings.1] = true;
            for a in unit.atoms() {
                queue.push_back(a);
            }
        } else if let Some(ri) = rings.iter().position(|r| r.contains(&start)) {
            match ring_shape(doc, &rings[ri], &rings) {
                Some(shape) => {
                    for (k, &a) in rings[ri].iter().enumerate() {
                        doc.atoms[a].pos = pos2(x_offset, 0.0) + shape[k] * BOND_LEN;
                        placed[a] = true;
                    }
                }
                None => place_polygon(doc, &rings[ri], Some(()), &mut placed, pos2(x_offset, 0.0)),
            }
            ring_done[ri] = true;
            for &a in &rings[ri] {
                queue.push_back(a);
            }
        } else {
            doc.atoms[start].pos = pos2(x_offset, 0.0);
            placed[start] = true;
            queue.push_back(start);
        }
        let mut flip: HashMap<usize, bool> = HashMap::new();
        while let Some(u) = queue.pop_front() {
            // Rings through u not yet placed.
            for (ri, r) in rings.iter().enumerate() {
                if ring_done[ri] || !r.contains(&u) {
                    continue;
                }
                // A bridged bicycle reached through one atom only is drawn whole: its base ring
                // as a regular polygon and the remaining bridge inside it.
                if let Some(unit) = units.iter().find(|x| x.rings.0 == ri || x.rings.1 == ri) {
                    let fresh = unit.atoms().iter().filter(|&&a| placed[a]).count() == 1 && !ring_done[unit.rings.0] && !ring_done[unit.rings.1];
                    if let Some(k) = unit.choice(Some(u)).filter(|_| fresh) {
                        let (base, inside) = unit.drawing(k);
                        place_ring_from(doc, &base, &mut placed);
                        place_bridges(doc, &inside, &mut placed, unit.crowded(k));
                        if unit.crowded(k) {
                            narrow.insert(unit.bridges[k][0]);
                        }
                        ring_done[unit.rings.0] = true;
                        ring_done[unit.rings.1] = true;
                        for a in unit.atoms() {
                            queue.push_back(a);
                        }
                        continue;
                    }
                }
                ring_done[ri] = true;
                if !place_large_ring_from(doc, r, &rings, &mut placed) {
                    place_ring_from(doc, r, &mut placed);
                }
                for &a in r {
                    queue.push_back(a);
                }
            }
            // Chain neighbours.
            let todo: Vec<usize> = adj[u].iter().map(|x| x.0).filter(|v| !placed[*v]).collect();
            if todo.is_empty() {
                continue;
            }
            let p = doc.atoms[u].pos;
            let near: Vec<usize> = adj[u].iter().map(|x| x.0).filter(|v| placed[*v]).collect();
            let pdirs: Vec<Vec2> = near.iter().map(|&x| (doc.atoms[x].pos - p).normalized()).collect();
            let dirs = if narrow.contains(&u) && pdirs.len() == 2 && todo.len() == 2 {
                let sum = pdirs[0] + pdirs[1];
                let out = if sum.length() > 1e-3 { -sum.normalized() } else { rot(pdirs[0], std::f32::consts::FRAC_PI_2) };
                vec![rot(out, 25f32.to_radians()), rot(out, -25f32.to_radians())]
            } else if let Some(v) = rows.dirs(doc, u, &near, &pdirs, &todo, &placed, *flip.get(&u).unwrap_or(&false)) {
                v
            } else {
                spread_dirs(doc, u, &near, &pdirs, &todo, &flip, &rings)
            };
            for (k, v) in todo.iter().enumerate() {
                doc.atoms[*v].pos = p + dirs[k] * BOND_LEN;
                placed[*v] = true;
                // Remember zig-zag parity.
                let f = *flip.get(&u).unwrap_or(&false);
                let mut next = !f;
                // A chain next to a close neighbour (60° or less away) bends away from it.
                let close = pdirs.iter().chain(dirs.iter().enumerate().filter(|(j, _)| *j != k).map(|(_, d)| d)).filter(|d| d.dot(dirs[k]) > 0.49).max_by(|x, y| x.dot(dirs[k]).partial_cmp(&y.dot(dirs[k])).unwrap_or(std::cmp::Ordering::Equal));
                if let Some(c) = close {
                    let bend = |fl: bool| rot(-dirs[k], if fl { 120f32 } else { -120f32 }.to_radians());
                    if (bend(true).dot(*c) - bend(false).dot(*c)).abs() > 0.1 {
                        next = bend(true).dot(*c) < bend(false).dot(*c);
                    }
                }
                flip.insert(*v, next);
                queue.push_back(*v);
            }
        }
        orient(doc, comp, &rings);
        rows.level(doc, comp);
        // Ethane, ethene and ethyne: one bond with nothing at its ends would be a stray
        // line, so both carbons are written out (IUPAC 2008, GR-2.1.2).
        if comp.len() == 2 && comp.iter().all(|&i| doc.atoms[i].el == crate::elements::C && doc.atoms[i].label.is_none() && doc.atoms[i].monomer.is_none()) {
            for &i in comp {
                doc.atoms[i].show = true;
            }
        }
    }
    // Letters on letters are parted last, once no atom lies on another any more.
    let crowded = comps.iter().any(|c| has_overlaps(doc, c));
    let adj = doc.adjacency();
    if part && !crowded {
        comps.iter().for_each(|c| crate::rows::settle(doc, c, rings, &adj));
    }
    arrange_parts(doc, &comps);
    let all: Vec<usize> = (0..n).collect();
    if crowded || has_overlaps(doc, &all) {
        relax(doc, &all, 300, false);
        if part {
            comps.iter().for_each(|c| crate::rows::settle(doc, c, rings, &adj));
        }
    }
}

fn spread_dirs(doc: &Doc, u: usize, near: &[usize], pdirs: &[Vec2], todo: &[usize], flip: &HashMap<usize, bool>, rings: &[Vec<usize>]) -> Vec<Vec2> {
    use std::f32::consts::{PI, TAU};
    let k = todo.len();
    let linear = doc.bonds.iter().filter(|b| (b.a == u || b.b == u) && b.order == 3).count() > 0
        || doc.bonds.iter().filter(|b| (b.a == u || b.b == u) && b.order == 2).count() >= 2;
    let f = *flip.get(&u).unwrap_or(&false);
    if near.len() + k == 4 && near.len() <= 1 {
        return four_bonds(doc, u, near, pdirs, todo, f);
    }
    if pdirs.is_empty() {
        // Two neighbours: the usual 120° zig-zag angle, not a straight line (which hides the
        // atom, as in the CH2 of cysteine's side chain).
        if k == 2 && !linear {
            return vec![vec2((-PI / 6.0).cos(), (-PI / 6.0).sin()), vec2((PI + PI / 6.0).cos(), (PI + PI / 6.0).sin())];
        }
        let base = -PI / 6.0;
        return (0..k).map(|j| { let a = base + TAU * j as f32 / k as f32; vec2(a.cos(), a.sin()) }).collect();
    }
    if pdirs.len() == 1 {
        let d = pdirs[0];
        if k == 1 {
            if linear {
                return vec![-d];
            }
            let ang = if f { 120f32 } else { -120f32 };
            return vec![rot(d, ang.to_radians())];
        }
        if k == 2 {
            // The larger of the two branches carries the zig-zag on, so that a chain runs
            // straight through its branch points.
            let ang = if f { 120f32 } else { -120f32 }.to_radians();
            let (on, aside) = (rot(d, ang), rot(d, -ang));
            return if branch_size(doc, u, todo[1]) > branch_size(doc, u, todo[0]) { vec![aside, on] } else { vec![on, aside] };
        }
        return (1..=k).map(|j| rot(d, TAU * j as f32 / (k + 1) as f32)).collect();
    }
    if pdirs.len() == 2 && k == 2 {
        if let Some(v) = ring_pair(doc, u, near, pdirs, todo, rings) {
            return v;
        }
    }
    let mut angs: Vec<(f32, usize)> = pdirs.iter().zip(near).map(|(d, &a)| (crate::doc::norm_angle(d.y.atan2(d.x)), a)).collect();
    angs.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
    // The widest gap between the bonds already drawn; of equal gaps, one outside the rings
    // (a group on a ring-fusion atom goes outside the ring system, IUPAC 2008, GR-4.2.2).
    let mut best = (0.0, 0.0, true);
    for j in 0..angs.len() {
        let (a, x) = angs[j];
        let (b, y) = if j + 1 < angs.len() { angs[j + 1] } else { (angs[0].0 + TAU, angs[0].1) };
        let inside = angs.len() > 2 && rings.iter().any(|r| r.contains(&u) && r.contains(&x) && r.contains(&y));
        let (gap, was) = (b - a, best.1 - best.0);
        if gap > was + 0.02 || ((gap - was).abs() <= 0.02 && best.2 && !inside) {
            best = (a, b, inside);
        }
    }
    let gap = best.1 - best.0;
    (1..=k)
        .map(|j| {
            let a = best.0 + gap * j as f32 / (k + 1) as f32;
            vec2(a.cos(), a.sin())
        })
        .collect()
}

/// How many atoms hang on `v` when it is reached from `u` (counted up to 40).
pub(crate) fn branch_size(doc: &Doc, u: usize, v: usize) -> usize {
    let mut seen = vec![u, v];
    let mut k = 1;
    while k < seen.len() && seen.len() < 41 {
        for n in doc.neighbors(seen[k]) {
            if !seen.contains(&n) {
                seen.push(n);
            }
        }
        k += 1;
    }
    seen.len() - 1
}

/// The four bonds of a chain atom (IUPAC 2008, GR-4.1.3). `near` is the neighbour already
/// drawn (none for the first atom of a drawing), `todo` the others; the directions returned
/// are those of `todo`.
///
/// - Two double bonds (a sulfonyl group): a cross, the double bonds opposite each other.
/// - Two end atoms and two that go on: the chain keeps its 120° zig-zag and the end atoms
///   stand 60° apart on its other side.
/// - Three like end atoms (CF3, tert-butyl): one straight on from the chain, the others 60°
///   to its sides. Three unlike ones: as the case before, a carbon (or the odd one out)
///   taking the place of the chain.
/// - One end atom: it stands between two of the others, 60° from each, upright where it can.
/// - Otherwise (four end atoms, none, three double bonds): a cross.
fn four_bonds(doc: &Doc, u: usize, near: &[usize], pdirs: &[Vec2], todo: &[usize], f: bool) -> Vec<Vec2> {
    let all: Vec<usize> = near.iter().chain(todo).copied().collect();
    let order = |x: usize| doc.find_bond(u, x).map(|b| doc.bonds[b].order).unwrap_or(1);
    let dbl: Vec<usize> = (0..4).filter(|&i| order(all[i]) == 2).collect();
    let ends: Vec<usize> = (0..4).filter(|&i| doc.degree(all[i]) == 1).collect();
    let rest: Vec<usize> = (0..4).filter(|i| !ends.contains(i)).collect();
    // Plans: an angle (degrees, y down) for each of the four, the neighbour that carries the
    // chain on from the first, and the end atom to stand upright.
    let mut plans: Vec<[f32; 4]> = Vec::new();
    let mut partner = None;
    let mut upright = None;
    let alike = |i: usize, j: usize| {
        let (a, b) = (&doc.atoms[all[i]], &doc.atoms[all[j]]);
        a.el == b.el && a.label == b.label && a.charge == b.charge && a.isotope == b.isotope && order(all[i]) == order(all[j])
    };
    if dbl.len() == 2 {
        let single: Vec<usize> = (0..4).filter(|i| !dbl.contains(i)).collect();
        let mut plan = [0.0; 4];
        plan[dbl[0]] = -90.0;
        plan[dbl[1]] = 90.0;
        plan[single[0]] = 180.0;
        plan[single[1]] = 0.0;
        plans.push(plan);
    } else if ends.len() == 4 && (0..4).all(|i| (i + 1..4).all(|j| !alike(i, j))) {
        // Four unlike end atoms make a stereocentre, which is not drawn as a cross on the
        // axes (it would read as a Fischer projection).
        plans.push([150.0, 30.0, -120.0, -60.0]);
    } else if dbl.len() > 2 || ends.len() == 4 || ends.is_empty() {
        plans.push([180.0, -90.0, 0.0, 90.0]);
    } else if ends.len() == 3 && alike(ends[0], ends[1]) && alike(ends[1], ends[2]) {
        let mut plan = [0.0; 4];
        plan[rest[0]] = 90.0;
        plan[ends[0]] = -90.0;
        plan[ends[1]] = -150.0;
        plan[ends[2]] = -30.0;
        plans.push(plan);
    } else if ends.len() >= 2 {
        let (chain, pair): (Vec<usize>, Vec<usize>) = if ends.len() == 2 {
            (rest.clone(), ends.clone())
        } else {
            let carbons: Vec<usize> = ends.iter().copied().filter(|&i| doc.atoms[all[i]].el == crate::elements::C && doc.atoms[all[i]].label.is_none()).collect();
            let odd = (0..3).find(|&j| alike(ends[(j + 1) % 3], ends[(j + 2) % 3])).map(|j| ends[j]);
            let m = if carbons.len() == 1 { carbons[0] } else { odd.unwrap_or(ends[0]) };
            (vec![rest[0], m], ends.iter().copied().filter(|&i| i != m).collect())
        };
        let mut plan = [0.0; 4];
        plan[chain[0]] = 150.0;
        plan[chain[1]] = 30.0;
        plan[pair[0]] = -120.0;
        plan[pair[1]] = -60.0;
        plans.push(plan);
        if !near.is_empty() && chain.contains(&0) {
            partner = chain.iter().copied().find(|&i| i != 0);
        }
    } else {
        upright = Some(ends[0]);
        for turn in 0..3 {
            let mut plan = [0.0; 4];
            plan[ends[0]] = -90.0;
            for (j, slot) in [-30.0, -150.0, 90.0].into_iter().enumerate() {
                plan[rest[(j + turn) % 3]] = slot;
            }
            plans.push(plan);
        }
    }
    let dir = |deg: f32| vec2(deg.to_radians().cos(), deg.to_radians().sin());
    if near.is_empty() {
        return (0..4).map(|i| dir(plans[0][i])).collect();
    }
    // Turned (and, if it serves, mirrored) so that the first of the four lies where it was drawn.
    let pd = pdirs[0];
    let at = pd.y.atan2(pd.x).to_degrees();
    let want = rot(pd, if f { 120f32 } else { -120f32 }.to_radians());
    let mut best: Option<(f32, Vec<Vec2>)> = None;
    for plan in &plans {
        for s in [1.0f32, -1.0] {
            let dirs: Vec<Vec2> = (0..4).map(|i| dir(at + s * (plan[i] - plan[0]))).collect();
            let mut score = 0.0;
            if let Some(q) = partner {
                score += dirs[q].dot(want);
            }
            if let Some(q) = upright {
                score += if dirs[q].x.abs() < 0.02 { 2.0 } else if dirs[q].y.abs() < 0.02 { 1.0 } else { 0.0 };
            }
            if best.as_ref().is_none_or(|b| score > b.0 + 1e-3) {
                best = Some((score, dirs));
            }
        }
    }
    best.map(|b| b.1[1..].to_vec()).unwrap_or_default()
}

/// Two groups on one ring atom (IUPAC 2008, GR-4.2.3): 60° apart about the line straight out
/// of the ring. On a six-membered ring a group of several atoms next to one of a single atom
/// goes straight out and the small one beside it, upright or level where that can be had,
/// else to the right, else upwards. Two groups that both branch at once, and groups on a
/// four-membered ring, share the outer angle evenly (`None`).
fn ring_pair(doc: &Doc, u: usize, near: &[usize], pdirs: &[Vec2], todo: &[usize], rings: &[Vec<usize>]) -> Option<Vec<Vec2>> {
    let n = rings.iter().filter(|r| r.contains(&u) && r.contains(&near[0]) && r.contains(&near[1])).map(|r| r.len()).min()?;
    let sum = pdirs[0] + pdirs[1];
    if sum.length() < 0.2 {
        return None;
    }
    let out = -sum.normalized();
    let branchy = |x: usize| doc.degree(x) >= 3;
    if n == 4 || (branchy(todo[0]) && branchy(todo[1])) {
        return None;
    }
    let small = |x: usize| doc.degree(x) == 1;
    if n == 6 && small(todo[0]) != small(todo[1]) {
        let (c0, c1) = (rot(out, 60f32.to_radians()), rot(out, -60f32.to_radians()));
        let axis = |v: Vec2| v.x.abs() < 0.02 || v.y.abs() < 0.02;
        let pick = if axis(c0) != axis(c1) {
            if axis(c0) { c0 } else { c1 }
        } else if (c0.x - c1.x).abs() > 0.02 {
            if c0.x > c1.x { c0 } else { c1 }
        } else if c0.y < c1.y {
            c0
        } else {
            c1
        };
        return Some(if small(todo[0]) { vec![pick, out] } else { vec![out, pick] });
    }
    Some(vec![rot(out, 30f32.to_radians()), rot(out, -30f32.to_radians())])
}

// ---------------------------------------------------------------------------
// Rings of nine and more atoms (IUPAC 2008, GR-3.3.2)

/// Whether `ring` shares no atom with another ring.
fn stands_alone(ring: &[usize], rings: &[Vec<usize>]) -> bool {
    rings.iter().all(|r| (r.len() == ring.len() && r.iter().all(|a| ring.contains(a))) || !r.iter().any(|a| ring.contains(a)))
}

/// The outline for a ring of `n` atoms that stands alone: the outer edge of a row of fused
/// rings, as the recommendations draw large rings, so that the bonds keep the angles of
/// ordinary rings. Hexagons make up the row; a five- or seven-membered ring at an end takes
/// up the sizes a row of hexagons cannot give. Twelve atoms are the edge of three hexagons
/// about one atom and eighteen that of six about a seventh. Returns the corners, one bond
/// long apart, and for each whether it points inward.
fn large_ring_outline(n: usize) -> Option<Vec<(Vec2, bool)>> {
    if !(9..=30).contains(&n) {
        return None;
    }
    let mut turns: Vec<f32> = Vec::new();
    if n == 12 {
        for _ in 0..3 {
            turns.extend([60.0, 60.0, 60.0, -60.0]);
        }
    } else if n == 18 {
        for _ in 0..6 {
            turns.extend([60.0, 60.0, -60.0]);
        }
    } else {
        let (k, first, last) = match n % 4 {
            2 => ((n - 2) / 4, 6, 6),
            0 => (n / 4, 5, 5),
            1 => ((n - 1) / 4, 6, 5),
            _ => ((n - 3) / 4, 7, 6),
        };
        let mut sizes = vec![6usize; k];
        sizes[0] = first;
        sizes[k - 1] = last;
        let ext = |s: usize| 360.0 / s as f32;
        let joint = |j: usize| ext(sizes[j]) + ext(sizes[j + 1]) - 180.0;
        turns.extend(std::iter::repeat_n(ext(sizes[0]), sizes[0] - 2));
        for j in 0..k - 1 {
            turns.push(joint(j));
            if j + 1 < k - 1 {
                turns.push(60.0);
            }
        }
        turns.extend(std::iter::repeat_n(ext(sizes[k - 1]), sizes[k - 1] - 2));
        for j in (0..k - 1).rev() {
            turns.push(joint(j));
            if j > 0 {
                turns.push(60.0);
            }
        }
    }
    if turns.len() != n {
        return None;
    }
    let mut pts: Vec<Vec2> = Vec::with_capacity(n);
    let (mut p, mut heading) = (Vec2::ZERO, 0.0f32);
    for &turn in &turns {
        pts.push(p);
        heading += turn;
        p += vec2(heading.to_radians().cos(), heading.to_radians().sin());
    }
    if p.length() > 0.02 {
        return None;
    }
    let c = pts.iter().fold(Vec2::ZERO, |s, v| s + *v) / n as f32;
    // The long way of the outline lies level.
    let (mut sxx, mut syy, mut sxy) = (0.0, 0.0, 0.0);
    for v in &pts {
        let d = *v - c;
        sxx += d.x * d.x;
        syy += d.y * d.y;
        sxy += d.x * d.y;
    }
    let tilt = if (sxx - syy).abs() + sxy.abs() < 0.05 { 0.0 } else { 0.5 * (2.0 * sxy).atan2(sxx - syy) };
    Some(pts.iter().zip(&turns).map(|(v, &turn)| (rot(*v - c, -tilt), turn < 0.0)).collect())
}

/// A ring with a triple bond or cumulated double bonds in it: those atoms lie in a straight
/// line, a chord of the circle the other atoms stand on.
fn chord_ring(straight: &[bool]) -> Option<Vec<Vec2>> {
    use std::f32::consts::TAU;
    let n = straight.len();
    let corners: Vec<usize> = (0..n).filter(|&i| !straight[i]).collect();
    if corners.len() < 3 {
        return None;
    }
    let m = corners.len();
    let lens: Vec<f32> = (0..m).map(|j| ((corners[(j + 1) % m] + n - corners[j]) % n) as f32).map(|l| if l == 0.0 { n as f32 } else { l }).collect();
    let longest = lens.iter().copied().fold(0.0, f32::max);
    let total = |r: f32| lens.iter().map(|l| 2.0 * (l / (2.0 * r)).min(1.0).asin()).sum::<f32>();
    let mut lo = longest / 2.0;
    if total(lo) < TAU {
        return None;
    }
    let mut hi = lo * 2.0;
    while total(hi) > TAU {
        hi *= 2.0;
    }
    for _ in 0..50 {
        let mid = (lo + hi) / 2.0;
        if total(mid) > TAU { lo = mid } else { hi = mid }
    }
    let r = (lo + hi) / 2.0;
    let mut pts = vec![Vec2::ZERO; n];
    let mut ang = 0.0f32;
    let mut at: Vec<Vec2> = Vec::with_capacity(m);
    for l in &lens {
        at.push(vec2(ang.cos(), ang.sin()) * r);
        ang += 2.0 * (l / (2.0 * r)).min(1.0).asin();
    }
    for j in 0..m {
        let (a, b) = (at[j], at[(j + 1) % m]);
        let steps = lens[j] as usize;
        for s in 0..steps {
            pts[(corners[j] + s) % n] = a + (b - a) * (s as f32 / steps as f32);
        }
    }
    let c = pts.iter().fold(Vec2::ZERO, |s, v| s + *v) / n as f32;
    Some(pts.iter().map(|v| *v - c).collect())
}

/// The drawing of a ring that stands alone and is not a plain polygon: one of nine and more
/// atoms, or one of eight and more with a triple bond in it. Positions in bond lengths about
/// the middle, in the order of `ring`. The outline is laid on the ring so that every double
/// bond is cis in it (the polygon it replaces drew them so; "/" and "\" marks are applied
/// afterwards), groups stand on corners that point outward, and heteroatoms without groups on
/// those that point inward.
fn ring_shape(doc: &Doc, ring: &[usize], rings: &[Vec<usize>]) -> Option<Vec<Vec2>> {
    let n = ring.len();
    if n < 8 || !stands_alone(ring, rings) {
        return None;
    }
    let order = |i: usize| doc.find_bond(ring[i], ring[(i + 1) % n]).map(|b| doc.bonds[b].order).unwrap_or(1);
    let straight: Vec<bool> = (0..n)
        .map(|i| {
            let a = ring[i];
            let bonds = doc.bonds.iter().filter(|b| b.a == a || b.b == a);
            bonds.clone().any(|b| b.order == 3) || bonds.filter(|b| b.order == 2).count() >= 2
        })
        .collect();
    if straight.iter().any(|s| *s) {
        return chord_ring(&straight);
    }
    let outline = large_ring_outline(n)?;
    let mut best: Option<(i32, Vec<Vec2>)> = None;
    for back in [false, true] {
        for shift in 0..n {
            let slot = |i: usize| if back { (shift + n - i) % n } else { (shift + i) % n };
            if (0..n).any(|i| order(i) == 2 && outline[slot(i)].1 != outline[slot((i + 1) % n)].1) {
                continue;
            }
            let mut score = 0;
            for i in 0..n {
                let (a, inward) = (ring[i], outline[slot(i)].1);
                let grouped = doc.degree(a) > 2;
                if inward && grouped {
                    score -= 10;
                }
                if inward && !grouped && doc.atoms[a].el != crate::elements::C {
                    score += 2;
                }
            }
            if best.as_ref().is_none_or(|b| score > b.0) {
                best = Some((score, (0..n).map(|i| outline[slot(i)].0).collect()));
            }
        }
    }
    best.map(|b| b.1)
}

/// A large ring reached through one atom already drawn: its outline is turned so that the
/// atom's corner points back at what it is attached to. False where the ring is to be drawn
/// as before.
fn place_large_ring_from(doc: &mut Doc, ring: &[usize], rings: &[Vec<usize>], placed: &mut [bool]) -> bool {
    let n = ring.len();
    let have: Vec<usize> = (0..n).filter(|&k| placed[ring[k]]).collect();
    if have.len() != 1 {
        return false;
    }
    let Some(shape) = ring_shape(doc, ring, rings) else { return false };
    let k = have[0];
    let p = doc.atoms[ring[k]].pos;
    let others: Vec<Vec2> = doc.neighbors(ring[k]).into_iter().filter(|x| placed[*x]).map(|x| (doc.atoms[x].pos - p).normalized()).collect();
    let back = others.iter().fold(Vec2::ZERO, |s, d| s + *d);
    if back.length() < 1e-3 {
        return false;
    }
    let (prev, next) = (shape[(k + n - 1) % n], shape[(k + 1) % n]);
    let out = shape[k] - (prev + next) * 0.5;
    // A corner that points inward has its free side inside the ring: not a place to attach by.
    let cross = |a: Vec2, b: Vec2| a.x * b.y - a.y * b.x;
    let area: f32 = (0..n).map(|i| cross(shape[i], shape[(i + 1) % n])).sum();
    if out.length() < 1e-3 || cross(shape[k] - prev, next - shape[k]) * area < 0.0 {
        return false;
    }
    let turn = back.y.atan2(back.x) - out.y.atan2(out.x);
    for (j, &a) in ring.iter().enumerate() {
        if !placed[a] {
            doc.atoms[a].pos = p + rot(shape[j] - shape[k], turn) * BOND_LEN;
            placed[a] = true;
        }
    }
    true
}

// ---------------------------------------------------------------------------
// Which way up a drawing is, and where its parts go

/// Turn (and, where no wedge forbids it, mirror) a finished part of the drawing into the
/// orientation the IUPAC recommendations of 2008 ask for, by steps of 30° so that bonds keep
/// their usual angles. In order of weight: six-membered rings stand on a corner with upright
/// bonds at the sides, other small rings on a level bond (GR-3.4.2); a fused or large ring
/// system lies level, its rings out of the row to the upper right, then the whole structure
/// lies level (GR-3.1.1, GR-3.2.1, GR-3.4.3); bonds level
/// or upright where nothing else decides; a doubly bonded end atom on a branch points up
/// (GR-3.2.2); heteroatoms of chains to the right and the ring system to the lower left,
/// ring heteroatoms to the right of a fused system and at the foot of a single ring
/// (GR-3.1.2, GR-3.1.3, GR-3.4.2); a ring's double bonds to the left and top (GR-3.5.1).
fn orient(doc: &mut Doc, comp: &[usize], rings: &[Vec<usize>]) {
    use crate::elements::C;
    if comp.len() < 2 {
        return;
    }
    let inside: HashSet<usize> = comp.iter().copied().collect();
    let mine: Vec<&Vec<usize>> = rings.iter().filter(|r| inside.contains(&r[0])).collect();
    // Ring systems: rings that share atoms, directly or through others.
    let mut group: Vec<usize> = (0..mine.len()).collect();
    loop {
        let mut changed = false;
        for i in 0..mine.len() {
            for j in i + 1..mine.len() {
                if group[i] != group[j] && mine[i].iter().any(|a| mine[j].contains(a)) {
                    let (from, to) = (group[i].max(group[j]), group[i].min(group[j]));
                    group.iter_mut().filter(|g| **g == from).for_each(|g| *g = to);
                    changed = true;
                }
            }
        }
        if !changed {
            break;
        }
    }
    let system = |g: usize| -> (Vec<&Vec<usize>>, Vec<usize>) {
        let rs: Vec<&Vec<usize>> = (0..mine.len()).filter(|&i| group[i] == g).map(|i| mine[i]).collect();
        let mut atoms: Vec<usize> = rs.iter().flat_map(|r| r.iter().copied()).collect();
        atoms.sort_unstable();
        atoms.dedup();
        (rs, atoms)
    };
    let mut labels: Vec<usize> = group.clone();
    labels.sort_unstable();
    labels.dedup();
    let systems: Vec<(Vec<&Vec<usize>>, Vec<usize>)> = labels.into_iter().map(system).collect();
    let rank = |s: &(Vec<&Vec<usize>>, Vec<usize>)| (s.0.len(), s.1.len());
    let (sys_rings, sys_atoms) = systems.iter().max_by_key(|s| rank(s)).cloned().unwrap_or_default();
    // Two ring systems of the same rank (biphenyl): neither leads, the whole structure does.
    let leads = systems.iter().filter(|s| rank(s) == (sys_rings.len(), sys_atoms.len())).count() == 1;
    let ring_atoms: HashSet<usize> = mine.iter().flat_map(|r| r.iter().copied()).collect();
    let governs = !sys_atoms.is_empty() && sys_atoms.len() * 2 >= comp.len();
    // A bridged system was drawn the way it reads best: it is only turned over.
    let rigid = (0..sys_rings.len()).any(|i| (i + 1..sys_rings.len()).any(|j| sys_rings[i].iter().filter(|a| sys_rings[j].contains(a)).count() > 2));
    let may_mirror = !doc.bonds.iter().any(|b| inside.contains(&b.a) && matches!(b.stereo, crate::doc::Stereo::Wedge | crate::doc::Stereo::Hash));
    let c = centroid(doc, comp).to_vec2();
    let pts: Vec<Vec2> = doc.atoms.iter().map(|a| a.pos.to_vec2() - c).collect();
    let l = BOND_LEN;
    let tenths = |v: f32| (v / l * 10.0).round() as i32;
    // Turns of 30°; a single ring of another size than six that leads the drawing can also
    // be turned by the steps of its own shape, to bring any of its atoms to the foot.
    let mut turns: Vec<f32> = (0..12).map(|k| k as f32 * 30.0).collect();
    let off_grid = |a: &f32| (a / 30.0 - (a / 30.0).round()).abs() > 1e-2;
    if rigid {
        turns = vec![0.0, 180.0];
    } else if governs && sys_rings.len() == 1 && sys_rings[0].len() <= 8 && sys_rings[0].len() != 6 {
        let n = sys_rings[0].len();
        turns.extend((1..2 * n).map(|k| k as f32 * 180.0 / n as f32).filter(off_grid));
    } else if governs && sys_rings.len() > 1 {
        // A fused system whose long way no turn of 30° brings level (fluorene): the turns
        // that do, either way round.
        let m = sys_atoms.iter().fold(Vec2::ZERO, |s, &i| s + pts[i]) / sys_atoms.len() as f32;
        let (mut sxx, mut syy, mut sxy) = (0.0, 0.0, 0.0);
        for &i in &sys_atoms {
            let d = pts[i] - m;
            sxx += d.x * d.x;
            syy += d.y * d.y;
            sxy += d.x * d.y;
        }
        if (sxx - syy).abs() + sxy.abs() > 0.05 * l * l {
            let tilt = (0.5 * (2.0 * sxy).atan2(sxx - syy)).to_degrees();
            let extra: Vec<f32> = (0..4).flat_map(|k| [-tilt + k as f32 * 90.0, tilt + k as f32 * 90.0]).map(|a| a.rem_euclid(360.0)).filter(off_grid).collect();
            turns.extend(extra);
        }
    }
    let mut best: Option<([i32; 9], bool, f32)> = None;
    for mirror in [false, true] {
        if mirror && !may_mirror {
            continue;
        }
        for &turn in &turns {
            let p = |i: usize| {
                let v = if mirror { vec2(-pts[i].x, pts[i].y) } else { pts[i] };
                rot(v, turn.to_radians())
            };
            let spread = |atoms: &[usize]| {
                let (mut x0, mut x1, mut y0, mut y1) = (f32::MAX, f32::MIN, f32::MAX, f32::MIN);
                for &i in atoms {
                    let v = p(i);
                    x0 = x0.min(v.x);
                    x1 = x1.max(v.x);
                    y0 = y0.min(v.y);
                    y1 = y1.max(v.y);
                }
                (x1 - x0) - (y1 - y0)
            };
            let mean = |atoms: &[usize]| atoms.iter().fold(Vec2::ZERO, |s, &i| s + p(i)) / atoms.len().max(1) as f32;
            let has = |r: &[usize], upright: bool| {
                (0..r.len()).any(|j| {
                    let d = p(r[(j + 1) % r.len()]) - p(r[j]);
                    (if upright { d.x } else { d.y }).abs() < 0.03 * d.length()
                })
            };
            let hexes: Vec<&&Vec<usize>> = sys_rings.iter().filter(|r| r.len() == 6).collect();
            let stand = if !leads {
                0
            } else if !hexes.is_empty() {
                hexes.iter().all(|r| has(r, true)) as i32
            } else if governs && sys_rings.len() == 1 && sys_rings[0].len() <= 8 {
                has(sys_rings[0], false) as i32
            } else {
                0
            };
            // A fused system lies level by the middles of its rings (its rows of rings), a
            // large ring by its atoms.
            let level = if governs && sys_rings.len() > 1 {
                let mids: Vec<Vec2> = sys_rings.iter().map(|r| mean(r)).collect();
                let (xs, ys) = (mids.iter().map(|m| m.x), mids.iter().map(|m| m.y));
                let width = xs.clone().fold(f32::MIN, f32::max) - xs.fold(f32::MAX, f32::min);
                let height = ys.clone().fold(f32::MIN, f32::max) - ys.fold(f32::MAX, f32::min);
                tenths(width - height)
            } else if governs && !sys_rings.is_empty() && sys_rings[0].len() >= 9 {
                tenths(spread(&sys_atoms))
            } else {
                0
            };
            // In a fused system the rings out of the row go to the upper right.
            let rise = if governs && sys_rings.len() > 1 {
                let m = mean(&sys_atoms);
                tenths(sys_atoms.iter().map(|&i| (p(i).x - m.x) * (m.y - p(i).y)).sum::<f32>() / (sys_atoms.len() as f32 * l))
            } else {
                0
            };
            // ... and the row itself to the lower left: the ring that stands out of it is the
            // one furthest right and up.
            let lean = if governs && sys_rings.len() > 2 {
                let mids: Vec<Vec2> = sys_rings.iter().map(|r| mean(r)).collect();
                let m = mids.iter().fold(Vec2::ZERO, |s, v| s + *v) / mids.len() as f32;
                let cube = |v: f32| v * v * v;
                tenths(mids.iter().map(|v| cube((v.x - m.x) / l) + cube((m.y - v.y) / l)).sum::<f32>() * l / mids.len() as f32)
            } else {
                0
            };
            let whole = tenths(spread(comp));
            let square = doc
                .bonds
                .iter()
                .filter(|b| inside.contains(&b.a))
                .filter(|b| {
                    let d = p(b.b) - p(b.a);
                    d.x.abs() < 0.03 * d.length() || d.y.abs() < 0.03 * d.length()
                })
                .count() as i32;
            let mut ups = 0;
            for b in doc.bonds.iter().filter(|b| b.order == 2 && inside.contains(&b.a)) {
                for (end, root) in [(b.a, b.b), (b.b, b.a)] {
                    if doc.atoms[end].el != C && doc.degree(end) == 1 && doc.degree(root) >= 3 && !ring_atoms.contains(&root) {
                        let d = p(end) - p(root);
                        ups += if d.y < -0.2 * l { 1 } else if d.y > 0.2 * l { -1 } else { 0 };
                    }
                }
            }
            let hetero = |i: usize| doc.atoms[i].el != C && doc.atoms[i].el != 1;
            let chain_hetero: Vec<usize> = comp.iter().copied().filter(|&i| hetero(i) && !ring_atoms.contains(&i)).collect();
            let mut sides = if chain_hetero.is_empty() { 0.0 } else { mean(&chain_hetero).x };
            let mut doubles = 0.0;
            if !sys_atoms.is_empty() {
                let rc = mean(&sys_atoms);
                sides += -rc.x + 0.5 * rc.y;
                let ring_hetero: Vec<usize> = sys_atoms.iter().copied().filter(|&i| hetero(i)).collect();
                if !ring_hetero.is_empty() {
                    let d = mean(&ring_hetero) - rc;
                    sides += if sys_rings.len() == 1 { 0.3 * d.x + d.y } else { d.x + 0.3 * d.y };
                }
                // Smaller rings to the right of larger ones.
                let least = sys_rings.iter().map(|r| r.len()).min().unwrap_or(0);
                if sys_rings.iter().any(|r| r.len() > least) {
                    let small: Vec<usize> = sys_rings.iter().filter(|r| r.len() == least).flat_map(|r| r.iter().copied()).collect();
                    sides += mean(&small).x - rc.x;
                }
                if sys_rings.len() == 1 {
                    let r = sys_rings[0];
                    for j in 0..r.len() {
                        let (a, b) = (r[j], r[(j + 1) % r.len()]);
                        if doc.find_bond(a, b).is_some_and(|x| doc.bonds[x].order == 2) {
                            let m = (p(a) + p(b)) * 0.5 - rc;
                            doubles += -m.x - 0.5 * m.y;
                        }
                    }
                }
            }
            let key = [stand, level, rise, lean, whole, square, ups, tenths(sides), tenths(doubles)];
            if best.as_ref().is_none_or(|b| key > b.0) {
                best = Some((key, mirror, turn));
            }
        }
    }
    let Some((_, mirror, turn)) = best else { return };
    if !mirror && turn == 0.0 {
        return;
    }
    for &i in comp {
        let v = if mirror { vec2(-pts[i].x, pts[i].y) } else { pts[i] };
        doc.atoms[i].pos = (c + rot(v, turn.to_radians())).to_pos2();
    }
}

/// Orient the parts of a drawing again and put them side by side: for a drawing whose shape
/// was changed after `layout` (a double bond turned to the configuration written). Letters that
/// meet are parted if `part` says so.
pub fn reorient(doc: &mut Doc, part: bool) {
    let rings = sssr(doc);
    let comps = doc.fragments();
    let rows = crate::rows::find(doc, &rings);
    let adj = doc.adjacency();
    for comp in &comps {
        orient(doc, comp, &rings);
        if part {
            rows.level(doc, comp);
            crate::rows::settle(doc, comp, &rings, &adj);
        }
    }
    if !comps.is_empty() {
        arrange_parts(doc, &comps);
    }
}

/// Put the parts of a drawing of several parts (a salt, a hydrate) side by side (IUPAC 2008,
/// GR-7.2): the larger part to the left; of parts of like size the cation; two or more ions
/// of one atom each in a column beside a larger part, where the column is no taller than it.
fn arrange_parts(doc: &mut Doc, comps: &[Vec<usize>]) {
    let bounds = |doc: &Doc, comp: &[usize]| {
        comp.iter().fold(egui::Rect::NOTHING, |mut r, &i| {
            r.extend_with(doc.atoms[i].pos);
            r
        })
    };
    let shift = |doc: &mut Doc, comp: &[usize], d: Vec2| {
        for &i in comp {
            doc.atoms[i].pos += d;
        }
    };
    let mut order: Vec<usize> = (0..comps.len()).collect();
    if comps.len() > 1 {
        let charge = |c: &Vec<usize>| c.iter().map(|&i| doc.atoms[i].charge as i32).sum::<i32>().signum();
        order.sort_by_key(|&i| (std::cmp::Reverse(comps[i].len().ilog2()), std::cmp::Reverse(charge(&comps[i]))));
    }
    let gap = BOND_LEN * 2.0;
    let main = bounds(doc, &comps[order[0]]);
    let mid = main.center().y;
    let singles: Vec<usize> = order[1..].iter().copied().filter(|&i| comps[i].len() == 1).collect();
    let step = BOND_LEN * 1.3;
    let column = singles.len() >= 2 && comps[order[0]].len() > 1 && (singles.len() - 1) as f32 * step <= main.height() + BOND_LEN * 0.5;
    let mut x = 0.0f32;
    for &i in &order {
        if column && singles.contains(&i) {
            continue;
        }
        let b = bounds(doc, &comps[i]);
        shift(doc, &comps[i], vec2(x - b.min.x, mid - b.center().y));
        x += b.width() + gap;
    }
    if column {
        let top = mid - (singles.len() - 1) as f32 * step / 2.0;
        for (j, &i) in singles.iter().enumerate() {
            let at = doc.atoms[comps[i][0]].pos;
            shift(doc, &comps[i], vec2(x - at.x, top + j as f32 * step - at.y));
        }
    }
}

/// Two rings with a chain of three or more atoms in common: a bridged bicycle, three bridges
/// between two bridgeheads.
struct Bicycle {
    /// The two rings, as numbered in the ring list.
    rings: (usize, usize),
    heads: (usize, usize),
    /// The three bridges, each from the first bridgehead to the second, with what hangs on them.
    bridges: [Vec<usize>; 3],
    loads: [usize; 3],
}

impl Bicycle {
    fn atoms(&self) -> Vec<usize> {
        let mut v = vec![self.heads.0, self.heads.1];
        for b in &self.bridges {
            v.extend(b);
        }
        v
    }

    /// Which bridge is drawn inside the ring the other two make (ring drawings, GR-3.3.4 of
    /// the IUPAC recommendations of 2008): the choice that leaves a six-membered ring whole
    /// comes first, then the bridge that carries least, then the shortest one. `through` is an
    /// atom already drawn, which has to be on the outer ring.
    fn choice(&self, through: Option<usize>) -> Option<usize> {
        (0..3)
            .filter(|&k| through.is_none_or(|a| !self.bridges[k].contains(&a)))
            .min_by_key(|&k| {
                let ring: usize = 2 + (0..3).filter(|&j| j != k).map(|j| self.bridges[j].len()).sum::<usize>();
                (ring != 6, self.loads[k], self.bridges[k].len(), ring)
            })
    }

    /// A one-atom bridge with two groups on it, which needs more room inside the ring.
    fn crowded(&self, k: usize) -> bool {
        self.bridges[k].len() == 1 && self.loads[k] >= 2
    }

    /// The outer ring in order, and the ring whose remaining atoms are the inside bridge.
    fn drawing(&self, k: usize) -> (Vec<usize>, Vec<usize>) {
        // The inside bridge is bent towards the second of the two outer bridges: the one that
        // carries less, so that what hangs on the inside bridge comes out where there is room.
        let mut others: Vec<usize> = (0..3).filter(|&j| j != k).collect();
        others.sort_by_key(|&j| std::cmp::Reverse(self.loads[j]));
        let mut base = vec![self.heads.0];
        base.extend(&self.bridges[others[0]]);
        base.push(self.heads.1);
        base.extend(self.bridges[others[1]].iter().rev());
        let mut inside = vec![self.heads.0];
        inside.extend(&self.bridges[k]);
        inside.push(self.heads.1);
        inside.extend(self.bridges[others[0]].iter().rev());
        (base, inside)
    }
}

fn bicycles(doc: &Doc, rings: &[Vec<usize>]) -> Vec<Bicycle> {
    let mut found: Vec<Bicycle> = Vec::new();
    let mut times = vec![0usize; rings.len()];
    for i in 0..rings.len() {
        for j in i + 1..rings.len() {
            let n = rings[i].len();
            let shared = |a: usize| rings[j].contains(&a);
            let count = rings[i].iter().filter(|&&a| shared(a)).count();
            if count < 3 || count >= n || count >= rings[j].len() {
                continue;
            }
            // The shared atoms have to be one run of the ring.
            let Some(first) = (0..n).find(|&k| shared(rings[i][k]) && !shared(rings[i][(k + n - 1) % n])) else { continue };
            let run: Vec<usize> = (0..count).map(|k| rings[i][(first + k) % n]).collect();
            if !run.iter().all(|&a| shared(a)) {
                continue;
            }
            let (p, q) = (run[0], run[count - 1]);
            let middle: Vec<usize> = run[1..count - 1].to_vec();
            // The rest of each ring, from the first bridgehead to the second.
            let mut own_i: Vec<usize> = (count..n).map(|k| rings[i][(first + k) % n]).collect();
            own_i.reverse();
            let m = rings[j].len();
            let Some(at) = rings[j].iter().position(|&a| a == p) else { continue };
            let step = if run.contains(&rings[j][(at + 1) % m]) { m - 1 } else { 1 };
            let mut own_j = Vec::new();
            let mut k = (at + step) % m;
            while rings[j][k] != q && own_j.len() <= m {
                own_j.push(rings[j][k]);
                k = (k + step) % m;
            }
            if own_j.len() != m - count || own_i.is_empty() || own_j.is_empty() || doc.find_bond(p, q).is_some() {
                continue;
            }
            let all: Vec<usize> = [vec![p, q], middle.clone(), own_i.clone(), own_j.clone()].concat();
            let load = |b: &Vec<usize>| -> usize { b.iter().map(|&a| doc.neighbors(a).iter().filter(|x| !all.contains(x)).count()).sum() };
            let loads = [load(&middle), load(&own_i), load(&own_j)];
            times[i] += 1;
            times[j] += 1;
            found.push(Bicycle { rings: (i, j), heads: (p, q), bridges: [middle, own_i, own_j], loads });
        }
    }
    // A ring that belongs to two such pairs is part of something larger; the general layout has it.
    found.retain(|u| times[u.rings.0] == 1 && times[u.rings.1] == 1);
    found
}

/// A ring as a regular polygon, a corner at the top; with `level`, a ring of four or eight
/// atoms is turned to stand on a bond like the others (IUPAC 2008, GR-3.4.2).
fn place_polygon(doc: &mut Doc, ring: &[usize], level: Option<()>, placed: &mut [bool], center: Pos2) {
    use std::f32::consts::{PI, TAU};
    let n = ring.len();
    let r = BOND_LEN / (2.0 * (PI / n as f32).sin());
    let turn = if level.is_some() && (n == 4 || n == 8) { PI / n as f32 } else { 0.0 };
    for (k, &a) in ring.iter().enumerate() {
        let ang = -PI / 2.0 + turn + TAU * k as f32 / n as f32;
        doc.atoms[a].pos = center + vec2(ang.cos(), ang.sin()) * r;
        placed[a] = true;
    }
}

/// Place a ring that shares one or more already-placed atoms.
fn place_ring_from(doc: &mut Doc, ring: &[usize], placed: &mut [bool]) {
    use std::f32::consts::{PI, TAU};
    let n = ring.len();
    let r = BOND_LEN / (2.0 * (PI / n as f32).sin());
    let apothem = BOND_LEN / (2.0 * (PI / n as f32).tan());
    let placed_idx: Vec<usize> = (0..n).filter(|&k| placed[ring[k]]).collect();
    if placed_idx.len() == n {
        return;
    }
    // Look for a placed edge (k, k+1).
    let edge = (0..n).find(|&k| placed[ring[k]] && placed[ring[(k + 1) % n]]);
    if let Some(k) = edge {
        let a = ring[k];
        let b = ring[(k + 1) % n];
        let pa = doc.atoms[a].pos;
        let pb = doc.atoms[b].pos;
        let mid = pa + (pb - pa) * 0.5;
        let mut nrm = rot((pb - pa).normalized(), PI / 2.0);
        // Away from the other placed neighbours.
        let mut side = 0.0;
        for x in doc.neighbors(a).into_iter().chain(doc.neighbors(b)) {
            if x != a && x != b && placed[x] {
                side += (doc.atoms[x].pos - mid).dot(nrm);
            }
        }
        if side > 0.0 {
            nrm = -nrm;
        }
        let c = mid + nrm * apothem;
        let a0 = (pa - c).y.atan2((pa - c).x);
        let a1 = (pb - c).y.atan2((pb - c).x);
        let s = if crate::doc::norm_angle(a1 - a0) < PI { 1.0 } else { -1.0 };
        // A bridged ring: some of its atoms already lie where no regular polygon on this edge
        // would have them. The polygon would then stretch a bond across the ring; the atoms
        // still to be placed go on an arc between the two placed atoms they join instead.
        let bridged = (0..n).any(|j| {
            let atom = ring[(k + n - j) % n];
            let ang = a0 - s * TAU * j as f32 / n as f32;
            placed[atom] && (doc.atoms[atom].pos - (c + vec2(ang.cos(), ang.sin()) * r)).length() > BOND_LEN * 0.2
        });
        if bridged {
            place_bridges(doc, ring, placed, false);
            return;
        }
        // Walk backwards from a so that ring order is respected.
        for j in 0..n {
            let idx = (k + n - j) % n;
            let atom = ring[idx];
            if !placed[atom] {
                let ang = a0 - s * TAU * j as f32 / n as f32;
                doc.atoms[atom].pos = c + vec2(ang.cos(), ang.sin()) * r;
                placed[atom] = true;
            }
        }
        return;
    }
    // Spiro: one shared atom.
    let k = placed_idx[0];
    let a = ring[k];
    let p = doc.atoms[a].pos;
    let others: Vec<Vec2> = doc
        .neighbors(a)
        .into_iter()
        .filter(|x| placed[*x])
        .map(|x| (doc.atoms[x].pos - p).normalized())
        .collect();
    let dir = if others.is_empty() {
        vec2(0.0, -1.0)
    } else {
        let s: Vec2 = others.iter().fold(Vec2::ZERO, |acc, d| acc + *d);
        if s.length() < 1e-3 { rot(others[0], PI / 2.0) } else { -s.normalized() }
    };
    let c = p + dir * r;
    let a0 = (p - c).y.atan2((p - c).x);
    for j in 1..n {
        let atom = ring[(k + j) % n];
        if !placed[atom] {
            let ang = a0 + TAU * j as f32 / n as f32;
            doc.atoms[atom].pos = c + vec2(ang.cos(), ang.sin()) * r;
            placed[atom] = true;
        }
    }
}

/// The atoms of a bridged ring that are not placed yet: each run of them is a bridge between
/// two placed atoms and goes on an arc of ordinary bonds from one to the other, on the side
/// where it keeps clear of what is already drawn, or on a flatter line where neither side is
/// free (the third bridge of bicyclo[2.2.2]octane).
fn place_bridges(doc: &mut Doc, ring: &[usize], placed: &mut [bool], roomy: bool) {
    let n = ring.len();
    let Some(first) = (0..n).find(|&k| placed[ring[k]] && !placed[ring[(k + 1) % n]]) else { return };
    let mut k = first;
    loop {
        // The run k+1 .. k+m of unplaced atoms, between ring[k] and ring[k+m+1].
        let mut m = 0;
        while !placed[ring[(k + m + 1) % n]] {
            m += 1;
        }
        if m > 0 {
            let (pa, pb) = (doc.atoms[ring[k]].pos, doc.atoms[ring[(k + m + 1) % n]].pos);
            let chord = pb - pa;
            let dist = chord.length().max(1e-3);
            let along = chord / dist;
            let nrm = rot(along, std::f32::consts::PI / 2.0);
            // The arc of m + 1 bonds over the chord: the angle each bond subtends, by bisection.
            let want = dist / BOND_LEN;
            let seg = (m + 1) as f32;
            let arc: Vec<Vec2> = if want >= seg {
                (1..=m).map(|j| along * (dist * j as f32 / seg)).collect()
            } else {
                let (mut lo, mut hi) = (1e-4f32, std::f32::consts::TAU / seg);
                for _ in 0..40 {
                    let mid = (lo + hi) / 2.0;
                    if (seg * mid / 2.0).sin() / (mid / 2.0).sin() > want { lo = mid } else { hi = mid }
                }
                let theta = (lo + hi) / 2.0;
                let rad = BOND_LEN / (2.0 * (theta / 2.0).sin());
                // Centre below the chord, the arc above it.
                let half = seg * theta / 2.0;
                let centre = along * (dist / 2.0) - nrm * (rad * half.cos());
                (1..=m)
                    .map(|j| {
                        let a = half - theta * j as f32;
                        centre + along * (-rad * a.sin()) + nrm * (rad * a.cos())
                    })
                    .collect()
            };
            let flat: Vec<Vec2> = (1..=m).map(|j| along * (dist * j as f32 / seg) + nrm * (BOND_LEN * 0.33)).collect();
            let mirror = |v: &Vec<Vec2>| -> Vec<Vec2> { v.iter().map(|p| *p - nrm * (2.0 * p.dot(nrm))).collect() };
            let clear = |v: &Vec<Vec2>| -> f32 {
                let mut least = f32::MAX;
                for p in v {
                    for (i, a) in doc.atoms.iter().enumerate() {
                        if placed[i] && i != ring[k] && i != ring[(k + m + 1) % n] {
                            least = least.min((a.pos - (pa + *p)).length());
                        }
                    }
                }
                least
            };
            // A bridge that would lie straight along the chord is bent aside: three atoms in a
            // line with a bond between the outer two cannot be read.
            let bent: Vec<Vec2> = (1..=m).map(|j| along * (dist * j as f32 / seg) + nrm * (BOND_LEN * if roomy { 0.5 } else { 0.36 })).collect();
            let tries = if want >= seg - 0.02 { [bent.clone(), mirror(&bent), flat.clone(), mirror(&flat)] } else { [arc.clone(), mirror(&arc), flat.clone(), mirror(&flat)] };
            let pick = tries
                .iter()
                .find(|v| clear(v) >= BOND_LEN * 0.52)
                .or_else(|| tries.iter().max_by(|x, y| clear(x).partial_cmp(&clear(y)).unwrap_or(std::cmp::Ordering::Equal)))
                .cloned()
                .unwrap_or(arc);
            for (j, p) in pick.iter().enumerate() {
                let atom = ring[(k + j + 1) % n];
                doc.atoms[atom].pos = pa + *p;
                placed[atom] = true;
            }
        }
        k = (k + m + 1) % n;
        if k == first || (0..n).all(|j| placed[ring[j]]) {
            break;
        }
        // On to the next placed atom followed by an unplaced one.
        let mut guard = 0;
        while !(placed[ring[k]] && !placed[ring[(k + 1) % n]]) && guard < n {
            k = (k + 1) % n;
            guard += 1;
        }
        if guard == n {
            break;
        }
    }
}

fn has_overlaps(doc: &Doc, atoms: &[usize]) -> bool {
    for (x, &i) in atoms.iter().enumerate() {
        for &j in &atoms[x + 1..] {
            if (doc.atoms[i].pos - doc.atoms[j].pos).length() < BOND_LEN * 0.5 {
                return true;
            }
        }
    }
    false
}

/// Tidy up bond lengths and angles of the given atoms (others stay where they are).
pub fn relax(doc: &mut Doc, atoms: &[usize], iters: usize, keep_center: bool) {
    relax_with(doc, atoms, iters, keep_center, false);
}

/// The groups on the two ends of each double bond, as they stand to each other: on one side
/// (2 bond lengths apart) or on opposite sides (√7). Not of the bonds of small rings.
fn across_double_bonds(doc: &Doc, adj: &[Vec<(usize, usize)>], rings: &[Vec<usize>]) -> Vec<(usize, usize, bool)> {
    let mut out = Vec::new();
    for b in doc.bonds.iter().filter(|b| b.order == 2) {
        if rings.iter().any(|r| r.len() < 8 && r.contains(&b.a) && r.contains(&b.b)) {
            continue;
        }
        let axis = doc.atoms[b.b].pos - doc.atoms[b.a].pos;
        let side = |x: usize, from: usize| {
            let v = doc.atoms[x].pos - doc.atoms[from].pos;
            Some(axis.x * v.y - axis.y * v.x).filter(|s| s.abs() > 0.1 * axis.length() * v.length()).map(|s| s > 0.0)
        };
        for x in adj[b.a].iter().map(|x| x.0).filter(|&x| x != b.b) {
            for y in adj[b.b].iter().map(|y| y.0).filter(|&y| y != b.a && y != x) {
                if let (Some(s), Some(t)) = (side(x, b.a), side(y, b.b)) {
                    out.push((x, y, s == t));
                }
            }
        }
    }
    out
}

/// `relax`, where `hold` keeps the groups on their sides of the double bonds. A large ring with
/// an E double bond then has no regular shape to go to.
fn relax_with(doc: &mut Doc, atoms: &[usize], iters: usize, keep_center: bool, hold: bool) {
    use std::f32::consts::PI;
    let set: HashSet<usize> = atoms.iter().copied().collect();
    let rings = sssr(doc);
    let l = BOND_LEN;
    let mut cons: Vec<(usize, usize, f32, f32)> = Vec::new(); // i, j, target, weight
    let mut pairs: HashSet<(usize, usize)> = HashSet::new();
    let key = |a: usize, b: usize| if a < b { (a, b) } else { (b, a) };
    for b in &doc.bonds {
        if set.contains(&b.a) || set.contains(&b.b) {
            cons.push((b.a, b.b, l, 1.0));
            pairs.insert(key(b.a, b.b));
        }
    }
    let adj = doc.adjacency();
    let across = if hold { across_double_bonds(doc, &adj, &rings) } else { Vec::new() };
    // Ring shape: all pairs in the ring at regular polygon distances.
    for r in &rings {
        if !r.iter().any(|a| set.contains(a)) || r.len() > 7 && across.iter().any(|x| !x.2 && r.contains(&x.0) && r.contains(&x.1)) {
            continue;
        }
        let n = r.len();
        let rad = l / (2.0 * (PI / n as f32).sin());
        for x in 0..n {
            for y in x + 1..n {
                let k = (y - x).min(n - (y - x));
                if k == 1 {
                    continue;
                }
                let t = 2.0 * rad * (PI * k as f32 / n as f32).sin();
                if pairs.insert(key(r[x], r[y])) {
                    cons.push((r[x], r[y], t, 0.8));
                }
            }
        }
    }
    for (x, y, same) in across {
        if pairs.insert(key(x, y)) {
            cons.push((x, y, if same { 2.0 * l } else { 7f32.sqrt() * l }, 0.5));
        }
    }
    // Angles at each atom. (A row of acid centres is straight.)
    let rows = crate::rows::find(doc, &rings);
    let straight = rows.lines(doc, atoms);
    for &c in atoms {
        let nb: Vec<usize> = adj[c].iter().map(|x| x.0).collect();
        let deg = nb.len();
        let linear = adj[c].iter().any(|x| doc.bonds[x.1].order == 3)
            || adj[c].iter().filter(|x| doc.bonds[x.1].order == 2).count() >= 2;
        // Where each neighbour stands in the round about the atom.
        let turn = |k: usize| {
            let d = doc.atoms[nb[k]].pos - doc.atoms[c].pos;
            crate::doc::norm_angle(d.y.atan2(d.x))
        };
        let place: Vec<usize> = (0..deg).map(|k| (0..deg).filter(|&o| (turn(o), o) < (turn(k), k)).count()).collect();
        for x in 0..deg {
            for y in x + 1..deg {
                let (i, j) = (nb[x], nb[y]);
                if pairs.contains(&key(i, j)) {
                    continue;
                }
                let ang = if linear && deg == 2 {
                    PI
                } else if let Some(a) = rows.angle(doc, c, i, j) {
                    a
                } else if deg <= 3 {
                    2.0 * PI / 3.0
                } else if deg == 4 {
                    // Spread evenly, allowing ring angles to win.
                    PI / 2.0
                } else {
                    // Five or more keep their order (PF6⁻, a pentafluorosulfanyl group).
                    let apart = place[x].abs_diff(place[y]);
                    2.0 * PI * apart.min(deg - apart) as f32 / deg as f32
                };
                let t = 2.0 * l * (ang / 2.0).sin();
                pairs.insert(key(i, j));
                cons.push((i, j, t, 0.5));
            }
        }
    }
    let center_before = centroid(doc, atoms);
    for it in 0..iters {
        let k = 0.5;
        for &(i, j, t, w) in &cons {
            let d = doc.atoms[j].pos - doc.atoms[i].pos;
            let len = d.length().max(1e-3);
            let corr = d * ((len - t) / len) * k * w;
            let mi = set.contains(&i);
            let mj = set.contains(&j);
            match (mi, mj) {
                (true, true) => {
                    doc.atoms[i].pos += corr * 0.5;
                    doc.atoms[j].pos -= corr * 0.5;
                }
                (true, false) => doc.atoms[i].pos += corr,
                (false, true) => doc.atoms[j].pos -= corr,
                _ => {}
            }
        }
        // (Lengths alone hardly pull a bent line straight.)
        for line in &straight {
            let (first, last) = (line[0], line[line.len() - 1]);
            for (k, &a) in line.iter().enumerate().take(line.len() - 1).skip(1) {
                let t = k as f32 / (line.len() - 1) as f32;
                let off = doc.atoms[first].pos + (doc.atoms[last].pos - doc.atoms[first].pos) * t - doc.atoms[a].pos;
                for (i, by) in [(a, 0.25), (first, -0.25 * (1.0 - t)), (last, -0.25 * t)] {
                    if set.contains(&i) {
                        doc.atoms[i].pos += off * by;
                    }
                }
            }
        }
        // Push apart atoms that are too close.
        if it % 2 == 0 {
            for (x, &i) in atoms.iter().enumerate() {
                for &j in &atoms[x + 1..] {
                    if pairs.contains(&key(i, j)) {
                        continue;
                    }
                    let d = doc.atoms[j].pos - doc.atoms[i].pos;
                    let len = d.length();
                    let min = l * 1.2;
                    if len < min {
                        let dir = if len < 1e-3 { vec2(((i * 7 + j) % 5) as f32 - 2.0, 1.0).normalized() } else { d / len };
                        let push = dir * (min - len) * 0.25;
                        doc.atoms[i].pos -= push;
                        doc.atoms[j].pos += push;
                    }
                }
            }
        }
    }
    if keep_center {
        let c = centroid(doc, atoms);
        let shift = center_before - c;
        for &i in atoms {
            doc.atoms[i].pos += shift;
        }
    }
}

pub fn centroid(doc: &Doc, atoms: &[usize]) -> Pos2 {
    if atoms.is_empty() {
        return Pos2::ZERO;
    }
    let s = atoms.iter().fold(Vec2::ZERO, |acc, &i| acc + doc.atoms[i].pos.to_vec2());
    (s / atoms.len() as f32).to_pos2()
}

/// The atoms of a chain that was drawn in one line step aside by turns, for nothing else says to
/// which side it bends. (Not those that are in line by nature: at a triple bond, between two double
/// bonds, in a row of acid centres, at a metal.)
fn bend_lines(doc: &mut Doc, atoms: &[usize]) {
    let adj = doc.adjacency();
    let rows = crate::rows::find(doc, &sssr(doc));
    let aside = |c: usize| -> Option<Vec2> {
        let [(a, x), (b, y)] = adj[c][..] else { return None };
        let orders = (doc.bonds[x].order, doc.bonds[y].order);
        if orders.0 == 3 || orders.1 == 3 || orders == (2, 2) || crate::doc::is_metal_el(doc.atoms[c].el) || rows.angle(doc, c, a, b).is_some() {
            return None;
        }
        let (p, q) = (doc.atoms[a].pos - doc.atoms[c].pos, doc.atoms[b].pos - doc.atoms[c].pos);
        let sine = (p.x * q.y - p.y * q.x) / (p.length() * q.length()).max(1e-6);
        // (The same direction for both ways along the line.)
        let along = if q.x < -1e-3 || q.x.abs() <= 1e-3 && q.y < 0.0 { -q } else { q };
        (sine.abs() < 0.02 && p.dot(q) < 0.0).then(|| vec2(-along.y, along.x).normalized())
    };
    let mut by: HashMap<usize, Vec2> = HashMap::new();
    for &start in atoms {
        let mut todo = vec![(start, 1.0)];
        while let Some((c, side)) = todo.pop() {
            if by.contains_key(&c) || !atoms.contains(&c) {
                continue;
            }
            if let Some(n) = aside(c) {
                by.insert(c, n * side * 0.1 * BOND_LEN);
                todo.extend(adj[c].iter().map(|x| (x.0, -side)));
            }
        }
    }
    by.into_iter().for_each(|(c, d)| doc.atoms[c].pos += d);
}

/// Clean up a structure: regularise bond lengths and angles.
pub fn clean(doc: &mut Doc, atoms: &[usize]) {
    if crate::variable::any(doc) {
        // Rings and groups first, each by itself; then the groups go back to their rings.
        let held = crate::variable::held(doc);
        let points: HashSet<usize> = (0..doc.atoms.len()).filter(|&i| crate::variable::is_point(doc, i)).collect();
        let keep: Vec<usize> = (0..doc.atoms.len()).filter(|i| !points.contains(i)).collect();
        let mut rest = doc.clone();
        rest.remove_atoms(&points);
        let part: Vec<usize> = (0..keep.len()).filter(|&k| atoms.contains(&keep[k])).collect();
        clean(&mut rest, &part);
        for (k, &i) in keep.iter().enumerate() {
            doc.atoms[i].pos = rest.atoms[k].pos;
        }
        crate::variable::tidy(doc, atoms, &held, false);
        return;
    }
    let frags = doc.fragments();
    for f in frags {
        let part: Vec<usize> = f.iter().copied().filter(|i| atoms.contains(i)).collect();
        if part.len() < 2 {
            continue;
        }
        // The compound stays the same. In a crowded place, or in a large ring, a double bond may
        // be turned over on the way: then its groups are held on their sides in a second trial,
        // and if that does not help either this part stays as it was drawn. A double bond drawn in
        // one line with its groups says nothing of its configuration, and goes on saying nothing,
        // with a wavy bond.
        let whole = crate::doc::Selection { atoms: f.iter().copied().collect(), ..Default::default() };
        let order: Vec<usize> = whole.atoms.iter().copied().collect();
        let before: Vec<Pos2> = part.iter().map(|&i| doc.atoms[i].pos).collect();
        let first = doc.extract(&whole);
        let said = crate::formats::write_smiles_stereo(&first);
        for hold in [false, true] {
            bend_lines(doc, &part);
            relax_with(doc, &part, 500, true, hold);
            let mut now = doc.extract(&whole);
            if crate::formats::write_smiles_stereo(&now) == said {
                break;
            }
            crate::cip::keep_open(&first, &mut now);
            if crate::cip::still_says(&first, &now) {
                for b in now.bonds.iter().filter(|b| b.stereo == crate::doc::Stereo::Wavy) {
                    let (x, y) = (order[b.a], order[b.b]);
                    if let Some(k) = doc.find_bond(x, y).filter(|&k| doc.bonds[k].stereo == crate::doc::Stereo::None) {
                        let bond = &mut doc.bonds[k];
                        (bond.a, bond.b, bond.stereo) = (x, y, crate::doc::Stereo::Wavy);
                    }
                }
                break;
            }
            part.iter().zip(&before).for_each(|(&i, p)| doc.atoms[i].pos = *p);
        }
    }
}

/// Clean Up draws chain carbons skeletally: "CH3", "CH2" and "CH" written on bonded carbons
/// (shown or typed as a label) go. Methane on its own, labelled isotopes, charges and
/// radicals keep their symbol.
pub fn hide_carbon_labels(doc: &mut Doc, atoms: &[usize]) {
    for &i in atoms {
        if doc.degree(i) == 0 {
            continue;
        }
        // Ethane, ethene and ethyne keep both symbols: without them the bond is a stray line.
        // So does a methyl group at an unstated place of a ring.
        if let [n] = doc.neighbors(i)[..] {
            if crate::variable::is_point(doc, n) {
                continue;
            }
            if doc.atoms[i].el == crate::elements::C && doc.atoms[n].el == crate::elements::C && doc.degree(n) == 1 && doc.atoms[i].show && doc.atoms[i].label.is_none() {
                continue;
            }
        }
        let a = &mut doc.atoms[i];
        if a.monomer.is_some() {
            continue;
        }
        if let Some(l) = a.label.as_deref() {
            if matches!(l.trim(), "CH3" | "H3C" | "CH2" | "H2C" | "CH" | "HC" | "C") {
                a.simplify_label();
            }
        }
        if a.el == crate::elements::C && a.label.is_none() && a.show && a.isotope == 0 && a.charge == 0 && a.radical == 0 {
            a.show = false;
        }
    }
}

#[derive(Default, Clone)]
pub struct Properties {
    pub heavy_atoms: usize,
    pub rings: usize,
    pub donors: usize,
    pub acceptors: usize,
    pub rotatable: usize,
}

pub fn properties(doc: &Doc, atoms: &[usize]) -> Properties {
    if let Some((d, part)) = crate::variable::settled_part(doc, atoms) {
        return properties(&d, &part);
    }
    let set: HashSet<usize> = atoms.iter().copied().collect();
    if atoms.iter().any(|&i| labels::at(doc, i).is_some()) {
        let (d, owner) = crate::formats::expand_owned(doc, &|_, i| set.contains(&i));
        return plain_properties(&d, &(0..d.atoms.len()).filter(|&k| set.contains(&owner[k])).collect::<Vec<_>>());
    }
    plain_properties(doc, atoms)
}

fn plain_properties(doc: &Doc, atoms: &[usize]) -> Properties {
    let set: HashSet<usize> = atoms.iter().copied().collect();
    let rings = sssr(doc);
    let rb = ring_bonds(doc, &rings);
    let mut p = Properties::default();
    for &i in atoms {
        let a = &doc.atoms[i];
        if let Some(l) = &a.label {
            if let Some(f) = label_formula(l) {
                p.heavy_atoms += f.iter().filter(|(z, _)| **z != 1).map(|(_, n)| *n as usize).sum::<usize>();
                p.acceptors += f.get(&7).copied().unwrap_or(0) as usize + f.get(&8).copied().unwrap_or(0) as usize;
                if l == "OH" || l == "NH2" || l == "NH" || l == "CO2H" || l == "COOH" || l == "SH" {
                    p.donors += 1;
                }
            }
            continue;
        }
        if a.el != 1 {
            p.heavy_atoms += 1;
        }
        if a.el == 7 || a.el == 8 {
            p.acceptors += 1;
            if doc.implicit_h(i) > 0 {
                p.donors += 1;
            }
        }
    }
    p.rings = rings.iter().filter(|r| r.iter().all(|a| set.contains(a))).count();
    for (bi, b) in doc.bonds.iter().enumerate() {
        if !set.contains(&b.a) || !set.contains(&b.b) || b.order != 1 || rb.contains(&bi) {
            continue;
        }
        let heavy_deg = |i: usize| doc.neighbors(i).iter().filter(|&&x| doc.atoms[x].el != 1).count()
            + if doc.atoms[i].label.is_some() { 1 } else { 0 };
        if heavy_deg(b.a) > 1 && heavy_deg(b.b) > 1 {
            p.rotatable += 1;
        }
    }
    p
}

/// Bounding box helper for fresh structures from text: centre them at `at`.
pub fn center_at(doc: &mut Doc, at: Pos2) {
    if let Some(r) = doc.bounds_of(None) {
        let d = at - r.center();
        let all = doc.select_all();
        doc.translate(&all, d);
    }
}
