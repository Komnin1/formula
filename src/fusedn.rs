//! Catafused ring systems of any number of rings (IUPAC 2013, P-25.3): the rings share one bond
//! each, no atom belongs to three of them, and every atom lies on the periphery.
//!
//! This module holds the two pieces the other fusion modules do for their own shapes only:
//!
//! - `decompose`: the periphery, the fusion bonds and the rings of such a system;
//! - `numberings`: every peripheral numbering the rules allow, best first, fusion atoms taking
//!   the locant before them with "a", "b" (P-25.3.3).
//!
//! The numbering follows P-25.3.3.1.2 as a set of criteria rather than by drawing the system:
//! heteroatoms as low as possible, then in the order O, S, Se, Te, N…, then fusion carbons, then
//! fusion heteroatoms, then the atoms of the ring the numbering starts in. Where those leave a
//! tie — a carbocycle drawn in a row, say — the orientation rules would decide, and the system's
//! own drawing is not here to ask, so `numberings` returns every tied candidate and the caller
//! keeps the one that matches a name it already knows.

use crate::hetero::Template;
use crate::spirofused::HETERO;

const C: u8 = 6;

thread_local! {
    /// Set while a name made here is being read back, to keep that reading from asking for a
    /// name again.
    static VERIFYING: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Whether a name made here is being read back just now.
pub(crate) fn verifying() -> bool {
    VERIFYING.with(|v| v.get())
}

/// The periphery of a catafused system: a cycle through every atom.
pub(crate) fn periphery(adj: &[Vec<usize>]) -> Option<Vec<usize>> {
    let n = adj.len();
    if n == 0 {
        return None;
    }
    let mut path = vec![0usize];
    let mut used = vec![false; n];
    used[0] = true;
    fn go(path: &mut Vec<usize>, used: &mut Vec<bool>, adj: &[Vec<usize>], steps: &mut usize) -> bool {
        *steps += 1;
        if *steps > 200_000 {
            return false;
        }
        let n = adj.len();
        let last = *path.last().unwrap();
        if path.len() == n {
            return adj[last].contains(&path[0]);
        }
        for &v in &adj[last] {
            if !used[v] {
                used[v] = true;
                path.push(v);
                if go(path, used, adj, steps) {
                    return true;
                }
                path.pop();
                used[v] = false;
            }
        }
        false
    }
    let mut steps = 0;
    go(&mut path, &mut used, adj, &mut steps).then_some(path)
}

/// A fused ring system: its periphery in order, its fusion bonds, its rings, and the atoms
/// inside, which a peri-fused system has and an ortho-fused one has not.
pub struct Cata {
    pub cyc: Vec<usize>,
    pub chords: Vec<(usize, usize)>,
    pub rings: Vec<Vec<usize>>,
    pub interior: Vec<usize>,
}

impl Cata {
    pub fn is_fusion(&self, a: usize) -> bool {
        self.chords.iter().any(|c| c.0 == a || c.1 == a)
    }
}

/// The rings of a fused system: a smallest set of smallest rings, found by taking the shortest
/// cycles first and keeping those that are not the sum of the ones already taken.
pub(crate) fn sssr(adj: &[Vec<usize>]) -> Option<Vec<Vec<usize>>> {
    let n = adj.len();
    let mut bonds: Vec<(usize, usize)> = Vec::new();
    for a in 0..n {
        for &b in &adj[a] {
            if a < b {
                bonds.push((a, b));
            }
        }
    }
    if bonds.len() > 120 {
        return None;
    }
    let want = bonds.len() + 1 - n;
    let bond_at = |a: usize, b: usize| bonds.iter().position(|&(x, y)| (x, y) == (a.min(b), a.max(b)));
    // Every simple cycle up to ten atoms, shortest first, as a set of bonds.
    let mut cycles: Vec<(usize, Vec<usize>, u128)> = Vec::new();
    for start in 0..n {
        let mut path = vec![start];
        let mut seen = vec![false; n];
        seen[start] = true;
        fn walk(path: &mut Vec<usize>, seen: &mut Vec<bool>, adj: &[Vec<usize>], start: usize, out: &mut Vec<Vec<usize>>, steps: &mut usize) {
            *steps += 1;
            if *steps > 400_000 || path.len() > 10 {
                return;
            }
            let last = *path.last().unwrap();
            for &v in &adj[last] {
                if v == start && path.len() > 2 {
                    // Each cycle is found twice over, once each way round; keep one.
                    if path[1] < path[path.len() - 1] {
                        out.push(path.clone());
                    }
                } else if !seen[v] && v > start {
                    seen[v] = true;
                    path.push(v);
                    walk(path, seen, adj, start, out, steps);
                    path.pop();
                    seen[v] = false;
                }
            }
        }
        let mut found = Vec::new();
        let mut steps = 0;
        walk(&mut path, &mut seen, adj, start, &mut found, &mut steps);
        for ring in found {
            let mut mask: u128 = 0;
            for k in 0..ring.len() {
                mask |= 1u128 << bond_at(ring[k], ring[(k + 1) % ring.len()])?;
            }
            cycles.push((ring.len(), ring, mask));
        }
    }
    cycles.sort_by_key(|c| c.0);
    // Keep a cycle when it is independent of those kept, by elimination over the bond sets.
    let mut basis: Vec<u128> = Vec::new();
    let mut rings: Vec<Vec<usize>> = Vec::new();
    for (_, ring, mask) in cycles {
        let mut m = mask;
        for b in &basis {
            if m ^ b < m {
                m ^= b;
            }
        }
        if m != 0 {
            basis.push(m);
            basis.sort_by(|a, b| b.cmp(a));
            rings.push(ring);
        }
        if rings.len() == want {
            break;
        }
    }
    (rings.len() == want).then_some(rings)
}

/// The rings, periphery, fusion bonds and interior atoms of a fused ring system, or None where
/// the atoms are not one: a chain, a spiro join, a bridged cage, or a system whose periphery is
/// not a single ring of bonds.
pub fn decompose(adj: &[Vec<usize>]) -> Option<Cata> {
    let n = adj.len();
    if n < 7 || adj.iter().any(|v| v.len() < 2 || v.len() > 4) {
        return None;
    }
    let rings = sssr(adj)?;
    if rings.len() < 2 || rings.iter().any(|r| !(3..=24).contains(&r.len())) {
        return None;
    }
    // How many rings each bond lies in: one for a peripheral bond, two for a fusion bond.
    let mut in_rings: std::collections::HashMap<(usize, usize), usize> = std::collections::HashMap::new();
    for r in &rings {
        for k in 0..r.len() {
            let (a, b) = (r[k], r[(k + 1) % r.len()]);
            *in_rings.entry((a.min(b), a.max(b))).or_insert(0) += 1;
        }
    }
    let mut chords: Vec<(usize, usize)> = Vec::new();
    let mut outer: Vec<(usize, usize)> = Vec::new();
    for a in 0..n {
        for &b in &adj[a] {
            if a >= b {
                continue;
            }
            match in_rings.get(&(a, b)) {
                Some(1) => outer.push((a, b)),
                Some(_) => chords.push((a, b)),
                // A bond in no ring at all: this is not one fused system.
                None => return None,
            }
        }
    }
    if chords.is_empty() {
        return None;
    }
    // The periphery: the peripheral bonds, which must form one ring through every atom on them.
    let mut rim: Vec<Vec<usize>> = vec![Vec::new(); n];
    for &(a, b) in &outer {
        rim[a].push(b);
        rim[b].push(a);
    }
    let on_rim: Vec<usize> = (0..n).filter(|&a| !rim[a].is_empty()).collect();
    if on_rim.iter().any(|&a| rim[a].len() != 2) {
        return None;
    }
    // An atom with four ring bonds is common to three rings in a row: it lies on the periphery
    // and two fusion bonds end at it ("5λ⁵-phosphinino[2,1-d]phosphinolizine",
    // "naphtho[1,8a-b]azirine"; P-25.3.1.3).
    if (0..n).any(|a| adj[a].len() == 4 && rim[a].len() != 2) {
        return None;
    }
    let mut cyc = vec![on_rim[0]];
    let mut prev = usize::MAX;
    loop {
        let last = *cyc.last()?;
        let next = *rim[last].iter().find(|&&x| x != prev)?;
        if next == cyc[0] {
            break;
        }
        prev = last;
        cyc.push(next);
        if cyc.len() > n {
            return None;
        }
    }
    if cyc.len() != on_rim.len() {
        return None;
    }
    let interior: Vec<usize> = (0..n).filter(|a| !cyc.contains(a)).collect();
    Some(Cata { cyc, chords, rings, interior })
}

type Numbering = (Vec<usize>, Vec<String>);

/// Every peripheral numbering the rules allow, best first, each as the atoms in order with
/// their locants. The walk starts at a non-fusion atom whose neighbour behind it is one
/// (P-25.3.3.1.1: the atom most counter-clockwise in its ring).
fn adj_of(adj: &[Vec<usize>], a: usize) -> Vec<(usize, u8)> {
    adj[a].iter().map(|&x| (x, 1u8)).collect()
}

pub fn numberings(els: &[u8], c: &Cata, adj: &[Vec<usize>]) -> Vec<(Numbering, Vec<Vec<u32>>)> {
    // The drawing says where the numbering may start; a system whose drawing cannot be made, or
    // whose start the periphery does not bear out, is numbered without it rather than not at all.
    let drawn = hex_starts(c, adj);
    // A system with a ring of another size is drawn in the permitted shapes instead; its start
    // may then lie in any ring, and the size of that ring is no criterion.
    let (drawn, shaped) = match drawn {
        Some(d) => (Some(d), false),
        None => (shape_starts(c), true),
    };
    let out = numberings_from(els, c, adj, drawn.as_deref(), shaped && drawn.is_some());
    if out.is_empty() && drawn.is_some() {
        return numberings_from(els, c, adj, None, false);
    }
    out
}

fn numberings_from(els: &[u8], c: &Cata, adj: &[Vec<usize>], drawn: Option<&[(usize, bool)]>, shaped: bool) -> Vec<(Numbering, Vec<Vec<u32>>)> {
    let n = c.cyc.len();
    let cyc = &c.cyc;
    // The orientation rules put a ring with one fusion bond only at the upper right and start
    // the numbering there, so the walk starts in such a ring, next to its fusion atom and going
    // away from it; where there is a choice, the smaller ring comes first ("1H-indene",
    // "azulene", "benzo[7]annulene", "1H-pyrrolo[2,3-b]pyridine" all begin in their smaller
    // ring, whatever that does to the heteroatom locants).
    let terminal: Vec<bool> = c
        .rings
        .iter()
        .map(|r| c.chords.iter().filter(|ch| r.contains(&ch.0) && r.contains(&ch.1)).count() == 1)
        .collect();
    let mut out = Vec::new();
    for i in 0..n {
        if c.is_fusion(cyc[i]) {
            continue;
        }
        for d in [1, n - 1] {
            if let Some(ok) = drawn {
                if !ok.contains(&(cyc[i], d == 1)) {
                    continue;
                }
            }
            let back = cyc[(i + n - d) % n];
            if !c.is_fusion(back) {
                continue;
            }
            // A ring with one fusion bond only sits at the upper right of an ortho-fused system,
            // so the numbering starts there. Where rings share an atom as well — a peri-fused
            // system — that is no guide: the orientation rules may put any of them at the upper
            // right, so every ring is tried and the criteria below decide (P-25.3.3.1.2).
            let any_terminal = c.interior.is_empty() && terminal.iter().any(|&t| t);
            // A start the drawing gives stands as it is: the uppermost ring furthest to the right
            // may be one in the middle of a bent row of rings
            // ("dinaphtho[2,3-a:2′,3′-o]pentaphene" starts in such a ring).
            let start_ring = (0..c.rings.len()).find(|&k| (terminal[k] || !any_terminal || shaped || drawn.is_some()) && c.rings[k].contains(&cyc[i]) && c.rings[k].contains(&back));
            let Some(start_ring) = start_ring else { continue };
            let mut order: Vec<usize> = (0..n).map(|k| cyc[(i + k * d) % n]).collect();
            let mut labels: Vec<String> = Vec::new();
            let (mut count, mut letter) = (0u32, 0u8);
            for &p in &order {
                if c.is_fusion(p) && els[p] == C {
                    letter += 1;
                    labels.push(format!("{}{}", count, (b'a' + letter - 1) as char));
                } else {
                    count += 1;
                    letter = 0;
                    labels.push(count.to_string());
                }
            }
            // How far each interior atom is from the periphery, and which peripheral atom it
            // reaches first: both rules below go by that.
            let reach = |p: usize, order: &Vec<usize>, labels: &Vec<String>| -> Option<(usize, u32, String)> {
                let mut dist = vec![usize::MAX; adj.len()];
                dist[p] = 0;
                let mut queue = vec![p];
                let mut head = 0;
                while head < queue.len() {
                    let a = queue[head];
                    head += 1;
                    for &(b, _) in &adj_of(adj, a) {
                        if dist[b] == usize::MAX {
                            dist[b] = dist[a] + 1;
                            queue.push(b);
                        }
                    }
                }
                let mut pick: Option<(usize, u32, String)> = None;
                for (at, &q) in order.iter().enumerate() {
                    if c.interior.contains(&q) {
                        continue;
                    }
                    let key = (dist[q], crate::hetero::locant_key(&labels[at]));
                    if pick.as_ref().is_none_or(|b| key < (b.0, b.1)) {
                        pick = Some((key.0, key.1, labels[at].clone()));
                    }
                }
                pick
            };
            // P-25.3.3.2.1: an interior heteroatom carries on the number sequence, the nearest
            // to the lowest-numbered peripheral atom first (P-25.3.3.2.2, P-25.3.3.2.3).
            let mut het: Vec<usize> = c.interior.iter().copied().filter(|&p| els[p] != C).collect();
            het.sort_by_key(|&p| {
                let r = reach(p, &order, &labels);
                let el_rank = HETERO.iter().position(|(e, _)| *e == els[p]).unwrap_or(99);
                (r.as_ref().map_or(usize::MAX, |x| x.0), r.as_ref().map_or(u32::MAX, |x| x.1), el_rank)
            });
            let mut next = labels
                .iter()
                .filter_map(|l| l.chars().take_while(|ch| ch.is_ascii_digit()).collect::<String>().parse::<usize>().ok())
                .max()
                .unwrap_or(0);
            for p in het {
                next += 1;
                labels.push(next.to_string());
                order.push(p);
            }
            // P-25.3.3.3.1: an interior carbon takes the locant of the nearest atom on the
            // periphery with a superscript for the number of bonds between them — pyrene's 3a¹,
            // not the 10b of CAS.
            // (Cited by their locants, so that numberings alike by symmetry are alike as lists.)
            let mut inner: Vec<(u32, String, usize)> = Vec::new();
            for &p in &c.interior {
                if els[p] != C {
                    continue;
                }
                let Some((d, at, host)) = reach(p, &order, &labels) else { break };
                inner.push((at, format!("{}{}", host, superscript(d)), p));
            }
            inner.sort();
            for (_, label, p) in inner {
                labels.push(label);
                order.push(p);
            }
            if labels.iter().collect::<std::collections::HashSet<_>>().len() != labels.len() {
                continue;
            }
            if order.len() != els.len() {
                continue;
            }
            let key_of = |f: &dyn Fn(usize) -> bool| -> Vec<u32> {
                let mut v: Vec<u32> = order.iter().zip(&labels).filter(|(p, _)| f(**p)).map(|(_, l)| crate::hetero::locant_key(l)).collect();
                v.sort();
                v
            };
            let mut key = vec![key_of(&|p| els[p] != C)];
            for h in HETERO {
                key.push(key_of(&|p| els[p] == h.0));
            }
            key.push(vec![if shaped { 0 } else { c.rings[start_ring].len() as u32 - 1 }]);
            // P-25.3.3.1.2 (c) and (d): low locants to the fusion carbons, then to fusion
            // heteroatoms rather than others of the same element.
            // Interior atoms are numbered from the periphery afterwards and take no part here.
            key.push(key_of(&|p| c.is_fusion(p) && els[p] == C && !c.interior.contains(&p)));
            key.push(key_of(&|p| c.is_fusion(p) && els[p] != C && !c.interior.contains(&p)));
            // P-25.3.3.1.2 (e): an interior heteroatom as near as can be to the lowest-numbered
            // fusion atom of the periphery ("6H-quinolizino[3,4,5,6-ija]quinoline": 3a, not 5a).
            let mut near: Vec<u32> = c.interior.iter().filter(|&&p| els[p] != C).filter_map(|&p| reach(p, &order, &labels)).flat_map(|r| [r.0 as u32, r.1]).collect();
            near.sort();
            key.push(near);
            key.push(key_of(&|p| c.interior.contains(&p)));
            out.push(((order, labels), key));
        }
    }
    out.sort_by(|x, y| x.1.cmp(&y.1));
    out
}



/// The ring system a fusion name stands for, as a template of its own: the name may be of a
/// system Formula holds no template for, so one is built, numbered by `numberings` (P-25.3.3)
/// and kept. The name is taken as read — the descriptors say which system it is, whether or not
/// Formula would name it that way.
fn mint(els: &[u8], bonds: &[(usize, usize)], name: &str) -> Option<&'static Template> {
    let n = els.len();
    if n < 9 || n > 40 || els.iter().any(|&e| !crate::fused::allowed(e)) {
        return None;
    }
    let mut adj = vec![Vec::new(); n];
    for &(a, b) in bonds {
        if a == b || adj[a].contains(&b) {
            return None;
        }
        adj[a].push(b);
        adj[b].push(a);
    }
    let c = decompose(&adj)?;
    // Three rings and fewer have their own modules, with the names and numbering the book
    // retains for them — but only where they are ortho-fused: a peri-fused system of three
    // rings has no module of its own.
    // (Nor has one with an atom common to three of its rings.)
    if c.rings.len() < 4 && c.interior.is_empty() && adj.iter().all(|v| v.len() < 4) {
        return None;
    }
    let ((order, labels), _) = numberings(els, &c, &adj).into_iter().next()?;
    let mut place = vec![0usize; n];
    for (k, &a) in order.iter().enumerate() {
        place[a] = k;
    }
    // The system itself, as its atoms and bonds in the numbering's order.
    let key: String = {
        let mut bs: Vec<(usize, usize)> = bonds.iter().map(|&(a, b)| (place[a].min(place[b]), place[a].max(place[b]))).collect();
        bs.sort();
        format!("{:?}|{:?}", order.iter().map(|&a| els[a]).collect::<Vec<_>>(), bs)
    };
    let _ = &key;
    let labels: Vec<String> = labels.clone();
    let mut tb: Vec<(usize, usize)> = bonds.iter().map(|&(a, b)| (place[a], place[b])).collect();
    tb.sort();
    crate::spirofused::keep(name.to_string(), &(0..n).map(|k| els[order[k]]).collect::<Vec<u8>>(), &labels, &tb, Vec::new(), Vec::new())
}


/// A ring system whose name the book retains, if this is one of them: perylene, coronene,
/// triphenylene, fluoranthene and the rest of P-25.1.1, each numbered by the rules of P-25.3.3.
pub fn retained_system(atoms: &[usize], el: &dyn Fn(usize) -> u8, nbs: &dyn Fn(usize) -> Vec<usize>) -> Option<(&'static Template, Vec<Vec<usize>>)> {
    if atoms.iter().any(|&a| el(a) != C) {
        return None;
    }
    for &(_, t) in retained() {
        if t.atoms.len() != atoms.len() {
            continue;
        }
        if let Some(maps) = crate::bridgefuse::maps_for(t, atoms, el, nbs) {
            return Some((t, maps));
        }
    }
    None
}

/// A number as superscript digits, for the locant of an interior atom ("3a¹").
fn superscript(n: usize) -> String {
    n.to_string()
        .chars()
        .map(|c| ['⁰', '¹', '²', '³', '⁴', '⁵', '⁶', '⁷', '⁸', '⁹'][c as usize - '0' as usize])
        .collect()
}

/// A chain of ortho-fused benzene rings, each sharing one bond with the one before. `turns` says
/// where each new ring sits on the one before: 3 straight ahead, 2 or 4 turning to one side or
/// the other (P-25.1.2.1, P-25.1.2.2, P-25.1.2.6). The chain is built as a graph, not on paper,
/// so a helicene's rings do not run into one another.
fn hexagon_chain(turns: &[u8]) -> (Vec<u8>, Vec<(usize, usize)>) {
    // `ring` holds the newest ring in cyclic order, starting at the bond it shares with the one
    // before: side k of it is (ring[k], ring[k+1]), side 0 that shared bond.
    let mut ring: Vec<usize> = (0..6).collect();
    let mut bonds: Vec<(usize, usize)> = (0..6).map(|i| (i, (i + 1) % 6)).collect();
    let mut n = 6;
    for &turn in turns {
        let (a, b) = (ring[turn as usize % 6], ring[(turn as usize + 1) % 6]);
        // Four new atoms close a ring onto that side: b, then the new ones, then back to a.
        let fresh: Vec<usize> = (n..n + 4).collect();
        n += 4;
        bonds.push((b, fresh[0]));
        for w in fresh.windows(2) {
            bonds.push((w[0], w[1]));
        }
        bonds.push((fresh[3], a));
        ring = vec![a, b, fresh[0], fresh[1], fresh[2], fresh[3]];
    }
    (vec![C; n], bonds)
}

/// Two identical rings sharing one bond: pentalene, heptalene, octalene (P-25.1.2.3).
fn alene(size: usize) -> (Vec<u8>, Vec<(usize, usize)>) {
    let n = 2 * size - 2;
    let mut bonds: Vec<(usize, usize)> = (0..size).map(|i| (i, (i + 1) % size)).collect();
    // The second ring hangs off the bond (0, 1), which the two rings share.
    let fresh: Vec<usize> = (size..n).collect();
    bonds.push((1, fresh[0]));
    for w in fresh.windows(2) {
        bonds.push((w[0], w[1]));
    }
    bonds.push((*fresh.last().unwrap(), 0));
    (vec![C; n], bonds)
}

/// A ring of 2k carbons with a benzene ortho-fused to every other side: biphenylene,
/// triphenylene, tetraphenylene, hexaphenylene (P-25.1.2.4).
fn phenylene(k: usize) -> (Vec<u8>, Vec<(usize, usize)>) {
    let core = 2 * k;
    let mut bonds: Vec<(usize, usize)> = (0..core).map(|i| (i, (i + 1) % core)).collect();
    let mut n = core;
    for i in 0..k {
        let (a, b) = (2 * i, 2 * i + 1);
        let fresh: Vec<usize> = (n..n + 4).collect();
        n += 4;
        bonds.push((b, fresh[0]));
        for w in fresh.windows(2) {
            bonds.push((w[0], w[1]));
        }
        bonds.push((fresh[3], a));
    }
    (vec![C; n], bonds)
}

/// The systems the book builds by rule rather than by a picture: the acenes (n rings in a row),
/// the aphenes (two rows of rings meeting at one of them), the helicenes (every ring turning the
/// same way), the alenes and the phenylenes. P-25.1.2.
fn by_rule() -> Vec<(String, (Vec<u8>, Vec<(usize, usize)>))> {
    let mut out = Vec::new();
    let count = ["tetra", "penta", "hexa", "hepta", "octa", "nona", "deca"];
    for (i, pre) in count.iter().enumerate() {
        let n = i + 4;
        // P-25.1.2.1: four or more rings in a straight row. "tetracene" is the PIN, the book
        // notes "naphthacene" as its former name.
        out.push((format!("{}cene", pre), hexagon_chain(&vec![3; n - 1])));
        // P-25.1.2.2: two rows of (n+1)/2 rings, or of n/2 and n/2+1, sharing one ring. The row
        // nearer the start holds `arm` of them, so the chain bends at that ring and nowhere else.
        let arm = (n + 1) / 2;
        let turns: Vec<u8> = (0..n - 1).map(|k| if k + 1 == arm { 2 } else { 3 }).collect();
        out.push((format!("{}phene", pre), hexagon_chain(&turns)));
        // P-25.1.2.6: every ring turns the same way, so the chain coils.
        if n >= 6 {
            // Each ring sits on the far side of the shared bond from the one before, so its own
            // way round is the other way: a turn that always goes the same way on paper is
            // written 2, 4, 2, 4 (P-25.1.2.6).
            let coil: Vec<u8> = (0..n - 1).map(|k| if k % 2 == 0 { 2 } else { 4 }).collect();
            out.push((format!("{}helicene", pre), hexagon_chain(&coil)));
        }
    }
    for (size, name) in [(7usize, "heptalene"), (8, "octalene")] {
        out.push((name.to_string(), alene(size)));
    }
    for (k, name) in [(4usize, "tetraphenylene"), (6, "hexaphenylene")] {
        out.push((name.to_string(), phenylene(k)));
    }
    out
}

/// Polycyclic carbocycles whose names the book retains (P-25.1.1) and which have no template of
/// their own, each with its skeleton. They are numbered by the rules of P-25.3.3, which is how
/// the book numbers them.
const RETAINED: &[(&str, &str)] = &[
    ("biphenylene", "C1=CC=CC=2C3=CC=CC=C3C12"),
    ("as-indacene", "C1=CC=C2C=CC3=CC=CC3=C12"),
    ("s-indacene", "C1=CC=C2C=C3C=CC=C3C=C12"),
    ("acenaphthylene", "C1=CC2=CC=CC3=CC=CC1=C23"),
    ("phenalene", "C1C=CC=2C=3C1=CC=CC=3C=CC=2"),
    ("aceanthrylene", "C1=CC2=CC=CC3=CC4=CC=CC=C4C1=C23"),
    ("acephenanthrylene", "C1=CC=C2C=CC3=CC4=CC=CC=C4C1=C23"),
    ("fluoranthene", "C1=CC=C2C=CC=C3C4=CC=CC=C4C1=C23"),
    ("triphenylene", "C1=CC=CC=2C3=CC=CC=C3C3=CC=CC=C3C12"),
    ("pleiadene", "C1=CC=C2C=CC=C3C=C4C=CC=CC4=CC1=C23"),
    ("picene", "C1=CC=CC2=CC=C3C4=CC=C5C=CC=CC5=C4C=CC3=C21"),
    ("perylene", "C1=CC=C2C=CC=C3C4=CC=CC5=CC=CC(C1=C23)=C45"),
    ("rubicene", "C1=CC=C2C3=CC=CC=C3C=3C4=CC=CC=5C6=CC=CC=C6C(=C1C23)C45"),
    ("coronene", "C1=CC2=CC=C3C=CC4=CC=C5C=CC6=CC=C1C1=C6C5=C4C3=C21"),
    ("ovalene", "C1=CC2=CC=C3C=CC4=CC5=CC=C6C=CC7=CC=C8C=C1C1=C2C3=C4C4=C5C6=C7C8=C14"),
    ("pyranthrene", "C1=CC=CC=2C3=CC4=CC=C5C=C6C=CC=CC6=C6C=C7C=CC(=CC12)C3=C7C4=C56"),
    ("trinaphthylene", "C1=CC=CC2=CC=3C4=CC5=CC=CC=C5C=C4C4=CC5=CC=CC=C5C=C4C3C=C12"),
];

/// The retained systems as templates, built once.
pub(crate) fn retained() -> &'static Vec<(&'static str, &'static Template)> {
    static R: std::sync::OnceLock<Vec<(&'static str, &'static Template)>> = std::sync::OnceLock::new();
    R.get_or_init(|| {
        let drawn: Vec<(String, (Vec<u8>, Vec<(usize, usize)>))> = RETAINED
            .iter()
            .filter_map(|&(name, smi)| {
                let d = crate::formats::parse_smiles(smi).ok()?;
                let els: Vec<u8> = d.atoms.iter().map(|a| a.el).collect();
                let bonds: Vec<(usize, usize)> = d.bonds.iter().map(|b| (b.a, b.b)).collect();
                Some((name.to_string(), (els, bonds)))
            })
            .collect();
        drawn
            .into_iter()
            .chain(by_rule())
            .filter_map(|(name, (els, bs))| {
                let name: &'static str = Box::leak(name.into_boxed_str());
                let mut adj = vec![Vec::new(); els.len()];
                for &(a, b) in &bs {
                    adj[a].push(b);
                    adj[b].push(a);
                }
                let c = decompose(&adj)?;
                let all = numberings(&els, &c, &adj);
                let (order, labels) = &all.first()?.0;
                let at = |p: usize| order.iter().position(|&x| x == p);
                let mut bonds = Vec::new();
                for (i, &p) in order.iter().enumerate() {
                    for &q in &adj[p] {
                        if let Some(j) = at(q) {
                            if i < j {
                                bonds.push((i, j));
                            }
                        }
                    }
                }
                let t_els: Vec<u8> = order.iter().map(|&p| els[p]).collect();
                let t = crate::spirofused::keep(name.to_string(), &t_els, labels, &bonds, Vec::new(), Vec::new())?;
                Some((name, t))
            })
            .collect()
    })
}

/// A retained carbocycle by name, for a name built on it.
pub(crate) fn retained_named(name: &str) -> Option<&'static Template> {
    // The reader takes a name the book has replaced: "tetracene" is the PIN, "naphthacene" the
    // name it was given before (P-25.1.2.1).
    let name = match name {
        "naphthacene" => "tetracene",
        other => other,
    };
    retained().iter().find(|(n, _)| *n == name).map(|(_, t)| *t)
}

/// Every retained carbocycle named in a text, as the reader meets it.
pub fn read(s: &str) -> Vec<crate::bridged::Reading> {
    let mut out = Vec::new();
    for &(name, t) in retained().iter().chain(std::iter::once(&("naphthacene", retained_named("tetracene").unwrap()))) {
        for (word, full) in [(name.to_string(), true), (name.trim_end_matches('e').to_string(), false)] {
            let mut from = 0;
            while let Some(i) = s[from..].find(&word) {
                let start = from + i;
                let end = start + word.len();
                from = start + 1;
                if (full && s[end..].starts_with(|c: char| c.is_ascii_alphabetic())) || s[..start].ends_with(|c: char| c.is_ascii_digit()) {
                    continue;
                }
                out.push(crate::bridged::Reading { start, end, template: t, full, doubles: Vec::new(), triples: Vec::new() });
            }
        }
    }
    out
}

/// Prefix forms of ring systems of three rings and more, for a name that fuses something onto
/// one of them (P-25.3.2.2.2).
const BIG_PREFIX: &[(&str, &str)] = &[
    ("anthracene", "anthra"),
    ("phenanthrene", "phenanthro"),
    ("acridine", "acridino"),
    ("9H-carbazole", "carbazolo"),
    ("carbazole", "carbazolo"),
    ("9H-xanthene", "xantheno"),
    ("xanthene", "xantheno"),
    ("phenazine", "phenazino"),
    ("1H-perimidine", "perimidino"),
    ("perimidine", "perimidino"),
    ("10H-phenothiazine", "phenothiazino"),
    ("phenothiazine", "phenothiazino"),
    ("10H-phenoxazine", "phenoxazino"),
    ("phenoxazine", "phenoxazino"),
    ("phenoxathiine", "phenoxathiino"),
    ("phenoxaselenine", "phenoxaselenino"),
    ("phenoxatellurine", "phenoxatellurino"),
    ("10H-phenoxaphosphinine", "phenoxaphosphinino"),
    ("phenoxaphosphinine", "phenoxaphosphinino"),
    ("10H-phenoxarsinine", "phenoxarsinino"),
    ("phenoxarsinine", "phenoxarsinino"),
    ("10H-phenoxastibinine", "phenoxastibinino"),
    ("phenoxastibinine", "phenoxastibinino"),
    ("10H-phenoxasiline", "phenoxasilino"),
    ("phenoxasiline", "phenoxasilino"),
    ("10H-phenoxagermine", "phenoxagermino"),
    ("phenoxagermine", "phenoxagermino"),
    ("10H-phenoxaborinine", "phenoxaborinino"),
    ("phenoxaborinine", "phenoxaborinino"),
    ("phenothiaselenine", "phenothiaselenino"),
    ("phenothiatellurine", "phenothiatellurino"),
    ("10H-phenothiaphosphinine", "phenothiaphosphinino"),
    ("phenothiaphosphinine", "phenothiaphosphinino"),
    ("10H-phenothiarsinine", "phenothiarsinino"),
    ("phenothiarsinine", "phenothiarsinino"),
    ("10H-phenothiastibinine", "phenothiastibinino"),
    ("phenothiastibinine", "phenothiastibinino"),
    ("10H-phenothiasiline", "phenothiasilino"),
    ("phenothiasiline", "phenothiasilino"),
    ("10H-phenothiagermine", "phenothiagermino"),
    ("phenothiagermine", "phenothiagermino"),
    ("10H-phenothiaborinine", "phenothiaborinino"),
    ("phenothiaborinine", "phenothiaborinino"),
    ("phenoselenatellurine", "phenoselenatellurino"),
    ("10H-phenoselenazine", "phenoselenazino"),
    ("phenoselenazine", "phenoselenazino"),
    ("10H-phenoselenaphosphinine", "phenoselenaphosphinino"),
    ("phenoselenaphosphinine", "phenoselenaphosphinino"),
    ("10H-phenoselenarsinine", "phenoselenarsinino"),
    ("phenoselenarsinine", "phenoselenarsinino"),
    ("10H-phenoselenastibinine", "phenoselenastibinino"),
    ("phenoselenastibinine", "phenoselenastibinino"),
    ("10H-phenoselenasiline", "phenoselenasilino"),
    ("phenoselenasiline", "phenoselenasilino"),
    ("10H-phenoselenagermine", "phenoselenagermino"),
    ("phenoselenagermine", "phenoselenagermino"),
    ("10H-phenoselenaborinine", "phenoselenaborinino"),
    ("phenoselenaborinine", "phenoselenaborinino"),
    ("10H-phenotellurazine", "phenotellurazino"),
    ("phenotellurazine", "phenotellurazino"),
    ("10H-phenotelluraphosphinine", "phenotelluraphosphinino"),
    ("phenotelluraphosphinine", "phenotelluraphosphinino"),
    ("10H-phenotellurarsinine", "phenotellurarsinino"),
    ("phenotellurarsinine", "phenotellurarsinino"),
    ("10H-phenotellurastibinine", "phenotellurastibinino"),
    ("phenotellurastibinine", "phenotellurastibinino"),
    ("10H-phenotellurasiline", "phenotellurasilino"),
    ("phenotellurasiline", "phenotellurasilino"),
    ("10H-phenotelluragermine", "phenotelluragermino"),
    ("phenotelluragermine", "phenotelluragermino"),
    ("10H-phenotelluraborinine", "phenotelluraborinino"),
    ("phenotelluraborinine", "phenotelluraborinino"),
    ("phenazaphosphinine", "phenazaphosphinino"),
    ("phenazarsinine", "phenazarsinino"),
    ("phenazastibinine", "phenazastibinino"),
    ("phenazasiline", "phenazasilino"),
    ("phenazagermine", "phenazagermino"),
    ("phenazaborinine", "phenazaborinino"),
    ("phenophospharsinine", "phenophospharsinino"),
    ("phenophosphastibinine", "phenophosphastibinino"),
    ("phenophosphasiline", "phenophosphasilino"),
    ("phenophosphagermine", "phenophosphagermino"),
    ("phenophosphaborinine", "phenophosphaborinino"),
    ("phenarsastibinine", "phenarsastibinino"),
    ("phenarsasiline", "phenarsasilino"),
    ("phenarsagermine", "phenarsagermino"),
    ("phenarsaborinine", "phenarsaborinino"),
    ("phenostibasiline", "phenostibasilino"),
    ("phenostibagermine", "phenostibagermino"),
    ("phenostibaborinine", "phenostibaborinino"),
    ("phenosilagermine", "phenosilagermino"),
    ("phenosilaborinine", "phenosilaborinino"),
    ("phenogermaborinine", "phenogermaborinino"),
    ("phenanthridine", "phenanthridino"),
    ("pyrene", "pyreno"),
    ("s-indacene", "s-indaceno"),
    ("as-indacene", "as-indaceno"),
    ("9H-fluorene", "fluoreno"),
    ("fluorene", "fluoreno"),
    ("naphthalene", "naphtho"),
    ("quinolizine", "quinolizino"),
    ("phosphinolizine", "phosphinolizino"),
    ("arsinolizine", "arsinolizino"),
    ("pyrrolizine", "pyrrolizino"),
    ("indolizine", "indolizino"),
    ("quinoline", "quinolino"),
    ("isoquinoline", "isoquinolino"),
    ("indole", "indolo"),
    ("1H-indole", "indolo"),
];

/// A part of a fusion name: a ring, a named system of any size, or a prefix form of one.
fn part(name: &str, prefix: bool) -> Option<crate::fused3::ReadPart> {
    if prefix {
        // An italic prefix after a bracket is set off by a hyphen: "…]-s-indaceno[…".
        let name = name.trim_start_matches('-');
        if let Some((full, _)) = BIG_PREFIX.iter().find(|x| x.1 == name) {
            if let Some(p) = crate::fused3::read_part(full, false).or_else(|| retained_part(full)) {
                return Some(p);
            }
        }
    }
    crate::fused3::read_part(name, prefix).or_else(|| if prefix { benzo_prefix_part(name) } else { retained_part(name) })
}

/// "(1,3)benzodioxino" as the benzo heterocycle it stands for.
fn benzo_prefix_part(name: &str) -> Option<crate::fused3::ReadPart> {
    let rest = name.trim_start_matches('-').strip_prefix('(')?;
    let (locs, word) = rest.split_once(')')?;
    // "benzodioxino", and with the "o" elided before a vowel "benzoxazino".
    let t = ["benzo", "benz"].iter().find_map(|head| {
        let stem = format!("{}e", word.strip_prefix(head)?.strip_suffix('o')?);
        crate::fused::construct_benzo(locs, &stem, &format!("{}-{}{}", locs, head, stem))
    })?;
    let n = t.atoms.len();
    Some(crate::fused3::ReadPart {
        els: t.atoms.iter().map(|a| a.0).collect(),
        bonds: t.bonds.iter().map(|&(a, b)| (a as usize, b as usize)).collect(),
        numberings: vec![(0..n).collect()],
        labels: t.atoms.iter().map(|a| a.1.to_string()).collect(),
        carbo: false,
    })
}

/// A hydrocarbon the book retains or builds by rule, as the base of a fusion name
/// ("benzo[pqr]tetraphene"): its letters run round its periphery, which its numbering follows
/// before it comes to any interior atoms.
fn retained_part(name: &str) -> Option<crate::fused3::ReadPart> {
    let t = retained_named(name)?;
    let n = t.atoms.len();
    let bonded = |a: usize, b: usize| t.bonds.iter().any(|&(x, y)| (x as usize, y as usize) == (a, b) || (x as usize, y as usize) == (b, a));
    let m = (3..=n).rev().find(|&m| (0..m).all(|k| bonded(k, (k + 1) % m)))?;
    Some(crate::fused3::ReadPart {
        els: t.atoms.iter().map(|a| a.0).collect(),
        bonds: t.bonds.iter().map(|&(a, b)| (a as usize, b as usize)).collect(),
        numberings: vec![(0..m).collect()],
        labels: t.atoms.iter().map(|a| a.1.to_string()).collect(),
        carbo: false,
    })
}

/// One attachment in a fusion name: the component, and where it goes — on a bond of the base
/// given by a letter, or on the locants of the component named next to its right
/// ("naphtho[2′,1′:3,4]phenanthro[1,2-b]thiophene": the phenanthrene sits on the thiophene's
/// bond b, the naphthalene on the phenanthrene's 3,4 bond).
enum Where {
    /// Bonds of the base, by their letters: one for an ortho fusion, several for a peri one.
    Base(Vec<usize>),
    /// Locants of a component already placed: two for an ortho fusion, the ends and any
    /// peripheral atoms between for a peri one ("5,6,7", "1,7", "10,5,6").
    Host(usize, Vec<String>),
}

struct Att {
    part: crate::fused3::ReadPart,
    at: Where,
    own: Vec<String>,
}

/// A descriptor's contents as an attachment: "1,2-b" and "b" go on the base, "2′,1′:3,4" on the
/// component to the right, whose locants come after the colon. A peri fusion names every bond of
/// the base it covers, its letters written together ("3,2,1-de", "2,1,8-mna").
fn read_desc(d: &str, host: usize) -> Option<(Where, Vec<String>)> {
    let strip = |x: &str| x.trim_end_matches(['\u{2032}', '\'']).to_string();
    if let Some((own, host_locs)) = d.split_once(':') {
        if host_locs.contains(|c: char| c.is_ascii_lowercase()) {
            return None;
        }
        let hs: Vec<String> = host_locs.split(',').map(strip).collect();
        let os: Vec<String> = own.split(',').map(strip).collect();
        if !(2..=4).contains(&hs.len()) || !(2..=4).contains(&os.len()) {
            return None;
        }
        return Some((Where::Host(host, hs), os));
    }
    let (locs, letters) = match d.rsplit_once('-') {
        Some((x, y)) => (Some(x), y),
        None => (None, d),
    };
    // The letters of a second parent are primed one by one: "3,4,5-c′d′".
    let letters = letters.replace(['\u{2032}', '\''], "");
    if letters.is_empty() || !letters.bytes().all(|b| b.is_ascii_lowercase()) {
        return None;
    }
    let ls: Vec<usize> = letters.bytes().map(|b| (b - b'a') as usize).collect();
    let own: Vec<String> = locs.map(|x| x.split(',').map(strip).collect()).unwrap_or_default();
    Some((Where::Base(ls), own))
}

/// A multiparent name as the system it stands for (P-25.3.7.1): the interparent component with a
/// parent fused on at each set of its locants — "benzo(1,2-f:4,5-g')diindole",
/// "benzo(1,2:4,5)di(7)annulene", "cyclopenta(1,2-b:5,1-b')bis((1,4)oxathiine)".
fn read_multiparent(pieces: &[(String, String)], base_text: &str) -> Option<&'static Template> {
    let [(word, inner)] = pieces else { return None };
    let ds: Vec<&str> = inner.split(':').collect();
    let k = ds.len();
    let (rest, mult, round) = match k {
        2 => base_text.strip_prefix("bis(").and_then(|x| x.strip_suffix(')')).map(|x| (x, "bis", true)).or_else(|| base_text.strip_prefix("di").map(|x| (x, "di", false)))?,
        3 => base_text.strip_prefix("tris(").and_then(|x| x.strip_suffix(')')).map(|x| (x, "tris", true)).or_else(|| base_text.strip_prefix("tri").map(|x| (x, "tri", false)))?,
        _ => return None,
    };
    let base = part(rest, false)?;
    let inter = part(word, true)?;
    // What each descriptor asks for: the interparent component's locants, and the parent's
    // letters where it has any.
    let mut want: Vec<(Vec<String>, Option<Vec<usize>>)> = Vec::new();
    for d in ds {
        let d = d.replace(['\u{2032}', '\''], "");
        match d.rsplit_once('-') {
            Some((l, le)) if !le.is_empty() && le.bytes().all(|b| b.is_ascii_lowercase()) => want.push((l.split(',').map(|x| x.to_string()).collect(), Some(le.bytes().map(|b| (b - b'a') as usize).collect()))),
            None if d.bytes().all(|b| b.is_ascii_digit() || b == b',') => want.push((d.split(',').map(|x| x.to_string()).collect(), None)),
            _ => return None,
        }
    }
    let n = inter.els.len();
    let mut iadj = vec![Vec::new(); n];
    for &(a, b) in &inter.bonds {
        iadj[a].push(b);
        iadj[b].push(a);
    }
    // From one cited atom to the next: bonded, or by way of fusion atoms that go uncited.
    let walk = |from: usize, to: usize| -> Option<Vec<usize>> {
        let mut prev = vec![usize::MAX; n];
        let mut queue = vec![from];
        let mut head = 0;
        prev[from] = from;
        while head < queue.len() {
            let a = queue[head];
            head += 1;
            for &b in &iadj[a] {
                if prev[b] != usize::MAX {
                    continue;
                }
                prev[b] = a;
                if b == to {
                    let mut path = vec![to];
                    let mut x = to;
                    while x != from {
                        x = prev[x];
                        path.push(x);
                    }
                    path.reverse();
                    return Some(path);
                }
                if iadj[b].len() > 2 {
                    queue.push(b);
                }
            }
        }
        None
    };
    let shown = {
        let sq = |x: &str| x.replace('(', "[").replace(')', "]");
        if round { format!("{}[{}]{}({})", sq(word), inner.replace('\'', "\u{2032}"), mult, sq(rest)) } else { format!("{}[{}]{}{}", sq(word), inner.replace('\'', "\u{2032}"), mult, sq(rest)) }
    };
    #[allow(clippy::too_many_arguments)]
    fn place(els: Vec<u8>, bonds: Vec<(usize, usize)>, paths: &[Vec<usize>], want: &[(Vec<String>, Option<Vec<usize>>)], base: &crate::fused3::ReadPart, sides: &[Vec<usize>], k: usize, shown: &str, tries: &mut usize) -> Option<&'static Template> {
        *tries += 1;
        if *tries > 4000 {
            return None;
        }
        if k == paths.len() {
            return mint(&els, &bonds, shown);
        }
        for side in sides {
            let m = side.len();
            let on: Vec<usize> = match &want[k].1 {
                Some(ls) => {
                    if ls.iter().any(|&l| l >= m) || ls.len() + 1 != paths[k].len() {
                        continue;
                    }
                    (0..=ls.len()).map(|i| side[(ls[0] + i) % m]).collect()
                }
                None => vec![side[0], side[1]],
            };
            let back: Vec<usize> = on.iter().rev().copied().collect();
            for way in [&on, &back] {
                if let Some((e, bs, _)) = fuse_path(&els, &bonds, &paths[k], base, way) {
                    if let Some(t) = place(e, bs, paths, want, base, sides, k + 1, shown, tries) {
                        return Some(t);
                    }
                }
            }
        }
        None
    }
    let sides: Vec<Vec<usize>> = base.numberings.iter().filter_map(|o| read_letters(&base, o)).collect();
    let mut tries = 0;
    'numbering: for io in &inter.numberings {
        let at = |l: &str| inter.labels.iter().position(|x| x == l).map(|p| io[p]);
        let mut paths: Vec<Vec<usize>> = Vec::new();
        for (locs, _) in &want {
            let atoms: Option<Vec<usize>> = locs.iter().map(|l| at(l)).collect();
            let Some(atoms) = atoms else { continue 'numbering };
            if atoms.len() < 2 {
                continue 'numbering;
            }
            let mut path = vec![atoms[0]];
            for w in atoms.windows(2) {
                let Some(seg) = walk(w[0], w[1]) else { continue 'numbering };
                path.extend(&seg[1..]);
            }
            paths.push(path);
        }
        if let Some(t) = place(inter.els.clone(), inter.bonds.clone(), &paths, &want, &base, &sides, 0, &shown, &mut tries) {
            return Some(t);
        }
    }
    None
}

/// Where a component of a multiparent name sits on one already placed: at that one's locants,
/// or on the sides of it that bear these letters.
enum HostAt {
    Locants(Vec<String>),
    Letters(Vec<usize>),
}

/// Which of its own atoms a component of a multiparent name is joined by: those with these
/// locants, those of the sides with these letters, or any (an annulene, a ring cited bare).
enum OwnAt {
    Locants(Vec<String>),
    Letters(Vec<usize>),
    Free,
}

/// One component of a multiparent name and where it goes: `host` counts the components placed
/// before it, the first of all being 0.
struct Step {
    part: crate::fused3::ReadPart,
    host: usize,
    host_at: HostAt,
    own: OwnAt,
}

/// Puts the components together one by one, each on one placed before it, and names the
/// system `shown`.
fn assemble(root: &crate::fused3::ReadPart, steps: &[Step], shown: &str) -> Option<&'static Template> {
    /// A placed component: the numbering taken for it (`o[k]` is its atom with the k-th label)
    /// and where each of its atoms sits in the system.
    #[derive(Clone)]
    struct Placed {
        o: Vec<usize>,
        sys: Vec<usize>,
    }
    fn go(els: Vec<u8>, bonds: Vec<(usize, usize)>, root: &crate::fused3::ReadPart, steps: &[Step], placed: Vec<Placed>, shown: &str, tries: &mut usize) -> Option<&'static Template> {
        *tries += 1;
        if *tries > 20_000 {
            return None;
        }
        let k = placed.len() - 1;
        if k == steps.len() {
            return mint(&els, &bonds, shown);
        }
        let st = &steps[k];
        let hp: &crate::fused3::ReadPart = if st.host == 0 { root } else { &steps[st.host - 1].part };
        let h = placed.get(st.host)?;
        let bonded = |x: usize, y: usize| bonds.iter().any(|&(p, q)| (p, q) == (x, y) || (p, q) == (y, x));
        let host_path: Vec<usize> = match &st.host_at {
            HostAt::Locants(ls) => {
                let at = |l: &String| hp.labels.iter().position(|x| x == l).and_then(|p| h.o.get(p)).map(|&a| h.sys[a]);
                let cited: Vec<usize> = ls.iter().map(at).collect::<Option<_>>()?;
                // From one cited atom to the next: bonded, or over one fusion atom of the host
                // that the name leaves out.
                let mut path = vec![*cited.first()?];
                for w in cited.windows(2) {
                    if !bonded(w[0], w[1]) {
                        let mid = h.sys.iter().copied().find(|&m| !cited.contains(&m) && !path.contains(&m) && bonded(w[0], m) && bonded(m, w[1]))?;
                        path.push(mid);
                    }
                    path.push(w[1]);
                }
                path
            }
            HostAt::Letters(ls) => {
                let sides = read_letters(hp, &h.o)?;
                let m = sides.len();
                if ls.is_empty() || ls.iter().any(|&l| l >= m) || ls.windows(2).any(|w| (w[0] + 1) % m != w[1]) {
                    return None;
                }
                (0..=ls.len()).map(|i| h.sys[sides[(ls[0] + i) % m]]).collect()
            }
        };
        let back: Vec<usize> = host_path.iter().rev().copied().collect();
        for o in &st.part.numberings {
            let own_paths: Vec<Vec<usize>> = match &st.own {
                OwnAt::Locants(c) => att_paths(&st.part, o, c, host_path.len()),
                OwnAt::Free => att_paths(&st.part, o, &[], host_path.len()),
                OwnAt::Letters(ls) => {
                    let Some(sides) = read_letters(&st.part, o) else { continue };
                    let m = sides.len();
                    if ls.len() + 1 != host_path.len() || ls.iter().any(|&l| l >= m) || ls.windows(2).any(|w| (w[0] + 1) % m != w[1]) {
                        continue;
                    }
                    vec![(0..=ls.len()).map(|i| sides[(ls[0] + i) % m]).collect()]
                }
            };
            // The locants and letters cited run the same way on both components; a component
            // that cites none goes on either way.
            let free = matches!(st.own, OwnAt::Free);
            for ap in own_paths {
                for way in [&host_path, &back].into_iter().take(if free { 2 } else { 1 }) {
                    if let Some((e, bs, map)) = fuse_path(&els, &bonds, way, &st.part, &ap) {
                        let mut next = placed.clone();
                        next.push(Placed { o: o.clone(), sys: map });
                        if let Some(t) = go(e, bs, root, steps, next, shown, tries) {
                            return Some(t);
                        }
                    }
                }
            }
        }
        None
    }
    let mut tries = 0;
    for o in &root.numberings {
        let placed = vec![Placed { o: o.clone(), sys: (0..root.els.len()).collect() }];
        if let Some(t) = go(root.els.clone(), root.bonds.clone(), root, steps, placed, shown, &mut tries) {
            return Some(t);
        }
    }
    None
}

/// An interparent component and a parent cited together as a group, twice, on the component in
/// the middle (P-25.3.7.3 b): "benzo(1'',2'':3,4;4'',5'':3',4')bis(cyclobuta(1,2-c)furan)".
fn read_grouped(text: &str) -> Option<&'static Template> {
    let at = text.find(")bis(")?;
    let group = text[at + 5..].strip_suffix(')')?;
    let (wb, inner_b) = text[..at].split_once('(')?;
    let (outer, tail) = group.split_once('(')?;
    let (d, parent_text) = tail.split_once(')')?;
    let (locs, le) = d.rsplit_once('-')?;
    if wb.is_empty() || outer.is_empty() || le.is_empty() || !le.bytes().all(|b| b.is_ascii_lowercase()) || parent_text.contains(['(', ')']) {
        return None;
    }
    let list = |x: &str| -> Vec<String> { x.replace(['\u{2032}', '\''], "").split(',').map(|y| y.to_string()).collect() };
    let (root, o, parent) = (part(wb, true)?, part(outer, true)?, part(parent_text, false)?);
    let bs: Vec<&str> = inner_b.split(';').collect();
    if bs.len() != 2 {
        return None;
    }
    let mut steps: Vec<Step> = Vec::new();
    for b in &bs {
        let (own, host) = b.split_once(':')?;
        steps.push(Step { part: o.clone(), host: 0, host_at: HostAt::Locants(list(own)), own: OwnAt::Locants(list(host)) });
    }
    for j in 0..2 {
        steps.push(Step { part: parent.clone(), host: 1 + j, host_at: HostAt::Locants(list(locs)), own: OwnAt::Letters(le.bytes().map(|b| (b - b'a') as usize).collect()) });
    }
    let sq = |x: &str| x.replace('(', "[").replace(')', "]").replace('\'', "\u{2032}");
    assemble(&root, &steps, &format!("{}]bis({})", sq(&text[..at]), sq(group)))
}

/// A multiparent name with more components than the interparent one (P-25.3.7.2, P-25.3.7.3):
/// components fused onto a parent by its letters, primed for the second parent
/// ("tribenzo(c,d',e)benzo(1,2-a:4,5-a')di(7)annulene"), components fused onto another by its
/// locants ("furo(3',4':6,7)cyclohepta(1,2-b:5,4-b')dipyridine"), and parents joined through
/// three components, the outer two alike
/// ("benzo(1'',2'':3,4;4'',5'':3',4')dicyclobuta(1,2-b:1',2'-c')difuran").
fn read_multiparent_more(pieces: &[(String, String)], base_text: &str, text: &str) -> Option<&'static Template> {
    let prime = |ch: char| match ch {
        '\u{2032}' | '\'' => 1,
        '\u{2033}' => 2,
        '\u{2034}' => 3,
        _ => 0,
    };
    let strip = |x: &str| -> String { x.chars().filter(|&ch| prime(ch) == 0).collect() };
    let list = |x: &str| -> Vec<String> { strip(x).split(',').map(|y| y.to_string()).collect() };
    if pieces.len() < 2 {
        return None;
    }
    let (wi, inner_i) = pieces.last()?;
    let ds: Vec<&str> = inner_i.split(':').collect();
    let k = ds.len();
    let (rest, round) = match k {
        2 => base_text.strip_prefix("bis(").and_then(|x| x.strip_suffix(')')).map(|x| (x, true)).or_else(|| base_text.strip_prefix("di").map(|x| (x, false)))?,
        3 => base_text.strip_prefix("tris(").and_then(|x| x.strip_suffix(')')).map(|x| (x, true)).or_else(|| base_text.strip_prefix("tri").map(|x| (x, false)))?,
        _ => return None,
    };
    let parent = part(rest, false)?;
    // What each descriptor of the interparent component asks for: its locants, and the parent's
    // letters where it has any.
    let mut want: Vec<(Vec<String>, Option<Vec<usize>>)> = Vec::new();
    for d in &ds {
        let d = strip(d);
        match d.rsplit_once('-') {
            Some((l, le)) if !le.is_empty() && le.bytes().all(|b| b.is_ascii_lowercase()) => want.push((l.split(',').map(|x| x.to_string()).collect(), Some(le.bytes().map(|b| (b - b'a') as usize).collect()))),
            None if d.bytes().all(|b| b.is_ascii_digit() || b == b',') => want.push((d.split(',').map(|x| x.to_string()).collect(), None)),
            _ => return None,
        }
    }
    let shown = {
        let sq = |x: &str| x.replace('(', "[").replace(')', "]").replace('\'', "\u{2032}");
        let head = &text[..text.len().checked_sub(base_text.len())?];
        if round { format!("{}{}({})", sq(head), if k == 2 { "bis" } else { "tris" }, sq(rest)) } else { sq(text) }
    };
    let own_of = |letters: &Option<Vec<usize>>| match letters {
        Some(l) => OwnAt::Letters(l.clone()),
        None => OwnAt::Free,
    };
    let mut steps: Vec<Step> = Vec::new();
    // Three interparent components: the outer two are cited together, multiplied, and the
    // middle one in front of them with a descriptor for each.
    let twice = wi.strip_prefix(if k == 2 { "di" } else { "tri" }).filter(|w| part(w, true).is_some() && part(wi, true).is_none());
    if let Some(outer) = twice {
        let [(wb, inner_b), _] = pieces else { return None };
        let root = part(wb, true)?;
        let bs: Vec<&str> = inner_b.split(';').collect();
        if bs.len() != k {
            return None;
        }
        for b in &bs {
            let (own, host) = b.split_once(':')?;
            steps.push(Step { part: part(outer, true)?, host: 0, host_at: HostAt::Locants(list(own)), own: OwnAt::Locants(list(host)) });
        }
        for (j, (locs, letters)) in want.iter().enumerate() {
            steps.push(Step { part: parent.clone(), host: 1 + j, host_at: HostAt::Locants(locs.clone()), own: own_of(letters) });
        }
        return assemble(&root, &steps, &shown);
    }
    // One interparent component: the parents on it, then the other components from right to
    // left, each on a parent by its letters or on the component to its right by that one's
    // locants.
    let root = part(wi, true)?;
    for (locs, letters) in &want {
        steps.push(Step { part: parent.clone(), host: 0, host_at: HostAt::Locants(locs.clone()), own: own_of(letters) });
    }
    let mut right = 0usize;
    for (word, inner) in pieces[..pieces.len() - 1].iter().rev() {
        let each = descriptors(inner);
        let single = match each.len() {
            2 => word.strip_prefix("di"),
            3 => word.strip_prefix("tri"),
            _ => None,
        }
        .filter(|w| part(w, true).is_some());
        let one = part(single.unwrap_or(word), true)?;
        let mut last = right;
        for d in &each {
            let step = if let Some((own, host)) = d.split_once(':') {
                Step { part: one.clone(), host: right, host_at: HostAt::Locants(list(host)), own: OwnAt::Locants(list(own)) }
            } else {
                let (locs, letters) = match d.rsplit_once('-') {
                    Some((x, y)) => (Some(x), y),
                    None => (None, d.as_str()),
                };
                let bare = strip(letters);
                if bare.is_empty() || !bare.bytes().all(|b| b.is_ascii_lowercase()) {
                    return None;
                }
                // The letters of the second parent are primed one by one, of the third doubly.
                let primes: usize = letters.chars().map(prime).sum();
                if primes % bare.len() != 0 || primes / bare.len() >= k {
                    return None;
                }
                let ls: Vec<usize> = bare.bytes().map(|b| (b - b'a') as usize).collect();
                Step { part: one.clone(), host: 1 + primes / bare.len(), host_at: HostAt::Letters(ls), own: locs.map_or(OwnAt::Free, |x| OwnAt::Locants(list(x))) }
            };
            steps.push(step);
            last = steps.len();
        }
        right = last;
    }
    assemble(&root, &steps, &shown)
}

/// The descriptors in one pair of brackets: letters alone, one for each time the component is
/// fused on ("b,h"); descriptors on the base, set apart by colons ("3,2-b:4,5-c′"); or a
/// component's own locants and its host's ("2′,1′:3,4").
fn descriptors(inner: &str) -> Vec<String> {
    // Identical components with locants of their own: "2′,3′:3,4;2′′,3′′:6,7".
    if inner.contains(';') {
        return inner.split(';').map(|x| x.to_string()).collect();
    }
    let parts: Vec<&str> = inner.split(':').collect();
    let lettered = |p: &str| p.contains(|c: char| c.is_ascii_lowercase());
    if parts.len() == 1 {
        if inner.contains(',') && !inner.contains(|c: char| c.is_ascii_digit()) {
            return inner.split(',').map(|x| x.to_string()).collect();
        }
        return vec![inner.to_string()];
    }
    if parts.iter().all(|p| lettered(p)) {
        return parts.iter().map(|x| x.to_string()).collect();
    }
    parts.chunks(2).map(|c| c.join(":")).collect()
}

/// Fuse `att` onto a system along a path of its atoms, the attached component's own path landing
/// on it atom by atom. Gives the new system and where each of the component's atoms now sits.
fn fuse_path(els: &[u8], bonds: &[(usize, usize)], path: &[usize], att: &crate::fused3::ReadPart, att_path: &[usize]) -> Option<(Vec<u8>, Vec<(usize, usize)>, Vec<usize>)> {
    if path.len() != att_path.len() || path.len() < 2 {
        return None;
    }
    let bonded = |bs: &[(usize, usize)], a: usize, b: usize| bs.iter().any(|&(u, v)| (u, v) == (a, b) || (u, v) == (b, a));
    for k in 0..path.len() {
        if els[path[k]] != att.els[att_path[k]] {
            return None;
        }
        if k + 1 < path.len() && (!bonded(bonds, path[k], path[k + 1]) || !bonded(&att.bonds, att_path[k], att_path[k + 1])) {
            return None;
        }
    }
    let mut map = vec![usize::MAX; att.els.len()];
    for k in 0..path.len() {
        if map[att_path[k]] != usize::MAX {
            return None;
        }
        map[att_path[k]] = path[k];
    }
    let mut e = els.to_vec();
    for (k, &el) in att.els.iter().enumerate() {
        if map[k] == usize::MAX {
            e.push(el);
            map[k] = e.len() - 1;
        }
    }
    let mut b = bonds.to_vec();
    for &(u, v) in &att.bonds {
        if !bonded(&b, map[u], map[v]) {
            b.push((map[u], map[v]));
        }
    }
    Some((e, b, map))
}

/// The paths of `len` atoms through a component whose atoms bear the cited locants in order,
/// skipping those the component itself holds in two rings, which a fusion descriptor leaves out
/// (P-25.3.1.3). `o` is the numbering being tried: `o[k]` is the atom with the k-th label.
fn att_paths(att: &crate::fused3::ReadPart, o: &[usize], cited: &[String], len: usize) -> Vec<Vec<usize>> {
    let n = att.els.len();
    let mut adj = vec![Vec::new(); n];
    for &(a, b) in &att.bonds {
        adj[a].push(b);
        adj[b].push(a);
    }
    let label_of = |atom: usize| o.iter().position(|&x| x == atom).map(|k| att.labels[k].clone());
    let shared = |atom: usize| adj[atom].len() > 2 && att.els[atom] == C;
    let mut out = Vec::new();
    let mut path: Vec<usize> = Vec::new();
    fn walk(path: &mut Vec<usize>, adj: &[Vec<usize>], len: usize, out: &mut Vec<Vec<usize>>) {
        if path.len() == len {
            out.push(path.clone());
            return;
        }
        let last = *path.last().unwrap();
        for &v in &adj[last] {
            if !path.contains(&v) {
                path.push(v);
                walk(path, adj, len, out);
                path.pop();
            }
        }
    }
    let mut all = Vec::new();
    for start in 0..n {
        path.clear();
        path.push(start);
        walk(&mut path, &adj, len, &mut all);
    }
    for p in all {
        let named: Vec<String> = p.iter().filter(|&&a| !shared(a)).filter_map(|&a| label_of(a)).collect();
        // (Both ends of an ortho fusion are cited, a fusion atom too: "naphtho[1,8a-b]azirine",
        // P-25.3.8.4.)
        let whole = len == 2 && cited.len() == 2 && p.iter().filter_map(|&a| label_of(a)).collect::<Vec<String>>() == *cited;
        if cited.is_empty() || named == *cited || whole {
            out.push(p);
        }
    }
    out
}


/// The atoms of a base component round its periphery, from the one numbered 1 towards 2, so that
/// its sides take the letters a, b, c in that order (P-25.3.1.3).
fn read_letters(base: &crate::fused3::ReadPart, order: &[usize]) -> Option<Vec<usize>> {
    let n = base.els.len();
    let mut adj = vec![Vec::new(); n];
    for &(a, b) in &base.bonds {
        adj[a].push(b);
        adj[b].push(a);
    }
    let label_at = |l: &str| base.labels.iter().position(|x| x == l).map(|k| order[k]);
    let (one, two) = (label_at("1")?, label_at("2")?);
    let rim: Vec<usize> = match decompose(&adj) {
        Some(c) => c.cyc,
        None => periphery(&adj)?,
    };
    let m = rim.len();
    let start = rim.iter().position(|&x| x == one)?;
    let d = if rim[(start + 1) % m] == two {
        1
    } else if rim[(start + m - 1) % m] == two {
        m - 1
    } else {
        return None;
    };
    Some((0..m).map(|k| rim[(start + k * d) % m]).collect())
}

/// A carbocyclic ring's prefix, alone or doubled: "benzo", "cyclopenta", "dibenzo".
fn carbo_prefix(word: &str) -> bool {
    let w = word.strip_prefix("tri").or_else(|| word.strip_prefix("di")).unwrap_or(word);
    ["benzo", "cyclopropa", "cyclobuta", "cyclopenta", "cyclohepta", "cycloocta", "cyclonona", "cyclodeca"].contains(&w)
}

/// A fusion name of four rings and more as the system it stands for, read with ( ) for [ ]:
/// "naphtho(2,1-f)quinoline", "benzo(a)acridine", "pyrido(2,3-b)carbazole",
/// "furo(3′,2′:5,6)pyrido(3,4-a)carbazole". The name's own descriptors fix every fusion bond,
/// so the system is built from them and kept as a template of its own, numbered by the rules.
pub fn construct(text: &str) -> Option<&'static Template> {
    // The same stretch of a name is met again and again while a structure is named and its name
    // read back, and one that is no fusion name costs the whole search each time.
    thread_local! {
        #[allow(clippy::type_complexity)]
        static READ: std::cell::RefCell<std::collections::HashMap<(String, bool), Option<&'static Template>>> = std::cell::RefCell::new(std::collections::HashMap::new());
    }
    let key = (text.to_string(), verifying());
    if let Some(hit) = READ.with(|m| m.borrow().get(&key).copied()) {
        return hit;
    }
    let out = construct_uncached(text);
    READ.with(|m| {
        let mut m = m.borrow_mut();
        if m.len() > 40_000 {
            m.clear();
        }
        m.insert(key, out);
    });
    out
}

fn construct_uncached(text: &str) -> Option<&'static Template> {
    if let Some(t) = read_grouped(text) {
        return Some(t);
    }
    // The name as components and the descriptor that places each, the base last.
    let b = text.as_bytes();
    let mut pieces: Vec<(String, String)> = Vec::new();
    let (mut from, mut i) = (0, 0);
    while i < b.len() {
        if b[i] == b'(' {
            let close = i + text[i..].find(')')?;
            let inner = &text[i + 1..close];
            // A carbocycle on the component to its right cites that one's locants alone:
            // "cyclopenta(3,4)naphtho(1,2-d)(1,3)oxazole", "dibenzo(4,5:6,7)cycloocta(1,2-c)furan".
            let bare = carbo_prefix(&text[from..i]) && !inner.contains(|c: char| c.is_ascii_lowercase()) && inner.contains(',') && text[close + 1..].contains('(');
            let descriptor = bare || inner.contains(':') || inner.contains(|c: char| c.is_ascii_lowercase());
            // (Letters of the second parent of a multiparent name are primed: "tribenzo(c,d′,e)".)
            let primed = |d: &str| d.starts_with(|c: char| c.is_ascii_lowercase()) && d.chars().all(|c| c.is_ascii_lowercase() || c == '\u{2032}' || c == '\'');
            if !inner.is_empty() && descriptor && descriptors(inner).iter().all(|d| read_desc(d, 0).is_some() || primed(d) || d.chars().all(|c| c.is_ascii_digit() || c == ',' || c == ':' || c == '\u{2032}' || c == '\'')) {
                pieces.push((text[from..i].to_string(), inner.to_string()));
                from = close + 1;
            }
            i = close + 1;
        } else {
            i += 1;
        }
    }
    let base_text = &text[from..];
    if pieces.is_empty() || pieces.len() > 4 || base_text.is_empty() {
        return None;
    }
    if let Some(t) = read_multiparent(&pieces, base_text) {
        return Some(t);
    }
    if let Some(t) = read_multiparent_more(&pieces, base_text, text) {
        return Some(t);
    }
    let base = part(base_text, false)?;
    // Each component is placed on the base or on the component to its right, which is the next
    // one in this list; the base counts as component 0.
    let mut atts: Vec<Att> = Vec::new();
    for (k, (word, inner)) in pieces.iter().enumerate().rev() {
        let host = if k + 1 == pieces.len() { 0 } else { atts.len() };
        let mut first = true;
        if carbo_prefix(word) && !inner.contains(|c: char| c.is_ascii_lowercase()) && k + 1 < pieces.len() {
            let single = word.strip_prefix("tri").or_else(|| word.strip_prefix("di")).filter(|w| carbo_prefix(w) && inner.contains(':')).unwrap_or(word);
            let strip = |x: &str| x.trim_end_matches(['\u{2032}', '\'']).to_string();
            for d in inner.split(':') {
                let hs: Vec<String> = d.split(',').map(strip).collect();
                if !(2..=4).contains(&hs.len()) {
                    return None;
                }
                atts.push(Att { part: part(single, true)?, at: Where::Host(host, hs), own: Vec::new() });
            }
            continue;
        }
        let ds = descriptors(inner);
        // A component cited more than once is multiplied: "dibenzo[b,h]", "difuro[3,2-b:4,5-c′]".
        let single = match ds.len() {
            2 => word.strip_prefix("di"),
            3 => word.strip_prefix("tri"),
            _ => None,
        }
        .filter(|w| part(w, true).is_some());
        for d in ds {
            let (at, own) = read_desc(&d, host)?;
            let one = match single.or_else(|| word.strip_prefix("di").filter(|_| !first)) {
                Some(rest) => part(rest, true).or_else(|| part(word, true))?,
                None => part(word, true)?,
            };
            atts.push(Att { part: one, at, own });
            first = false;
        }
    }
    // A system of three rings fused ortho only belongs to the module for those, which has read
    // the name already if it can be read; building it here again costs a naming for every way
    // of putting it together.
    let rings_of = |p: &crate::fused3::ReadPart| p.bonds.len() + 1 - p.els.len();
    let peri = atts.iter().any(|a| matches!(&a.at, Where::Base(ls) if ls.len() > 1));
    // (Unless a fusion atom of one component is an end of the fusion bond: the atom is then
    // common to three rings, which that module does not have — "phosphinino[2,1-d]phosphinolizine",
    // "naphtho[1,8a-b]azirine". Such a system is told by its atom with four ring bonds, once built.)
    let small = rings_of(&base) + atts.iter().map(|a| rings_of(&a.part)).sum::<usize>() < 4 && !peri;
    if small && rings_of(&base) + atts.iter().map(|a| rings_of(&a.part)).sum::<usize>() != 3 {
        return None;
    }
    let name = text.replace('(', "[").replace(')', "]");
    #[allow(clippy::too_many_arguments)]
    fn rec(els: Vec<u8>, bonds: Vec<(usize, usize)>, base: &crate::fused3::ReadPart, base_order: &[usize], atts: &[Att], maps: Vec<Vec<usize>>, k: usize, name: &str, tries: &mut (usize, usize), small: bool) -> Option<&'static Template> {
        tries.0 += 1;
        // (A name whose components go together in no way that makes a fused system fails at
        // every end of the search: a few dozen such ends are enough to tell.)
        if tries.0 > 20_000 || tries.1 > 60 {
            return None;
        }
        let mut deg = vec![0u8; els.len()];
        if small {
            for &(x, y) in &bonds {
                deg[x] += 1;
                deg[y] += 1;
            }
        }
        if k == atts.len() {
            if small && deg.iter().all(|&d| d < 4) {
                return None;
            }
            let made = mint(&els, &bonds, name);
            if made.is_none() {
                tries.1 += 1;
            }
            return made;
        }
        // A system of three rings is read here only for its atom with four ring bonds: the last
        // component must make one, by going onto an atom that has three already or by one of
        // its own fusion atoms.
        let must = small && k + 1 == atts.len() && deg.iter().all(|&d| d < 4);
        let a = &atts[k];

        // Where on the system this component goes: one or more bonds of the base, given by
        // their letters, or the locants of a component already placed.
        let paths: Vec<Vec<usize>> = match &a.at {
            Where::Base(ls) => {
                let m = base_order.len();
                // The letters of a peri fusion run on round the periphery, "mna" wrapping past
                // the last side to the first.
                if ls.iter().any(|&l| l >= m) || ls.windows(2).any(|w| (w[0] + 1) % m != w[1]) {
                    return None;
                }
                vec![(0..=ls.len()).map(|i| base_order[(ls[0] + i) % m]).collect()]
            }
            Where::Host(h, ls) => {
                let (hp, hl) = if *h == 0 { (&maps[0], &base.labels) } else { (&maps[*h], &atts[*h - 1].part.labels) };
                let at = |l: &str| hl.iter().position(|x| x == l).map(|p| hp[p]);
                let cited: Vec<usize> = ls.iter().map(|l| at(l)).collect::<Option<_>>()?;
                let bonded = |x: usize, y: usize| bonds.iter().any(|&(p, q)| (p, q) == (x, y) || (p, q) == (y, x));
                // From one cited atom to the next: bonded, or over one fusion atom of the host
                // that the name leaves out ("cyclobuta[1,7]indeno": 1, 7a, 7).
                let mut path = vec![cited[0]];
                for w in cited.windows(2) {
                    if !bonded(w[0], w[1]) {
                        let mid = hp.iter().copied().find(|&m| !cited.contains(&m) && !path.contains(&m) && bonded(w[0], m) && bonded(m, w[1]))?;
                        path.push(mid);
                    }
                    path.push(w[1]);
                }
                let back: Vec<usize> = path.iter().rev().copied().collect();
                vec![path, back]
            }
        };
        let own_deg = |x: usize| a.part.bonds.iter().filter(|b| b.0 == x || b.1 == x).count();
        for path in paths {
            let back: Vec<usize> = path.iter().rev().copied().collect();
            let on_three = path.iter().any(|&x| deg[x] >= 3);
            for way in [&path, &back] {
                // Each of the component's own numberings in turn: its locants say which of its
                // atoms meet the base, and the same numbering then says where its other locants
                // are, for a component fused onto it in its turn.
                for o in &a.part.numberings {
                    for ap in att_paths(&a.part, o, &a.own, way.len()) {
                        if must && !on_three && !ap.iter().any(|&x| own_deg(x) >= 3) {
                            continue;
                        }
                        if let Some((e, bs, map)) = fuse_path(&els, &bonds, way, &a.part, &ap) {
                            let mut m = maps.clone();
                            m.push((0..o.len()).map(|k| map[o[k]]).collect());
                            if let Some(t) = rec(e, bs, base, base_order, atts, m, k + 1, name, tries, small) {
                                return Some(t);
                            }
                        }
                    }
                }
            }
        }
        None
    }
    let mut tries = (0usize, 0usize);
    for order in &base.numberings {
        // The base's own numbering places its atoms; its letters follow its periphery, from the
        // side numbered 1,2 — which is not the numbering itself where the book retains another
        // (acridine, xanthene).
        let mut m0 = vec![0usize; order.len()];
        for (k, &a) in order.iter().enumerate() {
            m0[k] = a;
        }
        let Some(sides) = read_letters(&base, order) else { continue };
        if let Some(t) = rec(base.els.clone(), base.bonds.clone(), &base, &sides, &atts, vec![m0], 0, &name, &mut tries, small) {
            return Some(t);
        }
    }
    None
}

// ---------------------------------------------------------------------------
// Naming

/// The prefix form of a named system, for citing it as an attached component.
fn prefix_of(name: &str) -> Option<String> {
    let n = crate::fused::normalized(name);
    let bare = n.trim_start_matches(|c: char| c.is_ascii_digit() || c == 'H' || c == '-');
    for (full, pre) in BIG_PREFIX.iter().chain(crate::fused3::BI_PREFIX.iter()) {
        if crate::fused::normalized(full) == n || *full == bare {
            return Some(pre.to_string());
        }
    }
    // A benzo heterocycle with no prefix of its own in the lists: "[1,3]benzodioxino".
    if name.starts_with(|ch: char| ch.is_ascii_digit()) && name.contains("-benzo") && !name.contains('[') {
        if let Some(stem) = name.strip_suffix('e') {
            return Some(format!("{}o", crate::fused::cite(stem)));
        }
    }
    None
}

/// The atoms of a group of rings.
fn group_atoms(c: &Cata, g: &[usize]) -> Vec<usize> {
    let mut v: Vec<usize> = Vec::new();
    for &k in g {
        for &a in &c.rings[k] {
            if !v.contains(&a) {
                v.push(a);
            }
        }
    }
    v
}

/// The bonds of a group of rings alone: a bond between two of its atoms that lies in none of its
/// rings belongs to a ring fused on across them ("cyclopropa[de]anthracene", whose three-membered
/// ring adds a bond and no atom).
fn group_adj(c: &Cata, g: &[usize], adj: &[Vec<usize>]) -> Vec<Vec<usize>> {
    let mut out: Vec<Vec<usize>> = vec![Vec::new(); adj.len()];
    for &k in g {
        let r = &c.rings[k];
        for i in 0..r.len() {
            let (a, b) = (r[i], r[(i + 1) % r.len()]);
            if !out[a].contains(&b) {
                out[a].push(b);
                out[b].push(a);
            }
        }
    }
    out
}

/// The fusion bond two rings share, where they are neighbours.
fn ring_bond(c: &Cata, i: usize, j: usize) -> Option<(usize, usize)> {
    c.chords.iter().copied().find(|ch| [ch.0, ch.1].iter().all(|x| c.rings[i].contains(x) && c.rings[j].contains(x)))
}

/// Every connected group of up to `max` rings.
fn ring_groups(c: &Cata, max: usize) -> Vec<Vec<usize>> {
    let k = c.rings.len();
    let mut out: Vec<Vec<usize>> = (0..k).map(|i| vec![i]).collect();
    let mut frontier = out.clone();
    while !frontier.is_empty() {
        let mut next = Vec::new();
        for g in &frontier {
            if g.len() >= max {
                continue;
            }
            for i in 0..k {
                if g.contains(&i) || !g.iter().any(|&j| ring_bond(c, i, j).is_some()) {
                    continue;
                }
                let mut v = g.clone();
                v.push(i);
                v.sort();
                if !out.contains(&v) {
                    out.push(v.clone());
                    next.push(v);
                }
            }
        }
        frontier = next;
    }
    out
}


/// A group of rings as a named system, for use as the base component. Unlike an attached
/// component this takes a template whose retained numbering runs across the system rather than
/// round it (acridine, xanthene, anthracene), since the base's letters come from its periphery.
fn template_part(atoms: &[usize], els: &[u8], adj: &[Vec<usize>]) -> Option<crate::fused3::Part> {
    let set: Vec<usize> = atoms.to_vec();
    let nbs = |i: usize| -> Vec<usize> { adj[i].iter().copied().filter(|x| set.contains(x)).collect() };
    // A hydrocarbon the book retains or builds by rule (pyrene, tetraphene) is a base as well.
    let (t, maps) = match crate::hetero::match_system(&set, &|i| els[i], &nbs, false) {
        Some((ti, maps)) => (&crate::hetero::TEMPLATES[ti], maps),
        None => retained_system(&set, &|i| els[i], &nbs)?,
    };
    if t.name.contains('[') || t.fixed_prefix.is_some() || t.name.contains('\u{3bb}') || t.saturated {
        return None;
    }
    Some(crate::fused3::Part {
        els: t.atoms.iter().map(|a| a.0).collect(),
        maps,
        labels: t.atoms.iter().map(|a| a.1.to_string()).collect(),
        name: Some(t),
    })
}

/// The base component's peripheral bonds in lettering order: the atoms round its periphery from
/// its locant 1 towards its locant 2 (P-25.3.1.2), as drawn atoms.
fn base_periphery(part: &crate::fused3::Part, map: &[usize], adj: &[Vec<usize>]) -> Option<Vec<usize>> {
    let set: Vec<usize> = map.to_vec();
    // A peri-fused base has atoms inside, which no side of the periphery touches: its numbering
    // goes round the periphery first and comes to them last (pyrene: 1 … 10a, then 3a¹, 5a¹).
    if let Some(t) = part.name {
        let n = t.atoms.len();
        let bonded = |a: usize, b: usize| t.bonds.iter().any(|&(x, y)| (x as usize, y as usize) == (a, b) || (x as usize, y as usize) == (b, a));
        if let Some(m) = (3..n).rev().find(|&m| (0..m).all(|k| bonded(k, (k + 1) % m))) {
            if (m..n).all(|k| (0..n).filter(|&j| bonded(k, j)).count() == 3) && map.len() == n {
                return Some(map[..m].to_vec());
            }
        }
    }
    let sub: Vec<Vec<usize>> = set.iter().map(|&a| adj[a].iter().filter_map(|x| set.iter().position(|y| y == x)).collect()).collect();
    let cyc = periphery(&sub)?;
    let one = part.labels.iter().position(|l| l == "1")?;
    let two = part.labels.iter().position(|l| l == "2")?;
    let (a1, a2) = (set.iter().position(|&x| x == map[one])?, set.iter().position(|&x| x == map[two])?);
    let n = cyc.len();
    let start = cyc.iter().position(|&x| x == a1)?;
    let d = if cyc[(start + 1) % n] == a2 {
        1
    } else if cyc[(start + n - 1) % n] == a2 {
        n - 1
    } else {
        return None;
    };
    Some((0..n).map(|k| set[cyc[(start + k * d) % n]]).collect())
}

/// A group of rings as a component: the part, the text it is cited by (the name itself for a
/// base, the prefix form for an attachment), and how senior it is as the base (P-25.3.1.3).
fn component(c: &Cata, g: &[usize], els: &[u8], adj: &[Vec<usize>], base: bool) -> Option<(crate::fused3::Part, String, crate::fused3::Senior)> {
    // Naming a system asks about the same group of rings again and again, once for every base it
    // tries; the answer only depends on the group, so it is worked out once.
    thread_local! {
        #[allow(clippy::type_complexity)]
        static MEMO: std::cell::RefCell<std::collections::HashMap<(Vec<usize>, bool, Vec<u8>, Vec<Vec<usize>>), Option<(crate::fused3::Part, String, crate::fused3::Senior)>>> =
            std::cell::RefCell::new(std::collections::HashMap::new());
    }
    // The answer depends on the group, on what the system is made of and on how it is joined up:
    // leave the bonds out of the key and one molecule's answer is handed to another.
    let key = (group_atoms(c, g), base, els.to_vec(), adj.to_vec());
    if let Some(hit) = MEMO.with(|m| m.borrow().get(&key).cloned()) {
        return hit;
    }
    let got = component_uncached(c, g, els, adj, base);
    MEMO.with(|m| {
        let mut m = m.borrow_mut();
        if m.len() > 4096 {
            m.clear();
        }
        m.insert(key, got.clone());
    });
    got
}

fn component_uncached(c: &Cata, g: &[usize], els: &[u8], adj: &[Vec<usize>], base: bool) -> Option<(crate::fused3::Part, String, crate::fused3::Senior)> {
    let sizes: Vec<usize> = g.iter().map(|&k| c.rings[k].len()).collect();
    if g.len() == 1 {
        let ring: Vec<usize> = c.rings[g[0]].clone();
        let re: Vec<u8> = ring.iter().map(|&p| els[p]).collect();
        // A small carbocycle has a prefix ("cyclopenta") though no name to be a base by.
        let text = if base { crate::fused::cite(&crate::fused::ring_name(&re)?) } else { crate::fused::prefix_form(&re)? };
        let part = crate::fused3::mono_part(&ring, els);
        let locs: Vec<(u8, u32)> = part.maps.first().map(|m| (0..ring.len()).filter(|&k| els[m[k]] != 6).map(|k| (els[m[k]], crate::hetero::locant_key(&part.labels[k]))).collect()).unwrap_or_default();
        let sen = crate::fused3::seniority(&re, &sizes, locs);
        return Some((part, text, sen));
    }
    let atoms = group_atoms(c, g);
    let gadj = group_adj(c, g, adj);
    let adj = &gadj[..];
    let part = if base { template_part(&atoms, els, adj)? } else { crate::fused3::pair_part(&atoms, els, adj).or_else(|| retained_attached(&atoms, els, adj)).or_else(|| listed_attached(&atoms, els, adj)).or_else(|| benzo_attached(&atoms, els, adj))? };
    let tname = part.name?.name;
    let text = if base { crate::fused::cite(tname) } else { prefix_of(tname)? };
    let pe: Vec<u8> = part.els.clone();
    let locs: Vec<(u8, u32)> = part.els.iter().zip(&part.labels).filter(|(e, _)| **e != 6).map(|(e, l)| (*e, crate::hetero::locant_key(l))).collect();
    let sen = crate::fused3::seniority_oriented(&pe, &sizes, locs, rings_in_a_row(c, g), tname);
    Some((part, text, sen))
}

/// A benzo heterocycle as an attached component: it counts as one component (P-25.2.2.4, P-25.5),
/// "[1,3]benzodioxino[6′,5′,4′:10,5,6]anthra[2,3-b]azepine".
fn benzo_attached(atoms: &[usize], els: &[u8], adj: &[Vec<usize>]) -> Option<crate::fused3::Part> {
    thread_local! {
        /// How deep the naming of such components is nested.
        static DEPTH: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    }
    let set: Vec<usize> = atoms.to_vec();
    let nbs = |i: usize| -> Vec<usize> { adj[i].iter().copied().filter(|x| set.contains(x)).collect() };
    // Naming the component as a system of its own can come back to the same component (a
    // cage with a three-membered ring): no benzo heterocycle is nested this deep.
    if DEPTH.get() >= 3 {
        return None;
    }
    DEPTH.set(DEPTH.get() + 1);
    let named = crate::fused::name_system(&set, &|i| els[i], &nbs);
    DEPTH.set(DEPTH.get() - 1);
    let (t, maps) = named?;
    if !t.name.starts_with(|ch: char| ch.is_ascii_digit()) || !t.name.contains("-benzo") || t.name.contains('[') || !t.name.ends_with('e') {
        return None;
    }
    let n = t.atoms.len();
    let bonded = |a: usize, b: usize| t.bonds.iter().any(|&(x, y)| (x as usize, y as usize) == (a, b) || (x as usize, y as usize) == (b, a));
    if !(0..n).all(|k| bonded(k, (k + 1) % n)) {
        return None;
    }
    Some(crate::fused3::Part { els: t.atoms.iter().map(|a| a.0).collect(), maps, labels: t.atoms.iter().map(|a| a.1.to_string()).collect(), name: Some(t) })
}

/// A fused system's ring sizes, the largest first, and how many of its rings lie in one row:
/// what the seniority of carbocyclic systems goes by (P-44.2.2.2.3 (a), (b)).
pub(crate) fn shape_of(adj: &[Vec<usize>]) -> Option<(Vec<usize>, usize)> {
    let c = decompose(adj)?;
    let all: Vec<usize> = (0..c.rings.len()).collect();
    let mut sizes: Vec<usize> = c.rings.iter().map(|r| r.len()).collect();
    sizes.sort_by(|a, b| b.cmp(a));
    Some((sizes, rings_in_a_row(&c, &all)))
}

/// The greatest number of the group's rings that lie in one row (P-25.3.1.3 (g)): a chain of
/// rings in which every ring but the ends meets its two neighbours at opposite bonds — the two
/// stretches of the ring between those bonds differ by one atom at most.
fn rings_in_a_row(c: &Cata, g: &[usize]) -> usize {
    let opposite = |ring: &[usize], b1: (usize, usize), b2: (usize, usize)| -> bool {
        let n = ring.len();
        let at = |x: usize| ring.iter().position(|&y| y == x);
        let (Some(a), Some(b), Some(d), Some(e)) = (at(b1.0), at(b1.1), at(b2.0), at(b2.1)) else { return false };
        if [a, b].contains(&d) || [a, b].contains(&e) {
            return false;
        }
        // The atoms strictly between the two bonds, going round one way.
        let fwd = |from: usize, to: &[usize]| (1..n).find(|k| to.contains(&((from + k) % n))).map(|k| k - 1);
        let hi1 = if (a + 1) % n == b { b } else { a };
        let lo1 = if hi1 == a { b } else { a };
        let (Some(x), Some(y)) = (fwd(hi1, &[d, e]), (1..n).find(|k| [d, e].contains(&((lo1 + n - k) % n))).map(|k| k - 1)) else { return false };
        x.abs_diff(y) <= 1
    };
    fn grow(c: &Cata, g: &[usize], prev: usize, cur: usize, seen: &mut Vec<usize>, opposite: &dyn Fn(&[usize], (usize, usize), (usize, usize)) -> bool) -> usize {
        let mut best = seen.len();
        let Some(inb) = ring_bond(c, prev, cur) else { return best };
        for &nx in g {
            if seen.contains(&nx) {
                continue;
            }
            let Some(out) = ring_bond(c, cur, nx) else { continue };
            if !opposite(&c.rings[cur], inb, out) {
                continue;
            }
            seen.push(nx);
            best = best.max(grow(c, g, cur, nx, seen, opposite));
            seen.pop();
        }
        best
    }
    let mut best = 1;
    for &i in g {
        for &j in g {
            if i != j && ring_bond(c, i, j).is_some() {
                let mut seen = vec![i, j];
                best = best.max(grow(c, g, i, j, &mut seen, &opposite));
            }
        }
    }
    best
}

/// A retained hydrocarbon with no template of its own as an attached component: one whose atoms
/// all lie on its periphery, which its numbering goes round (the indacenes).
fn retained_attached(atoms: &[usize], els: &[u8], adj: &[Vec<usize>]) -> Option<crate::fused3::Part> {
    let set: Vec<usize> = atoms.to_vec();
    let nbs = |i: usize| -> Vec<usize> { adj[i].iter().copied().filter(|x| set.contains(x)).collect() };
    let (t, maps) = retained_system(&set, &|i| els[i], &nbs)?;
    let n = t.atoms.len();
    let bonded = |a: usize, b: usize| t.bonds.iter().any(|&(x, y)| (x as usize, y as usize) == (a, b) || (x as usize, y as usize) == (b, a));
    if !(0..n).all(|k| bonded(k, (k + 1) % n)) {
        return None;
    }
    Some(crate::fused3::Part { els: t.atoms.iter().map(|a| a.0).collect(), maps, labels: t.atoms.iter().map(|a| a.1.to_string()).collect(), name: Some(t) })
}

/// A retained system whose locants do not run straight round its periphery (anthracene, with 9
/// and 10 last) as an attached component, which is asked for its locants only, never its letters.
fn listed_attached(atoms: &[usize], els: &[u8], adj: &[Vec<usize>]) -> Option<crate::fused3::Part> {
    let set: Vec<usize> = atoms.to_vec();
    let nbs = |i: usize| -> Vec<usize> { adj[i].iter().copied().filter(|x| set.contains(x)).collect() };
    let (ti, maps) = crate::hetero::match_system(&set, &|i| els[i], &nbs, false)?;
    let t = &crate::hetero::TEMPLATES[ti];
    if t.name.contains('[') || t.fixed_prefix.is_some() || t.name.contains('\u{3bb}') || t.saturated {
        return None;
    }
    Some(crate::fused3::Part { els: t.atoms.iter().map(|a| a.0).collect(), maps, labels: t.atoms.iter().map(|a| a.1.to_string()).collect(), name: Some(t) })
}

/// The locants an attached component cites where it meets the base: its atoms along the shared
/// path, in the direction of the base's lettering and as low as its own numbering allows. An
/// atom the component itself holds in two rings carries a letter of its own, so it is left out
/// (P-25.3.1.3), and a carbocyclic component cites nothing.
fn own_locants_path(att: &crate::fused3::Part, path: &[usize], group: Vec<usize>, adj: &[Vec<usize>]) -> Option<Vec<String>> {
    if att.els.iter().all(|&e| e == C) && att.name.is_none() {
        return Some(Vec::new());
    }
    // The component's own fusion carbons: those bonded to three atoms of the component.
    let inner = |a: usize| adj[a].iter().filter(|x| group.contains(x)).count() > 2;
    let mut best: Option<(Vec<u32>, Vec<u32>, Vec<String>)> = None;
    for m in &att.maps {
        let mut seq: Vec<String> = Vec::new();
        let mut fine = true;
        for &p in path {
            let Some(pos) = m.iter().position(|&x| x == p) else {
                fine = false;
                break;
            };
            // (Both ends of an ortho fusion are cited, a fusion atom too: P-25.3.8.4.)
            if inner(p) && att.els[pos] == C && path.len() > 2 {
                continue;
            }
            seq.push(att.labels[pos].clone());
        }
        if !fine {
            continue;
        }
        let keys: Vec<u32> = seq.iter().map(|x| crate::hetero::locant_key(x)).collect();
        let mut sorted = keys.clone();
        sorted.sort();
        if best.as_ref().is_none_or(|x| (&sorted, &keys) < (&x.0, &x.1)) {
            best = Some((sorted, keys, seq));
        }
    }
    best.map(|x| x.2)
}

/// The fusion name of a catafused system of four rings and more: the most senior named component
/// as the base, every other ring group cited as an attached component on one of its bonds
/// ("naphtho[2,1-f]quinoline", "pyrido[2,3-b]carbazole", "benzo[a]acridine").
fn fusion_name(els: &[u8], adj: &[Vec<usize>], c: &Cata) -> Vec<String> {
    let nrings = c.rings.len();
    let groups = ring_groups(c, 5.min(nrings - 1));
    // The base: a group of rings with a name of its own, the rest falling into groups that each
    // share one bond with it.
    let mut all: Vec<(crate::fused3::Senior, Vec<u32>, String)> = Vec::new();
    let ranked = |mut all: Vec<(crate::fused3::Senior, Vec<u32>, String)>| -> Vec<String> {
        all.sort_by(|x, y| y.0.cmp(&x.0).then(x.1.cmp(&y.1)));
        // Only names on the senior base: one on a lesser base is not the name of the system,
        // even where it is the only one that reads back.
        let top = all.first().map(|x| x.0.clone());
        all.retain(|x| Some(&x.0) == top.as_ref());
        let mut out: Vec<String> = Vec::new();
        for x in all {
            if !out.contains(&x.2) {
                out.push(x.2);
            }
        }
        out
    };
    // A system of many rings offers a great many bases and numberings to try. The search is cut
    // off after this many, so that no one structure can hold the program up; the count is of
    // steps taken, not of time, so the same drawing is always named the same way.
    let mut budget = 200_000u32;
    for bg in &groups {
        let Some((base, base_text, sen)) = component(c, bg, els, adj, true) else { continue };
        // The base holds a heteroatom where the system has one (P-25.3.1.3 (a)); a hydrocarbon
        // base then comes in only through replacement names (P-25.5).
        if base.els.iter().all(|&e| e == C) && els.iter().any(|&e| e != C) {
            continue;
        }
        let base_adj = group_adj(c, bg, adj);
        // The rest of the rings, in groups that hang off the base one bond each.
        let rest: Vec<usize> = (0..nrings).filter(|k| !bg.contains(k)).collect();
        if rest.is_empty() {
            continue;
        }
        let mut parts: Vec<(Vec<usize>, Vec<(usize, usize)>)> = Vec::new();
        let mut options: Vec<Vec<Branch>> = Vec::new();
        let mut left = rest.clone();
        while let Some(&start) = left.first() {
            // The group of remaining rings this one belongs to.
            let mut g = vec![start];
            loop {
                let more: Vec<usize> = left.iter().copied().filter(|&k| !g.contains(&k) && g.iter().any(|&j| ring_bond(c, k, j).is_some())).collect();
                if more.is_empty() {
                    break;
                }
                g.extend(more);
            }
            g.sort();
            left.retain(|k| !g.contains(k));
            // It meets the base at one bond where the fusion is ortho, at two or three where
            // it is peri as well.
            let mut bonds: Vec<(usize, usize)> = g.iter().flat_map(|&k| bg.iter().filter_map(move |&j| ring_bond(c, k, j))).collect();
            bonds.sort();
            bonds.dedup();
            // The group as one attached component, or as the part of it next to the base with
            // the rest fused onto that in its turn (P-25.3.4.1.2).
            let near: Vec<usize> = g.iter().copied().filter(|&k| bg.iter().any(|&j| ring_bond(c, k, j).is_some())).collect();
            let brs = if bonds.is_empty() || bonds.len() > 4 { Vec::new() } else { branch(c, &g, &near, els, adj, 1) };
            if brs.is_empty() {
                // This base leaves a group that is not one attached component; another may do.
                parts.clear();
                break;
            }
            parts.push((brs[0].rings.clone(), bonds));
            options.push(brs);
        }
        if parts.is_empty() || parts.len() > 3 {
            continue;
        }
        // A base that is a benzo name is not used with benzo fused onto it (P-25.3.2.2.1).
        let mut found: Option<(Vec<u32>, String)> = None;
        let combos: usize = options.iter().map(|o| o.len()).product::<usize>().min(8);
        let bonds_of: Vec<Vec<(usize, usize)>> = parts.iter().map(|p| p.1.clone()).collect();
        for pick in 0..combos {
        let mut stride = 1;
        let mut branches: Vec<Branch> = Vec::new();
        for o in &options {
            branches.push(o[(pick / stride) % o.len()].clone());
            stride *= o.len();
        }
        // A peri-fused component under prefixes of higher order usually hides a larger retained
        // system ("benzo[k]fluoranthene"), which is not looked for here.
        // A single ring fused peri is no such case: "indeno[7′,1′:5,6,7]cycloocta[1,2,3-de]quinoline".
        if branches.iter().zip(&bonds_of).any(|(b, bs)| !b.kids.is_empty() && bs.len() > 1 && b.rings.len() > 1) || (branches.iter().any(|b| !b.kids.is_empty()) && branches.iter().zip(&bonds_of).any(|(b, bs)| bs.len() > 1 && b.kids.is_empty())) {
            continue;
        }
        let parts: Vec<(Vec<usize>, Vec<(usize, usize)>)> = branches.iter().zip(&bonds_of).map(|(b, bs)| (b.rings.clone(), bs.clone())).collect();
        let atts: Vec<(crate::fused3::Part, String)> = branches.iter().map(|b| (b.part.clone(), b.text.clone())).collect();
        if crate::fused3::benzo_name(&base_text) && atts.iter().any(|(_, t)| t == "benzo") {
            continue;
        }
        // Nor with anything fused onto its benzene ring: the ring is then part of a larger
        // component, or a prefix of its own ("naphtho[2′,1′:3,4]phenanthro[1,2-b]thiophene",
        // "cyclopenta[3,4]naphtho[1,2-d][1,3]oxazole"; P-25.3.4.2.2).
        if crate::fused3::benzo_name(&base_text) {
            let benzene: Vec<&Vec<usize>> = bg.iter().map(|&k| &c.rings[k]).filter(|r| r.iter().all(|&a| els[a] == C)).collect();
            if parts.iter().any(|(_, bs)| bs.iter().all(|&(a, b)| benzene.iter().any(|r| r.contains(&a) && r.contains(&b)))) {
                continue;
            }
        }
        // One numbering of the base serves every attachment: the lowest letters win.
        for bo in &base.maps {
            budget = budget.saturating_sub(1);
            if budget == 0 {
                return ranked(all);
            }
            let Some(ring_order) = base_periphery(&base, bo, &base_adj) else { continue };
            let mut descs: Vec<(usize, usize, Vec<String>, String)> = Vec::new();
            // What is fused onto each attached component in its turn: the names alone, for
            // the order of citation, the text with its descriptors, and the key to compare by.
            let mut higher: Vec<(String, String, Vec<u32>)> = Vec::new();
            let mut ok = true;
            for (k, (g, bs)) in parts.iter().enumerate() {
                // The letters of the shared bonds, which must run on round the base's periphery.
                let mut ls: Vec<usize> = Vec::new();
                for &(a, b) in bs {
                    match crate::fused3::letter(&ring_order, a, b) {
                        Some((l, _)) => ls.push(l),
                        None => {
                            ok = false;
                            break;
                        }
                    }
                }
                if !ok {
                    break;
                }
                ls.sort();
                let m = ring_order.len();
                // Where the run wraps past the last side, the first letter is the one the run
                // starts at ("mna", not "amn").
                let first = (0..ls.len())
                    .find(|&i| ls.iter().all(|&l| (0..ls.len()).any(|j| l == (ls[i] + j) % m)) && (0..ls.len()).all(|j| ls.contains(&((ls[i] + j) % m))))
                    .map(|i| ls[i]);
                let Some(first) = first else {
                    ok = false;
                    break;
                };
                let path: Vec<usize> = (0..=ls.len()).map(|i| ring_order[(first + i) % m]).collect();
                let Some(mut seq) = own_locants_path(&atts[k].0, &path, group_atoms(c, g), adj) else {
                    ok = false;
                    break;
                };
                // Components fused onto this one are placed by its own locants, so by one of
                // its numberings that gives the locants just cited.
                let mut over: Option<(Vec<u32>, String, String)> = None;
                if branches[k].kids.is_empty() {
                    over = Some((Vec::new(), String::new(), String::new()));
                } else {
                    let group = group_atoms(c, g);
                    // A carbocycle that carries components of its own is numbered for them, so
                    // it cites its locants here too, 1 and 2: "cyclohepta[1,2-b]quinoline".
                    let bare = seq.is_empty();
                    let mut cited: Option<Vec<String>> = None;
                    for m in &branches[k].part.maps {
                        let here = if bare { raw_locants(&branches[k].part, m, &path) } else { locants_by(&branches[k].part, m, &path, &group, adj) };
                        let Some(here) = here else { continue };
                        if bare && !here.iter().enumerate().all(|(i, l)| *l == (i + 1).to_string()) {
                            continue;
                        }
                        if !bare && here != seq {
                            continue;
                        }
                        if let Some(x) = kids_text(c, &branches[k], m, adj, 1) {
                            if over.as_ref().is_none_or(|o| x.0 < o.0) {
                                over = Some(x);
                                cited = Some(here);
                            }
                        }
                    }
                    if let (true, Some(h)) = (bare, cited) {
                        seq = h;
                    }
                }
                let Some((hk, hn, ht)) = over else {
                    ok = false;
                    break;
                };
                descs.push((first, ls.len(), seq, atts[k].1.clone()));
                higher.push((hn, ht, hk));
            }
            if !ok {
                continue;
            }
            // The two lists stay in step through the sorting below.
            let mut both: Vec<((usize, usize, Vec<String>, String), (String, String, Vec<u32>))> = descs.into_iter().zip(higher).collect();
            // A component is cited by the whole of its prefix, the ones fused onto it first
            // ("furo[2′,3′:4,5]pyrrolo[2,3-b]imidazo[4,5-e]pyrazine", P-25.3.4.2.3).
            both.sort_by(|x, y| citation_key(&format!("{}{}", x.1.0, x.0.3)).cmp(&citation_key(&format!("{}{}", y.1.0, y.0.3))).then(x.0.0.cmp(&y.0.0)));
            let (mut descs, higher): (Vec<_>, Vec<_>) = both.into_iter().unzip();
            // The attached components are cited in alphanumerical order (P-25.3.2.3): sorted above.
            let _ = &mut descs;
            // A descriptor's letters: one side for an ortho fusion, a run of them for a peri
            // one, written together ("de", "mna").
            let letters = |d: &(usize, usize, Vec<String>, String)| -> String {
                let m = ring_order.len();
                (0..d.1).map(|i| letter_char((d.0 + i) % m)).collect()
            };
            let one = |d: &(usize, usize, Vec<String>, String)| -> String {
                if d.2.is_empty() { letters(d) } else { format!("{}-{}", d.2.join(","), letters(d)) }
            };
            let mut text = String::new();
            let mut multiplied = 0usize;
            let mut k = 0;
            while k < descs.len() {
                let plain = |j: usize| higher[j].1.is_empty();
                let same = if plain(k) { (k + 1..descs.len()).take_while(|&j| descs[j].3 == descs[k].3 && plain(j)).count() + 1 } else { 1 };
                if same > 1 {
                    multiplied += same;
                    // The same component more than once: "dibenzo[b,f]", "difuro[3,2-b:3′,4′-e]" —
                    // the locants of the second are primed, of the third doubly (P-25.3.4.1.2).
                    let inner: Vec<String> = descs[k..k + same]
                        .iter()
                        .enumerate()
                        .map(|(j, d)| {
                            if d.2.is_empty() {
                                letters(d)
                            } else {
                                format!("{}-{}", d.2.iter().map(|x| format!("{}{}", x, "\u{2032}".repeat(j))).collect::<Vec<_>>().join(","), letters(d))
                            }
                        })
                        .collect();
                    let sep = if descs[k].2.is_empty() { "," } else { ":" };
                    if same > 3 {
                        ok = false;
                        break;
                    }
                    text.push_str(&format!("{}{}[{}]", ["di", "tri"][same - 2], descs[k].3, inner.join(sep)));
                } else {
                    // An italic prefix is set off from the bracket before it:
                    // "as-indaceno[2,3-b]-s-indaceno[1,2-e]pyridine".
                    if !text.is_empty() && higher[k].1.is_empty() && (descs[k].3.starts_with("s-") || descs[k].3.starts_with("as-")) {
                        text.push('-');
                    }
                    text.push_str(&higher[k].1);
                    text.push_str(&descs[k].3);
                    text.push_str(&format!("[{}]", one(&descs[k])));
                }
                k += same;
            }
            if !ok {
                continue;
            }
            text.push_str(&base_text);
            // Where the base lies (P-25.3.4.2.1): no component of higher than first order if that
            // can be, then as many of first order as can be, of second order, and so on, then as
            // many alike as a multiplying prefix can cite together. After that the letters
            // (P-25.3.4.2.4): as a set, in the order cited, then the locants likewise.
            let second: usize = branches.iter().map(|b| b.kids.len()).sum();
            let third: usize = branches.iter().flat_map(|b| b.kids.iter()).map(|x| x.kids.len()).sum();
            let mut key: Vec<u32> = vec![u32::from(second > 0), 1000 - branches.len() as u32, 1000 - second as u32, 1000 - third as u32, 1000 - multiplied as u32];
            let sides = ring_order.len();
            let mut set: Vec<u32> = descs.iter().flat_map(|d| (0..d.1).map(move |i| ((d.0 + i) % sides) as u32)).collect();
            set.sort();
            key.extend(set);
            key.extend(descs.iter().map(|d| d.0 as u32));
            let mut locs: Vec<u32> = descs.iter().flat_map(|d| d.2.iter().map(|x| crate::hetero::locant_key(x))).collect();
            let cited = locs.clone();
            locs.sort();
            key.extend(locs);
            key.extend(cited);
            key.extend(higher.iter().flat_map(|h| h.2.iter().copied()));
            if found.as_ref().is_none_or(|f| key < f.0) {
                found = Some((key, text));
            }
        }
        }
        let Some((key, text)) = found else { continue };
        // A name on one parent comes after a multiparent name on the same parent.
        let mut k1 = vec![1u32];
        k1.extend(key);
        all.push((sen, k1, text));
    }
    all.extend(multiparent_names(els, adj, c, &groups));
    all.extend(multiparent_more(els, adj, c, &groups));
    ranked(all)
}

/// Multiparent names with more to them (P-25.3.7.2, P-25.3.7.3): components fused onto the
/// parents, cited by the parent's letters, primed for the second parent
/// ("tribenzo[c,d′,e]benzo[1,2-a:4,5-a′]di[7]annulene"); components fused onto the interparent
/// component, cited right in front of it ("furo[3′,4′:6,7]cyclohepta[1,2-b:5,4-b′]dipyridine");
/// and two parents joined through three components, the outer two alike
/// ("benzo[1′′,2′′:3,4;4′′,5′′:3′,4′]dicyclobuta[1,2-b:1′,2′-c′]difuran").
fn multiparent_more(els: &[u8], adj: &[Vec<usize>], c: &Cata, groups: &[Vec<usize>]) -> Vec<(crate::fused3::Senior, Vec<u32>, String)> {
    let nrings = c.rings.len();
    let key_of = |l: &String| crate::hetero::locant_key(l);
    let touch = |g: &[usize], h: &[usize]| g.iter().any(|&i| h.iter().any(|&j| ring_bond(c, i, j).is_some()));
    let shared = |g: &[usize], h: &[usize]| -> Vec<(usize, usize)> {
        let mut b: Vec<(usize, usize)> = g.iter().flat_map(|&k| h.iter().filter_map(move |&j| ring_bond(c, k, j))).collect();
        b.sort();
        b.dedup();
        b
    };
    // A set of rings as its connected pieces.
    let pieces = |set: &[usize]| -> Vec<Vec<usize>> {
        let mut left: Vec<usize> = set.to_vec();
        let mut out: Vec<Vec<usize>> = Vec::new();
        while let Some(&s) = left.first() {
            let mut h = vec![s];
            loop {
                let more: Vec<usize> = left.iter().copied().filter(|&k| !h.contains(&k) && h.iter().any(|&j| ring_bond(c, k, j).is_some())).collect();
                if more.is_empty() {
                    break;
                }
                h.extend(more);
            }
            h.sort();
            left.retain(|k| !h.contains(k));
            out.push(h);
        }
        out
    };
    let primes = |n: usize| "\u{2032}".repeat(n);
    // The run of sides of a parent that these bonds are: where it starts and how long it is.
    let run = |ring_order: &[usize], bs: &[(usize, usize)]| -> Option<(usize, usize)> {
        let n = ring_order.len();
        let ls: Vec<usize> = bs.iter().map(|&(a, b)| crate::fused3::letter(ring_order, a, b).map(|x| x.0)).collect::<Option<_>>()?;
        let first = ls.iter().copied().find(|&f| (0..ls.len()).all(|j| ls.contains(&((f + j) % n))))?;
        Some((first, ls.len()))
    };
    let letters = |first: usize, len: usize, n: usize, j: usize| -> String { (0..len).map(|i| format!("{}{}", letter_char((first + i) % n), primes(j))).collect() };
    let mut out: Vec<(crate::fused3::Senior, Vec<u32>, String)> = Vec::new();
    for (i, bg) in groups.iter().enumerate() {
        let Some((base, base_text, sen)) = component(c, bg, els, adj, true) else { continue };
        let twins: Vec<(&Vec<usize>, crate::fused3::Part)> = groups[i + 1..]
            .iter()
            .filter(|g| g.len() == bg.len() && !g.iter().any(|k| bg.contains(k)) && !touch(g, bg))
            .filter_map(|g| component(c, g, els, adj, true).filter(|x| x.1 == base_text).map(|x| (g, x.0)))
            .collect();
        let mut sets: Vec<Vec<(&Vec<usize>, crate::fused3::Part)>> = Vec::new();
        for (a, ta) in twins.iter().enumerate() {
            sets.push(vec![(bg, base.clone()), ta.clone()]);
            for tb in &twins[a + 1..] {
                if !tb.0.iter().any(|k| ta.0.contains(k)) && !touch(tb.0, ta.0) {
                    sets.push(vec![(bg, base.clone()), ta.clone(), tb.clone()]);
                }
            }
        }
        for parents in sets {
            let k = parents.len();
            let rest: Vec<usize> = (0..nrings).filter(|r| !parents.iter().any(|p| p.0.contains(r))).collect();
            if rest.len() < 2 || rest.len() > 7 {
                continue;
            }
            let multiplied = if base_text.starts_with('[') && !base_text.contains("annulene") { format!("{}({})", ["bis", "tris"][k - 2], base_text) } else { format!("{}{}", ["di", "tri"][k - 2], base_text) };
            let orders: Vec<Vec<usize>> = if k == 2 { vec![vec![0, 1], vec![1, 0]] } else { vec![vec![0, 1, 2], vec![0, 2, 1], vec![1, 0, 2], vec![1, 2, 0], vec![2, 0, 1], vec![2, 1, 0]] };
            let mut best: Option<(Vec<u32>, String)> = None;
            // One interparent component, the other rings fused onto it or onto a parent.
            for ig in groups.iter().filter(|g| g.len() <= 3 && g.len() < rest.len() && g.iter().all(|r| rest.contains(r))) {
                if parents.iter().any(|p| !(1..=3).contains(&shared(ig, p.0).len())) {
                    continue;
                }
                let Some((ipart, itext, _)) = component(c, ig, els, adj, false) else { continue };
                let igroup = group_atoms(c, ig);
                let inner = |a: usize| adj[a].iter().filter(|x| igroup.contains(x)).count() > 2;
                let extra: Vec<usize> = rest.iter().copied().filter(|r| !ig.contains(r)).collect();
                let mut ikids: Vec<Branch> = Vec::new();
                // (which parent, the component, the bonds it shares with the parent)
                let mut firsts: Vec<(usize, Branch, Vec<(usize, usize)>)> = Vec::new();
                let mut fine = true;
                for h in pieces(&extra) {
                    let on: Vec<usize> = (0..k).filter(|&j| touch(&h, parents[j].0)).collect();
                    let host: &[usize] = match (touch(&h, ig), &on[..]) {
                        (true, []) => ig,
                        (false, [j]) => parents[*j].0,
                        _ => {
                            fine = false;
                            break;
                        }
                    };
                    let bonds = shared(&h, host);
                    let near: Vec<usize> = h.iter().copied().filter(|&r| host.iter().any(|&j| ring_bond(c, r, j).is_some())).collect();
                    let br = if (1..=3).contains(&bonds.len()) { branch(c, &h, &near, els, adj, 1).into_iter().next() } else { None };
                    let Some(br) = br else {
                        fine = false;
                        break;
                    };
                    match on[..] {
                        [j] => firsts.push((j, br, bonds)),
                        _ => ikids.push(br),
                    }
                }
                if !fine {
                    continue;
                }
                let ibranch = Branch { rings: ig.clone(), part: ipart.clone(), text: itext.clone(), kids: ikids };
                let lettered = !base_text.contains("annulene") || !firsts.is_empty() || els.iter().any(|&e| e != C);
                // The parent's sides taken, the interparent component's side first.
                struct Side {
                    key: (Vec<u32>, u32, Vec<u32>, Vec<u32>, Vec<u32>),
                    ifirst: usize,
                    ilen: usize,
                    ilocs: Vec<String>,
                    n: usize,
                    // (the names before this one, the name, first letter, how many, own locants, the text before it)
                    items: Vec<(String, String, usize, usize, Vec<String>, String)>,
                }
                for m in &ipart.maps {
                    let Some((hk, _, ht)) = kids_text(c, &ibranch, m, adj, 1) else { continue };
                    let mut sides: Vec<Side> = Vec::new();
                    for (j, p) in parents.iter().enumerate() {
                        let ibonds = shared(ig, p.0);
                        let mut bp: Option<Side> = None;
                        for bo in &p.1.maps {
                            let Some(ring_order) = base_periphery(&p.1, bo, adj) else { continue };
                            let n = ring_order.len();
                            let Some((ifirst, ilen)) = run(&ring_order, &ibonds) else { continue };
                            let mut ilocs: Vec<String> = Vec::new();
                            let mut ok = true;
                            for x in 0..=ilen {
                                let q = ring_order[(ifirst + x) % n];
                                let Some(pos) = m.iter().position(|&y| y == q) else {
                                    ok = false;
                                    break;
                                };
                                // A fusion carbon atom of the component itself inside a peri
                                // fusion is not cited (P-25.3.8.4).
                                if ilen > 1 && inner(q) && ipart.els[pos] == C {
                                    continue;
                                }
                                ilocs.push(ipart.labels[pos].clone());
                            }
                            if !ok || ilocs.len() < 2 {
                                continue;
                            }
                            let mut items: Vec<(String, String, usize, usize, Vec<String>, String)> = Vec::new();
                            let mut all: Vec<u32> = (0..ilen).map(|x| ((ifirst + x) % n) as u32).collect();
                            let mut hks: Vec<u32> = Vec::new();
                            for (_, br, bonds) in firsts.iter().filter(|f| f.0 == j) {
                                let Some((first, len)) = run(&ring_order, bonds) else {
                                    ok = false;
                                    break;
                                };
                                let path: Vec<usize> = (0..=len).map(|x| ring_order[(first + x) % n]).collect();
                                let group = group_atoms(c, &br.rings);
                                let Some(mut seq) = own_locants_path(&br.part, &path, group.clone(), adj) else {
                                    ok = false;
                                    break;
                                };
                                let mut over: Option<(Vec<u32>, String, String)> = None;
                                if br.kids.is_empty() {
                                    over = Some((Vec::new(), String::new(), String::new()));
                                } else {
                                    // A carbocycle that carries components of its own cites its
                                    // locants, 1 and 2: "thieno[2′,3′:3,4]cyclopenta[1,2-e]".
                                    let bare = seq.is_empty();
                                    let mut cited: Option<Vec<String>> = None;
                                    for bm in &br.part.maps {
                                        let here = if bare { raw_locants(&br.part, bm, &path) } else { locants_by(&br.part, bm, &path, &group, adj) };
                                        let Some(here) = here else { continue };
                                        if bare && !here.iter().enumerate().all(|(x, l)| *l == (x + 1).to_string()) {
                                            continue;
                                        }
                                        if !bare && here != seq {
                                            continue;
                                        }
                                        if let Some(x) = kids_text(c, br, bm, adj, 1) {
                                            if over.as_ref().is_none_or(|o| x.0 < o.0) {
                                                over = Some(x);
                                                cited = Some(here);
                                            }
                                        }
                                    }
                                    if let (true, Some(h)) = (bare, cited) {
                                        seq = h;
                                    }
                                }
                                let Some((ok_key, on, ot)) = over else {
                                    ok = false;
                                    break;
                                };
                                all.extend((0..len).map(|x| ((first + x) % n) as u32));
                                hks.extend(ok_key);
                                items.push((on, br.text.clone(), first, len, seq, ot));
                            }
                            if !ok {
                                continue;
                            }
                            all.sort();
                            let lk: Vec<u32> = ilocs.iter().map(key_of).collect();
                            let mut rest_key: Vec<u32> = items.iter().map(|x| x.2 as u32).collect();
                            rest_key.extend(items.iter().flat_map(|x| x.4.iter().map(key_of)));
                            rest_key.extend(hks);
                            let mut low = lk.clone();
                            low.sort();
                            let key = (if lettered { all } else { Vec::new() }, if lettered { ifirst as u32 } else { 0 }, low, lk, rest_key);
                            if bp.as_ref().is_none_or(|b| key < b.key) {
                                bp = Some(Side { key, ifirst, ilen, ilocs, n, items });
                            }
                        }
                        match bp {
                            Some(b) => sides.push(b),
                            None => break,
                        }
                    }
                    if sides.len() != k {
                        continue;
                    }
                    for order in &orders {
                        // More parents first; the whole of the rest as one interparent component
                        // before a part of it; then a larger part before a smaller.
                        let mut key: Vec<u32> = vec![0, 3 - k as u32, 1000 + 3 - ig.len() as u32];
                        if lettered {
                            let mut set: Vec<u32> = sides.iter().flat_map(|x| x.key.0.iter().copied()).collect();
                            set.sort();
                            key.extend(set);
                            key.extend(order.iter().map(|&j| sides[j].ifirst as u32));
                        }
                        let cited: Vec<u32> = order.iter().flat_map(|&j| sides[j].ilocs.iter().map(key_of)).collect();
                        let mut low = cited.clone();
                        low.sort();
                        key.extend(low);
                        key.extend(cited);
                        // The components on the parents, in the order cited: by name, then by
                        // letter, the unprimed parent's first.
                        let mut items: Vec<(String, usize, usize, usize, usize, usize)> = Vec::new();
                        for (at, &j) in order.iter().enumerate() {
                            for (x, it) in sides[j].items.iter().enumerate() {
                                items.push((format!("{}{}", it.0, it.1), it.2, at, j, x, it.3));
                            }
                        }
                        items.sort();
                        key.extend(items.iter().map(|x| x.2 as u32));
                        key.extend(order.iter().flat_map(|&j| sides[j].key.4.iter().copied()));
                        key.extend(hk.iter().copied());
                        let mut text = String::new();
                        let mut x = 0;
                        let mut fine = true;
                        while x < items.len() {
                            let it = |y: usize| &sides[items[y].3].items[items[y].4];
                            let plain = |y: usize| it(y).4.is_empty() && it(y).5.is_empty();
                            let same = (x + 1..items.len()).take_while(|&y| items[y].0 == items[x].0).count() + 1;
                            let cite = |y: usize| letters(items[y].1, items[y].5, sides[items[y].3].n, items[y].2);
                            if same == 1 {
                                let own = if it(x).4.is_empty() { String::new() } else { format!("{}-", it(x).4.join(",")) };
                                text.push_str(&format!("{}{}[{}{}]", it(x).5, it(x).1, own, cite(x)));
                            } else if (x..x + same).all(plain) && same <= 4 {
                                text.push_str(&format!("{}{}[{}]", ["di", "tri", "tetra"][same - 2], it(x).1, (x..x + same).map(cite).collect::<Vec<_>>().join(",")));
                            } else {
                                // Several of one component with locants of their own on the
                                // parents: not written yet.
                                fine = false;
                                break;
                            }
                            x += same;
                        }
                        if !fine {
                            continue;
                        }
                        let inside: Vec<String> = order
                            .iter()
                            .enumerate()
                            .map(|(at, &j)| {
                                let sd = &sides[j];
                                if lettered { format!("{}-{}", sd.ilocs.join(","), letters(sd.ifirst, sd.ilen, sd.n, at)) } else { sd.ilocs.join(",") }
                            })
                            .collect();
                        text.push_str(&format!("{}{}[{}]{}", ht, itext, inside.join(":"), multiplied));
                        if best.as_ref().is_none_or(|b| key < b.0) {
                            best = Some((key, text));
                        }
                    }
                }
            }
            // Three interparent components: one in the middle and, between it and each parent,
            // two that are alike, every fusion an ortho one.
            if k == 2 && best.is_none() {
                let outer: Vec<Vec<usize>> = parents.iter().map(|p| rest.iter().copied().filter(|&r| touch(&[r], p.0)).collect()).collect();
                let mid: Vec<usize> = rest.iter().copied().filter(|r| !outer.iter().any(|o| o.contains(r))).collect();
                let apart = !outer[0].is_empty() && !outer[1].is_empty() && !outer[0].iter().any(|r| outer[1].contains(r)) && !touch(&outer[0], &outer[1]);
                let named = |g: &[usize]| if pieces(g).len() == 1 { component(c, g, els, adj, false) } else { None };
                if let (true, Some((mpart, mtext, _)), Some((o0, otext, _)), Some((o1, otext1, _))) = (apart && !mid.is_empty(), named(&mid), named(&outer[0]), named(&outer[1])) {
                    let oparts = [o0, o1];
                    let joins: Vec<(Vec<(usize, usize)>, Vec<(usize, usize)>)> = (0..2).map(|j| (shared(&outer[j], parents[j].0), shared(&outer[j], &mid))).collect();
                    if otext == otext1 && joins.iter().all(|x| x.0.len() == 1 && x.1.len() == 1) {
                        // For each parent: its letter, the outer component's locants there, its
                        // locants at the middle one, lower first, and the two atoms these are.
                        // (Numberings that do equally well there are all kept: the middle
                        // component's locants choose between them.)
                        type End = (usize, Vec<String>, Vec<String>, [usize; 2]);
                        let mut ends: Vec<Vec<End>> = Vec::new();
                        for j in 0..2 {
                            let mut bj: Option<(u32, Vec<u32>, Vec<u32>, Vec<u32>)> = None;
                            let mut kept: Vec<End> = Vec::new();
                            for bo in &parents[j].1.maps {
                                let Some(ring_order) = base_periphery(&parents[j].1, bo, adj) else { continue };
                                let n = ring_order.len();
                                let Some((first, _)) = run(&ring_order, &joins[j].0) else { continue };
                                let path = [ring_order[first], ring_order[(first + 1) % n]];
                                for om in &oparts[j].maps {
                                    let Some(at_parent) = raw_locants(&oparts[j], om, &path) else { continue };
                                    let (x, y) = joins[j].1[0];
                                    let Some(mut at_mid) = raw_locants(&oparts[j], om, &[x, y]) else { continue };
                                    let mut atoms = [x, y];
                                    if key_of(&at_mid[0]) > key_of(&at_mid[1]) {
                                        at_mid.reverse();
                                        atoms.reverse();
                                    }
                                    let cited: Vec<u32> = at_parent.iter().map(key_of).collect();
                                    let mut low = cited.clone();
                                    low.sort();
                                    let key = (first as u32, low, cited, at_mid.iter().map(key_of).collect::<Vec<u32>>());
                                    let end: End = (first, at_parent, at_mid, atoms);
                                    match bj.as_ref().map(|b| key.cmp(b)) {
                                        Some(std::cmp::Ordering::Greater) => {}
                                        Some(std::cmp::Ordering::Equal) => {
                                            if !kept.contains(&end) {
                                                kept.push(end);
                                            }
                                        }
                                        _ => {
                                            bj = Some(key);
                                            kept = vec![end];
                                        }
                                    }
                                }
                            }
                            ends.push(kept);
                        }
                        let n = base_periphery(&parents[0].1, &parents[0].1.maps[0], adj).map_or(1, |r| r.len());
                        for order in [[0usize, 1], [1, 0]] {
                            for e0 in &ends[order[0]] {
                                for e1 in &ends[order[1]] {
                                    let pair = [e0, e1];
                                    let mut bm: Option<(Vec<u32>, Vec<Vec<String>>)> = None;
                                    for mm in &mpart.maps {
                                        let own: Option<Vec<Vec<String>>> = pair.iter().map(|e| raw_locants(&mpart, mm, &e.3)).collect();
                                        let Some(own) = own else { continue };
                                        let cited: Vec<u32> = own.iter().flatten().map(key_of).collect();
                                        let mut low = cited.clone();
                                        low.sort();
                                        low.extend(cited);
                                        if bm.as_ref().is_none_or(|b| low < b.0) {
                                            bm = Some((low, own));
                                        }
                                    }
                                    let Some((mk, own)) = bm else { continue };
                                    let mut key: Vec<u32> = vec![0, 1, 2000];
                                    key.extend(pair.iter().map(|e| e.0 as u32));
                                    key.extend(pair.iter().flat_map(|e| e.1.iter().map(key_of)));
                                    key.extend(mk);
                                    let middle: Vec<String> = pair
                                        .iter()
                                        .enumerate()
                                        .map(|(at, e)| format!("{}:{}", own[at].iter().map(|l| format!("{}{}", l, primes(2))).collect::<Vec<_>>().join(","), e.2.iter().map(|l| format!("{}{}", l, primes(at))).collect::<Vec<_>>().join(",")))
                                        .collect();
                                    let outers: Vec<String> = pair
                                        .iter()
                                        .enumerate()
                                        .map(|(at, e)| format!("{}-{}", e.1.iter().map(|l| format!("{}{}", l, primes(at))).collect::<Vec<_>>().join(","), letters(e.0, 1, n, at)))
                                        .collect();
                                    let two = if otext.starts_with('[') { format!("bis({})", otext) } else { format!("di{}", otext) };
                                    let text = format!("{}[{}]{}[{}]{}", mtext, middle.join(";"), two, outers.join(":"), multiplied);
                                    if best.as_ref().is_none_or(|b| key < b.0) {
                                        best = Some((key, text));
                                    }
                                }
                            }
                        }
                    }
                }
            }
            if let Some((key, text)) = best {
                out.push((sen.clone(), key, text));
            }
        }
    }
    out
}

/// Multiparent names (P-25.3.7.1): two or three of the same parent component, apart from one
/// another and all fused to one component between them, the interparent component — as many
/// parents as can be is preferred to as many attached components. The interparent component
/// cites its own locants for every parent, the letters of the second parent are primed, of the
/// third doubly: "benzo[1,2-f:4,5-g′]diindole", "phenanthro[4,5-bcd:1,2-c′]difuran",
/// "benzo[1,2:4,5]di[7]annulene" (an annulene has no letters to cite).
fn multiparent_names(els: &[u8], adj: &[Vec<usize>], c: &Cata, groups: &[Vec<usize>]) -> Vec<(crate::fused3::Senior, Vec<u32>, String)> {
    let nrings = c.rings.len();
    let mut found: Vec<(crate::fused3::Senior, crate::fused3::Senior, Vec<u32>, String)> = Vec::new();
    let touch = |g: &[usize], h: &[usize]| g.iter().any(|&i| h.iter().any(|&j| ring_bond(c, i, j).is_some()));
    let key_of = |l: &String| crate::hetero::locant_key(l);
    for (i, bg) in groups.iter().enumerate() {
        let Some((base, base_text, sen)) = component(c, bg, els, adj, true) else { continue };
        let twins: Vec<(&Vec<usize>, crate::fused3::Part)> = groups[i + 1..]
            .iter()
            .filter(|g| g.len() == bg.len() && !g.iter().any(|k| bg.contains(k)) && !touch(g, bg))
            .filter_map(|g| component(c, g, els, adj, true).filter(|x| x.1 == base_text).map(|x| (g, x.0)))
            .collect();
        let mut sets: Vec<Vec<(&Vec<usize>, crate::fused3::Part)>> = Vec::new();
        for (a, ta) in twins.iter().enumerate() {
            sets.push(vec![(bg, base.clone()), ta.clone()]);
            for tb in &twins[a + 1..] {
                if !tb.0.iter().any(|k| ta.0.contains(k)) && !touch(tb.0, ta.0) {
                    sets.push(vec![(bg, base.clone()), ta.clone(), tb.clone()]);
                }
            }
        }
        // Three parents before two: as many as can be.
        sets.sort_by_key(|x| std::cmp::Reverse(x.len()));
        for parents in sets {
            let rest: Vec<usize> = (0..nrings).filter(|k| !parents.iter().any(|p| p.0.contains(k))).collect();
            if rest.is_empty() || rest.len() > 3 {
                continue;
            }
            let mut seen = vec![rest[0]];
            loop {
                let more: Vec<usize> = rest.iter().copied().filter(|k| !seen.contains(k) && seen.iter().any(|&j| ring_bond(c, *k, j).is_some())).collect();
                if more.is_empty() {
                    break;
                }
                seen.extend(more);
            }
            if seen.len() != rest.len() {
                continue;
            }
            let Some((ipart, itext, isen)) = component(c, &rest, els, adj, false) else { continue };
            let igroup = group_atoms(c, &rest);
            let inner = |a: usize| adj[a].iter().filter(|x| igroup.contains(x)).count() > 2;
            let lettered = !base_text.contains("annulene");
            let shared: Vec<Vec<(usize, usize)>> = parents
                .iter()
                .map(|p| {
                    let mut b: Vec<(usize, usize)> = rest.iter().flat_map(|&k| p.0.iter().filter_map(move |&j| ring_bond(c, k, j))).collect();
                    b.sort();
                    b.dedup();
                    b
                })
                .collect();
            if shared.iter().any(|b| b.is_empty() || b.len() > 3) {
                continue;
            }
            let mut best: Option<(Vec<u32>, String)> = None;
            // One numbering of the interparent component serves every parent.
            for m in &ipart.maps {
                // For each parent: its letters in the order they run, and the locants cited.
                let mut ds: Vec<(Vec<usize>, Vec<String>)> = Vec::new();
                for (p, bs) in parents.iter().zip(&shared) {
                    let mut bp: Option<((usize, Vec<u32>), (Vec<usize>, Vec<String>))> = None;
                    for bo in &p.1.maps {
                        let Some(ring_order) = base_periphery(&p.1, bo, adj) else { continue };
                        let n = ring_order.len();
                        let ls: Option<Vec<usize>> = bs.iter().map(|&(a, b)| crate::fused3::letter(&ring_order, a, b).map(|x| x.0)).collect();
                        let Some(ls) = ls else { continue };
                        let Some(first) = ls.iter().copied().find(|&f| (0..ls.len()).all(|j| ls.contains(&((f + j) % n)))) else { continue };
                        let mut locs: Vec<String> = Vec::new();
                        let mut fine = true;
                        for k in 0..=ls.len() {
                            let q = ring_order[(first + k) % n];
                            let Some(pos) = m.iter().position(|&x| x == q) else {
                                fine = false;
                                break;
                            };
                            // A fusion carbon atom of the component itself is not cited (P-25.3.8.4).
                            if inner(q) && ipart.els[pos] == C {
                                continue;
                            }
                            locs.push(ipart.labels[pos].clone());
                        }
                        if !fine || locs.len() < 2 {
                            continue;
                        }
                        let key = (if lettered { first } else { 0 }, locs.iter().map(key_of).collect::<Vec<u32>>());
                        if bp.as_ref().is_none_or(|b| key < b.0) {
                            bp = Some((key, ((0..ls.len()).map(|j| (first + j) % n).collect(), locs)));
                        }
                    }
                    match bp {
                        Some(b) => ds.push(b.1),
                        None => break,
                    }
                }
                if ds.len() != parents.len() {
                    continue;
                }
                let rank = |d: &(Vec<usize>, Vec<String>)| (if lettered { d.0.clone() } else { Vec::new() }, d.1.iter().map(key_of).collect::<Vec<u32>>());
                ds.sort_by_key(rank);
                // More parents first.
                let mut key: Vec<u32> = vec![0, 3 - parents.len() as u32];
                if lettered {
                    let mut set: Vec<u32> = ds.iter().flat_map(|d| d.0.iter().map(|&l| l as u32)).collect();
                    set.sort();
                    key.extend(set);
                    key.extend(ds.iter().map(|d| d.0[0] as u32));
                }
                let cited: Vec<u32> = ds.iter().flat_map(|d| d.1.iter().map(key_of)).collect();
                let mut low = cited.clone();
                low.sort();
                key.extend(low);
                key.extend(cited);
                let inside: Vec<String> = ds
                    .iter()
                    .enumerate()
                    .map(|(j, d)| {
                        if lettered {
                            format!("{}-{}", d.1.join(","), d.0.iter().map(|&l| format!("{}{}", letter_char(l), "\u{2032}".repeat(j))).collect::<String>())
                        } else {
                            d.1.join(",")
                        }
                    })
                    .collect();
                let k = parents.len();
                let multiplied = if base_text.starts_with('[') && lettered { format!("{}({})", ["bis", "tris"][k - 2], base_text) } else { format!("{}{}", ["di", "tri"][k - 2], base_text) };
                let text = format!("{}[{}]{}", itext, inside.join(":"), multiplied);
                if best.as_ref().is_none_or(|b| key < b.0) {
                    best = Some((key, text));
                }
            }
            if let Some((key, text)) = best {
                found.push((sen.clone(), isen, key, text));
            }
        }
    }
    // Of the places for the same parents, the one with the senior interparent component
    // (P-25.3.4.2.1 (e)): "anthra[…]diisoquinoline", not "phenanthro[…]diisoquinoline".
    let lesser = |x: &(crate::fused3::Senior, crate::fused3::Senior, Vec<u32>, String)| found.iter().any(|y| y.0 == x.0 && y.2[1] == x.2[1] && y.1 > x.1);
    found.iter().filter(|x| !lesser(x)).map(|x| (x.0.clone(), x.2.clone(), x.3.clone())).collect()
}

/// A group of rings fused onto a host component, with the groups fused onto it in their turn:
/// a first-order component and its second-order ones, and so on (P-25.3.4.1.2).
#[derive(Clone)]
struct Branch {
    rings: Vec<usize>,
    part: crate::fused3::Part,
    text: String,
    kids: Vec<Branch>,
}

/// The connected group of rings `g` as a branch on a host that its rings `near` are fused to:
/// the whole group where it has a name of its own, otherwise the most senior named part of it
/// next to the host, the rest fused onto that.
fn branch(c: &Cata, g: &[usize], near: &[usize], els: &[u8], adj: &[Vec<usize>], depth: usize) -> Vec<Branch> {
    if g.len() <= 3 {
        if let Some((part, text, _)) = component(c, g, els, adj, false) {
            return vec![Branch { rings: g.to_vec(), part, text, kids: Vec::new() }];
        }
    }
    if depth >= 3 || near.is_empty() || near.len() > 3 {
        return Vec::new();
    }
    let mut start: Vec<usize> = near.to_vec();
    start.sort();
    start.dedup();
    let mut cands: Vec<Vec<usize>> = vec![start.clone()];
    let mut frontier = vec![start];
    while let Some(f) = frontier.pop() {
        if f.len() >= 3 {
            continue;
        }
        for &k in g {
            if f.contains(&k) || !f.iter().any(|&j| ring_bond(c, k, j).is_some()) {
                continue;
            }
            let mut v = f.clone();
            v.push(k);
            v.sort();
            if !cands.contains(&v) {
                cands.push(v.clone());
                frontier.push(v);
            }
        }
    }
    // Between parts equally senior, the one that leaves the fewest components to fuse on.
    let mut found: Vec<((crate::fused3::Senior, std::cmp::Reverse<usize>), Branch)> = Vec::new();
    // The most senior component next to the host, whether or not the rest can be fused onto it:
    // a lesser one may not take its place (P-25.3.4.1.1, P-25.5.2).
    let mut best_named: Option<crate::fused3::Senior> = None;
    for f in cands {
        if f.len() >= g.len() {
            continue;
        }
        let Some((part, text, sen)) = component(c, &f, els, adj, false) else { continue };
        if best_named.as_ref().is_none_or(|b| sen > *b) {
            best_named = Some(sen.clone());
        }
        let mut left: Vec<usize> = g.iter().copied().filter(|k| !f.contains(k)).collect();
        let mut kids: Vec<Branch> = Vec::new();
        let mut ok = true;
        while let Some(&s) = left.first() {
            let mut h = vec![s];
            loop {
                let more: Vec<usize> = left.iter().copied().filter(|&k| !h.contains(&k) && h.iter().any(|&j| ring_bond(c, k, j).is_some())).collect();
                if more.is_empty() {
                    break;
                }
                h.extend(more);
            }
            h.sort();
            left.retain(|k| !h.contains(k));
            let near_h: Vec<usize> = h.iter().copied().filter(|&k| f.iter().any(|&j| ring_bond(c, k, j).is_some())).collect();
            let shared = h.iter().flat_map(|&k| f.iter().filter_map(move |&j| ring_bond(c, k, j))).count();
            // Onto its host by one bond, or by two or three where the fusion is peri as well.
            let kid = if (1..=3).contains(&shared) { branch(c, &h, &near_h, els, adj, depth + 1).into_iter().next() } else { None };
            match kid {
                Some(b) => kids.push(b),
                None => {
                    ok = false;
                    break;
                }
            }
        }
        if ok {
            found.push(((sen, std::cmp::Reverse(kids.len())), Branch { rings: f, part, text, kids }));
        }
    }
    // Those that tie are all returned: the locants they lead to decide between them.
    let top = found.iter().map(|x| x.0.clone()).max();
    if top.as_ref().map(|t| &t.0) != best_named.as_ref() {
        return Vec::new();
    }
    found.into_iter().filter(|x| Some(&x.0) == top.as_ref()).map(|x| x.1).take(4).collect()
}

/// The locants a component cites for the atoms of `path` by one of its numberings; see
/// `own_locants_path`.
fn locants_by(att: &crate::fused3::Part, m: &[usize], path: &[usize], group: &[usize], adj: &[Vec<usize>]) -> Option<Vec<String>> {
    if att.els.iter().all(|&e| e == C) && att.name.is_none() {
        return Some(Vec::new());
    }
    let inner = |a: usize| adj[a].iter().filter(|x| group.contains(x)).count() > 2;
    let mut seq: Vec<String> = Vec::new();
    for &p in path {
        let pos = m.iter().position(|&x| x == p)?;
        if inner(p) && att.els[pos] == C && path.len() > 2 {
            continue;
        }
        seq.push(att.labels[pos].clone());
    }
    Some(seq)
}

/// The labels one numbering of a component gives the atoms of `path`, whatever it would cite.
fn raw_locants(att: &crate::fused3::Part, m: &[usize], path: &[usize]) -> Option<Vec<String>> {
    path.iter().map(|&p| m.iter().position(|&x| x == p).map(|pos| att.labels[pos].clone())).collect()
}

/// The prefixes of the components fused onto `host`, which is numbered by `map`: each with its
/// own locants, primed once more than its host's, then the host's ("furo[3′,2′:5,6]" before
/// "pyrido", "pyrido[1″,2″:1′,2′]" before "imidazo[4′,5′:5,6]"; P-25.3.4.1.2). Gives the key to
/// compare numberings by, the names alone and the text.
fn kids_text(c: &Cata, host: &Branch, map: &[usize], adj: &[Vec<usize>], depth: usize) -> Option<(Vec<u32>, String, String)> {
    let primes = |n: usize| "\u{2032}".repeat(n);
    // The last field: a component that cites no locants of its own, and its host's.
    // (names, key, text, the host's locants alone where it cites none of its own, its own
    // locants and the host's where nothing is fused onto it in its turn).
    #[allow(clippy::type_complexity)]
    let mut items: Vec<(String, Vec<u32>, String, Option<String>, Option<(Vec<String>, String)>)> = Vec::new();
    for kid in &host.kids {
        let mut bonds: Vec<(usize, usize)> = kid.rings.iter().flat_map(|&k| host.rings.iter().filter_map(move |&j| ring_bond(c, k, j))).collect();
        bonds.sort();
        bonds.dedup();
        let label = |a: usize| map.iter().position(|&x| x == a).map(|i| host.part.labels[i].clone());
        let key_of = |l: &str| crate::hetero::locant_key(l);
        // The shared bonds as one path over the host: one bond where the fusion is ortho, two
        // or three where it is peri as well ("indeno[7′,1′:5,6,7]cycloocta", P-25.3.4.2.4).
        let mut path: Vec<usize> = match bonds[..] {
            [(p, q)] => vec![p, q],
            _ => {
                let ends: Vec<usize> = bonds.iter().flat_map(|b| [b.0, b.1]).filter(|&a| bonds.iter().filter(|b| b.0 == a || b.1 == a).count() == 1).collect();
                let [e0, _] = ends[..] else { return None };
                let mut v = vec![e0];
                while v.len() <= bonds.len() {
                    let last = *v.last()?;
                    let next = bonds.iter().find_map(|&(x, y)| if x == last && !v.contains(&y) { Some(y) } else if y == last && !v.contains(&x) { Some(x) } else { None });
                    let Some(next) = next else { break };
                    v.push(next);
                }
                if v.len() != bonds.len() + 1 {
                    return None;
                }
                v
            }
        };
        let host_group = group_atoms(c, &host.rings);
        let inner_host = |a: usize| adj[a].iter().filter(|x| host_group.contains(x)).count() > 2;
        let ortho = path.len() == 2;
        if ortho {
            let (lp, lq) = (label(path[0])?, label(path[1])?);
            if !lp.bytes().chain(lq.bytes()).all(|b| b.is_ascii_digit()) {
                return None;
            }
            if key_of(&lp) > key_of(&lq) {
                path.reverse();
            }
        } else {
            // In the direction of the host's numbering: "[6′,5′,4′:10,5,6]anthra".
            let idx: Vec<usize> = path.iter().map(|a| map.iter().position(|x| x == a)).collect::<Option<_>>()?;
            // (Where the numbering starts inside the path neither way is that direction: from
            // the lower locant, the 1 of "cyclobuta[1,7]indeno".)
            let (up, half) = (2 * idx.windows(2).filter(|w| w[1] > w[0]).count(), idx.len() - 1);
            if up < half || (up == half && idx[0] > idx[half]) {
                path.reverse();
            }
        }
        // The host's locants for the path: its fusion carbons inside the path are left out.
        let last = path.len() - 1;
        let host_locs: Vec<String> = path.iter().enumerate().filter(|&(i, &a)| ortho || i == 0 || i == last || !inner_host(a)).map(|(_, &a)| label(a)).collect::<Option<_>>()?;
        let (a, b) = (path[0], path[last]);
        let (la, lb) = (host_locs[0].clone(), host_locs[host_locs.len() - 1].clone());
        let host_text = |rev: bool| -> String {
            let mut v: Vec<String> = host_locs.iter().map(|l| format!("{}{}", l, primes(depth - 1))).collect();
            if rev {
                v.reverse();
            }
            v.join(",")
        };
        let group = group_atoms(c, &kid.rings);
        let mut best: Option<(Vec<u32>, String, String, bool, Vec<String>, String)> = None;
        for m in &kid.part.maps {
            let Some(mut seq) = locants_by(&kid.part, m, &path, &group, adj) else { continue };
            if !ortho && seq.is_empty() && !kid.kids.is_empty() {
                continue;
            }
            if seq.is_empty() && !kid.kids.is_empty() {
                let Some(raw) = raw_locants(&kid.part, m, &[a, b]) else { continue };
                let mut low = raw.clone();
                low.sort();
                if low != ["1", "2"] {
                    continue;
                }
                seq = raw;
            }
            let Some((dk, dn, dt)) = kids_text(c, kid, m, adj, depth + 1) else { continue };
            let keys: Vec<u32> = seq.iter().map(|x| key_of(x)).collect();
            let mut key = keys.clone();
            key.sort();
            key.extend(keys);
            key.extend(dk);
            let own = if seq.is_empty() { String::new() } else { format!("{}:", seq.iter().map(|x| format!("{}{}", x, primes(depth))).collect::<Vec<_>>().join(",")) };
            // A peri-fused carbocycle that cites no locants of its own: the host's, the lower
            // first ("cyclobuta[1,7]indeno").
            let rev = !ortho && seq.is_empty() && key_of(&la) > key_of(&lb);
            let text = format!("{}{}[{}{}]", dt, kid.text, own, host_text(rev));
            if best.as_ref().is_none_or(|x| key < x.0) {
                best = Some((key, format!("{}{}", dn, kid.text), text, seq.is_empty() && dt.is_empty(), if dt.is_empty() { seq.clone() } else { Vec::new() }, host_text(rev)));
            }
        }
        let (key, names, text, plain, own, hosts) = best?;
        let mut k = vec![key_of(&la), key_of(&lb)];
        if !ortho && own.is_empty() {
            k.sort();
        }
        k.extend(key);
        items.push((names, k, text, plain.then(|| hosts.clone()), (!own.is_empty()).then_some((own, hosts))));
    }
    items.sort_by(|x, y| citation_key(&x.0).cmp(&citation_key(&y.0)).then(x.1.cmp(&y.1)));
    // Two of one name on one host are written together: "dibenzo[4,5:6,7]cycloocta". Where
    // they cite locants of their own ("dithieno[2′,3′:3,4;2″,3″:6,7]") that is not done yet.
    let mut text = String::new();
    // The names alone, for the alphabetical order of the whole prefix: a multiplying prefix
    // counts there when it is part of a prefix made of several ("dicyclopentaoxepino" is cited
    // after "cyclopropa", P-25.3.4.2.3.2).
    let mut names = String::new();
    let mut k = 0;
    while k < items.len() {
        let same = items[k + 1..].iter().take_while(|i| i.0 == items[k].0).count() + 1;
        if same == 1 {
            text.push_str(&items[k].2);
            names.push_str(&items[k].0);
        } else {
            let at: Option<Vec<String>> = items[k..k + same].iter().map(|i| i.3.clone()).collect();
            let own: Option<Vec<(Vec<String>, String)>> = items[k..k + same].iter().map(|i| i.4.clone()).collect();
            let mult = ["di", "tri"].get(same - 2)?;
            if let Some(at) = at {
                text.push_str(&format!("{}{}[{}]", mult, items[k].0, at.join(":")));
            } else if let Some(own) = own {
                // With locants of their own, primed once more for each: "dithieno[2′,3′:3,4;
                // 2′′,3′′:6,7]cyclohepta[1,2-d]imidazole" (P-25.3.4.1.3).
                let each: Vec<String> = own.iter().enumerate().map(|(i, (o, h))| format!("{}:{}", o.iter().map(|x| format!("{}{}", x, primes(depth + i))).collect::<Vec<_>>().join(","), h)).collect();
                text.push_str(&format!("{}{}[{}]", mult, items[k].0, each.join(";")));
            } else {
                return None;
            }
            names.push_str(&format!("{}{}", mult, items[k].0));
        }
        k += same;
    }
    Some((items.iter().flat_map(|i| i.1.clone()).collect(), names, text))
}

/// What fusion prefixes are put in order by: their letters first, so that "indolo" comes before
/// "[1,2,3]triazolo" and an indacene goes under "i"; the numbers of the heteroatoms and the
/// italic letters only between prefixes with the same letters (P-25.3.4.2.3).
fn citation_key(names: &str) -> (String, String) {
    let roman = names.replace("as-indacen", "indacen").replace("s-indacen", "indacen");
    (roman.chars().filter(char::is_ascii_alphabetic).collect(), names.to_string())
}

fn letter_char(l: usize) -> char {
    (b'a' + l as u8) as char
}

/// A drawn catafused system of four rings and more under its fusion name (P-25.3), numbered by
/// the rules. The name is checked by reading it back, so a system this module cannot name the
/// book's way keeps the von Baeyer name it had.
pub fn name_system(atoms: &[usize], el: &dyn Fn(usize) -> u8, nbs: &dyn Fn(usize) -> Vec<usize>) -> Option<(&'static Template, Vec<Vec<usize>>)> {
    // A bridged system asks about the same fused system once for every way of taking its bridges
    // off, and each answer costs a reading back; the answer depends on the system alone, so it
    // is kept. Not while a name is being read back: the answer then is no answer.
    if VERIFYING.with(|v| v.get()) {
        return None;
    }
    type Kept = Option<(&'static Template, Vec<Vec<usize>>)>;
    thread_local! {
        static MEMO: std::cell::RefCell<std::collections::HashMap<(Vec<u8>, Vec<Vec<usize>>), Kept>> = std::cell::RefCell::new(std::collections::HashMap::new());
    }
    let pos = |a: usize| atoms.iter().position(|&x| x == a);
    let key = (atoms.iter().map(|&a| el(a)).collect::<Vec<u8>>(), atoms.iter().map(|&a| nbs(a).into_iter().filter_map(pos).collect::<Vec<usize>>()).collect::<Vec<_>>());
    let on_atoms = |k: &Kept| k.as_ref().map(|(t, maps)| (*t, maps.iter().map(|m| m.iter().map(|&p| atoms[p]).collect()).collect()));
    if let Some(hit) = MEMO.with(|m| m.borrow().get(&key).map(on_atoms)) {
        return hit;
    }
    let r = name_system_inner(atoms, el, nbs);
    let kept: Kept = r.as_ref().and_then(|(t, maps)| Some((*t, maps.iter().map(|m| m.iter().map(|&a| pos(a)).collect::<Option<Vec<usize>>>()).collect::<Option<Vec<_>>>()?)));
    if kept.is_some() == r.is_some() {
        MEMO.with(|m| {
            let mut m = m.borrow_mut();
            if m.len() > 512 {
                m.clear();
            }
            m.insert(key, kept);
        });
    }
    r
}
fn name_system_inner(atoms: &[usize], el: &dyn Fn(usize) -> u8, nbs: &dyn Fn(usize) -> Vec<usize>) -> Option<(&'static Template, Vec<Vec<usize>>)> {
    let els: Vec<u8> = atoms.iter().map(|&a| el(a)).collect();
    if els.iter().any(|&e| !crate::fused::allowed(e)) {
        return None;
    }
    let pos = |a: usize| atoms.iter().position(|&x| x == a);
    let adj: Vec<Vec<usize>> = atoms.iter().map(|&a| nbs(a).into_iter().filter_map(pos).collect()).collect();
    let c = decompose(&adj)?;
    // Four rings and more, and the peri-fused systems of three, which have no module of their
    // own: an atom of theirs belongs to three rings.
    let peri = (0..els.len()).any(|a| c.rings.iter().filter(|r| r.contains(&a)).count() >= 3);
    if !((4..=9).contains(&c.rings.len()) || (c.rings.len() == 3 && peri)) {
        return None;
    }
    // A system of six-membered carbocycles mostly has a name the book retains, and those are
    // matched as templates before this module is asked — the rule-built acenes and aphenes among
    // them (P-25.1.2). The rest take a fusion name on one of those: "benzo[a]tetracene".

    let names = fusion_name(&els, &adj, &c);
    if names.is_empty() {
        // P-25.5.1: a system with a component ortho- and peri-fused to two others has no fusion
        // name where its heteroatoms stand; the hydrocarbon may, and then takes "a" prefixes.
        if !c.interior.is_empty() && els.iter().any(|&e| e != C) {
            return replacement_named(atoms, &els, nbs);
        }
        return None;
    }
    let all = numberings(&els, &c, &adj);
    let low = all.first()?.1.clone();
    let allowed_n: Vec<&Numbering> = all.iter().filter(|x| x.1 == low).map(|x| &x.0).collect();
    // The elements and the bonds by places of a numbering. Numberings that tie may still place
    // an interior atom otherwise: the one the name states is the one that counts, and which of
    // them comes first follows the drawing.
    let laid = |order: &[usize]| -> Option<(Vec<u8>, Vec<(usize, usize)>)> {
        let at = |p: usize| order.iter().position(|&x| x == p);
        let mut bonds = Vec::new();
        for (i, &p) in order.iter().enumerate() {
            for &q in &adj[p] {
                let j = at(q)?;
                if i < j {
                    bonds.push((i, j));
                }
            }
        }
        bonds.sort();
        Some((order.iter().map(|&p| els[p]).collect(), bonds))
    };
    #[allow(clippy::type_complexity)]
    let mut kinds: Vec<((Vec<u8>, Vec<(usize, usize)>), &Vec<String>)> = Vec::new();
    for (order, labels) in &allowed_n {
        let k = (laid(order)?, labels);
        if !kinds.contains(&k) {
            kinds.push(k);
        }
    }
    // Reading a name calls the namer again, to see whether a system built from it is named the
    // way the name says, so a name being checked here must not set that off afresh.
    if VERIFYING.with(|v| v.get()) {
        return None;
    }
    // The name must read back as this very system, through the reader as it will meet it — a
    // name whose components the reader cannot even find is no use, so the system keeps the von
    // Baeyer name it had.
    // The candidates come most senior base first; the first that reads back is the name.
    let same = |back: &Template, k: &((Vec<u8>, Vec<(usize, usize)>), &Vec<String>)| {
        let ((t_els, ours), labels) = k;
        if back.atoms.len() != t_els.len() {
            return false;
        }
        // Atom for atom by locant: the interior atoms come last in either list, in an order of
        // their own.
        let mut at: Vec<usize> = Vec::new();
        for a in back.atoms.iter() {
            let Some(k) = labels.iter().position(|l| l == a.1) else { return false };
            if t_els[k] != a.0 || at.contains(&k) {
                return false;
            }
            at.push(k);
        }
        let mut bb: Vec<(usize, usize)> = back.bonds.iter().map(|&(a, b)| (at[a as usize].min(at[b as usize]), at[a as usize].max(at[b as usize]))).collect();
        bb.sort();
        bb == *ours
    };
    let reads = |name: &String| {
        let text = crate::fused::normalized(name);
        VERIFYING.with(|v| v.set(true));
        let reading = crate::fused::read(&text).into_iter().find(|r| r.start == 0 && r.end == text.len() && r.full).map(|r| r.template);
        VERIFYING.with(|v| v.set(false));
        let back = reading?;
        kinds.iter().find(|k| same(back, k))
    };
    // A carbocycle of this size may hold a retained system larger than the bases tried here
    // ("benzo[c]chrysene"), so only its first candidate counts.
    let tries = if els.iter().all(|&e| e == 6) { 1 } else { 4 };
    let (name, kind) = names.into_iter().take(tries).find_map(|n| reads(&n).map(|k| (n, k)))?;
    let ((t_els, bonds), labels) = kind;
    let tpl = crate::spirofused::keep(name, t_els, labels, bonds, Vec::new(), Vec::new())?;
    let maps = allowed_n.iter().filter(|(o, l)| l == *labels && laid(o).is_some_and(|x| x == kind.0)).map(|(o, _)| o.iter().map(|&p| atoms[p]).collect()).collect();
    Some((tpl, maps))
}

/// A heterocycle named on the fusion name of its hydrocarbon, the heteroatoms as replacement
/// prefixes with the lowest locants the hydrocarbon's numbering allows:
/// "1,7-dioxacyclopenta[cd]indene", "1,2,3,4,5,6-hexaazacyclopenta[cd]pentalene" (P-25.5.1.1).
fn replacement_named(atoms: &[usize], els: &[u8], nbs: &dyn Fn(usize) -> Vec<usize>) -> Option<(&'static Template, Vec<Vec<usize>>)> {
    let (h, maps) = name_system_inner(atoms, &|_| C, nbs)?;
    let el_at = |a: usize| atoms.iter().position(|&x| x == a).map(|i| els[i]);
    let key = |m: &Vec<usize>| -> Option<Vec<Vec<u32>>> {
        let locs = |f: &dyn Fn(u8) -> bool| -> Option<Vec<u32>> {
            let mut v = Vec::new();
            for (k, &a) in m.iter().enumerate() {
                if f(el_at(a)?) {
                    v.push(crate::hetero::locant_key(h.atoms[k].1));
                }
            }
            v.sort();
            Some(v)
        };
        let mut key = vec![locs(&|e| e != C)?];
        for hw in HETERO {
            key.push(locs(&|e| e == hw.0)?);
        }
        Some(key)
    };
    let low = maps.iter().filter_map(key).min()?;
    let maps: Vec<Vec<usize>> = maps.into_iter().filter(|m| key(m).as_ref() == Some(&low)).collect();
    let t_els: Vec<u8> = maps.first()?.iter().map(|&a| el_at(a)).collect::<Option<_>>()?;
    let name = replacement_text(&t_els, &h.atoms.iter().map(|a| a.1.to_string()).collect::<Vec<_>>(), h.name)?;
    let labels: Vec<String> = h.atoms.iter().map(|a| a.1.to_string()).collect();
    let bonds: Vec<(usize, usize)> = h.bonds.iter().map(|&(a, b)| (a as usize, b as usize)).collect();
    let tpl = crate::spirofused::keep(name, &t_els, &labels, &bonds, Vec::new(), Vec::new())?;
    REPLACED.lock().unwrap_or_else(|e| e.into_inner()).get_or_insert_with(std::collections::HashSet::new).insert(tpl.name);
    Some((tpl, maps))
}

/// The names made by `replacement_named`: fused systems that have no fusion name where their
/// heteroatoms stand.
static REPLACED: std::sync::Mutex<Option<std::collections::HashSet<&'static str>>> = std::sync::Mutex::new(None);

/// Whether this is the name of a fused system that can only be named by replacement (P-25.5.1.1).
pub(crate) fn was_replaced(name: &str) -> bool {
    REPLACED.lock().unwrap_or_else(|e| e.into_inner()).as_ref().is_some_and(|s| s.contains(name))
}

/// "1,7-dioxa" and the like in front of a hydrocarbon's name, in the order of the prefixes.
pub(crate) fn replacement_text(els: &[u8], labels: &[String], hydrocarbon: &str) -> Option<String> {
    let mut prefix: Vec<String> = Vec::new();
    for (el, word) in HETERO {
        let mut at: Vec<&String> = (0..els.len()).filter(|&k| els[k] == el).map(|k| &labels[k]).collect();
        if at.is_empty() {
            continue;
        }
        at.sort_by_key(|l| crate::hetero::locant_key(l));
        let mult = ["", "", "di", "tri", "tetra", "penta", "hexa", "hepta", "octa", "nona", "deca"].get(at.len())?;
        prefix.push(format!("{}-{}{}", at.iter().map(|l| l.as_str()).collect::<Vec<_>>().join(","), mult, word));
    }
    if prefix.is_empty() || els.iter().any(|&e| e != C && !HETERO.iter().any(|h| h.0 == e)) {
        return None;
    }
    let sep = if hydrocarbon.starts_with(|ch: char| ch.is_ascii_digit()) { "-" } else { "" };
    Some(format!("{}{}{}", prefix.join("-"), sep, hydrocarbon))
}

/// The drawing the orientation rules ask for (P-25.3.2.3), for a system whose rings are all
/// six-membered: where the numbering may start, and which way round.
///
/// The rules are about a drawing, so one is made. The rings are laid on the hexagonal lattice,
/// then every orientation of that lattice is tried and scored as P-25.3.2.3.3 says: as many rings
/// as possible in a horizontal row, then as many as possible above and to the right of it, then
/// as few as possible at the lower left. The numbering then begins at the atom most counter-
/// clockwise in the uppermost, farthest right ring and goes clockwise (P-25.3.3.1.1).
///
/// `None` where no such drawing can be made — a system with a ring of another size, or one the
/// lattice cannot hold — and the caller falls back on its own reckoning.
pub(crate) fn hex_layout(c: &Cata, adj: &[Vec<usize>]) -> Option<(Vec<(f64, f64)>, Vec<(f64, f64)>)> {
    if c.rings.iter().any(|r| r.len() != 6) {
        return None;
    }
    let n = adj.len();
    // Lay the rings out, one unit hexagon each, starting from ring 0 and crossing shared bonds:
    // two rings that share a bond have centres mirrored in it.
    let mut pos: Vec<Option<(f64, f64)>> = vec![None; n];
    let mut centre: Vec<Option<(f64, f64)>> = vec![None; c.rings.len()];
    // The ring's atoms sit at 60° steps about its centre; the ones already placed say where the
    // others go, and which way round the ring's own order runs.
    let place = |pos: &mut Vec<Option<(f64, f64)>>, ring: &[usize], ctr: (f64, f64)| -> bool {
        let step = std::f64::consts::FRAC_PI_3;
        let ang = |p: (f64, f64)| (p.1 - ctr.1).atan2(p.0 - ctr.0);
        let Some(i) = (0..6).find(|&k| pos[ring[k]].is_some()) else { return false };
        let Some(j) = (0..6).find(|&k| k != i && pos[ring[k]].is_some()) else { return false };
        let gap = ((j + 6 - i) % 6) as f64;
        let (ai, aj) = (ang(pos[ring[i]].unwrap()), ang(pos[ring[j]].unwrap()));
        let fits = |s: f64| {
            let d = (aj - ai - s * step * gap).rem_euclid(2.0 * std::f64::consts::PI);
            d < 0.01 || d > 2.0 * std::f64::consts::PI - 0.01
        };
        let s = if fits(1.0) {
            1.0
        } else if fits(-1.0) {
            -1.0
        } else {
            return false;
        };
        for t in 0..6 {
            let k = ring[(i + t) % 6];
            let a = ai + s * step * t as f64;
            let p = (ctr.0 + a.cos(), ctr.1 + a.sin());
            match pos[k] {
                Some(q) if (q.0 - p.0).abs() > 0.02 || (q.1 - p.1).abs() > 0.02 => return false,
                Some(_) => {}
                None => pos[k] = Some(p),
            }
        }
        true
    };
    for k in 0..6 {
        let t = std::f64::consts::FRAC_PI_6 + k as f64 * std::f64::consts::FRAC_PI_3;
        pos[c.rings[0][k]] = Some((t.cos(), t.sin()));
    }
    centre[0] = Some((0.0, 0.0));
    for _ in 0..c.rings.len() {
        for ri in 0..c.rings.len() {
            if centre[ri].is_some() {
                continue;
            }
            // A placed ring sharing a bond with this one: its centre, mirrored in that bond.
            let shared = c.chords.iter().find(|(a, b)| {
                c.rings[ri].contains(a) && c.rings[ri].contains(b) && (0..c.rings.len()).any(|k| centre[k].is_some() && c.rings[k].contains(a) && c.rings[k].contains(b) && k != ri)
            });
            let Some(&(a, b)) = shared else { continue };
            let from = (0..c.rings.len()).find(|&k| centre[k].is_some() && k != ri && c.rings[k].contains(&a) && c.rings[k].contains(&b))?;
            let (pa, pb) = (pos[a]?, pos[b]?);
            let mid = ((pa.0 + pb.0) / 2.0, (pa.1 + pb.1) / 2.0);
            let old = centre[from]?;
            let ctr = (2.0 * mid.0 - old.0, 2.0 * mid.1 - old.1);
            centre[ri] = Some(ctr);
            if !place(&mut pos, &c.rings[ri], ctr) {
                return None;
            }
        }
    }
    if centre.iter().any(|x| x.is_none()) || pos.iter().any(|x| x.is_none()) {
        return None;
    }
    let pos: Vec<(f64, f64)> = pos.into_iter().map(|p| p.unwrap()).collect();
    let centre: Vec<(f64, f64)> = centre.into_iter().map(|p| p.unwrap()).collect();
    // The drawing has to hold together: every bond one unit long, no two atoms in one place.
    for a in 0..n {
        for &b in &adj[a] {
            if (((pos[a].0 - pos[b].0).powi(2) + (pos[a].1 - pos[b].1).powi(2)).sqrt() - 1.0).abs() > 0.02 {
                return None;
            }
        }
        for b in 0..a {
            if (pos[a].0 - pos[b].0).abs() < 0.1 && (pos[a].1 - pos[b].1).abs() < 0.1 {
                return None;
            }
        }
    }
    Some((pos, centre))
}

/// of the lattice: six turns, each as drawn and mirrored, scored as P-25.3.2.3.3 says.
pub(crate) fn hex_starts(c: &Cata, adj: &[Vec<usize>]) -> Option<Vec<(usize, bool)>> {
    let (pos, centre) = hex_layout(c, adj)?;
    let mut best: Option<((i64, i64, i64, i64), Vec<(usize, bool)>)> = None;
    for turn in 0..6 {
        for flip in [false, true] {
            let th = turn as f64 * std::f64::consts::FRAC_PI_3;
            let xf = |p: (f64, f64)| {
                let (x, y) = (p.0 * th.cos() - p.1 * th.sin(), p.0 * th.sin() + p.1 * th.cos());
                if flip {
                    (-x, y)
                } else {
                    (x, y)
                }
            };
            let ctr: Vec<(f64, f64)> = centre.iter().map(|&p| xf(p)).collect();
            let at: Vec<(f64, f64)> = pos.iter().map(|&p| xf(p)).collect();
            // P-25.3.2.3.3: the horizontal row holding the most rings, then the quadrants about
            // its centre. A ring an axis divides counts as halves, one on both axes as quarters.
            // The rows: rings side by side at one height, each ortho-fused to the next. Rings at
            // that height that are not fused on to the row do not belong to it.
            let step = 3f64.sqrt();
            let mut rows: Vec<(f64, Vec<usize>)> = Vec::new();
            {
                let mut order: Vec<usize> = (0..ctr.len()).collect();
                // (To a hundredth: rings at one height differ in the last places of the arithmetic.)
                order.sort_by_key(|&k| ((ctr[k].1 * 100.0).round() as i64, (ctr[k].0 * 100.0).round() as i64));
                for k in order {
                    match rows.last_mut() {
                        Some((y, run)) if (*y - ctr[k].1).abs() < 0.1 && run.last().is_some_and(|&l| (ctr[k].0 - ctr[l].0 - step).abs() < 0.1) => run.push(k),
                        _ => rows.push((ctr[k].1, vec![k])),
                    }
                }
            }
            let most = rows.iter().map(|r| r.1.len()).max().unwrap_or(0);
            // Several rows may hold as many rings as each other. The book does not say which of
            // them carries the axes, so each is tried and the criteria below choose
            // ("12,19:13,18-di(metheno)dinaphtho[2,3-a:2′,3′-o]pentaphene", P-25.5.3, is numbered
            // from the drawing with the lower of its two rows on the axis).
            for (row_y, run) in rows.iter().filter(|r| r.1.len() == most) {
                let row_y = *row_y;
            {
                let mid_x = run.iter().map(|&k| ctr[k].0).sum::<f64>() / run.len() as f64;
                // How much of each ring lies on each side of the two axes.
                let part = |v: f64, axis: f64| {
                    if v > axis + 0.1 {
                        1.0
                    } else if v < axis - 0.1 {
                        0.0
                    } else {
                        0.5
                    }
                };
                let quad = |right: bool, up: bool| -> f64 {
                    ctr.iter()
                        .map(|p| {
                            let x = part(p.0, mid_x);
                            let y = part(p.1, row_y);
                            (if right { x } else { 1.0 - x }) * (if up { y } else { 1.0 - y })
                        })
                        .sum()
                };
                let above: f64 = ctr.iter().map(|p| part(p.1, row_y)).sum();
                let key = (
                    -(most as i64),
                    -(quad(true, true) * 100.0) as i64,
                    (quad(false, false) * 100.0) as i64,
                    -(above * 100.0) as i64,
                );
                if best.as_ref().is_some_and(|b| b.0 < key) {
                    continue;
                }
                // The uppermost ring, the one furthest right where several are as high
                // (P-25.3.3.1.1).
                // Compared to a hundredth: two rings as high as each other differ in the last
                // places of the arithmetic, and that must not pick between them.
                let place = |k: usize| ((ctr[k].1 * 100.0).round() as i64, (ctr[k].0 * 100.0).round() as i64);
                let top = (0..ctr.len()).fold(0, |b, k| if place(k) > place(b) { k } else { b });
                // In that ring, the atom most counter-clockwise that is not a fusion atom: going
            // counter-clockwise from the top of the ring, the last one before a fusion atom.
            let ang = |a: usize| (at[a].1 - ctr[top].1).atan2(at[a].0 - ctr[top].0).to_degrees();
            let r = &c.rings[top];
            let back = |k: usize| {
                // The ring neighbour of r[k] that lies counter-clockwise of it.
                let (p, q) = (r[(k + 1) % r.len()], r[(k + r.len() - 1) % r.len()]);
                let turn = |b: usize| (ang(b) - ang(r[k])).rem_euclid(360.0);
                if turn(p) < turn(q) {
                    p
                } else {
                    q
                }
            };
            let start = (0..r.len())
                .filter(|&k| !c.is_fusion(r[k]) && c.is_fusion(back(k)))
                .max_by(|&x, &y| {
                    let up = |k: usize| {
                        let a = ang(r[k]);
                        // Prefer the upper half, and within it the one furthest round.
                        (a > 0.0, a)
                    };
                    up(x).partial_cmp(&up(y)).unwrap_or(std::cmp::Ordering::Equal)
                })
                .map(|k| r[k]);
            let Some(start) = start else { continue };
            // Which way round the periphery is clockwise in this drawing: the signed area.
            let area: f64 = (0..c.cyc.len())
                .map(|k| {
                    let (p, q) = (at[c.cyc[k]], at[c.cyc[(k + 1) % c.cyc.len()]]);
                    p.0 * q.1 - q.0 * p.1
                })
                .sum();
            let forward = area < 0.0;
            if best.as_ref().is_some_and(|b| b.0 == key) {
                let b = best.as_mut().unwrap();
                if !b.1.contains(&(start, forward)) {
                    b.1.push((start, forward));
                }
            } else {
                best = Some((key, vec![(start, forward)]));
            }
            }
            }
        }
    }
    best.map(|b| b.1)
}

/// The eight ways a ring bond may face in the drawings of P-25.3.2.3.1: east, north-east, north,
/// north-west, west, south-west, south, south-east. A ring across a bond that faces one way has
/// that bond facing the opposite way, four places on.
const FACE_ANGLE: [i32; 8] = [0, 60, 90, 120, 180, 240, 270, 300];
/// Where the ring across such a bond sits; a ring in the same row is two units along.
const FACE_STEP: [(i32, i32); 8] = [(2, 0), (1, 1), (0, 1), (-1, 1), (-2, 0), (-1, -1), (0, -1), (1, -1)];

/// The permitted shapes of a ring of each size, each as the way its bonds face, in order going
/// counter-clockwise; with `distorted`, a five-membered ring may also be a hexagon less one side
/// and a four-membered ring a hexagon less two.
fn ring_shapes(size: usize, distorted: bool) -> Vec<Vec<usize>> {
    match size {
        3 => vec![vec![4, 7, 1], vec![0, 3, 5]],
        4 => {
            let mut v = vec![vec![0, 2, 4, 6]];
            // A four-membered ring fused to two rings that are fused to each other sits in the
            // notch between them, where a square does not fit: it is drawn as a hexagon less
            // two sides ("cyclobuta[1,7]indeno[5,6-b]anthracene").
            if distorted {
                let hex = [0, 1, 3, 4, 5, 7];
                for i in 0..6 {
                    for j in i + 1..6 {
                        v.push((0..6).filter(|&k| k != i && k != j).map(|k| hex[k]).collect());
                    }
                }
            }
            v
        }
        5 => {
            let mut v = vec![vec![0, 1, 3, 4, 6], vec![0, 2, 4, 5, 7]];
            if distorted {
                let hex = [0, 1, 3, 4, 5, 7];
                for skip in 0..6 {
                    v.push((0..6).filter(|&k| k != skip).map(|k| hex[k]).collect());
                }
            }
            v
        }
        6 => vec![vec![0, 1, 3, 4, 5, 7]],
        7 => vec![vec![0, 1, 2, 3, 4, 5, 7], vec![0, 1, 3, 4, 5, 6, 7]],
        8 => vec![vec![0, 1, 2, 3, 4, 5, 6, 7]],
        _ => Vec::new(),
    }
}

/// Where the numbering of a fused system may start, and which way round, for a system with a
/// ring that is not six-membered (P-25.3.2.3.3 and P-25.3.3.1.1).
///
/// Every ring is given one of its permitted shapes so that rings sharing a bond face each other
/// across it. Each such drawing, as it stands and mirrored, is scored: the most rings in a
/// horizontal row, then the most in the upper right quadrant, the fewest in the lower left, the
/// most above the row. The numbering begins in the uppermost ring, the one furthest right, at
/// its non-fusion atom most counter-clockwise, and goes clockwise.
///
/// `None` where the permitted shapes give no drawing; the caller then reckons without one.
pub(crate) fn shape_starts(c: &Cata) -> Option<Vec<(usize, bool)>> {
    let nr = c.rings.len();
    if nr > 12 || c.rings.iter().all(|r| r.len() == 6) {
        return None;
    }
    // Every ring's atoms in the same sense, so that "counter-clockwise" means one thing: two
    // rings sharing a bond run through it in opposite directions.
    let mut rings: Vec<Vec<usize>> = c.rings.clone();
    let shared = |x: &[usize], y: &[usize]| -> Option<(usize, usize)> {
        (0..x.len()).find_map(|k| {
            let (a, b) = (x[k], x[(k + 1) % x.len()]);
            (0..y.len()).find(|&j| (y[j] == a && y[(j + 1) % y.len()] == b) || (y[j] == b && y[(j + 1) % y.len()] == a)).map(|j| (k, j))
        })
    };
    let mut done = vec![false; nr];
    done[0] = true;
    let mut order = vec![0usize];
    let mut head = 0;
    while head < order.len() {
        let a = order[head];
        head += 1;
        for b in 0..nr {
            if done[b] {
                continue;
            }
            let Some((k, j)) = shared(&rings[a], &rings[b]) else { continue };
            let (p, lb) = (rings[a][k], rings[b].len());
            // Ring a goes p → q through the bond, so ring b must go q → p.
            if rings[b][j] == p {
                rings[b].reverse();
                let _ = lb;
            }
            done[b] = true;
            order.push(b);
        }
    }
    if order.len() != nr {
        return None;
    }
    // The rings that meet at each bond of each ring.
    let across: Vec<Vec<Option<usize>>> = (0..nr)
        .map(|a| {
            (0..rings[a].len())
                .map(|k| {
                    let (p, q) = (rings[a][k], rings[a][(k + 1) % rings[a].len()]);
                    (0..nr).find(|&b| b != a && (0..rings[b].len()).any(|j| rings[b][j] == q && rings[b][(j + 1) % rings[b].len()] == p))
                })
                .collect()
        })
        .collect();
    // A bond shared the wrong way round means the rings could not all be turned alike.
    for a in 0..nr {
        for k in 0..rings[a].len() {
            let (p, q) = (rings[a][k], rings[a][(k + 1) % rings[a].len()]);
            let fused = c.chords.iter().any(|ch| (ch.0 == p && ch.1 == q) || (ch.0 == q && ch.1 == p));
            if fused != across[a][k].is_some() {
                return None;
            }
        }
    }
    let bond_at = |a: usize, b: usize| -> Option<usize> { (0..rings[a].len()).find(|&k| across[a][k] == Some(b)) };
    for distorted in [false, true] {
        // Every drawing: for each ring, how its bonds face, and where it sits.
        let mut found: Vec<(Vec<Vec<usize>>, Vec<(i32, i32)>)> = Vec::new();
        let mut face: Vec<Vec<usize>> = vec![Vec::new(); nr];
        let mut pos: Vec<(i32, i32)> = vec![(0, 0); nr];
        fn go(
            at: usize,
            order: &[usize],
            rings: &[Vec<usize>],
            across: &[Vec<Option<usize>>],
            distorted: bool,
            face: &mut Vec<Vec<usize>>,
            pos: &mut Vec<(i32, i32)>,
            found: &mut Vec<(Vec<Vec<usize>>, Vec<(i32, i32)>)>,
        ) {
            if found.len() >= 4000 {
                return;
            }
            if at == order.len() {
                found.push((face.clone(), pos.clone()));
                return;
            }
            let b = order[at];
            let len = rings[b].len();
            for shape in ring_shapes(len, distorted) {
                'turn: for off in 0..len {
                    let f: Vec<usize> = (0..len).map(|k| shape[(k + off) % len]).collect();
                    let mut place: Option<(i32, i32)> = if at == 0 { Some((0, 0)) } else { None };
                    for k in 0..len {
                        let Some(a) = across[b][k] else { continue };
                        if face[a].is_empty() {
                            continue;
                        }
                        let Some(ka) = (0..rings[a].len()).find(|&j| across[a][j] == Some(b)) else { continue 'turn };
                        if face[a][ka] != (f[k] + 4) % 8 {
                            continue 'turn;
                        }
                        let st = FACE_STEP[face[a][ka]];
                        let p = (pos[a].0 + st.0, pos[a].1 + st.1);
                        if place.is_some_and(|q| q != p) {
                            continue 'turn;
                        }
                        place = Some(p);
                    }
                    let Some(p) = place else { continue };
                    if order[..at].iter().any(|&a| pos[a] == p) {
                        continue;
                    }
                    face[b] = f;
                    pos[b] = p;
                    go(at + 1, order, rings, across, distorted, face, pos, found);
                    face[b] = Vec::new();
                }
            }
        }
        go(0, &order, &rings, &across, distorted, &mut face, &mut pos, &mut found);
        if found.is_empty() {
            continue;
        }
        let mut best: Option<((i32, i32, i32, i32), Vec<(usize, bool)>)> = None;
        for (face, pos) in &found {
            // The rows: rings joined east to west through vertical bonds.
            let east = |a: usize| -> Option<usize> { (0..face[a].len()).find(|&k| face[a][k] == 0).and_then(|k| across[a][k]) };
            let west = |a: usize| -> Option<usize> { (0..face[a].len()).find(|&k| face[a][k] == 4).and_then(|k| across[a][k]) };
            let mut rows: Vec<Vec<usize>> = Vec::new();
            for a in 0..nr {
                if west(a).is_some() {
                    continue;
                }
                let mut row = vec![a];
                while let Some(n) = east(*row.last().unwrap()) {
                    if row.contains(&n) {
                        break;
                    }
                    row.push(n);
                }
                rows.push(row);
            }
            let most = rows.iter().map(|r| r.len()).max().unwrap_or(0);
            for row in rows.iter().filter(|r| r.len() == most) {
                // Twice the coordinates, so that the middle of a row is a whole number.
                let cx: i32 = row.iter().map(|&a| pos[a].0).sum::<i32>() * 2 / most as i32;
                let cy: i32 = pos[row[0]].1 * 2;
                for (fx, fy) in [(1, 1), (-1, 1), (1, -1), (-1, -1)] {
                    let at: Vec<(i32, i32)> = pos.iter().map(|p| ((p.0 * 2 - cx) * fx, (p.1 * 2 - cy) * fy)).collect();
                    // Quarters of a ring on each side of the two axes.
                    let part = |v: i32| if v > 0 { 2 } else if v < 0 { 0 } else { 1 };
                    let upper_right: i32 = at.iter().map(|p| part(p.0) * part(p.1)).sum();
                    let lower_left: i32 = at.iter().map(|p| (2 - part(p.0)) * (2 - part(p.1))).sum();
                    let above: i32 = at.iter().map(|p| part(p.1)).sum();
                    let key = (-(most as i32), -upper_right, lower_left, -above);
                    if best.as_ref().is_some_and(|b| b.0 < key) {
                        continue;
                    }
                    let top = (0..nr).fold(0, |b, k| if (at[k].1, at[k].0) > (at[b].1, at[b].0) { k } else { b });
                    let r = &rings[top];
                    let len = r.len();
                    let turned = |k: usize| -> i32 {
                        let mut a = FACE_ANGLE[face[top][k]];
                        if fx < 0 {
                            a = 180 - a;
                        }
                        if fy < 0 {
                            a = -a;
                        }
                        (a - 90).rem_euclid(360)
                    };
                    // Going counter-clockwise from the top of the ring, the first fusion bond met.
                    let Some(k) = (0..len).filter(|&k| across[top][k].is_some()).min_by_key(|&k| turned(k)) else { continue };
                    // The ring's own order runs counter-clockwise unless the drawing was mirrored
                    // once; the start is the atom clockwise of that bond, the next one on is where
                    // the numbering goes.
                    let (start, next) = if fx * fy > 0 { (r[(k + len - 1) % len], r[(k + len - 2) % len]) } else { (r[(k + 2) % len], r[(k + 3) % len]) };
                    if c.is_fusion(start) {
                        continue;
                    }
                    let n = c.cyc.len();
                    let Some(i) = c.cyc.iter().position(|&x| x == start) else { continue };
                    let forward = c.cyc[(i + 1) % n] == next;
                    if !forward && c.cyc[(i + n - 1) % n] != next {
                        continue;
                    }
                    if best.as_ref().is_some_and(|b| b.0 == key) {
                        let b = best.as_mut().unwrap();
                        if !b.1.contains(&(start, forward)) {
                            b.1.push((start, forward));
                        }
                    } else {
                        best = Some((key, vec![(start, forward)]));
                    }
                }
            }
        }
        let _ = bond_at;
        if let Some(b) = best {
            return Some(b.1);
        }
    }
    None
}
