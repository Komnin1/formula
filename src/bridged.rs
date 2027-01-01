//! Names and numbering for ring systems without a retained name: bridged and caged
//! polycycles (von Baeyer names: bicyclo[2.2.1]heptane, tricyclo[3.3.1.1³,⁷]decane,
//! 8-azabicyclo[3.2.1]octane) and spiro compounds of two rings (spiro[4.5]decane).
//!
//! The result is a `Template` like the built-in ones, so the namer handles substituents,
//! suffixes and stereo the same way. Each name's template is made once and kept.

use crate::hetero::Template;
use std::collections::{HashMap, HashSet};
use std::sync::Mutex;

// Chain stems up to 60 ring atoms, shared with the rest of the namer.
use crate::iupac::STEMS;
const RINGS: [&str; 11] = ["", "", "bi", "tri", "tetra", "penta", "hexa", "hepta", "octa", "nona", "deca"];
use crate::rules::MULT;

/// Replacement prefixes in order of seniority (O before S before N…).
/// Replacement prefixes, with B⁻ ("boranuida", P-31.1.4.2.4) as a stand-in element code.
pub const BORANUIDA: u8 = 105;
const HETERO: [(u8, &str); 19] = {
    let h = crate::spirofused::HETERO;
    // The halogens are cited first (P-31.1.4.2.4): "11λ³-ioda". B⁻ goes just before boron.
    [h[0], h[1], h[2], h[3], h[4], h[5], h[6], h[7], h[8], h[9], h[10], h[11], h[12], h[13], h[14], h[15], h[16], (BORANUIDA, "boranuida"), h[17]]
};

/// A von Baeyer or spiro name: `true` for templates made here.
pub fn is_generated(t: &Template) -> bool {
    (t.name.contains("cyclo[") || t.name.contains("spiro[")) && crate::spirofused::fixed(t).is_none()
}

fn sup(n: usize) -> String {
    n.to_string()
        .chars()
        .map(|c| match c {
            '0' => '⁰',
            '1' => '¹',
            '2' => '²',
            '3' => '³',
            '4' => '⁴',
            '5' => '⁵',
            '6' => '⁶',
            '7' => '⁷',
            '8' => '⁸',
            _ => '⁹',
        })
        .collect()
}

/// One way of numbering the system: `order[k]` = local atom with locant k+1.
struct Numbering {
    order: Vec<usize>,
    /// Sorts best-first: ring rules (main ring, main bridge, symmetry, superscripts).
    rank: Vec<i64>,
    /// "[3.3.1.1³,⁷]" or "[4.5]".
    descriptor: String,
}

/// Name a ring system that matched no template. `atoms`: the system's atoms; `el(i)`: element;
/// `ring_nbs(i)`: neighbours inside the system. Returns the template and every numbering
/// (`map[t]` = the drawn atom for template atom t), like `hetero::match_system`.
pub fn name_system(atoms: &[usize], el: &dyn Fn(usize) -> u8, ring_nbs: &dyn Fn(usize) -> Vec<usize>) -> Option<(&'static Template, Vec<Vec<usize>>)> {
    let n = atoms.len();
    if !(4..=60).contains(&n) {
        return None;
    }
    let idx: HashMap<usize, usize> = atoms.iter().enumerate().map(|(i, &a)| (a, i)).collect();
    let mut adj = vec![Vec::new(); n];
    for (i, &a) in atoms.iter().enumerate() {
        for b in ring_nbs(a) {
            let j = *idx.get(&b)?;
            if !adj[i].contains(&j) {
                adj[i].push(j);
            }
        }
    }
    let edges: usize = adj.iter().map(|v| v.len()).sum::<usize>() / 2;
    if edges < n {
        return None;
    }
    let rings = edges - n + 1;
    if rings < 2 || rings >= RINGS.len() {
        return None;
    }
    let els: Vec<u8> = atoms.iter().map(|&a| el(a)).collect();
    if els.iter().any(|e| *e != 6 && !HETERO.iter().any(|h| h.0 == *e)) {
        return None;
    }
    let (numberings, word) = match articulation(&adj) {
        Some(s) => match spiro(&adj, s) {
            Some(x) => (x, "spiro".to_string()),
            None => {
                let (x, count) = polyspiro(&adj)?;
                (x, format!("{}spiro", MULT.get(count).copied().filter(|m| !m.is_empty())?))
            }
        },
        None => (von_baeyer(&adj)?, format!("{}cyclo", RINGS[rings])),
    };
    // The ring rules first, then low locants for all heteroatoms together, then in the order
    // O, S, N, P, Si, B.
    let hetero_key = |o: &[usize]| -> (Vec<usize>, Vec<Vec<usize>>) {
        let all: Vec<usize> = (0..n).filter(|&k| els[o[k]] != 6).map(|k| k + 1).collect();
        let each = HETERO.iter().map(|h| (0..n).filter(|&k| els[o[k]] == h.0).map(|k| k + 1).collect()).collect();
        (all, each)
    };
    let best = numberings.iter().map(|x| (&x.rank, hetero_key(&x.order))).min()?;
    let (best_rank, best_het) = (best.0.clone(), best.1);
    let chosen: Vec<&Numbering> = numberings.iter().filter(|x| x.rank == best_rank && hetero_key(&x.order) == best_het).collect();
    let first = chosen[0];
    // "2-oxa-6-aza", "1,4-diaza".
    let mut prefix = String::new();
    for (h, word) in HETERO {
        let locs: Vec<String> = (0..n).filter(|&k| els[first.order[k]] == h).map(|k| if h == 53 { format!("{}λ³", k + 1) } else { (k + 1).to_string() }).collect();
        if locs.is_empty() {
            continue;
        }
        if !prefix.is_empty() {
            prefix.push('-');
        }
        prefix.push_str(&format!("{}-{}{}", locs.join(","), MULT[locs.len().min(30)], word));
    }
    let name = format!("{}{}{}{}ane", prefix, word, first.descriptor, STEMS.get(n)?);
    // The template holds boron for "boranuida"; its charge is the drawing's.
    let elements: Vec<u8> = first.order.iter().map(|&i| if els[i] == BORANUIDA { 5 } else { els[i] }).collect();
    let tpl = template(&name, &elements, &adj, &first.order);
    let mut maps: Vec<Vec<usize>> = Vec::new();
    for x in chosen {
        let m: Vec<usize> = x.order.iter().map(|&i| atoms[i]).collect();
        if !maps.contains(&m) {
            maps.push(m);
        }
        if maps.len() >= 48 {
            break;
        }
    }
    Some((tpl, maps))
}

/// The kept template for a name (made the first time).
fn template(name: &str, elements: &[u8], adj: &[Vec<usize>], order: &[usize]) -> &'static Template {
    let pos: HashMap<usize, usize> = order.iter().enumerate().map(|(k, &i)| (i, k)).collect();
    let mut bonds = Vec::new();
    for (i, nbs) in adj.iter().enumerate() {
        for &j in nbs {
            if i < j {
                let (a, b) = (pos[&i], pos[&j]);
                bonds.push((a.min(b) as u8, a.max(b) as u8));
            }
        }
    }
    kept(name, elements, bonds)
}

fn kept(name: &str, elements: &[u8], mut bonds: Vec<(u8, u8)>) -> &'static Template {
    static KEPT: Mutex<Option<HashMap<String, &'static Template>>> = Mutex::new(None);
    let mut kept = KEPT.lock().unwrap_or_else(|e| e.into_inner());
    let kept = kept.get_or_insert_with(HashMap::new);
    // The same parent text can carry different replacement atoms ("dispiro[…]" and "6,14-dioxadispiro[…]").
    let key = format!("{}|{:?}|{:?}", name, elements, bonds);
    if let Some(t) = kept.get(&key) {
        return t;
    }
    bonds.sort();
    let atoms: Vec<(u8, &'static str)> = elements.iter().enumerate().map(|(k, &e)| (e, &*Box::leak((k + 1).to_string().into_boxed_str()))).collect();
    let t: &'static Template = Box::leak(Box::new(Template {
        name: Box::leak(name.to_string().into_boxed_str()),
        atoms: Box::leak(atoms.into_boxed_slice()),
        bonds: Box::leak(bonds.into_boxed_slice()),
        indicated: 0,
        saturated: true,
        fixed_prefix: None,
    }));
    kept.insert(key, t);
    t
}

/// An atom whose removal splits the system (a spiro atom).
fn articulation(adj: &[Vec<usize>]) -> Option<usize> {
    let n = adj.len();
    (0..n).find(|&s| {
        let start = if s == 0 { 1 } else { 0 };
        let mut seen = vec![false; n];
        seen[s] = true;
        seen[start] = true;
        let mut stack = vec![start];
        let mut count = 1;
        while let Some(v) = stack.pop() {
            for &w in &adj[v] {
                if !seen[w] {
                    seen[w] = true;
                    count += 1;
                    stack.push(w);
                }
            }
        }
        count < n - 1
    })
}

/// Two simple rings sharing one atom: spiro[a.b], numbered from the smaller ring's atom next
/// to the spiro atom, round the smaller ring, through the spiro atom, round the larger.
fn spiro(adj: &[Vec<usize>], s: usize) -> Option<Vec<Numbering>> {
    if adj[s].len() != 4 {
        return None;
    }
    // Walk each ring from the spiro atom.
    let mut rings: Vec<Vec<usize>> = Vec::new();
    let mut used = HashSet::new();
    for &start in &adj[s] {
        if used.contains(&start) {
            continue;
        }
        let mut ring = vec![start];
        used.insert(start);
        let mut prev = s;
        let mut cur = start;
        loop {
            if adj[cur].len() != 2 {
                return None;
            }
            let next = if adj[cur][0] == prev { adj[cur][1] } else { adj[cur][0] };
            if next == s {
                break;
            }
            if used.contains(&next) {
                return None;
            }
            used.insert(next);
            ring.push(next);
            prev = cur;
            cur = next;
        }
        rings.push(ring);
    }
    if rings.len() != 2 || used.len() + 1 != adj.len() {
        return None;
    }
    rings.sort_by_key(|r| r.len());
    let (a, b) = (rings[0].len(), rings[1].len());
    let mut out = Vec::new();
    let both = |r: &Vec<usize>| {
        let mut rev = r.clone();
        rev.reverse();
        vec![r.clone(), rev]
    };
    let firsts: Vec<(usize, usize)> = if a == b { vec![(0, 1), (1, 0)] } else { vec![(0, 1)] };
    for (f, g) in firsts {
        for small in both(&rings[f]) {
            for large in both(&rings[g]) {
                let mut order = small.clone();
                order.push(s);
                order.extend(large.iter().copied());
                out.push(Numbering { order, rank: vec![], descriptor: format!("[{}.{}]", a, b) });
            }
        }
    }
    Some(out)
}

/// Three or more simple rings joined only by spiro atoms (each spiro atom in two rings):
/// "dispiro[4.2.4⁸.2⁵]tetradecane", "trispiro[2.2.2⁶.2.2¹¹.2³]pentadecane" (IUPAC P-24.2.2,
/// P-24.2.3). Numbering starts in a terminal ring at an atom next to its spiro atom and goes
/// round each ring as it is reached, a spiro atom leading into the next ring. The descriptor
/// gives the atoms between spiro atoms in that order, with the spiro atom's locant as a
/// superscript each time the numbering comes back to it. The lowest numbers are chosen first,
/// then the lowest spiro locants. Returns the numberings and the number of spiro atoms.
fn polyspiro(adj: &[Vec<usize>]) -> Option<(Vec<Numbering>, usize)> {
    let n = adj.len();
    if adj.iter().any(|v| v.len() != 2 && v.len() != 4) {
        return None;
    }
    let spiro_atoms: Vec<usize> = (0..n).filter(|&i| adj[i].len() == 4).collect();
    // At a spiro atom, its four neighbours in two pairs, one per ring: two neighbours are in
    // the same ring when they are still connected with the spiro atom taken out.
    let mut pair: HashMap<(usize, usize), usize> = HashMap::new();
    for &s in &spiro_atoms {
        let reach = |from: usize| -> HashSet<usize> {
            let mut seen = HashSet::from([s, from]);
            let mut stack = vec![from];
            while let Some(v) = stack.pop() {
                for &w in &adj[v] {
                    if seen.insert(w) {
                        stack.push(w);
                    }
                }
            }
            seen
        };
        let r0 = reach(adj[s][0]);
        let same: Vec<usize> = adj[s].iter().copied().filter(|x| r0.contains(x)).collect();
        let other: Vec<usize> = adj[s].iter().copied().filter(|x| !r0.contains(x)).collect();
        if same.len() != 2 || other.len() != 2 {
            return None;
        }
        pair.insert((s, same[0]), same[1]);
        pair.insert((s, same[1]), same[0]);
        pair.insert((s, other[0]), other[1]);
        pair.insert((s, other[1]), other[0]);
    }
    // The next atom along a ring, coming from `prev` into `cur`.
    let next = |prev: usize, cur: usize| -> usize {
        if adj[cur].len() == 2 {
            if adj[cur][0] == prev { adj[cur][1] } else { adj[cur][0] }
        } else {
            pair[&(cur, prev)]
        }
    };
    // A ring is known by its smallest atom-pair bond: walk it once to get its atoms.
    let ring_of = |s: usize, f: usize| -> Vec<usize> {
        let mut atoms = vec![s];
        let (mut prev, mut cur) = (s, f);
        while cur != s && atoms.len() <= n {
            atoms.push(cur);
            let nx = next(prev, cur);
            prev = cur;
            cur = nx;
        }
        atoms.sort();
        atoms
    };
    let mut rings: Vec<Vec<usize>> = Vec::new();
    for &s in &spiro_atoms {
        for &f in &adj[s] {
            let r = ring_of(s, f);
            if !rings.contains(&r) {
                rings.push(r);
            }
        }
    }
    if rings.len() < 3 || rings.len() > 11 || spiro_atoms.len() + 1 != rings.len() {
        return None;
    }
    let ring_index = |s: usize, f: usize| -> usize { rings.iter().position(|r| *r == ring_of(s, f)).unwrap_or(0) };

    struct Walk<'a> {
        next: &'a dyn Fn(usize, usize) -> usize,
        pair: &'a HashMap<(usize, usize), usize>,
        adj: &'a [Vec<usize>],
        ring_index: &'a dyn Fn(usize, usize) -> usize,
        /// For each ring: which of the entry atom's two neighbours in it comes first.
        dirs: Vec<usize>,
        order: Vec<usize>,
        /// (atoms since the last spiro atom, the spiro atom's locant when coming back to it).
        desc: Vec<(usize, Option<usize>)>,
    }
    impl Walk<'_> {
        /// Round the ring entered at spiro atom `e` (already numbered unless `start`).
        fn ring(&mut self, e: usize, f: usize, start: bool) {
            let (mut prev, mut cur) = (e, f);
            let mut seg = 0;
            while cur != e {
                if self.order.len() > self.adj.len() {
                    return;
                }
                self.order.push(cur);
                if self.adj[cur].len() == 4 {
                    // Into the other ring at this spiro atom.
                    self.desc.push((seg, None));
                    seg = 0;
                    let into: Vec<usize> = self.adj[cur].iter().copied().filter(|&x| x != prev && x != self.pair[&(cur, prev)]).collect();
                    let r = (self.ring_index)(cur, into[0]);
                    let first = into[self.dirs[r] % 2];
                    self.ring(cur, first, false);
                } else {
                    seg += 1;
                }
                let nx = (self.next)(prev, cur);
                prev = cur;
                cur = nx;
            }
            if start {
                // The first ring ends at its spiro atom, numbered now, and goes on into the
                // next ring, which comes back to it.
                self.order.push(e);
                self.desc.push((seg, None));
                let into: Vec<usize> = self.adj[e].iter().copied().filter(|&x| x != prev && x != self.pair[&(e, prev)]).collect();
                let r = (self.ring_index)(e, into[0]);
                let first = into[self.dirs[r] % 2];
                self.ring(e, first, false);
            } else {
                let loc = self.order.iter().position(|&x| x == e).map(|p| p + 1).unwrap_or(0);
                self.desc.push((seg, Some(loc)));
            }
        }
    }
    let mut out = Vec::new();
    let nr = rings.len();
    for (ri, r) in rings.iter().enumerate() {
        let sp: Vec<usize> = r.iter().copied().filter(|&x| adj[x].len() == 4).collect();
        if sp.len() != 1 {
            continue; // not a terminal ring
        }
        let s = sp[0];
        let firsts: Vec<usize> = adj[s].iter().copied().filter(|&x| r.contains(&x)).collect();
        for &f in &firsts {
            for bits in 0..(1u32 << nr) {
                if (bits >> ri) & 1 == 1 {
                    continue; // the start ring's direction is `f`
                }
                let dirs: Vec<usize> = (0..nr).map(|k| ((bits >> k) & 1) as usize).collect();
                let mut w = Walk { next: &next, pair: &pair, adj, ring_index: &ring_index, dirs, order: Vec::new(), desc: Vec::new() };
                w.ring(s, f, true);
                if w.order.len() != n {
                    continue;
                }
                let mut seen = w.order.clone();
                seen.sort();
                seen.dedup();
                if seen.len() != n {
                    continue;
                }
                let mut rank: Vec<i64> = w.desc.iter().map(|d| d.0 as i64).collect();
                // The spiro atoms as low as can be, as a set (P-24.2.3.1), then as cited.
                let mut low: Vec<i64> = w.desc.iter().filter_map(|d| d.1).map(|l| l as i64).collect();
                low.sort();
                rank.extend(low);
                rank.extend(w.desc.iter().filter_map(|d| d.1).map(|l| l as i64));
                let descriptor = format!("[{}]", w.desc.iter().map(|(c, l)| match l { Some(l) => format!("{}{}", c, sup(*l)), None => c.to_string() }).collect::<Vec<_>>().join("."));
                out.push(Numbering { order: w.order, rank, descriptor });
            }
        }
    }
    if out.is_empty() {
        return None;
    }
    // The ring rules decide first; numberings that tie are all kept.
    let best = out.iter().map(|x| x.rank.clone()).min()?;
    out.retain(|x| x.rank == best);
    Some((out, spiro_atoms.len()))
}

/// Every simple cycle of the greatest length, as vertex walks (both directions, every start
/// is generated later).
fn longest_cycles(adj: &[Vec<usize>]) -> Vec<Vec<usize>> {
    let n = adj.len();
    let mut best: Vec<Vec<usize>> = Vec::new();
    let mut best_len = 0;
    let mut steps = 0usize;
    fn dfs(adj: &[Vec<usize>], s: usize, path: &mut Vec<usize>, on: &mut [bool], best: &mut Vec<Vec<usize>>, best_len: &mut usize, steps: &mut usize) {
        *steps += 1;
        if *steps > 400_000 {
            return;
        }
        let v = *path.last().unwrap_or(&s);
        for &w in &adj[v] {
            if w == s && path.len() >= 3 && path[1] < path[path.len() - 1] {
                if path.len() > *best_len {
                    *best_len = path.len();
                    best.clear();
                }
                if path.len() == *best_len && best.len() < 400 {
                    best.push(path.clone());
                }
            } else if w > s && !on[w] {
                on[w] = true;
                path.push(w);
                dfs(adj, s, path, on, best, best_len, steps);
                path.pop();
                on[w] = false;
            }
        }
    }
    for s in 0..n {
        let mut on = vec![false; n];
        on[s] = true;
        let mut path = vec![s];
        dfs(adj, s, &mut path, &mut on, &mut best, &mut best_len, &mut steps);
    }
    best
}

/// Paths from `from` through atoms outside `inside` to another atom of `inside`, using only
/// bonds not yet `used`: (interior atoms, end).
fn bridges_from(adj: &[Vec<usize>], inside: &[bool], used: &HashSet<(usize, usize)>, from: usize) -> Vec<(Vec<usize>, usize)> {
    let mut out = Vec::new();
    let key = |a: usize, b: usize| (a.min(b), a.max(b));
    fn walk(adj: &[Vec<usize>], inside: &[bool], used: &HashSet<(usize, usize)>, from: usize, v: usize, path: &mut Vec<usize>, out: &mut Vec<(Vec<usize>, usize)>, key: &dyn Fn(usize, usize) -> (usize, usize)) {
        if out.len() > 2000 {
            return;
        }
        for &w in &adj[v] {
            if used.contains(&key(v, w)) || path.contains(&w) {
                continue;
            }
            if inside[w] {
                if w != from {
                    out.push((path.clone(), w));
                }
            } else {
                path.push(w);
                walk(adj, inside, used, from, w, path, out, key);
                path.pop();
            }
        }
    }
    let mut path = Vec::new();
    walk(adj, inside, used, from, from, &mut path, &mut out, &key);
    out
}

/// Von Baeyer numberings: the largest main ring, the largest main bridge, the most symmetric
/// division, then secondary bridges (the independent ones as long as can be) with the lowest
/// superscripts.
fn von_baeyer(adj: &[Vec<usize>]) -> Option<Vec<Numbering>> {
    let n = adj.len();
    let key = |a: usize, b: usize| (a.min(b), a.max(b));
    let cycles = longest_cycles(adj);
    // Every main ring with every main bridge: (ring, bridge, its two ends, the two stretches).
    #[allow(clippy::type_complexity)]
    let mut frames: Vec<(&Vec<usize>, Vec<usize>, usize, usize, usize, usize)> = Vec::new();
    for c in &cycles {
        let l = c.len();
        let mut inside = vec![false; n];
        for &v in c {
            inside[v] = true;
        }
        let used: HashSet<(usize, usize)> = (0..l).map(|k| key(c[k], c[(k + 1) % l])).collect();
        for &u in c {
            for (p, v) in bridges_from(adj, &inside, &used, u) {
                if u < v {
                    let pu = c.iter().position(|&x| x == u)?;
                    let pv = c.iter().position(|&x| x == v)?;
                    let d = (pv + l - pu) % l;
                    let (seg_a, seg_b) = (d - 1, l - d - 1);
                    frames.push((c, p, u, v, seg_a.max(seg_b), seg_a.min(seg_b)));
                }
            }
        }
    }
    // The longest main bridge, then the most even division of the ring: nothing that follows
    // weighs as much (P-23.2.6.2.1).
    let bmax = frames.iter().map(|f| f.1.len()).max()?;
    frames.retain(|f| f.1.len() == bmax);
    let s1 = frames.iter().map(|f| f.4).min()?;
    frames.retain(|f| f.4 == s1);
    let mut out: Vec<Numbering> = Vec::new();
    for (c, bridge, u, v, s1, s2) in &frames {
        let l = c.len();
        let used: HashSet<(usize, usize)> = (0..l).map(|k| key(c[k], c[(k + 1) % l])).collect();
        for (start, other) in [(*u, *v), (*v, *u)] {
            let ps = c.iter().position(|&x| x == start)?;
            for dir in [1usize, l - 1] {
                // Walk from the start; the first stretch to the other bridgehead must be
                // the longer one.
                let walk: Vec<usize> = (0..l).map(|k| c[(ps + dir * k) % l]).collect();
                let first_len = walk.iter().position(|&x| x == other)? - 1;
                if first_len != *s1 {
                    continue;
                }
                let mut order = walk;
                // Main bridge from the end next to atom 1. (It is held as it runs from `u` to
                // `v`: in a ring of three both its ends may stand next to one bridgehead.)
                let mut br = bridge.clone();
                if start != *u {
                    br.reverse();
                }
                order.extend(br.iter().copied());
                secondary(adj, order, &used, bridge, (*s1, *s2), &mut out);
            }
        }
    }
    if out.is_empty() {
        return None;
    }
    Some(out)
}

/// A secondary bridge: its atoms from one bridgehead to the other, and the two bridgeheads.
type Bridge = (Vec<usize>, usize, usize);

/// Secondary bridges chosen so far, the bonds and the atoms they and the bicycle take up.
#[derive(Clone)]
struct Chosen {
    bridges: Vec<Bridge>,
    used: HashSet<(usize, usize)>,
    inside: Vec<bool>,
}

/// Every way of choosing the secondary bridges that are left, each as long as can be when it is
/// chosen (P-23.2.6.2.2). `base`: the atoms of the main ring and the main bridge, where only the
/// independent ones, which link two of those, are asked for.
fn choose(adj: &[Vec<usize>], from: Chosen, base: Option<&[bool]>, out: &mut Vec<Chosen>, seen: &mut HashSet<Vec<(Vec<usize>, usize, usize)>>) {
    // (Enough for any system drawn; cages of single atoms have no choice here at all.)
    if out.len() >= 64 {
        return;
    }
    let may_end = |a: usize| base.map_or(from.inside[a], |b| b[a]);
    let mut all: Vec<Bridge> = Vec::new();
    for u in (0..adj.len()).filter(|&a| may_end(a)) {
        for (p, v) in bridges_from(adj, &from.inside, &from.used, u) {
            if u < v && may_end(v) {
                all.push((p, u, v));
            }
        }
    }
    let Some(longest) = all.iter().map(|b| b.0.len()).max() else {
        let mut all: Vec<(Vec<usize>, usize, usize)> = from
            .bridges
            .iter()
            .map(|b| {
                let mut atoms = b.0.clone();
                atoms.sort();
                (atoms, b.1.min(b.2), b.1.max(b.2))
            })
            .collect();
        all.sort();
        if seen.insert(all) {
            out.push(from);
        }
        return;
    };
    all.retain(|b| b.0.len() == longest);
    let with = |from: &Chosen, b: &Bridge| -> Chosen {
        let mut next = from.clone();
        let chain: Vec<usize> = std::iter::once(b.1).chain(b.0.iter().copied()).chain([b.2]).collect();
        for w in chain.windows(2) {
            next.used.insert((w[0].min(w[1]), w[0].max(w[1])));
        }
        for &x in &b.0 {
            next.inside[x] = true;
        }
        next.bridges.push(b.clone());
        next
    };
    if longest == 0 {
        // Bonds alone: they take nothing from each other.
        let next = all.iter().fold(from, |f, b| with(&f, b));
        return choose(adj, next, base, out, seen);
    }
    // The first of them, or one that takes an atom from it: any choice holds one of these.
    let first = all[0].clone();
    for b in all.iter().filter(|b| b.0.iter().any(|x| first.0.contains(x))) {
        choose(adj, with(&from, b), base, out, seen);
    }
}

/// The order in which secondary bridges are numbered: from the highest bridgehead down, then
/// from the highest other end, then the longer first (P-23.2.6.3, P-23.2.6.4). Each is (atoms,
/// lower bridgehead, higher bridgehead).
fn turn(p: &(usize, usize, usize), q: &(usize, usize, usize)) -> std::cmp::Ordering {
    (q.2, q.1, q.0).cmp(&(p.2, p.1, p.0))
}

/// Number the atoms of the bridges `left` after `order`: those whose bridgeheads have numbers,
/// by `turn`, each from the end next to its higher bridgehead; then those that hang on them.
/// Bridges alike in all of that can go either way. `placed` holds each as `turn` compares it,
/// and whether it is independent.
fn number(adj: &[Vec<usize>], order: Vec<usize>, left: Vec<Bridge>, placed: Vec<((usize, usize, usize), bool)>, out: &mut Vec<(Vec<usize>, Vec<((usize, usize, usize), bool)>)>) {
    if left.is_empty() {
        out.push((order, placed));
        return;
    }
    let at: HashMap<usize, usize> = order.iter().enumerate().map(|(k, &v)| (v, k + 1)).collect();
    let (now, later): (Vec<Bridge>, Vec<Bridge>) = left.into_iter().partition(|b| at.contains_key(&b.1) && at.contains_key(&b.2));
    if now.is_empty() {
        return;
    }
    let mut now: Vec<((usize, usize, usize), Vec<usize>)> = now
        .into_iter()
        .map(|(mut p, u, v)| {
            // (The bridge is held as it runs from `u` to `v`.)
            let (a, b) = (at[&u], at[&v]);
            if b > a {
                p.reverse();
            }
            ((p.len(), a.min(b), a.max(b)), p)
        })
        .collect();
    now.sort_by(|x, y| turn(&x.0, &y.0).then_with(|| x.1.cmp(&y.1)));
    let mut ways: Vec<Vec<((usize, usize, usize), Vec<usize>)>> = vec![Vec::new()];
    for group in now.chunk_by(|x, y| x.0 == y.0) {
        // (An only bridge, or bonds, which hold no atoms to number.)
        let mut turns: Vec<Vec<usize>> = vec![(0..group.len()).collect()];
        if group[0].0.0 > 0 && (2..=4).contains(&group.len()) {
            turns = vec![Vec::new()];
            for _ in 0..group.len() {
                turns = turns.iter().flat_map(|t| (0..group.len()).filter(|k| !t.contains(k)).map(|k| t.iter().copied().chain([k]).collect()).collect::<Vec<Vec<usize>>>()).collect();
            }
        }
        ways = ways.iter().flat_map(|w| turns.iter().map(|t| w.iter().cloned().chain(t.iter().map(|&k| group[k].clone())).collect()).collect::<Vec<_>>()).take(48).collect();
    }
    let independent = placed.is_empty();
    for w in ways {
        let mut order = order.clone();
        let mut placed = placed.clone();
        for (k, p) in w {
            order.extend(p);
            placed.push((k, independent));
        }
        number(adj, order, later.clone(), placed, out);
    }
}

/// Add the secondary bridges to a numbering of the main ring and main bridge, in every way that
/// may be the best.
fn secondary(adj: &[Vec<usize>], order: Vec<usize>, ring_bonds: &HashSet<(usize, usize)>, main: &[usize], (s1, s2): (usize, usize), out: &mut Vec<Numbering>) {
    let n = adj.len();
    let key = |a: usize, b: usize| (a.min(b), a.max(b));
    let mut used = ring_bonds.clone();
    // Bonds of the main bridge.
    let start = order[0];
    let other = order[s1 + 1];
    let chain: Vec<usize> = std::iter::once(start).chain(order[s1 + s2 + 2..].iter().copied()).chain([other]).collect();
    for w in chain.windows(2) {
        used.insert(key(w[0], w[1]));
    }
    let mut inside = vec![false; n];
    for &v in &order {
        inside[v] = true;
    }
    let base = inside.clone();
    let total_bonds: usize = adj.iter().map(|v| v.len()).sum::<usize>() / 2;
    // The independent bridges, each way of choosing them; then those that hang on them, which
    // are to be few (P-23.2.6.2.3).
    let mut firsts = Vec::new();
    choose(adj, Chosen { bridges: Vec::new(), used, inside }, Some(&base), &mut firsts, &mut HashSet::new());
    let mut all = Vec::new();
    for f in firsts {
        let free = f.bridges.len();
        let mut more = Vec::new();
        choose(adj, f, None, &mut more, &mut HashSet::new());
        all.extend(more.into_iter().map(|c| (free, c)));
    }
    let rings = total_bonds + 1 - n;
    for (free, c) in all {
        if c.used.len() != total_bonds || c.inside.iter().any(|x| !x) {
            continue;
        }
        let mut lengths: Vec<i64> = c.bridges[..free].iter().map(|b| -(b.0.len() as i64)).collect();
        lengths.sort();
        // (A bridge that is not independent counts as shorter than a bond.)
        lengths.resize(rings - 2, 1);
        let mut numbered = Vec::new();
        number(adj, order.clone(), c.bridges, Vec::new(), &mut numbered);
        for (order, placed) in numbered {
            // Descriptor: the main ring's two stretches, the main bridge, then the secondary
            // bridges, the independent ones first (largest first), with the locants of their
            // bridgeheads.
            let mut cited = placed;
            cited.sort_by(|(x, i), (y, j)| j.cmp(i).then(y.0.cmp(&x.0)).then((x.1, x.2).cmp(&(y.1, y.2))));
            let mut descriptor = format!("[{}.{}.{}", s1, s2, main.len());
            for ((size, a, b), _) in &cited {
                descriptor.push_str(&format!(".{}{},{}", size, sup(*a), sup(*b)));
            }
            descriptor.push(']');
            let mut supers: Vec<i64> = cited.iter().flat_map(|(x, _)| [x.1 as i64, x.2 as i64]).collect();
            supers.sort();
            let mut rank = lengths.clone();
            rank.extend(supers);
            // Then the same locants in the order the descriptor cites them: "0²,⁴.0³,⁷.0⁶,⁸", not
            // "0²,⁸.0³,⁷.0⁴,⁶" (P-23.2.5.1.3).
            rank.extend(cited.iter().flat_map(|(x, _)| [x.1 as i64, x.2 as i64]));
            out.push(Numbering { order, rank, descriptor });
        }
    }
}

/// A bridged or spiro parent found in a (lower-case) name: `s[..start]` comes before it (its
/// groups), `s[end..]` after it (the suffix). `full`: written with its final "e".
pub struct Reading {
    pub start: usize,
    pub end: usize,
    pub template: &'static Template,
    pub full: bool,
    /// Ring double bonds, as template atom pairs.
    pub doubles: Vec<(usize, usize)>,
    /// Ring triple bonds: "…-hexaen-9-yne".
    pub triples: Vec<(usize, usize)>,
}

/// "-9-yne", "-9,11-diyn…": the triple bond part after "…en".
fn yne_follows(rest: &str) -> bool {
    let Some(r) = rest.strip_prefix('-') else { return false };
    let k = r.find(|c: char| !(c.is_ascii_digit() || matches!(c, ',' | '(' | ')'))).unwrap_or(r.len());
    if k == 0 {
        return false;
    }
    let Some(w) = r[k..].strip_prefix('-') else { return false };
    w.starts_with("yn") || MULT.iter().skip(2).any(|m| w.strip_prefix(*m).is_some_and(|x| x.starts_with("yn")))
}

/// Turn superscripts ("1³,⁷"), "1^3,7", "1^{3,7}" and "1~3,7~" into "1(3,7)".
fn plain_descriptor(d: &str) -> String {
    let mut out = String::new();
    let mut run = String::new();
    let flush = |out: &mut String, run: &mut String| {
        if !run.is_empty() {
            out.push('(');
            out.push_str(run.trim_end_matches(','));
            out.push(')');
            run.clear();
        }
    };
    let mut chars = d.chars().peekable();
    while let Some(c) = chars.next() {
        if let Some(v) = "⁰¹²³⁴⁵⁶⁷⁸⁹".chars().position(|x| x == c) {
            run.push(char::from(b'0' + v as u8));
        } else if c == ',' && !run.is_empty() {
            run.push(',');
        } else if c == '^' || c == '~' {
            flush(&mut out, &mut run);
            let mut inner = String::new();
            while let Some(&x) = chars.peek() {
                if x.is_ascii_digit() || x == ',' {
                    inner.push(x);
                    chars.next();
                } else if x == '{' && inner.is_empty() {
                    chars.next();
                } else if x == '}' || x == '~' {
                    chars.next();
                    break;
                } else {
                    break;
                }
            }
            out.push('(');
            out.push_str(&inner);
            out.push(')');
        } else {
            flush(&mut out, &mut run);
            out.push(c);
        }
    }
    flush(&mut out, &mut run);
    out
}

/// "4.2.4(8).2(5)" (a polyspiro descriptor) → [(4, None), (2, None), (4, Some(8)), (2, Some(5))].
fn parse_spiro_descriptor(d: &str) -> Option<Vec<(usize, Option<usize>)>> {
    let d = plain_descriptor(d);
    let mut out = Vec::new();
    for part in d.split('.') {
        let len = part.chars().take_while(|c| c.is_ascii_digit()).count();
        let size: usize = part[..len].parse().ok().filter(|&k| k < STEMS.len())?;
        let rest = &part[len..];
        let sup = if rest.is_empty() { None } else { Some(rest.strip_prefix('(')?.strip_suffix(')')?.parse().ok()?) };
        out.push((size, sup));
    }
    Some(out)
}

/// "3.3.1.1(3,7)" → [(3, None), (3, None), (1, None), (1, Some((3, 7)))].
fn parse_descriptor(d: &str) -> Option<Vec<(usize, Option<(usize, usize)>)>> {
    let d = plain_descriptor(d);
    let mut out = Vec::new();
    let mut rest = d.as_str();
    loop {
        let len = rest.chars().take_while(|c| c.is_ascii_digit()).count();
        if len == 0 {
            return None;
        }
        // (No ring is larger than the longest chain that has a name. Without this limit
        // "spiro[3.4294967296]heptane" filled the whole memory.)
        let size: usize = rest[..len].parse().ok().filter(|&k| k < STEMS.len())?;
        rest = &rest[len..];
        let mut sup = None;
        if let Some(r) = rest.strip_prefix('(') {
            let close = r.find(')')?;
            let (a, b) = r[..close].split_once(',')?;
            sup = Some((a.trim().parse().ok()?, b.trim().parse().ok()?));
            rest = &r[close + 1..];
        }
        out.push((size, sup));
        if rest.is_empty() {
            return Some(out);
        }
        rest = rest.strip_prefix('.')?;
    }
}

/// Every bridged or spiro parent in a lower-case name whose brackets are written "( )".
pub fn read(s: &str) -> Vec<Reading> {
    let mut at: Vec<usize> = s.match_indices("cyclo(").chain(s.match_indices("spiro(")).map(|x| x.0).collect();
    // Rings of more than ten atoms with replacement prefixes: "1,4,7,10-tetraoxacyclododecane".
    at.extend(s.match_indices("cyclo").map(|x| x.0).filter(|&i| s[i + 5..].starts_with(|c: char| c.is_ascii_lowercase()) && HETERO.iter().any(|(_, w)| s[..i].ends_with(*w))));
    at.sort();
    at.into_iter().filter_map(|i| read_at(s, i)).collect()
}

fn read_at(s: &str, at: usize) -> Option<Reading> {
    let spiro = s[at..].starts_with("spiro(");
    let mono = !spiro && !s[at..].starts_with("cyclo(");
    let open = at + 5;
    // The ring count before "cyclo", or the spiro atom count before "spiro" ("dispiro").
    let mut start = at;
    let mut rings = 0;
    let mut spiro_atoms = 1;
    if spiro {
        if let Some((k, w)) = MULT.iter().enumerate().skip(2).filter(|(_, w)| s[..at].ends_with(**w)).max_by_key(|(_, w)| w.len()) {
            start = at - w.len();
            spiro_atoms = k;
        }
    }
    if !spiro && !mono {
        let (k, w) = RINGS.iter().enumerate().skip(2).filter(|(_, w)| s[..at].ends_with(**w)).max_by_key(|(_, w)| w.len())?;
        start = at - w.len();
        rings = k;
    }
    // The bracket, with nested "(3,7)".
    let mut depth = 0;
    let mut close = None;
    for (i, c) in s[open..].char_indices() {
        match c {
            '(' => depth += 1,
            ')' => {
                depth -= 1;
                if depth == 0 {
                    close = Some(open + i);
                    break;
                }
            }
            _ => {}
        }
    }
    let close = if mono { at + 4 } else { close? };
    let mut bonds: Vec<(usize, usize)> = Vec::new();
    let mut other_bonds: Option<Vec<(usize, usize)>> = None;
    let n;
    if mono {
        let r = &s[at + 5..];
        n = STEMS.iter().enumerate().filter(|(_, st)| !st.is_empty() && r.starts_with(**st)).max_by_key(|(_, st)| st.len())?.0;
        bonds.extend((0..n).map(|k| (k, (k + 1) % n)));
    } else if spiro && spiro_atoms > 1 {
        // "dispiro[4.2.4⁸.2⁵]": the walk that made the descriptor, in reverse (see polyspiro).
        let items = parse_spiro_descriptor(&s[open + 1..close])?;
        let (first, rest) = items.split_first()?;
        if first.1.is_some() || first.0 == 0 {
            return None;
        }
        let mut count = 0;
        // The first ring: atoms 1…a, then its spiro atom.
        for k in 0..first.0 {
            if k > 0 {
                bonds.push((k - 1, k));
            }
            count += 1;
        }
        let s1 = count;
        count += 1;
        bonds.push((first.0 - 1, s1));
        bonds.push((s1, 0));
        // Open rings: (spiro atom they started from, the last atom numbered in them).
        let mut open_rings: Vec<(usize, usize)> = vec![(s1, s1)];
        let mut spiros = 1;
        for &(size, back) in rest {
            let (entry, mut last) = *open_rings.last()?;
            for _ in 0..size {
                bonds.push((last, count));
                last = count;
                count += 1;
            }
            match back {
                None => {
                    // A new spiro atom, leading into the next ring.
                    bonds.push((last, count));
                    let x = count;
                    count += 1;
                    spiros += 1;
                    open_rings.last_mut()?.1 = x;
                    open_rings.push((x, x));
                }
                Some(l) => {
                    // Back to the spiro atom this ring started from.
                    if l != entry + 1 {
                        return None;
                    }
                    bonds.push((last, entry));
                    open_rings.pop();
                }
            }
        }
        if !open_rings.is_empty() || spiros != spiro_atoms {
            return None;
        }
        n = count;
    } else if spiro {
        let items = parse_descriptor(&s[open + 1..close])?;
        if items.len() != 2 || items.iter().any(|x| x.1.is_some()) {
            return None;
        }
        let (a, b) = (items[0].0, items[1].0);
        if a == 0 || b == 0 {
            return None;
        }
        n = a + b + 1;
        // The smaller ring 1…a with the spiro atom a+1, then the larger ring.
        for k in 0..a {
            bonds.push((k, k + 1));
        }
        bonds.push((a, 0));
        let mut prev = a;
        for k in a + 1..n {
            bonds.push((prev, k));
            prev = k;
        }
        bonds.push((prev, a));
    } else {
        let items = parse_descriptor(&s[open + 1..close])?;
        if items.len() != rings + 1 || items[..3].iter().any(|x| x.1.is_some()) || items[3..].iter().any(|x| x.1.is_none()) {
            return None;
        }
        let (a, b, c) = (items[0].0, items[1].0, items[2].0);
        if b > a || c > b || b == 0 {
            return None;
        }
        // Main ring: 1, the first bridge, the second bridgehead, the second bridge.
        let main = a + b + 2;
        for k in 0..main {
            bonds.push((k, (k + 1) % main));
        }
        // The main bridge, numbered from the end next to atom 1.
        let mut next = main;
        let mut prev = 0;
        for _ in 0..c {
            bonds.push((prev, next));
            prev = next;
            next += 1;
        }
        bonds.push((prev, a + 1));
        // Secondary bridges, each from the end next to its higher bridgehead: in the order of the
        // rule, or in the one that versions of Formula before 0.0.194 gave them, largest first,
        // for a name whose double bonds show it (below).
        let sec: Vec<(usize, usize, usize)> = items[3..].iter().filter_map(|x| x.1.map(|p| (x.0, p.0.min(p.1), p.0.max(p.1)))).collect();
        let mut by_rule = Vec::new();
        let mut left = sec.clone();
        left.sort_by(turn);
        let mut known = next;
        while !left.is_empty() {
            let (now, later): (Vec<_>, Vec<_>) = left.into_iter().partition(|b| b.2 <= known);
            if now.is_empty() {
                return None;
            }
            known += now.iter().map(|b| b.0).sum::<usize>();
            by_rule.extend(now);
            left = later;
        }
        let mut former = sec;
        former.sort_by(|p, q| q.0.cmp(&p.0).then((p.1, p.2).cmp(&(q.1, q.2))));
        let lay = |sec: &[(usize, usize, usize)]| -> Option<Vec<(usize, usize)>> {
            let mut bonds = bonds.clone();
            let mut next = next;
            for &(size, x, y) in sec {
                if x == 0 || x == y || y > next {
                    return None;
                }
                let mut prev = y - 1;
                for _ in 0..size {
                    bonds.push((prev, next));
                    prev = next;
                    next += 1;
                }
                bonds.push((prev, x - 1));
            }
            Some(bonds)
        };
        if former != by_rule {
            other_bonds = lay(&former);
        }
        bonds = lay(&by_rule)?;
        next = known;
        n = next;
    }
    if !(3..=60).contains(&n) {
        return None;
    }
    // The alkane after the bracket, with any double bonds: "heptane", "heptan",
    // "hept-2-ene", "hepta-2,5-dien".
    let after = &s[close + 1..];
    let stem = STEMS.get(n).filter(|x| !x.is_empty())?;
    let r = after.strip_prefix(*stem)?;
    // Double bonds by their first locant, or with the other end given: "1(10)"; then any
    // triple bonds: "hexa-1,3-dien-5-yne", "tetradec-7-yne".
    let mut doubles: Vec<(usize, Option<usize>)> = Vec::new();
    let mut triples: Vec<(usize, Option<usize>)> = Vec::new();
    let (tail_len, full);
    if r.starts_with("ane") {
        tail_len = 3;
        full = true;
    } else if r.starts_with("an") {
        tail_len = 2;
        full = false;
    } else {
        let several = r.starts_with("a-");
        let mut used = if several { 2 } else { 1 };
        if !several && !r.starts_with('-') {
            return None;
        }
        let mut total = 0;
        let mut ended = None;
        for round in 0..2 {
            let body = &r[used..];
            let dash = body.find('-')?;
            let mut locs = Vec::new();
            for l in body[..dash].split(',') {
                match l.split_once('(') {
                    Some((a, b)) => locs.push((a.parse::<usize>().ok()?.checked_sub(1)?, Some(b.strip_suffix(')')?.parse::<usize>().ok()?.checked_sub(1)?))),
                    None => locs.push((l.parse::<usize>().ok()?.checked_sub(1)?, None)),
                }
            }
            let word = &body[dash + 1..];
            let m = MULT.iter().enumerate().skip(2).filter(|(_, w)| word.starts_with(**w)).max_by_key(|(_, w)| w.len()).map(|x| x.0).unwrap_or(1);
            if m != locs.len() {
                return None;
            }
            let skip = if m > 1 { MULT[m].len() } else { 0 };
            let w = &word[skip..];
            used += dash + 1 + skip;
            total += m;
            let yne = if w.starts_with("en") && round == 0 {
                false
            } else if w.starts_with("yn") {
                true
            } else {
                return None;
            };
            used += 2;
            if yne { triples.extend(locs) } else { doubles.extend(locs) }
            // "…dien-5-yne": a triple bond part follows.
            let rest = &r[used..];
            if !yne && yne_follows(rest) {
                used += 1;
                continue;
            }
            ended = Some(rest.starts_with('e'));
            break;
        }
        let e = ended?;
        // (With one double bond and a triple bond the "a" is left out: "heptadec-2-en-11-yne";
        // it is read there as well.)
        let first = if doubles.is_empty() { triples.len() } else { doubles.len() };
        if several && total < 2 || !several && first > 1 {
            return None;
        }
        full = e;
        tail_len = used + usize::from(e);
    }
    let end = close + 1 + stem.len() + tail_len;
    if full && s[end..].chars().next().is_some_and(|c| c.is_ascii_alphabetic()) {
        return None;
    }
    // Replacement prefixes before it: "3-oxa-9-aza", "1,4-diaza".
    let mut elements = vec![6u8; n];
    let mut pre = &s[..start];
    while let Some((el, w)) = HETERO.iter().find(|(_, w)| pre.ends_with(*w)) {
        let body = &pre[..pre.len() - w.len()];
        let (body, m) = match MULT.iter().enumerate().skip(2).filter(|(_, mw)| body.ends_with(**mw)).max_by_key(|(_, mw)| mw.len()) {
            Some((m, mw)) => (&body[..body.len() - mw.len()], m),
            None => (body, 1),
        };
        let Some(body) = body.strip_suffix('-').map(|b| if *el == 53 { b.strip_suffix("λ3").unwrap_or(b) } else { b }) else {
            // A ring's only heteroatom has no locant: "oxacyclododecane".
            if mono && m == 1 && elements.iter().all(|&e| e == 6) && !body.ends_with(|c: char| c.is_ascii_digit()) {
                elements[0] = *el;
                pre = body;
                break;
            }
            return None;
        };
        // The byte after the last character that isn't a locant ("1λ⁵,3-": λ is two bytes).
        let from = body.char_indices().rfind(|&(_, c)| !(c.is_ascii_digit() || c == ',')).map(|(i, c)| i + c.len_utf8()).unwrap_or(0);
        let locs: Vec<usize> = body[from..].split(',').map(|l| l.parse::<usize>().ok().filter(|&x| x >= 1 && x <= n)).collect::<Option<_>>()?;
        if locs.len() != m {
            return None;
        }
        for l in locs {
            // (No atom is replaced twice: "1,7,7,10-tetraaza…" is a slip.)
            if elements[l - 1] != 6 && !crate::smallacids::off() {
                return None;
            }
            elements[l - 1] = *el;
        }
        pre = body[..from].strip_suffix('-').unwrap_or(&body[..from]);
    }
    if mono && elements.iter().all(|&e| e == 6) {
        return None;
    }
    // "…octacosa-1(25),3(26),…": atom 26 beside atom 3 is the numbering of former versions.
    if let Some(former) = other_bonds {
        let shown = |bonds: &[(usize, usize)]| doubles.iter().chain(&triples).all(|&(k, o)| o.is_none_or(|o| bonds.contains(&(k, o)) || bonds.contains(&(o, k))));
        if !shown(&bonds) && shown(&former) {
            bonds = former;
        }
    }
    let pair = |&(k, other): &(usize, Option<usize>)| {
            let mut nbs: Vec<usize> = bonds.iter().filter_map(|&(p, q)| if p == k { Some(q) } else if q == k { Some(p) } else { None }).collect();
            if let Some(o) = other {
                return nbs.contains(&o).then_some((k, o));
            }
            nbs.retain(|&o| o > k);
            nbs.sort();
            nbs.first().map(|&o| (k, o))
    };
    let pairs: Vec<(usize, usize)> = doubles.iter().map(pair).collect::<Option<_>>()?;
    let triples: Vec<(usize, usize)> = triples.iter().map(pair).collect::<Option<_>>()?;
    let text = &s[start..end];
    let name = if full { format!("read:{}", text) } else { format!("read:{}e", text) };
    let tpl = kept(&name, &elements, bonds.iter().map(|&(p, q)| (p.min(q) as u8, p.max(q) as u8)).collect());
    Some(Reading { start: pre.len(), end, template: tpl, full, doubles: pairs, triples })
}
