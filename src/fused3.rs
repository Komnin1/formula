//! Three rings fused in a row (catafused, no interior atom) with no retained name, by fusion
//! nomenclature (IUPAC 2013, P-25.3):
//! - a retained two-ring system as the base with a ring fused to it:
//!   "9H-pyrimido[4,5-b]indole", "pyrazolo[1,5-a]quinazoline", "furo[3,2-g][1]benzopyran";
//! - a ring as the base with a named two-ring system fused to it:
//!   "[1]benzothieno[2,3-d]pyrimidine", "naphtho[1,2-d][1,3]thiazole";
//! - the middle ring as the base with a ring on each side: "dibenzo[b,f]oxepine",
//!   "furo[3,2-b]thieno[2,3-e]pyridine".
//!
//! The base component is the most senior ring or ring system that has a name of its own
//! (P-25.3.1.3: nitrogenous; the heteroatom first in O, S, Se, Te…; more rings; the larger
//! ring; more heteroatoms; more kinds; more of those first in that order; lower locants). A benzo
//! name is not used as a base with benzo fused to it ("naphtho[2,3-d][1,3]dioxole", not
//! "benzo[f][1,3]benzodioxole").
//!
//! The whole system is numbered round the periphery from an atom of an end ring next to a
//! fusion atom (in an angular system, the fusion atom at the bay), going away from it; fusion
//! carbons take the locant before them with "a", "b"; then heteroatoms as low as possible, in
//! the order O, S, Se, Te, N, then fusion carbons, then fusion heteroatoms (P-25.3.3).

use crate::fused::{allowed, cite, named_as, normalized, own_numberings, prefix_form, read_component, ring_name};
use crate::hetero::{self, locant_key, Template};
use crate::spirofused::{keep, HETERO};

const C: u8 = 6;

/// Prefix forms of named two-ring systems (P-25.3.2.2.2).
const BI_PREFIX: &[(&str, &str)] = &[
    ("naphthalene", "naphtho"),
    ("quinoline", "quinolino"),
    ("isoquinoline", "isoquinolino"),
    ("quinazoline", "quinazolino"),
    ("quinoxaline", "quinoxalino"),
    ("cinnoline", "cinnolino"),
    ("phthalazine", "phthalazino"),
    ("pteridine", "pteridino"),
    ("indole", "indolo"),
    ("isoindole", "isoindolo"),
    ("indazole", "indazolo"),
    ("benzimidazole", "benzimidazo"),
    ("indene", "indeno"),
    ("azulene", "azuleno"),
    ("indolizine", "indolizino"),
    ("1-benzofuran", "[1]benzofuro"),
    ("2-benzofuran", "[2]benzofuro"),
    ("1-benzothiophene", "[1]benzothieno"),
    ("1,3-benzothiazole", "[1,3]benzothiazolo"),
    ("1,3-benzoxazole", "[1,3]benzoxazolo"),
    ("1,2-benzoxazole", "[1,2]benzoxazolo"),
    ("1,2-benzothiazole", "[1,2]benzothiazolo"),
    ("1,3-benzodioxole", "[1,3]benzodioxolo"),
    ("1-benzopyran", "[1]benzopyrano"),
    ("2-benzopyran", "[2]benzopyrano"),
    ("1-benzothiopyran", "[1]benzothiopyrano"),
    ("1,4-benzodioxine", "[1,4]benzodioxino"),
    ("1,4-benzoxazine", "[1,4]benzoxazino"),
    ("1,8-naphthyridine", "[1,8]naphthyridino"),
    ("1,5-naphthyridine", "[1,5]naphthyridino"),
    ("1,6-naphthyridine", "[1,6]naphthyridino"),
    ("1,7-naphthyridine", "[1,7]naphthyridino"),
    ("2,6-naphthyridine", "[2,6]naphthyridino"),
    ("2,7-naphthyridine", "[2,7]naphthyridino"),
];

/// Two-ring names made of "benzo" and a monocycle; not used as a base with benzo fused on.
fn benzo_name(name: &str) -> bool {
    name.contains("benz")
}

/// A cycle through every atom (the periphery of a system with no interior atom).
fn periphery(adj: &[Vec<usize>]) -> Option<Vec<usize>> {
    let n = adj.len();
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

/// The rings of a three-ring row: end ring, middle ring, end ring (each in cyclic order), the
/// periphery and the two fusion bonds (end ring 1 with the middle, the middle with end ring 2).
struct Tri {
    cyc: Vec<usize>,
    rings: [Vec<usize>; 3],
    chords: [(usize, usize); 2],
}

fn tri(adj: &[Vec<usize>]) -> Option<Tri> {
    let n = adj.len();
    let bonds: usize = adj.iter().map(|v| v.len()).sum::<usize>() / 2;
    if bonds != n + 2 || adj.iter().any(|v| v.len() < 2 || v.len() > 3) || adj.iter().filter(|v| v.len() == 3).count() != 4 {
        return None;
    }
    let cyc = periphery(adj)?;
    let pos: Vec<usize> = {
        let mut p = vec![0; n];
        for (k, &a) in cyc.iter().enumerate() {
            p[a] = k;
        }
        p
    };
    let on_cycle = |a: usize, b: usize| (pos[a] + 1) % n == pos[b] || (pos[b] + 1) % n == pos[a];
    let mut chords = Vec::new();
    for a in 0..n {
        for &b in &adj[a] {
            if a < b && !on_cycle(a, b) {
                chords.push((a, b));
            }
        }
    }
    let [c1, c2] = chords[..] else { return None };
    // The arc of the periphery from u to v (inclusive) not holding the other chord's atoms.
    let arc = |u: usize, v: usize, other: (usize, usize)| -> Option<Vec<usize>> {
        for d in [1, n - 1] {
            let mut path = vec![u];
            let mut k = pos[u];
            loop {
                k = (k + d) % n;
                path.push(cyc[k]);
                if cyc[k] == v {
                    break;
                }
            }
            if !path[1..path.len() - 1].iter().any(|&x| x == other.0 || x == other.1) {
                return Some(path);
            }
        }
        None
    };
    let t1 = arc(c1.0, c1.1, c2)?;
    let t2 = arc(c2.0, c2.1, c1)?;
    // The middle ring: every atom not inside an end ring.
    let inner: std::collections::HashSet<usize> = t1[1..t1.len() - 1].iter().chain(t2[1..t2.len() - 1].iter()).copied().collect();
    let mid_set: Vec<usize> = (0..n).filter(|a| !inner.contains(a)).collect();
    let in_mid = |a: usize| mid_set.contains(&a);
    let mut mid = vec![mid_set[0]];
    while mid.len() < mid_set.len() {
        let last = *mid.last()?;
        let next = adj[last].iter().copied().find(|&x| in_mid(x) && !mid.contains(&x))?;
        mid.push(next);
    }
    if mid_set.iter().any(|&a| adj[a].iter().filter(|&&x| in_mid(x)).count() != 2) {
        return None;
    }
    for r in [&t1, &mid, &t2] {
        if !(5..=7).contains(&r.len()) {
            return None;
        }
    }
    Some(Tri { cyc, rings: [t1, mid, t2], chords: [c1, c2] })
}

type Numbering = (Vec<usize>, Vec<String>);

/// Every allowed peripheral numbering with its rule key, best first.
fn numberings(els: &[u8], t: &Tri) -> Vec<(Numbering, Vec<Vec<u32>>)> {
    let n = t.cyc.len();
    let fusion = |p: usize| t.chords.iter().any(|c| c.0 == p || c.1 == p);
    let cyc = &t.cyc;
    // An angular row with a six-membered middle ring starts at the bay; with a five-membered
    // middle ring the three are drawn in a row, so either side may come first
    // ("9H-pyrimido[4,5-b]indole", "dibenzo[b,d]furan").
    let bay = t.rings[1].len() == 6 && (0..n).any(|k| fusion(cyc[k]) && fusion(cyc[(k + 1) % n]));
    let mut out = Vec::new();
    for i in 0..n {
        if fusion(cyc[i]) {
            continue;
        }
        for d in [1, n - 1] {
            let back = cyc[(i + n - d) % n];
            if !fusion(back) {
                continue;
            }
            // In an end ring, next to its fusion atom (at the bay, if the row is angular).
            let end = [&t.rings[0], &t.rings[2]].into_iter().any(|r| r.contains(&cyc[i]) && r.contains(&back));
            if !end || (bay && !fusion(cyc[(i + 2 * n - 2 * d) % n])) {
                continue;
            }
            let order: Vec<usize> = (0..n).map(|k| cyc[(i + k * d) % n]).collect();
            let mut labels = Vec::new();
            let (mut count, mut letter) = (0, 0u8);
            for &p in &order {
                if fusion(p) && els[p] == C {
                    letter += 1;
                    labels.push(format!("{}{}", count, (b'a' + letter - 1) as char));
                } else {
                    count += 1;
                    letter = 0;
                    labels.push(count.to_string());
                }
            }
            let key_of = |f: &dyn Fn(usize) -> bool| -> Vec<u32> {
                let mut v: Vec<u32> = order.iter().zip(&labels).filter(|(p, _)| f(**p)).map(|(_, l)| locant_key(l)).collect();
                v.sort();
                v
            };
            let mut key = vec![key_of(&|p| els[p] != C)];
            for h in HETERO {
                key.push(key_of(&|p| els[p] == h.0));
            }
            key.push(key_of(&|p| fusion(p) && els[p] == C));
            key.push(key_of(&|p| fusion(p) && els[p] != C));
            out.push(((order, labels), key));
        }
    }
    out.sort_by(|x, y| x.1.cmp(&y.1));
    out
}

/// How senior a component is as the base, larger is more senior (P-25.3.1.3).
type Senior = (bool, i32, usize, Vec<usize>, usize, usize, Vec<usize>, std::cmp::Reverse<Vec<u32>>);

fn seniority(els: &[u8], sizes: &[usize], hetero_locs: Vec<u32>) -> Senior {
    let has_n = els.contains(&7);
    let first = HETERO.iter().position(|h| els.contains(&h.0)).map(|p| -(p as i32)).unwrap_or(-100);
    let hetero = els.iter().filter(|&&e| e != C).count();
    let kinds = HETERO.iter().filter(|h| els.contains(&h.0)).count();
    let counts: Vec<usize> = HETERO.iter().map(|h| els.iter().filter(|&&e| e == h.0).count()).collect();
    let mut sz = sizes.to_vec();
    sz.sort_by(|a, b| b.cmp(a));
    let mut locs = hetero_locs;
    locs.sort();
    (has_n, if has_n { 0 } else { first }, sizes.len(), sz, hetero, kinds, counts, std::cmp::Reverse(locs))
}

/// A named two-ring part of the system: its template and every numbering of it on the drawn
/// atoms (`map[k]` = the position of template atom k), when the template is numbered round its
/// periphery.
fn named_pair(atoms: &[usize], els: &[u8], adj: &[Vec<usize>]) -> Option<(&'static Template, Vec<Vec<usize>>)> {
    let set: Vec<usize> = atoms.to_vec();
    let nbs = |i: usize| -> Vec<usize> { adj[i].iter().copied().filter(|x| set.contains(x)).collect() };
    let (ti, maps) = hetero::match_system(&set, &|i| els[i], &nbs, false)?;
    let t = &hetero::TEMPLATES[ti];
    // Only rings and retained names are components, not fusion names ("pyrido[2,3-d]pyrimidine").
    // Nor templates with their own fixed λ or prefix ("1λ⁶,2-benzothiazine", BODIPY).
    if t.name.contains('[') || t.fixed_prefix.is_some() || t.name.contains('λ') {
        return None;
    }
    let n = t.atoms.len();
    let bonded = |a: usize, b: usize| t.bonds.iter().any(|&(x, y)| (x as usize, y as usize) == (a, b) || (x as usize, y as usize) == (b, a));
    if t.saturated || !(0..n).all(|k| bonded(k, (k + 1) % n)) {
        return None;
    }
    Some((t, maps))
}

/// The letter of the base bond between atoms `a` and `b` in a base numbered `order` (bond
/// k–k+1 is letter k), and whether `a` comes first in that direction.
fn letter(order: &[usize], a: usize, b: usize) -> Option<(usize, bool)> {
    let n = order.len();
    let (pa, pb) = (order.iter().position(|&x| x == a)?, order.iter().position(|&x| x == b)?);
    if (pa + 1) % n == pb {
        Some((pa, true))
    } else if (pb + 1) % n == pa {
        Some((pb, false))
    } else {
        None
    }
}

/// A component's numberings as maps (`map[k]` = position of its atom k) with each atom's
/// locant text: a monocycle by its own numbering, a named pair by its template.
struct Part {
    els: Vec<u8>,
    maps: Vec<Vec<usize>>,
    labels: Vec<String>,
    name: Option<&'static Template>,
}

fn mono_part(ring: &[usize], els: &[u8]) -> Part {
    let re: Vec<u8> = ring.iter().map(|&p| els[p]).collect();
    let maps = own_numberings(&re).into_iter().map(|o| o.iter().map(|&i| ring[i]).collect()).collect();
    Part { els: re, maps, labels: (1..=ring.len()).map(|k| k.to_string()).collect(), name: None }
}

fn pair_part(atoms: &[usize], els: &[u8], adj: &[Vec<usize>]) -> Option<Part> {
    let (t, maps) = named_pair(atoms, els, adj)?;
    Some(Part { els: t.atoms.iter().map(|a| a.0).collect(), maps, labels: t.atoms.iter().map(|a| a.1.to_string()).collect(), name: Some(t) })
}

/// The fusion descriptor of `att` on `base` at the fused atoms (a, b): the earliest letter,
/// then the lowest attached locants, cited in the direction of the base lettering.
/// (letter, attached locants in citation order, base map used.)
fn descriptor(base: &Part, att: &Part, a: usize, b: usize, carbo: bool) -> Option<(usize, Vec<String>)> {
    let mut best: Option<(usize, Vec<u32>, Vec<u32>, Vec<String>)> = None;
    for bo in &base.maps {
        let Some((l, a_first)) = letter(bo, a, b) else { continue };
        let tries: Vec<Vec<String>> = if carbo {
            vec![Vec::new()]
        } else {
            att.maps
                .iter()
                .filter_map(|am| {
                    let la = &att.labels[am.iter().position(|&x| x == a)?];
                    let lb = &att.labels[am.iter().position(|&x| x == b)?];
                    Some(if a_first { vec![la.clone(), lb.clone()] } else { vec![lb.clone(), la.clone()] })
                })
                .collect()
        };
        for seq in tries {
            let keys: Vec<u32> = seq.iter().map(|x| locant_key(x)).collect();
            let mut sorted = keys.clone();
            sorted.sort();
            let cand = (l, sorted, keys, seq);
            if best.as_ref().is_none_or(|x| (cand.0, &cand.1, &cand.2) < (x.0, &x.1, &x.2)) {
                best = Some(cand);
            }
        }
    }
    best.map(|b| (b.0, b.3))
}

fn letter_char(l: usize) -> char {
    (b'a' + l as u8) as char
}

fn desc_text(l: usize, seq: &[String]) -> String {
    if seq.is_empty() { format!("[{}]", letter_char(l)) } else { format!("[{}-{}]", seq.join(","), letter_char(l)) }
}

/// The fusion name of a three-ring row.
fn tri_name(els: &[u8], t: &Tri, adj: &[Vec<usize>]) -> Option<String> {
    let [r1, r2, r3] = &t.rings;
    let union = |a: &[usize], b: &[usize]| {
        let mut v = a.to_vec();
        for &x in b {
            if !v.contains(&x) {
                v.push(x);
            }
        }
        v
    };
    let carbo = |r: &[usize]| r.iter().all(|&p| els[p] == C);
    if [r1, r2, r3].iter().all(|r| carbo(r)) {
        return None;
    }
    // Candidate base components: each ring, and each named pair of neighbouring rings.
    let mut cands: Vec<(Senior, Cand)> = Vec::new();
    for (i, r) in t.rings.iter().enumerate() {
        if carbo(r) {
            continue;
        }
        let re: Vec<u8> = r.iter().map(|&p| els[p]).collect();
        ring_name(&re)?;
        let o = own_numberings(&re);
        let locs: Vec<u32> = o.first().map(|o| (0..re.len()).filter(|&k| re[o[k]] != C).map(|k| locant_key(&(k + 1).to_string())).collect()).unwrap_or_default();
        cands.push((seniority(&re, &[r.len()], locs), Cand::Mono(i)));
    }
    for (j, (a, b, rest)) in [(r1, r2, r3), (r2, r3, r1)].into_iter().enumerate() {
        let atoms = union(a, b);
        let Some(p) = pair_part(&atoms, els, adj) else { continue };
        let tname = p.name?.name;
        if benzo_name(tname) && rest.len() == 6 && carbo(rest) {
            continue;
        }
        let pe: Vec<u8> = atoms.iter().map(|&x| els[x]).collect();
        let locs: Vec<u32> = p.els.iter().zip(&p.labels).filter(|(e, _)| **e != C).map(|(_, l)| locant_key(l)).collect();
        cands.push((seniority(&pe, &[a.len(), b.len()], locs), Cand::Pair(j)));
    }
    cands.sort_by(|x, y| y.0.cmp(&x.0));
    let top = cands.first()?.0.clone();
    // Equally senior bases (two identical rings): the name with the lowest letters, then
    // locants ("pyrano[2,3-f][1]benzopyran", not "[2,3-h]").
    let mut named: Vec<(Vec<u32>, String)> = Vec::new();
    for (_, base) in cands.into_iter().filter(|c| c.0 == top) {
        if let Some(n) = tri_name_with(els, t, adj, base) {
            let key: Vec<u32> = n.split(['[', ']']).enumerate().filter(|(k, _)| k % 2 == 1).flat_map(|(_, d)| d.chars().map(|c| if c.is_ascii_lowercase() { c as u32 } else if let Some(v) = c.to_digit(10) { 200 + v } else { 300 })).collect();
            named.push((key, n));
        }
    }
    named.sort();
    named.into_iter().next().map(|x| x.1)
}

enum Cand {
    Mono(usize),
    Pair(usize),
}

fn tri_name_with(els: &[u8], t: &Tri, adj: &[Vec<usize>], base: Cand) -> Option<String> {
    let [r1, r2, r3] = &t.rings;
    let union = |a: &[usize], b: &[usize]| {
        let mut v = a.to_vec();
        for &x in b {
            if !v.contains(&x) {
                v.push(x);
            }
        }
        v
    };
    let carbo = |r: &[usize]| r.iter().all(|&p| els[p] == C);
    let [c1, c2] = t.chords;
    match base {
        Cand::Pair(j) => {
            // A named pair with the third ring fused on: "pyrimido[4,5-b]indole".
            let (pa, pb, att, chord) = if j == 0 { (r1, r2, r3, c2) } else { (r2, r3, r1, c1) };
            let bp = pair_part(&union(pa, pb), els, adj)?;
            let ap = mono_part(att, els);
            let (l, seq) = descriptor(&bp, &ap, chord.0, chord.1, carbo(att))?;
            Some(format!("{}{}{}", prefix_form(&ap.els)?, desc_text(l, &seq), cite(bp.name?.name)))
        }
        Cand::Mono(1) => {
            // The middle ring with a ring on each side: "dibenzo[b,f]oxepine".
            let bp = mono_part(r2, els);
            let (a1, a3) = (mono_part(r1, els), mono_part(r3, els));
            let (p1, p3) = (prefix_form(&a1.els)?, prefix_form(&a3.els)?);
            // The base numbering giving the lowest letters for both, then the lowest locants.
            let mut best: Option<(Vec<usize>, Vec<u32>, String)> = None;
            for bo in &bp.maps {
                let one = Part { els: bp.els.clone(), maps: vec![bo.clone()], labels: bp.labels.clone(), name: None };
                let (Some(d1), Some(d3)) = (descriptor(&one, &a1, c1.0, c1.1, carbo(r1)), descriptor(&one, &a3, c2.0, c2.1, carbo(r3))) else { continue };
                let mut ls = vec![d1.0, d3.0];
                ls.sort();
                let keys: Vec<u32> = d1.1.iter().chain(d3.1.iter()).map(|x| locant_key(x)).collect();
                let text = if p1 == p3 {
                    // Identical parts: "di" with both descriptors, the second set primed.
                    let (first, second) = if d1.0 <= d3.0 { (&d1, &d3) } else { (&d3, &d1) };
                    if first.1.is_empty() {
                        format!("di{}[{},{}]", p1, letter_char(first.0), letter_char(second.0))
                    } else {
                        let primed: Vec<String> = second.1.iter().map(|x| format!("{}′", x)).collect();
                        format!("di{}[{}-{}:{}-{}]", p1, first.1.join(","), letter_char(first.0), primed.join(","), letter_char(second.0))
                    }
                } else {
                    // Different parts in alphabetical order, each with its descriptor.
                    let alpha = |p: &str| p.chars().filter(|c| c.is_ascii_alphabetic()).collect::<String>();
                    let mut parts = [(alpha(&p1), format!("{}{}", p1, desc_text(d1.0, &d1.1))), (alpha(&p3), format!("{}{}", p3, desc_text(d3.0, &d3.1)))];
                    parts.sort();
                    format!("{}{}", parts[0].1, parts[1].1)
                };
                if best.as_ref().is_none_or(|b| (&ls, &keys) < (&b.0, &b.1)) {
                    best = Some((ls, keys, text));
                }
            }
            let (_, _, text) = best?;
            Some(format!("{}{}", text, cite(&ring_name(&bp.els)?)))
        }
        Cand::Mono(i) => {
            // An end ring with the named pair of the other two fused on: "naphtho[1,2-d][1,3]thiazole".
            let (pair_atoms, chord) = if i == 0 { (union(r2, r3), c1) } else { (union(r1, r2), c2) };
            let ap = pair_part(&pair_atoms, els, adj)?;
            let tn = ap.name?.name;
            let pre = BI_PREFIX.iter().find(|x| x.0 == tn)?.1;
            let bp = mono_part(&t.rings[i], els);
            let (l, seq) = descriptor(&bp, &ap, chord.0, chord.1, false)?;
            Some(format!("{}{}{}", pre, desc_text(l, &seq), cite(&ring_name(&bp.els)?)))
        }
    }
}

/// A drawn three-ring row named here: the template and every allowed numbering.
pub fn name_system(atoms: &[usize], el: &dyn Fn(usize) -> u8, nbs: &dyn Fn(usize) -> Vec<usize>) -> Option<(&'static Template, Vec<Vec<usize>>)> {
    let els: Vec<u8> = atoms.iter().map(|&a| el(a)).collect();
    if els.iter().any(|&e| !allowed(e)) {
        return None;
    }
    let pos = |a: usize| atoms.iter().position(|&x| x == a);
    let adj: Vec<Vec<usize>> = atoms.iter().map(|&a| nbs(a).into_iter().filter_map(pos).collect()).collect();
    let t = tri(&adj)?;
    let all = numberings(&els, &t);
    let low = all.first()?.1.clone();
    let allowed_n: Vec<&Numbering> = all.iter().filter(|x| x.1 == low).map(|x| &x.0).collect();
    let name = tri_name(&els, &t, &adj)?;
    let (order, labels) = allowed_n[0];
    let at = |p: usize| order.iter().position(|&x| x == p);
    let t_els: Vec<u8> = order.iter().map(|&p| els[p]).collect();
    let mut bonds = Vec::new();
    for (i, &p) in order.iter().enumerate() {
        for &q in &adj[p] {
            let j = at(q)?;
            if i < j {
                bonds.push((i, j));
            }
        }
    }
    let tpl = keep(name, &t_els, labels, &bonds, Vec::new(), Vec::new())?;
    let maps = allowed_n.iter().map(|(o, _)| o.iter().map(|&p| atoms[p]).collect()).collect();
    Some((tpl, maps))
}

// ---------------------------------------------------------------------------
// Reading

/// A component as read, with its numberings: (elements, bonds, maps from own numbering to
/// atoms, labels). A monocycle has all its own numberings; a named pair its template's.
struct ReadPart {
    els: Vec<u8>,
    bonds: Vec<(usize, usize)>,
    numberings: Vec<Vec<usize>>,
    labels: Vec<String>,
    carbo: bool,
}

fn read_mono(name: &str, prefix: bool) -> Option<ReadPart> {
    let els = read_component(name, prefix)?;
    let n = els.len();
    let carbo = els.iter().all(|&e| e == C);
    let numberings = if carbo {
        (0..n).flat_map(|s| [(0..n).map(|k| (s + k) % n).collect::<Vec<_>>(), (0..n).map(|k| (s + n - k) % n).collect()]).collect()
    } else {
        own_numberings(&els)
    };
    Some(ReadPart { bonds: (0..n).map(|k| (k, (k + 1) % n)).collect(), labels: (1..=n).map(|k| k.to_string()).collect(), els, numberings, carbo })
}

fn read_pair(name: &str, prefix: bool) -> Option<ReadPart> {
    let tname = if prefix { BI_PREFIX.iter().find(|x| normalized(x.1) == name)?.0.to_string() } else { name.to_string() };
    let t = hetero::TEMPLATES.iter().find(|t| normalized(&cite(t.name)) == normalized(&tname) || normalized(t.name) == normalized(&tname))?;
    let n = t.atoms.len();
    Some(ReadPart {
        els: t.atoms.iter().map(|a| a.0).collect(),
        bonds: t.bonds.iter().map(|&(a, b)| (a as usize, b as usize)).collect(),
        numberings: vec![(0..n).collect()],
        labels: t.atoms.iter().map(|a| a.1.to_string()).collect(),
        carbo: false,
    })
}

fn read_part(name: &str, prefix: bool) -> Option<ReadPart> {
    read_mono(name, prefix).or_else(|| read_pair(name, prefix))
}

/// Fuse `att` onto the system (els, bonds) at system atoms (p, q) with attached atoms (x, y).
fn fuse(els: &[u8], bonds: &[(usize, usize)], p: usize, q: usize, att: &ReadPart, x: usize, y: usize) -> Option<(Vec<u8>, Vec<(usize, usize)>)> {
    if els[p] != att.els[x] || els[q] != att.els[y] {
        return None;
    }
    let bonded = |bs: &[(usize, usize)], a: usize, b: usize| bs.iter().any(|&(u, v)| (u, v) == (a, b) || (u, v) == (b, a));
    if !bonded(bonds, p, q) || !bonded(&att.bonds, x, y) {
        return None;
    }
    let mut map = vec![usize::MAX; att.els.len()];
    map[x] = p;
    map[y] = q;
    let mut e = els.to_vec();
    for (k, &el) in att.els.iter().enumerate() {
        if map[k] == usize::MAX {
            e.push(el);
            map[k] = e.len() - 1;
        }
    }
    let mut b = bonds.to_vec();
    for &(u, v) in &att.bonds {
        let (mu, mv) = (map[u], map[v]);
        if !bonded(&b, mu, mv) {
            b.push((mu, mv));
        }
    }
    Some((e, b))
}

/// The base bond for a letter, in each numbering of the base: (atom at k, atom at k+1).
fn base_bonds(base: &ReadPart, letter: usize) -> Vec<(usize, usize)> {
    base.numberings
        .iter()
        .filter_map(|o| {
            let n = o.len();
            (letter < n).then(|| (o[letter], o[(letter + 1) % n]))
        })
        .collect()
}

/// The attached atoms named by locants (x, y), in each numbering of the part; every
/// neighbouring pair for a carbocycle given without locants.
fn att_atoms(att: &ReadPart, locs: Option<(&str, &str)>) -> Vec<(usize, usize)> {
    match locs {
        Some((a, b)) => att
            .numberings
            .iter()
            .filter_map(|o| {
                let at = |l: &str| att.labels.iter().position(|x| x == l).map(|k| o[k]);
                Some((at(a)?, at(b)?))
            })
            .collect(),
        None => att.bonds.iter().flat_map(|&(u, v)| [(u, v), (v, u)]).collect(),
    }
}

/// A descriptor's contents: "4,5-b" → (b, ("4","5")); "b" → (b, none).
fn parse_desc(d: &str) -> Option<(usize, Option<(&str, &str)>)> {
    let (locs, l) = match d.rsplit_once('-') {
        Some((x, y)) => (Some(x), y),
        None => (None, d),
    };
    if l.len() != 1 || !l.as_bytes()[0].is_ascii_lowercase() {
        return None;
    }
    let letter = (l.as_bytes()[0] - b'a') as usize;
    let locs = match locs {
        Some(x) => {
            let (a, b) = x.split_once(',')?;
            Some((a.trim_end_matches('\''), b.trim_end_matches('\'')))
        }
        None => None,
    };
    Some((letter, locs))
}

/// Build every system a list of attachments onto a base can mean and keep the one named so.
fn assemble(base: &ReadPart, atts: &[(ReadPart, usize, Option<(String, String)>)], text: &str) -> Option<&'static Template> {
    fn rec(els: Vec<u8>, bonds: Vec<(usize, usize)>, base: &ReadPart, atts: &[(ReadPart, usize, Option<(String, String)>)], k: usize, text: &str, tries: &mut usize) -> Option<&'static Template> {
        *tries += 1;
        if *tries > 4000 {
            return None;
        }
        if k == atts.len() {
            return named_as(&els, &bonds, text);
        }
        let (att, letter, locs) = &atts[k];
        for (p, q) in base_bonds(base, *letter) {
            for (x, y) in att_atoms(att, locs.as_ref().map(|(a, b)| (a.as_str(), b.as_str()))) {
                if let Some((e, b)) = fuse(&els, &bonds, p, q, att, x, y) {
                    if let Some(t) = rec(e, b, base, atts, k + 1, text, tries) {
                        return Some(t);
                    }
                }
            }
        }
        None
    }
    let mut tries = 0;
    rec(base.els.clone(), base.bonds.clone(), base, atts, 0, text, &mut tries)
}

/// A three-ring fusion name as the system it stands for ("pyrimido(4,5-b)indole",
/// "dibenzo(b,f)oxepine", "furo(3,2-b)thieno(2,3-e)pyridine"), read with ( ) for [ ].
pub fn construct(text: &str) -> Option<&'static Template> {
    // The descriptors: brackets holding a letter.
    let mut descs: Vec<(usize, usize)> = Vec::new();
    let b = text.as_bytes();
    let mut i = 0;
    while i < b.len() {
        if b[i] == b'(' {
            let close = i + text[i..].find(')')?;
            let inner = &text[i + 1..close];
            let ok = inner.split(':').all(|d| parse_desc(d).is_some()) || (inner.split(',').all(|l| l.len() == 1 && l.as_bytes()[0].is_ascii_lowercase()) && !inner.is_empty());
            if ok {
                descs.push((i, close));
            }
            i = close + 1;
        } else {
            i += 1;
        }
    }
    if descs.is_empty() || descs.len() > 2 {
        return None;
    }
    let base_text = &text[descs.last()?.1 + 1..];
    let base = read_part(base_text, false)?;
    let mut atts: Vec<(ReadPart, usize, Option<(String, String)>)> = Vec::new();
    let mut from = 0;
    for &(o, c) in &descs {
        let pre = &text[from..o];
        let inner = &text[o + 1..c];
        from = c + 1;
        // "di…" with two descriptors or two letters: the same part twice.
        if let Some(one) = pre.strip_prefix("di").filter(|_| inner.contains(':') || inner.contains(',') && !inner.contains('-')) {
            let parts: Vec<(usize, Option<(String, String)>)> = if inner.contains(':') {
                inner.split(':').map(|d| parse_desc(d).map(|(l, x)| (l, x.map(|(a, b)| (a.to_string(), b.to_string()))))).collect::<Option<_>>()?
            } else {
                inner.split(',').map(|l| ((l.as_bytes()[0] - b'a') as usize, None)).collect()
            };
            for (l, x) in parts {
                atts.push((read_part(one, true)?, l, x));
            }
            continue;
        }
        let (l, x) = parse_desc(inner)?;
        let part = read_part(pre, true)?;
        if x.is_none() && !part.carbo {
            return None;
        }
        atts.push((part, l, x.map(|(a, b)| (a.to_string(), b.to_string()))));
    }
    let rings = |p: &ReadPart| if p.labels.iter().any(|l| l.ends_with('a')) { 2 } else { 1 };
    if rings(&base) + atts.iter().map(|a| rings(&a.0)).sum::<usize>() != 3 {
        return None;
    }
    assemble(&base, &atts, text)
}
