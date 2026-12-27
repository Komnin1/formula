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

use crate::fused::{allowed, cite, named_any, named_as, normalized, own_numberings, prefix_form, read_component, ring_name};
use crate::hetero::{self, locant_key, Template};
use crate::spirofused::{keep, HETERO};

const C: u8 = 6;

/// Prefix forms of named two-ring systems (P-25.3.2.2.2).
pub(crate) const BI_PREFIX: &[(&str, &str)] = &[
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
    ("phosphindole", "phosphindolo"),
    ("indazole", "indazolo"),
    ("purine", "purino"),
    ("benzimidazole", "benzimidazo"),
    ("indene", "indeno"),
    ("azulene", "azuleno"),
    ("pentalene", "pentaleno"),
    ("indolizine", "indolizino"),
    ("1-benzofuran", "[1]benzofuro"),
    ("2-benzofuran", "[2]benzofuro"),
    ("1-benzothiophene", "[1]benzothieno"),
    ("1,3-benzothiazole", "[1,3]benzothiazolo"),
    ("1,3-benzoxazole", "[1,3]benzoxazolo"),
    ("1,2-benzoxazole", "[1,2]benzoxazolo"),
    ("1,2-benzothiazole", "[1,2]benzothiazolo"),
    ("2,1-benzoxazole", "[2,1]benzoxazolo"),
    ("2,1-benzothiazole", "[2,1]benzothiazolo"),
    ("2-benzothiophene", "[2]benzothieno"),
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
pub(crate) fn benzo_name(name: &str) -> bool {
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
        if !(3..=24).contains(&r.len()) {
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
    // A larger middle ring is drawn in one of its permitted shapes (P-25.3.2.3.1), and the
    // drawing says where the numbering starts: the ring at the upper right, then the long side
    // of the middle ring ("4H-[1,2,4]triazolo[4,3-a][1,4]benzodiazepine").
    let drawn = (t.rings[1].len() > 6).then(|| crate::fusedn::shape_starts(&crate::fusedn::Cata { cyc: cyc.clone(), chords: t.chords.to_vec(), rings: t.rings.to_vec(), interior: Vec::new() })).flatten();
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
            if drawn.as_ref().is_some_and(|ok| !ok.contains(&(cyc[i], d == 1))) {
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
pub(crate) type Senior = (bool, i32, usize, Vec<usize>, usize, usize, Vec<usize>, (usize, i32), std::cmp::Reverse<Vec<u32>>);

/// The hydrocarbon parent components in decreasing order of seniority (P-25.8.2): the place of
/// one of the same rings as another is settled by its orientation, which this list records.
const HYDROCARBONS: [&str; 48] = [
    "ovalene", "octaphenylene", "tetranaphthylene", "nonacene", "nonaphene", "nonahelicene", "octacene", "octaphene", "pyranthrene", "octahelicene", "hexaphenylene", "heptacene", "heptaphene",
    "trinaphthylene", "coronene", "heptahelicene", "rubicene", "hexacene", "hexaphene", "hexahelicene", "tetraphenylene", "pentacene", "pentaphene", "perylene", "picene", "pleiadene", "tetracene",
    "tetraphene", "chrysene", "pyrene", "triphenylene", "aceanthrylene", "acephenanthrylene", "fluoranthene", "anthracene", "phenanthrene", "phenalene", "fluorene", "acenaphthylene", "biphenylene",
    "s-indacene", "as-indacene", "heptalene", "azulene", "naphthalene", "indene", "pentalene", "benzene",
];

/// A component's seniority with its orientation counted in: `row` is the number of its rings in a
/// horizontal row (P-25.3.1.3 (g)), `name` its retained name, for the list of hydrocarbons.
pub(crate) fn seniority_oriented(els: &[u8], sizes: &[usize], hetero_locs: Vec<(u8, u32)>, row: usize, name: &str) -> Senior {
    let mut s = seniority(els, sizes, hetero_locs);
    let bare = name.rsplit("H-").next().unwrap_or(name);
    let rank = HYDROCARBONS.iter().position(|h| *h == bare).map(|p| -(p as i32)).unwrap_or(-100);
    s.7 = (row, rank);
    s
}

/// `hetero_locs`: the heteroatoms with their locants.
pub(crate) fn seniority(els: &[u8], sizes: &[usize], hetero_locs: Vec<(u8, u32)>) -> Senior {
    let has_n = els.contains(&7);
    let first = HETERO.iter().position(|h| els.contains(&h.0)).map(|p| -(p as i32)).unwrap_or(-100);
    let hetero = els.iter().filter(|&&e| e != C).count();
    let kinds = HETERO.iter().filter(|h| els.contains(&h.0)).count();
    let counts: Vec<usize> = HETERO.iter().map(|h| els.iter().filter(|&&e| e == h.0).count()).collect();
    let mut sz = sizes.to_vec();
    sz.sort_by(|a, b| b.cmp(a));
    // The locants of the heteroatoms together, then in the order of the heteroatoms:
    // 1,2,3-oxathiazole before 1,3,2-oxathiazole (P-25.3.2.4 (h), (i)).
    let mut locs: Vec<u32> = hetero_locs.iter().map(|x| x.1).collect();
    locs.sort();
    for h in HETERO {
        let mut each: Vec<u32> = hetero_locs.iter().filter(|x| x.0 == h.0).map(|x| x.1).collect();
        each.sort();
        locs.extend(each);
    }
    (has_n, if has_n { 0 } else { first }, sizes.len(), sz, hetero, kinds, counts, (0, 0), std::cmp::Reverse(locs))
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
    if t.saturated || !(t.name == "purine" || (0..n).all(|k| bonded(k, (k + 1) % n))) {
        return None;
    }
    Some((t, maps))
}

/// The letter of the base bond between atoms `a` and `b` in a base numbered `order` (bond
/// k–k+1 is letter k), and whether `a` comes first in that direction.
pub(crate) fn letter(order: &[usize], a: usize, b: usize) -> Option<(usize, bool)> {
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
#[derive(Clone)]
pub(crate) struct Part {
    pub els: Vec<u8>,
    pub maps: Vec<Vec<usize>>,
    pub labels: Vec<String>,
    pub name: Option<&'static Template>,
}

/// The atoms of purine in the order they stand round its periphery, 1, 2, 3, 4, 9, 8, 7, 5, 6:
/// its sides are lettered in that order ("pyrido[2,1-f]purine" is fused at N-7 and C-8).
const PURINE_ROUND: [usize; 9] = [0, 1, 2, 3, 8, 7, 6, 4, 5];

pub(crate) fn mono_part(ring: &[usize], els: &[u8]) -> Part {
    let re: Vec<u8> = ring.iter().map(|&p| els[p]).collect();
    let maps = own_numberings(&re).into_iter().map(|o| o.iter().map(|&i| ring[i]).collect()).collect();
    Part { els: re, maps, labels: (1..=ring.len()).map(|k| k.to_string()).collect(), name: None }
}

pub(crate) fn pair_part(atoms: &[usize], els: &[u8], adj: &[Vec<usize>]) -> Option<Part> {
    let (t, maps) = named_pair(atoms, els, adj)?;
    if t.name == "purine" {
        // Its numbering does not follow its periphery, which the letters do.
        let maps = maps.iter().map(|m| PURINE_ROUND.iter().map(|&k| m[k]).collect()).collect();
        return Some(Part { els: PURINE_ROUND.iter().map(|&k| t.atoms[k].0).collect(), maps, labels: PURINE_ROUND.iter().map(|&k| t.atoms[k].1.to_string()).collect(), name: Some(t) });
    }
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

pub(crate) fn desc_text(l: usize, seq: &[String]) -> String {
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
    // All-carbon systems that the book keeps a name for — anthracene, phenanthrene, fluorene,
    // acenaphthylene — are held as templates and never reach this point. The rest are named
    // here, on their largest ring as an annulene ("dibenzo[a,d][7]annulene") or on a pair of
    // rings that has a name of its own ("1H-cyclopenta[b]naphthalene").
    // Candidate base components: each ring, and each named pair of neighbouring rings.
    let mut cands: Vec<(Senior, Cand)> = Vec::new();
    for (i, r) in t.rings.iter().enumerate() {
        if carbo(r) && r.len() < 7 {
            continue;
        }
        let re: Vec<u8> = r.iter().map(|&p| els[p]).collect();
        ring_name(&re)?;
        let o = own_numberings(&re);
        let locs: Vec<(u8, u32)> = o.first().map(|o| (0..re.len()).filter(|&k| re[o[k]] != C).map(|k| (re[o[k]], locant_key(&(k + 1).to_string()))).collect()).unwrap_or_default();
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
        let locs: Vec<(u8, u32)> = p.els.iter().zip(&p.labels).filter(|(e, _)| **e != C).map(|(e, l)| (*e, locant_key(l))).collect();
        cands.push((seniority(&pe, &[a.len(), b.len()], locs), Cand::Pair(j)));
    }
    cands.sort_by(|x, y| y.0.cmp(&x.0));
    let top = cands.first()?.0.clone();
    // A component attached to two identical components is named on both of them, the middle ring
    // becoming the attached one (P-25.3.2.4): "benzo[1,2-b:4,5-c′]difuran". The nitrogen and
    // heteroatom rules still choose the base, so "difuro[3,2-b:3′,4′-e]pyridine" keeps its
    // pyridine.
    if ring_name(&r1.iter().map(|&p| els[p]).collect::<Vec<_>>()) == ring_name(&r3.iter().map(|&p| els[p]).collect::<Vec<_>>()) && (!carbo(r1) || (r1.len() >= 7 && carbo(r2))) {
        let one_of = |r: &Vec<usize>| {
            let e: Vec<u8> = r.iter().map(|&p| els[p]).collect();
            seniority(&e, &[r.len()], Vec::new())
        };
        // The end rings serve as the base only where one of them is at least as senior as the
        // middle ring: "dipyrido[1,2-a:2′,1′-c]pyrazine" keeps the pyrazine, which holds more
        // nitrogen than either pyridine.
        if one_of(r1) >= one_of(r2) {
            if let Some(n) = multi_name(els, t, adj) {
                return Some(n);
            }
        }
    }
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

thread_local! {
    // Set while a structure is named again without the names of a row of rings that share a
    // nitrogen atom.
    pub(crate) static SHARED_N_OFF: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// A row named on an end ring, with the middle ring attached to it and the far ring attached to
/// the middle (P-25.3.3.1.2): "cyclopenta[4,5]pyrrolo[2,3-c]pyridine",
/// "furo[3′,2′:5,6]pyrido[3,4-a]carbazole". The far component's own locants come first, primed,
/// then the locants of the middle component where it sits; a carbocyclic far component, having
/// no locants of its own to cite, leaves them out.
fn series_name(els: &[u8], t: &Tri, adj: &[Vec<usize>], i: usize) -> Option<String> {
    let [r1, r2, r3] = &t.rings;
    let [c1, c2] = t.chords;
    let _ = adj;
    if i == 1 || SHARED_N_OFF.with(|c| c.get()) && [c1.0, c1.1, c2.0, c2.1].iter().any(|&p| els[p] != C) {
        return None;
    }
    let (base_ring, mid_chord, far_ring, far_chord) = if i == 0 { (r1, c1, r3, c2) } else { (r3, c2, r1, c1) };
    let base = mono_part(base_ring, els);
    let mid = mono_part(r2, els);
    let far = mono_part(far_ring, els);
    let far_carbo = far.els.iter().all(|&e| e == C);
    let mut best: Option<((usize, Vec<u32>, Vec<u32>, Vec<u32>), String)> = None;
    for mm in &mid.maps {
        let one = Part { els: mid.els.clone(), maps: vec![mm.clone()], labels: mid.labels.clone(), name: None };
        let Some((l, seq)) = descriptor(&base, &one, mid_chord.0, mid_chord.1, false) else { continue };
        let (Some(ha), Some(hb)) = (mm.iter().position(|&x| x == far_chord.0), mm.iter().position(|&x| x == far_chord.1)) else { continue };
        // The middle component's own locants where the far ring sits, the lower cited first.
        let ((hl, ha_atom), (hr, hb_atom)) = if locant_key(&mid.labels[ha]) <= locant_key(&mid.labels[hb]) {
            ((mid.labels[ha].clone(), far_chord.0), (mid.labels[hb].clone(), far_chord.1))
        } else {
            ((mid.labels[hb].clone(), far_chord.1), (mid.labels[ha].clone(), far_chord.0))
        };
        // The far component's own locants, in the order its atoms meet the middle's.
        let mut far_best: Option<(Vec<u32>, Vec<u32>, Vec<String>)> = None;
        if far_carbo {
            far_best = Some((Vec::new(), Vec::new(), Vec::new()));
        } else {
            for fm in &far.maps {
                let (Some(pa), Some(pb)) = (fm.iter().position(|&x| x == ha_atom), fm.iter().position(|&x| x == hb_atom)) else { continue };
                let cited = vec![far.labels[pa].clone(), far.labels[pb].clone()];
                let keys: Vec<u32> = cited.iter().map(|x| locant_key(x)).collect();
                let mut sorted = keys.clone();
                sorted.sort();
                if far_best.as_ref().is_none_or(|b: &(Vec<u32>, Vec<u32>, Vec<String>)| (&sorted, &keys) < (&b.0, &b.1)) {
                    far_best = Some((sorted, keys, cited));
                }
            }
        }
        let (_, _, far_cited) = far_best?;
        let host = format!("{},{}", hl, hr);
        let inner = if far_cited.is_empty() {
            host.clone()
        } else {
            format!("{}\u{2032},{}\u{2032}:{}", far_cited[0], far_cited[1], host)
        };
        let text = format!(
            "{}[{}]{}{}{}",
            prefix_form(&far.els)?,
            inner,
            prefix_form(&mid.els)?,
            desc_text(l, &seq),
            cite(&ring_name(&base.els)?)
        );
        let key = (
            l,
            seq.iter().map(|x| locant_key(x)).collect::<Vec<_>>(),
            vec![locant_key(&hl), locant_key(&hr)],
            far_cited.iter().map(|x| locant_key(x)).collect::<Vec<_>>(),
        );
        if best.as_ref().is_none_or(|b| key < b.0) {
            best = Some((key, text));
        }
    }
    best.map(|b| b.1)
}

/// A multiparent name: the two end rings are the base components and the middle ring is attached
/// to both (P-25.3.2.4). The letters of the second base component are primed, and the attached
/// component's own locants are cited before each letter, in the direction of that base's
/// lettering: "benzo[1,2-b:4,5-c′]difuran", "furo[3,2-b:4,5-b′]difuran".
fn multi_name(els: &[u8], t: &Tri, adj: &[Vec<usize>]) -> Option<String> {
    let [r1, r2, r3] = &t.rings;
    let [c1, c2] = t.chords;
    let _ = adj;
    let mid = mono_part(r2, els);
    let (u1, u3) = (mono_part(r1, els), mono_part(r3, els));
    let keys = |d: &(usize, Vec<String>)| (d.0, d.1.iter().map(|x| locant_key(x)).collect::<Vec<u32>>());
    // One numbering of the attached component serves both of its bonds, so the two descriptors
    // are worked out together: the lowest letters, then the lowest locants as they are cited.
    let mut best: Option<((usize, usize, Vec<u32>, Vec<u32>), String)> = None;
    for mm in &mid.maps {
        let one = Part { els: mid.els.clone(), maps: vec![mm.clone()], labels: mid.labels.clone(), name: None };
        let (Some(d1), Some(d3)) = (descriptor(&u1, &one, c1.0, c1.1, false), descriptor(&u3, &one, c2.0, c2.1, false)) else { continue };
        let (first, second) = if keys(&d1) <= keys(&d3) { (&d1, &d3) } else { (&d3, &d1) };
        let unit = cite(&ring_name(&u1.els)?);
        // An annulene has no letters to cite: "benzo[1,2:4,5]di[7]annulene". A name that opens
        // with locants goes in parentheses after "bis": "bis([1,2,5]oxadiazole)" (P-25.3.7.1).
        let annulene = unit.ends_with("annulene");
        let (first, second) = if annulene && keys(&d1).1 > keys(&d3).1 { (&d3, &d1) } else { (first, second) };
        let key = if annulene { (0, 0, keys(first).1, keys(second).1) } else { (first.0, second.0, keys(first).1, keys(second).1) };
        let text = if annulene {
            format!("{}[{}:{}]di{}", prefix_form(&mid.els)?, first.1.join(","), second.1.join(","), unit)
        } else {
            format!(
                "{}[{}-{}:{}-{}\u{2032}]{}",
                prefix_form(&mid.els)?,
                first.1.join(","),
                letter_char(first.0),
                second.1.join(","),
                letter_char(second.0),
                if unit.starts_with('[') { format!("bis({})", unit) } else { format!("di{}", unit) }
            )
        };
        if best.as_ref().is_none_or(|b| key < b.0) {
            best = Some((key, text));
        }
    }
    best.map(|b| b.1)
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
            let mut best: Option<(Vec<usize>, Vec<usize>, Vec<u32>, String)> = None;
            for bo in &bp.maps {
                let one = Part { els: bp.els.clone(), maps: vec![bo.clone()], labels: bp.labels.clone(), name: None };
                let (Some(d1), Some(d3)) = (descriptor(&one, &a1, c1.0, c1.1, carbo(r1)), descriptor(&one, &a3, c2.0, c2.1, carbo(r3))) else { continue };
                let mut ls = vec![d1.0, d3.0];
                ls.sort();
                // The lower letter goes to the prefix cited first, which for unlike prefixes is
                // the alphabetically first one ("furo[3,4-b]thieno[2,3-e]pyrazine").
                let alpha0 = |p: &str| p.chars().filter(|c| c.is_ascii_alphabetic()).collect::<String>();
                let cited = match alpha0(&p1).cmp(&alpha0(&p3)) {
                    std::cmp::Ordering::Equal => ls.clone(),
                    std::cmp::Ordering::Less => vec![d1.0, d3.0],
                    std::cmp::Ordering::Greater => vec![d3.0, d1.0],
                };
                // The locants are compared in the order the components are cited, the lower
                // letter first, not in the order the rings happen to lie in
                // ("difuro[3,2-b:3′,4′-e]pyridine").
                let (low, high) = if d1.0 <= d3.0 { (&d1, &d3) } else { (&d3, &d1) };
                let keys: Vec<u32> = low.1.iter().chain(high.1.iter()).map(|x| locant_key(x)).collect();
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
                if best.as_ref().is_none_or(|b| (&ls, &cited, &keys) < (&b.0, &b.1, &b.2)) {
                    best = Some((ls, cited, keys, text));
                }
            }
            let (_, _, _, text) = best?;
            Some(format!("{}{}", text, cite(&ring_name(&bp.els)?)))
        }
        Cand::Mono(i) => {
            // An end ring with the named pair of the other two fused on: "naphtho[1,2-d][1,3]thiazole".
            let (pair_atoms, chord) = if i == 0 { (union(r2, r3), c1) } else { (union(r1, r2), c2) };
            let named_pair = (|| {
                let ap = pair_part(&pair_atoms, els, adj)?;
                let tn = ap.name?.name;
                let pre = BI_PREFIX.iter().find(|x| x.0 == tn)?.1;
                let bp = mono_part(&t.rings[i], els);
                let (l, seq) = descriptor(&bp, &ap, chord.0, chord.1, false)?;
                Some(format!("{}{}{}", pre, desc_text(l, &seq), cite(&ring_name(&bp.els)?)))
            })();
            // Failing a name for the two of them together, the middle ring is attached to the
            // base and the far ring to the middle (P-25.3.3.1.2).
            named_pair.or_else(|| series_name(els, t, adj, i))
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
    let Some(t) = tri(&adj) else {
        return crate::fusedn::name_system(atoms, el, nbs);
    };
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
#[derive(Clone)]
pub(crate) struct ReadPart {
    pub els: Vec<u8>,
    pub bonds: Vec<(usize, usize)>,
    pub numberings: Vec<Vec<usize>>,
    pub labels: Vec<String>,
    pub carbo: bool,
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

/// The templates by their names as a reader sees them (each as cited in a fusion name and as it
/// stands; the first of two that share a name), and the names behind the fusion prefixes. A
/// name being read asks for hundreds of its pieces, so the comparison is made once for all.
fn by_name() -> &'static (std::collections::HashMap<String, &'static Template>, std::collections::HashMap<String, &'static str>) {
    static INDEX: std::sync::OnceLock<(std::collections::HashMap<String, &'static Template>, std::collections::HashMap<String, &'static str>)> = std::sync::OnceLock::new();
    INDEX.get_or_init(|| {
        let mut names = std::collections::HashMap::new();
        for t in hetero::TEMPLATES.iter() {
            for n in [normalized(&cite(t.name)), normalized(t.name)] {
                names.entry(n).or_insert(t);
            }
        }
        let mut prefixes = std::collections::HashMap::new();
        for x in BI_PREFIX.iter() {
            prefixes.entry(normalized(x.1)).or_insert(x.0);
        }
        (names, prefixes)
    })
}

fn read_pair(name: &str, prefix: bool) -> Option<ReadPart> {
    let (names, prefixes) = by_name();
    // (The pieces of a name being read are written as the index is.)
    let plain = !name.chars().any(|c| c.is_uppercase() || matches!(c, '[' | ']' | '{' | '}' | '′'));
    let t = *match (prefix, plain) {
        (true, _) => names.get(&normalized(prefixes.get(name)?))?,
        (false, true) => names.get(name)?,
        (false, false) => names.get(&normalized(name))?,
    };
    let n = t.atoms.len();
    let round: Vec<usize> = if t.name == "purine" { PURINE_ROUND.to_vec() } else { (0..n).collect() };
    Some(ReadPart {
        els: t.atoms.iter().map(|a| a.0).collect(),
        bonds: t.bonds.iter().map(|&(a, b)| (a as usize, b as usize)).collect(),
        labels: round.iter().map(|&k| t.atoms[k].1.to_string()).collect(),
        numberings: vec![round],
        carbo: false,
    })
}

/// "(1,5)benzodiazepine" as the base of a fusion name: a benzo heterocycle counts as one
/// component (P-25.2.2.4), whether or not it is one Formula keeps.
fn read_benzo(name: &str) -> Option<ReadPart> {
    let (locs, word) = name.trim_start_matches('-').strip_prefix('(')?.split_once(')')?;
    let stem = word.strip_prefix("benzo").filter(|x| !x.starts_with('(')).or_else(|| word.strip_prefix("benz"))?;
    let t = crate::fused::construct_benzo(locs, stem, &format!("{locs}-{word}"))?;
    let n = t.atoms.len();
    Some(ReadPart {
        els: t.atoms.iter().map(|a| a.0).collect(),
        bonds: t.bonds.iter().map(|&(a, b)| (a as usize, b as usize)).collect(),
        numberings: vec![(0..n).collect()],
        labels: t.atoms.iter().map(|a| a.1.to_string()).collect(),
        carbo: false,
    })
}

pub(crate) fn read_part(name: &str, prefix: bool) -> Option<ReadPart> {
    read_mono(name, prefix).or_else(|| read_pair(name, prefix)).or_else(|| if prefix { None } else { read_benzo(name) })
}

/// Fuse `att` onto the system (els, bonds) at system atoms (p, q) with attached atoms (x, y).
pub(crate) fn fuse(els: &[u8], bonds: &[(usize, usize)], p: usize, q: usize, att: &ReadPart, x: usize, y: usize) -> Option<(Vec<u8>, Vec<(usize, usize)>)> {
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
pub(crate) fn base_bonds(base: &ReadPart, letter: usize) -> Vec<(usize, usize)> {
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
pub(crate) fn att_atoms(att: &ReadPart, locs: Option<(&str, &str)>) -> Vec<(usize, usize)> {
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
pub(crate) fn parse_desc(d: &str) -> Option<(usize, Option<(&str, &str)>)> {
    let (locs, l) = match d.rsplit_once('-') {
        Some((x, y)) => (Some(x), y),
        None => (None, d),
    };
    // The letter of a base component cited more than once carries a prime ("4,5-c′").
    let l = l.trim_end_matches('\'');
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
            // An empty text asks for the system itself, whatever Formula would name it.
            return if text.is_empty() { named_any(&els, &bonds) } else { named_as(&els, &bonds, text) };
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
/// A multiparent name as the system it stands for: "benzo(1,2-b:4,5-c')difuran" is the middle
/// component with one of the two base components fused at each of the bonds its locants give.
fn construct_multi(text: &str) -> Option<&'static Template> {
    // The descriptor bracket: the one holding two "locants-letter" parts.
    let b = text.as_bytes();
    let (mut found, mut i) = (None, 0);
    while i < b.len() {
        if b[i] == b'(' {
            let close = i + text[i..].find(')')?;
            let inner = &text[i + 1..close];
            let parts: Vec<&str> = inner.split(':').collect();
            let plain = |d: &str| d.split_once(',').is_some_and(|(a, b)| !a.is_empty() && !b.is_empty() && a.bytes().chain(b.bytes()).all(|c| c.is_ascii_digit()));
            if parts.len() == 2 && (parts.iter().all(|d| parse_desc(d).is_some_and(|(_, x)| x.is_some())) || (parts.iter().all(|d| plain(d)) && text[close + 1..].ends_with("annulene"))) {
                if found.is_some() {
                    return None;
                }
                found = Some((i, close));
            }
            i = close + 1;
        } else {
            i += 1;
        }
    }
    let (open, close) = found?;
    let after = &text[close + 1..];
    let unit = read_part(after.strip_prefix("bis(").and_then(|x| x.strip_suffix(')')).or_else(|| after.strip_prefix("di"))?, false)?;
    let att = read_part(&text[..open], true)?;
    let mut parts: Vec<(Option<usize>, String, String)> = Vec::new();
    for d in text[open + 1..close].split(':') {
        match parse_desc(d) {
            Some((l, locs)) => {
                let (a, b) = locs?;
                parts.push((Some(l), a.to_string(), b.to_string()));
            }
            None => {
                let (a, b) = d.split_once(',')?;
                parts.push((None, a.to_string(), b.to_string()));
            }
        }
    }
    let [p1, p2] = &parts[..] else { return None };
    // The bonds of the base a descriptor names: the one its letter stands for, or any bond of an
    // annulene, which is cited without letters.
    let base_bonds = |unit: &ReadPart, l: Option<usize>| match l {
        Some(l) => base_bonds(unit, l),
        None => unit.bonds.clone(),
    };
    for o in &att.numberings {
        let at = |l: &str| att.labels.iter().position(|x| x == l).map(|k| o[k]);
        let (Some(x1), Some(y1), Some(x2), Some(y2)) = (at(&p1.1), at(&p1.2), at(&p2.1), at(&p2.2)) else { continue };
        for (u1a, u1b) in base_bonds(&unit, p1.0) {
            for first in [(u1a, u1b), (u1b, u1a)] {
                let Some((e, bo)) = fuse(&att.els, &att.bonds, x1, y1, &unit, first.0, first.1) else { continue };
                for (u2a, u2b) in base_bonds(&unit, p2.0) {
                    for second in [(u2a, u2b), (u2b, u2a)] {
                        let Some((e2, b2)) = fuse(&e, &bo, x2, y2, &unit, second.0, second.1) else { continue };
                        if let Some(t) = named_as(&e2, &b2, text).or_else(|| named_any(&e2, &b2)) {
                            return Some(t);
                        }
                    }
                }
            }
        }
    }
    None
}

/// A name whose far component is attached to the middle one rather than to the base, as the
/// system it stands for: "cyclopenta(4,5)pyrrolo(2,3-c)pyridine", "furo(3',2':5,6)pyrido(3,4-a)-
/// carbazole". The first descriptor holds the far component's own locants, primed, and then the
/// locants of the middle component where it sits.
fn construct_series(text: &str) -> Option<&'static Template> {
    let b = text.as_bytes();
    let mut brackets: Vec<(usize, usize)> = Vec::new();
    let mut i = 0;
    while i < b.len() {
        if b[i] == b'(' {
            let close = i + text[i..].find(')')?;
            brackets.push((i, close));
            i = close + 1;
        } else {
            i += 1;
        }
    }
    // The two descriptors are a neighbouring pair of brackets; the others belong to the component
    // names themselves ("benzo[3,4]cyclohepta[1,2-d][1,2,3]triazole").
    for k in 0..brackets.len().saturating_sub(1) {
        let (o1, c1) = brackets[k];
        // (Or with the heteroatoms of the middle component between them:
        // "benzo[5,6][1,2]thiazino[3,2-c][1,4]oxazepine".)
        let next = if brackets[k + 1].0 == c1 + 1 { k + 2 } else { k + 1 };
        for at in [k + 1, next] {
            let Some(&(o2, c2)) = brackets.get(at) else { continue };
            if let Some(t) = series_at(text, o1, c1, o2, c2) {
                return Some(t);
            }
        }
    }
    None
}

fn series_at(text: &str, o1: usize, c1: usize, o2: usize, c2: usize) -> Option<&'static Template> {
    let (letter, Some((ml, mr))) = parse_desc(&text[o2 + 1..c2])? else { return None };
    // The first descriptor: the far component's own locants, then the middle's.
    let inner = &text[o1 + 1..c1];
    let (far_locs, host) = match inner.split_once(':') {
        Some((f, h)) => {
            let (fa, fb) = f.split_once(',')?;
            (Some((fa.trim_end_matches('\'').to_string(), fb.trim_end_matches('\'').to_string())), h)
        }
        None => (None, inner),
    };
    let (ha, hb) = host.split_once(',')?;
    let far = read_part(&text[..o1], true)?;
    let mid = read_part(&text[c1 + 1..o2], true)?;
    let base = read_part(&text[c2 + 1..], false)?;
    let at = |p: &ReadPart, o: &[usize], l: &str| p.labels.iter().position(|x| x == l).map(|k| o[k]);
    for mo in &mid.numberings {
        let (Some(x1), Some(y1)) = (at(&mid, mo, ha), at(&mid, mo, hb)) else { continue };
        let (Some(mx), Some(my)) = (at(&mid, mo, ml), at(&mid, mo, mr)) else { continue };
        let far_bonds: Vec<(usize, usize)> = match &far_locs {
            Some((fa, fb)) => far
                .numberings
                .iter()
                .filter_map(|fo| Some((at(&far, fo, fa)?, at(&far, fo, fb)?)))
                .collect(),
            None => far.bonds.iter().flat_map(|&(u, v)| [(u, v), (v, u)]).collect(),
        };
        for (fx, fy) in far_bonds {
            let Some((els, bonds)) = fuse(&mid.els, &mid.bonds, x1, y1, &far, fx, fy) else { continue };
            let joined = ReadPart { els, bonds, numberings: Vec::new(), labels: Vec::new(), carbo: false };
            for (p, q) in base_bonds(&base, letter) {
                for (u, v) in [(mx, my), (my, mx)] {
                    let Some((e, bo)) = fuse(&base.els, &base.bonds, p, q, &joined, u, v) else { continue };
                    if let Some(t) = named_as(&e, &bo, text).or_else(|| named_any(&e, &bo)) {
                        return Some(t);
                    }
                }
            }
        }
    }
    None
}

pub fn construct(text: &str) -> Option<&'static Template> {
    if let Some(t) = construct_multi(text) {
        return Some(t);
    }
    if let Some(t) = construct_series(text) {
        return Some(t);
    }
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
    let rings = |p: &ReadPart| p.bonds.len() + 1 - p.els.len();
    if rings(&base) + atts.iter().map(|a| rings(&a.0)).sum::<usize>() != 3 {
        return None;
    }
    // Every fusion bond here is fixed by the descriptor, so the name says which system it is
    // whether or not Formula would choose that base component: a name Formula would write
    // another way is still taken as read ("pyrano(3,2-g)(1)benzopyran").
    assemble(&base, &atts, text).or_else(|| assemble(&base, &atts, ""))
}
