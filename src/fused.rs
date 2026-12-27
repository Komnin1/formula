//! Two rings sharing one bond (ortho-fused bicycles) that have no retained name, named by
//! fusion nomenclature (IUPAC 2013, P-25.3): "pyrazolo[1,5-a]pyrimidine",
//! "7H-pyrrolo[2,3-d]pyrimidine", "imidazo[2,1-b][1,3]thiazole", "cyclopenta[b]pyridine", and
//! benzene with a heteromonocycle as a benzo name (P-25.2.2.4): "2,1,3-benzothiadiazole".
//!
//! - The base component is chosen by P-25.3.1.3: a nitrogenous ring; failing that the ring with
//!   the heteroatom first in O, S, Se, Te…; then the larger ring, more heteroatoms, more kinds
//!   of heteroatoms, more of those first in that order, and lower locants for them.
//! - Each component keeps its own numbering (heteroatoms as low as possible). The fusion bond
//!   gets the earliest letter of the base; the attached component's locants are as low as
//!   possible and cited in the direction of the base's lettering (P-25.3.1.3).
//! - The whole system is numbered round the periphery from an atom next to a fusion atom,
//!   fusion carbons taking the locant before them with "a" and fusion heteroatoms a number
//!   of their own: heteroatoms as low as possible, then in the order O, S, Se, Te, N, then
//!   fusion carbons, then fusion heteroatoms (P-25.3.3.1.2).
//!
//! The system becomes a template like any named one, so hydro prefixes, indicated and added
//! hydrogen and the substituents work as usual. Names are read back by building every system
//! a name can stand for and keeping the one that is named that way.

use crate::hetero::{locant_key, Template};
use crate::spirofused::{hw_key, hw_name_as, keep, read_hw_els, Reading, HETERO};

const C: u8 = 6;
const N: u8 = 7;
const O: u8 = 8;
const S: u8 = 16;

/// The elements fusion names are made of here: C, N, O, S, Se, Te, P, As, Sb, Bi, Si, Ge and B, and the halogens, which are
/// skeletal atoms only with a nonstandard bonding number ("1H-1λ³-benziodole", P-22.2.7.1).
pub(crate) fn allowed(e: u8) -> bool {
    matches!(e, 6 | 7 | 8 | 16 | 34 | 52 | 9 | 17 | 35 | 53 | 15 | 33 | 51 | 83 | 14 | 32 | 5)
}

thread_local! {
    /// The atoms of the structure being named whose bonding number is not the standard one
    /// (the λ atoms, P-14.1.3). A fusion name states them only for the whole system, but where
    /// a component has two atoms that are otherwise alike, the one with the higher bonding
    /// number takes the lower locant in it (P-25.6): "7λ⁴-[1,2]dithiolo[5,1-e][1,2]dithiole".
    static LAMBDA: std::cell::RefCell<Vec<usize>> = const { std::cell::RefCell::new(Vec::new()) };
}

/// Runs `f` with these atoms known as λ atoms.
pub(crate) fn with_lambda<T>(atoms: Vec<usize>, f: impl FnOnce() -> T) -> T {
    let old = LAMBDA.with(|l| std::mem::replace(&mut *l.borrow_mut(), atoms));
    let r = f();
    LAMBDA.with(|l| *l.borrow_mut() = old);
    r
}

/// A ring's elements in every numbering of its own that puts the heteroatoms lowest
/// (`order[k]` = the position in `ring` of the atom numbered k + 1).
pub(crate) fn own_numberings(els: &[u8]) -> Vec<Vec<usize>> {
    let n = els.len();
    let mut all = Vec::new();
    for s in 0..n {
        for d in [true, false] {
            all.push((0..n).map(|k| if d { (s + k) % n } else { (s + n - k) % n }).collect::<Vec<usize>>());
        }
    }
    let key = |o: &Vec<usize>| hw_key(&o.iter().map(|&i| els[i]).collect::<Vec<u8>>());
    let Some(low) = all.iter().map(key).min() else { return Vec::new() };
    all.into_iter().filter(|o| key(o) == low).collect()
}

/// A ring's elements put in its own numbering.
fn in_own_order(els: &[u8]) -> Vec<u8> {
    match own_numberings(els).first() {
        Some(o) => o.iter().map(|&i| els[i]).collect(),
        None => els.to_vec(),
    }
}

/// The name of a mancude monocycle ("pyrimidine", "1,3-thiazole", "tetrazole"), its atoms in
/// any order; None for a carbocycle other than benzene.
pub(crate) fn ring_name(els: &[u8]) -> Option<String> {
    let els = &in_own_order(els)[..];
    let n = els.len();
    let pat = |p: &[u8]| els == p;
    let retained = match n {
        5 if pat(&[N, C, C, C, C]) => Some("pyrrole"),
        5 if pat(&[N, C, N, C, C]) => Some("imidazole"),
        5 if pat(&[N, N, C, C, C]) => Some("pyrazole"),
        5 if pat(&[N, N, N, N, C]) => Some("tetrazole"),
        6 if els.iter().all(|&e| e == C) => Some("benzene"),
        6 if pat(&[N, C, C, C, C, C]) => Some("pyridine"),
        6 if pat(&[N, N, C, C, C, C]) => Some("pyridazine"),
        6 if pat(&[N, C, N, C, C, C]) => Some("pyrimidine"),
        6 if pat(&[N, C, C, N, C, C]) => Some("pyrazine"),
        _ => None,
    };
    if let Some(r) = retained {
        return Some(r.to_string());
    }
    if els.iter().all(|&e| e == C) {
        // A carbocycle of seven atoms or more is an annulene; the smaller ones are named only as
        // part of a system, by their retained names.
        return (n >= 7).then(|| format!("[{}]annulene", n));
    }
    hw_name_as(els, false)
}

/// The prefix form of a component ("pyrimido", "[1,3]thiazolo", "furo", "cyclopenta").
pub(crate) fn prefix_form(els: &[u8]) -> Option<String> {
    if els.iter().all(|&e| e == 6) {
        return match els.len() {
            3 => Some("cyclopropa".into()),
            4 => Some("cyclobuta".into()),
            5 => Some("cyclopenta".into()),
            6 => Some("benzo".into()),
            7 => Some("cyclohepta".into()),
            8 => Some("cycloocta".into()),
            9 => Some("cyclonona".into()),
            10 => Some("cyclodeca".into()),
            n => crate::iupac::STEMS.get(n).filter(|s| !s.is_empty()).map(|s| format!("cyclo{}a", s)),
        };
    }
    let name = ring_name(els)?;
    let special = match name.as_str() {
        "furan" => Some("furo"),
        "thiophene" => Some("thieno"),
        "selenophene" => Some("selenopheno"),
        "imidazole" => Some("imidazo"),
        "pyridine" => Some("pyrido"),
        "pyrimidine" => Some("pyrimido"),
        "pyrazine" => Some("pyrazino"),
        "pyridazine" => Some("pyridazino"),
        "pyran" => Some("pyrano"),
        "thiopyran" => Some("thiopyrano"),
        _ => None,
    };
    if let Some(p) = special {
        return Some(p.to_string());
    }
    let body = name.strip_suffix('e').unwrap_or(&name);
    Some(cite(&format!("{}o", body)))
}

/// "1,3-thiazole" as written after a fusion descriptor or inside a name: "[1,3]thiazole".
pub(crate) fn cite(name: &str) -> String {
    match name.split_once('-') {
        Some((l, rest)) if l.starts_with(|c: char| c.is_ascii_digit()) => format!("[{}]{}", l, rest),
        _ => name.to_string(),
    }
}

/// How senior a component is as the base (larger is more senior), P-25.3.1.3.
#[allow(clippy::type_complexity)]
fn seniority(els: &[u8]) -> (bool, i32, usize, usize, usize, Vec<usize>, std::cmp::Reverse<Vec<usize>>, std::cmp::Reverse<Vec<usize>>) {
    let has_n = els.contains(&7);
    let first = HETERO.iter().position(|h| els.contains(&h.0)).map(|p| -(p as i32)).unwrap_or(-100);
    let hetero = els.iter().filter(|&&e| e != 6).count();
    let kinds = HETERO.iter().filter(|h| els.contains(&h.0)).count();
    let counts: Vec<usize> = HETERO.iter().map(|h| els.iter().filter(|&&e| e == h.0).count()).collect();
    let order = own_numberings(els).into_iter().next().unwrap_or_default();
    let own: Vec<usize> = (0..order.len()).filter(|&k| els[order[k]] != 6).map(|k| k + 1).collect();
    // The same locants in the order of the heteroatoms: 1,2,3-oxathiazole before 1,3,2 (P-25.3.2.4 (i)).
    let by_kind = HETERO.iter().flat_map(|h| order.iter().enumerate().filter(|&(_, &p)| els[p] == h.0).map(|(k, _)| k + 1).collect::<Vec<_>>()).collect();
    (has_n, if has_n { 0 } else { first }, els.len(), hetero, kinds, counts, std::cmp::Reverse(own), std::cmp::Reverse(by_kind))
}

/// The two rings of an ortho-fused bicycle: (ring A, ring B, fusion atoms), each ring from
/// one fusion atom round to the other, as positions in `atoms`.
fn split(atoms: &[usize], nbs: &dyn Fn(usize) -> Vec<usize>) -> Option<(Vec<usize>, Vec<usize>, (usize, usize))> {
    let n = atoms.len();
    let pos = |a: usize| atoms.iter().position(|&x| x == a);
    let adj: Vec<Vec<usize>> = atoms.iter().map(|&a| nbs(a).into_iter().filter_map(pos).collect()).collect();
    let bonds: usize = adj.iter().map(|v| v.len()).sum::<usize>() / 2;
    if bonds != n + 1 || adj.iter().any(|v| v.len() < 2 || v.len() > 3) {
        return None;
    }
    let fusion: Vec<usize> = (0..n).filter(|&k| adj[k].len() == 3).collect();
    let [f1, f2] = fusion[..] else { return None };
    if !adj[f1].contains(&f2) {
        return None;
    }
    // The two paths from f1 to f2 that don't use the shared bond.
    let mut rings = Vec::new();
    for &start in adj[f1].iter().filter(|&&x| x != f2) {
        let mut path = vec![f1, start];
        while *path.last()? != f2 {
            let cur = *path.last()?;
            let prev = path[path.len() - 2];
            let next = *adj[cur].iter().find(|&&x| x != prev && (x == f2 || adj[x].len() == 2))?;
            path.push(next);
            if path.len() > n {
                return None;
            }
        }
        rings.push(path);
    }
    let [a, b] = <[Vec<usize>; 2]>::try_from(rings).ok()?;
    if a.len() + b.len() != n + 2 {
        return None;
    }
    Some((a, b, (f1, f2)))
}

/// One numbering of the whole system: positions (into `atoms`) in locant order, and the
/// locants.
type Numbering = (Vec<usize>, Vec<String>);

/// Every peripheral numbering, best first by P-25.3.3.1.2; the allowed ones are those equal
/// to the first.
fn numberings(els: &[u8], a: &[usize], b: &[usize], f: (usize, usize)) -> Vec<(Numbering, Vec<Vec<u32>>)> {
    // The periphery: ring A from f1 to f2, then ring B back from f2 towards f1.
    let mut cycle: Vec<usize> = a.to_vec();
    cycle.extend(b.iter().rev().skip(1).take(b.len() - 2));
    let n = cycle.len();
    let mut out = Vec::new();
    for (i, &x) in cycle.iter().enumerate() {
        if x == f.0 || x == f.1 {
            continue;
        }
        for d in [1, n - 1] {
            // Start next to a fusion atom, going away from it.
            let back = cycle[(i + n - d) % n];
            if back != f.0 && back != f.1 {
                continue;
            }
            let order: Vec<usize> = (0..n).map(|k| cycle[(i + k * d) % n]).collect();
            let mut labels = Vec::new();
            let mut count = 0;
            for &p in &order {
                if (p == f.0 || p == f.1) && els[p] == 6 {
                    labels.push(format!("{}a", count));
                } else {
                    count += 1;
                    labels.push(count.to_string());
                }
            }
            let key_of = |filter: &dyn Fn(usize) -> bool| -> Vec<u32> {
                let mut v: Vec<u32> = order.iter().zip(&labels).filter(|(p, _)| filter(**p)).map(|(_, l)| locant_key(l)).collect();
                v.sort();
                v
            };
            let fusion = |p: usize| p == f.0 || p == f.1;
            let mut key = vec![key_of(&|p| els[p] != 6)];
            for h in HETERO {
                key.push(key_of(&|p| els[p] == h.0));
            }
            key.push(key_of(&|p| fusion(p) && els[p] == 6));
            key.push(key_of(&|p| fusion(p) && els[p] != 6));
            out.push(((order, labels), key));
        }
    }
    out.sort_by(|x, y| x.1.cmp(&y.1));
    out
}

/// The fusion name of the system, or None.
fn system_name(els: &[u8], a: &[usize], b: &[usize], f: (usize, usize), best: &Numbering, lam: &[bool]) -> Option<String> {
    let ring_els = |r: &[usize]| r.iter().map(|&p| els[p]).collect::<Vec<u8>>();
    let (ea, eb) = (ring_els(a), ring_els(b));
    let carbo = |e: &[u8]| e.iter().all(|&x| x == 6);
    if carbo(&ea) && carbo(&eb) {
        // Two carbocycles with no retained name between them: the larger ring is an annulene and
        // the smaller is the attached component, "benzo[8]annulene" (P-25.1.1). Every bond of an
        // annulene is like every other, so the name carries no fusion descriptor.
        let (big, small) = if ea.len() > eb.len() { (&ea, &eb) } else { (&eb, &ea) };
        if big.len() < 7 || big.len() == small.len() || small.len() > 7 {
            return None;
        }
        return Some(format!("{}[{}]annulene", prefix_form(small)?, big.len()));
    }
    // Benzene and a heteromonocycle: a benzo name with the system's own heteroatom locants,
    // cited in the order O, S, Se, Te, N: "2,1,3-benzothiadiazole", "3-benzazepine".
    for (benz, other) in [(&ea, &eb), (&eb, &ea)] {
        if benz.len() == 6 && carbo(benz) && !carbo(other) {
            let name = ring_name(other)?;
            let stem = name.split_once('-').map(|x| x.1).unwrap_or(&name).to_string();
            let (order, labels) = best;
            let locs: Vec<String> = HETERO.iter().flat_map(|h| order.iter().zip(labels).filter(move |(p, _)| els[**p] == h.0).map(|(_, l)| l.clone())).collect();
            let joined = if stem.starts_with(['a', 'e', 'i', 'o', 'u']) { format!("benz{}", stem) } else { format!("benzo{}", stem) };
            return Some(format!("{}-{}", locs.join(","), joined));
        }
    }
    // The base component; of two that are equally senior, the one that gives the lower letter,
    // then the lower locants: "furo[3,4-b]furan", not "furo[2,3-c]furan" (P-25.3.4.2.4).
    let on = |base: &[usize], att: &[usize]| fused_onto(els, base, att, f, lam);
    let named = if carbo(&ea) {
        on(b, a)?
    } else if carbo(&eb) {
        on(a, b)?
    } else {
        match seniority(&eb).cmp(&seniority(&ea)) {
            std::cmp::Ordering::Greater => on(b, a)?,
            std::cmp::Ordering::Less => on(a, b)?,
            std::cmp::Ordering::Equal => [on(a, b), on(b, a)].into_iter().flatten().min()?,
        }
    };
    Some(named.3)
}

/// The name of the ring `att` fused onto the ring `base` at the atoms `f`, behind what it is
/// compared by: the letter, the attached component's locants as a set and as cited.
fn fused_onto(els: &[u8], base: &[usize], att: &[usize], f: (usize, usize), lam: &[bool]) -> Option<(usize, Vec<usize>, Vec<usize>, String)> {
    let ring_els = |r: &[usize]| r.iter().map(|&p| els[p]).collect::<Vec<u8>>();
    let carbo = |e: &[u8]| e.iter().all(|&x| x == 6);
    let (bels, aels) = (ring_els(base), ring_els(att));
    let base_name = ring_name(&bels)?;
    let prefix = prefix_form(&aels)?;
    // Positions of the fusion atoms within each ring (rings run f1 … f2).
    let fused_in = |r: &[usize]| (r.iter().position(|&p| p == f.0), r.iter().position(|&p| p == f.1));
    let (bf1, bf2) = fused_in(base);
    let (af1, af2) = fused_in(att);
    let (bf1, bf2, af1, af2) = (bf1?, bf2?, af1?, af2?);
    let nb = bels.len();
    // Every base numbering: the letter of the fusion bond and which fusion atom comes first.
    let mut best: Option<(usize, Vec<usize>, Vec<usize>)> = None;
    // Of a component's own numberings, those that give its λ atoms the lowest locants (P-25.6).
    let lam_low = |ring: &[usize], all: Vec<Vec<usize>>| -> Vec<Vec<usize>> {
        let key = |o: &Vec<usize>| -> Vec<usize> { (0..o.len()).filter(|&k| lam.get(ring[o[k]]).copied().unwrap_or(false)).collect() };
        let Some(low) = all.iter().map(key).min() else { return all };
        all.into_iter().filter(|o| key(o) == low).collect()
    };
    for bo in lam_low(base, own_numberings(&bels)) {
        let loc = |p: usize| bo.iter().position(|&x| x == p).map(|k| k + 1);
        let (l1, l2) = (loc(bf1)?, loc(bf2)?);
        // The bond from locant k to k+1 is letter k ("a" for 1-2); from n to 1 is letter n.
        let (letter, first_is_f1) = if l2 == l1 + 1 {
            (l1, true)
        } else if l1 == l2 + 1 {
            (l2, false)
        } else if l1 == nb && l2 == 1 {
            (nb, true)
        } else if l2 == nb && l1 == 1 {
            (nb, false)
        } else {
            return None;
        };
        let attached: Vec<Vec<usize>> = if carbo(&aels) {
            vec![Vec::new()]
        } else {
            lam_low(att, own_numberings(&aels))
                .into_iter()
                .filter_map(|ao| {
                    let aloc = |p: usize| ao.iter().position(|&x| x == p).map(|k| k + 1);
                    let (x1, x2) = (aloc(af1)?, aloc(af2)?);
                    Some(if first_is_f1 { vec![x1, x2] } else { vec![x2, x1] })
                })
                .collect()
        };
        for seq in attached {
            let mut sorted = seq.clone();
            sorted.sort();
            let cand = (letter, sorted, seq);
            if best.as_ref().is_none_or(|b| (cand.0, &cand.1, &cand.2) < (b.0, &b.1, &b.2)) {
                best = Some(cand);
            }
        }
    }
    let (letter, set, seq) = best?;
    let letter_ch = (b'a' + (letter - 1) as u8) as char;
    let desc = if seq.is_empty() { format!("[{}]", letter_ch) } else { format!("[{},{}-{}]", seq[0], seq[1], letter_ch) };
    let name = format!("{}{}{}", prefix, desc, cite(&base_name));
    Some((letter, set, seq, name))
}

/// A drawn ring system named here: the template and every allowed numbering (`map[t]` = the
/// drawn atom at template position t).
pub fn name_system(atoms: &[usize], el: &dyn Fn(usize) -> u8, nbs: &dyn Fn(usize) -> Vec<usize>) -> Option<(&'static Template, Vec<Vec<usize>>)> {
    let els: Vec<u8> = atoms.iter().map(|&a| el(a)).collect();
    if els.iter().any(|&e| !allowed(e)) {
        return None;
    }
    let Some((ra, rb, f)) = split(atoms, nbs) else {
        return crate::fused3::name_system(atoms, el, nbs);
    };
    // A ring of more than seven atoms can be the base of a fusion name as an annulene.
    if !(5..=20).contains(&ra.len()) || !(5..=20).contains(&rb.len()) || (ra.len() > 7 && rb.len() > 7) {
        return None;
    }
    let all = numberings(&els, &ra, &rb, f);
    let low = all.first()?.1.clone();
    let allowed_n: Vec<&Numbering> = all.iter().filter(|x| x.1 == low).map(|x| &x.0).collect();
    let best = allowed_n[0];
    let lam: Vec<bool> = atoms.iter().map(|a| LAMBDA.with(|l| l.borrow().contains(a))).collect();
    let name = system_name(&els, &ra, &rb, f, best, &lam)?;
    let (order, labels) = best;
    let pos_of = |p: usize| order.iter().position(|&x| x == p);
    let t_els: Vec<u8> = order.iter().map(|&p| els[p]).collect();
    let mut bonds = Vec::new();
    for (i, &p) in order.iter().enumerate() {
        for q in nbs(atoms[p]) {
            let j = pos_of(atoms.iter().position(|&x| x == q)?)?;
            if i < j {
                bonds.push((i, j));
            }
        }
    }
    let tpl = keep(name, &t_els, labels, &bonds, Vec::new(), Vec::new())?;
    // The allowed numberings, as maps onto the drawn atoms in the template's order.
    let mut maps = Vec::new();
    for (o, _) in allowed_n {
        maps.push(o.iter().map(|&p| atoms[p]).collect::<Vec<usize>>());
    }
    Some((tpl, maps))
}

/// A component as read: its elements in its own numbering.
pub(crate) fn read_component(name: &str, prefix: bool) -> Option<Vec<u8>> {
    let whole = if prefix {
        match name {
            "benzo" => return Some(vec![C; 6]),
            "cyclopropa" => return Some(vec![C; 3]),
            "cyclobuta" => return Some(vec![C; 4]),
            "cyclopenta" => return Some(vec![C; 5]),
            "cyclohepta" => return Some(vec![C; 7]),
            "cycloocta" => return Some(vec![C; 8]),
            "cyclonona" => return Some(vec![C; 9]),
            "cyclodeca" => return Some(vec![C; 10]),
            _ if name.strip_prefix("cyclo").and_then(|x| x.strip_suffix('a')).is_some_and(|x| crate::iupac::STEMS.iter().position(|s| *s == x).is_some_and(|n| n > 10)) => {
                let x = &name[5..name.len() - 1];
                return Some(vec![C; crate::iupac::STEMS.iter().position(|s| *s == x)?]);
            }
            "furo" => "furan".to_string(),
            "thieno" => "thiophene".to_string(),
            "selenopheno" => "selenophene".to_string(),
            "imidazo" => "imidazole".to_string(),
            "pyrido" => "pyridine".to_string(),
            "pyrimido" => "pyrimidine".to_string(),
            "pyrazino" => "pyrazine".to_string(),
            "pyridazino" => "pyridazine".to_string(),
            "pyrano" => "pyran".to_string(),
            "thiopyrano" => "thiopyran".to_string(),
            _ => format!("{}e", name.strip_suffix('o')?),
        }
    } else {
        name.to_string()
    };
    // "(1,3)thiazole" as written in a name → "1,3-thiazole".
    let whole = match whole.strip_prefix('(').and_then(|r| r.split_once(')')) {
        Some((l, rest)) => format!("{}-{}", l, rest),
        None => whole,
    };
    // "[8]annulene": a mancude monocycle of that many atoms, written "[8]annuleno" when it is
    // the attached component (P-25.1.1, P-22.1.3).
    if let Some(num) = whole.strip_suffix("annulene") {
        let n: usize = num.trim_end_matches('-').parse().ok()?;
        return (7..=30).contains(&n).then(|| vec![C; n]);
    }
    let fixed: Option<Vec<u8>> = match whole.as_str() {
        "pyrrole" => Some(vec![N, C, C, C, C]),
        "imidazole" => Some(vec![N, C, N, C, C]),
        "pyrazole" => Some(vec![N, N, C, C, C]),
        "tetrazole" => Some(vec![N, N, N, N, C]),
        "pyridine" => Some(vec![N, C, C, C, C, C]),
        "pyridazine" => Some(vec![N, N, C, C, C, C]),
        "pyrimidine" => Some(vec![N, C, N, C, C, C]),
        "pyrazine" => Some(vec![N, C, C, N, C, C]),
        "furan" => Some(vec![O, C, C, C, C]),
        "thiophene" => Some(vec![S, C, C, C, C]),
        "pyran" => Some(vec![O, C, C, C, C, C]),
        "thiopyran" => Some(vec![S, C, C, C, C, C]),
        // (λ³-Iodine, whose bonding number the older names leave out.)
        "1,2-iodaoxole" | "1,2-iodoxole" => Some(vec![53, O, C, C, C]),
        _ => None,
    };
    let els = match fixed {
        Some(e) => e,
        None => read_hw_els(&whole)?,
    };
    (3..=40).contains(&els.len()).then_some(els)
}

/// The ring bonds of two components fused at base positions (p, p+1 round the ring) to
/// attached positions (x, y): the elements and bonds of the whole system.
fn build(bels: &[u8], p: usize, q: usize, aels: &[u8], x: usize, y: usize) -> Option<(Vec<u8>, Vec<(usize, usize)>)> {
    let (nb, na) = (bels.len(), aels.len());
    if bels[p] != aels[x] || bels[q] != aels[y] {
        return None;
    }
    // x and y must be neighbours in the attached ring.
    let adj_a = |i: usize, j: usize| (i + 1) % na == j || (j + 1) % na == i;
    if !adj_a(x, y) {
        return None;
    }
    let mut els = bels.to_vec();
    let mut bonds: Vec<(usize, usize)> = (0..nb).map(|k| (k, (k + 1) % nb)).collect();
    // Walk the attached ring from y away from x, to x.
    let step = if (y + 1) % na == x { na - 1 } else { 1 };
    let mut prev = q;
    let mut cur = (y + step) % na;
    while cur != x {
        els.push(aels[cur]);
        let idx = els.len() - 1;
        bonds.push((prev, idx));
        prev = idx;
        cur = (cur + step) % na;
    }
    bonds.push((prev, p));
    Some((els, bonds))
}

/// The system and name a fusion name stands for, if this namer writes it that way.
fn construct(text: &str) -> Option<&'static Template> {
    construct_named(text, text)
}

/// `shown` is the name the system has to carry: it stays as the name was written even where the
/// text being parsed has the fusion letter of an annulene put back into it.
fn construct_named(text: &str, shown: &str) -> Option<&'static Template> {
    // "benzo[8]annulene": every bond of an annulene is like every other, so the name leaves the
    // fusion letter out. Put it back and the name reads like any other.
    if let Some(num) = text.strip_suffix("annulene") {
        let has_letter = ('a'..='n').any(|l| text.contains(&format!("({})", l)) || text.contains(&format!("-{})", l)));
        if num.ends_with(')') && !has_letter {
            if let Some(open) = num.rfind('(') {
                if num[open + 1..num.len() - 1].chars().all(|c| c.is_ascii_digit()) {
                    return construct_named(&format!("{}(a){}annulene", &num[..open], &num[open..]), shown);
                }
            }
        }
    }
    // "prefix(x,y-l)base" or "prefix(l)base", read with ( ) for [ ]. The descriptor is the
    // bracket that holds a letter.
    let mut cands = Vec::new();
    for (i, ch) in text.char_indices() {
        if ch != '(' {
            continue;
        }
        let close = i + text[i..].find(')')?;
        let inner = &text[i + 1..close];
        let (locs, letter) = match inner.rsplit_once('-') {
            Some((l, r)) => (Some(l), r),
            None => (None, inner),
        };
        if letter.len() == 1 && letter.chars().all(|c| c.is_ascii_lowercase()) {
            cands.push((i, close, locs.map(str::to_string), letter.as_bytes()[0] - b'a' + 1));
        }
    }
    let mut built: Option<(Vec<u8>, Vec<(usize, usize)>)> = None;
    for (i, close, locs, letter) in cands {
        let (pre, post) = (&text[..i], &text[close + 1..]);
        let (Some(aels), Some(bels)) = (read_component(pre, true), read_component(post, false)) else { continue };
        let att_locs: Option<(usize, usize)> = match &locs {
            Some(l) => {
                let Some((a, b)) = l.split_once(',') else { continue };
                let (Ok(a), Ok(b)) = (a.parse::<usize>(), b.parse::<usize>()) else { continue };
                if a == 0 || b == 0 {
                    continue;
                }
                Some((a, b))
            }
            None => None,
        };
        let nb = bels.len();
        let letter = letter as usize;
        if letter > nb {
            continue;
        }
        let (p, q) = (letter - 1, letter % nb);
        let tries: Vec<(usize, usize)> = match att_locs {
            Some((x, y)) if x <= aels.len() && y <= aels.len() => vec![(x - 1, y - 1)],
            Some(_) => continue,
            None => {
                let na = aels.len();
                (0..na).flat_map(|x| [(x, (x + 1) % na), ((x + 1) % na, x)]).collect()
            }
        };
        for (x, y) in tries {
            let Some((els, bonds)) = build(&bels, p, q, &aels, x, y) else { continue };
            if let Some(t) = named_as(&els, &bonds, shown) {
                return Some(t);
            }
            // The descriptor says which system it is whether or not Formula would write it so:
            // "benzo[e][1,3]oxazine", "pyrrolo[5,4-b]pyridine". (Without locants the attached
            // ring has to be a carbocycle, whose bonds are all alike.)
            if built.is_none() && (locs.is_some() || aels.iter().all(|&e| e == C)) {
                built = Some((els, bonds));
            }
        }
    }
    let (els, bonds) = built?;
    named_any(&els, &bonds)
}

/// The heteroatoms a ring name without locants stands for, in the order O, S, Se, N
/// ("thiadiazole" → S, N, N), and the ring size.
fn stem_ring(stem: &str) -> Option<(Vec<u8>, usize)> {
    // A ring of more than ten members: replacement prefixes in front of "cyclo…ine", none of
    // them shortened ("oxathiaazacyclododecine").
    if let Some(i) = stem.find("cyclo") {
        let tail = &stem[i + 5..];
        let body = tail.strip_suffix("ine").or_else(|| tail.strip_suffix("in"))?;
        let size = crate::iupac::STEMS.iter().position(|s| *s == body).filter(|&n| n > 10)?;
        let mut rest = &stem[..i];
        let mut els = Vec::new();
        while !rest.is_empty() {
            let (k, after) = [(9usize, "nona"), (8, "octa"), (7, "hepta"), (6, "hexa"), (5, "penta"), (4, "tetra"), (3, "tri"), (2, "di")]
                .iter()
                .find_map(|(k, m)| rest.strip_prefix(m).map(|a| (*k, a)))
                .unwrap_or((1, rest));
            let (e, after) = crate::spirofused::HETERO.iter().find_map(|h| after.strip_prefix(h.1).map(|a| (h.0, a)))?;
            els.extend(std::iter::repeat_n(e, k));
            rest = after;
        }
        return (!els.is_empty()).then_some((els, size));
    }
    // The Hantzsch-Widman endings (P-22.2.2.1): an eight-membered ring ends in "ocine" or
    // "ocin", a nine in "onine" or "onin", a ten in "ecine" or "ecin".
    let size = if stem.ends_with("epine") || stem.ends_with("epin") {
        7
    } else if stem.ends_with("ocine") || stem.ends_with("ocin") {
        8
    } else if stem.ends_with("onine") || stem.ends_with("onin") {
        9
    } else if stem.ends_with("ecine") || stem.ends_with("ecin") {
        10
    } else if stem.ends_with("ole") || ["furan", "thiophene", "selenophene", "tellurophene"].contains(&stem) {
        5
    } else if stem.ends_with("ine") || stem.ends_with("pyran") {
        6
    } else {
        return None;
    };
    let mut els = Vec::new();
    // In the order the prefixes are cited (Table 2.4): the halogens, then O, S, Se, Te, N.
    for (e, w) in [(9u8, "fluor"), (17u8, "chlor"), (35u8, "brom"), (53u8, "iod"), (O, "ox"), (S, "thi"), (34u8, "selen"), (52u8, "tellur"), (N, "az"), (15u8, "phosph"), (33u8, "ars"), (51u8, "stib"), (83u8, "bism"), (14u8, "sil"), (32u8, "germ"), (5u8, "bor")] {
        let k = if stem.contains(&format!("tetr{}", w)) {
            4
        } else if stem.contains(&format!("tri{}", w)) {
            3
        } else if stem.contains(&format!("di{}", w)) {
            2
        } else if stem.contains(w) || (e == O && (stem.contains("furan") || stem.ends_with("pyran") && !stem.contains("thiopyran") && !stem.contains("selenopyran") && !stem.contains("telluropyran"))) {
            1
        } else {
            0
        };
        els.extend(std::iter::repeat_n(e, k));
    }
    (!els.is_empty()).then_some((els, size))
}

/// A benzo name ("2,1,3-benzothiadiazole", "3-benzazepine") as the system it stands for:
/// the heteroring numbered first, its heteroatoms at the cited locants.
pub(crate) fn construct_benzo(locs: &str, stem: &str, text: &str) -> Option<&'static Template> {
    let (cited, n) = stem_ring(stem)?;
    let locs: Vec<&str> = locs.split(',').collect();
    if locs.len() != cited.len() {
        return None;
    }
    let total = n + 4;
    let mut labels: Vec<String> = (1..=n - 2).map(|k| k.to_string()).collect();
    labels.push(format!("{}a", n - 2));
    for k in 0..4 {
        labels.push((n - 1 + k).to_string());
    }
    labels.push(format!("{}a", n + 2));
    let mut els = vec![C; total];
    for (l, &e) in locs.iter().zip(&cited) {
        let p = labels.iter().position(|x| x == l).filter(|&p| p < n - 2)?;
        els[p] = e;
    }
    let mut bonds: Vec<(usize, usize)> = (0..total).map(|k| (k, (k + 1) % total)).collect();
    bonds.push((n - 2, total - 1));
    named_as(&els, &bonds, text)
}

/// The template of a built system when the namer gives it exactly this (read) name.
pub(crate) fn named_as(els: &[u8], bonds: &[(usize, usize)], text: &str) -> Option<&'static Template> {
    let atoms: Vec<usize> = (0..els.len()).collect();
    let nbs = |i: usize| -> Vec<usize> { bonds.iter().filter_map(|&(a, b)| if a == i { Some(b) } else if b == i { Some(a) } else { None }).collect() };
    // (The atoms here are those of the name being read, not of a structure being named: λ atoms
    // known for that one say nothing about these.)
    let (t, _) = with_lambda(Vec::new(), || name_system(&atoms, &|i| els[i], &nbs))?;
    if normalized(t.name) == text || name_key(&normalized(t.name)) == name_key(text) {
        return Some(t);
    }
    // A sulfur, selenium or tellurium atom common to both rings has three ring bonds, so it is a
    // λ atom unless it is charged, and the components may be numbered for it (P-25.6): the name
    // of the λ compound is read too.
    let lam: Vec<usize> = atoms.iter().copied().filter(|&i| matches!(els[i], 16 | 34 | 52) && nbs(i).len() > 2).collect();
    if lam.is_empty() {
        return None;
    }
    let (t, _) = with_lambda(lam, || name_system(&atoms, &|i| els[i], &nbs))?;
    (normalized(t.name) == text || name_key(&normalized(t.name)) == name_key(text)).then_some(t)
}

/// A fusion name with the contents of its brackets put in a fixed order, so that the same system
/// named with its locants cited the other way round, or its attachments paired with the letters
/// the other way, compares equal: a name read is the system its descriptors describe, whether or
/// not Formula would write the descriptors that way ("difuro(3,4-b:2',3'-e)pyridine" for
/// "difuro(3,2-b:3',4'-e)pyridine").
fn name_key(name: &str) -> String {
    let mut out = String::new();
    let b = name.as_bytes();
    let mut i = 0;
    while i < b.len() {
        if b[i] != b'(' {
            out.push(b[i] as char);
            i += 1;
            continue;
        }
        let Some(off) = name[i..].find(')') else {
            out.push('(');
            i += 1;
            continue;
        };
        let inner = name[i + 1..i + off].replace('\'', "");
        let (mut letters, mut locs): (Vec<String>, Vec<String>) = (Vec::new(), Vec::new());
        for part in inner.split(':') {
            match part.rsplit_once('-') {
                Some((l, w)) => {
                    letters.push(w.to_string());
                    let mut v: Vec<&str> = l.split(',').collect();
                    v.sort_by_key(|x| locant_key(x));
                    locs.push(v.join(","));
                }
                None => letters.push(part.to_string()),
            }
        }
        letters.sort();
        locs.sort();
        out.push_str(&format!("({}|{})", letters.join(","), locs.join(";")));
        i += off + 1;
    }
    out
}

/// The template of a system built from a name, whatever name Formula itself would give it: a
/// fusion name whose base component is not the one Formula chooses still says which system it
/// is, every fusion bond of it being fixed by the descriptors ("dipyrido(2,3-b:2',3'-e)(1,4)-
/// thiazine" for what Formula names "(1,4)thiazino(2,3-b:5,6-b')dipyridine").
pub(crate) fn named_any(els: &[u8], bonds: &[(usize, usize)]) -> Option<&'static Template> {
    let atoms: Vec<usize> = (0..els.len()).collect();
    let nbs = |i: usize| -> Vec<usize> { bonds.iter().filter_map(|&(a, b)| if a == i { Some(b) } else if b == i { Some(a) } else { None }).collect() };
    name_system(&atoms, &|i| els[i], &nbs).map(|(t, _)| t)
}

/// A name as the reader sees it: small letters, ( ) for [ ].
/// The name as every module compares names. Naming one structure asks for the same text over and
/// over, so the answers are kept.
pub fn normalized(name: &str) -> String {
    thread_local! {
        static MEMO: std::cell::RefCell<std::collections::HashMap<String, String>> = std::cell::RefCell::new(std::collections::HashMap::new());
    }
    if let Some(hit) = MEMO.with(|m| m.borrow().get(name).cloned()) {
        return hit;
    }
    let got = normalized_uncached(name);
    MEMO.with(|m| {
        let mut m = m.borrow_mut();
        if m.len() > 8192 {
            m.clear();
        }
        m.insert(name.to_string(), got.clone());
    });
    got
}

fn normalized_uncached(name: &str) -> String {
    name.to_lowercase().replace(['[', '{'], "(").replace([']', '}'], ")").replace('′', "'")
}

/// Fusion names made here, found in a (normalized) name: "pyrazolo(1,5-a)pyrimidin-7-amine".
pub fn read(s: &str) -> Vec<Reading> {
    let mut out = Vec::new();
    let b = s.as_bytes();
    // Where a component name can begin (also right after a prefix: "dimethylpyrazolo…").
    let starts = [
        "pyr", "fur", "thien", "imidaz", "benz", "cyclopenta", "cyclohepta", "selen", "ox", "thi", "az", "triaz", "tetraz", "di", "(", "naphth", "quin", "isoquin", "indol", "indaz", "inden", "cinnol", "phthalaz", "pterid", "purin", "azulen",
        // The components of the bigger fusion names (P-25.3.2.2.2).
        "iso", "anthra", "phenanthr", "acridin", "carbazol", "xanthen", "pyren", "fluoren", "phenazin", "phenothiazin", "phenoxazin", "pheno", "phenaz", "phenarsa", "phenarsi", "pentalen", "cyclobuta", "cyclopropa", "cycloocta", "cyclonona", "cyclodeca", "cycloundeca", "cyclododeca", "cyclotrideca", "cyclotetradeca", "cyclohexadeca", "indolizin", "chromen", "chrom",
        // Rings with phosphorus, arsenic, silicon or germanium: "phosphinino(3,2-b)pyran".
        "phosph", "ars", "sil", "germ", "bor", "as-indacen", "s-indacen",
        // Three of one component: "tribenzo(a,c,e)(7)annulene".
        "tribenz",
    ];
    // Also the primed letter of a multiparent name: "benzo(1,2-b:4,5-c')difuran".
    // A large ring has letters past "n": "dibenzo(g,p)(1,3,6,9,12,15,18)heptaoxacycloicosine".
    let mut has_descriptor = ('a'..='n').any(|l| s.contains(&format!("-{})", l)) || s.contains(&format!("({})", l)) || s.contains(&format!("-{}')", l))) || ('a'..='z').any(|l| s.contains(&format!(",{})", l)));
    // An annulene base takes no fusion letter at all: "benzo(8)annulene".
    has_descriptor = has_descriptor || s.contains(")annulen");
    // A peri fusion writes its letters together: "(3,2,1-de)", "(2,1,8-mna)", "(de)".
    if !has_descriptor {
        let b = s.as_bytes();
        has_descriptor = (0..b.len()).any(|i| {
            if b[i] != b'-' && b[i] != b'(' {
                return false;
            }
            let run = b[i + 1..].iter().take_while(|c| c.is_ascii_lowercase()).count();
            // In a multiparent name the letters of the first parent end at a colon:
            // "(2,1,6-cd:3,4,5-c'd')".
            (2..=4).contains(&run) && b.get(i + 1 + run) == Some(&b')') || (1..=4).contains(&run) && b[i] == b'-' && b.get(i + 1 + run) == Some(&b':')
        });
    }
    // A multiparent name may end at a parenthesis: "…bis((1,4)oxathiine)".
    let multi_end = s.contains("bis(") || s.contains("tris(");
    for st in 0..s.len() {
        if !s.is_char_boundary(st) {
            continue;
        }
        let rest = &s[st..];
        let lead_digit = b[st].is_ascii_digit() && (st == 0 || matches!(b[st - 1], b'-' | b'(' | b' ' | b','));
        if !lead_digit && !starts.iter().any(|w| rest.starts_with(w)) {
            continue;
        }
        // Benzo names: "2,1,3-benzothiadiazole" (the locants start the name).
        if b[st].is_ascii_digit() && (st == 0 || !b[st - 1].is_ascii_digit()) {
            if let Some(dash) = rest.find('-') {
                let locs = &rest[..dash];
                if locs.chars().all(|c| c.is_ascii_digit() || c == ',') {
                    let after = &rest[dash + 1..];
                    for head in ["benzo", "benz"] {
                        let Some(stem_text) = after.strip_prefix(head) else { continue };
                        for end in 3..=stem_text.len().min(44) {
                            if !stem_text.is_char_boundary(end) {
                                continue;
                            }
                            let stem = &stem_text[..end];
                            let next = stem_text[end..].chars().next();
                            for (form, full) in [(stem.to_string(), true), (format!("{}e", stem), false)] {
                                if full && next.is_some_and(|c| c.is_ascii_alphabetic()) {
                                    continue;
                                }
                                if !full && !next.is_some_and(|c| c == '-' || "aeiouy".contains(c)) {
                                    continue;
                                }
                                let text = format!("{}-{}{}", locs, head, form);
                                if let Some(t) = construct_benzo(locs, &form, &text) {
                                    out.push(Reading { template: t, start: st, end: st + dash + 1 + head.len() + end, full, doubles: Vec::new() });
                                }
                            }
                        }
                    }
                }
            }
        }
        // Fusion names with a descriptor: "pyrazolo(1,5-a)pyrimidine", "(1,2,4)triazolo(…)".
        if !has_descriptor || lead_digit {
            continue;
        }
        // (The longest fusion names of the book run to some hundred characters:
        // "thieno(2',3':3,4)cyclopenta(1,2-e)furo(3',4':6,7)cyclohepta(1,2-b:5,4-b')dipyridine".)
        for end in st + 8..=s.len().min(st + 110) {
            if !s.is_char_boundary(end) {
                continue;
            }
            let text = &s[st..end];
            // "…bis((1,4)oxathiine)" ends at its parenthesis.
            let bis = multi_end && text.ends_with(')') && text[..text.len() - 1].ends_with(|c: char| c.is_ascii_lowercase()) && (text.contains(")bis(") || text.contains(")tris("));
            if !(text.ends_with(|c: char| c.is_ascii_alphabetic()) || bis) || !text.contains(')') {
                continue;
            }
            let next = s[end..].chars().next();
            for (form, full) in [(text.to_string(), true), (format!("{}e", text), false)] {
                if bis && !full {
                    continue;
                }
                if full && next.is_some_and(|c| c.is_ascii_alphabetic()) {
                    continue;
                }
                if !full && !next.is_some_and(|c| c == '-' || "aeiouy".contains(c)) {
                    continue;
                }
                if let Some(t) = construct(&form).or_else(|| crate::fused3::construct(&form)).or_else(|| crate::fusedn::construct(&form)) {
                    out.push(Reading { template: t, start: st, end, full, doubles: Vec::new() });
                    // Replacement prefixes in front of a hydrocarbon's fusion name:
                    // "1,7-dioxacyclopenta(cd)indene" (P-25.5.1.1).
                    let (from, repl) = crate::spirofused::read_replacement(s, st);
                    if from < st && !repl.is_empty() && t.atoms.iter().all(|a| a.0 == 6) {
                        let mut els: Vec<u8> = t.atoms.iter().map(|a| a.0).collect();
                        let labels: Vec<String> = t.atoms.iter().map(|a| a.1.to_string()).collect();
                        let placed = repl.iter().all(|(l, el)| match labels.iter().position(|x| x == l) {
                            Some(k) if els[k] == 6 => {
                                els[k] = *el;
                                true
                            }
                            _ => false,
                        });
                        let bonds: Vec<(usize, usize)> = t.bonds.iter().map(|&(a, b)| (a as usize, b as usize)).collect();
                        if placed {
                            if let Some(ht) = crate::fusedn::replacement_text(&els, &labels, t.name).and_then(|name| crate::spirofused::keep(name, &els, &labels, &bonds, Vec::new(), Vec::new())) {
                                out.push(Reading { template: ht, start: from, end, full, doubles: Vec::new() });
                            }
                        }
                    }
                }
            }
        }
    }
    out
}
