//! Ring assemblies: two identical ring systems joined by a single bond, named with the prefix
//! "bi" before the name of the component ("1,1′-biphenyl", "2,2′-bipyridine", "1,2′-binaphthalene",
//! "1,1′-bi(cyclopropane)"), each component numbered its own way, one plain and one primed, with
//! the lowest locants the junction can take (P-28.1, P-28.2.1).

use crate::doc::Doc;
use crate::hetero::{locant_key, Template};
use std::collections::HashMap;
use std::sync::Mutex;

thread_local! {
    /// Set while a group is being named by putting it on a host molecule, where an assembly
    /// parent would swallow the host's own name ("4-phenylbenzoic acid" is the name wanted
    /// there, not "[1,1′-biphenyl]-4-carboxylic acid").
    static OFF: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Names the structure with no ring assembly taken as a parent.
pub(crate) fn without<T>(f: impl FnOnce() -> T) -> T {
    let was = OFF.with(|o| o.replace(true));
    let out = f();
    OFF.with(|o| o.set(was));
    out
}

/// One component of an assembly, weighed on its own.
pub(crate) struct Part {
    pub name: String,
    pub locs: Vec<String>,
    pub maps: Vec<Vec<usize>>,
    /// No double bonds of its own, so the assembly takes no hydro prefixes either.
    pub saturated: bool,
    /// Named as the hydrocarbon ring, its heteroatoms cited by 'a' prefixes in front of the
    /// assembly's name (P-28.4).
    replaced: bool,
    /// Taken as the fully unsaturated ring whatever hydrogen the drawing gives it: the assembly
    /// has to account for the hydrogen itself, by indicated hydrogen alone (P-28.2.3).
    mancude: bool,
}


/// The 'a' prefixes of an assembly's heteroatoms, in the order of the elements' seniority, each
/// with its locants: "3′-oxa-2-thia-", "5,6′-diaza-" (P-28.4.2).
pub(crate) fn a_text(els: &[u8], locants: &[String]) -> Option<String> {
    let table = crate::spirofused::HETERO;
    let mut hs: Vec<(usize, u32, &str)> = Vec::new();
    for (k, &e) in els.iter().enumerate() {
        if e != 6 {
            hs.push((table.iter().position(|h| h.0 == e)?, locant_key(&locants[k]), locants[k].as_str()));
        }
    }
    hs.sort();
    let mut out = String::new();
    let mut k = 0;
    while k < hs.len() {
        let group: Vec<&str> = hs.iter().filter(|h| h.0 == hs[k].0).map(|h| h.2).collect();
        out += &format!("{}-{}{}-", group.join(","), crate::rules::MULT.get(group.len())?, table[hs[k].0].1);
        k += group.len();
    }
    Some(out)
}

/// The template and the numberings for an assembly of two ring systems joined at `ja`–`jb`, by
/// a single bond or a double one ("1,1′-bi(cyclopentylidene)", P-28.2.2). `a` and `b` are the
/// two systems' atoms, and the bonds come from the document itself.
pub(crate) fn name_system(d: &Doc, a: &[usize], b: &[usize], ja: usize, jb: usize) -> Option<(&'static Template, Vec<Vec<usize>>)> {
    name_system_as(d, a, b, ja, jb, true)
}

/// `strict`: the drawing's own hydrogens have to be the ones the name states. The reader builds
/// its template from two rings drawn any way, and asks without.
fn name_system_as(d: &Doc, a: &[usize], b: &[usize], ja: usize, jb: usize, strict: bool) -> Option<(&'static Template, Vec<Vec<usize>>)> {
    if a.len() != b.len() || a.len() < 3 || a.len() > 30 || OFF.with(|o| o.get()) {
        return None;
    }
    let dbl = d.find_bond(ja, jb).is_some_and(|k| d.bonds[k].order == 2);
    let pa = component(d, a, dbl, strict)?;
    let pb = component(d, b, dbl, strict)?;
    // The components must be the same ring system, which is what makes this an assembly.
    if pa.name != pb.name || pa.locs != pb.locs || pa.saturated != pb.saturated {
        return None;
    }
    let (name_a, locs_a) = (&pa.name, &pa.locs);
    // The junction takes the lowest locant each component's own numbering allows, and the one
    // with the lower of the two is the component written without primes.
    let junction = |maps: &[Vec<usize>], j: usize| -> Option<String> {
        maps.iter().filter_map(|m| m.iter().position(|&x| x == j).map(|k| locs_a[k].clone())).min_by_key(|l| locant_key(l))
    };
    let la = junction(&pa.maps, ja)?;
    let lb = junction(&pb.maps, jb)?;
    let swap = locant_key(&lb) < locant_key(&la);
    let (lf, ls) = if swap { (lb, la) } else { (la, lb) };
    let (jf, js) = if swap { (jb, ja) } else { (ja, jb) };
    let (mf, ms) = if swap { (&pb.maps, &pa.maps) } else { (&pa.maps, &pb.maps) };
    // "biphenyl" is the retained name of the assembly of two benzene rings (P-28.2.1); the
    // others take the name of the parent hydride, in parentheses where it could be read as a
    // von Baeyer name or carries locants of its own. Joined by a double bond the components
    // are "ylidene" groups: "bi(cyclopentylidene)", "bi(bicyclo[2.2.1]heptanylidene)",
    // "bifuranylidene".
    // ("2,2′-bi-3,1,5-benzoxadiarsepine", "3,3′-bipyrano[3,2-e][1,4]dioxepine", "5,5′-bi-1,2-oxazole",
    // but "2,2′-bi(bicyclo[2.2.2]octane)".)
    let enclosed = name_a.contains("cyclo[") || name_a.starts_with("cyclo") && !name_a.contains('[') || name_a.contains("spiro") || dbl && (name_a.contains('[') || name_a.contains('-'));
    let word = if dbl {
        let base = match name_a.strip_suffix("ane").filter(|_| name_a.starts_with("cyclo")) {
            Some(x) => x,
            None => name_a.strip_suffix('e').unwrap_or(name_a),
        };
        if enclosed { format!("({}ylidene)", base) } else { format!("{}ylidene", base) }
    } else if name_a == "benzene" {
        "phenyl".to_string()
    } else if enclosed {
        format!("({})", name_a)
    } else if name_a.starts_with(|c: char| c.is_ascii_digit()) {
        format!("-{}", name_a)
    } else {
        name_a.clone()
    };
    let n = locs_a.len();
    // The prime stands after the number and before a letter: "3′a" (P-28.2.3).
    let primed = |l: &str| -> String {
        let k = l.find(|c: char| !c.is_ascii_digit()).unwrap_or(l.len());
        format!("{}′{}", &l[..k], &l[k..])
    };
    let locants: Vec<String> = locs_a.iter().cloned().chain(locs_a.iter().map(|l| primed(l))).collect();
    // Every numbering the junction locants allow: the first component's atoms in its numbering
    // order, then the second's with primed locants. Where both junctions take the same locant
    // either component may be the primed one.
    let at = |m: &[usize], j: usize, l: &str| m.iter().position(|&x| x == j).is_some_and(|k| locs_a[k] == l);
    let mut cands: Vec<Vec<usize>> = Vec::new();
    let mut pairs: Vec<(&Vec<Vec<usize>>, usize, &Vec<Vec<usize>>, usize)> = vec![(mf, jf, ms, js)];
    if lf == ls {
        pairs.push((ms, js, mf, jf));
    }
    for (m0s, j0, m1s, j1) in pairs {
        for m0 in m0s.iter().filter(|m| at(m, j0, &lf)) {
            for m1 in m1s.iter().filter(|m| at(m, j1, &ls)) {
                let whole: Vec<usize> = m0.iter().chain(m1.iter()).copied().collect();
                if !cands.contains(&whole) && cands.len() < 400 {
                    cands.push(whole);
                }
            }
        }
    }
    // Heteroatoms cited by 'a' prefixes take the lowest locants the junction leaves them, all
    // together first and then in the order of the elements' seniority: "3′-oxa-2-thia-…", the
    // set 2,3′ being lower than 2′,3 (P-28.4.2).
    let replaced = pa.replaced || pb.replaced;
    let rank = |e: u8| crate::spirofused::HETERO.iter().position(|h| h.0 == e).unwrap_or(99);
    let key = |w: &[usize]| -> (Vec<u32>, Vec<(usize, u32)>) {
        if !replaced {
            return Default::default();
        }
        let mut hs: Vec<(usize, u32)> = w.iter().enumerate().filter(|&(_, &i)| d.atoms[i].el != 6).map(|(k, &i)| (rank(d.atoms[i].el), locant_key(&locants[k]))).collect();
        hs.sort();
        let mut set: Vec<u32> = hs.iter().map(|h| h.1).collect();
        set.sort();
        (set, hs)
    };
    let best = cands.iter().map(|w| key(w)).min()?;
    let maps: Vec<Vec<usize>> = cands.into_iter().filter(|w| key(w) == best).take(48).collect();
    let whole = maps.first()?.clone();
    // The template: the atoms in that order, each component's own bonds and the junction.
    let els: Vec<u8> = whole.iter().map(|&i| d.atoms[i].el).collect();
    let mut bonds: Vec<(u8, u8)> = Vec::new();
    for off in [0, n] {
        let order = &whole[off..off + n];
        for (x, &i) in order.iter().enumerate() {
            for (y, &j) in order.iter().enumerate() {
                if x < y && d.find_bond(i, j).is_some() {
                    bonds.push(((off + x) as u8, (off + y) as u8));
                }
            }
        }
    }
    let inner: Vec<(usize, usize)> = bonds.iter().map(|&(x, y)| (x as usize, y as usize)).collect();
    let pf = whole.iter().position(|&x| x == ja)?;
    let ps = whole.iter().position(|&x| x == jb)?;
    let (pf, ps) = (pf.min(ps), pf.max(ps));
    bonds.push((pf as u8, ps as u8));
    let prefix = if replaced { a_text(&els, &locants)? } else { String::new() };
    let name = format!("{}{},{}-bi{}", prefix, lf, primed(&ls), word);
    // Indicated hydrogen is the assembly's own: the components are taken without theirs, the
    // double bonds are laid in with the junction where it is, and what stays saturated is
    // cited in front of the whole name ("6H,6′H-2,2′-bipyran", "1,1′-bipyrrole", P-28.2.3).
    let sat = pa.saturated;
    let tdeg = |k: usize| bonds.iter().filter(|b| b.0 as usize == k || b.1 as usize == k).count();
    let wants = |k: usize| crate::spirofused::needs_double(els[k], tdeg(k)) && !(dbl && (k == pf || k == ps));
    let indicated = if sat {
        0
    } else {
        let want: Vec<usize> = (0..2 * n).filter(|&k| wants(k)).collect();
        crate::spirofused::indicated_for(&want, &inner)?
    };
    if strict && !sat && (pa.mancude || pb.mancude || dbl) {
        // Hydro prefixes on an assembly are another matter: here the drawing has to be the
        // assembly itself, with no more saturated positions than its indicated hydrogen.
        let inside = |i: usize| a.contains(&i) || b.contains(&i);
        let unsat = |i: usize| {
            d.bonds.iter().any(|bd| ((bd.a == i && inside(bd.b)) || (bd.b == i && inside(bd.a))) && (bd.order == 2 || bd.stereo == crate::doc::Stereo::Dashed))
        };
        if (0..2 * n).filter(|&k| wants(k) && !unsat(whole[k])).count() != indicated {
            return None;
        }
    }
    let tpl = kept(&name, &els, &locants, bonds, sat, indicated, dbl.then_some((pf, ps)));
    Some((tpl, maps))
}

/// The numerals of assemblies of three and more ring systems (P-14.2.3).
const NUMERALS: [&str; 11] = ["", "", "bi", "ter", "quater", "quinque", "sexi", "septi", "octi", "novi", "deci"];

/// The longest assembly named: P-28.5 leaves those of more than six ring systems to phane
/// nomenclature in preferred names, and keeps these numerals for general ones.
pub(crate) const LONGEST: usize = 10;

/// A composite locant: the ring's number and, raised, the place in that ring (P-28.3.1).
fn composite(ring: usize, at: &str) -> Option<String> {
    let mut out = (ring + 1).to_string();
    for c in at.chars() {
        match c.to_digit(10) {
            Some(d) => out.push("⁰¹²³⁴⁵⁶⁷⁸⁹".chars().nth(d as usize)?),
            None => out.push(crate::hetero::SUP_LETTERS.iter().find(|x| x.0 == c)?.1),
        }
    }
    Some(out)
}

/// What makes two ring systems components of one assembly: the same name, the same numbering,
/// the same degree of unsaturation.
pub(crate) fn kind_of(d: &Doc, atoms: &[usize]) -> Option<String> {
    if atoms.len() < 3 || atoms.len() > 30 || OFF.with(|o| o.get()) {
        return None;
    }
    let p = component(d, atoms, false, true)?;
    Some(format!("{}|{}|{}|{}", p.name, p.locs.join(","), p.saturated, p.replaced))
}

/// An unbranched assembly of three or more ring systems, with the key its junction locants are
/// compared by.
pub(crate) struct Chain {
    pub template: &'static Template,
    pub maps: Vec<Vec<usize>>,
    /// The junction locants: all together in ascending order, then as they are cited.
    pub key: (Vec<u32>, Vec<u32>),
}

/// The template and the numberings of ring systems joined in a row by single bonds: "1¹,2¹:2⁴,3¹-
/// terphenyl", "1²,2²:2⁶,3²-terpyridine" (P-28.3). `rings` in their order along the row, `joints`
/// the atoms each is joined to the next by.
pub(crate) fn name_chain(d: &Doc, rings: &[Vec<usize>], joints: &[(usize, usize)]) -> Option<Chain> {
    let k = rings.len();
    if k < 3 || k > LONGEST || joints.len() + 1 != k || OFF.with(|o| o.get()) {
        return None;
    }
    let parts: Vec<Part> = rings.iter().map(|r| component(d, r, false, true)).collect::<Option<_>>()?;
    let first = &parts[0];
    if parts.iter().any(|p| p.name != first.name || p.locs != first.locs || p.saturated != first.saturated) || parts.iter().any(|p| p.replaced) {
        return None;
    }
    let (n, sat) = (first.locs.len(), first.saturated);
    let place = |m: &[usize], a: usize| m.iter().position(|&x| x == a).map(|p| locant_key(&first.locs[p]));
    // One direction along the row: for each ring the numberings that give its junctions the
    // lowest locants, together first and then in the order they are cited.
    let way = |back: bool| -> Option<((Vec<u32>, Vec<u32>), Vec<Vec<Vec<usize>>>)> {
        let order: Vec<usize> = if back { (0..k).rev().collect() } else { (0..k).collect() };
        let enter = |x: usize| -> Option<usize> {
            let r = order[x];
            (x > 0).then(|| if back { joints[r].0 } else { joints[r - 1].1 })
        };
        let leave = |x: usize| -> Option<usize> {
            let r = order[x];
            (x + 1 < k).then(|| if back { joints[r - 1].1 } else { joints[r].0 })
        };
        let (mut set, mut cited, mut maps) = (Vec::new(), Vec::new(), Vec::new());
        for x in 0..k {
            let at: Vec<usize> = enter(x).into_iter().chain(leave(x)).collect();
            let keyed: Vec<((Vec<u32>, Vec<u32>), &Vec<usize>)> = parts[order[x]]
                .maps
                .iter()
                .filter_map(|m| {
                    let c: Vec<u32> = at.iter().map(|&a| place(m, a)).collect::<Option<_>>()?;
                    let mut s = c.clone();
                    s.sort();
                    Some(((s, c), m))
                })
                .collect();
            let best = keyed.iter().map(|x| &x.0).min()?.clone();
            let mut mine: Vec<Vec<usize>> = Vec::new();
            for (key, m) in &keyed {
                if *key == best && !mine.contains(m) {
                    mine.push((*m).clone());
                }
            }
            // A ring with nothing on it but its neighbours reads the same whichever way round.
            let bare = |a: usize| {
                let own = &rings[order[x]];
                d.atoms[a].el == 6 && d.atoms[a].isotope == 0 && d.atoms[a].charge == 0 && (at.contains(&a) || d.neighbors(a).iter().all(|b| own.contains(b)))
            };
            if !sat && rings[order[x]].iter().all(|&a| bare(a)) {
                mine.truncate(1);
            }
            let ring = |v: &Vec<u32>| -> Vec<u32> { v.iter().map(|q| (x as u32 + 1) * 128 * 32 + q).collect() };
            set.extend(ring(&best.0));
            cited.extend(ring(&best.1));
            maps.push(mine);
        }
        Some(((set, cited), maps))
    };
    let (one, two) = (way(false)?, way(true)?);
    let key = one.0.clone().min(two.0.clone());
    let mut whole: Vec<Vec<usize>> = Vec::new();
    for (own, per_ring) in [one, two] {
        if own != key {
            continue;
        }
        let mut all: Vec<Vec<usize>> = vec![Vec::new()];
        for ring in &per_ring {
            all = all.iter().flat_map(|head| ring.iter().map(move |m| head.iter().chain(m.iter()).copied().collect::<Vec<usize>>())).take(256).collect();
        }
        for m in all {
            if !whole.contains(&m) {
                whole.push(m);
            }
        }
    }
    let lead = whole.first()?.clone();
    let locants: Vec<String> = (0..k).flat_map(|r| first.locs.iter().map(move |l| composite(r, l))).collect::<Option<_>>()?;
    let mut links: Vec<(usize, usize)> = joints
        .iter()
        .map(|&(a, b)| {
            let (x, y) = (lead.iter().position(|&q| q == a)?, lead.iter().position(|&q| q == b)?);
            Some((x.min(y), x.max(y)))
        })
        .collect::<Option<_>>()?;
    links.sort();
    let junctions = links.iter().map(|&(x, y)| format!("{},{}", locants[x], locants[y])).collect::<Vec<_>>().join(":");
    let name = format!("{}-{}{}", junctions, NUMERALS[k], repeated(&first.name));
    let mancude = parts.iter().any(|p| p.mancude);
    let template = chain_template(d, &lead, n, &links, &name, &locants, sat, mancude)?;
    Some(Chain { template, maps: whole, key })
}

/// The name of the ring as it follows the numeral: "phenyl" for benzene (P-28.3.2), "pyridine",
/// "cyclohexane", and in enclosing marks a name that begins with locants of its own.
fn repeated(name: &str) -> String {
    if name == "benzene" {
        "phenyl".to_string()
    } else if name.starts_with(|c: char| c.is_ascii_digit()) {
        format!("({name})")
    } else {
        name.to_string()
    }
}

/// The template of an assembly of three or more rings, its atoms in the order of `whole` (each
/// ring's `n` atoms together). `strict`: the drawing has to be the assembly itself, with no more
/// saturated places than its indicated hydrogen.
#[allow(clippy::too_many_arguments)]
fn chain_template(d: &Doc, whole: &[usize], n: usize, links: &[(usize, usize)], name: &str, locants: &[String], sat: bool, strict: bool) -> Option<&'static Template> {
    let els: Vec<u8> = whole.iter().map(|&i| d.atoms[i].el).collect();
    let mut inner: Vec<(usize, usize)> = Vec::new();
    for off in (0..whole.len()).step_by(n) {
        for x in off..off + n {
            for y in x + 1..off + n {
                if d.find_bond(whole[x], whole[y]).is_some() {
                    inner.push((x, y));
                }
            }
        }
    }
    let bonds: Vec<(u8, u8)> = inner.iter().chain(links).map(|&(x, y)| (x as u8, y as u8)).collect();
    let tdeg = |q: usize| bonds.iter().filter(|b| b.0 as usize == q || b.1 as usize == q).count();
    let wants = |q: usize| crate::spirofused::needs_double(els[q], tdeg(q));
    let indicated = if sat {
        0
    } else {
        // (Ring by ring: no double bond goes from one to the next.)
        let mut sum = 0;
        for off in (0..whole.len()).step_by(n) {
            let want: Vec<usize> = (off..off + n).filter(|&q| wants(q)).collect();
            let own: Vec<(usize, usize)> = inner.iter().copied().filter(|b| b.0 >= off && b.0 < off + n).collect();
            sum += crate::spirofused::indicated_for(&want, &own)?;
        }
        sum
    };
    if strict && !sat {
        let unsat = |i: usize| d.bonds.iter().any(|bd| (bd.a == i || bd.b == i) && whole.contains(&bd.a) && whole.contains(&bd.b) && (bd.order == 2 || bd.stereo == crate::doc::Stereo::Dashed));
        if (0..whole.len()).filter(|&q| wants(q) && !unsat(whole[q])).count() != indicated {
            return None;
        }
    }
    Some(kept(name, &els, locants, bonds, sat, indicated, None))
}

/// Whether the component ring has no double bonds of its own, so that the assembly takes no
/// hydro prefixes either ("1,1′-bi(cyclopropane)", "1,1′-bipiperidine").
pub(crate) fn saturated(d: &Doc, atoms: &[usize]) -> bool {
    !atoms.iter().any(|&i| {
        atoms.iter().any(|&j| {
            d.find_bond(i, j).is_some_and(|k| d.bonds[k].order > 1 || d.bonds[k].stereo == crate::doc::Stereo::Dashed)
        })
    })
}

/// A component's own name, the locants of its numbering and every numbering it allows. The atoms
/// come back in each numbering's order.
fn component(d: &Doc, atoms: &[usize], dbl: bool, strict: bool) -> Option<Part> {
    // The component on its own, its atoms in the order given here so that the numberings can be
    // read back to the document's own atoms.
    let back: Vec<usize> = atoms.to_vec();
    let mut sub = Doc::default();
    for &i in &back {
        let mut a = d.atoms[i].clone();
        a.hydrogens = None;
        // The component is weighed as the plain ring: a charge on it is the assembly's own,
        // written as a suffix on the whole ("[4,4′-bipyridine]-1,1′-diium", P-73.2.1).
        a.charge = 0;
        sub.atoms.push(a);
    }
    for (x, &i) in back.iter().enumerate() {
        for (y, &j) in back.iter().enumerate() {
            if x < y && let Some(k) = d.find_bond(i, j) {
                let mut b = d.bonds[k].clone();
                b.a = x;
                b.b = y;
                sub.bonds.push(b);
            }
        }
    }
    let name = crate::iupac::ring_name_only(&sub)?;
    let own = |maps: Vec<Vec<usize>>| -> Vec<Vec<usize>> { maps.into_iter().map(|m| m.into_iter().map(|k| back[k]).collect()).collect() };
    let plain = saturated(d, atoms);
    // A heterocycle named by replacement, a von Baeyer system or a ring of more than ten
    // members, is weighed as its hydrocarbon: the assembly is the hydrocarbon's, and the 'a'
    // prefixes go in front of it ("3,3′-dioxa-1,1′-bi(cyclotetradecane)", P-28.4.1).
    if plain && sub.atoms.iter().any(|a| a.el != 6) {
        let mut c = sub.clone();
        for a in c.atoms.iter_mut() {
            a.el = 6;
        }
        if let Some(cname) = crate::iupac::ring_name_only(&c)
            && cname != name
            && name.ends_with(&cname)
            && (cname.starts_with("cyclo") || cname.contains('['))
        {
            let pre = &name[..name.len() - cname.len()];
            if !pre.contains("H-") && !pre.contains("hydro") && !pre.contains('λ') && !pre.contains(' ') {
                let (locs, maps) = crate::iupac::ring_numberings(&c)?;
                return Some(Part { name: cname, locs, maps: own(maps), saturated: true, replaced: true, mancude: false });
            }
        }
    }
    let clean = !(name.contains("H-") || name.contains(' ') || name.contains("hydro"));
    // A ring with indicated hydrogen of its own, or one that is a dihydro compound only while
    // it stands alone ("2H-1,2′-bipyridine", "3a,3′a-biindene"), goes in under the name of the
    // fully unsaturated ring; and so does a ring joined by a double bond.
    let tpl = crate::iupac::ring_template(&sub).filter(|t| !t.saturated && t.fixed_prefix.is_none() && !t.name.contains(' ') && !t.name.contains("H-"));
    if let Some(t) = tpl.filter(|t| (!clean || dbl) && !name.contains('λ') && name.ends_with(t.name)) {
        let (locs, maps) = crate::iupac::ring_numberings(&sub)?;
        return Some(Part { name: t.name.to_string(), locs, maps: own(maps), saturated: false, replaced: false, mancude: true });
    }
    if !clean || (dbl && strict && !plain) {
        return None;
    }
    // (Rings of this kind are assembled as the saturated ring, with their double bonds as
    // endings, "[1,1′-bi(cyclohexane)]-1,1′-diene" (P-31.1.7.1), which is not done here yet:
    // "1-(cyclohex-1-en-1-yl)cyclohex-1-ene" names the compound as well.)
    let links = sub.bonds.len();
    // ("(Z)-cyclooctene" is such a ring as well.)
    if !plain && !dbl && (name.contains("cyclo[") || (crate::iupac::split_descriptors(&name).1.starts_with("cyclo") && links == sub.atoms.len())) {
        return None;
    }
    let (locs, maps) = crate::iupac::ring_numberings(&sub)?;
    Some(Part { name, locs, maps: own(maps), saturated: plain, replaced: false, mancude: false })
}

/// A ring system of a larger drawing under its own name, as a phane parent takes it.
pub(crate) fn ring_part(d: &Doc, atoms: &[usize]) -> Option<Part> {
    component(d, atoms, false, true)
}

/// Whether this template is a ring assembly's, whose name carries the junction locants and is
/// therefore enclosed where a suffix or a free valence follows it (P-16.3.3).
pub(crate) fn is_assembly(t: &Template) -> bool {
    MADE.lock().unwrap_or_else(|e| e.into_inner()).as_ref().is_some_and(|v| v.iter().any(|x| std::ptr::eq(x.0, t)))
}

/// The two junction positions of an assembly joined by a double bond: they hold that bond, and
/// take no ring double bond, hydro prefix or indicated hydrogen.
pub(crate) fn ylidene(t: &Template) -> Option<(usize, usize)> {
    MADE.lock().unwrap_or_else(|e| e.into_inner()).as_ref().and_then(|v| v.iter().find(|x| std::ptr::eq(x.0, t)).and_then(|x| x.1))
}

static MADE: Mutex<Option<Vec<(&'static Template, Option<(usize, usize)>)>>> = Mutex::new(None);

/// The kept template for an assembly's name, made the first time it is wanted.
fn kept(name: &str, elements: &[u8], locants: &[String], mut bonds: Vec<(u8, u8)>, saturated: bool, indicated: usize, double: Option<(usize, usize)>) -> &'static Template {
    static KEPT: Mutex<Option<HashMap<String, &'static Template>>> = Mutex::new(None);
    let mut kept = KEPT.lock().unwrap_or_else(|e| e.into_inner());
    let kept = kept.get_or_insert_with(HashMap::new);
    let key = format!("{}|{:?}|{:?}|{:?}|{:?}", name, elements, locants, bonds, double);
    if let Some(t) = kept.get(&key) {
        return t;
    }
    bonds.sort();
    let atoms: Vec<(u8, &'static str)> = elements
        .iter()
        .zip(locants)
        .map(|(&e, l)| (e, &*Box::leak(l.clone().into_boxed_str())))
        .collect();
    let t: &'static Template = Box::leak(Box::new(Template {
        name: Box::leak(name.to_string().into_boxed_str()),
        atoms: Box::leak(atoms.into_boxed_slice()),
        bonds: Box::leak(bonds.into_boxed_slice()),
        indicated,
        saturated,
        fixed_prefix: None,
    }));
    kept.insert(key, t);
    MADE.lock().unwrap_or_else(|e| e.into_inner()).get_or_insert_with(Vec::new).push((t, double));
    t
}

/// An assembly's name found in a name being read, with the template it stands for.
pub struct Reading {
    pub template: &'static Template,
    pub start: usize,
    pub end: usize,
    pub full: bool,
    /// The junction of an assembly joined by a double bond, as template positions.
    pub double: Option<(usize, usize)>,
}

/// The 'a' prefixes written before an assembly's junction locants, which begin at `st`:
/// "3'-oxa-2-thia-1,1'-bi(cyclotetradecane)". Where they begin, and each locant's element.
fn a_prefixes(s: &str, st: usize) -> (usize, Vec<(String, u8)>) {
    let mut p = st;
    let mut out = Vec::new();
    loop {
        let Some(h) = s[..p].strip_suffix('-') else { break };
        let Some(&(el, w)) = crate::spirofused::HETERO.iter().find(|x| h.ends_with(x.1)) else { break };
        let mut body = &h[..h.len() - w.len()];
        for m in ["tetra", "tri", "di"] {
            if let Some(x) = body.strip_suffix(m) {
                body = x;
                break;
            }
        }
        let Some(body) = body.strip_suffix('-') else { break };
        let q = body.len() - body.chars().rev().take_while(|c| c.is_ascii_digit() || *c == ',' || *c == '\'').count();
        let locs: Vec<&str> = body[q..].split(',').collect();
        if locs.iter().any(|l| l.is_empty() || !l.starts_with(|c: char| c.is_ascii_digit())) {
            break;
        }
        out.extend(locs.iter().map(|l| (l.to_string(), el)));
        p = q;
    }
    (p, out)
}

/// The ring assemblies a name holds: "(1,1'-biphenyl)-4,4'-diamine", "4-methoxy-1,1'-biphenyl",
/// "2,2'-bipyridine", "1,1'-bi(cyclopropane)". The name comes in with its enclosing marks written
/// as parentheses and its primes as apostrophes.
pub fn read(s: &str) -> Vec<Reading> {
    let mut out = read_chains(s);
    let b = s.as_bytes();
    for pos in s.match_indices("bi").map(|x| x.0) {
        // The junction locants stand before it: "1,1'-bi…", "2,3'-bi…".
        let Some(h) = s[..pos].strip_suffix('-') else { continue };
        // Two locants, the second primed, a letter after the number and its prime: "3a,3'a".
        let hb = h.as_bytes();
        let mut st = hb.len();
        for _ in 0..2 {
            if st >= 2 && hb[st - 1].is_ascii_lowercase() && (hb[st - 2].is_ascii_digit() || hb[st - 2] == b'\'') {
                st -= 1;
            }
            while st > 0 && hb[st - 1] == b'\'' {
                st -= 1;
            }
            while st > 0 && hb[st - 1].is_ascii_digit() {
                st -= 1;
            }
            if st > 0 && hb[st - 1] == b',' && !h[st..].contains(',') {
                st -= 1;
            }
        }
        let Some((l1, l2)) = h[st..].split_once(',') else { continue };
        if l1.is_empty() || l1.contains('\'') || !l2.contains('\'') || l2.len() < 2 || !l1.starts_with(|c: char| c.is_ascii_digit()) || !l2.starts_with(|c: char| c.is_ascii_digit()) {
            continue;
        }
        let (l1, l2) = (l1.to_string(), l2.replace('\'', ""));
        let (st, hetero) = a_prefixes(s, st);
        let open = st > 0 && b[st - 1] == b'(';
        let start = if open { st - 1 } else { st };
        // The component's own name, in parentheses where it holds locants or could be read as a
        // von Baeyer name, and with or without its final "e" before a suffix.
        let tail = &s[pos + 2..];
        let mut forms: Vec<(String, usize)> = Vec::new();
        if let Some(inner) = tail.strip_prefix('(') {
            // The component's own name may hold parentheses ("bi(bicyclo(1.1.1)pentane)", as the
            // reader sees "bi(bicyclo[1.1.1]pentane)"), so the closing one is the matching one.
            let mut depth = 1usize;
            let mut k = None;
            for (x, c) in inner.char_indices() {
                match c {
                    '(' => depth += 1,
                    ')' => {
                        depth -= 1;
                        if depth == 0 {
                            k = Some(x);
                            break;
                        }
                    }
                    _ => {}
                }
            }
            if let Some(k) = k {
                forms.push((inner[..k].to_string(), k + 2));
            }
        } else {
            let k = tail.find(|c: char| !c.is_ascii_alphabetic()).unwrap_or(tail.len());
            if k >= 3 {
                forms.push((tail[..k].to_string(), k));
            }
            // A name with numbers or fusion letters of its own, without marks round it:
            // "2,2'-bi-3,1,5-benzoxadiarsepine", "3,3'-bipyrano(3,2-e)(1,4)dioxepine".
            let from = usize::from(tail.starts_with('-'));
            if tail[from..].starts_with(|c: char| c.is_ascii_digit()) && from == 1 || tail[k..].starts_with('(') || tail.starts_with('(') {
                let mut depth = 0i32;
                for (x, c) in tail.char_indices().skip(from) {
                    match c {
                        '(' => depth += 1,
                        ')' => depth -= 1,
                        _ => {}
                    }
                    let last = x + c.len_utf8() == tail.len() || !tail[x + c.len_utf8()..].starts_with(|n: char| n.is_ascii_alphabetic());
                    if depth < 0 || forms.len() > 12 {
                        break;
                    }
                    if depth == 0 && c.is_ascii_alphabetic() && last && x + 1 > k.max(from + 3) {
                        forms.push((tail[from..=x].to_string(), x + 1));
                    }
                }
            }
        }
        for (word, len) in forms {
            // With the component's final "e", without it before a vowel suffix, and the "e" kept
            // where the suffix should have dropped it, which is read as well
            // ("[1,1′-bipiperidine]-4-yl" beside "[1,1′-bipiperidin]-4-yl").
            let mut tries = vec![(word.clone(), true, false), (format!("{}e", word), false, false)];
            if word.ends_with('e') {
                tries.push((word.clone(), false, false));
            }
            // Joined by a double bond: "bi(cyclopentylidene)", "bifuranylidene".
            if let Some(base) = word.strip_suffix("ylidene").or_else(|| word.strip_suffix("yliden")) {
                tries.clear();
                // A cycloalkane loses its "ane", any other ring only its "e".
                let rings = if base.starts_with("cyclo") { vec![format!("{}ane", base)] } else { vec![format!("{}e", base), base.to_string()] };
                for c in rings {
                    tries.push((c.clone(), true, true));
                    tries.push((c, false, true));
                }
            }
            for (cname, full, dbl) in tries {
                let cname = if cname == "phenyl" { "benzene".to_string() } else if cname == "phenyle" { continue } else { cname };
                let mut end = pos + 2 + len;
                if end > s.len() || !s.is_char_boundary(end) {
                    continue;
                }
                if open {
                    if s[end..].starts_with(')') {
                        end += 1;
                    } else {
                        continue;
                    }
                }
                if full && s[end..].starts_with(|c: char| c.is_ascii_alphabetic()) {
                    continue;
                }
                let Some(tpl) = built(&cname, &l1, &l2, dbl, &hetero) else { continue };
                if out.iter().any(|r: &Reading| r.start == start && r.end == end && r.full == full && std::ptr::eq(r.template, tpl)) {
                    continue;
                }
                out.push(Reading { template: tpl, start, end, full, double: ylidene(tpl) });
            }
        }
    }
    out
}

/// The assemblies of three and more rings a name holds, with primed locants: "4-bromo-1,1':4',1''-
/// terphenyl", "(2,2':6',2''-terpyridin)-4'-yl". (Composite locants are written as primed ones
/// before a name comes here, `with_primes`.)
fn read_chains(s: &str) -> Vec<Reading> {
    let mut out: Vec<Reading> = Vec::new();
    for (k, word) in NUMERALS.iter().enumerate().skip(3) {
        for pos in s.match_indices(word).map(|x| x.0) {
            let Some(h) = s[..pos].strip_suffix('-') else { continue };
            // The junction locants: k − 1 pairs with a colon between them.
            let st = h.len() - h.chars().rev().take_while(|c| c.is_ascii_digit() || matches!(c, '\'' | ',' | ':') || matches!(c, 'a'..='h')).count();
            let joints: Option<Vec<((usize, String), (usize, String))>> = h[st..]
                .split(':')
                .map(|pair| {
                    let (x, y) = pair.split_once(',')?;
                    let one = |l: &str| -> Option<(usize, String)> {
                        let at: String = l.chars().filter(|c| *c != '\'').collect();
                        at.starts_with(|c: char| c.is_ascii_digit()).then(|| (l.matches('\'').count(), at))
                    };
                    Some((one(x)?, one(y)?))
                })
                .collect();
            let Some(joints) = joints.filter(|j| j.len() + 1 == k && j.iter().enumerate().all(|(x, p)| p.0.0 == x && p.1.0 == x + 1)) else { continue };
            let open = s[..st].ends_with('(');
            let start = if open { st - 1 } else { st };
            let tail = &s[pos + word.len()..];
            // The ring's own name: in enclosing marks, or up to whatever is no part of it. A
            // von Baeyer name has a bracket of its own.
            let mut forms: Vec<(String, usize)> = Vec::new();
            if tail.starts_with('(') {
                if let Some(e) = closing(tail) {
                    forms.push((tail[1..e].to_string(), e + 1));
                }
            } else {
                let mut e = tail.find(|c: char| !c.is_ascii_alphabetic()).unwrap_or(tail.len());
                if tail[..e].ends_with("cyclo") && tail[e..].starts_with('(') {
                    if let Some(c) = closing(&tail[e..]) {
                        let from = e + c + 1;
                        e = from + tail[from..].find(|c: char| !c.is_ascii_alphabetic()).unwrap_or(tail.len() - from);
                    }
                }
                forms.push((tail[..e].to_string(), e));
            }
            for (ring, len) in forms {
                // As a parent hydride, without its final "e" before a suffix, and with it there
                // all the same.
                let mut tries = vec![(ring.clone(), true), (format!("{ring}e"), false)];
                if ring.ends_with('e') {
                    tries.push((ring.clone(), false));
                }
                if ring == "phenyl" {
                    tries.push((ring.clone(), false));
                }
                for (cname, full) in tries {
                    let cname = if cname == "phenyl" { "benzene".to_string() } else { cname };
                    let mut end = pos + word.len() + len;
                    if open {
                        if !s[end..].starts_with(')') {
                            continue;
                        }
                        end += 1;
                    }
                    if full && s[end..].starts_with(|c: char| c.is_ascii_alphabetic()) {
                        continue;
                    }
                    let Some(template) = built_chain(&cname, &joints) else { continue };
                    out.push(Reading { template, start, end, full, double: None });
                }
            }
        }
    }
    out
}

/// Where the mark closes that a text opens with.
fn closing(s: &str) -> Option<usize> {
    let mut depth = 0i32;
    for (i, c) in s.char_indices() {
        match c {
            '(' => depth += 1,
            ')' => {
                depth -= 1;
                if depth == 0 {
                    return Some(i);
                }
            }
            _ => {}
        }
    }
    None
}

/// A ring assembly whose name leaves out the indicated hydrogen of its rings, or writes a ring
/// with locants of its own without enclosing marks: "2,2'-biimidazole" is 2,2′-bi(1H-imidazole),
/// not the compound with a double bond between the rings, and "2,2'-bi-1,3-benzoxazole" is
/// 2,2′-bi-1,3-benzoxazole.
pub(crate) fn usual_hydrogen(name: &str) -> Option<String> {
    for (at, _) in name.match_indices("-bi") {
        // The joint before it: "2,2'", "3a,3'a".
        let head = &name[..at];
        let from = head.len() - head.chars().rev().take_while(|c| c.is_ascii_digit() || matches!(c, ',' | '\'' | '′') || c.is_ascii_lowercase()).map(char::len_utf8).sum::<usize>();
        let Some((l1, l2)) = head[from..].rsplit_once(',') else { continue };
        let l1 = l1.rsplit(',').next().unwrap_or(l1);
        let number = |l: &str| l.starts_with(|c: char| c.is_ascii_digit());
        if !number(l1) || !number(l2) || l1.contains(['\'', '′']) || !l2.contains(['\'', '′']) || head[..from].trim_end_matches(['(', '[']).ends_with("H-") {
            continue;
        }
        let tail = &name[at + 3..];
        // The ring's own name, and what stands in the text for it.
        let (ring, len, marks) = if tail.starts_with('(') {
            let Some(e) = closing(tail) else { continue };
            (&tail[1..e], e + 1, true)
        } else if let Some(t) = tail.strip_prefix('-') {
            // "1H-", "1,3-", "4aH-", "1H-1,2,4-".
            let b = t.as_bytes();
            let mut locs = 0;
            while locs < b.len() && (b[locs].is_ascii_digit() || matches!(b[locs], b',' | b'-' | b'H') || matches!(b[locs], b'a' | b'b') && locs > 0 && b[locs - 1].is_ascii_digit()) {
                locs += 1;
            }
            let word = t[locs..].find(|c: char| !c.is_ascii_alphabetic()).unwrap_or(t.len() - locs);
            if locs == 0 || !t[..locs].ends_with('-') {
                continue;
            }
            (&t[..locs + word], 1 + locs + word, false)
        } else {
            let k = tail.find(|c: char| !c.is_ascii_alphabetic()).unwrap_or(tail.len());
            (&tail[..k], k, false)
        };
        if ring.len() < 4 || ring.contains("yliden") || ring.contains(['(', '[', '\'', '′']) {
            continue;
        }
        // ("3,3'-biindolyl", the old name of the compound.)
        let whole = at + 3 + len == name.len();
        let bare = ring.strip_suffix("yl").filter(|_| whole && !marks).map(|r| format!("{r}e"));
        let ring = bare.as_deref().unwrap_or(ring);
        let full = if ring.ends_with('e') { ring.to_string() } else { format!("{ring}e") };
        let Some(one) = crate::names::name_to_structure(&full).map(|d| crate::formats::expand_labels(&d)) else { continue };
        let in_rings: std::collections::HashSet<usize> = crate::chem::sssr(&one).into_iter().flatten().collect();
        if in_rings.len() != one.atoms.len() || one.fragments().len() != 1 {
            continue;
        }
        let stated = ring.contains("H-");
        let own = crate::names::structure_names(&one).0.unwrap_or_default();
        let h = own.split_once("H-").map(|x| x.0).filter(|h| !stated && h.starts_with(|c: char| c.is_ascii_digit()) && h.chars().all(|c| c.is_ascii_digit() || c.is_ascii_lowercase()));
        // (Rings joined by nitrogen atoms have the hydrogen there: "4,4'-bi(4H-1,2,4-triazole)".)
        let plain: String = l2.chars().filter(|c| !matches!(c, '\'' | '′')).collect();
        let on_nitrogen = |l: &str| {
            crate::iupac::ring_numberings(&one).is_some_and(|(locs, maps)| maps.first().is_some_and(|m| locs.iter().position(|x| x == l).is_some_and(|k| one.atoms[m[k]].el == 7)))
        };
        let h = h.map(|h| if l1 == plain && l1 != h && on_nitrogen(l1) { l1 } else { h });
        let text = match h {
            Some(h) => format!("({h}H-{ring})"),
            // (Nothing to add to a ring that is written as it should be.)
            None if marks || !ring.contains(|c: char| c.is_ascii_digit()) => continue,
            None => format!("({ring})"),
        };
        return Some(format!("{}{text}{}", &name[..at + 3], &tail[len..]));
    }
    None
}

/// The template of an assembly of three or more of the named ring, joined where the name says
/// and with the locants the name gives its rings: none, one, two primes.
fn built_chain(cname: &str, joints: &[((usize, String), (usize, String))]) -> Option<&'static Template> {
    let one = crate::names::name_to_structure(cname).or_else(|| ["1H-", "2H-", "3H-", "4H-"].iter().find_map(|h| crate::names::name_to_structure(&format!("{h}{cname}"))))?;
    let one = crate::formats::expand_labels(&one);
    let n = one.atoms.len();
    if n < 3 || n > 30 || one.atoms.iter().any(|a| a.el == 1) || crate::chem::sssr(&one).is_empty() {
        return None;
    }
    let (locs, maps) = crate::iupac::ring_numberings(&one)?;
    let mp = maps.first().filter(|m| m.len() == n)?;
    let k = joints.len() + 1;
    let at = |r: usize, l: &str| locs.iter().position(|x| x == l).map(|p| r * n + p);
    let mut d = Doc::default();
    for r in 0..k {
        for &a in mp {
            let mut x = one.atoms[a].clone();
            x.hydrogens = None;
            d.atoms.push(x);
        }
        for bd in &one.bonds {
            let mut nb = bd.clone();
            nb.a = r * n + mp.iter().position(|&x| x == bd.a)?;
            nb.b = r * n + mp.iter().position(|&x| x == bd.b)?;
            d.bonds.push(nb);
        }
    }
    let links: Vec<(usize, usize)> = joints.iter().map(|(x, y)| Some((at(x.0, &x.1)?, at(y.0, &y.1)?))).collect::<Option<_>>()?;
    let atoms: Vec<usize> = (0..n).collect();
    let sat = saturated(&d, &atoms);
    let whole: Vec<usize> = (0..k * n).collect();
    // The prime stands after the number and before a letter: "3''a".
    let locants: Vec<String> = (0..k)
        .flat_map(|r| {
            locs.iter().map(move |l| {
                let e = l.find(|c: char| !c.is_ascii_digit()).unwrap_or(l.len());
                format!("{}{}{}", &l[..e], "'".repeat(r), &l[e..])
            })
        })
        .collect();
    let junctions = links.iter().map(|&(x, y)| format!("{},{}", locants[x], locants[y])).collect::<Vec<_>>().join(":");
    chain_template(&d, &whole, n, &links, &format!("{}-{}{}", junctions, NUMERALS[k], repeated(cname)), &locants, sat, false)
}

/// A name with its composite locants written as primed ones, the way it is read: "[1¹,2¹:2⁴,3¹-
/// terphenyl]-1⁴,3³-diol" → "[1,1′:4′,1″-terphenyl]-4,3″-diol", "N¹⁴,N³⁴-diphenyl…" →
/// "N⁴,N⁴″-diphenyl…". None for a name with no such assembly.
pub(crate) fn with_primes(name: &str) -> Option<String> {
    const SUP: &str = "⁰¹²³⁴⁵⁶⁷⁸⁹";
    let c: Vec<char> = name.chars().collect();
    // The numeral of an assembly, right after a composite locant and a hyphen.
    let raised = |x: char| SUP.chars().position(|s| s == x).map(|d| char::from(b'0' + d as u8)).or_else(|| crate::hetero::SUP_LETTERS.iter().find(|l| l.1 == x).map(|l| l.0));
    let lower = name.to_lowercase();
    // (Not "N³-tert-butyl…" and "1¹-tert-butyl…": a butyl group.)
    let numeral = |i: usize, w: &str| {
        let head = lower[..i].trim_end_matches(|x| raised(x).is_some());
        head.len() < i && head.ends_with(|x: char| x.is_ascii_digit()) && !lower[i + 1 + w.len()..].starts_with("t-")
    };
    let rings = NUMERALS.iter().enumerate().skip(3).filter_map(|(k, w)| lower.match_indices(&format!("-{w}")).any(|(i, _)| numeral(i, w)).then_some(k)).max()?;
    let mut out = String::new();
    let mut i = 0;
    // Inside the descriptor of a von Baeyer or spiro name the raised numbers are bridgeheads.
    let mut skip = 0i32;
    while i < c.len() {
        let x = c[i];
        if skip > 0 {
            skip += i32::from("[(".contains(x)) - i32::from("])".contains(x));
            out.push(x);
            i += 1;
            continue;
        }
        if x == '[' && (out.ends_with("cyclo") || out.ends_with("spiro")) {
            skip = 1;
            out.push(x);
            i += 1;
            continue;
        }
        let digit = x.is_ascii_digit() && x != '0' && !(i > 0 && (c[i - 1].is_ascii_digit() || c[i - 1] == 'λ'));
        let mut e = i + 1;
        while e < c.len() && raised(c[e]).is_some() {
            e += 1;
        }
        if digit && e > i + 1 && raised(c[i + 1]).is_some_and(|r| r.is_ascii_digit()) {
            let ring = x.to_digit(10)? as usize;
            if ring <= rings {
                let at: String = c[i + 1..e].iter().filter_map(|&y| raised(y)).collect();
                let n = at.find(|y: char| !y.is_ascii_digit()).unwrap_or(at.len());
                out += &at[..n];
                out.extend(std::iter::repeat_n('′', ring - 1));
                out += &at[n..];
                i = e;
                continue;
            }
        }
        // "N¹⁴": the nitrogen atom on place 4 of ring 1.
        if x == 'N' && e > i + 2 && raised(c[i + 1]).is_some_and(|r| matches!(r, '1'..='9')) && raised(c[i + 1])?.to_digit(10)? as usize <= rings {
            out.push('N');
            out.extend(&c[i + 2..e]);
            out.extend(std::iter::repeat_n('′', raised(c[i + 1])?.to_digit(10)? as usize - 1));
            i = e;
            continue;
        }
        out.push(x);
        i += 1;
    }
    (out != name).then_some(out)
}

/// A name on an assembly with its rings counted from the other end, where the assembly is the
/// same from both ends: "2′-methyl(1,1′-biphenyl)-3,3′-diyl" → "2-methyl(1,1′-biphenyl)-3′,3-diyl".
/// (Only single primes, as many as the ring has.)
pub(crate) fn turned(name: &str) -> Option<String> {
    let (k, at) = NUMERALS.iter().enumerate().skip(2).find_map(|(k, w)| name.find(&format!("-{w}")).map(|i| (k, i)))?;
    let from = name[..at].len() - name[..at].chars().rev().take_while(|c| c.is_ascii_digit() || matches!(c, ',' | ':' | '′')).map(char::len_utf8).sum::<usize>();
    let flip = |l: &str| -> Option<String> {
        let n = l.find('′').unwrap_or(l.len());
        let primes = l[n..].chars().count();
        (primes < k).then(|| format!("{}{}", &l[..n], "′".repeat(k - 1 - primes)))
    };
    let mut ends: Vec<Vec<String>> = Vec::new();
    for joint in name[from..at].split(':') {
        ends.push(joint.split(',').map(str::to_string).collect());
    }
    let mut other: Vec<Vec<String>> = Vec::new();
    for joint in ends.iter().rev() {
        other.push(joint.iter().rev().map(|l| flip(l)).collect::<Option<_>>()?);
    }
    if ends.len() + 1 != k || ends != other {
        return None;
    }
    let mut out = String::new();
    let mut depth = 0i32;
    let mut run = String::new();
    for (i, c) in name.char_indices().chain([(name.len(), ' ')]) {
        if depth == 0 && !(from..at).contains(&i) && (c.is_ascii_digit() || (c == '′' && !run.is_empty())) {
            run.push(c);
            continue;
        }
        if !run.is_empty() {
            out.push_str(&flip(&run)?);
            run.clear();
        }
        depth += i32::from(matches!(c, '(' | '[' | '{')) - i32::from(matches!(c, ')' | ']' | '}'));
        if i < name.len() {
            out.push(c);
        }
    }
    Some(out)
}

/// A composite locant written as the primed one the reader works with: "1⁴" → "4", "3³ᵃ" → "3″a".
pub(crate) fn primed(label: &str) -> Option<String> {
    let (ring, at) = crate::hetero::composite(label)?;
    let n = at.find(|c: char| !c.is_ascii_digit()).unwrap_or(at.len());
    Some(format!("{}{}{}", &at[..n], "′".repeat(ring as usize - 1), &at[n..]))
}

/// Usual words for assemblies, said with their locants: "p-terphenyl" → "1,1′:4′,1″-terphenyl",
/// "terpyridine" → "2,2′:6′,2″-terpyridine", "terthiophene" → "2,2′:5′,2″-terthiophene"; and
/// the locants of one put where they belong: "[2,2′:5′,2″]-terthiophene", "2,2′;6′,2″-…",
/// "1(1),2(1):2(4),3(1)-terphenyl".
pub(crate) fn words(name: &str) -> Option<String> {
    let lower = name.to_lowercase();
    if !NUMERALS[3..].iter().any(|w| lower.contains(w)) || lower.len() != name.len() {
        return None;
    }
    const RINGS: [(&str, &str); 6] = [("phenyl", ""), ("pyridin", "26"), ("thiophen", "25"), ("thien", "25"), ("furan", "25"), ("pyrrol", "25")];
    let mut out = name.to_string();
    let mut changed = false;
    for (k, numeral) in NUMERALS.iter().enumerate().skip(3) {
        // The locants the wrong side of a mark, or with another sign between them.
        let word = format!("-{numeral}");
        let mut from = 0;
        while let Some(i) = out.to_lowercase().get(from..).and_then(|t| t.find(&word)).map(|i| i + from) {
            from = i + word.len();
            // (A mark that closes round the locants, not round the last raised figure.)
            let closed = out[..i].ends_with(']') || (out[..i].ends_with(')') && !out[..i - 1].rfind('(').is_some_and(|o| out[..o].ends_with(|c: char| c.is_ascii_digit())));
            let stop = if closed { i - 1 } else { i };
            let is = |c: char| c.is_ascii_digit() || matches!(c, ',' | ':' | ';' | '\'' | '′' | '″' | '‴' | '’' | '”' | '"') || matches!(c, '(' | ')');
            let mut st = stop;
            while let Some(c) = out[..st].chars().next_back().filter(|&c| is(c)) {
                if closed && matches!(c, '(' | ')') {
                    break;
                }
                st -= c.len_utf8();
            }
            let given = out[st..stop].to_string();
            let mut given_at = st;
            let mut text = given.clone();
            // "1(1),2(1):2(4),3(1)-": the raised figures of composite locants in marks.
            if !closed && given.contains('(') {
                let t = given.trim_start_matches('(');
                given_at += given.len() - t.len();
                let plain: Option<Vec<String>> = t
                    .split([',', ':', ';'])
                    .map(|l| {
                        let (r, at) = l.strip_suffix(')')?.split_once('(')?;
                        let r: usize = r.parse().ok().filter(|r| (1..=k).contains(r))?;
                        at.chars().all(|c| c.is_ascii_digit()).then(|| format!("{at}{}", "′".repeat(r - 1)))
                    })
                    .collect();
                let Some(v) = plain.filter(|v| v.len() == 2 * (k - 1)) else { continue };
                text = v.chunks(2).map(|p| p.join(",")).collect::<Vec<_>>().join(":");
            }
            text = text.replace(';', ":");
            if text.matches(':').count() + 2 != k || text.matches(',').count() + 1 != k {
                continue;
            }
            // "[2,2′:5′,2″]-terthiophene"
            let open = closed && out[..given_at].ends_with(['[', '(']);
            if closed && !open || text == given && !open {
                continue;
            }
            let start = if open { given_at - 1 } else { given_at };
            let new = format!("{}{text}{}", &out[..start], &out[i..]);
            from = start + text.len() + word.len();
            out = new;
            changed = true;
        }
        for (ring, places) in RINGS {
            let word = format!("{numeral}{ring}");
            let mut from = 0;
            while let Some(i) = out.to_lowercase().get(from..).and_then(|t| t.find(&word)).map(|i| i + from) {
                from = i + word.len();
                let before = &out[..i];
                // ("quaterpyridine" is no "terpyridine".)
                if *numeral == "ter" && before.to_lowercase().ends_with("qua") {
                    continue;
                }
                // "tetraterphenyl", "terpyridine" in a longer word: only at the start of a name
                // part, or after a prefix.
                let bare = before.strip_suffix('-').unwrap_or(before);
                let letter = ["o", "m", "p"].iter().copied().find(|l| before.ends_with('-') && bare.strip_suffix(l).is_some_and(|r| !r.ends_with(|c: char| c.is_alphanumeric()))).or_else(|| ["α", "alpha"].iter().copied().find(|l| before.ends_with('-') && bare.ends_with(l)));
                let (first, second) = match (places, letter) {
                    ("", Some("o")) => ("1", "2"),
                    ("", Some("m")) => ("1", "3"),
                    ("", Some("p")) => ("1", "4"),
                    ("26", None) => ("2", "6"),
                    ("25", None | Some("α" | "alpha")) => ("2", "5"),
                    _ => continue,
                };
                let head = match letter {
                    Some(l) => &bare[..bare.len() - l.len()],
                    None => before,
                };
                // "2,2′:5′,2″-terthienyl": the word alone is another.
                if ring == "thien" && letter.is_none() && head.ends_with('-') {
                    if let Some(r) = out[i + word.len()..].strip_prefix("yl").filter(|r| !r.starts_with(|c: char| c.is_alphabetic())) {
                        let new = format!("{head}{numeral}thiophene{r}");
                        out = new;
                        changed = true;
                        continue;
                    }
                }
                if letter.is_none() && head.ends_with('-') && !head[..head.len() - 1].ends_with(|c: char| c.is_alphabetic() || c == ')' || c == ']') || head.ends_with(|c: char| c.is_ascii_digit() || matches!(c, '\'' | '′' | '″' | '’')) {
                    continue;
                }
                let joints: Vec<String> = (0..k - 1).map(|r| format!("{}{},{first}{}", if r == 0 { first } else { second }, "′".repeat(r), "′".repeat(r + 1))).collect();
                let hyphen = if head.ends_with(|c: char| c.is_alphabetic() || c == ')' || c == ']') { "-" } else { "" };
                // Before a suffix or "yl" the assembly stands in marks of its own.
                let mut end = i + word.len();
                let rest = &out[end..];
                let suffixed = rest.starts_with("-") && rest[1..].starts_with(|c: char| c.is_ascii_digit()) && !head.ends_with('[');
                let ring_text = if ring == "thien" { "terthiophen".replace("ter", numeral) } else { word.clone() };
                // ("terthienyl" by itself is the compound; the group has a locant, "-5-yl".)
                if ring == "thien" {
                    match out[end..].strip_prefix("yl") {
                        Some(r) if !r.starts_with(|c: char| c.is_alphabetic()) => end += 2,
                        _ => continue,
                    }
                }
                let ring_text = if ring == "thien" { format!("{ring_text}e") } else { ring_text };
                let text = format!("{hyphen}{}{}-{ring_text}{}", if suffixed { "[" } else { "" }, joints.join(":"), if suffixed { "]" } else { "" });
                let new = format!("{head}{text}{}", &out[end..]);
                from = head.len() + text.len();
                out = new;
                changed = true;
            }
        }
    }
    changed.then_some(out)
}

/// The template for an assembly of the named ring joined at the given locants.
fn built(cname: &str, l1: &str, l2: &str, dbl: bool, hetero: &[(String, u8)]) -> Option<&'static Template> {
    // A carbocycle that needs indicated hydrogen is drawn with it somewhere: only the ring
    // itself is wanted here ("3a,3'a-biindene", "2,2'-bi(1,3-dithiolylidene)").
    let one = crate::names::name_to_structure(cname).or_else(|| ["1H-", "2H-", "3H-", "4H-"].iter().find_map(|h| crate::names::name_to_structure(&format!("{}{}", h, cname))))?;
    let one = crate::formats::expand_labels(&one);
    if one.atoms.iter().any(|a| a.el == 1) || one.atoms.len() < 3 {
        return None;
    }
    let (locs, maps) = crate::iupac::ring_numberings(&one)?;
    let mp = maps.first()?;
    let site = |l: &str| -> Option<usize> { locs.iter().position(|x| x.replace('′', "'") == l).map(|k| mp[k]) };
    let (sa, sb) = (site(l1)?, site(l2)?);
    // Two of them, joined: the whole assembly drawn out, so that its own naming settles the
    // template and the numberings.
    let n = one.atoms.len();
    let mut d = one.clone();
    for a in one.atoms.iter() {
        d.atoms.push(a.clone());
    }
    for bd in one.bonds.iter() {
        let mut nb = bd.clone();
        nb.a += n;
        nb.b += n;
        d.bonds.push(nb);
    }
    d.bonds.push(crate::doc::Bond { a: sa, b: n + sb, order: if dbl { 2 } else { 1 }, stereo: Default::default(), dbl: Default::default(), color: None, extra: None });
    let a: Vec<usize> = (0..n).collect();
    let bb: Vec<usize> = (n..2 * n).collect();
    let (tpl, orders) = name_system_as(&d, &a, &bb, sa, n + sb, false)?;
    // The rings keep the numbers this name gives them, where the joint does not have the lowest
    // ones: the groups of "2,2′-dichloro-5,5′-bipyridine" are beside the nitrogen atoms.
    let said = |x: usize| -> Option<String> {
        let l = &locs[mp.iter().position(|&y| y == x % n)?];
        let k = l.find(|c: char| !c.is_ascii_digit()).unwrap_or(l.len());
        Some(if x < n { l.clone() } else { format!("{}′{}", &l[..k], &l[k..]) })
    };
    let given: Vec<String> = orders.first()?.iter().map(|&x| said(x)).collect::<Option<_>>()?;
    let same = |w: &Vec<usize>| w.iter().enumerate().all(|(k, &x)| said(x).is_some_and(|l| l == tpl.atoms[k].1));
    let tpl = if orders.iter().any(same) {
        tpl
    } else {
        let els: Vec<u8> = tpl.atoms.iter().map(|x| x.0).collect();
        kept(tpl.name, &els, &given, tpl.bonds.to_vec(), tpl.saturated, tpl.indicated, ylidene(tpl))
    };
    if hetero.is_empty() {
        return Some(tpl);
    }
    // The hydrocarbon assembly with the named positions replaced.
    let mut els: Vec<u8> = tpl.atoms.iter().map(|x| x.0).collect();
    if els.iter().any(|&e| e != 6) {
        return None;
    }
    for (l, e) in hetero {
        let k = tpl.atoms.iter().position(|x| x.1.replace('′', "'") == *l)?;
        if els[k] != 6 {
            return None;
        }
        els[k] = *e;
    }
    let locants: Vec<String> = tpl.atoms.iter().map(|x| x.1.to_string()).collect();
    let name = format!("{}{}", a_text(&els, &locants)?, tpl.name);
    Some(kept(&name, &els, &locants, tpl.bonds.to_vec(), tpl.saturated, 0, ylidene(tpl)))
}
