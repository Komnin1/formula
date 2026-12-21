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

/// The template and the numberings for an assembly of two ring systems joined at `ja`–`jb`.
/// `a` and `b` are the two systems' atoms, and the bonds come from the document itself.
pub(crate) fn name_system(d: &Doc, a: &[usize], b: &[usize], ja: usize, jb: usize) -> Option<(&'static Template, Vec<Vec<usize>>)> {
    if a.len() != b.len() || a.len() < 3 || a.len() > 30 || OFF.with(|o| o.get()) {
        return None;
    }
    let (name_a, locs_a, maps_a) = component(d, a, ja)?;
    let (name_b, locs_b, maps_b) = component(d, b, jb)?;
    // The components must be the same ring system, which is what makes this an assembly.
    if name_a != name_b || locs_a != locs_b {
        return None;
    }
    // The junction takes the lowest locant each component's own numbering allows, and the one
    // with the lower of the two is the component written without primes.
    let junction = |maps: &[Vec<usize>], locs: &[String], j: usize| -> Option<String> {
        maps.iter().filter_map(|m| m.iter().position(|&x| x == j).map(|k| locs[k].clone())).min_by_key(|l| locant_key(l))
    };
    let la = junction(&maps_a, &locs_a, ja)?;
    let lb = junction(&maps_b, &locs_b, jb)?;
    let swap = locant_key(&lb) < locant_key(&la);
    let (first, second, lf, ls) = if swap { (b, a, lb.clone(), la.clone()) } else { (a, b, la.clone(), lb.clone()) };
    let (jf, js) = if swap { (jb, ja) } else { (ja, jb) };
    let (mf, ms) = if swap { (&maps_b, &maps_a) } else { (&maps_a, &maps_b) };
    let _ = (first, second);
    // "biphenyl" is the retained name of the assembly of two benzene rings (P-28.2.1); the
    // others take the name of the parent hydride, in parentheses where it could be read as a
    // von Baeyer name or carries locants of its own.
    let word = if name_a == "benzene" {
        "phenyl".to_string()
    } else if name_a.starts_with("cyclo") || name_a.contains('[') || name_a.contains('-') {
        format!("({})", name_a)
    } else {
        name_a.clone()
    };
    let name = format!("{},{}′-bi{}", lf, ls, word);
    // The template: the first component's atoms in its numbering order, then the second's with
    // primed locants, and the junction bond between them.
    let n = locs_a.len();
    let locants: Vec<String> = locs_a.iter().cloned().chain(locs_a.iter().map(|l| format!("{}′", l))).collect();
    let order0: Vec<usize> = mf.iter().find(|m| m.iter().position(|&x| x == jf).map(|k| locs_a[k].clone()) == Some(lf.clone()))?.clone();
    let order1: Vec<usize> = ms.iter().find(|m| m.iter().position(|&x| x == js).map(|k| locs_a[k].clone()) == Some(ls.clone()))?.clone();
    let els: Vec<u8> = order0.iter().chain(order1.iter()).map(|&i| d.atoms[i].el).collect();
    let mut bonds: Vec<(u8, u8)> = Vec::new();
    for (off, order) in [(0usize, &order0), (n, &order1)] {
        for (x, &i) in order.iter().enumerate() {
            for (y, &j) in order.iter().enumerate() {
                if x < y && d.find_bond(i, j).is_some() {
                    bonds.push(((off + x) as u8, (off + y) as u8));
                }
            }
        }
    }
    let pf = order0.iter().position(|&x| x == jf)?;
    let ps = order1.iter().position(|&x| x == js)?;
    bonds.push((pf as u8, (n + ps) as u8));
    let tpl = kept(&name, &els, &locants, bonds, saturated(d, a));
    // Every numbering the junction locants allow, so that the namer can pick the one giving the
    // substituents and the suffixes their lowest locants.
    let mut maps: Vec<Vec<usize>> = Vec::new();
    for m0 in mf.iter().filter(|m| m.iter().position(|&x| x == jf).map(|k| &locs_a[k]) == Some(&lf)) {
        for m1 in ms.iter().filter(|m| m.iter().position(|&x| x == js).map(|k| &locs_a[k]) == Some(&ls)) {
            let whole: Vec<usize> = m0.iter().chain(m1.iter()).copied().collect();
            if !maps.contains(&whole) {
                maps.push(whole);
            }
            if maps.len() >= 48 {
                break;
            }
        }
    }
    // Where both junctions take the same locant either component may be the primed one.
    if lf == ls {
        for m0 in ms.iter().filter(|m| m.iter().position(|&x| x == js).map(|k| &locs_a[k]) == Some(&ls)) {
            for m1 in mf.iter().filter(|m| m.iter().position(|&x| x == jf).map(|k| &locs_a[k]) == Some(&lf)) {
                let whole: Vec<usize> = m0.iter().chain(m1.iter()).copied().collect();
                if !maps.contains(&whole) && maps.len() < 48 {
                    maps.push(whole);
                }
            }
        }
    }
    (!maps.is_empty()).then_some((tpl, maps))
}

/// Whether the component ring has no double bonds of its own, so that the assembly takes no
/// hydro prefixes either ("1,1′-bi(cyclopropane)", "1,1′-bipiperidine").
fn saturated(d: &Doc, atoms: &[usize]) -> bool {
    !atoms.iter().any(|&i| {
        atoms.iter().any(|&j| {
            d.find_bond(i, j).is_some_and(|k| d.bonds[k].order > 1 || d.bonds[k].stereo == crate::doc::Stereo::Dashed)
        })
    })
}

/// A component's own name, the locants of its numbering and every numbering it allows. The atoms
/// come back in each numbering's order.
fn component(d: &Doc, atoms: &[usize], _j: usize) -> Option<(String, Vec<String>, Vec<Vec<usize>>)> {
    // The component on its own, its atoms in the order given here so that the numberings can be
    // read back to the document's own atoms.
    let back: Vec<usize> = atoms.to_vec();
    let mut sub = Doc::default();
    for &i in &back {
        let mut a = d.atoms[i].clone();
        a.hydrogens = None;
        // The component is weighed as the plain ring: a charge on it is the assembly's own,
        // written as a suffix on the whole ("4,4′-bipyridine-1,1′-diium", P-73.2.1).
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
    // A component with indicated hydrogen of its own is left to the ordinary naming: where it
    // stands in an assembly's name is a rule of its own (P-28.2.3).
    let name = crate::iupac::ring_name_only(&sub)?;
    if name.contains("H-") || name.contains(' ') || name.contains("hydro") {
        return None;
    }
    let (locs, maps) = crate::iupac::ring_numberings(&sub)?;
    let maps: Vec<Vec<usize>> = maps.into_iter().map(|m| m.into_iter().map(|k| back[k]).collect()).collect();
    Some((name, locs, maps))
}

/// Whether this template is a ring assembly's, whose name carries the junction locants and is
/// therefore enclosed where a suffix or a free valence follows it (P-16.3.3).
pub(crate) fn is_assembly(t: &Template) -> bool {
    MADE.lock().unwrap_or_else(|e| e.into_inner()).as_ref().is_some_and(|v| v.iter().any(|x| std::ptr::eq(*x, t)))
}

static MADE: Mutex<Option<Vec<&'static Template>>> = Mutex::new(None);

/// The kept template for an assembly's name, made the first time it is wanted.
fn kept(name: &str, elements: &[u8], locants: &[String], mut bonds: Vec<(u8, u8)>, saturated: bool) -> &'static Template {
    static KEPT: Mutex<Option<HashMap<String, &'static Template>>> = Mutex::new(None);
    let mut kept = KEPT.lock().unwrap_or_else(|e| e.into_inner());
    let kept = kept.get_or_insert_with(HashMap::new);
    let key = format!("{}|{:?}|{:?}|{:?}", name, elements, locants, bonds);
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
        indicated: 0,
        saturated,
        fixed_prefix: None,
    }));
    kept.insert(key, t);
    MADE.lock().unwrap_or_else(|e| e.into_inner()).get_or_insert_with(Vec::new).push(t);
    t
}

/// An assembly's name found in a name being read, with the template it stands for.
pub struct Reading {
    pub template: &'static Template,
    pub start: usize,
    pub end: usize,
    pub full: bool,
}

/// The ring assemblies a name holds: "(1,1'-biphenyl)-4,4'-diamine", "4-methoxy-1,1'-biphenyl",
/// "2,2'-bipyridine", "1,1'-bi(cyclopropane)". The name comes in with its enclosing marks written
/// as parentheses and its primes as apostrophes.
pub fn read(s: &str) -> Vec<Reading> {
    let mut out = Vec::new();
    let b = s.as_bytes();
    for pos in s.match_indices("bi").map(|x| x.0) {
        // The junction locants stand before it: "1,1'-bi…", "2,3'-bi…".
        let Some(h) = s[..pos].strip_suffix('-') else { continue };
        let st = h.len() - h.chars().rev().take_while(|c| c.is_ascii_digit() || *c == ',' || *c == '\'').count();
        let Some((l1, l2)) = h[st..].split_once(',') else { continue };
        if l1.is_empty() || l1.contains('\'') || !l2.ends_with('\'') || l2.len() < 2 {
            continue;
        }
        let (l1, l2) = (l1.to_string(), l2.trim_end_matches('\'').to_string());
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
        }
        for (word, len) in forms {
            // With the component's final "e", without it before a vowel suffix, and the "e" kept
            // where the suffix should have dropped it, which is read as well
            // ("[1,1′-bipiperidine]-4-yl" beside "[1,1′-bipiperidin]-4-yl").
            let mut tries = vec![(word.clone(), true), (format!("{}e", word), false)];
            if word.ends_with('e') {
                tries.push((word.clone(), false));
            }
            for (cname, full) in tries {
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
                let Some((tpl, _)) = built(&cname, &l1, &l2) else { continue };
                if out.iter().any(|r: &Reading| r.start == start && r.end == end && r.full == full && std::ptr::eq(r.template, tpl)) {
                    continue;
                }
                out.push(Reading { template: tpl, start, end, full });
            }
        }
    }
    out
}

/// The template for an assembly of the named ring joined at the given locants.
fn built(cname: &str, l1: &str, l2: &str) -> Option<(&'static Template, Vec<Vec<usize>>)> {
    let one = crate::names::name_to_structure(cname)?;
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
    d.bonds.push(crate::doc::Bond { a: sa, b: n + sb, order: 1, stereo: Default::default(), dbl: Default::default(), color: None, extra: None });
    let a: Vec<usize> = (0..n).collect();
    let bb: Vec<usize> = (n..2 * n).collect();
    name_system(&d, &a, &bb, sa, n + sb)
}
