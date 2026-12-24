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
struct Part {
    name: String,
    locs: Vec<String>,
    maps: Vec<Vec<usize>>,
    /// No double bonds of its own, so the assembly takes no hydro prefixes either.
    saturated: bool,
    /// Named as the hydrocarbon ring, its heteroatoms cited by 'a' prefixes in front of the
    /// assembly's name (P-28.4).
    replaced: bool,
    /// Taken as the fully unsaturated ring whatever hydrogen the drawing gives it: the assembly
    /// has to account for the hydrogen itself, by indicated hydrogen alone (P-28.2.3).
    mancude: bool,
}

const MULTS: [&str; 11] = ["", "", "di", "tri", "tetra", "penta", "hexa", "hepta", "octa", "nona", "deca"];

/// The 'a' prefixes of an assembly's heteroatoms, in the order of the elements' seniority, each
/// with its locants: "3′-oxa-2-thia-", "5,6′-diaza-" (P-28.4.2).
fn a_text(els: &[u8], locants: &[String]) -> Option<String> {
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
        out += &format!("{}-{}{}-", group.join(","), MULTS.get(group.len())?, table[hs[k].0].1);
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
    let enclosed = name_a.starts_with("cyclo") || name_a.contains('[') || name_a.contains('-');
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
fn component(d: &Doc, atoms: &[usize], dbl: bool, strict: bool) -> Option<Part> {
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
    let (locs, maps) = crate::iupac::ring_numberings(&sub)?;
    Some(Part { name, locs, maps: own(maps), saturated: plain, replaced: false, mancude: false })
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
    let mut out = Vec::new();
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
    let (tpl, _) = name_system_as(&d, &a, &bb, sa, n + sb, false)?;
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
