//! Anhydrides with two or more links, and those of carbonic acid (P-65.7.2, P-65.7.6): "acetic
//! hexanedioic propanoic dianhydride", "4-acetic 2-methylpentanedioic 1-propanoic dianhydride",
//! "acetic (ethyl carbonic) anhydride".
//!
//! One acid with several acid groups is cited with its own name and the acids on its groups with
//! theirs. Where these hold further links, the links are groups of theirs: "acetic hexanedioic
//! 6-(acetyloxy)-6-oxohexanoic dianhydride". The places of the acids on an unsymmetrical one are
//! those of the groups of its ester, which is named with stand-ins for them.

use super::*;
use crate::iupac::{enclosed, numeral_word, without_descriptors};
use crate::phosphorus::{bare, split_words};
use crate::rules::MULT_COMPLEX;

fn chalcogen(el: u8) -> bool {
    matches!(el, 8 | 16 | 34 | 52)
}

/// Carbonic acid's carbon atom: three oxygen atoms or their like, one of them on a double bond.
fn carbonic(d: &Doc, c: usize) -> bool {
    let nb = d.neighbors(c);
    d.atoms[c].el == 6 && d.atoms[c].charge == 0 && nb.len() == 3 && nb.iter().all(|&y| chalcogen(d.atoms[y].el) && d.atoms[y].charge == 0) && nb.iter().filter(|&&y| order(d, c, y) == 2 && d.neighbors(y).len() == 1).count() == 1 && !crate::iupac::atom_in_ring(d, c)
}

/// Formic acid's carbon atom.
fn formic(d: &Doc, c: usize) -> bool {
    let nb = d.neighbors(c);
    d.atoms[c].el == 6 && d.atoms[c].charge == 0 && nb.len() == 2 && nb.iter().all(|&y| chalcogen(d.atoms[y].el)) && nb.iter().filter(|&&y| order(d, c, y) == 2).count() == 1
}

/// Whether an atom is the centre of an acid that makes anhydrides.
fn half(d: &Doc, c: usize) -> bool {
    let boric = d.atoms[c].el == 5 && d.atoms[c].charge == 0 && d.neighbors(c).len() == 3 && d.neighbors(c).into_iter().all(|y| d.atoms[y].el == 8);
    carbonic(d, c) || formic(d, c) || boric || crate::iupac::anhydride_half(d, c)
}

/// An ester of carbonic acid and another acid joined by a peroxy group or its like: "acetic (ethyl
/// carbonic) peroxyanhydride" (P-65.7.7).
fn peroxy_link(d: &Doc) -> Option<String> {
    let mut found = Vec::new();
    for b in &d.bonds {
        let (x, y) = (b.a, b.b);
        let el = d.atoms[x].el;
        if b.order != 1 || el != d.atoms[y].el || !matches!(el, 8 | 16 | 34) || d.atoms[x].charge != 0 || d.atoms[y].charge != 0 || d.neighbors(x).len() != 2 || d.neighbors(y).len() != 2 {
            continue;
        }
        let (Some(p), Some(q)) = (d.neighbors(x).into_iter().find(|&c| c != y), d.neighbors(y).into_iter().find(|&c| c != x)) else { continue };
        let one_acid = crate::polyacid::carbonic_centre(d, p) && crate::polyacid::carbonic_centre(d, q);
        if order(d, x, p) == 1 && order(d, y, q) == 1 && half(d, p) && half(d, q) && !one_acid && (carbonic(d, p) || carbonic(d, q)) && side(d, p, x).is_some() {
            found.push((x, p, y, q, el));
        }
    }
    let [(x, p, y, q, el)] = found[..] else { return None };
    if !acid_hydroxys(d).is_empty() {
        return None;
    }
    let mut words = [end_word(d, x, p)?, end_word(d, y, q)?];
    words.sort_by(|a, b| alpha_cmp(a, b));
    let close = PEROXY.iter().find(|w| w.1 == el)?.0;
    checked(d, nest_enclosures(&format!("{} {close}", words.join(" "))))
}

/// The closing words of the anhydrides with two like atoms between the acids.
const PEROXY: [(&str, u8); 3] = [("dithioperoxyanhydride", 16), ("diselenoperoxyanhydride", 34), ("peroxyanhydride", 8)];

/// The atoms between two acids, each with the centres of the two.
fn links(d: &Doc) -> Vec<(usize, usize, usize)> {
    let half = |c: usize| half(d, c);
    (0..d.atoms.len())
        .filter(|&o| chalcogen(d.atoms[o].el) && d.atoms[o].charge == 0)
        .filter_map(|o| {
            let [a, b] = d.neighbors(o)[..] else { return None };
            // (Two carbon atoms of carbonic acid are one acid, dicarbonic acid.)
            let one_acid = crate::polyacid::carbonic_centre(d, a) && crate::polyacid::carbonic_centre(d, b);
            (order(d, o, a) == 1 && order(d, o, b) == 1 && half(a) && half(b) && !one_acid && side(d, a, o).is_some()).then_some((o, a, b))
        })
        .collect()
}

/// The part of a structure that is one acid: its atoms and the atoms `on` as its hydroxy groups.
fn as_acid(d: &Doc, atoms: &[usize], on: &[usize]) -> Option<String> {
    let mut kept = atoms.to_vec();
    kept.extend(on);
    kept.sort_unstable();
    kept.dedup();
    let mut part = d.extract(&Selection { atoms: kept.iter().copied().collect(), ..Default::default() });
    for o in on {
        let at = kept.iter().position(|k| k == o)?;
        part.atoms[at].el = 8;
        part.atoms[at].hydrogens = None;
    }
    let numbered = crate::iupac::keep_locants(|| name_part(d, &part, &kept));
    let n = name_part(d, &part, &kept).filter(|n| n.contains("acid")).or_else(|| crate::iupac::retained_acid_name(&part))?;
    // (The acid keeps the number that it has no need of when it stands alone: "diacetic
    // 2-methylbutanedioic dianhydride", P-65.7.6.1.)
    let n = numbered.filter(|m| m.strip_prefix("2-") == Some(n.as_str())).unwrap_or(n);
    stem(&n)
}

/// An acid's name without the word "acid": "ethanethioic O-acid" → "ethanethioic".
fn stem(n: &str) -> Option<String> {
    if let Some(x) = n.strip_suffix("(thioic O-acid)") {
        return Some(format!("{x}(thioic)"));
    }
    // ("(ethane-1,2-diyl)bis(phosphonic acid)".)
    if let Some((x, m)) = [')', ']', '}'].into_iter().find_map(|m| Some((n.strip_suffix(m)?.strip_suffix(" acid")?, m))).filter(|x| !x.0.contains(' ')) {
        return Some(format!("{x}{m}"));
    }
    let s = [" acid", " O-acid", " O,O-acid"].iter().find_map(|e| n.strip_suffix(e))?;
    (!s.contains(' ')).then(|| s.to_string())
}

/// The acid at one end of a link, in words: "acetic", "4-(acetyloxy)-4-oxobutanoic", and an ester
/// of carbonic acid as "(ethyl carbonic)".
fn end_word(d: &Doc, link: usize, centre: usize) -> Option<String> {
    let atoms = side(d, centre, link)?;
    if carbonic(d, centre) {
        // (A half ester of carbonic or dicarbonic acid.)
        let mut kept = atoms;
        kept.push(link);
        kept.sort_unstable();
        let mut part = d.extract(&Selection { atoms: kept.iter().copied().collect(), ..Default::default() });
        let at = kept.iter().position(|&k| k == link)?;
        part.atoms[at].el = 8;
        part.atoms[at].hydrogens = None;
        let n = name_part(d, &part, &kept)?;
        let [group, "hydrogen", acid @ ("carbonate" | "dicarbonate")] = split_words(&n)[..] else { return None };
        return Some(format!("({group} {}ic)", acid.strip_suffix("ate")?));
    }
    as_acid(d, &atoms, &[link])
}

/// Several like acids, or one: "diacetic", "bis(chloroacetic)", "di(pentanoic)".
fn times(word: &str, k: usize) -> Option<String> {
    if k == 1 {
        return Some(word.to_string());
    }
    if word.starts_with('(') && bare(word) != word {
        return Some(format!("{}{word}", MULT_COMPLEX.get(k)?));
    }
    Some(if substituted_acid(&without_descriptors(word)) && !plain_acid(word) {
        format!("{}{}", MULT_COMPLEX.get(k)?, enclosed(word))
    } else if numeral_word(word) || word.contains('-') {
        format!("{}{}", MULT.get(k)?, enclosed(word))
    } else {
        format!("{}{word}", MULT.get(k)?)
    })
}

/// Whether an acid has no group on its parent: "but-2-enoic", "pyridine-3-carboxylic".
fn plain_acid(word: &str) -> bool {
    word.strip_suffix("ic").is_some_and(|w| crate::iupac::unsubstituted_acid(&format!("{w}ate")))
}

/// An acid with the places of its links: "3,6-diacetic", "4-[4-(acetyloxy)-4-oxobutanoic]".
fn placed_word(places: &[String], word: &str) -> Option<String> {
    let w = times(word, places.len().max(1))?;
    if places.is_empty() || places[0].is_empty() {
        return Some(w);
    }
    let marked = places.len() == 1 && bare(&w) == w && (w.contains(['-', '(', '[', '{']) || substituted_acid(&w) && !plain_acid(&w));
    Some(format!("{}-{}", places.join(","), if marked { enclosed(&w) } else { w }))
}

/// The groups that stand in for the acids in the ester of the acid between them, in the order of
/// their names; and the number of carbon atoms each has.
const STAND_INS: [(&str, usize); 6] = [("butyl", 4), ("ethyl", 2), ("hexyl", 6), ("methyl", 1), ("pentyl", 5), ("propyl", 3)];

/// The words of the ester of an acid with an alkyl group on each of the atoms `on`: the places of
/// each group and which of the stand-ins it is. The groups on acid groups that the name does not
/// cite as such are left out.
fn ester_places(d: &Doc, atoms: &[usize], on: &[(usize, usize)]) -> Option<Vec<(Vec<String>, usize)>> {
    let mut kept = atoms.to_vec();
    kept.extend(on.iter().map(|x| x.0));
    kept.sort_unstable();
    kept.dedup();
    let mut part = d.extract(&Selection { atoms: kept.iter().copied().collect(), ..Default::default() });
    for &(o, which) in on {
        let at = kept.iter().position(|&k| k == o)?;
        part.atoms[at].el = 8;
        part.atoms[at].hydrogens = None;
        let mut last = at;
        for i in 0..STAND_INS[which].1 {
            let c = part.add_atom(d.atoms[o].pos + egui::vec2((i + 1) as f32 * crate::doc::BOND_LEN, 0.0), 6);
            part.add_bond(last, c, 1, Stereo::None)?;
            last = c;
        }
    }
    let n = name_part(d, &part, &kept)?;
    let all = split_words(&n);
    let (last, front) = all.split_last()?;
    if !(last.ends_with("ate") || last.ends_with("ite") || last.ends_with("ate)") || last.ends_with("ite)")) {
        return None;
    }
    front
        .iter()
        .map(|w| {
            let (places, rest) = match w.split_once('-') {
                Some((l, r)) if l.split(',').all(|x| !x.is_empty() && x.trim_end_matches(['′', '″', '‴', 'O']).chars().all(|c| c.is_ascii_digit())) => {
                    // ("1-O-ethyl" of a thio acid, "O,O′-diethyl" of two phosphonic acids.)
                    let r = r.strip_prefix("O-").unwrap_or(r);
                    (l.split(',').map(|x| x.replace('O', "P")).collect::<Vec<_>>(), r)
                }
                _ => (Vec::new(), *w),
            };
            let (k, which) = (1..=6).find_map(|k| Some((k, STAND_INS.iter().position(|s| rest == if k == 1 { s.0.to_string() } else { format!("{}{}", MULT[k], s.0) })?)))?;
            // (The letter alone says nothing on one acid of phosphorus or on thio acids.)
            let one = places.iter().all(|p| p == "P");
            (places.is_empty() || places.len() == k).then(|| (if one { vec![String::new(); k] } else if places.is_empty() { vec![String::new(); k] } else { places }, which))
        })
        .collect()
}

/// The end of the name for so many links of one kind.
fn closing(k: usize, el: u8) -> Option<String> {
    let word = match el {
        8 => "anhydride",
        16 => "thioanhydride",
        34 => "selenoanhydride",
        52 => "telluroanhydride",
        _ => return None,
    };
    Some(match (k, el) {
        (1, _) => word.to_string(),
        (_, 8) => format!("{}{word}", MULT.get(k)?),
        _ => format!("{}({word})", MULT_COMPLEX.get(k)?),
    })
}

/// How senior an acid is as the one between the others (P-41, P-44): its class, the number of
/// its acid groups, a ring before a chain, more hetero atoms, more atoms of the ring or the
/// chain, more groups.
fn rank(d: &Doc, atoms: &[usize], centres: &[usize]) -> [i64; 6] {
    let class = |c: usize| match d.atoms[c].el {
        6 if d.neighbors(c).into_iter().any(|y| order(d, c, y) == 2 && d.atoms[y].el == 8) => 0,
        6 => 1,
        16 => 2,
        _ => 3,
    };
    let beside: Vec<usize> = centres.iter().flat_map(|&c| d.neighbors(c)).filter(|&y| d.atoms[y].el == 6 && atoms.contains(&y)).collect();
    let ring = beside.iter().any(|&y| crate::iupac::atom_in_ring(d, y));
    let in_rings = atoms.iter().filter(|&&a| crate::iupac::atom_in_ring(d, a));
    let hetero = in_rings.clone().filter(|&&a| d.atoms[a].el != 6).count() as i64;
    let long = if ring { in_rings.count() } else { chain(d, atoms, centres) } as i64;
    [centres.iter().map(|&c| class(c)).max().unwrap_or(9), -(centres.len() as i64), i64::from(!ring), if ring { -hetero } else { 0 }, -long, -(atoms.len() as i64)]
}

/// The number of carbon atoms on the longest chain that goes through two of the centres or starts
/// at the only one.
fn chain(d: &Doc, atoms: &[usize], centres: &[usize]) -> usize {
    let mut best = 0;
    for &c in centres {
        let mut stack = vec![vec![c]];
        while let Some(p) = stack.pop() {
            if (centres.len() == 1 || p.len() > 1 && centres.contains(&p[p.len() - 1])) && p.len() > best {
                best = p.len();
            }
            for y in d.neighbors(p[p.len() - 1]) {
                if d.atoms[y].el == 6 && atoms.contains(&y) && !p.contains(&y) && p.len() < 60 {
                    stack.push([p.clone(), vec![y]].concat());
                }
            }
        }
    }
    best
}

/// The name of an anhydride with several links, or of one of carbonic or boric acid.
pub(super) fn name(d: &Doc) -> Option<String> {
    if d.atoms.len() > 250 || crate::smallacids::off() || crate::iupac::names_a_unit() || d.fragments().len() != 1 || d.atoms.iter().any(|a| a.isotope != 0 || a.radical != 0) || !crate::thiocarbonic::balanced(d) {
        return None;
    }
    let all = links(d);
    if all.is_empty() {
        return peroxy_link(d);
    }
    // (The oxygen anhydride is the basis of the name, the others are groups, P-65.7.6.4.2.)
    let el = all.iter().map(|l| d.atoms[l.0].el).min()?;
    let ties: Vec<(usize, usize, usize)> = all.into_iter().filter(|l| d.atoms[l.0].el == el).collect();
    let acids: Vec<usize> = acid_hydroxys(d).into_iter().chain((0..d.atoms.len()).filter(|&s| matches!(d.atoms[s].el, 16 | 34 | 52) && d.neighbors(s).len() == 1 && d.implicit_h(s) == 1 && acid_like(d, d.neighbors(s)[0]))).collect();
    if let [(o, a, b)] = ties[..] {
        return one_link(d, o, a, b, &acids);
    }
    // (An acid group left over is senior.)
    if !acids.is_empty() || ties.len() > 12 {
        return None;
    }
    // The acids that are left when the links are cut.
    let mut piece = vec![usize::MAX; d.atoms.len()];
    for s in 0..d.atoms.len() {
        if piece[s] != usize::MAX || ties.iter().any(|t| t.0 == s) {
            continue;
        }
        let mut st = vec![s];
        while let Some(x) = st.pop() {
            if piece[x] == usize::MAX && !ties.iter().any(|t| t.0 == x) {
                piece[x] = s;
                st.extend(d.neighbors(x));
            }
        }
    }
    let mut found: Vec<([i64; 6], String)> = Vec::new();
    let mut ids: Vec<usize> = piece.iter().copied().filter(|&p| p != usize::MAX).collect();
    ids.sort_unstable();
    ids.dedup();
    for id in ids {
        let atoms: Vec<usize> = (0..d.atoms.len()).filter(|&a| piece[a] == id).collect();
        // The links on it, with the centre of each on this side and on the other.
        let on: Vec<(usize, usize, usize)> = ties.iter().filter_map(|&(o, a, b)| if piece[a] == id { Some((o, a, b)) } else if piece[b] == id { Some((o, b, a)) } else { None }).collect();
        if (2..=6).contains(&on.len()) {
            // (Of two like groups of acids on one piece each is tried as the one in the middle:
            // which of them the name cites depends on the stand-ins alone.)
            let mut ways: Vec<Vec<usize>> = Vec::new();
            for turn in 0..on.len() {
                let each: Vec<(usize, usize)> = on.iter().enumerate().map(|(i, l)| (l.0, (i + turn) % on.len())).collect();
                let Some(places) = ester_places(d, &atoms, &each) else { continue };
                let mut cited: Vec<usize> = places.into_iter().filter(|w| w.1 < on.len()).map(|w| (w.1 + on.len() - turn) % on.len()).collect();
                cited.sort_unstable();
                let whole = cited.len() == on.len();
                if !ways.contains(&cited) {
                    ways.push(cited);
                }
                if whole {
                    break;
                }
            }
            found.extend(ways.iter().filter_map(|cited| around(d, &atoms, &on, el, cited)));
        }
    }
    found.sort_by(|a, b| a.0.cmp(&b.0).then_with(|| alpha_cmp(&a.1, &b.1)));
    found.into_iter().find_map(|f| checked(d, f.1))
}

/// Whether an atom is the centre of a carboxylic, sulfonic or like acid.
fn acid_like(d: &Doc, c: usize) -> bool {
    matches!(d.atoms[c].el, 6 | 16 | 15) && d.neighbors(c).into_iter().any(|y| chalcogen(d.atoms[y].el) && order(d, c, y) == 2)
}

/// One link: "acetic (ethyl carbonic) anhydride".
fn one_link(d: &Doc, o: usize, a: usize, b: usize, acids: &[usize]) -> Option<String> {
    let el = d.atoms[o].el;
    let (c, other) = if carbonic(d, a) { (a, b) } else { (b, a) };
    // (With an acid group left it is that acid, which is senior to the anhydride: "(acetyloxy)formic
    // acid", "(acetyloxy)boronic acid", P-67.3.1.)
    if !carbonic(d, c) || !acids.is_empty() {
        return None;
    }
    let mut words = [end_word(d, o, c)?, end_word(d, o, other)?];
    words.sort_by(|x, y| alpha_cmp(x, y));
    let words = if words[0] == words[1] { times(&words[0], 2)? } else { words.join(" ") };
    checked(d, nest_enclosures(&format!("{words} {}", closing(1, el)?)))
}

/// The name with one acid between the others, and how senior that acid is.
/// (`cited`: the acid groups that its name cites as such.)
fn around(d: &Doc, atoms: &[usize], on: &[(usize, usize, usize)], el: u8, cited: &[usize]) -> Option<([i64; 6], String)> {
    let each: Vec<(usize, usize)> = on.iter().enumerate().map(|(i, l)| (l.0, i)).collect();
    let main: Vec<(usize, usize, usize)> = on.iter().enumerate().filter(|x| cited.contains(&x.0)).map(|x| *x.1).collect();
    if main.is_empty() {
        return None;
    }
    // The acids on the other groups stay on it, as groups of its name.
    let mut whole = atoms.to_vec();
    for l in on.iter().filter(|l| !main.contains(l)) {
        whole.push(l.0);
        whole.extend(side(d, l.2, l.0)?);
    }
    let hydroxy: Vec<usize> = main.iter().map(|l| l.0).collect();
    let middle = as_acid(d, &whole, &hydroxy)?;
    let rank = rank(d, atoms, &main.iter().map(|l| l.1).collect::<Vec<_>>());
    let ends: Vec<String> = main.iter().map(|l| end_word(d, l.0, l.2)).collect::<Option<_>>()?;
    let mut kinds = ends.clone();
    kinds.sort_by(|a, b| alpha_cmp(a, b));
    kinds.dedup();
    let last = closing(main.len(), el)?;
    if let [link] = main[..] {
        let _ = link;
        let mut words = [middle, ends[0].clone()];
        words.sort_by(|a, b| alpha_cmp(a, b));
        return Some((rank, nest_enclosures(&format!("{} {last}", words.join(" ")))));
    }
    // An acid that is no hydrocarbon's: cited in its place in the alphabet (P-67.1.3.3).
    let inorganic = atoms.iter().all(|&a| d.atoms[a].el != 6 || crate::polyacid::carbonic_centre(d, a) || carbonic(d, a));
    let mut words: Vec<(String, String)> = Vec::new();
    if let [one] = &kinds[..] {
        words.push((one.clone(), times(one, main.len())?));
    } else {
        // The stand-ins are in the order of the acids' names, so that the lowest numbers go to
        // the same groups.
        let stands: Vec<(usize, usize)> = main.iter().zip(&ends).map(|(l, e)| Some((l.0, kinds.iter().position(|k| k == e)?))).collect::<Option<_>>()?;
        let mut on: Vec<(usize, usize)> = stands;
        // (The others are methyl groups, whose place is said by a prefix.)
        on.extend(each.iter().filter(|x| !main.iter().any(|l| l.0 == x.0)).map(|x| (x.0, 3)));
        for (places, which) in ester_places(d, atoms, &on)? {
            let w = kinds.get(which)?;
            words.push((w.clone(), placed_word(&places, w)?));
        }
        if words.len() != kinds.len() {
            return None;
        }
    }
    words.sort_by(|a, b| alpha_cmp(&a.0, &b.0));
    let mid = (middle.clone(), middle);
    if inorganic {
        words.push(mid);
        words.sort_by(|a, b| alpha_cmp(&a.0, &b.0));
    } else if words.len() == 2 && main.len() == 2 {
        // (Two acids in the order of the chain, P-65.7.6.1.)
        words.insert(1, mid);
    } else {
        words.push(mid);
    }
    Some((rank, nest_enclosures(&format!("{} {last}", words.into_iter().map(|w| w.1).collect::<Vec<_>>().join(" ")))))
}

// ---------------------------------------------------------------- name to structure

/// The acid of a word of an anhydride's name.
fn acid(word: &str) -> Option<Doc> {
    let w = if bare(word) != word { bare(word) } else { word };
    let full = if let [group, acid @ ("carbonic" | "dicarbonic")] = split_words(w)[..] {
        format!("{} hydrogen {}ate", bare(group), acid.strip_suffix("ic")?)
    } else if w.contains(' ') {
        // "4-(acetic butanedioic)": an acid with an anhydride's link of its own.
        let all = split_words(w);
        return if all.len() > 1 { row(&all, all.len() - 1, 8, true) } else { None };
    } else if let Some(x) = w.strip_suffix("(thioic)") {
        format!("{x}(thioic O-acid)")
    } else if w.ends_with("thioic") {
        format!("{w} O-acid")
    } else {
        format!("{w} acid")
    };
    let d = crate::formats::expand_labels(&crate::names::name_to_structure(&full)?);
    (d.fragments().len() == 1).then_some(d)
}

/// The places in front of an acid's word: "3,6-diacetic" → (["3", "6"], "diacetic").
fn places(word: &str) -> (Vec<String>, &str) {
    match word.split_once('-') {
        Some((l, r)) if !r.is_empty() && l.split(',').all(|x| !x.is_empty() && (x.trim_end_matches(['′', '″', '‴']).chars().all(|c| c.is_ascii_digit()) || matches!(x.trim_end_matches(['′', '″', '‴']), "p" | "P"))) => (l.split(',').map(|x| x.replace('p', "P")).collect(), r),
        _ => (Vec::new(), word),
    }
}

/// A word that says an acid so many times, or once.
fn counted(word: &str) -> Option<(Doc, usize)> {
    if let Some(d) = acid(word) {
        return Some((d, 1));
    }
    (2..=6).rev().find_map(|n| {
        let marked = MULT_COMPLEX.get(n).and_then(|m| word.strip_prefix(m)).filter(|r| bare(r) != *r);
        let r = marked.or_else(|| word.strip_prefix(MULT[n]))?;
        acid(r).map(|d| (d, n))
    })
}

/// The structure of such a name.
pub(super) fn structure(plain: &str) -> Option<Doc> {
    if crate::smallacids::off() || !(plain.ends_with("anhydride") || plain.ends_with("anhydride)")) {
        return None;
    }
    if plain.contains('\'') {
        return structure(&plain.replace("'''", "‴").replace("''", "″").replace('\'', "′"));
    }
    let peroxy = PEROXY.iter().find_map(|(w, e)| Some((plain.strip_suffix(w)?.strip_suffix(' ')?, 1, *e)));
    let (head, k, el) = peroxy.or_else(|| (1..=6).rev().find_map(|k| [8, 16, 34, 52].into_iter().find_map(|e| Some((plain.strip_suffix(closing(k, e)?.as_str())?.strip_suffix(' ')?, k, e)))))?;
    let mut parts: Vec<String> = Vec::new();
    // ("acetic methyl carbonic anhydride": the group belongs to the acid after it.)
    for w in split_words(head) {
        match parts.last_mut().filter(|p| matches!(w, "carbonic" | "dicarbonic") && p.trim_end_matches([')', ']', '}']).ends_with("yl")) {
            Some(p) => *p = format!("({p} {w})"),
            None => parts.push(w.to_string()),
        }
    }
    let words: Vec<&str> = parts.iter().map(|w| w.as_str()).collect();
    if k == 1 {
        // (The others with one link are read elsewhere.)
        if !words.iter().any(|w| half_ester(w) || w.strip_prefix("bis").is_some_and(half_ester)) {
            return None;
        }
        let ends: Vec<Doc> = match words[..] {
            [one] => counted(one).map(|(d, n)| vec![d; if n == 1 { 2 } else { n }])?,
            [a, b] => vec![acid(a)?, acid(b)?],
            _ => return None,
        };
        let [a, b] = &ends[..] else { return None };
        let (oa, ob) = (only(a)?, only(b)?);
        if peroxy.is_some() {
            let size = a.atoms.len();
            let mut m = a.clone();
            m.atoms.extend(b.atoms.iter().cloned());
            m.bonds.extend(b.bonds.iter().map(|k| {
                let mut k = k.clone();
                (k.a, k.b) = (k.a + size, k.b + size);
                k
            }));
            for o in [oa, size + ob] {
                m.atoms[o].hydrogens = None;
                m.atoms[o].el = el;
            }
            m.add_bond(oa, size + ob, 1, Stereo::None)?;
            return done(&m);
        }
        let mut m = joined(a, oa, b, ob)?;
        m.atoms[oa].el = el;
        return done(&m);
    }
    // (A word of two acids has links of its own: "4-(acetic butanedioic)".)
    let inner: usize = words.iter().map(|w| { let (l, r) = places(w); let r = if l.is_empty() { w } else { r }; if half_ester(r) { 0 } else { split_words(bare(r)).len() - 1 } }).sum();
    star(&words, k.checked_sub(inner)?, el).or_else(|| row(&words, k, el, false).and_then(|m| done(&m)))
}

/// A half ester of carbonic acid: "(ethyl carbonic)".
fn half_ester(w: &str) -> bool {
    matches!(split_words(bare(w))[..], [_, "carbonic" | "dicarbonic"])
}

fn done(d: &Doc) -> Option<Doc> {
    crate::formats::parse_smiles(&crate::formats::write_smiles_stereo(d)).ok()
}

/// The hydroxy group of an acid that has one acid group.
fn only(d: &Doc) -> Option<usize> {
    let [o] = acid_hydroxys(d)[..] else { return None };
    Some(o)
}

/// One acid with `k` acid groups and an acid on each of them.
fn star(words: &[&str], k: usize, el: u8) -> Option<Doc> {
    if !(2..=7).contains(&words.len()) {
        return None;
    }
    let mut out: Option<Doc> = None;
    for (i, w) in words.iter().enumerate() {
        let Some(core) = acid(w).filter(|d| acid_hydroxys(d).len() == k) else { continue };
        let others: Vec<&str> = words.iter().enumerate().filter(|x| x.0 != i).map(|x| *x.1).collect();
        let Some(m) = with_places(w, &others, k, el).or_else(|| in_any_order(&core, &others, k, el)) else { continue };
        if out.as_ref().is_some_and(|o| !crate::names::same_structure(o, &m)) {
            return None;
        }
        out = Some(m);
    }
    done(&out?)
}

/// The acids without places: every way of sharing them out must give the same compound.
fn in_any_order(core: &Doc, others: &[&str], k: usize, el: u8) -> Option<Doc> {
    let ohs = acid_hydroxys(core);
    let mut ends: Vec<(Doc, usize)> = Vec::new();
    for w in others {
        let (d, n) = counted(w)?;
        only(&d)?;
        ends.push((d, if others.len() == 1 && n == 1 { k } else { n }));
    }
    if ends.iter().map(|e| e.1).sum::<usize>() != k {
        return None;
    }
    let mut first: Option<Doc> = None;
    for way in ways(&ends.iter().map(|e| e.1).collect::<Vec<_>>()) {
        let mut m = core.clone();
        for (&o, &e) in ohs.iter().zip(&way) {
            m = joined(&m, o, &ends[e].0, only(&ends[e].0)?)?;
            m.atoms[o].el = el;
        }
        match &first {
            Some(f) if !crate::names::same_structure(f, &m) => return None,
            Some(_) => {}
            None => first = Some(m),
        }
    }
    first
}

/// Every order of so many things of each kind.
fn ways(counts: &[usize]) -> Vec<Vec<usize>> {
    if counts.iter().all(|&c| c == 0) {
        return vec![Vec::new()];
    }
    let mut out = Vec::new();
    for i in 0..counts.len() {
        if counts[i] > 0 {
            let mut less = counts.to_vec();
            less[i] -= 1;
            out.extend(ways(&less).into_iter().map(|w| [vec![i], w].concat()));
        }
    }
    out
}

/// The acids with their places, which are those of the groups of an ester: read with a
/// halogenomethyl group for each.
fn with_places(core: &str, others: &[&str], k: usize, el: u8) -> Option<Doc> {
    const HALOGENS: [(&str, u8); 4] = [("fluoro", 9), ("chloro", 17), ("bromo", 35), ("iodo", 53)];
    if others.len() > 4 {
        return None;
    }
    let mut ends: Vec<Doc> = Vec::new();
    let mut front: Vec<String> = Vec::new();
    let mut total = 0;
    for (w, h) in others.iter().zip(HALOGENS) {
        let (l, r) = places(w);
        if l.is_empty() {
            return None;
        }
        // ("3-chloropropanoic" is one word: a place stands before marks or a plain acid.)
        let (d, n) = counted(r)?;
        only(&d)?;
        if l.len() != n || bare(r) == r && n == 1 && substituted_acid(r) {
            return None;
        }
        total += n;
        let l: Vec<String> = l.iter().map(|x| x.replace('P', "O")).collect();
        let group = format!("({}methyl)", h.0);
        front.push(format!("{}-{}{group}", l.join(","), if n > 1 { MULT_COMPLEX.get(n)? } else { "" }));
        ends.push(d);
    }
    if total != k {
        return None;
    }
    let marks = core.trim_end_matches([')', ']', '}']);
    let ester = format!("{} {}ate{}", front.join(" "), marks.strip_suffix("ic")?, &core[marks.len()..]);
    let mut m = crate::formats::expand_labels(&crate::names::name_to_structure(&ester)?);
    for _ in 0..k {
        let (x, c, o) = (0..m.atoms.len()).find_map(|x| {
            HALOGENS.iter().any(|h| h.1 == m.atoms[x].el).then_some(())?;
            let [c] = m.neighbors(x)[..] else { return None };
            let nb = m.neighbors(c);
            let o = nb.iter().copied().find(|&o| o != x)?;
            (m.atoms[c].el == 6 && nb.len() == 2 && m.atoms[o].el == 8 && m.neighbors(o).into_iter().any(|a| a != c && acid_like(&m, a))).then_some((x, c, o))
        })?;
        let end = &ends[HALOGENS.iter().position(|h| h.1 == m.atoms[x].el)?];
        m.remove_atoms(&[x, c].into_iter().collect());
        let o = o - usize::from(x < o) - usize::from(c < o);
        m = joined(&m, o, end, only(end)?)?;
        m.atoms[o].el = el;
    }
    Some(m)
}

/// The acids in the order of a chain, "acetic dihexanedioic propanoic trianhydride" (P-65.7.6.2):
/// `k` links; with `open`, the last acid keeps an acid group.
fn row(words: &[&str], k: usize, el: u8, open: bool) -> Option<Doc> {
    let mut all: Vec<(Vec<String>, Doc)> = Vec::new();
    for w in words {
        let (d, n) = counted(w)?;
        all.extend(vec![(Vec::new(), d); n]);
    }
    if all.len() != k + 1 || k == 0 {
        return None;
    }
    let groups = |i: usize| if i == 0 || i == k && !open { 1 } else { 2 };
    if all.iter().enumerate().any(|(i, a)| acid_hydroxys(&a.1).len() != groups(i)) {
        return None;
    }
    // Either end of each acid in the middle may come first; all ways must be one compound.
    let middle = if open { k } else { k - 1 };
    let mut first: Option<Doc> = None;
    for turn in 0..1usize << middle {
        let mut m = all[0].1.clone();
        let mut on = only(&m)?;
        for (i, a) in all.iter().enumerate().skip(1) {
            let ohs = acid_hydroxys(&a.1);
            let far = if ohs.len() == 2 { usize::from(turn >> (i - 1) & 1 == 1) } else { 0 };
            let size = m.atoms.len();
            m = joined(&m, on, &a.1, ohs[far])?;
            m.atoms[on].el = el;
            if ohs.len() == 2 {
                let next = ohs[1 - far];
                on = size + next - usize::from(next > ohs[far]);
            }
        }
        match &first {
            Some(f) if !crate::names::same_structure(f, &m) => return None,
            Some(_) => {}
            None => first = Some(m),
        }
    }
    first
}

#[cfg(test)]
mod tests {
    use crate::formats::{expand_labels, parse_smiles};
    use crate::names::{name_to_structure, same_structure, structure_names};

    #[test]
    fn anhydrides_of_several_acids() {
        for (smi, want) in [
            ("CCC(=O)OC(=O)OC(C)C", "propanoic (propan-2-yl carbonic) anhydride"),
            ("CCC(=O)OC(=O)OC(=O)CC", "carbonic dipropanoic dianhydride"),
            ("CCC(=O)OC(=O)CCCC(=O)OC(=O)CC", "dipropanoic pentanedioic dianhydride"),
            ("CC(=O)OC(=O)CC(CC)C(=O)OC(=O)CC", "4-acetic 2-ethylbutanedioic 1-propanoic dianhydride"),
            ("CCC(=O)SC(=O)CCCC(=O)SC(=O)CC", "dipropanoic pentanedioic bis(thioanhydride)"),
            ("CCCC(=O)OC(=O)CCC(=O)OC(=O)CCC(=O)OC(=O)CCC", "butanoic butanedioic 4-(butanoyloxy)-4-oxobutanoic dianhydride"),
            ("CCOC(=O)OC(=O)CCCC(=O)OC(=O)OCC", "bis(ethyl carbonic) pentanedioic dianhydride"),
            ("CCC(=O)OB(OC(=O)CC)OC(=O)CC", "boric propanoic trianhydride"),
            ("CCC(=O)O[N+](=O)[O-]", "nitric propanoic anhydride"),
            ("CCC(=O)OON=O", "nitrous propanoic peroxyanhydride"),
            // With an acid group left, that acid is the parent.
            ("CCC(=O)OC(=O)O", "(propanoyloxy)formic acid"),
            ("CCC(=O)OC(=O)CCCC(=O)O", "5-oxo-5-(propanoyloxy)pentanoic acid"),
        ] {
            let d = expand_labels(&parse_smiles(smi).unwrap());
            assert_eq!(structure_names(&d).0.as_deref(), Some(want), "{smi}");
            assert!(name_to_structure(want).is_some_and(|b| same_structure(&expand_labels(&b), &d)), "{want}");
        }
        for (said, smi) in [("boric propanoic monoanhydride", "CCC(=O)OB(O)O"), ("carbonic propanoic monoanhydride", "CCC(=O)OC(=O)O")] {
            assert!(name_to_structure(said).is_some_and(|b| same_structure(&expand_labels(&b), &expand_labels(&parse_smiles(smi).unwrap()))), "{said}");
        }
    }
}
