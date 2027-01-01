//! Metallocenes, "ferrocene" and its kin (P-69.2.7): a metal between two cyclopentadienide rings
//! is one ring system, a heterocycle numbered 1 to 5 and 1′ to 5′, and takes suffixes and
//! prefixes as any other ring does: "1,1′-dimethylferrocene", "ruthenocenecarboxylic acid",
//! "1,1′-(ferrocene-1,1′-diyl)di(ethan-1-one)".
//!
//! A drawing shows the rings and the metal apart, as ions, or has bonds from the metal to the ten
//! carbon atoms. `joined` makes the second kind of the first: the metal joined to all ten atoms
//! by single bonds and no double bonds in the rings. Each carbon atom then has one place for a
//! group and all ten are alike, which is what the names count on. `apart` goes back to the ions.

use crate::doc::{Bond, Doc};
use crate::formats;
use crate::hetero::Template;
use std::collections::HashSet;

const C: u8 = 6;

/// The bonds of the two rings, and those of the metal, the last atom, to the ten carbon atoms.
const BONDS: &[(u8, u8)] = &[
    (0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (5, 6), (6, 7), (7, 8), (8, 9), (9, 5),
    (0, 10), (1, 10), (2, 10), (3, 10), (4, 10), (5, 10), (6, 10), (7, 10), (8, 10), (9, 10),
];

macro_rules! ocene {
    ($name:literal, $z:literal) => {
        Template {
            name: $name,
            atoms: &[(C, "1"), (C, "2"), (C, "3"), (C, "4"), (C, "5"), (C, "1′"), (C, "2′"), (C, "3′"), (C, "4′"), (C, "5′"), ($z, "6")],
            bonds: BONDS,
            indicated: 0,
            saturated: true,
            fixed_prefix: None,
        }
    };
}

/// The seven metallocenes with such a name, the senior one first: the list of the heteroatoms of
/// rings goes on after thallium through the groups 12, 11, 10 and so on.
pub static ALL: [Template; 7] = [
    ocene!("nickelocene", 28),
    ocene!("cobaltocene", 27),
    ocene!("ferrocene", 26),
    ocene!("ruthenocene", 44),
    ocene!("osmocene", 76),
    ocene!("chromocene", 24),
    ocene!("vanadocene", 23),
];

/// The additive name of a bare metallocene: "bis(η⁵-cyclopentadienyl)iron" for "ferrocene".
pub fn additive(name: &str) -> Option<String> {
    let t = ALL.iter().find(|t| t.name == name)?;
    Some(format!("bis(η⁵-cyclopentadienyl){}", crate::elements::ELEMENTS[t.atoms[10].0 as usize].name.to_lowercase()))
}

/// The place of a metal in that list.
pub fn rank(z: u8) -> Option<usize> {
    ALL.iter().position(|t| t.atoms[10].0 == z)
}

/// The name of a metallocene in a text, with the place where it starts and whether it has its
/// last letter: "ferrocene", "ferrocen" before a vowel.
pub fn word_in(text: &str) -> Option<(usize, &'static Template, bool)> {
    ALL.iter()
        .filter_map(|t| {
            let stem = t.name.trim_end_matches('e');
            text.rfind(stem).map(|i| (i, t, text[i + stem.len()..].starts_with('e')))
        })
        .max_by_key(|x| x.0)
}

/// The name without its last letter where a text begins with that of the group: "ferrocenyl…".
pub fn group_first(text: &str) -> Option<&'static str> {
    ALL.iter().map(|t| t.name.trim_end_matches('e')).find(|s| text.strip_prefix(s).is_some_and(|r| r.starts_with("yl") && !r.starts_with("ylidene")))
}

/// The two rings round the metal atom `i`, each in ring order, where it is joined to all ten of
/// their carbon atoms.
pub fn rings(d: &Doc, i: usize) -> Option<[Vec<usize>; 2]> {
    rank(d.atoms[i].el)?;
    let near = d.neighbors(i);
    if near.len() != 10 || d.atoms[i].label.is_some() || near.iter().any(|&x| d.atoms[x].el != C || d.atoms[x].label.is_some()) {
        return None;
    }
    let mut left = near.clone();
    let mut out: Vec<Vec<usize>> = Vec::new();
    while let Some(&first) = left.first() {
        let mut ring = vec![first];
        loop {
            let on: Vec<usize> = d.neighbors(*ring.last()?).into_iter().filter(|x| near.contains(x)).collect();
            if on.len() != 2 {
                return None;
            }
            match on.into_iter().find(|x| !ring.contains(x)) {
                Some(x) => ring.push(x),
                None => break,
            }
        }
        if ring.len() != 5 {
            return None;
        }
        left.retain(|x| !ring.contains(x));
        out.push(ring);
    }
    out.try_into().ok()
}

/// The ring atoms and the metal atoms of the metallocenes in a drawing that are drawn as one molecule.
pub fn members(d: &Doc) -> Vec<usize> {
    (0..d.atoms.len()).filter_map(|i| Some((i, rings(d, i)?))).flat_map(|(i, r)| r.concat().into_iter().chain([i])).collect()
}

/// Whether the atom `i` is the metal of a metallocene drawn as one molecule.
pub fn is_centre(d: &Doc, i: usize) -> bool {
    d.atoms[i].charge == 0 && is_whole(d, i)
}

/// The same for a metallocene or its cation, ferrocenium.
fn is_whole(d: &Doc, i: usize) -> bool {
    rings(d, i).is_some_and(|r| {
        let all: Vec<usize> = r.concat();
        matches!(d.atoms[i].charge, 0 | 1)
            && d.atoms[i].radical == 0
            && all.iter().all(|&x| d.atoms[x].charge == 0 && d.atoms[x].radical == 0)
            && d.bonds.iter().all(|b| b.order == 1 || !(all.contains(&b.a) && (all.contains(&b.b) || b.b == i) || b.a == i && all.contains(&b.b)))
    })
}

/// The ways to number a metallocene: either ring first, each from any atom in either direction.
pub fn numberings(rings: &[Vec<usize>; 2], metal: usize) -> Vec<Vec<usize>> {
    let turns = |r: &Vec<usize>| -> Vec<Vec<usize>> { (0..5).flat_map(|s| [(0..5).map(|k| r[(s + k) % 5]).collect(), (0..5).map(|k| r[(s + 5 - k) % 5]).collect()]).collect() };
    let (a, b) = (turns(&rings[0]), turns(&rings[1]));
    let pair = |x: &Vec<usize>, y: &Vec<usize>| x.iter().chain(y).copied().chain([metal]).collect::<Vec<usize>>();
    a.iter().flat_map(|x| b.iter().flat_map(move |y| [pair(x, y), pair(y, x)])).collect()
}

/// A cyclopentadienide ring: five carbon atoms, one with the charge, two double bonds, in no
/// other ring.
fn ionic_ring(d: &Doc, ring: &[usize]) -> bool {
    let inside = |b: &&Bond| ring.contains(&b.a) && ring.contains(&b.b);
    ring.len() == 5
        && ring.iter().all(|&i| d.atoms[i].el == C && d.atoms[i].label.is_none() && d.atoms[i].radical == 0 && d.degree(i) <= 3)
        && ring.iter().filter(|&&i| d.atoms[i].charge == -1).count() == 1
        && ring.iter().filter(|&&i| d.atoms[i].charge == 0).count() == 4
        && d.bonds.iter().filter(inside).filter(|b| b.order == 2).count() == 2
        && d.bonds.iter().filter(|b| ring.contains(&b.a) != ring.contains(&b.b)).all(|b| b.order == 1)
}

/// The metal joined to the atoms of its two rings by single bonds, the only ones there.
fn join(d: &mut Doc, metal: usize, rings: [&[usize]; 2], charge: i8) {
    let all: Vec<usize> = rings.concat();
    d.atoms[metal].charge = charge;
    for &i in &all {
        d.atoms[i].charge = 0;
        d.atoms[i].hydrogens = None;
    }
    for b in d.bonds.iter_mut().filter(|b| all.contains(&b.a) && all.contains(&b.b)) {
        b.order = 1;
    }
    for i in all {
        if d.find_bond(i, metal).is_none() {
            d.bonds.push(Bond { a: metal, b: i, order: 1, stereo: Default::default(), dbl: Default::default(), color: None, extra: None });
        }
    }
}

/// The structure with each of its metallocenes as one molecule, or None where all are drawn so.
pub fn joined(d: &Doc) -> Option<Doc> {
    // Bonds to all ten carbon atoms, and the double bonds or the charges of the rings as well.
    let free = |i: usize| d.atoms[i].charge as i32;
    let both: Vec<(usize, [Vec<usize>; 2])> = (0..d.atoms.len())
        .filter(|&i| rank(d.atoms[i].el).is_some() && !is_whole(d, i))
        .filter_map(|i| Some((i, rings(d, i)?)))
        .filter(|(i, r)| (0..=1).contains(&(free(*i) + r.iter().flatten().map(|&x| free(x)).sum::<i32>())) && r.iter().flatten().chain([i]).all(|&x| d.atoms[x].radical == 0))
        .collect();
    if !both.is_empty() {
        let mut e = d.clone();
        for (i, r) in &both {
            let charge = free(*i) + r.iter().flatten().map(|&x| free(x)).sum::<i32>();
            join(&mut e, *i, [&r[0], &r[1]], charge as i8);
        }
        return Some(e);
    }
    let ion = |a: &crate::doc::Atom| a.label.is_none() && matches!(a.charge, 2 | 3) && a.radical == 0 && rank(a.el).is_some();
    if !d.atoms.iter().any(ion) {
        return None;
    }
    let mut e = formats::expand_labels(d);
    let mut metals: Vec<usize> = (0..e.atoms.len()).filter(|&i| ion(&e.atoms[i]) && e.degree(i) == 0).collect();
    let all = crate::chem::sssr(&e);
    let found: Vec<Vec<usize>> = all.iter().filter(|r| ionic_ring(&e, r) && all.iter().filter(|o| o.iter().any(|i| r.contains(i))).count() == 1).cloned().collect();
    if metals.is_empty() || found.is_empty() {
        return None;
    }
    // (With more metal ions than the rings are enough for, those of one element take them.)
    if found.len() != 2 * metals.len() {
        let kinds: HashSet<u8> = metals.iter().map(|&i| e.atoms[i].el).collect();
        let [kind] = kinds.into_iter().filter(|&z| 2 * metals.iter().filter(|&&i| e.atoms[i].el == z).count() == found.len()).collect::<Vec<u8>>()[..] else { return None };
        metals.retain(|&i| e.atoms[i].el == kind);
    }
    let pairs = partners(&e, &metals, &found)?;
    for (metal, (a, b)) in metals.iter().zip(pairs) {
        let charge = e.atoms[*metal].charge - 2;
        join(&mut e, *metal, [&found[a], &found[b]], charge);
    }
    Some(e)
}

/// Which two rings each metal atom has. A ring with no group goes with one that has groups, and
/// otherwise the rings are shared out so that the parts make the fewest molecules. None where
/// two compounds could be meant.
fn partners(d: &Doc, metals: &[usize], rings: &[Vec<usize>]) -> Option<Vec<(usize, usize)>> {
    if let [_] = metals {
        return Some(vec![(0, 1)]);
    }
    let bare = |r: &usize| rings[*r].iter().all(|&i| d.degree(i) == 2);
    let (plain, rest): (Vec<usize>, Vec<usize>) = (0..rings.len()).partition(bare);
    let one_metal = metals.iter().all(|&i| d.atoms[i].el == d.atoms[metals[0]].el && d.atoms[i].charge == d.atoms[metals[0]].charge);
    if plain.len() == metals.len() && one_metal {
        return Some(rest.into_iter().zip(plain).collect());
    }
    if metals.len() > 4 {
        return None;
    }
    // Every way to share the rings out.
    fn ways(left: &[usize]) -> Vec<Vec<(usize, usize)>> {
        let Some((&a, rest)) = left.split_first() else { return vec![Vec::new()] };
        (0..rest.len())
            .flat_map(|k| {
                let others: Vec<usize> = rest.iter().enumerate().filter(|x| x.0 != k).map(|x| *x.1).collect();
                ways(&others).into_iter().map(move |mut w| {
                    w.push((a, rest[k]));
                    w
                })
            })
            .collect()
    }
    let made = |w: &[(usize, usize)]| {
        let mut e = d.clone();
        for (metal, p) in metals.iter().zip(w) {
            let charge = e.atoms[*metal].charge - 2;
            join(&mut e, *metal, [&rings[p.0], &rings[p.1]], charge);
        }
        e
    };
    let mut scored: Vec<((usize, usize), Vec<(usize, usize)>, Doc)> = ways(&(0..rings.len()).collect::<Vec<_>>())
        .into_iter()
        .map(|w| {
            let e = made(&w);
            ((w.iter().filter(|p| bare(&p.0) && bare(&p.1)).count(), e.fragments().len()), w, e)
        })
        .collect();
    let best = scored.iter().map(|x| x.0).min()?;
    scored.retain(|x| x.0 == best);
    let (_, first, e) = scored.first()?;
    // (Unlike metals could change places too.)
    (one_metal && scored[1..].iter().all(|x| crate::names::same_structure(&x.2, e))).then(|| first.clone())
}

/// The drawing of a structure with its metallocenes as ions: the metal alone, and the charge of
/// each ring on the first of its atoms that holds a group.
pub fn apart(d: &Doc) -> Option<Doc> {
    let metals: Vec<(usize, [Vec<usize>; 2])> = (0..d.atoms.len()).filter(|&i| rank(d.atoms[i].el).is_some() && is_whole(d, i)).filter_map(|i| Some((i, rings(d, i)?))).collect();
    if metals.is_empty() {
        return None;
    }
    let mut e = d.clone();
    for (metal, pair) in metals {
        e.bonds.retain(|b| b.a != metal && b.b != metal);
        e.atoms[metal].charge += 2;
        for ring in pair {
            let start = (0..5).filter(|&k| e.degree(ring[k]) > 2).min_by_key(|&k| ring[k]).or_else(|| (0..5).min_by_key(|&k| ring[k]))?;
            e.atoms[ring[start]].charge = -1;
            for k in [1, 3] {
                let (x, y) = (ring[(start + k) % 5], ring[(start + k + 1) % 5]);
                let b = e.find_bond(x, y)?;
                e.bonds[b].order = 2;
            }
        }
    }
    Some(e)
}

// ----------------------------------------------------------------------------------------------
// A bridge from one ring to the other
// ----------------------------------------------------------------------------------------------

/// The one metallocene whose rings are joined by a bridge and hold no other group: its atoms,
/// and the two ends of the bridge.
fn bridge(d: &Doc) -> Option<(Vec<usize>, [usize; 2])> {
    let mut found = None;
    for i in (0..d.atoms.len()).filter(|&i| rank(d.atoms[i].el).is_some() && is_centre(d, i)) {
        let pair = rings(d, i)?;
        let own: Vec<usize> = pair.iter().flatten().copied().chain([i]).collect();
        let on = |r: &Vec<usize>| -> Vec<usize> { r.iter().flat_map(|&a| d.neighbors(a)).filter(|x| !own.contains(x)).collect() };
        let (a, b) = (on(&pair[0]), on(&pair[1]));
        let ([a], [b]) = (&a[..], &b[..]) else { continue };
        let mut seen = vec![*a];
        let mut k = 0;
        while k < seen.len() {
            seen.extend(d.neighbors(seen[k]).into_iter().filter(|x| !own.contains(x) && !seen.contains(x)).collect::<Vec<_>>());
            k += 1;
        }
        if !seen.contains(b) {
            continue;
        }
        if found.is_some() {
            return None;
        }
        found = Some((own, [*a, *b]));
    }
    found
}

/// The name of a metallocene with a bridge from ring to ring. `whole` is the one that has it as
/// a part of a large ring, "1(1,1′)-ferrocenacyclotetraphane", which stands unless a chain with
/// the principal group is the parent: that has the metallocene as a group on two of its atoms,
/// "3,5-(ferrocene-1,1′-diyl)pentanoic acid". A bridge too short for a large ring is a group on
/// the metallocene, "1,1′-(dimethylsilanediyl)ferrocene".
pub fn bridged_name(d: &Doc, whole: Option<String>) -> Option<String> {
    let as_group = |n: &String| n.split("phan-").skip(1).any(|r| r.trim_start_matches(|c: char| c.is_ascii_digit() || matches!(c, ',' | '-')).starts_with("yl"));
    if whole.as_ref().is_some_and(|n| !as_group(n)) || !d.atoms.iter().any(|a| rank(a.el).is_some()) {
        return whole;
    }
    let Some((own, ends)) = bridge(d) else { return whole };
    let word = own.iter().find_map(|&i| rank(d.atoms[i].el)).map(|k| ALL[k].name);
    let Some(word) = word else { return whole };
    let keep: Vec<usize> = (0..d.atoms.len()).filter(|i| !own.contains(i)).collect();
    if crate::iupac::has_letters(d, &keep) {
        return whole;
    }
    let one = || (ends[0] == ends[1]).then(|| on_hydride(d, &keep, ends[0], word)).flatten();
    // (Its group says no charge and no free valence.)
    let paired = |i: usize| d.neighbors(i).into_iter().any(|j| d.atoms[j].charge * d.atoms[i].charge < 0);
    let plain = keep.iter().all(|&i| d.atoms[i].radical == 0 && (d.atoms[i].charge == 0 || paired(i)));
    on_chain(d, &keep, ends, word).or(whole).or_else(one).or_else(|| {
        if !plain {
            return None;
        }
        let at = ends.map(|e| d.atoms[e].pos);
        let group = crate::multiplic::ester_centre(d, &keep, &ends, &at).or_else(|| crate::multiplic::one_atom_centre(d, &keep, &ends))?;
        let group = if keep.len() == 1 || group == "carbonyl" { group } else { format!("({group})") };
        Some(format!("1,1′-{}{word}", crate::iupac::nest_enclosures(&group)))
    })
}

/// The metallocene as a group on the one atom of phosphorus, silicon, boron or one of their kin
/// that is its whole bridge. The hydride of that atom comes before the metallocene as the parent
/// (P-44.1.2): "(ferrocene-1,1′-diyl)(phenyl)phosphane", "(ferrocene-1,1′-diyl)di(methyl)silane";
/// where the rest has the principal group it is a group of its own, "4-[(ferrocene-1,1′-diyl)-
/// phosphanyl]benzoic acid".
fn on_hydride(d: &Doc, keep: &[usize], end: usize, word: &str) -> Option<String> {
    const WORDS: [(u8, &str, &str); 9] = [
        (15, "phosphan", "phosphanyl"),
        (33, "arsan", "arsanyl"),
        (51, "stiban", "stibanyl"),
        (83, "bismuthan", "bismuthanyl"),
        (14, "silan", "silyl"),
        (32, "german", "germyl"),
        (50, "stannan", "stannyl"),
        (82, "plumban", "plumbyl"),
        (5, "boran", "boranyl"),
    ];
    let &(_, parent, group) = WORDS.iter().find(|w| w.0 == d.atoms[end].el)?;
    if crate::smallacids::off() {
        return None;
    }
    let mut e = d.extract(&crate::doc::Selection { atoms: keep.iter().copied().collect(), ..Default::default() });
    let p = keep.iter().position(|&x| x == end)?;
    e.atoms[p].hydrogens = Some(d.implicit_h(end) as u8 + 2);
    let name = crate::iupac::structure_to_name(&e)?;
    let own = format!("({word}-1,1′-diyl)");
    // (The groups that the name's ending says are not among its prefixes.)
    let single = |r: &usize| e.find_bond(p, *r).is_some_and(|k| e.bonds[k].order == 1);
    let word_of = |r: usize| match e.atoms[r].el {
        6 => crate::thiocarbonic::group_name(&e, p, r),
        9 | 17 | 35 | 53 => crate::iupac::halo_prefix(e.atoms[r].el).map(str::to_string),
        _ => crate::thiocarbonic::on_nitrogen(&e, p, r).map(|g| crate::iupac::strip_paren(&g).to_string()),
    };
    let mut groups: Vec<String> = e.neighbors(p).into_iter().filter(single).map(word_of).collect::<Option<_>>()?;
    groups.retain(|g| !["hydroxy", "sulfanyl", "selanyl", "amino"].contains(&g.as_str()));
    let head = if groups.is_empty() { String::new() } else { crate::iupac::mononuclear_prefix(&groups) };
    let hydride = |r: &str| [parent, "phosphin", "arsin", "stibin", "borin"].iter().any(|w| r.starts_with(w));
    let rest = name.strip_prefix(&head).filter(|r| hydride(r.trim_start_matches(['-', 'λ', '⁴', '⁵'])));
    let said = if let Some(rest) = rest {
        groups.push(own);
        format!("{}{rest}", crate::iupac::mononuclear_prefix(&groups))
    } else {
        let (place, rest) = name.split_once(group)?;
        if e.degree(p) != 1 || !place.chars().all(|c| c.is_ascii_digit() || c == '-') {
            return None;
        }
        format!("{place}[{own}{group}]{rest}")
    };
    let back = crate::names::name_to_structure(&said)?;
    crate::names::same_structure(&formats::expand_labels(&back), &formats::expand_labels(d)).then_some(said)
}

/// Such a name read: a halogen atom stands in the place of each of the metallocene's two bonds.
/// (Two units that it joins have the word for them, "(ferrocene-1,1′-diyl)bis(diphenylphosphane)".)
pub fn on_one_atom(name: &str) -> Option<Doc> {
    if !name.contains("ocen") || !name.contains("diyl") && !name.contains("ylene") {
        return None;
    }
    // (Older: "(1,1'-ferrocenylene)phenylphosphine", "1,1'-ferrocenediyldimethylsilane".)
    let low = older(&crate::iupac::normalize(name));
    let open = ALL.iter().find_map(|t| low.strip_prefix(&format!("{}-1,1'-diyl", t.name)).filter(|r| r.starts_with(|c: char| c.is_ascii_lowercase() || c == '(')).map(|r| format!("({}-1,1'-diyl){r}", t.name)));
    let low = open.unwrap_or(low);
    let (t, before, after) = ALL.iter().find_map(|t| low.split_once(&format!("({}-1,1'-diyl)", t.name)).map(|(a, b)| (t, a, b)))?;
    let d = crate::names::name_to_structure(&format!("{before}di(astato){}", after.trim_start_matches('-')))?;
    let marks: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].el == 85).collect();
    let [a, b] = marks[..] else { return None };
    let (x, y) = (*d.neighbors(a).first()?, *d.neighbors(b).first()?);
    let el = d.atoms[x].el;
    if x != y || !matches!(el, 15 | 33 | 51 | 83 | 14 | 32 | 50 | 82 | 5) || d.neighbors(x).into_iter().any(|z| d.atoms[z].el == el) {
        return None;
    }
    let keep: Vec<usize> = (0..d.atoms.len()).filter(|i| ![a, b].contains(i)).collect();
    let end = keep.iter().position(|&k| k == x)?;
    bridged(d.extract(&crate::doc::Selection { atoms: keep.iter().copied().collect(), ..Default::default() }), t, [end, end])
}

/// The metallocene as a group on two atoms of the chain that has the principal group: the chain
/// is named with a halogen atom in each of the two places.
fn on_chain(d: &Doc, keep: &[usize], ends: [usize; 2], word: &str) -> Option<String> {
    let (el, mark) = [(9u8, "fluoro"), (17, "chloro"), (35, "bromo"), (53, "iodo")].into_iter().find(|m| !d.atoms.iter().any(|a| a.el == m.0))?;
    let mut e = d.extract(&crate::doc::Selection { atoms: keep.iter().copied().collect(), ..Default::default() });
    for end in ends {
        let p = keep.iter().position(|&x| x == end)?;
        let x = e.add_atom(e.atoms[p].pos + egui::vec2(crate::doc::BOND_LEN, 0.0), el);
        e.add_bond(p, x, 1, Default::default())?;
    }
    if !crate::iupac::has_principal_group(&e) {
        return None;
    }
    let name = crate::iupac::structure_to_name(&e)?;
    let (before, after) = name.split_once(&format!("-di{mark}"))?;
    let start = before.rfind(|c: char| !(c.is_ascii_digit() || c == ',')).map_or(0, |k| k + before[k..].chars().next().map_or(1, char::len_utf8));
    let (front, places) = before.split_at(start);
    let open = front.chars().map(|c| i32::from("([{".contains(c)) - i32::from(")]}".contains(c))).sum::<i32>();
    // (Another group beside it could stand in a wrong place of the alphabet.)
    let alone = front.is_empty() && after.starts_with(|c: char| c.is_alphabetic()) && !after.contains("yl");
    (open == 0 && places.split(',').count() == 2 && (alone || word == "ferrocene" && mark == "fluoro")).then(|| format!("{front}{places}-({word}-1,1′-diyl){after}"))
}

/// Such names read: the metallocene as a group on two atoms of a chain, "3,5-(ferrocene-1,1′-
/// diyl)pentanoic acid", or the bridge as a group on it, "1,1′-(dimethylsilanediyl)ferrocene",
/// "1,1′-trimethyleneferrocene"; the older "[3]ferrocenophane", "[3]ferrocenophan-1-one" and
/// "[1.1]ferrocenophane"; and "benzoferrocene".
pub fn structure(name: &str) -> Option<Doc> {
    let low = crate::iupac::normalize(name);
    let t = ALL.iter().find(|t| low.contains(t.name.trim_end_matches('e')))?;
    let stem = t.name.trim_end_matches('e');
    if let Some((_, d)) = benzo().iter().find(|b| b.0 == low) {
        return Some(d.clone());
    }
    if let Some(new) = phane_word(&low, stem).or_else(|| in_marks(&low, stem)) {
        return crate::names::name_to_structure(&new);
    }
    // The chain, or the bridge, and its two atoms.
    let (d, ends) = if let Some((before, after)) = low.split_once(&format!("-({stem}e-1,1'-diyl)")) {
        let start = before.rfind(|c: char| !(c.is_ascii_digit() || c == ',')).map_or(0, |k| k + before[k..].chars().next().map_or(1, char::len_utf8));
        if before[start..].split(',').filter(|l| !l.is_empty()).count() != 2 {
            return None;
        }
        let d = crate::names::name_to_structure(&format!("{before}-diastato{after}"))?;
        let marks: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].el == 85).collect();
        let [a, b] = marks[..] else { return None };
        let (x, y) = (*d.neighbors(a).first()?, *d.neighbors(b).first()?);
        if !d.fragments().iter().any(|f| f.contains(&a) && f.contains(&b)) {
            return None;
        }
        let keep: Vec<usize> = (0..d.atoms.len()).filter(|i| ![a, b].contains(i)).collect();
        let at = |i: usize| keep.iter().position(|&k| k == i);
        let ends = [at(x)?, at(y)?];
        (d.extract(&crate::doc::Selection { atoms: keep.iter().copied().collect(), ..Default::default() }), ends)
    } else {
        let group = low.strip_suffix(t.name)?.strip_prefix("1,1'-")?;
        let (d, sites) = crate::multiplic::core_or_group(group, 2)?;
        let [x, y] = sites[..] else { return None };
        (d, [x, y])
    };
    bridged(d, t, ends)
}

/// The metallocene `t` put on two atoms, or one, of a structure with a bond from each of its rings.
fn bridged(mut d: Doc, t: &Template, ends: [usize; 2]) -> Option<Doc> {
    let first = d.atoms.len();
    for &(el, _) in t.atoms {
        d.add_atom(egui::Pos2::ZERO, el);
    }
    for &(a, b) in t.bonds {
        d.add_bond(first + a as usize, first + b as usize, 1, Default::default())?;
    }
    for (k, end) in [0, 5].into_iter().zip(ends) {
        d.add_bond(end, first + k, 1, Default::default())?;
    }
    formats::parse_smiles(&formats::write_smiles_stereo(&d)).ok()
}

/// Older forms of such names in the present one: "1,1'-ferrocenedicarboxylic acid" →
/// "ferrocene-1,1'-dicarboxylic acid", "1,1'-ferrocenediboronic acid" → "(ferrocene-1,1'-diyl)-
/// diboronic acid", "ferroceneboronic acid" → "ferrocenylboronic acid", "ferrocenoyl" →
/// "ferrocenecarbonyl"; and "bis(cyclopentadienyl)iron", "dicyclopentadienyliron(II)" with the
/// mark of the rings' bonds, "bis(η⁵-cyclopentadienyl)iron". (In small letters.)
pub fn older(s: &str) -> String {
    // The ions of the bare ones: "ferrocenium", "cobaltocenium", "decamethylferrocenium".
    if let Some((t, head)) = ALL.iter().find_map(|t| Some((t, s.strip_suffix("ium")?.strip_suffix(t.name.trim_end_matches('e'))?))) {
        let metal = crate::elements::ELEMENTS[t.atoms[10].0 as usize].name.to_lowercase();
        match head {
            "" => return format!("bis(η⁵-cyclopentadienyl){metal}(1+)"),
            "decamethyl" => return format!("bis(η⁵-pentamethylcyclopentadienyl){metal}(1+)"),
            _ => {}
        }
    }
    // ("ferricenium".)
    if s == "ferricenium" {
        return older("ferrocenium");
    }
    if s.contains("cyclopentadienyl") && !s.contains(['η', ' ']) {
        let whole = s.strip_suffix("(ii)").unwrap_or(s);
        let metal = |t: &Template| crate::elements::ELEMENTS[t.atoms[10].0 as usize].name.to_lowercase();
        if let Some(head) = ALL.iter().find_map(|t| whole.strip_suffix(metal(t).as_str())) {
            let ring = head.strip_prefix("bis(").and_then(|r| r.strip_suffix(')')).or_else(|| head.strip_prefix("di")).filter(|r| r.ends_with("cyclopentadienyl"));
            if let Some(ring) = ring {
                return format!("bis(η⁵-{ring}){}", &whole[head.len()..]);
            }
        }
    }
    if !ALL.iter().any(|t| s.contains(t.name.trim_end_matches('e'))) {
        return s.to_string();
    }
    let mut s = s.replace("1,1′-", "1,1'-");
    for t in &ALL {
        let stem = t.name.trim_end_matches('e');
        if !s.contains(stem) {
            continue;
        }
        for group in ["boronic acid", "methanol", "methanamine", "ethanol", "acetic acid"] {
            s = s.replace(&format!("1,1'-{stem}edi{group}"), &format!("({stem}e-1,1'-diyl)di{group}"));
        }
        // ("(1,1'-ferrocenediyl)dimethylsilane", "1,1'-ferrocenediyldimethylsilane".)
        s = s.replace(&format!("1,1'-{stem}ylene"), &format!("1,1'-{stem}ediyl"));
        let (old, new) = (format!("1,1'-{stem}ediyl"), format!("({stem}e-1,1'-diyl)"));
        s = s.replace(&format!("({old})"), &new);
        if let Some((before, after)) = s.split_once(&old).filter(|(b, a)| !b.ends_with(['(', '[', '{']) && a.starts_with(|c: char| c.is_ascii_lowercase() || c == '(')) {
            s = format!("{before}{new}{after}");
        }
        s = s.replace(&format!("1,1'-{stem}edi"), &format!("{stem}e-1,1'-di"));
        s = s.replace(&format!("{stem}eboronic acid"), &format!("{stem}ylboronic acid")).replace(&format!("{stem}oyl"), &format!("{stem}ecarbonyl"));
    }
    s
}

/// Two metallocenes joined to each other by the name of the group: "1,1″-biferrocenyl",
/// "1′,1‴-dibromo-1,1″-biferrocenyl", "diferrocenyl", as "biphenylyl" was written for biphenyl.
pub fn joined_word(name: &str) -> Option<String> {
    let low = name.to_ascii_lowercase();
    ALL.iter().find_map(|t| {
        let stem = t.name.trim_end_matches('e');
        if let Some(h) = low.strip_suffix(&format!("bi{stem}yl")) {
            return Some(format!("{}bi{stem}e", &name[..h.len()]));
        }
        [format!("di{stem}yl"), format!("bis({stem}yl)"), format!("bis{stem}yl")].contains(&low).then(|| format!("1,1″-bi{stem}e"))
    })
}

/// "(3)ferrocenophane", "(3)(1,1')ferrocenophan-1-one", "(1.1)ferrocenophane" as the names with
/// the rings of a large ring: "1(1,1')-ferrocenacyclotetraphane", "…phan-2-one". The bridge is
/// numbered from 1 there, and from 2 here.
fn phane_word(low: &str, stem: &str) -> Option<String> {
    let (bridge, rest) = low.strip_prefix('(')?.split_once(')')?;
    let rest = rest.strip_prefix("(1,1')").unwrap_or(rest).trim_start_matches('-');
    let tail = rest.strip_prefix(stem)?.strip_prefix("ophan")?;
    let parts: Vec<usize> = bridge.split('.').map(|x| x.parse().ok().filter(|n| (1..30).contains(n))).collect::<Option<_>>()?;
    match parts[..] {
        [1] if tail == "e" => Some(format!("1,1'-methylene{stem}e")),
        [n] if n > 1 => {
            let end = if tail == "e" {
                tail.to_string()
            } else {
                let (place, word) = tail.strip_prefix('e').unwrap_or(tail).strip_prefix('-')?.split_once('-')?;
                format!("-{}-{word}", place.parse::<usize>().ok().filter(|k| (1..=n).contains(k))? + 1)
            };
            Some(format!("1(1,1')-{stem}acyclo{}phan{end}", crate::phane::numeral(n + 1)?))
        }
        [m, n] if tail == "e" => Some(format!("1,{}(1,1')-di{stem}acyclo{}phane", m.min(n) + 2, crate::phane::numeral(m + n + 2)?)),
        _ => None,
    }
}

/// A group of several parts on the second ring put in marks, where the name has none: Formula wrote
/// "1′-hydrazinecarbonylferrocene-1-carboxylic acid" up to version 0.0.216.
fn in_marks(low: &str, stem: &str) -> Option<String> {
    let (head, tail) = low.split_at(low.rfind(stem)?);
    let (before, group) = head.rsplit_once("1'-")?;
    (!group.is_empty() && group.chars().all(|c| c.is_ascii_alphabetic()) && !before.ends_with(',')).then(|| format!("{before}1'-({group}){tail}"))
}

/// The metallocenes with one benzene ring fused to a ring of theirs, by name: "benzoferrocene".
/// Only the bare compounds have such names.
fn benzo() -> &'static [(String, Doc)] {
    static MADE: std::sync::OnceLock<Vec<(String, Doc)>> = std::sync::OnceLock::new();
    MADE.get_or_init(|| {
        ALL.iter()
            .filter_map(|t| {
                let metal = crate::elements::symbol(t.atoms[10].0);
                Some((format!("benzo{}", t.name), formats::parse_smiles(&format!("[CH-]1C=CC2=CC=CC=C12.[CH-]1C=CC=C1.[{metal}+2]")).ok()?))
            })
            .collect()
    })
}

/// "benzoferrocene" for such a compound drawn as ions, and its name as a complex.
pub fn benzo_name(d: &Doc) -> Option<(String, String)> {
    let metal = d.atoms.iter().find(|a| rank(a.el).is_some() && a.charge == 2)?.el;
    if d.atoms.len() != 15 || d.atoms.iter().any(|a| a.isotope != 0 || a.label.is_some()) {
        return None;
    }
    let (name, _) = benzo().iter().find(|b| crate::names::same_structure(&b.1, d))?;
    Some((name.clone(), format!("(η⁵-cyclopentadienyl)(η⁵-indenyl){}", crate::elements::ELEMENTS[metal as usize].name.to_lowercase())))
}
