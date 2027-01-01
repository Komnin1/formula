//! Esters of one diol or polyol with several acid groups (P-65.6.3.3.3). The group of the
//! alcohol is cited with a free valence for each ester group and the acids follow with their
//! number: "3-hydroxypropane-1,2-diyl diacetate", "2-[(acetyloxy)methyl]oxane-3,4,5-triyl
//! triacetate", "propane-1,2,3-triyl 1,2-diacetate 3-propanoate".
//!
//! The name with one ester group and the others as acyloxy prefixes is made first: it settles
//! which acid is the senior one. This module puts the polyvalent name in its place.

use crate::doc::{Doc, Selection};
use std::collections::HashSet;

/// One ester group: the oxygen, the alcohol's atom on it, and all atoms on the acid's side,
/// the oxygen among them.
pub(crate) struct Link {
    pub(crate) o: usize,
    pub(crate) x: usize,
    pub(crate) acid: Vec<usize>,
}

thread_local! {
    /// Set while a structure is named only to compare it: one read back from its name, or one
    /// drawn with the letters a name states.
    static OFF: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

pub(crate) fn without<T>(f: impl FnOnce() -> T) -> T {
    let old = OFF.with(|o| o.replace(true));
    let out = f();
    OFF.with(|o| o.set(old));
    out
}

/// The ester groups of carboxylic, carbamic, sulfonic and sulfinic acids.
pub(crate) fn links(d: &Doc) -> Vec<Link> {
    let order = |a: usize, b: usize| d.find_bond(a, b).map_or(0, |k| d.bonds[k].order);
    let oxo = |c: usize| d.neighbors(c).into_iter().filter(|&y| d.atoms[y].el == 8 && order(c, y) == 2 && d.neighbors(y).len() == 1).count();
    let mut out = Vec::new();
    for o in 0..d.atoms.len() {
        if d.atoms[o].el != 8 || d.atoms[o].charge != 0 {
            continue;
        }
        let [p, q] = d.neighbors(o)[..] else { continue };
        if order(o, p) != 1 || order(o, q) != 1 {
            continue;
        }
        let acyl = |c: usize| {
            let rest: Vec<usize> = d.neighbors(c).into_iter().filter(|&y| y != o && order(c, y) == 1).collect();
            let plain = rest.len() <= 1 && rest.iter().all(|&y| matches!(d.atoms[y].el, 6 | 7));
            d.atoms[c].charge == 0 && plain && (d.atoms[c].el == 6 && oxo(c) == 1 || d.atoms[c].el == 16 && (1..=2).contains(&oxo(c)) && rest.len() == 1)
        };
        for (c, x) in [(p, q), (q, p)] {
            // (An alcohol, or a silanol or its like: "dibutylstannanediyl diacetate". A ring's C=N bond
            // may stand on either side of the carbon atom in "pyridine-2,5-diyl diacetate".)
            let imidic = |x: usize| d.neighbors(x).into_iter().any(|y| order(x, y) == 2 && d.atoms[y].el != 6) && (crate::smallacids::off() || !crate::iupac::atom_in_ring(d, x));
            if !acyl(c) || !matches!(d.atoms[x].el, 6 | 14 | 32 | 50 | 82) || d.atoms[x].charge != 0 || acyl(x) || imidic(x) {
                continue;
            }
            // Everything on the acid's side. (In a lactone the alcohol is there too.)
            let mut acid = vec![o, c];
            let mut at = 1;
            while at < acid.len() {
                for y in d.neighbors(acid[at]) {
                    if !acid.contains(&y) {
                        acid.push(y);
                    }
                }
                at += 1;
            }
            if !acid.contains(&x) {
                acid.sort_unstable();
                out.push(Link { o, x, acid });
            }
        }
    }
    out
}

/// The anion's name of the acid on one side of an ester group: "acetate".
fn anion(d: &Doc, link: &Link) -> Option<String> {
    let part = d.extract(&Selection { atoms: link.acid.iter().copied().collect(), ..Default::default() });
    let acid = crate::iupac::name_part(d, &part, &link.acid)?;
    let stem = acid.strip_suffix("ic acid")?;
    (!stem.contains(' ')).then(|| format!("{stem}ate"))
}

/// A ring system or a run of carbon atoms outside rings.
struct Unit {
    ring: bool,
    atoms: Vec<usize>,
}

fn units(d: &Doc) -> Vec<Unit> {
    let rings = crate::chem::sssr(d);
    let mut out: Vec<Unit> = Vec::new();
    for r in rings {
        let mut atoms = r;
        let mut k = 0;
        while k < out.len() {
            if out[k].atoms.iter().any(|a| atoms.contains(a)) {
                let u = out.remove(k);
                atoms.extend(u.atoms.into_iter().filter(|a| !atoms.contains(a)).collect::<Vec<_>>());
                k = 0;
            } else {
                k += 1;
            }
        }
        out.push(Unit { ring: true, atoms });
    }
    let ringed: HashSet<usize> = out.iter().flat_map(|u| u.atoms.iter().copied()).collect();
    let mut seen: HashSet<usize> = HashSet::new();
    for s in 0..d.atoms.len() {
        let el = d.atoms[s].el;
        if !matches!(el, 6 | 14 | 32 | 50 | 82) || ringed.contains(&s) || !seen.insert(s) {
            continue;
        }
        let mut atoms = vec![s];
        let mut at = 0;
        while at < atoms.len() {
            for y in d.neighbors(atoms[at]) {
                // (Tin atoms and their like, joined by a chalcogen, are one chain: "distannoxane".)
                let link = el != 6 && matches!(d.atoms[y].el, 8 | 16 | 34 | 52) && d.neighbors(y).len() == 2 && d.neighbors(y).into_iter().all(|z| d.atoms[z].el == el);
                if (d.atoms[y].el == el || link) && !ringed.contains(&y) && seen.insert(y) {
                    atoms.push(y);
                }
            }
            at += 1;
        }
        out.push(Unit { ring: false, atoms });
    }
    out
}

/// The atoms on the way between two atoms of a run of carbon atoms, both included.
fn way(d: &Doc, run: &[usize], from: usize, to: usize) -> Vec<usize> {
    let mut stack = vec![vec![from]];
    while let Some(p) = stack.pop() {
        let last = p[p.len() - 1];
        if last == to {
            return p;
        }
        for y in d.neighbors(last) {
            if run.contains(&y) && !p.contains(&y) {
                stack.push([p.clone(), vec![y]].concat());
            }
        }
    }
    Vec::new()
}

/// The number of atoms in the longest chain of a run that goes through all the given atoms.
fn longest_through(d: &Doc, run: &[usize], on: &[usize]) -> usize {
    let ends: Vec<usize> = run.iter().copied().filter(|&a| d.neighbors(a).into_iter().filter(|y| run.contains(y)).count() <= 1).collect();
    let mut best = 0;
    for (i, &a) in ends.iter().enumerate() {
        for &b in &ends[i..] {
            let p = way(d, run, a, b);
            if p.len() > best && on.iter().all(|x| p.contains(x)) {
                best = p.len();
            }
        }
    }
    best
}

/// The sets of ester groups that one ring system or one chain holds, for the groups given.
fn sets(d: &Doc, unit: &Unit, links: &[Link], of: &[usize]) -> Vec<Vec<usize>> {
    let here: Vec<usize> = of.iter().copied().filter(|&l| unit.atoms.contains(&links[l].x)).collect();
    if unit.ring || here.len() < 2 {
        return if here.is_empty() { Vec::new() } else { vec![here] };
    }
    let mut out: Vec<Vec<usize>> = Vec::new();
    for (i, &a) in here.iter().enumerate() {
        for &b in &here[i..] {
            let p = way(d, &unit.atoms, links[a].x, links[b].x);
            let s: Vec<usize> = here.iter().copied().filter(|&l| p.contains(&links[l].x)).collect();
            if !out.contains(&s) {
                out.push(s);
            }
        }
    }
    let most = out.iter().map(|s| s.len()).max().unwrap_or(0);
    out.retain(|s| s.len() == most);
    out
}

/// The group of the alcohol with a free valence for each ester group of the set.
fn group(d: &Doc, links: &[Link], set: &[usize]) -> Option<(Vec<usize>, Vec<usize>, Vec<egui::Pos2>)> {
    let gone: HashSet<usize> = set.iter().flat_map(|&l| links[l].acid.iter().copied()).collect();
    let rest: Vec<usize> = (0..d.atoms.len()).filter(|a| !gone.contains(a)).collect();
    // (No group's alcohol stands on the acid's side of another.)
    if set.iter().any(|&l| gone.contains(&links[l].x)) || rest.is_empty() {
        return None;
    }
    Some((rest, set.iter().map(|&l| links[l].x).collect(), set.iter().map(|&l| d.atoms[links[l].o].pos).collect()))
}

/// The locants of the free valences at the end of a polyvalent group's name.
fn valence_locants(group: &str) -> Vec<String> {
    let head = match group.rsplit_once('-') {
        Some((h, end)) if ["diyl", "triyl", "tetrayl", "pentayl", "hexayl", "heptayl", "octayl", "phenylene"].contains(&end) => h,
        _ => return Vec::new(),
    };
    let list = head.rsplit_once('-').map_or(head, |x| x.1);
    let locants: Vec<String> = list.split(',').map(|l| l.to_string()).collect();
    if locants.iter().all(|l| l.starts_with(|c: char| c.is_ascii_digit())) { locants } else { Vec::new() }
}

/// Which of like groups is the senior one: the lowest locants of the free valences, then the
/// most groups on the parent, then their lowest locants together and in the order cited
/// (P-44.4.1, P-45.2).
fn rank_of(group: &str) -> Vec<Vec<i64>> {
    let valences: Vec<i64> = valence_locants(group).iter().map(|l| l.trim_end_matches(|c: char| !c.is_ascii_digit()).parse().unwrap_or(0)).collect();
    let all = crate::iupac::prefix_locants(crate::iupac::split_descriptors(group).1);
    let own = all[..all.len().saturating_sub(valences.len())].to_vec();
    let mut set = own.clone();
    set.sort_unstable();
    vec![valences, vec![-(own.len() as i64)], set, own]
}

/// The name of an ester of a polyol in place of `mono`, which cites one ester group and gives
/// the others as prefixes: "3-(acetyloxy)-2-hydroxypropyl acetate".
pub(crate) fn name(d: &Doc, mono: &str) -> Option<String> {
    let (alcohol, senior) = mono.rsplit_once(' ')?;
    if alcohol.contains(' ') || !(senior.ends_with("ate") && alcohol.contains("oxy")) || OFF.with(|o| o.get()) || crate::iupac::names_a_unit() || crate::iupac::p8() {
        return None;
    }
    if d.fragments().len() != 1 || d.atoms.iter().any(|a| a.isotope != 0 || a.radical != 0) {
        return None;
    }
    let links = links(d);
    if !(2..=40).contains(&links.len()) {
        return None;
    }
    let anions: Vec<Option<String>> = links.iter().map(|l| anion(d, l)).collect();
    let main: Vec<usize> = (0..links.len()).filter(|&l| anions[l].as_deref() == Some(senior)).collect();
    if main.is_empty() {
        return None;
    }
    let units = units(d);
    // All ester groups on one ring or chain, of unlike acids: each acid is cited with the
    // locants of its groups (P-65.6.3.3.3.2).
    let every: Vec<usize> = (0..links.len()).collect();
    // (A language without words for such a name has the one with the others as prefixes.)
    for unit in units.iter().filter(|_| !crate::smallacids::off()) {
        for set in sets(d, unit, &links, &every) {
            let inner = |l: usize| set.iter().any(|&s| s != l && links[s].acid.contains(&links[l].o));
            if set.len() < 2 || !set.iter().any(|l| main.contains(l)) || set.iter().all(|l| anions[*l] == anions[set[0]]) || every.iter().any(|&l| !set.contains(&l) && !inner(l)) {
                continue;
            }
            let (centre, sites, pos) = group(d, &links, &set)?;
            let head = crate::multiplic::ester_centre(d, &centre, &sites, &pos)?;
            let acids: Vec<String> = set.iter().map(|&l| anions[l].clone()).collect::<Option<_>>()?;
            return unlike(d, &head, &sites, &acids, mono);
        }
    }
    if let Some(n) = on_like_parts(d, &links, &anions, &main, mono) {
        return Some(n);
    }
    heads(d, &links, &main).into_iter().find_map(|(head, set)| checked(d, format!("{head} {}", crate::salts::multiplied_anion(senior, set.len())), mono))
}

/// Unlike acids on a group made of like parts, whose places are all alike: "oxydi(ethane-2,1-diyl)
/// acetate propanoate" (P-65.6.3.3.3.2).
fn on_like_parts(d: &Doc, links: &[Link], anions: &[Option<String>], main: &[usize], mono: &str) -> Option<String> {
    if crate::smallacids::off() {
        return None;
    }
    let outer: Vec<usize> = (0..links.len()).filter(|&l| !(0..links.len()).any(|s| s != l && links[s].acid.contains(&links[l].o))).collect();
    if !(2..=6).contains(&outer.len()) || !outer.iter().any(|l| main.contains(l)) || outer.iter().all(|&l| anions[l] == anions[outer[0]]) {
        return None;
    }
    let (centre, sites, pos) = group(d, links, &outer)?;
    let acids: Vec<String> = outer.iter().map(|&l| anions[l].clone()).collect::<Option<_>>()?;
    // ("[1,1′-biphenyl]-3,4′-diyl 3-acetate 4′-propanoate")
    let whole = crate::multiplic::ester_centre(d, &centre, &sites, &pos);
    whole.into_iter().chain(crate::multiplic::ester_centres_of_parts(d, &centre, &sites)).take(4).find_map(|head| unlike(d, &head, &sites, &acids, mono))
}

/// The names of the polyol's group with a free valence for each of the acid's groups `main` that
/// one ring or chain has, or that like parts have one each, with these groups; the senior first.
pub(crate) fn heads(d: &Doc, links: &[Link], main: &[usize]) -> Vec<(String, Vec<usize>)> {
    let units = units(d);
    // The ring or chain with the most ester groups of the senior acid; a ring before a chain,
    // the senior ring, the longer chain (P-44.1.1, P-44.1.2.2, P-44.2, P-44.3).
    let mut found: Vec<((usize, bool, Vec<i64>), Vec<usize>)> = Vec::new();
    for unit in &units {
        for set in sets(d, unit, links, main) {
            let on: Vec<usize> = set.iter().map(|&l| links[l].x).collect();
            let rank = if unit.ring {
                let els: Vec<u8> = unit.atoms.iter().map(|&a| d.atoms[a].el).collect();
                let inside = d.bonds.iter().filter(|b| unit.atoms.contains(&b.a) && unit.atoms.contains(&b.b)).count();
                crate::iupac::ring_rank(&els, inside + 1 - unit.atoms.len()).into_iter().map(|v| -v).collect()
            } else {
                vec![-(longest_through(d, &unit.atoms, &on) as i64)]
            };
            found.push(((usize::MAX - set.len(), !unit.ring, rank), set));
        }
    }
    found.sort();
    let Some(best) = found.first().map(|f| f.0.clone()) else { return Vec::new() };
    let count = usize::MAX - best.0;
    let mut names: Vec<(Vec<Vec<i64>>, String, Vec<usize>)> = Vec::new();
    if count >= 2 {
        for (_, set) in found.iter().filter(|f| f.0 == best).take(12) {
            let Some((centre, sites, pos)) = group(d, links, set) else { continue };
            names.extend(crate::multiplic::ester_centre(d, &centre, &sites, &pos).map(|n| (rank_of(&n), n, set.clone())));
        }
        names.sort_by(|a, b| a.0.cmp(&b.0).then_with(|| crate::iupac::alpha_cmp(&a.1, &b.1)));
        names.dedup_by(|a, b| a.1 == b.1);
    } else {
        // One on each of like parts: "oxydi(ethane-2,1-diyl) diacetate" (P-15.3.0, P-51.3.1).
        let inner = |l: usize| main.iter().any(|&s| s != l && links[s].acid.contains(&links[l].o));
        let set: Vec<usize> = main.iter().copied().filter(|&l| !inner(l)).collect();
        if set.len() < 2 {
            return Vec::new();
        }
        let Some((centre, sites, pos)) = group(d, links, &set) else { return Vec::new() };
        names.extend(crate::multiplic::ester_centre(d, &centre, &sites, &pos).map(|n| (Vec::new(), n, set.clone())));
        names.extend(crate::multiplic::ester_centres_of_parts(d, &centre, &sites).into_iter().map(|n| (Vec::new(), n, set.clone())));
        // Not all of them the same way from one middle: those that are, the others being groups
        // (P-51.3.2.2): "({2-[bis(…methyl)amino]ethyl}azanediyl)bis(methylene)".
        if names.is_empty() && set.len() > 2 && !crate::smallacids::off() {
            for some in around(d, links, &set).into_iter().take(6) {
                let Some((centre, sites, _)) = group(d, links, &some) else { continue };
                names.extend(crate::multiplic::ester_centres_of_parts(d, &centre, &sites).into_iter().map(|n| (Vec::new(), n, some.clone())));
            }
        }
    }
    names.into_iter().map(|(_, head, set)| (head, set)).collect()
}

/// The sets of these groups that stand the same way around one atom of the alcohol, one on each
/// of its branches: the larger sets first, then the nearer.
fn around(d: &Doc, links: &[Link], set: &[usize]) -> Vec<Vec<usize>> {
    let gone: HashSet<usize> = set.iter().flat_map(|&l| links[l].acid.iter().copied()).collect();
    let mut found: Vec<(usize, usize, Vec<usize>)> = Vec::new();
    for c in (0..d.atoms.len()).filter(|&c| !gone.contains(&c) && d.neighbors(c).len() > 2) {
        let mut from: Vec<Option<usize>> = vec![None; d.atoms.len()];
        from[c] = Some(c);
        let mut line = vec![c];
        let mut at = 0;
        while at < line.len() {
            for y in d.neighbors(line[at]) {
                if from[y].is_none() && !gone.contains(&y) {
                    from[y] = Some(line[at]);
                    line.push(y);
                }
            }
            at += 1;
        }
        // The way to each group: its atoms, and the branch it starts with.
        let mut ways: Vec<(Vec<u8>, usize, usize)> = Vec::new();
        for &l in set {
            let mut x = links[l].x;
            let (mut els, mut first) = (Vec::new(), x);
            while x != c {
                els.push(d.atoms[x].el);
                first = x;
                let Some(y) = from[x] else { break };
                x = y;
            }
            if x == c && !els.is_empty() {
                ways.push((els, first, l));
            }
        }
        ways.sort();
        for like in ways.chunk_by(|a, b| a.0 == b.0) {
            let one_each = like.windows(2).all(|w| w[0].1 != w[1].1);
            if like.len() >= 2 && like.len() < set.len() && one_each {
                let mut s: Vec<usize> = like.iter().map(|w| w.2).collect();
                s.sort_unstable();
                if !found.iter().any(|f| f.2 == s) {
                    found.push((usize::MAX - s.len(), like[0].0.len(), s));
                }
            }
        }
    }
    found.sort();
    found.into_iter().map(|f| f.2).collect()
}

/// The name, if it reads as the same compound in every detail: the structure it gives has the
/// same name of the other form, letter by letter.
fn checked(d: &Doc, name: String, mono: &str) -> Option<String> {
    let name = crate::iupac::nest_enclosures(&name);
    let back = crate::names::name_to_structure(&name)?;
    if !crate::names::same_structure(&crate::formats::expand_labels(&back), &crate::formats::expand_labels(d)) {
        return None;
    }
    let again = crate::iupac::apart(|| without(|| crate::iupac::structure_to_name(&back)))?;
    (again == mono).then_some(name)
}

/// The acids of a polyol in alphanumerical order, each with its number, and with the locants
/// of its groups where these are needed: "ethane-1,2-diyl acetate propanoate",
/// "propane-1,2,3-triyl 1,2-diacetate 3-propanoate".
fn unlike(d: &Doc, head: &str, sites: &[usize], acids: &[String], mono: &str) -> Option<String> {
    let mut kinds: Vec<(String, usize)> = Vec::new();
    for a in acids {
        match kinds.iter_mut().find(|k| k.0 == *a) {
            Some(k) => k.1 += 1,
            None => kinds.push((a.clone(), 1)),
        }
    }
    kinds.sort_by(|a, b| crate::iupac::alpha_cmp(&a.0, &b.0));
    let word = |acid: &str, n: usize| if n == 1 { acid.to_string() } else { crate::salts::multiplied_anion(acid, n) };
    // No locants where the name fits one compound only: all groups on one atom, or on places
    // that are alike.
    let bare = format!("{head} {}", kinds.iter().map(|(a, n)| word(a, *n)).collect::<Vec<_>>().join(" "));
    if sites.iter().all(|s| *s == sites[0]) || read(&bare).is_some() {
        if let Some(n) = checked(d, bare, mono) {
            return Some(n);
        }
    }
    let locants = valence_locants(head);
    if locants.len() != sites.len() || locants.len() > 5 {
        return None;
    }
    // (The lowest locants to the acid cited first.)
    let mut ways: Vec<Vec<Vec<usize>>> = vec![Vec::new()];
    for (_, n) in &kinds {
        let mut next = Vec::new();
        for w in &ways {
            let left: Vec<usize> = (0..locants.len()).filter(|i| !w.iter().flatten().any(|x| x == i)).collect();
            for c in choose(&left, *n) {
                next.push([w.clone(), vec![c]].concat());
            }
        }
        ways = next;
    }
    // (Marks around an acid's name that is not a plain word, which the locant would run into.)
    let marked = |acid: &str, n: usize| {
        let w = word(acid, n);
        if n == 1 && !plain_acid(acid) { format!("({w})") } else { w }
    };
    ways.iter().find_map(|w| {
        let words: Vec<String> = kinds.iter().zip(w).map(|((a, n), at)| format!("{}-{}", at.iter().map(|&i| locants[i].clone()).collect::<Vec<_>>().join(","), marked(a, *n))).collect();
        checked(d, format!("{head} {}", words.join(" ")), mono)
    })
}

/// The ways to take `n` of the items, in order.
pub(crate) fn choose(items: &[usize], n: usize) -> Vec<Vec<usize>> {
    if n == 0 {
        return vec![Vec::new()];
    }
    let mut out = Vec::new();
    for (i, &x) in items.iter().enumerate() {
        for rest in choose(&items[i + 1..], n - 1) {
            out.push([vec![x], rest].concat());
        }
    }
    out
}

/// Whether an acid's name is one plain word of an acid without groups: "hexadecanoate", but not
/// "chloroacetate" or "prop-2-enoate".
fn plain_acid(acid: &str) -> bool {
    acid.chars().all(|c| c.is_ascii_lowercase()) && crate::salts::multiplied_anion(acid, 2).starts_with("di")
}

/// The words of a name, taken apart at the spaces outside enclosing marks.
fn words(name: &str) -> Vec<&str> {
    let mut out = Vec::new();
    let (mut level, mut from) = (0i32, 0);
    for (i, c) in name.char_indices() {
        match c {
            '(' | '[' | '{' => level += 1,
            ')' | ']' | '}' => level -= 1,
            ' ' if level == 0 => {
                out.push(&name[from..i]);
                from = i + 1;
            }
            _ => {}
        }
    }
    out.push(&name[from..]);
    out
}

/// The parent of a polyvalent group with the locants of its free valences: "2-hydroxypropane-
/// 1,3-diyl" → ("2-hydroxypropane", ["1", "3"]). No locants where one atom has them all.
fn parent_of(group: &str) -> Option<(String, Vec<String>, usize)> {
    match group {
        "methylene" => return Some(("methane".into(), Vec::new(), 2)),
        "methanetriyl" => return Some(("methane".into(), Vec::new(), 3)),
        _ => {}
    }
    let locants = valence_locants(group);
    let (head, end) = group.rsplit_once('-')?;
    let k = match end {
        "diyl" | "phenylene" => 2,
        "triyl" => 3,
        "tetrayl" => 4,
        "pentayl" => 5,
        "hexayl" => 6,
        "heptayl" => 7,
        "octayl" => 8,
        _ => return None,
    };
    let rest = head.strip_suffix(&locants.join(","))?;
    let parent = if end == "phenylene" { format!("{}benzene", rest.strip_suffix('-').unwrap_or(rest)) } else { rest.strip_suffix('-')?.to_string() };
    (locants.len() == k).then_some((parent, locants, k))
}

/// The reverse of `on_like_parts`: "oxydi(ethane-2,1-diyl) acetate propanoate". Every way to
/// share out the acids must give the same compound.
fn on_joined(group: &str, acids: &[&str]) -> Option<String> {
    let ate = |w: &str| w.trim_end_matches([')', ']', '}']).ends_with("ate");
    if crate::smallacids::off() || !(2..=4).contains(&acids.len()) || !acids.iter().all(|w| ate(w)) {
        return None;
    }
    let head = crate::iupac::diyl_spelling(group);
    let bare = |w: &str| crate::phosphorus::bare(w).to_string();
    let mut readings: Vec<Vec<(usize, String)>> = vec![Vec::new()];
    for w in acids {
        let mut forms = vec![(1usize, bare(w))];
        forms.extend(crate::salts::counted_anion(w).filter(|c| !crate::iupac::two_meanings(w, c.1)).map(|c| (c.0 as usize, c.1.to_string())));
        readings = readings.iter().flat_map(|r| forms.iter().map(|f| [r.clone(), vec![f.clone()]].concat())).collect();
    }
    let total = |r: &[(usize, String)]| r.iter().map(|x| x.0).sum::<usize>();
    let list = readings.into_iter().find(|r| (2..=6).contains(&total(r)) && crate::multiplic::is_joined(&head, total(r)))?;
    let k = total(&list);
    let hosts: Vec<(Doc, usize)> = list.iter().map(|(_, a)| crate::iupac::acid_and_site(a, &|| true)).collect::<Option<_>>()?;
    // The group with a marker on each free valence, whose place the oxygen atom takes.
    let marked = crate::iupac::on_group(&head, k as u32, &crate::formats::parse_smiles("[PoH2]").ok()?, 0)?;
    let base = crate::formats::parse_smiles(&marked).ok()?;
    let ends: Vec<usize> = (0..base.atoms.len()).filter(|&a| base.atoms[a].el == 84).collect();
    if ends.len() != k {
        return None;
    }
    let build = |w: &[Vec<usize>]| -> Option<String> {
        let mut d = base.clone();
        for ((acid, site), at) in hosts.iter().zip(w) {
            for &i in at {
                let (p, first) = (ends[i], d.atoms.len());
                d.merge(acid, d.atoms[p].pos - acid.atoms[*site].pos);
                for b in d.bonds.iter_mut() {
                    if b.a == p {
                        b.a = first + site;
                    }
                    if b.b == p {
                        b.b = first + site;
                    }
                }
            }
        }
        d.remove_atoms(&ends.iter().copied().collect());
        Some(crate::formats::write_smiles_stereo(&d))
    };
    let mut ways: Vec<Vec<Vec<usize>>> = vec![Vec::new()];
    for (n, _) in &list {
        ways = ways
            .iter()
            .flat_map(|w| {
                let left: Vec<usize> = (0..k).filter(|i| !w.iter().flatten().any(|x| x == i)).collect();
                choose(&left, *n).into_iter().map(|c| [w.clone(), vec![c]].concat()).collect::<Vec<_>>()
            })
            .collect();
    }
    let first = build(ways.first()?)?;
    let one = crate::formats::parse_smiles(&first).ok()?;
    let alike = |w: &Vec<Vec<usize>>| build(w).and_then(|s| crate::formats::parse_smiles(&s).ok()).is_some_and(|e| crate::names::same_structure(&e, &one));
    ways.iter().skip(1).take(30).all(alike).then_some(first)
}

/// The reverse of the names with unlike acids: "ethane-1,2-diyl acetate propanoate",
/// "propane-1,2,3-triyl 1,2-diacetate 3-propanoate". The compound is read from the name that
/// has all its ester groups as prefixes. Without locants the name must fit one compound only.
pub(crate) fn read(name: &str) -> Option<String> {
    let all = words(name);
    let (group, acids) = all.split_first()?;
    if let Some(s) = on_joined(group, acids) {
        return Some(s);
    }
    let ate = |w: &str| w.trim_end_matches([')', ']', '}']).ends_with("ate");
    // (One acid with its number too: "hexane-1,2,3,4,5,6-hexayl hexaacetate".)
    if !(1..=4).contains(&acids.len()) || !acids.iter().all(|w| ate(w)) || !["yl", "ylene"].iter().any(|e| group.ends_with(e)) {
        return None;
    }
    let (front, plain) = crate::iupac::split_descriptors(group);
    let (parent, locants, k) = parent_of(plain)?;
    let open = |w: &str| -> String {
        let inner = [('(', ')'), ('[', ']'), ('{', '}')].iter().find_map(|&(a, b)| w.strip_prefix(a).and_then(|r| r.strip_suffix(b)));
        // (One pair of marks around the whole word, not "(9Z)-…" or "(…)(…)".)
        match inner {
            Some(i) if words(&format!("{i} x")).len() == 2 && i.chars().try_fold(0i32, |n, c| { let n = n + i32::from(matches!(c, '(' | '[' | '{')) - i32::from(matches!(c, ')' | ']' | '}')); (n >= 0).then_some(n) }) == Some(0) => i.to_string(),
            _ => w.to_string(),
        }
    };
    // The acyloxy prefix of an acid named by its anion.
    let acyloxy = |acid: &str| -> Option<String> {
        // ("hexane-1,2,3,4,5,6-hexayl hexanitrate", "ethane-1,2-diyl acetate nitrate".)
        if let Some(w) = [("nitrate", "(nitrooxy)"), ("nitrite", "(nitrosooxy)")].iter().find(|w| w.0 == acid) {
            return Some(w.1.to_string());
        }
        let simple = plain_acid(acid) && !["sulfonate", "sulfinate", "carboxylate"].iter().any(|e| acid.ends_with(e));
        let acid = format!("{}ic acid", acid.strip_suffix("ate")?);
        let acyl = match acid.strip_suffix("carbamic acid") {
            Some(b) => format!("{b}carbamoyl"),
            None => crate::iupac::acyl_word(&acid)?,
        };
        Some(if simple { format!("({acyl}oxy)") } else { format!("(({acyl})oxy)") })
    };
    // With a locant before each acid: every free valence is given to one of them.
    let given: Option<Vec<(Vec<String>, String)>> = acids
        .iter()
        .map(|w| {
            let (l, rest) = w.split_once('-')?;
            let l: Vec<String> = l.split(',').map(|x| x.to_string()).collect();
            let word = match l.len() {
                1 => open(rest),
                n => crate::salts::counted_anion(rest).filter(|c| c.0 as usize == n && !crate::iupac::two_meanings(rest, c.1))?.1.to_string(),
            };
            Some((l, word))
        })
        .collect();
    let sorted = |v: Vec<String>| {
        let mut v = v;
        v.sort();
        v
    };
    let located = given.filter(|g| !locants.is_empty() && sorted(g.iter().flat_map(|x| x.0.clone()).collect()) == sorted(locants.clone()));
    let build = |list: &[(Vec<String>, String)]| -> Option<String> {
        let mut text = String::new();
        for (l, acid) in list {
            let mult = if l.len() == 1 { "" } else { crate::rules::MULT_COMPLEX.get(l.len()).copied()? };
            let prefix = acyloxy(acid)?;
            let at = if locants.is_empty() { String::new() } else { format!("{}{}-", if text.is_empty() { "" } else { "-" }, l.join(",")) };
            text.push_str(&format!("{at}{mult}{prefix}"));
        }
        let gap = if parent.starts_with(|c: char| c.is_ascii_digit()) { "-" } else { "" };
        crate::iupac::name_to_smiles(&crate::iupac::nest_enclosures(&format!("{front}{text}{gap}{parent}")))
    };
    if let Some(list) = located {
        return build(&list);
    }
    // Without locants: each acid once or with its number, together as many as there are places.
    let mut readings: Vec<Vec<(usize, String)>> = vec![Vec::new()];
    for w in acids {
        let mut forms = vec![(1usize, open(w))];
        forms.extend(crate::salts::counted_anion(w).filter(|c| !crate::iupac::two_meanings(w, c.1)).map(|c| (c.0 as usize, c.1.to_string())));
        readings = readings.iter().flat_map(|r| forms.iter().map(|f| [r.clone(), vec![f.clone()]].concat())).collect();
    }
    let list = readings.into_iter().find(|r| r.iter().map(|x| x.0).sum::<usize>() == k)?;
    let places: Vec<String> = if locants.is_empty() { vec![String::new(); k] } else { locants.clone() };
    let mut ways: Vec<Vec<Vec<usize>>> = vec![Vec::new()];
    for (n, _) in &list {
        ways = ways
            .iter()
            .flat_map(|w| {
                let left: Vec<usize> = (0..places.len()).filter(|i| !w.iter().flatten().any(|x| x == i)).collect();
                choose(&left, *n).into_iter().map(|c| [w.clone(), vec![c]].concat()).collect::<Vec<_>>()
            })
            .collect();
    }
    let one_atom = places.iter().all(|p| *p == places[0]);
    let mut first: Option<(String, Option<String>)> = None;
    for w in ways.iter().take(if one_atom { 1 } else { 24 }) {
        let smiles = build(&list.iter().zip(w).map(|((_, a), at)| (at.iter().map(|&i| places[i].clone()).collect(), a.clone())).collect::<Vec<_>>())?;
        let named = |s: &str| crate::iupac::apart(|| without(|| crate::iupac::structure_to_name(&crate::formats::parse_smiles(s).ok()?)));
        match &mut first {
            None => first = Some((smiles, None)),
            Some((s, n)) => {
                if n.is_none() {
                    *n = Some(named(s)?);
                }
                if *n != named(&smiles) {
                    return None;
                }
            }
        }
    }
    first.map(|f| f.0)
}
