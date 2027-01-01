//! Two or more groups of one noncarbon acid on one carbon group. As esters of a diol or polyol
//! (P-65.6.3.3.3, P-67.1.3.2): "ethane-1,2-diyl bis(dihydrogen phosphate)", "tetraethyl
//! propane-1,3-diyl bis(phosphate)", "O,O,O′,O′-tetraethyl S,S′-methylene bis(phosphorodithioate)",
//! "ethane-1,2-diyl bis(hydrogen sulfate)". And with the acids' own atoms on it (P-67.1.1.2,
//! P-67.1.3.2): "tetraethyl methylenebis(phosphonate)", "tetramethyl (1,4-phenylene)bis(boronate)",
//! "O,O′-dimethyl S,S′-diethyl P,P′-(ethane-1,2-diyl)bis(phosphonothioate)".
//!
//! The words of the acid are those of the compound with a bromomethyl group in the place of the
//! carbon group; its name and its reader serve both ways.

use crate::doc::{Doc, Selection, Stereo};
use crate::formats;
use crate::iupac::{alpha_cmp, ester_words, name_part, sides_of};
use crate::phosphorus::{bare, groups, split_words};
use crate::polyol::Link;
use crate::thiocarbonic::{checked, order};

#[path = "dibasic.rs"]
mod dibasic;

/// The group that stands for the carbon group, and its word.
const STAND_IN: &str = "bromomethyl";

/// Multiplying prefixes of a compound expression.
const TIMES: [&str; 13] = ["", "", "bis", "tris", "tetrakis", "pentakis", "hexakis", "heptakis", "octakis", "nonakis", "decakis", "undecakis", "dodecakis"];

fn chalcogen(d: &Doc, i: usize) -> bool {
    matches!(d.atoms[i].el, 8 | 16 | 34 | 52)
}

/// Whether the atom is the centre of a noncarbon acid.
pub(crate) fn acid_centre(d: &Doc, p: usize) -> bool {
    let nb = d.neighbors(p);
    d.atoms[p].charge == 0
        && match d.atoms[p].el {
            5 | 15 | 33 | 51 => true,
            14 => nb.len() == 4 && nb.iter().all(|&o| chalcogen(d, o)),
            // (The sulfonic and sulfinic acids are those of carbon groups.)
            16 | 34 | 52 => nb.iter().any(|&o| order(d, p, o) == 2 && matches!(d.atoms[o].el, 7 | 8 | 16 | 34 | 52)) && nb.iter().all(|&o| d.atoms[o].el != 6),
            _ => false,
        }
}

/// Whether the atom is the centre of such an acid with a hydroxy group or its like left.
pub(crate) fn acid_with_hydroxy(d: &Doc, p: usize) -> bool {
    matches!(d.atoms[p].el, 5 | 15 | 33 | 51) && acid_centre(d, p) && d.neighbors(p).iter().any(|&o| chalcogen(d, o) && d.atoms[o].charge == 0 && d.neighbors(o).len() == 1 && order(d, p, o) == 1)
}

/// The bonds from an acid to a carbon group: the acid's atom, the group's atom, and what stands
/// on the acid's side. The acid's atom is its oxygen atom or the like, or its centre.
fn links(d: &Doc) -> Vec<Link> {
    let carbon = |x: usize| d.atoms[x].el == 6 && d.atoms[x].charge == 0;
    // (Or a silicon atom with groups of its own: "tetraethyl dimethylsilanediyl bis(phosphate)".)
    let silyl = |x: usize| {
        matches!(d.atoms[x].el, 14 | 32 | 50 | 82)
            && d.atoms[x].charge == 0
            && !crate::iupac::atom_in_ring(d, x)
            && d.neighbors(x).into_iter().any(carbon)
            && d.neighbors(x).into_iter().all(|y| order(d, x, y) == 1 && (carbon(y) || chalcogen(d, y)))
    };
    let mut out = Vec::new();
    let mut put = |o: usize, x: usize| {
        if let Some((acid, _)) = sides_of(d, o, x) {
            out.push(Link { o, x, acid });
        }
    };
    for o in 0..d.atoms.len() {
        let nb = d.neighbors(o);
        if matches!(d.atoms[o].el, 5 | 15 | 33 | 51) && acid_centre(d, o) {
            // (A ring joined by its nitrogen atom is a group on the acid: "tetramethyl
            // (piperazine-1,4-diyl)bis(phosphonate)".)
            let ring = |x: usize| d.atoms[x].el == 7 && d.atoms[x].charge == 0 && crate::iupac::atom_in_ring(d, x);
            nb.iter().filter(|&&x| (carbon(x) || ring(x)) && order(d, o, x) == 1).for_each(|&x| put(o, x));
        }
        // The nitrogen atom of an amide: "N,N′-(ethane-1,2-diyl)bis(phosphoramidate)".
        if d.atoms[o].el == 7 && d.atoms[o].charge == 0 && !crate::iupac::atom_in_ring(d, o) && nb.iter().all(|&x| order(d, o, x) == 1) {
            let acids = nb.iter().filter(|&&p| matches!(d.atoms[p].el, 5 | 15 | 33 | 51) && acid_centre(d, p)).count();
            let acyl = |x: usize| d.neighbors(x).iter().any(|&y| d.atoms[y].el != 6 && order(d, x, y) > 1) && !crate::iupac::atom_in_ring(d, x);
            if acids == 1 {
                nb.iter().filter(|&&x| carbon(x) && !acyl(x)).for_each(|&x| put(o, x));
            }
        }
        if !chalcogen(d, o) || d.atoms[o].charge != 0 {
            continue;
        }
        let [p, q] = nb[..] else { continue };
        for (p, x) in [(p, q), (q, p)] {
            // (An acyl group there makes an anhydride.)
            let acyl = |x: usize| d.neighbors(x).iter().any(|&y| d.atoms[y].el != 6 && order(d, x, y) > 1) && !crate::iupac::atom_in_ring(d, x);
            if acid_centre(d, p) && (carbon(x) || silyl(x)) && order(d, o, p) == 1 && order(d, o, x) == 1 && !acyl(x) {
                put(o, x);
            }
        }
    }
    out
}

/// The atoms of the acid the centre `p` belongs to: its row of centres, joined by one atom or
/// by two of oxygen or sulfur.
fn row(d: &Doc, p: usize) -> Vec<usize> {
    let mut row = vec![p];
    let mut at = 0;
    while at < row.len() {
        for a in d.neighbors(row[at]) {
            let mut next = vec![a];
            if matches!(d.atoms[a].el, 7 | 8 | 16 | 34 | 52) {
                next.extend(d.neighbors(a));
                for b in d.neighbors(a) {
                    if d.atoms[b].el == d.atoms[a].el && matches!(d.atoms[a].el, 8 | 16) {
                        next.extend(d.neighbors(b));
                    }
                }
            }
            for c in next {
                if acid_centre(d, c) && !row.contains(&c) {
                    row.push(c);
                }
            }
        }
        at += 1;
    }
    row
}

/// The words of one acid: its ester groups with the letters before them, the letter of the atom
/// that is on the carbon group, its hydrogen atoms, and the acid itself, "phosphate", "phosphonic
/// dichloride", "methylphosphinate".
#[derive(Clone, PartialEq, Debug)]
struct Words {
    groups: Vec<(String, String)>,
    on: String,
    hydrogens: String,
    acid: String,
}

/// A word with its letters: "O,O-diethyl" → (["O", "O"], "diethyl").
fn lettered(word: &str) -> (Vec<String>, &str) {
    let letter = |l: &str| ["o", "s", "se", "te", "p", "as", "sb", "b"].contains(&l.trim_end_matches(['′', '″', '‴']).to_lowercase().as_str());
    match word.split_once('-') {
        Some((l, rest)) if l.split(',').all(letter) => (l.split(',').map(str::to_string).collect(), rest),
        _ => (Vec::new(), word),
    }
}

/// As `lettered`, for the group in front of an acid that may be joined by its nitrogen atom:
/// "N,N′-(ethane-1,2-diyl)" → (["N", "N′"], "(ethane-1,2-diyl)").
fn lettered_on_centre(word: &str) -> (Vec<String>, &str) {
    match word.split_once('-') {
        Some((l, rest)) if l.split(',').all(|x| matches!(x.trim_end_matches(['′', '″', '‴']), "n" | "N")) => (l.split(',').map(str::to_string).collect(), rest),
        _ => lettered(word),
    }
}

fn is_hydrogen(word: &str) -> bool {
    hydrogens_in(word).is_some()
}

/// The number a hydrogen word says: "dihydrogen" is 2.
fn hydrogens_in(word: &str) -> Option<usize> {
    let n = lettered(word).1.strip_suffix("hydrogen")?;
    if n.is_empty() { Some(1) } else { crate::rules::MULT.iter().skip(2).position(|m| *m == n).map(|i| i + 2) }
}

/// Whether the words are those of an acid, an ester's or an ion's among them, or of its halide,
/// amide or hydrazide.
fn acid_class(words: &str) -> bool {
    ["ate", "ite", "ate)", "ite)", "acid"].iter().any(|e| words.ends_with(e))
        || words.rsplit_once(' ').is_some_and(|(a, c)| (a.ends_with("ic") || a.ends_with("ous")) && ["ide", "azide"].iter().any(|e| c.ends_with(e)))
}

/// An acid's words as those of its ion: "phosphonic acid" → ("phosphon", "ate").
fn ion_word(acid: &str) -> Option<(&str, &'static str)> {
    let a = acid.strip_suffix(" acid").or_else(|| acid.strip_suffix("-acid").and_then(|a| a.rsplit_once(' ')).map(|x| x.0))?;
    a.strip_suffix("ic").map(|s| (s, "ate")).or_else(|| a.strip_suffix("ous").map(|s| (s, "ite")))
}

/// The words of the acid on one side of a link, with the stand-in for the carbon group.
fn acid_words(d: &Doc, link: &Link) -> Option<Words> {
    let mut g = d.extract(&Selection { atoms: link.acid.iter().copied().collect(), ..Default::default() });
    let o = link.acid.iter().position(|&i| i == link.o)?;
    let at = d.atoms[link.x].pos;
    let c = g.add_atom(at, 6);
    g.add_bond(o, c, 1, Stereo::None)?;
    let x = g.add_atom(at + (at - d.atoms[link.o].pos), 35);
    g.add_bond(c, x, 1, Stereo::None)?;
    let name = name_part(d, &g, &link.acid)?;
    // How many groups the acid has on its own oxygen atoms.
    let mut n = 0;
    for &a in link.acid.iter().filter(|&&a| chalcogen(d, a) && a != link.o) {
        let nb = d.neighbors(a);
        n += usize::from(nb.len() == 2 && nb.iter().any(|&p| acid_centre(d, p)) && nb.iter().any(|&r| !acid_centre(d, r)));
    }
    if d.atoms[link.o].el == 7 {
        return words_by_nitrogen(&name, n);
    }
    words_of(&name, n, !chalcogen(d, link.o))
}

/// The words of an acid joined by the nitrogen atom of its one amide group:
/// "N-(bromomethyl)-N-methylphosphoramidate" → "N-methylphosphoramidate".
fn words_by_nitrogen(name: &str, n: usize) -> Option<Words> {
    let mark = format!("({STAND_IN})");
    let (front, rest) = name.split_once(&format!("N-{mark}"))?;
    let rest = rest.strip_prefix('-').unwrap_or(rest);
    if !front.is_empty() && !front.ends_with(' ') || rest.contains('′') || rest.contains("diamid") || rest.contains("triamid") {
        return None;
    }
    let mut out = words_of(&format!("{front}{mark}{rest}"), n, true)?;
    out.on = "N".to_string();
    Some(out)
}

fn words_of(name: &str, n: usize, on_centre: bool) -> Option<Words> {
    let all = split_words(name);
    let mut out = Words { groups: Vec::new(), on: String::new(), hydrogens: String::new(), acid: String::new() };
    // The word with the stand-in. On the centre it is the acid's own, with all that follows.
    let mark = format!("({STAND_IN})");
    let at = all.iter().position(|w| if on_centre { w.contains(&mark) } else { bare(lettered(w).1) == STAND_IN })?;
    let acid = if on_centre { at } else { all.len() - 1 };
    let mut groups: Vec<(Vec<String>, String)> = Vec::new();
    for (i, w) in all[..acid].iter().enumerate() {
        let (l, g) = lettered(w);
        if i == at {
            out.on = l.into_iter().next().unwrap_or_default();
        } else if is_hydrogen(w) {
            out.hydrogens = format!("{}{w} ", out.hydrogens);
        } else {
            groups.push((l, g.to_string()));
        }
    }
    // One group to a word, or several alike.
    let single = groups.len() == n;
    for (l, g) in groups {
        let k = if single { 1 } else if l.is_empty() { (2..=n).find(|&k| one_of(&g, k).is_some())? } else { l.len() };
        let one = if k == 1 { bare(&g).to_string() } else { one_of(&g, k)? };
        out.groups.extend((0..k).map(|i| (l.get(i).cloned().unwrap_or_default(), one.clone())));
    }
    // (Numbered letters, "O¹", are of acids in a row.)
    if out.groups.len() != n || out.groups.iter().map(|g| &g.0).chain([&out.on]).any(|l| l.chars().any(|c| !c.is_ascii_alphabetic())) {
        return None;
    }
    let word = all[acid..].join(" ");
    out.acid = if on_centre {
        let w = word.replacen(&format!("P-{mark}-"), "", 1).replacen(&format!("P-{mark}"), "", 1).replacen(&mark, "", 1);
        // "(methyl)phosphinate": without the marks one group needs.
        match closing(&w) {
            Some(i) => format!("{}{}", crate::thiocarbonic::marked(bare(&w[..=i])), &w[i + 1..]),
            None => w,
        }
    } else {
        word
    };
    out.groups.sort_by(|a, b| alpha_cmp(&a.1, &b.1).then_with(|| a.0.cmp(&b.0)));
    Some(out)
}

/// The group of which a word says `k`: "ethyl" for "diethyl" and 2.
fn one_of(word: &str, k: usize) -> Option<String> {
    if let Some(r) = word.strip_prefix(*TIMES.get(k)?).filter(|r| bare(r) != *r) {
        return Some(bare(r).to_string());
    }
    let r = word.strip_prefix(*crate::rules::MULT.get(k)?)?;
    let one = bare(r.strip_prefix('-').unwrap_or(r)).to_string();
    (ester_words(vec![one.clone(); k]) == [word]).then_some(one)
}

/// Where the mark that a text begins with is closed.
fn closing(t: &str) -> Option<usize> {
    if !t.starts_with(['(', '[', '{']) {
        return None;
    }
    let mut depth = 0i32;
    t.char_indices().find_map(|(i, c)| {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            _ => {}
        }
        (depth == 0).then_some(i)
    })
}

/// Where the acid's own word starts, after a group on its centre: "phosphinate" in
/// "methylphosphinate".
fn own_word(acid: &str) -> Option<usize> {
    ["phosph", "ars", "stib", "bor", "sulf", "selen", "tellur", "silic"].iter().filter_map(|w| acid.rfind(w)).max()
}

/// Primes for the k-th of the acids.
fn primed(letter: &str, k: usize) -> String {
    match k {
        3 => format!("{letter}‴"),
        _ => format!("{letter}{}{}", "″".repeat(k / 2), if k % 2 == 1 { "′" } else { "" }),
    }
}

/// The letter with its primes taken off, and which acid they say.
fn unprimed(letter: &str) -> (&str, usize) {
    let l = letter.trim_end_matches(['′', '″', '‴']);
    (l, letter[l.len()..].chars().map(|c| match c { '′' => 1, '″' => 2, _ => 3 }).sum())
}

/// The name of a compound with several groups of one acid on one carbon group.
pub(crate) fn name(d: &Doc) -> Option<String> {
    noncarbon_name(d).or_else(|| dibasic::name(d))
}

fn noncarbon_name(d: &Doc) -> Option<String> {
    if d.atoms.len() > 400 || crate::smallacids::off() || crate::iupac::names_a_unit() || d.atoms.iter().any(|a| a.isotope != 0 || a.radical != 0) || d.fragments().len() != 1 {
        return None;
    }
    if (0..d.atoms.len()).filter(|&p| acid_centre(d, p)).count() < 2 || crate::iupac::own_centre().is_some() {
        return None;
    }
    // The ion as the acid it is of: its name says how many hydrogen atoms that has left.
    let mut n = d.clone();
    let mut charges = 0;
    for o in (0..d.atoms.len()).filter(|&o| chalcogen(d, o) && d.atoms[o].charge == -1) {
        if d.neighbors(o).iter().any(|&p| acid_centre(d, p)) {
            n.atoms[o].charge = 0;
            n.atoms[o].hydrogens = None;
            charges += 1;
        }
    }
    let n = &n;
    // The links that have one acid on their one side.
    let mut all: Vec<(Link, usize)> = Vec::new();
    for l in links(n) {
        let p = match n.atoms[l.o].el {
            7 => n.neighbors(l.o).into_iter().find(|&p| acid_centre(n, p))?,
            _ if chalcogen(n, l.o) => n.neighbors(l.o).into_iter().find(|&p| p != l.x)?,
            _ => l.o,
        };
        let row = row(n, p);
        if l.acid.iter().all(|&i| !acid_centre(n, i) || row.contains(&i)) {
            all.push((l, *row.iter().min()?));
        }
    }
    let count = |r: usize| all.iter().filter(|a| a.1 == r).count();
    // (An acid with more than one such link would have the carbon group on both sides.)
    if all.len() < 2 || all.iter().any(|a| count(a.1) > 1) {
        return None;
    }
    let links: Vec<Link> = all.into_iter().map(|a| a.0).collect();
    let free: Vec<Option<Words>> = links.iter().map(|l| acid_words(n, l)).collect();
    let mut said = free.clone();
    // (The ion of an acid without ester groups: "phosphonic acid" as "phosphonate".)
    if charges > 0 {
        for (l, w) in links.iter().zip(&mut said) {
            let Some(w) = w.as_mut() else { continue };
            let Some((stem, ion)) = ion_word(&w.acid) else { continue };
            let left = l.acid.iter().filter(|&&o| chalcogen(n, o) && n.atoms[o].charge == 0 && matches!(n.neighbors(o)[..], [p] if acid_centre(n, p) && order(n, o, p) == 1)).count();
            w.acid = format!("{stem}{ion}");
            w.hydrogens = format!("{}hydrogen ", crate::rules::MULT.get(left)?);
        }
    }
    let mut kinds: Vec<(bool, &str, &str)> = links.iter().zip(&said).filter_map(|(l, w)| w.as_ref().filter(|w| acid_class(&w.acid)).map(|w| (chalcogen(n, l.o), w.on.as_str(), w.acid.as_str()))).collect();
    kinds.sort_unstable();
    kinds.dedup();
    for kind in kinds {
        let main: Vec<usize> = (0..links.len()).filter(|&l| said[l].as_ref().is_some_and(|w| (chalcogen(n, links[l].o), w.on.as_str(), w.acid.as_str()) == kind)).collect();
        if main.len() < 2 {
            continue;
        }
        for (head, set) in crate::polyol::heads(n, &links, &main) {
            let words: Vec<&Words> = set.iter().filter_map(|&l| said[l].as_ref()).collect();
            // (With the like acids that are groups here out of the way too.)
            let all: Vec<usize> = set.iter().copied().chain(main.iter().copied().filter(|l| !set.contains(l) && !links[*l].acid.contains(&links[set[0]].x))).collect();
            let apart = all.iter().enumerate().all(|(i, &a)| all.iter().skip(i + 1).all(|&b| !links[a].acid.contains(&links[b].x) && !links[b].acid.contains(&links[a].x)));
            if words.len() != set.len() || !free[set[0]].as_ref().is_some_and(|w| senior(n, &links, if apart { &all } else { &set }, w)) {
                break;
            }
            // (Those of the acids that are prefixes have charges of their own.)
            let own: usize = set.iter().flat_map(|&l| &links[l].acid).filter(|&&i| d.atoms[i].charge == -1 && n.atoms[i].charge == 0).count();
            let alike = words.iter().all(|w| *w == words[0]) || words.len() == 2 && even(n, &links, &set);
            if own == charges && alike {
                let each = charges > 0 && set.iter().all(|&l| links[l].acid.iter().any(|&i| d.atoms[i].charge == -1));
                if let Some(n) = say(&head, &words, charges, !kind.0).and_then(|n| checked(d, n.clone()).or_else(|| Some(n).filter(|n| each && same_but_for_hydrogen(d, n)))) {
                    return Some(n);
                }
            }
        }
    }
    None
}

/// Whether the name is read as this ion but for the hydrogen atoms its acids have left, which it
/// says of all of them together: "trisodium hydrogen propane-1,2-diyl bis(phosphate)".
fn same_but_for_hydrogen(d: &Doc, n: &str) -> bool {
    let acid = |d: &Doc| {
        let mut x = d.clone();
        let ends: Vec<usize> = (0..x.atoms.len()).filter(|&i| x.atoms[i].charge == -1 && chalcogen(&x, i) && x.neighbors(i).iter().any(|&p| acid_centre(&x, p))).collect();
        for &i in &ends {
            x.atoms[i].charge = 0;
            x.atoms[i].hydrogens = None;
        }
        (x, ends.len())
    };
    let Some(back) = crate::names::name_to_structure(n).map(|b| formats::expand_labels(&b)) else { return false };
    let (a, b) = (acid(d), acid(&back));
    a.1 == b.1 && crate::names::same_structure(&a.0, &b.0)
}

/// Whether two acids stand on like places of the carbon group.
fn even(d: &Doc, links: &[Link], set: &[usize]) -> bool {
    let gone: Vec<usize> = set.iter().flat_map(|&l| links[l].acid.iter().copied()).collect();
    let kept: Vec<usize> = (0..d.atoms.len()).filter(|i| !gone.contains(i)).collect();
    let g = d.extract(&Selection { atoms: kept.iter().copied().collect(), ..Default::default() });
    let kinds = crate::polyacid::kinds_of_atoms(&g);
    let at = |l: usize| kept.iter().position(|&i| i == links[l].x).map(|i| kinds[i]);
    set.windows(2).all(|w| at(w[0]).is_some() && at(w[0]) == at(w[1]))
}

/// The words of the name: the groups of the acids together, then the carbon group and the acid
/// with its number.
fn say(head: &str, words: &[&Words], charges: usize, on_centre: bool) -> Option<String> {
    let k = words.len();
    let alike = words.iter().all(|w| *w == words[0]);
    let first = words[0];
    let mut all: Vec<(String, String, usize)> = words.iter().enumerate().flat_map(|(i, w)| w.groups.iter().map(move |g| (g.1.clone(), g.0.clone(), i))).collect();
    let kinds = { let mut v: Vec<&String> = all.iter().map(|g| &g.0).collect(); v.sort_unstable(); v.dedup(); v.len() };
    // One group unlike all others: "trimethyl 3-methylbutyl methylenebis(phosphonate)".
    let odd = kinds == 2 && all.len() > 2 && all.iter().any(|g| all.iter().filter(|h| h.0 == g.0).count() == 1);
    // Letters where the acid needs them, or to tell which groups are on one acid.
    let by_nitrogen = on_centre && first.on == "N";
    let mut letters = !first.on.is_empty() && !by_nitrogen || all.iter().any(|g| !g.1.is_empty());
    if !letters && kinds > 1 && !(odd && !alike) {
        letters = true;
        all.iter_mut().for_each(|g| g.1 = "O".to_string());
    }
    if !alike && (words.iter().any(|w| !w.hydrogens.is_empty()) || charges > 0) {
        return None;
    }
    // (The acid of the group cited first is the one without primes.)
    all.sort_by(|a, b| alpha_cmp(&a.0, &b.0).then_with(|| a.2.cmp(&b.2)).then_with(|| a.1.cmp(&b.1)));
    let turned = all.first().map_or(0, |g| g.2);
    let place = |i: usize| if alike { i } else { (i + k - turned) % k };
    let mut front: Vec<String> = Vec::new();
    let mut i = 0;
    while i < all.len() {
        let n = all[i..].iter().take_while(|g| g.0 == all[i].0).count();
        let word = ester_words(vec![all[i].0.clone(); n]).join("");
        let mut at: Vec<(String, usize)> = all[i..i + n].iter().map(|g| (g.1.clone(), place(g.2))).collect();
        at.sort();
        // ("O,O′,S,S′": each letter with its primes, P-14.3.5.)
        let marks: Vec<String> = at.iter().map(|(l, p)| primed(l, *p)).collect();
        front.push(if letters { crate::thiocarbonic::after_letter(&marks.join(","), &word) } else { word });
        i += n;
    }
    // What the acids have left of their hydrogen atoms: with each acid, or all together.
    let each: usize = split_words(&first.hydrogens).iter().filter_map(|w| hydrogens_in(w)).sum();
    let left = (each * k).checked_sub(charges)?;
    let inside = if charges == 0 {
        first.hydrogens.clone()
    } else if left % k == 0 && !on_centre && left > 0 {
        format!("{}hydrogen ", crate::rules::MULT.get(left / k)?)
    } else {
        String::new()
    };
    if inside.is_empty() && left > 0 {
        front.push(format!("{}hydrogen", crate::rules::MULT.get(left)?));
    }
    let acid = format!("{}({inside}{})", TIMES.get(k)?, first.acid);
    let marked = head.contains(|c: char| !c.is_ascii_lowercase()) || head.len() > 9 && head.ends_with("methylene") || crate::multiplic::acyl_with_groups(head);
    // (With "P" too where the group could be on another atom of the acid.)
    let elsewhere = first.acid.ends_with("-acid") || ["amid", "hydraz", "imid"].iter().any(|w| first.acid.contains(w));
    let on = if by_nitrogen { "N" } else if on_centre { if letters || elsewhere { first_letter(&first.acid) } else { "" } } else if first.on.is_empty() && letters { "O" } else { first.on.as_str() };
    let marks: Vec<String> = (0..k).filter(|_| !on.is_empty()).map(|i| primed(on, i)).collect();
    let marks = if marks.is_empty() { String::new() } else { format!("{}-", marks.join(",")) };
    let group = if marked && (on_centre || !marks.is_empty()) { format!("({head})") } else { head.to_string() };
    front.push(if on_centre { format!("{marks}{group}{acid}") } else { format!("{marks}{group} {acid}") });
    Some(front.join(" "))
}

/// The letter of an acid's centre: "P" for "phosphonothioate".
fn first_letter(acid: &str) -> &'static str {
    [("phosph", "P"), ("ars", "As"), ("stib", "Sb"), ("bor", "B")].iter().find(|w| acid.contains(w.0)).map_or("", |w| w.1)
}

/// Whether nothing in the carbon group is senior to the acid: with one acid on it, and methyl
/// groups in place of the others' centres, the compound is named as this one's.
fn senior(d: &Doc, links: &[Link], set: &[usize], words: &Words) -> bool {
    let named = || -> Option<bool> {
        let (_, others) = set.split_first()?;
        let on_centre = !chalcogen(d, links[set[0]].o);
        let mut gone: Vec<usize> = others.iter().flat_map(|&l| links[l].acid.iter().copied().filter(move |&i| on_centre || i != links[l].o)).collect();
        gone.sort_unstable();
        let kept: Vec<usize> = (0..d.atoms.len()).filter(|i| gone.binary_search(i).is_err()).collect();
        let mut g = d.extract(&Selection { atoms: kept.iter().copied().collect(), ..Default::default() });
        for &l in others {
            let (on, at) = match on_centre {
                true => (links[l].x, links[l].o),
                false => (links[l].o, d.neighbors(links[l].o).into_iter().find(|&p| p != links[l].x)?),
            };
            let c = g.add_atom(d.atoms[at].pos, 6);
            g.add_bond(kept.iter().position(|&i| i == on)?, c, 1, Stereo::None)?;
        }
        let n = name_part(d, &g, &kept)?;
        let mut left: Vec<&str> = split_words(&n);
        let mut want: Vec<String> = Vec::new();
        let mut i = 0;
        while i < words.groups.len() {
            let n = words.groups[i..].iter().take_while(|g| g.1 == words.groups[i].1).count();
            want.push(ester_words(vec![words.groups[i].1.clone(); n]).join(""));
            i += n;
        }
        want.extend(split_words(&words.hydrogens).into_iter().map(str::to_string));
        for w in want {
            let i = left.iter().position(|x| *x == w || bare(lettered(x).1) == bare(lettered(&w).1))?;
            left.remove(i);
        }
        let rest = left.join(" ");
        let own = &words.acid[own_word(&words.acid)?..];
        Some(match on_centre {
            true => rest.ends_with(own),
            false => rest.strip_suffix(&words.acid).is_some_and(|g| bare(lettered(g.trim_end()).1).ends_with("yl") && split_words(g).len() == 1),
        })
    };
    named().unwrap_or(false)
}

/// The structure of such a name. The acid may have its groups inside its marks: "S,S′-methylene
/// bis(O,O-diethyl phosphorodithioate)".
pub(crate) fn structure(plain: &str) -> Option<Doc> {
    if crate::smallacids::off() {
        return None;
    }
    of_noncarbon_acids(plain).or_else(|| dibasic::structure(plain))
}

fn of_noncarbon_acids(plain: &str) -> Option<Doc> {
    // (Primes typed as apostrophes.)
    if plain.contains('\'') {
        return of_noncarbon_acids(&plain.replace("''", "″").replace('\'', "′"));
    }
    if !plain.ends_with([')', ']', '}']) && !plain.ends_with("ate") {
        return None;
    }
    // ("methylenediphosphonate" and "2-carbadiphosphate" are older words, P-106.3.)
    let older = ["methylenediphosphonate", "2-carbadiphosphate"].iter().find_map(|w| plain.strip_suffix(w)).map(|h| format!("{h}methylenebis(phosphonate)"));
    if let Some(n) = &older {
        return crate::names::name_to_structure(n);
    }
    if !plain.ends_with([')', ']', '}']) {
        return None;
    }
    let all = split_words(plain);
    let (last, front) = all.split_last()?;
    let begins = TIMES.iter().enumerate().skip(2).rev().find_map(|(n, w)| {
        let r = last.strip_prefix(w)?;
        (bare(r) != r).then(|| (n, bare(r)))
    });
    // The carbon group before the acid's number in one word, or as a word of its own.
    let on_centre = begins.is_none();
    let (k, inner, head) = match begins {
        Some((k, inner)) => {
            let polyvalent = |w: &str| {
                let g = bare(lettered(w).1);
                crate::multiplic::is_joined(g, k) || ["diyl", "triyl", "tetrayl", "pentayl", "hexayl", "heptayl", "octayl", "ylene", "ylidene"].iter().any(|e| g.trim_end_matches([')', ']', '}']).ends_with(e))
            };
            (k, inner, front.iter().position(|w| polyvalent(w))?)
        }
        None => {
            let (_, k, inner) = crate::phosphorus::multiplied(last)?;
            (k, inner, front.len())
        }
    };
    const ACIDS: [&str; 8] = ["phosph", "ars", "stib", "bor", "sulf", "sel", "tell", "silic"];
    let acid_word = ["ate", "ite", " acid", "-acid", "chloride", "fluoride", "bromide", "iodide", "amide", "azide", "hydrazide"].iter().any(|e| inner.ends_with(e)) && ACIDS.iter().any(|a| inner.contains(a));
    if !acid_word || !on_centre && !(inner.ends_with("ate") || inner.ends_with("ite")) || on_centre && !["phosph", "arson", "arsin", "stibon", "stibin", "boron", "borin"].iter().any(|a| inner.contains(a)) {
        return None;
    }
    let (on, group) = match on_centre {
        true => lettered_on_centre(crate::phosphorus::multiplied(last)?.0),
        false => lettered(front[head]),
    };
    let group = bare(group);
    if group.is_empty() {
        return None;
    }
    // What each acid has before its word.
    let mut each: Vec<Vec<String>> = vec![Vec::new(); k];
    let mut hydrogens = 0;
    let mut plain_groups: Vec<String> = Vec::new();
    for w in front.iter().enumerate().filter(|w| w.0 != head).map(|w| w.1) {
        if let Some(n) = hydrogens_in(w) {
            hydrogens += n;
            continue;
        }
        let (letters, rest) = lettered(w);
        let gs = many_groups(rest, letters.len())?;
        if letters.is_empty() {
            plain_groups.extend(gs);
            continue;
        }
        if letters.len() != gs.len() {
            return None;
        }
        for (l, g) in letters.iter().zip(gs) {
            let (l, i) = unprimed(l);
            each.get_mut(i)?.push(format!("{l}-({g})"));
        }
    }
    if plain_groups.len() % k != 0 {
        return None;
    }
    // (One after the other, as they are cited; alike on each where that can be.)
    let per = plain_groups.len() / k;
    let mut counts: Vec<(String, usize)> = Vec::new();
    for g in &plain_groups {
        match counts.iter_mut().find(|c| c.0 == *g) {
            Some(c) => c.1 += 1,
            None => counts.push((g.clone(), 1)),
        }
    }
    let even = counts.iter().all(|c| c.1 % k == 0) && (!on_centre || hydrogens > 0 || inner.contains("hydrogen"));
    for (i, e) in each.iter_mut().enumerate() {
        if even {
            e.extend(counts.iter().flat_map(|c| std::iter::repeat_n(c.0.clone(), c.1 / k)));
        } else {
            e.extend(plain_groups[i * per..(i + 1) * per].iter().cloned());
        }
    }
    let by_nitrogen = on_centre && on.first().is_some_and(|l| unprimed(l).0.eq_ignore_ascii_case("n"));
    let letter = on.first().filter(|_| !on_centre).map(|l| format!("{}-", unprimed(l).0)).unwrap_or_default();
    let (inner_words, acid) = match on_centre {
        // ("hydrogen phosphonate", "phosphonic acid", "methyl phosphonate")
        true => {
            let ws = split_words(inner);
            let i = ws.iter().position(|w| ACIDS.iter().any(|a| w.contains(a)))?;
            (ws[..i].join(" "), ws[i..].join(" "))
        }
        false => inner.rsplit_once(' ').map_or((String::new(), inner.to_string()), |x| (x.0.to_string(), x.1.to_string())),
    };
    let residue = |mine: &[String]| -> Option<(Doc, usize)> {
        let mut words = ester_words_of(mine);
        let acid = if on_centre {
            // "methylphosphinate" has another group beside the carbon group.
            let own = own_word(&acid)?;
            match &acid[..own] {
                "" if by_nitrogen => format!("n-({STAND_IN}){acid}"),
                g if by_nitrogen => format!("n-({STAND_IN}){}{acid}", if g.starts_with(['n', 'p', 'a', 'b']) && g[1..].starts_with(['-', ',', 's']) { "-" } else { "" }),
                "" => format!("({STAND_IN}){acid}"),
                g if g.starts_with("n-") || g.starts_with("n,") => format!("p-({STAND_IN})-{acid}"),
                g => format!("({STAND_IN})({}){}", bare(g), &acid[own..]),
            }
        } else {
            words.push(format!("{letter}({STAND_IN})"));
            acid.clone()
        };
        if !inner_words.is_empty() {
            words.extend(split_words(&inner_words).into_iter().map(str::to_string));
        }
        words.sort_by_key(|w| is_hydrogen(w));
        words.push(acid);
        without_stand_in(&formats::expand_labels(&crate::names::name_to_structure(&words.join(" "))?), on_centre, by_nitrogen)
    };
    let residues: Vec<(Doc, usize)> = if each.windows(2).all(|w| w[0] == w[1]) { vec![residue(&each[0])?; k] } else { each.iter().map(|e| residue(e)).collect::<Option<_>>()? };
    let mut d = joined(group, k, &residues)?;
    // The hydrogen atoms said for all acids together: one to each acid in turn.
    if hydrogens > 0 {
        let mut left: Vec<Vec<usize>> = Vec::new();
        for p in (0..d.atoms.len()).filter(|&p| acid_centre(&d, p)) {
            left.push(d.neighbors(p).into_iter().filter(|&o| d.atoms[o].charge == -1 && chalcogen(&d, o)).collect());
        }
        for _ in 0..hydrogens {
            let i = (0..left.len()).max_by_key(|&i| (left[i].len(), left.len() - i))?;
            let o = left[i].pop()?;
            d.atoms[o].charge = 0;
            d.atoms[o].hydrogens = None;
        }
    }
    formats::parse_smiles(&formats::write_smiles(&d)).ok()
}

/// What an acid's words put on an oxygen atom of the compound they are said of, as SMILES from
/// the acid's centre: "trihydrogen diphosphate" → "P(=O)(O)OP(=O)(O)O" (P-106.2).
pub(crate) fn on_oxygen(words: &str) -> Option<String> {
    if crate::smallacids::off() || !["ate", "ite", "ate)", "ite)"].iter().any(|e| words.ends_with(e)) {
        return None;
    }
    let d = formats::expand_labels(&crate::names::name_to_structure(&format!("{STAND_IN} {words}"))?);
    let (mut r, o) = without_stand_in(&d, false, false)?;
    let [p] = r.neighbors(o)[..] else { return None };
    if r.atoms[o].el != 8 || r.atoms[p].charge != 0 || order(&r, o, p) != 1 {
        return None;
    }
    r.remove_atoms(&[o].into_iter().collect());
    let p = p - usize::from(o < p);
    (r.fragments().len() == 1).then(|| formats::write_smiles_from(&r, p))
}

/// The words of groups with or without a letter each: "o-(ethyl)", "o-(ethyl)" → "o,o-diethyl".
fn ester_words_of(mine: &[String]) -> Vec<String> {
    let mut plain: Vec<String> = Vec::new();
    let mut kinds: Vec<(String, Vec<String>)> = Vec::new();
    for g in mine {
        let (l, rest) = lettered(g);
        match l.into_iter().next() {
            None => plain.push(g.clone()),
            Some(l) => {
                let one = bare(rest).to_string();
                match kinds.iter_mut().find(|k| k.0 == one) {
                    Some(k) => k.1.push(l),
                    None => kinds.push((one, vec![l])),
                }
            }
        }
    }
    let mut out = ester_words(plain);
    out.extend(kinds.into_iter().map(|(g, l)| crate::thiocarbonic::after_letter(&l.join(","), &ester_words(vec![g; l.len()]).join(""))));
    out
}

/// The groups of a word with their number: "tetraethyl", "bis(2-chloroethyl)", "ethyl".
fn many_groups(word: &str, letters: usize) -> Option<Vec<String>> {
    for (n, w) in TIMES.iter().enumerate().skip(2).rev() {
        if let Some(r) = word.strip_prefix(w).filter(|r| bare(r) != *r) {
            return Some(vec![bare(r).to_string(); n]);
        }
    }
    let gs = groups(word, (letters > 0).then_some(letters))?;
    if gs.windows(2).any(|w| w[0] != w[1]) {
        return None;
    }
    if gs.len() > 1 {
        let r = word.strip_prefix(*crate::rules::MULT.get(gs.len())?)?;
        return Some(vec![bare(r.strip_prefix('-').unwrap_or(r)).to_string(); gs.len()]);
    }
    Some(vec![bare(word).to_string()])
}

/// The structure without its stand-in, and the atom that was on.
fn without_stand_in(d: &Doc, on_centre: bool, by_nitrogen: bool) -> Option<(Doc, usize)> {
    let mut found = None;
    for x in (0..d.atoms.len()).filter(|&x| d.atoms[x].el == 35) {
        let [c] = d.neighbors(x)[..] else { continue };
        let nb = d.neighbors(c);
        if d.atoms[c].el != 6 || nb.len() != 2 {
            continue;
        }
        let o = nb.into_iter().find(|&o| o != x)?;
        let right = if by_nitrogen { d.atoms[o].el == 7 } else if on_centre { acid_centre(d, o) } else { chalcogen(d, o) && d.neighbors(o).iter().any(|&p| p != c && acid_centre(d, p)) };
        if right && found.replace((x, c, o)).is_some() {
            return None;
        }
    }
    let (x, c, o) = found?;
    let mut r = d.clone();
    r.remove_atoms(&[x, c].into_iter().collect());
    let site = o - usize::from(x < o) - usize::from(c < o);
    r.atoms[site].hydrogens = None;
    Some((r, site))
}

/// The carbon group with a residue at each of its free valences.
fn joined(group: &str, k: usize, residues: &[(Doc, usize)]) -> Option<Doc> {
    // The group with an astatine atom at each free valence.
    let marker = formats::parse_smiles("[At]").ok()?;
    let mut d = match crate::iupac::on_group(group, k as u32, &marker, 0).and_then(|s| formats::parse_smiles(&s).ok()) {
        Some(d) => d,
        // "cyclohexane-1,2,3,4,5,6-hexayl": by its ester of an acid of carbon.
        None => {
            let mut e = formats::expand_labels(&crate::names::name_to_structure(&format!("{group} {}(bromoacetate)", TIMES.get(k)?))?);
            let mut gone = std::collections::HashSet::new();
            let ends: Vec<usize> = (0..e.atoms.len()).filter(|&x| e.atoms[x].el == 35).collect();
            for x in ends {
                let [c] = e.neighbors(x)[..] else { return None };
                let acyl = e.neighbors(c).into_iter().find(|&y| y != x)?;
                let on = e.neighbors(acyl).into_iter().find(|&o| e.atoms[o].el == 8 && e.neighbors(o).len() == 2)?;
                gone.extend([x, c, acyl]);
                gone.extend(e.neighbors(acyl).into_iter().filter(|&o| o != on && o != c));
                e.atoms[on].el = 85;
                e.atoms[on].hydrogens = Some(0);
            }
            e.remove_atoms(&gone);
            e
        }
    };
    let marks: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].el == 85).collect();
    if marks.len() != k || residues.len() != k {
        return None;
    }
    for (&at, (r, site)) in marks.iter().zip(residues) {
        let [on] = d.neighbors(at)[..] else { return None };
        let base = d.atoms.len();
        d.merge(r, egui::vec2(0.0, 0.0));
        d.add_bond(on, base + site, 1, Stereo::None)?;
    }
    d.remove_atoms(&marks.into_iter().collect());
    formats::parse_smiles(&formats::write_smiles(&d)).ok()
}

#[cfg(test)]
mod tests {
    fn name(smi: &str) -> String {
        crate::names::structure_names(&crate::formats::parse_smiles(smi).unwrap()).0.unwrap_or_default()
    }

    fn reads(name: &str, smi: &str) {
        let back = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} is not read"));
        let want = crate::formats::expand_labels(&crate::formats::parse_smiles(smi).unwrap());
        assert!(crate::names::same_structure(&crate::formats::expand_labels(&back), &want), "{name}: {}", crate::formats::write_smiles(&back));
    }

    #[test]
    fn one_polyol_and_several_acid_groups() {
        for (smi, want) in [
            ("OP(=O)(O)OCCCCOP(=O)(O)O", "butane-1,4-diyl bis(dihydrogen phosphate)"),
            ("OCC(OP(=O)(O)O)COP(=O)(O)O", "3-hydroxypropane-1,2-diyl bis(dihydrogen phosphate)"),
            ("CCCOP(=O)(OCCC)OCCOP(=O)(OCCC)OCCC", "tetrapropyl ethane-1,2-diyl bis(phosphate)"),
            ("OS(=O)(=O)OCCCOS(=O)(=O)O", "propane-1,3-diyl bis(hydrogen sulfate)"),
            ("OP(=O)(O)OP(=O)(O)OCCCOP(=O)(O)OP(=O)(O)O", "propane-1,3-diyl bis(trihydrogen diphosphate)"),
            ("CCP(=O)(O)OCCOP(=O)(O)CC", "ethane-1,2-diyl bis(hydrogen ethylphosphonate)"),
            ("COP(=S)(OC)SCCSP(=S)(OC)OC", "O,O,O′,O′-tetramethyl S,S′-(ethane-1,2-diyl) bis(phosphorodithioate)"),
        ] {
            assert_eq!(name(smi), want, "{smi}");
            reads(want, smi);
        }
    }

    #[test]
    fn several_acids_on_one_carbon_group() {
        for (smi, want) in [
            ("CCOP(=O)(OCC)CP(=O)(OCC)OCC", "tetraethyl methylenebis(phosphonate)"),
            ("COP(=O)(OC)c1ccc(cc1)P(=O)(OC)OC", "tetramethyl (1,4-phenylene)bis(phosphonate)"),
            ("CCOP(=O)(O)CCP(=O)(O)OCC", "diethyl (ethane-1,2-diyl)bis(hydrogen phosphonate)"),
            ("CP(=O)(O)CCCP(C)(=O)O", "(propane-1,3-diyl)bis(methylphosphinic acid)"),
            ("CP(=O)(OC)CP(C)(=O)OC", "dimethyl methylenebis(methylphosphinate)"),
            ("COB(OC)CCB(OC)OC", "tetramethyl (ethane-1,2-diyl)bis(boronate)"),
            ("CCSP(=O)(OC)CP(=O)(OC)SCC", "S,S′-diethyl O,O′-dimethyl P,P′-methylenebis(phosphonothioate)"),
            ("[O-]P(=O)([O-])CP(=O)([O-])[O-]", "methylenebis(phosphonate)"),
            ("COP(=O)(OC)CP(=O)(OC)OCC", "ethyl trimethyl methylenebis(phosphonate)"),
            ("COP(=O)(OC)CP(=O)(OCC)OCC", "O,O-diethyl O′,O′-dimethyl P,P′-methylenebis(phosphonate)"),
            ("NC(P(=O)(O)O)P(=O)(O)O", "(aminomethylene)bis(phosphonic acid)"),
        ] {
            assert_eq!(name(smi), want, "{smi}");
            reads(want, smi);
        }
    }

    #[test]
    fn older_forms_with_the_groups_in_the_marks() {
        reads("S,S′-methylene bis(O,O-dimethyl phosphorodithioate)", "COP(=S)(OC)SCSP(=S)(OC)OC");
        reads("ethane-1,2-diyl bis(diethyl phosphate)", "CCOP(=O)(OCC)OCCOP(=O)(OCC)OCC");
        reads("propane-1,3-diyl tetrahydrogen bis(phosphate)", "OP(=O)(O)OCCCOP(=O)(O)O");
    }
}
