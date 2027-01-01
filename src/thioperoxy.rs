//! Acids with –S–OH, –O–SH, –S–SH and the like in place of the hydroxy group of an acid group,
//! and peroxy acids with =S or =NH, with their esters and ions (P-65.1.5.3, P-65.2.1.2,
//! P-65.3.1.3, P-65.6.3.3.7.1, P-72.2.2.2.1.1): "propane(thioperoxoic) SO-acid", "OS-ethyl
//! benzenecarbo(thioperoxoate)", "butane(OS-thioperoxoate)", "methyl propane(dithioperoxoate)",
//! "propanimidoperoxoic acid".
//!
//! The two atoms are named, and read, as one atom of tellurium: "propanetelluroic Te-acid", the
//! infix of which gives way to the one that is meant, in its place in the alphabet.

use crate::doc::{Doc, Stereo};
use crate::formats;
use crate::iupac::{atom_in_ring, inorganic_oxoacid_name, name_part, name_part_by, structure_to_name};
use crate::phosphorus::{bare, split_words};
use crate::thiocarbonic::{checked, order};

/// The infixes for two atoms of chalcogens.
const PAIRS: [(u8, u8, &str); 10] = [
    (16, 16, "dithioperoxo"),
    (34, 34, "diselenoperoxo"),
    (52, 52, "ditelluroperoxo"),
    (16, 34, "selenothioperoxo"),
    (16, 52, "tellurothioperoxo"),
    (34, 52, "selenotelluroperoxo"),
    (8, 16, "thioperoxo"),
    (8, 34, "selenoperoxo"),
    (8, 52, "telluroperoxo"),
    (8, 8, "peroxo"),
];

/// The atoms that can stand in for the two, with their infixes.
const STAND_INS: [(u8, &str); 3] = [(52, "telluro"), (34, "seleno"), (16, "thio")];

fn chalcogen(el: u8) -> bool {
    matches!(el, 8 | 16 | 34 | 52)
}

fn symbol(el: u8) -> &'static str {
    match el {
        8 => "O",
        16 => "S",
        34 => "Se",
        _ => "Te",
    }
}

fn infix(el: u8) -> Option<&'static str> {
    STAND_INS.iter().find(|s| s.0 == el).map(|s| s.1)
}

/// The letter of an atom as it is written: "s" → "S", "o′" → "O′".
fn capital(l: &str) -> String {
    let bare = l.trim_end_matches(['′', '″', '‴']);
    match [8u8, 16, 34, 52].into_iter().map(symbol).find(|s| s.eq_ignore_ascii_case(bare)) {
        Some(s) => format!("{s}{}", &l[bare.len()..]),
        None => l.to_string(),
    }
}

/// The two atoms that letters such as "SO", "OSe" stand for, in any case.
fn two_atoms(letters: &str) -> Option<(u8, u8)> {
    let all = [8u8, 16, 34, 52];
    all.iter().flat_map(|&a| all.iter().map(move |&b| (a, b))).find(|&(a, b)| letters.eq_ignore_ascii_case(&format!("{}{}", symbol(a), symbol(b))))
}

/// An acid group with two atoms of chalcogens in a row on its centre.
#[derive(Clone, Copy)]
struct Group {
    centre: usize,
    /// The atom on a double bond that the name says by an infix of its own.
    double: Option<usize>,
    x: usize,
    y: usize,
}

/// Whether an atom is the centre of an acid: carbon with one double bond to a chalcogen or
/// nitrogen atom, sulfur and phosphorus with one or two, boron with three chalcogens or a group.
fn is_centre(d: &Doc, c: usize) -> bool {
    let nb = d.neighbors(c);
    if d.atoms[c].charge != 0 || d.atoms[c].label.is_some() || atom_in_ring(d, c) {
        return false;
    }
    let double = nb.iter().filter(|&&y| order(d, c, y) == 2 && (chalcogen(d.atoms[y].el) && d.neighbors(y).len() == 1 || d.atoms[y].el == 7) && d.atoms[y].charge == 0).count();
    match d.atoms[c].el {
        6 => double == 1 && nb.iter().all(|&y| order(d, c, y) < 3) && nb.iter().filter(|&&y| order(d, c, y) == 2).count() == 1,
        16 | 34 | 52 => (1..=2).contains(&double) && nb.len() == double + 2 && nb.iter().any(|&y| d.atoms[y].el == 6),
        15 | 33 => double == 1 && nb.len() == 4,
        5 => nb.len() == 3 && nb.iter().all(|&y| chalcogen(d.atoms[y].el) || d.atoms[y].el == 6),
        _ => false,
    }
}

/// The centre of sulfuric acid: "OO-methyl hydrogen sulfuroperoxoate".
fn sulfuric(d: &Doc, c: usize) -> bool {
    let nb = d.neighbors(c);
    d.atoms[c].el == 16 && d.atoms[c].charge == 0 && d.atoms[c].label.is_none() && nb.len() == 4 && !atom_in_ring(d, c) && nb.iter().filter(|&&y| d.atoms[y].el == 8).count() >= 3 && nb.iter().all(|&y| chalcogen(d.atoms[y].el)) && nb.iter().filter(|&&y| order(d, c, y) == 2).count() == 2
}

fn groups(d: &Doc) -> Vec<Group> {
    let mut out = Vec::new();
    for b in &d.bonds {
        if b.order != 1 || !chalcogen(d.atoms[b.a].el) || !chalcogen(d.atoms[b.b].el) {
            continue;
        }
        for (x, y) in [(b.a, b.b), (b.b, b.a)] {
            let (nx, ny) = (d.neighbors(x), d.neighbors(y));
            let [c] = nx.iter().copied().filter(|&c| c != y).collect::<Vec<_>>()[..] else { continue };
            let end = match ny[..] {
                [_] => matches!(d.atoms[y].charge, 0 | -1),
                [p, q] => {
                    let r = if p == x { q } else { p };
                    d.atoms[y].charge == 0 && matches!(d.atoms[r].el, 6 | 14 | 32 | 50) && order(d, y, r) == 1 && !is_centre(d, r)
                }
                _ => false,
            };
            let centre = is_centre(d, c) || (ny.len() == 2 || d.atoms[x].el == 8 && d.atoms[y].el == 8) && sulfuric(d, c);
            if !end || d.atoms[x].charge != 0 || order(d, c, x) != 1 || !centre || atom_in_ring(d, x) || [x, y].iter().any(|&i| d.atoms[i].label.is_some() || d.atoms[i].isotope != 0) {
                continue;
            }
            let double = d.neighbors(c).into_iter().find(|&t| order(d, c, t) == 2 && matches!(d.atoms[t].el, 16 | 34 | 52));
            out.push(Group { centre: c, double, x, y });
        }
    }
    out
}

/// The peroxy acids of sulfuric, nitric and nitrous acid by themselves (P-67.1.2.4.1).
pub(crate) fn small_acid(d: &Doc) -> Option<&'static str> {
    const ACIDS: [(&str, &str); 3] = [("sulfuroperoxoic acid", "OOS(=O)(=O)O"), ("peroxynitric acid", "OO[N+](=O)[O-]"), ("peroxynitrous acid", "OON=O")];
    if d.atoms.len() > 6 || crate::smallacids::off() || d.atoms.iter().any(|a| a.el == 6 || a.isotope != 0 || a.radical != 0) {
        return None;
    }
    let d = formats::expand_labels(d);
    ACIDS.iter().find(|a| formats::parse_smiles(a.1).is_ok_and(|x| crate::names::same_structure(&formats::expand_labels(&x), &d))).map(|a| a.0)
}

/// The name of an acid, an ester or an ion with such a group as its principal one.
pub(crate) fn name(d: &Doc) -> Option<String> {
    if d.atoms.len() > 200 || crate::smallacids::off() || crate::iupac::names_a_unit() || d.fragments().len() != 1 || d.atoms.iter().any(|a| a.isotope != 0 || a.radical != 0) {
        return None;
    }
    let all = groups(d);
    let Some(&first) = all.first() else { return several_ions(d).or_else(|| cyanate(d)) };
    if let Some(n) = half_ester_ion(d, &all) {
        return Some(n);
    }
    let pair = |g: &Group| (d.atoms[g.x].el, d.atoms[g.y].el);
    // (Peroxy acids of carbon and sulfur have their names elsewhere, and so have their esters of
    // carbon.)
    let usual = |g: &Group| {
        let c = d.atoms[g.centre].el;
        // (Carbamic acid with groups on its nitrogen atom is named here too:
        // "dimethylcarbamoperoxoic acid".)
        let ester = d.neighbors(g.y).len() == 2;
        let imido = d.neighbors(g.centre).into_iter().any(|t| d.atoms[t].el == 7 && (order(d, g.centre, t) == 2 || (ester || d.neighbors(t).len() > 1) && !atom_in_ring(d, t)));
        pair(g) == (8, 8) && g.double.is_none() && !imido && !sulfuric(d, g.centre) && (c == 6 || matches!(c, 16 | 34 | 52) && d.neighbors(g.y).len() == 1)
    };
    let both = all.len() == 2 && all[1].centre == first.centre && d.atoms[first.centre].el == 6;
    // Two or more like groups of a chain or ring: "diethyl benzene-1,3-dicarbo(dithioperoxoate)".
    let apart = all.len() > 1 && !both && all.iter().all(|g| {
        let other = all.iter().filter(|h| h.centre == g.centre).count();
        pair(g) == pair(&first) && g.double.is_none() && other == 1 && d.atoms[g.centre].el == 6 && d.atoms[g.y].charge == 0 && d.neighbors(g.y).len() == d.neighbors(first.y).len() && d.neighbors(g.centre).into_iter().any(|t| d.atoms[t].el == 8 && order(d, g.centre, t) == 2)
    });
    if all.iter().any(usual) || all.len() != 1 && !both && !apart || d.atoms.iter().enumerate().any(|(i, a)| a.charge < 0 && all.iter().all(|g| g.y != i) && !d.neighbors(i).into_iter().any(|j| d.atoms[j].charge > 0)) {
        return None;
    }
    STAND_INS.iter().find_map(|&(el, word)| {
        // (No other atom of the element that stands in.)
        if (0..d.atoms.len()).any(|i| d.atoms[i].el == el && all.iter().all(|g| ![Some(g.x), Some(g.y), g.double].contains(&Some(i)))) {
            return None;
        }
        let (mut n, kept) = with_stand_in(d, &all, el)?;
        let ion = (0..n.atoms.len()).find(|&i| n.atoms[i].el == el && n.atoms[i].charge == -1);
        // (An ion by the acid it is of.)
        if let Some(i) = ion {
            if all.len() > 1 || matches!(d.atoms[first.centre].el, 15 | 33 | 5) {
                return None;
            }
            n.atoms[i].charge = 0;
        }
        // (The acids without carbon are named elsewhere: "phosphorotelluroic Te-acid".)
        let mut said = name_part_by(d, &n, &kept, |p| structure_to_name(p).or_else(|| inorganic_oxoacid_name(p)))?;
        if ion.is_some() {
            let acid = said.strip_suffix(" acid").or_else(|| said.strip_suffix(format!(" {}-acid", symbol(el)).as_str()))?;
            said = format!("{}ate", acid.strip_suffix("ic").filter(|a| !a.contains(' '))?);
        }
        if apart {
            return checked(d, renamed_apart(pair(&first), &said, el, word)?);
        }
        checked(d, renamed(d, &all, &said, el, word)?)
    })
}

/// The ion of a half ester with its charge on the acid's own oxygen atom: "OO-tert-butyl
/// sulfuroperoxoate", "OO-tert-butyl hydrogen phosphoroperoxoate".
fn half_ester_ion(d: &Doc, all: &[Group]) -> Option<String> {
    let [g] = all else { return None };
    let on: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].charge != 0).collect();
    let own = |o: usize| d.atoms[o].charge == -1 && d.atoms[o].el == 8 && d.neighbors(o)[..] == [g.centre] && order(d, o, g.centre) == 1;
    if d.atoms[g.centre].el == 6 || d.neighbors(g.y).len() != 2 || on.is_empty() || !on.iter().all(|&o| own(o)) {
        return None;
    }
    let mut acid = d.clone();
    for &o in &on {
        acid.atoms[o].charge = 0;
        acid.atoms[o].hydrogens = None;
    }
    let said = name(&acid)?;
    let mut words: Vec<&str> = split_words(&said);
    const LEFT: [&str; 4] = ["", "hydrogen", "dihydrogen", "trihydrogen"];
    let at = words.len().checked_sub(2)?;
    let held = LEFT.iter().position(|w| *w == words[at])?.checked_sub(on.len())?;
    words[at] = LEFT[held];
    checked(d, words.into_iter().filter(|w| !w.is_empty()).collect::<Vec<_>>().join(" "))
}

/// The same for two or more like groups on different centres: "Te,Te-diethyl
/// butanebis(telluroate)" → "diethyl butanebis(dithioperoxoate)".
fn renamed_apart((x, y): (u8, u8), said: &str, el: u8, word: &str) -> Option<String> {
    let pair = PAIRS.iter().find(|p| (p.0, p.1) == (x.min(y), x.max(y)))?.2;
    let (head, tail) = said.split_once(word).filter(|_| said.matches(word).count() == 1)?;
    let letters = if x == y { String::new() } else { format!("{}{}-", symbol(x), symbol(y)) };
    let mark = symbol(el);
    // (In front of the word of the groups: "Te,Te-diethyl ", "Te-ethyl Te-methyl ".)
    let mut front = head.to_string();
    for k in (1..=4).rev() {
        let many = vec![mark; k].join(",") + "-";
        let new = if x == y { String::new() } else { vec![letters.trim_end_matches('-'); k].join(",") + "-" };
        front = front.split(' ').map(|w| w.strip_prefix(many.as_str()).map_or(w.to_string(), |r| format!("{new}{r}"))).collect::<Vec<_>>().join(" ");
    }
    let tail = tail.replace(&format!("{mark}-acid"), &format!("{letters}acid"));
    if let Some(h) = front.strip_suffix('(') {
        return Some(format!("{h}({pair}{tail}"));
    }
    let end = ["ic", "ate"].into_iter().find(|e| tail.starts_with(e)).filter(|_| front.ends_with("carbo"))?;
    Some(format!("{front}({pair}{end}){}", &tail[end.len()..]))
}

/// The acids in whose names prefixes are used and not infixes (P-65.2.2, P-67.1.2.4.1.2).
const WITH_PREFIX: [&str; 3] = ["cyanate", "nitrate", "nitrite"];

/// The word of an ester of cyanic, nitric or nitrous acid with two atoms of chalcogens:
/// "dithioperoxycyanate", "peroxynitrate".
fn with_prefix(pair: &str, acid: &str) -> String {
    format!("{}y{acid}", pair.trim_end_matches('o'))
}

/// Which of those acids an atom is the centre of.
fn prefix_acid(d: &Doc, c: usize) -> Option<&'static str> {
    let nb = d.neighbors(c);
    let oxo = |want: i8| nb.iter().filter(|&&o| d.atoms[o].el == 8 && d.neighbors(o).len() == 1 && d.atoms[o].charge == want && order(d, c, o) == if want == 0 { 2 } else { 1 }).count() == 1;
    match (d.atoms[c].el, d.atoms[c].charge, nb.len()) {
        (6, 0, 2) if nb.iter().any(|&n| d.atoms[n].el == 7 && order(d, c, n) == 3) => Some(WITH_PREFIX[0]),
        (7, 1, 3) if oxo(0) && oxo(-1) => Some(WITH_PREFIX[1]),
        (7, 0, 2) if oxo(0) => Some(WITH_PREFIX[2]),
        _ => None,
    }
}

/// The esters of those acids with two atoms of chalcogens: "ethyl dithioperoxycyanate",
/// "methyl peroxynitrate".
fn cyanate(d: &Doc) -> Option<String> {
    let mut all: Vec<Group> = Vec::new();
    let mut acids: Vec<&str> = Vec::new();
    for c in 0..d.atoms.len() {
        let nb = d.neighbors(c);
        let Some(acid) = prefix_acid(d, c) else { continue };
        let Some(x) = nb.into_iter().find(|&x| chalcogen(d.atoms[x].el) && d.neighbors(x).len() == 2) else { continue };
        let Some(y) = d.neighbors(x).into_iter().find(|&y| y != c && chalcogen(d.atoms[y].el) && d.neighbors(y).len() == 2) else { continue };
        if [x, y].iter().any(|&i| d.atoms[i].charge != 0 || d.atoms[i].label.is_some()) {
            return None;
        }
        all.push(Group { centre: c, double: None, x, y });
        acids.push(acid);
    }
    let first = *all.first()?;
    let acid = acids[0];
    if acids.iter().any(|a| *a != acid) {
        return None;
    }
    let (x, y) = (d.atoms[first.x].el, d.atoms[first.y].el);
    if all.iter().any(|g| (d.atoms[g.x].el, d.atoms[g.y].el) != (x, y)) {
        return None;
    }
    let pair = PAIRS.iter().find(|p| (p.0, p.1) == (x.min(y), x.max(y)))?.2;
    STAND_INS.iter().find_map(|&(el, word)| {
        if (0..d.atoms.len()).any(|i| d.atoms[i].el == el && all.iter().all(|g| g.x != i && g.y != i)) {
            return None;
        }
        let (n, kept) = with_stand_in(d, &all, el)?;
        let said = name_part(d, &n, &kept)?;
        let (head, tail) = said.split_once(&format!("{word}{acid}"))?;
        // ("S-methyl thionitrate")
        let front = (1..=4).rev().find_map(|k| head.strip_prefix(&(vec![symbol(el); k].join(",") + "-")));
        // ("(propan-2-yl)" has its marks for the letter.)
        let head = match front {
            Some(h) if x == y && h.ends_with(' ') => format!("{} ", bare(h.trim_end())),
            h => h.unwrap_or(head).to_string(),
        };
        // ("SO-methyl thioperoxycyanate": sulfur is on the acid's carbon atom.)
        let letters = if x == y { String::new() } else if all.len() == 1 { format!("{}{}-", symbol(x), symbol(y)) } else { return None };
        checked(d, format!("{letters}{head}{}{tail}", with_prefix(pair, acid)))
    })
}

/// The ends C–X–X⁻ of a structure, X being sulfur, selenium or tellurium: the last atoms, with
/// that charge.
fn like_ends(d: &Doc, charge: i8) -> Vec<usize> {
    (0..d.atoms.len())
        .filter(|&y| {
            let end = |x: usize| matches!(d.atoms[x].el, 16 | 34 | 52) && d.atoms[x].charge == 0 && d.atoms[x].el == d.atoms[y].el && d.neighbors(x).into_iter().any(|c| c != y && d.atoms[c].el == 6);
            d.atoms[y].charge == charge && matches!(d.neighbors(y)[..], [x] if order(d, x, y) == 1 && end(x))
        })
        .collect()
}

/// The ion with one or more such ends: "propanedithioperoxolate",
/// "benzene-1,3-bis(dithioperoxolate)" (P-72.2.2.2.2).
fn several_ions(d: &Doc) -> Option<String> {
    let ends = like_ends(d, -1);
    if ends.is_empty() || d.atoms.iter().filter(|a| a.charge != 0).count() != ends.len() {
        return None;
    }
    let mut n = d.clone();
    for &y in &ends {
        n.atoms[y].charge = 0;
        n.atoms[y].hydrogens = None;
    }
    let all: Vec<usize> = (0..d.atoms.len()).collect();
    let said = name_part(d, &n, &all)?;
    if ends.len() == 1 {
        return checked(d, format!("{}ate", Some(said).filter(|n| n.ends_with("peroxol"))?));
    }
    checked(d, format!("{}ate)", said.strip_suffix("peroxol)").map(|h| format!("{h}peroxol"))?))
}

/// The structure with one atom in place of the two of each group, and =O for the other atoms that
/// the name says by infixes; and which atoms of the drawing it has.
fn with_stand_in(d: &Doc, all: &[Group], el: u8) -> Option<(Doc, Vec<usize>)> {
    let mut n = d.clone();
    for g in all {
        n.atoms[g.x].el = el;
        n.atoms[g.x].charge = d.atoms[g.y].charge;
        n.atoms[g.x].hydrogens = None;
        if let Some(t) = g.double.filter(|_| d.atoms[g.centre].el == 6) {
            n.atoms[t].el = 8;
        }
        if let Some(r) = d.neighbors(g.y).into_iter().find(|&r| r != g.x) {
            n.add_bond(g.x, r, 1, Stereo::None)?;
        }
    }
    n.remove_atoms(&all.iter().map(|g| g.y).collect());
    Some((n, (0..d.atoms.len()).filter(|i| all.iter().all(|g| g.y != *i)).collect()))
}

/// The name of the compound with its stand-in, with the infix that is meant.
fn renamed(d: &Doc, all: &[Group], said: &str, el: u8, word: &str) -> Option<String> {
    let g = all[0];
    let (x, y) = (d.atoms[g.x].el, d.atoms[g.y].el);
    let pair = PAIRS.iter().find(|p| (p.0, p.1) == (x.min(y), x.max(y)))?.2;
    if all.iter().any(|h| { let (a, b) = (d.atoms[h.x].el, d.atoms[h.y].el); (a.min(b), a.max(b)) != (x.min(y), x.max(y)) }) {
        return None;
    }
    let words = split_words(said);
    let acid = words.last().is_some_and(|w| *w == "acid" || w.ends_with("-acid"));
    let at = words.len().checked_sub(if acid { 2 } else { 1 })?;
    let main = words[at];
    let many = if all.len() == 2 { "di" } else { "" };
    let infixed = format!("{many}{word}");
    if said.matches(word).count() != 1 || ["tellan", "selan", "sulfan"].iter().zip([52, 34, 16]).any(|(w, e)| e == el && said.contains(w)) {
        return None;
    }
    let (head, tail) = main.split_once(infixed.as_str())?;
    let (mut head, mut tail) = (head.to_string(), tail);
    // The infixes of the name, in the order of the alphabet.
    let mut infixes: Vec<&str> = vec![pair];
    for w in ["imido", "hydrazono"] {
        if let Some(h) = head.strip_suffix(w) {
            head = h.to_string();
            infixes.push(w);
        }
    }
    for w in ["thio", "seleno"] {
        if let Some(t) = tail.strip_prefix(w) {
            tail = t;
            infixes.push(w);
        }
    }
    if let Some(t) = g.double.filter(|_| d.atoms[g.centre].el == 6) {
        infixes.push(infix(d.atoms[t].el)?);
    }
    if !matches!(tail, "ic" | "ate") || infixes.len() > 3 {
        return None;
    }
    infixes.sort_unstable();
    let ion = !acid && at == 0;
    let like = x == y;
    let letters = |h: &Group| format!("{}{}", symbol(d.atoms[h.x].el), symbol(d.atoms[h.y].el));
    // "ethanimido…" and "ethane(…)", "carboximido…" and "carbo(…)".
    let vowel = |w: &str| w == "imido" || w == "hydrazono";
    if infixes.iter().any(|w| vowel(w)) && !vowel(infixes[0]) {
        head = if let Some(h) = head.strip_suffix("carbox") { format!("{h}carbo") } else if head.ends_with("an") || head.ends_with("en") || head.ends_with("yn") { format!("{head}e") } else { format!("{head}o") };
    }
    let mut out = head;
    for (i, w) in infixes.iter().enumerate() {
        let last = i + 1 == infixes.len();
        let end = if last { tail } else { "" };
        let stem = if last && vowel(w) { w.trim_end_matches('o') } else { w };
        if *w == pair && *w != "peroxo" {
            let many = if all.len() == 2 { "bis" } else { "" };
            let on = if ion && !like { format!("{}-", letters(&g)) } else { String::new() };
            out += &format!("{many}({on}{w}{end})");
        } else {
            out += &format!("{stem}{end}");
        }
    }
    let mark = symbol(el);
    let mut all_words: Vec<String> = words.iter().map(|w| w.to_string()).collect();
    all_words[at] = out;
    if acid {
        // "Te-acid" → "SO-acid"; "acid" alone where there is nothing to tell.
        let last = *words.last()?;
        let mut l: Vec<String> = last.strip_suffix("-acid").map(|l| l.split(',').map(str::to_string).collect()).unwrap_or_default();
        l.retain(|m| m != mark);
        if !like {
            let mut own: Vec<String> = all.iter().map(&letters).collect();
            own.sort();
            l.extend(own);
        }
        // (The other letters are needed only where its atoms are unlike.)
        if l.iter().all(|m| m == "O") {
            l.clear();
        }
        let k = all_words.len() - 1;
        all_words[k] = if l.is_empty() { "acid".to_string() } else { format!("{}-acid", l.join(",")) };
        return Some(all_words.join(" "));
    }
    if ion {
        return Some(all_words.join(" "));
    }
    // The group on the two atoms: "Te-methyl" → "SO-methyl".
    let single = at == 1 && all.len() == 1;
    let marked = (0..at).find(|&i| words[i].split_once('-').is_some_and(|(l, _)| l.split(',').any(|m| m == mark)));
    match marked {
        Some(i) => {
            let (l, r) = words[i].split_once('-')?;
            if like && single && !l.contains(',') {
                all_words[i] = bare(r).to_string();
            } else {
                let mut own: Vec<String> = all.iter().map(&letters).collect();
                // ("OS,SO-diethyl carbonobis(thioperoxoate)")
                if l.split(',').filter(|m| *m == mark).count() == own.len() {
                    own.sort();
                }
                let mut own = own.into_iter();
                let each: Vec<String> = l.split(',').map(|m| if m == mark { own.next().unwrap_or_default() } else { m.to_string() }).collect();
                // ("diethyl carbonobis(dithioperoxoate)": each letter the same, and one word.)
                let plain = like && at == 1 && l.split(',').all(|m| m == mark);
                all_words[i] = if plain { bare(r).to_string() } else { format!("{}-{r}", each.join(",")) };
            }
        }
        // (An imidate says no letter: "methyl ethanimidotelluroate".)
        None if single => {
            if !like {
                all_words[0] = crate::thiocarbonic::after_letter(&letters(&g), words[0]);
            }
        }
        None => return None,
    }
    Some(all_words.join(" "))
}

// ---------------------------------------------------------------- name to structure

/// "ethyl dithioperoxycyanate", "SO-methyl thioperoxycyanate".
fn of_cyanate(plain: &str) -> Option<Doc> {
    let acid = *WITH_PREFIX.iter().find(|w| plain.contains(&format!("y{w}")))?;
    let (a, b, pair) = *PAIRS.iter().find(|p| plain.contains(&with_prefix(p.2, acid)))?;
    let (head, tail) = plain.split_once(&with_prefix(pair, acid))?;
    let many = if head.ends_with("bis(") { 2 } else if head.ends_with("tris(") { 3 } else { 1 };
    let (head, atoms) = match head.split_once('-').and_then(|(l, r)| Some((two_atoms(l)?, r))) {
        Some((p, r)) if (p.0.min(p.1), p.0.max(p.1)) == (a, b) => (r, p),
        _ if a == b => (head, (a, b)),
        _ => return None,
    };
    let centre = |d: &Doc, c: usize| prefix_acid(d, c) == Some(acid);
    // (The stand-in has its letter in the esters of nitric and nitrous acid: "S-methyl thionitrate".)
    let letter = if acid == WITH_PREFIX[0] { String::new() } else { vec!["Te"; many].join(",") + "-" };
    // ("Te-(propan-2-yl) …")
    let group = head.trim_end();
    let marked = if !letter.is_empty() && many == 1 && bare(group) == group { format!("({group}) ") } else { String::new() };
    [head, marked.as_str()].into_iter().filter(|h| !h.is_empty()).find_map(|h| with_two_atoms(&format!("{letter}{h}telluro{acid}{tail}"), &vec![atoms; many], None, centre))
}

/// Two or more like groups of a chain or ring: "diethyl butanebis(dithioperoxoate)",
/// "SO,SO-diethyl benzene-1,3-dicarbo(thioperoxoate)", "butanebis(thioperoxoic OS-acid)".
fn of_several(plain: &str) -> Option<Doc> {
    let (a, b, pair) = *PAIRS.iter().filter(|p| p.2 != "peroxo").find(|p| plain.contains(&format!("({}", p.2)))?;
    let (head, tail) = plain.split_once(&format!("({pair}"))?;
    let times = ["di", "tri", "tetra"];
    let (n, ring) = match times.iter().position(|t| head.ends_with(&format!("{t}carbo"))) {
        Some(k) => (k + 2, true),
        None => (["bis", "tris", "tetrakis"].iter().position(|t| head.ends_with(t) && !head.ends_with("carbonobis"))? + 2, false),
    };
    // (Another infix beside it is another compound: "…bis(dithioperoxothioic acid)".)
    let end = ["ic", "ate"].into_iter().find(|e| tail.starts_with(e))?;
    let (front, main) = head.rsplit_once(' ').map_or(("", head), |x| x);
    let fits = |l: &str| two_atoms(l).filter(|p| (p.0.min(p.1), p.0.max(p.1)) == (a, b));
    let mut atoms = (a == b).then_some((a, b));
    let mut tail = tail.to_string();
    if end == "ic" {
        // "ic SO-acid)", "ic) SO,SO-acid", "ic acid)".
        let from = tail.find("acid")?;
        let word = tail[..from].rsplit(' ').next()?.to_string();
        if let Some(p) = word.trim_end_matches('-').split(',').find_map(|l| fits(l)) {
            atoms = Some(p);
        } else if !word.is_empty() {
            return None;
        }
        tail = format!("{}Te-acid{}", &tail[..from - word.len()], &tail[from + "acid".len()..]);
    }
    let mut words: Vec<String> = front.split(' ').filter(|w| !w.is_empty()).map(str::to_string).collect();
    let alone = words.len() == 1;
    for w in &mut words {
        let own = w.split_once('-').and_then(|(l, r)| Some((l.split(',').map(fits).collect::<Option<Vec<_>>>()?, r.to_string())));
        match own {
            Some((l, r)) => {
                atoms = l.first().copied();
                if l.iter().any(|p| Some(*p) != atoms) {
                    return None;
                }
                *w = format!("{}-{r}", vec!["Te"; l.len()].join(","));
            }
            None if a == b => *w = crate::thiocarbonic::after_letter(&vec!["Te"; if alone { n } else { 1 }].join(","), w),
            None => return None,
        }
    }
    if (end == "ate") == words.is_empty() {
        return None;
    }
    let tail = if ring { tail.replacen(')', "", 1) } else { format!("({}", tail).replacen("(", "(telluro", 1) };
    let stand = format!("{}{}{main}{}{tail}", words.join(" "), if words.is_empty() { "" } else { " " }, if ring { "telluro" } else { "" });
    with_two_atoms(&stand, &vec![atoms?; n], None, |d, c| is_centre(d, c))
}

/// The ion of a thioperoxol, with its letters as they are written.
fn of_peroxol(plain: &str) -> Option<Doc> {
    if !plain.ends_with("ate") && !plain.ends_with("ate)") || plain.contains(' ') {
        return None;
    }
    if let Some(h) = plain.strip_suffix("sulfenate") {
        return crate::iupac::mixed_peroxol_structure(&format!("{}-SO-thioperoxolate", h.trim_end_matches('-')));
    }
    // "benzene-1,4-bis(dithioperoxolate)", "propanedithioperoxolate".
    let like = |h: &&str| ["dithio", "diseleno", "ditelluro"].iter().any(|w| h.ends_with(w));
    let of = plain.strip_suffix("peroxolate)").filter(like).map(|h| format!("{h}peroxol)")).or_else(|| plain.strip_suffix("peroxolate").filter(like).map(|h| format!("{h}peroxol")));
    if let Some(alcohol) = of {
        let mut d = formats::expand_labels(&crate::names::name_to_structure(&alcohol)?);
        for y in like_ends(&d, 0) {
            d.atoms[y].charge = -1;
            d.atoms[y].hydrogens = None;
        }
        return Some(d);
    }
    let word = PAIRS.iter().find(|p| p.0 != p.1 && plain.contains(&format!("-{}l", p.2)))?.2;
    let at = plain.find(&format!("-{word}l"))?;
    let from = plain[..at].trim_end_matches(|c: char| c.is_ascii_alphabetic()).len();
    let (x, y) = two_atoms(&plain[from..at])?;
    crate::iupac::mixed_peroxol_structure(&format!("{}{}{}{}", &plain[..from], symbol(x), symbol(y), &plain[at..]))
}

/// The structure of such a name.
pub(crate) fn structure(plain: &str) -> Option<Doc> {
    if crate::smallacids::off() || !plain.contains("perox") {
        return None;
    }
    // "ethane(SO-thioperoxolate)", "methanesulfenate" among the words of a salt.
    if plain.contains("peroxol") || plain.ends_with("sulfenate") {
        return of_peroxol(plain);
    }
    if WITH_PREFIX.iter().any(|w| plain.contains(&format!("peroxy{w}"))) {
        return of_cyanate(plain);
    }
    // "benzene(carbothioperoxoate)", as the marks are also set.
    let plain = plain.replace("(carbo", "carbo(");
    if let Some(d) = of_several(&plain) {
        return Some(d);
    }
    let words = split_words(&plain);
    let acid = words.last().is_some_and(|w| *w == "acid" || w.ends_with("-acid"));
    let at = words.len().checked_sub(if acid { 2 } else { 1 })?;
    let main = words[at];
    let (a, b, pair) = *PAIRS.iter().find(|p| main.contains(p.2))?;
    let (before, after) = main.split_once(pair)?;
    // What the marks around the infix hold: "(thioperoxoic)", "(OS-thioperoxoate)".
    let (head, inner) = match before.rsplit_once(['(', '[']) {
        Some((h, l)) if after.contains([')', ']']) && (l.is_empty() || l.strip_suffix('-').is_some_and(|l| two_atoms(l).is_some())) => (h, l.trim_end_matches('-')),
        _ => (before, ""),
    };
    let tail: String = after.chars().filter(|c| !matches!(c, ')' | ']')).collect();
    let (head, n) = match head.strip_suffix("bis") {
        Some(h) => (h, 2),
        None => (head, 1),
    };
    // The other infixes, before or after this one.
    let (mut head, mut tail) = (head.to_string(), tail.as_str());
    let mut double = None;
    let mut imido = "";
    for (el, w) in STAND_INS {
        if let Some(t) = tail.strip_prefix(w) {
            double = Some(el);
            tail = t;
        } else if let Some(h) = head.strip_suffix(w).filter(|h| h.len() > 2) {
            double = Some(el);
            head = h.to_string();
        }
    }
    for (w, long) in [("imid", "imido"), ("hydrazon", "hydrazono")] {
        if let Some(t) = tail.strip_prefix(w) {
            imido = long;
            tail = t;
            head = if let Some(h) = head.strip_suffix("carbo") { format!("{h}carbox") } else { head.trim_end_matches(['e', 'o']).to_string() };
        } else if let Some(h) = head.strip_suffix(long) {
            imido = long;
            head = h.to_string();
        }
    }
    if !matches!(tail, "ic" | "ate") || acid != (tail == "ic") {
        return None;
    }
    let noncarbon = ["phosphoro", "phosphono", "phosphino", "arsoro", "arsono", "arsino", "borono", "borino"].iter().any(|w| head.ends_with(w)) || head == "sulfuro" && (pair == "peroxo" || at > 0 && !acid);
    let sulfur = ["sulfono", "sulfino", "selenono", "selenino", "tellurono", "tellurino"].iter().any(|w| head.ends_with(w));
    // (The peroxy acids read elsewhere.)
    let amino = head.ends_with("carbamo") && head.len() > "carbamo".len();
    if pair == "peroxo" && imido.is_empty() && !noncarbon && !amino && !(at > 0 && !acid && (sulfur || double.is_some())) {
        return None;
    }
    let mut front: Vec<String> = words[..at].iter().map(|w| w.to_string()).collect();
    let mut atoms: Vec<(u8, u8)> = Vec::new();
    let fits = |p: (u8, u8)| (p.0.min(p.1), p.0.max(p.1)) == (a, b);
    let mut others: Vec<&str> = Vec::new();
    if acid {
        for l in words.last()?.strip_suffix("-acid").into_iter().flat_map(|l| l.split(',')) {
            match two_atoms(l).filter(|p| fits(*p)) {
                Some(p) => atoms.push(p),
                None => others.push(l),
            }
        }
    } else if at == 0 {
        atoms.extend(two_atoms(inner).filter(|p| fits(*p)));
    } else {
        for w in &mut front {
            let Some((l, r)) = w.split_once('-') else { continue };
            let mut found = false;
            let l: Vec<String> = l.split(',').map(|m| match two_atoms(m).filter(|p| fits(*p)) {
                Some(p) => {
                    atoms.push(p);
                    found = true;
                    "Te".to_string()
                }
                None => m.to_string(),
            }).collect();
            if found {
                *w = if imido.is_empty() { format!("{}-{r}", l.iter().map(|m| capital(m)).collect::<Vec<_>>().join(",")) } else { bare(r).to_string() };
            }
        }
        if atoms.is_empty() && a == b && front.len() == 1 && imido.is_empty() {
            // (Of an acid with two or three acid groups the letters say which.)
            // ("diethyl carbonobis(dithioperoxoate)": both have such a group.)
            let both = head == "carbono" && n == 2 && ["di", "bis("].iter().any(|w| front[0].starts_with(w));
            if noncarbon || head == "carbono" && !both {
                return None;
            }
            front[0] = crate::thiocarbonic::after_letter(if both { "Te,Te" } else { "Te" }, &front[0]);
        }
    }
    if atoms.is_empty() && a == b {
        atoms = vec![(a, b); n];
    }
    if atoms.len() != n {
        return None;
    }
    // (Of a phosphorus acid the other sulfur atom is on the centre: "phosphoro(dithioperoxo)thioic
    // S-acid".)
    let on_centre = if noncarbon { double.take() } else { None };
    let more = on_centre.and_then(infix).unwrap_or("");
    let many = if n == 2 { "di" } else { "" };
    let mut stand = front.join(" ");
    if !stand.is_empty() {
        stand.push(' ');
    }
    stand += &format!("{head}{imido}{many}telluro{more}{tail}");
    if acid {
        let mut l: Vec<String> = others.iter().map(|l| capital(l)).collect();
        if imido.is_empty() {
            l.extend(vec!["Te".to_string(); n]);
        }
        stand += if l.is_empty() { " acid".to_string() } else { format!(" {}-acid", l.join(",")) }.as_str();
    }
    let mut d = with_two_atoms(&stand, &atoms, double, |d, c| is_centre(d, c) || sulfuric(d, c) || d.atoms[c].el == 16 && !d.neighbors(c).into_iter().any(|y| d.atoms[y].el == 6))?;
    // (Of an ion with hydrogen left that is on the peroxy group, whose acid is the weaker one:
    // "potassium dihydrogen phosphoroperoxoate".)
    if noncarbon && !acid {
        let far = (0..d.atoms.len()).find(|&y| d.atoms[y].charge == -1 && d.neighbors(y).len() == 1 && chalcogen(d.atoms[d.neighbors(y)[0]].el));
        let near = far.and_then(|y| d.neighbors(d.neighbors(y)[0]).into_iter().find(|&c| c != y)).and_then(|c| d.neighbors(c).into_iter().find(|&o| d.atoms[o].el == 8 && d.atoms[o].charge == 0 && order(&d, c, o) == 1 && d.neighbors(o).len() == 1));
        if let (Some(y), Some(o)) = (far, near) {
            (d.atoms[y].charge, d.atoms[o].charge) = (0, -1);
            (d.atoms[y].hydrogens, d.atoms[o].hydrogens) = (None, None);
        }
    }
    Some(d)
}

/// The structure of a name that has tellurium in place of two atoms, with these; where such a
/// compound is not read, that of selenium or sulfur is.
fn with_two_atoms(stand: &str, atoms: &[(u8, u8)], double: Option<u8>, centre: impl Fn(&Doc, usize) -> bool) -> Option<Doc> {
    STAND_INS.iter().find_map(|&(el, word)| {
        // ("Te-" at the head of a word, after a comma or a space.)
        let mut name = stand.replace("telluro", word);
        for before in ["", " ", ",", "("] {
            for after in ["-", ","] {
                let (from, to) = (format!("{before}Te{after}"), format!("{before}{}{after}", symbol(el)));
                if before.is_empty() {
                    if let Some(r) = name.strip_prefix(from.as_str()) {
                        name = format!("{to}{r}");
                    }
                } else {
                    name = name.replace(&from, &to);
                }
            }
        }
        let d = formats::expand_labels(&crate::names::name_to_structure(&name)?);
        expanded(d, el, atoms, double, &centre)
    })
}

/// A structure with two atoms in place of each atom that stands in for them.
fn expanded(mut d: Doc, el: u8, atoms: &[(u8, u8)], double: Option<u8>, centre: &impl Fn(&Doc, usize) -> bool) -> Option<Doc> {
    let stands: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].el == el).collect();
    if stands.len() != atoms.len() {
        return None;
    }
    for (x, &(ex, ey)) in stands.into_iter().zip(atoms) {
        let c = d.neighbors(x).into_iter().find(|&c| centre(&d, c))?;
        // (In an ion the one that stands in may be drawn on the double bond, which goes to an oxygen
        // atom then: "phosphoroperoxoate".)
        if order(&d, c, x) == 2 {
            let o = d.neighbors(c).into_iter().find(|&o| o != x && order(&d, c, o) == 1 && d.atoms[o].charge == -1 && d.neighbors(o).len() == 1)?;
            let (single, twice) = (d.find_bond(c, x)?, d.find_bond(c, o)?);
            d.bonds[single].order = 1;
            d.bonds[twice].order = 2;
            d.atoms[o].charge = 0;
            d.atoms[x].charge = -1;
        }
        let r = d.neighbors(x).into_iter().find(|&r| r != c);
        let pos = d.atoms[x].pos;
        let step = pos - d.atoms[c].pos;
        let y = d.add_atom(pos + step, ey);
        d.atoms[x].el = ex;
        d.atoms[y].charge = d.atoms[x].charge;
        d.atoms[x].charge = 0;
        d.atoms[x].hydrogens = None;
        if let Some(r) = r {
            let k = d.find_bond(x, r)?;
            d.bonds.remove(k);
            d.add_bond(y, r, 1, Stereo::None)?;
        }
        d.add_bond(x, y, 1, Stereo::None)?;
        if let Some(el) = double {
            let t = d.neighbors(c).into_iter().find(|&t| order(&d, c, t) == 2 && d.atoms[t].el == 8)?;
            d.atoms[t].el = el;
        }
    }
    formats::parse_smiles(&formats::write_smiles_stereo(&d)).ok()
}

#[cfg(test)]
mod tests {
    use crate::formats::{expand_labels, parse_smiles};
    use crate::names::{name_to_structure, same_structure, structure_names};

    #[test]
    fn two_chalcogens_on_an_acid() {
        for (smi, want) in [
            ("CCC(=O)SO", "propane(thioperoxoic) SO-acid"),
            ("CCC(=O)OS", "propane(thioperoxoic) OS-acid"),
            ("CCC(=O)SS", "propane(dithioperoxoic) acid"),
            ("CCC(=S)SS", "propane(dithioperoxo)thioic acid"),
            ("CCC(=S)SO", "propanethio(thioperoxoic) SO-acid"),
            ("O=C(SO)c1ccncc1", "pyridine-4-carbo(thioperoxoic) SO-acid"),
            ("O=C(OSCC)c1ccncc1", "OS-ethyl pyridine-4-carbo(thioperoxoate)"),
            ("CCC(=O)SSC(C)C", "propan-2-yl propane(dithioperoxoate)"),
            ("CCC(=O)O[S-]", "propane(OS-thioperoxoate)"),
            ("CCC(=S)O[O-]", "propaneperoxothioate"),
            ("CCC(=N)OO", "propanimidoperoxoic acid"),
            ("CCC(=N)SO", "propanimido(thioperoxoic) SO-acid"),
            ("CCC(=N)SSC", "methyl propane(dithioperoxo)imidate"),
            ("CCCS(=O)(=O)SO", "propane-1-sulfono(thioperoxoic) SO-acid"),
            ("CCCS(=O)(=O)SSC", "methyl propane-1-sulfono(dithioperoxoate)"),
            ("OC(=O)SO", "carbono(thioperoxoic) SO-acid"),
            ("CCOC(=O)SSC", "O-ethyl SS-methyl carbono(dithioperoxoate)"),
            ("NC(=N)SO", "carbamimido(thioperoxoic) SO-acid"),
            ("OP(=O)(O)OO", "phosphoroperoxoic acid"),
            ("OP(=O)(O)SO", "phosphoro(thioperoxoic) SO-acid"),
            ("OOS(=O)(=O)O", "sulfuroperoxoic acid"),
            ("OON=O", "peroxynitrous acid"),
            ("CCOO[N+](=O)[O-]", "ethyl peroxynitrate"),
            ("CCSSC#N", "ethyl dithioperoxycyanate"),
            ("[K+].OOS(=O)(=O)[O-]", "potassium hydrogen sulfuroperoxoate"),
            ("[K+].[K+].[K+].[O-]OP(=O)([O-])[O-]", "tripotassium phosphoroperoxoate"),
            ("[Na+].[O-]ON=O", "sodium peroxynitrite"),
        ] {
            let d = expand_labels(&parse_smiles(smi).unwrap());
            assert_eq!(structure_names(&d).0.as_deref(), Some(want), "{smi}");
            assert!(name_to_structure(want).is_some_and(|b| same_structure(&expand_labels(&b), &d)), "{want}");
        }
    }
}
