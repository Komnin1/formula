//! Esters of peroxy acids, "tert-butyl benzenecarboperoxoate", "di-tert-butyl
//! butanediperoxoate" (P-65.6.3.3.7.2), and of silicic acid, "tetraethyl silicate", "triethyl
//! hydrogen silicate" (P-67.1.3): the acid by its own name, the groups on its oxygen atoms by
//! words. The same names are read.

use crate::doc::{Doc, Selection};
use crate::iupac::{atom_in_ring, beside_senior_acid, checked_class_name, cited_descriptors, ester_words, has_own_charge, name_part, names_a_unit, sides_of};

fn part(d: &Doc, atoms: &[usize]) -> Doc {
    d.extract(&Selection { atoms: atoms.iter().copied().collect(), ..Default::default() })
}

fn order(d: &Doc, a: usize, b: usize) -> u8 {
    d.find_bond(a, b).map_or(0, |k| d.bonds[k].order)
}

/// Whether such a compound may be named here at all.
fn plain(d: &Doc) -> bool {
    d.fragments().len() == 1 && d.atoms.len() <= 200 && !has_own_charge(d) && !names_a_unit() && d.atoms.iter().all(|a| a.isotope == 0 && a.radical == 0)
}

/// Whether the carbon atom `r` carries a group of its own that makes it no organyl group's: an
/// acyl, an imidoyl or a cyano group.
fn acyl_like(d: &Doc, r: usize) -> bool {
    !atom_in_ring(d, r) && d.neighbors(r).iter().any(|&z| d.atoms[z].el != 6 && order(d, r, z) >= 2)
}

/// The name of the group that starts at `r` on the oxygen atom `o`, and its atoms.
fn group(d: &Doc, o: usize, r: usize) -> Option<(String, Vec<usize>)> {
    let (_, side) = sides_of(d, o, r)?;
    let mut g = part(d, &side);
    g.atoms[side.iter().filter(|&&i| i < r).count()].radical = 1;
    let name = name_part(d, &g, &side).filter(|g| g.ends_with("yl") && !g.contains(' '))?;
    Some((name, side))
}

/// "tert-butyl benzenecarboperoxoate", "di-tert-butyl butanediperoxoate". Beside a carboxylic
/// acid or its ester, which are senior, the group is a prefix.
pub(crate) fn peroxy_name(d: &Doc) -> Option<String> {
    if !plain(d) || crate::smallacids::off() {
        return None;
    }
    let oxygen = |a: usize, b: usize, k: usize| d.atoms[b].el == 8 && order(d, a, b) == 1 && d.neighbors(b).len() == k;
    // The groups C(=O)–O–O–R: the carbon atom, its =O, the two oxygen atoms and R's atom.
    let sites: Vec<[usize; 5]> = (0..d.atoms.len())
        .filter(|&c| d.atoms[c].el == 6 && !atom_in_ring(d, c))
        .filter_map(|c| {
            let nb = d.neighbors(c);
            let x = *nb.iter().find(|&&x| d.atoms[x].el == 8 && order(d, c, x) == 2)?;
            let o = *nb.iter().find(|&&o| oxygen(c, o, 2))?;
            let p = *d.neighbors(o).iter().find(|&&p| p != c && oxygen(o, p, 2))?;
            let r = *d.neighbors(p).iter().find(|&&r| r != o && d.atoms[r].el == 6)?;
            let rest: Vec<usize> = nb.into_iter().filter(|&z| z != x && z != o).collect();
            let bearer = rest.len() <= 1 && rest.iter().all(|&z| d.atoms[z].el == 6 || d.atoms[z].el == 7 && atom_in_ring(d, z));
            (bearer && !acyl_like(d, r)).then_some([c, x, o, p, r])
        })
        .collect();
    let core: Vec<usize> = sites.iter().flat_map(|s| s[..4].to_vec()).collect();
    if sites.is_empty() || sites.len() > 4 || beside_senior_acid(d, &core) {
        return None;
    }
    let groups: Vec<(String, Vec<usize>)> = sites.iter().map(|s| group(d, s[3], s[4])).collect::<Option<_>>()?;
    // (Unlike groups would need the number of each acid group.)
    if groups.iter().any(|g| g.0 != groups[0].0 || g.1.iter().any(|i| core.contains(i))) {
        return None;
    }
    let kept: Vec<usize> = (0..d.atoms.len()).filter(|i| groups.iter().all(|g| !g.1.contains(i))).collect();
    let acid = name_part(d, &part(d, &kept), &kept)?;
    let cited = cited_descriptors(&acid) + groups.iter().map(|g| cited_descriptors(&g.0)).sum::<usize>();
    let words = ester_words(groups.into_iter().map(|g| g.0).collect());
    checked_class_name(d, format!("{} {}ate", words.join(" "), acid.strip_suffix("ic acid").filter(|s| s.ends_with("perox") || s.ends_with("peroxo"))?), cited)
}

/// Whether an atom is the carbon atom of a half of carbonic acid: =O and two single bonds to
/// other elements.
fn carbonic(d: &Doc, c: usize) -> bool {
    let nb = d.neighbors(c);
    d.atoms[c].el == 6 && !atom_in_ring(d, c) && nb.len() == 3 && nb.iter().filter(|&&x| d.atoms[x].el == 8 && order(d, c, x) == 2).count() == 1 && nb.iter().all(|&x| d.atoms[x].el != 6)
}

/// Esters of carbonoperoxoic acid, HO–CO–O–OH (P-65.2.1.2, P-65.6.3.3.7.2): "OO-tert-butyl
/// O-methyl carbonoperoxoate", "O-ethyl OO-hydrogen carbonoperoxoate".
pub(crate) fn carbonoperoxoate_name(d: &Doc) -> Option<String> {
    if !plain(d) || crate::smallacids::off() {
        return None;
    }
    let oxygen = |a: usize, b: usize| d.atoms[b].el == 8 && order(d, a, b) == 1;
    // The carbon atom, its =O, the oxygen atom alone and the two of the peroxy side.
    let sites: Vec<[usize; 5]> = (0..d.atoms.len())
        .filter(|&c| carbonic(d, c))
        .filter_map(|c| {
            let nb = d.neighbors(c);
            let x = *nb.iter().find(|&&x| order(d, c, x) == 2)?;
            let ends: Vec<usize> = nb.into_iter().filter(|&o| oxygen(c, o)).collect();
            let [a, b] = ends[..] else { return None };
            let far = |o: usize| d.neighbors(o).into_iter().find(|&p| p != c && oxygen(o, p));
            match (far(a), far(b)) {
                (None, Some(p)) => Some([c, x, a, b, p]),
                (Some(p), None) => Some([c, x, b, a, p]),
                _ => None,
            }
        })
        .collect();
    let [core] = sites[..] else { return None };
    if beside_senior_acid(d, &core) {
        return None;
    }
    // The group on one of the two ends, none for a hydrogen atom.
    let on = |o: usize, inside: usize| -> Option<Option<String>> {
        match d.neighbors(o).into_iter().find(|&r| r != inside) {
            None => Some(None),
            Some(r) if d.atoms[r].el == 6 && order(d, o, r) == 1 && !acyl_like(d, r) && !carbonic(d, r) => Some(Some(group(d, o, r)?.0)),
            Some(_) => None,
        }
    };
    let (single, peroxy) = (on(core[2], core[0])?, on(core[4], core[3])?);
    let cited = single.iter().chain(&peroxy).map(|g| cited_descriptors(g)).sum();
    // "O-(propan-2-yl)": marks round a group with numbers or marks of its own.
    let at = |letters: &str, g: &str| if crate::iupac::is_complex(g) { format!("{letters}-({g})") } else { format!("{letters}-{g}") };
    let words = match (single, peroxy) {
        (None, None) => return None,
        (Some(a), Some(b)) if a == b => vec![format!("O,OO-{}", ester_words(vec![a, b]).join(""))],
        (Some(a), Some(b)) => {
            let first = ester_words(vec![a.clone(), b.clone()]).first() == Some(&a);
            let (a, b) = (at("O", &a), at("OO", &b));
            if first { vec![a, b] } else { vec![b, a] }
        }
        (Some(a), None) => vec![at("O", &a), "OO-hydrogen".into()],
        (None, Some(b)) => vec![at("OO", &b), "hydrogen".into()],
    };
    checked_class_name(d, format!("{} carbonoperoxoate", words.join(" ")), cited)
}

/// The esters of carbonodiperoxoic acid, HO–O–CO–O–OH: "diethyl carbonodiperoxoate", "ethyl
/// methyl carbonodiperoxoate", "ethyl hydrogen carbonodiperoxoate". Its two places are alike, so
/// that no letters say which group is where.
pub(crate) fn carbonodiperoxoate_name(d: &Doc) -> Option<String> {
    if !plain(d) || crate::smallacids::off() {
        return None;
    }
    let oxygen = |a: usize, b: usize| d.atoms[b].el == 8 && order(d, a, b) == 1;
    let sites: Vec<(usize, Vec<(usize, usize)>)> = (0..d.atoms.len())
        .filter(|&c| carbonic(d, c))
        .filter_map(|c| {
            let sides: Vec<(usize, usize)> = d.neighbors(c).into_iter().filter(|&o| oxygen(c, o)).filter_map(|o| Some((o, d.neighbors(o).into_iter().find(|&p| p != c && oxygen(o, p))?))).collect();
            (sides.len() == 2).then_some((c, sides))
        })
        .collect();
    let [(c, sides)] = &sites[..] else { return None };
    let core: Vec<usize> = d.neighbors(*c).into_iter().chain([*c]).chain(sides.iter().map(|s| s.1)).collect();
    if beside_senior_acid(d, &core) {
        return None;
    }
    let mut groups = Vec::new();
    for &(o, p) in sides {
        match d.neighbors(p).into_iter().find(|&r| r != o) {
            None => {}
            Some(r) if d.atoms[r].el == 6 && order(d, p, r) == 1 && !acyl_like(d, r) && !carbonic(d, r) => groups.push(group(d, p, r)?.0),
            Some(_) => return None,
        }
    }
    if groups.is_empty() {
        return None;
    }
    let cited = groups.iter().map(|g| cited_descriptors(g)).sum();
    let hydrogen = if groups.len() == 1 { " hydrogen" } else { "" };
    checked_class_name(d, format!("{}{hydrogen} carbonodiperoxoate", ester_words(groups).join(" ")), cited)
}

/// Esters of dicarbonic acid with another link between its halves (P-65.2.3.1.3): "dimethyl
/// 2-peroxydicarbonate", "ethyl methyl 2-thiodicarbonate".
pub(crate) fn dicarbonate_name(d: &Doc) -> Option<String> {
    if !plain(d) || crate::smallacids::off() {
        return None;
    }
    let ends: Vec<(usize, usize)> = (0..d.atoms.len())
        .filter(|&o| d.atoms[o].el == 8 && d.neighbors(o).len() == 2 && d.neighbors(o).iter().all(|&x| order(d, o, x) == 1))
        .filter_map(|o| {
            let nb = d.neighbors(o);
            let half = |c: usize, r: usize| carbonic(d, c) && d.atoms[r].el == 6 && !carbonic(d, r) && !acyl_like(d, r);
            if half(nb[0], nb[1]) { Some((o, nb[1])) } else { half(nb[1], nb[0]).then_some((o, nb[0])) }
        })
        .collect();
    if !(1..=2).contains(&ends.len()) {
        return None;
    }
    let groups: Vec<(String, Vec<usize>)> = ends.iter().map(|e| group(d, e.0, e.1)).collect::<Option<_>>()?;
    let kept: Vec<usize> = (0..d.atoms.len()).filter(|i| groups.iter().all(|g| !g.1.contains(i))).collect();
    if kept.len() > 9 || beside_senior_acid(d, &kept) {
        return None;
    }
    let acid = crate::iupac::polycarbonic_name(&part(d, &kept))?;
    let stem = acid.strip_suffix("ic acid").filter(|s| ["2-peroxydicarbon", "2-thiodicarbon", "2-selenodicarbon", "2-tellurodicarbon"].contains(s))?;
    let cited = groups.iter().map(|g| cited_descriptors(&g.0)).sum();
    let hydrogen = groups.len() == 1;
    let mut words = ester_words(groups.into_iter().map(|g| g.0).collect());
    if hydrogen {
        words.push("hydrogen".into());
    }
    checked_class_name(d, format!("{} {stem}ate", words.join(" ")), cited)
}

/// The structure of "OO-tert-butyl O-methyl carbonoperoxoate". Without letters both groups must
/// be alike, "dimethyl carbonoperoxoate".
fn carbonoperoxoate_structure(words: &str) -> Option<Doc> {
    let mut a = crate::formats::parse_smiles("OC(=O)OO").ok()?;
    // (The oxygen atom alone is the first atom, the outer one of the peroxy side the last.)
    let mut free = vec![("o", 0), ("oo", 4)];
    for w in words.split(' ') {
        let low = w.to_ascii_lowercase();
        let (list, rest) = ["o,oo-", "oo,o-", "oo-", "o-"].iter().find(|l| low.starts_with(**l)).map_or(("", w), |l| (*l, &w[l.len()..]));
        let at: Vec<&str> = if list.is_empty() { Vec::new() } else { list.trim_end_matches('-').split(',').collect() };
        if rest.eq_ignore_ascii_case("hydrogen") {
            continue;
        }
        let (k, g, o) = group_of_word(rest)?;
        let at = if at.is_empty() && k == 2 { vec!["o", "oo"] } else { at };
        if at.len() != k {
            return None;
        }
        for l in at {
            let (_, place) = free.remove(free.iter().position(|f| f.0 == l)?);
            graft(&mut a, place, &g, o)?;
        }
    }
    (free.len() < 2).then_some(())?;
    crate::formats::parse_smiles(&crate::formats::write_smiles(&a)).ok()
}

/// "tetraethyl silicate", "triethyl hydrogen silicate". Beside any acid or ester of carbon,
/// phosphorus, sulfur or boron the group is a prefix.
pub(crate) fn silicate_name(d: &Doc) -> Option<String> {
    if !plain(d) || crate::smallacids::off() {
        return None;
    }
    let ether = |s: usize, o: usize| matches!(d.atoms[o].el, 8 | 16 | 34 | 52) && order(d, s, o) == 1;
    let sites: Vec<usize> = (0..d.atoms.len()).filter(|&s| d.atoms[s].el == 14 && !atom_in_ring(d, s) && d.neighbors(s).len() == 4 && d.neighbors(s).iter().all(|&o| ether(s, o))).collect();
    let [s] = sites[..] else { return None };
    let other = |i: usize| i != s && (matches!(d.atoms[i].el, 5 | 14 | 15 | 32 | 33 | 50 | 51 | 82) || matches!(d.atoms[i].el, 16 | 34 | 52) && d.neighbors(i).iter().any(|&o| order(d, i, o) == 2));
    if (0..d.atoms.len()).any(other) || beside_senior_acid(d, &[s]) {
        return None;
    }
    let mut groups = Vec::new();
    let mut hydrogens = 0;
    let mut placed: Vec<(String, u8)> = Vec::new();
    let mut acid: Vec<u8> = Vec::new();
    for o in d.neighbors(s) {
        match d.neighbors(o).into_iter().find(|&r| r != s) {
            None => {
                hydrogens += 1;
                acid.push(d.atoms[o].el);
            }
            Some(r) if d.atoms[r].el == 6 && !acyl_like(d, r) => {
                groups.push(group(d, o, r)?.0);
                placed.push((groups[groups.len() - 1].clone(), d.atoms[o].el));
            }
            Some(_) => return None,
        }
    }
    if groups.is_empty() {
        return None;
    }
    let heavy: Vec<u8> = d.neighbors(s).into_iter().map(|o| d.atoms[o].el).filter(|e| *e != 8).collect();
    if !heavy.is_empty() {
        return thio_silicate_name(d, placed, acid, heavy);
    }
    let cited = groups.iter().map(|g| cited_descriptors(g)).sum();
    let mut words = ester_words(groups);
    words.extend(["", "hydrogen", "dihydrogen", "trihydrogen"].get(hydrogens).filter(|w| !w.is_empty()).map(|w| w.to_string()));
    checked_class_name(d, format!("{} silicate", words.join(" ")), cited)
}

/// The esters of silicic acid with sulfur, selenium or tellurium in place of oxygen, which
/// prefixes say (P-67.1.2.2): "O-ethyl S,S,S-trimethyl trithiosilicate", "tetramethyl
/// tetrathiosilicate". The letters tell the atoms apart where they are not all of one element.
fn thio_silicate_name(d: &Doc, placed: Vec<(String, u8)>, acid: Vec<u8>, heavy: Vec<u8>) -> Option<String> {
    let symbol = |e: u8| crate::elements::symbol(e);
    let marked = heavy.len() < 4 || heavy.iter().any(|e| *e != heavy[0]);
    let mut prefix = String::new();
    for (e, word) in [(34u8, "seleno"), (52, "telluro"), (16, "thio")] {
        let k = heavy.iter().filter(|x| **x == e).count();
        if k > 0 {
            prefix.push_str(&format!("{}{word}", crate::rules::MULT.get(k)?));
        }
    }
    let cited = placed.iter().map(|g| cited_descriptors(&g.0)).sum();
    let mut groups: Vec<(String, Vec<u8>)> = Vec::new();
    for (w, e) in placed {
        match groups.iter_mut().find(|g| g.0 == w) {
            Some(g) => g.1.push(e),
            None => groups.push((w, vec![e])),
        }
    }
    groups.sort_by(|a, b| crate::iupac::alpha_cmp(&a.0, &b.0));
    let mut words = Vec::new();
    for (w, mut on) in groups {
        on.sort_unstable();
        let word = ester_words(vec![w; on.len()]).join(" ");
        words.push(if marked { format!("{}-{word}", on.iter().map(|&e| symbol(e)).collect::<Vec<_>>().join(",")) } else { word });
    }
    if !acid.is_empty() {
        let word = ["", "hydrogen", "dihydrogen", "trihydrogen"].get(acid.len())?;
        let mut on = acid.clone();
        on.sort_unstable();
        words.push(if on.iter().any(|e| *e != 8) && marked { format!("{}-{word}", on.iter().map(|&e| symbol(e)).collect::<Vec<_>>().join(",")) } else { word.to_string() });
    }
    checked_class_name(d, format!("{} {prefix}silicate", words.join(" ")), cited)
}

/// The structure of such a name.
fn thio_silicate(words: &str, prefix: &str) -> Option<Doc> {
    let mut rest = prefix;
    let mut heavy: Vec<u8> = Vec::new();
    while !rest.is_empty() {
        let (e, k, len) = [(16u8, "thio"), (34, "seleno"), (52, "telluro")].iter().find_map(|(e, w)| (1..5).find_map(|k| rest.starts_with(&format!("{}{w}", crate::rules::MULT[k])).then(|| (*e, k, crate::rules::MULT[k].len() + w.len()))))?;
        heavy.extend(std::iter::repeat_n(e, k));
        rest = &rest[len..];
    }
    if heavy.is_empty() || heavy.len() > 4 {
        return None;
    }
    let mut a = crate::formats::parse_smiles("O[Si](O)(O)O").ok()?;
    let places: Vec<usize> = (0..a.atoms.len()).filter(|&o| a.atoms[o].el == 8).collect();
    for (i, &e) in heavy.iter().enumerate() {
        a.atoms[places[i]].el = e;
    }
    // Every word with the atoms its groups are on; without letters the atoms are all alike.
    let mut open = places.clone();
    let mut hydrogens = 0;
    for w in words.split(' ') {
        let (letters, word) = match w.split_once('-').filter(|(l, _)| l.split(',').all(|l| ["o", "s", "se", "te"].contains(&l))) {
            Some((l, r)) => (l.split(',').map(|l| match l { "o" => 8u8, "s" => 16, "se" => 34, _ => 52 }).collect::<Vec<_>>(), r),
            None => (Vec::new(), w),
        };
        if letters.is_empty() && heavy.len() < 4 && !word.ends_with("hydrogen") {
            return None;
        }
        if let Some(k) = ["hydrogen", "dihydrogen", "trihydrogen"].iter().position(|h| *h == word) {
            hydrogens += k + 1;
            continue;
        }
        let (k, g, o) = group_of_word(word)?;
        if !letters.is_empty() && letters.len() != k {
            return None;
        }
        for i in 0..k {
            let at = open.iter().position(|&p| letters.get(i).is_none_or(|e| a.atoms[p].el == *e))?;
            let at = open.remove(at);
            graft(&mut a, at, &g, o)?;
        }
    }
    if open.len() != hydrogens || open.len() == 4 {
        return None;
    }
    crate::formats::parse_smiles(&crate::formats::write_smiles(&a)).ok()
}

/// Esters of one carboxylic acid with two or more hydroxy groups on one silicon, germanium, tin
/// or lead atom (P-65.6.3.4.1): "dibutylstannanediyl diacetate", "silanetetrayl tetraacetate".
pub(crate) fn silanediyl_name(d: &Doc) -> Option<String> {
    if !plain(d) || crate::smallacids::off() {
        return None;
    }
    let centres: Vec<usize> = (0..d.atoms.len()).filter(|&s| matches!(d.atoms[s].el, 14 | 32 | 50 | 82 | 83)).collect();
    let [s] = centres[..] else { return None };
    // An acyloxy group of the centre: its oxygen atom and its carbon atom.
    let acyloxy = |o: usize| -> Option<(usize, usize)> {
        let c = d.neighbors(o).into_iter().find(|&c| c != s)?;
        let nb = d.neighbors(c);
        let acyl = d.atoms[o].el == 8 && order(d, s, o) == 1 && d.neighbors(o).len() == 2 && d.atoms[c].el == 6 && !atom_in_ring(d, c) && nb.iter().any(|&x| d.atoms[x].el == 8 && order(d, c, x) == 2);
        (acyl && nb.iter().all(|&x| x == o || order(d, c, x) == 2 || d.atoms[x].el == 6)).then_some((o, c))
    };
    let on: Vec<(usize, usize)> = d.neighbors(s).into_iter().filter_map(acyloxy).collect();
    if atom_in_ring(d, s) || on.len() < 2 || d.neighbors(s).iter().any(|&x| order(d, s, x) != 1 || !on.iter().any(|a| a.0 == x) && !matches!(d.atoms[x].el, 1 | 6 | 9 | 17 | 35 | 53)) {
        return None;
    }
    let mut acid: Option<String> = None;
    let mut core: Vec<usize> = (0..d.atoms.len()).collect();
    let mut inside = Vec::new();
    for &(o, c) in &on {
        // The acid with its hydroxy group: the acyl group's side and the oxygen atom.
        let (_, mut side) = sides_of(d, o, c)?;
        core.retain(|i| !side.contains(i));
        inside.extend([o, c]);
        side.push(o);
        side.sort_unstable();
        let n = name_part(d, &part(d, &side), &side)?;
        if acid.as_ref().is_some_and(|a| *a != n) {
            return None;
        }
        acid = Some(n);
    }
    let acid = acid.filter(|a| !a.contains(' ') || a.matches(' ').count() == 1 && a.ends_with(" acid"))?;
    inside.push(s);
    if beside_senior_acid(d, &inside) {
        return None;
    }
    let silanol = if core.len() == on.len() + 1 && d.atoms[s].el == 83 && on.len() == 3 {
        "bismuthanetriol".to_string()
    } else if core.len() == on.len() + 1 && on.len() == 4 {
        format!("{}etetrol", match d.atoms[s].el { 14 => "silan", 32 => "german", 50 => "stannan", _ => "plumban" })
    } else {
        name_part(d, &part(d, &core), &core)?
    };
    let group = [("etetrol", "etetrayl"), ("etriol", "etriyl"), ("ediol", "ediyl")].iter().find_map(|e| silanol.strip_suffix(e.0).map(|h| format!("{h}{}", e.1)))?;
    if group.contains(' ') || !["silane", "germane", "stannane", "plumbane", "bismuthane"].iter().any(|h| group.trim_end_matches("diyl").trim_end_matches("triyl").trim_end_matches("tetrayl").ends_with(h)) {
        return None;
    }
    let ate = format!("{}ate", acid.strip_suffix("ic acid")?);
    checked_class_name(d, format!("{group} {}", crate::salts::multiplied_anion(&ate, on.len())), on.len() * cited_descriptors(&acid) + cited_descriptors(&group))
}

/// Esters with the hydroxy groups of a chain of silicon, germanium, tin or lead atoms joined
/// directly or through chalcogen atoms (P-65.6.3.4.1, P-68.2.2): "pentamethyldisiloxanyl acetate",
/// "1,1,3,3-tetramethyldistannoxane-1,3-diyl dipropanoate".
pub(crate) fn chain_hydride_ester_name(d: &Doc) -> Option<String> {
    if !plain(d) || crate::smallacids::off() {
        return None;
    }
    let metal = |i: usize| matches!(d.atoms[i].el, 14 | 32 | 50 | 82) && !atom_in_ring(d, i);
    // An acyloxy group: its oxygen atom and the carbon or sulfur atom of the acid.
    let acyloxy = |s: usize, o: usize| -> Option<(usize, usize, usize)> {
        let c = d.neighbors(o).into_iter().find(|&c| c != s)?;
        let nb = d.neighbors(c);
        let oxo = nb.iter().filter(|&&x| d.atoms[x].el == 8 && order(d, c, x) == 2).count();
        let single = d.atoms[o].el == 8 && order(d, s, o) == 1 && d.neighbors(o).len() == 2 && order(d, o, c) == 1;
        let acid = match d.atoms[c].el {
            6 => oxo == 1 && !atom_in_ring(d, c),
            16 => oxo == 2 && nb.len() == 4,
            _ => false,
        };
        (single && acid && nb.iter().all(|&x| x == o || order(d, c, x) == 2 || d.atoms[x].el == 6)).then_some((s, o, c))
    };
    let on: Vec<(usize, usize, usize)> = (0..d.atoms.len()).filter(|&s| metal(s)).flat_map(|s| d.neighbors(s).into_iter().filter_map(|o| acyloxy(s, o)).collect::<Vec<_>>()).collect();
    let &(first, ..) = on.first()?;
    // The chain they are on.
    let (mut chain, mut inside) = (vec![first], vec![first]);
    let mut at = 0;
    while at < chain.len() {
        let s = chain[at];
        at += 1;
        for x in d.neighbors(s) {
            let bridge = matches!(d.atoms[x].el, 8 | 16 | 34 | 52) && d.neighbors(x).len() == 2;
            let next = if d.atoms[x].el == d.atoms[s].el { Some(x) } else if bridge { d.neighbors(x).into_iter().find(|&y| y != s && d.atoms[y].el == d.atoms[s].el) } else { None };
            if let Some(y) = next.filter(|y| metal(*y) && !chain.contains(y)) {
                chain.push(y);
                inside.extend([x, y]);
            }
        }
    }
    if chain.len() < 2 || !on.iter().all(|x| chain.contains(&x.0)) {
        return None;
    }
    let mut core: Vec<usize> = (0..d.atoms.len()).collect();
    let mut acids: Vec<(String, usize)> = Vec::new();
    let mut cited = 0;
    for &(_, o, c) in &on {
        let (_, mut side) = sides_of(d, o, c)?;
        core.retain(|i| !side.contains(i));
        inside.extend([o, c]);
        side.push(o);
        side.sort_unstable();
        let n = name_part(d, &part(d, &side), &side)?;
        let n = Some(n).filter(|a| a.matches(' ').count() == 1 && a.ends_with("ic acid"))?;
        cited += cited_descriptors(&n);
        match acids.iter_mut().find(|a| a.0 == n) {
            Some(a) => a.1 += 1,
            None => acids.push((n, 1)),
        }
    }
    inside.sort_unstable();
    inside.dedup();
    if beside_senior_acid(d, &inside) {
        return None;
    }
    let group = if let [(s, o, _)] = on[..] {
        crate::thiocarbonic::group_name(d, o, s)?
    } else {
        let (ol, yl) = [("diol", "diyl"), ("triol", "triyl"), ("tetrol", "tetrayl")].get(on.len() - 2)?;
        let silanol = name_part(d, &part(d, &core), &core)?;
        format!("{}{yl}", silanol.strip_suffix(ol).filter(|h| !h.contains(' ') && h.ends_with('-'))?)
    };
    acids.sort_by(|a, b| crate::iupac::alpha_cmp(&a.0, &b.0));
    let words: Option<Vec<String>> = acids.iter().map(|(n, k)| Some(crate::salts::multiplied_anion(&format!("{}ate", n.strip_suffix("ic acid")?), *k))).collect();
    checked_class_name(d, format!("{group} {}", words?.join(" ")), cited + cited_descriptors(&group))
}

/// The structure of "dibutylstannanediyl diacetate": the acid on each hydroxy group of
/// "dibutylstannanediol".
fn silanediyl_structure(group: &str, anions: &str) -> Option<Doc> {
    let (head, k, ol) = [("etetrayl", 4, "etetrol"), ("etriyl", 3, "etriol"), ("ediyl", 2, "ediol")].into_iter().find_map(|e| group.strip_suffix(e.0).map(|h| (h, e.1, e.2)))?;
    // (Iodine as well, "phenyl-λ³-iodanediyl diacetate", though its acyloxy groups are prefixes in
    // the preferred name.)
    let hydride = ["silan", "german", "stannan", "plumban", "iodan", "bismuthan"].into_iter().zip(["[Si]", "[Ge]", "[Sn]", "[Pb]", "[I]", "[Bi]"]).find(|w| head.ends_with(w.0))?;
    let (times, ate) = crate::salts::counted_anion(anions)?;
    if times as usize != k {
        return None;
    }
    let bare = head == hydride.0 && !crate::smallacids::off() && k == 3 && head == "bismuthan";
    let mut a = if bare { crate::formats::parse_smiles("O[Bi](O)O").ok()? } else if head == hydride.0 && k == 4 { crate::formats::parse_smiles(&format!("O{}(O)(O)O", hydride.1)).ok()? } else { crate::names::name_to_structure(&format!("{head}{ol}"))? };
    let acid = crate::names::name_to_structure(&format!("{}ic acid", ate.strip_suffix("ate")?))?;
    let hydroxy: Vec<usize> = (0..acid.atoms.len())
        .filter(|&o| acid.atoms[o].el == 8 && acid.neighbors(o).len() == 1)
        .filter(|&o| {
            let c = acid.neighbors(o)[0];
            acid.atoms[c].el == 6 && order(&acid, c, o) == 1 && acid.neighbors(c).iter().any(|&x| acid.atoms[x].el == 8 && order(&acid, c, x) == 2)
        })
        .collect();
    let [o] = hydroxy[..] else { return None };
    let places: Vec<usize> = (0..a.atoms.len()).filter(|&x| a.atoms[x].el == 8 && a.neighbors(x).len() == 1 && matches!(a.atoms[a.neighbors(x)[0]].el, 14 | 32 | 50 | 82 | 53 | 83)).collect();
    if places.len() != k {
        return None;
    }
    for at in places {
        graft(&mut a, at, &acid, o)?;
    }
    crate::formats::parse_smiles(&crate::formats::write_smiles(&a)).ok()
}

/// The group of one word of an ester's name, how many of it the word says, and the oxygen atom
/// it is on: read as an ester of phosphoric acid, which the reader knows with every group.
fn group_of_word(word: &str) -> Option<(usize, Doc, usize)> {
    let one = |g: &str| -> Option<(Doc, usize)> {
        let d = crate::names::name_to_structure(&format!("{g} dihydrogen phosphate"))?;
        let ps: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].el == 15).collect();
        let [p] = ps[..] else { return None };
        let on: Vec<usize> = d.neighbors(p).into_iter().filter(|&o| d.neighbors(o).len() == 2).collect();
        let [o] = on[..] else { return None };
        let r = d.neighbors(o).into_iter().find(|&r| r != p)?;
        (d.fragments().len() == 1 && matches!(d.atoms[r].el, 6 | 14 | 32 | 50 | 82)).then_some((d, o))
    };
    if let Some((d, o)) = one(word) {
        return Some((1, d, o));
    }
    for (times, k) in [("di", 2), ("tri", 3), ("tetra", 4), ("bis", 2), ("tris", 3), ("tetrakis", 4)] {
        let Some(rest) = word.strip_prefix(times) else { continue };
        let inner = [('(', ')'), ('[', ']'), ('{', '}')].iter().find_map(|m| rest.strip_prefix(m.0)?.strip_suffix(m.1));
        if times.ends_with('s') && inner.is_none() {
            continue;
        }
        if let Some((d, o)) = one(inner.unwrap_or(rest.trim_start_matches('-'))) {
            return Some((k, d, o));
        }
    }
    None
}

/// Puts the group on the oxygen atom `o` of `g` onto the oxygen atom `at` of `a` instead.
fn graft(a: &mut Doc, at: usize, g: &Doc, o: usize) -> Option<()> {
    let r = g.neighbors(o).into_iter().find(|&r| g.atoms[r].el != 15)?;
    let (_, side) = sides_of(g, o, r)?;
    let base = a.atoms.len();
    // (The atoms keep their places about that oxygen atom, and so their configurations.)
    a.merge(&part(g, &side), a.atoms[at].pos - g.atoms[o].pos);
    let mut bond = g.bonds[g.find_bond(o, r)?].clone();
    let new = base + side.iter().position(|&i| i == r)?;
    (bond.a, bond.b) = if bond.a == r { (new, at) } else { (at, new) };
    a.bonds.push(bond);
    Some(())
}

/// The structure of such a name.
pub(crate) fn structure(name: &str) -> Option<Doc> {
    let (words, acid) = name.rsplit_once(' ')?;
    if !words.contains(' ') && ["ediyl", "etriyl", "etetrayl"].iter().any(|e| words.ends_with(e)) {
        return silanediyl_structure(words, acid);
    }
    // "trimethylsilyl nitrate": the esters of nitric and nitrous acid with a silyl group.
    if let Some((_, smi)) = [("nitrate", "O[N+](=O)[O-]"), ("nitrite", "ON=O")].iter().find(|n| n.0 == acid) {
        if words.contains(' ') || !["silyl", "germyl", "stannyl", "plumbyl"].iter().any(|e| words.ends_with(e)) {
            return None;
        }
        let (1, g, o) = group_of_word(words)? else { return None };
        let mut a = crate::formats::parse_smiles(smi).ok()?;
        graft(&mut a, 0, &g, o)?;
        return crate::formats::parse_smiles(&crate::formats::write_smiles(&a)).ok();
    }
    if acid == "carbonoperoxoate" {
        return carbonoperoxoate_structure(words);
    }
    if let Some(prefix) = acid.strip_suffix("silicate").filter(|p| ["thio", "seleno", "telluro"].iter().any(|w| p.ends_with(w))) {
        return thio_silicate(words, prefix);
    }
    let dicarbonate = acid.starts_with("2-") && acid.ends_with("dicarbonate");
    if !(acid.ends_with("silicate") || acid.ends_with("peroxoate") || dicarbonate) {
        return None;
    }
    let silicate = matches!(acid, "silicate" | "orthosilicate");
    let mut a = if dicarbonate {
        crate::iupac::polycarbonic_structure(&format!("{}ic acid", acid.strip_suffix("ate")?))?
    } else if silicate { crate::formats::parse_smiles("O[Si](O)(O)O").ok()? } else { crate::names::name_to_structure(&format!("{}peroxoic acid", acid.strip_suffix("peroxoate")?))? };
    // The oxygen atoms of the acid that carry the groups.
    let peroxy = |o: usize| {
        let near = a.neighbors(o).first().copied().filter(|&i| a.atoms[i].el == 8);
        near.is_some_and(|i| a.neighbors(i).iter().any(|&c| a.atoms[c].el == 6 && a.neighbors(c).iter().any(|&x| a.atoms[x].el == 8 && order(&a, c, x) == 2)))
    };
    let places: Vec<usize> = (0..a.atoms.len()).filter(|&o| a.atoms[o].el == 8 && a.neighbors(o).len() == 1 && (silicate || peroxy(o) || dicarbonate && order(&a, o, a.neighbors(o)[0]) == 1)).collect();
    let mut groups: Vec<(Doc, usize)> = Vec::new();
    let mut hydrogens = 0;
    let mut kinds = 0;
    for w in words.split(' ') {
        // ("OO-tert-butyl OO-ethyl carbonodiperoxoate".)
        let w = if acid == "carbonodiperoxoate" { w.strip_prefix("OO-").or_else(|| w.strip_prefix("oo-")).unwrap_or(w) } else { w };
        match w {
            "hydrogen" => hydrogens += 1,
            "dihydrogen" => hydrogens += 2,
            "trihydrogen" => hydrogens += 3,
            _ => {
                let (k, g, o) = group_of_word(w)?;
                kinds += 1;
                groups.extend(std::iter::repeat_n((g, o), k));
            }
        }
    }
    // (Unlike groups on a dibasic peroxy acid could be either way round, but not on the two like
    // places of carbonodiperoxoic acid.)
    // (A hydroperoxy group of a prefix is none of the ending's: "4-(2-hydroperoxy-2-
    // oxoethyl)benzene-1-carboperoxoate" has one place for a group.)
    let said = acid.strip_suffix("peroxoate").map(|h| h.strip_suffix("carbo").unwrap_or(h)).map(|h| [("di", 2), ("tri", 3), ("tetra", 4)].iter().find(|m| h.ends_with(m.0)).map_or(1, |m| m.1));
    if said.is_some_and(|n| n != places.len()) && acid != "carbonodiperoxoate" && !crate::smallacids::off() {
        return None;
    }
    if groups.is_empty() || groups.len() + hydrogens != places.len() || !(silicate || dicarbonate || acid == "carbonodiperoxoate") && (kinds > 1 || hydrogens > 0) {
        return None;
    }
    for ((g, o), &at) in groups.iter().zip(&places) {
        graft(&mut a, at, g, *o)?;
    }
    crate::formats::parse_smiles(&crate::formats::write_smiles(&a)).ok()
}

#[cfg(test)]
mod tests {
    fn name(smi: &str) -> String {
        crate::names::structure_names(&crate::formats::parse_smiles(smi).unwrap()).0.unwrap_or_default()
    }

    #[test]
    fn esters_of_silanols() {
        for (smi, want) in [
            ("CC(=O)O[Sn](C)(C)OC(C)=O", "dimethylstannanediyl diacetate"),
            ("CCC(=O)O[Si](C)(OC(=O)CC)OC(=O)CC", "methylsilanetriyl tripropanoate"),
            ("CC(=O)O[Pb](OC(C)=O)(OC(C)=O)OC(C)=O", "plumbanetetrayl tetraacetate"),
            ("CCCC[Sn](CCCC)(OC(=O)CCl)OC(=O)CCl", "dibutylstannanediyl bis(chloroacetate)"),
            ("CC(C)[Si](C(C)C)(C(C)C)O[N+](=O)[O-]", "tri(propan-2-yl)silyl nitrate"),
        ] {
            assert_eq!(name(smi), want, "{smi}");
            let back = crate::names::name_to_structure(want).unwrap_or_else(|| panic!("{want} is not read"));
            assert_eq!(crate::names::structure_names(&back).0.as_deref(), Some(want), "{want} read back");
        }
    }

    #[test]
    fn esters_of_peroxy_carbonic_acids() {
        for (smi, want) in [
            ("CC(C)(C)OOC(=O)OCC", "OO-tert-butyl O-ethyl carbonoperoxoate"),
            ("COOC(=O)OC", "O,OO-dimethyl carbonoperoxoate"),
            ("CC(C)(C)OOC(=O)OC(C)CC", "O-(butan-2-yl) OO-tert-butyl carbonoperoxoate"),
            ("OOC(=O)OCC", "O-ethyl OO-hydrogen carbonoperoxoate"),
            ("CCOOC(=O)O", "OO-ethyl hydrogen carbonoperoxoate"),
            ("CCOC(=O)OOC(=O)OCC", "diethyl 2-peroxydicarbonate"),
            ("CCOC(=O)OOC(=O)OC", "ethyl methyl 2-peroxydicarbonate"),
            ("CC(C)(C)OC(=O)SC(=O)OC(C)(C)C", "di-tert-butyl 2-thiodicarbonate"),
        ] {
            assert_eq!(name(smi), want, "{smi}");
            let back = crate::names::name_to_structure(want).unwrap_or_else(|| panic!("{want} is not read"));
            assert_eq!(crate::names::structure_names(&back).0.as_deref(), Some(want), "{want} read back");
        }
    }

    #[test]
    fn esters_of_peroxy_and_silicic_acids() {
        for (smi, want) in [
            ("CC(C)(C)OOC(=O)c1ccccc1Cl", "tert-butyl 2-chlorobenzene-1-carboperoxoate"),
            ("COOC(=O)CCC", "methyl butaneperoxoate"),
            ("CC(C)(C)OOC(=O)CC(=O)OOC(C)(C)C", "di-tert-butyl propanediperoxoate"),
            ("CC(C)OOC(=O)c1cccc(c1)C(=O)OOC(C)C", "di(propan-2-yl) benzene-1,3-dicarboperoxoate"),
            ("CCOOC(=O)N1CCCC1", "ethyl pyrrolidine-1-carboperoxoate"),
            ("CC(C)(C)OOC(=O)C[C@H](C)Cl", "tert-butyl (3S)-3-chlorobutaneperoxoate"),
            ("C[C@@H](CC)OOC(=O)C", "(2S)-butan-2-yl ethaneperoxoate"),
            // Beside a carboxylic acid or its ester the group is a prefix.
            ("CC(C)(C)OOC(=O)CCC(=O)O", "4-(tert-butylperoxy)-4-oxobutanoic acid"),
            ("CCCO[Si](OCCC)(OCCC)OCCC", "tetrapropyl silicate"),
            ("CO[Si](OC)(OC)OCC", "ethyl trimethyl silicate"),
            ("CCO[Si](O)(OCC)OCC", "triethyl hydrogen silicate"),
            ("CCC(C)O[Si](OC(C)CC)(OC(C)CC)OC(C)CC", "tetra(butan-2-yl) silicate"),
        ] {
            assert_eq!(name(smi), want, "{smi}");
            let back = crate::names::name_to_structure(want).unwrap_or_else(|| panic!("{want} is not read"));
            assert_eq!(crate::names::structure_names(&back).0.as_deref(), Some(want), "{want} read back");
        }
    }
}
