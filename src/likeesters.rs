//! Esters of several groups of one kind, of an acid of sulfur, selenium or tellurium or of a
//! thio, imidic, hydrazonic or peroxy acid, that no one parent holds (P-15.3, P-44.1,
//! P-65.6.3.3.7). Where the parts are alike the acid has a multiplied name, "O,O′-dimethyl
//! 3,3′-oxydi(propanethioate)", "dimethyl 4,4′-oxydi(benzene-1-sulfonate)"; where they are not, the
//! senior one ends the name and the others are prefixes, "O-methyl
//! 4-(2-methoxy-2-sulfanylideneethyl)benzene-1-carbothioate". (Esters of carboxylic acids are
//! named in `iupac`.)

use std::collections::HashSet;

use crate::doc::Doc;
use crate::iupac::{UNIT_MARKS, acid_standing, alpha_cmp, atom_in_ring, orders_of, without_descriptors, beside_senior_acid, checked_class_name, cited_descriptors, ester_words, has_own_charge, name_part, names_a_unit, nest_enclosures, sides_of, with_senior_part, CARBONIC};
use crate::thiocarbonic::{after_letter, group_name, order};

const CHALC: [u8; 4] = [8, 16, 34, 52];

/// An ester group: the atom of the acid group, the atom that the alcohol's group is on, and the
/// first atom of that group.
struct Site {
    c: usize,
    y: usize,
    r: usize,
}

fn site_at(d: &Doc, c: usize) -> Option<Site> {
    if d.atoms[c].charge != 0 || atom_in_ring(d, c) || acid_standing(d, c).is_none_or(|s| s >= CARBONIC) {
        return None;
    }
    let chalcogen = |a: usize| CHALC.contains(&d.atoms[a].el) && d.atoms[a].charge == 0;
    let on: Vec<usize> = d.neighbors(c).into_iter().filter(|&y| chalcogen(y) && order(d, c, y) == 1).collect();
    let [y] = on[..] else { return None };
    let beyond = |a: usize, from: usize| match d.neighbors(a).into_iter().filter(|&z| z != from).collect::<Vec<_>>()[..] {
        [z] if order(d, a, z) == 1 => Some(z),
        _ => None,
    };
    // (Of a peroxy acid the second of the two atoms.)
    let next = beyond(y, c)?;
    let peroxy = chalcogen(next);
    let (y, r) = if peroxy { (next, beyond(next, y)?) } else { (y, next) };
    // An ester of a carboxylic acid is none of these, and an acyl group makes an anhydride.
    let oxo = d.neighbors(c).iter().all(|&x| !CHALC.contains(&d.atoms[x].el) || d.atoms[x].el == 8) && d.neighbors(c).iter().any(|&x| d.atoms[x].el == 8 && order(d, c, x) == 2);
    if d.atoms[c].el == 6 && oxo && !peroxy {
        return None;
    }
    let acyl = !atom_in_ring(d, r) && d.neighbors(r).iter().any(|&z| d.atoms[z].el != 6 && order(d, r, z) > 1);
    (matches!(d.atoms[r].el, 6 | 14) && d.atoms[r].charge == 0 && !acyl).then_some(Site { c, y, r })
}

/// The groups of an ester, like ones together, each with the letter of the atom it is on and the
/// mark of its unit of the acid: "O,O-dimethyl", "S-ethyl S′-methyl".
fn lettered(groups: &[String], letter: &str, units: &[usize]) -> Vec<String> {
    if letter.is_empty() {
        return ester_words(groups.to_vec());
    }
    let mut kinds: Vec<String> = groups.to_vec();
    kinds.sort();
    kinds.dedup();
    let word = |g: String| {
        let of: Vec<String> = groups.iter().zip(units).filter(|(x, _)| **x == g).map(|(_, u)| format!("{letter}{}", UNIT_MARKS.get(*u).unwrap_or(&""))).collect();
        after_letter(&of.join(","), &ester_words(vec![g; of.len()]).join(" "))
    };
    ester_words(kinds).into_iter().map(word).collect()
}

pub(crate) fn name(d: &Doc) -> Option<String> {
    if crate::smallacids::off() || d.fragments().len() != 1 || d.atoms.len() > 150 || has_own_charge(d) || names_a_unit() || d.atoms.iter().any(|a| a.isotope != 0 || a.radical != 0) {
        return None;
    }
    let mut sites: Vec<Site> = (0..d.atoms.len()).filter_map(|c| site_at(d, c)).collect();
    let best = sites.iter().filter_map(|s| acid_standing(d, s.c)).min()?;
    sites.retain(|s| acid_standing(d, s.c) == Some(best));
    let core: Vec<usize> = sites.iter().flat_map(|s| d.neighbors(s.c).into_iter().filter(|&x| d.atoms[x].el != 6).chain([s.c, s.y])).collect();
    if !(2..=6).contains(&sites.len()) || beside_senior_acid(d, &core) {
        return None;
    }
    let with = |these: &[usize]| -> Option<(String, Doc)> {
        let mut gone: HashSet<usize> = HashSet::new();
        let mut groups: Vec<String> = Vec::new();
        for s in sites.iter().filter(|s| these.contains(&s.c)) {
            let (_, side) = sides_of(d, s.y, s.r)?;
            if side.iter().any(|i| gone.contains(i)) || sites.iter().any(|t| side.contains(&t.c)) {
                return None;
            }
            groups.push(group_name(d, s.y, s.r)?);
            gone.extend(side);
        }
        let mut acid = d.clone();
        acid.remove_atoms(&gone);
        let kept: Vec<usize> = (0..d.atoms.len()).filter(|i| !gone.contains(i)).collect();
        let name = name_part(d, &acid, &kept)?;
        // ("…di(propanethioic S-acid)": the unit in marks.)
        let bare = name.trim_end_matches([')', ']', '}']);
        let (stem, letter) = ["O", "S", "Se", "Te"].iter().find_map(|l| bare.strip_suffix(&format!("ic {l}-acid")).map(|s| (s, *l))).or_else(|| bare.strip_suffix("ic acid").map(|s| (s, "")))?;
        let cited = cited_descriptors(&name) + groups.iter().map(|g| cited_descriptors(g)).sum::<usize>();
        // The letters of a multiplied acid have the marks of its units, "S,S′-dimethyl
        // 4,4′-oxydi(benzene-1-carbothioate)" (as in P-67.1.3.2), the lowest for the group cited first.
        let count = match letter {
            "" => 1,
            _ => crate::multiplic::read_with_units(&without_descriptors(&name)).map_or(1, |(_, of)| of.into_iter().flatten().collect::<HashSet<usize>>().len().max(1)),
        };
        if groups.len() % count != 0 {
            return None;
        }
        let each = groups.len() / count;
        let units: Vec<usize> = (0..groups.len()).map(|k| if count > 1 { k / each } else { 0 }).collect();
        groups.sort_by(|a, b| alpha_cmp(a, b));
        let orders = if count > 1 { orders_of(&groups) } else { vec![groups] };
        let text = orders.into_iter().find_map(|g| checked_class_name(d, nest_enclosures(&format!("{} {stem}ate{}", lettered(&g, letter, &units).join(" "), &name[bare.len()..])), cited))?;
        Some((text, acid))
    };
    let all: Vec<usize> = sites.iter().map(|s| s.c).collect();
    with(&all).map(|x| x.0).or_else(|| with_senior_part(&all, &with))
}

/// The ester of nitric or nitrous acid (`word`) with the senior of several unlike alcohols, the
/// others being prefixes: "4-[(nitrooxy)methyl]phenyl nitrate". `oxygens` are the atoms between the
/// acids and the alcohols' groups. The alcohol's group is named as that of its acetate.
pub(crate) fn nitrate(d: &Doc, oxygens: &[usize], word: &str) -> Option<String> {
    let with = |these: &[usize]| -> Option<(String, Doc)> {
        let [o] = these else { return None };
        let n = d.neighbors(*o).into_iter().find(|&n| d.atoms[n].el == 7)?;
        let own: Vec<usize> = d.neighbors(n).into_iter().filter(|x| x != o).collect();
        let kept: Vec<usize> = (0..d.atoms.len()).filter(|i| *i != n && !own.contains(i)).collect();
        let alcohol = d.extract(&crate::doc::Selection { atoms: kept.iter().copied().collect(), ..Default::default() });
        // (The acetyl group after the atoms that the part has of the whole.)
        let mut acetate = alcohol.clone();
        let at = kept.iter().position(|i| i == o)?;
        let c = crate::readusual::attach(&mut acetate, at, 6, 1);
        crate::readusual::attach(&mut acetate, c, 8, 2);
        crate::readusual::attach(&mut acetate, c, 6, 1);
        let said = name_part(d, &acetate, &kept)?;
        let group = said.strip_suffix(" acetate").filter(|g| !g.contains(' '))?;
        Some((checked_class_name(d, format!("{group} {word}"), cited_descriptors(group))?, alcohol))
    };
    with_senior_part(oxygens, &with)
}
