//! Esters of one dithiol or polythiol with as many molecules of a thio acid, and of other
//! polyols and polythiols with acids that have atoms of chalcogens in place of oxygen
//! (P-65.6.3.3.3): "S,S′-(propane-1,3-diyl) bis(ethanethioate)", "ethane-1,2-diyl
//! bis[propane(dithioate)]", "S,S′-(ethane-1,2-diyl) di(methanesulfonothioate)",
//! "S,S′-(ethane-1,2-diyl) ethanethioate propanethioate". Those of nitric and nitrous acid are here
//! as well (P-67.1.3.2): "propane-1,3-diyl dinitrate".
//!
//! The group is named by the esters of carboxylic acids it would have, and each acid by its
//! methyl ester.

use crate::doc::{Doc, Selection, Stereo};
use crate::formats;
use crate::iupac::{alpha_cmp, name_part, sides_of};
use crate::phosphorus::{bare, split_words};
use crate::salts::{counted_anion, multiplied_anion};
use crate::thiocarbonic::{after_letter, checked, order, primed};

/// An ester group: the centre of the acid, the atom or the two atoms of chalcogens after it, and
/// the atom of the alcohol.
#[derive(Clone, Copy)]
struct End {
    c: usize,
    x: usize,
    y: Option<usize>,
    r: usize,
}

fn chalcogen(el: u8) -> bool {
    matches!(el, 8 | 16 | 34 | 52)
}

/// Whether an atom is the nitrogen atom of an ester of nitric or nitrous acid: –O–NO₂, –S–NO.
fn of_nitrogen(d: &Doc, c: usize) -> bool {
    let nb = d.neighbors(c);
    let single = |want: i8| nb.iter().filter(|&&t| order(d, c, t) == 1 && d.atoms[t].charge == want && chalcogen(d.atoms[t].el) && (want == 0 || d.neighbors(t).len() == 1)).count();
    let double = nb.iter().filter(|&&t| order(d, c, t) == 2 && d.atoms[t].el == 8 && d.neighbors(t).len() == 1).count();
    d.atoms[c].el == 7 && d.atoms[c].label.is_none() && double == 1 && single(0) == 1 && match d.atoms[c].charge {
        0 => nb.len() == 2,
        1 => nb.len() == 3 && single(-1) == 1,
        _ => false,
    }
}

/// Whether an atom is the centre of an acid: R–C(=X)–, R₂N–C(=X)–, R–S(=O)₂–, with the atom `x`
/// of the ester group on it.
fn is_acyl(d: &Doc, c: usize, x: usize) -> bool {
    if of_nitrogen(d, c) {
        return true;
    }
    let nb = d.neighbors(c);
    if d.atoms[c].charge != 0 || d.atoms[c].label.is_some() || crate::iupac::atom_in_ring(d, c) {
        return false;
    }
    let double: Vec<usize> = nb.iter().copied().filter(|&t| order(d, c, t) == 2).collect();
    let rest: Vec<usize> = nb.iter().copied().filter(|&t| t != x && order(d, c, t) == 1).collect();
    match d.atoms[c].el {
        6 => matches!(double[..], [t] if d.atoms[t].charge == 0 && (chalcogen(d.atoms[t].el) && d.neighbors(t).len() == 1 || d.atoms[t].el == 7)) && nb.iter().all(|&t| order(d, c, t) < 3) && rest.len() < 2 && rest.iter().all(|&t| matches!(d.atoms[t].el, 6 | 7)),
        16 | 34 | 52 => (1..=2).contains(&double.len()) && double.iter().all(|&t| d.atoms[t].el == 8 && d.neighbors(t).len() == 1) && matches!(rest[..], [t] if d.atoms[t].el == 6),
        _ => false,
    }
}

/// The ester groups of acids that have another atom than oxygen, or two atoms in a row.
fn ends(d: &Doc) -> Vec<End> {
    let mut out = Vec::new();
    for x in 0..d.atoms.len() {
        let plain = |i: usize| chalcogen(d.atoms[i].el) && d.atoms[i].charge == 0 && d.atoms[i].label.is_none() && d.neighbors(i).len() == 2 && d.neighbors(i).into_iter().all(|j| order(d, i, j) == 1);
        if !plain(x) {
            continue;
        }
        for c in d.neighbors(x) {
            let Some(next) = d.neighbors(x).into_iter().find(|&n| n != c) else { continue };
            if !is_acyl(d, c, x) {
                continue;
            }
            let (y, r) = if plain(next) { (Some(next), d.neighbors(next).into_iter().find(|&n| n != x).unwrap_or(x)) } else { (None, next) };
            let usual = d.atoms[x].el == 8 && y.is_none() && d.atoms[c].el != 7 && d.neighbors(c).into_iter().all(|t| order(d, c, t) != 2 || d.atoms[t].el == 8);
            if !usual && d.atoms[r].el == 6 && !is_acyl(d, r, y.unwrap_or(x)) && !d.neighbors(r).into_iter().any(|t| order(d, r, t) == 3) {
                out.push(End { c, x, y, r });
            }
        }
    }
    out
}

/// The place of an acid among the others: carboxylic acids, then those of sulfur, then carbamic
/// acid, then those of nitrogen (P-41).
fn class(d: &Doc, c: usize) -> usize {
    match d.atoms[c].el {
        6 if crate::iupac::acid_standing(d, c).is_some_and(|k| k < crate::iupac::CARBONIC) => 0,
        6 if d.neighbors(c).into_iter().any(|y| d.atoms[y].el == 7 && order(d, c, y) == 1) => 3,
        6 => 0,
        7 => 4,
        _ => 1,
    }
}

/// Whether an ester of a senior acid is there, one with its oxygen atoms among them, which makes
/// the thio ester a prefix.
fn beside_senior(d: &Doc, e: &End) -> bool {
    (0..d.atoms.len()).any(|x| {
        let nb = d.neighbors(x);
        chalcogen(d.atoms[x].el) && nb.len() == 2 && d.atoms[x].charge == 0 && nb.iter().any(|&c| {
            let usual = d.atoms[x].el == 8 && d.atoms[c].el != 7 && d.neighbors(c).into_iter().all(|t| order(d, c, t) != 2 || d.atoms[t].el == 8);
            order(d, c, x) == 1 && is_acyl(d, c, x) && (class(d, c) < class(d, e.c) || usual && class(d, c) == class(d, e.c) && e.y.is_none())
        })
    })
}

/// Carboxylic acids that stand in for the acids, in the order of the alphabet: the number of
/// carbon atoms behind the centre, and the word.
const ACIDS: [(usize, &str); 5] = [(1, "acetate"), (3, "butanoate"), (5, "hexanoate"), (4, "pentanoate"), (2, "propanoate")];

/// The structure with these acids in place of those of the ester groups, without the atoms of the
/// acids, and which atoms of the drawing it has.
fn with_acids(d: &Doc, ends: &[(End, usize, Vec<usize>)]) -> Option<(Doc, Vec<usize>)> {
    let mut u = d.clone();
    let mut gone: std::collections::HashSet<usize> = std::collections::HashSet::new();
    for (e, chain, acid) in ends {
        gone.extend(acid.iter().copied().filter(|&a| a != e.c && a != e.x));
        gone.extend(e.y);
        u.atoms[e.x].el = 8;
        for b in 0..u.bonds.len() {
            if (u.bonds[b].a == e.c || u.bonds[b].b == e.c) && u.bonds[b].stereo != Stereo::None {
                u.bonds[b].stereo = Stereo::None;
            }
        }
        u.atoms[e.c].el = 6;
        u.atoms[e.c].charge = 0;
        u.atoms[e.c].hydrogens = None;
        if e.y.is_some() {
            u.add_bond(e.x, e.r, 1, Stereo::None)?;
        }
        let (at, from) = (d.atoms[e.c].pos, d.atoms[e.x].pos);
        let step = at - from;
        let side = egui::vec2(-step.y, step.x);
        let o = u.add_atom(at + side, 8);
        u.add_bond(e.c, o, 2, Stereo::None)?;
        let mut last = e.c;
        for k in 0..*chain {
            let a = u.add_atom(at + step * (k as f32 + 1.0) - side * 0.3, 6);
            u.add_bond(last, a, 1, Stereo::None)?;
            last = a;
        }
    }
    let n = d.atoms.len();
    u.remove_atoms(&gone);
    Some((u, (0..n).filter(|i| !gone.contains(i)).collect()))
}

/// The name of such an ester.
pub(crate) fn name(d: &Doc) -> Option<String> {
    if d.atoms.len() > 200 || crate::smallacids::off() || crate::iupac::names_a_unit() || crate::iupac::p8() || d.fragments().len() != 1 || d.atoms.iter().any(|a| a.isotope != 0 || a.radical != 0) {
        return None;
    }
    let all = ends(d);
    let k = all.len();
    // (The senior one of them decides, whichever the drawing has first.)
    let senior = all.iter().min_by_key(|e| class(d, e.c))?;
    if !(2..=8).contains(&k) || beside_senior(d, senior) {
        return None;
    }
    // (Nitrates beside an ester of an acid of phosphorus, boron or sulfur are groups.)
    let of_other = |a: usize| matches!(d.atoms[a].el, 5 | 15 | 16 | 33 | 34 | 51) && d.neighbors(a).into_iter().filter(|&y| chalcogen(d.atoms[y].el) && order(d, a, y) == 1).count() > 0;
    if d.atoms[all[0].c].el == 7 && (0..d.atoms.len()).any(|a| of_other(a) && all.iter().all(|e| e.x != a && e.y != Some(a))) {
        return None;
    }
    // All of one kind, and each acid by itself on the one group.
    let kind = |e: &End| {
        let mut on: Vec<u8> = d.neighbors(e.c).into_iter().filter(|&t| order(d, e.c, t) == 2).map(|t| d.atoms[t].el).collect();
        on.sort_unstable();
        (d.atoms[e.c].el, d.atoms[e.x].el, e.y.map(|y| d.atoms[y].el), on)
    };
    if all.iter().any(|e| kind(e) != kind(&all[0])) {
        return None;
    }
    let mut parts: Vec<(End, Vec<usize>, String)> = Vec::new();
    let mut letters: Option<String> = None;
    for e in &all {
        let near = e.y.unwrap_or(e.x);
        let (acid, far) = sides_of(d, near, e.r)?;
        if all.iter().any(|o| o.c != e.c && !far.contains(&o.c)) {
            return None;
        }
        // (The methyl group is no atom of the drawing: the alcohol's atom may have a configuration.)
        let mut kept: Vec<usize> = acid.clone();
        kept.sort_unstable();
        let mut one = d.extract(&Selection { atoms: kept.iter().copied().collect(), ..Default::default() });
        let at = kept.iter().position(|i| *i == near)?;
        let methyl = one.add_atom(d.atoms[e.r].pos, 6);
        one.atoms[at].hydrogens = None;
        one.add_bond(at, methyl, 1, Stereo::None)?;
        let n = name_part(d, &one, &kept)?;
        let (first, word) = n.split_once(' ')?;
        let letter = first.strip_suffix("methyl")?.trim_end_matches('-').to_string();
        if !(word.ends_with("ate") || word.ends_with("ate)") || word.ends_with("nitrite")) || word.contains(' ') || *letters.get_or_insert(letter.clone()) != letter {
            return None;
        }
        parts.push((*e, acid, word.to_string()));
    }
    let letters = letters?;
    if letters.len() > 2 || letters.len() == 2 && !matches!(letters.as_str(), "Se" | "Te") {
        return None;
    }
    let mut words: Vec<&String> = parts.iter().map(|p| &p.2).collect();
    words.sort_by(|a, b| alpha_cmp(a, b));
    words.dedup();
    if words.len() > ACIDS.len() {
        return None;
    }
    let stand = |w: &String| words.iter().position(|x| *x == w).map(|i| ACIDS[i]);
    let list = parts.iter().map(|p| Some((p.0, stand(&p.2)?.0, p.1.clone()))).collect::<Option<Vec<_>>>()?;
    let (u, kept) = with_acids(d, &list)?;
    let mut said = name_part(d, &u, &kept)?;
    let mut k = k;
    // Not all of them on one chain or ring: those that are, the others being groups on it.
    if said.contains("yloxy") && words.len() == 1 && k > 2 {
        let links: Vec<crate::polyol::Link> = crate::polyol::links(&u);
        let main: Vec<usize> = (0..links.len()).collect();
        let (_, set) = crate::polyol::heads(&u, &links, &main).into_iter().next()?;
        let on: Vec<usize> = set.iter().filter_map(|&l| kept.get(links[l].o).copied()).collect();
        let some: Vec<(End, usize, Vec<usize>)> = list.into_iter().filter(|e| on.contains(&e.0.x)).collect();
        k = some.len();
        let (u, kept) = with_acids(d, &some)?;
        said = name_part(d, &u, &kept)?;
    }
    let said = split_words(&said);
    let (head, acids) = said.split_first()?;
    let mut total = 0;
    let mut out: Vec<String> = Vec::new();
    for w in acids {
        let (place, rest) = placed(w);
        let (n, acid) = counted_anion(rest).unwrap_or((1, rest));
        let own = words[ACIDS.iter().position(|a| a.1 == acid)?];
        total += n as usize;
        let many = multiplied_anion(own, n as usize);
        out.push(match (place, n) {
            ("", _) => many,
            (p, 1) if bare(&many) == many => format!("{p}-({many})"),
            (p, _) => format!("{p}-{many}"),
        });
    }
    if total != k {
        return None;
    }
    let group = if letters.is_empty() { head.to_string() } else { after_letter(&primed(&letters, k), head) };
    checked(d, format!("{group} {}", out.join(" ")))
}

/// The places in front of an acid: "1,3-bis(ethanethioate)" → ("1,3", "bis(ethanethioate)").
fn placed(w: &str) -> (&str, &str) {
    let at = w.trim_start_matches(|c: char| c.is_ascii_digit() || matches!(c, ',' | '′' | '\'' | '″')).as_ptr() as usize - w.as_ptr() as usize;
    match w[at..].strip_prefix('-').filter(|_| at > 0) {
        Some(r) => (&w[..at], r),
        None => ("", w),
    }
}

/// The structure of such a name, of two or more acids.
pub(crate) fn structure(plain: &str) -> Option<Doc> {
    if crate::smallacids::off() || !["thio", "seleno", "telluro", "perox", "imid", "nitrite", "nitrate"].iter().any(|w| plain.contains(w)) {
        return None;
    }
    let words = split_words(plain);
    let (head, acids) = words.split_first().filter(|w| (1..5).contains(&w.1.len()))?;
    // "S,S′-(propane-1,3-diyl)", "S,S'-methylene", "ethane-1,2-diyl".
    let (letter, group) = match head.split_once('-') {
        Some((l, r)) => {
            let each: Vec<&str> = l.split(',').map(|x| x.trim_end_matches(['′', '″', '‴', '\'', '"', '⁗'])).collect();
            let known = each.iter().all(|x| x.eq_ignore_ascii_case(each[0])) && ["o", "s", "se", "te"].iter().any(|e| each[0].eq_ignore_ascii_case(e));
            if known { (each[0].to_string(), bare(r)) } else { (String::new(), *head) }
        }
        None => (String::new(), *head),
    };
    let ending = group.trim_end_matches([')', ']', '}']);
    if !["diyl", "triyl", "tetrayl", "pentayl", "ylene", "ylidene"].iter().any(|w| ending.ends_with(w)) {
        // The letters of two groups on one acid need no primes, but are often written with them:
        // "S,S'-dimethyl propanebis(thioate)", "O,O'-diethyl dithiooxalate".
        let (letters, rest) = head.split_once('-')?;
        if letter.is_empty() || acids.len() != 1 || !letters.contains(['′', '\'']) || !["di", "bis("].iter().any(|w| rest.starts_with(w)) {
            return None;
        }
        let letters = vec![capital(&letter); letters.split(',').count()].join(",");
        return crate::names::name_to_structure(&format!("{letters}-{rest} {}", acids[0]));
    }
    // Halogenoacetates stand in for the acids.
    const HALOGENS: [(&str, u8); 4] = [("fluoro", 9), ("chloro", 17), ("bromo", 35), ("iodo", 53)];
    let mut total = 0;
    let mut of: Vec<(Doc, usize)> = Vec::new();
    let mut stand = vec![group.to_string()];
    for (w, h) in acids.iter().zip(HALOGENS) {
        let (place, rest) = placed(w);
        // ("diethanethioate", "di(ethanethioate)", "1-(ethanethioate)".)
        let (n, acid) = counted_anion(rest).unwrap_or((1, bare(rest)));
        if !(acid.ends_with("ate") || acid.ends_with("ate)") || acid.ends_with("nitrite")) || acid.contains(' ') {
            return None;
        }
        let first = if letter.is_empty() { "methyl".to_string() } else { format!("{}-methyl", capital(&letter)) };
        let m = formats::expand_labels(&crate::names::name_to_structure(&format!("{first} {acid}"))?);
        let [e] = ends(&m).into_iter().filter(|e| m.neighbors(e.r).len() == 1).collect::<Vec<_>>()[..] else { return None };
        let on = e.y.unwrap_or(e.x);
        let mut m2 = m.clone();
        m2.remove_atoms(&[e.r].into_iter().collect());
        of.push((m2, on - usize::from(e.r < on)));
        total += n as usize;
        let many = match n {
            1 => format!("({}acetate)", h.0),
            n => format!("{}({}acetate)", crate::rules::MULT_COMPLEX.get(n as usize)?, h.0),
        };
        stand.push(if place.is_empty() { if n == 1 { format!("{}acetate", h.0) } else { many } } else { format!("{place}-{many}") });
    }
    if total < 2 {
        return None;
    }
    let mut d = formats::expand_labels(&crate::names::name_to_structure(&stand.join(" "))?);
    for _ in 0..total {
        // The halogen atom, CH₂, C=O and its oxygen atom, and the ester's oxygen atom.
        let (gone, r, h) = (0..d.atoms.len()).find_map(|h| {
            let at = HALOGENS[..of.len()].iter().position(|x| x.1 == d.atoms[h].el)?;
            let [c1] = d.neighbors(h)[..] else { return None };
            let [c2] = d.neighbors(c1).into_iter().filter(|&a| a != h).collect::<Vec<_>>()[..] else { return None };
            let nb = d.neighbors(c2);
            let o = *nb.iter().find(|&&o| d.atoms[o].el == 8 && order(&d, c2, o) == 2)?;
            let x = *nb.iter().find(|&&o| d.atoms[o].el == 8 && order(&d, c2, o) == 1)?;
            let r = d.neighbors(x).into_iter().find(|&r| r != c2)?;
            Some((vec![h, c1, c2, o, x], r, at))
        })?;
        d.remove_atoms(&gone.iter().copied().collect());
        let r = r - gone.iter().filter(|&&g| g < r).count();
        let (acid, on) = &of[h];
        d = bonded(&d, r, acid, *on)?;
    }
    formats::parse_smiles(&formats::write_smiles_stereo(&d)).ok()
}

/// Two structures with a bond from atom `i` of the first to atom `j` of the second.
fn bonded(a: &Doc, i: usize, b: &Doc, j: usize) -> Option<Doc> {
    let mut out = a.clone();
    let off = out.atoms.len();
    out.atoms.extend(b.atoms.iter().cloned());
    for k in &b.bonds {
        let mut n = k.clone();
        n.a += off;
        n.b += off;
        out.bonds.push(n);
    }
    out.atoms[i].hydrogens = None;
    out.atoms[off + j].hydrogens = None;
    out.add_bond(i, off + j, 1, Stereo::None)?;
    Some(out)
}

/// "s" → "S", "se" → "Se".
fn capital(l: &str) -> &'static str {
    ["O", "S", "Se", "Te"].into_iter().find(|s| s.eq_ignore_ascii_case(l)).unwrap_or("S")
}

#[cfg(test)]
mod tests {
    use crate::formats::{expand_labels, parse_smiles};
    use crate::names::{name_to_structure, same_structure, structure_names};

    #[test]
    fn esters_of_dithiols() {
        for (smi, want) in [
            ("CCC(=O)SCCCSC(=O)CC", "S,S′-(propane-1,3-diyl) bis(propanethioate)"),
            ("CC(=O)SCSC(=O)C", "S,S′-methylene bis(ethanethioate)"),
            ("CC(=O)Sc1ccc(SC(=O)C)cc1", "S,S′-(1,4-phenylene) bis(ethanethioate)"),
            ("CC(=O)SCC(C)SC(=O)CC", "S,S′-(propane-1,2-diyl) 1-(ethanethioate) 2-(propanethioate)"),
            ("CC(=S)SCCSC(=S)C", "ethane-1,2-diyl bis[ethane(dithioate)]"),
            ("CCC(=O)SSCCSSC(=O)CC", "ethane-1,2-diyl bis[propane(dithioperoxoate)]"),
            ("CCS(=O)(=O)SCCSS(=O)(=O)CC", "S,S′-(ethane-1,2-diyl) bis(ethanesulfonothioate)"),
            ("CN(C)C(=O)SCCSC(=O)N(C)C", "S,S′-(ethane-1,2-diyl) bis(dimethylcarbamothioate)"),
            ("CC(=O)[Se]CC[Se]C(=O)C", "Se,Se′-(ethane-1,2-diyl) bis(ethaneselenoate)"),
            ("CCC(=O)OOC(C)(C)CCC(C)(C)OOC(=O)CC", "2,5-dimethylhexane-2,5-diyl bis(propaneperoxoate)"),
            ("O=[N+]([O-])OCC(C)CO[N+](=O)[O-]", "2-methylpropane-1,3-diyl dinitrate"),
            ("O=[N+]([O-])OCCCOCCCO[N+](=O)[O-]", "oxydi(propane-3,1-diyl) dinitrate"),
            ("O=[N+]([O-])OCCN(CC)CCO[N+](=O)[O-]", "(ethylazanediyl)di(ethane-2,1-diyl) dinitrate"),
            ("O=NOCCCON=O", "propane-1,3-diyl dinitrite"),
            ("O=[N+]([O-])SCCCCS[N+](=O)[O-]", "S,S′-(butane-1,4-diyl) bis(thionitrate)"),
            ("O=[N+]([O-])OCCCOC(C)=O", "3-(nitrooxy)propyl acetate"),
        ] {
            let d = expand_labels(&parse_smiles(smi).unwrap());
            assert_eq!(structure_names(&d).0.as_deref(), Some(want), "{smi}");
            assert!(name_to_structure(want).is_some_and(|b| same_structure(&expand_labels(&b), &d)), "{want}");
        }
        for (said, smi) in [("S,S'-(ethane-1,2-diyl) diethanethioate", "CC(=O)SCCSC(=O)C"), ("S,S'-diethyl butanebis(thioate)", "CCSC(=O)CCC(=O)SCC"), ("S,S′,S″-(propane-1,2,3-triyl) tris(ethanethioate)", "CC(=O)SCC(SC(=O)C)CSC(=O)C")] {
            assert!(name_to_structure(said).is_some_and(|b| same_structure(&expand_labels(&b), &expand_labels(&parse_smiles(smi).unwrap()))), "{said}");
        }
    }
}
