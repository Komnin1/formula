//! Ions with words of their own (P-72.2.2.2.2, P-73.1.2): the uronium ions and their chalcogen
//! analogues, "S-ethylthiouronium"; the guanidinium ions with groups on any of their three
//! nitrogen atoms, "hexamethylguanidinium"; the simple alkoxides and phenoxide; and the
//! aminoxides, "diethylaminoxide".

use crate::doc::{Doc, Selection};
use crate::formats;

/// The words of the uronium ions, each with the chalcogen atom and the letter of its groups.
/// (The older words come after them: they are read, and not written.)
const URONIUMS: &[(&str, u8, &str)] = &[
    ("selenouronium", 34, "Se"),
    ("tellurouronium", 52, "Te"),
    ("isothiouronium", 16, "S"),
    ("isothiuronium", 16, "S"),
    ("thiouronium", 16, "S"),
    ("thiuronium", 16, "S"),
    ("isouronium", 8, "O"),
    ("uronium", 8, "O"),
];

/// The retained names of the simple alkoxides and of phenoxide (P-72.2.2.2.2). Isopropoxide is
/// not among them: "propan-2-olate" is the preferred name.
const ALKOXIDES: &[(&str, &str)] = &[
    ("methoxide", "C[O-]"),
    ("ethoxide", "CC[O-]"),
    ("propoxide", "CCC[O-]"),
    ("butoxide", "CCCC[O-]"),
    ("tert-butoxide", "CC(C)(C)[O-]"),
    ("phenoxide", "c1ccccc1[O-]"),
    ("aminoxide", "N[O-]"),
];

thread_local! {
    /// Set while a unit of a multiplicative name is named, which has its suffix: "di(ethan-1-olate)".
    static OFF: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Names something with none of the words of this module.
pub(crate) fn without<T>(f: impl FnOnce() -> T) -> T {
    let old = OFF.with(|o| o.replace(true));
    let out = f();
    OFF.with(|o| o.set(old));
    out
}

/// The name of such an ion.
pub(crate) fn name(d: &Doc) -> Option<String> {
    if OFF.with(|o| o.get()) || d.atoms.len() > 250 || crate::iupac::names_a_unit() || d.atoms.iter().any(|a| a.radical != 0) || !d.atoms.iter().any(|a| a.charge != 0) {
        return None;
    }
    let own: Vec<usize> = (0..d.atoms.len()).filter(|&i| crate::iupac::own_charge(d, i)).collect();
    if let [x, y] = own[..] {
        return aminide_name(d, x, y).or_else(|| aminide_name(d, y, x));
    }
    let [i] = own[..] else { return None };
    match (d.atoms[i].el, d.atoms[i].charge) {
        (8, -1) => alkoxide_name(d).or_else(|| aminoxide_name(d, i)),
        (7, 1) => centre_name(d, i),
        _ => None,
    }
}

/// "methoxide", "phenoxide", "aminoxide".
fn alkoxide_name(d: &Doc) -> Option<String> {
    if d.atoms.len() > 7 || d.atoms.iter().any(|a| a.isotope != 0) {
        return None;
    }
    ALKOXIDES.iter().find(|x| crate::salts::same_ion(d, x.1)).map(|x| x.0.to_string())
}

/// "dimethylaminoxide": the groups on the nitrogen atom of H₂N–O⁻ (P-72.2.2.2.2).
fn aminoxide_name(d: &Doc, o: usize) -> Option<String> {
    let [n] = d.neighbors(o)[..] else { return None };
    if d.atoms[n].el != 7 || d.atoms[n].charge != 0 || d.atoms[n].label.is_some() || crate::iupac::atom_in_ring(d, n) || order(d, o, n) != 1 {
        return None;
    }
    let on: Vec<usize> = d.neighbors(n).into_iter().filter(|&x| x != o).collect();
    if on.is_empty() || on.iter().any(|&x| !plain_carbon(d, n, x)) {
        return None;
    }
    let groups = on.iter().map(|&x| group(d, n, x)).collect::<Option<Vec<_>>>()?;
    crate::thiocarbonic::checked(d, format!("{}aminoxide", crate::iupac::mononuclear_prefix(&groups)))
}

/// The anion of an amine with a second negative charge, on a chalcogen atom: "4-oxidobenzen-
/// aminide". An "ide" centre is senior to an "ate" or "olate" one (P-72.7 (b)).
fn aminide_name(d: &Doc, n: usize, x: usize) -> Option<String> {
    let on = d.neighbors(n);
    let [c] = d.neighbors(x)[..] else { return None };
    if (d.atoms[n].el, d.atoms[n].charge, d.atoms[x].charge) != (7, -1, -1) || crate::iupac::atom_in_ring(d, n) || on.is_empty() || !on.iter().all(|&y| plain_carbon(d, n, y)) || d.atoms[c].el != 6 || order(d, x, c) != 1 {
        return None;
    }
    let acid = d.neighbors(c).into_iter().any(|y| y != x && order(d, c, y) == 2 && d.atoms[y].el == 8);
    let (word, ionic) = match (d.atoms[x].el, acid) {
        (8, false) => ("hydroxy", "oxido"),
        (8, true) => ("carboxy", "carboxylato"),
        (16, false) => ("sulfanyl", "sulfido"),
        _ => return None,
    };
    let mut one = d.clone();
    one.atoms[x].charge = 0;
    one.atoms[x].hydrogens = None;
    let name = crate::iupac::with_letters_of(d, &one, || crate::iupac::structure_to_name(&one))?;
    // (The one group there is: with others the order of the prefixes could change.)
    let plain = crate::iupac::without_descriptors(&name);
    let first = plain.trim_start_matches(|c: char| c.is_ascii_digit() || matches!(c, '-' | '(' | '['));
    if !name.ends_with("aminide") || !first.starts_with(word) || name.matches(word).count() != 1 {
        return None;
    }
    let cand = name.replace(word, ionic);
    let back = crate::names::name_to_structure(&cand)?;
    crate::iupac::same_with_dots(&back, d).then_some(cand)
}

fn order(d: &Doc, a: usize, b: usize) -> u8 {
    d.find_bond(a, b).map_or(0, |k| d.bonds[k].order)
}

/// A carbon atom joined to the nitrogen atom `n` by a single bond, that of no acyl group.
fn plain_carbon(d: &Doc, n: usize, c: usize) -> bool {
    let a = &d.atoms[c];
    let doubly = |x: usize| x != n && order(d, c, x) == 2 && matches!(d.atoms[x].el, 7 | 8 | 16 | 34 | 52) && !crate::iupac::atom_in_ring(d, x);
    a.el == 6 && a.charge == 0 && a.label.is_none() && order(d, n, c) == 1 && !d.neighbors(c).into_iter().any(doubly)
}

/// The name of the group that hangs on atom `from` by its atom `at`, as a prefix has it.
fn group(d: &Doc, from: usize, at: usize) -> Option<String> {
    let (_, side) = crate::iupac::sides_of(d, from, at)?;
    if side.contains(&from) {
        return None;
    }
    let mut g = d.extract(&Selection { atoms: side.iter().copied().collect(), ..Default::default() });
    g.atoms[side.iter().filter(|&&i| i < at).count()].radical = 1;
    Some(crate::iupac::paren_if_complex(&crate::iupac::name_part(d, &g, &side)?))
}

/// The carbon atom of a uronium or guanidinium ion by its charged nitrogen atom `n`: outside
/// rings, with a double bond to that atom, and with single bonds to a second nitrogen atom and
/// to a chalcogen or a third nitrogen atom.
fn centre(d: &Doc, n: usize) -> Option<(usize, [usize; 2])> {
    let outside = |x: usize| !crate::iupac::atom_in_ring(d, x) && d.atoms[x].label.is_none();
    let c = d.neighbors(n).into_iter().find(|&c| order(d, n, c) == 2)?;
    if d.atoms[c].el != 6 || d.atoms[c].charge != 0 || !outside(c) || !outside(n) {
        return None;
    }
    let mut rest: Vec<usize> = d.neighbors(c).into_iter().filter(|&x| x != n).collect();
    // (The nitrogen atom first.)
    rest.sort_by_key(|&x| (d.atoms[x].el != 7, x));
    let [a, b] = rest[..] else { return None };
    let fits = |x: usize, els: &[u8]| els.contains(&d.atoms[x].el) && d.atoms[x].charge == 0 && order(d, c, x) == 1 && outside(x);
    (fits(a, &[7]) && fits(b, &[7, 8, 16, 34, 52])).then_some((c, [a, b]))
}

/// The structure with the bonds of such an ion as none of its forms has them: single bonds, and
/// the charge on the carbon atom. Two drawings of one ion are the same then.
fn settled(d: &Doc) -> Doc {
    let mut out = d.clone();
    for n in 0..d.atoms.len() {
        if d.atoms[n].el != 7 || d.atoms[n].charge != 1 {
            continue;
        }
        if let Some((c, _)) = centre(d, n) {
            let h = d.implicit_h(n).max(0) as u8;
            if let Some(k) = out.find_bond(n, c) {
                out.bonds[k].order = 1;
                out.bonds[k].dbl = Default::default();
            }
            out.atoms[n].charge = 0;
            out.atoms[n].hydrogens = Some(h);
            out.atoms[c].charge = 1;
            out.atoms[c].hydrogens = Some(0);
        }
    }
    out
}

/// "N,N-dimethylguanidinium", "O-ethyl-N,N,N′,N′-tetramethyluronium": the letters are given to
/// the nitrogen atoms so that the groups have the lowest ones, whichever of them the charge is
/// drawn on (P-73.1.2.1, P-73.1.2.2).
fn centre_name(d: &Doc, n: usize) -> Option<String> {
    let (_, [a, b]) = centre(d, n)?;
    let chalcogen = (d.atoms[b].el != 7).then_some(b);
    let c = d.neighbors(n).into_iter().find(|&c| order(d, n, c) == 2)?;
    let mut nitrogens = vec![n, a];
    if chalcogen.is_none() {
        nitrogens.push(b);
    }
    let on = |x: usize| -> Option<Vec<String>> {
        let ys: Vec<usize> = d.neighbors(x).into_iter().filter(|&y| y != c).collect();
        // (The nitrogen atom of an acylated one is an amide's, and has other names.)
        if ys.iter().any(|&y| if d.atoms[x].el == 7 { !plain_carbon(d, x, y) } else { order(d, x, y) != 1 || d.atoms[y].charge != 0 || !matches!(d.atoms[y].el, 6 | 7 | 15) }) {
            return None;
        }
        ys.into_iter().map(|y| group(d, x, y)).collect()
    };
    let groups: Vec<Vec<String>> = nitrogens.iter().map(|&x| on(x)).collect::<Option<_>>()?;
    let word = match chalcogen {
        None => "guanidinium",
        Some(x) => URONIUMS.iter().find(|w| w.1 == d.atoms[x].el && !w.0.starts_with("iso"))?.0,
    };
    let mut others: Vec<(String, String)> = Vec::new();
    if let Some(x) = chalcogen {
        let letter = URONIUMS.iter().find(|w| w.1 == d.atoms[x].el)?.2;
        others.extend(on(x)?.into_iter().map(|g| (letter.to_string(), g)));
    }
    // The way round that gives all the groups the lowest letters, and then those cited first.
    let ways: &[&[usize]] = if nitrogens.len() == 3 { &[&[0, 1, 2], &[0, 2, 1], &[1, 0, 2], &[1, 2, 0], &[2, 0, 1], &[2, 1, 0]] } else { &[&[0, 1], &[1, 0]] };
    let key = |way: &[usize]| {
        let mut cited: Vec<(&String, usize)> = way.iter().enumerate().flat_map(|(k, &w)| groups[w].iter().map(move |g| (g, k))).collect();
        cited.sort_by(|x, y| crate::iupac::number_cmp(x.0, y.0).then(x.1.cmp(&y.1)));
        let order: Vec<usize> = cited.iter().map(|x| x.1).collect();
        let mut set = order.clone();
        set.sort_unstable();
        (set, order)
    };
    let way = ways.iter().min_by_key(|w| key(w))?;
    let mut prefixes: Vec<(String, String)> = way.iter().enumerate().flat_map(|(k, &w)| groups[w].iter().map(move |g| (["N", "N′", "N″"][k].to_string(), g.clone()))).collect();
    prefixes.extend(others);
    // Six groups alike leave no hydrogen atom to choose (P-14.3.4.5): "hexamethylguanidinium".
    let full = chalcogen.is_none() && prefixes.len() == 6 && prefixes.iter().all(|p| p.1 == prefixes[0].1);
    let head = if full { crate::iupac::mononuclear_prefix(&vec![prefixes[0].1.clone(); 6]) } else { crate::iupac::located_prefixes(&prefixes) };
    let cand = crate::iupac::nest_enclosures(&format!("{head}{word}"));
    let target = settled(&formats::expand_labels(d));
    if crate::iupac::stated_descriptors(&cand) != crate::iupac::descriptor_count(&target) {
        return None;
    }
    let back = crate::names::name_to_structure(&crate::iupac::without_descriptors(&cand))?;
    crate::names::same_structure(&settled(&formats::expand_labels(&back)), &target).then_some(cand)
}

/// The prefixes and the word of such an ion's name, "S-ethyl" and "thiouronium".
pub(crate) fn split(s: &str) -> Option<(&str, &'static str)> {
    let word = URONIUMS.iter().map(|w| w.0).chain(["guanidinium"]).find(|w| s.ends_with(w))?;
    let head = &s[..s.len() - word.len()];
    // (Not the "di" of a name with two of them.)
    let group = ["yl", "nitro", "nitroso", "cyano", "amino", "oxy", "fluoro", "chloro", "bromo", "iodo", "astato", "ylidene"].iter().any(|e| head.ends_with(e));
    (group || !head.ends_with(|c: char| c.is_ascii_alphabetic())).then_some((head, word))
}

/// The SMILES of a uronium ion's name, or of a guanidinium ion's: the groups of its prefixes, each
/// with its locant, and `word` the parent. The charge is on the nitrogen atom with the fewest
/// groups.
pub(crate) fn smiles(word: &str, list: &[(String, String)]) -> Option<String> {
    let third = URONIUMS.iter().find(|w| w.0 == word);
    if third.is_none() && word != "guanidinium" {
        return None;
    }
    let mut on: [Vec<&str>; 3] = Default::default();
    // The groups that have no locant: all there can be ("hexamethylguanidinium"), four alike on
    // two nitrogen atoms ("tetramethylguanidinium"), or the one of an alkylated thiourea, which
    // is on its sulfur atom ("benzylthiouronium").
    let bare: Vec<&str> = list.iter().filter(|x| x.0.is_empty()).map(|x| x.1.as_str()).collect();
    let places: &[usize] = match (bare.len(), third) {
        (0, _) => &[],
        (6, None) => &[0, 0, 1, 1, 2, 2],
        (5, Some(_)) => &[0, 0, 1, 1, 2],
        (4, _) => &[0, 0, 1, 1],
        (1, Some(w)) if w.1 != 8 => &[2],
        (1, None) => &[0],
        _ => return None,
    };
    if bare.iter().any(|g| *g != bare[0]) {
        return None;
    }
    for (&k, g) in places.iter().zip(&bare) {
        on[k].push(g);
    }
    for (l, g) in list.iter().filter(|x| !x.0.is_empty()) {
        let at = match (l.as_str(), third) {
            ("n" | "1", _) => 0,
            ("n'" | "3", _) => 1,
            ("n''" | "2", None) => 2,
            ("2", Some(_)) => 2,
            (l, Some(w)) if l.eq_ignore_ascii_case(w.2) => 2,
            _ => return None,
        };
        on[at].push(g);
    }
    if on[0].len() > 2 || on[1].len() > 2 || on[2].len() > if third.is_some() { 1 } else { 2 } {
        return None;
    }
    let groups = |k: usize| on[k].iter().map(|g| format!("({g})")).collect::<String>();
    // (The last of those with as few: the letters without a prime are on the neutral amine.)
    let places: &[usize] = if third.is_some() { &[0, 1] } else { &[0, 1, 2] };
    let charged = places.iter().copied().rev().min_by_key(|&k| on[k].len())?;
    let written = |k: usize| -> String {
        if k == 2 {
            if let Some(w) = third {
                let atom = match w.1 {
                    8 => "O",
                    16 => "S",
                    34 => "[Se]",
                    _ => "[Te]",
                };
                return format!("{atom}{}", groups(k));
            }
        }
        if k == charged {
            let h = ["[NH2+]", "[NH+]", "[N+]"][on[k].len()];
            return format!("={h}{}", groups(k));
        }
        format!("N{}", groups(k))
    };
    let (x, y, z) = (written(0), written(1), written(2));
    Some(format!("C({x})({y}){z}"))
}

/// "diethylaminoxide" by its radical, "diethylaminoxyl"; and the ions of the table.
pub(crate) fn read(name: &str) -> Option<Doc> {
    let name = name.trim();
    let low = name.to_lowercase();
    if let Some(x) = ALKOXIDES.iter().find(|x| x.0 == low) {
        return formats::parse_smiles(x.1).ok();
    }
    if matches!(low.as_str(), "isopropoxide" | "isopropanolate") {
        return formats::parse_smiles("CC(C)[O-]").ok();
    }
    let head = name.strip_suffix("aminoxide").filter(|h| !h.is_empty() && !h.contains(' '))?;
    let mut d = crate::names::name_to_structure(&format!("{head}aminoxyl"))?;
    let [o] = (0..d.atoms.len()).filter(|&i| d.atoms[i].radical != 0).collect::<Vec<_>>()[..] else { return None };
    if d.atoms[o].el != 8 {
        return None;
    }
    d.atoms[o].radical = 0;
    d.atoms[o].charge = -1;
    d.atoms[o].hydrogens = None;
    Some(d)
}

#[cfg(test)]
mod tests {
    fn named(smi: &str) -> Option<String> {
        crate::names::structure_names(&crate::formats::parse_smiles(smi).unwrap()).0
    }

    #[test]
    fn uronium_and_guanidinium_ions() {
        for (smi, want) in [
            ("CCSC(N)=[NH2+]", "S-ethylthiouronium"),
            ("COC(=[N+](C)C)N(C)C", "N,N,N′,N′,O-pentamethyluronium"),
            ("CNC(Oc1ccccc1)=[NH+]CC", "N-ethyl-N′-methyl-O-phenyluronium"),
            ("CC(C)[Se]C(N)=[NH2+]", "Se-(propan-2-yl)selenouronium"),
            ("CN(C)C(=[N+](C)C)N(C)C", "hexamethylguanidinium"),
            ("NC(N)=[N+](CC)CC", "N,N-diethylguanidinium"),
            ("NC(NCC)=[NH+]CC", "N,N′-diethylguanidinium"),
            ("NC(=[NH2+])SCCCO", "S-(3-hydroxypropyl)thiouronium"),
            ("NC(=[NH2+])Nc1ccc(F)cc1", "N-(4-fluorophenyl)guanidinium"),
            ("CN(C)C(=[N+](C)C)On1nnc2ccccc12", "O-(1H-benzotriazol-1-yl)-N,N,N′,N′-tetramethyluronium"),
        ] {
            assert_eq!(named(smi).as_deref(), Some(want), "{smi}");
        }
        for (name, smi) in [
            ("S-benzylisothiouronium", "NC(=[NH2+])SCc1ccccc1"),
            ("2-(1H-benzotriazol-1-yl)-1,1,3,3-tetramethyluronium", "CN(C)C(=[N+](C)C)On1nnc2ccccc12"),
            ("N,N′,N″-trimethylguanidinium", "CNC(NC)=[NH+]C"),
        ] {
            let d = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} is not read"));
            let want = crate::formats::parse_smiles(smi).unwrap();
            assert!(crate::names::same_structure(&super::settled(&d), &super::settled(&want)), "{name}");
        }
    }

    #[test]
    fn alkoxides_and_aminoxides() {
        for (smi, want) in [
            ("C[O-]", "methoxide"),
            ("CCCC[O-]", "butoxide"),
            ("CC(C)[O-]", "propan-2-olate"),
            ("[O-]c1ccccc1", "phenoxide"),
            ("CCN(CC)[O-]", "diethylaminoxide"),
            ("CCN(C)[O-]", "ethyl(methyl)aminoxide"),
            ("N[O-]", "aminoxide"),
            ("CCN(CC)[O-].[Li+]", "lithium diethylaminoxide"),
            ("[O-]CC[NH-]", "2-oxidoethan-1-aminide"),
            ("CC[NH2+][O-]", "ethanamine N-oxide"),
        ] {
            assert_eq!(named(smi).as_deref(), Some(want), "{smi}");
        }
    }
}
