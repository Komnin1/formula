//! Esters and halides of the carboximidic, carbohydrazonic and carbohydroximic acids
//! (P-65.1.3, P-65.5, P-65.6.3.3.7.1), whose nitrogen may carry a group: "ethyl
//! N-phenylethanimidate", "phenyl N-phenylmorpholine-4-carboximidothioate",
//! "N-hydroxybenzenecarboximidoyl chloride", "N-phenylbenzenecarbohydrazonoyl chloride",
//! "dimethyl hexanediimidate". A compound is named through its acid, with a hydroxy group in
//! the place of each ester group or halogen atom; a name is read through the thioamide with the
//! same groups on its nitrogen atom, whose sulfur atom marks the acid's carbon atom.

use std::collections::HashSet;

use crate::doc::{Doc, Stereo};
use crate::formats;
use crate::iupac::{acyl_centre_count, acyl_class_group, acyl_class_words, atom_in_ring, ester_words, name_part, nest_enclosures, put_acyl_class, sides_of, ACYL_CLASSES};
use crate::phosphorus::{groups, hang, split_words, OPEN};
use crate::thiocarbonic::{balanced, checked, esters_of, group_name, order};

const CHALC: [u8; 4] = [8, 16, 34, 52];

/// The infix of a chalcogen in the place of the acid's oxygen: "imidothioic".
const INFIX: [(&str, u8); 3] = [("othio", 16), ("oseleno", 34), ("otelluro", 52)];

// ---------------------------------------------------------------- structure to name

/// An acid carbon atom C(=N…)–Y: Y with the group of an ester, or a halogen or pseudohalogen.
struct Site {
    c: usize,
    y: usize,
    /// The nitrogen of the acid has an amino group of its own: a hydrazonic acid.
    hydrazone: bool,
    /// The atom an ester's group is on Y with.
    r: Option<usize>,
    /// The class of a halide, and its atoms.
    class: Option<(usize, Vec<usize>)>,
}

fn site_at(d: &Doc, c: usize) -> Option<Site> {
    let nb = d.neighbors(c);
    if d.atoms[c].el != 6 || d.atoms[c].charge != 0 || !(2..=3).contains(&nb.len()) || atom_in_ring(d, c) {
        return None;
    }
    let x = *nb.iter().find(|&&x| d.atoms[x].el == 7 && d.atoms[x].charge == 0 && order(d, c, x) == 2 && !atom_in_ring(d, x))?;
    let far: Vec<usize> = d.neighbors(x).into_iter().filter(|&z| z != c).collect();
    if far.len() > 1 || far.iter().any(|&z| order(d, x, z) != 1) {
        return None;
    }
    // (Its amino group may have a double bond to carbon: "methyl N-benzylidenebenzenecarbohydrazonate".)
    let hydrazone = far.iter().any(|&z| d.atoms[z].el == 7 && d.atoms[z].charge == 0 && !atom_in_ring(d, z) && d.neighbors(z).iter().all(|&w| order(d, z, w) == 1 || order(d, z, w) == 2 && d.atoms[w].el == 6 && !crate::smallacids::off()));
    let rest: Vec<usize> = nb.into_iter().filter(|&y| y != x).collect();
    let classes: Vec<(usize, (usize, Vec<usize>))> = rest.iter().filter_map(|&y| acyl_class_group(d, y, c).map(|g| (y, g))).collect();
    let alkyl = |y: usize| -> Option<usize> {
        if !CHALC.contains(&d.atoms[y].el) || d.atoms[y].charge != 0 || order(d, c, y) != 1 {
            return None;
        }
        let two = d.neighbors(y);
        let r = *two.iter().find(|&&r| r != c).filter(|_| two.len() == 2)?;
        // (An acyl group there makes an anhydride, a cyano group a cyanate.)
        let acyl = !atom_in_ring(d, r) && d.neighbors(r).iter().any(|&z| d.atoms[z].el != 6 && order(d, r, z) > 1);
        (matches!(d.atoms[r].el, 6 | 14 | 32 | 50) && d.atoms[r].charge == 0 && order(d, y, r) == 1 && !acyl).then_some(r)
    };
    let esters: Vec<(usize, usize)> = rest.iter().filter_map(|&y| alkyl(y).map(|r| (y, r))).collect();
    let (y, r, class) = match (&esters[..], &classes[..]) {
        ([(y, r)], []) => (*y, Some(*r), None),
        ([], [(y, g)]) => (*y, None, Some(g.clone())),
        _ => return None,
    };
    // What is left is the acid's own: a carbon atom, a ring's nitrogen atom, or nothing.
    // (Or the atom of a hydride: "methyl N,P,P-trimethylphosphanecarboximidate".)
    let hydride = |z: usize| !crate::smallacids::off() && crate::iupac::acid_on_hydride(d, z, c);
    let own = rest.iter().filter(|&&z| z != y).all(|&z| order(d, c, z) == 1 && (d.atoms[z].el == 6 || hydride(z) || d.atoms[z].el == 7 && d.atoms[z].charge == 0 && atom_in_ring(d, z)));
    own.then_some(Site { c, y, hydrazone, r, class })
}

/// Whether an acid or ester senior to these stands beside them. An ester of a carboximidic
/// acid is senior to the esters of carbonic acid and of the acids of other elements; a halide
/// to none. `like` is the other acid group of an azine.
fn beside_senior(d: &Doc, sites: &[Site], halide: bool, like: Option<usize>) -> bool {
    (0..d.atoms.len()).any(|i| {
        if sites.iter().any(|s| s.c == i) || Some(i) == like || atom_in_ring(d, i) && d.atoms[i].el == 6 {
            return false;
        }
        let nb = d.neighbors(i);
        let double = nb.iter().any(|&z| d.atoms[z].el != 6 && order(d, i, z) == 2);
        let ys: Vec<usize> = nb.iter().copied().filter(|&y| CHALC.contains(&d.atoms[y].el) && order(d, i, y) == 1).collect();
        let free = ys.iter().any(|&y| d.neighbors(y).len() == 1);
        let on_carbon = ys.iter().any(|&y| d.neighbors(y).iter().any(|&r| r != i && d.atoms[r].el != 7));
        // (An ester of an acid that comes after this one, such as a hydrazonic acid, is not senior.)
        let standing = |c: usize| crate::iupac::acid_standing(d, c);
        if !crate::smallacids::off() && !halide && !free && sites.iter().any(|s| standing(s.c).zip(standing(i)).is_some_and(|(own, other)| own < other)) {
            return false;
        }
        match d.atoms[i].el {
            6 if double && !ys.is_empty() => {
                let carbonic = nb.len() == 3 && nb.iter().all(|&z| d.atoms[z].el != 6);
                // (R–CO–O–N is a ketone's group, P-65.6.3.4.1.)
                free || on_carbon && (halide || !carbonic)
            }
            16 | 34 | 52 => double && (free || halide && on_carbon),
            5 | 15 | 33 | 51 => free || halide && on_carbon,
            _ => false,
        }
    })
}

/// The preferred name of an ester or halide of such an acid, or of several alike.
pub(crate) fn name(d: &Doc) -> Option<String> {
    // The two acid groups of an azine are not two of one acid: one of them is the parent, and the
    // other is a group on its nitrogen atom, "N-[chloro(phenyl)methylidene]benzenecarbohydrazonoyl
    // chloride".
    let azine = |a: usize| -> Option<usize> {
        let x = d.neighbors(a).into_iter().find(|&x| d.atoms[x].el == 7 && order(d, a, x) == 2)?;
        let y = d.neighbors(x).into_iter().find(|&y| y != a && d.atoms[y].el == 7 && order(d, x, y) == 1)?;
        d.neighbors(y).into_iter().find(|&b| b != x && d.atoms[b].el == 6 && order(d, y, b) == 2)
    };
    let pair = (0..d.atoms.len()).filter(|&c| !crate::smallacids::off() && site_at(d, c).is_some()).find_map(|c| azine(c).filter(|&b| b > c && site_at(d, b).is_some()).map(|b| [c, b]));
    match pair {
        Some([a, b]) => [(a, b), (b, a)].into_iter().filter_map(|two| name_of(d, Some(two))).min_by_key(|n| crate::iupac::without_descriptors(n)),
        None => name_of(d, None),
    }
}

/// As `name`, for all the acid groups, or with the first of the two of an azine as the parent.
fn name_of(d: &Doc, only: Option<(usize, usize)>) -> Option<String> {
    if d.atoms.len() > 250 || crate::iupac::names_a_unit() || d.atoms.iter().any(|a| a.isotope != 0 || a.radical != 0) {
        return None;
    }
    let mut sites: Vec<Site> = (0..d.atoms.len()).filter(|&c| only.is_none_or(|o| o.0 == c)).filter_map(|c| site_at(d, c)).collect();
    // The esters are the senior ones.
    if sites.iter().any(|s| s.r.is_some()) {
        sites.retain(|s| s.r.is_some());
    }
    // Of unlike esters those of the senior acid: an imidic acid, one with sulfur, a hydrazonic
    // acid, "methyl (5Ξ)-5-hydrazinylidene-5-methoxypentanimidate" (P-43.1, Table 4.3).
    if !crate::smallacids::off() && only.is_none() && sites.iter().all(|s| s.r.is_some()) {
        let best = sites.iter().filter_map(|s| crate::iupac::acid_standing(d, s.c)).min();
        sites.retain(|s| best.is_none() || crate::iupac::acid_standing(d, s.c) == best);
    }
    let first = sites.first()?;
    let (halide, hydrazone, el) = (first.r.is_none(), first.hydrazone, d.atoms[first.y].el);
    // A cyanide of such an acid is a nitrile beside an amide: "2-cyano-2-(methoxyimino)acetamide".
    let amide = |c: usize| {
        let nb = d.neighbors(c);
        d.atoms[c].el == 6 && !atom_in_ring(d, c) && nb.iter().any(|&o| d.atoms[o].el == 8 && order(d, c, o) == 2) && nb.iter().any(|&n| d.atoms[n].el == 7 && order(d, c, n) == 1 && !atom_in_ring(d, n))
    };
    if halide && el == 6 && (0..d.atoms.len()).any(amide) {
        return None;
    }
    if sites.len() > 4 || d.fragments().len() != 1 || !balanced(d) || sites.iter().any(|s| s.hydrazone != hydrazone || !halide && d.atoms[s.y].el != el) {
        return None;
    }
    if beside_senior(d, &sites, halide, only.map(|o| o.1)) || halide && only.is_none() && acyl_centre_count(d) != sites.len() {
        return None;
    }
    let mut u = d.clone();
    let mut gone: HashSet<usize> = HashSet::new();
    let (mut alkyls, mut classes) = (Vec::new(), Vec::new());
    for s in &sites {
        u.atoms[s.y].el = 8;
        u.atoms[s.y].charge = 0;
        if let Some(r) = s.r {
            let (_, side) = sides_of(d, s.y, r)?;
            if sites.iter().any(|t| side.contains(&t.c)) {
                return None;
            }
            alkyls.push(group_name(d, s.y, r)?);
            gone.extend(side);
        }
        if let Some((k, atoms)) = &s.class {
            classes.push(*k);
            gone.extend(&atoms[1..]);
        }
    }
    if alkyls.iter().any(|a| *a != alkyls[0]) {
        return None;
    }
    u.remove_atoms(&gone);
    let kept: Vec<usize> = (0..d.atoms.len()).filter(|i| !gone.contains(i)).collect();
    let acid = name_part(d, &u, &kept)?;
    let word = if hydrazone { "hydrazon" } else { "imid" };
    // (The acid of a multiplied name ends inside its marks: "4,4′-oxybis[(Z)-N-hydroxybenzene-1-
    // carboximidoyl] dichloride".)
    let core = if crate::smallacids::off() { acid.as_str() } else { acid.trim_end_matches([')', ']', '}']) };
    let marks = &acid[core.len()..];
    let stem = core.strip_suffix(&format!("{word}ic acid"))?;
    if halide {
        let words = acyl_class_words(&classes);
        let plain = checked(d, nest_enclosures(&format!("{stem}{word}oyl{marks} {words}")));
        // (The units of an acid with a multiplied name do not say the configuration that only the
        // halide keeps: "4,4′-oxybis[(Ξ)-N-hydroxybenzene-1-carboximidoyl] dichloride".)
        let found: Vec<char> = sites.iter().filter_map(|s| d.neighbors(s.c).into_iter().find(|&n| d.atoms[n].el == 7 && order(d, s.c, n) == 2).and_then(|n| crate::cip::descriptors(d).bond(s.c, n))).collect();
        return plain.or_else(|| {
            let open = stem.rfind("bis(").filter(|_| marks == ")" && sites.len() == 2 && found.len() == 2 && found[0] == found[1])? + 3;
            checked(d, nest_enclosures(&format!("{}[({})-{}{word}oyl] {words}", &stem[..open], crate::cip::written(found[0]), &stem[open + 1..])))
        });
    }
    let infix = INFIX.iter().find(|x| x.1 == el).map_or("", |x| x.0);
    let end = match stem.strip_suffix("di") {
        // "diethyl butanebis(imidothioate)".
        Some(chain) if !infix.is_empty() => format!("{chain}bis({word}{infix}ate)"),
        _ => format!("{stem}{word}{infix}ate{marks}"),
    };
    checked(d, nest_enclosures(&format!("{} {end}", ester_words(alkyls).join(" "))))
}

/// The prefix of a carbon atom with a group on a chalcogen atom, or a halogen atom, and an
/// imino group, from the names of the two (P-65.1.3.1.2, P-65.2.1.5):
/// "(C-methoxy-N-phenylcarbonimidoyl)", "carbonochloridimidoyl",
/// "(N-hydroxycarbonochloridimidoyl)".
pub(crate) fn prefix(imino: &str, other: &str) -> Option<String> {
    let (ez, imino) = ["(E)-", "(Z)-", "(Ξ)-"].iter().find_map(|z| imino.strip_prefix(z).map(|r| (*z, r))).unwrap_or(("", imino));
    let on_n = imino.strip_suffix("imino").filter(|g| !g.ends_with('-') && !g.ends_with("di"))?;
    let mut list: Vec<(String, String)> = Vec::new();
    if !on_n.is_empty() {
        list.push(("N".to_string(), crate::iupac::paren_if_complex(on_n)));
    }
    let word = if let Some(k) = ["fluoro", "chloro", "bromo", "iodo"].iter().position(|h| *h == other) {
        format!("carbono{}imidoyl", ACYL_CLASSES[k].1)
    } else if ["oxy", "sulfanyl", "selanyl", "tellanyl"].iter().any(|e| other.ends_with(e)) {
        list.push(("C".to_string(), crate::iupac::paren_if_complex(other)));
        "carbonimidoyl".to_string()
    } else {
        return None;
    };
    list.sort_by(|p, q| crate::iupac::alpha_cmp(&p.1, &q.1).then(p.0.cmp(&q.0)));
    let front = crate::iupac::assemble_list(&list, false);
    // (The letters stand in the order of the alphabet: "C,N-dimethoxycarbonimidoyl".)
    let front = if crate::smallacids::off() { front } else { front.replacen("N,C-", "C,N-", 1) };
    Some(if ez.is_empty() && front.is_empty() { word } else { format!("({ez}{front}{word})") })
}

// ---------------------------------------------------------------- name to structure

/// The SMILES of such a prefix, and of an imidoyl group with a group on its nitrogen atom:
/// "c-methoxy-n-phenylcarbonimidoyl", "n-hydroxybenzenecarboximidoyl". `plain` reads a group
/// without one.
pub(crate) fn prefix_smiles(w: &str, plain: &dyn Fn(&str) -> Option<String>) -> Option<String> {
    let one = |t: &str| groups(t, Some(1)).filter(|g| g.len() == 1 && !g[0].is_empty() && !g[0].starts_with(['=', '#']) && !g[0].contains('.')).map(|mut g| g.remove(0));
    for (word, hal) in [("carbonimidoyl", ""), ("carbonofluoridimidoyl", "(F)"), ("carbonochloridimidoyl", "(Cl)"), ("carbonobromidimidoyl", "(Br)"), ("carbonoiodidimidoyl", "(I)")] {
        let Some(head) = w.strip_suffix(word) else { continue };
        let (mut on_c, mut on_n) = (Vec::new(), Vec::new());
        for (ls, text) in on_letters(head.trim_end_matches('-')) {
            let gs = groups(&text, Some(ls.len()))?;
            if gs.len() != ls.len() {
                return None;
            }
            for (l, g) in ls.into_iter().zip(gs) {
                if l == 'c' { &mut on_c } else { &mut on_n }.push(format!("({g})"));
            }
        }
        if on_n.len() > 1 || on_c.len() != hal.is_empty() as usize {
            return None;
        }
        return Some(format!("C(=N{}){hal}{}", on_n.concat(), on_c.concat()));
    }
    // (A carbamimidoyl group's nitrogen atoms have letters of their own.)
    let rest = w.strip_prefix("n-").filter(|_| !w.contains("carbam"))?;
    rest.char_indices().skip(2).find_map(|(k, _)| {
        let base = rest[k..].trim_start_matches('-');
        if !["methan", "ethan", "propan", "butan", "benz", "acet", "form"].iter().any(|b| base.starts_with(b)) && !base.starts_with(|c: char| c.is_ascii_digit()) && !base.contains("carb") {
            return None;
        }
        let g = one(rest[..k].trim_end_matches('-'))?;
        let (from, to) = if base.ends_with("hydrazonoyl") { ("C(=NN)", format!("C(=NN({g}))")) } else { ("C(=N)", format!("C(=N({g}))")) };
        plain(base).filter(|p| p.starts_with(from)).map(|p| p.replacen(from, &to, 1))
    })
}

/// `text` cut at the letters C and N that stand outside brackets: "c,n-dihydroxy",
/// "c-methoxy-n-phenyl".
fn on_letters(text: &str) -> Vec<(Vec<char>, String)> {
    let mut out: Vec<(Vec<char>, String)> = Vec::new();
    let mut depth = 0i32;
    let mut i = 0;
    while i < text.len() {
        let c = text[i..].chars().next().unwrap_or(' ');
        if depth == 0 && (i == 0 || text[..i].ends_with('-')) {
            if let Some((l, ls)) = [("c,n-", vec!['c', 'n']), ("n,c-", vec!['n', 'c']), ("c-", vec!['c']), ("n-", vec!['n'])].into_iter().find(|x| text[i..].starts_with(x.0)) {
                if let Some(last) = out.last_mut() {
                    last.1.truncate(last.1.trim_end_matches('-').len());
                }
                out.push((ls, String::new()));
                i += l.len();
                continue;
            }
        }
        depth += match c {
            '(' | '[' | '{' => 1,
            ')' | ']' | '}' => -1,
            _ => 0,
        };
        if let Some(last) = out.last_mut() {
            last.1.push(c);
        }
        i += c.len_utf8();
    }
    out
}

/// The acids with names of their own, by the word before "imidic" (with an "o" before
/// "hydrazonic" and "hydroximic"), and the beginning of the thioamide's name.
const STEMS: &[(&str, &str)] = &[
    ("form", "methane"),
    ("acet", "ethane"),
    ("propion", "propane"),
    ("butyr", "butane"),
    ("isobutyr", "2-methylpropane"),
    ("valer", "pentane"),
    ("isovaler", "3-methylbutane"),
    ("pival", "2,2-dimethylpropane"),
    ("acryl", "prop-2-ene"),
    ("methacryl", "2-methylprop-2-ene"),
    ("croton", "but-2-ene"),
    ("cinnam", "3-phenylprop-2-ene"),
    ("oxal", "ethanedi"),
    ("malon", "propanedi"),
    ("succin", "butanedi"),
    ("glutar", "pentanedi"),
    ("adip", "hexanedi"),
    ("pimel", "heptanedi"),
    ("suber", "octanedi"),
    ("azela", "nonanedi"),
    ("sebac", "decanedi"),
    ("benz", "benzenecarbo"),
    ("o-tolu", "2-methylbenzenecarbo"),
    ("m-tolu", "3-methylbenzenecarbo"),
    ("p-tolu", "4-methylbenzenecarbo"),
    ("p-anis", "4-methoxybenzenecarbo"),
    ("1-naphth", "naphthalene-1-carbo"),
    ("2-naphth", "naphthalene-2-carbo"),
    ("picolin", "pyridine-2-carbo"),
    ("nicotin", "pyridine-3-carbo"),
    ("isonicotin", "pyridine-4-carbo"),
    ("2-fur", "furan-2-carbo"),
    ("phthal", "benzene-1,2-dicarbo"),
    ("isophthal", "benzene-1,3-dicarbo"),
    ("terephthal", "benzene-1,4-dicarbo"),
];

/// The systematic name of an amidine or amide oxime named on an acid's retained stem:
/// "2-phenylacetimidamide", "benzamidine", "N-phenylpicolinimidamide", "nicotinamidoxime".
fn amidine(plain: &str) -> Option<String> {
    let (h, oxime) = [("imidamide", false), ("amidine", false), ("amidoxime", true)].iter().find_map(|(w, o)| plain.strip_suffix(w).map(|h| (h, *o)))?;
    let (old, new) = STEMS.iter().filter(|s| h.ends_with(s.0)).max_by_key(|s| s.0.len())?;
    let front = &h[..h.len() - old.len()];
    let word = match new.strip_suffix('e') {
        Some(w) => format!("{w}imidamide"),
        None if new.ends_with("carbo") => format!("{new}ximidamide"),
        None => format!("{new}imidamide"),
    };
    // "N,N″-(pyridine-2,6-diyl)dibenzimidamide".
    let (front, word) = match front.strip_suffix("di").filter(|f| f.ends_with([')', ']'])) {
        Some(f) => (f, format!("di({word})")),
        None => (front, word),
    };
    let hydroxy = if !oxime {
        ""
    } else if front.is_empty() || front.starts_with(|c: char| c.is_ascii_digit()) {
        "n'-hydroxy"
    } else {
        return None;
    };
    let hyphen = |a: &str, b: &str| !a.is_empty() && !a.ends_with('-') && b.starts_with(|c: char| c.is_ascii_digit());
    let front = format!("{hydroxy}{}{front}", if hyphen(hydroxy, front) { "-" } else { "" });
    let dash = if hyphen(&front, &word) { "-" } else { "" };
    Some(format!("{front}{dash}{word}"))
}

/// The acid a word names: the thioamide's name without its ending, how many groups there are,
/// and what the acid has in the places of its oxygen atoms.
struct Acid {
    amide: String,
    want: usize,
    hydrazone: bool,
    y: u8,
}

/// `s` with the primes taken from the letters N that stand outside brackets.
fn unprimed(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    let mut depth = 0i32;
    for c in s.chars() {
        depth += match c {
            '(' | '[' | '{' => 1,
            ')' | ']' | '}' => -1,
            _ => 0,
        };
        if c == '′' && depth == 0 && out.ends_with('n') {
            continue;
        }
        out.push(c);
    }
    out
}

/// The acid of a word without its ending "ic", "ate" or "oyl".
fn acid(w: &str) -> Option<Acid> {
    let (w, mut y) = INFIX.iter().find_map(|(x, el)| w.strip_suffix(x).map(|h| (h, *el))).unwrap_or((w, 8));
    let (h, hydrazone, hydroxy) = if let Some(h) = w.strip_suffix("imid") {
        (h, false, false)
    } else if let Some(h) = w.strip_suffix("hydrazon") {
        (h, true, false)
    } else {
        (w.strip_suffix("hydroxim").or_else(|| w.strip_suffix("hydroxam"))?, false, true)
    };
    if (h.contains("hydrazinecarb") || h.contains("hydrazine-1-carb")) && crate::smallacids::off() {
        return None;
    }
    let h = if hydrazone { unprimed(h) } else { h.to_string() };
    let linked = hydrazone || hydroxy;
    let systematic = || -> Option<String> {
        if let Some(r) = h.strip_suffix(if linked { "carbo" } else { "carbox" }).or_else(|| h.strip_suffix("carb").filter(|_| !linked)) {
            return Some(format!("{r}carbo"));
        }
        let chain = |t: &str| ["ane", "ene", "yne"].iter().any(|e| t.ends_with(e));
        if h.strip_suffix("di").is_some_and(chain) {
            return Some(h.clone());
        }
        // "ethan(imidic)", "ethane(hydrazonic)", "ethano(hydroximic)".
        let full = if hydrazone || hydroxy && h.ends_with('e') { h.clone() } else { format!("{}e", if hydroxy { h.strip_suffix('o')? } else { &h }) };
        chain(&full).then_some(full)
    };
    let mut retained = || -> Option<String> {
        let h = if linked { h.strip_suffix('o')? } else { &h };
        let (old, new) = STEMS.iter().filter(|s| h.ends_with(s.0)).max_by_key(|s| s.0.len())?;
        let mut front = &h[..h.len() - old.len()];
        // "thioacetimidate", "n-phenylthiobenzimidate".
        if let Some(r) = front.strip_suffix("thio").filter(|r| y == 8 && (r.is_empty() || r.ends_with(['-', ')', ']']) || r.ends_with("fluoro") || r.starts_with("n-"))) {
            front = r;
            y = 16;
        }
        let hyphen = !front.is_empty() && !front.ends_with('-') && new.starts_with(|c: char| c.is_ascii_digit());
        Some(format!("{front}{}{new}", if hyphen { "-" } else { "" }))
    };
    let mut amide = systematic().or_else(&mut retained)?;
    if hydroxy {
        amide = format!("n-hydroxy{}{amide}", if amide.starts_with(|c: char| c.is_ascii_digit()) { "-" } else { "" });
    }
    let core = amide.strip_suffix("carbo").unwrap_or(&amide);
    let want = [("tetra", 4), ("tri", 3), ("di", 2)].iter().find(|m| core.ends_with(m.0)).map_or(1, |m| m.1);
    Some(Acid { amide, want, hydrazone, y })
}

/// The acid carbon atoms of a thioamide or selenoamide: the carbon atom, the chalcogen on its
/// double bond, and the amide's nitrogen atom, which has a hydrogen atom left.
fn amides(d: &Doc, el: u8) -> Vec<[usize; 3]> {
    (0..d.atoms.len())
        .filter(|&c| d.atoms[c].el == 6 && !atom_in_ring(d, c))
        .filter_map(|c| {
            let nb = d.neighbors(c);
            let x = *nb.iter().find(|&&x| d.atoms[x].el == el && order(d, c, x) == 2 && d.neighbors(x).len() == 1)?;
            // (Not a nitrogen atom of the hydride that carries the acid: "diazenecarbothioamide".)
            let of_hydride = |n: usize| !crate::smallacids::off() && crate::iupac::acid_on_hydride(d, n, c);
            let mut ns: Vec<usize> = nb.into_iter().filter(|&n| d.atoms[n].el == 7 && order(d, c, n) == 1 && !atom_in_ring(d, n)).collect();
            // (That of a thiohydrazide is the amide's own: "N-aminobenzenecarbothioamide".)
            if ns.len() > 1 {
                ns.retain(|&n| !of_hydride(n));
            }
            let [n] = ns[..] else { return None };
            Some([c, x, n])
        })
        .collect()
}

/// The class words at the end of a halide's name: "chloride", "dibromide".
fn classes(w: &str) -> Option<Vec<usize>> {
    ACYL_CLASSES.iter().enumerate().find_map(|(k, c)| {
        let n = ["", "di", "tri", "tetra"].iter().position(|m| Some(*m) == w.strip_suffix(c.0))?;
        Some(vec![k; n + 1])
    })
}

/// "n,o-bis(trimethylsilyl)acetamide": the ester of the amide's other form.
fn on_both(t: &str) -> Option<String> {
    let r = t.strip_prefix("n,o-bis(")?;
    let close = crate::readwords::level_end(&r.replace(' ', "_"), 0);
    let (group, tail) = (r.get(..close)?, r.get(close + 1..)?);
    Some(format!("{group} n-({group}){}imidate", tail.strip_suffix("amide")?))
}

/// The structure of one of these names, lower-cased and without stereodescriptors.
pub(crate) fn structure(plain: &str) -> Option<Doc> {
    if let Some(n) = amidine(plain) {
        return crate::names::name_to_structure(&n);
    }
    // "N-hydroxycyclopropanecarbonimidoyl chloride": the carbon atom counted as an acid of its
    // own, on a ring's name.
    if let Some((front, hal)) = plain.rsplit_once("carbonimidoyl ") {
        let ring = front.ends_with(|c: char| c.is_ascii_digit() || c == 'e') || front.strip_suffix('-').is_some_and(|f| f.ends_with(|c: char| c.is_ascii_digit()));
        if ring && classes(hal).is_some_and(|k| k.len() == 1) {
            return structure(&format!("{front}carboximidoyl {hal}"));
        }
    }
    let both = on_both(plain);
    let plain = both.as_deref().unwrap_or(plain);
    if !["imid", "hydrazon", "hydroxim", "hydroxam"].iter().any(|w| plain.contains(w)) {
        return None;
    }
    let t = plain.replace(['\'', '’'], "′").replace('″', "′′");
    let mut words = split_words(&t);
    let last = words.pop()?;
    // A hydroxamic acid is an amide of hydroxylamine: "2-chlorobenzenecarbohydroxamic acid".
    if last == "acid" && words.last().is_some_and(|w| w.ends_with("hydroxamic")) {
        let a = acid(words.pop()?.strip_suffix("ic")?).filter(|a| words.is_empty() && a.y == 8)?;
        let x = if a.amide.ends_with("carbo") { "x" } else { "" };
        return crate::names::name_to_structure(&format!("{}{x}amide", a.amide.strip_suffix('e').unwrap_or(&a.amide)));
    }
    let mut hal: Option<Vec<usize>> = None;
    let mut esters: Vec<String> = Vec::new();
    let acid = if last == "acid" {
        acid(words.pop()?.strip_suffix("ic")?)?
    } else if let Some(ks) = classes(last) {
        hal = Some(ks);
        acid(words.pop()?.strip_suffix("oyl")?)?
    } else {
        let bis = INFIX.iter().find_map(|(x, _)| last.strip_suffix(&format!("bis(imid{x}ate)")).map(|h| format!("{h}diimid{x}ate")));
        let a = acid(bis.as_deref().unwrap_or(last).strip_suffix("ate")?)?;
        for w in words.drain(..) {
            for (l, g) in esters_of(w)? {
                let el = match l {
                    None => a.y,
                    Some("O") => 8,
                    Some("S") => 16,
                    Some("[Se]") => 34,
                    _ => 52,
                };
                esters.push(g.filter(|_| el == a.y)?);
            }
        }
        if esters.len() != a.want || esters.iter().any(|g| *g != esters[0]) {
            return None;
        }
        a
    };
    if !words.is_empty() || hal.as_ref().is_some_and(|h| h.len() != acid.want || acid.y != 8) {
        return None;
    }
    // The selenoamide where the name has a thioamide group of its own.
    let (mut d, found) = [("thioamide", 16u8), ("selenoamide", 34)].iter().find_map(|(w, el)| {
        let d = crate::names::name_to_structure(&format!("{}{w}", acid.amide))?;
        let found = amides(&d, *el);
        (found.len() == acid.want).then_some((d, found))
    })?;
    for (i, [c, x, n]) in found.into_iter().enumerate() {
        let groups: Vec<usize> = d.neighbors(n).into_iter().filter(|&z| z != c).collect();
        if groups.len() > if acid.hydrazone { 2 } else { 1 } {
            return None;
        }
        let k = d.find_bond(c, n)?;
        d.bonds[k].order = 2;
        let k = d.find_bond(c, x)?;
        d.bonds[k].order = 1;
        if acid.hydrazone {
            // The groups are those of the hydrazone's other nitrogen atom.
            let far = d.add_atom(d.atoms[n].pos, 7);
            for z in groups {
                let k = d.find_bond(n, z)?;
                let b = &mut d.bonds[k];
                if b.a == n {
                    b.a = far;
                } else {
                    b.b = far;
                }
            }
            d.add_bond(n, far, 1, Stereo::None)?;
        }
        d.atoms[x].el = acid.y;
        if let Some(h) = &hal {
            put_acyl_class(&mut d, x, h[i])?;
        } else if !esters.is_empty() {
            let open = d.add_atom(d.atoms[x].pos, 85);
            d.add_bond(x, open, 1, Stereo::None)?;
        }
    }
    let smi = formats::write_smiles(&d);
    let smi = if esters.is_empty() { smi } else { hang(&smi, &esters)? };
    if smi.contains(OPEN) {
        return None;
    }
    formats::parse_smiles(&smi).ok()
}
