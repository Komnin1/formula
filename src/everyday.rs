//! Older names of whole classes of compounds that chemists still write, put into the reader's own
//! words: thio and seleno acids by the usual name of the acid ("thionicotinamide", "S-methyl
//! thiobutyrate"), the sulfenic acids and their kin ("methanesulfenyl chloride", "N-cyclohexyl-2-
//! benzothiazolesulfenamide"), alkoxides with groups of their own ("sodium 4-nitrophenoxide",
//! "tetrabutyl titanate"), esters of organometal groups ("tributyltin benzoate"), and older
//! words for groups ("boryl", "nitroxy", "phenylselenyl", "para-").

use crate::doc::Doc;
use crate::formats;
use crate::readmore::{Reader, SIMPLE, is_locant, parts, words};

/// The name without `end`, whatever the size of its letters.
fn cut<'a>(name: &'a str, end: &str) -> Option<&'a str> {
    let k = name.len().checked_sub(end.len())?;
    (name.is_char_boundary(k) && name[k..].eq_ignore_ascii_case(end)).then(|| &name[..k])
}

/// A multiplying prefix in front of a group's name and the number it stands for: "di", "tetra".
fn counted(t: &str) -> (usize, &str) {
    for (w, n) in [("bis", 2), ("tris", 3), ("tetrakis", 4), ("di", 2), ("tri", 3), ("tetra", 4), ("penta", 5), ("hexa", 6)] {
        if let Some(r) = t.strip_prefix(w) {
            let marked = w.ends_with("is");
            if let Some(g) = r.strip_prefix('(').and_then(|g| g.strip_suffix(')')) {
                return (n, g);
            }
            if !marked {
                return (n, r.trim_start_matches('-'));
            }
        }
    }
    (1, t)
}

// ---------------------------------------------------------------------------------------------
// Thio, seleno and telluro acids by the usual names of the acids
// ---------------------------------------------------------------------------------------------

/// The acids that take "thio" in front of their usual name: the stem before "ic acid" and "ate",
/// that before "amide", and the parent before the suffix, with "carbo" where the acid group is on
/// a ring.
const ACIDS: &[(&str, &str, &str)] = &[
    ("form", "form", "methane"),
    ("acet", "acet", "ethane"),
    ("propion", "propion", "propane"),
    ("butyr", "butyr", "butane"),
    ("isobutyr", "isobutyr", "2-methylpropane"),
    ("valer", "valer", "pentane"),
    ("isovaler", "isovaler", "3-methylbutane"),
    ("pival", "pival", "2,2-dimethylpropane"),
    ("acryl", "acryl", "prop-2-ene"),
    ("methacryl", "methacryl", "2-methylprop-2-ene"),
    ("cinnam", "cinnam", "(2E)-3-phenylprop-2-ene"),
    ("cinnam", "cinn", "(2E)-3-phenylprop-2-ene"),
    ("laur", "laur", "dodecane"),
    ("myrist", "myrist", "tetradecane"),
    ("palmit", "palmit", "hexadecane"),
    ("stear", "stear", "octadecane"),
    ("propano", "propan", "propane"),
    ("butano", "butan", "butane"),
    ("pentano", "pentan", "pentane"),
    ("hexano", "hexan", "hexane"),
    ("heptano", "heptan", "heptane"),
    ("octano", "octan", "octane"),
    ("nonano", "nonan", "nonane"),
    ("decano", "decan", "decane"),
    ("dodecano", "dodecan", "dodecane"),
    ("benzo", "benz", "benzene-1-carbo"),
    ("nicotin", "nicotin", "pyridine-3-carbo"),
    ("isonicotin", "isonicotin", "pyridine-4-carbo"),
    ("picolin", "picolin", "pyridine-2-carbo"),
];

/// What the suffix of such an acid is.
#[derive(Clone, Copy, PartialEq)]
enum Class {
    Acid,
    Ate,
    Amide,
    Anilide,
}

/// "N-methylthioacetamide", "4-chlorothiobenzoic acid", "trifluorothioacetic acid", "S-methyl
/// thiobutyrate", "O-ethyl thionobenzoate": thio acids by the usual name of the acid. Where "thio"
/// may belong to the group in front of it as well ("methylthioacetic acid") the name is left as
/// it is.
pub(crate) fn thio_acids(name: &str) -> Option<String> {
    let low = name.to_ascii_lowercase();
    if !["thio", "seleno", "telluro"].iter().any(|w| low.contains(w)) {
        return None;
    }
    if let Some(n) = thiohydantoin(name, &low) {
        return Some(n);
    }
    let ws = words(name);
    let letter = |w: &String| ["S-", "O-", "Se-", "Te-", "S,S", "O,O", "Se,Se", "S,O", "O,S"].iter().any(|l| w.starts_with(l));
    let lettered = ws.iter().any(letter);
    let linked = ws.iter().any(|w| w.to_ascii_lowercase().trim_end_matches(')').ends_with("ylene") || w.contains("diyl"));
    for (k, w) in ws.iter().enumerate() {
        let Some((new, on)) = thio_word(w, lettered, linked) else { continue };
        let mut all = ws.clone();
        all[k] = new;
        // ("methyl thionobenzoate": "thiono" and "thiol" say the letter of the ester group.)
        if let Some(l) = on.filter(|_| !lettered && k > 0) {
            let g = all[k - 1].clone();
            if g.to_ascii_lowercase().trim_end_matches([')', ']', '}']).ends_with("yl") {
                all[k - 1] = format!("{l}-{g}");
            }
        }
        return Some(all.join(" "));
    }
    None
}

/// "3-phenylthiohydantoin", "5-methyl-3-phenyl-2-thiohydantoin": the sulfur atom is the ring's.
fn thiohydantoin(name: &str, low: &str) -> Option<String> {
    let head = &name[..low.strip_suffix("thiohydantoin")?.len()];
    let head = head.strip_suffix("-2-").unwrap_or(head);
    if head.is_empty() || head == "2-" {
        return None;
    }
    let head = match head.to_ascii_lowercase().as_str() {
        "phenyl" | "methyl" => format!("3-{head}"),
        _ => head.to_string(),
    };
    (head.ends_with(['l', ')', ']']) && parts(&head)?.iter().all(|p| !p.at.is_empty())).then(|| format!("{head}-2-sulfanylideneimidazolidin-4-one"))
}

/// One word of such a name in systematic words, and the letter that "thiono" or "thiol" says.
fn thio_word(w: &str, lettered: bool, linked: bool) -> Option<(String, Option<&'static str>)> {
    for m in ["bis(", "tris(", "tetrakis(", "di(", "tri("] {
        if let Some(inner) = w.strip_prefix(m).and_then(|r| r.strip_suffix(')')) {
            let (new, on) = thio_word(inner, lettered, linked)?;
            return on.is_none().then(|| (format!("{m}{new})"), None));
        }
    }
    const WORDS: [(&str, &str, Option<&str>); 6] = [("thiono", "thio", Some("O")), ("thiolo", "thio", Some("S")), ("thiol", "thio", Some("S")), ("thio", "thio", None), ("seleno", "seleno", None), ("telluro", "telluro", None)];
    let low = w.to_ascii_lowercase();
    for (stem, amide, parent) in ACIDS {
        for (end, class) in [("ic acid", Class::Acid), ("ate", Class::Ate), ("amide", Class::Amide), ("anilide", Class::Anilide)] {
            let of_amide = matches!(class, Class::Amide | Class::Anilide);
            let Some(front) = low.strip_suffix(end).and_then(|r| r.strip_suffix(if of_amide { amide } else { stem })) else { continue };
            let Some((old, infix, on)) = WORDS.iter().find(|x| front.ends_with(x.0)) else { continue };
            let head = &w[..front.len() - old.len()];
            if on.is_some() && of_amide {
                return None;
            }
            // ("dithiobenzoic acid" has its rule; "S,S'-ethylene dithioacetate" is two esters.)
            let (head, two) = match cut(head, "di") {
                Some(_) if of_amide || linked || ["form", "acet", "propion", "benzo"].contains(stem) => return None,
                Some(h) => (h, "di"),
                None => (head, ""),
            };
            if !of_the_acid(head, stem, of_amide, lettered || on.is_some()) {
                return None;
            }
            // ("N,N-dimethylchlorothioformamide" is the chloride of the carbamic acid.)
            if let Some(h) = cut(head, "chloro").filter(|_| *stem == "form" && class == Class::Amide) {
                return Some((format!("{h}thiocarbamoyl chloride"), None));
            }
            let mut head = head.strip_suffix('-').unwrap_or(head).to_string();
            // "dimethylthioformamide", as "dimethylformamide", has its groups on nitrogen.
            const ALKYL: [&str; 6] = ["dimethyl", "diethyl", "dipropyl", "diisopropyl", "dibutyl", "diisobutyl"];
            if of_amide && ALKYL.contains(&head.to_ascii_lowercase().as_str()) {
                head = format!("N,N-{head}");
            }
            if class == Class::Anilide {
                if !(head.is_empty() || head.eq_ignore_ascii_case("N-methyl") || head.eq_ignore_ascii_case("N-ethyl")) {
                    return None;
                }
                head = if head.is_empty() { "N-phenyl".to_string() } else { format!("{head}-N-phenyl") };
            }
            let suffix = match class {
                Class::Acid => match on {
                    Some(l) => format!("{two}{infix}ic {l}-acid"),
                    None => format!("{two}{infix}ic acid"),
                },
                Class::Ate => format!("{two}{infix}ate"),
                _ => format!("{infix}amide"),
            };
            let (first, parent) = match parent.strip_prefix("(2E)-") {
                // (The numbers of the groups on its ring are not those of the chain.)
                Some(_) if !head.is_empty() && !head.starts_with("N") => return None,
                Some(p) => ("(2E)-", p),
                None => ("", *parent),
            };
            let parent = if head.is_empty() { parent.replace("benzene-1-", "benzene") } else { parent.to_string() };
            let gap = if !head.is_empty() && parent.starts_with(|c: char| c.is_ascii_digit()) { "-" } else { "" };
            return Some((format!("{first}{head}{gap}{parent}{suffix}"), *on));
        }
    }
    None
}

/// Whether the "thio" after these prefixes belongs to the acid and not to the last group:
/// "4-chlorothiobenzoic acid", "N-methylthioacetamide", "2,2-dimethylthiopropionamide", "2-(4-
/// chlorophenyl)thioacetamide", but not "methylthioacetic acid".
fn of_the_acid(head: &str, stem: &str, amide: bool, lettered: bool) -> bool {
    if head.is_empty() {
        return true;
    }
    let low = head.to_ascii_lowercase();
    if let Some(h) = low.strip_suffix('-') {
        // ("2-thiobenzoic acid" has a sulfanyl group; "4-chloro-thiobenzoic acid" has not.)
        return !h.rsplit(['-', ',']).next().is_some_and(is_locant) && !h.ends_with(|c: char| c.is_ascii_digit() || c == '\'') && h != "n";
    }
    let Some(ps) = parts(head) else { return false };
    let Some(last) = ps.last() else { return false };
    if lettered {
        return true;
    }
    let g = last.group.to_ascii_lowercase();
    let on_n = !last.at.is_empty() && last.at.iter().all(|l| l.starts_with(['N', 'n'])) || g.starts_with("n-") || g.starts_with("n,n-");
    if on_n {
        return true;
    }
    let bare = g.trim_end_matches([')', ']', '}']);
    let marked = bare.len() < g.len();
    const OTHER: [&str; 17] = [
        "chloro", "bromo", "fluoro", "iodo", "nitro", "cyano", "hydroxy", "oxy", "amino", "amido", "azido", "carboxy", "carboxylato", "sulfo", "mercapto", "oxo", "imino",
    ];
    if OTHER.iter().any(|w| bare.ends_with(w)) {
        // ("phenyl chlorothioformate" has its own rule.)
        return stem != "form" || amide;
    }
    // Two or three like groups would be "bis(methylthio)".
    let (n, one) = counted(&g);
    if n > 1 && last.at.len() != 1 && SIMPLE.contains(&one) {
        return true;
    }
    if !amide {
        return marked && !bare.ends_with("yl");
    }
    const ARYL: [&str; 9] = ["phenyl", "tolyl", "naphthyl", "pyridyl", "thienyl", "furyl", "benzoyl", "anisyl", "biphenylyl"];
    matches!(stem, "benzo" | "isonicotin") || stem != "form" && (marked || ARYL.iter().any(|a| g.ends_with(a)))
}

// ---------------------------------------------------------------------------------------------
// Other names that would be read as another compound
// ---------------------------------------------------------------------------------------------

/// The groups that protect an amine, by their letters, in words and as SMILES.
const PROTECTING: [(&str, &str, &str); 6] = [
    ("boc", "tert-butoxycarbonyl", "C(=O)OC(C)(C)C"), ("cbz", "(benzyloxy)carbonyl", "C(=O)OCc1ccccc1"), ("fmoc", "[(9H-fluoren-9-yl)methoxy]carbonyl", "C(=O)OCC1c2ccccc2-c2ccccc12"),
    ("alloc", "(allyloxy)carbonyl", "C(=O)OCC=C"), ("troc", "(2,2,2-trichloroethoxy)carbonyl", "C(=O)OCC(Cl)(Cl)Cl"), ("teoc", "[2-(trimethylsilyl)ethoxy]carbonyl", "C(=O)OCC[Si](C)(C)C"),
];

/// "Boc-tyramine", "Boc-4-piperidone", "Cbz-tryptamine", "Boc-indole": the protecting group is on
/// the nitrogen atom that has a hydrogen atom, an amine before an aniline, that before an amide;
/// "Boc-phenol": on the oxygen atom where there is no such nitrogen atom. None where two places
/// that are not alike are left, and where the name is read so as it stands.
pub(crate) fn protected(name: &str, reader: Reader) -> Option<Doc> {
    let low = name.to_ascii_lowercase();
    let from = if low.starts_with("n-") { 2 } else { 0 };
    let (word, _, group) = PROTECTING.iter().find(|g| low[from..].strip_prefix(g.0).is_some_and(|r| r.starts_with('-')))?;
    let rest = name.get(from + word.len() + 1..)?;
    // (An amine of some size: "Boc-Cl" and "Boc-NH-" have their own rules.)
    if rest.len() < 5 {
        return None;
    }
    let d = formats::expand_labels(&reader(rest).or_else(|| crate::readmore::read(rest, reader))?);
    if d.fragments().len() != 1 || d.atoms.iter().any(|a| a.charge != 0 || a.el == 0) {
        return None;
    }
    let order = |a: usize, b: usize| d.find_bond(a, b).map_or(0, |k| d.bonds[k].order);
    let rank = |n: usize| -> u8 {
        let near = d.neighbors(n);
        let double = |c: usize, els: &[u8]| d.neighbors(c).into_iter().any(|x| x != n && order(c, x) > 1 && els.contains(&d.atoms[x].el));
        if near.iter().any(|&c| double(c, &[8, 16, 34])) {
            3
        } else if near.iter().any(|&c| double(c, &[7])) {
            2
        } else if near.iter().any(|&c| double(c, &[6])) {
            1
        } else {
            0
        }
    };
    let bearing = |el: u8| -> Vec<usize> { (0..d.atoms.len()).filter(|&a| d.atoms[a].el == el && d.implicit_h(a) > 0 && d.neighbors(a).iter().all(|&x| order(a, x) == 1)).collect() };
    let mut at = bearing(7);
    if at.is_empty() && from == 0 {
        at = bearing(8);
    }
    let least = at.iter().map(|&a| rank(a)).min()?;
    at.retain(|&a| rank(a) == least);
    // (An acid does not take it on its oxygen atom.)
    if d.atoms[at[0]].el == 8 && (least == 3 || at.len() > 1) || at.len() > 6 {
        return None;
    }
    let host = formats::parse_smiles(&format!("[Po]{group}")).ok()?;
    let with = |a: usize| -> Option<Doc> {
        let mut e = d.clone();
        e.atoms[a].hydrogens = None;
        let base = e.atoms.len();
        e.merge(&host, egui::vec2(crate::doc::BOND_LEN * 6.0 * (base as f32), 0.0));
        e.bonds.push(crate::doc::Bond { a, b: base + 1, order: 1, stereo: Default::default(), dbl: Default::default(), color: None, extra: None });
        e.remove_atoms(&[base].into_iter().collect());
        crate::readusual::redrawn(&e)
    };
    let all: Vec<Doc> = at.iter().map(|&a| with(a)).collect::<Option<_>>()?;
    if !all[1..].iter().all(|e| crate::names::same_structure(e, &all[0])) {
        return None;
    }
    let as_it_stands = reader(name).is_some_and(|o| crate::names::same_structure(&o, &all[0]));
    (!as_it_stands).then(|| all[0].clone())
}

/// "Boc-methylamine", "di-Boc-aniline": a protecting group named in front of an amine is on its
/// nitrogen atom.
pub(crate) fn protected_amine(name: &str) -> Option<String> {
    let low = name.to_ascii_lowercase();
    let (two, rest) = ["n,n-di-", "n,n-bis-", "n,n-bis", "di-", "bis-"].iter().find_map(|m| low.strip_prefix(m).map(|r| (true, r))).unwrap_or((false, low.strip_prefix("n-").unwrap_or(&low)));
    let (word, group, _) = PROTECTING.iter().find(|g| rest.strip_prefix(g.0).is_some_and(|r| r.starts_with('-')))?;
    let at = low.len() - rest.len() + word.len() + 1;
    let (amine, tail) = (&low[at..], &name[at..]);
    // "Boc-4-aminobutyric acid", "Fmoc-6-aminohexanoic acid": the amino group of an acid or alcohol.
    if let Some((place, acid)) = amine.split_once("-amino").filter(|x| !two && !x.0.is_empty() && x.0.chars().all(|c| c.is_ascii_digit())) {
        let acid = acid.strip_prefix('-').filter(|a| a.starts_with(|c: char| c.is_ascii_digit())).map_or(acid.to_string(), |a| format!("-{a}"));
        let plain = ["acid", "ol", "ate", "amide"].iter().any(|e| acid.ends_with(e)) && !acid.contains("amino");
        return plain.then(|| format!("{place}-{{[{group}]amino}}{acid}"));
    }
    if amine.contains(' ') || !["amine", "aniline", "toluidine", "anisidine"].iter().any(|e| amine.ends_with(e)) || ["hydroxylamine", "diamine"].iter().any(|e| amine.ends_with(e)) && !amine.starts_with("ethylenediamine") {
        return None;
    }
    // (Numbers in the amine's own name stay with it: "Boc-4-methoxyaniline".)
    let gap = if amine.starts_with(|c: char| c.is_ascii_digit()) { "-" } else { "" };
    if two { Some(format!("N,N-bis[{group}]{gap}{tail}")) } else { Some(format!("N-[{group}]{gap}{tail}")) }
}

/// "ethylmethylcarbamic chloride", "S-ethyl ethylmethylthiocarbamate", "zinc ethylphenyl-
/// dithiocarbamate": two groups written together before the word of a carbamic acid are both on
/// its nitrogen atom.
pub(crate) fn two_on_carbamic(name: &str) -> Option<String> {
    // ("zinc bis(ethylphenyldithiocarbamate)")
    if let Some(inner) = name.strip_suffix(')').filter(|i| i.rsplit_once('(').is_some_and(|x| ["bis", "tris", "tetrakis"].iter().any(|w| x.0.ends_with(w)) && !x.1.contains(')'))) {
        return two_on_carbamic(inner).map(|t| format!("{t})"));
    }
    const GROUPS: [&str; 17] = [
        "methyl", "ethyl", "propyl", "isopropyl", "butyl", "isobutyl", "sec-butyl", "tert-butyl", "pentyl", "hexyl", "octyl", "allyl", "phenyl", "benzyl", "cyclohexyl", "cyclopentyl", "tolyl",
    ];
    const WORDS: [&str; 13] = [
        "carbamic chloride", "carbamic bromide", "carbamic fluoride", "carbamic iodide", "carbamimidic chloride", "thiocarbamate", "dithiocarbamate", "carbamothioate", "carbamodithioate", "thiocarbamic acid", "dithiocarbamic acid",
        "carbamodithioic acid", "carbamothioic acid",
    ];
    let low = name.to_ascii_lowercase();
    let word = WORDS.iter().filter(|w| low.ends_with(**w)).max_by_key(|w| w.len())?;
    let before = &name[..name.len() - word.len()];
    let from = {
        let mut depth = 0i32;
        before.char_indices().rev().find_map(|(i, c)| {
            match c {
                ')' | ']' | '}' => depth += 1,
                '(' | '[' | '{' => depth -= 1,
                _ => {}
            }
            (c == ' ' && depth == 0 || depth < 0).then_some(i + 1)
        })
    }
    .unwrap_or(0);
    let pair = &before[from..];
    let small = pair.to_ascii_lowercase();
    let plain = |t: &str| GROUPS.contains(&t);
    let marked = |t: &str| (t.ends_with("yl)") || t.ends_with("yl]")) && t.starts_with(['(', '[']) && crate::readwords::level_end(t, 1) + 1 == t.len();
    // ("phenylmethyl" and "phenylethyl" are one group in an index name.)
    let (a, b) = GROUPS
        .iter()
        .filter_map(|g| small.strip_prefix(g).map(|r| (g.len(), r)))
        .chain(small.starts_with(['(', '[']).then(|| crate::readwords::level_end(&small, 1) + 1).filter(|k| *k < small.len()).map(|k| (k, &small[k..])))
        .filter(|(k, r)| (plain(&small[..*k]) || marked(&small[..*k])) && (plain(r) || marked(r)))
        .map(|(k, _)| (&pair[..k], &pair[k..]))
        .next()?;
    if a.eq_ignore_ascii_case("phenyl") && ["methyl", "ethyl"].iter().any(|g| b.eq_ignore_ascii_case(g)) && word.contains("carbamic ") {
        return None;
    }
    Some(format!("{}N-{a}-N-{b}{}", &name[..from], &name[name.len() - word.len()..]))
}

/// "N-methylenedisilanamine": one letter N cannot hold two amines together, so the group is on
/// the nitrogen atom by a double bond.
pub(crate) fn one_nitrogen(name: &str) -> Option<String> {
    let low = name.to_ascii_lowercase();
    let rest = low.strip_prefix("n-")?;
    let (old, new) = [("methylene", "methylidene"), ("ethylene", "ethylidene")].into_iter().find(|x| rest.starts_with(x.0))?;
    let parent = &rest[old.len()..];
    ["disil", "digerm", "distann", "diplumb", "dibor", "diphosph", "disulf"].iter().any(|p| parent.starts_with(p)).then(|| format!("N-{new}{}", &name["n-".len() + old.len()..]))
}

/// "ethylene bis(methyl fumarate)", "dimethyl ethylene difumarate", "ethylene dicrotonate": the
/// usual names of these acids say the configuration also where they stand twice.
pub(crate) fn twice_configured(name: &str) -> Option<String> {
    const ACIDS: [(&str, &str); 4] = [("fumarate", "(2E)-but-2-enedioate"), ("maleate", "(2Z)-but-2-enedioate"), ("isocrotonate", "(2Z)-but-2-enoate"), ("crotonate", "(2E)-but-2-enoate")];
    let low = name.to_ascii_lowercase();
    for (old, new) in ACIDS {
        // (One acid among several groups is read as it stands; an ester in marks is not.)
        for m in ["bis(", "tris("] {
            let Some(head) = low.strip_suffix(&format!("{old})")) else { continue };
            let k = head.rfind(m)?;
            let inner = &head[k + m.len()..];
            if inner.is_empty() && new.ends_with("enoate") || inner.ends_with(' ') {
                return Some(format!("{}{}[{}{new}]", &name[..k], m.trim_end_matches('('), &name[k + m.len()..head.len()]));
            }
        }
        for (m, times) in [("di", "bis"), ("tri", "tris")] {
            if let Some(head) = low.strip_suffix(&format!("{m}{old}")).filter(|h| h.ends_with(' ')) {
                return Some(format!("{}{times}[{new}]", &name[..head.len()]));
            }
        }
    }
    None
}

/// "acetic acid, sodium salt (2:1)", "hydrazine, sulfate (2:1)": the ratio of an index name where
/// it says more than the words.
pub(crate) fn two_to_one(name: &str) -> Option<String> {
    let low = name.to_ascii_lowercase();
    let head = low.strip_suffix(" (2:1)")?;
    if let Some(base) = head.strip_suffix(", sulfate").filter(|b| !b.contains(',') && !b.contains("acid")) {
        return Some(format!("{} hemisulfate", &name[..base.len()]));
    }
    let (acid, salt) = head.rsplit_once(", ")?;
    let metal = ["sodium", "potassium", "lithium", "cesium", "rubidium", "ammonium"].into_iter().find(|m| salt.strip_suffix(" salt") == Some(m))?;
    let stem = acid.strip_suffix("ic acid").filter(|s| !s.contains(',') && ["o", "acet", "form", "carboxyl", "propion", "butyr"].iter().any(|e| s.ends_with(e)))?;
    if ["dio", "trio", "dicarboxyl", "tricarboxyl", "carbo", "boro"].iter().any(|e| stem.ends_with(e)) {
        return None;
    }
    let plain = stem.chars().all(|c| c.is_ascii_lowercase());
    let ate = format!("{}ate", &name[..stem.len()].to_ascii_lowercase());
    Some(if plain { format!("{metal} hydrogen di{ate}") } else { format!("{metal} hydrogen bis({ate})") })
}

/// What a typed name is read as before it is read as it stands, because that would be another
/// compound. True: the older reading is not tried where this one fails.
pub(crate) fn first(name: &str) -> Option<(String, bool)> {
    if let Some(n) = protected_amine(name).or_else(|| two_on_carbamic(name)).or_else(|| one_nitrogen(name)).or_else(|| twice_configured(name)).or_else(|| two_to_one(name)) {
        return Some((n, false));
    }
    thiol_amide(name).or_else(|| thio_acids(name)).map(|n| (n, true))
}

/// The amides of thioglycolic and thiosalicylic acid, whose sulfur atom is that of a thiol:
/// "N-methylthioglycolamide", "thiosalicylamide".
fn thiol_amide(name: &str) -> Option<String> {
    const WORDS: [(&str, &str); 6] = [
        ("thioglycolamide", "2-sulfanylacetamide"), ("thioglycollamide", "2-sulfanylacetamide"), ("thiosalicylamide", "2-sulfanylbenzamide"),
        ("thiolactamide", "2-sulfanylpropanamide"), ("thioglycolanilide", "N-phenyl-2-sulfanylacetamide"), ("thiosalicylanilide", "N-phenyl-2-sulfanylbenzamide"),
    ];
    let (h, new) = WORDS.iter().find_map(|w| cut(name, w.0).map(|h| (h, w.1)))?;
    let whole = h.is_empty() || h.ends_with(|c: char| c.is_ascii_lowercase() || c == ')') && !h.contains(' ');
    whole.then(|| if h.is_empty() { new.to_string() } else { format!("{h}-{new}") })
}

// ---------------------------------------------------------------------------------------------
// Names that are not read as they stand
// ---------------------------------------------------------------------------------------------

/// Sulfenic acids, their chlorides, amides and esters, and their selenium and tellurium kin: read
/// as the sulfonic ones, whose oxygen atoms are then taken off: "methanesulfenyl chloride",
/// "N-tert-butyl-2-benzothiazolesulfenamide", "methyl benzeneselenenate". And the vanadyl
/// alkoxides.
pub(crate) fn drawn(name: &str, reader: Reader) -> Option<Doc> {
    let low = name.to_ascii_lowercase();
    if let Some(d) = vanadyl(&low).or_else(|| disilazane(name, &low, reader)) {
        return Some(d);
    }
    let (old, new, el) = [("sulfen", "sulfon", 16u8), ("selenen", "selenon", 34), ("telluren", "telluron", 52)].into_iter().find(|o| low.contains(o.0))?;
    if low.contains(&format!("{old}ium")) {
        return None;
    }
    let mut text = String::new();
    let mut from = 0;
    for (k, w) in low.match_indices(old) {
        text += &name[from..k];
        text += new;
        from = k + w.len();
    }
    text += &name[from..];
    // ("2-benzothiazolylsulfenamide", "phenylselenenamide": by the group where others write the ring.)
    let of_ring = [("olylsulfonamide", "olesulfonamide"), ("phenylselenonamide", "benzeneselenonamide")].iter().find(|o| text.contains(o.0)).map(|o| text.replace(o.0, o.1));
    let read = |t: &str| reader(t).or_else(|| crate::readmore::read(t, reader));
    let d = read(&text).or_else(|| read(&of_ring?))?;
    let mut d = formats::expand_labels(&d);
    let oxo = |d: &Doc, s: usize| -> Vec<usize> { d.neighbors(s).into_iter().filter(|&o| d.atoms[o].el == 8 && d.neighbors(o).len() == 1 && d.find_bond(s, o).is_some_and(|b| d.bonds[b].order == 2)).collect() };
    let centres: Vec<usize> = (0..d.atoms.len()).filter(|&s| d.atoms[s].el == el && oxo(&d, s).len() == 2).collect();
    if centres.len() != low.matches(old).count() {
        return None;
    }
    let gone: std::collections::HashSet<usize> = centres.iter().flat_map(|&s| oxo(&d, s)).collect();
    d.remove_atoms(&gone);
    formats::parse_smiles(&formats::write_smiles_stereo(&d)).ok()
}

/// "1,3-divinyl-1,1,3,3-tetramethyldisilazane": read as the disiloxane, whose oxygen atom is then
/// made the nitrogen atom. (Not with a group on it.)
fn disilazane(name: &str, low: &str, reader: Reader) -> Option<Doc> {
    let k = low.strip_suffix("disilazane")?.len();
    if k == 0 || low.contains("n-") || low.contains("-2-") || low.starts_with("2-") || low.contains(",2") {
        return None;
    }
    let text = format!("{}disiloxane", &name[..k]);
    let mut d = formats::expand_labels(&reader(&text).or_else(|| crate::readmore::read(&text, reader))?);
    let at: Vec<usize> = (0..d.atoms.len()).filter(|&o| d.atoms[o].el == 8 && d.neighbors(o).len() == 2 && d.neighbors(o).iter().all(|&s| d.atoms[s].el == 14)).collect();
    let [o] = at[..] else { return None };
    d.atoms[o].el = 7;
    crate::readusual::redrawn(&d)
}

/// "vanadium(V) oxytriisopropoxide", "triethoxyvanadium oxide", "vanadyl isopropoxide".
fn vanadyl(low: &str) -> Option<Doc> {
    let t = low.replace("vanadium (v)", "vanadium(v)").replace("vanadium(v)", "vanadium");
    let group = t
        .strip_prefix("vanadium oxytri")
        .or_else(|| t.strip_prefix("vanadium oxide tri"))
        .or_else(|| t.strip_prefix("vanadyl tri"))
        .or_else(|| t.strip_prefix("vanadyl "))
        .or_else(|| t.strip_prefix("vanadium tri").and_then(|r| r.strip_suffix(" oxide")))
        .and_then(|r| r.strip_suffix("oxide"))
        .or_else(|| t.strip_prefix("tri").and_then(|r| r.strip_suffix("oxyvanadium oxide")))?;
    let group = group.trim_start_matches('-');
    if !["meth", "eth", "prop", "isoprop", "n-prop", "but", "n-but", "isobut", "tert-but"].contains(&group) {
        return None;
    }
    let gs = crate::readwords::groups_of(&format!("{group}yl"))?;
    let [g] = &gs[..] else { return None };
    formats::parse_smiles(&format!("O=[V](O{g})(O{g})O{g}")).ok()
}

/// The alcohols by the older word of their anion, and the anion's systematic name. Groups may
/// stand in front of those that are marked.
const OXIDES: &[(&str, &str, bool)] = &[
    ("nonafluoro-tert-butoxide", "1,1,1,3,3,3-hexafluoro-2-(trifluoromethyl)propan-2-olate", false),
    ("perfluoro-tert-butoxide", "1,1,1,3,3,3-hexafluoro-2-(trifluoromethyl)propan-2-olate", false),
    ("hexafluoro-tert-butoxide", "1,1,1,3,3,3-hexafluoro-2-methylpropan-2-olate", false),
    ("hexafluoroisopropoxide", "1,1,1,3,3,3-hexafluoropropan-2-olate", false),
    ("trifluoroethoxide", "2,2,2-trifluoroethan-1-olate", false),
    ("methoxyethoxide", "2-methoxyethan-1-olate", false),
    ("ethylhexoxide", "2-ethylhexan-1-olate", false),
    ("sec-butoxide", "butan-2-olate", false),
    ("tert-butoxide", "2-methylpropan-2-olate", false),
    ("t-butoxide", "2-methylpropan-2-olate", false),
    ("tert-pentoxide", "2-methylbutan-2-olate", false),
    ("tert-amyloxide", "2-methylbutan-2-olate", false),
    ("tert-amylate", "2-methylbutan-2-olate", false),
    ("isobutoxide", "2-methylpropan-1-olate", false),
    ("isopropoxide", "propan-2-olate", false),
    ("isopentoxide", "3-methylbutan-1-olate", false),
    ("neopentoxide", "2,2-dimethylpropan-1-olate", false),
    ("n-propoxide", "propan-1-olate", false),
    ("n-butoxide", "butan-1-olate", false),
    ("n-pentoxide", "pentan-1-olate", false),
    ("n-hexoxide", "hexan-1-olate", false),
    ("cyclohexyloxide", "cyclohexanolate", false),
    ("cyclohexoxide", "cyclohexanolate", false),
    ("allyloxide", "prop-2-en-1-olate", false),
    ("propargyloxide", "prop-2-yn-1-olate", false),
    ("siloxide", "silanolate", true),
    ("silyloxide", "silanolate", true),
    ("phenoxide", "phenolate", true),
    ("ethoxide", "ethan-1-olate", true),
    ("propoxide", "propan-1-olate", true),
    ("butoxide", "butan-1-olate", true),
    ("hexoxide", "hexan-1-olate", true),
    ("octoxide", "octan-1-olate", true),
    ("methoxide", "methanolate", false),
];

/// "4-nitrophenoxide" → "4-nitrophenolate", "2-methyl-2-butoxide" → "2-methylbutan-2-olate",
/// "4-methoxybenzyloxide" → "(4-methoxyphenyl)methanolate", "isopropylate" → "propan-2-olate".
fn olate(word: &str) -> Option<String> {
    let low = word.to_ascii_lowercase();
    if let Some(head) = low.strip_suffix("benzyloxide") {
        let head = &word[..head.len()];
        return Some(if head.is_empty() { "phenylmethanolate".to_string() } else { format!("({head}phenyl)methanolate") });
    }
    if let Some(head) = ["naphthoxide", "naphtholate", "naphthyloxide"].iter().find_map(|w| low.strip_suffix(w)) {
        let place = head.strip_suffix('-').and_then(|h| h.chars().last()).filter(|c| matches!(c, '1' | '2'))?;
        let groups = word[..head.len() - 2].trim_end_matches('-');
        return Some(format!("{groups}{}naphthalen-{place}-olate", if groups.is_empty() || groups.ends_with(['l', 'o', 'y', ')']) { "" } else { "-" }));
    }
    // "sodium methylate", "aluminium isopropylate": the alcohol's salt by its group.
    if let Some((_, new)) = low.strip_suffix("ate").and_then(|g| ALKYL.iter().find(|a| a.0 == g)) {
        return Some(new.to_string());
    }
    // "2-propoxide", "1-butoxide", "3-ethyl-3-pentoxide": the number of the oxygen atom.
    for stem in ["prop", "but", "pent", "hex", "hept", "oct"] {
        let Some(head) = low.strip_suffix("oxide").and_then(|h| h.strip_suffix(stem)).and_then(|h| h.strip_suffix('-')) else { continue };
        let Some(place) = head.rsplit(['-', ',']).next().filter(|p| !p.is_empty() && p.chars().all(|c| c.is_ascii_digit())) else { continue };
        let groups = word[..head.len() - place.len()].trim_end_matches('-');
        return (!groups.ends_with(',')).then(|| format!("{groups}{stem}an-{place}-olate"));
    }
    let (old, new, groups) = OXIDES.iter().find(|o| low.ends_with(o.0))?;
    let head = &word[..word.len() - old.len()];
    if head.is_empty() {
        return Some(new.to_string());
    }
    // ("2,2,2-trifluoroethoxide", "2-ethylhexoxide": the whole words of the table with their numbers.)
    if matches!(*old, "trifluoroethoxide" | "methoxyethoxide" | "ethylhexoxide" | "hexafluoroisopropoxide" | "hexafluoro-tert-butoxide" | "nonafluoro-tert-butoxide" | "perfluoro-tert-butoxide") {
        return head.chars().all(|c| c.is_ascii_digit() || matches!(c, ',' | '-')).then(|| new.to_string());
    }
    // (Three of them: "triethoxide".)
    if !groups || head.ends_with('-') || parts(head).is_none() || ["di", "tri", "tetra", "penta", "hexa"].contains(&head.to_ascii_lowercase().as_str()) {
        return None;
    }
    // (The number of the chain keeps its place: "2-methoxyethan-1-olate".)
    Some(format!("{head}{new}"))
}

/// Alkyl groups and the anions of their alcohols.
const ALKYL: &[(&str, &str)] = &[
    ("methyl", "methanolate"),
    ("ethyl", "ethanolate"),
    ("propyl", "propan-1-olate"),
    ("n-propyl", "propan-1-olate"),
    ("isopropyl", "propan-2-olate"),
    ("propan-2-yl", "propan-2-olate"),
    ("butyl", "butan-1-olate"),
    ("n-butyl", "butan-1-olate"),
    ("isobutyl", "2-methylpropan-1-olate"),
    ("sec-butyl", "butan-2-olate"),
    ("tert-butyl", "2-methylpropan-2-olate"),
    ("octyl", "octan-1-olate"),
    ("2-ethylhexyl", "2-ethylhexan-1-olate"),
    ("phenyl", "phenolate"),
];

/// Metals whose alkoxides are named without the charge of the metal, and the charge that is
/// meant, where the metal has several.
const USUAL_CHARGE: &[(&str, &str, usize)] = &[
    ("titanium", "IV", 4), ("zirconium", "IV", 4), ("hafnium", "IV", 4), ("niobium", "V", 5), ("tantalum", "V", 5), ("antimony", "III", 3), ("ytterbium", "III", 3), ("samarium", "III", 3), ("europium", "III", 3),
    ("bismuth", "III", 3), ("germanium", "IV", 4),
];

/// Salts of alcohols and phenols by older words: "sodium 4-nitrophenoxide", "aluminium tri-sec-
/// butoxide", "titanium isopropoxide", "tetrabutyl titanate", "tetraisopropoxytitanium".
fn alkoxides(name: &str) -> Option<String> {
    let low = name.to_ascii_lowercase();
    let ws = words(name);
    let many = |n: usize, anion: &str| -> Option<String> {
        let times = ["", "", "bis", "tris", "tetrakis", "pentakis", "hexakis"].get(n)?;
        Some(if n == 1 { anion.to_string() } else { format!("{times}({anion})") })
    };
    // "tetraisopropyl titanate", "tetrabutyl orthotitanate", "isopropyl titanate".
    if let [groups, acid] = &ws[..] {
        let acid = acid.to_ascii_lowercase();
        let acid = acid.strip_prefix("ortho").unwrap_or(&acid);
        if let Some((_, metal)) = [("titanate", "titanium"), ("zirconate", "zirconium"), ("hafnate", "hafnium")].iter().find(|m| m.0 == acid || acid.strip_suffix("(iv)") == Some(m.0)) {
            let small = groups.to_ascii_lowercase();
            let (n, g) = counted(&small);
            let anion = ALKYL.iter().find(|a| a.0 == g)?.1;
            return (n == 4 || n == 1).then(|| format!("{metal}(IV) {anion}"));
        }
    }
    if let Some(n) = alkoxy_metal(&low) {
        return Some(n);
    }
    let last = ws.last()?;
    let small = last.to_ascii_lowercase();
    if !small.trim_end_matches(')').ends_with("oxide") && !small.trim_end_matches(')').ends_with("ylate") && !small.contains("naphtholate") {
        return None;
    }
    // "boron triethoxide", "silicon tetraethoxide": esters, not salts.
    if let [centre, _] = &ws[..] {
        let acid = match centre.to_ascii_lowercase().as_str() {
            "boron" => Some(("tri", "borate")),
            "silicon" | "silicon(iv)" => Some(("tetra", "orthosilicate")),
            _ => None,
        };
        if let Some((times, acid)) = acid {
            let (_, g) = counted(&small);
            let g = g.strip_suffix("oxide")?;
            return ["meth", "eth", "prop", "isoprop", "but"].contains(&g).then(|| format!("{times}{g}yl {acid}"));
        }
    }
    // ("pentachlorophenoxide" is one anion, "triisobutoxide" three.)
    let (n, new) = match olate(last) {
        Some(new) => (1, new),
        None => {
            let (n, one) = counted(last);
            (n, many(n, &olate(one)?)?)
        }
    };
    let mut all = ws.clone();
    let k = all.len() - 1;
    all[k] = new;
    // (The metal's charge where the words leave it out.)
    if k == 1 {
        let metal = all[0].to_ascii_lowercase();
        if let Some((m, charge, q)) = USUAL_CHARGE.iter().find(|m| m.0 == metal) {
            if n == 1 || n == *q {
                all[0] = format!("{m}({charge})");
            }
        }
    }
    Some(all.join(" "))
}

/// "tetraisopropoxytitanium(IV)", "triethoxyantimony", "chlorotriisopropoxytitanium", "titanium
/// chloride triisopropoxide": alkoxy groups and halogen atoms in front of a metal's name.
fn alkoxy_metal(low: &str) -> Option<String> {
    const METALS: [&str; 21] = [
        "titanium", "zirconium", "hafnium", "niobium", "tantalum", "aluminium", "aluminum", "gallium", "indium", "tin", "antimony", "bismuth", "magnesium", "calcium", "strontium", "barium", "zinc", "yttrium", "lanthanum", "tungsten",
        "molybdenum",
    ];
    const ON: [(&str, &str); 17] = [
        ("sec-butoxy", "butan-2-olate"), ("tert-butoxy", "2-methylpropan-2-olate"), ("n-butoxy", "butan-1-olate"), ("isobutoxy", "2-methylpropan-1-olate"), ("isopropoxy", "propan-2-olate"), ("n-propoxy", "propan-1-olate"),
        ("methoxy", "methanolate"), ("ethoxy", "ethanolate"), ("propoxy", "propan-1-olate"), ("butoxy", "butan-1-olate"), ("phenoxy", "phenolate"), ("chloro", "chloride"), ("bromo", "bromide"), ("fluoro", "fluoride"), ("iodo", "iodide"),
        ("(2-ethylhexyloxy)", "2-ethylhexan-1-olate"), ("propan-2-yloxy", "propan-2-olate"),
    ];
    // "chlorotitanium triisopropoxide": the rest of the groups as a word of their own.
    let (word, after) = low.split_once(' ').unwrap_or((low, ""));
    let (word, stated) = ["(iv)", "(iii)", "(v)", "(vi)", "(ii)"].iter().find_map(|r| word.strip_suffix(r).map(|w| (w, Some(*r)))).unwrap_or((word, None));
    let metal = METALS.iter().filter(|m| word.ends_with(**m)).max_by_key(|m| m.len())?;
    let mut rest = &word[..word.len() - metal.len()];
    if rest.is_empty() {
        return None;
    }
    let mut groups: Vec<(usize, &str)> = Vec::new();
    while !rest.is_empty() {
        let (n, r) = match ["tetrakis", "tris", "bis", "tetra", "penta", "hexa", "tri", "di"].iter().zip([4, 3, 2, 4, 5, 6, 3, 2]).find_map(|(w, n)| rest.strip_prefix(w).map(|r| (n, r.trim_start_matches('-')))) {
            Some(x) => x,
            None => (1, rest),
        };
        let (w, ion) = ON.iter().filter(|o| r.starts_with(o.0)).max_by_key(|o| o.0.len())?;
        groups.push((n, ion));
        rest = r[w.len()..].trim_start_matches('-');
    }
    if !after.is_empty() {
        let (n, one) = counted(after);
        let halide = ["chloride", "bromide", "fluoride", "iodide"].into_iter().find(|h| *h == one);
        let ion = match halide {
            Some(h) => h,
            None => ON.iter().find(|o| o.0.strip_suffix('y').is_some_and(|s| one.strip_suffix("ide") == Some(s)))?.1,
        };
        groups.push((n, ion));
    }
    let total: usize = groups.iter().map(|g| g.0).sum();
    let roman = ["", "I", "II", "III", "IV", "V", "VI"].get(total)?;
    if stated.is_some_and(|s| s.trim_matches(['(', ')']) != roman.to_ascii_lowercase()) {
        return None;
    }
    // (Halides before the salts of alcohols, each with its number.)
    groups.sort_by_key(|g| usize::from(!g.1.ends_with("ide")));
    let word = |(n, ion): &(usize, &str)| {
        let few = ["", "", "di", "tri", "tetra", "penta", "hexa"];
        let times = ["", "", "bis", "tris", "tetrakis", "pentakis", "hexakis"];
        if *n == 1 { ion.to_string() } else if ion.ends_with("ide") { format!("{}{ion}", few[*n]) } else { format!("{}({ion})", times[*n]) }
    };
    let z = crate::elements::ELEMENTS.iter().position(|e| e.name.eq_ignore_ascii_case(if *metal == "aluminum" { "aluminium" } else { metal }))? as u8;
    let states = crate::salts::states(z);
    if !states.is_empty() && !states.contains(&(total as i32)) {
        return None;
    }
    let charge = if states.len() == 1 { String::new() } else { format!("({roman})") };
    Some(format!("{metal}{charge} {}", groups.iter().map(word).collect::<Vec<_>>().join(" ")))
}

/// "tributyltin benzoate", "trimethyltin thioacetate", "dibutyltin dibenzoate", "phenylmercuric
/// acetate", "diphenylantimony chloride": esters and halides of organometal groups.
fn on_metal(name: &str) -> Option<String> {
    let low = name.to_ascii_lowercase();
    let (front, class) = low.split_once(' ')?;
    for old in ["mercuric", "mercury(ii)"] {
        if let Some(g) = front.strip_suffix(old).filter(|g| g.ends_with("yl") || g.ends_with(')')) {
            return Some(format!("{}mercury {}", &name[..g.len()], &name[front.len() + 1..]));
        }
    }
    const METALS: [(&str, &str, usize); 5] = [("tin", "stannan", 4), ("lead", "plumban", 4), ("germanium", "german", 4), ("antimony", "stiban", 3), ("bismuth", "bismuthan", 3)];
    let (metal, stem, bonds) = METALS.iter().find(|m| front.ends_with(m.0))?;
    let groups = &name[..front.len() - metal.len()];
    if class.contains(' ') || !groups.ends_with(['l', ')', ']']) {
        return None;
    }
    let n = crate::readwords::groups_of(&groups.to_ascii_lowercase())?.len();
    let acid = &name[front.len() + 1..];
    match bonds.checked_sub(n)? {
        1 => {
            let group = match *metal {
                "tin" => format!("{groups}stannyl"),
                "lead" => format!("{groups}plumbyl"),
                "germanium" => format!("{groups}germyl"),
                _ => format!("{groups}{stem}yl"),
            };
            // (A thio acid has the metal on its sulfur atom.)
            Some(if class.contains("thio") && !class.contains("carb") { format!("S-({group}) {acid}") } else { format!("{group} {acid}") })
        }
        2 if class.starts_with("di") => Some(format!("{groups}{stem}ediyl {acid}")),
        _ => None,
    }
}

/// Older words for groups and parents, wherever they stand.
fn older_groups(name: &str) -> Option<String> {
    const WORDS: &[(&str, &str)] = &[
        ("phosphinecarb", "phosphanecarb"),
        ("phosphinedicarb", "phosphanedicarb"),
        ("phosphinetricarb", "phosphanetricarb"),
        ("arsinecarb", "arsanecarb"),
        ("arsinedicarb", "arsanedicarb"),
        ("stibinecarb", "stibanecarb"),
        ("borylene", "boranediyl"),
        ("(dihydroxyboryl)", "borono"),
        ("dihydroxyboryl", "borono"),
        ("boryl", "boranyl"),
        ("ylselenyl", "ylselanyl"),
        ("yltelluryl", "yltellanyl"),
        ("yltellurenyl", "yltellanyl"),
        ("seleno)", "selanyl)"),
        ("seleno]", "selanyl]"),
        ("telluro)", "tellanyl)"),
        ("telluro]", "tellanyl]"),
        ("hydriodide", "hydroiodide"),
        ("(thiobenzoyl)", "(benzenecarbothioyl)"),
        ("thiobenzoyl chloride", "benzenecarbothioyl chloride"),
        ("phenylazocarboxylate", "phenyldiazenecarboxylate"),
        ("phenylazoformate", "phenyldiazenecarboxylate"),
        ("benzeneazocarboxylate", "phenyldiazenecarboxylate"),
        ("phenylazocarbonitrile", "phenyldiazenecarbonitrile"),
        ("benzenediazocyanide", "phenyldiazenecarbonitrile"),
        ("benzenediazo cyanide", "phenyldiazenecarbonitrile"),
        ("1-triazene-1,3-diyl", "triaz-1-ene-1,3-diyl"),
        ("-3-formazanyl", "formazan-3-yl"),
        ("ortho-phosph", "orthophosph"),
        ("ortho-boric", "orthoboric"),
        ("meta-boric", "metaboric"),
        ("meta-bisulfite", "metabisulfite"),
        ("para-formaldehyde", "paraformaldehyde"),
    ];
    let low = name.to_ascii_lowercase();
    for (old, new) in WORDS {
        if let Some(k) = low.find(old) {
            return Some(format!("{}{new}{}", &name[..k], &name[k + old.len()..]));
        }
    }
    // "1,2-disilanediol", "1,3-disiloxanediol": the numbers of the suffix in front of the parent.
    for (hydride, places) in [("disilane", "1,2-"), ("disiloxane", "1,3-"), ("digermane", "1,2-"), ("distannoxane", "1,3-"), ("trisiloxane", "1,5-")] {
        if let Some(k) = low.find(&format!("{places}{hydride}di")).filter(|&k| k == 0 || low[..k].ends_with(['-', '(', '['])) {
            let at = k + places.len() + hydride.len();
            if ["diol", "diamine", "dithiol", "diyl"].iter().any(|s| low[at..].starts_with(s)) {
                return Some(format!("{}{hydride}-{places}{}", &name[..k], &name[at..]));
            }
        }
    }
    // "1,1,2,2,2-pentamethyl-N-phenyldisilanamine": the place that an index leaves out.
    for (old, new) in [("disilanamine", "disilan-1-amine"), ("disiloxanamine", "disiloxan-1-amine")] {
        if let Some(h) = low.strip_suffix(old).filter(|h| h.starts_with(|c: char| c.is_ascii_digit()) || h.contains("-1,") || h.contains("-2,")) {
            return Some(format!("{}{new}", &name[..h.len()]));
        }
    }
    // "N-methyl-N-(2-nitrooxyethyl)nitramine", "2-(methylnitramino)ethyl nitrate".
    if let Some(h) = low.strip_suffix("nitramine").filter(|h| h.starts_with("n-") || h.starts_with("n,n-")) {
        return Some(format!("{}nitramide", &name[..h.len()]));
    }
    if let Some(k) = low.find("nitramino)") {
        let open = low[..k].rfind('(')?;
        let g = low[open + 1..k].trim_start_matches("n-");
        let new = if g.is_empty() { "(nitroamino)".to_string() } else { format!("[{g}(nitro)amino]") };
        return (g.is_empty() || SIMPLE.contains(&g)).then(|| format!("{}{new}{}", &name[..open], &name[k + "nitramino)".len()..]));
    }
    // "C-methylformazan", "N,N'-diphenylformazan", "1,1,5-trimethylformazan" (counted from the
    // other end).
    if low.ends_with("formazan") {
        for (old, new) in [("c-", "3-"), ("n,n'-", "1,5-"), ("n,n′-", "1,5-"), ("1,1,5-", "1,5,5-"), ("1,1-", "5,5-")] {
            if low.starts_with(old) {
                return Some(format!("{new}{}", &name[old.len()..]));
            }
        }
    }
    // "4,4'-dihydroxydiazoaminobenzene": a triazene between two rings.
    if let Some(g) = low.strip_suffix("diazoaminobenzene").and_then(|h| h.strip_prefix("4,4'-di")) {
        const GROUPS: [&str; 9] = ["amino", "hydroxy", "methyl", "chloro", "bromo", "fluoro", "nitro", "methoxy", "ethoxy"];
        return GROUPS.contains(&g).then(|| format!("1,3-bis(4-{g}phenyl)triaz-1-ene"));
    }
    // "N-phenylselenophthalimide": the selenium atom is between the ring and the nitrogen atom.
    for imide in ["phthalimide", "succinimide"] {
        let head = low.strip_suffix(imide).and_then(|h| h.strip_suffix("seleno")).and_then(|h| h.strip_prefix("n-")).filter(|g| g.ends_with("yl"));
        if let Some(g) = head {
            return Some(format!("N-({}selanyl){imide}", &name[2..2 + g.len()]));
        }
    }
    // "2-nitroxyethyl", not "nitroxyl" and not "4-nitroxylene".
    if let Some(k) = low.find("nitroxy").filter(|k| !low[k + "nitroxy".len()..].starts_with('l')) {
        let rest = &name[k + "nitroxy".len()..];
        return Some(format!("{}nitrooxy{rest}", &name[..k]));
    }
    // "1,3-diphenyl-1-triazene": the number of the double bond.
    if let Some(k) = low.find("-1-triazene").filter(|k| low[..*k].ends_with(['l', ')', ']', 'o'])) {
        return Some(format!("{}triaz-1-ene{}", &name[..k], &name[k + "-1-triazene".len()..]));
    }
    None
}

/// "N-benzyl-N,N,N-trimethylammonium chloride": the letters of an ion with one nitrogen atom.
fn ammonium_letters(name: &str) -> Option<String> {
    let ws = words(name);
    let k = ws.iter().position(|w| w.to_ascii_lowercase().ends_with("ammonium"))?;
    let w = &ws[k];
    let head = cut(w, "ammonium")?;
    let ps = parts(head)?;
    if ps.len() < 2 || ps.iter().any(|p| p.at.is_empty() || p.at.iter().any(|l| l != "N")) || ps.iter().map(|p| p.at.len()).sum::<usize>() > 4 {
        return None;
    }
    let groups: Vec<String> = ps.iter().map(|p| if p.at.len() > 1 || p.group.starts_with('(') || SIMPLE.contains(&p.group.as_str()) { p.group.clone() } else { format!("({})", p.group) }).collect();
    let mut all = ws.clone();
    all[k] = format!("{}ammonium", groups.concat());
    Some(all.join(" "))
}

/// "para-aminobenzoic acid", "meta-chloroperoxybenzoic acid", "ortho-xylene": the letters written
/// out. Not where the word belongs to an acid: "ortho-phosphoric", "meta-periodate".
fn written_letters(name: &str) -> Option<String> {
    const OWN: [&str; 17] = [
        "phosph", "bor", "silic", "titan", "form", "acet", "period", "tellur", "arsen", "aldehyde", "bisulf", "vanad", "hydrogen", "carbon", "ester", "antimon", "stann",
    ];
    let low = name.to_ascii_lowercase();
    for (word, letter) in [("ortho-", "o-"), ("meta-", "m-"), ("para-", "p-")] {
        let mut from = 0;
        while let Some(k) = low[from..].find(word).map(|k| k + from) {
            from = k + word.len();
            let free = k == 0 || low[..k].ends_with(['(', '[', '{', '-', ' ', ',']);
            let rest = &low[from..];
            if free && rest.starts_with(|c: char| c.is_ascii_alphabetic() || c == '(' || c == '[') && !OWN.iter().any(|o| rest.starts_with(o)) {
                return Some(format!("{}{letter}{}", &name[..k], &name[from..]));
            }
        }
    }
    None
}

/// "1,3-bis(3-aminopropyl)tetramethyldisiloxane", "vinylpentamethyldisiloxane", "pentamethyl-
/// disiloxane": the last groups have no numbers because they fill the places that are left.
fn places_left(w: &str) -> Option<String> {
    const HYDRIDES: [(&str, [usize; 2]); 7] = [("disiloxane", [1, 3]), ("disilazane", [1, 3]), ("disilthiane", [1, 3]), ("distannoxane", [1, 3]), ("disilane", [1, 2]), ("digermane", [1, 2]), ("distannane", [1, 2])];
    const FILL: [&str; 8] = ["methyl", "ethyl", "propyl", "isopropyl", "butyl", "phenyl", "chloro", "fluoro"];
    let low = w.to_ascii_lowercase();
    let (hydride, [a, b]) = HYDRIDES.iter().find(|h| low.ends_with(h.0))?;
    let front = &w[..w.len() - hydride.len()];
    let small = &low[..front.len()];
    let (fill, times, n) = FILL.iter().find_map(|g| {
        let h = small.strip_suffix(g)?;
        [("penta", 5), ("tetra", 4), ("tri", 3)].into_iter().find(|t| h.ends_with(t.0)).map(|t| (*g, t.0, t.1))
    })?;
    let own = &front[..front.len() - fill.len() - times.len()];
    let own = own.strip_suffix('-').unwrap_or(own);
    let mut free = vec![*a, *a, *a, *b, *b, *b];
    let mut head = String::new();
    if !own.is_empty() {
        let mut ps = parts(own)?;
        // (One group without its number stands at the first place.)
        if let [p] = &mut ps[..] {
            if p.at.is_empty() && n == 5 {
                p.at = vec![a.to_string()];
            }
        }
        for l in ps.iter().flat_map(|p| p.at.iter()) {
            let l: usize = l.parse().ok()?;
            let k = free.iter().position(|f| *f == l)?;
            free.remove(k);
        }
        if ps.iter().any(|p| p.at.is_empty()) {
            return None;
        }
        // (A group that is no single word gets its marks.)
        head = ps.iter().map(|p| {
            let g = &p.group;
            let bare = p.at.len() == 1 && !g.starts_with(['(', '[']) && !SIMPLE.contains(&g.as_str());
            format!("{}-{}-", p.at.join(","), if bare { format!("({g})") } else { g.clone() })
        }).collect();
    } else if n == 5 {
        // ("pentamethyldisiloxane" keeps one hydrogen atom.)
        free.pop();
    }
    if free.len() != n {
        return None;
    }
    let at: Vec<String> = free.iter().map(|f| f.to_string()).collect();
    Some(format!("{head}{}-{times}{fill}{hydride}", at.join(",")))
}

/// "bis(cyclopentadienyl)cobalt(III) hexafluorophosphate", "cobaltocenium chloride", "ferricinium
/// tetrafluoroborate": the ions of metallocenes beside their anion.
fn metallocenium(name: &str) -> Option<String> {
    const IONS: [(&str, &str); 14] = [
        ("cobaltocenium", "cobalt"), ("cobalticinium", "cobalt"), ("cobalticenium", "cobalt"), ("bis(cyclopentadienyl)cobalt(iii)", "cobalt"), ("bis(cyclopentadienyl)cobalt(1+)", "cobalt"), ("dicyclopentadienylcobalt(iii)", "cobalt"),
        ("bis(η5-cyclopentadienyl)cobalt(iii)", "cobalt"), ("ferrocenium", "iron"), ("ferricenium", "iron"), ("ferricinium", "iron"), ("bis(cyclopentadienyl)iron(iii)", "iron"), ("dicyclopentadienyliron(iii)", "iron"),
        ("bis(η5-cyclopentadienyl)iron(iii)", "iron"), ("bis(cyclopentadienyl)iron(1+)", "iron"),
    ];
    let low = name.to_lowercase().replace('⁵', "5").replace("η^5", "η5");
    let (ion, metal) = IONS.iter().find(|i| low.strip_prefix(i.0).is_some_and(|r| r.starts_with(' ')))?;
    Some(format!("bis(η5-cyclopentadienyl){metal}(1+){}", &low[ion.len()..]))
}

/// "bis(η5-cyclopentadienido)iron(II)", "iron dicyclopentadienide", "di-π-cyclopentadienyliron":
/// other words for the rings of a metallocene; and those with a bridge of one atom, "1,1-dimethyl-
/// 1-sila[1]ferrocenophane", "1,1'-(phenylphosphinidene)ferrocene".
fn sandwich(name: &str) -> Option<String> {
    let low = name.to_lowercase().replace('⁵', "5").replace("η^5", "η5").replace("eta5", "η5").replace("{5}", "5");
    const RINGS: [&str; 5] = ["cyclopentadienido", "cyclopenta-2,4-dien-1-ido", "cyclopenta-2,4-dien-1-yl", "2,4-cyclopentadien-1-yl", "c5h5"];
    if let Some(ring) = RINGS.iter().find(|r| low.contains(&format!("η5-{r}"))) {
        return Some(low.replace(ring, "cyclopentadienyl"));
    }
    const METALS: [&str; 7] = ["iron", "ruthenium", "osmium", "nickel", "cobalt", "chromium", "vanadium"];
    let plain = low.replace("(ii)", "");
    for metal in METALS {
        let whole = [
            format!("{metal} dicyclopentadienide"), format!("{metal} cyclopentadienide"), format!("{metal} bis(cyclopentadienide)"), format!("di-π-cyclopentadienyl{metal}"), format!("dicyclopentadienyl {metal}"),
            format!("di-η5-cyclopentadienyl{metal}"), format!("bis(π-cyclopentadienyl){metal}"), format!("biscyclopentadienyl{metal}"), format!("biscyclopentadienyl {metal}"),
        ];
        if whole.contains(&plain) {
            return Some(format!("bis(η5-cyclopentadienyl){metal}"));
        }
    }
    const STEMS: [&str; 7] = ["ferrocen", "ruthenocen", "osmocen", "nickelocen", "cobaltocen", "chromocen", "vanadocen"];
    let stem = STEMS.iter().find(|s| low.contains(**s))?;
    // ("1,1-dimethyl[1]silaferrocenophane", "1,1-dimethyl-1-sila[1]ferrocenophane".)
    let low = ["sila", "phospha", "germa", "arsa", "stanna"].iter().find_map(|w| low.contains(&format!("[1]{w}{stem}ophane")).then(|| low.replace(&format!("[1]{w}"), &format!("-1-{w}[1]")))).unwrap_or_else(|| low.clone());
    if let Some(h) = low.strip_suffix(&format!("[1]{stem}ophane")) {
        let (h, bridge) = [("sila", "silanediyl"), ("phospha", "phosphanediyl"), ("germa", "germanediyl"), ("arsa", "arsanediyl"), ("stanna", "stannanediyl")].iter().find_map(|(a, b)| h.strip_suffix(a).map(|h| (h, *b)))?;
        let groups = h.trim_end_matches('-');
        let groups = groups.strip_suffix("-1").unwrap_or(groups).trim_start_matches("1,1-").trim_start_matches("1-");
        let groups = if groups == "1" { "" } else { groups };
        return (groups.is_empty() || groups.ends_with(['l', ')', 'o', 'y'])).then(|| format!("1,1'-({groups}{bridge}){stem}e"));
    }
    let inner = low.strip_suffix(&format!("{stem}e"))?;
    let inner = inner.strip_prefix("[1,1'-(").and_then(|i| i.strip_suffix(")]")).or_else(|| inner.strip_prefix("1,1'-(").and_then(|i| i.strip_suffix(')')))?;
    const ENDS: [(&str, &str); 8] = [
        ("phosphinidene", "phosphanediyl"), ("phosphinediyl", "phosphanediyl"), ("phosphanylidene", "phosphanediyl"), ("phosphino", "phosphanediyl"), ("silylene", "silanediyl"), ("silylidene", "silanediyl"), ("silyl", "silanediyl"),
        ("germylene", "germanediyl"),
    ];
    let new = ENDS.iter().find_map(|(old, new)| inner.strip_suffix(old).map(|g| format!("{g}{new}"))).unwrap_or_else(|| inner.to_string());
    Some(format!("1,1'-({new}){stem}e"))
}

/// "acetic acid, 1,2-ethanediyl ester", "propanethioic acid, 2,2-dimethyl-, S,S'-1,2-ethanediyl
/// ester", "propanedioic acid, 1,2-ethanediyl dimethyl ester": the index names of the esters of a
/// diol or triol, with an acid on each of its places, or with a dibasic one that an alcohol closes.
pub(crate) fn index_diester(name: &str) -> Option<String> {
    let head = cut(name, " ester")?;
    if !head.contains("yl") && !head.contains("ylene") {
        return None;
    }
    let (acid, groups) = {
        let (a, g) = head.rsplit_once(", ")?;
        if a.contains(", ") {
            // (The groups of the acid behind it: "propanethioic acid, 2,2-dimethyl-".)
            (crate::readmore::inverted(a)?, g)
        } else {
            (a.to_string(), g)
        }
    };
    // ("2-butenedioic acid (2E)-", "(2E)-but-2-enoic acid".)
    let (acid, descriptor) = match acid.strip_suffix(")-").and_then(|a| a.rsplit_once(" (")) {
        Some((a, d)) => (a.to_string(), format!("({})-", d.to_ascii_uppercase())),
        None => (acid, String::new()),
    };
    let stem = cut(&acid, "ic acid").filter(|s| !s.contains(' '))?;
    let small = stem.to_ascii_lowercase();
    let dibasic = ["dio", "dicarboxyl", "carbon", "carbonothio", "carbonodithio", "carbonotrithio", "dithio"].iter().any(|e| small.ends_with(e)) && !(small.ends_with("dithio") && !small.ends_with("carbonodithio"));
    if !dibasic && !["o", "carboxyl", "acet", "form", "carbam", "sulfon"].iter().any(|e| small.ends_with(e)) || ["trio", "tricarboxyl", "phosphor", "phosphon", "bor", "sulfur", "nitr"].iter().any(|e| small.ends_with(e)) {
        return None;
    }
    let ws = words(groups);
    let (joint, alkyl) = match &ws[..] {
        [j] if !dibasic => (j.as_str(), None),
        [j, a] if dibasic => (j.as_str(), Some(a.as_str())),
        _ => return None,
    };
    // The letters of its places: "S,S'-", and the numbers "1,1'-" that say nothing more.
    let (letters, joint) = match joint.split_once('-').filter(|(l, _)| l.split(',').all(|x| ["S", "O", "Se", "Te", "1"].contains(&x.trim_end_matches(['\'', '′'])))&& l.contains(['\'', '′'])) {
        Some((l, j)) => (if l.starts_with('1') { String::new() } else { format!("{l}-") }, j),
        None => (String::new(), joint),
    };
    let bare = joint.strip_prefix('(').and_then(|j| j.strip_suffix(')')).unwrap_or(joint);
    let ends: &[(&str, usize, &str)] = if bare.starts_with("nitrilotri") { &[("diyl", 3, "tris")] } else { &[("diyl", 2, "bis"), ("phenylene", 2, "bis"), ("triyl", 3, "tris"), ("tetrayl", 4, "tetrakis")] };
    let (n, times) = ends.iter().find(|e| bare.ends_with(e.0) || bare.ends_with(&format!("{})", e.0))).map(|e| (e.1, e.2))?;
    if !letters.is_empty() && letters.split(',').count() != n {
        return None;
    }
    let once = format!("{times}[{descriptor}{stem}ate]");
    let marked = if letters.is_empty() && !bare.contains('(') { bare.to_string() } else { format!("({bare})") };
    match alkyl {
        None => Some(format!("{letters}{marked} {once}")),
        Some(a) => {
            // ("4,4'-dimethyl": the other ends of the acids.)
            let a = a.split_once('-').filter(|x| x.0.chars().all(|c| c.is_ascii_digit() || matches!(c, ',' | '\'' | '′'))).map_or(a, |x| x.1);
            let has = ["", "", "di", "tri", "tetra"][n];
            (a.ends_with("yl") || a.ends_with(')')).then_some(())?;
            (a.starts_with(has) || a.starts_with(times)).then(|| format!("{a} {letters}{marked} {once}"))
        }
    }
}

/// The compounds of titanium and its kin with cyclopentadienyl rings and halogen atoms, hydride or
/// methyl groups, by their additive names: "bis(cyclopentadienyl)zirconium(IV) dichloride",
/// "zirconocene chloride hydride", "dimethyltitanocene", "cyclopentadienyltitanium trichloride".
fn with_rings(name: &str) -> Option<String> {
    const METALS: [(&str, &str, &str); 8] = [
        ("titanium", "titanocene", "iv"), ("zirconium", "zirconocene", "iv"), ("hafnium", "hafnocene", "iv"), ("vanadium", "vanadocene", "iv"),
        ("niobium", "niobocene", "iv"), ("tantalum", "tantalocene", "iv"), ("molybdenum", "molybdocene", "iv"), ("tungsten", "tungstenocene", "iv"),
    ];
    // What the metal has beside the rings, as a word behind it and as a prefix.
    const TWO: [(&str, &str, &str); 9] = [
        ("dichloride", "dichloro", "dichlorido"), ("dibromide", "dibromo", "dibromido"), ("diiodide", "diiodo", "diiodido"), ("difluoride", "difluoro", "difluorido"),
        ("dihydride", "dihydro", "dihydrido"), ("dimethyl", "dimethyl", "dimethyl"), ("chloride hydride", "chlorohydro", "chloridohydrido"),
        ("hydrochloride", "chlorohydrido", "chloridohydrido"), ("chlorohydride", "hydridochloro", "chloridohydrido"),
    ];
    const THREE: [(&str, &str, &str); 4] = [("trichloride", "trichloro", "trichlorido"), ("tribromide", "tribromo", "tribromido"), ("trifluoride", "trifluoro", "trifluorido"), ("trimethyl", "trimethyl", "trimethyl")];
    let low = name.to_lowercase().replace("(iv)", "").replace("η⁵-", "").replace("η5-", "");
    let (metal, ocene, state) = *METALS.iter().find(|m| low.contains(m.0) || low.contains(m.1))?;
    for (behind, front, ligands) in TWO {
        if low == format!("{ocene} {behind}") || low == format!("{front}{ocene}") {
            return Some(format!("{ligands}bis(η5-cyclopentadienyl){metal}({state})"));
        }
        for ring in ["cyclopentadienyl", "pentamethylcyclopentadienyl"] {
            let rings = [format!("bis({ring})"), format!("di{ring}")];
            if rings.iter().any(|r| [format!("{r}{metal} {behind}"), format!("{r}{front}{metal}"), format!("{front}{r}{metal}")].contains(&low)) {
                return Some(format!("{ligands}bis(η5-{ring}){metal}({state})"));
            }
        }
    }
    for (behind, front, ligands) in THREE {
        for ring in ["cyclopentadienyl", "pentamethylcyclopentadienyl"] {
            let whole = [format!("{ring}{metal} {behind}"), format!("({ring}){metal} {behind}"), format!("{ring}{front}{metal}"), format!("({ring}){front}{metal}"), format!("{front}({ring}){metal}"), format!("{front}{ring}{metal}")];
            if whole.contains(&low) && matches!(metal, "titanium" | "zirconium" | "hafnium") {
                return Some(format!("{ligands}(η5-{ring}){metal}({state})"));
            }
        }
    }
    None
}

/// "sodium hexafluorophosphate(1−)": an ion whose word says its charge already.
fn charge_number(name: &str) -> Option<String> {
    let h = ["(1−)", "(1-)"].iter().find_map(|c| name.strip_suffix(c))?;
    let low = h.to_ascii_lowercase();
    ["hexafluorophosphate", "tetrafluoroborate", "hexafluoroantimonate", "hexafluoroarsenate", "tetraphenylborate", "tetrahydridoborate", "tetrahydroborate"].iter().any(|w| low.ends_with(w)).then(|| h.to_string())
}

/// "disodium 4-(dithiocarboxy)piperazine-1-carbodithioate", "disodium 4-oxo-4-sulfanylbutanoate":
/// the salt of two metal ions, whose name leaves the group of a thio acid in front of the ending
/// its hydrogen atom. (With "carboxy" and "sulfo" such names are read by the count of charges.)
fn charged_groups(name: &str) -> Option<String> {
    let (metals, ion) = name.split_once(' ')?;
    let low = metals.to_ascii_lowercase();
    let kept = ion.strip_prefix("hydrogen ").unwrap_or(ion);
    let several = ["di", "tri", "tetra"].iter().any(|m| low.starts_with(m)) || ["calcium", "magnesium", "barium", "strontium", "zinc", "copper(ii)"].contains(&low.as_str());
    if !several || kept != ion || !(ion.ends_with("ate") || ion.ends_with("ate)")) {
        return None;
    }
    const GROUPS: [(&str, &str); 7] = [
        ("dithiocarboxy", "carbodithioato"),
        ("sulfanylcarbonothioyl", "carbodithioato"),
        ("sulfanylcarbonyl", "carbothioato"),
        ("hydroxycarbonothioyl", "carbothioato"),
        ("sulfanylsulfonyl", "sulfonothioato"),
        ("hydroxysulfonothioyl", "sulfonothioato"),
        ("mercaptocarbonyl", "carbothioato"),
    ];
    let mut out = GROUPS.iter().fold(ion.to_string(), |t, (acid, anion)| t.replace(acid, anion));
    // At the end of a chain: "4-oxo-4-sulfanyl", "4-sulfanyl-4-sulfanylidene".
    for n in 2..=12 {
        out = out.replace(&format!("{n}-oxo-{n}-sulfanylidene"), &format!("{n}-oxo-{n}-\u{0}"));
        out = out.replace(&format!("{n}-oxo-{n}-sulfanyl"), &format!("{n}-oxo-{n}-sulfido")).replace('\u{0}', "sulfanylidene");
        out = out.replace(&format!("{n}-sulfanyl-{n}-sulfanylidene"), &format!("{n}-sulfanylidene-{n}-sulfido"));
    }
    (out != ion).then(|| format!("{metals} {out}"))
}

/// The rules of this module for a name that is not read as it stands.
pub(crate) fn said(name: &str) -> Option<String> {
    alkoxides(name)
        .or_else(|| with_rings(name))
        .or_else(|| charge_number(name))
        .or_else(|| cut(name, "pseudothiourea").map(|h| format!("{h}isothiourea")))
        .or_else(|| on_metal(name))
        .or_else(|| older_groups(name))
        .or_else(|| ammonium_letters(name))
        .or_else(|| metallocenium(name))
        .or_else(|| written_letters(name))
        .or_else(|| crate::readmore::by_word(name, places_left))
        .or_else(|| sandwich(name))
        .or_else(|| charged_groups(name))
        .filter(|n| n != name)
}
