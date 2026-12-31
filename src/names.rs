//! Chemical names, offline: a built-in list of common compounds plus systematic
//! names for alkanes and cycloalkanes (with alkyl branches).

use crate::chem;
use crate::doc::{Doc, Stereo};
use crate::formats;
use std::collections::{HashMap, HashSet};

pub const COMMON: &[(&str, &str)] = &[
    ("water", "O"),
    ("ammonia", "N"),
    ("borane", "B"),
    ("hydrogen peroxide", "OO"),
    ("hydrogen sulfide", "S"),
    ("carbon dioxide", "O=C=O"),
    ("carbon monoxide", "[C-]#[O+]"),
    ("hydrochloric acid", "Cl"),
    ("hydrogen chloride", "Cl"),
    ("methanol", "CO"),
    ("ethanol", "CCO"),
    ("propan-1-ol", "CCCO"),
    ("1-propanol", "CCCO"),
    ("propan-2-ol", "CC(C)O"),
    ("isopropanol", "CC(C)O"),
    ("butan-1-ol", "CCCCO"),
    ("tert-butanol", "CC(C)(C)O"),
    ("ethylene glycol", "OCCO"),
    ("glycerol", "OCC(O)CO"),
    ("formaldehyde", "C=O"),
    ("acetaldehyde", "CC=O"),
    ("acetone", "CC(C)=O"),
    ("butanone", "CCC(C)=O"),
    ("formic acid", "OC=O"),
    ("acetic acid", "CC(O)=O"),
    ("propionic acid", "CCC(O)=O"),
    ("butyric acid", "CCCC(O)=O"),
    ("oxalic acid", "OC(=O)C(O)=O"),
    ("lactic acid", "CC(O)C(O)=O"),
    ("citric acid", "OC(=O)CC(O)(CC(O)=O)C(O)=O"),
    ("acrylic acid", "C=CC(O)=O"),
    ("methyl acetate", "COC(C)=O"),
    ("ethyl acetate", "CCOC(C)=O"),
    ("acetic anhydride", "CC(=O)OC(C)=O"),
    ("acetyl chloride", "CC(Cl)=O"),
    ("acetamide", "CC(N)=O"),
    ("urea", "NC(N)=O"),
    ("dimethyl sulfoxide", "CS(C)=O"),
    ("dmso", "CS(C)=O"),
    ("dimethylformamide", "CN(C)C=O"),
    ("dmf", "CN(C)C=O"),
    ("acetonitrile", "CC#N"),
    ("diethyl ether", "CCOCC"),
    ("tetrahydrofuran", "C1CCOC1"),
    ("thf", "C1CCOC1"),
    ("1,4-dioxane", "C1COCCO1"),
    ("dichloromethane", "ClCCl"),
    ("chloroform", "ClC(Cl)Cl"),
    ("carbon tetrachloride", "ClC(Cl)(Cl)Cl"),
    ("chloromethane", "CCl"),
    ("methylamine", "CN"),
    ("ethylamine", "CCN"),
    ("dimethylamine", "CNC"),
    ("trimethylamine", "CN(C)C"),
    ("triethylamine", "CCN(CC)CC"),
    ("ethene", "C=C"),
    ("ethylene", "C=C"),
    ("propene", "CC=C"),
    ("ethyne", "C#C"),
    ("acetylene", "C#C"),
    ("buta-1,3-diene", "C=CC=C"),
    ("isoprene", "CC(=C)C=C"),
    ("benzene", "c1ccccc1"),
    ("toluene", "Cc1ccccc1"),
    ("xylene", "Cc1ccccc1C"),
    ("styrene", "C=Cc1ccccc1"),
    ("phenol", "Oc1ccccc1"),
    ("aniline", "Nc1ccccc1"),
    ("anisole", "COc1ccccc1"),
    ("benzaldehyde", "O=Cc1ccccc1"),
    ("benzoic acid", "OC(=O)c1ccccc1"),
    ("acetophenone", "CC(=O)c1ccccc1"),
    ("benzyl alcohol", "OCc1ccccc1"),
    ("nitrobenzene", "[O-][N+](=O)c1ccccc1"),
    ("chlorobenzene", "Clc1ccccc1"),
    ("bromobenzene", "Brc1ccccc1"),
    ("benzonitrile", "N#Cc1ccccc1"),
    ("naphthalene", "c1ccc2ccccc2c1"),
    ("anthracene", "c1ccc2cc3ccccc3cc2c1"),
    ("phenanthrene", "c1ccc2c(c1)ccc1ccccc12"),
    ("biphenyl", "c1ccc(cc1)-c1ccccc1"),
    ("pyridine", "c1ccncc1"),
    ("pyrimidine", "c1cncnc1"),
    ("pyrazine", "c1cnccn1"),
    ("pyrrole", "c1cc[nH]c1"),
    ("furan", "c1ccoc1"),
    ("thiophene", "c1ccsc1"),
    ("imidazole", "c1c[nH]cn1"),
    ("pyrazole", "c1cc[nH]n1"),
    ("oxazole", "c1cocn1"),
    ("thiazole", "c1cscn1"),
    ("indole", "c1ccc2[nH]ccc2c1"),
    ("quinoline", "c1ccc2ncccc2c1"),
    ("isoquinoline", "c1ccc2cnccc2c1"),
    ("purine", "c1ncc2[nH]cnc2n1"),
    ("piperidine", "C1CCNCC1"),
    ("piperazine", "C1CNCCN1"),
    ("morpholine", "C1COCCN1"),
    ("pyrrolidine", "C1CCNC1"),
    ("cyclohexanone", "O=C1CCCCC1"),
    ("cyclohexanol", "OC1CCCCC1"),
    ("cyclohexene", "C1CCC=CC1"),
    ("glycine", "NCC(O)=O"),
    ("alanine", "CC(N)C(O)=O"),
    ("valine", "CC(C)C(N)C(O)=O"),
    ("leucine", "CC(C)CC(N)C(O)=O"),
    ("serine", "NC(CO)C(O)=O"),
    ("cysteine", "NC(CS)C(O)=O"),
    ("phenylalanine", "NC(Cc1ccccc1)C(O)=O"),
    ("proline", "OC(=O)C1CCCN1"),
    ("glucose", "OCC1OC(O)C(O)C(O)C1O"),
    ("aspirin", "CC(=O)Oc1ccccc1C(O)=O"),
    ("acetylsalicylic acid", "CC(=O)Oc1ccccc1C(O)=O"),
    ("salicylic acid", "OC(=O)c1ccccc1O"),
    ("paracetamol", "CC(=O)Nc1ccc(O)cc1"),
    ("acetaminophen", "CC(=O)Nc1ccc(O)cc1"),
    ("ibuprofen", "CC(C)Cc1ccc(cc1)C(C)C(O)=O"),
    ("caffeine", "Cn1cnc2c1c(=O)n(C)c(=O)n2C"),
    ("nicotine", "CN1CCCC1c1cccnc1"),
    ("vanillin", "COc1cc(C=O)ccc1O"),
    ("menthol", "CC(C)C1CCC(C)CC1O"),
    ("cholesterol", "CC(C)CCCC(C)C1CCC2C3CC=C4CC(O)CCC4(C)C3CCC12C"),
    ("dopamine", "NCCc1ccc(O)c(O)c1"),
    ("serotonin", "NCCc1c[nH]c2ccc(O)cc12"),
    ("adrenaline", "CNCC(O)c1ccc(O)c(O)c1"),
    ("benzophenone", "O=C(c1ccccc1)c1ccccc1"),
    ("triphenylphosphine", "c1ccc(cc1)P(c1ccccc1)c1ccccc1"),
];

const ALK: [&str; 21] = [
    "", "meth", "eth", "prop", "but", "pent", "hex", "hept", "oct", "non", "dec", "undec", "dodec", "tridec", "tetradec", "pentadec", "hexadec",
    "heptadec", "octadec", "nonadec", "icos",
];

const MULT: [&str; 11] = ["", "", "di", "tri", "tetra", "penta", "hexa", "hepta", "octa", "nona", "deca"];

/// Every built-in name: the common list, inorganic compounds and the longer list of drugs,
/// natural products, vitamins and reagents.
pub fn all_names() -> impl Iterator<Item = &'static (&'static str, &'static str)> {
    COMMON.iter().chain(crate::inorganic::NAMES.iter()).chain(crate::compounds::MORE.iter())
}

/// What a typed name is drawn as: its structure, or, for an ester of a thio, seleno or telluro
/// acid whose name does not say which atom carries the organyl group ("methyl
/// ethanethioate"), each of the esters it may be, with "and/or" between them. The acids
/// themselves interconvert and are drawn in one form; the esters do not (P-65.6.3.3.7).
pub fn name_to_drawing(name: &str) -> Option<Doc> {
    typed_name(name).ok()
}

/// The drawing of a typed name; Err(true) where the name leaves open where a group is, and no
/// drawing can show that.
pub fn typed_name(name: &str) -> Result<Doc, bool> {
    use crate::variable::{Said, from_name, from_variant};
    // A pasted page is no name. (The longest of 262,000 names has 449 letters, and the one copied
    // with most labels around it 53 words. A page full of names would take minutes to try.)
    if name.chars().nth(1500).is_some() || name.split_whitespace().nth(60).is_some() {
        return Err(false);
    }
    let even = even_letters(name);
    let name = even.as_ref();
    if let Some(d) = formula_in_russian_letters(name) {
        return Ok(d);
    }
    // A group at a place the name does not say: "chlorobenzoic acid".
    if let Some((d, text)) = read_copied_as(name, &|n| ester_alternatives(n).or_else(|| name_to_structure(n))) {
        // (Read as an ester without its space: "ethyl[1,1'-biphenyl]-4-carboxylate".)
        let joined = text.replace("- ", "-");
        let ester = (net_charge(&d) == 0 && joined.ends_with("ate") && !joined.trim().contains(' ')).then(|| ester_without_space(&joined)).flatten();
        let text = ester.map_or(text, |e| e.1);
        // ("[2,2']bi(1H-benzimidazolyl)": the ring in marks is no group without a place.)
        let text = crate::oldpairs::plain(&text).unwrap_or(text);
        return match from_name(&text) {
            Some(Said::Drawn(d)) => Ok(*d),
            Some(Said::Missing) => Err(true),
            None => Ok(d),
        };
    }
    // Such a name may leave more than one place open, and not be read otherwise.
    match from_name(name) {
        Some(Said::Drawn(d)) => Ok(*d),
        Some(Said::Missing) => Err(true),
        // ("Benzene, dichloro-", "2- chloro nitrobenzoic acid": in the words it would be read in.)
        None => crate::readmore::ways(name)[1..]
            .iter()
            .rev()
            .chain(&crate::readfix::repairs(name))
            .find_map(|n| match from_variant(n)? {
                Said::Drawn(d) => Some(*d),
                Said::Missing => None,
            })
            .ok_or(false),
    }
}

/// A straight double quote after a place, typed for a double prime: "2,2':6',2"-terpyridine".
fn double_primes(name: &str) -> Option<String> {
    let ch: Vec<char> = if name.contains('"') { name.chars().collect() } else { return None };
    let place = |k: usize| match ch[k] {
        c if c.is_ascii_digit() || matches!(c, '\'' | '\u{2032}' | '\u{2033}' | '"') => true,
        c => matches!(c, 'N' | 'O' | 'P' | 'S' | 'n' | 'a'..='h') && (k == 0 || !ch[k - 1].is_alphabetic()),
    };
    let is = |k: usize| ch[k] == '"' && k > 0 && place(k - 1) && ch.get(k + 1).is_some_and(|c| ",:-)]'\"".contains(*c));
    (0..ch.len()).any(is).then(|| (0..ch.len()).map(|k| if is(k) { "''".to_string() } else { ch[k].to_string() }).collect())
}

/// The text with "й" and the like in one piece, and with every letter whose small form takes
/// another number of bytes ("İ", "ẞ", the kelvin sign) in its small form: the reader finds its
/// places in the small letters and cuts the name itself there. The one sign that a PDF has for
/// "fi" or "fl" becomes its letters.
pub(crate) fn even_letters(name: &str) -> std::borrow::Cow<'_, str> {
    if let Some(n) = double_primes(name) {
        return even_letters(&n).into_owned().into();
    }
    let odd = |c: char| c.to_lowercase().map(char::len_utf8).sum::<usize>() != c.len_utf8();
    let loose = |c: char| ('\u{300}'..='\u{36f}').contains(&c);
    if !name.chars().any(|c| odd(c) || loose(c) || ('\u{fb00}'..='\u{fb04}').contains(&c)) {
        return name.into();
    }
    const JOINED: [(&str, &str); 19] = [
        ("\u{fb00}", "ff"), ("\u{fb01}", "fi"), ("\u{fb02}", "fl"), ("\u{fb03}", "ffi"), ("\u{fb04}", "ffl"),
        ("и\u{306}", "й"), ("И\u{306}", "Й"), ("е\u{308}", "ё"), ("Е\u{308}", "Ё"), ("a\u{308}", "ä"), ("o\u{308}", "ö"), ("u\u{308}", "ü"),
        ("A\u{308}", "Ä"), ("O\u{308}", "Ö"), ("U\u{308}", "Ü"), ("e\u{301}", "é"), ("e\u{300}", "è"), ("n\u{303}", "ñ"), ("c\u{327}", "ç"),
    ];
    let joined = JOINED.iter().fold(name.to_string(), |s, (a, b)| s.replace(a, b));
    joined.chars().map(|c| if odd(c) { c.to_lowercase().to_string() } else { c.to_string() }).collect::<String>().into()
}

/// A formula typed with Russian letters that look like the Latin ones: "Н2О", "СаСО3", "КОН".
/// Only what is a compound's formula in Latin letters, not a word or a SMILES.
fn formula_in_russian_letters(name: &str) -> Option<Doc> {
    const LIKE: [(char, char); 20] = [
        ('А', 'A'), ('В', 'B'), ('С', 'C'), ('Е', 'E'), ('Н', 'H'), ('К', 'K'), ('М', 'M'), ('О', 'O'), ('Р', 'P'), ('Т', 'T'), ('Х', 'X'), ('У', 'Y'), ('І', 'I'),
        ('а', 'a'), ('е', 'e'), ('о', 'o'), ('с', 'c'), ('р', 'p'), ('у', 'y'), ('і', 'i'),
    ];
    let russian = |c: char| ('\u{0400}'..='\u{04FF}').contains(&c);
    let text = name.trim();
    if !text.chars().any(russian) || text.contains(' ') || !text.starts_with(|c: char| c.is_uppercase() || c == '(' || c == '[') {
        return None;
    }
    let latin: Option<String> = text.chars().map(|c| if russian(c) { LIKE.iter().find(|l| l.0 == c).map(|l| l.1) } else { Some(c) }).collect();
    let latin = latin?;
    let d = name_to_structure(&latin)?;
    let smiles = formats::parse_smiles(&latin).ok();
    (!smiles.is_some_and(|s| same_structure(&s, &d))).then_some(d)
}

/// The English readings of a name in Russian, None where it has none. (One with a letter of that
/// alphabet left in it has not been understood, and would be read as the same name again.)
fn local_readings(name: &str) -> Option<Vec<String>> {
    // (The parts of a mixture are read one by one.)
    if name.contains('—') {
        return None;
    }
    let mut r = crate::localname::english_readings(name);
    if r.is_empty() {
        return None;
    }
    r.retain(|r| !r.chars().any(|c| ('\u{0400}'..='\u{04FF}').contains(&c)));
    Some(r)
}

/// The English readings of a Russian name of an older or a spoken kind: "метиловый спирт".
fn typed_readings(name: &str) -> Vec<String> {
    // (The dash of a mixture, or of two surnames: "периодинан Десса — Мартина".)
    if name.contains('—') {
        return crate::localname::usual_name(&name.replace(" — ", "-").replace('—', "-")).map(str::to_string).into_iter().collect();
    }
    let mut r = crate::localname::typed_readings(name);
    r.retain(|r| !r.chars().any(|c| ('\u{0400}'..='\u{04FF}').contains(&c)));
    r.truncate(40);
    r
}

/// The reading that is meant, with its compound. One Russian name can be read as an ester and
/// as an anion: "фенилацетат" is phenyl acetate and the anion of phenylacetic acid,
/// "(пропан-2-ил)ацетат" isopropyl acetate, or, joined to one word, the anion of
/// 3-methylbutanoic acid. The compound that Formula itself gives the typed name is meant, one
/// without a charge first; where there is none, an ester goes before an anion alone.
fn meant_reading(name: &str, readings: &[String], reader: &dyn Fn(&str) -> Option<Doc>) -> Option<(String, Doc)> {
    let mut left = readings.iter();
    if !crate::localname::ester_or_anion(name) {
        return left.find_map(|r| reader(r).map(|d| (r.clone(), d)));
    }
    // (An anion's name must be the typed one to the letter: "метил(этил)пропандиоат" is the
    // anion's, "метилэтилпропандиоат" the ester's.)
    let rank = |d: &Doc| crate::localname::written_as(name, d).map(|k| (net_charge(d) != 0, k)).filter(|r| *r != (true, 1));
    // The esters are looked at first, and one of exactly the typed name is taken at once: as one
    // word, "{…cyclopentane-1,2,3-triyl}tribenzoate" is tried as every kind of multiplied parent,
    // for many seconds.
    let mut esters: Vec<(&String, Option<Doc>)> = Vec::new();
    if readings.first().is_some_and(|r| !r.contains(' ')) {
        for r in readings.iter().filter(|r| r.contains(' ')).take(40) {
            let d = reader(r);
            if let Some(d) = d.as_ref().filter(|d| net_charge(d) == 0 && counted_ester(r) || rank(d) == Some((false, 0))) {
                return Some((r.clone(), d.clone()));
            }
            esters.push((r, d));
            if esters.iter().filter(|e| e.1.is_some()).count() > 6 {
                break;
            }
        }
    }
    let mut known = |r: &String| match esters.iter().position(|e| e.0 == r) {
        Some(k) => esters.swap_remove(k).1,
        None => reader(r),
    };
    let (text, first) = left.by_ref().find_map(|r| known(r).map(|d| (r.clone(), d)))?;
    let own = rank(&first);
    if own == Some((false, 0)) {
        return Some((text, first));
    }
    let anion = net_charge(&first) < 0;
    let mut found = vec![(own, text, first)];
    for r in left.take(40) {
        if found.len() > 6 {
            break;
        }
        // (Beside an uncharged first reading only its like is of interest, and beside an anion
        // only an ester, whose name has a space.)
        let Some(d) = r.contains(' ').then(|| known(r)).flatten() else { continue };
        if net_charge(&d) != 0 || found.iter().any(|f| same_structure(&f.2, &d)) {
            continue;
        }
        let k = rank(&d);
        found.push((k, r.clone(), d));
        if k == Some((false, 0)) {
            break;
        }
    }
    let best = match (0..found.len()).filter(|&k| found[k].0.is_some()).min_by_key(|&k| found[k].0) {
        Some(k) => k,
        None if anion => (1..found.len()).find(|&k| ester_as_said(&found[k].1, &found[k].2)).unwrap_or(0),
        None => 0,
    };
    let (_, text, d) = found.swap_remove(best);
    Some((text, d))
}

/// Whether a name counts as many acids as its group has places, as only an ester's does:
/// "propane-1,2,3-triyl triacetate", "ethylene bis(chloroacetate)".
fn counted_ester(name: &str) -> bool {
    let Some((group, acid)) = name.rsplit_once(' ') else { return false };
    let group = group.trim_end_matches([')', ']', '}']);
    [("di", "bis"), ("tri", "tris"), ("tetra", "tetrakis"), ("penta", "pentakis"), ("hexa", "hexakis")]
        .iter()
        .any(|(m, b)| (group.strip_suffix("yl").is_some_and(|g| g.ends_with(m)) || *m == "di" && group.ends_with("ylene")) && (acid.starts_with(m) || acid.starts_with(b)))
}

/// Whether the ester `d` is what "group acid" says, read from a name written as one word. Not
/// where the group is an acyl group ("ацетилсалицилат" is no anhydride) or on nitrogen
/// ("(R)-[(ацетил)амино](фенил)ацетат" is an amino acid's anion), where a number in
/// front of it is not its own ("4-phenyl butanoate", from "4-фенилбутаноат"), or where more
/// groups were drawn than named ("methyl succinate" as the dimethyl ester).
fn ester_as_said(reading: &str, d: &Doc) -> bool {
    let Some((group, acid)) = reading.rsplit_once(' ') else { return false };
    if ["oyl", "carbonyl", "sulfonyl", "sulfinyl", "acetyl", "formyl", "amino"].iter().any(|e| group.trim_end_matches([')', ']', '}']).ends_with(e)) {
        return false;
    }
    let bare = group.trim_start_matches(|c: char| c.is_ascii_digit());
    // ("2-methylpropan-2-yl" and "2-ethylhexyl" have their number, also where it goes without
    // saying.)
    let simple = |g: &&str| bare.len() < group.len() && !g.contains(|c: char| c.is_ascii_digit()) && *g != "ethylhexyl";
    if let Some(bare) = bare.strip_prefix('-').filter(simple) {
        if name_to_structure(&format!("{bare} {acid}")).is_some_and(|e| same_structure(&e, d)) {
            return false;
        }
    }
    let own = structure_names(d).0.unwrap_or_default();
    !["di", "tri", "tetra"].iter().any(|m| own.starts_with(&format!("{m}{group} ")))
}

/// The structure of a name as it was typed or pasted: read as it stands (`name_to_structure`,
/// which the app's own steps use), or, where that fails, without the damage of copying.
pub fn name_to_structure_copied(name: &str) -> Option<Doc> {
    read_copied(&even_letters(name), &|n| name_to_structure(n))
}

/// A name damaged in copying (a line break in it, the compound's number after it) is read by
/// `reader` without the damage, where it is not read as it stands.
fn read_copied(name: &str, reader: &dyn Fn(&str) -> Option<Doc>) -> Option<Doc> {
    read_copied_as(name, reader).map(|x| x.0)
}

/// The same with the name as it was read in the end; no text where the compound was put
/// together without the reader.
fn read_copied_as(name: &str, reader: &dyn Fn(&str) -> Option<Doc>) -> Option<(Doc, String)> {
    // A usual name in Russian, whole: "оксиэтилидендифосфоновая кислота" has a hydroxy group.
    if let Some(x) = crate::localname::usual_name(name).filter(|n| *n != name).and_then(|n| read_copied_as(n, reader)) {
        return Some(x);
    }
    // A name in Russian goes the whole way in the English words that are meant.
    let local = local_readings(name).unwrap_or_default();
    if let Some((english, _)) = meant_reading(name, &local, reader) {
        return read_copied_as(&english, reader);
    }
    // ("триэтилцитрат": what only this way reads, the esters first.)
    let (esters, others): (Vec<&String>, Vec<&String>) = local.iter().partition(|r| r.contains(' '));
    if let Some(x) = esters.into_iter().chain(others).take(6).find_map(|r| read_copied_as(r, reader)) {
        return Some(x);
    }
    let typed = typed_readings(name);
    if let Some((english, _)) = meant_reading(name, &typed, reader) {
        return read_copied_as(&english, reader);
    }
    if let Some(x) = typed.iter().take(6).find_map(|r| read_copied_as(r, reader)) {
        return Some(x);
    }
    crate::multiplic::typed(|| {
        let (d, text) = read_typed(name, reader)?;
        Some((crate::readstereo::settled(name, d, reader)?, text))
    })
}

/// The compound of such a name, before the configuration the name states is compared with it.
fn read_typed(name: &str, reader: &dyn Fn(&str) -> Option<Doc>) -> Option<(Doc, String)> {
    use crate::readfirst::First;
    let same = |n: &str| reader(n).map(|d| (d, n.to_string()));
    let changed = |n: &str| same(n).or_else(|| crate::readmore::read_as(n, reader));
    // What would come out as another compound, or without the configuration its usual name says.
    match crate::readfirst::first(name, reader) {
        Some(First::Drawn(d)) => return Some((d, String::new())),
        Some(First::Refused) => return None,
        Some(First::Only(n)) => return changed(&n),
        Some(First::Read(n)) => {
            if let Some(x) = changed(&n) {
                return Some(x);
            }
        }
        None => {}
    }
    let read = reader(name);
    // "ethylacetate", "ethyl{[…]sulfanyl}acetate", "methyl-4-nitrobenzoate": an ester written
    // without its space. Read as it stands such a name is an anion's.
    // (But the ions of "1-ethyl-3-phenyldiphosphonate" are what they say, and so is that of an acid
    // with two groups, the second of them in marks: "ethyl(methyl)phosphinate".)
    let two_groups = |n: &str| {
        let rest = n.rfind([')', ']', '}']).map_or("", |k| &n[k + 1..]);
        ["phosphin", "arsin", "stibin", "borin"].iter().any(|w| rest.starts_with(w)) && (rest.ends_with("ate") || rest.ends_with("ite"))
    };
    if let Some(d) = read.as_ref().filter(|d| net_charge(d) < 0 && !crate::polyacid::numbered(name) && !two_groups(name.trim())) {
        if let Some(e) = ester_without_space(name).filter(|e| net_charge(&e.0) == 0 && e.0.atoms.len() == d.atoms.len()) {
            return Some(e);
        }
    }
    // (The ways of writing of `readmore` before the damage of copying: a name that is whole in
    // one of them is not damaged.)
    // (They are ways of naming compounds: in a group named alone, "oxydi-2,1-ethanediyl", the
    // words would join up differently.)
    let compound = |d: &Doc| d.atoms.iter().all(|a| a.radical == 0 || matches!(a.el, 7 | 8));
    read.map(|d| (d, name.to_string()))
        .or_else(|| ester_without_space(name))
        .or_else(|| crate::readmore::read_as(name, reader).filter(|x| compound(&x.0)))
        .or_else(|| crate::readfix::repairs(name).iter().find_map(|n| same(n).filter(|d| net_charge(&d.0) == 0 || !n.ends_with("ate")).or_else(|| ester_without_space(n)).or_else(|| same(n))))
}

fn net_charge(d: &Doc) -> i32 {
    d.atoms.iter().map(|a| a.charge as i32).sum()
}

/// An ester whose name was written without its space, or with a hyphen for it. The group is
/// everything up to a "yl" outside all brackets; a name that is not read with it apart from the
/// acid is none. The structure, and the name with its space.
fn ester_without_space(name: &str) -> Option<(Doc, String)> {
    let plain = name.trim().replace(['\u{2010}', '\u{2011}', '\u{2012}', '\u{2013}', '\u{2212}'], "-");
    let t = plain.as_str();
    let low = t.to_lowercase();
    if low.len() != t.len() || !low.ends_with("ate") {
        return None;
    }
    let (mut depth, b) = (0i32, low.as_bytes());
    for i in 0..b.len() {
        match b[i] {
            b'(' | b'[' | b'{' => depth += 1,
            b')' | b']' | b'}' => depth -= 1,
            _ => {}
        }
        // ("(cyclohexyl)-4-fluorobenzoate": the group in marks too.)
        let marked = b[i] == b')' && b[0] == b'(' && crate::readwords::level_end(&low, 1) == i && low[..i].ends_with("yl") && b.get(i + 1) == Some(&b'-');
        if depth != 0 || !low.is_char_boundary(i + 1) || !(low[..=i].ends_with("yl") || marked) {
            continue;
        }
        let (group, rest) = (&t[..=i], &t[i + 1..]);
        // Written on, only after a plain alkyl group at the front and before the acid's own
        // name or its bracket: "methylbenzoate", not "methylidene…" or "ethylamino…".
        let plain = ["methyl", "ethyl", "propyl", "isopropyl", "butyl", "isobutyl", "tert-butyl", "allyl", "benzyl", "dimethyl", "diethyl", "diisopropyl", "dibutyl", "diphenyl", "dibenzyl"].contains(&&low[..=i]);
        // ("chloromethyl[1,4'-bipiperidine]-1'-carboxylate": before a system in brackets too.)
        let plain = plain || low[..=i].chars().all(|c| c.is_ascii_lowercase()) && rest.strip_prefix('[').is_some_and(|r| r.starts_with(|c: char| c.is_ascii_digit()));
        let bare = rest.starts_with(['(', '[', '{']) || rest.chars().all(|c| c.is_ascii_lowercase()) && !["phosph", "sulf", "carbam", "carbonate", "xanth", "bor", "malon", "succin", "glutar"].iter().any(|w| rest.contains(w));
        let acid = match rest.strip_prefix('-') {
            Some(r) => r.trim_start(),
            None if plain && bare => rest,
            None => continue,
        };
        // ("N-butyl-N-ethylcarbamate", "N-butyl-P-methylphosphonamidate": where the acid's groups
        // have letters, so has this one, and it is no n-butyl ester.)
        let on_nitrogen = group.rsplit(' ').next().is_some_and(|w| w.starts_with("N-")) && ["N-", "N,", "N'", "N′", "P-", "P,"].iter().any(|l| acid.starts_with(l));
        if acid.is_empty() || on_nitrogen {
            continue;
        }
        let spaced = format!("{group} {acid}");
        if let Some(e) = name_to_structure(&spaced).filter(|e| net_charge(e) == 0) {
            return Some((e, spaced));
        }
    }
    None
}

/// The esters an unlettered name may stand for, side by side. None when the name says the
/// atom, or names one structure only.
fn ester_alternatives(name: &str) -> Option<Doc> {
    let t = name.trim();
    // "ethyl phenylthiocarbamate" as "ethyl phenylcarbamothioate".
    let now = crate::thiocarbonic::older_words(t);
    let t = now.as_deref().unwrap_or(t);
    // "ethyl thioacetate" as "ethyl ethanethioate".
    let usual = [(" thioacetate", " ethanethioate"), (" thiobenzoate", " benzenecarbothioate"), (" thiopropionate", " propanethioate"), (" thiobutyrate", " butanethioate")].iter().find_map(|(old, new)| Some(format!("{}{new}", t.strip_suffix(old)?)));
    let t = usual.as_deref().unwrap_or(t);
    let (words, acid) = t.rsplit_once(' ')?;
    let low = acid.to_lowercase();
    if !["thioate", "selenoate", "telluroate"].iter().any(|e| low.contains(e)) {
        return None;
    }
    // (A hydrogen atom is no such group: "hydrogen propylphosphonothioate".)
    if words.split(' ').all(|w| w.ends_with("hydrogen")) && !crate::smallacids::off() {
        return None;
    }
    // A letter in front of any organyl word: the name says where its group is.
    if words.split(' ').any(|w| w.split_once('-').is_some_and(|(l, _)| l.split(',').all(|x| ["O", "S", "Se", "Te"].contains(&x)))) {
        return None;
    }
    let mut alts: Vec<Doc> = Vec::new();
    for t in crate::thiocarbonic::lettered_diesters(t).unwrap_or_else(|| ["O", "S", "Se", "Te"].iter().map(|l| format!("{l}-{t}")).collect()) {
        if let Some(d) = name_to_structure(&t).map(|d| formats::expand_labels(&d)) {
            if d.fragments().len() == 1 && !alts.iter().any(|a| same_structure(a, &d)) {
                alts.push(d);
            }
        }
    }
    if alts.len() < 2 {
        return None;
    }
    // The name read by itself, where it reads, must be one of them.
    if let Some(d) = name_to_structure(t) {
        let d = formats::expand_labels(&d);
        if !alts.iter().any(|a| same_structure(a, &d)) {
            return None;
        }
    }
    let size = 12.0;
    let gap = crate::doc::BOND_LEN * 3.5;
    let mut out = Doc::default();
    let mut x = 0.0f32;
    for (k, a) in alts.iter().enumerate() {
        let b = a.bounds_of(None)?;
        if k > 0 {
            out.captions.push(crate::doc::Caption {
                pos: egui::pos2(x + gap / 2.0 - size * 1.4, -size * 0.6),
                text: "and/or".into(),
                size,
                bold: false,
                italic: false,
                serif: false,
                formula: false,
                color: None,
                extra: None,
                seq: None,
                align: Default::default(),
                marks: Vec::new(),
                grouped: 0,
            });
            x += gap;
        }
        out.merge(a, egui::vec2(x - b.min.x, -b.center().y));
        x += b.width();
    }
    Some(out)
}

/// Make a structure from a name: the built-in list first, then a systematic (IUPAC) name,
/// then simple alkanes and SMILES. Returns None when the name can't be read.
///
/// A name that states a relative configuration or a racemate ("rel-(1R,2R)-…", "rac-…",
/// "(1R*,2R*)-…", "(1RS,2RS)-…", "(±)-…", "trans-" for two groups on a ring) gives one
/// enantiomer with the words "or enantiomer" or "and enantiomer" under it (P-93.1.2, P-93.1.3).
pub fn name_to_structure(name: &str) -> Option<Doc> {
    let even = even_letters(name);
    let name = even.as_ref();
    // (A name that could be any of several compounds is not drawn as one of them.)
    if crate::readmarks::unclear(name) {
        return None;
    }
    let d = crate::iupac::apart(|| crate::cip::without_ring_charges(|| name_to_structure_any(name)))?;
    // The hydride of tin, lead, antimony or bismuth that the name is built on brings its hydrogens.
    const HYDRIDES: [&str; 12] = ["stannan", "stannyl", "stannol", "stannox", "stannath", "plumban", "plumbyl", "plumbox", "stiban", "stibin", "stibon", "bismuthan"];
    if !d.atoms.iter().any(|a| matches!(a.el, 50 | 51 | 82 | 83)) {
        return Some(d);
    }
    let low = name.to_lowercase();
    // (A λ mark gives the bonding number itself, "dimethyl-λ²-stannane", and a group named alone is
    // a radical: "trimethylstannyl", "dimethylstannylidene".)
    let marked = low.contains('λ') || low.contains("lambda") || low.contains("uide") || ["yl", "ylidene", "ylidyne", "radical"].iter().any(|e| low.trim_end().ends_with(e));
    Some(if !marked && HYDRIDES.iter().any(|w| low.contains(w)) { formats::usual_h_stated(d) } else { d })
}

fn name_to_structure_any(name: &str) -> Option<Doc> {
    if let Some(plain) = crate::readmarks::labelled_acetophenone(name).or_else(|| crate::readmarks::labelled_phenylalanine(name)) {
        return name_to_structure(&plain);
    }
    // "trans,trans-hexa-2,4-diene": a word for each double bond, as letters.
    if let Some(letters) = crate::readfix::double_bond_words(name) {
        return name_to_structure(&letters);
    }
    // The composite locants of a phane name ("1⁴"), written as plain numbers.
    if let Some(plain) = crate::phane::plain_locants(name) {
        return name_to_structure(&plain);
    }
    // The composite locants of a ring assembly ("1⁴"), written as primed ones.
    if let Some(primed) = crate::assembly::with_primes(name) {
        return name_to_structure(&primed);
    }
    // "pyrazinecarboxylic acid", "benzenehexol": with the numbers they leave out.
    if let Some(d) = crate::places::read_numbered(name, name_to_structure) {
        return Some(d);
    }
    // Deuterium written after the name of what carries it ("quinoline-2-d"), where the name
    // is not read as it stands: as the nuclide descriptor of the rules.
    crate::readwords::hydroxy_acids(name)
        .and_then(|n| name_to_structure_stated(&n))
        .or_else(|| name_to_structure_stated(name))
        .or_else(|| crate::readwords::deuterium(name).iter().find_map(|n| name_to_structure_stated(n)))
        // "geranyl acetate", "trans-stilbene": words that carry a configuration.
        .or_else(|| crate::readwords::configured(name).and_then(|n| name_to_structure_stated(&n)))
        // "… hydrochloride salt", "… acid sodium salt".
        .or_else(|| crate::readwords::salt_words(name).and_then(|n| name_to_structure(&n)))
}

thread_local! {
    /// How many names were read in another spelling than their own.
    static RESPELLED: std::cell::Cell<u32> = const { std::cell::Cell::new(0) };
}

/// A reading made from another spelling of the name, counted where there is one.
fn respelled(d: Option<Doc>) -> Option<Doc> {
    if d.is_some() {
        RESPELLED.with(|c| c.set(c.get().wrapping_add(1)));
    }
    d
}

/// The count of names read in another spelling than their own: where it grows over a
/// reading, the name read is not written as the rules write it.
pub(crate) fn respelled_count() -> u32 {
    RESPELLED.with(|c| c.get())
}

/// The name as it stands.
fn name_to_structure_stated(name: &str) -> Option<Doc> {
    // (A name read on the way to another is read as it is written.)
    if crate::iupac::reading_relative() {
        return name_to_structure_written(name);
    }
    if let Some(d) = crate::phosphorus::letter_alone(name) {
        return Some(d);
    }
    if let Some(d) = crate::oldphosphorus::plainer(name).or_else(|| crate::oldphosphorus::primed_letters(name)).and_then(|n| name_to_structure_stated(&n)) {
        return Some(d);
    }
    // The ion of a thio acid with two groups in one word: "methyl(phenyl)phosphinothioate".
    if let Some(d) = crate::salts::two_groups_on_thio_acid(name) {
        return Some(d);
    }
    // The phosphorus atom's own letter, "(Rp)-", "(Sₚ)-".
    let lettered = crate::phosphorus::centre_letters(name);
    let name = lettered.as_deref().unwrap_or(name);
    // A peptide written with the three-letter symbols of its amino acids (P-103.3.3):
    // "Gly-Gly-Gly", "Boc-D-Ala-OMe".
    if let Some(d) = crate::peptide::read(name) {
        return Some(d);
    }
    // A carbohydrate name (P-102): "β-D-glucopyranose", "methyl α-D-mannopyranoside".
    if let Some(d) = crate::carbohydrate::read(name).or_else(|| crate::readusual::beside_sugar(name)) {
        return Some(d);
    }
    if let Some(d) = crate::readmarks::alumane(name) {
        return Some(d);
    }
    // "p-chlorophenylalanine", "nitrotyrosine": with the places they leave out.
    if let Some(d) = crate::readmarks::amino_acid(name).and_then(|n| name_to_structure_stated(&n)) {
        return Some(d);
    }
    // D, L and DL before the name of an amino acid (P-103.1.3): "L-alanine", "DL-leucine".
    if let Some(d) = crate::aminoacid::read(name, &|n, pairs| crate::iupac::read_relative(pairs, || name_to_structure_written(n))) {
        return Some(d);
    }
    // "DL-" before another name: a racemate, drawn where the compound has one centre.
    let trimmed = name.trim();
    if let Some(rest) = ["DL-", "D,L-", "(DL)-", "dl-", "d,l-", "(dl)-"].iter().find_map(|p| trimmed.strip_prefix(p)) {
        if let Some(d) = crate::iupac::read_relative(false, || name_to_structure_written(rest)).0 {
            return Some(crate::relative::with_words(d, crate::relative::Kind::Racemic, false, true));
        }
    }
    let (text, stated, typed) = crate::relative::absolute_form(name);
    let (d, pair) = crate::iupac::read_relative(!typed, || name_to_structure_written(&text));
    let d = match d {
        Some(d) => d,
        // As it is written, where the name of the one enantiomer is not read.
        None if text != trimmed => return crate::iupac::read_relative(false, || name_to_structure_written(name)).0,
        None => return None,
    };
    Some(match stated {
        Some(kind) => crate::relative::with_words(d, kind, typed, true),
        // "cis-" or "trans-" alone, drawn as one of two mirror images.
        None if pair && !typed => crate::relative::with_words(d, crate::relative::Kind::Relative, false, false),
        None => d,
    })
}

fn name_to_structure_written(name: &str) -> Option<Doc> {
    // (While a labelled name is made its candidates are read without their descriptors.)
    if !crate::iupac::p8() {
        if let Some(d) = labelled_structure(name) {
            return Some(d);
        }
    }
    if name.ends_with("xide") {
        if let Some(d) = crate::iupac::sulfine_oxide_structure(name) {
            return Some(d);
        }
    }
    // (Before the salts' own reading, which would draw the acid without its configuration.)
    if let Some(d) = retained_diacid_ester(name) {
        return Some(d);
    }
    // "(R)-{ethyl methyl [2-chloro-2-(…)ethyl]phosphonate}": a letter before the marks is that
    // of the atom the name is built on, whatever else in the compound could take it.
    let bare = name.trim();
    if bare.ends_with([')', ']', '}']) && (bare.contains(")-(") || bare.contains(")-[") || bare.contains(")-{")) {
        if let Some((plain, true)) = crate::readwords::unwrapped(name) {
            if let Some(d) = crate::iupac::with_own_only(|| name_to_structure_written(&plain)) {
                return Some(d);
            }
        }
    }
    // Where a name does not read with its descriptors in place, it is read without them; they
    // are drawn afterwards all the same.
    // (An iminium or amidium ion first by the neutral compound it comes from.)
    let ion = || crate::amidium::is_one(name).then(|| crate::amidium::read(&crate::iupac::without_descriptors(name))).flatten();
    let d = ion().or_else(|| name_to_structure_plain(name)).or_else(|| {
        let bare = crate::iupac::without_descriptors(name);
        (bare != name).then(|| name_to_structure_plain(&bare)).flatten()
    })
    .or_else(|| thial_structure(name))
    .or_else(|| crate::iupac::mixed_peroxol_structure(name))
    .or_else(|| crate::iupac::chalc_acid_structure(name))
    .or_else(|| crate::iupac::seleno_carbon_structure(name))
    .or_else(|| crate::iupac::chalc_zwitterion_structure(name))
    .or_else(|| crate::iupac::chalc_diester_structure(name))
    .or_else(|| crate::iupac::imido_chalc_structure(name))
    .or_else(|| crate::iupac::carbonimidoyl_prefix_structure(name))
    .or_else(|| crate::iupac::polycarbonic_structure(name))
    .or_else(|| crate::iupac::anhydride_structure(name))
    .or_else(|| crate::iupac::methane_suffixes_structure(name))
    .or_else(|| plain_o_ester(name))
    .or_else(|| n_amino_acid(name))
    .or_else(|| crate::aminoacid::derivative(name));
    let Some(d) = d else {
        let (plain, _) = crate::readwords::unwrapped(name)?;
        return crate::iupac::with_own_only(|| name_to_structure_written(&plain));
    };
    // The configuration the name states, drawn onto what it describes (P-91). (The drawn structure
    // is named to compare the letters, for which the plain form of an ester's name will do.)
    Some(crate::polyol::without(|| crate::iupac::apply_name_descriptors(&d, name)))
}

/// A name with nuclide descriptors (P-82): "(2-²H₁)ethan-1-ol", "1-phenyl(1,2-¹³C₂)ethan-1-one",
/// "4-[(3-¹⁴C)thiolan-2-yl]pyridine". Each descriptor is replaced by a character that the reader
/// carries to the atoms it names; a name that is read whole ("(¹²C)chloroform") takes the
/// nuclides that name no place on every atom of their element. The structure must show every
/// nuclide the name states.
/// A labelled name read the short way: by the name reader alone, with none of the other
/// spellings this module tries. For the names the namer tries by the dozen while it looks for
/// the place of a descriptor.
pub(crate) fn read_labelled_quick(name: &str) -> Option<Doc> {
    let Some(tok) = crate::iupac::nuclide_tokens(name) else { return crate::iupac::name_to_structure(name) };
    let stated = crate::iupac::nuclides_of_tokens(&tok);
    let d = crate::iupac::name_to_structure(&tok)?;
    let shows = stated.iter().all(|&(el, mass, k)| d.atoms.iter().filter(|a| a.el == el && a.isotope == mass).count() >= k)
        && d.atoms.iter().filter(|a| a.isotope != 0).all(|a| stated.iter().any(|x| x.0 == a.el && x.1 == a.isotope));
    shows.then_some(d)
}

/// "¹⁸O-ethyl propan(¹⁸O₁)oate": the group is on the labelled oxygen of the acid, where
/// "O-ethyl propan(¹⁸O₁)oate" has it on the other one (P-82.6.4).
fn labelled_ester_oxygen(name: &str) -> Option<Doc> {
    const SUP: &str = "⁰¹²³⁴⁵⁶⁷⁸⁹";
    let digits: String = name.chars().take_while(|c| SUP.contains(*c)).collect();
    if digits.is_empty() {
        return None;
    }
    let rest = &name[digits.len()..];
    let (sym, tail) = ["O", "S", "Se", "Te"].iter().find_map(|s| rest.strip_prefix(s).and_then(|t| t.strip_prefix('-')).map(|t| (*s, t)))?;
    let mass = digits.chars().filter_map(|c| SUP.chars().position(|d| d == c)).fold(0u16, |v, d| v.saturating_mul(10).saturating_add(d as u16));
    let el = crate::elements::by_symbol(sym)?;
    let mut d = labelled_structure(&format!("{sym}-{tail}"))?;
    let adj = d.adjacency();
    let xs: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].el == el && d.atoms[i].isotope == mass && adj[i].len() == 1 && d.bonds[adj[i][0].1].order == 2).collect();
    let [x] = xs[..] else { return None };
    let c = adj[x][0].0;
    let ys: Vec<usize> = adj[c].iter().filter(|y| y.0 != x && d.atoms[y.0].el == el && d.atoms[y.0].isotope == 0 && adj[y.0].len() == 2 && d.bonds[y.1].order == 1).map(|y| y.0).collect();
    let [y] = ys[..] else { return None };
    d.atoms[x].isotope = 0;
    d.atoms[y].isotope = mass;
    Some(d)
}

/// A nuclide written as "(¹⁸O)": its element and mass number, where that is all there is.
fn lone_nuclide(desc: &str) -> Option<(u8, u16)> {
    const SUP: &str = "⁰¹²³⁴⁵⁶⁷⁸⁹";
    let digits: String = desc.chars().take_while(|c| SUP.contains(*c)).collect();
    let mass = digits.chars().filter_map(|c| SUP.chars().position(|d| d == c)).fold(0u16, |v, d| v.saturating_mul(10).saturating_add(d as u16));
    let el = crate::elements::by_symbol(&desc[digits.len()..])?;
    (!digits.is_empty() && mass > 0).then_some((el, mass))
}

const HYDRO_MULT: &[(usize, &str)] = &[(14, "tetradeca"), (16, "hexadeca"), (12, "dodeca"), (4, "tetra"), (10, "deca"), (6, "hexa"), (8, "octa"), (2, "di")];

/// "6-methyl-2,3-di": what stands before the locants of a multiplied hydro prefix, and the
/// locants. The multiplying prefix must fit their number.
fn hydro_locants(before: &str) -> Option<(&str, Vec<&str>)> {
    let &(k, m) = HYDRO_MULT.iter().find(|x| before.ends_with(x.1))?;
    let b = before[..before.len() - m.len()].strip_suffix('-')?;
    let start = b.char_indices().rev().find(|(_, c)| !(c.is_ascii_alphanumeric() || *c == ',' || *c == '′')).map_or(0, |(i, c)| i + c.len_utf8());
    let locs: Vec<&str> = b[start..].split(',').collect();
    (locs.len() == k && locs.iter().all(|l| l.starts_with(|c: char| c.is_ascii_digit()))).then_some((&b[..start], locs))
}

/// The items of a nuclide descriptor, "2,2,3,3-²H₄,¹⁵N": the locants of each, its nuclide
/// symbol, and its subscript as written.
fn descriptor_items(desc: &str) -> Option<Vec<(Vec<String>, String, String)>> {
    const SUP: &str = "⁰¹²³⁴⁵⁶⁷⁸⁹";
    const SUB: &str = "₀₁₂₃₄₅₆₇₈₉";
    let mut out = Vec::new();
    let mut locs: Vec<String> = Vec::new();
    for tok in desc.split(',') {
        let (l, nuc) = match tok.rfind('-') {
            Some(i) => (Some(&tok[..i]), &tok[i + 1..]),
            None => (None, tok),
        };
        if nuc.starts_with(|c: char| SUP.contains(c)) {
            if let Some(l) = l {
                locs.push(l.to_string());
            }
            let sym = nuc.trim_end_matches(|c: char| SUB.contains(c));
            out.push((std::mem::take(&mut locs), sym.to_string(), nuc[sym.len()..].to_string()));
        } else if l.is_none() && !tok.is_empty() {
            locs.push(tok.to_string());
        } else {
            return None;
        }
    }
    (locs.is_empty() && !out.is_empty()).then_some(out)
}

fn descriptor_text(items: &[(Vec<String>, String, String)]) -> String {
    let parts: Vec<String> = items.iter().map(|(l, sym, sub)| if l.is_empty() { format!("{sym}{sub}") } else { format!("{}-{sym}{sub}", l.join(",")) }).collect();
    format!("({})", parts.join(","))
}

/// Locants in rising order: "2", "3", "4a", "10".
fn locant_order(l: &str) -> (u32, String) {
    let digits: String = l.chars().take_while(|c| c.is_ascii_digit()).collect();
    (digits.parse().unwrap_or(u32::MAX), l[digits.len()..].to_string())
}

/// Hydro prefixes that are themselves the nuclide (P-82.2.3): where a place the hydro
/// prefixes name has no hydrogen left that is not the nuclide, the hydrogen added there is
/// the nuclide, and the descriptor of the parent keeps only the parent's own:
/// "2,3-dihydro(2,2,3,3-²H₄,¹⁵N)-1H-indole" is "2,3-di[(²H)hydro](2,3-²H₂,¹⁵N)-1H-indole".
/// The labelled prefixes are cited apart from the others, and before them:
/// "6-methyl-2,3-di[(²H)hydro]-1,4-dihydro(2,3-²H₂)naphthalen-1-ol".
pub(crate) fn labelled_hydro_form(name: &str) -> Option<String> {
    let i = name.find("hydro(")?;
    if name[i + 1..].contains("hydro(") || name.contains("hydro]") {
        return None;
    }
    let (head, locs) = hydro_locants(&name[..i])?;
    let close = i + 5 + name[i + 5..].find(')')?;
    let mut items = descriptor_items(&name[i + 6..close])?;
    let hs: Vec<usize> = (0..items.len()).filter(|&k| ["²H", "³H"].contains(&items[k].1.as_str())).collect();
    let [h] = hs[..] else { return None };
    let count = |l: &str| items[h].0.iter().filter(|x| x.as_str() == l).count();
    if locs.iter().any(|l| count(l) > 2) {
        return None;
    }
    let (own, plain): (Vec<&str>, Vec<&str>) = locs.iter().partition(|l| count(l) == 2);
    if own.is_empty() || own.len() % 2 != 0 || plain.len() % 2 != 0 {
        return None;
    }
    for l in &own {
        let at = items[h].0.iter().position(|x| x == l)?;
        items[h].0.remove(at);
    }
    let nuc = items[h].1.clone();
    match items[h].0.len() {
        0 => {
            items.remove(h);
        }
        1 => items[h].2 = String::new(),
        n => items[h].2 = crate::iupac::subscript_number(n),
    }
    let mult = |k: usize| HYDRO_MULT.iter().find(|m| m.0 == k).map(|m| m.1);
    let mut out = format!("{head}{}-{}[({nuc})hydro]", own.join(","), mult(own.len())?);
    if !plain.is_empty() {
        out.push_str(&format!("-{}-{}hydro", plain.join(","), mult(plain.len())?));
    }
    if !items.is_empty() {
        out.push_str(&descriptor_text(&items));
    }
    out.push_str(&name[close + 1..]);
    Some(out)
}

/// The other way: the name with plain hydro prefixes and every nuclide in the descriptor.
fn plain_hydro_form(name: &str) -> Option<String> {
    let (j, mark, nuc) = [("[(²H)hydro]", "²H"), ("[(³H)hydro]", "³H")].iter().find_map(|(m, n)| name.find(m).map(|j| (j, *m, *n)))?;
    let (head, own) = hydro_locants(&name[..j])?;
    let mut rest = &name[j + mark.len()..];
    let mut all: Vec<String> = own.iter().map(|l| l.to_string()).collect();
    // The unlabelled hydro prefixes that follow: "-1,4-dihydro".
    if let Some(r) = rest.strip_prefix('-') {
        if let Some(k) = r.find("hydro") {
            if let Some(("", more)) = hydro_locants(&r[..k]) {
                all.extend(more.iter().map(|l| l.to_string()));
                rest = &r[k + 5..];
            }
        }
    }
    let read = rest.strip_prefix('(').and_then(|r| {
        let c = r.find(')')?;
        Some((descriptor_items(&r[..c])?, &r[c + 1..]))
    });
    let (mut items, tail) = read.unwrap_or((Vec::new(), rest));
    match items.iter().position(|it| it.1 == nuc && !it.0.is_empty()) {
        Some(h) => items[h].0.extend(own.iter().map(|l| l.to_string())),
        None => {
            // (Nuclide symbols in alphabetical order, P-82.3: hydrogen before what follows it.)
            let letters = |s: &str| s.chars().filter(|c| c.is_ascii_alphabetic()).collect::<String>();
            let at = items.iter().position(|it| letters(&it.1).as_str() > "H").unwrap_or(items.len());
            items.insert(at, (own.iter().map(|l| l.to_string()).collect(), nuc.to_string(), String::new()));
        }
    }
    let h = items.iter().position(|it| it.1 == nuc && !it.0.is_empty())?;
    items[h].0.sort_by_key(|l| locant_order(l));
    items[h].2 = if items[h].0.len() > 1 { crate::iupac::subscript_number(items[h].0.len()) } else { String::new() };
    all.sort_by_key(|l| locant_order(l));
    let mult = HYDRO_MULT.iter().find(|m| m.0 == all.len())?.1;
    Some(format!("{head}{}-{mult}hydro{}{tail}", all.join(","), descriptor_text(&items)))
}

/// The carbon of a diester of carbonic acid, its doubly bonded oxygen, and the two oxygens
/// the groups are on.
fn carbonate_atoms(d: &Doc) -> Option<(usize, usize, [usize; 2])> {
    let found: Vec<(usize, usize, [usize; 2])> = (0..d.atoms.len())
        .filter(|&c| d.atoms[c].el == 6 && d.atoms[c].charge == 0)
        .filter_map(|c| {
            let nb = d.neighbors(c);
            if nb.len() != 3 || nb.iter().any(|&o| d.atoms[o].el != 8 || d.atoms[o].charge != 0) {
                return None;
            }
            let order = |o: usize| d.find_bond(c, o).map(|k| d.bonds[k].order);
            let top: Vec<usize> = nb.iter().copied().filter(|&o| order(o) == Some(2) && d.neighbors(o).len() == 1).collect();
            let arms: Vec<usize> = nb.iter().copied().filter(|&o| order(o) == Some(1) && d.neighbors(o).len() == 2).collect();
            match (&top[..], &arms[..]) {
                ([t], [a, b]) => Some((c, *t, [*a, *b])),
                _ => None,
            }
        })
        .collect();
    let [one] = found[..] else { return None };
    Some(one)
}

/// "O-ethyl ¹⁸O-methyl (¹⁸O₂)carbonate", "¹⁸O-ethyl O-methyl (¹⁸O₁)carbonate",
/// "O,O-dimethyl (¹⁸O₁)carbonate": a diester of carbonic acid with nuclides on its oxygens,
/// each group cited with the oxygen it is on (P-82.6.4). With every oxygen labelled, or none,
/// the groups need no locants: "diethyl (¹³C)carbonate".
fn labelled_carbonate_structure(name: &str) -> Option<Doc> {
    const SUP: &str = "⁰¹²³⁴⁵⁶⁷⁸⁹";
    let words: Vec<&str> = name.split(' ').collect();
    let (last, body) = words.split_last()?;
    let desc = last.strip_prefix('(')?.strip_suffix(")carbonate")?;
    if body.is_empty() || body.len() > 2 {
        return None;
    }
    // The nuclides of the acid: its oxygens, how many, and its carbon.
    let (mut o_mass, mut o_count, mut c_mass) = (0u16, 0usize, 0u16);
    for item in desc.split(',') {
        let core = item.trim_end_matches(|c: char| "₀₁₂₃₄₅₆₇₈₉".contains(c));
        let (el, mass) = lone_nuclide(core)?;
        let count = match &item[core.len()..] {
            "" | "₁" => 1,
            "₂" => 2,
            "₃" => 3,
            _ => return None,
        };
        match el {
            8 if o_mass == 0 => (o_mass, o_count) = (mass, count),
            6 if c_mass == 0 && count == 1 => c_mass = mass,
            _ => return None,
        }
    }
    // The groups, each with the oxygen it is said to be on (labelled or not), where it is said.
    let mut groups: Vec<(String, Option<bool>)> = Vec::new();
    for w in body {
        let cut = w.find('-').filter(|&i| w[..i].split(',').all(|l| l.trim_start_matches(|c: char| SUP.contains(c)) == "O"));
        let (locs, word): (Vec<&str>, &str) = match cut {
            Some(i) => (w[..i].split(',').collect(), &w[i + 1..]),
            None => (Vec::new(), w),
        };
        let gs = crate::iupac::ester_word_groups(word)?;
        if !locs.is_empty() && locs.len() != gs.len() {
            return None;
        }
        for (k, g) in gs.into_iter().enumerate() {
            let on = match locs.get(k) {
                None => None,
                Some(&"O") => Some(false),
                Some(l) => {
                    if lone_nuclide(l)? != (8, o_mass) {
                        return None;
                    }
                    Some(true)
                }
            };
            groups.push((g, on));
        }
    }
    let [g1, g2] = &groups[..] else { return None };
    let on_arms = match (g1.1, g2.1) {
        (Some(a), Some(b)) => [a, b],
        // Unsaid: every oxygen is labelled, or none is.
        (None, None) if o_count == 3 => [true, true],
        (None, None) if o_count == 0 => [false, false],
        _ => return None,
    };
    let top = match o_count.checked_sub(on_arms.iter().filter(|x| **x).count())? {
        0 => false,
        1 => true,
        _ => return None,
    };
    let o = |on: bool| if on { format!("[{o_mass}O]") } else { "O".to_string() };
    let c = if c_mass != 0 { format!("[{c_mass}C]") } else { "C".to_string() };
    formats::parse_smiles(&format!("{}={c}({}{}){}{}", o(top), o(on_arms[0]), g1.0, o(on_arms[1]), g2.0)).ok()
}

/// The name `labelled_carbonate_structure` reads, for a diester of carbonic acid whose
/// nuclides are on the acid's own atoms. Given only if it reads back as the drawing.
pub(crate) fn labelled_carbonate_name(d: &Doc) -> Option<String> {
    if d.fragments().len() != 1 {
        return None;
    }
    let (c, top, arms) = carbonate_atoms(d)?;
    let own = [c, top, arms[0], arms[1]];
    if d.atoms.iter().enumerate().any(|(i, a)| a.isotope != 0 && !own.contains(&i)) {
        return None;
    }
    let os: Vec<u16> = [top, arms[0], arms[1]].iter().map(|&o| d.atoms[o].isotope).filter(|m| *m != 0).collect();
    if os.windows(2).any(|w| w[0] != w[1]) {
        return None;
    }
    let mut u = d.clone();
    for a in &mut u.atoms {
        a.isotope = 0;
    }
    let base = crate::iupac::structure_to_name(&u)?;
    let words: Vec<&str> = base.split(' ').collect();
    let (last, body) = words.split_last()?;
    if *last != "carbonate" || body.is_empty() || body.len() > 2 || body.contains(&"hydrogen") {
        return None;
    }
    let mut parts: Vec<(u8, u16, usize, bool)> = Vec::new();
    if let Some(&m) = os.first() {
        parts.push((8, m, os.len(), true));
    }
    if d.atoms[c].isotope != 0 {
        parts.push((6, d.atoms[c].isotope, 1, false));
    }
    let tail = format!("{}carbonate", nuclide_descriptor(&parts));
    let nuc = os.first().map(|&m| format!("{}O", crate::elements::superscript_number(m))).unwrap_or_default();
    let loc = |on: bool| if on { nuc.clone() } else { "O".to_string() };
    let on_arms = arms.iter().filter(|&&o| d.atoms[o].isotope != 0).count();
    let tries: Vec<String> = if os.is_empty() || os.len() == 3 {
        vec![format!("{} {tail}", body.join(" "))]
    } else if let [both] = body {
        // Like groups: the oxygens of both, the unlabelled one first.
        vec![format!("{},{}-{both} {tail}", loc(on_arms == 2), loc(on_arms >= 1))]
    } else {
        let flags: &[[bool; 2]] = match on_arms {
            0 => &[[false, false]],
            2 => &[[true, true]],
            _ => &[[true, false], [false, true]],
        };
        flags.iter().map(|f| format!("{}-{} {}-{} {tail}", loc(f[0]), body[0], loc(f[1]), body[1])).collect()
    };
    let target = formats::expand_labels(d);
    tries.into_iter().find(|n| labelled_carbonate_structure(n).is_some_and(|b| same_labelled(&formats::expand_labels(&b), &target)))
}

/// "acetic (¹⁸O)anhydride", "acetic propanoic (¹⁸O)anhydride": the nuclide before the word
/// that names the link is the link's own atom (P-82.2.4).
fn labelled_anhydride_link(name: &str) -> Option<Doc> {
    let (head, last) = name.rsplit_once(' ')?;
    if !last.ends_with("anhydride") {
        return None;
    }
    let (desc, word) = last.strip_prefix('(')?.split_once(')')?;
    let (el, mass) = lone_nuclide(desc)?;
    let d = formats::expand_labels(&name_to_structure(&format!("{head} {word}"))?);
    let two = |c: usize, x: usize| d.find_bond(c, x).is_some_and(|k| d.bonds[k].order >= 2);
    let acyl = |c: usize, from: usize| d.neighbors(c).iter().any(|&x| x != from && two(c, x));
    let links: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].el == el && d.atoms[i].isotope == 0 && d.neighbors(i).len() == 2 && d.neighbors(i).iter().all(|&c| acyl(c, i))).collect();
    let [b] = links[..] else { return None };
    Some(crate::iupac::doc_with_nuclides(&d, &[(b, mass)], &[]))
}

/// A multiplicative name with nuclides on the group that joins its units: "2,2′-(¹⁸O)oxydi(ethan-1-ol)",
/// "1,1′-(¹³C)methylenedibenzene", "1,1′-(²H₂)methylenedibenzene". The units are alike, so the
/// group's atoms are the ones that have no twin: each nuclide goes on the atoms of its
/// element that stand alone.
fn labelled_centre_structure(name: &str) -> Option<Doc> {
    if let Some(d) = labelled_joining_atom(name) {
        return Some(d);
    }
    let i = ["′-(", "″-(", "‴-("].iter().filter_map(|m| name.find(m).map(|k| k + m.len() - 1)).min()?;
    if !name[..i].chars().all(|c| c.is_ascii_digit() || ",′″‴-NOSP".contains(c)) {
        return None;
    }
    let tok = crate::iupac::nuclide_tokens(name)?;
    let (plain, loose) = crate::iupac::without_unlocated_tokens(&tok)?;
    // (Only the descriptor of the central group: the units' own are read with the units.)
    if loose.is_empty() || !plain.starts_with(&name[..i]) || plain.len() + name[i..].find(')')? + 1 != name.len() {
        return None;
    }
    let d = formats::expand_labels(&name_to_structure(&plain)?);
    let classes = crate::multiplic::atom_classes(&d);
    let alone = |a: usize| classes.iter().filter(|c| **c == classes[a]).count() == 1;
    let (mut heavy, mut hyd) = (Vec::new(), Vec::new());
    for (el, mass, count) in loose {
        if el == 1 {
            let at: Vec<usize> = (0..d.atoms.len()).filter(|&a| alone(a) && d.implicit_h(a) > 0).collect();
            let [a] = at[..] else { return None };
            if count > d.implicit_h(a) as usize {
                return None;
            }
            hyd.extend(std::iter::repeat_n((a, mass), count));
        } else {
            let at: Vec<usize> = (0..d.atoms.len()).filter(|&a| d.atoms[a].el == el && alone(a)).collect();
            if at.is_empty() || at.len() != count {
                return None;
            }
            heavy.extend(at.into_iter().map(|a| (a, mass)));
        }
    }
    Some(crate::iupac::doc_with_nuclides(&d, &heavy, &hyd))
}

/// The same where the atom that joins the units has groups of its own, the descriptor standing
/// before its word: "2,2′-[benzyl(¹⁵N)azanediyl]diacetic acid", "4,4′-[phenyl(¹³C)methylene]dibenzoic acid".
fn labelled_joining_atom(name: &str) -> Option<Doc> {
    let i = ["′-", "″-", "‴-"].iter().filter_map(|m| name.find(m).map(|k| k + m.len())).min()?;
    if crate::smallacids::off() || !name[..i].chars().all(|c| c.is_ascii_digit() || ",′″‴-NOSP".contains(c)) {
        return None;
    }
    let (inner, rest) = crate::multiplic::enclosed(&name[i..])?;
    let (groups, word) = crate::multiplic::groups_and_word(inner)?;
    let at = groups.rfind('(').filter(|&k| groups.ends_with(')') && k > 0)?;
    let loose = crate::iupac::nuclides_of_descriptor(&groups[at + 1..groups.len() - 1])?;
    let d = formats::expand_labels(&name_to_structure(&crate::iupac::nest_enclosures(&format!("{}({}{word}){rest}", &name[..i], &groups[..at])))?);
    let c = crate::multiplic::joining_atom(&d)?;
    let (mut heavy, mut hyd) = (Vec::new(), Vec::new());
    for (el, mass, count) in loose {
        if el == 1 && count <= d.implicit_h(c) as usize {
            hyd.extend(std::iter::repeat_n((c, mass), count));
        } else if el == d.atoms[c].el && count == 1 {
            heavy.push((c, mass));
        } else {
            return None;
        }
    }
    Some(crate::iupac::doc_with_nuclides(&d, &heavy, &hyd))
}

/// A name whose stereodescriptors are written as the reader's marks, read without drawing any
/// configuration: the atoms the descriptors speak of carry the marks (`Atom::tags`).
pub(crate) fn read_tagged(tok: &str) -> Option<Doc> {
    if !crate::iupac::p8() {
        if let Some((d, _)) = labelled_structure_plain(tok) {
            return Some(d);
        }
    }
    name_to_structure_plain(tok)
}

fn labelled_structure(name: &str) -> Option<Doc> {
    let (d, drawn) = labelled_structure_plain(name)?;
    // The configuration the name states, which may be there only by the nuclides: drawn once
    // they are in place (P-82.4).
    if drawn || crate::iupac::p8_naming() || crate::iupac::descriptor_letters(name).is_empty() {
        return Some(d);
    }
    Some(crate::iupac::apply_name_descriptors(&d, name))
}

/// The structure, and whether the configuration the name states was drawn with the nuclides
/// already in place.
fn labelled_structure_plain(name: &str) -> Option<(Doc, bool)> {
    // "acetic (²H)acid": the acid's own hydrogen, "(O-²H)acetic acid" (P-82.2.4).
    for nuc in ["²H", "³H"] {
        if let Some(head) = name.strip_suffix(&format!(" ({nuc})acid")).filter(|h| !h.contains([' ', '('])) {
            return labelled_structure_plain(&format!("(O-{nuc}){head} acid"));
        }
    }
    // "2,3-di[(²H)hydro](2,3-²H₂)-1H-indole" says what "2,3-dihydro(2,2,3,3-²H₄)-1H-indole" does.
    if let Some(p) = plain_hydro_form(name) {
        return labelled_structure_plain(&p);
    }
    if let Some(d) = labelled_ester_oxygen(name) {
        return Some((d, false));
    }
    if let Some(d) = labelled_anhydride_link(name).or_else(|| labelled_centre_structure(name)).or_else(|| labelled_carbonate_structure(name)) {
        return Some((d, false));
    }
    let tok = crate::iupac::nuclide_tokens(name)?;
    let stated = crate::iupac::nuclides_of_tokens(&tok);
    let shows = |d: &Doc| {
        stated.iter().all(|&(el, mass, k)| d.atoms.iter().filter(|a| a.el == el && a.isotope == mass).count() >= k)
            && d.atoms.iter().filter(|a| a.isotope != 0).all(|a| stated.iter().any(|x| x.0 == a.el && x.1 == a.isotope))
    };
    if let Some(d) = name_to_structure(&tok).filter(shows) {
        return Some((d, true));
    }
    let (plain, loose) = crate::iupac::without_unlocated_tokens(&tok)?;
    let d = name_to_structure(&plain)?;
    // The ions of a salt take the nuclides written before their own words.
    if name.contains(' ') && formats::expand_labels(&d).fragments().len() > 1 {
        if let Some(x) = labelled_salt_structure(name).filter(shows) {
            return Some((x, false));
        }
    }
    crate::iupac::label_whole(&d, &loose).filter(shows).map(|d| (d, false))
}

/// "diethyl fumarate", "dimethyl maleate", "disodium fumarate": the esters and salts of the two
/// butenedioic acids, whose names say the configuration (P-65.1.1.2.2).
fn retained_diacid_ester(name: &str) -> Option<Doc> {
    let low = name.to_ascii_lowercase();
    for (old, new) in [("fumarate", "(2E)-but-2-enedioate"), ("maleate", "(2Z)-but-2-enedioate")] {
        // The unsubstituted acid only: a substituent may change which letter it is.
        if let Some(head) = low.strip_suffix(old).filter(|h| h.ends_with(' ')) {
            return name_to_structure(&format!("{}{}", &name[..head.len()], new));
        }
    }
    None
}

/// "O-ethyl propanoate", "O-ethyl O-methyl carbonate": an ester group cited with the locant O
/// where the acid has no other atom it could be on. The rules write it so in names that tell
/// two oxygens apart by their nuclides (P-82.6.4); without a label it says nothing more.
fn plain_o_ester(name: &str) -> Option<Doc> {
    let low = name.to_ascii_lowercase();
    if !name.contains(' ') || ["thio", "seleno", "telluro", "imid", "hydraz", "amid", "peroxo"].iter().any(|w| low.contains(w)) {
        return None;
    }
    let words: Vec<&str> = name.split(' ').collect();
    if !words[..words.len() - 1].iter().any(|w| w.starts_with("O-")) {
        return None;
    }
    let plain: Vec<&str> = words.iter().enumerate().map(|(i, w)| if i + 1 < words.len() { w.strip_prefix("O-").unwrap_or(w) } else { w }).collect();
    let d = name_to_structure(&plain.join(" "))?;
    // Only an ester of an oxygen acid: every group cited went onto an oxygen.
    let esters = (0..d.atoms.len()).filter(|&o| d.atoms[o].el == 8 && d.neighbors(o).len() == 2).count();
    (esters + 1 >= words.len()).then_some(d)
}

/// "N-methylglycine", "N-(pyrazin-2-yl)alanine", "N,N-dimethylglycine", "N-acetyl-N-methylalanine":
/// an amino acid named by its retained name with groups on its nitrogen (P-103.1).
fn n_amino_acid(name: &str) -> Option<Doc> {
    // Longest first where one ends in another.
    const ACIDS: &[(&str, &str)] = &[
        ("phenylalanine", "2-{}-3-phenylpropanoic acid"),
        ("β-alanine", "3-{}propanoic acid"),
        ("beta-alanine", "3-{}propanoic acid"),
        ("isoleucine", "2-{}-3-methylpentanoic acid"),
        ("norleucine", "2-{}hexanoic acid"),
        ("norvaline", "2-{}pentanoic acid"),
        ("alanine", "2-{}propanoic acid"),
        ("glycine", "2-{}acetic acid"),
        ("valine", "2-{}-3-methylbutanoic acid"),
        ("leucine", "2-{}-4-methylpentanoic acid"),
        ("serine", "2-{}-3-hydroxypropanoic acid"),
        ("threonine", "2-{}-3-hydroxybutanoic acid"),
        ("cysteine", "2-{}-3-sulfanylpropanoic acid"),
        ("methionine", "2-{}-4-(methylsulfanyl)butanoic acid"),
        ("tyrosine", "2-{}-3-(4-hydroxyphenyl)propanoic acid"),
        ("aspartic acid", "2-{}butanedioic acid"),
        ("glutamic acid", "2-{}pentanedioic acid"),
    ];
    // ("N-phenylalanine" is alanine with a phenyl group, not phenylalanine with none.)
    ACIDS.iter().filter(|(a, _)| name.ends_with(a)).find_map(|(acid, form)| n_amino_acid_on(&name[..name.len() - acid.len()], form))
}

fn n_amino_acid_on(prefix: &str, form: &str) -> Option<Doc> {
    // The groups, each after its own "N-", or two alike after "N,N-".
    let mut groups: Vec<String> = Vec::new();
    if let Some(both) = prefix.strip_prefix("N,N-") {
        if !(both.starts_with("di") || both.starts_with("bis")) {
            return None;
        }
        groups.push(both.to_string());
    } else {
        let mut depth = 0i32;
        let mut start = 0;
        let rest = prefix.strip_prefix("N-")?;
        let bytes = rest.as_bytes();
        let mut i = 0;
        while i < bytes.len() {
            match bytes[i] {
                b'(' | b'[' | b'{' => depth += 1,
                b')' | b']' | b'}' => depth -= 1,
                b'-' if depth == 0 && rest[i..].starts_with("-N-") => {
                    groups.push(rest[start..i].to_string());
                    start = i + 3;
                    i += 2;
                }
                _ => {}
            }
            i += 1;
        }
        groups.push(rest[start..].to_string());
    }
    if groups.is_empty() || groups.len() > 2 || groups.iter().any(|g| g.is_empty() || g.ends_with('-')) {
        return None;
    }
    let enclosed = |g: &str| if g.starts_with(['(', '[', '{']) { g.to_string() } else { format!("({g})") };
    let amino = match &groups[..] {
        [g] if prefix.starts_with("N,N-") => format!("[{g}amino]"),
        [g] => format!("[{}amino]", enclosed(g)),
        [a, b] => format!("[{}{}amino]", enclosed(a), enclosed(b)),
        _ => return None,
    };
    name_to_structure(&form.replace("{}", &amino))
}

/// "propanethial", "hexanedithial" (P-66.6.3): the aldehyde of the same name with sulfur for the
/// oxygen of each –CH=O.
fn thial_structure(name: &str) -> Option<Doc> {
    // A thio acid's anion by itself: read as its sodium salt would be, without the sodium.
    if ["thioate", "selenoate", "telluroate"].iter().any(|e| name.ends_with(e)) && !name.contains(' ') {
        // (The salt reader asks for the anion by its own name again: once is enough.)
        thread_local! {
            static AS_SALT: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
        }
        if AS_SALT.with(|a| a.replace(true)) {
            return None;
        }
        let salt = crate::salts::name_to_structure(&format!("sodium {name}"));
        AS_SALT.with(|a| a.set(false));
        let salt = salt?;
        let keep: std::collections::BTreeSet<usize> = (0..salt.atoms.len()).filter(|&a| salt.atoms[a].el != 11).collect();
        return (keep.len() + 1 == salt.atoms.len()).then(|| salt.extract(&crate::doc::Selection { atoms: keep, ..Default::default() }));
    }
    // The older names of the two simplest ones (P-66.6.3).
    if name == "thiobenzaldehyde" {
        return name_to_structure("benzenecarbothialdehyde");
    }
    for (old, new) in [("thioacetaldehyde", "ethanethial"), ("thioformaldehyde", "methanethial"), ("selenoacetaldehyde", "ethaneselenal"), ("selenoformaldehyde", "methaneselenal")] {
        if let Some(h) = name.strip_suffix(old) {
            return name_to_structure(&format!("{h}{new}"));
        }
    }
    let (base, want) = if let Some(h) = name.strip_suffix("dithial") {
        (format!("{h}dial"), 2)
    } else {
        let h = name.strip_suffix("thial")?;
        (format!("{}al", h.strip_suffix('e').unwrap_or(h)), 1)
    };
    let mut d = name_to_structure(&base)?;
    let ends: Vec<usize> = (0..d.atoms.len())
        .filter(|&a| {
            let nb = d.neighbors(a);
            d.atoms[a].el == 8 && d.atoms[a].charge == 0 && nb.len() == 1 && d.atoms[nb[0]].el == 6 && d.find_bond(a, nb[0]).is_some_and(|k| d.bonds[k].order == 2) && d.implicit_h(nb[0]) >= 1
        })
        .collect();
    if ends.len() != want {
        return None;
    }
    for a in ends {
        d.atoms[a].el = 16;
    }
    Some(d)
}

fn name_to_structure_plain(name: &str) -> Option<Doc> {
    let _level = crate::apart::Level::down()?;
    if let Some(plain) = crate::phane::plain_locants(name) {
        return name_to_structure_plain(&plain);
    }
    if let Some(primed) = crate::assembly::with_primes(name) {
        return name_to_structure_plain(&primed);
    }
    if let Some(plain) = crate::iupac::without_unspecified(name) {
        return name_to_structure_plain(&plain);
    }
    // "5-hexenol", "6-chloro-9-methylpurine": what the name leaves unsaid, said.
    // (Never by the same name once more.)
    if let Some(said) = crate::readwords::before(name).filter(|s| s != name) {
        return respelled(name_to_structure_plain(&said));
    }
    // A labelled metal or one-atom ion, in any language: "хлорид [⁶⁴Cu]меди(II)".
    if name.contains(['[', '(']) && name.chars().any(|c| "⁰¹²³⁴⁵⁶⁷⁸⁹".contains(c)) && !name.contains("²H") && !name.contains("³H") {
        if let Some(d) = labelled_ion_structure(name) {
            return Some(d);
        }
    }
    // A name in Russian: read through its English readings.
    if let Some(readings) = local_readings(name) {
        return meant_reading(name, &readings, &name_to_structure).or_else(|| meant_reading(name, &typed_readings(name), &name_to_structure)).map(|m| m.1);
    }
    if name.contains("hydr") {
        if let Some(d) = adduct_structure(name) {
            return Some(d);
        }
    }
    if name.contains("diyl ") {
        if let Some(d) = crate::readwords::cyclic_ester(name) {
            return Some(d);
        }
    }
    if name.contains(['[', '(']) && name.chars().any(|c| "⁰¹²³⁴⁵⁶⁷⁸⁹".contains(c)) {
        if let Some(d) = labelled_ion_structure(name) {
            return Some(d);
        }
    }
    if name.contains('—') {
        if let Some(d) = mixture_structure(name) {
            return Some(d);
        }
    }
    let n = crate::readfix::pre(&name.trim().to_lowercase());
    let plain = n.replace(['\u{2010}', '\u{2011}', '\u{2013}'], "-");
    // "cyanic acid", "ethyl phenyloxamate", "oxalonitrile": small acids with retained names.
    if let Some(d) = crate::smallacids::structure(&plain).or_else(|| crate::smallacids::written_out(&plain).and_then(|n| name_to_structure_plain(&n))) {
        return Some(d);
    }
    // "tert-butyl benzenecarboperoxoate", "tetraethyl silicate".
    if let Some(d) = crate::moreesters::structure(&plain) {
        return Some(d);
    }
    // Acids with several acid atoms in a row: "methyl trihydrogen diphosphate".
    if let Some(d) = crate::polyacid::structure(&plain).or_else(|| crate::polyanhydride::structure(&plain)).or_else(|| crate::polyesters::structure(&plain)) {
        return Some(d);
    }
    // The acids of carbon with sulfur in place of oxygen: "S-ethyl phenylcarbamothioate".
    if let Some(d) = crate::thiocarbonic::structure(&plain) {
        return Some(d);
    }
    // The esters and halides of imidic acids: "ethyl N-phenylethanimidate".
    if let Some(d) = crate::imidic::structure(&plain) {
        return Some(d);
    }
    let lookup = |k: &str| all_names().chain(crate::inorganic::READ.iter()).chain(crate::aminoacid::NAMES.iter()).chain(crate::aminoacid::READ.iter()).chain(crate::aminoacid::LETTERED.iter()).find(|(name, _)| *name == k).map(|x| x.1);
    // Also without leading stereo or optical-rotation marks ("(-)-menthol", "l-tyrosine").
    let bare = plain
        .trim_start_matches("(+)-")
        .trim_start_matches("(-)-")
        .trim_start_matches("(±)-")
        .trim_start_matches("dl-")
        .trim_start_matches("l-")
        .trim_start_matches("d-");
    // "(²H₂)water": the nuclide's symbol stays a capital.
    let iso_case = plain.replace("²h", "²H").replace("³h", "³H");
    if let Some(smi) = lookup(&plain).or_else(|| lookup(bare)).or_else(|| lookup(&iso_case)) {
        return formats::parse_smiles(smi).ok();
    }
    // A formula that stands for one compound ("H2SO4", "C2H6"): the compound by its name.
    if let Some(smi) = crate::inorganic::formula_smiles(name) {
        return formats::parse_smiles(smi).ok();
    }
    if let Some(f) = crate::inorganic::formula_name(name).filter(|f| !f.contains(" or ")) {
        if let Some(smi) = lookup(&f) {
            return formats::parse_smiles(smi).ok();
        }
        if let Some(d) = crate::salts::name_to_structure(&f) {
            return Some(d);
        }
        if let Some(d) = crate::iupac::name_to_structure(&f) {
            return Some(d);
        }
    }
    // Salts, oxides and halides: "sodium nitrate", "vanadium(V) oxide", "sodium benzoate".
    // The usual spelling of a name with a shortened prefix ("dinitrogen pentoxide") first.
    let full = plain.replace("pentoxide", "pentaoxide").replace("tetroxide", "tetraoxide").replace("heptoxide", "heptaoxide").replace("hexoxide", "hexaoxide");
    if let Some(smi) = lookup(&full) {
        return formats::parse_smiles(smi).ok();
    }
    if let Some(d) = crate::salts::name_to_structure(&plain) {
        return Some(d);
    }
    if let Some(d) = crate::iupac::name_to_structure(&plain) {
        return Some(d);
    }
    // n-alkanes and cycloalkanes.
    let (cyclo, base) = match n.strip_prefix("cyclo") {
        Some(rest) => (true, rest),
        None => (false, n.strip_prefix("n-").unwrap_or(&n)),
    };
    if let Some(stem) = base.strip_suffix("ane") {
        if let Some(k) = ALK.iter().position(|a| *a == stem && !a.is_empty()) {
            if cyclo && k < 3 {
                return None;
            }
            let mut smi = String::from("C");
            if cyclo {
                smi = "C1".into();
                for _ in 1..k - 1 {
                    smi.push('C');
                }
                smi.push_str("C1");
            } else {
                for _ in 1..k {
                    smi.push('C');
                }
            }
            return formats::parse_smiles(&smi).ok();
        }
    }
    // An inorganic anion named alone: "hexafluorophosphate".
    if let Some(smi) = crate::salts::lone_anion_smiles(&plain) {
        return formats::parse_smiles(smi).ok();
    }
    // Salts of several kinds of ions, each one named: "bis(1H-imidazol-3-ium) 2-methylprop-2-enoate
    // trifluoromethanesulfonate".
    if let Some(d) = ion_list_structure(&plain) {
        return Some(d);
    }
    // Published spellings the reader doesn't know ("p-tolyl", "4-fluorobenzyl", "benzo[d]thiazol").
    if let Some(r) = crate::readfix::rewrite(&plain) {
        if let Some(d) = respelled(crate::salts::name_to_structure(&r).or_else(|| crate::iupac::name_to_structure(&r))) {
            return Some(d);
        }
    }
    // "n-butyl", "iso-propyl", "tert.-butyl": the alkyl groups as the reader knows them.
    if let Some(d) = respelled(crate::readwords::spelled(name).and_then(|n| name_to_structure_plain(&n))) {
        return Some(d);
    }
    // The name of a class after the names of its groups: "ethyl phenyl ether", "allyl alcohol",
    // "acetophenone oxime"; an amine after the groups on its nitrogen atom: "dibenzylamine".
    if let Some(d) = respelled(crate::readwords::class_structure(&plain).or_else(|| crate::readwords::amine_structure(&plain)).or_else(|| crate::phosphorus::structure(&plain.replace('\'', "′"))).or_else(|| crate::phosphorus::kin(&plain)).or_else(|| crate::nucleic::structure(&plain.replace('\'', "′")))) {
        return Some(d);
    }
    // An anion that the readers of its salts know: "ethylboronate", "N-ethylphosphoramidate".
    if let Some(d) = crate::salts::lone_ion(&plain) {
        return Some(d);
    }
    // Plain SMILES typed into the name box.
    smiles_like(name.trim()).then(|| formats::parse_smiles(name.trim()).ok()).flatten()
}

/// Whether the text can be SMILES at all: one word, and in its square brackets one atom each
/// ("[benzyl] chloride" is a name).
fn smiles_like(t: &str) -> bool {
    if t.contains(char::is_whitespace) {
        return false;
    }
    let mut rest = t;
    while let Some(k) = rest.find('[') {
        let Some(e) = rest[k..].find(']') else { return false };
        let atom = rest[k + 1..k + e].trim_start_matches(|c: char| c.is_ascii_digit());
        let mut cs = atom.chars();
        if !cs.next().is_some_and(|c| c.is_ascii_alphabetic() || c == '*') {
            return false;
        }
        let tail = cs.as_str();
        let tail = tail.strip_prefix(|c: char| c.is_ascii_lowercase()).unwrap_or(tail);
        if !tail.chars().all(|c| matches!(c, '@' | 'H' | '+' | '-' | ':') || c.is_ascii_digit()) {
            return false;
        }
        rest = &rest[k + e + 1..];
    }
    true
}

/// The E/Z descriptors of a name, in order: "(2E,4Z)-…" → ["2E", "4Z"].
fn ez_of(name: &str) -> Vec<String> {
    let mut out = Vec::new();
    for part in name.split('(').skip(1) {
        let Some((inner, _)) = part.split_once(")-") else { continue };
        let items: Vec<&str> = inner.split(',').collect();
        let stereo = |t: &str| {
            crate::cip::split_item(t).is_some_and(|(l, _)| l.is_empty() || l.starts_with(|c: char| c.is_ascii_digit()) && l.chars().all(|c| !c.is_ascii_uppercase()))
        };
        if items.iter().all(|t| stereo(t)) {
            out.extend(items.iter().filter(|t| t.ends_with('E') || t.ends_with('Z')).map(|t| t.to_string()));
        }
    }
    out.sort();
    out
}

/// A well-known compound with fixed double-bond geometry ("maleic acid", "oleic acid") only
/// names a drawing with the same E/Z; one without (no E/Z in its name) names any.
fn same_geometry(name: &str, drawn: impl FnOnce() -> Option<String>) -> bool {
    static EZ: std::sync::OnceLock<std::collections::HashMap<&'static str, Vec<String>>> = std::sync::OnceLock::new();
    let table = EZ.get_or_init(|| {
        known()
            .iter()
            .filter_map(|(n, c)| {
                let sys = crate::iupac::structure_to_name(c)?;
                let ez = ez_of(&sys);
                (!ez.is_empty()).then_some((*n, ez))
            })
            .collect()
    });
    match table.get(name) {
        None => true,
        Some(want) => drawn().is_none_or(|n| ez_of(&n) == *want),
    }
}

/// Graph match: same atoms, charges and bond orders (aromatic bonds compared as aromatic).
/// A cyclopentadienide ring (five carbons, one C⁻, two C=C) is one aromatic anion wherever its
/// charge is drawn: its atoms get one mark for the charge and its bonds count as aromatic.
fn cp_rings(d: &Doc) -> (Doc, HashSet<usize>) {
    let mut d = d.clone();
    let mut bonds = HashSet::new();
    for r in chem::sssr(&d) {
        if r.len() != 5 || !r.iter().all(|&i| d.atoms[i].el == 6) {
            continue;
        }
        let charges: Vec<i8> = r.iter().map(|&i| d.atoms[i].charge).collect();
        if charges.iter().filter(|&&q| q == -1).count() != 1 || charges.iter().any(|&q| q != 0 && q != -1) {
            continue;
        }
        let ring_bonds: Vec<usize> = (0..d.bonds.len()).filter(|&bi| r.contains(&d.bonds[bi].a) && r.contains(&d.bonds[bi].b)).collect();
        if ring_bonds.iter().filter(|&&bi| d.bonds[bi].order == 2).count() != 2 {
            continue;
        }
        for &i in &r {
            d.atoms[i].charge = -100;
        }
        bonds.extend(ring_bonds);
    }
    (d, bonds)
}

/// The configuration that a wedged or hashed bond to a hydrogen atom shows in `d`, shown in
/// `out`, the drawing without that atom, by a bond to another neighbour.
fn keep_handedness(d: &Doc, out: &mut Doc, wedged: &[(usize, usize, usize)], new_place: &HashMap<usize, usize>) {
    let before = crate::cip::arrangement(d);
    let drawn = |x: &Doc, c: usize| x.bonds.iter().any(|b| b.a == c && matches!(b.stereo, Stereo::Wedge | Stereo::Hash));
    for &(old, c, h) in wedged {
        if drawn(out, c) {
            continue;
        }
        let ring = crate::chem::ring_bonds(out, &crate::chem::sssr(out));
        let mut free: Vec<usize> = (0..out.bonds.len()).filter(|&i| (out.bonds[i].a == c || out.bonds[i].b == c) && out.bonds[i].order == 1 && matches!(out.bonds[i].stereo, Stereo::None)).collect();
        free.sort_by_key(|&i| {
            let x = out.bonds[i].other(c);
            (ring.contains(&i), drawn(out, x), out.neighbors(x).len(), x)
        });
        let set = |out: &mut Doc, i: usize, mark: Stereo| {
            let b = &mut out.bonds[i];
            if b.a != c {
                std::mem::swap(&mut b.a, &mut b.b);
            }
            b.stereo = mark;
        };
        match before.get(&old) {
            Some((ligands, clockwise)) => {
                let now = ligands.map(|x| if x == h { crate::digraph::HYDROGEN } else { new_place.get(&x).copied().unwrap_or(x) });
                'found: for i in free {
                    let was = out.bonds[i].clone();
                    for mark in [Stereo::Wedge, Stereo::Hash] {
                        set(out, i, mark);
                        if crate::cip::arrangement(out).get(&c).is_some_and(|x| crate::cip::same_arrangement(x, &(now, *clockwise))) {
                            break 'found;
                        }
                    }
                    out.bonds[i] = was;
                }
            }
            // The end of an allene: its other group is on the other side.
            None if free.len() == 1 && out.neighbors(c).len() == 2 => {
                let away = d.find_bond(old, h).is_some_and(|i| matches!(d.bonds[i].stereo, Stereo::Hash));
                set(out, free[0], if away { Stereo::Wedge } else { Stereo::Hash });
            }
            None => {}
        }
    }
}

/// The structure without hydrogen atoms drawn out (deuterium stays).
fn without_drawn_h(d: &Doc) -> Option<Doc> {
    let plain_h = |i: usize| d.atoms[i].el == 1 && d.atoms[i].isotope == 0 && d.atoms[i].charge == 0 && d.neighbors(i).len() == 1 && d.atoms[d.neighbors(i)[0]].el != 1;
    if d.atoms.len() < 2 || !(0..d.atoms.len()).any(plain_h) {
        return None;
    }
    let keep: std::collections::BTreeSet<usize> = (0..d.atoms.len()).filter(|&i| !plain_h(i)).collect();
    // (A metal holds no hydrogens that are not stated.)
    let on_metal: Vec<(usize, u8)> = keep
        .iter()
        .enumerate()
        .filter(|&(_, &i)| crate::doc::is_metal_el(d.atoms[i].el) && d.atoms[i].label.is_none())
        .map(|(k, &i)| (k, d.neighbors(i).iter().filter(|&&h| plain_h(h)).count() as u8 + d.atoms[i].hydrogens.unwrap_or(0)))
        .filter(|x| x.1 > 0)
        .collect();
    // (All the hydrogen atoms of each other atom: two that are drawn on the arsenic atom of
    // trimethyl-λ⁵-arsane are more than its usual three bonds leave room for.)
    let others: Vec<(usize, i32)> = keep
        .iter()
        .enumerate()
        .filter(|&(_, &i)| !crate::doc::is_metal_el(d.atoms[i].el) && d.atoms[i].label.is_none())
        .map(|(k, &i)| (k, d.neighbors(i).iter().filter(|&&h| plain_h(h)).count() as i32, d.implicit_h(i)))
        .filter(|x| x.1 > 0)
        .map(|x| (x.0, x.1 + x.2))
        .collect();
    // A wedged or hashed bond to a hydrogen atom that is drawn: the atom it is on, before and
    // after, with the hydrogen atom.
    let wedged: Vec<(usize, usize, usize)> = d
        .bonds
        .iter()
        .filter(|b| matches!(b.stereo, Stereo::Wedge | Stereo::Hash) && plain_h(b.b) && !plain_h(b.a))
        .filter_map(|b| Some((b.a, keep.iter().position(|&i| i == b.a)?, b.b)))
        .collect();
    // (A wavy bond to one beside a double bond leaves open which of E and Z it is.)
    let waved: Vec<usize> = d
        .bonds
        .iter()
        .filter(|b| matches!(b.stereo, Stereo::Wavy) && plain_h(b.a) != plain_h(b.b))
        .map(|b| if plain_h(b.a) { b.b } else { b.a })
        .filter_map(|c| keep.iter().position(|&i| i == c))
        .collect();
    let new_place: HashMap<usize, usize> = if wedged.is_empty() { HashMap::new() } else { keep.iter().enumerate().map(|(k, &i)| (i, k)).collect() };
    let mut out = d.extract(&crate::doc::Selection { atoms: keep, ..Default::default() });
    if !wedged.is_empty() {
        keep_handedness(d, &mut out, &wedged, &new_place);
    }
    for c in waved {
        let at = |b: &crate::doc::Bond| b.a == c || b.b == c;
        if out.bonds.iter().any(|b| at(b) && b.order == 2) && !out.bonds.iter().any(|b| at(b) && matches!(b.stereo, Stereo::Wavy)) {
            if let Some(b) = out.bonds.iter_mut().find(|b| at(b) && b.order == 1) {
                b.stereo = Stereo::Wavy;
            }
        }
    }
    for (k, h) in on_metal {
        out.atoms[k].hydrogens = Some(h);
    }
    for (k, h) in others {
        if out.implicit_h(k) != h {
            out.atoms[k].hydrogens = u8::try_from(h).ok();
        }
    }
    Some(out)
}

/// Whether a carbon, boron, oxygen or fluorine atom has more bonds than it can have: no name says
/// such a drawing. (Beside a metal the bonds of a ligand are counted another way.)
fn overbonded(d: &Doc) -> bool {
    let bonds = |i: usize| d.bond_order_sum(i) + d.atoms[i].radical as i32;
    !crate::complex::has_metal(d)
        && (0..d.atoms.len()).any(|i| {
            let a = &d.atoms[i];
            let most = match (a.el, a.charge) {
                (5, 0) => 3,
                (6, 0) => 4,
                // (With its hydrogens: CH₅⁺ is no methylium ion.)
                (6, 1) if a.hydrogens.is_some_and(|h| bonds(i) + h as i32 > 3) => return !(d.atoms.len() == 1 && matches!(a.hydrogens, Some(4 | 5))),
                (6, 1 | -1) => 3,
                (8, 0) => 2,
                (8, 1) => 3,
                (8, -1) => 1,
                (9, 0) => 1,
                _ => return false,
            };
            a.label.is_none() && bonds(i) > most
        })
}

/// A nitro group, an azide, a diazo compound or an N-oxide drawn with five bonds on the nitrogen
/// atom, redrawn with its charges: "N(=O)=O" as "[N+](=O)[O-]", "N=N#N" as "N=[N+]=[N-]".
fn five_bonded_nitrogen(d: &Doc) -> Option<Doc> {
    let mut out = d.clone();
    let mut any = false;
    for i in 0..d.atoms.len() {
        let a = &d.atoms[i];
        if a.el != 7 || a.charge != 0 || a.radical != 0 || a.label.is_some() {
            continue;
        }
        let bonds: Vec<usize> = (0..d.bonds.len()).filter(|&k| d.bonds[k].a == i || d.bonds[k].b == i).collect();
        if bonds.iter().map(|&k| d.bonds[k].order as i32).sum::<i32>() != 5 {
            continue;
        }
        // The end that takes the electrons: an oxygen atom, or the last nitrogen atom of a row.
        let end = |el: u8, order: u8| {
            bonds.iter().copied().find(|&k| {
                let y = d.bonds[k].other(i);
                let e = &d.atoms[y];
                d.bonds[k].order == order && e.el == el && e.charge == 0 && e.radical == 0 && e.label.is_none() && d.neighbors(y).len() == 1
            })
        };
        let Some(k) = end(8, 2).or_else(|| end(7, 3)) else { continue };
        let y = d.bonds[k].other(i);
        out.bonds[k].order -= 1;
        out.atoms[y].charge = -1;
        out.atoms[i].charge = 1;
        any = true;
    }
    any.then_some(out)
}

/// A drawing whose charges stand where they usually do not: a phosphane oxide as P⁺–O⁻, a
/// sulfone as S²⁺ with two O⁻ and perchlorate as Cl³⁺ with four, all of which are drawn with
/// double bonds; an isocyanide without its charges, "CN#C"; a diazo compound as C⁻–N⁺≡N.
/// (A sulfoxide drawn as S⁺–O⁻ is taken care of where it is named.)
pub(crate) fn usual_charges(d: &Doc) -> Option<Doc> {
    let plain = |i: usize| d.atoms[i].label.is_none() && d.atoms[i].radical == 0;
    // (The ion of a dialkyl phosphite drawn with its charge on phosphorus, (RO)₂P⁻=O, is the one
    // with the charge on oxygen.)
    let on_centre = |i: usize| -> Option<usize> {
        if !matches!(d.atoms[i].el, 15 | 33 | 51) || d.atoms[i].charge != -1 || !plain(i) || crate::smallacids::off() {
            return None;
        }
        let on: Vec<usize> = (0..d.bonds.len()).filter(|&k| d.bonds[k].a == i || d.bonds[k].b == i).collect();
        let double: Vec<usize> = on.iter().copied().filter(|&k| d.bonds[k].order == 2).collect();
        let [k] = double[..] else { return None };
        let o = d.bonds[k].other(i);
        (on.len() == 3 && on.iter().all(|&b| d.bonds[b].order <= 2) && d.atoms[o].el == 8 && d.atoms[o].charge == 0 && d.neighbors(o).len() == 1 && plain(o)).then_some(k)
    };
    let moved: Vec<(usize, usize)> = (0..d.atoms.len()).filter_map(|i| on_centre(i).map(|k| (i, k))).collect();
    if moved.is_empty() && !d.atoms.iter().any(|a| a.charge > 0) && !d.bonds.iter().any(|b| b.order == 3) {
        return None;
    }
    let mut out = d.clone();
    let mut any = !moved.is_empty();
    for (i, k) in moved {
        out.bonds[k].order = 1;
        out.atoms[out.bonds[k].other(i)].charge = -1;
        out.atoms[i].charge = 0;
        out.atoms[i].hydrogens = None;
    }
    for i in (0..d.atoms.len()).filter(|&i| plain(i)) {
        let on: Vec<usize> = (0..d.bonds.len()).filter(|&k| d.bonds[k].a == i || d.bonds[k].b == i).collect();
        let sum: i32 = on.iter().map(|&k| d.bonds[k].order as i32).sum();
        let q = d.atoms[i].charge as i32;
        let most = match d.atoms[i].el {
            15 | 33 | 51 => 5,
            16 | 34 | 52 => 6,
            17 | 35 | 53 => 7,
            7 => 0,
            _ => continue,
        };
        if most > 0 {
            // (And the carbon atom of a sulfoxonium ylide, S⁺(=O)–C⁻, which is S(=O)=C.)
            let oxo = matches!(d.atoms[i].el, 16 | 34 | 52) && sum == 5 && on.iter().any(|&k| d.bonds[k].order == 2 && d.atoms[d.bonds[k].other(i)].el == 8);
            let ends: Vec<usize> = on
                .iter()
                .copied()
                .filter(|&k| {
                    let y = d.bonds[k].other(i);
                    let few = d.neighbors(y).len();
                    d.bonds[k].order == 1 && d.atoms[y].charge == -1 && plain(y) && (oxo && d.atoms[y].el == 6 || matches!(d.atoms[y].el, 8 | 16 | 34 | 52) && few == 1 || d.atoms[y].el == 7 && few <= 2)
                })
                .collect();
            let sulfoxide = d.atoms[i].el == 16 && q == 1 && sum == 3 && ends.iter().any(|&k| d.atoms[d.bonds[k].other(i)].el == 8);
            if q <= 0 || (ends.len() as i32) < q || sum + q > most || sulfoxide {
                continue;
            }
            // (An oxygen atom before the others: P(=O)–S⁻ and P(=S)–O⁻ are one ion. A nitrogen
            // atom last, which keeps its charge in the ion of a sulfonamide.)
            let mut ends = ends;
            ends.sort_by_key(|&k| match d.atoms[d.bonds[k].other(i)].el {
                7 => u8::MAX,
                el => el,
            });
            for &k in ends.iter().take(q as usize) {
                out.bonds[k].order = 2;
                out.atoms[d.bonds[k].other(i)].charge = 0;
            }
            out.atoms[i].charge = 0;
            any = true;
            continue;
        }
        let Some(&t) = on.iter().find(|&&k| d.bonds[k].order == 3) else { continue };
        let end = d.bonds[t].other(i);
        if on.len() != 2 || sum != 4 || d.neighbors(end).len() != 1 || !plain(end) || d.atoms[end].charge != 0 {
            continue;
        }
        if q == 0 && d.atoms[end].el == 6 && d.atoms[end].hydrogens.is_none() {
            out.atoms[i].charge = 1;
            out.atoms[end].charge = -1;
            any = true;
        }
        let Some(&s) = on.iter().find(|&&k| k != t) else { continue };
        let c = d.bonds[s].other(i);
        if q == 1 && d.atoms[end].el == 7 && d.atoms[c].el == 6 && d.atoms[c].charge == -1 && plain(c) {
            out.bonds[s].order = 2;
            out.bonds[t].order = 2;
            out.atoms[c].charge = 0;
            out.atoms[c].hydrogens = None;
            out.atoms[end].charge = -1;
            any = true;
        }
    }
    any.then_some(out)
}

/// Other charge-separated (resonance) forms of a structure, the anion moved along
/// A⁻–B=C → A=B–C⁻: a sydnone drawn "N⁻–N⁺=C–C=O" is also "N=N⁺–C=C–O⁻", the form its
/// name ("…-1,2,3-oxadiazol-3-ium-5-olate") describes. At most `max` forms, the drawn one left out.
pub(crate) fn anion_shifts(d: &Doc, max: usize) -> Vec<Doc> {
    let can_hold = |el: u8| matches!(el, 6 | 7 | 8 | 16);
    if !d.atoms.iter().any(|a| a.charge < 0 && can_hold(a.el)) || d.atoms.iter().any(|a| a.label.is_some()) {
        return Vec::new();
    }
    let key = |d: &Doc| (d.atoms.iter().map(|a| a.charge).collect::<Vec<_>>(), d.bonds.iter().map(|b| b.order).collect::<Vec<_>>());
    let mut seen = HashSet::new();
    seen.insert(key(d));
    let mut queue = std::collections::VecDeque::from([d.clone()]);
    let mut out = Vec::new();
    while let Some(cur) = queue.pop_front() {
        let adj = cur.adjacency();
        for a in 0..cur.atoms.len() {
            if cur.atoms[a].charge != -1 || !can_hold(cur.atoms[a].el) {
                continue;
            }
            for &(b, ab) in &adj[a] {
                if cur.bonds[ab].order != 1 {
                    continue;
                }
                for &(c, bc) in &adj[b] {
                    if c == a || cur.bonds[bc].order != 2 || cur.atoms[c].charge != 0 || !can_hold(cur.atoms[c].el) {
                        continue;
                    }
                    let mut nd = cur.clone();
                    nd.atoms[a].charge = 0;
                    nd.atoms[c].charge = -1;
                    nd.bonds[ab].order = 2;
                    nd.bonds[bc].order = 1;
                    if seen.insert(key(&nd)) {
                        out.push(nd.clone());
                        if out.len() >= max {
                            return out;
                        }
                        queue.push_back(nd);
                    }
                }
            }
        }
    }
    out
}

/// The same compound: the same graph, or one of its charge-separated forms (`anion_shifts`).
/// A porphyrin-like macrocycle (a ring of 12 atoms or more around fused rings): its double
/// bonds and N–H can be drawn in many ways that are one compound.
fn macrocycle(d: &Doc) -> bool {
    let rings = chem::sssr(d);
    rings.iter().any(|r| r.len() >= 12) && rings.iter().filter(|r| r.len() == 5).count() >= 4
}

/// The drawing with every bond of its conjugated rings set alike (order 4 in the comparison):
/// ring bonds between atoms that have a double bond or are a ring N, O or S with single bonds.
fn flattened(d: &Doc) -> Doc {
    let mut f = d.clone();
    let rings = chem::sssr(d);
    let in_ring = |a: usize, b: usize| rings.iter().any(|r| r.contains(&a) && r.contains(&b) && {
        let n = r.len();
        (0..n).any(|k| (r[k] == a && r[(k + 1) % n] == b) || (r[k] == b && r[(k + 1) % n] == a))
    });
    let sp2 = |i: usize| {
        let dbl = d.bonds.iter().any(|b| (b.a == i || b.b == i) && b.order == 2);
        dbl || (matches!(d.atoms[i].el, 7 | 8 | 16) && d.bonds.iter().filter(|b| b.a == i || b.b == i).all(|b| b.order == 1))
    };
    for b in f.bonds.iter_mut() {
        if b.order <= 2 && sp2(b.a) && sp2(b.b) && in_ring(b.a, b.b) {
            b.order = 1;
        }
    }
    f
}

pub(crate) fn same_structure(a: &Doc, b: &Doc) -> bool {
    if same_structure_inner(a, b) {
        return true;
    }
    // An N⁺=C–S⁻ drawing and its neutral form N–C=S are one compound.
    let na = crate::iupac::neutral_thioamide(a);
    let nb = crate::iupac::neutral_thioamide(b);
    if na.is_some() || nb.is_some() {
        let (a2, b2) = (na.as_ref().unwrap_or(a), nb.as_ref().unwrap_or(b));
        if same_structure_inner(a2, b2) {
            return true;
        }
    }
    // The hydrogen atoms of a "hydrogen diphosphate" have no place of their own.
    let (ha, hb) = (crate::polyacid::settled(a), crate::polyacid::settled(b));
    if (ha.is_some() || hb.is_some()) && same_structure_inner(ha.as_ref().unwrap_or(a), hb.as_ref().unwrap_or(b)) {
        return true;
    }
    // Nor do P⁺–O⁻ and P=O differ, or the two ways to draw an isocyanide.
    let (ua, ub) = (usual_charges(a), usual_charges(b));
    if ua.is_some() || ub.is_some() {
        return same_structure(ua.as_ref().unwrap_or(a), ub.as_ref().unwrap_or(b));
    }
    // Nor P⁺–C⁻ and P=C, or S⁺–C⁻ and S=C.
    let (ya, yb) = (crate::ylides::all_apart(a), crate::ylides::all_apart(b));
    if ya.is_some() || yb.is_some() {
        return same_structure(ya.as_ref().unwrap_or(a), yb.as_ref().unwrap_or(b));
    }
    // S⁺–O⁻ and S=O are one compound.
    let sa = crate::iupac::neutral_sulfoxide(a);
    let sb = crate::iupac::neutral_sulfoxide(b);
    if sa.is_some() || sb.is_some() {
        let (a2, b2) = (sa.as_ref().unwrap_or(a), sb.as_ref().unwrap_or(b));
        if same_structure_inner(a2, b2) {
            return true;
        }
    }
    // Porphyrins: tautomers and Kekulé forms of the macrocycle are one compound.
    if macrocycle(a) && macrocycle(b) {
        let (fa, fb) = (flattened(a), flattened(b));
        return a.atoms.len() == b.atoms.len() && same_structure_drawn(&fa, &fb);
    }
    false
}

/// `same_structure`, and the nuclides on the same atoms: an isotope label is part of what a
/// name says (P-82), so "(1-¹³C)" and "(2-¹³C)" are not one compound.
pub(crate) fn same_labelled(a: &Doc, b: &Doc) -> bool {
    same_structure(a, b) && label_invariants(a) == label_invariants(b)
}

/// For each atom, what it is and what stands around it sphere by sphere, the nuclides counted
/// in; sorted, so two drawings of one labelled compound give the same list.
pub(crate) fn label_invariants(d: &Doc) -> Vec<u64> {
    use std::hash::{Hash, Hasher};
    let d = without_drawn_h(d).unwrap_or_else(|| d.clone());
    let n = d.atoms.len();
    let adj = d.adjacency();
    let hash = |x: &dyn Fn(&mut std::collections::hash_map::DefaultHasher)| {
        let mut h = std::collections::hash_map::DefaultHasher::new();
        x(&mut h);
        h.finish()
    };
    let mut inv: Vec<u64> = (0..n).map(|i| hash(&|h| (d.atoms[i].el, d.atoms[i].isotope, d.atoms[i].charge, adj[i].len()).hash(h))).collect();
    for _ in 0..n.min(16) {
        inv = (0..n)
            .map(|i| {
                let mut around: Vec<u64> = adj[i].iter().map(|x| inv[x.0]).collect();
                around.sort();
                hash(&|h| (inv[i], &around).hash(h))
            })
            .collect();
    }
    inv.sort();
    inv
}

fn same_structure_inner(a: &Doc, b: &Doc) -> bool {
    if same_structure_drawn(a, b) {
        return true;
    }
    if a.atoms.len() != b.atoms.len() || a.bonds.len() != b.bonds.len() || a.atoms.iter().map(|x| x.charge as i32).sum::<i32>() != b.atoms.iter().map(|x| x.charge as i32).sum::<i32>() {
        return false;
    }
    anion_shifts(a, 40).iter().any(|f| same_structure_drawn(f, b))
}

/// Every ring of up to eight atoms with no chord of its own, each as its atoms in ring order.
fn chordless_cycles(d: &Doc) -> Vec<Vec<usize>> {
    let n = d.atoms.len();
    let mut adj = vec![Vec::new(); n];
    for b in &d.bonds {
        if b.a < n && b.b < n {
            adj[b.a].push(b.b);
            adj[b.b].push(b.a);
        }
    }
    let mut out: Vec<Vec<usize>> = Vec::new();
    let mut seen: Vec<Vec<usize>> = Vec::new();
    for start in 0..n {
        let mut stack = vec![vec![start]];
        while let Some(path) = stack.pop() {
            let last = *path.last().unwrap();
            for &nb in &adj[last] {
                if nb == start && path.len() >= 3 {
                    let mut set = path.clone();
                    set.sort_unstable();
                    if set.iter().any(|&a| adj[a].iter().filter(|&&b| set.contains(&b)).count() > 2) || seen.contains(&set) {
                        continue;
                    }
                    seen.push(set);
                    out.push(path.clone());
                } else if nb > start && !path.contains(&nb) && path.len() < 8 {
                    let mut p = path.clone();
                    p.push(nb);
                    stack.push(p);
                }
            }
        }
    }
    out
}

/// Bonds of rings whose every atom has its one double bond inside the ring system: the two
/// Kekulé forms of azulene are one compound, though neither ring is aromatic on its own.
fn conjugated_ring_bonds(d: &Doc) -> Vec<usize> {
    let mut rings = chem::sssr(d);
    // The smallest set of rings is not enough for a bridged system: it holds the small rings the
    // bridge makes and leaves out the benzene rings, so the Kekulé forms of
    // "1,4-epoxy-5,8-methanonaphthalene" would count as two compounds.
    for r in chordless_cycles(d) {
        if !rings.iter().any(|x| {
            let (mut p, mut q) = (x.clone(), r.clone());
            p.sort_unstable();
            q.sort_unstable();
            p == q
        }) {
            rings.push(r);
        }
    }
    let in_ring = |a: usize, b: usize| rings.iter().any(|r| r.contains(&a) && r.contains(&b) && {
        let n = r.len();
        (0..n).any(|k| (r[k] == a && r[(k + 1) % n] == b) || (r[k] == b && r[(k + 1) % n] == a))
    });
    let ok = |i: usize| {
        let bs: Vec<usize> = (0..d.bonds.len()).filter(|&bi| d.bonds[bi].a == i || d.bonds[bi].b == i).collect();
        let dbl: Vec<usize> = bs.iter().copied().filter(|&bi| d.bonds[bi].order == 2).collect();
        // An atom with no double bond is still part of the conjugation when it could not have
        // one at all: the bridgehead nitrogen of a quinolizine, the oxygen of a pyran.
        let cannot = dbl.is_empty() && !crate::spirofused::needs_double(d.atoms[i].el, bs.len());
        d.atoms[i].charge == 0
            && bs.iter().all(|&bi| d.bonds[bi].order <= 2)
            && (cannot || (dbl.len() == 1 && in_ring(d.bonds[dbl[0]].a, d.bonds[dbl[0]].b)))
    };
    let good: Vec<&Vec<usize>> = rings.iter().filter(|r| r.iter().all(|&i| ok(i))).collect();
    (0..d.bonds.len())
        .filter(|&bi| {
            let (a, b) = (d.bonds[bi].a, d.bonds[bi].b);
            good.iter().any(|r| {
                let n = r.len();
                (0..n).any(|k| (r[k] == a && r[(k + 1) % n] == b) || (r[k] == b && r[(k + 1) % n] == a))
            })
        })
        .collect()
}

fn same_structure_drawn(a: &Doc, b: &Doc) -> bool {
    if let Some(a2) = without_drawn_h(a) {
        return same_structure_drawn(&a2, b);
    }
    if let Some(b2) = without_drawn_h(b) {
        return same_structure_drawn(a, &b2);
    }
    // (Tin drawn without its hydrogens and with them is one compound.)
    if let Some(a2) = crate::formats::usual_h_unsaid(a) {
        return same_structure_drawn(&a2, b);
    }
    if let Some(b2) = crate::formats::usual_h_unsaid(b) {
        return same_structure_drawn(a, &b2);
    }
    matched_atoms(a, b).is_some()
}

/// Ammonia or phosphane on a metal may be drawn with its hydrogens stated, "[NH3][Cu]", or as a
/// bare atom, which the names take to be the same: the drawing with all of them stated. None
/// where there is nothing to state. (Not an amine: without its hydrogen, "CN(C)[Zn]" is the
/// amide.)
fn donors_with_hydrogens(d: &Doc) -> Option<Doc> {
    let mut out: Option<Doc> = None;
    for (i, a) in d.atoms.iter().enumerate() {
        if !matches!(a.el, 7 | 15 | 33) || a.charge != 0 || a.radical != 0 || a.label.is_some() || a.hydrogens.is_some() {
            continue;
        }
        let (mut to_metal, mut others) = (0, 0);
        for b in d.bonds.iter().filter(|b| b.a == i || b.b == i) {
            *(if crate::complex::is_metal(d.atoms[b.other(i)].el) { &mut to_metal } else { &mut others }) += b.order as i32;
        }
        if to_metal == 1 && others == 0 {
            out.get_or_insert_with(|| d.clone()).atoms[i].hydrogens = Some(3);
        }
    }
    out
}

/// Two drawings of one compound: the atom of `b` that each atom of `a` is.
pub(crate) fn matched_atoms(a: &Doc, b: &Doc) -> Option<Vec<usize>> {
    if a.atoms.len() != b.atoms.len() || a.bonds.len() != b.bonds.len() {
        return None;
    }
    let (full_a, full_b) = (donors_with_hydrogens(a), donors_with_hydrogens(b));
    let (a, b) = (full_a.as_ref().unwrap_or(a), full_b.as_ref().unwrap_or(b));
    let fa = chem::atoms_formula(a, &(0..a.atoms.len()).collect::<Vec<_>>());
    let fb = chem::atoms_formula(b, &(0..b.atoms.len()).collect::<Vec<_>>());
    if fa != fb {
        return None;
    }
    let (a, cp_a) = cp_rings(a);
    let (b, cp_b) = cp_rings(b);
    let (a, b) = (&a, &b);
    let ar_a: HashSet<usize> = chem::aromatic_bonds(a).into_iter().chain(cp_a).chain(conjugated_ring_bonds(a)).collect();
    let ar_b: HashSet<usize> = chem::aromatic_bonds(b).into_iter().chain(cp_b).chain(conjugated_ring_bonds(b)).collect();
    let order = |d: &Doc, ar: &HashSet<usize>, bi: usize| if ar.contains(&bi) { 4 } else { d.bonds[bi].order };
    let adj_a = a.adjacency();
    let adj_b = b.adjacency();
    let n = a.atoms.len();
    let key = |d: &Doc, adj: &Vec<Vec<(usize, usize)>>, i: usize| (d.atoms[i].el, d.atoms[i].charge, adj[i].len(), d.atoms[i].label.clone());
    let mut map = vec![usize::MAX; n];
    let mut used = vec![false; n];
    #[allow(clippy::too_many_arguments)]
    fn go(
        k: usize,
        order_a: &[usize],
        a: &Doc,
        b: &Doc,
        adj_a: &Vec<Vec<(usize, usize)>>,
        adj_b: &Vec<Vec<(usize, usize)>>,
        map: &mut Vec<usize>,
        used: &mut Vec<bool>,
        ok: &dyn Fn(usize, usize) -> bool,
        bond_ok: &dyn Fn(usize, usize) -> bool,
        steps: &mut usize,
    ) -> bool {
        *steps += 1;
        if *steps > 500_000 {
            return false;
        }
        if k == order_a.len() {
            return true;
        }
        let i = order_a[k];
        for j in 0..b.atoms.len() {
            if used[j] || !ok(i, j) {
                continue;
            }
            // Every mapped neighbour of i must be a neighbour of j with the same bond.
            let mut good = true;
            for &(ni, bi) in &adj_a[i] {
                if map[ni] == usize::MAX {
                    continue;
                }
                match adj_b[j].iter().find(|x| x.0 == map[ni]) {
                    Some(&(_, bj)) if bond_ok(bi, bj) => {}
                    _ => {
                        good = false;
                        break;
                    }
                }
            }
            if !good {
                continue;
            }
            map[i] = j;
            used[j] = true;
            if go(k + 1, order_a, a, b, adj_a, adj_b, map, used, ok, bond_ok, steps) {
                return true;
            }
            map[i] = usize::MAX;
            used[j] = false;
        }
        false
    }
    // Visit atoms in BFS order so neighbours are mapped early.
    let mut order_a = Vec::new();
    let mut seen = vec![false; n];
    for s in 0..n {
        if seen[s] {
            continue;
        }
        let mut q = std::collections::VecDeque::from([s]);
        seen[s] = true;
        while let Some(u) = q.pop_front() {
            order_a.push(u);
            for &(v, _) in &adj_a[u] {
                if !seen[v] {
                    seen[v] = true;
                    q.push_back(v);
                }
            }
        }
    }
    // Atom classes refined by their neighbours (Morgan): atoms that can match have equal
    // classes, which keeps the search short in large molecules with many like groups.
    let classes = |d: &Doc, adj: &Vec<Vec<(usize, usize)>>, ar: &HashSet<usize>| -> Vec<u64> {
        use std::hash::{Hash, Hasher};
        let h = |x: &dyn Fn(&mut std::collections::hash_map::DefaultHasher)| {
            let mut s = std::collections::hash_map::DefaultHasher::new();
            x(&mut s);
            s.finish()
        };
        let mut c: Vec<u64> = (0..d.atoms.len()).map(|i| h(&|s| key(d, adj, i).hash(s))).collect();
        for _ in 0..6 {
            c = (0..d.atoms.len())
                .map(|i| {
                    let mut nb: Vec<(u64, u8)> = adj[i].iter().map(|&(v, bi)| (c[v], order(d, ar, bi))).collect();
                    nb.sort_unstable();
                    h(&|s| {
                        c[i].hash(s);
                        nb.hash(s);
                    })
                })
                .collect();
        }
        c
    };
    let (ca, cb) = (classes(a, &adj_a, &ar_a), classes(b, &adj_b, &ar_b));
    let ok = |i: usize, j: usize| ca[i] == cb[j] && key(a, &adj_a, i) == key(b, &adj_b, j);
    let bond_ok = |x: usize, y: usize| order(a, &ar_a, x) == order(b, &ar_b, y);
    let mut steps = 0;
    go(0, &order_a, a, b, &adj_a, &adj_b, &mut map, &mut used, &ok, &bond_ok, &mut steps).then_some(map)
}

/// Name for one connected structure, if it can be worked out offline.
pub fn structure_to_name(d: &Doc) -> Option<String> {
    if d.atoms.is_empty() {
        return None;
    }
    if let Some(n) = crate::salts::structure_name(d) {
        return Some(n);
    }
    if let Some(n) = binary_name(d) {
        return Some(n);
    }
    structure_to_name_plain(d).or_else(|| inorganic_name(d))
}

/// Compounds of two elements are named from the formula ("titanium(IV) oxide", "sulfur
/// hexafluoride"), not by additive names ("dioxidotitanium").
fn binary_name(d: &Doc) -> Option<String> {
    let e = formats::expand_labels(d);
    let (f, _) = chem::atoms_formula(&e, &(0..e.atoms.len()).collect::<Vec<_>>());
    if f.values().filter(|n| **n > 0).count() != 2 {
        return None;
    }
    // (A compound of carbon and nitrogen alone is a nitrile, an azide or a ring, no "carbon
    // tetranitride".)
    if e.atoms.len() > 2 && e.atoms.iter().all(|a| matches!(a.el, 6 | 7)) {
        return None;
    }
    // A ring drawn with nothing on it is a parent hydride and is named as one
    // ("1,3,5,2,4,6-triazatriphosphinine", P-22.2.6), not from its formula.
    let n = e.atoms.len();
    // So is methane with four halogen atoms: "tetrabromomethane".
    let methane = |i: usize| e.atoms[i].el == 6 && e.degree(i) == 4 && e.neighbors(i).iter().all(|&x| matches!(e.atoms[x].el, 9 | 17 | 35 | 53) && e.degree(x) == 1);
    if n == 5 && (0..n).any(methane) {
        return None;
    }
    if n >= 3 && e.bonds.len() == n && (0..n).all(|i| e.degree(i) == 2) && crate::iupac::structure_to_name(&e).is_some() {
        return None;
    }
    inorganic_name(d)
}

/// An inorganic molecule (oxide, halide…) named from its formula ("V2O5").
fn inorganic_name(d: &Doc) -> Option<String> {
    let e = formats::expand_labels(d);
    // A formula says nothing of free valences, so a radical of a parent hydride is no "carbon
    // dinitride": those species are named as radicals (P-71). Carbon monoxide and the other
    // molecules of two atoms are drawn with free valences themselves and keep their own names.
    if e.fragments().len() != 1 || (e.atoms.len() > 2 && e.atoms.iter().any(|a| a.radical != 0)) {
        return None;
    }
    // A formula does not tell a peroxide from its isomer: with two oxygen atoms joined the name
    // must come back as the same structure ("hydrogen peroxide", but not "sulfuric acid" for HOO–SO–OH).
    let peroxide = e.bonds.iter().any(|b| e.atoms[b.a].el == 8 && e.atoms[b.b].el == 8);
    let same = |n: &String| name_to_structure(n).is_some_and(|b| same_structure(&formats::expand_labels(&b), &e));
    crate::salts::inorganic_formula(&e).and_then(|f| crate::inorganic::formula_name(&f)).filter(|n| !n.contains(" or ")).filter(|n| !peroxide || same(n))
}

/// The name before salts and inorganic formulae are considered.
fn structure_to_name_plain(d: &Doc) -> Option<String> {
    let complex = crate::complex::has_metal(d).then(|| crate::complex::complex_name(d));
    // Labels are expanded first so "OMe" etc. compare as atoms.
    let d = formats::expand_labels(d);
    if let Some(n) = ionic_ferrocene(&d) {
        return Some(n);
    }
    if d.fragments().len() != 1 {
        return None;
    }
    // Well-known compounds by their usual name (each built-in structure is read once).
    let n = d.atoms.len();
    let formula = chem::atoms_formula(&d, &(0..n).collect::<Vec<_>>());
    for (name, c) in known() {
        if c.atoms.len() == n && chem::atoms_formula(c, &(0..n).collect::<Vec<_>>()) == formula && same_structure(&d, c) && same_geometry(name, || systematic(&d)) {
            return Some(name.to_string());
        }
    }
    if complex.as_ref().is_some_and(|c| c.as_deref() == Some(crate::complex::FERROCENE)) {
        return Some("ferrocene".to_string());
    }
    // Otherwise a systematic name worked out from the structure.
    match complex {
        Some(c) => c,
        None => systematic(&d),
    }
}

/// Acid adducts and hydrates of one neutral compound: "… hydrochloride", "… dihydrobromide",
/// "… hydrate", "… dihydrate" (a molecule with HCl, HBr, HI or water drawn beside it).
const ADDUCT_ACIDS: [(u8, &str); 3] = [(17, "hydrochloride"), (35, "hydrobromide"), (53, "hydroiodide")];
const WATERS: [&str; 7] = ["", "hydrate", "dihydrate", "trihydrate", "tetrahydrate", "pentahydrate", "hexahydrate"];
const TIMES: [&str; 11] = ["", "", "di", "tri", "tetra", "penta", "hexa", "hepta", "octa", "nona", "deca"];

/// The name of what is drawn: one structure, or several named together (ions drawn apart
/// as a salt, a ferrocene drawn as Fe²⁺ and two rings, "ethanol—zinc chloride (1/1)").
pub(crate) fn name_together(d: &Doc) -> Option<String> {
    if crate::variable::any(d) {
        return crate::variable::structure_name(d, 1, &name_together);
    }
    if d.fragments().len() > 1 {
        crate::salts::structure_name(d).or_else(|| ionic_ferrocene(&crate::formats::expand_labels(d))).or_else(|| adduct_name(d)).or_else(|| structure_names(d).0)
    } else {
        structure_names(d).0
    }
}

pub fn adduct_name(d: &Doc) -> Option<String> {
    let frags = d.fragments();
    if frags.len() < 2 {
        return None;
    }
    let mut acids = [0usize; 3];
    let mut water = 0;
    let mut main: Vec<&Vec<usize>> = Vec::new();
    for f in &frags {
        if f.len() == 1 && d.atoms[f[0]].charge == 0 && d.atoms[f[0]].label.is_none() {
            let a = &d.atoms[f[0]];
            if let Some(k) = ADDUCT_ACIDS.iter().position(|x| x.0 == a.el).filter(|_| d.implicit_h(f[0]) == 1) {
                acids[k] += 1;
                continue;
            }
            if a.el == 8 && d.implicit_h(f[0]) == 2 {
                water += 1;
                continue;
            }
        }
        main.push(f);
    }
    let [m] = main[..] else { return None };
    if acids.iter().sum::<usize>() == 0 && water == 0 {
        return None;
    }
    if acids.iter().any(|&k| k >= TIMES.len()) || water >= WATERS.len() {
        return None;
    }
    let part = d.extract(&crate::doc::Selection { atoms: m.iter().copied().collect(), ..Default::default() });
    if part.atoms.iter().map(|a| a.charge as i32).sum::<i32>() != 0 {
        return None;
    }
    let (sys, trivial) = structure_names(&part);
    let mut name = sys.or(trivial)?;
    for (k, &(_, word)) in ADDUCT_ACIDS.iter().enumerate() {
        if acids[k] > 0 {
            name = format!("{} {}{}", name, TIMES[acids[k]], word);
        }
    }
    if water > 0 {
        name = format!("{} {}", name, WATERS[water]);
    }
    Some(name)
}

/// The parts of a mixture, each with its name and how many there are, in the order the name
/// cites them (P-14.8, P-68.1.6): ions and organic salts, then organic compounds by the seniority
/// of their classes and parents, then inorganic ones, the fewer first; Lewis acids after what
/// they are joined to, and water last.
fn cited(mut parts: Vec<(String, usize, Doc)>) -> Option<String> {
    if parts.len() < 2 {
        return None;
    }
    let key = |(name, count, d): &(String, usize, Doc)| {
        let charge: i32 = d.atoms.iter().map(|a| a.charge as i32).sum();
        // (A salt is one part of the mixture: an organic one where its carbon has hydrogen or
        // another carbon on it, so no carbonate or cyanide.)
        let salt = d.fragments().len() > 1;
        let organic = (0..d.atoms.len()).any(|i| d.atoms[i].el == 6 && (!salt || d.implicit_h(i) > 0 || d.neighbors(i).iter().any(|&j| d.atoms[j].el == 6)));
        // A boron, aluminium, gallium or indium atom with three bonds and no lone pair beside it.
        let acceptor = (0..d.atoms.len()).any(|i| {
            let n = d.neighbors(i);
            [5, 13, 31, 49].contains(&d.atoms[i].el) && d.atoms[i].charge == 0 && n.len() + d.implicit_h(i) as usize == 3 && n.iter().all(|&x| matches!(d.atoms[x].el, 1 | 6 | 9 | 17 | 35 | 53))
        });
        let ion = match charge {
            _ if salt => 0,
            ..0 => 0,
            1.. => 1,
            0 => 2,
        };
        let rank = if organic && !salt { crate::iupac::seniority(d, name) } else { Vec::new() };
        (name == "water", acceptor, !organic, ion, std::cmp::Reverse(rank), if organic { 0 } else { *count })
    };
    let mut keyed: Vec<_> = parts.drain(..).map(|p| (key(&p), p)).collect();
    keyed.sort_by(|a, b| a.0.cmp(&b.0).then_with(|| crate::iupac::name_cmp(&a.1 .0, &b.1 .0)));
    // The salt of an organic cation stands in marks of its own: "{piperazin-1-ium …carboxylate}—
    // ethyl acetate—dichloromethane (1/1/1)" (P-14.8.1).
    let names: Vec<String> = keyed
        .iter()
        .map(|(_, (n, _, d))| {
            let organic = d.fragments().iter().any(|f| f.iter().any(|&i| d.atoms[i].el == 6) && f.iter().map(|&i| d.atoms[i].charge as i32).sum::<i32>() > 0);
            if d.fragments().len() > 1 && organic { crate::iupac::enclosed(n) } else { n.clone() }
        })
        .collect();
    let ratio: Vec<String> = keyed.iter().map(|p| p.1 .1.to_string()).collect();
    Some(format!("{} ({})", names.join("—"), ratio.join("/")))
}

/// Two or more compounds drawn together and not a salt (an acid with a base, a cocrystal):
/// "A—B (1/1)", like compounds counted ("A—B (1/2)").
pub fn mixture_name(d: &Doc) -> Option<String> {
    mixture_name_with(d, false)
}

/// As `mixture_name`; with `charged`, parts may be ions (drawn ions that aren't a balanced salt:
/// "N-ethylethanaminium—…pyrimidine-2,4(1H,3H)-dione (1/1)").
fn mixture_name_with(d: &Doc, charged: bool) -> Option<String> {
    let frags = d.fragments();
    if frags.len() < 2 || frags.len() > 6 {
        return None;
    }
    let mut parts: Vec<(String, usize, Doc)> = Vec::new();
    for f in &frags {
        let part = d.extract(&crate::doc::Selection { atoms: f.iter().copied().collect(), ..Default::default() });
        if !charged && part.atoms.iter().map(|a| a.charge as i32).sum::<i32>() != 0 {
            return None;
        }
        let (sys, trivial) = structure_names(&part);
        let n = sys.or(trivial)?;
        match parts.iter_mut().find(|p| p.0 == n) {
            Some(p) => p.1 += 1,
            None => parts.push((n, 1, part)),
        }
    }
    cited(parts)
}

/// The ions of a drawing as one salt, beside its neutral molecules: "ethanol—zinc chloride (1/1)",
/// "(1-methylpyridin-1-ium bromide)—ethanol (1/1)".
fn salt_with_molecules(d: &Doc) -> Option<String> {
    let frags = d.fragments();
    let charge = |f: &Vec<usize>| f.iter().map(|&i| d.atoms[i].charge as i32).sum::<i32>();
    let ions: Vec<&Vec<usize>> = frags.iter().filter(|f| charge(f) != 0).collect();
    let molecules: Vec<&Vec<usize>> = frags.iter().filter(|f| charge(f) == 0).collect();
    if ions.is_empty() || molecules.is_empty() || molecules.len() > 6 || ions.iter().map(|f| charge(f)).sum::<i32>() != 0 {
        return None;
    }
    let pick = |atoms: &[usize]| d.extract(&crate::doc::Selection { atoms: atoms.iter().copied().collect(), ..Default::default() });
    // The ions of one kind together; the salt is drawn as many times as their numbers have in
    // common.
    let mut kinds: Vec<(Doc, Vec<&Vec<usize>>)> = Vec::new();
    for f in &ions {
        let one = pick(f);
        match kinds.iter_mut().find(|k| same_structure(&k.0, &one)) {
            Some(k) => k.1.push(f),
            None => kinds.push((one, vec![f])),
        }
    }
    let units = kinds.iter().fold(0, |g, k| {
        let (mut a, mut b) = (g, k.1.len());
        while b > 0 {
            (a, b) = (b, a % b);
        }
        a
    });
    let unit: Vec<usize> = kinds.iter().flat_map(|k| k.1[..k.1.len() / units].iter()).flat_map(|f| f.iter().copied()).collect();
    let salt = pick(&unit);
    let mut parts: Vec<(String, usize, Doc)> = vec![(crate::salts::structure_name(&salt)?, units, salt)];
    for f in molecules {
        let part = pick(f);
        let (sys, trivial) = structure_names(&part);
        let n = sys.or(trivial)?;
        match parts.iter_mut().find(|p| p.0 == n) {
            Some(p) => p.1 += 1,
            None => parts.push((n, 1, part)),
        }
    }
    let name = cited(parts)?;
    let back = name_to_structure(&name)?;
    same_structure(&formats::expand_labels(&back), &formats::expand_labels(d)).then_some(name)
}

/// Of a drawing with two or more kinds of ions or molecules, each drawn as often as a common
/// multiple of its number, the parts of one unit. None where the numbers have no common divisor.
fn one_unit(d: &Doc) -> Option<Doc> {
    let frags = d.fragments();
    if frags.len() < 4 || frags.len() > 60 {
        return None;
    }
    let mut kinds: Vec<(Doc, Vec<char>, Vec<&Vec<usize>>)> = Vec::new();
    for f in &frags {
        let part = d.extract(&crate::doc::Selection { atoms: f.iter().copied().collect(), ..Default::default() });
        let part = formats::expand_labels(&part);
        let mut letters: Vec<char> = crate::cip::descriptors(&part).all().copied().collect();
        letters.sort();
        let alike = |k: &(Doc, Vec<char>, Vec<&Vec<usize>>)| {
            k.0.atoms.len() == part.atoms.len()
                && k.1 == letters
                && same_structure(&k.0, &part)
                // (With several centres the letters alone do not say where they stand.)
                && (letters.len() < 2 || structure_names(&k.0).0 == structure_names(&part).0)
        };
        match kinds.iter_mut().find(|k| alike(k)) {
            Some(k) => k.2.push(f),
            None => kinds.push((part, letters, vec![f])),
        }
    }
    let units = kinds.iter().fold(0, |g, k| {
        let (mut a, mut b) = (g, k.2.len());
        while b > 0 {
            (a, b) = (b, a % b);
        }
        a
    });
    if kinds.len() < 2 || units < 2 {
        return None;
    }
    let atoms = kinds.iter().flat_map(|k| k.2[..k.2.len() / units].iter()).flat_map(|f| f.iter().copied()).collect();
    Some(d.extract(&crate::doc::Selection { atoms, ..Default::default() }))
}

/// The structure of "A—B (1/1)".
fn mixture_structure(name: &str) -> Option<Doc> {
    let given = name.trim().rsplit_once(" (").and_then(|(body, ratio)| {
        let counts: Vec<usize> = ratio.strip_suffix(')')?.split('/').map(|x| x.parse().ok()).collect::<Option<_>>()?;
        Some((body, counts))
    });
    // (With no proportions given, one of each.)
    let (body, counts) = given.unwrap_or_else(|| (name.trim(), vec![1; name.split('—').count()]));
    // "{piperazin-1-ium …carboxylate}—ethyl acetate": a salt in enclosing marks of its own.
    let names: Vec<&str> = body.split('—').map(|n| n.trim()).map(|n| crate::iupac::enclosure_inner(n).filter(|x| x.contains(' ')).unwrap_or(n)).collect();
    if names.len() != counts.len() || names.len() < 2 {
        return None;
    }
    let mut smi = Vec::new();
    for (n, k) in names.iter().zip(counts) {
        let one = formats::write_smiles(&name_to_structure(n)?);
        for _ in 0..k {
            smi.push(one.clone());
        }
    }
    formats::parse_smiles(&smi.join(".")).ok()
}

/// Element words as they stand in salt and complex names: the metal's name, or the stem of a
/// one-atom anion ("iodide", "chlorido").
fn element_words(z: u8) -> Vec<String> {
    let mut w = vec![crate::salts::element_name(z)];
    let stem = match z {
        9 => "fluori",
        17 => "chlori",
        35 => "bromi",
        53 => "iodi",
        8 => "oxi",
        16 => "sulfi",
        _ => "",
    };
    if !stem.is_empty() {
        w.push(stem.to_string());
    }
    // Technetate, rhenate: the anion stem.
    if let Some(st) = crate::salts::element_name(z).strip_suffix("ium") {
        w.push(st.to_string());
    }
    w
}

fn labelled_ion_name(d: &Doc) -> Option<String> {
    let e = formats::expand_labels(d);
    // Labels on metals or on lone atoms (one-atom ions); labels on organic atoms are the
    // organic namer's.
    let marked: Vec<usize> = (0..e.atoms.len()).filter(|&i| e.atoms[i].isotope != 0 && e.atoms[i].el != 1 && (crate::complex::is_metal(e.atoms[i].el) || crate::salts::is_metal(e.atoms[i].el) || e.neighbors(i).is_empty() || [43, 75].contains(&e.atoms[i].el))).collect();
    if marked.is_empty() {
        return None;
    }
    let mut u = e.clone();
    let mut labels: Vec<(u8, u16)> = Vec::new();
    for &i in &marked {
        u.atoms[i].isotope = 0;
        if !labels.contains(&(e.atoms[i].el, e.atoms[i].isotope)) {
            labels.push((e.atoms[i].el, e.atoms[i].isotope));
        }
    }
    let mut name = structure_names(&u).0?;
    for (z, mass) in labels {
        let desc = format!("({}{})", crate::elements::superscript_number(mass), crate::elements::symbol(z));
        let low = name.to_lowercase();
        // The element's word at the start of a word or after a bracket.
        let at = element_words(z).iter().filter_map(|w| {
            // Also the metal at the end of a complex's name: "tetraammine[⁶⁴Cu]copper(II)".
            low.match_indices(w.as_str()).map(|(k, _)| k).find(|&k| k == 0 || low[..k].ends_with([' ', '(', '[', '{', '-', ')']) || low[..k].ends_with(" per") || k == 3 && low.starts_with("per") || low[k + w.len()..].is_empty() || low[k + w.len()..].starts_with(['(', ' ']))
        }).min()?;
        name.insert_str(at, &desc);
    }
    let back = name_to_structure(&name)?;
    let b = formats::expand_labels(&back);
    let formula = |x: &Doc| chem::atoms_formula(x, &(0..x.atoms.len()).collect::<Vec<_>>());
    // A metal salt drawn with bonds reads back as its ions: the same compound.
    let same = same_structure(&b, &e) || (formula(&b) == formula(&e) && marked.iter().any(|&i| crate::complex::is_metal(e.atoms[i].el) || crate::salts::is_metal(e.atoms[i].el)) && (0..e.atoms.len()).all(|i| e.atoms[i].el != 6));
    (same && isotopes_of(&b) == isotopes_of(&e)).then_some(name)
}

/// The labelled atoms of a structure, as sorted (element, mass) pairs.
fn isotopes_of(d: &Doc) -> Vec<(u8, u16)> {
    let mut v: Vec<(u8, u16)> = d.atoms.iter().filter(|a| a.isotope != 0).map(|a| (a.el, a.isotope)).collect();
    v.sort();
    v
}

/// The compound without its nuclides: labelled atoms plain, the hydrogen isotopes (and any
/// hydrogen drawn out) back among the implicit ones. With it, for each atom of the drawing,
/// its index in the copy (None for a hydrogen folded in).
pub(crate) fn nuclides_off(e: &Doc) -> (Doc, Vec<Option<usize>>) {
    let n = e.atoms.len();
    let folded = |i: usize| e.atoms[i].el == 1 && e.atoms[i].charge == 0 && e.neighbors(i).len() == 1 && e.atoms[e.neighbors(i)[0]].el != 1;
    let keep: std::collections::BTreeSet<usize> = (0..n).filter(|&i| !folded(i)).collect();
    let mut map = vec![None; n];
    for (k, &i) in keep.iter().enumerate() {
        map[i] = Some(k);
    }
    let mut u = e.extract(&crate::doc::Selection { atoms: keep, ..Default::default() });
    for a in &mut u.atoms {
        a.isotope = 0;
    }
    // (An atom whose hydrogens its bonds do not tell, the Al of AlH₄⁻, keeps their number.)
    for i in 0..n {
        if let Some(k) = map[i] {
            let had = e.implicit_h(i) + e.neighbors(i).iter().filter(|&&j| map[j].is_none()).count() as i32;
            if u.implicit_h(k) != had {
                u.atoms[k].hydrogens = Some(had as u8);
            }
        }
    }
    (u, map)
}

/// A multiplicative name whose nuclides are all on the group that joins the units, the
/// descriptor before that group: "2,2′-(¹⁸O)oxydi(ethan-1-ol)", "1,1′-(¹³C)methylenedibenzene".
/// The units being alike, the group's atoms are those without a twin. Given only if it reads
/// back as the drawing.
pub(crate) fn labelled_centre_name(d: &Doc) -> Option<String> {
    let (u, map) = nuclides_off(d);
    let base = crate::multiplic::name(&u)?;
    let i = base.find('-')?;
    if !base[..i].contains('′') || !base[..i].chars().all(|c| c.is_ascii_digit() || ",′″‴".contains(c)) {
        return None;
    }
    // (A centre in marks has groups or locants of its own, and its descriptor goes inside them:
    // "2,2′-[(¹³C)methylazanediyl]diacetic acid". On the atom that joins the units it stands
    // before that atom's word: "2,2′-[methyl(¹⁵N)azanediyl]diacetic acid".)
    let in_marks = base[i + 1..].starts_with(['(', '[', '{']) && !crate::smallacids::off();
    let joint = if in_marks { Some(crate::multiplic::joining_atom(&u)?) } else { None };
    let classes = crate::multiplic::atom_classes(&u);
    let alone = |k: usize| classes.iter().filter(|c| **c == classes[k]).count() == 1;
    let mut parts: Vec<(u8, u16, usize, bool)> = Vec::new();
    for (j, a) in d.atoms.iter().enumerate().filter(|x| x.1.isotope != 0) {
        let (k, sub) = match map[j] {
            Some(k) => (k, false),
            // A hydrogen isotope: said with its number where the atom has more hydrogens.
            None => {
                let k = map[d.neighbors(j)[0]]?;
                (k, u.implicit_h(k) > 1)
            }
        };
        if !alone(k) || joint.is_some_and(|c| c != k) {
            return None;
        }
        match parts.iter_mut().find(|p| p.0 == a.el && p.1 == a.isotope) {
            Some(p) => p.2 += 1,
            None => parts.push((a.el, a.isotope, 1, sub)),
        }
    }
    if parts.is_empty() || parts.iter().any(|p| p.2 > 1 && !p.3) {
        return None;
    }
    let cand = match joint {
        None => format!("{}{}{}", &base[..=i], nuclide_descriptor(&parts), &base[i + 1..]),
        Some(_) => {
            let (inner, rest) = crate::multiplic::enclosed(&base[i + 1..])?;
            let (groups, word) = crate::multiplic::groups_and_word(inner)?;
            crate::iupac::nest_enclosures(&format!("{}({groups}{}{word}){rest}", &base[..=i], nuclide_descriptor(&parts)))
        }
    };
    // (Read the one way such a name is read: the general reader would search long for
    // another meaning of a name this reading refuses.)
    let back = formats::expand_labels(&labelled_centre_structure(&cand)?);
    same_labelled(&back, &formats::expand_labels(d)).then_some(cand)
}

/// A carbon with hydrogen on it or with another carbon beside it: the organic namer's kind.
pub(crate) fn organic_part(e: &Doc) -> bool {
    (0..e.atoms.len()).any(|i| e.atoms[i].el == 6 && (e.implicit_h(i) > 0 || e.neighbors(i).iter().any(|&j| matches!(e.atoms[j].el, 1 | 6))))
}

/// The nuclides of a labelled compound that needs no locants, as (element, mass, how many,
/// whether the number is written): P-82.6.1. The labelled places of an element must be all
/// its places, or one of several that are alike (or all of them but one); the hydrogens of
/// one atom are alike in any number. None where a locant would be needed.
fn locant_free_nuclides(e: &Doc) -> Option<Vec<(u8, u16, usize, bool)>> {
    let (u, map) = nuclides_off(e);
    // (The oxygens of an acid group are alike, the hydrogen being on either: "(¹⁸O₁)carbonic
    // acid", as "(¹⁸O₁)acetic acid".)
    let classes = crate::iupac::acid_alike_classes(&u);
    let class = |i: usize| map[i].map(|k| classes[k]);
    let mut out: Vec<(u8, u16, usize, bool)> = Vec::new();
    let mut push = |z: u8, masses: &[u16], sub: bool| {
        let mut ms = masses.to_vec();
        ms.dedup();
        for m in ms {
            out.push((z, m, masses.iter().filter(|x| **x == m).count(), sub));
        }
    };
    // The atoms drawn (a hydrogen of H–H or a hydride is one of them).
    let mut els: Vec<u8> = (0..e.atoms.len()).filter(|&i| e.atoms[i].isotope != 0 && map[i].is_some()).map(|i| e.atoms[i].el).collect();
    els.sort();
    els.dedup();
    for z in els {
        let all: Vec<usize> = (0..e.atoms.len()).filter(|&i| e.atoms[i].el == z && map[i].is_some()).collect();
        let mut masses: Vec<u16> = all.iter().map(|&i| e.atoms[i].isotope).filter(|&m| m != 0).collect();
        masses.sort();
        let (k, n) = (masses.len(), all.len());
        let one_mass = masses.first() == masses.last();
        let alike = all.iter().all(|&i| class(i) == class(all[0]));
        let fine = (k == n && one_mass) || (alike && (n <= 3 || k == 1 || (k + 1 >= n && one_mass)));
        if !fine {
            return None;
        }
        push(z, &masses, n > 1);
    }
    // The hydrogens.
    let carriers: Vec<usize> = (0..e.atoms.len()).filter(|&i| map[i].is_some_and(|k| u.implicit_h(k) > 0)).collect();
    let total: usize = carriers.iter().map(|&i| map[i].map_or(0, |k| u.implicit_h(k) as usize)).sum();
    let mut masses: Vec<u16> = (0..e.atoms.len()).filter(|&i| map[i].is_none() && e.atoms[i].isotope != 0).map(|i| e.atoms[i].isotope).collect();
    if !masses.is_empty() {
        masses.sort();
        let k = masses.len();
        let one_mass = masses.first() == masses.last();
        let alike = carriers.iter().all(|&i| class(i) == class(carriers[0]));
        let fine = (k == total && one_mass) || carriers.len() == 1 || (alike && (total == 2 || k == 1 || (k + 1 == total && one_mass)));
        if !fine {
            return None;
        }
        push(1, &masses, total > 1);
    }
    Some(out)
}

/// A descriptor: the nuclide symbols in alphabetical order, those of one element by rising
/// mass number (P-82.3).
fn nuclide_descriptor(parts: &[(u8, u16, usize, bool)]) -> String {
    let mut parts = parts.to_vec();
    parts.sort_by(|a, b| crate::elements::symbol(a.0).cmp(crate::elements::symbol(b.0)).then(a.1.cmp(&b.1)));
    let items: Vec<String> = parts.iter().map(|&(z, m, k, sub)| format!("{}{}{}", crate::elements::superscript_number(m), crate::elements::symbol(z), if sub { crate::iupac::subscript_number(k) } else { String::new() })).collect();
    format!("({})", items.join(","))
}

/// The element a word of a binary name stands for: "carbon", "dihydrogen", "uranium(VI)".
fn word_element(w: &str) -> Option<u8> {
    let w = w.split('(').next().unwrap_or(w).to_lowercase();
    let named = |x: &str| (1..=118u8).find(|&z| crate::salts::element_name(z) == x);
    named(&w).or_else(|| ["di", "tri", "tetra", "penta", "hexa", "hepta", "octa", "nona", "deca"].iter().find_map(|p| w.strip_prefix(p).and_then(named)))
}

/// `base`, the name of the compound without its nuclides, with each nuclide before the word
/// of its element (P-82.2.1, P-82.2.4): "(²H₂)water", "(¹³C)carbon (¹⁸O₂)dioxide",
/// "(²H)hydrogen chloride", "(²H₂)sulfuric acid". Only names of one word, acid names, and
/// names of two words whose first is an element.
pub(crate) fn nuclide_words(e: &Doc, base: &str) -> Option<String> {
    let parts = locant_free_nuclides(e)?;
    if parts.is_empty() || base.contains(['(', '[']) && !base.split(' ').next().is_some_and(|w| w.ends_with(')')) {
        return None;
    }
    let words: Vec<&str> = base.split(' ').collect();
    let front = words.len() == 1 || base.ends_with(" acid");
    let first = if !front && words.len() == 2 { Some(word_element(words[0])?) } else { None };
    if !front && first.is_none() {
        return None;
    }
    let mut by_word: Vec<Vec<(u8, u16, usize, bool)>> = vec![Vec::new(); words.len()];
    for p in parts {
        by_word[if front || first == Some(p.0) { 0 } else { 1 }].push(p);
    }
    let out: Vec<String> = words.iter().enumerate().map(|(k, w)| if by_word[k].is_empty() { w.to_string() } else { format!("{}{}", nuclide_descriptor(&by_word[k]), w) }).collect();
    Some(out.join(" "))
}

/// The word of a labelled ion that the organic namer has no part in ("(¹⁵N)ammonium",
/// "(²H)hydroxide", "(¹³C)cyanide"): the ion's name without its nuclides, by `name`, and the
/// nuclides before it.
pub(crate) fn labelled_ion_word(p: &Doc, name: &dyn Fn(&Doc) -> Option<String>) -> Option<String> {
    let (u, _) = nuclides_off(p);
    nuclide_words(p, &name(&u)?)
}

/// A labelled molecule that is named from its formula or by an inorganic name, not by the
/// organic namer: "(²H₂)water", "(¹⁵N)ammonia", "(²H)hydrogen chloride", "(¹³C)carbon
/// dioxide", "carbon (¹⁸O₁)dioxide", "(²H₂)hydrogen", "(²H₂)sulfuric acid".
fn labelled_formula_name(d: &Doc) -> Option<String> {
    let e = formats::expand_labels(d);
    if e.fragments().len() != 1 || !e.atoms.iter().any(|a| a.isotope != 0) {
        return None;
    }
    let (u, _) = nuclides_off(&e);
    // (A lone atom is no molecule: the ions and metals have their own names.)
    if u.atoms.len() == 1 && u.implicit_h(0) == 0 {
        return None;
    }
    let mut els: Vec<u8> = u.atoms.iter().map(|a| a.el).filter(|z| *z != 1).collect();
    els.sort();
    // One atom of each element and one hydrogen at most, as in HCN: no place to tell, so
    // the descriptor stands before the name whatever its kind ("(¹³C,²H,¹⁵N)formonitrile").
    let one_each = els.windows(2).all(|w| w[0] != w[1]) && (0..u.atoms.len()).map(|i| u.implicit_h(i)).sum::<i32>() <= 1 && u.atoms.iter().all(|a| a.el != 1);
    if organic_part(&e) && !one_each {
        return None;
    }
    els.dedup();
    // One element, with hydrogen or without: a parent hydride or the element itself, by any
    // of the namers. Else only a name made from the formula or a usual inorganic one, since
    // a substitutive name takes its descriptors inside ("trichloro(²H)silane").
    let base = if els.len() <= 1 || (one_each && organic_part(&e)) {
        structure_names(&u).0?
    } else {
        binary_name(&u).or_else(|| {
            let (i, t) = structure_names_plain(&u);
            match i {
                // (The acids of carbon that keep their names take the descriptor in front too.)
                Some(i) => ["carbonic acid", "carbamic acid"].contains(&i.as_str()).then_some(i),
                None => t.or_else(|| crate::iupac::inorganic_oxoacid_name(&u)).or_else(|| inorganic_name(&u)),
            }
        })?
    };
    let name = nuclide_words(&e, &base)?;
    let back = name_to_structure(&name)?;
    same_labelled(&formats::expand_labels(&back), &e).then_some(name)
}

/// The hydrogen ions by their own names (P-81.3): "hydron", "deuteron", "deuteride".
fn hydrogen_ion_name(d: &Doc) -> Option<&'static str> {
    let [a] = &d.atoms[..] else { return None };
    if a.el != 1 || a.radical != 0 {
        return None;
    }
    Some(match (a.charge, a.isotope) {
        (1, 0) => "hydron",
        (1, 1) => "proton",
        (1, 2) => "deuteron",
        (1, 3) => "triton",
        (-1, 0) => "hydride",
        (-1, 1) => "protide",
        (-1, 2) => "deuteride",
        (-1, 3) => "tritide",
        _ => return None,
    })
}

/// The hydride of tin, lead, antimony or bismuth drawn alone, "stannane", and that of one atom
/// with more hydrogens than its element usually has, "λ⁵-phosphane" (P-14.1, P-21.1). (The others
/// are named as usual substances: "hydrogen sulfide".)
fn one_atom_hydride(d: &Doc) -> Option<String> {
    let [a] = &d.atoms[..] else { return None };
    if a.charge != 0 || a.radical != 0 || a.isotope != 0 || a.label.is_some() {
        return None;
    }
    let (word, usual) = match a.el {
        50 => ("stannane", 4),
        82 => ("plumbane", 4),
        51 => ("stibane", 3),
        83 => ("bismuthane", 3),
        15 => ("phosphane", 3),
        33 => ("arsane", 3),
        16 => ("sulfane", 2),
        34 => ("selane", 2),
        52 => ("tellane", 2),
        53 => ("iodane", 1),
        35 => ("bromane", 1),
        17 => ("chlorane", 1),
        _ => return None,
    };
    let h = d.implicit_h(0);
    if h == usual {
        return matches!(a.el, 50 | 51 | 82 | 83).then(|| word.to_string());
    }
    (h > usual && h <= 8 && (h - usual) % 2 == 0).then(|| format!("λ{}-{word}", "⁰¹²³⁴⁵⁶⁷⁸".chars().nth(h as usize).unwrap_or('⁰')))
}

/// A salt whose ions carry their nuclides before their own words: "(¹⁵N)ammonium nitrate",
/// "ammonium (¹⁵N)nitrate", "sodium (²H)hydroxide", "(²H₄)ammonium acetate". Each descriptor
/// goes on the ion its word names (read alone where the nuclide could be on several ions).
fn labelled_salt_structure(name: &str) -> Option<Doc> {
    let words: Vec<&str> = name.split(' ').collect();
    if words.len() < 2 {
        return None;
    }
    let mut plain: Vec<String> = Vec::new();
    let mut labels: Vec<(usize, Vec<(u8, u16, usize)>)> = Vec::new();
    for (k, w) in words.iter().enumerate() {
        match crate::iupac::nuclide_tokens(w).and_then(|t| crate::iupac::without_unlocated_tokens(&t)) {
            Some((p, loose)) if !loose.is_empty() => {
                // Only a descriptor that stands before its word.
                if !w.starts_with(['(', '[']) {
                    return None;
                }
                plain.push(p);
                labels.push((k, loose));
            }
            _ => plain.push(w.to_string()),
        }
    }
    if labels.is_empty() {
        return None;
    }
    let d = formats::expand_labels(&name_to_structure(&plain.join(" "))?);
    let frags = d.fragments();
    if frags.len() < 2 {
        return None;
    }
    let mut parts: Vec<Doc> = frags.iter().map(|f| d.extract(&crate::doc::Selection { atoms: f.iter().copied().collect(), ..Default::default() })).collect();
    for (k, loose) in labels {
        let fits: Vec<usize> = (0..parts.len()).filter(|&j| parts[j].atoms.iter().all(|a| a.isotope == 0) && crate::iupac::label_whole(&parts[j], &loose).is_some()).collect();
        let kinds_alike = |v: &[usize]| v.iter().all(|&j| parts[j].atoms.len() == parts[v[0]].atoms.len() && same_structure(&parts[j], &parts[v[0]]));
        let named = |w: &str| name_to_structure(w).map(|x| formats::expand_labels(&x));
        let is = |j: usize, ion: &Doc| parts[j].atoms.len() == ion.atoms.len() && same_structure(&parts[j], ion);
        // Every ion of the kind the word names: "calcium (²H)hydroxide" has two.
        let pick: Vec<usize> = if kinds_alike(&fits) {
            fits
        } else if let Some(ion) = named(&plain[k]) {
            fits.iter().copied().filter(|&j| is(j, &ion)).collect()
        } else {
            // Not the ions that the other words name.
            let others: Vec<Doc> = plain.iter().enumerate().filter(|(i, _)| *i != k).filter_map(|(_, w)| named(w)).collect();
            let rest: Vec<usize> = fits.iter().copied().filter(|&j| !others.iter().any(|ion| is(j, ion))).collect();
            if !kinds_alike(&rest) {
                return None;
            }
            rest
        };
        if pick.is_empty() {
            return None;
        }
        for j in pick {
            parts[j] = crate::iupac::label_whole(&parts[j], &loose)?;
        }
    }
    let smi: Vec<String> = parts.iter().map(formats::write_smiles).collect();
    formats::parse_smiles(&smi.join(".")).ok()
}

/// The reverse of `labelled_ion_name`: descriptors taken out, the rest read, and each label
/// put on the atoms of its element when there are just as many of them.
fn labelled_ion_structure(name: &str) -> Option<Doc> {
    const SUP: &str = "⁰¹²³⁴⁵⁶⁷⁸⁹";
    let mut plain = String::new();
    let mut labels: Vec<(u8, u16)> = Vec::new();
    let mut rest = name;
    // In either kind of mark: the names give parentheses, the older ones square brackets.
    while let Some(i) = rest.find(['[', '(']) {
        let after = &rest[i + 1..];
        let shut = if rest[i..].starts_with('[') { ']' } else { ')' };
        let Some(j) = after.find(shut) else { break };
        let inner = &after[..j];
        let mass: String = inner.chars().take_while(|c| SUP.contains(*c)).map(|c| char::from(b'0' + SUP.chars().position(|x| x == c).unwrap_or(0) as u8)).collect();
        let sym: String = inner.chars().skip_while(|c| SUP.contains(*c)).collect();
        let sym = { let mut c = sym.chars(); c.next().map(|f| f.to_uppercase().collect::<String>() + c.as_str()).unwrap_or_default() };
        match (mass.parse::<u16>(), crate::elements::by_symbol(&sym)) {
            (Ok(m), Some(z)) if z != 1 && !mass.is_empty() => {
                labels.push((z, m));
                plain.push_str(&rest[..i]);
            }
            _ => plain.push_str(&rest[..i + j + 2]),
        }
        rest = &after[j + 1..];
    }
    plain.push_str(rest);
    if labels.is_empty() {
        return None;
    }
    let mut d = name_to_structure(&plain)?;
    for (z, m) in labels {
        let atoms: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].el == z && d.atoms[i].isotope == 0).collect();
        // Metals and lone ions only; one atom of the element (else the organic reader decides).
        let [a] = atoms[..] else { return None };
        if !(crate::complex::is_metal(z) || crate::salts::is_metal(z) || d.neighbors(a).is_empty() || [43, 75].contains(&z)) {
            return None;
        }
        d.atoms[a].isotope = m;
    }
    Some(d)
}

/// A salt named as its ions, each word one ion, the multiplied ones as "bis(…)": the ions in
/// those numbers, which must balance.
fn ion_list_structure(name: &str) -> Option<Doc> {
    let words: Vec<&str> = name.split(' ').collect();
    if words.len() < 3 {
        return None;
    }
    let mut smi = Vec::new();
    let mut total = 0;
    let mut kinds = (0, 0);
    for w in words {
        let (k, ion) = ["bis(", "tris(", "tetrakis(", "pentakis(", "hexakis("].iter().enumerate().find_map(|(k, m)| w.strip_prefix(m).and_then(|r| r.strip_suffix(')')).map(|r| (k + 2, r))).unwrap_or((1, w));
        let d = crate::iupac::name_to_structure(ion).or_else(|| crate::salts::name_to_structure(ion)).filter(|d| d.fragments().len() == 1)?;
        let q: i32 = d.atoms.iter().map(|a| a.charge as i32).sum();
        if q == 0 {
            return None;
        }
        if q > 0 { kinds.0 += 1 } else { kinds.1 += 1 }
        total += q * k as i32;
        let one = formats::write_smiles(&d);
        for _ in 0..k {
            smi.push(one.clone());
        }
    }
    (total == 0 && kinds.0 > 0 && kinds.1 > 0).then(|| formats::parse_smiles(&smi.join(".")).ok()).flatten()
}

/// The structure of an adduct's name: the compound, then the acids and the water.
fn adduct_structure(name: &str) -> Option<Doc> {
    let mut rest = name.trim().to_lowercase();
    let mut extra = String::new();
    // One is written "mono" as well: "ethane-1,2-diamine monohydrochloride" (P-77.1.2).
    for w in ["hydrate", "hydrochloride", "hydrobromide", "hydroiodide"] {
        if let Some(head) = rest.strip_suffix(&format!(" mono{w}")) {
            rest = format!("{head} {w}");
            break;
        }
    }
    if let Some(k) = (1..WATERS.len()).rev().find(|&k| rest.ends_with(&format!(" {}", WATERS[k]))) {
        rest.truncate(rest.len() - WATERS[k].len() - 1);
        extra.push_str(&".O".repeat(k));
    }
    let mut found = !extra.is_empty();
    for (el, word) in ADDUCT_ACIDS {
        for k in (1..TIMES.len()).rev() {
            let w = format!(" {}{}", TIMES[k], word);
            if rest.ends_with(&w) {
                rest.truncate(rest.len() - w.len());
                extra.push_str(&format!(".{}", crate::elements::symbol(el)).repeat(k));
                found = true;
                break;
            }
        }
    }
    if !found || rest.is_empty() {
        return None;
    }
    // (With the configuration the base's name has by itself: "4-aminochalcone hydrochloride".)
    let base = name_to_structure(&rest)?;
    let smiles = if crate::variable::any(&base) { formats::write_smiles(&base) } else { formats::write_smiles_stereo(&base) };
    formats::parse_smiles(&with_adducts(&smiles, net_charge(&base), &extra)).ok()
}

/// A base with the acids and the water beside it (".Cl.O"). One that is an ion already takes the
/// acid's anion: "berberine hydrochloride" is the chloride.
pub(crate) fn with_adducts(base: &str, charge: i32, extra: &str) -> String {
    let mut left = charge;
    let parts: Vec<String> = extra
        .split('.')
        .filter(|p| !p.is_empty())
        .map(|p| {
            let anion = left > 0 && matches!(p, "Cl" | "Br" | "I" | "F");
            left -= i32::from(anion);
            if anion { format!("[{p}-]") } else { p.to_string() }
        })
        .collect();
    format!("{base}.{}", parts.join("."))
}

/// A ferrocene drawn as Fe²⁺ with two cyclopentadienide rings, one of them substituted:
/// "ferrocenylmethanol", "1-ferrocenylethan-1-one", "ferrocenecarboxylic acid". The plain
/// one is "ferrocene". Groups on both rings aren't named here.
pub fn ionic_ferrocene(d: &Doc) -> Option<String> {
    let frags = d.fragments();
    let fe: Vec<usize> = (0..frags.len()).filter(|&k| frags[k].len() == 1 && d.atoms[frags[k][0]].el == 26 && d.atoms[frags[k][0]].charge == 2).collect();
    if fe.is_empty() || frags.len() != 2 * fe.len() + 1 {
        return None;
    }
    let cp = |f: &Vec<usize>| f.len() == 5 && f.iter().all(|&i| d.atoms[i].el == 6) && f.iter().map(|&i| d.atoms[i].charge as i32).sum::<i32>() == -1;
    let others: Vec<&Vec<usize>> = frags.iter().enumerate().filter(|(k, _)| !fe.contains(k)).map(|x| x.1).collect();
    let plain = others.iter().filter(|f| cp(f)).count();
    if fe.len() == 1 && plain == 2 {
        return Some("ferrocene".into());
    }
    // One iron and a group on each ring: "1-(1′-acetylferrocen-1-yl)ethan-1-one".
    if fe.len() == 1 && plain == 0 && others.len() == 2 {
        // The principal group goes in the parent: the group named as a prefix at 1′ should
        // be the one with fewer groups that could have been a suffix.
        let suffixable = |n: &(String, String)| ["hydroxy", "oxo", "carboxy", "amino", "sulfanyl", "oyl", "acetyl", "formyl", "imino", "cyano", "carbamoyl"].iter().map(|w| n.1.matches(w).count()).sum::<usize>();
        let mut both: Vec<(String, String)> = [ferrocene_two_rings(d, others[0], others[1]), ferrocene_two_rings(d, others[1], others[0])].into_iter().flatten().collect();
        both.sort_by_key(suffixable);
        if let Some((n, _)) = both.into_iter().next() {
            return Some(n);
        }
    }
    // One iron and one plain ring for each ferrocene unit, and the rest in one piece.
    if plain != fe.len() {
        return None;
    }
    let sub = others.iter().find(|f| !cp(f))?;
    let part = d.extract(&crate::doc::Selection { atoms: sub.iter().copied().collect(), ..Default::default() });
    // (The rings' charges; an ion of a salt carries its own charge too: "…ferrocenyl…phosphonium".)
    let ring_carbanions = part.atoms.iter().filter(|a| a.el == 6 && a.charge == -1).count() as i32;
    if ring_carbanions != fe.len() as i32 {
        return None;
    }
    // The rings: five carbons, one of them C⁻; each must carry one group to drop its locant.
    let rings: Vec<Vec<usize>> = chem::sssr(&part).into_iter().filter(|r| r.len() == 5 && r.iter().all(|&i| part.atoms[i].el == 6) && r.iter().any(|&i| part.atoms[i].charge == -1)).collect();
    if rings.len() != fe.len() {
        return None;
    }
    let groups: Vec<usize> = rings.iter().map(|ring| ring.iter().map(|&i| part.neighbors(i).iter().filter(|j| !ring.contains(j)).count()).sum()).collect();
    let groups = if groups.iter().all(|&g| g == 1) { 1 } else { 0 };
    // One group: no locant, "ferrocenyl", "ferrocenecarbaldehyde".
    let one = groups == 1;
    let name = crate::iupac::with_ferrocene(|| {
        crate::iupac::structure_to_name_with(&part, |n| {
            if !one {
                return n;
            }
            n.replace("bis(ferrocen-1-yl)", "diferrocenyl").replace("tris(ferrocen-1-yl)", "triferrocenyl").replace("(ferrocen-1-yl)", "ferrocenyl").replace("ferrocen-1-yl", "ferrocenyl").replace("ferrocene-1-", "ferrocene").replace("ferrocen-1-", "ferrocen")
        })
    })?;
    name.contains("ferrocen").then_some(name)
}

/// A ring of a ferrocene with one group: the ring atoms, the ring atom and group atom joined,
/// and the group's atoms.
fn ferrocene_ring(part: &Doc) -> Option<(Vec<usize>, usize, usize, Vec<usize>)> {
    let rings: Vec<Vec<usize>> = chem::sssr(part).into_iter().filter(|r| r.len() == 5 && r.iter().all(|&i| part.atoms[i].el == 6) && r.iter().any(|&i| part.atoms[i].charge == -1)).collect();
    let [ring] = &rings[..] else { return None };
    let out: Vec<(usize, usize)> = ring.iter().flat_map(|&i| part.neighbors(i).into_iter().filter(|j| !ring.contains(j)).map(move |j| (i, j))).collect();
    let [(r, g)] = out[..] else { return None };
    let mut group = vec![g];
    let mut k = 0;
    while k < group.len() {
        for y in part.neighbors(group[k]) {
            if y != r && !group.contains(&y) {
                if ring.contains(&y) {
                    return None;
                }
                group.push(y);
            }
        }
        k += 1;
    }
    Some((ring.clone(), r, g, group))
}

/// Fe²⁺ with two cyclopentadienide rings, one group on each: the name of the one on `a`, with
/// the group on `b` at 1′ of its ferrocenyl.
fn ferrocene_two_rings(d: &Doc, a: &[usize], b: &[usize]) -> Option<(String, String)> {
    let pick = |f: &[usize]| d.extract(&crate::doc::Selection { atoms: f.iter().copied().collect(), ..Default::default() });
    let (pa, pb) = (pick(a), pick(b));
    if pa.atoms.iter().map(|x| x.charge as i32).sum::<i32>() != -1 || pb.atoms.iter().map(|x| x.charge as i32).sum::<i32>() != -1 {
        return None;
    }
    ferrocene_ring(&pa)?;
    let (_, _, g, group) = ferrocene_ring(&pb)?;
    if group.iter().any(|&i| pb.atoms[i].charge != 0) {
        return None;
    }
    let p2 = crate::complex::host_prefix(&pb, &group, g, 1)?;
    let bare = p2.strip_prefix('(').and_then(|x| x.strip_suffix(')')).filter(|x| !x.contains(')') || x.find(')') > x.find('(')).unwrap_or(&p2).to_string();
    let p2 = if bare.chars().all(|c| c.is_alphabetic()) { bare.clone() } else { format!("({})", bare) };
    let name = crate::iupac::with_ferrocene(|| {
        crate::iupac::structure_to_name_with(&pa, |n| {
            for f in ["ferrocen-1-yl", "ferrocene-1-", "ferrocen-1-"] {
                if n.matches(f).count() == 1 {
                    return n.replacen(f, &format!("1′-{}{}", p2, f), 1);
                }
            }
            String::new()
        })
    })?;
    if !name.contains("1′-") {
        return None;
    }
    let back = name_to_structure(&name)?;
    same_structure(&formats::expand_labels(&back), &formats::expand_labels(d)).then_some((name, bare))
}

/// Characters of a name written in italics (as char positions), as IUPAC prints them (P-14.7,
/// P-16.6): the "H" of indicated and added hydrogen ("2H-pyran", "quinolin-2(1H)-one"),
/// the letters of atoms as locants ("N,N-dimethyl", "N′-", "S-acid", "C-hydroxycarbonimidoyl"),
/// stereodescriptors ("(2R,3S)-", "(E)-", "(3aR,3′aR)-", "[3(3′)E]-"), "tert-", "sec-", "cis-",
/// "trans-" (also in Russian), fusion letters ("pyrazolo[1,5-a]pyrimidine") and "NNO-azoxy".
pub fn italic_positions(name: &str) -> Vec<usize> {
    let c: Vec<char> = name.chars().collect();
    let n = c.len();
    let mut out: Vec<usize> = Vec::new();
    // A word boundary before position k.
    let starts = |k: usize| k == 0 || matches!(c[k - 1], '-' | ',' | '(' | '[' | '{' | ' ' | '—' | '\n');
    let mark = |x: char| "′″‴⁗'⁰¹²³⁴⁵⁶⁷⁸⁹ᵃᵇᶜᵈᵉᶠᵍʰⁱʲᵏˡᵐⁿ".contains(x);
    let primes = |mut k: usize| {
        while k < n && mark(c[k]) {
            k += 1;
        }
        k
    };
    // The end of the number that starts at k: "2", "4a", "1′", "5′a", "4a′", "2¹", "1³ᵃ".
    let number = |k: usize| {
        let mut e = k;
        while e < n && c[e].is_ascii_digit() {
            e += 1;
        }
        if e == k {
            return k;
        }
        e = primes(e);
        // (A letter with something behind it: "3aR", "3a′R", "4a(5)E", "12(12a)Z". In "4s" it is the descriptor.)
        let inner = k > 0 && c[k - 1] == '(' && k > 1 && (c[k - 2].is_ascii_alphanumeric() || mark(c[k - 2]));
        if e + 1 < n && c[e].is_ascii_lowercase() && (c[e + 1].is_ascii_alphabetic() || mark(c[e + 1]) || c[e + 1] == '(' || inner && c[e + 1] == ')') && !c[e..].starts_with(&['s', 'e', 'q']) {
            e = primes(e + 1);
        }
        e
    };
    for k in 0..n {
        // The donor atoms of a κ term (IR-9.2.4.2): "κ²O", "κ³N¹,N⁴,N⁷", "κ²N,O".
        if c[k] == 'κ' {
            let sup = |x: char| "⁰¹²³⁴⁵⁶⁷⁸⁹′″‴".contains(x);
            let mut j = k + 1;
            while j < n && sup(c[j]) {
                j += 1;
            }
            while j < n && c[j].is_ascii_uppercase() {
                out.push(j);
                j += 1;
                if j < n && c[j].is_ascii_lowercase() && !c.get(j + 1).is_some_and(|x| x.is_ascii_lowercase()) {
                    out.push(j);
                    j += 1;
                }
                while j < n && sup(c[j]) {
                    j += 1;
                }
                if j + 1 < n && c[j] == ',' && c[j + 1].is_ascii_uppercase() {
                    j += 1;
                } else {
                    break;
                }
            }
        }
        if !starts(k) {
            continue;
        }
        // Indicated hydrogen: a locant ("2", "4a", "1′", "8′a", "2¹") right before "H".
        let e = number(k);
        if e > k && c.get(e) == Some(&'H') && c.get(e + 1).is_none_or(|x| matches!(x, '-' | ',' | ')' | ' ' | ']' | '\n')) {
            out.push(e);
        }
        // Heteroatom locants: "N-", "N,N′-", "N¹-", "S-acid", "O-methyl", "Se-".
        for el in ["Se", "Te", "As", "Sb", "Bi", "Si", "Ge", "N", "O", "S", "P", "B", "C"] {
            let w: Vec<char> = el.chars().collect();
            if c[k..].starts_with(&w) {
                let e = primes(k + w.len());
                if e < n && matches!(c[e], '-' | ',') && (c[e] == '-' || c.get(e + 1).is_some_and(|x| x.is_ascii_uppercase() || x.is_ascii_digit())) {
                    out.extend(k..k + w.len());
                }
                break;
            }
        }
        // "tert-", "sec-", "cis-", "trans-", "rac-", "rel-", and the Russian "трет-", "втор-", "цис-", "транс-".
        for w in ["tert", "sec", "cis", "trans", "rac", "rel", "трет", "втор", "цис", "транс"] {
            let w: Vec<char> = w.chars().collect();
            if c[k..].starts_with(&w) && c.get(k + w.len()) == Some(&'-') {
                out.extend(k..k + w.len());
            }
        }
        // "NNO-azoxy", "ONN-azoxy".
        for w in ["NNO-azoxy", "ONN-azoxy"] {
            let w: Vec<char> = w.chars().collect();
            if c[k..].starts_with(&w) {
                out.extend(k..k + 3);
            }
        }
    }
    // Stereodescriptors: "(2R,3S)-", "(E)-", "(1R,2E)-", "(RS)", and in square brackets where a
    // number holds round ones: "[3(3′)E]-", "[1(1′)E,4s,4′s]-". The letters only, not the "a" of
    // "3aR"; the Greek letters stay upright.
    for k in 0..n {
        let close = match c[k] {
            '(' => ')',
            '[' => ']',
            _ => continue,
        };
        let (mut e, mut found, mut double) = (k + 1, Vec::new(), false);
        let whole = loop {
            let at = e;
            e = number(e);
            if e > at && c.get(e) == Some(&'(') {
                let other = number(e + 1);
                if other == e + 1 || c.get(other) != Some(&')') {
                    break false;
                }
                (e, double) = (other + 1, true);
            }
            let word: String = c[e.min(n)..].iter().take_while(|x| x.is_alphabetic()).collect();
            let known = matches!(word.as_str(), "R" | "S" | "E" | "Z" | "RS" | "SR" | "r" | "s" | "M" | "P" | "seqCis" | "seqTrans" | "\u{39e}" | "\u{3be}");
            // (With a number: "(m)" and "(p)" are places on a ring.)
            if !known && !(matches!(word.as_str(), "m" | "p") && e > at) {
                break false;
            }
            let len = word.chars().count();
            if word.is_ascii() {
                found.extend(e..e + len);
            }
            e += len;
            match c.get(e) {
                Some(',') => e += 1,
                Some(&x) if x == close => break c.get(e + 1).is_none_or(|x| matches!(x, '-' | ' ' | ')' | ']')),
                _ => break false,
            }
        };
        if whole && (close == ')' || double) {
            out.extend(found);
        }
    }
    // Fusion letters: "[b]", "[1,2-a]", "[2,1-c:1′,2′-f]", "[de]", after a ring prefix.
    let mut k = 0;
    while k < n {
        if c[k] == '[' && k > 0 && c[k - 1].is_alphabetic() {
            if let Some(len) = c[k + 1..].iter().position(|&x| x == ']') {
                let inner = &c[k + 1..k + 1 + len];
                let letters_ok = inner.iter().all(|x| x.is_ascii_digit() || x.is_ascii_lowercase() || matches!(x, ',' | '-' | ':' | '′' | '″' | '\''));
                // ("[3,4,5,6,7-defg]": a longer run is one side after the other.)
                let runs_ok = inner.split(|x| !x.is_ascii_lowercase()).all(|r| r.len() <= 3 || r.windows(2).all(|w| w[1] as u32 == w[0] as u32 + 1)) && inner.iter().any(|x| x.is_ascii_lowercase());
                if letters_ok && runs_ok {
                    for j in k + 1..k + 1 + len {
                        if c[j].is_ascii_lowercase() {
                            out.push(j);
                        }
                    }
                }
            }
        }
        k += 1;
    }
    out.sort_unstable();
    out.dedup();
    out
}

/// Both names of a structure: the systematic (IUPAC) name, always worked out from the
/// structure, and the trivial name when it is a well-known compound ("2-acetoxybenzoic acid",
/// "aspirin"). Either may be missing.
pub fn structure_names(d: &Doc) -> (Option<String>, Option<String>) {
    // The finished name elides the "a" of a multiplying prefix before a suffix that begins
    // with "a" or "o": "tetrone", "hexol", "tetramine" (P-16.7.1 c).
    let (iupac, usual) = structure_names_whole(d);
    if iupac.is_none() && !crate::smallacids::off() {
        // (A salt or a group the newer rules for acids and their esters have no words for keeps
        // the name it had: "sodium dimethoxyarsanolate".)
        let former = crate::smallacids::without(|| structure_names_whole(d));
        if former.0.is_some() {
            return (former.0.map(|n| crate::iupac::elide_suffix_a(&n)), usual.or(former.1));
        }
    }
    (iupac.map(|n| crate::iupac::elide_suffix_a(&n)), usual)
}

fn structure_names_whole(d: &Doc) -> (Option<String>, Option<String>) {
    if d.atoms.is_empty() || overbonded(d) {
        return (None, None);
    }
    // A group at an unstated place of a ring: "chlorobenzoic acid".
    if crate::variable::any(d) {
        return (crate::variable::structure_name(d, 0, &|x| structure_names(x).0), None);
    }
    // The words "or enantiomer" or "and enantiomer" beside the drawing: "rel-" or "rac-" before
    // the name of the enantiomer that has R at its first centre (P-93.1.2.1, P-93.1.3).
    if let Some(kind) = d.captions.iter().find_map(|c| crate::relative::kind_of_words(&c.text)) {
        let mut plain = d.clone();
        plain.captions.retain(|c| crate::relative::kind_of_words(&c.text).is_none());
        return match crate::relative::cited(&plain, &|x| structure_names(x).0) {
            // (An amino acid keeps a usual name: "DL-alanine".)
            Some((_, n)) => (Some(format!("{}-{}", kind.prefix(), n)), structure_names(&plain).1.and_then(|t| crate::aminoacid::usual_with_words(&t, kind).or_else(|| crate::carbohydrate::usual_with_words(&t, kind)))),
            None => structure_names(&plain),
        };
    }
    // Hydrogen atoms drawn out ("N/[H]") are the implicit ones; deuterium stays.
    if let Some(d2) = without_drawn_h(d) {
        return structure_names(&d2);
    }
    // Those written on tin, lead, antimony or bismuth fill its usual bonding number unsaid.
    if let Some(d2) = crate::formats::usual_h_unsaid(d) {
        return structure_names(&d2);
    }
    // A nitro group drawn with two double bonds is the same group.
    if let Some(d2) = five_bonded_nitrogen(d) {
        return structure_names(&d2);
    }
    // So are P⁺–O⁻ and P=O, and the ways to draw an isocyanide.
    if let Some(d2) = usual_charges(d) {
        return structure_names(&d2);
    }
    // R₃P=CR₂ is named as R₃P⁺–C⁻R₂: "2-(trimethylphosphaniumyl)propan-2-ide".
    if let Some(d2) = crate::ylides::apart(d) {
        let names = structure_names(&d2);
        if names.0.is_some() {
            return names;
        }
    }
    // Ions or molecules drawn in the same numbers several times over: the name is that of the
    // smallest numbers, "sodium chloride" for two of each, "ethanol—pyridine (1/1)" for four.
    if let Some(d2) = one_unit(d) {
        return structure_names(&d2);
    }
    // A labelled metal or one-atom ion ("[⁶⁴Cu]copper(II) chloride", "sodium [¹³¹I]iodide"):
    // the name without the label, the nuclide put before the element's word.
    if let Some(n) = labelled_ion_name(d) {
        return (Some(n), None);
    }
    if let Some(n) = hydrogen_ion_name(d).map(str::to_string).or_else(|| one_atom_hydride(d)) {
        return (Some(n), None);
    }
    // A labelled molecule named from its formula: "(²H₂)water", "(¹³C)carbon dioxide".
    if let Some(n) = labelled_formula_name(d) {
        return (Some(n), None);
    }
    if let Some(n) = adduct_name(d) {
        return (Some(n), None);
    }
    if let Some(n) = mixture_name(d) {
        // A named mixture keeps its usual name ("citral").
        let e = formats::expand_labels(d);
        let trivial = known().iter().find(|(_, c)| c.fragments().len() > 1 && same_structure(&e, c)).map(|x| x.0.to_string());
        return (Some(n), trivial);
    }
    // Salts: ions drawn apart, or a sodium (etc.) drawn bonded to the acid's oxygen.
    if let Some(n) = crate::salts::structure_name(d) {
        // A labelled salt only by a name that says its nuclides, on the ions they are on.
        let said = || name_to_structure(&n).is_some_and(|b| crate::salts::same_labelled_salt(&b, d));
        if d.atoms.iter().all(|a| a.isotope == 0) || said() {
            // The everyday form, without the cation's multiplying prefix, is kept as the other name.
            return (Some(n), crate::salts::structure_name_common(d));
        }
    }
    // Ions that aren't a balanced salt, or ions with a neutral molecule: each part by its name.
    // A metal complex drawn beside another molecule counts too ("…—(…ylidene)gold(I) (1/1)"),
    // but not a lone metal ion (ionic ferrocenes, salts).
    let lone_metal = d.atoms.iter().enumerate().any(|(i, a)| crate::complex::is_metal(a.el) && d.neighbors(i).is_empty());
    // A salt beside a neutral molecule: "ethanol—zinc chloride (1/1)".
    if d.fragments().len() > 2 {
        if let Some(n) = salt_with_molecules(d) {
            return (Some(n), None);
        }
    }
    if d.fragments().len() > 1 && !lone_metal {
        if let Some(n) = mixture_name_with(d, true) {
            return (Some(n), None);
        }
    }
    if let Some(n) = binary_name(d) {
        // A well-known name is kept as the trivial one ("water").
        let (_, t) = structure_names_plain(d);
        return (Some(n.clone()), t.filter(|t| *t != n));
    }
    let (i, t) = structure_names_plain(d);
    // A compound with no carbon: its usual name is the IUPAC one ("phosphoric acid").
    if i.is_none() && t.is_some() && d.atoms.iter().all(|a| a.el != 6) {
        return (t, None);
    }
    if i.is_some() || t.is_some() {
        return (i, t);
    }
    // A lone anion that only the salt namer has words for ("…methanethiolate").
    if d.fragments().len() == 1 {
        if let Some(n) = crate::salts::anion_name(&formats::expand_labels(d)).filter(|n| name_to_structure(n).is_some_and(|b| same_structure(&formats::expand_labels(&b), &formats::expand_labels(d)))) {
            return (Some(n), None);
        }
    }
    // Hydroxyazanium (hydroxylammonium), NH₃OH⁺; read by the azanium reader.
    if let Ok(h) = formats::parse_smiles("O[NH3+]") {
        if same_structure(&formats::expand_labels(d), &h) {
            return (Some("hydroxyazanium".into()), None);
        }
    }
    // An oxoacid with no carbon at all, which the general namer's parent hydride needs
    // ("phosphorodichloridic acid").
    if let Some(n) = crate::iupac::inorganic_anhydride_name(d) {
        return (Some(n), None);
    }
    if let Some(n) = crate::iupac::inorganic_oxoacid_name(d) {
        return (Some(crate::smallacids::retained(&n, &|x| x.to_string()).unwrap_or(n)), None);
    }
    if let Some(n) = crate::iupac::bare_onium_name(d) {
        return (Some(n), None);
    }
    // Oxides, halides and other inorganic molecules, by their formula ("V2O5").
    (inorganic_name(d), None)
}

/// A metal complex whose ligands carry ferrocenyl groups, drawn as Fe²⁺ and two
/// cyclopentadienide rings each: the complex named with the substituted rings as ferrocenyl,
/// "bis{1-(ferrocenylmethyl)-3-…-1,3-dihydro-2H-imidazol-2-ylidene}chloridogold(I)".
fn ferrocenyl_complex(d: &Doc) -> Option<String> {
    let frags = d.fragments();
    let fe: Vec<usize> = (0..frags.len()).filter(|&k| frags[k].len() == 1 && d.atoms[frags[k][0]].el == 26 && d.atoms[frags[k][0]].charge == 2).collect();
    if fe.is_empty() {
        return None;
    }
    let cp = |f: &Vec<usize>| f.len() == 5 && f.iter().all(|&i| d.atoms[i].el == 6) && f.iter().map(|&i| d.atoms[i].charge as i32).sum::<i32>() == -1;
    let others: Vec<&Vec<usize>> = frags.iter().enumerate().filter(|(k, _)| !fe.contains(k)).map(|x| x.1).collect();
    let plain = others.iter().filter(|f| cp(f)).count();
    let rest: Vec<&&Vec<usize>> = others.iter().filter(|f| !cp(f)).collect();
    let [main] = rest[..] else { return None };
    if plain != fe.len() || !main.iter().any(|&i| crate::complex::is_metal(d.atoms[i].el)) {
        return None;
    }
    let part = d.extract(&crate::doc::Selection { atoms: main.iter().copied().collect(), ..Default::default() });
    // As many substituted rings as irons.
    let rings = chem::sssr(&part).into_iter().filter(|r| r.len() == 5 && r.iter().all(|&i| part.atoms[i].el == 6) && r.iter().any(|&i| part.atoms[i].charge == -1)).count();
    if rings != fe.len() {
        return None;
    }
    let name = crate::iupac::with_ferrocene(|| crate::complex::complex_name(&part))?;
    if !name.contains("ferrocen") {
        return None;
    }
    let back = name_to_structure(&name)?;
    same_structure(&formats::expand_labels(&back), &formats::expand_labels(d)).then_some(name)
}

fn structure_names_plain(d: &Doc) -> (Option<String>, Option<String>) {
    if let Some(n) = ferrocenyl_complex(d) {
        return (Some(n), None);
    }
    // Metal complexes: additive names (before labels such as "NH3" lose their hydrogens).
    let complex = crate::complex::has_metal(d).then(|| crate::complex::complex_name(d));
    let d = formats::expand_labels(d);
    if let Some(n) = ionic_ferrocene(&d) {
        return (Some(n), None);
    }
    if d.fragments().len() != 1 {
        return (None, None);
    }
    let n = d.atoms.len();
    let formula = chem::atoms_formula(&d, &(0..n).collect::<Vec<_>>());
    let iupac = match complex {
        Some(c) => c,
        None => systematic(&d),
    };
    // "cinnamic acid" is the E acid only: a drawn Z acid doesn't get that name; "maleic acid"
    // and "fumaric acid" are told apart this way.
    let trivial = known()
        .iter()
        .find(|(name, c)| c.atoms.len() == n && chem::atoms_formula(c, &(0..n).collect::<Vec<_>>()) == formula && same_structure(&d, c) && isotopes_of(&d) == isotopes_of(c) && same_geometry(name, || iupac.clone()))
        .map(|(name, _)| name.to_string());
    // An amino acid drawn with its configuration: "L-alanine" (P-103.1.3).
    let trivial = trivial.and_then(|t| crate::aminoacid::usual(&d, t));
    // A monosaccharide drawn with its configuration: "D-glucose", "β-D-glucopyranose" (P-102).
    let trivial = crate::carbohydrate::usual(&d, iupac.as_deref(), trivial);
    let trivial = trivial.or_else(|| (iupac.as_deref() == Some(crate::complex::FERROCENE)).then(|| "ferrocene".to_string()));
    // A trivial name that is the systematic name itself ("benzene", "naphthalene") is shown once.
    let trivial = trivial.filter(|t| iupac.as_deref().is_none_or(|i| !i.eq_ignore_ascii_case(t)));
    (iupac, trivial)
}

/// The systematic name. The simpler hydrocarbon namer doesn't know isotope labels, so it
/// isn't asked about a labelled structure (no name is better than one without the label).
fn systematic(d: &Doc) -> Option<String> {
    // A delocalized radical or ion is drawn with the conjugated bonds dashed, the centre
    // belonging to no one place of the ring or chain: it is named through its localized form,
    // with the locants dropped (P-76). A structure drawn with its double bonds and its centre
    // each in a place of their own is a localized one and keeps its locants.
    if let Some(k) = crate::iupac::delocalized_kekule(d) {
        if let Some(name) = systematic_full(&k) {
            return Some(crate::iupac::delocalized_name(&k, &name).unwrap_or(name));
        }
    }
    // Where no localized form fits such a drawing it has no name here: read as the single bonds
    // they are drawn as, its dashed bonds would make it a saturated compound.
    if crate::iupac::is_delocalized_drawing(d) {
        return None;
    }
    systematic_full(d)
}

fn systematic_full(d: &Doc) -> Option<String> {
    // A thio acid's anion drawn alone, the charge on its sulfur or on the oxygen beside C=S
    // (the same anion drawn the other way): "ethanethioate", as in its salts (P-65.6.2.1).
    let thio_anion = || {
        let heavy = |e: u8| matches!(e, 16 | 34 | 52);
        let chalc = |e: u8| e == 8 || heavy(e);
        let lone = d.fragments().len() == 1 && d.atoms.iter().filter(|a| a.charge != 0).count() == 1;
        let at_acid = (0..d.atoms.len()).any(|i| {
            d.atoms[i].charge == -1
                && chalc(d.atoms[i].el)
                && d.neighbors(i).iter().any(|&c| d.atoms[c].el == 6 && d.bonds.iter().any(|b| b.order == 2 && (b.a == c || b.b == c) && chalc(d.atoms[b.other(c)].el) && (heavy(d.atoms[i].el) || heavy(d.atoms[b.other(c)].el))))
        });
        (lone && at_acid).then(|| crate::salts::anion_name(d)).flatten().filter(|n| ["thioate", "selenoate", "telluroate"].iter().any(|e| n.ends_with(e)) && !n.contains(' '))
    };
    thio_anion()
        .or_else(|| crate::iupac::structure_to_name(d))
        .or_else(|| if d.atoms.iter().any(|a| a.isotope != 0) { None } else { hydrocarbon_name(d) })
        // A zwitterion drawn in a form the namer has no words for: one of its other forms.
        // A double bond that this form has and the drawing has not was drawn as a single
        // bond, which states no configuration: it is of open configuration there.
        .or_else(|| {
            anion_shifts(d, 40).into_iter().find_map(|mut f| {
                let new: Vec<usize> = (0..f.bonds.len()).filter(|&i| f.bonds[i].order == 2 && d.bonds[i].order != 2).collect();
                crate::cip::mark_undefined(&mut f, &new);
                crate::iupac::structure_to_name(&f)
            })
        })
}

/// The two names as one line: "2-acetoxybenzoic acid (aspirin)".
pub fn both_names(iupac: Option<&str>, trivial: Option<&str>) -> Option<String> {
    match (iupac, trivial) {
        (Some(i), Some(t)) => Some(format!("{} ({})", i, t)),
        (Some(i), None) => Some(i.to_string()),
        (None, Some(t)) => Some(t.to_string()),
        (None, None) => None,
    }
}

/// The built-in structures, read once: (name, structure). Later names for the same
/// structure (aliases) are skipped so the first, usual name is the one given.
/// Usual names that are read but never given for a drawn structure, which gets its IUPAC
/// name only.
const READ_ONLY: &[&str] = &["arachidonic acid", "eicosapentaenoic acid", "docosahexaenoic acid"];

fn known() -> &'static [(&'static str, Doc)] {
    static KNOWN: std::sync::OnceLock<Vec<(&'static str, Doc)>> = std::sync::OnceLock::new();
    KNOWN.get_or_init(|| {
        let mut seen: HashSet<&'static str> = HashSet::new();
        let mut out = Vec::new();
        for (name, smi) in all_names().chain(crate::aminoacid::NAMES.iter()) {
            if READ_ONLY.contains(name) || !seen.insert(smi) {
                continue;
            }
            if let Ok(d) = formats::parse_smiles(smi) {
                out.push((*name, formats::expand_labels(&d)));
            }
        }
        out
    })
}

/// Saturated hydrocarbons: alkanes with alkyl branches, or a single carbon ring with alkyl groups.
fn hydrocarbon_name(d: &Doc) -> Option<String> {
    if d.atoms.iter().any(|a| a.el != 6 || a.charge != 0 || a.label.is_some() || a.radical != 0) {
        return None;
    }
    if d.bonds.iter().any(|b| b.order != 1) {
        return None;
    }
    let adj: Vec<Vec<usize>> = (0..d.atoms.len()).map(|i| d.neighbors(i)).collect();
    let rings = chem::sssr(d);
    match rings.len() {
        0 => {
            let best = longest_chain_choice(&adj, None)?;
            let (chain, subs) = best;
            Some(assemble(&subs, &format!("{}ane", ALK.get(chain.len())?)))
        }
        1 => {
            let ring = &rings[0];
            let n = ring.len();
            if n < 3 || n > 20 {
                return None;
            }
            let ring_set: HashSet<usize> = ring.iter().copied().collect();
            // Substituents on ring atoms.
            let mut best: Option<(Vec<usize>, Vec<(usize, String)>)> = None;
            for start in 0..n {
                for dir in [1isize, -1] {
                    let mut subs = Vec::new();
                    for k in 0..n {
                        let idx = ((start as isize + dir * k as isize).rem_euclid(n as isize)) as usize;
                        let atom = ring[idx];
                        for &nb in &adj[atom] {
                            if !ring_set.contains(&nb) {
                                subs.push((k + 1, substituent_name(&adj, nb, atom)?));
                            }
                        }
                    }
                    let mut locs: Vec<usize> = subs.iter().map(|s| s.0).collect();
                    locs.sort();
                    let better = match &best {
                        None => true,
                        Some((bl, bs)) => locs < *bl || (locs == *bl && first_alpha_locant(&subs) < first_alpha_locant(bs)),
                    };
                    if better {
                        best = Some((locs, subs));
                    }
                }
            }
            let (_, subs) = best?;
            let parent = format!("cyclo{}ane", ALK.get(n)?);
            if subs.len() == 1 {
                return Some(format!("{}{}", subs[0].1, parent));
            }
            Some(assemble(&subs, &parent))
        }
        _ => None,
    }
}

fn first_alpha_locant(subs: &[(usize, String)]) -> usize {
    let mut s: Vec<&(usize, String)> = subs.iter().collect();
    s.sort_by(|a, b| crate::iupac::alpha_cmp(&a.1, &b.1));
    s.first().map(|x| x.0).unwrap_or(0)
}

/// Longest chain in a tree; picks the one with most substituents, then lowest locants.
fn longest_chain_choice(adj: &[Vec<usize>], from: Option<usize>) -> Option<(Vec<usize>, Vec<(usize, String)>)> {
    let n = adj.len();
    let leaves: Vec<usize> = (0..n).filter(|&i| adj[i].len() <= 1).collect();
    let mut paths: Vec<Vec<usize>> = Vec::new();
    for &s in &leaves {
        // BFS for parents, then paths to all other leaves.
        let mut prev = vec![usize::MAX; n];
        let mut seen = vec![false; n];
        let mut q = std::collections::VecDeque::from([s]);
        seen[s] = true;
        while let Some(u) = q.pop_front() {
            for &v in &adj[u] {
                if !seen[v] {
                    seen[v] = true;
                    prev[v] = u;
                    q.push_back(v);
                }
            }
        }
        for &t in &leaves {
            let mut p = vec![t];
            let mut c = t;
            while c != s {
                c = prev[c];
                if c == usize::MAX {
                    break;
                }
                p.push(c);
            }
            p.reverse();
            paths.push(p);
        }
    }
    if n == 1 {
        paths.push(vec![0]);
    }
    let _ = from;
    let maxlen = paths.iter().map(|p| p.len()).max()?;
    let mut best: Option<(usize, Vec<usize>, Vec<usize>, Vec<(usize, String)>)> = None;
    for p in paths.into_iter().filter(|p| p.len() == maxlen) {
        let set: HashSet<usize> = p.iter().copied().collect();
        let mut subs = Vec::new();
        for (k, &a) in p.iter().enumerate() {
            for &nb in &adj[a] {
                if !set.contains(&nb) {
                    subs.push((k + 1, substituent_name(adj, nb, a)?));
                }
            }
        }
        let mut locs: Vec<usize> = subs.iter().map(|s| s.0).collect();
        locs.sort();
        let better = match &best {
            None => true,
            Some((cnt, bl, _, bs)) => subs.len() > *cnt || (subs.len() == *cnt && (locs < *bl || (locs == *bl && first_alpha_locant(&subs) < first_alpha_locant(bs)))),
        };
        if better {
            best = Some((subs.len(), locs, p, subs));
        }
    }
    best.map(|(_, _, p, s)| (p, s))
}

/// Alkyl group name for the branch starting at `start` (attached to `parent`).
fn substituent_name(adj: &[Vec<usize>], start: usize, parent: usize) -> Option<String> {
    // Collect the branch.
    let mut branch = vec![start];
    let mut seen: HashSet<usize> = HashSet::from([start, parent]);
    let mut k = 0;
    while k < branch.len() {
        let u = branch[k];
        for &v in &adj[u] {
            if seen.insert(v) {
                branch.push(v);
            }
        }
        k += 1;
    }
    let size = branch.len();
    let deg = |i: usize| adj[i].iter().filter(|&&x| x != parent || i != start).filter(|&&x| branch.contains(&x)).count();
    // Branched groups by the 2013 rules (P-29.6): "tert-butyl" is kept; isopropyl, sec-butyl
    // and isobutyl are "propan-2-yl", "butan-2-yl" and "2-methylpropyl".
    let start_deg = deg(start);
    if size == 3 && start_deg == 2 {
        return Some("(propan-2-yl)".into());
    }
    if size == 4 && start_deg == 3 {
        return Some("tert-butyl".into());
    }
    if size == 4 && start_deg == 2 {
        let others: Vec<usize> = adj[start].iter().copied().filter(|&x| x != parent).collect();
        if others.iter().any(|&o| adj[o].len() == 2) {
            return Some("(butan-2-yl)".into());
        }
    }
    if size == 4 && start_deg == 1 {
        let next = *adj[start].iter().find(|&&x| x != parent)?;
        if adj[next].len() == 3 {
            return Some("(2-methylpropyl)".into());
        }
    }
    // Longest chain from the attachment point.
    let mut best_path = vec![start];
    let mut stack = vec![(start, vec![start])];
    while let Some((u, path)) = stack.pop() {
        if path.len() > best_path.len() {
            best_path = path.clone();
        }
        for &v in &adj[u] {
            if v != parent && !path.contains(&v) && branch.contains(&v) {
                let mut np = path.clone();
                np.push(v);
                stack.push((v, np));
            }
        }
    }
    let set: HashSet<usize> = best_path.iter().copied().collect();
    let mut subs = Vec::new();
    for (k, &a) in best_path.iter().enumerate() {
        for &nb in &adj[a] {
            if nb != parent && !set.contains(&nb) {
                subs.push((k + 1, substituent_name(adj, nb, a)?));
            }
        }
    }
    let base = format!("{}yl", ALK.get(best_path.len())?);
    if subs.is_empty() {
        Some(base)
    } else {
        Some(format!("({})", assemble(&subs, &base)))
    }
}

fn assemble(subs: &[(usize, String)], parent: &str) -> String {
    if subs.is_empty() {
        return parent.to_string();
    }
    let mut groups: Vec<(String, Vec<usize>)> = Vec::new();
    for (l, n) in subs {
        match groups.iter_mut().find(|g| g.0 == *n) {
            Some(g) => g.1.push(*l),
            None => groups.push((n.clone(), vec![*l])),
        }
    }
    groups.sort_by(|a, b| crate::iupac::alpha_cmp(&a.0, &b.0));
    let parts: Vec<String> = groups
        .into_iter()
        .map(|(n, mut l)| {
            l.sort();
            let locs: Vec<String> = l.iter().map(|x| x.to_string()).collect();
            format!("{}-{}{}", locs.join(","), MULT.get(l.len()).copied().unwrap_or(""), n)
        })
        .collect();
    let mut s = parts.join("-");
    let first = parent.chars().next().unwrap_or('a');
    if s.ends_with(')') || !first.is_alphabetic() {
        s.push_str(parent);
    } else {
        s.push_str(parent);
    }
    s
}
