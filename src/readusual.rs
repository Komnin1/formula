//! Usual names of acids, rings, solvents and reagents, and of classes of compounds, for the
//! names a person types (`readmore::read`). Each entry gives the systematic name the reader
//! takes, so that what is drawn follows the same rules as everything else; compounds made of
//! ions or of two molecules are given by their parts.
//!
//! Acids whose usual name says a configuration (oleic, elaidic, cinnamic, ferulic, ricinoleic
//! …, P-65.1.1.2) keep it in their esters, salts, amides and acyl groups.

use crate::doc::Doc;
use crate::formats;
use crate::readmore::{certain, descriptors, is_locant, joined, lead, parts, set_before, single, words, Part, Reader};

/// Acids by the stem of their usual names, with the systematic name of the acid. The last
/// column says what may stand before it: 'c' a carbon chain that takes groups at any of its
/// numbers but those of a double bond, 'n' nothing but a group on the nitrogen of its amide.
const ACIDS: &[(&str, &str, char)] = &[
    ("capro", "hexanoic acid", 'c'),
    ("enanth", "heptanoic acid", 'c'),
    ("capryl", "octanoic acid", 'c'),
    ("pelargon", "nonanoic acid", 'c'),
    ("capr", "decanoic acid", 'c'),
    ("laur", "dodecanoic acid", 'c'),
    ("myrist", "tetradecanoic acid", 'c'),
    ("palmit", "hexadecanoic acid", 'c'),
    ("margar", "heptadecanoic acid", 'c'),
    ("stear", "octadecanoic acid", 'c'),
    ("arachid", "icosanoic acid", 'c'),
    ("behen", "docosanoic acid", 'c'),
    ("lignocer", "tetracosanoic acid", 'c'),
    ("cerot", "hexacosanoic acid", 'c'),
    ("myristole", "(9Z)-tetradec-9-enoic acid", 'c'),
    ("palmitole", "(9Z)-hexadec-9-enoic acid", 'c'),
    ("ole", "(9Z)-octadec-9-enoic acid", 'c'),
    ("elaid", "(9E)-octadec-9-enoic acid", 'c'),
    ("petrosel", "(6Z)-octadec-6-enoic acid", 'c'),
    ("petroselin", "(6Z)-octadec-6-enoic acid", 'c'),
    ("vaccen", "(11E)-octadec-11-enoic acid", 'c'),
    ("gondo", "(11Z)-icos-11-enoic acid", 'c'),
    ("eruc", "(13Z)-docos-13-enoic acid", 'c'),
    ("brassid", "(13E)-docos-13-enoic acid", 'c'),
    ("nervon", "(15Z)-tetracos-15-enoic acid", 'c'),
    ("linole", "(9Z,12Z)-octadeca-9,12-dienoic acid", 'c'),
    ("linolelaid", "(9E,12E)-octadeca-9,12-dienoic acid", 'c'),
    ("linolen", "(9Z,12Z,15Z)-octadeca-9,12,15-trienoic acid", 'c'),
    ("α-linolen", "(9Z,12Z,15Z)-octadeca-9,12,15-trienoic acid", 'n'),
    ("γ-linolen", "(6Z,9Z,12Z)-octadeca-6,9,12-trienoic acid", 'n'),
    ("arachidon", "(5Z,8Z,11Z,14Z)-icosa-5,8,11,14-tetraenoic acid", 'c'),
    ("ricinole", "(9Z,12R)-12-hydroxyoctadec-9-enoic acid", 'n'),
    ("ricinelaid", "(9E,12R)-12-hydroxyoctadec-9-enoic acid", 'n'),
    ("undecylen", "undec-10-enoic acid", 'c'),
    ("croton", "(2E)-but-2-enoic acid", 'c'),
    ("isocroton", "(2Z)-but-2-enoic acid", 'c'),
    ("tigl", "(2E)-2-methylbut-2-enoic acid", 'n'),
    ("angel", "(2Z)-2-methylbut-2-enoic acid", 'n'),
    ("sorb", "(2E,4E)-hexa-2,4-dienoic acid", 'c'),
    ("geran", "(2E)-3,7-dimethylocta-2,6-dienoic acid", 'n'),
    ("senecio", "3-methylbut-2-enoic acid", 'n'),
    ("glycol", "hydroxyacetic acid", 'n'),
    ("lact", "2-hydroxypropanoic acid", 'n'),
    ("glycer", "2,3-dihydroxypropanoic acid", 'n'),
    ("glyoxyl", "oxoacetic acid", 'n'),
    ("pyruv", "2-oxopropanoic acid", 'n'),
    ("thioglycol", "sulfanylacetic acid", 'n'),
    ("mandel", "hydroxy(phenyl)acetic acid", 'n'),
    ("benzil", "hydroxydi(phenyl)acetic acid", 'n'),
    ("trop", "3-hydroxy-2-phenylpropanoic acid", 'n'),
    ("mal", "2-hydroxybutanedioic acid", 'n'),
    ("tartar", "2,3-dihydroxybutanedioic acid", 'n'),
    ("tartr", "2,3-dihydroxybutanedioic acid", 'n'),
    ("tartron", "hydroxypropanedioic acid", 'n'),
    ("citr", "2-hydroxypropane-1,2,3-tricarboxylic acid", 'n'),
    ("itacon", "2-methylidenebutanedioic acid", 'n'),
    ("citracon", "(2Z)-2-methylbut-2-enedioic acid", 'n'),
    ("mesacon", "(2E)-2-methylbut-2-enedioic acid", 'n'),
    ("oxaloacet", "2-oxobutanedioic acid", 'n'),
    ("α-ketoglutar", "2-oxopentanedioic acid", 'n'),
    ("pimel", "heptanedioic acid", 'c'),
    ("suber", "octanedioic acid", 'c'),
    ("azela", "nonanedioic acid", 'c'),
    ("sebac", "decanedioic acid", 'c'),
    ("brassyl", "tridecanedioic acid", 'c'),
    ("gall", "3,4,5-trihydroxybenzoic acid", 'n'),
    ("protocatechu", "3,4-dihydroxybenzoic acid", 'n'),
    ("vanill", "4-hydroxy-3-methoxybenzoic acid", 'n'),
    ("isovanill", "3-hydroxy-4-methoxybenzoic acid", 'n'),
    ("syring", "4-hydroxy-3,5-dimethoxybenzoic acid", 'n'),
    ("veratr", "3,4-dimethoxybenzoic acid", 'n'),
    ("gentis", "2,5-dihydroxybenzoic acid", 'n'),
    ("β-resorcyl", "2,4-dihydroxybenzoic acid", 'n'),
    ("γ-resorcyl", "2,6-dihydroxybenzoic acid", 'n'),
    ("orsellin", "2,4-dihydroxy-6-methylbenzoic acid", 'n'),
    ("piperonyl", "1,3-benzodioxole-5-carboxylic acid", 'n'),
    ("mesito", "2,4,6-trimethylbenzoic acid", 'n'),
    ("o-anis", "2-methoxybenzoic acid", 'n'),
    ("m-anis", "3-methoxybenzoic acid", 'n'),
    ("p-anis", "4-methoxybenzoic acid", 'n'),
    ("ferul", "(2E)-3-(4-hydroxy-3-methoxyphenyl)prop-2-enoic acid", 'n'),
    ("isoferul", "(2E)-3-(3-hydroxy-4-methoxyphenyl)prop-2-enoic acid", 'n'),
    ("caffe", "(2E)-3-(3,4-dihydroxyphenyl)prop-2-enoic acid", 'n'),
    ("o-coumar", "(2E)-3-(2-hydroxyphenyl)prop-2-enoic acid", 'n'),
    ("m-coumar", "(2E)-3-(3-hydroxyphenyl)prop-2-enoic acid", 'n'),
    ("p-coumar", "(2E)-3-(4-hydroxyphenyl)prop-2-enoic acid", 'n'),
    ("4-coumar", "(2E)-3-(4-hydroxyphenyl)prop-2-enoic acid", 'n'),
    ("sinap", "(2E)-3-(4-hydroxy-3,5-dimethoxyphenyl)prop-2-enoic acid", 'n'),
    ("sinapin", "(2E)-3-(4-hydroxy-3,5-dimethoxyphenyl)prop-2-enoic acid", 'n'),
    ("trimellit", "benzene-1,2,4-tricarboxylic acid", 'n'),
    ("hemimellit", "benzene-1,2,3-tricarboxylic acid", 'n'),
    ("trimes", "benzene-1,3,5-tricarboxylic acid", 'n'),
    ("pyromellit", "benzene-1,2,4,5-tetracarboxylic acid", 'n'),
    ("mellit", "benzenehexacarboxylic acid", 'n'),
    ("homophthal", "2-(carboxymethyl)benzoic acid", 'n'),
    ("dipicolin", "pyridine-2,6-dicarboxylic acid", 'n'),
    ("quinolin", "pyridine-2,3-dicarboxylic acid", 'n'),
    ("cinchomeron", "pyridine-3,4-dicarboxylic acid", 'n'),
    ("pipecol", "piperidine-2-carboxylic acid", 'n'),
    ("pipecolin", "piperidine-2-carboxylic acid", 'n'),
    ("nipecot", "piperidine-3-carboxylic acid", 'n'),
    ("isonipecot", "piperidine-4-carboxylic acid", 'n'),
    ("orot", "2,6-dioxo-1,2,3,6-tetrahydropyrimidine-4-carboxylic acid", 'n'),
    ("thiodiglycol", "2,2'-sulfanediyldiacetic acid", 'n'),
    ("dithiodiglycol", "2,2'-disulfanediyldiacetic acid", 'n'),
    ("diglycol", "2,2'-oxydiacetic acid", 'n'),
    ("iminodiacet", "2,2'-azanediyldiacetic acid", 'n'),
    ("nitrilotriacet", "2,2',2''-nitrilotriacetic acid", 'n'),
    ("hippur", "benzamidoacetic acid", 'n'),
    ("isobutyr", "2-methylpropanoic acid", 'n'),
    ("isovaler", "3-methylbutanoic acid", 'n'),
    ("succin", "butanedioic acid", 'n'),
    ("glutar", "pentanedioic acid", 'n'),
    ("glutacon", "pent-2-enedioic acid", 'n'),
    ("mucon", "hexa-2,4-dienedioic acid", 'n'),
    ("isocitr", "1-hydroxypropane-1,2,3-tricarboxylic acid", 'n'),
    ("aconit", "prop-1-ene-1,2,3-tricarboxylic acid", 'n'),
    ("tetrol", "but-2-ynoic acid", 'n'),
    ("phenylpropiol", "3-phenylprop-2-ynoic acid", 'n'),
    ("phenylpyruv", "2-oxo-3-phenylpropanoic acid", 'n'),
    ("diphenylglycol", "hydroxydi(phenyl)acetic acid", 'n'),
    ("mevalon", "3,5-dihydroxy-3-methylpentanoic acid", 'n'),
    ("lipo", "5-(1,2-dithiolan-3-yl)pentanoic acid", 'n'),
    ("α-lipo", "5-(1,2-dithiolan-3-yl)pentanoic acid", 'n'),
    ("thioct", "5-(1,2-dithiolan-3-yl)pentanoic acid", 'n'),
    ("acetylsalicyl", "2-(acetyloxy)benzoic acid", 'n'),
    ("quinald", "quinoline-2-carboxylic acid", 'n'),
    ("quinaldin", "quinoline-2-carboxylic acid", 'n'),
    ("kynuren", "4-hydroxyquinoline-2-carboxylic acid", 'n'),
    ("chelidon", "4-oxo-4H-pyran-2,6-dicarboxylic acid", 'n'),
    ("mecon", "3-hydroxy-4-oxo-4H-pyran-2,6-dicarboxylic acid", 'n'),
    ("comen", "5-hydroxy-4-oxo-4H-pyran-2-carboxylic acid", 'n'),
    ("camphor", "1,2,2-trimethylcyclopentane-1,3-dicarboxylic acid", 'n'),
    ("chrysanthem", "2,2-dimethyl-3-(2-methylprop-1-en-1-yl)cyclopropane-1-carboxylic acid", 'n'),
    ("shikim", "(3R,4S,5R)-3,4,5-trihydroxycyclohex-1-ene-1-carboxylic acid", 'n'),
    ("quin", "(1S,3R,4S,5R)-1,3,4,5-tetrahydroxycyclohexane-1-carboxylic acid", 'n'),
    ("chlorogen", "(1S,3R,4R,5R)-3-{[(2E)-3-(3,4-dihydroxyphenyl)prop-2-enoyl]oxy}-1,4,5-trihydroxycyclohexane-1-carboxylic acid", 'n'),
    ("abiet", "(1R,4aR,4bR,10aR)-1,4a-dimethyl-7-(propan-2-yl)-1,2,3,4,4a,4b,5,6,10,10a-decahydrophenanthrene-1-carboxylic acid", 'n'),
    ("jasmon", "{(1R,2R)-3-oxo-2-[(2Z)-pent-2-en-1-yl]cyclopentyl}acetic acid", 'n'),
    ("abscis", "(2Z,4E)-5-[(1S)-1-hydroxy-2,6,6-trimethyl-4-oxocyclohex-2-en-1-yl]-3-methylpenta-2,4-dienoic acid", 'n'),
    ("glucon", "(2R,3S,4R,5R)-2,3,4,5,6-pentahydroxyhexanoic acid", 'n'),
    ("glucuron", "(2S,3S,4S,5R)-2,3,4,5-tetrahydroxy-6-oxohexanoic acid", 'n'),
    ("muc", "(2R,3S,4R,5S)-2,3,4,5-tetrahydroxyhexanedioic acid", 'n'),
    ("sacchar", "(2R,3S,4S,5S)-2,3,4,5-tetrahydroxyhexanedioic acid", 'n'),
    ("cacodyl", "dimethylarsinic acid", 'n'),
    ("metanil", "3-aminobenzene-1-sulfonic acid", 'n'),
    ("sulfanil", "4-aminobenzene-1-sulfonic acid", 'n'),
    ("naphthion", "4-aminonaphthalene-1-sulfonic acid", 'n'),
    ("p-toluenesulfin", "4-methylbenzene-1-sulfinic acid", 'n'),
    ("camphorsulfon", "(7,7-dimethyl-2-oxobicyclo[2.2.1]heptan-1-yl)methanesulfonic acid", 'n'),
    ("10-camphorsulfon", "(7,7-dimethyl-2-oxobicyclo[2.2.1]heptan-1-yl)methanesulfonic acid", 'n'),
    ("camphor-10-sulfon", "(7,7-dimethyl-2-oxobicyclo[2.2.1]heptan-1-yl)methanesulfonic acid", 'n'),
    ("pantothen", "3-[(2R)-2,4-dihydroxy-3,3-dimethylbutanamido]propanoic acid", 'n'),
];

/// Words that look like those of an acid above, with the systematic name: quinaldehyde has
/// nothing to do with quinic acid, nor muconitrile with mucic acid.
const NO_STEM: &[(&str, &str)] = &[
    ("quinaldehyde", "quinoline-2-carbaldehyde"),
    ("muconitrile", "hexa-2,4-dienedinitrile"),
    ("capronitrile", "hexanenitrile"),
];

/// Usual words of the same acids that are not made of their stem.
const ACYLS: &[(&str, &str)] = &[
    ("caproyl", "capro"),
    ("caprinoyl", "capr"),
    ("lauroyl", "laur"),
    ("myristoyl", "myrist"),
    ("palmitoleoyl", "palmitole"),
    ("elaidoyl", "elaid"),
    ("linoleoyl", "linole"),
    ("linolenoyl", "linolen"),
    ("arachidonoyl", "arachidon"),
    ("erucoyl", "eruc"),
    ("behenoyl", "behen"),
    ("undecylenoyl", "undecylen"),
    ("crotonoyl", "croton"),
    ("crotonyl", "croton"),
    ("sorboyl", "sorb"),
    ("galloyl", "gall"),
    ("feruloyl", "ferul"),
    ("caffeoyl", "caffe"),
    ("sinapoyl", "sinap"),
    ("p-coumaroyl", "p-coumar"),
    ("vanilloyl", "vanill"),
    ("veratroyl", "veratr"),
    ("p-anisoyl", "p-anis"),
    ("o-anisoyl", "o-anis"),
    ("m-anisoyl", "m-anis"),
    ("trimesoyl", "trimes"),
    ("sebacoyl", "sebac"),
    ("pimeloyl", "pimel"),
    ("suberoyl", "suber"),
    ("azelaoyl", "azela"),
    ("itaconyl", "itacon"),
    ("pyruvoyl", "pyruv"),
    ("glycoloyl", "glycol"),
    ("glyoxyloyl", "glyoxyl"),
    ("isobutyroyl", "isobutyr"),
    ("isovaleryl", "isovaler"),
    ("isovaleroyl", "isovaler"),
    ("succinoyl", "succin"),
    ("glutaroyl", "glutar"),
    ("acetylsalicyloyl", "acetylsalicyl"),
    ("camphorsulfonyl", "camphorsulfon"),
    ("10-camphorsulfonyl", "10-camphorsulfon"),
    ("camphor-10-sulfonyl", "camphor-10-sulfon"),
];

/// The other words of an acid: what "…ic acid" becomes in its anion and esters, its amide,
/// its acyl group, its nitrile and its aldehyde.
fn form(acid: &str, kind: &str) -> Option<String> {
    let turned = |ends: &[(&str, &str)]| ends.iter().find_map(|(a, b)| acid.strip_suffix(a).map(|h| format!("{h}{b}")));
    match kind {
        "ic acid" => Some(acid.to_string()),
        "ate" => acid.strip_suffix("ic acid").map(|h| format!("{h}ate")),
        // (A diacid's amide has two nitrogen atoms.)
        "amide" => turned(&[("dicarboxylic acid", "dicarboxamide"), ("tricarboxylic acid", "tricarboxamide"), ("carboxylic acid", "carboxamide"), ("benzoic acid", "benzamide"), ("acetic acid", "acetamide"), ("dioic acid", "diamide"), ("oic acid", "amide")]),
        "oyl" => turned(&[("tetracarboxylic acid", "tetracarbonyl"), ("dicarboxylic acid", "dicarbonyl"), ("tricarboxylic acid", "tricarbonyl"), ("carboxylic acid", "carbonyl"), ("acetic acid", "acetyl"), ("ic acid", "yl")]),
        "onitrile" => turned(&[("dicarboxylic acid", "dicarbonitrile"), ("carboxylic acid", "carbonitrile"), ("benzoic acid", "benzonitrile"), ("acetic acid", "acetonitrile"), ("dioic acid", "dinitrile"), ("oic acid", "enitrile")]),
        "aldehyde" => turned(&[("carboxylic acid", "carbaldehyde"), ("benzoic acid", "benzaldehyde"), ("acetic acid", "acetaldehyde"), ("oic acid", "al")]),
        _ => None,
    }
}

/// The places of the double bonds of an acid's systematic name: those the groups before it may
/// not stand on.
fn double_places(acid: &str) -> Vec<usize> {
    if !(acid.contains('-') && acid.contains("enoic") || acid.contains("ienoic") || acid.contains("traenoic")) {
        return Vec::new();
    }
    let mut out = Vec::new();
    for t in acid.split('-') {
        if t.chars().all(|c| c.is_ascii_digit() || c == ',') {
            for n in t.split(',').filter_map(|x| x.parse::<usize>().ok()) {
                out.push(n);
                out.push(n + 1);
            }
        }
    }
    out
}

/// "methyl oleate" → "methyl (9Z)-octadec-9-enoate", "triethyl citrate", "stearamide",
/// "elaidic acid", "linoleoyl chloride", "ethyl ferulate": the usual name of an acid in any of
/// its forms, as a word of the name or its end.
pub(crate) fn acids(name: &str) -> Option<String> {
    let ws = words(name);
    for (k, w) in ws.iter().enumerate() {
        // "N,N'-ethylenebis(stearamide)": the unit of a multiplied name by itself.
        if let Some((front, unit)) = w.strip_suffix(')').and_then(|t| t.rsplit_once('(')).filter(|x| x.0.ends_with("bis") && x.1.ends_with("amide") && x.1.chars().all(|c| c.is_ascii_lowercase())) {
            if let Some(new) = acids(unit) {
                let mut all = ws.clone();
                all[k] = if new.starts_with('(') { format!("{front}[{new}]") } else { format!("{front}({new})") };
                return Some(all.join(" "));
            }
        }
        let (config, bare) = descriptors(w);
        let low = bare.to_lowercase();
        if low.len() != bare.len() {
            continue;
        }
        // (Words that only look as if they were made from an acid's stem.)
        if let Some((h, new)) = NO_STEM.iter().find_map(|(w, new)| low.strip_suffix(w).map(|h| (h.len(), new))) {
            let mut all = ws.clone();
            let joint = if h > 0 && new.starts_with(|c: char| c.is_ascii_digit()) && !bare[..h].ends_with('-') { "-" } else { "" };
            all[k] = format!("{config}{}{joint}{new}", &bare[..h]);
            return Some(all.join(" "));
        }
        let mut hit: Option<(usize, String, char)> = None;
        for (stem, acid, kind) in ACIDS {
            for end in ["ic acid", "ate", "amide", "onitrile", "aldehyde", "oyl"] {
                let Some(h) = low.strip_suffix(end).and_then(|h| h.strip_suffix(stem)) else { continue };
                // (Its two acid groups have different names, of which only one would be turned.)
                if *stem == "homophthal" && !["ic acid", "ate"].contains(&end) {
                    return None;
                }
                // ("lactamide", but no "lactoyl aldehyde": a form nobody writes finds nothing.)
                if hit.as_ref().is_none_or(|x| h.len() < x.0) {
                    if let Some(f) = form(acid, end) {
                        hit = Some((h.len(), f, *kind));
                    }
                }
            }
        }
        for (word, stem) in ACYLS {
            let Some(h) = low.strip_suffix(word) else { continue };
            let (_, acid, kind) = ACIDS.iter().find(|a| a.0 == *stem)?;
            // ("caproyl" is from caproic acid, not from capric.)
            if hit.as_ref().is_none_or(|x| h.len() <= x.0) {
                hit = Some((h.len(), form(acid, "oyl")?, *kind));
            }
        }
        let Some((at, new, kind)) = hit else { continue };
        let (head, new) = if bare[..at].eq_ignore_ascii_case("meso-") && low.contains("tart") { ("", new.replacen("2,3-dihydroxybutane", "(2R,3S)-2,3-dihydroxybutane", 1)) } else { (&bare[..at], new) };
        let (letters, plain) = descriptors(&new);
        let made = if head.is_empty() {
            // (The configuration the name states itself goes before the acid's own.)
            if config.is_empty() { new.clone() } else if letters.is_empty() { format!("{config}{plain}") } else { continue }
        } else if head.starts_with('N') && new.contains("amide") && head.ends_with(|c: char| c.is_ascii_alphabetic() || c == ')') {
            let ps = parts(head)?;
            if ps.iter().any(|p| p.at.is_empty() || p.at.iter().any(|l| !l.starts_with('N'))) {
                continue;
            }
            format!("{config}{letters}{}", set_before(head, plain))
        } else if kind == 'c' {
            // "methyl 12-hydroxystearate", "ethyl 4-bromocrotonate".
            let Some(ps) = parts(head) else { continue };
            let taken = double_places(&new);
            let free = |l: &String| l.parse::<usize>().is_ok_and(|n| n > 1 && !taken.contains(&n));
            if ps.iter().any(|p| p.at.is_empty() || !p.at.iter().all(free) || certain(p).is_none()) {
                continue;
            }
            format!("{config}{letters}{}", set_before(&joined(&ps.iter().filter_map(certain).collect::<Vec<_>>()), plain))
        } else {
            continue;
        };
        if made == *w {
            continue;
        }
        let mut all = ws.clone();
        all[k] = made;
        return Some(all.join(" "));
    }
    None
}

/// The forms of cinnamic acid, whose usual name says that the double bond is E, with groups on
/// its benzene ring: "ethyl 4-nitrocinnamate" → "ethyl (2E)-3-(4-nitrophenyl)prop-2-enoate". A
/// group on the double bond (α, β) may change the letter: such a name says no configuration.
/// None where the name states one itself.
pub(crate) fn stated(name: &str) -> Option<String> {
    let low = name.to_lowercase();
    if low.len() != name.len() || !["cinnam", "croton", "coumar"].iter().any(|w| low.contains(w)) || crate::iupac::states_configuration(name) || ["cis", "trans"].iter().any(|w| low.contains(w)) {
        return None;
    }
    const FORMS: &[(&str, &str, bool)] = &[
        ("cinnamic acid", "3-({}phenyl)prop-2-enoic acid", false),
        ("cinnamate", "3-({}phenyl)prop-2-enoate", false),
        ("cinnamamide", "3-({}phenyl)prop-2-enamide", false),
        ("cinnamamido", "3-({}phenyl)prop-2-enamido", true),
        ("cinnamoyl", "3-({}phenyl)prop-2-enoyl", true),
        ("cinnamonitrile", "3-({}phenyl)prop-2-enenitrile", false),
        ("cinnamaldehyde", "3-({}phenyl)prop-2-enal", false),
        ("cinnamyl", "3-({}phenyl)prop-2-en-1-yl", true),
        ("crotonic acid", "but-2-enoic acid", false),
        ("crotonate", "but-2-enoate", false),
        ("crotonamide", "but-2-enamide", false),
        ("crotonoyl", "but-2-enoyl", true),
        ("crotonyl", "but-2-enoyl", true),
        ("crotonaldehyde", "but-2-enal", false),
        ("p-coumaric acid", "3-(4-hydroxyphenyl)prop-2-enoic acid", false),
        ("p-coumarate", "3-(4-hydroxyphenyl)prop-2-enoate", false),
        ("p-coumaroyl", "3-(4-hydroxyphenyl)prop-2-enoyl", true),
    ];
    let (k, (word, new, group)) = FORMS.iter().filter_map(|f| low.find(f.0).map(|k| (k, f))).min_by_key(|x| (x.0, std::cmp::Reverse(x.1 .0.len())))?;
    if ["cinnam", "croton", "coumar"].iter().map(|w| low.matches(w).count()).sum::<usize>() != 1 {
        return None;
    }
    let after = &low[k + word.len()..];
    // "hydrocinnamic", "isocrotonic", "cinnamylidene".
    let before = &low[..k];
    if ["hydro", "iso", "homo", "nor"].iter().any(|w| before.ends_with(w)) || ["idene", "idyne"].iter().any(|w| after.starts_with(w)) {
        return None;
    }
    // The word up to it: from the last space or the opening mark that is still open.
    let mut depth = 0i32;
    let start = before.char_indices().rev().find_map(|(i, c)| {
        match c {
            ')' | ']' | '}' => depth += 1,
            '(' | '[' | '{' => {
                if depth == 0 {
                    return Some(i + 1);
                }
                depth -= 1;
            }
            ' ' if depth == 0 => return Some(i + 1),
            _ => {}
        }
        None
    }).unwrap_or(0);
    let run = &name[start..k];
    let ring_only = |p: &Part| !p.at.is_empty() && p.at.iter().all(|l| ["2", "3", "4", "5", "6"].contains(&l.as_str()));
    let mut lead_text = String::new();
    let mut on_ring = String::new();
    if !run.is_empty() {
        let lettered = crate::readmore::numbered_letter(&format!("{run}phenyl")).and_then(|t| t.strip_suffix("phenyl").map(str::to_string));
        let run = lettered.as_deref().unwrap_or(run);
        let ps = parts(run)?;
        if new.contains("{}") {
            // The groups next to the word are the ring's; the place of an acyl group before
            // them ("1-(4-methoxycinnamoyl)…" has marks, "N-cinnamoyl…" none) goes first.
            if ps.iter().all(ring_only) && !run.ends_with('-') {
                on_ring = joined(&ps.iter().map(certain).collect::<Option<Vec<_>>>()?);
            } else if run.ends_with('-') && ps.len() == 1 && ps[0].at.is_empty() && is_locant(&ps[0].group) || (word.ends_with("amide") && ps.iter().all(|p| !p.at.is_empty() && p.at.iter().all(|l| l.starts_with('N')))) || run.strip_suffix('-').is_some_and(is_locant) {
                lead_text = run.to_string();
            } else {
                return None;
            }
        } else if word.ends_with("amide") && ps.iter().all(|p| !p.at.is_empty() && p.at.iter().all(|l| l.starts_with('N'))) || run.strip_suffix('-').is_some_and(is_locant) {
            lead_text = run.to_string();
        } else if ps.iter().all(|p| !p.at.is_empty() && p.at.iter().all(|l| l == "4")) && word.starts_with("croton") {
            on_ring = joined(&ps.iter().map(certain).collect::<Option<Vec<_>>>()?);
        } else {
            return None;
        }
    }
    let body = if new.contains("{}") { new.replace("{}", &on_ring) } else { format!("{on_ring}{new}") };
    let ended = after.is_empty() || after.starts_with([' ', ')', ']', '}']);
    let made = if *group && !(lead_text.is_empty() && ended) { format!("{lead_text}[(2E)-{body}]") } else if lead_text.is_empty() { format!("(2E)-{body}") } else { format!("(2E)-{}", set_before(&lead_text, &body)) };
    Some(format!("{}{made}{}", &name[..start], &name[k + word.len()..]))
}

/// Whole names in common use and what the reader calls them; with "smi:" the compound itself.
/// They are found alone, before the words of a salt or a hydrate, and before "imine", "oxide"
/// and other class words the reader puts after a name.
const WHOLE: &[(&str, &str)] = &[
    // Reagents with iodine of a higher bonding number.
    ("dess-martin periodinane", "1,1,1-tris(acetyloxy)-1λ⁵,2-benziodoxol-3(1H)-one"),
    ("dess–martin periodinane", "1,1,1-tris(acetyloxy)-1λ⁵,2-benziodoxol-3(1H)-one"),
    ("1,1,1-triacetoxy-1,1-dihydro-1,2-benziodoxol-3(1h)-one", "1,1,1-tris(acetyloxy)-1λ⁵,2-benziodoxol-3(1H)-one"),
    ("1,1,1-tris(acetyloxy)-1,1-dihydro-1,2-benziodoxol-3-(1h)-one", "1,1,1-tris(acetyloxy)-1λ⁵,2-benziodoxol-3(1H)-one"),
    ("1,1,1-tris(acetyloxy)-1,1-dihydro-1,2-benziodoxol-3(1h)-one", "1,1,1-tris(acetyloxy)-1λ⁵,2-benziodoxol-3(1H)-one"),
    ("iodobenzene diacetate", "bis(acetyloxy)(phenyl)-λ³-iodane"),
    ("iodobenzene dichloride", "dichloro(phenyl)-λ³-iodane"),
    ("iodobenzene bis(trifluoroacetate)", "phenylbis[(trifluoroacetyl)oxy]-λ³-iodane"),
    ("iodomesitylene diacetate", "bis(acetyloxy)(2,4,6-trimethylphenyl)-λ³-iodane"),
    ("4-iodotoluene dichloride", "dichloro(4-methylphenyl)-λ³-iodane"),
    ("4-iodotoluene difluoride", "difluoro(4-methylphenyl)-λ³-iodane"),
    ("p-iodotoluene difluoride", "difluoro(4-methylphenyl)-λ³-iodane"),
    ("3,3-dimethyl-1-(trifluoromethyl)-1,2-benziodoxole", "3,3-dimethyl-1-(trifluoromethyl)-1,3-dihydro-1λ³,2-benziodoxole"),
    ("vilsmeier reagent", "N-(chloromethylidene)-N-methylmethanaminium chloride"),
    ("vilsmeier-haack reagent", "N-(chloromethylidene)-N-methylmethanaminium chloride"),
    ("n-fluorobenzenesulfonimide", "N-(benzenesulfonyl)-N-fluorobenzenesulfonamide"),
    ("nfsi", "N-(benzenesulfonyl)-N-fluorobenzenesulfonamide"),
    ("dichloramine-t", "N,N-dichloro-4-methylbenzenesulfonamide"),
    ("dichloramine t", "N,N-dichloro-4-methylbenzenesulfonamide"),
    ("benzylideneacetophenone", "1,3-diphenylprop-2-en-1-one"),
    ("tetramethyltetrazene", "1,1,4,4-tetramethyltetraaz-2-ene"),
    // Acids of nitrogen, sulfur, silicon and phosphorus and their kin.
    ("oxalyl bromide", "smi:O=C(Br)C(=O)Br"),
    ("oxalyl fluoride", "smi:O=C(F)C(=O)F"),
    ("isothiocyanic acid", "smi:N=C=S"),
    ("hydrogen thiocyanate", "thiocyanic acid"),
    ("thiocyanogen", "smi:N#CSSC#N"),
    ("dithiocyanogen", "smi:N#CSSC#N"),
    ("bisphenol a dicyanate", "smi:N#COc1ccc(cc1)C(C)(C)c1ccc(OC#N)cc1"),
    ("silicon tetraacetate", "silanetetrayl tetraacetate"),
    ("boron triacetate", "smi:CC(=O)OB(OC(C)=O)OC(C)=O"),
    ("triacetoxyborane", "smi:CC(=O)OB(OC(C)=O)OC(C)=O"),
    ("triacetyl borate", "smi:CC(=O)OB(OC(C)=O)OC(C)=O"),
    ("2-butanone peroxide", "smi:CCC(C)(OO)OOC(C)(CC)OO"),
    ("methyl ethyl ketone peroxide", "smi:CCC(C)(OO)OOC(C)(CC)OO"),
    ("monoperoxyphthalic acid", "2-carbonoperoxoylbenzoic acid"),
    ("diperoxyphthalic acid", "benzene-1,2-dicarboperoxoic acid"),
    ("magnesium monoperoxyphthalate", "smi:[Mg+2].OOC(=O)c1ccccc1C(=O)[O-].OOC(=O)c1ccccc1C(=O)[O-]"),
    ("monoperoxysuccinic acid", "4-hydroperoxy-4-oxobutanoic acid"),
    ("perpropionic acid", "propaneperoxoic acid"),
    ("potassium peroxymonosulfate", "smi:[K+].OOS(=O)(=O)[O-]"),
    ("isosorbide", "1,4:3,6-dianhydro-D-glucitol"),
    ("isomannide", "1,4:3,6-dianhydro-D-mannitol"),
    ("isosorbide mononitrate", "(3R,3aS,6S,6aR)-6-hydroxyhexahydrofuro[3,2-b]furan-3-yl nitrate"),
    ("isosorbide 5-mononitrate", "(3R,3aS,6S,6aR)-6-hydroxyhexahydrofuro[3,2-b]furan-3-yl nitrate"),
    ("isosorbide 2-mononitrate", "(3S,3aS,6R,6aR)-6-hydroxyhexahydrofuro[3,2-b]furan-3-yl nitrate"),
    ("peroxysulfuric acid", "sulfuroperoxoic acid"),
    ("peroxomonosulfuric acid", "sulfuroperoxoic acid"),
    ("permonosulfuric acid", "sulfuroperoxoic acid"),
    ("peroxodisulfuric acid", "2-peroxydisulfuric acid"),
    ("peroxymonophosphoric acid", "phosphoroperoxoic acid"),
    ("peroxomonophosphoric acid", "phosphoroperoxoic acid"),
    ("peroxodiphosphoric acid", "2-peroxydiphosphoric acid"),
    ("acetyl peroxynitrate", "acetic nitric peroxyanhydride"),
    ("peroxyacetyl nitrate", "acetic nitric peroxyanhydride"),
    ("peroxybenzoyl nitrate", "benzoic nitric peroxyanhydride"),
    ("biurea", "hydrazine-1,2-dicarboxamide"),
    ("hydrazodicarbonamide", "hydrazine-1,2-dicarboxamide"),
    ("dithiobiuret", "smi:NC(=S)NC(N)=S"),
    ("guanylurea", "N-carbamimidoylurea"),
    ("amidosulfonic acid", "sulfamic acid"),
    ("rubeanic acid", "ethanedithioamide"),
    ("oxanilide", "N¹,N²-diphenyloxamide"),
    ("salicylhydrazide", "2-hydroxybenzohydrazide"),
    ("ethyl silicate", "tetraethyl silicate"),
    ("methyl silicate", "tetramethyl silicate"),
    ("1,1'-thiocarbonyldiimidazole", "di(1H-imidazol-1-yl)methanethione"),
    ("n,n'-thiocarbonyldiimidazole", "di(1H-imidazol-1-yl)methanethione"),
    ("thiocarbonyldiimidazole", "di(1H-imidazol-1-yl)methanethione"),
    ("1-hydroxy-7-azabenzotriazole", "3-hydroxy-3H-[1,2,3]triazolo[4,5-b]pyridine"),
    ("7-aza-1-hydroxybenzotriazole", "3-hydroxy-3H-[1,2,3]triazolo[4,5-b]pyridine"),
    ("7-azabenzotriazole", "1H-[1,2,3]triazolo[4,5-b]pyridine"),
    ("propylene", "prop-1-ene"),
    ("butadiene", "buta-1,3-diene"),
    ("diacetylene", "buta-1,3-diyne"),
    ("triptycene", "smi:c1ccc2c(c1)C1c3ccccc3C2c2ccccc12"),
    ("hexylresorcinol", "4-hexylbenzene-1,3-diol"),
    // Hydrocarbons, halides, ketones and alcohols.
    ("isobutane", "2-methylpropane"),
    ("isopentane", "2-methylbutane"),
    ("neopentane", "2,2-dimethylpropane"),
    ("isohexane", "2-methylpentane"),
    ("neohexane", "2,2-dimethylbutane"),
    ("isooctane", "2,2,4-trimethylpentane"),
    ("isobutylene", "2-methylprop-1-ene"),
    ("isobutene", "2-methylprop-1-ene"),
    ("isoprene", "2-methylbuta-1,3-diene"),
    ("allene", "propa-1,2-diene"),
    ("ketene", "ethenone"),
    ("diketene", "4-methylideneoxetan-2-one"),
    ("perchloroethylene", "1,1,2,2-tetrachloroethene"),
    ("tetrafluoroethylene", "1,1,2,2-tetrafluoroethene"),
    ("methylchloroform", "1,1,1-trichloroethane"),
    ("isophorone", "3,5,5-trimethylcyclohex-2-en-1-one"),
    ("mesityl oxide", "4-methylpent-3-en-2-one"),
    ("diacetone alcohol", "4-hydroxy-4-methylpentan-2-one"),
    ("pinacolone", "3,3-dimethylbutan-2-one"),
    ("pinacolin", "3,3-dimethylbutan-2-one"),
    ("biacetyl", "butane-2,3-dione"),
    ("diacetyl", "butane-2,3-dione"),
    ("acetoin", "3-hydroxybutan-2-one"),
    ("methyl isobutyl ketone", "4-methylpentan-2-one"),
    ("dihydroxyacetone", "1,3-dihydroxypropan-2-one"),
    ("hydroxyacetone", "1-hydroxypropan-2-one"),
    ("acetol", "1-hydroxypropan-2-one"),
    ("chloroacetone", "1-chloropropan-2-one"),
    ("bromoacetone", "1-bromopropan-2-one"),
    ("fluoroacetone", "1-fluoropropan-2-one"),
    ("iodoacetone", "1-iodopropan-2-one"),
    ("methoxyacetone", "1-methoxypropan-2-one"),
    ("phenylacetone", "1-phenylpropan-2-one"),
    ("hexafluoroacetone", "1,1,1,3,3,3-hexafluoropropan-2-one"),
    ("hexachloroacetone", "1,1,1,3,3,3-hexachloropropan-2-one"),
    ("trifluoroacetone", "1,1,1-trifluoropropan-2-one"),
    ("hexafluoroisopropanol", "1,1,1,3,3,3-hexafluoropropan-2-ol"),
    ("hexafluoroisopropyl alcohol", "1,1,1,3,3,3-hexafluoropropan-2-ol"),
    ("trifluoroethanol", "2,2,2-trifluoroethan-1-ol"),
    ("neopentyl alcohol", "2,2-dimethylpropan-1-ol"),
    ("trimethylolpropane", "2-ethyl-2-(hydroxymethyl)propane-1,3-diol"),
    ("trimethylolethane", "2-(hydroxymethyl)-2-methylpropane-1,3-diol"),
    ("pentaerythritol", "2,2-bis(hydroxymethyl)propane-1,3-diol"),
    ("dipentaerythritol", "smi:OCC(CO)(CO)COCC(CO)(CO)CO"),
    ("trimethylene glycol", "propane-1,3-diol"),
    ("tetramethylene glycol", "butane-1,4-diol"),
    ("hexamethylene glycol", "hexane-1,6-diol"),
    ("tetraethylene glycol", "3,6,9-trioxaundecane-1,11-diol"),
    ("glycidol", "(oxiran-2-yl)methanol"),
    ("farnesol", "(2E,6E)-3,7,11-trimethyldodeca-2,6,10-trien-1-ol"),
    ("nerol", "(2Z)-3,7-dimethylocta-2,6-dien-1-ol"),
    ("citronellol", "3,7-dimethyloct-6-en-1-ol"),
    ("citronellal", "3,7-dimethyloct-6-enal"),
    ("phytol", "(2E,7R,11R)-3,7,11,15-tetramethylhexadec-2-en-1-ol"),
    ("prenol", "3-methylbut-2-en-1-ol"),
    ("prenal", "3-methylbut-2-enal"),
    ("prenyl alcohol", "3-methylbut-2-en-1-ol"),
    ("tetrahydrofurfuryl alcohol", "(oxolan-2-yl)methanol"),
    ("homovanillyl alcohol", "4-(2-hydroxyethyl)-2-methoxyphenol"),
    ("vanillyl alcohol", "4-(hydroxymethyl)-2-methoxyphenol"),
    ("piperonyl alcohol", "(1,3-benzodioxol-5-yl)methanol"),
    ("veratryl alcohol", "(3,4-dimethoxyphenyl)methanol"),
    ("salicyl alcohol", "2-(hydroxymethyl)phenol"),
    ("anisyl alcohol", "(4-methoxyphenyl)methanol"),
    ("p-anisyl alcohol", "(4-methoxyphenyl)methanol"),
    ("tyrosol", "4-(2-hydroxyethyl)phenol"),
    ("hydroxytyrosol", "4-(2-hydroxyethyl)benzene-1,2-diol"),
    // Aldehydes, acids and their derivatives.
    ("ethyl vanillin", "3-ethoxy-4-hydroxybenzaldehyde"),
    ("ethylvanillin", "3-ethoxy-4-hydroxybenzaldehyde"),
    ("isovanillin", "3-hydroxy-4-methoxybenzaldehyde"),
    ("o-vanillin", "2-hydroxy-3-methoxybenzaldehyde"),
    ("syringaldehyde", "4-hydroxy-3,5-dimethoxybenzaldehyde"),
    ("syringol", "2,6-dimethoxyphenol"),
    ("piperonal", "1,3-benzodioxole-5-carbaldehyde"),
    ("9-anthraldehyde", "anthracene-9-carbaldehyde"),
    ("5-hydroxymethylfurfural", "5-(hydroxymethyl)furan-2-carbaldehyde"),
    ("hydroxymethylfurfural", "5-(hydroxymethyl)furan-2-carbaldehyde"),
    ("salicylhydroxamic acid", "N,2-dihydroxybenzamide"),
    ("maleamic acid", "(2Z)-4-amino-4-oxobut-2-enoic acid"),
    ("fumaramic acid", "(2E)-4-amino-4-oxobut-2-enoic acid"),
    ("succinamic acid", "4-amino-4-oxobutanoic acid"),
    ("phthalamic acid", "2-carbamoylbenzoic acid"),
    ("oxamic acid", "amino(oxo)acetic acid"),
    ("malonamic acid", "3-amino-3-oxopropanoic acid"),
    ("fumaronitrile", "(2E)-but-2-enedinitrile"),
    ("maleonitrile", "(2Z)-but-2-enedinitrile"),
    ("diaminomaleonitrile", "(2Z)-2,3-diaminobut-2-enedinitrile"),
    ("malonitrile", "propanedinitrile"),
    ("succinonitrile", "butanedinitrile"),
    ("glutaronitrile", "pentanedinitrile"),
    ("adiponitrile", "hexanedinitrile"),
    ("sebaconitrile", "decanedinitrile"),
    ("lactonitrile", "2-hydroxypropanenitrile"),
    ("glycolonitrile", "hydroxyacetonitrile"),
    ("mandelonitrile", "hydroxy(phenyl)acetonitrile"),
    ("acetone cyanohydrin", "2-hydroxy-2-methylpropanenitrile"),
    ("citraconic anhydride", "3-methylfuran-2,5-dione"),
    ("itaconic anhydride", "3-methylideneoxolane-2,5-dione"),
    ("diglycolic anhydride", "1,4-dioxane-2,6-dione"),
    ("isatoic anhydride", "2H-3,1-benzoxazine-2,4(1H)-dione"),
    ("homophthalic anhydride", "1H-2-benzopyran-1,3(4H)-dione"),
    ("homophthalaldehyde", "2-(2-oxoethyl)benzaldehyde"),
    ("homophthalonitrile", "2-(cyanomethyl)benzonitrile"),
    ("homophthalamide", "2-(2-amino-2-oxoethyl)benzamide"),
    ("homophthaloyl chloride", "2-(2-chloro-2-oxoethyl)benzoyl chloride"),
    ("homophthaloyl dichloride", "2-(2-chloro-2-oxoethyl)benzoyl chloride"),
    ("trimellitic anhydride", "1,3-dioxo-1,3-dihydro-2-benzofuran-5-carboxylic acid"),
    ("glutaconic anhydride", "2H-pyran-2,6(3H)-dione"),
    ("ε-caprolactam", "azepan-2-one"),
    ("γ-butyrolactam", "pyrrolidin-2-one"),
    ("δ-valerolactam", "piperidin-2-one"),
    ("β-propiolactam", "azetidin-2-one"),
    ("β-lactam", "azetidin-2-one"),
    ("γ-valerolactone", "5-methyloxolan-2-one"),
    ("γ-caprolactone", "5-ethyloxolan-2-one"),
    ("γ-octalactone", "5-butyloxolan-2-one"),
    ("γ-nonalactone", "5-pentyloxolan-2-one"),
    ("γ-decalactone", "5-hexyloxolan-2-one"),
    ("δ-decalactone", "6-pentyloxan-2-one"),
    ("γ-undecalactone", "5-heptyloxolan-2-one"),
    ("β-butyrolactone", "4-methyloxetan-2-one"),
    ("glycolide", "1,4-dioxane-2,5-dione"),
    ("homocysteine thiolactone", "3-aminothiolan-2-one"),
    ("chloranil", "2,3,5,6-tetrachlorocyclohexa-2,5-diene-1,4-dione"),
    ("bromanil", "2,3,5,6-tetrabromocyclohexa-2,5-diene-1,4-dione"),
    ("fluoranil", "2,3,5,6-tetrafluorocyclohexa-2,5-diene-1,4-dione"),
    ("chloranilic acid", "2,5-dichloro-3,6-dihydroxycyclohexa-2,5-diene-1,4-dione"),
    ("squaric acid", "3,4-dihydroxycyclobut-3-ene-1,2-dione"),
    ("triflamide", "trifluoromethanesulfonamide"),
    ("tosylamide", "4-methylbenzenesulfonamide"),
    ("azodicarbonamide", "diazene-1,2-dicarboxamide"),
    ("meldrum's acid", "2,2-dimethyl-1,3-dioxane-4,6-dione"),
    // Nitrogen: urea and its kin, amines, rings.
    ("tetramethylguanidine", "N,N,N',N'-tetramethylguanidine"),
    ("pentamethylguanidine", "N,N,N',N',N''-pentamethylguanidine"),
    ("trimethylurea", "N,N,N'-trimethylurea"),
    ("trimethylthiourea", "N,N,N'-trimethylthiourea"),
    ("carbohydrazide", "hydrazinecarbohydrazide"),
    ("carbonohydrazide", "hydrazinecarbohydrazide"),
    ("thiocarbohydrazide", "smi:NNC(=S)NN"),
    ("dicyandiamide", "smi:NC(N)=NC#N"),
    ("dicyanodiamide", "smi:NC(N)=NC#N"),
    ("dicyanamide", "smi:N#CNC#N"),
    ("boc2nh", "smi:CC(C)(C)OC(=O)NC(=O)OC(C)(C)C"),
    ("hn(boc)2", "smi:CC(C)(C)OC(=O)NC(=O)OC(C)(C)C"),
    ("nh(boc)2", "smi:CC(C)(C)OC(=O)NC(=O)OC(C)(C)C"),
    ("di-boc-amine", "smi:CC(C)(C)OC(=O)NC(=O)OC(C)(C)C"),
    ("potassium di-tert-butyl iminodicarboxylate", "smi:[K+].CC(C)(C)OC(=O)[N-]C(=O)OC(C)(C)C"),
    ("potassium di-tert-butyl imidodicarbonate", "smi:[K+].CC(C)(C)OC(=O)[N-]C(=O)OC(C)(C)C"),
    ("di-tert-butyl iminodicarboxylate potassium salt", "smi:[K+].CC(C)(C)OC(=O)[N-]C(=O)OC(C)(C)C"),
    ("di-tert-butyl imidodicarbonate potassium salt", "smi:[K+].CC(C)(C)OC(=O)[N-]C(=O)OC(C)(C)C"),
    ("formamidine disulfide", "smi:NC(=N)SSC(N)=N"),
    ("dithiobisformamidine", "smi:NC(=N)SSC(N)=N"),
    ("dithiobis(formamidine)", "smi:NC(=N)SSC(N)=N"),
    ("alpha,alpha'-dithiobisformamidine", "smi:NC(=N)SSC(N)=N"),
    ("dipentamethylenethiuram disulfide", "smi:S=C(N1CCCCC1)SSC(=S)N1CCCCC1"),
    ("dipentamethylenethiuram tetrasulfide", "smi:S=C(N1CCCCC1)SSSSC(=S)N1CCCCC1"),
    ("dipentamethylenethiuram hexasulfide", "smi:S=C(N1CCCCC1)SSSSSSC(=S)N1CCCCC1"),
    ("dicyandiamidine", "N-carbamimidoylurea"),
    ("amidinourea", "N-carbamimidoylurea"),
    ("n-amidinourea", "N-carbamimidoylurea"),
    ("n-guanylurea", "N-carbamimidoylurea"),
    ("1-guanylurea", "N-carbamimidoylurea"),
    ("amidinothiourea", "N-carbamimidoylthiourea"),
    ("n-amidinothiourea", "N-carbamimidoylthiourea"),
    ("guanylthiourea", "N-carbamimidoylthiourea"),
    ("n-guanylthiourea", "N-carbamimidoylthiourea"),
    ("1-guanylthiourea", "N-carbamimidoylthiourea"),
    ("biuret", "N-carbamoylurea"),
    ("biguanide", "N-carbamimidoylguanidine"),
    ("1-phenylbiguanide", "N-carbamimidoyl-N'-phenylguanidine"),
    ("1,1-dimethylbiguanide", "smi:CN(C)C(=N)NC(N)=N"),
    ("dithizone", "smi:S=C(NNc1ccccc1)N=Nc1ccccc1"),
    ("diphenylthiocarbazone", "smi:S=C(NNc1ccccc1)N=Nc1ccccc1"),
    ("1,5-diphenylthiocarbazone", "smi:S=C(NNc1ccccc1)N=Nc1ccccc1"),
    ("1,5-diphenyl-3-thiocarbazone", "smi:S=C(NNc1ccccc1)N=Nc1ccccc1"),
    ("thiocarbodiazone", "smi:S=C(N=N)N=N"),
    ("carbodiazone", "smi:O=C(N=N)N=N"),
    ("n',2-diphenyldiazene-1-carbothiohydrazide", "smi:S=C(NNc1ccccc1)N=Nc1ccccc1"),
    ("diphenylcarbazone", "smi:O=C(NNc1ccccc1)N=Nc1ccccc1"),
    ("sym-diphenylcarbazone", "smi:O=C(NNc1ccccc1)N=Nc1ccccc1"),
    ("1,5-diphenylcarbazone", "smi:O=C(NNc1ccccc1)N=Nc1ccccc1"),
    ("n',2-diphenyldiazene-1-carbohydrazide", "smi:O=C(NNc1ccccc1)N=Nc1ccccc1"),
    ("(1ξ)-n',2-diphenyldiazene-1-carbohydrazide", "smi:O=C(NNc1ccccc1)N=Nc1ccccc1"),
    ("diphenylcarbazide", "smi:O=C(NNc1ccccc1)NNc1ccccc1"),
    ("1,5-diphenylcarbazide", "smi:O=C(NNc1ccccc1)NNc1ccccc1"),
    ("1,5-diphenylcarbohydrazide", "smi:O=C(NNc1ccccc1)NNc1ccccc1"),
    ("melamine", "1,3,5-triazine-2,4,6-triamine"),
    ("ammeline", "4,6-diamino-1,3,5-triazin-2(1H)-one"),
    ("creatinine", "2-amino-1-methyl-1,5-dihydro-4H-imidazol-4-one"),
    ("allantoin", "N-(2,5-dioxoimidazolidin-4-yl)urea"),
    ("alloxan", "smi:O=C1NC(=O)C(=O)C(=O)N1"),
    ("parabanic acid", "smi:O=C1NC(=O)C(=O)N1"),
    ("urazole", "1,2,4-triazolidine-3,5-dione"),
    ("isocyanuric acid", "1,3,5-triazinane-2,4,6-trione"),
    ("trichloroisocyanuric acid", "1,3,5-trichloro-1,3,5-triazinane-2,4,6-trione"),
    ("sodium dichloroisocyanurate", "smi:[Na+].ClN1C(=O)[N-]C(=O)N(Cl)C1=O"),
    ("rhodanine", "2-sulfanylidene-1,3-thiazolidin-4-one"),
    ("2-thiohydantoin", "2-sulfanylideneimidazolidin-4-one"),
    ("saccharin", "smi:O=C1NS(=O)(=O)c2ccccc12"),
    ("saccharine", "smi:O=C1NS(=O)(=O)c2ccccc12"),
    ("6-azauracil", "1,2,4-triazine-3,5(2H,4H)-dione"),
    ("hexamethylenetetramine", "1,3,5,7-tetraazatricyclo[3.3.1.1³,⁷]decane"),
    ("hexamine", "1,3,5,7-tetraazatricyclo[3.3.1.1³,⁷]decane"),
    ("urotropine", "1,3,5,7-tetraazatricyclo[3.3.1.1³,⁷]decane"),
    ("diethylenetriamine", "N1-(2-aminoethyl)ethane-1,2-diamine"),
    ("triethylenetetramine", "N1,N2-bis(2-aminoethyl)ethane-1,2-diamine"),
    ("tetraethylenepentamine", "smi:NCCNCCNCCNCCN"),
    ("dipropylenetriamine", "N1-(3-aminopropyl)propane-1,3-diamine"),
    ("tris(2-aminoethyl)amine", "smi:NCCN(CCN)CCN"),
    ("pentamethyldiethylenetriamine", "smi:CN(C)CCN(C)CCN(C)C"),
    ("hexamethyltriethylenetetramine", "smi:CN(C)CCN(C)CCN(C)CCN(C)C"),
    ("tetramethylethylenediamine", "N1,N1,N2,N2-tetramethylethane-1,2-diamine"),
    ("benzidine", "[1,1'-biphenyl]-4,4'-diamine"),
    ("o-tolidine", "3,3'-dimethyl[1,1'-biphenyl]-4,4'-diamine"),
    ("m-tolidine", "2,2'-dimethyl[1,1'-biphenyl]-4,4'-diamine"),
    ("o-dianisidine", "3,3'-dimethoxy[1,1'-biphenyl]-4,4'-diamine"),
    ("dapsone", "4,4'-sulfonyldianiline"),
    ("michler's ketone", "bis[4-(dimethylamino)phenyl]methanone"),
    ("pseudotropine", "(1R,3s,5S)-8-methyl-8-azabicyclo[3.2.1]octan-3-ol"),
    ("tropinone", "8-methyl-8-azabicyclo[3.2.1]octan-3-one"),
    ("tropane", "8-methyl-8-azabicyclo[3.2.1]octane"),
    ("nortropane", "8-azabicyclo[3.2.1]octane"),
    ("nortropinone", "8-azabicyclo[3.2.1]octan-3-one"),
    // Bridged and other rings.
    ("dicyclopentadiene", "3a,4,7,7a-tetrahydro-1H-4,7-methanoindene"),
    ("norcamphor", "bicyclo[2.2.1]heptan-2-one"),
    ("fenchone", "1,3,3-trimethylbicyclo[2.2.1]heptan-2-one"),
    ("camphene", "2,2-dimethyl-3-methylidenebicyclo[2.2.1]heptane"),
    ("camphorquinone", "1,7,7-trimethylbicyclo[2.2.1]heptane-2,3-dione"),
    ("borneol", "rel-(1R,2S,4R)-1,7,7-trimethylbicyclo[2.2.1]heptan-2-ol"),
    ("isoborneol", "rel-(1R,2R,4R)-1,7,7-trimethylbicyclo[2.2.1]heptan-2-ol"),
    ("7-azaindole", "1H-pyrrolo[2,3-b]pyridine"),
    ("tetrathiafulvalene", "2-(2H-1,3-dithiol-2-ylidene)-2H-1,3-dithiole"),
    ("7,7,8,8-tetracyanoquinodimethane", "2,2'-(cyclohexa-2,5-diene-1,4-diylidene)dipropanedinitrile"),
    ("tetracyanoquinodimethane", "2,2'-(cyclohexa-2,5-diene-1,4-diylidene)dipropanedinitrile"),
    ("3-sulfolene", "2,5-dihydro-1λ⁶-thiophene-1,1-dione"),
    ("sulfolene", "2,5-dihydro-1λ⁶-thiophene-1,1-dione"),
    ("tetramethylene sulfoxide", "thiolane 1-oxide"),
    ("tetramethylene sulfone", "1λ⁶-thiolane-1,1-dione"),
    ("phenoxathiin", "phenoxathiine"),
    ("1,3,5-trioxane", "1,3,5-trioxane"),
    ("paraldehyde", "2,4,6-trimethyl-1,3,5-trioxane"),
    ("quinaldehyde", "quinoline-2-carbaldehyde"),
    ("deuterochloroform", "chloroform-d"),
    ("deuteriochloroform", "chloroform-d"),
    ("metaldehyde", "2,4,6,8-tetramethyl-1,3,5,7-tetroxocane"),
    ("1,2-epoxybutane", "2-ethyloxirane"),
    ("1,2-epoxypropane", "2-methyloxirane"),
    ("isobutylene oxide", "2,2-dimethyloxirane"),
    ("stilbene oxide", "2,3-diphenyloxirane"),
    ("propylene sulfide", "2-methylthiirane"),
    ("ethylene sulfide", "thiirane"),
    ("propylene imine", "2-methylaziridine"),
    ("ethylene imine", "aziridine"),
    ("ethyleneimine", "aziridine"),
    // Isocyanates, silicon, tin, lead.
    ("toluene 2,4-diisocyanate", "2,4-diisocyanato-1-methylbenzene"),
    ("toluene-2,4-diisocyanate", "2,4-diisocyanato-1-methylbenzene"),
    ("tolylene 2,4-diisocyanate", "2,4-diisocyanato-1-methylbenzene"),
    ("tolylene-2,4-diisocyanate", "2,4-diisocyanato-1-methylbenzene"),
    ("2,4-toluene diisocyanate", "2,4-diisocyanato-1-methylbenzene"),
    ("4-methyl-m-phenylene diisocyanate", "2,4-diisocyanato-1-methylbenzene"),
    ("toluene 2,6-diisocyanate", "1,3-diisocyanato-2-methylbenzene"),
    ("toluene-2,6-diisocyanate", "1,3-diisocyanato-2-methylbenzene"),
    ("2,6-toluene diisocyanate", "1,3-diisocyanato-2-methylbenzene"),
    ("isophorone diisocyanate", "5-isocyanato-1-(isocyanatomethyl)-1,3,3-trimethylcyclohexane"),
    ("isophorone diamine", "3-(aminomethyl)-3,5,5-trimethylcyclohexan-1-amine"),
    ("p-phenylene diisocyanate", "1,4-diisocyanatobenzene"),
    ("m-phenylene diisocyanate", "1,3-diisocyanatobenzene"),
    ("p-phenylene diisothiocyanate", "1,4-diisothiocyanatobenzene"),
    ("methylenebis(4-phenyl isocyanate)", "1-isocyanato-4-[(4-isocyanatophenyl)methyl]benzene"),
    ("4,4'-methylenebis(phenyl isocyanate)", "1-isocyanato-4-[(4-isocyanatophenyl)methyl]benzene"),
    ("methylene diphenyl 4,4'-diisocyanate", "1-isocyanato-4-[(4-isocyanatophenyl)methyl]benzene"),
    ("diphenylmethane 4,4'-diisocyanate", "1-isocyanato-4-[(4-isocyanatophenyl)methyl]benzene"),
    ("tosylmethyl isocyanide", "1-(isocyanomethanesulfonyl)-4-methylbenzene"),
    ("dibutyltin oxide", "smi:CCCC[Sn](=O)CCCC"),
    ("dioctyltin oxide", "smi:CCCCCCCC[Sn](=O)CCCCCCCC"),
    ("dimethyltin oxide", "smi:C[Sn](C)=O"),
    ("diphenyltin oxide", "smi:O=[Sn](c1ccccc1)c1ccccc1"),
    ("tributyltin oxide", "smi:CCCC[Sn](CCCC)(CCCC)O[Sn](CCCC)(CCCC)CCCC"),
    ("tributyltin triflate", "smi:CCCC[Sn](OS(=O)(=O)C(F)(F)F)(CCCC)CCCC"),
    ("trimethyltin triflate", "smi:C[Sn](C)(C)OS(=O)(=O)C(F)(F)F"),
    ("1,1,3,3-tetramethyldisilazane", "smi:C[SiH](C)N[SiH](C)C"),
    ("1,1,1,3,3,3-hexamethyldisilazane", "smi:C[Si](C)(C)N[Si](C)(C)C"),
    ("1,3-divinyltetramethyldisiloxane", "1,3-diethenyl-1,1,3,3-tetramethyldisiloxane"),
    ("1,3-divinyl-1,1,3,3-tetramethyldisiloxane", "1,3-diethenyl-1,1,3,3-tetramethyldisiloxane"),
    ("divinyltetramethyldisiloxane", "1,3-diethenyl-1,1,3,3-tetramethyldisiloxane"),
    ("tetramethyldisiloxane", "1,1,3,3-tetramethyldisiloxane"),
    ("octamethylcyclotetrasiloxane", "smi:C[Si]1(C)O[Si](C)(C)O[Si](C)(C)O[Si](C)(C)O1"),
    ("lead acetate", "smi:[Pb+2].CC([O-])=O.CC([O-])=O"),
    ("lead tetraacetate", "smi:CC(=O)O[Pb](OC(C)=O)(OC(C)=O)OC(C)=O"),
    ("borane dimethyl sulfide", "smi:[BH3-][S+](C)C"),
    // Sulfur, phosphorus.
    ("dansyl chloride", "5-(dimethylamino)naphthalene-1-sulfonyl chloride"),
    ("dabsyl chloride", "4-{[4-(dimethylamino)phenyl]diazenyl}benzene-1-sulfonyl chloride"),
    ("dimsyl sodium", "smi:[Na+].[CH2-]S(C)=O"),
    ("thiodiglycol", "2,2'-sulfanediyldi(ethan-1-ol)"),
    ("lawesson's reagent", "smi:COc1ccc(cc1)P1(=S)SP(=S)(S1)c1ccc(OC)cc1"),
    // Phenols.
    ("bisphenol f", "4,4'-methylenediphenol"),
    ("bisphenol s", "4,4'-sulfonyldiphenol"),
    ("bisphenol af", "4,4'-(1,1,1,3,3,3-hexafluoropropane-2,2-diyl)diphenol"),
    ("dibenzoylmethane", "1,3-diphenylpropane-1,3-dione"),
    ("benzoylacetone", "1-phenylbutane-1,3-dione"),
    ("desoxybenzoin", "1,2-diphenylethan-1-one"),
    ("phenacyl chloride", "2-chloro-1-phenylethan-1-one"),
    ("phenacyl bromide", "2-bromo-1-phenylethan-1-one"),
    ("phenacyl alcohol", "2-hydroxy-1-phenylethan-1-one"),
    ("chloral", "trichloroacetaldehyde"),
    ("bromal", "tribromoacetaldehyde"),
    ("chloral hydrate", "2,2,2-trichloroethane-1,1-diol"),
    ("ninhydrin", "2,2-dihydroxy-1H-indene-1,3(2H)-dione"),
    ("alizarin", "1,2-dihydroxyanthracene-9,10-dione"),
    ("quinizarin", "1,4-dihydroxyanthracene-9,10-dione"),
    ("juglone", "5-hydroxynaphthalene-1,4-dione"),
    ("lawsone", "2-hydroxynaphthalene-1,4-dione"),
    ("menadione", "2-methylnaphthalene-1,4-dione"),
    ("plumbagin", "5-hydroxy-2-methylnaphthalene-1,4-dione"),
    ("duroquinone", "2,3,5,6-tetramethylcyclohexa-2,5-diene-1,4-dione"),
    ("thymoquinone", "2-methyl-5-(propan-2-yl)cyclohexa-2,5-diene-1,4-dione"),
    ("umbelliferone", "7-hydroxy-2H-1-benzopyran-2-one"),
    ("esculetin", "6,7-dihydroxy-2H-1-benzopyran-2-one"),
    ("scopoletin", "7-hydroxy-6-methoxy-2H-1-benzopyran-2-one"),
    ("xanthene", "9H-xanthene"),
    ("thioxanthene", "9H-thioxanthene"),
    ("xanthine", "3,7-dihydro-1H-purine-2,6-dione"),
    ("glyoxime", "smi:ON=CC=NO"),
    ("dimethylglyoxime", "smi:CC(=NO)C(C)=NO"),
    ("diphenylglyoxime", "smi:ON=C(c1ccccc1)C(=NO)c1ccccc1"),
    ("acetoxime", "smi:CC(C)=NO"),
    ("cupferron", "smi:[NH4+].O=NN([O-])c1ccccc1"),
    ("oxine", "quinolin-8-ol"),
    ("8-hydroxyquinoline", "quinolin-8-ol"),
    ("triazabicyclodecene", "1,3,4,6,7,8-hexahydro-2H-pyrimido[1,2-a]pyrimidine"),
    ("glycoluril", "tetrahydroimidazo[4,5-d]imidazole-2,5(1H,3H)-dione"),
    ("18-crown-6", "1,4,7,10,13,16-hexaoxacyclooctadecane"),
    ("15-crown-5", "1,4,7,10,13-pentaoxacyclopentadecane"),
    ("12-crown-4", "1,4,7,10-tetraoxacyclododecane"),
    ("21-crown-7", "1,4,7,10,13,16,19-heptaoxacyclohenicosane"),
    ("24-crown-8", "1,4,7,10,13,16,19,22-octaoxacyclotetracosane"),
    ("dibenzo-18-crown-6", "smi:C1COc2ccccc2OCCOCCOc2ccccc2OCCO1"),
    ("dibenzo-24-crown-8", "smi:C1COCCOc2ccccc2OCCOCCOCCOc2ccccc2OCCO1"),
    ("benzo-18-crown-6", "smi:C1COCCOCCOc2ccccc2OCCOCCO1"),
    ("benzo-15-crown-5", "smi:C1COCCOc2ccccc2OCCOCCO1"),
    ("benzo-12-crown-4", "smi:C1COCCOc2ccccc2OCCO1"),
    ("dicyclohexano-18-crown-6", "smi:C1COC2CCCCC2OCCOCCOC2CCCCC2OCCO1"),
    ("1-aza-15-crown-5", "1,4,7,10-tetraoxa-13-azacyclopentadecane"),
    ("1-aza-18-crown-6", "1,4,7,10,13-pentaoxa-16-azacyclooctadecane"),
    ("diaza-18-crown-6", "1,4,10,13-tetraoxa-7,16-diazacyclooctadecane"),
    ("cyclen", "1,4,7,10-tetraazacyclododecane"),
    ("cyclam", "1,4,8,11-tetraazacyclotetradecane"),
    ("tacn", "1,4,7-triazonane"),
    ("phenylacetylcarbinol", "1-hydroxy-1-phenylpropan-2-one"),
    ("dimethyl acetylenedicarboxylate", "dimethyl but-2-ynedioate"),
    ("diethyl acetylenedicarboxylate", "diethyl but-2-ynedioate"),
    ("acetylenedicarboxylic acid", "but-2-ynedioic acid"),
    ("triallylamine", "N,N-di(prop-2-en-1-yl)prop-2-en-1-amine"),
    ("hydrobenzoin", "1,2-diphenylethane-1,2-diol"),
    ("dibenzylideneacetone", "1,5-diphenylpenta-1,4-dien-3-one"),
    ("5-norbornene-2-methanol", "bicyclo[2.2.1]hept-5-ene-2-methanol"),
    ("muconic acid", "hexa-2,4-dienedioic acid"),
    ("2,2'-dipyridyl disulfide", "di(pyridin-2-yl) disulfide"),
    ("4,4'-dipyridyl disulfide", "di(pyridin-4-yl) disulfide"),
    ("ethylenediaminetetraacetic acid", "smi:OC(=O)CN(CCN(CC(=O)O)CC(=O)O)CC(=O)O"),
    ("ethylenediamine tetraacetic acid", "smi:OC(=O)CN(CCN(CC(=O)O)CC(=O)O)CC(=O)O"),
    ("ethylenediamine-n,n,n',n'-tetraacetic acid", "smi:OC(=O)CN(CCN(CC(=O)O)CC(=O)O)CC(=O)O"),
    ("(ethylenedinitrilo)tetraacetic acid", "smi:OC(=O)CN(CCN(CC(=O)O)CC(=O)O)CC(=O)O"),
    ("diethylenetriaminepentaacetic acid", "smi:OC(=O)CN(CCN(CC(=O)O)CC(=O)O)CCN(CC(=O)O)CC(=O)O"),
    ("pyromellitic dianhydride", "smi:O=C1OC(=O)c2cc3C(=O)OC(=O)c3cc12"),
    ("pyromellitic anhydride", "smi:O=C1OC(=O)c2cc3C(=O)OC(=O)c3cc12"),
    ("1,2,4,5-benzenetetracarboxylic dianhydride", "smi:O=C1OC(=O)c2cc3C(=O)OC(=O)c3cc12"),
    ("1,2,4,5-benzenetetracarboxylic anhydride", "smi:O=C1OC(=O)c2cc3C(=O)OC(=O)c3cc12"),
    ("3,3',4,4'-biphenyltetracarboxylic dianhydride", "smi:O=C1OC(=O)c2cc(ccc12)-c1ccc2C(=O)OC(=O)c2c1"),
    ("3,3',4,4'-benzophenonetetracarboxylic dianhydride", "smi:O=C1OC(=O)c2cc(ccc12)C(=O)c1ccc2C(=O)OC(=O)c2c1"),
    ("1,4,5,8-naphthalenetetracarboxylic dianhydride", "smi:O=C1OC(=O)c2ccc3C(=O)OC(=O)c4ccc1c2c34"),
    ("phenylarsine oxide", "smi:O=[As]c1ccccc1"),
    ("ddt", "smi:Clc1ccc(cc1)C(c1ccc(Cl)cc1)C(Cl)(Cl)Cl"),
    ("dichlorodiphenyltrichloroethane", "smi:Clc1ccc(cc1)C(c1ccc(Cl)cc1)C(Cl)(Cl)Cl"),
    ("triacetin", "propane-1,2,3-triyl triacetate"),
    ("tributyrin", "propane-1,2,3-triyl tributanoate"),
    ("tricaprylin", "propane-1,2,3-triyl trioctanoate"),
    ("trilaurin", "propane-1,2,3-triyl tridodecanoate"),
    ("trimyristin", "propane-1,2,3-triyl tritetradecanoate"),
    ("tripalmitin", "propane-1,2,3-triyl trihexadecanoate"),
    ("tristearin", "propane-1,2,3-triyl trioctadecanoate"),
    ("triolein", "propane-1,2,3-triyl tri[(9Z)-octadec-9-enoate]"),
    ("linalyl acetate", "3,7-dimethylocta-1,6-dien-3-yl acetate"),
    ("tempo", "2,2,6,6-tetramethylpiperidin-1-oxyl"),
    ("suberoylanilide hydroxamic acid", "smi:ONC(=O)CCCCCCC(=O)Nc1ccccc1"),
    ("α-tocopherol", "2,5,7,8-tetramethyl-2-(4,8,12-trimethyltridecyl)-3,4-dihydro-2H-1-benzopyran-6-ol"),
    ("mesylamide", "methanesulfonamide"),
    ("n,n,n',n'',n''-pentamethyldiethylenetriamine", "smi:CN(C)CCN(C)CCN(C)C"),
    ("n,n,n',n',n''-pentamethyldiethylenetriamine", "smi:CN(C)CCN(C)CCN(C)C"),
    ("triisopropanolamine", "1,1',1''-nitrilotri(propan-2-ol)"),
    ("diisopropanolamine", "1,1'-azanediyldi(propan-2-ol)"),
    ("ethanethiohydrazide", "smi:CC(=S)NN"),
    ("thioacetohydrazide", "smi:CC(=S)NN"),
    ("ethanediperoxoic acid", "smi:OOC(=O)C(=O)OO"),
    ("dimethyl hydrogen borate", "smi:COB(O)OC"),
    ("(n,n-dimethylmethanaminiumyl)acetate", "smi:C[N+](C)(C)CC(=O)[O-]"),
];

/// Words that may follow a whole name: a salt, a hydrate, a class.
const AFTER: &[&str] = &[
    "hydrochloride", "dihydrochloride", "trihydrochloride", "tetrahydrochloride", "hydrobromide", "dihydrobromide", "hydroiodide", "hydrate", "monohydrate", "dihydrate", "trihydrate", "hemihydrate",
    "sulfate", "acetate", "trifluoroacetate", "oxalate", "maleate", "fumarate", "citrate", "tartrate", "nitrate", "phosphate", "mesylate", "tosylate", "besylate", "succinate", "benzoate",
    "sodium", "potassium", "disodium", "salt", "oxime", "dioxime", "monoxime", "hydrazone", "semicarbazone", "phenylhydrazone", "methanesulfonate",
];

/// What a whole name in small letters stands for, in the form of `WHOLE`.
fn usual_name(name: &str) -> Option<&'static str> {
    WHOLE.iter().find(|w| w.0 == name).map(|w| w.1).or_else(|| crate::usualnames::compound(name))
}

/// Whether the name of a drug does not say how much of the acid is in its salt: a maleate has as
/// a rule one molecule of each, a sulfate two of the drug (`salt` knows the common ones).
fn unknown_share(base: &str, acid: &str) -> bool {
    ["sulfate", "phosphate", "maleate", "fumarate", "citrate", "tartrate", "oxalate", "succinate"].contains(&acid) && crate::usualnames::compound(base).is_some()
}

/// A whole name in common use, alone or before the words of a salt.
pub(crate) fn whole(name: &str) -> Option<String> {
    let low = name.to_lowercase();
    let find = |t: &str| usual_name(t).filter(|n| !n.starts_with("smi:"));
    if let Some(new) = find(&low) {
        return Some(new.to_string());
    }
    for (k, _) in low.match_indices(' ') {
        // ("Propylene sulfate" is the ester of the glycol.)
        let glycol = low[..k] == *"propylene" && !crate::smallacids::off();
        if !glycol && low[k + 1..].split(' ').all(|w| AFTER.contains(&w) && !unknown_share(&low[..k], w)) {
            if let Some(new) = find(&low[..k]) {
                return Some(format!("{new}{}", &low[k..]));
            }
        }
    }
    None
}

/// Benzene compounds with usual names that take groups at the numbers of the ring: the name,
/// its own groups, what it is built on, and the place of a single group that needs no number.
const BENZENES: &[(&str, &str, &str, &str)] = &[
    ("o-xylene", "1,2-dimethyl", "benzene", ""),
    ("m-xylene", "1,3-dimethyl", "benzene", ""),
    ("p-xylene", "1,4-dimethyl", "benzene", "2"),
    ("mesitylene", "1,3,5-trimethyl", "benzene", "2"),
    ("durene", "1,2,4,5-tetramethyl", "benzene", "3"),
    ("cumene", "1-(propan-2-yl)", "benzene", ""),
    ("p-cymene", "1-methyl-4-(propan-2-yl)", "benzene", ""),
    ("m-cymene", "1-methyl-3-(propan-2-yl)", "benzene", ""),
    ("o-cymene", "1-methyl-2-(propan-2-yl)", "benzene", ""),
    ("2,3-xylenol", "2,3-dimethyl", "phenol", ""),
    ("2,4-xylenol", "2,4-dimethyl", "phenol", ""),
    ("2,5-xylenol", "2,5-dimethyl", "phenol", ""),
    ("2,6-xylenol", "2,6-dimethyl", "phenol", ""),
    ("3,4-xylenol", "3,4-dimethyl", "phenol", ""),
    ("3,5-xylenol", "3,5-dimethyl", "phenol", ""),
    ("2,3-xylidine", "2,3-dimethyl", "aniline", ""),
    ("2,4-xylidine", "2,4-dimethyl", "aniline", ""),
    ("2,5-xylidine", "2,5-dimethyl", "aniline", ""),
    ("2,6-xylidine", "2,6-dimethyl", "aniline", ""),
    ("3,4-xylidine", "3,4-dimethyl", "aniline", ""),
    ("3,5-xylidine", "3,5-dimethyl", "aniline", ""),
    ("catechol", "", "benzene-1,2-diol", ""),
    ("pyrocatechol", "", "benzene-1,2-diol", ""),
    ("resorcinol", "", "benzene-1,3-diol", ""),
    ("hydroquinone", "", "benzene-1,4-diol", "2"),
    ("pyrogallol", "", "benzene-1,2,3-triol", ""),
    ("phloroglucinol", "", "benzene-1,3,5-triol", "2"),
    ("veratrole", "1,2-dimethoxy", "benzene", ""),
    ("guaiacol", "2-methoxy", "phenol", ""),
    ("phenetole", "1-ethoxy", "benzene", ""),
    ("o-phenetidine", "2-ethoxy", "aniline", ""),
    ("m-phenetidine", "3-ethoxy", "aniline", ""),
    ("p-phenetidine", "4-ethoxy", "aniline", ""),
    ("2-anisidine", "2-methoxy", "aniline", ""),
    ("3-anisidine", "3-methoxy", "aniline", ""),
    ("4-anisidine", "4-methoxy", "aniline", ""),
    ("benzotrifluoride", "1-(trifluoromethyl)", "benzene", ""),
    ("benzotrichloride", "1-(trichloromethyl)", "benzene", ""),
    ("vanillin", "4-hydroxy-3-methoxy", "benzaldehyde", ""),
    ("isovanillin", "3-hydroxy-4-methoxy", "benzaldehyde", ""),
    ("anthranilic acid", "2-amino", "benzoic acid", ""),
    ("anthranilate", "2-amino", "benzoate", ""),
    ("sulfanilic acid", "4-amino", "benzenesulfonic acid", ""),
    ("metanilic acid", "3-amino", "benzenesulfonic acid", ""),
    ("anthranilamide", "2-amino", "benzamide", ""),
    ("anthranilonitrile", "2-amino", "benzonitrile", ""),
    ("salicylic acid", "2-hydroxy", "benzoic acid", ""),
    ("salicylate", "2-hydroxy", "benzoate", ""),
    ("salicylamide", "2-hydroxy", "benzamide", ""),
    ("salicylaldehyde", "2-hydroxy", "benzaldehyde", ""),
    ("syringaldehyde", "4-hydroxy-3,5-dimethoxy", "benzaldehyde", ""),
    ("veratraldehyde", "3,4-dimethoxy", "benzaldehyde", ""),
    ("thiosalicylic acid", "2-sulfanyl", "benzoic acid", ""),
    ("o-thiocresol", "2-methyl", "benzene-1-thiol", ""),
    ("m-thiocresol", "3-methyl", "benzene-1-thiol", ""),
    ("p-thiocresol", "4-methyl", "benzene-1-thiol", ""),
    ("picric acid", "2,4,6-trinitro", "phenol", ""),
    ("benzal chloride", "1-(dichloromethyl)", "benzene", ""),
];

/// "4-nitro-o-xylene" → "4-nitro-1,2-dimethylbenzene", "4-tert-butylcatechol", "5-bromovanillin",
/// "methylhydroquinone", "N-phenylanthranilic acid".
pub(crate) fn benzenes(w: &str) -> Option<String> {
    let low = w.to_lowercase();
    if low.len() != w.len() {
        return None;
    }
    let (parent, own, base, free) = BENZENES.iter().filter(|b| low.ends_with(b.0)).max_by_key(|b| b.0.len())?;
    let head = w[..w.len() - parent.len()].strip_suffix('-').unwrap_or(&w[..w.len() - parent.len()]);
    // (A letter before the word makes another of it: "isovanillin" is in the table.)
    let mut ps = if head.is_empty() { Vec::new() } else { parts(head)? };
    if ps.len() == 1 && ps[0].at.is_empty() && !free.is_empty() {
        // "chlorohydroquinone": every free place of the ring is the same one.
        let g = ps[0].group.to_ascii_lowercase();
        let known = certain(&Part { at: vec![free.to_string()], group: g.clone() });
        ps = match (known, g.as_str(), *parent) {
            (Some(p), _, _) => vec![p],
            (None, "trimethyl", "hydroquinone") => parts("2,3,5-trimethyl")?,
            (None, "trimethoxy", "hydroquinone") => parts("2,3,5-trimethoxy")?,
            (None, "tetrafluoro" | "tetrachloro" | "tetrabromo" | "tetramethyl", "hydroquinone") => vec![Part { at: ["2", "3", "5", "6"].map(String::from).to_vec(), group: g }],
            (None, "tetrafluoro" | "tetrachloro" | "tetrabromo", "p-xylene") => vec![Part { at: ["2", "3", "5", "6"].map(String::from).to_vec(), group: g }],
            _ => return None,
        };
    }
    let own_places: Vec<String> = parts(own).unwrap_or_default().iter().flat_map(|p| p.at.clone()).chain(base.split('-').filter(|t| t.chars().all(|c| c.is_ascii_digit() || c == ',')).flat_map(|t| t.split(',').map(str::to_string).collect::<Vec<_>>())).collect();
    for p in &ps {
        let on_n = p.at.iter().all(|l| l == "N");
        if p.at.is_empty() || on_n && !["aniline", "benzamide"].contains(base) && !own.contains("amino") || !on_n && p.at.iter().any(|l| own_places.contains(l) || l == "1" || !["2", "3", "4", "5", "6"].contains(&l.as_str())) {
            return None;
        }
    }
    let ps: Vec<Part> = ps.iter().map(certain).collect::<Option<_>>()?;
    // "N-phenylanthranilic acid": the group is on the amino group.
    if let Some(k) = ps.iter().position(|p| p.at.iter().all(|l| l == "N")).filter(|_| *own == "2-amino" && *base != "benzamide") {
        let g = &ps[k].group;
        let on_n = if ps[k].at.len() > 1 { g.clone() } else { format!("({g})") };
        let rest: Vec<Part> = ps.iter().enumerate().filter(|(i, _)| *i != k).map(|x| x.1.clone()).collect();
        let sep = if rest.is_empty() { "" } else { "-" };
        return Some(format!("{}{sep}2-({on_n}amino){base}", joined(&rest)));
    }
    let all = [joined(&ps), own.to_string()].into_iter().filter(|t| !t.is_empty()).collect::<Vec<_>>().join("-");
    Some(if all.is_empty() { base.to_string() } else { format!("{all}{base}") })
}

/// Aryl ketones by their usual names: "propiophenone" → "1-phenylpropan-1-one",
/// "4'-chlorobutyrophenone", "α-bromoacetophenone". Primed numbers are the ring's; Greek letters
/// count the chain from the carbonyl group. A plain number that fits both is not read, but a
/// halogen's, which nobody writes for the ring.
pub(crate) fn phenones(w: &str) -> Option<String> {
    let low = w.to_lowercase();
    if low.len() != w.len() {
        return None;
    }
    const CHAINS: &[(&str, &str, usize)] = &[
        ("acetophenone", "ethan-1-one", 2),
        ("propiophenone", "propan-1-one", 3),
        ("isobutyrophenone", "2-methylpropan-1-one", 3),
        ("butyrophenone", "butan-1-one", 4),
        ("isovalerophenone", "3-methylbutan-1-one", 4),
        ("valerophenone", "pentan-1-one", 5),
        ("hexanophenone", "hexan-1-one", 6),
        ("heptanophenone", "heptan-1-one", 7),
        ("octanophenone", "octan-1-one", 8),
        ("decanophenone", "decan-1-one", 10),
        ("laurophenone", "dodecan-1-one", 12),
        ("palmitophenone", "hexadecan-1-one", 16),
        ("stearophenone", "octadecan-1-one", 18),
        ("pivalophenone", "2,2-dimethylpropan-1-one", 3),
        ("acrylophenone", "prop-2-en-1-one", 3),
    ];
    let (word, chain, length) = CHAINS.iter().filter(|c| low.ends_with(c.0)).max_by_key(|c| c.0.len())?;
    let head = &low[..low.len() - word.len()];
    let lettered = crate::readmore::numbered_letter(&format!("{head}benzene")).and_then(|t| t.strip_suffix("benzene").map(|t| t.replacen('-', "'-", 1)));
    let head = lettered.as_deref().unwrap_or(head);
    let ps = if head.is_empty() { Vec::new() } else { parts(head)? };
    // (Acetophenone alone, and with plain numbers, is the reader's own.)
    if *word == "acetophenone" && !head.contains(['α', 'ω', 'β']) {
        return None;
    }
    let mut ring: Vec<Part> = Vec::new();
    let mut on_chain: Vec<Part> = Vec::new();
    for p in &ps {
        if p.at.is_empty() {
            return None;
        }
        let one = single(p)?;
        for l in &p.at {
            let one = certain(&Part { at: vec![l.clone()], group: one.clone() })?.group;
            if let Some(n) = l.strip_suffix('\'').filter(|n| ["2", "3", "4", "5", "6"].contains(n)) {
                ring.push(Part { at: vec![n.to_string()], group: one });
            } else if let Some(n) = "αβγδ".chars().position(|c| l.chars().eq([c])).map(|n| n + 2).or_else(|| (l == "ω").then_some(*length)) {
                if n > *length || !on_chain_free(chain, n) {
                    return None;
                }
                on_chain.push(Part { at: vec![n.to_string()], group: one });
            } else {
                let n: usize = l.parse().ok()?;
                if n > *length && n <= 6 {
                    ring.push(Part { at: vec![l.clone()], group: one });
                } else if n >= 2 && n <= *length && ["chloro", "bromo", "iodo"].contains(&one.as_str()) && on_chain_free(chain, n) {
                    on_chain.push(Part { at: vec![l.clone()], group: one });
                } else {
                    return None;
                }
            }
        }
    }
    let phenyl = format!("1-({}phenyl)", joined(&ring));
    let on_chain = if on_chain.is_empty() { String::new() } else { format!("{}-", joined(&on_chain)) };
    Some(format!("{on_chain}{phenyl}{}{chain}", if chain.starts_with(|c: char| c.is_ascii_digit()) { "-" } else { "" }))
}

/// Whether a carbon atom of a chain ("2,2-dimethylpropan-1-one") has room for one group more.
fn on_chain_free(chain: &str, n: usize) -> bool {
    !(chain.starts_with("2,2-") && n == 2) && !(chain.contains("-2-en-") && n >= 2)
}

/// Anilides by their usual names: "acetanilide" → "N-phenylacetamide", "4'-hydroxyacetanilide",
/// "4-nitroacetanilide", "N,3',4-trimethylbenzanilide", "methanesulfonanilide". The primed
/// numbers are those of the aniline ring; in acetanilide so are the plain ones, 2 apart, which
/// may be meant for either part.
pub(crate) fn anilides(w: &str) -> Option<String> {
    let low = w.to_lowercase();
    if low.len() != w.len() {
        return None;
    }
    if let Some(h) = low.strip_suffix("sulfonanilide") {
        return (!h.is_empty()).then(|| format!("N-phenyl{h}sulfonamide"));
    }
    // "aceto-p-toluidide", "acet-o-anisidide".
    for (aryl, group) in [("toluidide", "methyl"), ("anisidide", "methoxy"), ("chloroanilide", "chloro")] {
        for (letter, n) in [("o-", 2), ("m-", 3), ("p-", 4)] {
            let Some(h) = low.strip_suffix(aryl).and_then(|h| h.strip_suffix(letter)) else { continue };
            let amide = match h {
                "aceto" | "acet-" | "aceto-" => "acetamide",
                "acetoacet-" | "acetoaceto-" => "3-oxobutanamide",
                "benz-" | "benzo-" => "benzamide",
                "form-" | "formo-" => "formamide",
                _ => return None,
            };
            let sep = if amide.starts_with('3') { "-" } else { "" };
            return Some(format!("N-({n}-{group}phenyl){sep}{amide}"));
        }
    }
    // The amide, the places of its acyl part, and whether a plain number is the aniline's.
    const PARENTS: &[(&str, &str, &str, bool)] = &[
        ("trifluoroacetanilide", "2,2,2-trifluoroacetamide", "", true),
        ("trichloroacetanilide", "2,2,2-trichloroacetamide", "", true),
        ("acetanilide", "acetamide", "2", true),
        ("formanilide", "formamide", "", true),
        ("propionanilide", "propanamide", "", true),
        ("butyranilide", "butanamide", "", true),
        ("pivalanilide", "2,2-dimethylpropanamide", "", true),
        ("salicylanilide", "2-hydroxybenzamide", "3456", false),
        ("benzanilide", "benzamide", "23456", false),
    ];
    let (word, amide, places, plain_is_ring) = PARENTS.iter().filter(|p| low.ends_with(p.0)).max_by_key(|p| p.0.len())?;
    let head = &w[..w.len() - word.len()];
    let lettered = crate::readmore::numbered_letter(&format!("{head}benzene")).and_then(|t| t.strip_suffix("benzene").map(str::to_string));
    let head = lettered.as_deref().unwrap_or(head);
    let ps = if head.is_empty() { Vec::new() } else { parts(head)? };
    let mut ring: Vec<Part> = Vec::new();
    let mut acyl: Vec<Part> = Vec::new();
    let mut on_n: Vec<Part> = Vec::new();
    let plain: Vec<&String> = ps.iter().flat_map(|p| p.at.iter()).filter(|l| l.chars().all(|c| c.is_ascii_digit())).collect();
    // "2-chloroacetanilide" may be either; with a number the acyl part has not, all are the ring's.
    if *plain_is_ring && !plain.is_empty() && plain.iter().all(|l| places.contains(l.as_str())) {
        return None;
    }
    for p in &ps {
        if p.at.is_empty() {
            return None;
        }
        let one = single(p)?;
        for l in &p.at {
            let one = certain(&Part { at: vec![l.clone()], group: one.to_ascii_lowercase() })?.group;
            if l == "N" {
                on_n.push(Part { at: vec!["N".into()], group: one });
            } else if l == "α" && *word == "acetanilide" {
                acyl.push(Part { at: vec!["2".into()], group: one });
            } else if let Some(n) = l.strip_suffix('\'').filter(|n| ["2", "3", "4", "5", "6"].contains(n)) {
                ring.push(Part { at: vec![n.to_string()], group: one });
            } else if !["2", "3", "4", "5", "6"].contains(&l.as_str()) {
                return None;
            } else if *plain_is_ring {
                ring.push(Part { at: vec![l.clone()], group: one });
            } else if places.contains(l.as_str()) {
                acyl.push(Part { at: vec![l.clone()], group: one });
            } else {
                return None;
            }
        }
    }
    if on_n.len() > 1 {
        return None;
    }
    on_n.push(Part { at: vec!["N".into()], group: format!("({}phenyl)", joined(&ring)) });
    let prefix = if acyl.is_empty() { joined(&on_n) } else { format!("{}-{}", joined(&acyl), joined(&on_n)) };
    Some(set_before(&prefix, amide))
}

/// Older words for what joins two like units, and for the units (P-15.3): "4,4'-thiodianiline"
/// → "4,4'-sulfanediyldianiline", "3,3'-dithiodipropionic acid", "2,2'-iminodiethanol",
/// "4,4'-isopropylidenediphenol".
pub(crate) fn linked(w: &str) -> Option<String> {
    let low = w.to_lowercase();
    let (at, text) = lead(&low)?;
    if at.len() != 2 && at.len() != 3 || !at[1].ends_with('\'') {
        return None;
    }
    const LINKS: &[(&str, &str)] = &[
        ("dithio", "disulfanediyl"),
        ("thio", "sulfanediyl"),
        ("diseleno", "diselanediyl"),
        ("seleno", "selanediyl"),
        ("imino", "azanediyl"),
        ("(methylimino)", "(methylazanediyl)"),
        ("nitrilo", "nitrilo"),
        ("oxy", "oxy"),
        ("sulfonyl", "sulfonyl"),
        ("sulfinyl", "sulfinyl"),
        ("carbonyl", "carbonyl"),
        ("methylene", "methylene"),
        ("ethylene", "(ethane-1,2-diyl)"),
        ("trimethylene", "(propane-1,3-diyl)"),
        ("tetramethylene", "(butane-1,4-diyl)"),
        ("hexamethylene", "(hexane-1,6-diyl)"),
        ("ethylidene", "(ethane-1,1-diyl)"),
        ("isopropylidene", "(propane-2,2-diyl)"),
        ("(1-methylethylidene)", "(propane-2,2-diyl)"),
        ("(1,4-phenylene)", "(1,4-phenylene)"),
        ("cyclohexylidene", "(cyclohexane-1,1-diyl)"),
        ("benzylidene", "(phenylmethylidene)"),
        ("(hexafluoroisopropylidene)", "(1,1,1,3,3,3-hexafluoropropane-2,2-diyl)"),
        ("hexafluoroisopropylidene", "(1,1,1,3,3,3-hexafluoropropane-2,2-diyl)"),
        ("azo", "(diazene-1,2-diyl)"),
    ];
    const UNITS: &[(&str, &str)] = &[
        ("ethanol", "ethan-1-ol"),
        ("propanol", "propan-1-ol"),
        ("ethylamine", "ethan-1-amine"),
        ("ethanamine", "ethan-1-amine"),
        ("propionic acid", "propanoic acid"),
        ("propionate", "propanoate"),
        ("propionitrile", "propanenitrile"),
        ("butyric acid", "butanoic acid"),
        ("acetic acid", "acetic acid"),
        ("acetate", "acetate"),
        ("aniline", "aniline"),
        ("phenol", "phenol"),
        ("benzoic acid", "benzoic acid"),
        ("benzoate", "benzoate"),
        ("pyridine", "pyridine"),
        ("benzaldehyde", "benzaldehyde"),
        ("benzonitrile", "benzonitrile"),
        ("phthalic acid", "benzene-1,2-dicarboxylic acid"),
        ("anisole", "methoxybenzene"),
        ("toluene", "methylbenzene"),
        ("benzene", "benzene"),
        ("(2-nitrobenzoic acid)", "(2-nitrobenzoic acid)"),
        ("(5-nitropyridine)", "(5-nitropyridine)"),
        ("(ethan-1-ol)", "ethan-1-ol"),
        ("(ethanol)", "ethan-1-ol"),
    ];
    let (link, new) = LINKS.iter().filter(|l| text.strip_prefix(l.0).is_some_and(|r| r.starts_with("di") || r.starts_with("bis") || r.starts_with("tri") || r.starts_with("tris"))).max_by_key(|l| l.0.len())?;
    let rest = &text[link.len()..];
    let (many, unit) = [("bis", 2), ("tris", 3), ("di", 2), ("tri", 3)].into_iter().find_map(|(m, n)| rest.strip_prefix(m).filter(|_| n == at.len()).map(|u| (n, u)))?;
    // (Three units on a nitrogen atom only.)
    if (many == 3) != (*link == "nitrilo") {
        return None;
    }
    let bare = if unit.starts_with('(') && crate::readwords::level_end(unit, 1) + 1 == unit.len() { &unit[1..unit.len() - 1] } else { unit };
    let known = UNITS.iter().find(|u| u.0 == unit || u.0 == bare).map(|u| u.1.to_string());
    let unit_now = known.unwrap_or_else(|| bare.to_string());
    let complex = unit_now.starts_with(|c: char| c.is_ascii_digit() || c == '(') || unit_now.contains('-') || unit_now == "methoxybenzene" || unit_now == "methylbenzene" || unit_now == "benzene-1,2-dicarboxylic acid";
    let word = match (complex, many) {
        (true, 2) if unit_now.starts_with("eth") || unit_now.starts_with("prop") => format!("di({unit_now})"),
        (true, 3) if unit_now.starts_with("eth") || unit_now.starts_with("prop") => format!("tri({unit_now})"),
        (true, 2) => format!("bis({})", unit_now.trim_start_matches('(').trim_end_matches(')')),
        (true, _) => format!("tris({})", unit_now.trim_start_matches('(').trim_end_matches(')')),
        (false, 2) => format!("di{unit_now}"),
        (false, _) => format!("tri{unit_now}"),
    };
    let made = format!("{}-{new}{word}", at.join(","));
    (made != low).then_some(made)
}

/// Rings and bridged systems under usual names, with the place of the suffix or the groups:
/// the word, the stem it stands for, and whether "e" ends it.
const RINGS: &[(&str, &str)] = &[
    ("adamantan", "adamantan"),
    ("norbornan", "bicyclo[2.2.1]heptan"),
    ("quinuclidin", "1-azabicyclo[2.2.2]octan"),
    ("tropan", "8-methyl-8-azabicyclo[3.2.1]octan"),
    ("chroman", "3,4-dihydro-2H-1-benzopyran"),
    ("isochroman", "3,4-dihydro-1H-2-benzopyran"),
    ("thiochroman", "3,4-dihydro-2H-1-benzothiopyran"),
];

/// CAS and older names of bridged and saturated rings: "1-adamantanol", "2-norbornanone",
/// "3-quinuclidinol", "5-norbornene-2-carboxylic acid", "5-nitroindan", "4-chromanone",
/// "6-methoxy-1-tetralol", "5-bromo-7-azaindole", "3-methyl-2-pyrazolin-5-one".
pub(crate) fn rings(w: &str) -> Option<String> {
    let low = w.to_ascii_lowercase();
    // Whole parents that only stand for another word.
    const ENDS: &[(&str, &str)] = &[
        ("7-azaindole", "1H-pyrrolo[2,3-b]pyridine"),
        ("6-azaindole", "1H-pyrrolo[2,3-c]pyridine"),
        ("5-azaindole", "1H-pyrrolo[3,2-c]pyridine"),
        ("4-azaindole", "1H-pyrrolo[3,2-b]pyridine"),
        ("7-azaindazole", "1H-pyrazolo[3,4-b]pyridine"),
        ("7-azabenzimidazole", "3H-imidazo[4,5-b]pyridine"),
        ("isochroman", "3,4-dihydro-1H-2-benzopyran"),
        ("isochromane", "3,4-dihydro-1H-2-benzopyran"),
        ("thiochroman", "3,4-dihydro-2H-1-benzothiopyran"),
        ("chroman", "3,4-dihydro-2H-1-benzopyran"),
        ("chromane", "3,4-dihydro-2H-1-benzopyran"),
        ("indan", "2,3-dihydro-1H-indene"),
        ("hydrindane", "octahydro-1H-indene"),
        ("1,3-indandione", "1H-indene-1,3(2H)-dione"),
        ("1,3-indanedione", "1H-indene-1,3(2H)-dione"),
        ("1,2-indanedione", "1H-indene-1,2(3H)-dione"),
        ("1,2-indandione", "1H-indene-1,2(3H)-dione"),
        ("1-indanol", "2,3-dihydro-1H-inden-1-ol"),
        ("2-indanol", "2,3-dihydro-1H-inden-2-ol"),
        ("4-indanol", "2,3-dihydro-1H-inden-4-ol"),
        ("5-indanol", "2,3-dihydro-1H-inden-5-ol"),
        ("1-aminoindan", "2,3-dihydro-1H-inden-1-amine"),
        ("2-aminoindan", "2,3-dihydro-1H-inden-2-amine"),
        ("5-aminoindan", "2,3-dihydro-1H-inden-5-amine"),
        ("α-tetralone", "3,4-dihydronaphthalen-1(2H)-one"),
        ("β-tetralone", "3,4-dihydronaphthalen-2(1H)-one"),
        ("1-tetralol", "1,2,3,4-tetrahydronaphthalen-1-ol"),
        ("2-tetralol", "1,2,3,4-tetrahydronaphthalen-2-ol"),
        ("4-chromanone", "2,3-dihydro-4H-1-benzopyran-4-one"),
        ("3-chromanone", "2H-1-benzopyran-3(4H)-one"),
        ("4-chromanol", "3,4-dihydro-2H-1-benzopyran-4-ol"),
        ("4-thiochromanone", "2,3-dihydro-4H-1-benzothiopyran-4-one"),
        ("thiochroman-4-one", "2,3-dihydro-4H-1-benzothiopyran-4-one"),
        ("9-fluorenol", "9H-fluoren-9-ol"),
        ("9-fluorenylamine", "9H-fluoren-9-amine"),
        ("2-pyrazolin-5-one", "1H-pyrazol-5(4H)-one"),
        ("norbornane-2-carboxylic acid", "bicyclo[2.2.1]heptane-2-carboxylic acid"),
        ("norbornane-2-carbaldehyde", "bicyclo[2.2.1]heptane-2-carbaldehyde"),
        ("norbornan-2-one", "bicyclo[2.2.1]heptan-2-one"),
        ("norbornan-2-ol", "bicyclo[2.2.1]heptan-2-ol"),
        ("2-norbornene", "bicyclo[2.2.1]hept-2-ene"),
        ("5-norbornen-2-ol", "bicyclo[2.2.1]hept-5-en-2-ol"),
        ("5-norbornen-2-one", "bicyclo[2.2.1]hept-5-en-2-one"),
        ("2,5-norbornadiene", "bicyclo[2.2.1]hepta-2,5-diene"),
        ("5-norbornene-2-carboxylic acid", "bicyclo[2.2.1]hept-5-ene-2-carboxylic acid"),
        ("5-norbornene-2-carboxaldehyde", "bicyclo[2.2.1]hept-5-ene-2-carbaldehyde"),
        ("5-norbornene-2-carbaldehyde", "bicyclo[2.2.1]hept-5-ene-2-carbaldehyde"),
        ("5-norbornene-2-carbonitrile", "bicyclo[2.2.1]hept-5-ene-2-carbonitrile"),
        ("5-norbornene-2-methanol", "(bicyclo[2.2.1]hept-5-en-2-yl)methanol"),
        ("5-norbornene-2,3-dicarboxylic acid", "bicyclo[2.2.1]hept-5-ene-2,3-dicarboxylic acid"),
        ("5-norbornene-2,3-dicarboxylic anhydride", "3a,4,7,7a-tetrahydro-4,7-methano-2-benzofuran-1,3-dione"),
        ("3a,4,7,7a-tetrahydro-4,7-methano-1h-indene", "3a,4,7,7a-tetrahydro-1H-4,7-methanoindene"),
        ("3a,4,7,7a-tetrahydro-4,7-methanoindene", "3a,4,7,7a-tetrahydro-1H-4,7-methanoindene"),
        ("3-quinuclidinone", "1-azabicyclo[2.2.2]octan-3-one"),
        ("3-quinuclidinol", "1-azabicyclo[2.2.2]octan-3-ol"),
        ("quinuclidin-3-one", "1-azabicyclo[2.2.2]octan-3-one"),
        ("quinuclidin-3-ol", "1-azabicyclo[2.2.2]octan-3-ol"),
        ("quinuclidin-3-amine", "1-azabicyclo[2.2.2]octan-3-amine"),
        ("quinuclidine", "1-azabicyclo[2.2.2]octane"),
        ("norbornane", "bicyclo[2.2.1]heptane"),
        ("7-oxabenzonorbornadiene", "1,4-dihydro-1,4-epoxynaphthalene"),
        ("oxabenzonorbornadiene", "1,4-dihydro-1,4-epoxynaphthalene"),
        ("benzonorbornadiene", "1,4-dihydro-1,4-methanonaphthalene"),
        ("7-oxanorbornadiene", "7-oxabicyclo[2.2.1]hepta-2,5-diene"),
        ("oxanorbornadiene", "7-oxabicyclo[2.2.1]hepta-2,5-diene"),
        ("7-oxanorbornene", "7-oxabicyclo[2.2.1]hept-2-ene"),
        ("7-oxanorbornane", "7-oxabicyclo[2.2.1]heptane"),
        ("7-azanorbornane", "7-azabicyclo[2.2.1]heptane"),
        ("tropane", "8-methyl-8-azabicyclo[3.2.1]octane"),
        ("caffeine", "1,3,7-trimethyl-3,7-dihydro-1H-purine-2,6-dione"),
        ("theophylline", "1,3-dimethyl-3,7-dihydro-1H-purine-2,6-dione"),
        ("theobromine", "3,7-dimethyl-3,7-dihydro-1H-purine-2,6-dione"),
        ("antipyrine", "1,5-dimethyl-2-phenyl-1,2-dihydro-3H-pyrazol-3-one"),
        ("umbelliferone", "7-hydroxy-2H-1-benzopyran-2-one"),
        ("3-aminoquinuclidine", "1-azabicyclo[2.2.2]octan-3-amine"),
        ("4-phenylurazole", "4-phenyl-1,2,4-triazolidine-3,5-dione"),
        ("urazole", "1,2,4-triazolidine-3,5-dione"),
        ("2-thiobarbituric acid", "2-sulfanylidene-1,3-diazinane-4,6-dione"),
        ("thiobarbituric acid", "2-sulfanylidene-1,3-diazinane-4,6-dione"),
        ("barbituric acid", "1,3-diazinane-2,4,6-trione"),
        ("2-thiouracil", "2-sulfanylidene-2,3-dihydropyrimidin-4(1H)-one"),
        ("4-thiouracil", "4-sulfanylidene-3,4-dihydropyrimidin-2(1H)-one"),
        ("dithiouracil", "pyrimidine-2,4(1H,3H)-dithione"),
        ("2-benzoxazolinone", "1,3-benzoxazol-2(3H)-one"),
        ("2-benzothiazolinone", "1,3-benzothiazol-2(3H)-one"),
        ("2-benzimidazolinone", "1,3-dihydro-2H-benzimidazol-2-one"),
    ];
    if let Some((word, new)) = ENDS.iter().filter(|e| low.ends_with(e.0)).max_by_key(|e| e.0.len()) {
        let head = &w[..w.len() - word.len()];
        // The number of the word itself follows a hyphen or stands first.
        if head.is_empty() || head.ends_with('-') || word.starts_with(|c: char| c.is_ascii_alphabetic()) && !head.ends_with(|c: char| c.is_ascii_digit()) {
            let bare = head.strip_suffix('-').unwrap_or(head);
            if !bare.is_empty() {
                let ps = parts(bare)?;
                // (Groups on a double bond, "5-ethylidene-2-norbornene", are certain here too.)
                let known = |p: &Part| if p.at.len() == 1 && ["ethylidene", "methylidene", "methylene", "vinyl", "isopropylidene"].contains(&p.group.to_ascii_lowercase().as_str()) { Some(p.clone()) } else { certain(p) };
                if ps.iter().any(|p| p.at.is_empty() || known(p).is_none()) {
                    return None;
                }
                // (The hydrogen of these rings goes where the name's own group is.)
                let ps: Vec<Part> = ps.iter().filter_map(known).collect();
                if new.starts_with('(') {
                    return None;
                }
                return Some(set_before(&joined(&ps), new));
            }
            return Some(new.to_string());
        }
    }
    // "1,3-dimethylxanthine": the hydrogen atoms follow the groups on nitrogen.
    if let Some(h) = low.strip_suffix("xanthine").and_then(|h| h.strip_suffix('-').or(Some(h))).filter(|h| !h.is_empty()) {
        let ps = parts(h)?;
        if ps.iter().any(|p| p.at.is_empty() || certain(p).is_none()) {
            return None;
        }
        let nine = ps.iter().any(|p| p.at.iter().any(|l| l == "9"));
        return Some(format!("{}-{}-dihydro-1H-purine-2,6-dione", joined(&ps), if nine { "3,9" } else { "3,7" }));
    }
    // "1-adamantanol", "2-norbornanone": the number of the suffix.
    for (word, stem) in RINGS {
        let Some(k) = low.find(word) else { continue };
        let head = low[..k].strip_suffix('-').unwrap_or("");
        let l = head.rsplit('-').next().unwrap_or("");
        if l.is_empty() || !l.chars().all(|c| c.is_ascii_digit()) {
            continue;
        }
        let rest = &low[k + word.len()..];
        const ENDINGS: &[(&str, &str)] = &[
            ("ol", "ol"), ("one", "one"), ("amine", "amine"), ("ecarboxylic acid", "carboxylic acid"), ("ecarboxylate", "carboxylate"), ("ecarbonyl", "carbonyl"),
            ("ecarboxamide", "carboxamide"), ("ecarbonitrile", "carbonitrile"), ("ecarboxaldehyde", "carbaldehyde"), ("ethiol", "thiol"),
        ];
        let Some((e, new)) = ENDINGS.iter().find(|x| x.0 == rest) else { continue };
        if stem.contains("dihydro") {
            return None;
        }
        let before = w[..head.len() - l.len()].trim_end_matches('-');
        let parent = format!("{stem}{}-{l}-{new}", if e.starts_with('e') { "e" } else { "" });
        return Some(set_before(before, &parent));
    }
    None
}

/// What is drawn from the parts of a name: ions, adducts, derivatives of a carbonyl group or of
/// a polyol, oxides, nitrosamines.
pub(crate) fn drawn(name: &str, reader: Reader) -> Option<Doc> {
    let low = name.to_lowercase();
    if let Some(d) = whole_drawn(&low, reader) {
        return Some(d);
    }
    if low.contains(';') {
        return components(name, reader);
    }
    salt(&low, reader)
        .or_else(|| crate::readcomplex::read(&low).and_then(|s| smiles(&s)))
        .or_else(|| nitroso(&low))
        .or_else(|| ethanolamine(&low))
        .or_else(|| metal_alkyl(&low))
        .or_else(|| with_acid(name, reader))
        .or_else(|| carbodiimide(&low))
        .or_else(|| of_carbonyl(name, reader))
        .or_else(|| of_polyol(name, reader))
        .or_else(|| crate::oldphosphorus::drawn(name, reader))
        .or_else(|| ring_oxide(name, reader))
        .or_else(|| azoxy(&low))
        .or_else(|| crate::readstereo::words_in_front(name, reader))
        .or_else(|| crate::readunits::dioxy_ring(name, reader))
        .or_else(|| crate::readunits::metal_ester(name, reader))
        .or_else(|| crate::readunits::units(name, reader))
        .or_else(|| crate::readunits::esters(name, reader))
}

fn smiles(s: &str) -> Option<Doc> {
    formats::parse_smiles(s).ok()
}

/// A hydrogen halide or water stands beside the compound as it is.
const BESIDE: [(&str, &str, usize); 11] = [
    ("hydrochloride", "Cl", 1), ("dihydrochloride", "Cl", 2), ("trihydrochloride", "Cl", 3), ("tetrahydrochloride", "Cl", 4), ("hydrobromide", "Br", 1), ("dihydrobromide", "Br", 2),
    ("hydroiodide", "I", 1), ("hydrate", "O", 1), ("monohydrate", "O", 1), ("dihydrate", "O", 2), ("trihydrate", "O", 3),
];

/// A sugar with water or a hydrogen halide beside it keeps its configuration: "D-glucose
/// monohydrate", "D-glucosamine hydrochloride".
pub(crate) fn beside_sugar(name: &str) -> Option<Doc> {
    let (sugar, last) = name.trim().rsplit_once(' ')?;
    let (_, other, n) = BESIDE.iter().find(|x| x.0 == last)?;
    let d = crate::carbohydrate::read(sugar)?;
    smiles(&format!("{}{}", formats::write_smiles_stereo(&d), format!(".{other}").repeat(*n)))
}

/// Bases whose sulfate has two molecules of them.
const TWO_TO_ONE: [&str; 14] = [
    "atropine", "hyoscyamine", "morphine", "codeine", "quinine", "quinidine", "cinchonine", "cinchonidine", "strychnine", "brucine", "adenine", "ephedrine", "pseudoephedrine", "nicotine",
];

/// A usual name with the configuration it stands for, alone, beside a hydrogen halide or water,
/// or as a sulfate: "cholesterol", "quinine hydrochloride", "atropine sulfate".
pub(crate) fn with_configuration(low: &str, reader: Reader) -> Option<Doc> {
    // (A name says "racemic", which a structure code cannot.)
    if let Some(n) = crate::usualnames::configured(low).filter(|n| !n.starts_with("smi:")) {
        return reader(n);
    }
    let find = |t: &str| match crate::usualnames::configured(t)?.strip_prefix("smi:") {
        Some(s) => Some(s.to_string()),
        None => reader(crate::usualnames::configured(t)?).map(|d| formats::write_smiles_stereo(&d)),
    };
    if let Some(s) = find(low) {
        return smiles(&s);
    }
    let (base, last) = low.rsplit_once(' ')?;
    if last == "sulfate" && TWO_TO_ONE.contains(&base) {
        let s = find(base)?;
        return smiles(&format!("{s}.{s}.OS(O)(=O)=O"));
    }
    let (_, other, n) = BESIDE.iter().find(|x| x.0 == last)?;
    beside(&find(base)?, other, *n)
}

/// A compound with an acid or water beside it.
fn beside(base: &str, other: &str, n: usize) -> Option<Doc> {
    let charge = smiles(base)?.atoms.iter().map(|a| a.charge as i32).sum();
    smiles(&crate::names::with_adducts(base, charge, &format!(".{other}").repeat(n)))
}

/// The whole names that are given by their structure, alone or before "hydrochloride".
fn whole_drawn(low: &str, reader: Reader) -> Option<Doc> {
    let find = |t: &str| usual_name(t).and_then(|n| n.strip_prefix("smi:"));
    if let Some(s) = find(low) {
        return smiles(s);
    }
    let (head, last) = low.rsplit_once(' ')?;
    let s = find(head)?;
    (AFTER.contains(&last) && !unknown_share(head, last)).then_some(())?;
    if let Some((_, other, n)) = BESIDE.iter().find(|x| x.0 == last) {
        return beside(s, other, *n);
    }
    let own = crate::names::structure_names(&smiles(s)?).0?;
    reader(&format!("{own} {last}"))
}

/// A name of several components with semicolons between them, as PubChem writes salts and
/// mixtures: "sodium;benzoate", "disodium;(E)-but-2-enedioate", "acetic acid;ethanamine",
/// "2-(dimethylamino)ethanol;hydrochloride". Each part is read by itself; the charges must add
/// up to nothing.
fn components(name: &str, reader: Reader) -> Option<Doc> {
    let mut list: Vec<Doc> = Vec::new();
    for part in name.split(';') {
        let t = part.trim();
        if t.is_empty() {
            return None;
        }
        let low = t.to_lowercase();
        const TIMES: [(&str, usize); 9] = [("di", 2), ("tri", 3), ("tetra", 4), ("penta", 5), ("hexa", 6), ("hepta", 7), ("octa", 8), ("nona", 9), ("deca", 10)];
        let (n, bare) = TIMES.into_iter().find_map(|(m, n)| low.strip_prefix(m).filter(|r| COMPONENTS.iter().any(|c| c.0 == *r)).map(|r| (n, r.to_string()))).unwrap_or((1, low.clone()));
        if let Some((_, s)) = COMPONENTS.iter().find(|c| c.0 == bare) {
            for _ in 0..n {
                list.push(smiles(s)?);
            }
            continue;
        }
        if let Some(d) = reader(t).or_else(|| crate::readmore::read(t, reader)) {
            list.push(d);
            continue;
        }
        // "zinc;diacetate", "calcium;bis(2-hydroxypropanoate)": so many of one ion.
        let (n, one) = [("bis(", 2), ("tris(", 3), ("tetrakis(", 4)].into_iter().find_map(|(m, n)| low.strip_prefix(m).and_then(|r| r.strip_suffix(')')).map(|r| (n, &t[m.len()..m.len() + r.len()]))).or_else(|| TIMES.into_iter().find_map(|(m, n)| low.strip_prefix(m).map(|r| (n, &t[t.len() - r.len()..]))))?;
        let d = reader(one).or_else(|| crate::readmore::read(one, reader)).filter(|d| d.atoms.iter().map(|a| a.charge as i32).sum::<i32>() != 0)?;
        for _ in 0..n {
            list.push(d.clone());
        }
    }
    let charge: i32 = list.iter().flat_map(|d| d.atoms.iter()).map(|a| a.charge as i32).sum();
    if list.len() < 2 || charge != 0 {
        return None;
    }
    let mut out = list[0].clone();
    for d in &list[1..] {
        let (a, b) = (out.bounds_of(None)?, d.bounds_of(None)?);
        out.merge(d, egui::vec2(a.max.x + crate::doc::BOND_LEN * 1.5 - b.min.x, a.center().y - b.center().y));
    }
    Some(out)
}

/// The words PubChem has for the small parts of a salt.
const COMPONENTS: &[(&str, &str)] = &[
    ("sodium", "[Na+]"),
    ("potassium", "[K+]"),
    ("lithium", "[Li+]"),
    ("cesium", "[Cs+]"),
    ("caesium", "[Cs+]"),
    ("rubidium", "[Rb+]"),
    ("silver", "[Ag+]"),
    ("magnesium", "[Mg+2]"),
    ("calcium", "[Ca+2]"),
    ("barium", "[Ba+2]"),
    ("strontium", "[Sr+2]"),
    ("zinc", "[Zn+2]"),
    ("copper", "[Cu+2]"),
    ("iron(2+)", "[Fe+2]"),
    ("iron(3+)", "[Fe+3]"),
    ("cobalt(2+)", "[Co+2]"),
    ("nickel(2+)", "[Ni+2]"),
    ("manganese(2+)", "[Mn+2]"),
    ("copper(1+)", "[Cu+]"),
    ("lead(2+)", "[Pb+2]"),
    ("aluminum", "[Al+3]"),
    ("aluminium", "[Al+3]"),
    ("azanium", "[NH4+]"),
    ("azane", "N"),
    ("hydron", "[H+]"),
    ("chloride", "[Cl-]"),
    ("bromide", "[Br-]"),
    ("iodide", "[I-]"),
    ("fluoride", "[F-]"),
    ("hydroxide", "[OH-]"),
    ("hydrochloride", "Cl"),
    ("hydrobromide", "Br"),
    ("hydroiodide", "I"),
    ("hydrofluoride", "F"),
    ("hydrate", "O"),
    ("sulfate", "[O-]S(=O)(=O)[O-]"),
    ("nitrate", "[O-][N+](=O)[O-]"),
    ("phosphate", "[O-]P(=O)([O-])[O-]"),
    ("carbonate", "[O-]C(=O)[O-]"),
    ("perchlorate", "[O-]Cl(=O)(=O)=O"),
    ("trifluoromethanesulfonate", "[O-]S(=O)(=O)C(F)(F)F"),
    ("tetrafluoroborate", "F[B-](F)(F)F"),
    ("hexafluorophosphate", "F[P-](F)(F)(F)(F)F"),
];

/// Metals of one charge, and what they stand for.
const CATIONS: &[(&str, &str, i32)] = &[
    ("lithium", "[Li+]", 1),
    ("sodium", "[Na+]", 1),
    ("potassium", "[K+]", 1),
    ("caesium", "[Cs+]", 1),
    ("cesium", "[Cs+]", 1),
    ("rubidium", "[Rb+]", 1),
    ("silver", "[Ag+]", 1),
    ("copper(i)", "[Cu+]", 1),
    ("ammonium", "[NH4+]", 1),
    ("calcium", "[Ca+2]", 2),
    ("magnesium", "[Mg+2]", 2),
    ("barium", "[Ba+2]", 2),
    ("zinc", "[Zn+2]", 2),
];

/// Anions the salts' reader does not know.
const ANIONS: &[(&str, &str, i32)] = &[
    ("dicyanamide", "N#C[N-]C#N", 1),
    ("cyanamide", "[N-]=C=[N-]", 2),
    ("hydrogen cyanamide", "N#C[NH-]", 1),
    ("tricyanomethanide", "N#C[C-](C#N)C#N", 1),
    ("triethylborohydride", "CC[BH-](CC)CC", 1),
    ("tri-sec-butylborohydride", "CCC(C)[BH-](C(C)CC)C(C)CC", 1),
    ("trimethoxyborohydride", "CO[BH-](OC)OC", 1),
    ("tetraphenylborate", "c1ccc(cc1)[B-](c1ccccc1)(c1ccccc1)c1ccccc1", 1),
    ("tetrakis(pentafluorophenyl)borate", "Fc1c(F)c(F)c(c(F)c1F)[B-](c1c(F)c(F)c(F)c(F)c1F)(c1c(F)c(F)c(F)c(F)c1F)c1c(F)c(F)c(F)c(F)c1F", 1),
    ("imidazolide", "c1c[n-]cn1", 1),
    ("imidazolate", "c1c[n-]cn1", 1),
    ("pyrazolide", "c1cc[n-]n1", 1),
    ("pyrazolate", "c1cc[n-]n1", 1),
    ("pyrrolide", "c1cc[n-]c1", 1),
    ("indolide", "c1ccc2[n-]ccc2c1", 1),
    ("carbazolide", "c1ccc2c(c1)[n-]c1ccccc12", 1),
    ("benzotriazolide", "c1ccc2[n-]nnc2c1", 1),
    ("tetrazolide", "[n-]1cnnn1", 1),
    ("pyrrolidide", "C1CC[N-]C1", 1),
    ("piperidide", "C1CC[N-]CC1", 1),
    ("morpholide", "C1COCC[N-]1", 1),
    ("cyclopentadienide", "c1cc[cH-]c1", 1),
    ("cyclopentadienylide", "c1cc[cH-]c1", 1),
    ("fluorenide", "c1ccc2c(c1)[cH-]c1ccccc12", 1),
    ("indenide", "c1ccc2[cH-]ccc2c1", 1),
    ("di-tert-butylphosphide", "CC(C)(C)[P-]C(C)(C)C", 1),
    ("dicyclohexylphosphide", "C1CCCCC1[P-]C1CCCCC1", 1),
    ("diphenylphosphide", "c1ccc(cc1)[P-]c1ccccc1", 1),
    ("diethylphosphide", "CC[P-]CC", 1),
    ("dimethylphosphide", "C[P-]C", 1),
    ("chlorochromate", "[O-][Cr](Cl)(=O)=O", 1),
    ("fluorochromate", "[O-][Cr](F)(=O)=O", 1),
    ("bromochromate", "[O-][Cr](Br)(=O)=O", 1),
    ("dichromate", "[O-][Cr](=O)(=O)O[Cr]([O-])(=O)=O", 2),
    ("phenylacetylide", "[C-]#Cc1ccccc1", 1),
    ("acetylide", "[C-]#C", 1),
    ("(trimethylsilyl)acetylide", "[C-]#C[Si](C)(C)C", 1),
    ("trimethylsilylacetylide", "[C-]#C[Si](C)(C)C", 1),
    ("propynide", "[C-]#CC", 1),
    ("methylacetylide", "[C-]#CC", 1),
    ("ethoxyacetylide", "[C-]#COCC", 1),
    ("thiophenolate", "[S-]c1ccccc1", 1),
    ("thiophenoxide", "[S-]c1ccccc1", 1),
    ("thiomethoxide", "C[S-]", 1),
    ("thioethoxide", "CC[S-]", 1),
    ("selenophenolate", "[Se-]c1ccccc1", 1),
    ("bis(trifluoromethanesulfonyl)imide", "FC(F)(F)S(=O)(=O)[N-]S(=O)(=O)C(F)(F)F", 1),
    ("bis(trifluoromethylsulfonyl)imide", "FC(F)(F)S(=O)(=O)[N-]S(=O)(=O)C(F)(F)F", 1),
    ("triflimide", "FC(F)(F)S(=O)(=O)[N-]S(=O)(=O)C(F)(F)F", 1),
    ("bis(fluorosulfonyl)imide", "FS(=O)(=O)[N-]S(=O)(=O)F", 1),
    ("dibenzenesulfonimide", "O=S(=O)([N-]S(=O)(=O)c1ccccc1)c1ccccc1", 1),
    ("acetylacetonate", "CC(=O)C=C([O-])C", 1),
    ("chloramine t", "Cc1ccc(cc1)S(=O)(=O)[N-]Cl", 1),
    ("difluorotriphenylsilicate", "F[Si-](F)(c1ccccc1)(c1ccccc1)c1ccccc1", 1),
    ("triphenyldifluorosilicate", "F[Si-](F)(c1ccccc1)(c1ccccc1)c1ccccc1", 1),
    ("difluorotri(phenyl)silanuide", "F[Si-](F)(c1ccccc1)(c1ccccc1)c1ccccc1", 1),
    ("difluorotrimethylsilicate", "C[Si-](C)(C)(F)F", 1),
    ("trimethyldifluorosilicate", "C[Si-](C)(C)(F)F", 1),
    ("difluorotri(methyl)silanuide", "C[Si-](C)(C)(F)F", 1),
    ("tribromide", "Br[Br-]Br", 1),
    ("triiodide", "I[I-]I", 1),
    ("tetrahydroborate", "[BH4-]", 1),
    ("tetrahydroaluminate", "[AlH4-]", 1),
    ("metavanadate", "[O-][V](=O)=O", 1),
    ("selenocyanate", "N#C[Se-]", 1),
    ("picrate", "[O-]c1c(cc(cc1[N+](=O)[O-])[N+](=O)[O-])[N+](=O)[O-]", 1),
    ("bitartrate", "OC(C(O)C(=O)O)C(=O)[O-]", 1),
    ("hexamethyldisilazane", "C[Si](C)(C)[N-][Si](C)(C)C", 1),
];

/// Salts of anions with usual names, and the adducts sold under two names: "sodium
/// dicyanamide", "pyridinium chlorochromate", "lithium phenylacetylide", "chloramine T".
fn salt(low: &str, reader: Reader) -> Option<Doc> {
    const PAIRS: &[(&str, &str)] = &[
        ("chloramine t", "[Na+].Cc1ccc(cc1)S(=O)(=O)[N-]Cl"),
        ("chloramine-t", "[Na+].Cc1ccc(cc1)S(=O)(=O)[N-]Cl"),
        ("chloramine b", "[Na+].c1ccc(cc1)S(=O)(=O)[N-]Cl"),
        ("chloramine-b", "[Na+].c1ccc(cc1)S(=O)(=O)[N-]Cl"),
        ("choline chloride", "C[N+](C)(C)CCO.[Cl-]"),
        ("choline bromide", "C[N+](C)(C)CCO.[Br-]"),
        ("choline iodide", "C[N+](C)(C)CCO.[I-]"),
        ("choline hydroxide", "C[N+](C)(C)CCO.[OH-]"),
        ("choline bitartrate", "C[N+](C)(C)CCO.OC(C(O)C(=O)O)C(=O)[O-]"),
        ("acetylcholine chloride", "CC(=O)OCC[N+](C)(C)C.[Cl-]"),
        ("acetylcholine bromide", "CC(=O)OCC[N+](C)(C)C.[Br-]"),
        ("acetylcholine iodide", "CC(=O)OCC[N+](C)(C)C.[I-]"),
        ("betaine", "C[N+](C)(C)CC(=O)[O-]"),
        ("glycine betaine", "C[N+](C)(C)CC(=O)[O-]"),
        ("betaine hydrochloride", "C[N+](C)(C)CC(=O)O.[Cl-]"),
        ("hydroxylamine sulfate", "NO.NO.OS(O)(=O)=O"),
        ("hydroxylammonium sulfate", "[NH3+]O.[NH3+]O.[O-]S(=O)(=O)[O-]"),
        ("hydroxylammonium chloride", "[Cl-].[NH3+]O"),
        ("hydroxylamine-o-sulfonic acid", "NOS(O)(=O)=O"),
        ("hydrazine sulfate", "NN.OS(O)(=O)=O"),
        ("hydrazinium sulfate", "NN.OS(O)(=O)=O"),
        ("hydrazine hydrate", "NN.O"),
        ("hydrazine monohydrate", "NN.O"),
        ("urea hydrogen peroxide", "NC(N)=O.OO"),
        ("carbamide peroxide", "NC(N)=O.OO"),
        ("triethylamine trihydrofluoride", "F.F.F.CCN(CC)CC"),
        ("boron trifluoride etherate", "F[B-](F)(F)[O+](CC)CC"),
        ("boron trifluoride diethyl etherate", "F[B-](F)(F)[O+](CC)CC"),
        ("boron trifluoride diethyl ether complex", "F[B-](F)(F)[O+](CC)CC"),
        ("diquat", "c1cc[n+]2CC[n+]3ccccc3-c2c1"),
        ("6h,7h-5λ⁵,8λ⁵-dipyrido[1,2-a:2',1'-c]pyrazine-5,8-diylium", "c1cc[n+]2CC[n+]3ccccc3-c2c1"),
        ("6,7-dihydrodipyrido[1,2-a:2',1'-c]pyrazine-5,8-diium", "c1cc[n+]2CC[n+]3ccccc3-c2c1"),
        ("6,7-dihydrodipyrido[1,2-a:2',1'-c]pyrazinediium", "c1cc[n+]2CC[n+]3ccccc3-c2c1"),
        ("1,1'-ethylene-2,2'-bipyridinium", "c1cc[n+]2CC[n+]3ccccc3-c2c1"),
        ("1,1'-ethylene-2,2'-bipyridyldiylium", "c1cc[n+]2CC[n+]3ccccc3-c2c1"),
        ("diquat dibromide", "[Br-].[Br-].c1cc[n+]2CC[n+]3ccccc3-c2c1"),
        ("paraquat", "C[n+]1ccc(cc1)-c1cc[n+](C)cc1"),
        ("paraquat dichloride", "[Cl-].[Cl-].C[n+]1ccc(cc1)-c1cc[n+](C)cc1"),
        ("methyl viologen", "C[n+]1ccc(cc1)-c1cc[n+](C)cc1"),
        ("methyl viologen dichloride", "[Cl-].[Cl-].C[n+]1ccc(cc1)-c1cc[n+](C)cc1"),
        ("ethyl viologen", "CC[n+]1ccc(cc1)-c1cc[n+](CC)cc1"),
        ("benzyl viologen", "c1ccccc1C[n+]1ccc(cc1)-c1cc[n+](Cc2ccccc2)cc1"),
        ("tropylium tetrafluoroborate", "F[B-](F)(F)F.c1ccc[cH+]cc1"),
    ];
    if let Some((_, s)) = PAIRS.iter().find(|p| p.0 == low) {
        return smiles(s);
    }
    // The salts of diquat and paraquat, under any of their names.
    if let Some((front, x)) = [(" dibromide", "[Br-]"), (" dichloride", "[Cl-]"), (" diiodide", "[I-]"), (" diperchlorate", "[O-]Cl(=O)(=O)=O"), (" bis(hexafluorophosphate)", "F[P-](F)(F)(F)(F)F")].into_iter().find_map(|(e, x)| low.strip_suffix(e).map(|f| (f, x))) {
        if let Some((_, s)) = PAIRS.iter().find(|p| p.0 == front && p.1.matches("[n+]").count() == 2 && !p.1.contains('.')) {
            return smiles(&format!("{x}.{x}.{s}"));
        }
    }
    // "borane dimethyl sulfide complex", "borane-tetrahydrofuran complex": the donor's atom is
    // joined to boron (P-68.1.6).
    if let Some(donor) = low.strip_suffix(" complex").and_then(|t| t.strip_prefix("borane")).map(|t| t.trim_start_matches([' ', '-', '·'])) {
        let on = match donor {
            "dimethyl sulfide" | "methyl sulfide" | "dimethylsulfide" => "[BH3-][S+](C)C",
            "tetrahydrofuran" | "thf" => "[BH3-][O+]1CCCC1",
            "pyridine" => "[BH3-][n+]1ccccc1",
            "triethylamine" => "[BH3-][N+](CC)(CC)CC",
            "trimethylamine" => "[BH3-][N+](C)(C)C",
            "dimethylamine" => "[BH3-][NH+](C)C",
            "tert-butylamine" => "[BH3-][NH2+]C(C)(C)C",
            "morpholine" => "[BH3-][NH+]1CCOCC1",
            "ammonia" => "[BH3-][NH3+]",
            "triphenylphosphine" => "[BH3-][P+](c1ccccc1)(c1ccccc1)c1ccccc1",
            _ => return None,
        };
        return smiles(on);
    }
    let (front, back) = low.split_once(' ')?;
    // "atropine sulfate": two molecules of a base that takes up one hydrogen ion.
    if back == "sulfate" && TWO_TO_ONE.contains(&front) {
        let base = formats::write_smiles_stereo(&reader(front).or_else(|| crate::readmore::read(front, reader))?);
        return smiles(&format!("{base}.{base}.OS(O)(=O)=O"));
    }
    // "nitronium hexafluorophosphate", "nitrosonium tetrafluoroborate".
    if let Some((_, cation)) = [("nitronium", "O=[N+]=O"), ("nitrosonium", "N#[O+]")].iter().find(|c| c.0 == front) {
        let salt = formats::write_smiles(&reader(&format!("sodium {back}"))?);
        return (salt.matches("[Na+]").count() == 1).then(|| smiles(&salt.replace("[Na+]", cation)))?;
    }
    let (_, anion, q) = ANIONS.iter().find(|a| a.0 == back)?;
    if let Some((_, cation, p)) = CATIONS.iter().find(|c| c.0 == front) {
        let (n, m) = match (p, q) {
            (1, 1) | (2, 2) => (1, 1),
            (1, 2) => (2, 1),
            (2, 1) => (1, 2),
            _ => return None,
        };
        return smiles(&std::iter::repeat_n(*cation, n).chain(std::iter::repeat_n(*anion, m)).collect::<Vec<_>>().join("."));
    }
    // A cation the reader knows: "pyridinium", "tetrabutylammonium".
    if !front.ends_with("ium") {
        return None;
    }
    let cation = reader(front).filter(|d| d.atoms.iter().map(|a| a.charge as i32).sum::<i32>() == 1 && d.fragments().len() == 1)?;
    let cation = formats::write_smiles_stereo(&cation);
    smiles(&std::iter::repeat_n(cation.as_str(), *q as usize).chain([*anion]).collect::<Vec<_>>().join("."))
}

/// Nitrosamines, nitramines and chloramines named as amines: "N-nitrosodimethylamine",
/// "dimethylnitrosamine", "dimethylnitramine", "N-nitrosodiethanolamine". The groups before
/// "amine" and the nitroso group are all on the one nitrogen atom, which has three bonds.
fn nitroso(low: &str) -> Option<Doc> {
    // "nitrosodimethylamine": with two alkyl groups there is no place for it but nitrogen.
    if let Some(h) = low.strip_prefix("nitroso").and_then(|h| h.strip_suffix("amine")).filter(|h| ["dimethyl", "diethyl", "dipropyl", "dibutyl", "diisopropyl", "di-n-propyl", "di-n-butyl", "diethanol"].contains(h)) {
        return nitroso(&format!("n-nitroso{h}amine"));
    }
    const FIRST: &[(&str, &str)] = &[("n-nitroso", "O=NN"), ("n-nitro", "[O-][N+](=O)N"), ("n-chloro", "ClN"), ("n-bromo", "BrN")];
    const LAST: &[(&str, &str)] = &[("nitrosamine", "O=NN"), ("nitramine", "[O-][N+](=O)N"), ("chloramine", "ClN")];
    let of = |groups: &str, start: &str, least: usize| -> Option<Doc> {
        let groups = groups.strip_prefix("n,n-").unwrap_or(groups).trim_start_matches('-');
        if groups.starts_with("n-") || groups.starts_with("bis(2-chloro") && start == "ClN" {
            return None;
        }
        // ("methylethyl": a methyl and an ethyl group.)
        let known = if groups == "diethanol" { Some(vec!["CCO".to_string(), "CCO".to_string()]) } else { crate::readwords::groups_of(&plain_alkyls(groups)) };
        let gs = match known {
            // (A nitramine may have one group: "butylnitramine" has, "ethylmethylnitramine" not.)
            Some(gs) if gs.len() == 1 && least == 1 && !groups.contains('(') => run_of_groups(&plain_alkyls(groups), 2).unwrap_or(gs),
            Some(gs) if gs.len() != 1 || least != 2 => gs,
            _ => run_of_groups(&plain_alkyls(groups), 2)?,
        };
        (gs.len() >= least && gs.len() <= 2).then_some(())?;
        smiles(&format!("{start}{}", gs.iter().map(|g| format!("({g})")).collect::<String>()))
    };
    if low.contains(' ') {
        return None;
    }
    if let Some((h, start)) = FIRST.iter().find_map(|(f, s)| low.strip_prefix(f).map(|h| (h, *s))) {
        // (Two groups: "N-nitrosomethylamine" may leave one out.)
        return of(h.strip_suffix("amine")?, start, 2);
    }
    let (h, start) = LAST.iter().find_map(|(e, s)| low.strip_suffix(e).map(|h| (h, *s)))?;
    if h.is_empty() || start == "ClN" && !h.ends_with("yl") {
        return None;
    }
    // ("methylnitramine" has a hydrogen atom; a nitrosamine with one is not met.)
    of(h, start, if start == "O=NN" { 2 } else { 1 })
}

/// Simple groups written one after another, `need` of them in all: "trimethylvinyl" with four
/// is three methyl groups and a vinyl group. None where the word can be cut in several ways.
fn run_of_groups(word: &str, need: usize) -> Option<Vec<String>> {
    const SIMPLE: &[&str] = &[
        "methyl", "ethyl", "propyl", "isopropyl", "butyl", "isobutyl", "sec-butyl", "tert-butyl", "pentyl", "hexyl", "octyl", "cyclopropyl", "cyclopentyl", "cyclohexyl", "phenyl", "benzyl", "vinyl",
        "ethenyl", "allyl", "ethynyl", "phenylethynyl",
    ];
    fn go(rest: &str, need: usize, now: &mut Vec<String>, all: &mut Vec<Vec<String>>) {
        let rest = rest.trim_start_matches('-');
        if rest.is_empty() {
            if need == 0 {
                let mut v = now.clone();
                v.sort();
                all.push(v);
            }
            return;
        }
        for (m, n) in [("", 1), ("di", 2), ("tri", 3), ("tetra", 4), ("bis", 2), ("tris", 3)] {
            let Some(r) = rest.strip_prefix(m).filter(|_| n <= need) else { continue };
            let r = r.trim_start_matches('-');
            let ends: Vec<(&str, &str)> = if r.starts_with('(') {
                let e = crate::readwords::level_end(r, 1);
                if e < r.len() { vec![(&r[1..e], &r[e + 1..])] } else { Vec::new() }
            } else {
                SIMPLE.iter().filter_map(|g| r.strip_prefix(g).map(|t| (*g, t))).collect()
            };
            for (g, tail) in ends {
                let Some(found) = crate::readwords::groups_of(g).filter(|v| v.len() == 1) else { continue };
                for _ in 0..n {
                    now.push(found[0].clone());
                }
                go(tail, need - n, now, all);
                now.truncate(now.len() - n);
            }
        }
    }
    let mut all = Vec::new();
    go(word, need, &mut Vec::new(), &mut all);
    all.sort();
    all.dedup();
    <[Vec<String>; 1]>::try_from(all).ok().map(|[v]| v)
}

/// Compounds named after the metal: "trimethylvinyltin", "allyltributyltin", "tetraethyl lead",
/// "butyldimethyltin chloride", "hexamethylditin", "dimethylmercury", "phenylmercury acetate"
/// (P-69.2.2, older names).
fn metal_alkyl(low: &str) -> Option<Doc> {
    // "phenylmagnesium bromide", "(4-fluorophenyl)magnesium bromide": one group and the halogen
    // on the metal, as Formula draws and names them.
    if let Some((g, x)) = low.split_once("magnesium ") {
        let x = [("chloride", "Cl"), ("bromide", "Br"), ("iodide", "I")].into_iter().find(|h| h.0 == x)?.1;
        let g = g.trim_end_matches(' ');
        let g = if g.starts_with('(') && crate::readwords::level_end(g, 1) + 1 == g.len() { &g[1..g.len() - 1] } else { g };
        let gs = crate::readwords::groups_of(g)?;
        let [g] = &gs[..] else { return None };
        return smiles(&format!("[Mg]({x}){g}"));
    }
    let low = low.replace(" lead", "lead").replace(" tin", "tin");
    let (word, class) = low.split_once(' ').unwrap_or((low.as_str(), ""));
    let (h, el, bonds) = [("tin", "Sn", 4), ("lead", "Pb", 4), ("mercury", "Hg", 2), ("cadmium", "Cd", 2)].into_iter().find_map(|(m, e, n)| word.strip_suffix(m).map(|h| (h, e, n)))?;
    if class.is_empty() {
        if let Some(h) = h.strip_suffix("di").and_then(|h| h.strip_prefix("hexa")) {
            // "hexamethylditin": six groups on two atoms.
            let gs = crate::readwords::groups_of(h).filter(|g| g.len() == 1)?;
            return smiles(&format!("[{el}]({0})({0})({0})[{el}]({0})({0}){0}", gs[0]));
        }
        let gs = run_of_groups(h, bonds)?;
        return smiles(&format!("[{el}]{}", gs.iter().map(|g| format!("({g})")).collect::<String>()));
    }
    let (n, x) = match class {
        "chloride" => (1, "Cl"),
        "bromide" => (1, "Br"),
        "iodide" => (1, "I"),
        "fluoride" => (1, "F"),
        "hydride" => (1, ""),
        "hydroxide" => (1, "O"),
        "azide" => (1, "N=[N+]=[N-]"),
        "cyanide" => (1, "C#N"),
        "acetate" => (1, "OC(C)=O"),
        "triflate" => (1, "OS(=O)(=O)C(F)(F)F"),
        "methoxide" => (1, "OC"),
        "dichloride" => (2, "Cl"),
        "dibromide" => (2, "Br"),
        "diacetate" => (2, "OC(C)=O"),
        "dihydride" => (2, ""),
        "dilaurate" => (2, "OC(=O)CCCCCCCCCCC"),
        "trichloride" => (3, "Cl"),
        _ => return None,
    };
    let gs = run_of_groups(h, bonds.checked_sub(n).filter(|n| *n > 0)?)?;
    let on: String = gs.iter().map(|g| format!("({g})")).chain((0..n).filter(|_| !x.is_empty()).map(|_| format!("({x})"))).collect();
    let held = if !x.is_empty() { String::new() } else if n > 1 { format!("H{n}") } else { "H".to_string() };
    smiles(&format!("[{el}{held}]{on}"))
}

/// Ethanolamines with groups on the nitrogen atom: "N,N-dimethylethanolamine",
/// "N-methyldiethanolamine", "N-acetylethanolamine".
fn ethanolamine(low: &str) -> Option<Doc> {
    let (low, acid) = match low.strip_suffix(" hydrochloride") {
        Some(h) => (h, "Cl."),
        None => (low, ""),
    };
    let (h, arms) = low.strip_suffix("diethanolamine").map(|h| (h, 2)).or_else(|| low.strip_suffix("ethanolamine").map(|h| (h, 1)))?;
    let (at, groups) = if let Some(g) = h.strip_prefix("n,n-") {
        (2, g)
    } else if let Some(g) = h.strip_prefix("n-") {
        (1, g)
    } else if h == "dimethyl" || h == "diethyl" {
        (2, h)
    } else {
        return None;
    };
    let gs = crate::readwords::groups_of(groups.trim_end_matches('-'))?;
    let gs = if gs.len() == 1 && at == 2 { run_of_groups(groups, 2)? } else { gs };
    if gs.len() != at || at + arms > 3 {
        return None;
    }
    let arm = "(CCO)".repeat(arms);
    smiles(&format!("{acid}N{arm}{}", gs.iter().map(|g| format!("({g})")).collect::<String>()))
}

/// A salt with hydrogen chloride and its kin of a base this module reads: "1H-pyrazole-1-
/// carboxamidine hydrochloride". The base goes to the salts' reader under Formula's own name.
fn with_acid(name: &str, reader: Reader) -> Option<Doc> {
    let low = name.to_ascii_lowercase();
    let k = low.rfind(' ')?;
    if !["hydrochloride", "dihydrochloride", "hydrobromide", "hydroiodide", "hydrate", "monohydrate", "trifluoroacetate"].contains(&&low[k + 1..]) {
        return None;
    }
    let d = reader(&name[..k]).or_else(|| crate::readmore::read(&name[..k], reader))?;
    if d.fragments().len() != 1 || d.atoms.iter().any(|a| a.charge != 0) {
        return None;
    }
    let own = crate::names::structure_names(&d).0?;
    reader(&format!("{own} {}", &low[k + 1..]))
}

/// "di-n-butyl" → "dibutyl": the straight chain is what the word says without the letter.
fn plain_alkyls(s: &str) -> String {
    s.replace("di-n-", "di").replace("tri-n-", "tri").replace("di-iso", "diiso").replace("-n-", "")
}

/// "N,N'-dicyclohexylcarbodiimide", "1-ethyl-3-(3-dimethylaminopropyl)carbodiimide": a group on
/// each nitrogen atom, with or without a hydrochloride.
fn carbodiimide(low: &str) -> Option<Doc> {
    let (w, acid) = match low.strip_suffix(" hydrochloride") {
        Some(w) => (w, "Cl."),
        None => (low, ""),
    };
    let head = w.strip_suffix("carbodiimide").filter(|h| !h.is_empty() && !h.contains(' '))?;
    let head = head.replace("n,n'-", "N,N'-").replace("n'-", "N'-");
    let head = if let Some(t) = head.strip_prefix("n-") { format!("N-{t}") } else { head };
    let ps = parts(&head)?;
    let mut on: Vec<(String, String)> = Vec::new();
    for p in &ps {
        let one = single(p)?;
        let gs = crate::readwords::groups_of(one.trim_matches(['(', ')']))?;
        let [g] = &gs[..] else { return None };
        for l in &p.at {
            on.push((l.clone(), g.clone()));
        }
    }
    let places: Vec<&str> = on.iter().map(|x| x.0.as_str()).collect();
    if !(places == ["N", "N'"] || places == ["1", "3"] || places == ["N'", "N"]) {
        return None;
    }
    smiles(&format!("{acid}N({})=C=N{}", on[0].1, on[1].1))
}

/// The carbonyl groups of a compound, each as its oxygen and its carbon atom: an aldehyde's or a
/// ketone's, and, where `amide` allows it, a formamide's or acetamide's.
fn carbonyls(d: &Doc, amide: bool) -> Vec<(usize, usize)> {
    (0..d.atoms.len())
        .filter_map(|o| {
            let nb = d.neighbors(o);
            let [c] = nb[..] else { return None };
            let double = d.find_bond(o, c).is_some_and(|k| d.bonds[k].order == 2);
            let beside: Vec<u8> = d.neighbors(c).iter().filter(|&&x| x != o).map(|&x| d.atoms[x].el).collect();
            let good = beside.iter().all(|e| matches!(e, 1 | 6)) || amide && beside.iter().filter(|e| **e == 7).count() == 1 && beside.iter().all(|e| matches!(e, 1 | 6 | 7));
            (d.atoms[o].el == 8 && d.atoms[o].charge == 0 && d.atoms[c].el == 6 && double && good).then_some((o, c))
        })
        .collect()
}

/// A new atom `el` on the atom `at` of a drawing, by a bond of this order; its index.
pub(crate) fn attach(d: &mut Doc, at: usize, el: u8, order: u8) -> usize {
    let near = d.atoms[at].pos;
    d.atoms.push(crate::doc::Atom::new(near + egui::vec2(crate::doc::BOND_LEN * (1.0 + d.atoms.len() as f32 * 0.07), crate::doc::BOND_LEN * 0.5), el));
    let k = d.atoms.len() - 1;
    d.bonds.push(crate::doc::Bond { a: at, b: k, order, stereo: Default::default(), dbl: Default::default(), color: None, extra: None });
    k
}

/// The drawing laid out anew after atoms were added to it.
pub(crate) fn redrawn(d: &Doc) -> Option<Doc> {
    formats::parse_smiles(&formats::write_smiles_stereo(d)).ok()
}

/// Derivatives of an aldehyde or ketone named after it: "acetone dimethyl acetal",
/// "cyclohexanone ethylene ketal", "benzophenone imine", "acetone azine", "benzaldoxime",
/// "2,3-butanedione monoxime", "… dioxime".
fn of_carbonyl(name: &str, reader: Reader) -> Option<Doc> {
    let low = name.to_ascii_lowercase();
    let read = |n: &str| reader(n).or_else(|| crate::readmore::read(n, reader)).map(|d| formats::expand_labels(&d)).filter(|d| d.fragments().len() == 1);
    // "benzaldoxime", "4-chlorobenzaldoxime", "acetaldoxime", "salicylaldoxime".
    if let Some(h) = low.strip_suffix("aldoxime").filter(|h| !h.is_empty() && !h.contains(' ')) {
        let aldehyde = if h.ends_with('-') || h.ends_with("ine") { return None } else { format!("{}aldehyde oxime", &name[..h.len()]) };
        return reader(&aldehyde).or_else(|| crate::readmore::read(&aldehyde, reader));
    }
    for (e, chain) in [(" ethylene acetal", 2), (" ethylene ketal", 2), (" ethylene glycol acetal", 2), (" ethylene glycol ketal", 2), (" propylene acetal", 0), (" trimethylene acetal", 3), (" trimethylene ketal", 3)] {
        let Some(h) = low.strip_suffix(e).filter(|_| chain > 0) else { continue };
        let mut d = read(&name[..h.len()])?;
        let [(o, c)] = carbonyls(&d, false)[..] else { return None };
        let k = d.find_bond(o, c)?;
        d.bonds[k].order = 1;
        let mut last = attach(&mut d, o, 6, 1);
        for _ in 1..chain {
            last = attach(&mut d, last, 6, 1);
        }
        let other = attach(&mut d, last, 8, 1);
        d.bonds.push(crate::doc::Bond { a: other, b: c, order: 1, stereo: Default::default(), dbl: Default::default(), color: None, extra: None });
        return redrawn(&d);
    }
    for word in [" acetal", " ketal"] {
        let Some(h) = low.strip_suffix(word) else { continue };
        let (parent, groups) = h.rsplit_once(' ')?;
        let one = groups.strip_prefix("di").or_else(|| groups.strip_prefix("bis(").and_then(|g| g.strip_suffix(')')))?;
        let n = match one {
            "methyl" => 1,
            "ethyl" => 2,
            "propyl" => 3,
            "butyl" => 4,
            "isopropyl" | "tert-butyl" | "benzyl" => 0,
            _ => return None,
        };
        let mut d = read(&name[..parent.len()])?;
        let mut sites = carbonyls(&d, false);
        if sites.is_empty() {
            sites = carbonyls(&d, true);
        }
        let [(o, c)] = sites[..] else { return None };
        let k = d.find_bond(o, c)?;
        d.bonds[k].order = 1;
        let second = attach(&mut d, c, 8, 1);
        for at in [o, second] {
            if n > 0 {
                let mut last = at;
                for _ in 0..n {
                    last = attach(&mut d, last, 6, 1);
                }
                continue;
            }
            let first = attach(&mut d, at, 6, 1);
            match one {
                "isopropyl" => {
                    attach(&mut d, first, 6, 1);
                    attach(&mut d, first, 6, 1);
                }
                "tert-butyl" => {
                    for _ in 0..3 {
                        attach(&mut d, first, 6, 1);
                    }
                }
                _ => {
                    let ring: Vec<usize> = (0..6).scan(first, |prev, i| {
                        let x = attach(&mut d, *prev, 6, if i % 2 == 0 && i > 0 { 2 } else { 1 });
                        *prev = x;
                        Some(x)
                    }).collect();
                    d.bonds.push(crate::doc::Bond { a: ring[5], b: ring[0], order: 2, stereo: Default::default(), dbl: Default::default(), color: None, extra: None });
                }
            }
        }
        return redrawn(&d);
    }
    if let Some(h) = low.strip_suffix(" imine") {
        let d = read(&name[..h.len()])?;
        let [(o, _)] = carbonyls(&d, false)[..] else { return None };
        return smiles(&with_nitrogen(&d, &[o], "")?.replacen("[N]", "N", 1));
    }
    if let Some(h) = low.strip_suffix(" azine") {
        let d = read(&name[..h.len()])?;
        let [(o, _)] = carbonyls(&d, false)[..] else { return None };
        // (The ring mark of the one half is closed by the other: N–N.)
        let half = with_nitrogen(&d, &[o], "")?.replacen("[N]", "N%99", 1);
        return smiles(&format!("{half}.{half}")).filter(|e| e.fragments().len() == 1);
    }
    for (word, all) in [(" dioxime", true), (" monoxime", false), (" monooxime", false)] {
        let Some(h) = low.strip_suffix(word) else { continue };
        let d = read(&name[..h.len()])?;
        let sites: Vec<usize> = carbonyls(&d, false).iter().map(|x| x.0).collect();
        if sites.len() != 2 {
            return None;
        }
        if all {
            return smiles(&with_nitrogen(&d, &sites, "O")?);
        }
        // One of the two, where they are alike.
        let (a, b) = (smiles(&with_nitrogen(&d, &sites[..1], "O")?)?, smiles(&with_nitrogen(&d, &sites[1..], "O")?)?);
        return crate::names::same_structure(&a, &b).then_some(a);
    }
    None
}

/// The SMILES of a drawing with nitrogen in place of the oxygen atoms `at` of its C=O groups,
/// each with `on_n`: a new double bond, whose configuration nothing states. Without `on_n` the
/// nitrogen atom is written "[N]" for the caller to fill.
fn with_nitrogen(d: &Doc, at: &[usize], on_n: &str) -> Option<String> {
    let mut d = d.clone();
    for &o in at {
        d.atoms[o].el = 85;
    }
    let marked = formats::write_smiles_stereo(&d);
    if marked.matches("[At]").count() != at.len() {
        return None;
    }
    let mut out = marked;
    let mut tail = String::new();
    for k in 0..at.len() {
        if on_n.is_empty() {
            out = out.replacen("[At]", "[N]", 1);
        } else {
            out = out.replacen("[At]", &format!("N%{}", 90 + k), 1);
            tail.push_str(&format!(".{on_n}%{}", 90 + k));
        }
    }
    Some(format!("{out}{tail}"))
}

/// Polyols and polyphenols with usual names, whose ethers and esters are named after them.
const POLYOLS: &[(&str, &str)] = &[
    ("ethylene glycol", "OCCO"),
    ("diethylene glycol", "OCCOCCO"),
    ("triethylene glycol", "OCCOCCOCCO"),
    ("tri(ethylene glycol)", "OCCOCCOCCO"),
    ("di(ethylene glycol)", "OCCOCCO"),
    ("tetraethylene glycol", "OCCOCCOCCOCCO"),
    ("tetra(ethylene glycol)", "OCCOCCOCCOCCO"),
    ("pentaethylene glycol", "OCCOCCOCCOCCOCCO"),
    ("propylene glycol", "CC(O)CO"),
    ("trimethylene glycol", "OCCCO"),
    ("neopentyl glycol", "CC(C)(CO)CO"),
    ("1,3-propanediol", "OCCCO"),
    ("1,4-butanediol", "OCCCCO"),
    ("1,3-butanediol", "CC(O)CCO"),
    ("1,5-pentanediol", "OCCCCCO"),
    ("1,6-hexanediol", "OCCCCCCO"),
    ("1,8-octanediol", "OCCCCCCCCO"),
    ("1,10-decanediol", "OCCCCCCCCCCO"),
    ("glycerol", "OCC(O)CO"),
    ("glyceryl", "OCC(O)CO"),
    ("trimethylolpropane", "CCC(CO)(CO)CO"),
    ("trimethylolethane", "CC(CO)(CO)CO"),
    ("erythritol", "OC[C@H](O)[C@H](O)CO"),
    ("mannitol", "OC[C@@H](O)[C@@H](O)[C@H](O)[C@H](O)CO"),
    ("d-mannitol", "OC[C@@H](O)[C@@H](O)[C@H](O)[C@H](O)CO"),
    ("isosorbide", "O[C@H]1CO[C@H]2[C@@H]1OC[C@H]2O"),
    ("pentaerythritol", "OCC(CO)(CO)CO"),
    ("hydroquinone", "Oc1ccc(O)cc1"),
    ("resorcinol", "Oc1cccc(O)c1"),
    ("catechol", "Oc1ccccc1O"),
    ("pyrogallol", "Oc1cccc(O)c1O"),
    ("phloroglucinol", "Oc1cc(O)cc(O)c1"),
    ("bisphenol a", "CC(C)(c1ccc(O)cc1)c1ccc(O)cc1"),
    ("1,1'-bi-2-naphthol", "Oc1ccc2ccccc2c1-c1c(O)ccc2ccccc12"),
    ("2,2'-biphenol", "Oc1ccccc1-c1ccccc1O"),
    ("4,4'-biphenol", "Oc1ccc(cc1)-c1ccc(O)cc1"),
    ("1,4-cyclohexanedimethanol", "OCC1CCC(CO)CC1"),
];

/// A diol or dithiol with the acid of a word such as "diacetate" on each of its groups.
fn with_acid_on_each(d: &Doc, acid: &str, reader: Reader) -> Option<Doc> {
    let name = crate::iupac::structure_to_name(d)?;
    let (chain, thio) = match name.strip_suffix("thiol") {
        Some(c) => (c.to_string(), true),
        None => (name.strip_suffix("ol")?.to_string(), false),
    };
    let group = format!("{chain}yl");
    // ("ethanethioate" for the acetate of a thiol.)
    let plain = acid.trim_start_matches("tri").trim_start_matches("di");
    if !thio {
        return reader(&format!("{group} {acid}"));
    }
    let of = crate::iupac::structure_to_name(&formats::expand_labels(&reader(&format!("methyl {plain}"))?))?;
    let of = of.strip_prefix("methyl ")?;
    let word = if of == "acetate" { "ethanethioate".to_string() } else if of == "formate" { "methanethioate".to_string() } else if of == "benzoate" { "benzenecarbothioate".to_string() } else { format!("{}thioate", of.strip_suffix("oate")?) };
    let (letters, times) = if acid.starts_with("tri") { ("S,S′,S″", "tris") } else { ("S,S′", "bis") };
    reader(&format!("{letters}-({group}) {times}({word})"))
}

/// "ethylene glycol dimethyl ether", "hydroquinone monomethyl ether", "resorcinol diglycidyl
/// ether", "ethylene glycol dimethacrylate", "hydroquinone diacetate", "propylene glycol
/// diacetate": the groups on the oxygen atoms of the polyol. All of them where the number says
/// so; one only where all are alike.
fn of_polyol(name: &str, reader: Reader) -> Option<Doc> {
    let low = name.to_ascii_lowercase();
    let known = POLYOLS.iter().filter(|p| low.strip_prefix(p.0).is_some_and(|r| r.starts_with(' '))).max_by_key(|p| p.0.len());
    let (mut d, rest) = match known {
        Some((polyol, s)) => (smiles(s)?, low[polyol.len() + 1..].trim().to_string()),
        // "4-nitrophenol acetate", "cyclohexanol benzoate": the ester of an alcohol with one
        // hydroxy group. (Not of an amine, whose salt it could be.)
        None => {
            let (alcohol, acid) = name.rsplit_once(' ')?;
            const ACIDS: &[&str] = &["acetate", "benzoate", "propionate", "propanoate", "butyrate", "butanoate", "isobutyrate", "pivalate", "acrylate", "methacrylate", "palmitate", "stearate", "oleate", "formate", "trifluoroacetate", "nitrate", "nitrite"];
            let acid = acid.to_ascii_lowercase();
            let end = alcohol.to_ascii_lowercase();
            // "1,2-ethanedithiol diacetate", "1,2-propanediol dibenzoate": an acid for each.
            let many = [("di", 2), ("tri", 3)].into_iter().find(|m| acid.strip_prefix(m.0).is_some_and(|a| ACIDS.contains(&a)) && ["ol", "thiol"].iter().any(|w| end.ends_with(&format!("{}{w}", m.0))));
            if !end.ends_with("ol") || !ACIDS.contains(&acid.as_str()) && many.is_none() {
                return None;
            }
            let d = formats::expand_labels(&reader(alcohol).or_else(|| crate::readmore::read(alcohol, reader))?);
            let bearing = |el: u8| (0..d.atoms.len()).filter(|&a| d.atoms[a].el == el && d.implicit_h(a) == 1).count();
            if let Some((_, n)) = many {
                let (o, s) = (bearing(8), bearing(16));
                return (d.fragments().len() == 1 && (o, s) == if end.ends_with("thiol") { (0, n) } else { (n, 0) }).then(|| with_acid_on_each(&d, &acid, reader)).flatten();
            }
            if bearing(8) != 1 || bearing(16) != 0 || d.fragments().len() != 1 || d.atoms.iter().enumerate().any(|(i, a)| a.el == 7 && a.charge == 0 && !d.bonds.iter().any(|b| (b.a == i || b.b == i) && b.order == 3)) {
                return None;
            }
            (d, format!("mono{acid}"))
        }
    };
    let rest = rest.as_str();
    let oxygens: Vec<usize> = (0..d.atoms.len()).filter(|&a| d.atoms[a].el == 8 && d.neighbors(a).len() == 1 && d.implicit_h(a) == 1).collect();
    if let Some(d) = acid_on_polyol(&d, &oxygens, known.is_some_and(|p| p.0.starts_with("glycer")), rest) {
        return Some(d);
    }
    if let Some((polyol, _)) = known {
        // "ethylene glycol monomethyl ether acrylate": the ether has one hydroxy group left.
        if let Some((ether, acid)) = rest.split_once(" ether ").filter(|x| !x.1.contains(' ')) {
            let half = of_polyol(&format!("{polyol} {ether} ether"), reader)?;
            let free: Vec<usize> = (0..half.atoms.len()).filter(|&a| half.atoms[a].el == 8 && half.neighbors(a).len() == 1 && half.implicit_h(a) == 1).collect();
            return acids_on_polyol(&half, &free, &[], acid);
        }
        // (The numbers of the oxygen atoms, in the order of the table.)
        let numbers: &[&str] = match *polyol {
            "glycerol" | "glyceryl" => &["1", "2", "3"],
            "propylene glycol" => &["2", "1"],
            "1,3-butanediol" => &["3", "1"],
            _ => &[],
        };
        if let Some(d) = acids_on_polyol(&d, &oxygens, numbers, rest) {
            return Some(d);
        }
    }
    let count = |t: &str| -> Option<(usize, String)> {
        for (m, n) in [("bis(", 2), ("tris(", 3), ("tetrakis(", 4)] {
            if let Some(g) = t.strip_prefix(m).and_then(|g| g.strip_suffix(')')) {
                return Some((n, g.to_string()));
            }
        }
        [("mono", 1), ("di", 2), ("tri", 3), ("tetra", 4), ("penta", 5), ("hexa", 6)].into_iter().find_map(|(m, n)| t.strip_prefix(m).map(|g| (n, g.trim_start_matches('-').to_string())))
    };
    // The group as a drawing of its own with the oxygen atom it is on: its alcohol or its acid.
    let (n, host, acyl) = if let Some(g) = rest.strip_suffix(" ether") {
        let (n, g) = count(g)?;
        let g = match g.as_str() {
            "glycidyl" => "(oxiran-2-yl)methyl".to_string(),
            "vinyl" => "ethenyl".to_string(),
            _ => g,
        };
        let gs = crate::readwords::groups_of(&g)?;
        let [one] = &gs[..] else { return None };
        (n, smiles(&format!("[Po]{one}"))?, false)
    } else {
        if rest.contains(' ') {
            return None;
        }
        let (n, a) = count(rest)?;
        let acid = format!("methyl {a}");
        let e = formats::expand_labels(&reader(&acid).or_else(|| crate::readmore::read(&acid, reader))?);
        (n, e, true)
    };
    // The atom of the group that goes on the oxygen.
    let mut host = formats::expand_labels(&host);
    let point = if acyl {
        // The methyl ester's CH₃–O–C(=O): the methyl group and its oxygen go.
        let ends: Vec<(usize, usize, usize)> = (0..host.atoms.len())
            .filter_map(|o| {
                let nb = host.neighbors(o);
                let [a, b] = nb[..] else { return None };
                let methyl = |x: usize| host.atoms[x].el == 6 && host.neighbors(x).len() == 1;
                let (m, c) = if methyl(a) { (a, b) } else if methyl(b) { (b, a) } else { return None };
                let carbonyl = host.neighbors(c).iter().any(|&x| host.atoms[x].el == 8 && host.find_bond(c, x).is_some_and(|k| host.bonds[k].order == 2));
                (host.atoms[o].el == 8 && carbonyl).then_some((m, o, c))
            })
            .collect();
        let [(m, o, c)] = ends[..] else { return None };
        let gone: std::collections::HashSet<usize> = [m, o].into_iter().collect();
        let at = c - gone.iter().filter(|&&x| x < c).count();
        host.remove_atoms(&gone);
        at
    } else {
        let po = (0..host.atoms.len()).find(|&a| host.atoms[a].el == 84)?;
        let c = host.neighbors(po).first().copied()?;
        let at = c - usize::from(po < c);
        host.remove_atoms(&[po].into_iter().collect());
        at
    };
    let put = |d: &Doc, at: &[usize]| -> Option<Doc> {
        let mut d = d.clone();
        for &o in at {
            let base = d.atoms.len();
            d.merge(&host, egui::vec2(crate::doc::BOND_LEN * 6.0 * (base as f32), 0.0));
            d.bonds.push(crate::doc::Bond { a: o, b: base + point, order: 1, stereo: Default::default(), dbl: Default::default(), color: None, extra: None });
        }
        redrawn(&d)
    };
    if oxygens.is_empty() {
        return None;
    }
    if n == oxygens.len() {
        d = put(&d, &oxygens)?;
        return Some(d);
    }
    if n != 1 {
        return None;
    }
    let each: Vec<Doc> = oxygens.iter().map(|&o| put(&d, &[o])).collect::<Option<_>>()?;
    // (With a configuration the two hydroxy groups of "isosorbide" are not alike.)
    let drawn = each[0].bonds.iter().any(|b| b.stereo != Default::default());
    let same = |e: &Doc| crate::names::same_structure(e, &each[0]) && (!drawn || crate::iupac::structure_to_name(e) == crate::iupac::structure_to_name(&each[0]));
    each[1..].iter().all(same).then(|| each[0].clone())
}

/// Several acids on the oxygen atoms of a polyol, or acids with their numbers: "hydroquinone
/// acetate benzoate", "glycerol 1,3-dipalmitate 2-oleate", "glycerol 1,2-diacetate". Without
/// numbers there is an acid for each oxygen atom, and every way to share them out gives the same
/// compound.
fn acids_on_polyol(d: &Doc, oxygens: &[usize], numbers: &[&str], rest: &str) -> Option<Doc> {
    if crate::smallacids::off() || oxygens.is_empty() || oxygens.len() > 6 {
        return None;
    }
    let words = crate::phosphorus::split_words(rest);
    if !(1..=4).contains(&words.len()) || !words.iter().all(|w| w.trim_end_matches([')', ']', '}']).ends_with("ate")) {
        return None;
    }
    // Each word: the oxygen atoms its numbers say, how many, and the acid without the oxygen
    // atom that the ester group is on, with the atom next to it.
    let mut list: Vec<(Vec<usize>, usize, Doc, usize)> = Vec::new();
    for w in words {
        let (at, word) = match w.split_once('-').filter(|(l, _)| l.split(',').all(|x| numbers.contains(&x))) {
            Some((l, r)) => (l.split(',').map(|x| numbers.iter().position(|n| *n == x).and_then(|i| oxygens.get(i).copied())).collect::<Option<Vec<_>>>()?, r),
            None => (Vec::new(), w),
        };
        let once = word.strip_prefix("mono").unwrap_or(word);
        let counted = crate::salts::counted_anion(once).filter(|c| !crate::iupac::two_meanings(once, c.1));
        let (n, acid) = counted.map_or((1, crate::phosphorus::bare(once)), |c| (c.0 as usize, c.1));
        if !at.is_empty() && at.len() != n || (1..at.len()).any(|i| at[..i].contains(&at[i])) {
            return None;
        }
        let (mut host, site) = crate::iupac::acid_and_site(acid, &|| true)?;
        let [c] = host.neighbors(site)[..] else { return None };
        if host.atoms[site].el != 8 {
            return None;
        }
        host.remove_atoms(&[site].into_iter().collect());
        list.push((at, n, host, c - usize::from(site < c)));
    }
    let numbered = list.iter().filter(|x| !x.0.is_empty()).count();
    let put = |ways: &[Vec<usize>]| -> Option<Doc> {
        let mut d = d.clone();
        for ((_, _, host, c), at) in list.iter().zip(ways) {
            for &o in at {
                let base = d.atoms.len();
                d.merge(host, egui::vec2(crate::doc::BOND_LEN * 6.0 * (base as f32), 0.0));
                d.bonds.push(crate::doc::Bond { a: o, b: base + c, order: 1, stereo: Default::default(), dbl: Default::default(), color: None, extra: None });
            }
        }
        redrawn(&d)
    };
    if numbered == list.len() {
        let all: Vec<usize> = list.iter().flat_map(|x| x.0.iter().copied()).collect();
        let own = (1..all.len()).all(|i| !all[..i].contains(&all[i]));
        return own.then(|| put(&list.iter().map(|x| x.0.clone()).collect::<Vec<_>>())).flatten();
    }
    if numbered > 0 || list.iter().map(|x| x.1).sum::<usize>() != oxygens.len() {
        return None;
    }
    let mut ways: Vec<Vec<Vec<usize>>> = vec![Vec::new()];
    for (_, n, _, _) in &list {
        ways = ways
            .iter()
            .flat_map(|w| {
                let left: Vec<usize> = oxygens.iter().copied().filter(|o| !w.iter().flatten().any(|x| x == o)).collect();
                crate::polyol::choose(&left, *n).into_iter().map(|c| [w.clone(), vec![c]].concat()).collect::<Vec<_>>()
            })
            .collect();
    }
    let first = put(ways.first()?)?;
    let drawn = first.bonds.iter().any(|b| b.stereo != Default::default());
    let same = |w: &Vec<Vec<usize>>| put(w).is_some_and(|e| crate::names::same_structure(&e, &first) && (!drawn || crate::iupac::structure_to_name(&e) == crate::iupac::structure_to_name(&first)));
    ways.iter().skip(1).take(30).all(same).then_some(first)
}

/// An acid of phosphorus or sulfur with its own groups on the oxygen atoms of a polyol: "resorcinol
/// bis(diphenyl phosphate)", "pentaerythritol tetrakis(dihydrogen phosphate)"; with their numbers on
/// those of glycerol, which are numbered as its carbon atoms: "glycerol 1,3-bis(dihydrogen
/// phosphate)", "glycerol 3-phosphate".
fn acid_on_polyol(d: &Doc, oxygens: &[usize], glycerol: bool, rest: &str) -> Option<Doc> {
    if crate::smallacids::off() || !["phosph", "sulf", "nitr"].iter().any(|w| rest.contains(w)) {
        return None;
    }
    let digit = |x: &str| x.len() == 1 && x.starts_with(|c: char| c.is_ascii_digit());
    let (at, rest) = match rest.split_once('-').filter(|x| glycerol && x.0.split(',').all(digit)) {
        Some((l, r)) => (Some(l.split(',').map(|x| x.parse::<usize>().ok()).collect::<Option<Vec<_>>>()?), r),
        None => (None, rest),
    };
    let several = [("bis", 2), ("tris", 3), ("tetrakis", 4)].into_iter().find_map(|(m, n)| {
        let r = rest.strip_prefix(m)?;
        let inner = crate::phosphorus::bare(r);
        (inner != r).then_some((n, inner))
    });
    // ("glycerol 1,3-dinitrate", "glyceryl 1-mononitrate")
    let several = several.or_else(|| [("mono", 1), ("di", 2), ("tri", 3)].into_iter().find_map(|(m, n)| rest.strip_prefix(m).filter(|r| matches!(*r, "nitrate" | "nitrite")).map(|r| (n, r))));
    let (n, words) = several.or_else(|| at.as_ref().filter(|a| a.len() == 1).map(|_| (1, crate::phosphorus::bare(rest))))?;
    let places: Vec<usize> = match at {
        // (One acid on each oxygen atom.)
        Some(at) if at.len() == n && (1..n).all(|i| !at[..i].contains(&at[i])) => at.into_iter().map(|k| oxygens.get(k.checked_sub(1)?).copied()).collect::<Option<_>>()?,
        None if n == oxygens.len() => oxygens.to_vec(),
        _ => return None,
    };
    let of_nitrogen = match words {
        "nitrate" => Some("[N+](=O)[O-]".to_string()),
        "nitrite" => Some("N=O".to_string()),
        _ => None,
    };
    let host = smiles(&of_nitrogen.or_else(|| crate::phosphorus::on_oxygen(words)).or_else(|| crate::polyesters::on_oxygen(words))?)?;
    let mut d = d.clone();
    for o in places {
        let base = d.atoms.len();
        d.merge(&host, egui::vec2(crate::doc::BOND_LEN * 6.0 * (base as f32), 0.0));
        d.bonds.push(crate::doc::Bond { a: o, b: base, order: 1, stereo: Default::default(), dbl: Default::default(), color: None, extra: None });
    }
    redrawn(&d)
}

/// N-oxides of rings with two nitrogen atoms: "pyrazine N-oxide", "quinoxaline 1,4-dioxide",
/// "2,2'-bipyridine N-oxide". One oxygen atom goes on either atom where the two are alike; with
/// as many oxygen atoms as there are places every one has its own.
fn ring_oxide(name: &str, reader: Reader) -> Option<Doc> {
    let low = name.to_ascii_lowercase();
    let (head, class) = low.rsplit_once(' ').or_else(|| low.rsplit_once("-n-oxide").map(|(h, _)| (h, "n-oxide")))?;
    let two = class.ends_with("dioxide");
    let front = class.strip_suffix(if two { "-dioxide" } else { "-oxide" }).or_else(|| (two && class == "dioxide").then_some("n,n'"))?;
    let lettered = front == "n" || front == "n,n'" || front == "di-n";
    let numbers: Vec<&str> = front.split(',').collect();
    if !lettered && !(two && numbers.len() == 2 && numbers.iter().all(|n| n.trim_end_matches('\'').chars().all(|c| c.is_ascii_digit()))) {
        return None;
    }
    let d = formats::expand_labels(&reader(&name[..head.len()]).or_else(|| crate::readmore::read(&name[..head.len()], reader))?);
    // Ring nitrogen atoms with two neighbours and no hydrogen: those of pyridine and its kin.
    let double = |a: usize| d.bonds.iter().any(|b| (b.a == a || b.b == a) && b.order == 2);
    let mut sites: Vec<usize> = (0..d.atoms.len()).filter(|&a| d.atoms[a].el == 7 && d.atoms[a].charge == 0 && d.neighbors(a).len() == 2 && double(a) && crate::iupac::atom_in_ring(&d, a)).collect();
    if sites.is_empty() && lettered {
        // "N,N,N',N'-tetramethylethane-1,2-diamine N-oxide": tertiary amines with two like atoms.
        let open = |x: usize| d.atoms[x].el == 6 && !double(x);
        sites = (0..d.atoms.len()).filter(|&a| d.atoms[a].el == 7 && d.atoms[a].charge == 0 && d.neighbors(a).len() == 3 && d.neighbors(a).into_iter().all(open)).collect();
    }
    // (Any other nitrogen or sulfur atom could take the oxygen as well.)
    if (0..d.atoms.len()).any(|a| matches!(d.atoms[a].el, 16 | 15) || d.atoms[a].el == 7 && !sites.contains(&a)) || sites.len() != 2 {
        return None;
    }
    let with = |at: &[usize]| {
        let mut e = d.clone();
        for &n in at {
            let o = attach(&mut e, n, 8, 1);
            e.atoms[n].charge = 1;
            e.atoms[o].charge = -1;
        }
        redrawn(&e)
    };
    if two {
        // (The numbers must be those of the two nitrogen atoms: the ring's own name has them.)
        let ends: [&str; 6] = ["1,4", "1,2", "1,3", "1,1'", "n,n'", "5,10"];
        let fits = match front {
            "1,4" => ["pyrazine", "quinoxaline"].iter().any(|r| head.ends_with(r)),
            "5,10" => head.ends_with("phenazine"),
            "1,2" => head.ends_with("pyridazine"),
            "1,3" => head.ends_with("pyrimidine"),
            "1,1'" => head.ends_with("bipyridine"),
            _ => lettered,
        };
        return (ends.contains(&front) && fits).then(|| with(&sites)).flatten();
    }
    let (a, b) = (with(&sites[..1])?, with(&sites[1..])?);
    crate::names::same_structure(&a, &b).then_some(a)
}

/// Azoxy compounds with two like rings: "azoxybenzene", "4,4'-azoxyanisole".
fn azoxy(low: &str) -> Option<Doc> {
    if low == "azoxybenzene" {
        return smiles("c1ccccc1N=[N+]([O-])c1ccccc1");
    }
    let (at, text) = lead(low)?;
    let body = text.strip_prefix("azoxy")?;
    let body = body.strip_prefix("di").or_else(|| body.strip_prefix("bis(").and_then(|b| b.strip_suffix(')'))).unwrap_or(body);
    if at.len() != 2 || at[1].strip_suffix('\'') != Some(at[0].as_str()) {
        return None;
    }
    let group = match body {
        "anisole" => "OC",
        "phenetole" => "OCC",
        "toluene" => "C",
        "phenol" => "O",
        "aniline" => "N",
        "benzoic acid" => "C(=O)O",
        _ => return None,
    };
    let (before, after) = match at[0].as_str() {
        "4" => ("c1({})ccc(cc1)", "c2ccc({})cc2"),
        "3" => ("c1({})cccc(c1)", "c2cccc({})c2"),
        "2" => ("c1({})ccccc1", "c2ccccc2{}"),
        _ => return None,
    };
    smiles(&format!("{}N=[N+]([O-]){}", before.replace("{}", group), after.replace("{}", group)))
}

/// Diamines of chains and of biphenyl by their usual names, with groups on nitrogen or on the
/// rings: "hexamethylenediamine", "N,N,N',N'-tetramethylhexamethylenediamine",
/// "3,3'-dichlorobenzidine"; and "2,2'-dipyridyl" for bipyridine.
pub(crate) fn diamines(w: &str) -> Option<String> {
    let low = w.to_ascii_lowercase();
    if low.contains("dipyridyl") && !low.contains(' ') {
        let k = low.find("dipyridyl")?;
        let l = low[..k].strip_suffix('-')?.rsplit('-').next()?;
        let good = l.split(',').count() == 2 && l.split(',').all(|x| ["2", "3", "4", "2'", "3'", "4'"].contains(&x));
        return (good && k + 9 == low.len()).then(|| format!("{}bipyridine", &w[..k]));
    }
    // "benzylideneaniline": the double bond of an aniline's nitrogen atom, the only place.
    if let Some(h) = low.strip_suffix("aniline").filter(|h| h.ends_with("benzylidene") && !h.starts_with("n-")) {
        return (!h.contains([' ', '('])).then(|| if h == "benzylidene" { "N-benzylideneaniline".to_string() } else { format!("N-({h})aniline") });
    }
    const CHAINS: &[(&str, &str, usize)] = &[
        ("trimethylenediamine", "propane", 3),
        ("tetramethylenediamine", "butane", 4),
        ("pentamethylenediamine", "pentane", 5),
        ("hexamethylenediamine", "hexane", 6),
        ("heptamethylenediamine", "heptane", 7),
        ("octamethylenediamine", "octane", 8),
        ("nonamethylenediamine", "nonane", 9),
        ("decamethylenediamine", "decane", 10),
        ("dodecamethylenediamine", "dodecane", 12),
    ];
    let (word, parent, one, two) = match CHAINS.iter().filter(|c| low.ends_with(c.0)).max_by_key(|c| c.0.len()) {
        Some((w, p, n)) => (*w, format!("{p}-1,{n}-diamine"), "N1".to_string(), format!("N{n}")),
        None if low.ends_with("benzidine") => ("benzidine", "[1,1'-biphenyl]-4,4'-diamine".to_string(), "N4".to_string(), "N4'".to_string()),
        None => return None,
    };
    let head = &w[..w.len() - word.len()];
    if head.is_empty() {
        return Some(parent);
    }
    let mut ps = parts(head)?;
    for p in &mut ps {
        let ring = word == "benzidine" && p.at.iter().all(|l| ["2", "3", "5", "6", "2'", "3'", "5'", "6'"].contains(&l.as_str()));
        if p.at.is_empty() || certain(p).is_none() || !ring && !p.at.iter().all(|l| l == "N" || l == "N'") {
            return None;
        }
        for l in &mut p.at {
            if l == "N" {
                *l = one.clone();
            } else if l == "N'" {
                *l = two.clone();
            }
        }
    }
    Some(set_before(&joined(&ps.iter().filter_map(certain).collect::<Vec<_>>()), &parent))
}

/// "monomethyl phthalate" → "methyl hydrogen phthalate": one of two like acid groups.
pub(crate) fn mono_ester(name: &str) -> Option<String> {
    let low = name.to_ascii_lowercase();
    let (group, acid) = low.strip_prefix("mono")?.trim_start_matches('-').split_once(' ')?;
    const LIKE: &[&str] = &["oxalate", "malonate", "succinate", "glutarate", "adipate", "pimelate", "suberate", "azelate", "sebacate", "phthalate", "isophthalate", "terephthalate", "fumarate", "maleate", "diglycolate"];
    let known = ["methyl", "ethyl", "propyl", "isopropyl", "butyl", "isobutyl", "tert-butyl", "benzyl", "allyl", "phenyl", "octyl", "(2-ethylhexyl)"].contains(&group);
    (known && LIKE.contains(&acid)).then(|| format!("{group} hydrogen {acid}"))
}

/// "monochloroacetic acid", "monoethanolamine", "monomethylhydrazine", "sodium
/// monofluorophosphate": the "mono" that says there is one such group and no more, left out. Only
/// before parents where it says nothing else: in an ether it means one place of several, and
/// "monomethylarginine" has its group at a place of its own. Of the esters only the salts that
/// have one kind of place: "sodium monoethyl malonate".
pub(crate) fn one_group(name: &str) -> Option<String> {
    const ALKYLS: [&str; 30] = [
        "methyl", "ethyl", "vinyl", "propyl", "isopropyl", "n-propyl", "allyl", "butyl", "isobutyl", "n-butyl", "sec-butyl", "tert-butyl", "t-butyl", "pentyl", "n-pentyl", "amyl", "hexyl", "n-hexyl", "cyclohexyl", "octyl", "n-octyl", "2-ethylhexyl", "(2-ethylhexyl)",
        "decyl", "dodecyl", "lauryl", "phenyl", "benzyl", "cyclopentyl", "hexadecyl",
    ];
    const ALKYLS_ON: [&str; 30] = [
        "amine", "aniline", "hydrazine", "urea", "guanidine", "formamide", "acetamide", "silane", "germane", "phosphine", "phosphane", "arsine", "arsane", "benzene", "tin trichloride", "tin tribromide", "phosphoric acid", "phosphonic acid", "phosphinic acid",
        "arsonic acid", "arsonate", "arsonous acid", "arsonite", "boronic acid", "ammonium chloride", "ammonium bromide", "trimethylammonium chloride", "trimethylammonium bromide", "ethanolamine", "hydroxylamine",
    ];
    const GROUPS: [&str; 9] = ["chlor", "brom", "fluor", "iod", "nitro", "hydroxy", "methoxy", "ethoxy", "amino"];
    const GROUPS_ON: [&str; 27] = [
        "acetic acid", "acetate", "acetamide", "acetone", "acetonitrile", "acetyl chloride", "benzene", "toluene", "phenol", "benzoic acid", "aniline", "silane", "methane", "ethane", "ethylene", "ethene", "propane", "borane", "phosphate", "phosphoric acid",
        "cyclohexane", "cyclopentane", "naphthalene", "pyridine", "anisole", "succinic acid", "malonic acid",
    ];
    const WHOLE: [&str; 9] = ["ethanolamine", "propanolamine", "isopropanolamine", "silane", "germane", "thioglycerol", "thiobenzoic acid", "ethylene glycol", "propylene glycol"];
    if crate::smallacids::off() {
        return None;
    }
    let low = name.to_ascii_lowercase();
    // ("monopotassium monoethyl malonate": the second one.)
    let (k, _) = low.match_indices("mono").find(|x| (x.0 == 0 || low[..x.0].ends_with(' ') || low[..x.0] == *"n-") && !low[x.0..].starts_with("monosodium ") && !low[x.0..].starts_with("monopotassium "))?;
    let end = k + "mono".len();
    let cut = end + usize::from(low[end..].starts_with('-'));
    let before = &low[..k];
    let of_metal = ["sodium ", "disodium ", "potassium ", "dipotassium ", "lithium ", "ammonium "].contains(&before.trim_start_matches("mono"));
    let rest = [" hydrochloride", " hydrobromide", " hydroiodide"].iter().find_map(|h| low[cut..].strip_suffix(h)).unwrap_or(&low[cut..]);
    // (The group, and what it is on: "monomethyl hydrazine" is written in two words as well.)
    let on = |group: &str| rest.strip_prefix(group);
    let alkyl = ALKYLS.iter().filter_map(|g| on(g)).any(|r| ALKYLS_ON.contains(&r.trim_start_matches(' ')) || of_metal && r.starts_with(' ') && r.ends_with("ate") && crate::readfirst::one_kind_of_place(&r[1..]));
    let other = GROUPS.iter().filter_map(|g| on(g)).any(|r| GROUPS_ON.iter().any(|p| r.ends_with(p)));
    if !(k == 0 || of_metal || before == "n-") || !(alkyl || other || WHOLE.contains(&rest)) {
        return None;
    }
    // ("monomethylaniline": the group is on nitrogen, where toluidines have a name of their own.)
    let on_nitrogen = alkyl && rest.ends_with("aniline") && before != "n-";
    let joined = if alkyl && !of_metal { name[cut..].replacen("yl ", "yl", 1) } else { name[cut..].to_string() };
    Some(format!("{}{}{joined}", &name[..k], if on_nitrogen { "N-" } else { "" }))
}

/// Salts of a metal whose state goes without saying, "copper sulfate", "nickel chloride", "lead
/// nitrate" (not "copper chloride" or "iron sulfate": there are two), and the acetylacetonates,
/// whose ligands the metal holds: "copper(II) acetylacetonate" →
/// "bis(pentane-2,4-dionato)copper(II)".
fn metal_salts(low: &str) -> Option<String> {
    let (metal, anion) = low.split_once(' ')?;
    if anion == "acetylacetonate" {
        let (metal, state) = metal.strip_suffix(')')?.split_once('(')?;
        let many = match state {
            "ii" => "bis",
            "iii" => "tris",
            _ => return None,
        };
        return Some(format!("{many}(pentane-2,4-dionato){metal}({})", state.to_uppercase()));
    }
    // The metal, and whether its halides have that state as well.
    let (_, state, halides) = [
        ("copper", "II", false), ("chromium", "III", false), ("nickel", "II", true), ("cobalt", "II", true), ("manganese", "II", true), ("palladium", "II", true), ("lead", "II", true), ("bismuth", "III", true),
    ].into_iter().find(|m| m.0 == metal)?;
    let last = anion.split(' ').rfind(|w| !w.ends_with("hydrate"))?;
    let of_oxygen = (last.ends_with("ate") || last.ends_with("ite")) && !last.ends_with("cyanate") || last == "hydroxide";
    let halide = halides && ["fluoride", "chloride", "bromide", "iodide", "sulfide", "cyanide"].contains(&last);
    // ("lead tetraacetate" says its state itself.)
    (of_oxygen && !last.starts_with("tetra") || halide).then(|| format!("{metal}({state}) {anion}"))
}

/// The chlorides of dibasic acids: "phthaloyl dichloride", "succinoyl chloride" → "phthaloyl
/// chloride", "succinyl chloride".
fn acyl_dihalide(low: &str) -> Option<String> {
    const ACYLS: [&str; 15] = ["oxalyl", "malonyl", "succinyl", "glutaryl", "adipoyl", "pimeloyl", "suberoyl", "azelaoyl", "sebacoyl", "fumaroyl", "maleoyl", "phthaloyl", "isophthaloyl", "terephthaloyl", "camphoroyl"];
    let (acyl, halide) = low.split_once(' ')?;
    let (halide, two) = halide.strip_prefix("di").map_or((halide, false), |h| (h, true));
    if !["chloride", "bromide", "fluoride", "iodide"].contains(&halide) {
        return None;
    }
    let acyl = match acyl {
        "succinoyl" => "succinyl",
        "glutaroyl" => "glutaryl",
        "adipyl" => "adipoyl",
        a if two => a,
        _ => return None,
    };
    ACYLS.contains(&acyl).then(|| format!("{acyl} {halide}"))
}

/// "maleic hydrazide" and "phthalic hydrazide", in the ways they are written.
pub(crate) const CYCLIC_HYDRAZIDES: [(&str, &str); 6] = [
    ("maleic hydrazide", "1,2-dihydropyridazine-3,6-dione"),
    ("maleic acid hydrazide", "1,2-dihydropyridazine-3,6-dione"),
    ("maleohydrazide", "1,2-dihydropyridazine-3,6-dione"),
    ("phthalic hydrazide", "2,3-dihydrophthalazine-1,4-dione"),
    ("phthalic acid hydrazide", "2,3-dihydrophthalazine-1,4-dione"),
    ("phthalhydrazide", "2,3-dihydrophthalazine-1,4-dione"),
];

/// Whether what follows a group has one place for it only, so that a number before the group is
/// the group's own: "4-tolylboronic acid", "2-tolylhydrazine", "di(4-tolyl)amine".
fn one_place(after: &str) -> bool {
    after.is_empty()
        || after.starts_with([' ', ')', ']', '}'])
        || [
            "boron", "aceti", "aceta", "aceto", "acetyl", "methan", "methyl", "hydrazin", "amin", "imin", "amid", "oxy", "sulf", "sulph", "thio", "selen", "tellur", "carbon", "carbox", "carbam", "carbin", "carbinol", "phosph", "arson", "arsin", "arsan",
            "stann", "silan", "silyl", "boran", "magnes", "lithium", "zinc", "mercur", "urea", "isocyan", "isothiocyan", "cyan", "azo", "azid", "diaz", "triaz", "disulf", "trifluorobor", "maleimid", "succinimid", "phthalimid", "ethyn", "glyox", "form", "nitr",
        ]
        .iter()
        .any(|w| after.starts_with(w))
}

/// Words with one meaning, wherever they stand: "trimethylsiloxy", "carboxamidine", "amyl",
/// "pentafluorobenzyl", "…piperidine-1-oxyl", "4-methylbenzothioate"; esters of isocyanuric
/// acid; and spaces that are missing or do not belong ("methyl (4-chlorophenyl) acetate").
pub(crate) fn usual_words(name: &str) -> Option<String> {
    let low = name.to_ascii_lowercase();
    if let Some(n) = metal_salts(&low).or_else(|| acyl_dihalide(&low)) {
        return Some(n);
    }
    // "thiophene-2-carboxaldehyde", "isonicotinic hydrazide", "4-nitrobenzhydrazide".
    if low.contains("carboxaldehyde") {
        return Some(name.replace("carboxaldehyde", "carbaldehyde")).filter(|n| n != name);
    }
    // (The hydrazides of these two acids are rings.)
    if let Some((_, ring)) = CYCLIC_HYDRAZIDES.iter().find(|h| h.0 == low) {
        return Some(ring.to_string());
    }
    if let Some(h) = low.strip_suffix("ic hydrazide") {
        return Some(format!("{}ic acid hydrazide", &name[..h.len()]));
    }
    if let Some((h, new)) = [("benzhydrazide", "benzohydrazide"), ("acethydrazide", "acetohydrazide"), ("nicotinhydrazide", "nicotinohydrazide")].iter().find_map(|(old, new)| low.strip_suffix(old).map(|h| (h, new))) {
        return Some(format!("{}{new}", &name[..h.len()]));
    }
    // "N-acetyl-4-aminobenzoic acid": the only nitrogen atom is that of the amino group.
    if let Some((group, at, rest)) = low.split_once("-amino").and_then(|(h, rest)| {
        let (group, at) = h.strip_prefix("n,n-di").map(|_| &h[4..]).or_else(|| h.strip_prefix("n-"))?.rsplit_once('-')?;
        Some((group, at, rest))
    }) {
        let one = !["pyr", "azol", "azin", "indol", "quinol", "purin", "amid", "amin", "anil", "imid", "urea", "piper", "morph", "nitrile", " ester"].iter().any(|w| rest.contains(w));
        if one && !rest.is_empty() && group.ends_with("yl") && !group.contains(' ') && !at.is_empty() && at.chars().all(|c| c.is_ascii_digit()) {
            return Some(format!("{at}-({group}amino){rest}"));
        }
    }
    // "N-acetylsarcosine": its nitrogen atom has a methyl group already.
    if let Some(h) = low.strip_suffix("sarcosine").filter(|h| h.starts_with("n-") && h.len() > 3) {
        return Some(format!("{}-N-methylglycine", &name[..h.len()]));
    }
    // "triallyl isocyanurate", "tris(2-hydroxyethyl) isocyanurate".
    for (acid, form) in [(" isocyanurate", "1,3,5-tris({})-1,3,5-triazinane-2,4,6-trione"), (" cyanurate", "2,4,6-tris[({})oxy]-1,3,5-triazine")] {
        if let Some(h) = low.strip_suffix(acid) {
            let g = h.strip_prefix("tris(").and_then(|g| g.strip_suffix(')')).or_else(|| h.strip_prefix("tri"))?;
            let g = if g == "glycidyl" { "oxiran-2-ylmethyl" } else { g };
            return (!g.contains(' ')).then(|| form.replace("{}", g));
        }
    }
    // "4-bromophenacyl bromide".
    for x in ["bromo", "chloro", "iodo", "fluoro"] {
        if let Some(h) = low.strip_suffix(&format!("phenacyl {}ide", &x[..x.len() - 1])) {
            let ring = if h.is_empty() { String::new() } else { crate::readmore::numbered_letter(&format!("{h}benzene")).and_then(|t| t.strip_suffix("benzene").map(str::to_string)).unwrap_or_else(|| h.to_string()) };
            let ps = parts(&ring)?;
            if ps.iter().any(|p| p.at.is_empty() || p.at.iter().any(|l| !["2", "3", "4", "5", "6"].contains(&l.as_str())) || certain(p).is_none()) {
                return None;
            }
            return Some(format!("2-{x}-1-({}phenyl)ethan-1-one", joined(&ps.iter().filter_map(certain).collect::<Vec<_>>())));
        }
    }
    // "2-chlorotrityl chloride": the numbers are those of one of its three rings.
    if let Some(k) = low.find("trityl").filter(|&k| k > 0 && !low[k + 6..].starts_with(|c: char| c.is_ascii_lowercase())) {
        let from = low[..k].rfind([' ', '(', '[']).map_or(0, |i| i + 1);
        let ps = parts(&name[from..k])?;
        let ring = |l: &String| ["2", "3", "4", "5", "6"].contains(&l.as_str());
        if !ps.is_empty() && ps.iter().all(|p| !p.at.is_empty() && p.at.iter().all(ring) && certain(p).is_some()) {
            let groups = joined(&ps.iter().filter_map(certain).collect::<Vec<_>>());
            return Some(format!("{}({groups}phenyl)(diphenyl)methyl{}", &name[..from], &name[k + 6..]));
        }
    }
    // "ethyl trimethylsilanecarboxylate": a silyl group on formic acid.
    if let Some(h) = low.strip_suffix("silanecarboxylate") {
        let (alkyl, groups) = h.rsplit_once(' ')?;
        let three = crate::phosphorus::groups(groups, Some(3)).is_some_and(|g| g.len() == 3);
        return three.then(|| format!("{} ({groups}silyl)formate", &name[..alkyl.len()]));
    }
    // "(2,2-diphenylvinyl)", "(2-nitrovinyl)": with groups of its own.
    // (Each with its number, from the mark on: "methylvinyl ether" has two groups.)
    let numbered = |k: usize| {
        let run = &low[low[..k].rfind(['(', '[', '{']).map_or(0, |x| x + 1)..k];
        run.starts_with(|c: char| c.is_ascii_digit()) && run.ends_with(|c: char| c.is_ascii_alphabetic()) && parts(run).is_some_and(|ps| !ps.is_empty() && ps.iter().all(|p| !p.at.is_empty() && certain(p).is_some()))
    };
    if let Some(k) = low.match_indices("vinyl").map(|x| x.0).find(|&k| k > 0 && numbered(k)) {
        return Some(format!("{}ethenyl{}", &name[..k], &name[k + 5..]));
    }
    // The word, what the reader calls it, and whether it may stand inside a longer word.
    const WORDS: &[(&str, &str, bool)] = &[
        ("phenyldiazonium", "benzenediazonium", false),
        ("2-tolyl", "o-tolyl", true),
        ("3-tolyl", "m-tolyl", true),
        ("4-tolyl", "p-tolyl", true),
        ("phenacyl", "[2-oxo-2-phenylethyl]", false),
        ("tert-butyldimethylsiloxy", "{[tert-butyl(dimethyl)silyl]oxy}", false),
        ("tert-butyldiphenylsiloxy", "{[tert-butyl(diphenyl)silyl]oxy}", false),
        ("trimethylsiloxy", "[(trimethylsilyl)oxy]", true),
        ("triethylsiloxy", "[(triethylsilyl)oxy]", true),
        ("triisopropylsiloxy", "[(triisopropylsilyl)oxy]", true),
        ("triphenylsiloxy", "[(triphenylsilyl)oxy]", true),
        ("carboxamidine", "carboximidamide", true),
        ("piperidine 1-oxyl", "piperidin-1-oxyl", true),
        ("piperidine-1-oxyl", "piperidin-1-oxyl", true),
        ("piperidine-n-oxyl", "piperidin-1-oxyl", true),
        ("piperidine n-oxyl", "piperidin-1-oxyl", true),
        ("piperidinyl-1-oxyl", "piperidin-1-oxyl", true),
        ("pyrrolidine-1-oxyl", "pyrrolidin-1-oxyl", true),
        ("pyrrolidine 1-oxyl", "pyrrolidin-1-oxyl", true),
        ("pyrrolidine-n-oxyl", "pyrrolidin-1-oxyl", true),
        ("benzothioate", "benzene-1-carbothioate", true),
        ("naphthalencarbothioate", "naphthalenecarbothioate", true),
        ("n-amyl", "pentyl", false),
        ("amyl", "pentyl", false),
        ("di-nitrate", "dinitrate", false),
        ("di-acetate", "diacetate", false),
        ("phenylene bis(", "phenylenebis(", true),
        ("1-naphthoxy", "[(naphthalen-1-yl)oxy]", false),
        ("2-naphthoxy", "[(naphthalen-2-yl)oxy]", false),
        ("α-naphthoxy", "[(naphthalen-1-yl)oxy]", false),
        ("β-naphthoxy", "[(naphthalen-2-yl)oxy]", false),
        ("carbethoxyethylidene", "[1-(ethoxycarbonyl)ethylidene]", true),
        ("carbomethoxyethylidene", "[1-(methoxycarbonyl)ethylidene]", true),
        ("carbethoxymethyl", "[(ethoxycarbonyl)methyl]", true),
        ("carbomethoxymethyl", "[(methoxycarbonyl)methyl]", true),
        ("carbethoxy", "(ethoxycarbonyl)", true),
        ("carbomethoxy", "(methoxycarbonyl)", true),
        ("carbobenzoxy", "[(benzyloxy)carbonyl]", true),
        ("hydrazino", "hydrazinyl", true),
        ("camsylate", "(7,7-dimethyl-2-oxobicyclo[2.2.1]heptan-1-yl)methanesulfonate", false),
        ("brosylate", "4-bromobenzene-1-sulfonate", false),
    ];
    for (old, new, inside) in WORDS {
        for (k, _) in low.match_indices(old) {
            let before = &low[..k];
            // ("isoamyl", "tert-amyl" and "sec-amyl" are other groups.)
            if old.ends_with("amyl") && ["tert-", "t-", "sec-", "iso", "neo"].iter().any(|p| before.ends_with(p)) {
                continue;
            }
            let counted = new.ends_with("yl") && ["di", "tri"].iter().any(|m| before.strip_suffix(m).is_some_and(|b| !b.ends_with(|c: char| c.is_ascii_alphabetic())));
            if !inside && !counted && before.ends_with(|c: char| c.is_ascii_alphabetic()) {
                continue;
            }
            let after = &low[k + old.len()..];
            if after.starts_with("idene") || old.ends_with("methyl") && after.starts_with("ene") {
                continue;
            }
            // ("(1-carbethoxyethylidene)…": with its number.)
            if new.starts_with("[1-") && before.ends_with("1-") {
                continue;
            }
            // (In "3-tolylpropanoic acid" the number is that of the chain.)
            if old.ends_with("-tolyl") {
                // (A urea or hydrazine has numbers too, "1-phenyl-3-tolylurea".)
                let numbered = ["urea", "thiourea", "hydrazin", "triaz", "diaz", "azo", "carbon"].iter().any(|w| after.starts_with(w));
                if !one_place(after) || numbered && !(before.is_empty() || before.ends_with([' ', '(', '[', '{'])) {
                    continue;
                }
            }
            // ("siloxybutyl" without a number does not say where on the chain.)
            if old.ends_with("siloxy") && !before.ends_with('-') && ["ethyl", "propyl", "butyl", "pentyl", "hexyl", "heptyl", "octyl", "decyl"].iter().any(|c| after.starts_with(c)) {
                return None;
            }
            let wrapped = new.starts_with(['[', '{', '(']) && new.ends_with([']', '}', ')']) && before.ends_with(['(', '[']) && after.starts_with([')', ']']);
            let new = if wrapped { &new[1..new.len() - 1] } else { new };
            return Some(format!("{}{new}{}", &name[..k], &name[k + old.len()..]));
        }
    }
    // "pentafluorobenzyl bromide": five groups on the five free places of the ring.
    for x in ["pentafluorobenzyl", "pentachlorobenzyl"] {
        if let Some(k) = low.find(x).filter(|&k| !low[..k].ends_with('-') || low[..k].ends_with("n-")) {
            let after = &low[k + x.len()..];
            if !after.starts_with("idene") {
                let alone = after.is_empty() || after.starts_with([' ', ')', ']']);
                let word = format!("2,3,4,5,6-{x}");
                return Some(if alone && !low[..k].ends_with("n-") { format!("{}{word}{}", &name[..k], &name[k + x.len()..]) } else { format!("{}({word}){}", &name[..k], &name[k + x.len()..]) });
            }
        }
    }
    // An acid with one place for the group in marks before it, and a space too many: "methyl
    // (4-chlorophenyl) acetate", "diethyl (cyanomethyl) phosphonate".
    let ws = words(name);
    if let [ester, group, acid] = &ws[..] {
        let small = group.to_ascii_lowercase();
        let marked = group.starts_with(['(', '[']) && crate::readwords::level_end(group, 1) + 1 == group.len();
        let ester_low = ester.to_ascii_lowercase();
        let one = ["methyl", "ethyl", "propyl", "isopropyl", "butyl", "tert-butyl", "benzyl", "allyl", "phenyl"].contains(&ester_low.as_str());
        let two = ["dimethyl", "diethyl", "diisopropyl", "dibutyl", "diphenyl", "dibenzyl", "di-tert-butyl"].contains(&ester_low.as_str());
        let acid = acid.to_ascii_lowercase();
        // (A longer chain has several places for the group.)
        if marked && small[..small.len() - 1].ends_with("yl") && (one && ["acetate", "carbamate"].contains(&acid.as_str()) || two && acid == "phosphonate") {
            return Some(format!("{ester} {group}{acid}"));
        }
        // "di-tert-butyl (azanediylbis(ethane-2,1-diyl)) dicarbamate".
        if marked && two && acid == "dicarbamate" && small.trim_end_matches([')', ']']).ends_with("diyl") {
            return Some(format!("{ester} {group}{acid}"));
        }
    }
    // "1,4-phenylenebis(methylene)diacetate": an ester of the diol without its space.
    if !low.contains(' ') && low.trim_end_matches(')').ends_with("ate") && (low.starts_with("1,4-phenylene") || low.starts_with("1,3-phenylene") || low.starts_with(|c: char| c.is_ascii_alphabetic() || c == '(')) {
        for joint in ["diyl)", "methylene)", "phenylene)"] {
            for (k, _) in low.match_indices(joint) {
                let end = k + joint.len();
                let rest = &low[end..];
                let level = low[..end].matches(['(', '[']).count() == low[..end].matches([')', ']']).count();
                // (A phosphonate or boronate has the group on its own atom.)
                let on_centre = ["phosphon", "phosphin", "boron", "borin", "arson", "arsin"].iter().any(|w| rest.contains(w));
                if level && !on_centre && (rest.starts_with("di") && !rest.starts_with("diyl") || rest.starts_with("bis(")) {
                    return Some(format!("{} {}", &name[..end], &name[end..]));
                }
            }
        }
    }
    None
}

/// Cinnamic acids with a group on the double bond, whose usual name leaves E or Z open: "ethyl
/// α-cyanocinnamate" → "ethyl 2-cyano-3-phenylprop-2-enoate", "α-cyano-4-hydroxycinnamic acid".
pub(crate) fn cinnamics(w: &str) -> Option<String> {
    let low = w.to_lowercase();
    if low.len() != w.len() {
        return None;
    }
    let (word, end) = [("cinnamic acid", "prop-2-enoic acid"), ("cinnamate", "prop-2-enoate"), ("cinnamamide", "prop-2-enamide"), ("cinnamonitrile", "prop-2-enenitrile"), ("cinnamaldehyde", "prop-2-enal"), ("cinnamoyl", "prop-2-enoyl")].into_iter().find(|x| low.ends_with(x.0))?;
    let ps = parts(&low[..low.len() - word.len()])?;
    let (mut chain, mut ring) = (Vec::new(), Vec::new());
    for p in &ps {
        let p = certain(p)?;
        match p.at.iter().map(String::as_str).collect::<Vec<_>>()[..] {
            ["α"] => chain.push(Part { at: vec!["2".into()], group: p.group }),
            ["β"] => chain.push(Part { at: vec!["3".into()], group: p.group }),
            _ if !p.at.is_empty() && p.at.iter().all(|l| ["2", "3", "4", "5", "6"].contains(&l.as_str())) => ring.push(p),
            _ => return None,
        }
    }
    if chain.is_empty() {
        return None;
    }
    chain.push(Part { at: vec!["3".into()], group: format!("({}phenyl)", joined(&ring)) });
    Some(format!("{}{end}", joined(&chain)))
}
