//! Words of published names that the systematic reader does not know: older names of groups
//! and rings ("2-thienyl", "mesityl", "2-naphthol", "4-picoline", "1-butyl-3-methylimidazolium"),
//! names of classes ("ethyl phenyl ether", "allyl alcohol", "benzoic acid methyl ester") and
//! deuterium written after the name of what carries it ("quinoline-2-d"). All of it is tried
//! only for a name that is not read as it stands.

use crate::doc::Doc;
use crate::formats;
use crate::readfix::{prefix_start, top_start};

/// What may stand before a locant that begins a prefix or a name.
fn boundary(c: Option<char>) -> bool {
    c.is_none_or(|c| matches!(c, '-' | '(' | '[' | '{' | ' '))
}

/// The locant of the word at `k`: "2-" in "5-chloro-2-pyridyl". Its start and its digits.
fn locant_before(s: &str, k: usize) -> Option<(usize, String)> {
    let h = s[..k].strip_suffix('-')?;
    let n = h.len() - h.trim_end_matches(|c: char| c.is_ascii_digit()).len();
    if n == 0 || n > 2 {
        return None;
    }
    let l = h.len() - n;
    boundary(h[..l].chars().next_back()).then(|| (l, h[l..].to_string()))
}

/// Where the prefixes with number locants that end at `end` begin: "5-chloro", "3,4-dimethoxy",
/// "4-hydroxy-3-methoxy", "3,5-bis(trifluoromethyl)". `end` itself where there are none.
fn prefix_run_start(s: &str, end: usize) -> usize {
    let b = s.as_bytes();
    let mut start = end;
    let mut i = end;
    loop {
        let p = prefix_start(s, i);
        if p == i || p == 0 || b[p - 1] != b'-' || matches!(&s[p..i], "di" | "tri" | "tetra" | "bis" | "tris" | "tetrakis") {
            break;
        }
        let mut l = p - 1;
        while l > 0 && (b[l - 1].is_ascii_digit() || b[l - 1] == b',') {
            l -= 1;
        }
        if l == p - 1 || !b[l].is_ascii_digit() {
            break;
        }
        start = l;
        // Another prefix before this one: "4-hydroxy-" before "3-methoxy".
        if l >= 2 && b[l - 1] == b'-' && (b[l - 2].is_ascii_lowercase() || matches!(b[l - 2], b')' | b']')) {
            i = l - 1;
        } else {
            break;
        }
    }
    start
}

/// `s` with `s[g..end]` replaced by the group `inner`, in enclosing marks where it stands
/// inside a longer word. The new text and where to go on in it.
fn put_group(s: &str, g: usize, end: usize, inner: &str) -> (String, usize) {
    let before = s[..g].chars().next_back();
    let after = s[end..].chars().next();
    let enclosed = matches!((before, after), (Some('('), Some(')')) | (Some('['), Some(']')) | (Some('{'), Some('}')));
    // (A word of its own, also after the descriptor of the word: "(e)-".)
    let word = s[..g].rfind(' ').map_or(0, |p| p + 1);
    let lead = &s[word..g];
    let described = lead.len() > 3 && lead.starts_with('(') && lead.ends_with(")-") && lead[1..lead.len() - 2].chars().all(|c| c.is_ascii_digit() || ",ezrs′'".contains(c));
    let alone = (before.is_none_or(|c| c == ' ') || described) && after.is_none_or(|c| c == ' ');
    let new = if enclosed || alone { inner.to_string() } else { format!("({inner})") };
    (format!("{}{}{}", &s[..g], new, &s[end..]), g + new.len())
}

/// Names of ring groups with the locant in front, as the older rules had them: the word, and
/// the group with `{}` for its locant.
const GROUPS: &[(&str, &str)] = &[
    ("naphthalenyl", "naphthalen-{}-yl"),
    ("naphthyl", "naphthalen-{}-yl"),
    ("benzothienyl", "1-benzothiophen-{}-yl"),
    ("thienyl", "thiophen-{}-yl"),
    ("benzofuranyl", "1-benzofuran-{}-yl"),
    ("benzofuryl", "1-benzofuran-{}-yl"),
    ("tetrahydrofuranyl", "oxolan-{}-yl"),
    ("tetrahydrofuryl", "oxolan-{}-yl"),
    ("tetrahydropyranyl", "oxan-{}-yl"),
    ("furanyl", "furan-{}-yl"),
    ("furyl", "furan-{}-yl"),
    ("pyridinyl", "pyridin-{}-yl"),
    ("pyridyl", "pyridin-{}-yl"),
    ("picolyl", "(pyridin-{}-yl)methyl"),
    ("isoquinolinyl", "isoquinolin-{}-yl"),
    ("isoquinolyl", "isoquinolin-{}-yl"),
    ("quinolinyl", "quinolin-{}-yl"),
    ("quinolyl", "quinolin-{}-yl"),
    ("pyrrolidinyl", "pyrrolidin-{}-yl"),
    ("pyrrolyl", "1h-pyrrol-{}-yl"),
    ("indolyl", "1h-indol-{}-yl"),
    ("pyrimidinyl", "pyrimidin-{}-yl"),
    ("pyrimidyl", "pyrimidin-{}-yl"),
    ("pyrazinyl", "pyrazin-{}-yl"),
    ("pyridazinyl", "pyridazin-{}-yl"),
    ("thiazolyl", "1,3-thiazol-{}-yl"),
    ("oxazolyl", "1,3-oxazol-{}-yl"),
    ("imidazolyl", "1h-imidazol-{}-yl"),
    ("pyrazolyl", "1h-pyrazol-{}-yl"),
    ("piperidinyl", "piperidin-{}-yl"),
    ("piperidyl", "piperidin-{}-yl"),
    ("piperazinyl", "piperazin-{}-yl"),
    ("morpholinyl", "morpholin-{}-yl"),
    ("indanyl", "2,3-dihydro-1h-inden-{}-yl"),
    ("anthracenyl", "anthracen-{}-yl"),
    ("anthryl", "anthracen-{}-yl"),
    ("phenanthrenyl", "phenanthren-{}-yl"),
    ("phenanthryl", "phenanthren-{}-yl"),
    ("pyrenyl", "pyren-{}-yl"),
    ("aziridinyl", "aziridin-{}-yl"),
    ("azetidinyl", "azetidin-{}-yl"),
    ("azepanyl", "azepan-{}-yl"),
    ("oxiranyl", "oxiran-{}-yl"),
    ("oxetanyl", "oxetan-{}-yl"),
    ("thietanyl", "thietan-{}-yl"),
    ("thiomorpholinyl", "thiomorpholin-{}-yl"),
    ("isoxazolyl", "1,2-oxazol-{}-yl"),
    ("isothiazolyl", "1,2-thiazol-{}-yl"),
    ("tetrazolyl", "1h-tetrazol-{}-yl"),
    ("benzotriazolyl", "1h-benzotriazol-{}-yl"),
    ("acridinyl", "acridin-{}-yl"),
    ("purinyl", "9h-purin-{}-yl"),
    ("fluorenyl", "9h-fluoren-{}-yl"),
    ("carbazolyl", "9h-carbazol-{}-yl"),
    ("adamantyl", "adamantan-{}-yl"),
    ("cyclohexenyl", "cyclohex-{}-en-1-yl"),
    ("cyclopentenyl", "cyclopent-{}-en-1-yl"),
    ("propenyl", "prop-{}-en-1-yl"),
    ("butenyl", "but-{}-en-1-yl"),
    ("pentenyl", "pent-{}-en-1-yl"),
    ("hexenyl", "hex-{}-en-1-yl"),
    ("propynyl", "prop-{}-yn-1-yl"),
    ("butynyl", "but-{}-yn-1-yl"),
    ("pentynyl", "pent-{}-yn-1-yl"),
    ("hexynyl", "hex-{}-yn-1-yl"),
];

/// "2-thienyl" → "thiophen-2-yl", "5-chloro-2-pyridyl" → "5-chloropyridin-2-yl" (the groups
/// before the locant stand on the ring), "di-2-pyridyl" → "bis(pyridin-2-yl)".
fn located_groups(s: &str) -> String {
    let mut s = s.to_string();
    for (word, form) in GROUPS {
        let mut from = 0;
        while let Some(k) = s[from..].find(word).map(|k| k + from) {
            let end = k + word.len();
            from = end;
            let Some((l, loc)) = locant_before(&s, k) else { continue };
            // (Not "naphthylene", "pyridylidene", "naphthylamine" and the like.)
            if ["ene", "idene", "ium", "amine", "ide"].iter().any(|t| s[end..].starts_with(t)) {
                continue;
            }
            // ("2-cyclopentenylacetic acid": the locant may be the acid's.)
            if word.starts_with("cyclo") && loc != "1" && s[end..].starts_with(|c: char| c.is_ascii_lowercase()) {
                continue;
            }
            let ring = form.replace("{}", &loc);
            // "di-2-pyridyl": the multiplying prefix of the group.
            let multiplied = [("tetra-", "tetrakis"), ("tri-", "tris"), ("di-", "bis")]
                .iter()
                .find(|(m, _)| s[..l].ends_with(m) && boundary(s[..l - m.len()].chars().next_back()))
                .map(|&(m, full)| (l - m.len(), full));
            if let Some((g, full)) = multiplied {
                let new = format!("{full}({ring})");
                s = format!("{}{}{}", &s[..g], new, &s[end..]);
                from = g + new.len();
                continue;
            }
            // The groups on the ring stand before its locant: "5-chloro-2-pyridyl".
            let g = if l > 0 && s[..l].ends_with('-') { prefix_run_start(&s, l - 1) } else { l };
            let inner = if g + 1 < l {
                let run = &s[g..l - 1];
                if ring.starts_with(|c: char| c.is_ascii_digit()) { format!("{run}-{ring}") } else { format!("{run}{ring}") }
            } else {
                ring
            };
            let g = if g + 1 < l { g } else { l };
            let (t, next) = put_group(&s, g, end, &inner);
            s = t;
            from = next;
        }
    }
    s
}

/// Names of compounds and of suffixes with the locant in front: the word, its form with `{}`
/// for the locant, and the locants it takes (any where none is given).
pub(crate) const PARENTS: &[(&str, &str, &str)] = &[
    ("naphthoic acid", "naphthalene-{}-carboxylic acid", "12"),
    ("naphthoate", "naphthalene-{}-carboxylate", "12"),
    ("naphthamido", "naphthalene-{}-carboxamido", "12"),
    ("naphthamide", "naphthalene-{}-carboxamide", "12"),
    ("naphthaldehyde", "naphthalene-{}-carbaldehyde", "12"),
    ("naphthonitrile", "naphthalene-{}-carbonitrile", "12"),
    ("naphthoyl", "(naphthalene-{}-carbonyl)", "12"),
    ("naphthol", "naphthalen-{}-ol", "12"),
    ("naphthylamine", "naphthalen-{}-amine", "12"),
    ("furoic acid", "furan-{}-carboxylic acid", "23"),
    ("furoate", "furan-{}-carboxylate", "23"),
    ("furaldehyde", "furan-{}-carbaldehyde", "23"),
    ("furoyl", "(furan-{}-carbonyl)", "23"),
    ("thenoyl", "(thiophene-{}-carbonyl)", "23"),
    ("pyridone", "pyridin-{}(1h)-one", "24"),
    ("pyridinone", "pyridin-{}(1h)-one", "24"),
    ("quinolone", "quinolin-{}(1h)-one", "24"),
    ("quinolinone", "quinolin-{}(1h)-one", "24"),
    ("pyrrolidone", "pyrrolidin-{}-one", "23"),
    ("pyrrolidinone", "pyrrolidin-{}-one", "23"),
    ("piperidone", "piperidin-{}-one", "234"),
    ("piperidinone", "piperidin-{}-one", "234"),
    ("picoline", "{}-methylpyridine", "234"),
    ("fluorenone", "9h-fluoren-9-one", "9"),
    ("indanone", "2,3-dihydro-1h-inden-1-one", "1"),
    ("indanone", "1,3-dihydro-2h-inden-2-one", "2"),
    ("tetralone", "3,4-dihydronaphthalen-1(2h)-one", "1"),
    ("tetralone", "3,4-dihydronaphthalen-2(1h)-one", "2"),
    ("oxazoline", "4,5-dihydro-1,3-oxazole", "2"),
    ("thiazoline", "4,5-dihydro-1,3-thiazole", "2"),
    ("imidazoline", "4,5-dihydro-1h-imidazole", "2"),
    ("pyrazoline", "4,5-dihydro-1h-pyrazole", "2"),
    ("pyrroline", "3,4-dihydro-2h-pyrrole", "1"),
    ("pyrroline", "2,3-dihydro-1h-pyrrole", "2"),
    ("pyrroline", "2,5-dihydro-1h-pyrrole", "3"),
    ("cyclohexenone", "cyclohex-{}-en-1-one", "23"),
    ("cyclopentenone", "cyclopent-{}-en-1-one", "23"),
];

/// "2-naphthol" → "naphthalen-2-ol", "6-bromo-2-naphthoic acid" → "6-bromonaphthalene-2-
/// carboxylic acid", "5-methoxy-1-indanone" → "5-methoxy-2,3-dihydro-1h-inden-1-one".
fn located_parents(s: &str) -> String {
    let mut s = s.to_string();
    for (word, form, locs) in PARENTS {
        let mut from = 0;
        while let Some(k) = s[from..].find(word).map(|k| k + from) {
            let end = k + word.len();
            from = end;
            let Some((l, loc)) = locant_before(&s, k) else { continue };
            if !locs.is_empty() && !(loc.len() == 1 && locs.contains(loc.as_str())) {
                continue;
            }
            let new = form.replace("{}", &loc);
            // "6-bromo-2-naphthol": the hyphen before the locant goes where a letter follows.
            let lettered = new.starts_with(|c: char| c.is_ascii_alphabetic());
            let joined = lettered && l >= 2 && s[..l].ends_with('-') && s[..l - 1].ends_with(|c: char| c.is_ascii_alphabetic() || c == ')' || c == ']');
            let g = if joined { l - 1 } else { l };
            s = format!("{}{}{}", &s[..g], new, &s[end..]);
            from = g + new.len();
        }
    }
    s
}

/// Names built on a benzene ring whose groups are cited in front of the whole word: the word,
/// its form with `{}` for the groups on the ring, and whether it is a group.
const ARYL: &[(&str, &str, bool)] = &[
    ("phenethylamine", "2-({}phenyl)ethan-1-amine", false),
    ("phenethyl alcohol", "2-({}phenyl)ethan-1-ol", false),
    ("phenethoxy", "2-({}phenyl)ethoxy", true),
    ("phenethyl", "2-({}phenyl)ethyl", true),
    ("styryl", "2-({}phenyl)ethenyl", true),
    ("hydrocinnamic acid", "3-({}phenyl)propanoic acid", false),
    ("hydrocinnamate", "3-({}phenyl)propanoate", false),
    ("hydrocinnamoyl", "3-({}phenyl)propanoyl", true),
    ("hydrocinnamaldehyde", "3-({}phenyl)propanal", false),
    ("cinnamyl", "3-({}phenyl)prop-2-en-1-yl", true),
    ("cinnamoyl", "3-({}phenyl)prop-2-enoyl", true),
    ("cinnamic acid", "3-({}phenyl)prop-2-enoic acid", false),
    ("cinnamate", "3-({}phenyl)prop-2-enoate", false),
    ("cinnamamido", "3-({}phenyl)prop-2-enoylamino", true),
    ("cinnamamide", "3-({}phenyl)prop-2-enamide", false),
    ("cinnamaldehyde", "3-({}phenyl)prop-2-enal", false),
    ("cinnamonitrile", "3-({}phenyl)prop-2-enenitrile", false),
    ("benzhydrol", "({}phenyl)(phenyl)methanol", false),
    ("methacrylamido", "({}2-methylprop-2-enoyl)amino", true),
    ("acrylamido", "({}prop-2-enoyl)amino", true),
    ("methacryloyl", "{}2-methylprop-2-enoyl", true),
    ("acryloyl", "{}prop-2-enoyl", true),
    ("methacrylamide", "{}2-methylprop-2-enamide", false),
    ("acrylamide", "{}prop-2-enamide", false),
    ("methacrylonitrile", "{}2-methylprop-2-enenitrile", false),
    ("acrylonitrile", "{}prop-2-enenitrile", false),
    ("acrylaldehyde", "{}prop-2-enal", false),
    ("isobutyramido", "({}2-methylpropanoyl)amino", true),
    ("butyramido", "({}butanoyl)amino", true),
    ("propionamido", "({}propanoyl)amino", true),
];

/// "4-methoxystyryl" → "[2-(4-methoxyphenyl)ethenyl]", "4-fluorophenethyl" →
/// "[2-(4-fluorophenyl)ethyl]", "methyl 4-chlorocinnamate" → "methyl 3-(4-chlorophenyl)prop-2-
/// enoate", "3-phenylacrylamido" → "[(3-phenylprop-2-enoyl)amino]": the prefixes cited before
/// the word stand inside it.
fn aryl_words(s: &str) -> String {
    let mut s = s.to_string();
    for (word, form, group) in ARYL {
        let mut from = 0;
        while let Some(k) = s[from..].find(word).map(|k| k + from) {
            let end = k + word.len();
            from = end;
            let g = prefix_run_start(&s, k);
            let run = &s[g..k];
            let (a, z) = form.split_once("{}").unwrap_or((form, ""));
            let inner = if run.is_empty() {
                if *word == "benzhydrol" {
                    continue;
                }
                format!("{a}{z}").replace("(phenyl)", "phenyl")
            } else if z.starts_with(|c: char| c.is_ascii_digit()) {
                format!("{a}{run}-{z}")
            } else {
                format!("{a}{run}{z}")
            };
            if *group {
                let (t, next) = put_group(&s, g, end, &inner);
                s = t;
                from = next;
            } else {
                let sep = if s[..g].ends_with(|c: char| c.is_ascii_alphabetic() || c == ')' || c == ']') { "-" } else { "" };
                s = format!("{}{sep}{inner}{}", &s[..g], &s[end..]);
                from = g + sep.len() + inner.len();
            }
        }
    }
    s
}

/// Plain replacements, tried in this order: a word that contains another stands before it.
const WORDS: &[(&str, &str)] = &[
    ("sulph", "sulf"),
    ("hydrochloride salt", "hydrochloride"),
    ("hydrobromide salt", "hydrobromide"),
    (" hcl salt", " hydrochloride"),
    // "trimethylsulfoxonium iodide", "trimethyloxosulfonium iodide".
    ("(oxo)sulfonium", "(oxo)-λ4-sulfanium"),
    ("oxosulfonium", "(oxo)-λ4-sulfanium"),
    ("sulfoxonium", "(oxo)-λ4-sulfanium"),
    ("selenoxonium", "(oxo)-λ4-selanium"),
    ("telluroxonium", "(oxo)-λ4-tellanium"),
    // The older words of the acids of arsenic and antimony ("triethyl arsenite").
    (" orthoarsenate", " arsorate"),
    (" orthoarsenite", " arsorite"),
    (" arsenate", " arsorate"),
    (" arsenite", " arsorite"),
    (" antimonate", " stiborate"),
    (" antimonite", " stiborite"),
    // Acids of sulfur and phosphorus under their usual names.
    ("sulfamic acid", "sulfuramidic acid"),
    ("sulfamate", "sulfuramidate"),
    ("sulfamide", "sulfuric diamide"),
    ("vinylsulfonic", "ethenesulfonic"),
    ("vinylsulfonate", "ethenesulfonate"),
    ("vinylsulfonamide", "ethenesulfonamide"),
    ("vinylsulfonyl chloride", "ethenesulfonyl chloride"),
    ("vinylsulfonyl fluoride", "ethenesulfonyl fluoride"),
    ("-λ5-phosphorane", "-λ5-phosphane"),
    ("phosphoranylidene", "-λ5-phosphanylidene"),
    ("phosphoranyl", "-λ5-phosphanyl"),
    ("phosphorane", "-λ5-phosphane"),
    ("pentafluorosulfanyl", "pentafluoro-λ6-sulfanyl"),
    ("pentafluorothio", "pentafluoro-λ6-sulfanyl"),
    ("ylselenenyl", "ylselanyl"),
    ("ylsulfenyl", "ylsulfanyl"),
    ("ylseleno)", "ylselanyl)"),
    ("ylseleno]", "ylselanyl]"),
    ("yltelluro)", "yltellanyl)"),
    ("ylsilanyl", "ylsilyl"),
    // Usual names of compounds and of groups.
    ("anisyl alcohol", "(4-methoxyphenyl)methanol"),
    ("anisaldehyde", "4-methoxybenzaldehyde"),
    ("salicylaldehyde", "2-hydroxybenzaldehyde"),
    ("salicylamide", "2-hydroxybenzamide"),
    ("acetylsalicylate", "2-(acetyloxy)benzoate"),
    ("phenylpyruvate", "2-oxo-3-phenylpropanoate"),
    ("salicylate", "2-hydroxybenzoate"),
    ("salicylic acid", "2-hydroxybenzoic acid"),
    ("salicyloyl", "(2-hydroxybenzoyl)"),
    ("salicylidene", "(2-hydroxybenzylidene)"),
    ("styrene oxide", "2-phenyloxirane"),
    ("cyclohexene oxide", "7-oxabicyclo[4.1.0]heptane"),
    ("cyclopentene oxide", "6-oxabicyclo[3.1.0]hexane"),
    ("propylene oxide", "2-methyloxirane"),
    ("ethylene oxide", "oxirane"),
    ("epichlorohydrin", "2-(chloromethyl)oxirane"),
    ("glycidol", "oxiran-2-ylmethanol"),
    ("glycidyl", "(oxiran-2-ylmethyl)"),
    ("benzhydrol", "diphenylmethanol"),
    ("benzenemethanol", "phenylmethanol"),
    ("benzeneethanol", "2-phenylethanol"),
    ("benzenemethanamine", "phenylmethanamine"),
    ("benzeneethanamine", "2-phenylethanamine"),
    ("benzeneacetic acid", "phenylacetic acid"),
    ("benzenepropanoic acid", "3-phenylpropanoic acid"),
    ("benzeneacetonitrile", "phenylacetonitrile"),
    ("isoindoline", "2,3-dihydro-1h-isoindole"),
    ("isobutoxy", "(2-methylpropoxy)"),
    ("sec-butoxy", "[(butan-2-yl)oxy]"),
    ("cyclopropanoyl", "(cyclopropanecarbonyl)"),
    ("cyclobutanoyl", "(cyclobutanecarbonyl)"),
    ("cyclopentanoyl", "(cyclopentanecarbonyl)"),
    ("cyclohexanoyl", "(cyclohexanecarbonyl)"),
    ("stearyl", "octadecyl"),
    ("cetyl", "hexadecyl"),
    ("caprylic acid", "octanoic acid"),
    ("caprylate", "octanoate"),
    ("capric acid", "decanoic acid"),
    ("caprate", "decanoate"),
    ("lauric acid", "dodecanoic acid"),
    ("laurate", "dodecanoate"),
    ("lauroyl", "dodecanoyl"),
    ("myristic acid", "tetradecanoic acid"),
    ("myristate", "tetradecanoate"),
    ("myristoyl", "tetradecanoyl"),
    ("pimelic acid", "heptanedioic acid"),
    ("pimelate", "heptanedioate"),
    ("suberic acid", "octanedioic acid"),
    ("suberate", "octanedioate"),
    ("azelaic acid", "nonanedioic acid"),
    ("azelate", "nonanedioate"),
    ("sebacic acid", "decanedioic acid"),
    ("sebacate", "decanedioate"),
    ("acetylenedicarboxylate", "but-2-ynedioate"),
    ("acetylenedicarboxylic acid", "but-2-ynedioic acid"),
    ("azodicarboxylate", "diazene-1,2-dicarboxylate"),
    ("hydrazinecarbonyl", "hydrazine-1-carbonyl"),
    ("benzthioamide", "benzenecarbothioamide"),
    ("dithiobenzoate", "benzenecarbodithioate"),
    ("dithioacetate", "ethanedithioate"),
    ("thiobenzoate", "benzenecarbothioate"),
    ("thioacetate", "ethanethioate"),
    ("peroxyacetic acid", "ethaneperoxoic acid"),
    ("peroxybenzoic acid", "benzenecarboperoxoic acid"),
    ("dichlorophosphate", "phosphorodichloridate"),
    ("chlorophosphate", "phosphorochloridate"),
    ("chlorophosphite", "phosphorochloridite"),
    ("glyoxylate", "oxoacetate"),
    ("glyoxylic acid", "oxoacetic acid"),
    ("pyruvate", "2-oxopropanoate"),
    ("lactate", "2-hydroxypropanoate"),
    ("carbazate", "hydrazinecarboxylate"),
    ("thiosemicarbazide", "hydrazinecarbothioamide"),
    ("selenosemicarbazide", "hydrazinecarboselenoamide"),
    ("semicarbazide", "hydrazinecarboxamide"),
    ("sulfonyl hydrazide", "sulfonohydrazide"),
    ("sulfonylhydrazide", "sulfonohydrazide"),
    ("perbenzoic acid", "benzenecarboperoxoic acid"),
    ("hexamethyldisilazide", "bis(trimethylsilyl)azanide"),
    ("ethylenediamine", "ethane-1,2-diamine"),
    ("1,2-phenylenediamine", "benzene-1,2-diamine"),
    ("1,3-phenylenediamine", "benzene-1,3-diamine"),
    ("1,4-phenylenediamine", "benzene-1,4-diamine"),
    ("2-picolinic acid", "picolinic acid"),
    ("3-nicotinic acid", "nicotinic acid"),
    ("4-isonicotinic acid", "isonicotinic acid"),
    ("carboxylic acid hydrazide", "carbohydrazide"),
    ("anoic acid hydrazide", "anehydrazide"),
    ("enoic acid hydrazide", "enehydrazide"),
    ("ynoic acid hydrazide", "ynehydrazide"),
    ("oic acid hydrazide", "ohydrazide"),
    ("ic acid hydrazide", "ohydrazide"),
    ("dibenzothiophen", "dibenzo[b,d]thiophen"),
    ("dibenzofuran", "dibenzo[b,d]furan"),
    ("dibenzoselenophen", "dibenzo[b,d]selenophen"),
    ("lauryl", "dodecyl"),
    ("myristyl", "tetradecyl"),
    ("citronellyl", "(3,7-dimethyloct-6-en-1-yl)"),
    ("piperonyl", "[(2h-1,3-benzodioxol-5-yl)methyl]"),
    ("piperonal", "2h-1,3-benzodioxole-5-carbaldehyde"),
    ("veratraldehyde", "3,4-dimethoxybenzaldehyde"),
    ("veratryl", "[(3,4-dimethoxyphenyl)methyl]"),
    ("vanillyl", "[(4-hydroxy-3-methoxyphenyl)methyl]"),
    // The groups of hydrides as ChemDraw writes them: "phosphaneyl", "diazeneyl".
    ("aneyl", "anyl"),
    ("eneyl", "enyl"),
    // Sulfonates by their short names.
    ("triflate", "trifluoromethanesulfonate"),
    ("tosylate", "4-methylbenzenesulfonate"),
    ("mesylate", "methanesulfonate"),
    ("besylate", "benzenesulfonate"),
    ("triflyl", "(trifluoromethanesulfonyl)"),
    // Groups.
    ("mesitylene", "1,3,5-trimethylbenzene"),
    ("mesityl", "(2,4,6-trimethylphenyl)"),
    ("sulfamyl", "sulfamoyl"),
    ("carbamyl", "carbamoyl"),
    ("tert-amyl", "(2-methylbutan-2-yl)"),
    ("isoamyl", "(3-methylbutyl)"),
    ("prenyl", "(3-methylbut-2-en-1-yl)"),
    ("methallyl", "(2-methylprop-2-en-1-yl)"),
    ("crotyl", "(but-2-en-1-yl)"),
    ("homoallyl", "(but-3-en-1-yl)"),
    ("guanidino", "(carbamimidoylamino)"),
    ("tetrahydropyranyl", "(oxan-2-yl)"),
    ("furfuryl", "(furan-2-ylmethyl)"),
    ("selenophosphinoyl", "phosphoroselenoyl"),
    ("selenophosphinyl", "phosphoroselenoyl"),
    ("selenophosphoryl", "phosphoroselenoyl"),
    ("phosphinothioyl", "phosphorothioyl"),
    ("phosphinoyl", "phosphoryl"),
    ("phosphinyl", "phosphoryl"),
    ("carbimidoyl", "carboximidoyl"),
    ("carbimidate", "carboximidate"),
    ("tetrafluoro-borate", "tetrafluoroborate"),
    ("hexafluoro-phosphate", "hexafluorophosphate"),
    ("bis-trifluoromethyl", "bis(trifluoromethyl)"),
    ("ditrifluoromethyl", "bis(trifluoromethyl)"),
    ("thioacetamide", "ethanethioamide"),
    ("thiobenzamide", "benzenecarbothioamide"),
    ("benzothioamide", "benzenecarbothioamide"),
    ("thioformamide", "methanethioamide"),
    // Unsaturated acids and what is named after them.
    ("methacryloyl", "(2-methylprop-2-enoyl)"),
    ("acryloyl", "(prop-2-enoyl)"),
    ("methacrylonitrile", "2-methylprop-2-enenitrile"),
    ("acrylonitrile", "prop-2-enenitrile"),
    ("methacrylamido", "(2-methylprop-2-enoylamino)"),
    ("acrylamido", "(prop-2-enoylamino)"),
    ("methacrylamide", "2-methylprop-2-enamide"),
    ("methacrolein", "2-methylprop-2-enal"),
    ("acrylaldehyde", "prop-2-enal"),
    ("acrolein", "prop-2-enal"),
    ("acrylohydrazide", "prop-2-enehydrazide"),
    ("crotonic acid", "but-2-enoic acid"),
    ("crotonate", "but-2-enoate"),
    ("crotonaldehyde", "but-2-enal"),
    ("crotonamide", "but-2-enamide"),
    ("crotononitrile", "but-2-enenitrile"),
    ("crotonoyl", "(but-2-enoyl)"),
    ("crotonyl", "(but-2-enoyl)"),
    ("2-propenoic", "prop-2-enoic"),
    ("2-propenoate", "prop-2-enoate"),
    ("2-propenamide", "prop-2-enamide"),
    ("2-propenal", "prop-2-enal"),
    ("2-propenenitrile", "prop-2-enenitrile"),
    ("2-propenoyl", "(prop-2-enoyl)"),
    ("2-propynoic", "prop-2-ynoic"),
    ("2-propynoate", "prop-2-ynoate"),
    ("propenoic", "prop-2-enoic"),
    ("propenoate", "prop-2-enoate"),
    ("propenamide", "prop-2-enamide"),
    ("propenenitrile", "prop-2-enenitrile"),
    ("propenoyl", "(prop-2-enoyl)"),
    ("propynoic", "prop-2-ynoic"),
    ("propynoate", "prop-2-ynoate"),
    // The pyridine acids.
    ("isonicotinic acid", "pyridine-4-carboxylic acid"),
    ("nicotinic acid", "pyridine-3-carboxylic acid"),
    ("picolinic acid", "pyridine-2-carboxylic acid"),
    ("isonicotinate", "pyridine-4-carboxylate"),
    ("nicotinate", "pyridine-3-carboxylate"),
    ("isonicotinamido", "pyridine-4-carboxamido"),
    ("nicotinamido", "pyridine-3-carboxamido"),
    ("picolinamido", "pyridine-2-carboxamido"),
    ("isonicotinamide", "pyridine-4-carboxamide"),
    ("nicotinamide", "pyridine-3-carboxamide"),
    ("isonicotinonitrile", "pyridine-4-carbonitrile"),
    ("nicotinonitrile", "pyridine-3-carbonitrile"),
    ("picolinonitrile", "pyridine-2-carbonitrile"),
    ("isonicotinaldehyde", "pyridine-4-carbaldehyde"),
    ("nicotinaldehyde", "pyridine-3-carbaldehyde"),
    ("picolinaldehyde", "pyridine-2-carbaldehyde"),
    ("isonicotinohydrazide", "pyridine-4-carbohydrazide"),
    ("nicotinohydrazide", "pyridine-3-carbohydrazide"),
    ("picolinohydrazide", "pyridine-2-carbohydrazide"),
    ("lutidine", "dimethylpyridine"),
    ("collidine", "trimethylpyridine"),
    ("pivalic acid", "2,2-dimethylpropanoic acid"),
    ("pivalamido", "(2,2-dimethylpropanoylamino)"),
    ("pivalamide", "2,2-dimethylpropanamide"),
    ("pivalaldehyde", "2,2-dimethylpropanal"),
    ("pivaldehyde", "2,2-dimethylpropanal"),
    ("pivalonitrile", "2,2-dimethylpropanenitrile"),
    ("isobutyramido", "(2-methylpropanoylamino)"),
    ("butyramido", "(butanoylamino)"),
    ("propionamido", "(propanoylamino)"),
    // Rings.
    ("isoxazolidin", "1,2-oxazolidin"),
    ("isothiazolidin", "1,2-thiazolidin"),
    ("1,2-benzisoxazol", "1,2-benzoxazol"),
    ("2,1-benzisoxazol", "2,1-benzoxazol"),
    ("1,2-benzisothiazol", "1,2-benzothiazol"),
    ("2,1-benzisothiazol", "2,1-benzothiazol"),
    ("benzisoxazol", "1,2-benzoxazol"),
    ("benzisothiazol", "1,2-benzothiazol"),
    ("benzoxazol", "1,3-benzoxazol"),
    ("benzooxazol", "1,3-benzoxazol"),
    ("benzoimidazol", "benzimidazol"),
    ("benzothiazol", "1,3-benzothiazol"),
    ("1,3-1,3-benzo", "1,3-benzo"),
    ("1,2-1,3-benzo", "1,2-benzo"),
    ("2,1-1,3-benzo", "2,1-benzo"),
    ("γ-butyrolactone", "oxolan-2-one"),
    ("butyrolactone", "oxolan-2-one"),
    ("δ-valerolactone", "oxan-2-one"),
    ("ε-caprolactone", "oxepan-2-one"),
    ("β-propiolactone", "oxetan-2-one"),
    ("maleimido", "(2,5-dioxo-2,5-dihydro-1h-pyrrol-1-yl)"),
    ("succinimido", "(2,5-dioxopyrrolidin-1-yl)"),
    ("phthalimide", "1h-isoindole-1,3(2h)-dione"),
    ("maleimide", "1h-pyrrole-2,5-dione"),
    ("succinimide", "pyrrolidine-2,5-dione"),
    ("glutarimide", "piperidine-2,6-dione"),
    ("hydantoin", "imidazolidine-2,4-dione"),
    ("isatin", "1h-indole-2,3-dione"),
    ("oxindole", "1,3-dihydro-2h-indol-2-one"),
    ("phthalide", "2-benzofuran-1(3h)-one"),
    ("thioxanthone", "9h-thioxanthen-9-one"),
    ("selenoxanthone", "9h-selenoxanthen-9-one"),
    ("xanthone", "9h-xanthen-9-one"),
    ("fluorenone", "9h-fluoren-9-one"),
    ("9,10-anthraquinone", "anthracene-9,10-dione"),
    ("anthraquinone", "anthracene-9,10-dione"),
    ("1,4-benzoquinone", "cyclohexa-2,5-diene-1,4-dione"),
    ("p-benzoquinone", "cyclohexa-2,5-diene-1,4-dione"),
    ("1,2-benzoquinone", "cyclohexa-3,5-diene-1,2-dione"),
    ("o-benzoquinone", "cyclohexa-3,5-diene-1,2-dione"),
    ("benzoquinone", "cyclohexa-2,5-diene-1,4-dione"),
    ("1,4-naphthoquinone", "naphthalene-1,4-dione"),
    ("1,2-naphthoquinone", "naphthalene-1,2-dione"),
    ("naphthoquinone", "naphthalene-1,4-dione"),
    ("isoflavone", "3-phenyl-4h-chromen-4-one"),
    ("flavone", "2-phenyl-4h-chromen-4-one"),
    ("chromone", "4h-chromen-4-one"),
    ("coumarin-3-carbox", "2-oxo-2h-chromene-3-carbox"),
    ("coumarin-3-yl", "2-oxo-2h-chromen-3-yl"),
    ("coumarin-4-yl", "2-oxo-2h-chromen-4-yl"),
    ("coumarin-7-yl", "2-oxo-2h-chromen-7-yl"),
    ("coumarin", "2h-chromen-2-one"),
    ("tetraline", "1,2,3,4-tetrahydronaphthalene"),
    ("tetralin", "1,2,3,4-tetrahydronaphthalene"),
    ("decalin", "decahydronaphthalene"),
    ("indane", "2,3-dihydro-1h-indene"),
    ("indan-", "2,3-dihydro-1h-inden-"),
    // Cations of nitrogen rings and of the halogens and chalcogens.
    ("isoquinolinium", "isoquinolin-2-ium"),
    ("quinolinium", "quinolin-1-ium"),
    ("pyridinium", "pyridin-1-ium"),
    ("benzimidazolium", "1h-benzimidazol-3-ium"),
    ("imidazolium", "1h-imidazol-3-ium"),
    ("benzothiazolium", "1,3-benzothiazol-3-ium"),
    ("1,3-1,3-benzothiazol-3-ium", "1,3-benzothiazol-3-ium"),
    ("thiazolium", "1,3-thiazol-3-ium"),
    ("pyrrolidinium", "pyrrolidin-1-ium"),
    ("piperidinium", "piperidin-1-ium"),
    ("phospholanium", "phospholan-1-ium"),
    ("phosphinanium", "phosphinan-1-ium"),
    ("morpholinium", "morpholin-4-ium"),
    ("piperazinium", "piperazin-1-ium"),
    ("pyrimidinium", "pyrimidin-1-ium"),
    ("pyrazinium", "pyrazin-1-ium"),
    ("acridinium", "acridin-10-ium"),
    ("iodonium", "iodanium"),
    ("bromonium", "bromanium"),
    ("chloronium", "chloranium"),
    ("selenonium", "selanium"),
    ("telluronium", "tellanium"),
    ("arsonium", "arsanium"),
    ("stibonium", "stibanium"),
];

/// The words of `WORDS` put in. A replacement that begins with a locant takes a hyphen after
/// a prefix ("5-methylbenzoxazole" → "5-methyl-1,3-benzoxazole"); a word that begins with its
/// own locant gives its hyphen up ("2-methyl-1,4-naphthoquinone" → "2-methylnaphthalene-1,4-
/// dione") and is left alone where the locant is part of a longer one.
fn words(s: &str) -> String {
    let mut s = s.to_string();
    for (from, to) in WORDS {
        if !s.contains(from) {
            continue;
        }
        let located = from.starts_with(|c: char| c.is_ascii_digit());
        let digit = to.starts_with(|c: char| c.is_ascii_digit());
        let mut out = String::new();
        let mut rest = s.as_str();
        while let Some(k) = rest.find(from) {
            out.push_str(&rest[..k]);
            // (Not the "cetyl" of "acetyl", nor "methylenediamine".)
            let part_of_word = match *from {
                "cetyl" => out.ends_with('a'),
                "ethylenediamine" => out.ends_with('m'),
                "lactate" => out.ends_with(|c: char| c.is_ascii_alphabetic()),
                // ("3-acetylsalicylate" has its acetyl group on the ring.)
                "acetylsalicylate" | "phenylpyruvate" => !out.is_empty() && !out.ends_with(' '),
                _ => false,
            };
            if part_of_word || located && out.ends_with(|c: char| c.is_ascii_digit() || c == ',' || c == '′') {
                out.push_str(from);
            } else {
                let after_prefix = |t: &str| t.ends_with(|c: char| c.is_ascii_alphabetic() || c == ')' || c == ']');
                if digit && after_prefix(&out) {
                    out.push('-');
                } else if located && !digit && out.ends_with('-') && after_prefix(&out[..out.len() - 1]) {
                    out.pop();
                }
                out.push_str(to);
            }
            rest = &rest[k + from.len()..];
        }
        out.push_str(rest);
        s = out;
    }
    s
}

/// "(tert-butyldimethylsilyloxy)" → "((tert-butyldimethylsilyl)oxy)", "(4-fluorophenylamino)"
/// → "((4-fluorophenyl)amino)", "(tert-butoxycarbonylamino)": a group that has groups of its
/// own before "oxy", "amino" or "sulfanyl", written without enclosing marks of its own.
fn unbracketed(s: &str) -> String {
    let mut s = s.to_string();
    let mut i = 0;
    while i < s.len() {
        let b = s.as_bytes();
        if !matches!(b[i], b'(' | b'[') {
            i += 1;
            continue;
        }
        let mut depth = 0i32;
        let mut j = i;
        while j < b.len() {
            match b[j] {
                b'(' | b'[' | b'{' => depth += 1,
                b')' | b']' | b'}' => {
                    depth -= 1;
                    if depth == 0 {
                        break;
                    }
                }
                _ => {}
            }
            j += 1;
        }
        if j >= b.len() {
            break;
        }
        let content = &s[i + 1..j];
        let wrapped = ["amino", "oxy", "sulfanyl", "thio", "carbamoyl", "sulfamoyl", "sulfonyl", "sulfinyl", "sulfonamido", "selanyl"].iter().find_map(|tail| {
            let head = content.strip_suffix(tail)?;
            if !head.ends_with("yl") {
                return None;
            }
            // A locant outside any enclosing marks, or the group of a silane or an acid.
            let mut d = 0i32;
            let located = head.chars().any(|c| {
                match c {
                    '(' | '[' | '{' => d += 1,
                    ')' | ']' | '}' => d -= 1,
                    _ => {}
                }
                d == 0 && c.is_ascii_digit()
            });
            let compound = ["silyl", "sulfonyl", "carbonyl", "sulfinyl", "phosphoryl"].iter().any(|e| head.ends_with(e) && head.len() > e.len());
            // (The newer tails only after a group with a locant: "2-acetylphenylcarbamoyl".)
            let first = ["amino", "oxy", "sulfanyl", "thio"].contains(tail);
            (located || compound && first).then(|| format!("({head}){tail}"))
        });
        // "(bicyclo[1.1.1]pentan-1-yldifluoromethyl)": the group on a CF₂ group.
        let wrapped = wrapped.or_else(|| {
            let head = content.strip_suffix("difluoromethyl")?;
            (head.ends_with("yl") && head.len() > 2).then(|| format!("difluoro({head})methyl"))
        });
        if let Some(w) = wrapped {
            s = format!("{}{}{}", &s[..i + 1], w, &s[j..]);
        }
        i += 1;
    }
    s
}

/// "3-phenylureido" → "((phenylcarbamoyl)amino)", "ureido" → "(carbamoylamino)", and the
/// same for "thioureido".
fn ureido(s: &str) -> String {
    let mut s = s.to_string();
    for (word, acyl) in [("thioureido", "carbamothioyl"), ("ureido", "carbamoyl")] {
        let mut from = 0;
        while let Some(k) = s[from..].find(word).map(|k| k + from) {
            let end = k + word.len();
            let p = prefix_start(&s, k);
            // "3-phenyl", "3,3-dimethyl": on the nitrogen atom away from the point of attachment.
            let far = (p < k).then(|| ["3,3-", "3-"].iter().find(|l| s[..p].ends_with(*l) && boundary(s[..p - l.len()].chars().next_back())).map(|l| p - l.len())).flatten();
            let (g, inner) = match far {
                Some(g) => (g, format!("({}{acyl})amino", &s[p..k])),
                None if p == k || s[..k].ends_with(['-', '(', '[']) => (k, format!("{acyl}amino")),
                None => {
                    from = end;
                    continue;
                }
            };
            let (t, next) = put_group(&s, g, end, &inner);
            s = t;
            from = next;
        }
    }
    s
}

/// "phenyl 4-cyano-n-tritylbenzenesulfonimidate" → "phenyl n-(trityl)-4-cyanobenzene…": the
/// group on the nitrogen atom of a sulfonimidic acid cited first, as the reader wants it.
fn imidic_group(s: &str) -> String {
    if !s.contains("sulfonimid") {
        return s.to_string();
    }
    let at = s.find("sulfonimid").unwrap_or(0);
    let word = s[..at].rfind(' ').map_or(0, |k| k + 1);
    let mut depth = 0i32;
    let mut hit = None;
    for (i, c) in s[word..at].char_indices() {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            '-' if depth == 0 && s[word + i..].starts_with("-n-") => hit = Some(word + i),
            _ => {}
        }
    }
    let Some(k) = hit else { return s.to_string() };
    let rest = &s[k + 3..];
    let (group, len) = if rest.starts_with('(') {
        let mut d = 0i32;
        let Some(end) = rest.char_indices().find_map(|(i, c)| {
            match c {
                '(' => d += 1,
                ')' => d -= 1,
                _ => {}
            }
            (d == 0).then_some(i)
        }) else {
            return s.to_string();
        };
        (&rest[1..end], end + 1)
    } else {
        match ["trityl", "pivaloyl", "tosyl", "benzoyl", "acetyl", "benzyl", "phenyl", "methyl", "ethyl"].iter().find(|g| rest.starts_with(**g)) {
            Some(g) => (&rest[..g.len()], g.len()),
            None => return s.to_string(),
        }
    };
    format!("{}n-({})-{}{}", &s[..word], group, &s[word..k], rest[len..].trim_start_matches('-'))
}

/// "n-boc-indoline" → "n-(tert-butoxycarbonyl)indoline", "1,3-di-boc-guanidine": the
/// abbreviations of protecting groups on nitrogen, written as prefixes.
fn protecting(s: &str) -> String {
    let mut s = s.to_string();
    for (w, full) in [("boc", "(tert-butoxycarbonyl)"), ("cbz", "[(benzyloxy)carbonyl]"), ("fmoc", "{[(9h-fluoren-9-yl)methoxy]carbonyl}"), ("alloc", "[(allyloxy)carbonyl]")] {
        let mut from = 0;
        while let Some(k) = s[from..].find(w).map(|k| k + from) {
            from = k + w.len();
            let rest = &s[k + w.len()..];
            let head = &s[..k];
            // A word of its own: "boc-", "di-boc-", "diboc-", "bis-boc-", "n-boc)".
            if !(rest.starts_with('-') || rest.starts_with(')')) || !(head.is_empty() || head.ends_with(['-', '(', '[', ' ']) || head.ends_with("-di")) {
                continue;
            }
            let (head, two) = match head.strip_suffix("-di-").or_else(|| head.strip_suffix("-bis-")).or_else(|| head.strip_suffix("-di")) {
                Some(h) => (format!("{h}-"), "bis"),
                None => (head.to_string(), ""),
            };
            // (The hyphen after it stays before a locant only.)
            let tail = rest.strip_prefix('-').filter(|t| t.starts_with(|c: char| c.is_ascii_alphabetic()) && !matches!(t.as_bytes().get(1), Some(b'-' | b','))).unwrap_or(rest);
            let new = format!("{head}{two}{full}");
            from = new.len();
            s = format!("{new}{tail}");
        }
    }
    s
}

/// Rings whose nitrogen atom is cited as "N" in older names: the stem, the locant of the
/// atom, and whether the name must be that of a ketone or a cation of the ring.
const RING_N: &[(&str, &str, bool)] = &[
    ("tetrahydroisoquinolin", "2", false),
    ("tetrahydroquinolin", "1", false),
    ("isoindolin", "2", false),
    ("isoindol", "2", false),
    ("indolin", "1", false),
    ("indol", "1", false),
    ("carbazol", "9", false),
    ("phenothiazin", "10", false),
    ("phenoxazin", "10", false),
    ("pyrrolidin", "1", false),
    ("pyrrol", "1", false),
    ("piperidin", "1", false),
    ("morpholin", "4", false),
    ("piperazin", "1", false),
    ("azetidin", "1", false),
    ("aziridin", "1", false),
    ("azepan", "1", false),
    ("imidazolidin", "1", false),
    ("oxazolidin", "3", false),
    ("thiazolidin", "3", false),
    ("benzimidazol", "1", false),
    ("imidazol", "1", false),
    ("pyrazol", "1", false),
    ("indazol", "1", false),
    ("benzotriazol", "1", false),
    ("isoquinolin", "2", true),
    ("quinolin", "1", true),
    ("pyridin", "1", true),
    ("pyrimidin", "1", true),
    ("acridin", "10", true),
];

/// "n-methylmorpholine" → "4-methylmorpholine", "n-phenylmaleimide" (as "n-phenyl-1h-pyrrole-
/// 2,5-dione") → "1-phenyl-…", "n-methylpyridin-1-ium" → "1-methylpyridin-1-ium": the letter
/// of a ring's nitrogen atom as its locant, where the ring is the parent of its part of the
/// name and nothing after it has a nitrogen atom of its own.
fn ring_n(s: &str) -> String {
    let mut s = s.to_string();
    for (stem, loc, special) in RING_N {
        let mut from = 0;
        while let Some(k) = s[from..].find(stem).map(|k| k + from) {
            let end = k + stem.len();
            from = end;
            let t = top_start(&s[..k]);
            let run = &s[t..k];
            // The base of a fusion name has other numbers than the ring alone; that of two
            // five-membered rings joined at the bond "c" has its nitrogen atom at 5.
            let fused = run.ends_with(']');
            let five = fused && *stem == "pyrrol" && ["[1,3]dithiolo[4,5-c]", "[1,3]dioxolo[4,5-c]", "thieno[3,4-c]", "furo[3,4-c]"].iter().any(|w| run.ends_with(w));
            // "n-…-1h-benzo[d]imidazole": the ring's own nitrogen numbers.
            let own = fused && matches!((*stem, ["benzo[d]", "benzo[c]", "benzo[b]"].iter().position(|w| run.ends_with(w))), ("imidazol", Some(0)) | ("pyrazol", Some(1)) | ("pyrrol", Some(2)));
            if fused && !five && !own {
                continue;
            }
            let loc = if five { "5" } else { *loc };
            // The ring's own part of the name ends at a space or at the mark that encloses it.
            let mut depth = 0i32;
            let tail_len = s[end..]
                .char_indices()
                .find(|&(_, c)| {
                    match c {
                        '(' | '[' | '{' => depth += 1,
                        ')' | ']' | '}' => depth -= 1,
                        _ => {}
                    }
                    depth < 0 || (depth == 0 && c == ' ')
                })
                .map_or(s.len() - end, |(i, _)| i);
            let tail = &s[end..end + tail_len];
            let mut rest = tail;
            'strip: while !rest.is_empty() {
                for w in ["carboxylate", "carbaldehyde", "carbonitrile", "trione", "dione", "thione", "one", "ium", "yl", "ol", "e"] {
                    if let Some(r) = rest.strip_prefix(w) {
                        rest = r;
                        continue 'strip;
                    }
                }
                match rest.chars().next() {
                    Some(c) if c.is_ascii_digit() || matches!(c, ',' | '-' | '(' | ')' | 'h') => rest = &rest[1..],
                    _ => break,
                }
            }
            if !rest.is_empty() || (*special && !tail.contains("one") && !tail.contains("ium")) {
                continue;
            }
            // "n-" and "n,n-" outside enclosing marks in the prefixes before the ring.
            let mut out = String::new();
            let mut d = 0i32;
            let mut changed = false;
            let rb = run.as_bytes();
            let mut i = 0;
            while i < rb.len() {
                let c = rb[i];
                match c {
                    b'(' | b'[' | b'{' => d += 1,
                    b')' | b']' | b'}' => d -= 1,
                    _ => {}
                }
                let starts = d == 0 && (i == 0 || rb[i - 1] == b'-');
                if starts && run[i..].starts_with("n,n-") {
                    out.push_str(&format!("{loc},{loc}-"));
                    i += 4;
                    changed = true;
                } else if starts && run[i..].starts_with("n-") {
                    out.push_str(&format!("{loc}-"));
                    i += 2;
                    changed = true;
                } else {
                    out.push(c as char);
                    i += 1;
                }
            }
            if changed && run.is_ascii() {
                from = t + out.len() + stem.len();
                s = format!("{}{}{}", &s[..t], out, &s[k..]);
            }
        }
    }
    s
}

/// "benzoic acid methyl ester" → "methyl benzoate", "…phosphonic acid diethyl ester" →
/// "diethyl …phosphonate": the ester named after its acid.
fn acid_ester(s: &str) -> String {
    let Some(k) = s.find(" ester") else { return s.to_string() };
    let after = &s[k + 6..];
    if !(after.is_empty() || after.starts_with(' ')) {
        return s.to_string();
    }
    let head = &s[..k];
    let Some(a) = head.rfind(" acid ") else { return s.to_string() };
    let (acid, groups) = (&head[..a], &head[a + 6..]);
    if groups.contains(' ') || groups.starts_with("mono") || groups.is_empty() {
        return s.to_string();
    }
    let ate = if let Some(st) = acid.strip_suffix("phosphoric") {
        format!("{st}phosphate")
    } else if let Some(st) = acid.strip_suffix("sulfuric") {
        format!("{st}sulfate")
    } else if let Some(st) = acid.strip_suffix("ic") {
        format!("{st}ate")
    } else if let Some(st) = acid.strip_suffix("ous") {
        format!("{st}ite")
    } else {
        return s.to_string();
    };
    format!("{groups} {ate}{after}")
}

/// "benzoic acid chloride" → "benzoyl chloride", "acetic acid dimethylamide" →
/// "N,N-dimethylacetamide", "butanoic acid nitrile" → "butanenitrile": what is made of an acid,
/// named after the acid.
fn acid_class(s: &str) -> String {
    let same = || s.to_string();
    let Some((acid, class)) = s.split_once(" acid ").filter(|(a, c)| !a.contains(" acid") && !c.contains(' ')) else { return same() };
    const CLASSES: [&str; 11] = ["chloride", "bromide", "fluoride", "iodide", "azide", "anhydride", "nitrile", "imide", "hydrazide", "anilide", "amide"];
    let many = if class.strip_prefix("di").is_some_and(|c| CLASSES.contains(&c)) { "di" } else { "" };
    let class = &class[many.len()..];
    // The dibasic acids by their systematic names, which show both ends.
    const DIBASIC: [(&str, &str); 14] = [
        ("oxalic", "ethanedioic"), ("malonic", "propanedioic"), ("succinic", "butanedioic"), ("glutaric", "pentanedioic"), ("adipic", "hexanedioic"), ("pimelic", "heptanedioic"), ("suberic", "octanedioic"),
        ("azelaic", "nonanedioic"), ("sebacic", "decanedioic"), ("maleic", "(2z)-but-2-enedioic"), ("fumaric", "(2e)-but-2-enedioic"), ("phthalic", "benzene-1,2-dicarboxylic"), ("isophthalic", "benzene-1,3-dicarboxylic"),
        ("terephthalic", "benzene-1,4-dicarboxylic"),
    ];
    let dibasic = DIBASIC.iter().find(|x| x.0 == acid || x.1 == acid);
    if class == "anhydride" {
        return format!("{acid} anhydride");
    }
    if class == "imide" {
        return dibasic.and_then(|x| x.0.strip_suffix("ic")).map_or_else(same, |st| format!("{st}imide"));
    }
    let acid = dibasic.map_or(acid, |x| x.1);
    // (Of two like ends one alone is halogenated or a nitrile only where the name says so.)
    let many = if dibasic.is_some() && !class.ends_with("amide") { "di" } else { many };
    match class {
        "chloride" | "bromide" | "fluoride" | "iodide" | "azide" => {
            // Acids whose acyl group is not "…yl" after their own stem.
            const OYL: [&str; 29] = [
                "nicotin", "cinnam", "salicyl", "acryl", "anthranil", "stear", "palmit", "ole", "laur", "myrist", "croton", "sorb", "lact", "pival", "capr", "capro", "capryl", "gall", "hippur", "picolin", "mandel", "tolu",
                "anis", "levulin", "linole", "glycol", "itacon", "veratr", "naphth",
            ];
            let acyl = if let Some(st) = acid.strip_suffix("carboxylic") {
                format!("{st}carbonyl")
            } else if let Some(st) = acid.strip_suffix("oic") {
                format!("{st}oyl")
            } else if let Some(st) = acid.strip_suffix("ic") {
                format!("{st}{}", if OYL.iter().any(|o| st.ends_with(o)) { "oyl" } else { "yl" })
            } else {
                return same();
            };
            format!("{acyl} {many}{class}")
        }
        "nitrile" => {
            if let Some(st) = acid.strip_suffix("carboxylic") {
                format!("{st}carbonitrile")
            } else if let Some((st, e)) = ["anoic", "enoic", "ynoic", "anedioic", "enedioic"].iter().find_map(|e| Some((acid.strip_suffix(e)?, e))) {
                format!("{st}{}e{}nitrile", &e[..2], if e.contains("dioic") { "di" } else { "" })
            } else if let Some(st) = acid.strip_suffix("oic").or_else(|| acid.strip_suffix("ic")) {
                format!("{st}onitrile")
            } else {
                same()
            }
        }
        _ => {
            let (group, end) = match class {
                "anilide" => ("phenyl", "amide"),
                "hydrazide" => ("", "hydrazide"),
                c => (c.strip_suffix("amide").unwrap_or("-"), "amide"),
            };
            if group == "-" || !(group.is_empty() || group.ends_with("yl") || group.ends_with("yl)")) {
                return same();
            }
            let name = if let Some(st) = acid.strip_suffix("carboxylic") {
                format!("{st}{}{end}", if end == "amide" { "carbox" } else { "carbo" })
            } else if let Some((st, e)) = ["anedioic", "enedioic"].iter().find_map(|e| Some((acid.strip_suffix(e)?, e))) {
                format!("{st}{}edi{end}", &e[..2])
            } else if let Some(st) = acid.strip_suffix("oic").or_else(|| acid.strip_suffix("ic")) {
                format!("{st}{}{end}", if end == "amide" { "" } else { "o" })
            } else {
                return same();
            };
            // One group on the nitrogen atom, or two; the same on each of two nitrogen atoms.
            let place = match (group, many) {
                ("", _) => return name,
                (g, "") if g.starts_with("di") && !g.starts_with("diphenylmethyl") => "n,n-".to_string(),
                (_, "") => "n-".to_string(),
                _ => "n,n\u{2032}-di".to_string(),
            };
            let gap = if name.starts_with(|c: char| c.is_ascii_digit() || c == '(') { "-" } else { "" };
            format!("{place}{group}{gap}{name}")
        }
    }
}

/// `s` with `new` in place of `s[from..to]`, and where the text goes on. A hyphen before it
/// goes where `new` begins with a letter and a prefix stands before the hyphen ("4-fluoro-"
/// + "benzene-1,2-diamine"); one is put in where `new` begins with a locant after a letter.
fn spliced(s: &str, from: usize, to: usize, new: &str) -> (String, usize) {
    let mut head = s[..from].to_string();
    if new.starts_with(|c: char| c.is_ascii_alphabetic()) && head.ends_with('-') {
        let h = &head[..head.len() - 1];
        // (Not after the letter of an atom: "n-".)
        let word = h.len() - h.trim_end_matches(|c: char| c.is_ascii_alphabetic()).len();
        if word > 1 {
            head.pop();
        }
    } else if new.starts_with(|c: char| c.is_ascii_digit()) && head.ends_with(|c: char| c.is_ascii_alphabetic() || c == ')' || c == ']') {
        head.push('-');
    }
    let next = head.len() + new.len();
    (format!("{head}{new}{}", &s[to..]), next)
}

/// The locant lists that begin the prefixes of `run` outside enclosing marks, each locant
/// given by `map`; none where a locant has no other form.
fn top_locants(run: &str, mut map: impl FnMut(&str) -> Option<String>) -> Option<String> {
    if !run.is_ascii() {
        return None;
    }
    let b = run.as_bytes();
    let mut out = String::new();
    let mut depth = 0i32;
    let mut i = 0;
    while i < b.len() {
        match b[i] {
            b'(' | b'[' | b'{' => depth += 1,
            b')' | b']' | b'}' => depth -= 1,
            _ => {}
        }
        if depth == 0 && b[i].is_ascii_digit() && (i == 0 || b[i - 1] == b'-') {
            let mut j = i;
            while j < b.len() && (b[j].is_ascii_digit() || b[j] == b',') {
                j += 1;
            }
            if j < b.len() && b[j] == b'-' {
                let list: Option<Vec<String>> = run[i..j].split(',').map(&mut map).collect();
                out.push_str(&list?.join(","));
                i = j;
                continue;
            }
        }
        out.push(b[i] as char);
        i += 1;
    }
    Some(out)
}

/// Names with "o-", "m-" or "p-" for the place on the ring: the word, and its form with `{}`
/// for the locant.
const OMP: &[(&str, &str)] = &[
    ("toluidine", "{}-methylaniline"),
    ("cymene", "1-methyl-{}-(propan-2-yl)benzene"),
    ("anisidine", "{}-methoxyaniline"),
    ("phenylenediamine", "benzene-1,{}-diamine"),
    ("thiocresol", "{}-methylbenzenethiol"),
    ("cresol", "{}-methylphenol"),
    ("toluic acid", "{}-methylbenzoic acid"),
    ("toluate", "{}-methylbenzoate"),
    ("tolualdehyde", "{}-methylbenzaldehyde"),
    ("tolunitrile", "{}-methylbenzonitrile"),
    ("toluenethiol", "{}-methylbenzenethiol"),
    ("toluenesulfon", "{}-methylbenzenesulfon"),
    ("toluenesulfin", "{}-methylbenzenesulfin"),
    ("coumaric acid", "3-({}-hydroxyphenyl)prop-2-enoic acid"),
    ("coumarate", "3-({}-hydroxyphenyl)prop-2-enoate"),
    ("anisaldehyde", "{}-methoxybenzaldehyde"),
    ("anisic acid", "{}-methoxybenzoic acid"),
    ("anisoyl", "({}-methoxybenzoyl)"),
    ("anisyl alcohol", "({}-methoxyphenyl)methanol"),
    ("anisyl chloride", "1-(chloromethyl)-{}-methoxybenzene"),
    ("anisyl bromide", "1-(bromomethyl)-{}-methoxybenzene"),
    ("anisyl acetate", "({}-methoxyphenyl)methyl acetate"),
    ("anisylamine", "({}-methoxyphenyl)methanamine"),
    ("anisyl", "({}-methoxyphenyl)"),
    ("toluoyl", "({}-methylbenzoyl)"),
    ("tolyl", "({}-methylphenyl)"),
];

/// "p-toluidine" → "4-methylaniline", "di-p-tolyl" → "bis(4-methylphenyl)", "4-fluoro-o-
/// phenylenediamine" → "4-fluorobenzene-1,2-diamine".
fn omp(s: &str) -> String {
    let mut s = s.to_string();
    for (word, form) in OMP {
        let mut from = 0;
        while let Some(k) = s[from..].find(word).map(|k| k + from) {
            let end = k + word.len();
            from = end;
            let b = s.as_bytes();
            if k < 2 || b[k - 1] != b'-' || !matches!(b[k - 2], b'o' | b'm' | b'p') {
                continue;
            }
            let l = k - 2;
            if !(l == 0 || matches!(b[l - 1], b'-' | b'(' | b'[' | b' ' | b',')) {
                continue;
            }
            let mut new = form.replace("{}", match b[l] {
                b'o' => "2",
                b'm' => "3",
                _ => "4",
            });
            // "p-toluenesulfonyloxymethyl": the group, in enclosing marks, before more letters.
            let mut end = end;
            if *word == "toluenesulfon" && s[end..].strip_prefix("yl").is_some_and(|t| t.starts_with(|c: char| c.is_ascii_lowercase())) {
                new = format!("({new}yl)");
                end += 2;
            }
            let (t, next) = match new.strip_prefix('(').and_then(|n| n.strip_suffix(')')) {
                Some(inner) => put_group(&s, l, end, inner),
                None => spliced(&s, l, end, &new),
            };
            s = t;
            from = next;
        }
    }
    // "di-(4-methylphenyl)": the multiplying prefix of a group in enclosing marks.
    for (a, b) in [("tetra-(", "tetrakis("), ("tri-(", "tris("), ("di-(", "bis("), ("tetrakis-(", "tetrakis("), ("tris-(", "tris("), ("bis-(", "bis(")] {
        let mut from = 0;
        while let Some(k) = s[from..].find(a).map(|k| k + from) {
            from = k + a.len();
            if k == 0 || !s.as_bytes()[k - 1].is_ascii_alphabetic() {
                s = format!("{}{}{}", &s[..k], b, &s[k + a.len()..]);
                from = k + b.len();
            }
        }
    }
    s
}

/// "4-nitrophthalimide": the ring of phthalimide is numbered as that of phthalic acid, one
/// less than in the isoindole the reader is given.
fn phthalimide(s: &str) -> String {
    let Some(k) = s.find("phthalimide") else { return s.to_string() };
    let t = top_start(&s[..k]);
    let shifted = top_locants(&s[t..k], |l| matches!(l, "3" | "4" | "5" | "6").then(|| (l.parse::<u8>().unwrap_or(0) + 1).to_string()));
    match shifted {
        Some(run) => format!("{}{}{}", &s[..t], run, &s[k..]),
        None => s.to_string(),
    }
}

/// "5-nitroisophthalic acid" → "5-nitrobenzene-1,3-dicarboxylic acid", and the esters,
/// aldehydes, nitriles and amides named after the three acids.
fn phthalic(s: &str) -> String {
    let mut s = phthalimide(s);
    for (stem, locs) in [("isophthal", "1,3"), ("terephthal", "1,4"), ("phthal", "1,2")] {
        for (end, form) in [("ic acid", "dicarboxylic acid"), ("ate", "dicarboxylate"), ("aldehyde", "dicarbaldehyde"), ("onitrile", "dicarbonitrile"), ("amide", "dicarboxamide")] {
            let word = format!("{stem}{end}");
            let mut from = 0;
            while let Some(k) = s[from..].find(&word).map(|k| k + from) {
                let e = k + word.len();
                from = e;
                if ["na", "iso", "tere"].iter().any(|p| s[..k].ends_with(p)) || s[e..].starts_with(|c: char| c.is_ascii_alphabetic()) {
                    continue;
                }
                let (t, next) = spliced(&s, k, e, &format!("benzene-{locs}-{form}"));
                s = t;
                from = next;
            }
        }
    }
    s
}

/// Rings named with the locant of their suffix in front, as in the index names:
/// "2-pyridinecarboxylic acid".
const SUFFIX_RINGS: &[&str] = &[
    "isoquinoline", "quinoline", "pyridine", "benzothiophene", "thiophene", "benzofuran", "furan", "naphthalene", "anthracene", "phenanthrene", "piperidine", "pyrrolidine", "piperazine", "morpholine",
    "pyrimidine", "pyrazine", "pyridazine", "indole", "pyrrole", "imidazole", "pyrazole", "thiazole", "oxazole", "pyrene", "fluorene", "cyclopropane", "cyclobutane", "cyclopentane", "cyclohexane",
    "cycloheptane", "cyclohexene", "cyclopentene",
    // (Not a ring, but named in the same way: "3-formazancarboxylic acid".)
    "formazan",
];

/// "2-pyridinecarboxylic acid" → "pyridine-2-carboxylic acid", "3-thiophenecarboxaldehyde",
/// "4-pyridinemethanol" → "(pyridin-4-yl)methanol", "9-anthraceneboronic acid", "3-pyridinol"
/// → "pyridin-3-ol".
fn ring_suffixes(s: &str) -> String {
    const PLAIN: &[(&str, &str)] = &[
        ("carboxylic acid", "carboxylic acid"),
        ("carboxylate", "carboxylate"),
        ("carboxaldehyde", "carbaldehyde"),
        ("carbaldehyde", "carbaldehyde"),
        ("carbonitrile", "carbonitrile"),
        ("carboxamide", "carboxamide"),
        ("carbothioamide", "carbothioamide"),
        ("carbohydrazide", "carbohydrazide"),
        ("carbonyl", "carbonyl"),
        ("sulfonic acid", "sulfonic acid"),
        ("sulfonate", "sulfonate"),
        ("sulfonamide", "sulfonamide"),
        ("sulfonyl", "sulfonyl"),
        ("thiol", "thiol"),
    ];
    const JOINED: &[(&str, &str)] = &[
        ("boronic acid", "({})boronic acid"),
        ("methanol", "({})methanol"),
        ("methanamine", "({})methanamine"),
        ("ethanol", "2-({})ethanol"),
        ("ethanamine", "2-({})ethanamine"),
        ("acetic acid", "({})acetic acid"),
        ("acetonitrile", "({})acetonitrile"),
    ];
    let mut s = s.to_string();
    for ring in SUFFIX_RINGS {
        let mut from = 0;
        while let Some(k) = s[from..].find(ring).map(|k| k + from) {
            let end = k + ring.len();
            from = end;
            let Some((l, loc)) = locant_before(&s, k) else { continue };
            let after = &s[end..];
            let stem = ring.strip_suffix('e').unwrap_or(ring);
            let (new, used) = if let Some((w, form)) = PLAIN.iter().find(|(w, _)| after.starts_with(w)) {
                (format!("{ring}-{loc}-{form}"), w.len())
            } else if let Some((w, form)) = JOINED.iter().find(|(w, _)| after.starts_with(w)) {
                (form.replace("{}", &format!("{stem}-{loc}-yl")), w.len())
            } else {
                continue;
            };
            let (t, next) = spliced(&s, l, end + used, &new);
            s = t;
            from = next;
        }
    }
    // "3-pyridinol", "2-naphthalenamine": the ring without its "e" and the suffix.
    for stem in ["isoquinolin", "quinolin", "pyridin", "piperidin", "pyrrolidin", "pyrimidin", "naphthalen", "anthracen"] {
        for suffix in ["ol", "amine", "thiol"] {
            let word = format!("{stem}{suffix}");
            let mut from = 0;
            while let Some(k) = s[from..].find(&word).map(|k| k + from) {
                let end = k + word.len();
                from = end;
                if s[end..].starts_with(|c: char| c.is_ascii_alphabetic()) {
                    continue;
                }
                let Some((l, loc)) = locant_before(&s, k) else { continue };
                let (t, next) = spliced(&s, l, end, &format!("{stem}-{loc}-{suffix}"));
                s = t;
                from = next;
            }
        }
    }
    crate::metallocene::older(&s)
}

/// Where "N(Mh)-" stands at or after `from`: its start, its end, and the two numbers.
fn indicated(s: &str, from: usize) -> Option<(usize, usize, String, String)> {
    let b = s.as_bytes();
    let mut at = from;
    while let Some(k) = s[at..].find("h)-").map(|k| k + at) {
        at = k + 3;
        let mut m = k;
        while m > 0 && b[m - 1].is_ascii_digit() {
            m -= 1;
        }
        if m == k || m == 0 || b[m - 1] != b'(' {
            continue;
        }
        let mut d = m - 1;
        while d > 0 && b[d - 1].is_ascii_digit() {
            d -= 1;
        }
        if d == m - 1 {
            continue;
        }
        return Some((d, k + 3, s[d..m - 1].to_string(), s[m..k].to_string()));
    }
    None
}

/// Indicated hydrogen where older names have it: "2(1h)-quinoxalinone" → "quinoxalin-2(1h)-
/// one", "imidazole-2(3h)-one", "pyridin-4(1h)-thione", and with a suffix that is not a
/// ketone as the hydro prefixes it stands for: "3,4-dihydroisoquinoline-2(1h)-carboxamide"
/// → "1,2,3,4-tetrahydroisoquinoline-2-carboxamide".
fn old_hydrogen(s: &str) -> String {
    const ADDED: &[&str] = &["carboxylate", "carboxamide", "carboxylic acid", "carbaldehyde", "carbonitrile", "carbothioamide", "carboximidamide", "carbohydrazide", "sulfonamide", "carbonyl", "sulfonyl"];
    const HYDRO: [&str; 6] = ["di", "tetra", "hexa", "octa", "deca", "dodeca"];
    let mut s = s.to_string();
    let mut from = 0;
    while let Some((start, end, d, m)) = indicated(&s, from) {
        from = end;
        let before = s[..start].chars().next_back();
        let after = s[end..].to_string();
        // "2(1h)-quinoxalinone": the ketone's place before the name of the ring.
        let word = after.len() - after.trim_start_matches(|c: char| c.is_ascii_lowercase()).len();
        if let Some(stem) = after[..word].strip_suffix("one").filter(|st| boundary(before) && st.len() > 3 && ["in", "an", "en", "ol"].iter().any(|e| st.ends_with(e))) {
            let (t, next) = spliced(&s, start, end + word, &format!("{stem}-{d}({m}h)-one"));
            s = t;
            from = next;
            continue;
        }
        if before != Some('-') || start < 2 {
            continue;
        }
        let ring_end = start - 1;
        let letter = s[..ring_end].chars().next_back();
        if after.starts_with("one") && letter == Some('e') && ring_end >= 2 && s.as_bytes()[ring_end - 2].is_ascii_lowercase() {
            // "imidazole-2(3h)-one".
            s = format!("{}{}", &s[..ring_end - 1], &s[ring_end..]);
            from = end - 1;
        } else if after.starts_with("thione") && letter.is_some_and(|c| c.is_ascii_lowercase() && c != 'e') {
            // "pyridin-4(1h)-thione".
            s = format!("{}e{}", &s[..ring_end], &s[ring_end..]);
            from = end + 1;
        } else if ADDED.iter().any(|w| after.starts_with(w)) {
            // The ring, and the hydro prefixes it has already.
            let ring = ring_end - (s[..ring_end].len() - s[..ring_end].trim_end_matches(|c: char| c.is_ascii_lowercase()).len());
            let mut name = &s[ring..ring_end];
            let mut locs: Vec<String> = vec![d.clone(), m.clone()];
            let mut cut = ring;
            let mut count = 0;
            if let Some((k, mult)) = HYDRO.iter().enumerate().find_map(|(k, mult)| name.find(&format!("{mult}hydro")).filter(|&p| p == 0).map(|_| (k, mult))) {
                // "3,4-dihydro" before the ring.
                let h = &s[..ring];
                let Some(list_end) = h.strip_suffix('-').map(|x| x.len()) else { continue };
                let list_start = list_end - (h[..list_end].len() - h[..list_end].trim_end_matches(|c: char| c.is_ascii_digit() || c == ',').len());
                if list_start == list_end {
                    continue;
                }
                locs.extend(h[list_start..list_end].split(',').map(|x| x.to_string()));
                name = &name[mult.len() + 5..];
                cut = list_start;
                count = k + 1;
            }
            if name.len() < 4 || count + 1 >= HYDRO.len() {
                continue;
            }
            locs.sort_by_key(|l| l.parse::<u32>().unwrap_or(0));
            if count == 0 {
                // No hydro prefix yet: the new one goes before the other prefixes ("4-oxo"),
                // and from there to the ring with the oxo prefixes in `hydro_order`.
                let t = top_start(&s[..ring_end]);
                let sep = if s[t..].starts_with(|c: char| c.is_ascii_digit()) { "-" } else { "" };
                let new = format!("{}-dihydro{sep}{}-{d}-", locs.join(","), &s[t..ring_end]);
                let (text, next) = spliced(&s, t, end, &new);
                s = text;
                from = next;
                continue;
            }
            let new = format!("{}-{}hydro{name}-{d}-", locs.join(","), HYDRO[count]);
            let (t, next) = spliced(&s, cut, end, &new);
            s = t;
            from = next;
        }
    }
    s
}

/// "3,4-dihydro-2,4-dioxopyrimidin-1(2h)-yl" → "2,4-dioxo-3,4-dihydropyrimidin-1(2h)-yl":
/// the hydro prefixes next to the ring, where a name has them before its oxo prefixes.
fn hydro_order(s: &str) -> String {
    let s = &pheno_words(s);
    let mut s = s.to_string();
    let mut from = 0;
    while let Some(k) = s[from..].find("hydro-").map(|k| k + from) {
        from = k + 6;
        let Some(mult) = ["tetra", "hexa", "octa", "di"].iter().find(|m| s[..k].ends_with(*m)) else { continue };
        let h0 = k - mult.len();
        let Some(list_end) = s[..h0].strip_suffix('-').map(|x| x.len()) else { continue };
        let list_start = list_end - (list_end - s[..list_end].trim_end_matches(|c: char| c.is_ascii_digit() || c == ',').len());
        if list_start == list_end || !boundary(s[..list_start].chars().next_back()) {
            continue;
        }
        // The oxo prefixes that follow, and the ring after them.
        let rest = &s[k + 6..];
        let locs = rest.len() - rest.trim_start_matches(|c: char| c.is_ascii_digit() || c == ',').len();
        if locs == 0 || !rest[locs..].starts_with('-') {
            continue;
        }
        let word = &rest[locs + 1..];
        let Some(oxo) = ["dioxo", "trioxo", "oxo", "dithioxo", "thioxo"].iter().find(|w| word.starts_with(*w)) else { continue };
        let ring = word[oxo.len()..].len() - word[oxo.len()..].trim_start_matches(|c: char| c.is_ascii_lowercase()).len();
        if ring < 5 {
            continue;
        }
        let hydro = s[list_start..k + 5].to_string();
        let moved = format!("{}-{}", &rest[..locs + 1 + oxo.len()], hydro);
        let tail = rest[locs + 1 + oxo.len()..].to_string();
        from = list_start + moved.len();
        s = format!("{}{}{}", &s[..list_start], moved, tail);
    }
    s
}

/// The former names of the rings with two unlike heteroatoms between two benzene rings
/// (P-25.2.2.3): "phenoxaphosphine", "phenoxarsine", "phenarsazine", "phenophosphazine",
/// "phenoxaborin", and "phenoxathiin" with its "e" left out at the end of a name.
fn pheno_words(s: &str) -> String {
    let mut out = s.to_string();
    if !out.contains("phen") {
        return out;
    }
    for (from, to) in [
        ("phenarsazin", "phenazarsinin"),
        ("phenophosphazin", "phenazaphosphinin"),
        ("phenoxantimonin", "phenoxastibinin"),
        ("phenoxaphosphin", "phenoxaphosphinin"),
        ("phenothiaphosphin", "phenothiaphosphinin"),
        ("phenoxarsin", "phenoxarsinin"),
        ("phenothiarsin", "phenothiarsinin"),
        ("phenoxaborin", "phenoxaborinin"),
        ("phenothiaborin", "phenothiaborinin"),
        ("phenazaborin", "phenazaborinin"),
    ] {
        let mut at = 0;
        while let Some(k) = out[at..].find(from).map(|k| k + at) {
            at = k + from.len();
            if !out[at..].starts_with("in") {
                out.replace_range(k..at, to);
                at = k + to.len();
            }
        }
    }
    // "phenoxathiin-2-carboxylic acid": the "e" stands before a consonant.
    for w in ["phenoxathiin", "phenothiazin", "phenoxazin", "phenoselenazin"] {
        let mut at = 0;
        while let Some(k) = out[at..].find(&format!("{w}-")).map(|k| k + at + w.len()) {
            at = k;
            let locs = out[k + 1..].chars().take_while(|c| c.is_ascii_digit() || *c == ',').count();
            if locs > 0 && ["-carb", "-sulf", "-di", "-thiol"].iter().any(|x| out[k + 1 + locs..].starts_with(x)) {
                out.insert(k, 'e');
            }
        }
    }
    for w in ["phenoxathiin", "phenoxaselenin", "phenoxatellurin", "phenoxasilin", "phenothiasilin", "phenazasilin", "phenothiazin", "phenoxazin", "phenoxarsinin", "phenoxaphosphinin", "phenoxaborinin", "phenazaborinin", "phenothiaborinin"] {
        if out.ends_with(w) {
            out.push('e');
        }
    }
    out
}

/// "1-phenylguanidine" → "n-phenylguanidine", "1,3-diphenylguanidine": the nitrogen atoms
/// of guanidine by number.
fn guanidine_locants(s: &str) -> String {
    let Some(head) = s.strip_suffix("guanidine") else { return s.to_string() };
    let t = top_start(head);
    let named = top_locants(&head[t..], |l| match l {
        "1" => Some("n".to_string()),
        "3" => Some("n′".to_string()),
        "2" => Some("n″".to_string()),
        _ => None,
    });
    match named {
        Some(run) => format!("{}{}guanidine", &head[..t], run),
        None => s.to_string(),
    }
}

/// "perfluorohexyl" → "(tridecafluorohexyl)", "perfluorophenyl" → "(pentafluorophenyl)",
/// "perfluorooctanoic acid" → "pentadecafluorooctanoic acid".
fn perfluoro(s: &str) -> String {
    if !s.contains("perfluoro") {
        return s.to_string();
    }
    const STEMS: [(&str, usize); 12] = [("dodec", 12), ("undec", 11), ("meth", 1), ("eth", 2), ("prop", 3), ("but", 4), ("pent", 5), ("hex", 6), ("hept", 7), ("oct", 8), ("non", 9), ("dec", 10)];
    const COUNTS: [&str; 27] = [
        "", "", "", "tri", "tetra", "penta", "hexa", "hepta", "octa", "nona", "deca", "undeca", "dodeca", "trideca", "tetradeca", "pentadeca", "hexadeca", "heptadeca", "octadeca", "nonadeca", "icosa",
        "henicosa", "docosa", "tricosa", "tetracosa", "pentacosa", "hexacosa",
    ];
    const FIXED: &[(&str, &str)] = &[
        ("phenyl", "(pentafluorophenyl)"),
        ("benzene", "hexafluorobenzene"),
        ("benzyl", "[difluoro(pentafluorophenyl)methyl]"),
        ("benzoyl", "(pentafluorobenzoyl)"),
        ("benzoate", "pentafluorobenzoate"),
        ("benzoic acid", "pentafluorobenzoic acid"),
        ("pyridin-4-yl", "(2,3,5,6-tetrafluoropyridin-4-yl)"),
        ("pyridin-2-yl", "(3,4,5,6-tetrafluoropyridin-2-yl)"),
        ("pyridin-3-yl", "(2,4,5,6-tetrafluoropyridin-3-yl)"),
        ("pyridine", "pentafluoropyridine"),
        ("tert-butoxy", "{[1,1,1,3,3,3-hexafluoro-2-(trifluoromethyl)propan-2-yl]oxy}"),
        ("tert-butyl", "[1,1,1,3,3,3-hexafluoro-2-(trifluoromethyl)propan-2-yl]"),
        ("isopropyl", "(1,1,1,2,3,3,3-heptafluoropropan-2-yl)"),
        ("naphthalene", "octafluoronaphthalene"),
    ];
    let text = s.replace("perfluoro-", "perfluoro");
    let mut out = String::new();
    let mut rest = text.as_str();
    while let Some(k) = rest.find("perfluoro") {
        out.push_str(&rest[..k]);
        let after = &rest[k + 9..];
        // What the prefix covers: the group named after it and a "methyl" written on to that
        // ("perfluoro-tert-butoxymethyl" has a CF₂ group). Before other letters, or before the
        // locant of the next prefix, the name does not say how far it reaches.
        let located = out.strip_suffix('-').is_some_and(|h| h.ends_with(|c: char| c.is_ascii_digit())) || out.ends_with(['(', '[']);
        let open = |tail: &str| {
            let run = tail.len() - tail.trim_start_matches(|c: char| c.is_ascii_lowercase()).len();
            let word = &tail[..run];
            let group = word != "methyl" && !["oxy", "thio", "sulf", "amino", "selan"].iter().any(|t| word.starts_with(t)) && ["yl", "oxy", "thio", "ylidene"].iter().any(|e| word.ends_with(e));
            group || (!located && tail.starts_with('-') && tail[1..].starts_with(|c: char| c.is_ascii_digit()))
        };
        if let Some((w, new)) = FIXED.iter().find(|(w, _)| after.starts_with(w)) {
            let tail = &after[w.len()..];
            if open(tail) {
                out.push_str("perfluoro");
                rest = after;
            } else if let Some(t) = tail.strip_prefix("methyl").filter(|_| new.starts_with(['(', '[', '{'])) {
                out.push_str(&format!("difluoro{new}methyl"));
                rest = t;
            } else {
                out.push_str(new);
                rest = tail;
            }
            continue;
        }
        let chain = STEMS.iter().find_map(|&(stem, n)| {
            let t = after.strip_prefix(stem)?;
            let (group, f) = if t.starts_with("yl") && !t.starts_with("ylidene") {
                ("yl", 2 * n + 1)
            } else if t.strip_prefix("an-").is_some_and(|x| x.trim_start_matches(|c: char| c.is_ascii_digit()).starts_with("-yl") && !x.contains("-ylidene")) {
                ("", 2 * n + 1)
            } else if t.starts_with("oxy") {
                ("oxy", 2 * n + 1)
            } else if t.starts_with("anesulfon") || t.starts_with("ane-1-sulfon") {
                ("", 2 * n + 1)
            } else if n > 1 && ["anoic acid", "anoate", "anoyl", "anamide"].iter().any(|e| t.starts_with(e)) {
                ("", 2 * n - 1)
            } else if t.starts_with("ane") && !t[3..].starts_with(|c: char| c.is_ascii_alphabetic()) {
                ("", 2 * n + 2)
            } else {
                return None;
            };
            Some((stem, group, *COUNTS.get(f)?))
        });
        match chain {
            Some((stem, group, _)) if !group.is_empty() && open(&after[stem.len() + group.len()..]) => {
                out.push_str("perfluoro");
                rest = after;
            }
            Some((stem, group, count)) if !group.is_empty() => {
                let tail = &after[stem.len() + group.len()..];
                match tail.strip_prefix("methyl") {
                    Some(t) => {
                        out.push_str(&format!("difluoro({count}fluoro{stem}{group})methyl"));
                        rest = t;
                    }
                    None => {
                        out.push_str(&format!("({count}fluoro{stem}{group})"));
                        rest = tail;
                    }
                }
            }
            Some((_, _, count)) => {
                out.push_str(&format!("{count}fluoro"));
                rest = after;
            }
            None => {
                out.push_str("perfluoro");
                rest = after;
            }
        }
    }
    out.push_str(rest);
    out
}

/// "4-trimethylsilylphenol" → "4-(trimethylsilyl)phenol", "2-diethoxyphosphorylacetamide",
/// "4-tert-butoxycarbonylaminophenol" → "4-((tert-butoxycarbonyl)amino)phenol", "3-
/// trifluoromethoxyphenyl" → "3-(trifluoromethoxy)phenyl": a group that has groups of its own,
/// written without enclosing marks before the name it stands on.
fn compound_prefixes(s: &str) -> String {
    let mut s = s.to_string();
    for (word, needs_tail) in [("silyl", false), ("phosphoryl", false), ("phosphino", false), ("phosphanyl", false), ("stannyl", false), ("germyl", false), ("carbonyl", true), ("sulfonyl", true)] {
        let mut from = 0;
        while let Some(k) = s[from..].find(word).map(|k| k + from) {
            let mut end = k + word.len();
            from = end;
            if !s.is_char_boundary(k) {
                continue;
            }
            // (Not "phosphinoyl", "phosphinothioate", "phosphinous", "phosphanylidene".)
            if NOT_PHOSPHINO.iter().any(|t| s[end..].starts_with(t)) {
                continue;
            }
            // The groups on it: the letters before, and "tert-" before those.
            let letters = s[..k].len() - s[..k].trim_end_matches(|c: char| c.is_ascii_lowercase()).len();
            let mut start = k - letters;
            if letters == 0 {
                continue;
            }
            for lead in ["tert-", "sec-"] {
                if s[..start].ends_with(lead) {
                    start -= lead.len();
                    // "di-tert-butylsilyl"
                    if s[..start].ends_with("di-") && !s[..start - 3].ends_with(|c: char| c.is_ascii_lowercase()) {
                        start -= 3;
                    }
                }
            }
            let tail = ["amino", "oxy", "sulfanyl"].iter().find(|t| s[end..].starts_with(*t)).copied().unwrap_or("");
            if needs_tail && tail.is_empty() {
                continue;
            }
            end += tail.len();
            let before = s[..start].chars().next_back();
            let after = s[end..].chars().next();
            // Its own word, or in enclosing marks already.
            let own_word = before.is_none_or(|c| c == ' ') && after.is_none_or(|c| c == ' ');
            let enclosed = matches!((before, after), (Some('('), Some(')')) | (Some('['), Some(']')) | (Some('{'), Some('}')));
            // (After a number, primed or not: "2'-dicyclohexylphosphino-2,6-dimethoxybiphenyl".)
            let numbered = s[..start].strip_suffix('-').is_some_and(|t| t.trim_end_matches(['\'', '′']).ends_with(|c: char| c.is_ascii_alphanumeric()));
            let begins = before.is_none_or(|c| matches!(c, ' ' | '(' | '[' | '{')) || numbered;
            if own_word || !begins || (enclosed && tail.is_empty()) {
                continue;
            }
            let group = &s[start..end - tail.len()];
            let new = match (tail.is_empty(), enclosed) {
                (true, _) => format!("({group})"),
                (false, true) => format!("({group}){tail}"),
                (false, false) => format!("(({group}){tail})"),
            };
            from = start + new.len();
            s = format!("{}{}{}", &s[..start], new, &s[end..]);
        }
    }
    for word in ["trifluoromethoxy", "difluoromethoxy", "trifluoroethoxy", "trifluoromethylsulfanyl", "trifluoromethylsulfonyl", "trifluoromethanesulfonyl"] {
        let mut from = 0;
        while let Some(k) = s[from..].find(word).map(|k| k + from) {
            let end = k + word.len();
            from = end;
            let located = k >= 2 && s.as_bytes()[k - 1] == b'-' && s.as_bytes()[k - 2].is_ascii_digit();
            if located && s[end..].starts_with(|c: char| c.is_ascii_lowercase()) && !["oxy", "amino"].iter().any(|t| s[end..].starts_with(t)) {
                s = format!("{}({}){}", &s[..k], word, &s[end..]);
                from = end + 2;
            }
        }
    }
    s
}

/// "diethyl 3,5-dimethoxybenzylphosphonate" → "diethyl (3,5-dimethoxybenzyl)phosphonate",
/// "tert-butyl quinolin-8-ylcarbamate", "2-hydroxy-5-methylphenylboronic acid", "4-
/// chlorophenyl(phenyl)methanone" → "(4-chlorophenyl)(phenyl)methanone": a group with
/// locants of its own, written without enclosing marks before what it stands on.
fn enclose_groups(s: &str) -> String {
    let mut s = s.to_string();
    for parent in ["phosphonate", "phosphonite", "phosphonic acid", "boronic acid", "carbamate", "carbamic acid", "arsonic acid", "hydrazine"] {
        let mut from = 0;
        while let Some(k) = s[from..].find(parent).map(|k| k + from) {
            from = k + parent.len();
            let t = top_start(&s[..k]);
            let part = &s[t..k];
            let b = part.as_bytes();
            // (Not with the letter of an atom in front, "n-phenylcarbamate", and one group only.)
            let lettered = b.len() > 1 && b[0].is_ascii_lowercase() && matches!(b[1], b'-' | b',');
            // "(4-aminophenyl)methylphosphonate": a group that begins with enclosing marks and
            // goes on after them.
            let opens = part.starts_with(['(', '[', '{']);
            let whole = opens && {
                let mut depth = 0i32;
                part.char_indices().find_map(|(i, c)| {
                    match c {
                        '(' | '[' | '{' => depth += 1,
                        ')' | ']' | '}' => depth -= 1,
                        _ => {}
                    }
                    (depth == 0).then_some(i)
                }) == Some(part.len() - 1)
            };
            if !part.ends_with("yl") || !part.is_ascii() || lettered || whole || !part.contains(|c: char| c.is_ascii_digit()) {
                continue;
            }
            // (The locants 1 and 2 before "hydrazine" are those of its nitrogen atoms.)
            if parent == "hydrazine" && !part.split('-').next().is_some_and(|l| l.split(',').any(|x| x.parse::<u32>().is_ok_and(|n| n > 2))) {
                continue;
            }
            if opens {
                s = format!("{}[{}]{}", &s[..t], part, &s[k..]);
                from = k + 2 + parent.len();
                continue;
            }
            if parent.starts_with("carbam") && part.contains('(') {
                continue;
            }
            s = format!("{}({}){}", &s[..t], part, &s[k..]);
            from = k + 2 + parent.len();
        }
    }
    // "4-chlorophenyl(phenyl)…": the first of several groups.
    let mut i = 0;
    while i < s.len() {
        let at_start = i == 0 || matches!(s.as_bytes()[i - 1], b' ' | b'(' | b'[' | b'{');
        if !at_start || !s.is_char_boundary(i) {
            i += 1;
            continue;
        }
        let piece = {
            let plain = |c: char| c.is_ascii_lowercase() || c.is_ascii_digit() || matches!(c, ',' | '-');
            // (With the square brackets of a fusion name: "benzo[d][1,3]dioxol-5-yl(diazo)…".)
            // (A bracket after "yl" begins the next group, unless it holds the numbers of a fused
            // ring: "5-trifluoromethyl[1,2,4]triazolo[1,5-a]pyrimidine".)
            let next_group = |k: usize| s[i..i + k].ends_with("yl") && s[i + k + 1..].split(']').next().is_some_and(|t| t.contains(|c: char| c.is_ascii_lowercase()));
            let mut open = false;
            s[i..]
                .char_indices()
                .find(|&(k, c)| match c {
                    '[' => !open && next_group(k) || std::mem::replace(&mut open, true) || k == 0 && !s[i + 1..].starts_with(|c: char| c.is_ascii_digit()),
                    ']' => !std::mem::replace(&mut open, false),
                    _ => !(plain(c) || open && matches!(c, ':' | '\'' | '′')),
                })
                .map_or(s.len() - i, |(k, _)| k)
        };
        let text = &s[i..i + piece];
        // (Not "5-phenyl(…)", where the locant is not the group's own.)
        let own = || {
            let bare = text.trim_start_matches(|c: char| c.is_ascii_digit() || c == ',').trim_start_matches('-');
            !["phenyl", "benzyl", "methyl", "ethyl", "propyl", "butyl", "isopropyl", "cyclopropyl", "cyclobutyl", "cyclopentyl", "cyclohexyl", "vinyl", "allyl", "tosyl", "mesyl", "acetyl", "benzoyl", "trityl", "mesityl"].contains(&bare)
        };
        let whole = text.matches('[').count() == text.matches(']').count();
        if piece >= 6 && whole && text.ends_with("yl") && text.contains(|c: char| c.is_ascii_digit()) && text.contains('-') && s[i + piece..].starts_with(['(', '[', '{']) && !text.starts_with("n-") && !text.starts_with("n,") && own() {
            s = format!("{}({}){}", &s[..i], text, &s[i + piece..]);
            i += piece + 2;
        } else if let Some(k) = text.rfind('[').filter(|_| !whole) {
            // "3-[pyridin-3-yl(methyl)amino]…": the group starts inside the bracket.
            i += k + 1;
        } else {
            i += piece.max(1);
        }
    }
    s
}

/// "ethylmethylamine", "benzylmethylamine", "methyl-n-butylamine": two alkyl groups written
/// together before "amine" are both on the nitrogen atom, "ethyl(methyl)amine".
fn two_alkyl_amine(name: &str) -> Option<String> {
    const ALKYL: [&str; 16] = [
        "methyl", "ethyl", "propyl", "isopropyl", "butyl", "isobutyl", "sec-butyl", "tert-butyl", "pentyl", "hexyl", "allyl", "heptyl", "octyl", "decyl", "dodecyl", "octadecyl",
    ];
    let low = name.to_ascii_lowercase();
    let (word, rest) = low.split_once(' ').map_or((low.as_str(), ""), |(a, _)| (a, &low[a.len()..]));
    let groups = word.strip_suffix("amine")?;
    ALKYL.iter().chain(["benzyl"].iter()).find_map(|a| {
        let b = groups.strip_prefix(a)?;
        let b = b.strip_prefix('-').map_or(b, |b| b.strip_prefix("n-").unwrap_or(b));
        let b = if b == "t-butyl" { "tert-butyl" } else { b };
        ALKYL.contains(&b).then(|| format!("{a}({b})amine{rest}"))
    })
}

/// Whether the name of a group (in small letters) is that of a ring: "phenyl", "cyclohexyl",
/// "4-chlorophenyl", "pyridin-4-yl", "1h-imidazol-2-yl", "2-pyridinyl".
fn ring_group(t: &str) -> bool {
    const CHAINS: [&str; 10] = ["meth", "eth", "prop", "but", "pent", "hex", "hept", "oct", "non", "dec"];
    if t.starts_with("n-") || t.starts_with("n,") || t.contains(' ') {
        return false;
    }
    if ["phenyl", "naphthyl", "pyridyl", "furyl", "thienyl", "furanyl", "thiophenyl", "pyridinyl", "indolyl", "imidazolyl", "pyrimidinyl", "pyrazinyl", "thiazolyl", "oxazolyl", "isoxazolyl", "pyrazolyl", "quinolinyl", "adamantyl", "norbornyl"].iter().any(|w| t.ends_with(w)) {
        return true;
    }
    if t.rfind("cyclo").is_some_and(|k| CHAINS.iter().any(|c| t[k + 5..].strip_prefix(c) == Some("yl"))) {
        return true;
    }
    // "…-4-yl": the parent before the locant is no chain.
    let Some(head) = t.strip_suffix("-yl") else { return false };
    let head = match head.strip_suffix("h)") {
        Some(h) => h.trim_end_matches(|c: char| c.is_ascii_digit()).trim_end_matches('('),
        None => head,
    };
    let stem = head.trim_end_matches(|c: char| c.is_ascii_digit() || matches!(c, 'a' | 'b'));
    let Some(stem) = stem.strip_suffix('-').filter(|_| stem.len() < head.len()) else { return false };
    let chain = ["an", "en", "yn"].iter().any(|e| stem.strip_suffix(e).is_some_and(|x| x.ends_with(|c: char| c == '-' || c.is_ascii_digit()) || CHAINS.iter().any(|c| x.ends_with(c)))) || CHAINS.iter().any(|c| stem.ends_with(c));
    !chain || stem.contains("cyclo")
}

/// "(pyridin-4-ylmethylamino)", "[(4-chlorophenyl)methylamino]", "(cyclohexylmethylcarbamoyl)":
/// a ring group written before "methyl" is on that carbon atom, not beside it on the nitrogen
/// atom, which has "cyclohexyl(methyl)amino".
pub(crate) fn ring_methyl(name: &str) -> Option<String> {
    let mut out = name.to_string();
    let mut changed = false;
    for w in ["methylamino", "methylcarbamoyl"] {
        let mut from = 0;
        while let Some(k) = out.to_ascii_lowercase()[from..].find(w).map(|k| k + from) {
            from = k + w.len();
            let low = out.to_ascii_lowercase();
            let (head, after) = (&low[..k], &low[k + w.len()..]);
            let (start, inner) = if head.ends_with([')', ']']) {
                let mut depth = 0i32;
                let open = head.char_indices().rev().find_map(|(i, c)| {
                    match c {
                        ')' | ']' | '}' => depth += 1,
                        '(' | '[' | '{' => depth -= 1,
                        _ => {}
                    }
                    (depth == 0).then_some(i)
                });
                let Some(o) = open else { continue };
                if !(o == 0 || matches!(low.as_bytes()[o - 1], b'-' | b'(' | b'[' | b'{' | b' ')) || low[..o].ends_with("n-") {
                    continue;
                }
                (o, &head[o + 1..k - 1])
            } else {
                let t = top_start(head);
                let enclosed = t > 0 && matches!(low.as_bytes()[t - 1], b'(' | b'[' | b'{') && after.starts_with([')', ']', '}']);
                let alone = head.rfind('-').map(|h| h + 1).filter(|&h| h > 1 && low.as_bytes()[h - 2].is_ascii_digit() && head[h..].chars().all(|c| c.is_ascii_lowercase()));
                match (enclosed, alone) {
                    (true, _) => (t, &head[t..]),
                    (false, Some(h)) if !head.ends_with("-yl") => (h, &head[h..]),
                    _ => continue,
                }
            };
            if !ring_group(inner) {
                continue;
            }
            let end = k + 6;
            let group = out[start..k].to_string();
            let new = format!("{}[({group}methyl){}]{}", &out[..start], &out[end..k + w.len()], &out[k + w.len()..]);
            from = start + group.len() + 9 + w.len() - 6;
            out = new;
            changed = true;
        }
    }
    let low = out.to_ascii_lowercase();
    // "(4-chlorophenyl)methylamine".
    if let Some(h) = low.strip_suffix("methylamine").filter(|h| h.starts_with('(') && h.len() > 2 && level_end(h, 1) == h.len() - 1) {
        if ring_group(&h[1..h.len() - 1]) {
            return Some(format!("1-{}methanamine", &out[..h.len()]));
        }
    }
    // "N-cyclohexylmethylbenzamide".
    if let Some(r) = low.strip_prefix("n-") {
        if let Some(k) = r.find("methyl").filter(|&k| k > 0 && r[..k].chars().all(|c| c.is_ascii_lowercase()) && ring_group(&r[..k])) {
            if ["benzamide", "acetamide", "nicotinamide", "isonicotinamide", "propanamide"].iter().any(|w| r[k + 6..].starts_with(w)) {
                return Some(format!("{}({}){}", &out[..2], &out[2..k + 8], &out[k + 8..]));
            }
        }
    }
    changed.then_some(out)
}

/// More groups that everyday names put at the end of a chain without a number, besides those in the
/// lists of `ethyl_places` and `readmarks::chain_end`: "butoxyethanol", "sulfopropyl
/// methacrylate", "tris(carboxyethyl)phosphine", "isocyanatoethyl methacrylate".
pub(crate) const AT_CHAIN_END: &[&str] = &[
    "propoxy", "isopropoxy", "butoxy", "isobutoxy", "sec-butoxy", "tert-butoxy", "pentyloxy", "hexyloxy", "octyloxy", "decyloxy", "dodecyloxy", "allyloxy", "vinyloxy", "acryloyloxy", "methacryloyloxy", "acryloxy", "methacryloxy",
    "benzoyloxy", "propionyloxy", "tosyloxy", "mesyloxy", "isocyanato", "isothiocyanato", "morpholino", "piperidino", "pyrrolidino", "cyclohexylamino", "carboxy", "sulfo", "phosphono", "methylthio", "ethylthio", "phenylthio",
    "trimethylsilyl",
];

/// The group as it stands after its number: "(butoxy)", "(methylthio)", but "hydroxy", "carboxy".
pub(crate) fn after_number(group: &str) -> String {
    let low = group.to_ascii_lowercase();
    let parts = low.ends_with("amino") && low.len() > 5 || low.ends_with("amido") || low.ends_with("oxy") && low != "hydroxy" && low != "carboxy" || low.ends_with("thio") || low.ends_with("silyl");
    if parts { format!("({group})") } else { group.to_string() }
}

/// "chloropropan-2-ol", "methoxypropan-2-yl acetate", "tris(chloropropan-2-yl) phosphate": the two
/// ends of this chain are alike, and on the middle atom, beside oxygen or nitrogen, nobody means
/// the group to be.
fn end_of_three(name: &str) -> Option<String> {
    const GROUPS: [&str; 20] = [
        "chloro", "bromo", "iodo", "fluoro", "amino", "azido", "nitro", "methoxy", "ethoxy", "propoxy", "isopropoxy", "butoxy", "phenoxy", "benzyloxy", "dimethylamino", "diethylamino", "methylamino", "isopropylamino", "mercapto", "sulfanyl",
    ];
    if crate::smallacids::off() || !name.is_ascii() {
        return None;
    }
    let low = name.to_ascii_lowercase();
    let ester = low.contains(' ') && ["ate", "ite", "ether"].iter().any(|e| low.ends_with(e));
    for (k, _) in low.match_indices("prop") {
        let tail = &low[k + 4..];
        let end = ["an-2-ol", "an-2-amine", "an-2-yl", "-2-yl"].iter().find(|e| tail.starts_with(**e));
        let Some(end) = end else { continue };
        let after = &tail[end.len()..];
        let whole = after.is_empty() || after.starts_with(' ');
        if if end.ends_with("yl") { !(ester && (whole || after.starts_with(") "))) } else { !whole } {
            continue;
        }
        let head = low[..k].strip_suffix(')').map_or(&low[..k], |h| h);
        let Some(g) = GROUPS.iter().filter(|g| head.ends_with(**g)).max_by_key(|g| g.len()) else { continue };
        let mut at = head.len() - g.len();
        if head.len() < k {
            if !low[..at].ends_with('(') {
                continue;
            }
            at -= 1;
        }
        if at == 0 || low[..at].ends_with([' ', '(', '[']) {
            return Some(format!("{}1-{}", &name[..at], &name[at..]));
        }
    }
    None
}

/// "N-(hydroxyethyl)aniline", "aminoethanol", "phenylethyl acetate", "aminoethanesulfonic acid":
/// the group on the ethyl chain without its place is on the atom away from the free valence or
/// the suffix.
fn ethyl_places(name: &str) -> Option<String> {
    const GROUPS: &[&str] = &[
        "dimethylamino", "diethylamino", "diisopropylamino", "methylamino", "ethylamino", "trifluoroacetamido", "acetamido", "benzamido", "amino", "hydroxy", "methoxy", "ethoxy", "phenoxy", "benzyloxy", "acetoxy", "chloro", "bromo", "iodo",
        "fluoro", "cyano", "mercapto", "sulfanyl", "azido", "nitro", "phenyl",
    ];
    let mut out = name.to_string();
    let mut changed = false;
    let mut from = 0;
    while let Some(k) = out.to_ascii_lowercase()[from..].find("eth").map(|k| k + from) {
        from = k + 3;
        let low = out.to_ascii_lowercase();
        let after = &low[k + 3..];
        // The free valence of the group, or the suffix of the whole name.
        let group = after.strip_prefix("yl").is_some_and(|t| t.is_empty() || t.starts_with([')', ']', '}', ' ', '(']) || ["amino", "oxy", "phosph", "carbam", "thio", "sulf"].iter().any(|w| t.starts_with(w)));
        let newer = !crate::smallacids::off();
        let sulfonic = newer && ["anesulfonic acid", "anesulfonate", "anesulfonamide", "anesulfonyl chloride"].contains(&after);
        let parent = sulfonic || ["anol", "an-1-ol", "ylamine", "anamine", "an-1-amine", "anethiol", "ane-1-thiol"].contains(&after);
        if !group && !parent {
            continue;
        }
        let longest = |t: &str| GROUPS.iter().chain(AT_CHAIN_END.iter().filter(|_| newer)).filter(|g| t.ends_with(**g)).max_by_key(|g| g.len());
        // "butoxyethoxyethanol", "aminoethoxyethanol": the units hang on each other's ends.
        let (mut row, mut units) = (&low[..k], 0);
        while let Some(r) = row.strip_suffix("ethoxy").filter(|r| !(r.is_empty() || r.ends_with(['m', '(', '[', '{', ' ']) || r.ends_with("n-"))) {
            (row, units) = (r, units + 1);
        }
        let Some(g) = longest(row) else { continue };
        if units > 0 && !newer {
            continue;
        }
        let start = row.len() - g.len();
        let head = &low[..start];
        if !(head.is_empty() || head.ends_with(['(', '[', '{', ' ']) || head.ends_with("n-")) || parent && (!(head.is_empty() || sulfonic && head.ends_with(' ')) || *g == "phenyl") {
            continue;
        }
        // ("N-carboxyethyl" is as often the group of alanine.)
        if *g == "carboxy" && head.ends_with("n-") {
            continue;
        }
        let mut new = format!("2-{}", after_number(&out[start..start + g.len()]));
        for _ in 0..units {
            new = format!("2-({new}ethoxy)");
        }
        // ("n-hydroxyethyl…": in brackets of its own.)
        let (open, close) = if head.ends_with("n-") && group { ("(", ")") } else { ("", "") };
        let end = if group { k + 5 } else { k + 3 };
        out = format!("{}{open}{new}{}{close}{}", &out[..start], &out[k..end], &out[end..]);
        from = start + new.len() + 5;
        changed = true;
    }
    changed.then_some(out)
}

/// The hydroxy acids that are named with D and L ("L-tartaric acid", "diethyl L-(+)-tartrate",
/// "sodium L-lactate"), by their systematic names with the configuration.
pub(crate) fn hydroxy_acids(name: &str) -> Option<String> {
    const ACIDS: &[(&str, &str, &str, &str, &str)] = &[
        ("tartar", "tartr", "2R,3R", "2S,3S", "2,3-dihydroxybutanedio"),
        ("lact", "lact", "2S", "2R", "2-hydroxypropano"),
        ("mal", "mal", "2S", "2R", "2-hydroxybutanedio"),
        ("mandel", "mandel", "2S", "2R", "2-hydroxy-2-phenylacet"),
        ("glycer", "glycer", "2S", "2R", "2,3-dihydroxypropano"),
    ];
    let low = name.to_ascii_lowercase().replace('−', "-");
    if low.len() != name.len() {
        return None;
    }
    for (acid, ate, l, d, stem) in ACIDS {
        for (word, end) in [(acid, "ic acid"), (ate, "ate")] {
            for (letter, config) in [("l-", l), ("d-", d)] {
                for sign in ["", "(+)-", "(-)-"] {
                    let w = format!("{letter}{sign}{word}{end}");
                    let Some(k) = low.find(&w).filter(|&k| k == 0 || low[..k].ends_with([' ', '('])) else { continue };
                    if low[k + w.len()..].starts_with(|c: char| c.is_ascii_alphabetic()) {
                        continue;
                    }
                    return Some(format!("{}({config})-{stem}{end}{}", &name[..k], &name[k + w.len()..]));
                }
            }
        }
    }
    None
}

/// The amides of the dicarboxylic acids by their usual names, and their two nitrogen atoms as
/// N and N′: "N,N′-diphenylmalonamide" → "N1,N3-diphenylpropanediamide".
fn diamide(name: &str) -> Option<String> {
    const USUAL: [(&str, &str, u32); 13] = [
        ("oxalamide", "ethanediamide", 2),
        ("oxamide", "ethanediamide", 2),
        ("malonamide", "propanediamide", 3),
        ("succinamide", "butanediamide", 4),
        ("glutaramide", "pentanediamide", 5),
        ("adipamide", "hexanediamide", 6),
        ("pimelamide", "heptanediamide", 7),
        ("suberamide", "octanediamide", 8),
        ("azelamide", "nonanediamide", 9),
        ("sebacamide", "decanediamide", 10),
        ("dodecanediamide", "dodecanediamide", 12),
        ("fumaramide", "(2E)-but-2-enediamide", 4),
        ("maleamide", "(2Z)-but-2-enediamide", 4),
    ];
    let low = name.to_ascii_lowercase();
    let (old, new, last) = USUAL.iter().copied().find(|u| low.ends_with(u.0)).or_else(|| USUAL.iter().copied().map(|u| (u.1, u.1, u.2)).find(|u| low.ends_with(u.0)))?;
    let head = &name[..name.len() - old.len()];
    // (A whole word: "sulfoxamide" is another.)
    if head.ends_with(|c: char| c.is_ascii_alphabetic()) && !["yl", "oxy", "o"].iter().any(|e| head.ends_with(e)) {
        return None;
    }
    let ch: Vec<char> = head.chars().collect();
    let mut out = String::new();
    let mut depth = 0i32;
    let mut i = 0;
    while i < ch.len() {
        let c = ch[i];
        depth += i32::from(matches!(c, '(' | '[' | '{')) - i32::from(matches!(c, ')' | ']' | '}'));
        out.push(c);
        i += 1;
        if c == 'N' && depth == 0 && (i == 1 || matches!(ch[i - 2], ',' | '-' | ' ' | ')')) {
            let primed = matches!(ch.get(i), Some('\'' | '′' | '’'));
            if matches!(ch.get(i + usize::from(primed)), Some(',' | '-')) {
                out.push_str(&if primed { last.to_string() } else { "1".to_string() });
                i += usize::from(primed);
            }
        }
    }
    // (A configuration stands in front of the whole name.)
    let made = match new.split_once(")-") {
        Some((mark, parent)) => format!("{mark})-{out}{parent}"),
        None => format!("{out}{new}"),
    };
    (made != name).then_some(made)
}

/// Groups written without the marks that would set them off: "pyridin-4-ylmethanesulfonic
/// acid", "2,2′-[1,1′-biphenyl]-4,4′-diylbis[…]", "[1,1′-biphenyl]-4-methanol"; and two
/// acid's older word, "propiolonitrile".
fn bare_groups(name: &str) -> Option<String> {
    let low = name.to_ascii_lowercase();
    // (The two with a configuration are read with it, `configured`.)
    if let Some(new) = diamide(name).filter(|n| !n.starts_with("(2")) {
        return Some(new);
    }
    for (old, new) in [("propiolonitrile", "prop-2-ynenitrile"), ("propiolaldehyde", "prop-2-ynal"), ("propiolamide", "prop-2-ynamide"), ("propioloyl", "prop-2-ynoyl"), ("propiolyl", "prop-2-ynoyl")] {
        if let Some(i) = low.find(old) {
            return Some(format!("{}{new}{}", &name[..i], &name[i + old.len()..]));
        }
    }
    // The part a mark, a space or the name itself opens, up to `end`.
    let part = |end: usize| -> usize {
        let mut depth = 0i32;
        for (k, c) in name[..end].char_indices().rev() {
            match c {
                ')' | ']' | '}' => depth += 1,
                '(' | '[' | '{' => {
                    depth -= 1;
                    if depth < 0 {
                        return k + 1;
                    }
                }
                ' ' if depth == 0 => return k + 1,
                _ => {}
            }
        }
        0
    };
    if let Some(i) = low.find("-ylmethanesulfon") {
        let end = i + "-yl".len();
        let from = part(i);
        // (Without groups of the methane's own in front, whose places it would take.)
        if from < i && !name[from..i].contains("yl)") {
            return Some(format!("{}({}){}", &name[..from], &name[from..end], &name[end..]));
        }
    }
    for word in ["-diylbis", "-diyldi"] {
        let Some(i) = low.find(word) else { continue };
        let end = i + "-diyl".len();
        let from = part(i);
        let stretch = &name[from..end];
        // "2,2′-" and then the centre.
        let locs = stretch.len() - stretch.trim_start_matches(|c: char| c.is_ascii_digit() || matches!(c, ',' | '\'' | '′' | '″' | 'N')).len();
        let centre = stretch[locs..].strip_prefix('-');
        if let Some(centre) = centre.filter(|c| locs >= 3 && stretch[..locs].matches(',').count() == 1 && stretch[..locs].contains(['\'', '′']) && c.len() > 8) {
            return Some(format!("{}{}-({centre}){}", &name[..from], &stretch[..locs], &name[end..]));
        }
    }
    // The CAS way of joining a ring and a chain with its suffix (P-15.6): "pyridine-4-methanol".
    for (tail, new) in [("-methanol", "methanol"), ("-ethanol", "ethan-1-ol"), ("-methanamine", "methanamine"), ("-ethanamine", "ethan-1-amine"), ("-acetonitrile", "acetonitrile"), ("-acetic acid", "acetic acid"), ("-acetamide", "acetamide"), ("-propanoic acid", "propanoic acid"), ("-methanesulfonic acid", "methanesulfonic acid"), ("-methanethiol", "methanethiol")] {
        let Some(head) = low.strip_suffix(tail) else { continue };
        let (ring, loc) = name[..head.len()].rsplit_once('-')?;
        let place = loc.trim_end_matches(['\'', '′', '″']);
        if ring.contains(' ') || place.is_empty() || !place.chars().all(|c| c.is_ascii_digit() || matches!(c, 'a'..='h')) || !place.starts_with(|c: char| c.is_ascii_digit()) {
            return None;
        }
        let shut = ring.ends_with(']');
        let bare = ring.trim_end_matches(']').to_string();
        let rings = ["ine", "ole", "ene", "furan", "pyran", "ane", "biphenyl", "terphenyl", "one"];
        if !rings.iter().any(|w| bare.to_ascii_lowercase().ends_with(w)) {
            return None;
        }
        let stem = if bare.ends_with('e') { &bare[..bare.len() - 1] } else { &bare[..] };
        let at = if tail == "-ethanol" || tail == "-ethanamine" || tail == "-propanoic acid" { if tail.starts_with("-prop") { "3-" } else { "2-" } } else { "" };
        return Some(format!("{at}({stem}{}-{loc}-yl){new}", if shut { "]" } else { "" }));
    }
    None
}

/// A centre put together shell by shell, "((1,4-phenylene)bis(methylene))bis(oxy)", with the
/// parts of each arm in one mark, as the rules write it: "(1,4-phenylene)bis(methyleneoxy)".
fn nested_centre(name: &str) -> Option<String> {
    // (The acids of phosphorus read such centres themselves.)
    if name.contains("phosph") {
        return None;
    }
    let mut out = name.to_string();
    let mut changed = false;
    'again: for _ in 0..12 {
        for (count, small) in [("bis", "di"), ("tris", "tri"), ("tetrakis", "tetra")] {
            let word = format!("){count}(");
            for (i, _) in out.match_indices(&word) {
                // The mark that closes here, and what is multiplied after it.
                let mut depth = 0i32;
                let Some(open) = out[..=i].char_indices().rev().find_map(|(k, c)| {
                    depth += i32::from(c == ')') - i32::from(c == '(');
                    (depth == 0).then_some(k)
                }) else { continue };
                let inner = &out[open + 1..i];
                let after = i + word.len() - 1;
                let mut depth = 0i32;
                let Some(end) = out[after..].char_indices().find_map(|(k, c)| {
                    depth += i32::from(c == '(') - i32::from(c == ')');
                    (depth == 0).then_some(after + k)
                }) else { continue };
                let outer = &out[after + 1..end];
                // Inside: a centre of its own with one more shell, multiplied as often.
                if !inner.ends_with(')') {
                    continue;
                }
                let mut depth = 0i32;
                let Some(from) = inner.char_indices().rev().find_map(|(k, c)| {
                    depth += i32::from(c == ')') - i32::from(c == '(');
                    (depth == 0).then_some(k)
                }) else { continue };
                let arm = &inner[from + 1..inner.len() - 1];
                let Some(core) = inner[..from].strip_suffix(count).or_else(|| inner[..from].strip_suffix(small)) else { continue };
                let links = |t: &str| ["diyl", "ylene", "oxy", "thio", "methylene", "carbonyl", "sulfonyl", "imino"].iter().any(|e| t.ends_with(e));
                // (The next shell starts with the group it is, not with a substituent on it:
                // "bis(p-tolylmethylene)".)
                let plain = outer.starts_with(|c: char| c.is_ascii_digit() || c == '(') || ["oxy", "thio", "methylene", "carbonyl", "sulfonyl", "imino"].contains(&outer) || outer.strip_suffix("diyl").is_some_and(|h| {
                        let stem = h.trim_end_matches(|c: char| c.is_ascii_digit() || matches!(c, ',' | '-'));
                        ["ane", "ene", "ine", "ole", "furan"].iter().any(|e| stem.ends_with(e)) && stem.chars().all(|c| c.is_ascii_lowercase())
                    });
                if core.is_empty() || !links(arm) || !links(outer) || !plain || core.contains(' ') || outer.contains(' ') {
                    continue;
                }
                let hyphen = if outer.starts_with(|c: char| c.is_ascii_digit()) { "-" } else { "" };
                out = format!("{}{core}{count}({arm}{hyphen}{outer}){}", &out[..open], &out[end + 1..]);
                changed = true;
                continue 'again;
            }
        }
        break;
    }
    changed.then_some(out)
}

/// Two or three like groups whose number reads as the start of another group: with as many
/// locants "1,2-diphosphanylbenzene" has two phosphanyl groups, where "3-diphosphanyl…" has one
/// group of two phosphorus atoms. Written as the rules have it: "1,2-bis(phosphanyl)benzene".
fn counted_hydride_groups(name: &str) -> Option<String> {
    let low = name.to_ascii_lowercase();
    for (mult, n, times) in [("di", 2, "bis"), ("tri", 3, "tris")] {
        for word in ["phosphanyl", "sulfanyl", "selanyl", "tellanyl", "silanyl", "germanyl", "stannanyl", "arsanyl", "stibanyl", "boranyl"] {
            for (k, _) in low.match_indices(&format!("-{mult}{word}")) {
                let of_locant = |c: char| c.is_ascii_digit() || matches!(c, ',' | '\'' | '′' | '″');
                let start = low[..k].char_indices().rev().take_while(|(_, c)| of_locant(*c)).last().map_or(k, |(p, _)| p);
                let locants = &low[start..k];
                let end = k + 1 + mult.len() + word.len();
                // (Not the group's own bonds: "1,2-disilanylidene", "1,2-disilanyloxy" stay as they are.)
                let whole = !["idene", "idyne", "ene"].iter().any(|t| low[end..].starts_with(t));
                if whole && locants.split(',').count() == n && locants.split(',').all(|l| l.starts_with(|c: char| c.is_ascii_digit())) {
                    // (One atom of silicon, germanium or tin: "silyl", "germyl", "stannyl".)
                    let one = match word {
                        "silanyl" => "silyl",
                        "germanyl" => "germyl",
                        "stannanyl" => "stannyl",
                        w => w,
                    };
                    return Some(format!("{}-{times}({one}){}", &name[..k], &name[end..]));
                }
            }
        }
    }
    None
}

/// Two alkyl groups written as one word before a class that has two places for them:
/// "ethylmethyl carbonate", "methylethylketone", "methylisobutyl ketone". (A group such as
/// "ethylmethyl" nobody means.)
fn two_alkyl_class(name: &str) -> Option<String> {
    const ALKYL: [&str; 12] = ["methyl", "ethyl", "propyl", "isopropyl", "butyl", "isobutyl", "tert-butyl", "pentyl", "hexyl", "octyl", "allyl", "vinyl"];
    const CLASSES: [&str; 13] = ["carbonate", "sulfate", "sulfite", "oxalate", "malonate", "succinate", "ether", "ketone", "sulfide", "sulfone", "sulfoxide", "disulfide", "peroxide"];
    if crate::smallacids::off() || !name.is_ascii() {
        return None;
    }
    let low = name.trim().to_ascii_lowercase();
    let class = CLASSES.iter().filter(|c| low.ends_with(**c)).max_by_key(|c| c.len())?;
    let head = low[..low.len() - class.len()].trim_end();
    // ("ethylmethylmalonate" in one word is the ion of ethylmethylmalonic acid.)
    if head.len() + class.len() == low.len() && ["malonate", "succinate"].contains(class) {
        return None;
    }
    let first = ALKYL.iter().filter(|g| head.strip_prefix(**g).is_some_and(|h| ALKYL.contains(&h.trim_start_matches('-')))).max_by_key(|g| g.len())?;
    Some(format!("{first} {} {class}", head[first.len()..].trim_start_matches('-')))
}

/// What a name says in other letters before it is read at all: the place of a double or
/// triple bond before a name whose suffix has no locant ("5-hexenol" is hex-5-en-1-ol,
/// "2-cyclohexenone" cyclohex-2-en-1-one), and the hydrogen atom a substituted purine
/// leaves unsaid ("6-chloro-9-methylpurine" is a 9H-purine).
pub(crate) fn before(name: &str) -> Option<String> {
    if let Some(new) = before_plain(name) {
        return Some(new);
    }
    // The marks that carry a descriptor through the reader hide some of these ways of writing:
    // the name is rewritten without them, and they go back to where they stood in the text.
    if !name.chars().any(crate::iupac::is_nuc_char) {
        return None;
    }
    let bare: Vec<char> = name.chars().filter(|c| !crate::iupac::is_nuc_char(*c)).collect();
    let new: Vec<char> = before_plain(&bare.iter().collect::<String>())?.chars().collect();
    let same = |a: &char, b: &char| a.eq_ignore_ascii_case(b);
    let head = bare.iter().zip(&new).take_while(|(a, b)| same(a, b)).count();
    let tail = bare.iter().rev().zip(new.iter().rev()).take_while(|(a, b)| same(a, b)).count().min(bare.len().min(new.len()) - head);
    let mut at: Vec<(usize, char)> = Vec::new();
    let mut k = 0;
    for c in name.chars() {
        if !crate::iupac::is_nuc_char(c) {
            k += 1;
        } else if k < head || k == 0 {
            at.push((k, c));
        } else if k > bare.len() - tail {
            at.push((new.len() - (bare.len() - k), c));
        } else {
            // (In the part that was written anew.)
            return None;
        }
    }
    let mut out = String::new();
    for i in 0..=new.len() {
        out.extend(at.iter().filter(|x| x.0 == i).map(|x| x.1));
        out.extend(new.get(i));
    }
    Some(out)
}

fn before_plain(name: &str) -> Option<String> {
    // Suffixes behind an unsaturated chain or ring whose one number is that of the double bond:
    // "2-propenethiol", "2-propenesulfonic acid", "allyl 2-propenethiosulfinate".
    const ON_SULFUR: &[(&str, &str)] = &[
        ("ethiol", "e-1-thiol"), ("eselenol", "e-1-selenol"), ("esulfonic acid", "e-1-sulfonic acid"), ("esulfonate", "e-1-sulfonate"), ("esulfonyl", "e-1-sulfonyl"), ("esulfonamide", "e-1-sulfonamide"),
        ("esulfinic acid", "e-1-sulfinic acid"), ("esulfinate", "e-1-sulfinate"), ("esulfinyl", "e-1-sulfinyl"), ("ethiosulfinate", "e-1-thiosulfinate"), ("ethiosulfonate", "e-1-thiosulfonate"),
        ("esulfinothioate", "e-1-sulfinothioate"), ("esulfonothioate", "e-1-sulfonothioate"),
    ];
    if let Some(new) = crate::metallocene::joined_word(name).or_else(|| crate::oldpairs::plain(name)) {
        return Some(new);
    }
    const STEMS: [&str; 21] = ["undec", "dodec", "tridec", "tetradec", "pentadec", "hexadec", "heptadec", "octadec", "nonadec", "eicos", "icos", "docos", "tetracos", "prop", "but", "pent", "hex", "hept", "oct", "non", "dec"];
    // Two rings with a double bond each, which are no biphenyl.
    let bare: String = name.trim().to_ascii_lowercase().replace('′', "'");
    if let Some(n) = ["cyclopent", "cyclohex", "cyclohept"].iter().find(|c| [format!("1,1'-bi({c}ene)"), format!("1,1'-bi{c}ene"), format!("bi({c}ene)"), format!("1,1'-bi({c}-1-ene)"), format!("1,1'-bi{c}yl-1,1'-diene"), format!("1,1'-di{c}enyl")].contains(&bare)) {
        return Some(format!("1-({n}-1-en-1-yl){n}-1-ene"));
    }
    if let Some(new) = crate::assembly::words(name).or_else(|| crate::assembly::usual_hydrogen(name)).or_else(|| crate::thiocarbonic::older_words(name)).or_else(|| nested_centre(name)).or_else(|| bare_groups(name)) {
        return Some(new);
    }
    if let Some(new) = amine_letters(name).or_else(|| two_alkyl_amine(name)).or_else(|| two_alkyl_class(name)).or_else(|| end_of_three(name)).or_else(|| counted_hydride_groups(name)) {
        return Some(new);
    }
    // The cation of hydrazine by its systematic parent: "2-benzoyldiazan-1-ylium".
    let ascii = name.to_ascii_lowercase();
    if let Some(head) = ["diazan-1-ylium", "diazan-2-ylium"].iter().find_map(|e| ascii.strip_suffix(e)).filter(|h| h.is_empty() || h.ends_with(['l', 'o', ')', ']', '}'])) {
        return Some(format!("{}hydrazin{}", &name[..head.len()], &name[head.len() + "diazan".len()..]));
    }
    if ascii == "hydrazin-1-ylium" {
        return Some("hydrazinylium".into());
    }
    if let Some(new) = crate::oldwords::first(name).or_else(|| phosphino_groups(name)).or_else(|| crate::oldphosphorus::onium_groups(name)).or_else(|| ring_methyl(name)).or_else(|| ethyl_places(name)).or_else(|| crate::readmarks::said(name)) {
        return Some(new);
    }
    let mut out = name.to_string();
    let mut changed = false;
    loop {
        let low = out.to_ascii_lowercase();
        let b = low.as_bytes();
        let mut hit = None;
        // "1,3-butadiene", "1,5-cyclooctadiene", "2,4-hexadienal": the places of two or more
        // multiple bonds.
        for i in 0..b.len() {
            if !b[i].is_ascii_digit() || !(i == 0 || matches!(b[i - 1], b'-' | b'(' | b'[' | b' ')) {
                continue;
            }
            let mut j = i;
            while j < b.len() && (b[j].is_ascii_digit() || b[j] == b',') {
                j += 1;
            }
            let n = low[i..j].split(',').count();
            if n < 2 || j >= b.len() || b[j] != b'-' || low[i..j].ends_with(',') {
                continue;
            }
            let text = &low[j + 1..];
            let (cyclo, chain) = match text.strip_prefix("cyclo") {
                Some(t) => ("cyclo", t),
                None => ("", text),
            };
            let mult = ["", "", "di", "tri", "tetra", "penta", "hexa"].get(n).copied().unwrap_or("");
            if mult.is_empty() {
                continue;
            }
            let Some((stem, bond)) = STEMS.iter().find_map(|st| {
                let t = chain.strip_prefix(*st)?.strip_prefix('a')?.strip_prefix(mult)?;
                ["en", "yn"].into_iter().find(|x| t.starts_with(x)).map(|x| (*st, x))
            }) else { continue };
            let used = cyclo.len() + stem.len() + 1 + mult.len() + 2;
            let tail = &text[used..];
            let ends: &[(&str, &str)] = if cyclo.is_empty() { &[("ol", "-1-ol"), ("amine", "-1-amine")] } else { &[("ol", "-1-ol"), ("one", "-1-one"), ("amine", "-1-amine")] };
            let (cut, suffix) = ends.iter().chain(ON_SULFUR).find(|(e, _)| tail.strip_prefix(e).is_some_and(|t| !t.starts_with(|c: char| c.is_ascii_alphabetic()))).map_or((0, ""), |(e, x)| (e.len(), *x));
            // ("Eicosa" is written "icosa" now.)
            let stem = if stem == "eicos" { "icos" } else { stem };
            hit = Some((i, j + 1 + used + cut, format!("{cyclo}{stem}a-{}-{mult}{bond}{suffix}", &low[i..j])));
            break;
        }
        for i in 0..b.len() {
            if hit.is_some() {
                break;
            }
            if !b[i].is_ascii_digit() || !(i == 0 || matches!(b[i - 1], b'-' | b'(' | b'[' | b' ')) {
                continue;
            }
            let mut j = i;
            while j < b.len() && b[j].is_ascii_digit() {
                j += 1;
            }
            if j - i > 2 || j >= b.len() || b[j] != b'-' || &low[i..j] == "1" {
                continue;
            }
            let text = &low[j + 1..];
            let (cyclo, chain) = match text.strip_prefix("cyclo") {
                Some(t) => ("cyclo", t),
                None => ("", text),
            };
            let Some(stem) = STEMS.iter().find(|st| chain.strip_prefix(**st).is_some_and(|t| t.starts_with("en") || t.starts_with("yn"))) else { continue };
            let bond = &chain[stem.len()..stem.len() + 2];
            let tail = &chain[stem.len() + 2..];
            let ends: &[(&str, &str)] = if cyclo.is_empty() {
                &[("ol", "-1-ol"), ("amine", "-1-amine"), ("al", "al"), ("oic acid", "oic acid"), ("oate", "oate"), ("amide", "amide"), ("enitrile", "enitrile"), ("oyl", "oyl")]
            } else {
                &[("ol", "-1-ol"), ("one", "-1-one"), ("amine", "-1-amine")]
            };
            let Some((suffix, new_suffix)) = ends.iter().chain(ON_SULFUR).find(|(e, _)| tail.strip_prefix(e).is_some_and(|t| !t.starts_with(|c: char| c.is_ascii_alphabetic()))) else { continue };
            let end = j + 1 + cyclo.len() + stem.len() + 2 + suffix.len();
            let stem = if *stem == "eicos" { "icos" } else { stem };
            hit = Some((i, end, format!("{cyclo}{stem}-{}-{bond}{new_suffix}", &low[i..j])));
            break;
        }
        let Some((i, end, new)) = hit else { break };
        // The hyphen before the locant goes after a prefix, not after a descriptor.
        let mut head = out[..i].to_string();
        if let Some(h) = head.strip_suffix('-') {
            let descriptor = h.ends_with(')') && h.rfind('(').is_some_and(|p| h[p + 1..h.len() - 1].chars().all(|c| c.is_ascii_digit() || ",rsezRSEZ′'Ξ".contains(c)));
            if h.ends_with(|c: char| c.is_ascii_alphabetic()) || (h.ends_with([')', ']']) && !descriptor) {
                head.pop();
            }
        }
        out = format!("{head}{new}{}", &out[end..]);
        changed = true;
    }
    let low = out.to_ascii_lowercase();
    // (Not the purine of a fusion name, nor a ring cation.)
    if let Some(k) = low.find("purin").filter(|&k| !low.contains("h-purin") && !low.contains("hydro") && !low.contains("deaza") && low.matches("purin").count() == 1 && !low[..k].ends_with(']') && !low.contains('λ')) {
        let after = &low[k + 5..];
        let group = |yl: &str| after.strip_prefix(yl).is_some_and(|t| !t.starts_with("ium") && !t.starts_with("idene"));
        let plain = after.strip_prefix('e').is_some_and(|t| !t.starts_with(|c: char| c.is_ascii_alphabetic() || c == '-'));
        let amine = ["-6-amine", "-2-amine", "-2,6-diamine"].iter().any(|e| after.starts_with(e));
        let t = top_start(&low[..k]);
        let mut found: Vec<String> = Vec::new();
        let _ = top_locants(&low[t..k], |l| {
            found.push(l.to_string());
            Some(l.to_string())
        });
        let has = |n: &str| found.iter().any(|f| f == n);
        let d = if low[..k].ends_with("2,6-dioxo") {
            // A xanthine leaves its hydro prefixes unsaid: "1,3-dimethyl-2,6-dioxopurin-7-yl".
            Some(if group("-9-yl") || (has("9") && !group("-7-yl")) { "1,2,3,6-tetrahydro-9" } else { "2,3,6,7-tetrahydro-1" })
        } else if group("-9-yl") {
            Some("9")
        } else if group("-7-yl") {
            Some("7")
        } else if plain || amine {
            // The nitrogen atom that has a group on it; 7 where none has ("purine" is 7H-purine).
            Some(["9", "7", "3", "1"].into_iter().find(|n| has(n)).unwrap_or("7"))
        } else {
            None
        };
        if let Some(d) = d {
            let head = &out[..k];
            let sep = if head.ends_with(|c: char| c.is_ascii_alphabetic() || c == ')' || c == ']') { "-" } else { "" };
            out = format!("{head}{sep}{d}H-{}", &out[k..]);
            changed = true;
        }
    }
    changed.then_some(out)
}

/// A name with its alkyl groups spelled as the reader knows them (in the name's own
/// letters, for the small "n" of a straight chain is not the "N" of nitrogen): "n-butyl" →
/// "butyl", "di-n-butyl" → "dibutyl", "iso-propyl", "i-propyl", "tert.-butyl", "sec-butanol".
pub(crate) fn spelled(name: &str) -> Option<String> {
    const STEMS: [&str; 16] = ["prop", "but", "pent", "hex", "hept", "oct", "non", "dec", "undec", "dodec", "tridec", "tetradec", "pentadec", "hexadec", "heptadec", "octadec"];
    let mut out = name.to_string();
    for (a, b) in [("tert.-", "tert-"), ("Tert.-", "tert-"), ("tert.", "tert-"), ("sec.-", "sec-"), ("tertbutyl", "tert-butyl"), ("iso-", "iso"), ("Iso-", "iso"), ("di-iso", "diiso"), ("Di-iso", "diiso"), ("tri-iso", "triiso"), ("Tri-iso", "triiso")] {
        out = out.replace(a, b);
    }
    for (a, b) in [("i-propyl", "isopropyl"), ("i-butyl", "isobutyl"), ("i-Propyl", "isopropyl"), ("i-Butyl", "isobutyl"), ("s-butyl", "sec-butyl"), ("t-butyl", "tert-butyl"), ("t-Butyl", "tert-butyl"), ("t-butoxy", "tert-butoxy"), ("t-Butoxy", "tert-butoxy"), ("t-pentyl", "tert-pentyl")] {
        let mut from = 0;
        while let Some(k) = out[from..].find(a).map(|k| k + from) {
            from = k + a.len();
            if k == 0 || matches!(out.as_bytes()[k - 1], b' ' | b'-' | b'(' | b'[') {
                out = format!("{}{}{}", &out[..k], b, &out[k + a.len()..]);
                from = k + b.len();
            }
        }
    }
    // The "n" of a straight chain.
    let mut from = 0;
    while let Some(k) = out[from..].find("n-").map(|k| k + from) {
        from = k + 2;
        if !(k == 0 || matches!(out.as_bytes()[k - 1], b' ' | b'-' | b'(' | b'[')) {
            continue;
        }
        let rest = out[k + 2..].to_ascii_lowercase();
        if !STEMS.iter().any(|st| rest.strip_prefix(st).is_some_and(|t| ["yl", "an", "oxy", "oyl"].iter().any(|e| t.starts_with(e)))) {
            continue;
        }
        // "di-n-butyl": the hyphen after the multiplying prefix goes too.
        let mut cut = k;
        if let Some(h) = out[..k].strip_suffix('-') {
            let low = h.to_ascii_lowercase();
            if ["di", "tri", "tetra"].iter().any(|m| low.strip_suffix(m).is_some_and(|x| !x.ends_with(|c: char| c.is_ascii_alphabetic()) || x.ends_with("yl"))) {
                cut -= 1;
            }
        }
        out = format!("{}{}", &out[..cut], &out[k + 2..]);
        from = cut;
    }
    for (a, b) in [("sec-butanol", "butan-2-ol"), ("sec-Butanol", "butan-2-ol"), ("isobutanol", "2-methylpropan-1-ol"), ("Isobutanol", "2-methylpropan-1-ol")] {
        out = out.replace(a, b);
    }
    // "dimethylcarbonate", "trioctylphosphate": an ester written as one word.
    if !out.trim().contains(' ') {
        let low = out.to_ascii_lowercase();
        let anion = ["carbonate", "sulfate", "sulfite", "phosphate", "phosphite", "phosphonate", "tosylate", "mesylate", "triflate", "oxalate", "malonate", "succinate", "carbamate", "borate", "silicate"]
            .iter()
            .find(|a| low.strip_suffix(**a).is_some_and(|h| h.ends_with("yl") || h.ends_with("yl)")));
        if let Some(a) = anion {
            let k = out.len() - a.len();
            let head = &low[..k];
            // (On phosphorus one of two unlike groups could be that of the acid.)
            let of_acid = *a == "phosphonate" && head.matches("yl").count() > 1 && !["di", "bis("].iter().any(|m| head.starts_with(m));
            if !of_acid || crate::smallacids::off() {
                out = format!("{} {}", &out[..k], &out[k..]);
            }
        }
    }
    (out != name).then_some(out)
}

/// An amine named after the groups on its nitrogen atom: "cyclohexylamine", "dibenzylamine",
/// "methyl(phenyl)amine", "N-methylcyclohexylamine", "N,N-dimethylbenzylamine".
pub(crate) fn amine_structure(name: &str) -> Option<Doc> {
    let plain = name.trim().to_lowercase();
    let head = plain.strip_suffix("amine").filter(|_| !plain.contains(' '))?;
    // "(4,6-dimethoxypyrimidin-2-yl)-phenethyl-amine": the groups set apart by hyphens.
    let hyphened = head.ends_with('-');
    let head = head.strip_suffix('-').unwrap_or(head);
    // (The sign of the rotation says nothing of the structure.)
    let head = ["(+)-", "(-)-", "(−)-", "(±)-", "(+/-)-"].iter().find_map(|m| head.strip_prefix(m)).unwrap_or(head);
    if !(head.ends_with("yl") || head.ends_with([')', ']'])) {
        return None;
    }
    let mut gs: Vec<String> = Vec::new();
    let mut rest = head;
    // "n-methyl", "n,n-dimethyl": the groups cited with the letter of the atom, then the rest.
    loop {
        let (count, text) = if let Some(t) = rest.strip_prefix("n,n-") {
            (2, t)
        } else if let Some(t) = rest.strip_prefix("n-") {
            (1, t)
        } else {
            break;
        };
        let (found, right) = text.char_indices().map(|x| x.0).skip(1).chain([text.len()]).find_map(|i| {
            let (left, right) = text.split_at(i);
            if !(left.ends_with("yl") || left.ends_with(')')) {
                return None;
            }
            let right = right.strip_prefix('-').unwrap_or(right);
            // (The last group too may have the letter: "n-isobutyl-n-isopropylamine".)
            if right.is_empty() && gs.len() + count < 2 {
                return None;
            }
            groups_of(left).filter(|g| g.len() == count).map(|g| (g, right))
        })?;
        gs.extend(found);
        rest = right;
        if rest.is_empty() {
            break;
        }
    }
    // The groups one after another: "methyl(phenyl)", "(2-chloroethyl)methyl", and in the
    // older way with hyphens, "benzyl-methyl".
    let b = rest.as_bytes();
    let mut depth = 0i32;
    let mut start = 0;
    let mut parts: Vec<&str> = Vec::new();
    for i in 0..b.len() {
        match b[i] {
            b'(' | b'[' | b'{' => {
                if depth == 0 && i > start && (rest[..i].ends_with("yl") || b[i - 1] == b')') {
                    parts.push(&rest[start..i]);
                    start = i;
                }
                depth += 1;
            }
            b')' | b']' | b'}' => {
                depth -= 1;
                if depth == 0 && i + 1 < b.len() && b[start] == b[i] - 1 - (b[i] != b')') as u8 && b[i + 1] != b'-' {
                    parts.push(&rest[start..=i]);
                    start = i + 1;
                }
            }
            // A hyphen between groups: in "benzyl-methyl-amine", and after a group in enclosing
            // marks ("(4-bromophenyl)-ethylamine"); not in "4-phenyl-but-2-ynylamine".
            b'-' if depth == 0 && i > start && i + 1 < b.len() && (rest[..i].ends_with("yl") && (hyphened || matches!(b[i + 1], b'(' | b'[')) || matches!(b[i - 1], b')' | b']') && matches!(b[start], b'(' | b'[')) && (b[i + 1].is_ascii_lowercase() || matches!(b[i + 1], b'(' | b'[')) => {
                parts.push(&rest[start..i]);
                start = i + 1;
            }
            _ => {}
        }
    }
    parts.push(&rest[start..]);
    for part in parts.iter().filter(|p| !p.is_empty()) {
        gs.extend(groups_of(part.trim_start_matches('-'))?);
    }
    if gs.is_empty() || gs.len() > 3 {
        return None;
    }
    let smiles = format!("N{}", gs.iter().map(|g| format!("({g})")).collect::<String>());
    formats::parse_smiles(&smiles).ok().filter(sound)
}

/// "triphenylphosphine borane", "1-phenylphospholane-borane", "borane-benzenemethanamine":
/// a phosphine or an amine and the borane it holds, drawn as the two molecules.
fn borane_adduct(plain: &str) -> Option<Doc> {
    let other = [" borane", "-borane"].iter().find_map(|e| plain.strip_suffix(e)).or_else(|| ["borane-", "borane "].iter().find_map(|e| plain.strip_prefix(e)))?;
    let d = crate::names::name_to_structure(other)?;
    if !d.atoms.iter().any(|a| matches!(a.el, 7 | 15) && a.charge == 0) {
        return None;
    }
    formats::parse_smiles(&format!("{}.B", formats::write_smiles_stereo(&d))).ok()
}

/// A group to be written into another SMILES, its ring numbers raised past those in use there.
fn rings_apart(smiles: &str) -> String {
    let (mut out, mut inside, mut two) = (String::new(), false, 0);
    for c in smiles.chars() {
        match c {
            '[' => inside = true,
            ']' => inside = false,
            '%' => two = 3,
            c if c.is_ascii_digit() && !inside && two == 0 => out.push_str("%9"),
            _ => {}
        }
        two -= i32::from(two > 0);
        out.push(c);
    }
    out
}

/// "acetophenone oxime", "benzaldehyde O-methyl oxime", "acetone phenylhydrazone",
/// "cyclohexanone tosylhydrazone", "benzaldehyde semicarbazone": the derivative of the one
/// aldehyde or ketone group of the compound named first.
fn carbonyl_derivative(plain: &str) -> Option<Doc> {
    // Two of a dicarbonyl compound: "glyoxal bis(thiosemicarbazone)", "biacetyl dihydrazone".
    if let Some((head, last)) = plain.rsplit_once(' ').filter(|_| !crate::smallacids::off()) {
        let one = last.strip_prefix("bis(").and_then(|w| w.strip_suffix(')')).or_else(|| last.strip_prefix("bis[").and_then(|w| w.strip_suffix(']'))).or_else(|| last.strip_prefix("di").filter(|w| matches!(*w, "hydrazone" | "oxime" | "semicarbazone" | "thiosemicarbazone" | "phenylhydrazone")));
        if let Some(one) = one.filter(|w| w.ends_with("zone") || w.ends_with("oxime")) {
            return carbonyl_derivative_of(&format!("{head} {one}"), 2);
        }
    }
    carbonyl_derivative_of(plain, 1)
}

/// As `carbonyl_derivative`, for a compound with so many of the groups.
fn carbonyl_derivative_of(plain: &str, count: usize) -> Option<Doc> {
    let (head, last) = plain.rsplit_once(' ')?;
    let one = |w: &str| groups_of(w).filter(|g| g.len() == 1).map(|g| g[0].clone());
    // What stands on the nitrogen atom in place of the oxygen.
    let (head, on_n): (&str, String) = if last == "oxime" {
        match head.rsplit_once(' ') {
            Some((h, w)) if w.starts_with("o-") => (h, format!("O{}", one(&w[2..])?)),
            _ => (head, "O".to_string()),
        }
    } else if let Some(w) = last.strip_suffix("oxime").and_then(|w| w.strip_prefix("o-")) {
        (head, format!("O{}", one(w)?))
    } else if last == "semicarbazone" {
        (head, "NC(N)=O".to_string())
    } else if last == "thiosemicarbazone" {
        // ("benzaldehyde 4-phenylthiosemicarbazone": 4 is the amide's nitrogen atom.)
        (head, "NC(N)=S".to_string())
    } else if last == "selenosemicarbazone" {
        (head, "NC(N)=[Se]".to_string())
    } else if matches!(last, "guanylhydrazone" | "amidinohydrazone" | "carbamimidoylhydrazone") && !crate::smallacids::off() {
        // ("methylglyoxal bis(guanylhydrazone)")
        (head, "NC(N)=N".to_string())
    } else if let Some(w) = ["isothiosemicarbazone", "thiosemicarbazone"].iter().find_map(|w| last.strip_suffix(w)).and_then(|w| w.strip_prefix("s-")).filter(|_| !crate::smallacids::off()) {
        // ("acetone S-methylisothiosemicarbazone", an ester of the imidothioic acid.)
        (head, format!("NC(=N)S{}", one(w.trim_end_matches('-'))?))
    } else if let Some((w, x)) = last.strip_suffix("thiosemicarbazone").map(|w| (w, "S")).or_else(|| last.strip_suffix("selenosemicarbazone").map(|w| (w, "[Se]"))).or_else(|| last.strip_suffix("semicarbazone").map(|w| (w, "O"))) {
        let w = w.strip_suffix("-3-").unwrap_or(w).trim_end_matches('-');
        let on = match w.strip_prefix("4,4-") {
            Some(w) => crate::phosphorus::groups(w, Some(2)).filter(|g| g.len() == 2)?,
            None => vec![one(w.strip_prefix("4-").or_else(|| w.strip_prefix("n-")).or_else(|| w.strip_prefix("n4-"))?)?],
        };
        (head, format!("NC(N{})={x}", on.iter().map(|g| format!("({g})")).collect::<String>()))
    } else if let Some(w) = last.strip_suffix("hydrazone") {
        let w = w.strip_prefix("n,n-").or_else(|| w.strip_prefix("n-")).unwrap_or(w);
        if w.is_empty() {
            (head, "N".to_string())
        } else {
            match groups_of(w)?.as_slice() {
                [g] => (head, format!("N{g}")),
                [g, h] => (head, format!("N({g}){h}")),
                _ => return None,
            }
        }
    } else {
        return None;
    };
    let head = match head {
        "diacetyl" | "biacetyl" if !crate::smallacids::off() => "butane-2,3-dione",
        h => h,
    };
    let mut d = formats::expand_labels(&crate::names::name_to_structure(head)?);
    // (A ring of the group must not close one of the ketone's that is still open there.)
    let on_n = rings_apart(&on_n);
    for left in (1..=count).rev() {
        let carbonyl: Vec<usize> = (0..d.atoms.len())
            .filter(|&o| {
                d.atoms[o].el == 8 && d.atoms[o].charge == 0 && d.neighbors(o).len() == 1 && {
                    let c = d.neighbors(o)[0];
                    // (Or with an azo group beside it: "phenyl(phenyldiazenyl)methanone
                    // phenylhydrazone" is a formazan.)
                    let azo = |x: usize| d.atoms[x].el == 7 && !crate::smallacids::off() && d.neighbors(x).iter().any(|&y| d.atoms[y].el == 7 && d.find_bond(x, y).is_some_and(|k| d.bonds[k].order == 2));
                    d.atoms[c].el == 6 && d.find_bond(o, c).is_some_and(|k| d.bonds[k].order == 2) && d.neighbors(c).iter().all(|&x| x == o || matches!(d.atoms[x].el, 1 | 6) || azo(x))
                }
            })
            .collect();
        if carbonyl.len() != left {
            return None;
        }
        // The oxygen atom marked, and the nitrogen atom with its group written in its place.
        d.atoms[carbonyl[0]].el = 85;
        let marked = formats::write_smiles_stereo(&d);
        let smiles = if let Some(rest) = marked.strip_prefix("[At]") { format!("N({on_n}){rest}") } else { marked.replacen("[At]", &format!("N{on_n}"), 1) };
        if smiles.contains("[At") {
            return None;
        }
        d = formats::parse_smiles(&smiles).ok()?;
    }
    Some(d)
}

/// Whole names in common use, as names the reader knows.
const NAMES: &[(&str, &str)] = &[
    ("acetoacetic acid", "3-oxobutanoic acid"),
    ("acetoacetate", "3-oxobutanoate"),
    ("acetoacetamide", "3-oxobutanamide"),
    ("acetoacetanilide", "3-oxo-n-phenylbutanamide"),
    ("acetoacetyl chloride", "3-oxobutanoyl chloride"),
    ("oxalyl chloride", "oxalyl dichloride"),
    ("malonyl chloride", "propanedioyl dichloride"),
    ("malonyl dichloride", "propanedioyl dichloride"),
    ("succinyl chloride", "butanedioyl dichloride"),
    ("glutaryl chloride", "pentanedioyl dichloride"),
    ("adipoyl chloride", "hexanedioyl dichloride"),
    ("sebacoyl chloride", "decanedioyl dichloride"),
    ("phthaloyl chloride", "benzene-1,2-dicarbonyl dichloride"),
    ("isophthaloyl chloride", "benzene-1,3-dicarbonyl dichloride"),
    ("terephthaloyl chloride", "benzene-1,4-dicarbonyl dichloride"),
    ("methylene chloride", "dichloromethane"),
    ("methylene bromide", "dibromomethane"),
    ("methylene iodide", "diiodomethane"),
    ("ethylene dichloride", "1,2-dichloroethane"),
    ("ethylene dibromide", "1,2-dibromoethane"),
    ("bromoform", "tribromomethane"),
    ("iodoform", "triiodomethane"),
    ("fluoroform", "trifluoromethane"),
    ("vinylidene chloride", "1,1-dichloroethene"),
    ("vinylidene fluoride", "1,1-difluoroethene"),
    ("benzal chloride", "(dichloromethyl)benzene"),
    ("benzotrichloride", "(trichloromethyl)benzene"),
    ("benzotrifluoride", "(trifluoromethyl)benzene"),
    ("deoxybenzoin", "1,2-diphenylethan-1-one"),
    ("tolane", "diphenylethyne"),
    ("tolan", "diphenylethyne"),
    ("thiophosgene", "carbonothioyl dichloride"),
    ("triphosgene", "bis(trichloromethyl) carbonate"),
    ("durene", "1,2,4,5-tetramethylbenzene"),
    ("chloroprene", "2-chlorobuta-1,3-diene"),
    ("norbornene", "bicyclo[2.2.1]hept-2-ene"),
    ("norbornadiene", "bicyclo[2.2.1]hepta-2,5-diene"),
    ("norbornane", "bicyclo[2.2.1]heptane"),
    ("cyclooctatetraene", "cycloocta-1,3,5,7-tetraene"),
    ("indene", "1h-indene"),
    ("pyrogallol", "benzene-1,2,3-triol"),
    ("phloroglucinol", "benzene-1,3,5-triol"),
    ("guaiacol", "2-methoxyphenol"),
    ("veratrole", "1,2-dimethoxybenzene"),
    ("thioanisole", "(methylsulfanyl)benzene"),
    ("furfural", "furan-2-carbaldehyde"),
    ("glyoxal", "ethanedial"),
    ("methylglyoxal", "2-oxopropanal"),
    ("dimedone", "5,5-dimethylcyclohexane-1,3-dione"),
    ("meldrum′s acid", "2,2-dimethyl-1,3-dioxane-4,6-dione"),
    ("barbituric acid", "1,3-diazinane-2,4,6-trione"),
    ("cyanuric chloride", "2,4,6-trichloro-1,3,5-triazine"),
    ("cyanuric acid", "1,3,5-triazinane-2,4,6-trione"),
    ("glutaric anhydride", "oxane-2,6-dione"),
    ("caprolactone", "oxepan-2-one"),
    ("ε-caprolactone", "oxepan-2-one"),
    ("n-methylpyrrolidone", "1-methylpyrrolidin-2-one"),
    ("quinuclidine", "1-azabicyclo[2.2.2]octane"),
    ("dioxane", "1,4-dioxane"),
    ("diglyme", "1-methoxy-2-(2-methoxyethoxy)ethane"),
    ("glyme", "1,2-dimethoxyethane"),
    ("trimethyl orthoformate", "trimethoxymethane"),
    ("triethyl orthoformate", "(diethoxymethoxy)ethane"),
    ("trimethyl orthoacetate", "1,1,1-trimethoxyethane"),
    ("triethyl orthoacetate", "1,1,1-triethoxyethane"),
    ("ethylene carbonate", "1,3-dioxolan-2-one"),
    ("propylene carbonate", "4-methyl-1,3-dioxolan-2-one"),
    ("tetraethyl orthosilicate", "tetraethoxysilane"),
    ("tetramethyl orthosilicate", "tetramethoxysilane"),
    ("hexamethyldisilazane", "1,1,1-trimethyl-n-(trimethylsilyl)silanamine"),
    ("lda", "lithium di(propan-2-yl)azanide"),
    ("lihmds", "lithium bis(trimethylsilyl)azanide"),
    ("nahmds", "sodium bis(trimethylsilyl)azanide"),
    ("khmds", "potassium bis(trimethylsilyl)azanide"),
    ("litmp", "lithium 2,2,6,6-tetramethylpiperidin-1-ide"),
    ("hexamethylphosphoramide", "hexamethylphosphoric triamide"),
    ("carbonyldiimidazole", "di(1h-imidazol-1-yl)methanone"),
    ("azobisisobutyronitrile", "2,2′-(diazene-1,2-diyl)bis(2-methylpropanenitrile)"),
    ("cumene hydroperoxide", "(2-hydroperoxypropan-2-yl)benzene"),
    ("peracetic acid", "ethaneperoxoic acid"),
    ("pinacolborane", "4,4,5,5-tetramethyl-1,3,2-dioxaborolane"),
    ("bis(pinacolato)diboron", "4,4,4′,4′,5,5,5′,5′-octamethyl-2,2′-bi(1,3,2-dioxaborolane)"),
    ("catecholborane", "2h-1,3,2-benzodioxaborole"),
    ("phosphorus oxychloride", "phosphoryl trichloride"),
    ("α-methylstyrene", "(prop-1-en-2-yl)benzene"),
    ("alpha-methylstyrene", "(prop-1-en-2-yl)benzene"),
    ("mandelic acid", "hydroxy(phenyl)acetic acid"),
    ("anthranilic acid", "2-aminobenzoic acid"),
    ("sulfanilic acid", "4-aminobenzenesulfonic acid"),
    ("propiolic acid", "prop-2-ynoic acid"),
    ("thioacetic acid", "ethanethioic acid"),
    ("thiobenzoic acid", "benzenecarbothioic acid"),
    ("propylene glycol", "propane-1,2-diol"),
    ("neopentyl glycol", "2,2-dimethylpropane-1,3-diol"),
    ("pinacol", "2,3-dimethylbutane-2,3-diol"),
    ("diethylene glycol", "2,2′-oxydi(ethan-1-ol)"),
    ("triethylene glycol", "2,2′-[ethane-1,2-diylbis(oxy)]di(ethan-1-ol)"),
    ("hydrazobenzene", "1,2-diphenylhydrazine"),
    ("tetracyanoethylene", "ethene-1,1,2,2-tetracarbonitrile"),
    ("diethanolamine", "2,2′-azanediyldi(ethan-1-ol)"),
    ("triethanolamine", "2,2′,2″-nitrilotri(ethan-1-ol)"),
    ("propiolamide", "prop-2-ynamide"),
    ("phenylglyoxal", "oxo(phenyl)acetaldehyde"),
    ("acenaphthenequinone", "acenaphthylene-1,2-dione"),
    ("cysteamine", "2-aminoethane-1-thiol"),
    ("cystamine", "2,2′-disulfanediyldi(ethan-1-amine)"),
    ("putrescine", "butane-1,4-diamine"),
    ("cadaverine", "pentane-1,5-diamine"),
    ("spermidine", "n1-(3-aminopropyl)butane-1,4-diamine"),
    ("spermine", "n1,n4-bis(3-aminopropyl)butane-1,4-diamine"),
    ("tyramine", "4-(2-aminoethyl)phenol"),
    ("tryptamine", "2-(1h-indol-3-yl)ethan-1-amine"),
    ("homoveratrylamine", "2-(3,4-dimethoxyphenyl)ethan-1-amine"),
    ("cyanoacetylene", "prop-2-ynenitrile"),
];

/// The name the reader knows for a whole name in common use: "methylene chloride",
/// "norbornene", "pinacol".
pub(crate) fn known(s: &str) -> Option<&'static str> {
    NAMES.iter().find(|(n, _)| *n == s).map(|(_, k)| *k)
}

/// "diethyl phosphite" → "diethyl phosphonate" (the compound of that name has its hydrogen
/// atom on phosphorus), "…sulfonohydrazide" → "(…sulfonyl)hydrazine", "naphthalen-1-ylacetate"
/// → "(naphthalen-1-yl)acetate".
fn other_forms(s: &str) -> String {
    let mut s = s.to_string();
    // "1,3-dichloroacetone", "1,3-bis(diphenylphosphoryl)acetone": acetone with groups on it.
    if let Some(h) = s.strip_suffix("acetone").filter(|h| h.starts_with(|c: char| c.is_ascii_digit()) && h.ends_with([')', ']', 'o', 'y', 'l'])) {
        return format!("{h}propan-2-one");
    }
    for (a, b) in [("hydrazinocarbonyl", "hydrazinecarbonyl"), ("methylammonio", "methylazaniumyl"), ("ethylammonio", "ethylazaniumyl"), ("carbonochloridoyl", "chlorocarbonyl")] {
        s = s.replace(a, b);
    }
    // "2,2′-dimethylbiphenyl-3,3′-diol": the assembly by its full name.
    if let Some(k) = s.find("biphenyl-").filter(|&k| !s[..k].ends_with(',') && !s[..k].ends_with("1′-")) {
        let r = &s[k + 9..];
        let locs = &r[..r.len() - r.trim_start_matches(|c: char| c.is_ascii_digit() || matches!(c, ',' | '′')).len()];
        if locs.contains(',') && locs.contains('′') && r[locs.len()..].starts_with('-') {
            s = format!("{}[1,1′-biphenyl]{}", s[..k].trim_end_matches('-'), &s[k + 8..]);
        }
    }
    // "N-(2-nitrophenyl)-4-aminobutyl": the group on the nitrogen atom of the amino group.
    if let Some(r) = s.strip_prefix("n-(") {
        let close = level_end(r, 0);
        if let Some(t) = r.get(close..).and_then(|t| t.strip_prefix(")-")) {
            let d = &t[..t.len() - t.trim_start_matches(|c: char| c.is_ascii_digit()).len()];
            if let Some(chain) = t[d.len()..].strip_prefix("-amino").filter(|c| !d.is_empty() && ["ethyl", "propyl", "butyl", "pentyl", "hexyl"].iter().any(|w| c.starts_with(w))) {
                s = format!("{d}-[({})amino]{chain}", &r[..close]);
            }
        }
    }
    // "6-(bis(tert-butoxycarbonyl))amino-9h-purine" → "6-[bis(tert-butoxycarbonyl)amino]-…".
    if let Some(k) = s.find("))amino") {
        if let Some(o) = s[..k].rfind("(bis(").or_else(|| s[..k].rfind("(di(")).filter(|&o| level_end(&s, o + 1) == k + 1) {
            s = format!("{}[{}amino]{}", &s[..o], &s[o + 1..k + 1], &s[k + 7..]);
        }
    }
    // "3-(diphenylphosphino)-1-propylamine": the place of the amino group before the word.
    for (w, stem) in [("ethylamine", "ethan"), ("propylamine", "propan"), ("butylamine", "butan"), ("pentylamine", "pentan"), ("hexylamine", "hexan")] {
        let Some(h) = s.strip_suffix(w).and_then(|h| h.strip_suffix('-')) else { continue };
        let front = h.trim_end_matches(|c: char| c.is_ascii_digit());
        if front.len() < h.len() && front.ends_with('-') && front.len() > 3 && !front.starts_with("n-") && !front.starts_with("n,") {
            let loc = h[front.len()..].to_string();
            let front = front.trim_end_matches('-').to_string();
            s = format!("{front}{stem}-{loc}-amine");
            break;
        }
    }
    let ws: Vec<&str> = s.split(' ').collect();
    if let [groups, "phosphite"] = ws[..] {
        if groups.starts_with("di") || groups.starts_with("bis(") {
            s = format!("{groups} phosphonate");
        }
    }
    // "tosyl hydrazide", "benzoyl hydrazine": hydrazine with the acyl group on it.
    if let Some(head) = ["hydrazide", "hydrazine"].iter().find_map(|w| s.strip_suffix(w)).filter(|_| !s.contains("acid")) {
        let h = head.trim_end_matches(' ');
        let group = h.strip_suffix([')', ']']).unwrap_or(h);
        if ["oyl", "sulfonyl", "acetyl", "formyl", "tosyl", "mesyl", "nosyl"].iter().any(|e| group.ends_with(e)) && (h.len() < head.len() || s.ends_with("hydrazide")) {
            return format!("{h}hydrazine");
        }
    }
    if let Some(head) = s.strip_suffix("sulfonohydrazide") {
        let t = top_start(head);
        let run = &head[t..];
        if !run.is_empty() && !run.contains("n′") && !run.starts_with("n-") && !run.starts_with("n,") {
            s = format!("{}({run}sulfonyl)hydrazine", &head[..t]);
        }
    }
    for next in ["acetate", "acetic acid", "acetamide", "acetonitrile", "acetaldehyde", "methanol", "methanamine", "methanethiol"] {
        let pat = format!("yl{next}");
        let mut from = 0;
        while let Some(k) = s[from..].find(&pat).map(|k| k + from) {
            from = k + pat.len();
            // Before "yl": the locant of a ring's free valence, "-2-".
            let head = &s[..k];
            let Some(h) = head.strip_suffix('-') else { continue };
            let ring = h.trim_end_matches(|c: char| c.is_ascii_digit());
            let start = top_start(head);
            if ring.len() == h.len() || !ring.ends_with('-') || start >= k || s[start..k].starts_with('(') || s[from..].starts_with(|c: char| c.is_ascii_lowercase()) {
                continue;
            }
            // "n-indan-4-ylacetamide": the ring group on the nitrogen atom.
            let (lead, ring) = match s[start..k].strip_prefix("n-") {
                Some(r) if matches!(next, "acetamide" | "methanamine") => ("n-", r),
                Some(_) => continue,
                None => ("", &s[start..k]),
            };
            if ring.starts_with('(') {
                continue;
            }
            let new = format!("{lead}({ring}yl){next}");
            s = format!("{}{}{}", &s[..start], new, &s[k + pat.len()..]);
            from = start + new.len();
        }
    }
    s
}

/// "1h-[1,2,3]triazole" → "1h-1,2,3-triazole", "[1,3]dioxolan-4-yl" → "1,3-dioxolan-4-yl":
/// the locants of a ring's heteroatoms in square brackets, where the ring is no part of a
/// fusion name. "benzo[1,3]dioxole" → "benzo[d][1,3]dioxole": the benzo ring with the one
/// side it can be fused on.
fn bracket_locants(s: &str) -> String {
    const BENZO: &[(&str, char)] = &[
        ("[1,3]dioxol", 'd'),
        ("[1,3]dithiol", 'd'),
        ("[1,3]oxathiol", 'd'),
        ("[1,3]dioxin", 'd'),
        ("[1,4]dioxin", 'b'),
        ("[1,4]dithiin", 'b'),
        ("[1,4]oxazin", 'b'),
        ("[1,4]thiazin", 'b'),
        ("[1,4]oxathiin", 'b'),
        ("[1,2,5]thiadiazol", 'c'),
        ("[1,2,5]oxadiazol", 'c'),
        ("[1,2,5]selenadiazol", 'c'),
        ("[1,2,3]triazol", 'd'),
        ("[1,2,3]thiadiazol", 'd'),
    ];
    let mut s = s.to_string();
    let mut from = 0;
    while let Some(k) = s[from..].find("benzo[").map(|k| k + from) {
        from = k + 5;
        if s[..k].ends_with(|c: char| c.is_ascii_lowercase() || c == ']') {
            continue;
        }
        if let Some((_, side)) = BENZO.iter().find(|(r, _)| s[k + 5..].starts_with(r)) {
            s.insert_str(k + 5, &format!("[{side}]"));
            from = k + 8;
        }
    }
    let mut from = 0;
    while let Some(k) = s[from..].find('[').map(|k| k + from) {
        from = k + 1;
        let Some(close) = s[k..].find(']').map(|c| c + k) else { break };
        let inside = &s[k + 1..close];
        let locants = inside.contains(',') && inside.split(',').all(|x| !x.is_empty() && x.chars().all(|c| c.is_ascii_digit()));
        let before = k == 0 || s[..k].ends_with(['-', '(', ' ']);
        let after = &s[close + 1..];
        let run = after.len() - after.trim_start_matches(|c: char| c.is_ascii_lowercase()).len();
        // (Not the first component of a fusion name: "[1,2,4]triazolo[1,5-a]pyrimidine".)
        if !locants || !before || run < 4 || after[run..].starts_with('[') || after[..run].ends_with('o') {
            continue;
        }
        s = format!("{}{}-{}", &s[..k], inside, after);
        from = k;
    }
    s
}

/// "thien-2-yl" → "thiophen-2-yl", "naphth-1-yl", "pyrid-3-yl", "fur-2-yl": the short forms of
/// ring names before a locant.
fn short_rings(s: &str) -> String {
    let mut s = s.to_string();
    for (short, full) in [("phenanthr-", "phenanthren-"), ("naphth-", "naphthalen-"), ("anthr-", "anthracen-"), ("thien-", "thiophen-"), ("pyrimid-", "pyrimidin-"), ("pyrid-", "pyridin-"), ("isoquinol-", "isoquinolin-"), ("quinol-", "quinolin-"), ("fur-", "furan-")] {
        let mut from = 0;
        while let Some(k) = s[from..].find(short).map(|k| k + from) {
            let end = k + short.len();
            from = end;
            if s[end..].starts_with(|c: char| c.is_ascii_digit()) && !s[..k].ends_with("sul") && !(short.starts_with("quinol") && s[..k].ends_with("iso")) && !(short.starts_with("anthr") && s[..k].ends_with("phen")) {
                s = format!("{}{}{}", &s[..k], full, &s[end..]);
                from = k + full.len();
            }
        }
    }
    s
}

/// "pyridine-2-amine" → "pyridin-2-amine", "thiophene-2-yl" → "thiophen-2-yl": the "e" that
/// goes before the locant of a suffix that begins with a vowel. "phenylacetylene" →
/// "phenylethyne" and "…ethylene" → "…ethene", the two hydrocarbons as parents.
fn elided(s: &str) -> String {
    let mut s = s.to_string();
    let mut from = 0;
    while let Some(k) = s[from..].find("e-").map(|k| k + from) {
        from = k + 2;
        if k == 0 || !s.as_bytes()[k - 1].is_ascii_lowercase() {
            continue;
        }
        let rest = &s[k + 2..];
        let locs = rest.len() - rest.trim_start_matches(|c: char| c.is_ascii_digit() || c == ',' || c == '′').len();
        if locs == 0 || !rest[..locs].starts_with(|c: char| c.is_ascii_digit()) || !rest[locs..].starts_with('-') {
            continue;
        }
        let suffix = &rest[locs + 1..];
        if ["yl", "amine", "ol", "one", "al", "oate", "oic acid", "amide", "imine", "aminium", "olate", "thiol"].iter().any(|x| suffix.strip_prefix(x).is_some_and(|t| !t.starts_with(|c: char| c.is_ascii_lowercase()) || *x == "yl")) {
            s = format!("{}{}", &s[..k], &s[k + 1..]);
            from = k + 1;
        }
    }
    // The final "e" left out before "dione": "quinazolin-2,4(1h,3h)-dione".
    for suffix in ["-dione", "-trione", "-diamine", "-dicarboxylic acid", "-dicarboxylate", "-dicarbonitrile", "-dicarboxamide", "-diyl", "-dithione"] {
        let Some(k) = s.rfind(suffix) else { continue };
        let start = s[..k].rfind("in-").or_else(|| s[..k].rfind("ol-"));
        let Some(at) = start.map(|x| x + 2) else { continue };
        let locs = &s[at + 1..k];
        let list = locs.split('(').next().unwrap_or("");
        if locs.contains(',') && !list.is_empty() && list.chars().all(|c| c.is_ascii_digit() || matches!(c, ',' | '′')) && locs[list.len()..].chars().all(|c| c.is_ascii_digit() || matches!(c, ',' | '′' | 'h' | '(' | ')')) && at > 4 {
            s = format!("{}e{}", &s[..at], &s[at..]);
        }
    }
    for (old, new) in [("acetylene", "ethyne"), ("ethylene", "ethene")] {
        let Some(head) = s.strip_suffix(old) else { continue };
        let prefixed = head.ends_with(|c: char| c.is_ascii_lowercase() || c == ')' || c == ']');
        if prefixed && !head.ends_with('m') && !head.ends_with("poly") && !s.contains(' ') {
            s = format!("{head}{new}");
        }
    }
    s
}

/// "N,N′-dimethylethane-1,2-diamine" → "N1,N2-dimethylethane-1,2-diamine", "N,N-dimethyl-1,3-
/// propanediamine" → "N1,N1-dimethylpropane-1,3-diamine", "N,N′,N″-trimethyl-1,3,5-triazine-
/// 2,4,6-triamine": the nitrogen atoms of a di-, tri- or tetraamine by the locants of their
/// places, in the order of the primes. The second value says whether a letter locant changed.
fn amine_locants(s: &str) -> (String, bool) {
    let keep = || (s.to_string(), false);
    let low = s.to_ascii_lowercase();
    let Some((word, count)) = [("diamine", 2usize), ("triamine", 3), ("tetraamine", 4), ("tetramine", 4)].into_iter().find(|(w, _)| low.ends_with(w)) else { return keep() };
    let head = &s[..s.len() - word.len()];
    let head_low = &low[..head.len()];
    let digits = |t: &str| t.split(',').count() == count && t.split(',').all(|x| !x.is_empty() && x.chars().all(|c| c.is_ascii_digit()));
    let trim = |h: &str| h.trim_end_matches(|c: char| c.is_ascii_digit() || c == ',').len();
    // "-1,2-" before the suffix, or "1,3-" before the name of the parent.
    let (stem, locs, moved) = if let Some(h) = head_low.strip_suffix('-') {
        let start = trim(h);
        if !digits(&h[start..]) || !h[..start].ends_with('-') {
            return keep();
        }
        (head[..start - 1].to_string(), h[start..].to_string(), false)
    } else {
        let letters = head_low.len() - head_low.trim_end_matches(|c: char| c.is_ascii_lowercase()).len();
        let Some(h) = head_low[..head_low.len() - letters].strip_suffix('-') else { return keep() };
        let start = trim(h);
        if !digits(&h[start..]) || letters < 4 || !(start == 0 || h[..start].ends_with('-')) {
            return keep();
        }
        (format!("{}{}", &head[..start], &head[head.len() - letters..]), h[start..].to_string(), true)
    };
    let places: Vec<&str> = locs.split(',').collect();
    // (Two amines on one atom have no locants to tell them apart.)
    if (1..places.len()).any(|i| places[..i].contains(&places[i])) {
        return keep();
    }
    // The letter locants outside enclosing marks.
    let t = top_start(&stem.to_ascii_lowercase());
    let cs: Vec<char> = stem[t..].chars().collect();
    let mut out = String::new();
    let mut depth = 0i32;
    let mut i = 0;
    let mut changed = false;
    while i < cs.len() {
        match cs[i] {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            _ => {}
        }
        let starts = i == 0 || matches!(cs[i - 1], '-' | ',');
        if depth == 0 && matches!(cs[i], 'n' | 'N') && starts {
            let mut j = i + 1;
            let mut primes = 0;
            while let Some(n) = cs.get(j).and_then(|c| match c {
                '′' | '\'' | '’' => Some(1),
                '″' => Some(2),
                '‴' => Some(3),
                _ => None,
            }) {
                primes += n;
                j += 1;
            }
            if matches!(cs.get(j), Some(',') | Some('-')) {
                let Some(place) = places.get(primes) else { return keep() };
                out.push(cs[i]);
                out.push_str(place);
                i = j;
                changed = true;
                continue;
            }
        }
        out.push(cs[i]);
        i += 1;
    }
    if !changed && !moved {
        return keep();
    }
    (format!("{}{out}-{locs}-{word}", &stem[..t]), changed)
}

fn diamine_locants(s: &str) -> String {
    amine_locants(s).0
}

/// What follows "phosphino" or "phosphanyl" in a longer word of its own: "phosphinoyl",
/// "phosphinothioate", "phosphinous", "phosphanylidene", and the rings "phosphinoline" and
/// "phosphinolizine".
const NOT_PHOSPHINO: &[&str] = &["yl", "thio", "dithio", "seleno", "telluro", "us", "ic", "imid", "hydraz", "perox", "amid", "idene", "idyne", "lin", "liz"];

/// "4-(diphenylphosphinomethyl)pyridine" → "4-((diphenylphosphino)methyl)pyridine": the groups
/// written before "phosphino" are those on its phosphorus atom, in a name as it was written.
fn phosphino_groups(name: &str) -> Option<String> {
    let mut out = name.to_string();
    let mut changed = false;
    for word in ["phosphino", "phosphanyl"] {
        let mut from = 0;
        loop {
            let low = out.to_ascii_lowercase();
            let Some(k) = low[from..].find(word).map(|k| k + from) else { break };
            let end = k + word.len();
            from = end;
            // Part of a longer group, and not one of its own endings ("phosphinoyl").
            let after = &low[end..];
            if !after.starts_with(|c: char| c.is_ascii_lowercase()) || NOT_PHOSPHINO.iter().any(|t| after.starts_with(t)) {
                continue;
            }
            let letters = low[..k].len() - low[..k].trim_end_matches(|c: char| c.is_ascii_lowercase()).len();
            if letters == 0 || !low[..k].ends_with("yl") {
                continue;
            }
            let mut start = k - letters;
            for lead in ["tert-", "sec-"] {
                if low[..start].ends_with(lead) {
                    start -= lead.len();
                    if low[..start].ends_with("di-") && !low[..start - 3].ends_with(|c: char| c.is_ascii_lowercase()) {
                        start -= 3;
                    }
                }
            }
            let before = low[..start].chars().next_back();
            let begins = before.is_none_or(|c| matches!(c, ' ' | '(' | '[' | '{')) || (before == Some('-') && start >= 2 && low.as_bytes()[start - 2].is_ascii_alphanumeric());
            if !begins {
                continue;
            }
            out = format!("{}({}){}", &out[..start], &out[start..end], &out[end..]);
            from = end + 2;
            changed = true;
        }
    }
    changed.then_some(out)
}

/// The letter locants of a di- or triamine as the locants of its nitrogen atoms, in a name
/// as it was written: "N,N′-diphenylbenzene-1,4-diamine" → "N1,N4-diphenylbenzene-1,4-diamine".
fn amine_letters(name: &str) -> Option<String> {
    let t = name.trim();
    match amine_locants(t) {
        (new, true) => Some(new),
        _ => None,
    }
}

/// "propane-1,2-diyl di[(2e)-but-2-enoate]": the acid's own marks after "di", "tri", "tetra",
/// which the reader knows after "bis", "tris", "tetrakis".
fn many_acids(s: &str) -> String {
    let Some((front, last)) = s.rsplit_once(' ').filter(|x| !x.0.is_empty()) else {
        return s.to_string();
    };
    // (The acid's name may hold a space of its own no more than these marks may.)
    let new = [("di", "bis"), ("tri", "tris"), ("tetra", "tetrakis")].iter().find_map(|(a, b)| {
        let rest = last.strip_prefix(a).filter(|r| r.starts_with(['(', '[', '{']))?;
        rest.trim_end_matches([')', ']', '}']).ends_with("ate").then(|| format!("{front} {b}{rest}"))
    });
    new.unwrap_or_else(|| s.to_string())
}

/// Older words for the middle piece between two like parts, and what they are now.
const MIDDLES: &[(&str, &str)] = &[
    ("1-methylethylidene", "propane-2,2-diyl"),
    ("isopropylidene", "propane-2,2-diyl"),
    ("propan-2-ylidene", "propane-2,2-diyl"),
    ("ethenylidene", "ethene-1,1-diyl"),
    ("vinylidene", "ethene-1,1-diyl"),
    ("ethylidene", "ethane-1,1-diyl"),
    ("propylidene", "propane-1,1-diyl"),
    ("butylidene", "butane-1,1-diyl"),
    ("cyclopropylidene", "cyclopropane-1,1-diyl"),
    ("cyclobutylidene", "cyclobutane-1,1-diyl"),
    ("cyclopentylidene", "cyclopentane-1,1-diyl"),
    ("cyclohexylidene", "cyclohexane-1,1-diyl"),
    ("3,3,5-trimethylcyclohexylidene", "3,3,5-trimethylcyclohexane-1,1-diyl"),
    ("1-methylpropylidene", "butane-2,2-diyl"),
    ("1-ethylpropylidene", "pentane-3,3-diyl"),
    ("1,3-dimethylbutylidene", "4-methylpentane-2,2-diyl"),
    ("2-ethylhexylidene", "2-ethylhexane-1,1-diyl"),
    ("9-fluorenylidene", "9h-fluorene-9,9-diyl"),
    ("9h-fluoren-9-ylidene", "9h-fluorene-9,9-diyl"),
    ("benzylidene", "phenylmethylene"),
    ("vinylene", "ethene-1,2-diyl"),
    ("ethenylene", "ethene-1,2-diyl"),
];

/// A multiplicative name behind its locants with such a middle piece in today's words: "(1-methyl-
/// ethylidene)bis[…]" is "(propane-2,2-diyl)bis[…]", and "(1,3-dihydro-2H-inden-2-ylidene)bis…"
/// is "(1,3-dihydro-2H-indene-2,2-diyl)bis…".
pub(crate) fn older_middle(rest: &str) -> Option<String> {
    let units = |after: &str| after.strip_prefix("bis").is_some_and(|a| a.starts_with(['(', '[', '{']));
    let word = MIDDLES.iter().find_map(|(w, diyl)| {
        let after = rest.strip_prefix(w).or_else(|| rest.strip_prefix('(')?.strip_prefix(w)?.strip_prefix(')'));
        after.filter(|a| units(a)).map(|a| format!("({diyl}){a}"))
    });
    word.or_else(|| {
        let (inside, after) = rest.strip_prefix('(')?.split_once("-ylidene)")?;
        let (stem, place) = inside.rsplit_once('-')?;
        let ring = stem.ends_with(|c: char| c.is_ascii_lowercase()) && !stem.contains(['(', ')']) && !place.is_empty() && place.bytes().all(|b| b.is_ascii_digit());
        (ring && units(after)).then(|| format!("({stem}e-{place},{place}-diyl){after}"))
    })
}

/// The middle piece between two like parts under its older word, one atom or two that hold them
/// both: "4,4'-isopropylidenediphenol", "4,4'-(1-methylethylidene)bisphenol",
/// "1,1'-ethenylidenebisbenzene", "4,4'-vinylenedipyridine".
fn ylidene_centres(s: &str) -> String {
    // Two locants, the second one primed: "4,4'-", "2,2′-".
    let digits = |t: &str| !t.is_empty() && t.len() < 3 && t.bytes().all(|c| c.is_ascii_digit());
    let Some((locants, rest)) = s.split_once('-') else { return s.to_string() };
    let two = locants.split_once(',').is_some_and(|(a, b)| digits(a) && b.strip_suffix(['\'', '′']).is_some_and(digits));
    if !two {
        return s.to_string();
    }
    let (open, body) = rest.strip_prefix('(').map_or((false, rest), |r| (true, r));
    let found = MIDDLES.iter().find_map(|(w, diyl)| {
        let after = body.strip_prefix(w)?;
        let after = if open { after.strip_prefix(')')? } else { after };
        let part = after.strip_prefix("bis").or_else(|| after.strip_prefix("di"))?;
        // (Not "-dioxy", "-dithio", "-diamino", which are pieces of the middle themselves.)
        let part = part.strip_prefix('(').and_then(|p| p.strip_suffix(')')).filter(|p| !p.contains(['(', ')'])).unwrap_or(part);
        let starts = part.starts_with(|c: char| c.is_ascii_alphabetic() || matches!(c, '[' | '(') || c.is_ascii_digit()) || part.starts_with("n,n");
        (starts && !["oxy", "thio", "amino", "imino", "nitrilo", "azanediyl", "sulf", "carbonyl"].iter().any(|x| part.starts_with(x))).then(|| format!("{locants}-({diyl})bis({part})"))
    });
    found.unwrap_or_else(|| s.to_string())
}

/// "propane-1,1-diyldibenzene" → "1,1-diphenylpropane", "(3-phenylprop-2-yne-1,1-diyl)dibenzene"
/// → "1,1-diphenyl-3-phenylprop-2-yne", "spiro[3.3]heptane-2,2-diyldimethanol" → "(spiro[3.3]
/// heptane-2,2-diyl)dimethanol": a multiplicative name without the locants of its units or the
/// enclosing marks of its centre.
fn diyl_centres(s: &str) -> String {
    let keep = || s.to_string();
    let mut depth = 0i32;
    let spaced = s.chars().any(|c| {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            _ => {}
        }
        c == ' ' && depth == 0
    });
    if spaced && !s.ends_with(" acid") {
        return keep();
    }
    let lead = ["(e)-", "(z)-"].iter().find(|l| s.starts_with(**l)).map_or(0, |l| l.len());
    let body = &s[lead..];
    // "1,1′-" before an enclosed centre.
    let body = match body.find('(') {
        Some(p) if p > 0 && body[..p].ends_with('-') && body[..p - 1].split(',').all(|l| l.trim_end_matches(['′', '\'', '″', '‴']) == "1") => &body[p..],
        _ => body,
    };
    let enclosed = body.starts_with('(');
    let (centre, rest) = if enclosed {
        let mut depth = 0i32;
        let Some(j) = body.char_indices().find_map(|(i, c)| {
            match c {
                '(' | '[' | '{' => depth += 1,
                ')' | ']' | '}' => depth -= 1,
                _ => {}
            }
            (depth == 0).then_some(i)
        }) else { return keep() };
        (&body[1..j], &body[j + 1..])
    } else {
        let Some(k) = ["tetrayl", "triyl", "diyl"].iter().filter_map(|y| body.find(y).map(|k| k + y.len())).min() else { return keep() };
        (&body[..k], &body[k..])
    };
    let Some((n, yl)) = [(4usize, "tetrayl"), (3, "triyl"), (2, "diyl")].into_iter().find(|(_, y)| centre.ends_with(y)) else { return keep() };
    let Some(h) = centre[..centre.len() - yl.len()].strip_suffix('-') else { return keep() };
    let start = h.len() - (h.len() - h.trim_end_matches(|c: char| c.is_ascii_digit() || c == ',').len());
    let locs = &h[start..];
    let balanced = centre.chars().fold(0i32, |d, c| d + matches!(c, '(' | '[' | '{') as i32 - matches!(c, ')' | ']' | '}') as i32) == 0;
    if locs.split(',').count() != n || start == 0 || !h[..start].ends_with('-') || !balanced {
        return keep();
    }
    let parent = &h[..start - 1];
    let mult = ["", "", "di", "tri", "tetra"][n];
    if rest == format!("{mult}benzene") {
        let sep = if parent.starts_with(|c: char| c.is_ascii_digit() || "([{".contains(c)) { "-" } else { "" };
        return format!("{}{locs}-{mult}phenyl{sep}{parent}", &s[..lead]);
    }
    let multiplied = ["bis", "tris", "tetrakis", "di", "tri", "tetra"].iter().any(|m| rest.strip_prefix(m).is_some_and(|t| t.starts_with(|c: char| c.is_ascii_lowercase() || c == '(')));
    if enclosed || !multiplied {
        return keep();
    }
    let rest = match ["bis", "tris", "tetrakis"].iter().find(|m| rest.starts_with(**m) && !rest[m.len()..].starts_with('(')) {
        Some(m) => format!("{m}({})", &rest[m.len()..]),
        None => rest.to_string(),
    };
    format!("{}({centre}){rest}", &s[..lead])
}

/// "4-nitrostilbene", "4,4′-difluorobenzophenone", "4-aminoazobenzene", "4′-methoxychalcone":
/// two benzene rings and what joins them, the groups with primed locants on the second ring.
fn two_rings(s: &str) -> String {
    for word in ["stilbene", "benzophenone", "azobenzene", "dihydrochalcone", "chalcone"] {
        let Some(k) = s.find(word) else { continue };
        let tail = &s[k + word.len()..];
        if !(tail.is_empty() || tail.starts_with([' ', ')', ']'])) || s[..k].ends_with("hydro") || s[..k].ends_with("thio") {
            continue;
        }
        let start = top_start(&s[..k]);
        let prefixes = s[start..k].trim_end_matches('-');
        let Some((plain, primed)) = crate::readfix::split_primed(prefixes) else { continue };
        let ring = |list: &[(Vec<usize>, String)]| if list.is_empty() { "phenyl".to_string() } else { format!("({}phenyl)", crate::readfix::join_prefixes(list)) };
        let new = match word {
            "stilbene" => {
                let mut a = plain.clone();
                a.push((vec![1], format!("[2-{}ethenyl]", ring(&primed))));
                format!("{}benzene", crate::readfix::join_prefixes(&a))
            }
            "benzophenone" => format!("{}{}methanone", ring(&plain).replacen("phenyl", "(phenyl)", plain.is_empty() as usize), ring(&primed).replacen("phenyl", "(phenyl)", primed.is_empty() as usize)),
            "azobenzene" => format!("1-{}-2-{}diazene", ring(&plain), ring(&primed)),
            "dihydrochalcone" => format!("1-{}-3-{}propan-1-one", ring(&primed), ring(&plain)),
            // (Its double bond is E, the name says so by itself: P-64.2.1.1.)
            _ => format!("(2E)-1-{}-3-{}prop-2-en-1-one", ring(&primed), ring(&plain)),
        };
        return format!("{}{new}{tail}", &s[..start]);
    }
    s.to_string()
}

/// "lithium diisopropylamide" → "lithium diisopropylazanide", "magnesium bis(dimethylamide)" →
/// "magnesium bis(dimethylazanide)": the amide of a metal named after the groups on its
/// nitrogen atom.
fn metal_amides(s: &str) -> String {
    let after = |metals: &[&str]| metals.iter().find_map(|m| s.strip_prefix(m));
    let on_nitrogen = |head: &str| head.ends_with("yl") || head.ends_with(')');
    if after(&["lithium ", "sodium ", "potassium ", "caesium ", "cesium "]).is_some()
        && let Some(head) = s.strip_suffix("amide").filter(|h| on_nitrogen(h))
    {
        return format!("{head}azanide");
    }
    if let Some(rest) = after(&["magnesium ", "calcium ", "strontium ", "barium ", "zinc "])
        && (rest.starts_with("bis(") && s.ends_with(')') || rest.starts_with("bis[") && s.ends_with(']'))
        && let Some(head) = s[..s.len() - 1].strip_suffix("amide").filter(|h| on_nitrogen(h))
    {
        return format!("{head}azanide{}", &s[s.len() - 1..]);
    }
    s.to_string()
}

/// "… hydrochloride salt" → "… hydrochloride", "… HCl salt", "… TFA salt" → "… trifluoroacetate",
/// "benzoic acid sodium salt" → "sodium benzoate": a salt named with the word "salt", in a
/// name as it was written.
pub(crate) fn salt_words(name: &str) -> Option<String> {
    let t = name.trim();
    let low = t.to_lowercase();
    if low.len() != t.len() {
        return None;
    }
    let said = low.ends_with(" salt");
    let head = low.strip_suffix(" salt").unwrap_or(&low);
    if said && ["hydrochloride", "hydrobromide", "hydroiodide"].iter().any(|a| head.ends_with(a)) {
        return Some(t[..head.len()].to_string());
    }
    // "piperazine 2HCl", "pyridine·HCl", "… TFA salt": the acid by its formula or its letters,
    // how many of it before that, and something between it and the name.
    let between = |c: char| matches!(c, ' ' | '·' | '•' | '∙' | '⋅' | '*');
    for (short, word) in [("hcl", "hydrochloride"), ("hbr", "hydrobromide"), ("tfa", "trifluoroacetate"), ("trifluoroacetic acid", "trifluoroacetate")] {
        let Some(h) = head.strip_suffix(short).filter(|_| said || short.len() == 3) else { continue };
        let number = h.trim_end_matches(' ');
        let (base, k) = match number.strip_suffix(['2', '3', '4']).filter(|b| b.ends_with(between)) {
            Some(b) => (b, number.as_bytes()[number.len() - 1] - b'0'),
            None => (h, 1),
        };
        let bare = base.trim_end_matches(between);
        if bare.is_empty() || bare.len() == base.len() {
            continue;
        }
        let acid = match (k, word) {
            (1, w) => w.to_string(),
            (2, "trifluoroacetate") => "bis(trifluoroacetate)".to_string(),
            (3, "trifluoroacetate") => "tris(trifluoroacetate)".to_string(),
            (k, w) => format!("{}{w}", ["", "", "di", "tri", "tetra"][k as usize]),
        };
        return Some(format!("{} {acid}", &t[..bare.len()]));
    }
    // "benzylamine trifluoroacetate": the salts' reader knows an amine by its systematic name.
    if let Some(h) = low.strip_suffix(" trifluoroacetate") {
        let d = crate::names::name_to_structure(&t[..h.len()]).filter(|d| d.fragments().len() == 1 && d.atoms.iter().any(|a| a.el == 7))?;
        let own = crate::names::structure_names(&d).0?;
        return (!own.eq_ignore_ascii_case(h)).then(|| format!("{own} trifluoroacetate"));
    }
    if !said {
        return None;
    }
    // "… acid disodium salt": the cation before the name of the anion.
    let (acid, cation) = head.rsplit_once(' ')?;
    let metal = ["sodium", "potassium", "lithium", "caesium", "cesium", "ammonium"].iter().find(|m| cation.ends_with(**m))?;
    if !matches!(&cation[..cation.len() - metal.len()], "" | "mono" | "di" | "tri" | "tetra") {
        return None;
    }
    let cation = cation.strip_prefix("mono").unwrap_or(cation);
    // "diphenyl phosphate sodium salt": the anion's own name is there already.
    if acid.ends_with("ate") {
        return Some(format!("{cation} {}", &t[..acid.len()]));
    }
    let stem = acid.strip_suffix("ic acid")?;
    Some(format!("{cation} {}ate", &t[..stem.len()]))
}

/// Words that carry a configuration, in a name as it was written (capitals kept, so that the
/// descriptors are read with the rest): "geranyl acetate" → "[(2E)-3,7-dimethylocta-2,6-dien-
/// 1-yl] acetate", "trans-stilbene" → "(E)-stilbene".
pub(crate) fn configured(name: &str) -> Option<String> {
    const WORDS: &[(&str, &str)] = &[
        ("geranyl", "[(2E)-3,7-dimethylocta-2,6-dien-1-yl]"),
        ("neryl", "[(2Z)-3,7-dimethylocta-2,6-dien-1-yl]"),
        ("farnesyl", "[(2E,6E)-3,7,11-trimethyldodeca-2,6,10-trien-1-yl]"),
        ("oleyl", "[(9Z)-octadec-9-en-1-yl]"),
        ("oleoyl", "[(9Z)-octadec-9-enoyl]"),
        ("tiglic acid", "(2E)-2-methylbut-2-enoic acid"),
        ("angelic acid", "(2Z)-2-methylbut-2-enoic acid"),
        ("tiglate", "(2E)-2-methylbut-2-enoate"),
        ("angelate", "(2Z)-2-methylbut-2-enoate"),
        ("tigloyl", "[(2E)-2-methylbut-2-enoyl]"),
        ("angeloyl", "[(2Z)-2-methylbut-2-enoyl]"),
        ("fumaryl chloride", "(2E)-but-2-enedioyl dichloride"),
        ("fumaroyl chloride", "(2E)-but-2-enedioyl dichloride"),
    ];
    if let Some(new) = diamide(name).filter(|n| n.starts_with("(2")) {
        return Some(new);
    }
    let mut out = name.trim().to_string();
    // "diethylmaleate", with the configuration the acid's name states.
    if let Some(two) = crate::readmarks::one_word_ester(&out.to_ascii_lowercase()).filter(|n| n.ends_with("maleate") || n.ends_with("fumarate")) {
        return Some(two.replace("maleate", "(2Z)-but-2-enedioate").replace("fumarate", "(2E)-but-2-enedioate"));
    }
    for (word, new) in WORDS {
        let mut from = 0;
        loop {
            let low = out.to_ascii_lowercase();
            let Some(k) = low[from..].find(word).map(|k| k + from) else { break };
            let end = k + word.len();
            from = end;
            // "dioleyl": two of the group.
            let multiplied = new.starts_with('[').then(|| [("di", "bis"), ("tri", "tris")].into_iter().find(|(m, _)| low[..k].strip_suffix(m).is_some_and(|h| !h.ends_with(|c: char| c.is_ascii_alphabetic())))).flatten();
            if let Some((m, many)) = multiplied {
                out = format!("{}{many}{}{}", &out[..k - m.len()], new, &out[end..]);
                from = k - m.len() + many.len() + new.len();
                continue;
            }
            if low[..k].ends_with(|c: char| c.is_ascii_alphabetic()) || low[end..].starts_with(|c: char| c.is_ascii_alphabetic()) && !new.ends_with(']') {
                continue;
            }
            out = format!("{}{}{}", &out[..k], new, &out[end..]);
            from = k + new.len();
        }
    }
    let low = out.to_ascii_lowercase();
    if ["stilbene", "chalcone", "azobenzene"].iter().any(|w| low.ends_with(w)) {
        for (lead, d) in [("trans-", "(E)-"), ("cis-", "(Z)-")] {
            if low.starts_with(lead) {
                out = format!("{d}{}", &out[lead.len()..]);
            }
        }
    }
    (out != name.trim()).then_some(out)
}

/// Whether the common elements of a structure put together from pieces have no more bonds
/// than they can have.
fn sound(d: &Doc) -> bool {
    (0..d.atoms.len()).all(|a| {
        let bonds: u32 = d.neighbors(a).iter().filter_map(|&n| d.find_bond(a, n)).map(|k| d.bonds[k].order as u32).sum();
        let most = match (d.atoms[a].el, d.atoms[a].charge) {
            (6, 0) => 4,
            (7, 0) | (5, 0) => 3,
            (8, 0) => 2,
            (9, 0) | (17, 0) | (35, 0) => 1,
            _ => return true,
        };
        bonds <= most
    })
}

/// The components of a fusion name as the reader knows them: "furo[3,2-g]chromene" →
/// "furo[3,2-g][1]benzopyran", "naphtho[2,1-d]thiazole" → "…[1,3]thiazole", "benz[de]…" →
/// "benzo[de]…", "[1,4]-thiazine" → "[1,4]thiazine".
fn fusion_words(s: &str) -> String {
    let inside = |s: &str, close: usize| -> Option<(usize, bool, bool)> {
        // The bracket that ends at `close`: where it opens, whether it holds locants alone,
        // and whether it is a fusion descriptor.
        let open = s[..close].rfind('[')?;
        let t = &s[open + 1..close];
        let locants = !t.is_empty() && t.chars().all(|c| c.is_ascii_digit() || c == ',');
        // (Not the end of a group, "[2,5-dimethyl-1-phenylpyrrol-3-yl]thiazole".)
        let letters = t.split(':').all(|d| !d.split('-').rev().skip(1).any(|x| x.contains(|c: char| c.is_ascii_alphabetic())) && !d.ends_with("yl"))
            && t.rsplit('-').next().is_some_and(|l| !l.is_empty() && l.chars().all(|c| c.is_ascii_lowercase() || matches!(c, ',' | '\'' | '′')));
        let host = t.contains(':') || locants && t.contains(',');
        Some((open, locants, letters || host && !locants))
    };
    if !s.contains('[') {
        return s.to_string();
    }
    let mut s = s.to_string();
    // "(1,3)-dithiolo[…", "1,2,3-triazolo[…": the locants of a component in square brackets.
    for (w, count) in [("triazolo[", 3), ("thiadiazolo[", 3), ("oxadiazolo[", 3), ("selenadiazolo[", 3), ("triazino[", 3), ("dioxolo[", 2), ("dithiolo[", 2), ("oxathiolo[", 2), ("dioxino[", 2), ("dithiino[", 2), ("oxazino[", 2), ("thiazino[", 2), ("thiazolo[", 2), ("oxazolo[", 2)] {
        let mut from = 0;
        while let Some(k) = s[from..].find(w).map(|k| k + from) {
            from = k + w.len();
            let head = s[..k].trim_end_matches('-');
            let round = head.ends_with(')');
            let body = head.strip_suffix(')').unwrap_or(head);
            if !round && head.len() == k {
                continue;
            }
            let start = body.char_indices().rev().find(|x| !x.1.is_ascii_digit() && x.1 != ',').map_or(0, |x| x.0 + x.1.len_utf8());
            let locs = &body[start..];
            let opened = body[..start].ends_with('(');
            if round != opened || locs.split(',').filter(|x| !x.is_empty()).count() != count {
                continue;
            }
            // (Bare, it stands at the start of the parent: "1h-1,2,3-triazolo[4,5-d]…".)
            let start = if opened { start - 1 } else { start };
            if !opened && !(s[..start].is_empty() || s[..start].ends_with(['-', '(', '[', '{', ' '])) {
                continue;
            }
            s = format!("{}[{}]{}", &s[..start], locs.to_string(), &s[k..]);
            from = s[start..].find(w).map_or(s.len(), |x| start + x + w.len());
        }
    }
    // "pyrrolo-[2,3-b]pyridine", "quino[3,2-b]benzo-[1,4]thiazine", "quino[3,2-b]-benzo[1,4]…".
    for w in ["pyrrolo", "imidazo", "pyrazolo", "triazolo", "thiazolo", "oxazolo", "benzo", "thieno", "furo", "pyrido", "pyrimido", "indolo", "quino", "naphtho", "pyrano"] {
        let pat = format!("{w}-[");
        let mut from = 0;
        while let Some(k) = s[from..].find(&pat).map(|k| k + from) {
            from = k + pat.len();
            let Some(close) = s[from..].find(']').map(|c| c + from) else { break };
            if inside(&s, close).is_some_and(|x| x.2 || x.1 && s[from..close].contains(',')) {
                s.remove(k + w.len());
                from -= 1;
            }
        }
    }
    s = s.replace("]-benzo[", "]benzo[").replace("](1,2,3)triazol", "][1,2,3]triazol");
    // "…[3,2-b]benzo[1,4]thiazine": the benzo heterocycle that is the base.
    let mut from = 0;
    while let Some(k) = s[from..].find("]benzo[").map(|k| k + from) {
        from = k + 7;
        let Some(close) = s[from..].find(']').map(|c| c + from) else { break };
        let locants = s[from..close].contains(',') && s[from..close].chars().all(|c| c.is_ascii_digit() || c == ',');
        let word: String = s[close + 1..].chars().take_while(|c| c.is_ascii_lowercase()).collect();
        if locants && inside(&s, k).is_some_and(|x| x.2) && ["ox", "thi", "az", "di", "selen"].iter().any(|h| word.starts_with(h)) && !s[close + 1 + word.len()..].starts_with('[') {
            let elide = if word.starts_with(['o', 'a']) { "benz" } else { "benzo" };
            s = format!("{}][{}]{}{}", &s[..k], &s[from..close].to_string(), elide, &s[close + 1..]);
        }
    }
    // "benzo[c]-1,2,5-thiadiazole".
    for (a, b) in [("]-1,2,5-thiadiazol", "][1,2,5]thiadiazol"), ("]-2,1,3-thiadiazol", "][1,2,5]thiadiazol"), ("]-1,2,3-triazol", "][1,2,3]triazol"), ("]-1,2,4-triazol", "][1,2,4]triazol"), ("]-1,2,3-thiadiazol", "][1,2,3]thiadiazol"), ("]-1,3-dioxol", "][1,3]dioxol"), ("]-1,4-dioxin", "][1,4]dioxin")] {
        let mut from = 0;
        while let Some(k) = s[from..].find(a).map(|k| k + from) {
            from = k + b.len();
            if inside(&s, k).is_some_and(|x| x.2 || !x.1) && !s[k + a.len()..].starts_with("yl") {
                s = format!("{}{}{}", &s[..k], b, &s[k + a.len()..]);
            }
        }
    }
    // "[2,4′-bipyridine]-3-carbonyl": an acyl group named on the whole assembly.
    if let Some(k) = s.find("pyridine]-") {
        let rest = &s[k + 10..];
        let d = rest.chars().take_while(|c| c.is_ascii_digit() || matches!(c, '\'' | '′')).map(|c| c.len_utf8()).sum::<usize>();
        if d > 0 && rest[d..].starts_with("-carbonyl") {
            s = format!("{}pyridin]-{}-ylcarbonyl{}", &s[..k], &rest[..d], &rest[d + 9..]);
        }
    }
    // The boron-dipyrromethenes, named with charges on nitrogen and boron.
    if s.contains("dipyrrolo[1,2-c:2′,1′-f][1,3,2]diazaborinin-4-ium-5-uide") || s.contains("dipyrrolo[1,2-c:2′,1′-f][1,3,2]diazaborinin-4-ium-5-uid-") {
        s = s.replace("diazaborinin-4-ium-5-uide", "diazaborinine").replace("diazaborinin-4-ium-5-uid-", "diazaborinin-").replace("dipyrrolo[1,2-c:2′", "4λ⁴,5λ⁴-dipyrrolo[1,2-c:2′");
    }
    s = s.replace("]cyclooctene", "][8]annulene").replace("]cycloheptene", "][7]annulene").replace("]cyclooctatetraene", "][8]annulene");
    // A hyphen between a bracket and the component it belongs to.
    const RINGS: &[&str] = &[
        "ox", "thi", "az", "di", "tri", "tetr", "pyr", "imidaz", "furo", "fura", "benz", "naphth", "quin", "isoquin", "indol", "isoindol", "inden", "indaz", "chrom", "isochrom", "cyclo", "isox", "isoth", "phos", "sil", "bor", "selen", "carbaz", "phen", "acrid",
    ];
    let mut from = 0;
    while let Some(k) = s[from..].find("]-").map(|k| k + from) {
        from = k + 2;
        let ring = RINGS.iter().any(|r| s[k + 2..].starts_with(r));
        let word: &str = &s[k + 2..k + 2 + s[k + 2..].chars().take_while(|c| c.is_ascii_lowercase()).count()];
        let Some((open, locants, fusion)) = inside(&s, k) else { continue };
        if fusion && s[k + 2..].starts_with('[') {
            s.remove(k + 1);
            from = k + 1;
            continue;
        }
        // (After "[1,3]" alone the ring's own word follows; "bicyclo[2.2.1]-…" has dots.)
        let before = open == 0 || s[..open].ends_with([']', 'o', '-', '(', ' ']);
        if ring && !word.ends_with("yl") && (fusion || locants && before && s[open..k].contains(',')) {
            s.remove(k + 1);
            from = k + 1;
        }
    }
    // Prefixes: a component that ends at a bracket.
    for (w, full) in [
        ("isochromeno[", "[2]benzopyrano["),
        ("isothiochromeno[", "[2]benzothiopyrano["),
        ("thiochromeno[", "[1]benzothiopyrano["),
        ("chromeno[", "[1]benzopyrano["),
        ("isobenzofuro[", "[2]benzofuro["),
        ("benzofuro[", "[1]benzofuro["),
        ("benzothieno[", "[1]benzothieno["),
        ("isoxazolo[", "[1,2]oxazolo["),
        ("isothiazolo[", "[1,2]thiazolo["),
        ("thiazolo[", "[1,3]thiazolo["),
        ("oxazolo[", "[1,3]oxazolo["),
        ("selenazolo[", "[1,3]selenazolo["),
        ("dioxolo[", "[1,3]dioxolo["),
        ("isoquino[", "isoquinolino["),
        ("quino[", "quinolino["),
        ("benz[", "benzo["),
    ] {
        let mut from = 0;
        while let Some(k) = s[from..].find(w).map(|k| k + from) {
            from = k + w.len();
            let head = &s[..k];
            // (The locants after a carbocycle are where that one sits: "benzo[6,7]chromeno[…".)
            let located = head.ends_with(']') && inside(head, k - 1).is_none_or(|(open, locants, fusion)| {
                // (Nor after a group in enclosing marks: "2-[(4-fluorophenyl)amino]thiazolo[…".)
                let numbers = head[open + 1..k - 1].chars().all(|c| c.is_ascii_digit() || matches!(c, ',' | ':' | '\'' | '′' | '″'));
                (locants || !fusion) && numbers && !["benzo", "cyclopenta", "cyclohepta", "cyclobuta", "cyclopropa", "cycloocta"].iter().any(|c| head[..open].ends_with(c))
            });
            let part_of_word = ["iso", "thio", "benzo", "seleno", "tetrahydroiso"].iter().any(|p| head.ends_with(p)) && !w.starts_with("iso");
            // Only what is a fusion prefix: a descriptor follows.
            let close = s[from..].find(']').map(|c| c + from);
            if located || part_of_word || close.and_then(|c| inside(&s, c)).is_none_or(|x| !x.2) {
                continue;
            }
            s = format!("{}{}{}", &s[..k], full, &s[from..]);
            from = k + full.len();
        }
    }
    // The base: a component that follows a fusion descriptor.
    for (w, full) in [
        ("]isothiochromen", "][2]benzothiopyran"),
        ("]thiochromen", "][1]benzothiopyran"),
        ("]isochromen", "][2]benzopyran"),
        ("]chromen", "][1]benzopyran"),
        ("]isoxazol", "][1,2]oxazol"),
        ("]isothiazol", "][1,2]thiazol"),
        ("]thiazol", "][1,3]thiazol"),
        ("]oxazol", "][1,3]oxazol"),
        ("]selenazol", "][1,3]selenazol"),
        ("]dioxol", "][1,3]dioxol"),
    ] {
        let mut from = 0;
        while let Some(k) = s[from..].find(w).map(|k| k + from) {
            let mut end = k + w.len();
            from = end;
            if inside(&s, k).is_none_or(|x| !x.2) || s[end..].starts_with("o[") {
                continue;
            }
            // "chromene" is written whole, "benzopyran" has no "e".
            if full.ends_with("pyran") && s[end..].starts_with('e') && !s[end + 1..].starts_with(|c: char| c.is_ascii_lowercase()) {
                end += 1;
            }
            s = format!("{}{}{}", &s[..k], full, &s[end..]);
            from = k + full.len();
        }
    }
    s
}

/// "3,3-dimethylbut-2-yl" → "3,3-dimethylbutan-2-yl", "prop-2-yl" → "propan-2-yl".
fn chain_groups(s: &str) -> String {
    let mut s = s.to_string();
    for stem in ["prop-", "but-", "pent-", "hex-", "hept-", "oct-", "non-", "dec-"] {
        let mut from = 0;
        while let Some(k) = s[from..].find(stem).map(|k| k + from + stem.len()) {
            from = k;
            let r = s[k..].trim_start_matches(|c: char| c.is_ascii_digit());
            if r.len() < s.len() - k && r.starts_with("-yl") {
                s.insert_str(k - 1, "an");
                from = k + 2;
            }
        }
    }
    s
}

/// "1,4,7,10-tetraazacyclododecane-1,4,7,10-tetraacetic acid" → "2,2′,2″,2‴-(…-1,4,7,10-
/// tetrayl)tetraacetic acid": the acids named after a ring and the chains on it.
fn ring_acids(s: &str) -> String {
    for (m, n, primes) in [("di", 2, "2,2′"), ("tri", 3, "2,2′,2″"), ("tetra", 4, "2,2′,2″,2‴")] {
        let Some(h) = s.strip_suffix("acetic acid").and_then(|h| h.strip_suffix(m)).and_then(|h| h.strip_suffix('-')) else { continue };
        let ring = h.trim_end_matches(|c: char| c.is_ascii_digit() || c == ',');
        let Some(parent) = ring.strip_suffix('-') else { continue };
        if h[ring.len()..].split(',').filter(|x| !x.is_empty()).count() == n && ["ane", "ene", "ine", "ole"].iter().any(|e| parent.ends_with(e)) && !parent.contains(' ') {
            let valence = if n == 4 { "tetrayl".to_string() } else { format!("{m}yl") };
            return format!("{primes}-({h}-{valence}){m}acetic acid");
        }
    }
    s.to_string()
}

/// "5-(adenin-9-yl)pentyl" → "5-(6-amino-9h-purin-9-yl)pentyl": the groups of the bases of
/// nucleic acids.
fn nucleobase_groups(s: &str) -> String {
    const BASES: &[(&str, &str)] = &[
        ("adenine-9-yl", "6-amino-9h-purin-9-yl"),
        ("adenin-9-yl", "6-amino-9h-purin-9-yl"),
        ("guanine-9-yl", "2-amino-6-oxo-1,6-dihydro-9h-purin-9-yl"),
        ("guanin-9-yl", "2-amino-6-oxo-1,6-dihydro-9h-purin-9-yl"),
        ("cytosin-1-yl", "4-amino-2-oxopyrimidin-1(2h)-yl"),
        ("thymin-1-yl", "5-methyl-2,4-dioxo-3,4-dihydropyrimidin-1(2h)-yl"),
        ("uracil-1-yl", "2,4-dioxo-3,4-dihydropyrimidin-1(2h)-yl"),
    ];
    let mut s = s.to_string();
    for (a, b) in BASES {
        let mut from = 0;
        while let Some(k) = s[from..].find(a).map(|k| k + from) {
            from = k + a.len();
            if !(k == 0 || matches!(s.as_bytes()[k - 1], b'-' | b'(' | b'[' | b'{' | b' ')) {
                continue;
            }
            let whole = k > 0 && matches!(s.as_bytes()[k - 1], b'(' | b'[' | b'{') && s[from..].starts_with([')', ']', '}']);
            let new = if whole { b.to_string() } else { format!("({b})") };
            s = format!("{}{new}{}", &s[..k], &s[k + a.len()..]);
            from = k + new.len();
        }
    }
    s
}

/// Two like rings under the name of the ring as a group or with its own suffix:
/// "1,1'-binaphthyl", "2,2'-bipyridyl", "1,1'-bi-2-naphthol", "4,4'-biphenol". Each ring of the
/// last two has the hydroxy group: "[1,1'-binaphthalene]-2,2'-diol".
fn old_biaryls(s: &str) -> String {
    const RINGS: &[(&str, &str)] = &[("naphthyl", "naphthalene"), ("anthryl", "anthracene"), ("pyridyl", "pyridine"), ("thienyl", "thiophene"), ("furyl", "furan"), ("quinolyl", "quinoline"), ("isoquinolyl", "isoquinoline"), ("pyrimidinyl", "pyrimidine"), ("imidazolyl", "imidazole")];
    const SUFFIXES: &[(&str, &str, &str)] = &[("naphthol", "naphthalene", "diol"), ("naphthalenol", "naphthalene", "diol"), ("naphthylamine", "naphthalene", "diamine"), ("naphthalenamine", "naphthalene", "diamine")];
    // The ligand and the diol by the letters every author uses.
    for (short, long) in [("binap", "2,2'-bis(diphenylphosphino)-1,1'-binaphthyl"), ("binol", "1,1'-bi-2-naphthol")] {
        if let Some(front) = s.strip_suffix(short).filter(|f| f.is_empty() || f.ends_with(")-") || matches!(*f, "rac-" | "ent-")) {
            return old_biaryls(&format!("{front}{long}"));
        }
    }
    // "bi(cyclohexyl)", "1,1'-bi(cyclopentyl)": two rings alone, as "bi(cyclohexane)".
    let mut s = s.to_string();
    if let Some((front, ring)) = s.rsplit_once("bi(cyclo").and_then(|(f, r)| Some((f, r.strip_suffix("yl)")?))) {
        if ring.bytes().all(|c| c.is_ascii_lowercase()) && (front.is_empty() || front.ends_with('-')) {
            let joint = if front.ends_with("1,1'-") || front.ends_with("1,1′-") { "" } else { "1,1'-" };
            s = format!("{front}{joint}bi(cyclo{ring}ane)");
        }
    }
    let mut from = 0;
    while let Some(k) = s[from..].find("-bi").map(|k| k + from) {
        from = k + 3;
        // The two locants before it, the second one primed.
        let st = s[..k].char_indices().rev().take_while(|(_, c)| c.is_ascii_digit() || matches!(c, ',' | '\'' | '′')).last().map_or(k, |x| x.0);
        let Some((one, two)) = s[st..k].split_once(',') else { continue };
        if one.is_empty() || !one.bytes().all(|c| c.is_ascii_digit()) || two.trim_end_matches(['\'', '′']) == two || two.contains(',') {
            continue;
        }
        let (one, joint) = (one.to_string(), s[st..k].to_string());
        let ends = |t: &str| !t.starts_with(|c: char| c.is_ascii_alphabetic());
        let tail = s[k + 3..].to_string();
        let new = if let Some(rest) = tail.strip_prefix("phenol").filter(|t| ends(t)) {
            Some((format!("[1,1'-biphenyl]-{joint}-diol"), rest.to_string()))
        } else if let Some((ring, rest)) = RINGS.iter().find_map(|(w, ring)| Some((ring, tail.strip_prefix(w).filter(|t| ends(t))?))) {
            Some((format!("{joint}-bi{ring}"), rest.to_string()))
        } else {
            // The locant of the suffix, on each ring.
            let open = tail.starts_with('(');
            let t = tail.trim_start_matches(['-', '(']);
            let digits = t.len() - t.trim_start_matches(|c: char| c.is_ascii_digit()).len();
            let (at, word) = (t[..digits].to_string(), t[digits..].strip_prefix('-').unwrap_or(""));
            SUFFIXES.iter().find_map(|(w, ring, suffix)| Some((ring, suffix, word.strip_prefix(w)?))).filter(|_| !at.is_empty() && at != one).and_then(|(ring, suffix, rest)| {
                let rest = if open { rest.strip_prefix(')')? } else { rest };
                ends(rest).then(|| (format!("[{joint}-bi{ring}]-{at},{at}'-{suffix}"), rest.to_string()))
            })
        };
        if let Some((new, rest)) = new {
            from = st + new.len();
            s = format!("{}{new}{rest}", &s[..st]);
        }
    }
    s
}

/// The older words of a name (in small letters) put into those the reader knows.
pub(crate) fn older(s: &str) -> String {
    let mut s = fusion_words(&crate::phosphorus::spelled(&acid_class(&acid_ester(&old_biaryls(s)))));
    s = chain_groups(&s);
    s = ring_acids(&s);
    s = nucleobase_groups(&s);
    s = protecting(&s);
    s = spaced_phosphine(&s);
    s = lettered_amino(&s);
    s = lettered_amido(&s);
    s = imidic_group(&s);
    s = metal_amides(&s);
    s = methyl_sulfonyl(&s);
    s = omp(&s);
    s = short_rings(&s);
    s = bracket_locants(&s);
    s = elided(&s);
    s = old_hydrogen(&s);
    s = hydro_order(&s);
    s = phthalic(&s);
    s = two_rings(&s);
    s = ylidene_centres(&s);
    s = many_acids(&s);
    s = diyl_centres(&s);
    s = located_parents(&s);
    s = ring_suffixes(&s);
    s = located_groups(&s);
    s = aryl_words(&s);
    s = ureido(&s);
    s = perfluoro(&s);
    s = words(&s);
    s = other_forms(&s);
    s = diamine_locants(&s);
    s = guanidine_locants(&s);
    s = ring_n(&s);
    s = unbracketed(&s);
    s = compound_prefixes(&s);
    s = enclose_groups(&s);
    s
}

/// Simple groups a nitrogen carries, as the names below write them.
const N_GROUPS: &[&str] = &[
    "methyl", "ethyl", "propyl", "isopropyl", "butyl", "isobutyl", "sec-butyl", "tert-butyl", "pentyl", "hexyl", "heptyl", "octyl", "allyl", "propargyl", "benzyl", "phenyl", "cyclopropyl", "cyclobutyl", "cyclopentyl", "cyclohexyl",
    "tosyl", "mesyl", "acetyl", "benzoyl", "trityl",
];

/// Where the text at one level of brackets that begins at `k` ends: at the bracket that closes
/// it, at a space, or with the name.
pub(crate) fn level_end(s: &str, k: usize) -> usize {
    let mut depth = 0i32;
    for (i, c) in s[k..].char_indices() {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' if depth == 0 => return k + i,
            ')' | ']' | '}' => depth -= 1,
            ' ' if depth == 0 => return k + i,
            _ => {}
        }
    }
    s.len()
}

/// The first place outside brackets in `t` where one of `words` stands.
pub(crate) fn outside(t: &str, words: &[&str]) -> Option<usize> {
    let mut depth = 0i32;
    t.char_indices().find_map(|(i, c)| {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            _ => {}
        }
        (depth == 0 && words.iter().any(|w| t[i..].starts_with(w))).then_some(i)
    })
}

/// "diphenyl (oxolan-2-yl) phosphine oxide" → "diphenyl(oxolan-2-yl)phosphine oxide", and
/// "(1,3)-dithiol…" → "1,3-dithiol…", "benzo-1,2,3-triazole" → "benzotriazole".
fn spaced_phosphine(s: &str) -> String {
    let mut s = s.replace("(1,3)-dithiol", "1,3-dithiol").replace("(1,2)-dithiol", "1,2-dithiol").replace("benzo-1,2,3-triazol", "benzotriazol");
    for w in [" phosphine", " phosphane"] {
        let Some(k) = s.find(w) else { continue };
        let words: Vec<&str> = s[..k].split(' ').collect();
        if words.iter().all(|x| x.ends_with("yl") || x.ends_with(')') || x.ends_with(']')) {
            s = format!("{}{}", words.concat(), &s[k + 1..]);
        }
    }
    s
}

/// Groups given the letter of a nitrogen that is the only one the name has there:
/// "n,n-dimethylamino" → "dimethylamino", "n-methyl-n-phenylcarbamate" →
/// "(methyl)(phenyl)carbamate", "n,n-diisopropylamine".
fn lettered_amino(s: &str) -> String {
    const HEADS: &[&str] = &["amino", "amine", "carbamoyl", "carbamothioyl", "thiocarbamoyl", "carbamate", "carbamic acid", "carbamothio", "carbamodithio", "thiocarbamate", "dithiocarbamate", "sulfamoyl"];
    let mut s = s.to_string();
    let mut from = 0;
    while let Some(k) = s[from..].find("n-").map(|k| k + from) {
        from = k + 2;
        // The start of the letters: "n-" or "n,n-".
        let both = s[..k].ends_with("n,");
        let at = if both { k - 2 } else { k };
        if !(at == 0 || s[..at].ends_with(['(', '[', '{', ' '])) {
            continue;
        }
        let end = level_end(&s, at);
        let text = &s[k + 2..end];
        let Some(w) = outside(text, HEADS).filter(|&w| w > 0) else { continue };
        let groups = &text[..w];
        // ("N,N-diphenyl-S-tolylthiohydroxylamine" is named on another parent.)
        if groups.ends_with("hydroxyl") {
            continue;
        }
        let one = |g: &str| N_GROUPS.contains(&g) || g.starts_with('(') && g.ends_with(')') && level_end(&g[1..], 0) == g.len() - 2;
        let new = if both {
            // "n,n-dimethylbenzylamine" has a third group, which is the amine's own.
            let whole = groups.strip_prefix("di").is_some_and(|g| N_GROUPS.contains(&g)) || groups.strip_prefix("bis").is_some_and(|g| one(g));
            if !whole {
                continue;
            }
            groups.to_string()
        } else if let Some(i) = outside(groups, &["-n-"]) {
            let (a, b) = (&groups[..i], &groups[i + 3..]);
            let bracketed = |g: &str| if g.starts_with('(') && one(g) { g.to_string() } else { format!("({g})") };
            if a.is_empty() || b.is_empty() || !(b.ends_with("yl") || b.ends_with(')') || b.ends_with(']')) {
                continue;
            }
            format!("{}{}", bracketed(a), bracketed(b))
        } else {
            continue;
        };
        // A group with a parent right after it is enclosed, so that its first part isn't taken
        // for a group of that parent: "((methyl)(benzyl)amino)acetic acid".
        let after = &text[w..];
        let head = ["carbamothioyl", "thiocarbamoyl", "carbamoyl", "sulfamoyl", "amino"].iter().find(|h| after.starts_with(**h) && after[h.len()..].starts_with(|c: char| c.is_ascii_lowercase()));
        if let Some(h) = head {
            s = format!("{}({}{}){}", &s[..at], new, h, &s[k + 2 + w + h.len()..]);
            from = at + new.len() + h.len() + 2;
            continue;
        }
        s = format!("{}{}{}", &s[..at], new, &s[k + 2 + w..]);
        from = at + new.len();
    }
    s
}

/// An amido group with a second group on its nitrogen, in brackets of its own:
/// "(n-isopropylpyridine-3-carboxamido)" → "((isopropyl)(pyridine-3-carbonyl)amino)".
fn lettered_amido(s: &str) -> String {
    let mut s = s.to_string();
    let mut from = 0;
    while let Some(k) = s[from..].find("n-").map(|k| k + from) {
        from = k + 2;
        if !s[..k].ends_with(['(', '[', '{']) {
            continue;
        }
        let end = level_end(&s, k);
        let text = &s[k + 2..end];
        let Some(body) = text.strip_suffix("amido") else { continue };
        // The group on the nitrogen: in brackets, or a simple one.
        let (group, rest) = if text.starts_with('(') {
            let close = level_end(&text[1..], 0) + 1;
            (&text[1..close], &body[(close + 1).min(body.len())..])
        } else {
            let Some(g) = N_GROUPS.iter().filter(|g| body.starts_with(**g)).max_by_key(|g| g.len()) else { continue };
            (*g, &body[g.len()..])
        };
        let rest = rest.strip_prefix('-').unwrap_or(rest);
        let acyl = [("carbox", "carbonyl"), ("sulfon", "sulfonyl"), ("sulfin", "sulfinyl"), ("acet", "acetyl"), ("benz", "benzoyl"), ("form", "formyl"), ("an", "anoyl"), ("en", "enoyl"), ("yn", "ynoyl"), ("in", "inoyl")]
            .iter()
            .find_map(|(a, b)| rest.strip_suffix(a).map(|r| format!("{r}{b}")));
        let Some(acyl) = acyl else { continue };
        let new = format!("({group})({acyl})amino");
        s = format!("{}{}{}", &s[..k], new, &s[end..]);
        from = k + 1;
    }
    s
}

/// A word of a name that is one whole group in enclosing marks, written without them:
/// "(2-phenylethyl) acetate" → "2-phenylethyl acetate".
pub(crate) fn bare_words(s: &str) -> String {
    let n = s.split(' ').count();
    s.split(' ')
        .enumerate()
        .map(|(i, w)| {
            let whole = w.len() > 2 && matches!((w.as_bytes()[0], w.as_bytes()[w.len() - 1]), (b'(', b')') | (b'[', b']') | (b'{', b'}')) && {
                let mut d = 0i32;
                w[..w.len() - 1].chars().all(|c| {
                    match c {
                        '(' | '[' | '{' => d += 1,
                        ')' | ']' | '}' => d -= 1,
                        _ => {}
                    }
                    d > 0
                })
            };
            if whole && i + 1 < n { &w[1..w.len() - 1] } else { w }
        })
        .collect::<Vec<_>>()
        .join(" ")
}

/// The groups a word of a class name stands for, each as SMILES from its free valence.
pub(crate) fn groups_of(word: &str) -> Option<Vec<String>> {
    // (With the marks of the name's stereodescriptors: what is built of the groups is parsed
    // as SMILES, and the configuration is drawn by them afterwards.)
    let gs = crate::iupac::group_fragments_marked(word).or_else(|| crate::iupac::group_fragments_marked(&crate::readfix::rewrite(word)?))?;
    // (One bond each, to one atom.)
    gs.iter().all(|g| !g.is_empty() && !g.starts_with(['=', '#', '-']) && !g.contains('.')).then_some(gs)
}

/// Classes named after two groups: the atoms between the groups, as what stands before the
/// first group and what stands between the two.
const BETWEEN: &[(&str, &str, &str)] = &[
    ("ether", "O", ""),
    ("sulfide", "S", ""),
    ("thioether", "S", ""),
    ("selenide", "[Se]", ""),
    ("telluride", "[Te]", ""),
    ("sulfoxide", "S(=O)", ""),
    ("sulfone", "S(=O)(=O)", ""),
    ("selenoxide", "[Se](=O)", ""),
    ("selenone", "[Se](=O)(=O)", ""),
    ("ketone", "C(=O)", ""),
    ("thioketone", "C(=S)", ""),
    ("disulfide", "S", "S"),
    ("trisulfide", "S", "SS"),
    ("tetrasulfide", "S", "SSS"),
    ("diselenide", "[Se]", "[Se]"),
    ("ditelluride", "[Te]", "[Te]"),
    ("peroxide", "O", "O"),
    ("carbodiimide", "N", "=C=N"),
];

/// Classes named after one group: what the group is bound to, written before it.
const ON: &[(&str, &str)] = &[
    ("alcohol", "O"),
    ("mercaptan", "S"),
    ("thiol", "S"),
    ("hydroperoxide", "OO"),
    ("selenol", "[SeH]"),
    ("chloride", "Cl"),
    ("bromide", "Br"),
    ("iodide", "I"),
    ("astatide", "[At]"),
    ("fluoride", "F"),
    ("hydrosulfide", "S"),
    ("hydroselenide", "[SeH]"),
    ("azide", "[N-]=[N+]=N"),
    ("cyanide", "N#C"),
    ("isocyanide", "[C-]#[N+]"),
    ("isonitrile", "[C-]#[N+]"),
    ("isocyanate", "O=C=N"),
    ("isothiocyanate", "S=C=N"),
    ("diphosphate", "[O-]P(=O)([O-])OP(=O)([O-])O"),
    ("pyrophosphate", "[O-]P(=O)([O-])OP(=O)([O-])O"),
    ("triphosphate", "[O-]P(=O)([O-])OP(=O)([O-])OP(=O)([O-])O"),
    ("thiocyanate", "N#CS"),
    ("selenocyanate", "N#C[Se]"),
    ("cyanate", "N#CO"),
];

/// Groups with more than one free valence, or with none to give to a halogen: their halides
/// are not read as "group + halide".
const NOT_ONE: &[&str] = &[
    "thionyl", "sulfuryl", "oxalyl", "phosphoryl", "thiophosphoryl", "carbonyl", "thiocarbonyl", "sulfonyl", "sulfinyl", "nitrosyl", "nitryl", "chromyl", "malonyl", "succinyl", "phthaloyl",
    "terephthaloyl", "isophthaloyl", "adipoyl", "fumaroyl", "fumaryl", "glutaryl", "cyanuric", "methylene", "ethylene",
];

/// A name whose last word stands in enclosing marks, alone or after its configuration, without
/// them: "(S)-(butane-2-sulfinamide)", "(S)-[(2S)-butane-2-sulfinamide]" → "(S,2S)-butane-2-
/// sulfinamide", "O-methyl (benzenesulfonothioate)".
pub(crate) fn unwrapped(name: &str) -> Option<(String, bool)> {
    let name = name.trim();
    let mut depth = 0i32;
    let mut st = None;
    for (i, c) in name.char_indices().rev() {
        match c {
            ')' | ']' | '}' => depth += 1,
            '(' | '[' | '{' => {
                depth -= 1;
                if depth == 0 {
                    st = Some(i);
                    break;
                }
            }
            _ if depth == 0 => return None,
            _ => {}
        }
    }
    let st = st?;
    let (head, inner) = (&name[..st], &name[st + 1..name.len() - 1]);
    // (A name, not a group, a number or a descriptor.)
    if inner.len() < 8 || inner.ends_with("yl") || !inner.ends_with(|c: char| c.is_ascii_lowercase()) {
        return None;
    }
    let list = |t: &str| t.split(',').all(|i| crate::cip::split_item(i).is_some());
    if head.is_empty() || head.ends_with(' ') {
        return Some((format!("{head}{inner}"), false));
    }
    let front = head.strip_suffix(")-")?;
    let k = front.rfind('(')?;
    if !(k == 0 || front[..k].ends_with(' ')) || !list(&front[k + 1..]) {
        return None;
    }
    if let Some((own, rest)) = inner.strip_prefix('(').and_then(|r| r.split_once(")-")).filter(|x| list(x.0)) {
        return Some((format!("{front},{own})-{rest}"), true));
    }
    Some((format!("{head}{inner}"), true))
}

/// "[(pyridin-2-yl)methylsulfinyl]" → "[(pyridin-2-yl)methanesulfinyl]": in marks of its own the
/// methyl group carries what stands before it.
fn methyl_sulfonyl(s: &str) -> String {
    let mut s = s.to_string();
    for w in ["methylsulfinyl", "methylsulfonyl"] {
        let mut from = 0;
        while let Some(k) = s[from..].find(w).map(|k| k + from) {
            from = k + w.len();
            if !s[..k].ends_with([')', ']']) || !s[from..].starts_with([')', ']', '}']) {
                continue;
            }
            let mut depth = 0i32;
            let open = s[..k].char_indices().rev().find_map(|(i, c)| {
                match c {
                    ')' | ']' | '}' => depth += 1,
                    '(' | '[' | '{' => depth -= 1,
                    _ => {}
                }
                (depth == 0).then_some(i)
            });
            if open.is_some_and(|i| s[..i].ends_with(['(', '[', '{'])) {
                s = format!("{}methane{}", &s[..k], &s[k + 6..]);
            }
        }
    }
    s
}

/// An ester of a diol whose one acid group holds both its oxygen atoms, so that a ring forms:
/// "ethane-1,2-diyl carbonate", "propane-1,3-diyl sulfate", "[1,1′-biphenyl]-2,2′-diyl hydrogen
/// phosphate", "butane-2,3-diyl phenylboronate".
pub(crate) fn cyclic_ester(name: &str) -> Option<Doc> {
    let plain = name.trim().replace('\'', "′").replace(" hydrogenphosph", " hydrogen phosph");
    let k = plain.find("diyl ")?;
    let mut ws: Vec<&str> = plain.split(' ').filter(|w| !w.is_empty()).collect();
    let last = ws.pop()?.to_lowercase();
    let i = ws.iter().position(|w| w.ends_with("diyl"))?;
    // The two locants, unlike and without a multiplying prefix before the whole.
    let head = ws.remove(i).strip_suffix("-diyl")?.to_string();
    let locants = &head[head.rfind('-')? + 1..];
    if locants.split(',').count() != 2 || plain[..k].contains(' ') && i > 1 {
        return None;
    }
    let one = |w: &str| groups_of(&w.to_lowercase()).filter(|g| g.len() == 1).map(|g| g[0].clone());
    let hydrogen = ws.len() == 1 && ws[0].eq_ignore_ascii_case("hydrogen");
    let centre = match (last.as_str(), &ws[..]) {
        ("carbonate", []) => "C%91%92(=O)".to_string(),
        ("sulfate", []) => "S%91%92(=O)(=O)".to_string(),
        ("sulfite", []) => "S%91%92(=O)".to_string(),
        ("phosphate", []) => "P%91%92(=O)[O-]".to_string(),
        ("phosphate", [_]) if hydrogen => "P%91%92(=O)O".to_string(),
        ("phosphate", [w]) => format!("P%91%92(=O)O{}", one(w)?),
        ("phosphite", [_]) if hydrogen => "P%91%92O".to_string(),
        ("phosphite", [w]) => format!("P%91%92O{}", one(w)?),
        ("phosphorochloridate", []) => "P%91%92(=O)Cl".to_string(),
        ("phosphorofluoridate", []) => "P%91%92(=O)F".to_string(),
        ("phosphorobromidate", []) => "P%91%92(=O)Br".to_string(),
        ("phosphorochloridite", []) => "P%91%92Cl".to_string(),
        ("phosphorochloridothioate", []) => "P%91%92(=S)Cl".to_string(),
        (w, []) => {
            let (acid, open) = [("phosphonate", "P%91%92(=O)"), ("phosphonite", "P%91%92"), ("boronate", "B%91%92")].into_iter().find(|(e, _)| w.len() > e.len() && w.ends_with(e))?;
            format!("{open}{}", one(&w[..w.len() - acid.len()])?)
        }
        _ => return None,
    };
    // The oxygen atoms of the ring are those of the diol that a dithiol has as sulfur.
    let read = |end: &str| crate::iupac::name_to_structure(&old_biaryls(&format!("{}-{end}", head.to_lowercase()))).filter(|d| d.fragments().len() == 1);
    let (mut diol, dithiol) = (read("diol")?, read("dithiol")?);
    if diol.atoms.len() != dithiol.atoms.len() {
        return None;
    }
    let ends: Vec<usize> = (0..diol.atoms.len()).filter(|&a| diol.atoms[a].el == 8 && dithiol.atoms[a].el == 16).collect();
    let [a, b] = ends[..] else { return None };
    diol.atoms[a].isotope = 91;
    diol.atoms[b].isotope = 92;
    let mut smiles = formats::write_smiles_stereo(&diol);
    for n in ["91", "92"] {
        let atom = format!("[{n}OH]");
        if smiles.matches(&atom).count() != 1 {
            return None;
        }
        smiles = smiles.replace(&atom, &format!("O%{n}"));
    }
    formats::parse_smiles(&format!("{smiles}.{centre}")).ok().filter(|d| d.fragments().len() == 1)
}

/// Compounds of tin, lead and germanium named after the metal: "tributyltin hydride",
/// "dibutyltin dichloride", "tetraethyllead", "allyltributyltin", "hexamethylditin",
/// "bis(tributyltin) oxide". The metal has four bonds.
fn metal_compound(plain: &str) -> Option<Doc> {
    const METALS: &[(&str, &str)] = &[("tin", "Sn"), ("lead", "Pb"), ("germanium", "Ge")];
    const HYDRIDES: &[(&str, &str)] = &[("Sn", "stannane"), ("Pb", "plumbane"), ("Ge", "germane")];
    const WITH: &[(&str, &str)] = &[
        ("hydride", "[H]"), ("fluoride", "F"), ("chloride", "Cl"), ("bromide", "Br"), ("iodide", "I"), ("azide", "N=[N+]=[N-]"), ("cyanide", "C#N"), ("acetate", "OC(C)=O"), ("laurate", "OC(=O)CCCCCCCCCCC"),
        ("methoxide", "OC"), ("ethoxide", "OCC"), ("hydroxide", "O"),
    ];
    let (front, word) = match plain.split_once(' ') {
        Some((a, b)) => (a, Some(b)),
        None => (plain, None),
    };
    // Two metal atoms joined, or an oxygen between them.
    let twice = |g: &str| {
        let gs = groups_of(g).filter(|gs| gs.len() == 3)?;
        Some(format!("({})({}){}", gs[0], gs[1], gs[2]))
    };
    for (m, el) in METALS {
        if word.is_none() && let Some(g) = front.strip_suffix(m).and_then(|h| h.strip_suffix("di")).filter(|g| g.ends_with("yl")) {
            // ("hexamethylditin": six groups, three on each.)
            let gs = groups_of(g).filter(|gs| gs.len() == 6 && gs.iter().all(|x| *x == gs[0]))?;
            return formats::parse_smiles(&format!("[{el}]({0})({0})({0})[{el}]({0})({0}){0}", gs[0])).ok().filter(sound);
        }
        if let Some(g) = front.strip_prefix("bis(").and_then(|h| h.strip_suffix(')')).and_then(|h| h.strip_suffix(m)) {
            let t = twice(g)?;
            let between = match word {
                None => "",
                Some("oxide") => "O",
                Some("sulfide") => "S",
                _ => return None,
            };
            return formats::parse_smiles(&format!("[{el}]{t}.[{el}]{t}").replacen(&format!("{t}.[{el}]{t}"), &format!("({between}[{el}]{t}){t}"), 1)).ok().filter(sound);
        }
        let Some(g) = front.strip_suffix(m).filter(|g| g.ends_with(['l', ')', ']'])) else { continue };
        // ("allyltributyltin": unlike groups, as the parent hydride of the metal takes them.)
        let Some(mut gs) = groups_of(g) else {
            let hydride = HYDRIDES.iter().find(|h| h.0 == *el)?.1;
            let d = crate::names::name_to_structure(&format!("{g}{hydride}"))?;
            let z = crate::elements::by_symbol(el)?;
            let c = (0..d.atoms.len()).find(|&i| d.atoms[i].el == z)?;
            return (word.is_none() && d.neighbors(c).len() == 4 && d.atoms.iter().filter(|a| a.el == z).count() == 1).then_some(d);
        };
        if let Some(w) = word {
            let (n, w) = [("di", 2usize), ("tri", 3), ("mono", 1)].into_iter().find_map(|(p, n)| w.strip_prefix(p).map(|r| (n, r))).unwrap_or((1, w));
            let (_, x) = WITH.iter().find(|x| x.0 == w)?;
            gs.extend(std::iter::repeat_n(x.to_string(), n));
        }
        // (Four bonds in all.)
        if gs.len() != 4 {
            return None;
        }
        let h = gs.iter().filter(|g| *g == "[H]").count();
        let on: String = gs.iter().filter(|g| *g != "[H]").map(|g| format!("({g})")).collect();
        let atom = match h {
            0 => format!("[{el}]"),
            1 => format!("[{el}H]"),
            _ => format!("[{el}H{h}]"),
        };
        return formats::parse_smiles(&format!("{atom}{on}")).ok().filter(sound);
    }
    None
}

/// A name of a class of compounds (functional class nomenclature): "ethyl phenyl ether",
/// "diphenyl disulfide", "methyl vinyl ketone", "allyl alcohol", "benzyl mercaptan",
/// "trimethylsilyl chloride", "4-nitrophenyl sulfur pentafluoride".
pub(crate) fn class_structure(name: &str) -> Option<Doc> {
    let plain = name.trim().to_lowercase().replace('\'', "′");
    if let Some(d) = borane_adduct(&plain).or_else(|| carbonyl_derivative(&plain)).or_else(|| metal_compound(&plain)) {
        return Some(d);
    }
    let mut ws: Vec<&str> = plain.split(' ').filter(|w| !w.is_empty()).collect();
    // "diisopropylcarbodiimide", "benzoylchloride": the class written on to the groups.
    let joined = if ws.len() == 1 {
        BETWEEN.iter().map(|x| x.0).chain(ON.iter().map(|x| x.0)).filter(|c| plain.len() > c.len() + 2 && plain.ends_with(c) && plain[..plain.len() - c.len()].ends_with("yl")).max_by_key(|c| c.len())
    } else {
        None
    };
    if let Some(c) = joined {
        ws = vec![&plain[..plain.len() - c.len()], c];
    }
    if ws.len() < 2 {
        return None;
    }
    let last = ws.pop()?;
    // "phenylsulfur pentafluoride", "phenyl sulfur pentafluoride": Ar–SF₅.
    let sf = match last {
        "pentafluoride" => Some("FS(F)(F)(F)(F)"),
        "chlorotetrafluoride" => Some("FS(F)(F)(F)(Cl)"),
        _ => None,
    };
    let mut lead: Option<String> = None;
    if let Some(sf) = sf {
        let w = ws.pop()?;
        let g = w.strip_suffix("sulfur")?;
        if !g.is_empty() {
            ws.push(g);
        }
        lead = Some(sf.to_string());
    }
    // "benzyl trihydrogen diphosphate": the acid, not its anion.
    match (ws.last().copied(), last) {
        (Some("trihydrogen"), "diphosphate" | "pyrophosphate") => {
            ws.pop();
            lead = Some("OP(=O)(O)OP(=O)(O)O".to_string());
        }
        (Some("tetrahydrogen"), "triphosphate") => {
            ws.pop();
            lead = Some("OP(=O)(O)OP(=O)(O)OP(=O)(O)O".to_string());
        }
        _ => {}
    }
    if ws.is_empty() || ws.iter().any(|w| NOT_ONE.contains(w)) {
        return None;
    }
    let mut gs: Vec<String> = Vec::new();
    // "(3-iodopropyl)phenyl sulfone", "(2,4,6-trimethylphenyl)-phenyl sulfide": a group in
    // enclosing marks and one after it are the two groups of the class.
    let halves = match ws.as_slice() {
        [w] if w.starts_with(['(', '[']) && BETWEEN.iter().any(|(c, _, _)| *c == last) => {
            let mut depth = 0i32;
            let close = w.char_indices().find_map(|(i, c)| {
                match c {
                    '(' | '[' | '{' => depth += 1,
                    ')' | ']' | '}' => depth -= 1,
                    _ => {}
                }
                (depth == 0).then_some(i)
            });
            match close {
                Some(j) if j + 1 < w.len() => Some((&w[1..j], w[j + 1..].trim_start_matches('-'))),
                _ => None,
            }
        }
        _ => None,
    };
    if let Some((a, b)) = halves {
        match (groups_of(a)?.as_slice(), groups_of(b)?.as_slice()) {
            ([g], [h]) => gs = vec![g.clone(), h.clone()],
            _ => return None,
        }
    } else {
        for w in &ws {
            gs.extend(groups_of(w)?);
        }
    }
    let smiles = if let Some(x) = lead.as_deref().or_else(|| ON.iter().find(|(c, _)| *c == last).map(|(_, x)| *x)) {
        match gs.as_slice() {
            [g] => format!("{x}{g}"),
            _ => return None,
        }
    } else {
        let (_, a, b) = BETWEEN.iter().find(|(c, _, _)| *c == last)?;
        match gs.as_slice() {
            [g, h] => format!("{a}({g}){b}{h}"),
            // "benzoyl peroxide", "phenyl disulfide": the two groups alike.
            [g] if !matches!(last, "ketone" | "thioketone" | "carbodiimide") => format!("{a}({g}){b}{g}"),
            _ => return None,
        }
    };
    formats::parse_smiles(&smiles).ok().filter(sound)
}

const SUB: [char; 10] = ['₀', '₁', '₂', '₃', '₄', '₅', '₆', '₇', '₈', '₉'];

/// The nuclide descriptor of `n` deuterium atoms at `locs`: "(2,2-²H₂)", "(²H₃)".
fn deuterium_descriptor(locs: &str, n: usize) -> String {
    let count: String = n.to_string().chars().map(|c| SUB[c as usize - '0' as usize]).collect();
    if locs.is_empty() { format!("(²H{count})") } else { format!("({locs}-²H{count})") }
}

/// A name with deuterium written after the name of what carries it, as papers write it
/// ("quinoline-2-d", "acetone-d6", "1-chloro-4-(1-phenylvinyl-2,2-d2)benzene", "2-(methyl-d3)
/// pyridine"), or before it ("d5-phenyl", "2-deuterioquinoline"), with the nuclide descriptors
/// of the rules in its place: "(2-²H₁)quinoline". The readings to try, the most exact first;
/// none for a name without such a mark.
pub(crate) fn deuterium(name: &str) -> Vec<String> {
    let cs: Vec<char> = name.chars().collect();
    let is_end = |i: usize| i >= cs.len() || matches!(cs[i], ')' | ']' | '}' | ' ' | ',');
    // The marks: where they begin and end in the name, their locants and their number.
    let mut marks: Vec<(usize, usize, String, usize)> = Vec::new();
    let mut i = 0;
    while i < cs.len() {
        if cs[i] == '-' && i + 1 < cs.len() && (cs[i + 1] == 'd' || cs[i + 1] == 'D') && i > 0 {
            let mut j = i + 2;
            while j < cs.len() && cs[j].is_ascii_digit() {
                j += 1;
            }
            let digits: String = cs[i + 2..j].iter().collect();
            // "-d" at the end of a word, or before the locant of what follows ("ethan-1-d-1-ol");
            // a capital only with a number ("-D6"): "D-" is a configuration.
            let ends = is_end(j) || (j + 1 < cs.len() && cs[j] == '-' && cs[j + 1].is_ascii_digit());
            if ends && (cs[i + 1] == 'd' || !digits.is_empty()) && digits.len() <= 2 {
                // Locants before it: "-2,2-d2".
                let mut l = i;
                while l > 0 && (cs[l - 1].is_ascii_digit() || cs[l - 1] == ',') {
                    l -= 1;
                }
                let (start, locs) = if l < i && l > 0 && cs[l - 1] == '-' && cs[l].is_ascii_digit() { (l - 1, cs[l..i].iter().collect::<String>()) } else { (i, String::new()) };
                // (A letter or a closing mark before: the name of what is labelled.)
                if start > 0 && (cs[start - 1].is_alphabetic() || matches!(cs[start - 1], ')' | ']')) {
                    let n = if digits.is_empty() { locs.split(',').filter(|x| !x.is_empty()).count().max(1) } else { digits.parse().unwrap_or(0) };
                    if n == 0 {
                        return Vec::new();
                    }
                    marks.push((start, j, locs, n));
                    i = j;
                    continue;
                }
            }
        }
        i += 1;
    }
    let mut out: Vec<String> = Vec::new();
    if !marks.is_empty() {
        // Where each descriptor goes: before the word the mark follows where that word starts
        // its part of the name or stands after a group in enclosing marks, else at the start of
        // that part.
        for exact in [true, false] {
            let mut ins: Vec<(usize, String)> = Vec::new();
            for (start, _, locs, n) in &marks {
                let mut w = *start;
                while w > 0 && cs[w - 1].is_alphabetic() {
                    w -= 1;
                }
                // The start of the part: after the last space or unmatched opening mark.
                let mut depth = 0i32;
                let mut t = *start;
                while t > 0 {
                    match cs[t - 1] {
                        ')' | ']' | '}' => depth += 1,
                        '(' | '[' | '{' => {
                            if depth == 0 {
                                break;
                            }
                            depth -= 1;
                        }
                        ' ' if depth == 0 => break,
                        _ => {}
                    }
                    t -= 1;
                }
                let clear = w < *start && (w == t || matches!(cs[w - 1], ')' | ']'));
                let at = if exact && clear { w } else { t };
                let mut d = deuterium_descriptor(locs, *n);
                if at < cs.len() && cs[at].is_ascii_digit() {
                    d.push('-');
                }
                ins.push((at, d));
            }
            let mut text = String::new();
            for (k, c) in cs.iter().enumerate() {
                for (_, d) in ins.iter().filter(|(at, _)| *at == k) {
                    text.push_str(d);
                }
                if !marks.iter().any(|(s, e, _, _)| k >= *s && k < *e) {
                    text.push(*c);
                }
            }
            if !out.contains(&text) {
                out.push(text);
            }
        }
        return out;
    }
    // "d5-phenyl", "[D8]toluene", "[2H5]phenyl": the number before the name.
    let mut text = String::new();
    let mut changed = false;
    let mut i = 0;
    while i < cs.len() {
        let before = if i == 0 { None } else { Some(cs[i - 1]) };
        let opens = matches!(cs[i], '[' | '(');
        let k = if opens { i + 1 } else { i };
        let symbol = if k < cs.len() && (cs[k] == 'd' || cs[k] == 'D') {
            Some(k + 1)
        } else if k + 1 < cs.len() && cs[k] == '2' && cs[k + 1] == 'H' && opens {
            Some(k + 2)
        } else {
            None
        };
        if let Some(p) = symbol.filter(|_| boundary(before) || opens) {
            let mut j = p;
            while j < cs.len() && cs[j].is_ascii_digit() {
                j += 1;
            }
            let n: usize = cs[p..j].iter().collect::<String>().parse().unwrap_or(0);
            let closed = opens && j < cs.len() && cs[j] == if cs[i] == '[' { ']' } else { ')' };
            let hyphened = !opens && j < cs.len() && cs[j] == '-' && j + 1 < cs.len() && cs[j + 1].is_ascii_lowercase();
            if n > 0 && n < 40 && (closed || hyphened) {
                text.push_str(&deuterium_descriptor("", n));
                i = j + 1;
                if closed && i < cs.len() && cs[i] == '-' && i + 1 < cs.len() && cs[i + 1].is_alphabetic() {
                    i += 1;
                }
                changed = true;
                continue;
            }
        }
        text.push(cs[i]);
        i += 1;
    }
    // "2-deuterioquinoline", "1,1-dideuterioethanol".
    for word in ["deuterio", "deutero"] {
        while let Some(k) = text.find(word) {
            let head = &text[..k];
            let (mult, n) = [("tetra", 4), ("tri", 3), ("di", 2)].iter().find(|(m, _)| head.ends_with(m)).map_or(("", 0), |&(m, n)| (m, n));
            let h = &head[..head.len() - mult.len()];
            let Some(h) = h.strip_suffix('-') else { break };
            let l = h.len() - h.chars().rev().take_while(|c| c.is_ascii_digit() || *c == ',').count();
            let locs = &h[l..];
            if locs.is_empty() || !boundary(h[..l].chars().next_back()) {
                break;
            }
            let n = if n == 0 { locs.split(',').count() } else { n };
            let rest = &text[k + word.len()..];
            let sep = if rest.starts_with(|c: char| c.is_ascii_digit()) { "-" } else { "" };
            text = format!("{}{}{sep}{}", &h[..l], deuterium_descriptor(locs, n), rest.strip_prefix('-').unwrap_or(rest));
            changed = true;
        }
    }
    if changed {
        out.push(text);
    }
    out
}
