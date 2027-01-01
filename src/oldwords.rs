//! Older and everyday names of hydrazides, iodanes, mixed chlorides of dibasic acids, peroxy
//! esters, iminium and uronium ions and bridged benzo rings: each rule turns one way of writing
//! into a name the reader knows.
//!
//! The rules of `said` are tried only where a name is not read as it stands
//! (`readmore::RULES`); `first` rewrites the few that would be read as another compound.

use crate::readmore::{joined, parts, Part};
use crate::readwords::level_end;

type Rule = fn(&str, &str) -> Option<String>;

/// The rules, each given the name and the same in small letters.
const RULES: &[Rule] = &[
    acid_class,
    iodine_ester,
    groups_on_iodine,
    half_chloride,
    sulfamic,
    hydrazides,
    dithio_acids,
    disulfides,
    peroxy_esters,
    group_words,
    alkoxides,
    bridge_order,
    ring_imine,
    phosphoryl_chloride,
    morphinan,
    hemisulfate,
    alkylsulfuric,
    thiosulfuric,
    chain_esters,
    chain_with_two,
    group_on_centre,
    dioxo_middle,
    phenylene_diacid,
    phenylene_pair,
    free_place,
    counted_metal,
    primed_letters,
    boranuides,
    on_hydrocarbon,
    acid_salts,
    amine_acids,
    thiosulfonates,
    iminodiacetates,
    sulfosuccinates,
    glycol_esters,
    thiophosphoryl_chloride,
    two_phenylenes,
    thioglycolic,
    thiodipropionic,
    words,
];

/// "p,p'-diaminodiphenylmethane": the places by numbers.
fn primed_letters(name: &str, _: &str) -> Option<String> {
    crate::oldphosphorus::primed_letters(name)
}

/// The anions with four groups on boron as borates: "potassium phenyltrifluoroborate",
/// "potassium trifluoro(4-methoxyphenyl)borate(1-)", "tetraphenylborate".
fn boranuides(name: &str, low: &str) -> Option<String> {
    let whole = low.strip_suffix("(1-)").or_else(|| low.strip_suffix("(1\u{2212})")).unwrap_or(low);
    let head = whole.strip_suffix("borate").filter(|h| low.len() == name.len() && !h.ends_with(' '))?;
    let start = crate::phosphorus::split_words(head).last().map_or(0, |w| head.len() - w.len());
    let (salt, groups) = name[..head.len()].split_at(start);
    let small = &head[start..];
    let marked = |g: &str| -> Option<String> {
        let g = crate::phosphorus::bare(g).trim_end_matches('-');
        let g = [("vinyl", "ethenyl"), ("allyl", "prop-2-en-1-yl")].iter().find(|x| x.0 == g).map_or(g, |x| x.1);
        (g.ends_with("yl") || g.ends_with(')') || g.ends_with("ylo")).then(|| format!("({g})"))
    };
    if small == "tetraphenyl" {
        return Some(format!("{salt}tetraphenylboranuide"));
    }
    // Four groups on boron and nothing on oxygen: "tetrakis(4-fluorophenyl)borate",
    // "butyltriphenylborate". (An ester would have its groups apart from the acid's name.)
    if small == "tetra-p-tolyl" {
        return Some(format!("{salt}tetrakis(4-methylphenyl)boranuide"));
    }
    if let Some(g) = small.strip_prefix("tetrakis").filter(|g| g.starts_with(['(', '[']) && crate::phosphorus::bare(g) != *g && crate::phosphorus::bare(g).ends_with("yl")) {
        return Some(format!("{salt}tetrakis{}boranuide", &groups[groups.len() - g.len()..]));
    }
    if let Some(g) = small.strip_suffix("triphenyl").filter(|g| ["methyl", "ethyl", "propyl", "butyl", "benzyl", "hexyl"].contains(g)) {
        return Some(format!("{salt}{g}triphenylboranuide"));
    }
    if let Some(g) = small.strip_suffix("trifluoro").filter(|g| !g.is_empty()) {
        return Some(format!("{salt}trifluoro{}boranuide", marked(&groups[..g.len()])?));
    }
    for first in ["trifluoro", "trihydroxy"] {
        // (With more than one group the rest is another compound.)
        if let Some(g) = small.strip_prefix(first).filter(|g| *g == "phenyl" || g.starts_with(['(', '[']) && crate::phosphorus::bare(g) != *g) {
            return Some(format!("{salt}{first}{}boranuide", marked(&groups[groups.len() - g.len()..])?));
        }
    }
    None
}

/// The acids of arsenic, antimony and boron named on a hydrocarbon: "methanearsonic acid",
/// "4-aminobenzenearsonic acid", "1-butaneboronic acid" (and "benzenephosphinic acid").
fn on_hydrocarbon(name: &str, low: &str) -> Option<String> {
    const ACIDS: [&str; 7] = ["arsonic acid", "arsonate", "stibonic acid", "stibonate", "boronic acid", "boronate", "phosphinic acid"];
    // (Not an ester, whose groups stand apart: "dimethyl arsonate".)
    let head = ACIDS.iter().find_map(|a| low.strip_suffix(a)).filter(|h| low.len() == name.len() && !h.ends_with(' '))?;
    let acid = &name[head.len()..];
    let start = crate::phosphorus::split_words(head).last().map_or(0, |w| head.len() - w.len());
    let word = &head[start..];
    let group = if let Some(front) = word.strip_suffix("benzene") {
        // (With places for several of the acid, "1,4-benzenediboronic acid", it is not this.)
        let only = |f: &str| f.is_empty() || !f.ends_with('-') && !f.ends_with(',');
        let small = ["p-", "m-", "o-"].iter().find(|p| front.starts_with(**p));
        if !only(front) {
            return None;
        } else if front.is_empty() {
            "phenyl".to_string()
        } else if let Some(p) = small {
            let k = start + p.len();
            format!("({}-{}phenyl)", ["4", "3", "2"][["p-", "m-", "o-"].iter().position(|x| x == p)?], &name[k..start + front.len()])
        } else if front.starts_with(|c: char| c.is_ascii_digit()) {
            format!("({}phenyl)", &name[start..start + front.len()])
        } else {
            return None;
        }
    } else {
        let (at, chain) = match word.split_once('-') {
            Some((at @ ("1" | "2"), rest)) => (at, rest),
            _ => ("", word),
        };
        let stem = chain.strip_suffix("ane").filter(|s| ["meth", "eth", "prop", "but", "pent", "hex", "hept", "oct", "dec", "dodec"].contains(s))?;
        match (at, stem) {
            ("2", "prop") => "propan-2-yl".to_string(),
            ("2", _) => return None,
            _ => format!("{stem}yl"),
        }
    };
    Some(format!("{}{group}{acid}", &name[..start]))
}

/// The salts called acid ones, for what they keep of the hydrogen of their acid: "potassium acid
/// phthalate", "sodium acid sulfate".
fn acid_salts(_: &str, low: &str) -> Option<String> {
    let words: Vec<&str> = low.split(' ').collect();
    let [metal, "acid", anion] = words[..] else { return None };
    let known = ["sodium", "potassium", "lithium", "ammonium", "calcium", "cesium", "rubidium"].contains(&metal) && anion.ends_with("ate");
    // (Of phosphoric acid, one of the three.)
    known.then(|| format!("{metal} {}hydrogen {anion}", if anion == "phosphate" { "di" } else { "" }))
}

/// Acids of a diamine with a carboxymethyl group for every hydrogen atom on nitrogen, by the
/// diamine: "1,2-diaminocyclohexane-N,N,N',N'-tetraacetic acid", "o-phenylenediaminetetraacetic acid".
fn amine_acids(name: &str, low: &str) -> Option<String> {
    let t = low.replace(['′', '’'], "'");
    let amine = t.strip_suffix("tetraacetic acid").or_else(|| t.strip_suffix("tetra-acetic acid")).filter(|_| name.is_ascii() || low.len() == name.len())?;
    let amine = amine.strip_suffix("-n,n,n',n'-").unwrap_or(amine);
    let (front, amine) = ["trans-", "cis-"].iter().find_map(|p| amine.strip_prefix(p).map(|r| (*p, r))).unwrap_or(("", amine));
    let places = |l: &str| -> Option<(String, String)> {
        let (a, b) = l.split_once(',')?;
        (a.len() == 1 && b.len() == 1 && a.chars().chain(b.chars()).all(|c| c.is_ascii_digit())).then(|| (a.to_string(), b.to_string()))
    };
    let (at, parent) = if let Some(ring) = amine.strip_suffix("phenylenediamine") {
        let at = match ring {
            "o-" | "1,2-" => "1,2",
            "m-" | "1,3-" => "1,3",
            "p-" | "1,4-" => "1,4",
            _ => return None,
        };
        (at.to_string(), "benzene".to_string())
    } else if let Some((at, parent)) = amine.split_once("-diamino") {
        (at.to_string(), parent.to_string())
    } else if let Some((at, parent)) = amine.split_once('-').and_then(|(at, r)| Some((at, r.strip_suffix("diamine")?))) {
        (at.to_string(), parent.to_string())
    } else if amine == "propylenediamine" {
        ("1,2".to_string(), "propane".to_string())
    } else if amine == "trimethylenediamine" {
        ("1,3".to_string(), "propane".to_string())
    } else {
        return None;
    };
    let (a, b) = places(&at)?;
    let known = ["benzene", "cyclohexane", "cyclopentane", "propane", "butane", "ethane", "pentane", "hexane"].contains(&parent.as_str());
    known.then(|| format!("{front}N{a},N{a},N{b},N{b}-tetrakis(carboxymethyl){parent}-{a},{b}-diamine"))
}

/// Salts of phosphoric acid and its kin by the number of their metal ions alone, "disodium
/// phosphate", "monopotassium phosphate", or as "sodium phosphate, dibasic": the acid keeps the
/// rest of its hydrogen atoms.
fn counted_metal(_: &str, low: &str) -> Option<String> {
    const ACIDS: [&str; 10] = ["phosphate", "orthophosphate", "arsenate", "arsorate", "phosphorothioate", "thiophosphate", "phosphoroselenoate", "selenophosphate", "phosphorodithioate", "dithiophosphate"];
    const METALS: [&str; 7] = ["sodium", "potassium", "lithium", "ammonium", "cesium", "caesium", "rubidium"];
    let text = low.replace(", ", " ");
    let mut words: Vec<&str> = text.split(' ').collect();
    // ("sodium phosphate dibasic heptahydrate")
    let water = words.pop_if(|w| w.ends_with("hydrate")).map_or(String::new(), |w| format!(" {w}"));
    let basic = |w: &str| ["", "monobasic", "dibasic", "tribasic"].iter().skip(1).position(|b| *b == w).map(|k| k + 1);
    let (n, metal, acid) = match words[..] {
        [m, a, b] if basic(b).is_some() => (basic(b)?, m, a),
        [b, m, a] if basic(b).is_some() => (basic(b)?, m, a),
        [m, a] => {
            let (n, m) = [("mono", 1), ("di", 2)].iter().find_map(|x| m.strip_prefix(x.0).map(|r| (x.1, r)))?;
            (n, m, a)
        }
        _ => return None,
    };
    // (In "dicalcium phosphate" two ions of the metal stand for two phosphates.)
    if matches!(metal, "calcium" | "magnesium") && acid == "phosphate" {
        return Some(format!("{}{water}", ["".to_string(), format!("{metal} bis(dihydrogen phosphate)"), format!("{metal} hydrogen phosphate"), format!("tri{metal} bis(phosphate)")][n]));
    }
    // ("monosodium citrate" has its rule.)
    if METALS.contains(&metal) && acid == "citrate" && basic(words.last()?).is_some() {
        return Some(format!("{}{metal} {}citrate{water}", ["", "", "di", "tri"][n], ["", "dihydrogen ", "hydrogen ", ""][n]));
    }
    if !METALS.contains(&metal) || !ACIDS.contains(&acid) {
        return None;
    }
    let acid = acid.strip_prefix("ortho").unwrap_or(acid);
    Some(format!("{}{metal} {}{acid}{water}", ["", "", "di", "tri"][n], ["", "dihydrogen ", "hydrogen ", ""][n]))
}

/// The places of the acid groups that a partial ester leaves unsaid, "4-methyl hydrogen
/// 2-methylidenebutanedioate", "1,4-dimethyl dihydrogen benzene-1,2,4,5-tetracarboxylate": those no
/// ester group is at.
fn free_place(name: &str, low: &str) -> Option<String> {
    let (word, n) = [(" hydrogen ", 1), (" dihydrogen ", 2), (" trihydrogen ", 3)].into_iter().find(|w| low.contains(w.0))?;
    let k = low.find(word).filter(|&k| low[k + 1..].matches("hydrogen").count() == 1 && low.len() == name.len())?;
    let (head, acid) = (&low[..k], &low[k + word.len()..]);
    if acid.contains(' ') || !head.starts_with(|c: char| c.is_ascii_digit()) {
        return None;
    }
    let mut taken: Vec<String> = Vec::new();
    for w in crate::phosphorus::split_words(head) {
        let (at, _) = crate::readmore::acid_place(w)?;
        taken.extend(at.split(',').map(|l| l.replace('′', "'")));
    }
    let places: Vec<String> = if let Some(before) = ["-dicarboxylate", "-tricarboxylate", "-tetracarboxylate"].iter().find_map(|e| acid.strip_suffix(e)) {
        let all: Vec<String> = before.rsplit(['-', ']', ')']).next()?.split(',').map(|l| l.replace('′', "'")).collect();
        all.iter().all(|l| !l.is_empty() && l.trim_end_matches('\'').chars().all(|c| c.is_ascii_digit())).then_some(all)?
    } else if acid.ends_with("dioate") && n == 1 {
        (1..=24).map(|l| l.to_string()).collect()
    } else {
        return None;
    };
    let free: Vec<String> = places.into_iter().filter(|p| !taken.contains(p)).collect();
    let with = |at: &str| format!("{} {at}-{}{}", &name[..k], &word[1..], &name[k + word.len()..]);
    if acid.ends_with("dioate") {
        return free.iter().map(|p| with(p)).find(|n| crate::names::name_to_structure(n).is_some());
    }
    // (Two free places of an acid for one hydrogen atom: the name does not say which.)
    (free.len() == n).then(|| with(&free.join(","))).filter(|n| crate::names::name_to_structure(n).is_some())
}

/// The acyl group between two units by its chain, "(1,4-dioxobutane-1,4-diyl)bis(azanide)", for
/// "butanedioylbis(azanide)".
fn dioxo_middle(name: &str, low: &str) -> Option<String> {
    let rest = low.strip_prefix("(1,")?;
    let (last, rest) = rest.split_once("-dioxo")?;
    let (chain, after) = rest.split_once(&format!("-1,{last}-diyl)"))?;
    const CHAINS: [&str; 9] = ["ethane", "propane", "butane", "pentane", "hexane", "heptane", "octane", "nonane", "decane"];
    let n = CHAINS.iter().position(|c| *c == chain)? + 2;
    (last.parse() == Ok(n) && (after.starts_with("bis(") || after.starts_with("di"))).then(|| format!("{chain}dioyl{}", &name[name.len() - after.len()..]))
}

/// "p-phenylenediacetamide", "N,N'-m-phenylenedimaleimide", "1,3-phenylenebismaleimide",
/// "p-phenylenediisocyanate": the places on the ring by numbers and the units as they are written now.
fn phenylene_pair(name: &str, low: &str) -> Option<String> {
    let front = ["n,n'-", "n,n′-"].iter().find(|w| low.starts_with(**w)).map_or(0, |w| w.len());
    let (letter, rest) = low[front..].split_once("-phenylene")?;
    let at = match letter {
        "o" => "1,2",
        "m" => "1,3",
        "p" => "1,4",
        "1,2" | "1,3" | "1,4" => letter,
        _ => return None,
    };
    let (many, unit) = ["di", "bis"].iter().find_map(|m| rest.strip_prefix(m).map(|u| (*m, u)))?;
    let bare = unit.strip_prefix('(').and_then(|u| u.strip_suffix(')')).unwrap_or(unit);
    if bare.is_empty() || !bare.chars().all(|c| c.is_ascii_alphabetic()) {
        return None;
    }
    let bare = &name[name.len() - unit.len() + usize::from(unit.starts_with('('))..][..bare.len()];
    let ends = |w: &str| bare.to_ascii_lowercase().ends_with(w);
    if front == 0 && (ends("isocyanate") || ends("isothiocyanate")) {
        return Some(format!("{at}-phenylene di{bare}"));
    }
    if !(ends("amide") || ends("imide") || ends("nitrile") && front == 0) {
        return None;
    }
    let units = if many == "di" { format!("di{bare}") } else { format!("bis({bare})") };
    let said = if front == 0 { format!("{at}-phenylene{units}") } else { format!("{}({at}-phenylene){units}", &name[..front]) };
    (said != name).then_some(said)
}

/// The thiosulfonic and thiosulfinic acids as sulfonothioic and sulfinothioic acids; an ester's
/// group is on the sulfur atom: "methyl methanethiosulfonate", "S-phenyl benzenethiosulfonate",
/// "potassium p-toluenethiosulfonate".
fn thiosulfonates(name: &str, low: &str) -> Option<String> {
    let (old, new) = [
        ("thiosulfonate", "sulfonothioate"),
        ("thiosulfinate", "sulfinothioate"),
        ("thiosulfonic acid", "sulfonothioic s-acid"),
        ("thiosulfinic acid", "sulfinothioic s-acid"),
    ]
    .into_iter()
    .find(|x| low.ends_with(x.0))?;
    let head = &name[..name.len() - old.len()];
    let parent = head.rsplit(' ').next()?.to_lowercase();
    if !["ane", "ene", "ine", "ole", "ane-1-", "ene-1-"].iter().any(|e| parent.ends_with(e)) {
        return None;
    }
    let head = match head.to_lowercase().strip_suffix("toluene").map(str::len) {
        Some(k) if head[..k].ends_with("p-") || head[..k].ends_with("4-") => format!("{}4-methylbenzene", &head[..k - 2]),
        Some(_) => return None,
        None => head.to_string(),
    };
    let new = new.replace("s-acid", "S-acid");
    let group = head.split(' ').next().filter(|g| head.contains(' ') && (g.ends_with("yl") || g.ends_with(')')) && !g.starts_with(['S', 's', 'O', 'o']) && !g.starts_with("di"));
    Some(match group {
        Some(_) => format!("S-{head}{new}"),
        None => format!("{head}{new}"),
    })
}

/// "N-benzyliminodiacetic acid", "diethyl N-(2-hydroxyethyl)iminodiacetate", "methyliminodiacetic
/// acid": the group is on the nitrogen atom. The anhydride is a ring: "N-methyliminodiacetic
/// anhydride".
fn iminodiacetates(name: &str, low: &str) -> Option<String> {
    let k = low.rfind("iminodiacet").filter(|_| low.len() == name.len())?;
    let start = crate::phosphorus::split_words(&low[..k]).last().filter(|_| !low[..k].ends_with(' ')).map_or(k, |w| k - w.len());
    let group = &name[start..k];
    let ring = matches!(&low[k + "iminodiacet".len()..], "ic anhydride" | "ic acid anhydride");
    if ring && group.is_empty() {
        return (start == 0).then(|| "morpholine-2,6-dione".to_string());
    }
    let group = group.strip_prefix("N-").or_else(|| group.strip_prefix("n-")).unwrap_or(group);
    let inner = group.strip_prefix('(').and_then(|g| g.strip_suffix(')')).unwrap_or(group);
    if !inner.ends_with("yl") || inner.contains(['[', '{', ' ']) {
        return None;
    }
    if ring {
        return Some(format!("{}4-({inner})morpholine-2,6-dione", &name[..start]));
    }
    if low[k..].contains("anhydride") {
        return None;
    }
    let unit = if inner.starts_with(|c: char| c.is_ascii_alphabetic()) && !inner.contains(['-', '(']) { format!("({inner}azanediyl)") } else { format!("[({inner})azanediyl]") };
    Some(format!("{}2,2'-{unit}diacet{}", &name[..start], &name[k + "iminodiacet".len()..]))
}

/// The esters of a diol that an acid with one centre closes to a ring, with the older word for the
/// diol's group: "ethylene sulfite", "methyl ethylene phosphate", "o-phenylene chlorophosphite".
fn glycol_esters(name: &str, low: &str) -> Option<String> {
    let words = crate::phosphorus::split_words(low);
    let (acid, front) = words.split_last().filter(|x| !x.1.is_empty() && x.1.len() < 3)?;
    let acid = match *acid {
        "chlorophosphate" => "phosphorochloridate",
        "chlorophosphite" => "phosphorochloridite",
        "chlorothiophosphate" | "thiophosphorochloridate" => "phosphorochloridothioate",
        "fluorophosphate" => "phosphorofluoridate",
        "sulphate" => "sulfate",
        "sulphite" => "sulfite",
        a if ["sulfate", "sulfite", "phosphate", "phosphite", "phosphorochloridate", "phosphorochloridite", "phosphorofluoridate", "phosphorobromidate", "phosphorochloridothioate"].contains(&a) => a,
        a if ["phosphonate", "phosphonite", "boronate"].iter().any(|e| a.strip_suffix(e).is_some_and(|h| h.ends_with("yl") || h.ends_with(')'))) => a,
        _ => return None,
    };
    let group = |w: &str| {
        Some(match w {
            "ethylene" | "1,2-ethylene" => "ethane-1,2-diyl",
            "propylene" | "1,2-propylene" => "propane-1,2-diyl",
            "trimethylene" | "1,3-propylene" => "propane-1,3-diyl",
            "o-phenylene" | "1,2-phenylene" | "catechol" => "benzene-1,2-diyl",
            _ => return None,
        })
    };
    let at = front.iter().position(|w| group(w).is_some())?;
    // ("Catechol sulfate" is met as the name of the ester with one hydroxy group left.)
    if front[at] == "catechol" && matches!(acid, "sulfate" | "phosphate") {
        return None;
    }
    // (A phosphate or phosphite needs a word for its third place, but for the ion of the ring.)
    let other = front.iter().enumerate().find(|x| x.0 != at).map(|x| *x.1);
    if other.is_some() != matches!(acid, "phosphate" | "phosphite") && !(acid == "phosphate" && other.is_none()) {
        return None;
    }
    let other = other.map_or(String::new(), |w| {
        let k = low.find(w).unwrap_or(0);
        format!("{} ", &name[k..k + w.len()])
    });
    Some(format!("{other}{} {acid}", group(front[at])?))
}

/// The metal salts of the diesters of sulfosuccinic acid: "sodium diethyl sulfosuccinate",
/// "diethyl sodium sulfosuccinate".
fn sulfosuccinates(_: &str, low: &str) -> Option<String> {
    let front = low.strip_suffix(" sulfosuccinate")?;
    let words = crate::phosphorus::split_words(front);
    let metal = |w: &str| ["sodium", "potassium", "lithium", "ammonium"].contains(&w);
    let (m, group) = match words[..] {
        [a, b] if metal(a) => (a, b),
        [a, b] if metal(b) => (b, a),
        _ => return None,
    };
    (group.starts_with("di") || group.starts_with("bis(")).then(|| format!("{m} 1,4-{group} 2-sulfonatobutanedioate"))
}

/// "p-phenylenediacetic acid", "m-phenylenedipropionic acid": the places by numbers.
fn phenylene_diacid(name: &str, low: &str) -> Option<String> {
    let (letter, rest) = low.split_once("-phenylenedi")?;
    // The esters of such an acid have two groups before: "dimethyl 1,4-phenylenediacetate". (In
    // one word without them it is the ion, or the ester of the diol.)
    let (group, letter) = letter.rsplit_once(' ').map_or(("", letter), |x| x);
    let at = match letter {
        "o" => "1,2",
        "m" => "1,3",
        "p" => "1,4",
        "1,2" | "1,3" | "1,4" if rest.starts_with("oxydi") || !group.is_empty() || rest.ends_with("yl chloride") => letter,
        _ => return None,
    };
    let of_diester = |g: &str| ["di", "bis("].iter().any(|m| g.starts_with(m)) && !g.contains(' ') && (g.ends_with("yl") || g.ends_with("yl)"));
    if rest == "acetate" && of_diester(group) {
        return Some(format!("{} 2,2'-({at}-phenylene)diacetate", &name[..group.len()]));
    }
    if !group.is_empty() {
        return None;
    }
    if matches!(rest, "acetyl chloride" | "acetyl dichloride") {
        return Some(format!("2,2'-({at}-phenylene)diacetyl chloride"));
    }
    if let Some(acid) = rest.strip_prefix("oxydi").filter(|a| a.ends_with("ic acid")) {
        let n = ["acetic", "propionic", "propanoic", "butyric", "butanoic"].iter().position(|w| acid == format!("{w} acid"))?;
        // (The ring's oxygen atoms are on the last atom of the chain, which acetic acid alone has once.)
        return (n == 0).then(|| format!("2,2'-({at}-phenylenedioxy)di{acid}"));
    }
    (rest.ends_with("ic acid") && !rest.starts_with("ox")).then(|| format!("{at}{}", &name[letter.len()..]))
}

/// "diethyl thiophosphoryl chloride", in trade for the chloride of the thiophosphoric diester:
/// "O,O-diethyl phosphorochloridothioate".
fn thiophosphoryl_chloride(name: &str, low: &str) -> Option<String> {
    let h = low.strip_suffix(" thiophosphoryl chloride").or_else(|| low.strip_suffix("thiophosphoryl chloride"))?;
    let groups = h.trim_end();
    let groups = groups.strip_prefix("o,o-").or_else(|| groups.strip_prefix("o,o'-")).unwrap_or(groups);
    let two = groups.starts_with("di") || groups.starts_with("bis(");
    (two && group_end(groups)).then(|| format!("O,O-{} phosphorochloridothioate", &name[h.trim_end().len() - groups.len()..h.trim_end().len()]))
}

/// The ester of a phosphoric acid with three sulfur atoms and three like groups without their
/// letters has them on the sulfur atoms: "tributyl phosphorotrithioate".
fn on_three_sulfurs(name: &str, low: &str) -> Option<String> {
    let (groups, acid) = low.split_once(' ')?;
    let three = groups.strip_prefix("tri").or_else(|| groups.strip_prefix("tris(").and_then(|g| g.strip_suffix(')')))?;
    (matches!(acid, "phosphorotrithioate" | "trithiophosphate") && group_end(three)).then(|| format!("S,S,S-{} phosphorotrithioate", &name[..groups.len()]))
}

/// "Diethylphosphite", "bis(2-ethylhexyl)phosphite": the diester with a hydrogen atom on
/// phosphorus, as in two words, and not its anion.
fn one_word_phosphite(name: &str, low: &str) -> Option<String> {
    let groups = low.strip_suffix("phosphite")?;
    let two = groups.starts_with("di") || groups.starts_with("bis(");
    (two && !low.contains(' ') && group_end(groups)).then(|| format!("{} phosphite", &name[..groups.len()]))
}

/// Names that would be read as another compound, or without their configuration, as they stand:
/// "ethylenediacetate" as the ion of a diacid, "diethyl O,O'-(ethane-1,2-diyl)bis(phosphonate)"
/// with the chain on the phosphorus atoms, "1,1'-fumaroyldipiperidine" without its letter.
pub(crate) fn other_compound(name: &str, low: &str) -> Option<String> {
    if crate::smallacids::off() {
        return None;
    }
    group_on_centre(name, low).filter(|_| low.starts_with("mono")).or_else(|| on_three_sulfurs(name, low)).or_else(|| one_word_phosphite(name, low)).or_else(|| crate::oldphosphorus::chloro_diester(low)).or_else(|| crate::oldphosphorus::thiophosphinoyl(name, low)).or_else(|| chain_esters(name, low).filter(|_| !low.contains(' '))).or_else(|| crate::oldphosphorus::letters_of_centre(name, low)).or_else(|| butenedioyl(name, low))
}

/// The usual words for the two forms of butenedioic acid between like units keep their
/// configuration: "1,1'-fumaroyldipiperidine", "4,4'-maleoyldimorpholine".
fn butenedioyl(name: &str, low: &str) -> Option<String> {
    [("fumaroyl", "[(2E)-but-2-enedioyl]"), ("maleoyl", "[(2Z)-but-2-enedioyl]")].iter().find_map(|(old, new)| {
        let k = low.find(old).filter(|&k| k == 0 || low[..k].ends_with(['-', '(', '[']))?;
        let end = k + old.len();
        let marked = low[..k].ends_with(['(', '[']) && low[end..].starts_with([')', ']']);
        let after = &low[end + usize::from(marked)..];
        let (from, to) = if marked { (k - 1, end + 1) } else { (k, end) };
        ["di", "bis("].iter().any(|m| after.starts_with(m)).then(|| format!("{}{new}{}", &name[..from], &name[to..]))
    })
}

const CHAINS: [&str; 10] = ["methylene", "ethylene", "trimethylene", "tetramethylene", "pentamethylene", "hexamethylene", "heptamethylene", "octamethylene", "nonamethylene", "decamethylene"];

/// The ester of a diol in one word, "ethylenediacetate", "tetramethylenedimethanesulfonate",
/// "ethylenebis(methacrylate)", and the compounds named like one, "ethylenedibromide",
/// "hexamethylenediisocyanate": the chain in a word of its own.
fn chain_esters(name: &str, low: &str) -> Option<String> {
    let chain = CHAINS.iter().find(|w| low.starts_with(**w))?;
    let rest = &low[chain.len()..];
    // ("trimethylene dibromide", "methylenebis(thiocyanate)": groups on the chain.)
    const GROUPS: [(&str, &str); 8] = [("fluoride", "difluoro"), ("chloride", "dichloro"), ("bromide", "dibromo"), ("iodide", "diiodo"), ("isocyanate", "diisocyanato"), ("isothiocyanate", "diisothiocyanato"), ("thiocyanate", "bis(thiocyanato)"), ("azide", "diazido")];
    let one = rest.trim_start_matches(' ');
    let one = one.strip_prefix("di").or_else(|| one.strip_prefix("bis(").and_then(|r| r.strip_suffix(')'))).or_else(|| one.strip_prefix("bis"));
    if let Some(g) = one.and_then(|w| GROUPS.iter().find(|g| g.0 == w)) {
        const PARENTS: [&str; 10] = ["methane", "ethane", "propane", "butane", "pentane", "hexane", "heptane", "octane", "nonane", "decane"];
        let n = CHAINS.iter().position(|w| w == chain)?;
        return Some(if n == 0 { format!("{}methane", g.1) } else { format!("1,{}-{}{}", n + 1, g.1, PARENTS[n]) });
    }
    let acid = rest.strip_prefix("di").or_else(|| rest.strip_prefix("bis(").and_then(|r| r.strip_suffix(')'))).or_else(|| rest.strip_prefix("bis"))?;
    const ACIDS: [&str; 24] = [
        "acetate", "acrylate", "methacrylate", "propionate", "propanoate", "butyrate", "butanoate", "laurate", "myristate", "palmitate", "stearate", "oleate", "chloroacetate", "bromoacetate", "trifluoroacetate", "acetoacetate", "cyanoacetate",
        "mercaptoacetate", "thioglycolate", "methanesulfonate", "mesylate", "tosylate", "triflate", "nitrate",
    ];
    // (With the chain of one carbon atom "methylenedibenzoate" may be the ion of the diacid.)
    let more = *chain != "methylene" && ["benzoate", "benzenesulfonate", "toluenesulfonate", "nicotinate", "salicylate", "cinnamate"].contains(&acid);
    (ACIDS.contains(&acid) || more).then(|| format!("{} {}", &name[..chain.len()], &name[chain.len()..]))
}

/// A salt whose cations leave the acid no place for an ester group: the group in a word of its own
/// is on the acid's atom. "sodium diphenyl phosphinate", "disodium methyl arsonate", "monosodium
/// methyl arsonate" for the salt of methylarsonic acid that keeps a hydrogen atom.
fn group_on_centre(name: &str, low: &str) -> Option<String> {
    const METALS: [&str; 6] = ["sodium", "potassium", "lithium", "cesium", "caesium", "ammonium"];
    let words: Vec<&str> = low.split(' ').collect();
    let [cation, group, acid] = words[..] else { return None };
    let metal = METALS.iter().find(|m| cation.ends_with(**m))?;
    let times = &cation[..cation.len() - metal.len()];
    if !group_end(group) || group.starts_with("o-") || group.starts_with("s-") {
        return None;
    }
    let (n, g) = (cation.len() + 1, cation.len() + 1 + group.len());
    let joined = || format!("{}{}", &name[n..g], &name[g + 1..]);
    match (times, acid) {
        ("", "phosphinate" | "arsinate" | "stibinate" | "borinate" | "phosphinothioate" | "phosphinodithioate" | "phosphinite") => Some(format!("{} {}", &name[..cation.len()], joined())),
        ("di", "phosphonate" | "arsonate" | "stibonate" | "boronate" | "phosphonothioate" | "phosphonodithioate" | "phosphonite" | "arsonite") => Some(format!("{} {}", &name[..cation.len()], joined())),
        ("mono", "arsonate") => Some(format!("{metal} hydrogen {}", joined())),
        _ => None,
    }
}

/// Two like benzene rings on one centre, "thiodi-p-phenylene" for "thiodi-4,1-phenylene".
fn two_phenylenes(name: &str, low: &str) -> Option<String> {
    [("di-p-phenylene", "di-4,1-phenylene"), ("di-m-phenylene", "di-3,1-phenylene"), ("di-o-phenylene", "di-2,1-phenylene")].iter().find_map(|(old, new)| {
        let k = low.find(old).filter(|&k| ["thio", "oxy", "sulfonyl", "sulfinyl", "imino", "methylene", "ethylene", "idene", "carbonyl"].iter().any(|w| low[..k].ends_with(w)))?;
        Some(format!("{}{new}{}", &name[..k], &name[k + old.len()..]))
    })
}

/// The group of a chain with an oxygen, sulfur or nitrogen atom at both ends, without its marks:
/// "2,2'-ethylenedioxydiethanol" for "2,2'-(ethylenedioxy)diethanol".
fn chain_with_two(name: &str, low: &str) -> Option<String> {
    CHAINS.iter().filter(|w| low.contains(**w)).find_map(|chain| {
        let k = low.find(chain).filter(|&k| k == 0 || low[..k].ends_with('-'))?;
        let rest = &low[k + chain.len()..];
        let group = ["dioxy", "dithio", "diimino", "dinitrilo", "diseleno"].iter().find(|g| rest.starts_with(**g))?;
        let after = &rest[group.len()..];
        let end = k + chain.len() + group.len();
        // (A number or a ring in front is another matter: "3,4-ethylenedioxythiophene".)
        (["di", "bis", "tetra", "tetrakis"].iter().any(|m| after.starts_with(m)) && !after.starts_with("dioxy")).then(|| format!("{}({}){}", &name[..k], &name[k..end], &name[end..]))
    })
}

/// The esters of thiosulfuric acid: "sodium S-ethyl thiosulfate" for "sodium S-ethyl
/// sulfurothioate", "S-(2-aminoethyl)thiosulfuric acid" for "S-(2-aminoethyl) hydrogen
/// sulfurothioate" (P-67.1.2.4.1.1).
fn thiosulfuric(name: &str, low: &str) -> Option<String> {
    let (k, acid) = [(" thiosulfate", false), (" thiosulfuric acid", true), ("thiosulfuric acid", true)].iter().find_map(|w| low.strip_suffix(w.0).map(|h| (h.len(), w.1)))?;
    let head = &low[..k];
    // (The letter says that a group is on it: "sodium thiosulfate" is the salt.)
    let from = [" s-", " o-"].iter().filter_map(|l| head.rfind(l)).max().map(|k| k + 1).or_else(|| (head.starts_with("s-") || head.starts_with("o-")).then_some(0))?;
    let group = head[from..].trim_end_matches(" hydrogen");
    if !group_end(group) || acid && head.contains("hydrogen") {
        return None;
    }
    Some(if acid { format!("{} hydrogen sulfurothioate", &name[..k]) } else { format!("{} sulfurothioate", &name[..k]) })
}

/// "ethylsulfuric acid", "lauryl sulfuric acid": the half ester, for the acid has no other place
/// for a group (P-67.1.3.2), as with "butylphosphoric acid".
fn alkylsulfuric(name: &str, low: &str) -> Option<String> {
    if crate::smallacids::off() {
        return None;
    }
    let group = low.strip_suffix("sulfuric acid").or_else(|| low.strip_suffix("sulphuric acid"))?.trim_end();
    let group = group.strip_prefix("mono").map_or(group, |g| g.trim_start_matches('-'));
    let from = low.find(group)?;
    // (Not "ethylmethylsulfuric acid", which says nothing.)
    let plain = group.contains(|c: char| c.is_ascii_digit() || c == '(') || group.matches("yl").count() == 1;
    (plain && (group.ends_with("yl") || group.ends_with("yl)")) && !group.contains(' ') && crate::readmore::groups_of_ester(group) == 1).then(|| format!("{} hydrogen sulfate", &name[from..from + group.len()]))
}

pub(crate) fn said(name: &str) -> Option<String> {
    let low = name.to_ascii_lowercase();
    RULES.iter().find_map(|r| r(name, &low)).filter(|n| n != name)
}

/// Whether a text ends as the name of a group does.
fn group_end(t: &str) -> bool {
    t.ends_with(['l', ')', ']', '}'])
}

/// Whether enclosing marks go round the whole text.
fn enclosed(t: &str) -> bool {
    t.starts_with(['(', '[', '{']) && level_end(t, 1) + 1 == t.len()
}

/// "hexamethylphosphoric acid triamide", "diphenylphosphinic acid hydrazide": the class follows
/// the acid's own word (P-67.1.2.6).
fn acid_class(name: &str, low: &str) -> Option<String> {
    const CLASSES: [(&str, usize); 6] = [("amide", 1), ("diamide", 2), ("triamide", 3), ("hydrazide", 1), ("dihydrazide", 2), ("trihydrazide", 3)];
    const ACIDS: [(&str, &str); 14] = [
        ("thiophosphoric", "phosphorothioic"), ("thiophosphonic", "phosphonothioic"), ("thiophosphinic", "phosphinothioic"),
        ("phosphoric", "phosphoric"), ("phosphorous", "phosphorous"), ("phosphonic", "phosphonic"), ("phosphonous", "phosphonous"), ("phosphinic", "phosphinic"), ("phosphinous", "phosphinous"),
        ("phosphorothioic", "phosphorothioic"), ("phosphonothioic", "phosphonothioic"), ("phosphinothioic", "phosphinothioic"), ("arsonic", "arsonic"), ("arsinic", "arsinic"),
    ];
    let (acid, class) = low.rsplit_once(" acid ").or_else(|| low.rsplit_once(' ').filter(|x| x.0.contains("ylthiophosph")))?;
    let (_, n) = CLASSES.iter().find(|c| c.0 == class)?;
    let (word, new) = ACIDS.iter().find(|a| acid.ends_with(a.0))?;
    let head = &name[..acid.len() - word.len()];
    // Phosphoric acid with groups and fewer than three amide groups is an ester of its other
    // hydroxy groups: "diphenylphosphoric acid amide" is diphenyl phosphoramidate.
    if ["phosphoric", "phosphorothioic"].contains(new) && *n < 3 && !head.is_empty() {
        let on_o = ["O,O-", "o,o-", "O-", "o-"].iter().find_map(|m| head.strip_prefix(m)).unwrap_or(head);
        let groups = crate::phosphorus::groups(&on_o.to_ascii_lowercase(), None)?;
        if groups.len() + n != 3 || !on_o.trim_end_matches([')', ']', '}']).ends_with("yl") {
            return None;
        }
        let thio = new.ends_with("thioic");
        let places = if !thio { "" } else if groups.len() == 2 { "O,O-" } else { "O-" };
        let acid = match (*n, class.ends_with("amide"), thio) {
            (1, true, false) => "phosphoramidate",
            (2, true, false) => "phosphorodiamidate",
            (1, true, true) => "phosphoramidothioate",
            (2, true, true) => "phosphorodiamidothioate",
            (1, false, false) => "phosphorohydrazidate",
            _ => return None,
        };
        return Some(format!("{places}{on_o} {acid}"));
    }
    Some(format!("{head}{new} {class}"))
}

/// Iodine with two groups in enclosing marks: "(diacetoxyiodo)benzene", "1-[bis(trifluoro-
/// acetoxy)iodo]-4-methylbenzene", "(dichloroiodo)benzene" (P-68.5.1).
fn groups_on_iodine(name: &str, low: &str) -> Option<String> {
    low.match_indices("iodo").find_map(|(k, w)| {
        let end = k + w.len();
        let close = low[end..].chars().next().filter(|c| matches!(c, ')' | ']' | '}'))?;
        let open = low[..k].char_indices().rev().scan(0i32, |depth, (i, c)| {
            *depth += matches!(c, ')' | ']' | '}') as i32 - matches!(c, '(' | '[' | '{') as i32;
            Some((i, c, *depth))
        });
        let (open, mark) = open.into_iter().find(|x| x.2 < 0).map(|x| (x.0, x.1))?;
        let inner = &low[open + 1..k];
        let pair = matches!((mark, close), ('(', ')') | ('[', ']') | ('{', '}'));
        let two = pair && !inner.ends_with('-') && crate::phosphorus::groups(inner, None).is_some_and(|g| g.len() == 2);
        two.then(|| format!("{}-λ³-iodanyl{}", &name[..k], &name[end..]))
    })
}

/// "diacetoxyiodobenzene", "bis(trifluoroacetoxy)iodobenzene": acyloxy groups without a number
/// stand on the iodine atom.
fn acyloxy_iodo(name: &str, low: &str) -> Option<String> {
    const HEADS: [&str; 7] = [
        "diacetoxyiodo", "bis(acetoxy)iodo", "bis(acetyloxy)iodo", "bis(trifluoroacetoxy)iodo", "di(trifluoroacetoxy)iodo", "hydroxy(tosyloxy)iodo", "bis(pivaloyloxy)iodo",
    ];
    let k = low.find("iodo")?;
    let from = low[..k].rfind(' ').map_or(0, |s| s + 1);
    let word = &low[from..];
    let head = HEADS.iter().find(|h| word.starts_with(**h) && word[h.len()..].starts_with(|c: char| c.is_ascii_alphabetic()))?;
    let two = head.strip_suffix("iodo")?;
    let two = two.strip_prefix("di").filter(|_| !two.starts_with("di(")).map_or(two.to_string(), |g| format!("bis({g})"));
    Some(format!("{}[{two}-λ³-iodanyl]{}", &name[..from], &name[from + head.len()..]))
}

/// "phenyliodine(III) diacetate", "(4-nitrophenyl)iodine bis(trifluoroacetate)", "p-tolyl-
/// iodine(III) difluoride": the λ³-iodanes by the class of their esters and halides. The common
/// "phenyliodonium diacetate" is the same compound, being no iodonium salt.
fn iodine_ester(name: &str, low: &str) -> Option<String> {
    let (head, class) = low.rsplit_once(' ')?;
    let group = ["iodine(iii)", "iodine", "iodonium"].iter().find_map(|e| head.strip_suffix(e))?;
    if !group_end(group) || group.starts_with("di") || group.starts_with("bis") {
        return None;
    }
    let group = &name[..group.len()];
    let bare = if enclosed(group) { &group[1..group.len() - 1] } else { group };
    let marked = if bare.contains(|c: char| !c.is_ascii_alphabetic()) { format!("({bare})") } else { bare.to_string() };
    match class {
        "diacetate" => Some(format!("{marked}-λ³-iodanediyl diacetate")),
        "bis(trifluoroacetate)" | "di(trifluoroacetate)" | "ditrifluoroacetate" => Some(format!("{marked}-λ³-iodanediyl bis(trifluoroacetate)")),
        "dichloride" => Some(format!("dichloro({bare})-λ³-iodane")),
        "difluoride" => Some(format!("difluoro({bare})-λ³-iodane")),
        _ => None,
    }
}

/// "ethyl oxalyl chloride", "methyl malonyl chloride", "monomethyl adipoyl chloride": the
/// chloride of a half ester, with the ester's group as a word of its own.
fn half_chloride(_: &str, low: &str) -> Option<String> {
    const ACYLS: &[(&str, &str)] = &[
        ("oxalyl", "chloro(oxo)acetate"),
        ("malonyl", "3-chloro-3-oxopropanoate"),
        ("succinyl", "4-chloro-4-oxobutanoate"),
        ("glutaryl", "5-chloro-5-oxopentanoate"),
        ("adipoyl", "6-chloro-6-oxohexanoate"),
        ("adipyl", "6-chloro-6-oxohexanoate"),
        ("pimeloyl", "7-chloro-7-oxoheptanoate"),
        ("suberoyl", "8-chloro-8-oxooctanoate"),
        ("azelaoyl", "9-chloro-9-oxononanoate"),
        ("sebacoyl", "10-chloro-10-oxodecanoate"),
    ];
    let ws: Vec<&str> = low.split(' ').collect();
    let [group, acyl, "chloride" | "monochloride"] = ws[..] else { return None };
    let group = group.strip_prefix("mono").unwrap_or(group);
    let (_, ester) = ACYLS.iter().find(|a| a.0 == acyl)?;
    group.ends_with("yl").then(|| format!("{group} {ester}"))
}

/// "cyclohexylsulfamic acid", "sodium cyclohexylsulfamate", "ethyl dimethylsulfamate": the only
/// place for a group is the nitrogen atom.
fn sulfamic(name: &str, low: &str) -> Option<String> {
    let head = ["sulfamic acid", "sulfamate"].iter().find_map(|e| low.strip_suffix(e))?;
    let at = head.rfind(' ').map_or(0, |k| k + 1);
    let on_n = &head[at..];
    if !group_end(on_n) || on_n.starts_with("n-") || on_n.starts_with("n,n") {
        return None;
    }
    let mut groups = crate::phosphorus::groups(on_n, None)?;
    groups.sort();
    let locants = match &groups[..] {
        [_] => "N-",
        [a, b] if a == b => "N,N-",
        _ => return None,
    };
    Some(format!("{}{locants}{}", &name[..at], &name[at..]))
}

/// Hydrazides by older words: "adipic dihydrazide", "oxalyl dihydrazide", "thiobenzhydrazide",
/// "p-toluenesulfonhydrazide", "diphenylphosphinohydrazide".
fn hydrazides(name: &str, low: &str) -> Option<String> {
    let end = |old: &str, new: &str| low.strip_suffix(old).map(|h| format!("{}{new}", &name[..h.len()]));
    const DIBASIC: [&str; 27] = [
        "oxal", "malon", "succin", "glutar", "adip", "pimel", "suber", "azela", "sebac", "phthal", "male", "fumar", "tartar", "itacon", "diglycol", "dio", "dicarboxyl", "carbon",
        "mal", "citracon", "mesacon", "camphor", "aspart", "glutam", "diacet", "dipropion", "disulfon",
    ];
    if let Some(n) = end("ic dihydrazide", "ic acid dihydrazide").filter(|_| DIBASIC.iter().any(|a| low.ends_with(&format!("{a}ic dihydrazide")))).or_else(|| end("sulfonhydrazide", "sulfonohydrazide")) {
        return Some(n);
    }
    if let Some(n) = end("phosphinohydrazide", "phosphinic hydrazide").filter(|n| !n.starts_with("phosphinic")) {
        return Some(n);
    }
    for old in ["thiobenzhydrazide", "thiobenzohydrazide", "thiobenzoic acid hydrazide", "thiobenzoic hydrazide"] {
        if low == old {
            return Some("benzenecarbothiohydrazide".into());
        }
        // ("4-Methylthiobenzhydrazide" is the hydrazide of 4-(methylsulfanyl)benzoic acid.)
        if let Some(n) = end(old, "benzene-1-carbothiohydrazide").filter(|_| !low.ends_with(&format!("yl{old}"))) {
            return Some(n);
        }
    }
    const ACYLS: &[(&str, &str)] = &[
        ("oxalyl", "oxalohydrazide"),
        ("malonyl", "propanedihydrazide"),
        ("succinyl", "butanedihydrazide"),
        ("glutaryl", "pentanedihydrazide"),
        ("adipoyl", "hexanedihydrazide"),
        ("adipyl", "hexanedihydrazide"),
        ("sebacoyl", "decanedihydrazide"),
        ("phthaloyl", "benzene-1,2-dicarbohydrazide"),
        ("isophthaloyl", "benzene-1,3-dicarbohydrazide"),
        ("terephthaloyl", "benzene-1,4-dicarbohydrazide"),
    ];
    let acyl = low.strip_suffix("dihydrazide")?.trim_end();
    ACYLS.iter().find(|a| a.0 == acyl).map(|a| a.1.to_string())
}

/// "4-methyldithiobenzoic acid", "cumyl dithiobenzoate", "benzyl phenyldithioacetate".
fn dithio_acids(name: &str, low: &str) -> Option<String> {
    const ENDS: &[(&str, &str, &str)] = &[
        ("dithiobenzoic acid", "benzenecarbodithioic acid", "benzene-1-carbodithioic acid"),
        ("dithiobenzoate", "benzenecarbodithioate", "benzene-1-carbodithioate"),
        ("dithioacetic acid", "ethanedithioic acid", "ethanedithioic acid"),
        ("dithioacetate", "ethanedithioate", "ethanedithioate"),
        ("dithiopropionic acid", "propanedithioic acid", "propanedithioic acid"),
        ("dithiopropionate", "propanedithioate", "propanedithioate"),
    ];
    let (head, bare, on_ring) = ENDS.iter().find_map(|e| low.strip_suffix(e.0).map(|h| (h, e.1, e.2)))?;
    let alone = head.is_empty() || head.ends_with(' ');
    // "3-(2-pyridyl)dithiopropionic acid", of the crosslinkers, is a disulfide, as is
    // "3-methyldithiopropionic acid": a dithio acid would have the longer chain in its name.
    let at = head.rfind(' ').map_or(0, |k| k + 1);
    // (With an aryl group it is the dithio acid it says: "2-phenyldithiopropionate".)
    let own = &head[at..];
    let aryl = ["phenyl", "tolyl", "naphthyl", "anisyl", "xylyl", "mesityl"].iter().any(|a| own.trim_end_matches([')', ']', '}']).ends_with(a));
    if !alone && !bare.starts_with("benzene") && !aryl {
        let (place, group) = own.split_once('-').filter(|p| !p.0.is_empty() && p.0.chars().all(|c| c.is_ascii_digit()) && (group_end(p.1) || p.1.ends_with(['o', 'y'])))?;
        let (acid, last) = if bare.starts_with("ethane") { ("acet", "2") } else { ("propano", "3") };
        // (A group in the middle of the chain, or one that makes no disulfide, is one of the
        // dithio acid.)
        if !group_end(group) || place != last && !group.contains("pyrid") {
            return Some(format!("{}{bare}", &name[..head.len()]));
        }
        return Some(format!("{}{place}-[{group}disulfanyl]{acid}{}", &name[..at], if low.ends_with("acid") { "ic acid" } else { "ate" }));
    }
    (alone || group_end(head) || head.ends_with(['o', 'y'])).then(|| format!("{}{}", &name[..head.len()], if alone { bare } else { on_ring }))
}

/// "3-(2-pyridyldithio)propionic acid", "2-(methyldithio)ethanol": a group ending in a disulfide.
fn disulfides(name: &str, low: &str) -> Option<String> {
    // "4-(2-pyridyl)dithiobutyric acid", of the crosslinkers.
    if let Some(k) = low.find(")dithio").filter(|&k| low[..k].ends_with("yl")) {
        let open = low[..k].rfind('(')?;
        let acid = &low[k + ")dithio".len()..];
        let chain = ["butyr", "butan", "valer", "pentan", "hexan", "capro", "octan", "undecan"].iter().any(|a| acid.starts_with(a));
        if chain && low[open..k].contains("pyrid") && low[..open].ends_with('-') {
            return Some(format!("{}[{}disulfanyl]{}", &name[..open], &name[open..=k], &name[k + ")dithio".len()..]));
        }
    }
    let k = [")", "]", "}"].iter().find_map(|m| low.find(&format!("yldithio{m}")))? + "yl".len();
    Some(format!("{}disulfanyl{}", &name[..k], &name[k + "dithio".len()..]))
}

/// Esters of peroxy acids by older words: "di-tert-butyl peroxyoxalate", "tert-butyl peroxy-2-
/// ethylhexanoate", "diisopropyl peroxydicarbonate", "tert-butylperoxy isopropyl carbonate".
fn peroxy_esters(name: &str, low: &str) -> Option<String> {
    let (groups, acid) = low.rsplit_once(' ')?;
    let written = &name[..groups.len()];
    if ["carbonate", "monoperoxycarbonate", "peroxycarbonate"].contains(&acid) {
        // Which of the two groups is on the peroxy side is said only by the word itself.
        let (a, b) = groups.split_once("peroxy")?;
        let (a, b) = (a.trim_end(), b.trim_start());
        let both = !a.is_empty() && !b.is_empty() && group_end(a) && group_end(b) && !a.contains(' ') && !b.contains(' ');
        return both.then(|| format!("OO-{a} O-{b} carbonoperoxoate"));
    }
    let two = groups.starts_with("di") || groups.starts_with("bis(") || groups.starts_with("bis[");
    match acid {
        "peroxyoxalate" | "diperoxyoxalate" | "monoperoxyoxalate" | "peroxalate" if two && acid != "monoperoxyoxalate" => return Some(format!("{written} ethanediperoxoate")),
        "peroxydicarbonate" | "peroxodicarbonate" => return Some(format!("{written} 2-peroxydicarbonate")),
        _ => {}
    }
    if groups.contains(' ') || two {
        return None;
    }
    let acid = acid.strip_prefix("peroxy")?;
    let acid = acid.strip_prefix('-').unwrap_or(acid);
    const ACYLS: &[(&str, &str)] = &[
        ("isobutyrate", "2-methylpropanoyl"),
        ("butyrate", "butanoyl"),
        ("propionate", "propanoyl"),
        ("laurate", "dodecanoyl"),
        ("isovalerate", "3-methylbutanoyl"),
        ("valerate", "pentanoyl"),
        ("anoate", "anoyl"),
    ];
    let (head, acyl) = ACYLS.iter().find_map(|a| acid.strip_suffix(a.0).map(|h| (h, a.1)))?;
    Some(format!("{head}{acyl} {written} peroxide"))
}

/// Groups under usual names: "N-succinimidyl benzoate", "cumyl acetate", the azabenzotriazolyl
/// group of the coupling reagents.
fn group_words(name: &str, low: &str) -> Option<String> {
    const SUCCINIMIDYL: &str = "2,5-dioxopyrrolidin-1-yl";
    const AZA: &str = "3H-[1,2,3]triazolo[4,5-b]pyridin-3-yl";
    const GROUPS: &[(&str, &str)] = &[
        ("n-hydroxysuccinimidyl", SUCCINIMIDYL),
        ("n-succinimidyl", SUCCINIMIDYL),
        ("succinimidyl", SUCCINIMIDYL),
        ("1h-7-azabenzotriazol-1-yl", AZA),
        ("7-azabenzotriazol-1-yl", AZA),
        ("7-azabenzotriazole-1-yl", AZA),
        ("cumyl", "2-phenylpropan-2-yl"),
        ("2-cyano-2-propyl", "2-cyanopropan-2-yl"),
        ("2-cyanoprop-2-yl", "2-cyanopropan-2-yl"),
    ];
    for (old, new) in GROUPS {
        let Some(k) = low.find(old) else { continue };
        let (before, after) = (&low[..k], &low[k + old.len()..]);
        let opens = |t: &str| t.is_empty() || t.ends_with([' ', '(', '[', '{']);
        // "N,N'-disuccinimidyl carbonate", "dicumyl peroxide".
        let two = ["n,n'-di", "di"].iter().find_map(|m| before.strip_suffix(m)).filter(|b| opens(b));
        // (On a carbon atom of the ring where a number stands before it, "3-succinimidyl".)
        let numbered = before.strip_suffix('-').is_some_and(|b| b.ends_with(|c: char| c.is_ascii_digit()));
        // ("4-Cumylphenol" has the whole group there.)
        if two.is_none() && (numbered && *new == SUCCINIMIDYL || !opens(before) && !before.ends_with('-')) || after.starts_with("idene") {
            continue;
        }
        let whole = opens(before) && (after.is_empty() || after.starts_with([' ', ')', ']', '}']));
        // "N-succinimidyl-4-iodobenzoate", "cumyl-benzoate": an ester with a hyphen for its space.
        let own = after.split(' ').next().unwrap_or("");
        if before.is_empty() && two.is_none() && own.ends_with("ate") && (own.starts_with('-') || *new == SUCCINIMIDYL) {
            return Some(format!("{new} {}", name[k + old.len()..].trim_start_matches('-')));
        }
        let text = match two {
            Some(_) => format!("bis({new})"),
            None if whole => new.to_string(),
            None => format!("({new})"),
        };
        return Some(format!("{}{text}{}", &name[..two.map_or(k, str::len)], &name[k + old.len()..]));
    }
    None
}

/// "sodium methylate", "potassium tert-butylate".
fn alkoxides(_: &str, low: &str) -> Option<String> {
    const METALS: [&str; 14] =
        ["lithium", "sodium", "potassium", "rubidium", "caesium", "cesium", "magnesium", "calcium", "barium", "aluminium", "aluminum", "titanium", "titanium(iv)", "zirconium(iv)"];
    const WORDS: &[(&str, &str)] = &[
        ("methylate", "methanolate"),
        ("ethylate", "ethanolate"),
        ("propylate", "propan-1-olate"),
        ("isopropylate", "propan-2-olate"),
        ("butylate", "butan-1-olate"),
        ("tert-butylate", "2-methylpropan-2-olate"),
        ("t-butylate", "2-methylpropan-2-olate"),
        ("tert-amylate", "2-methylbutan-2-olate"),
        ("tert-pentoxide", "2-methylbutan-2-olate"),
        ("tert-amyloxide", "2-methylbutan-2-olate"),
    ];
    let (metal, word) = low.split_once(' ')?;
    let (_, new) = WORDS.iter().find(|w| w.0 == word)?;
    METALS.contains(&metal).then(|| format!("{metal} {new}"))
}

/// Whether a text is a list of locants of a ring: "1,4", "4a,8b".
fn ring_locants(t: &str) -> bool {
    !t.is_empty() && t.split(',').all(|l| l.starts_with(|c: char| c.is_ascii_digit()) && l.trim_start_matches(|c: char| c.is_ascii_digit()).chars().all(|c| c.is_ascii_lowercase()) && l.len() <= 4)
}

/// "1,4-epoxy-1,4-dihydronaphthalene", "6-bromo-1,4-methano-1,2,3,4-tetrahydronaphthalene":
/// the hydro prefixes stand before the bridge, which is next to the ring (P-31.1.4.3.4).
fn bridge_order(name: &str, low: &str) -> Option<String> {
    for word in ["methano", "etheno", "ethano", "propano", "epoxy", "epimino", "epithio", "epidioxy", "azano"] {
        let Some(k) = low.find(&format!("{word}-")) else { continue };
        let Some(head) = low[..k].strip_suffix('-') else { continue };
        let from = head.rfind(['-', ' ', '(', '[']).map_or(0, |i| i + 1);
        let at = &head[from..];
        let Some((places, rest)) = low[k + word.len() + 1..].split_once('-') else { continue };
        // (Not "4,5-epoxy-3,14-dihydroxy…".)
        let hydro = ["dihydro", "tetrahydro", "hexahydro", "octahydro", "decahydro", "dodecahydro"].iter().find(|h| rest.strip_prefix(**h).is_some_and(|r| !r.starts_with("xy")));
        let Some(hydro) = hydro.filter(|_| ring_locants(at) && at.contains(',') && ring_locants(places)) else { continue };
        let tail = &name[name.len() - (rest.len() - hydro.len())..];
        // (An indicated hydrogen that follows, "-1H-indene", is put right by `bridge_first`.)
        return Some(format!("{}{places}-{hydro}-{at}-{word}{tail}", &name[..from]));
    }
    None
}

/// Bridges of the index names: "1,2,3,4-tetrahydronaphthalen-1,4-imine", "10,11-dihydro-5H-
/// dibenzo[a,d]cyclohepten-5,10-imine".
fn ring_imine(name: &str, low: &str) -> Option<String> {
    let head = low.strip_suffix("-imine")?;
    let (ring, at) = head.rsplit_once('-')?;
    if at.split(',').count() != 2 || !ring_locants(at) || !ring.ends_with('n') {
        return None;
    }
    let after_hydro = ring.rfind("hydro")? + "hydro".len();
    // (The ring's name begins after its indicated hydrogen: "…-5H-dibenzo…".)
    let start = ring[after_hydro..].strip_prefix('-').and_then(|t| t.find("h-").filter(|&h| t[..h].chars().all(|c| c.is_ascii_digit())).map(|h| after_hydro + 1 + h + 2));
    let (cut, hyphen) = start.map_or((after_hydro, "-"), |s| (s, ""));
    Some(format!("{}{hyphen}{at}-epimino{}e", &name[..cut], &name[cut..ring.len()]))
}

/// "diphenyl phosphoryl chloride", "diethyl phosphoryl cyanide": with the esters' groups in a word
/// of their own it is the chloride of phosphoric acid, not of a phosphinic acid.
fn phosphoryl_chloride(_: &str, low: &str) -> Option<String> {
    const WORDS: [(&str, &str); 6] = [
        (" phosphoryl chloride", "phosphorochloridate"),
        (" phosphorochloride", "phosphorochloridate"),
        (" phosphoryl bromide", "phosphorobromidate"),
        (" phosphoryl fluoride", "phosphorofluoridate"),
        (" phosphoryl azide", "phosphorazidate"),
        (" phosphoryl cyanide", "phosphorocyanidate"),
    ];
    let (groups, ester_of) = WORDS.iter().find_map(|w| low.strip_suffix(w.0).map(|g| (g, w.1)))?;
    // ("Bis(dimethylamino) phosphoryl chloride" has its groups on phosphorus, "diphenylmethyl" is
    // one group.)
    let ester = groups.trim_end_matches([')', ']', '}']).ends_with("yl");
    let two = groups.starts_with("bis(") || groups.starts_with("di") && crate::phosphorus::groups(groups, None).is_some_and(|g| g.len() == 2);
    (two && ester && !groups.contains(' ')).then(|| format!("{groups} {ester_of}"))
}

/// Morphinan, whose own numbers are not those of the bridged phenanthrene it is: "17-methyl-
/// morphinan-3-ol", "3-methoxy-17-methylmorphinan".
fn morphinan(name: &str, low: &str) -> Option<String> {
    const PLACES: [(&str, &str); 19] = [
        ("1", "8"), ("2", "7"), ("3", "6"), ("4", "5"), ("5", "4"), ("6", "3"), ("7", "2"), ("8", "1"), ("9", "10"), ("10", "9"), ("11", "8a"), ("12", "4b"), ("13", "4a"), ("14", "10a"), ("15", "13"),
        ("16", "12"), ("17", "11"), ("n", "11"), ("N", "11"),
    ];
    let place = |l: &str| PLACES.iter().find(|p| p.0 == l).map(|p| p.1.to_string());
    let k = low.find("morphinan")?;
    let tail = &low[k + "morphinan".len()..];
    let ending = if tail.is_empty() {
        "e".to_string()
    } else {
        let (list, word) = tail.strip_prefix('-')?.split_once('-')?;
        let at: Vec<String> = list.split(',').map(place).collect::<Option<_>>()?;
        format!("{}-{}-{word}", if word.starts_with(['a', 'e', 'i', 'o', 'u', 'y']) { "" } else { "e" }, at.join(","))
    };
    let mut groups: Vec<Part> = if k == 0 { Vec::new() } else { parts(&name[..k])? };
    for p in &mut groups {
        p.at = p.at.iter().map(|l| place(l)).collect::<Option<_>>()?;
        if p.at.is_empty() {
            return None;
        }
    }
    // "7,8-Didehydro-4,5-epoxy-17-methylmorphinan-3,6-diol": the double bonds of the third ring
    // are those of the phenanthrene, and the bridge of oxygen goes next to the parent.
    let mut full = vec!["2", "1", "3", "4", "9", "10", "10a"];
    let mut open: Vec<usize> = Vec::new();
    for p in groups.iter().filter(|p| p.group.ends_with("dehydro")) {
        for l in &p.at {
            full.remove(full.iter().position(|x| x == l)?);
            open.push(["4", "3", "2", "1", "10a", "10", "9"].iter().position(|x| x == l)?);
        }
    }
    // (Each double bond between two neighbours.)
    open.sort();
    if open.len() % 2 == 1 || open.chunks(2).any(|x| x[1] != x[0] + 1) {
        return None;
    }
    groups.retain(|p| !p.group.ends_with("dehydro"));
    groups.sort_by_key(|p| p.group.contains("epoxy"));
    let head = joined(&groups);
    let many = [(6, "hexa"), (4, "tetra"), (2, "di")].iter().find(|m| m.0 + 1 == full.len())?.1;
    Some(format!("{head}{}{}-{many}hydro-{}H-10,4a-(azanoethano)phenanthren{ending}", if head.is_empty() { "" } else { "-" }, full[1..].join(","), full[0]))
}

/// "S-methylisothiourea hemisulfate": two molecules of the base with one of sulfuric acid.
fn hemisulfate(name: &str, low: &str) -> Option<String> {
    let base = ["hemisulfate salt", "hemisulfate", "hemisulphate"].iter().find_map(|e| low.strip_suffix(e)).and_then(|h| h.strip_suffix(' '))?;
    (!base.ends_with("ium")).then(|| format!("{}—sulfuric acid (2/1)", &name[..base.len()]))
}

/// "S-acetylthioglycolic acid", "ethyl S-benzylthioglycolate": a group on the sulfur atom of
/// sulfanylacetic acid.
fn thioglycolic(name: &str, low: &str) -> Option<String> {
    let (head, acid) = [("thioglycolic acid", "acetic acid"), ("thioglycolate", "acetate")].iter().find_map(|e| low.strip_suffix(e.0).map(|h| (h, e.1)))?;
    let at = head.rfind(' ').map_or(0, |k| k + 1);
    let group = head[at..].strip_prefix("s-").filter(|g| group_end(g))?;
    Some(format!("{}({}sulfanyl){acid}", &name[..at], &name[head.len() - group.len()..head.len()]))
}

/// "Dithiodipropionic acid", "didodecyl thiodipropionate": the sulfur atoms are at the ends.
fn thiodipropionic(name: &str, low: &str) -> Option<String> {
    let k = low.find("thiodipropion")?;
    let from = if low[..k].ends_with("di") { k - 2 } else { k };
    (from == 0 || low[..from].ends_with(' ')).then(|| format!("{}3,3'-{}", &name[..from], &name[from..]))
}

/// Single words: what each stands for, wherever it stands.
fn words(name: &str, low: &str) -> Option<String> {
    const WORDS: &[(&str, &str)] = &[
        ("dithiooxamide", "ethanedithioamide"),
        ("thiocarbonyldi", "carbonothioyldi"),
        ("2-mesitylenesulfon", "2,4,6-trimethylbenzene-1-sulfon"),
        ("mesitylenesulfon", "2,4,6-trimethylbenzene-1-sulfon"),
        ("4-toluenesulfin", "4-methylbenzenesulfin"),
        ("oxanilic acid", "anilino(oxo)acetic acid"),
        ("oxanilate", "anilino(oxo)acetate"),
        ("oximino", "(hydroxyimino)"),
        ("glyoxalate", "glyoxylate"),
        ("ketomalonate", "oxopropanedioate"),
        ("ketomalonic acid", "oxopropanedioic acid"),
        ("2-tetrazene", "tetraaz-2-ene"),
        ("(4-iodoacetyl)aminobenzo", "4-[(iodoacetyl)amino]benzo"),
        ("4-(iodoacetyl)aminobenzo", "4-[(iodoacetyl)amino]benzo"),
    ];
    WORDS.iter().find_map(|(old, new)| {
        let k = low.find(old).filter(|&k| k == 0 || low[..k].ends_with("yl") || !low[..k].ends_with(|c: char| c.is_ascii_alphabetic()))?;
        Some(format!("{}{new}{}", &name[..k], &name[k + old.len()..]))
    })
}

/// "3,3'-dithiobis(succinimidyl propionate)", "4,4'-oxybis(methyl benzoate)", "3,3'-thiobis(methyl
/// propionate)": two esters whose acids are joined. (Where the places may be those of the
/// alcohol's group as well, "2,2'-thiobis(ethyl acetate)", the name is left as it is.)
fn joined_esters(low: &str) -> Option<String> {
    let k = low.find("bis(")?;
    let inner = low[k + "bis(".len()..].strip_suffix(')').filter(|t| !t.contains(['(', ')']))?;
    let word = ["dithio", "thio", "oxy", "methylene", "disulfanediyl", "sulfanediyl", "sulfonyl"].iter().find(|w| low[..k].ends_with(**w))?;
    let places = &low[..k - word.len()];
    let (group, acid) = inner.split_once(' ').filter(|x| x.0.ends_with("yl") && x.1.ends_with("ate") && !x.1.contains(' '))?;
    let active = group.ends_with("succinimidyl");
    let carbon = ["methyl", "ethyl", "propyl", "butyl"].iter().position(|g| *g == group).map(|n| n + 1);
    let first = places.chars().take_while(|c| c.is_ascii_digit()).collect::<String>().parse::<usize>().ok();
    let listed = places.strip_suffix('-').is_some_and(|p| p.chars().all(|c| c.is_ascii_digit() || matches!(c, ',' | '\'' | '′')));
    let sure = listed && first.is_some_and(|f| active || carbon.is_some_and(|n| f > n || acid.ends_with("benzoate")));
    // ("Dithiobis(succinimidyl propionate)" is one compound, whose places go without saying.)
    let places = if sure { places } else if places.is_empty() && active && acid == "propionate" { "3,3'-" } else { return None };
    // (In words that need no other rule.)
    let word = [("dithio", "disulfanediyl"), ("thio", "sulfanediyl")].iter().find(|w| w.0 == *word).map_or(*word, |w| w.1);
    let acid = [("propionate", "propanoate"), ("butyrate", "butanoate"), ("valerate", "pentanoate")].iter().find_map(|a| acid.strip_suffix(a.0).map(|h| format!("{h}{}", a.1))).unwrap_or_else(|| acid.to_string());
    let groups = if active { "bis(2,5-dioxopyrrolidin-1-yl)".to_string() } else { format!("di{group}") };
    Some(format!("{groups} {places}{word}di{acid}"))
}

/// "4-iodoanisole diacetate", "iodobenzenediacetate", "4-iodotoluene dichloride": two groups on
/// the iodine atom, by the class of the compound they make with the iodoarene.
fn iodoarene(name: &str, low: &str) -> Option<String> {
    const CLASSES: [(&str, &str); 6] = [
        ("diacetate", "bis(acetyloxy)"), ("dichloride", "dichloro"), ("difluoride", "difluoro"), ("bis(trifluoroacetate)", "bis[(trifluoroacetyl)oxy]"), ("di(trifluoroacetate)", "bis[(trifluoroacetyl)oxy]"),
        ("ditrifluoroacetate", "bis[(trifluoroacetyl)oxy]"),
    ];
    const ARENES: [&str; 8] = ["benzene", "toluene", "anisole", "mesitylene", "xylene", "naphthalene", "benzonitrile", "biphenyl"];
    let (head, groups) = CLASSES.iter().find_map(|c| low.strip_suffix(c.0).map(|h| (h, c.1)))?;
    let arene = head.trim_end();
    let k = arene.find("iodo")?;
    let one = arene.matches("iodo").count() == 1 && !arene[..k].ends_with(|c: char| c.is_ascii_alphabetic()) && !arene.contains(' ');
    // (Without a space only the plain one: "4-iodobenzenediacetate" may be another acid's ion.)
    let known = ARENES.iter().any(|a| arene.ends_with(a)) && (head.ends_with(' ') || arene == "iodobenzene");
    // ("Iodosobenzene diacetate" as well.)
    let word = ["iodoso", "iodosyl", "iodo"].iter().find(|w| arene[k..].starts_with(**w))?;
    (one && known).then(|| format!("{}[{groups}-λ³-iodanyl]{}", &name[..k], &name[k + word.len()..arene.len()]))
}

/// Names that would be read as another compound: "N-butylthiophosphoric triamide" has no
/// butylthio group, "(chloromethylene)dimethylammonium" is an iminium ion, not two
/// methylammonium groups on one carbon atom, and "diethyl oxaloacetate" is an ester of both
/// acid groups, not an acetate with an oxalo group.
pub(crate) fn first(name: &str) -> Option<String> {
    let low = name.to_ascii_lowercase();
    if let Some(k) = low.find("thiophosphoric triamide").or_else(|| low.find("thiophosphoric acid triamide")) {
        let end = k + low[k..].find("triamide")?;
        return Some(format!("{}phosphorothioic {}", &name[..k], &name[end..]));
    }
    // "Diphenylthiophosphinic amide" has no phenylthio groups.
    if low.contains("ylthiophosph") {
        if let Some(n) = acid_class(name, &low).or_else(|| thio_acid_of_phosphorus(name, &low)) {
            return Some(n);
        }
    }
    oxalo_acid(name, &low).or_else(|| thiocarbonyl(name, &low)).or_else(|| iminium(name, &low)).or_else(|| acyloxy_iodo(name, &low)).or_else(|| iodoarene(name, &low)).or_else(|| joined_esters(&low)).or_else(|| two_on_sulfamate(&low))
        .or_else(|| propylene_oxide(&low))
        .or_else(|| two_hydroxamic(&low))
        .or_else(|| aryl_ketone(name, &low))
        .or_else(|| lettered_azines(name, &low))
        // ("Ethyl phenylsulfamate"; one word alone may be the ester as well.)
        .or_else(|| sulfamic(name, &low).filter(|_| name.contains(' ') && !low.starts_with(|c: char| c == '(' || c == '[')))
}

/// "(Ethoxythiocarbonyl)thio", "dimethylaminothiocarbonyl", "[(ethylthio)thiocarbonyl]thio": behind
/// an oxygen, nitrogen or sulfur atom the group is C=S. ("Ethylthiocarbonyl" is EtS–CO–.)
fn thiocarbonyl(name: &str, low: &str) -> Option<String> {
    const OLD: &str = "thiocarbonyl";
    if !low.contains(OLD) || name.len() != low.len() {
        return None;
    }
    let hetero = |t: &str| ["oxy", "amino", "anilino", "thio", "sulfanyl", "morpholino", "piperidino"].iter().any(|e| t.ends_with(e));
    let mut out = String::new();
    let mut from = 0;
    while let Some(k) = low[from..].find(OLD).map(|k| k + from) {
        let before = &low[..k];
        let group = if before.ends_with([')', ']', '}']) {
            let mut depth = 0;
            before.char_indices().rev().find(|&(_, c)| {
                depth += match c { ')' | ']' | '}' => 1, '(' | '[' | '{' => -1, _ => 0 };
                depth == 0
            }).map(|(i, _)| before[i + 1..].trim_end_matches([')', ']', '}']))
        } else {
            Some(before)
        };
        out += &name[from..k];
        from = k + OLD.len();
        if !group.is_some_and(hetero) {
            out += &name[k..from];
            continue;
        }
        out += "carbonothioyl";
        // "(ethoxycarbonothioylthio)" as "((ethoxycarbonothioyl)thio)".
        if low[from..].starts_with("thio") || low[from..].starts_with("sulfanyl") {
            let start = out.rfind(['(', '[', '{']).filter(|&i| !out[i..].contains([')', ']', '}']))?;
            out.insert(start + 1, '(');
            out.push(')');
        }
    }
    out += &name[from..];
    (out != name).then_some(out)
}

/// "Diphenylthiophosphinic acid", "phenylthiophosphonic dichloride", "O,O-diethyl
/// phenylthiophosphonate": the acid has the sulfur atom, for a group on sulfur is written in
/// marks. (The ester without its letters may be meant as "diethyl (phenylthio)phosphonate".)
fn thio_acid_of_phosphorus(name: &str, low: &str) -> Option<String> {
    let (old, new) = [("thiophosphinic ", "phosphinothioic "), ("thiophosphonic ", "phosphonothioic "), ("thiophosphinate", "phosphinothioate"), ("thiophosphonate", "phosphonothioate")].into_iter().find(|w| low.contains(w.0))?;
    let k = low.find(old).filter(|&k| low[..k].ends_with("yl"))?;
    let class = &low[k + old.len()..];
    let sure = match new {
        "phosphonothioate" => low.starts_with("o,o-") || low.starts_with("o-"),
        "phosphinothioate" => class.is_empty(),
        _ => ["acid", "chloride", "dichloride", "fluoride", "difluoride", "bromide", "dibromide"].contains(&class),
    };
    sure.then(|| format!("{}{new}{}", &name[..k], &name[k + old.len()..]))
}

/// "Phenylethanone", "(4-chlorophenyl)ethanone", "pyridin-2-yl-propan-1-one": a ketone has its
/// oxygen between two carbon atoms, so a carbon group without a number stands on the same atom as
/// the oxygen. ("2-Phenylethan-1-one" says the aldehyde; "chloroethanone" and "diphenylethanone"
/// leave it open.)
fn aryl_ketone(name: &str, low: &str) -> Option<String> {
    const CHAINS: [&str; 8] = ["ethan-1-one", "propan-1-one", "butan-1-one", "pentan-1-one", "hexan-1-one", "heptan-1-one", "octan-1-one", "prop-2-en-1-one"];
    let (head, chain) = match low.strip_suffix("ethanone") {
        Some(h) => (h, CHAINS[0]),
        None => CHAINS.iter().find_map(|c| Some((low.strip_suffix(c)?, *c)))?,
    };
    if head.ends_with('m') || low.len() != name.len() {
        return None;
    }
    let group = name[..head.len()].trim_end_matches('-');
    let mut depth = 0i32;
    let shut = group.char_indices().find_map(|(i, c)| {
        depth += i32::from(matches!(c, '(' | '[' | '{')) - i32::from(matches!(c, ')' | ']' | '}'));
        (depth == 0).then_some(i + c.len_utf8())
    });
    let marked = group.starts_with(['(', '[', '{']) && shut == Some(group.len());
    // ("[1,1'-biphenyl]-4-yl-ethanone")
    let pair = group.starts_with('[') && shut.and_then(|e| group[e..].strip_prefix('-')?.strip_suffix("-yl")).is_some_and(|l| l.chars().all(|c| c.is_ascii_digit() || "'′″".contains(c)));
    // One group: "phenyl", "p-tolyl", "pyridin-2-yl", "1h-indol-3-yl", "4-chlorophenyl"; but in
    // "2-chlorophenylethanone" the chlorine may be on the ethane, and "bromo-phenyl-" is two.
    let word = |w: &str| w.len() > 2 && w.chars().all(|c| c.is_ascii_lowercase());
    let number = |l: &str| l.starts_with(|c: char| c.is_ascii_digit()) && l.chars().all(|c| c.is_ascii_digit() || "h,'ab".contains(c));
    let one = match &low[..group.len()].split('-').collect::<Vec<_>>()[..] {
        [w] => word(w),
        ["o" | "m" | "p" | "n" | "tert" | "sec", w] => word(w),
        [w, l, "yl"] => word(w) && number(l),
        [h, w, l, "yl"] => h.ends_with('h') && number(h) && word(w) && number(l),
        // (But "3-chloro-1-phenyl-" has numbers of the ethane.)
        [l, .., w] => number(l) && word(w) && w.strip_suffix("phenyl").is_some_and(|x| !x.is_empty()) && low[..group.len()].split(|c: char| !c.is_ascii_digit()).any(|n| n.parse::<u32>().is_ok_and(|n| n > 2)),
        _ => false,
    };
    if !(marked || pair || one) || low.starts_with("di") && !low.starts_with("dibenz") || low.starts_with("tri") {
        return None;
    }
    let d = crate::names::name_to_structure(if marked { &group[1..group.len() - 1] } else { group })?;
    let mut open = (0..d.atoms.len()).filter(|&a| d.atoms[a].radical != 0);
    let at = open.next().filter(|&a| d.atoms[a].el == 6 && open.next().is_none())?;
    // (A chain on propan-1-one makes it a longer ketone: "methylpropan-1-one" is left alone.)
    if chain != CHAINS[0] && !crate::chem::sssr(&d).iter().any(|r| r.contains(&at)) {
        return None;
    }
    Some(if marked { format!("1-{group}{chain}") } else { format!("1-({group}){chain}") })
}

/// "s-Triazine", "sym-triazine", "as-triazine", "s-tetrazine": the places of the nitrogen atoms by
/// letters, symmetrical, asymmetrical and next to each other ("v").
fn lettered_azines(name: &str, low: &str) -> Option<String> {
    const RINGS: [(&str, &str); 7] = [
        ("sym-triazin", "1,3,5-triazin"), ("as-triazin", "1,2,4-triazin"), ("asym-triazin", "1,2,4-triazin"), ("s-triazin", "1,3,5-triazin"),
        ("v-triazin", "1,2,3-triazin"), ("sym-tetrazin", "1,2,4,5-tetrazin"), ("s-tetrazin", "1,2,4,5-tetrazin"),
    ];
    // (Not the end of a word: "tris-triazinyl".)
    let at = |w: &str| low.match_indices(w).map(|x| x.0).find(|&k| k == 0 || low[..k].ends_with(['-', '(', '[', '{', ' ', ',']));
    let (k, old, new) = RINGS.iter().find_map(|(old, new)| Some((at(old)?, old, new)))?;
    (low.len() == name.len()).then(|| format!("{}{new}{}", &name[..k], &name[k + old.len()..]))
}

/// "3-chloropropylene oxide", "3,3,3-trifluoropropylene oxide": the third carbon atom of propylene is
/// outside the ring.
fn propylene_oxide(low: &str) -> Option<String> {
    let head = ["propylene oxide", "propene oxide", "propylene-1,2-oxide", "propene-1,2-oxide"].iter().find_map(|e| low.strip_suffix(e))?;
    let groups = parts(head)?;
    match &groups[..] {
        [one] if !one.at.is_empty() && one.at.iter().all(|l| l == "3") => Some(format!("2-({}methyl)oxirane", one.group)),
        _ => None,
    }
}

/// "Suberohydroxamic acid", "oxalohydroxamic acid": both acid groups of the dibasic acid.
fn two_hydroxamic(low: &str) -> Option<String> {
    const ACIDS: [(&str, &str, usize); 9] =
        [("oxal", "ethane", 2), ("malon", "propane", 3), ("succin", "butane", 4), ("glutar", "pentane", 5), ("adip", "hexane", 6), ("pimel", "heptane", 7), ("suber", "octane", 8), ("azela", "nonane", 9), ("sebac", "decane", 10)];
    let stem = ["odihydroxamic acid", "obishydroxamic acid", "ohydroxamic acid", "ic dihydroxamic acid", "ic bishydroxamic acid"].iter().find_map(|e| low.strip_suffix(e))?;
    let (_, chain, n) = ACIDS.iter().find(|a| a.0 == stem)?;
    Some(format!("N1,N{n}-dihydroxy{chain}diamide"))
}

/// "ethylmethyl sulfamate": the ester's group and the one on nitrogen written together.
fn two_on_sulfamate(low: &str) -> Option<String> {
    const GROUPS: [&str; 12] = ["methyl", "ethyl", "propyl", "isopropyl", "butyl", "isobutyl", "tert-butyl", "allyl", "benzyl", "phenyl", "cyclohexyl", "cyclopentyl"];
    let word = low.strip_suffix(" sulfamate")?;
    let (a, b) = GROUPS.iter().find_map(|g| word.strip_prefix(g).filter(|r| GROUPS.contains(r)).map(|r| (*g, r)))?;
    // ("Methylphenyl sulfamate" is an ester of a cresol.)
    (b != "phenyl" && (a, b) != ("phenyl", "methyl")).then(|| format!("{a} n-{b}sulfamate"))
}

/// "Oxaloacetic acid", "diethyl oxaloacetate", "triethyl oxalosuccinate": the whole word is one
/// acid with two or three like groups.
fn oxalo_acid(name: &str, low: &str) -> Option<String> {
    let (word, acid) = [("oxaloacet", "2-oxobutanedio"), ("oxalosuccin", "1-oxopropane-1,2,3-tricarboxyl")].into_iter().find(|w| low.contains(w.0))?;
    let k = low.find(word)?;
    let rest = &name[k + word.len()..];
    if !["ic acid", "ate"].iter().any(|e| rest.to_ascii_lowercase().starts_with(e)) {
        return None;
    }
    let head = &name[..k];
    // ("Diethyloxaloacetate" without its space, "3-methyloxaloacetate" with a group.)
    let last = head.rsplit(' ').next().unwrap_or("");
    // "Diethyl phenyloxaloacetate", "methyloxaloacetic acid": a group on carbon atom 3.
    let low_last = last.to_ascii_lowercase();
    let many = ["di", "tri", "bis("].iter().any(|m| low_last.starts_with(m));
    if low_last.ends_with("yl") && low_last.chars().all(|c| c.is_ascii_lowercase()) && !many {
        let own = word == "oxaloacet";
        return own.then(|| format!("{}3-{low_last}-{acid}{rest}", &head[..head.len() - last.len()]));
    }
    let joint = match last {
        "" => "",
        w if w.ends_with('-') => if w.starts_with(|c: char| c.is_ascii_digit()) { "" } else { return Some(format!("{} {acid}{rest}", head.trim_end_matches('-'))) },
        w if w.starts_with(|c: char| c.is_ascii_digit()) => "-",
        _ => " ",
    };
    Some(format!("{head}{joint}{acid}{rest}"))
}

/// "(chloromethylene)dimethyliminium chloride", "N,N-dimethylmethyleneammonium iodide".
fn iminium(name: &str, low: &str) -> Option<String> {
    const ONE: &str = "methylene";
    let (word, rest) = low.split_once(' ').map_or((low, 0), |(w, r)| (w, r.len() + 1));
    let head = ["iminium", "ammonium"].iter().find_map(|e| word.strip_suffix(e))?;
    let k = head.rfind(ONE)?;
    let (before, after) = (&head[..k], &head[k + ONE.len()..]);
    // ("Hexamethylene", "trimethylene" are chains.)
    let chain = ["di", "tri", "tetra", "penta", "hexa", "hepta", "octa", "nona", "deca", "poly"].iter().any(|m| before.ends_with(m));
    const TWO: [&str; 8] = ["dimethyl", "diethyl", "diisopropyl", "dipropyl", "dibutyl", "diphenyl", "dibenzyl", "diallyl"];
    let tail = &name[name.len() - rest..];
    // "Methylenedimethylammonium iodide".
    if before.is_empty() && TWO.contains(&after) {
        return Some(format!("{after}(methylidene)ammonium{tail}"));
    }
    if chain || !(after.is_empty() || after.starts_with([')', ']', '('])) || head.matches("ammoni").count() > 0 {
        return None;
    }
    // (The nitrogen atom is the only place for the groups.)
    let from = ["n,n-", "n-"].iter().find(|m| low.starts_with(**m)).map_or(0, |m| m.len());
    if from > k {
        return None;
    }
    // "N,N-dimethylchloromethyleneammonium": with two groups on the nitrogen atom already, what
    // follows them stands on the carbon atom.
    let own = &low[from..k];
    if let Some((two, on_c)) = TWO.iter().find_map(|m| own.strip_prefix(m).map(|r| (m, r))).filter(|x| after.is_empty() && !x.1.is_empty() && x.1 != "amino" && !x.1.contains(['(', '[', ')', ']'])) {
        return Some(format!("{two}({on_c}methylidene)ammonium{tail}"));
    }
    Some(format!("{}methylidene{}ammonium{tail}", &name[from..k], &name[k + ONE.len()..head.len()]))
}

#[cfg(test)]
mod tests {
    /// Each older name and one the reader has known before: the same structure.
    #[test]
    fn older_names_of_classes() {
        let typed = |n: &str| crate::names::name_to_drawing(n).unwrap_or_else(|| panic!("{n} is not read"));
        for (old, new) in [
            ("hexaethylphosphoric acid triamide", "N,N,N′,N′,N″,N″-hexaethylphosphoric triamide"),
            ("phenylphosphonic acid dihydrazide", "phenylphosphonic dihydrazide"),
            ("(4-chlorophenyl)iodine(III) diacetate", "bis(acetyloxy)(4-chlorophenyl)-λ³-iodane"),
            ("p-tolyliodine(III) dichloride", "dichloro(4-methylphenyl)-λ³-iodane"),
            ("methyl oxalyl chloride", "methyl chloro(oxo)acetate"),
            ("tert-butyl malonyl chloride", "tert-butyl 3-chloro-3-oxopropanoate"),
            ("cyclopentylsulfamic acid", "N-cyclopentylsulfamic acid"),
            ("potassium cyclohexylsulfamate", "potassium N-cyclohexylsulfamate"),
            ("glutaric dihydrazide", "pentanedihydrazide"),
            ("succinyl dihydrazide", "butanedihydrazide"),
            ("4-chlorothiobenzhydrazide", "4-chlorobenzene-1-carbothiohydrazide"),
            ("4-nitrobenzenesulfonhydrazide", "4-nitrobenzene-1-sulfonohydrazide"),
            ("cumyl dithiobenzoate", "2-phenylpropan-2-yl benzenecarbodithioate"),
            ("di-tert-butyl peroxyoxalate", "di-tert-butyl ethanediperoxoate"),
            ("tert-butyl peroxy-2-ethylhexanoate", "tert-butyl 2-ethylhexaneperoxoate"),
            ("diethyl peroxydicarbonate", "diethyl 2-peroxydicarbonate"),
            ("tert-butylperoxy ethyl carbonate", "OO-tert-butyl O-ethyl carbonoperoxoate"),
            ("N-succinimidyl acetate", "2,5-dioxopyrrolidin-1-yl acetate"),
            ("sodium ethylate", "sodium ethanolate"),
            ("1,4-epoxy-1,4-dihydronaphthalene", "1,4-dihydro-1,4-epoxynaphthalene"),
            ("1,2,3,4-tetrahydronaphthalen-1,4-imine", "1,2,3,4-tetrahydro-1,4-epiminonaphthalene"),
            ("3-methoxymorphinan", "6-methoxy-1,3,4,9,10,10a-hexahydro-2H-10,4a-(azanoethano)phenanthrene"),
            ("(chloromethylene)dimethylammonium chloride", "N-(chloromethylidene)-N-methylmethanaminium chloride"),
            ("(bromomethylene)dimethyliminium bromide", "N-(bromomethylidene)-N-methylmethanaminium bromide"),
            ("N-butylthiophosphoric triamide", "N-butylphosphorothioic triamide"),
            ("N,N′-dimethyldithiooxamide", "N¹,N²-dimethylethanedithioamide"),
            ("diethyl oxaloacetate", "diethyl 2-oxobutanedioate"),
            ("dimethyloxaloacetate", "dimethyl 2-oxobutanedioate"),
            ("sodium oxaloacetate", "disodium 2-oxobutanedioate"),
            ("diethyl 3-methyloxaloacetate", "diethyl 2-methyl-3-oxobutanedioate"),
            ("triethyl oxalosuccinate", "triethyl 1-oxopropane-1,2,3-tricarboxylate"),
            ("phenylethanone", "acetophenone"),
            ("(4-chlorophenyl)ethanone", "1-(4-chlorophenyl)ethan-1-one"),
            ("3,4-dimethoxyphenylethanone", "1-(3,4-dimethoxyphenyl)ethan-1-one"),
            ("pyridin-2-yl-ethanone", "1-(pyridin-2-yl)ethan-1-one"),
            ("phenylethanone oxime", "acetophenone oxime"),
            ("[1,1'-biphenyl]-4-yl-ethanone", "1-([1,1'-biphenyl]-4-yl)ethan-1-one"),
            ("(4-fluorophenyl)propan-1-one", "1-(4-fluorophenyl)propan-1-one"),
            ("3-phenylpropan-1-one", "3-phenylpropanal"),
            ("2,4,6-trichloro-s-triazine", "2,4,6-trichloro-1,3,5-triazine"),
            ("3,6-dimethyl-s-tetrazine", "3,6-dimethyl-1,2,4,5-tetrazine"),
            ("2-phenylethan-1-one", "phenylacetaldehyde"),
            ("trifluoro-1-phenylethanone", "2,2,2-trifluoro-1-phenylethan-1-one"),
            ("1H-indol-3-yl-ethanone", "1-(1H-indol-3-yl)ethan-1-one"),
        ] {
            assert!(crate::names::same_structure(&crate::formats::expand_labels(&typed(old)), &crate::formats::expand_labels(&typed(new))), "{old} is not {new}");
        }
    }

    /// Names that look like others: each with its structure.
    #[test]
    fn names_told_apart() {
        for (name, smiles) in [
            // Two groups on the iodine atom by their class, in marks, or as acyloxy groups.
            ("bis(trifluoroacetoxy)iodobenzene", "FC(F)(F)C(=O)OI(OC(=O)C(F)(F)F)c1ccccc1"),
            ("4-iodotoluene diacetate", "CC(=O)OI(OC(C)=O)c1ccc(C)cc1"),
            ("4-iodosotoluene diacetate", "CC(=O)OI(OC(C)=O)c1ccc(C)cc1"),
            ("(диацетоксииодо)бензол", "CC(=O)OI(OC(C)=O)c1ccccc1"),
            // A disulfide with its older word, and a dithio acid.
            ("ethyl 3-(2-pyridyl)dithiopropionate", "CCOC(=O)CCSSc1ccccn1"),
            ("5-(2-pyridyl)dithiopentanoic acid", "OC(=O)CCCCSSc1ccccn1"),
            ("2-methyldithiopropionic acid", "CC(C)C(=S)S"),
            ("diethyl dithiodipropionate", "CCOC(=O)CCSSCCC(=O)OCC"),
            ("3-(2-pyridyldithio)propionic acid", "OC(=O)CCSSc1ccccn1"),
            ("3-ethyldithiopropionic acid", "CCSSCCC(=O)O"),
            ("methyl 2-phenyldithiopropionate", "CSC(=S)C(C)c1ccccc1"),
            // An ester with a hyphen for its space, and esters joined at their acids.
            ("N-succinimidyl-4-nitrobenzoate", "O=C1CCC(=O)N1OC(=O)c1ccc(cc1)[N+](=O)[O-]"),
            ("cumyl-propionate", "CCC(=O)OC(C)(C)c1ccccc1"),
            ("(cyclopentyl)-4-chlorobenzoate", "O=C(OC1CCCC1)c1ccc(Cl)cc1"),
            ("3,3'-dithiobis(succinimidyl propionate)", "O=C1CCC(=O)N1OC(=O)CCSSCCC(=O)ON1C(=O)CCC1=O"),
            ("4,4'-thiobis(ethyl benzoate)", "CCOC(=O)c1ccc(cc1)Sc1ccc(cc1)C(=O)OCC"),
            // Groups of phosphorus and its acids.
            ("bis(diethylamino) phosphoryl chloride", "CCN(CC)P(=O)(Cl)N(CC)CC"),
            ("diphenyl phosphoryl chloride", "O=P(Cl)(Oc1ccccc1)Oc1ccccc1"),
            ("dibutylthiophosphinic amide", "CCCCP(N)(=S)CCCC"),
            ("diphenylphosphoric acid amide", "NP(=O)(Oc1ccccc1)Oc1ccccc1"),
            ("diethylthiophosphinic chloride", "CCP(Cl)(=S)CC"),
            ("O,O-dimethyl phenylthiophosphonate", "COP(=S)(OC)c1ccccc1"),
            ("dimethyl (phenylthio)phosphonate", "COP(=O)(OC)Sc1ccccc1"),
            // The carbon atom of an iminium ion takes the third group.
            ("N,N-diethylchloromethyleneiminium chloride", "CC[N+](CC)=CCl.[Cl-]"),
            ("methylenediethylammonium iodide", "CC[N+](CC)=C.[I-]"),
            // Two like letters, two groups.
            ("propylmethyl sulfamate", "CCCOS(=O)(=O)NC"),
            ("этилметилсульфамат", "CCOS(=O)(=O)NC"),
            ("4-ethylthiobenzhydrazide", "CCSc1ccc(cc1)C(=O)NN"),
            ("diethyl phenyloxaloacetate", "CCOC(=O)C(c1ccccc1)C(=O)C(=O)OCC"),
            // The usual place of an oxide.
            ("4-(diethylamino)pyridine N-oxide", "CCN(CC)c1cc[n+]([O-])cc1"),
            ("N,N-diethylaniline N-oxide", "CC[N+]([O-])(CC)c1ccccc1"),
            ("3-bromopropylene oxide", "BrCC1CO1"),
            ("adipohydroxamic acid", "ONC(=O)CCCCC(=O)NO"),
            // The double bonds and the bridge of morphinan.
            ("7,8-didehydro-4,5-epoxy-3-methoxy-17-methylmorphinan-6-ol", "CN1CCC23C4Oc5c(OC)ccc(CC1C2C=CC4O)c35"),
            ("6,7,8,14-tetradehydro-4,5-epoxy-3,6-dimethoxy-17-methylmorphinan", "CN1CCC23C4Oc5c(OC)ccc(CC1C2=CC=C4OC)c35"),
            ("4,5-epoxy-3,14-dihydroxy-17-methylmorphinan-6-one", "CN1CCC23C4Oc5c(O)ccc(CC1C2(O)CCC4=O)c35"),
            ("1,2-didehydro-1,2,3,4-tetrahydronaphthalene", "C1=Cc2ccccc2CC1"),
            // A halogen's name with a vowel.
            ("4-бромотолуол", "Cc1ccc(Br)cc1"),
        ] {
            let d = crate::names::name_to_drawing(name).unwrap_or_else(|| panic!("{name} is not read"));
            let want = crate::formats::parse_smiles(smiles).expect(smiles);
            assert!(crate::names::same_structure(&crate::formats::expand_labels(&d), &want), "{name} reads as {}", crate::formats::write_smiles(&d));
        }
        // The groups are on the ring, at places the name leaves out.
        for name in ["dimethyliodobenzene", "dichloroiodotoluene", "dichlorobenzenesulfonhydrazide", "N-(dibromobenzenesulfonyl)acetamide"] {
            let d = crate::names::name_to_drawing(name).unwrap_or_else(|| panic!("{name} is not read"));
            assert!(crate::variable::any(&d), "{name}");
        }
        for name in ["diphenylmethyl phosphoryl chloride", "acetic dihydrazide", "6,8-didehydromorphinan"] {
            assert!(crate::names::name_to_drawing(name).is_none(), "{name} is read");
        }
        // The salt and the hydrate of a chalcone keep its double bond.
        for name in ["4-aminochalcone hydrochloride", "chalcone hydrate"] {
            let d = crate::names::name_to_drawing(name).expect(name);
            assert!(crate::formats::write_smiles_stereo(&d).contains('/'), "{name}");
        }
    }
}
