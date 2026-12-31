//! Older and everyday names of compounds with two or more acid groups of phosphorus or boron, put
//! into the words the readers know, or drawn:
//!
//! - the places after an ylidene group: "1-hydroxyethylidene-1,1-diphosphonic acid" →
//!   "(1-hydroxyethylidene)bis(phosphonic acid)";
//! - the places before an alkylene group: "1,2-ethylenediphosphonic acid" →
//!   "(ethane-1,2-diyl)bis(phosphonic acid)";
//! - the esters that say where the sulfur atom is: "phosphorothiolate" (P=O, on sulfur),
//!   "phosphorothionate" (P=S, on oxygen), "phosphorothiolothionate";
//! - amines with a phosphonomethyl group in the place of every hydrogen atom:
//!   "aminotris(methylenephosphonic acid)", "ethylenediaminetetra(methylenephosphonic acid)";
//! - the esters of polyols that carry their acid's groups: "tetraethyl ethylene bisphosphate";
//! - the index names of the aminoacetic and aminophosphonic acids that hold metals:
//!   "[[(carboxymethyl)imino]bis(2,1-ethanediylnitrilo)]tetraacetic acid",
//!   "[1,2-ethanediylbis[nitrilobis(methylene)]]tetrakisphosphonic acid";
//! - compounds with one centre named on the hydride, "1,1-diphenylphosphanamine", and the amides
//!   of its acids in one word, "P,P-diphenylphosphinamide".

use crate::doc::Doc;
use crate::readmore::Reader;

/// The name in today's words, where it is one of these.
pub(crate) fn said(name: &str) -> Option<String> {
    let low = name.to_ascii_lowercase();
    if low.len() != name.len() {
        return None;
    }
    [after_ylidene, before_alkylene, thiolates, imidodiphosphinic, bisboronic, bisphosphate, aminoacetic, nitrilotrimethylene, imides, one_centre, halides].iter().find_map(|r| r(name, &low))
}

/// "2-(diphenylthiophosphinoyl)aniline", "1,1'-bis(diphenylthiophosphino)ferrocene": the sulfur atom
/// is that of P=S, and the groups before it are no thioethers.
pub(crate) fn thiophosphinoyl(name: &str, low: &str) -> Option<String> {
    let k = low.find("ylthiophosphino").filter(|_| low.len() == name.len())? + 2;
    let after = &name[k + "thiophosphino".len()..];
    let after = after.strip_prefix("yl").unwrap_or(after);
    // (Not the acids and what is named after them: "thiophosphinous", "thiophosphinothioate".)
    if ["us", "thi", "sel", "hydr"].iter().any(|w| after.starts_with(w)) {
        return None;
    }
    Some(format!("{}phosphinothioyl{after}", &name[..k]))
}

/// "chlorodiethylphosphite", "chlorodiphenylphosphate": the chlorine atom is on phosphorus, as in
/// "diethyl chlorophosphite", and not on an oxygen atom.
pub(crate) fn chloro_diester(low: &str) -> Option<String> {
    let g = low.strip_prefix("chlorodi").filter(|g| !g.contains([' ', '(', '-']))?;
    ["phosphite", "phosphate"].iter().find_map(|a| g.strip_suffix(a).filter(|g| g.ends_with("yl")).map(|g| format!("di{g} chloro{a}")))
}

/// Halides of phosphorus under the names of the trade: "phenylphosphonyl dichloride",
/// "methylthiophosphonyl dichloride", "diphenylphosphine chloride", "triphenylphosphine dibromide";
/// and "phosphorous" and "phosphorus" put for each other.
fn halides(_: &str, low: &str) -> Option<String> {
    const OF_ELEMENT: [&str; 10] = ["pentachloride", "pentabromide", "pentafluoride", "oxychloride", "oxybromide", "pentoxide", "pentasulfide", "trioxide", "sulfochloride", "thiochloride"];
    if low == "phosphorus acid" {
        return Some("phosphorous acid".to_string());
    }
    if let Some(x) = low.strip_prefix("phosphorous ").or_else(|| low.strip_prefix("phosphorus(v) ").filter(|x| x.starts_with("oxy"))).filter(|x| OF_ELEMENT.contains(x)) {
        return Some(format!("phosphorus {x}"));
    }
    let (head, halide) = low.rsplit_once(' ')?;
    let (many, one) = halide.strip_prefix("di").map_or((1, halide), |h| (2, h));
    if !["fluoride", "chloride", "bromide", "iodide"].contains(&one) || head.contains(' ') {
        return None;
    }
    let of_group = |g: &str| g.ends_with("yl") || g.ends_with([')', ']', '}', '-']);
    for (word, acid, n) in [("thiophosphonyl", "phosphonothioic", 2), ("phosphonothioyl", "phosphonothioic", 2), ("phosphonyl", "phosphonic", 2), ("thiophosphinoyl", "phosphinothioic", 1)] {
        if let Some(g) = head.strip_suffix(word) {
            return (n == many && of_group(g)).then(|| format!("{g}{acid} {halide}"));
        }
    }
    let g = head.strip_suffix("phosphine")?;
    match (crate::phosphorus::groups(g, None)?.len(), many) {
        (1, 2) => Some(format!("{g}phosphonous {halide}")),
        (2, 1) => Some(format!("{g}phosphinous {halide}")),
        (3, 2) if g.starts_with("tri") => Some(format!("di{}o{g}phosphorane", one.strip_suffix("ide")?)),
        _ => None,
    }
}

/// Where the unit of a name begins whose last word begins at the byte `k`: after the mark that
/// opens it ("P,P'-methylenebis[… phosphine imide]"), or at the start of the name.
pub(crate) fn unit_start(name: &str, k: usize) -> usize {
    let mut depth = 0i32;
    for (i, c) in name[..k].char_indices().rev() {
        match c {
            ')' | ']' | '}' => depth += 1,
            '(' | '[' | '{' if depth == 0 => return i + 1,
            '(' | '[' | '{' => depth -= 1,
            _ => {}
        }
    }
    0
}

/// The number 1 among the places of the groups on a hydride of one atom, outside enclosing marks,
/// as the atom's letter ("1,1-diphenyl" → "P,P-diphenyl", "N,1,1,1-tetraphenyl"), or left out where
/// the parent takes none.
fn ones(groups: &str, letter: &str) -> String {
    let (mut out, mut depth, mut i) = (String::new(), 0i32, 0);
    while let Some(c) = groups[i..].chars().next() {
        let rest = &groups[i..];
        if depth == 0 && (i == 0 || groups[..i].ends_with('-')) {
            let end = rest.find(|c: char| !matches!(c, '1' | ',' | '\'' | '′' | '″' | 'N' | 'n')).unwrap_or(rest.len());
            let (all, after): (Vec<&str>, &str) = (rest[..end].split(',').collect(), &rest[end..]);
            let places = after.starts_with('-') && all.contains(&"1") && all.iter().all(|p| *p == "1" || p.starts_with(['N', 'n']));
            // (Not the number of a chain: "propan-1-yl", "prop-1-en-1-yl".)
            if places && !["-yl", "-en", "-yn", "-ol", "-on", "-amin"].iter().any(|w| after.starts_with(w)) {
                let new: Vec<&str> = all.iter().map(|p| if *p == "1" { letter } else { *p }).filter(|p| !p.is_empty()).collect();
                out.push_str(&new.join(","));
                i += end + usize::from(new.is_empty());
                continue;
            }
        }
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            _ => {}
        }
        out.push(c);
        i += c.len_utf8();
    }
    out
}

/// Compounds with one atom of phosphorus, arsenic or antimony named as the hydride with a suffix,
/// as drawing programs do ("1,1-diphenylphosphanamine", "diphenylphosphanol", "1,1,1-triphenyl-
/// N-tosyl-λ⁵-phosphanimine"); the amides of its acids in one word ("P,P-diphenylphosphinamide",
/// "hexaethylphosphoramide"); and the hydroxides of silicon and its kin with the number 1 of an
/// index ("1,1,1-trimethylsilanol").
fn one_centre(name: &str, low: &str) -> Option<String> {
    const WORDS: &[(&str, &str, &str)] = &[
        ("phosphanamine", "phosphinous amide", "P"),
        ("phosphinamine", "phosphinous amide", "P"),
        ("phosphanediamine", "phosphonous diamide", "P"),
        ("phosphinediamine", "phosphonous diamide", "P"),
        ("phosphanetriamine", "phosphorous triamide", "P"),
        ("phosphinetriamine", "phosphorous triamide", "P"),
        ("phosphanol", "phosphinous acid", ""),
        ("phosphanediol", "phosphonous acid", ""),
        ("phosphanetriol", "phosphorous acid", ""),
        ("phosphanethiol", "phosphinothious acid", ""),
        ("phosphanedithiol", "phosphonodithious acid", ""),
        ("phosphinamide", "phosphinic amide", "P"),
        ("phosphinothioamide", "phosphinothioic amide", "P"),
        ("thiophosphinamide", "phosphinothioic amide", "P"),
        ("phosphinoselenoamide", "phosphinoselenoic amide", "P"),
        ("phosphoramide", "phosphoric triamide", "P"),
        ("thiophosphoramide", "phosphorothioic triamide", "P"),
        ("phosphorus triamide", "phosphorous triamide", "P"),
        ("phosphanimine", "phosphanimine", "P"),
        ("arsanamine", "arsinous amide", "As"),
        ("arsinamine", "arsinous amide", "As"),
        ("arsanediamine", "arsonous diamide", "As"),
        ("arsanetriamine", "arsorous triamide", "As"),
        ("arsanol", "arsinous acid", ""),
        ("arsanediol", "arsonous acid", ""),
        ("arsinamide", "arsinic amide", "As"),
        ("arsanimine", "arsanimine", "As"),
        ("stibanamine", "stibinous amide", "Sb"),
        ("stibanediamine", "stibonous diamide", "Sb"),
        ("stibanetriamine", "stiborous triamide", "Sb"),
        ("stibanimine", "stibanimine", "Sb"),
        ("silanol", "silanol", ""),
        ("silanediol", "silanediol", ""),
        ("silanetriol", "silanetriol", ""),
        ("silanethiol", "silanethiol", ""),
        ("germanol", "germanol", ""),
        ("germanediol", "germanediol", ""),
        ("stannanol", "stannanol", ""),
        ("stannanediol", "stannanediol", ""),
        ("stannanethiol", "stannanethiol", ""),
        ("plumbanol", "plumbanol", ""),
        ("boranediol", "boranediol", ""),
    ];
    let text = low.trim_end_matches([')', ']', '}']);
    let (word, said, letter) = WORDS.iter().filter(|w| text.ends_with(w.0)).max_by_key(|w| w.0.len())?;
    let k = text.len() - word.len();
    let start = unit_start(name, k);
    let groups = &name[start..k];
    let small = groups.to_ascii_lowercase();
    // (Not the end of a longer word: "diphosphanamine", "cyclophosphamide".)
    const ENDS: [&str; 17] = ["yl", "oxy", "fluoro", "chloro", "bromo", "iodo", "amino", "anilino", "idino", "lino", "nitro", "azido", "cyano", "-", ")", "]", "}"];
    if groups.contains(' ') || !(groups.is_empty() || ENDS.iter().any(|e| small.ends_with(e))) {
        return None;
    }
    // (The hydride with five bonds has an amine of its own.)
    if small.contains('λ') && !word.ends_with("imine") {
        return None;
    }
    // ("triphenylphosphoramide" has one group on each nitrogen atom; "diphenylphosphoramide" may
    // mean the ester's amide.)
    let three = word.ends_with("phosphoramide") && small.starts_with("tri");
    if word.ends_with("phosphoramide") && !(three || small.is_empty() || small.starts_with("hexa") || small.starts_with("n-") || small.starts_with("n,") || small.contains("-n")) {
        return None;
    }
    let mut front = name[..start].to_string();
    if !letter.is_empty() {
        for one in ["1,1'-", "1,1′-"] {
            if let Some(rest) = front.strip_prefix(one) {
                front = format!("{letter},{letter}′-{rest}");
                break;
            }
        }
    }
    let each = if three { "N,N′,N″-" } else { "" };
    let new = format!("{front}{each}{}{said}{}", ones(groups, letter), &name[text.len()..]);
    (new != name).then_some(new)
}

/// Names whose words the readers of these acids would take for others, in words they do not:
/// "p-nitrophenyl diphosphate" (the letter is the place on the ring, not the phosphorus atom),
/// "4-chlorobenzylphosphinic acid" (one group), "phenyldithiophosphonate", "diethylthiophosphonate".
pub(crate) fn plainer(name: &str) -> Option<String> {
    const ACIDS: [&str; 9] = ["phosph", "arson", "arsin", "arsor", "stibon", "stibin", "boron", "borin", "borate"];
    if crate::smallacids::off() || !ACIDS.iter().any(|a| name.contains(a)) {
        return None;
    }
    let numbered = letters_to_numbers(name);
    let text = numbered.as_deref().unwrap_or(name);
    let words = crate::phosphorus::split_words(text);
    // (The older words of an ion alone or with its cations, not of an ester, whose own rules say
    // which atoms the groups are on.)
    let ion = words.len() == 1 || words[..words.len() - 1].iter().all(|w| w.ends_with("ium") && !w.contains("yl"));
    let new: Vec<String> = words.iter().enumerate().map(|(i, w)| one_word_acid(w, ion && i + 1 == words.len()).unwrap_or(w.to_string())).collect();
    let new = new.join(" ");
    (new != name && new.len() + 8 > name.trim().len()).then_some(new)
}

/// "o-", "m-" and "p-" before a group on a benzene ring as its number: "bis(p-chlorophenyl)…".
fn letters_to_numbers(name: &str) -> Option<String> {
    let b = name.as_bytes();
    let mut out = String::new();
    let mut from = 0;
    for i in 0..b.len().saturating_sub(4) {
        let place = match b[i] {
            b'o' => '2',
            b'm' => '3',
            b'p' => '4',
            _ => continue,
        };
        if i < from || b[i + 1] != b'-' || i > 0 && !matches!(b[i - 1], b' ' | b'(' | b'[' | b'{' | b'-' | b',') {
            continue;
        }
        let rest = &name[i + 2..];
        let Some(k) = ["phenyl", "benzyl", "phenoxy", "anilino", "benzoyl"].iter().filter_map(|w| rest.find(w)).min() else { continue };
        let between = &rest[..k];
        // ("p-phenylene", "p-tolyl" and a second number are other matters.)
        if k == 0 || !between.chars().all(|c| c.is_ascii_lowercase() || matches!(c, '(' | ')' | '[' | ']' | '-')) || between.matches('(').count() != between.matches(')').count() || between.contains("--") {
            continue;
        }
        // ("O-p-nitrophenyl", "di-p-chlorophenyl": the group in marks.)
        let end = i + 2 + k + if rest[k..].starts_with("phenoxy") || rest[k..].starts_with("anilino") || rest[k..].starts_with("benzoyl") { 7 } else { 6 };
        let marked = i > 0 && b[i - 1] == b'-' && !name[end..].starts_with(')');
        if marked {
            let head = &name[from..i];
            let times = [("di-", "bis"), ("tri-", "tris"), ("tetra-", "tetrakis")].iter().find(|m| head.strip_suffix(m.0).is_some_and(|h| h.is_empty() || h.ends_with([' ', '(', '[', '-'])));
            match times {
                Some((short, long)) => {
                    out.push_str(&head[..head.len() - short.len()]);
                    out.push_str(long);
                }
                None => out.push_str(head),
            }
            out.push_str(&format!("({place}-{})", &name[i + 2..end]));
        } else {
            out.push_str(&name[from..i]);
            out.push_str(&format!("{place}-{}", &name[i + 2..end]));
        }
        from = end;
    }
    (from > 0).then(|| out + &name[from..])
}

/// One word of an acid with a carbon group, the group and the acid apart. `ion`: the word is an ion's
/// whole name, or its last word after the cations'.
fn one_word_acid(word: &str, ion: bool) -> Option<String> {
    const STEMS: [&str; 8] = ["phosphon", "phosphin", "arson", "arsin", "stibon", "stibin", "boron", "borin"];
    let k = STEMS.iter().filter_map(|s| word.find(s)).min()?;
    let (front, acid) = word.split_at(k);
    let level = front.matches(['(', '[', '{']).count() == front.matches([')', ']', '}']).count();
    if front.is_empty() || !level || acid.contains(['(', '[', '{']) {
        return None;
    }
    // "4-nitrophenyl", "2,4-dichlorobenzyl": one group, which its number begins.
    let marked = |g: &str| -> String {
        let one = g.starts_with(|c: char| c.is_ascii_digit()) && ["phenyl", "benzyl"].iter().any(|e| g.ends_with(e)) && g.matches("phenyl").count() + g.matches("benzyl").count() == 1;
        let whole = one && g.len() > 8 && g.chars().all(|c| c.is_ascii_lowercase() || c.is_ascii_digit() || matches!(c, ',' | '-'));
        if whole { format!("({g})") } else { g.to_string() }
    };
    let older = [("dithio", "odithio"), ("trithio", "otrithio"), ("thio", "othio"), ("diseleno", "odiseleno"), ("seleno", "oseleno")];
    if let Some((group, (_, infix))) = older.iter().find_map(|o| front.strip_suffix(o.0).map(|g| (g, o))).filter(|x| ion && !x.0.is_empty()) {
        let stem = STEMS.iter().find(|s| acid.starts_with(**s))?;
        let end = &acid[stem.len()..];
        if !matches!(end, "ate" | "ite") {
            return None;
        }
        const LIKE: [&str; 14] = ["methyl", "ethyl", "propyl", "isopropyl", "butyl", "isobutyl", "pentyl", "hexyl", "octyl", "phenyl", "benzyl", "cyclohexyl", "allyl", "tolyl"];
        let two = group.strip_prefix("di").filter(|g| LIKE.contains(g));
        if let Some(g) = two.filter(|_| stem.ends_with("on")) {
            // (The diester with a hydrogen atom on phosphorus, as "diethylphosphonate" is.)
            return (*infix == "othio" && *stem == "phosphon" && end == "ate").then(|| format!("O,O-di{g} phosphonothioate"));
        }
        return Some(format!("{}{stem}{infix}{end}", marked(group)));
    }
    let new = marked(front);
    (new != front).then(|| new + acid)
}

/// "p,p'-", "o,o'-" before two or more rings of one kind as their numbers: "p,p'-methylenedianiline".
pub(crate) fn primed_letters(name: &str) -> Option<String> {
    let k = name.find('-')?;
    let run = name[..k].replace(['′', '’'], "'").replace('″', "''");
    let letter = run.chars().next().filter(|c| matches!(c, 'o' | 'm' | 'p'))?;
    let place = match letter {
        'o' => '2',
        'm' => '3',
        _ => '4',
    };
    let places: Vec<&str> = run.split(',').collect();
    let primed = places.len() > 1 && places.iter().enumerate().all(|(i, l)| l.strip_prefix(letter).is_some_and(|r| r.len() == i && r.chars().all(|c| c == '\'')));
    // (An abbreviation, "p,p'-DDT", has its places in the table of usual names.)
    let rest = &name[k + 1..];
    let word = rest.split(|c: char| !c.is_ascii_lowercase()).any(|w| w.len() > 4);
    if !primed || !word || rest.contains("phosph") || rest.contains("phosphor") || crate::smallacids::off() {
        return None;
    }
    let new: Vec<String> = places.iter().map(|l| format!("{place}{}", &l[1..])).collect();
    Some(format!("{}-{rest}", new.join(",")))
}

/// The letters say that the group joins two acids by their oxygen or sulfur atoms, whatever the
/// space between the two is: "diethyl O,O'-(ethane-1,2-diyl)bis(phosphonate)".
pub(crate) fn letters_of_centre(name: &str, low: &str) -> Option<String> {
    ["o,o'-", "o,o\u{2032}-", "s,s'-", "s,s\u{2032}-"].iter().find_map(|l| {
        let k = low.find(l).filter(|&k| k == 0 || low[..k].ends_with(' '))? + l.len();
        // ("S,S'-methylenebis(O,O-diethyl phosphorodithioate)": the centre without marks too.)
        let from = if low[k..].starts_with(['(', '[', '{']) { crate::readwords::level_end(low, k + 1) + 1 } else { k };
        let close = from + low.get(from..)?.find("bis(")?;
        let (inner, rest) = (&low[k..close], &low[close..]);
        let acid = rest.strip_prefix("bis(").and_then(|r| r.strip_suffix(')'))?;
        let joins = ["diyl", "ylene"].iter().any(|w| inner.trim_end_matches([')', ']', '}']).ends_with(w)) && !inner.contains(' ');
        (joins && acid.contains("phosph") && (acid.ends_with("ate") || acid.ends_with("ite"))).then(|| format!("{} {}", &name[..close], &name[close..]))
    })
}

/// The older words for the group of an onium ion, "sulfonio" and "sulfoniumyl" for "sulfaniumyl"
/// and their kin (P-73.6), and such a group without marks in front of its parent:
/// "(dimethylsulfonio)acetate", "3-dimethylsulfoniopropanoate", "2-trimethylarsoniumylacetate".
pub(crate) fn onium_groups(name: &str) -> Option<String> {
    const WORDS: [(&str, &str); 10] = [
        ("sulf", "sulfaniumyl"),
        ("selen", "selaniumyl"),
        ("tellur", "tellaniumyl"),
        ("ars", "arsaniumyl"),
        ("stib", "stibaniumyl"),
        ("iod", "iodaniumyl"),
        ("brom", "bromaniumyl"),
        ("chlor", "chloraniumyl"),
        ("phosph", "phosphaniumyl"),
        ("amm", "azaniumyl"),
    ];
    let mut out = name.to_string();
    for (root, new) in WORDS {
        for old in [format!("{root}onio"), format!("{root}oniumyl"), new.to_string()] {
            let mut from = 0;
            while let Some(k) = out.to_ascii_lowercase()[from..].find(&old).map(|k| k + from) {
                let (before, after) = (out[..k].to_string(), out[k + old.len()..].to_string());
                let joined = after.starts_with(|c: char| c.is_ascii_lowercase());
                from = k + old.len();
                // (With no place given there has to be one place only.)
                let placed = !before.trim_end_matches(|c: char| c.is_ascii_alphabetic()).is_empty();
                if joined && (["idene", "idyne"].iter().any(|w| after.starts_with(w)) || !placed && !["acet", "meth", "eth"].iter().any(|w| after.starts_with(w))) {
                    continue;
                }
                let head = before.trim_end_matches(|c: char| c.is_ascii_alphabetic());
                let groups = &before[head.len()..];
                let alone = !after.starts_with([')', ']', '}']) || !head.ends_with(['(', '[', '{']);
                // ("dimethylsulfonio(phenyl)methanide": another group in marks after it.)
                if groups.ends_with("yl") && alone && (joined || after.starts_with(['-', '(', '[', '{'])) && !head.ends_with([')', ']', '}']) {
                    out = format!("{head}({groups}{new}){after}");
                    from = head.len() + groups.len() + new.len() + 2;
                } else if old != new && !matches!(root, "phosph" | "amm") {
                    out = format!("{before}{new}{after}");
                    from = k + new.len();
                }
            }
        }
    }
    if out != name && out.ends_with("methylide") {
        out.truncate(out.len() - "ylide".len());
        out.push_str("anide");
    }
    (out != name).then_some(out)
}

/// Where the word begins that holds the byte `at`: after the last space outside enclosing marks.
fn word_start(t: &str, at: usize) -> usize {
    let mut depth = 0i32;
    for (i, c) in t[..at].char_indices().rev() {
        match c {
            ')' | ']' | '}' => depth += 1,
            '(' | '[' | '{' => depth -= 1,
            ' ' if depth <= 0 => return i + 1,
            _ => {}
        }
    }
    0
}

/// The acid of two groups at the start of a text, "diphosphonic acid", "bis(phosphonate)": its
/// words for one group, and what follows.
fn pair_of_acids(t: &str) -> Option<(&'static str, &str)> {
    let t = ["di", "bis"].iter().find_map(|m| t.strip_prefix(m))?;
    [
        ("phosphonic acid", "phosphonic acid"),
        ("phosphonate", "phosphonate"),
        ("(phosphonic acid)", "phosphonic acid"),
        ("(phosphonate)", "phosphonate"),
        ("boronic acid", "boronic acid"),
        ("(boronic acid)", "boronic acid"),
        ("boronate", "boronate"),
        ("(boronate)", "boronate"),
    ]
    .into_iter()
    .find_map(|(w, one)| t.strip_prefix(w).map(|r| (one, r)))
}

fn after_ylidene(name: &str, low: &str) -> Option<String> {
    let (k, skip) = ["ylidene-1,1-", "ylidene)-1,1-", "ylidene]-1,1-", "ylidene -1,1-"].iter().find_map(|w| low.find(w).map(|k| (k + "ylidene".len(), w.len() - "ylidene".len())))?;
    let (acid, rest) = pair_of_acids(&low[k + skip..])?;
    let from = word_start(name, k);
    let group = &name[from..k + skip - "-1,1-".len()];
    let group = crate::phosphorus::bare(group.trim());
    let group = if ["vinylidene", "ethenylidene"].contains(&group) { "ethene-1,1-diyl" } else { group };
    Some(format!("{}({group})bis({acid}){rest}", &name[..from]))
}

fn before_alkylene(name: &str, low: &str) -> Option<String> {
    const GROUPS: &[(&str, &str)] = &[
        ("1,2-ethylene", "ethane-1,2-diyl"),
        ("1,2-propylene", "propane-1,2-diyl"),
        ("1,3-propylene", "propane-1,3-diyl"),
        ("1,3-trimethylene", "propane-1,3-diyl"),
        ("1,4-butylene", "butane-1,4-diyl"),
        ("1,4-tetramethylene", "butane-1,4-diyl"),
        ("1,5-pentylene", "pentane-1,5-diyl"),
        ("1,6-hexylene", "hexane-1,6-diyl"),
        ("1,6-hexamethylene", "hexane-1,6-diyl"),
        ("vinylidene", "ethene-1,1-diyl"),
        ("ethenylidene", "ethene-1,1-diyl"),
        ("o-xylylene", "1,2-phenylenebis(methylene)"),
        ("m-xylylene", "1,3-phenylenebis(methylene)"),
        ("p-xylylene", "1,4-phenylenebis(methylene)"),
        ("o-xylene", "1,2-phenylenebis(methylene)"),
        ("m-xylene", "1,3-phenylenebis(methylene)"),
        ("p-xylene", "1,4-phenylenebis(methylene)"),
    ];
    GROUPS.iter().find_map(|(old, new)| {
        let k = low.find(old).filter(|&k| k == 0 || low.as_bytes()[k - 1] == b' ')?;
        let (acid, rest) = pair_of_acids(low[k + old.len()..].trim_start())?;
        // ("boronic acid" has a ring's own name as a rule: "p-xylenediboronic acid" is another.)
        if old.ends_with("xylene") && acid.starts_with("boron") {
            return None;
        }
        Some(format!("{}({new})bis({acid}){rest}", &name[..k]))
    })
}

/// "triphenylphosphine imide", "N-phenyltriphenylphosphinimine", "trichloro-N-(trimethylsilyl)-
/// phosphoranimine": the imine of the hydride with five bonds. The groups on phosphorus take their
/// letters where the one on nitrogen has its own.
fn imides(name: &str, low: &str) -> Option<String> {
    const WORDS: [(&str, &str, &str); 11] = [
        ("phosphine imide", "P", "phosphanimine"),
        ("phosphine imine", "P", "phosphanimine"),
        ("phosphinimine", "P", "phosphanimine"),
        ("phosphoranimine", "P", "phosphanimine"),
        ("phosphoraneimine", "P", "phosphanimine"),
        ("arsine imide", "As", "arsanimine"),
        ("arsine imine", "As", "arsanimine"),
        ("arsinimine", "As", "arsanimine"),
        ("stibine imide", "Sb", "stibanimine"),
        ("stibine imine", "Sb", "stibanimine"),
        ("stibinimine", "Sb", "stibanimine"),
    ];
    let (k, w, letter, new) = WORDS.iter().find_map(|(w, l, n)| low.find(w).map(|k| (k, *w, *l, *n)))?;
    let after = &low[k + w.len()..];
    if !after.is_empty() && !after.starts_with([')', ']', '}']) {
        return None;
    }
    let start = unit_start(name, k);
    let groups = name[start..k].trim_end_matches(['-', ' ']);
    if groups.is_empty() || groups.contains(' ') {
        return None;
    }
    let small = groups.to_ascii_lowercase();
    let lettered = |text: &str| {
        let n = crate::phosphorus::groups(text, None).map(|g| g.len()).filter(|n| (1..=3).contains(n))?;
        Some(format!("{}-{text}", vec![letter; n].join(",")))
    };
    let said = if small.starts_with("p-") || small.contains("p,p") || !small.contains("n-") {
        groups.to_string()
    } else if let Some(rest) = small.strip_prefix("n-") {
        // The group on nitrogen comes first: in marks, or up to "tri…".
        let end = match rest.chars().next()? {
            '(' | '[' | '{' => 2 + rest.len() - enclosed(rest)?.1.len(),
            _ => 2 + rest.find("tri").filter(|&k| k > 0)?,
        };
        format!("{}-{}", &groups[..end], lettered(groups[end..].trim_start_matches('-'))?)
    } else {
        let at = small.find("-n-")?;
        format!("{}{}", lettered(&groups[..at])?, &groups[at..])
    };
    Some(format!("{}{said}-\u{3bb}\u{2075}-{new}{}", &name[..start], &name[k + w.len()..]))
}

fn thiolates(name: &str, low: &str) -> Option<String> {
    // The letters in front of the groups say which atoms these are on.
    let on = |l: char| low.split([' ', '-', ',']).any(|w| w.trim_end_matches(['\'', '"']).chars().eq([l]));
    for stem in ["phosphor", "phosphon", "phosphin"] {
        for (old, new) in [("othiolothionate", "odithioate"), ("othionothiolate", "odithioate")] {
            let w = format!("{stem}{old}");
            if let Some(k) = low.find(&w) {
                return Some(format!("{}{stem}{new}{}", &name[..k], &name[k + w.len()..]));
            }
        }
        let w = format!("{stem}othiolate");
        if let Some(k) = low.find(&w).filter(|_| on('s')) {
            return Some(format!("{}{stem}othioate{}", &name[..k], &name[k + w.len()..]));
        }
        let w = format!("{stem}othionate");
        if let Some(k) = low.find(&w) {
            // ("triphenyl phosphorothionate": every group is on oxygen.)
            let n = match stem {
                "phosphor" => 3,
                "phosphon" => 2,
                _ => 1,
            };
            let letters = if on('o') || on('s') { String::new() } else { format!("{}-", vec!["O"; n].join(",")) };
            if !letters.is_empty() && name[..k].trim().contains(' ') {
                return None;
            }
            return Some(format!("{letters}{}{stem}othioate{}", &name[..k], &name[k + w.len()..]));
        }
    }
    None
}

/// "tetraphenylimidodiphosphinic acid": the amide of one phosphinic acid with the acyl group of the
/// other on its nitrogen atom.
fn imidodiphosphinic(_: &str, low: &str) -> Option<String> {
    let h = low.strip_suffix("diphosphinic acid")?;
    let (h, thio) = [("dithioimido", true), ("imidodithio", true), ("imido", false)].iter().find_map(|(w, t)| h.strip_suffix(w).map(|h| (h, *t)))?;
    let g = h.trim_end_matches([' ', '-']).strip_prefix("tetra")?;
    let g = crate::phosphorus::bare(g.trim_start_matches('-'));
    crate::phosphorus::groups(g, None).filter(|x| x.len() == 1)?;
    let two = if g.starts_with(|c: char| c.is_ascii_digit()) || g.contains(['(', '-']) { format!("bis({g})") } else { format!("di({g})") };
    Some(match thio {
        true => format!("N-[{two}phosphinothioyl]-P,P-{two}phosphinothioic amide"),
        false => format!("N-[{two}phosphinoyl]-P,P-{two}phosphinic amide"),
    })
}

fn bisboronic(name: &str, low: &str) -> Option<String> {
    let k = low.find("bisboronic acid").filter(|&k| low[..k].ends_with("ylene") || low[..k].ends_with("-diyl"))?;
    Some(format!("{}diboronic acid{}", &name[..k], &name[k + "bisboronic acid".len()..]))
}

/// "tetraethyl ethylene bisphosphate": the number of the acids without marks.
fn bisphosphate(name: &str, low: &str) -> Option<String> {
    let (front, last) = low.rsplit_once(' ')?;
    let (number, acid) = ["bis", "tris", "tetrakis"].iter().find_map(|m| last.strip_prefix(m).map(|a| (*m, a)))?;
    let polyvalent = front.split(' ').any(|w| w.ends_with("ylene") || w.ends_with("diyl") || w.ends_with("triyl"));
    (["phosphate", "phosphite", "phosphorothioate", "phosphorodithioate", "sulfate"].contains(&acid) && polyvalent).then(|| format!("{} {number}({acid})", &name[..front.len()]))
}

/// A group between two nitrogen atoms in today's words, the one towards the middle of the
/// name first where `out`: "1,2-ethanediyl", "ethylene" → "ethane-1,2-diyl" or "ethane-2,1-diyl".
fn between(group: &str, out: bool) -> Option<String> {
    const CHAINS: &[(&str, &str, usize)] = &[
        ("ethylene", "ethane", 2),
        ("trimethylene", "propane", 3),
        ("tetramethylene", "butane", 4),
        ("pentamethylene", "pentane", 5),
        ("hexamethylene", "hexane", 6),
    ];
    let group = crate::phosphorus::bare(group);
    if let Some(g) = group.strip_prefix("oxy").filter(|_| out) {
        return Some(format!("oxy{}", between(g.trim_start_matches('-'), out)?));
    }
    CHAINS.iter().find_map(|(old, chain, n)| {
        let same = group == *old || [format!("1,{n}"), format!("{n},1")].iter().any(|l| group == format!("{l}-{chain}diyl") || group == format!("{chain}-{l}-diyl"));
        same.then(|| if out { format!("{chain}-{n},1-diyl") } else { format!("{chain}-1,{n}-diyl") })
    })
}

/// The amine of such an acid, all its nitrogen atoms at the ends without their acids:
/// "1,2-ethanediyldinitrilo" → "ethane-1,2-diyldinitrilo",
/// "[(carboxymethyl)imino]bis(ethylenenitrilo)" →
/// "[(carboxymethyl)azanediyl]bis(ethane-2,1-diylnitrilo)".
fn nitrilo_core(t: &str) -> Option<String> {
    let t = crate::phosphorus::bare(t.trim());
    if let Some(g) = ["dinitrilo", "bis(nitrilo)", "bis(azanetriyl)"].iter().find_map(|w| t.strip_suffix(w)) {
        let g = g.trim_end_matches('-');
        return Some(match between(g, false) {
            Some(g) => format!("{g}dinitrilo"),
            None if g.starts_with(['(', '[', '{']) || g.ends_with("phenylene") => format!("{g}dinitrilo"),
            None => format!("({g})dinitrilo"),
        });
    }
    let (middle, arm) = [("nitrilo)", "bis("), ("nitrilo]", "bis[")].iter().find_map(|(end, bis)| t.strip_suffix(end)?.rsplit_once(bis))?;
    let arm = between(arm.trim_end_matches('-'), true)?;
    let middle = crate::phosphorus::bare(middle.trim_end_matches('-'));
    let middle = match middle {
        "imino" | "azanediyl" => "azanediyl".to_string(),
        "oxy" => "oxy".to_string(),
        "thio" | "sulfanediyl" => "sulfanediyl".to_string(),
        m => match m.strip_suffix("imino").or_else(|| m.strip_suffix("azanediyl")) {
            Some(g) => format!("[{g}azanediyl]"),
            None => between(m, false)?,
        },
    };
    Some(format!("{middle}bis({arm}nitrilo)"))
}

/// The text in the first enclosing marks of a name, and what follows them.
fn enclosed(t: &str) -> Option<(&str, &str)> {
    let mut depth = 0i32;
    if !t.starts_with(['(', '[', '{']) {
        return None;
    }
    t.char_indices().find_map(|(i, c)| {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            _ => {}
        }
        (depth == 0).then(|| (&t[1..i], &t[i + 1..]))
    })
}

/// "[[(carboxymethyl)imino]bis(ethylenenitrilo)]tetraacetic acid": the index names of EDTA and its
/// like in today's words.
fn aminoacetic(_: &str, low: &str) -> Option<String> {
    if !low.contains("nitrilo") || !low.ends_with("tetraacetic acid") {
        return None;
    }
    // (With the places of the four groups in front, or without.)
    let from = low.find(['(', '[', '{'])?;
    let places = &low[..from];
    if !(places.is_empty() || places.starts_with("2,2") && places.ends_with('-') && places.chars().all(|c| c == '2' || c == ',' || c == '-' || !c.is_alphanumeric())) {
        return None;
    }
    let (core, rest) = enclosed(&low[from..])?;
    let said = format!("2,2\u{2032},2\u{2033},2\u{2034}-[{}]tetraacetic acid", nitrilo_core(core)?);
    (rest == "tetraacetic acid" && said != low).then_some(said)
}

/// "(nitrilotrimethylene)triphosphonic acid".
fn nitrilotrimethylene(_: &str, low: &str) -> Option<String> {
    let rest = low.trim_start_matches(['(', '[']).strip_prefix("nitrilotrimethylene")?;
    let acid = rest.trim_start_matches([')', ']']).strip_prefix("tri")?;
    let acid = crate::phosphorus::bare(acid.strip_prefix('s').unwrap_or(acid));
    (acid == "phosphonic acid").then(|| "[nitrilotris(methylene)]tris(phosphonic acid)".to_string())
}

/// "[1,2-ethanediylbis[nitrilobis(methylene)]]tetrakisphosphonic acid": the structure, from that of
/// the acetic acid with the same amine.
fn aminophosphonic(low: &str, reader: Reader) -> Option<Doc> {
    // (The places of the four acids in front, "P,P′,P″,P‴-".)
    let from = low.find(['(', '[', '{']).filter(|&k| low.starts_with("p,p") && low[..k].ends_with('-')).unwrap_or(0);
    let short = ["nitrilobis(methylene)", "nitrilodimethylene"].iter().find(|w| low.contains(**w))?;
    // (Without marks around all of the amine: "ethylenebis(nitrilodimethylene)tetraphosphonic acid".)
    let tail = low.rfind("tetra").filter(|&k| ["phosphonic acid", "(phosphonic acid)"].contains(&low[k + 5..].trim_start_matches("kis")))?;
    let core = low[from..tail].trim_end_matches('-').replace(short, "nitrilo").replace("[nitrilo]", "(nitrilo)");
    let core = nitrilo_core(&core)?;
    let mut d = crate::formats::expand_labels(&reader(&format!("2,2\u{2032},2\u{2033},2\u{2034}-[{core}]tetraacetic acid"))?);
    let acids: Vec<usize> = (0..d.atoms.len())
        .filter(|&c| {
            let nb = d.neighbors(c);
            d.atoms[c].el == 6 && nb.len() == 3 && nb.iter().filter(|&&x| d.atoms[x].el == 8 && d.neighbors(x).len() == 1).count() == 2
        })
        .collect();
    if acids.len() != 4 {
        return None;
    }
    for c in acids {
        d.atoms[c].el = 15;
        crate::readusual::attach(&mut d, c, 8, 1);
    }
    crate::readusual::redrawn(&d)
}

/// The structure of an amine with a phosphonomethyl group in the place of each hydrogen atom of
/// its nitrogen atoms.
pub(crate) fn drawn(name: &str, reader: Reader) -> Option<Doc> {
    let low = name.to_ascii_lowercase();
    if let Some(d) = aminophosphonic(&low, reader) {
        return Some(d);
    }
    let end = low.find("methylenephosphonic acid").or_else(|| low.find("methylene phosphonic acid")).or_else(|| low.find("methylphosphonic acid")).or_else(|| low.find("methanephosphonic acid"))?;
    let tail = low[end..].trim_end_matches([')', ']']);
    if !tail.ends_with(" acid") || low.matches("phosphonic").count() != 1 {
        return None;
    }
    let head = low[..end].trim_end_matches(['(', '[', ' ', '-']);
    let (head, k) = [("tetrakis", 4), ("tetra", 4), ("pentakis", 5), ("penta", 5), ("hexakis", 6), ("hexa", 6), ("tris", 3), ("tri", 3), ("bis", 2), ("di", 2)].iter().find_map(|(m, k)| head.strip_suffix(m).map(|h| (h, *k)))?;
    let head = head.trim_end_matches([' ', '-']);
    // "ethylenediamine-N,N,N',N'-": the places of all of them.
    let head = match head.rsplit_once('-') {
        Some((h, l)) if l.split(',').count() == k && l.split(',').all(|x| x.starts_with('n')) => h,
        _ => head,
    };
    let mut d = match head {
        "nitrilo" | "amino" if k == 3 => crate::formats::parse_smiles("N").ok()?,
        "imino" if k == 2 => crate::formats::parse_smiles("N").ok()?,
        "(ethylenedinitrilo)" | "ethylenedinitrilo" => crate::formats::parse_smiles("NCCN").ok()?,
        h if h.ends_with("amine") => crate::formats::expand_labels(&reader(h).or_else(|| crate::readmore::read(h, reader))?),
        _ => return None,
    };
    let mut on: Vec<usize> = (0..d.atoms.len()).filter(|&a| d.atoms[a].el == 7 && d.atoms[a].charge == 0).flat_map(|a| vec![a; d.implicit_h(a).max(0) as usize]).collect();
    if head == "imino" {
        on.truncate(2);
    }
    if on.len() != k || d.fragments().len() != 1 {
        return None;
    }
    for n in on {
        let c = crate::readusual::attach(&mut d, n, 6, 1);
        let p = crate::readusual::attach(&mut d, c, 15, 1);
        for order in [2, 1, 1] {
            crate::readusual::attach(&mut d, p, 8, order);
        }
    }
    crate::readusual::redrawn(&d)
}

#[cfg(test)]
mod tests {
    fn reads(name: &str, smi: &str) {
        let d = crate::names::typed_name(name).unwrap_or_else(|_| panic!("{name} is not read"));
        let want = crate::formats::parse_smiles(smi).unwrap();
        assert!(crate::names::same_structure(&crate::formats::expand_labels(&d), &crate::formats::expand_labels(&want)), "{name}: {}", crate::formats::write_smiles(&d));
    }

    #[test]
    fn older_names_of_acids_with_several_phosphorus_atoms() {
        for (name, smi) in [
            ("1-hydroxypropylidene-1,1-diphosphonic acid", "CCC(O)(P(=O)(O)O)P(=O)(O)O"),
            ("tetraethyl ethylidene-1,1-bisphosphonate", "CC(P(=O)(OCC)OCC)P(=O)(OCC)OCC"),
            ("1,3-propylenediphosphonic acid", "OP(=O)(O)CCCP(=O)(O)O"),
            ("vinylidenediphosphonic acid", "C=C(P(=O)(O)O)P(=O)(O)O"),
            ("tetramethyl m-xylylenediphosphonate", "COP(=O)(OC)Cc1cccc(c1)CP(=O)(OC)OC"),
            ("thiamine diphosphate", "CC1=C(SC=[N+]1CC2=CN=C(N=C2N)C)CCOP(=O)(O)OP(=O)(O)[O-]"),
            ("([1,1'-biphenyl]-3,4'-diyl)diphosphonic acid", "OP(=O)(O)c1cccc(c1)-c1ccc(cc1)P(=O)(O)O"),
            ("tetramethyl 1,2-ethylenediphosphonate", "COP(=O)(OC)CCP(=O)(OC)OC"),
            ("1,4-butanediphosphonic acid", "OP(=O)(O)CCCCP(=O)(O)O"),
            ("1,3-benzenediphosphonic acid", "OP(=O)(O)c1cccc(c1)P(=O)(O)O"),
            ("1,3-phenylenebisboronic acid", "OB(O)c1cccc(c1)B(O)O"),
            ("nitrilotris(methylphosphonic acid)", "OP(=O)(O)CN(CP(=O)(O)O)CP(=O)(O)O"),
            ("iminobis(methylphosphonic acid)", "OP(=O)(O)CNCP(=O)(O)O"),
            ("ethylenediamine tetra(methylene phosphonic acid)", "OP(=O)(O)CN(CCN(CP(=O)(O)O)CP(=O)(O)O)CP(=O)(O)O"),
            ("O,O-dimethyl S-phenyl phosphorothiolate", "COP(=O)(OC)Sc1ccccc1"),
            ("triphenyl phosphorothionate", "S=P(Oc1ccccc1)(Oc1ccccc1)Oc1ccccc1"),
            ("O,O-diethyl S-propyl phosphorothiolothionate", "CCOP(=S)(OCC)SCCC"),
            ("tetramethylimidodiphosphinic acid", "CP(C)(=O)NP(C)(C)=O"),
            ("tetraphenyldithioimidodiphosphinic acid", "S=P(c1ccccc1)(c1ccccc1)NP(=S)(c1ccccc1)c1ccccc1"),
            ("tetraphenyl ethylene bisphosphate", "O=P(Oc1ccccc1)(Oc1ccccc1)OCCOP(=O)(Oc1ccccc1)Oc1ccccc1"),
            ("hydroquinone bis(diphenyl phosphate)", "O=P(Oc1ccccc1)(Oc1ccccc1)Oc1ccc(cc1)OP(=O)(Oc1ccccc1)Oc1ccccc1"),
            ("glycerol 1,2-bis(dihydrogen phosphate)", "OCC(OP(=O)(O)O)COP(=O)(O)O"),
            ("Phosphonic acid, P,P'-methylenebis-, P,P,P',P'-tetramethyl ester", "COP(=O)(OC)CP(=O)(OC)OC"),
            ("Phosphonic acid, methylenebis-, tetrapropyl ester", "CCCOP(=O)(OCCC)CP(=O)(OCCC)OCCC"),
            ("Diphosphoric acid, tetraphenyl ester", "O=P(Oc1ccccc1)(Oc1ccccc1)OP(=O)(Oc1ccccc1)Oc1ccccc1"),
            ("biphenyl-3,3'-diboronic acid", "OB(O)c1cccc(c1)-c1cccc(c1)B(O)O"),
        ] {
            reads(name, smi);
        }
    }
}
