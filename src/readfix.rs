//! Spellings common in published names (ChemDraw and older usage) rewritten into the forms the
//! name reader knows: "p-tolyl" → "(4-methylphenyl)", "4-fluorobenzyl" → "(4-fluorophenyl)methyl",
//! "benzo[d]thiazol" → "1,3-benzothiazol", "[1,1′-biphenyl]-4-yl" → "(4-phenylphenyl)",
//! "(methylthio)" → "(methylsulfanyl)", "1-phenyl-3-methylurea" → "N-phenyl-N′-methylurea".
//! Used only when a name can't be read as written, so names that read already never change.

/// The name in lower case, rewritten; None when nothing changed.
// A name copied from a page often arrives damaged: broken at the end of a line ("…-3- yl)…",
// "imida zolidine"), with invisible hyphenation marks in it, with a space inside the square
// brackets of a fusion name, or with the number the compound has in the paper after it. Such
// a name is not read as it is written; the readings below are then tried in turn.

fn is_hyphen(c: char) -> bool {
    matches!(c, '-' | '‐' | '‑' | '‒' | '–' | '−')
}

/// The content of square brackets that are fusion letters or locants ("b", "2,1-a", "1,4",
/// "3′,2′:3,4"), not a group.
fn descriptor(content: &[char]) -> bool {
    let mut letters = 0;
    !content.is_empty()
        && content.len() <= 14
        && content.iter().all(|&c| {
            letters = if c.is_ascii_lowercase() { letters + 1 } else { 0 };
            (c.is_ascii_digit() || c.is_ascii_lowercase() || matches!(c, ',' | '-' | ':' | '.' | '′' | '\'')) && letters <= 3
        })
}

/// The name without the marks of its damage that can only be damage: invisible characters,
/// spaces after a hyphen or an opening bracket, before a closing one, and around the square
/// brackets of a fusion name.
fn mended(name: &str) -> String {
    // The marks that stand for a prime after a locant: "2,2’-bipyridine", "N´-benzyl",
    // "4ʹ-cyano", "3”-methyl".
    let raw: Vec<char> = name.chars().collect();
    let like = |c: char| matches!(c, '’' | '‘' | 'ʹ' | '´' | '`' | 'ʼ' | '′' | '\'' | '”' | '″' | 'ʺ');
    let mut primed = String::new();
    for (i, &c) in raw.iter().enumerate() {
        let after_locant = i > 0 && (raw[i - 1].is_ascii_alphanumeric() || like(raw[i - 1]));
        let ends = raw.get(i + 1).is_none_or(|n| !n.is_alphabetic());
        match c {
            '’' | '‘' | 'ʹ' | '´' | '`' | 'ʼ' if after_locant && ends => primed.push('\''),
            '”' | '″' | 'ʺ' if after_locant && ends => primed.push_str("''"),
            _ => primed.push(c),
        }
    }
    let cs: Vec<char> = primed
        .chars()
        .filter(|c| !matches!(c, '\u{ad}' | '\u{200b}' | '\u{200c}' | '\u{200d}' | '\u{2060}' | '\u{feff}'))
        .map(|c| if c.is_whitespace() { ' ' } else { c })
        .collect();
    let mut out: Vec<char> = Vec::new();
    for i in 0..cs.len() {
        if cs[i] != ' ' {
            out.push(cs[i]);
            continue;
        }
        let (Some(&p), Some(&n)) = (out.last(), cs[i + 1..].iter().find(|c| **c != ' ')) else { continue };
        if p == ' ' {
            continue;
        }
        // "[1,4] dioxine", "indolo [2,1-a]isoquinoline"
        let after_descriptor = p == ']' && (n == '[' || n.is_ascii_lowercase()) && out.iter().rposition(|c| *c == '[').is_some_and(|k| descriptor(&out[k + 1..out.len() - 1]));
        let before_descriptor = n == '['
            && matches!(p, 'o' | 'a' | ']')
            && cs[i + 1..].iter().position(|c| *c == '[').is_some_and(|a| cs[i + 1 + a..].iter().position(|c| *c == ']').is_some_and(|b| descriptor(&cs[i + 2 + a..i + 1 + a + b])));
        // A space before a hyphen: after a locant, a prime or a closing bracket ("7 - fluoro…",
        // "…phenoxy) -2-chloro…"), or before a locant ("methyl - 4-…" is left to the variants).
        let after_hyphen = cs[i + 1..].iter().filter(|c| **c != ' ').nth(1).copied();
        let locant = |c: char| c.is_ascii_digit() || matches!(c, '′' | '\'');
        let spaced = is_hyphen(n) && after_hyphen.is_some_and(|c| c.is_alphanumeric() || matches!(c, '(' | '[' | '{')) && (locant(p) || matches!(p, ')' | ']' | '}'))
            || is_hyphen(p) && out.len() > 1 && (locant(out[out.len() - 2]) || matches!(out[out.len() - 2], ')' | ']' | '}')) && (n.is_alphanumeric() || matches!(n, '(' | '[' | '{'));
        // A space inside a list of locants: "2, 3-dimethyl", "(2Z, 4E)", "3a, 4", "[3′,4′: 6,7]".
        let before = if out.len() > 1 { out[out.len() - 2] } else { ' ' };
        let listed = matches!(p, ',' | ':') && n.is_ascii_digit() && (locant(before) || before.is_ascii_alphabetic() && out.len() > 2 && out[out.len() - 3].is_ascii_digit())
            || p == ',' && n == 'N' && before == 'N';
        // A space inside the letter of a nitrogen atom, "N′′′ ′1", "N 3-methyl".
        let mark = |c: char| like(c) || c == '‴';
        let raised = |c: char| c.is_ascii_digit() || "⁰¹²³⁴⁵⁶⁷⁸⁹".contains(c);
        // (Not that of a drawing's letters in front of the name, "N Me H N 5-chloro-…".)
        let a_word = |k: usize| out[..k].iter().rev().skip(1).take_while(|c| **c != ' ').count() > 3;
        let of_nitrogen = (p == 'N' || mark(p))
            && out.iter().rposition(|c| !mark(*c)).is_some_and(|k| out[k] == 'N' && (k == 0 || matches!(out[k - 1], '-' | ',' | '(' | '[' | '{') || out[k - 1] == ' ' && a_word(k)))
            && cs[i + 1..].iter().find(|c| !mark(**c) && !raised(**c) && **c != ' ').is_some_and(|c| *c == ',' || is_hyphen(*c))
            && (mark(n) || raised(n));
        let drop = is_hyphen(p) && !is_hyphen(n) && out.len() > 1 && out[out.len() - 2] != ' '
            || of_nitrogen
            || spaced
            || matches!(p, '(' | '[' | '{')
            || matches!(n, ')' | ']' | '}' | ',')
            || listed
            || after_descriptor
            || before_descriptor;
        // "17H cyclopenta[a]phenanthrene": the hyphen after an indicated hydrogen, lost.
        if p == 'H' && before.is_ascii_digit() && (n.is_ascii_lowercase() || n == '[') {
            out.push('-');
        } else if !drop {
            out.push(' ');
        }
    }
    lost_hyphens(out.into_iter().collect::<String>().trim())
}

/// The hyphens a name lost where they can only have been: after an indicated hydrogen
/// ("1Hdibenzo[b,e]…"), between a bracket and the locants after it ("(3-nitrophenyl)8,9-
/// dihydro…"), and between a locant and the bracket of its group ("4(trifluoromethyl)benzyl").
fn lost_hyphens(name: &str) -> String {
    let cs: Vec<char> = name.chars().collect();
    let mut out = String::new();
    for i in 0..cs.len() {
        out.push(cs[i]);
        let Some(&next) = cs.get(i + 1) else { break };
        let digit = |k: usize| cs.get(k).is_some_and(|c| c.is_ascii_digit());
        let after_h = cs[i] == 'H' && i > 0 && digit(i - 1) && next.is_ascii_lowercase() && cs[i + 1..].iter().take_while(|c| c.is_ascii_lowercase()).count() > 3;
        let run = cs[i + 1..].iter().take_while(|c| c.is_ascii_digit() || **c == ',').count();
        let after_bracket = matches!(cs[i], ')' | ']' | '}') && digit(i + 1) && cs.get(i + 1 + run).is_some_and(|c| is_hyphen(*c)) && cs.get(i + 2 + run).is_some_and(|c| c.is_alphabetic() || *c == '(');
        let start = (0..=i).rev().take_while(|&k| digit(k)).last();
        let before_group = matches!(next, '(' | '[') && start.is_some_and(|s| s == 0 || matches!(cs[s - 1], '(' | '[' | '-')) && cs.get(i + 2).is_some_and(|c| c.is_ascii_alphabetic()) && cs.get(i + 3).is_some_and(|c| c.is_ascii_lowercase());
        if after_h || after_bracket || before_group {
            out.push('-');
        }
    }
    out
}

/// The name without the number its compound has in the paper ("… acetate 12a", "… (3b)",
/// "… ((E)-20v)"), without a dash left at its end, and without parentheses around the whole.
fn without_label(name: &str) -> Option<String> {
    let cs: Vec<char> = name.chars().collect();
    // Parentheses around the whole name.
    if cs.first() == Some(&'(') && cs.last() == Some(&')') {
        let mut depth = 0;
        let whole = cs.iter().enumerate().all(|(i, c)| {
            match c {
                '(' => depth += 1,
                ')' => depth -= 1,
                _ => {}
            }
            depth > 0 || i == cs.len() - 1
        });
        if whole && depth == 0 && cs.len() > 2 && cs.contains(&' ') {
            return Some(cs[1..cs.len() - 1].iter().collect());
        }
    }
    let (head, tail) = name.rsplit_once(' ')?;
    // (A dash between the name and its number: "… acetate – 12".)
    let head = match head.rsplit_once(' ') {
        Some((h, dash)) if !dash.is_empty() && dash.chars().all(|c| is_hyphen(c) || c == '—') => h,
        _ => head,
    };
    if head.ends_with(|c: char| is_hyphen(c) || c == ',') || head.is_empty() {
        return None;
    }
    if tail.chars().all(|c| is_hyphen(c) || c == '—') {
        return Some(head.to_string());
    }
    let mut t = tail;
    while let Some(inner) = t.strip_prefix('(').and_then(|x| x.strip_suffix(')')).or_else(|| t.strip_prefix('[').and_then(|x| x.strip_suffix(']'))) {
        t = inner;
    }
    for pre in ["(E)-", "(Z)-", "(R)-", "(S)-", "(±)-", "(+)-", "(-)-", "(−)-", "rac-", "ent-", "cis-", "trans-", "syn-", "anti-", "E-", "Z-", "R-", "S-"] {
        if let Some(r) = t.strip_prefix(pre) {
            t = r;
            break;
        }
    }
    let core: Vec<char> = t.chars().collect();
    let caps = core.iter().take_while(|c| c.is_ascii_uppercase()).count();
    let digits = core[caps..].iter().take_while(|c| c.is_ascii_digit()).count();
    let rest = &core[caps + digits..];
    (caps <= 2 && (1..=4).contains(&digits) && rest.len() <= 3 && rest.iter().all(|c| c.is_ascii_lowercase() || matches!(c, '′' | '\''))).then(|| head.to_string())
}

/// The name without the atom labels of its structure's picture before it
/// ("OH O OEt F F Ethyl 2,2-difluoro-…").
fn without_lead(name: &str) -> Option<String> {
    const LABELS: &[&str] = &[
        "OH", "HO", "O", "N", "H", "F", "Cl", "Br", "I", "S", "P", "B", "Si", "Me", "MeO", "OMe", "OEt", "EtO", "Et", "Ph", "NH", "NH2", "HN", "H2N", "Boc", "Bn", "Ts", "Ac", "OAc", "AcO", "CF3", "F3C",
        "CN", "NC", "NO2", "O2N", "CO2Me", "CO2Et", "MeO2C", "EtO2C", "tBu", "t-Bu", "iPr", "i-Pr", "+", "–", "-",
    ];
    // Words of the text before the name: "MHz", "From", "STEP 2".
    const TEXT: &[&str] = &["MHz", "From", "Mass", "Step", "STEP", "Then", "Cage", "TFA"];
    if let Some((_, rest)) = name.split_once(' ').filter(|(w, _)| TEXT.contains(w)) {
        let rest = match rest.split_once(' ') {
            Some((n, r)) if n.chars().all(|c| c.is_ascii_digit()) => r,
            _ => rest,
        };
        return Some(rest.to_string());
    }
    let words: Vec<&str> = name.split(' ').collect();
    let k = words.iter().take_while(|w| LABELS.contains(w) || w.chars().all(|c| c.is_ascii_digit())).count();
    (k >= 2 && k < words.len()).then(|| words[k..].join(" "))
}

/// "(ethyl-phenyl-amino)" → "((ethyl)(phenyl)amino)", "(methoxy-phenoxy-phosphoryl)": two groups
/// on one atom, with hyphens between them.
fn separated(name: &str) -> String {
    let mut s = name.to_string();
    for w in ["-amino", "-phosphoryl", "-phosphanyl", "-phosphinyl"] {
        let mut from = 0;
        while let Some(k) = s[from..].to_lowercase().find(w).map(|k| k + from) {
            from = k + w.len();
            if !s.is_char_boundary(k) || !s.is_char_boundary(from) || !s[from..].starts_with([')', ']', '}']) {
                continue;
            }
            // Back to the bracket this one closes, with the hyphens outside others.
            let mut depth = 0i32;
            let mut cuts: Vec<usize> = Vec::new();
            let mut open = None;
            for (i, c) in s[..k].char_indices().rev() {
                match c {
                    ')' | ']' | '}' => depth += 1,
                    '(' | '[' | '{' if depth == 0 => {
                        open = Some(i + 1);
                        break;
                    }
                    '(' | '[' | '{' => depth -= 1,
                    '-' if depth == 0 => {
                        let before = s[..i].chars().next_back().is_some_and(|c| c.is_ascii_lowercase() || matches!(c, ')' | ']' | '}'));
                        let next = s[i + 1..].chars().next().is_some_and(|c| c.is_ascii_alphabetic() || matches!(c, '(' | '[' | '{'));
                        let own = ["tert", "sec", "cis", "trans", "iso", "n"].iter().any(|w| s[..i].to_lowercase().ends_with(w));
                        if before && next && !own && !s[i + 1..].starts_with("yl") {
                            cuts.push(i);
                        }
                    }
                    _ => {}
                }
            }
            let (Some(open), [cut]) = (open, cuts.as_slice()) else { continue };
            let (a, b) = (s[open..*cut].to_string(), s[*cut + 1..k].to_string());
            let group = |t: &str| {
                let t = t.to_lowercase();
                (t.ends_with("yl") || t.ends_with("oxy") || t.ends_with("amino") || t.ends_with([')', ']'])) && !["carbonyl", "sulfonyl", "sulfinyl", "oxy", "thio"].contains(&t.as_str())
            };
            if !group(&a) || !group(&b) || a.to_lowercase().ends_with("oxy") && w == "-amino" {
                continue;
            }
            let new = format!("({a})({b})");
            s = format!("{}{new}{}", &s[..open], &s[k + 1..]);
            from = open + new.len() + w.len() - 1;
        }
    }
    s
}

/// "pyrimidin-4yl", "1oxopentan-2-yl": a locant without its hyphen.
fn separated_digits(name: &str) -> String {
    let cs: Vec<char> = name.chars().collect();
    let mut out = String::new();
    for (i, &c) in cs.iter().enumerate() {
        out.push(c);
        let small = |k: usize| cs.get(k).is_some_and(|c| c.is_ascii_lowercase());
        if c.is_ascii_digit() && small(i + 1) && small(i + 2) {
            let start = cs[..i].iter().rposition(|c| !c.is_ascii_digit());
            if start.is_none_or(|k| matches!(cs[k], '-' | '(' | '[' | '{' | ' ' | ',')) {
                out.push('-');
            }
        }
    }
    out
}

/// "dimethyl2-oxo-2-phenylethylphosphonate": the space between the group of an ester and the
/// number that its acid begins with.
fn space_before_number(name: &str) -> String {
    const GROUPS: [&str; 9] = ["methyl", "ethyl", "propyl", "isopropyl", "butyl", "isobutyl", "tert-butyl", "allyl", "benzyl"];
    let low = name.to_ascii_lowercase();
    let whole = || name.to_string();
    if !["ate", "ite"].iter().any(|e| low.ends_with(e)) || name.len() != low.len() {
        return whole();
    }
    let Some(k) = low.find(|c: char| c.is_ascii_digit()).filter(|&k| k > 0) else { return whole() };
    let group = ["di", "tri", ""].iter().find_map(|m| low[..k].strip_prefix(m)).unwrap_or(&low[..k]);
    if !GROUPS.contains(&group) {
        return whole();
    }
    format!("{} {}", &name[..k], name[k..].replace(" -", "-"))
}

/// The name without the hyphens between two small letters, which is where a word broken at the
/// end of a line keeps one; not those a prefix is written with ("tert-butyl", "cis-…"). `all`:
/// without those between a closing bracket and a small letter as well.
fn without_breaks(name: &str, all: bool) -> String {
    const OWN: &[&str] = &[
        "tert", "sec", "iso", "neo", "cis", "trans", "syn", "anti", "exo", "endo", "alpha", "beta", "gamma", "delta", "meso", "rac", "ent", "rel", "para", "meta", "ortho", "all", "threo", "erythro", "myo", "nido", "closo", "arachno", "ribo", "arabino",
        "xylo", "lyxo", "gluco", "manno", "galacto", "allo", "altro", "gulo", "ido", "talo", "glycero", "bis", "tris", "poly", "ter", "bi", "di", "tri",
    ];
    let cs: Vec<char> = name.chars().collect();
    let mut out = String::new();
    for (i, &c) in cs.iter().enumerate() {
        let small = |k: usize| cs.get(k).is_some_and(|c| c.is_ascii_lowercase());
        if is_hyphen(c) && i > 0 && small(i + 1) && small(i + 2) {
            let word: String = {
                let from = cs[..i].iter().rposition(|c| !c.is_ascii_alphabetic()).map_or(0, |k| k + 1);
                cs[from..i].iter().collect::<String>().to_lowercase()
            };
            if word.len() > 1 && small(i - 1) && !OWN.iter().any(|w| word == *w || w.len() > 3 && word.ends_with(w)) || all && matches!(cs[i - 1], ')' | ']' | '}') {
                continue;
            }
        }
        out.push(c);
    }
    out
}

/// The readings to try for a name that is not read as it is written, the likeliest first.
pub fn repairs(name: &str) -> Vec<String> {
    let written = name.trim();
    let mut out: Vec<String> = Vec::new();
    let mut add = |s: String, out: &mut Vec<String>| {
        if !s.is_empty() && s != written && !out.contains(&s) && out.len() < 24 {
            out.push(s);
        }
    };
    let base = mended(written);
    add(base.clone(), &mut out);
    // The number of the compound, the labels of its picture.
    let mut cut = base.clone();
    for _ in 0..2 {
        match without_label(&cut) {
            Some(c) => cut = mended(&c),
            None => break,
        }
    }
    if let Some(c) = without_lead(&cut) {
        cut = c;
    }
    add(cut.clone(), &mut out);
    // A hyphen where the word was broken at the end of a line ("tetra-hydrofuran",
    // "(ethyl-amino)"), and then also after a group in brackets ("(ethyl(phenyl)-amino)").
    // First the groups of one atom, which older programs set apart in the same way
    // ("(methyl-phenyl-amino)").
    add(separated(&cut), &mut out);
    if !cut.contains("yl-methylamino") {
        for all in [false, true] {
            add(without_breaks(&cut, all), &mut out);
            add(separated_digits(&without_breaks(&cut, all)), &mut out);
        }
    }
    add(separated_digits(&cut), &mut out);
    add(space_before_number(&cut), &mut out);
    // A hyphen after a space: the space or the hyphen came with the break ("methyl -4-…").
    let cs: Vec<char> = cut.chars().collect();
    let stray: Vec<usize> = (1..cs.len().saturating_sub(1)).filter(|&i| cs[i - 1] == ' ' && is_hyphen(cs[i]) && (cs[i + 1].is_ascii_alphanumeric() || matches!(cs[i + 1], '(' | '[' | '{'))).collect();
    if !stray.is_empty() {
        let no_hyphen: String = cs.iter().enumerate().filter(|(i, _)| !stray.contains(i)).map(|(_, c)| *c).collect();
        let no_space: String = cs.iter().enumerate().filter(|(i, _)| !stray.contains(&(i + 1))).map(|(_, c)| *c).collect();
        add(no_hyphen, &mut out);
        add(no_space, &mut out);
    }
    // A word broken without a hyphen ("imida zolidine", "2-chloro ethanol", "(ethoxy carbonyl)"):
    // the spaces that can be such a break taken out, all at once, then each in turn. Between
    // the words of a name (outside all brackets) a space after a whole word is left alone:
    // after the group of an ester ("diethyl …phosphonate"), a cation, "acid", and before a
    // class word. A locant never follows a letter directly, so a space before one stays too.
    let words: Vec<String> = cut.split(' ').map(|w| w.to_lowercase()).collect();
    // (The acid may stand in marks: "ethane-1,2-diyl bis(methyl carbonate)".)
    let last = words.last().map(|w| w.trim_end_matches([')', ']', '}']).to_string()).unwrap_or_default();
    const CLASS: &[&str] = &["oxide", "sulfide", "selenide", "sulfoxide", "sulfone", "ether", "ketone", "anhydride", "hydrochloride", "hydrobromide", "hydrate", "chloride", "bromide", "iodide", "fluoride", "cyanide", "azide"];
    let ester = ["ate", "ite"].iter().any(|e| last.ends_with(e)) || CLASS.contains(&last.as_str());
    let mut depth = 0i32;
    let mut breaks: Vec<usize> = Vec::new();
    let mut hyphens: Vec<usize> = Vec::new();
    let mut word = 0;
    for (i, &c) in cs.iter().enumerate() {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            ' ' => {
                word += 1;
                let (left, right) = (words[word - 1].as_str(), words[word].as_str());
                let next = words.get(word + 1).map(|w| w.as_str()).unwrap_or("");
                if depth > 0 {
                    if right.starts_with(|c: char| c.is_alphabetic() || matches!(c, '(' | '[' | '{')) {
                        breaks.push(i);
                    }
                    continue;
                }
                // "bis (…)": a multiplying prefix before its bracket.
                if ["bis", "tris", "tetrakis"].iter().any(|m| left.ends_with(m)) && right.starts_with(|c: char| matches!(c, '(' | '[' | '{')) {
                    breaks.push(i);
                    continue;
                }
                // What stands outside the brackets of the word before: with a locant in it the
                // word is a list of prefixes, not the group of an ester.
                let outside: String = {
                    let mut d = 0;
                    left.chars()
                        .filter(|c| {
                            match c {
                                '(' | '[' | '{' => d += 1,
                                ')' | ']' | '}' => d -= 1,
                                _ => {}
                            }
                            d == 0 && !matches!(c, ')' | ']' | '}')
                        })
                        .collect()
                };
                let o: Vec<char> = outside.chars().collect();
                let located = (0..o.len().saturating_sub(1)).any(|k| o[k].is_ascii_digit() && o[k + 1] == '-') || outside.starts_with("n-") || outside.contains("-n-") || outside.starts_with("o-");
                // A locant after a whole prefix: its hyphen was lost ("N,N-diphenyl 2-(…)…").
                if right.starts_with(|c: char| c.is_ascii_digit()) && right.chars().skip_while(|c| c.is_ascii_digit() || matches!(c, ',' | '′' | '\'')).next() == Some('-') {
                    if !ester && located && left.ends_with(|c: char| c.is_alphabetic() || c == ')') {
                        hyphens.push(i);
                    }
                    continue;
                }
                if !right.starts_with(|c: char| c.is_alphabetic()) || CLASS.contains(&right) || ["acid", "ester", "salt"].contains(&right) {
                    continue;
                }
                let ends = |es: &[&str]| es.iter().any(|e| left.ends_with(e));
                let allowed = if ends(&["ate", "ite", "ium", "acid", "ester", "salt", "ide"]) {
                    // A whole word: the cation or the acid of a salt, an amide.
                    false
                } else if left.ends_with([')', ']', '}']) && ["yl", "ylene"].iter().any(|e| left.trim_end_matches([')', ']', '}']).ends_with(e)) {
                    // A group in brackets: a prefix of the last word, of a cation, of a
                    // phosphane oxide; before the acid of an ester it is the ester's group.
                    // (With primed locants before it, it joins two of the last word: "4,4′-[…] dibenzoate".)
                    right.ends_with("ium") || !ester || word > 1 && (located || outside.contains(['′', '\'', '’'])) || ["phosphine", "phosphane", "arsine", "arsane", "stibine"].iter().any(|e| right.ends_with(e)) && ["oxide", "sulfide", "selenide"].contains(&next)
                } else if ends(&["yl", "phenylene"]) {
                    // A group without brackets: with its locant ("…-5-vinyl cyclopentane…"),
                    // or before an acid that takes it as a prefix ("vinyl phosphonic acid").
                    !ester && (located || right.ends_with("ic") && next == "acid")
                } else if ends(&["amine", "ane", "ene", "ol", "one"]) {
                    // A parent hydride before its suffix ("benzene sulfonamide").
                    ["sulfon", "sulfin", "carbox", "carbonitrile", "carbaldehyde", "carbonyl", "boronic"].iter().any(|w| right.starts_with(w))
                } else {
                    true
                };
                if allowed {
                    breaks.push(i);
                }
            }
            _ => {}
        }
    }
    // (A locant keeps its hyphen: "pyrimidin-2 yl" is "pyrimidin-2-yl".)
    let joined = |ks: &[usize]| -> String {
        let mut t = String::new();
        for (i, &c) in cs.iter().enumerate() {
            if !ks.contains(&i) {
                t.push(c);
            } else if i > 0 && cs[i - 1].is_ascii_digit() || hyphens.contains(&i) {
                t.push('-');
            }
        }
        t
    };
    breaks.extend(hyphens.iter().copied());
    breaks.sort_unstable();
    if breaks.len() > 1 {
        add(joined(&breaks), &mut out);
    }
    for &k in breaks.iter().take(8) {
        add(joined(&[k]), &mut out);
    }
    out
}

/// Letter locants before the name of a nucleobase: a ring nitrogen atom is its number
/// ("N9-ethyladenine" is 9-ethyladenine), the amino group is "N" ("N6-benzyladenine",
/// "6-N-benzoyladenine", "N4-acetylcytosine", "N2-acetylguanine").
fn nucleobase_locants(s: &str) -> String {
    let Some((_, amino)) = [("adenine", "6"), ("cytosine", "4"), ("guanine", "2"), ("uracil", ""), ("thymine", ""), ("hypoxanthine", "")].into_iter().find(|(base, _)| s.ends_with(base)) else {
        return s.to_string();
    };
    let cs: Vec<char> = s.chars().collect();
    let mut out = String::new();
    let mut i = 0;
    while i < cs.len() {
        let start = i == 0 || matches!(cs[i - 1], '-' | '(' | '[' | '{' | ',');
        // "n9-", "n⁹-"
        if start && cs[i] == 'n' && i + 2 < cs.len() && cs[i + 2] == '-' {
            let d = match cs[i + 1] {
                '¹' => '1',
                '²' => '2',
                '³' => '3',
                '⁴' => '4',
                '⁶' => '6',
                '⁷' => '7',
                '⁹' => '9',
                c => c,
            };
            if d.is_ascii_digit() {
                if d.to_string() == amino {
                    out.push('n');
                } else {
                    out.push(d);
                }
                i += 2;
                continue;
            }
        }
        // "6-n-"
        if start && !amino.is_empty() && cs[i..].iter().collect::<String>().starts_with(&format!("{amino}-n-")) {
            out.push('n');
            i += amino.len() + 2;
            continue;
        }
        out.push(cs[i]);
        i += 1;
    }
    // A group on N-7 of a purine base: the base as its 7H form.
    let seven = {
        let mut depth = 0;
        let o: Vec<char> = out.chars().collect();
        (0..o.len()).any(|k| {
            match o[k] {
                '(' | '[' | '{' => depth += 1,
                ')' | ']' | '}' => depth -= 1,
                _ => {}
            }
            depth == 0 && o[k] == '7' && (k == 0 || matches!(o[k - 1], '-' | ',')) && matches!(o.get(k + 1), Some('-' | ','))
        })
    };
    if seven {
        for (base, form) in [("hypoxanthine", "-1,7-dihydro-6h-purin-6-one"), ("guanine", "-2-amino-1,7-dihydro-6h-purin-6-one"), ("adenine", "-7h-purin-6-amine")] {
            if let Some(front) = out.strip_suffix(base) {
                let form = if front.ends_with(|c: char| c.is_ascii_alphabetic() || c == ')' || c == ']') { form } else { &form[1..] };
                return format!("{front}{form}");
            }
        }
    }
    out
}

pub fn rewrite(name: &str) -> Option<String> {
    let mut s = name.to_lowercase().replace('\'', "′");
    // A whole name in common use.
    if let Some(known) = crate::readwords::known(&s) {
        return Some(known.to_string());
    }
    let before = s.clone();
    s = ester_space(&s);
    s = greek_chain_locants(&s);
    s = omitted_locants(&s);
    s = nucleobase_locants(&s);
    // Older names of groups, rings and acids.
    s = crate::readwords::older(&s);
    // Word for word.
    for (from, to) in WORDS {
        if s.contains(from) {
            // A replacement that starts with a locant needs a hyphen after a prefix:
            // "2-methylindoline" → "2-methyl-2,3-dihydro-1h-indole".
            if to.starts_with(|c: char| c.is_ascii_digit()) {
                let mut out = String::new();
                let mut rest = s.as_str();
                while let Some(k) = rest.find(from) {
                    out.push_str(&rest[..k]);
                    // (A component of a spiro name keeps its own: "spiro[indoline-3,2′-…]".)
                    if out.rfind("spiro[").is_some_and(|at| out[at..].matches('[').count() > out[at..].matches(']').count()) {
                        out.push_str(from);
                        rest = &rest[k + from.len()..];
                        continue;
                    }
                    if out.ends_with(|c: char| c.is_ascii_alphabetic()) {
                        out.push('-');
                    }
                    out.push_str(to);
                    rest = &rest[k + from.len()..];
                }
                out.push_str(rest);
                s = out;
            } else {
                s = s.replace(from, to);
            }
        }
    }
    // An acyl group spelt out stands in parentheses inside a word ("N-pivaloylaniline"), and
    // without them where it is a word of its own ("pivaloyl chloride").
    for group in ["(2,2-dimethylpropanoyl)", "(pyridine-4-carbonyl)", "(pyridine-3-carbonyl)", "(pyridine-2-carbonyl)", "(3-phenylprop-2-enoyl)"] {
        let bare = &group[1..group.len() - 1];
        s = s.replace(&format!("{group} "), &format!("{bare} "));
        if s.ends_with(group) {
            s = format!("{}{bare}", &s[..s.len() - group.len()]);
        }
    }
    s = crate::readwords::bare_words(&s);
    s = fusion_locants(&s);
    s = anamido(&s);
    if let Some(n) = double_bond_words(&s) {
        s = n;
    }
    // "cis-"/"trans-" at the start: the graph is the same without them.
    for w in ["trans-", "cis-"] {
        if let Some(r) = s.strip_prefix(w) {
            s = r.to_string();
        }
    }
    s = thio_prefixes(&s);
    s = allyl(&s);
    s = enclose_ring_yl(&s);
    s = methylene(&s);
    s = ethynyl_locant(&s);
    s = amido_groups(&s);
    s = oxime(&s);
    s = compound_methyl(&s);
    s = substituted_benzyl(&s);
    s = biphenyl(&s);
    s = urea_locants(&s);
    // ("(p-chlorobenzylamino)" has become "((4-chlorophenyl)methylamino)" by now.)
    if let Some(new) = crate::readwords::ring_methyl(&s) {
        s = new;
    }
    s = ring_e(&s);
    (s != before).then_some(s)
}

/// Rings with one kind of heteroatom or more whose name is often written without its last
/// letter: "1,4-dioxin", "dibenz[b,f]oxepin", "2,3-dihydro-1,4-benzodioxin-2-carboxylic acid".
/// (Before a vowel, "…dioxin-2-amine", it does not belong there.)
fn ring_e(s: &str) -> String {
    const RINGS: [&str; 16] = [
        "dioxin", "trioxin", "dithiin", "trithiin", "oxathiin", "oxepin", "thiepin", "dioxepin", "azepin", "oxocin", "thiocin", "azocin", "oxazin", "thiazin", "triazin", "tetrazin",
    ];
    let wants = |after: &str| {
        let number = |c: char| c.is_ascii_digit() || matches!(c, ',' | '\'' | '′' | 'a' | 'b');
        let suffix = after.strip_prefix('-').and_then(|r| r.trim_start_matches(number).strip_prefix('-'));
        after.is_empty() || after.starts_with(' ') || suffix.is_some_and(|x| ["carb", "sulf", "di", "tri", "thio"].iter().any(|c| x.starts_with(c)))
    };
    let mut out = s.to_string();
    for ring in RINGS {
        let mut from = 0;
        while let Some(k) = out[from..].find(ring).map(|k| from + k + ring.len()) {
            // ("phenoxathiin" is spelt so.)
            if wants(&out[k..]) && !out[..k].ends_with("phenoxathiin") {
                out.insert(k, 'e');
            }
            from = k;
        }
    }
    out
}

/// The words "cis" and "trans" in a row, one for each double bond of a diene or triene, as
/// letters: "trans,trans-1,3-…diene" → "(E,E)-1,3-…diene". They stand at the start of the name or
/// of one of its words.
pub(crate) fn double_bond_words(s: &str) -> Option<String> {
    let start = std::iter::once(0).chain(s.match_indices(' ').map(|(i, _)| i + 1)).find(|&i| {
        s[i..].split_once('-').is_some_and(|(w, _)| w.contains(',') && w.split(',').all(|w| w.eq_ignore_ascii_case("cis") || w.eq_ignore_ascii_case("trans")))
    })?;
    let (words, rest) = s[start..].split_once('-')?;
    let letters: Vec<&str> = words.split(',').map(|w| if w.eq_ignore_ascii_case("cis") { "Z" } else { "E" }).collect();
    let stem = ["", "", "dien", "trien", "tetraen", "pentaen", "hexaen"].get(letters.len()).copied()?;
    rest.contains(stem).then(|| format!("{}({})-{rest}", &s[..start], letters.join(",")))
}

/// Greek letters for the places on the chain of a carboxylic acid, the carbon atom next to the
/// carboxy group being α, as numbers: "γ-aminobutyric acid" → "4-aminobutyric acid",
/// "ethyl α-bromoisobutyrate" → "ethyl 2-bromoisobutyrate". Only where the name ends in a
/// chain acid, its anion, amide, nitrile or aldehyde, and only letters that are not inside
/// enclosing marks (there the letter belongs to a group: "α-methylbenzyl").
fn greek_chain_locants(s: &str) -> String {
    const CHAINS: [&str; 46] = [
        "acetic acid", "propionic acid", "propanoic acid", "isobutyric acid", "butyric acid", "butanoic acid", "isovaleric acid", "valeric acid",
        "pentanoic acid", "caproic acid", "hexanoic acid", "heptanoic acid", "octanoic acid", "succinic acid", "glutaric acid", "adipic acid",
        "pimelic acid", "acrylic acid", "crotonic acid", "levulinic acid", "acetate", "propionate", "propanoate", "isobutyrate",
        "butyrate", "butanoate", "isovalerate", "valerate", "pentanoate", "caproate", "hexanoate", "succinate", "glutarate", "adipate", "acrylate",
        "acetamide", "propionamide", "propanamide", "butyramide", "butanamide", "acetonitrile", "propionitrile", "butyronitrile",
        "acetaldehyde", "propionaldehyde", "butyraldehyde",
    ];
    const LETTERS: [(char, &str); 6] = [('\u{3b1}', "2"), ('\u{3b2}', "3"), ('\u{3b3}', "4"), ('\u{3b4}', "5"), ('\u{3b5}', "6"), ('\u{3b6}', "7")];
    let Some(chain) = CHAINS.iter().find(|c| s.ends_with(*c)) else { return s.to_string() };
    // The word that ends in the acid's name.
    let end = s.len() - chain.len();
    let start = s[..end].rfind(' ').map_or(0, |k| k + 1);
    let word: Vec<char> = s[start..end].chars().collect();
    let mut out = String::new();
    let mut depth = 0i32;
    let mut changed = false;
    for (i, &c) in word.iter().enumerate() {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            _ => {}
        }
        let number = LETTERS.iter().find(|l| l.0 == c).map(|l| l.1);
        let before = i == 0 || matches!(word[i - 1], '-' | ',');
        let after = matches!(word.get(i + 1), Some('-') | Some(','));
        match number {
            Some(n) if depth == 0 && before && after => {
                out.push_str(n);
                changed = true;
            }
            _ => out.push(c),
        }
    }
    if !changed {
        return s.to_string();
    }
    format!("{}{out}{}", &s[..start], &s[end..])
}

/// Locants the Blue Book leaves out of names on retained stems (P-14.3.4.5, P-14.3.4.6), put
/// back for the reader: "chloroacetic acid" → "2-chloroacetic acid", "difluoroacetic acid" →
/// "2,2-difluoroacetic acid". Only one simple prefix, with or without a multiplier.
fn omitted_locants(s: &str) -> String {
    const STEMS: [&str; 10] = ["acetic acid", "acetate", "acetamide", "acetaldehyde", "acetonitrile", "acetohydrazide", "acetyl ", "propanedioic acid", "propanediamide", "propanedinitrile"];
    for stem in STEMS {
        let Some(head) = s.strip_suffix(stem).or_else(|| stem.ends_with(' ').then(|| s.split_once(stem).map(|x| x.0)).flatten()) else { continue };
        if head.is_empty() || head.contains(|c: char| c.is_ascii_digit() || c == '(' || c == '[' || c == '-' || c == ' ') {
            continue;
        }
        let n = ["tetra", "tri", "di"].iter().position(|m| head.starts_with(m)).map_or(1, |k| 4 - k);
        let locants = vec!["2"; n].join(",");
        return format!("{}-{}{}", locants, head, &s[head.len()..]);
    }
    s.to_string()
}

/// Fixes applied before any reading (the name as written would read as something else):
/// a missing space after an ester's alkyl group ("methyl-4-(…)benzoate"), and ChemDraw's
/// "1,1-dioxido" for a ring S(=O)₂ or P=O in a name with no cation ("1,1-dioxo").
pub fn pre(name: &str) -> String {
    // "tetrone", "hexol", "tetramine": the "a" a multiplying prefix loses before a suffix that
    // begins with "a" or "o" is put back (P-16.7.1 c); the reader's own forms keep it.
    let name = &crate::iupac::restore_suffix_a(name);
    let s = ester_space(name);
    // (Beside a metal the oxygen atoms may be the anion's.)
    const METALS: &[&str] = &["copper", "iron", "zinc", "silver", "lead", "tin", "nickel", "cobalt", "manganese", "mercury", "gold"];
    let small = s.to_lowercase();
    if small.contains("ium") || small.contains('λ') || s.contains(' ') && METALS.iter().any(|m| small.starts_with(m)) {
        return s;
    }
    let mut out = String::new();
    let mut rest = s.as_str();
    while let Some(k) = rest.find("oxido") {
        let head = &rest[..k];
        let after = &rest[k + 5..];
        // "1,1-dioxido", "1-oxido": a locant list and a hyphen before, a ring or parent after.
        // Only "1,1-dioxido" (one atom, two O): the app writes "oxido" for O⁻ itself.
        let doubled = head.strip_suffix("di").and_then(|h| h.strip_suffix('-')).and_then(|h| {
            let locs = &h[h.char_indices().rev().find(|(_, c)| !(c.is_ascii_digit() || *c == ',')).map_or(0, |(i, c)| i + c.len_utf8())..];
            let v: Vec<&str> = locs.split(',').collect();
            (v.len() == 2 && v[0] == v[1] && !v[0].is_empty()).then_some(head.len() - 2)
        });
        if let Some(cut) = doubled.filter(|_| after.starts_with(|c: char| c.is_ascii_alphabetic() || c == '-')) {
            out.push_str(&head[..cut]);
            out.push_str("dioxo");
        } else if head.ends_with("1-") && !head.ends_with(|c: char| c.is_ascii_digit()) && ring_sulfur_first(after) {
            // "1-oxidotetrahydrothiophen-3-yl": a sulfoxide, written the same way.
            out.push_str(head);
            out.push_str("oxo");
        } else {
            out.push_str(&rest[..k + 5]);
        }
        rest = after;
    }
    out.push_str(rest);
    out
}

/// Whether a ring named next has its sulfur atom at position 1: "tetrahydrothiophen-3-yl",
/// "-2,3-dihydrobenzo[b]thiophen-3-yl", "thiomorpholin-4-yl".
fn ring_sulfur_first(after: &str) -> bool {
    let mut t = after.trim_start_matches('-');
    loop {
        let cut = t.trim_start_matches(|c: char| c.is_ascii_digit() || c == ',' || c == '-' || c == 'H' || c == 'h' && !t.starts_with("hexa"));
        let next = ["tetrahydro", "dihydro", "hexahydro", "benzo[b]", "benzo[c]"].iter().find_map(|w| cut.strip_prefix(w));
        match next {
            Some(n) => t = n,
            None => {
                t = cut;
                break;
            }
        }
    }
    ["thiophen", "thiopyran", "thiomorpholin", "thietan", "thian", "thiolan", "thiochroman", "thiochromen", "thioxanthen", "dithian", "dithiolan"].iter().any(|w| t.starts_with(w))
}

/// Plain replacements, longest first where one contains another.
const WORDS: &[(&str, &str)] = &[
    ("methacrylate", "2-methylprop-2-enoate"),
    ("methacrylic acid", "2-methylprop-2-enoic acid"),
    ("acrylate", "prop-2-enoate"),
    ("acrylic acid", "prop-2-enoic acid"),
    ("acrylamide", "prop-2-enamide"),
    ("p-tolyl", "(4-methylphenyl)"),
    ("m-tolyl", "(3-methylphenyl)"),
    ("o-tolyl", "(2-methylphenyl)"),
    ("p-anisyl", "(4-methoxyphenyl)"),
    ("p-toluenesulfonyl", "(4-methylbenzenesulfonyl)"),
    ("p-toluenesulphonyl", "(4-methylbenzenesulfonyl)"),
    ("4-toluenesulfonyl", "(4-methylbenzenesulfonyl)"),
    ("tosyl", "(4-methylbenzenesulfonyl)"),
    ("phthalimido", "(1,3-dioxo-1,3-dihydro-2h-isoindol-2-yl)"),
    ("4,4′-dimethoxytrityl", "[bis(4-methoxyphenyl)(phenyl)methyl]"),
    ("dimethoxytrityl", "[bis(4-methoxyphenyl)(phenyl)methyl]"),
    ("4-methoxytrityl", "[(4-methoxyphenyl)di(phenyl)methyl]"),
    ("monomethoxytrityl", "[(4-methoxyphenyl)di(phenyl)methyl]"),
    ("p-toluoyl", "(4-methylbenzoyl)"),
    // The nucleobases, with groups on them ("1-methyluracil", "9-benzyladenine").
    ("uracil", "pyrimidine-2,4(1h,3h)-dione"),
    ("thymine", "5-methylpyrimidine-2,4(1h,3h)-dione"),
    ("cytosine", "4-aminopyrimidin-2(1h)-one"),
    ("adenine", "9h-purin-6-amine"),
    ("guanine", "2-amino-1,9-dihydro-6h-purin-6-one"),
    ("hypoxanthine", "1,9-dihydro-6h-purin-6-one"),
    ("mesyl", "(methanesulfonyl)"),
    ("trityl", "(triphenylmethyl)"),
    ("benzhydryl", "(diphenylmethyl)"),
    ("pivaloyl", "(2,2-dimethylpropanoyl)"),
    ("isonicotinoyl", "(pyridine-4-carbonyl)"),
    ("nicotinoyl", "(pyridine-3-carbonyl)"),
    ("picolinoyl", "(pyridine-2-carbonyl)"),
    ("cinnamoyl", "(3-phenylprop-2-enoyl)"),
    ("phenethyl", "(2-phenylethyl)"),
    ("divinyl", "diethenyl"),
    ("vinyl", "ethenyl"),
    ("diallyl", "bis(prop-2-en-1-yl)"),
    ("propargyl", "(prop-2-yn-1-yl)"),
    ("isopentyl", "(3-methylbutyl)"),
    ("isobutyl", "(2-methylpropyl)"),
    ("neopentyl", "(2,2-dimethylpropyl)"),
    ("thioxo", "sulfanylidene"),
    ("1h-benzo[d]imidazol", "1h-benzimidazol"),
    ("benzo[d]imidazol", "benzimidazol"),
    ("benzo[d]thiazol", "1,3-benzothiazol"),
    ("benzo[d]oxazol", "1,3-benzoxazol"),
    ("benzo[d]isoxazol", "1,2-benzoxazol"),
    ("benzo[d]isothiazol", "1,2-benzothiazol"),
    ("benzo[d][1,3]dioxol", "1,3-benzodioxol"),
    ("benzo[d][1,3]dioxole", "1,3-benzodioxole"),
    ("dibenzo-p-dioxin", "dibenzo[b,e][1,4]dioxin"),
    ("dibenzo-1,4-dioxin", "dibenzo[b,e][1,4]dioxin"),
    ("dibenzo[1,4]dioxin", "dibenzo[b,e][1,4]dioxin"),
    ("1,4-benzodioxan", "2,3-dihydro-1,4-benzodioxin"),
    ("benzo[b][1,4]dioxin", "1,4-benzodioxin"),
    ("benzo[b][1,4]dioxepin", "1,5-benzodioxepin"),
    ("benzo[b][1,4]oxazin", "1,4-benzoxazin"),
    ("benzo[b][1,4]thiazin", "1,4-benzothiazin"),
    ("benzo[c][1,2,5]oxadiazol", "2,1,3-benzoxadiazol"),
    ("benzo[c][1,2,5]thiadiazol", "2,1,3-benzothiadiazol"),
    ("benzo[d][1,2,3]thiadiazol", "1,2,3-benzothiadiazol"),
    ("benzo[e][1,2,4]triazin", "1,2,4-benzotriazin"),
    ("benzo[d][1,3]oxazin", "3,1-benzoxazin"),
    ("benzo[b]thiophen", "1-benzothiophen"),
    ("benzo[b]furan", "1-benzofuran"),
    ("isobenzofuran", "2-benzofuran"),
    ("benzo[c]furan", "2-benzofuran"),
    ("benzofuran", "1-benzofuran"),
    ("1-1-benzofuran", "1-benzofuran"),
    ("2-1-benzofuran", "2-benzofuran"),
    ("isobenzothiophen", "2-benzothiophen"),
    ("benzo[c]thiophen", "2-benzothiophen"),
    ("benzothiophen", "1-benzothiophen"),
    ("1-1-benzothiophen", "1-benzothiophen"),
    ("2-1-benzothiophen", "2-benzothiophen"),
    ("tetrahydro-2h-pyran-", "oxan-"),
    ("tetrahydro-2h-pyran", "oxane"),
    ("tetrahydropyran-", "oxan-"),
    ("tetrahydrofuran-", "oxolan-"),
    ("tetrahydrofuran", "oxolane"),
    ("tetrahydrothiophen-", "thiolan-"),
    ("isoindoline-1,3-dione", "1h-isoindole-1,3(2h)-dione"),
    ("phenylethynyl", "(2-phenylethynyl)"),
    ("((2-phenylethynyl))", "(2-phenylethynyl)"),
    ("methylenedioxy", "methylenedioxy"),
    ("benzamido", "benzoylamino"),
    ("adamantan", "tricyclo[3.3.1.1³,⁷]decan"),
    ("cuban", "pentacyclo[4.2.0.0²,⁵.0³,⁸.0⁴,⁷]octan"),
    ("1,2-xylene", "1,2-dimethylbenzene"),
    ("1,3-xylene", "1,3-dimethylbenzene"),
    ("1,4-xylene", "1,4-dimethylbenzene"),
    ("perfluorophenyl", "pentafluorophenyl"),
    ("perfluoroethyl", "pentafluoroethyl"),
    ("styryl", "(2-phenylethenyl)"),
    ("1,1-dioxidothiomorpholino", "(1,1-dioxothiomorpholin-4-yl)"),
    ("1,1-dioxothiomorpholino", "(1,1-dioxothiomorpholin-4-yl)"),
    ("thiomorpholino", "(thiomorpholin-4-yl)"),
    ("morpholino", "(morpholin-4-yl)"),
    ("piperidino", "(piperidin-1-yl)"),
    ("pyrrolidino", "(pyrrolidin-1-yl)"),
    ("sulfaneyl", "sulfanyl"),
    ("1,3-dioxoisoindolin-2-yl", "1,3-dioxo-1,3-dihydro-2h-isoindol-2-yl"),
    ("isoindolin-", "2,3-dihydro-1h-isoindol-"),
    ("indolin-", "2,3-dihydro-1h-indol-"),
    ("indoline", "2,3-dihydro-1h-indole"),
    ("picolinamide", "pyridine-2-carboxamide"),
    ("picolinate", "pyridine-2-carboxylate"),
    ("hydrazono", "hydrazinylidene"),
    ("thiophosphoryl", "phosphorothioyl"),
    ("diethyl malonate", "diethyl propanedioate"),
    ("dimethyl malonate", "dimethyl propanedioate"),
    ("malonate", "propanedioate"),
    // The other retained names of dicarboxylic acids, as anions and esters ("diethyl succinate",
    // "dimethyl terephthalate", "sodium ethyl succinate").
    ("terephthalate", "benzene-1,4-dicarboxylate"),
    ("isophthalate", "benzene-1,3-dicarboxylate"),
    ("phthalate", "benzene-1,2-dicarboxylate"),
    ("succinate", "butanedioate"),
    ("oxalate", "ethanedioate"),
    ("glutarate", "pentanedioate"),
    ("adipate", "hexanedioate"),
    // Retained names of acids with groups on them ("4-aminobutyric acid", "2-chloropropionic
    // acid"), and their amides, nitriles and aldehydes.
    ("isobutyric acid", "2-methylpropanoic acid"),
    ("butyric acid", "butanoic acid"),
    ("propionic acid", "propanoic acid"),
    ("isovaleric acid", "3-methylbutanoic acid"),
    ("valeric acid", "pentanoic acid"),
    ("caproic acid", "hexanoic acid"),
    ("succinic acid", "butanedioic acid"),
    ("glutaric acid", "pentanedioic acid"),
    ("adipic acid", "hexanedioic acid"),
    ("levulinic acid", "4-oxopentanoic acid"),
    ("levulinate", "4-oxopentanoate"),
    ("isovalerate", "3-methylbutanoate"),
    ("caproate", "hexanoate"),
    ("isobutyramide", "2-methylpropanamide"),
    ("butyramide", "butanamide"),
    ("propionamide", "propanamide"),
    ("isobutyronitrile", "2-methylpropanenitrile"),
    ("butyronitrile", "butanenitrile"),
    ("propionitrile", "propanenitrile"),
    ("isobutyraldehyde", "2-methylpropanal"),
    ("butyraldehyde", "butanal"),
    ("propionaldehyde", "propanal"),
    ("-keto", "-oxo"),
    ("malonic acid", "propanedioic acid"),
    ("malononitrile", "propanedinitrile"),
    ("isobutyrate", "2-methylpropanoate"),
    ("butyrate", "butanoate"),
    ("propionate", "propanoate"),
    ("propiolate", "prop-2-ynoate"),
    ("pivalate", "2,2-dimethylpropanoate"),
    ("valerate", "pentanoate"),
    ("acetoacetate", "3-oxobutanoate"),
    ("acetoacetic acid", "3-oxobutanoic acid"),
    ("anilino", "(phenylamino)"),
    (" cinnamate", " 3-phenylprop-2-enoate"),
    ("palmitoyl", "hexadecanoyl"),
    ("stearoyl", "octadecanoyl"),
    ("myristoyl", "tetradecanoyl"),
    ("lauroyl", "dodecanoyl"),
    ("isobutyryl", "2-methylpropanoyl"),
    ("butyryl", "butanoyl"),
    ("propionyl", "propanoyl"),
    ("valeryl", "pentanoyl"),
    ("acetamido", "acetylamino"),
];

/// "3-acetoxymethyl-5-nitropyridine", "4-hydroxymethylphenol": a substituted methyl group
/// written without its parentheses, as the older rules allowed. A group with a locant followed
/// at once by "methyl" is one group, "(acetoxymethyl)": two groups would each have a locant.
fn compound_methyl(s: &str) -> String {
    const HEADS: &[&str] = &[
        "acetoxy", "benzyloxy", "phenoxy", "methoxy", "ethoxy", "hydroxy", "mercapto", "sulfanyl", "dimethylamino", "diethylamino", "amino", "chloro", "bromo",
        "fluoro", "iodo", "cyano", "azido", "nitro",
    ];
    let mut out = String::new();
    let mut rest = s;
    'next: while !rest.is_empty() {
        // At the start of a prefix: the name's start or after a hyphen, with a locant.
        let at_start = out.is_empty() || out.ends_with(['-', '(', '[', ' ']);
        let digits = rest.chars().take_while(|c| c.is_ascii_digit()).count();
        if at_start && digits > 0 && rest[digits..].starts_with('-') {
            let body = &rest[digits + 1..];
            for h in HEADS {
                if let Some(after) = body.strip_prefix(h).and_then(|a| a.strip_prefix("methyl")) {
                    // Not "…methylene", "…methylidene", "…methyl)" and the like.
                    if after.starts_with(|c: char| c == '-' || c.is_ascii_alphabetic()) && !after.starts_with("ene") && !after.starts_with("idene") && !after.starts_with("idyne") {
                        out.push_str(&rest[..digits + 1]);
                        out.push('(');
                        out.push_str(h);
                        out.push_str("methyl)");
                        rest = after;
                        continue 'next;
                    }
                }
            }
        }
        let c = rest.chars().next().unwrap();
        out.push(c);
        rest = &rest[c.len_utf8()..];
    }
    out
}

/// "(methylthio)", "4-(phenylthio)": the group "-ylthio" or ")thio" is "-ylsulfanyl".
fn thio_prefixes(s: &str) -> String {
    // "benzylmercapto" is benzylsulfanyl.
    let s = s.replace("ylmercapto", "ylsulfanyl");
    let s = s.as_str();
    let mut out = String::new();
    let mut rest = s;
    while let Some(k) = rest.find("thio") {
        let after = &rest[k + 4..];
        let head = &rest[..k];
        let next = after.chars().next();
        let group_end = next.is_none_or(|c| !c.is_ascii_alphabetic()) || after.starts_with("phenyl") || after.starts_with("methyl");
        if group_end && (head.ends_with("yl") || head.ends_with(')') || head.ends_with(']')) {
            out.push_str(head);
            out.push_str("sulfanyl");
        } else {
            out.push_str(&rest[..k + 4]);
        }
        rest = after;
    }
    out.push_str(rest);
    out
}

/// "tert-butyl-4-(…)piperazine-1-carboxylate", "ethyl4-(…)benzoate": an ester written without
/// the space after its alkyl group.
fn ester_space(s: &str) -> String {
    if s.contains(' ') || !(s.ends_with("oate") || s.ends_with("carboxylate") || s.ends_with("carbamate") || s.ends_with("sulfonate")) {
        return s.to_string();
    }
    for alkyl in ["tert-butyl", "benzyl", "methyl", "ethyl", "propyl", "isopropyl", "butyl", "allyl", "phenyl"] {
        if let Some(rest) = s.strip_prefix(alkyl) {
            let rest_t = rest.strip_prefix('-').unwrap_or(rest);
            // ("benzyl(carboxy)carbamodithioate" is the ion with both groups on nitrogen.)
            let ion = rest.starts_with(['(', '[']) && !crate::smallacids::off() && rest.get(crate::readwords::level_end(rest, 1) + 1..).is_some_and(|w| w.starts_with("carbamo"));
            if !ion && rest_t.starts_with(|c: char| c.is_ascii_digit() || c == '(' || c == '[') {
                return format!("{} {}", alkyl, rest_t);
            }
        }
    }
    // "dibenzyl(hexane-1,6-diyl)dicarbamate", "bis(2-chloroethyl)pentane-1,5-diyldicarbamate".
    if s.ends_with("diyldicarbamate") || s.ends_with("diyl)dicarbamate") {
        for alkyl in ["di-tert-butyl", "dibenzyl", "dimethyl", "diethyl", "dipropyl", "diisopropyl", "dibutyl", "diallyl", "diphenyl"] {
            if let Some(rest) = s.strip_prefix(alkyl).map(|r| r.trim_start_matches('-')).filter(|r| !r.starts_with("ene")) {
                return format!("{alkyl} {rest}");
            }
        }
        if let Some(rest) = s.strip_prefix("bis(") {
            let mut depth = 1;
            let end = rest.char_indices().find(|&(_, c)| {
                depth += match c { '(' | '[' | '{' => 1, ')' | ']' | '}' => -1, _ => 0 };
                depth == 0
            });
            if let Some((k, _)) = end.filter(|&(k, _)| rest[..k].ends_with("yl")) {
                return format!("bis({}) {}", &rest[..k], rest[k + 1..].trim_start_matches('-'));
            }
        }
    }
    s.to_string()
}

/// "allyl" → "(prop-2-en-1-yl)"; "3,3-difluoroallyl" → "(3,3-difluoroprop-2-en-1-yl)".
fn allyl(s: &str) -> String {
    let mut s = s.to_string();
    let mut from = 0;
    while let Some(k) = s[from..].find("allyl").map(|k| k + from) {
        let p = prefix_start(&s, k);
        let ls = s[..p].strip_suffix('-').map(|h| h.char_indices().rfind(|&(_, c)| !(c.is_ascii_digit() || c == ',')).map_or(0, |(i, c)| i + c.len_utf8()));
        // All the groups an enclosed allyl has on its three carbon atoms:
        // "(2-(4-chlorophenyl)-1,1-difluoroallyl)".
        let run = top_start(&s[..k]);
        let ls = ls.map(|ls| {
            let places = split_primed(&s[run..k]).filter(|(a, b)| b.is_empty() && a.len() > 1).map(|(a, _)| a.into_iter().flat_map(|x| x.0).collect::<Vec<usize>>());
            let enclosed = s[..run].ends_with(['(', '[', '{']) && s[k + 5..].starts_with([')', ']', '}']);
            if enclosed && places.is_some_and(|l| l.iter().all(|x| (1..=3).contains(x))) { run } else { ls }
        });
        let (start, inner) = match ls.filter(|&ls| p < k && ls + 1 < p) {
            Some(ls) => (ls, format!("{}prop-2-en-1-yl", &s[ls..k])),
            None if p == k => (k, "prop-2-en-1-yl".to_string()),
            None => {
                from = k + 5;
                continue;
            }
        };
        let new = format!("({inner})");
        s = format!("{}{}{}", &s[..start], new, &s[k + 5..]);
        from = start + new.len();
    }
    s
}

/// "naphthalen-2-ylamino" → "(naphthalen-2-yl)amino", "pyridin-2-ylmethyl" →
/// "(pyridin-2-yl)methyl": a ring group with its locant inside a longer group.
fn enclose_ring_yl(s: &str) -> String {
    let mut s = s.to_string();
    for next in ["amino", "ethynyl", "methyl", "oxy", "sulfanyl", "carbonyl", "carbamoyl", "carbamothioyl", "sulfonyl", "sulfinyl", "ethyl"] {
        let pat = format!("yl{next}");
        let mut from = 0;
        while let Some(k) = s[from..].find(&pat).map(|k| k + from) {
            // Before "yl": "-2-", a ring word before that.
            let head = &s[..k];
            let ok = head.ends_with('-') && head[..head.len() - 1].ends_with(|c: char| c.is_ascii_digit()) && head[..head.len() - 1].trim_end_matches(|c: char| c.is_ascii_digit() || c == ',').ends_with('-');
            let start = top_start(head);
            if !ok || start >= k || s[start..k].starts_with('(') {
                from = k + pat.len();
                continue;
            }
            let new = format!("({}yl){}", &s[start..k], next);
            s = format!("{}{}{}", &s[..start], new, &s[k + pat.len()..]);
            from = start + new.len();
        }
    }
    s
}

/// "propanamido" → "(propanoylamino)", "2-methylpropanamido" likewise.
fn anamido(s: &str) -> String {
    let mut s = s.to_string();
    let mut from = 0;
    while let Some(k) = s[from..].find("anamido").map(|k| k + from) {
        let p = prefix_start(&s, k);
        if p == k {
            from = k + 7;
            continue;
        }
        let new = format!("({}anoylamino)", &s[p..k]);
        s = format!("{}{}{}", &s[..p], new, &s[k + 7..]);
        from = p + new.len();
    }
    s
}

/// ChemDraw's fusion prefixes without their locants: "thiazolo[3,2-a]" → "[1,3]thiazolo[3,2-a]".
fn fusion_locants(s: &str) -> String {
    let mut s = s.to_string();
    for (w, locs) in [("thiazolo[", "[1,3]"), ("oxazolo[", "[1,3]"), ("dioxolo[", "[1,3]"), ("dithiolo[", "[1,3]"), ("oxadiazolo[", "[1,2,4]"), ("triazolo[", "[1,2,4]")] {
        let mut from = 0;
        while let Some(k) = s[from..].find(w).map(|k| k + from) {
            let before = &s[..k];
            if before.ends_with(']') || before.ends_with("iso") || before.ends_with("benzo") {
                from = k + w.len();
                continue;
            }
            // (On its 4,5 side a triazole can only be the 1,2,3 one: "triazolo[4,5-d]…".)
            let locs = if w == "triazolo[" && (s[k + w.len()..].starts_with("4,5-") || s[k + w.len()..].starts_with("5,4-")) { "[1,2,3]" } else { locs };
            s.insert_str(k, locs);
            from = k + locs.len() + w.len();
        }
    }
    s
}

/// "2-methylenehexan-1-ol" → "2-methylidenehexan-1-ol" (=CH₂); not "methylenebis", "methylenedioxy".
fn methylene(s: &str) -> String {
    let mut out = String::new();
    let mut rest = s;
    while let Some(k) = rest.find("methylene") {
        let after = &rest[k + 9..];
        out.push_str(&rest[..k]);
        // (The middle piece between two like parts, whose marks end here: "(phenylmethylene)bis".)
        let joins = |t: &str| t.starts_with("bis") || t.starts_with("di");
        if joins(after) || after.strip_prefix([')', ']', '}']).is_some_and(joins) {
            out.push_str("methylene");
        } else {
            out.push_str("methylidene");
        }
        rest = after;
    }
    out.push_str(rest);
    out
}

/// "(bromoethynyl)" → "(2-bromoethynyl)": a group on an ethynyl without its locant.
fn ethynyl_locant(s: &str) -> String {
    let mut s = s.to_string();
    let mut from = 0;
    while let Some(k) = s[from..].find("ethynyl").map(|k| k + from) {
        let p = prefix_start(&s, k);
        let pre = &s[p..k];
        let located = s[..p].ends_with('-') && s[..p.saturating_sub(1)].ends_with(|c: char| c.is_ascii_digit());
        if p < k && !located && !matches!(pre, "di" | "tri" | "tetra" | "bis" | "tris" | "m" | "-") && !pre.ends_with('-') {
            s.insert_str(p, "2-");
            from = k + 2 + 7;
        } else {
            from = k + 7;
        }
    }
    s
}

/// "(methylsulfonamido)" → "((methylsulfonyl)amino)", "(pyrazine-2-carboxamido)" →
/// "((pyrazine-2-carbonyl)amino)": the amido group of an enclosure.
fn amido_groups(s: &str) -> String {
    let mut s = s.to_string();
    for (word, acyl) in [("sulfonamido", "sulfonyl"), ("carboxamido", "carbonyl")] {
        let mut from = 0;
        while let Some(k) = s[from..].find(word).map(|k| k + from) {
            let end = k + word.len();
            let start = top_start(&s[..k]);
            if start == 0 || start >= k || !s[end..].starts_with([')', ']']) {
                from = end;
                continue;
            }
            let new = format!("({}{})amino", &s[start..k], acyl);
            s = format!("{}{}{}", &s[..start], new, &s[end..]);
            from = start + new.len();
        }
    }
    s
}

/// "1-phenylethan-1-one oxime" → "1-(hydroxyimino)-1-phenylethane".
fn oxime(s: &str) -> String {
    let Some(head) = s.strip_suffix(" oxime") else { return s.to_string() };
    let Some(cut) = head.rfind("-one") else { return s.to_string() };
    let before = &head[..cut];
    let Some(dash) = before.rfind('-') else { return s.to_string() };
    let loc = &before[dash + 1..];
    if loc.is_empty() || !loc.chars().all(|c| c.is_ascii_digit()) || cut + 4 != head.len() {
        return s.to_string();
    }
    format!("{}-(hydroxyimino)-{}e", loc, &before[..dash])
}

/// The text of a prefix that ends at `end` (exclusive) in `s`: letters, or one enclosure.
pub(crate) fn prefix_start(s: &str, end: usize) -> usize {
    let b = s.as_bytes();
    let mut i = end;
    if i > 0 && matches!(b[i - 1], b')' | b']') {
        let mut depth = 0i32;
        while i > 0 {
            i -= 1;
            match b[i] {
                b')' | b']' => depth += 1,
                b'(' | b'[' => {
                    depth -= 1;
                    if depth == 0 {
                        break;
                    }
                }
                _ => {}
            }
        }
        // Letters before it belong to it too ("bis(trifluoromethyl)").
        while i > 0 && b[i - 1].is_ascii_lowercase() {
            i -= 1;
        }
        return i;
    }
    while i > 0 && b[i - 1].is_ascii_lowercase() {
        i -= 1;
    }
    i
}

/// "4-fluorobenzyl" → "(4-fluorophenyl)methyl"; "3,5-bis(trifluoromethyl)benzyl" and
/// "4-bromo-2-fluorobenzyl" likewise; "p-fluorobenzyl" is the 4-fluoro one.
fn substituted_benzyl(s: &str) -> String {
    let mut s = s.to_string();
    let mut from = 0;
    while let Some(k) = s[from..].find("benzyl").map(|k| k + from) {
        let p = prefix_start(&s, k);
        let ls = s[..p].strip_suffix('-').map(|h| h.char_indices().rfind(|&(_, c)| !(c.is_ascii_digit() || c == ',')).map_or(0, |(i, c)| i + c.len_utf8()));
        let multiplier = matches!(&s[p..k], "di" | "tri" | "tetra" | "bis" | "tris");
        let lettered = ["o-", "m-", "p-"].iter().position(|m| s[..p].ends_with(m)).filter(|_| p < k && !multiplier && (p == 2 || !s.as_bytes()[p - 3].is_ascii_alphanumeric()));
        if let Some(at) = lettered {
            let new = format!("({}-{}phenyl)methyl", at + 2, &s[p..k]);
            s = format!("{}{}{}", &s[..p - 2], new, &s[k + "benzyl".len()..]);
            from = p - 2 + new.len();
            continue;
        }
        // All the groups before it, where each has a place on the ring of its own.
        let run = top_start(&s[..k]);
        let ls = ls.map(|ls| {
            let places = split_primed(&s[run..k]).filter(|(a, b)| b.is_empty() && a.len() > 1).map(|(a, _)| a.into_iter().flat_map(|x| x.0).collect::<Vec<usize>>());
            let on_ring = places.is_some_and(|l| l.iter().enumerate().all(|(i, x)| (2..=6).contains(x) && !l[..i].contains(x)));
            if on_ring { run } else { ls }
        });
        if let Some(ls) = ls.filter(|&ls| p < k && ls + 1 < p && !multiplier) {
            let new = format!("({}phenyl)methyl", &s[ls..k]);
            s = format!("{}{}{}", &s[..ls], new, &s[k + "benzyl".len()..]);
            from = ls + new.len();
        } else {
            from = k + "benzyl".len();
        }
    }
    s.replace(")methyloxy", ")methoxy")
}

/// Ring assemblies: "4′-methoxy-[1,1′-biphenyl]-4-yl" → "4-(4-methoxyphenyl)phenyl", and the
/// parent "4-methoxy-1,1′-biphenyl" → "1-methoxy-4-phenylbenzene" style, the primed groups on
/// the second ring.
fn biphenyl(s: &str) -> String {
    let mut s = s.to_string();
    // (In "4′,4″-methylenebis(2-methyl-1,1′-biphenyl)" the units are joined by a number that
    // the second ring would lose.)
    if crate::multiplic::primed_front(&s) {
        return s;
    }
    for word in ["[1,1′-biphenyl]", "1,1′-biphenyl", "biphenyl"] {
        let Some(k) = s.find(word) else { continue };
        // The prefixes written right before it (a run that starts at a word start or an
        // enclosure opening).
        let head = &s[..k];
        let start = top_start(head);
        let prefixes = head[start..].trim_end_matches('-');
        let after = &s[k + word.len()..];
        // "-4-yl", "-4-ol"…: the suffix locant on the first ring.
        let (attach, tail) = match after.strip_prefix('-').and_then(|a| {
            let d: String = a.chars().take_while(|c| c.is_ascii_digit()).collect();
            (!d.is_empty() && a[d.len()..].starts_with('-')).then(|| (d.parse::<usize>().ok(), a[d.len() + 1..].to_string()))
        }) {
            Some((Some(n), t)) if (2..=4).contains(&n) => (Some(n), t),
            _ => (None, after.to_string()),
        };
        let Some((a_list, b_list)) = split_primed(prefixes) else { return s };
        let ring_b = format!("({}phenyl)", join_prefixes(&b_list));
        let new = match attach {
            Some(n) => {
                // Renumber ring A from the attachment: k → (n − k) mod 6 + 1; the other ring at n.
                let map = |l: usize| ((n as i32 - l as i32).rem_euclid(6) + 1) as usize;
                let mut a: Vec<(Vec<usize>, String)> = a_list.iter().map(|(ls, g)| (ls.iter().map(|&l| map(l)).collect(), g.clone())).collect();
                a.push((vec![map(1)], ring_b));
                // "-4-amine" on the first ring: the benzene with that suffix, by the name it has.
                const SUFFIXED: &[(&str, &str)] = &[
                    ("amine", "aniline"),
                    ("ol", "phenol"),
                    ("carboxylic acid", "benzoic acid"),
                    ("carboxylate", "benzoate"),
                    ("carbonitrile", "benzonitrile"),
                    ("carbaldehyde", "benzaldehyde"),
                    ("carboxaldehyde", "benzaldehyde"),
                    ("carboxamide", "benzamide"),
                    ("thiol", "benzenethiol"),
                    ("sulfonic acid", "benzenesulfonic acid"),
                    ("sulfonamide", "benzenesulfonamide"),
                    ("sulfonyl", "benzenesulfonyl"),
                    ("carbonyl", "benzoyl"),
                ];
                let named = SUFFIXED.iter().find_map(|(x, w)| tail.strip_prefix(x).filter(|t| !t.starts_with(|c: char| c.is_ascii_lowercase())).map(|t| format!("{w}{t}")));
                let tail_word = tail.strip_prefix("yl").map(|t| format!("phenyl{}", t)).or(named).unwrap_or_else(|| format!("benzen-1-{}", tail));
                format!("{}{}", join_prefixes(&a), tail_word)
            }
            None if tail.is_empty() || tail.starts_with(' ') || tail.starts_with(')') || tail.starts_with(']') => {
                let mut a = a_list.clone();
                a.push((vec![1], ring_b));
                format!("{}benzene{}", join_prefixes(&a), tail)
            }
            None => return s,
        };
        s = format!("{}{}", &s[..start], new);
        break;
    }
    s
}

/// Where the run of prefixes ending at the end of `head` starts: after the last space or
/// unmatched opening bracket.
pub(crate) fn top_start(head: &str) -> usize {
    let b = head.as_bytes();
    let mut depth = 0i32;
    let mut i = b.len();
    while i > 0 {
        match b[i - 1] {
            b')' | b']' | b'}' => depth += 1,
            b'(' | b'[' | b'{' => {
                if depth == 0 {
                    return i;
                }
                depth -= 1;
            }
            b' ' if depth == 0 => return i,
            _ => {}
        }
        i -= 1;
    }
    0
}

/// "4′-chloro-4-methoxy" → ([(4, methoxy)], [(4, chloro)]); "4,4′-dimethoxy" is split.
#[allow(clippy::type_complexity)]
pub(crate) fn split_primed(p: &str) -> Option<(Vec<(Vec<usize>, String)>, Vec<(Vec<usize>, String)>)> {
    let (mut a, mut b) = (Vec::new(), Vec::new());
    if p.is_empty() {
        return Some((a, b));
    }
    // Top-level parts: "locants-group" pieces joined by "-".
    let mut parts: Vec<String> = Vec::new();
    let mut depth = 0i32;
    let mut cur = String::new();
    for c in p.chars() {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            _ => {}
        }
        if c == '-' && depth == 0 {
            parts.push(std::mem::take(&mut cur));
        } else {
            cur.push(c);
        }
    }
    parts.push(cur);
    let mut i = 0;
    while i < parts.len() {
        let locs = &parts[i];
        if !locs.chars().all(|c| c.is_ascii_digit() || c == ',' || c == '′') || i + 1 >= parts.len() {
            return None;
        }
        let group = &parts[i + 1];
        let ls: Vec<&str> = locs.split(',').collect();
        let mult = ["di", "tri", "tetra", "bis", "tris", "tetrakis"];
        let bare = if ls.len() > 1 {
            let m = mult.iter().find(|m| group.starts_with(**m))?;
            let g = &group[m.len()..];
            g.strip_prefix('(').and_then(|x| x.strip_suffix(')')).filter(|_| m.ends_with('s')).unwrap_or(g).to_string()
        } else {
            group.clone()
        };
        let (mut la, mut lb) = (Vec::new(), Vec::new());
        for l in ls {
            if let Some(x) = l.strip_suffix('′') {
                lb.push(x.parse::<usize>().ok()?);
            } else {
                la.push(l.parse::<usize>().ok()?);
            }
        }
        if !la.is_empty() {
            a.push((la, bare.clone()));
        }
        if !lb.is_empty() {
            b.push((lb, bare));
        }
        i += 2;
    }
    Some((a, b))
}

/// Groups with their locants as prefixes, in the order given: "4-methoxy-3-(4-chlorophenyl)".
pub(crate) fn join_prefixes(list: &[(Vec<usize>, String)]) -> String {
    let mut out = String::new();
    for (ls, g) in list {
        if !out.is_empty() {
            out.push('-');
        }
        let mut ls = ls.clone();
        ls.sort();
        let k = ls.len();
        let complex = g.contains(['(', '-', '[']) || g.contains(|c: char| c.is_ascii_digit());
        let m = match (k, complex) {
            (1, _) => String::new(),
            (n, false) => ["", "", "di", "tri", "tetra", "penta"][n.min(5)].to_string(),
            (n, true) => ["", "", "bis", "tris", "tetrakis", "pentakis"][n.min(5)].to_string(),
        };
        let g = if k > 1 && complex && !g.starts_with('(') { format!("({})", g) } else { g.clone() };
        out.push_str(&format!("{}-{}{}", ls.iter().map(|l| l.to_string()).collect::<Vec<_>>().join(","), m, g));
    }
    if !out.is_empty() && !out.ends_with(')') && !out.ends_with(']') {
        // "4-methoxy" + "phenyl": no hyphen needed.
    }
    out
}

/// ChemDraw numbers urea nitrogens 1 and 3: "1-(4-chlorophenyl)-3-methylurea" →
/// "N-(4-chlorophenyl)-N′-methylurea".
fn urea_locants(s: &str) -> String {
    let Some(head) = s.strip_suffix("urea").or_else(|| s.strip_suffix("thiourea")) else { return s.to_string() };
    let word = &s[head.len()..];
    let start = top_start(head);
    let mut out = String::new();
    let mut depth = 0i32;
    let b: Vec<char> = head[start..].chars().collect();
    let mut i = 0;
    let mut at_part_start = true;
    while i < b.len() {
        let c = b[i];
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            _ => {}
        }
        if depth == 0 && at_part_start && c.is_ascii_digit() {
            // A locant list at the top level: "1", "1,3", "1,1".
            let mut j = i;
            let mut list = String::new();
            while j < b.len() && (b[j].is_ascii_digit() || b[j] == ',') {
                list.push(b[j]);
                j += 1;
            }
            if j < b.len() && b[j] == '-' && list.split(',').all(|l| l == "1" || l == "3") {
                out.push_str(&list.split(',').map(|l| if l == "1" { "N" } else { "N′" }).collect::<Vec<_>>().join(","));
                i = j;
                at_part_start = false;
                continue;
            }
        }
        at_part_start = depth == 0 && c == '-';
        out.push(c);
        i += 1;
    }
    format!("{}{}{}", &head[..start], out, word)
}

#[cfg(test)]
mod t {
    use super::rewrite;
    #[test]
    fn rewrites() {
        assert_eq!(rewrite("1-(4-fluorobenzyl)piperidine").unwrap(), "1-((4-fluorophenyl)methyl)piperidine");
        assert_eq!(rewrite("1-(4-chlorophenyl)-3-methylurea").unwrap(), "N-(4-chlorophenyl)-N′-methylurea");
        assert_eq!(rewrite("2-(methylthio)pyridine").unwrap(), "2-(methylsulfanyl)pyridine");
        assert!(rewrite("2-methylthiophene").is_none());
    }
}
