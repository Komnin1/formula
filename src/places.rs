//! Reading names that leave out the locants because the groups can stand in one way only
//! (P-14.3.4): "pyrazinecarboxylic acid", "oxiranylmethyl", "benzenehexol",
//! "ethenetetracarbonitrile", "oxoethenyl". The locants are put back, and the name is then
//! read as any other.

/// Rings whose hydrogen atoms are all alike, without the final "e", and the locant of the first
/// place (P-14.3.4.3).
const ONE_KIND: [(&str, &str); 8] = [
    ("oxiran", "2"),
    ("thiiran", "2"),
    ("seleniran", "2"),
    ("telluriran", "2"),
    ("oxiren", "2"),
    ("thiiren", "2"),
    ("pyrazin", "2"),
    ("coronen", "1"),
];

/// Parents without locants in their names, and all the places a suffix can take on them
/// (P-14.3.4.5).
const ALL_PLACES: [(&str, &str); 22] = [
    ("benzene", "1,2,3,4,5,6"),
    ("pyridine", "2,3,4,5,6"),
    ("pyrimidine", "2,4,5,6"),
    ("pyridazine", "3,4,5,6"),
    ("pyrazine", "2,3,5,6"),
    ("furan", "2,3,4,5"),
    ("thiophene", "2,3,4,5"),
    ("selenophene", "2,3,4,5"),
    ("tellurophene", "2,3,4,5"),
    ("naphthalene", "1,2,3,4,5,6,7,8"),
    ("ethene", "1,1,2,2"),
    ("ethylene", "1,1,2,2"),
    ("ethane", "1,1,1,2,2,2"),
    ("ethyne", "1,2"),
    ("acetylene", "1,2"),
    ("oxirane", "2,2,3,3"),
    ("thiirane", "2,2,3,3"),
    ("cyclopropane", "1,1,2,2,3,3"),
    ("cyclobutane", "1,1,2,2,3,3,4,4"),
    ("cyclopentane", "1,1,2,2,3,3,4,4,5,5"),
    ("cyclohexane", "1,1,2,2,3,3,4,4,5,5,6,6"),
    ("cyclopropene", "1,2,3,3"),
];

const MULT: [(&str, usize); 12] = [("dodeca", 12), ("undeca", 11), ("deca", 10), ("nona", 9), ("octa", 8), ("hepta", 7), ("hexa", 6), ("penta", 5), ("tetra", 4), ("tri", 3), ("di", 2), ("", 1)];

/// What a suffix or an acyl group on the ring can begin with, after a parent's final "e".
const SUFFIX: [&str; 19] = [
    "carbo", "carba", "sulfon", "sulfin", "sulfeno", "seleni", "seleno", "telluri", "telluro", "thiol", "thioperox", "peroxol", "diazon", "phosphon", "boron", "yl", "thiosulf", "sulfanyl", "dithioperox",
];

/// What it can begin with where the "e" is dropped before it.
const VOWEL_SUFFIX: [&str; 5] = ["amin", "imin", "ol", "one", "yl"];

/// The groups that stand on an ethenyl group by a second double bond.
const DOUBLE: [&str; 5] = ["oxo", "sulfanylidene", "selanylidene", "tellanylidene", "imino"];

/// The multiplier a text starts with, its value and what follows; the final "a" may have gone
/// before a vowel ("tetrol", "hexamine").
fn multiplier(s: &str) -> impl Iterator<Item = (usize, &str, &str)> {
    MULT.iter().flat_map(move |&(m, k)| {
        let short = m.strip_suffix('a').and_then(|w| s.strip_prefix(w).filter(|r| r.starts_with(['a', 'o', 'i'])).map(|r| (k, w, r)));
        s.strip_prefix(m).map(|r| (k, m, r)).into_iter().chain(short)
    })
}

/// Whether a parent after this text has no groups of its own that would need a number: nothing
/// before it, or groups on the nitrogen of its suffix ("N-methylpyrazinecarboxamide").
fn stands_alone(before: &str) -> bool {
    if !before.ends_with(|c: char| c.is_alphabetic()) {
        return true;
    }
    let mut depth = 0i32;
    let start = before.char_indices().rev().find(|&(_, c)| {
        depth += i32::from(")]}".contains(c)) - i32::from("([{".contains(c));
        depth < 0 || depth == 0 && c == ' '
    });
    let head = &before[start.map_or(0, |(k, c)| k + c.len_utf8())..];
    head.strip_prefix('N').is_some_and(|r| r.starts_with(['-', ',', '\'', '′']))
}

fn is_suffix(s: &str) -> bool {
    SUFFIX.iter().any(|w| s.starts_with(w)) && !s.starts_with("yl")
}

thread_local!(static BUSY: std::cell::Cell<bool> = const { std::cell::Cell::new(false) });

/// Whether a name with the locants it had left out is being read.
pub(crate) fn busy() -> bool {
    BUSY.with(|b| b.get())
}

/// Reads the name with the locants it leaves out; none where it leaves none out. (Once for a
/// name: the reader comes here again with the longer name, which has all it needs.)
pub fn read_numbered<T>(name: &str, read: impl FnOnce(&str) -> Option<T>) -> Option<T> {
    struct Done;
    impl Drop for Done {
        fn drop(&mut self) {
            BUSY.with(|b| b.set(false));
        }
    }
    if BUSY.with(|b| b.get()) {
        return None;
    }
    let full = numbered(name)?;
    BUSY.with(|b| b.set(true));
    let _done = Done;
    read(&full)
}

/// The name with the locants it leaves out; none where it leaves none out.
fn numbered(name: &str) -> Option<String> {
    let mut out = name.to_string();
    let mut changed = false;
    // (The words are all in small letters, but a name may start with a capital.)
    let low = |s: &str| s.to_ascii_lowercase();
    // (And the metallocenes: "ferrocenecarboxylic acid".)
    for (stem, at) in ONE_KIND.into_iter().chain(crate::metallocene::ALL.iter().map(|t| (t.name.trim_end_matches('e'), "1"))) {
        let mut from = 0;
        while let Some(i) = low(&out)[from..].find(stem).map(|i| i + from) {
            let end = i + stem.len();
            from = end;
            if !stands_alone(&out[..i]) {
                continue;
            }
            let rest = low(&out[end..]);
            // "2-pyrazinyl" in brackets of its own has its locant in front.
            let own = out[..i].ends_with('-') && (rest.starts_with("yl)") || rest.starts_with("yl]") || rest.starts_with("yl}") || rest == "yl") && out[..i - 1].chars().rev().take_while(|c| c.is_ascii_digit()).count() > 0 && !out[..i - 1].trim_end_matches(|c: char| c.is_ascii_digit()).ends_with(|c: char| c.is_alphanumeric());
            if own {
                continue;
            }
            if let Some(after) = rest.strip_prefix("yl").filter(|r| !r.starts_with("ium") && !r.starts_with("idene")) {
                // (In brackets where more of the group's name follows.)
                let text = format!("{}-{at}-yl", &out[i..end]);
                let text = if after.starts_with(|c: char| c.is_alphabetic()) || out[..i].ends_with('-') && !after.is_empty() { format!("({text})") } else { text };
                out.replace_range(i..end + 2, &text);
                from = i + text.len();
                changed = true;
                continue;
            }
            let (e, word) = match rest.strip_prefix('e') {
                Some(w) => (1, w),
                None => (0, rest.as_str()),
            };
            let fits = if e == 1 { is_suffix(word) } else { VOWEL_SUFFIX.iter().any(|w| word.starts_with(w)) && !word.starts_with("yl") };
            if fits {
                out.insert_str(end + e, &format!("-{at}-"));
                changed = true;
            }
        }
    }
    for (parent, places) in ALL_PLACES {
        let count = places.split(',').count();
        let mut from = 0;
        while let Some(i) = low(&out)[from..].find(parent).map(|i| i + from) {
            let end = i + parent.len();
            from = end;
            if !stands_alone(&out[..i]) {
                continue;
            }
            let rest = low(&out[end..]);
            let hit = multiplier(&rest).any(|(k, m, word)| k == count && k > 1 && (is_suffix(word) || !m.ends_with('a') && VOWEL_SUFFIX.iter().any(|w| word.starts_with(w)) || word.starts_with("yl")));
            if hit {
                out.insert_str(end, &format!("-{places}-"));
                changed = true;
            }
        }
    }
    for place in [on_ethenyl, on_joined_ring, on_diketone] {
        if let Some(n) = place(&out) {
            out = n;
            changed = true;
        }
    }
    changed.then_some(out)
}

/// "oxoethenyl", "chloro(oxo)ethenyl": the group with the double bond is on the second carbon
/// atom, the other one on the first.
fn on_ethenyl(name: &str) -> Option<String> {
    let mut out = name.to_string();
    let mut changed = false;
    let mut from = 0;
    while let Some(i) = out[from..].find("ethenyl").map(|i| i + from) {
        from = i + "ethenyl".len();
        // What stands before it in its own brackets.
        let mut depth = 0i32;
        let mut start = 0;
        for (k, c) in out[..i].char_indices().rev() {
            match c {
                ')' | ']' | '}' => depth += 1,
                '(' | '[' | '{' => {
                    depth -= 1;
                    if depth < 0 {
                        start = k + c.len_utf8();
                        break;
                    }
                }
                '-' | ' ' if depth == 0 => {
                    start = k + 1;
                    break;
                }
                _ => {}
            }
        }
        let head = &out[start..i];
        // (With a number before them the groups have their places: "(2-oxoethenyl)",
        // "[1-chloro-2-(propan-2-ylidene)ethenyl]". Outside brackets the number is the whole
        // group's, "4-oxoethenylphenol".)
        let inside = out[..start].contains(['(', '[', '{']) && out[..start].rfind(['(', '[', '{']) > out[..start].rfind([')', ']', '}']) || out[..start].contains(")-");
        let own = out[..start].strip_suffix('-').is_some_and(|b| b.ends_with(|c: char| c.is_ascii_digit()));
        if head.is_empty() || own && inside {
            continue;
        }
        let Some(text) = placed(head) else { continue };
        let shift = text.len() - head.len();
        out.replace_range(start..i, &text);
        from += shift;
        changed = true;
    }
    changed.then_some(out)
}

/// The groups before "ethenyl" with their places: one with a double bond on the second carbon
/// atom, another on the first ("oxo(phenyl)", "cyclohexylidene", "chloro(propan-2-ylidene)").
fn placed(head: &str) -> Option<String> {
    let double = |g: &str| {
        let g = g.trim_matches(|c| "()[]{}".contains(c));
        DOUBLE.contains(&g) || g.ends_with("ylidene")
    };
    let groups = groups(head)?;
    match groups[..] {
        [g] if double(g) => Some(format!("2-{g}")),
        [x, y] if double(y) && !double(x) => Some(format!("1-{x}-2-{}", bare(y))),
        [x, y] if double(x) && !double(y) => Some(format!("2-{x}-1-{y}")),
        _ => None,
    }
}

/// "(oxo)" without its brackets, a compound group with them.
fn bare(g: &str) -> &str {
    g.strip_prefix('(').and_then(|x| x.strip_suffix(')')).filter(|x| x.chars().all(|c| c.is_ascii_lowercase())).unwrap_or(g)
}

/// The groups of a text without locants between them, "chloro(oxo)": words in small letters and
/// bracketed groups by turns.
fn groups(text: &str) -> Option<Vec<&str>> {
    let mut out = Vec::new();
    let (mut depth, mut from) = (0i32, 0);
    for (k, c) in text.char_indices() {
        match c {
            '(' | '[' | '{' => {
                if depth == 0 && k > from {
                    out.push(&text[from..k]);
                    from = k;
                }
                depth += 1;
            }
            ')' | ']' | '}' => {
                depth -= 1;
                if depth == 0 {
                    out.push(&text[from..=k]);
                    from = k + 1;
                }
            }
            _ if depth == 0 && !c.is_ascii_lowercase() => return None,
            _ => {}
        }
        if depth < 0 {
            return None;
        }
    }
    if from < text.len() {
        out.push(&text[from..]);
    }
    (depth == 0).then_some(out)
}

/// "(diphenylcycloprop-2-en-1-ylidene)", "(hexafluorocyclobutylidene)": a ring joined by a
/// double bond, with the same group on every other place.
fn on_joined_ring(name: &str) -> Option<String> {
    const STEMS: [(&str, usize); 6] = [("prop", 3), ("but", 4), ("pent", 5), ("hex", 6), ("hept", 7), ("oct", 8)];
    let mut out = name.to_string();
    let mut changed = false;
    let mut from = 0;
    while let Some(i) = out[from..].find("cyclo").map(|i| i + from) {
        from = i + "cyclo".len();
        let rest = &out[from..];
        let Some((stem, size)) = STEMS.iter().find(|s| rest.starts_with(s.0)) else { continue };
        let tail = &rest[stem.len()..];
        let doubles: Vec<usize> = match tail.strip_prefix('-').and_then(|t| t.split_once("-1-ylidene")) {
            Some((t, _)) => match t.rsplit_once('-') {
                Some((locs, "en" | "dien" | "trien")) => match locs.split(',').map(|l| l.parse().ok()).collect() {
                    Some(v) => v,
                    None => continue,
                },
                _ => continue,
            },
            None if tail.starts_with("ylidene") => Vec::new(),
            None => continue,
        };
        let places: Vec<String> = (2..=*size)
            .flat_map(|a| {
                let double = doubles.iter().any(|&d| d == a || d + 1 == a);
                vec![a.to_string(); if double { 1 } else { 2 }]
            })
            .collect();
        // One group with its multiplier, and nothing else, from the bracket on.
        let start = out[..i].rfind(['(', '[', '{', '-', ' ']).map_or(0, |k| k + 1);
        let start = if out[..i].ends_with([')', ']', '}']) { opening(&out[..i]) } else { start };
        let head = &out[start..i];
        let before = out[..start].chars().last();
        if head.is_empty() || !before.is_none_or(|c| "([{ ".contains(c)) {
            continue;
        }
        let numeral = MULT.iter().find(|m| m.1 == places.len()).map(|m| m.0).unwrap_or("?");
        let group = ["bis", "tris"].get(places.len().wrapping_sub(2)).and_then(|w| head.strip_prefix(w)).or_else(|| head.strip_prefix(&format!("{numeral}kis"))).filter(|g| g.starts_with(['(', '['])).or_else(|| head.strip_prefix(numeral));
        if group.is_none_or(|g| groups(g).is_none_or(|g| g.len() != 1)) {
            continue;
        }
        let text = format!("{}-", places.join(","));
        out.insert_str(start, &text);
        from += text.len();
        changed = true;
    }
    changed.then_some(out)
}

/// "diphenylethanedione", "(4-chlorophenyl)(phenyl)ethanedione": one group on each of the two
/// carbon atoms.
fn on_diketone(name: &str) -> Option<String> {
    let (head, end) = ["one", "thione", "selone", "tellone"].iter().find_map(|w| name.strip_suffix(&format!("ethanedi{w}")).map(|h| (h, *w)))?;
    if head.is_empty() || head.contains(' ') {
        return None;
    }
    // The groups: bracketed ones, and words of small letters with "tert-" or "sec-" before them.
    let (mut parts, mut depth, mut from) = (Vec::new(), 0i32, 0);
    for (k, c) in head.char_indices() {
        match c {
            '(' | '[' | '{' => {
                if depth == 0 && k > from {
                    parts.push(&head[from..k]);
                    from = k;
                }
                depth += 1;
            }
            ')' | ']' | '}' => {
                depth -= 1;
                if depth == 0 {
                    parts.push(&head[from..=k]);
                    from = k + 1;
                }
            }
            '-' if depth == 0 && matches!(&head[from..k], "tert" | "sec" | "ditert" | "disec") => {}
            _ if depth == 0 && !c.is_ascii_lowercase() => return None,
            _ => {}
        }
        if depth < 0 {
            return None;
        }
    }
    if from < head.len() {
        parts.push(&head[from..]);
    }
    match parts[..] {
        [g] if g.starts_with("di") => Some(format!("1,2-{g}ethane-1,2-di{end}")),
        ["di" | "bis", g] => Some(format!("1,2-{}{g}ethane-1,2-di{end}", if g.contains(|c: char| c.is_ascii_digit()) { "bis" } else { "di" })),
        [x, y] => Some(format!("1-{}-2-{}ethane-1,2-di{end}", bare(x), bare(y))),
        _ => None,
    }
}

/// Where the group begins whose bracket closes this text, its multiplier included.
fn opening(text: &str) -> usize {
    let mut depth = 0i32;
    for (k, c) in text.char_indices().rev() {
        depth += i32::from(")]}".contains(c)) - i32::from("([{".contains(c));
        if depth == 0 {
            return text[..k].trim_end_matches(|c: char| c.is_ascii_lowercase()).len();
        }
    }
    0
}

#[cfg(test)]
mod tests {
    #[test]
    fn numbers_are_put_back() {
        for (name, want) in [
            ("pyrazinecarboxylic acid", "pyrazine-2-carboxylic acid"),
            ("Pyrazinecarboxamide", "Pyrazine-2-carboxamide"),
            ("N-ethylpyrazinecarboxamide", "N-ethylpyrazine-2-carboxamide"),
            ("pyrazinamine", "pyrazin-2-amine"),
            ("4-pyrazinylphenol", "4-(pyrazin-2-yl)phenol"),
            ("(oxiranylmethoxy)benzene", "((oxiran-2-yl)methoxy)benzene"),
            ("2-(oxiranyl)phenol", "2-(oxiran-2-yl)phenol"),
            ("pyrazinetetracarbonitrile", "pyrazine-2,3,5,6-tetracarbonitrile"),
            ("benzenehexol", "benzene-1,2,3,4,5,6-hexol"),
            ("benzenehexathiol", "benzene-1,2,3,4,5,6-hexathiol"),
            ("ethenetetramine", "ethene-1,1,2,2-tetramine"),
            ("4-(oxoethenyl)phenol", "4-(2-oxoethenyl)phenol"),
            ("4-[oxo(phenyl)ethenyl]phenol", "4-[2-oxo-1-(phenyl)ethenyl]phenol"),
            ("4-[chloro(oxo)ethenyl]phenol", "4-[1-chloro-2-oxoethenyl]phenol"),
            ("4-(cyclopentylideneethenyl)phenol", "4-(2-cyclopentylideneethenyl)phenol"),
            ("4-[bromo(propan-2-ylidene)ethenyl]phenol", "4-[1-bromo-2-(propan-2-ylidene)ethenyl]phenol"),
            ("(dibutylcycloprop-2-en-1-ylidene)acetic acid", "(2,3-dibutylcycloprop-2-en-1-ylidene)acetic acid"),
            ("[bis(4-bromophenyl)cycloprop-2-en-1-ylidene]acetic acid", "[2,3-bis(4-bromophenyl)cycloprop-2-en-1-ylidene]acetic acid"),
            ("(hexafluorocyclobutylidene)acetic acid", "(2,2,3,3,4,4-hexafluorocyclobutylidene)acetic acid"),
            ("dicyclohexylethanedione", "1,2-dicyclohexylethane-1,2-dione"),
            ("bis(4-fluorophenyl)ethanedione", "1,2-bis(4-fluorophenyl)ethane-1,2-dione"),
            ("(4-fluorophenyl)(phenyl)ethanedione", "1-(4-fluorophenyl)-2-phenylethane-1,2-dione"),
            ("tert-butyl(furan-2-yl)ethanedithione", "1-tert-butyl-2-(furan-2-yl)ethane-1,2-dithione"),
        ] {
            assert_eq!(super::numbered(name).as_deref(), Some(want), "{name}");
        }
        // Names that say too little, or have their numbers.
        for name in ["4-[1-bromo-2-(propan-2-ylidene)ethenyl]phenol", "[2-(diphenylmethylidene)ethenyl]benzene", "pyrazinedicarboxylic acid", "chlorooxirane", "chlorooxiranyl", "benzenediol", "4-(2-oxoethenyl)phenol", "4-(2-pyrazinyl)phenol", "pyrazinamide", "phenyloxirane", "(methylcycloprop-2-en-1-ylidene)acetic acid", "(2,3-dibutylcycloprop-2-en-1-ylidene)acetic acid", "phenylethanedione", "ethanedione", "1,2-diphenylethanedione"] {
            assert_eq!(super::numbered(name), None, "{name}");
        }
    }
}
