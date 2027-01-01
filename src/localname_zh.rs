//! Compound names in Simplified Chinese: "3-甲基丁酸乙酯", "丁-2-醇", "五水合硫酸铜(II)".
//!
//! The parts of the English name are translated one by one (localname_zh.txt). Their form can
//! depend on what stands beside them ("丁烷", "丁-2-醇", "丁氧基"; "噻唑", "硫杂环戊烷"), so the table
//! marks them with signs, and `resolve` turns the signs of a whole name into words. Prefixes
//! keep the English order, as the Chinese rules of 2017 have it.

use super::Lexicon;
use std::collections::HashMap;
use std::sync::OnceLock;

type Rows = Vec<(&'static str, &'static str)>;

/// The table, by section.
fn table() -> &'static HashMap<&'static str, Rows> {
    static T: OnceLock<HashMap<&'static str, Rows>> = OnceLock::new();
    T.get_or_init(|| {
        let mut out: HashMap<&'static str, Rows> = HashMap::new();
        let mut section = "";
        for line in include_str!("localname_zh.txt").lines().map(str::trim).filter(|l| !l.is_empty() && !l.starts_with('#')) {
            match line.strip_prefix('[').and_then(|l| l.strip_suffix(']')) {
                Some(s) => section = s,
                None => {
                    let (en, zh) = line.split_once('|').unwrap_or_else(|| panic!("localname_zh.txt: {line}"));
                    out.entry(section).or_default().push((en.trim(), zh.trim()));
                }
            }
        }
        out
    })
}

fn find(section: &str, w: &str) -> Option<&'static str> {
    table()[section].iter().find(|x| x.0 == w).map(|x| x.1)
}

const NUMBERS: &str = "一二三四五六七八九十";
/// Chains of one to ten atoms.
const CHAINS: &str = "甲乙丙丁戊己庚辛壬癸";

fn nth(s: &str, n: usize) -> Option<char> {
    s.chars().nth(n.checked_sub(1)?)
}

fn index(s: &str, c: char) -> Option<usize> {
    s.chars().position(|x| x == c).map(|k| k + 1)
}

/// "二", "三"; nothing for one.
fn times(n: usize) -> String {
    if n > 1 { nth(NUMBERS, n).map(String::from).unwrap_or_default() } else { String::new() }
}

// ---------------------------------------------------------------------------
// Rings with other atoms than carbon

/// The name of such a ring. `atoms` are its other atoms with their numbers, in the order of the
/// name, `size` the atoms of the ring, `kind` s, i or u as in the table. `locants` are the places
/// of the atoms, if the name gives them.
fn ring(atoms: &[(usize, char)], size: usize, kind: char, locants: &[usize]) -> Option<String> {
    let chalcogen = |c: char| "氧硫硒碲".contains(c);
    let of = |c: char| match c {
        '氧' => '噁',
        '硫' => '噻',
        c => c,
    };
    let total: usize = atoms.iter().map(|a| a.0).sum();
    let replaced: String = atoms.iter().map(|(n, c)| format!("{}{c}杂", times(*n))).collect();
    // "噁二唑", "噻唑烷", "噻嗪", "二噁英".
    if let [others @ .., (n, '氮')] = atoms {
        if others.iter().all(|a| chalcogen(a.1)) && total > 1 {
            let start: String = others.iter().map(|(n, c)| format!("{}{}", times(*n), of(*c))).collect();
            match (size, kind) {
                (5, 'u') => return Some(format!("{start}{}唑", times(*n))),
                (5, 'i') => return Some(format!("{start}{}唑烷", times(*n))),
                (6, 'u') => return Some(format!("{start}{}嗪", times(*n))),
                _ => {}
            }
        }
    }
    if size == 6 && kind == 'u' && total > 1 && atoms.iter().all(|a| chalcogen(a.1)) {
        return Some(atoms.iter().map(|(n, c)| format!("{}{}", times(*n), of(*c))).collect::<String>() + "英");
    }
    if size == 7 && kind == 'u' {
        return Some(format!("{replaced}䓬"));
    }
    let chain = nth(CHAINS, size)?;
    if kind != 'u' {
        return Some(format!("{replaced}环{chain}烷"));
    }
    // As many double bonds as the ring can have: oxygen and its like take no part in them.
    let divided = atoms.iter().any(|a| chalcogen(a.1));
    let double = if !divided {
        size / 2
    } else if total == 1 {
        (size - 1) / 2
    } else if locants.len() == total && locants.iter().all(|l| (1..=size).contains(l)) {
        let kinds = atoms.iter().flat_map(|(n, c)| std::iter::repeat_n(*c, *n));
        let mut free = vec![true; size];
        for (l, c) in locants.iter().zip(kinds) {
            free[l - 1] &= !chalcogen(c);
        }
        // Round the ring from one of those atoms.
        let first = free.iter().position(|f| !f)?;
        free.rotate_left(first);
        free.split(|f| !f).map(|run| run.len() / 2).sum()
    } else if size == 5 && total == 2 && atoms.iter().all(|a| chalcogen(a.1)) {
        1
    } else {
        return None;
    };
    Some(format!("{replaced}环{chain}{}", if double > 0 { format!("{}烯", times(double)) } else { "烷".into() }))
}

/// The numbers just before a ring's name: "1,4-", "[1,4]".
fn locants_before(done: &[char]) -> Vec<usize> {
    let Some(('-' | ']', rest)) = done.split_last().map(|(l, r)| (*l, r)) else { return Vec::new() };
    let from = rest.iter().rposition(|c| !c.is_ascii_digit() && *c != ',').map_or(0, |k| k + 1);
    rest[from..].iter().collect::<String>().split(',').filter_map(|l| l.parse().ok()).collect()
}

/// Ring names and "氧杂", "硅烷" out of the atoms marked with "*".
fn rings(s: &[char]) -> Option<Vec<char>> {
    let mut out: Vec<char> = Vec::new();
    let mut i = 0;
    while i < s.len() {
        let mut atoms = Vec::new();
        let mut k = i;
        loop {
            if s.get(k + 1) == Some(&'*') {
                atoms.push((1, s[k]));
                k += 2;
            } else if let (Some(n), Some('*')) = (s.get(k).and_then(|c| index(NUMBERS, *c)), s.get(k + 2)) {
                atoms.push((n, s[k + 1]));
                k += 3;
            } else {
                break;
            }
        }
        let rest: String = s[k..].iter().take(4).collect();
        // "1,3-dithiol-2-one" is named after dithiole: an ending would be the last part.
        if rest.starts_with("+硫醇-") {
            atoms.push((1, '硫'));
            k += 3;
        } else if atoms.is_empty() && s[i..].iter().take(5).collect::<String>() == "二+硫醇-" {
            atoms.push((2, '硫'));
            k += 4;
        } else if atoms.is_empty() {
            out.push(s[i]);
            i += 1;
            continue;
        }
        let name = |size, kind| ring(&atoms, size, kind, &locants_before(&out));
        let last = atoms.last()?.1;
        let text = match rest.chars().next() {
            Some('@') => {
                let size = s.get(k + 1)?.to_digit(10)? as usize;
                let kind = *s.get(k + 2)?;
                k += 3;
                name(if size == 0 { 10 } else { size }, kind)?
            }
            Some('+') if rest.starts_with("+硫醇-") || s[k - 1] == '醇' => name(5, 'u')?,
            Some('+') if rest.starts_with("+醇") => {
                k += 2;
                name(5, 'u')?
            }
            _ if s[k - 1] == '醇' => name(5, 'u')?,
            Some('~') => {
                k += 1;
                match atoms[..] {
                    // Chains of other atoms: "硅烷", "乙硅烷", "二硅氧烷".
                    [(n, m)] if !"氧硫硒碲氮".contains(m) => format!("{}{m}烷", if n > 1 { nth(CHAINS, n)?.to_string() } else { String::new() }),
                    [(n, m), (1, o)] if "硅锗锡铅".contains(m) => format!("{}{m}{o}烷", times(n)),
                    _ if "氧硫硒碲".contains(last) => name(6, 's')?,
                    _ => return None,
                }
            }
            // "硅基".
            Some('+') if rest.starts_with("+基") => atoms.iter().map(|(n, c)| format!("{}{c}", times(*n))).collect(),
            _ => atoms.iter().map(|(n, c)| format!("{}{c}杂", times(*n))).collect(),
        };
        out.extend(text.chars());
        i = k;
    }
    Some(out)
}

// ---------------------------------------------------------------------------
// Chains, endings, groups

/// Whether an ending follows a chain, at once or after its locants: "+醇", "-2-+醇", "-1,2-二+醇".
fn ending_follows(s: &[char]) -> bool {
    let mut k = 0;
    if s.first() == Some(&'-') {
        let Some(end) = s[1..].iter().position(|c| *c == '-') else { return false };
        if end == 0 || !s[1..=end].iter().all(|c| c.is_ascii_digit() || ",′″‴()Habc".contains(*c)) {
            return false;
        }
        k = end + 2;
    }
    while s.get(k).is_some_and(|c| NUMBERS.contains(*c)) {
        k += 1;
    }
    s.get(k) == Some(&'+')
}

/// The signs of localname_zh.txt in a whole name turned into words.
fn resolve(marked: &str) -> Option<String> {
    let s = rings(&marked.chars().collect::<Vec<_>>())?;
    let mut out: Vec<char> = Vec::new();
    // A chain counted in numbers after a number: "二(十二烷基)".
    let mut open = false;
    for (i, &c) in s.iter().enumerate() {
        let next = s.get(i + 1).copied();
        match c {
            '#' => {
                if out.last().is_some_and(|l| NUMBERS.contains(*l)) {
                    out.push('(');
                    open = true;
                }
            }
            '&' => match next {
                Some('~') => out.push('烷'),
                Some('+' | '%') => out.push('烷'),
                Some('-' | '!') => out.push('碳'),
                Some('^') if s.get(i + 2) == Some(&'-') => out.push('碳'),
                _ => {}
            },
            '~' => {
                if i > 0 && s[i - 1] != '&' && !ending_follows(&s[i + 1..]) {
                    out.push('烷');
                }
            }
            '^' => {
                let locant = matches!(next, Some('-' | '[')) && s.get(i + 2).is_some_and(|c| c.is_ascii_digit() || c.is_ascii_lowercase());
                // "环戊二烯基".
                let double = next.is_some_and(|c| NUMBERS.contains(c)) && s.get(i + 2) == Some(&'!');
                if locant || double {
                    if let Some(chain) = out.last().and_then(|l| index(NUMBERS, *l)).and_then(|n| nth(CHAINS, n)).filter(|_| s[i - 1] != '&') {
                        out.pop();
                        out.push(chain);
                    }
                    if next == Some('[') {
                        out.push('并');
                    }
                }
            }
            '%' => {
                // "甲氧基", "甲硫基", and "巯基" where nothing stands before it.
                let alone = out.last().is_none_or(|l| "-([{".contains(*l));
                if out.last() == Some(&'基') {
                    out.pop();
                }
                if alone && next != Some('氧') {
                    out.extend(match next {
                        Some('硫') => "巯".chars(),
                        _ => "氢".chars(),
                    });
                }
            }
            '硫' if i > 0 && s[i - 1] == '%' && out.last() == Some(&'巯') => {}
            '+' | '!' => {}
            _ => {
                out.push(c);
                if open && c == '基' && next != Some('%') {
                    out.push(')');
                    open = false;
                }
            }
        }
    }
    if open {
        return None;
    }
    let mut t: String = out.into_iter().collect();
    for (from, to) in [("叔-", "叔"), ("仲-", "仲"), ("胺鎓", "铵")] {
        t = t.replace(from, to);
    }
    Some(phenols(&hydroxymethyl(&t)))
}

/// "羟甲基", "氨甲基"; "二羟基甲基" stays, as "二羟甲基" would be two groups.
fn hydroxymethyl(s: &str) -> String {
    let mut out = String::new();
    let mut rest = s;
    while let Some(k) = ["羟基甲基", "氨基甲基"].iter().filter_map(|g| rest.find(g)).min() {
        let (head, tail) = rest.split_at(k);
        out += head;
        let one = out.chars().last().is_none_or(|c| "-([{".contains(c));
        let len = "羟基甲基".len();
        out += &if one { tail[..len].replacen('基', "", 1) } else { tail[..len].to_string() };
        rest = &tail[len..];
    }
    out + rest
}

/// An OH on a benzene ring makes a phenol: "苯-1,4-二酚", "萘-1-酚", "苯硫酚".
fn phenols(s: &str) -> String {
    let Some(head) = s.strip_suffix('醇').filter(|_| !s.contains('氢')) else { return s.to_string() };
    let bare = head.trim_end_matches(['硫', '硒', '碲']).trim_end_matches(|c| NUMBERS.contains(c));
    let parent = match bare.strip_suffix('-') {
        Some(b) => b.trim_end_matches(|c: char| c.is_ascii_digit() || c == ',').strip_suffix('-').unwrap_or(""),
        None => bare,
    };
    if parent.ends_with(['苯', '萘', '蒽', '菲']) { format!("{head}酚") } else { s.to_string() }
}

// ---------------------------------------------------------------------------
// Names

fn lexicon() -> &'static Lexicon {
    static L: OnceLock<Lexicon> = OnceLock::new();
    L.get_or_init(|| Lexicon::new(table()["parts"].iter().copied(), str::to_string, |out, part| out.push_str(part)))
}

pub fn piece(s: &str) -> Option<String> {
    resolve(&lexicon().piece(s)?)
}

/// The acid, alcohol or phenol an English "…ate" comes from: "3-甲基丁酸", "乙醇".
fn acid(ate: &str) -> Option<String> {
    let stem = ate.strip_suffix("ate")?;
    if stem.ends_with("ol") { piece(stem) } else { piece(&format!("{stem}ic")) }
}

/// "iron(III)" → "铁(III)".
fn cation(w: &str) -> Option<String> {
    let (name, state) = w.find('(').map_or((w, ""), |k| w.split_at(k));
    let bare = if state.chars().all(|c| "()0IVX".contains(c)) { find("elements", name).map(|e| format!("{e}{state}")) } else { None };
    // (A complex too: "四氨合铜(II)".)
    bare.or_else(|| complex(w).filter(|_| w.ends_with(')') && !w[..w.rfind('(').unwrap_or(0)].ends_with("ate")))
}

/// The negative part of a salt, which comes first: "硫酸", "碳酸氢", "3-甲基丁酸".
fn anion(words: &[&str]) -> Option<String> {
    let (hydrogen, word) = match words {
        [w] => ("", *w),
        ["hydrogen", w] => ("氢", *w),
        ["dihydrogen", w] => ("二氢", *w),
        _ => return None,
    };
    if let Some(a) = find("anions", word) {
        return Some(format!("{a}{hydrogen}"));
    }
    if !hydrogen.is_empty() || !word.trim_end_matches(|c: char| "()0IV".contains(c)).ends_with("ate") {
        return None;
    }
    complex(word).or_else(|| acid(word))
}

const MULTIPLIERS: &[(&str, &str)] = &[
    ("mono", "一"), ("mon", "一"), ("di", "二"), ("tri", "三"), ("tetra", "四"), ("penta", "五"), ("hexa", "六"), ("hepta", "七"), ("octa", "八"), ("nona", "九"), ("deca", "十"),
    ("undeca", "十一"), ("dodeca", "十二"),
];

/// Salts, oxides and other compounds named by two classes: "氯化铁(III)", "五水合硫酸铜(II)",
/// "五氧化二氮".
fn salt(words: &[&str]) -> Option<String> {
    if let [rest @ .., last] = words {
        if let (Some(n), true) = (last.strip_suffix("hydrate"), rest.len() > 1) {
            let n = if n.is_empty() { "" } else { MULTIPLIERS.iter().find(|m| m.0 == n)?.1 };
            return Some(format!("{n}水合{}", salt(rest)?));
        }
    }
    // An organic cation, one word ending in "-ium": "四氟硼酸1-甲基吡啶-1-鎓".
    if let [c, rest @ ..] = words {
        if c.ends_with("ium") && !rest.is_empty() && cation(c).is_none() {
            let cat = piece(c)?;
            let a = anion(rest)?;
            return Some(format!("{a}{cat}"));
        }
    }
    let k = words.iter().take_while(|w| cation(w).is_some()).count();
    // "hydrogen" is an element, and also part of "hydrogen carbonate".
    let k = if k > 1 && words[k - 1] == "hydrogen" { k - 1 } else { k };
    if k > 0 && k < words.len() {
        let cations = words[..k].iter().map(|w| cation(w)).collect::<Option<String>>()?;
        if let Some(a) = anion(&words[k..]) {
            return Some(format!("{a}{cations}"));
        }
    }
    // "dinitrogen pentaoxide", "carbon disulfide".
    let [a, b] = words else { return None };
    let split = |w: &str, ok: &dyn Fn(&str) -> Option<String>| -> Option<String> {
        if let Some(x) = ok(w) {
            return Some(x);
        }
        MULTIPLIERS.iter().find_map(|(en, n)| Some(format!("{n}{}", ok(w.strip_prefix(en)?)?)))
    };
    let positive = split(a, &|w| cation(w))?;
    let negative = split(b, &|w| if w.ends_with("ide") { find("anions", w).map(str::to_string) } else { None })?;
    Some(format!("{negative}{positive}"))
}

/// Complexes: "四氨合铜(II)", "二氯·双(三苯基膦)合钯(II)". A negative one is named as an acid:
/// "六氰合铁(II)酸".
fn complex(name: &str) -> Option<String> {
    // The oxidation or charge number at the end, if there is one.
    let (body, number) = match name.strip_suffix(')').and_then(|n| n.rfind('(')) {
        Some(k) if name[k + 1..name.len() - 1].chars().all(|c| "0IV−+123456789".contains(c)) => name.split_at(k),
        _ => (name, ""),
    };
    for z in (1..crate::elements::ELEMENTS.len()).filter(|z| crate::complex::is_metal(*z as u8)) {
        for anionic in [false, true] {
            let Some(ligands) = body.strip_suffix(crate::complex::metal_word(z as u8, anionic).as_str()).filter(|l| !l.is_empty()) else { continue };
            let Some(metal) = find("elements", &crate::complex::metal_word(z as u8, false)) else { continue };
            if let Some(l) = piece(ligands) {
                return Some(format!("{}合{metal}{number}{}", separated(&l), if anionic { "酸" } else { "" }));
            }
        }
    }
    None
}

/// The ligands of a complex with "·" between them.
fn separated(s: &str) -> String {
    let mut out = String::new();
    let mut level = 0;
    for c in s.chars() {
        match c {
            '(' | '[' | '{' => level += 1,
            ')' | ']' | '}' => level -= 1,
            _ => {}
        }
        // Inside brackets there is one ligand.
        if c != '·' || level == 0 && !out.ends_with('·') {
            out.push(c);
        }
        if level == 0 && (")]}".contains(c) || out.ends_with("羰基")) {
            out.push('·');
        }
    }
    out.trim_end_matches('·').to_string()
}

pub fn whole(name: &str) -> Option<String> {
    if let Some(n) = find("common", name) {
        return Some(n.to_string());
    }
    // A formula that several compounds share: "butane or 2-methylpropane".
    if let Some((a, b)) = name.split_once(" or ") {
        let a = whole(a)?;
        let Some(rest) = b.strip_prefix("one of its isomers") else { return Some(format!("{a}或{}", whole(b)?)) };
        if rest.is_empty() {
            return Some(format!("{a}或其异构体之一"));
        }
        let (count, formula) = rest.strip_prefix(" (")?.strip_suffix(')')?.split_once(" alkanes are ")?;
        return Some(format!("{a}或其异构体之一(分子式为{formula}的烷烃有{count}种)"));
    }
    let words: Vec<&str> = name.split(' ').collect();
    // Sulfonic anhydrides and diacyl peroxides: "三氟甲磺酸酐", "过氧化二苯甲酰".
    if let Some(acid) = name.strip_suffix(" anhydride") {
        // A mixed anhydride is named in English alone for now ("acetic benzoic anhydride").
        if acid.contains(' ') {
            return None;
        }
        return Some(format!("{}酐", whole(&format!("{acid} acid"))?));
    }
    if let Some(head) = name.strip_suffix(" peroxide").filter(|h| !h.contains(' ')) {
        let g = piece(head)?;
        return Some(format!("过氧化{}", g.strip_suffix('基').unwrap_or(&g)));
    }
    // An anion of the table on its own: "六氟磷酸根".
    if let Some(a) = find("anions", name) {
        // (A one-atom anion's salt word "溴化" stands alone as "溴离子".)
        return Some(if a.ends_with(['酸', '醇', '酚']) { format!("{a}根") } else if let Some(h) = a.strip_suffix('化') { format!("{h}离子") } else { a.to_string() });
    }
    match words[..] {
        // An ending that belongs before "acid" doesn't stand alone.
        [w] if w.ends_with("ic") => None,
        // An acid's ion on its own: "丁酸根".
        [w] if w.ends_with("ate") && acid(w).is_some() => acid(w).map(|a| format!("{a}根")),
        [w] => complex(w).map(|c| if c.ends_with('酸') { c + "根" } else { c }).or_else(|| piece(w)),
        [w, "acid"] if w.ends_with("ic") => piece(w),
        [_, "acid"] => None,
        _ => salt(&words).or_else(|| class(&words)),
    }
}

/// Esters and other names of two organic parts: "3-甲基丁酸乙酯", "乙酸丙-2-基酯", "乙酰氯",
/// "三苯基氧化膦".
fn class(words: &[&str]) -> Option<String> {
    let [a, b] = *words else { return None };
    let first = piece(a)?;
    if b == "oxide" {
        return Some(first.strip_suffix('膦').map(|r| format!("{r}氧化膦")).unwrap_or_else(|| format!("{first}氧化物")));
    }
    if b == "sulfide" || b == "selenide" {
        let w = if b == "sulfide" { "硫化" } else { "硒化" };
        return first.strip_suffix('膦').map(|r| format!("{r}{w}膦"));
    }
    // (One group for two acids: "二乙酸亚甲基酯", "二乙酸1,4-亚苯基酯".)
    let two_acids = a.ends_with("ylene") && b.ends_with("ate") && ["di", "bis("].iter().any(|m| b.starts_with(m));
    if two_acids {
        return Some(format!("{}{first}酯", acid(b)?));
    }
    if !a.ends_with("yl") {
        return None;
    }
    // "二(十二烷基)" keeps its bracket.
    let group = first.strip_suffix('基').unwrap_or(&first);
    if b.ends_with("ate") || b == "nitrite" {
        // "乙酯", but "丙-2-基酯" and "乙-1,2-二基酯".
        let whole_group = group.ends_with(|c: char| c == '-' || c == '酰' || NUMBERS.contains(c));
        // ("硝酸乙酯", "亚硝酸乙酯": the acid's word is an anion of the table.)
        let of = if matches!(b, "nitrate" | "nitrite") { find("anions", b)?.to_string() } else { acid(b)? };
        return Some(format!("{of}{}酯", if whole_group { first.as_str() } else { group }));
    }
    // Acid halides: "丁二酰氯", "吡啶-2-甲酰氯", "苯-1,4-二甲酰氯" (one halogen word, whatever the
    // number of groups; "-carbonyl" of an acid halide is 甲酰).
    let acyl = ["oyl", "carbonyl", "sulfonyl"].iter().any(|e| a.ends_with(e));
    let b = match ["di", "tri", "tetra"].iter().find_map(|m| b.strip_prefix(m)) {
        Some(x) if acyl && matches!(x, "fluoride" | "chloride" | "bromide" | "iodide") => x,
        _ => b,
    };
    let carbonyl = if a.ends_with("carbonyl") { group.strip_suffix("羰").map(|r| format!("{r}甲酰")) } else { None };
    let group = carbonyl.as_deref().unwrap_or(group);
    let x = match b {
        "fluoride" => "氟",
        "chloride" => "氯",
        "bromide" => "溴",
        "iodide" => "碘",
        "cyanide" => "氰",
        "azide" => "叠氮",
        _ => return None,
    };
    Some(format!("{}{x}", if group.ends_with('酰') { group } else { first.as_str() }))
}

#[cfg(test)]
#[path = "localname_zh_tests.rs"]
mod tests;
