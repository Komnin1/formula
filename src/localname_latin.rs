//! Compound names in German, French, Spanish and Brazilian Portuguese: "3-Methylbutansäure",
//! "acide 3-méthylbutanoïque", "ácido 3-metilbutanoico".
//!
//! The four build names from the same parts as English and drop the last vowel of a part in the
//! same places, so they share one table (localname_latin.txt). What differs is how the parts
//! meet, and how acids, esters and salts are put together.

use super::{Lexicon, enclose};
use std::collections::HashMap;
use std::sync::OnceLock;

/// The languages, by their column in the table.
pub const DE: usize = 0;
pub const FR: usize = 1;
pub const ES: usize = 2;
pub const PT: usize = 3;

type Rows = Vec<(&'static str, [&'static str; 4])>;

/// The table, by section.
fn table() -> &'static HashMap<&'static str, Rows> {
    static T: OnceLock<HashMap<&'static str, Rows>> = OnceLock::new();
    T.get_or_init(|| {
        let mut out: HashMap<&'static str, Rows> = HashMap::new();
        let mut section = "";
        for line in include_str!("localname_latin.txt").lines().map(str::trim).filter(|l| !l.is_empty() && !l.starts_with('#')) {
            if let Some(s) = line.strip_prefix('[').and_then(|l| l.strip_suffix(']')) {
                section = s;
                continue;
            }
            let f: Vec<&'static str> = line.split('|').map(str::trim).collect();
            let [en, de, fr, es, pt] = f[..] else { panic!("localname_latin.txt: {line}") };
            out.entry(section).or_default().push((en, [de, fr, es, pt]));
        }
        out
    })
}

fn find<const L: usize>(section: &str, w: &str) -> Option<&'static str> {
    table()[section].iter().find(|x| x.0 == w).map(|x| x.1[L])
}

/// The form of a part before a vowel: "benzène" → "benzén", "benceno" → "bencen".
fn short<const L: usize>(s: &str) -> String {
    match L {
        DE => s.to_string(),
        FR => {
            let t = s.strip_suffix('e').unwrap_or(s);
            match t.char_indices().rev().nth(1) {
                Some((k, 'è')) => format!("{}é{}", &t[..k], &t[k + 'è'.len_utf8()..]),
                _ => t.to_string(),
            }
        }
        _ => s.strip_suffix(['a', 'o']).unwrap_or(s).to_string(),
    }
}

/// Parts meeting in a word. Only Portuguese changes anything: "metil-hexano", "di-iodo",
/// "ciclo-octano", "benzenossulfônico".
fn join<const L: usize>(out: &mut String, part: &str) {
    if L == PT {
        let vowel = |c: char| "aeiouáéíóúâêô".contains(c);
        let mut next = part.chars();
        let (first, second) = (next.next(), next.next());
        let last = out.chars().last();
        if last.is_some_and(|c| c.is_lowercase()) {
            if first == Some('h') || first == Some('i') && ["di", "tri", "bi"].iter().any(|m| out.ends_with(m)) || first == Some('o') && out.ends_with("ciclo") {
                out.push('-');
            } else if first == Some('s') && last.is_some_and(vowel) && second.is_some_and(vowel) {
                out.push('s');
            }
        }
    }
    out.push_str(part);
}

fn joined<const L: usize>(a: &str, b: &str) -> String {
    let mut out = a.to_string();
    join::<L>(&mut out, b);
    out
}

fn lexicon<const L: usize>() -> &'static Lexicon {
    static ALL: [OnceLock<Lexicon>; 4] = [const { OnceLock::new() }; 4];
    ALL[L].get_or_init(|| Lexicon::new(table()["parts"].iter().map(|x| (x.0, x.1[L])), short::<L>, join::<L>))
}

/// English has no "e" in "furan" and "pyran" even where "thiophene" has one. Add it, so that
/// they follow the same rule: "furano-2-carboxílico", but "furan-2-il".
fn with_final_e(s: &str) -> String {
    let mut out = String::with_capacity(s.len() + 4);
    let mut rest = s;
    while let Some(k) = rest.find("furan").into_iter().chain(rest.find("pyran")).min() {
        let (head, tail) = rest.split_at(k + 5);
        out.push_str(head);
        if !tail.chars().find(|c| c.is_ascii_lowercase()).is_some_and(|c| "aeiouy".contains(c)) {
            out.push('e');
        }
        rest = tail;
    }
    out + rest
}

pub fn piece<const L: usize>(s: &str) -> Option<String> {
    lexicon::<L>().piece(&with_final_e(s))
}

/// "de" and the word after it; French "d’éthyle", "d’hexyle".
fn of<const L: usize>(s: &str) -> String {
    if L == FR && s.starts_with(|c| "aeiouyhéèê".contains(c)) { format!("d’{s}") } else { format!("de {s}") }
}

/// The group of an ester as a word of its own: "éthyle", "etilo", "etila".
fn group<const L: usize>(s: &str) -> Option<String> {
    let end = ["", "e", "o", "a"][L];
    (s.ends_with("yl") || s.ends_with("il")).then(|| format!("{s}{end}"))
}

/// German nouns: the first letter of the name, after locants and "tert-", is a capital.
fn capital(s: &str) -> String {
    let ch: Vec<char> = s.chars().collect();
    let mut i = 0;
    while i < ch.len() {
        if !ch[i].is_lowercase() || "κημ".contains(ch[i]) {
            i += 1;
            continue;
        }
        let from = i;
        while i < ch.len() && ch[i].is_lowercase() {
            i += 1;
        }
        let w: String = ch[from..i].iter().collect();
        if i - from > 1 && !(matches!(&w[..], "tert" | "sec" | "cis" | "trans") && ch.get(i) == Some(&'-')) {
            return ch[..from].iter().copied().chain(ch[from].to_uppercase()).chain(ch[from + 1..].iter().copied()).collect();
        }
    }
    s.to_string()
}

/// "iron(III)" → "hierro(III)".
fn cation<const L: usize>(w: &str) -> Option<String> {
    let (name, state) = w.find('(').map_or((w, ""), |k| w.split_at(k));
    if !state.chars().all(|c| "()0IVX".contains(c)) {
        return None;
    }
    find::<L>("elements", name).map(|e| format!("{e}{state}"))
}

/// "dihydrogen phosphate" → "dihidrogenofosfato", "3-methylbutanoate" → "3-metilbutanoato".
fn anion<const L: usize>(words: &[&str]) -> Option<String> {
    let (acid, word) = match words {
        [w] => ("", *w),
        ["hydrogen", w] => (["hydrogen", "hydrogéno", "hidrogeno", "hidrogeno"][L], *w),
        ["dihydrogen", w] => (["dihydrogen", "dihydrogéno", "dihidrogeno", "di-hidrogeno"][L], *w),
        _ => return None,
    };
    // As in Russian: "hydrogenbenzol-…" would be something else, so only with the short names.
    let systematic = || if acid.is_empty() && word.ends_with("ate") { piece::<L>(word) } else { None };
    let name = find::<L>("anions", word).map(str::to_string).or_else(systematic)?;
    Some(joined::<L>(acid, &name))
}

const MULTIPLIERS: &[&str] = &["mono", "mon", "di", "tri", "tetra", "penta", "hexa", "hepta", "octa", "nona", "deca", "undeca", "dodeca"];

fn multiplier<const L: usize>(en: &'static str) -> &'static str {
    find::<L>("parts", en).unwrap_or(en)
}

/// "pentahydrate" → "Pentahydrat", "pentahydraté", "pentahidrato", "penta-hidratado".
fn hydrate<const L: usize>(w: &str) -> Option<String> {
    let n = w.strip_suffix("hydrate")?;
    let m = if n.is_empty() { "" } else { multiplier::<L>(MULTIPLIERS.iter().find(|m| **m == n)?) };
    Some(joined::<L>(m, ["hydrat", "hydraté", "hidrato", "hidratado"][L]))
}

/// Salts, oxides and other compounds named by two classes: "Eisen(III)-chlorid", "chlorure de
/// fer(III)", "sulfato de cobre(II) pentahidrato", "pentaóxido de dinitrógeno".
fn salt<const L: usize>(words: &[&str]) -> Option<String> {
    if let [rest @ .., last] = words {
        if let (Some(h), true) = (hydrate::<L>(last), rest.len() > 1) {
            let s = salt::<L>(rest)?;
            return Some(if L == DE { format!("{s}-{}", capital(&h)) } else { format!("{s} {h}") });
        }
    }
    let k = words.iter().take_while(|w| cation::<L>(w).is_some()).count();
    // "hydrogen" is an element, and also part of "hydrogen carbonate".
    let k = if k > 1 && words[k - 1] == "hydrogen" { k - 1 } else { k };
    if k > 0 && k < words.len() {
        let cations: Vec<String> = words[..k].iter().map(|w| cation::<L>(w)).collect::<Option<_>>()?;
        if let Some(a) = anion::<L>(&words[k..]) {
            return Some(two_classes::<L>(&cations, &a));
        }
    }
    // "dinitrogen pentaoxide", "carbon disulfide".
    let [a, b] = words else { return None };
    let split = |w: &str, ok: &dyn Fn(&str) -> Option<String>| -> Option<String> {
        if let Some(x) = ok(w) {
            return Some(x);
        }
        MULTIPLIERS.iter().find_map(|en| Some(joined::<L>(multiplier::<L>(en), &ok(w.strip_prefix(en)?)?)))
    };
    let first = split(a, &|w| cation::<L>(w))?;
    let second = split(b, &|w| if w.ends_with("ide") { find::<L>("anions", w).map(str::to_string) } else { None })?;
    Some(two_classes::<L>(&[first], &second))
}

/// The positive part and the negative one in the order of the language.
fn two_classes<const L: usize>(positive: &[String], negative: &str) -> String {
    if L == DE {
        let mut s = String::new();
        for w in positive.iter().map(String::as_str).chain([negative]) {
            // "Eisen(III)-chlorid", "Natrium-3-methylbutanoat", but "Natriumacetat".
            if !s.is_empty() && (s.ends_with(')') || !w.starts_with(|c: char| c.is_lowercase())) {
                s.push('-');
            }
            s += w;
        }
        return s;
    }
    let mut s = format!("{negative} {}", of::<L>(&positive[0]));
    for w in &positive[1..] {
        s += &match L {
            FR => format!(" et {}", of::<L>(w)),
            // "y" becomes "e" before its own sound: "hierro e indio".
            ES if !w.starts_with('i') => format!(" y {w}"),
            _ => format!(" e {w}"),
        };
    }
    s
}

/// Complexes: the metal comes last, "Tetraamminkupfer(II)", "hexacyanidoferrate(II)".
fn complex<const L: usize>(name: &str) -> Option<String> {
    // The oxidation or charge number at the end, if there is one.
    let (body, number) = match name.strip_suffix(')').and_then(|n| n.rfind('(')) {
        Some(k) if name[k + 1..name.len() - 1].chars().all(|c| "0IV−+123456789".contains(c)) => name.split_at(k),
        _ => (name, ""),
    };
    for z in (1..crate::elements::ELEMENTS.len()).filter(|z| crate::complex::is_metal(*z as u8)) {
        for (anionic, section) in [(false, "elements"), (true, "metalates")] {
            let word = crate::complex::metal_word(z as u8, anionic);
            let Some(ligands) = body.strip_suffix(word.as_str()).filter(|l| !l.is_empty()) else { continue };
            let Some(metal) = find::<L>(section, &word) else { continue };
            if let Some(l) = piece::<L>(ligands) {
                return Some(format!("{}{number}", joined::<L>(&l, metal)));
            }
        }
    }
    None
}

pub fn whole<const L: usize>(name: &str) -> Option<String> {
    if let Some(n) = find::<L>("common", name) {
        return Some(n.to_string());
    }
    // A formula that several compounds share: "butane or 2-methylpropane".
    if let Some((a, b)) = name.split_once(" or ") {
        let b = match b.strip_prefix("one of its isomers") {
            Some(rest) => {
                let isomer = ["eines seiner Isomere", "l’un de ses isomères", "uno de sus isómeros", "um de seus isômeros"][L];
                if rest.is_empty() {
                    isomer.to_string()
                } else {
                    let (count, formula) = rest.strip_prefix(" (")?.strip_suffix(')')?.split_once(" alkanes are ")?;
                    let alkanes = ["Alkane mit der Formel", "alcanes de formule", "alcanos de fórmula", "alcanos de fórmula"][L];
                    format!("{isomer} ({alkanes} {formula}{}: {count})", if L == FR { " " } else { "" })
                }
            }
            None => whole::<L>(b)?,
        };
        let or = match L {
            DE => "oder",
            ES if b.trim_start_matches(|c: char| !c.is_alphabetic()).starts_with(['o', 'h']) && !b.contains("-he") => "u",
            ES => "o",
            _ => "ou",
        };
        return Some(format!("{} {or} {b}", whole::<L>(a)?));
    }
    let words: Vec<&str> = name.split(' ').collect();
    let out = match words[..] {
        // An ending that belongs before "acid" doesn't stand alone.
        [w] if w.ends_with("ic") => None,
        [w] => complex::<L>(w).or_else(|| piece::<L>(w)),
        [w, "acid"] if w.ends_with("ic") => piece::<L>(w).map(|n| format!("{}{n}", ["", "acide ", "ácido ", "ácido "][L])),
        [_, "acid"] => None,
        _ => salt::<L>(&words).or_else(|| class::<L>(&words)),
    }?;
    Some(if L == DE { capital(&out) } else { out })
}

/// Esters and other names of two organic parts: "Ethyl-3-methylbutanoat", "3-méthylbutanoate
/// d’éthyle", "cloruro de acetilo", "óxido de trifenilfosfina".
fn class<const L: usize>(words: &[&str]) -> Option<String> {
    let [a, b] = *words else { return None };
    let first = piece::<L>(a)?;
    if b.ends_with("ate") {
        let acid = piece::<L>(b)?;
        if L != DE {
            return Some(format!("{acid} {}", of::<L>(&group::<L>(&first)?)));
        }
        let first = if first.chars().any(|c| c.is_ascii_digit() || "([{".contains(c)) { enclose(&first) } else { first };
        // "Methylacetat", but "Dimethyl-benzol-1,4-dicarboxylat": glued, it would be an acid of
        // dimethylbenzene.
        let glued = !acid.contains(|c: char| c.is_ascii_digit()) && acid.starts_with(|c: char| c.is_lowercase());
        return Some(format!("{first}{}{acid}", if glued { "" } else { "-" }));
    }
    if matches!(b, "fluoride" | "chloride" | "bromide" | "iodide" | "cyanide" | "azide" | "oxide" | "sulfide" | "selenide") && first.chars().all(|c| c.is_lowercase() || c == '-') {
        let first = if matches!(b, "oxide" | "sulfide" | "selenide") { first } else { group::<L>(&first)? };
        return Some(two_classes::<L>(&[first], find::<L>("anions", b)?));
    }
    None
}

#[cfg(test)]
#[path = "localname_latin_tests.rs"]
mod tests;
