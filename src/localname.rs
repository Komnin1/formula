//! Compound names in other languages than English.
//!
//! Formula works a name out in English. Two things differ in another language:
//!
//! - The order of the prefixes is alphabetical in that language (Japanese, Korean and
//!   Chinese keep the English order), and where two numberings are
//!   equally good the prefix cited first gets the lower locant. So the namer asks here how a
//!   prefix is spelled (`spelling`) whenever it compares two of them.
//! - The words. The finished English name is cut into its parts ("but", "an", "ol"), each part
//!   is looked up, and the language's grammar puts acids, esters and salts together.
//!
//! A name with any part that isn't known stays English as a whole, in the English order; a name
//! is never written half in one language and half in another.

use std::cell::{Cell, RefCell};
use std::collections::HashMap;
use std::sync::RwLock;

#[path = "localname_ru.rs"]
pub mod ru;
#[path = "localname_ru_common.rs"]
mod ru_common;
#[path = "localname_ru_typed.rs"]
mod ru_typed;
#[path = "localname_latin.rs"]
pub mod latin;
#[path = "localname_asia.rs"]
pub mod asia;
#[path = "localname_zh.rs"]
pub mod zh;
#[path = "localname_back.rs"]
mod back;

/// English readings of a name typed in a language other than English (now Russian), for
/// Name to Structure; empty for an English name.
pub fn english_readings(name: &str) -> Vec<String> {
    let russian = |s: &str| s.chars().any(|c| ('\u{0400}'..='\u{04FF}').contains(&c));
    if !russian(name) {
        return Vec::new();
    }
    let name = name.trim();
    // Names whose words, read as they stand, are another compound's.
    const MEANT: [(&str, &str); 9] = [
        ("этилгексилацетат", "2-ethylhexyl acetate"),
        ("диэтилгексилфталат", "bis(2-ethylhexyl) phthalate"),
        ("диэтилгексилтерефталат", "bis(2-ethylhexyl) terephthalate"),
        ("диэтилгексиладипинат", "bis(2-ethylhexyl) adipate"),
        ("диэтилгексиладипат", "bis(2-ethylhexyl) adipate"),
        ("диэтилгексилсебацинат", "bis(2-ethylhexyl) sebacate"),
        ("диэтилгексилмалеат", "bis(2-ethylhexyl) maleate"),
        ("гидразид малеиновой кислоты", "maleic hydrazide"),
        ("гидразид фталевой кислоты", "phthalic hydrazide"),
    ];
    if let Some(m) = MEANT.iter().find(|m| m.0 == spelled(name)) {
        return vec![m.1.to_string()];
    }
    let mut out = ru::readings(&spelled(name));
    let latin = ru::latin_letters(name);
    if latin != name && russian(&latin) {
        for r in ru::readings(&spelled(&latin)) {
            if !out.contains(&r) {
                out.push(r);
            }
        }
    }
    // ("хлороксихинолин" is a chlorine atom and a hydroxy group; the group of a hypochlorite
    // stands in brackets.)
    let hypochlorite = |r: &str| ["chlorooxy", "bromooxy", "fluorooxy"].iter().any(|g| r.match_indices(g).any(|(k, _)| !r[k + g.len()..].starts_with([')', ']', '}'])));
    out.retain(|r| !hypochlorite(r));
    out
}

/// English readings of a Russian name of an older or a spoken kind ("метиловый спирт",
/// "хлорангидрид бензойной кислоты"), for a name that `english_readings` leads nowhere with.
pub fn typed_readings(name: &str) -> Vec<String> {
    if !name.chars().any(|c| ('\u{0400}'..='\u{04FF}').contains(&c)) {
        return Vec::new();
    }
    ru_typed::readings(&spelled(&ru::latin_letters(name.trim())))
}

/// A Russian name as the tables have it: its Russian letters small ("(E)", "(1S,3aR)" and "1H"
/// stay as they are), "е" for "ё", "иод" for "йод".
fn spelled(name: &str) -> String {
    let low: String = name.chars().map(|c| if ('\u{0400}'..='\u{04FF}').contains(&c) { c.to_lowercase().next().unwrap_or(c) } else { c }).collect();
    let low: Vec<char> = low.replace('ё', "е").replace("йод", "иод").chars().collect();
    // (A Latin letter that looks the same, in the middle of a word: "фeнол".)
    const SAME: [(char, char); 7] = [('a', 'а'), ('c', 'с'), ('e', 'е'), ('o', 'о'), ('p', 'р'), ('x', 'х'), ('y', 'у')];
    let within = |k: usize| k > 0 && [low.get(k - 1), low.get(k + 1)].iter().all(|n| n.is_some_and(|c| ('а'..='я').contains(c)));
    low.iter().enumerate().map(|(k, c)| SAME.iter().find(|s| s.0 == *c && within(k)).map_or(*c, |s| s.1)).collect()
}

/// The English name of a compound that has a usual name in Russian, whole.
pub fn usual_name(name: &str) -> Option<&'static str> {
    crate::usualnames::from_russian(&spelled(name.trim()))
}

/// Whether Formula itself would give the compound the name that was typed in another language
/// (now Russian): 0 for the same name, 1 where only brackets, hyphens or spaces differ.
pub fn written_as(name: &str, d: &crate::doc::Doc) -> Option<u8> {
    let own = names(grammar("ru"), || crate::names::structure_names(d)).0?;
    let plain = |s: &str| spelled(s.trim()).to_lowercase().replace(['\'', '’', '`'], "′");
    let bare = |s: &str| s.chars().filter(|c| !" -()[]{}".contains(*c)).collect::<String>();
    // (Formula wrote "этил-3-метилбутаноат" up to 0.0.204: a hyphen for the space.)
    let (a, b) = (plain(&ru::latin_letters(name)), plain(&own));
    if a == b || a.replace(' ', "-") == b.replace(' ', "-") { Some(0) } else { (bare(&a) == bare(&b)).then_some(1) }
}

/// Whether a name typed in another language could be an ester's and an anion's.
pub fn ester_or_anion(name: &str) -> bool {
    ru::ester_or_anion(&name.to_lowercase())
}

/// How one language writes names.
pub struct Grammar {
    /// The code of the interface language it goes with.
    pub code: &'static str,
    /// A prefix or another piece of a name ("2-chloroethyl", "(propan-2-yl)").
    pub piece: fn(&str) -> Option<String>,
    /// A whole name, with its words in the language's order ("butanoic acid", "ethyl acetate").
    pub whole: fn(&str) -> Option<String>,
    /// Prefixes stay in the English order: names that write the sounds of the English ones, and
    /// Chinese.
    pub english_order: bool,
}

/// The languages names can be written in.
pub static GRAMMARS: &[Grammar] = &[
    Grammar { code: "ru", piece: ru::piece, whole: ru::whole, english_order: false },
    Grammar { code: "de", piece: latin::piece::<{ latin::DE }>, whole: latin::whole::<{ latin::DE }>, english_order: false },
    Grammar { code: "fr", piece: latin::piece::<{ latin::FR }>, whole: latin::whole::<{ latin::FR }>, english_order: false },
    Grammar { code: "es", piece: latin::piece::<{ latin::ES }>, whole: latin::whole::<{ latin::ES }>, english_order: false },
    Grammar { code: "pt-BR", piece: latin::piece::<{ latin::PT }>, whole: latin::whole::<{ latin::PT }>, english_order: false },
    Grammar { code: "ja", piece: asia::piece::<{ asia::JA }>, whole: asia::whole::<{ asia::JA }>, english_order: true },
    Grammar { code: "ko", piece: asia::piece::<{ asia::KO }>, whole: asia::whole::<{ asia::KO }>, english_order: true },
    Grammar { code: "zh-CN", piece: zh::piece, whole: zh::whole, english_order: true },
];

/// The languages whose names a native speaker has checked. Formula warns before it switches to
/// names in any other.
pub const CHECKED: &[&str] = &["ru"];

/// The language chosen for names. They are in it while the interface is, and in English otherwise.
static CHOSEN: RwLock<Option<String>> = RwLock::new(None);

pub fn choose(code: Option<&str>) {
    *CHOSEN.write().unwrap() = code.map(str::to_string);
}

/// Names can be written in the language of the interface.
pub fn available() -> Option<&'static Grammar> {
    grammar(&crate::lang::code())
}

/// The language names are written in now; None is English.
pub fn current() -> Option<&'static Grammar> {
    available().filter(|g| CHOSEN.read().unwrap().as_deref() == Some(g.code))
}

pub fn grammar(code: &str) -> Option<&'static Grammar> {
    GRAMMARS.iter().find(|g| g.code == code)
}

thread_local! {
    /// The language whose alphabet orders the prefixes of the name being worked out.
    static ORDER: Cell<Option<&'static Grammar>> = const { Cell::new(None) };
    /// Prefixes already spelled in that language: the namer compares the same few many times.
    static SPELLED: RefCell<HashMap<String, String>> = RefCell::new(HashMap::new());
}

/// Work out names in the prefix order of `g`.
fn in_order_of<T>(g: &'static Grammar, f: impl FnOnce() -> T) -> T {
    /// Puts English back even if the namer panics.
    struct Back;
    impl Drop for Back {
        fn drop(&mut self) {
            ORDER.set(None);
            SPELLED.with_borrow_mut(|s| s.clear());
        }
    }
    ORDER.set(Some(g));
    let _back = Back;
    f()
}

/// A prefix as it is sorted: accents don't count ("éthyl" is under "e"), and neither do the
/// hyphens inside Portuguese words ("di-hidro").
fn sorted_as(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    let ch: Vec<char> = s.chars().collect();
    for (i, &c) in ch.iter().enumerate() {
        let inside = c == '-' && i > 0 && "aeioulnr".contains(ch[i - 1]) && ch.get(i + 1).is_some_and(|c| "hio".contains(*c));
        if !inside {
            out.push(match c {
                'á' | 'à' | 'â' | 'ã' | 'ä' => 'a',
                'é' | 'è' | 'ê' | 'ë' => 'e',
                'í' | 'ï' | 'î' => 'i',
                'ó' | 'ô' | 'õ' | 'ö' => 'o',
                'ú' | 'ü' | 'û' => 'u',
                c => c,
            });
        }
    }
    out
}

/// Whether prefixes are put in the order of their English names.
pub fn english_order() -> bool {
    ORDER.get().is_none()
}

/// A prefix as it is spelled, for sorting, in the language whose order is in use (English
/// otherwise).
pub fn spelling(prefix: &str) -> String {
    let Some(g) = ORDER.get() else { return prefix.to_string() };
    if let Some(s) = SPELLED.with_borrow(|m| m.get(prefix).cloned()) {
        return s;
    }
    // A prefix that can't be written leaves the whole name in English anyway.
    let s = sorted_as(&(g.piece)(prefix).unwrap_or_else(|| prefix.to_string()));
    SPELLED.with_borrow_mut(|m| m.insert(prefix.to_string(), s.clone()));
    s
}

/// The systematic and the usual name of a structure in the language `g`: both in English when
/// the systematic one can't be written in `g`. `name` works the two names out.
pub fn names(g: Option<&'static Grammar>, name: impl Fn() -> (Option<String>, Option<String>)) -> (Option<String>, Option<String>) {
    let Some(g) = g else { return name() };
    let english = std::cell::Cell::new(false);
    let first = names_in(g, &name, &english);
    // A class or a form of name the language has no words for ("diphenylphosphinous hydrazide",
    // "(triphenylphosphaniumyl)ethan-1-ide"): the name without it, where the language can write
    // that one.
    if english.get() && first.0.is_some() && !crate::smallacids::off() {
        english.set(false);
        let second = crate::smallacids::without(|| names_in(g, &name, &english));
        if !english.get() && second.0.is_some() {
            return second;
        }
    }
    first
}

/// The two names, and whether they are English ones.
fn names_in(g: &'static Grammar, name: &impl Fn() -> (Option<String>, Option<String>), in_english: &std::cell::Cell<bool>) -> (Option<String>, Option<String>) {
    // What is shown where the language has no words for a name: the English name, with its anions
    // counted. (Phane names are left out there too: see below.)
    let english = || {
        in_english.set(true);
        crate::phane::without(name)
    };
    // The other languages are written from the English name with every "a" of its multiplying
    // prefixes in place ("tetraone"), which English itself elides (P-16.7.1 c).
    let name = || {
        let (i, u) = name();
        (i.map(|n| crate::iupac::restore_suffix_a(&crate::thiocarbonic::usual_words(&n))), u)
    };
    // The English form with counted anions ("calcium diacetate") has no settled form in the
    // other languages yet.
    let name = || crate::salts::with_uncounted_anions(&name);
    // Nor have the phane names ("…heptaphane"): the structure is named without them there.
    let name = || crate::phane::without(&name);
    let (en_i, en_u) = name();
    // The compounds a drawing with a group at an unstated place stands for: "5- or 6-chloro…".
    if let Some(each) = en_i.as_deref().and_then(crate::variable::each_alternative) {
        let local = each.iter().map(|n| whole(g, n)).collect::<Option<Vec<_>>>().and_then(|x| crate::variable::joined(x, g.code));
        return if local.is_some() { (local, en_u) } else { english() };
    }
    // A mixture "A—B (1/1)": each part in the language.
    if let Some((body, ratio)) = en_i.as_deref().and_then(|n| n.rsplit_once(" (")).filter(|(b, _)| b.contains('—')) {
        let parts: Option<Vec<String>> = body.split('—').map(|p| whole(g, p)).collect();
        if let Some(parts) = parts {
            let usual = en_u.as_deref().and_then(g.whole);
            return (Some(format!("{} ({}", parts.join("—"), ratio)), usual.or(en_u));
        }
        return english();
    }
    let (iupac, usual) = if g.english_order { name() } else { in_order_of(g, &name) };
    // A name made only in the English order (an isotope label placed by its English
    // stand-in): shown in English rather than not at all.
    if iupac.is_none() && en_i.is_some() {
        return english();
    }
    // "L-alanine", "DL-alanine", "meso-cystine": the descriptor stays as it is.
    let local_usual = usual.as_deref().and_then(|u| match ["DL-", "D-", "L-", "meso-"].iter().find(|p| u.starts_with(**p)) {
        Some(p) => (g.whole)(&u[p.len()..]).map(|w| format!("{p}{w}")),
        None => (g.whole)(u),
    });
    // "rel-" and "rac-" before a name (P-93.1.2, P-93.1.3) stay as they are in every language.
    let (front, body) = match iupac.as_deref() {
        Some(i) => match ["rel-", "rac-"].iter().find(|p| i.starts_with(**p)) {
            Some(p) => (*p, Some(&i[p.len()..])),
            None => ("", Some(i)),
        },
        None => ("", None),
    };
    match body {
        Some(i) => match whole(g, i) {
            // The same word for both ("бензол") is given once.
            Some(i) => {
                let usual = local_usual.filter(|u| *u != i);
                (Some(format!("{front}{i}")), usual)
            }
            None => english(),
        },
        None => match local_usual {
            Some(u) => (None, Some(u)),
            None => (None, usual),
        },
    }
}

fn labelled_element(g: &Grammar, name: &str) -> Option<String> {
    const SUP: &str = "⁰¹²³⁴⁵⁶⁷⁸⁹";
    let open = name.find('[')?;
    let close = open + name[open..].find(']')?;
    let inner = &name[open + 1..close];
    if !inner.starts_with(|c: char| SUP.contains(c)) || inner.contains('-') || inner.ends_with('H') {
        return None;
    }
    let plain = format!("{}{}", &name[..open], &name[close + 1..]);
    // The English word after the label, and another element's word in its place.
    let word_end = plain[open..].find(|c: char| !c.is_ascii_lowercase()).map_or(plain.len(), |k| open + k);
    let word = &plain[open..word_end];
    let is_element = |w: &str| (1..=103u8).any(|z| crate::salts::element_name(z) == w);
    // Two other words, so that a first letter shared with one of them ("cobre"/"cinc") doesn't
    // move the label into the word.
    let swaps: [&str; 2] = match word {
        "fluoride" | "chloride" | "iodide" | "oxide" | "sulfide" => ["bromide", "nitride"],
        "bromide" => ["chloride", "nitride"],
        "zinc" => ["copper", "iron"],
        "iron" => ["zinc", "copper"],
        // "per[⁹⁹Tc]technetate": the anion's stem after "per".
        w if w.ends_with("ate") && plain[..open].ends_with("per") => ["manganate", "chlorate"],
        w if is_element(w) => ["zinc", "iron"],
        _ => return None,
    };
    let a = whole(g, &plain)?;
    let mut at = a.len();
    for swap in swaps {
        let other = format!("{}{}{}", &plain[..open], swap, &plain[word_end..]);
        let Some(b) = whole(g, &other) else { continue };
        let common = a.char_indices().zip(b.chars()).find(|((_, x), y)| x != y).map(|((k, _), _)| k).unwrap_or(a.len());
        at = at.min(common);
    }
    if at >= a.len() {
        return None;
    }
    Some(format!("{}[{}]{}", &a[..at], inner, &a[at..]))
}

/// A whole name in `g`, with the amine-oxide class word: "N,N-диметилметанамин-N-оксид",
/// "N-oxyde de N,N-diméthylméthanamine".
/// A salt whose cation carries a multiplying prefix, as a preferred English name does
/// ("disodium sulfate"): the bare name ("sodium sulfate"), which is the form the other languages
/// write. None when the name is not one of those.
fn without_cation_multiplier(name: &str) -> Option<String> {
    let (first, rest) = name.split_once(' ')?;
    // (also with its water, "disodium sulfate decahydrate")
    let anion = rest.rsplit_once(' ').filter(|(_, water)| water.ends_with("hydrate")).map_or(rest, |(anion, _)| anion);
    if anion.contains(' ') && !anion.starts_with("hydrogen ") && !anion.starts_with("dihydrogen ") {
        return None;
    }
    for p in ["di", "tri", "tetra", "penta", "hexa"] {
        let Some(bare) = first.strip_prefix(p) else { continue };
        // Only a metal's or ammonium's: "dinitrogen pentaoxide" is not a salt, and its own
        // prefix is part of the name.
        let cation = bare == "ammonium" || (1..=95u8).any(|z| crate::salts::is_metal(z) && crate::salts::element_name(z) == bare);
        if cation {
            return Some(format!("{bare} {rest}"));
        }
    }
    None
}

fn whole(g: &Grammar, name: &str) -> Option<String> {
    // The other languages write no multiplying prefix on a salt's cation.
    if let Some(bare) = without_cation_multiplier(name) {
        if let Some(n) = whole(g, &bare) {
            return Some(n);
        }
    }
    // A labelled metal or one-atom ion ("[⁶⁴Cu]copper(II) chloride"): the name without the
    // label, the label put before the element's word. Where that word starts is found by
    // writing the name once more with another element in its place ("zinc(II) chloride").
    if let Some(n) = labelled_element(g, name) {
        return Some(n);
    }
    if let Some(base) = name.strip_suffix(" N-oxide") {
        let b = (g.whole)(base)?;
        return Some(match g.code {
            "ru" => format!("{b}-N-оксид"),
            "de" => format!("{b}-N-oxid"),
            "fr" => format!("N-oxyde de {b}"),
            "es" | "pt-BR" => format!("N-óxido de {b}"),
            "ja" => format!("{b} N-オキシド"),
            "ko" => format!("{b} N-옥사이드"),
            "zh-CN" => format!("{b} N-氧化物"),
            _ => return None,
        });
    }
    (g.whole)(name).or_else(|| (g.whole)(&former_wording(name)?))
}

/// The name without the marks that English puts around a word after a multiplier or a letter
/// and the other languages do not: "ethane-1,2-diyl di(octadecanoate)" → "… dioctadecanoate",
/// "S-(2-hydroxyethyl) ethanethioate" → "S-2-hydroxyethyl …". Not where multiplier and word
/// would run into another number, "tri(decanoate)".
fn former_wording(name: &str) -> Option<String> {
    let word = |w: &str| -> Option<String> {
        if let Some(inner) = w.strip_prefix("S-").and_then(crate::iupac::enclosure_inner) {
            return Some(format!("S-{inner}"));
        }
        let (times, of) = w.strip_suffix(')')?.split_once('(')?;
        let plain = (of.ends_with("ate") || of.ends_with("yl")) && of.chars().all(|c| c.is_ascii_lowercase());
        let fits = plain && (times == "di" || matches!(times, "tri" | "tetra") && !of.starts_with("dec"));
        fits.then(|| format!("{times}{of}"))
    };
    let new = name.split(' ').map(|w| word(w).unwrap_or_else(|| w.to_string())).collect::<Vec<_>>().join(" ");
    (new != name).then_some(new)
}

/// One name (of a salt, or of a formula written as text) in the language `g`, or in English.
pub fn one(g: Option<&'static Grammar>, name: impl Fn() -> Option<String>) -> Option<String> {
    names(g, || (name(), None)).0
}

// ---------------------------------------------------------------------------
// Cutting names into parts

/// The parts of names, English to another language. "indol(e)" stands for the part with and
/// without its final "e"; "al$" for one that only ends a word.
pub struct Lexicon {
    parts: HashMap<String, (String, bool)>,
    /// The parts that are bridges of a ring system, "methano&": never before "yl".
    bridges: Vec<&'static str>,
    longest: usize,
    /// Puts the next part of a word after those before it.
    join: fn(&mut String, &str),
    /// Finishes a word after its last part.
    ending: fn(String) -> String,
    /// Whether the letters of fused rings stay as they are.
    fused: bool,
}

impl Lexicon {
    /// `short` gives the form a part takes where English drops the "e" ("benceno", "bencen").
    pub fn new(table: impl Iterator<Item = (&'static str, &'static str)>, short: fn(&str) -> String, join: fn(&mut String, &str)) -> Self {
        let mut parts = HashMap::new();
        let mut bridges = Vec::new();
        for (en, local) in table {
            let en = en.strip_suffix('&').inspect(|b| bridges.push(*b)).unwrap_or(en);
            let (en, end) = en.strip_suffix('$').map_or((en, false), |e| (e, true));
            match en.strip_suffix("(e)") {
                Some(stem) => {
                    parts.insert(stem.to_string(), (short(local), end));
                    parts.insert(format!("{stem}e"), (local.to_string(), end));
                }
                None => {
                    parts.insert(en.to_string(), (local.to_string(), end));
                }
            }
        }
        let longest = parts.keys().map(|k| k.len()).max().unwrap_or(0);
        Lexicon { parts, bridges, longest, join, ending: |w| w, fused: false }
    }

    pub fn ending(self, ending: fn(String) -> String) -> Self {
        Lexicon { ending, ..self }
    }

    /// Several letters of a fusion descriptor stay as they are: "бензо[de]антрацен".
    pub fn fused(self) -> Self {
        Lexicon { fused: true, ..self }
    }

    /// A run of letters cut into the fewest parts, the first as long as possible.
    pub fn word(&self, w: &str) -> Option<String> {
        if !w.is_ascii() {
            return None;
        }
        let n = w.len();
        // For each position: how many parts the rest takes, and the length of the first.
        let mut best: Vec<Option<(usize, usize)>> = vec![None; n + 1];
        best[n] = Some((0, 0));
        for i in (0..n).rev() {
            for len in (1..=self.longest.min(n - i)).rev() {
                let Some(&(_, end)) = self.parts.get(&w[i..i + len]) else { continue };
                if end && i + len < n || w[i + len..].starts_with("yl") && self.bridges.contains(&&w[i..i + len]) {
                    continue;
                }
                if let Some((k, _)) = best[i + len] {
                    if best[i].is_none_or(|b| k + 1 < b.0) {
                        best[i] = Some((k + 1, len));
                    }
                }
            }
        }
        let mut out = String::new();
        let mut i = 0;
        while i < n {
            let (_, len) = best[i]?;
            (self.join)(&mut out, &self.parts[&w[i..i + len]].0);
            i += len;
        }
        Some((self.ending)(out))
    }

    /// A piece of a name: its runs of small letters are looked up, everything else (locants,
    /// brackets, stereodescriptors, element symbols) stays.
    pub fn piece(&self, s: &str) -> Option<String> {
        let ch: Vec<char> = s.chars().collect();
        let mut out = String::new();
        let mut i = 0;
        while i < ch.len() {
            if !ch[i].is_ascii_lowercase() {
                // Anything else that is a letter must be one of those that stay.
                out.push(ch[i]);
                i += 1;
                continue;
            }
            let from = i;
            while i < ch.len() && ch[i].is_ascii_lowercase() {
                i += 1;
            }
            let w: String = ch[from..i].iter().collect();
            let before = from.checked_sub(1).map(|k| ch[k]);
            let after = ch.get(i).copied();
            // Letters of fusion descriptors ("[2,3-b]") and locants ("4a", "8aH").
            let locant = self.fused && (fusion_letters(&w, before, after) || (w == "s" || w == "as") && ch[i..].starts_with(&['-', 'i', 'n', 'd', 'a', 'c']))
                || w.len() == 1
                && (before.is_some_and(|c| c.is_ascii_digit() || c == '′')
                    || (before.is_none_or(|c| "-,[:′".contains(c)) && after.is_none_or(|c| "],-:′′″".contains(c)) && s.contains('[')));
            if locant {
                out.push_str(&w);
            } else {
                out.push_str(&self.word(&w)?);
            }
        }
        Some(out)
    }
}

/// Whether a run of letters names several sides of a ring in a fusion descriptor: "[de]",
/// "[4,3,2-gh]", "[3,4,5,6-ija]", "[4,5-bcd:1,2-c′]". Such letters follow each other.
pub fn fusion_letters(run: &str, before: Option<char>, after: Option<char>) -> bool {
    let r = run.as_bytes();
    r.len() > 1
        && r.iter().all(u8::is_ascii_lowercase)
        && r.windows(2).all(|p| p[0].abs_diff(p[1]) == 1 || p.contains(&b'a'))
        && before.is_some_and(|c| "[-,:′".contains(c))
        && after.is_some_and(|c| "],:′".contains(c))
}

/// Put a piece of a name in brackets, of the kind that follows those inside it: ( ), [ ], { }.
pub fn enclose(s: &str) -> String {
    // "[2.2.1]" and "[2,3-b]" are descriptors, not brackets around a part of the name.
    let square = s.match_indices('[').any(|(i, _)| {
        let inner = &s[i + 1..s[i..].find(']').map_or(s.len(), |k| i + k)];
        inner.split(|c: char| !c.is_alphabetic()).any(|w| w.chars().count() > 1)
    });
    if s.contains('{') {
        format!("({s})")
    } else if square {
        format!("{{{s}}}")
    } else if s.contains('(') {
        format!("[{s}]")
    } else {
        format!("({s})")
    }
}

#[cfg(test)]
mod name_tests {
    use super::*;

    /// A name that a language can't write is shown as English has it, its anions counted.
    #[test]
    fn a_name_left_in_english_is_the_english_name() {
        let d = crate::formats::parse_smiles("[Pb+2].[I-].[I-].[I-].C[NH3+]").expect("a salt");
        let english = names(None, || crate::names::structure_names(&d));
        assert_eq!(english.0.as_deref(), Some("lead(II) methanaminium tris(iodide)"));
        for g in GRAMMARS {
            assert_eq!(names(Some(g), || crate::names::structure_names(&d)), english, "{}", g.code);
        }
    }

    /// Every usual name in the built-in lists can be written in every language: without it, a
    /// structure would show its systematic name only.
    #[test]
    fn usual_names_are_translated() {
        for g in GRAMMARS {
            let mut missing: Vec<&str> = crate::names::all_names().map(|x| x.0).chain(crate::inorganic::WRITTEN.iter().map(|x| x.1)).filter(|n| (g.whole)(n).is_none()).collect();
            missing.sort_unstable();
            missing.dedup();
            if std::env::var_os("FORMULA_PRINT_NAMES").is_some() {
                let mut all: Vec<String> = crate::names::all_names().map(|x| x.0).chain(crate::inorganic::WRITTEN.iter().map(|x| x.1)).filter_map(|n| Some(format!("{n} = {}", (g.whole)(n)?))).collect();
                all.sort();
                all.dedup();
                println!("{}", all.join("; "));
            }
            assert!(missing.is_empty(), "{}: {} usual names without a translation: {}", g.code, missing.len(), missing.join("; "));
        }
    }
}
