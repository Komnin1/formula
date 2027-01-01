//! Compound names in Japanese and Korean: "3-メチルブタン酸エチル", "3-메틸뷰탄산 에틸".
//!
//! Both write the sounds of the English name, so prefixes keep the English order. Parts of
//! names meet inside syllables ("ブt" + "aン" is "ブタン"); localname_asia.txt explains the marks
//! it uses for that. Acids, esters and salts are put together alike in the two: the acid or the
//! negative part comes first ("酢酸エチル", "아세트산 에틸"), in Korean with a space after it.

use super::Lexicon;
use std::collections::HashMap;
use std::sync::OnceLock;

/// The languages, by their column in the table.
pub const JA: usize = 0;
pub const KO: usize = 1;

type Rows = Vec<(&'static str, [&'static str; 2])>;

/// The table, by section.
fn table() -> &'static HashMap<&'static str, Rows> {
    static T: OnceLock<HashMap<&'static str, Rows>> = OnceLock::new();
    T.get_or_init(|| {
        let mut out: HashMap<&'static str, Rows> = HashMap::new();
        let mut section = "";
        for line in include_str!("localname_asia.txt").lines().map(str::trim).filter(|l| !l.is_empty() && !l.starts_with('#')) {
            if let Some(s) = line.strip_prefix('[').and_then(|l| l.strip_suffix(']')) {
                section = s;
                continue;
            }
            let f: Vec<&'static str> = line.split('|').map(str::trim).collect();
            let [en, ja, ko] = f[..] else { panic!("localname_asia.txt: {line}") };
            out.entry(section).or_default().push((en, [ja, ko]));
        }
        out
    })
}

fn find<const L: usize>(section: &str, w: &str) -> Option<&'static str> {
    table()[section].iter().find(|x| x.0 == w).map(|x| x.1[L])
}

// ---------------------------------------------------------------------------
// Syllables

/// The kana of a consonant and a vowel, as names of compounds write them: "ti" is "チ", "zi" and
/// "di" are "ジ".
fn kana(consonant: char, vowel: char) -> &'static str {
    let row = match consonant {
        'c' if "ei".contains(vowel) => ["サ", "シ", "セ", "ソ"],
        'c' => ["カ", "キ", "ケ", "コ"],
        's' => ["サ", "シ", "セ", "ソ"],
        'z' => ["ザ", "ジ", "ゼ", "ゾ"],
        't' => ["タ", "チ", "テ", "ト"],
        'n' | 'h' => ["ナ", "ニ", "ネ", "ノ"],
        'f' => ["ファ", "フィ", "フェ", "ホ"],
        'b' => ["バ", "ビ", "ベ", "ボ"],
        'p' => ["パ", "ピ", "ペ", "ポ"],
        'm' => ["マ", "ミ", "メ", "モ"],
        'l' | 'r' => ["ラ", "リ", "レ", "ロ"],
        _ => ["ア", "イ", "エ", "オ"],
    };
    row["aieo".find(vowel).unwrap_or(0)]
}

/// Korean consonants that wait for a vowel: the sign, its number at the start of a syllable and
/// at the end of one.
const WAITING: &[(char, u32, u32)] = &[('ㄴ', 2, 4), ('ㄹ', 5, 8), ('ㅁ', 6, 16), ('ㅂ', 7, 17), ('ㅅ', 9, 19), ('ㅈ', 12, 22), ('ㅋ', 15, 24), ('ㅌ', 16, 25), ('ㅍ', 17, 26)];

/// A Korean syllable as the numbers of its first consonant, vowel and last consonant.
fn jamo(c: char) -> Option<(u32, u32, u32)> {
    let k = (c as u32).checked_sub(0xAC00).filter(|k| *k < 11172)?;
    Some((k / 588, k % 588 / 28, k % 28))
}

fn syllable(first: u32, vowel: u32, last: u32) -> char {
    char::from_u32(0xAC00 + first * 588 + vowel * 28 + last).unwrap()
}

/// Korean writes "~ane" as "에인" and "~an" as "안"; everything else is the same in both forms.
fn short<const L: usize>(s: &str) -> String {
    if L == KO {
        if let Some((k, c)) = s.strip_suffix('인').and_then(|h| h.char_indices().last()) {
            if let Some((first, 5, 0)) = jamo(c) {
                return format!("{}{}", &s[..k], syllable(first, 0, 4));
            }
        }
    }
    s.to_string()
}

/// The last letter is a Japanese part's consonant that waits for a vowel, and not the end of
/// "tert", which stays as it is.
fn waits(s: &str) -> bool {
    let mut back = s.chars().rev();
    back.next().is_some_and(|c| c.is_ascii_lowercase()) && back.next().is_some_and(|c| !c.is_ascii())
}

/// Parts meeting in a word.
fn join<const L: usize>(out: &mut String, part: &str) {
    let last = out.chars().last();
    let Some(first) = part.chars().next() else { return };
    let rest = &part[first.len_utf8()..];
    if L == JA {
        // "アゾール" + "iウム" is "アゾリウム".
        if part == "iウム" {
            if let Some(h) = out.strip_suffix("ール").or_else(|| out.strip_suffix('ル')) {
                *out = format!("{h}リウム");
                return;
            }
        }
        let waiting = last.filter(|_| waits(out));
        if "aieo".contains(first) {
            if waiting.is_some() {
                out.pop();
            }
            out.push_str(kana(waiting.unwrap_or(' '), first));
            out.push_str(rest);
        } else {
            *out = settled::<JA>(std::mem::take(out));
            out.push_str(part);
        }
        return;
    }
    let waiting = last.and_then(|c| WAITING.iter().find(|w| w.0 == c));
    match (jamo(first), waiting) {
        (Some((11, vowel, end)), Some(w)) => {
            out.pop();
            // "데칸", "데케인", but "데실", "데센".
            let hard = matches!(part, "에인" | "안" | "아");
            out.push(syllable(if w.0 == 'ㅋ' && !hard { 9 } else { w.1 }, vowel, end));
            out.push_str(rest);
        }
        _ => {
            *out = settled::<KO>(std::mem::take(out));
            // "~ium" takes the consonant before it: "피리디늄", "이미다졸륨".
            if part == "이움" {
                if let Some((a, b, n @ (4 | 8))) = out.chars().last().and_then(jamo) {
                    if n == 4 {
                        out.pop();
                        out.push(syllable(a, b, 0));
                    }
                    out.push(if n == 4 { '늄' } else { '륨' });
                    return;
                }
            }
            out.push_str(part);
        }
    }
}

/// A word whose last consonant gets no vowel from a next part: "ブタ-2-エン", "뷰트-2-엔".
fn settled<const L: usize>(mut s: String) -> String {
    let Some(c) = s.chars().last() else { return s };
    if L == JA {
        if waits(&s) {
            s.pop();
            s.push_str(if c == 'n' { "ン" } else { kana(c, 'a') });
        }
        return s;
    }
    let Some(w) = WAITING.iter().find(|w| w.0 == c) else { return s };
    s.pop();
    if "ㄴㄹㅁ".contains(c) {
        if let Some((first, vowel, end)) = s.chars().last().and_then(jamo) {
            if end == 0 {
                s.pop();
                s.push(syllable(first, vowel, w.2));
            }
            return s;
        }
    }
    s.push(syllable(w.1, 18, 0));
    s
}

// ---------------------------------------------------------------------------
// Names

fn lexicon<const L: usize>() -> &'static Lexicon {
    static ALL: [OnceLock<Lexicon>; 2] = [const { OnceLock::new() }; 2];
    ALL[L].get_or_init(|| Lexicon::new(table()["parts"].iter().map(|x| (x.0, x.1[L])).filter(|x| x.1 != "-"), short::<L>, join::<L>).ending(settled::<L>))
}

pub fn piece<const L: usize>(s: &str) -> Option<String> {
    lexicon::<L>().piece(s)
}

/// The acid an English "…ate" comes from, in the form it has in the names of its esters and
/// salts: "3-methylbutanoate" → "3-メチルブタン酸". Alcoholates have none.
fn acid<const L: usize>(ate: &str) -> Option<String> {
    let name = piece::<L>(&format!("{}ic", ate.strip_suffix("ate")?))?;
    if L == JA {
        // Numbers before words that aren't written by sound: "二酢酸".
        for a in ["酢酸", "ギ酸", "安息香酸"] {
            for (kana, n) in [("ジ", "二"), ("トリ", "三"), ("テトラ", "四")] {
                if name.strip_suffix(a) == Some(kana) {
                    return Some(format!("{n}{a}"));
                }
            }
        }
    }
    Some(name)
}

/// "iron(III)" → "鉄(III)".
fn cation<const L: usize>(w: &str) -> Option<String> {
    let (name, state) = w.find('(').map_or((w, ""), |k| w.split_at(k));
    let bare = if state.chars().all(|c| "()0IVX".contains(c)) { find::<L>("elements", name).map(|e| format!("{e}{state}")) } else { None };
    // (A complex too: "テトラアンミン銅(II)".)
    bare.or_else(|| complex::<L>(w).filter(|_| w.ends_with(')') && !w[..w.rfind('(').unwrap_or(0)].ends_with("ate")))
}

/// The negative part of a salt, and whether it comes first as an acid does ("酢酸ナトリウム") or
/// last as in English ("ナトリウムエタノラート").
fn anion<const L: usize>(words: &[&str]) -> Option<(String, bool)> {
    let (hydrogen, word) = match words {
        [w] => ("", *w),
        ["hydrogen", w] => (["水素", "수소"][L], *w),
        ["dihydrogen", w] => (["二水素", "이수소"][L], *w),
        _ => return None,
    };
    if let Some(a) = find::<L>("anions", word) {
        return Some((format!("{a}{hydrogen}"), true));
    }
    // By sound, after the metal: "ナトリウムメトキシド", "소듐 메톡사이드".
    if hydrogen.is_empty() && ["methoxide", "ethoxide", "propoxide", "butoxide", "tert-butoxide", "phenoxide"].contains(&word) {
        return Some((piece::<L>(word)?, false));
    }
    if !hydrogen.is_empty() || !word.trim_end_matches(|c: char| "()0IV".contains(c)).ends_with("ate") {
        return None;
    }
    if let Some(c) = complex::<L>(word) {
        return Some((c, true));
    }
    acid::<L>(word).map(|a| (a, true)).or_else(|| Some((piece::<L>(word)?, false)))
}

/// What stands between two words written by sound in the English order. Japanese marks it only
/// where a locant follows: "ナトリウムエタノラート", "カリウム=2-メチルプロパン-2-オラート".
fn linked<const L: usize>(second: &str) -> &'static str {
    match L {
        KO => " ",
        _ if second.starts_with(|c: char| c.is_ascii()) => "=",
        _ => "",
    }
}

/// The English multipliers and the numbers used before words that aren't written by sound.
const NUMBERS: &[(&str, [&str; 2])] = &[
    ("mono", ["一", "일"]), ("mon", ["一", "일"]), ("di", ["二", "이"]), ("tri", ["三", "삼"]), ("tetra", ["四", "사"]), ("penta", ["五", "오"]), ("hexa", ["六", "육"]),
    ("hepta", ["七", "칠"]), ("octa", ["八", "팔"]), ("nona", ["九", "구"]), ("deca", ["十", "십"]), ("undeca", ["十一", "십일"]), ("dodeca", ["十二", "십이"]),
];

/// "pentahydrate" → "五水和物", "오수화물".
fn hydrate<const L: usize>(w: &str) -> Option<String> {
    let n = w.strip_suffix("hydrate")?;
    let m = if n.is_empty() { "" } else { NUMBERS.iter().find(|m| m.0 == n)?.1[L] };
    Some(format!("{m}{}", ["水和物", "수화물"][L]))
}

/// Salts, oxides and other compounds named by two classes: "塩化鉄(III)", "황산 구리(II) 오수화물",
/// "五酸化二窒素".
fn salt<const L: usize>(words: &[&str]) -> Option<String> {
    let space = ["", " "][L];
    if let [rest @ .., last] = words {
        if let (Some(h), true) = (hydrate::<L>(last), rest.len() > 1) {
            return Some(format!("{}{space}{h}", salt::<L>(rest)?));
        }
    }
    // An organic cation, one word ending in "-ium", as a metal: "テトラフルオロホウ酸 1-メチルピリジン-1-イウム".
    if let [c, rest @ ..] = words {
        if c.ends_with("ium") && !rest.is_empty() && cation::<L>(c).is_none() {
            let cat = piece::<L>(c)?;
            let (a, first) = anion::<L>(rest)?;
            return Some(if first { format!("{a}{space}{cat}") } else { format!("{cat}{}{a}", linked::<L>(&a)) });
        }
    }
    let k = words.iter().take_while(|w| cation::<L>(w).is_some()).count();
    // "hydrogen" is an element, and also part of "hydrogen carbonate".
    let k = if k > 1 && words[k - 1] == "hydrogen" { k - 1 } else { k };
    if k > 0 && k < words.len() {
        let cations = words[..k].iter().map(|w| cation::<L>(w)).collect::<Option<Vec<_>>>()?.join(space);
        if let Some((a, first)) = anion::<L>(&words[k..]) {
            return Some(if first { format!("{a}{space}{cations}") } else { format!("{cations}{}{a}", linked::<L>(&a)) });
        }
    }
    // "dinitrogen pentaoxide", "carbon disulfide".
    let [a, b] = words else { return None };
    let split = |w: &str, ok: &dyn Fn(&str) -> Option<String>| -> Option<String> {
        if let Some(x) = ok(w) {
            return Some(x);
        }
        NUMBERS.iter().find_map(|(en, n)| Some(format!("{}{}", n[L], ok(w.strip_prefix(en)?)?)))
    };
    let positive = split(a, &|w| cation::<L>(w))?;
    let negative = split(b, &|w| if w.ends_with("ide") { find::<L>("anions", w).map(str::to_string) } else { None })?;
    Some(format!("{negative}{space}{positive}"))
}

/// Complexes: "テトラアンミン銅(II)". A negative one is named as an acid, with the number after the
/// metal: "ヘキサシアニド鉄(II)酸".
fn complex<const L: usize>(name: &str) -> Option<String> {
    // The oxidation or charge number at the end, if there is one.
    let (body, number) = match name.strip_suffix(')').and_then(|n| n.rfind('(')) {
        Some(k) if name[k + 1..name.len() - 1].chars().all(|c| "0IV−+123456789".contains(c)) => name.split_at(k),
        _ => (name, ""),
    };
    for z in (1..crate::elements::ELEMENTS.len()).filter(|z| crate::complex::is_metal(*z as u8)) {
        for anionic in [false, true] {
            let Some(ligands) = body.strip_suffix(crate::complex::metal_word(z as u8, anionic).as_str()).filter(|l| !l.is_empty()) else { continue };
            let Some(metal) = find::<L>("elements", &crate::complex::metal_word(z as u8, false)) else { continue };
            if let Some(l) = piece::<L>(ligands) {
                return Some(format!("{l}{metal}{number}{}", if anionic { ["酸", "산"][L] } else { "" }));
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
        let a = whole::<L>(a)?;
        let or = ["または", " 또는 "][L];
        let Some(rest) = b.strip_prefix("one of its isomers") else { return Some(format!("{a}{or}{}", whole::<L>(b)?)) };
        let isomer = ["その異性体のいずれか", "그 이성질체 중 하나"][L];
        if rest.is_empty() {
            return Some(format!("{a}{or}{isomer}"));
        }
        let (count, formula) = rest.strip_prefix(" (")?.strip_suffix(')')?.split_once(" alkanes are ")?;
        return Some(match L {
            JA => format!("{a}{or}{isomer}({formula}のアルカンは{count}種類)"),
            _ => format!("{a}{or}{isomer}(화학식이 {formula}인 알케인은 {count}가지)"),
        });
    }
    let words: Vec<&str> = name.split(' ').collect();
    // Sulfonic anhydrides and diacyl peroxides: "…スルホン酸無水物", "過酸化ジベンゾイル".
    if let Some(acid) = name.strip_suffix(" anhydride") {
        // A mixed anhydride is named in English alone for now ("acetic benzoic anhydride").
        if acid.contains(' ') {
            return None;
        }
        let a = whole::<L>(&format!("{acid} acid"))?;
        return Some(format!("{a}{}", ["無水物", " 무수물"][L]));
    }
    if let Some(head) = name.strip_suffix(" peroxide").filter(|h| !h.contains(' ')) {
        return Some(format!("{}{}", ["過酸化", "과산화 "][L], piece::<L>(head)?));
    }
    // An anion of the table on its own: its acid's word as an ion ("ヘキサフルオロリン酸イオン").
    if let Some(a) = find::<L>("anions", name) {
        return Some(format!("{a}{}", ["イオン", " 이온"][L]));
    }
    match words[..] {
        // An ending that belongs before "acid" doesn't stand alone.
        [w] if w.ends_with("ic") => None,
        [w] => ion::<L>(w).or_else(|| complex::<L>(w)).or_else(|| piece::<L>(w)),
        [w, "acid"] if w.ends_with("ic") => piece::<L>(w),
        [_, "acid"] => None,
        _ => salt::<L>(&words).or_else(|| class::<L>(&words)),
    }
}

/// An acid's ion on its own: "ブタン酸イオン", "뷰탄산 이온". With a positive charge in the same
/// molecule it isn't an ion, and the name is written by sound.
fn ion<const L: usize>(w: &str) -> Option<String> {
    let a = if w.ends_with("ate") && !w.contains("ium") { acid::<L>(w) } else { complex::<L>(w).filter(|c| c.ends_with(['酸', '산'])) }?;
    Some(format!("{a}{}", ["イオン", " 이온"][L]))
}

/// Esters and other names of two organic parts: "3-メチルブタン酸エチル", "염화 아세틸",
/// "トリフェニルホスフィンオキシド".
fn class<const L: usize>(words: &[&str]) -> Option<String> {
    let [a, b] = *words else { return None };
    let first = piece::<L>(a)?;
    let space = ["", " "][L];
    if b == "oxide" {
        return Some(format!("{first}{space}{}", ["オキシド", "옥사이드"][L]));
    }
    if b == "sulfide" {
        return Some(format!("{first}{space}{}", ["スルフィド", "설파이드"][L]));
    }
    if b == "selenide" {
        return Some(format!("{first}{space}{}", ["セレニド", "셀레나이드"][L]));
    }
    // "bis(propan-2-yl) …phosphonate" too, and one group for two acids: "二酢酸メチレン".
    let two_acids = a.ends_with("ylene") && b.ends_with("ate") && ["di", "bis("].iter().any(|m| b.starts_with(m));
    if !a.trim_end_matches([')', ']', '}']).ends_with("yl") && !two_acids {
        return None;
    }
    // "硝酸エチル", "亜硝酸エチル": the acid's word is an anion of the table.
    if matches!(b, "nitrate" | "nitrite") {
        return Some(format!("{}{space}{first}", find::<L>("anions", b)?));
    }
    if b.ends_with("ate") {
        return Some(format!("{}{space}{first}", acid::<L>(b)?));
    }
    // Acid halides with two or more halide groups: "二塩化ブタンジオイル", "ベンゼン-1,4-
    // ジカルボニル=ジクロリド", "이염화 뷰테인다이오일".
    let acyl = ["oyl", "carbonyl", "sulfonyl"].iter().any(|e| a.ends_with(e));
    let (k, b) = match ["di", "tri", "tetra"].iter().position(|m| acyl && b.strip_prefix(m).is_some_and(|x| matches!(x, "fluoride" | "chloride" | "bromide" | "iodide"))) {
        Some(k) => (Some(k), &b[["di", "tri", "tetra"][k].len()..]),
        None => (None, b),
    };
    let (sound, number) = match k {
        Some(k) => (["ジ", "トリ", "テトラ"][k], [["二", "三", "四"], ["이", "삼", "사"]][L][k]),
        None => ("", ""),
    };
    // "塩化アセチル", but "3-メチルブタノイル=クロリド".
    let by_sound = match b {
        "fluoride" => "フルオリド",
        "chloride" => "クロリド",
        "bromide" => "ブロミド",
        "iodide" => "ヨージド",
        "cyanide" => "シアニド",
        "azide" => "アジド",
        _ => return None,
    };
    if L == JA && first.contains(|c: char| c.is_ascii()) {
        return Some(format!("{first}={sound}{by_sound}"));
    }
    Some(format!("{number}{}{space}{first}", find::<L>("anions", b)?))
}

#[cfg(test)]
#[path = "localname_asia_tests.rs"]
mod tests;
