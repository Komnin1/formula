//! The language of the user interface.
//!
//! The code holds the English texts, marked so they can be collected into one list for
//! translators, `lang/formula.pot`. A translation is a .po file made from that list; a text it
//! doesn't have is shown in English. See `lang/README.md`.
//!
//! Marking a text:
//! - `tr("Open")`: a text shown as it is.
//! - `trc("status", "Cut")`: the same, where one English word needs several translations; the
//!   first part tells them apart.
//! - `trf!("Opened {}", name)`: a text with values in it, written as for `format!`.
//! - `trn!(n, "{} atom", "{} atoms", n)`: a text that depends on a number.
//! - `txt!("Solid Bond")`: a text in a table; `tr` is called where the table is shown.
//!
//! What Formula writes into files, reports and drawings stays English. So do compound names,
//! unless the user chooses them in the language of the interface (see `localname`).

use std::collections::HashMap;
use std::fmt::Display;
use std::path::PathBuf;
use std::sync::{Mutex, RwLock};

/// The translations built into the program: language code, the language's own name, .po file.
/// Adding one line here (and the file) adds a language.
pub const LANGUAGES: &[(&str, &str, &str)] = &[
    ("de", "Deutsch", include_str!("../lang/de.po")),
    ("es", "Español", include_str!("../lang/es.po")),
    ("fr", "Français", include_str!("../lang/fr.po")),
    ("pt-BR", "Português (Brasil)", include_str!("../lang/pt-BR.po")),
    ("ru", "Русский", include_str!("../lang/ru.po")),
    ("zh-CN", "简体中文", include_str!("../lang/zh-CN.po")),
    ("ja", "日本語", include_str!("../lang/ja.po")),
    ("ko", "한국어", include_str!("../lang/ko.po")),
];

/// The translations that a native speaker has checked. Formula warns before it switches to any
/// other.
pub const CHECKED: &[&str] = &["ru"];

pub const ENGLISH: &str = "en";

/// The code of the test language, which shows every translated text in brackets with accents:
/// plain English on the screen is then a text that was missed.
const TEST: &str = "test";

/// Mark a text in a table for the list of texts; it is translated where it is shown.
#[macro_export]
macro_rules! txt {
    ($s:literal) => {
        $s
    };
}

/// `format!` with a translated text. The English is checked when Formula is compiled.
#[macro_export]
macro_rules! trf {
    ($s:literal $(, $a:expr)* $(,)?) => {
        match $crate::lang::find($s) {
            None => format!($s $(, $a)*),
            Some(t) => $crate::lang::fill($s, t, &[$(&$a as &dyn std::fmt::Display),*]),
        }
    };
}

/// `format!` with a translated text that depends on the number `n`.
#[macro_export]
macro_rules! trn {
    ($n:expr, $one:literal, $many:literal $(, $a:expr)* $(,)?) => {{
        let n = $n as u64;
        match $crate::lang::find_plural($one, n) {
            None if n == 1 => format!($one $(, $a)*),
            None => format!($many $(, $a)*),
            Some(t) => $crate::lang::fill($many, t, &[$(&$a as &dyn std::fmt::Display),*]),
        }
    }};
}

/// The translations of one language: English text (after its context, if any) to the
/// translation, or the translations for each kind of number.
pub struct Catalog {
    code: String,
    texts: HashMap<String, Vec<String>>,
    /// The test language makes its texts up as they are asked for.
    made_up: Option<Mutex<HashMap<String, &'static str>>>,
}

/// The language in use; None is English. Catalogues are kept for the life of the program, so
/// translated texts can be handed out freely.
static CURRENT: RwLock<Option<&'static Catalog>> = RwLock::new(None);

/// Between context and text in a key, as gettext does it.
const CONTEXT_END: char = '\u{4}';

/// The code of the language in use.
pub fn code() -> String {
    CURRENT.read().unwrap().map_or(ENGLISH.to_string(), |c| c.code.clone())
}

pub fn tr(s: &str) -> &str {
    find(s).unwrap_or(s)
}

pub fn trc<'a>(context: &str, s: &'a str) -> &'a str {
    let Some(c) = *CURRENT.read().unwrap() else { return s };
    c.get(&format!("{context}{CONTEXT_END}{s}"), 0).unwrap_or(s)
}

pub fn find(s: &str) -> Option<&'static str> {
    (*CURRENT.read().unwrap())?.get(s, 0)
}

pub fn find_plural(one: &str, n: u64) -> Option<&'static str> {
    let c = (*CURRENT.read().unwrap())?;
    c.get(one, plural_form(&c.code, n))
}

impl Catalog {
    fn get(&'static self, key: &str, form: usize) -> Option<&'static str> {
        if let Some(made) = &self.made_up {
            let mut made = made.lock().unwrap();
            if let Some(t) = made.get(key) {
                return Some(t);
            }
            let text = key.rsplit(CONTEXT_END).next().unwrap_or(key);
            let t: &'static str = Box::leak(accented(text).into_boxed_str());
            made.insert(key.to_string(), t);
            return Some(t);
        }
        self.texts.get(key)?.get(form).map(|s| s.as_str())
    }
}

/// "Open {}" → "[Öpèñ {}]". Spaces at the ends stay outside.
fn accented(s: &str) -> String {
    let core = s.trim();
    let mut out = String::from("[");
    let mut in_hole = false;
    for c in core.chars() {
        match c {
            '{' => in_hole = true,
            '}' => in_hole = false,
            _ => {}
        }
        out.push(if in_hole {
            c
        } else {
            match c {
                'a' => 'å',
                'e' => 'è',
                'i' => 'ï',
                'o' => 'ö',
                'u' => 'ü',
                'n' => 'ñ',
                'A' => 'Å',
                'E' => 'É',
                'O' => 'Ö',
                _ => c,
            }
        });
    }
    out.push(']');
    s.replacen(core, &out, 1)
}

/// The values to fill in: for each `{}`, `{2}` or `{:.1}` its place in the text, the value it
/// names (counted from 0) and its decimals. Other braces are ordinary text.
fn holes(s: &str) -> Vec<(std::ops::Range<usize>, usize, Option<usize>)> {
    let mut out = Vec::new();
    let mut next = 0;
    let mut from = 0;
    while let Some(a) = s[from..].find('{').map(|k| k + from) {
        from = a + 1;
        let Some(b) = s[a..].find('}').map(|k| k + a) else { break };
        let (which, spec) = s[a + 1..b].split_once(':').unwrap_or((&s[a + 1..b], ""));
        let decimals = spec.strip_prefix('.').and_then(|d| d.parse().ok());
        if !spec.is_empty() && decimals.is_none() {
            continue;
        }
        let k = if which.is_empty() {
            next += 1;
            next - 1
        } else {
            match which.parse::<usize>() {
                Ok(k) if k > 0 => k - 1,
                _ => continue,
            }
        };
        out.push((a..b + 1, k, decimals));
        from = b + 1;
    }
    out
}

/// Put the values into a translated text. `{}` takes the next value, `{2}` the second one, so a
/// translation can change their order. The decimals are those of the English text.
pub fn fill(english: &str, text: &str, values: &[&dyn Display]) -> String {
    let decimals: HashMap<usize, Option<usize>> = holes(english).into_iter().map(|(_, k, d)| (k, d)).collect();
    let mut out = String::new();
    let mut at = 0;
    for (range, k, _) in holes(text) {
        out.push_str(&text[at..range.start]);
        at = range.end;
        if let Some(v) = values.get(k) {
            out.push_str(&match decimals.get(&k).copied().flatten() {
                Some(d) => format!("{:.*}", d, v),
                None => v.to_string(),
            });
        }
    }
    out.push_str(&text[at..]);
    out
}

/// Which translation a number takes (the order is gettext's, the one Poedit shows).
fn plural_form(code: &str, n: u64) -> usize {
    let (n10, n100) = (n % 10, n % 100);
    match base(code) {
        "ja" | "ko" | "zh" | "vi" | "th" | "id" => 0,
        "fr" => (n > 1) as usize,
        "pt" if code.eq_ignore_ascii_case("pt-BR") => (n > 1) as usize,
        "ru" | "uk" | "be" | "sr" | "hr" | "bs" => match () {
            _ if n10 == 1 && n100 != 11 => 0,
            _ if (2..=4).contains(&n10) && !(12..=14).contains(&n100) => 1,
            _ => 2,
        },
        "pl" => match () {
            _ if n == 1 => 0,
            _ if (2..=4).contains(&n10) && !(12..=14).contains(&n100) => 1,
            _ => 2,
        },
        "cs" | "sk" => match n {
            1 => 0,
            2..=4 => 1,
            _ => 2,
        },
        _ => (n != 1) as usize,
    }
}

/// How many translations a text that depends on a number needs.
fn plural_forms(code: &str) -> usize {
    (0..200).map(|n| plural_form(code, n)).max().unwrap_or(0) + 1
}

/// "de-AT" → "de".
fn base(code: &str) -> &str {
    code.split(['-', '_', '.']).next().unwrap_or(code)
}

/// One text of a .po or .pot file.
#[derive(Default, Clone, Debug, PartialEq)]
pub struct Entry {
    pub context: Option<String>,
    pub id: String,
    pub plural: Option<String>,
    /// The translations; empty ones are not translated yet.
    pub texts: Vec<String>,
    /// Marked by the translator's program as a guess to look at; not used.
    pub fuzzy: bool,
}

impl Entry {
    fn key(&self) -> String {
        match &self.context {
            Some(c) => format!("{c}{CONTEXT_END}{}", self.id),
            None => self.id.clone(),
        }
    }

    /// What is wrong with the translation, if anything.
    fn problem(&self, code: &str) -> Option<String> {
        if self.texts.iter().all(|t| t.is_empty()) {
            return None;
        }
        let needed = if self.plural.is_some() { plural_forms(code) } else { 1 };
        if self.texts.len() != needed || self.texts.iter().any(|t| t.is_empty()) {
            return Some(format!("needs {needed} translation(s)"));
        }
        let known = holes(self.plural.as_ref().unwrap_or(&self.id)).len();
        if self.texts.iter().flat_map(|t| holes(t)).any(|(_, k, _)| k >= known) {
            return Some(format!("has more {{}} than the {known} in the English text"));
        }
        None
    }
}

/// Read a .po file.
pub fn read_po(po: &str) -> Vec<Entry> {
    #[derive(Clone, Copy)]
    enum At {
        Context,
        Id,
        Plural,
        Text(usize),
    }
    let mut out: Vec<Entry> = Vec::new();
    let mut e = Entry::default();
    let mut at = At::Id;
    let mut begun = false;
    let mut fuzzy = false;
    for line in po.lines().map(str::trim) {
        if line.starts_with('#') {
            fuzzy |= line.starts_with("#,") && line.contains("fuzzy");
            continue;
        }
        let Some(quote) = line.find('"') else { continue };
        let word = line[..quote].trim();
        // A new entry starts at its context, or at its text if it has none.
        if word == "msgctxt" || (word == "msgid" && !(begun && matches!(at, At::Context))) {
            if begun {
                out.push(std::mem::take(&mut e));
            }
            begun = true;
            e.fuzzy = std::mem::take(&mut fuzzy);
        }
        match word {
            "msgctxt" => at = At::Context,
            "msgid" => at = At::Id,
            "msgid_plural" => at = At::Plural,
            "" => {}
            w => match w.strip_prefix("msgstr") {
                Some(k) => at = At::Text(k.trim_matches(['[', ']']).parse().unwrap_or(0)),
                None => continue,
            },
        }
        let text = unescape(line[quote + 1..].strip_suffix('"').unwrap_or(&line[quote + 1..]));
        match at {
            At::Context => e.context.get_or_insert_default().push_str(&text),
            At::Id => e.id.push_str(&text),
            At::Plural => e.plural.get_or_insert_default().push_str(&text),
            At::Text(k) => {
                if e.texts.len() <= k {
                    e.texts.resize(k + 1, String::new());
                }
                e.texts[k].push_str(&text);
            }
        }
    }
    if begun {
        out.push(e);
    }
    out
}

fn unescape(s: &str) -> String {
    let mut out = String::new();
    let mut ch = s.chars();
    while let Some(c) = ch.next() {
        out.push(match c {
            '\\' => match ch.next() {
                Some('n') => '\n',
                Some('t') => '\t',
                Some(c) => c,
                None => '\\',
            },
            c => c,
        });
    }
    out
}

/// The translations of a .po file, and the problems of those left out.
fn catalog(code: &str, po: &str) -> (Catalog, Vec<String>) {
    let mut texts = HashMap::new();
    let mut problems = Vec::new();
    for e in read_po(po) {
        if e.id.is_empty() || e.fuzzy || e.texts.iter().all(|t| t.is_empty()) {
            continue;
        }
        match e.problem(code) {
            Some(p) => problems.push(format!("“{}” {p}", e.id)),
            None => {
                texts.insert(e.key(), e.texts);
            }
        }
    }
    (Catalog { code: code.to_string(), texts, made_up: None }, problems)
}

/// The built-in language that fits a code such as "de-AT" best.
fn built_in(code: &str) -> Option<&'static (&'static str, &'static str, &'static str)> {
    let same = |a: &str, b: &str| a.replace('_', "-").eq_ignore_ascii_case(&b.replace('_', "-"));
    LANGUAGES.iter().find(|l| same(l.0, code)).or_else(|| LANGUAGES.iter().find(|l| same(base(l.0), base(code))))
}

/// Whether the computer has the characters of a language. Without them its texts would be
/// rows of boxes, so it isn't offered.
pub fn can_show(code: &str) -> bool {
    !matches!(base(code), "ja" | "ko" | "zh") || font_file(code).is_some()
}

/// A font of the computer for Chinese, Japanese or Korean: the file and the face in it.
pub fn font_file(code: &str) -> Option<(PathBuf, u32)> {
    static FOUND: Mutex<Option<HashMap<String, Option<(PathBuf, u32)>>>> = Mutex::new(None);
    let mut found = FOUND.lock().unwrap();
    found.get_or_insert_default().entry(base(code).to_string()).or_insert_with_key(|c| find_font(c)).clone()
}

fn find_font(language: &str) -> Option<(PathBuf, u32)> {
    let (mac, win): (&[&str], &[&str]) = match language {
        "ja" => (&["ヒラギノ角ゴシック W3.ttc"], &["YuGothR.ttc", "meiryo.ttc", "msgothic.ttc"]),
        "ko" => (&["AppleSDGothicNeo.ttc"], &["malgun.ttf", "gulim.ttc"]),
        "zh" => (&["Hiragino Sans GB.ttc", "STHeiti Light.ttc"], &["msyh.ttc", "simsun.ttc"]),
        _ => return None,
    };
    let (folder, names) = if cfg!(target_os = "macos") {
        (PathBuf::from("/System/Library/Fonts"), mac)
    } else if cfg!(windows) {
        (PathBuf::from(std::env::var("WINDIR").unwrap_or_else(|_| "C:\\Windows".into())).join("Fonts"), win)
    } else {
        // Linux: whatever is installed, as fontconfig lists it.
        let language = if language == "zh" { "zh-cn" } else { language };
        let list = std::process::Command::new("fc-list").args(["-f", "%{file}|%{index}|%{family}|%{style}\n", &format!(":lang={language}")]).output().ok()?;
        return best_font(&String::from_utf8_lossy(&list.stdout), language);
    };
    names.iter().map(|f| folder.join(f)).find(|f| f.exists()).map(|f| (f, 0))
}

/// The best of fontconfig's fonts for a language: upright and of normal weight, sans-serif,
/// and drawn for that language rather than only having its characters.
fn best_font(list: &str, language: &str) -> Option<(PathBuf, u32)> {
    let own = match language {
        "ja" => " JP",
        "ko" => " KR",
        _ => " SC",
    };
    list.lines()
        .filter_map(|line| {
            let mut parts = line.split('|');
            let (file, index, family, style) = (parts.next()?, parts.next()?.parse::<u32>().ok()?, parts.next()?, parts.next()?);
            let outline = [".ttf", ".otf", ".ttc"].iter().any(|e| file.to_lowercase().ends_with(e));
            let regular = style.split(',').any(|s| ["Regular", "Normal", "Book", "Medium"].contains(&s));
            let points = 4 * regular as u32 + 2 * family.contains(own) as u32 + family.contains("Sans") as u32;
            // The upper half of the index is a named style of a variable font.
            outline.then(|| (points, PathBuf::from(file), index & 0xffff))
        })
        // Of equals the first by name, so that it is the same one every time.
        .max_by(|a, b| a.0.cmp(&b.0).then_with(|| (&b.1, b.2).cmp(&(&a.1, a.2))))
        .map(|(_, file, index)| (file, index))
}

/// Show the interface in this language: a language code, the path of a .po file being worked
/// on, or "test". None, or a language Formula doesn't have, is English.
pub fn choose(wanted: Option<&str>) {
    let wanted = wanted.map(str::to_string);
    let found = wanted.and_then(|w| {
        if w == TEST {
            return Some(Catalog { code: w, texts: HashMap::new(), made_up: Some(Mutex::new(HashMap::new())) });
        }
        if w.ends_with(".po") {
            let path = std::path::Path::new(&w);
            let code = path.file_stem()?.to_string_lossy().to_string();
            let po = std::fs::read_to_string(path).map_err(|e| eprintln!("could not read {w}: {e}")).ok()?;
            let (c, problems) = catalog(&code, &po);
            for p in problems {
                eprintln!("{w}: {p}");
            }
            return Some(c);
        }
        built_in(&w).filter(|l| can_show(l.0)).map(|l| catalog(l.0, l.2).0)
    });
    *CURRENT.write().unwrap() = found.map(|c| &*Box::leak(Box::new(c)));
}

#[cfg(test)]
#[path = "lang_tests.rs"]
mod lang_tests;
