//! Checks of the texts for translators: the list is complete and up to date, no text of the
//! interface was left out, and the translations fit their English texts.

use super::*;
use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};

#[derive(Debug, PartialEq, Clone)]
enum Token {
    Word(String),
    Text(String),
    Sign(char),
}
use Token::*;

/// Rust source cut into words, string literals and signs; comments and spaces are dropped.
fn tokens(src: &str) -> Vec<Token> {
    let ch: Vec<char> = src.chars().collect();
    let at = |i: usize| ch.get(i).copied().unwrap_or('\0');
    let mut out = Vec::new();
    let mut i = 0;
    while i < ch.len() {
        let c = ch[i];
        if c == '/' && at(i + 1) == '/' {
            while i < ch.len() && ch[i] != '\n' {
                i += 1;
            }
        } else if c == '/' && at(i + 1) == '*' {
            while i < ch.len() && !(ch[i] == '*' && at(i + 1) == '/') {
                i += 1;
            }
            i += 2;
        } else if c.is_alphanumeric() || c == '_' {
            let from = i;
            while i < ch.len() && (ch[i].is_alphanumeric() || ch[i] == '_') {
                i += 1;
            }
            let word: String = ch[from..i].iter().collect();
            let hashes = ch[i..].iter().take_while(|c| **c == '#').count();
            if matches!(word.as_str(), "r" | "br") && at(i + hashes) == '"' {
                // A raw string: up to the quote with as many # after it.
                let mut k = i + hashes + 1;
                let start = k;
                while k < ch.len() && !(ch[k] == '"' && (1..=hashes).all(|h| at(k + h) == '#')) {
                    k += 1;
                }
                out.push(Text(ch[start..k].iter().collect()));
                i = k + hashes + 1;
            } else {
                out.push(Word(word));
            }
        } else if c == '\'' {
            // A character ('x', '\n', '\u{4}') or a lifetime ('a).
            if at(i + 1) == '\\' {
                i += 3;
                while i < ch.len() && ch[i] != '\'' {
                    i += 1;
                }
                i += 1;
            } else if at(i + 2) == '\'' {
                i += 3;
            } else {
                i += 1;
            }
        } else if c == '"' {
            let mut t = String::new();
            i += 1;
            while i < ch.len() && ch[i] != '"' {
                if ch[i] != '\\' {
                    t.push(ch[i]);
                    i += 1;
                    continue;
                }
                i += 2;
                match at(i - 1) {
                    'n' => t.push('\n'),
                    't' => t.push('\t'),
                    'u' => {
                        let end = i + ch[i..].iter().position(|c| *c == '}').unwrap();
                        let hex: String = ch[i + 1..end].iter().collect();
                        t.extend(u32::from_str_radix(&hex, 16).ok().and_then(char::from_u32));
                        i = end + 1;
                    }
                    // The text goes on after the spaces of the next line.
                    '\n' => {
                        while at(i).is_whitespace() {
                            i += 1;
                        }
                    }
                    c => t.push(c),
                }
            }
            i += 1;
            out.push(Text(t));
        } else {
            if !c.is_whitespace() {
                out.push(Sign(c));
            }
            i += 1;
        }
    }
    out
}

fn sources() -> Vec<(String, Vec<Token>)> {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("src");
    let mut files: Vec<PathBuf> = ["", "app"].iter().flat_map(|d| std::fs::read_dir(root.join(d)).unwrap()).map(|e| e.unwrap().path()).collect();
    files.retain(|f| f.extension().is_some_and(|e| e == "rs"));
    files.sort();
    files
        .into_iter()
        .map(|f| (f.strip_prefix(&root).unwrap().to_string_lossy().replace('\\', "/"), tokens(&std::fs::read_to_string(&f).unwrap())))
        .filter(|(name, _)| !matches!(name.as_str(), "lang.rs" | "lang_tests.rs" | "tests.rs" | "tests_windows.rs"))
        .collect()
}

/// Every marked text, with the files it is in.
fn marked() -> BTreeMap<(String, Option<String>, Option<String>), BTreeSet<String>> {
    let mut out: BTreeMap<_, BTreeSet<String>> = BTreeMap::new();
    for (file, t) in sources() {
        let mut add = |id: &str, plural: Option<&str>, context: Option<&str>| {
            out.entry((id.to_string(), plural.map(str::to_string), context.map(str::to_string))).or_default().insert(file.clone());
        };
        for i in 0..t.len() {
            let Word(w) = &t[i] else { continue };
            let rest = &t[i + 1..];
            match (w.as_str(), rest) {
                ("tr", [Sign('('), Text(s), ..]) => add(s, None, None),
                ("trf" | "txt", [Sign('!'), Sign('('), Text(s), ..]) => add(s, None, None),
                ("el", [Sign('!'), Sign('('), Text(symbol), Sign(','), Text(s), ..]) if symbol != "*" => add(s, None, None),
                ("trc", [Sign('('), Text(c), Sign(','), Text(s), ..]) => add(s, None, Some(c)),
                ("trn", [Sign('!'), Sign('('), ..]) => {
                    let k = rest.windows(3).position(|w| matches!(w, [Text(_), Sign(','), Text(_)])).expect("two texts in trn!");
                    let (Text(one), Text(many)) = (&rest[k], &rest[k + 2]) else { unreachable!() };
                    add(one, Some(many), None);
                }
                _ => {}
            }
        }
    }
    out
}

fn quoted(s: &str) -> String {
    let q = |s: &str| format!("\"{}\"", s.replace('\\', "\\\\").replace('"', "\\\"").replace('\n', "\\n").replace('\t', "\\t"));
    if s.trim_end_matches('\n').contains('\n') {
        // One line of the file for each line of the text.
        return std::iter::once("\"\"".to_string()).chain(s.split_inclusive('\n').map(q)).collect::<Vec<_>>().join("\n");
    }
    q(s)
}

fn list() -> String {
    let mut out = String::from(
        "# The texts of Formula's user interface, for translators (see README.md in this folder).\n\
         # Written by the program's tests; don't edit this file.\n\
         msgid \"\"\nmsgstr \"\"\n\"Project-Id-Version: Formula\\n\"\n\"MIME-Version: 1.0\\n\"\n\
         \"Content-Type: text/plain; charset=UTF-8\\n\"\n\"Content-Transfer-Encoding: 8bit\\n\"\n",
    );
    for ((id, plural, context), files) in marked() {
        out += &format!("\n#: {}\n", files.into_iter().collect::<Vec<_>>().join(" "));
        if let Some(c) = context {
            out += &format!("msgctxt {}\n", quoted(&c));
        }
        out += &format!("msgid {}\n", quoted(&id));
        match plural {
            Some(p) => out += &format!("msgid_plural {}\nmsgstr[0] \"\"\nmsgstr[1] \"\"\n", quoted(&p)),
            None => out += "msgstr \"\"\n",
        }
    }
    out
}

fn list_file() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("lang").join("formula.pot")
}

/// lang/formula.pot holds exactly the marked texts. With FORMULA_WRITE_TEXTS set, writes it.
#[test]
fn the_list_of_texts_is_up_to_date() {
    let now = list();
    if std::env::var_os("FORMULA_WRITE_TEXTS").is_some() {
        std::fs::write(list_file(), &now).unwrap();
    }
    let kept = std::fs::read_to_string(list_file()).unwrap_or_default().replace("\r\n", "\n");
    assert!(kept == now, "texts were added or changed: run `FORMULA_WRITE_TEXTS=1 cargo test --release list_of_texts` and commit lang/formula.pot");
    // Read back, it gives the same texts.
    let read: BTreeSet<_> = read_po(&now).into_iter().skip(1).map(|e| (e.id, e.plural, e.context)).collect();
    assert_eq!(read, marked().into_keys().collect());
}

/// A text has one translation, so it can't be both a plain and a counted one.
#[test]
fn no_text_is_listed_twice() {
    let mut seen = BTreeSet::new();
    for (id, _, context) in marked().into_keys() {
        assert!(seen.insert((id.clone(), context)), "marked both with and without trn!: {id}");
    }
}

/// Where the bracket around token `i` opens, if it is a call's.
fn caller(t: &[Token], i: usize) -> Option<usize> {
    let mut depth = 0;
    for k in (0..i).rev() {
        match t[k] {
            Sign(')' | ']' | '}') => depth += 1,
            Sign('(') if depth == 0 => return Some(k),
            Sign('[' | '{' | ';') if depth == 0 => return None,
            Sign('(' | '[' | '{') => depth -= 1,
            _ => {}
        }
    }
    None
}

/// Texts given straight to the parts of the interface that show them are marked.
#[test]
fn no_text_of_the_interface_is_left_out() {
    /// Names, formats and examples that are the same in every language.
    const SAME: &[&str] = &["English", "SMILES", "FASTA", "ΔX:", "ΔY:"];
    const SHOWS: &[&str] = &[
        "label", "button", "small_button", "heading", "status", "on_hover_text", "on_disabled_hover_text", "hint_text", "colored_label", "selectable_label", "selectable_value",
        "radio_value", "checkbox", "selected_text", "suffix", "set_title", "with_title", "menu_button", "item", "item_tip", "check", "sub", "note", "keys", "add_filter",
    ];
    let mut missed = Vec::new();
    for (file, t) in sources().into_iter().filter(|(f, _)| f == "app.rs" || f.starts_with("app/")) {
        for i in 0..t.len() {
            let Text(s) = &t[i] else { continue };
            if matches!(t[..i], [.., Sign('=' | '!'), Sign('=')]) {
                continue;
            }
            // The call the text is given to, past a format!( around it.
            let mut open = caller(&t, i);
            if matches!(open.map(|o| &t[..o]), Some([.., Word(w), Sign('!')]) if w == "format") {
                open = caller(&t, open.unwrap() - 2);
            }
            let shown = match open.map(|o| &t[..o]) {
                Some([.., Word(kind), Sign(':'), Sign(':'), Word(new)]) if new == "new" => matches!(kind.as_str(), "RichText" | "Button" | "RadioButton" | "Checkbox" | "Window" | "CollapsingHeader" | "Label"),
                Some([.., Word(w)]) => SHOWS.contains(&w.as_str()),
                _ => false,
            };
            let words = s.split(|c: char| !c.is_alphabetic()).any(|w| w.chars().count() > 1);
            // "PNG (*.png)": the name of a format and nothing else.
            let format = s.split_once(" (*.").is_some_and(|(n, _)| n.chars().all(|c| c.is_uppercase()));
            if shown && words && !format && !SAME.contains(&s.as_str()) {
                missed.push(format!("{file}: {s}"));
            }
        }
    }
    assert!(missed.is_empty(), "not marked with tr(…) or trf!(…):\n{}", missed.join("\n"));
}

/// The built-in translations: every text fits its English one.
#[test]
fn translations_fit_their_texts() {
    let known: BTreeSet<_> = read_po(&list()).iter().map(|e| e.key()).collect();
    for (code, _, po) in LANGUAGES {
        let (_, problems) = catalog(code, po);
        assert!(problems.is_empty(), "{code}: {}", problems.join("\n"));
        let old: Vec<_> = read_po(po).into_iter().filter(|e| !known.contains(&e.key())).map(|e| e.id).collect();
        // Harmless: they go when the translation is next updated from the list.
        if !old.is_empty() {
            println!("{code}: no longer in the program: {old:?}");
        }
    }
}

/// The program is called Formula in every language.
#[test]
fn the_name_of_the_program_is_not_translated() {
    // Here it is the word: a chemical formula, or the text style for one.
    const WORD: &[&str] = &["Formula", "Formula:", "Plain / Bold / Italic / Formula text"];
    for (code, _, po) in LANGUAGES {
        let (c, _) = catalog(code, po);
        for (key, texts) in &c.texts {
            let english = key.rsplit(CONTEXT_END).next().unwrap();
            let names = english.matches("Formula").count();
            if !WORD.contains(&english) {
                assert!(texts.iter().all(|t| t.matches("Formula").count() >= names), "{code}: keep the name Formula in {english:?}: {texts:?}");
            }
        }
    }
}

#[test]
fn values_are_filled_in() {
    assert_eq!(fill("Opened {}", "{} geöffnet", &[&"a.cdx"]), "a.cdx geöffnet");
    assert_eq!(fill("{:.2} × {:.2} cm, {}", "{3}: {1} × {2} cm", &[&1.0, &2.345, &"x"]), "x: 1.00 × 2.35 cm".replace("2.35", &format!("{:.2}", 2.345)));
    // Other braces are plain text.
    assert_eq!(fill("{}", "¹⁵N{¹H} {}", &[&5]), "¹⁵N{¹H} 5");
    assert_eq!(accented(" Open {} now"), " [Öpèñ {} ñöw]");
}

#[test]
fn a_po_file_is_read() {
    let po = r#"
# A comment
msgid ""
msgstr "Language: ru\n"

#: app.rs
msgid "Open"
msgstr "Открыть"

msgctxt "verb"
msgid "Group"
msgstr "Сгруппировать"

msgid ""
"Two\n"
"lines"
msgstr ""
"Две\n"
"строки"

#: app.rs
#, fuzzy
msgid "Guess"
msgstr "Догадка"

msgid "Not yet"
msgstr ""

msgid "{} atom"
msgid_plural "{} atoms"
msgstr[0] "{} атом"
msgstr[1] "{} атома"
msgstr[2] "{} атомов"

msgid "Broken {}"
msgstr "{} {}"
"#;
    let (c, problems) = catalog("ru", po);
    assert_eq!(problems.len(), 1, "{problems:?}");
    let c: &'static Catalog = Box::leak(Box::new(c));
    assert_eq!(c.get("Open", 0), Some("Открыть"));
    assert_eq!(c.get("verb\u{4}Group", 0), Some("Сгруппировать"));
    assert_eq!(c.get("Group", 0), None);
    assert_eq!(c.get("Two\nlines", 0), Some("Две\nстроки"));
    assert_eq!((c.get("Guess", 0), c.get("Not yet", 0), c.get("Broken {}", 0)), (None, None, None));
    let count = |n| c.get("{} atom", plural_form("ru", n)).unwrap();
    assert_eq!([1, 3, 5, 11, 21, 112].map(count), ["{} атом", "{} атома", "{} атомов", "{} атомов", "{} атом", "{} атомов"]);
}

#[test]
fn a_linux_font_is_chosen() {
    let list = "/f/NotoSerifCJK-Regular.ttc|2|Noto Serif CJK SC,Noto Serif CJK SC Regular|Regular\n\
        /f/NotoSansCJK-Bold.ttc|2|Noto Sans CJK SC|Bold\n\
        /f/NotoSansCJK-Regular.ttc|0|Noto Sans CJK JP|Regular\n\
        /f/NotoSansCJK-Regular.ttc|2|Noto Sans CJK SC|Regular\n\
        /f/bitmap.pcf.gz|0|Fixed|Regular\n";
    assert_eq!(best_font(list, "zh-cn"), Some(("/f/NotoSansCJK-Regular.ttc".into(), 2)));
    assert_eq!(best_font(list, "ja"), Some(("/f/NotoSansCJK-Regular.ttc".into(), 0)));
    assert_eq!(best_font("/f/v.ttc|131073|Noto Sans CJK KR|Regular", "ko"), Some(("/f/v.ttc".into(), 1)));
    assert_eq!(best_font("", "ko"), None);
}

#[test]
fn english_is_the_default() {
    assert_eq!(code(), ENGLISH);
    for code in CHECKED {
        assert!(LANGUAGES.iter().any(|l| l.0 == *code), "{code}");
    }
    assert_eq!(built_in("pt").map(|l| l.0), Some("pt-BR"));
    assert_eq!(built_in("it").map(|l| l.0), None);
}
