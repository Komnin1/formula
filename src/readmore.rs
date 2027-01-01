//! Names a person types that the rest of the reader leaves unread, said again in words it
//! takes: two groups on benzene with one number ("4-chloronitrobenzene"), the order of CAS
//! ("2,5-pyrrolidinedione"), conjunctive names ("4-morpholineethanesulfonic acid"), the groups
//! PubChem writes without marks ("4-propan-2-ylphenol"), inverted index names ("Benzene,
//! chloro-"), Greek letters ("α,α′-dibromo-p-xylene"). The usual names of acids, rings and
//! reagents are in `readusual.rs`.
//!
//! Only for a name as it is typed (`names::read_copied`), and only where it is not read as it
//! stands: the namer, which reads its own names back, never comes here. Each rule says one
//! way of writing whose meaning is certain; a name with a group whose place it does not say
//! goes through unchanged and stays unread.

use crate::doc::Doc;

pub(crate) type Reader<'a> = &'a dyn Fn(&str) -> Option<Doc>;

/// The name read after the ways of writing of this module are put into the reader's own words.
pub(crate) fn read(name: &str, reader: Reader) -> Option<Doc> {
    read_as(name, reader).map(|x| x.0)
}

/// The same with the name as it was read in the end: it may leave open where a group stands, as
/// "nitronaphthol-1" does. No text for a compound drawn from its structure.
pub(crate) fn read_as(name: &str, reader: Reader) -> Option<(Doc, String)> {
    let start = tidy(name);
    if start.len() > 600 || !start.chars().any(|c| c.is_ascii_alphabetic()) {
        return None;
    }
    if let Some(d) = crate::readusual::drawn(&start, reader).or_else(|| crate::everyday::drawn(&start, reader)) {
        return Some((d, String::new()));
    }
    let mut seen = ways(name);
    let now = seen.last()?.clone();
    if now == name.trim() {
        return None;
    }
    if let Some(d) = reader(&now) {
        return Some((d, now));
    }
    if now != start {
        if let Some(d) = crate::readusual::drawn(&now, reader).or_else(|| crate::everyday::drawn(&now, reader)) {
            return Some((d, String::new()));
        }
    }
    // A later rule may have gone too far: "4,7-methano-1H-indene" was a name already.
    seen.pop();
    seen[1..].iter().rev().find_map(|n| reader(n).map(|d| (d, n.clone())))
}

/// The name, the same with its marks in one form, and what the rules make of it one after another.
pub(crate) fn ways(name: &str) -> Vec<String> {
    let mut now = tidy(name);
    let mut seen = vec![name.trim().to_string(), now.clone()];
    // (Every rule takes away what it looks for; the count is a stop for one that does not.)
    for _ in 0..16 {
        let Some(next) = RULES.iter().find_map(|r| r(&now)).filter(|n| !seen.contains(n)) else { break };
        seen.push(next.clone());
        now = next;
    }
    seen
}

type Rule = fn(&str) -> Option<String>;

/// The rules in the order they are tried: the whole name first, then its words.
const RULES: &[Rule] = &[
    crate::everyday::index_diester,
    inverted,
    |n| by_word(n, number_before_letter),
    number_before_ester,
    needless_prime,
    crate::readusual::whole,
    crate::oldwords::said,
    crate::readorder::number_last,
    phenylazo,
    ring_yl,
    chain_yl,
    link_places,
    link_ylidenes,
    bridge_first,
    |n| by_word(n, tert_butane),
    |n| by_word(n, alkylamine),
    crate::readusual::acids,
    dihalide,
    pinacol_ester,
    |n| by_word(n, crate::readusual::phenones),
    |n| by_word(n, crate::readusual::anilides),
    |n| by_word(n, greek_methyl),
    |n| by_word(n, crate::readorder::greek_chain),
    |n| by_word(n, crate::readusual::benzenes),
    |n| by_word(n, filled_hydride),
    |n| by_word(n, benzene_last),
    |n| by_word(n, conjunctive),
    |n| by_word(n, cas_order),
    |n| by_word(n, hydro_last),
    |n| by_word(n, phenyl_tail),
    |n| by_word(n, boronic),
    |n| by_word(n, two_phenyls),
    |n| by_word(n, crate::readusual::diamines),
    crate::readusual::mono_ester,
    crate::readusual::one_group,
    crate::readusual::usual_words,
    |n| by_word(n, crate::readusual::cinnamics),
    |n| by_word(n, crate::readusual::linked),
    |n| by_word(n, crate::readusual::rings),
    pnictogens,
    |n| by_word(n, thioureas),
    |n| by_word(n, units_of_many),
    embedded,
    chain_first,
    lettered_chain,
    first_carbon_groups,
    crate::oldphosphorus::said,
    crate::ylides::said,
    joined_hydrogen,
    |n| by_word(n, aldimine),
    |n| by_word(n, phosphonic),
    crate::oldpairs::unmarked_group,
    crate::oldpairs::numbers_in_biphenyl,
    crate::everyday::said,
];

/// The name with its marks as this module looks for them: hyphens and primes in one form,
/// "lambda5", "λ5", "lambda~5~" and "$l^{5}" as "λ⁵", "alpha-" and ".alpha.-" as "α-".
pub(crate) fn tidy(name: &str) -> String {
    let plain: String = name
        .trim()
        .chars()
        .filter(|c| !matches!(c, '\u{ad}' | '\u{200b}' | '\u{200c}' | '\u{200d}' | '\u{2060}' | '\u{feff}'))
        .map(|c| match c {
            '\u{2010}' | '\u{2011}' | '\u{2012}' | '\u{2013}' | '\u{2212}' => '-',
            '′' | '’' | '‘' | '´' | '`' | 'ʹ' | 'ʼ' => '\'',
            c if c.is_whitespace() => ' ',
            c => c,
        })
        .collect();
    let mut s = plain.replace('″', "''").replace('‴', "'''");
    while s.contains("  ") {
        s = s.replace("  ", " ");
    }
    for word in ["lambda", "Lambda", "λ", "$l"] {
        let mut from = 0;
        while let Some(k) = s[from..].find(word).map(|k| k + from) {
            from = k + word.len();
            let after = &s[from..];
            let opened = after.trim_start_matches(['^', '~', '{']);
            let digits = opened.len() - opened.trim_start_matches(|c: char| c.is_ascii_digit()).len();
            if digits == 0 || digits > 1 {
                continue;
            }
            let number = "⁰¹²³⁴⁵⁶⁷⁸⁹".chars().nth(opened.as_bytes()[0] as usize - b'0' as usize).unwrap_or('⁵');
            let rest = opened[1..].trim_start_matches(['~', '}']);
            let end = s.len() - rest.len();
            s = format!("{}λ{number}{}", &s[..k], &s[end..]);
            from = k + 'λ'.len_utf8() + number.len_utf8();
        }
    }
    const LETTERS: [(&str, char); 8] = [("alpha", 'α'), ("beta", 'β'), ("gamma", 'γ'), ("delta", 'δ'), ("epsilon", 'ε'), ("zeta", 'ζ'), ("omega", 'ω'), ("eta", 'η')];
    for (word, letter) in LETTERS {
        s = s.replace(&format!(".{word}."), &letter.to_string());
        let mut from = 0;
        while let Some(k) = s[from..].to_ascii_lowercase().find(word).map(|k| k + from) {
            from = k + word.len();
            let before = s[..k].chars().next_back();
            let after = s[from..].chars().next();
            if before.is_none_or(|c| "-,([{ ".contains(c)) && after.is_some_and(|c| "-,'".contains(c)) {
                s = format!("{}{letter}{}", &s[..k], &s[from..]);
                from = k + letter.len_utf8();
            }
        }
    }
    s
}

/// The words of a name: what stands between spaces outside all enclosing marks, "acid" with
/// the word before it.
pub(crate) fn words(name: &str) -> Vec<String> {
    let mut out: Vec<String> = Vec::new();
    let mut depth = 0i32;
    let mut word = String::new();
    for c in name.chars() {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            _ => {}
        }
        if c == ' ' && depth == 0 {
            out.push(std::mem::take(&mut word));
        } else {
            word.push(c);
        }
    }
    out.push(word);
    let mut k = 1;
    while k < out.len() {
        let bare = out[k].trim_end_matches([',', ';']);
        if bare.eq_ignore_ascii_case("acid") {
            let acid = out.remove(k);
            out[k - 1] = format!("{} {}", out[k - 1], acid.to_ascii_lowercase());
        } else {
            k += 1;
        }
    }
    out
}

/// A rule for one word, put to each word of the name in turn.
/// The hydrogen of an acid salt or of a half ester written together with the ion's name:
/// "potassium hydrogenphthalate", "ethyl hydrogenmalonate", "methyl hydrogensulfate".
fn joined_hydrogen(name: &str) -> Option<String> {
    let mut ws = words(name);
    let k = ws.iter().position(|w| {
        let low = w.to_ascii_lowercase();
        let ion = ["hydrogen", "dihydrogen", "trihydrogen"].iter().find_map(|h| low.strip_prefix(h));
        ion.is_some_and(|i| i.starts_with(|c: char| c.is_ascii_lowercase() || "([{".contains(c) || c.is_ascii_digit()) && ["ate", "ite", "sulfide", "selenide"].iter().any(|e| i.ends_with(e)))
    })?;
    let at = ws[k].to_ascii_lowercase().find("hydrogen")? + "hydrogen".len();
    ws[k].insert(at, ' ');
    Some(ws.join(" "))
}

/// Imines named after their aldehydes: "N-phenylbenzaldimine", "N-(diphenylphosphinoyl)-4-
/// nitrobenzaldimine", "N-benzylsalicylaldimine", "N-methylformaldimine".
fn aldimine(name: &str) -> Option<String> {
    let low = name.to_ascii_lowercase();
    let head = low.strip_suffix("aldimine")?;
    let (stem, parent) = [("benz", "phenyl"), ("salicyl", "2-hydroxyphenyl"), ("form", "methanimine"), ("acet", "ethan-1-imine")].into_iter().find(|s| head.ends_with(s.0))?;
    let head = &name[..head.len() - stem.len()];
    // The group on the nitrogen atom, then those of the ring.
    let (on_n, ring) = match head.strip_prefix("N-") {
        None => (None, head),
        Some(r) if r.starts_with(['(', '[', '{']) => {
            let end = crate::readwords::level_end(r, 1) + 1;
            (r.get(..end).map(str::to_string), r.get(end..)?.trim_start_matches('-'))
        }
        Some(r) if r.starts_with(|c: char| c.is_ascii_digit()) => (Some(format!("({})", r.trim_end_matches('-'))), ""),
        Some(r) => {
            let digit = r.char_indices().find(|(i, c)| c.is_ascii_digit() && r[..*i].ends_with('-')).map_or(r.len(), |x| x.0);
            (Some(format!("({})", r[..digit].trim_end_matches('-'))), &r[digit..])
        }
    };
    if on_n.as_deref() == Some("()") {
        return None;
    }
    let front = on_n.map_or(String::new(), |g| format!("N-{g}"));
    if parent.ends_with("imine") {
        return ring.is_empty().then(|| if front.is_empty() { parent.to_string() } else { format!("{front}{parent}") });
    }
    let dash = if front.is_empty() { "" } else { "-" };
    let join = if ring.is_empty() || !parent.starts_with('2') || ring.ends_with('-') { "" } else { "-" };
    Some(format!("{front}{dash}1-({ring}{join}{parent})methanimine"))
}

pub(crate) fn by_word(name: &str, rule: Rule) -> Option<String> {
    let ws = words(name);
    for (k, w) in ws.iter().enumerate() {
        // (The descriptors in front of a word are none of the rule's business.)
        let (lead, bare) = descriptors(w);
        if let Some(new) = rule(bare).filter(|n| n != bare) {
            let mut all = ws.clone();
            all[k] = format!("{lead}{new}");
            return Some(all.join(" "));
        }
    }
    None
}

/// The stereodescriptors a word begins with, with their hyphen, and the rest: "(2E)-", "cis-".
pub(crate) fn descriptors(w: &str) -> (&str, &str) {
    let mut at = 0;
    loop {
        let rest = &w[at..];
        let low = rest.to_ascii_lowercase();
        if let Some(p) = ["cis-", "trans-", "rac-", "rel-", "dl-", "d,l-"].iter().find(|p| low.starts_with(**p)) {
            at += p.len();
            continue;
        }
        if let Some(inner) = rest.strip_prefix('(') {
            if let Some(end) = inner.find(")-") {
                let item = |t: &str| matches!(t, "+" | "-" | "±" | "RS" | "rs" | "DL") || crate::cip::split_item(t.trim_end_matches('*')).is_some();
                if inner[..end].split(',').all(item) {
                    at += end + 3;
                    continue;
                }
            }
        }
        return (&w[..at], rest);
    }
}

/// Prefixes that stand together: their locants, and the group with its multiplying prefix.
#[derive(Clone, Debug)]
pub(crate) struct Part {
    pub at: Vec<String>,
    pub group: String,
}

/// Whether a text is a locant: "4", "3a", "2'", "N", "N'", "α".
pub(crate) fn is_locant(t: &str) -> bool {
    let t = t.trim_end_matches('\'');
    let mut cs = t.chars();
    let Some(first) = cs.next() else { return false };
    let rest = cs.as_str();
    if "αβγδεζωNOS".contains(first) {
        return rest.is_empty() || first == 'N' && rest.chars().all(|c| c.is_ascii_digit());
    }
    first.is_ascii_digit() && {
        let tail = rest.trim_start_matches(|c: char| c.is_ascii_digit());
        // ("2h" of a name in small letters is a hydrogen atom.)
        tail.is_empty() || tail.len() == 1 && tail.starts_with(|c: char| ('a'..='g').contains(&c))
    }
}

/// The locants a text begins with, and what follows their hyphen: "2,4-dichloro".
pub(crate) fn lead(s: &str) -> Option<(Vec<String>, &str)> {
    let (list, rest) = s.split_once('-')?;
    let at: Vec<String> = list.split(',').map(str::to_string).collect();
    (at.iter().all(|l| is_locant(l)) && !rest.is_empty()).then_some((at, rest))
}

/// A run of prefixes taken apart: "4-chloro-2,6-dimethyl" → 4 chloro, 2,6 dimethyl. A prefix
/// without a locant has none here.
pub(crate) fn parts(s: &str) -> Option<Vec<Part>> {
    let mut out = Vec::new();
    let mut rest = s.strip_suffix('-').unwrap_or(s);
    while !rest.is_empty() {
        let (at, text) = lead(rest).unwrap_or((Vec::new(), rest));
        let mut depth = 0i32;
        let end = text
            .char_indices()
            .find_map(|(i, c)| {
                match c {
                    '(' | '[' | '{' => depth += 1,
                    ')' | ']' | '}' => depth -= 1,
                    '-' if depth == 0 && lead(&text[i + 1..]).is_some() => return Some(i),
                    _ => {}
                }
                None
            })
            .unwrap_or(text.len());
        if depth < 0 || text[..end].is_empty() {
            return None;
        }
        out.push(Part { at, group: text[..end].to_string() });
        rest = text[end..].strip_prefix('-').unwrap_or(&text[end..]);
    }
    Some(out)
}

/// The prefixes written one after another again.
pub(crate) fn joined(list: &[Part]) -> String {
    list.iter().map(|p| if p.at.is_empty() { p.group.clone() } else { format!("{}-{}", p.at.join(","), p.group) }).collect::<Vec<_>>().join("-")
}

const TIMES: [(&str, &str); 7] = [("", ""), ("", ""), ("di", "bis"), ("tri", "tris"), ("tetra", "tetrakis"), ("penta", "pentakis"), ("hexa", "hexakis")];

/// The group of a prefix without its multiplying prefix, where that agrees with the number of
/// its locants: "dimethyl" at two places is "methyl".
pub(crate) fn single(p: &Part) -> Option<String> {
    let n = p.at.len().max(1);
    if n == 1 {
        return Some(p.group.clone());
    }
    let (few, many) = TIMES.get(n)?;
    if let Some(g) = p.group.strip_prefix(many).filter(|g| g.starts_with(['(', '[', '{'])) {
        return Some(g.to_string());
    }
    p.group.strip_prefix(few).map(|g| g.trim_start_matches('-').to_string()).filter(|g| !g.is_empty())
}

/// Groups whose name is one word with one meaning, whatever stands beside it.
pub(crate) const SIMPLE: &[&str] = &[
    "fluoro", "chloro", "bromo", "iodo", "astato", "nitro", "nitroso", "cyano", "azido", "amino", "hydroxy", "mercapto", "sulfanyl", "formyl", "acetyl", "carboxy", "sulfo", "methyl", "ethyl",
    "propyl", "isopropyl", "butyl", "isobutyl", "sec-butyl", "tert-butyl", "t-butyl", "n-propyl", "n-butyl", "pentyl", "n-pentyl", "hexyl", "n-hexyl", "heptyl", "octyl", "n-octyl", "nonyl",
    "decyl", "dodecyl", "cyclopropyl", "cyclopentyl", "cyclohexyl", "phenyl", "benzyl", "vinyl", "ethenyl", "ethynyl", "allyl", "methoxy", "ethoxy", "propoxy", "isopropoxy", "butoxy",
    "tert-butoxy", "phenoxy", "benzyloxy", "acetoxy", "acetamido", "benzamido", "benzoyl", "carbamoyl", "sulfamoyl", "isocyanato", "isothiocyanato", "boronato", "borono", "phosphono",
    "neopentyl", "isopentyl", "morpholino", "piperidino", "anilino",
];

/// The same where the word needs marks of its own inside a name.
const COMPOUND: &[&str] = &[
    "trifluoromethyl", "trifluoromethoxy", "trifluoromethylthio", "difluoromethyl", "difluoromethoxy", "trichloromethyl", "dimethylamino", "diethylamino", "methylamino", "ethylamino",
    "methylthio", "ethylthio", "methylsulfanyl", "methylsulfonyl", "methanesulfonyl", "trimethylsilyl", "bromomethyl", "chloromethyl", "fluoromethyl", "iodomethyl", "hydroxymethyl",
    "aminomethyl", "cyanomethyl", "methoxymethyl", "methoxycarbonyl", "ethoxycarbonyl", "tert-butoxycarbonyl", "pentafluorosulfanyl", "diphenylamino", "propan-2-yl", "pentafluoroethyl",
];

/// The group of a prefix as a name takes it, where it is one certain group and its multiplying
/// prefix agrees with its places: "trifluoromethyl" in marks, "2,4-dichloro" as it stands.
pub(crate) fn certain(p: &Part) -> Option<Part> {
    let low = p.group.to_ascii_lowercase();
    let whole = |g: &str| {
        let open = g.chars().next().is_some_and(|c| "([{".contains(c));
        open && crate::readwords::level_end(g, 1) + 1 == g.len()
    };
    if p.at.len() == 1 {
        if COMPOUND.contains(&low.as_str()) {
            return Some(Part { at: p.at.clone(), group: format!("({low})") });
        }
        return (SIMPLE.contains(&low.as_str()) || whole(&low)).then(|| p.clone());
    }
    let one = single(p)?.to_ascii_lowercase();
    if whole(&one) || SIMPLE.contains(&one.as_str()) {
        return Some(p.clone());
    }
    COMPOUND.contains(&one.as_str()).then(|| Part { at: p.at.clone(), group: format!("{}({one})", TIMES[p.at.len()].1) })
}

/// A number of a benzene ring.
fn ring_place(l: &str) -> bool {
    matches!(l, "1" | "2" | "3" | "4" | "5" | "6")
}

/// "o-", "m-", "p-" and the longer words before the only group of a benzene ring as its number.
/// Not where the letter belongs to the name of the parent ("p-xylene", "o-toluidine").
pub(crate) fn numbered_letter(w: &str) -> Option<String> {
    let low = w.to_ascii_lowercase();
    let (letter, rest) = [("ortho-", 2), ("meta-", 3), ("para-", 4), ("o-", 2), ("m-", 3), ("p-", 4)].into_iter().find_map(|(p, n)| low.strip_prefix(p).map(|_| (n, &w[p.len()..])))?;
    const OWN: &[&str] = &[
        "xyl", "tolu", "tolyl", "cres", "anis", "phenet", "phenylene", "cymen", "coumar", "terphen", "benzoquinon", "quinon", "dinitro", "dichloro", "dibromo", "difluoro", "diiodo", "dimethoxy",
        "bis", "dihydroxy", "diamino", "dimethylbenz", "di-", "menth", "carboran", "divinyl", "diethyl", "dicyano", "thiocres", "nitroanis",
    ];
    // (A second place in the name: the letter may say either.)
    let numbered = rest.chars().any(|c| c.is_ascii_digit());
    (!OWN.iter().any(|o| low[low.len() - rest.len()..].starts_with(o)) && !numbered).then(|| format!("{letter}-{rest}"))
}

/// "4-N-ethyl-2-N-methyl-1,3,5-triazine-2,4-diamine": the number of the amine before the letter of
/// its nitrogen atom, "N4-ethyl-N2-methyl…". Only where the name ends in groups with such an atom
/// and has the number there, unlike "4-N-methylaminobenzoic acid".
fn number_before_letter(w: &str) -> Option<String> {
    const ENDS: [&str; 10] = ["amine", "triamine", "amide", "thioamide", "imidamide", "hydrazide", "imine", "aminium", "sulfonamide", "amidine"];
    if !ENDS.iter().any(|e| w.ends_with(e)) {
        return None;
    }
    // The numbers of the last suffix: "…-2,4-diamine".
    let cut = w.rfind(|c: char| c.is_ascii_digit())?;
    let list = w[..=cut].rsplit(|c: char| !c.is_ascii_digit() && !matches!(c, ',' | '\'' | '′')).next()?;
    let places: Vec<&str> = list.split(',').collect();
    let mut out = String::new();
    let mut rest = w;
    let mut changed = false;
    while !rest.is_empty() {
        let at_start = out.is_empty() || out.ends_with(['-', ',', '(', '[', '{']);
        let digits: String = rest.chars().take_while(char::is_ascii_digit).collect();
        let found = (at_start && !digits.is_empty()).then(|| rest[digits.len()..].strip_prefix("-N")).flatten().and_then(|r| {
            let after = r.trim_start_matches(['\'', '′', '″', '‴']);
            (after.starts_with(['-', ',']) && places.contains(&digits.as_str())).then(|| (&r[..r.len() - after.len()], after))
        });
        match found {
            Some((primes, after)) => {
                out.push_str(&format!("N{primes}{digits}"));
                rest = after;
                changed = true;
            }
            None => {
                let n = if digits.is_empty() { rest.chars().next()?.len_utf8() } else { digits.len() };
                out.push_str(&rest[..n]);
                rest = &rest[n..];
            }
        }
    }
    changed.then_some(out)
}

/// "N1,N′4-dihydroxybenzene-1,4-dicarboximidic acid", also with raised numbers: a prime that tells
/// nothing, since each of the two groups has one nitrogen atom and a number of its own.
fn needless_prime(name: &str) -> Option<String> {
    let low = name.to_lowercase();
    let one = ["amine", "amide", "imidic acid", "imidothioic acid"].iter().any(|e| low.ends_with(e)) && !["imidamide", "hydrazonamide"].iter().any(|e| low.ends_with(e));
    if !one || !name.contains(['\'', '′']) {
        return None;
    }
    let cut = name.rfind(|c: char| c.is_ascii_digit())?;
    let list = name[..=cut].rsplit(|c: char| !c.is_ascii_digit() && c != ',').next()?;
    let places: Vec<&str> = list.split(',').collect();
    if places.len() < 2 || (1..places.len()).any(|i| places[..i].contains(&places[i])) {
        return None;
    }
    let mut out = name.to_string();
    for p in places {
        for at in [p.to_string(), p.parse::<u16>().map(crate::elements::superscript_number).unwrap_or_default()] {
            for prime in ['\'', '′'] {
                for end in [',', '-'] {
                    out = out.replace(&format!("N{prime}{at}{end}"), &format!("N{at}{end}"));
                }
            }
        }
    }
    (out != name).then_some(out)
}

/// "3-O-methyl 5-O-propan-2-yl …pyridine-3,5-dicarboxylate": the number of the acid group before
/// the letter of its ester's atom. Oxygen needs no letter ("3-methyl 5-(propan-2-yl)"), sulfur
/// stands before its number ("S1-methyl").
fn number_before_ester(name: &str) -> Option<String> {
    let ws = words(name);
    let (acid, groups) = ws.split_last()?;
    if groups.is_empty() || !["ate", "ate)", "ite"].iter().any(|e| acid.ends_with(e)) {
        return None;
    }
    let mut changed = false;
    let mut out: Vec<String> = Vec::new();
    for w in groups {
        // The places, "1-O" or "1-O,4-O", and the group after them.
        let mut rest: &str = w;
        let mut at: Vec<(String, &str)> = Vec::new();
        loop {
            let digits: String = rest.chars().take_while(char::is_ascii_digit).collect();
            let Some(r) = rest[digits.len()..].strip_prefix('-').filter(|_| !digits.is_empty()) else { break };
            let Some(el) = ["O", "Se", "S", "Te"].into_iter().find(|e| r.strip_prefix(*e).is_some_and(|t| t.starts_with(['-', ',']))) else { break };
            at.push((digits, el));
            rest = &r[el.len() + 1..];
            if r[el.len()..].starts_with('-') {
                break;
            }
        }
        if at.is_empty() || rest.is_empty() {
            out.push(w.to_string());
            continue;
        }
        changed = true;
        let places: Vec<String> = at.iter().map(|(n, el)| if *el == "O" { n.clone() } else { format!("{el}{n}") }).collect();
        let group = if rest.starts_with(|c: char| c.is_ascii_digit()) { format!("({rest})") } else { rest.to_string() };
        out.push(format!("{}-{group}", places.join(",")));
    }
    out.push(acid.to_string());
    changed.then(|| out.join(" "))
}

/// "1,3-dichlorotetrabutyldistannoxane": the last groups of a disiloxane or a disilane have no
/// numbers because they fill all the places that are left.
fn filled_hydride(w: &str) -> Option<String> {
    const HYDRIDES: [(&str, &[usize]); 8] = [
        ("disiloxane", &[1, 1, 1, 3, 3, 3]), ("digermoxane", &[1, 1, 1, 3, 3, 3]), ("distannoxane", &[1, 1, 1, 3, 3, 3]), ("disilane", &[1, 1, 1, 2, 2, 2]), ("digermane", &[1, 1, 1, 2, 2, 2]), ("distannane", &[1, 1, 1, 2, 2, 2]),
        ("trisiloxane", &[1, 1, 1, 3, 3, 5, 5, 5]), ("trisilane", &[1, 1, 1, 2, 2, 3, 3, 3]),
    ];
    let low = w.to_ascii_lowercase();
    let (hydride, places) = HYDRIDES.iter().find(|h| low.ends_with(h.0))?;
    let mut ps = parts(low.strip_suffix(hydride)?)?;
    let last = ps.pop()?;
    let numbers = |p: &Part| p.at.iter().map(|l| l.parse().ok()).collect::<Option<Vec<usize>>>();
    let mut free = places.to_vec();
    for l in ps.iter().chain([&last]).map(numbers).collect::<Option<Vec<_>>>()?.concat() {
        let k = free.iter().position(|f| *f == l)?;
        free.remove(k);
    }
    let times = crate::rules::MULT.get(free.len()).filter(|t| t.len() > 1)?;
    let (own, rest) = SIMPLE.iter().find_map(|g| last.group.strip_suffix(g)?.strip_suffix(times).map(|h| (h.trim_end_matches('-'), *g)))?;
    if last.at.is_empty() || own.is_empty() || single(&Part { at: last.at.clone(), group: own.to_string() }).is_none_or(|g| !SIMPLE.contains(&g.as_str())) {
        return None;
    }
    let at: Vec<String> = free.iter().map(|f| f.to_string()).collect();
    ps.push(Part { at: last.at, group: own.to_string() });
    ps.push(Part { at, group: format!("{times}{rest}") });
    Some(format!("{}{hydride}", joined(&ps)))
}

/// Two groups on benzene of which only the first has a number: the last one is at 1.
/// "4-chloronitrobenzene" → "1-nitro-4-chlorobenzene", "2,4-dinitrofluorobenzene",
/// "p-bromoiodobenzene". Only where the last group is one that nothing can stand on: in
/// "2-chloroethylbenzene" the chlorine atom is on the ethyl group.
fn benzene_last(w: &str) -> Option<String> {
    let lettered = numbered_letter(w);
    let w = lettered.as_deref().unwrap_or(w);
    let low = w.to_ascii_lowercase();
    let head = low.strip_suffix("benzene")?;
    const LAST: &[&str] = &[
        "(trifluoromethyl)", "(trifluoromethoxy)", "trifluoromethyl", "trifluoromethoxy", "isothiocyanato", "isocyanato", "nitroso", "nitro", "cyano", "azido", "fluoro", "chloro", "bromo", "iodo", "astato",
    ];
    let mut ps = parts(head)?;
    let last = ps.last()?.clone();
    // ("4-methylthiocyanobenzene": a thiocyanate as well as a nitrile.)
    if last.at.is_empty() || last.group.ends_with("thiocyano") || last.group.ends_with("selenocyano") {
        return None;
    }
    // "4-bromoethylbenzene", "4-bromo-tert-butylbenzene": the number is too high for the chain.
    const CHAINS: &[(&str, usize)] = &[("tert-butyl", 2), ("isopropyl", 2), ("propyl", 3), ("ethyl", 2), ("butyl", 4), ("ethoxy", 2), ("propoxy", 3), ("cyclopropyl", 3)];
    let high = |n: usize| ps.len() == 1 && ps[0].at.len() == 1 && ps[0].at[0].parse::<usize>().is_ok_and(|l| l > n);
    let one = LAST.iter().find(|l| last.group.ends_with(**l) && last.group.len() > l.len()).or_else(|| {
        let (c, _) = CHAINS.iter().find(|c| last.group.ends_with(c.0) && last.group.len() > c.0.len() && high(c.1))?;
        ["fluoro", "chloro", "bromo", "iodo", "nitro"].contains(&last.group[..last.group.len() - c.len()].trim_end_matches('-')).then_some(c)
    })?;
    let k = ps.len() - 1;
    ps[k].group = last.group[..last.group.len() - one.len()].trim_end_matches('-').to_string();
    let places: Vec<&String> = ps.iter().flat_map(|p| p.at.iter()).collect();
    let apart = (0..places.len()).all(|i| !places[..i].contains(&places[i]));
    if !apart || ps.iter().any(|p| p.at.is_empty()) || !places.iter().all(|l| ring_place(l) && *l != "1") {
        return None;
    }
    let ps: Vec<Part> = ps.iter().map(certain).collect::<Option<_>>()?;
    let one = if one.starts_with("trifluoro") { format!("({one})") } else { one.to_string() };
    Some(format!("1-{one}-{}benzene", joined(&ps)))
}

/// Ring and chain names as CAS writes them before a suffix, without a final "e"; the name the
/// reader takes; whether it ends in "e"; whether one group can stand on it at one kind of place
/// only.
const STEMS: &[(&str, &str, bool, bool)] = &[
    ("benzen", "benzen", true, true),
    ("naphthalen", "naphthalen", true, false),
    ("anthracen", "anthracen", true, false),
    ("phenanthren", "phenanthren", true, false),
    ("pyren", "pyren", true, false),
    ("fluoren", "9H-fluoren", true, false),
    ("9h-fluoren", "9H-fluoren", true, false),
    ("inden", "1H-inden", true, false),
    ("1h-inden", "1H-inden", true, false),
    ("biphenyl", "1,1'-biphenyl", false, false),
    ("cyclopropan", "cyclopropan", true, true),
    ("cyclobutan", "cyclobutan", true, true),
    ("cyclopentan", "cyclopentan", true, true),
    ("cyclohexan", "cyclohexan", true, true),
    ("cycloheptan", "cycloheptan", true, true),
    ("cyclooctan", "cyclooctan", true, true),
    ("cyclododecan", "cyclododecan", true, true),
    ("pyridin", "pyridin", true, false),
    ("pyrimidin", "pyrimidin", true, false),
    ("pyrazin", "pyrazin", true, true),
    ("pyridazin", "pyridazin", true, false),
    ("1h-pyrrol", "1H-pyrrol", true, false),
    ("pyrrol", "1H-pyrrol", true, false),
    ("pyrrolidin", "pyrrolidin", true, false),
    ("piperidin", "piperidin", true, false),
    ("piperazin", "piperazin", true, false),
    ("morpholin", "morpholin", true, false),
    ("thiomorpholin", "thiomorpholin", true, false),
    ("1h-imidazol", "1H-imidazol", true, false),
    ("imidazol", "1H-imidazol", true, false),
    ("imidazolidin", "imidazolidin", true, false),
    ("1h-pyrazol", "1H-pyrazol", true, false),
    ("pyrazol", "1H-pyrazol", true, false),
    ("pyrazolidin", "pyrazolidin", true, false),
    ("oxazol", "1,3-oxazol", true, false),
    ("isoxazol", "1,2-oxazol", true, false),
    ("thiazol", "1,3-thiazol", true, false),
    ("isothiazol", "1,2-thiazol", true, false),
    ("oxazolidin", "1,3-oxazolidin", true, false),
    ("isoxazolidin", "1,2-oxazolidin", true, false),
    ("thiazolidin", "1,3-thiazolidin", true, false),
    ("furan", "furan", false, false),
    ("thiophen", "thiophen", true, false),
    ("selenophen", "selenophen", true, false),
    ("quinolin", "quinolin", true, false),
    ("isoquinolin", "isoquinolin", true, false),
    ("quinoxalin", "quinoxalin", true, false),
    ("quinazolin", "quinazolin", true, false),
    ("cinnolin", "cinnolin", true, false),
    ("phthalazin", "phthalazin", true, false),
    ("1h-indol", "1H-indol", true, false),
    ("indol", "1H-indol", true, false),
    ("1h-indazol", "1H-indazol", true, false),
    ("1h-benzimidazol", "1H-benzimidazol", true, false),
    ("benzimidazol", "1H-benzimidazol", true, false),
    ("benzoxazol", "1,3-benzoxazol", true, false),
    ("benzothiazol", "1,3-benzothiazol", true, false),
    ("benzofuran", "1-benzofuran", false, false),
    ("isobenzofuran", "2-benzofuran", false, false),
    ("9h-carbazol", "9H-carbazol", true, false),
    ("carbazol", "9H-carbazol", true, false),
    ("acridin", "acridin", true, false),
    ("azetidin", "azetidin", true, false),
    ("aziridin", "aziridin", true, false),
    ("oxetan", "oxetan", true, false),
    ("oxiran", "oxiran", true, true),
    ("tricyclo[3.3.1.1³,⁷]decan", "tricyclo[3.3.1.1³,⁷]decan", true, false),
    ("adamantan", "adamantan", true, false),
    ("bicyclo[2.2.1]heptan", "bicyclo[2.2.1]heptan", true, false),
    ("1,4-dioxan", "1,4-dioxan", true, true),
    ("1,3-dioxolan", "1,3-dioxolan", true, false),
    ("1,3-dioxan", "1,3-dioxan", true, false),
    ("1,3-benzodioxol", "1,3-benzodioxol", true, false),
    ("1h-1,2,4-triazol", "1H-1,2,4-triazol", true, false),
    ("1h-1,2,3-triazol", "1H-1,2,3-triazol", true, false),
    ("1h-tetrazol", "1H-tetrazol", true, false),
];

/// Chains in the same place.
const CHAINS: &[&str] = &[
    "methan", "ethan", "propan", "butan", "pentan", "hexan", "heptan", "octan", "nonan", "decan", "undecan", "dodecan", "tridecan", "tetradecan", "pentadecan", "hexadecan", "heptadecan",
    "octadecan", "eicosan", "ethen", "propen", "buten",
];

/// The ring a text begins with: the length of its name there, the longest one that fits.
fn ring_at(low: &str) -> Option<(usize, &'static (&'static str, &'static str, bool, bool))> {
    STEMS.iter().filter(|s| low.starts_with(s.0)).max_by_key(|s| s.0.len()).map(|s| (s.0.len() + usize::from(s.2 && low[s.0.len()..].starts_with('e')), s))
}

/// Suffixes with the number of places they take: what CAS writes, what the reader takes.
const SUFFIXES: &[(&str, usize, &str)] = &[
    ("ol", 1, "ol"),
    ("diol", 2, "diol"),
    ("triol", 3, "triol"),
    ("tetrol", 4, "tetrol"),
    ("one", 1, "one"),
    ("dione", 2, "dione"),
    ("trione", 3, "trione"),
    ("thione", 1, "thione"),
    ("dithione", 2, "dithione"),
    ("imine", 1, "imine"),
    ("amine", 1, "amine"),
    ("diamine", 2, "diamine"),
    ("triamine", 3, "triamine"),
    ("tetramine", 4, "tetramine"),
    ("thiol", 1, "thiol"),
    ("dithiol", 2, "dithiol"),
    ("carboxylic acid", 1, "carboxylic acid"),
    ("dicarboxylic acid", 2, "dicarboxylic acid"),
    ("tricarboxylic acid", 3, "tricarboxylic acid"),
    ("tetracarboxylic acid", 4, "tetracarboxylic acid"),
    ("carboxylate", 1, "carboxylate"),
    ("dicarboxylate", 2, "dicarboxylate"),
    ("tricarboxylate", 3, "tricarboxylate"),
    ("tetracarboxylate", 4, "tetracarboxylate"),
    ("carboxamide", 1, "carboxamide"),
    ("dicarboxamide", 2, "dicarboxamide"),
    ("tricarboxamide", 3, "tricarboxamide"),
    ("carboxaldehyde", 1, "carbaldehyde"),
    ("dicarboxaldehyde", 2, "dicarbaldehyde"),
    ("tricarboxaldehyde", 3, "tricarbaldehyde"),
    ("carbaldehyde", 1, "carbaldehyde"),
    ("dicarbaldehyde", 2, "dicarbaldehyde"),
    ("carbonitrile", 1, "carbonitrile"),
    ("dicarbonitrile", 2, "dicarbonitrile"),
    ("tetracarbonitrile", 4, "tetracarbonitrile"),
    ("carbonyl", 1, "carbonyl"),
    ("dicarbonyl", 2, "dicarbonyl"),
    ("tricarbonyl", 3, "tricarbonyl"),
    ("carbohydrazide", 1, "carbohydrazide"),
    ("dicarbohydrazide", 2, "dicarbohydrazide"),
    ("carbothioamide", 1, "carbothioamide"),
    ("carboximidamide", 1, "carboximidamide"),
    ("sulfonic acid", 1, "sulfonic acid"),
    ("disulfonic acid", 2, "disulfonic acid"),
    ("trisulfonic acid", 3, "trisulfonic acid"),
    ("sulfonate", 1, "sulfonate"),
    ("disulfonate", 2, "disulfonate"),
    ("sulfonamide", 1, "sulfonamide"),
    ("disulfonamide", 2, "disulfonamide"),
    ("sulfonyl", 1, "sulfonyl"),
    ("disulfonyl", 2, "disulfonyl"),
    ("sulfinic acid", 1, "sulfinic acid"),
    ("diyl", 2, "diyl"),
    ("triyl", 3, "triyl"),
];

/// The hyphen between the prefixes before a parent and the parent: none before a letter, one
/// before a number. A descriptor, "(2E)-", keeps its own.
pub(crate) fn set_before(head: &str, parent: &str) -> String {
    let bare = head.strip_suffix('-').unwrap_or(head);
    if bare.is_empty() {
        return parent.to_string();
    }
    let described = !descriptors(&format!("{bare}-x")).0.is_empty() && descriptors(&format!("{bare}-x")).1 == "x";
    if described || parent.starts_with(|c: char| c.is_ascii_digit()) || bare.ends_with('H') && bare[..bare.len() - 1].ends_with(|c: char| c.is_ascii_digit()) {
        format!("{bare}-{parent}")
    } else {
        format!("{bare}{parent}")
    }
}

/// Where a word may begin inside a name: at its start and after a hyphen or an opening mark.
fn starts(low: &str) -> impl Iterator<Item = usize> + '_ {
    low.char_indices().filter(|(i, _)| *i == 0 || matches!(low.as_bytes()[i - 1], b'-' | b'(' | b'[' | b'{')).map(|x| x.0)
}

/// The numbers of the suffix in front of the parent, as CAS and the rules before 1993 have
/// them: "2,5-pyrrolidinedione" → "pyrrolidine-2,5-dione", "4-methyl-1,2-benzenediol",
/// "2,4(1H,3H)-pyrimidinedione" → "pyrimidine-2,4(1H,3H)-dione".
fn cas_order(w: &str) -> Option<String> {
    let low = w.to_ascii_lowercase();
    for i in starts(&low) {
        let t = &low[i..];
        let digits = t.len() - t.trim_start_matches(|c: char| c.is_ascii_digit() || matches!(c, ',' | '\'')).len();
        if digits == 0 || t[..digits].ends_with(',') || t.starts_with([',', '\'']) || t[..digits].contains('\'') && !t[digits..].starts_with("-biphenyl") {
            continue;
        }
        let list = &t[..digits];
        // The hydrogen the suffix makes room for: "2(1H)", "2,4(1H,3H)".
        let mut k = digits;
        if t[k..].starts_with('(') {
            let Some(e) = t[k..].find(')') else { continue };
            let inner = &t[k + 1..k + e];
            if !inner.split(',').all(|h| h.strip_suffix('h').is_some_and(|n| !n.is_empty() && n.chars().all(|c| c.is_ascii_digit()))) {
                continue;
            }
            k += e + 1;
        }
        let Some(body) = t[k..].strip_prefix('-') else { continue };
        let places = format!("{list}{}", t[digits..k].replace('h', "H"));
        let count = list.split(',').count();
        let mut found: Option<(String, &str)> = None;
        // "2-butenedioic acid", "2,4-hexadienedioic acid" (before the chains "buten", "hexen").
        if let Some(new) = unsaturated_diacid(list, body) {
            return Some(set_before(&w[..i], &new));
        }
        if let Some((_, stem)) = ring_at(body) {
            let rest = &body[stem.0.len()..];
            found = Some((stem.1.to_string(), rest));
            if stem.2 && rest.starts_with('e') {
                found = Some((format!("{}e", stem.1), &rest[1..]));
            }
        } else if let Some(c) = CHAINS.iter().filter(|c| body.starts_with(**c)).max_by_key(|c| c.len()) {
            let rest = &body[c.len()..];
            found = Some(match rest.strip_prefix('e') {
                Some(r) => (format!("{c}e"), r),
                None => (c.to_string(), rest),
            });
        }
        let Some((parent, rest)) = found else { continue };
        let Some(sfx) = SUFFIXES.iter().find(|s| s.0 == rest && s.1 == count) else { continue };
        // "naphthalenol", "pyridinamine", but "benzenediol": the "e" before a consonant only
        // ("furan" and "biphenyl" have none).
        let vowel = sfx.0.starts_with(['a', 'o', 'i']);
        let without = parent == "1,1'-biphenyl" || parent.ends_with("furan");
        if !without && vowel == parent.ends_with('e') {
            continue;
        }
        if parent == "1,1'-biphenyl" {
            return Some(set_before(&w[..i], &format!("[{parent}]-{places}-{}", sfx.2)));
        }
        return Some(set_before(&w[..i], &format!("{parent}-{places}-{}", sfx.2)));
    }
    None
}

/// "4-(4-nitrophenylazo)phenol" → "4-[(4-nitrophenyl)diazenyl]phenol", "4-phenylazoaniline",
/// "1-(2-pyridylazo)-2-naphthol" (P-68.3.1.3.2.1): an arylazo group, from the mark or hyphen
/// before it.
fn phenylazo(name: &str) -> Option<String> {
    let low = name.to_ascii_lowercase();
    for (k, _) in low.match_indices("azo") {
        let (before, after) = (&low[..k], &low[k + 3..]);
        let ended = after.is_empty() || after.starts_with([')', ']', '}']) || ["phenol", "aniline", "benzoic", "benzene", "naphthol", "naphthalene", "toluene", "resorcinol"].iter().any(|w| after.starts_with(w));
        let aryl = ["phenyl", "tolyl", "naphthyl", "pyridyl", "pyridinyl", "thiazolyl", "yl)", "yl]", "yl}"].iter().any(|e| before.ends_with(e));
        if !ended || !aryl {
            continue;
        }
        // From the mark that is still open, or the hyphen after the place of the group.
        let mut depth = 0i32;
        let start = before.char_indices().rev().find_map(|(i, c)| {
            match c {
                ')' | ']' | '}' => depth += 1,
                '(' | '[' | '{' if depth == 0 => return Some(i + 1),
                '(' | '[' | '{' => depth -= 1,
                _ => {}
            }
            None
        });
        let start = match start {
            Some(i) => i,
            None if matches!(before, "p-phenyl" | "m-phenyl" | "o-phenyl") => 2,
            None if before.ends_with("phenyl") || before.ends_with([')', ']', '}']) => {
                let (at, rest) = lead(before)?;
                if at.len() != 1 || !(rest == "phenyl" || rest.starts_with(['(', '[', '{']) && crate::readwords::level_end(rest, 1) + 1 == rest.len()) {
                    continue;
                }
                before.len() - rest.len()
            }
            None => continue,
        };
        let group = &name[start..k];
        let one = group.starts_with(['(', '[', '{']) && crate::readwords::level_end(group, 1) + 1 == group.len();
        let group = if one || group.chars().all(|c| c.is_ascii_alphabetic()) { group.to_string() } else { format!("({group})") };
        let marked = start > 0 && matches!(low.as_bytes()[start - 1], b'(' | b'[' | b'{');
        return Some(if marked && after.starts_with([')', ']', '}']) { format!("{}{group}diazenyl{}", &name[..start], &name[k + 3..]) } else { format!("{}({group}diazenyl){}", &name[..start], &name[k + 3..]) });
    }
    None
}

/// "(1,2-ethanediyl)" → "(ethane-1,2-diyl)", "2,5-furandiyl" → "furan-2,5-diyl", "2,2-dimethyl-
/// 1,3-propanediyl" → "2,2-dimethylpropane-1,3-diyl": links with their numbers in the order of
/// CAS, put after the stem.
fn link_places(name: &str) -> Option<String> {
    for (word, n) in [("diyl", 2usize), ("triyl", 3), ("tetrayl", 4)] {
        for (k, _) in name.match_indices(word) {
            if name[..k].ends_with(|c: char| !c.is_ascii_lowercase()) {
                continue;
            }
            let stem = &name[name[..k].trim_end_matches(|c: char| c.is_ascii_lowercase()).len()..k];
            let from = k - stem.len();
            let Some(head) = name[..from].strip_suffix('-') else { continue };
            let at = &head[head.trim_end_matches(|c: char| c.is_ascii_digit() || c == ',' || c == '\'').len()..];
            // ("diyl" is also the end of "tetradiyl…", never of a stem of one or two letters.)
            if stem.len() < 4 || at.split(',').count() != n || !at.split(',').all(|l| l.starts_with(|c: char| c.is_ascii_digit()) && is_locant(l)) {
                continue;
            }
            let front = &head[..head.len() - at.len()];
            // A prefix before the numbers is joined to the stem; the numbers of the units
            // ("N,N'-1,2-ethanediylbis") are not.
            let units = front.strip_suffix('-').is_some_and(|f| f.ends_with(|c: char| c == '\'' || c.is_ascii_digit() || c == 'N'));
            let made = format!("{stem}-{at}-{word}");
            let rest = &name[k + word.len()..];
            return Some(match front.strip_suffix('-') {
                Some(_) if units => format!("{front}({made}){rest}"),
                Some(f) => format!("{f}{made}{rest}"),
                None => format!("{front}{made}{rest}"),
            });
        }
    }
    None
}

/// The unit that stands two or three times at the end, its numbers in the order of CAS:
/// "4,4'-(ethane-1,2-diyl)bis[2,6-piperazinedione]" → "…bis[piperazine-2,6-dione]".
fn units_of_many(w: &str) -> Option<String> {
    let inner = w.strip_suffix([')', ']', '}'])?;
    let open = ["bis", "tris"].iter().flat_map(|m| ["(", "[", "{"].map(|b| format!("{m}{b}"))).filter_map(|m| w.rfind(&m).map(|k| k + m.len())).max()?;
    // (The marks that close the word are the unit's.)
    if crate::readwords::level_end(&w[open - 1..], 1) + open != w.len() {
        return None;
    }
    cas_order(&inner[open..]).filter(|n| n != &inner[open..]).map(|n| format!("{}{n}{}", &w[..open], &w[inner.len()..]))
}

/// "(2,2,2-trichloroethylidene)bis" → "(2,2,2-trichloroethane-1,1-diyl)bis", "(1-phenylethyl-
/// idene)bis", "(dichloroethenylidene)bis", "methylidynetris" → "methanetriyltris": one carbon
/// atom that holds two or three like parents.
fn link_ylidenes(name: &str) -> Option<String> {
    const ENDS: &[(&str, &str, usize)] = &[
        ("ethenylidene", "ethene-1,1-diyl", 2),
        ("ethylidene", "ethane-1,1-diyl", 3),
        ("propylidene", "propane-1,1-diyl", 0),
        ("butylidene", "butane-1,1-diyl", 0),
        ("ethylidyne", "ethane-1,1,1-triyl", 3),
        ("methylidyne", "methanetriyl", 0),
    ];
    for (end, new, free) in ENDS {
        let three = end.ends_with("yne");
        for (k, _) in name.match_indices(end) {
            let after = &name[k + end.len()..];
            let (closed, tail) = after.strip_prefix([')', ']', '}']).map_or((false, after), |t| (true, t));
            let many = if three { ["tris", "tri"] } else { ["bis", "di"] };
            if !many.iter().any(|m| tail.starts_with(m)) || name[..k].ends_with("iso") {
                continue;
            }
            if !closed {
                // Without marks: a word of its own after the numbers of the units.
                if name[..k].ends_with('-') && name[..k - 1].ends_with(|c: char| c == '\'' || c.is_ascii_digit()) {
                    return Some(format!("{}({new}){after}", &name[..k]));
                }
                continue;
            }
            let mut depth = 0i32;
            let open = name[..k].char_indices().rev().find(|&(_, c)| {
                match c {
                    ')' | ']' | '}' => depth += 1,
                    '(' | '[' | '{' => depth -= 1,
                    _ => {}
                }
                depth < 0
            });
            let Some((open, _)) = open else { continue };
            let group = &name[open + 1..k];
            // ("dichloroethenylidene": the second carbon atom has them, all that it can hold.)
            let all = [(2usize, "di", "2,2-"), (3, "tri", "2,2,2-")].iter().find(|(n, m, _)| n == free && group.starts_with(m)).map_or("", |x| x.2);
            return Some(format!("{}{all}{group}{new}{after}", &name[..=open]));
        }
    }
    None
}

/// "3a,4,7,7a-tetrahydro-4,7-methano-1H-indene" → "3a,4,7,7a-tetrahydro-1H-4,7-methanoindene"
/// (P-25.4.3.1): the bridge stands next to the ring.
fn bridge_first(name: &str) -> Option<String> {
    let low = name.to_ascii_lowercase();
    for word in ["methano-", "ethano-", "epoxy-", "propano-", "epithio-", "epimino-"] {
        let Some(k) = low.find(word) else { continue };
        let digits = low[..k].strip_suffix('-').map(|h| h.len() - h.trim_end_matches(|c: char| c.is_ascii_digit() || c == ',').len()).filter(|&n| n > 2)?;
        let from = k - 1 - digits;
        let after = &low[k + word.len()..];
        let h = after.find("h-").filter(|&h| h > 0 && after[..h].chars().all(|c| c.is_ascii_digit()))?;
        if from > 0 && !low[..from].ends_with('-') {
            return None;
        }
        let at = k + word.len();
        return Some(format!("{}{}H-{}{}", &name[..from], &name[at..at + h], &name[from..at - 1], &name[at + h + 2..]));
    }
    None
}

/// "2-chloro-N,N-dimethylethylamine" → "2-chloro-N,N-dimethylethan-1-amine" (P-62.2.1.2):
/// an alkylamine whose chain has numbers, each group with its place. "N-benzylidenemethyl-
/// amine" → "N-(benzylidene)methylamine".
fn alkylamine(w: &str) -> Option<String> {
    let low = w.to_ascii_lowercase();
    if let Some(rest) = low.strip_prefix("n-") {
        for g in ["benzylidene", "ethylidene", "isopropylidene", "cyclohexylidene"] {
            if let Some(amine) = rest.strip_prefix(g).filter(|a| a.ends_with("ylamine") || *a == "aniline") {
                return Some(format!("N-({g}){}", &w[w.len() - amine.trim_start_matches('-').len()..]));
            }
        }
    }
    let (head, chain) = ["ethyl", "propyl", "butyl", "pentyl", "hexyl"].into_iter().find_map(|c| low.strip_suffix("amine").and_then(|h| h.strip_suffix(c)).map(|h| (h, &c[..c.len() - 2])))?;
    let ps = parts(&w[..head.len()])?;
    let good = |p: &Part| !p.at.is_empty() && certain(p).is_some() && p.at.iter().all(|l| l == "N" || l == "n" || l.chars().all(|c| c.is_ascii_digit()));
    if ps.is_empty() || !ps.iter().all(good) || !ps.iter().any(|p| p.at.iter().any(|l| l.starts_with(|c: char| c.is_ascii_digit()))) {
        return None;
    }
    Some(format!("{}{chain}an-1-amine", &w[..head.len()]))
}

/// "6-chloro-2-quinoxalinyl" → "6-chloroquinoxalin-2-yl", "(2-benzoxazolyl)" → "(1,3-benz-
/// oxazol-2-yl)": groups of rings in the order of CAS, and "bi(cyclohexyl)" for the assembly.
fn ring_yl(name: &str) -> Option<String> {
    const STEMS: &[(&str, &str)] = &[
        ("quinoxalinyl", "quinoxalin"),
        ("quinazolinyl", "quinazolin"),
        ("phthalazinyl", "phthalazin"),
        ("cinnolinyl", "cinnolin"),
        ("pteridinyl", "pteridin"),
        ("benzoxazolyl", "1,3-benzoxazol"),
        ("benzothiazolyl", "1,3-benzothiazol"),
        ("benzothienyl", "1-benzothiophen"),
        ("benzimidazolyl", "1H-benzimidazol"),
    ];
    let low = name.to_ascii_lowercase();
    if low.len() != name.len() {
        return None;
    }
    for (word, stem) in STEMS {
        for (k, _) in low.match_indices(word) {
            let Some(head) = low[..k].strip_suffix('-') else { continue };
            let l = head.len() - head.trim_end_matches(|c: char| c.is_ascii_digit()).len();
            let from = head.len() - l;
            if l == 0 || l > 1 || low[..from].ends_with([',', '\'']) || low[..from].ends_with("h-") {
                continue;
            }
            let own = stem.starts_with(|c: char| c.is_ascii_digit());
            let front = match low[..from].strip_suffix('-') {
                Some(f) if own || f.ends_with(|c: char| c.is_ascii_digit()) => &name[..=f.len()],
                Some(f) => &name[..f.len()],
                None => &name[..from],
            };
            // ("1-" of a benzo ring is a nitrogen atom or none: "1H-benzimidazol-1-yl" is right.)
            if own && &low[from..from + l] == "1" && !stem.starts_with("1H") {
                return None;
            }
            return Some(format!("{front}{stem}-{}-yl{}", &name[from..from + l], &name[k + word.len()..]));
        }
    }
    for ring in ["cyclopropyl", "cyclobutyl", "cyclopentyl", "cyclohexyl", "cycloheptyl"] {
        let parent = format!("{}ane", &ring[..ring.len() - 2]);
        if let Some(k) = low.find(&format!("bi({ring})]")) {
            return Some(format!("{}bi({parent})]{}", &name[..k], &name[k + ring.len() + 5..]));
        }
        let word = format!("bi{ring}");
        let Some(k) = low.find(&word) else { continue };
        let (head, after) = (&low[..k], &low[k + word.len()..]);
        let head = head.strip_suffix("1,1'-").unwrap_or(head);
        if !(head.is_empty() || head.ends_with('-') || head.ends_with("yl")) || !(after.is_empty() || after.starts_with('-')) {
            continue;
        }
        return Some(if after.is_empty() { format!("{}1,1'-bi({parent})", &name[..head.len()]) } else { format!("{}[1,1'-bi({parent})]{}", name[..head.len()].trim_end_matches('-'), &name[k + word.len()..]) });
    }
    None
}

/// Groups of chains with their number before the whole name, as papers and catalogues have them,
/// where the group fills its word or its marks: "2-butyl acetate" → "butan-2-yl acetate",
/// "1-methoxy-2-propyl acetate", "4-(2-propyl)phenol", "bis(1-chloro-2-propyl) ether",
/// "2-propylmagnesium bromide". (Not "2-propylphenol", where the number is the ring's.)
fn chain_yl(name: &str) -> Option<String> {
    const CHAINS: [(&str, usize); 14] = [
        ("eth", 2), ("prop", 3), ("but", 4), ("pent", 5), ("hex", 6), ("hept", 7), ("oct", 8), ("non", 9), ("dec", 10), ("undec", 11), ("dodec", 12), ("tetradec", 14), ("hexadec", 16), ("octadec", 18),
    ];
    // What stands before the number: groups of the chain, each with its own place.
    const ENDS: [&str; 14] = ["yl", "oxy", "fluoro", "chloro", "bromo", "iodo", "amino", "hydroxy", "nitro", "azido", "cyano", ")", "]", "}"];
    let low = name.to_ascii_lowercase();
    for (k, _) in low.match_indices("yl") {
        let end = k + 2;
        let after = &low[end..];
        let marks = after.starts_with([')', ']', '}']);
        let word = after.strip_prefix(' ').is_some_and(|t| ["ate", "ite", "ide", "ether", "alcohol", "ketone", "acid"].iter().any(|e| t.ends_with(e)));
        // ("1-butyl 2-methyl benzene-1,2-dicarboxylate": the numbers are those of the acid.)
        let numbered = |w: &str| w.starts_with(|c: char| c.is_ascii_digit()) && w.trim_end_matches([')', ']', '}']).ends_with("yl");
        if word && low.split(' ').filter(|w| numbered(w)).count() > 1 {
            continue;
        }
        if !(marks || word || ["magnesium", "lithium", "zinc"].iter().any(|m| after.starts_with(m))) {
            continue;
        }
        let mut start = crate::oldphosphorus::unit_start(&low, k);
        if !marks {
            // (The last word before the end, outside enclosing marks.)
            let mut depth = 0i32;
            for (i, c) in low[start..k].char_indices().rev() {
                match c {
                    ')' | ']' | '}' => depth += 1,
                    '(' | '[' | '{' => depth -= 1,
                    ' ' if depth == 0 => {
                        start += i + 1;
                        break;
                    }
                    _ => {}
                }
            }
        }
        let text = &low[start..k];
        let Some((stem, n)) = CHAINS.iter().filter(|c| text.ends_with(c.0)).max_by_key(|c| c.0.len()) else { continue };
        let Some(front) = text[..text.len() - stem.len()].strip_suffix('-') else { continue };
        let groups = front.trim_end_matches(|c: char| c.is_ascii_digit());
        let Some(at) = front[groups.len()..].parse::<usize>().ok().filter(|at| (1..*n).contains(at)) else { continue };
        // ("1-ethyl dihydrogen citrate": one of its three acid groups.)
        if word && at == 1 && low.contains("hydrogen ") && ["citrate", "tricarboxylate", "dioate"].iter().any(|e| low.ends_with(e)) {
            continue;
        }
        let chain = format!("{stem}an-{at}-yl");
        let new = match groups.strip_suffix('-') {
            None if groups.is_empty() => chain,
            Some(m @ ("di" | "tri" | "tetra")) => format!("{m}({chain})"),
            Some("hexafluoro") if (*stem, at) == ("prop", 2) => format!("1,1,1,3,3,3-hexafluoro{chain}"),
            // ("1-chloro-2-propyl": the groups begin with a place of the chain.)
            Some(g) if ENDS.iter().any(|e| g.ends_with(e)) && g.starts_with(|c: char| c.is_ascii_digit()) => format!("{}{chain}", &name[start..start + g.len()]),
            _ => continue,
        };
        return Some(format!("{}{new}{}", &name[..start], &name[end..]));
    }
    None
}

/// "2-butenedioic acid" → "but-2-enedioic acid", "2-butynedioic acid", "2,4-hexadienedioate".
fn unsaturated_diacid(list: &str, body: &str) -> Option<String> {
    const STEMS: [&str; 7] = ["but", "pent", "hex", "hept", "oct", "non", "dec"];
    let stem = STEMS.iter().find(|s| body.starts_with(**s))?;
    let rest = &body[stem.len()..];
    let (word, count, joint) = [("enedi", 1, ""), ("ynedi", 1, ""), ("adienedi", 2, "a"), ("atrienedi", 3, "a"), ("adiynedi", 2, "a")].into_iter().find(|x| rest.starts_with(x.0))?;
    let end = &rest[word.len()..];
    (list.split(',').count() == count && ["oic acid", "oate", "amide", "oyl"].contains(&end)).then(|| format!("{stem}{joint}-{list}-{}{end}", &word[joint.len()..]))
}

/// "hexahydro-1,3,5-trinitro-1,3,5-triazine", "tetrahydro-1,3-dimethylpyrimidin-2(1H)-one":
/// hydro prefixes go next to the ring (P-31.1.4.2.4), whatever else stands before it.
fn hydro_last(w: &str) -> Option<String> {
    let low = w.to_ascii_lowercase();
    let ps = parts(&low)?;
    let first = ps.first()?;
    const HYDRO: [&str; 7] = ["dihydro", "tetrahydro", "hexahydro", "octahydro", "decahydro", "dodecahydro", "hydro"];
    let word = HYDRO.iter().find(|h| first.group == **h)?;
    if ps.len() < 2 || ps[1..].iter().any(|p| p.group.contains("hydro")) {
        return None;
    }
    // The ring with the numbers of its own that stand before it.
    let ring = |t: &str| RING_WORDS.iter().any(|r| t.starts_with(r));
    let (at, own) = starts(&low).chain((1..low.len()).filter(|&i| low.is_char_boundary(i) && (low.as_bytes()[i - 1].is_ascii_lowercase() || matches!(low.as_bytes()[i - 1], b')' | b']')))).filter_map(|i| {
        let t = &low[i..];
        let bare = t.trim_start_matches(|c: char| c.is_ascii_digit() || matches!(c, ',' | '-') || c == 'h' && !t.starts_with('h'));
        let bare = bare.strip_prefix("h-").unwrap_or(bare);
        (ring(bare) && (t.len() == bare.len() || t.starts_with(|c: char| c.is_ascii_digit()))).then_some((i, t.len() - bare.len()))
    }).min_by_key(|x| x.0)?;
    let head = if first.at.is_empty() { word.len() + 1 } else { first.at.join(",").len() + 1 + word.len() + 1 };
    if at <= head {
        return None;
    }
    let groups = low[head..at].trim_end_matches('-');
    // (The hydrogen of a pair is not that of each ring: "4,5-dihydro-1,2'-bi-1,2,3-triazole".)
    if ["bi", "ter", "quater"].iter().any(|n| groups.strip_suffix(n).is_some_and(|g| g.is_empty() || g.ends_with('-'))) {
        return None;
    }
    let hydro = if first.at.is_empty() { word.to_string() } else { format!("{}-{word}", first.at.join(",")) };
    // (Case kept in the ring: "2(1H)".)
    let tail = &w[at..];
    let sep = if own > 0 { "-" } else { "" };
    let front = if first.at.is_empty() { format!("{groups}{hydro}") } else { format!("{groups}-{hydro}") };
    (groups.len() > 2).then(|| format!("{front}{sep}{tail}"))
}

/// Rings a hydro prefix may stand on.
const RING_WORDS: &[&str] = &[
    "pyridin", "pyrimidin", "pyrazin", "pyridazin", "pyrrol", "furan", "thiophen", "imidazol", "pyrazol", "oxazol", "thiazol", "isoxazol", "triazin", "tetrazin", "triazol", "oxazin",
    "thiazin", "diazepin", "azepin", "oxepin", "pyran", "thiopyran", "naphthalen", "anthracen", "phenanthren", "inden", "fluoren", "indol", "isoindol", "indazol", "benzimidazol",
    "quinolin", "isoquinolin", "quinoxalin", "quinazolin", "cinnolin", "phthalazin", "benzofuran", "isobenzofuran", "benzothiophen", "benzopyran", "benzoxazin", "benzothiazin",
    "carbazol", "acridin", "azocin", "azecin", "tetrazocin", "purin", "pteridin", "azulen", "pentalen", "chromen",
];

/// A chain that carries the ending of a conjunctive name: the word, its carbon atoms, whether
/// the first of them is that of the acid, and the word after the chain's numbers.
const ENDINGS: &[(&str, usize, bool, &str)] = &[
    ("methanol", 1, false, "methan-1-ol"),
    ("ethanol", 2, false, "ethan-1-ol"),
    ("propanol", 3, false, "propan-1-ol"),
    ("butanol", 4, false, "butan-1-ol"),
    ("methanamine", 1, false, "methan-1-amine"),
    ("ethanamine", 2, false, "ethan-1-amine"),
    ("propanamine", 3, false, "propan-1-amine"),
    ("butanamine", 4, false, "butan-1-amine"),
    ("methanethiol", 1, false, "methane-1-thiol"),
    ("ethanethiol", 2, false, "ethane-1-thiol"),
    ("methanesulfonic acid", 1, false, "methanesulfonic acid"),
    ("ethanesulfonic acid", 2, false, "ethane-1-sulfonic acid"),
    ("propanesulfonic acid", 3, false, "propane-1-sulfonic acid"),
    ("butanesulfonic acid", 4, false, "butane-1-sulfonic acid"),
    ("methanesulfonate", 1, false, "methanesulfonate"),
    ("methanesulfonyl", 1, false, "methanesulfonyl"),
    ("ethanesulfonate", 2, false, "ethane-1-sulfonate"),
    ("propanesulfonate", 3, false, "propane-1-sulfonate"),
    ("acetic acid", 2, true, "acetic acid"),
    ("acetate", 2, true, "acetate"),
    ("acetamide", 2, true, "acetamide"),
    ("acetonitrile", 2, true, "acetonitrile"),
    ("acetaldehyde", 2, true, "acetaldehyde"),
    ("acetyl", 2, true, "acetyl"),
    ("propanoic acid", 3, true, "propanoic acid"),
    ("propionic acid", 3, true, "propanoic acid"),
    ("propanoate", 3, true, "propanoate"),
    ("propionate", 3, true, "propanoate"),
    ("propanamide", 3, true, "propanamide"),
    ("propionamide", 3, true, "propanamide"),
    ("propanenitrile", 3, true, "propanenitrile"),
    ("propionitrile", 3, true, "propanenitrile"),
    ("propanal", 3, true, "propanal"),
    ("butanoic acid", 4, true, "butanoic acid"),
    ("butyric acid", 4, true, "butanoic acid"),
    ("butanoate", 4, true, "butanoate"),
    ("butyrate", 4, true, "butanoate"),
    ("butanamide", 4, true, "butanamide"),
    ("pentanoic acid", 5, true, "pentanoic acid"),
    ("valeric acid", 5, true, "pentanoic acid"),
    ("hexanoic acid", 6, true, "hexanoic acid"),
];

/// Conjunctive names, a ring and the chain that carries the principal group in one word: the
/// ring stands at the far end of the chain. "cyclohexanemethanol" → "1-(cyclohexyl)methan-1-ol",
/// "4-morpholineethanesulfonic acid", "1H-indole-3-acetic acid", "α-methylbenzeneethanamine".
/// Greek letters count the chain from the principal group, the numbers are the ring's.
pub(crate) fn conjunctive(w: &str) -> Option<String> {
    let lettered = numbered_letter(w);
    let w = lettered.as_deref().unwrap_or(w);
    let low = w.to_ascii_lowercase();
    let end = ENDINGS.iter().filter(|e| low.ends_with(e.0)).max_by_key(|e| e.0.len())?;
    let body = &low[..low.len() - end.0.len()];
    let (body, times) = [("di", 2), ("tri", 3)].into_iter().find_map(|(m, n)| body.strip_suffix(m).map(|b| (b, n))).unwrap_or((body, 1));
    // The ring's place written after it: "indole-3-".
    let (body, after) = match body.strip_suffix('-').and_then(|b| b.rsplit_once('-')) {
        Some((b, l)) if l.split(',').all(|x| !x.is_empty() && x.chars().all(|c| c.is_ascii_digit())) => (b, Some(l.to_string())),
        Some(_) => return None,
        None => (body, None),
    };
    let (at, stem) = starts(body).chain((1..body.len()).filter(|&i| body.is_char_boundary(i) && (body.as_bytes()[i - 1].is_ascii_lowercase() || matches!(body.as_bytes()[i - 1], b')' | b']')))).filter_map(|i| ring_at(&body[i..]).filter(|(n, _)| i + n == body.len()).map(|(_, s)| (i, s))).min_by_key(|x| x.0)?;
    let head = body[..at].strip_suffix('-').unwrap_or(&body[..at]);
    let head = &w[..head.len()];
    // The ring's place written before it: the last list of numbers with nothing after it.
    let (head, place) = match after {
        Some(l) => (head, Some(l)),
        None => {
            let k = head.rfind('-').map_or(0, |k| k + 1);
            let l = &head[k..];
            if at > 0 && body[..at].ends_with('-') && !l.is_empty() && l.split(',').all(|x| !x.is_empty() && x.chars().all(|c| c.is_ascii_digit())) {
                (head[..k].trim_end_matches('-'), Some(l.to_string()))
            } else {
                (head, None)
            }
        }
    };
    let places = place.as_deref().map_or(0, |l| l.split(',').count());
    let ring = stem.1;
    let e = if stem.2 { "e" } else { "" };
    let mut on_ring: Vec<Part> = Vec::new();
    let mut on_chain: Vec<Part> = Vec::new();
    for p in if head.is_empty() { Vec::new() } else { parts(head)? } {
        if p.at.is_empty() {
            return None;
        }
        let one = single(&p)?;
        for l in &p.at {
            let mut cs = l.chars();
            let c = cs.next()?;
            let n = "αβγδεζ".chars().position(|x| x == c);
            let part = |at: String| Part { at: vec![at], group: if one.starts_with(['(', '[', '{']) || SIMPLE.contains(&one.to_ascii_lowercase().as_str()) { one.clone() } else { format!("({one})") } };
            match n {
                Some(n) if cs.as_str().is_empty() && times == 1 => {
                    let n = n + if end.2 { 2 } else { 1 };
                    if n > end.1 {
                        return None;
                    }
                    on_chain.push(part(n.to_string()));
                }
                Some(_) => return None,
                None if c == 'N' => {
                    // (Of the amine or amide at the end of the chain.)
                    if times > 1 || !cs.as_str().is_empty() || !(end.0.ends_with("amine") || end.0.ends_with("amide")) {
                        return None;
                    }
                    on_chain.push(part("N".into()));
                }
                None => on_ring.push(part(l.clone())),
            }
        }
    }
    if times > 1 {
        // "1,4-benzenedimethanol" → "(benzene-1,4-diyl)dimethanol", "1,3-benzenediacetic acid".
        if places != times || !on_chain.is_empty() {
            return None;
        }
        let ending = if end.1 == 1 { end.0.to_string() } else { end.3.to_string() };
        let (many, yl) = [("di", "diyl"), ("tri", "triyl")][times - 2];
        let link = format!("({}{ring}{e}-{}-{yl})", if on_ring.is_empty() { String::new() } else { set_before(&joined(&on_ring), "") }, place?);
        let link = if ring.starts_with(|c: char| c.is_ascii_digit()) && !on_ring.is_empty() { return None } else { link };
        let ending = if ending.contains("-1-") { format!("{many}({ending})") } else { format!("{many}{ending}") };
        return Some(if end.1 == 1 { format!("{link}{ending}") } else { format!("{},{}'{}-{link}{ending}", end.1, end.1, if times == 3 { format!(",{}''", end.1) } else { String::new() }) });
    }
    // The ring as a group.
    let group = if ring == "benzen" {
        if places > 0 {
            return None;
        }
        "phenyl".to_string()
    } else if ring.starts_with("cyclo") {
        if places > 1 || places == 1 && place.as_deref() != Some("1") {
            return None;
        }
        format!("{}yl", ring.strip_suffix("an")?)
    } else {
        match place {
            Some(l) if places == 1 => format!("{ring}-{l}-yl"),
            _ => return None,
        }
    };
    let group = if on_ring.is_empty() { group } else { set_before(&joined(&on_ring), &group) };
    on_chain.push(Part { at: vec![end.1.to_string()], group: format!("({group})") });
    Some(format!("{}{}", joined(&on_chain), end.3))
}

/// What may follow "phenyl" in one word, the groups before it being on the ring: the words,
/// and the form with `{}` for the ring with its groups.
const TAILS: &[(&str, &str)] = &[
    ("phenylacetic acid", "({})acetic acid"),
    ("phenylacetate", "({})acetate"),
    ("phenylacetamide", "2-({})acetamide"),
    ("phenylacetonitrile", "({})acetonitrile"),
    ("phenylacetaldehyde", "({})acetaldehyde"),
    ("phenylacetyl", "2-({})acetyl"),
    ("phenylacetylene", "({})acetylene"),
    ("phenylacetone", "1-({})propan-2-one"),
    ("phenylglyoxylic acid", "2-({})-2-oxoacetic acid"),
    ("phenylpyruvic acid", "3-({})-2-oxopropanoic acid"),
    ("phenylpropiolic acid", "3-({})prop-2-ynoic acid"),
    ("phenylmalonic acid", "2-({})propanedioic acid"),
    ("phenylsuccinic acid", "2-({})butanedioic acid"),
    ("phenylboronic acid", "({})boronic acid"),
    ("phenylphosphonic acid", "({})phosphonic acid"),
    ("phenylarsonic acid", "({})arsonic acid"),
    ("phenylhydrazine", "({})hydrazine"),
    ("phenylsulfonyl", "{}sulfonyl"),
    ("phenylsulfonamide", "{}sulfonamide"),
    ("phenylsulfonic acid", "{}sulfonic acid"),
    ("phenylsulfinic acid", "{}sulfinic acid"),
    ("phenyldiazonium", "{}diazonium"),
    ("phenylmethanol", "({})methanol"),
    ("phenylmethanamine", "({})methanamine"),
    ("phenylmethanethiol", "({})methanethiol"),
    ("mandelic acid", "({})(hydroxy)acetic acid"),
];

/// The same after "phenoxy" and "phenylthio".
const OXY_TAILS: &[(&str, &str)] = &[
    ("oxyacetic acid", "({})acetic acid"),
    ("oxyacetate", "({})acetate"),
    ("oxyacetamide", "2-({})acetamide"),
    ("oxyacetonitrile", "({})acetonitrile"),
    ("oxyacetyl", "2-({})acetyl"),
    ("ylthioacetic acid", "[({}yl)sulfanyl]acetic acid"),
    ("ylthioacetate", "[({}yl)sulfanyl]acetate"),
];

/// A phenyl group with groups of its own before an acid or another parent that has one place
/// for it, written without marks: "4-chlorophenylacetic acid" → "(4-chlorophenyl)acetic acid",
/// "p-chlorophenylboronic acid", "2,4-dichlorophenoxyacetic acid" (P-16.5.1.1).
fn phenyl_tail(w: &str) -> Option<String> {
    let lettered = numbered_letter(w);
    let w = lettered.as_deref().unwrap_or(w);
    let low = w.to_ascii_lowercase();
    let on_ring = |head: &str| -> Option<String> {
        let ps = parts(head)?;
        let places: Vec<&String> = ps.iter().flat_map(|p| p.at.iter()).collect();
        let good = !ps.is_empty() && places.iter().all(|l| ring_place(l) && *l != "1") && (0..places.len()).all(|i| !places[..i].contains(&places[i]));
        (good && ps.iter().all(|p| !p.at.is_empty())).then_some(())?;
        Some(joined(&ps.iter().map(certain).collect::<Option<Vec<_>>>()?))
    };
    if let Some((tail, form)) = TAILS.iter().filter(|t| low.ends_with(t.0)).max_by_key(|t| t.0.len()) {
        let ring = on_ring(&low[..low.len() - tail.len()])?;
        let sulfur = form.starts_with("{}");
        return Some(form.replace("{}", &format!("{ring}{}", if sulfur { "benzene" } else { "phenyl" })));
    }
    let (tail, form) = OXY_TAILS.iter().find(|t| low.strip_suffix(t.0).is_some_and(|h| h.ends_with("phen")))?;
    let ring = on_ring(low[..low.len() - tail.len()].strip_suffix("phen")?)?;
    Some(form.replace("{}", &format!("{ring}{}", if tail.starts_with("oxy") { "phenoxy" } else { "phen" })))
}

/// The boronic acids named after the ring's hydride instead of its group: "thiophene-2-boronic
/// acid" → "(thiophen-2-yl)boronic acid", "benzene-1,4-diboronic acid", "3-pyridineboronic acid".
fn boronic(w: &str) -> Option<String> {
    let lettered = numbered_letter(w);
    let w = lettered.as_deref().unwrap_or(w);
    let low = w.to_ascii_lowercase();
    let (body, two, rest) = [("diboronic acid", true, "diboronic acid"), ("boronic acid", false, "boronic acid")].into_iter().find_map(|(e, two, r)| low.strip_suffix(e).map(|b| (b.to_string(), two, r)))?;
    let body = &w[..body.len()];
    // ("4-bromobenzene-1-boronic acid": the 1 says nothing.)
    let body = if two { body } else { body.strip_suffix("benzene-1-").map_or(body, |b| &body[..b.len() + 7]) };
    let small = body.to_ascii_lowercase();
    if small.ends_with("yl") || small.ends_with("yl)") || small.ends_with("ylene") || small.is_empty() {
        // "4-biphenylboronic acid", "4,4'-biphenyldiboronic acid": the ring's name ends as a
        // group's does.
        let l = small.strip_suffix("biphenyl")?.strip_suffix('-')?;
        let good = l.split(',').count() == if two { 2 } else { 1 } && l.split(',').all(|x| ["2", "3", "4", "2'", "3'", "4'"].contains(&x));
        return good.then(|| format!("([1,1'-biphenyl]-{l}-{}){rest}", if two { "diyl" } else { "yl" }));
    }
    // "methaneboronic acid": a chain with one kind of place.
    if let Some(g) = [("methane", "methyl"), ("ethane", "ethyl")].iter().find(|x| x.0 == small && !two) {
        return Some(format!("{}{rest}", g.1));
    }
    let n = if two { 2 } else { 1 };
    // "…-2-", "…-1,4-": the places after the ring.
    if let Some((ring, l)) = body.strip_suffix('-').and_then(|b| b.rsplit_once('-')) {
        let digits = |x: &str| !x.is_empty() && x.trim_end_matches('\'').chars().all(|c| c.is_ascii_digit());
        if l.split(',').count() != n || !l.split(',').all(digits) {
            return None;
        }
        let ring = if ring.to_ascii_lowercase().ends_with("biphenyl") && !ring.contains("1,1'") { format!("{}[1,1'-biphenyl]", &ring[..ring.len() - 8]) } else { ring.to_string() };
        let stem = ring.strip_suffix('e').filter(|_| !two).unwrap_or(&ring);
        return Some(format!("({stem}-{l}-{}){rest}", if two { "diyl" } else { "yl" }));
    }
    // "2-thiopheneboronic acid", "4-chlorobenzeneboronic acid", "cyclopropaneboronic acid".
    let (at, stem) = starts(&small).chain((1..small.len()).filter(|&i| small.is_char_boundary(i) && (small.as_bytes()[i - 1].is_ascii_lowercase() || matches!(small.as_bytes()[i - 1], b')' | b']')))).filter_map(|i| ring_at(&small[i..]).filter(|(k, _)| i + k == small.len()).map(|(_, s)| (i, s))).min_by_key(|x| x.0)?;
    let head = small[..at].trim_end_matches('-');
    if stem.1 == "benzen" && !two {
        let ps = parts(head)?;
        if ps.iter().any(|p| p.at.is_empty() || p.at.iter().any(|l| l == "1")) {
            return None;
        }
        let ring = joined(&ps.iter().map(certain).collect::<Option<Vec<_>>>()?);
        return Some(format!("({ring}phenyl){rest}"));
    }
    if stem.1.starts_with("cyclo") && !two && head.is_empty() {
        return Some(format!("{}yl{rest}", stem.1.strip_suffix("an")?));
    }
    let l = head.rsplit('-').next()?;
    let digits = |x: &str| !x.is_empty() && x.trim_end_matches('\'').chars().all(|c| c.is_ascii_digit());
    if l.split(',').count() != n || !l.split(',').all(digits) || !small[..at].ends_with('-') {
        return None;
    }
    let subs = head[..head.len() - l.len()].trim_end_matches('-');
    let ring = if stem.1 == "1,1'-biphenyl" { "[1,1'-biphenyl]" } else { stem.1 };
    let group = if two { format!("{ring}{}-{l}-diyl", if stem.2 { "e" } else { "" }) } else { format!("{ring}-{l}-yl") };
    Some(format!("({}){rest}", set_before(subs, &group)))
}

/// The phosphonic acids named after the ring's hydride: "1,4-benzenediphosphonic acid".
fn phosphonic(w: &str) -> Option<String> {
    let h = w.strip_suffix("phosphonic acid").filter(|_| !crate::smallacids::off())?;
    boronic(&format!("{h}boronic acid"))?.strip_suffix("boronic acid").map(|t| format!("{t}phosphonic acid"))
}

/// "4-methoxyphenylboronic acid pinacol ester": the cyclic ester of the boronic acid.
fn pinacol_ester(name: &str) -> Option<String> {
    let low = name.to_ascii_lowercase();
    let (head, ring) = [
        (" pinacol ester", "4,4,5,5-tetramethyl-1,3,2-dioxaborolane"),
        (" pinacol cyclic ester", "4,4,5,5-tetramethyl-1,3,2-dioxaborolane"),
        (" pinacolate", "4,4,5,5-tetramethyl-1,3,2-dioxaborolane"),
        (" neopentyl glycol ester", "5,5-dimethyl-1,3,2-dioxaborinane"),
        (" neopentylglycol ester", "5,5-dimethyl-1,3,2-dioxaborinane"),
    ]
    .into_iter()
    .find_map(|(e, r)| low.strip_suffix(e).map(|h| (&name[..h.len()], r)))?;
    let acid = head.trim_end_matches(',');
    if !acid.to_ascii_lowercase().ends_with("boronic acid") {
        return None;
    }
    let said = [boronic as Rule, phenyl_tail].iter().find_map(|r| r(acid)).unwrap_or_else(|| acid.to_string());
    let group = said[..said.len() - "boronic acid".len()].trim();
    if group.ends_with("di") || group.is_empty() {
        return None;
    }
    let group = if group.starts_with('(') && crate::readwords::level_end(group, 1) + 1 == group.len() { group.to_string() } else { format!("({group})") };
    Some(format!("2-{group}-{ring}"))
}

/// "4,4'-diaminodiphenylmethane" → "bis(4-aminophenyl)methane", "4,4'-dichlorodiphenyl
/// sulfone": the unprimed numbers are of one ring, the primed ones of the other.
fn two_phenyls(w: &str) -> Option<String> {
    let low = w.to_ascii_lowercase();
    // "4,4'-dichlorobenzil", "4,4'-dimethoxybenzoin", "4,4'-dichlorobenzhydrol".
    const PARENTS: &[(&str, &str)] = &[
        ("hydrobenzoin", "1,2-bis({})ethane-1,2-diol"),
        ("benzil", "1,2-bis({})ethane-1,2-dione"),
        ("benzoin", "2-hydroxy-1,2-bis({})ethan-1-one"),
        ("benzhydrol", "bis({})methanol"),
        ("bibenzyl", "1,2-bis({})ethane"),
        ("dibenzyl", "1,2-bis({})ethane"),
        ("tolane", "bis({})ethyne"),
        ("tolan", "bis({})ethyne"),
        ("hydrazobenzene", "1,2-bis({})hydrazine"),
    ];
    // "4,4'-bis(4-chlorophenoxy)benzophenone", "4-nitro-4'-hydroxyazobenzene".
    for (word, bonded) in [("benzophenone", "one"), ("azobenzene", "")] {
        let Some(h) = low.strip_suffix(word) else { continue };
        let rings = two_phenyls(&format!("{}diphenylmethane", &w[..h.len()]))?;
        let rings = rings.strip_suffix("methane")?;
        if !bonded.is_empty() {
            return Some(format!("{rings}methan{bonded}"));
        }
        return Some(match rings.strip_prefix("bis(").and_then(|r| r.strip_suffix(')')) {
            Some(r) => format!("bis({r})diazene"),
            None => format!("1-{}-2-{}diazene", &rings[..=crate::readwords::level_end(rings, 1)], &rings[crate::readwords::level_end(rings, 1) + 1..]),
        });
    }
    // "4,4'-bis(4-aminophenoxy)biphenyl": the parent with its own numbers.
    if let Some(h) = low.strip_suffix("biphenyl").filter(|h| h.ends_with([')', ']', '}'])) {
        return parts(h).filter(|p| p.iter().all(|x| !x.at.is_empty())).map(|_| format!("{}-1,1'-biphenyl", &w[..h.len()]));
    }
    if let Some((word, form)) = PARENTS.iter().find(|p| low.ends_with(p.0)) {
        let bis = two_phenyls(&format!("{}diphenylmethane", &w[..w.len() - word.len()]))?;
        let ring = bis.strip_prefix("bis(")?.strip_suffix(")methane")?.to_string();
        return Some(form.replace("{}", &ring));
    }
    const ENDS: &[&str] = &["methane", "amine", "sulfone", "sulfoxide", "sulfide", "sulphone", "sulphide", "ether", "ketone", "disulfide", "acetylene", "ethyne", ""];
    let (head, end) = ENDS.iter().find_map(|e| low.strip_suffix(e).and_then(|h| h.trim_end().strip_suffix("diphenyl")).map(|h| (h, *e)))?;
    let ps = parts(head)?;
    if ps.is_empty() || end.is_empty() && !w.is_empty() && !low.ends_with("diphenyl") {
        return None;
    }
    let mut rings: [Vec<Part>; 2] = [Vec::new(), Vec::new()];
    for p in &ps {
        if p.at.is_empty() {
            return None;
        }
        let one = single(p)?;
        for l in &p.at {
            let (k, n) = match l.strip_suffix('\'') {
                Some(n) => (1, n),
                None => (0, l.as_str()),
            };
            if !ring_place(n) || n == "1" || rings[k].iter().any(|q| q.at[0] == n) {
                return None;
            }
            rings[k].push(certain(&Part { at: vec![n.to_string()], group: one.clone() })?);
        }
    }
    let [a, b] = [0, 1].map(|k| {
        rings[k].sort_by(|x, y| x.at.cmp(&y.at));
        format!("{}phenyl", joined(&rings[k]))
    });
    // (The word after it, "sulfone", is one of its own in most names.)
    let (sep, end) = match end {
        "methane" | "amine" | "" => ("", end),
        "acetylene" | "ethyne" => ("", "ethyne"),
        "sulphone" => (" ", "sulfone"),
        "sulphide" => (" ", "sulfide"),
        e => (" ", e),
    };
    if a == b {
        return Some(format!("bis({a}){sep}{end}"));
    }
    Some(if sep.is_empty() && !end.is_empty() { format!("({a})({b}){end}") } else { format!("({a}) ({b}){sep}{end}") })
}

/// "pyridine-2,6-dicarbonyl chloride", "benzene-1,3-disulfonyl chloride": one halogen for each
/// acyl group (P-65.5.1).
fn dihalide(name: &str) -> Option<String> {
    let low = name.to_ascii_lowercase();
    for (acyl, times) in [("dicarbonyl", "di"), ("tricarbonyl", "tri"), ("disulfonyl", "di"), ("dioyl", "di"), ("trisulfonyl", "tri")] {
        for x in ["chloride", "fluoride", "bromide"] {
            if let Some(h) = low.strip_suffix(&format!("{acyl} {x}")) {
                return Some(format!("{}{acyl} {times}{x}", &name[..h.len()]));
            }
        }
    }
    None
}

/// The older names of the hydrides of arsenic, antimony and bismuth and of the oxides made of
/// them (P-68.3.1.2.3): "triphenylstibine", "triphenylbismuth", "triphenylarsine oxide".
pub(crate) fn pnictogens(name: &str) -> Option<String> {
    let low = name.to_ascii_lowercase();
    let (w, class) = low.split_once(' ').unwrap_or((low.as_str(), ""));
    let (head, stem) = [("arsine", "arsan"), ("stibine", "stiban"), ("bismuthine", "bismuthan"), ("antimony", "stiban"), ("bismuth", "bismuthan"), ("arsenic", "arsan")].into_iter().find_map(|(e, s)| w.strip_suffix(e).map(|h| (h, s)))?;
    if head.is_empty() {
        return (class.is_empty() && w.ends_with("ine")).then(|| format!("{stem}e"));
    }
    if !head.ends_with(['l', ')', ']']) {
        return None;
    }
    // (The oxide of a compound with three groups only: "phenylarsine oxide" is PhAs=O.)
    if class != "" && crate::phosphorus::groups(head, Some(3)).is_none_or(|g| g.len() != 3) {
        return None;
    }
    let head = &name[..head.len()];
    match class {
        "" => Some(format!("{head}{stem}e")),
        "oxide" => Some(format!("{head}-λ⁵-{stem}one")),
        "sulfide" | "sulphide" => Some(format!("{head}-λ⁵-{stem}ethione")),
        "selenide" => Some(format!("{head}-λ⁵-{stem}eselone")),
        "dichloride" | "dibromide" | "difluoride" | "diacetate" => {
            // (Three groups and two halogens on one atom.)
            let x = match class {
                "dichloride" => "dichloro",
                "dibromide" => "dibromo",
                "difluoride" => "difluoro",
                _ => "bis(acetyloxy)",
            };
            head.to_ascii_lowercase().starts_with("tri").then(|| format!("{x}{head}-λ⁵-{stem}e"))
        }
        _ => None,
    }
}

/// "1-phenyl-2-thiourea", "1,3-diethyl-2-thiourea", "4-methyl-3-thiosemicarbazide": the sulfur
/// atom has a number of its own in these, which the reader does not need.
fn thioureas(w: &str) -> Option<String> {
    let low = w.to_ascii_lowercase();
    for (old, new) in [("-2-thiourea", "thiourea"), ("-2-selenourea", "selenourea"), ("-2-thiobiuret", "thiobiuret")] {
        if let Some(h) = low.strip_suffix(old) {
            let ps = parts(&w[..h.len()])?;
            return ps.iter().all(|p| !p.at.is_empty() && p.at.iter().all(|l| ["1", "3", "N", "N'"].contains(&l.as_str()))).then(|| format!("{}{new}", &w[..h.len()]));
        }
    }
    None
}

/// Chains with their numbers inside, as PubChem writes them.
const INNER_CHAINS: &[&str] = &["propan", "butan", "pentan", "hexan", "heptan", "octan", "nonan", "decan", "undecan", "dodecan"];
const INNER_RINGS: &[&str] = &[
    "pyridin", "pyrimidin", "pyrazin", "pyridazin", "pyrrolidin", "piperidin", "piperazin", "morpholin", "thiomorpholin", "azetidin", "aziridin", "azepan", "furan", "thiophen", "selenophen",
    "pyrrol", "imidazol", "pyrazol", "indol", "quinolin", "isoquinolin", "quinoxalin", "quinazolin", "cinnolin", "phthalazin", "naphthalen", "anthracen", "phenanthren", "pyren", "oxan", "oxolan",
    "oxetan", "oxiran", "thiolan", "thian", "adamantan", "purin", "acridin", "carbazol", "benzimidazol", "imidazolidin", "pyrazolidin", "tetrazol", "triazol", "cyclohexen", "cyclopenten",
    "cyclohepten", "cycloocten",
];

/// A group with a number inside it, written without marks after the number of its place, as
/// PubChem does: "4-propan-2-ylphenol" → "4-(propan-2-yl)phenol", "2-piperidin-1-ylethanol",
/// "4-prop-2-enylphenol", "N-propan-2-ylaniline", "butan-2-ylbenzene" (P-16.5.1.1).
fn embedded(name: &str) -> Option<String> {
    let low = name.to_ascii_lowercase();
    let number = |t: &str| t.len() - t.trim_start_matches(|c: char| c.is_ascii_digit()).len();
    for i in starts(&low).chain(low.match_indices(' ').map(|(k, _)| k + 1)) {
        let t = &low[i..];
        let mut open = None;
        // "propan-2-yl", "pyridin-3-yl".
        if let Some(stem) = INNER_CHAINS.iter().chain(INNER_RINGS).filter(|s| t.strip_prefix(**s).is_some_and(|r| r.starts_with('-'))).max_by_key(|s| s.len()) {
            let r = &t[stem.len() + 1..];
            let n = number(r);
            if n > 0 && r[n..].starts_with("-yl") {
                open = Some((stem.len() + 1 + n + 3, name[i..i + stem.len() + 1 + n + 3].to_string()));
            }
        }
        // "prop-2-enyl", "but-3-yn-2-yl", "cyclohex-2-en-1-yl".
        if open.is_none() {
            const SHORT: &[&str] = &["prop", "but", "pent", "hex", "hept", "oct", "cyclopent", "cyclohex", "cyclohept"];
            if let Some(stem) = SHORT.iter().find(|s| t.strip_prefix(**s).is_some_and(|r| r.starts_with('-'))) {
                let r = &t[stem.len() + 1..];
                let n = number(r);
                if n > 0 && (r[n..].starts_with("-en") || r[n..].starts_with("-yn")) {
                    let u = &r[n + 3..];
                    let used = stem.len() + 1 + n + 3;
                    if u.starts_with("yl") {
                        open = Some((used + 2, format!("{}-1-yl", &name[i..i + used])));
                    } else if let Some(v) = u.strip_prefix('-') {
                        let m = number(v);
                        if m > 0 && v[m..].starts_with("-yl") {
                            open = Some((used + 1 + m + 3, name[i..i + used + 1 + m + 3].to_string()));
                        }
                    }
                }
            }
        }
        let Some((len, group)) = open else { continue };
        let after = &low[i + len..];
        // Alone in its marks or as a word: nothing to set off.
        if after.is_empty() || after.starts_with([' ', ')', ']', '}', ',', ';']) {
            continue;
        }
        // "ylidene", "ylium", "ylene": other endings.
        if ["idene", "idyne", "ium", "ene", "-ide"].iter().any(|e| after.starts_with(e)) {
            continue;
        }
        // What stands before: the number of its place, a letter locant, or nothing.
        let before = &name[..i];
        let placed = before.is_empty() || before.ends_with([' ', '(', '[', '{']) || before.strip_suffix('-').is_some_and(|b| {
            let l = b.rsplit(['-', '(', '[', '{', ' ']).next().unwrap_or("");
            l.split(',').all(is_locant) && l.split(',').count() == 1 || b.ends_with(')')
        });
        if !placed {
            continue;
        }
        // "4-propan-2-yloxybenzoic acid", "4-pyridin-2-ylmethylpiperidine": the group with the
        // atoms that join it, up to the parent. (Where the word ends with them they are the
        // chain the number before the group belongs to: "(3-piperazin-1-ylpropyl)".)
        const JOINTS: &[&str] = &["oxy", "sulfanyl", "sulfinyl", "sulfonyl", "amino", "selanyl", "carbonyl", "methoxy", "methyl"];
        let mut inner = format!("({group})");
        let mut used = 0;
        while let Some(j) = JOINTS.iter().find(|j| after[used..].starts_with(**j)) {
            let rest = &after[used + j.len()..];
            // ("methylamine", "methylidene", "methylsulfanyl…" of the parent's own.)
            if rest.starts_with("idene") || rest.starts_with("ate") {
                break;
            }
            let alone = rest.is_empty() || rest.starts_with([')', ']', '}', ' ', ',']);
            if alone && (*j == "methyl" || *j == "methoxy") && used == 0 {
                break;
            }
            inner = if *j == "methyl" || *j == "methoxy" && used == 0 { format!("({}{j})", if used == 0 { format!("{group}") } else { inner.clone() }) } else { format!("({inner}{j})") };
            used += j.len();
            if alone {
                break;
            }
        }
        if used > 0 {
            let marked = before.ends_with(['(', '[', '{']) && after[used..].starts_with([')', ']', '}']);
            let inner = if marked { &inner[1..inner.len() - 1] } else { &inner };
            return Some(format!("{before}{inner}{}", &name[i + len + used..]));
        }
        return Some(format!("{before}({group}){}", &name[i + len..]));
    }
    // "4-cyclohexanecarbothioylbenzoic acid", "[cyclopropanecarbonyl(methyl)amino]".
    for acyl in ["carbonyl", "carbothioyl"] {
        let mut from = 0;
        while let Some(k) = low[from..].find(acyl).map(|k| k + from) {
            from = k + acyl.len();
            let Some(st) = ["cyclopropane", "cyclobutane", "cyclopentane", "cyclohexane", "cycloheptane", "benzene"].iter().find_map(|r| low[..k].strip_suffix(r)) else { continue };
            let placed = st.strip_suffix('-').is_some_and(|b| b.ends_with(|c: char| c.is_ascii_digit() || c == '\'') || b.ends_with('n')) || st.ends_with(['(', '[', '{']);
            let after = &low[from..];
            if placed && !after.is_empty() && !after.starts_with([')', ']', '}', ' ']) {
                return Some(format!("{}({}){}", &name[..st.len()], &name[st.len()..from], &name[from..]));
            }
        }
    }
    None
}

/// A branched chain with groups of its own as the only group of benzene, as PubChem writes it:
/// "2-chloropropan-2-ylbenzene" → "(2-chloropropan-2-yl)benzene". The numbers are all the
/// chain's: there is no other one for the ring, and none is higher than the chain is long.
fn chain_first(name: &str) -> Option<String> {
    let low = name.to_ascii_lowercase();
    let head = low.strip_suffix("ylbenzene").or_else(|| low.strip_suffix("ylcyclohexane"))?;
    if head.contains(['(', '[', ' ']) {
        return None;
    }
    let (n, stem) = [(3, "propan-"), (4, "butan-"), (5, "pentan-"), (6, "hexan-")].into_iter().find(|x| head.contains(x.1))?;
    let k = head.find(stem)?;
    let point = head[k + stem.len()..].strip_suffix('-')?;
    let ps = parts(&head[..k])?;
    let fits = |l: &String| l.parse::<usize>().is_ok_and(|x| (1..=n).contains(&x));
    if ps.is_empty() || !fits(&point.to_string()) || ps.iter().any(|p| p.at.is_empty() || !p.at.iter().all(fits) || certain(p).is_none()) {
        return None;
    }
    let end = head.len() + 2;
    Some(format!("({}){}", &name[..end], &name[end..]))
}

/// A group with a number of its own after the letter N: "N-2-hydroxyethylacetamide" →
/// "N-(2-hydroxyethyl)acetamide", "N-3-fluorophenylurea", "N-2,2,2-trifluoroethyl…".
fn lettered_chain(name: &str) -> Option<String> {
    let low = name.to_ascii_lowercase();
    const LAST: &[&str] = &["ethylidene", "benzylidene", "ethyl", "propyl", "butyl", "phenyl", "benzyl", "hexyl", "pentyl"];
    let mut from = 0;
    while let Some(k) = name[from..].find("N-").map(|k| k + from) {
        from = k + 2;
        if !(k == 0 || name[..k].ends_with(['-', '(', '[', '{', ' '])) {
            continue;
        }
        let Some((at, text)) = lead(&low[from..]) else { continue };
        if !at.iter().all(|l| l.chars().all(|c| c.is_ascii_digit())) {
            continue;
        }
        let used = low.len() - from - text.len();
        // The group and the chain that carries it, one word up to the parent.
        let mut cuts: Vec<(usize, &str)> = LAST.iter().filter_map(|c| text.find(c).map(|e| (e + c.len(), *c))).collect();
        cuts.sort_by_key(|x| (x.0 - x.1.len(), std::cmp::Reverse(x.1.len())));
        let own = |end: usize, chain: &str| Part { at: at.clone(), group: text[..end - chain.len()].trim_end_matches('-').to_string() };
        let Some(&(end, _)) = cuts.iter().find(|(end, chain)| certain(&own(*end, chain)).is_some() && !text[..*end].contains(['(', '-', ' '])) else { continue };
        let shut = from + used + end;
        if low[shut..].starts_with(['e', 'i', 'o', ')', ' ']) || shut == low.len() {
            continue;
        }
        return Some(format!("{}({}){}", &name[..from], &name[from..shut], &name[shut..]));
    }
    None
}

/// A group on the inner part of a group of two parts, in marks that hold nothing else:
/// "(2-methoxyethoxymethyl)" → "((2-methoxyethoxy)methyl)", "(4-chlorophenoxymethyl)": the
/// methyl group has one carbon atom only, and no number but 1.
fn first_carbon_groups(name: &str) -> Option<String> {
    let low = name.to_ascii_lowercase();
    for (i, _) in low.match_indices(['(', '[', '{']) {
        let end = crate::readwords::level_end(&low, i + 1);
        let inner = &low[i + 1..end.min(low.len())];
        let Some(h) = inner.strip_suffix("methyl").filter(|h| ["oxy", "amino", "sulfanyl", "thio"].iter().any(|j| h.ends_with(j))) else { continue };
        let Some((at, text)) = lead(h) else { continue };
        if at.contains(&"1".to_string()) || text.contains('(') || h.starts_with('(') || !text.contains("yl") && !text.contains("ethoxy") && !text.contains("phenoxy") && !text.contains("propoxy") {
            continue;
        }
        return Some(format!("{}({})methyl{}", &name[..i + 1], &name[i + 1..i + 1 + h.len()], &name[end..]));
    }
    None
}

/// "tert-butanethiol", "N-benzylidene-tert-butanesulfinamide", "tert-butylsulfonamide": the
/// branched chain by its numbers, "2-methylpropane-2-sulfinamide".
fn tert_butane(w: &str) -> Option<String> {
    let low = w.to_ascii_lowercase();
    for start in ["tert-", "t-"] {
        for (word, suffix) in [("butanethiol", "thiol"), ("butanesulf", "sulf"), ("butaneselen", "selen"), ("butylsulfinamide", "sulfinamide"), ("butylsulfonamide", "sulfonamide")] {
            let Some(k) = low.find(&format!("{start}{word}")) else { continue };
            let (before, tail) = (&w[..k], &w[k + start.len() + word.len()..]);
            // (Not on the nitrogen atom, "N-tert-butylsulfonamide", nor inside a longer word.)
            let apart = before.is_empty()
                || before.ends_with(['(', '[', '{'])
                || before.strip_suffix('-').is_some_and(|b| b.ends_with(|c: char| c.is_ascii_lowercase() || matches!(c, ')' | ']' | '}')));
            if apart && (word.starts_with("butane") || tail.is_empty()) {
                return Some(format!("{before}2-methylpropane-2-{suffix}{tail}"));
            }
        }
    }
    None
}

/// Greek letters for the carbon atoms beside a benzene ring: "α-bromo-p-xylene" → "1-
/// (bromomethyl)-4-methylbenzene", "α,α,α-trifluoro-m-toluidine", "β-nitrostyrene",
/// "α-chlorotoluene". (α is the carbon atom joined to the ring; a second one is α′.)
fn greek_methyl(w: &str) -> Option<String> {
    let low = w.to_lowercase();
    if !low.contains(['α', 'β']) || low.len() != w.len() {
        return None;
    }
    // The parent, the rest of its name, and the places of its methyl groups.
    const PARENTS: &[(&str, &str, &[usize])] = &[
        ("toluene", "benzene", &[1]),
        ("o-xylene", "benzene", &[1, 2]),
        ("m-xylene", "benzene", &[1, 3]),
        ("p-xylene", "benzene", &[1, 4]),
        ("mesitylene", "benzene", &[1, 3, 5]),
        ("o-toluic acid", "benzoic acid", &[2]),
        ("m-toluic acid", "benzoic acid", &[3]),
        ("p-toluic acid", "benzoic acid", &[4]),
        ("o-toluate", "benzoate", &[2]),
        ("m-toluate", "benzoate", &[3]),
        ("p-toluate", "benzoate", &[4]),
        ("o-toluidine", "aniline", &[2]),
        ("m-toluidine", "aniline", &[3]),
        ("p-toluidine", "aniline", &[4]),
        ("o-tolualdehyde", "benzaldehyde", &[2]),
        ("m-tolualdehyde", "benzaldehyde", &[3]),
        ("p-tolualdehyde", "benzaldehyde", &[4]),
        ("o-tolunitrile", "benzonitrile", &[2]),
        ("m-tolunitrile", "benzonitrile", &[3]),
        ("p-tolunitrile", "benzonitrile", &[4]),
        ("o-toluamide", "benzamide", &[2]),
        ("m-toluamide", "benzamide", &[3]),
        ("p-toluamide", "benzamide", &[4]),
        ("o-cresol", "phenol", &[2]),
        ("m-cresol", "phenol", &[3]),
        ("p-cresol", "phenol", &[4]),
        ("styrene", "", &[]),
    ];
    let (parent, base, methyls) = PARENTS.iter().filter(|p| low.ends_with(p.0)).max_by_key(|p| p.0.len())?;
    let head = &low[..low.len() - parent.len()];
    let ps = parts(head)?;
    let mut ring: Vec<Part> = Vec::new();
    let mut groups: Vec<Vec<String>> = vec![Vec::new(); methyls.len().max(2)];
    let vinyl = *parent == "styrene";
    for p in &ps {
        if p.at.is_empty() {
            return None;
        }
        let one = single(p)?;
        // (Atoms and simple groups only: what they stand on is one carbon atom.)
        if !SIMPLE.contains(&one.as_str()) && !COMPOUND.contains(&one.as_str()) && !one.starts_with('(') {
            return None;
        }
        for l in &p.at {
            if l.starts_with(['α', 'β']) {
                let primes = l.matches('\'').count();
                let k = if vinyl { usize::from(l.starts_with('β')) } else { primes };
                if vinyl && primes > 0 || !vinyl && (l.starts_with('β') || k >= methyls.len()) {
                    return None;
                }
                groups[k].push(one.clone());
            } else if ring_place(l) || l == "N" {
                ring.push(certain(&Part { at: vec![l.clone()], group: one.clone() })?);
            } else {
                return None;
            }
        }
    }
    let carried = |g: &[String], last: &str| -> String {
        // "trifluoromethyl", "bromomethyl", "bromodifluoromethyl".
        let mut done: Vec<String> = Vec::new();
        let mut text = String::new();
        for x in g {
            if done.contains(x) {
                continue;
            }
            done.push(x.clone());
            let n = g.iter().filter(|y| *y == x).count();
            text.push_str(&if n > 1 { format!("{}{x}", TIMES[n].0) } else if x.ends_with("yl") || x.ends_with("oxy") && x.len() > 7 { format!("({x})") } else { x.clone() });
        }
        format!("{text}{last}")
    };
    if vinyl {
        if groups[0].len() > 1 || groups[1].len() > 2 || groups[0].is_empty() && groups[1].is_empty() {
            return None;
        }
        let mut inner = Vec::new();
        for g in &groups[0] {
            inner.push(format!("1-{g}"));
        }
        if groups[1].len() == 2 && groups[1][0] == groups[1][1] {
            inner.push(format!("2,2-di{}", groups[1][0]));
        } else {
            inner.extend(groups[1].iter().map(|g| format!("2-{g}")));
        }
        ring.push(Part { at: vec!["1".into()], group: format!("({}ethenyl)", inner.join("-")) });
        return Some(format!("{}benzene", joined(&ring)));
    }
    for (k, place) in methyls.iter().enumerate() {
        if groups[k].len() > 3 {
            return None;
        }
        let group = if groups[k].is_empty() { "methyl".to_string() } else { format!("({})", carried(&groups[k], "methyl")) };
        ring.push(Part { at: vec![place.to_string()], group });
    }
    Some(format!("{}{base}", joined(&ring)))
}

/// The acid hydrogen atoms of an acid: how many, whether they are all alike, and on how many
/// atoms their groups are; `carbon` when all of these are carbon atoms.
#[derive(Clone, Copy, Default)]
pub(crate) struct AcidHydrogens {
    pub(crate) n: usize,
    pub(crate) alike: bool,
    pub(crate) centres: usize,
    carbon: bool,
}

pub(crate) fn acid_hydrogens(acid: &str) -> AcidHydrogens {
    let read = crate::names::name_to_structure(acid).or_else(|| read_as(acid, &crate::names::name_to_structure).map(|x| x.0));
    let Some(d) = read.map(|d| crate::formats::expand_labels(&d)) else { return AcidHydrogens::default() };
    let heavy = |a: usize| matches!(d.atoms[a].el, 8 | 16 | 34 | 52);
    let own: Vec<usize> = (0..d.atoms.len())
        .filter(|&a| heavy(a) && d.atoms[a].charge == 0 && d.implicit_h(a) == 1 && d.neighbors(a).len() == 1)
        .filter(|&a| {
            let c = d.neighbors(a)[0];
            matches!(d.atoms[c].el, 5 | 15 | 33) || d.bonds.iter().any(|b| (b.a == c || b.b == c) && b.order == 2 && heavy(b.other(c)))
        })
        .collect();
    let classes = crate::multiplic::atom_classes(&d);
    let mut centres: Vec<usize> = own.iter().map(|&a| d.neighbors(a)[0]).collect();
    centres.sort_unstable();
    centres.dedup();
    AcidHydrogens { n: own.len(), alike: own.iter().all(|&a| classes[a] == classes[own[0]]), centres: centres.len(), carbon: centres.iter().all(|&c| d.atoms[c].el == 6) }
}

/// How many groups an ester's words give: "diethyl", "O,O-diethyl", "monoethyl", "1-ethyl",
/// "O,O-diethyl O-(4-nitrophenyl)".
pub(crate) fn groups_of_ester(words: &str) -> usize {
    crate::phosphorus::split_words(&words.to_ascii_lowercase()).into_iter().map(groups_of_word).sum()
}

/// Groups an index names without a number in them.
const PLAIN: &[&str] = &[
    "methyl", "ethyl", "propyl", "butyl", "pentyl", "hexyl", "heptyl", "octyl", "nonyl", "decyl", "undecyl", "dodecyl", "tridecyl", "tetradecyl", "pentadecyl",
    "hexadecyl", "heptadecyl", "octadecyl", "nonadecyl", "eicosyl", "docosyl", "isopropyl", "isobutyl", "isopentyl", "isoamyl", "amyl", "neopentyl", "isooctyl",
    "isononyl", "isodecyl", "ethenyl", "vinyl", "allyl", "propargyl", "glycidyl", "phenyl", "tolyl", "cresyl", "naphthyl", "benzyl", "cyclopentyl", "cyclohexyl",
    "tert-butyl", "sec-butyl", "methallyl", "phenethyl", "lauryl", "myristyl", "cetyl", "palmityl", "stearyl", "isostearyl", "oleyl", "isotridecyl",
];

/// How many like groups an index means by "diethyl", "di-n-butyl" or "bis(2-ethylhexyl)"; none
/// for one group with others on it, "dichlorophenyl", or for "tetradecyl".
fn several_groups(word: &str) -> Option<usize> {
    if PLAIN.contains(&word) {
        return None;
    }
    let marked = [("bis", 2), ("tris", 3), ("tetrakis", 4), ("di", 2), ("tri", 3), ("tetra", 4)].iter().find(|m| word.strip_prefix(m.0).is_some_and(|r| r.trim_start_matches('-').starts_with(['(', '['])));
    let plain = || [("di", 2), ("tri", 3), ("tetra", 4)].iter().find(|m| word.strip_prefix(m.0).is_some_and(|r| r.starts_with('-') || PLAIN.contains(&r)));
    marked.copied().or_else(|| plain().copied()).map(|m| m.1)
}

/// Whether the text is one group in enclosing marks.
fn one_marked(text: &str) -> bool {
    let mut depth = 0i32;
    text.starts_with(['(', '[']) && text.char_indices().all(|(i, c)| {
        depth += i32::from(matches!(c, '(' | '[' | '{')) - i32::from(matches!(c, ')' | ']' | '}'));
        depth > 0 || i + c.len_utf8() == text.len()
    })
}

/// The place of an ester's group among the acid groups, "1-ethyl", "4-(1-methylethyl)"; none for a
/// number inside the group, "4-nitrophenyl".
pub(crate) fn acid_place(word: &str) -> Option<(&str, &str)> {
    let (at, rest) = word.split_once('-')?;
    let numbers = at.split(',').map(|l| l.trim_end_matches(['\'', '′'])).all(|l| (1..=2).contains(&l.len()) && l.chars().all(|c| c.is_ascii_digit()));
    (numbers && (PLAIN.contains(&rest) || one_marked(rest) || several_groups(rest).is_some_and(|n| n == at.split(',').count()))).then_some((at, rest))
}

/// The metal of two or more charges at the end of an index name, as the words of a salt have it,
/// and its charge: "calcium salt", "copper(2+) salt", "aluminum salt".
fn metal_salt(word: &str) -> Option<(String, usize)> {
    let metal = word.strip_suffix(" salt").filter(|_| !crate::smallacids::off())?;
    const ONE_CHARGE: [(&str, usize); 8] = [("calcium", 2), ("magnesium", 2), ("barium", 2), ("strontium", 2), ("zinc", 2), ("cadmium", 2), ("aluminum", 3), ("aluminium", 3)];
    const SEVERAL: [&str; 14] = ["iron", "copper", "lead", "tin", "cobalt", "nickel", "manganese", "chromium", "mercury", "cerium", "lanthanum", "bismuth", "palladium", "titanium"];
    if let Some(m) = ONE_CHARGE.iter().find(|x| x.0 == metal) {
        return Some((if metal == "aluminum" { "aluminium" } else { metal }.to_string(), m.1));
    }
    let (name, q) = metal.strip_suffix("+)")?.split_once('(')?;
    let q: usize = q.parse().ok().filter(|q| (2..=4).contains(q))?;
    SEVERAL.contains(&name).then(|| (format!("{name}({})", ["", "i", "ii", "iii", "iv"][q]), q))
}

/// Whether the end of an index name is water, "monohydrate", "hydrate".
fn water(word: &str) -> bool {
    word.strip_suffix("hydrate").is_some_and(|m| ["", "mono", "di", "tri", "tetra", "penta", "hexa", "hepta", "octa", "nona", "deca", "dodeca"].contains(&m))
}

/// The ion of an inorganic acid whose salts an index names by the acid: "Nitric acid, calcium salt".
fn inorganic_ion(acid: &str) -> Option<&'static str> {
    const IONS: [(&str, &str); 14] = [
        ("nitric", "nitrate"), ("nitrous", "nitrite"), ("sulfuric", "sulfate"), ("sulfurous", "sulfite"), ("phosphoric", "phosphate"), ("carbonic", "carbonate"), ("perchloric", "perchlorate"),
        ("chloric", "chlorate"), ("hypochlorous", "hypochlorite"), ("thiocyanic", "thiocyanate"), ("cyanic", "cyanate"), ("boric", "borate"), ("chromic", "chromate"), ("permanganic", "permanganate"),
    ];
    let word = acid.strip_suffix(" acid")?;
    IONS.iter().find(|x| x.0 == word).map(|x| x.1)
}

fn groups_of_word(word: &str) -> usize {
    if word.starts_with("mono") {
        return 1;
    }
    let bare = match word.split_once('-') {
        Some((at, rest)) if at.split(',').all(|l| matches!(l.trim_end_matches('\''), "o" | "s" | "p" | "n")) => rest,
        _ => acid_place(word).map_or(word, |x| x.1),
    };
    several_groups(bare).unwrap_or(1)
}

/// An index name with the parent first (CAS): "Benzene, 1-chloro-4-nitro-", "Acetic acid,
/// chloro-, ethyl ester", "Ethanamine, N,N-diethyl-, hydrochloride (1:1)". The prefixes go
/// back before the parent, and what follows them after it.
pub(crate) fn inverted(name: &str) -> Option<String> {
    let low = name.to_ascii_lowercase();
    let mut items: Vec<&str> = Vec::new();
    let mut depth = 0i32;
    let mut start = 0;
    let b = name.as_bytes();
    for i in 0..b.len() {
        match b[i] {
            b'(' | b'[' | b'{' => depth += 1,
            b')' | b']' | b'}' => depth -= 1,
            b',' if depth == 0 && b.get(i + 1) == Some(&b' ') => {
                items.push(name[start..i].trim());
                start = i + 2;
            }
            _ => {}
        }
    }
    items.push(name[start..].trim());
    // "Benzene, 1,1'-oxybis[3-phenoxy-": the parent goes inside the marks left open.
    if let ([parent, open], 1) = (&items[..], depth) {
        let inside = open.strip_suffix('-').filter(|t| t.contains("bis[") || t.contains("bis("))?;
        let shut = if inside.rfind('[') > inside.rfind('(') { ']' } else { ')' };
        let parent = parent.get(..1)?.to_ascii_lowercase() + &parent[1..];
        return parent.chars().all(|c| c.is_ascii_alphanumeric() || matches!(c, ' ' | '-' | ',')).then(|| format!("{inside}{}{parent}{shut}", if parent.starts_with(|c: char| c.is_ascii_digit()) { "-" } else { "" }));
    }
    // ("2-Butenedioic acid (2Z)-, dibutyl ester", "Boric acid (H3BO3), trimethyl ester": what an
    // index puts behind the parent.)
    let mut configured = "";
    if let Some((p, d)) = items[0].rsplit_once(' ').filter(|_| !crate::smallacids::off()) {
        if d.ends_with(")-") && d.starts_with('(') && descriptors(d).1.is_empty() {
            (items[0], configured) = (p, d);
        } else if p.ends_with("acid") && d.strip_prefix("(H").and_then(|f| f.strip_suffix(')')).is_some_and(|f| f.chars().all(|c| c.is_ascii_alphanumeric())) {
            items[0] = p;
        }
    }
    if items.len() < 2 && configured.is_empty() || depth != 0 || low.contains(';') {
        return None;
    }
    let mut parent = items[0].to_string();
    // ("[1,1'-Biphenyl]-4-amine, 3'-chloro-": a pair of rings in its marks.)
    let marked = parent.strip_prefix('[').is_some_and(|t| t.starts_with(|c: char| c.is_ascii_digit()));
    if !marked && !parent.starts_with(|c: char| c.is_ascii_alphanumeric()) || parent.contains(" (") {
        return None;
    }
    let mut prefix = String::new();
    let mut lead = configured.to_string();
    let mut esters: Vec<String> = Vec::new();
    let mut tail = String::new();
    let mut ends: Vec<(String, Vec<usize>)> = Vec::new();
    let mut ion: Option<(String, usize)> = None;
    for it in &items[1..] {
        let small = it.to_ascii_lowercase();
        // The ratio of a salt, "(1:1)", which the words say already.
        let bare = match small.find(" (").filter(|k| small[*k..].trim_end().ends_with(')') && small[*k..].contains(':')) {
            Some(k) => small[..k].trim().to_string(),
            None => small.clone(),
        };
        if descriptors(it).1.is_empty() && it.ends_with(")-") {
            lead.push_str(it);
        } else if it.ends_with('-') {
            if !prefix.is_empty() {
                return None;
            }
            let (d, rest) = descriptors(it);
            lead.push_str(d);
            prefix = rest.strip_suffix('-').unwrap_or(rest).to_string();
        } else if let Some(g) = bare.strip_suffix(" ester") {
            // "1,2-diethyl ester": the places of the acid groups. (Not in "2,2-dichloroethenyl
            // dimethyl ester", where the first group has them.)
            // (They are kept until it is known whether these are all of them.)
            let several = |_: &str| crate::smallacids::off();
            let g = match crate::readmore::lead(g) {
                Some((at, rest)) if several(rest) && at.iter().all(|l| l.chars().all(|c| c.is_ascii_digit())) && single(&Part { at: at.clone(), group: rest.to_string() }).is_some() && at.len() > 1 => rest.to_string(),
                _ => g.to_string(),
            };
            // ("S-methyl ester": the letter of an atom, not that of a secondary group.)
            let g = match g.split_once('-') {
                Some((at, rest)) if !crate::smallacids::off() && at.split(',').all(|l| matches!(l.trim_end_matches('\''), "s" | "se" | "te")) && it.starts_with(|c: char| c.is_ascii_uppercase()) => {
                    let at: Vec<String> = at.split(',').map(|l| l[..1].to_ascii_uppercase() + &l[1..]).collect();
                    format!("{}-{rest}", at.join(","))
                }
                _ => g,
            };
            esters.push(g);
        } else if let Some(x) = metal_salt(&bare).filter(|_| ion.is_none()) {
            let ratio = small[bare.len()..].trim().strip_prefix('(').and_then(|r| r.strip_suffix(')'));
            ends.push((format!("{} salt", x.0), ratio.map(|r| r.split(':').filter_map(|n| n.parse().ok()).collect()).unwrap_or_default()));
            ion = Some(x);
        } else if ["monohydrochloride", "monohydrobromide"].contains(&bare.as_str()) && !crate::smallacids::off() {
            ends.push((bare["mono".len()..].to_string(), Vec::new()));
        } else if water(&bare) && !crate::smallacids::off() || ["hydrochloride", "dihydrochloride", "hydrobromide", "sulfate", "hydrate", "monohydrate", "1-oxide", "n-oxide", "oxide", "1,1-dioxide", "sodium salt", "potassium salt", "disodium salt", "lithium salt", "ammonium salt", "monosodium salt", "monopotassium salt", "dipotassium salt", "trisodium salt", "tetrasodium salt", "tripotassium salt", "tetrapotassium salt", "dilithium salt", "diammonium salt", "acetate", "chloride", "bromide", "iodide"].contains(&bare.as_str()) {
            // "(1:1)", "(1:2:7)" after the last of them: how many of each there are.
            let ratio = small[bare.len()..].trim().strip_prefix('(').and_then(|r| r.strip_suffix(')'));
            ends.push((bare.clone(), ratio.map(|r| r.split(':').filter_map(|n| n.parse().ok()).collect()).unwrap_or_default()));
        } else {
            return None;
        }
    }
    let all: Option<Vec<usize>> = ends.last().map(|e| e.1.clone()).filter(|r| r.len() == ends.len() + 1);
    for (i, (word, own)) in ends.iter().enumerate() {
        tail.push(' ');
        let count = match &all {
            // ("Acetic acid, zinc salt, hydrate (2:1:2)": the water of one metal ion.)
            Some(r) if ends.len() > 1 && ion.is_some() && i > 0 => (r[1] == 1).then_some(r[i + 1]),
            Some(r) if ends.len() > 1 => (r[0] == 1).then_some(r[i + 1]),
            _ => (own.len() == 2 && own[0] == 1).then(|| own[1]),
        };
        // ("sodium salt (1:1)" of an acid with several hydrogen atoms: one of them is gone.)
        let metal = ["sodium salt", "potassium salt", "lithium salt", "cesium salt", "ammonium salt"].contains(&word.as_str());
        let more = ["hydrochloride", "hydrobromide", "hydrate", "chloride", "bromide", "iodide"].contains(&word.as_str());
        if let Some(n) = count.filter(|&n| (metal || more && n > 1) && !crate::smallacids::off()) {
            tail.push_str(["", "mono", "di", "tri", "tetra", "penta", "hexa", "hepta", "octa", "nona", "deca"].get(n)?);
        }
        tail.push_str(word);
    }
    if prefix.is_empty() && esters.is_empty() && tail.is_empty() && lead.is_empty() {
        return None;
    }
    // "Phosphine oxide, triphenyl-", "Benzoic acid, 4-amino-": the prefixes go on the first word.
    parent = parent.get(..1)?.to_ascii_lowercase() + &parent[1..];
    if parent.starts_with("n-") || parent.starts_with("l-") || parent.starts_with("d-") {
        parent = parent[..1].to_ascii_uppercase() + "-" + &parent[2..].to_ascii_lowercase();
    }
    // "Boronic acid, B-phenyl-", "Carbamic acid, N-phenyl-": the one atom they can be on.
    let plain = parent.to_ascii_lowercase();
    if plain == "boronic acid" || plain == "phosphonic acid" {
        prefix = prefix.strip_prefix("B-").or_else(|| prefix.strip_prefix("P-")).unwrap_or(&prefix).to_string();
        // ("P,P-diethyl ester": the one phosphorus atom.)
        if !prefix.ends_with("bis") && !crate::smallacids::off() {
            for e in &mut esters {
                *e = ["p,p-", "b,b-", "p-", "b-"].iter().find_map(|l| e.strip_prefix(l)).unwrap_or(e).to_string();
            }
        }
    }
    // "Phosphonic acid, P,P'-methylenebis-, P,P,P',P'-tetraethyl ester".
    if plain == "phosphonic acid" && prefix.ends_with("bis") && lead.is_empty() && !crate::smallacids::off() {
        let link = prefix.strip_suffix("bis")?;
        let link = link.strip_prefix("P,P'-").or_else(|| link.strip_prefix("P'-")).unwrap_or(link);
        let link = crate::phosphorus::bare(link);
        if esters.is_empty() {
            return Some(format!("({link})bis(phosphonic acid){tail}"));
        }
        // The letters say which acid each group is on; the acids keep the rest of their hydrogen.
        // (Four groups leave no choice: "tetrapropyl ester".)
        if let ([e], true) = (&esters[..], esters[0].starts_with("tetra")) {
            if !e.starts_with(|c: char| c == 'p') {
                return Some(format!("{e} ({link})bis(phosphonate){tail}"));
            }
        }
        let (mut words, mut letters) = (Vec::new(), 0);
        for e in &esters {
            let (at, group) = e.split_once('-').filter(|x| x.0.split(',').all(|l| l.trim_end_matches('\'') == "p"))?;
            letters += at.split(',').count();
            words.push(format!("{}-{group}", at.replace('p', "O")));
        }
        return Some(match letters {
            4 => format!("{} ({link})bis(phosphonate){tail}", words.join(" ")),
            1..=3 => format!("{} {}hydrogen ({link})bis(phosphonate){tail}", words.join(" "), ["", "tri", "di", ""][letters]),
            _ => return None,
        });
    }
    let multiplied = [("methylenebis", "methylene"), ("oxybis", "oxy"), ("dithiobis", "disulfanediyl"), ("thiobis", "sulfanediyl"), ("iminobis", "azanediyl"), ("sulfonylbis", "sulfonyl"), ("(1-methylethylidene)bis", "(propane-2,2-diyl)"), ("ethylenebis", "(ethane-1,2-diyl)"), ("(1,2-ethanediyl)bis", "(ethane-1,2-diyl)")].into_iter().find_map(|(e, l)| prefix.strip_suffix(e).map(|h| (h.to_string(), l)));
    let acid = if let Some((places, link)) = multiplied {
        // "Benzene, 1,1'-methylenebis-", "Phenol, 4,4'-(1-methylethylidene)bis-".
        let (at, more) = places.strip_suffix('-')?.rsplit_once('-').map_or((places.strip_suffix('-')?, ""), |(m, a)| (a, m));
        if !more.is_empty() || at.split(',').count() != 2 {
            return None;
        }
        let unit = match plain.as_str() {
            "ethanol" => "ethan-1-ol".to_string(),
            "ethanamine" => "ethan-1-amine".to_string(),
            "ethane" => return Some(format!("1-ethyl{}ethane", if link == "oxy" { "oxy" } else { return None })),
            _ => parent.clone(),
        };
        format!("{at}-{link}di({unit})")
    } else if prefix.is_empty() {
        parent.clone()
    } else {
        // (The hydro prefixes stay with the ring they are cited before.)
        let described = parent.starts_with("L-") || parent.starts_with("D-");
        if described { format!("{prefix}-{parent}") } else { set_before(&prefix, &parent) }
    };
    let mut out = format!("{lead}{acid}");
    // ("Acetic acid, calcium salt (2:1)": as many acids as the metal takes, without a hydrogen atom
    // left. Another ratio is of an acid salt, which these words do not say.)
    let last_word = tail.rsplit(' ').next().filter(|w| water(w)).map(|w| format!(" {w}")).unwrap_or_default();
    if let Some((metal, charge)) = &ion {
        let named: usize = esters.iter().map(|e| groups_of_ester(e)).sum();
        let free = acid_hydrogens(&out).n.checked_sub(named)?;
        let ratio = ends.iter().map(|e| &e.1).find(|r| !r.is_empty());
        let fits = match ratio.map(|r| &r[..]) {
            None => true,
            Some([a, b, ..]) => charge * b == a * free,
            _ => false,
        };
        if ends.iter().filter(|e| !water(&e.0)).count() != 1 || free == 0 || !fits {
            return None;
        }
        if let Some(anion) = inorganic_ion(&plain).filter(|_| esters.is_empty() && prefix.is_empty()) {
            return Some(format!("{metal} {anion}{last_word}"));
        }
    }
    // ("Nitrous acid, sodium salt")
    if let ([(word, _)], true, Some(anion)) = (&ends[..], esters.is_empty() && prefix.is_empty() && !crate::smallacids::off(), inorganic_ion(&plain)) {
        if let Some(metal) = word.strip_suffix(" salt").filter(|m| ["sodium", "potassium", "lithium", "ammonium"].contains(m) && acid_hydrogens(&out).n == 1) {
            return Some(format!("{metal} {anion}"));
        }
    }
    if !esters.is_empty() {
        let amino = || {
            let last = out.rsplit(|c: char| !c.is_ascii_lowercase()).next().unwrap_or("");
            // ("N-acetylglycine")
            let last = last.strip_prefix("acetyl").or_else(|| last.strip_prefix("benzoyl")).or_else(|| last.strip_prefix("methyl")).unwrap_or(last);
            let known = ["glycine", "alanine", "valine", "leucine", "isoleucine", "proline", "phenylalanine", "tyrosine", "serine", "threonine", "cysteine", "methionine", "lysine", "arginine", "histidine"];
            (known.contains(&last) && !crate::smallacids::off()).then(|| format!("{}ate", &out[..out.len() - 1])).or_else(|| (last == "tryptophan" && !crate::smallacids::off()).then(|| format!("{out}ate")))
        };
        // ("4,4'-Methylenedi(benzoic acid)" from "Benzoic acid, 4,4'-methylenebis-".)
        let in_marks = || out.strip_suffix("ic acid)").filter(|_| !crate::smallacids::off()).map(|h| format!("{h}ate)"));
        let stem = out.strip_suffix("ic acid").map(|h| format!("{h}ate")).or_else(in_marks).or_else(|| out.strip_suffix("ous acid").map(|h| format!("{h}ite"))).or_else(amino)?;
        // ("diphosphoric acid": its ion is the diphosphate.)
        let stem = match stem.strip_suffix("phosphorate").filter(|h| ["di", "tri", "pyro", "tripoly"].contains(h) || h.is_empty() && !crate::smallacids::off()) {
            Some(h) => format!("{h}phosphate"),
            None if stem == "phosphorite" && !crate::smallacids::off() => "phosphite".to_string(),
            None => stem,
        };
        // (An index says a salt apart, so an acid with fewer groups than hydrogen atoms keeps the
        // rest of these: "Phosphoric acid, diethyl ester".)
        // (Only the groups of the parent count: "Acetic acid, phosphono-, ethyl ester".)
        let named: usize = esters.iter().map(|e| groups_of_ester(e)).sum();
        let salt = tail.ends_with(" salt") || tail.ends_with("hydrate") && tail.contains(" salt ");
        let whole = if crate::smallacids::off() { AcidHydrogens::default() } else { acid_hydrogens(&out) };
        // (All groups of two acids joined: "Benzoic acid, 4,4'-oxybis-, 1,1'-diethyl ester".)
        let alone = if prefix.is_empty() || whole.n == 0 || out.ends_with(')') { whole } else { acid_hydrogens(&parent) };
        let (all, alike) = if alone.n > 0 && alone.n < whole.n { (alone.n, alone.centres == 1) } else { (whole.n, whole.alike) };
        let left = if salt { 0 } else { all.saturating_sub(named) };
        // ("1,4-dimethyl ester" of a diacid: all its groups. Of an acid with more of them, the numbers
        // say which ones.)
        if let ([e], true) = (&mut esters[..], left == 0) {
            if let Some((at, rest)) = acid_place(e).filter(|x| x.0.contains(',') && several_groups(x.1) == Some(x.0.split(',').count())) {
                if all == 0 || at.split(',').count() == all {
                    *e = rest.to_string();
                }
            }
        }
        let hydrogen = ["", "hydrogen ", "dihydrogen ", "trihydrogen ", "tetrahydrogen "].get(left)?;
        if left > 0 || salt && all > named {
            for e in &mut esters {
                *e = e.strip_prefix("mono").map_or(e.as_str(), |r| r.trim_start_matches('-')).to_string();
            }
            // ("1-ethyl ester" of an acid whose groups are alike: the number says nothing. Of one whose
            // groups are not, it is needed: "monomethyl ester" of itaconic acid says no one compound.)
            if alike {
                // ("Dimethyl ester" of an acid with four carboxy groups: which two?)
                if whole.carbon && named > 1 && left > 1 && !esters.iter().all(|e| crate::phosphorus::split_words(e).iter().all(|w| acid_place(w).is_some())) {
                    return None;
                }
                if let ([e], 1) = (&mut esters[..], named) {
                    if let Some(rest) = acid_place(e).filter(|x| x.0 == "1").map(|x| x.1.to_string()) {
                        *e = rest;
                    }
                }
            } else if whole.carbon && !esters.iter().all(|e| crate::phosphorus::split_words(e).iter().all(|w| acid_place(w).is_some())) {
                return None;
            }
        }
        // The descriptor stands before the acid, after the ester's groups.
        // ("Phosphorous acid, diethyl ester" is the diester that has its hydrogen atom on phosphorus.)
        let hydrogen = if stem == "phosphite" && named == 2 { "" } else { hydrogen };
        out = format!("{} {hydrogen}{stem}", esters.join(" "));
        // ("Phosphoric acid, diethyl ester, calcium salt (2:1)": "calcium diethyl phosphate".)
        if let Some((metal, _)) = &ion {
            return Some(format!("{metal} {out}{last_word}"));
        }
    }
    // ("2,4-Decadienoic acid, ethyl ester, (E,Z)-")
    if let Some(n) = crate::readstereo::polyene(&out, &|n| crate::names::name_to_structure(n)) {
        out = n;
    }
    Some(format!("{out}{tail}"))
}
