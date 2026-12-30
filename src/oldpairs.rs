//! Two or more like rings joined directly, as older papers, patents and catalogues write them,
//! put into the words the reader of ring assemblies knows (`assembly`):
//!
//! - the numbers of the joint in marks of their own: "[2,3']bipyridine" → "2,3'-bipyridine";
//! - the compound with the ending of a group: "[2,3']bipyridinyl-5-carboxylic acid" →
//!   "[2,3'-bipyridine]-5-carboxylic acid", "4,4'-dipyridyl" → "4,4'-bipyridine";
//! - a ring with double bonds of its own: "1,1'-bi(cyclohex-1-ene)" →
//!   "[1,1'-bi(cyclohexane)]-1,1'-diene";
//! - a ring with a suffix of its own: "2,2'-bi(indane-1,3-dione)" →
//!   "[2,2'-biindane]-1,1',3,3'-tetraone", "3,3'-bicoumarin";
//! - the double bond between the rings by a delta: "Δ2,2'-bi-1,3-dithiole".

use crate::assembly::NUMERALS;
use crate::rules::MULT;

/// The joint of an assembly: "2,3'", "1,1':4',1''".
struct Joint {
    /// Where the text begins that the new name takes the place of.
    from: usize,
    /// The numbers, with plain marks for primes and colons between the pairs.
    text: String,
    marks: Marks,
    /// A delta before the numbers: the rings are joined by a double bond.
    double: bool,
}

#[derive(PartialEq, Clone, Copy)]
enum Marks {
    /// "2,3'-bipyridine"
    None,
    /// "[2,3']bipyridine"
    Closed,
    /// "[2,3'-bipyridine]"
    Open,
}

/// What an older name says of each ring.
#[derive(Default)]
struct Ring {
    /// Its name as a compound: "pyridine", "1,3-dioxolane", "cyclohexane".
    parent: String,
    /// The double bond between the rings: "…ylidene".
    double: bool,
    /// The ending "yl" of a group.
    group: bool,
    /// The places of its own double bonds.
    enes: Vec<String>,
    /// A usual name with its own C=O groups: "coumarin" (`OXO`).
    usual: bool,
    /// The places and the word of its own suffix: ("1,3", "one"), with added hydrogen "1H".
    suffix: Option<(Vec<String>, Vec<String>, &'static str)>,
}

/// The name with one assembly written the way the reader knows it.
pub(crate) fn plain(name: &str) -> Option<String> {
    let low = name.to_ascii_lowercase();
    let words = NUMERALS.iter().enumerate().skip(2).map(|(k, w)| (k, *w)).chain([(2, "bis"), (2, "di")]);
    if let Some(new) = marks_to_front(name) {
        return Some(new);
    }
    if let Some(new) = two_groups(&low).or_else(|| biphenylyl(name, &low)).or_else(|| filled(&low)).or_else(|| diphenoquinone(name, &low)).or_else(|| on_one_atom(&low)).or_else(|| unnumbered(name, &low)) {
        return Some(new);
    }
    for (k, word) in words {
        for (at, _) in low.match_indices(word) {
            // (Cheap to refuse: a joint ends in a number, a prime or a mark.)
            if !low[..at].trim_end_matches('-').ends_with(|c: char| c.is_ascii_digit() || matches!(c, '\'' | '′' | '″' | '‴' | '’' | ']' | ')' | 'a' | 'b')) {
                continue;
            }
            if let Some(new) = one(name, &low, at, k, word).filter(|n| n != name) {
                return Some(new);
            }
        }
    }
    None
}

/// λ marks within the name of the ring that is doubled: "[1'λ⁶-2,2'-bi-1λ⁶,3-dithiole]" is
/// [1λ⁶,1′λ⁶-2,2′-bi-1,3-dithiole]. With no mark in front both rings have it, but where the
/// ending speaks of one ring alone: "[2,2'-bi-1λ⁶,3-dithiole]-1,1-dione".
fn marks_to_front(name: &str) -> Option<String> {
    if !name.contains('λ') {
        return None;
    }
    let raised = |c: char| c.is_ascii_digit() || "⁰¹²³⁴⁵⁶⁷⁸⁹".contains(c);
    let prime = |c: char| matches!(c, '\'' | '′');
    for (at, _) in name.match_indices("-bi") {
        let tail = &name[at + 3..];
        let len = if tail.starts_with('(') {
            tail.find(')').map(|e| e + 1).filter(|&e| tail[1..e].find('(').is_none())
        } else if tail.starts_with('-') {
            let word = tail[1..].find(|c: char| c.is_ascii_lowercase() && c != 'a' && c != 'b').map(|k| k + 1);
            word.map(|w| tail[w..].find(|c: char| !c.is_ascii_alphabetic()).map_or(tail.len(), |k| w + k))
        } else {
            None
        };
        let Some(len) = len else { continue };
        let (ring, rest) = tail.split_at(len);
        let from = name[..at].char_indices().rev().take_while(|&(_, c)| c.is_ascii_digit() || prime(c) || matches!(c, ',' | 'a' | 'b')).last().map_or(at, |x| x.0);
        let joint = &name[from..at];
        if !ring.contains('λ') || !joint.contains(',') {
            continue;
        }
        // The marks of the ring's own name, and the name without them.
        let (mut plain, mut own) = (String::new(), Vec::new());
        let mut left = ring;
        while let Some(k) = left.find('λ') {
            let place = left[..k].char_indices().rev().take_while(|&(_, c)| c.is_ascii_digit() || matches!(c, 'a' | 'b')).last()?.0;
            let n = left[k + 'λ'.len_utf8()..].chars().next().filter(|c| raised(*c))?;
            own.push((left[place..k].to_string(), n));
            plain.push_str(&left[..k]);
            left = &left[k + 'λ'.len_utf8() + n.len_utf8()..];
        }
        plain.push_str(left);
        // Those that stand in front already.
        let front = name[..from].strip_suffix('-').filter(|t| t.ends_with(raised)).map_or("", |t| {
            let start = t.char_indices().rev().take_while(|&(_, c)| raised(c) || prime(c) || matches!(c, ',' | 'λ' | 'a' | 'b')).last().map_or(t.len(), |x| x.0);
            if t[start..].contains('λ') { &t[start..] } else { "" }
        });
        let before = &name[..from - if front.is_empty() { 0 } else { front.len() + 1 }];
        let cited: Vec<&str> = rest.split(|c: char| !(c.is_ascii_digit() || prime(c) || matches!(c, 'a' | 'b'))).filter(|t| !t.is_empty()).collect();
        let primed = |l: &str| format!("{l}'");
        let is = |t: &str, l: &str| t.replace('′', "'") == l;
        let mut marks: Vec<String> = own.iter().map(|(l, n)| format!("{l}λ{n}")).collect();
        if front.is_empty() {
            let both = |l: &str| cited.iter().any(|t| is(t, &primed(l))) || !cited.iter().any(|t| is(t, l));
            marks.extend(own.iter().filter(|x| both(&x.0)).map(|(l, n)| format!("{l}'λ{n}")));
        } else {
            marks.extend(front.split(',').filter(|m| !own.iter().any(|(l, _)| m.strip_prefix(l.as_str()).is_some_and(|t| t.starts_with('λ')))).map(str::to_string));
        }
        return Some(format!("{before}{}-{joint}-bi{plain}{rest}", marks.join(",")));
    }
    None
}

/// The group of biphenyl by its usual name, "4-biphenylyl", and in marks also "(2-biphenyl)".
fn biphenylyl(name: &str, low: &str) -> Option<String> {
    let mut out = String::new();
    let mut done = 0;
    for (at, word) in low.match_indices("-biphenyl") {
        let place = low[..at].char_indices().rev().take_while(|(_, c)| c.is_ascii_digit() || matches!(c, '\'' | '′')).last().map_or(at, |x| x.0);
        let (from, l) = match low[..at].chars().next_back() {
            Some('o') if place == at => (at - 1, "2".to_string()),
            Some('m') if place == at => (at - 1, "3".to_string()),
            Some('p') if place == at => (at - 1, "4".to_string()),
            _ => (place, low[place..at].replace('′', "'")),
        };
        let (before, rest) = (&low[..from], &low[at + word.len()..]);
        let named = rest.strip_prefix("yl").is_some_and(|r| !r.starts_with("ene") && !r.starts_with("idene"));
        let marked = before.ends_with(['(', '[', '{']) && rest.starts_with([')', ']', '}']);
        if from < done || !(named || marked) || !["2", "3", "4", "2'", "3'", "4'"].contains(&l.as_str()) || !(before.is_empty() || before.ends_with(['-', '(', '[', '{', ' '])) {
            continue;
        }
        out += &format!("{}[1,1'-biphenyl]-{l}-yl", &name[done..from]);
        done = at + word.len() + if named { 2 } else { 0 };
    }
    // ("4-biphenylylboronic acid": in marks where no other word stands between.)
    (done > 0).then(|| out + &name[done..]).map(|new| unmarked_group(&new).unwrap_or(new))
}

/// "3,3',5,5'-tetra-tert-butyldiphenoquinone": the two rings joined by a double bond, numbered as
/// biphenyl is.
fn diphenoquinone(name: &str, low: &str) -> Option<String> {
    let head = ["-4,4'-diphenoquinone", "-4,4′-diphenoquinone", "diphenoquinone"].iter().find_map(|e| low.strip_suffix(e))?;
    let at_ring = |l: &str| l.starts_with(['2', '3', '5', '6']) || l.is_empty();
    let numbers = head.split(|c: char| !c.is_ascii_digit()).all(at_ring);
    (numbers && !head.contains(' ')).then(|| format!("{}[1,1'-bi(cyclohexylidene)]-2,2',5,5'-tetraene-4,4'-dione", &name[..head.len()]))
}

/// Every place of biphenyl that has no other group taken by one kind of group, whose numbers
/// are left out: "decafluorobiphenyl", "4,4'-dibromooctafluorobiphenyl",
/// "octafluoro-4,4'-biphenol".
fn filled(low: &str) -> Option<String> {
    const COUNTS: [(&str, usize); 5] = [("hexa", 6), ("hepta", 7), ("octa", 8), ("nona", 9), ("deca", 10)];
    if !low.contains("biphen") || !["fluoro", "chloro", "bromo"].iter().any(|g| low.contains(g)) {
        return None;
    }
    let plain = low.replace('′', "'").replace("[1,1'-biphenyl]", "biphenyl").replace("1,1'-biphenyl", "biphenyl");
    let (head, tail) = match plain.strip_suffix("-biphenol").and_then(|h| h.rsplit_once('-')) {
        Some((h, l)) => (h.to_string(), format!("-{l}-diol")),
        None => plain.split_once("biphenyl").map(|(h, t)| (h.trim_end_matches('-').to_string(), t.to_string()))?,
    };
    let (front, word, n) = COUNTS.iter().find_map(|(m, n)| {
        ["fluoro", "chloro", "bromo"].iter().find_map(|g| Some((head.strip_suffix(g)?.strip_suffix(m)?, format!("{m}{g}"), *n)))
    })?;
    let numbers = |t: &str| -> Vec<String> { t.split(|c: char| !(c.is_ascii_digit() || c == '\'')).filter(|l| l.starts_with(|c: char| c.is_ascii_digit())).map(str::to_string).collect() };
    let mut taken = numbers(front);
    taken.extend(numbers(&tail));
    let all: Vec<String> = (2..=6).flat_map(|l| [format!("{l}"), format!("{l}'")]).collect();
    let rest: Vec<String> = all.iter().filter(|l| !taken.contains(l)).cloned().collect();
    let simple = front.chars().all(|c| c.is_ascii_alphanumeric() || matches!(c, ',' | '-' | '\'')) && (tail.is_empty() || tail.starts_with('-'));
    if !simple || taken.iter().any(|l| !all.contains(l)) || rest.len() != n || taken.len() + n != all.len() {
        return None;
    }
    let front = if front.is_empty() || front.ends_with('-') { front.to_string() } else { format!("{front}-") };
    Some(format!("{front}{}-{word}{}{tail}", rest.join(","), if tail.is_empty() { "-1,1'-biphenyl" } else { "[1,1'-biphenyl]" }))
}

/// Two like groups that are the whole compound: "diphenyl", "dicyclohexyl", "4,4'-ditolyl",
/// "p,p'-bitolyl", "α,α'-dipyridyl".
fn two_groups(low: &str) -> Option<String> {
    match low {
        "diphenyl" => return Some("1,1'-biphenyl".to_string()),
        "dicyclohexyl" | "dicyclopentyl" | "dicyclobutyl" | "dicyclopropyl" => return Some(format!("1,1'-bi({}ane)", &low[2..low.len() - 2])),
        _ => {}
    }
    if let Some(greek) = ["dipyridyl", "bipyridyl", "dipyridine", "bipyridine"].iter().find_map(|w| low.strip_suffix(w)?.strip_suffix('-')) {
        let l = match greek.replace(['′', '’'], "'").as_str() {
            "α,α'" | "alpha,alpha'" => 2,
            "β,β'" | "beta,beta'" => 3,
            "γ,γ'" | "gamma,gamma'" => 4,
            _ => return None,
        };
        return Some(format!("{l},{l}'-bipyridine"));
    }
    let places = low.strip_suffix("bitolyl").or_else(|| low.strip_suffix("ditolyl"))?.strip_suffix('-')?;
    let l = match places.replace(['′', '’'], "'").as_str() {
        "2,2'" | "o,o'" => 2,
        "3,3'" | "m,m'" => 3,
        "4,4'" | "p,p'" => 4,
        _ => return None,
    };
    Some(format!("{l},{l}'-dimethyl-1,1'-biphenyl"))
}

/// Two like groups on one atom, each joined at the place the numbers say: "2,2'-dipyridylamine",
/// "3,3'-diindolylmethane".
fn on_one_atom(low: &str) -> Option<String> {
    let (places, rest) = low.split_once("-di")?;
    let (l, second) = places.split_once(',')?;
    if !l.chars().all(|c| c.is_ascii_digit()) || second.strip_suffix(['\'', '′', '’']) != Some(l) {
        return None;
    }
    let (group, atom) = ["amine", "methane", "methanol", "methanone"].iter().find_map(|a| Some((rest.strip_suffix(a)?, a)))?;
    let parent = ring(group, &[]).filter(|r| r.group && !r.double && r.enes.is_empty() && r.suffix.is_none())?.parent;
    Some(format!("di({}-{l}-yl){atom}", parent.strip_suffix('e').unwrap_or(&parent)))
}

/// An assembly without the numbers of its joint, where only one is meant: "bicyclohexylidene",
/// "bi-1-cyclohexen-1-yl", "bifluorenylidene", "2,3,4,5-tetrahydrobiphenyl".
fn unnumbered(name: &str, low: &str) -> Option<String> {
    low.match_indices("bi").find_map(|(at, _)| {
        let before = &low[..at];
        let hydro = before.trim_end_matches('-').ends_with("hydro");
        // (The last number may have a letter: "1,4'a-bifluorene".)
        let last = before.trim_end_matches('-').rsplit(['-', ',', '(', '[', ' ']).next().unwrap_or("");
        let numbered = last.starts_with(|c: char| c.is_ascii_digit()) && last.chars().count() < 6 || last.ends_with([']', ')']);
        if !(before.is_empty() || before.ends_with(['-', '(', '[', ' ']) || hydro) || numbered {
            return None;
        }
        let (ring, end) = ring_text(name, low, at + 2)?;
        let place = ring.strip_suffix("-yl").or_else(|| ring.strip_suffix("-ylidene")).and_then(|r| r.rsplit_once('-')).map(|x| x.1);
        let bonded = ["ylidene", "enyl", "ene"].iter().any(|e| ring.ends_with(e));
        let l = match place {
            Some(l) if ring.contains("cyclo") && l.chars().all(|c| c.is_ascii_digit()) => l,
            // (The compound with a hydrogen atom on each of the two.)
            _ if ring == "cyclopentadienyl" => "5",
            _ if ring.starts_with("cyclo") && bonded => "1",
            _ if ["fluorenyl", "fluorenylidene", "fluorene"].contains(&ring.as_str()) => "9",
            _ if ring == "phenyl" && hydro && !low[end..].starts_with(|c: char| c.is_ascii_alphabetic()) => "1",
            _ => return None,
        };
        let hyphen = if before.is_empty() || before.ends_with(['-', '(', '[', ' ']) { "" } else { "-" };
        Some(format!("{}{hyphen}{l},{l}'-{}", &name[..at], &name[at..]))
    })
}

fn one(name: &str, low: &str, at: usize, k: usize, word: &str) -> Option<String> {
    let joint = joint(name, at, k)?;
    let (written, mut end) = ring_text(name, low, at + word.len())?;
    // (For rows of two only: "bis(…)" with the ring in marks, and "di…yl" or "bis…yl" that ends
    // the name, or one of a few rings: "2,2'-dipyridine", but "2,2'-dioxane" is not two of
    // anything.)
    let two_rings = || ["pyridine", "quinoline", "isoquinoline", "thiophene", "furan", "pyrrole", "indole", "naphthalene"].contains(&written.as_str());
    // ("2,2'-dipyridyl-4,4'-dicarboxylic acid")
    let ends = end == low.len() || written == "pyridyl" && low[end..].strip_prefix('-').is_some_and(|t| t.starts_with(|c: char| c.is_ascii_digit()));
    if ["bis", "di"].contains(&word) && !(word == "bis" && low[at + 3..].starts_with(['(', '['])) && (joint.marks != Marks::None || !ends || !(written.ends_with("yl") || two_rings())) {
        return None;
    }
    let numbers: Vec<String> = joint.text.split([',', ':']).map(|l| l.replace('\'', "")).collect();
    let mut ring = ring(&written, &numbers)?;
    // ("4,4'-dioxolanyl": the "di" is the ring's own.)
    if word == "di" && ["1,2", "1,3", "1,4"].iter().any(|l| is_ring(&format!("{l}-di{}", ring.parent))) {
        return None;
    }
    // ("3,3'-bi(pyridin-2-one)": with the hydrogen that the ring's own name leaves out.)
    if let Some((places, added, "one" | "thione")) = &ring.suffix && added.is_empty() && !ring.usual {
        let h = left_out(&written, &ring.parent, places, &numbers)?;
        ring.suffix.as_mut()?.1 = h;
    }
    // ("4,4'-bis(methylthio)-1,1'-biphenyl" has two groups there and no two rings.)
    if word == "bis" && (low[at + 3..].starts_with(['(', '[']) && ring.group || !is_ring(&ring.parent)) {
        return None;
    }
    if joint.marks == Marks::Open {
        if !low[end..].starts_with([']', ')']) {
            return None;
        }
        end += 1;
    }
    let old = joint.marks == Marks::Closed || joint.double || ring.group || !ring.enes.is_empty() || ring.suffix.is_some() || matches!(word, "bis" | "di");
    if !old {
        return None;
    }
    let numeral = NUMERALS[k];
    let double = joint.double || ring.double;
    if double && k > 2 {
        return None;
    }
    let own = if double {
        let stem = match ring.parent.strip_suffix("ane").filter(|p| p.starts_with("cyclo")) {
            Some(p) => p,
            None => ring.parent.strip_suffix('e').unwrap_or(&ring.parent),
        };
        format!("{stem}ylidene")
    } else {
        ring.parent.clone()
    };
    let own = capital_h(&own);
    let bare = own.bytes().all(|c| c.is_ascii_lowercase()) && !own.starts_with("cyclo");
    let core = format!("{}-{numeral}{}", joint.text, if bare { own } else { format!("({own})") });
    let (mut head, mut tail) = (hydrogen_in_order(&name[..joint.from]), name[end..].to_string());
    // The same places on every ring: "1,3" → "1,1',3,3'".
    let everywhere = |ls: &[String]| -> String { ls.iter().flat_map(|l| (0..k).map(move |r| primed(l, r))).collect::<Vec<_>>().join(",") };
    let mut own_ends = String::new();
    if !ring.enes.is_empty() {
        own_ends += &format!("-{}-{}ene", everywhere(&ring.enes), MULT.get(ring.enes.len() * k)?);
    }
    if let Some((places, added, suffix)) = &ring.suffix {
        // (The compound alone: a suffix takes no other one after it.)
        if !(tail.is_empty() || tail.starts_with(' ')) {
            return None;
        }
        let h = if added.is_empty() { String::new() } else { format!("({})", added.iter().flat_map(|l| (0..k).map(move |r| format!("{}H", primed(l, r)))).collect::<Vec<_>>().join(",")) };
        own_ends += &format!("-{}{h}-{}{suffix}", everywhere(places), MULT.get(places.len() * k)?);
        // (The rings have to come out with the hydrogen atoms of their own name: "bi" is no double
        // bond, as "[3,3'-biindole]-2,2'-dione" alone would be read.)
        if matches!(*suffix, "one" | "thione") && !double && !ring.usual {
            let read = |n: &str| crate::names::name_to_structure(&capital_h(n)).map(|d| hydrogens(&d));
            let one = read(&written).or_else(|| read(&with_added(&written, added)?));
            if read(&format!("[{core}]{own_ends}"))? != one? * k as i32 - 2 * (k as i32 - 1) {
                return None;
            }
        }
    }
    let low_tail = tail.to_ascii_lowercase();
    let numbered = low_tail.strip_prefix('-').is_some_and(|t| t.starts_with(|c: char| c.is_ascii_digit()));
    // "…-1,1'-dien-4-ol", but "…-diene-4-carbonitrile".
    if own_ends.ends_with("ene") && numbered && low_tail[1..].split_once('-').is_some_and(|x| x.1.starts_with(['o', 'a', 'i', 'y'])) {
        own_ends.pop();
    }
    // A pair that stands as a group without the place it is joined at says nothing certain.
    if ring.group && (tail.starts_with([')', ']', '}'])) && !head.is_empty() {
        return None;
    }
    if tail.starts_with(|c: char| c.is_ascii_alphabetic()) {
        return None;
    }
    if !own_ends.is_empty() || numbered || !(head.is_empty() || head.ends_with(['-', '(', '[', '{', ' '])) {
        // "4-[1,4']bipiperidinyl-1'-yl-quinazoline": the group in marks of its own.
        if let Some((group, rest)) = numbered.then(|| group_end(&tail, outside(&head))).flatten().filter(|_| own_ends.is_empty()) {
            let (before, on) = head.split_at(marks_from(&head));
            return Some(format!("{before}({on}[{core}]{group}){rest}"));
        }
        return Some(format!("{head}[{core}]{own_ends}{tail}"));
    }
    if tail.starts_with('-') && !low_tail.starts_with("-n") {
        return None;
    }
    head.push_str(&core);
    head.push_str(&std::mem::take(&mut tail));
    Some(head)
}

/// Whether no mark is open at the end of a text.
fn outside(head: &str) -> bool {
    head.matches(['(', '[', '{']).count() == head.matches([')', ']', '}']).count()
}

/// "N-methylbiphenyl-4-amine", "N-(biphenyl-4-yl)biphenyl-4-carboxamide", "S-methyl
/// biphenyl-4-carbothioate": the numbers of the joint, and the marks round the pair.
pub(crate) fn numbers_in_biphenyl(name: &str) -> Option<String> {
    let low = name.to_ascii_lowercase();
    let mut out = String::new();
    let mut from = 0;
    for (at, w) in low.match_indices("biphenyl-") {
        let tail = &low[at + w.len()..];
        let places = tail.len() - tail.trim_start_matches(|c: char| c.is_ascii_digit() || matches!(c, ',' | '\'' | '′')).len();
        let suffix = tail[places..].strip_prefix('-').is_some_and(|t| t.starts_with(|c: char| c.is_ascii_alphabetic()));
        let head = &low[..at];
        if !tail.starts_with(|c: char| c.is_ascii_digit()) || !suffix || head.ends_with("1,1'-") || head.ends_with("1,1′-") {
            continue;
        }
        // (No hyphen between a group and the marks, but "N-biphenyl-4-yl…".)
        let cut = head
            .strip_suffix('-')
            .filter(|h| h.ends_with([')', ']', '}']) || h.chars().rev().take_while(|c| c.is_ascii_alphabetic()).count() > 1)
            .map_or(at, str::len);
        out.push_str(name.get(from..cut)?);
        out.push_str("[1,1'-biphenyl]");
        from = at + w.len() - 1;
    }
    (from > 0).then(|| format!("{out}{}", &name[from..]))
}

/// Marks round a group that has none, for a name that is not read without them:
/// "[2,2'-bithiophen]-5-ylboronic acid", "2',3'-dihydro[1,1'-biphenyl]-4-ylmethanol",
/// "[1,1'-biphenyl]-4-yl-methyl-propyl-amine", "4'-chloro-1,1'-biphenyl-4-yl(phenyl)methanone".
pub(crate) fn unmarked_group(name: &str) -> Option<String> {
    let low = name.to_ascii_lowercase();
    NUMERALS.iter().enumerate().skip(2).find_map(|(k, word)| {
        low.match_indices(word).find_map(|(at, _)| {
            let j = joint(name, at, k).filter(|j| j.marks != Marks::Closed && !j.double && outside(&name[..j.from]))?;
            let open = j.marks == Marks::Open;
            let end = if open { j.from + closing(&name[j.from..])? + 1 } else { ring_text(name, &low, at + word.len())?.1 };
            let pair = if open { name[j.from..end].to_string() } else { format!("[{}]", &name[j.from..end]) };
            let (group, rest) = group_end(name.get(end..)?, true)?;
            // ("…-4-yl-boronic acid": one group on the acid.)
            let rest = rest.strip_prefix('-').filter(|r| r.to_ascii_lowercase().starts_with("boronic ")).unwrap_or(rest);
            let (before, on) = name[..j.from].split_at(marks_from(&name[..j.from]));
            let new = format!("{before}({on}{pair}{group}){rest}");
            Some(crate::readwords::before(&new).unwrap_or(new))
        })
    })
}

/// Where the marks begin that a group with a pair of rings takes, `head` being the text before
/// the pair: right before the pair where a number says there how the group is joined, "4-",
/// "2-chloro-N-" or "2,6-bis-", or where the text is a group of its own, "(4-chlorophenyl)-"; and
/// otherwise before all that stands on the pair, "4'-methyl-", "(S)-2'-methoxy-",
/// "3,4-dihydro-2H-".
fn marks_from(head: &str) -> usize {
    let mut depth = 0i32;
    let level = head.char_indices().rev().find_map(|(i, c)| {
        depth += i32::from(matches!(c, ')' | ']' | '}')) - i32::from(matches!(c, '(' | '[' | '{'));
        (depth < 0 || depth == 0 && c == ' ').then(|| i + c.len_utf8())
    });
    let own = &head[level.unwrap_or(0)..];
    let descriptor = |d: &str| d.chars().all(|c| c.is_ascii_digit() || "RSEZMPrsa±+-−,'′".contains(c));
    let plain = own.strip_prefix('(').and_then(|r| r.split_once(")-")).filter(|x| descriptor(x.0)).map_or(own, |x| x.1);
    let last = own.strip_suffix('-').map(|o| o.rsplit('-').next().unwrap_or(o));
    let number = last.is_some_and(|l| ["di", "tri", "bis", "tris"].contains(&l) || !l.is_empty() && l.chars().all(|c| c.is_ascii_digit() || "NOSP,'′″abcdef".contains(c)));
    if plain.starts_with(|c: char| c.is_ascii_digit()) && !number { level.unwrap_or(0) } else { head.len() }
}

/// "-1'-yl-6,7-dimethoxy…" → ("-1'-yl", "-6,7-dimethoxy…"): the end of a group that a name
/// writes without marks round it. What follows keeps its hyphen, "-4-yl-methyl-propyl-amine"
/// having three groups on its nitrogen; but not in marks round more than the group, "(3-…-1'-yl-
/// propyl)". And "-4-ylboronic acid", outside such marks (`outside`).
fn group_end(tail: &str, outside: bool) -> Option<(&str, &str)> {
    let digits = tail.get(1..)?.find('-')? + 1;
    let end = digits + "-yl".len();
    if !tail[1..digits].chars().all(|c| c.is_ascii_digit() || matches!(c, '\'' | '′' | '″')) || !tail.get(digits..end)?.eq_ignore_ascii_case("-yl") {
        return None;
    }
    let rest = &tail[end..];
    if outside && (rest.starts_with(['(', '[', '{']) || rest.starts_with(|c: char| c.is_ascii_alphabetic()) && !["amine", "ene", "idene", "ium"].iter().any(|w| rest.to_ascii_lowercase().starts_with(w))) {
        return Some((&tail[..end], rest));
    }
    let after = rest.strip_prefix('-')?;
    // ("…-6-yl-amine" is the amine.)
    if after.to_ascii_lowercase().starts_with("amine") {
        return None;
    }
    Some((&tail[..end], if !outside && after.starts_with(|c: char| c.is_ascii_alphabetic()) && !after.starts_with("N-") { after } else { rest }))
}

/// "1'H-1H-" → "1H,1'H-": the hydrogen of both rings in one place.
fn hydrogen_in_order(head: &str) -> String {
    let token = |t: &str| -> Option<(String, usize)> {
        let l = t.strip_suffix(['H', 'h'])?;
        let n = l.trim_end_matches(['\'', '′']);
        (n.starts_with(|c: char| c.is_ascii_digit()) && n.chars().all(|c| c.is_ascii_digit() || matches!(c, 'a' | 'b'))).then(|| (n.to_string(), l[n.len()..].chars().count()))
    };
    let parts: Vec<&str> = head.strip_suffix('-').map(|h| h.rsplitn(3, '-').collect()).unwrap_or_default();
    if let [b, a, rest @ ..] = &parts[..] {
        if let (Some((n, 1)), Some((m, 0))) = (token(a), token(b)) {
            return format!("{}{m}H,{n}'H-", rest.first().map(|r| format!("{r}-")).unwrap_or_default());
        }
    }
    head.to_string()
}

/// A place on ring `r`, counted from 0: "3a" → "3'a".
fn primed(l: &str, r: usize) -> String {
    let n = l.find(|c: char| !c.is_ascii_digit()).unwrap_or(l.len());
    format!("{}{}{}", &l[..n], "'".repeat(r), &l[n..])
}

/// The numbers before the numeral of an assembly of `k` rings.
fn joint(name: &str, at: usize, k: usize) -> Option<Joint> {
    const DELTAS: [&str; 4] = ["Δ", "∆", "delta", "Delta"];
    const SUP: &str = "⁰¹²³⁴⁵⁶⁷⁸⁹";
    let whole = &name[..at];
    let head = whole.strip_suffix('-').unwrap_or(whole);
    let (mut from, mut inner, mut marks) = if head.ends_with([']', ')']) {
        let mut depth = 0i32;
        let open = head.char_indices().rev().find_map(|(i, c)| {
            depth += i32::from(matches!(c, ']' | ')' | '}')) - i32::from(matches!(c, '[' | '(' | '{'));
            (depth == 0).then_some(i)
        })?;
        (open, &head[open + 1..head.len() - 1], Marks::Closed)
    } else if head.len() < whole.len() {
        let is = |c: &char| c.is_ascii_digit() || matches!(c, ',' | ':' | ';' | '\'' | '′' | '″' | '‴' | '’' | 'a' | 'b') || SUP.contains(*c);
        let from = head.len() - head.chars().rev().take_while(is).map(char::len_utf8).sum::<usize>();
        (from, &head[from..], Marks::None)
    } else {
        return None;
    };
    let mut double = false;
    if let Some(d) = DELTAS.iter().find(|d| if marks == Marks::Closed { inner.starts_with(**d) } else { name[..from].ends_with(**d) }) {
        double = true;
        if marks == Marks::Closed {
            inner = &inner[d.len()..];
        } else {
            from -= d.len();
        }
    }
    if marks == Marks::None && name[..from].ends_with(['[', '(']) {
        from -= 1;
        marks = Marks::Open;
    }
    let mut text = String::new();
    for c in inner.chars() {
        match c {
            '′' | '’' => text.push('\''),
            '″' => text.push_str("''"),
            '‴' => text.push_str("'''"),
            ';' => text.push(':'),
            c => text.push(SUP.chars().position(|s| s == c).map_or(c, |d| char::from(b'0' + d as u8))),
        }
    }
    let place = |l: &str, r: usize| {
        let n = l.chars().take_while(char::is_ascii_digit).count();
        let rest: String = l[n..].chars().filter(|c| *c != '\'').collect();
        n > 0 && n < 3 && l.matches('\'').count() == r && (rest.is_empty() || rest == "a" || rest == "b")
    };
    let pairs: Vec<&str> = text.split(':').collect();
    let good = pairs.len() + 1 == k && pairs.iter().enumerate().all(|(r, p)| p.split_once(',').is_some_and(|(x, y)| place(x, r) && place(y, r + 1)));
    good.then_some(Joint { from, text, marks, double })
}

/// Where the mark closes that a text opens with.
fn closing(s: &str) -> Option<usize> {
    let mut depth = 0i32;
    s.char_indices().find_map(|(i, c)| {
        depth += i32::from(matches!(c, '[' | '(' | '{')) - i32::from(matches!(c, ']' | ')' | '}'));
        (depth == 0).then_some(i)
    })
}

/// The ring's own name after the numeral, and where it ends: "pyridinyl", "[1,3]dioxolanyl" (as
/// "1,3-dioxolanyl"), "(cyclohex-1-ene)", "-1-cyclohexen-1-yl", "benzo[b]thiophenyl".
fn ring_text(name: &str, low: &str, at: usize) -> Option<(String, usize)> {
    let letters = |k: usize| low[k..].find(|c: char| !c.is_ascii_lowercase()).map_or(low.len(), |i| k + i);
    let numbers = |t: &str| t.starts_with(|c: char| c.is_ascii_digit()) && t.chars().all(|c| c.is_ascii_digit() || matches!(c, ',' | 'h' | 'a' | 'b'));
    let mut text = String::new();
    let mut k = at;
    if low[k..].starts_with(['(', '[']) {
        let e = k + closing(&low[k..])?;
        let inner = &name[k + 1..e];
        if !numbers(&inner.to_ascii_lowercase()) {
            // (The locants of the ring in marks of their own: "[[1,3]dioxolanyl]".)
            let plain = inner.strip_prefix('[').and_then(|r| r.split_once(']')).filter(|(l, r)| numbers(l) && r.starts_with(|c: char| c.is_ascii_alphabetic())).map(|(l, r)| format!("{l}-{r}"));
            return Some((plain.unwrap_or_else(|| inner.to_string()).to_ascii_lowercase(), e + 1));
        }
        text = format!("{inner}-");
        k = e + 1;
    } else if low[k..].starts_with("-p-benzoquinone") {
        return Some(("p-benzoquinone".to_string(), k + "-p-benzoquinone".len()));
    } else if let Some(t) = low[k..].strip_prefix('-') {
        // "1,3-", "1h-", "1h-1,2,4-".
        let mut n = 0;
        while let Some(i) = t[n..].find('-').filter(|i| numbers(&t[n..n + i])) {
            n += i + 1;
        }
        if n == 0 {
            return None;
        }
        text.push_str(&t[..n]);
        k += 1 + n;
    }
    let mut e = letters(k);
    if e < k + 3 || &low[k..e] == "cyclo" {
        return None;
    }
    // "benzo[b]thiophenyl", "benzo[d][1,3]dioxolyl".
    let mut p = e;
    while low[p..].starts_with(['[', '(']) {
        p += closing(&low[p..])? + 1;
        let next = letters(p);
        if next > p {
            p = next;
            e = p;
        }
    }
    // The double bond of a carbocycle and the place it is joined at: "1-cyclohexen-1-yl".
    if low[k..e].contains("cyclo") && !low[k..e].ends_with("yl") {
        for ends in [&["en", "ene", "dien", "diene"][..], &["yl", "ylidene"][..]] {
            let Some(t) = low[e..].strip_prefix('-') else { break };
            let Some(i) = t.find('-').filter(|&i| numbers(&t[..i])) else { break };
            let from = e + 1 + i + 1;
            let to = letters(from);
            if ends.contains(&&low[from..to]) {
                e = to;
            }
        }
    }
    text.push_str(&low[k..e]);
    Some((text, e))
}

/// Rings that bring their own oxo groups, with the ring, its double bonds and the places.
const OXO: &[(&str, &str, &[&str], &[&str])] = &[
    ("coumarin", "1-benzopyran", &[], &["2"]),
    ("chromone", "1-benzopyran", &[], &["4"]),
    ("isocoumarin", "2-benzopyran", &[], &["1"]),
    ("1,4-naphthoquinone", "naphthalene", &[], &["1", "4"]),
    ("naphthoquinone", "naphthalene", &[], &["1", "4"]),
    ("1,2-naphthoquinone", "naphthalene", &[], &["1", "2"]),
    ("anthraquinone", "anthracene", &[], &["9", "10"]),
    ("9,10-anthraquinone", "anthracene", &[], &["9", "10"]),
    ("1,4-benzoquinone", "cyclohexane", &["2", "5"], &["1", "4"]),
    ("p-benzoquinone", "cyclohexane", &["2", "5"], &["1", "4"]),
    ("oxindole", "indoline", &[], &["2"]),
    ("2-oxindole", "indoline", &[], &["2"]),
    ("isatin", "indoline", &[], &["2", "3"]),
    ("phthalimide", "isoindoline", &[], &["1", "3"]),
];

/// The short stems of the rings whose groups are not named after the whole ring.
const STEMS: &[(&str, &str)] = &[
    ("pyrid", "pyridine"),
    ("thien", "thiophene"),
    ("fur", "furan"),
    ("naphth", "naphthalene"),
    ("anthr", "anthracene"),
    ("phenanthr", "phenanthrene"),
    ("quinol", "quinoline"),
    ("isoquinol", "isoquinoline"),
    ("piperid", "piperidine"),
    ("pyrimid", "pyrimidine"),
    ("pyridaz", "pyridazine"),
    ("pyraz", "pyrazine"),
    ("benzothien", "1-benzothiophene"),
    ("benzofur", "1-benzofuran"),
    ("indan", "indane"),
    ("chroman", "chromane"),
    ("isochroman", "isochromane"),
    ("thiochroman", "thiochromane"),
];

/// What the ring's own text says. `joints` are the numbers it is joined at.
fn ring(text: &str, joints: &[String]) -> Option<Ring> {
    let mut out = Ring::default();
    if text == "phenyl" {
        out.parent = text.to_string();
        return Some(out);
    }
    let mut stem = text;
    if let Some(s) = text.strip_suffix("ylidene").or_else(|| text.strip_suffix("yliden")) {
        (stem, out.double, out.group) = (s, true, true);
    } else if let Some(s) = text.strip_suffix("yl") {
        (stem, out.group) = (s, true);
    }
    // "1H-indol-3-yl": the place it is joined at, which the joint gives as well.
    if out.group {
        if let Some((s, l)) = stem.strip_suffix('-').and_then(|s| s.rsplit_once('-')) {
            if !joints.iter().all(|j| j == l) {
                return None;
            }
            stem = s;
        }
    }
    if let Some((_, parent, enes, oxo)) = OXO.iter().find(|x| x.0 == text || out.group && x.0.strip_suffix('e').unwrap_or(x.0) == stem) {
        out.parent = parent.to_string();
        out.enes = enes.iter().map(|x| x.to_string()).collect();
        out.suffix = Some((oxo.iter().map(|x| x.to_string()).collect(), Vec::new(), "one"));
        out.usual = true;
        return Some(out);
    }
    if !out.group {
        if let Some((ring, places, added, word)) = own_suffix(text) {
            out.suffix = Some((places, added, word));
            stem = ring;
        }
    }
    if let Some((parent, enes)) = own_double_bonds(stem) {
        out.parent = parent;
        out.enes = enes;
        return Some(out);
    }
    if !out.group && out.suffix.is_none() {
        out.parent = stem.to_string();
        return Some(out);
    }
    // ("cyclohexyl", "adamantyl"; but "dithiolyl" is no group of dithiolane.)
    let ane = !["ol", "in", "et", "ep", "ir"].iter().any(|e| stem.ends_with(e));
    let tries = STEMS.iter().filter(|x| x.0 == stem).map(|x| x.1.to_string()).chain([format!("{stem}e"), stem.to_string()]).chain(ane.then(|| format!("{stem}ane")));
    out.parent = tries.into_iter().find(|n| is_ring(n))?;
    Some(out)
}

/// "1h-indole" of a text in small letters as "1H-indole".
fn capital_h(text: &str) -> String {
    let c: Vec<char> = text.chars().collect();
    (0..c.len()).map(|i| if c[i] == 'h' && i > 0 && c[i - 1].is_ascii_digit() && c.get(i + 1) == Some(&'-') { 'H' } else { c[i] }).collect()
}

/// How many hydrogen atoms a compound has.
fn hydrogens(d: &crate::doc::Doc) -> i32 {
    let d = crate::formats::expand_labels(d);
    (0..d.atoms.len()).map(|i| d.implicit_h(i)).sum()
}

/// "pyridin-2-one" with added hydrogen at 1: "pyridin-2(1H)-one".
fn with_added(text: &str, added: &[String]) -> Option<String> {
    let (before, after) = text.rsplit_once('-')?;
    Some(format!("{before}({})-{after}", added.iter().map(|l| format!("{l}H")).collect::<Vec<_>>().join(",")))
}

/// The hydrogen that the name of a ring with C=O groups leaves out: "pyridin-2-one" is
/// "pyridin-2(1H)-one", "1H-indol-2-one", joined at 3, is "1H-indol-2(3H)-one", and
/// "indane-1,3-dione" has none to add. `None` where it is not found.
fn left_out(text: &str, parent: &str, places: &[String], joints: &[String]) -> Option<Vec<String>> {
    let read = |n: &str| crate::names::name_to_structure(&capital_h(n));
    let Some(whole) = read(text) else {
        let at = vec![joints.first().filter(|j| joints.iter().all(|x| x == *j))?.clone()];
        return read(&with_added(text, &at)?).map(|_| at);
    };
    let n = hydrogens(&whole) - hydrogens(&read(parent)?) + places.len() as i32;
    if n <= 0 {
        return Some(Vec::new());
    }
    let of = |ls: &[usize]| ls.iter().map(usize::to_string).collect::<Vec<_>>();
    let fits = |ls: &[usize]| with_added(text, &of(ls)).and_then(|t| read(&t)).is_some_and(|d| crate::names::same_structure(&d, &whole));
    match n {
        // (The atom the rings are joined at first.)
        1 => joints.first().and_then(|j| j.parse().ok()).into_iter().chain(1..=10).find(|&l| fits(&[l])).map(|l| of(&[l])),
        2 => (1..=8).flat_map(|a| (a + 1..=8).map(move |b| [a, b])).find(|ls| fits(ls)).map(|ls| of(&ls)),
        _ => None,
    }
}

/// Whether a name is that of a ring or ring system alone.
fn is_ring(name: &str) -> bool {
    let Some(d) = crate::names::name_to_structure(&capital_h(name)).map(|d| crate::formats::expand_labels(&d)) else { return false };
    let rings: std::collections::HashSet<usize> = crate::chem::sssr(&d).into_iter().flatten().collect();
    d.atoms.len() > 2 && rings.len() == d.atoms.len() && d.fragments().len() == 1 && d.atoms.iter().all(|a| a.charge == 0)
}

/// "indane-1,3-dione" → ("indane", ["1", "3"], [], "one"), "pyridin-2(1H)-one" → ("pyridin",
/// ["2"], ["1"], "one").
fn own_suffix(text: &str) -> Option<(&str, Vec<String>, Vec<String>, &'static str)> {
    const WORDS: [&str; 5] = ["one", "ol", "amine", "thiol", "thione"];
    let (head, word) = text.rsplit_once('-')?;
    let (ring, places) = head.rsplit_once('-')?;
    let (places, added) = match places.split_once('(') {
        Some((l, h)) => (l, h.strip_suffix("h)")?),
        None => (places, ""),
    };
    let ls: Vec<String> = places.split(',').map(str::to_string).collect();
    if !ls.iter().all(|l| !l.is_empty() && l.chars().all(|c| c.is_ascii_digit())) || !added.chars().all(|c| c.is_ascii_digit()) || !added.is_empty() && ls.len() > 1 {
        return None;
    }
    let count = MULT.get(ls.len()).filter(|_| ls.len() > 1).copied().unwrap_or("");
    let word = WORDS.into_iter().find(|w| word.strip_prefix(count) == Some(w))?;
    Some((ring, ls, Some(added.to_string()).filter(|a| !a.is_empty()).into_iter().collect(), word))
}

/// The saturated ring and the places of the double bonds of a carbocycle: "cyclohex-1-en",
/// "1-cyclohexene", "cyclohexa-1,3-diene", "1,3-cyclohexadiene", "cyclohexene",
/// "bicyclo[2.2.1]hept-5-ene", "2-norbornene".
fn own_double_bonds(text: &str) -> Option<(String, Vec<String>)> {
    let t = text.strip_suffix('e').unwrap_or(text).strip_suffix("en")?;
    let (t, count) = match t.strip_suffix("tri").map(|t| (t, 3)).or_else(|| t.strip_suffix("di").map(|t| (t, 2))) {
        Some(x) => x,
        None => (t, 1),
    };
    let numbers = |l: &str| -> Option<Vec<String>> {
        let v: Vec<String> = l.split(',').map(str::to_string).collect();
        (v.len() == count && v.iter().all(|x| !x.is_empty() && x.chars().all(|c| c.is_ascii_digit()))).then_some(v)
    };
    let (mut ring, mut places) = (t, None);
    if let Some((r, l)) = t.strip_suffix('-').and_then(|t| t.rsplit_once('-')) {
        (ring, places) = (r, Some(numbers(l)?));
    } else if let Some((l, r)) = t.split_once('-') {
        (ring, places) = (r, Some(numbers(l)?));
    }
    let ring = if count > 1 { ring.strip_suffix('a').unwrap_or(ring) } else { ring };
    const CHAINS: [&str; 10] = ["prop", "but", "pent", "hex", "hept", "oct", "non", "dec", "undec", "dodec"];
    let parent = if ring == "norborn" {
        "bicyclo[2.2.1]heptane".to_string()
    } else if let Some(c) = ring.strip_prefix("cyclo") {
        CHAINS.contains(&c).then(|| format!("{ring}ane"))?
    } else {
        // "bicyclo[2.2.1]hept"
        let (cage, c) = ring.rsplit_once([']', ')'])?;
        (["bicyclo", "tricyclo"].iter().any(|b| cage.starts_with(b)) && CHAINS.contains(&c)).then(|| format!("{ring}ane"))?
    };
    let usual: &[&str] = match (count, ring) {
        (1, "norborn") => &["2"],
        (2, "norborn") => &["2", "5"],
        (1, r) if r.starts_with("cyclo") => &["1"],
        (2, "cyclopent") => &["1", "3"],
        _ => &[],
    };
    let places = places.or_else(|| (usual.len() == count).then(|| usual.iter().map(|x| x.to_string()).collect()))?;
    Some((parent, places))
}

#[cfg(test)]
mod tests {
    use crate::{formats, names};

    /// Older ways to write two or more like rings joined, each with the structure it means.
    #[test]
    fn older_names_of_ring_pairs() {
        let mut wrong = Vec::new();
        for (name, smiles) in [
            // "Biphenyl" without the numbers of its joint, and a group on a nitrogen or sulfur atom.
            ("N-methylbiphenyl-4-amine", "CNc1ccc(cc1)-c1ccccc1"),
            ("N,N-dimethyl-biphenyl-2-carboxamide", "CN(C)C(=O)c1ccccc1-c1ccccc1"),
            ("N-(biphenyl-4-yl)biphenyl-4-amine", "c1ccccc1-c1ccc(cc1)Nc1ccc(cc1)-c1ccccc1"),
            ("S-ethyl biphenyl-4-carbothioate", "CCSC(=O)c1ccc(cc1)-c1ccccc1"),
            ("2'-dicyclohexylphosphino-2,6-dimethoxybiphenyl", "COc1cccc(OC)c1-c1ccccc1P(C1CCCCC1)C1CCCCC1"),
            // The parent first, as in an index.
            ("[1,1'-Biphenyl]-4-amine, 3'-chloro-", "Nc1ccc(cc1)-c1cccc(Cl)c1"),
            ("[2,2'-Bipyridine]-4-carboxylic acid, 5'-methyl-, ethyl ester", "CCOC(=O)c1ccnc(c1)-c1ccc(C)cn1"),
            // The numbers in brackets of their own, the compound with the ending of a group.
            ("5-chloro-[2,3']bipyridinyl", "Clc1ccc(nc1)-c1cccnc1"),
            ("6-methyl-2,3'-bipyridyl", "Cc1cccc(n1)-c1cccnc1"),
            ("[2,2']bithiophenyl-5-carboxylic acid", "OC(=O)c1ccc(s1)-c1cccs1"),
            ("3',6'-dihydro-2'H-[2,4']bipyridinyl-1'-carboxylic acid methyl ester", "COC(=O)N1CCC(=CC1)c1ccccn1"),
            ("4-[1,4']bipiperidinyl-1'-yl-6-chloroquinazoline", "Clc1ccc2ncnc(c2c1)N1CCC(CC1)N1CCCCC1"),
            ("[3,3']bithiophenyl-4-ylboronic acid", "OB(O)c1cscc1-c1ccsc1"),
            ("1'H-1H-[2,3']biindolyl", "c1ccc2[nH]cc(c2c1)-c1cc2ccccc2[nH]1"),
            ("[1,1';4',1'']terphenyl-4-carbonitrile", "N#Cc1ccc(cc1)-c1ccc(cc1)-c1ccccc1"),
            ("[1,1'-bicyclohexyl]-4,4'-diol", "OC1CCC(CC1)C1CCC(O)CC1"),
            ("5,5'-dibromo-2,2'-dithienyl", "Brc1ccc(s1)-c1ccc(Br)s1"),
            ("6,6'-dimethyl-2,2'-dipyridine", "Cc1cccc(n1)-c1cccc(C)n1"),
            ("2,2'-bispyridyl", "c1ccnc(c1)-c1ccccn1"),
            ("[1,1'-biphenyl]-4-yl-methyl-propyl-amine", "CCCN(C)c1ccc(cc1)-c1ccccc1"),
            ("4'-methyl-[2,2'-bipyridin]-4-ylmethanol", "OCc1ccnc(c1)-c1cc(C)ccn1"),
            ("4'-methyl-[2,2']bipyridinyl-4-yl-methanol", "OCc1ccnc(c1)-c1cc(C)ccn1"),
            ("2',3',4',5'-tetrahydro-[1,1'-biphenyl]-4-ylacetic acid", "OC(=O)Cc1ccc(cc1)C1=CCCCC1"),
            ("1H,1'H-[3,3'-biindol]-2-ylmethanol", "OCc1[nH]c2ccccc2c1-c1c[nH]c2ccccc12"),
            ("4'-methoxy-1,1'-biphenyl-4-ylboronic acid", "COc1ccc(cc1)-c1ccc(cc1)B(O)O"),
            ("4'-methyl-[1,1'-biphenyl]-4-yl-boronic acid", "Cc1ccc(cc1)-c1ccc(cc1)B(O)O"),
            ("4'-chloro-[1,1'-biphenyl]-4-yl(phenyl)methanone", "Clc1ccc(cc1)-c1ccc(cc1)C(=O)c1ccccc1"),
            ("3-[1,1'-biphenyl]-4-yl-1-methyl-1H-indole", "Cn1cc(c2ccccc12)-c1ccc(cc1)-c1ccccc1"),
            ("[1,1'-biphenyl]-4-yl-(4-chlorophenyl)-methanone", "O=C(c1ccc(Cl)cc1)c1ccc(cc1)-c1ccccc1"),
            ("3,3'-bisindole", "c1ccc2c(c1)[nH]cc2-c1c[nH]c2ccccc12"),
            ("3,3'-ditolyl", "Cc1cccc(c1)-c1cccc(C)c1"),
            ("dicyclopentyl", "C1CCCC1C1CCCC1"),
            ("α,α'-dipyridyl", "c1ccnc(c1)-c1ccccn1"),
            ("2,2'-dipyridyl-4,4'-dicarboxylic acid", "OC(=O)c1ccnc(c1)-c1cc(ccn1)C(O)=O"),
            // The group of biphenyl by its usual name; every place taken by one kind of atom.
            ("N-(4-biphenylyl)acetamide", "CC(=O)Nc1ccc(cc1)-c1ccccc1"),
            ("4-biphenylylacetic acid", "OC(=O)Cc1ccc(cc1)-c1ccccc1"),
            ("4-biphenylylboronic acid", "OB(O)c1ccc(cc1)-c1ccccc1"),
            ("3,3',5,5'-tetramethyldiphenoquinone", "O=C1C(C)=CC(C=C1C)=C1C=C(C)C(=O)C(C)=C1"),
            ("(2-biphenyl)dicyclohexylphosphine", "C1CCCCC1P(C1CCCCC1)c1ccccc1-c1ccccc1"),
            ("decafluorobiphenyl", "Fc1c(F)c(F)c(c(F)c1F)-c1c(F)c(F)c(F)c(F)c1F"),
            ("4,4'-dibromooctafluorobiphenyl", "Fc1c(F)c(Br)c(F)c(F)c1-c1c(F)c(F)c(Br)c(F)c1F"),
            ("octafluoro-4,4'-biphenol", "Oc1c(F)c(F)c(c(F)c1F)-c1c(F)c(F)c(O)c(F)c1F"),
            // Rings with the hydrogen of their own word.
            ("3,3'-biindoline", "C1C(c2ccccc2N1)C1CNc2ccccc12"),
            ("[3,3'-biindolin]-2-one", "O=C1Nc2ccccc2C1C1CNc2ccccc12"),
            ("2,2'-bichroman", "C1CC(Oc2ccccc12)C1CCc2ccccc2O1"),
            ("1,1'-biindane", "C1(CCc2ccccc12)C1CCc2ccccc12"),
            ("4,4'-bi-4H-pyran", "C1(C=COC=C1)C1C=COC=C1"),
            ("2,2'-bis(2-oxazoline)", "C1COC(=N1)C1=NCCO1"),
            // Double bonds and suffixes of each ring.
            ("1,1'-bi(cyclohex-1-ene)", "C1CCCC=C1C1=CCCCC1"),
            ("bi-1-cyclohexen-1-yl", "C1CCCC=C1C1=CCCCC1"),
            ("1,1'-bi(cyclopenta-2,4-dien-1-ylidene)", "C1(=C2C=CC=C2)C=CC=C1"),
            ("5,5'-bi-2-norbornene", "C1(CC2C=CC1C2)C1CC2C=CC1C2"),
            ("2,2'-bi(indane-1,3-dione)", "O=C1C(C(=O)c2ccccc12)C1C(=O)c2ccccc2C1=O"),
            ("7,7'-dihydroxy-3,3'-bicoumarin", "O=C1Oc2cc(O)ccc2C=C1C1=Cc2ccc(O)cc2OC1=O"),
            ("2,2'-bi-1,4-naphthoquinone", "O=C1C=C(C(=O)c2ccccc12)C1=CC(=O)c2ccccc2C1=O"),
            ("5,5'-bi(pyridin-2(1H)-one)", "O=C1NC=C(C=C1)C1=CNC(=O)C=C1"),
            ("3,3'-bi(pyridin-2-one)", "O=C1NC=CC=C1C1=CC=CNC1=O"),
            ("3,3'-bi(1H-indol-2-one)", "O=C1Nc2ccccc2C1C1C(=O)Nc2ccccc12"),
            ("2,2'-bi(1-benzothiophen-3-one)", "O=C1C(Sc2ccccc12)C1Sc2ccccc2C1=O"),
            ("5,5'-bi(pyrimidine-2,4-dione)", "O=C1NC=C(C(=O)N1)C1=CNC(=O)NC1=O"),
            ("3,3'-bicoumarinyl", "O=C1Oc2ccccc2C=C1C1=Cc2ccccc2OC1=O"),
            ("bicyclopentadienyl", "C1=CC=CC1C1C=CC=C1"),
            // Two groups on one atom, and a pair as a ligand.
            ("2,2'-dipyridylamine", "N(c1ccccn1)c1ccccn1"),
            ("3,3'-diindolylmethane", "C(c1c[nH]c2ccccc12)c1c[nH]c2ccccc12"),
            ("2,6-bis-[2,2']bipyridinyl-6-yl-pyridine", "c1ccnc(c1)-c1cccc(n1)-c1cccc(n1)-c1cccc(n1)-c1ccccn1"),
            ("methyl 2'-chloro-[1,1']biphenyl-4-ylacetate", "COC(=O)Cc1ccc(cc1)-c1ccccc1Cl"),
            // The double bond between the rings.
            ("bicyclohexylidene", "C1CCCCC1=C1CCCCC1"),
            ("[9,9']bifluorenylidene", "C1(=C2c3ccccc3-c3ccccc23)c2ccccc2-c2ccccc12"),
            ("Δ2,2'-bi-1,3-dithiole", "C1=CSC(S1)=C1SC=CS1"),
            ("[Δ3,3'-biindoline]-2,2'-dione", "O=C1Nc2ccccc2C1=C1C(=O)Nc2ccccc12"),
        ] {
            let want = formats::expand_labels(&formats::parse_smiles(smiles).unwrap());
            match names::typed_name(name).ok() {
                Some(d) if names::same_structure(&formats::expand_labels(&d), &want) => {}
                Some(d) => wrong.push(format!("{name} reads as {}", formats::write_smiles(&d))),
                None => wrong.push(format!("{name} is not read")),
            }
        }
        assert!(wrong.is_empty(), "{}", wrong.join("\n"));
    }

    /// The double prime typed as a straight double quote.
    #[test]
    fn straight_quotes_after_a_place() {
        for (typed, plain) in [
            ("2,2':6',2\"-terpyridine", "2,2':6',2''-terpyridine"),
            ("3'-chloro-1,1':4',1\"-terphenyl", "3'-chloro-1,1':4',1''-terphenyl"),
            ("4,4',4\"-nitrilotribenzoic acid", "4,4',4''-nitrilotribenzoic acid"),
            ("N,N',N\"-trimethylbenzene-1,3,5-tricarboxamide", "N,N',N''-trimethylbenzene-1,3,5-tricarboxamide"),
            ("4',4\"\"-(1,4-phenylene)bis(2,2':6',2\"-terpyridine)", "4',4''''-(1,4-phenylene)bis(2,2':6',2''-terpyridine)"),
        ] {
            let (a, b) = (crate::names::typed_name(typed), crate::names::typed_name(plain));
            assert!(matches!((&a, &b), (Ok(a), Ok(b)) if crate::names::same_structure(a, b)), "{typed}");
        }
        // (Quotes round a name are none.)
        assert_eq!(crate::names::even_letters("\"benzene\""), "\"benzene\"");
    }

    /// Names that hold no such pair, or do not say where it stands, are left as they are.
    #[test]
    fn other_names_are_left_alone() {
        for name in [
            "4,4'-bis(methylthio)-1,1'-biphenyl",
            "[1,1'-biphenyl]-4-carboxylic acid",
            "2,2'-bipyridine",
            "[1,1'-bi(cyclohexane)]-1,1'-diene",
            "bicyclo[2.2.1]heptane",
            "1,1'-bi(bicyclo[1.1.1]pentane)",
            "4-([2,2']bipyridinyl)benzoic acid",
            "di(pyridin-2-yl)amine",
            "2,2'-dipyridyl disulfide",
            "4,4'-dioxolanyl",
            "2,2'-dithiolyl",
            "4,4'-dimethylaminoazobenzene",
            "octafluorobiphenyl",
            "3,3'-bi(indol-2-one)",
            "4-biphenylcarboxylic acid",
        ] {
            assert_eq!(super::plain(name), None, "{name}");
        }
    }
}
