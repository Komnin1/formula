//! Phane nomenclature (P-26): rings joined by atoms and chains, named on a simplified skeleton in
//! which every ring system is one node, a "superatom". The skeleton's name ends in "phane"
//! ("cyclohexaphane", "heptaphane", "bicyclo[6.6.0]tetradecaphane"); in front of it stand the ring
//! systems, each with its node's number and, in parentheses, the places it is joined at:
//! "1,4(1,4)-dibenzenacyclohexaphane". A place in a ring is the node's number with the ring's own
//! locant raised, "4²"; heteroatoms of the chains are 'a' prefixes on the finished name.

use crate::doc::Doc;
use crate::hetero::Template;
use crate::iupac::STEMS;
use std::collections::HashMap;
use std::sync::Mutex;

/// The largest skeleton read or named, in nodes.
const LARGEST: usize = 60;

/// Multiplying prefixes of the ring systems, "di", "tri", and "bis", "tris" for a name that
/// begins with a number or a multiplying prefix of its own (P-26.2.3).
const MANY: [&str; 13] = ["", "", "di", "tri", "tetra", "penta", "hexa", "hepta", "octa", "nona", "deca", "undeca", "dodeca"];
const MANY_GROUPS: [&str; 13] = ["", "", "bis", "tris", "tetrakis", "pentakis", "hexakis", "heptakis", "octakis", "nonakis", "decakis", "undecakis", "dodecakis"];

/// A ring system that stands on a node: an amplificant.
#[derive(Clone, Debug)]
pub(crate) struct Ring {
    /// Its name as a parent hydride: "benzene", "1,2-oxazole", "bicyclo[2.2.1]heptane".
    pub name: String,
    pub locs: Vec<String>,
    pub els: Vec<u8>,
    pub bonds: Vec<(usize, usize)>,
    /// No double bonds of its own.
    pub saturated: bool,
    /// Named as a saturated carbon ring: its double bonds are "ene" endings, its heteroatoms
    /// 'a' prefixes on the whole name (P-26.5.2).
    pub carbon: bool,
}

/// The simplified skeleton: its nodes 1, 2, 3 … and the bonds between them.
#[derive(Clone, Debug)]
pub(crate) struct Skeleton {
    /// Its name up to the "phane": "cyclohepta", "nona", "bicyclo[6.6.0]tetradeca".
    pub word: String,
    pub nodes: usize,
    pub bonds: Vec<(usize, usize)>,
}

/// One ring system on its node, with the places it is joined to the neighbouring nodes by, in
/// the ascending order of those nodes (P-26.3.2.2).
#[derive(Clone, Debug)]
pub(crate) struct Seat {
    pub node: usize,
    pub ring: usize,
    pub places: Vec<usize>,
}

/// How a locant inside a ring system is written.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum Style {
    /// "4²", as a name shows it.
    Raised,
    /// "40002", the form a name is read in: the node's number ten thousand times and the place.
    Plain,
}

/// The template of a phane parent with what the rest of the program asks about it.
pub(crate) struct Kept {
    pub template: &'static Template,
    /// Bonds that join two ring systems, which no double bond of a mancude ring takes.
    links: Vec<(usize, usize)>,
    /// The mancude ring systems: the atoms of each and its number of indicated hydrogens.
    parts: Vec<(Vec<usize>, usize)>,
}

static KEPT: Mutex<Option<HashMap<String, Kept>>> = Mutex::new(None);

/// The bonds between ring systems of a phane parent; none for any other template.
pub(crate) fn links(t: &Template) -> Vec<(usize, usize)> {
    if !t.name.ends_with("phane") {
        return Vec::new();
    }
    let kept = KEPT.lock().unwrap_or_else(|e| e.into_inner());
    kept.as_ref().and_then(|k| k.values().find(|x| std::ptr::eq(x.template, t))).map(|k| k.links.clone()).unwrap_or_default()
}

/// Whether this template is a phane parent's.
pub(crate) fn is_phane(t: &Template) -> bool {
    t.name.ends_with("phane") && KEPT.lock().unwrap_or_else(|e| e.into_inner()).as_ref().is_some_and(|k| k.values().any(|x| std::ptr::eq(x.template, t)))
}

/// A place in a ring system on node `node` (counted from 1).
fn place(node: usize, at: &str, style: Style) -> Option<String> {
    if style == Style::Plain {
        let k = at.find(|c: char| !c.is_ascii_digit()).unwrap_or(at.len());
        let n: usize = at[..k].parse().ok().filter(|&n| n < 1000)?;
        return Some(format!("{}{}", node * 10_000 + n, &at[k..]));
    }
    let mut out = node.to_string();
    for c in at.chars() {
        match c.to_digit(10) {
            Some(d) => out.push("⁰¹²³⁴⁵⁶⁷⁸⁹".chars().nth(d as usize)?),
            None if c == '′' => out.push(c),
            None => out.push(crate::hetero::SUP_LETTERS.iter().find(|x| x.0 == c).map(|x| x.1).or("⁰¹²³⁴⁵⁶⁷⁸⁹".contains(c).then_some(c))?),
        }
    }
    Some(out)
}

/// The parent hydride: the template with its locants, and for each of its atoms the node and,
/// in a ring system, the place there. `repl`: heteroatoms put in by 'a' prefixes, by atom.
pub(crate) fn compose(name: &str, skel: &Skeleton, rings: &[Ring], seats: &[Seat], repl: &[(usize, u8)], style: Style) -> Option<&'static Template> {
    let (atoms, mut bonds, links) = layout(skel, rings, seats)?;
    bonds.extend(&links);
    let mut els: Vec<u8> = Vec::new();
    let mut labels: Vec<String> = Vec::new();
    let (mut fixed, mut ene) = (Vec::new(), Vec::new());
    for (k, &(node, at)) in atoms.iter().enumerate() {
        match at {
            None => {
                els.push(6);
                labels.push((node + 1).to_string());
                fixed.push(k);
                ene.push(k);
            }
            Some((seat, p)) => {
                let ring = &rings[seats[seat].ring];
                els.push(ring.els[p]);
                labels.push(place(node + 1, &ring.locs[p], style)?);
                if ring.saturated {
                    fixed.push(k);
                }
                if ring.carbon {
                    ene.push(k);
                }
            }
        }
    }
    for &(k, e) in repl {
        *els.get_mut(k)? = e;
    }
    // Ring by ring: no double bond of a mancude ring leaves it.
    let mut parts: Vec<(Vec<usize>, usize)> = Vec::new();
    for (x, seat) in seats.iter().enumerate() {
        if rings[seat.ring].saturated {
            continue;
        }
        let own: Vec<usize> = (0..atoms.len()).filter(|&k| atoms[k].1.is_some_and(|a| a.0 == x)).collect();
        let inside: Vec<(usize, usize)> = bonds.iter().copied().filter(|b| own.contains(&b.0) && own.contains(&b.1)).collect();
        let deg = |k: usize| bonds.iter().filter(|b| b.0 == k || b.1 == k).count();
        let want: Vec<usize> = own.iter().copied().filter(|&k| crate::spirofused::needs_double(els[k], deg(k))).collect();
        let indicated = crate::spirofused::indicated_for(&want, &inside)?;
        parts.push((own, indicated));
    }
    let indicated = parts.iter().map(|p| p.1).sum();
    let mut kept = KEPT.lock().unwrap_or_else(|e| e.into_inner());
    let kept = kept.get_or_insert_with(HashMap::new);
    let key = format!("{}{name}", if style == Style::Plain { "read:" } else { "" });
    if let Some(k) = kept.get(&key) {
        return Some(k.template);
    }
    let template = crate::spirofused::keep_with(&key, &els, &labels, &bonds, fixed, ene, indicated)?;
    kept.insert(key, Kept { template, links, parts });
    Some(template)
}

type Place = (usize, Option<(usize, usize)>);

/// The atoms of the parent hydride in the order of its numbering, each as its node and, in a
/// ring system, its seat and place; the bonds inside ring systems and along the chains; and the
/// bonds from one ring system straight to another.
pub(crate) fn layout(skel: &Skeleton, rings: &[Ring], seats: &[Seat]) -> Option<(Vec<Place>, Vec<(usize, usize)>, Vec<(usize, usize)>)> {
    let mut atoms: Vec<Place> = Vec::new();
    let mut start = vec![0usize; skel.nodes];
    let seat_of = |node: usize| seats.iter().position(|s| s.node == node);
    let mut bonds = Vec::new();
    for node in 0..skel.nodes {
        start[node] = atoms.len();
        match seat_of(node) {
            None => atoms.push((node, None)),
            Some(x) => {
                let ring = &rings[seats[x].ring];
                bonds.extend(ring.bonds.iter().map(|&(a, b)| (start[node] + a, start[node] + b)));
                atoms.extend((0..ring.els.len()).map(|p| (node, Some((x, p)))));
            }
        }
    }
    if atoms.len() > 250 {
        return None;
    }
    let near = |node: usize| -> Vec<usize> {
        let mut v: Vec<usize> = skel.bonds.iter().filter_map(|&(a, b)| if a == node { Some(b) } else if b == node { Some(a) } else { None }).collect();
        v.sort_unstable();
        v
    };
    let mut links = Vec::new();
    let end = |node: usize, to: usize| -> Option<usize> {
        match seat_of(node) {
            None => Some(start[node]),
            Some(x) => {
                let places = &seats[x].places;
                let around = near(node);
                if places.len() != around.len() {
                    return None;
                }
                Some(start[node] + places[around.iter().position(|&n| n == to)?])
            }
        }
    };
    for &(a, b) in &skel.bonds {
        let pair = (end(a, b)?, end(b, a)?);
        if seat_of(a).is_some() && seat_of(b).is_some() {
            links.push(pair);
        } else {
            bonds.push(pair);
        }
    }
    Some((atoms, bonds, links))
}

// ----------------------------------------------------------------------------------------------
// Reading
// ----------------------------------------------------------------------------------------------

/// A phane parent found in a name: `s[..start]` stands before it, `s[end..]` after it.
pub(crate) struct Reading {
    pub template: &'static Template,
    pub start: usize,
    pub end: usize,
    pub full: bool,
    pub doubles: Vec<(usize, usize)>,
    pub triples: Vec<(usize, usize)>,
}

/// The parts of a phane parent's name.
struct Parts {
    skel: Skeleton,
    rings: Vec<Ring>,
    seats: Vec<Seat>,
}

/// How a skeleton's name says the number of its nodes: "tri", "tetra", "penta", "hepta" (P-26.2.1).
pub(crate) fn numeral(n: usize) -> Option<String> {
    Some(match n {
        3 => "tri".to_string(),
        4 => "tetra".to_string(),
        _ => format!("{}a", STEMS.get(n).filter(|s| !s.is_empty())?),
    })
}

/// The number a simplified skeleton's numeral stands for, with the "a" it ends in: "hepta" → 7,
/// "tetradeca" → 14; the longest one the text ends with, and what stands before it.
fn numerals(s: &str) -> Vec<(usize, &str)> {
    let mut out: Vec<(usize, &str)> = (3..=LARGEST)
        .filter_map(|n| {
            let stem = STEMS.get(n).filter(|x| !x.is_empty())?;
            // (Also "cyclobutaphane", after the hydrocarbon.)
            numeral(n).and_then(|w| s.strip_suffix(w.as_str())).or_else(|| s.strip_suffix('a')?.strip_suffix(*stem)).map(|h| (n, h))
        })
        .collect();
    out.sort_by_key(|x| x.1.len());
    out
}

/// The skeletons a text can end in, just before "phan", with the text before each.
fn skeletons(s: &str) -> Vec<(Skeleton, &str)> {
    let mut out = Vec::new();
    for (n, head) in numerals(s) {
        if let Some(h) = head.strip_suffix("cyclo").filter(|h| !h.ends_with(|c: char| c.is_ascii_digit())) {
            out.push((Skeleton { word: format!("cyclo{}", numeral(n).unwrap_or_default()), nodes: n, bonds: (0..n).map(|k| (k, (k + 1) % n)).collect() }, h));
        }
        if head.ends_with(')') {
            // "bicyclo(6.6.0)", "spiro(5.7)": the bracket, and the word before it.
            let Some(open) = opening(head) else { continue };
            let w = &head[..open];
            let word = ["spiro", "cyclo"].iter().find(|x| w.ends_with(**x));
            let Some(word) = word else { continue };
            let from = w.len() - word.len();
            let count = ["", "bi", "tri", "tetra", "penta", "hexa", "di"].iter().copied().filter(|m| w[..from].ends_with(m)).max_by_key(|m| m.len()).unwrap_or("");
            let from = from - count.len();
            let hydride = format!("{}{}ane", &head[from..], STEMS[n]);
            let Some(r) = crate::bridged::read(&hydride).into_iter().find(|r| r.start == 0 && r.end == hydride.len() && r.template.atoms.len() == n) else { continue };
            let bonds = r.template.bonds.iter().map(|&(a, b)| (a as usize, b as usize)).collect();
            out.push((Skeleton { word: format!("{}{}", &head[from..], numeral(n).unwrap_or_default()), nodes: n, bonds }, &s[..from]));
        }
        // (The numeral of an open chain: "…benzenaheptaphane".)
        if head.ends_with('a') {
            out.push((Skeleton { word: format!("{}a", STEMS[n]), nodes: n, bonds: (0..n - 1).map(|k| (k, k + 1)).collect() }, head));
        }
    }
    out
}

/// Where the parenthesis opens that the text closes with.
fn opening(s: &str) -> Option<usize> {
    let mut depth = 0i32;
    for (i, c) in s.char_indices().rev() {
        match c {
            ')' => depth += 1,
            '(' => {
                depth -= 1;
                if depth == 0 {
                    return Some(i);
                }
            }
            _ => {}
        }
    }
    None
}

/// The nodes of like ring systems with the places each is joined at, "3(5,2)" or "1,8(1,3,5)" or
/// "1,7(1),3,5(1,4)", at the start of `s` and followed by a hyphen; and the length read, the
/// hyphen with it.
fn seats_at(s: &str) -> Option<(Vec<(usize, Vec<String>)>, usize)> {
    let b = s.as_bytes();
    let mut out: Vec<(usize, Vec<String>)> = Vec::new();
    let mut open = 0; // How many nodes still wait for their places.
    let mut i = 0;
    loop {
        let from = i;
        while i < b.len() && b[i].is_ascii_digit() {
            i += 1;
        }
        let node: usize = s[from..i].parse().ok().filter(|&n| (1..=LARGEST).contains(&n))?;
        out.push((node, Vec::new()));
        open += 1;
        if b.get(i) == Some(&b'(') {
            let close = i + s[i..].find(')')?;
            let places: Vec<String> = s[i + 1..close].split(',').map(|x| x.trim().to_string()).collect();
            if places.is_empty() || places.iter().any(|p| !p.starts_with(|c: char| c.is_ascii_digit()) || p.chars().any(|c| !(c.is_ascii_alphanumeric() || c == '\''))) {
                return None;
            }
            let k = out.len();
            for x in &mut out[k - open..] {
                x.1 = places.clone();
            }
            open = 0;
            i = close + 1;
        }
        match b.get(i) {
            Some(b',') => i += 1,
            Some(b'-') if open == 0 => return Some((out, i + 1)),
            _ => return None,
        }
    }
}

/// The ring system of a name, whose atoms come in the order of its own numbering.
fn ring_named(word: &str) -> Option<Ring> {
    static KNOWN: Mutex<Option<HashMap<String, Option<Ring>>>> = Mutex::new(None);
    if let Some(r) = KNOWN.lock().unwrap_or_else(|e| e.into_inner()).get_or_insert_with(HashMap::new).get(word) {
        return r.clone();
    }
    let out = ring_named_new(word);
    KNOWN.lock().unwrap_or_else(|e| e.into_inner()).get_or_insert_with(HashMap::new).insert(word.to_string(), out.clone());
    out
}

fn ring_named_new(word: &str) -> Option<Ring> {
    // "(1,2)oxazol": the locants of the ring's own name, in brackets here (P-26.0).
    let word = match word.strip_prefix('(').and_then(|w| w.split_once(')')) {
        Some((l, rest)) if l.chars().all(|c| c.is_ascii_digit() || matches!(c, ',' | 'a'..='d')) => format!("{l}-{rest}"),
        _ => word.to_string(),
    };
    if word.len() < 4 || word.contains("hydro") || word.ends_with("yl") {
        return None;
    }
    let try_one = |name: &str| -> Option<Ring> {
        // (Not a name that needs a guess of its own: "1-azabicyclo…" and the like are no
        // amplificants either, P-26.2.2.2.2.)
        let one = crate::names::name_to_structure(name).or_else(|| ["1H-", "2H-", "3H-", "4H-", "9H-"].iter().find_map(|h| crate::names::name_to_structure(&format!("{h}{name}"))))?;
        let one = crate::formats::expand_labels(&one);
        ring_of(&one, name)
    };
    try_one(&format!("{word}e")).or_else(|| try_one(&word))
}

/// The one ring system a drawing is, under a given name.
fn ring_of(one: &Doc, name: &str) -> Option<Ring> {
    let n = one.atoms.len();
    if n < 3 || n > 60 || one.atoms.iter().any(|a| a.el == 1 || a.charge != 0 || a.radical != 0) {
        return None;
    }
    let (locs, maps) = crate::iupac::ring_numberings(one)?;
    let map = maps.first().filter(|m| m.len() == n)?;
    let at = |a: usize| map.iter().position(|&x| x == a);
    let all: Vec<usize> = (0..n).collect();
    let saturated = crate::assembly::saturated(one, &all);
    let els: Vec<u8> = map.iter().map(|&a| one.atoms[a].el).collect();
    Some(Ring {
        name: name.to_string(),
        bonds: one.bonds.iter().map(|b| Some((at(b.a)?, at(b.b)?))).collect::<Option<_>>()?,
        carbon: saturated && name.contains("cyclo") && els.iter().all(|&e| e == 6),
        saturated,
        els,
        locs,
    })
}

/// A phane parent's name from `from` up to its "phan", which begins at `to`: the ring systems
/// with their seats and the skeleton.
fn parts(s: &str, from: usize, to: usize) -> Option<Parts> {
    let mut rings: Vec<Ring> = Vec::new();
    let mut seats: Vec<(usize, usize, Vec<String>)> = Vec::new();
    let mut i = from;
    let mut add = |found: Vec<(usize, Vec<String>)>, word: &str| -> bool {
        // "dibenzen", "bis((1,3)dioxol)", "benzen".
        let k = found.len();
        let word = if k > 1 {
            let Some(w) = MANY.get(k).and_then(|m| word.strip_prefix(*m)).or_else(|| MANY_GROUPS.get(k).and_then(|m| word.strip_prefix(*m))) else { return false };
            w
        } else {
            word
        };
        let word = if word.starts_with('(') && word.ends_with(')') && opening(word) == Some(0) { &word[1..word.len() - 1] } else { word };
        let word = word.strip_suffix('a').unwrap_or(word);
        let Some(ring) = ring_named(word) else { return false };
        let r = rings.iter().position(|x| x.name == ring.name).unwrap_or_else(|| {
            rings.push(ring);
            rings.len() - 1
        });
        seats.extend(found.into_iter().map(|(node, places)| (node, r, places)));
        true
    };
    let skel;
    loop {
        let (found, used) = seats_at(&s[i..to])?;
        let text = &s[i + used..to];
        // The next ring systems begin after "a-".
        let next = text.match_indices("a-").map(|(k, _)| k).find(|&k| seats_at(&text[k + 2..]).is_some());
        match next {
            Some(k) => {
                if !add(found, &text[..k + 1]) {
                    return None;
                }
                i += used + k + 2;
            }
            None => {
                skel = skeletons(text).into_iter().find_map(|(sk, head)| (head.ends_with('a') || head.ends_with("a)")).then(|| add(found.clone(), head).then_some(sk)).flatten())?;
                break;
            }
        }
    }
    let mut out: Vec<Seat> = Vec::new();
    for (node, ring, places) in seats {
        let locs = &rings[ring].locs;
        let places = places.iter().map(|p| locs.iter().position(|l| l.replace('′', "'") == *p)).collect::<Option<Vec<usize>>>()?;
        if node > skel.nodes || out.iter().any(|s| s.node == node - 1) {
            return None;
        }
        out.push(Seat { node: node - 1, ring, places });
    }
    out.sort_by_key(|s| s.node);
    Some(Parts { skel, rings, seats: out })
}

/// Where a phane parent begins whose "phan" is at `to`: the first place from which its whole
/// name can be read.
fn found_at(s: &str, to: usize) -> Option<(usize, Parts)> {
    let low = s[..to].char_indices().rev();
    // Not past the enclosing mark the parent stands in.
    let mut depth = 0i32;
    let mut first = 0;
    for (i, c) in low {
        match c {
            ')' => depth += 1,
            '(' => {
                depth -= 1;
                if depth < 0 {
                    first = i + 1;
                    break;
                }
            }
            _ => {}
        }
    }
    let b = s.as_bytes();
    let mut depth = 0i32;
    for i in first..to {
        if !s.is_char_boundary(i) {
            continue;
        }
        match b[i] {
            b'(' => depth += 1,
            b')' => depth -= 1,
            _ => {}
        }
        if depth != 0 || !b[i].is_ascii_digit() || (i > 0 && (b[i - 1].is_ascii_alphanumeric() || b[i - 1] == b',')) {
            continue;
        }
        if seats_at(&s[i..to]).is_none() {
            continue;
        }
        if let Some(p) = parts(s, i, to) {
            return Some((i, p));
        }
    }
    None
}

/// Whether a "phan" at `i` can be a phane parent's: it stands after a numeral, "hepta", "deca".
fn after_numeral(s: &str, i: usize) -> bool {
    !numerals(&s[..i]).is_empty()
}

/// The phane parents a name holds, the name lower-cased, its enclosing marks written as
/// parentheses and its composite locants in the plain form (`plain_locants`).
pub(crate) fn read(s: &str) -> Vec<Reading> {
    let mut out: Vec<Reading> = s.match_indices("cyclophan").filter_map(|(i, _)| older(s, i)).collect();
    for (to, _) in s.match_indices("phan") {
        if !after_numeral(s, to) {
            continue;
        }
        let Some((begin, p)) = found_at(s, to) else { continue };
        let Some(bare) = compose(&format!("{}e", &s[begin..to + 4]), &p.skel, &p.rings, &p.seats, &[], Style::Plain) else { continue };
        let at = |t: &Template, l: &str| t.atoms.iter().position(|a| a.1 == l);
        // Heteroatoms of the chains and of the ring systems: "2,4,6-trithia-…".
        let (start, repl) = crate::spirofused::read_replacement(s, begin);
        let list: Option<Vec<(usize, u8)>> = repl.iter().map(|(l, e)| Some((at(bare, l)?, *e))).collect();
        let Some(list) = list else { continue };
        let template = if list.is_empty() {
            bare
        } else {
            match compose(&format!("{}e", &s[start..to + 4]), &p.skel, &p.rings, &p.seats, &list, Style::Plain) {
                Some(t) => t,
                None => continue,
            }
        };
        let mut end = to + 4;
        let mut full = s[end..].starts_with('e') && !s[end + 1..].starts_with(|c: char| c.is_ascii_alphabetic());
        if full {
            end += 1;
        }
        let (mut doubles, mut triples) = (Vec::new(), Vec::new());
        if let Some((d, t, used, whole)) = read_multiple(template, &s[end..]) {
            doubles = d;
            triples = t;
            end += used;
            full = whole;
        }
        out.push(Reading { template, start, end, full, doubles, triples });
    }
    out
}

/// The older names of the cyclophanes of benzene, "[2.2]paracyclophane", "[10]paracyclophane",
/// "[2.2]metacyclophane": the number of atoms in each chain, and the places numbered on from the
/// first chain through its benzene ring to the next. `at` is where "cyclophan" stands.
fn older(s: &str, at: usize) -> Option<Reading> {
    let head = &s[..at];
    let (head, meta) = head.strip_suffix("para").map(|h| (h, false)).or_else(|| head.strip_suffix("meta").map(|h| (h, true)))?;
    let start = opening(head).filter(|_| head.ends_with(')'))?;
    let chains: Vec<usize> = head[start + 1..head.len() - 1].split('.').map(|x| x.parse().ok().filter(|&n| n <= 40)).collect::<Option<_>>()?;
    let n: usize = chains.iter().sum::<usize>() + 6 * chains.len();
    if chains.is_empty() || n > 120 || (chains.len() == 1 && chains[0] < 4) {
        return None;
    }
    let far = if meta { 4 } else { 3 };
    let (mut bonds, mut chain_atoms) = (Vec::new(), Vec::new());
    let mut from = n - 6 + far;
    let mut k = 0;
    for len in &chains {
        for _ in 0..*len {
            bonds.push((from, k));
            chain_atoms.push(k);
            from = k;
            k += 1;
        }
        bonds.push((from, k));
        bonds.extend((0..6).map(|x| (k + x, k + (x + 1) % 6)));
        from = k + far;
        k += 6;
    }
    let labels: Vec<String> = (1..=n).map(|x| x.to_string()).collect();
    let end = at + "cyclophan".len();
    let full = s[end..].starts_with('e') && !s[end + 1..].starts_with(|c: char| c.is_ascii_alphabetic());
    let name = format!("read:{}cyclophane", &s[start..at]);
    let template = crate::spirofused::keep_with(&name, &vec![6; n], &labels, &bonds, chain_atoms.clone(), chain_atoms, 0)?;
    Some(Reading { template, start, end: end + usize::from(full), full, doubles: Vec::new(), triples: Vec::new() })
}

/// "-2-ene", "-2,8-diene", "-2-en-8-yne", "-90001(90006),90004-diene" after the parent's name: the
/// double and the triple bonds, the length read, and whether the final "e" stands.
#[allow(clippy::type_complexity)]
fn read_multiple(t: &Template, post: &str) -> Option<(Vec<(usize, usize)>, Vec<(usize, usize)>, usize, bool)> {
    let info = crate::spirofused::info(t)?;
    let at = |l: &str| t.atoms.iter().position(|a| a.1 == l);
    let joined = |a: usize, b: usize| t.bonds.iter().any(|&(i, j)| (i as usize, j as usize) == (a, b) || (i as usize, j as usize) == (b, a));
    let mut lists: [Vec<(usize, usize)>; 2] = Default::default();
    let mut used = 0;
    let mut whole = false;
    for (k, word) in ["en", "yn"].iter().enumerate() {
        let Some(p) = post[used..].strip_prefix('-') else { break };
        let Some(dash) = p.find('-') else { break };
        let mut one = Vec::new();
        let mut ok = true;
        for l in p[..dash].split(',') {
            let (l, other) = match l.split_once('(') {
                Some((a, b)) => (a, b.strip_suffix(')')),
                None => (l, None),
            };
            let Some(a) = at(l) else {
                ok = false;
                break;
            };
            let b = match other {
                Some(o) => at(o),
                None => l.parse::<usize>().ok().and_then(|n| at(&(n + 1).to_string())),
            };
            match b.filter(|&b| joined(a, b) && info.ene.contains(&a) && info.ene.contains(&b)) {
                Some(b) => one.push((a, b)),
                None => {
                    ok = false;
                    break;
                }
            }
        }
        if !ok || one.is_empty() {
            continue;
        }
        let rest = &p[dash + 1..];
        let many = if one.len() > 1 { MANY.get(one.len())? } else { &"" };
        let Some(rest) = rest.strip_prefix(many).and_then(|r| r.strip_prefix(word)) else { continue };
        let mut len = 1 + dash + 1 + many.len() + word.len();
        whole = rest.starts_with('e') && !rest[1..].starts_with(|c: char| c.is_ascii_alphabetic());
        if whole {
            len += 1;
        } else if !rest.starts_with('-') {
            continue;
        }
        lists[k] = one;
        used += len;
        if whole {
            break;
        }
    }
    if used == 0 {
        return None;
    }
    let [d, y] = lists;
    Some((d, y, used, whole))
}

/// A phane name with its composite locants in the plain form it is read in: "4²" → "40002",
/// "1⁴a" → "10004a", also where the raised part has been lost in copying ("14" where the skeleton
/// has seven nodes). None for any other name.
pub(crate) fn plain_locants(name: &str) -> Option<String> {
    if !name.contains("phan") {
        return None;
    }
    let c: Vec<char> = name.chars().collect();
    // The same name as the reader sees it, one character for one.
    let seen: Vec<char> = c
        .iter()
        .map(|&x| match x {
            '[' | '{' => '(',
            ']' | '}' => ')',
            '′' => '\'',
            '\u{2010}' | '\u{2011}' | '\u{2013}' => '-',
            x => x.to_lowercase().next().unwrap_or(x),
        })
        .collect();
    let text: String = seen.iter().collect();
    let char_at: HashMap<usize, usize> = text.char_indices().enumerate().map(|(k, (i, _))| (i, k)).collect();
    // What to put in place of characters from..to.
    let mut swaps: Vec<(usize, usize, String)> = Vec::new();
    for (to, _) in text.match_indices("phan") {
        if !after_numeral(&text, to) {
            continue;
        }
        let Some((begin, p)) = found_at(&text, to) else { continue };
        let (from, until) = (char_at[&begin], char_at[&to]);
        // The group the parent stands in.
        let mut depth = 0i32;
        let mut first = 0;
        for k in (0..from).rev() {
            depth += i32::from(seen[k] == ')') - i32::from(seen[k] == '(');
            if depth < 0 {
                first = k + 1;
                break;
            }
        }
        let mut depth = 0i32;
        let mut last = c.len();
        for (k, &x) in seen.iter().enumerate().skip(until) {
            depth += i32::from(x == '(') - i32::from(x == ')');
            if depth < 0 {
                last = k;
                break;
            }
        }
        let nodes: Vec<usize> = p.seats.iter().map(|s| s.node + 1).collect();
        let raised = |x: char| "⁰¹²³⁴⁵⁶⁷⁸⁹".chars().position(|s| s == x).map(|d| char::from(b'0' + d as u8)).or_else(|| crate::hetero::SUP_LETTERS.iter().find(|l| l.1 == x).map(|l| l.0));
        let raised_at = |j: usize| -> Option<(usize, String)> {
            let e = (j..last).find(|&x| !c[x].is_ascii_digit())?;
            let e2 = (e..last).find(|&x| raised(c[x]).is_none()).unwrap_or(last);
            (e > j && e2 > e).then(|| Some((c[j..e].iter().collect::<String>().parse().ok()?, c[e..e2].iter().filter_map(|&x| raised(x)).collect()))).flatten()
        };
        // Whether a place is one of the ring system on that node.
        let is_place = |node: usize, at: &str| p.seats.iter().find(|s| s.node + 1 == node).is_some_and(|s| p.rings[s.ring].locs.iter().any(|l| l == at));
        // A group of the name that holds nothing but locants: "(9⁶)", "(1¹M,4⁴P)".
        let only_locants = |k: usize| -> Option<usize> {
            let e = (k..last).find(|&j| seen[j] == ')')?;
            (seen[k] == '(' && e > k + 1 && c[k + 1].is_ascii_digit() && c[k + 1..e].iter().all(|&x| x.is_ascii_digit() || raised(x).is_some() || matches!(x, ',' | '′' | '*' | 'Ξ') || matches!(x, 'R' | 'S' | 'r' | 's' | 'E' | 'Z' | 'M' | 'P' | 'm' | 'p' | 'a'..='d' | 'H'))).then_some(e)
        };
        let mut k = first;
        let mut depth = 0i32;
        while k < last {
            if (from..until).contains(&k) {
                k += 1;
                continue;
            }
            if seen[k] == '(' && depth == 0 && only_locants(k).is_some() {
                k += 1;
                continue;
            }
            if seen[k] == '(' {
                depth += 1;
            } else if seen[k] == ')' && depth > 0 {
                depth -= 1;
            }
            // "N¹²", the nitrogen on place 1²; "N¹", the first one on node 1.
            if c[k] == 'N' && depth == 0 && k + 1 < last && raised(c[k + 1]).is_some() {
                let e = (k + 1..last).find(|&j| raised(c[j]).is_none()).unwrap_or(last);
                let at: String = c[k + 1..e].iter().filter_map(|&x| raised(x)).collect();
                let whole = (1..at.len()).find_map(|x| at[..x].parse::<usize>().ok().filter(|&n| is_place(n, &at[x..])).and_then(|n| place(n, &at[x..], Style::Plain)));
                let first = || (until..last).filter(|&j| !c[j - 1].is_ascii_digit()).filter_map(raised_at).find(|x| x.0.to_string() == at).and_then(|x| place(x.0, &x.1, Style::Plain));
                if let Some(l) = whole.or_else(first) {
                    swaps.push((k + 1, e, l));
                }
                k = e;
                continue;
            }
            let starts = c[k].is_ascii_digit() && (k == 0 || !(c[k - 1].is_ascii_alphanumeric() || raised(c[k - 1]).is_some() || c[k - 1] == 'λ'));
            if depth > 0 || !starts {
                k += 1;
                continue;
            }
            let e = (k..last).find(|&j| !c[j].is_ascii_digit()).unwrap_or(last);
            let mut e2 = e;
            while e2 < last && raised(c[e2]).is_some() {
                e2 += 1;
            }
            let digits: String = c[k..e].iter().collect();
            let Ok(number) = digits.parse::<usize>() else {
                k = e;
                continue;
            };
            let letter = |j: usize| (j < last && matches!(c[j], 'a'..='d') && !c.get(j + 1).is_some_and(|x| x.is_alphanumeric())).then(|| c[j]);
            if e2 > e {
                let mut at: String = c[e..e2].iter().filter_map(|&x| raised(x)).collect();
                let mut end = e2;
                if let Some(l) = letter(e2) {
                    at.push(l);
                    end += 1;
                }
                if is_place(number, &at) {
                    if let Some(l) = place(number, &at, Style::Plain) {
                        swaps.push((k, end, l));
                    }
                }
                k = end;
                continue;
            }
            // Copied without its raised part: more than the skeleton has nodes, or a letter.
            let lone = letter(e);
            if digits.len() < 5 && (number > p.skel.nodes || (lone.is_some() && !nodes.is_empty())) {
                let split = (1..digits.len()).find_map(|x| {
                    let node: usize = digits[..x].parse().ok()?;
                    let mut at = digits[x..].to_string();
                    at.extend(lone);
                    (!at.starts_with('0') && is_place(node, &at)).then(|| place(node, &at, Style::Plain)).flatten()
                });
                if let Some(l) = split {
                    let end = e + usize::from(lone.is_some());
                    // (Followed as a locant is.)
                    if c.get(end).is_none_or(|x| matches!(x, ',' | '-' | '(' | ')' | 'H' | 'h' | 'R' | 'S' | 'E' | 'Z' | 'M' | 'P' | 'r' | 's')) {
                        swaps.push((k, end, l));
                        k = end;
                        continue;
                    }
                }
            }
            k = e;
        }
    }
    if swaps.is_empty() {
        return None;
    }
    swaps.sort();
    swaps.dedup();
    let mut out = String::new();
    let mut k = 0;
    for (from, to, l) in swaps {
        if from < k {
            continue;
        }
        out.extend(&c[k..from]);
        out += &l;
        k = to;
    }
    out.extend(&c[k..]);
    Some(out)
}

// ----------------------------------------------------------------------------------------------
// Naming
// ----------------------------------------------------------------------------------------------

thread_local! {
    static OFF: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Names the structure without phane parents.
pub(crate) fn without<T>(f: impl FnOnce() -> T) -> T {
    let was = OFF.with(|o| o.replace(true));
    let out = f();
    OFF.with(|o| o.set(was));
    out
}

pub(crate) fn off() -> bool {
    OFF.with(|o| o.get())
}

/// The atoms of each mancude ring system of a phane parent, by their places in the template, and
/// how many of them take indicated hydrogen. None for any other template.
pub(crate) fn mancude_parts(t: &Template) -> Option<Vec<(Vec<usize>, usize)>> {
    if !t.name.ends_with("phane") {
        return None;
    }
    let kept = KEPT.lock().unwrap_or_else(|e| e.into_inner());
    kept.as_ref()?.values().find(|x| std::ptr::eq(x.template, t)).map(|k| k.parts.clone())
}

/// One ring system of a drawing, as it goes into a phane parent's name.
struct Amplificant {
    ring: Ring,
    /// Every numbering of it: the drawn atoms in the order of its locants.
    maps: Vec<Vec<usize>>,
    /// Drawn with as many double bonds as it can have.
    mancude: bool,
}

/// The double bonds of the atoms' own that a ring system of `own` atoms has in the drawing.
fn double_in(d: &Doc, a: usize, own: &[usize]) -> bool {
    d.bonds.iter().any(|b| b.order == 2 && ((b.a == a && own.contains(&b.b)) || (b.b == a && own.contains(&b.a))))
}

/// Whether a ring system has the greatest possible number of double bonds, all its own.
fn drawn_mancude(d: &Doc, own: &[usize]) -> bool {
    let bonds: Vec<(usize, usize)> = d.bonds.iter().filter(|b| own.contains(&b.a) && own.contains(&b.b)).map(|b| (b.a, b.b)).collect();
    let outside = |a: usize| d.bonds.iter().any(|b| (b.a == a || b.b == a) && !(own.contains(&b.a) && own.contains(&b.b)));
    let deg = |a: usize| bonds.iter().filter(|b| b.0 == a || b.1 == a).count();
    let want: Vec<usize> = own.iter().copied().filter(|&a| crate::spirofused::needs_double(d.atoms[a].el, if d.atoms[a].el == 6 { deg(a) } else { deg(a) + usize::from(outside(a)) })).collect();
    let bare = want.iter().filter(|&&a| !double_in(d, a, own)).count();
    want.len() > bare && (bare == 0 || crate::spirofused::indicated_for(&want, &bonds).is_some_and(|n| n >= bare))
}

/// The ring system of these atoms under the name it has as an amplificant (P-26.2.2.2): a
/// mancude ring whatever hydrogen the drawing gives it; a carbocycle or a von Baeyer system as
/// its saturated hydrocarbon.
fn amplificant(d: &Doc, own: &[usize]) -> Option<Amplificant> {
    // (A metallocene counts as a mancude ring system: its rings are aromatic.)
    let mancude = drawn_mancude(d, own) || own.iter().any(|&a| crate::metallocene::is_centre(d, a));
    let benzene = own.len() == 6 && own.iter().all(|&a| d.atoms[a].el == 6 && double_in(d, a, own));
    let mut bare = d.clone();
    for b in bare.bonds.iter_mut() {
        if own.contains(&b.a) && own.contains(&b.b) {
            b.order = 1;
        }
    }
    // Nothing but the rings: what stands on them is no part of the amplificant.
    let by_carbon = (!benzene).then(|| crate::assembly::ring_part(&bare, own)).flatten().filter(|p| p.name.starts_with("cyclo") || p.name.contains("cyclo[") || (p.name.contains("spiro[") && !p.name.contains("spiro[[")));
    let carbon = by_carbon.is_some();
    let part = match by_carbon {
        Some(p) => p,
        None => crate::assembly::ring_part(d, own)?,
    };
    // Spiro systems with fused or bridged components, and ring assemblies, are no amplificants.
    if part.name.contains(' ') || part.name.contains("spirobi") || (part.name.contains("spiro[") && !carbon) || part.name.contains("phane") {
        return None;
    }
    let first = part.maps.first()?;
    let at = |a: usize| first.iter().position(|&x| x == a);
    let mut bonds: Vec<(usize, usize)> = Vec::new();
    for b in d.bonds.iter().filter(|b| own.contains(&b.a) && own.contains(&b.b)) {
        let (x, y) = (at(b.a)?, at(b.b)?);
        bonds.push((x.min(y), x.max(y)));
    }
    bonds.sort_unstable();
    let els = if carbon { vec![6; first.len()] } else { first.iter().map(|&a| d.atoms[a].el).collect() };
    let saturated = carbon || part.saturated;
    // (The name of a ring that is saturated in the drawing is the saturated ring's own; one with
    // hydro prefixes has come back as the mancude ring.)
    if part.name.contains("hydro") || part.name.contains("H-") {
        return None;
    }
    Some(Amplificant { ring: Ring { name: part.name, locs: part.locs, els, bonds, saturated, carbon }, maps: part.maps, mancude })
}

/// The seniority of ring systems (P-44.2.1): the lower the key, the more senior.
#[allow(clippy::type_complexity)]
fn seniority(r: &Ring) -> (bool, bool, usize, std::cmp::Reverse<usize>, std::cmp::Reverse<usize>, std::cmp::Reverse<usize>, Vec<std::cmp::Reverse<usize>>, Vec<u32>, bool, String) {
    use std::cmp::Reverse;
    let table = crate::spirofused::HETERO;
    let count = |e: u8| r.els.iter().filter(|&&x| x == e).count();
    let hetero = r.els.iter().filter(|&&x| x != 6).count();
    let first = if count(7) > 0 { 0 } else { table.iter().position(|h| count(h.0) > 0).unwrap_or(99) };
    let mut locs: Vec<u32> = r.locs.iter().zip(&r.els).filter(|x| *x.1 != 6).map(|x| crate::hetero::locant_key(x.0)).collect();
    locs.sort_unstable();
    (hetero == 0, count(7) == 0, first, Reverse(r.bonds.len() + 1 - r.els.len()), Reverse(r.els.len()), Reverse(hetero), table.iter().map(|h| Reverse(count(h.0))).collect(), locs, r.saturated, r.name.clone())
}

/// "benzene" → "benzena", "1,2-oxazole" → "[1,2]oxazola", "furan" → "furana" (P-26.2.2.1): the
/// locants a name begins with are its own, in brackets.
fn amplification(name: &str) -> String {
    let k = name.find(|c: char| !(c.is_ascii_digit() || matches!(c, ',' | 'a'..='d'))).unwrap_or(0);
    let name = match name[k..].strip_prefix('-') {
        Some(rest) if k > 0 && name.starts_with(|c: char| c.is_ascii_digit()) => format!("[{}]{}", &name[..k], rest),
        _ => name.to_string(),
    };
    format!("{}a", name.strip_suffix('e').unwrap_or(&name))
}

/// The multiplying prefix with the amplification prefix: "dibenzena", "bis([1,3]dioxola)"
/// (P-26.2.3).
fn multiplied(k: usize, word: &str) -> Option<String> {
    if k < 2 {
        return Some(word.to_string());
    }
    let numbered = word.starts_with('[') && word[1..].starts_with(|c: char| c.is_ascii_digit());
    let many = ["bicyclo", "tricyclo", "tetracyclo", "pentacyclo", "di", "tri", "tetr", "pent"].iter().any(|m| word.starts_with(m));
    Some(if numbered || many { format!("{}({})", MANY_GROUPS.get(k)?, word) } else { format!("{}{}", MANY.get(k)?, word) })
}

/// The phane parent of a cyclic system, where the rules ask for one (P-52.2.5.1): rings joined
/// into a large ring, at least one of them mancude and joined at places that are not neighbours.
/// The template, and every numbering of the drawn atoms it allows.
pub(crate) fn name_cyclic(d: &Doc, atoms: &[usize], rings: &[Vec<usize>]) -> Option<(&'static Template, Vec<Vec<usize>>)> {
    if off() || atoms.len() < 8 || atoms.len() > 200 {
        return None;
    }
    let own: Vec<&Vec<usize>> = rings.iter().filter(|r| r.iter().all(|a| atoms.contains(a))).collect();
    if own.len() < 2 {
        return None;
    }
    // (A metallocene is one ring system with its metal, which a large ring runs through.)
    let ocenes: Vec<Vec<usize>> = atoms.iter().filter(|&&a| crate::metallocene::is_centre(d, a)).filter_map(|&a| Some(crate::metallocene::rings(d, a)?.into_iter().flatten().chain([a]).collect())).collect();
    let in_ocene = |r: &[usize]| ocenes.iter().any(|o| r.iter().all(|a| o.contains(a)));
    let through = |r: &[usize]| !in_ocene(r) && ocenes.iter().any(|o| r.iter().any(|a| o.contains(a)));
    // A ring with double bonds all round, by itself or in its ring system.
    let full: Vec<bool> = own.iter().map(|r| r.len() <= 8 && r.iter().all(|&a| d.atoms[a].el != 6 || double_in(d, a, atoms))).collect();
    let shared = |r: &[usize], s: &[usize]| r.iter().filter(|a| s.contains(a)).count();
    // The large rings: those that run through another ring by a path of three atoms or more.
    let large: Vec<bool> = (0..own.len())
        .map(|i| through(own[i]) || !in_ocene(own[i]) && (0..own.len()).any(|j| i != j && shared(own[i], own[j]) >= 3 && own[j].len() < own[i].len() && (own[i].len() > 8 || (full[j] && !full[i]))))
        .collect();
    if !large.contains(&true) || ocenes.is_empty() && !(0..own.len()).any(|j| !large[j] && full[j]) {
        return None;
    }
    // The ring systems left without them.
    let mut systems: Vec<Vec<usize>> = Vec::new();
    for (r, _) in own.iter().zip(&large).filter(|x| !x.1) {
        let (hit, mut rest): (Vec<Vec<usize>>, Vec<Vec<usize>>) = systems.into_iter().partition(|s| s.iter().any(|a| r.contains(a)));
        let mut one: Vec<usize> = r.to_vec();
        for s in hit {
            one.extend(s);
        }
        one.sort_unstable();
        one.dedup();
        rest.push(one);
        systems = rest;
    }
    let ring_bond = |a: usize, b: usize| own.iter().any(|r| r.contains(&a) && r.contains(&b));
    build(d, atoms, systems, &ring_bond, true)
}

/// The atoms of a skeleton's nodes and the bonds from node to node, then the parent's name and
/// numberings.
fn build(d: &Doc, atoms: &[usize], mut systems: Vec<Vec<usize>>, joined: &dyn Fn(usize, usize) -> bool, cyclic: bool) -> Option<(&'static Template, Vec<Vec<usize>>)> {
    use crate::hetero::locant_key;
    systems.sort();
    let mut node_of: HashMap<usize, usize> = HashMap::new();
    for (k, s) in systems.iter().enumerate() {
        node_of.extend(s.iter().map(|&a| (a, k)));
    }
    let mut chain: Vec<usize> = Vec::new();
    for &a in atoms {
        node_of.entry(a).or_insert_with(|| {
            chain.push(a);
            systems.len() + chain.len() - 1
        });
    }
    let n = systems.len() + chain.len();
    if !(3..=LARGEST).contains(&n) {
        return None;
    }
    // (node, its atom, the other node, its atom)
    let mut edges: Vec<(usize, usize, usize, usize)> = Vec::new();
    for b in &d.bonds {
        let (Some(&x), Some(&y)) = (node_of.get(&b.a), node_of.get(&b.b)) else { continue };
        if x == y || !joined(b.a, b.b) {
            continue;
        }
        // A ring system is joined by single bonds, and to one neighbour by one bond.
        if ((x < systems.len() || y < systems.len()) && b.order != 1) || edges.iter().any(|e| (e.0, e.2) == (x, y) || (e.0, e.2) == (y, x)) {
            return None;
        }
        edges.push((x, b.a, y, b.b));
    }
    let near = |x: usize| -> Vec<(usize, usize)> { edges.iter().filter_map(|e| if e.0 == x { Some((e.2, e.1)) } else if e.2 == x { Some((e.0, e.3)) } else { None }).collect() };
    // The orders the skeleton's nodes can be numbered in, and its name.
    let (word, orders) = if cyclic { cyclic_orders(n, &edges)? } else { row_orders(n, &near)? };
    let parts: Vec<Amplificant> = systems.iter().map(|s| amplificant(d, s)).collect::<Option<_>>()?;
    let away = |k: usize| {
        let at: Vec<usize> = near(k).iter().map(|x| x.1).collect();
        at.iter().enumerate().any(|(i, &a)| at[..i].iter().any(|&b| a != b && d.find_bond(a, b).is_none()))
    };
    if cyclic && !(0..parts.len()).any(|k| parts[k].mancude && away(k)) {
        return None;
    }
    // The kinds of ring systems, the senior one first.
    let mut kinds: Vec<usize> = Vec::new();
    for k in 0..parts.len() {
        if !kinds.iter().any(|&x| parts[x].ring.name == parts[k].ring.name) {
            kinds.push(k);
        }
    }
    kinds.sort_by_cached_key(|&k| seniority(&parts[k].ring));
    let kind: Vec<usize> = parts.iter().map(|p| kinds.iter().position(|&x| parts[x].ring.name == p.ring.name)).collect::<Option<_>>()?;
    // The places a ring system is joined at, low locants first of all (P-26.4.1.2).
    let key_at: Vec<Vec<u32>> = parts.iter().map(|p| p.ring.locs.iter().map(|l| locant_key(l)).collect()).collect();
    let places = |map: &[usize], order: &[(usize, usize)]| -> Option<Vec<usize>> { order.iter().map(|&(_, a)| map.iter().position(|&x| x == a)).collect() };
    let mut sets: Vec<Vec<u32>> = Vec::new();
    let mut maps: Vec<Vec<&Vec<usize>>> = Vec::new();
    for (k, p) in parts.iter().enumerate() {
        let mut keyed: Vec<(Vec<u32>, &Vec<usize>)> = Vec::new();
        for m in &p.maps {
            let mut v: Vec<u32> = places(m, &near(k))?.into_iter().map(|x| key_at[k][x]).collect();
            v.sort_unstable();
            keyed.push((v, m));
        }
        let best = keyed.iter().map(|x| &x.0).min()?.clone();
        maps.push(keyed.into_iter().filter(|x| x.0 == best).map(|x| x.1).collect());
        sets.push(best);
    }
    let table = crate::spirofused::HETERO;
    let el = |a: usize| d.atoms[a].el;
    // Which heteroatoms are cited by 'a' prefixes: those of the chains, and those of ring
    // systems named as hydrocarbons.
    let replaced = |k: usize| parts[k].ring.carbon;
    // One numbering of the skeleton, `at[node]` its place from 0.
    struct Way<'a> {
        at: Vec<usize>,
        maps: Vec<Vec<&'a Vec<usize>>>,
        cited: Vec<Vec<usize>>,
    }
    type Rank = (Vec<usize>, Vec<Vec<usize>>, Vec<Vec<Vec<u32>>>, Vec<u32>, Vec<Vec<u32>>, Vec<Vec<u32>>);
    let mut ways: Vec<(Rank, Way)> = Vec::new();
    let mut low: Option<Rank> = None;
    let mut row_keys: Vec<Vec<Vec<u32>>> = Vec::new();
    for at in orders {
        let mut all: Vec<usize> = (0..parts.len()).map(|k| at[k]).collect();
        all.sort_unstable();
        let mut by_kind: Vec<Vec<usize>> = vec![Vec::new(); kinds.len()];
        for k in 0..parts.len() {
            by_kind[kind[k]].push(k);
        }
        for v in by_kind.iter_mut() {
            v.sort_by_key(|&k| at[k]);
        }
        let nodes: Vec<Vec<usize>> = by_kind.iter().map(|v| v.iter().map(|&k| at[k]).collect()).collect();
        if low.as_ref().is_some_and(|b| (&all, &nodes) > (&b.0, &b.1)) {
            continue;
        }
        let set_keys: Vec<Vec<Vec<u32>>> = by_kind.iter().map(|v| v.iter().map(|&k| sets[k].clone()).collect()).collect();
        // Each ring system's places in the order of the nodes they lead to, the lowest first.
        let mut cited: Vec<Vec<usize>> = Vec::new();
        let mut cited_keys: Vec<Vec<u32>> = Vec::new();
        let mut kept: Vec<Vec<&Vec<usize>>> = Vec::new();
        let mut one_sided: Vec<(usize, Vec<u32>)> = Vec::new();
        for k in 0..parts.len() {
            let mut order = near(k);
            order.sort_by_key(|x| at[x.0]);
            let keyed: Vec<(Vec<u32>, Vec<usize>, &Vec<usize>)> = maps[k]
                .iter()
                .map(|m| {
                    let p = places(m, &order)?;
                    Some((p.iter().map(|&x| key_at[k][x]).collect(), p, *m))
                })
                .collect::<Option<_>>()?;
            let best = keyed.iter().min_by(|x, y| x.0.cmp(&y.0))?;
            let (key, p) = (best.0.clone(), best.1.clone());
            let back: Vec<u32> = key.iter().rev().copied().collect();
            if by_kind[kind[k]].len() == 1 && !keyed.iter().any(|x| x.0 == back) {
                one_sided.push((kind[k], key.clone()));
            }
            kept.push(keyed.iter().filter(|x| x.0 == key).map(|x| x.2).collect());
            cited.push(p);
            cited_keys.push(key);
        }
        // A single unsymmetrical ring system: its lower place by the lower node (P-26.4.2.3).
        let single = if let [(_, key)] = &one_sided[..] { key.clone() } else { Vec::new() };
        let mut in_row: Vec<usize> = (0..parts.len()).collect();
        in_row.sort_by_key(|&k| at[k]);
        let row: Vec<Vec<u32>> = in_row.iter().map(|&k| cited_keys[k].clone()).collect();
        // The heteroatoms: the nodes, then the full locants, first of all together and then by
        // element (P-26.5.4).
        let full = |node: usize, inside: Option<u32>| (node as u32 + 1) * 4096 + inside.map_or(0, |x| 128 + x / 128);
        let mut hetero: Vec<(u32, u8)> = chain.iter().enumerate().filter(|x| el(*x.1) != 6).map(|(c, &a)| (full(at[systems.len() + c], None), el(a))).collect();
        for k in (0..parts.len()).filter(|&k| replaced(k)) {
            let of = |m: &Vec<usize>| -> (Vec<u32>, Vec<Vec<u32>>, Vec<(u32, u8)>) {
                let mut v: Vec<(u32, u8)> = m.iter().enumerate().filter(|x| el(*x.1) != 6).map(|(p, &a)| (full(at[k], Some(key_at[k][p])), el(a))).collect();
                v.sort_unstable();
                (v.iter().map(|x| x.0).collect(), table.iter().map(|h| v.iter().filter(|x| x.1 == h.0).map(|x| x.0).collect()).collect(), v)
            };
            let best = kept[k].iter().map(|m| of(m)).min()?;
            kept[k].retain(|m| of(m) == best);
            hetero.extend(best.2);
        }
        hetero.sort_unstable();
        let mut hs: Vec<Vec<u32>> = vec![hetero.iter().map(|x| x.0 / 4096).collect(), hetero.iter().map(|x| x.0).collect()];
        for h in table {
            let v: Vec<u32> = hetero.iter().filter(|x| x.1 == h.0).map(|x| x.0).collect();
            hs.push(v.iter().map(|x| x / 4096).collect());
            hs.push(v);
        }
        // (Rows are compared by the numbering each of them really has.)
        let row_key = (!cyclic).then(|| {
            // (d) the senior ring systems' nodes, (e) all of them, (f) as cited, (g) the places
            // as one set, (h) as cited, (i) the number of heteroatoms, (j) by element.
            let small = |v: &[usize]| v.iter().map(|&x| x as u32).collect::<Vec<u32>>();
            let mut places: Vec<u32> = sets.iter().flatten().copied().collect();
            places.sort_unstable();
            let cited: Vec<u32> = by_kind.iter().flatten().flat_map(|&k| cited_keys[k].clone()).collect();
            vec![
                small(&nodes[0]),
                small(&all),
                nodes.iter().flat_map(|v| small(v)).collect(),
                places,
                cited,
                vec![u32::MAX - hetero.len() as u32],
                table.iter().map(|h| u32::MAX - hetero.iter().filter(|x| x.1 == h.0).count() as u32).collect(),
            ]
        });
        let rank: Rank = (all, nodes, set_keys, single, row, hs);
        match low.as_ref().map(|b| rank.cmp(b)) {
            Some(std::cmp::Ordering::Greater) => continue,
            Some(std::cmp::Ordering::Equal) => {}
            _ => {
                ways.clear();
                row_keys.clear();
                low = Some(rank.clone());
            }
        }
        row_keys.extend(row_key);
        ways.push((rank, Way { at, maps: kept, cited }));
    }
    if let Some(k) = row_keys.into_iter().min() {
        ROW_KEY.with(|r| *r.borrow_mut() = k);
    }
    let lead = &ways.first()?.1;
    // The name: the ring systems in falling seniority, the like ones together, places that are
    // the same cited once (P-26.3).
    let mut text = String::new();
    for (x, &k0) in kinds.iter().enumerate() {
        let mut mine: Vec<usize> = (0..parts.len()).filter(|&k| kind[k] == x).collect();
        mine.sort_by_key(|&k| lead.at[k]);
        let mut groups: Vec<(Vec<usize>, Vec<usize>)> = Vec::new();
        for &k in &mine {
            match groups.iter_mut().find(|g| g.0 == lead.cited[k]) {
                Some(g) => g.1.push(lead.at[k] + 1),
                None => groups.push((lead.cited[k].clone(), vec![lead.at[k] + 1])),
            }
        }
        let locs = &parts[k0].ring.locs;
        let list: Vec<String> = groups.iter().map(|(p, nodes)| format!("{}({})", nodes.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(","), p.iter().map(|&q| locs[q].as_str()).collect::<Vec<_>>().join(","))).collect();
        if !text.is_empty() {
            text.push('-');
        }
        text += &format!("{}-{}", list.join(","), multiplied(mine.len(), &amplification(&parts[k0].ring.name))?);
    }
    let mut bonds: Vec<(usize, usize)> = edges.iter().map(|e| (lead.at[e.0].min(lead.at[e.2]), lead.at[e.0].max(lead.at[e.2]))).collect();
    bonds.sort_unstable();
    let skel = Skeleton { word, nodes: n, bonds };
    let rings: Vec<Ring> = kinds.iter().map(|&k| parts[k].ring.clone()).collect();
    let mut seats: Vec<Seat> = (0..parts.len()).map(|k| Seat { node: lead.at[k], ring: kind[k], places: lead.cited[k].clone() }).collect();
    seats.sort_by_key(|s| s.node);
    let base = format!("{text}{}phane", skel.word);
    // The drawn atoms in the order of the parent's numbering, for each way of it.
    let mut whole: Vec<Vec<usize>> = Vec::new();
    // Two numberings of a ring that put its substituents, and all else that a name says of its
    // atoms, on the same places are one.
    let told = |a: usize, own: &[usize]| d.atoms[a].charge != 0 || d.atoms[a].isotope != 0 || d.atoms[a].el != 6 || d.neighbors(a).iter().any(|b| !own.contains(b)) || !double_in(d, a, own);
    for (_, w) in &ways {
        let mut nodes: Vec<usize> = vec![0; n];
        for (x, &p) in w.at.iter().enumerate() {
            nodes[p] = x;
        }
        let mut all: Vec<Vec<usize>> = vec![Vec::new()];
        for &x in &nodes {
            if x >= systems.len() {
                all.iter_mut().for_each(|v| v.push(chain[x - systems.len()]));
                continue;
            }
            let mut seen: Vec<Vec<usize>> = Vec::new();
            let mut distinct: Vec<&Vec<usize>> = Vec::new();
            for m in &w.maps[x] {
                let mark: Vec<usize> = m.iter().map(|&a| if told(a, &systems[x]) { a + 1 } else { 0 }).collect();
                if !seen.contains(&mark) {
                    seen.push(mark);
                    distinct.push(m);
                }
            }
            all = all.iter().flat_map(|head| distinct.iter().map(move |m| head.iter().chain(m.iter()).copied().collect::<Vec<usize>>())).take(256).collect();
        }
        whole.extend(all);
        if whole.len() > 1024 {
            break;
        }
    }
    let first = whole.first()?;
    // Heteroatoms cited by 'a' prefixes, by their place in the numbering.
    let (places_of, _, _) = layout(&skel, &rings, &seats)?;
    let mut repl: Vec<(usize, u8)> = Vec::new();
    let mut els: Vec<u8> = vec![6; first.len()];
    let mut labels: Vec<String> = Vec::new();
    for (p, &(node, seat)) in places_of.iter().enumerate() {
        let in_ring = seat.map(|(s, q)| (&rings[seats[s].ring], q));
        labels.push(match in_ring {
            None => (node + 1).to_string(),
            Some((r, q)) => place(node + 1, &r.locs[q], Style::Raised)?,
        });
        if in_ring.is_none_or(|(r, _)| r.carbon) && el(first[p]) != 6 {
            repl.push((p, el(first[p])));
            els[p] = el(first[p]);
        }
    }
    let name = format!("{}{base}", crate::assembly::a_text(&els, &labels)?);
    let template = compose(&name, &skel, &rings, &seats, &repl, Style::Raised)?;
    // The drawing is laid over the parent bond for bond.
    let count = d.bonds.iter().filter(|b| node_of.contains_key(&b.a) && node_of.contains_key(&b.b) && (joined(b.a, b.b) || node_of[&b.a] == node_of[&b.b])).count();
    whole.retain(|m| m.len() == template.atoms.len() && template.atoms.iter().zip(m).all(|(t, &a)| t.0 == el(a)) && template.bonds.len() == count && template.bonds.iter().all(|&(x, y)| d.find_bond(m[x as usize], m[y as usize]).is_some()));
    (!whole.is_empty()).then_some((template, whole))
}

/// The numberings of a cyclic skeleton and its name up to "phane": one ring, or a von Baeyer or
/// spiro system, each numbering giving the place of every node.
fn cyclic_orders(n: usize, edges: &[(usize, usize, usize, usize)]) -> Option<(String, Vec<Vec<usize>>)> {
    let near = |x: usize| -> Vec<usize> { edges.iter().filter_map(|e| if e.0 == x { Some(e.2) } else if e.2 == x { Some(e.0) } else { None }).collect() };
    if (0..n).any(|x| near(x).len() < 2) {
        return None;
    }
    if edges.len() > n {
        let nodes: Vec<usize> = (0..n).collect();
        let (t, maps) = crate::bridged::name_system(&nodes, &|_| 6, &near)?;
        let orders = maps
            .iter()
            .map(|m| {
                let mut at = vec![0; n];
                m.iter().enumerate().for_each(|(p, &x)| at[x] = p);
                at
            })
            .collect();
        let word = t.name.strip_suffix("ne")?;
        return Some((word.strip_suffix(&format!("{}a", STEMS[n])).and_then(|h| Some(format!("{h}{}", numeral(n)?))).unwrap_or_else(|| word.to_string()), orders));
    }
    let mut walk = vec![0usize];
    while walk.len() < n {
        let next = near(*walk.last()?).into_iter().find(|x| !walk.contains(x))?;
        walk.push(next);
    }
    let mut orders = Vec::new();
    for st in 0..n {
        for back in [false, true] {
            let mut at = vec![0; n];
            for (k, &x) in walk.iter().enumerate() {
                at[x] = if back { (st + n - k) % n } else { (st + k) % n };
            }
            orders.push(at);
        }
    }
    Some((format!("cyclo{}", numeral(n)?), orders))
}

/// The two numberings of a row of nodes.
fn row_orders(n: usize, near: &dyn Fn(usize) -> Vec<(usize, usize)>) -> Option<(String, Vec<Vec<usize>>)> {
    let end = (0..n).find(|&x| near(x).len() == 1)?;
    let mut walk = vec![end];
    while walk.len() < n {
        let next = near(*walk.last()?).into_iter().map(|x| x.0).find(|x| !walk.contains(x))?;
        walk.push(next);
    }
    let mut orders = vec![vec![0; n], vec![0; n]];
    for (k, &x) in walk.iter().enumerate() {
        orders[0][x] = k;
        orders[1][x] = n - 1 - k;
    }
    Some((format!("{}a", STEMS.get(n).filter(|s| !s.is_empty())?), orders))
}

/// Whether a name has a phane parent in it, "…heptaphane", "…octaphan-3-yl" (a phosphane has none).
pub(crate) fn in_name(name: &str) -> bool {
    name.contains("aphane") || name.contains("aphan-")
}

/// A row of ring systems joined by bonds and chains that a linear phane parent can be made of
/// (P-52.2.5.1): four ring systems or more, two of them its ends, and seven nodes or more.
#[derive(Clone)]
pub(crate) struct Row {
    systems: Vec<Vec<usize>>,
    chain: Vec<usize>,
}

impl Row {
    pub fn atoms(&self) -> Vec<usize> {
        self.systems.iter().flatten().chain(&self.chain).copied().collect()
    }
    pub fn in_chain(&self, a: usize) -> bool {
        self.chain.contains(&a)
    }
    /// The groups on the row, as far as they decide which row is the parent: in an assembly of
    /// like ring systems their number comes right after the length (P-28.6), in any other row
    /// only after the places at which its rings are joined (P-44.2.2.2.6, P-45.2.1).
    pub fn groups_of_an_assembly(&self, d: &Doc) -> usize {
        let kind = |s: &[usize]| {
            let mut v: Vec<u8> = s.iter().map(|&a| d.atoms[a].el).collect();
            v.sort_unstable();
            v
        };
        if !self.chain.is_empty() || self.systems.iter().any(|s| kind(s) != kind(&self.systems[0])) {
            return 0;
        }
        let own = self.atoms();
        own.iter().map(|&a| d.neighbors(a).iter().filter(|b| !own.contains(b)).count()).sum()
    }
    /// Whether a chain atom of the row belongs to an acid derivative, "–CO–O–", "–NH–CO–NH–".
    pub fn acid_derivative(&self, d: &Doc) -> bool {
        self.chain.iter().any(|&a| {
            let double = d.bonds.iter().any(|b| b.order == 2 && ((b.a == a && matches!(d.atoms[b.b].el, 7 | 8 | 16 | 34 | 52)) || (b.b == a && matches!(d.atoms[b.a].el, 7 | 8 | 16 | 34 | 52))));
            double && d.bonds.iter().any(|b| b.order == 1 && ((b.a == a && d.atoms[b.b].el != 6) || (b.b == a && d.atoms[b.a].el != 6)))
        })
    }
}

thread_local! {
    /// The row that a drawing is being named with, and the drawing's own mark.
    static ROW: std::cell::RefCell<Option<(u64, Row)>> = const { std::cell::RefCell::new(None) };
    /// No linear phane is looked for while a structure is being named without one.
    static NO_ROWS: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
    /// How the last row built ranks among rows of equal kind (P-44.2.2.2.6 d–j).
    static ROW_KEY: std::cell::RefCell<Vec<Vec<u32>>> = const { std::cell::RefCell::new(Vec::new()) };
}

fn mark(d: &Doc) -> u64 {
    use std::hash::{Hash, Hasher};
    let mut h = std::collections::hash_map::DefaultHasher::new();
    d.atoms.iter().for_each(|a| (a.el, a.charge).hash(&mut h));
    d.bonds.iter().for_each(|b| (b.a.min(b.b), b.a.max(b.b)).hash(&mut h));
    h.finish()
}

/// Names the structure with no linear phane parent of its own.
pub(crate) fn without_rows<T>(f: impl FnOnce() -> T) -> T {
    let was = NO_ROWS.with(|o| o.replace(true));
    let row = ROW.with(|r| r.borrow_mut().take());
    let out = f();
    ROW.with(|r| *r.borrow_mut() = row);
    NO_ROWS.with(|o| o.set(was));
    out
}

/// Names the structure with this row as one parent hydride.
pub(crate) fn with_row<T>(d: &Doc, row: &Row, f: impl FnOnce() -> T) -> T {
    let was = NO_ROWS.with(|o| o.replace(true));
    let old = ROW.with(|r| r.borrow_mut().replace((mark(d), row.clone())));
    let out = f();
    ROW.with(|r| *r.borrow_mut() = old);
    NO_ROWS.with(|o| o.set(was));
    out
}

/// The key the row's own numbering gives it, before anything is named on it.
pub(crate) fn skeleton_key(d: &Doc, row: &Row) -> Option<Vec<Vec<u32>>> {
    build(d, &row.atoms(), row.systems.clone(), &|_, _| true, false)?;
    Some(row_key())
}

pub(crate) fn row_key() -> Vec<Vec<u32>> {
    ROW_KEY.with(|k| k.borrow().clone())
}

/// The parent hydride of the row this drawing is being named with: its atoms, the template and
/// the numberings, where the drawing's ring systems are the ones given.
pub(crate) fn row_system(d: &Doc, live: &[Vec<usize>]) -> Option<(Vec<usize>, &'static Template, Vec<Vec<usize>>)> {
    let row = ROW.with(|r| r.borrow().as_ref().filter(|x| x.0 == mark(d)).map(|x| x.1.clone()))?;
    if !row.systems.iter().all(|s| live.iter().any(|l| l.len() == s.len() && s.iter().all(|a| l.contains(a)))) {
        return None;
    }
    let atoms = row.atoms();
    let (t, maps) = build(d, &atoms, row.systems.clone(), &|_, _| true, false)?;
    Some((atoms, t, maps))
}

/// The rows of a structure, the senior ones first (P-44.2.2.2.6 a–c).
pub(crate) fn rows(d: &Doc) -> Vec<Row> {
    let n = d.atoms.len();
    if off() || NO_ROWS.with(|o| o.get()) || !(24..=200).contains(&(n + 4)) {
        return Vec::new();
    }
    let rings = crate::chem::sssr(d);
    if rings.len() < 4 {
        return Vec::new();
    }
    let mut systems: Vec<Vec<usize>> = Vec::new();
    for r in &rings {
        let (hit, mut rest): (Vec<Vec<usize>>, Vec<Vec<usize>>) = systems.into_iter().partition(|s| s.iter().any(|a| r.contains(a)));
        let mut one: Vec<usize> = r.iter().copied().chain(hit.into_iter().flatten()).collect();
        one.sort_unstable();
        one.dedup();
        rest.push(one);
        systems = rest;
    }
    if systems.len() < 4 {
        return Vec::new();
    }
    systems.sort();
    let sys_of = |a: usize| systems.iter().position(|s| s.contains(&a));
    let of: Vec<Option<usize>> = (0..n).map(sys_of).collect();
    let mut near: Vec<Vec<(usize, u8)>> = vec![Vec::new(); n];
    for b in &d.bonds {
        near[b.a].push((b.b, b.order));
        near[b.b].push((b.a, b.order));
    }
    // An atom that can be a node of the skeleton: carbon, or a heteroatom with its standard
    // number of single bonds. (Not the phosphorus atom of an ester or amide, "tri([1,1′-bi-
    // phenyl]-4-yl) phosphite", nor the silicon atom of a silicate: these classes come before
    // every parent hydride, P-41.)
    let node = |a: usize| -> bool {
        let x = &d.atoms[a];
        if of[a].is_some() || x.charge != 0 || x.radical != 0 || x.label.is_some() {
            return false;
        }
        let bonds: u32 = near[a].iter().map(|y| y.1 as u32).sum();
        match x.el {
            6 => near[a].iter().all(|&(b, o)| o == 1 || d.atoms[b].el == 6 || (o == 2 && matches!(d.atoms[b].el, 8 | 16) && near[b].len() == 1)),
            8 | 16 | 34 | 52 => bonds == 2 && near[a].iter().all(|y| y.1 == 1),
            7 => bonds <= 3 && near[a].iter().all(|y| y.1 == 1 && !matches!(d.atoms[y.0].el, 7 | 8)),
            15 | 33 => bonds <= 3 && near[a].iter().all(|y| y.1 == 1 && !matches!(d.atoms[y.0].el, 7 | 8 | 9 | 16 | 17 | 34 | 35 | 52 | 53)),
            14 | 32 | 50 => near[a].iter().all(|y| y.1 == 1) && !(near[a].len() == 4 && near[a].iter().all(|y| d.atoms[y.0].el == 8)),
            _ => false,
        }
    };
    let can: Vec<bool> = (0..n).map(node).collect();
    // The ring systems and chain atoms are a tree: a walk from each ring system to each other.
    let k = systems.len();
    let mut found: Vec<Row> = Vec::new();
    for s in 0..k {
        // (node: a ring system below k, a chain atom from k on; how it was reached)
        let mut from: HashMap<usize, usize> = HashMap::from([(s, usize::MAX)]);
        let mut queue = std::collections::VecDeque::from([s]);
        while let Some(u) = queue.pop_front() {
            let own: Vec<usize> = if u < k { systems[u].clone() } else { vec![u - k] };
            for &a in &own {
                for &(b, o) in &near[a] {
                    if own.contains(&b) {
                        continue;
                    }
                    let v = match of[b] {
                        Some(t) if o == 1 => t,
                        None if can[b] && (o == 1 || u >= k) => k + b,
                        _ => continue,
                    };
                    if let std::collections::hash_map::Entry::Vacant(e) = from.entry(v) {
                        e.insert(u);
                        queue.push_back(v);
                    }
                }
            }
        }
        for t in s + 1..k {
            if !from.contains_key(&t) {
                continue;
            }
            let mut path = vec![t];
            while let Some(&p) = from.get(path.last().unwrap_or(&t)).filter(|&&p| p != usize::MAX) {
                path.push(p);
            }
            let rings: Vec<usize> = path.iter().copied().filter(|&x| x < k).collect();
            if rings.len() < 4 || path.len() < 7 || path.len() > LARGEST {
                continue;
            }
            found.push(Row { systems: rings.iter().map(|&x| systems[x].clone()).collect(), chain: path.iter().filter(|&&x| x >= k).map(|&x| x - k).collect() });
        }
    }
    if found.is_empty() {
        return found;
    }
    // Each ring system under its own name; a row with one that has none is no row.
    let mut known: HashMap<Vec<usize>, Option<(Ring, bool)>> = HashMap::new();
    let mut keyed = Vec::new();
    for row in found {
        let mut kinds = Vec::new();
        let mut mancude = false;
        for s in &row.systems {
            let ring = known.entry(s.clone()).or_insert_with(|| amplificant(d, s).map(|a| (a.ring, a.mancude)));
            kinds.push(ring.as_ref().map(|r| seniority(&r.0)));
            mancude |= ring.as_ref().is_some_and(|r| r.1);
        }
        // (A row of saturated rings alone keeps its substitutive name, as a cyclic system without
        // a mancude ring has no phane name, P-52.2.5.1.)
        if !mancude {
            continue;
        }
        let Some(mut kinds) = kinds.into_iter().collect::<Option<Vec<_>>>() else { continue };
        kinds.sort();
        // Six and fewer like rings joined directly are a ring assembly (P-28.3, P-28.5).
        if row.chain.is_empty() && row.systems.len() <= 6 && kinds.windows(2).all(|w| w[0].9 == w[1].9) {
            continue;
        }
        let nodes = row.systems.len() + row.chain.len();
        keyed.push((kinds, nodes, row));
    }
    // The senior ring system first, then the most of them in order of seniority, then the most
    // nodes.
    keyed.sort_by(|x, y| {
        for (a, b) in x.0.iter().zip(&y.0) {
            match a.cmp(b) {
                std::cmp::Ordering::Equal => {}
                o => return o,
            }
        }
        y.0.len().cmp(&x.0.len()).then(y.1.cmp(&x.1))
    });
    let same = |x: usize, y: usize| keyed[x].0 == keyed[y].0 && keyed[x].1 == keyed[y].1;
    let mut rank = 0u32;
    let mut out = Vec::new();
    for x in 0..keyed.len().min(16) {
        if x > 0 && !same(x - 1, x) {
            rank += 1;
        }
        out.push((rank, keyed[x].2.clone()));
    }
    RANKS.with(|r| *r.borrow_mut() = out.iter().map(|x| x.0).collect());
    out.into_iter().map(|x| x.1).collect()
}

thread_local! {
    static RANKS: std::cell::RefCell<Vec<u32>> = const { std::cell::RefCell::new(Vec::new()) };
}

/// The places of the rows last found among one another: like numbers are rows of equal kind.
pub(crate) fn ranks() -> Vec<u32> {
    RANKS.with(|r| r.borrow().clone())
}

#[cfg(test)]
mod tests {
    use crate::{formats, names};

    fn named(smiles: &str) -> Option<String> {
        names::structure_names(&formats::parse_smiles(smiles).unwrap()).0
    }

    /// Rings in a large ring and rings in a row, named and read back (P-26, P-52.2.5).
    #[test]
    fn phanes_are_named_and_read() {
        for (smiles, name) in [
            ("C1CCCc2ccc(cc2)CCCCc2ccc1cc2", "1,6(1,4)-dibenzenacyclodecaphane"),
            ("C1CCc2cccc(n2)CCCc2cccc1n2", "1,5(2,6)-dipyridinacyclooctaphane"),
            ("C1COCc2cccc(c2)COCCOCc2cccc(c2)CO1", "3,6,10,13-tetraoxa-1,8(1,3)-dibenzenacyclotetradecaphane"),
            ("OC(=O)c1cc2CCc3ccc(cc3)CCc1cc2", "1,4(1,4)-dibenzenacyclohexaphane-1²-carboxylic acid"),
            // The attachment places in the order of the nodes: the lower ones at node 4.
            ("c1ccc(cc1)CCc1ccc(cc1)CCc1cccc(c1)CCc1ccccc1", "1,10(1),4(1,3),7(1,4)-tetrabenzenadecaphane"),
            ("c1ccc(cc1)Sc1ccc(cc1)Sc1ccc(cc1)Sc1ccccc1", "2,4,6-trithia-1,7(1),3,5(1,4)-tetrabenzenaheptaphane"),
            // The senior ring system at the lowest node.
            ("c1ccncc1Oc1ccc(cc1)Oc1ccc(cc1)Oc1ccccc1", "2,4,6-trioxa-1(3)-pyridina-3,5(1,4),7(1)-tribenzenaheptaphane"),
            ("Nc1ccc(cc1)Oc1cccc(c1)Oc1cccc(c1)Oc1ccc(N)cc1", "2,4,6-trioxa-1,7(1),3,5(1,3)-tetrabenzenaheptaphane-1⁴,7⁴-diamine"),
            ("OC(=O)c1ccc(cc1)Cc1ccc(cc1)Cc1ccc(cc1)Cc1ccccc1", "1,7(1),3,5(1,4)-tetrabenzenaheptaphane-1⁴-carboxylic acid"),
            ("c1ccsc1Cc1ccc(s1)Cc1ccc(s1)Cc1cccs1", "1,7(2),3,5(2,5)-tetrathiophenaheptaphane"),
            ("c1ccc(cc1)C#Cc1ccc(cc1)C#Cc1ccc(cc1)C#Cc1ccccc1", "1,10(1),4,7(1,4)-tetrabenzenadecaphane-2,5,8-triyne"),
            // As a prefix on a senior parent.
            ("CCOP(=O)(OCC)Oc1ccc(cc1)Cc1ccc(cc1)Cc1ccc(cc1)Cc1ccccc1", "diethyl 1,7(1),3,5(1,4)-tetrabenzenaheptaphan-1⁴-yl phosphate"),
            ("CC(=O)Oc1ccc(cc1)Cc1ccc(cc1)Cc1ccc(cc1)Cc1ccccc1", "1,7(1),3,5(1,4)-tetrabenzenaheptaphan-1⁴-yl acetate"),
            // Seven like rings joined directly, where six are an assembly (P-28.5).
            ("c1ccccc1-c1ccc(cc1)-c1ccc(cc1)-c1ccc(cc1)-c1ccc(cc1)-c1ccc(cc1)-c1ccccc1", "1,7(1),2,3,4,5,6(1,4)-heptabenzenaheptaphane"),
            // Of two such rows of one length the one with more groups on it (P-28.6), though the
            // other joins its rings at lower places.
            ("c1(-c2ccc(-c3ccc(-c4ccccc4)cc3)cc2)c(-c2ccc(-c3ccc(-c4ccccc4)cc3)cc2)cc(-c2ccc(-c3ccc(-c4ccccc4)cc3)c(-c3ccccc3)c2)cc1", "3²-phenyl-4⁴-([1¹,2¹:2⁴,3¹-terphenyl]-1⁴-yl)-1,7(1),2,3,5,6(1,4),4(1,3)-heptabenzenaheptaphane"),
        ] {
            assert_eq!(named(smiles).as_deref(), Some(name), "{smiles}");
            let back = names::name_to_structure(name).unwrap_or_else(|| panic!("{name}"));
            assert!(names::same_structure(&back, &formats::parse_smiles(smiles).unwrap()), "{name}");
        }
    }

    /// What is no phane: rows of saturated rings alone, short rows, and a chain that holds the
    /// senior group of the compound.
    #[test]
    fn other_rows_keep_their_names() {
        for (smiles, name) in [
            ("C1CCCCC1CC1CCC(CC1)CC1CCC(CC1)CC1CCCCC1", "1,1′-methylenebis[4-(cyclohexylmethyl)cyclohexane]"),
            ("O=C(Nc1ccc(cc1)Cc1ccccc1)c1ccc(cc1)Cc1ccccc1", "4-benzyl-N-(4-benzylphenyl)benzamide"),
            ("c1ccccc1Oc1ccc(cc1)Oc1ccccc1", "1,1′-[1,4-phenylenebis(oxy)]dibenzene"),
        ] {
            assert_eq!(named(smiles).as_deref(), Some(name), "{smiles}");
        }
        // The other languages name the structure without phanes.
        let d = formats::parse_smiles("c1ccc(cc1)Sc1ccc(cc1)Sc1ccc(cc1)Sc1ccccc1").unwrap();
        let ru = crate::localname::names(crate::localname::grammar("ru"), || names::structure_names(&d)).0.unwrap();
        assert!(!ru.contains("phan"), "{ru}");
    }

    /// The double bonds between the rings have a configuration to cite, a drawn one or Ξ; a
    /// cyclophane of up to seven nodes needs none.
    #[test]
    fn double_bonds_of_a_row_are_cited() {
        for (smiles, name) in [
            ("c1ccccc1Oc1ccc(cc1)/C=C/c1ccc(cc1)-c1ccccc1", "(3E)-6-oxa-1,7(1),2,5(1,4)-tetrabenzenaheptaphan-3-ene"),
            ("c1ccccc1Oc1ccc(cc1)/C=C\\c1ccc(cc1)-c1ccccc1", "(3Z)-6-oxa-1,7(1),2,5(1,4)-tetrabenzenaheptaphan-3-ene"),
            ("c1ccccc1Oc1ccc(cc1)C=Cc1ccc(cc1)-c1ccccc1", "(3Ξ)-6-oxa-1,7(1),2,5(1,4)-tetrabenzenaheptaphan-3-ene"),
            ("C1=Cc2ccc(cc2)C=Cc2ccc1cc2", "1,4(1,4)-dibenzenacyclohexaphane-2,5-diene"),
            // The same for a row, and for any large ring, that is a group.
            ("NCC(c1ccc(cc1)/C=C/c1ccccc1)c1ccc(cc1)/C=C/c1ccccc1", "1-[(2E,7E)-1,9(1),4,6(1,4)-tetrabenzenanonaphane-2,7-dien-5-yl]methanamine"),
            ("OC(=O)CC1CC/C=C/CCCO1", "[(5E)-2,3,4,7,8,9-hexahydrooxonin-2-yl]acetic acid"),
        ] {
            assert_eq!(named(smiles).as_deref(), Some(name), "{smiles}");
            let back = names::name_to_structure(name).unwrap_or_else(|| panic!("{name}"));
            assert!(names::same_structure(&back, &formats::parse_smiles(smiles).unwrap()), "{name}");
            assert_eq!(names::structure_names(&back).0.as_deref(), Some(name));
        }
        // Centres in a ring whose name begins with its locants in brackets.
        let back = names::name_to_structure("(3²S,3⁴S)-3(2,4)-[1,3]dioxolana-1,5(1)-dibenzenapentaphane").unwrap();
        assert_eq!(names::structure_names(&back).0.as_deref(), Some("(2S,4S)-2,4-dibenzyl-1,3-dioxolane"));
    }

    /// A name is read back to check it, and the reader names structures on the way: those names
    /// must not be read back in turn, which ran out of stack on this compound.
    #[test]
    fn reading_back_does_not_nest() {
        let smiles = "FC1(F)C(=O)N(Cc2cn(nn2)-c2cccc(c2)Nc2nccc(n2)-c2cccnc2)c2ccccc12";
        let name = named(smiles).expect("a name");
        let back = names::name_to_structure(&name).unwrap_or_else(|| panic!("{name}"));
        assert!(names::same_structure(&back, &formats::parse_smiles(smiles).unwrap()), "{name}");
    }

    /// The older names, numbered in their own way: "[2.2]paracyclophane".
        /// A row of rings has a phane name, and its usual names are read as the same compound, with
    /// any enclosing marks.
    #[test]
    fn usual_names_of_ring_rows_are_read() {
        let round = |x: &str| x.replace(['[', '{'], "(").replace([']', '}'], ")");
        for (usual, smiles) in [
            ("4-[4-(4-phenoxyphenoxy)phenoxy]benzoic acid", "OC(=O)c1ccc(Oc2ccc(Oc3ccc(Oc4ccccc4)cc3)cc2)cc1"),
            ("p-[p-(p-phenoxyphenoxy)phenoxy]benzoic acid", "OC(=O)c1ccc(Oc2ccc(Oc3ccc(Oc4ccccc4)cc3)cc2)cc1"),
            ("3-{3-[3-(3-hydroxyphenoxy)phenoxy]phenoxy}phenol", "Oc1cccc(Oc2cccc(Oc3cccc(Oc4cccc(O)c4)c3)c2)c1"),
            ("3,3′-{1,3-phenylenebis[oxy(3,1-phenylene)oxy]}diphenol", "Oc1cccc(Oc2cccc(Oc3cccc(Oc4cccc(Oc5cccc(O)c5)c4)c3)c2)c1"),
            ("1,3-bis(3-phenoxyphenoxy)benzene", "c1ccccc1Oc1cccc(Oc2cccc(Oc3cccc(Oc4ccccc4)c3)c2)c1"),
            ("m-bis(m-phenoxyphenoxy)benzene", "c1ccccc1Oc1cccc(Oc2cccc(Oc3cccc(Oc4ccccc4)c3)c2)c1"),
            ("bis(4-phenoxyphenyl) ether", "c1ccccc1Oc1ccc(Oc2ccc(Oc3ccccc3)cc2)cc1"),
            ("4,4′-[1,4-phenylenebis(oxy)]dibenzoic acid", "OC(=O)c1ccc(Oc2ccc(Oc3ccc(C(O)=O)cc3)cc2)cc1"),
            ("4-{[4-({4-[(4-methylphenyl)methyl]phenyl}methyl)phenyl]methyl}phenol", "Oc1ccc(Cc2ccc(Cc3ccc(Cc4ccc(C)cc4)cc3)cc2)cc1"),
            ("[methylenebis(4,1-phenylene)]bis({3-[(4-chlorophenyl)methyl]phenyl}methanone)", "O=C(c1cccc(Cc2ccc(Cl)cc2)c1)c1ccc(cc1)Cc1ccc(cc1)C(=O)c1cccc(Cc2ccc(Cl)cc2)c1"),
        ] {
            let want = crate::formats::parse_smiles(smiles).unwrap();
            let own = crate::names::structure_names(&want).0.unwrap();
            for name in [usual.to_string(), round(usual), own.clone()] {
                let d = crate::names::name_to_structure(&name).unwrap_or_else(|| panic!("{name} unread"));
                assert!(crate::names::same_structure(&d, &want), "{name}: {}", crate::formats::write_smiles(&d));
                assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(own.as_str()), "{name}");
            }
        }
    }

#[test]
    fn older_cyclophane_names_are_read() {
        for (name, smiles) in [
            ("[2.2]paracyclophane", "C1Cc2ccc(cc2)CCc2ccc1cc2"),
            ("4-nitro[2.2]paracyclophane", "[O-][N+](=O)c1cc2CCc3ccc(cc3)CCc1cc2"),
            ("[3.3]metacyclophane", "C1CCc2cccc(c2)CCCc2cccc1c2"),
        ] {
            let d = names::name_to_structure(name).unwrap_or_else(|| panic!("{name}"));
            assert!(names::same_structure(&d, &formats::parse_smiles(smiles).unwrap()), "{name}");
        }
        // A nitrogen locant the name has no nitrogen for.
        assert!(names::name_to_structure("N5-methylbenzene-1,4-diamine").is_none());
    }
}
