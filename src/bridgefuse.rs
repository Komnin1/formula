//! Bridged fused ring systems (P-25.4): a fused ring system with one or more bridges across it,
//! named by prefixing the bridges with the locants they span — "1,4-epoxynaphthalene",
//! "9,10-ethanoanthracene", "1,4:6,9-dimethanooxanthrene", "9H-9,10-ethanoacridine".
//!
//! The reader builds the whole system as a `Template`, so substituents, suffixes and stereo are
//! handled like any other ring system's; the namer finds a bridge whose removal leaves a ring
//! system the fusion modules can name.

use crate::hetero::Template;

const C: u8 = 6;
const N: u8 = 7;
const O: u8 = 8;
const SI: u8 = 14;
const P: u8 = 15;
const S: u8 = 16;
const GE: u8 = 32;
const SE: u8 = 34;
const SN: u8 = 50;
const TE: u8 = 52;

/// The simple bridges of P-25.4.2: the prefix, the elements of the chain in the order the name
/// implies, and whether the bridge itself is saturated. The forms without "epi" are those a
/// composite bridge uses after its first component ("epoxysulfanooxy").
const BRIDGES: &[(&str, &[u8], bool)] = &[
    ("methano", &[C], true),
    ("ethano", &[C, C], true),
    ("propano", &[C, C, C], true),
    ("butano", &[C, C, C, C], true),
    ("pentano", &[C, C, C, C, C], true),
    ("hexano", &[C, C, C, C, C, C], true),
    ("heptano", &[C, C, C, C, C, C, C], true),
    ("octano", &[C, C, C, C, C, C, C, C], true),
    ("etheno", &[C, C], false),
    // One carbon atom with a double bond to one of its bridgeheads (P-25.4.2.1.1).
    ("metheno", &[C], false),
    ("prop(1)eno", &[C, C, C], false),
    ("prop(2)eno", &[C, C, C], false),
    ("but(1)eno", &[C, C, C, C], false),
    ("but(2)eno", &[C, C, C, C], false),
    ("but(3)eno", &[C, C, C, C], false),
    ("buta(1,3)dieno", &[C, C, C, C], false),
    ("epoxy", &[O], true),
    ("oxy", &[O], true),
    ("epidioxy", &[O, O], true),
    ("dioxy", &[O, O], true),
    ("epitrioxy", &[O, O, O], true),
    ("sulfano", &[S], true),
    ("epithio", &[S], true),
    ("thio", &[S], true),
    ("disulfano", &[S, S], true),
    ("epidithio", &[S, S], true),
    ("dithio", &[S, S], true),
    ("selano", &[SE], true),
    ("episeleno", &[SE], true),
    ("tellano", &[TE], true),
    ("epitelluro", &[TE], true),
    ("azano", &[N], true),
    ("epimino", &[N], true),
    ("imino", &[N], true),
    ("nitrilo", &[N], true),
    ("diazano", &[N, N], true),
    ("epidiazano", &[N, N], true),
    ("hydrazino", &[N, N], true),
    ("diazeno", &[N, N], false),
    ("azo", &[N, N], false),
    ("epitriazano", &[N, N, N], true),
    ("phosphano", &[P], true),
    ("epiphosphano", &[P], true),
    ("silano", &[SI], true),
    ("germano", &[GE], true),
    ("stannano", &[SN], true),
    ("plumbano", &[82], true),
    ("borano", &[5], true),
    ("arsano", &[33], true),
    ("stibano", &[51], true),
    ("trioxy", &[O, O, O], true),
    ("triazano", &[N, N, N], true),
];

/// Bridge words that are read only: older ones, and the forms of the later parts of a composite
/// bridge, which `composite_word` makes.
const READ_ONLY: &[&str] = &[
    "oxy", "thio", "imino", "nitrilo", "azo", "dioxy", "dithio", "hydrazino", "trioxy", "triazano", "epithio", "epidithio", "episeleno", "epitelluro", "epimino", "epidiazano", "epiphosphano",
];

/// A bridge read from a name: where it is attached and what it is made of.
struct Bridge {
    /// The locants of the fused system it spans, in the order the name cites them.
    at: Vec<String>,
    els: Vec<u8>,
    saturated: bool,
}

/// The highest plain number among a system's locants: bridge atoms are numbered on from there
/// (P-25.4.4).
fn top_locant(labels: &[String]) -> usize {
    labels
        .iter()
        .filter_map(|l| l.chars().take_while(|c| c.is_ascii_digit()).collect::<String>().parse::<usize>().ok())
        .max()
        .unwrap_or(0)
}

/// Put the bridges on the parent: the elements, bonds and locants of the whole system.
/// Bridge atoms are numbered on from the fused system's highest locant, starting at the end
/// attached to the bridgehead with the highest locant (P-25.4.4).
fn build(parent: &Template, bridges: &[Bridge]) -> Option<(Vec<u8>, Vec<(usize, usize)>, Vec<String>, Vec<usize>)> {
    let mut els: Vec<u8> = parent.atoms.iter().map(|a| a.0).collect();
    let mut labels: Vec<String> = parent.atoms.iter().map(|a| a.1.to_string()).collect();
    let mut bonds: Vec<(usize, usize)> = parent.bonds.iter().map(|&(a, b)| (a as usize, b as usize)).collect();
    let mut fixed: Vec<usize> = Vec::new();
    // Bridges on the fused system itself are numbered before those on other bridges, and of
    // them the one on the bridgehead with the higher locant first; bridges between the same
    // two atoms in the order they are cited (P-25.4.5).
    let heads = |b: &Bridge| -> Option<Vec<std::cmp::Reverse<u32>>> {
        let mut k: Vec<u32> = b.at.iter().map(|l| labels.iter().any(|x| x == l).then(|| crate::hetero::locant_key(l))).collect::<Option<Vec<u32>>>()?;
        k.sort_by(|a, b| b.cmp(a));
        Some(k.into_iter().map(std::cmp::Reverse).collect())
    };
    let mut ordered: Vec<&Bridge> = bridges.iter().collect();
    ordered.sort_by_key(|b| match heads(b) {
        Some(k) => (0, k),
        None => (1, Vec::new()),
    });
    for b in ordered {
        if b.at.len() != 2 || b.els.is_empty() {
            return None;
        }
        let pos = |l: &str| labels.iter().position(|x| x == l);
        let (mut x, mut y) = (pos(&b.at[0])?, pos(&b.at[1])?);
        // The chain is numbered from the end on the higher-numbered bridgehead, and its atoms
        // stand in the order of the name, which begins at the locant cited first:
        // "5,3-(epoxymethano)" has the oxygen atom on 5, "3,5-(epoxymethano)" on 3.
        let mut chain = b.els.clone();
        if crate::hetero::locant_key(&labels[x]) > crate::hetero::locant_key(&labels[y]) {
            std::mem::swap(&mut x, &mut y);
        } else {
            chain.reverse();
        }
        if x == y {
            return None;
        }
        let top = top_locant(&labels);
        let mut prev = y;
        for (k, &e) in chain.iter().enumerate() {
            els.push(e);
            labels.push((top + k + 1).to_string());
            let at = els.len() - 1;
            if b.saturated {
                fixed.push(at);
            }
            bonds.push((prev, at));
            prev = at;
        }
        bonds.push((prev, x));
    }
    Some((els, bonds, labels, fixed))
}

/// The parent fused ring system a bridged name is built on.
fn parent_of(name: &str) -> Option<&'static Template> {
    let n = crate::fused::normalized(name);
    // The name may be written as the book writes it in a bridged name, with the attached
    // locant loose: "1-benzopyran" for "[1]benzopyran".
    let n = if crate::fused::normalized(&crate::fused::cite(&n)) != n && parent_named(&crate::fused::normalized(&crate::fused::cite(&n))).is_some() {
        crate::fused::normalized(&crate::fused::cite(&n))
    } else {
        n
    };
    // Or the other way round, a benzo heterocycle with its locants in brackets: "1,7-ethano-
    // [4,1,2]benzoxadiazine".
    parent_named(&n).or_else(|| {
        let (l, rest) = n.strip_prefix('(')?.split_once(')')?;
        (rest.starts_with("benz") && l.starts_with(|c: char| c.is_ascii_digit())).then(|| parent_named(&format!("{l}-{rest}"))).flatten()
    })
}

fn parent_named(n: &str) -> Option<&'static Template> {
    // Naming one structure asks whether the same name is a bridged one a great many times over,
    // and reading a long fusion name is slow; the answer depends on the name alone (and on
    // whether a name is being read back just now, when the namers answer nothing).
    thread_local! {
        static MEMO: std::cell::RefCell<std::collections::HashMap<(String, bool), Option<&'static Template>>> = std::cell::RefCell::new(std::collections::HashMap::new());
    }
    let key = (n.to_string(), crate::fusedn::verifying());
    if let Some(hit) = MEMO.with(|m| m.borrow().get(&key).copied()) {
        return hit;
    }
    let got = parent_named_uncached(n);
    MEMO.with(|m| {
        let mut m = m.borrow_mut();
        if m.len() > 2048 {
            m.clear();
        }
        m.insert(key, got);
    });
    got
}

fn parent_named_uncached(n: &str) -> Option<&'static Template> {
    if let Some(t) = crate::hetero::TEMPLATES
        .iter()
        .find(|t| crate::fused::normalized(t.name) == n || crate::fused::normalized(&crate::fused::cite(t.name)) == n)
    {
        return Some(t);
    }
    crate::fused::read(n).into_iter().find(|r| r.start == 0 && r.end == n.len() && r.full).map(|r| r.template)
}

/// A run of locants in front of a bridge: "9,10", or "1,4:6,9" for the same bridge twice.
fn locant_sets(s: &str) -> Option<Vec<Vec<String>>> {
    let sets: Vec<Vec<String>> = s.split(':').map(|g| g.split(',').map(|x| x.to_string()).collect()).collect();
    if sets.iter().any(|g| g.len() != 2 || g.iter().any(|l| l.is_empty() || !l.starts_with(|c: char| c.is_ascii_digit()))) {
        return None;
    }
    Some(sets)
}

/// The bridges a name cites in front of its parent, and where the parent's name starts.
fn read_bridges(s: &str) -> Option<(Vec<Bridge>, usize)> {
    let mut eaten = 0;
    let mut out: Vec<Bridge> = Vec::new();
    loop {
        // After the first bridge the next one follows a hyphen: "1,4-epoxy-5,8-methano…".
        let rest = if out.is_empty() { &s[eaten..] } else { s[eaten..].strip_prefix('-').unwrap_or(&s[eaten..]) };
        if !rest.starts_with(|c: char| c.is_ascii_digit()) {
            break;
        }
        let dash = rest.find('-')?;
        let Some(sets) = locant_sets(&rest[..dash]) else { break };
        let mut word = &rest[dash + 1..];
        // "di", "tri" with the same simple bridge over several pairs of locants; "bis", "tris"
        // and parentheses with a composite one.
        let mut want = 1;
        for (k, m) in [(2, "di"), (3, "tri"), (2, "bis"), (3, "tris")] {
            if sets.len() == k && word.starts_with(m) {
                word = &word[m.len()..];
                want = k;
                break;
            }
        }
        if sets.len() != want {
            break;
        }
        let word = word.strip_prefix('(').unwrap_or(word);
        // One simple bridge, or a composite one written as a run of them.
        let mut els: Vec<u8> = Vec::new();
        let mut saturated = true;
        let mut used = 0;
        loop {
            let tail = &word[used..];
            let Some((w, e, sat)) = BRIDGES
                .iter()
                .filter(|(w, _, _)| tail.starts_with(w))
                .max_by_key(|(w, _, _)| w.len())
            else {
                break;
            };
            els.extend_from_slice(e);
            saturated &= sat;
            used += w.len();
            // Stop where the parent's own name begins: "azo" is a bridge, but the "azo" of
            // "2,6-ethanoazocino[4,5-b]indol-4-one" is the start of the parent component.
            let more = &word[used..];
            if !more.starts_with(')') && (parent_of(more).is_some() || crate::fused::read(more).iter().any(|r| r.start == 0)) {
                break;
            }
        }
        if els.is_empty() {
            break;
        }
        let after = word[used..].strip_prefix(')').unwrap_or(&word[used..]);
        for g in &sets {
            out.push(Bridge { at: g.clone(), els: els.clone(), saturated });
        }
        eaten = s.len() - after.len();
    }
    if out.is_empty() {
        return None;
    }
    Some((out, eaten))
}

/// A bridged fused ring system from its name: "1,4-epoxynaphthalene". `shown` is the name the
/// system is to carry, which is the name as written when it comes from the namer, and the name
/// with its brackets turned round when it comes from a name being read.
/// Is this the name of a bridged fused system? Its bridge is saturated where the name says so,
/// which tells a saturated bridge apart from a path of the ring it spans.
pub fn is_bridged(name: &str) -> bool {
    let low = crate::fused::normalized(name);
    let plain = |low: &str| read_bridges(low).is_some_and(|(_, k)| parent_of(low[k..].trim_start_matches('-')).is_some());
    // With replacement prefixes in front: "2,3,9-trioxa-5,8-methanocyclopenta[cd]azulene".
    plain(&low) || (1..low.len()).any(|k| low.is_char_boundary(k) && low[..k].ends_with('-') && low[k..].starts_with(|c: char| c.is_ascii_digit()) && crate::spirofused::read_replacement(&low, k).0 == 0 && plain(&low[k..]))
}

pub fn make(text: &str, shown: &str) -> Option<&'static Template> {
    let (bridges, at) = read_bridges(text)?;
    let parent = parent_of(text[at..].trim_start_matches('-'))?;
    let (els, bonds, labels, fixed) = build(parent, &bridges)?;
    crate::spirofused::keep(shown.to_string(), &els, &labels, &bonds, fixed, Vec::new())
}

/// A bridged fused ring system from a name as the reader meets it, with round brackets.
pub fn construct(text: &str) -> Option<&'static Template> {
    make(text, text)
}

/// Every bridged fused parent in a name whose brackets are written "( )".
pub fn read(s: &str) -> Vec<crate::bridged::Reading> {
    let mut out = Vec::new();
    for start in 0..s.len() {
        if !s.is_char_boundary(start) || !s[start..].starts_with(|c: char| c.is_ascii_digit()) {
            continue;
        }
        if start > 0 && s[..start].ends_with(|c: char| c.is_ascii_alphanumeric()) {
            continue;
        }
        let Some((bridges, at)) = read_bridges(&s[start..]) else { continue };
        // The parent's name is the longest word after the bridges that is a ring system; the
        // rest of the name is the suffix, so a stem ("naphthalen-2-ol") counts too.
        let after = &s[start + at..];
        let off = if after.starts_with('-') { 1 } else { 0 };
        let tail = &after[off..];
        let mut end = tail.len();
        while end > 0 {
            if !tail.is_char_boundary(end) {
                end -= 1;
                continue;
            }
            for (word, full) in [(tail[..end].to_string(), true), (format!("{}e", &tail[..end]), false)] {
                let Some(parent) = parent_of(&word) else { continue };
                let Some((els, bonds, labels, fixed)) = build(parent, &bridges) else { continue };
                let name = format!("{}{}{}", &s[start..start + at], if off == 1 { "-" } else { "" }, word);
                let Some(t) = crate::spirofused::keep(crate::fused::normalized(&name), &els, &labels, &bonds, fixed.clone(), Vec::new()) else { continue };
                out.push(crate::bridged::Reading {
                    start,
                    end: start + at + off + end,
                    template: t,
                    full,
                    doubles: Vec::new(),
                    triples: Vec::new(),
                });
                // Replacement prefixes in front of a bridged hydrocarbon, for the heteroatoms of
                // the fused system and of the bridges alike (P-25.5.1.2):
                // "2,3,9-trioxa-5,8-methanocyclopenta(cd)azulene".
                let (from, repl) = crate::spirofused::read_replacement(s, start);
                if from < start && !repl.is_empty() && els.iter().all(|&e| e == C) {
                    let mut hels = els.clone();
                    let placed = repl.iter().all(|(l, el)| match labels.iter().position(|x| x == l) {
                        Some(k) if hels[k] == C => {
                            hels[k] = *el;
                            true
                        }
                        _ => false,
                    });
                    if placed {
                        if let Some(ht) = crate::fusedn::replacement_text(&hels, &labels, t.name).and_then(|name| crate::spirofused::keep(name, &hels, &labels, &bonds, fixed, Vec::new())) {
                            out.push(crate::bridged::Reading {
                                start: from,
                                end: start + at + off + end,
                                template: ht,
                                full,
                                doubles: Vec::new(),
                                triples: Vec::new(),
                            });
                        }
                    }
                }
                break;
            }
            if out.last().is_some_and(|r| r.start == start) {
                break;
            }
            end -= 1;
        }
    }
    out
}

/// The prefix for a bridge the namer may use: a saturated chain of one element ("methano",
/// "epoxy", "disulfano"), or two atoms with a double bond, "etheno" and "diazeno". The longer
/// unsaturated bridges of P-25.4.2.1.1, whose names carry the locant of their own double bond,
/// are read but not written: the saturated name and "etheno" cover what Formula draws.
fn bridge_word(els: &[u8], saturated: bool) -> Option<&'static str> {
    if !saturated && !(els == [C, C] || els == [C] || els == [N, N]) {
        return None;
    }
    BRIDGES.iter().find(|(w, e, sat)| *e == els && *sat == saturated && !READ_ONLY.contains(w)).map(|(w, _, _)| *w)
}

/// A composite bridge (P-25.4.2.3): a saturated chain of more than one element, written as the
/// simple bridges it is made of, "(epoxymethano)", "(azanoethano)", from the end with the senior
/// one: the earlier heteroatom, then the longer chain. With the word, whether that is the order
/// of `els`; none where the two ends are alike, as in "(methanooxymethano)".
fn composite_word(els: &[u8]) -> Option<(String, Option<bool>)> {
    let parts = |els: &[u8]| -> Option<Vec<(usize, std::cmp::Reverse<usize>, &'static str)>> {
        let rank = |e: u8| crate::rules::REPLACEMENT_PREFIXES.iter().position(|h| h.0 == e).unwrap_or(usize::MAX);
        els.chunk_by(|a, b| a == b).map(|run| Some((rank(run[0]), std::cmp::Reverse(run.len()), bridge_word(run, true)?))).collect()
    };
    let there = parts(els)?;
    let back = parts(&els.iter().rev().copied().collect::<Vec<u8>>())?;
    if there.len() < 2 {
        return None;
    }
    let way = match there.cmp(&back) {
        std::cmp::Ordering::Equal => None,
        o => Some(o == std::cmp::Ordering::Less),
    };
    // Only the first part keeps its "ep" or "epi": "(epoxysulfanooxy)".
    let later = |w: &'static str| if w == "epoxy" { "oxy" } else { w.strip_prefix("epi").unwrap_or(w) };
    let text: String = if way == Some(false) { &back } else { &there }.iter().enumerate().map(|(k, p)| if k == 0 { p.2 } else { later(p.2) }).collect();
    Some((format!("({text})"), way))
}

/// Name a ring system as a fused one with a bridge across it: the bridge is a chain of atoms
/// whose removal leaves a fused ring system with a name of its own (P-25.4.3.4).
pub fn name_system(atoms: &[usize], el: &dyn Fn(usize) -> u8, ring_nbs: &dyn Fn(usize) -> Vec<usize>, saturated_at: &dyn Fn(usize) -> bool, order: &dyn Fn(usize, usize) -> u8) -> Option<(&'static Template, Vec<Vec<usize>>)> {
    name_plain(atoms, el, ring_nbs, saturated_at, order).or_else(|| name_replaced(atoms, el, ring_nbs, saturated_at, order))
}

/// A bridged system whose fused part can only be named by replacement (P-25.5.1.1): the bridged
/// hydrocarbon is named, and every heteroatom, in the fused system or in a bridge, is a
/// replacement prefix in front of it with the lowest locants the hydrocarbon's numbering
/// allows — "2,3,9-trioxa-5,8-methanocyclopenta[cd]azulene" (P-25.5.1.2).
fn name_replaced(atoms: &[usize], el: &dyn Fn(usize) -> u8, ring_nbs: &dyn Fn(usize) -> Vec<usize>, saturated_at: &dyn Fn(usize) -> bool, order: &dyn Fn(usize, usize) -> u8) -> Option<(&'static Template, Vec<Vec<usize>>)> {
    if atoms.iter().all(|&a| el(a) == C) || atoms.iter().any(|&a| !matches!(el(a), C | N | O | S | SE | TE | P)) {
        return None;
    }
    // An oxygen or sulfur atom between two bridgeheads stands for a saturated carbon here.
    let sat = |a: usize| saturated_at(a) || (matches!(el(a), O | S | SE | TE) && ring_nbs(a).len() == 2);
    let (h, maps) = name_plain(atoms, &|_| C, ring_nbs, &sat, order)?;
    let fixed = crate::spirofused::fixed(h).unwrap_or_default();
    // Only where the fused system itself has no fusion name with its heteroatoms.
    let map = maps.first()?;
    let rest: Vec<usize> = (0..map.len()).filter(|k| !fixed.contains(k)).map(|k| map[k]).collect();
    if rest.iter().all(|&a| el(a) == C) {
        return None;
    }
    let rest_nbs = |a: usize| ring_nbs(a).into_iter().filter(|b| rest.contains(b)).collect::<Vec<_>>();
    let parent = crate::fused::name_system(&rest, el, &rest_nbs);
    if !parent.is_some_and(|(t, _)| crate::fusedn::was_replaced(t.name)) {
        return None;
    }
    let key = |m: &Vec<usize>| -> Vec<Vec<u32>> {
        let locs = |f: &dyn Fn(u8) -> bool| -> Vec<u32> {
            let mut v: Vec<u32> = m.iter().enumerate().filter(|(_, a)| f(el(**a))).map(|(k, _)| crate::hetero::locant_key(h.atoms[k].1)).collect();
            v.sort();
            v
        };
        // All heteroatoms together first, then in the order of the replacement prefixes.
        vec![locs(&|e| e != C), locs(&|e| e == O), locs(&|e| e == S), locs(&|e| e == SE), locs(&|e| e == TE), locs(&|e| e == N), locs(&|e| e == P)]
    };
    let low = maps.iter().map(key).min()?;
    let maps: Vec<Vec<usize>> = maps.into_iter().filter(|m| key(m) == low).collect();
    let t_els: Vec<u8> = maps.first()?.iter().map(|&a| el(a)).collect();
    let labels: Vec<String> = h.atoms.iter().map(|a| a.1.to_string()).collect();
    let name = crate::fusedn::replacement_text(&t_els, &labels, h.name)?;
    let bonds: Vec<(usize, usize)> = h.bonds.iter().map(|&(a, b)| (a as usize, b as usize)).collect();
    let t = crate::spirofused::keep(name, &t_els, &labels, &bonds, fixed, Vec::new())?;
    Some((t, maps))
}

fn name_plain(atoms: &[usize], el: &dyn Fn(usize) -> u8, ring_nbs: &dyn Fn(usize) -> Vec<usize>, saturated_at: &dyn Fn(usize) -> bool, order: &dyn Fn(usize, usize) -> u8) -> Option<(&'static Template, Vec<Vec<usize>>)> {
    let n = atoms.len();
    if n < 7 || n > 40 {
        return None;
    }
    let pos = |a: usize| atoms.iter().position(|&x| x == a);
    let adj: Vec<Vec<usize>> = atoms.iter().map(|&a| ring_nbs(a).into_iter().filter_map(pos).collect()).collect();
    let bonds: usize = adj.iter().map(|x| x.len()).sum::<usize>() / 2;
    // A bridged fused system has at least three rings: two fused, one made by the bridge.
    if bonds < n + 2 {
        return None;
    }
    // An oxygen or sulfur atom between two bridgeheads is a saturated bridge whatever the rings
    // round it hold: "1,4-epoxynaphthalene".
    let sat_at = |k: usize| saturated_at(atoms[k]) || (matches!(el(atoms[k]), O | S | SE | TE) && adj[k].len() == 2);
    // Each chain of atoms between two branch points is a bridge to try; `gone` are the atoms of
    // bridges taken away already.
    let chains = |gone: &[usize]| -> Vec<(usize, usize, Vec<usize>)> {
        let deg = |k: usize| adj[k].iter().filter(|x| !gone.contains(x)).count();
        let mut out = Vec::new();
        for s in 0..n {
            if gone.contains(&s) || deg(s) < 3 {
                continue;
            }
            for &first in &adj[s] {
                if gone.contains(&first) {
                    continue;
                }
                let mut chain = vec![first];
                while chain.len() <= 8 {
                    let last = *chain.last().unwrap();
                    if deg(last) >= 3 {
                        break;
                    }
                    let Some(&next) = adj[last].iter().find(|&&v| v != s && !gone.contains(&v) && !chain.contains(&v)) else { break };
                    chain.push(next);
                }
                let &far = chain.last().unwrap();
                if deg(far) < 3 || far <= s || chain.len() < 2 || chain.len() > 9 {
                    continue;
                }
                // The bridge is the chain without the bridgehead at its far end.
                out.push((s, far, chain[..chain.len() - 1].to_vec()));
            }
        }
        out
    };
    let mut best: Option<(Vec<i64>, String)> = None;
    let mut consider = |bridges: &[&(usize, usize, Vec<usize>)], best: &mut Option<(Vec<i64>, String)>| {
        // The word for each bridge, and which way round it is read, where that matters.
        let mut words: Vec<(String, Option<bool>)> = Vec::new();
        for (_, _, inner) in bridges {
            let els: Vec<u8> = inner.iter().map(|&k| el(atoms[k])).collect();
            let sat = inner.iter().all(|&k| sat_at(k));
            // "etheno" and "diazeno" are a double bond between the bridge's two atoms; a triple
            // bond there is no bridge this module names.
            // "metheno" is one carbon atom with a double bond to a bridgehead.
            let metheno = inner.len() == 1 && els == [C];
            if !sat && !metheno && !(inner.len() == 2 && matches!(order(atoms[inner[0]], atoms[inner[1]]), 2 | 4)) {
                return;
            }
            let word = bridge_word(&els, sat).map(|w| (w.to_string(), None)).or_else(|| sat.then(|| composite_word(&els)).flatten());
            let Some(word) = word else { return };
            words.push(word);
        }
        let gone = |k: usize| bridges.iter().any(|b| b.2.contains(&k));
        let rest: Vec<usize> = (0..n).filter(|&k| !gone(k)).collect();
        if rest.len() < 8 {
            return;
        }
        let rest_atoms: Vec<usize> = rest.iter().map(|&k| atoms[k]).collect();
        let rest_nbs = |a: usize| ring_nbs(a).into_iter().filter(|&b| pos(b).is_some_and(|k| !gone(k))).collect::<Vec<_>>();
        let rest_bonds: usize = rest_atoms.iter().map(|&a| rest_nbs(a).len()).sum::<usize>() / 2;
        if rest_bonds + 1 < rest_atoms.len() + 2 {
            return;
        }
        // A chain between two neighbours that have no other ring in common is one more ring fused
        // on at the side, not a bridge: that is a fusion name's own affair.
        let beside = |b: &(usize, usize, Vec<usize>)| {
            let two = |k: usize| adj[k].iter().filter(|x| !gone(**x)).count() == 2;
            adj[b.0].contains(&b.1) && two(b.0) && two(b.1)
        };
        if bridges.iter().any(|b| beside(b)) {
            return;
        }
        // What three bridges leave must be a fused system at all, which is quick to tell,
        // before a name is looked for.
        let shape = {
            let at = |a: usize| rest_atoms.iter().position(|&x| x == a);
            let radj: Vec<Vec<usize>> = rest_atoms.iter().map(|&a| rest_nbs(a).into_iter().filter_map(at).collect()).collect();
            crate::fusedn::shape_of(&radj)
        };
        if bridges.len() > 2 && shape.is_none() {
            return;
        }
        // Saturated positions of the fused system are carried by the name as indicated
        // hydrogen and hydro prefixes (P-25.7.1.3, P-58.2.3.1): the writer places them.
        // The fused system that is left, with the name and numbering it has of its own.
        let all_saturated = rest_atoms.iter().all(|&a| saturated_at(a));
        let named = crate::hetero::match_system(&rest_atoms, &|i| el(i), &rest_nbs, all_saturated)
            .map(|(ti, maps)| (&crate::hetero::TEMPLATES[ti], maps))
            .or_else(|| crate::fused::name_system(&rest_atoms, &|i| el(i), &rest_nbs));
        let Some((ptpl, pmaps)) = named else { return };
        if ptpl.atoms.len() < 8 {
            return;
        }
        // A fused system that has only a replacement name takes the bridges' heteroatoms into
        // that name too (P-25.5.1.2): see `name_replaced`.
        if crate::fusedn::was_replaced(ptpl.name) {
            return;
        }
        // The fused system to be bridged has as many rings and as many atoms as can be and as
        // few heteroatoms (P-25.4.3.4.2 (a)-(c)), and keeps as many of its double bonds as it
        // can, so that a saturated bridge is preferred to a ring made saturated by "hydro"
        // prefixes (j).
        let rings = (rest_bonds + 1 - rest_atoms.len()) as i64;
        let hetero = rest_atoms.iter().filter(|&&a| el(a) != C).count() as i64;
        let sp3 = rest_atoms.iter().filter(|&&a| saturated_at(a)).count() as i64;
        // Then the most senior ring system (d): of carbocycles, the one with the larger rings,
        // then with more rings in a row (P-44.2.2.2.3) — "dicyclohepta[a,e][8]annulene", not
        // "dicyclohepta[a,d][8]annulene".
        let mut senior: Vec<i64> = Vec::new();
        if let (0, Some((sizes, row))) = (hetero, &shape) {
            senior.extend(sizes.iter().map(|&x| -(x as i64)));
            senior.push(-(*row as i64));
        }
        for map in &pmaps {
            let label = |a: usize| map.iter().position(|&x| x == a).map(|k| ptpl.atoms[k].1.to_string());
            // Each bridge with its two locants; divalent symmetric bridges cite them in
            // numerical order (P-25.4.3.2.1), the others in the order of their words
            // (P-25.4.3.2.2).
            let mut cited: Vec<(&str, u32, u32, String, String, &str)> = Vec::new();
            for (b, (w, way)) in bridges.iter().zip(&words) {
                let (Some(la), Some(lb)) = (label(atoms[b.0]), label(atoms[b.1])) else { return };
                let (ka, kb) = (crate::hetero::locant_key(&la), crate::hetero::locant_key(&lb));
                let bare = w.trim_start_matches('(');
                if way.unwrap_or(ka <= kb) {
                    cited.push((bare, ka, kb, la, lb, w));
                } else {
                    cited.push((bare, kb, ka, lb, la, w));
                }
            }
            // Bridges go in alphabetical order, like ones together (P-25.4.3.1).
            cited.sort();
            // The lowest locants for all the bridgeheads as a set, then in the order they are
            // cited (P-25.4.3.3).
            let mut set: Vec<i64> = cited.iter().flat_map(|c| [c.1 as i64, c.2 as i64]).collect();
            let in_order = set.clone();
            set.sort();
            let mut key = vec![-rings, -(ptpl.atoms.len() as i64), hetero];
            key.extend(senior.iter().copied());
            key.push(sp3);
            key.extend(set);
            key.extend(in_order);
            if best.as_ref().is_some_and(|b| b.0 <= key) {
                continue;
            }
            let mut name = String::new();
            let mut k = 0;
            while k < cited.len() {
                let same = cited[k..].iter().take_while(|c| c.0 == cited[k].0).count();
                let pairs: Vec<String> = cited[k..k + same].iter().map(|c| format!("{},{}", c.3, c.4)).collect();
                if !name.is_empty() {
                    name.push('-');
                }
                // (The book sets "metheno" in parentheses after a multiplying prefix:
                // "12,19:13,18-di(metheno)dinaphtho[2,3-a:2′,3′-o]pentaphene", P-25.5.3.)
                let word = if same > 1 && cited[k].0 == "metheno" { "(metheno)".to_string() } else { cited[k].5.to_string() };
                let times = if cited[k].5.starts_with('(') { ["", "bis", "tris"] } else { ["", "di", "tri"] };
                name.push_str(&format!("{}-{}{}", pairs.join(":"), times[(same - 1).min(2)], word));
                k += same;
            }
            // A benzo heterocycle keeps its locants as it has them, after a hyphen:
            // "4a,7-ethano-1-benzopyran", "3a,7a-methano-2-benzofuran" (P-25.7.1.3.3, P-31.1.4.3.4),
            // "1,5-methano-3-benzazepine".
            if ptpl.name.starts_with(|c: char| c.is_ascii_digit()) && ptpl.name.contains("-benz") {
                name.push('-');
                name.push_str(ptpl.name);
            } else {
                name.push_str(&crate::fused::cite(ptpl.name));
            }
            *best = Some((key, name));
        }
    };
    let first = chains(&[]);
    for c in &first {
        consider(&[c], &mut best);
    }
    // Failing one bridge, two: the fused system keeps as many rings as it can (P-25.4.3.4.2 (a)).
    if best.is_none() && n <= 40 {
        let mut seen: Vec<Vec<usize>> = Vec::new();
        'two: for c1 in &first {
            for c2 in chains(&c1.2) {
                if c2.2.iter().any(|k| c1.2.contains(k)) {
                    continue;
                }
                let mut both: Vec<usize> = c1.2.iter().chain(c2.2.iter()).copied().collect();
                both.sort();
                if seen.contains(&both) {
                    continue;
                }
                seen.push(both);
                if seen.len() > 150 {
                    break 'two;
                }
                consider(&[c1, &c2], &mut best);
            }
        }
    }
    // Failing two, three, in a system of rings enough to leave a fused one:
    // "6,13-methano-2,14:7,9-dipropanodicyclohepta[a,e][8]annulene".
    if best.is_none() && n <= 32 && bonds + 1 >= n + 5 {
        let mut seen: Vec<Vec<usize>> = Vec::new();
        'three: for c1 in &first {
            for c2 in chains(&c1.2) {
                if c2.2.iter().any(|k| c1.2.contains(k)) {
                    continue;
                }
                let two: Vec<usize> = c1.2.iter().chain(c2.2.iter()).copied().collect();
                for c3 in chains(&two) {
                    if c3.2.iter().any(|k| two.contains(k)) {
                        continue;
                    }
                    let mut all: Vec<usize> = two.iter().chain(c3.2.iter()).copied().collect();
                    all.sort();
                    if seen.contains(&all) {
                        continue;
                    }
                    seen.push(all);
                    if seen.len() > 400 {
                        break 'three;
                    }
                    consider(&[c1, &c2, &c3], &mut best);
                }
            }
        }
    }
    let (_, name) = best.as_ref()?;
    // The name has to read back as this very system, which `maps_for` settles: it finds how the
    // template's atoms sit on the drawn ones, and nothing if they do not fit.
    let t = make(&crate::fused::normalized(name), name)?;
    let maps = maps_for(t, atoms, el, ring_nbs)?;
    Some((t, maps))
}

/// Every way a template's atoms sit on the drawn ones, by walking the graph from each atom
/// whose element and degree agree.
pub(crate) fn maps_for(t: &Template, atoms: &[usize], el: &dyn Fn(usize) -> u8, ring_nbs: &dyn Fn(usize) -> Vec<usize>) -> Option<Vec<Vec<usize>>> {
    let n = t.atoms.len();
    if n != atoms.len() {
        return None;
    }
    let pos = |a: usize| atoms.iter().position(|&x| x == a);
    let adj: Vec<Vec<usize>> = atoms.iter().map(|&a| ring_nbs(a).into_iter().filter_map(pos).collect()).collect();
    let mut tadj = vec![Vec::new(); n];
    for &(a, b) in t.bonds {
        tadj[a as usize].push(b as usize);
        tadj[b as usize].push(a as usize);
    }
    let mut out: Vec<Vec<usize>> = Vec::new();
    let mut map = vec![usize::MAX; n];
    let mut used = vec![false; n];
    fn walk(k: usize, n: usize, t: &Template, tadj: &[Vec<usize>], adj: &[Vec<usize>], els: &[u8], map: &mut Vec<usize>, used: &mut Vec<bool>, out: &mut Vec<Vec<usize>>) {
        // (Coronene alone has twelve ways, and each may be the one that gives the lowest locant.)
        if out.len() >= 48 {
            return;
        }
        if k == n {
            out.push(map.clone());
            return;
        }
        for c in 0..n {
            if used[c] || els[c] != t.atoms[k].0 || adj[c].len() != tadj[k].len() {
                continue;
            }
            if tadj[k].iter().filter(|&&j| j < k).any(|&j| !adj[c].contains(&map[j])) {
                continue;
            }
            if (0..k).any(|j| !tadj[k].contains(&j) && adj[c].contains(&map[j])) {
                continue;
            }
            map[k] = c;
            used[c] = true;
            walk(k + 1, n, t, tadj, adj, els, map, used, out);
            used[c] = false;
            map[k] = usize::MAX;
        }
    }
    let els: Vec<u8> = atoms.iter().map(|&a| el(a)).collect();
    walk(0, n, t, &tadj, &adj, &els, &mut map, &mut used, &mut out);
    if out.is_empty() {
        return None;
    }
    Some(out.into_iter().map(|m| m.into_iter().map(|k| atoms[k]).collect()).collect())
}
