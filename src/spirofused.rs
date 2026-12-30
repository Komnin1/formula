//! Spiro ring systems with a fused or bridged component (IUPAC 2013, P-24.3 to P-24.7).
//!
//! The components' own names are cited with the spiro atoms' locants between them; each
//! component cited later gets one more prime.
//! - A chain starts with the end component that comes first in alphanumerical order:
//!   "spiro[cyclopentane-1,1′-indene]",
//!   "dispiro[[1,3]dioxolane-2,3′-bicyclo[3.2.1]octane-6′,2″-[1,3]dioxolane]".
//!   Identical components make "1,1′-spirobi[indene]" and "3,3′:6′,6″-dispiroter[…]".
//! - A branched system (one component carrying three or more others, P-24.7) starts with the
//!   end component first in alphanumerical order, then the central one, then the others in
//!   alphanumerical order, identical ones grouped:
//!   "trispiro[cyclopentane-1,1′-cyclohexane-3′,2″-imidazole-5′,1‴-indene]",
//!   "3H-trispiro[[1,4]benzodioxine-2,1′-cycloheptane-3′,1″:5′,1‴-bis(cyclopentane)]". When
//!   all the end components are the same, the central one comes first:
//!   "trispiro[[1,3,5]trithiane-2,2′:4,2″:6,2‴-tris(bicyclo[2.2.1]heptane)]".
//! - Deeper branching (P-24.7.4): monocyclic components spiro-fused together are one unit with a
//!   von Baeyer name; with none, a branched part is named first and its priming continued:
//!   "trispiro{trispiro[cyclohexane-1,2′:3,2″:5,2‴-tris(bicyclo[2.2.1]heptane)]-5′,1′′′′:…}".
//!
//! Each component keeps its own numbering, with its spiro atoms as low as that numbering
//! allows. Heteroatoms in a component named as a carbon ring (a von Baeyer system, or a
//! monocycle of more than ten members) are replacement prefixes in front of the whole name:
//! "3-thiaspiro[bicyclo[2.2.2]octane-2,9′-fluorene]" (P-24.5.4). Double bonds in such a
//! component, or in a cycloalkane component, are "ene" endings after the whole name:
//! "4,5-dihydro-3H-spiro[[1]benzofuran-2,1′-cyclohexan]-2′-ene" (P-31.1.5.2.1).
//!
//! The whole system becomes one template: the first component's atoms with their own locants,
//! then each next one's with its primes. Hydro prefixes and indicated hydrogen then work as for
//! any fused system; spiro atoms and components named as carbon or saturated rings never take
//! part.
//!
//! Heteromonocycles with no retained name are named here too: Hantzsch–Widman names up to ten
//! atoms ("oxocane", "2,3-dihydro-1,4-dioxine"), replacement prefixes on the cycloalkane above
//! ("1,4,7,10-tetraoxacyclododecane", "1-oxacycloundeca-2,4,6,8,10-pentaene").

use std::collections::{HashMap, HashSet};
use std::sync::Mutex;

use crate::hetero::{self, Template, locant_key};

/// "dispiro", "trispiro", … by the number of spiro atoms.
const MULT: [&str; 31] = ["", "", "di", "tri", "tetra", "penta", "hexa", "hepta", "octa", "nona", "deca", "undeca", "dodeca", "trideca", "tetradeca", "pentadeca", "hexadeca", "heptadeca", "octadeca", "nonadeca", "icosa", "henicosa", "docosa", "tricosa", "tetracosa", "pentacosa", "hexacosa", "heptacosa", "octacosa", "nonacosa", "triaconta"];
/// Identical components grouped: "bis(cyclopentane)", "tris(bicyclo[2.2.1]heptane)".
const MULT_GROUP: [&str; 21] = crate::rules::MULT_COMPLEX;
/// A chain of identical components: "spirobi", "dispiroter", "trispiroquater" (P-24.4, with
/// the ring assembly numerals).
const SAME: [&str; 12] = crate::rules::ASSEMBLY_NUMERALS;
/// Replacement prefixes in order of citation (P-22.2.2.1.3; the elements the namer takes).
/// Replacement prefixes in decreasing seniority, P-21.2.4 and P-22.2.2.1 (src/iupac_rules.txt).
pub const HETERO: [(u8, &str); 18] = crate::rules::REPLACEMENT_PREFIXES;

/// A component: its name and atoms in numbering order.
#[derive(Clone)]
struct Comp {
    name: String,
    els: Vec<u8>,
    labels: Vec<String>,
    bonds: Vec<(usize, usize)>,
    /// Named as a saturated ring ("cyclohexane", "piperidine", "bicyclo[2.2.1]heptane"): no
    /// hydro prefixes or indicated hydrogen there.
    saturated: bool,
    /// Named as a carbon ring: double bonds are "ene" endings and heteroatoms are replacement
    /// prefixes.
    carbon: bool,
    /// A spiro system named on its own and used as one component (P-24.7.4 b): which of its
    /// positions take no hydro prefixes, and which take "ene" endings.
    own: Option<Info>,
    /// Prime levels its own locants already use ("4′", "2‴"); the components cited after it
    /// continue from there (P-24.7.4 b). 0 for an ordinary component.
    levels: usize,
}

/// A spiro atom between two components, by their places in the order of citation:
/// (earlier component, its position; later component, its position).
type Join = (usize, usize, usize, usize);

/// What the namer needs to know about one of these templates.
#[derive(Clone)]
pub struct Info {
    /// Template positions that never take hydro prefixes or indicated hydrogen.
    pub fixed: Vec<usize>,
    /// Positions whose double bonds are "ene" endings.
    pub ene: Vec<usize>,
}

struct Kept {
    tpl: &'static Template,
    info: Info,
}

static KEPT: Mutex<Option<HashMap<String, Kept>>> = Mutex::new(None);

/// About a template made here; None for any other template.
pub fn info(t: &Template) -> Option<Info> {
    let kept = KEPT.lock().unwrap_or_else(|e| e.into_inner());
    kept.as_ref()?.get(t.name).filter(|k| std::ptr::eq(k.tpl, t)).map(|k| k.info.clone())
}

/// The positions that never take hydro prefixes or indicated hydrogen.
pub fn fixed(t: &Template) -> Option<Vec<usize>> {
    // The two ends of a ring assembly's double-bond junction are held by that bond.
    info(t).map(|i| i.fixed).or_else(|| crate::assembly::ylidene(t).map(|(a, b)| vec![a, b]))
}

/// A cycloalkane component of `n` atoms.
fn cycloalkane(n: usize) -> Option<Comp> {
    let stem = crate::iupac::STEMS.get(n).filter(|s| !s.is_empty())?;
    Some(Comp {
        name: format!("cyclo{}ane", stem),
        els: vec![6; n],
        labels: (1..=n).map(|k| k.to_string()).collect(),
        bonds: (0..n).map(|k| (k, (k + 1) % n)).collect(),
        saturated: true,
        carbon: true,
        own: None,
        levels: 0,
    })
}

fn from_template(t: &Template) -> Comp {
    // Made by the von Baeyer namer, or read from a name ("read:bicyclo(2.2.1)heptane").
    let generated = crate::bridged::is_generated(t) || t.name.starts_with("read:");
    let name = t.name.trim_start_matches("read:");
    let name = if generated { name.replace('(', "[").replace(')', "]") } else { name.to_string() };
    let own = info(t);
    let labels: Vec<String> = t.atoms.iter().map(|a| a.1.to_string()).collect();
    let levels = if own.is_some() && name.contains("spiro") { 1 + labels.iter().map(|l| prime_count(l)).max().unwrap_or(0) } else { 0 };
    Comp {
        name,
        els: t.atoms.iter().map(|a| a.0).collect(),
        labels,
        bonds: t.bonds.iter().map(|&(a, b)| (a as usize, b as usize)).collect(),
        saturated: t.saturated || generated,
        carbon: generated,
        own,
        levels,
    }
}

/// How many primes a locant carries: "4″a" → 2.
fn prime_count(l: &str) -> usize {
    l.chars().map(|c| match c {
        '′' | '\'' => 1,
        '″' => 2,
        '‴' => 3,
        _ => 0,
    }).sum()
}

/// The prime level of the component cited at `i`. After a spiro unit cited first, the priming
/// continues from the unit's own (P-24.7.4 b): its last component is ‴, so the next is ′′′′.
fn level(first: &Comp, i: usize) -> usize {
    if i == 0 { 0 } else { i + first.levels.max(1) - 1 }
}

/// The Hantzsch–Widman name of a saturated ring (`saturated`) or of its fully unsaturated
/// form: "1,4-dioxine", "1,3-dithiole", "1,2,4-trioxolane" (IUPAC P-22.2.2.1).
pub(crate) fn hw_name_as(els: &[u8], saturated: bool) -> Option<String> {
    let n = els.len();
    if n > 10 && !saturated {
        return large_ine_name(els);
    }
    if !(3..=10).contains(&n) {
        return None;
    }
    let has_n = els.contains(&7);
    // "irine" only where nitrogen is the one kind of heteroatom: "oxazirene" (P-22.2.2.1.4).
    let only_n = has_n && els.iter().all(|&e| e == 6 || e == 7);
    let present: Vec<(u8, &str)> = HETERO.iter().copied().filter(|h| els.contains(&h.0)).collect();
    let last = present.last()?.0;
    let stem = match (n, saturated) {
        (3, true) => if has_n { "iridine" } else { "irane" },
        (4, true) => if has_n { "etidine" } else { "etane" },
        (5, true) => if has_n { "olidine" } else { "olane" },
        (6, true) => if matches!(last, 8 | 16 | 34 | 52 | 83) { "ane" } else { "inane" },
        (7, true) => "epane",
        (8, true) => "ocane",
        (9, true) => "onane",
        (_, true) => "ecane",
        (3, false) => if only_n { "irine" } else { "irene" },
        (4, false) => "ete",
        (5, false) => "ole",
        (6, false) => if matches!(last, 5 | 15 | 33 | 51) { "inine" } else { "ine" },
        (7, false) => "epine",
        (8, false) => "ocine",
        (9, false) => "onine",
        (_, false) => "ecine",
    };
    if els.iter().any(|&e| e != 6 && !HETERO.iter().any(|h| h.0 == e)) {
        return None;
    }
    // Retained names of rings with one chalcogen atom (Table 2.2): "selenophene", "2H-selenopyran".
    if present.len() == 1 && els.iter().filter(|&&e| e != 6).count() == 1 && !saturated {
        let retained = match (n, last) {
            (5, 8) => Some("furan"),
            (5, 16) => Some("thiophene"),
            (5, 34) => Some("selenophene"),
            (5, 52) => Some("tellurophene"),
            (6, 8) => Some("pyran"),
            (6, 16) => Some("thiopyran"),
            (6, 34) => Some("selenopyran"),
            (6, 52) => Some("telluropyran"),
            _ => None,
        };
        if let Some(r) = retained {
            return Some(r.to_string());
        }
    }
    // "a" is dropped before a vowel: "oxa" + "aza" → "oxaza", "thia" + "olane" → "thiolane".
    let mut text = String::new();
    let push = |t: &mut String, w: &str| {
        if t.ends_with('a') && w.starts_with(['a', 'e', 'i', 'o', 'u']) {
            t.pop();
        }
        t.push_str(w);
    };
    // The multiplier's "a" goes too: "tetroxa" (P-22.2.2.1.2).
    for (el, word) in &present {
        let k = els.iter().filter(|&&e| e == *el).count();
        push(&mut text, MULT[k.min(30)]);
        push(&mut text, word);
    }
    push(&mut text, stem);
    // Locants in the order the prefixes are cited: "1,6,2-dioxazepane" (P-22.2.2.1.3).
    let locs: Vec<String> = present.iter().flat_map(|h| (0..n).filter(move |&k| els[k] == h.0)).map(|k| (k + 1).to_string()).collect();
    // In a three-membered ring two heteroatoms can only be neighbours: "oxazirene", "diazirine".
    // A ring of one element throughout has no place to tell, "hexasilinane", "pentazolidine"
    // (P-22.2.5), nor has one with a single carbon atom, "trioxetane", "tetrathiolane"
    // (P-14.3.4.4).
    Some(if locs.len() == 1 || n == 3 || (locs.len() + 1 >= n && present.len() == 1) { text } else { format!("{}-{}", locs.join(","), text) })
}

/// A mancude heteromonocycle of more than ten members as a component of a fusion name: the
/// replacement name of the saturated ring with "ine" for "ane", every locant in front in the
/// order of the prefixes — "1,8-dioxacyclooctadecine", "azacycloundecine" (P-25.2.2.1.2).
fn large_ine_name(els: &[u8]) -> Option<String> {
    let n = els.len();
    let stem = crate::iupac::STEMS.get(n).filter(|s| !s.is_empty())?;
    if els.iter().any(|&e| e != 6 && !HETERO.iter().any(|h| h.0 == e)) {
        return None;
    }
    let present: Vec<(u8, &str)> = HETERO.iter().copied().filter(|h| els.contains(&h.0)).collect();
    if present.is_empty() {
        return None;
    }
    let mut text = String::new();
    for (el, word) in &present {
        let k = els.iter().filter(|&&e| e == *el).count();
        text.push_str(MULT[k.min(30)]);
        text.push_str(word);
    }
    text.push_str(&format!("cyclo{}ine", stem));
    let locs: Vec<String> = present.iter().flat_map(|h| (0..n).filter(move |&k| els[k] == h.0)).map(|k| (k + 1).to_string()).collect();
    Some(if locs.len() == 1 { text } else { format!("{}-{}", locs.join(","), text) })
}

/// Numbering of a heteromonocycle: locant 1 for the heteroatom first in the order O, S, N, P,
/// B, then the heteroatoms as low as possible as a set, then in that order (P-22.2.2.1.3,
/// P-22.2.3.2.3).
pub(crate) fn hw_key(els: &[u8]) -> (usize, Vec<usize>, Vec<usize>) {
    let first = HETERO.iter().position(|h| h.0 == els[0]).unwrap_or(HETERO.len());
    let set: Vec<usize> = (0..els.len()).filter(|&k| els[k] != 6).collect();
    let seniority: Vec<usize> = HETERO.iter().flat_map(|h| (0..els.len()).filter(move |&k| els[k] == h.0)).collect();
    (first, set, seniority)
}

/// A single ring as a template: atoms 1…n.
fn single(name: String, els: Vec<u8>, fixed: Vec<usize>, ene: Vec<usize>) -> Option<&'static Template> {
    let n = els.len();
    let labels: Vec<String> = (1..=n).map(|k| k.to_string()).collect();
    let bonds: Vec<(usize, usize)> = (0..n).map(|k| (k, (k + 1) % n)).collect();
    keep(name, &els, &labels, &bonds, fixed, ene)
}

/// The name of a ring of more than ten atoms with heteroatoms: replacement prefixes on the
/// cycloalkane, "1,4,7,10-tetraoxacyclododecane", "1-oxa-4,8,11-triazacyclotetradecane"; a
/// single heteroatom has no locant, "thiacyclododecane" (P-22.2.3).
pub(crate) fn large_ring_name(els: &[u8]) -> Option<String> {
    let n = els.len();
    let core = format!("cyclo{}ane", crate::iupac::STEMS.get(n).filter(|s| !s.is_empty())?);
    let total = els.iter().filter(|&&e| e != 6).count();
    let mut prefix: Vec<String> = Vec::new();
    for (e, word) in HETERO {
        let at: Vec<String> = (0..n).filter(|&k| els[k] == e).map(|k| (k + 1).to_string()).collect();
        if at.is_empty() {
            continue;
        }
        // (A ring of one element throughout has no place to tell: "dodecasilacyclododecane",
        // P-22.2.5.)
        prefix.push(if total == 1 {
            word.to_string()
        } else if at.len() == n {
            format!("{}{}", MULT[n.min(30)], word)
        } else {
            format!("{}-{}{}", at.join(","), MULT[at.len().min(30)], word)
        });
    }
    if prefix.is_empty() || els.iter().any(|&e| e != 6 && !HETERO.iter().any(|h| h.0 == e)) {
        return None;
    }
    Some(format!("{}{}", prefix.join("-"), core))
}

/// A drawn heteromonocycle with no retained name (P-22.2.2, P-22.2.3): a Hantzsch–Widman name
/// for 3 to 10 atoms ("oxocane", "1,4-dioxine" with hydro prefixes), or replacement prefixes on
/// the cycloalkane for more, its double bonds as "ene" endings
/// ("1-oxacycloundeca-2,4,6,8,10-pentaene"). The template and every allowed numbering.
pub fn monocycle(atoms: &[usize], el: &dyn Fn(usize) -> u8, nbs: &dyn Fn(usize) -> Vec<usize>, order: Order) -> Option<(&'static Template, Vec<Vec<usize>>)> {
    let n = atoms.len();
    if n < 3 || atoms.iter().any(|&a| nbs(a).len() != 2) || ring_count(atoms, nbs) != 1 {
        return None;
    }
    if atoms.iter().all(|&a| el(a) == 6) || atoms.iter().any(|&a| el(a) != 6 && !HETERO.iter().any(|h| h.0 == el(a))) {
        return None;
    }
    let orders: Vec<u8> = atoms.iter().flat_map(|&a| nbs(a).into_iter().map(move |b| order(a, b))).collect();
    if orders.contains(&3) {
        return None;
    }
    let saturated = orders.iter().all(|&o| o == 1);
    let els_of = |m: &Vec<usize>| m.iter().map(|&a| el(a)).collect::<Vec<u8>>();
    let maps = ring_maps(atoms, nbs)?;
    let key = |m: &Vec<usize>| hw_key(&els_of(m));
    let low = maps.iter().map(key).min()?;
    let maps: Vec<Vec<usize>> = maps.into_iter().filter(|m| key(m) == low).collect();
    let els = els_of(maps.first()?);
    if n <= 10 {
        let name = hw_name_as(&els, saturated)?;
        let fixed = if saturated { (0..n).collect() } else { Vec::new() };
        return Some((single(name, els, fixed, Vec::new())?, maps));
    }
    // Named as a carbon ring: no aromatic bonds, and only C, N or P in a double bond.
    if orders.contains(&4) || atoms.iter().any(|&a| !matches!(el(a), 6 | 7 | 15) && nbs(a).iter().any(|&b| order(a, b) != 1)) {
        return None;
    }
    let name = large_ring_name(&els)?;
    Some((single(name, els, (0..n).collect(), (0..n).collect())?, maps))
}

/// Heteromonocycles named as in `monocycle`, found in a (normalized) name: "oxocane",
/// "2,3-dihydro-1,4-dioxine", "1,4,7,10-tetraoxacyclododecane" is read elsewhere (as a
/// von Baeyer-style "cyclo" name with replacement prefixes).
pub fn read_monocycle(s: &str) -> Vec<Reading> {
    let mut out = Vec::new();
    let b = s.as_bytes();
    let starts = ["ox", "thi", "selen", "tellur", "az", "phosph", "ars", "stib", "bism", "sil", "germ", "stann", "plumb", "bor", "fluor", "chlor", "brom", "iod", "di", "tri", "tetr", "pent", "hex", "hept", "oct", "non", "dec"];
    for st in 0..s.len() {
        if !s.is_char_boundary(st) {
            continue;
        }
        // At the start, after a hyphen or bracket (locants), or inside a run of letters.
        // (Or right after a nuclide or a mark: "(2-¹³C)-1,4-dithiane".)
        let after_mark = || s[..st].chars().next_back().is_some_and(crate::iupac::is_nuc_char);
        let lead_digit = b[st].is_ascii_digit() && (st == 0 || matches!(b[st - 1], b'-' | b'(' | b' ') || after_mark());
        if !lead_digit && !starts.iter().any(|w| s[st..].starts_with(w)) {
            continue;
        }
        for end in st + 3..=s.len().min(st + 56) {
            if !s.is_char_boundary(end) {
                continue;
            }
            let next = s[end..].chars().next();
            let text = &s[st..end];
            if !text.ends_with(|c: char| c.is_ascii_alphabetic()) {
                continue;
            }
            // Written with its final "e", or without it before a suffix ("1,4-dioxin-2-yl").
            let forms: [(String, bool); 2] = [(text.to_string(), true), (format!("{}e", text), false)];
            for (name, full) in forms {
                if full && next.is_some_and(|c| c.is_ascii_alphabetic()) {
                    continue;
                }
                if !full && !next.is_some_and(|c| c == '-' || "aeiouy".contains(c)) {
                    continue;
                }
                if !(name.ends_with("ne") || name.ends_with("ete") || name.ends_with("ole") || name.ends_with("pyran")) {
                    continue;
                }
                let Some(c) = read_hw(&name) else { continue };
                let fixed = if c.saturated { (0..c.els.len()).collect() } else { Vec::new() };
                let Some(t) = single(c.name.clone(), c.els.clone(), fixed, Vec::new()) else { continue };
                out.push(Reading { template: t, start: st, end, full, doubles: Vec::new() });
            }
        }
    }
    out
}

fn hw_comp(els: Vec<u8>, saturated: bool) -> Option<Comp> {
    let n = els.len();
    Some(Comp {
        name: hw_name_as(&els, saturated)?,
        labels: (1..=n).map(|k| k.to_string()).collect(),
        bonds: (0..n).map(|k| (k, (k + 1) % n)).collect(),
        els,
        saturated,
        carbon: false,
        own: None,
        levels: 0,
    })
}

/// The elements of a Hantzsch–Widman ring as read, in its own numbering ("1,3-thiazole").
pub(crate) fn read_hw_els(name: &str) -> Option<Vec<u8>> {
    read_hw(name).map(|c| c.els)
}

/// A Hantzsch–Widman name as read ("1,3,5-trithiane", "oxocane"): every way of placing the
/// heteroatoms that gives this name back.
fn read_hw(name: &str) -> Option<Comp> {
    // A three-membered ring is written without locants ("oxazirene", "diaziridine"); the
    // older spelling with them is read too.
    if !name.contains('-') {
        if let Some(c) = ["1,2-", "1,2,3-"].iter().find_map(|l| read_hw_with(&format!("{l}{name}"), true)) {
            return Some(c);
        }
        // A ring of one element throughout is written without them too: "hexasilinane".
        let whole = (4..=10usize).filter(|&n| name.starts_with(MULT[n].trim_end_matches('a'))).find_map(|n| {
            let locs: Vec<String> = (1..=n).map(|k| k.to_string()).collect();
            read_hw_with(&format!("{}-{name}", locs.join(",")), false).filter(|c| c.els.len() == n && c.els.iter().all(|&e| e == c.els[0]))
        });
        if whole.is_some() {
            return whole;
        }
        // And one with a single carbon atom: "trioxetane", "pentazine".
        let but_one = (4..=10usize).filter(|&n| name.starts_with(MULT[n - 1].trim_end_matches('a'))).find_map(|n| {
            let locs: Vec<String> = (1..n).map(|k| k.to_string()).collect();
            read_hw_with(&format!("{}-{name}", locs.join(",")), false).filter(|c| c.els.len() == n && c.els[n - 1] == 6 && c.els[..n - 1].iter().all(|&e| e == c.els[0] && e != 6))
        });
        if but_one.is_some() {
            return but_one;
        }
    }
    read_hw_with(name, false)
}

fn read_hw_with(name: &str, three_only: bool) -> Option<Comp> {
    let (locs, rest): (Vec<usize>, &str) = match name.split_once('-') {
        Some((l, r)) => (l.split(',').map(|x| x.parse().ok()).collect::<Option<_>>()?, r),
        None => (vec![1], name),
    };
    if locs.is_empty() || locs.len() > 10 || rest.contains(|c: char| !c.is_ascii_lowercase()) {
        return None;
    }
    // A ring of more than ten members says its size: "…cyclohexadecine".
    let large = rest.find("cyclo").and_then(|i| {
        let body = rest[i + 5..].strip_suffix("ine")?;
        crate::iupac::STEMS.iter().position(|s| *s == body).filter(|&n| n > 10 && i > 0)
    });
    let rest = match large {
        Some(_) => &rest[..rest.find("cyclo").unwrap_or(rest.len())],
        None => rest,
    };
    for n in large.unwrap_or(3)..=large.unwrap_or(if three_only { 3 } else { 10usize }) {
        if locs.iter().any(|&l| l == 0 || l > n) {
            continue;
        }
        let k = locs.len();
        // Only elements whose prefix shows in the name ("selen" in "selenazole"; "furan" and
        // the other retained names stand for their own element).
        let named: Vec<u8> = HETERO
            .iter()
            .filter(|h| rest.contains(&h.1[..h.1.len() - 1]) || matches!((h.0, rest), (8, "furan" | "pyran") | (16, "thiophene")))
            .map(|h| h.0)
            .collect();
        if named.is_empty() {
            return None;
        }
        for code in 0..named.len().pow(k as u32) {
            let mut els = vec![6u8; n];
            let mut c = code;
            for &l in &locs {
                els[l - 1] = named[c % named.len()];
                c /= named.len();
            }
            for saturated in [true, false] {
            let made = hw_name_as(&els, saturated);
            // (A ring of one element throughout, or with one carbon atom, is named without its
            // locants; the spelling with them is read too.)
            if made.as_deref() == Some(name) || ((n == 3 || k + 1 >= n) && made.as_deref() == Some(rest)) {
                // Also the numbering the namer would choose.
                let best = (0..n).flat_map(|s| [true, false].map(move |d| (s, d))).map(|(s, d)| {
                    let e: Vec<u8> = (0..n).map(|i| els[if d { (s + i) % n } else { (s + n - i) % n }]).collect();
                    hw_key(&e)
                }).min()?;
                if hw_key(&els) == best {
                    return hw_comp(els, saturated);
                }
            }
            }
        }
    }
    None
}

/// A component as cited in the spiro name: one that begins with locants has them in square
/// brackets, "[1,3]dioxolane", "[1]benzopyran" (IUPAC P-24.5.3).
fn cite(name: &str) -> String {
    if name.starts_with(|c: char| c.is_ascii_digit()) {
        if let Some((locs, rest)) = name.split_once('-') {
            return format!("[{}]{}", locs, rest);
        }
    }
    name.to_string()
}

/// A component's name as the finished name writes it: the retained names "adamantane" and
/// "cubane" for their von Baeyer names (P-23.7), which is what the order of citation goes by.
fn shown(name: &str) -> String {
    name.replace("tricyclo[3.3.1.1³,⁷]decan", "adamantan").replace("pentacyclo[4.2.0.0²,⁵.0³,⁸.0⁴,⁷]octan", "cuban")
}

/// Letters only, for citing the components in alphanumerical order.
fn alpha(name: &str) -> String {
    // The italic fusion letters in brackets count only after the Roman letters:
    // "cyclopentane" comes before "cyclopenta[b]pyran" (P-14.5, P-24.5.3).
    let mut depth = 0;
    let mut out = String::new();
    for c in name.chars() {
        match c {
            '[' => depth += 1,
            ']' => depth -= 1,
            _ if depth == 0 && c.is_ascii_alphabetic() => out.push(c),
            _ => {}
        }
    }
    out
}

/// "4a" in the component cited at `level`: "4″a" (the primes go after the number; four or
/// more are written out, "1′′′′").
fn primed(l: &str, level: usize) -> String {
    let marks = match level {
        0 => String::new(),
        1 => "′".into(),
        2 => "″".into(),
        3 => "‴".into(),
        n => "′".repeat(n),
    };
    let d = l.chars().take_while(|c| c.is_ascii_digit()).count();
    format!("{}{}{}", &l[..d], marks, &l[d..])
}

/// Whether a ring atom with `deg` ring bonds has a double bond in the mancude ring: carbon,
/// Si, Ge, Sn and Pb, and N, P, As, Sb and Bi with two ring bonds (P-22.2.2.1.4).
pub fn needs_double(el: u8, deg: usize) -> bool {
    // λ³-iodine in a ring takes a double bond in the mancude parent ("1λ³,2-benziodoxole").
    (matches!(el, 6 | 14 | 32 | 50 | 82) && deg <= 3) || (matches!(el, 7 | 15 | 33 | 51 | 83 | 53 | 5) && deg == 2)
}

/// The fewest atoms that must carry indicated hydrogen so that every other atom that needs a
/// double bond (carbon, nitrogen with two ring bonds) gets one, with `fixed` saturated.
fn indicated_needed(els: &[u8], bonds: &[(usize, usize)], fixed: &[usize]) -> Option<usize> {
    let n = els.len();
    let deg = |k: usize| bonds.iter().filter(|b| b.0 == k || b.1 == k).count();
    let wants: Vec<usize> = (0..n).filter(|&k| !fixed.contains(&k) && needs_double(els[k], deg(k))).collect();
    indicated_for(&wants, bonds)
}

/// The fewest of `wants` that must stay saturated for the rest to pair along `bonds`. The atoms
/// that want a double bond are given here, so a λ atom's own capacity can be counted in
/// ("1λ⁴-thiophene" has one indicated hydrogen where thiophene has none, P-22.2.7.1).
pub(crate) fn indicated_for(wants: &[usize], bonds: &[(usize, usize)]) -> Option<usize> {
    let wants = wants.to_vec();
    fn pair(left: &[usize], bonds: &[(usize, usize)]) -> bool {
        let Some(&a) = left.first() else { return true };
        for &(x, y) in bonds {
            let b = if x == a { y } else if y == a { x } else { continue };
            if left.contains(&b) {
                let rest: Vec<usize> = left.iter().copied().filter(|&v| v != a && v != b).collect();
                if pair(&rest, bonds) {
                    return true;
                }
            }
        }
        false
    }
    let without = |drop: &[usize]| wants.iter().copied().filter(|v| !drop.contains(v)).collect::<Vec<_>>();
    if pair(&wants, bonds) {
        return Some(0);
    }
    if wants.iter().any(|&i| pair(&without(&[i]), bonds)) {
        return Some(1);
    }
    if wants.iter().enumerate().any(|(x, &i)| wants[x + 1..].iter().any(|&j| pair(&without(&[i, j]), bonds))) {
        return Some(2);
    }
    // Three or four: "1H,1′H,1′′H,3′H-2,2′:7′,2′′-dispiroter[naphthalene]" (P-24.4.1).
    let m = wants.len();
    if m <= 40 {
        if (0..m).any(|a| (a + 1..m).any(|b| (b + 1..m).any(|c| pair(&without(&[wants[a], wants[b], wants[c]]), bonds)))) {
            return Some(3);
        }
        if (0..m).any(|a| (a + 1..m).any(|b| (b + 1..m).any(|c| (c + 1..m).any(|d| pair(&without(&[wants[a], wants[b], wants[c], wants[d]]), bonds))))) {
            return Some(4);
        }
    }
    None
}

/// For each component after the first, the spiro atom joining it to an earlier one (each has
/// exactly one): its join.
fn parent_joins(n: usize, joins: &[Join]) -> Option<Vec<Join>> {
    if joins.len() + 1 != n {
        return None;
    }
    let mut out = Vec::new();
    for i in 1..n {
        let mine: Vec<&Join> = joins.iter().filter(|j| j.2 == i && j.0 < i).collect();
        if mine.len() != 1 {
            return None;
        }
        out.push(*mine[0]);
    }
    Some(out)
}

/// Template position of each component atom: a component's spiro atom to an earlier one
/// keeps that one's position.
fn positions(chain: &[Comp], joins: &[Join]) -> Option<(Vec<Vec<usize>>, usize)> {
    let parents = parent_joins(chain.len(), joins)?;
    let mut idx: Vec<Vec<usize>> = Vec::new();
    let mut count = 0;
    for (i, c) in chain.iter().enumerate() {
        let mut v = vec![usize::MAX; c.els.len()];
        for (k, slot) in v.iter_mut().enumerate() {
            match parents.get(i.wrapping_sub(1)).filter(|_| i > 0) {
                Some(&(pa, pp, _, pb)) if k == pb => *slot = *idx[pa].get(pp)?,
                _ => {
                    *slot = count;
                    count += 1;
                }
            }
        }
        idx.push(v);
    }
    Some((idx, count))
}

/// The spiro part of the name, without replacement prefixes.
fn core_name(chain: &[Comp], joins: &[Join]) -> Option<String> {
    let n = chain.len();
    let degree = |i: usize| joins.iter().filter(|j| j.0 == i || j.2 == i).count();
    let pair = |j: &Join| format!("{},{}", primed(&chain[j.0].labels[j.1], level(&chain[0], j.0)), primed(&chain[j.2].labels[j.3], level(&chain[0], j.2)));
    let spiro = format!("{}spiro", MULT.get(joins.len())?);
    // Braces when a component is itself a spiro system (P-24.7.4).
    let unit = chain.iter().any(|c| c.name.contains("spiro["));
    // A spiro unit cited first keeps its locants plain ("{1-oxaspiro[2.3]hexane-2,3′…"); cited
    // later they are bracketed ("…-[7]oxadispiro[5.1.5⁸.2⁶]pentadecane}"), as in P-24.7.4.
    let first = |c: &Comp| if c.name.contains("spiro[") { c.name.clone() } else { cite(&c.name) };
    let (o, cl) = if unit { ('{', '}') } else { ('[', ']') };
    let same = chain.iter().all(|c| c.name == chain[0].name);
    // Three components on one spiro atom (P-24.8.3, P-24.8.4.2, P-24.8.4.3).
    if n == 3 && joins.len() == 2 && joins[0].0 == 0 && joins[1].0 == 0 && joins[0].1 == joins[1].1 && joins[0].2 == 1 && joins[1].2 == 2 {
        let l0 = primed(&chain[0].labels[joins[0].1], level(&chain[0], 0));
        let l1 = primed(&chain[1].labels[joins[0].3], level(&chain[0], 1));
        let l2 = primed(&chain[2].labels[joins[1].3], level(&chain[0], 2));
        if same {
            // "2λ⁶,2′,2″-spiroter[[1,3,2]benzodioxathiole]"
            return Some(format!("{},{},{}-spiro{}{}{}{}", l0, l1, l2, SAME.get(3)?, o, first(&chain[0]), cl));
        }
        if chain[0].name == chain[1].name {
            // "spiro[bis([1,3,2]benzodioxathiole)-2,2″:2′,2″-[1,2,3]benzoxadithiole]"
            return Some(format!("spiro{}{}({})-{},{}:{},{}-{}{}", o, MULT_GROUP[2], first(&chain[0]), l0, l2, l1, l2, cite(&chain[2].name), cl));
        }
        if chain[1].name == chain[2].name {
            return Some(format!("spiro{}{}-{},{}:{},{}-{}({}){}", o, first(&chain[0]), l0, l1, l0, l2, MULT_GROUP[2], cite(&chain[1].name), cl));
        }
        // The second component in parentheses: "spiro[A-2,2′-(B)-2,5″-C]".
        return Some(format!("spiro{}{}-{},{}-({})-{},{}-{}{}", o, first(&chain[0]), l0, l1, cite(&chain[1].name), l0, l2, cite(&chain[2].name), cl));
    }
    let linear = joins.iter().all(|j| j.2 == j.0 + 1);
    let join_to = |i: usize| joins.iter().find(|j| j.2 == i);
    if linear {
        if same {
            let locs: Vec<String> = joins.iter().map(pair).collect();
            return Some(format!("{}-{}{}{}{}{}", locs.join(":"), spiro, SAME.get(n)?, o, first(&chain[0]), cl));
        }
        let mut t = format!("{}{}{}", spiro, o, first(&chain[0]));
        for i in 1..n {
            t.push_str(&format!("-{}-{}", pair(join_to(i)?), cite(&chain[i].name)));
        }
        t.push(cl);
        return Some(t);
    }
    // Branched: one central component, every other one an end.
    let central = (0..n).find(|&i| degree(i) >= 3)?;
    if (0..n).any(|i| i != central && degree(i) != 1) {
        return None;
    }
    // Groups of identical ends cited one after the other: "3′,1″:5′,1‴-bis(cyclopentane)".
    let group_text = |from: usize, to: usize| -> Option<String> {
        let pairs: Vec<String> = (from..to).map(|i| join_to(i).map(pair)).collect::<Option<_>>()?;
        let m = to - from;
        let name = if m == 1 { cite(&chain[from].name) } else { format!("{}({})", MULT_GROUP.get(m)?, cite(&chain[from].name)) };
        Some(format!("-{}-{}", pairs.join(":"), name))
    };
    let groups_from = |mut i: usize| -> Option<String> {
        let mut t = String::new();
        while i < n {
            let mut j = i + 1;
            while j < n && chain[j].name == chain[i].name {
                j += 1;
            }
            t.push_str(&group_text(i, j)?);
            i = j;
        }
        Some(t)
    };
    if central == 0 {
        // All ends the same: "trispiro[[1,3,5]trithiane-2,2′:4,2″:6,2‴-tris(…)]".
        if (2..n).any(|i| chain[i].name != chain[1].name) {
            return None;
        }
        return Some(format!("{}{}{}{}{}", spiro, o, first(&chain[0]), groups_from(1)?, cl));
    }
    if central != 1 {
        return None;
    }
    // The first end, then the central component: "cyclopentane-1,1′-cyclohexane", or with a
    // second end of the same name "bis(cyclohexane)-1,2′:6′,1″-[1,5]dithiocane".
    let first_join = join_to(1)?;
    let (head, next) = if n > 2 && chain[2].name == chain[0].name {
        (format!("{}({})-{}:{}-{}", MULT_GROUP[2], first(&chain[0]), pair(first_join), pair(join_to(2)?), cite(&chain[1].name)), 3)
    } else {
        (format!("{}-{}-{}", first(&chain[0]), pair(first_join), cite(&chain[1].name)), 2)
    };
    Some(format!("{}{}{}{}{}", spiro, o, head, groups_from(next)?, cl))
}

/// The template for components in order of citation joined by `joins`. `repl`: (template
/// position, element) for heteroatoms in carbon-named components.
fn compose(chain: &[Comp], joins: &[Join], repl: &[(usize, u8)]) -> Option<&'static Template> {
    if chain.len() < 2 || chain.len() >= SAME.len() {
        return None;
    }
    let (idx, count) = positions(chain, joins)?;
    let parents = parent_joins(chain.len(), joins)?;
    let mut els = vec![0u8; count];
    let mut labels = vec![String::new(); count];
    let mut bonds: Vec<(usize, usize)> = Vec::new();
    let mut fixed: Vec<usize> = Vec::new();
    let mut ene: Vec<usize> = Vec::new();
    for (i, c) in chain.iter().enumerate() {
        for k in 0..c.els.len() {
            if i > 0 && k == parents[i - 1].3 {
                continue;
            }
            let p = idx[i][k];
            els[p] = c.els[k];
            labels[p] = primed(&c.labels[k], level(&chain[0], i));
            if let Some(own) = &c.own {
                if own.fixed.contains(&k) {
                    fixed.push(p);
                }
                if own.ene.contains(&k) {
                    ene.push(p);
                }
                continue;
            }
            if c.saturated {
                fixed.push(p);
            }
            if c.carbon {
                ene.push(p);
            }
        }
        bonds.extend(c.bonds.iter().map(|&(a, b)| (idx[i][a], idx[i][b])));
    }
    for j in joins {
        let s = idx[j.0][j.1];
        if idx[j.2][j.3] != s {
            return None;
        }
        fixed.push(s);
        ene.retain(|&p| p != s);
    }
    // The spiro atoms: an N there may be the N⁺ shared with a named ring
    // ("…-13-ium", the "13-aza" of the carbon-named component).
    let spiro_at: Vec<usize> = joins.iter().map(|j| idx[j.0][j.1]).collect();
    for &(p, el) in repl {
        if p >= count || els[p] != 6 || !(ene.contains(&p) || (matches!(el, 7 | 14 | 32 | 50 | 15 | 33 | 16 | 34 | 52) && spiro_at.contains(&p))) || !HETERO.iter().any(|h| h.0 == el) {
            return None;
        }
        els[p] = el;
    }
    fixed.sort();
    fixed.dedup();
    let core = core_name(chain, joins)?;
    let mut prefix: Vec<String> = Vec::new();
    for (el, word) in HETERO {
        let mut at: Vec<&String> = repl.iter().filter(|r| r.1 == el).map(|r| &labels[r.0]).collect();
        if at.is_empty() {
            continue;
        }
        at.sort_by_key(|l| locant_key(l));
        let locs = at.iter().map(|l| l.as_str()).collect::<Vec<_>>().join(",");
        prefix.push(format!("{}-{}{}", locs, MULT[at.len().min(30)], word));
    }
    let name = match prefix.join("-") {
        p if p.is_empty() => core,
        p if core.starts_with(|c: char| c.is_ascii_digit()) => format!("{}-{}", p, core),
        p => format!("{}{}", p, core),
    };
    keep(name, &els, &labels, &bonds, fixed, ene)
}

/// The template for a ring system named here, made once per name.
pub(crate) fn keep(name: String, els: &[u8], labels: &[String], bonds: &[(usize, usize)], fixed: Vec<usize>, ene: Vec<usize>) -> Option<&'static Template> {
    if let Some(k) = KEPT.lock().unwrap_or_else(|e| e.into_inner()).get_or_insert_with(HashMap::new).get(&name) {
        return Some(k.tpl);
    }
    if els.len() > 255 {
        return None;
    }
    let indicated = indicated_needed(els, bonds, &fixed)?;
    keep_with(&name, els, labels, bonds, fixed, ene, indicated)
}

/// The same with the indicated hydrogen counted already.
#[allow(clippy::too_many_arguments)]
pub(crate) fn keep_with(name: &str, els: &[u8], labels: &[String], bonds: &[(usize, usize)], fixed: Vec<usize>, ene: Vec<usize>, indicated: usize) -> Option<&'static Template> {
    let count = els.len();
    let mut kept = KEPT.lock().unwrap_or_else(|e| e.into_inner());
    let kept = kept.get_or_insert_with(HashMap::new);
    if let Some(k) = kept.get(name) {
        return Some(k.tpl);
    }
    let atoms: Vec<(u8, &'static str)> = els.iter().zip(labels).map(|(&e, l)| (e, &*Box::leak(l.clone().into_boxed_str()))).collect();
    let tpl: &'static Template = Box::leak(Box::new(Template {
        name: Box::leak(name.to_string().into_boxed_str()),
        atoms: Box::leak(atoms.into_boxed_slice()),
        bonds: Box::leak(bonds.iter().map(|&(a, b)| (a as u8, b as u8)).collect::<Vec<_>>().into_boxed_slice()),
        indicated,
        saturated: fixed.len() == count && ene.is_empty(),
        fixed_prefix: None,
    }));
    kept.insert(name.to_string(), Kept { tpl, info: Info { fixed, ene } });
    Some(tpl)
}

/// A drawn component: its description and every allowed numbering (`map[k]` = the drawn atom
/// at position k) that puts its spiro atoms as low as possible.
struct Drawn {
    comp: Comp,
    maps: Vec<Vec<usize>>,
    rings: usize,
}

/// Bond orders as seen here: 1, 2, 3, or 4 for an aromatic bond.
type Order<'a> = &'a dyn Fn(usize, usize) -> u8;

/// Both directions round a ring from every atom.
fn ring_maps(atoms: &[usize], nbs: &dyn Fn(usize) -> Vec<usize>) -> Option<Vec<Vec<usize>>> {
    let mut walk = vec![atoms[0]];
    while walk.len() < atoms.len() {
        let next = nbs(*walk.last()?).into_iter().find(|v| !walk.contains(v))?;
        walk.push(next);
    }
    let n = walk.len();
    let mut maps = Vec::new();
    for s in 0..n {
        maps.push((0..n).map(|k| walk[(s + k) % n]).collect::<Vec<_>>());
        maps.push((0..n).map(|k| walk[(s + n - k) % n]).collect::<Vec<_>>());
    }
    Some(maps)
}

fn drawn(atoms: &[usize], spiros: &[usize], el: &dyn Fn(usize) -> u8, nbs: &dyn Fn(usize) -> Vec<usize>, order: Order) -> Option<Drawn> {
    // A spiro atom is carbon, or the N⁺ shared by two named rings:
    // "1,3-dihydrospiro[isoindole-2,1′-pyrrolidin]-2-ium".
    // Silicon and its group stand there as carbon does; sulfur, phosphorus and their groups with
    // a bonding number of their own, marked by λ ("2λ⁴,2′-spirobi[…]", P-24.8).
    if spiros.iter().any(|&s| !matches!(el(s), 6 | 7 | 14 | 32 | 50 | 15 | 33 | 16 | 34 | 52)) {
        return None;
    }
    let ring_bonds: usize = atoms.iter().map(|&a| nbs(a).len()).sum::<usize>() / 2;
    let rings = ring_bonds + 1 - atoms.len();
    let bond_orders: Vec<u8> = atoms.iter().flat_map(|&a| nbs(a).into_iter().map(move |b| order(a, b))).collect();
    let saturated = bond_orders.iter().all(|&o| o == 1);
    let all_c = atoms.iter().all(|&a| el(a) == 6);
    // Named as a carbon ring: no aromatic or triple bonds, no double bond to a heteroatom.
    let carbon_ok = bond_orders.iter().all(|&o| o <= 2) && atoms.iter().all(|&a| el(a) == 6 || nbs(a).iter().all(|&b| order(a, b) == 1));
    let (comp, maps) = if rings == 1 && all_c && carbon_ok {
        // "cyclohexane", with any double bonds as "ene" endings.
        (cycloalkane(atoms.len())?, ring_maps(atoms, nbs)?)
    } else if let Some((ti, maps)) = hetero::match_system(atoms, el, nbs, saturated) {
        (from_template(&hetero::TEMPLATES[ti]), maps)
    } else if let Some((t, maps)) = (rings >= 2).then(|| crate::fused::name_system(atoms, el, nbs)).flatten() {
        // A fused system with no retained name: "[1]benzopyrano[3,4-c]pyrrole".
        (from_template(t), maps)
    } else if rings == 1 && atoms.len() <= 10 && !all_c && !bond_orders.contains(&3) {
        // A ring with no retained name: "[1,3,5]trithiane", "[1,5]dithiocane"; with double
        // bonds the unsaturated name with hydro prefixes, "2,3-dihydro-[1,4]dioxine".
        let maps = ring_maps(atoms, nbs)?;
        let key = |m: &Vec<usize>| hw_key(&m.iter().map(|&a| el(a)).collect::<Vec<_>>());
        let low = maps.iter().map(key).min()?;
        let maps: Vec<Vec<usize>> = maps.into_iter().filter(|m| key(m) == low).collect();
        (hw_comp(maps.first()?.iter().map(|&a| el(a)).collect(), saturated)?, maps)
    } else if carbon_ok && rings == 1 && atoms.len() > 10 {
        // A large ring with replacement prefixes: "…-1′-cyclododecane" with "2′,12′-dioxa".
        (cycloalkane(atoms.len())?, ring_maps(atoms, nbs)?)
    } else if rings > 1 && !bond_orders.contains(&3) {
        // A von Baeyer system, heteroatoms as replacement prefixes, double bonds as "ene"
        // endings: also for a fused system with no fusion name here (P-24.5.1).
        let (t, maps) = crate::bridged::name_system(atoms, &|_| 6, nbs)?;
        if !t.name.contains("cyclo[") {
            return None;
        }
        // A spiro atom with a bonding number of its own: the component's replacement prefixes
        // are part of its name (P-24.8.4.1).
        if spiros.iter().any(|&s| matches!(el(s), 15 | 33 | 16 | 34 | 52)) {
            return replaced_drawn(from_template(t), maps, spiros, el, rings);
        }
        (from_template(t), maps)
    } else {
        return None;
    };
    lowest_spiros(comp, maps, spiros, rings)
}

/// A von Baeyer component with its replacement prefixes in its own name, their locants in
/// square brackets: "[2,8,9]trioxa[1]phosphaadamantane" (P-24.8.4.1). The spiro atoms get the
/// lowest locants first, then the heteroatoms all together, then in the order of the prefixes.
fn replaced_drawn(comp: Comp, maps: Vec<Vec<usize>>, spiros: &[usize], el: &dyn Fn(usize) -> u8, rings: usize) -> Option<Drawn> {
    let d = lowest_spiros(comp, maps, spiros, rings)?;
    let key = |m: &Vec<usize>| -> Vec<Vec<u32>> {
        let locs = |f: &dyn Fn(u8) -> bool| -> Vec<u32> {
            let mut v: Vec<u32> = m.iter().enumerate().filter(|(_, a)| f(el(**a))).map(|(k, _)| locant_key(&d.comp.labels[k])).collect();
            v.sort();
            v
        };
        let mut key = vec![locs(&|e| e != 6)];
        key.extend(HETERO.iter().map(|h| locs(&|e| e == h.0)));
        key
    };
    let low = d.maps.iter().map(key).min()?;
    let mut maps: Vec<Vec<usize>> = d.maps.iter().filter(|m| key(m) == low).cloned().collect();
    let els: Vec<u8> = maps.first()?.iter().map(|&a| el(a)).collect();
    maps.retain(|m| m.iter().map(|&a| el(a)).eq(els.iter().copied()));
    let name = replaced_name(&els, &d.comp.labels, &d.comp.name)?;
    Some(Drawn { comp: Comp { name, els, ..d.comp }, maps, rings })
}

/// "[2,8,9]trioxa[1]phospha" in front of a carbon ring's name.
fn replaced_name(els: &[u8], labels: &[String], carbon: &str) -> Option<String> {
    if els.iter().any(|&e| e != 6 && !HETERO.iter().any(|h| h.0 == e)) {
        return None;
    }
    let mut t = String::new();
    for (el, word) in HETERO {
        let mut at: Vec<&String> = (0..els.len()).filter(|&k| els[k] == el).map(|k| &labels[k]).collect();
        if at.is_empty() {
            continue;
        }
        at.sort_by_key(|l| locant_key(l));
        t.push_str(&format!("[{}]{}{}", at.iter().map(|l| l.as_str()).collect::<Vec<_>>().join(","), MULT.get(at.len())?, word));
    }
    Some(format!("{}{}", t, carbon))
}

/// Keep the numberings with the spiro atoms as low as the component's numbering allows (the
/// set of their locants).
fn lowest_spiros(comp: Comp, maps: Vec<Vec<usize>>, spiros: &[usize], rings: usize) -> Option<Drawn> {
    let key = |m: &Vec<usize>| -> Option<Vec<u32>> {
        let mut v: Vec<u32> = spiros.iter().map(|s| m.iter().position(|x| x == s).map(|p| locant_key(&comp.labels[p]))).collect::<Option<_>>()?;
        v.sort();
        Some(v)
    };
    let low = maps.iter().filter_map(key).min()?;
    let maps: Vec<Vec<usize>> = maps.into_iter().filter(|m| key(m).as_ref() == Some(&low)).collect();
    Some(Drawn { comp, maps, rings })
}

/// Monocyclic components spiro-fused together, as one unit with a von Baeyer spiro name:
/// "[7]oxadispiro[5.1.5⁸.2⁶]pentadecane" (P-24.7.4).
fn unit_drawn(atoms: &[usize], spiros: &[usize], el: &dyn Fn(usize) -> u8, nbs: &dyn Fn(usize) -> Vec<usize>) -> Option<Drawn> {
    let (t, maps) = crate::bridged::name_system(atoms, el, nbs)?;
    if !t.name.contains("spiro[") {
        return None;
    }
    let ring_bonds: usize = atoms.iter().map(|&a| nbs(a).len()).sum::<usize>() / 2;
    lowest_spiros(from_template(t), maps, spiros, ring_bonds + 1 - atoms.len())
}

/// The blocks (biconnected components) of the graph on `atoms`: each a list of atoms.
fn blocks(atoms: &[usize], nbs: &dyn Fn(usize) -> Vec<usize>) -> Vec<Vec<usize>> {
    let set: HashSet<usize> = atoms.iter().copied().collect();
    let mut disc: HashMap<usize, usize> = HashMap::new();
    let mut low: HashMap<usize, usize> = HashMap::new();
    let mut stack: Vec<(usize, usize)> = Vec::new();
    let mut out: Vec<Vec<usize>> = Vec::new();
    #[allow(clippy::too_many_arguments)]
    fn dfs(u: usize, parent: Option<usize>, t: &mut usize, set: &HashSet<usize>, nbs: &dyn Fn(usize) -> Vec<usize>, disc: &mut HashMap<usize, usize>, low: &mut HashMap<usize, usize>, stack: &mut Vec<(usize, usize)>, out: &mut Vec<Vec<usize>>) {
        *t += 1;
        disc.insert(u, *t);
        low.insert(u, *t);
        for v in nbs(u) {
            if !set.contains(&v) || Some(v) == parent {
                continue;
            }
            if !disc.contains_key(&v) {
                stack.push((u, v));
                dfs(v, Some(u), t, set, nbs, disc, low, stack, out);
                let lv = low[&v];
                if lv < low[&u] {
                    low.insert(u, lv);
                }
                if lv >= disc[&u] {
                    // u separates v's side: pop that block.
                    let mut block: Vec<usize> = Vec::new();
                    while let Some(e) = stack.pop() {
                        block.push(e.0);
                        block.push(e.1);
                        if e == (u, v) {
                            break;
                        }
                    }
                    block.sort();
                    block.dedup();
                    out.push(block);
                }
            } else if disc[&v] < disc[&u] {
                stack.push((u, v));
                let dv = disc[&v];
                if dv < low[&u] {
                    low.insert(u, dv);
                }
            }
        }
    }
    let mut t = 0;
    for &a in atoms {
        if !disc.contains_key(&a) {
            dfs(a, None, &mut t, &set, nbs, &mut disc, &mut low, &mut stack, &mut out);
        }
    }
    out
}

/// A spiro system with at least one fused or bridged component, drawn: the template and every
/// allowed numbering. `nbs(i)`: ring neighbours of i in the system; `order(a, b)`: 1, 2, 3, or 4
/// for an aromatic bond.
pub fn name_system(atoms: &[usize], el: &dyn Fn(usize) -> u8, nbs: &dyn Fn(usize) -> Vec<usize>, order: Order) -> Option<(&'static Template, Vec<Vec<usize>>)> {
    // Components are the blocks of the ring graph (biconnected components); spiro atoms are
    // the atoms shared by two blocks.
    let blocks = blocks(atoms, nbs);
    let spiros: Vec<usize> = atoms.iter().copied().filter(|a| blocks.iter().filter(|b| b.contains(a)).count() >= 2).collect();
    // One atom shared by three components (P-24.8.3, P-24.8.4.2): a λ⁶ atom with six ring bonds.
    let star = spiros.len() == 1 && blocks.len() == 3 && nbs(spiros[0]).len() == 6;
    // A spiro atom has two ring bonds in each component; a λ⁵ atom at the bridgehead of a von
    // Baeyer component has three there (P-24.8.4.1).
    if spiros.is_empty() || spiros.len() + 1 >= SAME.len() || spiros.iter().any(|&s| !matches!(nbs(s).len(), 4 | 5) && !star) {
        return None;
    }
    fn root(g: &mut [usize], mut i: usize) -> usize {
        while g[i] != i {
            i = g[i];
        }
        i
    }
    let mut comps: Vec<(Vec<usize>, Vec<usize>)> = blocks.into_iter().map(|b| {
        let touching: Vec<usize> = spiros.iter().copied().filter(|s| b.contains(s)).collect();
        (b, touching)
    }).collect();
    // Each spiro atom joins two components.
    if !star && (comps.len() != spiros.len() + 1 || spiros.iter().any(|s| comps.iter().filter(|c| c.1.contains(s)).count() != 2)) {
        return None;
    }
    // A branched system with further components (P-24.7.4 a): monocyclic components
    // spiro-fused together become one unit with a von Baeyer spiro name.
    let mut units: Vec<bool> = vec![false; comps.len()];
    if !tree_shape(&comps) {
        let mono: Vec<bool> = comps.iter().map(|c| ring_count(&c.0, nbs) == 1).collect();
        let mut grp: Vec<usize> = (0..comps.len()).collect();
        for (i, a) in comps.iter().enumerate() {
            for (j, b) in comps.iter().enumerate().skip(i + 1) {
                if mono[i] && mono[j] && a.1.iter().any(|s| b.1.contains(s)) {
                    let (ri, rj) = (root(&mut grp, i), root(&mut grp, j));
                    grp[ri] = rj;
                }
            }
        }
        let rs: Vec<usize> = (0..comps.len()).map(|i| root(&mut grp, i)).collect();
        let mut merged: Vec<(Vec<usize>, Vec<usize>)> = Vec::new();
        let mut merged_units = Vec::new();
        let mut done: Vec<usize> = Vec::new();
        for i in 0..comps.len() {
            if done.contains(&rs[i]) {
                continue;
            }
            done.push(rs[i]);
            let members: Vec<usize> = (0..comps.len()).filter(|&j| rs[j] == rs[i]).collect();
            let mut atoms_u: Vec<usize> = members.iter().flat_map(|&j| comps[j].0.iter().copied()).collect();
            atoms_u.sort();
            atoms_u.dedup();
            // Spiro atoms inside the unit are no longer joins.
            let touching: Vec<usize> = spiros.iter().copied().filter(|s| atoms_u.contains(s) && comps.iter().enumerate().any(|(j, c)| rs[j] != rs[i] && c.1.contains(s))).collect();
            merged.push((atoms_u, touching));
            merged_units.push(members.len() > 1);
        }
        if merged.len() < 2 {
            return None;
        }
        comps = merged;
        units = merged_units;
    }
    let kinds: Vec<Kind> = units.iter().map(|&u| if u { Kind::Unit } else { Kind::Plain }).collect();
    name_parts(comps, kinds, el, nbs, order)
}

/// How a component is named: on its own, as monocycles spiro-fused together into one von
/// Baeyer unit (P-24.7.4 a), or as a spiro system already named (P-24.7.4 b).
#[derive(Clone)]
enum Kind {
    Plain,
    Unit,
    Named(&'static Template, Vec<Vec<usize>>),
}

fn ring_count(part: &[usize], nbs: &dyn Fn(usize) -> Vec<usize>) -> usize {
    let inside: HashSet<usize> = part.iter().copied().collect();
    let bonds: usize = part.iter().map(|&a| nbs(a).iter().filter(|b| inside.contains(b)).count()).sum::<usize>() / 2;
    bonds + 1 - part.len()
}

/// A chain, or one central component with every other one an end: what P-24.6 and P-24.7.1
/// to P-24.7.3 name.
fn tree_shape(comps: &[(Vec<usize>, Vec<usize>)]) -> bool {
    let deg: Vec<usize> = comps.iter().map(|c| c.1.len()).collect();
    let hubs = deg.iter().filter(|&&d| d >= 3).count();
    deg.iter().all(|&d| d <= 2) || (hubs == 1 && deg.iter().all(|&d| d >= 3 || d == 1))
}

/// P-24.7.4 b: when no monocyclic components can be joined into a unit, a branched part (a
/// component with all the ones spiro-fused to it, named as in P-24.7.1 to P-24.7.3) is named
/// first, the largest first, and the rest is spiro-fused to it as to one component.
fn rule_b(comps: &[(Vec<usize>, Vec<usize>)], kinds: &[Kind], el: &dyn Fn(usize) -> u8, nbs: &dyn Fn(usize) -> Vec<usize>, order: Order) -> Option<(&'static Template, Vec<Vec<usize>>)> {
    let n = comps.len();
    let shares = |a: usize, b: usize| a != b && comps[a].1.iter().any(|s| comps[b].1.contains(s));
    let mut stars: Vec<Vec<usize>> = (0..n).filter(|&h| comps[h].1.len() >= 3).map(|h| std::iter::once(h).chain((0..n).filter(|&j| shares(h, j))).collect()).collect();
    let size = |v: &Vec<usize>| v.iter().map(|&i| comps[i].0.len()).sum::<usize>();
    stars.sort_by_key(|v| (std::cmp::Reverse(v.len()), std::cmp::Reverse(size(v))));
    for star in stars {
        if star.len() >= n {
            continue;
        }
        let inner: Vec<(Vec<usize>, Vec<usize>)> = star
            .iter()
            .map(|&i| (comps[i].0.clone(), comps[i].1.iter().copied().filter(|s| star.iter().any(|&j| j != i && comps[j].1.contains(s))).collect()))
            .collect();
        let inner_kinds: Vec<Kind> = star.iter().map(|&i| kinds[i].clone()).collect();
        let Some((t, maps)) = name_parts(inner, inner_kinds, el, nbs, order) else { continue };
        let mut atoms_u: Vec<usize> = star.iter().flat_map(|&i| comps[i].0.iter().copied()).collect();
        atoms_u.sort();
        atoms_u.dedup();
        let mut touching: Vec<usize> = star.iter().flat_map(|&i| comps[i].1.iter().copied()).filter(|s| (0..n).any(|j| !star.contains(&j) && comps[j].1.contains(s))).collect();
        touching.sort();
        touching.dedup();
        let mut outer = vec![(atoms_u, touching)];
        let mut outer_kinds = vec![Kind::Named(t, maps)];
        for j in (0..n).filter(|j| !star.contains(j)) {
            outer.push(comps[j].clone());
            outer_kinds.push(kinds[j].clone());
        }
        if let Some(r) = name_parts(outer, outer_kinds, el, nbs, order) {
            return Some(r);
        }
    }
    None
}

/// Name components that are already known (`comps`: atoms and spiro atoms of each).
fn name_parts(comps: Vec<(Vec<usize>, Vec<usize>)>, kinds: Vec<Kind>, el: &dyn Fn(usize) -> u8, nbs: &dyn Fn(usize) -> Vec<usize>, order: Order) -> Option<(&'static Template, Vec<Vec<usize>>)> {
    if !tree_shape(&comps) {
        return rule_b(&comps, &kinds, el, nbs, order);
    }
    let mut parts: Vec<Drawn> = Vec::new();
    for ((part, touching), kind) in comps.iter().zip(&kinds) {
        let inside: HashSet<usize> = part.iter().copied().collect();
        let cn = |i: usize| nbs(i).into_iter().filter(|j| inside.contains(j)).collect::<Vec<_>>();
        parts.push(match kind {
            Kind::Plain => drawn(part, touching, el, &cn, order)?,
            Kind::Unit => unit_drawn(part, touching, el, &cn)?,
            Kind::Named(t, maps) => lowest_spiros(from_template(t), maps.clone(), touching, ring_count(part, nbs))?,
        });
    }
    if parts.iter().all(|c| c.rings == 1) {
        return None; // monocyclic components: "spiro[4.5]decane", "dispiro[4.2.4⁸.2⁵]tetradecane"
    }
    let n = comps.len();
    let degree = |i: usize| comps[i].1.len();
    let linear = (0..n).all(|i| degree(i) <= 2);
    let central = (0..n).find(|&i| degree(i) >= 3);
    // Branched systems: one central component with every other one an end (P-24.7).
    if !linear && (0..n).any(|i| Some(i) != central && degree(i) != 1) {
        return None;
    }
    let shared = |a: usize, b: usize| comps[a].1.iter().copied().find(|s| comps[b].1.contains(s));
    // A chain from one end.
    let walk_from = |start: usize| -> Vec<usize> {
        let mut out = vec![start];
        while let Some(next) = (0..n).find(|&j| !out.contains(&j) && shared(*out.last().unwrap_or(&start), j).is_some()) {
            out.push(next);
        }
        out
    };
    let ends: Vec<usize> = (0..n).filter(|&i| degree(i) == 1).collect();
    // Every numbering of every component, and the order of citation it leads to. Keep the
    // first in this order: names in alphanumerical order, the lowest spiro locants in order of
    // citation, the lowest locants for replacement prefixes (P-24.5.4).
    type Sig = (Vec<String>, Vec<(String, Vec<u32>, String)>, Vec<u32>, Vec<u32>, Vec<u32>);
    type Best = (Sig, Vec<usize>, Vec<Join>, Vec<(usize, u8)>, Vec<Vec<usize>>);
    let mut best: Option<Best> = None;
    let mut combos: Vec<Vec<usize>> = vec![vec![]];
    for p in &parts {
        let m = p.maps.len();
        combos = combos
            .into_iter()
            .flat_map(|c| {
                (0..m).map(move |k| {
                    let mut c = c.clone();
                    c.push(k);
                    c
                })
            })
            .take(50000)
            .collect();
    }
    for combo in combos {
        let map = |i: usize| &parts[i].maps[combo[i]];
        let pos_in = |i: usize, s: usize| map(i).iter().position(|&x| x == s);
        let label_key = |i: usize, s: usize| pos_in(i, s).map(|p| locant_key(&parts[i].comp.labels[p]));
        let mut orders: Vec<Vec<usize>> = Vec::new();
        if n == 3 && comps.iter().all(|c| c.1.len() == 1 && c.1 == comps[0].1) {
            // Three components on one spiro atom: any order of citation.
            orders = vec![vec![0, 1, 2], vec![0, 2, 1], vec![1, 0, 2], vec![1, 2, 0], vec![2, 0, 1], vec![2, 1, 0]];
        } else if linear {
            for &e in &ends {
                orders.push(walk_from(e));
            }
        } else {
            let c = central?;
            let mut ends_sorted: Vec<(String, String, u32, usize)> =
                ends.iter().map(|&t| Some((alpha(&parts[t].comp.name), parts[t].comp.name.clone(), label_key(c, shared(c, t)?)?, t))).collect::<Option<_>>()?;
            ends_sorted.sort();
            let ids: Vec<usize> = ends_sorted.iter().map(|x| x.3).collect();
            if ids.iter().all(|&t| parts[t].comp.name == parts[ids[0]].comp.name) {
                orders.push(std::iter::once(c).chain(ids.iter().copied()).collect());
            } else {
                let mut o = vec![ids[0], c];
                o.extend(ids[1..].iter().copied());
                orders.push(o);
            }
        }
        for ids in orders {
            if ids.len() != n {
                return None;
            }
            // A spiro system used as a component is cited first, its primes continued.
            if ids[1..].iter().any(|&i| parts[i].comp.levels > 0) {
                continue;
            }
            let lv = |li: usize| level(&parts[ids[0]].comp, li);
            let level = |i: usize| ids.iter().position(|&x| x == i);
            let mut joins: Vec<Join> = Vec::new();
            let mut spiro_keys = Vec::new();
            for (lb, &b) in ids.iter().enumerate().skip(1) {
                // Its spiro atom to an earlier component.
                let (la, a, s) = ids[..lb].iter().enumerate().find_map(|(la, &a)| shared(a, b).map(|s| (la, a, s)))?;
                let (pa, pb) = (pos_in(a, s)?, pos_in(b, s)?);
                spiro_keys.push(locant_key(&primed(&parts[a].comp.labels[pa], lv(la))));
                spiro_keys.push(locant_key(&primed(&parts[b].comp.labels[pb], lv(lb))));
                joins.push((la, pa, lb, pb));
            }
            let _ = level;
            let mut full_map: Vec<usize> = Vec::new();
            let mut repl: Vec<(usize, u8)> = Vec::new();
            let mut repl_keys: Vec<u32> = Vec::new();
            for (li, &ci) in ids.iter().enumerate() {
                let c = &parts[ci].comp;
                let skip = if li > 0 { Some(joins[li - 1].3) } else { None };
                for (k, &atom) in map(ci).iter().enumerate() {
                    if Some(k) == skip {
                        continue;
                    }
                    if el(atom) != c.els[k] {
                        if !c.carbon {
                            return None;
                        }
                        repl.push((full_map.len(), el(atom)));
                        repl_keys.push(locant_key(&primed(&c.labels[k], lv(li))));
                    }
                    full_map.push(atom);
                }
            }
            // The lowest locants for all heteroatoms together, then for them in their order,
            // oxygen first: "6-oxa-6′-thia-2,2′-spirobi[bicyclo[2.2.1]heptane]" (P-24.3.4).
            let mut by_kind: Vec<(usize, u32)> = repl.iter().map(|r| crate::rules::REPLACEMENT_PREFIXES.iter().position(|x| x.0 == r.1).unwrap_or(99)).zip(repl_keys.iter().copied()).collect();
            by_kind.sort();
            repl_keys.sort();
            repl_keys.extend(by_kind.into_iter().map(|x| x.1));
            // Then the lowest locants for "ene" endings (P-31.1.4.2.4).
            let mut ene_keys: Vec<u32> = Vec::new();
            for (li, &ci) in ids.iter().enumerate() {
                let c = &parts[ci].comp;
                if !c.carbon {
                    continue;
                }
                for &(x, y) in &c.bonds {
                    if order(map(ci)[x], map(ci)[y]) == 2 {
                        ene_keys.push(locant_key(&primed(&c.labels[x], lv(li))).min(locant_key(&primed(&c.labels[y], lv(li)))));
                    }
                }
            }
            ene_keys.sort();
            // (In the order of the names as they are written: "adamantane" for its von Baeyer name.)
            let names: Vec<String> = ids.iter().map(|&i| shown(&parts[i].comp.name)).collect();
            // (Of two names with the same letters, the one whose heteroatoms have the lower set of
            // locants: 3,1-benzoxazine before 2,3-benzoxazine, P-24.5.3.)
            let by_locants = |x: &String| {
                let text = x.strip_prefix('[').unwrap_or(x);
                let k = text.find(|c: char| !(c.is_ascii_digit() || c == ',')).unwrap_or(0);
                let mut at: Vec<u32> = text[..k].split(',').filter(|l| !l.is_empty()).map(locant_key).collect();
                at.sort();
                (text[k..].trim_start_matches(['-', ']']).to_string(), at, x.clone())
            };
            let sig: Sig = (names.iter().map(|x| alpha(x)).collect(), names.iter().map(by_locants).collect(), spiro_keys, repl_keys, ene_keys);
            match &mut best {
                Some(b) if b.0 < sig => {}
                Some(b) if b.0 == sig => {
                    // (Like components cited from the other end make the same system numbered the
                    // other way: which of the two holds the lower hydrogens is seen later.)
                    if b.4.len() < 96 && b.2 == joins && b.3 == repl {
                        b.4.push(full_map);
                    }
                }
                _ => best = Some((sig, ids, joins, repl, vec![full_map])),
            }
        }
    }
    let (_, ids, joins, repl, maps) = best?;
    let chain: Vec<Comp> = ids.iter().map(|&i| parts[i].comp.clone()).collect();
    let tpl = compose(&chain, &joins, &repl)?;
    Some((tpl, maps))
}

/// A component named in a spiro name ("cyclopentane", "indene", "(1,3)dioxolane",
/// "bicyclo(2.2.1)heptane"), as read: lower case, round brackets, "'" for primes.
fn read_comp(name: &str) -> Option<Comp> {
    // A spiro system cited as one component (P-24.7.4 b): "trispiro(cyclohexane-1,2':…)".
    if name.contains("spiro(") {
        if let Some(r) = read(name).into_iter().find(|r| r.start == 0 && r.end == name.len() && r.full && r.doubles.is_empty()) {
            return Some(from_template(r.template));
        }
    }
    if let Some(stem) = name.strip_prefix("cyclo").and_then(|r| r.strip_suffix("ane")) {
        if let Some(n) = crate::iupac::STEMS.iter().position(|s| !s.is_empty() && *s == stem) {
            return cycloalkane(n);
        }
    }
    if let Some(c) = read_replaced(name) {
        return Some(c);
    }
    // Rings with a name of their own for the partly saturated form: "spiro(indoline-3,2'-
    // oxirane)". Its saturated atoms take no hydro prefixes.
    const PARTLY: [(&str, &str, &[&str]); 9] = [
        ("indoline", "indole", &["1", "2", "3"]),
        ("isoindoline", "isoindole", &["1", "2", "3"]),
        ("indane", "indene", &["1", "2", "3"]),
        ("chromane", "1-benzopyran", &["2", "3", "4"]),
        ("isochromane", "2-benzopyran", &["1", "3", "4"]),
        ("thiochromane", "1-benzothiopyran", &["2", "3", "4"]),
        ("isothiochromane", "2-benzothiopyran", &["1", "3", "4"]),
        ("tetralin", "naphthalene", &["1", "2", "3", "4"]),
        ("tetraline", "naphthalene", &["1", "2", "3", "4"]),
    ];
    if let Some((_, full, at)) = PARTLY.iter().find(|x| x.0 == name) {
        let mut c = read_comp(full)?;
        let fixed = c.labels.iter().enumerate().filter(|(k, l)| at.contains(&l.as_str()) || c.els[*k] != 6).map(|(k, _)| k).collect();
        c.name = name.to_string();
        c.own = Some(Info { fixed, ene: Vec::new() });
        return Some(c);
    }
    // "(1,3)dioxolane", as cited, is "1,3-dioxolane".
    let unbracketed;
    let name = match name.strip_prefix('(').and_then(|r| r.split_once(')')) {
        // Not a fused name that starts so: "(1)benzopyrano(3,4-c)pyrrole".
        Some((locs, rest)) if locs.starts_with(|c: char| c.is_ascii_digit()) && !rest.contains('(') => {
            unbracketed = format!("{}-{}", locs, rest);
            unbracketed.as_str()
        }
        _ => name,
    };
    if let Some(r) = crate::bridged::read(name).into_iter().find(|r| r.start == 0 && r.end == name.len() && r.full && r.doubles.is_empty()) {
        // A von Baeyer component is carbon; a spiro unit may carry "oxa" prefixes.
        if r.template.atoms.iter().all(|a| a.0 == 6) || name.contains("spiro(") {
            return Some(from_template(r.template));
        }
        // With its replacement prefixes written the plain way: "3-azabicyclo(3.2.2)nonane".
        let mut c = from_template(r.template);
        if let Some(at) = ["bicyclo[", "tricyclo[", "tetracyclo[", "pentacyclo[", "hexacyclo["].iter().filter_map(|w| c.name.find(w)).min() {
            if c.carbon {
                c.name = replaced_name(&c.els, &c.labels, &c.name[at..])?;
                return Some(c);
            }
        }
    }
    let plain = |n: &str| n.replace('[', "(").replace(']', ")").replace('′', "'");
    hetero::TEMPLATES
        .iter()
        .find(|t| plain(t.name) == name || hetero::OLDER_NAMES.iter().any(|o| o.0 == t.name && plain(o.1) == name))
        .map(from_template)
        .or_else(|| read_hw(name))
        // A fused component: "(1)benzopyrano(3,4-c)pyrrole".
        .or_else(|| crate::fused::read(name).into_iter().find(|r| r.start == 0 && r.end == name.len() && r.full).map(|r| from_template(r.template)))
}

/// A component or a group of identical ones as cited: "indene", "bis(cyclopentane)" →
/// (component, how many, full form).
fn read_item(body: &str, last: bool) -> Option<(Comp, usize, bool)> {
    for (m, w) in MULT_GROUP.iter().enumerate().skip(2) {
        if let Some(inner) = body.strip_prefix(w).and_then(|r| r.strip_prefix('(')).and_then(|r| r.strip_suffix(')')) {
            if close_of(body, w.len()) == Some(body.len() - 1) {
                return read_comp(inner).map(|c| (c, m, true));
            }
        }
    }
    if last {
        comp_and_form(body).map(|(c, f)| (c, 1, f))
    } else {
        // Also without its final "e", as a name put back from another language may write it:
        // "spiro[[1]benzopyrano[3,4-c]pyrrol-1,3′-indole]".
        read_comp(body).or_else(|| read_comp(&format!("{}e", body))).map(|c| (c, 1, true))
    }
}

/// A spiro parent found in a (normalized) name: `s[..start]` comes before it, `s[end..]`
/// after it; `full` when the name keeps its final "e"; `doubles`: double bonds from "ene"
/// endings, as template position pairs.
pub struct Reading {
    pub template: &'static Template,
    pub start: usize,
    pub end: usize,
    pub full: bool,
    pub doubles: Vec<(usize, usize)>,
}

/// A locant at the start of `s` ("3a", "4''", "4'a"): (number with letter, primes, length).
fn locant_at(s: &str) -> Option<(String, usize, usize)> {
    let d = s.chars().take_while(|c| c.is_ascii_digit()).count();
    if d == 0 {
        return None;
    }
    let primes = s[d..].chars().take_while(|&c| c == '\'').count();
    let mut len = d + primes;
    let mut l = s[..d].to_string();
    if let Some(c) = s[len..].chars().next().filter(|c| ('a'..='d').contains(c)) {
        l.push(c);
        len += 1;
    }
    let more = s[len..].chars().take_while(|&c| c == '\'').count();
    Some((l, primes + more, len + more))
}

/// A template label with plain primes: "4″a" → "4''a".
fn plain_label(l: &str) -> String {
    l.replace('′', "'").replace('″', "''").replace('‴', "'''")
}

/// The template position for a locant as read ("4'a").
fn position(t: &Template, l: &str) -> Option<usize> {
    let (num, primes, len) = locant_at(l)?;
    if len != l.len() {
        return None;
    }
    t.atoms.iter().position(|a| {
        let p = plain_label(a.1);
        locant_at(&p).is_some_and(|(n2, pr2, len2)| n2 == num && pr2 == primes && len2 == p.len())
    })
}

fn spiro_pos(c: &Comp, l: &str) -> Option<usize> {
    let p = c.labels.iter().position(|x| x == l)?;
    spiro_ok(c, p)
}

/// In a spiro unit whose locants carry their own primes: "4" with one prime is "4′".
fn unit_pos(c: &Comp, l: &str, primes: usize) -> Option<usize> {
    let p = c.labels.iter().position(|x| {
        let x = plain_label(x);
        locant_at(&x).is_some_and(|(num, pr, len)| num == l && pr == primes && len == x.len())
    })?;
    spiro_ok(c, p)
}

fn spiro_ok(c: &Comp, p: usize) -> Option<usize> {
    let deg = c.bonds.iter().filter(|b| b.0 == p || b.1 == p).count();
    // (A λ⁵ phosphorus or arsenic atom may be a bridgehead of its component, P-24.8.4.1.)
    (matches!(c.els[p], 6 | 7 | 14 | 32 | 50 | 15 | 33 | 16 | 34 | 52) && (deg == 2 || (deg == 3 && matches!(c.els[p], 15 | 33)))).then_some(p)
}

/// A von Baeyer component cited with its replacement prefixes, their locants in brackets:
/// "(2,8,9)trioxa(1)phosphatricyclo(3.3.1.1³,⁷)decane" (P-24.8.4.1).
fn read_replaced(name: &str) -> Option<Comp> {
    let mut rest = name;
    let mut repl: Vec<(String, u8)> = Vec::new();
    while let Some((locs, after)) = rest.strip_prefix('(').and_then(|r| r.split_once(')')) {
        if !locs.starts_with(|c: char| c.is_ascii_digit()) || locs.contains('(') {
            break;
        }
        let list: Vec<&str> = locs.split(',').collect();
        let Some(mult) = MULT.get(list.len()) else { break };
        let Some((el, used)) = HETERO.iter().find_map(|(el, w)| after.strip_prefix(mult).and_then(|a| a.strip_prefix(w)).map(|_| (*el, mult.len() + w.len()))) else { break };
        repl.extend(list.iter().map(|l| (l.to_string(), el)));
        rest = &after[used..];
    }
    if repl.is_empty() {
        return None;
    }
    let r = crate::bridged::read(rest).into_iter().find(|r| r.start == 0 && r.end == rest.len() && r.full && r.doubles.is_empty())?;
    if r.template.atoms.iter().any(|a| a.0 != 6) {
        return None;
    }
    let mut c = from_template(r.template);
    for (l, el) in repl {
        let k = c.labels.iter().position(|x| *x == l)?;
        if c.els[k] != 6 {
            return None;
        }
        c.els[k] = el;
    }
    c.name = replaced_name(&c.els, &c.labels, &c.name)?;
    Some(c)
}

/// Three components on one spiro atom, as the separators of the name give them (P-24.8.4.2,
/// P-24.8.4.3): "A-2,2'-(B)-2,5''-C", "bis(A)-2,2'':2',2''-B".
#[allow(clippy::type_complexity)]
fn read_star(inner: &str, seps: &[(usize, usize, Vec<((String, usize), (String, usize))>)]) -> Option<(Vec<Comp>, Vec<Join>, bool)> {
    let mut texts: Vec<&str> = Vec::new();
    let mut from = 0;
    for i in 0..=seps.len() {
        // (Two runs of locants may overlap in a name that is not of this kind: no reading then.)
        texts.push(inner.get(from..seps.get(i).map_or(inner.len(), |x| x.0))?);
        from = seps.get(i).map_or(0, |x| x.1);
    }
    // One locant for each of the three components.
    let mut loc: [Option<&str>; 3] = [None; 3];
    for (a, b) in seps.iter().flat_map(|x| x.2.iter()) {
        for l in [a, b] {
            match loc.get(l.1)? {
                Some(x) if *x != l.0 => return None,
                _ => loc[l.1] = Some(&l.0),
            }
        }
    }
    let strip = |t: &'_ str| -> String {
        if t.starts_with('(') && close_of(t, 0) == Some(t.len() - 1) {
            t[1..t.len() - 1].to_string()
        } else {
            t.to_string()
        }
    };
    let (chain, full): (Vec<Comp>, bool) = match texts.len() {
        3 => {
            let (a, m, _) = read_item(texts[0], false)?;
            let b = read_comp(&strip(texts[1]))?;
            let (c, f) = comp_and_form(texts[2])?;
            if m != 1 {
                return None;
            }
            (vec![a, b, c], f)
        }
        2 => {
            let (a, ma, _) = read_item(texts[0], false)?;
            let (b, mb, f) = read_item(texts[1], true)?;
            match (ma, mb) {
                (2, 1) => (vec![a.clone(), a, b], f),
                (1, 2) => (vec![a, b.clone(), b], f),
                _ => return None,
            }
        }
        _ => return None,
    };
    let p0 = spiro_pos(&chain[0], loc[0]?)?;
    let joins = vec![(0, p0, 1, spiro_pos(&chain[1], loc[1]?)?), (0, p0, 2, spiro_pos(&chain[2], loc[2]?)?)];
    Some((chain, joins, full))
}

/// The component in `body`, also in its short form before an ending ("inden").
fn comp_and_form(body: &str) -> Option<(Comp, bool)> {
    read_comp(body).map(|c| (c, true)).or_else(|| read_comp(&format!("{}e", body)).map(|c| (c, false)))
}

fn close_of(s: &str, open: usize) -> Option<usize> {
    let mut depth = 0;
    for (i, c) in s[open..].char_indices() {
        match c {
            '(' => depth += 1,
            ')' => {
                depth -= 1;
                if depth == 0 {
                    return Some(open + i);
                }
            }
            _ => {}
        }
    }
    None
}

/// Replacement prefixes just before `at` ("3,3'-dioxa", "6-oxa-6'-thia"): (where they start,
/// (locant, element) list).
pub(crate) fn read_replacement(s: &str, at: usize) -> (usize, Vec<(String, u8)>) {
    let mut pre = &s[..at];
    let mut out = Vec::new();
    // "…-dioxa-3,3'-spirobi(…)": the hyphen before the spiro locants.
    if let Some(p) = pre.strip_suffix('-').filter(|p| HETERO.iter().any(|h| p.ends_with(h.1))) {
        pre = p;
    }
    let mut start = at;
    loop {
        let Some((el, w)) = HETERO.iter().find(|(_, w)| pre.ends_with(*w)) else { break };
        let body = &pre[..pre.len() - w.len()];
        let (body, m) = match MULT.iter().enumerate().skip(2).filter(|(_, mw)| body.ends_with(**mw)).max_by_key(|(_, mw)| mw.len()) {
            Some((m, mw)) => (&body[..body.len() - mw.len()], m),
            None => (body, 1),
        };
        let Some(body) = body.strip_suffix('-') else { break };
        let from = body.char_indices().rev().find(|(_, c)| !(c.is_ascii_alphanumeric() || *c == ',' || *c == '\'' || matches!(c, '′' | '″' | '‴'))).map_or(0, |(i, c)| i + c.len_utf8());
        let locs: Vec<&str> = body[from..].split(',').collect();
        if locs.len() != m || locs.iter().any(|l| locant_at(l).is_none_or(|x| x.2 != l.len())) {
            break;
        }
        out.extend(locs.iter().map(|l| (l.to_string(), *el)));
        pre = body[..from].strip_suffix('-').unwrap_or(&body[..from]);
        start = from;
    }
    (start, out)
}

/// "-2'-ene", "-2,5-dien" after the spiro name: (double bonds as position pairs, full, length).
fn read_ene(t: &Template, post: &str) -> Option<(Vec<(usize, usize)>, bool, usize)> {
    let info = info(t)?;
    let p = post.strip_prefix('-')?;
    let dash = p.find('-')?;
    let mut doubles = Vec::new();
    for l in p[..dash].split(',') {
        // "2'(7')": a compound locant names the other end of the double bond.
        let (l, other) = match l.split_once('(') {
            Some((a, b)) => (a, Some(b.strip_suffix(')')?)),
            None => (l, None),
        };
        let a = position(t, l)?;
        let b = match other {
            Some(o) => position(t, o)?,
            None => {
                // The double bond goes to the next locant in the same component.
                let (num, primes, _) = locant_at(&plain_label(t.atoms[a].1))?;
                let n: usize = num.parse().ok()?;
                position(t, &format!("{}{}", n + 1, "'".repeat(primes)))?
            }
        };
        let (x, y) = (a.min(b), a.max(b));
        if !info.ene.contains(&a) || !info.ene.contains(&b) || !t.bonds.iter().any(|&(i, j)| (i.min(j) as usize, i.max(j) as usize) == (x, y)) {
            return None;
        }
        doubles.push((x, y));
    }
    let m = doubles.len();
    let word = &p[dash + 1..];
    let word = if m > 1 { word.strip_prefix(MULT.get(m)?)? } else { word };
    let full = word.starts_with("ene") && !word[3..].starts_with(|c: char| c.is_ascii_alphabetic());
    if !full && !word.starts_with("en") {
        return None;
    }
    let used = 1 + dash + 1 + if m > 1 { MULT[m].len() } else { 0 } + if full { 3 } else { 2 };
    Some((doubles, full, used))
}

/// "1,2'" or "2,2':4,2''" at the start of `s`: the locant pairs and the length read.
fn read_pairs(s: &str) -> Option<(Vec<((String, usize), (String, usize))>, usize)> {
    let mut out = Vec::new();
    let mut i = 0;
    loop {
        let la = locant_at(&s[i..])?;
        let r = s[i + la.2..].strip_prefix(',')?;
        let lb = locant_at(r)?;
        i += la.2 + 1 + lb.2;
        out.push(((la.0, la.1), (lb.0, lb.1)));
        if s[i..].starts_with(':') {
            i += 1;
        } else {
            return Some((out, i));
        }
    }
}

/// Every spiro parent with fused or bridged components in `s`, a name already lower-cased
/// with round brackets: "spiro(cyclopentane-1,1'-indene)", "1,1'-spirobi(indene)",
/// "dispiro((1,3)dioxolane-2,3'-bicyclo(3.2.1)octane-6',2''-(1,3)dioxolane)",
/// "trispiro(cyclopentane-1,1'-cyclohexane-3',2''-imidazole-5',1'''-indene)".
pub fn read(s: &str) -> Vec<Reading> {
    let mut out = Vec::new();
    // Components found from `start` to `close`: add replacement prefixes and "ene" endings.
    let found = |chain: &[Comp], joins: &[Join], start: usize, close: usize, full_name: bool, out: &mut Vec<Reading>| {
        let Some(plain) = compose(chain, joins, &[]) else { return };
        let (start, repl) = read_replacement(s, start);
        let mut list = Vec::new();
        for (l, el) in &repl {
            let Some(p) = position(plain, l) else { return };
            list.push((p, *el));
        }
        let Some(t) = (if list.is_empty() { Some(plain) } else { compose(chain, joins, &list) }) else { return };
        match read_ene(t, &s[close + 1..]) {
            Some((doubles, full, used)) => out.push(Reading { template: t, start, end: close + 1 + used, full, doubles }),
            None => out.push(Reading { template: t, start, end: close + 1, full: full_name, doubles: Vec::new() }),
        }
    };
    // A chain of identical components: "1,1'-spirobi(indene)", "3,3':6',6''-dispiroter(…)".
    for (k, word) in SAME.iter().enumerate().skip(2) {
        let pat = format!("{}spiro{}(", MULT[k - 1], word);
        for (at, _) in s.match_indices(&pat) {
            let Some(head) = s[..at].strip_suffix('-') else { continue };
            // The primes of a locant belong to it; and the index after a character is its
            // own length away, since a prime is three bytes ("4′").
            let from = head.char_indices().rev().find(|(_, c)| !(c.is_ascii_alphanumeric() || *c == ',' || *c == '\'' || *c == ':' || matches!(c, '′' | '″' | '‴'))).map_or(0, |(i, c)| i + c.len_utf8());
            let open = at + pat.len() - 1;
            let Some(close) = close_of(s, open) else { continue };
            let Some((c, full)) = comp_and_form(&s[open + 1..close]) else { continue };
            let Some((pairs, used)) = read_pairs(&head[from..]) else { continue };
            if used != head.len() - from || pairs.len() != k - 1 {
                continue;
            }
            let mut joins = Vec::new();
            for (i, (a, b)) in pairs.iter().enumerate() {
                if a.1 != i || b.1 != i + 1 {
                    break;
                }
                let (Some(pa), Some(pb)) = (spiro_pos(&c, &a.0), spiro_pos(&c, &b.0)) else { break };
                joins.push((i, pa, i + 1, pb));
            }
            if joins.len() != k - 1 {
                continue;
            }
            found(&vec![c; k], &joins, from, close, full, &mut out);
        }
    }
    // Three identical components on one spiro atom: "2,2',2''-spiroter(…)" (P-24.8.3).
    for (at, _) in s.match_indices("spiroter(") {
        if s[..at].ends_with(|c: char| c.is_ascii_alphabetic()) {
            continue;
        }
        let Some(head) = s[..at].strip_suffix('-') else { continue };
        let from = head.char_indices().rev().find(|(_, c)| !(c.is_ascii_alphanumeric() || *c == ',' || *c == '\'' || matches!(c, '′' | '″' | '‴'))).map_or(0, |(i, c)| i + c.len_utf8());
        let open = at + "spiroter(".len() - 1;
        let Some(close) = close_of(s, open) else { continue };
        let Some((c, full)) = comp_and_form(&s[open + 1..close]) else { continue };
        let text = &head[from..];
        let mut locs: Vec<(String, usize)> = Vec::new();
        let mut i = 0;
        while let Some(l) = locant_at(&text[i..]) {
            locs.push((l.0, l.1));
            i += l.2;
            match text[i..].strip_prefix(',') {
                Some(_) => i += 1,
                None => break,
            }
        }
        if i != text.len() || locs.len() != 3 || locs.iter().enumerate().any(|(k, l)| l.1 != k) {
            continue;
        }
        let (Some(p0), Some(p1), Some(p2)) = (spiro_pos(&c, &locs[0].0), spiro_pos(&c, &locs[1].0), spiro_pos(&c, &locs[2].0)) else { continue };
        found(&vec![c; 3], &[(0, p0, 1, p1), (0, p0, 2, p2)], from, close, full, &mut out);
    }
    for (at, _) in s.match_indices("spiro(") {
        let open = at + 5;
        let Some(close) = close_of(s, open) else { continue };
        let inner = &s[open + 1..close];
        let k = MULT.iter().enumerate().skip(2).filter(|(_, w)| s[..at].ends_with(**w)).max_by_key(|(_, w)| w.len()).map(|x| x.0).unwrap_or(1);
        let start = at - if k > 1 { MULT[k].len() } else { 0 };
        // Split at "-<locant>,<locant>[:<locant>,<locant>…]-" outside brackets.
        type Pairs = Vec<((String, usize), (String, usize))>;
        let mut seps: Vec<(usize, usize, Pairs)> = Vec::new();
        let mut depth = 0;
        for (i, ch) in inner.char_indices() {
            match ch {
                '(' => depth += 1,
                ')' => depth -= 1,
                '-' if depth == 0 => {
                    if let Some((pairs, used)) = read_pairs(&inner[i + 1..]) {
                        if inner[i + 1 + used..].starts_with('-') {
                            seps.push((i, i + 1 + used + 1, pairs));
                        }
                    }
                }
                _ => {}
            }
        }
        // "spiro" with two pairs of locants: three components on one spiro atom.
        if k == 1 && seps.iter().map(|x| x.2.len()).sum::<usize>() == 2 {
            if let Some((chain, joins, full)) = read_star(inner, &seps) {
                found(&chain, &joins, start, close, full, &mut out);
            }
            continue;
        }
        if seps.iter().map(|x| x.2.len()).sum::<usize>() != k || seps.is_empty() {
            continue;
        }
        // The components or groups between the separators.
        let mut items: Vec<(Comp, usize)> = Vec::new();
        let mut full = true;
        let mut from = 0;
        for i in 0..=seps.len() {
            let to = seps.get(i).map_or(inner.len(), |x| x.0);
            let Some((c, m, f)) = inner.get(from..to).and_then(|t| read_item(t, i == seps.len())) else { break };
            if i == seps.len() {
                full = f;
            }
            items.push((c, m));
            from = seps.get(i).map_or(0, |x| x.1);
        }
        if items.len() != seps.len() + 1 {
            continue;
        }
        // Which component each prime level is: an item takes the levels first met in the
        // separator before it ("bis(…)" first takes level 0 and the ones beside level 1).
        // A spiro unit cited first takes the levels of its own primes (P-24.7.4 b).
        let kk = items[0].0.levels.max(1);
        if kk > 1 && items[0].1 != 1 {
            continue;
        }
        let n = k + kk;
        let chain_of = |l: usize| if l < kk { 0 } else { l - kk + 1 };
        let mut level_item: Vec<Option<usize>> = vec![None; n];
        let mut ok = true;
        for (ii, item) in items.iter().enumerate() {
            let mut levels: Vec<usize> = if ii == 0 {
                if item.1 == 1 {
                    (0..kk).collect()
                } else {
                    let mut v: Vec<usize> = seps[0].2.iter().flat_map(|(a, b)| [a.1, b.1]).filter(|&l| l != 1).collect();
                    v.sort();
                    v.dedup();
                    v
                }
            } else {
                let mut v: Vec<usize> = seps[ii - 1].2.iter().flat_map(|(a, b)| [a.1, b.1]).filter(|&l| l < n && level_item[l].is_none()).collect();
                v.sort();
                v.dedup();
                v
            };
            levels.retain(|&l| l < n);
            let want = if ii == 0 && kk > 1 { kk } else { item.1 };
            if levels.len() != want || levels.iter().any(|&l| level_item[l].is_some()) {
                ok = false;
                break;
            }
            for l in levels {
                level_item[l] = Some(ii);
            }
        }
        if !ok || level_item.iter().any(|x| x.is_none()) {
            continue;
        }
        let chain: Vec<Comp> = (0..n).filter(|&l| l == 0 || l >= kk).map(|l| items[level_item[l].unwrap_or(0)].0.clone()).collect();
        let mut joins: Vec<Join> = Vec::new();
        for (a, b) in seps.iter().flat_map(|x| x.2.iter()) {
            let ((la, pa), (lb, pb)) = if a.1 < b.1 { ((a.1, &a.0), (b.1, &b.0)) } else { ((b.1, &b.0), (a.1, &a.0)) };
            if lb >= n || chain_of(la) == chain_of(lb) {
                ok = false;
                break;
            }
            let pos = |l: usize, loc: &str| if kk > 1 && l < kk { unit_pos(&chain[0], loc, l) } else { spiro_pos(&chain[chain_of(l)], loc) };
            let (Some(x), Some(y)) = (pos(la, pa), pos(lb, pb)) else {
                ok = false;
                break;
            };
            joins.push((chain_of(la), x, chain_of(lb), y));
        }
        if !ok {
            continue;
        }
        found(&chain, &joins, start, close, full, &mut out);
    }
    out
}
