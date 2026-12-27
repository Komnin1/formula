//! Cations with the charge on the nitrogen atom of an amide, an amidine or an imine
//! (P-73.1.2.1): "N,N-dimethylmethaniminium", "benzenecarboximidamidium",
//! "N,N,N-trimethylbenzamidium". The name is that of the neutral compound with the cationic
//! suffix in place of the neutral one, and it is read the same way round.

use crate::doc::{Doc, Selection};

/// The neutral suffixes and the cationic ones (Table 7.4), the longest first.
const SUFFIXES: [(&str, &str); 3] = [("imidamide", "imidamidium"), ("imine", "iminium"), ("amide", "amidium")];

thread_local! {
    /// Set while the neutral compound is named or read, which must not come back here.
    static OFF: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

fn off<T>(f: impl FnOnce() -> T) -> T {
    let old = OFF.with(|o| o.replace(true));
    let out = f();
    OFF.with(|o| o.set(old));
    out
}

fn order(d: &Doc, a: usize, b: usize) -> u8 {
    d.find_bond(a, b).map_or(0, |k| d.bonds[k].order)
}

/// What the nitrogen atom is of, by the carbon atom beside it.
#[derive(Clone, Copy, PartialEq, Debug)]
enum Kind {
    Imine,
    Amidine,
    Amide,
}

/// The kind of the nitrogen atom `n` outside rings, and the carbon atom that makes it so.
fn kind_of(d: &Doc, n: usize) -> Option<(Kind, usize)> {
    if d.atoms[n].el != 7 || d.atoms[n].label.is_some() || crate::iupac::atom_in_ring(d, n) {
        return None;
    }
    let nb = d.neighbors(n);
    let carbon = |c: usize| d.atoms[c].el == 6 && d.atoms[c].charge == 0 && d.atoms[c].label.is_none();
    if let Some(&c) = nb.iter().find(|&&c| order(d, n, c) == 2) {
        if !carbon(c) || nb.iter().any(|&x| x != c && (order(d, n, x) != 1 || d.atoms[x].el != 6)) {
            return None;
        }
        let rest: Vec<usize> = d.neighbors(c).into_iter().filter(|&x| x != n).collect();
        if rest.iter().any(|&x| order(d, c, x) != 1) {
            return None;
        }
        return match rest.iter().filter(|&&x| d.atoms[x].el == 7).count() {
            0 => Some((Kind::Imine, c)),
            // (A guanidinium ion has a name of its own.)
            1 => Some((Kind::Amidine, c)),
            _ => None,
        };
    }
    let acyl = |c: usize| carbon(c) && d.neighbors(c).into_iter().filter(|&x| x != n).all(|x| matches!(d.atoms[x].el, 6 | 8)) && d.neighbors(c).into_iter().any(|x| d.atoms[x].el == 8 && order(d, c, x) == 2 && d.neighbors(x).len() == 1) && d.neighbors(c).into_iter().filter(|&x| d.atoms[x].el == 8).count() == 1;
    let c: Vec<usize> = nb.iter().copied().filter(|&c| acyl(c)).collect();
    match c[..] {
        [c] if nb.iter().all(|&x| order(d, n, x) == 1 && d.atoms[x].el == 6) => Some((Kind::Amide, c)),
        _ => None,
    }
}

/// The preferred name of such a cation.
pub(crate) fn name(d: &Doc) -> Option<String> {
    if OFF.with(|o| o.get()) || crate::iupac::names_a_unit() || !d.atoms.iter().any(|a| a.el == 7 && a.charge == 1) || d.atoms.iter().any(|a| a.radical != 0) || d.atoms.len() > 250 {
        return None;
    }
    let sites: Vec<usize> = (0..d.atoms.len()).filter(|&i| crate::iupac::own_charge(d, i)).collect();
    if sites.is_empty() || sites.len() > 4 || sites.iter().any(|&n| d.atoms[n].charge != 1) || d.fragments().len() != 1 {
        return None;
    }
    let kinds: Vec<Kind> = sites.iter().map(|&n| kind_of(d, n).map(|k| k.0)).collect::<Option<_>>()?;
    if kinds.iter().any(|k| *k != kinds[0]) {
        return None;
    }
    let mut plain = d.clone();
    let mut extra: Vec<String> = Vec::new();
    let mut gone: Vec<usize> = Vec::new();
    let mut doubles: Vec<(usize, usize)> = Vec::new();
    for &n in &sites {
        plain.atoms[n].charge = 0;
        plain.atoms[n].hydrogens = None;
        if d.implicit_h(n) > 0 {
            continue;
        }
        // No hydrogen to take away: one of two like groups goes, and comes back into the name.
        let c = kind_of(d, n)?.1;
        doubles.extend(plain.find_bond(n, c).filter(|&k| plain.bonds[k].order == 2).map(|_| (n, c)));
        let groups: Vec<(String, Vec<usize>)> = d
            .neighbors(n)
            .into_iter()
            .filter(|&x| x != c)
            .map(|x| {
                let (_, side) = crate::iupac::sides_of(d, n, x)?;
                let mut g = d.extract(&Selection { atoms: side.iter().copied().collect(), ..Default::default() });
                g.atoms[side.iter().filter(|&&i| i < x).count()].radical = 1;
                Some((crate::iupac::name_part(d, &g, &side)?, side))
            })
            .collect::<Option<_>>()?;
        let k = (0..groups.len()).find(|&k| groups.iter().skip(k + 1).any(|g| g.0 == groups[k].0) && groups[k].0.chars().all(|c| c.is_ascii_lowercase()))?;
        extra.push(groups[k].0.clone());
        gone.extend(groups[k].1.iter().copied());
    }
    // (All of them, or none.)
    if !extra.is_empty() && (extra.len() != sites.len() || extra.iter().any(|g| *g != extra[0])) {
        return None;
    }
    let base = off(|| {
        if gone.is_empty() {
            crate::iupac::with_letters_of(d, &plain, || crate::iupac::structure_to_name(&plain))
        } else {
            let keep = (0..plain.atoms.len()).filter(|i| !gone.contains(i)).collect();
            let mut less = plain.extract(&Selection { atoms: keep, ..Default::default() });
            // (The double bond has no two forms with two like groups on the nitrogen atom,
            // whatever the name with one of them says.)
            let now = |a: usize| a - gone.iter().filter(|&&x| x < a).count();
            for &(n, c) in &doubles {
                if let Some(k) = less.find_bond(now(n), now(c)) {
                    crate::cip::mark_undefined(&mut less, &[k]);
                }
            }
            crate::iupac::structure_to_name(&less)
        }
    })?;
    let base = if extra.is_empty() { base } else { without_xi(&base)? };
    let ion = with_cation_suffix(&base, sites.len())?;
    let ways: Vec<String> = match extra.first() {
        None => vec![ion],
        Some(g) if extra.len() == 1 => n_locants(&ion).iter().rev().filter_map(|l| one_more(&ion, l, g)).collect(),
        Some(g) => vec![n_locants(&ion).iter().try_fold(ion.clone(), |n, l| one_more(&n, l, g))?],
    };
    ways.into_iter()
        .map(|w| crate::iupac::nest_enclosures(&w))
        .filter(|w| crate::iupac::stated_descriptors(w) == crate::iupac::descriptor_count(d))
        .find(|w| read(&crate::iupac::without_descriptors(w)).is_some_and(|b| crate::iupac::same_with_dots(&b, d)))
}

/// The name without its one Ξ, that of the double bond to the nitrogen atom.
fn without_xi(name: &str) -> Option<String> {
    let Some(at) = name.find('\u{39e}') else { return Some(name.to_string()) };
    if name[at + 2..].contains('\u{39e}') {
        return None;
    }
    let (open, close) = (name[..at].rfind('(')?, at + name[at..].find(')')?);
    let left: Vec<&str> = name[open + 1..close].split(',').filter(|i| !i.contains('\u{39e}')).collect();
    Some(if left.is_empty() { format!("{}{}", &name[..open], name[close + 1..].trim_start_matches('-')) } else { format!("{}({}){}", &name[..open], left.join(","), &name[close + 1..]) })
}

/// The letters N of a name that are locants, each once, in their order.
fn n_locants(name: &str) -> Vec<String> {
    let mut out: Vec<String> = Vec::new();
    for run in name.split(['-', '(', '[', '{']).filter(|r| r.starts_with('N')) {
        for l in run.split(',').filter(|l| l.starts_with('N') && l.chars().skip(1).all(|c| "′″‴¹²³⁴⁵⁶⁷⁸⁹⁰".contains(c))) {
            if !out.iter().any(|x| x == l) {
                out.push(l.to_string());
            }
        }
    }
    out.sort_by_key(|l| place_of(l));
    out
}

/// The order of the locants N, N′, N¹, N¹′.
fn place_of(l: &str) -> (u32, usize) {
    let digits = l.chars().filter_map(|c| "⁰¹²³⁴⁵⁶⁷⁸⁹".chars().position(|x| x == c)).fold(0, |n, k| 10 * n + k as u32);
    (digits, l.chars().filter(|c| "′″‴".contains(*c)).count())
}

/// The locants written as small letters by a reader that takes a name in lower case.
fn capital_n(name: &str) -> String {
    let ch: Vec<char> = name.chars().collect();
    let mut out = String::with_capacity(name.len());
    for (i, &c) in ch.iter().enumerate() {
        let starts = i == 0 || matches!(ch[i - 1], '-' | '(' | '[' | '{' | ',');
        let ends = ch.get(i + 1).is_some_and(|c| matches!(c, '-' | ',' | '′' | '\'' | '″' | '¹' | '²' | '³' | '⁴' | '⁵' | '⁶' | '⁷' | '⁸' | '⁹'));
        out.push(if c == 'n' && starts && ends { 'N' } else if c == '\'' { '′' } else { c });
    }
    out
}

/// The neutral compound's name with the cationic suffix: "benzene-1,4-dicarboximidamide" gives
/// "benzene-1,4-bis(carboximidamidium)", and each unit of a multiplied one has its own.
fn with_cation_suffix(base: &str, count: usize) -> Option<String> {
    let inner = base.trim_end_matches([')', ']', '}']);
    let marks = &base[inner.len()..];
    let (neutral, cation) = SUFFIXES.iter().find(|s| inner.ends_with(s.0))?;
    let stem = &inner[..inner.len() - neutral.len()];
    if count > 1 && marks.is_empty() {
        let (few, many) = (crate::rules::MULT.get(count)?, crate::rules::MULT_COMPLEX.get(count)?);
        for word in ["carbox", ""] {
            if let Some(head) = stem.strip_suffix(word).and_then(|h| h.strip_suffix(few)) {
                return Some(format!("{head}{many}({word}{cation})"));
            }
        }
    }
    Some(format!("{stem}{cation}{marks}"))
}

/// The name with one more of the group on the nitrogen atom of that locant: "N-methyl…" gives
/// "N,N-dimethyl…".
fn one_more(name: &str, locant: &str, group: &str) -> Option<String> {
    let few = crate::rules::MULT;
    for (at, _) in name.match_indices(group) {
        // The locants and the number before it: "N,N′-di".
        let before = &name[..at];
        let (k, head) = (2..=6).rev().find_map(|k| before.strip_suffix(few[k]).filter(|_| !few[k].is_empty()).map(|h| (k, h))).unwrap_or((1, before));
        let Some(head) = head.strip_suffix('-') else { continue };
        let from = head.rfind(|c: char| !(c == 'N' || c == ',' || "′″‴¹²³⁴⁵⁶⁷⁸⁹⁰".contains(c))).map_or(0, |i| i + head[i..].chars().next().map_or(1, char::len_utf8));
        let mut locants: Vec<&str> = head[from..].split(',').filter(|l| !l.is_empty()).collect();
        if locants.len() != k || !locants.contains(&locant) {
            continue;
        }
        locants.push(locant);
        locants.sort_by_key(|l| place_of(l));
        return Some(format!("{}{}-{}{}", &name[..from], locants.join(","), few.get(k + 1)?, &name[at..]));
    }
    None
}

/// The name with one group fewer on that nitrogen atom, and the group.
fn one_less(name: &str, locant: &str) -> Option<(String, String)> {
    let few = crate::rules::MULT;
    let ch: Vec<(usize, char)> = name.char_indices().collect();
    let mut i = 0;
    let mut found: Vec<(String, String)> = Vec::new();
    while i < ch.len() {
        let start = ch[i].0;
        if ch[i].1 != 'N' || start > 0 && !name[..start].ends_with(['-', '(', '[', '{']) {
            i += 1;
            continue;
        }
        let run = name[start..].find('-').map(|k| start + k)?;
        let locants: Vec<&str> = name[start..run].split(',').collect();
        i = ch.iter().position(|x| x.0 > run).unwrap_or(ch.len());
        if !locants.iter().all(|l| l.starts_with('N')) || !locants.contains(&locant) {
            continue;
        }
        let rest = &name[run + 1..];
        let k = locants.len();
        let Some(word) = (if k == 1 { Some(rest) } else { rest.strip_prefix(few[k.min(few.len() - 1)]) }) else { continue };
        // (A group of one word, or one in marks.)
        let len = if word.starts_with(['(', '[']) {
            let mut depth = 0i32;
            word.char_indices().find(|&(_, c)| {
                depth += i32::from("([{".contains(c)) - i32::from(")]}".contains(c));
                depth == 0
            }).map(|(j, _)| j + 1)?
        } else {
            let Some(j) = word.find("yl") else { continue };
            j + 2
        };
        let group = word[..len].to_string();
        let mut left = locants.clone();
        let p = left.iter().position(|l| *l == locant)?;
        left.remove(p);
        let out = if left.is_empty() { format!("{}{}", &name[..start], word[len..].trim_start_matches('-')) } else { format!("{}{}-{}{word}", &name[..start], left.join(","), if left.len() == 1 { "" } else { few[left.len()] }) };
        found.push((out, group));
    }
    found.into_iter().next()
}

/// The structure of a name with one of the cationic suffixes, or of the usual name of an
/// amidinium ion, "acetamidinium".
pub(crate) fn read(name: &str) -> Option<Doc> {
    if !name.trim_end().trim_end_matches([')', ']', '}']).ends_with("ium") {
        return None;
    }
    let name = capital_n(name.trim());
    let name = name.as_str();
    let inner = name.trim_end_matches([')', ']', '}']);
    if OFF.with(|o| o.get()) || !inner.ends_with("ium") || name.contains(' ') {
        return None;
    }
    let marks = &name[inner.len()..];
    let (kind, base) = if let Some(h) = inner.strip_suffix("amidinium") {
        (Kind::Amidine, format!("{h}amidine{marks}"))
    } else {
        let (neutral, cation) = SUFFIXES.iter().find(|s| inner.ends_with(s.1))?;
        let kind = match *neutral {
            "imine" => Kind::Imine,
            "amide" => Kind::Amide,
            _ => Kind::Amidine,
        };
        let stem = &inner[..inner.len() - cation.len()];
        // "…bis(carboximidamidium)".
        let many = [("bis(", "di"), ("tris(", "tri"), ("tetrakis(", "tetra")].iter().find_map(|(m, few)| {
            let word = ["carbox", ""].into_iter().find(|w| stem.strip_suffix(w).is_some_and(|h| h.ends_with(m)))?;
            let head = stem.strip_suffix(word)?.strip_suffix(m)?;
            (marks == ")" || marks.starts_with(')')).then(|| format!("{head}{few}{word}{neutral}{}", &marks[1..]))
        });
        (kind, many.unwrap_or_else(|| format!("{stem}{neutral}{marks}")))
    };
    let plain = |n: &str| off(|| crate::names::name_to_structure(n)).filter(|d| d.fragments().len() == 1 && d.atoms.iter().all(|a| a.radical == 0));
    let sites = |d: &Doc| -> Vec<usize> { (0..d.atoms.len()).filter(|&n| d.atoms[n].charge == 0 && kind_of(d, n).is_some_and(|k| k.0 == kind)).collect() };
    let charged = |mut d: Doc| -> Option<Doc> {
        let at = sites(&d);
        // (As many as the name's suffixes: a group of the kind among the prefixes is not one.)
        let words = ["amido", "amoyl", "imino", "carbamimid", "imidoyl"].iter().any(|w| base.contains(w));
        if at.is_empty() || at.len() > 4 || at.len() > 1 && !["di", "bis", "tri", "tris", "tetra"].iter().any(|w| base.contains(w)) || words {
            return None;
        }
        for &n in &at {
            let h = d.implicit_h(n);
            d.atoms[n].charge = 1;
            d.atoms[n].hydrogens = Some((h.max(0) + 1) as u8);
        }
        Some(d)
    };
    // (With a group too many for the neutral compound, "N,N,N-trimethylbenzamide", none is read.)
    let count = |l: &str| base.split(['-', '(', '[', '{']).filter(|r| r.starts_with('N')).flat_map(|r| r.split(',')).filter(|x| *x == l).count();
    let room = if kind == Kind::Amide { 2 } else { 1 };
    // (The amino nitrogen atom of an amidine has room for two.)
    let over: Vec<String> = n_locants(&base).into_iter().filter(|l| count(l) > room && (kind != Kind::Amidine || l.contains('′'))).collect();
    if over.is_empty() {
        return charged(plain(&base)?);
    }
    let (mut less, mut group) = (base.clone(), String::new());
    for l in &over {
        let (n, g) = one_less(&less, l)?;
        if !group.is_empty() && g != group {
            return None;
        }
        (less, group) = (n, g);
    }
    let mut d = plain(&less)?;
    let at = sites(&d);
    if at.len() != over.len() {
        return None;
    }
    let group = group.strip_prefix('(').and_then(|g| g.strip_suffix(')')).unwrap_or(&group).to_string();
    let g = crate::formats::parse_smiles(&crate::iupac::group_fragment(&group)?).ok()?;
    for n in at {
        let from = d.atoms.len();
        d.atoms.extend(g.atoms.iter().cloned());
        for b in &g.bonds {
            let mut nb = b.clone();
            nb.a += from;
            nb.b += from;
            d.bonds.push(nb);
        }
        d.add_bond(n, from, 1, Default::default())?;
        d.atoms[n].charge = 1;
        d.atoms[n].hydrogens = Some(0);
        d.atoms[from].hydrogens = None;
    }
    crate::formats::parse_smiles(&crate::formats::write_smiles(&d)).ok()
}

/// Whether the name has an ending that is read here before the older ways are tried.
pub(crate) fn is_one(name: &str) -> bool {
    let inner = name.trim_end().trim_end_matches([')', ']', '}']);
    ["iminium", "amidium", "amidinium"].iter().any(|w| inner.ends_with(w))
}
