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

/// Whether the neutral compound is named or read at this moment.
pub(crate) fn is_off() -> bool {
    OFF.with(|o| o.get())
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
        // (Oxygen may be there as well: "N-methoxy-N-methylmethaniminium".)
        let held = |x: usize| order(d, n, x) == 1 && d.atoms[x].charge == 0 && matches!(d.atoms[x].el, 6 | 8);
        if !carbon(c) || nb.iter().any(|&x| x != c && !held(x)) {
            return None;
        }
        let rest: Vec<usize> = d.neighbors(c).into_iter().filter(|&x| x != n).collect();
        if rest.iter().any(|&x| order(d, c, x) != 1) {
            return None;
        }
        // (An imine of a ring keeps its suffix whatever the ring atoms beside it are.)
        if crate::iupac::atom_in_ring(d, c) {
            return Some((Kind::Imine, c));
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
    let mut other: Option<String> = None;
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
        let groups: Vec<(Option<String>, Vec<usize>)> = d
            .neighbors(n)
            .into_iter()
            .filter(|&x| x != c)
            .map(|x| {
                let (_, side) = crate::iupac::sides_of(d, n, x)?;
                let mut g = d.extract(&Selection { atoms: side.iter().copied().collect(), ..Default::default() });
                g.atoms[side.iter().filter(|&&i| i < x).count()].radical = 1;
                Some((crate::iupac::name_part(d, &g, &side), side))
            })
            .collect::<Option<_>>()?;
        match (0..groups.len()).find(|&k| groups[k].0.is_some() && groups.iter().skip(k + 1).any(|g| g.0 == groups[k].0)) {
            Some(k) => {
                extra.push(groups[k].0.clone()?);
                gone.extend(groups[k].1.iter().copied());
            }
            // Of two unlike groups on an imine's nitrogen atom one is handed over by its name:
            // "N-ethyl-N-methylcyclohexaniminium".
            None if sites.len() == 1 && kinds[0] == Kind::Imine && groups.len() == 2 => {
                // (One on carbon, as a group on oxygen has another name as a radical.)
                let second = d.neighbors(n).into_iter().filter(|&x| x != c).nth(1)?;
                let k = usize::from(d.atoms[second].el == 6);
                other = Some(groups[k].0.clone()?);
                gone.extend(groups[k].1.iter().copied());
            }
            None => return None,
        }
    }
    // (All of them, or none.)
    if !extra.is_empty() && (extra.len() != sites.len() || extra.iter().any(|g| *g != extra[0])) {
        return None;
    }
    // (By its own name; and where a group senior to the ion's is in the way, "6-(dimethylamino)-
    // N,N-dimethyl-3H-xanthen-3-iminium", by the name that has the ion's group as its suffix.)
    let named = |alone: bool| off(|| {
        let name = |x: &Doc, ns: &[usize]| if alone { crate::iupac::name_with_suffix_on(x, ns) } else { crate::iupac::structure_to_name(x) };
        if gone.is_empty() {
            crate::iupac::with_letters_of(d, &plain, || name(&plain, &sites))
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
            let ns: Vec<usize> = sites.iter().map(|&n| now(n)).collect();
            if let Some(g) = &other {
                let kept: Vec<usize> = (0..plain.atoms.len()).filter(|i| !gone.contains(i)).collect();
                return crate::iupac::with_more_on_n(less.atoms.len(), ns[0], g, || crate::iupac::name_part_by(d, &less, &kept, |x| name(x, &ns)));
            }
            name(&less, &ns)
        }
    });
    let finished = |base: String| -> Option<String> {
        let bases = if extra.is_empty() { vec![base] } else { without_xi(&base) };
        let mut ways: Vec<String> = Vec::new();
        for base in &bases {
            let ion = with_cation_suffix(base, sites.len())?;
            match extra.first() {
                None => ways.push(ion),
                Some(g) if extra.len() == 1 => ways.extend(n_locants(&ion).iter().rev().filter_map(|l| one_more(&ion, l, g))),
                Some(g) => ways.extend(n_locants(&ion).iter().try_fold(ion.clone(), |n, l| one_more(&n, l, g))),
            }
        }
        ways.into_iter()
            .map(|w| crate::iupac::nest_enclosures(&w))
            .filter(|w| crate::iupac::stated_descriptors(w) == crate::iupac::descriptor_count(d))
            .find(|w| read(&crate::iupac::without_descriptors(w)).is_some_and(|b| crate::iupac::same_with_dots(&b, d)))
    };
    named(false).and_then(finished).or_else(|| named(true).and_then(finished))
}

/// The name without the Ξ of the double bond to the nitrogen atom. Of several it is the one with
/// the number of the suffix, "(1Ξ,2Ξ)-…prop-2-en-1-imine"; and where that has none, the bond has
/// no two forms and the name stays as it is. The likeliest comes first.
fn without_xi(name: &str) -> Vec<String> {
    let less = |at: usize| -> Option<String> {
        let (open, close) = (name[..at].rfind('(')?, at + name[at..].find(')')?);
        let from = name[..at].rfind(['(', ',']).map_or(0, |i| i + 1);
        let left: Vec<&str> = name[open + 1..close].split(',').scan(open + 1, |p, i| {
            let here = *p;
            *p += i.len() + 1;
            Some((here, i))
        }).filter(|x| x.0 != from).map(|x| x.1).collect();
        Some(if left.is_empty() { format!("{}{}", &name[..open], name[close + 1..].trim_start_matches('-')) } else { format!("{}({}){}", &name[..open], left.join(","), &name[close + 1..]) })
    };
    let marks: Vec<usize> = name.match_indices('\u{39e}').map(|m| m.0).collect();
    // The number of the suffix: "…-1-imine", "…-10(5H)-imine".
    let stem = name.strip_suffix("imine").and_then(|s| s.strip_suffix('-'));
    let stem = stem.map(|s| if s.ends_with("H)") { &s[..s.rfind('(').unwrap_or(s.len())] } else { s });
    let own = stem.map(|s| format!("{}\u{39e}", &s[s.rfind('-').map_or(0, |i| i + 1)..]));
    let of_suffix = |at: usize| {
        let item = &name[name[..at].rfind(['(', ',']).map_or(0, |i| i + 1)..at + 2];
        own.as_deref().map_or(item == "\u{39e}", |o| item == o)
    };
    let mut out: Vec<String> = marks.iter().filter(|&&at| of_suffix(at)).take(1).filter_map(|&at| less(at)).collect();
    if let [at] = marks[..] {
        out.extend(less(at));
    }
    out.push(name.to_string());
    out.dedup();
    out
}

/// A locant on a nitrogen atom: N, N′, N¹, N′¹.
fn on_nitrogen(l: &str) -> bool {
    l.starts_with('N') && l.chars().skip(1).all(|c| "′″‴¹²³⁴⁵⁶⁷⁸⁹⁰".contains(c))
}

/// A locant on the parent: 4, 10a, 3′.
fn on_parent(l: &str) -> bool {
    l.starts_with(|c: char| c.is_ascii_digit()) && l.chars().all(|c| c.is_ascii_digit() || c.is_ascii_lowercase() || "′″‴".contains(c))
}

/// Where the runs of locants with one on a nitrogen atom start and end, "N", "N,N′", "N,N,4":
/// those outside all marks first, as the suffix is there too.
fn runs(name: &str) -> Vec<(usize, usize, i32)> {
    let mut out: Vec<(usize, usize, i32)> = Vec::new();
    let (mut depth, mut first) = (0, true);
    for (i, c) in name.char_indices() {
        if first && c == 'N' {
            if let Some(end) = name[i..].find('-').map(|k| i + k) {
                if name[i..end].split(',').all(|l| on_nitrogen(l) || on_parent(l)) {
                    out.push((i, end, depth));
                }
            }
        }
        depth += i32::from("([{".contains(c)) - i32::from(")]}".contains(c));
        first = "-([{".contains(c);
    }
    out.sort_by_key(|r| r.2);
    out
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
/// "N,N-dimethyl…", "N,4-dimethyl…" gives "N,N,4-trimethyl…", and "N-(propan-2-yl)…" gives
/// "N,N-di(propan-2-yl)…".
fn one_more(name: &str, locant: &str, group: &str) -> Option<String> {
    let (few, many) = (crate::rules::MULT, crate::rules::MULT_COMPLEX);
    let word = group.chars().all(|c| c.is_ascii_lowercase());
    for (at, _) in name.match_indices(group) {
        let after = &name[at + group.len()..];
        let enclosed = name[..at].ends_with(['(', '[', '{']) && after.starts_with([')', ']', '}']);
        if !enclosed && !word {
            continue;
        }
        // The locants and the number before it: "N,N′-di".
        let (before, after) = if enclosed { (&name[..at - 1], &after[1..]) } else { (&name[..at], after) };
        let (k, head) = (2..=12).rev().find_map(|k| [few[k], many[k]].iter().find_map(|m| before.strip_suffix(m)).map(|h| (k, h))).unwrap_or((1, before));
        let Some(head) = head.strip_suffix('-') else { continue };
        let from = head.rfind(['-', '(', '[', '{', ')', ']', '}']).map_or(0, |i| i + 1);
        let mut locants: Vec<&str> = head[from..].split(',').collect();
        if locants.len() != k || !locants.contains(&locant) || !locants.iter().all(|l| on_nitrogen(l) || on_parent(l)) {
            continue;
        }
        locants.push(locant);
        // (Those of the parent stay in their order behind the letters.)
        locants.sort_by_key(|l| if on_nitrogen(l) { (0, place_of(l)) } else { (1, (0, 0)) });
        let group = if word && !crate::iupac::numeral_word(group) { format!("{}{group}", few.get(k + 1)?) } else { format!("{}({group})", crate::iupac::mult_enclosed(k + 1, group)) };
        return Some(format!("{}{}-{group}{after}", &name[..from], locants.join(",")));
    }
    None
}

/// The name with one group fewer on that nitrogen atom, and the group.
fn one_less(name: &str, locant: &str) -> Option<(String, String)> {
    let (few, many): (&[&str], &[&str]) = (&crate::rules::MULT, &crate::rules::MULT_COMPLEX);
    let mut found: Vec<(String, String)> = Vec::new();
    for (start, run, _) in runs(name) {
        let locants: Vec<&str> = name[start..run].split(',').collect();
        if !locants.contains(&locant) {
            continue;
        }
        let rest = &name[run + 1..];
        let k = locants.len();
        let Some((word, few)) = (if k == 1 { Some((rest, few)) } else { [few, many].into_iter().find_map(|m| rest.strip_prefix(m[k.min(m.len() - 1)]).map(|w| (w, m))) }) else { continue };
        // (A group of one word, or one in marks.)
        let len = if word.starts_with(['(', '[', '{']) {
            let mut depth = 0i32;
            word.char_indices().find(|&(_, c)| {
                depth += i32::from("([{".contains(c)) - i32::from(")]}".contains(c));
                depth == 0
            }).map(|(j, _)| j + 1)?
        } else {
            // (In "N-methoxy-N-methyl…" the first group has another end, and the second goes.)
            let Some(j) = word.find("yl").filter(|&j| !word[..j].trim_start_matches("tert-").contains('-')) else { continue };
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
    if is_off() || !inner.ends_with("ium") || name.contains(' ') {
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
    let count = |l: &str, inside: bool| base.split(['-', '(', '[', '{']).filter(|r| r.starts_with('N') && inside).flat_map(|r| r.split(',')).filter(|x| *x == l).count().max(runs(&base).iter().filter(|r| r.2 == 0).flat_map(|r| base[r.0..r.1].split(',')).filter(|x| *x == l).count());
    let room = if kind == Kind::Amide { 2 } else { 1 };
    // (The amino nitrogen atom of an amidine has room for two. The locants inside marks belong to
    // the suffix only where none outside them has a group too many.)
    let too_many = |inside: bool| -> Vec<String> { n_locants(&base).into_iter().filter(|l| count(l, inside) > room && (kind != Kind::Amidine || l.contains('′'))).collect() };
    let mut over = too_many(false);
    if over.is_empty() {
        over = too_many(true);
    }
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
    let group = group.strip_prefix(['(', '[', '{']).and_then(|g| g.strip_suffix([')', ']', '}'])).unwrap_or(&group).to_string();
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
