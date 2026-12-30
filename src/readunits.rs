//! Like units on a centre, and esters of diols, in the spellings of ChemDraw and of papers:
//! "[1,1'-biphenyl]-4,4'-diyldimethanol", "2,2'-(benzylazanediyl)diethanol", "((4-hydroxy-
//! butyl)azanediyl)bis(hexane-6,1-diyl) bis(2-hexyldecanoate)" (P-15.3, P-65.6.3.3.2.2).
//!
//! The centre and the unit are read each by itself, under a name with a halogen where the two
//! are joined ("2-iodoethanol"), and put together at those places. The names that state a
//! configuration are left alone: a letter is that of the whole compound.

use crate::doc::Doc;
use crate::formats;
use crate::readmore::Reader;

/// A part of a compound with the halogen atoms that stand for its open ends, in the order of
/// the places the name gives, and the atoms to take away in the end.
struct Piece {
    d: Doc,
    ends: Vec<usize>,
    gone: Vec<usize>,
}

const MARKS: [(&str, u8); 3] = [("iodo", 53), ("bromo", 35), ("chloro", 17)];

fn smiles(s: &str, n: usize) -> Option<Piece> {
    piece(formats::parse_smiles(s).ok()?, n)
}

/// A drawing whose first `n` marking halogens are its ends.
fn piece(d: Doc, n: usize) -> Option<Piece> {
    let d = formats::expand_labels(&d);
    let mut ends = Vec::new();
    for (_, el) in &MARKS[..n] {
        let on: Vec<usize> = (0..d.atoms.len()).filter(|&a| d.atoms[a].el == *el).collect();
        let [a] = on[..] else { return None };
        if d.neighbors(a).len() != 1 || d.fragments().len() != 1 {
            return None;
        }
        ends.push(a);
    }
    Some(Piece { d, ends, gone: Vec::new() })
}

/// Joins `other` by its first end to the end `k` of a piece; the other's further ends take the
/// place of that end.
fn join(p: &mut Piece, k: usize, other: &Piece) -> Option<()> {
    let base = p.d.atoms.len();
    let (a, b) = (p.ends[k], *other.ends.first()?);
    let (x, y) = (p.d.neighbors(a)[0], other.d.neighbors(b)[0]);
    // (Two oxygen atoms in a row: a name with an "oxy" too many, no peroxide.)
    if p.d.atoms[x].el == 8 && other.d.atoms[y].el == 8 {
        return None;
    }
    p.d.merge(&other.d, egui::vec2(crate::doc::BOND_LEN * 7.0 * (base as f32), 0.0));
    p.d.bonds.push(crate::doc::Bond { a: x, b: base + y, order: 1, stereo: Default::default(), dbl: Default::default(), color: None, extra: None });
    p.gone.push(a);
    p.gone.push(base + b);
    p.gone.extend(other.gone.iter().map(|g| base + g));
    p.ends.splice(k..=k, other.ends[1..].iter().map(|e| base + e));
    Some(())
}

/// The compound without the marking atoms, laid out anew.
fn finished(mut p: Piece) -> Option<Doc> {
    if !p.ends.is_empty() {
        return None;
    }
    p.d.remove_atoms(&p.gone.iter().copied().collect());
    let d = crate::readusual::redrawn(&p.d)?;
    (d.fragments().len() == 1).then_some(d)
}

/// The text without the marks around all of it.
fn bare(t: &str) -> &str {
    let t = t.trim();
    if t.starts_with(['(', '[', '{']) && crate::readwords::level_end(t, 1) + 1 == t.len() { bare(&t[1..t.len() - 1]) } else { t }
}

/// "…bis(X)", "…di(X)": what stands before the multiplying prefix and inside its marks.
fn multiplied(t: &str) -> Option<(&str, usize, &str)> {
    if !t.ends_with([')', ']', '}']) {
        return None;
    }
    let mut depth = 0i32;
    let open = t.char_indices().rev().find_map(|(i, c)| {
        match c {
            ')' | ']' | '}' => depth += 1,
            '(' | '[' | '{' => depth -= 1,
            _ => {}
        }
        (depth == 0).then_some(i)
    })?;
    let head = &t[..open];
    let (head, n) = [("tris", 3), ("bis", 2), ("tri", 3), ("di", 2)].into_iter().find_map(|(m, n)| head.strip_suffix(m).map(|h| (h, n)))?;
    Some((head, n, &t[open + 1..t.len() - 1]))
}

/// Links of one piece, from the inner side ("I") to the outer one ("Br").
const LINKS: &[(&str, &str)] = &[
    ("oxy", "IOBr"),
    ("sulfanediyl", "ISBr"),
    ("thio", "ISBr"),
    ("disulfanediyl", "ISSBr"),
    ("selanediyl", "I[Se]Br"),
    ("sulfonyl", "IS(=O)(=O)Br"),
    ("sulfinyl", "IS(=O)Br"),
    ("carbonyl", "IC(=O)Br"),
    ("azanediyl", "INBr"),
    ("imino", "INBr"),
    ("methylene", "ICBr"),
    ("ethylene", "ICCBr"),
    ("trimethylene", "ICCCBr"),
    ("tetramethylene", "ICCCCBr"),
    ("isopropylidene", "IC(C)(C)Br"),
    ("(1-methylethylidene)", "IC(C)(C)Br"),
    ("hexafluoroisopropylidene", "IC(C(F)(F)F)(C(F)(F)F)Br"),
    ("4,4'-isopropylidenediphenoxy", "IOc1ccc(cc1)C(C)(C)c1ccc(cc1)OBr"),
    ("4,4'-isopropylidenediphenyl-1,1'-diyl", "Ic1ccc(cc1)C(C)(C)c1ccc(cc1)Br"),
    ("p-phenylene", "Ic1ccc(cc1)Br"),
    ("m-phenylene", "Ic1cccc(c1)Br"),
    ("o-phenylene", "Ic1ccccc1Br"),
    ("ethyne-1,2-diyl", "IC#CBr"),
    ("terephthaloyl", "IC(=O)c1ccc(cc1)C(=O)Br"),
    ("isophthaloyl", "IC(=O)c1cccc(c1)C(=O)Br"),
    ("phthaloyl", "IC(=O)c1ccccc1C(=O)Br"),
    ("oxalyl", "IC(=O)C(=O)Br"),
    ("malonyl", "IC(=O)CC(=O)Br"),
    ("succinyl", "IC(=O)CCC(=O)Br"),
    ("glutaryl", "IC(=O)CCCC(=O)Br"),
    ("adipoyl", "IC(=O)CCCCC(=O)Br"),
    ("sebacoyl", "IC(=O)CCCCCCCCC(=O)Br"),
];

/// A link by itself: a word of the table, "(4-hydroxybutyl)azanediyl", "hexane-6,1-diyl",
/// "2-methyl-1,4-phenylene", "2,2'-dimethoxy[1,1'-biphenyl]-5,5'-diyl"; with three ends
/// "nitrilo", "benzene-1,3,5-triyl".
fn link(t: &str, n: usize, reader: Reader) -> Option<Piece> {
    let t = bare(t);
    let low = t.to_ascii_lowercase();
    if n == 3 {
        if low == "nitrilo" {
            return smiles("IN(Br)Cl", 3);
        }
        let (parent, locs) = low.strip_suffix("-triyl")?.rsplit_once('-').map(|(p, l)| (&t[..p.len()], l.to_string()))?;
        let at: Vec<&str> = locs.split(',').collect();
        let [a, b, c] = at[..] else { return None };
        return piece(reader(&placed(&format!("{a}-iodo-{b}-bromo-{c}-chloro"), parent))?, 3);
    }
    if let Some((_, s)) = LINKS.iter().find(|l| l.0 == low) {
        return smiles(s, 2);
    }
    // A nitrogen atom with a group of its own.
    if let Some(g) = low.strip_suffix("azanediyl").or_else(|| low.strip_suffix("imino")) {
        let gs = crate::readwords::groups_of(bare(g))?;
        let [g] = &gs[..] else { return None };
        // (The group's halogens would be taken for the ends.)
        return if g.contains('I') || g.contains("Br") { None } else { smiles(&format!("IN(Br){g}"), 2) };
    }
    if let Some(h) = low.strip_suffix("phenylene") {
        let h = h.strip_suffix('-')?;
        let (subs, locs) = h.rsplit_once('-').unwrap_or(("", h));
        let (a, b) = locs.split_once(',')?;
        return piece(reader(&placed(&format!("{a}-iodo-{b}-bromo"), &format!("{}benzene", &t[..subs.len()])))?, 2);
    }
    let h = low.strip_suffix("-diyl")?;
    let (parent, locs) = h.rsplit_once('-')?;
    let (a, b) = locs.split_once(',')?;
    // ("methylethane-2,1-diyl": a group without its place.)
    // ("oxydecane-10,1-diyl": two links.)
    let two = ["oxy", "sulfanediyl", "sulfonyl", "carbonyl", "azanediyl", "imino"].iter().any(|l| parent.starts_with(l)) || parent.starts_with("thio") && !["thioph", "thiox", "thiop", "thiom", "thiochrom"].iter().any(|r| parent.starts_with(r));
    if two || !crate::readmore::is_locant(a) || !crate::readmore::is_locant(b) || unplaced(parent) {
        return None;
    }
    piece(reader(&placed(&format!("{a}-iodo-{b}-bromo"), &t[..parent.len()]))?, 2)
}

/// Whether a parent's name begins with a group that has no number.
fn unplaced(parent: &str) -> bool {
    let bare = ["di", "tri", "tetra", "per"].iter().find_map(|m| parent.strip_prefix(m)).unwrap_or(parent);
    ["methyl", "ethyl", "propyl", "butyl", "phenyl", "benzyl", "fluoro", "chloro", "hydroxy", "methoxy", "ethoxy", "phenoxy", "nitro", "amino", "oxo", "cyano"].iter().any(|g| bare.starts_with(g)) && !bare.starts_with("methylen") && !bare.starts_with("ethylen")
}

/// Marking prefixes before a parent's name.
fn placed(marks: &str, parent: &str) -> String {
    let apart = parent.starts_with(|c: char| c.is_ascii_digit() || matches!(c, '(' | '[' | '{') || c.is_ascii_uppercase());
    // ("1-iodo-3-bromo-2-hydroxypropane", "…bromo[1,1'-biphenyl]".)
    if apart && !parent.starts_with('[') { format!("{marks}-{parent}") } else { format!("{marks}{parent}") }
}

/// An arm between the centre and a unit, "oxydecane-10,1-diyl", "(oxy)(ethane-2,1-diyl)":
/// its links one after another from the centre out.
fn arm(t: &str, reader: Reader) -> Option<Vec<Piece>> {
    let t = bare(t);
    if let Some(p) = link(t, 2, reader) {
        return Some(vec![p]);
    }
    let low = t.to_ascii_lowercase();
    if t.starts_with(['(', '[', '{']) {
        let end = crate::readwords::level_end(t, 1);
        let mut all = arm(t.get(1..end)?, reader)?;
        all.extend(arm(t.get(end + 1..)?.trim_start_matches('-'), reader)?);
        return Some(all);
    }
    // "4,1-phenyleneoxy", "p-phenylenethio": the ring first, then the atom.
    for end in ["oxy", "thio", "sulfanediyl", "sulfonyl", "carbonyl", "imino", "azanediyl", "methylene"] {
        if let Some(h) = low.strip_suffix(end).filter(|h| h.ends_with("ene") || h.ends_with("yl")) {
            if let Some(p) = link(&t[..h.len()], 2, reader) {
                return Some(vec![p, link(end, 2, reader)?]);
            }
        }
    }
    let (word, _) = LINKS.iter().filter(|l| low.starts_with(l.0) && low.len() > l.0.len()).max_by_key(|l| l.0.len())?;
    let mut all = vec![link(word, 2, reader)?];
    all.extend(arm(t[word.len()..].trim_start_matches('-'), reader)?);
    Some(all)
}

/// A centre with its arms: "oxybis(ethane-2,1-diyl)", "[ethane-1,2-diylbis(oxy)]bis(…)".
fn centre(t: &str, n: usize, reader: Reader) -> Option<Piece> {
    let t = bare(t);
    if let Some((inner, k, a)) = multiplied(t).filter(|m| m.1 == n) {
        if inner.is_empty() {
            return None;
        }
        let mut p = centre(inner, k, reader)?;
        let arms = arm(a, reader)?;
        for e in 0..k {
            for l in &arms {
                join(&mut p, e, l)?;
            }
        }
        return Some(p);
    }
    // "1,4-phenylenedioxy", "ethylenedioxy", "ethylenedithio": an atom at both ends.
    if n == 2 {
        for (end, atom) in [("dioxy", "oxy"), ("dithio", "thio"), ("diimino", "imino"), ("dicarbonyl", "carbonyl"), ("disulfonyl", "sulfonyl")] {
            let Some(h) = t.to_ascii_lowercase().strip_suffix(end).map(str::len).filter(|&h| h > 0) else { continue };
            let mut p = link(&t[..h], 2, reader)?;
            let l = link(atom, 2, reader)?;
            for e in 0..2 {
                join(&mut p, e, &l)?;
            }
            return Some(p);
        }
    }
    link(t, n, reader)
}

/// Whether the names of halogens or of a configuration stand in the way.
fn clear(name: &str) -> bool {
    let low = name.to_ascii_lowercase();
    !["iod", "brom", "deuter", "λ", "²", "-d-", "-l-"].iter().any(|w| low.contains(w)) && !crate::iupac::states_configuration(name) && !["cis-", "trans-", "rac-", "D-", "L-", "R)", "S)", "E)", "Z)"].iter().any(|w| name.contains(w))
}

/// "2,2'-(benzylazanediyl)diethanol", "[1,1'-biphenyl]-4,4'-diyldimethanol", "4,4',4''-(…triyl)
/// tris(…)": units with a place of their own on a centre.
pub(crate) fn units(name: &str, reader: Reader) -> Option<Doc> {
    if !clear(name) || name.len() > 400 {
        return None;
    }
    let ws = crate::readmore::words(name);
    // "dimethyl 2,2'-(benzylazanediyl)diacetate": one group for each of the units.
    let (group, w) = match &ws[..] {
        [w] => (None, w),
        [g, w] if w.to_ascii_lowercase().trim_end_matches([')', ']']).ends_with("ate") => {
            let g = g.strip_prefix("di-").or_else(|| g.strip_prefix("di")).map(str::to_string).or_else(|| g.strip_prefix("bis(").and_then(|x| x.strip_suffix(')')).map(|x| format!("({x})")))?;
            (Some(g), w)
        }
        _ => return None,
    };
    let low = w.to_ascii_lowercase();
    // The unit: after "di", "bis(" that follows the centre outside all marks.
    let (place, body) = match crate::readmore::lead(w) {
        Some((at, rest)) if (2..=3).contains(&at.len()) && at[1].ends_with('\'') => {
            let l = at[0].clone();
            if !at.iter().enumerate().all(|(k, x)| x.trim_end_matches('\'') == l && x.len() == l.len() + k) {
                return None;
            }
            (Some(l), rest)
        }
        _ => (None, w.as_str()),
    };
    let from = w.len() - body.len();
    let mut depth = 0i32;
    for (i, c) in low[from..].char_indices() {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            _ => {}
        }
        if depth != 0 || i == 0 {
            continue;
        }
        let i = from + i;
        let Some((n, m)) = [("tris(", 3), ("bis(", 2), ("tri", 3), ("di", 2)].into_iter().find_map(|(m, n)| low[i..].starts_with(m).then_some((n, m))) else { continue };
        let core = &w[from..i];
        if !(core.ends_with([')', ']', '}']) || low[..i].ends_with("yl")) || low[i..].starts_with("diyl") || low[i..].starts_with("triyl") {
            continue;
        }
        let unit = if m.ends_with('(') { w[i + m.len()..].strip_suffix(')') } else { Some(bare(&w[i + m.len()..])) };
        let Some(unit) = unit else { continue };
        let Some(p) = centre(core, n, reader) else { continue };
        // Without a place the unit has one only: "…diyldimethanol".
        let marked = match &place {
            Some(l) => format!("{l}-iodo{}{unit}", if unit.starts_with(|c: char| c.is_ascii_digit() || c.is_ascii_uppercase() || "([{".contains(c)) { "-" } else { "" }),
            None if ["methanol", "methanamine", "methanethiol", "acetic acid", "acetonitrile", "benzene", "cyclohexane"].contains(&unit) => format!("iodo{unit}"),
            None => continue,
        };
        let marked = match &group {
            Some(g) if n == 2 => format!("{g} {marked}"),
            Some(_) => continue,
            None => marked,
        };
        // (An acid's own group on each unit: none is left as an ion.)
        let one = piece(reader(&marked).filter(|d| d.atoms.iter().map(|a| a.charge as i32).sum::<i32>() == 0)?, 1)?;
        let mut p = p;
        for _ in 0..n {
            join(&mut p, 0, &one)?;
        }
        return finished(p);
    }
    None
}

/// Esters and isocyanates of diols with long arms, "1,4-phenylenebis(oxydecane-10,1-diyl)
/// diacrylate", "oxybis(ethane-2,1-diyl) bis(4-methylbenzenesulfonate)", and those of diacids
/// with another alcohol on their other ends, "dimethyl ethane-1,2-diyl dibutanedioate".
pub(crate) fn esters(name: &str, reader: Reader) -> Option<Doc> {
    if !clear(name) || name.len() > 400 {
        return None;
    }
    let ws = crate::readmore::words(name);
    let (acid, groups) = ws.split_last()?;
    let small = acid.to_ascii_lowercase();
    let is_link = |w: &str| {
        let b = w.to_ascii_lowercase();
        let b = b.trim_end_matches([')', ']', '}']);
        b.ends_with("diyl") || b.ends_with("ylene") || b.ends_with("triyl")
    };
    // The letters of thio esters: "O,O'-(ethane-1,2-diyl) diethanethioate".
    let (letter, first) = match groups.first()? {
        g if g.starts_with("O,O'-") => ("O-", &g[5..]),
        g if g.starts_with("S,S'-") => ("S-", &g[5..]),
        // "1,1'-(butane-1,4-diyl) dimethanesulfonate": the places of acids of one carbon atom.
        g if g.starts_with("1,1'-(") && small == "dimethanesulfonate" => ("", &g[5..]),
        g => ("", g.as_str()),
    };
    let ester_group = |a: &str, group: &str| -> Option<Piece> {
        // The ester with a methyl group on the acid's atom, which goes away: the atom's end.
        let d = formats::expand_labels(&reader(&format!("{letter}{group} {a}")).or_else(|| crate::readmore::read(&format!("{letter}{group} {a}"), reader))?);
        let on: Vec<(usize, usize)> = (0..d.atoms.len())
            .filter_map(|o| {
                let nb = d.neighbors(o);
                let [x, y] = nb[..] else { return None };
                let methyl = |c: usize| d.atoms[c].el == 6 && d.neighbors(c).len() == 1;
                let (m, c) = if methyl(x) { (x, y) } else if methyl(y) { (y, x) } else { return None };
                let acidic = d.neighbors(c).iter().any(|&z| z != o && d.find_bond(c, z).is_some_and(|k| d.bonds[k].order == 2) && matches!(d.atoms[z].el, 8 | 16));
                (matches!(d.atoms[o].el, 8 | 16) && acidic).then_some((m, o))
            })
            .collect();
        let [(m, _)] = on[..] else { return None };
        Some(Piece { d, ends: vec![m], gone: Vec::new() })
    };
    let count = |a: &str| -> Option<(usize, String)> {
        for (m, n) in [("bis(", 2), ("tris(", 3), ("bis[", 2), ("tris[", 3)] {
            if a.to_ascii_lowercase().starts_with(m) && a.ends_with([')', ']']) {
                return Some((n, a[m.len()..a.len() - 1].to_string()));
            }
        }
        // ("1,4-phenylene dichloroacetate": two of chloroacetic acid, or one of dichloroacetic
        // acid for two places: neither is said.)
        const GROUPS: &[&str] = &["fluoro", "chloro", "bromo", "iodo", "methyl", "ethyl", "propyl", "phenyl", "nitro", "amino", "hydroxy", "cyano", "methoxy", "ethoxy", "phenoxy", "benzyl"];
        [("di", 2), ("tri", 3)].into_iter().find_map(|(m, n)| a.strip_prefix(m).filter(|r| !GROUPS.iter().any(|g| r.starts_with(g))).map(|r| (n, bare(r).to_string())))
    };
    if groups.len() == 1 && is_link(first) {
        let (n, one) = count(acid)?;
        let other = match one.as_str() {
            "isocyanate" => smiles("IN=C=O", 1)?,
            "isothiocyanate" => smiles("IN=C=S", 1)?,
            a if small.trim_end_matches([')', ']']).ends_with("ate") => ester_group(a, "methyl")?,
            _ => return None,
        };
        let mut p = centre(first, n, reader)?;
        for _ in 0..n {
            join(&mut p, 0, &other)?;
        }
        return finished(p);
    }
    // "dimethyl ethane-1,2-diyl dibutanedioate", "ethane-1,2-diyl dimethyl bis(carbonate)": the
    // diacid has one group of each kind on its two like ends.
    if groups.len() == 2 && letter.is_empty() {
        let (link_word, other) = if is_link(&groups[0]) { (&groups[0], &groups[1]) } else { (&groups[1], &groups[0]) };
        let (n, one) = count(acid)?;
        let alkyl = other.to_ascii_lowercase();
        let alkyl = alkyl.strip_prefix("di").or_else(|| alkyl.strip_prefix("bis(").and_then(|x| x.strip_suffix(')')))?.trim_start_matches('-');
        const LIKE: &[&str] = &["carbonate", "oxalate", "malonate", "succinate", "glutarate", "adipate", "phthalate", "isophthalate", "terephthalate", "propanedioate", "butanedioate", "pentanedioate", "hexanedioate", "heptanedioate", "octanedioate", "nonanedioate", "decanedioate"];
        if n != 2 || !is_link(link_word) || !LIKE.contains(&one.as_str()) || acid.starts_with("dicarbonate") {
            return None;
        }
        // The diester with a methyl group for the diol's side, or both for a dimethyl ester.
        let d = formats::expand_labels(&reader(&format!("dimethyl {one}"))?);
        let methyls: Vec<usize> = (0..d.atoms.len()).filter(|&c| d.atoms[c].el == 6 && d.neighbors(c).len() == 1 && d.atoms[d.neighbors(c)[0]].el == 8).collect();
        let [a, b] = methyls[..] else { return None };
        let half = Piece { d, ends: vec![a, b], gone: Vec::new() };
        let gs = crate::readwords::groups_of(alkyl)?;
        let [g] = &gs[..] else { return None };
        let mut p = centre(link_word, 2, reader)?;
        for _ in 0..2 {
            // (The half's further end takes the place of the end just joined.)
            join(&mut p, 0, &half)?;
            let group = smiles(&format!("I{g}"), 1)?;
            join(&mut p, 0, &group)?;
        }
        return finished(p);
    }
    None
}

/// The usual names of the ring made by a methylenedioxy or ethylenedioxy group on two places
/// of a ring: "3,4-(methylenedioxy)aniline", "3,4-ethylenedioxythiophene". Read with two
/// halogens at the places, which are then the two oxygen atoms, with the chain between them.
pub(crate) fn dioxy_ring(name: &str, reader: Reader) -> Option<Doc> {
    let low = name.to_ascii_lowercase();
    if low.len() != name.len() || ["iod", "brom"].iter().any(|w| low.contains(w)) {
        return None;
    }
    let (word, chain) = [("(methylenedioxy)", 1), ("methylenedioxy", 1), ("(ethylenedioxy)", 2), ("ethylenedioxy", 2)].into_iter().find(|w| low.contains(w.0))?;
    let mut text = String::new();
    let mut from = 0;
    let mut count = 0;
    for (k, _) in low.match_indices(word) {
        // The two places before it, next to each other.
        let head = low[..k].strip_suffix('-')?;
        let l = head.len() - head.trim_end_matches(|c: char| c.is_ascii_digit() || matches!(c, ',' | '\'')).len();
        let (a, b) = head[head.len() - l..].split_once(',')?;
        if a.is_empty() || b.is_empty() || b.contains(',') || a.ends_with('\'') != b.ends_with('\'') {
            return None;
        }
        text.push_str(&name[from..head.len() - l]);
        text.push_str(&format!("{a}-iodo-{b}-bromo"));
        from = k + word.len();
        count += 1;
        let next = &low[from..];
        if next.starts_with(|c: char| c.is_ascii_digit()) {
            text.push('-');
        }
    }
    text.push_str(&name[from..]);
    let mut d = formats::expand_labels(&reader(&text).or_else(|| crate::readmore::read(&text, reader))?);
    let before = crate::cip::descriptors(&d);
    let on = |d: &Doc, el: u8| -> Vec<usize> { (0..d.atoms.len()).filter(|&a| d.atoms[a].el == el).collect() };
    let (one, two) = (on(&d, 53), on(&d, 35));
    if one.len() < count || one.len() != two.len() {
        return None;
    }
    for &i in &one {
        let r = *d.neighbors(i).first()?;
        let near: Vec<usize> = two.iter().copied().filter(|&b| d.neighbors(b).first().is_some_and(|&q| d.find_bond(r, q).is_some())).collect();
        let [b] = near[..] else { return None };
        (d.atoms[i].el, d.atoms[b].el) = (8, 8);
        let mut last = crate::readusual::attach(&mut d, i, 6, 1);
        for _ in 1..chain {
            last = crate::readusual::attach(&mut d, last, 6, 1);
        }
        d.bonds.push(crate::doc::Bond { a: last, b, order: 1, stereo: Default::default(), dbl: Default::default(), color: None, extra: None });
    }
    let out = crate::readusual::redrawn(&d)?;
    // (A letter that would change with the groups is not the one that was stated.)
    let after = crate::cip::descriptors(&out);
    let all = |x: &crate::cip::Descriptors| {
        let mut v: Vec<char> = x.all().copied().collect();
        v.sort();
        v
    };
    (all(&before) == all(&after)).then_some(out)
}

/// The ester of a tin, lead, germanium or silicon atom with three groups, as Formula names it:
/// "(3-aminopropyl)di(methyl)stannyl acetate".
pub(crate) fn metal_ester(name: &str, reader: Reader) -> Option<Doc> {
    let ws = crate::readmore::words(name);
    let [group, acid] = &ws[..] else { return None };
    if !clear(name) || !acid.to_ascii_lowercase().ends_with("ate") {
        return None;
    }
    let low = group.to_ascii_lowercase();
    let (h, el) = [("stannyl", "Sn"), ("plumbyl", "Pb"), ("germyl", "Ge"), ("silyl", "Si")].into_iter().find_map(|(e, el)| low.strip_suffix(e).map(|h| (&group[..h.len()], el)))?;
    // The groups one after another: "(3-aminopropyl)", "di(methyl)", "tert-butyldi(phenyl)".
    let mut gs: Vec<String> = Vec::new();
    let mut rest = h;
    while !rest.is_empty() {
        let (n, t) = [("di(", 2), ("tri(", 3), ("bis(", 2), ("tris(", 3)].into_iter().find_map(|(m, n)| rest.strip_prefix(&m[..m.len() - 1]).filter(|r| r.starts_with('(')).map(|r| (n, r))).unwrap_or((1, rest));
        if t.starts_with(['(', '[', '{']) {
            let end = crate::readwords::level_end(t, 1);
            let one = crate::readwords::groups_of(t.get(1..end)?)?;
            let [g] = &one[..] else { return None };
            gs.extend(std::iter::repeat_n(g.clone(), n));
            rest = t.get(end + 1..)?.trim_start_matches('-');
        } else {
            gs.extend(crate::readwords::groups_of(rest)?);
            rest = "";
        }
    }
    if gs.len() != 3 || gs.iter().any(|g| g.contains('I')) {
        return None;
    }
    let mut p = smiles(&format!("I[{el}]({})({}){}", gs[0], gs[1], gs[2]), 1)?;
    let d = formats::expand_labels(&reader(&format!("methyl {acid}"))?);
    let ends: Vec<usize> = (0..d.atoms.len()).filter(|&m| d.atoms[m].el == 6 && d.neighbors(m).len() == 1 && {
        let o = d.neighbors(m)[0];
        d.atoms[o].el == 8 && d.neighbors(o).iter().any(|&c| c != m && d.neighbors(c).iter().any(|&x| x != o && d.atoms[x].el == 8 && d.find_bond(c, x).is_some_and(|k| d.bonds[k].order == 2)))
    }).collect();
    let [m] = ends[..] else { return None };
    join(&mut p, 0, &Piece { d, ends: vec![m], gone: Vec::new() })?;
    finished(p)
}
