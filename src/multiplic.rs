//! Multiplicative names (IUPAC 2013, P-15.3): two or more identical parent structures linked
//! by a symmetrical central substituent group, as in "2,2′-oxydi(ethan-1-amine)" and
//! "4,4′-sulfanediyldibenzoic acid".
//!
//! The name is put together as P-15.3.2.1 says:
//! (a) the locants where the central group is attached to each unit, the second primed, the
//!     third doubly primed (left out when the unit's parent hydride has one skeletal atom);
//! (b) the name of the central group, as a substituent prefix;
//! (c) the multiplying prefix, "di" or "bis" and so on;
//! (d) the name of one unit, with its own suffix and prefixes.
//!
//! Which parents may be multiplied is P-15.3.1.1: rings, acyclic parent hydrides other than
//! hydrocarbons (so disilane yes, ethane no), parent hydrides carrying a suffix, and functional
//! parents such as acetic acid. That is why "ethoxyethane" is not named this way.

use crate::doc::Doc;
use std::collections::HashSet;

thread_local! {
    /// How deep the multiplicative namer and reader are. Naming a unit reads the name back,
    /// and reading names its units again, so both count against one limit.
    static DEPTH: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

/// Counts one level of the namer or reader while it is running.
struct Level;

impl Level {
    fn enter(limit: usize) -> Option<Level> {
        (DEPTH.with(|x| x.get()) < limit).then(|| {
            DEPTH.with(|x| x.set(x.get() + 1));
            Level
        })
    }
}

/// How deep the namer or reader is now.
fn depth() -> usize {
    DEPTH.with(|x| x.get())
}

impl Drop for Level {
    fn drop(&mut self) {
        DEPTH.with(|x| x.set(x.get() - 1));
    }
}

/// The central groups of P-15.3.1.2.1 by element and number of free valences: the preselected
/// or preferred prefix. "oxy" and "nitrilo" are the book's own words for O and trivalent N.
fn central_word(el: u8, valences: usize) -> Option<String> {
    Some(match (el, valences) {
        (8, 2) => "oxy".to_string(),
        (7, 3) => "nitrilo".to_string(),
        (6, 2) => "methylene".to_string(),
        _ => {
            let stem = match el {
                7 => "azane",
                15 => "phosphane",
                33 => "arsane",
                16 => "sulfane",
                34 => "selane",
                52 => "tellane",
                14 => "silane",
                32 => "germane",
                50 => "stannane",
                82 => "plumbane",
                5 => "borane",
                6 => "methane",
                _ => return None,
            };
            let end = ["", "", "diyl", "triyl", "tetrayl"].get(valences)?;
            format!("{stem}{end}")
        }
    })
}

/// The endings of a group with so many free valences, and how many units one centre may join.
const ENDINGS: [&str; 7] = ["", "yl", "diyl", "triyl", "tetrayl", "pentayl", "hexayl"];
const MOST_UNITS: usize = 6;
/// One carbon atom with a double bond to each of two units.
const BETWEEN_TWO: &str = "methanediylidene";

/// How many units a name is tried with: four in the languages that have no form for more yet.
fn most_units() -> usize {
    if crate::smallacids::off() { 4 } else { MOST_UNITS }
}
const ALL_OF_BENZENE: &str = "benzene-1,2,3,4,5,6-hexayl";
/// The words that count the units, the longer ones first.
const COUNTS: [(&str, usize); 10] = [("hexakis", 6), ("hexa", 6), ("pentakis", 5), ("penta", 5), ("tetrakis", 4), ("tetra", 4), ("tris", 3), ("tri", 3), ("bis", 2), ("di", 2)];

/// A multiplicative name for `d`, or None when the structure is not of that kind.
pub(crate) fn name(d: &Doc) -> Option<String> {
    if std::env::var_os("FORMULA_NO_MULT").is_some() || OFF.with(|o| o.get()) || crate::iupac::own_centre().is_some() {
        return None;
    }
    let _level = Level::enter(2)?;
    // (Charges are allowed in the units, never in the central group: a nitro group drawn with
    // its charges, an N-oxide, a cation centre, "4,4′-(ethane-1,2-diyl)bis(1-methylpyridin-1-ium)",
    // P-73.5.1.1.)
    if d.fragments().len() != 1 || d.atoms.iter().any(|a| a.isotope != 0 || a.radical != 0) {
        return None;
    }
    let n = d.atoms.len();
    if n < 3 {
        return None;
    }
    for c in 0..n {
        let nb = d.neighbors(c);
        if nb.len() < 2 || nb.len() > 4 || d.implicit_h(c) + nb.len() as i32 > 4 {
            continue;
        }
        // The units must be attached by bonds of the same kind (P-15.3.1.1).
        let order = |x: usize| d.find_bond(c, x).map(|k| d.bonds[k].order);
        let first = order(nb[0])?;
        if nb.iter().any(|&x| order(x) != Some(first)) {
            continue;
        }
        // The rest of the structure, split where the centre was.
        let mut comp = vec![usize::MAX; n];
        let mut k = 0;
        for s in 0..n {
            if s == c || comp[s] != usize::MAX {
                continue;
            }
            let mut st = vec![s];
            comp[s] = k;
            while let Some(x) = st.pop() {
                for y in d.neighbors(x) {
                    if y != c && comp[y] == usize::MAX {
                        comp[y] = k;
                        st.push(y);
                    }
                }
            }
            k += 1;
        }
        if k < 2 || k != nb.len() {
            continue;
        }
        let parts: Vec<Vec<usize>> = (0..k).map(|j| (0..n).filter(|&s| comp[s] == j).collect()).collect();
        // Cheap checks before naming: same size and same formula.
        if parts.iter().any(|p| p.len() != parts[0].len()) {
            continue;
        }
        let formula = |p: &Vec<usize>| crate::chem::atoms_formula(d, p);
        if parts.iter().any(|p| formula(p) != formula(&parts[0])) {
            continue;
        }
        if let Some(text) = from_centre(d, c, &nb, &parts) {
            return Some(text);
        }
    }
    // Two like atoms as the centre: "1,1′-peroxydibenzene", "1,1′-(ethane-1,2-diyl)dibenzene".
    for b in 0..d.bonds.len() {
        let (p, q) = (d.bonds[b].a, d.bonds[b].b);
        if d.bonds[b].order != 1 || d.atoms[p].el != d.atoms[q].el {
            continue;
        }
        let (np, nq): (Vec<usize>, Vec<usize>) = (d.neighbors(p).into_iter().filter(|&x| x != q).collect(), d.neighbors(q).into_iter().filter(|&x| x != p).collect());
        if np.len() != 1 || nq.len() != 1 {
            continue;
        }
        let mut comp = vec![usize::MAX; n];
        let mut k = 0;
        for s in 0..n {
            if s == p || s == q || comp[s] != usize::MAX {
                continue;
            }
            let mut st = vec![s];
            comp[s] = k;
            while let Some(x) = st.pop() {
                for y in d.neighbors(x) {
                    if y != p && y != q && comp[y] == usize::MAX {
                        comp[y] = k;
                        st.push(y);
                    }
                }
            }
            k += 1;
        }
        if k != 2 {
            continue;
        }
        let parts: Vec<Vec<usize>> = (0..2).map(|j| (0..n).filter(|&s| comp[s] == j).collect()).collect();
        let formula = |x: &Vec<usize>| crate::chem::atoms_formula(d, x);
        if parts[0].len() != parts[1].len() || formula(&parts[0]) != formula(&parts[1]) {
            continue;
        }
        let Some(word) = pair_word(d.atoms[p].el) else { continue };
        let nb = [np[0], nq[0]];
        if let Some(text) = make(d, &[p, q], word, &nb, &parts) {
            return Some(text);
        }
    }
    // A centre of more than two atoms: a ring or chain carrying the units
    // ("(benzene-1,3,5-triyl)tris(silane)").
    // Searching every way of cutting the structure costs a naming for each one, and naming a
    // candidate reads it back, which would start the search again inside: run it at the top
    // level only, and not on structures so large that even one pass is slow. The one-atom and
    // two-atom centres above are cheap and stay.
    if depth() > 1 || d.atoms.len() > 80 {
        return None;
    }
    // Each candidate costs a naming of every unit and a reading of the whole name, so the work
    // is bounded: a central group is a small connector, and a few candidates settle it.
    let mut budget = 10usize;
    // Where several sets of as many units of one size give a name, the name with the lower
    // locants stands, and then the one earlier in alphanumerical order (P-45.2.2, P-45.5).
    let mut best: Option<((Vec<u32>, String), String)> = None;
    let mut best_shape = (0usize, 0usize);
    let all_ring_atoms: HashSet<usize> = crate::chem::sssr(d).into_iter().flatten().collect();
    for (parts, nb, centre) in split_at_bridges(d).into_iter().take(24) {
        if best.is_some() && (parts.len(), parts[0].len()) != best_shape {
            break;
        }
        // (A chain that long has a name of its own kind, P-51.4.)
        if centre.len() > if centre.iter().any(|a| all_ring_atoms.contains(a)) { 60 } else { 40 } {
            continue;
        }
        if centre.len() < 2 {
            continue;
        }
        // A chain of three or more nitrogen atoms is a parent hydride senior to any carbon
        // unit (P-44.1.2.2): "1,3-diphenyltriaz-1-ene". (Unless the units have a suffix, P-41:
        // "4,4′-(triaz-1-ene-1,3-diyl)dibenzoic acid", "2,2′-(3-cyanoformazan-1,5-diyl)dibenzoic
        // acid".)
        let with_suffix = || {
            !crate::smallacids::off()
                && parts.iter().all(|part| {
                    let u = d.extract(&crate::doc::Selection { atoms: part.iter().copied().collect(), ..Default::default() });
                    crate::iupac::has_principal_group(&u)
                })
        };
        if centre.iter().filter(|&&a| d.atoms[a].el == 7).count() >= 3 && nb.iter().all(|&u| d.neighbors(u).into_iter().any(|y| centre.contains(&y) && d.atoms[y].el == 7)) && centre.iter().all(|&a| matches!(d.atoms[a].el, 6 | 7)) && centre.iter().filter(|&&a| d.atoms[a].el == 6).count() <= 2 && !with_suffix() {
            continue;
        }
        // The centre's own atoms that carry the units.
        let Some(sites) = nb.iter().map(|&a| d.neighbors(a).into_iter().find(|y| centre.contains(y))).collect::<Option<Vec<usize>>>() else { continue };
        // The units hang on like atoms of the centre (P-15.3.1.1). The carbon and the nitrogen of
        // a formazan are not alike, so "3,5-diphenylformazan" stays a substituent name.
        if sites.iter().any(|&x| d.atoms[x].el != d.atoms[sites[0]].el) {
            continue;
        }
        // (The acids of an ester's groups are no units: a flavonoid with four acetates was tried in
        // twelve ways.)
        if joined_as_acids(d, &centre, &nb, &all_ring_atoms) {
            continue;
        }
        // Whether any central word could give a name with these units is asked first: naming
        // a centre costs far more than these tests do.
        if !gate(d, &centre, None, &nb, &parts) || parts.iter().any(|part| !unit_gate(d, &centre, &nb, part, &all_ring_atoms).0) {
            continue;
        }
        let mut words: Vec<String> = Vec::new();
        let unit_pos: Vec<egui::Pos2> = nb.iter().map(|&a| d.atoms[a].pos).collect();
        // Units joined to the centre by double bonds: "(ethane-1,2-diylidene)",
        // "hydrazinediylidene", "[ethane-1,2-diylbis(azanylylidene)]" (P-62.3.1.2, P-68.3.1.2).
        let orders: Vec<u8> = nb.iter().zip(&sites).map(|(&u, &x)| d.find_bond(u, x).map_or(1, |b| d.bonds[b].order)).collect();
        if orders.iter().any(|&o| o != 1) {
            if orders.iter().any(|&o| o != 2) || sites.iter().enumerate().any(|(i, x)| sites[..i].contains(x)) {
                continue;
            }
            // A nitrogen centre is the senior parent unless the units carry a suffix above it
            // (P-41): "1,2-dibenzylidenehydrazine".
            let senior_units = parts.iter().all(|part| {
                let u = d.extract(&crate::doc::Selection { atoms: part.iter().copied().collect(), ..Default::default() });
                crate::iupac::has_principal_group(&u) && !crate::iupac::structure_to_name(&u).is_some_and(|n| n.ends_with("amine") || n.ends_with("imine") || n.ends_with("aniline") || n.ends_with("hydrazine"))
            });
            if centre.iter().any(|&a| d.atoms[a].el != 6) && !senior_units {
                continue;
            }
            if let Some(w) = centre_prefix_at(d, &centre, &sites, Some(&unit_pos)) {
                if w == "hydrazine-1,2-diyl" {
                    words.push("hydrazinediylidene".to_string());
                } else if w.ends_with("diyl") && !w.starts_with('(') {
                    words.push(format!("{w}idene"));
                }
            }
            for arm in (1..=((centre.len() - 1) / parts.len()).min(16)).rev() {
                words.extend(composite_prefix(d, &centre, &sites, arm, 2));
            }
            for central in words {
                if budget == 0 {
                    return None;
                }
                budget -= 1;
                CHEAP.with(|c| c.set(false));
                if let Some(text) = make(d, &centre, &central, &nb, &parts).and_then(|t| ylidene_descriptors(d, &t, parts.len())) {
                    return Some(text);
                }
                if CHEAP.with(|c| c.get()) {
                    budget += 1;
                }
            }
            continue;
        }
        // A table centre other than the sulfoxide and sulfone groups joins units that have a
        // suffix: "4,4′-carbonyldibenzoic acid", but "diphenylmethanone", "diphenyltriselane"
        // (P-64.2.1.2, P-68.4.1.1). On a chain nitrogen it makes a carbonic acid derivative, which
        // only the amides of the acids with a suffix outrank (P-66.1.6.1.1.5):
        // "N,N′-carbonyldiacetamide".
        let mut in_table = false;
        if let Some(w) = table_centre(d, &centre, &sites) {
            in_table = true;
            let oxide = matches!(w.as_str(), "sulfinyl" | "sulfonyl" | "seleninyl" | "selenonyl");
            let suffixed = parts.iter().all(|part| crate::iupac::has_principal_group(&d.extract(&crate::doc::Selection { atoms: part.iter().copied().collect(), ..Default::default() })));
            // (An acid of phosphorus or its like has no suffix: "carbonylbis(phosphonic acid)".)
            let suffixed = suffixed || !crate::smallacids::off() && nb.iter().all(|&a| crate::polyesters::acid_with_hydroxy(d, a));
            let in_rings: HashSet<usize> = crate::chem::sssr(d).into_iter().flatten().collect();
            let chain_n = nb.iter().any(|&a| d.atoms[a].el == 7 && !in_rings.contains(&a));
            let amides = || {
                parts.iter().all(|part| {
                    let u = d.extract(&crate::doc::Selection { atoms: part.iter().copied().collect(), ..Default::default() });
                    crate::iupac::structure_to_name(&u).is_some_and(|n| n.ends_with("amide") && !n.contains(' ') && !n.ends_with("cyanamide"))
                })
            };
            if (oxide || suffixed) && (!chain_n || (suffixed && amides())) {
                words.push(w);
            }
        }
        // (A nitrogen, phosphorus or boron atom with its group is a centre only between units
        // with a suffix of a class above the amines: without one it is the amine or the
        // phosphane itself, "N-methyl-N-phenylaniline"; with amine units it is one of the
        // amine groups of the senior parent, P-44.1.1.)
        if let Some(w) = one_atom_centre(d, &centre, &sites) {
            let hydride = w.ends_with("diyl");
            let unit_ok = parts.iter().all(|part| {
                let u = d.extract(&crate::doc::Selection { atoms: part.iter().copied().collect(), ..Default::default() });
                crate::iupac::has_principal_group(&u) && !crate::iupac::structure_to_name(&u).is_some_and(|n| n.ends_with("amine") || n.ends_with("imine") || n.ends_with("aniline"))
            });
            // An oxygen or sulfur group makes the centre an acid or ester of its own: of boron
            // or phosphane it is the senior class ("methyl bis(1-hydroxybutan-2-yl)borinate"),
            // of phosphoryl and arsoryl it ranks below carboxylic and sulfonic acid units only.
            let acid_group = ["hydroxy", "methoxy", "ethoxy", "sulfanyl"].iter().any(|g| w.starts_with(g));
            let acid_units = parts.iter().all(|part| {
                let u = d.extract(&crate::doc::Selection { atoms: part.iter().copied().collect(), ..Default::default() });
                crate::iupac::structure_to_name(&u).is_some_and(|n| n.ends_with("oic acid") || n.ends_with("carboxylic acid") || n.ends_with("sulfonic acid") || n.ends_with("acetic acid"))
            });
            let nitrogen = w.ends_with("azanediyl");
            // (On nitrogen of the units it is the amide of its acid: "P-phenylphosphonic diamide".)
            let amide = !hydride && nb.iter().any(|&a| d.atoms[a].el == 7);
            if amide {
                continue;
            }
            // (Or rings senior to the centre: "2,2′-(phenylphosphanediyl)dipyridine".)
            let unit_ok = unit_ok || hydride && !nitrogen && ring_before(d, sites[0], &parts);
            if (!hydride || unit_ok) && (!acid_group || nitrogen || (!hydride && acid_units)) {
                words.push(w);
            }
        }
        words.extend(double_pair_centre(d, &centre, &sites, &unit_pos));
        words.extend(diamido_centre(d, &centre, &sites));
        // (A centre of the table has its word from there or none: "diphenyltriselane".)
        if !in_table {
            words.extend(centre_prefix_at(d, &centre, &sites, Some(&unit_pos)));
        }
        // A composite centre: a core with the same arm to each unit. The longest arms, so the
        // smallest core, come first (P-15.3.1.2.2.2).
        // (Between acids the core or the arms may be the acyl groups of other acids.)
        // (Or an ester of an acid of phosphorus, arsenic or boron, which is junior to them:
        // "2,2′-[(methylphosphonoyl)bis(oxy)]diacetic acid".)
        // (But in an ion the acid that has the charge is the parent, whatever is beside it.)
        let charged = crate::iupac::own_centre().is_some_and(|c| centre.contains(&c));
        let of_p = |a: usize| !charged && matches!(d.atoms[a].el, 5 | 15 | 33 | 51) && d.neighbors(a).into_iter().any(|y| centre.contains(&y) && matches!(d.atoms[y].el, 8 | 16 | 34 | 52) && d.neighbors(y).len() == 2);
        let acyls = !crate::smallacids::off() && centre.iter().any(|&a| links_as_acyl(d, a) || of_p(a)) && parts.iter().all(|part| {
            let u = d.extract(&crate::doc::Selection { atoms: part.iter().copied().collect(), ..Default::default() });
            crate::iupac::structure_to_name(&u).is_some_and(|n| n.ends_with(" acid"))
        });
        let before = OF_ACIDS.with(|o| o.replace(acyls));
        for arm in (1..=((centre.len() - 1) / parts.len()).min(16)).rev() {
            words.extend(composite_prefix(d, &centre, &sites, arm, 0));
        }
        // (Arms with a ring in them: "oxydi(4,1-phenylene)".)
        words.extend(ring_arm_prefixes(d, &centre, &sites));
        OF_ACIDS.with(|o| o.set(before));
        // Arms that end in a nitrogen with two units on it: "ethane-1,2-diyldinitrilo"
        // (P-15.3.2.1). The units must carry a suffix senior to the amine, or the nitrogen is
        // the amine of the senior parent (P-44.1.1): "N,N,N′,N′-tetramethylethane-1,2-diamine".
        let mut twice: Vec<usize> = Vec::new();
        for &x in &sites {
            if !twice.contains(&x) {
                twice.push(x);
            }
        }
        // (Phosphorus and arsenic the same way: "[1,2-phenylenebis(arsanetriyl)]", P-68.3.2.3.2.2.)
        if twice.len() >= 2 && twice.len() * 2 == sites.len() && twice.iter().all(|&x| matches!(d.atoms[x].el, 7 | 15 | 33) && d.atoms[x].el == d.atoms[twice[0]].el && sites.iter().filter(|&&y| y == x).count() == 2) {
            // (Or rings senior to the centre: "[ethane-1,2-diylbis(phosphanetriyl)]tetrapyridine".)
            let senior_units = twice.iter().all(|&x| ring_before(d, x, &parts)) || parts.iter().all(|part| {
                let u = d.extract(&crate::doc::Selection { atoms: part.iter().copied().collect(), ..Default::default() });
                crate::iupac::has_principal_group(&u) && !crate::iupac::structure_to_name(&u).is_some_and(|n| n.ends_with("amine") || n.ends_with("imine") || n.ends_with("aniline"))
            });
            if senior_units {
                for arm in (1..=((centre.len() - 1) / twice.len()).min(16)).rev() {
                    words.extend(composite_prefix(d, &centre, &twice, arm, 1));
                }
            }
        }
        for central in words {
            if budget == 0 {
                return best.map(|b| b.1);
            }
            budget -= 1;
            CHEAP.with(|c| c.set(false));
            let made = make(d, &centre, &central, &nb, &parts);
            // (A candidate that was turned down before anything was named costs nothing.)
            if made.is_none() && CHEAP.with(|c| c.get()) {
                budget += 1;
            }
            if let Some(text) = made {
                let head = text.split('-').next().unwrap_or("");
                let locants: Vec<u32> = if head.chars().all(|c| c.is_ascii_digit() || c == ',' || "′″‴".contains(c)) { head.split(',').filter_map(|l| l.trim_end_matches(['′', '″', '‴']).parse().ok()).collect() } else { Vec::new() };
                let key = (locants, text.chars().filter(|c| c.is_ascii_alphabetic()).map(|c| c.to_ascii_lowercase()).collect::<String>());
                if best.as_ref().is_none_or(|b| key < b.0) {
                    best = Some((key, text));
                }
                best_shape = (parts.len(), parts[0].len());
                break;
            }
        }
    }
    best.map(|b| b.1)
}

/// True when the central group of a multiplicative name is itself a skeletal replacement
/// name, "2,2′-(3,6,9,12-tetraoxatetradecane-1,14-diyl)dibenzoic acid": the chain of
/// heterounits is named as P-51.4 asks, and the multiplicative name stands (P-51.3.1).
pub(crate) fn replacement_centre(name: &str) -> bool {
    let after = match name.split_once('-') {
        Some((head, rest)) if head.chars().all(|c| c.is_ascii_digit() || c == ',' || "′″‴".contains(c)) => rest,
        _ => name,
    };
    let Some((whole, _)) = enclosed(after) else { return false };
    // (The whole centre, or a part of one of its arms in marks of its own:
    // "furan-3,4-diylbis[oxy(3,6,9,12-tetraoxatetradecane-14,1-diyl)oxy]".)
    let replaced = |inner: &str| {
        if inner.contains(['(', '[', '{']) || !inner.ends_with("diyl") {
            return false;
        }
        let Some((locants, rest)) = inner.split_once('-') else { return false };
        if locants.is_empty() || !locants.chars().all(|c| c.is_ascii_digit() || c == ',') || locants.split(',').count() < 4 {
            return false;
        }
        let rest = crate::rules::MULT[2..].iter().rev().filter(|m| !m.is_empty()).find_map(|m| rest.strip_prefix(m)).unwrap_or(rest);
        ["oxa", "thia", "aza", "selena", "tellura", "sila", "phospha"].iter().any(|a| rest.starts_with(a))
    };
    replaced(whole) || whole.match_indices(['(', '[']).any(|(at, _)| enclosed(&whole[at..]).is_some_and(|x| replaced(x.0)))
}

/// A stretch of an arm that is a chain named by replacement: carbon at both ends, four or more
/// chalcogen atoms in it, none next to another (P-15.4.3.1, P-51.4). Where it starts and ends
/// in the arm, and its name: "3,6,9,12-tetraoxatetradecane-14,1-diyl", the core's end cited
/// first.
fn replacement_stretch(d: &Doc, arm: &[usize]) -> Option<(usize, usize, String)> {
    let i = arm.iter().position(|&a| d.atoms[a].el == 6)?;
    let j = arm.iter().rposition(|&a| d.atoms[a].el == 6)? + 1;
    let run = &arm[i..j];
    let n = run.len();
    let hetero: Vec<(usize, u8)> = run.iter().enumerate().filter(|x| d.atoms[*x.1].el != 6).map(|(p, &a)| (p, d.atoms[a].el)).collect();
    if hetero.len() < 4 || hetero.windows(2).any(|w| w[1].0 == w[0].0 + 1) || hetero.iter().any(|h| !matches!(h.1, 8 | 16 | 34 | 52)) {
        return None;
    }
    let stem = crate::rules::STEMS.get(n).copied().filter(|x| !x.is_empty())?;
    // Low locants to the heteroatoms all together, then to oxygen, sulfur, selenium and
    // tellurium in that order (P-31.1.4.2.4); then the end towards the unit is 1.
    let order = [8u8, 16, 34, 52];
    let key = |from_unit: bool| {
        let place = |p: usize| if from_unit { n - p } else { p + 1 };
        let mut all: Vec<usize> = hetero.iter().map(|h| place(h.0)).collect();
        all.sort();
        let by: Vec<Vec<usize>> = order
            .iter()
            .map(|&e| {
                let mut v: Vec<usize> = hetero.iter().filter(|h| h.1 == e).map(|h| place(h.0)).collect();
                v.sort();
                v
            })
            .collect();
        (all, by)
    };
    let from_unit = key(true) <= key(false);
    let (_, by) = key(from_unit);
    let words = ["oxa", "thia", "selena", "tellura"];
    let mut prefixes: Vec<String> = Vec::new();
    for (list, word) in by.iter().zip(words) {
        if list.is_empty() {
            continue;
        }
        let locants: Vec<String> = list.iter().map(|x| x.to_string()).collect();
        let mult = if list.len() == 1 { "" } else { crate::rules::MULT.get(list.len()).copied()? };
        prefixes.push(format!("{}-{mult}{word}", locants.join(",")));
    }
    let ends = if from_unit { format!("{n},1") } else { format!("1,{n}") };
    Some((i, j, format!("{}{stem}ane-{ends}-diyl", prefixes.join("-"))))
}

/// How senior the most senior skeletal element of a structure is (P-44.1.2): a smaller number
/// is more senior.
fn senior_rank(d: &Doc) -> usize {
    // (The atoms of a nitro, azido or other charged group outside the rings are no part of
    // the skeleton: nitrobenzene ranks as benzene.)
    let rings: HashSet<usize> = crate::chem::sssr(d).into_iter().flatten().collect();
    let charged = |i: usize| !rings.contains(&i) && d.atoms[i].charge != 0;
    (0..d.atoms.len())
        .filter(|&i| !charged(i) && !(!rings.contains(&i) && d.neighbors(i).into_iter().any(charged)))
        .filter_map(|i| crate::rules::HYDRIDE_SENIORITY.iter().position(|&e| e == d.atoms[i].el))
        .min()
        .unwrap_or(usize::MAX)
}

/// Whether each unit has a ring with an element senior to that of the centre `c`, a phosphorus,
/// silicon or boron atom or the like: "2,2′,2″-phosphanetriyltripyridine" (P-41, P-44.1.2,
/// P-51.3.1), but "tri(furan-2-yl)phosphane".
fn ring_before(d: &Doc, c: usize, parts: &[Vec<usize>]) -> bool {
    let rank = |el: u8| crate::rules::HYDRIDE_SENIORITY.iter().position(|&e| e == el).unwrap_or(usize::MAX);
    let own = rank(d.atoms[c].el);
    let rings: HashSet<usize> = crate::chem::sssr(d).into_iter().flatten().collect();
    matches!(d.atoms[c].el, 15 | 33 | 51 | 83 | 14 | 32 | 50 | 82 | 5) && !rings.contains(&c) && parts.iter().all(|part| part.iter().any(|a| rings.contains(a) && rank(d.atoms[*a].el) < own))
}

/// True when a ring system of the first comes before every ring system of the second by its atoms
/// alone (P-44.2.1). Like rings of the second are weighed together as well, for they may be one
/// parent, a ring assembly.
fn outranks(a: &Doc, b: &Doc) -> bool {
    let systems = |d: &Doc| {
        let rings = crate::chem::sssr(d);
        let mut out: Vec<(HashSet<usize>, usize)> = Vec::new();
        for r in &rings {
            let (hit, mut rest): (Vec<_>, Vec<_>) = out.into_iter().partition(|s| r.iter().any(|x| s.0.contains(x)));
            let mut one: HashSet<usize> = r.iter().copied().collect();
            let mut count = 1;
            for s in hit {
                one.extend(s.0);
                count += s.1;
            }
            rest.push((one, count));
            out = rest;
        }
        out
    };
    let elements = |d: &Doc, s: &(HashSet<usize>, usize)| {
        let mut els: Vec<u8> = s.0.iter().map(|&x| d.atoms[x].el).collect();
        els.sort_unstable();
        (els, s.1)
    };
    let mut other: Vec<(Vec<u8>, usize)> = systems(b).iter().map(|s| elements(b, s)).collect();
    other.sort();
    let mut at = 0;
    while at < other.len() {
        let one = other[at].clone();
        let like = other[at..].iter().take_while(|x| **x == one).count();
        other.splice(at..at + like, [(one.0.repeat(like), one.1 * like)]);
        at += 1;
    }
    let Some(best) = systems(a).iter().map(|s| elements(a, s)).map(|s| crate::iupac::ring_rank(&s.0, s.1)).max() else { return false };
    !other.is_empty() && other.iter().all(|s| best > crate::iupac::ring_rank(&s.0, s.1))
}

/// True when both have rings and the rings are alike by count and by atoms: the benzene of a
/// unit and the benzene of "[1,4-phenylenebis(oxy)]".
fn same_rings(a: &Doc, b: &Doc) -> bool {
    let shape = |d: &Doc| {
        let rings = crate::chem::sssr(d);
        let at: HashSet<usize> = rings.iter().flatten().copied().collect();
        let mut els: Vec<u8> = at.iter().map(|&x| d.atoms[x].el).collect();
        els.sort();
        (rings.len(), els)
    };
    let (x, y) = (shape(a), shape(b));
    x.0 > 0 && x == y
}

/// True when the text holds a substituent in square brackets, which has parentheses inside and
/// ends as a prefix does: "[2-chloro-5-(trifluoromethyl)phenyl]". A fusion descriptor or a ring
/// assembly's locants in brackets are no enclosing marks.
fn bracketed_group(text: &str) -> bool {
    let ch: Vec<char> = text.chars().collect();
    let mut open: Vec<usize> = Vec::new();
    for (i, &c) in ch.iter().enumerate() {
        match c {
            '[' => open.push(i),
            ']' => {
                if let Some(o) = open.pop() {
                    let inner: String = ch[o + 1..i].iter().collect();
                    if inner.contains('(') && ["yl", "ylidene", "oxy", "amino", "sulfanyl"].iter().any(|e| inner.ends_with(e)) {
                        return true;
                    }
                }
            }
            _ => {}
        }
    }
    false
}

/// The diamide of a dicarboxylic acid as the central group, the units on its two nitrogen
/// atoms: "butanediamido" in "4,4′-butanediamidodibenzoic acid" (P-66.1.1.4.5.1).
fn diamido_centre(d: &Doc, centre: &[usize], sites: &[usize]) -> Option<String> {
    let [a, b] = sites[..] else { return None };
    if a == b || centre.len() < 4 {
        return None;
    }
    for &n in &[a, b] {
        let inside: Vec<usize> = d.neighbors(n).into_iter().filter(|y| centre.contains(y)).collect();
        let [c] = inside[..] else { return None };
        let carbonyl = d.atoms[c].el == 6 && d.neighbors(c).into_iter().any(|o| d.atoms[o].el == 8 && centre.contains(&o) && d.find_bond(c, o).is_some_and(|x| d.bonds[x].order == 2));
        if d.atoms[n].el != 7 || d.atoms[n].charge != 0 || d.neighbors(n).len() != 2 || !carbonyl {
            return None;
        }
    }
    let core = d.extract(&crate::doc::Selection { atoms: centre.iter().copied().collect(), ..Default::default() });
    let name = plain_name(&core)?;
    let stem = name.strip_suffix("diamide").map(|h| format!("{h}di")).or_else(|| name.strip_suffix("dicarboxamide").map(|h| format!("{h}dicarbox")))?;
    (!name.contains(' ') && !name.contains('N')).then(|| format!("{stem}amido"))
}

/// The central group of two like atoms joined to each other (P-15.3.1.2.1).
fn pair_word(el: u8) -> Option<&'static str> {
    Some(match el {
        8 => "peroxy",
        16 => "disulfanediyl",
        34 => "diselanediyl",
        52 => "ditellanediyl",
        7 => "hydrazine-1,2-diyl",
        6 => "ethane-1,2-diyl",
        14 => "disilane-1,2-diyl",
        15 => "diphosphane-1,2-diyl",
        _ => return None,
    })
}

/// The name for one candidate centre, or None when the parts aren't identical units.
fn from_centre(d: &Doc, c: usize, nb: &[usize], parts: &[Vec<usize>]) -> Option<String> {
    let double = nb.iter().all(|&u| d.find_bond(c, u).is_some_and(|b| d.bonds[b].order == 2));
    let central = if double && nb.len() == 2 && d.atoms[c].el == 6 && !crate::smallacids::off() {
        // (Not between two nitrogen atoms, a carbodiimide: "dicyclohexylmethanediimine".)
        if nb.iter().any(|&u| matches!(d.atoms[u].el, 7 | 8 | 16 | 34 | 52)) {
            return None;
        }
        BETWEEN_TWO.to_string()
    } else {
        central_word(d.atoms[c].el, nb.len())?
    };
    make(d, &[c], &central, nb, parts)
}

/// The name for a centre of one or two atoms: `centre` holds them, `nb` the atom of each unit
/// they are bonded to, `parts` the units' atoms.
/// Whether the units may be multiplied on this centre at all (P-15.3.1.1, P-41, P-44.1.2): the
/// tests of `make` that need no name of the centre. With no central word given, the ones that
/// turn on the word are taken as met, so a refusal holds for every word the centre could get.
/// Whether two units, joined by like atoms of silicon, germanium, tin, lead, arsenic, antimony
/// or bismuth, stand in one chain with the centre, the atoms in turn with one kind of chalcogen.
fn big_enough_chain(d: &Doc, centre: &[usize], nb: &[usize]) -> bool {
    let kin = |a: usize| matches!(d.atoms[a].el, 14 | 32 | 50 | 82 | 33 | 51 | 83);
    let [first, second, ..] = nb[..] else { return false };
    if centre.len() < 3 || !kin(first) || d.atoms[first].el != d.atoms[second].el {
        return false;
    }
    let (el, rings) = (d.atoms[first].el, crate::chem::sssr(d));
    let open = |a: usize| !rings.iter().any(|r| r.contains(&a));
    let Some(link) = d.neighbors(first).into_iter().find(|y| centre.contains(y)).map(|y| d.atoms[y].el).filter(|e| matches!(e, 8 | 16 | 34 | 52)) else { return false };
    // From the first unit's atom through the centre, chalcogen and like atom in turn.
    let mut seen = vec![first];
    let mut at = 0;
    while at < seen.len() {
        let u = seen[at];
        let want = if d.atoms[u].el == el { link } else { el };
        for y in d.neighbors(u) {
            if y == second && want == el {
                return open(first) && open(second);
            }
            if centre.contains(&y) && !seen.contains(&y) && d.atoms[y].el == want && open(y) {
                seen.push(y);
            }
        }
        at += 1;
    }
    false
}

/// Whether every unit hangs on the centre as the acid of an ester does, by the oxygen or sulfur
/// atom of its own acid group, or as a carboxy group or an ester of one, by the carbon atom: what
/// is cut off there is no compound that a name could count.
fn joined_as_acids(d: &Doc, centre: &[usize], nb: &[usize], ring_atoms: &HashSet<usize>) -> bool {
    let order = |a: usize, b: usize| d.find_bond(a, b).map_or(0, |k| d.bonds[k].order);
    let chalcogen = |a: usize| matches!(d.atoms[a].el, 8 | 16 | 34 | 52);
    nb.iter().all(|&u| {
        let (inside, own): (Vec<usize>, Vec<usize>) = d.neighbors(u).into_iter().partition(|y| centre.contains(y));
        if ring_atoms.contains(&u) || d.atoms[u].charge != 0 {
            return false;
        }
        match own[..] {
            [a] if chalcogen(u) => {
                order(u, a) == 1 && !ring_atoms.contains(&a) && matches!(d.atoms[a].el, 6 | 15 | 16) && d.neighbors(a).into_iter().any(|y| y != u && chalcogen(y) && order(a, y) == 2)
            }
            [a, b] if d.atoms[u].el == 6 => chalcogen(a) && chalcogen(b) && order(u, a) + order(u, b) == 3 && inside.iter().all(|&x| matches!(d.atoms[x].el, 6 | 7 | 8 | 16)),
            _ => false,
        }
    })
}

fn gate(d: &Doc, centre: &[usize], central: Option<&str>, nb: &[usize], parts: &[Vec<usize>]) -> bool {
    // (The atom the units hang on, where the centre is that atom and one group of its own:
    // "chloromethanetriyl".)
    let c = match centre {
        [a, b] if d.neighbors(nb[0]).contains(b) && !d.neighbors(nb[0]).contains(a) && nb.iter().all(|&u| d.neighbors(u).contains(b)) => *b,
        _ => centre[0],
    };
    // (The charges within a nitro or an azido group are those of one uncharged group.)
    if centre.iter().any(|&a| d.atoms[a].charge != 0 && (crate::smallacids::off() || !in_uncharged_group(d, a))) {
        return false;
    }
    // A row of like rings is one parent, senior to its single rings and holding the groups of
    // two units at least (P-28.3, P-44.1.1, P-44.2): "[1¹,2¹:2⁴,3¹-terphenyl]-1⁴,3⁴-
    // dicarboxylic acid", not "4,4′-(1,4-phenylene)dibenzoic acid". No unit ends inside it.
    if centre.len() >= 5 && parts.iter().all(|p| p.len() >= 5) {
        let rings = crate::chem::sssr(d);
        let ringed = |a: usize| rings.iter().any(|r| r.contains(&a));
        let joint = nb.iter().any(|&u| ringed(u) && d.neighbors(u).into_iter().any(|y| centre.contains(&y) && ringed(y)));
        if joint && crate::iupac::assembly_rows(d, false).iter().any(|row| nb.iter().any(|&u| row.contains(&u) && d.neighbors(u).into_iter().any(|y| centre.contains(&y) && row.contains(&y)))) {
            return false;
        }
    }
    // Like atoms of silicon and its kin in turn with one kind of chalcogen atom are one chain,
    // whatever is on it: "octamethyltrisiloxane" (P-21.2.3.1), not a silane twice.
    if big_enough_chain(d, centre, nb) {
        return false;
    }
    // Boron on an oxygen or sulfur of the centre is an ester or anhydride of a boron acid
    // (P-68.1.4.1), not a borane unit.
    if nb.iter().any(|&u| d.atoms[u].el == 5 && d.neighbors(u).into_iter().any(|y| centre.contains(&y) && matches!(d.atoms[y].el, 8 | 16 | 34 | 52))) {
        return false;
    }
    // A nitrogen between acyl or imidoyl carbons is an amide's or an amidine's own nitrogen, and
    // the name is that amide's: "N-acetylacetamide", "N-ethanimidoylethanimidamide"
    // (P-66.1.2.1, P-66.4.1.6).
    if centre.len() == 1 && d.atoms[c].el == 7 {
        // Unless the units are acids, which are senior to the amide:
        // "3,3′-azanediylbis(3-oxopropanoic acid)". (A double bond to a nitrogen of the unit's
        // own ring makes no imidoyl carbon, and which of an aromatic ring's bonds are drawn
        // double says nothing.)
        let rings = crate::chem::sssr(d);
        let double = |x: usize| -> Vec<usize> {
            let outside = |y: usize| !rings.iter().any(|r| r.contains(&x) && r.contains(&y));
            d.neighbors(x).into_iter().filter(|&y| y != c && matches!(d.atoms[y].el, 7 | 8 | 16 | 34 | 52) && d.find_bond(x, y).is_some_and(|k| d.bonds[k].order == 2) && outside(y)).collect()
        };
        let plain_acyl = nb.iter().any(|&x| {
            let gone = double(x);
            !gone.is_empty()
                && parts.iter().filter(|part| part.contains(&x)).all(|part| {
                    let sel = crate::doc::Selection { atoms: part.iter().copied().filter(|a| !gone.contains(a)).collect(), ..Default::default() };
                    // Only an acid outranks the amide (P-41).
                    let u = d.extract(&sel);
                    !(crate::iupac::has_principal_group(&u) && crate::iupac::structure_to_name(&u).is_some_and(|n| n.contains("acid")))
                })
        });
        if plain_acyl {
            return false;
        }
    }
    // The centre must be a substituent group, not the senior parent (P-41, P-44.1.2). An ether
    // or sulfide oxygen or sulfur and a methylene carbon are groups; a phosphane, silane or
    // amine nitrogen is a parent hydride, and then the units are named as its substituents
    // ("triphenylphosphane", "N,N-diphenylaniline") unless they carry a suffix of their own
    // ("2,2′,2″-phosphanetriyltriacetic acid").
    // (Two like atoms joined to each other are a peroxide or disulfide, never a parent hydride.)
    let ether_like = matches!(d.atoms[c].el, 8 | 16 | 34 | 52) && (centre.len() == 2 || (nb.len() == 2 && nb.iter().all(|&x| d.atoms[x].el == 6)));
    let part_doc = |part: &Vec<usize>| {
        let sel = crate::doc::Selection { atoms: part.iter().copied().collect(), ..Default::default() };
        d.extract(&sel)
    };
    // (The oxygen of a phosphanone is one, of the class of the ketones: "(2-hydroxypropane-1,3-diyl)-
    // bis(dimethyl-λ⁵-phosphanone)".)
    let heterones = !crate::smallacids::off() && crate::iupac::heterone_centres(d, nb);
    let units_have_suffix = heterones || parts.iter().all(|part| crate::iupac::has_principal_group(&part_doc(part)));
    // Units that are ions are of a class senior to any neutral centre (P-41):
    // "2,2′-(1,3-phenylene)di(propan-2-ylium)" (P-73.5.1.1).
    // (And so are zwitterions: "(1,4-phenylene)bis[(triphenylphosphaniumyl)methanide]", P-74.2.1.1.)
    let carbanion = |a: usize| d.atoms[a].el == 6 && d.atoms[a].charge == -1 && !crate::smallacids::off() && !in_uncharged_group(d, a);
    let units_ionic = parts.iter().all(|part| part.iter().map(|&a| d.atoms[a].charge as i32).sum::<i32>() != 0 || part.iter().any(|&a| carbanion(a)));
    let big_centre = centre.len() > 2;
    if big_centre {
        // A centre of several atoms must carry no suffix group, and every unit must be the
        // senior structure: it has a suffix, or it is a ring where the centre is a chain, or
        // its senior element outranks the centre's (P-41, P-44.1.2).
        let centre_doc = part_doc(&centre.to_vec());
        // Judged on the whole structure: a centre cut out on its own would show hydroxy or
        // other groups where its bonds to the units were. A group inside the centre is only
        // allowed when every unit is an acid, the senior class (P-41), and the centre is not
        // ("[azanediylbis(methylene)]bis(phosphonic acid)", where the amine is in the centre).
        // (An acid without carbon is known by its atoms, a hydroxy group on phosphorus,
        // arsenic, antimony or boron: "phosphonic acid", the unit of
        // "[azanediylbis(methylene)]bis(phosphonic acid)". The table of inorganic names is not
        // asked: it may be the very thing being built when this runs.)
        let bare_acid = |x: &Doc| {
            x.atoms.iter().all(|a| a.el != 6 && a.charge == 0)
                && (0..x.atoms.len()).any(|i| matches!(x.atoms[i].el, 15 | 33 | 51 | 5) && x.neighbors(i).into_iter().any(|o| x.atoms[o].el == 8 && x.neighbors(o).len() == 1 && x.find_bond(i, o).is_some_and(|b| x.bonds[b].order == 1)))
        };
        let acid = |x: &Doc| bare_acid(x) || crate::iupac::structure_to_name(x).is_some_and(|n| n.contains("acid"));
        // Named only where it matters: naming the centre again costs as much as naming it once.
        // (Without the units it holds over again, which are of the class of the others.)
        let all_copies = std::cell::OnceCell::new();
        let copies = || all_copies.get_or_init(|| if crate::smallacids::off() { HashSet::new() } else { copies_in_centre(d, centre, nb, &parts[0]) });
        let rest_doc = || {
            let rest: Vec<usize> = centre.iter().copied().filter(|a| !copies().contains(a)).collect();
            if copies().is_empty() || rest.is_empty() { None } else { Some(part_doc(&rest)) }
        };
        let seen_acid = std::cell::OnceCell::new();
        let centre_acid = || *seen_acid.get_or_init(|| rest_doc().map_or_else(|| acid(&centre_doc), |r| acid(&r)));
        // (A phosphorus or arsenic acid in the centre ranks below the carboxylic and sulfonic
        // acids of the units, P-41: "4,4′-(hydroxyphosphoryl)dibenzoic acid".)
        // (So does a phosphinic acid below phosphonic ones, P-42.3.)
        let phosphinic_centre = centre.iter().filter(|&&p| d.atoms[p].el == 15).all(|&p| d.neighbors(p).into_iter().filter(|&y| d.atoms[y].el == 6).count() == 2);
        let low_centre = central.is_none_or(|c| ["phosphoryl", "arsoryl", "phosphorothioyl", "phosphonoyl", "arsonoyl", "phosphonothioyl"].iter().any(|w| c.contains(w)))
            && parts.iter().all(|part| {
                crate::iupac::structure_to_name(&part_doc(part)).is_some_and(|n| n.ends_with("oic acid") || n.ends_with("carboxylic acid") || n.ends_with("sulfonic acid") || n.ends_with("acetic acid") || (phosphinic_centre && n.ends_with("phosphonic acid")))
            });
        // (Where the units are joined by the nitrogen of their amine, the centre's atoms next to
        // those nitrogens are in the list as the amine's own; whether the centre or the unit is
        // the senior amine is settled below, P-44.1.1.)
        let amine_sites: HashSet<usize> = if nb.iter().all(|&u| d.atoms[u].el == 7 && d.atoms[u].charge == 0) {
            nb.iter().flat_map(|&u| d.neighbors(u).into_iter().filter(|y| centre.contains(y))).collect()
        } else {
            HashSet::new()
        };
        // (An amine nitrogen inside such a centre is weighed there as well:
        // "N¹,N¹′-[azanediyldi(ethane-2,1-diyl)]di(ethane-1,2-diamine)", P-62.2.4.1.3.)
        let amine_atom = |a: usize| {
            let plain_n = |x: usize| d.atoms[x].el == 7 && d.atoms[x].charge == 0 && d.bonds.iter().filter(|b| b.a == x || b.b == x).all(|b| b.order == 1);
            plain_n(a) || (d.atoms[a].el == 6 && d.neighbors(a).into_iter().any(plain_n))
        };
        let in_centre = |a: &usize| centre.contains(a) && !amine_sites.contains(a) && !(!amine_sites.is_empty() && amine_atom(*a));
        // The atoms of the centre the units hang on, and what is left of the centre when they
        // are taken out: a piece that is the unit over again, which could not be multiplied
        // with the others because it sits otherwise, is no bar to the name; it is cited as a
        // substituent of the centre: "3,3′-[bis(4-carboxyphenyl)methylene]dibenzoic acid"
        // (P-45.2.2, P-51.3.2.1).
        let site_set: HashSet<usize> = nb.iter().flat_map(|&u| d.neighbors(u).into_iter().filter(|y| centre.contains(y))).collect();
        let unit_copy = |a: usize| {
            if site_set.contains(&a) {
                return false;
            }
            let mut piece = vec![a];
            let mut at = 0;
            while at < piece.len() {
                for y in d.neighbors(piece[at]) {
                    if centre.contains(&y) && !site_set.contains(&y) && !piece.contains(&y) {
                        piece.push(y);
                    }
                }
                at += 1;
            }
            piece.len() == parts[0].len() && crate::chem::atoms_formula(d, &piece) == crate::chem::atoms_formula(d, &parts[0])
        };
        let only_copies = || crate::iupac::principal_group_atoms(d).iter().filter(|a| in_centre(a)).all(|&a| unit_copy(a) || copies().contains(&a));
        // The centre without them, to be weighed against a unit.
        let rest_rank = || rest_doc().map(|r| senior_rank(&r));
        // An acid of phosphorus, arsenic or antimony inside the centre, or its ester, is the
        // class of the compound (P-41, P-67.1.3.2): "diphenylmethyl diphenylphosphinate",
        // "diphenylmethyl dihydrogen phosphate". Only units that are acids outrank it.
        // (Not of a ring's atom, which is a heterocycle's.)
        let cyclic: HashSet<usize> = if crate::smallacids::off() { HashSet::new() } else { crate::chem::sssr(d).into_iter().flatten().collect() };
        let acid_or_ester_centre = centre.iter().any(|&p| {
            matches!(d.atoms[p].el, 15 | 33 | 51)
                && !cyclic.contains(&p)
                && d.neighbors(p).into_iter().any(|o| {
                    matches!(d.atoms[o].el, 8 | 16 | 34 | 52)
                        && d.find_bond(p, o).is_some_and(|k| d.bonds[k].order == 1)
                        && d.neighbors(o).into_iter().all(|y| y == p || d.atoms[y].el == 6)
                })
        });
        if acid_or_ester_centre && !parts.iter().all(|part| acid(&part_doc(part))) {
            return false;
        }
        if !heterones && crate::iupac::principal_group_atoms(d).iter().any(in_centre) && !(parts.iter().all(|part| acid(&part_doc(part))) && (!centre_acid() || low_centre)) && !only_copies() {
            return false;
        }
        let centre_ring = !crate::chem::sssr(&centre_doc).is_empty();
        let hydride_site = nb.iter().any(|&x| d.neighbors(x).into_iter().any(|y| centre.contains(&y) && matches!(d.atoms[y].el, 14 | 32 | 50 | 82 | 5 | 15 | 33 | 51 | 83)));
        // The units on a chain of the centre, whose rings are the units' ring over again: the
        // name cites as many of the like rings as it can as parents, the rest as substituents
        // of the centre (P-45.1.2, P-51.3.2.1): "1,1′-(2,2-dibenzylpropane-1,3-diyl)dibenzene".
        let all_rings: HashSet<usize> = crate::chem::sssr(d).into_iter().flatten().collect();
        let sites_on_chain = site_set.iter().all(|x| d.atoms[*x].el == 6 && !all_rings.contains(x));
        let ring_copies = |u: &Doc| {
            let shape = |x: &Doc| {
                let rings = crate::chem::sssr(x);
                let at: HashSet<usize> = rings.iter().flatten().copied().collect();
                let mut els: Vec<u8> = at.iter().map(|&i| x.atoms[i].el).collect();
                els.sort();
                (rings.len(), els)
            };
            let (ru, eu) = shape(u);
            let (rc, ec) = shape(&centre_doc);
            // (Two rings joined to each other are one parent, senior to its single rings:
            // "4-(diphenylmethyl)-1,1′-biphenyl", P-44.2.1 (d).)
            if ru == 0 || rc == 0 || !crate::iupac::assembly_rows(&centre_doc, true).is_empty() || rc % ru != 0 || ec.len() != eu.len() * (rc / ru) {
                return false;
            }
            let mut many: Vec<u8> = Vec::new();
            for _ in 0..rc / ru {
                many.extend(&eu);
            }
            many.sort();
            many == ec
        };
        // (The λ hydrides of sulfur and its kin come before ethers and carbon rings, P-41:
        // "[oxydi(4,1-phenylene)]bis(pentafluoro-λ⁶-sulfane)".)
        let lambdas = nb.iter().all(|&x| lambda_chalcogen(d, x)) && crate::iupac::chalcogen_first(d);
        let senior = heterones || lambdas || parts.iter().all(|part| {
            let u = part_doc(part);
            crate::iupac::has_principal_group(&u)
                // (Not under a centre whose own element is the senior one: "bis(4,5-dihydrothiophen-2-yl)dimethylgermane".)
                || (!centre_ring && !crate::chem::sssr(&u).is_empty() && !(hydride_site && senior_rank(&centre_doc) < senior_rank(&u)))
                || senior_rank(&u) < senior_rank(&centre_doc)
                // A ring of the unit that comes before any ring of the centre (P-44.2.1):
                // "2,2′-(pyridine-2,6-diyl)diquinoline".
                || (centre_ring && senior_rank(&u) == senior_rank(&centre_doc) && !crate::iupac::has_principal_group(&centre_doc) && outranks(&u, &centre_doc))
                // Like rings joined through arms: the name that cites more of them as parents
                // (P-51.3.2.1), "1,1′-[1,4-phenylenebis(oxy)]dibenzene".
                || (central.is_none_or(|c| c.contains('(') && c.ends_with(')')) && same_rings(&u, &centre_doc))
                || (sites_on_chain && ring_copies(&u))
                // One more unit in the centre is a substituent like any other there:
                // "{2-[(dimethylphosphanyl)methyl]-2-methylpropane-1,3-diyl}bis(dimethylphosphane)".
                || rest_rank().is_some_and(|r| senior_rank(&u) < r)
                // Like hydrides the same way: "[silanediyldi(ethane-2,1-diyl)]bis(silane)",
                // "[plumbanediylbis(methylene)]bis(plumbane)" (P-44.1.1, P-68.2.6.2).
                || (central.is_none_or(|c| c.contains('(') && c.ends_with(')')) && senior_rank(&u) == senior_rank(&centre_doc) && senior_rank(&u) != usize::MAX && {
                    let e = crate::rules::HYDRIDE_SENIORITY[senior_rank(&u)];
                    // (None of these atoms in a ring, which would be senior to those in chains.)
                    let open = |x: &Doc| crate::chem::sssr(x).iter().flatten().all(|&i| x.atoms[i].el != e);
                    e != 6 && open(&u) && open(&centre_doc) && u.atoms.iter().filter(|a| a.el == e).count() == 1 && nb.iter().all(|&x| d.atoms[x].el == e)
                })
                // An acid is of a senior class whatever its skeleton (P-41).
                || (acid(&u) && !centre_acid())
                || units_ionic
        });
        if !senior {
            return false;
        }
        // A phosphane, silane, borane or the like in the centre is the parent of units that have
        // no suffix of their own (P-41, P-44.1.2): "(2,2-diphenylethenyl)phosphane". (A ring
        // nitrogen of the units comes before it.)
        let own_hydride = centre.iter().any(|&a| {
            matches!(d.atoms[a].el, 15 | 33 | 51 | 83 | 14 | 32 | 50 | 82 | 5) && d.atoms[a].charge == 0 && !all_rings.contains(&a) && !site_set.contains(&a) && {
                let own = crate::rules::HYDRIDE_SENIORITY.iter().position(|&e| e == d.atoms[a].el).unwrap_or(usize::MAX);
                parts.iter().all(|part| own < senior_rank(&part_doc(part)))
            }
        });
        if own_hydride && !units_have_suffix && !units_ionic {
            return false;
        }
    } else if !(ether_like || d.atoms[c].el == 6 || units_have_suffix || units_ionic || ring_before(d, c, parts)) {
        return false;
    }
    // A urea or thiourea as the centre ranks below acid units only (P-41):
    // "7,7′-[carbonylbis(azanediyl)]di(naphthalene-2-sulfonic acid)", but "N,N′-diphenylthiourea".
    if central.is_some_and(|c| ["carbonylbis(azanediyl)", "carbonothioylbis(azanediyl)", "carbonoselenoylbis(azanediyl)"].contains(&c)) {
        let acids = parts.iter().all(|part| {
            let u = d.extract(&crate::doc::Selection { atoms: part.iter().copied().collect(), ..Default::default() });
            crate::iupac::structure_to_name(&u).is_some_and(|n| n.ends_with(" acid"))
        });
        if !acids {
            return false;
        }
    }
    true
}

/// The tests of one unit that need no name: a ring joined by a side chain that holds no suffix
/// is no unit (the second value says it was that), nor is a plain chain, nor a carbon chain on
/// a carbon centre, which makes one longer chain (P-44.3).
fn unit_gate(d: &Doc, centre: &[usize], nb: &[usize], part: &[usize], ring_atoms: &HashSet<usize>) -> (bool, bool) {
    let c = match centre {
        [a, b] if d.neighbors(nb[0]).contains(b) && !d.neighbors(nb[0]).contains(a) && nb.iter().all(|&u| d.neighbors(u).contains(b)) => *b,
        _ => centre[0],
    };
    let sel = crate::doc::Selection { atoms: part.iter().copied().collect(), ..Default::default() };
    let unit = d.extract(&sel);
    let Some(attach) = part.iter().copied().find(|a| nb.contains(a)) else { return (false, false) };
    let Some(index) = part.iter().position(|&a| a == attach) else { return (false, false) };
    let unit_rings: HashSet<usize> = crate::chem::sssr(&unit).into_iter().flatten().collect();
    if unit.atoms[index].el == 6 && !unit_rings.is_empty() && !unit_rings.contains(&index) && !unit.atoms.iter().any(|a| matches!(a.el, 14 | 32 | 50 | 82 | 5 | 15 | 33 | 51 | 83) || a.charge != 0) {
        let mut chain = vec![index];
        let mut at = 0;
        while at < chain.len() {
            for y in unit.neighbors(chain[at]) {
                if !unit_rings.contains(&y) && !chain.contains(&y) {
                    chain.push(y);
                }
            }
            at += 1;
        }
        // (The carbon atom of a formazan is one of the parent's own.)
        if !crate::iupac::principal_group_atoms(&unit).iter().any(|a| chain.contains(a)) && !crate::iupac::formazan_carbon(&unit, index) {
            return (false, true);
        }
    }
    let hydroxylamine = unit.atoms[index].el == 8 && matches!(unit.neighbors(index)[..], [n] if unit.atoms[n].el == 7);
    if !may_be_multiplied(&unit) && !hydroxylamine {
        return (false, false);
    }
    let on_ring = d.neighbors(attach).into_iter().filter(|y| centre.contains(y)).all(|y| ring_atoms.contains(&y));
    let site_carbon = d.neighbors(attach).into_iter().filter(|y| centre.contains(y)).all(|y| d.atoms[y].el == 6);
    // (Whatever rings the unit has elsewhere: "N¹,N⁶-diphenylhexanediamide".)
    let chain_unit = site_carbon && d.atoms[c].el == 6 && unit.atoms[index].el == 6 && !unit_rings.contains(&index);
    (!(chain_unit && !on_ring) || crate::iupac::formazan_carbon(&unit, index), false)
}

/// The name of a centre of two rings with the configuration of the axis between them, which is
/// that of the whole compound: "(1M)-[1,1′-binaphthalene]-2,2′-diyl" (P-93.5.7.1).
fn with_axis(d: &Doc, centre: &[usize], central: &str) -> String {
    let named = || {
        // (The rings may have groups: "6,6′-dimethoxy[1,1′-biphenyl]-2,2′-diyl".)
        let locants = central.split("-bi").next()?.rsplit_once('[')?.1;
        if central.starts_with('(') {
            return None;
        }
        let (one, two) = locants.split_once(',')?;
        if centre.len() < 10 || !one.chars().all(|c| c.is_ascii_digit()) || two.strip_suffix('′') != Some(one) {
            return None;
        }
        match &crate::cip::descriptors(d).axes[..] {
            [(run, letter)] if run.len() == 2 && run.iter().all(|a| centre.contains(a)) => Some(format!("({one}{letter})-{central}")),
            _ => None,
        }
    };
    named().unwrap_or_else(|| central.to_string())
}

/// The place and the name of a unit, for a urea or a guanidine joined by its N′ those with that
/// nitrogen called N, the lower locant.
fn lower_nitrogen(locant: &str, name: &str) -> (String, String) {
    let two = ["urea", "guanidine"].iter().any(|w| name.ends_with(w));
    match locant {
        "1" if two && !name.contains(|c: char| c.is_ascii_digit()) => ("N".to_string(), name.to_string()),
        "N′" | "n′" if two => ("N".to_string(), other_nitrogen(name)),
        _ => (locant.to_string(), name.to_string()),
    }
}

/// The name of a urea or a guanidine with its two amino nitrogens called the other way round:
/// "N-benzylurea" as "N′-benzylurea", "N,N′,N′-trimethylurea" as "N,N,N′-trimethylurea".
fn other_nitrogen(name: &str) -> String {
    let c: Vec<char> = name.chars().collect();
    let (mut out, mut depth, mut k) = (String::new(), 0i32, 0);
    while k < c.len() {
        match c[k] {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            _ => {}
        }
        // A run of N-locants outside any enclosure: "N,N′-" (in lower case as the reader has it).
        let end = (k..c.len()).find(|&e| !matches!(c[e], 'N' | 'n' | '′' | '″' | ',')).unwrap_or(c.len());
        if depth == 0 && matches!(c[k], 'N' | 'n') && (k == 0 || c[k - 1] == '-') && end < c.len() && c[end] == '-' {
            let run: String = c[k..end].iter().collect::<String>().to_uppercase();
            let mut locs: Vec<&str> = run.split(',').map(|l| match l { "N" => "N′", "N′" => "N", l => l }).collect();
            locs.sort_by_key(|l| (l.contains('″'), l.chars().count()));
            out.push_str(&locs.join(","));
            k = end;
            continue;
        }
        out.push(c[k]);
        k += 1;
    }
    // (One simple group has no locant alone, and needs it here.)
    if out == name && !["urea", "thiourea", "selenourea", "guanidine"].contains(&name) { format!("N′-{name}") } else { out }
}

fn make(d: &Doc, centre: &[usize], central: &str, nb: &[usize], parts: &[Vec<usize>]) -> Option<String> {
    if !gate(d, centre, Some(central), nb, parts) {
        return None;
    }
    let central = &with_axis(d, centre, central);
    let c = match centre {
        [a, b] if d.neighbors(nb[0]).contains(b) && !d.neighbors(nb[0]).contains(a) && nb.iter().all(|&u| d.neighbors(u).contains(b)) => *b,
        _ => centre[0],
    };
    let big_centre = centre.len() > 2;
    let ring_atoms: HashSet<usize> = crate::chem::sssr(d).into_iter().flatten().collect();
    let mut names: Vec<String> = Vec::new();
    let mut locants: Vec<String> = Vec::new();
    // Each unit's own configuration, by locant: cited in front of the whole name.
    let mut fronts: Vec<Vec<(String, char)>> = Vec::new();
    // The letter that a unit has without a locant.
    let mut letters: Vec<Option<char>> = Vec::new();
    let mut mononuclear = false;
    // Whether the unit carries substituent prefixes of its own, which decides "bis" or "di".
    let mut substituted = false;
    // A mononuclear acid as the unit: "(1,4-phenylene)bis(phosphonic acid)" (P-67.1.1.2).
    let mut mono_acid = false;
    let out = (|| {
        for part in parts {
            let sel = crate::doc::Selection { atoms: part.iter().copied().collect(), ..Default::default() };
            let mut unit = d.extract(&sel);
            // Where the centre was attached, in the unit's own numbering.
            let attach = *part.iter().find(|&&a| nb.contains(&a))?;
            // (A phosphorus atom of five bonds keeps them, with hydrogen in the centre's place:
            // "(ethane-1,2-diyl)bis(methyl-λ⁵-phosphanone)".)
            if matches!(d.atoms[attach].el, 15 | 33 | 51 | 83) && d.atoms[attach].charge == 0 && !crate::smallacids::off() {
                let index = part.iter().position(|&a| a == attach)?;
                let hydrogens = d.bond_order_sum(attach) + d.implicit_h(attach) - unit.bond_order_sum(index);
                if d.bond_order_sum(attach) + d.implicit_h(attach) == 5 && unit.implicit_h(index) != hydrogens {
                    unit.atoms[index].hydrogens = u8::try_from(hydrogens).ok();
                }
            }
            // (On an oxygen atom of a carbon group an acid of phosphorus or its like makes an
            // ester: "ethane-1,2-diyl bis(dihydrogen phosphate)". One in a ring is a ring:
            // "2,2′-[ethane-1,2-diylbis(oxy)]bis(1,3,2λ⁵-dioxaphospholan-2-one)".)
            if matches!(d.atoms[attach].el, 5 | 15 | 33 | 51) && !ring_atoms.contains(&attach) && !crate::smallacids::off() && centre.iter().any(|&c| d.atoms[c].el == 6) && d.neighbors(attach).into_iter().any(|x| centre.contains(&x) && matches!(d.atoms[x].el, 8 | 16 | 34 | 52)) {
                return None;
            }
            let index = part.iter().position(|&a| a == attach)?;
            // A ring with a carbon chain on it and no suffix is named on the ring (P-44.1.2.2):
            // joined by an atom of that chain, it is no unit.
            // (So is one whose suffix is on the ring or beyond it: "benzoic acid" with a chain.)
            let unit_rings: HashSet<usize> = crate::chem::sssr(&unit).into_iter().flatten().collect();
            if unit.atoms[index].el == 6 && !unit_rings.is_empty() && !unit_rings.contains(&index) && !unit.atoms.iter().any(|a| matches!(a.el, 14 | 32 | 50 | 82 | 5 | 15 | 33 | 51 | 83) || a.charge != 0) {
                // The chain the centre is on, up to the rings.
                let mut chain = vec![index];
                let mut at = 0;
                while at < chain.len() {
                    for y in unit.neighbors(chain[at]) {
                        if !unit_rings.contains(&y) && !chain.contains(&y) {
                            chain.push(y);
                        }
                    }
                    at += 1;
                }
                if !crate::iupac::principal_group_atoms(&unit).iter().any(|a| chain.contains(a)) && !crate::iupac::formazan_carbon(&unit, index) {
                    CHEAP.with(|c| c.set(true));
                    return None;
                }
            }
            // (Hydroxylamine joined by its oxygen is a functional parent, P-68.3.1.1.1.2.)
            let hydroxylamine = unit.atoms[index].el == 8 && matches!(unit.neighbors(index)[..], [n] if unit.atoms[n].el == 7);
            if !may_be_multiplied(&unit) && !hydroxylamine {
                return None;
            }
            // A carbon centre between acyclic carbon units makes one longer chain, which is the
            // senior parent (P-44.3): "hepta-1,6-diene-3,5-dione", not a multiplicative name.
            // (A ring atom ends the chain: "2,2′-(naphthalene-2,3-diyl)diacetic acid", P-15.6.1.4.)
            let on_ring = d.neighbors(attach).into_iter().filter(|y| centre.contains(y)).all(|y| ring_atoms.contains(&y));
            // (Judged at the atom the unit is on: the oxygen of "[ethane-1,2-diylbis(oxy)]" ends a chain too.)
            let site_carbon = d.neighbors(attach).into_iter().filter(|y| centre.contains(y)).all(|y| d.atoms[y].el == 6);
            let chain_unit = site_carbon && d.atoms[c].el == 6 && unit.atoms[index].el == 6 && !unit_rings.contains(&index);
            if chain_unit && !on_ring && !crate::iupac::formazan_carbon(&unit, index) {
                let _ = (&centre, attach);
                return None;
            }
            // The unit is named with an azido group where the centre was: that group takes the
            // lowest locant left (the attachment outranks the unit's own prefixes, P-15.3.2.1),
            // and the unit's own name is what is left when the group is taken out of the name.
            let at_centre = d.neighbors(attach).into_iter().find(|y| centre.contains(y));
            let centre_pos = at_centre.map(|y| d.atoms[y].pos);
            // (With the wedge that starts at the unit's atom, which is that atom's configuration.)
            let joint = at_centre.and_then(|y| d.find_bond(attach, y)).map(|b| &d.bonds[b]).filter(|b| b.a == attach && matches!(b.stereo, crate::doc::Stereo::Wedge | crate::doc::Stereo::Hash)).map(|b| b.stereo).unwrap_or_default();
            // An acyl group on a chain of three or more chalcogen atoms is a unit named as the
            // ketone it makes there: "1,1′-trisulfanediyldi(propan-1-one)" (P-65.7.5.1,
            // P-68.4.1.3). On a shorter chain it is an anhydride or a peroxyanhydride.
            // So is one on a ring: "1,1′-(1,4-phenylene)di(ethan-1-one)", "(1,4-phenylene)bis(phenylmethanone)".
            let on_a_ring = on_ring && !unit_rings.contains(&index);
            // And on an azo link: "1,1′-diazenediyldi(ethan-1-one)".
            let on_azo = matches!(centre, [x, y] if d.atoms[*x].el == 7 && d.atoms[*y].el == 7 && d.find_bond(*x, *y).is_some_and(|b| d.bonds[b].order == 2));
            let acyl = on_a_ring || on_azo || centre.len() >= 3 && centre.iter().all(|&x| matches!(d.atoms[x].el, 8 | 16 | 34 | 52));
            let (loc, text, parent_len) = match if acyl { acyl_unit(&unit, index) } else { None } {
                Some(r) => r,
                None => with_joint(joint, || marked_unit(&unit, index, centre_pos))?,
            };
            // The letter of the phosphorus, silicon or sulfur atom that the unit is built on has no
            // locant and stays with the unit: "(1,4-phenylene)bis[(R)-ethyl(phenyl)phosphane]".
            // (It is that of the whole compound as well.)
            // (Cut out of the compound the unit may have lost the wedge that says it.)
            let front = text.strip_prefix('(').and_then(|t| t.split_once(')')).filter(|x| matches!(x.0, "R" | "S" | "r" | "s")).map(|x| x.1.trim_start_matches('-').to_string());
            let all = crate::cip::descriptors(d);
            let on: Vec<(usize, char)> = part.iter().filter(|&&a| crate::cip::own_centre(d, a)).filter_map(|&a| Some((a, *all.centres.get(&a)?))).collect();
            // (A numbered atom, one of a disilane, has a locant with its letter.)
            let mut deep = 0;
            let numbered = text.chars().any(|c| {
                deep += "([{".contains(c) as i32 - ")]}".contains(c) as i32;
                deep == 0 && c.is_ascii_digit()
            });
            let (text, letter) = match on[..] {
                [(a, c)] if front.is_some() || descriptor_letters(&text).is_empty() && (matches!(d.atoms[a].el, 16 | 34 | 52) || !numbered) => (front.unwrap_or(text), Some(c)),
                _ if front.is_some() => return None,
                _ => (text, None),
            };
            letters.push(letter);
            // A configuration of the unit's own, "(1E)" or "(2S)", is cited in front of the
            // whole name with the unit's primes, "(1E,1′E)-1,1′-sulfanediyldi(cyclooct-1-ene)",
            // and it is that of the whole compound, not of the unit with its marker (P-93.6).
            let (text, items) = match unit_front(&text) {
                Some((items, bare)) => {
                    let mut sorted: Vec<usize> = part.clone();
                    sorted.sort();
                    (bare, with_joint(joint, || unit_items(d, &sorted, &unit, index, centre_pos, &items))?)
                }
                None => (text, Vec::new()),
            };
            fronts.push(items);
            let methanone = acyl && (on_a_ring || on_azo) && text.ends_with("methanone");
            let acyl = acyl && (methanone || text.ends_with("-1-one")) && loc == "1" && acyl_unit(&unit, index).is_some();
            // A unit joined by its nitrogen is cited by its own name, which needs no locant
            // where the marked one did: "N,N′-methylenediethanamine" (P-15.3.2.2.1).
            let text = if loc == "N" { own_name(&unit, &text) } else { text };
            // A name of two words that is no acid (an ester, a salt) is no unit to multiply.
            if text.contains(' ') && (text.ends_with("ate") || text.ends_with("ite")) {
                return None;
            }
            // A chain on a ring atom is a unit only as the compound it is by itself: the
            // carbon of a ketone or the alkyl group of an ester is none ("1-oxoethane").
            if unit.atoms[index].el == 6 && crate::chem::sssr(&unit).is_empty() && !acyl {
                let letters = |t: &str| t.chars().filter(|c| c.is_ascii_alphabetic()).collect::<String>();
                let alone = crate::ionwords::without(|| crate::iupac::structure_to_name(&unit))?;
                // (Its configuration aside, which is cited in front of the whole name.)
                let alone = unit_front(&alone).map(|x| x.1).unwrap_or(alone);
                // ("propanethioic S-acid", "propane(dithioic acid)".)
                let acid = text.ends_with(" acid") || !crate::smallacids::off() && (text.ends_with("-acid") || text.ends_with(" acid)"));
                if letters(&alone) != letters(&text) || (text.contains(' ') && !acid) {
                    return None;
                }
            }
            // The unit's parent must have at least two skeletal atoms, or the centre and the
            // units would make one parent ("propanedioic acid", not "methylenediformic acid";
            // "benzene-1,4-dicarboxylic acid", not "(benzene-1,4-diyl)diformic acid"). A
            // mononuclear parent of another element is a parent of its own ("silane").
            // A unit joined by the nitrogen of its suffix is no part of one parent with the
            // centre: "N,N′-oxybis(N-methylmethanamine)" (P-15.3.2.4.1).
            // (Between carbon or chalcogen centres only: a phosphorus or silicon centre is the
            // parent of its amino groups.)
            let linking = centre.iter().all(|&x| matches!(d.atoms[x].el, 6 | 8 | 16 | 34 | 52));
            // (Amide units are senior to any such centre: "N,N′-[ethenyl(methyl)silanediyl]bis(N-methylacetamide)".)
            let linking = linking || text.ends_with("amide");
            // One chalcogen atom between two such atoms makes a chain of its own ("disiloxane").
            let hetero_chain = centre.len() == 1 && matches!(d.atoms[c].el, 8 | 16 | 34 | 52) && matches!(unit.atoms[index].el, 14 | 32 | 50 | 82 | 15 | 33 | 51 | 83 | 5);
            // (An alcohol or thiol of one carbon atom has no suffix that takes the carbon in:
            // "[oxydi(pyridazine-5,3,4-triyl)]tetramethanol", P-15.3.2.1.)
            let carbinol = matches!(text.as_str(), "methanol" | "methanethiol" | "methaneselenol" | "methanetellurol") && unit.atoms[index].el == 6;
            // (On a ring, with groups of its own too, and so are the amine and the ketone of one
            // carbon atom: "(1,3-phenylene)dimethanamine", "(1,4-phenylene)bis(phenylmethanol)".)
            let one_carbon = ["methanol", "methanethiol", "methaneselenol", "methanetellurol", "methanamine"].iter().any(|w| text.ends_with(w));
            // (So is an acid of sulfur, selenium or tellurium on one carbon atom, its ion and its
            // amide: "(1,4-phenylene)dimethanesulfonic acid", "oxydimethanesulfonate".)
            let sulfonic = unit.atoms[index].el == 6 && !crate::smallacids::off() && ["ic acid", "ate", "amide"].iter().filter_map(|w| text.strip_suffix(w)).any(|t| {
                ["sulfon", "sulfin", "selenon", "selenin", "telluron", "tellurin"].iter().any(|w| t.strip_suffix(w).is_some_and(|t| t.ends_with("methane")))
            });
            let carbinol = carbinol || sulfonic;
            let carbinol = carbinol || (methanone && acyl) || (on_a_ring && loc == "1" && one_carbon && unit.atoms[index].el == 6);
            // (So is a carbanion of one carbon atom: "(1,4-phenylene)bis(dicyanomethanide)", P-72.5.1.)
            let carbinol = carbinol || (text.ends_with("methanide") && unit.atoms[index].el == 6 && unit.atoms[index].charge == -1);
            if hetero_chain || (parent_len < 2 && !carbinol && !(loc.starts_with('N') && linking) && (unit.atoms[index].el == 6 || (!big_centre && !lambda_chalcogen(d, attach) && !matches!(unit.atoms[index].el, 14 | 32 | 50 | 82 | 15 | 33 | 51 | 83 | 5)))) {
                return None;
            }
            // Amine units joined by their nitrogen through carbon: the centre with those
            // nitrogens is a parent of its own, and it is the senior one when it holds more
            // amine groups than a unit does (P-44.1.1): "N,N,N′,N′-tetramethylethane-1,2-diamine",
            // but "N¹,N¹′-methylenedi(ethane-1,2-diamine)".
            let amines = |t: &str| if t.ends_with("tetramine") { 4 } else if t.ends_with("triamine") { 3 } else if t.ends_with("diamine") { 2 } else { 1 };
            let amine_name = |t: &str| t.ends_with("amine") || t.ends_with("aniline");
            // (On an oxygen or sulfur atom of the centre the nitrogen makes no amine with it:
            // "N,N′-[ethane-1,2-diylbis(boranediyloxy)]bis(N-ethylethanamine)", P-68.1.6.1.2.)
            let site_chalcogen = d.neighbors(attach).into_iter().filter(|y| centre.contains(y)).all(|y| matches!(d.atoms[y].el, 8 | 16 | 34 | 52));
            if loc.starts_with('N') && amine_name(&text) && centre.iter().any(|&x| d.atoms[x].el == 6) && !(site_chalcogen && centre.iter().any(|&x| d.atoms[x].el == 5)) {
                let own = amines(&text);
                if big_centre {
                    // The amine the centre makes with those nitrogens, named on its own: it is
                    // the parent when it holds more amine groups than a unit, or as many on
                    // another skeleton ("N¹,N³-bis(2-aminoethyl)propane-1,3-diamine"); a unit
                    // with more is the parent, "N¹,N¹′-[1,4-phenylenedi(ethane-2,1-diyl)]di(propane-1,3-diamine)"
                    // (P-62.2.4.1.3).
                    let sel = crate::doc::Selection { atoms: centre.iter().chain(nb.iter()).copied().collect(), ..Default::default() };
                    let held = plain_name(&d.extract(&sel))?;
                    // (The same parent with groups of its own on it is still the same parent:
                    // "N¹,N¹′-[azanediyldi(ethane-2,1-diyl)]di(ethane-1,2-diamine)".)
                    let same_parent = held.strip_suffix(text.as_str()).is_some_and(|head| head.is_empty() || head.ends_with(')') || head.ends_with("yl"));
                    // With as many in each, a ring amine is senior to a chain amine (P-44.1.2.2):
                    // "N,N′-[butane-1,4-diylbis(oxypropane-3,1-diyl)]bis(4-fluoroaniline)", but
                    // "N¹,N⁴-bis(4-bromophenyl)benzene-1,4-diamine".
                    let unit_ring = d.neighbors(attach).into_iter().any(|y| part.contains(&y) && ring_atoms.contains(&y));
                    let senior = amines(&held) < own || (amines(&held) == own && (same_parent || (unit_ring && !on_ring)));
                    if !amine_name(&held) || !senior {
                        return None;
                    }
                } else if own < parts.len() {
                    return None;
                }
            }
            // (So is the cation of a hydride of one atom: "(butane-1,4-diyl)bis(triphenylphosphanium)".)
            let onium = unit.atoms[index].charge == 1 && loc == "1" && !["phosphanium", "arsanium", "stibanium", "bismuthanium", "sulfanium", "selanium", "tellanium"].iter().all(|w| !text.ends_with(w));
            mononuclear = parent_len < 2 || onium;
            mono_acid = mononuclear && text.ends_with(" acid") && !sulfonic;
            // (An ion of a chain of like atoms is joined by its other end, which is the assembly's
            // to say: "(benzene-1,2-dicarbonyl)bis(disulfanylium)", P-73.5.1.2.)
            if !crate::smallacids::off() && unit.atoms.iter().any(|a| a.charge != 0) && ["sulfan", "selan", "tellan"].iter().any(|w| ["di", "tri", "tetra"].iter().any(|m| text == format!("{m}{w}ylium") || text == format!("{m}{w}ide"))) {
                return None;
            }
            // A locant in the unit's name means it carries prefixes of its own, so "bis".
            // (Behind its descriptors: "bis[(5aS,10bR)-9-(2,2-difluoroacetamido)-…-11-ium]".)
            let own = crate::iupac::split_descriptors(&text).1;
            // (Letters as locants too: "bis(P,P-dimethylphosphinous amide)".)
            let lettered = ["P", "S", "O", "B", "As", "Sb", "Si"].iter().any(|l| own.strip_prefix(l).is_some_and(|r| r.starts_with([',', '-', '′', '¹', '²'])));
            substituted = own.starts_with(|c: char| c.is_ascii_digit()) || own.starts_with('N') || lettered;
            // (Acetic and oxamic acid have no locants: "bis(oxoacetic acid)".)
            substituted = substituted || !crate::smallacids::off() && ["acetic acid", "oxamic acid"].iter().any(|w| own.strip_suffix(w).is_some_and(|h| !h.is_empty()));
            names.push(text);
            locants.push(loc);
        }
        Some(())
    })();
    out?;
    if names.iter().any(|x| *x != names[0]) || locants.iter().any(|x| *x != locants[0]) {
        return None;
    }
    // (Units of unlike configuration are left to the substitutive name.)
    if fronts.iter().any(|f| *f != fronts[0]) || letters.iter().any(|l| *l != letters[0]) {
        return None;
    }
    // A urea, thiourea or guanidine is joined by the N of the lower locant, its own groups
    // taking the other one: "N,N″-(1,4-phenylene)bis(N′-methylurea)".
    // (A unit with letter locants of its own up to N′, a hydrazide or a urea, leaves N″ and N‴ to
    // the second one: "N′,N‴-methylenediacetohydrazide", P-15.3.2.2.1; a guanidine has three.)
    let step = if ["urea", "hydrazide", "imidamide"].iter().any(|w| names[0].ends_with(w)) { 2 } else if names[0].ends_with("guanidine") { 3 } else { 1 };
    let sets = number_sets(&names[0]);
    (locants[0], names[0]) = lower_nitrogen(&locants[0], &names[0]);
    let unit = &names[0];
    // "di" or "bis": "bis" when "di" + the unit's name would read as another compound
    // ("diphosphonic acid"), or when the unit's name starts with a multiplying prefix.
    let joined = format!("di{}", unit);
    // "bis" before a substituted unit's name ("oxybis(4-bromobenzene)"), before a name that
    // starts with a multiplying prefix, and where "di" would read as another compound
    // ("diphosphonic acid"); "di" otherwise ("dibenzoic acid", P-16.3.3).
    let ambiguous = substituted || crate::names::name_to_structure(&joined).is_some() || crate::rules::MULT[2..].iter().any(|m| !m.is_empty() && unit.strip_prefix(m).is_some_and(|rest| !rest.starts_with('n')));
    // An ion of a mononuclear hydride as well: "diphosphanide" is the anion of diphosphane, so
    // "(1,4-phenylene)bis(phosphanide)" (P-72.5.1.1).
    let ambiguous = ambiguous
        || ["uide", "ide", "ium"].iter().find_map(|e| unit.strip_suffix(e)).is_some_and(|stem| stem.chars().all(|c| c.is_ascii_lowercase()) && crate::names::name_to_structure(&format!("di{stem}e")).is_some());
    // ("diborane" is another compound too, whatever number of hydrogens it is written with.)
    // ("dihydroxylamine" reads as an amine with two hydroxy groups.)
    let ambiguous = ambiguous || unit == "borane" || mono_acid || unit.ends_with("hydroxylamine");
    // ("diphosphoramidic" would be of diphosphoric acid: "bis(phosphoramidic acid)".)
    let ambiguous = ambiguous || !crate::smallacids::off() && ["phosphor", "arsor", "stibor", "boron", "borin", "phosphon", "phosphin", "arson", "arsin"].iter().any(|w| unit.starts_with(w)) && [" acid", "ide", "ate", "ite"].iter().any(|e| unit.ends_with(e)) && unit.contains(' ');
    // (A one-atom ion as the unit: "(1,4-phenylene)bis(methanide)", "bis(dicyanomethanide)".)
    let ambiguous = ambiguous || (mononuclear && ["anide", "anuide", "anium"].iter().any(|e| unit.ends_with(e)));
    let ambiguous = ambiguous || letters[0].is_some();
    // ("bis[bis(chloromethyl)-λ⁵-phosphanone]": the unit begins with such a prefix itself.)
    let ambiguous = ambiguous || !crate::smallacids::off() && crate::rules::MULT_COMPLEX[2..].iter().any(|m| !m.is_empty() && unit.strip_prefix(m).is_some_and(|rest| rest.starts_with(['(', '[', '{'])));
    let count = names.len();
    let mult = if ambiguous { crate::rules::MULT_COMPLEX.get(count).copied()? } else { crate::rules::MULT.get(count).copied()? };
    // The unit's name is enclosed when it is substituted or carries locants.
    // Also where it starts with a numerical term that "di" would run into:
    // "10,10′-(pyridine-2,3-diyl)di(decanoic acid)".
    let numerical = crate::rules::MULT[2..].iter().any(|m| !m.is_empty() && unit.strip_prefix(m).is_some_and(|rest| rest.starts_with('n')));
    let unit_text = if let Some(c) = letters[0] {
        format!("(({c})-{unit})")
    } else if ambiguous || numerical || unit.contains(|ch: char| ch.is_ascii_digit()) || unit.ends_with("-acid") || unit.ends_with(" acid)") {
        format!("({})", unit)
    } else {
        unit.clone()
    };
    // The locants of attachment: primed for the second unit, doubly primed for the third.
    // (Beside a group on its nitrogen a one-carbon amine needs the locant of its carbon atom:
    // "1,1′-(1,4-phenylene)bis(N-methylmethanamine)".)
    // (So does any such unit whose nitrogen takes groups: "1,1′-(1,3-phenylene)dimethanamine",
    // P-14.3.4.6.)
    let on_nitrogen = ["amine", "imine", "aminium", "iminium", "sulfonamide", "sulfinamide"].iter().any(|w| names[0].ends_with(w));
    // (Oxamic acid takes groups on its nitrogen atom alone, P-65.1.6.1.)
    let oxamic = !crate::smallacids::off() && names[0].ends_with("oxamic acid");
    let locant_text = if oxamic || mononuclear && locants[0] == "1" && !names[0].starts_with('N') && !on_nitrogen {
        String::new()
    } else {
        // (The third nitrogen of two guanidines has two primes and three more: "N″,N‴″-(ethane-
        // 1,2-diyl)bis(N,N,N′,N′-tetramethylguanidine)".)
        let step = if locants[0].starts_with('N') && !locants[0].contains(|c: char| "⁰¹²³⁴⁵⁶⁷⁸⁹".contains(c)) { step } else { sets };
        let step = step.max(primes_apart(&locants[0]).1 + 1);
        let list: Vec<String> = (0..count).map(|i| with_primes(&locants[0], i * step)).collect();
        format!("{}-", list.join(","))
    };
    // A central group with locants of its own is enclosed: "(ethane-1,2-diyl)di…".
    // So is a substituted one: "[ethenyl(methyl)silanediyl]".
    let compound = centre.len() > 1 && ["silane", "germane", "stannane", "plumbane"].iter().any(|w| ["diyl", "triyl"].iter().any(|k| central.strip_suffix(k).and_then(|h| h.strip_suffix(w)).is_some_and(|h| !h.is_empty())));
    let compound = compound || CENTRE_ATOMS.iter().any(|c| central.strip_suffix(c.0).is_some_and(|h| !h.is_empty() && h.chars().all(|x| x.is_ascii_lowercase())));
    // And one carbon atom with groups of its own: "(fluoromethylene)", "(phenylmethylene)",
    // or any other atom: "(tert-butylazanediyl)".
    let compound = compound || ["methylene", "methanetriyl"].iter().any(|w| central.strip_suffix(w).is_some_and(|h| !h.is_empty())) || (!crate::smallacids::off() && one_atom_with_groups(central)) || acyl_with_groups(central);
    // And a composite one: "[methylenebis(oxy)]" (P-15.3.1.2.2.2).
    let central_text = if bracketed_group(central) {
        // (Braces around a centre that holds a bracketed group of its own.)
        format!("{{{central}}}")
    } else if compound || central.contains('(') || central.contains(|ch: char| ch.is_ascii_digit()) || central.strip_suffix("nitrilo").is_some_and(|h| !h.is_empty()) {
        format!("({})", central)
    } else {
        central.to_string()
    };
    // A unit that came with square brackets of its own (around a stereodescriptor's group) is
    // enclosed in braces: "bis{4-[(2R)-butan-2-yl]benzene}" (P-16.5.4).
    let unit_text = match unit_text.strip_prefix('(').and_then(|u| u.strip_suffix(')')) {
        Some(inner) if !inner.contains('{') && (inner.contains("[(") || bracketed_group(inner)) => format!("{{{inner}}}"),
        _ => unit_text,
    };
    let front = if fronts[0].is_empty() {
        String::new()
    } else {
        let mut items: Vec<(String, char)> = (0..count).flat_map(|i| fronts[0].iter().map(move |(loc, letter)| (with_primes(loc, i * sets), *letter))).collect();
        items.sort_by_key(|x| place_in_order(&x.0));
        format!("({})-", items.iter().map(|(loc, letter)| format!("{loc}{letter}")).collect::<Vec<_>>().join(","))
    };
    let cand = crate::iupac::nest_enclosures(&format!("{}{}{}{}{}", front, locant_text, central_text, mult, unit_text));
    let back = crate::names::name_to_structure(&cand);
    let back = back?;
    if !crate::names::same_structure(&crate::formats::expand_labels(&back), &crate::formats::expand_labels(d)) {
        return None;
    }
    if !crate::smallacids::off() && !unit_is_senior_parent(d, &parts[0], &unit_text) {
        return None;
    }
    // The name must state the configuration drawn, no more and no less: one that the units'
    // names do not show (a unit that is cis in one place and trans in the other) is left to
    // the substitutive name. (A descriptor in an arm holds for each arm.)
    {
        let said = |c: &char| *c != '\u{39e}';
        let letters_of = |x: &Doc| {
            let c = crate::cip::descriptors(x);
            let mut v: Vec<char> = c.all().copied().filter(said).collect();
            v.sort();
            v
        };
        let drawn = letters_of(d);
        let in_units: Vec<char> = descriptor_letters(&unit_text).into_iter().filter(said).collect();
        let in_centre: Vec<char> = descriptor_letters(&central_text).into_iter().filter(said).collect();
        // (A letter in the arms is written once for all of them; those of stereocentres stand in
        // the core, each for itself.)
        let (in_core, in_arms): (Vec<char>, Vec<char>) = in_centre.iter().partition(|c| matches!(c, 'R' | 'S' | 'r' | 's'));
        let stated = |times: usize| {
            let mut v: Vec<char> = fronts[0].iter().map(|x| x.1).filter(said).collect::<Vec<char>>().repeat(count);
            v.extend(in_units.repeat(count));
            v.extend(in_core.iter());
            v.extend(in_arms.repeat(times));
            v.sort();
            v
        };
        if ![1, count, count / 2].iter().any(|&t| t > 0 && stated(t) == drawn) {
            return None;
        }
        // With the units' configuration in front, the name must read back as drawn too.
        if (!front.is_empty() || letters[0].is_some()) && letters_of(&back) != drawn {
            return None;
        }
    }
    // A configuration in the centre was worked out with markers in place of the units, and a
    // marker may rank otherwise than the unit does (P-92.1): the name stands only when it
    // reads back as the configuration drawn, judged by the substitutive names of both.
    if ["E)-", "Z)-", "\u{39e})-", "R)-", "S)-", "r)-", "s)-", "M)-", "P)-", "m)-", "p)-"].iter().any(|m| central.contains(m)) {
        // (Two like units may be cited either way round, so only the descriptors are compared.
        // The descriptors the name itself prints must be those of the structure as well: the
        // same double bond has one descriptor, whichever way the compound is named.)
        // (A descriptor in the unit's name, or in an arm, is written once and holds for each.)
        let (mine, theirs) = (plain_name(d), plain_name(&back));
        // (With a stereocentre in the centre the two names must be the same to the letter: "1R,2S"
        // and "1S,2R" can be two compounds.)
        if ["R)-", "S)-", "r)-", "s)-"].iter().any(|m| central.contains(m)) && mine.is_some() && mine != theirs {
            return None;
        }
        let own = mine.map(|n| descriptor_letters(&n));
        let in_arm = central.contains(")-azanylylidene") || central.contains(")-methanylylidene") || central.contains(")-ethene-2,1-diyl");
        let mut said: Vec<char> = Vec::new();
        let centre_letters = descriptor_letters(&central_text);
        said.extend(centre_letters.iter().filter(|c| matches!(c, 'R' | 'S' | 'r' | 's')));
        for _ in 0..if in_arm { count } else { 1 } {
            said.extend(centre_letters.iter().filter(|c| !matches!(c, 'R' | 'S' | 'r' | 's')));
        }
        for _ in 0..count {
            said.extend(descriptor_letters(&unit_text));
            // (And the units' own configuration, cited in front of the whole name.)
            said.extend(fronts[0].iter().map(|x| x.1));
        }
        said.sort();
        let agrees = match &own {
            Some(_) => own == theirs.map(|n| descriptor_letters(&n)) && own == Some(said),
            // No substitutive name to judge by ("diarsenyl" is no prefix here): the
            // descriptors of the two structures themselves, and the centre's own bond.
            None => {
                let all = |x: &Doc| {
                    let c = crate::cip::descriptors(x);
                    let mut v: Vec<char> = c.all().copied().collect();
                    v.sort();
                    v
                };
                let printed = central.strip_prefix('(').and_then(|r| r.split_once(')')).and_then(|x| x.0.chars().find(|c| matches!(c, 'E' | 'Z' | '\u{39e}')));
                centre.len() == 2 && printed.is_some() && crate::cip::descriptors(d).bond(centre[0], centre[1]) == printed && all(d) == all(&back)
            }
        };
        if !agrees {
            return None;
        }
    }
    Some(cand)
}

thread_local! {
    /// Set by `make` when it turns a candidate down before naming anything.
    static CHEAP: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

thread_local! {
    /// Set while a structure is named without multiplicative names, for comparison.
    static OFF: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Whether multiplicative names are switched off at the moment.
pub(crate) fn is_off() -> bool {
    OFF.with(|o| o.get())
}

/// A unit marked with an azido group where the centre is attached: its attachment locant,
/// from the marked structure's own numbering, and its name without the marker.
/// "1-azido-4-bromobenzene" → ("1", "4-bromobenzene"), "azidoacetic acid" → ("2", "acetic acid").
fn marked_unit(unit: &Doc, index: usize, pos: Option<egui::Pos2>) -> Option<(String, String, usize)> {
    // Markers in order: an azido group, which is always a prefix and sorts early, then the
    // halogens for atoms that take no nitrogen (silicon, phosphorus, boron).
    // A one-atom unit of phosphorus, arsenic, antimony or bismuth is named as it stands, with
    // hydrogen where the centre was: any marker on it makes a class name of its own
    // ("dimethylphosphinous bromide"). "(ethane-1,2-diyl)bis(dimethylphosphane)" (P-68.3.2.3.2.1).
    // A bare hydride of one atom is its own name: "(1,2-phenylene)bis(arsane)".
    let bare_hydrides = [(14u8, "silane"), (32, "germane"), (50, "stannane"), (82, "plumbane"), (15, "phosphane"), (33, "arsane"), (51, "stibane"), (83, "bismuthane"), (5, "borane")];
    if unit.atoms.len() == 1 && unit.atoms[0].charge == 0 && unit.atoms[0].isotope == 0 {
        if let Some(&(_, word)) = bare_hydrides.iter().find(|p| p.0 == unit.atoms[0].el) {
            return Some(("1".to_string(), word.to_string(), 1));
        }
    }
    // (Boron the same way: "[ethane-1,2-diylbis(oxymethylene)]bis(dimethylborane)", P-68.1.5.2.1.)
    let pnictogens = [(15u8, "phosphane"), (33, "arsane"), (51, "stibane"), (83, "bismuthane"), (5, "borane")];
    if let Some(&(e, word)) = pnictogens.iter().find(|p| p.0 == unit.atoms[index].el) {
        let plain = unit.neighbors(index).into_iter().all(|x| unit.atoms[x].el == 6) && unit.atoms.iter().filter(|a| a.el == e).count() == 1 && unit.atoms.iter().all(|a| a.charge == 0);
        if plain && free_places(unit, index) >= 1 {
            let name = crate::iupac::structure_to_name(unit)?;
            // (With five bonds on it too: "methanediylidenebis(trimethyl-λ⁵-phosphane)".)
            let marks = name.matches('\u{3bb}').count();
            let five = marks == 1 && !crate::smallacids::off() && name.ends_with(&format!("\u{3bb}⁵-{word}")) && unit.bond_order_sum(index) + unit.implicit_h(index) == 5;
            return (name.ends_with(word) && !name.contains(' ') && (marks == 0 || five)).then_some(("1".to_string(), name, 1));
        }
    }
    // A heterone of one such atom the same way: "(ethane-1,2-diyl)bis(dimethyl-λ⁵-phosphanone)"
    // (P-64.4.1).
    if let Some(word) = heterone_word(unit, index).filter(|_| !crate::smallacids::off() && free_places(unit, index) >= 1) {
        let name = crate::iupac::structure_to_name(unit)?;
        return (name.ends_with(&word) && !name.contains(' ')).then_some(("1".to_string(), name, 1));
    }
    // An imine of such an atom, joined by that atom, which has its letter: "P,P′-methylenebis[P,P-
    // dimethyl-N-(trimethylsilyl)-λ⁵-phosphanimine]" (P-68.3.2.3.1, P-74.2.1.2).
    if let Some((letter, word)) = imine_word(unit, index).filter(|_| !crate::smallacids::off() && free_places(unit, index) >= 1) {
        let name = crate::iupac::structure_to_name(unit)?;
        return (name.ends_with(word) && !name.contains(' ')).then_some((letter.to_string(), name, 1));
    }
    // And joined by its nitrogen atom: "N,N′-(ethane-1,2-diyl)bis(P,P,P-trimethyl-λ⁵-phosphanimine)".
    if let (7, 0, [p]) = (unit.atoms[index].el, unit.atoms[index].charge, &unit.neighbors(index)[..]) {
        if let Some((_, word)) = imine_word(unit, *p).filter(|_| !crate::smallacids::off() && free_places(unit, index) >= 1) {
            let name = crate::iupac::structure_to_name(unit)?;
            return (name.ends_with(word) && !name.contains(' ')).then_some(("N".to_string(), name, 1));
        }
    }
    // A λ hydride of sulfur or its kin: "(1,4-phenylene)bis(pentafluoro-λ⁶-sulfane)".
    if lambda_chalcogen(unit, index) && free_places(unit, index) >= 1 {
        return crate::iupac::hyper_chalcogen_unit(unit, index).map(|name| ("1".to_string(), name, 1));
    }
    // Hydroxylamine joined by its oxygen: "O,O′-(ethane-1,2-diyl)bis(hydroxylamine)"
    // (P-68.3.1.1.1.2). Any marker there would make another class of it.
    if unit.atoms[index].el == 8 && unit.atoms[index].charge == 0 {
        if let [n] = unit.neighbors(index)[..] {
            if unit.atoms[n].el == 7 && unit.find_bond(index, n).is_some_and(|b| unit.bonds[b].order == 1) {
                // (The parent itself; a nitrogen with groups of its own is named as an amine.)
                let bare = unit.atoms.len() == 2 && unit.atoms[n].charge == 0 && unit.atoms.iter().all(|a| a.isotope == 0);
                return bare.then(|| ("O".to_string(), "hydroxylamine".to_string(), 2));
            }
        }
    }
    for marker in ["azido", "bromo", "chloro", "fluoro", "iodo", "methyl"] {
        // A halogen marker is no use when the unit already has that halogen.
        if matches!(marker, "bromo" | "chloro" | "fluoro" | "iodo") && unit.atoms.iter().any(|a| a.el == element_of(marker)) {
            continue;
        }
        let Some(marked) = mark(unit, index, marker, pos) else { continue };
        ON_A_GROUP.with(|g| g.set(false));
        if let Some(r) = marked_name(&marked, index, marker) {
            return Some(r);
        }
        // (An atom of a side chain is there with every marker; in a large unit each of them
        // costs a long naming.)
        if unit.atoms.len() > 30 && ON_A_GROUP.with(|g| g.get()) {
            return None;
        }
    }
    None
}

thread_local! {
    /// Whether the last marker was on a substituent of the unit's parent.
    static ON_A_GROUP: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// A unit's name that starts with its own configuration, "(1E)cyclooct-1-ene": the items,
/// each a locant and a letter, and the name without them.
fn unit_front(text: &str) -> Option<(Vec<(String, char)>, String)> {
    if !text.starts_with('(') {
        return None;
    }
    let (inner, rest) = enclosed(text)?;
    let mut items = Vec::new();
    for item in inner.split(',') {
        let letter = item.chars().last()?;
        let loc = &item[..item.len() - letter.len_utf8()];
        let letter = match letter {
            'e' => 'E',
            'z' => 'Z',
            '\u{3be}' => '\u{39e}',
            c => c,
        };
        if !numbered(loc) || !matches!(letter, 'E' | 'Z' | 'R' | 'S' | 'r' | 's' | '\u{39e}') {
            return None;
        }
        items.push((loc.to_string(), letter));
    }
    let bare = rest.trim_start_matches('-');
    (!items.is_empty() && !bare.is_empty()).then(|| (items, bare.to_string()))
}

/// The numbering of a unit named with its marker, by the unit's own atoms.
fn marked_numbering(unit: &Doc, index: usize, pos: Option<egui::Pos2>) -> Option<std::collections::HashMap<usize, String>> {
    for marker in ["azido", "bromo", "chloro", "fluoro", "iodo", "methyl"] {
        if matches!(marker, "bromo" | "chloro" | "fluoro" | "iodo") && unit.atoms.iter().any(|a| a.el == element_of(marker)) {
            continue;
        }
        let Some(marked) = mark(unit, index, marker, pos) else { continue };
        if marked_name(&marked, index, marker).is_some() {
            return crate::iupac::with_unit_marker(marker, || crate::iupac::structure_to_name_raw(&marked)).map(|x| x.1);
        }
    }
    None
}

/// The items of a unit's configuration with the letters they have in the whole compound:
/// `part` holds the compound's atoms in the unit's own order.
fn unit_items(d: &Doc, part: &[usize], unit: &Doc, index: usize, pos: Option<egui::Pos2>, items: &[(String, char)]) -> Option<Vec<(String, char)>> {
    let map = marked_numbering(unit, index, pos)?;
    let desc = crate::cip::descriptors(d);
    let number = |l: &str| numbered(l).then(|| place_in_order(l));
    let mut out = Vec::new();
    for (loc, letter) in items {
        let at: Vec<usize> = (0..unit.atoms.len()).filter(|u| map.get(u).is_some_and(|l| primes_apart(l) == primes_apart(loc))).collect();
        let [u] = at[..] else { return None };
        let x = *part.get(u)?;
        let found = if crate::cip::is_centre(*letter) {
            desc.centres.get(&x).copied()
        } else {
            let own = number(loc)?;
            let hits: Vec<char> = desc
                .bonds
                .iter()
                .filter(|((a, b), _)| {
                    let other = if *a == x {
                        *b
                    } else if *b == x {
                        *a
                    } else {
                        return false;
                    };
                    // (A double bond is cited at the lower of its two locants.)
                    match part.iter().position(|&p| p == other) {
                        Some(v) => map.get(&v).and_then(|l| number(l)).is_none_or(|n| n > own),
                        None => false,
                    }
                })
                .map(|x| *x.1)
                .collect();
            match hits[..] {
                [c] => Some(c),
                _ => None,
            }
        };
        out.push((loc.clone(), found?));
    }
    Some(out)
}

/// A unit with a ring, given by its SMILES, on the atom the centre was on.
fn with_ring(unit: &Doc, index: usize, ring: &str) -> Option<Doc> {
    let ring = crate::formats::parse_smiles(ring).ok()?;
    let mut marked = unit.clone();
    let off = marked.atoms.len();
    for a in &ring.atoms {
        marked.atoms.push(a.clone());
    }
    for b in &ring.bonds {
        let mut nb = b.clone();
        nb.a += off;
        nb.b += off;
        marked.bonds.push(nb);
    }
    marked.add_bond(index, off, 1, Default::default())?;
    Some(marked)
}

/// An acyl carbon as a unit: the ketone it would be with a carbon group where the centre is,
/// "ethan-1-one" for an acetyl group. Named with a phenyl group there, which is then taken out
/// of the name: "1-phenylpropan-1-one" → ("1", "propan-1-one").
fn acyl_unit(unit: &Doc, index: usize) -> Option<(String, String, usize)> {
    let at = &unit.atoms[index];
    let around = unit.neighbors(index);
    let oxo = |y: usize| unit.atoms[y].el == 8 && unit.atoms[y].charge == 0 && unit.neighbors(y).len() == 1 && unit.find_bond(index, y).is_some_and(|b| unit.bonds[b].order == 2);
    // The ketone of one carbon atom, with a ring on it: "phenylmethanone" for a benzoyl group,
    // named with a cyclobutyl group where the centre is.
    if let [a, b] = around[..] {
        let other = if oxo(a) { b } else { a };
        if at.el == 6 && at.charge == 0 && oxo(a) != oxo(b) && crate::chem::sssr(unit).iter().any(|r| r.contains(&other)) {
            let name = plain_name(&with_ring(unit, index, "C1CCC1")?)?;
            if name.matches("cyclobutyl").count() != 1 || !name.ends_with("methanone") {
                return None;
            }
            let text = match name.strip_prefix("cyclobutyl") {
                Some(rest) => {
                    let (inner, tail) = enclosed(rest)?;
                    if tail != "methanone" {
                        return None;
                    }
                    if inner.chars().all(|c| c.is_ascii_lowercase()) { format!("{inner}{tail}") } else { rest.to_string() }
                }
                None => format!("{}methanone", name.strip_suffix("(cyclobutyl)methanone")?),
            };
            return Some(("1".to_string(), text, 1));
        }
    }
    if at.el != 6 || at.charge != 0 || around.len() != 2 || around.iter().filter(|&&y| oxo(y)).count() != 1 || around.iter().any(|&y| !oxo(y) && unit.atoms[y].el != 6) || free_places(unit, index) < 1 {
        return None;
    }
    if !crate::chem::sssr(unit).is_empty() {
        return None;
    }
    let name = plain_name(&with_ring(unit, index, "c1ccccc1")?)?;
    if name.matches("phenyl").count() != 1 || !name.ends_with("-1-one") {
        return None;
    }
    let text = if name.contains("-1-phenyl") { name.replacen("-1-phenyl", "", 1) } else { name.strip_prefix("1-phenyl")?.to_string() };
    let carbons = unit.atoms.iter().filter(|a| a.el == 6).count();
    Some(("1".to_string(), text, carbons))
}

/// The unbranched chain of like chalcogen atoms an atom belongs to, from one end to the other
/// (empty for another atom or a ring).
fn chalcogen_chain(d: &Doc, a: usize) -> Vec<usize> {
    let el = d.atoms[a].el;
    if !matches!(el, 8 | 16 | 34 | 52) {
        return Vec::new();
    }
    let like = |x: usize| d.atoms[x].el == el && d.atoms[x].charge == 0 && d.neighbors(x).len() <= 2 && d.bonds.iter().filter(|b| b.a == x || b.b == x).all(|b| b.order == 1);
    if !like(a) {
        return Vec::new();
    }
    let step = |from: usize, at: usize| d.neighbors(at).into_iter().find(|&y| y != from && like(y));
    // To one end, then back along the whole chain.
    let (mut prev, mut at) = (usize::MAX, a);
    let mut guard = 0;
    while let Some(y) = step(prev, at) {
        (prev, at) = (at, y);
        guard += 1;
        if guard > d.atoms.len() {
            return Vec::new();
        }
    }
    let mut chain = vec![at];
    let (mut prev, mut at) = (usize::MAX, at);
    while let Some(y) = step(prev, at) {
        if chain.contains(&y) {
            return Vec::new();
        }
        chain.push(y);
        (prev, at) = (at, y);
    }
    chain
}

/// The element a marker is made of.
fn element_of(marker: &str) -> u8 {
    match marker {
        "bromo" => 35,
        "chloro" => 17,
        "fluoro" => 9,
        "iodo" => 53,
        "methyl" => 6,
        _ => 7,
    }
}

/// Carries a wavy bond over to the marker: the bond from `site` to a unit says the
/// configuration of a double bond at `site` is unspecified, and the marker stands for the unit.
fn keep_wavy(d: &Doc, centre: &[usize], site: usize, marked: &mut Doc, place: usize, first_new: usize) {
    let wavy = d.bonds.iter().any(|b| (b.a == site || b.b == site) && !centre.contains(&b.other(site)) && b.stereo == crate::doc::Stereo::Wavy);
    if !wavy {
        return;
    }
    if let Some(b) = marked.bonds.iter_mut().find(|b| (b.a == place && b.b >= first_new) || (b.b == place && b.a >= first_new)) {
        b.stereo = crate::doc::Stereo::Wavy;
    }
}

/// A copy of the unit with the marker group on `index`.
fn mark(unit: &Doc, index: usize, marker: &str, pos: Option<egui::Pos2>) -> Option<Doc> {
    let mut marked = unit.clone();
    mark_at(&mut marked, index, marker, pos)?;
    Some(marked)
}

fn marked_name(marked: &Doc, index: usize, marker: &str) -> Option<(String, String, usize)> {
    let raw = crate::iupac::with_unit_marker(marker, || crate::iupac::structure_to_name_raw(marked));
    let map = raw.map(|x| x.1).unwrap_or_default();
    let name = crate::iupac::with_unit_marker(marker, || crate::iupac::structure_to_name(marked))?;
    let at = name.find(marker)?;
    let head = &name[..at];
    // The centre must be on the unit's parent: a marker inside a compound prefix is on one of
    // the parent's substituents, where a unit cannot be joined.
    let open = head.chars().filter(|c| "([{".contains(*c)).count();
    let shut = head.chars().filter(|c| ")]}".contains(*c)).count();
    if open > shut {
        ON_A_GROUP.with(|g| g.set(true));
        return None;
    }
    let tail = name[at + marker.len()..].trim_start_matches('-');
    // The marker's own locant, when the name cites one: the part after the last hyphen before
    // it ("1-azido…", "N¹-azido…"). Hyphens are ASCII, so slicing there is safe.
    let trimmed = head.trim_end_matches('-');
    let (loc_start, cited) = match trimmed.rfind('-') {
        Some(k) => (k + 1, trimmed[k + 1..].to_string()),
        None => (0, trimmed.to_string()),
    };
    // The attachment's locant: from the numbering, else the one the name cites, else 1 when
    // the marker is the only substituent (P-14.3.4.2).
    let locant = match map.get(&index) {
        Some(l) => l.clone(),
        // A locant the numbering does not hold: one on nitrogen ("N¹"), as the name cites it.
        None if !cited.is_empty() && cited.starts_with(|c: char| c.is_ascii_digit() || c == 'N') && cited.chars().all(|c| c.is_ascii_digit() || c == 'N' || "¹²³⁴⁵⁶⁷⁸⁹′″".contains(c)) => cited.clone(),
        None if head.is_empty() => "1".to_string(),
        None => return None,
    };
    // A locant on nitrogen is only right when the name itself cites it there.
    if locant.starts_with('N') && cited != locant {
        return None;
    }
    let _ = &loc_start;
    let keep = if cited.is_empty() || cited == locant { &head[..loc_start] } else { head };
    // (A group before the marker keeps its hyphen where a locant follows:
    // "6-amino-2-(dicyanomethylidene)-…", not "6-amino2-…".)
    let locant_next = tail.starts_with(|c: char| c.is_ascii_digit()) || (tail.starts_with('N') && tail[1..].starts_with(|c: char| c == '-' || c == ',' || "¹²³⁴⁵⁶⁷⁸⁹′″".contains(c)));
    let kept = keep.trim_end_matches('-');
    // (So does the unit's own descriptor: "(Z)-benzene-1-carbohydrazonamide".)
    let config = !crate::smallacids::off() && crate::iupac::cited_descriptors(kept) > 0 && enclosed(kept).is_some_and(|x| x.1.is_empty());
    let mut text = if (locant_next || config) && !kept.is_empty() { format!("{kept}-{tail}") } else { format!("{kept}{tail}") };
    // Every other place taken by one kind of atom or group: no locants
    // ("1,1′-methylenebis(pentafluorodisilane)", P-14.3.4.5).
    if let Some((locs, rest)) = text.split_once('-') {
        let halo = ["fluoro", "chloro", "bromo", "iodo"].iter().any(|w| crate::rules::MULT[2..].iter().any(|m| !m.is_empty() && rest.strip_prefix(m).is_some_and(|r| r.starts_with(w))));
        let plain = halo && locs.contains(',') && locs.chars().all(|c| c.is_ascii_digit() || c == ',') && rest.chars().all(|c| c.is_ascii_lowercase());
        let own = marked.atoms.len().saturating_sub(if marker == "azido" { 3 } else { 1 });
        let full = (0..own).all(|a| marked.implicit_h(a) == 0);
        if plain && full {
            text = rest.to_string();
        }
    }
    // A mononuclear unit is written as it is named alone: "trimethylsilane".
    let hydrides = [(14u8, "silane"), (32, "germane"), (50, "stannane"), (82, "plumbane"), (15, "phosphane"), (33, "arsane"), (51, "stibane"), (83, "bismuthane")];
    let mono = hydrides.iter().any(|&(e, w)| text.ends_with(w) && marked.atoms.iter().filter(|a| a.el == e).count() == 1 && marked.atoms[index].el == e);
    // (So is a carbanion of one carbon atom: "dicyanomethanide", P-72.5.1.1.)
    let mono = mono || (text.ends_with("methanide") && marked.atoms[index].el == 6 && marked.atoms[index].charge == -1);
    // Without the marker in front of it the first simple prefix has no marks of its own:
    // "chloro(methyl)silane", "tert-butoxydi(methyl)silane", "3-methyltrisulfane" (P-16.5.1.3).
    if head.is_empty() {
        if let Some(open) = crate::iupac::first_prefix_open(&text).filter(|t| !t.contains(|c: char| c.is_ascii_digit()) && crate::names::name_to_structure(t).is_some()) {
            text = open;
        }
    }
    // A ring named by replacement keeps the locant of its one heteroatom in a name that has
    // other locants: "1,1′-methylenebis(1-azacyclododecane)" (P-31.1.4.2.4).
    let replaced = ["aza", "oxa", "thia", "selena", "tellura", "phospha", "arsa", "sila", "germa", "stanna", "bora"];
    if replaced.iter().any(|r| text.strip_prefix(r).is_some_and(|t| t.starts_with("cyclo") && t.chars().all(|c| c.is_ascii_lowercase()))) {
        text = format!("1-{text}");
    }
    // A chain of like chalcogen atoms has a place at each end and no other, so its own name
    // needs no locants; in a unit the centre takes one end and the group at the other end is
    // cited with its locant: "1,1′-(ethane-1,2-diyl)bis(3-methyltrisulfane)" (P-51.4.1.2).
    let chain = chalcogen_chain(marked, index);
    if chain.len() >= 3 && !text.starts_with(|c: char| c.is_ascii_digit()) && locant == "1" {
        let stem = match marked.atoms[index].el {
            8 => "oxidane",
            16 => "sulfane",
            34 => "selane",
            _ => "tellane",
        };
        let parent = format!("{}{stem}", crate::rules::MULT.get(chain.len()).copied()?);
        if let Some(prefix) = text.strip_suffix(parent.as_str()).filter(|p| !p.is_empty()) {
            text = format!("{}-{prefix}{parent}", chain.len());
        }
    }
    // How many skeletal atoms the unit's parent has, so that a centre and its units are not
    // named apart when together they are one parent.
    // An acid of one phosphorus, arsenic, antimony or boron atom is mononuclear as well:
    // "phosphonic acid", "methylphosphinic acid".
    let mono_acid = matches!(marked.atoms[index].el, 15 | 33 | 51 | 5)
        && text.ends_with(" acid")
        && !text.contains(|c: char| c.is_ascii_digit())
        && marked.atoms.iter().filter(|a| a.el == marked.atoms[index].el).count() == 1
        && (0..marked.atoms.len()).all(|a| a == index || marked.atoms[a].el == 6 || marked.atoms[a].el == 7 || marked.neighbors(a).contains(&index));
    let parent_len = if mono || mono_acid { 1 } else if map.is_empty() { marked.atoms.len().saturating_sub(if marker == "azido" { 3 } else { 1 }) } else { map.len() };
    (!text.is_empty() && !text.contains(marker)).then_some((locant, text, parent_len))
}

/// The parent's word where the atom has one doubly bonded oxygen or chalcogen atom and else only
/// carbon and hydrogen on it, and no other atom of its kind is in the unit: "phosphanone",
/// "phosphanethione", "silanone".
fn heterone_word(unit: &Doc, index: usize) -> Option<String> {
    let words = [(15u8, "phosphane"), (33, "arsane"), (51, "stibane"), (83, "bismuthane"), (14, "silane"), (32, "germane"), (50, "stannane"), (82, "plumbane")];
    let el = unit.atoms[index].el;
    let word = words.iter().find(|w| w.0 == el)?.1;
    // (The atom of a ring is named with its ring: "1λ⁵-phospholan-1-one".)
    if crate::chem::sssr(unit).iter().any(|r| r.contains(&index)) {
        return None;
    }
    let mut chal = Vec::new();
    for x in unit.neighbors(index) {
        let order = unit.find_bond(index, x).map_or(0, |b| unit.bonds[b].order);
        match (unit.atoms[x].el, order) {
            (1 | 6, 1) => {}
            (e @ (8 | 16 | 34 | 52), 2) if unit.neighbors(x).len() == 1 => chal.push(e),
            _ => return None,
        }
    }
    let [e] = chal[..] else { return None };
    if unit.atoms.iter().filter(|a| a.el == el).count() != 1 || unit.atoms[index].charge != 0 {
        return None;
    }
    Some(match e {
        8 => format!("{}one", &word[..word.len() - 1]),
        16 => format!("{word}thione"),
        34 => format!("{word}selone"),
        _ => format!("{word}tellone"),
    })
}

/// The letter and the parent's word where the atom has one doubly bonded nitrogen atom outside
/// rings and else only carbon and hydrogen on it, and no other atom of its kind is in the unit:
/// "phosphanimine".
fn imine_word(unit: &Doc, index: usize) -> Option<(&'static str, &'static str)> {
    let words = [(15u8, "P", "phosphanimine"), (33, "As", "arsanimine"), (51, "Sb", "stibanimine"), (14, "Si", "silanimine")];
    let el = unit.atoms[index].el;
    let &(_, letter, word) = words.iter().find(|w| w.0 == el)?;
    if unit.atoms[index].charge != 0 || unit.atoms.iter().filter(|a| a.el == el).count() != 1 && el != 14 {
        return None;
    }
    let rings = crate::chem::sssr(unit);
    let mut nitrogens = 0;
    for x in unit.neighbors(index) {
        let order = unit.find_bond(index, x).map_or(0, |b| unit.bonds[b].order);
        match (unit.atoms[x].el, order) {
            (1 | 6, 1) => {}
            (7, 2) if unit.atoms[x].charge == 0 && !rings.iter().any(|r| r.contains(&x)) => nitrogens += 1,
            _ => return None,
        }
    }
    (nitrogens == 1 && !rings.iter().any(|r| r.contains(&index))).then_some((letter, word))
}

/// The unit's name as it stands alone, where that is the marked name less the locants a lone
/// suffix does not need ("ethanamine" for "ethan-1-amine"); the marked name otherwise.
fn own_name(unit: &Doc, marked: &str) -> String {
    match crate::ionwords::without(|| crate::iupac::structure_to_name(unit)) {
        Some(plain) if plain.len() < marked.len() && marked.replace("-1-", "") == plain => plain,
        _ => marked.to_string(),
    }
}

thread_local! {
    /// Set while a typed name is read, where one that cannot be read must not hold up the
    /// window for seconds.
    static TYPED: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Reads a typed name (see `TYPED`).
pub(crate) fn typed<T>(f: impl FnOnce() -> T) -> T {
    let before = TYPED.with(|t| t.replace(true));
    let out = f();
    TYPED.with(|t| t.set(before));
    out
}

/// The switches of this reader, as a number; none while it tries out configurations.
pub(crate) fn reading_state() -> Option<u64> {
    let plain = FLIP.with(|f| f.get()) == 0 && OTHERS.with(|o| o.borrow().is_empty()) && UNITS_TOLD.with(|u| u.get()) == 0;
    plain.then(|| 4 * depth() as u64 + 2 * u64::from(TYPED.with(|t| t.get())) + u64::from(OFF.with(|o| o.get())))
}

/// Whether a typed name is being read, and not a candidate inside the making of a name.
pub(crate) fn reading_typed() -> bool {
    TYPED.with(|t| t.get()) && !crate::iupac::naming()
}

/// The atom of `unit` that carries the centre, for a name that says its locant: the atom whose
/// marked name gives that locant and leaves this very unit name (the reverse of `marked_unit`).
/// Both answers: the atom at the stated locant, and the first one that leaves this unit name at
/// another locant.
fn attachments(unit: &Doc, unit_text: &str, locant: Option<&str>) -> (Option<usize>, Option<usize>) {
    let mut fallback = None;
    // (The nitrogens of a urea are alike: "N′,N‴-…bis(N-methylurea)" is "N,N″-…bis(N′-methylurea)".)
    let (given, wanted) = lower_nitrogen(locant.unwrap_or(""), unit_text);
    // ("N1" for "N¹".)
    let raised = |t: &str| t.chars().map(|c| c.to_digit(10).and_then(|k| "⁰¹²³⁴⁵⁶⁷⁸⁹".chars().nth(k as usize)).unwrap_or(c)).collect::<String>();
    let given = if given.starts_with(['N', 'n']) { raised(&given) } else { given };
    let on_nitrogen = given.starts_with(['N', 'n']);
    let (locant, unit_text) = (locant.map(|_| given.as_str()), wanted.as_str());
    // (The atom with this number in the unit's own name is nearly always the one: it is asked
    // first, for asking costs a naming.)
    let likely = locant.filter(|l| l.starts_with(|c: char| c.is_ascii_digit())).and_then(|l| place_by_number(unit, Some(l), None));
    // (In a large unit of a typed name the others are asked only where the unit's text is in
    // Formula's own words: another writer's no marked name can leave, and `stated_attachment`
    // reads it as it stands.)
    let flat = |t: &str| t.chars().filter(|c| !matches!(c, '(' | ')' | '[' | ']' | '{' | '}')).collect::<String>().replace('\'', "\u{2032}").to_lowercase();
    let others = unit.atoms.len() <= 30 || !reading_typed() || likely.is_none() && crate::iupac::structure_to_name(unit).is_some_and(|n| flat(&n) == flat(unit_text));
    let mut unsaid: Vec<usize> = Vec::new();
    for a in likely.into_iter().chain((0..unit.atoms.len()).filter(|&a| others && Some(a) != likely)) {
        // (A letter N is a nitrogen atom's, whatever else would leave the same name.)
        if free_places(unit, a) < 1 || on_nitrogen && unit.atoms[a].el != 7 {
            continue;
        }
        // (An acyl carbon answers as the ketone a multiplied name calls it too: "ethan-1-one".)
        for (loc, text, _) in [marked_unit(unit, a, None), acyl_unit(unit, a)].into_iter().flatten() {
            let text = if loc == "N" { own_name(unit, &text) } else { text };
            // (The unit as read has no configuration: the marks that say so are not in the name.)
            let text = crate::iupac::without_unspecified(&text).unwrap_or(text);
            let text = unit_front(&text).filter(|x| x.0.iter().all(|i| i.1 == '\u{39e}')).map(|x| x.1).unwrap_or(text);
            let (loc, text) = lower_nitrogen(&loc, &text);
            // (Enclosing marks aside: "tert-butoxydimethylsilane" and "(tert-butoxy)di(methyl)silane".)
            let flat = |t: &str| t.chars().filter(|c| !matches!(c, '(' | ')' | '[' | ']' | '{' | '}')).collect::<String>();
            // (Or its groups in another order than Formula's, where the name has no numbers:
            // "dimethyl(ethoxy)silane".)
            let letters = |t: &str| { let mut l: Vec<char> = flat(t).to_lowercase().chars().collect(); l.sort_unstable(); l };
            let reordered = || locant.is_none() && reading_typed() && !unit_text.contains(|c: char| c.is_ascii_digit()) && letters(&text) == letters(unit_text);
            if !flat(&text).eq_ignore_ascii_case(&flat(unit_text)) && !reordered() {
                continue;
            }
            match locant {
                // (The name may have come in lower case: "n" for the locant "N".)
                Some(l) if l.eq_ignore_ascii_case(&loc) => return (Some(a), None),
                Some(_) => {}
                None if crate::smallacids::off() => return (Some(a), None),
                None => {
                    unsaid.push(a);
                    break;
                }
            }
            fallback.get_or_insert(a);
        }
    }
    // (With no place said the atoms that leave this name are alike, or it is not known which of a
    // ring's atoms is meant: "methylenebis(pyridine)".)
    if let Some(&first) = unsaid.first() {
        let classes = atom_classes(unit);
        let ring_atoms: HashSet<usize> = crate::chem::sssr(unit).into_iter().flatten().collect();
        let open = unsaid.iter().any(|&a| classes[a] != classes[first]) && unsaid.iter().any(|a| ring_atoms.contains(a));
        return ((!open).then_some(first), None);
    }
    (None, fallback)
}

/// Where a unit is joined that comes without a number after the word of a centre: an amide or an
/// amine on a chain of carbon atoms by its nitrogen atom ("ethylenebis(stearamide)",
/// "methylenebisacrylamide"), so morpholine and its kin on any centre ("sulfonyldimorpholine").
/// None where the name says something else: "ethylenediacetate" is the ester of the diol.
fn unsaid_place<'a>(central: &str, unit_text: &str, locant: Option<&'a str>) -> Option<Option<&'a str>> {
    if locant.is_some() || crate::smallacids::off() {
        return Some(locant);
    }
    let (central, unit) = (central.to_ascii_lowercase(), unit_text.to_ascii_lowercase());
    let older = OLDER_CHAINS.contains(&central.as_str());
    let chain = older || central == "methylene" || central.ends_with("phenylene") || central.ends_with("ane-1,2-diyl");
    match unit.as_str() {
        "morpholine" | "thiomorpholine" => return Some(Some("4")),
        "piperazine" | "pyrrolidine" | "azetidine" | "aziridine" => return Some(Some("1")),
        "piperidine" if ["carbonyl", "sulfonyl", "phosphoryl", "oyl", "alyl"].iter().any(|w| central.ends_with(w)) => return Some(Some("1")),
        _ => {}
    }
    if !chain {
        return Some(locant);
    }
    // (So aniline, which methylene joins by its ring.)
    if (unit.ends_with("amide") || unit.ends_with("imide") || unit.ends_with("ylamine")) && !unit.ends_with("imidamide") || older && unit.ends_with("aniline") {
        return Some(Some("N"));
    }
    if older && matches!(unit.as_str(), "carbamodithioate" | "dithiocarbamate" | "carbamodithioic acid" | "dithiocarbamic acid") {
        return Some(Some("N"));
    }
    let own_kind = ["phosph", "bor", "ars", "stib", "sil"].iter().any(|w| unit.contains(w));
    if older && (unit.ends_with("ate") && !own_kind || ["sulfanyl", "mercapto", "thioglycol"].iter().any(|w| unit.starts_with(w))) {
        return None;
    }
    Some(locant)
}

/// The atom a unit's last word names, "…-λ⁵-phosphane", "…silane", where the unit has one such atom
/// and a hydrogen atom is on it.
fn hydride_atom(unit: &Doc, unit_text: &str) -> Option<usize> {
    let words = [("phosphane", 15u8), ("arsane", 33), ("stibane", 51), ("silane", 14), ("germane", 32), ("stannane", 50), ("borane", 5)];
    let el = words.iter().find(|w| unit_text.ends_with(w.0)).filter(|_| !crate::smallacids::off())?.1;
    let at: Vec<usize> = (0..unit.atoms.len()).filter(|&a| unit.atoms[a].el == el).collect();
    let [a] = at[..] else { return None };
    (free_places(unit, a) >= 1 && unit.implicit_h(a) >= 1).then_some(a)
}

/// The atom the centre goes on where the unit's marked name has not told it: the one its own
/// numbering gives the stated number ("4,4′-oxybis(methylbenzene)" is no ether of benzyl
/// alcohol), or its only nitrogen atom with a hydrogen for a plain "N". A number no atom has
/// leaves the name unread; a unit without numbers (a urea) is joined at the atom found otherwise.
fn place_by_number(unit: &Doc, locant: Option<&str>, other: Option<usize>) -> Option<usize> {
    let l = locant.unwrap_or("");
    if l.eq_ignore_ascii_case("n") {
        let ns: Vec<usize> = (0..unit.atoms.len()).filter(|&a| unit.atoms[a].el == 7 && free_places(unit, a) >= 1).collect();
        return match ns[..] {
            [a] => Some(a),
            _ => other,
        };
    }
    if !numbered(l) {
        return other;
    }
    // (With primes, "4′", it is an atom of the second ring or of none.)
    let l = primes_apart(l);
    let (_, numbers) = crate::iupac::structure_to_name_raw_plain(unit)?;
    if !numbers.values().any(|x| x.starts_with(|c: char| c.is_ascii_digit())) {
        return other.filter(|_| l.1 == 0);
    }
    let mut at: Vec<usize> = numbers.iter().filter(|(_, x)| primes_apart(x) == l).map(|(&a, _)| a).filter(|&a| a < unit.atoms.len() && free_places(unit, a) >= 1).collect();
    at.sort();
    at.first().copied()
}

/// The unit and its atom at a locant by the name's own numbering, where that is not the
/// numbering the unit's name would have with the centre on it: the 6 of "6,6′-methylenebis(2-
/// methoxyphenol)" is the ring atom next to the hydroxy group and away from the methoxy
/// group. The unit's name is read with a halogen at the locant, which is then taken off.
fn stated_attachment(base: &Doc, unit_text: &str, locant: Option<&str>) -> Option<(Doc, usize)> {
    // ("N1", "N′": the nitrogen atom so called in "N1,N1′-…bis(N2,N2-dimethylethane-1,2-diamine)".)
    let lettered = |l: &str| l.starts_with(['N', 'n']) && l.chars().count() > 1 && l.chars().skip(1).all(|c| c.is_ascii_digit() || "⁰¹²³⁴⁵⁶⁷⁸⁹′'".contains(c));
    let l = locant.filter(|l| numbered(l) || lettered(l))?;
    let (word, el) = [("bromo", 35u8), ("iodo", 53), ("chloro", 17), ("fluoro", 9)].into_iter().find(|w| !unit_text.contains(w.0))?;
    let front: &str = unit_text.split(['-', ',']).next().unwrap_or("");
    let sep = if unit_text.starts_with(|c: char| c.is_ascii_digit() || "([{".contains(c)) || front.eq_ignore_ascii_case("n") || lettered(front) { "-" } else { "" };
    let full = crate::names::name_to_structure(&format!("{l}-{word}{sep}{unit_text}"))?;
    let markers: Vec<usize> = (0..full.atoms.len()).filter(|&a| full.atoms[a].el == el && full.neighbors(a).len() == 1).collect();
    let [m] = markers[..] else { return None };
    let a = full.neighbors(m)[0];
    if lettered(l) && full.atoms[a].el != 7 {
        return None;
    }
    let keep: std::collections::BTreeSet<usize> = (0..full.atoms.len()).filter(|&x| x != m).collect();
    let unit = full.extract(&crate::doc::Selection { atoms: keep, ..Default::default() });
    // (The unit as it reads by itself, with the halogen where a hydrogen atom was.)
    let formula = |d: &Doc| { let mut e: Vec<u8> = d.atoms.iter().map(|x| x.el).collect(); e.sort(); e };
    if unit.bonds.len() != base.bonds.len() || formula(&unit) != formula(base) {
        return None;
    }
    Some((unit, if a > m { a - 1 } else { a }))
}

/// A sulfur, selenium or tellurium atom with single bonds only, three of them or more.
fn lambda_chalcogen(d: &Doc, a: usize) -> bool {
    matches!(d.atoms[a].el, 16 | 34 | 52) && d.atoms[a].charge == 0 && d.neighbors(a).len() >= 3 && d.bond_order_sum(a) == d.neighbors(a).len() as i32 && !crate::smallacids::off()
}

/// P-15.3.1.1: which parent structures may be multiplied. A ring, a parent hydride with a
/// suffix, a functional parent, or an acyclic parent hydride that is not a hydrocarbon; a plain
/// hydrocarbon chain may not ("ethoxyethane", not "1,1′-oxydiethane").
fn may_be_multiplied(unit: &Doc) -> bool {
    if !crate::chem::sssr(unit).is_empty() {
        return true;
    }
    // A parent hydride of another element: Si, Ge, Sn, Pb, B, P, As, Sb, Bi.
    if unit.atoms.iter().any(|a| matches!(a.el, 14 | 32 | 50 | 82 | 5 | 15 | 33 | 51 | 83)) {
        return true;
    }
    // (Also a λ⁴ or λ⁶ hydride of sulfur, selenium or tellurium.)
    if (0..unit.atoms.len()).any(|a| lambda_chalcogen(unit, a)) {
        return true;
    }
    // An ion: its centre is named by a suffix or an ending of the parent ("ylium", "ide").
    // (And a zwitterion with its anion on carbon: "(dimethylsulfaniumyl)methanide".)
    let carbanion = |i: usize| unit.atoms[i].el == 6 && unit.atoms[i].charge == -1 && !crate::smallacids::off() && !in_uncharged_group(unit, i);
    if unit.atoms.iter().map(|a| a.charge as i32).sum::<i32>() != 0 || (0..unit.atoms.len()).any(carbanion) {
        return true;
    }
    // A chain of three or more like chalcogen atoms: "1,1′-methylenebis(trisulfane)"
    // (P-68.4.1.2). Two such atoms are no parent hydride: "(methyldisulfanyl)" (P-63.3.1).
    if (0..unit.atoms.len()).any(|a| chalcogen_chain(unit, a).len() >= 3) {
        return true;
    }
    // Formazan: "3,3′-methylenediformazan".
    if (0..unit.atoms.len()).any(|a| unit.atoms[a].el == 6 && crate::iupac::formazan_carbon(unit, a)) {
        return true;
    }
    // A suffix group (alcohol, acid, amine…): the namer's own list.
    crate::iupac::has_principal_group(unit) || crate::iupac::has_carbonic_amide(unit)
}

#[cfg(test)]
mod tests {
    use crate::formats;

    /// The examples of P-15.3.2.1, and the compounds that are not named this way (P-15.3.2.1.1).
    #[test]
    fn multiplicative_names_follow_p15_3() {
        for (smiles, want) in [
            ("NCCOCCN", "2,2′-oxydi(ethan-1-amine)"),
            ("OCCSCCO", "2,2′-sulfanediyldi(ethan-1-ol)"),
            ("OC(=O)COCC(=O)O", "2,2′-oxydiacetic acid"),
            ("OC(=O)CCOCCC(=O)O", "3,3′-oxydipropanoic acid"),
            ("OC(=O)CN(CC(=O)O)CC(=O)O", "2,2′,2″-nitrilotriacetic acid"),
            ("c1ccccc1Oc1ccccc1", "1,1′-oxydibenzene"),
            ("c1ccccc1OOc1ccccc1", "1,1′-peroxydibenzene"),
            ("OC(=O)c1ccc(cc1)Sc1ccc(cc1)C(=O)O", "4,4′-sulfanediyldibenzoic acid"),
            ("OS(=O)(=O)c1ccc(Oc2ccc(cc2)S(O)(=O)=O)cc1", "4,4′-oxydi(benzene-1-sulfonic acid)"),
            ("Brc1ccc(Oc2ccc(Br)cc2)cc1", "1,1′-oxybis(4-bromobenzene)"),
            ("[SiH3][SiH2]C[SiH2][SiH3]", "1,1′-methylenebis(disilane)"),
            ("CN(C)C(=O)CCSCCC(=O)N(C)C", "3,3′-sulfanediylbis(N,N-dimethylpropanamide)"),
            ("Nc1ccc(NCNc2ccc(N)cc2)cc1", "N¹,N¹′-methylenedi(benzene-1,4-diamine)"),
            ("[SiH3]c1cc([SiH3])cc([SiH3])c1", "(benzene-1,3,5-triyl)tris(silane)"),
            // Composite central groups (P-15.3.1.2.2.2).
            ("OC(=O)COCCOCCOCC(=O)O", "2,2′-[oxybis(ethane-2,1-diyloxy)]diacetic acid"),
            ("OC(=O)c1ccc(OCCOc2ccc(cc2)C(=O)O)cc1", "4,4′-[ethane-1,2-diylbis(oxy)]dibenzoic acid"),
            ("Oc1ccc(OCC(C)COc2ccc(O)cc2)cc1", "4,4′-[(2-methylpropane-1,3-diyl)bis(oxy)]diphenol"),
            ("OC(=O)COP(=O)(CC)OCC(=O)O", "2,2′-[(ethylphosphonoyl)bis(oxy)]diacetic acid"),
            ("CCC(=O)OCOP(=O)(CC)OCOC(=O)CC", "(ethylphosphonoyl)bis(oxymethylene) dipropanoate"),
            ("CCC(=O)OCCN(CCOC(=O)CC)[N+](=O)[O-]", "(nitroazanediyl)di(ethane-2,1-diyl) dipropanoate"),
            ("[SiH3]CCCCCCCCCCCCCCOCCCCCCCCCCCCCC[SiH3]", "[oxydi(tetradecane-14,1-diyl)]bis(silane)"),
            ("OC(=O)C1CCCCC1COCCOCC1CCCCC1C(=O)O", "2,2′-[ethane-1,2-diylbis(oxymethylene)]di(cyclohexane-1-carboxylic acid)"),
            ("OC(=O)c1ccc(cc1)C(c1ccc(cc1)C(=O)O)Cc1ccc(cc1)C(=O)O", "4,4′,4″-(ethane-1,1,2-triyl)tribenzoic acid"),
            ("c1ccccc1CCc1ccccc1", "1,1′-(ethane-1,2-diyl)dibenzene"),
            // Not multiplied: the centre is the senior parent (P-41, P-44.1.2).
            ("c1ccccc1P(c1ccccc1)c1ccccc1", "triphenylphosphane"),
            ("OCCN(CCO)CCO", "2,2′,2″-nitrilotri(ethan-1-ol)"),
            // Not multiplied: the units are plain hydrocarbon chains (P-15.3.1.1 b).
            ("CCOCC", "ethoxyethane"),
        ] {
            let d = formats::parse_smiles(smiles).unwrap();
            assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(want), "{smiles}");
            let back = crate::names::name_to_structure(want).unwrap_or_else(|| panic!("{want} not read"));
            assert!(crate::names::same_structure(&formats::expand_labels(&back), &formats::expand_labels(&d)), "{want}");
        }
    }
}

#[cfg(test)]
mod more_tests {
    use crate::formats;

    /// A pair or a row of like rings as the unit, joined by an atom of its second ring.
    #[test]
    fn units_joined_at_a_primed_place() {
        for (name, smiles) in [
            ("4',4'''-oxybis(4-methyl-1,1'-biphenyl)", "Cc1ccc(cc1)-c1ccc(cc1)Oc1ccc(cc1)-c1ccc(C)cc1"),
            ("3',3'''-methylenebis(3-chlorobiphenyl)", "Clc1cccc(c1)-c1cccc(c1)Cc1cccc(c1)-c1cccc(Cl)c1"),
            ("6',6'''-(propane-1,3-diyl)bis(6-methoxy-2,2'-bipyridine)", "COc1cccc(n1)-c1cccc(n1)CCCc1cccc(n1)-c1cccc(OC)n1"),
            ("5',5'''-(1,4-phenylene)bis(5-ethyl-2,2'-bithiophene)", "CCc1ccc(s1)-c1ccc(s1)-c1ccc(cc1)-c1ccc(s1)-c1ccc(s1)CC"),
            ("6',6'''-(1,4-phenylene)bis([3,3'-biindolinylidene]-2,2'-dione)", "O=C1Nc2ccccc2C1=C1C(=O)Nc2cc(ccc12)-c1ccc(cc1)-c1ccc2c(c1)NC(=O)C2=C1C(=O)Nc2ccccc12"),
            // Three rings in each unit: the second unit has three primes more.
            ("4',4''''-(1,3-phenylene)bis(2,2':6',2''-terpyridine)", "c1ccnc(c1)-c1cc(cc(n1)-c1ccccn1)-c1cccc(c1)-c1cc(nc(c1)-c1ccccn1)-c1ccccn1"),
            // Counted from the centre on; the 4 of each unit is taken.
            ("4',4''-methylenebis(4-methyl-1,1'-biphenyl)", "Cc1ccc(cc1)-c1ccc(cc1)Cc1ccc(cc1)-c1ccc(C)cc1"),
            ("4',4''-methylenebis(1,1'-biphenyl)", "c1ccccc1-c1ccc(cc1)Cc1ccc(cc1)-c1ccccc1"),
            // The number of the first ring as before.
            ("4,4''-oxybis(4'-methyl-1,1'-biphenyl)", "Cc1ccc(cc1)-c1ccc(cc1)Oc1ccc(cc1)-c1ccc(C)cc1"),
            ("4,4'-oxybis(3-methylbenzoic acid)", "OC(=O)c1ccc(c(C)c1)Oc1ccc(cc1C)C(=O)O"),
        ] {
            let got = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} is not read"));
            assert!(crate::names::same_structure(&got, &formats::parse_smiles(smiles).unwrap()), "{name} is read as {}", formats::write_smiles(&got));
        }
        // No place of the unit, or one of two: no structure is better than a wrong one.
        for name in ["4',4''-methylenebis(2-methyl-1,1'-biphenyl)", "4',4'''-oxybis(4,4'-dimethyl-1,1'-biphenyl)"] {
            assert!(crate::names::name_to_structure(name).is_none(), "{name}");
        }
    }

    /// The second unit's numbers have as many primes more as the unit has sets of numbers
    /// (P-16.9.4), and the letter of a fusion atom stays behind the primes.
    #[test]
    fn numbers_of_the_second_unit() {
        for (smiles, want) in [
            ("c1ccccc1-c1ccc(cc1)Oc1ccc(cc1)-c1ccccc1", "4,4″-oxybis(1,1′-biphenyl)"),
            ("OC(=O)c1ccc(cc1)-c1ccc(cc1)N(c1ccc(cc1)-c1ccc(cc1)C(=O)O)c1ccc(cc1)-c1ccc(cc1)C(=O)O", "4′,4‴,4‴″-nitrilotri([1,1′-biphenyl]-4-carboxylic acid)"),
            ("C(CN1CCC[C@@H](C1)c1cccnc1)N1CCC[C@@H](C1)c1cccnc1", "(3R,3″R)-1,1″-(ethane-1,2-diyl)bis(1,2,3,4,5,6-hexahydro-3,3′-bipyridine)"),
            ("C(CN1CCC[C@@H](C1)[C@H]1CCCN(C)C1)N1CCC[C@@H](C1)[C@H]1CCCN(C)C1", "(3R,3′R,3″R,3‴R)-1,1″-(ethane-1,2-diyl)bis(1′-methyl-3,3′-bipiperidine)"),
            // A spiro compound of two ring systems has two sets of numbers, one ring system has one.
            ("C1CN(C)C[C@@]12C(=O)N(c1ccccc12)CCN1C(=O)[C@]2(CCN(C)C2)c2ccccc12", "(3R,3″R)-1,1″-(ethane-1,2-diyl)bis(1′-methylspiro[indole-3,3′-pyrrolidin]-2(1H)-one)"),
            ("C(CN1C[C@H](F)CC12CC2)N1C[C@H](F)CC12CC2", "(6R,6′R)-4,4′-(ethane-1,2-diyl)bis(6-fluoro-4-azaspiro[2.4]heptane)"),
            ("C1CCC2CCCCC2(C1)CCC12CCCCC1CCCC2", "4a,4′a-(ethane-1,2-diyl)bis(decahydronaphthalene)"),
            ("C(C1=N[C@H]2[C@H](Cc3ccccc23)O1)C1=N[C@H]2[C@H](Cc3ccccc23)O1", "(3aR,3′aR,8aS,8′aS)-2,2′-methylenebis(3a,8a-dihydro-8H-indeno[1,2-d][1,3]oxazole)"),
            // On a nitrogen, whichever of the ring's double bonds are drawn.
            ("O=C1C(C=2N=C(C=CC=2)NC=2C=CC=C(N=2)C=2C(=O)NCCC=2)=CCCN1", "6,6″-azanediylbis(5′,6′-dihydro[2,3′-bipyridin]-2′(1′H)-one)"),
            ("O=C1C(C2=NC(=CC=C2)NC=2N=C(C=CC=2)C=2C(=O)NCCC=2)=CCCN1", "6,6″-azanediylbis(5′,6′-dihydro[2,3′-bipyridin]-2′(1′H)-one)"),
        ] {
            let named = crate::names::structure_names(&formats::parse_smiles(smiles).unwrap()).0;
            assert_eq!(named.as_deref(), Some(want), "{smiles}");
            assert_eq!(round_trip(want).as_deref(), Some(want), "{want} read back");
        }
        // The same with the primes of older names, and with older words for the middle.
        for (name, want) in [
            ("4,4'-oxybis(1,1'-biphenyl)", "4,4″-oxybis(1,1′-biphenyl)"),
            ("(3R,3'R)-1,1'-(ethane-1,2-diyl)bis(1,2,3,4,5,6-hexahydro-3,3'-bipyridine)", "(3R,3″R)-1,1″-(ethane-1,2-diyl)bis(1,2,3,4,5,6-hexahydro-3,3′-bipyridine)"),
            ("4a,4a'-(ethane-1,2-diyl)bis(decahydronaphthalene)", "4a,4′a-(ethane-1,2-diyl)bis(decahydronaphthalene)"),
            ("(3aS,3a'S,8aR,8a'R)-2,2'-(1-methylethylidene)bis[3a,8a-dihydro-8H-indeno[1,2-d]oxazole]", "(3aS,3′aS,8aR,8′aR)-2,2′-(propane-2,2-diyl)bis(3a,8a-dihydro-8H-indeno[1,2-d][1,3]oxazole)"),
            ("(3aR,3'aR,8aS,8'aS)-2,2'-(1,3-dihydro-2H-inden-2-ylidene)bis[8,8a-dihydro-3aH-indeno[1,2-d]oxazole]", "(3aR,3′aR,8aS,8′aS)-2,2′-(1,3-dihydro-2H-indene-2,2-diyl)bis(3a,8a-dihydro-8H-indeno[1,2-d][1,3]oxazole)"),
            ("4,4'-(1-methylpropylidene)bisphenol", "4,4′-(butane-2,2-diyl)diphenol"),
            ("4,4'-(9-fluorenylidene)diphenol", "4,4′-(9H-fluorene-9,9-diyl)diphenol"),
        ] {
            assert_eq!(round_trip(name).as_deref(), Some(want), "{name}");
        }
    }

    /// What a name reads as, named again.
    fn round_trip(name: &str) -> Option<String> {
        let d = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} not read"));
        crate::names::structure_names(&formats::expand_labels(&d)).0
    }

    /// Rings inside the arms of a composite centre (P-15.3.1.2.2.2, P-15.3.2.1), replacement
    /// names for long arms (P-51.4), and "methanol" units.
    #[test]
    fn arms_take_rings_and_replacement_chains() {
        for name in [
            "2,2′-[oxydi(4,1-phenylene)]diacetic acid",
            "2,2′-[propane-2,2-diylbis(4,1-phenyleneoxy)]diacetic acid",
            "2,2′-[sulfonylbis(4,1-phenyleneoxy)]di(ethan-1-ol)",
            "2,2′-[peroxydi(4,1-phenylene)]diacetic acid",
            "3,3′-[oxydi(pyridine-2,5-diyl)]dipropanoic acid",
            "2,2′-[oxydi(cyclohexane-4,1-diyl)]diacetic acid",
            "2,2′-[methylenedi(4,1-phenylene)]di(ethan-1-amine)",
            // Two units on each ring.
            "[oxydi(pyridazine-5,3,4-triyl)]tetramethanol",
            "[oxydi(pyridazine-4,3,5-triyl)]tetramethanol",
            // A chain of four or more chalcogen atoms is a replacement name.
            "3,3′-{furan-3,4-diylbis[oxy(3,6,9,12-tetraoxatetradecane-14,1-diyl)oxy]}difuran",
            // The configuration of a double bond in each arm.
            "(2S,2′S)-2,2′-{oxybis[(1E)-ethene-2,1-diyl-4,1-phenylene]}dipropanoic acid",
            "2,2′-{oxybis[(1Z)-ethene-2,1-diyl-4,1-phenylene]}diacetic acid",
            // One-carbon units with a suffix.
            "(1,4-phenylene)dimethanol",
            "[oxydi(4,1-phenylene)]dimethanol",
            "oxydimethanol",
            "nitrilotrimethanol",
            "(furan-2,5-diyl)dimethanol",
            "(benzene-1,3,5-triyl)trimethanethiol",
            // Centres and units gained with the same work.
            "[azanediylbis(methylene)]bis(phosphonic acid)",
            "4,4′-[oxybis(1-fluoroethane-2,1-diyl)]di(cyclohexane-1-sulfonic acid)",
            "10,10′-[[1,1′-biphenyl]-4,4′-diylbis(oxy)]di(decanoic acid)",
            "[silanediyldi(ethane-2,1-diyl)]bis(silane)",
            "1,1′-[(phenylmethylene)bis(sulfanediylmethylene)]dibenzene",
            "[phosphanetriyltris(methylene)]tris(phosphonic acid)",
            "3,3′-[bis(4-carboxyphenyl)methylene]dibenzoic acid",
            "(1E,1′E)-1,1′-sulfanediyldi(cyclooct-1-ene)",
            "1,1′-(2,2-dibenzylpropane-1,3-diyl)dibenzene",
            "4,4′-butanediamidodibenzoic acid",
            "(naphthalene-2,6-diyl)bis(phosphonous acid)",
            "[plumbanediylbis(methylene)]bis(plumbane)",
            "O,O′-(ethane-1,2-diyl)bis(hydroxylamine)",
            "N,N′-[ethane-1,2-diylbis(boranediyloxy)]bis(N-ethylethanamine)",
            "1,1′-[(1E)-1-(4-chlorophenyl)ethene-1,2-diyl]dibenzene",
        ] {
            assert_eq!(round_trip(name).as_deref(), Some(name), "{name}");
        }
        // Such a chain is senior to a ring of carbon (P-44.1.2), so its name is not given with
        // the ring for a parent; it is read.
        assert_eq!(
            round_trip("1,1′-{1,4-phenylenebis[oxy(3,6,9,12-tetraoxatetradecane-14,1-diyl)]}dibenzene").as_deref(),
            Some("1-phenyl-14-{4-[2-(2-{2-[2-(2-phenylethoxy)ethoxy]ethoxy}ethoxy)ethoxy]phenoxy}-3,6,9,12-tetraoxatetradecane")
        );
        // Four rings in a row with seven nodes are a phane, which comes before a multiplicative
        // name (P-52.2.5.3).
        let d = formats::parse_smiles("c1ccccc1Oc1cccc(c1)Oc1cccc(c1)Oc1ccccc1").unwrap();
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some("2,4,6-trioxa-1,7(1),3,5(1,3)-tetrabenzenaheptaphane"));
    }

    /// Assemblies of parent anions (P-72.5.1.1): "bis" where a one-atom ion is the unit.
    #[test]
    fn carbanion_units_are_multiplied() {
        for (smiles, want) in [
            ("N#C[C-](C#N)c1ccc(cc1)[C-](C#N)C#N", "(1,4-phenylene)bis(dicyanomethanide)"),
            ("[CH2-]c1ccc(cc1)[CH2-]", "(1,4-phenylene)bis(methanide)"),
            ("C[C-](C)c1ccc(cc1)[C-](C)C", "2,2′-(1,4-phenylene)di(propan-2-ide)"),
            ("C(#N)C(=C1C(=C1[C-](C#N)C#N)[C-](C#N)C#N)C#N", "[3-(dicyanomethylidene)cycloprop-1-ene-1,2-diyl]bis(dicyanomethanide)"),
        ] {
            let d = formats::parse_smiles(smiles).unwrap();
            assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(want), "{smiles}");
            let back = crate::names::name_to_structure(want).unwrap_or_else(|| panic!("{want} not read"));
            assert!(crate::names::same_structure(&formats::expand_labels(&back), &formats::expand_labels(&d)), "{want}");
            assert_eq!(back.atoms.iter().map(|a| a.charge as i32).sum::<i32>(), -2, "{want}");
        }
    }
}

/// The central groups the reader knows: the prefix, its SMILES, and the atoms a unit may be
/// attached to (by index in that SMILES).
const CENTRES: &[(&str, &str, &[usize])] = &[
    ("oxy", "O", &[0, 0]),
    ("peroxy", "OO", &[0, 1]),
    ("sulfanediyl", "S", &[0, 0]),
    ("disulfanediyl", "SS", &[0, 1]),
    ("selanediyl", "[Se]", &[0, 0]),
    ("tellanediyl", "[Te]", &[0, 0]),
    ("azanediyl", "N", &[0, 0]),
    ("nitrilo", "N", &[0, 0, 0]),
    ("methylene", "C", &[0, 0]),
    ("methanetriyl", "C", &[0, 0, 0]),
    ("methanetetrayl", "C", &[0, 0, 0, 0]),
    ("silanediyl", "[SiH2]", &[0, 0]),
    ("germanediyl", "[GeH2]", &[0, 0]),
    ("stannanediyl", "[SnH2]", &[0, 0]),
    ("plumbanediyl", "[PbH2]", &[0, 0]),
    ("phosphanediyl", "P", &[0, 0]),
    ("phosphanetriyl", "P", &[0, 0, 0]),
    ("boranediyl", "B", &[0, 0]),
    ("boranetriyl", "B", &[0, 0, 0]),
    ("arsanediyl", "[AsH]", &[0, 0]),
    ("arsanetriyl", "[As]", &[0, 0, 0]),
    ("silanetriyl", "[SiH]", &[0, 0, 0]),
    ("silanetetrayl", "[Si]", &[0, 0, 0, 0]),
    ("germanetetrayl", "[Ge]", &[0, 0, 0, 0]),
    ("diselanediyl", "[Se][Se]", &[0, 1]),
    ("ditellanediyl", "[Te][Te]", &[0, 1]),
    ("hydrazine-1,2-diyl", "NN", &[0, 1]),
    ("ethane-1,2-diyl", "CC", &[0, 1]),
    ("disilane-1,2-diyl", "[SiH2][SiH2]", &[0, 1]),
    ("diphosphane-1,2-diyl", "PP", &[0, 1]),
    ("diazenediyl", "N=N", &[0, 1]),
    ("diphosphenediyl", "P=P", &[0, 1]),
    ("diarsenediyl", "[AsH]=[AsH]", &[0, 1]),
    ("distibenediyl", "[SbH]=[SbH]", &[0, 1]),
    // Central groups with atoms of their own besides the ones that carry the units
    // (P-15.3.1.2.1, P-63.6, P-64.5.1, P-68.4): `table_centre` names them from this list.
    ("carbonyl", "C=O", &[0, 0]),
    ("carbonothioyl", "C=S", &[0, 0]),
    ("carbonoselenoyl", "C=[Se]", &[0, 0]),
    ("sulfinyl", "S=O", &[0, 0]),
    ("sulfonyl", "O=S=O", &[1, 1]),
    ("seleninyl", "[Se]=O", &[0, 0]),
    ("selenonyl", "O=[Se]=O", &[1, 1]),
    ("trisulfanediyl", "SSS", &[0, 2]),
    ("tetrasulfanediyl", "SSSS", &[0, 3]),
    ("triselanediyl", "[Se][Se][Se]", &[0, 2]),
    ("trioxidanediyl", "OOO", &[0, 2]),
    ("dithioxanediyl", "SOS", &[0, 2]),
    ("diselenoxanediyl", "[Se]O[Se]", &[0, 2]),
];

/// The small groups a one-atom centre may carry besides its units, with their structures,
/// attaching atom first: "(hydroxyphosphoryl)", "(acetylazanediyl)", "(methylazanediyl)".
const CENTRE_GROUPS: &[(&str, &str)] = &[
    ("hydroxy", "O"),
    ("methoxy", "OC"),
    ("ethoxy", "OCC"),
    ("methyl", "C"),
    ("ethyl", "CC"),
    ("acetyl", "C(C)=O"),
    ("phenyl", "c1ccccc1"),
    ("sulfanyl", "S"),
    ("fluoro", "F"),
    ("chloro", "Cl"),
    ("bromo", "Br"),
];

/// The one-atom centres that take such a group: the word, the atom with its own double-bonded
/// atoms as SMILES (centre atom first, in brackets where SMILES needs them), and how many
/// single bonds it has in all.
const CENTRE_ATOMS: &[(&str, &str, usize)] = &[
    ("phosphorothioyl", "P=S", 3),
    ("phosphoryl", "P=O", 3),
    ("arsoryl", "[AsH3]=O", 3),
    ("phosphonothioyl", "P=S", 3),
    ("phosphonoyl", "P=O", 3),
    ("arsonoyl", "[AsH3]=O", 3),
    ("azanediyl", "N", 3),
    ("phosphanediyl", "P", 3),
    ("arsanediyl", "[AsH3]", 3),
    ("boranediyl", "B", 3),
];

/// The older words of the chains of two to ten carbon atoms, joined at both ends.
const OLDER_CHAINS: [&str; 9] = ["ethylene", "trimethylene", "tetramethylene", "pentamethylene", "hexamethylene", "heptamethylene", "octamethylene", "nonamethylene", "decamethylene"];

/// The words of a centre of one atom, which take the names of its groups in front.
const ONE_ATOM_WORDS: [&str; 24] = [
    "methylene", "methanetriyl", "azanediyl", "phosphanediyl", "arsanediyl", "stibanediyl", "bismuthanediyl", "boranediyl", "silanediyl", "silanetriyl", "germanediyl", "germanetriyl", "stannanediyl", "stannanetriyl", "plumbanediyl", "plumbanetriyl",
    "phosphoryl", "phosphorothioyl", "phosphonoyl", "phosphonothioyl", "arsoryl", "arsonoyl", "sulfanediyl", "selanediyl",
];

/// Whether the word of a centre is that of one atom with groups of its own: "(benzylazanediyl)".
fn one_atom_with_groups(word: &str) -> bool {
    groups_and_word(word).is_some()
}

/// Such a word in its two parts: the groups, and the atom's own word.
pub(crate) fn groups_and_word(word: &str) -> Option<(&str, &str)> {
    ONE_ATOM_WORDS.iter().find_map(|w| word.strip_suffix(w).filter(|h| !h.is_empty() && !crate::rules::MULT.contains(h)).map(|h| (h, &word[h.len()..])))
}

/// The atom that joins the units of a compound with such a name: the one with the biggest like
/// parts on it.
pub(crate) fn joining_atom(d: &Doc) -> Option<usize> {
    let classes = atom_classes(d);
    let adj = d.adjacency();
    let ring_atoms: HashSet<usize> = crate::chem::sssr(d).into_iter().flatten().collect();
    let mut best: Option<(usize, usize)> = None;
    for c in (0..d.atoms.len()).filter(|c| !ring_atoms.contains(c)) {
        for (k, &(x, b)) in adj[c].iter().enumerate() {
            let like = adj[c][k + 1..].iter().any(|y| classes[y.0] == classes[x]);
            let size = if like { side(d, adj.as_slice(), b, x).len() } else { 0 };
            if size > best.map_or(0, |b| b.0) {
                best = Some((size, c));
            }
        }
    }
    best.map(|b| b.1)
}

/// The atoms of the centre that belong to one more unit, joined to the rest by one bond as the
/// units themselves are. Where it stands otherwise than they do it is no unit but a
/// substituent of the centre: "1,1′-(2,2-dibenzylpropane-1,3-diyl)dibenzene" (P-51.3.2.1).
fn copies_in_centre(d: &Doc, centre: &[usize], nb: &[usize], unit: &[usize]) -> HashSet<usize> {
    let mut out = HashSet::new();
    let Some(&root) = nb.iter().find(|a| unit.contains(a)) else { return out };
    if unit.len() >= centre.len() {
        return out;
    }
    let kind = |part: &[usize]| {
        let mut classes = atom_classes(&d.extract(&crate::doc::Selection { atoms: part.iter().copied().collect(), ..Default::default() }));
        classes.sort();
        classes
    };
    let formula = crate::chem::atoms_formula(d, unit);
    let own = std::cell::OnceCell::new();
    let adj = d.adjacency();
    for b in bridges(d) {
        let (p, q) = (d.bonds[b].a, d.bonds[b].b);
        if !centre.contains(&p) || !centre.contains(&q) {
            continue;
        }
        for start in [p, q] {
            if d.atoms[start].el != d.atoms[root].el {
                continue;
            }
            let part = side(d, adj.as_slice(), b, start);
            if part.len() == unit.len() && part.iter().all(|a| centre.contains(a)) && crate::chem::atoms_formula(d, &part) == formula && kind(&part) == *own.get_or_init(|| kind(unit)) {
                out.extend(part);
            }
        }
    }
    out
}

/// A centre of one atom that carries every unit and at most one group:
/// "hydroxyphosphoryl" for P(=O)(OH) between two units (P-67.1.4.1.1.3), "acetylazanediyl".
pub(crate) fn one_atom_centre(d: &Doc, centre: &[usize], sites: &[usize]) -> Option<String> {
    let x = *sites.first()?;
    let k = sites.len();
    // (With a hydrogen atom of its own: "phosphonoyl", –PH(=O)–.)
    let one_h = k == 2 && d.implicit_h(x) == 1 && matches!(d.atoms[x].el, 15 | 33);
    if k < 2 || sites.iter().any(|&a| a != x) || d.atoms[x].charge != 0 || d.implicit_h(x) != 0 && !one_h {
        return None;
    }
    let inner: Vec<usize> = d.neighbors(x).into_iter().filter(|y| centre.contains(y)).collect();
    let order = |y: usize| d.find_bond(x, y).map(|b| d.bonds[b].order).unwrap_or(0);
    let double: Vec<usize> = inner.iter().copied().filter(|&y| order(y) == 2).collect();
    let single: Vec<usize> = inner.iter().copied().filter(|&y| order(y) == 1).collect();
    if double.len() + single.len() != inner.len() || double.len() > 1 || single.len() > 1 {
        return None;
    }
    if double.iter().any(|&y| d.neighbors(y).len() != 1 || d.atoms[y].charge != 0) {
        return None;
    }
    let base = CENTRE_ATOMS.iter().find(|(_, smi, bonds)| {
        let Ok(m) = crate::formats::parse_smiles(smi) else { return false };
        m.atoms[0].el == d.atoms[x].el && k + single.len() + usize::from(one_h) == *bonds && m.atoms.len() == 1 + double.len() && double.iter().all(|&y| m.atoms[1].el == d.atoms[y].el)
    })?;
    // "azanediyl", "phosphanediyl" and "boranediyl" say two units; "phosphoryl" may take three.
    if base.0.ends_with("diyl") && k != 2 {
        return None;
    }
    // A carbon group or a hydrogen atom on the centre is in the acid's own name: "methylphosphonoyl"
    // (P-67.1.4.1.1.3), but "hydroxyphosphoryl".
    let phosphonic = match base.0 {
        "phosphoryl" => "phosphonoyl",
        "phosphorothioyl" => "phosphonothioyl",
        "arsoryl" => "arsonoyl",
        w => w,
    };
    let Some(&root) = single.first() else {
        // No group: only the centres with a double bond are named here.
        return (!double.is_empty()).then(|| if one_h { phosphonic } else { base.0 }.to_string());
    };
    // The group: the atoms of the centre on the far side of `root`.
    let mut branch = vec![root];
    let mut i = 0;
    while i < branch.len() {
        for y in d.neighbors(branch[i]) {
            if y != x && centre.contains(&y) && !branch.contains(&y) {
                branch.push(y);
            }
        }
        i += 1;
    }
    if branch.len() + double.len() + 1 != centre.len() {
        return None;
    }
    let sel = crate::doc::Selection { atoms: branch.iter().copied().collect(), ..Default::default() };
    let cut = d.extract(&sel);
    let mut sorted = branch.clone();
    sorted.sort();
    let root_in = sorted.iter().position(|&a| a == root)?;
    // (A group with nuclides is named with its descriptors: "[(¹³C)methylazanediyl]".)
    let group = CENTRE_GROUPS.iter().filter(|_| !crate::iupac::p8()).find(|(_, smi)| {
        let Ok(m) = crate::formats::parse_smiles(smi) else { return false };
        m.atoms.len() == cut.atoms.len() && m.atoms[0].el == cut.atoms[root_in].el && m.neighbors(0).len() == cut.neighbors(root_in).len() && cut.atoms.iter().all(|a| a.charge == 0 && a.isotope == 0) && crate::names::same_structure(&m, &cut)
    });
    let centre_word = if d.atoms[root].el == 6 { phosphonic } else { base.0 };
    // Any other group by its own name: "(benzylazanediyl)", "[(2-hydroxyethyl)azanediyl]"
    // (P-15.3.1.2.1.2, P-45.1.1).
    let group = match group {
        Some(g) => g.0.to_string(),
        None if crate::smallacids::off() => return None,
        None => {
            let name = crate::iupac::branch_prefix_in_marks(d, x, root).filter(|n| !n.is_empty() && !n.contains(' '))?;
            crate::iupac::mononuclear_prefix(&[name])
        }
    };
    // (Its own nuclide before its word: "[benzyl(¹⁵N)azanediyl]", P-82.2.1.)
    Some(format!("{group}{}{centre_word}", crate::iupac::aside_nuclide(d, x)))
}

/// Two nitrogen atoms joined by a double bond, a unit on each: "diazenediyl", with the
/// configuration the drawing shows, "(E)-diazenediyl" (P-68.3.1.3.2.2).
/// The pairs of like atoms joined by a double bond that are central groups, each with the
/// hydride its name comes from: "diazenediyl", "diphosphenediyl", "diarsenediyl"
/// (P-68.3.1.3.2.2, P-68.3.2.3.2.2).
const DOUBLE_PAIRS: [(u8, &str, &str); 4] = [(7, "diazene", "N=N"), (15, "diphosphene", "P=P"), (33, "diarsene", "[AsH]=[AsH]"), (51, "distibene", "[SbH]=[SbH]")];

fn double_pair_centre(d: &Doc, centre: &[usize], sites: &[usize], pos: &[egui::Pos2]) -> Option<String> {
    let [a, b] = centre[..] else { return None };
    let &(_, hydride, _) = DOUBLE_PAIRS.iter().find(|p| p.0 == d.atoms[a].el)?;
    if sites.len() != 2 || sites[0] == sites[1] || d.atoms[b].el != d.atoms[a].el || d.atoms[a].charge != 0 || d.atoms[b].charge != 0 {
        return None;
    }
    if d.find_bond(a, b).map(|k| d.bonds[k].order) != Some(2) {
        return None;
    }
    let core = d.extract(&crate::doc::Selection { atoms: centre.iter().copied().collect(), ..Default::default() });
    let mut marked = core.clone();
    // (The place the unit left is the atom's own again, whatever hydrogens the drawing gave it.)
    for at in marked.atoms.iter_mut() {
        at.hydrogens = Some(1);
    }
    for (i, &s) in sites.iter().enumerate() {
        let p = centre.iter().position(|c| *c == s)?;
        let first_new = marked.atoms.len();
        mark_at(&mut marked, p, "methyl", pos.get(i).copied())?;
        marked.atoms[p].hydrogens = Some(0);
        keep_wavy(d, centre, s, &mut marked, p, first_new);
    }
    let name = crate::iupac::structure_to_name(&marked)?;
    let rest = name.strip_suffix(&format!("dimethyl{hydride}"))?;
    let desc = rest.trim_end_matches('-');
    // "(1E)" of the marked name is "(E)" here: the group has one double bond.
    let desc: String = desc.chars().filter(|c| !c.is_ascii_digit()).collect();
    Some(if desc.is_empty() { format!("{hydride}diyl") } else { format!("{desc}-{hydride}diyl") })
}

/// A centre whose name starts with a configuration, "(1E)-ethene-1,2-diyl" or "(E)-diazenediyl":
/// the structure, the atoms that carry the units and where the units sit, so that the
/// configuration is the one the name says.
fn stereo_centre(central: &str, k: usize, other: bool) -> Option<(Doc, Vec<usize>, Vec<egui::Pos2>)> {
    let (desc, body) = central.strip_prefix('(')?.split_once(")-")?;
    if !desc.chars().all(|c| c.is_ascii_digit() || matches!(c, 'E' | 'Z' | 'e' | 'z' | ',')) || !desc.chars().any(|c| c.is_ascii_alphabetic()) {
        return None;
    }
    let desc = desc.to_ascii_uppercase();
    // (The markers may rank otherwise than the units will: the caller asks for the other
    // configuration when the one built first turns out not to be the one the name says.)
    let desc: String = if other {
        desc.chars().map(|c| match c {
            'E' => 'Z',
            'Z' => 'E',
            c => c,
        }).collect()
    } else {
        desc
    };
    let pair = DOUBLE_PAIRS.iter().find(|p| body.strip_suffix("diyl").is_some_and(|h| h.eq_ignore_ascii_case(p.1)));
    let (marked_name, marker) = if let (Some(p), 2) = (pair, k) {
        (format!("({desc})-dimethyl{}", p.1), 6u8)
    } else {
        let ending = ENDINGS.get(k)?;
        let head = body.strip_suffix(ending)?.trim_end_matches('-');
        let j = head.rfind('-')?;
        let (parent, locants) = (&head[..j], &head[j + 1..]);
        if locants.split(',').count() != k || !locants.chars().all(|c| c.is_ascii_digit() || c == ',') {
            return None;
        }
        return marked_parent_at(parent, locants, k, Some(&desc));
    };
    let full = crate::names::name_to_structure(&marked_name)?;
    let markers: Vec<usize> = (0..full.atoms.len()).filter(|&a| full.atoms[a].el == marker && full.neighbors(a).len() == 1).collect();
    if markers.len() != k {
        return None;
    }
    let keep: Vec<usize> = (0..full.atoms.len()).filter(|a| !markers.contains(a)).collect();
    let places: Vec<usize> = markers.iter().map(|&m| keep.iter().position(|&x| x == full.neighbors(m)[0])).collect::<Option<_>>()?;
    let pos: Vec<egui::Pos2> = markers.iter().map(|&m| full.atoms[m].pos).collect();
    let out = full.extract(&crate::doc::Selection { atoms: keep.iter().copied().collect(), ..Default::default() });
    Some((out, places, pos))
}

/// The reverse: the structure of "hydroxyphosphoryl", with the centre atom first.
fn one_atom_from_prefix(central: &str, k: usize) -> Option<(Doc, Vec<usize>)> {
    let (word, smi, bonds) = CENTRE_ATOMS.iter().find(|c| central.ends_with(c.0))?;
    let head = &central[..central.len() - word.len()];
    // (A group of the table, or any other one by its name: "benzylazanediyl",
    // "(2-hydroxyethyl)azanediyl".)
    let group: Option<String> = match CENTRE_GROUPS.iter().find(|g| g.0 == head) {
        _ if head.is_empty() => None,
        Some(g) => Some(g.1.to_string()),
        None if crate::smallacids::off() => return None,
        None => match &crate::iupac::prefix_groups(head)?[..] {
            [(place, smi)] if place.is_empty() && !smi.starts_with(['=', '#']) => Some(smi.clone()),
            _ => return None,
        },
    };
    let one_h = head.is_empty() && k == 2 && (word.starts_with("phosphono") || word.starts_with("arsono"));
    if k + group.iter().count() + usize::from(one_h) != *bonds || (head.is_empty() && !smi.contains('=')) {
        return None;
    }
    let mut out = crate::formats::parse_smiles(smi).ok()?;
    out.atoms[0].hydrogens = None;
    if let Some(g) = group {
        let add = crate::formats::parse_smiles(&g).ok()?;
        let off = out.atoms.len();
        out.atoms.extend(add.atoms.iter().cloned());
        for b in &add.bonds {
            let mut nb = b.clone();
            nb.a += off;
            nb.b += off;
            out.bonds.push(nb);
        }
        // (Alone, the nitrogen atom of a nitro group has a free valence, which is the bond now.)
        if out.atoms[off].charge != 0 && !crate::smallacids::off() {
            out.atoms[off].hydrogens = None;
            out.atoms[off].radical = 0;
        }
        out.add_bond(0, off, 1, Default::default())?;
    }
    Some((out, vec![0; k]))
}

/// A charged atom of a nitro group, –N⁺(=O)–O⁻, an azido or diazo group, –N=N⁺=N⁻ and =N⁺=N⁻,
/// or an isocyano group, –N⁺≡C⁻.
fn in_uncharged_group(d: &Doc, a: usize) -> bool {
    let is = |x: usize, el: u8, charge: i8| d.atoms[x].el == el && d.atoms[x].charge as i8 == charge;
    let end = |x: usize| d.neighbors(x).len() == 1;
    let whole = |n: usize| {
        let around = d.neighbors(n);
        let nitro = around.len() == 3 && around.iter().any(|&o| is(o, 8, -1) && end(o)) && around.iter().any(|&o| is(o, 8, 0) && end(o));
        let azido = around.len() == 2 && around.iter().any(|&x| is(x, 7, -1) && end(x)) && around.iter().any(|&x| is(x, 7, 0) || is(x, 6, 0));
        let isocyano = around.len() == 2 && around.iter().any(|&x| is(x, 6, -1) && end(x));
        is(n, 7, 1) && (nitro || azido || isocyano)
    };
    whole(a) || d.neighbors(a).into_iter().any(|n| end(a) && whole(n))
}

/// The first of the table's central groups that have atoms besides the unit-bearing ones.
const TABLE_FIRST: &str = "carbonyl";

/// A centre that is one of the table's groups, by its atoms and bonds: "carbonyl" for C(=O)
/// between two units, "trisulfanediyl" for S–S–S.
fn table_centre(d: &Doc, centre: &[usize], sites: &[usize]) -> Option<String> {
    let sel = crate::doc::Selection { atoms: centre.iter().copied().collect(), ..Default::default() };
    let core = d.extract(&sel);
    if centre.iter().any(|&a| d.atoms[a].isotope != 0 || d.atoms[a].charge != 0) {
        return None;
    }
    let first = CENTRES.iter().position(|c| c.0 == TABLE_FIRST)?;
    let kinds = |doc: &Doc, at: &[usize]| {
        let mut v: Vec<(u8, usize)> = at.iter().map(|&a| (doc.atoms[a].el, doc.neighbors(a).len())).collect();
        v.sort();
        v
    };
    let mine: Vec<usize> = sites.iter().map(|a| centre.iter().position(|c| c == a)).collect::<Option<_>>()?;
    for (word, smi, at) in &CENTRES[first..] {
        if at.len() != sites.len() {
            continue;
        }
        let Ok(model) = crate::formats::parse_smiles(smi) else { continue };
        let shape = |doc: &Doc| {
            let mut els: Vec<u8> = doc.atoms.iter().map(|a| a.el).collect();
            els.sort();
            let mut bonds: Vec<(u8, u8, u8)> = doc.bonds.iter().map(|b| (doc.atoms[b.a].el.min(doc.atoms[b.b].el), doc.atoms[b.a].el.max(doc.atoms[b.b].el), b.order)).collect();
            bonds.sort();
            (els, bonds)
        };
        if shape(&model) == shape(&core) && kinds(&model, at) == kinds(&core, &mine) {
            return Some(word.to_string());
        }
    }
    None
}

/// Reads a multiplicative name: "2,2′-oxydi(ethan-1-amine)" → its SMILES.
pub(crate) fn read(name: &str) -> Option<String> {
    if std::env::var_os("FORMULA_NO_MULT").is_some() {
        return None;
    }
    let out = crate::iupac::without_marks(|| read_marked(name));
    if out.is_some() {
        LAST_READ.with(|l| {
            let mut l = l.borrow_mut();
            let k = key(name);
            if !l.contains(&k) {
                if l.len() >= 16 {
                    l.remove(0);
                }
                l.push(k);
            }
        });
    }
    out
}

thread_local! {
    /// The names this reader read last, by their letters and digits.
    static LAST_READ: std::cell::RefCell<Vec<String>> = const { std::cell::RefCell::new(Vec::new()) };
}

/// (Without the stereodescriptors, which the name may have lost on its way here, and which
/// come here in small letters.)
fn key(name: &str) -> String {
    let ch: Vec<char> = name.chars().collect();
    let item = |t: &str| {
        let t = t.trim_end_matches('*');
        let mut c = t.chars().rev();
        c.next().is_some_and(|l| "rsezRSEZ\u{39e}\u{3be}".contains(l)) && c.all(|x| x.is_ascii_digit() || "′″‴'".contains(x) || ('a'..='h').contains(&x))
    };
    let (mut out, mut i) = (String::new(), 0);
    while i < ch.len() {
        if ch[i] == '(' {
            if let Some(len) = ch[i + 1..].iter().position(|&c| c == ')') {
                let inner: String = ch[i + 1..i + 1 + len].iter().collect();
                if !inner.is_empty() && inner.split(',').all(item) && ch.get(i + len + 2) == Some(&'-') {
                    i += len + 3;
                    continue;
                }
            }
        }
        if ch[i].is_alphanumeric() {
            out.extend(ch[i].to_lowercase());
        }
        i += 1;
    }
    out
}

/// Whether the name just read was read here, as a multiplicative name. (Its units and centre
/// are read through helper names, which do not carry the reader's marks.)
pub(crate) fn read_this(name: &str) -> bool {
    LAST_READ.with(|l| l.borrow().contains(&key(name)))
}

/// The atoms that the numbered descriptors of a central group speak of, in the compound `d`
/// read from a multiplicative name: the centres 1 and 2 of "N,N′-[(1R,2S)-cyclohexane-1,2-
/// diyl]diacetamide". Which descriptor group of the name it is (`starts` says where each
/// stands), and its atoms in the order of the descriptors. The group is read by itself with a
/// halogen atom for each arm and then found again in the compound, where what is left must be
/// so many like pieces.
pub(crate) fn central_places(d: &Doc, name: &str, starts: &[(usize, usize)]) -> Option<(usize, Vec<usize>)> {
    for (group, &(from, to)) in starts.iter().enumerate() {
        let desc = name[from..to].trim_end_matches('-');
        if !desc.starts_with('(') || !desc.contains(|c: char| c.is_ascii_digit()) {
            continue;
        }
        // The parent and its free valences, up to "-diyl" outside any marks.
        let text = &name[to..];
        let mut depth = 0i32;
        let end = text.char_indices().find_map(|(i, c)| {
            match c {
                '(' | '[' | '{' => depth += 1,
                ')' | ']' | '}' => depth -= 1,
                ' ' => depth = -1,
                _ => {}
            }
            if depth < 0 {
                return Some(None);
            }
            (depth == 0).then(|| [("-diyl", 2usize), ("-triyl", 3), ("-tetrayl", 4)].into_iter().find(|e| text[i..].starts_with(e.0)).map(|e| (i, e.1))).flatten().map(Some)
        });
        let Some(Some((at, k))) = end else { continue };
        // (With the hydrogen that goes with its free valences in front: "…-1,2(3H)-diyl".)
        let heads = std::iter::once(text[..at].to_string()).chain(crate::iupac::sites_as_hydro(&format!("{}-", &text[..at])).into_iter().map(|h| h.trim_end_matches('-').to_string()));
        let read = heads.into_iter().find_map(|head| {
            let (parent, locants) = head.rsplit_once('-')?;
            if parent.is_empty() || locants.split(',').count() != k || !locants.chars().all(|c| c.is_ascii_digit() || c == ',') {
                return None;
            }
            let (word, el) = [("iodo", 53u8), ("bromo", 35), ("chloro", 17), ("fluoro", 9)].into_iter().find(|w| !parent.contains(w.0))?;
            let sep = if parent.starts_with(|c: char| c.is_ascii_digit() || "([{".contains(c)) { "-" } else { "" };
            let helper = format!("{locants}-{}{word}{sep}{parent}", crate::rules::MULT[k]);
            Some((crate::names::name_to_structure(&helper)?, helper, el))
        });
        let Some((h, helper, el)) = read else { continue };
        let Some(places) = crate::iupac::stated_places(&h, &format!("{desc}-{helper}")) else { continue };
        let Some(places) = places.into_iter().map(|p| p.filter(|x| x.0 == x.1).map(|x| x.0)).collect::<Option<Vec<usize>>>() else { continue };
        let markers: Vec<usize> = (0..h.atoms.len()).filter(|&a| h.atoms[a].el == el && h.neighbors(a).len() == 1).collect();
        if markers.len() != k || places.is_empty() {
            continue;
        }
        let ways = embeddings(&h, &markers, d);
        let at = |w: &Vec<usize>| places.iter().map(|&p| w[p]).collect::<Vec<usize>>();
        let mut answers: Vec<Vec<usize>> = Vec::new();
        for w in &ways {
            let v = at(w);
            if !answers.contains(&v) {
                answers.push(v);
            }
        }
        // (Turned round, a like-ended group is the same compound: the atoms are told apart by
        // marks that must then make no difference.)
        let marked = |v: &[usize]| {
            let mut t = d.clone();
            v.iter().enumerate().for_each(|(i, &a)| t.atoms[a].isotope = 100 + i as u16);
            crate::names::label_invariants(&t)
        };
        let Some(first) = answers.first() else { continue };
        if answers.len() > 24 || answers[1..].iter().any(|v| marked(v) != marked(first)) {
            continue;
        }
        return Some((group, first.clone()));
    }
    None
}

/// The ways to find a group again in a compound: for each of its atoms the compound's atom,
/// `usize::MAX` for the markers. What is left of the compound must fall into as many pieces as
/// there are markers, all of the same atoms, each on the atom that carried its marker.
fn embeddings(h: &Doc, markers: &[usize], d: &Doc) -> Vec<Vec<usize>> {
    let own: Vec<usize> = (0..h.atoms.len()).filter(|a| !markers.contains(a)).collect();
    // The group's atoms in an order in which each but the first follows a neighbour.
    let mut order: Vec<(usize, Option<usize>)> = Vec::new();
    let Some(&start) = own.first() else { return Vec::new() };
    let mut queue = std::collections::VecDeque::from([(start, None)]);
    let mut seen = HashSet::from([start]);
    while let Some((a, from)) = queue.pop_front() {
        order.push((a, from));
        for b in h.neighbors(a) {
            if !markers.contains(&b) && seen.insert(b) {
                queue.push_back((b, Some(a)));
            }
        }
    }
    if order.len() != own.len() || own.len() > d.atoms.len() {
        return Vec::new();
    }
    let like = |a: usize, x: usize| {
        let (p, q) = (&h.atoms[a], &d.atoms[x]);
        p.el == q.el && p.charge == q.charge && h.neighbors(a).len() == d.neighbors(x).len() && h.implicit_h(a) == d.implicit_h(x)
    };
    fn go(h: &Doc, d: &Doc, order: &[(usize, Option<usize>)], i: usize, map: &mut Vec<usize>, like: &dyn Fn(usize, usize) -> bool, out: &mut Vec<Vec<usize>>, steps: &mut usize) {
        *steps += 1;
        if *steps > 200_000 || out.len() >= 64 {
            return;
        }
        let Some(&(a, from)) = order.get(i) else {
            out.push(map.clone());
            return;
        };
        let cand: Vec<usize> = match from {
            Some(f) => d.neighbors(map[f]),
            None => (0..d.atoms.len()).collect(),
        };
        for x in cand {
            if map.contains(&x) || !like(a, x) {
                continue;
            }
            // Every bond of the group between atoms already placed.
            if !h.neighbors(a).iter().all(|&b| map[b] == usize::MAX || d.find_bond(x, map[b]).is_some()) {
                continue;
            }
            map[a] = x;
            go(h, d, order, i + 1, map, like, out, steps);
            map[a] = usize::MAX;
        }
    }
    let (mut map, mut out, mut steps) = (vec![usize::MAX; h.atoms.len()], Vec::new(), 0);
    go(h, d, &order, 0, &mut map, &like, &mut out, &mut steps);
    out.retain(|m| {
        let inside: HashSet<usize> = m.iter().copied().filter(|&x| x != usize::MAX).collect();
        let mut pieces: Vec<Vec<(u8, usize)>> = Vec::new();
        let mut done = inside.clone();
        for &mk in markers {
            let at = m[h.neighbors(mk)[0]];
            let Some(&root) = d.neighbors(at).iter().find(|x| !done.contains(x)) else { return false };
            let mut piece = vec![root];
            done.insert(root);
            let mut i = 0;
            while i < piece.len() {
                for y in d.neighbors(piece[i]) {
                    if done.insert(y) {
                        piece.push(y);
                    }
                }
                i += 1;
            }
            let mut kinds: Vec<(u8, usize)> = piece.iter().map(|&x| (d.atoms[x].el, d.neighbors(x).len())).collect();
            kinds.sort();
            pieces.push(kinds);
        }
        done.len() == d.atoms.len() && pieces.windows(2).all(|w| w[0] == w[1])
    });
    out
}

fn read_marked(name: &str) -> Option<String> {
    let lower: String = name.trim().replace("''", "″").replace('\'', "′");
    // (A name comes here in lower case, and a unit is read by its own name, descriptors and all.)
    let uncased = !lower.chars().any(|c| c.is_ascii_uppercase());
    let lower = if uncased { upper_descriptors(&lower) } else { lower };
    // (So the letter of a thio acid: "3,3′-oxydi(propaneselenoic Se-acid)".)
    let lower = if crate::smallacids::off() { lower } else { lower.replace(" se-acid", " Se-acid").replace(" te-acid", " Te-acid").replace(" s-acid", " S-acid").replace(" o-acid", " O-acid") };
    // "(1E,1′E)-1,1′-sulfanediyldi(cyclooct-1-ene)": the units' own configuration, which is
    // that of the whole compound. A unit is read with a marker where the centre goes, and a
    // marker may rank otherwise than the centre does, so the other letters are tried as well
    // and the structure that has the stated ones is kept.
    // (A unit with two or three sets of numbers of its own leaves the next ones to the second
    // unit: "(3R,3″R)-1,1″-…bis(1′-methyl-3,3′-bipiperidine)".)
    let mut stated = false;
    for sets in 1..=3 {
        let Some((items, units, rest, others)) = front_descriptors(&lower, sets) else { continue };
        let n = items.len();
        if n > 8 {
            return None;
        }
        let _own = OwnLetters::set(others);
        // One letter otherwise than stated, or with few of them any number.
        let masks: Vec<usize> = if n <= 3 { (0..1 << n).collect() } else { std::iter::once(0).chain((0..n).map(|j| 1 << j)).collect() };
        // (A name that comes in small letters does not show which of them were small already,
        // the "r" and "s" of "(1r,1′r,4r,4′r)-4,4′-methylenedi(cyclohexan-1-ol)".)
        let chiral: Vec<usize> = (0..n).filter(|&j| matches!(items[j].1, 'R' | 'S')).collect();
        let k = if uncased { chiral.len() } else { 0 };
        let mut small: Vec<usize> = vec![0];
        if k > 0 {
            small.push((1 << k) - 1);
            if k <= 3 {
                small.extend(1..(1 << k) - 1);
            }
        }
        for which in small {
            let cased = items.iter().enumerate().map(|(j, (l, c))| match chiral.iter().position(|&x| x == j) {
                Some(b) if (which >> b) & 1 == 1 => format!("{l}{}", c.to_ascii_lowercase()),
                _ => format!("{l}{c}"),
            });
            let desc = cased.collect::<Vec<_>>().join(",");
            for &mask in &masks {
                let before = FLIP.with(|f| f.replace(mask));
                let r = read_plain(rest, Some((&desc, units)));
                FLIP.with(|f| f.set(before));
                if r.is_some() {
                    return r;
                }
            }
        }
        stated = true;
    }
    if stated { None } else { read_plain(&lower, None) }
}

/// A name in lower case with the letters of its stereodescriptors capital again: "(2r)" is
/// "(2R)", "(1e,1′e)" is "(1E,1′E)".
fn upper_descriptors(name: &str) -> String {
    let ch: Vec<char> = name.chars().collect();
    let mut out = String::with_capacity(name.len());
    let mut i = 0;
    while i < ch.len() {
        if ch[i] == '(' {
            if let Some(len) = ch[i + 1..].iter().position(|&c| c == ')') {
                let inner: String = ch[i + 1..i + 1 + len].iter().collect();
                let split = |item: &str| -> Option<(String, char)> {
                    let letter = item.chars().last()?;
                    let head = &item[..item.len() - letter.len_utf8()];
                    (matches!(letter, 'r' | 's' | 'e' | 'z') && (head.is_empty() || numbered(head))).then(|| (head.to_string(), letter.to_ascii_uppercase()))
                };
                let items: Vec<Option<(String, char)>> = inner.split(',').map(split).collect();
                // (One without a locant, "(r)-", is a descriptor where a hyphen follows it.)
                let bare = items.iter().flatten().any(|x| x.0.is_empty());
                if !inner.is_empty() && items.iter().all(|x| x.is_some()) && (!bare || ch.get(i + len + 2) == Some(&'-')) {
                    let text: Vec<String> = items.into_iter().flatten().map(|(h, l)| format!("{h}{l}")).collect();
                    out.push('(');
                    out.push_str(&text.join(","));
                    out.push(')');
                    i += len + 2;
                    continue;
                }
            }
        }
        out.push(ch[i]);
        i += 1;
    }
    out
}

thread_local! {
    /// Which of a unit's stated letters are built as the other one (a bit for each item).
    static FLIP: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

/// The later units' own letters, for as long as this is kept.
struct OwnLetters(Vec<Vec<char>>);

impl OwnLetters {
    fn set(letters: Vec<Vec<char>>) -> OwnLetters {
        OwnLetters(OTHERS.with(|o| o.replace(letters)))
    }
}

impl Drop for OwnLetters {
    fn drop(&mut self) {
        OTHERS.with(|o| o.replace(std::mem::take(&mut self.0)));
    }
}

/// The units' configuration in front of a multiplicative name, "(2S,2′S)-…": the items of the
/// first unit, how many units there are, the rest of the name, and the letters of the later
/// units where not all are the same.
#[allow(clippy::type_complexity)]
fn front_descriptors(name: &str, sets: usize) -> Option<(Vec<(String, char)>, usize, &str, Vec<Vec<char>>)> {
    if !name.starts_with('(') {
        return None;
    }
    let (inner, tail) = enclosed(name)?;
    let rest = tail.strip_prefix('-')?;
    // (A name may come in lower case, where "s" is the letter S.)
    let lowered = !name.chars().any(|c| c.is_ascii_uppercase());
    let mut lists: Vec<Vec<(String, char)>> = vec![Vec::new(); 4];
    for item in inner.split(',') {
        let letter = item.chars().last()?;
        let (loc, primes) = primes_apart(&item[..item.len() - letter.len_utf8()]);
        let unit = primes / sets;
        let letter = match letter {
            'e' => 'E',
            'z' => 'Z',
            'r' if lowered => 'R',
            's' if lowered => 'S',
            '\u{3be}' => '\u{39e}',
            c => c,
        };
        if !unit_locant(&loc) || !matches!(letter, 'E' | 'Z' | 'R' | 'S' | 'r' | 's' | '\u{39e}') || unit > 3 {
            return None;
        }
        lists[unit].push((with_primes(&loc, primes % sets), letter));
    }
    let units = lists.iter().take_while(|l| !l.is_empty()).count();
    let places = |l: &[(String, char)]| l.iter().map(|x| x.0.clone()).collect::<Vec<_>>();
    if units < 2 || lists.iter().skip(units).any(|l| !l.is_empty()) || lists[..units].iter().any(|l| places(l) != places(&lists[0])) {
        return None;
    }
    let others = if lists[..units].iter().all(|l| *l == lists[0]) { Vec::new() } else { lists[1..units].iter().map(|l| l.iter().map(|x| x.1).collect()).collect() };
    Some((lists.swap_remove(0), units, rest, others))
}

/// A locant of a unit's own, without primes: "2", and at a fusion atom "3a".
fn unit_locant(loc: &str) -> bool {
    let digits = loc.trim_end_matches(|c: char| ('a'..='h').contains(&c));
    !digits.is_empty() && loc.len() - digits.len() <= 1 && digits.chars().all(|c| c.is_ascii_digit())
}

/// The unit's name with the configuration the front of the name gave it.
fn fronted(unit_text: &str, k: usize, front: Option<(&str, usize)>) -> Option<String> {
    match front {
        Some((desc, units)) => (units == k).then(|| format!("({desc})-{unit_text}")),
        None => Some(unit_text.to_string()),
    }
}

/// A descriptor and where it stands: an atom twice, or the two atoms of a double bond.
type Lettered = ((usize, usize), char);

/// Every descriptor of a structure with its place, in order; `at` gives an atom its number, or
/// none where the atom is not asked about.
fn lettered(d: &Doc, at: impl Fn(usize) -> Option<usize>) -> Vec<Lettered> {
    let c = crate::cip::descriptors(d);
    let centres = c.centres.iter().filter_map(|(&a, &l)| at(a).map(|a| ((a, a), l)));
    let bonds = c.bonds.iter().filter_map(|(&(a, b), &l)| at(a).zip(at(b)).map(|(a, b)| ((a.min(b), a.max(b)), l)));
    let mut out: Vec<Lettered> = centres.chain(bonds).collect();
    out.sort();
    out
}

/// What a unit read with its own configuration carries along: where its marker stood, the
/// bond the marker was on, and the letters the unit must show in the finished compound.
struct UnitMark {
    pos: egui::Pos2,
    stereo: crate::doc::Stereo,
    from_attach: bool,
    want: Vec<Lettered>,
    /// Whether a unit that shows other letters makes the name unreadable (a configuration
    /// cited in front), or only leaves the structure without one (a descriptor inside the unit).
    strict: bool,
    /// The letters of the second unit and the later ones, where they are not those of the first:
    /// "(2R,2′S)-1,1′-oxydi(propan-2-ol)".
    others: Vec<Vec<Lettered>>,
}

thread_local! {
    /// The letters of the second unit and the later ones, in the order of the first unit's items.
    static OTHERS: std::cell::RefCell<Vec<Vec<char>>> = const { std::cell::RefCell::new(Vec::new()) };
}

/// A unit's structure and the atom the centre goes on. A unit with a configuration of its own,
/// "(2S)-propanoic acid" at locant 2, is read with a halogen at that locant, which is then
/// taken off again.
fn read_unit(unit_text: &str, locant: Option<&str>) -> Option<(Doc, usize, Option<UnitMark>)> {
    // (The atom gives up a hydrogen atom, so it must have one: phosphoric acid has none on its
    // phosphorus atom, and "ethane-1,2-diyl bis(phosphate)" is an ester.)
    read_unit_any(unit_text, locant).filter(|(unit, a, _)| !matches!(unit.atoms[*a].el, 5 | 15 | 33 | 51 | 83) || unit.implicit_h(*a) > 0)
}

fn read_unit_any(unit_text: &str, locant: Option<&str>) -> Option<(Doc, usize, Option<UnitMark>)> {
    let Some((items, bare)) = unit_front(unit_text) else {
        // A descriptor inside the unit's name, "4-[(2R)-butan-2-yl]benzene": the unit's name
        // with a halogen where the centre goes is a name of its own, which is read with its
        // configuration.
        // (The unit's letters are checked in the finished compound, so the name may be in any
        // style: "4-((R)-butan-2-yl)benzene", "N-((R)-1-phenylethyl)acetamide" on its nitrogen.)
        if let Some(l) = locant.filter(|l| numbered(l) || l.eq_ignore_ascii_case("n")).filter(|_| !descriptor_letters(unit_text).is_empty()) {
            for (word, el) in [("bromo", 35u8), ("iodo", 53), ("chloro", 17), ("fluoro", 9)] {
                if unit_text.contains(word) {
                    continue;
                }
                let sep = if unit_text.starts_with(|c: char| c.is_ascii_digit() || "([{".contains(c)) { "-" } else { "" };
                let Some(full) = crate::iupac::with_marks(|| crate::names::name_to_structure(&format!("{l}-{word}{sep}{unit_text}"))) else { continue };
                let markers: Vec<usize> = (0..full.atoms.len()).filter(|&a| full.atoms[a].el == el && full.neighbors(a).len() == 1).collect();
                let [m] = markers[..] else { continue };
                let a = full.neighbors(m)[0];
                let Some(bi) = full.find_bond(m, a) else { continue };
                let mut want = lettered(&full, |x| (x != m).then_some(if x > m { x - 1 } else { x }));
                want.retain(|x| x.1 != '\u{39e}');
                if want.is_empty() {
                    continue;
                }
                let mark = UnitMark { pos: full.atoms[m].pos, stereo: full.bonds[bi].stereo, from_attach: full.bonds[bi].a == a, want, strict: false, others: Vec::new() };
                let keep: std::collections::BTreeSet<usize> = (0..full.atoms.len()).filter(|&x| x != m).collect();
                let unit = full.extract(&crate::doc::Selection { atoms: keep, ..Default::default() });
                return Some((unit, if a > m { a - 1 } else { a }, Some(mark)));
            }
        }
        let unit = unit_structure(unit_text, locant)?;
        // (No unit has more numbers than atoms: "1,39′-…dibenzene".)
        if locant.and_then(|l| l.parse::<usize>().ok()).is_some_and(|n| n > unit.atoms.len()) {
            return None;
        }
        // No place said. An onium unit is joined by its charged atom ("trimethylammonium",
        // "triphenylphosphonium"), a chain by the end away from its group: "1,4-phenylene-
        // dipropionic acid" is the 3,3′-compound.
        if locant.is_none() && !unit_text.contains(|c: char| c.is_ascii_digit()) {
            let charged: Vec<usize> = (0..unit.atoms.len()).filter(|&a| unit.atoms[a].charge > 0).collect();
            if let [a] = charged[..]
                && unit_text.ends_with("ium")
                && unit.implicit_h(a) >= 1
            {
                let mut unit = unit;
                // ("sulfanylium" is HS⁺, and S⁺ where it is joined; "azanium" has one more.)
                unit.atoms[a].hydrogens = if unit_text.ends_with("ylium") { Some((unit.implicit_h(a) - 1) as u8) } else { None };
                return Some((unit, a, None));
            }
            let ends: Vec<usize> = (0..unit.atoms.len()).filter(|&a| unit.atoms[a].el == 6 && unit.neighbors(a).len() == 1 && unit.atoms[unit.neighbors(a)[0]].el == 6).collect();
            let chain = unit.bonds.len() + 1 == unit.atoms.len() && charged.is_empty() && (0..unit.atoms.len()).all(|a| unit.atoms[a].el != 6 || unit.neighbors(a).iter().filter(|&&b| unit.atoms[b].el == 6).count() <= 2);
            if let ([a], true) = (&ends[..], chain && crate::iupac::has_principal_group(&unit)) {
                return Some((unit, *a, None));
            }
        }
        let (stated, other) = attachments(&unit, unit_text, locant);
        if let Some(attach) = stated {
            return Some((unit, attach, None));
        }
        // (The hydride's one atom, whatever else is on it: "methylenebis[diphenyl(oxo)-λ⁵-phosphane]".)
        if locant.is_none()
            && let Some(a) = hydride_atom(&unit, unit_text)
        {
            return Some((unit, a, None));
        }
        // (A unit without locants, "methylbenzene", has the numbers of its own name; with a
        // number put before it, "4-bromomethylbenzene", it would be another compound.)
        if !unit_text.contains(|c: char| c.is_ascii_digit())
            && let Some(a) = locant.filter(|l| numbered(l)).and_then(|_| place_by_number(&unit, locant, None))
        {
            return Some((unit, a, None));
        }
        if let Some((unit, attach)) = stated_attachment(&unit, unit_text, locant) {
            return Some((unit, attach, None));
        }
        let attach = place_by_number(&unit, locant, other)?;
        return Some((unit, attach, None));
    };
    // (Joined by its nitrogen too: "(2E,2′E)-N,N′-(ethane-1,2-diyl)di(but-2-enamide)".)
    let locant = locant.filter(|l| numbered(l) || l.eq_ignore_ascii_case("n"))?;
    let locant = if locant.eq_ignore_ascii_case("n") { "N" } else { locant };
    let mask = FLIP.with(|f| f.get());
    let other = |c: char| match c {
        'E' => 'Z',
        'Z' => 'E',
        'R' => 'S',
        'S' => 'R',
        'r' => 's',
        's' => 'r',
        x => x,
    };
    let built: Vec<(String, char)> = items.iter().enumerate().map(|(j, (l, c))| (l.clone(), if (mask >> j) & 1 == 1 { other(*c) } else { *c })).collect();
    let desc = built.iter().map(|(l, c)| format!("{l}{c}")).collect::<Vec<_>>().join(",");
    let (word, el) = [("bromo", 35u8), ("iodo", 53), ("chloro", 17), ("fluoro", 9)].into_iter().find(|w| !bare.contains(w.0))?;
    let sep = if bare.starts_with(|c: char| c.is_ascii_digit() || "([{".contains(c)) { "-" } else { "" };
    let text = format!("({desc})-{locant}-{word}{sep}{bare}");
    let full = crate::iupac::with_marks(|| crate::names::name_to_structure(&text))?;
    let markers: Vec<usize> = (0..full.atoms.len()).filter(|&a| full.atoms[a].el == el && full.neighbors(a).len() == 1).collect();
    let [m] = markers[..] else { return None };
    let a = full.neighbors(m)[0];
    let bond = &full.bonds[full.find_bond(m, a)?];
    // The letters the marked unit shows, with the stated ones in place of those it was built with.
    // (Each at its own atom: "(1R,2S)" and "(1S,2R)" are the same letters.)
    let own = |x: usize| (x != m).then_some(if x > m { x - 1 } else { x });
    let mut want = lettered(&full, own);
    let places = crate::iupac::with_marks(|| crate::iupac::stated_places(&full, &text))?;
    let mut others: Vec<Vec<Lettered>> = OTHERS.with(|o| o.borrow().iter().map(|_| want.clone()).collect());
    for (j, (_, letter)) in items.iter().enumerate() {
        let (a, b) = (*places.get(j)?)?;
        let at = (own(a)?, own(b)?);
        let at = (at.0.min(at.1), at.0.max(at.1));
        want.iter_mut().find(|x| x.0 == at)?.1 = *letter;
        for (u, w) in others.iter_mut().enumerate() {
            let c = OTHERS.with(|o| o.borrow().get(u).and_then(|l| l.get(j)).copied())?;
            w.iter_mut().find(|x| x.0 == at)?.1 = c;
        }
    }
    let mark = UnitMark { pos: full.atoms[m].pos, stereo: bond.stereo, from_attach: bond.a == a, want, strict: true, others };
    let keep: std::collections::BTreeSet<usize> = (0..full.atoms.len()).filter(|&x| x != m).collect();
    let unit = full.extract(&crate::doc::Selection { atoms: keep, ..Default::default() });
    Some((unit, if a > m { a - 1 } else { a }, Some(mark)))
}

/// Joins the unit whose atoms were appended last (from `off` on) to the centre's atom `site`.
/// A unit with a configuration of its own is moved so that the centre's atom stands where its
/// marker stood, and the new bond is drawn as the marker's was.
fn join_unit(out: &mut Doc, site: usize, off: usize, attach: usize, order: u8, mark: Option<&UnitMark>, movable: bool) -> Option<()> {
    match mark {
        Some(m) => {
            if movable {
                let shift = out.atoms[site].pos - m.pos;
                for a in off..out.atoms.len() {
                    out.atoms[a].pos += shift;
                }
            }
            let (a, b) = if m.from_attach { (off + attach, site) } else { (site, off + attach) };
            out.add_bond(a, b, order, m.stereo)?;
        }
        None => {
            out.add_bond(site, off + attach, order, Default::default())?;
        }
    }
    Some(())
}

thread_local! {
    /// The level at which the units of the name read are told apart, by marks in the place of a
    /// mass number (0: none).
    static UNITS_TOLD: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

/// The first of the marks, above all mass numbers.
const FIRST_MARK: u16 = 900;

/// The compound of a multiplied name, with the unit that each atom belongs to (None: the centre).
pub(crate) fn read_with_units(name: &str) -> Option<(Doc, Vec<Option<usize>>)> {
    let was = UNITS_TOLD.with(|u| u.replace(depth() + 1));
    let text = read(name);
    UNITS_TOLD.with(|u| u.set(was));
    let mut d = crate::formats::parse_smiles(&text?).ok()?;
    let units: Vec<Option<usize>> = d.atoms.iter().map(|a| a.isotope.checked_sub(FIRST_MARK).map(usize::from)).collect();
    for a in d.atoms.iter_mut().filter(|a| a.isotope >= FIRST_MARK) {
        a.isotope = 0;
    }
    units.iter().any(Option::is_some).then_some((d, units))
}

/// The compound with the marks of `read_with_units`: where the atoms of each unit begin and end.
fn with_units_told(out: &Doc, units: impl Iterator<Item = (usize, usize)>) -> Option<String> {
    if UNITS_TOLD.with(|u| u.get()) != depth() || depth() == 0 {
        return None;
    }
    let mut told = out.clone();
    for (k, (from, to)) in units.enumerate() {
        for a in told.atoms.get_mut(from..to)? {
            a.isotope = FIRST_MARK + k as u16;
        }
    }
    Some(crate::formats::write_smiles(&told))
}

/// The SMILES of a compound put together from a centre and `k` units. A configuration inside
/// the units ("4-[(2R)-butan-2-yl]benzene") is written out where the compound then shows each
/// unit's own letters and no others; the joints themselves have no layout to speak of, so
/// anything else is written without configuration.
pub(crate) fn write_joined(out: &Doc, unit: &Doc, attach: usize, k: usize, centre_stereo: bool) -> String {
    let n = unit.atoms.len();
    if let Some(told) = out.atoms.len().checked_sub(k * n).and_then(|base| with_units_told(out, (0..k).map(|u| (base + u * n, base + (u + 1) * n)))) {
        return told;
    }
    if centre_stereo {
        return crate::formats::write_smiles_stereo(out);
    }
    let plain = crate::formats::write_smiles(out);
    let own = crate::cip::descriptors(unit);
    let said = |c: &char| *c != '\u{39e}';
    // (Nothing at the atom the centre is on: what is there depends on the joint.)
    if own.centres.contains_key(&attach) || own.bonds.keys().any(|b| b.0 == attach || b.1 == attach) {
        return plain;
    }
    let mut letters: Vec<char> = own.all().copied().filter(said).collect();
    if letters.is_empty() {
        return plain;
    }
    letters.sort();
    let mut want: Vec<char> = Vec::new();
    for _ in 0..k {
        want.extend(letters.iter().copied());
    }
    want.sort();
    let text = crate::formats::write_smiles_stereo(out);
    let Ok(back) = crate::formats::parse_smiles(&text) else { return plain };
    let c = crate::cip::descriptors(&back);
    let mut got: Vec<char> = c.all().copied().filter(said).collect();
    got.sort();
    if got == want { text } else { plain }
}

/// The SMILES of a compound whose units were read with a marker: with its configuration where
/// each unit shows the letters it must; where it does not, nothing for a configuration cited
/// in front of the name, and the structure without configuration for one inside the units.
fn finish_marked(out: &Doc, ranges: &[(usize, usize)], mark: &UnitMark) -> Option<String> {
    if let Some(told) = with_units_told(out, ranges.iter().copied()) {
        return Some(told);
    }
    // A unit with letters of its own: its centres that differ from the first unit's are turned
    // over. (Not a double bond, which is no matter of wedges.)
    let turned;
    let out = if mark.others.is_empty() {
        out
    } else {
        let mut t = out.clone();
        for (&(lo, _), want) in ranges.iter().skip(1).zip(&mark.others) {
            for (first, own) in mark.want.iter().zip(want).filter(|(x, y)| x.1 != y.1) {
                if own.0.0 != own.0.1 || first.1.is_ascii_uppercase() != own.1.is_ascii_uppercase() {
                    return None;
                }
                for b in t.bonds.iter_mut().filter(|b| b.a == lo + own.0.0) {
                    b.stereo = match b.stereo {
                        crate::doc::Stereo::Wedge => crate::doc::Stereo::Hash,
                        crate::doc::Stereo::Hash => crate::doc::Stereo::Wedge,
                        s => s,
                    };
                }
            }
        }
        turned = t;
        &turned
    };
    if units_agree(out, ranges, mark) {
        return Some(crate::formats::write_smiles_stereo(out));
    }
    (!mark.strict).then(|| crate::formats::write_smiles(out))
}

/// Whether each unit of the finished compound shows the letters it must.
fn units_agree(out: &Doc, ranges: &[(usize, usize)], mark: &UnitMark) -> bool {
    ranges.iter().enumerate().all(|(i, &(lo, hi))| {
        let mut v = lettered(out, |x| (x >= lo && x < hi).then(|| x - lo));
        v.retain(|x| mark.strict || x.1 != '\u{39e}');
        v == *if i == 0 { &mark.want } else { mark.others.get(i - 1).unwrap_or(&mark.want) }
    })
}

fn read_plain(lower: &str, front: Option<(&str, usize)>) -> Option<String> {
    let _level = Level::enter(2)?;
    // (a) the locants of attachment, all the same number with more primes each time.
    let mut rest = lower;
    let mut locants: Vec<Option<String>> = vec![None];
    if let Some(dash) = lower.find('-') {
        let head = &lower[..dash];
        // Locants may be on nitrogen too: "N¹,N¹′-methylenedi(ethane-1,2-diamine)".
        // And on the oxygen of hydroxylamine: "O,O′-(ethane-1,2-diyl)bis(hydroxylamine)".
        // And at a fusion atom: "4a,4′a-methylenebis(decahydronaphthalene)".
        // And on phosphorus or its like: "P,P′-methylenebis(…-λ⁵-phosphanimine)".
        let lettered = |l: &str| ["p", "as", "sb", "si"].contains(&primes_apart(l).0.to_ascii_lowercase().as_str());
        if head.split(',').all(numbered) || head.split(',').all(lettered) && !crate::smallacids::off() || !head.is_empty() && head.chars().all(|c| c.is_ascii_digit() || c == ',' || c == '′' || c == '″' || c == '‴' || c == '⁗' || c == '\'' || c == 'N' || c == 'n' || c == 'O' || c == 'o' || "¹²³⁴⁵⁶⁷⁸⁹".contains(c)) {
            let parts: Vec<(String, usize)> = head.split(',').map(primes_apart).collect();
            let (base, own) = parts[0].clone();
            if !base.is_empty() && parts.iter().all(|p| p.0 == base) {
                let steps: Vec<usize> = parts.windows(2).map(|w| w[1].1.saturating_sub(w[0].1)).collect();
                let even = steps.windows(2).all(|w| w[0] == w[1]);
                let (primed, plain) = (head.split(',').next().unwrap_or(&base).to_string(), base.clone());
                locants = match steps.first() {
                    // The unit's own locant has primes where the next unit has more of them than
                    // that: "N′,N‴-" (a hydrazide's N′), "4′,4‴-" of two pairs of rings, and
                    // "4′,4⁗-" of two rows of three.
                    Some(&s) if own > 0 && even && s > own => vec![Some(primed)],
                    // "4′,4″-" may be meant for the 4′ of each unit, or be counted from the
                    // centre on: the unit has only one of the two free, or the name is not read.
                    Some(&1) if own == 1 && even && numbered(&primed) => vec![Some(primed), Some(plain)],
                    _ => vec![Some(plain)],
                };
                rest = &lower[dash + 1..];
            }
        }
    }
    let older = crate::readwords::older_middle(rest);
    let rest = older.as_deref().unwrap_or(rest);
    let mut found = locants.iter().filter_map(|l| read_joined(rest, l.as_deref(), front));
    let first = found.next()?;
    let same = |other: &String| matches!((crate::formats::parse_smiles(&first), crate::formats::parse_smiles(other)), (Ok(a), Ok(b)) if crate::names::same_structure(&a, &b));
    found.all(|other| same(&other)).then_some(first)
}

/// A locant without its primes, and how many it has: "4″" is ("4", 2), and "4′a", at a fusion
/// atom, is ("4a", 1). (The primes of older names stand after the letter: "4a′".)
fn primes_apart(locant: &str) -> (String, usize) {
    let count = |c: char| match c {
        '\'' | '′' => 1,
        '″' => 2,
        '‴' => 3,
        '⁗' => 4,
        _ => 0,
    };
    (locant.chars().filter(|&c| count(c) == 0).collect(), locant.chars().map(count).sum())
}

/// A locant with so many primes more, which stand before the letter of a fusion atom and come
/// in groups of three (P-16.9.4, P-16.9.6): "4′" and two are "4‴", "4a" and one are "4′a".
fn with_primes(locant: &str, more: usize) -> String {
    let (base, own) = primes_apart(locant);
    let number = base.trim_end_matches(|c: char| ('a'..='h').contains(&c));
    let n = own + more;
    format!("{number}{}{}{}", "‴".repeat(n / 3), ["", "′", "″"][n % 3], &base[number.len()..])
}

/// The place of a locant in a list: by its number, the letter of a fusion atom, its primes.
fn place_in_order(locant: &str) -> (usize, String, usize) {
    let (base, primes) = primes_apart(locant);
    let digits = base.chars().take_while(char::is_ascii_digit).count();
    (base[..digits].parse().unwrap_or(0), base[digits..].to_string(), primes)
}

/// How many sets of numbers a unit has: two where it is a pair of rings, with a 4 and a 4′, or a
/// spiro compound of two ring systems, and one for most. The numbers of the next unit have so
/// many primes more (P-16.9.4): "4,4″-oxybis(1,1′-biphenyl)", "4′,4‴-…".
fn number_sets(unit: &str) -> usize {
    // (A metallocene has a 1 and a 1′ as well, which its name alone does not show.)
    let primed = crate::metallocene::word_in(unit).is_some() || unit.char_indices().any(|(k, c)| matches!(c, '′' | '″' | '‴') && unit[..k].ends_with(|c: char| c.is_ascii_digit()));
    let numbers = |d: Doc| crate::iupac::structure_to_name_raw_plain(&crate::formats::expand_labels(&d));
    match primed.then(|| crate::names::name_to_structure(unit).and_then(numbers)).flatten() {
        Some((_, numbers)) => 1 + numbers.values().map(|l| primes_apart(l).1).max().unwrap_or(0),
        None => 1,
    }
}

/// Whether a name begins with a place of its units' own second ring, "4′,4‴-" or "4′,4″-".
pub(crate) fn primed_front(name: &str) -> bool {
    let places: Vec<(String, usize)> = name.split('-').next().unwrap_or("").split(',').map(primes_apart).collect();
    places.len() > 1 && places[0].1 > 0 && numbered(&places[0].0) && places.windows(2).all(|w| w[0].0 == w[1].0 && w[0].1 < w[1].1)
}

/// Whether a locant is a number, with primes and the letter of a fusion atom or without: "4",
/// "4′", "4a", "4′a".
fn numbered(locant: &str) -> bool {
    unit_locant(&primes_apart(locant).0)
}

/// Reads "(ethane-1,2-diyl)bis(6-methyl-2,2′-bipyridine)", each unit joined at the locant.
fn read_joined(rest: &str, locant: Option<&str>, front: Option<(&str, usize)>) -> Option<String> {
    if let Some(k) = rest.find("benzenehexayl").filter(|_| !crate::smallacids::off()) {
        let after = &rest[k + "benzenehexayl".len()..];
        let full = if k == 0 { format!("({ALL_OF_BENZENE}){after}") } else { format!("{}{ALL_OF_BENZENE}{after}", &rest[..k]) };
        return read_joined(&full, locant, front);
    }
    // The central group may be enclosed when it carries locants: "(ethane-1,2-diyl)di…".
    // The brackets come off here rather than by reading the name again, which the depth
    // guard would refuse while the namer is checking its own name.
    let unwrapped;
    let rest = match (rest.chars().next(), rest.find(')')) {
        (Some('('), Some(close)) if CENTRES.iter().any(|c| c.0 == &rest[1..close]) && close + 1 < rest.len() => {
            unwrapped = format!("{}{}", &rest[1..close], &rest[close + 1..]);
            unwrapped.as_str()
        }
        _ => rest,
    };
    // A centre of several atoms, named as its polyvalent prefix, or a composite one: its
    // enclosing marks may hold further ones, so the matching mark is found by counting.
    if let Some((inner, tail)) = enclosed(rest) {
        for (mult, k) in COUNTS {
            let Some(unit_text) = tail.strip_prefix(mult) else { continue };
            if unit_text.is_empty() {
                continue;
            }
            let Some(unit_text) = unit_of(unit_text) else { continue };
            let Some(owned) = fronted(unit_text, k, front) else { continue };
            let unit_text = owned.as_str();
            for smi in [build_on_centre(inner, k, unit_text, locant), build_composite(inner, k, unit_text, locant)].into_iter().flatten() {
                return Some(smi);
            }
        }
    }
    // "1,4-phenylenebis(trimethylsilane)", "piperazine-1,4-diylbis(phenylmethanone)": the centre
    // without enclosing marks.
    if !rest.starts_with(['(', '[', '{']) {
        for (end, k) in [("diyl", 2usize), ("phenylene", 2), ("triyl", 3), ("tetrayl", 4), ("pentayl", 5), ("hexayl", 6)] {
            let mut from = 0;
            while let Some(p) = rest[from..].find(end).map(|i| i + from + end.len()) {
                from = p;
                let (central, after) = rest.split_at(p);
                // (Only the last ending of the centre's own name, outside any marks.)
                if central.matches(['(', '[', '{']).count() != central.matches([')', ']', '}']).count() || !central.contains(|c: char| c.is_ascii_digit()) {
                    continue;
                }
                for (mult, _) in COUNTS.into_iter().filter(|c| c.1 == k) {
                    let Some(unit_text) = after.strip_prefix(mult).filter(|u| !u.is_empty()) else { continue };
                    if mult.ends_with('s') && !unit_text.starts_with(['(', '[', '{']) {
                        continue;
                    }
                    let Some(unit_text) = unit_of(unit_text) else { continue };
                    let Some(owned) = fronted(unit_text, k, front) else { continue };
                    for smi in [build_on_centre(central, k, &owned, locant), build_composite(central, k, &owned, locant)].into_iter().flatten() {
                        return Some(smi);
                    }
                }
            }
        }
    }
    // "butanediamidodi(…)": the diamide's group, written without enclosing marks.
    if !rest.starts_with(['(', '[', '{']) {
        if let Some(pos) = rest.find("amido") {
            let (central, after) = rest.split_at(pos + 5);
            for mult in ["bis", "di"] {
                let Some(unit_text) = after.strip_prefix(mult).filter(|u| !u.is_empty()) else { continue };
                let Some(unit_text) = unit_of(unit_text) else { continue };
                let Some(owned) = fronted(unit_text, 2, front) else { continue };
                if let Some(smi) = build_on_centre(central, 2, &owned, locant) {
                    return Some(smi);
                }
            }
        }
    }
    // "hydrazinediylidenedi(…)": written without enclosing marks, having no locants.
    // (And the older words of chains: "N,N′-ethylenebis(stearamide)".)
    let older = OLDER_CHAINS.into_iter().filter(|_| !crate::smallacids::off());
    for word in ["hydrazinediylidene", BETWEEN_TWO].into_iter().chain(older) {
        let Some(after) = rest.strip_prefix(word) else { continue };
        for (mult, k) in [("bis", 2), ("di", 2)] {
            let Some(unit_text) = after.strip_prefix(mult).filter(|u| !u.is_empty()) else { continue };
            let Some(unit_text) = unit_of(unit_text) else { continue };
            // (The chain of a group with two hetero atoms, "ethylenedioxy", is in marks.)
            if mult == "di" && ["oxy", "thio", "imino", "amino", "nitrilo"].iter().any(|w| unit_text.starts_with(w)) && !unit_text.starts_with("thiourea") && !crate::smallacids::off() {
                continue;
            }
            let Some(owned) = fronted(unit_text, k, front) else { continue };
            let unit_text = owned.as_str();
            if let Some(smi) = build_on_centre(word, k, unit_text, locant) {
                return Some(smi);
            }
        }
    }
    // "4,4′-oxalyldibenzoic acid", "1,1′-butanedioyldi(piperidine-4-carboxylic acid)": the acyl
    // group of an acid with several acid groups, one word without marks.
    let word = rest.chars().take_while(char::is_ascii_lowercase).count();
    for (at, _) in rest[..word].match_indices("yl") {
        let (central, after) = rest.split_at(at + 2);
        for (mult, k) in COUNTS {
            let Some(unit_text) = after.strip_prefix(mult).filter(|u| !u.is_empty() && acid_of_acyl(central, k).is_some()) else { continue };
            if mult.ends_with('s') && !unit_text.starts_with(['(', '[', '{']) {
                continue;
            }
            let Some(unit_text) = unit_of(unit_text) else { continue };
            let Some(owned) = fronted(unit_text, k, front) else { continue };
            if let Some(smi) = build_on_centre(central, k, &owned, locant) {
                return Some(smi);
            }
        }
    }
    // "4,4′-phosphonoyldibenzoic acid": a centre of one atom with its double bond.
    for (word, ..) in CENTRE_ATOMS.iter().filter(|w| !w.0.ends_with("diyl") && !crate::smallacids::off()) {
        let Some(after) = rest.strip_prefix(word) else { continue };
        for (mult, k) in [("tris", 3), ("tri", 3), ("bis", 2), ("di", 2)] {
            let Some(unit_text) = after.strip_prefix(mult).filter(|u| !u.is_empty()) else { continue };
            let Some(unit_text) = unit_of(unit_text) else { continue };
            let Some(owned) = fronted(unit_text, k, front) else { continue };
            if let Some(smi) = build_on_centre(word, k, &owned, locant) {
                return Some(smi);
            }
        }
    }
    for (word, smiles, sites) in CENTRES {
        let Some(after) = rest.strip_prefix(word) else { continue };
        for (mult, k) in [("tetrakis", 4), ("tetra", 4), ("tris", 3), ("tri", 3), ("bis", 2), ("di", 2)] {
            let Some(unit_text) = after.strip_prefix(mult) else { continue };
            if k != sites.len() || unit_text.is_empty() {
                continue;
            }
            // The unit's name may be in any kind of enclosing marks. ("2,2′-oxybis(ethane-2,1-diyl)
            // diacetate" has no unit: it is an ester of a diol.)
            let Some(unit_text) = unit_of(unit_text) else { continue };
            let Some(owned) = fronted(unit_text, k, front) else { continue };
            let unit_text = owned.as_str();
            let Some(locant) = unsaid_place(word, unit_text, locant) else { continue };
            if let Some(smi) = build(smiles, sites, unit_text, locant) {
                return Some(smi);
            }
        }
    }
    None
}

/// The structure of a unit's name. A unit whose places, but for the one the centre takes, all
/// carry the same halogen is named without locants ("pentafluorodisilane", P-14.3.4.5): it is
/// read as the fully substituted parent with one halogen taken off, where the marked name
/// gives back this very text.
fn unit_structure(unit_text: &str, locant: Option<&str>) -> Option<Doc> {
    let mults = crate::rules::MULT;
    for k in (2..mults.len().saturating_sub(1)).rev() {
        let Some(rest) = unit_text.strip_prefix(mults[k]).filter(|_| !mults[k].is_empty()) else { continue };
        let Some((word, el)) = [("fluoro", 9u8), ("chloro", 17), ("bromo", 35), ("iodo", 53)].into_iter().find(|(w, _)| rest.starts_with(w)) else { continue };
        let _ = word;
        if unit_text.contains(|c: char| c.is_ascii_digit()) {
            break;
        }
        let Some(full) = crate::names::name_to_structure(&format!("{}{}", mults[k + 1], rest)) else { break };
        for x in (0..full.atoms.len()).filter(|&x| full.atoms[x].el == el) {
            let keep: std::collections::BTreeSet<usize> = (0..full.atoms.len()).filter(|&i| i != x).collect();
            let cand = full.extract(&crate::doc::Selection { atoms: keep, ..Default::default() });
            let Some(open) = (0..cand.atoms.len()).find(|&a| cand.implicit_h(a) >= 1) else { continue };
            if marked_unit(&cand, open, None).is_some_and(|(loc, text, _)| text.eq_ignore_ascii_case(unit_text) && locant.is_none_or(|l| l.eq_ignore_ascii_case(&loc))) {
                return Some(cand);
            }
        }
        break;
    }
    // (A bare hydride of one atom, whichever the reader knows by itself.)
    let bare = [("silane", "[SiH4]"), ("germane", "[GeH4]"), ("stannane", "[SnH4]"), ("plumbane", "[PbH4]"), ("phosphane", "P"), ("arsane", "[AsH3]"), ("stibane", "[SbH3]"), ("bismuthane", "[BiH3]")];
    if let Some(&(_, smi)) = bare.iter().find(|b| b.0.eq_ignore_ascii_case(unit_text)) {
        return crate::formats::parse_smiles(smi).ok();
    }
    crate::names::name_to_structure(unit_text)
}

/// Builds a compound whose centre is named as a polyvalent prefix: "benzene-1,3,5-triyl" with
/// three units on it. The atoms the units go on are those whose own marked name gives back
/// this very prefix, so the reader and the namer agree.
fn build_on_centre(central: &str, k: usize, unit_text: &str, locant: Option<&str>) -> Option<String> {
    // A configuration that is said to be unspecified is no part of the centre's structure.
    let plain = crate::iupac::without_unspecified(central);
    let central = plain.as_deref().unwrap_or(central);
    let locant = unsaid_place(central, unit_text, locant)?;
    // "…diylidene": the units are joined to the centre by double bonds.
    let single;
    let (central, unit_bond) = if central.eq_ignore_ascii_case("hydrazinediylidene") {
        ("hydrazine-1,2-diyl", 2)
    } else if central.eq_ignore_ascii_case(BETWEEN_TWO) {
        ("methylene", 2)
    } else if let Some(h) = central.strip_suffix("diylidene") {
        single = format!("{h}diyl");
        (single.as_str(), 2)
    } else {
        (central, 1)
    };
    let (unit, attach, mark) = read_unit(unit_text, locant)?;
    let first = assemble_on_centre(central, k, &unit, attach, unit_bond, false, mark.as_ref())?;
    // A configuration in the centre is that of the whole compound (P-93.6): where the units
    // rank otherwise than the markers the centre was read with, the other one is built.
    let stated: Vec<char> = central.strip_prefix('(').and_then(|r| r.split_once(")-")).map(|x| x.0.chars().filter(|c| matches!(c, 'E' | 'Z' | 'e' | 'z')).map(|c| c.to_ascii_uppercase()).collect()).unwrap_or_default();
    let centre_bonds = |x: &(Doc, usize, bool)| -> Vec<char> { crate::cip::descriptors(&x.0).bonds.iter().filter(|&(&(a, b), _)| a < x.1 && b < x.1).map(|(_, &c)| c).collect() };
    let (out, base, stereo) = match (first.2, &stated[..]) {
        (true, [want]) if centre_bonds(&first).len() == 1 && centre_bonds(&first)[0] != *want => match assemble_on_centre(central, k, &unit, attach, unit_bond, true, mark.as_ref()) {
            Some(second) if centre_bonds(&second) == vec![*want] => second,
            _ => first,
        },
        _ => first,
    };
    if let Some(m) = &mark {
        let n = unit.atoms.len();
        let ranges: Vec<(usize, usize)> = (0..k).map(|i| (base + i * n, base + (i + 1) * n)).collect();
        return finish_marked(&out, &ranges, m);
    }
    Some(write_joined(&out, &unit, attach, k, stereo))
}

/// The units put on the centre: the structure, how many atoms of it are the centre's, and
/// whether the centre came with a configuration.
fn assemble_on_centre(central: &str, k: usize, unit: &Doc, attach: usize, unit_bond: u8, other: bool, mark: Option<&UnitMark>) -> Option<(Doc, usize, bool)> {
    let (parent, places, sits) = match stereo_centre(central, k, other) {
        Some((d, p, s)) => (d, p, Some(s)),
        None => {
            let (d, p) = centre_from_prefix(central, k)?;
            (d, p, None)
        }
    };
    let mut out = parent;
    let base = out.atoms.len();
    for (i, &p) in places.iter().enumerate() {
        let off = out.atoms.len();
        // The unit goes where the name's configuration puts it.
        let shift = sits.as_ref().map(|s| s[i] - unit.atoms[attach].pos).unwrap_or_default();
        for a in &unit.atoms {
            let mut a = a.clone();
            a.pos += shift;
            out.atoms.push(a);
        }
        for b in &unit.bonds {
            let mut nb = b.clone();
            nb.a += off;
            nb.b += off;
            out.bonds.push(nb);
        }
        join_unit(&mut out, p, off, attach, unit_bond, mark, sits.is_none())?;
    }
    Some((out, base, sits.is_some()))
}

/// Every choice of `k` items, an item possibly chosen more than once (two units may sit on one
/// atom of the centre, as in "ethane-1,1,2-triyl").
fn combinations(items: &[usize], k: usize) -> Vec<Vec<usize>> {
    if k == 0 {
        return vec![Vec::new()];
    }
    let mut out = Vec::new();
    for (i, &x) in items.iter().enumerate() {
        for mut rest in combinations(&items[i..], k - 1) {
            let mut v = vec![x];
            v.append(&mut rest);
            out.push(v);
            if out.len() > 600 {
                return out;
            }
        }
    }
    out
}

/// Puts the units on the central group: each unit is read, numbered, and bonded to the centre
/// at the locant the name gives.
fn build(centre: &str, sites: &[usize], unit_text: &str, locant: Option<&str>) -> Option<String> {
    let (unit, attach, mark) = read_unit(unit_text, locant)?;
    if unit.fragments().len() != 1 {
        return None;
    }
    if free_places(&unit, attach) < 1 {
        return None;
    }
    let mut out = centre_doc(centre)?;
    let base = out.atoms.len();
    for (copy, &site) in sites.iter().enumerate() {
        let off = out.atoms.len();
        for a in &unit.atoms {
            out.atoms.push(a.clone());
        }
        for b in &unit.bonds {
            let mut nb = b.clone();
            nb.a += off;
            nb.b += off;
            out.bonds.push(nb);
        }
        let _ = copy;
        join_unit(&mut out, site, off, attach, 1, mark.as_ref(), true)?;
    }
    if let Some(m) = &mark {
        let n = unit.atoms.len();
        let ranges: Vec<(usize, usize)> = (0..sites.len()).map(|i| (base + i * n, base + (i + 1) * n)).collect();
        return finish_marked(&out, &ranges, m);
    }
    Some(write_joined(&out, &unit, attach, sites.len(), false))
}

// ===========================================================================
// Centres of more than two atoms (P-15.3.1.2.1): a ring or chain with the units
// on it, named as its polyvalent prefix — "(benzene-1,3,5-triyl)tris(silane)",
// "(propane-1,2-diyl)bis(trimethylsilane)", "4,4′,4″-(ethane-1,1,2-triyl)tribenzoic acid".
// ===========================================================================

/// The bonds whose removal splits the structure (bridges), by depth-first lowlink.
fn bridges(d: &Doc) -> Vec<usize> {
    let n = d.atoms.len();
    let adj = d.adjacency();
    let mut seen = vec![false; n];
    let mut tin = vec![0usize; n];
    let mut low = vec![0usize; n];
    let mut timer = 0usize;
    let mut out = Vec::new();
    for s in 0..n {
        if seen[s] {
            continue;
        }
        // (atom, bond it came in by, which neighbour to look at next)
        let mut stack: Vec<(usize, Option<usize>, usize)> = vec![(s, None, 0)];
        seen[s] = true;
        tin[s] = timer;
        low[s] = timer;
        timer += 1;
        while let Some(&mut (x, from, ref mut k)) = stack.last_mut() {
            if *k < adj[x].len() {
                let (y, b) = adj[x][*k];
                *k += 1;
                if Some(b) == from {
                    continue;
                }
                if seen[y] {
                    low[x] = low[x].min(tin[y]);
                } else {
                    seen[y] = true;
                    tin[y] = timer;
                    low[y] = timer;
                    timer += 1;
                    stack.push((y, Some(b), 0));
                }
            } else {
                stack.pop();
                if let (Some(b), Some(&mut (p, _, _))) = (from, stack.last_mut()) {
                    low[p] = low[p].min(low[x]);
                    if low[x] > tin[p] {
                        out.push(b);
                    }
                }
            }
        }
    }
    out
}

/// The atoms on one side of a bridge: those reached from `start` without crossing bond `b`.
fn side(d: &Doc, adj: &[Vec<(usize, usize)>], b: usize, start: usize) -> Vec<usize> {
    let mut seen = vec![false; d.atoms.len()];
    let mut st = vec![start];
    seen[start] = true;
    let mut out = Vec::new();
    while let Some(x) = st.pop() {
        out.push(x);
        for (y, bond) in adj[x].iter().copied() {
            if bond != b && !seen[y] {
                seen[y] = true;
                st.push(y);
            }
        }
    }
    out.sort();
    out
}

/// Every way identical units hang on a centre of any size: the units' atoms, the atom of each
/// that carries the centre, and the centre's own atoms.
fn split_at_bridges(d: &Doc) -> Vec<(Vec<Vec<usize>>, Vec<usize>, Vec<usize>)> {
    let n = d.atoms.len();
    let mut by_shape: std::collections::HashMap<String, Vec<(Vec<usize>, usize)>> = std::collections::HashMap::new();
    let adj = d.adjacency();
    let in_ring: HashSet<usize> = crate::chem::sssr(d).into_iter().flatten().collect();
    let classes = atom_classes(d);
    for b in bridges(d) {
        let (p, q) = (d.bonds[b].a, d.bonds[b].b);
        // A unit is a whole parent hydride, so the bond to the centre must end one: it joins
        // unlike elements, or a ring (P-15.3.1.1). A cut in the middle of a chain would leave
        // a parent that carries on into the centre.
        if d.atoms[p].el == d.atoms[q].el && !in_ring.contains(&p) && !in_ring.contains(&q) {
            continue;
        }
        for (start, attach) in [(p, p), (q, q)] {
            let part = side(d, adj.as_slice(), b, start);
            if part.is_empty() || part.len() > n - 2 {
                continue;
            }
            // (One atom by itself is a unit where it is a hydride other than of carbon, nitrogen,
            // oxygen, sulfur or a halogen, which are groups or suffixes.)
            if part.len() == 1 && !crate::smallacids::off() && d.atoms[start].charge == 0 && d.atoms[start].radical == 0 && matches!(d.atoms[start].el, 6 | 7 | 8 | 9 | 16 | 17 | 34 | 35 | 52 | 53) {
                continue;
            }
            let (f, chg) = crate::chem::atoms_formula(d, &part);
            by_shape.entry(format!("{f:?}|{chg}|{}", part.len())).or_default().push((part, attach));
        }
    }
    let mut found: Vec<(Vec<Vec<usize>>, Vec<usize>, Vec<usize>)> = Vec::new();
    for group in by_shape.values() {
        if group.len() < 2 {
            continue;
        }
        // Units that do not overlap: the biggest set of them, up to six.
        let mut every: Vec<&(Vec<usize>, usize)> = Vec::new();
        for cand in group {
            if every.iter().all(|c| c.0.iter().all(|a| !cand.0.contains(a))) {
                every.push(cand);
            }
        }
        // The sets to try: all of them; where they do not all stand alike in the structure,
        // those that do (the three phenyl groups of one trityl group among others, P-51.3.2.1);
        // and, should the centre of a set have no name, fewer of the set, the others being
        // substituents of the centre ("1,1′-(2,2-dibenzylpropane-1,3-diyl)dibenzene").
        let mut sets: Vec<Vec<&(Vec<usize>, usize)>> = Vec::new();
        if (2..=most_units()).contains(&every.len()) {
            sets.push(every.clone());
        }
        let mut alike: Vec<(u64, Vec<&(Vec<usize>, usize)>)> = Vec::new();
        for &cand in &every {
            match alike.iter_mut().find(|a| a.0 == classes[cand.1]) {
                Some(a) => a.1.push(cand),
                None => alike.push((classes[cand.1], vec![cand])),
            }
        }
        if alike.len() > 1 {
            sets.extend(alike.into_iter().map(|a| a.1).filter(|v| (2..=most_units()).contains(&v.len())));
        }
        // (Of the ways to take fewer, one of each kind, told apart by where the units stand and
        // how far they are from one another: which of three phenyl groups the centre can join
        // does not depend on the order they were drawn in.)
        for i in 0..sets.len() {
            for j in (2..sets[i].len()).rev() {
                let mut kinds: Vec<(Vec<u64>, Vec<usize>)> = Vec::new();
                let picks = combinations(&(0..sets[i].len()).collect::<Vec<_>>(), j);
                for pick in picks.into_iter().filter(|p| p.windows(2).all(|w| w[0] < w[1])) {
                    let fewer: Vec<&(Vec<usize>, usize)> = pick.iter().map(|&k| sets[i][k]).collect();
                    let mut stand: Vec<u64> = fewer.iter().map(|c| classes[c.1]).collect();
                    stand.sort_unstable();
                    let mut apart: Vec<usize> = Vec::new();
                    for (k, c) in fewer.iter().enumerate() {
                        let far = steps_from(&adj, c.1);
                        apart.extend(fewer[k + 1..].iter().map(|e| far[e.1]));
                    }
                    apart.sort_unstable();
                    if !kinds.contains(&(stand.clone(), apart.clone())) {
                        kinds.push((stand, apart));
                        sets.push(fewer);
                    }
                }
            }
        }
        for chosen in sets {
        let used: HashSet<usize> = chosen.iter().flat_map(|c| c.0.iter().copied()).collect();
        let centre: Vec<usize> = (0..n).filter(|a| !used.contains(a)).collect();
        if centre.is_empty() {
            continue;
        }
        // The centre must hang together.
        let mut seen: HashSet<usize> = HashSet::new();
        let mut st = vec![centre[0]];
        seen.insert(centre[0]);
        while let Some(x) = st.pop() {
            for y in d.neighbors(x) {
                if centre.contains(&y) && seen.insert(y) {
                    st.push(y);
                }
            }
        }
        if seen.len() != centre.len() {
            continue;
        }
        // Each unit is joined to the centre by one bond.
        if chosen.iter().any(|c| c.0.iter().map(|&a| d.neighbors(a).into_iter().filter(|y| centre.contains(y)).count()).sum::<usize>() != 1) {
            continue;
        }
        let parts: Vec<Vec<usize>> = chosen.iter().map(|c| c.0.clone()).collect();
        let nb: Vec<usize> = chosen.iter().map(|c| c.1).collect();
        if !found.iter().any(|f| f.1 == nb) {
            found.push((parts, nb, centre));
        }
        }
    }
    // The senior parent has the most skeletal atoms (P-44.1), so the biggest units come first;
    // a split whose units are no parent at all falls through to the next.
    found.sort_by_key(|(p, _, _)| (std::cmp::Reverse(p.len()), std::cmp::Reverse(p[0].len())));
    found.truncate(24);
    found
}

/// How many bonds each atom is away from this one.
fn steps_from(adj: &[Vec<(usize, usize)>], from: usize) -> Vec<usize> {
    let mut far = vec![usize::MAX; adj.len()];
    far[from] = 0;
    let mut queue = std::collections::VecDeque::from([from]);
    while let Some(a) = queue.pop_front() {
        for &(b, _) in &adj[a] {
            if far[b] == usize::MAX {
                far[b] = far[a] + 1;
                queue.push_back(b);
            }
        }
    }
    far
}

/// A number for each atom that is the same for atoms that stand alike in the structure: the
/// atom's own kind, refined by its neighbours' numbers round after round. (Ring bonds count
/// without their order, so that the two ways of drawing a benzene ring say the same.)
pub(crate) fn atom_classes(d: &Doc) -> Vec<u64> {
    use std::hash::{Hash, Hasher};
    let n = d.atoms.len();
    let adj = d.adjacency();
    let in_ring: HashSet<usize> = crate::chem::sssr(d).into_iter().flatten().collect();
    let mut class: Vec<u64> = (0..n)
        .map(|i| {
            let a = &d.atoms[i];
            let mut h = std::collections::hash_map::DefaultHasher::new();
            (a.el, a.charge, a.isotope, adj[i].len(), d.implicit_h(i), in_ring.contains(&i)).hash(&mut h);
            h.finish()
        })
        .collect();
    for _ in 0..n.min(32) {
        class = (0..n)
            .map(|i| {
                let mut around: Vec<(u8, u64)> = adj[i].iter().map(|&(y, b)| (if in_ring.contains(&i) && in_ring.contains(&y) { 0 } else { d.bonds[b].order }, class[y])).collect();
                around.sort();
                let mut h = std::collections::hash_map::DefaultHasher::new();
                (class[i], around).hash(&mut h);
                h.finish()
            })
            .collect();
    }
    class
}

/// The polyvalent prefix of a centre of more than two atoms: "benzene-1,3,5-triyl". The centre
/// is named with a marker on every atom that carries a unit, and the markers' locants become
/// the free valences (P-15.3.1.2.2.4: they are as low as the numbering allows).
fn centre_prefix(d: &Doc, centre: &[usize], attach: &[usize]) -> Option<String> {
    centre_prefix_at(d, centre, attach, None)
}

/// As `centre_prefix`, with the place each unit sat given, so that the geometry of a double
/// bond in the centre survives into the name ("(1Z)-ethene-1,2-diyl").
fn centre_prefix_at(d: &Doc, centre: &[usize], attach: &[usize], pos: Option<&[egui::Pos2]>) -> Option<String> {
    let word = acyl_centre(d, centre, attach).or_else(|| centre_word_at(d, centre, attach, pos))?;
    // (With every place taken the numbers say nothing: "benzenehexayl", P-14.3.4.)
    Some(if word == ALL_OF_BENZENE { "benzenehexayl".to_string() } else { word })
}

/// The acyl group of an acid with two or more acid groups as the middle one: "oxalyl",
/// "propanedioyl", "benzene-1,4-dicarbonyl" (P-65.1.7.2.1, P-65.1.7.4). The acid gives its name.
fn acyl_centre(d: &Doc, centre: &[usize], attach: &[usize]) -> Option<String> {
    let k = attach.len();
    if crate::smallacids::off() || !(2..=4).contains(&k) || centre.len() < 2 * k {
        return None;
    }
    let acyl = |&a: &usize| {
        let nb: Vec<usize> = d.neighbors(a).into_iter().filter(|x| centre.contains(x)).collect();
        let oxo = |o: usize| d.atoms[o].el == 8 && d.atoms[o].charge == 0 && d.find_bond(a, o).is_some_and(|b| d.bonds[b].order == 2);
        // ("benzene-1,4-disulfonyl", between acids.)
        if d.atoms[a].el == 16 && OF_ACIDS.with(|o| o.get()) {
            return d.atoms[a].charge == 0 && nb.len() == 3 && attach.iter().filter(|&&b| b == a).count() == 1 && nb.iter().filter(|&&o| oxo(o)).count() == 2 && nb.iter().filter(|&&o| d.atoms[o].el == 6).count() == 1;
        }
        d.atoms[a].el == 6 && d.atoms[a].charge == 0 && nb.len() == 2 && attach.iter().filter(|&&b| b == a).count() == 1 && nb.iter().filter(|&&o| oxo(o)).count() == 1 && nb.iter().filter(|&&o| d.atoms[o].el == 6).count() == 1
    };
    if !attach.iter().all(acyl) {
        return None;
    }
    let mut acid = d.extract(&crate::doc::Selection { atoms: centre.iter().copied().collect(), ..Default::default() });
    for a in attach {
        let p = centre.iter().position(|c| c == a)?;
        let o = acid.add_atom(acid.atoms[p].pos, 8);
        acid.add_bond(p, o, 1, Default::default())?;
    }
    let name = without(|| if crate::iupac::has_letters(d, centre) { crate::iupac::name_part(d, &acid, centre) } else { crate::iupac::structure_to_name(&acid) })?;
    let mult = crate::rules::MULT.get(k).copied()?;
    if name == "oxalic acid" {
        return Some("oxalyl".to_string());
    }
    // (A group that is no part of the acid's own chain or ring has its words in front.)
    let word = |end: &str, new: &str| name.strip_suffix(&format!("{mult}{end}")).filter(|h| !h.is_empty()).map(|h| format!("{h}{mult}{new}"));
    word("oic acid", "oyl").or_else(|| word("carboxylic acid", "carbonyl")).or_else(|| word("sulfonic acid", "sulfonyl"))
}

/// The acid whose acyl group a middle group is: "oxalyl" → "oxalic acid", "butanedioyl" →
/// "butanedioic acid"; the usual names too.
fn acid_of_acyl(central: &str, k: usize) -> Option<String> {
    const USUAL: [(&str, &str); 16] = [
        ("oxalyl", "oxalic acid"),
        ("ethanedioyl", "oxalic acid"),
        ("malonyl", "propanedioic acid"),
        ("succinyl", "butanedioic acid"),
        ("glutaryl", "pentanedioic acid"),
        ("adipoyl", "hexanedioic acid"),
        ("pimeloyl", "heptanedioic acid"),
        ("suberoyl", "octanedioic acid"),
        ("azelaoyl", "nonanedioic acid"),
        ("sebacoyl", "decanedioic acid"),
        ("fumaroyl", "(2e)-but-2-enedioic acid"),
        ("maleoyl", "(2z)-but-2-enedioic acid"),
        ("phthaloyl", "benzene-1,2-dicarboxylic acid"),
        ("isophthaloyl", "benzene-1,3-dicarboxylic acid"),
        ("terephthaloyl", "benzene-1,4-dicarboxylic acid"),
        ("trimesoyl", "benzene-1,3,5-tricarboxylic acid"),
    ];
    let mult = crate::rules::MULT.get(k).copied().filter(|_| k > 1 && !crate::smallacids::off())?;
    if let Some(u) = USUAL.iter().find(|u| u.0 == central) {
        return Some(u.1.to_string());
    }
    // ("1,4-phenylenedicarbonyl")
    if let Some(ring) = central.strip_suffix(&format!("{mult}carbonyl")).and_then(phenylene_as_benzene) {
        return Some(format!("{}-{mult}carboxylic acid", ring.strip_suffix("-diyl")?));
    }
    let of = |end: &str, new: &str| central.strip_suffix(&format!("{mult}{end}")).filter(|h| !h.is_empty()).map(|h| format!("{h}{mult}{new}"));
    of("oyl", "oic acid").or_else(|| of("carbonyl", "carboxylic acid")).or_else(|| of("sulfonyl", "sulfonic acid"))
}

/// Whether the acyl group has groups of its own: "methylpropanedioyl".
pub(crate) fn acyl_with_groups(central: &str) -> bool {
    let chain = |h: &str| crate::rules::STEMS.iter().any(|s| !s.is_empty() && h.strip_suffix("ane").is_some_and(|x| x == *s));
    ["dioyl", "trioyl", "tetraoyl"].iter().find_map(|e| central.strip_suffix(e)).is_some_and(|h| !chain(h))
}

/// The structure of such a group, with the places of its free valences.
fn acyl_from_prefix(central: &str, k: usize) -> Option<(Doc, Vec<usize>)> {
    let mut doc = crate::names::name_to_structure(&acid_of_acyl(central, k)?)?;
    let single = |d: &Doc, a: usize, b: usize| d.find_bond(a, b).is_some_and(|x| d.bonds[x].order == 1);
    let acid = |d: &Doc, o: usize| {
        let [c] = d.neighbors(o)[..] else { return None };
        let acyl = d.atoms[o].el == 8 && d.atoms[o].charge == 0 && matches!(d.atoms[c].el, 6 | 16) && single(d, o, c) && d.neighbors(c).iter().any(|&x| x != o && d.atoms[x].el == 8 && !single(d, c, x));
        acyl.then_some(c)
    };
    let ends: Vec<(usize, usize)> = (0..doc.atoms.len()).filter_map(|o| acid(&doc, o).map(|c| (o, c))).collect();
    if ends.len() != k || doc.fragments().len() != 1 {
        return None;
    }
    let gone: HashSet<usize> = ends.iter().map(|e| e.0).collect();
    let places = ends.iter().map(|&(_, c)| c - gone.iter().filter(|&&o| o < c).count()).collect();
    ends.iter().for_each(|&(_, c)| doc.atoms[c].hydrogens = None);
    doc.remove_atoms(&gone);
    Some((doc, places))
}

fn centre_word_at(d: &Doc, centre: &[usize], attach: &[usize], pos: Option<&[egui::Pos2]>) -> Option<String> {
    held_ring_prefix(d, centre, attach, pos)
        .or_else(|| marked_centre_prefix(d, centre, attach, pos, false))
        .or_else(|| substituted_carbon_centre(d, centre, attach))
        // A centre whose senior ring or chain is not the one the units hang on is still the
        // group of that one, the rest being its substituents (P-29.2):
        // "(1E)-1-(4-chlorophenyl)ethene-1,2-diyl", "2,2-dibenzylpropane-1,3-diyl".
        .or_else(|| marked_centre_prefix(d, centre, attach, pos, true))
}

thread_local! {
    /// Set while the reader looks for a prefix in the older spelling, with all the hydrogen of a
    /// ring in front: "1,2,3,4-tetrahydroquinoxaline-1,4-diyl".
    static HYDRO_IN_FRONT: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Whether a free valence at this atom of a ring takes the place of a double bond: a nitrogen or
/// boron atom and a fusion carbon have no hydrogen atom to give for it in the mancude ring, nor
/// has any ring atom two (P-31.1.4.3.4).
pub(crate) fn valence_needs_hydrogen(d: &Doc, a: usize, valences: usize) -> bool {
    let rings = crate::chem::sssr(d);
    let ring_bonds = d.neighbors(a).into_iter().filter(|&b| rings.iter().any(|r| r.contains(&a) && r.contains(&b))).count();
    match d.atoms[a].el {
        _ if ring_bonds < 2 || d.atoms[a].charge != 0 => false,
        5 | 7 | 15 | 33 | 51 | 83 => ring_bonds == 2,
        6 | 14 | 32 | 50 | 82 => ring_bonds == 3 || valences > 1,
        _ => false,
    }
}

/// The group of a ring system with such free valences. A carboxy group on each place has the
/// hydrogen said as it goes with a suffix: "2,3-dihydropyrazine-1,4-diyl",
/// "1,3-dihydro-2H-indene-2,2-diyl", "3,4-dihydroquinoline-1,6(2H)-diyl" (P-32.2.3, P-58.2.3).
fn held_ring_prefix(d: &Doc, centre: &[usize], attach: &[usize], pos: Option<&[egui::Pos2]>) -> Option<String> {
    let k = attach.len();
    let ending = ENDINGS.get(k).filter(|_| k > 1)?;
    let valences = |a: usize| attach.iter().filter(|&&b| b == a).count();
    if HYDRO_IN_FRONT.with(|h| h.get()) || !attach.iter().any(|&a| valence_needs_hydrogen(d, a, valences(a))) {
        return None;
    }
    let sel = crate::doc::Selection { atoms: centre.iter().copied().collect(), ..Default::default() };
    let core = d.extract(&sel);
    let mut marked = core.clone();
    let joint = JOINT.with(|j| j.get());
    for (i, a) in attach.iter().enumerate() {
        let p = centre.iter().position(|c| c == a)?;
        if free_places(&marked, p) < 1 {
            return None;
        }
        let at = pos.and_then(|v| v.get(i).copied()).unwrap_or(core.atoms[p].pos);
        let c = marked.add_atom(at, 6);
        let (o, h) = (marked.add_atom(at, 8), marked.add_atom(at, 8));
        marked.add_bond(p, c, 1, joint)?;
        marked.add_bond(c, o, 2, Default::default())?;
        marked.add_bond(c, h, 1, Default::default())?;
    }
    let name = without(|| if crate::iupac::has_letters(d, centre) { crate::iupac::name_part(d, &marked, centre) } else { crate::iupac::structure_to_name(&marked) })?;
    let head = name.strip_suffix("carboxylic acid")?.strip_suffix(crate::rules::MULT.get(k).copied()?)?.strip_suffix('-')?;
    let (parent, locants) = head.rsplit_once('-')?;
    let cited = locants.split_once('(').map_or(locants, |x| x.0);
    (cited.split(',').count() == k && cited.chars().all(|c| c.is_ascii_alphanumeric() || c == ',' || "′″‴".contains(c))).then(|| format!("{parent}-{locants}-{ending}"))
}

/// The group of a polyol with a free valence on each of `sites`, one ring or chain that holds
/// them all: "2-hydroxypropane-1,3-diyl", "4-chloro-1,2-phenylene" (P-65.6.3.3.3.1).
pub(crate) fn ester_centre(d: &Doc, centre: &[usize], sites: &[usize], pos: &[egui::Pos2]) -> Option<String> {
    if let [c] = centre[..] {
        return central_word(d.atoms[c].el, sites.len());
    }
    // ("tetraethyl carbonylbis(phosphonate)")
    if let Some(w) = table_centre(d, centre, sites).filter(|w| w.starts_with("carbono") || w == "carbonyl").filter(|_| !crate::smallacids::off()) {
        return Some(w);
    }
    let before = OF_ACIDS.with(|o| o.replace(true));
    let name = centre_prefix_at(d, centre, sites, Some(pos));
    OF_ACIDS.with(|o| o.set(before));
    name
}

thread_local! {
    /// Set while the group that carries acids or their esters is named.
    static OF_ACIDS: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Such a group made of like parts: "oxydi(ethane-2,1-diyl)", "1,2-phenylenedi(propane-3,1-diyl)"
/// (P-15.3.0, P-51.3.1). The longest parts come first.
pub(crate) fn ester_centres_of_parts(d: &Doc, centre: &[usize], sites: &[usize]) -> Vec<String> {
    let mut out: Vec<String> = Vec::new();
    let before = OF_ACIDS.with(|o| o.replace(!crate::smallacids::off()));
    for arm in (1..=(centre.len().saturating_sub(1) / sites.len().max(1)).min(16)).rev() {
        out.extend(composite_prefix(d, centre, sites, arm, 0));
    }
    out.extend(ring_arm_prefixes(d, centre, sites));
    OF_ACIDS.with(|o| o.set(before));
    out
}

/// One carbon atom that carries every unit and groups of its own: "phenylmethylene",
/// "bis(4-carboxyphenyl)methylene", "(ethylsulfanyl)methanetriyl" (P-45.1.2, P-45.2.2). A
/// carbon chain on it makes a longer chain, which the marked centre names ("ethane-1,1-diyl").
fn substituted_carbon_centre(d: &Doc, centre: &[usize], attach: &[usize]) -> Option<String> {
    let c = *attach.first()?;
    let k = attach.len();
    if !(2..=3).contains(&k) || attach.iter().any(|&a| a != c) {
        return None;
    }
    let at = &d.atoms[c];
    // (A diazo group is the one with a double bond here: "diazomethylene".)
    let diazo = |y: usize| d.atoms[y].el == 7 && d.atoms[y].charge == 1 && in_uncharged_group(d, y) && !crate::smallacids::off();
    if at.el != 6 || at.charge != 0 || at.isotope != 0 || at.radical != 0 || d.bonds.iter().any(|b| (b.a == c || b.b == c) && b.order != 1 && !(b.order == 2 && diazo(if b.a == c { b.b } else { b.a }))) {
        return None;
    }
    let rings: HashSet<usize> = crate::chem::sssr(d).into_iter().flatten().collect();
    if rings.contains(&c) {
        return None;
    }
    let roots: Vec<usize> = d.neighbors(c).into_iter().filter(|y| centre.contains(y)).collect();
    if roots.is_empty() || roots.len() + k > 4 || d.neighbors(c).len() != roots.len() + k {
        return None;
    }
    if roots.iter().any(|&r| d.atoms[r].el == 6 && !rings.contains(&r)) {
        return None;
    }
    // A group a suffix would name is no substituent of a centre this small ("diphenylmethanol"),
    // unless the units are acids or esters: "(hydroxymethylene)bis(phosphonate)".
    if !OF_ACIDS.with(|o| o.get()) && centre.len() <= 2 && crate::iupac::principal_group_atoms(d).iter().any(|a| centre.contains(a)) {
        return None;
    }
    let of = |r: usize| if d.find_bond(c, r).is_some_and(|b| d.bonds[b].order == 2) { Some("diazo".to_string()) } else { crate::iupac::branch_prefix_in_marks(d, c, r) };
    let names: Vec<String> = roots.iter().map(|&r| of(r)).collect::<Option<_>>()?;
    if names.iter().any(|n| n.is_empty() || n.contains(' ')) {
        return None;
    }
    let word = if k == 2 { "methylene" } else { "methanetriyl" };
    Some(format!("{}{}{word}", crate::iupac::mononuclear_prefix(&names), crate::iupac::aside_nuclide(d, c)))
}

/// The centre named with a marker on each place a unit hangs; with `held`, the parent is the
/// chain or ring that carries all those places.
fn marked_centre_prefix(d: &Doc, centre: &[usize], attach: &[usize], pos: Option<&[egui::Pos2]>, held: bool) -> Option<String> {
    let sel = crate::doc::Selection { atoms: centre.iter().copied().collect(), ..Default::default() };
    let mut core = d.extract(&sel);
    // (The configuration of an axis in the centre is added to the finished name, `with_axis`.)
    for (run, _) in crate::cip::descriptors(d).axes {
        for end in [run[0], run[run.len() - 1]] {
            if let Some(e) = centre.iter().position(|&x| x == end) {
                core.bonds.iter_mut().filter(|b| b.a == e && b.order == 1).for_each(|b| b.stereo = Default::default());
            }
        }
    }
    let places: Vec<usize> = attach.iter().map(|a| centre.iter().position(|c| c == a)).collect::<Option<_>>()?;
    let k = places.len();
    let ending = *ENDINGS.get(k)?;
    // An atom with more bonds than its element has as a rule keeps them, the units' as
    // hydrogen: the phosphorus atoms of "1,3,5,2λ⁵,4λ⁵,6λ⁵-triazatriphosphinine-2,2-diyl".
    if !crate::smallacids::off() {
        for (&a, &p) in attach.iter().zip(&places) {
            let usual = match d.atoms[a].el {
                15 | 33 | 51 | 83 => 3,
                16 | 34 | 52 => 2,
                _ => continue,
            };
            if d.atoms[a].charge == 0 && d.bond_order_sum(a) + d.implicit_h(a) > usual {
                let units: i32 = attach.iter().filter(|&&b| b == a).count() as i32;
                core.atoms[p].hydrogens = Some((d.implicit_h(a) + units) as u8);
            }
        }
    }
    // (The letters of the centre's own stereocentres and double bonds are those of the whole
    // compound, which the marked centre does not have: the units rank otherwise than the markers
    // do.)
    let configured = crate::iupac::has_letters(d, centre);
    let name_of = |x: &Doc| if configured { crate::iupac::name_part(d, x, centre) } else { crate::iupac::structure_to_name(x) };
    if let Some(word) = assembly_centre(&core, &places, ending, &name_of) {
        return Some(word);
    }
    for marker in ["azido", "bromo", "chloro", "fluoro", "iodo", "methyl"] {
        if matches!(marker, "bromo" | "chloro" | "fluoro" | "iodo") && core.atoms.iter().any(|a| a.el == element_of(marker)) {
            continue;
        }
        let mut marked = core.clone();
        let mut ok = true;
        for (i, &p) in places.iter().enumerate() {
            let first_new = marked.atoms.len();
            match mark_at(&mut marked, p, marker, pos.and_then(|v| v.get(i).copied())) {
                Some(()) => keep_wavy(d, centre, attach[i], &mut marked, p, first_new),
                None => {
                    ok = false;
                    break;
                }
            }
        }
        if !ok {
            continue;
        }
        // (Without multiplicative names: the centre's prefix is cut out of a substitutive one.)
        // (The places are on carbon atoms: the parent is a carbon one, whatever silyl or boranyl
        // groups it has.)
        let on_carbon = places.iter().all(|&p| core.atoms[p].el == 6) && core.atoms.iter().any(|a| matches!(a.el, 14 | 32 | 50 | 82 | 5 | 15 | 33 | 51 | 83));
        let named = || crate::iupac::with_unit_locants(|| name_of(&marked));
        let naming = || without(|| if on_carbon { crate::iupac::on_carbon_parent(named) } else { named() });
        // (A central group is a prefix, and every group of its own is a prefix on it:
        // "1-hydroxyethane-1,1-diyl", "3-(dicyanomethylidene)cycloprop-1-ene-1,2-diyl".)
        // (Where the centre has a group that would be a suffix, the free valences take the
        // lowest locants before it, as in any substituent group: "4-hydroxy-1,3-phenylene",
        // P-31.1.4.3.4.)
        let sites_first = held || crate::iupac::has_principal_group(&core);
        let named = crate::iupac::with_no_suffix(|| if sites_first { crate::iupac::with_parent_sites(&places, marked.atoms.len(), || if held { naming() } else { crate::iupac::with_low_sites(&places, naming) }) } else { naming() });
        let named = if named.is_none() && sites_first && !held { crate::iupac::with_no_suffix(naming) } else { named };
        let Some(name) = named else { continue };
        // (A name of two words, "3,5-dibromophenyl nitrite", has no prefix in it.)
        if name.contains(' ') && !crate::smallacids::off() {
            continue;
        }
        // "1,3,5-triazidobenzene": the locants, the multiplier, the marker, then the parent.
        let word = format!("{}{}", crate::rules::MULT.get(k).copied().unwrap_or(""), marker);
        let Some(at) = name.find(&word) else { continue };
        let head = &name[..at];
        let tail = name[at + word.len()..].trim_start_matches('-');
        let trimmed = head.trim_end_matches('-');
        let (keep, locants) = match trimmed.rfind('-') {
            Some(j) => (&trimmed[..j + 1], trimmed[j + 1..].to_string()),
            None => ("", trimmed.to_string()),
        };
        // One silicon, germanium, tin or lead atom that carries all the units needs no
        // locants: "ethenyl(methyl)silanediyl".
        let one_atom = k >= 2 && places.iter().all(|&p| p == places[0]) && matches!(core.atoms[places[0]].el, 14 | 32 | 50 | 82) && core.atoms.iter().filter(|a| a.el == core.atoms[places[0]].el).count() == 1;
        if one_atom && head.is_empty() && !tail.contains(|c: char| c.is_ascii_digit()) {
            let stem = tail;
            // The first group needs no marks of its own: "ethenyl(methyl)", not "(ethenyl)(methyl)".
            let stem = match stem.strip_prefix('(').and_then(|r| r.split_once(')')) {
                Some((first, rest)) if !first.contains(['(', '[']) => format!("{first}{rest}"),
                _ => stem.to_string(),
            };
            // "dimethylsilanediyl": one kind of group needs no marks either.
            let bare: String = stem.chars().filter(|c| !matches!(c, '(' | ')')).collect();
            // (But "di(dodecyl)silanediyl", whose groups' name starts with a numerical term.)
            let counted = ["di(", "tri(", "tetra("].iter().find_map(|m| stem.strip_prefix(m)).and_then(|r| r.split_once(')'));
            let stem = if stem.matches('(').count() == 1 && counted.is_some_and(|(g, _)| !crate::iupac::numeral_word(g)) && crate::names::name_to_structure(&bare).is_some() { bare } else { stem };
            return Some(format!("{stem}{ending}"));
        }
        // A ring assembly by itself, "1,1′-biphenyl": its locants may be primed, and its name
        // goes in square brackets, "[1,1′-biphenyl]-4,4′-diyl" (P-29.3.5).
        let assembly = keep.is_empty()
            && tail.split_once('-').is_some_and(|(locs, rest)| {
                locs.contains('′') && locs.chars().all(|c| c.is_ascii_digit() || ",:′″‴".contains(c)) && ["bi", "ter", "quater"].iter().any(|w| rest.starts_with(w)) && !rest.contains(' ')
                    // ("5,5′-bis(dimethylamino)-…" are groups.)
                    && (crate::smallacids::off() || !["bis(", "bis[", "bis{"].iter().any(|w| rest.starts_with(w)))
            });
        // (With a group on it that would be a suffix elsewhere: "6,6′-dihydroxy[1,1′-biphenyl]-
        // 3,3′-diyl"; its other groups `assembly_centre` has seen to.)
        let with_groups = if assembly || !crate::iupac::has_principal_group(&core) { None } else { substituted_assembly(&format!("{keep}{tail}")) };
        if locants.split(',').count() != k || !locants.chars().all(|c| c.is_ascii_digit() || c == ',' || ((assembly || with_groups.is_some()) && "′″‴".contains(c))) {
            continue;
        }
        if assembly {
            return Some(format!("[{tail}]-{locants}-{ending}"));
        }
        if let Some((groups, parent)) = &with_groups {
            return Some(format!("{groups}[{parent}]-{locants}-{ending}"));
        }
        // (A descriptor in front keeps its hyphen: "(1E)-ethene-1,2-diyl".)
        let front = keep.trim_end_matches('-');
        // The configuration of a double bond in the centre is the one the whole structure has
        // there, with the units and not the markers on it (P-93.6): the one descriptor is
        // taken from the structure, and left out where the structure has none.
        let letter = |c: char| matches!(c, 'E' | 'Z');
        let pure = front.starts_with('(') && front.ends_with(')') && front[1..front.len() - 1].chars().all(|c| c.is_ascii_digit() || letter(c) || c == ',');
        let fixed: String;
        let front = if pure && !configured && front.chars().filter(|&c| letter(c)).count() == 1 {
            let own = core.atoms.len();
            let inner: Vec<(usize, usize)> = crate::cip::descriptors(&marked).bonds.keys().copied().filter(|&(a, b)| a < own && b < own).collect();
            match inner[..] {
                [(a, b)] => match crate::cip::descriptors(d).bond(centre[a], centre[b]) {
                    Some(l) => {
                        fixed = front.chars().map(|c| if letter(c) { l } else { c }).collect();
                        fixed.as_str()
                    }
                    None => "",
                },
                _ => front,
            }
        } else {
            front
        };
        // What stands in front: the configuration, then the groups cited before the marker. The
        // letters of stereocentres are known only where they are those of the whole compound.
        let (letters, groups) = {
            let whole = format!("{front}-");
            let (l, g) = crate::iupac::split_descriptors(&whole);
            (l.to_string(), g.trim_end_matches('-').to_string())
        };
        let bonds_only = letters.chars().all(|c| c.is_ascii_digit() || matches!(c, '(' | ')' | '-' | 'E' | 'Z' | ',' | '\u{39e}'));
        let even = groups.chars().try_fold(0i32, |n, c| {
            let n = n + i32::from(matches!(c, '(' | '[' | '{')) - i32::from(matches!(c, ')' | ']' | '}'));
            (n >= 0).then_some(n)
        }) == Some(0);
        if !(bonds_only || configured) || !groups.is_empty() && !(even && groups.ends_with(|c: char| c.is_ascii_lowercase() || matches!(c, ')' | ']' | '}'))) {
            continue;
        }
        // ("(1E)-ethene-1,2-diyl", "1-amino-2-oxoethane-1,2-diyl": a hyphen after a configuration
        // and before a locant.)
        let joined = groups.is_empty() && !letters.is_empty() || !front.is_empty() && tail.starts_with(|c: char| c.is_ascii_digit());
        let parent = if joined && !tail.is_empty() { format!("{front}-{tail}") } else { format!("{front}{tail}") };
        if parent.is_empty() || parent.contains(marker) {
            continue;
        }
        let parent = if parent.starts_with('-') { parent[1..].to_string() } else { parent };
        // The free valences come before the centre's own substituents for low locants
        // (P-31.1.4.3.4), which the marker, a substituent itself, does not show.
        let marker_numbering = MARKER_NUMBERING.with(|m| m.get());
        let (parent, locants) = match if !marker_numbering && (letters.is_empty() || configured) { free_valence_numbering(&core, &places, &parent, &name_of) } else { None } {
            Some(renumbered) => renumbered,
            None => (parent, locants),
        };
        // The divalent benzene group is "phenylene" in a multiplied name, the preferred prefix
        // of P-15.3.1.2.1.1, and not "benzene-1,4-diyl"; its own substituents go in front
        // ("2,6-dimethyl-1,4-phenylene", P-29.6.1).
        if k == 2 {
            if let Some(groups) = parent.strip_suffix("benzene").filter(|g| on_phenylene(g) && (g.is_empty() || !marker_numbering)) {
                return Some(if groups.is_empty() { format!("{locants}-phenylene") } else { format!("{groups}-{locants}-phenylene") });
            }
        }
        return Some(format!("{parent}-{locants}-{ending}"));
    }
    None
}

/// Whether these are the groups of one benzene ring that "phenylene" can carry in front, and not
/// those of several units ("1,1′-oxydi") nor nuclides ("(²H₄)").
fn on_phenylene(groups: &str) -> bool {
    let (mut depth, mut raised) = (0i32, false);
    groups.chars().all(|c| {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            _ => {}
        }
        let nuclide = raised && c.is_ascii_uppercase();
        raised = "⁰¹²³⁴⁵⁶⁷⁸⁹".contains(c);
        !nuclide && (c.is_ascii() || depth > 0)
    })
}

/// The groups and the parent of a substituted ring assembly, "6,6′-dihydroxy-1,1′-biphenyl" →
/// ("6,6′-dihydroxy", "1,1′-biphenyl").
fn substituted_assembly(name: &str) -> Option<(String, String)> {
    let (rest, word) = name.rsplit_once('-')?;
    if !["bi", "ter", "quater"].iter().any(|w| word.starts_with(w)) || !word.chars().all(|c| c.is_ascii_lowercase() || matches!(c, '(' | ')')) {
        return None;
    }
    let (groups, joints) = rest.rsplit_once('-')?;
    // (An indicated hydrogen or a configuration in front belongs to the parent.)
    let plain = groups.ends_with(|c: char| c.is_ascii_lowercase() || matches!(c, ')' | ']' | '}')) && !groups.contains('H');
    (plain && joints.contains('′') && joints.chars().all(|c| c.is_ascii_digit() || ",:′″‴".contains(c))).then(|| (groups.to_string(), format!("{joints}-{word}")))
}

/// A prefix with like groups counted one way: "bis(…)" as "di(…)", and no marks around a word
/// without locants ("di(dodecyl)" as "didodecyl"). Only for comparing two names of one structure.
fn one_multiplier(p: &str) -> String {
    let mut out = p.to_string();
    for (complex, simple) in [("tetrakis(", "tetra("), ("pentakis(", "penta("), ("hexakis(", "hexa("), ("heptakis(", "hepta("), ("octakis(", "octa("), ("tris(", "tri("), ("bis(", "di(")] {
        out = out.replace(complex, simple);
    }
    let mut from = 0;
    while let Some(at) = out[from..].find('(').map(|x| x + from) {
        from = at + 1;
        let counted = ["di", "tri", "tetra", "penta", "hexa", "hepta", "octa"].iter().any(|m| out[..at].ends_with(m));
        if let Some(end) = out[at..].find(')').map(|x| x + at).filter(|&e| counted && out[at + 1..e].chars().all(|c| c.is_ascii_alphabetic())) {
            out.remove(end);
            out.remove(at);
            from = at;
        }
    }
    out
}

/// A name with the locants of every list in it in one order.
fn sorted_locants(name: &str) -> String {
    let mut out = String::new();
    let mut list = String::new();
    let flush = |list: &mut String, out: &mut String| {
        let mut v: Vec<&str> = list.split(',').collect();
        if v.len() > 1 && v.iter().all(|l| !l.is_empty()) {
            v.sort_unstable();
        }
        out.push_str(&v.join(","));
        list.clear();
    };
    for c in name.chars() {
        if c.is_ascii_digit() || matches!(c, ',' | '′') {
            list.push(c);
        } else {
            flush(&mut list, &mut out);
            out.push(c);
        }
    }
    flush(&mut list, &mut out);
    out
}

thread_local! {
    /// Set while the reader looks for a prefix numbered the way the marked centre is, with the
    /// free valences counted among the substituents: the form older versions wrote.
    static MARKER_NUMBERING: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// A ring assembly with groups of its own as the centre, "(2-methyl[1,1′-biphenyl]-4,4′-diyl)",
/// or one of three and more rings, "([1¹,2¹:2⁴,3¹-terphenyl]-1⁴,3⁴-diyl)": named with a thiol
/// group on each place, which the numbering serves as it serves a free valence (P-31.1.4.3.4).
fn assembly_centre(core: &Doc, places: &[usize], ending: &str, name_of: &dyn Fn(&Doc) -> Option<String>) -> Option<String> {
    let k = places.len();
    if core.atoms.len() < 6 || places.iter().any(|&p| core.atoms[p].el != 6) || crate::iupac::has_principal_group(core) {
        return None;
    }
    let row = crate::iupac::assembly_rows(core, true).into_iter().find(|r| places.iter().all(|p| r.contains(p)))?;
    if row.len() == core.atoms.len() && crate::iupac::assembly_rows(core, false).is_empty() {
        return None;
    }
    let mut marked = core.clone();
    for &p in places {
        if free_places(&marked, p) < 1 {
            return None;
        }
        let x = marked.add_atom(core.atoms[p].pos, 16);
        marked.add_bond(p, x, 1, Default::default())?;
    }
    let name = without(|| crate::iupac::with_unit_locants(|| name_of(&marked)))?;
    let suffix = format!("{}thiol", if k == 1 { "" } else { crate::rules::MULT.get(k).copied()? });
    let head = name.strip_suffix(&suffix)?.strip_suffix('-')?;
    let (stem, locants) = head.rsplit_once('-')?;
    (stem.ends_with(']') && locants.split(',').count() == k && !stem.contains("sulfanyl") && !stem.starts_with('(')).then(|| format!("{stem}-{locants}-{ending}"))
}

/// The centre's name and the locants of its free valences as a suffix would be numbered: a
/// thiol on each place stands for the free valence, both being numbered before the detachable
/// prefixes. Only for carbon places of a centre with no suffix of its own, and only where the
/// result is the same parent numbered another way.
fn free_valence_numbering(core: &Doc, places: &[usize], parent: &str, name_of: &dyn Fn(&Doc) -> Option<String>) -> Option<(String, String)> {
    if !parent.contains(|c: char| c.is_ascii_digit()) || places.iter().any(|&p| core.atoms[p].el != 6) || crate::iupac::has_principal_group(core) {
        return None;
    }
    let mut marked = core.clone();
    for &p in places {
        if free_places(&marked, p) < 1 {
            return None;
        }
        let x = marked.add_atom(core.atoms[p].pos, 16);
        marked.add_bond(p, x, 1, Default::default())?;
    }
    let name = crate::iupac::with_unit_locants(|| name_of(&marked))?;
    let k = places.len();
    let suffix = format!("{}thiol", if k == 1 { "" } else { crate::rules::MULT.get(k).copied()? });
    let head = name.strip_suffix(&suffix)?.strip_suffix('-')?;
    let (new_parent, new_locants) = head.rsplit_once('-')?;
    if new_locants.split(',').count() != k || !new_locants.chars().all(|c| c.is_ascii_digit() || c == ',') {
        return None;
    }
    // (Without the configuration in front, whose letters change places with the numbering.)
    let letters = |t: &str| crate::iupac::split_descriptors(t).1.chars().filter(|c| c.is_alphabetic()).collect::<String>();
    // (The stand-in name may leave locants out where every place is taken,
    // "difluorocycloprop-1-ene-1,2-dithiol": a centre keeps them, so the first numbering stays.)
    let numbers = |t: &str| t.split(|c: char| !c.is_ascii_digit()).filter(|x| !x.is_empty()).count();
    (letters(new_parent) == letters(parent) && numbers(new_parent) == numbers(parent)).then(|| (new_parent.to_string(), new_locants.to_string()))
}

/// "4-methyl-1,3-phenylene" as the benzene name it stands for: "4-methylbenzene-1,3-diyl".
fn phenylene_as_benzene(prefix: &str) -> Option<String> {
    let head = prefix.strip_suffix("phenylene")?.strip_suffix('-')?;
    Some(match head.rsplit_once('-') {
        Some((groups, locants)) => format!("{groups}benzene-{locants}-diyl"),
        None => format!("benzene-{head}-diyl"),
    })
}

/// Puts one marker group on an atom of a structure.
/// The places an atom has for one more bond. Tin, lead, antimony and bismuth have no
/// hydrogens of their own in a drawing: theirs is what is left of the standard bonding
/// number (P-14.1).
fn free_places(d: &Doc, index: usize) -> i32 {
    let a = &d.atoms[index];
    match a.el {
        50 | 82 if a.hydrogens.is_none() && a.charge == 0 => 4 - d.bond_order_sum(index),
        51 | 83 if a.hydrogens.is_none() && a.charge == 0 => 3 - d.bond_order_sum(index),
        _ => d.implicit_h(index),
    }
}

fn mark_at(d: &mut Doc, index: usize, marker: &str, pos: Option<egui::Pos2>) -> Option<()> {
    let pos = pos.unwrap_or(d.atoms[index].pos);
    let joint = JOINT.with(|j| j.get());
    if free_places(d, index) < 1 {
        return None;
    }
    if marker == "azido" {
        let n1 = d.add_atom(pos, 7);
        let n2 = d.add_atom(pos, 7);
        let n3 = d.add_atom(pos, 7);
        d.atoms[n2].charge = 1;
        d.atoms[n3].charge = -1;
        d.add_bond(index, n1, 1, joint)?;
        d.add_bond(n1, n2, 2, Default::default())?;
        d.add_bond(n2, n3, 2, Default::default())?;
    } else {
        let x = d.add_atom(pos, element_of(marker));
        d.add_bond(index, x, 1, joint)?;
    }
    // (Hydrogen that is said gives way to the marker.)
    if let Some(h) = d.atoms[index].hydrogens.filter(|&h| h > 0 && !crate::smallacids::off()) {
        d.atoms[index].hydrogens = (h > 1).then_some(h - 1);
    }
    Some(())
}

thread_local! {
    /// The wedge on the bond to the marker that `mark_at` puts in the centre's place.
    static JOINT: std::cell::Cell<crate::doc::Stereo> = const { std::cell::Cell::new(crate::doc::Stereo::None) };
}

/// Marks a unit with `joint` on the bond to the marker, as the bond to the centre is drawn.
fn with_joint<T>(joint: crate::doc::Stereo, f: impl FnOnce() -> T) -> T {
    let before = JOINT.with(|j| j.replace(joint));
    let out = f();
    JOINT.with(|j| j.set(before));
    out
}

// ===========================================================================
// Composite central groups (P-15.3.1.2.2.2): a core with the same group repeated
// outwards towards each unit — "[oxybis(ethane-2,1-diyloxy)]", "[(2-methylpropane-1,3-diyl)bis(oxy)]",
// "[azanediylbis(methylene)]". These are the centres of the DOTA-like chelating agents.
// ===========================================================================

/// The divalent groups an arm may be made of, with the element and the hydrogens each keeps.
const ARM_WORDS: &[(&str, u8, i32)] = &[("sulfanediyl", 16, 0), ("selanediyl", 34, 0), ("tellanediyl", 52, 0), ("azanediyl", 7, 1), ("boranediyl", 5, 1), ("methylene", 6, 2), ("oxy", 8, 0)];

/// True when every atom of the arm is a plain chain member: one of the groups an arm may be
/// built from, with no substituent and no charge.
/// The ends an arm may have: plain, a nitrogen that carries two units ("nitrilo"), or an atom
/// joined to its unit by a double bond ("azanylylidene", "methanylylidene").
const ARM_PLAIN: u8 = 0;
const ARM_NITRILO: u8 = 1;
const ARM_YLIDENE: u8 = 2;

/// A carbonyl group of a chain that is an ester's or an amide's: C(=O) next to oxygen, nitrogen
/// or the like.
fn links_as_acyl(d: &Doc, a: usize) -> bool {
    let nb = d.neighbors(a);
    let double = |y: usize| d.find_bond(a, y).is_some_and(|b| d.bonds[b].order == 2);
    let oxo = |y: usize| d.atoms[y].el == 8 && d.atoms[y].charge == 0 && d.neighbors(y).len() == 1 && double(y);
    d.atoms[a].el == 6 && d.atoms[a].charge == 0 && d.atoms[a].isotope == 0 && nb.len() == 3 && nb.iter().filter(|&&y| oxo(y)).count() == 1 && nb.iter().any(|&y| !double(y) && matches!(d.atoms[y].el, 7 | 8 | 16 | 34 | 52)) && nb.iter().all(|&y| oxo(y) || !double(y))
}

fn plain_arm(d: &Doc, arm: &[usize], end: u8, subs: &std::collections::HashMap<usize, Vec<usize>>) -> bool {
    let arm = if end == ARM_NITRILO {
        // The nitrogen at the end of a nitrilo arm: no hydrogen, three single bonds.
        let Some((&n, rest)) = arm.split_last() else { return false };
        let at = &d.atoms[n];
        if !matches!(at.el, 7 | 15 | 33) || at.charge != 0 || at.isotope != 0 || d.neighbors(n).len() != 3 || d.implicit_h(n) != 0 || d.bonds.iter().any(|b| (b.a == n || b.b == n) && b.order != 1) {
            return false;
        }
        rest
    } else if end == ARM_YLIDENE {
        // =N– or =CH– at the end: one double bond, to the unit, and carbon on both sides of
        // a nitrogen (with nitrogen next to it, it is a hydrazone or an azine).
        let Some((&x, rest)) = arm.split_last() else { return false };
        let at = &d.atoms[x];
        let orders: i32 = d.bonds.iter().filter(|b| b.a == x || b.b == x).map(|b| b.order as i32).sum();
        let hydrogens = if at.el == 7 { 0 } else { 1 };
        if !matches!(at.el, 6 | 7) || at.charge != 0 || at.isotope != 0 || d.neighbors(x).len() != 2 || orders != 3 || d.implicit_h(x) != hydrogens {
            return false;
        }
        if at.el == 7 && d.neighbors(x).into_iter().any(|y| d.atoms[y].el != 6) {
            return false;
        }
        if rest.last().is_some_and(|&y| d.find_bond(x, y).is_some_and(|b| d.bonds[b].order != 1)) {
            return false;
        }
        rest
    } else {
        arm
    };
    let unsaturated = arm_double(d, arm);
    // One imine bond at most, and no nitrogen next to it (a hydrazone or azine is a class of
    // its own).
    if arm.windows(2).filter(|w| d.find_bond(w[0], w[1]).is_some_and(|b| d.bonds[b].order == 2)).count() > 1 {
        return false;
    }
    if let Some(i) = unsaturated {
        let n = if d.atoms[arm[i]].el == 7 { arm[i] } else { arm[i + 1] };
        if d.neighbors(n).into_iter().any(|y| d.atoms[y].el != 6) {
            return false;
        }
    }
    arm.iter().enumerate().all(|(i, &a)| {
        let at = &d.atoms[a];
        // A carbon atom of a plain arm may carry groups of its own: "1-fluoroethane-2,1-diyl".
        let extra = subs.get(&a).map_or(0, |v| v.len());
        // ("[ethane-1,2-diylbis(oxycarbonyl)]", between acids.)
        if extra == 1 && end == ARM_PLAIN && OF_ACIDS.with(|o| o.get()) && unsaturated.is_none() && links_as_acyl(d, a) && subs[&a].iter().all(|&o| d.atoms[o].el == 8 && d.neighbors(o).len() == 1) {
            return true;
        }
        if extra > 0 && (end != ARM_PLAIN || at.el != 6 || unsaturated.is_some_and(|u| i == u || i == u + 1)) {
            return false;
        }
        if at.charge != 0 || at.isotope != 0 || d.neighbors(a).len() != 2 + extra {
            return false;
        }
        // (Of a triple bond between carbon atoms of the arm: "di(ethyne-2,1-diyl)".)
        if end == ARM_PLAIN && extra == 0 && at.el == 6 && arm_triple(d, arm, i) {
            return d.implicit_h(a) == 0 && !crate::smallacids::off();
        }
        if unsaturated.is_some_and(|u| i == u || i == u + 1) {
            let orders: i32 = d.bonds.iter().filter(|b| b.a == a || b.b == a).map(|b| b.order as i32).sum();
            return orders == 3 && ((at.el == 7 && d.implicit_h(a) == 0) || (at.el == 6 && d.implicit_h(a) == 1));
        }
        let Some(&(_, _, h)) = ARM_WORDS.iter().find(|w| w.1 == at.el) else { return false };
        d.implicit_h(a) == h - extra as i32 && d.bonds.iter().filter(|b| b.a == a || b.b == a).all(|b| b.order == 1)
    })
}

/// Whether the atom at a place of an arm has a triple bond to a neighbour in the arm, both being
/// carbon.
fn arm_triple(d: &Doc, arm: &[usize], i: usize) -> bool {
    let beside = [i.checked_sub(1), Some(i + 1)].into_iter().flatten().filter_map(|k| arm.get(k));
    d.atoms[arm[i]].el == 6 && beside.into_iter().any(|&y| d.atoms[y].el == 6 && d.find_bond(arm[i], y).is_some_and(|b| d.bonds[b].order == 3))
}

/// Where an arm has its imine bond, C=N or N=C between two of its own atoms: the index of the
/// first of the two ("azanylylidenemethanylylidene", P-62.3.1.2).
fn arm_double(d: &Doc, arm: &[usize]) -> Option<usize> {
    arm.windows(2).position(|w| {
        let els = (d.atoms[w[0]].el, d.atoms[w[1]].el);
        d.find_bond(w[0], w[1]).is_some_and(|b| d.bonds[b].order == 2) && (els == (6, 7) || els == (7, 6))
    })
}

/// The descriptor letters of a name, sorted: E, Z, R, S and the capital xi, from every
/// parenthesis that holds descriptors only.
fn descriptor_letters(name: &str) -> Vec<char> {
    let mut out: Vec<char> = Vec::new();
    for group in name.split('(').skip(1).filter_map(|g| g.split_once(')').map(|x| x.0)) {
        let items: Vec<&str> = group.split(',').collect();
        let letter = |i: &str| {
            let (loc, c) = crate::cip::split_item(i)?;
            ((loc.is_empty() || loc.starts_with(|c: char| c.is_ascii_digit())) && loc.chars().all(|c| c.is_ascii_digit() || c.is_ascii_lowercase() || c == '\u{2032}')).then_some(c)
        };
        let letters: Vec<char> = items.iter().filter_map(|i| letter(i)).collect();
        if letters.len() == items.len() {
            out.extend(letters);
        }
    }
    out.sort();
    out
}

/// The descriptors of the double bonds that join the units to the centre, cited in front with
/// the units' locants as P-93.6 does for those of the units: "(1Ξ,1′Ξ)-1,1′-(ethane-1,2-
/// diylidene)…". Only bonds without a configuration, or with one left unspecified, are named
/// here; a drawn E or Z keeps the substitutive name.
fn ylidene_descriptors(d: &Doc, text: &str, count: usize) -> Option<String> {
    let geometric = |n: &str| descriptor_letters(n).into_iter().filter(|c| matches!(c, 'E' | 'Z' | '\u{39e}')).collect::<Vec<char>>();
    let own = geometric(&plain_name(d)?);
    let said = geometric(text);
    if own.len() == said.len() * count || own.is_empty() {
        // (What the units say of themselves is all there is.)
        return (own.is_empty() || said.iter().all(|c| own.contains(c))).then(|| text.to_string());
    }
    if !said.is_empty() || own.len() != count || own.iter().any(|&c| c != '\u{39e}') {
        return None;
    }
    let locants = text.split_once('-').map(|x| x.0).filter(|h| h.chars().all(|c| c.is_ascii_digit() || matches!(c, ',' | '\u{2032}' | '\u{2033}' | '\u{2034}')))?;
    let front: Vec<String> = locants.split(',').map(|l| format!("{l}\u{39e}")).collect();
    let cand = format!("({})-{text}", front.join(","));
    let back = crate::names::name_to_structure(&cand)?;
    crate::names::same_structure(&crate::formats::expand_labels(&back), &crate::formats::expand_labels(d)).then_some(cand)
}

/// What the prefixes before a parent end in, where two names are compared by their parents:
/// "3-chloro|phenol", but no "benzo|furan" or "m|ethanol".
const PREFIX_ENDS: [&str; 24] = [
    "yl", "oxy", "amino", "imino", "amido", "azido", "oxido", "ureido", "nitro", "nitroso", "chloro", "bromo", "iodo", "fluoro", "cyano", "oxo", "idene", "hydro", "diazo", "sulfo", "phosphono",
    "borono", "ato", "\u{3bb}",
];

/// The end of a name in small letters only, from its last group in brackets on: "phenol" of
/// "2-[(4-chlorophenyl)methyl]phenol". What stands in brackets inside a parent's own name is
/// no group: "biphenyldicarboxylicacid", "quinolinone" of "…quinolin-2(1H)-one", "imidazopyridine".
fn parent_end(name: &str) -> String {
    let letters = |t: &str| t.chars().filter(|c| c.is_lowercase()).collect::<String>();
    // (An ending in marks is the parent's: "propane(dithioic acid)", "hexanebis(thioic S-acid)".)
    let open;
    let name = if name.contains("oic ") && !crate::smallacids::off() {
        let mut t = name.to_string();
        for w in ["dithioic acid", "diselenoic acid", "ditelluroic acid", "thioic S-acid", "thioic O-acid", "selenoic Se-acid", "selenoic O-acid", "telluroic Te-acid", "telluroic O-acid"] {
            t = t.replace(&format!("({w})"), w);
        }
        open = t;
        open.as_str()
    } else {
        name
    };
    let mut rest = enclosed(name).filter(|x| x.1.is_empty()).map_or(name, |x| x.0);
    let mut end = String::new();
    while let Some(k) = rest.rfind([')', ']', '}']) {
        end = letters(&rest[k + 1..]) + &end;
        // Its opening mark.
        let mut depth = 0;
        let Some(open) = rest[..=k].char_indices().rev().find(|&(_, c)| {
            match c {
                ')' | ']' | '}' => depth += 1,
                '(' | '[' | '{' => depth -= 1,
                _ => {}
            }
            depth == 0
        }) else {
            return end;
        };
        let inner = &rest[open.0 + 1..k];
        let words = inner.split(|c: char| !c.is_lowercase()).map(str::len).max().unwrap_or(0);
        let assembly = inner.starts_with(|c: char| c.is_ascii_digit()) && inner.contains(['\u{2032}', '\u{b9}']) && ["-bi", "-ter", "-quater", "-quinque"].iter().any(|w| inner.contains(w)) && !inner.contains("yl]");
        if assembly && !inner.ends_with("yl") || inner.ends_with("phenyl") && assembly && !inner.contains(['(', '[']) {
            return letters(inner) + &end;
        }
        if words > 2 {
            return end;
        }
        rest = &rest[..open.0];
    }
    letters(rest) + &end
}

/// The place of a name's class in the order of P-41, by its last word.
fn class_of_end(end: &str) -> usize {
    const CLASSES: [&[&str]; 10] = [
        &["acid"],
        &["ate", "ite"],
        &["amide", "imide", "urea", "guanidine"],
        &["hydrazide"],
        &["nitrile", "cyanide"],
        &["anal", "enal", "aldehyde", "thial"],
        &["one"],
        &["ol"],
        &["amine", "aniline"],
        &["imine"],
    ];
    CLASSES.iter().position(|c| c.iter().any(|w| end.ends_with(w))).unwrap_or(CLASSES.len())
}

/// Whether the parent of the units is the senior one of the whole compound, the one that its
/// substitutive name is built on (P-45.1.1): "5-[bis(carboxymethyl)amino]pentanoic acid" is no
/// "2,2′-[(4-carboxybutyl)azanediyl]diacetic acid", "N¹-(4-aminophenyl)benzene-1,4-diamine" no
/// "4,4′-azanediyldianiline" (P-62.2.4.1.3).
fn unit_is_senior_parent(d: &Doc, part: &[usize], unit_text: &str) -> bool {
    // (Units that are ions are senior to anything neutral.)
    if part.iter().map(|&a| d.atoms[a].charge as i32).sum::<i32>() != 0 {
        return true;
    }
    let Some(plain) = plain_name(d) else { return true };
    // (The nitrogen atoms of an imine of phosphorus or its like are no amine, whatever the
    // substitutive name says: "N,N′-(ethane-1,2-diyl)bis(P,P,P-triphenyl-λ⁵-phosphanimine)",
    // P-74.2.1.2.)
    let imine = ["phosphanimine", "arsanimine", "stibanimine", "sulfanimine", "sulfanediimine", "selanimine", "tellanimine"].iter().any(|w| bare_unit(unit_text).ends_with(w));
    if imine && (plain.contains("amine") || plain.contains("aniline")) && !crate::smallacids::off() {
        let amine = |i: usize| d.atoms[i].el == 7 && d.atoms[i].charge == 0 && !crate::iupac::atom_in_ring(d, i) && d.neighbors(i).iter().all(|&y| d.find_bond(i, y).is_some_and(|b| d.bonds[b].order == 1) && d.atoms[y].el == 6);
        if !(0..d.atoms.len()).any(amine) {
            return true;
        }
    }
    let (a, b) = (parent_end(&plain), parent_end(unit_text));
    let (of_all, of_unit) = (class_of_end(&a), class_of_end(&b));
    if of_all != of_unit {
        return of_unit < of_all;
    }
    // The same parent, whatever stands before it. (The first letters of a suffix are no prefix:
    // "carboxyl|ic acid", "peroxo|ic acid".)
    let prefixes = |t: &str| t.is_empty() || (PREFIX_ENDS.iter().any(|e| t.ends_with(e)) && !t.ends_with("carboxyl") && !t.ends_with("peroxo"));
    let common = a.bytes().rev().zip(b.bytes().rev()).take_while(|x| x.0 == x.1).count();
    (3..=common).rev().any(|k| a.is_char_boundary(a.len() - k) && b.is_char_boundary(b.len() - k) && prefixes(&a[..a.len() - k]) && prefixes(&b[..b.len() - k]))
}

/// A unit's name without the marks around it.
fn bare_unit(text: &str) -> &str {
    enclosed(text).filter(|x| x.1.is_empty()).map_or(text, |x| x.0)
}

/// The name of a structure without multiplicative names.
fn plain_name(d: &Doc) -> Option<String> {
    without(|| crate::iupac::structure_to_name(d))
}

/// Runs a naming with the multiplicative names switched off.
pub(crate) fn without<T>(f: impl FnOnce() -> T) -> T {
    let old = OFF.with(|o| o.replace(true));
    let r = f();
    OFF.with(|o| o.set(old));
    r
}

/// The name of an arm, read from the core outwards: "oxy", "methylene", "ethane-2,1-diyloxy".
/// Carbon atoms next to each other make one chain, whose locants count from the far end, so
/// that the free valence towards the parent is 1 (P-29.3.5).
fn arm_name(d: &Doc, arm: &[usize], end: u8, subs: &std::collections::HashMap<usize, Vec<usize>>) -> Option<(String, bool)> {
    if end == ARM_NITRILO {
        let (&x, rest) = arm.split_last()?;
        let word = match d.atoms[x].el {
            7 => "nitrilo",
            15 => "phosphanetriyl",
            _ => "arsanetriyl",
        };
        if rest.is_empty() {
            // "dinitrilo", "trinitrilo": the word alone takes the simple multiplier;
            // "bis(arsanetriyl)" does not.
            return Some((word.to_string(), word == "nitrilo"));
        }
        let (head, _) = arm_name(d, rest, ARM_PLAIN, subs)?;
        return Some((format!("{head}{word}"), false));
    }
    if end == ARM_YLIDENE {
        let (&x, rest) = arm.split_last()?;
        let word = if d.atoms[x].el == 7 { "azanylylidene" } else { "methanylylidene" };
        let head = if rest.is_empty() { String::new() } else { arm_name(d, rest, ARM_PLAIN, subs)?.0 };
        return Some((format!("{head}{word}"), false));
    }
    // A chain of heterounits in the arm, named by replacement:
    // "oxy(3,6,9,12-tetraoxatetradecane-14,1-diyl)oxy" (P-15.3.2.1, P-51.4).
    if arm_double(d, arm).is_none() && arm.iter().all(|a| !subs.contains_key(a)) {
        if let Some((i, j, text)) = replacement_stretch(d, arm) {
            if i == 0 && j == arm.len() {
                return Some((text, false));
            }
            let head = if i == 0 { String::new() } else { arm_name(d, &arm[..i], ARM_PLAIN, subs)?.0 };
            let tail = if j == arm.len() { String::new() } else { arm_name(d, &arm[j..], ARM_PLAIN, subs)?.0 };
            return Some((format!("{head}({text}){tail}"), false));
        }
    }
    let mut parts: Vec<String> = Vec::new();
    let mut i = 0;
    let mut single_chain = true;
    // A part with groups of its own is written in marks of its own, unless it is the whole arm.
    let mut substituted = false;
    let unsaturated = arm_double(d, arm);
    let imine = |i: usize| unsaturated.is_some_and(|u| i == u || i == u + 1);
    while i < arm.len() {
        if imine(i) {
            parts.push(if d.atoms[arm[i]].el == 7 { "azanylylidene" } else { "methanylylidene" }.to_string());
            single_chain = false;
            i += 1;
        } else if d.atoms[arm[i]].el == 6 {
            let mut j = i;
            while j < arm.len() && d.atoms[arm[j]].el == 6 && !imine(j) {
                j += 1;
            }
            let n = j - i;
            // The groups on the chain's own atoms, with the locants that numbering gives.
            let mut located: Vec<(String, String)> = Vec::new();
            for t in i..j {
                for &r in subs.get(&arm[t]).into_iter().flatten() {
                    let name = crate::iupac::branch_prefix(d, arm[t], r)?;
                    if name.is_empty() || name.contains(' ') {
                        return None;
                    }
                    located.push(((n - (t - i)).to_string(), name));
                }
            }
            if n == 1 {
                if located.is_empty() {
                    parts.push("methylene".to_string());
                } else if located.len() == 1 && located[0].1 == "oxo" && links_as_acyl(d, arm[i]) {
                    parts.push("carbonyl".to_string());
                } else {
                    let names: Vec<String> = located.into_iter().map(|x| x.1).collect();
                    parts.push(format!("({}methylene)", crate::iupac::mononuclear_prefix(&names)));
                    substituted = true;
                }
                single_chain = false;
            } else {
                // The far end of the whole arm is locant 1, so this chain is numbered from
                // the unit's side.
                let stem = crate::rules::STEMS.get(n).copied().filter(|s| !s.is_empty())?;
                // Within the chain, locant 1 is the end towards the unit, and the locants are
                // cited from the core's side first.
                let triple: Vec<usize> = (i..j - 1).rev().filter(|&t| d.find_bond(arm[t], arm[t + 1]).is_some_and(|b| d.bonds[b].order == 3)).map(|t| n - (t + 1 - i)).collect();
                if !triple.is_empty() {
                    let at = triple.iter().map(|k| k.to_string()).collect::<Vec<_>>().join(",");
                    parts.push(match (triple.len(), n) {
                        _ if !located.is_empty() => return None,
                        (1, 2) => "ethyne-2,1-diyl".to_string(),
                        (1, _) => format!("{stem}-{at}-yne-{n},1-diyl"),
                        (k, _) => format!("{stem}a-{at}-{}yne-{n},1-diyl", crate::rules::MULT.get(k)?),
                    });
                } else if located.is_empty() {
                    parts.push(format!("{stem}ane-{n},1-diyl"));
                } else {
                    parts.push(format!("({}{stem}ane-{n},1-diyl)", crate::iupac::located_prefixes(&located)));
                    substituted = true;
                }
            }
            i = j;
        } else {
            // A run of like chalcogen atoms is one group: "peroxy", "disulfanediyl",
            // "trisulfanediyl" (P-63.3.1, P-68.4.1.2).
            let el = d.atoms[arm[i]].el;
            let mut j = i;
            while j < arm.len() && d.atoms[arm[j]].el == el && matches!(el, 8 | 16 | 34 | 52) && !imine(j) {
                j += 1;
            }
            let n = j.saturating_sub(i).max(1);
            let word = ARM_WORDS.iter().find(|w| w.1 == el)?.0;
            if n == 1 {
                parts.push(word.to_string());
            } else if el == 8 && n == 2 {
                parts.push("peroxy".to_string());
            } else {
                let stem = if el == 8 { "oxidanediyl" } else { word };
                parts.push(format!("{}{stem}", crate::rules::MULT.get(n).copied()?));
            }
            single_chain = false;
            i += n;
        }
    }
    if parts.is_empty() {
        return None;
    }
    // "di" before a plain chain prefix ("oxydi(tetradecane-14,1-diyl)"), "bis" before a simple
    // word or a prefix made of several ("bis(oxy)", "bis(ethane-2,1-diyloxy)") (P-16.3.3).
    let plain = single_chain && parts.len() == 1 && !substituted;
    if parts.len() == 1 && substituted {
        let whole = parts[0].trim_start_matches('(').trim_end_matches(')').to_string();
        let whole = if parts[0].starts_with('(') && parts[0].ends_with(')') { parts[0][1..parts[0].len() - 1].to_string() } else { whole };
        return Some((whole, false));
    }
    Some((parts.concat(), plain))
}

/// The name of the core of a composite centre, in marks where it needs them. `firsts` are the
/// arms' atoms on the core, one for each arm.
fn composite_core(d: &Doc, core: &[usize], firsts: &[usize], k: usize) -> Option<String> {
    let core_sites: Option<Vec<usize>> = firsts.iter().map(|&f| d.neighbors(f).into_iter().find(|y| core.contains(y))).collect();
    let core_sites = core_sites?;
    // The core must hang together.
    let mut seen: HashSet<usize> = HashSet::from([core[0]]);
    let mut st = vec![core[0]];
    while let Some(x) = st.pop() {
        for y in d.neighbors(x) {
            if core.contains(&y) && seen.insert(y) {
                st.push(y);
            }
        }
    }
    if seen.len() != core.len() {
        return None;
    }
    // An arm that carries on a carbon chain of the core is part of that chain:
    // "[propane-1,3-diylbis(oxy)]", not "[methylenebis(methyleneoxy)]".
    let in_rings: HashSet<usize> = crate::chem::sssr(d).into_iter().flatten().collect();
    // (So does a chalcogen on a like chalcogen: "diphenyltriselane".)
    if firsts.iter().zip(&core_sites).any(|(&f, &cs)| matches!(d.atoms[cs].el, 6 | 8 | 16 | 34 | 52) && d.atoms[f].el == d.atoms[cs].el && !in_rings.contains(&cs) && !in_rings.contains(&f)) {
        return None;
    }
    // A chalcogen on a carbonyl core is an ester of carbonic acid, a class of its own (P-65.6.3).
    // (Likewise on a sulfur or selenium core with oxygen: a sulfate or sulfite ester.)
    // (Acids are senior to all of these, and the group between two of them is named as it is:
    // "2,2′-[butanedioylbis(oxy)]dibenzoic acid", "butanedioylbis(oxy-2,1-phenylene)".)
    let of_acids = OF_ACIDS.with(|o| o.get());
    if !of_acids && firsts.iter().zip(&core_sites).any(|(&f, &cs)| matches!(d.atoms[f].el, 8 | 16 | 34 | 52) && matches!(d.atoms[cs].el, 6 | 16 | 34) && d.bonds.iter().any(|b| b.order == 2 && (b.a == cs || b.b == cs) && matches!(d.atoms[b.other(cs)].el, 8 | 16 | 34 | 52))) {
        return None;
    }
    // A chalcogen on a phosphorus, arsenic, antimony or boron core is an ester of its acid
    // ("triphenyl phosphite"). (In a ring the atom is one of a heterocycle's, and no acid:
    // "[(…triazatriphosphinine-2,2-diyl)bis(oxy)]".)
    // (Between acids or ester groups of acids senior to it, it is the middle of their name:
    // "(methylphosphonoyl)bis(oxymethylene) diacetate", P-29.4.2.)
    let of_a_ring = |a: usize| (in_rings.contains(&a) || of_acids) && !crate::smallacids::off();
    if firsts.iter().zip(&core_sites).any(|(&f, &cs)| matches!(d.atoms[f].el, 8 | 16 | 34 | 52) && matches!(d.atoms[cs].el, 15 | 33 | 51 | 5) && !of_a_ring(cs)) {
        return None;
    }
    // Nitrogen on a sulfur or selenium core with oxygen is an amide of that acid
    // ("N,N′-diphenylsulfuric diamide").
    if !of_acids && firsts.iter().zip(&core_sites).any(|(&f, &cs)| d.atoms[f].el == 7 && matches!(d.atoms[cs].el, 16 | 34) && d.bonds.iter().any(|b| b.order == 2 && (b.a == cs || b.b == cs))) {
        return None;
    }
    // The core's own prefix.
    let core_text = if let Some(w) = table_centre(d, &core, &core_sites) {
        w
    } else if let Some(w) = one_atom_centre(d, core, &core_sites).filter(|_| !crate::smallacids::off()) {
        // "[(methylazanediyl)bis(methylene)]bis(phosphonic acid)".
        w
    } else if core.len() == 1 {
        central_word(d.atoms[core[0]].el, k)?
    } else if core.len() == 2 && d.atoms[core[0]].el == d.atoms[core[1]].el && d.bonds.iter().any(|b| (b.a == core[0] && b.b == core[1]) || (b.a == core[1] && b.b == core[0])) {
        pair_word(d.atoms[core[0]].el)?.to_string()
    } else {
        {
            let arm_pos: Vec<egui::Pos2> = firsts.iter().map(|&f| d.atoms[f].pos).collect();
            centre_prefix_at(d, &core, &core_sites, Some(&arm_pos))?
        }
    };
    // The core is enclosed only when its own name carries a substituent prefix, which starts
    // with a locant: "(2-methylpropane-1,3-diyl)bis(oxy)" but "ethane-1,2-diylbis(oxy)".
    // (The locants of "1,4-phenylene" are its own, not a substituent's: "[1,4-phenylenebis(oxy)]".)
    let bare_phenylene = core_text.strip_suffix("-phenylene").is_some_and(|l| l.chars().all(|c| c.is_ascii_digit() || c == ','));
    // So is one atom with groups of its own, "(phenylmethylene)bis(sulfanediylmethylene)"
    // (P-45.1.2), "(methylphosphanediyl)bis(oxyethane-2,1-diyl)" (P-29.4.2), and any core whose
    // name has marks inside it, a configuration in front of a plain name aside
    // ("(1Z)-ethene-1,2-diylbis(oxy)").
    let own_groups = one_atom_with_groups(&core_text);
    let plain_front = core_text
        .strip_prefix('(')
        .and_then(|r| r.split_once(")-"))
        .is_some_and(|(desc, rest)| desc.chars().all(|c| c.is_ascii_digit() || matches!(c, 'E' | 'Z' | ',' | '\u{39e}')) && !rest.contains('(') && !rest.starts_with(|c: char| c.is_ascii_digit()));
    // (With the configuration of a stereocentre in front it stands in marks of its own:
    // "[(1R,2R)-cyclohexane-1,2-diyl]bis(oxy)".)
    let marks = (core_text.starts_with(|c: char| c.is_ascii_digit()) && !bare_phenylene) || own_groups || (core_text.contains('(') && !plain_front);
    let core_text = if marks { format!("({core_text})") } else { core_text };
    Some(core_text)
}

/// One ring system of an arm with its two free valences: "4,1-phenylene",
/// "pyridine-5,2-diyl". The locant towards the core is cited first, and the one towards the
/// unit is as low as the ring's own numbering allows.
/// (With two units on the ring: "pyridazine-5,3,4-triyl".)
fn ring_part_text(d: &Doc, system: &[usize], unit_sides: &[usize], core_side: usize) -> Option<String> {
    let mut keep: Vec<usize> = system.to_vec();
    keep.sort();
    let mut ring = d.extract(&crate::doc::Selection { atoms: keep.iter().copied().collect(), ..Default::default() });
    let place = |a: usize| keep.iter().position(|&x| x == a);
    // (Bromine comes first in alphanumerical order, so it takes the lower locant.)
    for &u in unit_sides {
        mark_at(&mut ring, place(u)?, "bromo", None)?;
    }
    mark_at(&mut ring, place(core_side)?, "chloro", None)?;
    let name = plain_name(&ring)?;
    let (a, rest) = name.split_once(if unit_sides.len() == 2 { "-dibromo-" } else { "-bromo-" })?;
    let (b, parent) = rest.split_once("-chloro")?;
    let digits = |x: &str| !x.is_empty() && x.chars().all(|ch| ch.is_ascii_digit());
    if !a.split(',').all(digits) || a.split(',').count() != unit_sides.len() || !digits(b) {
        return None;
    }
    let parent = parent.strip_prefix('-').unwrap_or(parent);
    if parent.is_empty() || parent.contains([' ', '(']) || parent.contains("bromo") || parent.contains("chloro") {
        return None;
    }
    Some(if unit_sides.len() == 2 {
        format!("{parent}-{b},{a}-triyl")
    } else if parent == "benzene" {
        format!("{b},{a}-phenylene")
    } else {
        format!("{parent}-{b},{a}-diyl")
    })
}

/// Composite centres whose arms hold a ring (P-15.3.1.2.2.2): "oxydi(4,1-phenylene)",
/// "propane-2,2-diylbis(4,1-phenyleneoxy)", "butanedioylbis(oxy-2,1-phenylene)". Each arm is a
/// chain from the unit (it may be empty), one ring system held by two of its atoms, and a
/// chain towards the core (it may be empty). The longest arms, so the smallest core, come first.
fn ring_arm_prefixes(d: &Doc, centre: &[usize], sites: &[usize]) -> Vec<String> {
    let k = sites.len();
    let mut out = Vec::new();
    if !(2..=most_units()).contains(&k) || sites.iter().enumerate().any(|(i, x)| sites[..i].contains(x)) {
        return out;
    }
    let rings = crate::chem::sssr(d);
    let ring_atoms: HashSet<usize> = rings.iter().flatten().copied().filter(|a| centre.contains(a)).collect();
    if ring_atoms.is_empty() {
        return out;
    }
    let ring_bond = |a: usize, b: usize| rings.iter().any(|r| r.contains(&a) && r.contains(&b));
    // Two rings on the core with two units on each: "oxydi(pyridazine-5,3,4-triyl)".
    if k == 4 && sites.iter().all(|x| ring_atoms.contains(x)) {
        let mut groups: Vec<(Vec<usize>, Vec<usize>)> = Vec::new();
        for &x in sites {
            if let Some(g) = groups.iter_mut().find(|g| g.0.contains(&x)) {
                g.1.push(x);
                continue;
            }
            let mut system = vec![x];
            let mut at = 0;
            while at < system.len() {
                for y in d.neighbors(system[at]) {
                    if ring_atoms.contains(&y) && !system.contains(&y) && ring_bond(system[at], y) {
                        system.push(y);
                    }
                }
                at += 1;
            }
            groups.push((system, vec![x]));
        }
        if groups.len() != 2 || groups.iter().any(|g| g.1.len() != 2) {
            return out;
        }
        let mut texts: Vec<String> = Vec::new();
        let mut firsts: Vec<usize> = Vec::new();
        let mut used: HashSet<usize> = HashSet::new();
        for (system, own) in &groups {
            let links: Vec<(usize, usize)> = system.iter().flat_map(|&a| d.neighbors(a).into_iter().filter(|y| !system.contains(y)).map(move |y| (a, y))).collect();
            let inward: Vec<usize> = links.iter().filter(|l| centre.contains(&l.1)).map(|l| l.0).collect();
            let [exit] = inward[..] else { return out };
            if links.len() != 3 || own.contains(&exit) {
                return out;
            }
            let Some(text) = ring_part_text(d, system, own, exit) else { return out };
            texts.push(text);
            firsts.push(exit);
            used.extend(system.iter().copied());
        }
        let core: Vec<usize> = centre.iter().copied().filter(|a| !used.contains(a)).collect();
        if texts[0] == texts[1] && !core.is_empty() {
            if let Some(core_text) = composite_core(d, &core, &firsts, 2) {
                out.push(format!("{core_text}di({})", texts[0]));
            }
        }
        return out;
    }
    struct Arm {
        /// The chain between the ring and the unit, the ring's side first.
        outer: Vec<usize>,
        system: Vec<usize>,
        exit: usize,
        /// The chain after the ring, towards the core.
        run: Vec<usize>,
        ring: String,
    }
    let mut arms: Vec<Arm> = Vec::new();
    for &site in sites {
        let mut outer: Vec<usize> = Vec::new();
        let mut x = site;
        let mut prev: Option<usize> = None;
        while !ring_atoms.contains(&x) {
            outer.push(x);
            if outer.len() > 8 {
                return out;
            }
            let next: Vec<usize> = d.neighbors(x).into_iter().filter(|y| centre.contains(y) && Some(*y) != prev).collect();
            let [y] = next[..] else { return out };
            prev = Some(x);
            x = y;
        }
        let mut system = vec![x];
        let mut at = 0;
        while at < system.len() {
            for y in d.neighbors(system[at]) {
                if ring_atoms.contains(&y) && !system.contains(&y) && ring_bond(system[at], y) {
                    system.push(y);
                }
            }
            at += 1;
        }
        // What the ring system is joined to: the way in, and one way on towards the core.
        let mut links: Vec<(usize, usize)> = Vec::new();
        for &a in &system {
            for y in d.neighbors(a) {
                if !system.contains(&y) {
                    links.push((a, y));
                }
            }
        }
        let way_in = links.iter().position(|&(a, y)| {
            a == x
                && match prev {
                    Some(p) => y == p,
                    None => !centre.contains(&y),
                }
        });
        let Some(way_in) = way_in else { return out };
        links.remove(way_in);
        let [(exit, y)] = links[..] else { return out };
        if !centre.contains(&y) || exit == x {
            return out;
        }
        let mut run: Vec<usize> = Vec::new();
        let (mut p, mut c) = (exit, y);
        while !ring_atoms.contains(&c) && run.len() < 8 {
            let nbs = d.neighbors(c);
            if nbs.len() != 2 || nbs.iter().any(|z| !centre.contains(z)) {
                break;
            }
            run.push(c);
            let next = if nbs[0] == p { nbs[1] } else { nbs[0] };
            p = c;
            c = next;
        }
        let Some(ring) = ring_part_text(d, &system, &[x], exit) else { return out };
        outer.reverse();
        arms.push(Arm { outer, system, exit, run, ring });
    }
    let shape = |v: &[usize]| v.iter().map(|&a| d.atoms[a].el).collect::<Vec<u8>>();
    if arms.iter().any(|a| a.ring != arms[0].ring || shape(&a.outer) != shape(&arms[0].outer)) {
        return out;
    }
    let none = std::collections::HashMap::new();
    // A chain piece of the arm, named; no double bonds in it.
    let piece = |v: &[usize]| -> Option<String> {
        if v.is_empty() {
            return Some(String::new());
        }
        // –CH=CH–: "ethene-2,1-diyl", and "(1E)-ethene-2,1-diyl" with its configuration (P-93.6).
        if let [a, b] = v[..] {
            let plain = |x: usize| d.atoms[x].el == 6 && d.atoms[x].charge == 0 && d.atoms[x].isotope == 0 && d.neighbors(x).len() == 2;
            if plain(a) && plain(b) && d.find_bond(a, b).is_some_and(|i| d.bonds[i].order == 2) {
                return Some(match crate::cip::descriptors(d).bond(a, b) {
                    Some(l) => format!("(1{l})-ethene-2,1-diyl"),
                    None => "ethene-2,1-diyl".to_string(),
                });
            }
        }
        if arm_double(d, v).is_some() || !plain_arm(d, v, ARM_PLAIN, &none) {
            return None;
        }
        arm_name(d, v, ARM_PLAIN, &none).map(|x| x.0)
    };
    let Some(outer_text) = piece(&arms[0].outer) else { return out };
    let longest = arms.iter().map(|a| a.run.len()).min().unwrap_or(0);
    for m in (0..=longest).rev() {
        let mut used: HashSet<usize> = HashSet::new();
        let mut count = 0;
        for a in &arms {
            for &x in a.outer.iter().chain(&a.system).chain(&a.run[..m]) {
                used.insert(x);
                count += 1;
            }
        }
        if used.len() != count {
            continue;
        }
        let core: Vec<usize> = centre.iter().copied().filter(|a| !used.contains(a)).collect();
        if core.is_empty() {
            continue;
        }
        if arms.iter().any(|a| shape(&a.run[..m]) != shape(&arms[0].run[..m])) {
            continue;
        }
        // (The chain after the ring, the core's side first.)
        let inner: Vec<usize> = arms[0].run[..m].iter().rev().copied().collect();
        let Some(inner_text) = piece(&inner) else { continue };
        if arms.iter().skip(1).any(|a| piece(&a.run[..m].iter().rev().copied().collect::<Vec<usize>>()).as_ref() != Some(&inner_text) || piece(&a.outer).as_ref() != Some(&outer_text)) {
            continue;
        }
        let firsts: Vec<usize> = arms.iter().map(|a| if m > 0 { a.run[m - 1] } else { a.exit }).collect();
        // (A row of three or more like rings is one centre, and is not cut into arms.)
        if m == 0 && crate::iupac::assembly_rows(d, false).iter().any(|row| firsts.iter().any(|x| row.contains(x)) && core.iter().any(|x| row.contains(x))) {
            continue;
        }
        let Some(core_text) = composite_core(d, &core, &firsts, k) else { continue };
        let ring = &arms[0].ring;
        let hyphen = if !inner_text.is_empty() && ring.starts_with(|c: char| c.is_ascii_digit()) { "-" } else { "" };
        let arm = format!("{inner_text}{hyphen}{ring}{outer_text}");
        let alone = inner_text.is_empty() && outer_text.is_empty();
        let mult = if alone { crate::rules::MULT.get(k).copied() } else { crate::rules::MULT_COMPLEX.get(k).copied() };
        let Some(mult) = mult else { continue };
        out.push(format!("{core_text}{mult}({arm})"));
    }
    out
}

/// The atoms of the centre on the shortest ways from its first site to the others, the sites
/// themselves among them.
fn ways_between(d: &Doc, centre: &[usize], sites: &[usize]) -> HashSet<usize> {
    let mut out: HashSet<usize> = sites.iter().copied().collect();
    let Some(&start) = sites.first() else { return out };
    let mut prev: std::collections::HashMap<usize, usize> = std::collections::HashMap::new();
    let mut queue = std::collections::VecDeque::from([start]);
    let mut seen: HashSet<usize> = HashSet::from([start]);
    while let Some(x) = queue.pop_front() {
        for y in d.neighbors(x) {
            if centre.contains(&y) && seen.insert(y) {
                prev.insert(y, x);
                queue.push_back(y);
            }
        }
    }
    for &site in sites {
        let mut x = site;
        while let Some(&p) = prev.get(&x) {
            out.insert(p);
            x = p;
        }
    }
    out
}

/// A composite central group: a core with the same arm towards each unit.
fn composite_prefix(d: &Doc, centre: &[usize], sites: &[usize], arm_len: usize, end: u8) -> Option<String> {
    let nitrilo = end == ARM_NITRILO;
    let k = sites.len();
    if !(2..=most_units()).contains(&k) || arm_len == 0 || arm_len > 40 {
        return None;
    }
    // The atoms of the centre that lie on the way from one site to another: an arm runs along
    // them, and whatever else hangs on an arm atom is that atom's own substituent.
    let between = ways_between(d, centre, sites);
    // Peel `arm_len` atoms off towards each unit; what is left is the core.
    let mut arms: Vec<Vec<usize>> = Vec::new();
    for &site in sites {
        let mut path = vec![site];
        while path.len() < arm_len {
            let x = *path.last()?;
            let inward: Vec<usize> = d.neighbors(x).into_iter().filter(|y| centre.contains(y) && !path.contains(y) && !sites.contains(y) && between.contains(y)).collect();
            if inward.len() != 1 {
                return None;
            }
            path.push(inward[0]);
        }
        path.reverse();
        arms.push(path);
    }
    let mut used: HashSet<usize> = arms.iter().flat_map(|a| a.iter().copied()).collect();
    if used.len() != arms.iter().map(|a| a.len()).sum::<usize>() {
        return None;
    }
    let mut subs: std::collections::HashMap<usize, Vec<usize>> = std::collections::HashMap::new();
    let ring_atoms: HashSet<usize> = crate::chem::sssr(d).into_iter().flatten().collect();
    for arm in &arms {
        for &a in arm {
            let roots: Vec<usize> = d.neighbors(a).into_iter().filter(|y| centre.contains(y) && !between.contains(y)).collect();
            // (A carbon chain on an arm's carbon makes a longer or branched chain with it,
            // which is numbered as a whole: "propane-1,2-diyl". Such arms are left alone.)
            if roots.iter().any(|&r| d.atoms[r].el == 6 && !ring_atoms.contains(&r)) {
                return None;
            }
            for &r in &roots {
                let mut piece = vec![r];
                let mut at = 0;
                while at < piece.len() {
                    for y in d.neighbors(piece[at]) {
                        if y != a && centre.contains(&y) && !piece.contains(&y) {
                            // (A group that comes back to the way between the sites is a ring.)
                            if between.contains(&y) {
                                return None;
                            }
                            piece.push(y);
                        }
                    }
                    at += 1;
                }
                used.extend(piece);
            }
            if !roots.is_empty() {
                subs.insert(a, roots);
            }
        }
    }
    let core: Vec<usize> = centre.iter().copied().filter(|a| !used.contains(a)).collect();
    if core.is_empty() {
        return None;
    }
    // (An acyl group on a carbon atom of the core belongs to the core: "benzene-1,4-dicarbonyl",
    // P-65.1.7.4.)
    if arms.iter().any(|a| a.first().is_some_and(|&x| links_as_acyl(d, x) && d.neighbors(x).into_iter().any(|y| core.contains(&y) && d.atoms[y].el == 6))) {
        return None;
    }
    // The arms must be alike and plain, and each must sit on the core by one bond.
    let shape = |arm: &Vec<usize>| arm.iter().map(|&a| d.atoms[a].el).collect::<Vec<u8>>();
    if arms.iter().any(|a| shape(a) != shape(&arms[0]) || !plain_arm(d, a, end, &subs)) {
        return None;
    }
    if !subs.is_empty() {
        let first = arm_name(d, &arms[0], end, &subs)?;
        if arms.iter().skip(1).any(|a| arm_name(d, a, end, &subs).as_ref() != Some(&first)) {
            return None;
        }
    }
    let (arm, plain) = arm_name(d, &arms[0], end, &subs)?;
    let firsts: Vec<usize> = arms.iter().map(|a| a[0]).collect();
    let core_text = composite_core(d, &core, &firsts, k)?;
    // An imine bond in the arm has a configuration: the one descriptor all such bonds of the
    // structure share is cited in front of the arm, as P-93.6 does for "(1E)-ethene-2,1-diyl".
    let inner = if end == ARM_PLAIN { &arms[0][..] } else { &arms[0][..arms[0].len() - 1] };
    let arm = if arm_double(d, inner).is_some() {
        if end != ARM_PLAIN {
            return None;
        }
        let letters: Vec<char> = plain_name(d).map(|n| descriptor_letters(&n)).unwrap_or_default().into_iter().filter(|c| matches!(c, 'E' | 'Z' | '\u{39e}')).collect();
        match letters.first() {
            None => arm,
            Some(&l) if letters.iter().all(|&c| c == l) => format!("({l})-{arm}"),
            Some(_) => return None,
        }
    } else {
        arm
    };
    let plain = plain && !arm.starts_with('(');
    let mult = if plain { crate::rules::MULT.get(k).copied()? } else { crate::rules::MULT_COMPLEX.get(k).copied()? };
    if nitrilo && plain {
        return Some(format!("{core_text}{mult}{arm}"));
    }
    Some(format!("{core_text}{mult}({arm})"))
}

// ===========================================================================
// Assemblies of parent radicals (P-71.4, P-71.3.3): identical radical centres
// on one parent, "(cyclobutane-1,3-diyl)bis(peroxyl)", "(ethane-1,2-diyl)bis(aminyl)",
// "(cyclopropane-1,2-diyl)dimethyl".
// ===========================================================================

/// The words a multiplied name writes where the species on its own is named after its hydride:
/// the suffix's own word stands in such a name, so HO• is "oxyl" in "bis(oxyl)" though it is
/// "oxidanyl" by itself, HO⁻ is "olate", HS⁻ "thiolate" and H₂N⁻ "aminide". The book reserves
/// the hydride's own words ("azanyl", "azanide") for the multiplicative names of its method (2).
/// The flag says the word came from a suffix, which is written with "bis" and not "di".
const ASSEMBLY_WORDS: [(&str, &str); 11] = [
    ("oxidanyl", "oxyl"),
    ("dioxidanyl", "peroxyl"),
    ("azanyl", "aminyl"),
    ("azanylidene", "aminylidene"),
    ("oxidanide", "olate"),
    ("sulfanide", "thiolate"),
    ("selanide", "selenolate"),
    ("tellanide", "tellurolate"),
    ("azanide", "aminide"),
    ("oxidanylium", "oxylium"),
    ("azanylium", "aminylium"),
];

fn assembly_word(unit: &str) -> (String, bool) {
    match ASSEMBLY_WORDS.iter().find(|w| w.0 == unit) {
        Some(w) => (w.1.to_string(), true),
        None => (unit.to_string(), false),
    }
}

/// The centres a multiplied name says: the atoms carrying a free valence or a charge, which
/// must be alike for one word to stand for them all (P-71.4, P-72.5.1, P-73.5.1).
fn assembly_centres(d: &Doc) -> Option<(Vec<usize>, (u8, i8))> {
    let centres: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].radical != 0 || d.atoms[i].charge != 0).collect();
    let kind = (d.atoms[*centres.first()?].radical, d.atoms[centres[0]].charge);
    let alike = |i: usize| (d.atoms[i].radical, d.atoms[i].charge) == kind;
    ((2..=4).contains(&centres.len()) && centres.iter().all(|&i| alike(i))).then_some((centres, kind))
}

/// Whether the parent of a radical or an ion is a hydride of one atom, by its name: "methyl",
/// "chloromethyl", "dimethylsilyl", "methylphosphanide", but not "disulfanyl". Such a unit is
/// joined by that atom and needs no number.
fn on_one_atom(unit: &str) -> bool {
    const WORDS: [&str; 18] = ["methyl", "silyl", "germyl", "stannyl", "plumbyl", "boranyl", "azanyl", "aminyl", "phosphanyl", "arsanyl", "stibanyl", "bismuthanyl", "methanide", "silanide", "phosphanide", "arsanide", "azanide", "aminide"];
    let word = unit.strip_suffix("ium").filter(|w| w.ends_with("yl")).unwrap_or(unit);
    WORDS.iter().find_map(|w| word.strip_suffix(w).map(|h| (h, w))).is_some_and(|(h, w)| {
        // ("methanaminyl" and "propan-2-aminyl" are radicals of the amine, "diphosphanyl" is a
        // chain of two.)
        (!w.starts_with("amin") || h.is_empty() || h.ends_with("yl") || h.ends_with([')', ']', '}'])) && !crate::rules::MULT[2..].iter().any(|m| !m.is_empty() && h.ends_with(m))
    })
}

/// The atom of a radical that carries the rest of the name: the one bearing a hydrogen that a
/// bond to the central group takes the place of, furthest from the free valence — the inner
/// oxygen of a peroxyl, the sulfur of a disulfanyl, the carbon of a methyl.
fn radical_foot(d: &Doc, dot: usize) -> Option<usize> {
    let adj = d.adjacency();
    let mut dist = vec![usize::MAX; d.atoms.len()];
    dist[dot] = 0;
    let mut q = std::collections::VecDeque::from([dot]);
    while let Some(x) = q.pop_front() {
        for (y, _) in adj[x].iter().copied() {
            if dist[y] == usize::MAX {
                dist[y] = dist[x] + 1;
                q.push_back(y);
            }
        }
    }
    (0..d.atoms.len()).filter(|&a| d.implicit_h(a) >= 1).max_by_key(|&a| dist[a])
}

/// A polyradical whose centres sit on identical groups hanging from one parent (P-71.4): the
/// structure is cut at its bridges, as a multiplicative name's is, each piece holding one
/// centre is named as that radical on its own, and what is left is the central group's
/// polyvalent prefix.
pub(crate) fn radical_assembly(d: &Doc) -> Option<String> {
    let _level = Level::enter(3)?;
    if d.fragments().len() != 1 {
        return None;
    }
    let (sites, _) = assembly_centres(d)?;
    let is_centre = |a: usize| d.atoms[a].radical != 0 || d.atoms[a].charge != 0;
    // (The unit is the radical's own parent, so the smallest one goes first: "[oxydi(4,1-
    // phenylene)]bis(oxyl)", as "(2,4-dimethylpentane-2,4-diyl)bis(oxyl)".)
    let mut splits = split_at_bridges(d);
    splits.sort_by_key(|s| s.0.first().map_or(0, |p| p.len()));
    for (parts, nb, centre) in splits {
        if parts.len() != sites.len() || centre.iter().any(|&a| is_centre(a)) {
            continue;
        }
        if parts.iter().any(|p| p.iter().filter(|&&a| is_centre(a)).count() != 1) {
            continue;
        }
        // Each unit on its own: the piece with a hydrogen where the centre was.
        let unit_names: Option<Vec<(String, bool)>> = parts
            .iter()
            .zip(&nb)
            .map(|(p, &foot)| {
                let sel = crate::doc::Selection { atoms: p.iter().copied().collect(), ..Default::default() };
                let mut unit = d.extract(&sel);
                // The bond to the centre stood where a hydrogen of the parent species does, so
                // the piece gets it back before it is named: HO⁺ is an oxidanylium, while the
                // same oxygen left to fill up on its own would be an oxidanium.
                let at = p.iter().position(|&a| a == foot)?;
                let want = d.implicit_h(foot).max(0) + 1;
                unit.atoms[at].hydrogens = None;
                if unit.implicit_h(at) != want {
                    unit.atoms[at].hydrogens = Some(want as u8);
                }
                crate::iupac::structure_to_name_any(&unit).map(|n| assembly_word(&n))
            })
            .collect();
        let Some(unit_names) = unit_names else { continue };
        if unit_names.iter().any(|n| n.0 != unit_names[0].0) {
            continue;
        }
        // (A unit is joined by its parent, not by a group on it: the carbonyl groups are the
        // middle's in "(benzene-1,2-dicarbonyl)bis(disulfanylium)".)
        if !crate::smallacids::off() && unit_names[0].0.contains("formyl") {
            continue;
        }
        // The centre's own atoms that carry the units, and its polyvalent prefix.
        let Some(core_sites) = nb.iter().map(|&a| d.neighbors(a).into_iter().find(|y| centre.contains(y))).collect::<Option<Vec<usize>>>() else { continue };
        let k = parts.len();
        // The middle group: one ring or chain, one atom or a group of the table
        // ("4,4′-oxydiphenyl"), or one with like arms: "[oxydi(4,1-phenylene)]bis(oxyl)".
        let mut words: Vec<String> = centre_prefix(d, &centre, &core_sites).into_iter().collect();
        words.extend(match centre[..] {
            [c] => central_word(d.atoms[c].el, k),
            [a, b] if k == 2 && core_sites[0] != core_sites[1] && matches!(d.atoms[a].el, 8 | 16 | 34 | 52) && d.atoms[a].el == d.atoms[b].el => pair_word(d.atoms[a].el).map(str::to_string),
            _ => table_centre(d, &centre, &core_sites).or_else(|| one_atom_centre(d, &centre, &core_sites)),
        });
        for arm in (1..=((centre.len() - 1) / k).min(16)).rev() {
            words.extend(composite_prefix(d, &centre, &core_sites, arm, 0));
        }
        words.extend(ring_arm_prefixes(d, &centre, &core_sites));
        // (On the methyl of a benzyl group with more on it, the parent is methane: "(1,4-
        // phenylene)bis(phenylmethyl)", P-29.6.2.1.)
        let unit = match unit_names[0].0.as_str() {
            "benzyl" => ("phenylmethyl".to_string(), false),
            _ => unit_names[0].clone(),
        };
        let one_atom = on_one_atom(&unit.0);
        if one_atom && nb.iter().any(|&a| !is_centre(a)) {
            continue;
        }
        let places = |p: &Vec<usize>, foot: usize| p.iter().filter(|&&a| a == foot || d.implicit_h(a) > 0).count();
        let numbered = !one_atom && parts.iter().zip(&nb).any(|(p, &foot)| places(p, foot) > 1);
        let size = parts[0].len();
        if let Some(n) = words.iter().find_map(|w| assembled(d, w, &unit, k, numbered, size)) {
            return Some(n);
        }
    }
    None
}

/// The name of `k` radicals with the name `unit` on a middle group with the name `core_text`,
/// if it reads back. A unit with a hydrogen at more than one atom, `numbered`, needs the number
/// of the one that the bond took: "4,4′-(ethane-1,2-diyl)diphenyl", as in
/// "2,2′-(1,3-phenylene)di(propan-2-ylium)" (P-15.3.1, P-73.5.1.1); it has `size` atoms.
fn assembled(d: &Doc, core_text: &str, unit: &(String, bool), k: usize, numbered: bool, size: usize) -> Option<String> {
    // (On an acyl group it is no suffix: "butanedioylbis(azanide)", P-72.5.1.1.)
    let acyl = acid_of_acyl(core_text, k).is_some();
    let azanide = ("azanide".to_string(), true);
    let (unit, suffix_word) = if acyl && unit.0 == "aminide" { &azanide } else { unit };
    // "di" where the unit's own word leaves no doubt, "bis" where it would read as another
    // group: a word taken from a suffix ("dioxyl" is a peroxide chain, "diaminyl" a chain
    // of two nitrogens) and a word that begins with a multiplier of its own ("disulfanyl")
    // are the ones the book writes with "bis".
    // "Di" where the multiplier could not be taken for part of the unit's own name, "bis"
    // where it could (P-16.3.2): "dioxyl" would be a peroxide chain, "diphosphanide" the
    // anion of diphosphane, "didisulfanyl" a doubling of a word that counts already. A unit
    // named as a substituent group takes "di", and so does one with a locant of its own,
    // which is then enclosed all the same ("di(propan-2-ylium)").
    let locant = unit.contains(|c: char| c.is_ascii_digit());
    let group = crate::iupac::read_radical_any(unit).is_some();
    let plain = locant || (!suffix_word && group && !crate::rules::MULT[2..].iter().any(|m| !m.is_empty() && unit.starts_with(m)));
    // (One with groups of its own takes "bis" as any such group does: "2,2′-(1,4-phenylene)
    // bis(2-methylpropyl)", P-16.3.5.)
    let own_groups = crate::iupac::split_descriptors(unit).1.starts_with(|c: char| c.is_ascii_digit()) || (group && !suffix_word && !locant && crate::iupac::takes_bis(unit));
    let plain = plain && !own_groups;
    let mult = if plain { crate::rules::MULT.get(k).copied()? } else { crate::rules::MULT_COMPLEX.get(k).copied()? };
    let unit = if plain && !locant && !crate::iupac::numeral_word(unit) { unit.clone() } else { format!("({unit})") };
    // (A middle group in one word has no marks of its own.)
    let one_word = core_text.chars().all(|c| c.is_ascii_lowercase()) && !acyl_with_groups(core_text) && !one_atom_with_groups(core_text);
    let core = if one_word { core_text.to_string() } else { format!("({core_text})") };
    let same = |cand: &String| crate::names::name_to_structure(cand).is_some_and(|b| crate::iupac::same_with_dots(&b, d));
    if !numbered {
        return Some(crate::iupac::nest_enclosures(&format!("{core}{mult}{unit}"))).filter(same);
    }
    // (On the nitrogen of an amine's radical: "N,N′-(1,4-phenylene)dimethanaminyl", P-71.3.2.)
    let nitrogen = unit.trim_end_matches(')').ends_with("aminyl").then(|| "N".to_string());
    nitrogen
        .into_iter()
        .chain((1..=size.min(20)).map(|l| l.to_string()))
        .map(|l| {
            let list: Vec<String> = (0..k).map(|i| with_primes(&l, i)).collect();
            crate::iupac::nest_enclosures(&format!("{}-{core}{mult}{unit}", list.join(",")))
        })
        .find(same)
}

/// Reads an assembly of parent radicals: "(cyclobutane-1,3-diyl)bis(peroxyl)" — the central
/// group's prefix says the parent and where the units go, and each unit is the radical of that
/// name with the bond to the centre in place of one of its hydrogens.
pub(crate) fn read_radical_assembly(name: &str) -> Option<String> {
    let acyl = || {
        let at = name.chars().take_while(char::is_ascii_lowercase).count();
        let core = ["bis", "tris", "tetrakis"].iter().find_map(|m| name[..at].strip_suffix(m))?;
        (2..=4).any(|k| acid_of_acyl(core, k).is_some()).then(|| (core, &name[core.len()..]))
    };
    let (core_text, rest) = enclosed(name).or_else(acyl)?;
    let (k, unit_text) = [2usize, 3, 4].into_iter().find_map(|k| {
        let plain = rest.strip_prefix(crate::rules::MULT.get(k).copied()?);
        let complex = rest.strip_prefix(crate::rules::MULT_COMPLEX.get(k).copied()?).and_then(|r| enclosed(r).filter(|(_, after)| after.is_empty()).map(|(inner, _)| inner));
        complex.or(plain).map(|u| (k, u))
    })?;
    if unit_text.is_empty() {
        return None;
    }
    // The book's own word for a unit in a multiplied name, back to the name it bears alone.
    let unit_text = ASSEMBLY_WORDS.iter().find(|w| w.1 == unit_text).map_or(unit_text, |w| w.0);
    // (The unit first: a centre costs far more to read.)
    let unit = match crate::iupac::read_radical_any(unit_text) {
        Some(smi) => crate::formats::parse_smiles(&smi).ok()?,
        None => crate::names::name_to_structure(unit_text)?,
    };
    let dot = (0..unit.atoms.len()).find(|&a| unit.atoms[a].radical != 0 || unit.atoms[a].charge != 0)?;
    let own = !crate::smallacids::off() && on_one_atom(unit_text) && unit.implicit_h(dot) > 0;
    let foot = if own { dot } else { radical_foot(&unit, dot)? };
    // (Or a middle group of several parts: "[oxydi(4,1-phenylene)]bis(oxyl)".)
    let (parent, places) = centre_from_prefix(core_text, k).or_else(|| if is_joined(core_text, k) { joined_group(core_text, k) } else { None })?;
    let mut out = parent;
    for &p in &places {
        let off = out.atoms.len();
        for a in &unit.atoms {
            out.atoms.push(a.clone());
        }
        for b in &unit.bonds {
            let mut nb = b.clone();
            nb.a += off;
            nb.b += off;
            out.bonds.push(nb);
        }
        let h = out.implicit_h(off + foot).max(1) as u8;
        out.atoms[off + foot].hydrogens = Some(h - 1);
        out.add_bond(p, off + foot, 1, Default::default())?;
    }
    Some(crate::formats::write_smiles(&out))
}

/// What an opening enclosing mark holds, and what follows its matching close.
pub(crate) fn enclosed(text: &str) -> Option<(&str, &str)> {
    let open = text.chars().next().filter(|c| "([{".contains(*c))?;
    let close = match open {
        '(' => ')',
        '[' => ']',
        _ => '}',
    };
    let mut depth = 0i32;
    for (i, c) in text.char_indices() {
        if "([{".contains(c) {
            depth += 1;
        } else if ")]}".contains(c) {
            depth -= 1;
            if depth == 0 {
                return (c == close).then_some((&text[open.len_utf8()..i], &text[i + c.len_utf8()..]));
            }
        }
    }
    None
}

/// A unit's name out of its marks. An ester's words are no unit: "cyclohexane-1,4-diylbis(
/// methylene) dinonanoate" and "1,4-phenylenedimethylene diacetate" are esters of a diol.
fn unit_of(text: &str) -> Option<&str> {
    match enclosed(text) {
        Some((unit, "")) => Some(unit),
        Some((_, rest)) if rest.starts_with(' ') && rest != " acid" => None,
        _ if text.contains(' ') && text.ends_with(['e', ')', ']', '}']) && text.trim_end_matches([')', ']', '}']).ends_with("ate") => None,
        _ => Some(text),
    }
}

/// The structure a polyvalent prefix such as "benzene-1,3,5-triyl" means, with the atoms that
/// carry the free valences: those whose own marked name gives the prefix back, so that the
/// reader and the namer agree.
fn centre_from_prefix(central: &str, k: usize) -> Option<(Doc, Vec<usize>)> {
    // (An assembly's composite locants are compared as primed ones.)
    if let Some(primed) = crate::assembly::with_primes(central) {
        return centre_from_prefix(&primed, k);
    }
    if let Some(r) = one_atom_from_prefix(central, k) {
        return Some(r);
    }
    if let (Some(p), 2) = (DOUBLE_PAIRS.iter().find(|p| central.strip_suffix("diyl").is_some_and(|h| h.eq_ignore_ascii_case(p.1))), k) {
        return Some((centre_doc(p.2)?, vec![0, 1]));
    }
    if central == "methylene" && k == 2 {
        return Some((centre_doc("C")?, vec![0, 0]));
    }
    // The older words of chains and of benzene: "N,N′-ethylenebis(stearamide)", "4,4′-trimethylene-
    // dipiperidine", "N,N′-(p-phenylene)bis(…)".
    if let (Some(n), 2) = (OLDER_CHAINS.iter().position(|w| central.eq_ignore_ascii_case(w)), k) {
        return Some((centre_doc(&"C".repeat(n + 2))?, vec![0, n + 1]));
    }
    if let (Some((_, new)), 2) = ([("p-phenylene", "1,4-phenylene"), ("m-phenylene", "1,3-phenylene"), ("o-phenylene", "1,2-phenylene")].iter().find(|w| central.eq_ignore_ascii_case(w.0)), k) {
        return centre_from_prefix(new, k);
    }
    if let Some(r) = acyl_from_prefix(central, k) {
        return Some(r);
    }
    // "1,4-phenylene" says the same as "benzene-1,4-diyl" (P-15.3.1.2.1.1).
    if let Some(benzene) = phenylene_as_benzene(central) {
        return centre_from_prefix(&benzene, k);
    }
    // "butanediamido": the diamide, with a unit on each nitrogen.
    if let (Some(stem), 2) = (central.strip_suffix("amido").filter(|h| h.ends_with("di") || h.ends_with("dicarbox")), k) {
        let doc = crate::names::name_to_structure(&format!("{stem}amide"))?;
        let amide: Vec<usize> = (0..doc.atoms.len())
            .filter(|&n| doc.atoms[n].el == 7 && doc.implicit_h(n) == 2 && doc.neighbors(n).into_iter().any(|c| doc.neighbors(c).into_iter().any(|o| doc.atoms[o].el == 8 && doc.find_bond(c, o).is_some_and(|x| doc.bonds[x].order == 2))))
            .collect();
        return (amide.len() == 2 && doc.fragments().len() == 1).then_some((doc, amide));
    }
    // "phenylmethylene", "bis(4-carboxyphenyl)methylene", "(ethylsulfanyl)methanetriyl": one
    // carbon atom with groups of its own. The groups are read on a silicon atom, which is
    // found again whatever they are, and that atom is then the carbon.
    if let Some(groups) = [(2, "methylene"), (3, "methanetriyl")].iter().find(|w| w.0 == k).and_then(|w| central.strip_suffix(w.1)).filter(|g| !g.is_empty()) {
        for (hydride, el) in [("silane", 14u8), ("germane", 32)] {
            let Some(mut doc) = crate::names::name_to_structure(&format!("{groups}{hydride}")) else { continue };
            let at: Vec<usize> = (0..doc.atoms.len()).filter(|&a| doc.atoms[a].el == el).collect();
            let [a] = at[..] else { continue };
            doc.atoms[a].el = 6;
            doc.atoms[a].hydrogens = None;
            if doc.fragments().len() == 1 && doc.implicit_h(a) >= k as i32 {
                return Some((doc, vec![a; k]));
            }
        }
        return None;
    }
    if central == "benzenehexayl" && !crate::smallacids::off() {
        return centre_from_prefix(ALL_OF_BENZENE, k);
    }
    let ending = ENDINGS.get(k)?;
    let head = central.strip_suffix(ending)?.trim_end_matches('-');
    let digits = |t: &str| t.chars().all(|c| c.is_ascii_digit() || c == ',' || "′″‴".contains(c));
    let (parent_text, locants) = match head.rfind('-') {
        Some(j) if digits(&head[j + 1..]) && !head[j + 1..].is_empty() => (&head[..j], head[j + 1..].to_string()),
        // "ethenyl(methyl)silanediyl": every unit on the one silicon atom.
        _ if k >= 2 && ["silane", "germane", "stannane", "plumbane"].iter().any(|w| head.ends_with(w)) => {
            let parent = crate::names::name_to_structure(head)?;
            let at: Vec<usize> = (0..parent.atoms.len()).filter(|&a| matches!(parent.atoms[a].el, 14 | 32 | 50 | 82)).collect();
            let [a] = at[..] else { return None };
            if parent.implicit_h(a) < k as i32 {
                return None;
            }
            return Some((parent, vec![a; k]));
        }
        _ if crate::iupac::sites_and_added(head).is_some_and(|x| !x.2.is_empty()) => return with_hydrogen_in_front(central, head, k),
        _ => return None,
    };
    centre_on_parent(central, parent_text, &locants, k).or_else(|| with_hydrogen_in_front(central, head, k))
}

/// A prefix that says apart what hydrogen goes with its free valences, "quinazoline-1,3(2H,4H)-
/// diyl", or leaves out that of the places themselves, "2,3-dihydroquinoxaline-1,4-diyl"
/// (P-32.2.3): its parent is read with all of it in front.
fn with_hydrogen_in_front(central: &str, head: &str, k: usize) -> Option<(Doc, Vec<usize>)> {
    crate::iupac::sites_as_hydro(&format!("{head}-")).into_iter().find_map(|h| {
        let (parent, locants) = h.trim_end_matches('-').rsplit_once('-')?;
        centre_on_parent(central, parent, locants, k)
    })
}

/// The structure and the places of a prefix, from its parent and the locants.
fn centre_on_parent(central: &str, parent_text: &str, locants: &str, k: usize) -> Option<(Doc, Vec<usize>)> {
    if locants.split(',').count() != k || parent_text.is_empty() {
        return None;
    }
    // With marks for its configuration a prefix is what it is without them, and its places are
    // counted as the marks are: "2,3-" of norbornane could be 5,6 by another numbering.
    let plain = crate::iupac::without_tags(parent_text);
    if plain != parent_text {
        let (doc, places) = centre_on_parent(&crate::iupac::without_tags(central), &plain, locants, k)?;
        if let Some(x) = marked_parent(parent_text, locants, k, None).filter(|x| crate::names::matched_atoms(&x.0, &doc).is_some()) {
            return Some(x);
        }
        return crate::names::name_to_structure(parent_text).filter(|t| crate::iupac::atom_for_atom(t, &doc)).map(|t| (t, places));
    }
    let spellings = crate::names::respelled_count();
    let parent = crate::names::name_to_structure(parent_text)?;
    if parent.fragments().len() != 1 {
        return None;
    }
    // A parent read in another spelling than its own ("di-p-tolyl…") is not written as the
    // prefix made here is, letter for letter, whichever atoms are chosen: no search for it.
    let search = crate::names::respelled_count() == spellings;
    let all: Vec<usize> = (0..parent.atoms.len()).collect();
    let free: Vec<usize> = all.iter().copied().filter(|&a| parent.implicit_h(a) >= 1).collect();
    // The two spellings of the divalent benzene group answer to each other.
    // (Which enclosing marks a group inside the prefix has says nothing: a name read with its
    // descriptors taken off keeps the square brackets that stood around them.)
    // (Adamantane and cubane are read by their long names, and named by the short ones.)
    let short = |p: &str| p.replace("benzenehexayl", ALL_OF_BENZENE).replace("tricyclo[3.3.1.1³,⁷]decan", "adamantan").replace("pentacyclo[4.2.0.0²,⁵.0³,⁸.0⁴,⁷]octan", "cuban");
    let canon = |p: &str| short(&crate::assembly::with_primes(p).or_else(|| phenylene_as_benzene(p)).unwrap_or_else(|| p.to_string())).replace(['[', '{'], "(").replace([']', '}'], ")").replace('‴', "′′′").replace('″', "′′").replace('\'', "′").replace("-(", "(");
    // (The places of groups alike in any order: "2′,3,3″-trimethyl" is "3,2′,3″-trimethyl".
    // Nor does it say anything how like groups are counted: "didodecyl", "di(dodecyl)".)
    let canon = |p: &str| sorted_locants(&one_multiplier(&canon(p)));
    // (A mark for a configuration is no word of the prefix.)
    let wanted = canon(&crate::iupac::without_tags(central));
    // (A configuration that the marked centre leaves unspecified is no part of the prefix.)
    // (Nor does it matter from which end the rings of an assembly are counted:
    // "2′-methyl[1,1′-biphenyl]-3,3′-diyl".)
    let other_way = crate::assembly::turned(&wanted).map(|t| sorted_locants(&t));
    let given_as = |pick: &[usize]| {
        centre_prefix(&parent, &all, pick).is_some_and(|p| {
            let p = canon(&crate::iupac::without_unspecified(&p).unwrap_or(p));
            p.eq_ignore_ascii_case(&wanted) || other_way.as_ref().is_some_and(|w| p.eq_ignore_ascii_case(w))
        })
    };
    // (Or with all the hydrogen in front: "1,2,3,4-tetrahydroquinoxaline-1,4-diyl".)
    let same = |pick: &[usize]| {
        given_as(pick) || pick.iter().any(|&a| valence_needs_hydrogen(&parent, a, 2)) && {
            let before = HYDRO_IN_FRONT.with(|h| h.replace(true));
            let found = given_as(pick);
            HYDRO_IN_FRONT.with(|h| h.set(before));
            found
        }
    };
    // Only the choices that repeat an atom where the locants repeat one are worth a naming
    // ("1,1,1" is one atom three times, "1,2" two atoms).
    let shape = |keys: Vec<String>| {
        let mut seen: Vec<(String, usize)> = Vec::new();
        for k in keys {
            match seen.iter_mut().find(|x| x.0 == k) {
                Some(x) => x.1 += 1,
                None => seen.push((k, 1)),
            }
        }
        let mut counts: Vec<usize> = seen.into_iter().map(|x| x.1).collect();
        counts.sort();
        counts
    };
    let wanted_shape = shape(locants.split(',').map(str::to_string).collect());
    let picks = || -> Vec<Vec<usize>> {
        if wanted_shape.len() == 1 {
            return free.iter().filter(|&&a| parent.implicit_h(a) >= k as i32).map(|&a| vec![a; k]).take(60).collect();
        }
        combinations(&free, k).into_iter().filter(|pick| shape(pick.iter().map(|a| a.to_string()).collect()) == wanted_shape).take(120).collect()
    };
    // The parent's own numbering usually answers it outright; only then is every choice of
    // atoms tried, which costs a naming each.
    let numbering = crate::iupac::with_unit_locants(|| crate::iupac::structure_to_name_raw(&parent)).map(|x| x.1).unwrap_or_default();
    let numbering: Vec<(usize, String)> = numbering.into_iter().map(|(a, l)| (a, crate::assembly::primed(&l).unwrap_or(l))).collect();
    let plain = |l: &str| l.replace('‴', "′′′").replace('″', "′′").replace('\'', "′");
    let direct: Option<Vec<usize>> = locants.split(',').map(plain).map(|l| numbering.iter().find(|(_, v)| plain(v) == l).map(|(a, _)| *a)).collect();
    // Whichever atoms are chosen, the prefix is made of the same words, in one order or
    // another (the indicated hydrogen apart): where the prefix made for one choice has other
    // letters than this one ("dioctylpentane-1,5-diyl", which says no place for its groups),
    // no choice gives it, and the search is not made.
    let letters = |t: &str| {
        let mut v: Vec<char> = crate::iupac::without_descriptors(t).chars().filter(|c| c.is_ascii_alphabetic() && !matches!(c, 'h' | 'H')).map(|c| c.to_ascii_lowercase()).collect();
        v.sort_unstable();
        v
    };
    let words_agree = || {
        let sample = direct.clone().or_else(|| picks().into_iter().next());
        sample.and_then(|p| centre_prefix(&parent, &all, &p)).map_or(true, |p| letters(&canon(&p)) == letters(&wanted))
    };
    // What the name says word for word, for a centre the namer writes no prefix for: one with a
    // group of its own that is cited as a suffix ("2-amino-1,4-phenylene",
    // "4-(phosphonomethyl)-…-1,7-diyl").
    let mut literal: Option<(Doc, Vec<usize>)> = None;
    let found = match direct.clone().filter(|p| same(p)) {
        Some(p) => Some(p),
        None => {
            // The locants are those of the parent the prefix itself names, which need not be
            // the one the compound's own name is built on ("1-(4-chlorophenyl)ethene"): they
            // are read with a marker at each.
            if let Some((doc, places)) = marked_parent(parent_text, &locants, k, None) {
                let whole: Vec<usize> = (0..doc.atoms.len()).collect();
                let given = centre_prefix(&doc, &whole, &places).map(|p| canon(&crate::iupac::without_unspecified(&p).unwrap_or(p)));
                // (Where the hydrogen of a ring is cited says nothing of the places: "2-oxo-1,3-
                // dihydro-2H-benzimidazole-1,3-diyl", "6-oxo-1,6-dihydropyridine-1,3-diyl".)
                if given.as_ref().is_some_and(|p| p.eq_ignore_ascii_case(&wanted) || without_hydrogen(p) == without_hydrogen(&wanted)) {
                    return Some((doc, places));
                }
                // The places are these and no others where the two prefixes differ in their
                // stereodescriptors alone: the prefix cites a configuration that the centre
                // by itself does not have, and no other choice of atoms gives it one.
                let bare = |t: &str| crate::iupac::without_descriptors(t).to_ascii_lowercase();
                if given.as_ref().is_some_and(|p| bare(p) == bare(&wanted)) {
                    return None;
                }
                // ("Isopropyl" and its kin are other words for the groups than the ones written here.)
                let other_words = ["amino", "hydroxy", "phosph", "sulfanyl", "carb", "sulf", "isopropyl", "isobutyl", "sec-butyl", "neopentyl", "isopentyl", "tolyl", "isobenzofuran", "isobenzothiophen", "indolin", "indan", "chroman"].iter().any(|w| wanted.contains(w));
                // ("2-oxo-1,2-dihydropyridine-1,5-diyl": the same words with other numbers.)
                let same_words = || given.as_ref().is_some_and(|p| letters(&without_hydrogen(p)) == letters(&without_hydrogen(&wanted)));
                if (other_words || same_words()) && bare(&wanted) == wanted.to_ascii_lowercase() {
                    literal = Some((doc, places));
                }
            }
            // (Then the name has said where the units go, and no search can say it better.)
            if literal.is_some() {
                return literal;
            }
            // Trying every choice of atoms costs a naming each, so it is only worth it on a
            // small parent; on a large one the numbering above is the only answer.
            if parent.atoms.len() <= 24 && search && words_agree() { picks().into_iter().find(|pick| same(pick)) } else { None }
        }
    };
    // A prefix numbered with its free valences among the substituents
    // ("1,1,1-trifluoropropane-2,3-diyl", "1-methylbenzene-2,4-diyl") is not the one the rules
    // give, but it says plainly where the units go: it is read by the same search.
    let places = match found {
        Some(p) => p,
        None if search && parent_text.contains(|c: char| c.is_ascii_digit()) && parent.atoms.len() <= 24 && words_agree() => {
            MARKER_NUMBERING.with(|m| m.set(true));
            let old = direct.filter(|p| same(p)).or_else(|| picks().into_iter().find(|pick| same(pick)));
            MARKER_NUMBERING.with(|m| m.set(false));
            match old {
                Some(p) => p,
                None => return literal,
            }
        }
        None => return literal,
    };
    Some((parent, places))
}

/// A prefix without what it says of the hydrogen of its rings, for comparing two spellings:
/// "2-oxo-1H-benzimidazole-1,3(2H)-diyl" and "2-oxo-2,3-dihydro-1H-benzimidazole-1,3-diyl" are
/// both "2oxobenzimidazole1,3diyl".
fn without_hydrogen(p: &str) -> String {
    let place = |l: &str| l.strip_suffix(['H', 'h']).is_some_and(|x| x.starts_with(|c: char| c.is_ascii_digit()) && x.chars().all(|c| c.is_ascii_alphanumeric() || "′″".contains(c)));
    let mut out: Vec<String> = Vec::new();
    for part in p.split('-') {
        let mut text = part.to_string();
        // "1(2H)", "1(2H),5".
        while let Some((from, to)) = text.rfind('(').and_then(|a| text[a..].find(')').map(|b| (a, a + b))).filter(|&(a, b)| text[a + 1..b].split(',').all(place)) {
            text.replace_range(from..=to, "");
        }
        if !text.is_empty() && text.split(',').all(place) {
            continue;
        }
        let hydro = text.find("hydro").filter(|&h| crate::rules::MULT.iter().skip(2).any(|m| *m == &text[..h]));
        if let Some(h) = hydro {
            if out.last().is_some_and(|l| l.starts_with(|c: char| c.is_ascii_digit())) {
                out.pop();
            }
            text.replace_range(..h + "hydro".len(), "");
        }
        if !text.is_empty() {
            out.push(text);
        }
    }
    out.concat().to_ascii_lowercase()
}

/// The parent a polyvalent prefix names, read with a halogen at each of its locants: the
/// structure without those markers, and the atoms they were on. With a configuration, the
/// places the markers stood in as well.
fn marked_parent(parent: &str, locants: &str, k: usize, desc: Option<&str>) -> Option<(Doc, Vec<usize>)> {
    marked_parent_at(parent, locants, k, desc).map(|x| (x.0, x.1))
}

fn marked_parent_at(parent: &str, locants: &str, k: usize, desc: Option<&str>) -> Option<(Doc, Vec<usize>, Vec<egui::Pos2>)> {
    let (word, el) = [("bromo", 35u8), ("iodo", 53), ("chloro", 17)].into_iter().find(|w| !parent.contains(w.0))?;
    // (Marks for the configuration of the parent stay at the front of the name.)
    let marks = parent.len() - parent.trim_start_matches(|c: char| crate::iupac::without_tags(&c.to_string()).is_empty()).len();
    let (marks, parent) = parent.split_at(marks);
    let sep = if parent.starts_with(|c: char| c.is_ascii_digit() || "([{".contains(c)) { "-" } else { "" };
    let front = desc.map(|x| format!("({x})-")).unwrap_or_default();
    let name = format!("{front}{marks}{locants}-{}{word}{sep}{parent}", crate::rules::MULT.get(k).copied()?);
    let full = crate::names::name_to_structure(&name)?;
    let markers: Vec<usize> = (0..full.atoms.len()).filter(|&a| full.atoms[a].el == el && full.neighbors(a).len() == 1).collect();
    if markers.len() != k || full.fragments().len() != 1 {
        return None;
    }
    let keep: Vec<usize> = (0..full.atoms.len()).filter(|a| !markers.contains(a)).collect();
    let places: Vec<usize> = markers.iter().map(|&m| keep.iter().position(|&x| x == full.neighbors(m)[0])).collect::<Option<_>>()?;
    let pos: Vec<egui::Pos2> = markers.iter().map(|&m| full.atoms[m].pos).collect();
    let out = full.extract(&crate::doc::Selection { atoms: keep.iter().copied().collect(), ..Default::default() });
    Some((out, places, pos))
}

/// A central group as its table writes it: "[SiH2]" there is a silicon atom with two places to
/// fill, no compound with two free valences.
fn centre_doc(smi: &str) -> Option<Doc> {
    let mut d = crate::formats::parse_smiles(smi).ok()?;
    for a in d.atoms.iter_mut().filter(|a| matches!(a.el, 5 | 14 | 15 | 32 | 33)) {
        a.radical = 0;
    }
    Some(d)
}

/// The core of a composite central group, with the atoms the arms sit on.
fn core_structure(text: &str, k: usize) -> Option<(Doc, Vec<usize>)> {
    let t = match enclosed(text) {
        Some((inner, "")) => inner,
        // (A configuration in front is no enclosing mark of the whole.)
        Some(_) => text,
        None => text.trim_start_matches(['(', '[', '{']).trim_end_matches([')', ']', '}']),
    };
    if let Some((_, smi, sites)) = CENTRES.iter().find(|c| c.0.eq_ignore_ascii_case(t) && c.2.len() == k) {
        return Some((centre_doc(smi)?, sites.to_vec()));
    }
    centre_from_prefix(t, k)
}

/// The chain an arm's name describes, read from the core outwards: its structure, the atoms
/// of the way through it in order (the first sits on the core, the last carries the unit), and
/// whether its last atom is joined to the unit by a double bond.
fn arm_structure(text: &str) -> Option<(Doc, Vec<usize>, bool)> {
    let symbol = |el: u8| match el {
        5 => Some("B"),
        6 => Some("C"),
        7 => Some("N"),
        8 => Some("O"),
        16 => Some("S"),
        34 => Some("[Se]"),
        52 => Some("[Te]"),
        _ => None,
    };
    let atom = |sym: &str| crate::formats::parse_smiles(sym).ok();
    let mut out: Option<Doc> = None;
    let mut way: Vec<usize> = Vec::new();
    // Puts a piece on the end, joined by a bond of the given order.
    let put = |out: &mut Option<Doc>, way: &mut Vec<usize>, piece: Doc, path: &[usize], order: u8| -> Option<()> {
        match out {
            None => {
                way.extend(path.iter().copied());
                *out = Some(piece);
            }
            Some(doc) => {
                let off = doc.atoms.len();
                doc.atoms.extend(piece.atoms.iter().cloned());
                for b in &piece.bonds {
                    let mut nb = b.clone();
                    nb.a += off;
                    nb.b += off;
                    doc.bonds.push(nb);
                }
                let tail = *way.last()?;
                doc.add_bond(tail, off + *path.first()?, order, Default::default())?;
                way.extend(path.iter().map(|x| x + off));
            }
        }
        Some(())
    };
    let mut rest = text;
    // The first atom of an imine pair has been written and waits for the second.
    let mut open = false;
    // The next atom is joined by a double bond.
    let mut double = false;
    while !rest.is_empty() {
        if let Some((word, sym)) = [("azanylylidene", "N"), ("methanylylidene", "C")].into_iter().find(|w| rest.starts_with(w.0)) {
            put(&mut out, &mut way, atom(sym)?, &[0], if double { 2 } else { 1 })?;
            // (The last word of an arm, with no partner: its double bond goes to the unit.)
            double = !open && rest.len() > word.len();
            open = !open;
            rest = &rest[word.len()..];
            continue;
        }
        if open {
            return None;
        }
        // A ring in the arm: "4,1-phenylene", after a hyphen when letters stand before it
        // ("oxy-2,1-phenylene"); the first locant is the one towards the core.
        if out.is_some() {
            if let Some(r) = rest.strip_prefix('-').filter(|r| r.starts_with(|c: char| c.is_ascii_digit())) {
                rest = r;
            }
        }
        if let Some(at) = rest.find("-phenylene") {
            if let Some((a, b)) = rest[..at].split_once(',') {
                let digits = |x: &str| !x.is_empty() && x.chars().all(|c| c.is_ascii_digit());
                if digits(a) && digits(b) {
                    let (piece, path) = arm_part(&format!("benzene-{a},{b}-diyl"))?;
                    put(&mut out, &mut way, piece, &path, 1)?;
                    rest = &rest[at + "-phenylene".len()..];
                    continue;
                }
            }
        }
        // The nitrogen that ends a nitrilo arm; "azanetriyl" says the same (P-35.2.1).
        if let Some((word, sym)) = [("nitrilo", "N"), ("azanetriyl", "N"), ("phosphanetriyl", "P"), ("arsanetriyl", "[As]")].into_iter().find(|w| rest == w.0) {
            put(&mut out, &mut way, atom(sym)?, &[0], 1)?;
            rest = &rest[word.len()..];
            continue;
        }
        // A part in marks of its own: a chain with groups on it, or one named by replacement,
        // "(1-fluoroethane-2,1-diyl)", "(3,6,9,12-tetraoxatetradecane-14,1-diyl)".
        // (Or a plain part written in marks: "oxy(3,1-phenylene)oxy", "4,1-phenylene(oxy)".)
        if rest.starts_with(['(', '[', '{']) {
            let (inner, after) = enclosed(rest)?;
            let (piece, path) = arm_part(inner).or_else(|| arm_structure(inner).filter(|x| !x.2).map(|x| (x.0, x.1)))?;
            put(&mut out, &mut way, piece, &path, 1)?;
            rest = after;
            continue;
        }
        // A run of like chalcogen atoms: "peroxy", "disulfanediyl", "trisulfanediyl".
        let run = [("peroxy".to_string(), 8u8, 2usize)].into_iter().chain((2..=8).flat_map(|n| {
            [("oxidanediyl", 8u8), ("sulfanediyl", 16), ("selanediyl", 34), ("tellanediyl", 52)].into_iter().map(move |(stem, el)| (format!("{}{stem}", crate::rules::MULT[n]), el, n))
        }));
        if let Some((word, el, n)) = run.into_iter().find(|w| rest.starts_with(w.0.as_str())) {
            for _ in 0..n {
                put(&mut out, &mut way, atom(symbol(el)?)?, &[0], 1)?;
            }
            rest = &rest[word.len()..];
            continue;
        }
        if let Some(&(word, el, _)) = ARM_WORDS.iter().find(|w| rest.starts_with(w.0)) {
            put(&mut out, &mut way, atom(symbol(el)?)?, &[0], 1)?;
            rest = &rest[word.len()..];
            continue;
        }
        // One atom with others on it, which the way goes through: "carbonyloxy", "sulfonyl".
        const THROUGH: [(&str, &str); 7] = [("carbonyl", "C=O"), ("carbonothioyl", "C=S"), ("sulfonyl", "S(=O)=O"), ("sulfinyl", "S=O"), ("methanediyl", "C"), ("silanediyl", "[SiH2]"), ("imino", "N")];
        if let Some(&(word, smi)) = THROUGH.iter().find(|w| rest.starts_with(w.0)) {
            let mut piece = atom(smi)?;
            piece.atoms[0].hydrogens = None;
            put(&mut out, &mut way, piece, &[0], 1)?;
            rest = &rest[word.len()..];
            continue;
        }
        // "tetradecane-14,1-diyl": a plain chain, numbered from the unit's end.
        let mut hit = None;
        for (n, stem) in crate::rules::STEMS.iter().enumerate() {
            if n >= 2 && !stem.is_empty() && rest.starts_with(&format!("{stem}ane-{n},1-diyl")) {
                hit = Some((n, format!("{stem}ane-{n},1-diyl").len()));
            }
        }
        if let Some((n, used)) = hit {
            for _ in 0..n {
                put(&mut out, &mut way, atom("C")?, &[0], 1)?;
            }
            rest = &rest[used..];
            continue;
        }
        // A ring with its two free valences, and more of the arm after it: "pyridine-5,2-diyloxy".
        if let Some(at) = rest.find("-diyl").filter(|at| at + 5 < rest.len()) {
            if let Some((piece, path)) = arm_part(&rest[..at + 5]) {
                put(&mut out, &mut way, piece, &path, 1)?;
                rest = &rest[at + 5..];
                continue;
            }
        }
        // What is left is one part with groups of its own, written without marks because it
        // is the whole arm: "1-fluoroethane-2,1-diyl".
        let (piece, path) = arm_part(rest)?;
        put(&mut out, &mut way, piece, &path, 1)?;
        rest = "";
    }
    let out = out?;
    (!way.is_empty()).then_some((out, way, open))
}

/// One part of an arm that is a name of its own: a carbon atom with groups, "phenylmethylene",
/// or a chain with its two free valences, "1-fluoroethane-2,1-diyl", the first locant being
/// the end towards the core. The structure, and the way through it from that end to the other.
fn arm_part(text: &str) -> Option<(Doc, Vec<usize>)> {
    if let Some(groups) = text.strip_suffix("methylene").filter(|g| !g.is_empty()) {
        let (doc, at) = centre_from_prefix(&format!("{groups}methylene"), 2)?;
        return Some((doc, vec![at[0]]));
    }
    // A nitrogen atom with a group: "methylazanediyl", "(2-hydroxyethyl)azanediyl".
    if let Some(group) = text.strip_suffix("azanediyl").filter(|g| !g.is_empty()) {
        let doc = crate::names::name_to_structure(&format!("{group}amine"))?;
        let on: Vec<usize> = (0..doc.atoms.len()).filter(|&a| doc.atoms[a].el == 7 && doc.neighbors(a).len() == 1 && doc.implicit_h(a) == 2).collect();
        let [n] = on[..] else { return None };
        return (doc.fragments().len() == 1).then_some((doc, vec![n]));
    }
    let head = text.strip_suffix("-diyl")?;
    let (parent, locants) = head.rsplit_once('-')?;
    let (inner, outer) = locants.split_once(',')?;
    if parent.is_empty() || ![inner, outer].iter().all(|l| !l.is_empty() && l.chars().all(|c| c.is_ascii_digit())) {
        return None;
    }
    // A group with no place said, "methylethane-2,1-diyl": it could be on either carbon atom,
    // and with a marker put before it ("1-iodomethyl…") it would be read into the chain.
    const LOOSE: [&str; 12] = ["methyl", "ethyl", "propyl", "butyl", "phenyl", "hydroxy", "methoxy", "chloro", "bromo", "fluoro", "iodo", "nitro"];
    if LOOSE.iter().any(|w| parent.strip_prefix(w).is_some_and(|r| r.starts_with(|c: char| c.is_ascii_lowercase()) && !r.starts_with("methane"))) {
        return None;
    }
    // A halogen at each end, two kinds the parent does not hold, so that the ends are told apart.
    let free: Vec<(&str, u8)> = [("bromo", 35u8), ("iodo", 53), ("chloro", 17), ("fluoro", 9)].into_iter().filter(|w| !parent.contains(w.0)).collect();
    let [(w1, e1), (w2, e2), ..] = free[..] else { return None };
    let sep = if parent.starts_with(|c: char| c.is_ascii_digit() || "([{".contains(c)) { "-" } else { "" };
    let full = crate::names::name_to_structure(&format!("{inner}-{w1}-{outer}-{w2}{sep}{parent}"))?;
    if full.fragments().len() != 1 {
        return None;
    }
    let marker = |el: u8| {
        let at: Vec<usize> = (0..full.atoms.len()).filter(|&a| full.atoms[a].el == el && full.neighbors(a).len() == 1).collect();
        match at[..] {
            [a] => Some(a),
            _ => None,
        }
    };
    let (m1, m2) = (marker(e1)?, marker(e2)?);
    let keep: Vec<usize> = (0..full.atoms.len()).filter(|&a| a != m1 && a != m2).collect();
    let place = |m: usize| keep.iter().position(|&x| x == full.neighbors(m)[0]);
    let (first, last) = (place(m1)?, place(m2)?);
    let doc = full.extract(&crate::doc::Selection { atoms: keep.iter().copied().collect(), ..Default::default() });
    // The way from one end to the other.
    let mut prev: std::collections::HashMap<usize, usize> = std::collections::HashMap::new();
    let mut queue = std::collections::VecDeque::from([first]);
    let mut seen: HashSet<usize> = HashSet::from([first]);
    while let Some(x) = queue.pop_front() {
        for y in doc.neighbors(x) {
            if seen.insert(y) {
                prev.insert(y, x);
                queue.push_back(y);
            }
        }
    }
    let mut path = vec![last];
    while *path.last()? != first {
        path.push(*prev.get(path.last()?)?);
    }
    path.reverse();
    Some((doc, path))
}

/// The enclosing marks that close at the end of a name: what stands before them, and what
/// they hold.
fn last_marks(text: &str) -> Option<(&str, &str)> {
    let close = text.chars().next_back().filter(|c| ")]}".contains(*c))?;
    let open = match close {
        ')' => '(',
        ']' => '[',
        _ => '{',
    };
    let mut depth = 0i32;
    for (i, c) in text.char_indices().rev() {
        if ")]}".contains(c) {
            depth += 1;
        } else if "([{".contains(c) {
            depth -= 1;
            if depth == 0 {
                return (c == open).then(|| (&text[..i], &text[i + c.len_utf8()..text.len() - close.len_utf8()]));
            }
        }
    }
    None
}

/// A group of several parts taken apart, for `k` free valences: its core, and the arm out from
/// each place of the core. The arms stand in marks after a multiplier, "oxydi(ethane-2,1-diyl)",
/// or, in names of the older kind, without them: "methylenedi-4,1-phenylene",
/// "oxydiethane-2,1-diyl", "1,4-phenylenedimethylene".
fn joined_parts(text: &str, k: usize) -> Option<(&str, &str)> {
    let (simple, complex) = (crate::rules::MULT.get(k).copied()?, crate::rules::MULT_COMPLEX.get(k).copied()?);
    if k < 2 {
        return None;
    }
    if let Some((head, arm)) = last_marks(text) {
        let core = head.strip_suffix(complex).or_else(|| head.strip_suffix(simple))?.trim_end_matches('-');
        return (!core.is_empty()).then_some((core, arm));
    }
    let links = ["yl", "ylene", "ylidene", "oxy", "thio", "imino", "nitrilo", ")", "]", "}"];
    text.match_indices(simple).map(|(p, _)| (&text[..p], text[p + simple.len()..].trim_start_matches('-'))).find(|(core, arm)| {
        let whole = |t: &str| t.matches(['(', '[', '{']).count() == t.matches([')', ']', '}']).count();
        // ("methylenedioxy" holds no arm out to another group.)
        links.iter().any(|w| core.ends_with(w)) && whole(core) && whole(arm) && ["diyl", "ylene", "methylene"].iter().any(|w| arm.ends_with(w)) && core_or_group(core, k).is_some()
    })
}

/// Whether a group's name is that of a core with arms, so that it must not be read as one word.
pub(crate) fn is_joined(text: &str, k: usize) -> bool {
    joined_parts(joint_front(text), k).is_some()
}

/// The core of a joined group: a central group of the table, a polyvalent prefix, one of the
/// older words for either, or a joined group itself.
pub(crate) fn core_or_group(core: &str, k: usize) -> Option<(Doc, Vec<usize>)> {
    let bare = match enclosed(core) {
        Some((inner, "")) => inner,
        _ => core,
    };
    let word = match bare {
        "thio" => "sulfanediyl",
        "dithio" => "disulfanediyl",
        "imino" => "azanediyl",
        "ethylene" => "ethane-1,2-diyl",
        "trimethylene" => "propane-1,3-diyl",
        "tetramethylene" => "butane-1,4-diyl",
        "hexamethylene" => "hexane-1,6-diyl",
        "ethylidene" => "ethane-1,1-diyl",
        "isopropylidene" | "1-methylethylidene" | "propan-2-ylidene" => "propane-2,2-diyl",
        "cyclohexylidene" => "cyclohexane-1,1-diyl",
        "p-phenylene" => "1,4-phenylene",
        "m-phenylene" => "1,3-phenylene",
        "o-phenylene" => "1,2-phenylene",
        x => x,
    };
    if joined_parts(word, k).is_some() { joined_group(word, k) } else { core_structure(word, k) }
}

/// The name of a joined group without the locants some names put before it: "2,2′-oxybis(ethane-
/// 2,1-diyl)" says with them where the arms sit on the core, which the arms' own locants say too.
fn joint_front(text: &str) -> &str {
    let t = match enclosed(text) {
        Some((inner, "")) => inner,
        _ => text,
    };
    let Some((locants, rest)) = t.split_once('-') else { return t };
    let primes = |l: &str| l.chars().map(|c| match c { '′' | '\'' | '’' => 1, '″' => 2, '‴' => 3, _ => 0 }).sum::<usize>();
    let number = |l: &str| l.trim_end_matches(['′', '\'', '’', '″', '‴']).to_string();
    let parts: Vec<&str> = locants.split(',').collect();
    let first = number(parts[0]);
    let same = parts.len() > 1 && !first.is_empty() && first.chars().all(|c| c.is_ascii_digit()) && parts.iter().enumerate().all(|(i, l)| number(l) == first && primes(l) == i);
    if same { rest } else { t }
}

/// A group of several parts with `k` free valences, as esters, carbamates and phosphonates
/// have it: a core with the same arm out from each of its places, one shell upon another
/// ("oxydi(ethane-2,1-diyl)", "[ethane-1,2-diylbis(oxy)]bis(ethane-2,1-diyl)",
/// "methylenedi-4,1-phenylene"). The structure, and the atoms that carry the free valences.
pub(crate) fn joined_group(text: &str, k: usize) -> Option<(Doc, Vec<usize>)> {
    let (core, arm) = joined_parts(joint_front(text), k)?;
    let (mut out, sites) = core_or_group(core, k)?;
    let (arm, way, double) = arm_structure(arm)?;
    if double || sites.len() != k {
        return None;
    }
    let mut ends = Vec::new();
    for &site in &sites {
        let off = out.atoms.len();
        out.atoms.extend(arm.atoms.iter().cloned());
        for b in &arm.bonds {
            let mut nb = b.clone();
            nb.a += off;
            nb.b += off;
            out.bonds.push(nb);
        }
        out.add_bond(site, off + *way.first()?, 1, Default::default())?;
        ends.push(off + *way.last()?);
    }
    Some((out, ends))
}

/// Builds a compound whose centre is composite: a core with the same arm out to each unit.
fn build_composite(central: &str, k: usize, unit_text: &str, locant: Option<&str>) -> Option<String> {
    // The arms: as many as the units, or half as many where each ends in a nitrogen that
    // carries two ("ethane-1,2-diyldinitrilo", "oxybis(methylenenitrilo)").
    let branched_word = |t: &str| t.ends_with("nitrilo") || t.ends_with("azanetriyl") || t.ends_with("phosphanetriyl") || t.ends_with("arsanetriyl") || t.ends_with("-triyl");
    let mut found: Option<(&str, &str, usize)> = None;
    let counts: Vec<usize> = if k % 2 == 0 && k >= 4 { vec![k, k / 2] } else { vec![k] };
    'search: for &m in &counts {
        let simple = crate::rules::MULT.get(m).copied()?;
        let complex = crate::rules::MULT_COMPLEX.get(m).copied()?;
        // "…dinitrilo": the word alone, without enclosing marks.
        if m != k {
            if let Some(core) = central.strip_suffix("nitrilo").and_then(|h| h.strip_suffix(simple)).filter(|c| !c.is_empty()) {
                found = Some((core, "nitrilo", m));
                break 'search;
            }
        }
        if !central.ends_with([')', ']', '}']) {
            continue;
        }
        // The multiplier whose marks close at the very end of the centre: the first such from
        // the left, since the arm may hold a multiplier of its own ("bis[bis(…)methylene]").
        for mult in [simple, complex] {
            for (pos, _) in central.match_indices(mult).filter(|x| x.0 > 0) {
                let Some((arm, "")) = enclosed(&central[pos + mult.len()..]) else { continue };
                if branched_word(arm) == (m != k) {
                    found = Some((&central[..pos], arm, m));
                    break 'search;
                }
            }
        }
    }
    let (core_text, arm_text, arms) = found?;
    let per_arm = k / arms;
    let (mut out, core_sites) = core_structure(core_text, arms)?;
    // "(E)-azanylylidenemethanylylidene": the configuration of the arm's imine bond.
    let (arm_text, config) = match arm_text.strip_prefix('(').and_then(|r| r.split_once(")-")).map(|(c, rest)| (c.trim_start_matches(|x: char| x.is_ascii_digit()), rest)) {
        Some((c, rest)) if c.eq_ignore_ascii_case("e") => (rest, Some('E')),
        Some((c, rest)) if c.eq_ignore_ascii_case("z") => (rest, Some('Z')),
        Some((c, rest)) if c == "\u{39e}" || c == "\u{3be}" => (rest, None),
        _ => (arm_text, None),
    };
    // A ring with two units on it: "pyridazine-5,3,4-triyl", the core's locant first.
    if let Some(head) = arm_text.strip_suffix("-triyl") {
        let (parent, locants) = head.rsplit_once('-')?;
        let places: Vec<&str> = locants.split(',').collect();
        let [inner, u1, u2] = places[..] else { return None };
        if per_arm != 2 || parent.is_empty() || parent.contains("bromo") || parent.contains("chloro") || !places.iter().all(|l| !l.is_empty() && l.chars().all(|c| c.is_ascii_digit())) {
            return None;
        }
        let sep = if parent.starts_with(|c: char| c.is_ascii_digit() || "([{".contains(c)) { "-" } else { "" };
        let full = crate::names::name_to_structure(&format!("{u1},{u2}-dibromo-{inner}-chloro{sep}{parent}"))?;
        if full.fragments().len() != 1 {
            return None;
        }
        let markers = |el: u8| (0..full.atoms.len()).filter(|&a| full.atoms[a].el == el && full.neighbors(a).len() == 1).collect::<Vec<usize>>();
        let (bromine, chlorine) = (markers(35), markers(17));
        let ([b1, b2], [c1]) = (&bromine[..], &chlorine[..]) else { return None };
        let (b1, b2, c1) = (*b1, *b2, *c1);
        let keep: Vec<usize> = (0..full.atoms.len()).filter(|a| ![b1, b2, c1].contains(a)).collect();
        let place = |m: usize| keep.iter().position(|&x| x == full.neighbors(m)[0]);
        let (to_core, to_units) = (place(c1)?, [place(b1)?, place(b2)?]);
        let ring = full.extract(&crate::doc::Selection { atoms: keep.iter().copied().collect(), ..Default::default() });
        let (unit, attach, mark) = read_unit(unit_text, locant)?;
        if unit.fragments().len() != 1 || mark.is_some() {
            return None;
        }
        let append = |out: &mut Doc, piece: &Doc| {
            let off = out.atoms.len();
            out.atoms.extend(piece.atoms.iter().cloned());
            for b in &piece.bonds {
                let mut nb = b.clone();
                nb.a += off;
                nb.b += off;
                out.bonds.push(nb);
            }
            off
        };
        let mut ranges: Vec<(usize, usize)> = Vec::new();
        for &site in &core_sites {
            let r0 = append(&mut out, &ring);
            out.add_bond(site, r0 + to_core, 1, Default::default())?;
            for &u in &to_units {
                let u0 = append(&mut out, &unit);
                join_unit(&mut out, r0 + u, u0, attach, 1, None, true)?;
                ranges.push((u0, out.atoms.len()));
            }
        }
        return Some(with_units_told(&out, ranges.into_iter()).unwrap_or_else(|| write_joined(&out, &unit, attach, k, false)));
    }
    let (arm, way, to_unit) = arm_structure(arm_text)?;
    let arm_len = way.len();
    let unit_bond = if to_unit { 2 } else { 1 };
    let (unit, attach, mark) = read_unit(unit_text, locant)?;
    if unit.fragments().len() != 1 {
        return None;
    }
    let append = |out: &mut Doc, piece: &Doc| {
        let off = out.atoms.len();
        for a in &piece.atoms {
            out.atoms.push(a.clone());
        }
        for b in &piece.bonds {
            let mut nb = b.clone();
            nb.a += off;
            nb.b += off;
            out.bonds.push(nb);
        }
        off
    };
    let double = (0..arm_len.saturating_sub(1)).find(|&i| arm.find_bond(way[i], way[i + 1]).is_some_and(|b| arm.bonds[b].order == 2));
    let mut ranges: Vec<(usize, usize)> = Vec::new();
    for &site in &core_sites {
        let a0 = append(&mut out, &arm);
        out.add_bond(site, a0 + way[0], 1, Default::default())?;
        let u0 = append(&mut out, &unit);
        join_unit(&mut out, a0 + way[arm_len - 1], u0, attach, unit_bond, mark.as_ref(), true)?;
        ranges.push((u0, out.atoms.len()));
        for _ in 1..per_arm {
            let u = append(&mut out, &unit);
            join_unit(&mut out, a0 + way[arm_len - 1], u, attach, 1, mark.as_ref(), true)?;
            ranges.push((u, out.atoms.len()));
        }
        // The stated configuration, drawn: the atom before the imine bond, the bond, and the
        // atom after it, which is on the far side for E and on the near side for Z.
        if let (Some(i), Some(c)) = (double, config) {
            let before = if i == 0 { site } else { a0 + way[i - 1] };
            let (x, y) = (a0 + way[i], a0 + way[i + 1]);
            let len = 30.0;
            let px = out.atoms[before].pos + egui::vec2(len, 0.0);
            let py = px + egui::vec2(0.5 * len, 0.87 * len);
            let pq = py + if c == 'E' { egui::vec2(len, 0.0) } else { egui::vec2(-0.5 * len, 0.87 * len) };
            out.atoms[x].pos = px;
            out.atoms[y].pos = py;
            if i + 2 < arm_len {
                out.atoms[a0 + way[i + 2]].pos = pq;
            } else {
                let shift = pq - out.atoms[u0 + attach].pos;
                for a in u0..out.atoms.len() {
                    out.atoms[a].pos += shift;
                }
            }
        }
    }
    if let Some(m) = &mark {
        return finish_marked(&out, &ranges, m);
    }
    // (The arms stand between the units.)
    Some(with_units_told(&out, ranges.into_iter()).unwrap_or_else(|| write_joined(&out, &unit, attach, k, double.is_some() && config.is_some())))
}
