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

/// A multiplicative name for `d`, or None when the structure is not of that kind.
pub(crate) fn name(d: &Doc) -> Option<String> {
    if std::env::var_os("FORMULA_NO_MULT").is_some() || OFF.with(|o| o.get()) {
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
    if n < 5 {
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
    let mut budget = 8usize;
    for (parts, nb, centre) in split_at_bridges(d).into_iter().take(6) {
        if centre.len() > 30 {
            continue;
        }
        if centre.len() < 2 {
            continue;
        }
        // A chain of three or more nitrogen atoms is a parent hydride senior to any carbon
        // unit (P-44.1.2.2): "1,3-diphenyltriaz-1-ene".
        if centre.iter().filter(|&&a| d.atoms[a].el == 7).count() >= 3 && nb.iter().all(|&u| d.neighbors(u).into_iter().any(|y| centre.contains(&y) && d.atoms[y].el == 7)) && centre.iter().all(|&a| matches!(d.atoms[a].el, 6 | 7)) && centre.iter().filter(|&&a| d.atoms[a].el == 6).count() <= 2 {
            continue;
        }
        // The centre's own atoms that carry the units.
        let Some(sites) = nb.iter().map(|&a| d.neighbors(a).into_iter().find(|y| centre.contains(y))).collect::<Option<Vec<usize>>>() else { continue };
        // The units hang on like atoms of the centre (P-15.3.1.1). The carbon and the nitrogen of
        // a formazan are not alike, so "3,5-diphenylformazan" stays a substituent name.
        if sites.iter().any(|&x| d.atoms[x].el != d.atoms[sites[0]].el) {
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
                if let Some(text) = make(d, &centre, &central, &nb, &parts).and_then(|t| ylidene_descriptors(d, &t, parts.len())) {
                    return Some(text);
                }
            }
            continue;
        }
        // A table centre other than the sulfoxide and sulfone groups joins units that have a
        // suffix: "4,4′-carbonyldibenzoic acid", but "diphenylmethanone", "diphenyltriselane"
        // (P-64.2.1.2, P-68.4.1.1). On a chain nitrogen it makes a carbonic acid derivative.
        if let Some(w) = table_centre(d, &centre, &sites) {
            let oxide = matches!(w.as_str(), "sulfinyl" | "sulfonyl" | "seleninyl" | "selenonyl");
            let suffixed = parts.iter().all(|part| crate::iupac::has_principal_group(&d.extract(&crate::doc::Selection { atoms: part.iter().copied().collect(), ..Default::default() })));
            let in_rings: HashSet<usize> = crate::chem::sssr(d).into_iter().flatten().collect();
            let chain_n = nb.iter().any(|&a| d.atoms[a].el == 7 && !in_rings.contains(&a));
            if (oxide || suffixed) && !chain_n {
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
            if (!hydride || unit_ok) && (!acid_group || nitrogen || (!hydride && acid_units)) {
                words.push(w);
            }
        }
        words.extend(double_pair_centre(d, &centre, &sites, &unit_pos));
        words.extend(centre_prefix_at(d, &centre, &sites, Some(&unit_pos)));
        // A composite centre: a core with the same arm to each unit. The longest arms, so the
        // smallest core, come first (P-15.3.1.2.2.2).
        for arm in (1..=((centre.len() - 1) / parts.len()).min(16)).rev() {
            words.extend(composite_prefix(d, &centre, &sites, arm, 0));
        }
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
            let senior_units = parts.iter().all(|part| {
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
                return None;
            }
            budget -= 1;
            if let Some(text) = make(d, &centre, &central, &nb, &parts) {
                return Some(text);
            }
        }
    }
    None
}

/// True when the central group of a multiplicative name is itself a skeletal replacement
/// name, "2,2′-(3,6,9,12-tetraoxatetradecane-1,14-diyl)dibenzoic acid": the chain of
/// heterounits is named as P-51.4 asks, and the multiplicative name stands (P-51.3.1).
pub(crate) fn replacement_centre(name: &str) -> bool {
    let after = match name.split_once('-') {
        Some((head, rest)) if head.chars().all(|c| c.is_ascii_digit() || c == ',' || "′″‴".contains(c)) => rest,
        _ => name,
    };
    let Some((inner, _)) = enclosed(after) else { return false };
    if inner.contains(['(', '[', '{']) || !inner.ends_with("diyl") {
        return false;
    }
    let Some((locants, rest)) = inner.split_once('-') else { return false };
    if locants.is_empty() || !locants.chars().all(|c| c.is_ascii_digit() || c == ',') || locants.split(',').count() < 4 {
        return false;
    }
    let rest = crate::rules::MULT[2..].iter().rev().filter(|m| !m.is_empty()).find_map(|m| rest.strip_prefix(m)).unwrap_or(rest);
    ["oxa", "thia", "aza", "selena", "tellura", "sila", "phospha"].iter().any(|a| rest.starts_with(a))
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
    let central = central_word(d.atoms[c].el, nb.len())?;
    make(d, &[c], &central, nb, parts)
}

/// The name for a centre of one or two atoms: `centre` holds them, `nb` the atom of each unit
/// they are bonded to, `parts` the units' atoms.
fn make(d: &Doc, centre: &[usize], central: &str, nb: &[usize], parts: &[Vec<usize>]) -> Option<String> {
    let c = centre[0];
    if centre.iter().any(|&a| d.atoms[a].charge != 0) {
        return None;
    }
    let valences = nb.len();
    let _ = valences;
    // Boron on an oxygen or sulfur of the centre is an ester or anhydride of a boron acid
    // (P-68.1.4.1), not a borane unit.
    if nb.iter().any(|&u| d.atoms[u].el == 5 && d.neighbors(u).into_iter().any(|y| centre.contains(&y) && matches!(d.atoms[y].el, 8 | 16 | 34 | 52))) {
        return None;
    }
    // A nitrogen between acyl or imidoyl carbons is an amide's or an amidine's own nitrogen, and
    // the name is that amide's: "N-acetylacetamide", "N-ethanimidoylethanimidamide"
    // (P-66.1.2.1, P-66.4.1.6).
    if centre.len() == 1 && d.atoms[c].el == 7 {
        // Unless the units are acids, which are senior to the amide:
        // "3,3′-azanediylbis(3-oxopropanoic acid)".
        let double = |x: usize| -> Vec<usize> {
            d.neighbors(x).into_iter().filter(|&y| y != c && matches!(d.atoms[y].el, 7 | 8 | 16 | 34 | 52) && d.find_bond(x, y).is_some_and(|k| d.bonds[k].order == 2)).collect()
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
            return None;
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
    let units_have_suffix = parts.iter().all(|part| crate::iupac::has_principal_group(&part_doc(part)));
    // Units that are ions are of a class senior to any neutral centre (P-41):
    // "2,2′-(1,3-phenylene)di(propan-2-ylium)" (P-73.5.1.1).
    let units_ionic = parts.iter().all(|part| part.iter().map(|&a| d.atoms[a].charge as i32).sum::<i32>() != 0);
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
        let acid = |x: &Doc| crate::iupac::structure_to_name(x).is_some_and(|n| n.contains("acid"));
        // Named only where it matters: naming the centre again costs as much as naming it once.
        let seen_acid = std::cell::OnceCell::new();
        let centre_acid = || *seen_acid.get_or_init(|| acid(&centre_doc));
        // (A phosphorus or arsenic acid in the centre ranks below the carboxylic and sulfonic
        // acids of the units, P-41: "4,4′-(hydroxyphosphoryl)dibenzoic acid".)
        let low_centre = (central.ends_with("phosphoryl") || central.ends_with("arsoryl") || central.ends_with("phosphorothioyl"))
            && parts.iter().all(|part| crate::iupac::structure_to_name(&part_doc(part)).is_some_and(|n| n.ends_with("oic acid") || n.ends_with("carboxylic acid") || n.ends_with("sulfonic acid") || n.ends_with("acetic acid")));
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
        if crate::iupac::principal_group_atoms(d).iter().any(in_centre) && !(parts.iter().all(|part| acid(&part_doc(part))) && (!centre_acid() || low_centre)) {
            return None;
        }
        let centre_ring = !crate::chem::sssr(&centre_doc).is_empty();
        let hydride_site = nb.iter().any(|&x| d.neighbors(x).into_iter().any(|y| centre.contains(&y) && matches!(d.atoms[y].el, 14 | 32 | 50 | 82 | 5 | 15 | 33 | 51 | 83)));
        let senior = parts.iter().all(|part| {
            let u = part_doc(part);
            crate::iupac::has_principal_group(&u)
                // (Not under a centre whose own element is the senior one: "bis(4,5-dihydrothiophen-2-yl)dimethylgermane".)
                || (!centre_ring && !crate::chem::sssr(&u).is_empty() && !(hydride_site && senior_rank(&centre_doc) < senior_rank(&u)))
                || senior_rank(&u) < senior_rank(&centre_doc)
                // Like rings joined through arms: the name that cites more of them as parents
                // (P-51.3.2.1), "1,1′-[1,4-phenylenebis(oxy)]dibenzene".
                || (central.contains("(") && central.ends_with(')') && same_rings(&u, &centre_doc))
                // An acid is of a senior class whatever its skeleton (P-41).
                || (!centre_acid() && acid(&u))
                || units_ionic
        });
        if !senior {
            return None;
        }
    } else if !(ether_like || d.atoms[c].el == 6 || units_have_suffix || units_ionic) {
        return None;
    }
    // A urea or thiourea as the centre ranks below acid units only (P-41):
    // "7,7′-[carbonylbis(azanediyl)]di(naphthalene-2-sulfonic acid)", but "N,N′-diphenylthiourea".
    if ["carbonylbis(azanediyl)", "carbonothioylbis(azanediyl)", "carbonoselenoylbis(azanediyl)"].contains(&central) {
        let acids = parts.iter().all(|part| {
            let u = d.extract(&crate::doc::Selection { atoms: part.iter().copied().collect(), ..Default::default() });
            crate::iupac::structure_to_name(&u).is_some_and(|n| n.ends_with(" acid"))
        });
        if !acids {
            return None;
        }
    }
    let ring_atoms: HashSet<usize> = crate::chem::sssr(d).into_iter().flatten().collect();
    let mut names: Vec<String> = Vec::new();
    let mut locants: Vec<String> = Vec::new();
    let mut mononuclear = false;
    // Whether the unit carries substituent prefixes of its own, which decides "bis" or "di".
    let mut substituted = false;
    let out = (|| {
        for part in parts {
            let sel = crate::doc::Selection { atoms: part.iter().copied().collect(), ..Default::default() };
            let unit = d.extract(&sel);
            // Where the centre was attached, in the unit's own numbering.
            let attach = *part.iter().find(|&&a| nb.contains(&a))?;
            let index = part.iter().position(|&a| a == attach)?;
            if !may_be_multiplied(&unit) {
                return None;
            }
            // A carbon centre between acyclic carbon units makes one longer chain, which is the
            // senior parent (P-44.3): "hepta-1,6-diene-3,5-dione", not a multiplicative name.
            // (A ring atom ends the chain: "2,2′-(naphthalene-2,3-diyl)diacetic acid", P-15.6.1.4.)
            let on_ring = d.neighbors(attach).into_iter().filter(|y| centre.contains(y)).all(|y| ring_atoms.contains(&y));
            // (Judged at the atom the unit is on: the oxygen of "[ethane-1,2-diylbis(oxy)]" ends a chain too.)
            let site_carbon = d.neighbors(attach).into_iter().filter(|y| centre.contains(y)).all(|y| d.atoms[y].el == 6);
            let chain_unit = site_carbon && d.atoms[c].el == 6 && unit.atoms[index].el == 6 && crate::chem::sssr(&unit).is_empty();
            if chain_unit && !on_ring {
                let _ = (&centre, attach);
                return None;
            }
            // The unit is named with an azido group where the centre was: that group takes the
            // lowest locant left (the attachment outranks the unit's own prefixes, P-15.3.2.1),
            // and the unit's own name is what is left when the group is taken out of the name.
            let centre_pos = d.neighbors(attach).into_iter().find(|y| centre.contains(y)).map(|y| d.atoms[y].pos);
            // An acyl group on a chain of three or more chalcogen atoms is a unit named as the
            // ketone it makes there: "1,1′-trisulfanediyldi(propan-1-one)" (P-65.7.5.1,
            // P-68.4.1.3). On a shorter chain it is an anhydride or a peroxyanhydride.
            let acyl = centre.len() >= 3 && centre.iter().all(|&x| matches!(d.atoms[x].el, 8 | 16 | 34 | 52));
            let (loc, text, parent_len) = match if acyl { acyl_unit(&unit, index) } else { None } {
                Some(r) => r,
                None => marked_unit(&unit, index, centre_pos)?,
            };
            let acyl = acyl && text.ends_with("-1-one") && loc == "1" && acyl_unit(&unit, index).is_some();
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
                let alone = crate::iupac::structure_to_name(&unit)?;
                if letters(&alone) != letters(&text) || (text.contains(' ') && !text.ends_with(" acid")) {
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
            if hetero_chain || (parent_len < 2 && !(loc.starts_with('N') && linking) && (unit.atoms[index].el == 6 || (!big_centre && !matches!(unit.atoms[index].el, 14 | 32 | 50 | 82 | 15 | 33 | 51 | 83 | 5)))) {
                return None;
            }
            // Amine units joined by their nitrogen through carbon: the centre with those
            // nitrogens is a parent of its own, and it is the senior one when it holds more
            // amine groups than a unit does (P-44.1.1): "N,N,N′,N′-tetramethylethane-1,2-diamine",
            // but "N¹,N¹′-methylenedi(ethane-1,2-diamine)".
            let amines = |t: &str| if t.ends_with("tetramine") { 4 } else if t.ends_with("triamine") { 3 } else if t.ends_with("diamine") { 2 } else { 1 };
            let amine_name = |t: &str| t.ends_with("amine") || t.ends_with("aniline");
            if loc.starts_with('N') && amine_name(&text) && centre.iter().any(|&x| d.atoms[x].el == 6) {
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
            mononuclear = parent_len < 2;
            // A locant in the unit's name means it carries prefixes of its own, so "bis".
            substituted = text.starts_with(|c: char| c.is_ascii_digit()) || text.starts_with('N');
            names.push(text);
            locants.push(loc);
        }
        Some(())
    })();
    out?;
    if names.iter().any(|x| *x != names[0]) || locants.iter().any(|x| *x != locants[0]) {
        return None;
    }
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
    let ambiguous = ambiguous || unit == "borane";
    let count = names.len();
    let mult = if ambiguous { crate::rules::MULT_COMPLEX.get(count).copied()? } else { crate::rules::MULT.get(count).copied()? };
    // The unit's name is enclosed when it is substituted or carries locants.
    // Also where it starts with a numerical term that "di" would run into:
    // "10,10′-(pyridine-2,3-diyl)di(decanoic acid)".
    let numerical = crate::rules::MULT[2..].iter().any(|m| !m.is_empty() && unit.strip_prefix(m).is_some_and(|rest| rest.starts_with('n')));
    let unit_text = if ambiguous || numerical || unit.contains(|ch: char| ch.is_ascii_digit()) { format!("({})", unit) } else { unit.clone() };
    // The locants of attachment: primed for the second unit, doubly primed for the third.
    let primes = ["", "′", "″", "‴"];
    let locant_text = if mononuclear && locants[0] == "1" {
        String::new()
    } else {
        // A unit with a primed locant of its own, the N′ of a hydrazide, has two letter locants,
        // so the second unit's are N″ and N‴: "N′,N‴-methylenediacetohydrazide" (P-15.3.2.2.1).
        let list: Vec<String> = match locants[0].strip_suffix('′') {
            Some(base) if count == 2 && !base.ends_with('′') => vec![locants[0].clone(), format!("{base}‴")],
            Some(_) => return None,
            None => (0..count).map(|i| format!("{}{}", locants[0], primes.get(i).copied().unwrap_or(""))).collect(),
        };
        format!("{}-", list.join(","))
    };
    // A central group with locants of its own is enclosed: "(ethane-1,2-diyl)di…".
    // So is a substituted one: "[ethenyl(methyl)silanediyl]".
    let compound = centre.len() > 2 && ["silanediyl", "germanediyl", "stannanediyl", "plumbanediyl"].iter().any(|w| central.strip_suffix(w).is_some_and(|h| !h.is_empty()));
    let compound = compound || CENTRE_ATOMS.iter().any(|c| central.strip_suffix(c.0).is_some_and(|h| !h.is_empty() && h.chars().all(|x| x.is_ascii_lowercase())));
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
    let cand = crate::iupac::nest_enclosures(&format!("{}{}{}{}", locant_text, central_text, mult, unit_text));
    let back = crate::names::name_to_structure(&cand)?;
    if !crate::names::same_structure(&crate::formats::expand_labels(&back), &crate::formats::expand_labels(d)) {
        return None;
    }
    // A configuration in the centre was worked out with markers in place of the units, and a
    // marker may rank otherwise than the unit does (P-92.1): the name stands only when it
    // reads back as the configuration drawn, judged by the substitutive names of both.
    if ["E)-", "Z)-", "\u{39e})-"].iter().any(|m| central.contains(m)) {
        // (Two like units may be cited either way round, so only the descriptors are compared.
        // The descriptors the name itself prints must be those of the structure as well: the
        // same double bond has one descriptor, whichever way the compound is named.)
        // (A descriptor in the unit's name, or in an arm, is written once and holds for each.)
        let own = plain_name(d).map(|n| descriptor_letters(&n));
        let in_arm = central.contains(")-azanylylidene") || central.contains(")-methanylylidene");
        let mut said: Vec<char> = Vec::new();
        for _ in 0..if in_arm { count } else { 1 } {
            said.extend(descriptor_letters(&central_text));
        }
        for _ in 0..count {
            said.extend(descriptor_letters(&unit_text));
        }
        said.sort();
        let agrees = match &own {
            Some(_) => own == plain_name(&back).map(|n| descriptor_letters(&n)) && own == Some(said),
            // No substitutive name to judge by ("diarsenyl" is no prefix here): the
            // descriptors of the two structures themselves, and the centre's own bond.
            None => {
                let all = |x: &Doc| {
                    let c = crate::cip::descriptors(x);
                    let mut v: Vec<char> = c.centres.values().chain(c.bonds.values()).copied().collect();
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
    /// Set while a structure is named without multiplicative names, for comparison.
    static OFF: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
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
        let plain = unit.atoms.iter().all(|a| a.el == 6 || a.el == e) && unit.atoms.iter().filter(|a| a.el == e).count() == 1 && unit.atoms.iter().all(|a| a.charge == 0);
        if plain && free_places(unit, index) >= 1 {
            let name = crate::iupac::structure_to_name(unit)?;
            let bare: String = name.chars().filter(|c| !matches!(c, '(' | ')')).collect();
            let name = if !bare.contains(|c: char| c.is_ascii_digit()) && crate::names::name_to_structure(&bare).is_some() { bare } else { name };
            return (name.ends_with(word) && !name.contains(' ') && !name.contains('\u{3bb}')).then_some(("1".to_string(), name, 1));
        }
    }
    for marker in ["azido", "bromo", "chloro", "fluoro", "iodo", "methyl"] {
        // A halogen marker is no use when the unit already has that halogen.
        if matches!(marker, "bromo" | "chloro" | "fluoro" | "iodo") && unit.atoms.iter().any(|a| a.el == element_of(marker)) {
            continue;
        }
        let Some(marked) = mark(unit, index, marker, pos) else { continue };
        if let Some(r) = marked_name(&marked, index, marker) {
            return Some(r);
        }
    }
    None
}

/// An acyl carbon as a unit: the ketone it would be with a carbon group where the centre is,
/// "ethan-1-one" for an acetyl group. Named with a phenyl group there, which is then taken out
/// of the name: "1-phenylpropan-1-one" → ("1", "propan-1-one").
fn acyl_unit(unit: &Doc, index: usize) -> Option<(String, String, usize)> {
    let at = &unit.atoms[index];
    let around = unit.neighbors(index);
    let oxo = |y: usize| unit.atoms[y].el == 8 && unit.atoms[y].charge == 0 && unit.neighbors(y).len() == 1 && unit.find_bond(index, y).is_some_and(|b| unit.bonds[b].order == 2);
    if at.el != 6 || at.charge != 0 || around.len() != 2 || around.iter().filter(|&&y| oxo(y)).count() != 1 || around.iter().any(|&y| !oxo(y) && unit.atoms[y].el != 6) || free_places(unit, index) < 1 {
        return None;
    }
    if !crate::chem::sssr(unit).is_empty() {
        return None;
    }
    let ring = crate::formats::parse_smiles("c1ccccc1").ok()?;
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
    let name = plain_name(&marked)?;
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
    // (The unit's text is compared without descriptors: a ring's double bond has one too.)
    let name = if name.contains('\u{39e}') { crate::iupac::without_unspecified(&name).unwrap_or(name) } else { name };
    let at = name.find(marker)?;
    let head = &name[..at];
    // The centre must be on the unit's parent: a marker inside a compound prefix is on one of
    // the parent's substituents, where a unit cannot be joined.
    let open = head.chars().filter(|c| "([{".contains(*c)).count();
    let shut = head.chars().filter(|c| ")]}".contains(*c)).count();
    if open > shut {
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
    let mut text = format!("{}{}", keep.trim_end_matches('-'), tail);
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
    if mono {
        let bare: String = text.chars().filter(|c| !matches!(c, '(' | ')')).collect();
        if !bare.contains(|c: char| c.is_ascii_digit()) && crate::names::name_to_structure(&bare).is_some() {
            text = bare;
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
    let parent_len = if mono { 1 } else if map.is_empty() { marked.atoms.len().saturating_sub(if marker == "azido" { 3 } else { 1 }) } else { map.len() };
    (!text.is_empty() && !text.contains(marker)).then_some((locant, text, parent_len))
}

/// The unit's name as it stands alone, where that is the marked name less the locants a lone
/// suffix does not need ("ethanamine" for "ethan-1-amine"); the marked name otherwise.
fn own_name(unit: &Doc, marked: &str) -> String {
    match crate::iupac::structure_to_name(unit) {
        Some(plain) if plain.len() < marked.len() && marked.replace("-1-", "") == plain => plain,
        _ => marked.to_string(),
    }
}

/// The atom of `unit` that carries the centre, for a name that says its locant: the atom whose
/// marked name gives that locant and leaves this very unit name (the reverse of `marked_unit`).
fn attachment(unit: &Doc, unit_text: &str, locant: Option<&str>) -> Option<usize> {
    let mut fallback = None;
    for a in 0..unit.atoms.len() {
        if free_places(unit, a) < 1 {
            continue;
        }
        // (An acyl carbon answers as the ketone a multiplied name calls it too: "ethan-1-one".)
        for (loc, text, _) in [marked_unit(unit, a, None), acyl_unit(unit, a)].into_iter().flatten() {
            let text = if loc == "N" { own_name(unit, &text) } else { text };
            // (Enclosing marks aside: "tert-butoxydimethylsilane" and "(tert-butoxy)di(methyl)silane".)
            let flat = |t: &str| t.chars().filter(|c| !matches!(c, '(' | ')' | '[' | ']')).collect::<String>();
            if !flat(&text).eq_ignore_ascii_case(&flat(unit_text)) {
                continue;
            }
            match locant {
                // (The name may have come in lower case: "n" for the locant "N".)
                Some(l) if l.eq_ignore_ascii_case(&loc) => return Some(a),
                Some(_) => {}
                None => return Some(a),
            }
            fallback.get_or_insert(a);
        }
    }
    fallback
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
    // An ion: its centre is named by a suffix or an ending of the parent ("ylium", "ide").
    if unit.atoms.iter().map(|a| a.charge as i32).sum::<i32>() != 0 {
        return true;
    }
    // A chain of three or more like chalcogen atoms: "1,1′-methylenebis(trisulfane)"
    // (P-68.4.1.2). Two such atoms are no parent hydride: "(methyldisulfanyl)" (P-63.3.1).
    if (0..unit.atoms.len()).any(|a| chalcogen_chain(unit, a).len() >= 3) {
        return true;
    }
    // A suffix group (alcohol, acid, amine…): the namer's own list.
    crate::iupac::has_principal_group(unit)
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
    ("azanediyl", "N", 3),
    ("phosphanediyl", "P", 3),
    ("boranediyl", "B", 3),
];

/// A centre of one atom that carries every unit and at most one small group:
/// "hydroxyphosphoryl" for P(=O)(OH) between two units (P-67.1.4.1.1.3), "acetylazanediyl".
fn one_atom_centre(d: &Doc, centre: &[usize], sites: &[usize]) -> Option<String> {
    let x = *sites.first()?;
    let k = sites.len();
    if k < 2 || sites.iter().any(|&a| a != x) || d.atoms[x].charge != 0 || d.implicit_h(x) != 0 {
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
        m.atoms[0].el == d.atoms[x].el && k + single.len() == *bonds && m.atoms.len() == 1 + double.len() && double.iter().all(|&y| m.atoms[1].el == d.atoms[y].el)
    })?;
    // "azanediyl", "phosphanediyl" and "boranediyl" say two units; "phosphoryl" may take three.
    if base.0.ends_with("diyl") && k != 2 {
        return None;
    }
    let Some(&root) = single.first() else {
        // No group: only the centres with a double bond are named here.
        return (!double.is_empty()).then(|| base.0.to_string());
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
    let group = CENTRE_GROUPS.iter().find(|(_, smi)| {
        let Ok(m) = crate::formats::parse_smiles(smi) else { return false };
        m.atoms.len() == cut.atoms.len() && m.atoms[0].el == cut.atoms[root_in].el && m.neighbors(0).len() == cut.neighbors(root_in).len() && cut.atoms.iter().all(|a| a.charge == 0 && a.isotope == 0) && crate::names::same_structure(&m, &cut)
    })?;
    Some(format!("{}{}", group.0, base.0))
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
fn stereo_centre(central: &str, k: usize) -> Option<(Doc, Vec<usize>, Vec<egui::Pos2>)> {
    let (desc, body) = central.strip_prefix('(')?.split_once(")-")?;
    if !desc.chars().all(|c| c.is_ascii_digit() || matches!(c, 'E' | 'Z' | 'e' | 'z' | ',')) || !desc.chars().any(|c| c.is_ascii_alphabetic()) {
        return None;
    }
    let desc = desc.to_ascii_uppercase();
    let pair = DOUBLE_PAIRS.iter().find(|p| body.strip_suffix("diyl").is_some_and(|h| h.eq_ignore_ascii_case(p.1)));
    let (marked_name, marker) = if let (Some(p), 2) = (pair, k) {
        (format!("({desc})-dimethyl{}", p.1), 6u8)
    } else {
        let ending = ["", "yl", "diyl", "triyl", "tetrayl"].get(k)?;
        let head = body.strip_suffix(ending)?.trim_end_matches('-');
        let j = head.rfind('-')?;
        let (parent, locants) = (&head[..j], &head[j + 1..]);
        if locants.split(',').count() != k || !locants.chars().all(|c| c.is_ascii_digit() || c == ',') || parent.contains("bromo") {
            return None;
        }
        (format!("({desc})-{locants}-{}bromo{parent}", crate::rules::MULT.get(k).copied()?), 35u8)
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
    let group = if head.is_empty() { None } else { Some(CENTRE_GROUPS.iter().find(|g| g.0 == head)?) };
    if k + group.iter().count() != *bonds || (head.is_empty() && !smi.contains('=')) {
        return None;
    }
    let mut out = crate::formats::parse_smiles(smi).ok()?;
    out.atoms[0].hydrogens = None;
    if let Some((_, g)) = group {
        let add = crate::formats::parse_smiles(g).ok()?;
        let off = out.atoms.len();
        out.atoms.extend(add.atoms.iter().cloned());
        for b in &add.bonds {
            let mut nb = b.clone();
            nb.a += off;
            nb.b += off;
            out.bonds.push(nb);
        }
        out.add_bond(0, off, 1, Default::default())?;
    }
    Some((out, vec![0; k]))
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
    let _level = Level::enter(2)?;
    let lower: String = name.trim().replace("''", "″").replace('\'', "′");
    let lower = lower.as_str();
    // (a) the locants of attachment, all the same number with more primes each time.
    let mut rest = lower;
    let mut locant: Option<String> = None;
    if let Some(dash) = lower.find('-') {
        let head = &lower[..dash];
        // Locants may be on nitrogen too: "N¹,N¹′-methylenedi(ethane-1,2-diamine)".
        if !head.is_empty() && head.chars().all(|c| c.is_ascii_digit() || c == ',' || c == '′' || c == '″' || c == '‴' || c == '\'' || c == 'N' || c == 'n' || "¹²³⁴⁵⁶⁷⁸⁹".contains(c)) {
            let parts: Vec<&str> = head.split(',').collect();
            let base = parts[0].trim_end_matches(['′', '″', '‴', '\'']);
            if !base.is_empty() && parts.iter().all(|p| p.trim_end_matches(['′', '″', '‴', '\'']) == base) {
                // "N′,N‴-": the units' own locant is the primed one (a hydrazide's N′).
                let count = |p: &str| p.chars().map(|c| match c {
                    '′' | '\'' => 1,
                    '″' => 2,
                    '‴' => 3,
                    _ => 0,
                }).sum::<usize>();
                locant = Some(if parts.len() == 2 && count(parts[0]) == 1 && count(parts[1]) == 3 { format!("{base}′") } else { base.to_string() });
                rest = &lower[dash + 1..];
            }
        }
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
        for (mult, k) in [("tetrakis", 4), ("tetra", 4), ("tris", 3), ("tri", 3), ("bis", 2), ("di", 2)] {
            let Some(unit_text) = tail.strip_prefix(mult) else { continue };
            if unit_text.is_empty() {
                continue;
            }
            let unit_text = enclosed(unit_text).filter(|(_, t)| t.is_empty()).map(|(u, _)| u).unwrap_or(unit_text);
            for smi in [build_on_centre(inner, k, unit_text, locant.as_deref()), build_composite(inner, k, unit_text, locant.as_deref())].into_iter().flatten() {
                return Some(smi);
            }
        }
    }
    // "hydrazinediylidenedi(…)": written without enclosing marks, having no locants.
    if let Some(after) = rest.strip_prefix("hydrazinediylidene") {
        for (mult, k) in [("bis", 2), ("di", 2)] {
            let Some(unit_text) = after.strip_prefix(mult).filter(|u| !u.is_empty()) else { continue };
            let unit_text = enclosed(unit_text).filter(|(_, t)| t.is_empty()).map(|(u, _)| u).unwrap_or(unit_text);
            if let Some(smi) = build_on_centre("hydrazinediylidene", k, unit_text, locant.as_deref()) {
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
            // The unit's name may be in any kind of enclosing marks.
            let unit_text = match (unit_text.chars().next(), unit_text.chars().last()) {
                (Some('('), Some(')')) | (Some('['), Some(']')) | (Some('{'), Some('}')) => &unit_text[1..unit_text.len() - 1],
                _ => unit_text,
            };
            if let Some(smi) = build(smiles, sites, unit_text, locant.as_deref()) {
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
    // "…diylidene": the units are joined to the centre by double bonds.
    let single;
    let (central, unit_bond) = if central.eq_ignore_ascii_case("hydrazinediylidene") {
        ("hydrazine-1,2-diyl", 2)
    } else if let Some(h) = central.strip_suffix("diylidene") {
        single = format!("{h}diyl");
        (single.as_str(), 2)
    } else {
        (central, 1)
    };
    let (parent, places, sits) = match stereo_centre(central, k) {
        Some((d, p, s)) => (d, p, Some(s)),
        None => {
            let (d, p) = centre_from_prefix(central, k)?;
            (d, p, None)
        }
    };
    let unit = unit_structure(unit_text, locant)?;
    let attach = attachment(&unit, unit_text, locant)?;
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
        out.add_bond(p, off + attach, unit_bond, Default::default())?;
    }
    // (With the marks of the double bond's configuration, where the centre has one.)
    let _ = base;
    Some(if sits.is_some() { crate::formats::write_smiles_stereo(&out) } else { crate::formats::write_smiles(&out) })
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
    let unit = unit_structure(unit_text, locant)?;
    if unit.fragments().len() != 1 {
        return None;
    }
    let attach = attachment(&unit, unit_text, locant)?;
    if free_places(&unit, attach) < 1 {
        return None;
    }
    let mut out = crate::formats::parse_smiles(centre).ok()?;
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
        out.add_bond(site, off + attach, 1, Default::default())?;
    }
    let _ = base;
    Some(crate::formats::write_smiles(&out))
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
            let (f, chg) = crate::chem::atoms_formula(d, &part);
            by_shape.entry(format!("{f:?}|{chg}|{}", part.len())).or_default().push((part, attach));
        }
    }
    let mut found: Vec<(Vec<Vec<usize>>, Vec<usize>, Vec<usize>)> = Vec::new();
    for group in by_shape.values() {
        if group.len() < 2 {
            continue;
        }
        // Units that do not overlap: the biggest set of them, up to four.
        let mut chosen: Vec<&(Vec<usize>, usize)> = Vec::new();
        for cand in group {
            if chosen.iter().all(|c| c.0.iter().all(|a| !cand.0.contains(a))) {
                chosen.push(cand);
            }
        }
        if chosen.len() < 2 || chosen.len() > 4 {
            continue;
        }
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
        found.push((parts, nb, centre));
    }
    // The senior parent has the most skeletal atoms (P-44.1), so the biggest units come first;
    // a split whose units are no parent at all falls through to the next.
    found.sort_by_key(|(p, _, _)| (std::cmp::Reverse(p.len()), std::cmp::Reverse(p[0].len())));
    found.truncate(8);
    found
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
    let sel = crate::doc::Selection { atoms: centre.iter().copied().collect(), ..Default::default() };
    let core = d.extract(&sel);
    let places: Vec<usize> = attach.iter().map(|a| centre.iter().position(|c| c == a)).collect::<Option<_>>()?;
    let k = places.len();
    let ending = ["", "yl", "diyl", "triyl", "tetrayl"].get(k)?;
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
        let Some(name) = crate::iupac::with_unit_locants(|| crate::iupac::structure_to_name(&marked)) else { continue };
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
            let stem = if stem.matches('(').count() == 1 && ["di(", "tri(", "tetra("].iter().any(|m| stem.starts_with(m)) && crate::names::name_to_structure(&bare).is_some() { bare } else { stem };
            return Some(format!("{stem}{ending}"));
        }
        if locants.split(',').count() != k || !locants.chars().all(|c| c.is_ascii_digit() || c == ',') {
            continue;
        }
        // (A descriptor in front keeps its hyphen: "(1E)-ethene-1,2-diyl".)
        let front = keep.trim_end_matches('-');
        // Only the configuration of double bonds can stand there: the descriptors of chirality
        // centres at the units' places are not known from the marked centre, and anything else
        // in front is a substituent the split below has not understood.
        if !front.is_empty() && !(front.starts_with('(') && front.ends_with(')') && front[1..front.len() - 1].chars().all(|c| c.is_ascii_digit() || matches!(c, 'E' | 'Z' | ',' | '\u{39e}'))) && front.contains(['R', 'S', 'r', 's', '[']) {
            continue;
        }
        // A centre with a suffix of its own is no substituent group ("hept-4-en-3-one-1,7-diyl").
        if !front.is_empty() && crate::iupac::has_principal_group(&core) {
            continue;
        }
        let parent = if front.ends_with(')') && !tail.is_empty() { format!("{front}-{tail}") } else { format!("{front}{tail}") };
        if parent.is_empty() || parent.contains(marker) {
            continue;
        }
        let parent = if parent.starts_with('-') { parent[1..].to_string() } else { parent };
        // The free valences come before the centre's own substituents for low locants
        // (P-31.1.4.3.4), which the marker, a substituent itself, does not show.
        let marker_numbering = MARKER_NUMBERING.with(|m| m.get());
        let (parent, locants) = match if front.is_empty() && !marker_numbering { free_valence_numbering(&core, &places, &parent) } else { None } {
            Some(renumbered) => renumbered,
            None => (parent, locants),
        };
        // The divalent benzene group is "phenylene" in a multiplied name, the preferred prefix
        // of P-15.3.1.2.1.1, and not "benzene-1,4-diyl"; its own substituents go in front
        // ("2,6-dimethyl-1,4-phenylene", P-29.6.1).
        if k == 2 {
            if let Some(groups) = parent.strip_suffix("benzene").filter(|g| g.is_ascii() && (g.is_empty() || !marker_numbering)) {
                return Some(if groups.is_empty() { format!("{locants}-phenylene") } else { format!("{groups}-{locants}-phenylene") });
            }
        }
        return Some(format!("{parent}-{locants}-{ending}"));
    }
    None
}

thread_local! {
    /// Set while the reader looks for a prefix numbered the way the marked centre is, with the
    /// free valences counted among the substituents: the form older versions wrote.
    static MARKER_NUMBERING: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// The centre's name and the locants of its free valences as a suffix would be numbered: a
/// thiol on each place stands for the free valence, both being numbered before the detachable
/// prefixes. Only for carbon places of a centre with no suffix of its own, and only where the
/// result is the same parent numbered another way.
fn free_valence_numbering(core: &Doc, places: &[usize], parent: &str) -> Option<(String, String)> {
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
    let name = crate::iupac::with_unit_locants(|| crate::iupac::structure_to_name(&marked))?;
    let k = places.len();
    let suffix = format!("{}thiol", if k == 1 { "" } else { crate::rules::MULT.get(k).copied()? });
    let head = name.strip_suffix(&suffix)?.strip_suffix('-')?;
    let (new_parent, new_locants) = head.rsplit_once('-')?;
    if new_locants.split(',').count() != k || !new_locants.chars().all(|c| c.is_ascii_digit() || c == ',') {
        return None;
    }
    let letters = |t: &str| t.chars().filter(|c| c.is_alphabetic()).collect::<String>();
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
    if free_places(d, index) < 1 {
        return None;
    }
    if marker == "azido" {
        let n1 = d.add_atom(pos, 7);
        let n2 = d.add_atom(pos, 7);
        let n3 = d.add_atom(pos, 7);
        d.atoms[n2].charge = 1;
        d.atoms[n3].charge = -1;
        d.add_bond(index, n1, 1, Default::default())?;
        d.add_bond(n1, n2, 2, Default::default())?;
        d.add_bond(n2, n3, 2, Default::default())?;
    } else {
        let x = d.add_atom(pos, element_of(marker));
        d.add_bond(index, x, 1, Default::default())?;
    }
    Some(())
}

// ===========================================================================
// Composite central groups (P-15.3.1.2.2.2): a core with the same group repeated
// outwards towards each unit — "[oxybis(ethane-2,1-diyloxy)]", "[(2-methylpropane-1,3-diyl)bis(oxy)]",
// "[azanediylbis(methylene)]". These are the centres of the DOTA-like chelating agents.
// ===========================================================================

/// The divalent groups an arm may be made of, with the element and the hydrogens each keeps.
const ARM_WORDS: &[(&str, u8, i32)] = &[("sulfanediyl", 16, 0), ("selanediyl", 34, 0), ("tellanediyl", 52, 0), ("azanediyl", 7, 1), ("methylene", 6, 2), ("oxy", 8, 0)];

/// True when every atom of the arm is a plain chain member: one of the groups an arm may be
/// built from, with no substituent and no charge.
/// The ends an arm may have: plain, a nitrogen that carries two units ("nitrilo"), or an atom
/// joined to its unit by a double bond ("azanylylidene", "methanylylidene").
const ARM_PLAIN: u8 = 0;
const ARM_NITRILO: u8 = 1;
const ARM_YLIDENE: u8 = 2;

fn plain_arm(d: &Doc, arm: &[usize], end: u8) -> bool {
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
        if at.charge != 0 || at.isotope != 0 || d.neighbors(a).len() != 2 {
            return false;
        }
        if unsaturated.is_some_and(|u| i == u || i == u + 1) {
            let orders: i32 = d.bonds.iter().filter(|b| b.a == a || b.b == a).map(|b| b.order as i32).sum();
            return orders == 3 && ((at.el == 7 && d.implicit_h(a) == 0) || (at.el == 6 && d.implicit_h(a) == 1));
        }
        let Some(&(_, _, h)) = ARM_WORDS.iter().find(|w| w.1 == at.el) else { return false };
        d.implicit_h(a) == h && d.bonds.iter().filter(|b| b.a == a || b.b == a).all(|b| b.order == 1)
    })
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
            let t = i.trim_start_matches(|c: char| c.is_ascii_digit() || c.is_ascii_lowercase() || c == '\u{2032}');
            let mut ch = t.chars();
            match (ch.next(), ch.next()) {
                (Some(c), None) if matches!(c, 'E' | 'Z' | 'R' | 'S' | '\u{39e}') => Some(c),
                _ => None,
            }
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

/// The name of a structure without multiplicative names.
fn plain_name(d: &Doc) -> Option<String> {
    OFF.with(|o| o.set(true));
    let r = crate::iupac::structure_to_name(d);
    OFF.with(|o| o.set(false));
    r
}

/// The name of an arm, read from the core outwards: "oxy", "methylene", "ethane-2,1-diyloxy".
/// Carbon atoms next to each other make one chain, whose locants count from the far end, so
/// that the free valence towards the parent is 1 (P-29.3.5).
fn arm_name(d: &Doc, arm: &[usize], end: u8) -> Option<(String, bool)> {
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
        let (head, _) = arm_name(d, rest, ARM_PLAIN)?;
        return Some((format!("{head}{word}"), false));
    }
    if end == ARM_YLIDENE {
        let (&x, rest) = arm.split_last()?;
        let word = if d.atoms[x].el == 7 { "azanylylidene" } else { "methanylylidene" };
        let head = if rest.is_empty() { String::new() } else { arm_name(d, rest, ARM_PLAIN)?.0 };
        return Some((format!("{head}{word}"), false));
    }
    let mut parts: Vec<String> = Vec::new();
    let mut i = 0;
    let mut single_chain = true;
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
            if n == 1 {
                parts.push("methylene".to_string());
                single_chain = false;
            } else {
                // The far end of the whole arm is locant 1, so this chain is numbered from
                // the unit's side.
                let stem = crate::rules::STEMS.get(n).copied().filter(|s| !s.is_empty())?;
                // Within the chain, locant 1 is the end towards the unit, and the locants are
                // cited from the core's side first.
                parts.push(format!("{stem}ane-{n},1-diyl"));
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
    let plain = single_chain && parts.len() == 1;
    Some((parts.concat(), plain))
}

/// A composite central group: a core with the same arm towards each unit.
fn composite_prefix(d: &Doc, centre: &[usize], sites: &[usize], arm_len: usize, end: u8) -> Option<String> {
    let nitrilo = end == ARM_NITRILO;
    let k = sites.len();
    if !(2..=4).contains(&k) || arm_len == 0 || arm_len > 40 {
        return None;
    }
    // Peel `arm_len` atoms off towards each unit; what is left is the core.
    let mut arms: Vec<Vec<usize>> = Vec::new();
    for &site in sites {
        let mut path = vec![site];
        while path.len() < arm_len {
            let x = *path.last()?;
            let inward: Vec<usize> = d.neighbors(x).into_iter().filter(|y| centre.contains(y) && !path.contains(y) && !sites.contains(y)).collect();
            if inward.len() != 1 {
                return None;
            }
            path.push(inward[0]);
        }
        path.reverse();
        arms.push(path);
    }
    let used: HashSet<usize> = arms.iter().flat_map(|a| a.iter().copied()).collect();
    if used.len() != arms.iter().map(|a| a.len()).sum::<usize>() {
        return None;
    }
    let core: Vec<usize> = centre.iter().copied().filter(|a| !used.contains(a)).collect();
    if core.is_empty() {
        return None;
    }
    // The arms must be alike and plain, and each must sit on the core by one bond.
    let shape = |arm: &Vec<usize>| arm.iter().map(|&a| d.atoms[a].el).collect::<Vec<u8>>();
    if arms.iter().any(|a| shape(a) != shape(&arms[0]) || !plain_arm(d, a, end)) {
        return None;
    }
    let core_sites: Option<Vec<usize>> = arms.iter().map(|a| d.neighbors(a[0]).into_iter().find(|y| core.contains(y))).collect();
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
    if arms.iter().zip(&core_sites).any(|(a, &cs)| matches!(d.atoms[cs].el, 6 | 8 | 16 | 34 | 52) && d.atoms[a[0]].el == d.atoms[cs].el && !in_rings.contains(&cs) && !in_rings.contains(&a[0])) {
        return None;
    }
    // A chalcogen on a carbonyl core is an ester of carbonic acid, a class of its own (P-65.6.3).
    // (Likewise on a sulfur or selenium core with oxygen: a sulfate or sulfite ester.)
    if arms.iter().zip(&core_sites).any(|(a, &cs)| matches!(d.atoms[a[0]].el, 8 | 16 | 34 | 52) && matches!(d.atoms[cs].el, 6 | 16 | 34) && d.bonds.iter().any(|b| b.order == 2 && (b.a == cs || b.b == cs) && matches!(d.atoms[b.other(cs)].el, 8 | 16 | 34 | 52))) {
        return None;
    }
    // A chalcogen on a phosphorus, arsenic, antimony or boron core is an ester of its acid
    // ("triphenyl phosphite").
    if arms.iter().zip(&core_sites).any(|(a, &cs)| matches!(d.atoms[a[0]].el, 8 | 16 | 34 | 52) && matches!(d.atoms[cs].el, 15 | 33 | 51 | 5)) {
        return None;
    }
    // Nitrogen on a sulfur or selenium core with oxygen is an amide of that acid
    // ("N,N′-diphenylsulfuric diamide").
    if arms.iter().zip(&core_sites).any(|(a, &cs)| d.atoms[a[0]].el == 7 && matches!(d.atoms[cs].el, 16 | 34) && d.bonds.iter().any(|b| b.order == 2 && (b.a == cs || b.b == cs))) {
        return None;
    }
    let (arm, plain) = arm_name(d, &arms[0], end)?;
    // The core's own prefix.
    let core_text = if let Some(w) = table_centre(d, &core, &core_sites) {
        w
    } else if core.len() == 1 {
        central_word(d.atoms[core[0]].el, k)?
    } else if core.len() == 2 && d.atoms[core[0]].el == d.atoms[core[1]].el && d.bonds.iter().any(|b| (b.a == core[0] && b.b == core[1]) || (b.a == core[1] && b.b == core[0])) {
        pair_word(d.atoms[core[0]].el)?.to_string()
    } else {
        {
            let arm_pos: Vec<egui::Pos2> = arms.iter().map(|a| d.atoms[a[0]].pos).collect();
            centre_prefix_at(d, &core, &core_sites, Some(&arm_pos))?
        }
    };
    // The core is enclosed only when its own name carries a substituent prefix, which starts
    // with a locant: "(2-methylpropane-1,3-diyl)bis(oxy)" but "ethane-1,2-diylbis(oxy)".
    // (The locants of "1,4-phenylene" are its own, not a substituent's: "[1,4-phenylenebis(oxy)]".)
    let bare_phenylene = core_text.strip_suffix("-phenylene").is_some_and(|l| l.chars().all(|c| c.is_ascii_digit() || c == ','));
    let core_text = if core_text.starts_with(|c: char| c.is_ascii_digit()) && !bare_phenylene { format!("({core_text})") } else { core_text };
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
    for (parts, nb, centre) in split_at_bridges(d) {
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
                unit.atoms[at].hydrogens = Some(d.implicit_h(foot).max(0) as u8 + 1);
                crate::iupac::structure_to_name_any(&unit).map(|n| assembly_word(&n))
            })
            .collect();
        let Some(unit_names) = unit_names else { continue };
        if unit_names.iter().any(|n| n.0 != unit_names[0].0) {
            continue;
        }
        // The centre's own atoms that carry the units, and its polyvalent prefix.
        let Some(core_sites) = nb.iter().map(|&a| d.neighbors(a).into_iter().find(|y| centre.contains(y))).collect::<Option<Vec<usize>>>() else { continue };
        let Some(core_text) = centre_prefix(d, &centre, &core_sites) else { continue };
        let (unit, suffix_word) = &unit_names[0];
        let k = parts.len();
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
        let plain = locant
            || (!suffix_word && group && !crate::rules::MULT[2..].iter().any(|m| !m.is_empty() && unit.starts_with(m)));
        let mult = if plain { crate::rules::MULT.get(k).copied()? } else { crate::rules::MULT_COMPLEX.get(k).copied()? };
        let bare = plain && !locant;
        let joined = if bare { format!("({core_text}){mult}{unit}") } else { format!("({core_text}){mult}({unit})") };
        if crate::names::name_to_structure(&joined).is_some_and(|b| crate::iupac::same_with_dots(&b, d)) {
            return Some(joined);
        }
    }
    None
}

/// Reads an assembly of parent radicals: "(cyclobutane-1,3-diyl)bis(peroxyl)" — the central
/// group's prefix says the parent and where the units go, and each unit is the radical of that
/// name with the bond to the centre in place of one of its hydrogens.
pub(crate) fn read_radical_assembly(name: &str) -> Option<String> {
    let (core_text, rest) = enclosed(name)?;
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
    let (parent, places) = centre_from_prefix(core_text, k)?;
    let unit = match crate::iupac::read_radical_any(unit_text) {
        Some(smi) => crate::formats::parse_smiles(&smi).ok()?,
        None => crate::names::name_to_structure(unit_text)?,
    };
    let dot = (0..unit.atoms.len()).find(|&a| unit.atoms[a].radical != 0 || unit.atoms[a].charge != 0)?;
    let foot = radical_foot(&unit, dot)?;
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
fn enclosed(text: &str) -> Option<(&str, &str)> {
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

/// The structure a polyvalent prefix such as "benzene-1,3,5-triyl" means, with the atoms that
/// carry the free valences: those whose own marked name gives the prefix back, so that the
/// reader and the namer agree.
fn centre_from_prefix(central: &str, k: usize) -> Option<(Doc, Vec<usize>)> {
    if let Some(r) = one_atom_from_prefix(central, k) {
        return Some(r);
    }
    if let (Some(p), 2) = (DOUBLE_PAIRS.iter().find(|p| central.strip_suffix("diyl").is_some_and(|h| h.eq_ignore_ascii_case(p.1))), k) {
        return Some((crate::formats::parse_smiles(p.2).ok()?, vec![0, 1]));
    }
    // "1,4-phenylene" says the same as "benzene-1,4-diyl" (P-15.3.1.2.1.1).
    if let Some(benzene) = phenylene_as_benzene(central) {
        return centre_from_prefix(&benzene, k);
    }
    let ending = ["", "yl", "diyl", "triyl", "tetrayl"].get(k)?;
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
        _ => return None,
    };
    if locants.split(',').count() != k || parent_text.is_empty() {
        return None;
    }
    let parent = crate::names::name_to_structure(parent_text)?;
    if parent.fragments().len() != 1 {
        return None;
    }
    let all: Vec<usize> = (0..parent.atoms.len()).collect();
    let free: Vec<usize> = all.iter().copied().filter(|&a| parent.implicit_h(a) >= 1).collect();
    // The two spellings of the divalent benzene group answer to each other.
    let canon = |p: &str| phenylene_as_benzene(p).unwrap_or_else(|| p.to_string());
    let wanted = canon(central);
    // (A configuration that the marked centre leaves unspecified is no part of the prefix.)
    let same = |pick: &[usize]| {
        centre_prefix(&parent, &all, pick).is_some_and(|p| canon(&crate::iupac::without_unspecified(&p).unwrap_or(p)).eq_ignore_ascii_case(&wanted))
    };
    // The parent's own numbering usually answers it outright; only then is every choice of
    // atoms tried, which costs a naming each.
    let numbering = crate::iupac::with_unit_locants(|| crate::iupac::structure_to_name_raw(&parent)).map(|x| x.1).unwrap_or_default();
    let direct: Option<Vec<usize>> = locants.split(',').map(|l| numbering.iter().find(|(_, v)| v.as_str() == l).map(|(a, _)| *a)).collect();
    let found = match direct.clone().filter(|p| same(p)) {
        Some(p) => Some(p),
        // Trying every choice of atoms costs a naming each, so it is only worth it on a small
        // parent; on a large one the numbering above is the only answer.
        None if parent.atoms.len() <= 24 => combinations(&free, k).into_iter().take(120).find(|pick| same(pick)),
        None => None,
    };
    // A prefix numbered with its free valences among the substituents
    // ("1,1,1-trifluoropropane-2,3-diyl", "1-methylbenzene-2,4-diyl") is not the one the rules
    // give, but it says plainly where the units go: it is read by the same search.
    let places = match found {
        Some(p) => p,
        None if parent_text.contains(|c: char| c.is_ascii_digit()) && parent.atoms.len() <= 24 => {
            MARKER_NUMBERING.with(|m| m.set(true));
            let old = direct.filter(|p| same(p)).or_else(|| combinations(&free, k).into_iter().take(120).find(|pick| same(pick)));
            MARKER_NUMBERING.with(|m| m.set(false));
            old?
        }
        None => return None,
    };
    Some((parent, places))
}

/// The core of a composite central group, with the atoms the arms sit on.
fn core_structure(text: &str, k: usize) -> Option<(Doc, Vec<usize>)> {
    let t = text.trim_start_matches(['(', '[', '{']).trim_end_matches([')', ']', '}']);
    if let Some((_, smi, sites)) = CENTRES.iter().find(|c| c.0.eq_ignore_ascii_case(t) && c.2.len() == k) {
        return Some((crate::formats::parse_smiles(smi).ok()?, sites.to_vec()));
    }
    centre_from_prefix(t, k)
}

/// The chain an arm's name describes, as SMILES, read from the core outwards. The first atom
/// sits on the core and the last carries the unit.
fn arm_structure(text: &str) -> Option<(String, usize, bool)> {
    let symbol = |el: u8| match el {
        6 => Some("C"),
        7 => Some("N"),
        8 => Some("O"),
        16 => Some("S"),
        34 => Some("[Se]"),
        52 => Some("[Te]"),
        _ => None,
    };
    let mut rest = text;
    let mut smi = String::new();
    let mut len = 0usize;
    // The first atom of an imine pair has been written and waits for the second.
    let mut open = false;
    while !rest.is_empty() {
        if let Some((word, sym)) = [("azanylylidene", "N"), ("methanylylidene", "C")].into_iter().find(|w| rest.starts_with(w.0)) {
            smi.push_str(sym);
            // (The last word of an arm, with no partner: its double bond goes to the unit.)
            if !open && rest.len() > word.len() {
                smi.push('=');
            }
            open = !open;
            len += 1;
            rest = &rest[word.len()..];
            continue;
        }
        if open {
            return None;
        }
        // The nitrogen that ends a nitrilo arm; "azanetriyl" says the same (P-35.2.1).
        if let Some((word, sym)) = [("nitrilo", "N"), ("azanetriyl", "N"), ("phosphanetriyl", "P"), ("arsanetriyl", "[As]")].into_iter().find(|w| rest == w.0) {
            smi.push_str(sym);
            len += 1;
            rest = &rest[word.len()..];
            continue;
        }
        // A run of like chalcogen atoms: "peroxy", "disulfanediyl", "trisulfanediyl".
        let run = [("peroxy".to_string(), 8u8, 2usize)].into_iter().chain((2..=8).flat_map(|n| {
            [("oxidanediyl", 8u8), ("sulfanediyl", 16), ("selanediyl", 34), ("tellanediyl", 52)].into_iter().map(move |(stem, el)| (format!("{}{stem}", crate::rules::MULT[n]), el, n))
        }));
        if let Some((word, el, n)) = run.into_iter().find(|w| rest.starts_with(w.0.as_str())) {
            for _ in 0..n {
                smi.push_str(symbol(el)?);
            }
            len += n;
            rest = &rest[word.len()..];
            continue;
        }
        if let Some(&(word, el, _)) = ARM_WORDS.iter().find(|w| rest.starts_with(w.0)) {
            smi.push_str(symbol(el)?);
            len += 1;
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
        let (n, used) = hit?;
        for _ in 0..n {
            smi.push('C');
        }
        len += n;
        rest = &rest[used..];
    }
    (len > 0).then_some((smi, len, open))
}

/// Builds a compound whose centre is composite: a core with the same arm out to each unit.
fn build_composite(central: &str, k: usize, unit_text: &str, locant: Option<&str>) -> Option<String> {
    // The arms: as many as the units, or half as many where each ends in a nitrogen that
    // carries two ("ethane-1,2-diyldinitrilo", "oxybis(methylenenitrilo)").
    let branched_word = |t: &str| t.ends_with("nitrilo") || t.ends_with("azanetriyl") || t.ends_with("phosphanetriyl") || t.ends_with("arsanetriyl");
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
        let Some(inner_end) = central.strip_suffix(')').or_else(|| central.strip_suffix(']')) else { continue };
        for mult in [simple, complex] {
            for open in ['(', '['] {
                let Some(pos) = inner_end.rfind(&format!("{mult}{open}")).filter(|&p| p > 0) else { continue };
                let arm = &inner_end[pos + mult.len() + 1..];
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
    let (arm_text, config) = match arm_text.strip_prefix('(').and_then(|r| r.split_once(")-")) {
        Some((c, rest)) if c.eq_ignore_ascii_case("e") => (rest, Some('E')),
        Some((c, rest)) if c.eq_ignore_ascii_case("z") => (rest, Some('Z')),
        Some((c, rest)) if c == "\u{39e}" || c == "\u{3be}" => (rest, None),
        _ => (arm_text, None),
    };
    let (arm_smi, arm_len, to_unit) = arm_structure(arm_text)?;
    let unit_bond = if to_unit { 2 } else { 1 };
    let unit = unit_structure(unit_text, locant)?;
    if unit.fragments().len() != 1 {
        return None;
    }
    let attach = attachment(&unit, unit_text, locant)?;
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
    let arm = crate::formats::parse_smiles(&arm_smi).ok()?;
    let double = (0..arm_len.saturating_sub(1)).find(|&i| arm.find_bond(i, i + 1).is_some_and(|b| arm.bonds[b].order == 2));
    for &site in &core_sites {
        let a0 = append(&mut out, &arm);
        out.add_bond(site, a0, 1, Default::default())?;
        let u0 = append(&mut out, &unit);
        out.add_bond(a0 + arm_len - 1, u0 + attach, unit_bond, Default::default())?;
        for _ in 1..per_arm {
            let u = append(&mut out, &unit);
            out.add_bond(a0 + arm_len - 1, u + attach, 1, Default::default())?;
        }
        // The stated configuration, drawn: the atom before the imine bond, the bond, and the
        // atom after it, which is on the far side for E and on the near side for Z.
        if let (Some(i), Some(c)) = (double, config) {
            let before = if i == 0 { site } else { a0 + i - 1 };
            let (x, y) = (a0 + i, a0 + i + 1);
            let len = 30.0;
            let px = out.atoms[before].pos + egui::vec2(len, 0.0);
            let py = px + egui::vec2(0.5 * len, 0.87 * len);
            let pq = py + if c == 'E' { egui::vec2(len, 0.0) } else { egui::vec2(-0.5 * len, 0.87 * len) };
            out.atoms[x].pos = px;
            out.atoms[y].pos = py;
            if i + 2 < arm_len {
                out.atoms[a0 + i + 2].pos = pq;
            } else {
                let shift = pq - out.atoms[u0 + attach].pos;
                for a in u0..out.atoms.len() {
                    out.atoms[a].pos += shift;
                }
            }
        }
    }
    if double.is_some() && config.is_some() {
        return Some(crate::formats::write_smiles_stereo(&out));
    }
    Some(crate::formats::write_smiles(&out))
}
