//! Names of metal complexes by additive nomenclature (IUPAC 2005 Red Book, IR-9), and the
//! reverse.
//!
//! A complex is drawn as one structure with a single d-block metal atom; every atom bonded to
//! the metal is a donor atom, whatever the bond style (plain, dashed, wedged). With the metal
//! taken away, each piece is a ligand. A donor's charge in the free ligand follows from what
//! the drawing shows: a carboxylate O bonded to C and to the metal shows no hydrogen, so the
//! free ligand has O⁻ there; an O written "OH2" keeps both hydrogens (aqua). A nitrogen or
//! phosphorus donor with three bonds or fewer besides the metal is taken as a neutral amine or
//! phosphane, the usual reading of such drawings; but where every ligand is one drawn a hydrogen
//! short of that, and the metal would be left with the oxidation number 0, they are the anions
//! they are drawn as ("bis(N-methylmethanaminido)zinc(II)").
//!
//! Ligands are cited in alphabetical order with "di", "tri" (or "bis", "tris" for names in
//! enclosing marks), then the metal with its oxidation number: "tetraamminecopper(II)",
//! "dichloridobis(triphenylphosphine)palladium(II)". A ligand bound through more than one
//! atom, or through one of several atoms of an element, has the κ convention (IR-9.2.4.2):
//! "κ²N" when every N of the ligand binds, otherwise the donor atoms with their locants,
//! "κ³N¹,N⁴,N⁷,κ²O¹,O⁷". Ligands bound through neighbouring carbons have the hapto symbol
//! (IR-9.2.4.3): "(η⁵-cyclopentadienyl)", "(η⁶-benzene)", "(η³-2-methylallyl)"; such complexes take
//! the charge number of an ion, not an oxidation number (IR-10). Anything else gets no name
//! rather than a wrong one: more than one metal, bridging ligands, η bonds to atoms other
//! than carbon, and anionic ligands other than halide, oxide, hydroxide, cyanide and the
//! anions of carboxylic acids, alcohols and thiols.

use crate::doc::{Atom, Bond, Doc};
use crate::elements;
use std::collections::{HashMap, HashSet};

/// d-block metals (and lanthanum).
pub fn is_metal(z: u8) -> bool {
    matches!(z, 21..=30 | 39..=48 | 57 | 72..=80)
}

/// True when the drawing holds a metal atom (named here, not by the organic namer).
pub fn has_metal(d: &Doc) -> bool {
    (0..d.atoms.len()).any(|i| is_metal(d.atoms[i].el) && d.atoms[i].label.is_none() && !ocene(d, i))
}

/// Whether a metal atom is that of a metallocene, which is named as a ring system.
fn ocene(d: &Doc, i: usize) -> bool {
    crate::metallocene::rank(d.atoms[i].el).is_some() && crate::metallocene::is_centre(d, i)
}

/// Element and hydrogen count of a simple hydride label: "NH3", "H3N", "OH2", "H2O", "OH".
fn label_hydride(label: &str) -> Option<(u8, i32)> {
    let mut h = 0;
    let mut heavy: Option<u8> = None;
    let ch: Vec<char> = label.chars().collect();
    let mut i = 0;
    while i < ch.len() {
        if !ch[i].is_ascii_uppercase() {
            return None;
        }
        let mut sym = ch[i].to_string();
        i += 1;
        if i < ch.len() && ch[i].is_ascii_lowercase() {
            sym.push(ch[i]);
            i += 1;
        }
        let mut num = String::new();
        while i < ch.len() && ch[i].is_ascii_digit() {
            num.push(ch[i]);
            i += 1;
        }
        let k: i32 = if num.is_empty() { 1 } else { num.parse().ok().filter(|k| (1..=99).contains(k))? };
        if sym == "H" {
            h += k;
        } else {
            if heavy.is_some() || k != 1 {
                return None;
            }
            heavy = Some(elements::by_symbol(&sym)?);
        }
    }
    Some((heavy?, h))
}

/// A complex as found in a drawing.
struct Found {
    d: Doc,
    metal: usize,
    /// Change of charge of each donor atom in the free ligand (0, −1, −2).
    delta: HashMap<usize, i32>,
    /// Ligands: their atoms.
    ligands: Vec<Vec<usize>>,
    /// Donor atoms of η-bonded ligands.
    hapto: HashSet<usize>,
    /// Carbene carbons drawn C=M ("…-2-ylidene" ligands, neutral). Such drawings put the
    /// metal's charge two lower for each one (the C=M bond is two dative electrons).
    carbene: HashSet<usize>,
    /// Nitrogen, phosphorus and arsenic donors drawn with fewer hydrogens than the neutral ligand
    /// has, and how many fewer.
    open: HashMap<usize, i32>,
}

fn find(d0: &Doc) -> Option<Found> {
    let metals: Vec<usize> = (0..d0.atoms.len()).filter(|&i| is_metal(d0.atoms[i].el) && d0.atoms[i].label.is_none() && !ocene(d0, i)).collect();
    let [metal] = metals.as_slice() else { return None };
    let metal = *metal;
    // Hydrogens written in labels of donor atoms, before the labels become atoms.
    let mut label_h: HashMap<usize, i32> = HashMap::new();
    for x in d0.neighbors(metal) {
        if let Some((_, h)) = d0.atoms[x].label.as_deref().and_then(label_hydride) {
            label_h.insert(x, h);
        }
    }
    // Simple hydride labels become their atom; others ("PPh3", "OAc") are expanded.
    let mut d1 = d0.clone();
    for a in d1.atoms.iter_mut() {
        if let Some((el, _)) = a.label.as_deref().and_then(label_hydride) {
            a.el = el;
            a.label = None;
        }
    }
    // Hydrogens stated on the metal are ligands ("Cl[ZnH]").
    for _ in 0..d1.atoms[metal].hydrogens.take().unwrap_or(0) {
        let pos = d1.atoms[metal].pos;
        let h = d1.add_atom(pos, 1);
        d1.bonds.push(bond(metal, h, 1));
    }
    let mut d = crate::formats::expand_labels(&d1);
    if d.fragments().len() != 1 || d.atoms.iter().any(|a| a.label.is_some() || a.el == 0 || a.radical != 0 || a.isotope != 0) {
        return None;
    }
    if d.atoms[metal].radical != 0 {
        return None;
    }
    let mut donors: Vec<usize> = d.neighbors(metal);
    donors.sort();
    donors.dedup();
    if donors.is_empty() || donors.len() != d.degree(metal) {
        return None;
    }
    // η bonding (IR-9.2.4.3): donor atoms bonded to each other share the metal; only carbon
    // is read this way.
    let mut hapto: HashSet<usize> = HashSet::new();
    for b in &d.bonds {
        if b.a != metal && b.b != metal && donors.contains(&b.a) && donors.contains(&b.b) {
            if d.atoms[b.a].el != 6 || d.atoms[b.b].el != 6 {
                return None;
            }
            hapto.insert(b.a);
            hapto.insert(b.b);
        }
    }
    let mut delta = HashMap::new();
    let mut open = HashMap::new();
    let mut carbene = HashSet::new();
    for &x in &donors {
        let a = &d.atoms[x];
        if is_metal(a.el) {
            return None;
        }
        let mb = d.bonds[d.find_bond(x, metal)?].order as i32;
        if hapto.contains(&x) {
            if mb != 1 {
                return None;
            }
            delta.insert(x, 0);
            continue;
        }
        let used = d.bond_order_sum(x) - mb;
        let v0 = *elements::charged_valences(a.el, a.charge as i32).first()?;
        // Carbon monoxide and nitric oxide are neutral ligands.
        let only = |el: u8, ord: u8| d.degree(x) == 2 && d.bonds.iter().any(|b| (b.a == x || b.b == x) && b.order == ord && d.atoms[b.other(x)].el == el);
        if a.charge == 0 && ((a.el == 6 && only(8, 3)) || (a.el == 7 && only(8, 2))) {
            delta.insert(x, 0);
            continue;
        }
        // A carbene: C=M with two more single bonds and no hydrogen.
        if a.el == 6 && a.charge == 0 && mb == 2 && d.degree(x) == 3 && used == 2 && d.implicit_h(x) == 0 {
            delta.insert(x, 0);
            carbene.insert(x);
            continue;
        }
        let h = match label_h.get(&x) {
            Some(&h) => h,
            None if matches!(a.el, 7 | 15 | 33) => (v0 - used).max(0),
            None => d.implicit_h(x),
        };
        let h = h.min((v0 - used).max(0));
        if matches!(a.el, 7 | 15 | 33) && a.charge == 0 && mb == 1 && !label_h.contains_key(&x) && d.implicit_h(x) < h {
            open.insert(x, h - d.implicit_h(x));
        }
        let dl = used + h - v0;
        if !(-2..=0).contains(&dl) {
            return None;
        }
        delta.insert(x, dl);
    }
    // Ligands: pieces left when the metal goes.
    let adj = d.adjacency();
    let mut seen = vec![false; d.atoms.len()];
    seen[metal] = true;
    let mut ligands = Vec::new();
    for &x in &donors {
        if seen[x] {
            continue;
        }
        let mut comp = vec![x];
        seen[x] = true;
        let mut k = 0;
        while k < comp.len() {
            for &(v, _) in &adj[comp[k]] {
                if !seen[v] {
                    seen[v] = true;
                    comp.push(v);
                }
            }
            k += 1;
        }
        comp.sort();
        ligands.push(comp);
    }
    // (The free ligand's own bonds tell the hydrogens of its donor atoms.)
    for &x in &donors {
        d.atoms[x].hydrogens = None;
    }
    Some(Found { d, metal, delta, ligands, hapto, carbene, open })
}

/// The ligand as a structure of its own, with donor charges as given; also the map from the
/// complex's atom numbers to the ligand's.
fn ligand_doc(d: &Doc, atoms: &[usize], charges: &HashMap<usize, i32>) -> (Doc, HashMap<usize, usize>) {
    let map: HashMap<usize, usize> = atoms.iter().enumerate().map(|(k, &a)| (a, k)).collect();
    let mut l = Doc::default();
    for &a in atoms {
        let mut at: Atom = d.atoms[a].clone();
        at.charge += *charges.get(&a).unwrap_or(&0) as i8;
        l.atoms.push(at);
    }
    for b in &d.bonds {
        if let (Some(&x), Some(&y)) = (map.get(&b.a), map.get(&b.b)) {
            let mut nb: Bond = b.clone();
            nb.a = x;
            nb.b = y;
            // (A wavy bond stays: it says that the configuration of a double bond is open, and the
            // drawing would tell E or Z otherwise.)
            if nb.stereo != crate::doc::Stereo::Wavy {
                nb.stereo = Default::default();
            }
            l.bonds.push(nb);
        }
    }
    (l, map)
}

/// Superscript digits for κ locants: "4" → "⁴", "1′" → "¹′".
fn sup(s: &str) -> Option<String> {
    s.chars()
        .map(|c| match c {
            '0'..='9' => Some(['⁰', '¹', '²', '³', '⁴', '⁵', '⁶', '⁷', '⁸', '⁹'][c as usize - '0' as usize]),
            '′' | '″' | '‴' => Some(c),
            _ => None,
        })
        .collect()
}

fn sup_count(k: usize) -> String {
    if k == 1 { String::new() } else { sup(&k.to_string()).unwrap_or_default() }
}

/// Simple ligands named without the organic namer: (name, needs κ).
fn simple_ligand(d: &Doc, atoms: &[usize], donor: usize, delta: i32) -> Option<Option<(&'static str, &'static str)>> {
    let el = d.atoms[donor].el;
    let charge = d.atoms[donor].charge as i32 + delta;
    if atoms.len() == 1 {
        let name = match (el, charge) {
            (1, -1) => "hydrido",
            (9, -1) => "fluorido",
            (17, -1) => "chlorido",
            (35, -1) => "bromido",
            (53, -1) => "iodido",
            (8, -2) => "oxido",
            (8, -1) => "hydroxido",
            (8, 0) => "aqua",
            (16, -2) => "sulfido",
            (16, -1) => "sulfanido",
            (7, 0) => "ammine",
            (7, -1) => "azanido",
            _ => return None,
        };
        return Some(Some((name, "")));
    }
    if atoms.len() == 2 {
        let other = *atoms.iter().find(|&&a| a != donor)?;
        let ord = d.bonds.iter().find(|b| (b.a == donor && b.b == other) || (b.b == donor && b.a == other))?.order;
        let oe = d.atoms[other].el;
        if d.atoms[other].charge != 0 {
            return Some(None);
        }
        return Some(match (el, oe, ord, charge) {
            (6, 8, 3, _) => Some(("carbonyl", "")),
            (7, 8, 2, 0) => Some(("nitrosyl", "")),
            (6, 7, 3, -1) => Some(("cyanido", "")),
            _ => None,
        });
    }
    Some(None)
}

/// The name of one ligand ("chlorido", "(pyridine)", "(acetato-κO)") and its charge.
fn ligand_name(f: &Found, atoms: &[usize]) -> Option<(String, i32, bool)> {
    let d = &f.d;
    let donors: Vec<usize> = atoms.iter().copied().filter(|a| f.delta.contains_key(a)).collect();
    let charge: i32 = atoms.iter().map(|&a| d.atoms[a].charge as i32).sum::<i32>() + donors.iter().map(|a| f.delta[a]).sum::<i32>();
    if donors.iter().any(|a| f.hapto.contains(a)) {
        return hapto_name(f, atoms, &donors);
    }
    if let [c] = donors[..] {
        // A carbanion ligand bound by one bond: "[(4-fluorophenyl)ethynyl]", "(1,3-selenazol-5-yl)" (IR-10.2.2).
        let simple = matches!(simple_ligand(d, atoms, c, f.delta[&c]), Some(Some(_)));
        if d.atoms[c].el == 6 && f.delta[&c] == -1 && !simple && !f.carbene.contains(&c) && !f.hapto.contains(&c) && atoms.len() > 1 {
            // (A group with a carboxy group of its own is named by its free valence: on benzoic acid
            // it could become the parent itself. "(2-carboxyphenyl)chloridomercury(II)")
            let acid = |a: usize| {
                let on = |k: u8, free: bool| d.bonds.iter().any(|b| (b.a == a || b.b == a) && b.order == k && d.atoms[b.other(a)].el == 8 && (!free || d.degree(b.other(a)) == 1));
                d.atoms[a].el == 6 && on(2, false) && on(1, true)
            };
            if !crate::smallacids::off() && atoms.iter().any(|&a| acid(a)) && atoms.iter().all(|&a| d.atoms[a].charge == 0) {
                if let Some(p) = crate::thiocarbonic::group_name(d, f.metal, c) {
                    return Some((format!("({p})"), -1, true));
                }
            }
            let (l, map) = ligand_doc(d, atoms, &HashMap::new());
            let all: Vec<usize> = (0..l.atoms.len()).collect();
            if let Some(p) = host_prefix(&l, &all, map[&c], 1).filter(|p| p.ends_with("yl") || p.ends_with("yl)")) {
                let inner = p.strip_prefix('(').and_then(|x| x.strip_suffix(')')).unwrap_or(&p).to_string();
                return Some((format!("({})", inner), -1, true));
            }
        }
        if f.carbene.contains(&c) {
            // "(1,3-dimethyl-1,3-dihydro-2H-imidazol-2-ylidene)": the group's own name.
            let (l, map) = ligand_doc(d, atoms, &HashMap::new());
            let all: Vec<usize> = (0..l.atoms.len()).collect();
            let p = host_prefix(&l, &all, map[&c], 2)?;
            if !p.ends_with("ylidene") && !p.ends_with("ylidene)") {
                return None;
            }
            let inner = p.strip_prefix('(').and_then(|x| x.strip_suffix(')')).unwrap_or(&p).to_string();
            return Some((format!("({})", inner), 0, true));
        }
    }
    if donors.len() == 1 {
        match simple_ligand(d, atoms, donors[0], f.delta[&donors[0]])? {
            Some((name, kappa)) => {
                return Some(if kappa.is_empty() { (name.to_string(), charge, false) } else { (format!("({}-{})", name, kappa), charge, true) });
            }
            None => {}
        }
    }
    // An amide, phosphide or imide ion: "(N-methylmethanaminido)", "(2,5-dioxopyrrolidin-1-ido)".
    if let [x] = donors[..]
        && matches!(d.atoms[x].el, 7 | 15 | 33)
        && f.delta[&x] == -1
    {
        if atoms.iter().filter(|&&a| d.atoms[a].el == d.atoms[x].el).count() != 1 {
            return None;
        }
        let (l, _) = ligand_doc(d, atoms, &f.delta);
        let n = crate::names::structure_names(&l).0?;
        return Some((format!("({}ido)", n.strip_suffix("ide")?), charge, true));
    }
    // An organic ligand: named as the neutral compound (anionic donors protonated), then
    // "…ic acid" → "…ato", "…ol" → "…olato", "…thiol" → "…thiolato".
    let (l, map) = ligand_doc(d, atoms, &HashMap::new());
    if !l.atoms.iter().any(|a| a.el == 6) {
        return None;
    }
    let (mut name, mut numbering) = crate::iupac::structure_to_name_raw(&l)?;
    let anionic: Vec<usize> = donors.iter().copied().filter(|a| f.delta[a] < 0).collect();
    // A β-diketonate bound through its enolate O and its C=O: named from the diketone,
    // "pentane-2,4-dionato" (acac), as the keto form with the H off its middle carbon.
    let mut diketonate = false;
    if let Some((keto_name, keto_map)) = diketonate_name(&l, &anionic.iter().map(|a| map[a]).collect::<Vec<_>>()) {
        name = keto_name;
        numbering = keto_map;
        diketonate = true;
    }
    if !anionic.is_empty() && !diketonate {
        if anionic.iter().any(|&a| f.delta[&a] != -1 || !matches!(d.atoms[a].el, 8 | 16)) {
            return None;
        }
        // Each anionic donor: an acid O (on a C=O carbon) or an alcohol or thiol.
        let acid_o = |a: usize| d.neighbors(a).into_iter().filter(|&c| c != f.metal).any(|c| d.atoms[c].el == 6 && d.bonds.iter().any(|b| (b.a == c || b.b == c) && b.order == 2 && d.atoms[b.other(c)].el == 8));
        let all_acid = anionic.iter().all(|&a| d.atoms[a].el == 8 && acid_o(a));
        let none_acid = anionic.iter().all(|&a| !acid_o(a));
        // (A phosphanone is no hydroxy compound by name, but its anion is an olate:
        // "2-(diphenylphosphinoyl)phenolato".)
        if none_acid && !name.ends_with("ol") && !crate::smallacids::off() {
            let ends: Vec<usize> = anionic.iter().map(|a| map[a]).collect();
            if let Some((n, m)) = crate::iupac::raw_with_suffix_on(&l, &ends).filter(|x| x.0.ends_with("ol")) {
                (name, numbering) = (n, m);
            }
        }
        let k = anionic.len();
        let count_of = |word: &str| -> usize {
            // "…-1,7-dicarboxylic acid": the multiplier just before the suffix word.
            let head = &name[..name.len() - word.len()];
            for (m, w) in [(4, "tetra"), (3, "tri"), (2, "di")] {
                if head.ends_with(w) {
                    return m;
                }
            }
            1
        };
        let new = if all_acid && name.ends_with("ic acid") {
            let word = if name.ends_with("carboxylic acid") { "carboxylic acid" } else if name.ends_with("oic acid") { "oic acid" } else { "ic acid" };
            if count_of(word) != k {
                return None;
            }
            format!("{}ato", &name[..name.len() - "ic acid".len()])
        } else if none_acid && anionic.iter().all(|&a| d.atoms[a].el == 16) && name.ends_with("thiol") {
            if count_of("thiol") != k {
                return None;
            }
            format!("{}ato", name)
        } else if none_acid && anionic.iter().all(|&a| d.atoms[a].el == 8) && name.ends_with("ol") && !name.ends_with("thiol") {
            if count_of("ol") != k {
                return None;
            }
            format!("{}ato", name)
        } else {
            return None;
        };
        name = new;
    }
    // κ: needed for more than one donor, or one of several atoms of its element.
    let mut kappa: Vec<String> = Vec::new();
    let mut els: Vec<u8> = donors.iter().map(|&a| d.atoms[a].el).collect();
    els.sort_by_key(|&e| elements::symbol(e));
    els.dedup();
    let need = donors.len() > 1 || atoms.iter().filter(|&&a| d.atoms[a].el == d.atoms[donors[0]].el).count() > 1;
    if need {
        for e in els {
            let sym = elements::symbol(e);
            let ds: Vec<usize> = donors.iter().copied().filter(|&a| d.atoms[a].el == e).collect();
            let all = atoms.iter().filter(|&&a| d.atoms[a].el == e).count();
            if ds.len() == all {
                kappa.push(format!("κ{}{}", sup_count(ds.len()), sym));
                continue;
            }
            // Each donor's locant: its own, or that of the nearest numbered atom within two
            // bonds ("O¹" for the carboxylate on N1).
            let loc_of = |x: usize| -> Option<String> {
                let lx = map[&x];
                numbering.get(&lx).cloned().or_else(|| {
                    let n1: Vec<usize> = l.neighbors(lx);
                    n1.iter().find_map(|y| numbering.get(y).cloned()).or_else(|| n1.iter().flat_map(|&y| l.neighbors(y)).filter(|&z| z != lx).find_map(|z| numbering.get(&z).cloned()))
                })
            };
            let mut locs: Vec<(u32, String)> = Vec::new();
            for &x in &ds {
                let loc = loc_of(x)?;
                let key: u32 = loc.chars().take_while(|c| c.is_ascii_digit()).collect::<String>().parse().ok()?;
                locs.push((key, loc));
            }
            // No locants when the other atoms of the element sit at the donors' places only
            // (the second O of a carboxylate): "acetato-κO".
            let terminal = |a: usize| l.degree(map[&a]) == 1;
            let geminal = |a: usize, b: usize| terminal(a) && terminal(b) && l.neighbors(map[&a]) == l.neighbors(map[&b]);
            let paired = atoms.iter().filter(|&&a| d.atoms[a].el == e && !ds.contains(&a)).all(|&a| ds.iter().any(|&x| geminal(a, x)));
            if paired && locs.windows(2).all(|w| w[0].1 != w[1].1) {
                kappa.push(format!("κ{}{}", sup_count(ds.len()), sym));
                continue;
            }
            locs.sort();
            // (Of like places on a symmetrical ligand the lowest: "(2,2′-bipyridine-κN¹)".)
            if donors.len() == ds.len() && ds.len() < 4 {
                let same: Vec<usize> = atoms.iter().copied().filter(|&a| d.atoms[a].el == e).collect();
                // (Two sets of atoms are alike when the ligand with a mark on each atom of the
                // one and of the other holds the same kinds of atoms, hydrogens and charges
                // counted: N1 and N2 of pyrazole are not.)
                let marked = |at: &[usize]| {
                    let mut u = l.clone();
                    at.iter().for_each(|a| u.atoms[map[a]].isotope = 99);
                    let mut kinds = crate::multiplic::atom_classes(&u);
                    kinds.sort_unstable();
                    kinds
                };
                let own = marked(&ds);
                for set in crate::polyol::choose(&same, ds.len()) {
                    let other: Option<Vec<(u32, String)>> = set.iter().map(|&x| loc_of(x).and_then(|loc| Some((loc.chars().take_while(|c| c.is_ascii_digit()).collect::<String>().parse().ok()?, loc)))).collect();
                    let Some(mut other) = other else { continue };
                    other.sort();
                    if other < locs && marked(&set) == own {
                        locs = other;
                    }
                }
            }
            if locs.windows(2).any(|w| w[0].1 == w[1].1) {
                return None;
            }
            let parts: Vec<String> = locs.iter().map(|(_, l)| sup(l).map(|s| format!("{}{}", sym, s))).collect::<Option<_>>()?;
            kappa.push(format!("κ{}{}", sup_count(ds.len()), parts.join(",")));
        }
    }
    // One donor of each element: "κ²N,O" (glycinato).
    if kappa.len() > 1 && kappa.iter().all(|k| k.chars().skip(1).all(|c| c.is_ascii_alphabetic())) {
        let atoms_text: Vec<String> = kappa.iter().map(|k| k.chars().skip(1).collect()).collect();
        kappa = vec![format!("κ{}{}", sup_count(atoms_text.len()), atoms_text.join(","))];
    }
    let full = if kappa.is_empty() { name } else { format!("{}-{}", name, kappa.join(",")) };
    Some((format!("({})", full), charge, true))
}

/// A β-diketonate ligand: one enolate O (drawn as an enol O–H in the ligand's own drawing)
/// on C=C–C=O. Its name is the diketone's with "-dione" → "-dionato" ("pentane-2,4-dionato"),
/// the keto form numbered as such.
fn diketonate_name(l: &Doc, enolate_o: &[usize]) -> Option<(String, HashMap<usize, String>)> {
    let [o] = enolate_o[..] else { return None };
    let c1 = *l.neighbors(o).first()?;
    let order = |a: usize, b: usize| l.find_bond(a, b).map(|k| l.bonds[k].order);
    if l.atoms[o].el != 8 || l.neighbors(o).len() != 1 || order(o, c1) != Some(1) {
        return None;
    }
    let c2 = l.neighbors(c1).into_iter().find(|&c| l.atoms[c].el == 6 && order(c1, c) == Some(2))?;
    let c3 = l.neighbors(c2).into_iter().find(|&c| c != c1 && l.atoms[c].el == 6 && l.neighbors(c).iter().any(|&x| l.atoms[x].el == 8 && order(c, x) == Some(2)))?;
    let _ = c3;
    let mut k = l.clone();
    let b1 = k.find_bond(c1, c2)?;
    k.bonds[b1].order = 1;
    let b2 = k.find_bond(o, c1)?;
    k.bonds[b2].order = 2;
    let (name, map) = crate::iupac::structure_to_name_raw(&k)?;
    let stem = name.strip_suffix("dione")?;
    Some((format!("{stem}dionato"), map))
}

/// Pairs of donor atoms joined by the given bonds such that every donor is in one pair: the
/// bonds to make double.
fn pair_donors(l: &Doc, donors: &[usize], bonds: &[usize]) -> Option<Vec<usize>> {
    fn go(l: &Doc, left: &mut Vec<usize>, bonds: &[usize], out: &mut Vec<usize>) -> bool {
        let Some(&x) = left.first() else { return true };
        for &i in bonds {
            let b = &l.bonds[i];
            let y = if b.a == x { b.b } else if b.b == x { b.a } else { continue };
            let Some(k) = left.iter().position(|&a| a == y) else { continue };
            left.remove(k);
            left.remove(0);
            out.push(i);
            if go(l, left, bonds, out) {
                return true;
            }
            out.pop();
            left.insert(0, x);
            left.insert(k, y);
        }
        false
    }
    let mut left = donors.to_vec();
    let mut out = Vec::new();
    go(l, &mut left, bonds, &mut out).then_some(out)
}

/// The prefix for a group on a ring ("methyl", "(trimethylsilyl)"): the group is put on
/// cyclohexane and named.
fn ring_prefix(l: &Doc, group: &[usize], attach: usize) -> Option<String> {
    ring_prefix_with(l, group, attach, 1)
}

/// The "…ylidene" prefix of a carbene ligand: the group is put on acetic acid, which stays
/// the parent whatever rings the group has ("2-(1,3-dimethyl-…-2-ylidene)acetic acid").
pub(crate) fn host_prefix(l: &Doc, group: &[usize], attach: usize, order: u8) -> Option<String> {
    // A group bound by one bond goes on benzoic acid (an acetic acid would take a chain into
    // its own name: "but-3-ynoic acid"), atom 0 para to the acid.
    let (host, word, loc) = if order == 1 { ("C1=CC=C(C=C1)C(=O)O", "benzoic acid", "4-") } else { ("CC(=O)O", "acetic acid", "2-") };
    let mut c = crate::formats::parse_smiles(host).ok()?;
    let base = c.atoms.len();
    let map: HashMap<usize, usize> = group.iter().enumerate().map(|(k, &a)| (a, base + k)).collect();
    for &a in group {
        c.atoms.push(l.atoms[a].clone());
    }
    for b in &l.bonds {
        if let (Some(&x), Some(&y)) = (map.get(&b.a), map.get(&b.b)) {
            let mut nb = b.clone();
            nb.a = x;
            nb.b = y;
            nb.stereo = Default::default();
            c.bonds.push(nb);
        }
    }
    c.bonds.push(bond(0, map[&attach], order));
    let (name, _) = crate::assembly::without(|| crate::iupac::structure_to_name_raw(&c))?;
    let p = name.strip_suffix(word)?;
    // (The host's own C=C has no E/Z in the ligand.)
    let p = ["(2\u{39e})-", "(2E)-", "(2Z)-", "(\u{39e})-", "(E)-", "(Z)-"].iter().find_map(|w| p.strip_prefix(w)).filter(|_| order == 2).unwrap_or(p);
    let p = p.strip_prefix(loc).unwrap_or(p);
    (!p.is_empty() && !p.ends_with('-')).then(|| p.to_string())
}

/// As `ring_prefix`, the group joined by a bond of the given order.
fn ring_prefix_with(l: &Doc, group: &[usize], attach: usize, order: u8) -> Option<String> {
    let mut c = Doc::default();
    for _ in 0..6 {
        c.atoms.push(Atom::new(Default::default(), 6));
    }
    for i in 0..6 {
        c.bonds.push(bond(i, (i + 1) % 6, 1));
    }
    let map: HashMap<usize, usize> = group.iter().enumerate().map(|(k, &a)| (a, 6 + k)).collect();
    for &a in group {
        c.atoms.push(l.atoms[a].clone());
    }
    for b in &l.bonds {
        if let (Some(&x), Some(&y)) = (map.get(&b.a), map.get(&b.b)) {
            let mut nb = b.clone();
            nb.a = x;
            nb.b = y;
            nb.stereo = Default::default();
            c.bonds.push(nb);
        }
    }
    c.bonds.push(bond(0, map[&attach], order));
    let (name, _) = crate::assembly::without(|| crate::iupac::structure_to_name_raw(&c))?;
    // (A group with a ring that comes before cyclohexane, as benzene does, goes on an acid.)
    let Some(p) = name.strip_suffix("cyclohexane") else {
        return host_prefix(l, group, attach, order).filter(|p| order == 1 && !crate::chem::sssr(&c).is_empty() && !p.contains(' '));
    };
    (!p.is_empty() && !p.ends_with('-')).then(|| p.to_string())
}

/// The name of an η-bonded ligand (IR-9.2.4.3, IR-10.2.5): "(η⁶-benzene)",
/// "(η⁴-cycloocta-1,5-diene)", "(η⁵-cyclopentadienyl)", "(η⁵-pentamethylcyclopentadienyl)",
/// "(η³-allyl)". Only ligands bound through all their C=C bonds, or through a whole
/// five- or seven-membered ring, or an allyl group, are named.
fn hapto_name(f: &Found, atoms: &[usize], donors: &[usize]) -> Option<(String, i32, bool)> {
    let d = &f.d;
    if donors.iter().any(|a| !f.hapto.contains(a)) {
        return None;
    }
    let n = donors.len();
    let (mut l, map) = ligand_doc(d, atoms, &HashMap::new());
    if l.atoms.iter().any(|a| a.charge != 0) {
        return None;
    }
    let ld: Vec<usize> = donors.iter().map(|a| map[a]).collect();
    let is_d = |x: usize| ld.contains(&x);
    let dd: Vec<usize> = (0..l.bonds.len()).filter(|&i| is_d(l.bonds[i].a) && is_d(l.bonds[i].b)).collect();
    // Whether the donors are one connected piece (two C=C bonds of a diene need not be).
    let mut reach = vec![ld[0]];
    let mut k = 0;
    while k < reach.len() {
        for &i in &dd {
            let b = &l.bonds[i];
            for (p, q) in [(b.a, b.b), (b.b, b.a)] {
                if p == reach[k] && !reach.contains(&q) {
                    reach.push(q);
                }
            }
        }
        k += 1;
    }
    let eta = format!("η{}", sup(&n.to_string())?);
    // Bonds to the metal drawn in place of the π bonds (single bonds between the donors):
    // the free ligand has double bonds there.
    if dd.iter().all(|&i| l.bonds[i].order == 1) {
        if let Some(pairs) = pair_donors(&l, &ld, &dd) {
            for i in pairs {
                l.bonds[i].order = 2;
            }
        }
    }
    // A closed-shell ligand bound through all its C=C bonds, by its own name.
    let cc: HashSet<usize> = l.bonds.iter().filter(|b| b.order == 2 && l.atoms[b.a].el == 6 && l.atoms[b.b].el == 6).flat_map(|b| [b.a, b.b]).collect();
    if cc == ld.iter().copied().collect::<HashSet<_>>() {
        let (mut name, _) = crate::iupac::structure_to_name_raw(&l)?;
        // Ring C=C bonds bound to a metal are cis; E/Z read from the drawing, bent by the
        // bonds to the metal, would mislead: "(η⁴-cycloocta-1,5-diene)".
        let in_ring: HashSet<(usize, usize)> = crate::chem::sssr(&l).iter().flat_map(|r| (0..r.len()).map(|i| (r[i].min(r[(i + 1) % r.len()]), r[i].max(r[(i + 1) % r.len()])))).collect();
        let ring_only = l.bonds.iter().filter(|b| b.order == 2 && l.atoms[b.a].el == 6 && l.atoms[b.b].el == 6).all(|b| in_ring.contains(&(b.a.min(b.b), b.a.max(b.b))));
        if ring_only && name.starts_with('(') {
            if let Some(end) = name.find(")-") {
                let desc = &name[1..end];
                if desc.split(',').all(|x| x.ends_with(['E', 'Z']) && x[..x.len() - 1].chars().all(|c| c.is_ascii_digit())) {
                    name = name[end + 2..].to_string();
                }
            }
        }
        return Some((format!("({}-{})", eta, name), 0, true));
    }
    if reach.len() != n {
        return None;
    }
    // Allyl (three carbons in a row), cyclopentadienyl and cycloheptatrienyl, with groups on
    // them.
    let deg = |x: usize| dd.iter().filter(|&&i| l.bonds[i].a == x || l.bonds[i].b == x).count();
    let chain = n == 3 && dd.len() == 2;
    let base = match n {
        3 if chain => "allyl",
        5 => "cyclopentadienyl",
        7 => "cycloheptatrienyl",
        _ => return None,
    };
    if !chain && (ld.iter().any(|&x| deg(x) != 2) || dd.len() != n) {
        return None;
    }
    let first = if chain { *ld.iter().find(|&&x| deg(x) == 1)? } else { ld[0] };
    let mut ring = vec![first];
    while ring.len() < n {
        let last = *ring.last()?;
        let next = dd.iter().map(|&i| &l.bonds[i]).find_map(|b| {
            let y = if b.a == last { b.b } else if b.b == last { b.a } else { return None };
            (!ring.contains(&y)).then_some(y)
        })?;
        ring.push(next);
    }
    // Groups: the pieces left when the ring or chain goes, each on one of its atoms by a
    // single bond (two on an end of the allyl chain).
    let mut seen: Vec<bool> = (0..l.atoms.len()).map(|a| is_d(a)).collect();
    let mut on: HashMap<usize, Vec<String>> = HashMap::new();
    for start in 0..l.atoms.len() {
        if seen[start] {
            continue;
        }
        let mut comp = vec![start];
        seen[start] = true;
        let mut k = 0;
        while k < comp.len() {
            for y in l.neighbors(comp[k]) {
                if !seen[y] {
                    seen[y] = true;
                    comp.push(y);
                }
            }
            k += 1;
        }
        let links: Vec<&Bond> = l.bonds.iter().filter(|b| (is_d(b.a) && comp.contains(&b.b)) || (is_d(b.b) && comp.contains(&b.a))).collect();
        let [link] = links.as_slice() else { return None };
        if link.order != 1 {
            return None;
        }
        let (r, attach) = if is_d(link.a) { (link.a, link.b) } else { (link.b, link.a) };
        let room = if chain && deg(r) == 1 { 2 } else { 1 };
        let here = on.entry(r).or_default();
        if here.len() == room {
            return None;
        }
        here.push(ring_prefix(&l, &comp, attach)?);
    }
    let key = |p: &str| p.chars().filter(|c| c.is_ascii_lowercase()).collect::<String>();
    // Lowest locants, then the lowest to the group cited first.
    let mut best: Option<(Vec<usize>, Vec<usize>, Vec<(String, usize)>)> = None;
    for s in if chain { 0..1 } else { 0..n } {
        for dir in [1, n - 1] {
            let at = |i: usize| if chain { ring[if dir == 1 { i } else { n - 1 - i }] } else { ring[(s + dir * i) % n] };
            let mut subs: Vec<(String, usize)> = (0..n).flat_map(|i| on.get(&at(i)).into_iter().flatten().map(move |p| (p.clone(), i + 1))).collect();
            subs.sort_by(|a, b| key(&a.0).cmp(&key(&b.0)).then(a.1.cmp(&b.1)));
            let mut set: Vec<usize> = subs.iter().map(|x| x.1).collect();
            let cited = set.clone();
            set.sort();
            if best.as_ref().is_none_or(|b| (&set, &cited) < (&b.0, &b.1)) {
                best = Some((set, cited, subs));
            }
        }
    }
    let (_, _, subs) = best?;
    let mut groups: Vec<(String, Vec<usize>)> = Vec::new();
    for (p, loc) in subs {
        match groups.iter_mut().find(|g| g.0 == p) {
            Some(g) => g.1.push(loc),
            None => groups.push((p, vec![loc])),
        }
    }
    let total: usize = groups.iter().map(|g| g.1.len()).sum();
    // Every ring position is alike: "(η⁵-methylcyclopentadienyl)"; allyl groups always have
    // locants, "(η³-2-methylallyl)".
    let bare = !chain && (total == 1 || (groups.len() == 1 && total == n));
    let mut text = String::new();
    for (p, locs) in &groups {
        let k = locs.len();
        let group = if k == 1 {
            p.clone()
        } else if p.starts_with('(') {
            format!("{}{}", MULT_X.get(k)?, p)
        } else if p.chars().any(|c| c.is_ascii_digit()) || MULT.iter().skip(2).any(|m| p.starts_with(m)) {
            format!("{}({})", MULT_X.get(k)?, p)
        } else {
            format!("{}{}", MULT.get(k)?, p)
        };
        if bare {
            text.push_str(&group);
        } else {
            if !text.is_empty() {
                text.push('-');
            }
            let ls: Vec<String> = locs.iter().map(|x| x.to_string()).collect();
            text.push_str(&format!("{}-{}", ls.join(","), group));
        }
    }
    Some((format!("({}-{}{})", eta, text, base), 0, true))
}

/// The metal's name in a complex: "copper", or "cuprate" in an anion.
pub fn metal_word(z: u8, anion: bool) -> String {
    let name = elements::ELEMENTS[z as usize].name.to_lowercase();
    if !anion {
        return name;
    }
    match z {
        29 => "cuprate".into(),
        26 => "ferrate".into(),
        47 => "argentate".into(),
        79 => "aurate".into(),
        42 => "molybdate".into(),
        74 => "tungstate".into(),
        _ => {
            for (end, new) in [("ium", "ate"), ("um", "ate"), ("ese", "ate"), ("y", "ate")] {
                if let Some(h) = name.strip_suffix(end) {
                    return format!("{}{}", h, new);
                }
            }
            format!("{}ate", name)
        }
    }
}

fn roman(k: i32) -> Option<String> {
    let r = ["0", "I", "II", "III", "IV", "V", "VI", "VII", "VIII"];
    let s = r.get(k.unsigned_abs() as usize)?;
    Some(if k < 0 { format!("−{}", s) } else { s.to_string() })
}

const MULT: [&str; 9] = ["", "", "di", "tri", "tetra", "penta", "hexa", "hepta", "octa"];
const MULT_X: [&str; 9] = ["", "", "bis", "tris", "tetrakis", "pentakis", "hexakis", "heptakis", "octakis"];

/// The additive name of a drawn complex, or None.
pub fn complex_name(d0: &Doc) -> Option<String> {
    let mut f = find(d0)?;
    let bare = f.d.atoms.iter().all(|a| a.charge == 0) && f.delta.values().all(|&x| x == 0) && f.ligands.iter().all(|l| l.iter().any(|a| f.open.contains_key(a)));
    if bare {
        for (&x, &h) in &f.open {
            *f.delta.get_mut(&x)? -= h;
        }
    }
    let d = &f.d;
    let mut names: Vec<(String, usize, bool)> = Vec::new();
    let mut lig_charge = 0;
    for atoms in &f.ligands {
        let (n, c, enclosed) = ligand_name(&f, atoms)?;
        lig_charge += c;
        match names.iter_mut().find(|x| x.0 == n) {
            Some(x) => x.1 += 1,
            None => names.push((n, 1, enclosed)),
        }
    }
    let total: i32 = d.atoms.iter().map(|a| a.charge as i32).sum::<i32>() + 2 * f.carbene.len() as i32;
    let ox = total - lig_charge;
    let key = |n: &str| crate::localname::spelling(n).chars().filter(|c| c.is_lowercase() && !matches!(c, 'κ' | 'η')).collect::<String>();
    // (Ligands that differ in their donor atoms alone: the one with more of them first.)
    let donors = |n: &str| n.split_once('κ').and_then(|x| "⁰¹²³⁴⁵⁶⁷⁸⁹".chars().position(|c| x.1.starts_with(c))).unwrap_or(1);
    names.sort_by(|a, b| key(&a.0).cmp(&key(&b.0)).then_with(|| donors(&b.0).cmp(&donors(&a.0))).then_with(|| a.0.cmp(&b.0)));
    let mut out = String::new();
    for (n, k, enclosed) in &names {
        // ("diazanido" would be a ligand of two joined nitrogen atoms: "bis(azanido)".)
        let apart = *k > 1 && n == "azanido";
        if *k > 1 {
            out.push_str(if *enclosed || apart { MULT_X.get(*k)? } else { MULT.get(*k)? });
        }
        if apart {
            out.push_str("(azanido)");
        } else {
            out.push_str(n);
        }
    }
    out.push_str(&metal_word(d.atoms[f.metal].el, total < 0));
    if f.hapto.is_empty() {
        out.push_str(&format!("({})", roman(ox)?));
    } else if total != 0 {
        // Organometallics: the charge number of an ion, no oxidation number (IR-10).
        out.push_str(&format!("({}{})", total.abs(), if total > 0 { '+' } else { '−' }));
    }
    Some(crate::iupac::nest_enclosures(&out))
}

// ---------------------------------------------------------------------------
// Names to structures.

/// The ligand words read without the organic reader: (name, SMILES with the donor first, and
/// the donor's bond order to the metal).
const SIMPLE: [(&str, &str, u8); 13] = [
    ("aqua", "O", 1),
    ("hydrido", "[H]", 1),
    ("fluorido", "F", 1),
    ("chlorido", "Cl", 1),
    ("bromido", "Br", 1),
    ("iodido", "I", 1),
    ("oxido", "O", 2),
    ("hydroxido", "O", 1),
    ("ammine", "N", 1),
    ("carbonyl", "C#O", 1),
    ("nitrosyl", "N=O", 1),
    ("cyanido-κc", "C#N", 1),
    ("cyanido", "C#N", 1),
];

/// The structure for a complex's name ("tetraamminecopper(ii)"), as SMILES; the name is
/// given in lower case.
pub fn read(name: &str) -> Option<String> {
    let name = match name.trim() {
        "ferrocene" => FERROCENE,
        n => n,
    };
    // The oxidation number "(ii)", the charge number of an ion "(1+)", or neither.
    let mut ox: Option<i32> = None;
    let mut charge = 0;
    let mut head = name;
    if let Some(open) = name.strip_suffix(')').and_then(|n| n.rfind('(')) {
        let tail = &name[open + 1..name.len() - 1];
        let neg = tail.starts_with(['−', '-']);
        let digits = tail.trim_start_matches(['−', '-']);
        let r = ["0", "i", "ii", "iii", "iv", "v", "vi", "vii", "viii"];
        if let Some(k) = r.iter().position(|x| *x == digits) {
            ox = Some(k as i32 * if neg { -1 } else { 1 });
        } else {
            let (num, sign) = match tail.strip_suffix('+') {
                Some(n) => (n, 1),
                None => (tail.strip_suffix(['−', '-'])?, -1),
            };
            charge = sign * num.parse::<i32>().ok()?;
        }
        head = &name[..open];
    }
    // The metal word at the end.
    let mut metal: Option<(u8, usize)> = None;
    for z in (1..elements::ELEMENTS.len() as u8).filter(|&z| is_metal(z)) {
        for anion in [false, true] {
            let w = metal_word(z, anion);
            if head.ends_with(&w) && metal.is_none_or(|m| w.len() > m.1) {
                metal = Some((z, w.len()));
            }
        }
    }
    let (z, wl) = metal?;
    let mut text = &head[..head.len() - wl];
    // Ligands that are ions by a nitrogen or phosphorus atom, drawn with nothing to show it.
    let mut amides = 0;
    // What the rings and allyl groups give as ions, which an oxidation number counts: the
    // cyclopentadienyl and the allyl ion have one charge less, the tropylium ion one more.
    let mut rings = 0;
    // Beside them ligands by their older names, and groups without marks:
    // "dichlorobis(η5-cyclopentadienyl)titanium(IV)", "…dimethylzirconium(IV)".
    const OLDER: [(&str, &str); 9] = [
        ("chloro", "chlorido"), ("bromo", "bromido"), ("iodo", "iodido"), ("fluoro", "fluorido"), ("cyano", "cyanido"), ("hydroxo", "hydroxido"), ("methyl", "methyl"), ("phenyl", "phenyl"), ("hydro", "hydrido"),
    ];
    let hapto = name.contains('η');
    let simple = |rest: &str| -> Option<(&'static str, usize)> {
        let older = || OLDER.iter().filter(|_| hapto).find(|o| rest.starts_with(o.0)).map(|o| (o.1, o.0.len()));
        SIMPLE.iter().find(|s| rest.starts_with(s.0)).map(|s| (s.0, s.0.len())).or_else(older)
    };
    let mut d = Doc::default();
    d.atoms.push(Atom::new(Default::default(), z));
    while !text.is_empty() {
        // A multiplier, then a word or an enclosed name.
        let mut k = 1;
        for (m, w) in MULT_X.iter().enumerate().skip(2).rev().chain(MULT.iter().enumerate().skip(2).rev()) {
            if text.starts_with(w) && text[w.len()..].len() > 2 {
                let rest = &text[w.len()..];
                let enclosed = rest.starts_with(['(', '[', '{']);
                if MULT_X.contains(w) == enclosed || (!enclosed && simple(rest).is_some()) {
                    k = m;
                    text = rest;
                    break;
                }
            }
        }
        let (word, after) = if text.starts_with(['(', '[', '{']) {
            let mut level = 0;
            let mut end = None;
            for (i, c) in text.char_indices() {
                match c {
                    '(' | '[' | '{' => level += 1,
                    ')' | ']' | '}' => {
                        level -= 1;
                        if level == 0 {
                            end = Some(i);
                            break;
                        }
                    }
                    _ => {}
                }
            }
            let e = end?;
            (&text[1..e], &text[e + 1..])
        } else {
            let s = simple(text)?;
            (s.0, &text[s.1..])
        };
        for _ in 0..k {
            add_ligand(&mut d, word)?;
        }
        if word.ends_with("ido") && !SIMPLE.iter().any(|s| s.0 == word) {
            amides += k as i32;
        }
        if word.starts_with('η') {
            rings += k as i32 * if word.ends_with("cyclopentadienyl") || word.ends_with("allyl") { -1 } else if word.ends_with("cycloheptatrienyl") { 1 } else { 0 };
        }
        text = after;
    }
    // The metal's drawn charge: the oxidation number less what the donors gave, or the
    // charge of the whole ion (its ligands are drawn neutral).
    // (The two rings of a metallocene give it nothing: "bis(η⁵-cyclopentadienyl)iron(1+)".)
    let (given, carbenes) = if ocene(&d, 0) {
        (0, 0)
    } else {
        let f = find(&d)?;
        (f.delta.values().sum::<i32>() - amides, f.carbene.len() as i32)
    };
    d.atoms[0].charge = (match ox {
        // (A metallocene "of iron(0)" is the compound itself.)
        Some(0) if ocene(&d, 0) => 0,
        Some(ox) => ox + given + rings,
        None => charge,
    } - 2 * carbenes) as i8;
    Some(crate::formats::write_smiles(&d))
}

/// The systematic name of ferrocene.
pub const FERROCENE: &str = "bis(η⁵-cyclopentadienyl)iron";

/// Superscript digits back to plain ones.
fn plain(s: &str) -> String {
    s.chars()
        .map(|c| match "⁰¹²³⁴⁵⁶⁷⁸⁹".chars().position(|x| x == c) {
            Some(k) => char::from(b'0' + k as u8),
            None => c,
        })
        .collect()
}

/// Substituent prefixes with their locants: "1,1-dimethyl-2-(propan-2-yl)" →
/// [([1, 1], "methyl"), ([2], "(propan-2-yl)")]. Every prefix must have locants.
fn split_prefixes(text: &str) -> Option<Vec<(Vec<usize>, String)>> {
    let mut out = Vec::new();
    let mut rest = text;
    while !rest.is_empty() {
        let digits: String = rest.chars().take_while(|c| c.is_ascii_digit() || *c == ',').collect();
        let locs: Vec<usize> = digits.split(',').map(|x| x.parse().ok()).collect::<Option<_>>()?;
        rest = rest[digits.len()..].strip_prefix('-')?;
        // The prefix runs to the next "-<locants>" after "…yl" or a closing mark.
        let mut depth = 0;
        let mut end = rest.len();
        for (i, c) in rest.char_indices() {
            match c {
                '(' | '[' | '{' => depth += 1,
                ')' | ']' | '}' => depth -= 1,
                '-' if depth == 0 => {
                    let before = &rest[..i];
                    if (before.ends_with("yl") || before.ends_with([')', ']', '}'])) && rest[i + 1..].starts_with(|c: char| c.is_ascii_digit()) {
                        end = i;
                        break;
                    }
                }
                _ => {}
            }
        }
        let mut g = &rest[..end];
        rest = if end < rest.len() { &rest[end + 1..] } else { "" };
        let k = locs.len();
        if k > 1 {
            g = match g.strip_prefix(*MULT_X.get(k)?) {
                Some(x) if x.starts_with(['(', '[', '{']) => x,
                _ => g.strip_prefix(*MULT.get(k)?)?,
            };
        }
        if g.is_empty() {
            return None;
        }
        out.push((locs, g.to_string()));
    }
    Some(out)
}

/// The structure of a substituent prefix ("methyl", "(propan-2-yl)") and its attachment atom,
/// read by putting the group on cyclohexane.
fn group_frag(group: &str) -> Option<(Doc, usize)> {
    let smi = crate::iupac::name_to_smiles(&format!("{}cyclohexane", group))?;
    let frag = crate::formats::parse_smiles(&smi).ok()?;
    for ring in crate::chem::sssr(&frag) {
        let saturated = frag.bonds.iter().filter(|b| ring.contains(&b.a) && ring.contains(&b.b)).all(|b| b.order == 1);
        if ring.len() != 6 || !saturated || ring.iter().any(|&a| frag.atoms[a].el != 6) {
            continue;
        }
        let links: Vec<&Bond> = frag.bonds.iter().filter(|b| ring.contains(&b.a) != ring.contains(&b.b)).collect();
        let [link] = links.as_slice() else { continue };
        if link.order != 1 {
            continue;
        }
        let attach = if ring.contains(&link.a) { link.b } else { link.a };
        let rest: Vec<usize> = (0..frag.atoms.len()).filter(|a| !ring.contains(a)).collect();
        let (g, map) = ligand_doc(&frag, &rest, &HashMap::new());
        return Some((g, map[&attach]));
    }
    None
}

/// Add an η-bonded ligand ("cyclopentadienyl", "benzene", "allyl") bound through n carbons.
/// Its π bonds are drawn as single bonds, the metal bonds taking their place, so every
/// carbon keeps its hydrogens.
fn add_hapto(d: &mut Doc, n: usize, base: &str) -> Option<()> {
    let enyl = [("cyclopentadienyl", 5, "cyclopentane"), ("cycloheptatrienyl", 7, "cycloheptane")];
    let (frag, donors) = if let Some(pre) = base.strip_suffix("allyl") {
        if n != 3 {
            return None;
        }
        let mut frag = crate::formats::parse_smiles("CCC").ok()?;
        let mut count = [0; 3];
        for (locs, group) in split_prefixes(pre)? {
            let (g, attach) = group_frag(&group)?;
            for loc in locs {
                let c = loc.checked_sub(1).filter(|&c| c < 3)?;
                count[c] += 1;
                if count[c] > if c == 1 { 1 } else { 2 } {
                    return None;
                }
                let at = frag.atoms.len();
                append(&mut frag, &g);
                frag.bonds.push(bond(c, at + attach, 1));
            }
        }
        (frag, vec![0, 1, 2])
    } else if let Some((pre, k, alkane)) = enyl.iter().find_map(|(w, k, a)| base.strip_suffix(w).map(|p| (p, *k, *a))) {
        if k != n {
            return None;
        }
        // "pentamethyl": a group on every ring atom.
        let mut pre = pre.to_string();
        if !pre.chars().any(|c| c.is_ascii_digit()) && (pre.starts_with(MULT[k]) || pre.starts_with(MULT_X[k])) {
            let locs: Vec<String> = (1..=k).map(|i| i.to_string()).collect();
            pre = format!("{}-{}", locs.join(","), pre);
        }
        let smi = crate::iupac::name_to_smiles(&format!("{}{}", pre, alkane))?;
        let frag = crate::formats::parse_smiles(&smi).ok()?;
        let rings: Vec<Vec<usize>> = crate::chem::sssr(&frag).into_iter().filter(|r| r.len() == k && r.iter().all(|&a| frag.atoms[a].el == 6)).collect();
        let [ring] = rings.as_slice() else { return None };
        let ring = ring.clone();
        (frag, ring)
    } else {
        let smi = crate::iupac::name_to_smiles(base)?;
        let mut frag = crate::formats::parse_smiles(&smi).ok()?;
        let dbl: Vec<usize> = (0..frag.bonds.len()).filter(|&i| frag.bonds[i].order == 2 && frag.atoms[frag.bonds[i].a].el == 6 && frag.atoms[frag.bonds[i].b].el == 6).collect();
        let mut donors: Vec<usize> = dbl.iter().flat_map(|&i| [frag.bonds[i].a, frag.bonds[i].b]).collect();
        donors.sort();
        donors.dedup();
        if donors.len() != n {
            return None;
        }
        for i in dbl {
            frag.bonds[i].order = 1;
        }
        (frag, donors)
    };
    if donors.len() != n {
        return None;
    }
    let at = d.atoms.len();
    append(d, &frag);
    for x in donors {
        d.bonds.push(bond(0, at + x, 1));
    }
    Some(())
}

/// Add one ligand, bonded to atom 0 (the metal).
fn add_ligand(d: &mut Doc, word: &str) -> Option<()> {
    if let Some(rest) = word.strip_prefix('η') {
        let count: String = rest.chars().take_while(|c| "⁰¹²³⁴⁵⁶⁷⁸⁹0123456789".contains(*c)).collect();
        let n: usize = plain(&count).parse().ok()?;
        return add_hapto(d, n, rest[count.len()..].strip_prefix('-')?);
    }
    let (base, kappa) = match word.split_once("-κ") {
        Some((b, k)) => (b, Some(k)),
        None => (word, None),
    };
    if let Some(s) = SIMPLE.iter().find(|s| s.0 == word || (s.0 == base && kappa.is_none())) {
        let mut frag = crate::formats::parse_smiles(s.1).ok()?;
        match s.0 {
            "aqua" => frag.atoms[0].hydrogens = Some(2),
            "ammine" => frag.atoms[0].hydrogens = Some(3),
            "hydrido" => frag.atoms[0].radical = 0,
            _ => {}
        }
        let at = d.atoms.len();
        append(d, &frag);
        d.bonds.push(bond(0, at, s.2));
        return Some(());
    }
    // An amide, phosphide or imide ion: "n-methylmethanaminido".
    if let Some(stem) = base.strip_suffix("ido") {
        let c: Vec<char> = format!("{stem}ide").chars().collect();
        // (The name comes in small letters; "n" before a hyphen, a comma or a prime is a locant.)
        let locant = |i: usize| c[i] == 'n' && (i == 0 || matches!(c[i - 1], '(' | '[' | '{' | '-' | ',')) && c.get(i + 1).is_some_and(|x| matches!(x, '-' | ',' | '′' | '″'));
        let name: String = (0..c.len()).map(|i| if locant(i) { 'N' } else { c[i] }).collect();
        let mut frag = crate::iupac::read_alone(&name)?;
        let at: Vec<usize> = (0..frag.atoms.len()).filter(|&i| frag.atoms[i].charge != 0).collect();
        let [x] = at[..] else { return None };
        if kappa.is_some() || frag.atoms[x].charge != -1 || !matches!(frag.atoms[x].el, 7 | 15 | 33) {
            return None;
        }
        frag.atoms[x].charge = 0;
        let at = d.atoms.len();
        append(d, &frag);
        d.bonds.push(bond(0, at + x, 1));
        return Some(());
    }
    // Carbenes: "1,3-dimethyl-1,3-dihydro-2h-imidazol-2-ylidene", bound C=M; carbanions
    // ("(4-fluorophenyl)ethynyl"), bound C–M.
    let carbanion = base.ends_with("yl") && !base.ends_with("carbonyl") && !base.ends_with("nitrosyl");
    if (base.ends_with("ylidene") || carbanion) && kappa.is_none() {
        let order = if carbanion { 1 } else { 2 };
        let smi = crate::iupac::name_to_smiles(&if carbanion { format!("4-({})benzoic acid", base) } else { format!("2-({})acetic acid", base) })?;
        let frag = crate::formats::parse_smiles(&smi).ok()?;
        // The acid's C(=O)OH and the carbon it is on (CH= of acetic acid, C1 of benzoic acid).
        let acid_c = (0..frag.atoms.len()).find(|&c| {
            frag.atoms[c].el == 6 && frag.degree(c) == 3 && frag.neighbors(c).iter().filter(|&&o| frag.atoms[o].el == 8 && frag.degree(o) == 1).count() == 2
        })?;
        let ch = *frag.neighbors(acid_c).iter().find(|&&x| frag.atoms[x].el == 6)?;
        let mut host: Vec<usize> = std::iter::once(acid_c).chain(frag.neighbors(acid_c)).collect();
        let attach = if carbanion {
            // The benzene ring of the host; the group is on its atom para to the acid.
            let ring = crate::chem::sssr(&frag).into_iter().find(|r| r.len() == 6 && r.contains(&ch))?;
            let more: Vec<usize> = ring.iter().copied().filter(|a| !host.contains(a)).collect();
            host.extend(more);
            let para = ring.iter().copied().find(|&a| a != ch && frag.neighbors(a).iter().any(|x| !ring.contains(x)))?;
            frag.neighbors(para).into_iter().find(|x| !ring.contains(x))?
        } else {
            frag.bonds.iter().find(|b| (b.a == ch || b.b == ch) && b.order == order && b.other(ch) != acid_c)?.other(ch)
        };
        let rest: Vec<usize> = (0..frag.atoms.len()).filter(|a| !host.contains(a)).collect();
        let (g, map) = ligand_doc(&frag, &rest, &HashMap::new());
        let at = d.atoms.len();
        append(d, &g);
        // The host (C(=O)OH and its CH=) goes; the metal takes the CH='s place.
        d.bonds.push(bond(0, at + map[&attach], order));
        return Some(());
    }
    // β-Diketonates: "pentane-2,4-dionato", bound through both O atoms (the enolate O and the
    // C=O), the H off the carbon between them.
    if let Some(stem) = base.strip_suffix("dionato") {
        let smi = crate::iupac::name_to_smiles(&format!("{stem}dione"))?;
        let mut frag = crate::formats::parse_smiles(&smi).ok()?;
        let order = |f: &Doc, a: usize, b: usize| f.find_bond(a, b).map(|k| f.bonds[k].order);
        let oxo = |f: &Doc, c: usize| f.neighbors(c).into_iter().find(|&o| f.atoms[o].el == 8 && order(f, c, o) == Some(2));
        let mid = (0..frag.atoms.len()).find(|&c| frag.atoms[c].el == 6 && frag.implicit_h(c) >= 1 && frag.neighbors(c).iter().filter(|&&x| frag.atoms[x].el == 6 && oxo(&frag, x).is_some()).count() == 2)?;
        let ends: Vec<usize> = frag.neighbors(mid).into_iter().filter(|&x| frag.atoms[x].el == 6 && oxo(&frag, x).is_some()).collect();
        let (c1, c3) = (ends[0], ends[1]);
        let (o1, o3) = (oxo(&frag, c1)?, oxo(&frag, c3)?);
        let b = frag.find_bond(c1, o1)?;
        frag.bonds[b].order = 1;
        let b = frag.find_bond(c1, mid)?;
        frag.bonds[b].order = 2;
        let at = d.atoms.len();
        append(d, &frag);
        d.bonds.push(bond(0, at + o1, 1));
        d.bonds.push(bond(0, at + o3, 1));
        return Some(());
    }
    // Anionic ligands: read the acid, alcohol or thiol.
    let neutral = if let Some(h) = base.strip_suffix("ato") {
        if h.ends_with("ol") { h.to_string() } else { format!("{}ic acid", h) }
    } else {
        base.to_string()
    };
    let anionic = neutral != base;
    let smi = crate::iupac::name_to_smiles(&neutral)?;
    let frag = crate::formats::parse_smiles(&smi).ok()?;
    let n = frag.atoms.len();
    // Candidate donors of the neutral ligand.
    let acid_or_ol_o = |a: usize| -> bool {
        let at = &frag.atoms[a];
        matches!(at.el, 8 | 16) && frag.degree(a) == 1 && frag.implicit_h(a) == 1
    };
    let donors: Vec<usize> = match kappa {
        None if anionic => (0..n).filter(|&a| acid_or_ol_o(a)).collect(),
        None => {
            let pick = |els: &[u8]| -> Vec<usize> { (0..n).filter(|&a| els.contains(&frag.atoms[a].el)).collect() };
            let p = pick(&[7, 15, 33]);
            let p = if p.is_empty() { pick(&[8, 16]) } else { p };
            if p.len() != 1 {
                return None;
            }
            p
        }
        Some(k) => kappa_donors(&frag, k, anionic)?,
    };
    if donors.is_empty() {
        return None;
    }
    let at = d.atoms.len();
    append(d, &frag);
    for x in donors {
        // (A neutral alcohol or thiol keeps its hydrogen, which has to be shown, and so does an
        // amine, also that of an amino acid whose other donor is the anion.)
        let h = frag.implicit_h(x);
        if (!anionic && matches!(frag.atoms[x].el, 8 | 16 | 34) || matches!(frag.atoms[x].el, 7 | 15 | 33)) && h > 0 {
            d.atoms[at + x].hydrogens = Some(h as u8);
        }
        d.bonds.push(bond(0, at + x, 1));
    }
    Some(())
}

/// Donor atoms for a κ specification such as "³n¹,n⁴,n⁷,κ²o¹,o⁷" (lower case) or "²n".
fn kappa_donors(frag: &Doc, spec: &str, anionic: bool) -> Option<Vec<usize>> {
    let (_, numbering) = crate::iupac::structure_to_name_raw(frag)?;
    let by_loc: HashMap<String, usize> = numbering.iter().map(|(a, l)| (l.clone(), *a)).collect();
    let mut out = Vec::new();
    for seg in spec.split(",κ") {
        // The count, then "n¹,n⁴" or "n".
        let count_text: String = seg.chars().take_while(|c| "⁰¹²³⁴⁵⁶⁷⁸⁹".contains(*c)).collect();
        let count: usize = if count_text.is_empty() { 1 } else { plain(&count_text).parse().ok()? };
        let seg = &seg[count_text.len()..];
        let items: Vec<&str> = seg.split(',').collect();
        let symbols: HashSet<String> = items.iter().map(|i| i.chars().take_while(|c| c.is_ascii_alphabetic()).collect()).collect();
        // "κ²n,o": one atom of each element.
        let count = if items.len() > 1 && symbols.len() == items.len() { 1 } else { count };
        for item in items {
            let sym_len = item.chars().take_while(|c| c.is_ascii_alphabetic()).count();
            let sym: String = item[..sym_len].to_string();
            let mut cs = sym.chars();
            let sym_cap: String = cs.next()?.to_uppercase().chain(cs).collect();
            let el = elements::by_symbol(&sym_cap)?;
            let loc = plain(&item[sym_len..]);
            if loc.is_empty() {
                // Every atom of the element, or (fewer) the acid or alcohol ones.
                let all: Vec<usize> = (0..frag.atoms.len()).filter(|&a| frag.atoms[a].el == el).collect();
                let pick: Vec<usize> = if all.len() == count { all } else { all.into_iter().filter(|&a| anionic && frag.implicit_h(a) == 1).collect() };
                if pick.len() != count {
                    return None;
                }
                out.extend(pick);
                continue;
            }
            let at = *by_loc.get(&loc)?;
            let found = if frag.atoms[at].el == el {
                Some(at)
            } else {
                // Within two bonds of the numbered atom: an acid or alcohol O first.
                let mut near: Vec<usize> = Vec::new();
                for y in frag.neighbors(at) {
                    near.push(y);
                    near.extend(frag.neighbors(y).into_iter().filter(|&z| z != at));
                }
                let cands: Vec<usize> = near.into_iter().filter(|&a| frag.atoms[a].el == el && !numbering.contains_key(&a)).collect::<HashSet<_>>().into_iter().collect();
                let pref: Vec<usize> = cands.iter().copied().filter(|&a| !anionic || frag.implicit_h(a) == 1).collect();
                if pref.len() == 1 { Some(pref[0]) } else { None }
            };
            out.push(found?);
        }
    }
    out.sort();
    out.dedup();
    Some(out)
}

fn append(d: &mut Doc, frag: &Doc) {
    let base = d.atoms.len();
    d.atoms.extend(frag.atoms.iter().cloned());
    for b in &frag.bonds {
        let mut nb = b.clone();
        nb.a += base;
        nb.b += base;
        d.bonds.push(nb);
    }
}

fn bond(a: usize, b: usize, order: u8) -> Bond {
    Bond { a, b, order, stereo: Default::default(), dbl: Default::default(), color: None, extra: None }
}
