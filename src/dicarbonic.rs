//! Carbonic acid with two or more carbon atoms in a row (P-65.2.3): dicarbonic and tricarbonic
//! acid and the others, with all that can take the place of their oxygen atoms and acid groups,
//! and their esters, salts, halides, amides and hydrazides (P-65.5.3.2, P-65.6.3.3.7.2, P-66.1.6,
//! P-66.3.5.2, P-66.4.1.2): "di-tert-butyl 2-methyl-2-imidodicarbonate", "N¹-phenyl-
//! 2-imidodicarbonic diamide", "N¹,N¹-dimethylimidodicarbonimidic diamide", "dicarbonic
//! dichloride".
//!
//! The chain and the words of its name are those of the parent module, `polyacid`. Here are what
//! makes a carbon atom a part of such a chain, which compounds are named by it, and the older
//! names of these compounds: biuret, biguanide, allophanates, iminodicarboxylates.

use super::*;
use crate::thiocarbonic::group_name;

// ---------------------------------------------------------------- structure to name

/// Whether an atom is the carbon atom of carbonic acid or of a derivative of it: one atom on a
/// double bond and two on single bonds, none of which makes it a part of another parent (a
/// ring's nitrogen atom, that of hydrazine).
pub(super) fn centre(d: &Doc, c: usize) -> bool {
    let plain = |i: usize| d.atoms[i].charge == 0 && d.atoms[i].label.is_none();
    let end = |i: usize| d.neighbors(i).len() == 1;
    let far = |a: usize, from: usize| -> Vec<usize> { d.neighbors(a).into_iter().filter(|&x| x != from).collect() };
    let nb = d.neighbors(c);
    if d.atoms[c].el != 6 || !plain(c) || nb.len() != 3 {
        return false;
    }
    let (two, one): (Vec<usize>, Vec<usize>) = nb.into_iter().partition(|&a| order(d, c, a) == 2);
    let [x] = two[..] else { return false };
    let amino = |n: usize| d.atoms[n].el == 7 && plain(n) && end(n) && d.implicit_h(n) == 2;
    // (A nitro or nitroso group on nitrogen is a group like others.)
    let oxide = |n: usize| d.atoms[n].el == 7 && d.neighbors(n).into_iter().any(|o| d.atoms[o].el == 8 && order(d, n, o) == 2);
    let on_two = match d.atoms[x].el {
        8 | 16 | 34 | 52 => plain(x) && end(x),
        7 => plain(x) && far(x, c).iter().all(|&r| order(d, x, r) == 1 && (d.atoms[r].el != 7 || amino(r) || oxide(r))),
        _ => false,
    };
    on_two
        && one.iter().all(|&a| {
            if order(d, c, a) != 1 || d.atoms[a].label.is_some() {
                return false;
            }
            let rest = far(a, c);
            match d.atoms[a].el {
                9 | 17 | 35 | 53 => plain(a) && rest.is_empty(),
                8 | 16 | 34 | 52 => plain(a) || rest.is_empty() && d.atoms[a].charge == -1,
                7 => {
                    // (An azide, an isocyanate or an isocyanide.)
                    if let [m] = rest[..] {
                        if d.atoms[m].charge == 1 && order(d, a, m) == 2 || d.atoms[m].el == 6 && order(d, a, m) > 1 {
                            return true;
                        }
                    }
                    let hydrazide = rest.len() == 1 && amino(rest[0]);
                    plain(a) && rest.iter().all(|&r| order(d, a, r) == 1) && (hydrazide || rest.iter().all(|&r| d.atoms[r].el != 7 || oxide(r))) && !atom_in_ring(d, a)
                }
                6 => plain(a) && matches!(rest[..], [n] if d.atoms[n].el == 7 && order(d, a, n) == 3),
                _ => false,
            }
        })
        && !atom_in_ring(d, c)
}

/// The rows of such carbon atoms.
fn rows(d: &Doc) -> Vec<Found> {
    let centres: Vec<usize> = (0..d.atoms.len()).filter(|&i| centre(d, i)).collect();
    if centres.len() < 2 {
        return Vec::new();
    }
    let mut out = find_of(d, Some(&centres));
    // Three on one nitrogen atom: each in turn is a group on the acid of the two others.
    for n in (0..d.atoms.len()).filter(|&n| d.atoms[n].el == 7) {
        let on: Vec<usize> = d.neighbors(n).into_iter().filter(|c| centres.contains(c)).collect();
        if on.len() == 3 {
            for c in on {
                let others: Vec<usize> = centres.iter().copied().filter(|&x| x != c).collect();
                out.extend(find_of(d, Some(&others)).into_iter().filter(|f| f.atoms.contains(&n)));
            }
        }
    }
    out
}

/// Whether a compound is a derivative of carbamoylcarbamic acid, H₂N–CO–NH–COOH, whose preferred
/// names are those of a carbamic acid and not of dicarbonic acid (P-66.1.6.1.1.4).
fn allophanic(c: &Chain) -> bool {
    let amide = |x: &Centre| x.ones.iter().any(|o| matches!(o, One::N(_)));
    // (Or its halide: "N-carbamoylcarbonochloridic amide", as "carbonochloridic amide" is the name
    // of H₂N–CO–Cl, P-66.1.1.1.2.2.)
    let acid = |x: &Centre| !x.free.is_empty() || x.ones.iter().any(|o| matches!(o, One::Y(..)) || matches!(o, One::Class(k) if *k < 4));
    c.centres.len() == 2 && matches!(c.links[0], Link::N(_)) && (amide(&c.centres[0]) && acid(&c.centres[1]) || acid(&c.centres[0]) && amide(&c.centres[1]))
}

/// Whether a compound is a condensed urea of which some carbon atoms have =O and some =N: such a
/// compound is a substituted urea, "N-carbamimidoylurea" (P-66.4.1.2.1.3).
fn part_guanidine(c: &Chain) -> bool {
    let amide = |x: Option<&Centre>| x.is_some_and(|x| x.free.is_empty() && x.ones.iter().all(|o| matches!(o, One::N(_))));
    let oxo = c.centres.iter().filter(|x| x.twos.iter().any(|t| matches!(t, Two::Y(_)))).count();
    c.links.iter().all(|l| matches!(l, Link::N(_))) && amide(c.centres.first()) && amide(c.centres.last()) && oxo > 0 && oxo < c.centres.len()
}

/// Two carbamimidic acids joined by sulfur, selenium or tellurium atoms, whose names are those of
/// anhydrides (P-66.4.1.5): "carbamimidic dithioperoxyanhydride", "N-ethylcarbamimidic
/// N-methylcarbamimidic dithioperoxyanhydride".
fn disulfide(d: &Doc, f: &Found) -> Option<String> {
    let [a, b] = f.row[..] else { return None };
    let Link::Y(e) = f.chain.links[0] else { return None };
    let amidine = |x: &Centre| matches!(x.twos[..], [Two::N(_)]) && x.free.is_empty() && matches!(x.ones[..], [One::N(_)]);
    let word = *BRIDGES.iter().find(|w| w.1 == e)?;
    if e == 8 || !f.chain.centres.iter().all(amidine) {
        return None;
    }
    for &bond in &f.bonds {
        group(d, f, bond, Class::Row(AMIDE), false)?;
    }
    let half = |c: usize| -> Option<String> {
        let x = d.neighbors(c).into_iter().find(|&x| d.atoms[x].el != 7)?;
        Some(format!("{}ic", group_name(d, x, c)?.strip_suffix("oyl").filter(|h| h.ends_with("carbamimid"))?))
    };
    let mut acids = [half(a)?, half(b)?];
    acids.sort_by(|a, b| alpha_cmp(a, b));
    let acids = if acids[0] != acids[1] {
        acids.join(" ")
    } else if acids[0] == "carbamimidic" {
        acids[0].clone()
    } else {
        format!("bis{}", crate::iupac::enclosed(&acids[0]))
    };
    checked(d, format!("{acids} {}anhydride", word.0))
}

/// The word before "anhydride" for what joins the two acids.
const BRIDGES: &[(&str, u8)] = &[("thio", 16), ("seleno", 34), ("telluro", 52), ("dithioperoxy", SS), ("", 8)];

/// The same for a structure, where its name is asked for by older rules.
pub(crate) fn is_allophanic(d: &Doc) -> bool {
    !crate::smallacids::off() && rows(d).iter().any(|f| allophanic(&f.chain))
}

/// A group before the acid's word, in marks where it needs them.
pub(super) fn in_marks(g: &str) -> String {
    if ["hydroxy", "methoxy", "ethoxy", "propoxy", "butoxy", "phenoxy", "nitro", "nitroso", "cyano"].contains(&g) { g.to_string() } else { marked(g) }
}

/// The descriptors of the double bonds on the acid's carbon atoms with their numbers: "1Ξ,3Ξ".
pub(super) fn descriptors(d: &Doc, f: &Found, number: &dyn Fn(usize) -> usize) -> String {
    let mut all: Vec<(usize, char)> = f
        .row
        .iter()
        .enumerate()
        .filter_map(|(i, &c)| {
            let x = d.neighbors(c).into_iter().find(|&x| order(d, c, x) == 2 && d.atoms[x].el == 7)?;
            Some((number(i), crate::iupac::bond_descriptor(d, c, x)?))
        })
        .collect();
    all.sort_unstable();
    all.iter().map(|(k, l)| format!("{k}{l}")).collect::<Vec<_>>().join(",")
}

/// The diamides of five or more urea or guanidine units in a row, which have the names of chains
/// with "a" prefixes (P-66.1.6.1.1.3, P-66.4.1.2.2): "3,5,7-trioxo-2,4,6,8-tetraazanonane-
/// 1,9-diamide".
fn long_name(d: &Doc, f: &Found) -> Option<String> {
    let n = f.chain.centres.len();
    if n < 5 || class_of(&f.chain)? != Class::Row(AMIDE) || !f.chain.links.iter().all(|l| matches!(l, Link::N(_))) {
        return None;
    }
    let mut names = Vec::new();
    for &bond in &f.bonds {
        names.push(group(d, f, bond, Class::Row(AMIDE), false)?);
    }
    let c = with_names(&f.chain, &names);
    let urea = c.centres.iter().all(|x| x.twos == [Two::Y(8)]);
    if !urea && !c.centres.iter().all(|x| x.twos == [Two::N(None)]) || c.centres.iter().any(|x| x.ones.iter().any(|o| !matches!(o, One::N(_)))) {
        return None;
    }
    let up = |k: usize| crate::elements::superscript_number(k as u16);
    let last = 2 * n - 1;
    let form = |c: &Chain| -> (Vec<(usize, bool)>, String) {
        let mut prefixes: Vec<(String, String)> = (1..n - 1).map(|i| ((2 * i + 1).to_string(), if urea { "oxo" } else { "imino" }.to_string())).collect();
        let mut at: Vec<(usize, bool)> = Vec::new();
        for (k, x) in [(1, &c.centres[0]), (last, &c.centres[n - 1])] {
            for g in x.ones.iter().flat_map(|o| if let One::N(gs) = o { gs.clone() } else { Vec::new() }) {
                prefixes.push((format!("N{}", up(k)), in_marks(&g)));
                at.push((k, false));
            }
        }
        for (i, l) in c.links.iter().enumerate() {
            if let Link::N(Some(g)) = l {
                prefixes.push(((2 * i + 2).to_string(), in_marks(g)));
                at.push((2 * i + 2, true));
            }
        }
        at.sort_unstable();
        (at, assemble_list(&prefixes, false))
    };
    let (_, front) = form(&c).min(form(&c.mirror()));
    let chain = crate::iupac::structure_to_name(&formats::parse_smiles(&"C".repeat(last)).ok()?)?;
    let nitrogens: Vec<String> = (1..n).map(|i| (2 * i).to_string()).collect();
    checked(d, format!("{front}-{}-{}aza{chain}-1,{last}-{}", nitrogens.join(","), MULT.get(n - 1)?, if urea { "diamide" } else { "diimidamide" }))
}

/// The name of a compound with such a chain.
pub(super) fn name(d: &Doc) -> Option<String> {
    let mut found = rows(d);
    found.retain(|f| !allophanic(&f.chain) && !part_guanidine(&f.chain));
    if let [f] = &found[..] {
        if let Some(n) = disulfide(d, f) {
            return Some(n);
        }
    }
    // (The longer chain is senior, P-42.2.)
    let most = found.iter().map(|f| f.chain.centres.len()).max()?;
    if found.len() > 1 && found.iter().all(|f| f.chain.centres.len() == most) {
        if let Some(n) = several(d, &found) {
            return Some(n);
        }
    }
    let mut names: Vec<String> = found.iter().filter(|f| f.chain.centres.len() == most).take(6).filter_map(|f| long_name(d, f).or_else(|| name_as(d, f, false))).collect();
    names.sort_by(|a, b| alpha_cmp(a, b));
    names.into_iter().next()
}

/// The name of the group on one bond of the acid, where the compound is named by the acid.
pub(super) fn group(d: &Doc, f: &Found, (from, to, on): Bond, class: Class, ion: bool) -> Option<String> {
    let (_, side) = sides_of(d, from, to)?;
    let esters = f.chain.free() == 0;
    if side.iter().any(|i| f.atoms.contains(i)) || !junior(d, from, to, &side, class, ion, esters)? {
        return None;
    }
    let n = if on == On::Nitrogen { bare(&on_nitrogen(d, from, to)?).to_string() } else { group_name(d, from, to)? };
    (!n.is_empty() && !n.contains(' ')).then_some(n)
}

/// A part of a structure in which no carbon atom is one of carbonic acid: each has a methyl group
/// for its oxygen atom.
fn without_carbonic(d: &Doc, kept: &[usize]) -> Option<Doc> {
    let place = |i: usize| kept.iter().position(|&k| k == i);
    let mut g = d.extract(&Selection { atoms: kept.iter().copied().collect(), ..Default::default() });
    for &c in kept.iter().filter(|&&c| centre(d, c)) {
        let x = d.neighbors(c).into_iter().find(|&x| order(d, c, x) == 2)?;
        let (c, x) = (place(c)?, place(x)?);
        let k = g.find_bond(c, x)?;
        g.bonds[k].order = 1;
        if g.atoms[x].el != 7 {
            g.atoms[x].el = 6;
        }
        for i in [c, x] {
            g.atoms[i].hydrogens = None;
        }
    }
    Some(g)
}

/// Whether nothing in a group is senior to the class the compound is named in: tried with a
/// derivative of carbamic acid in place of the chain. The other acids of carbon alone in the
/// group are junior to one with a chain (P-42.2), and are left out of the trial.
fn junior(d: &Doc, from: usize, to: usize, side: &[usize], class: Class, ion: bool, esters: bool) -> Option<bool> {
    // (Cyanic acid and its amide are junior to all acids of this kind.)
    if side.len() == 2 && d.atoms[to].el == 6 && side.iter().any(|&n| d.atoms[n].el == 7 && order(d, to, n) == 3) {
        return Some(true);
    }
    // (But an acid of carbon with an acid group or an ester group is senior to amides and halides,
    // and one with an acid group to esters.)
    let acids = side.iter().filter(|&&c| c != to && centre(d, c)).flat_map(|&c| d.neighbors(c).into_iter().filter(move |&y| order(d, c, y) == 1 && matches!(d.atoms[y].el, 8 | 16 | 34 | 52)));
    let acids: Vec<usize> = acids.filter(|&y| d.neighbors(y).into_iter().filter(|&c| centre(d, c)).count() < 2).collect();
    if !acids.is_empty() && class != Class::Acid || esters && acids.iter().any(|&y| d.neighbors(y).len() == 1) {
        return Some(false);
    }
    let mut kept = side.to_vec();
    kept.push(from);
    kept.sort_unstable();
    let mut g = without_carbonic(d, &kept)?;
    let at = kept.iter().position(|&k| k == from)?;
    g.atoms[at].el = 7;
    g.atoms[at].charge = 0;
    g.atoms[at].hydrogens = None;
    let pos = g.atoms[at].pos;
    let put = |g: &mut Doc, on: usize, el: u8, k: u8, step: f32| -> Option<usize> {
        let a = g.add_atom(pos + egui::vec2(step * crate::doc::BOND_LEN, (step - 1.0) * crate::doc::BOND_LEN), el);
        g.add_bond(on, a, k, Stereo::None)?;
        Some(a)
    };
    let c = put(&mut g, at, 6, 1, 1.0)?;
    put(&mut g, c, 8, 2, 2.0)?;
    let y = put(&mut g, c, if class == Class::Acid { 8 } else { 7 }, 1, 3.0)?;
    if class == Class::Acid && esters {
        put(&mut g, y, 6, 1, 4.0)?;
    } else if class == Class::Acid && ion {
        g.atoms[y].charge = -1;
    }
    let n = name_part(d, &g, &kept)?;
    let words = split_words(&n).len();
    Some(match class {
        Class::Acid if esters => words == 2 && n.starts_with("methyl ") && n.ends_with("carbamate"),
        Class::Acid if ion => words == 1 && n.ends_with("carbamate"),
        Class::Acid => words == 2 && n.ends_with("carbamic acid"),
        // ("Methylurea", "N-(4-chlorophenyl)urea".)
        _ => words == 1 && n.ends_with("urea") && !n.ends_with("diurea"),
    })
}

/// The name of a compound with two to four such chains alike on one group (P-15.3, P-51.3.1):
/// "tetra-tert-butyl 2,2′-(ethane-1,2-diyl)bis(2-imidodicarbonate)", "N¹,N¹′-(hexane-1,6-diyl)-
/// bis[N³-(4-chlorophenyl)imidodicarbonimidic diamide]".
fn several(d: &Doc, found: &[Found]) -> Option<String> {
    const JOINT: &str = "aa";
    let k = found.len();
    if !(2..=4).contains(&k) {
        return None;
    }
    let class = class_of(&found[0].chain)?;
    let ion = found.iter().any(|f| f.chain.hydrogens < f.chain.free());
    // Each on the group between them by a nitrogen atom, and all alike beside that.
    let mut joints: Vec<(usize, Vec<usize>)> = Vec::new();
    let mut unit: Option<Chain> = None;
    for f in found {
        let (i, own) = f.bonds.iter().enumerate().find_map(|(i, &(a, b, on))| {
            let (own, far) = sides_of(d, a, b)?;
            (on == On::Nitrogen && d.atoms[a].el == 7 && order(d, a, b) == 1 && found.iter().all(|g| std::ptr::eq(f, g) || far.contains(&g.atoms[0]))).then_some((i, own))
        })?;
        let mut names = Vec::new();
        for (j, &bond) in f.bonds.iter().enumerate() {
            names.push(if j == i { JOINT.to_string() } else { group(d, f, bond, class, ion)? });
        }
        let c = with_names(&f.chain, &names).canonical();
        if unit.as_ref().is_some_and(|u| *u != c) {
            return None;
        }
        unit = Some(c);
        joints.push((f.bonds[i].0, own));
    }
    let a = unit?.settled();
    let b = a.mirror();
    let (sa, sb) = (say(&a, class), say(&b, class));
    let mut s = shortest(&(if sb.key(&b) < sa.key(&a) { sb } else { sa }), &a.canonical())?;
    // What is said of the place, and the unit without it.
    let at = if let Some(i) = s.on_centre.iter().position(|g| g.1 == JOINT) {
        s.on_centre.remove(i).0?.to_string()
    } else {
        let i = s.on_n.iter().position(|g| g.1 == JOINT)?;
        match s.on_n.remove(i).0 {
            OnN::Number(0, k) => format!("N{}", crate::elements::superscript_number(k as u16)),
            _ => return None,
        }
    };
    let esters = std::mem::take(&mut s.esters);
    if s.hydrogens > 0 || s.acid.is_some() || found.iter().any(|f| !descriptors(d, f, &|i| i).is_empty()) || esters.iter().any(|e| e.0.is_some() || e.1.is_some() || e.2 != esters[0].2) {
        return None;
    }
    let mut words = String::new();
    if let Some(g) = esters.first().and_then(|e| e.2.clone()) {
        words = format!("{} ", ester_words(vec![g; k * esters.len()]).concat());
    }
    // The group between them, by its amides of acetic acid; and nothing in it is senior.
    let core: Vec<usize> = (0..d.atoms.len()).filter(|i| joints.iter().all(|j| !j.1.contains(i) || j.0 == *i)).collect();
    let on_core = |ends: [(u8, u8, usize); 3], plain: bool| -> Option<String> {
        let mut g = if plain { d.extract(&Selection { atoms: core.iter().copied().collect(), ..Default::default() }) } else { without_carbonic(d, &core)? };
        for (n, _) in &joints {
            let at = core.iter().position(|i| i == n)?;
            g.atoms[at].hydrogens = None;
            let pos = g.atoms[at].pos;
            let mut new = vec![at];
            for (step, (el, k, on)) in ends.into_iter().enumerate() {
                let a = g.add_atom(pos + egui::vec2((step + 1) as f32 * crate::doc::BOND_LEN, step as f32 * crate::doc::BOND_LEN), el);
                g.add_bond(new[on], a, k, Stereo::None)?;
                new.push(a);
            }
        }
        name_part(d, &g, &core)
    };
    let (many, bis) = [("di", "bis"), ("tri", "tris"), ("tetra", "tetrakis")][k - 2];
    let test = if class == Class::Acid {
        // (Carbamic acid here, whose name is that of its esters too.)
        on_core([(6, 1, 0), (8, 2, 1), (8, 1, 1)], false)?.ends_with(&format!("{many}carbamic acid"))
    } else {
        on_core([(6, 1, 0), (8, 2, 1), (7, 1, 1)], false)?.ends_with(&format!("{many}urea"))
    };
    if !test {
        return None;
    }
    let n = on_core([(6, 1, 0), (8, 2, 1), (6, 1, 1)], true)?;
    let between = n.strip_suffix(&format!("{many}acetamide"))?.strip_prefix(["N,N′-", "N,N′,N″-", "N,N′,N″,N‴-"][k - 2])?;
    let places: Vec<String> = (0..k).map(|i| format!("{at}{}", ["", "′", "″", "‴"][i])).collect();
    checked(d, format!("{words}{}-{between}{bis}{}", places.join(","), crate::iupac::enclosed(&s.text())))
}

/// The changes to what is said of an acid of this kind: a letter only where the centre has other
/// acid groups than those of oxygen, and the infix for =NH or =N–NH₂ on every centre of an amide
/// or a hydrazide (P-66.4.1.2.2, P-66.4.2.2, P-66.4.3.3).
pub(super) fn say_more(s: &mut Said, c: &Chain, class: Class) {
    for e in &mut s.esters {
        if e.2.is_some() && !e.1.is_some_and(|k| unlike(c, k)) {
            e.0 = None;
        }
    }
    if !matches!(class, Class::Row(AMIDE | HYDRAZIDE)) {
        return;
    }
    let every = |f: &dyn Fn(&Two) -> bool| c.centres.iter().all(|x| x.twos.iter().all(f));
    let op = if every(&|t| matches!(t, Two::N(_))) {
        Op::Imido
    } else if every(&|t| *t == Two::Hydrazono) {
        Op::Hydrazono
    } else {
        return;
    };
    s.every = Some(op);
    s.ops.retain(|o| o.0 != op || o.1.is_some_and(|k| k % 2 == 0));
}

/// Whether the centre of this number has unlike atoms in the places of its oxygen atoms, so that a
/// letter says which one has the group.
pub(super) fn unlike(c: &Chain, k: usize) -> bool {
    c.centre_at(k).is_some_and(|i| {
        let x = &c.centres[i];
        let mut on: Vec<u8> = x.free.clone();
        on.extend(x.twos.iter().filter_map(|t| if let Two::Y(e) = t { Some(*e) } else { None }));
        on.extend(x.ones.iter().filter_map(|o| if let One::Y(e, _) = o { Some(*e) } else { None }));
        on.iter().any(|e| *e != on[0]) || on.len() == 1 && on[0] != 8 && !x.twos.iter().any(|t| matches!(t, Two::Y(_)))
    })
}

/// The acid's word with such an infix.
pub(super) fn infixed(op: Op, n: usize, word: &str) -> String {
    let stem = if op == Op::Hydrazono { "carbonohydrazon" } else { "carbonimid" };
    format!("{}{stem}{}", MULT[n.min(12)], word.strip_prefix("carbon").unwrap_or("ic"))
}

/// The groups of an ester with their places, the number first: "3-ethyl", "1-S-methyl"
/// (P-65.6.3.3.7.2.1).
pub(super) fn ester_word(at: &[(&str, usize)], group: &str, word: String) -> String {
    let mut at: Vec<(&str, usize)> = at.iter().copied().filter(|a| a.1 > 0).collect();
    // (Of like groups each has its letter where one needs it: "1-S,3-O-diethyl".)
    if at.iter().any(|a| !a.0.is_empty()) && at.len() > 1 {
        at.iter_mut().filter(|a| a.0.is_empty()).for_each(|a| a.0 = "O");
    }
    at.sort_by_key(|a| a.1);
    let places: Vec<String> = at.iter().map(|a| if a.0.is_empty() { a.1.to_string() } else { format!("{}-{}", a.1, a.0) }).collect();
    match places.len() {
        0 => word,
        1 => after_letter(&places[0], group),
        _ => format!("{}-{word}", places.join(",")),
    }
}

/// The shortest way to say it that says it all. (The numbers of what takes the place of oxygen
/// stand always, but where it is everywhere, "pentathiodicarbonic acid", or in one of the four
/// places alike, "chlorodicarbonic acid".)
pub(super) fn shortest(s: &Said, me: &Chain) -> Option<Said> {
    let acids: usize = me.centres.iter().map(|c| c.free.len() + c.ones.iter().filter(|o| matches!(o, One::Y(..))).count()).sum();
    let alike = !s.ops.is_empty() && s.ops.iter().all(|o| o.0 == s.ops[0].0);
    let everywhere = alike
        && match s.ops[0].0 {
            Op::Y(e) => e > 8 && s.classes.is_empty() && s.ops.len() == me.links.len() + me.centres.len() + acids,
            Op::Imido => s.every.is_some() && s.ops.len() == me.links.len(),
            Op::Class(_) => s.n == 2 && s.ops.len() == 1,
            _ => false,
        };
    // (A hydrogen atom with a letter has its number, and so have the groups beside it.)
    let held = s.esters.iter().any(|e| e.2.is_none()) && s.esters.iter().any(|e| e.2.is_some());
    [held, true].into_iter().flat_map(|numbers| [!everywhere, true].map(|ops| (numbers, ops))).find_map(|(numbers, ops)| {
        let said = s.with(&Less { letters: numbers, numbers, ops, centres: true, classes: numbers, nitrogens: 2 });
        let all = fits(&said)?;
        (all.len() == 1 && all[0] == *me).then_some(said)
    })
}

// ---------------------------------------------------------------- name to structure

/// The infix of such an acid's word.
pub(super) fn infix_of(word: &str) -> Option<Op> {
    [("carbonimid", Op::Imido), ("carbonohydrazon", Op::Hydrazono)].into_iter().find(|(w, _)| ["ic", "ate"].iter().any(|e| word.strip_suffix(e).is_some_and(|h| h.ends_with(w)))).map(|x| x.1)
}

/// `core` for a word with such an infix: "imidodicarbonimidic".
pub(super) fn core_with_infix(word: &str) -> Option<(usize, bool, bool, usize, &str)> {
    let stem = if infix_of(word)? == Op::Hydrazono { "carbonohydrazon" } else { "carbonimid" };
    let (h, ion) = word.strip_suffix("ic").map(|h| (h, false)).or_else(|| word.strip_suffix("ate").map(|h| (h, true)))?;
    let h = h.strip_suffix(stem)?;
    let (n, h) = (2..=12).rev().find_map(|n| h.strip_suffix(MULT[n]).map(|h| (n, h)))?;
    Some((KINDS.len() - 1, ion, false, n, h))
}

/// The older words for these acids as the rules write them now.
pub(super) fn renamed(t: &str) -> String {
    if !t.contains("dicarbo") && !t.contains("pyrocarbon") && !t.contains("diformate") && !t.contains("diformic") {
        return t.to_string();
    }
    [("pyrocarbon", "dicarbon"), ("iminodicarboxyl", "imidodicarbon"), ("iminodicarbon", "imidodicarbon"), ("iminodiform", "imidodicarbon")].iter().fold(t.to_string(), |t, (old, new)| t.replace(old, new))
}

/// A structure in place of an open one: `unit` on each open place of `between`. The open place of
/// the unit is on the atom that joins them.
fn joined(between: &str, unit: &str, k: usize) -> Option<Doc> {
    let open = |d: &Doc| -> Vec<usize> { (0..d.atoms.len()).filter(|&i| d.atoms[i].el == 85).collect() };
    let u = formats::parse_smiles(unit).ok()?;
    let [x] = open(&u)[..] else { return None };
    let n = u.neighbors(x).first().copied()?;
    let mut rest: Vec<usize> = (0..u.atoms.len()).filter(|i| *i != x && *i != n).collect();
    rest.sort_unstable();
    let arms: Vec<(usize, u8)> = u.neighbors(n).into_iter().filter(|&a| a != x).map(|a| Some((rest.iter().position(|&r| r == a)?, order(&u, n, a)))).collect::<Option<_>>()?;
    let part = u.extract(&Selection { atoms: rest.iter().copied().collect(), ..Default::default() });
    let mut d = formats::parse_smiles(between).ok()?;
    let places = open(&d);
    if places.len() != k {
        return None;
    }
    for p in places {
        d.atoms[p].el = u.atoms[n].el;
        d.atoms[p].hydrogens = None;
        let off = d.atoms.len();
        d.merge(&part, egui::vec2(0.0, 0.0));
        for &(a, o) in &arms {
            d.add_bond(p, off + a, o, Stereo::None)?;
        }
    }
    formats::parse_smiles(&formats::write_smiles_stereo(&d)).ok()
}

/// Two or more such acids alike on one group: "tetra-tert-butyl 2,2′-(ethane-1,2-diyl)-
/// bis(2-imidodicarbonate)", "1,1′-hexamethylenebis[5-(4-chlorophenyl)biguanide]".
pub(super) fn multiplied(plain: &str) -> Option<Doc> {
    let t = plain.replace('\'', "′").replace('″', "′′").replace('‴', "′′′");
    if !["dicarbon", "tricarbon", "biguanide", "biuret"].iter().any(|w| t.contains(w)) {
        return None;
    }
    let mut words = split_words(&t);
    let (head, k, unit) = crate::phosphorus::multiplied(words.pop()?)?;
    let (places, between) = head.split_once('-')?;
    let places: Vec<&str> = places.split(',').collect();
    let at = places[0];
    if places.len() != k || places.iter().skip(1).any(|p| p.trim_end_matches('′').trim_start_matches(|c: char| !c.is_ascii_digit() && !"¹²³⁴⁵⁶⁷⁸⁹".contains(c)) != at.trim_start_matches(|c: char| !c.is_ascii_digit() && !"¹²³⁴⁵⁶⁷⁸⁹".contains(c))) {
        return None;
    }
    let open = crate::phosphorus::OPEN;
    let c = if let Some((n, two, head)) = condensed(unit) {
        let mut c = condensed_chain(n, two)?;
        if !words.is_empty() {
            return None;
        }
        on_condensed(&mut c, head)?;
        put_on(&mut c, number(at.trim_start_matches('n'))?.0, open)?;
        c
    } else {
        let mut s = said(unit)?;
        let (k0, _) = number(at.trim_start_matches('n'))?;
        if at.starts_with('n') {
            s.on_n.push((OnN::Number(0, k0), open.to_string()));
        } else {
            s.on_centre.push((Some(k0), open.to_string()));
        }
        let mut groups_of_esters = Vec::new();
        for w in words {
            groups_of_esters.extend(one_bond(w, None)?);
        }
        if groups_of_esters.len() % k != 0 || groups_of_esters.iter().any(|g| *g != groups_of_esters[0]) {
            return None;
        }
        s.esters.extend(groups_of_esters.iter().take(groups_of_esters.len() / k).map(|g| (None, None, Some(g.clone()))));
        let all = fits(&s)?;
        if all.len() == 1 { all.into_iter().next() } else { usual(&s, all) }?
    };
    if c.free() > 0 && c.hydrogens < c.free() {
        return None;
    }
    joined(&crate::phosphorus::centre(between, k)?, &c.smiles(), k)
}

/// The word of a condensed urea or guanidine in the older names: how many carbon atoms, what is
/// on their double bonds, and what stands before.
fn condensed(t: &str) -> Option<(usize, Two, &str)> {
    [("biuret", 2, false), ("triuret", 3, false), ("tetrauret", 4, false), ("triguanide", 3, true), ("biguanide", 2, true), ("diguanide", 2, true)]
        .into_iter()
        .find_map(|(w, n, imino)| t.strip_suffix(w).map(|h| (n, if imino { Two::N(None) } else { Two::Y(8) }, h)))
}

fn condensed_chain(n: usize, two: Two) -> Option<Chain> {
    let mut c = Chain::plain(KINDS.len() - 1, false, n)?;
    c.links = vec![Link::N(None); n - 1];
    for (i, x) in c.centres.iter_mut().enumerate() {
        x.twos = vec![two.clone()];
        x.free.clear();
        if i == 0 || i + 1 == n {
            x.ones.push(One::N(Vec::new()));
        }
    }
    Some(c)
}

/// A group on an atom by its number in the whole chain N–C–N–C–N: 1, 3 and 5 are the nitrogen
/// atoms of the chain, 2 and 4 the atoms on the double bonds.
fn put_on(c: &mut Chain, place: usize, group: &str) -> Option<()> {
    let last = 2 * c.centres.len() + 1;
    let slot = match place {
        1 => At::Amide(0, 0),
        p if p == last => At::Amide(c.centres.len() - 1, 0),
        p if p % 2 == 1 && p < last => At::Link((p - 3) / 2),
        p if p % 2 == 0 && p < last => At::Imide(p / 2 - 1, 0),
        _ => return None,
    };
    *c = c.with_group(slot, group)?;
    Some(())
}

/// What stands before "biuret" or "biguanide", put on the chain: "1,1-dimethyl",
/// "1-phenyl-2,4-dithio", "N¹-phenyl".
fn on_condensed(c: &mut Chain, head: &str) -> Option<()> {
    let mut head = head.trim_end_matches('-');
    if let Some((h, k)) = [("trithio", 3), ("dithio", 2), ("thio", 1)].iter().find_map(|(w, k)| head.strip_suffix(w).map(|h| (h, *k))).filter(|x| x.0.is_empty() || x.0.ends_with('-')) {
        let h = h.trim_end_matches('-');
        let from = h.len() - h.chars().rev().take_while(|c| c.is_ascii_digit() || *c == ',').count();
        let places: Vec<usize> = if from == h.len() && k == c.centres.len() {
            (1..=k).map(|i| 2 * i).collect()
        } else {
            h[from..].split(',').map(|x| x.parse().ok()).collect::<Option<_>>()?
        };
        if places.len() != k {
            return None;
        }
        for p in places {
            let x = c.centres.get_mut((p / 2).checked_sub(1).filter(|_| p % 2 == 0)?)?;
            if x.twos != [Two::Y(8)] {
                return None;
            }
            x.twos = vec![Two::Y(16)];
        }
        head = h[..from].trim_end_matches('-');
    }
    for (ls, t) in pieces(head, true) {
        let want = if ls.is_empty() { 1 } else { ls.len() };
        let gs = groups(&t, Some(want))?;
        if gs.len() != want || gs.iter().any(|g| g.starts_with(['=', '#', '-'])) {
            return None;
        }
        for (i, g) in gs.iter().enumerate() {
            // ("N-phenylbiguanide", "phenylbiguanide": at the end.)
            let place = match ls.get(i) {
                None | Some(("n", Place::None)) => 1,
                Some(("" | "n", Place::Number(k))) => *k,
                _ => return None,
            };
            put_on(c, place, g)?;
        }
    }
    Some(())
}

/// A name of such an acid with small letters for the places on its atoms, as the reader has them:
/// "n¹,n¹-dimethyl…". None where there is nothing to change.
pub(super) fn small_letters(name: &str) -> Option<String> {
    if !["dicarbon", "tricarbon", "tetracarbon", "biuret", "guanide"].iter().any(|w| name.contains(w)) {
        return None;
    }
    let cs: Vec<char> = name.chars().collect();
    let out: String = (0..cs.len())
        .map(|i| {
            let place = matches!(cs[i], 'N' | 'O' | 'S') && !cs.get(i.wrapping_sub(1)).is_some_and(|c| c.is_alphanumeric()) && cs.get(i + 1).is_some_and(|c| "¹²³⁴⁵⁶⁷⁸⁹′,-'".contains(*c) || c.is_ascii_digit());
            if place { cs[i].to_ascii_lowercase() } else { cs[i] }
        })
        .collect();
    (out != name).then_some(out)
}

/// "Carbamimidic dithioperoxyanhydride", "N-ethylcarbamimidic N-methylcarbamimidic
/// dithioperoxyanhydride".
fn amidine_anhydride(t: &str) -> Option<Doc> {
    let words = split_words(t);
    let (link, e) = words.last()?.strip_suffix("anhydride").and_then(|w| BRIDGES.iter().find(|b| b.0 == w)).copied()?;
    let link = if e == SS { "SS".to_string() } else { ["", "S", "[Se]", "[Te]", "O"][["", "thio", "seleno", "telluro"].iter().position(|w| *w == link && e != 8).unwrap_or(4)].to_string() };
    let mut acids: Vec<String> = Vec::new();
    for w in &words[..words.len() - 1] {
        let (w, k) = match w.strip_prefix("bis") {
            Some(r) => (r.strip_prefix(['(', '[', '{'])?.strip_suffix([')', ']', '}'])?, 2),
            None => (*w, 1),
        };
        let g = groups(&format!("{}oyl", w.strip_suffix("ic").filter(|h| h.ends_with("carbamimid"))?), Some(1))?;
        acids.extend(vec![g.into_iter().next()?; k]);
    }
    let [a, b] = match &acids[..] {
        [a] => [a, a],
        [a, b] => [a, b],
        _ => return None,
    };
    let (first, rest) = if link == "SS" { ("S", "S") } else { (link.as_str(), "") };
    formats::parse_smiles(&format!("{first}({a}){rest}{b}")).ok()
}

/// The older names of these compounds: "1,1-dimethylbiguanide", "1-phenyl-2,4-dithiobiuret",
/// "ethyl 4-phenylallophanate", "diethylxanthogen disulfide".
pub(super) fn older(plain: &str) -> Option<Doc> {
    if !["biuret", "triuret", "guanide", "allophan", "xanthogen", "carbamimidic", "bis(thioformate)", "nitrilotricarbox", "carbonimidoyldicarbam"].iter().any(|w| plain.contains(w)) {
        return None;
    }
    let t = plain.replace('\'', "′");
    if t.ends_with("anhydride") {
        return amidine_anhydride(&t);
    }
    // "trimethyl nitrilotricarboxylate", "di-tert-butyl carbonimidoyldicarbamate".
    if let Some((head, k)) = t.strip_suffix("nitrilotricarboxylate").map(|h| (h, 3)).or_else(|| t.strip_suffix("carbonimidoyldicarbamate").map(|h| (h, 2))) {
        let mut gs = Vec::new();
        for w in split_words(head) {
            gs.extend(one_bond(w, None)?);
        }
        return match &gs[..] {
            [a, b, c] if k == 3 => formats::parse_smiles(&format!("O=C(O({a}))N(C(=O)O({b}))C(=O)O{c}")).ok(),
            [a, b] if k == 2 => formats::parse_smiles(&format!("O=C(O({a}))NC(=N)NC(=O)O{b}")).ok(),
            _ => None,
        };
    }
    if !t.contains(' ') {
        if let Some((n, two, head)) = condensed(&t) {
            let mut c = condensed_chain(n, two)?;
            on_condensed(&mut c, head)?;
            return formats::parse_smiles(&c.smiles()).ok();
        }
    }
    let words = split_words(&t);
    // Carbamoylcarbamic acid and its esters: 1 the carbon atom of the acid, 2 and 4 the nitrogen
    // atoms.
    let (last, acid) = match words.last()? {
        &"acid" => (*words.get(words.len().checked_sub(2)?)?, true),
        w => (*w, false),
    };
    if let Some(h) = last.strip_suffix(if acid { "allophanic" } else { "allophanate" }) {
        let mut c = condensed_chain(2, Two::Y(8))?;
        let esters = &words[..words.len() - 1 - usize::from(acid)];
        let group = match esters {
            [] if acid => "[H]".to_string(),
            [w] if !acid => match &one_bond(w, None)?[..] {
                [g] => g.clone(),
                _ => return None,
            },
            _ => return None,
        };
        // (The places on the chain N–C–N–C–N: 5 is where the acid group is.)
        c.centres[1].ones = vec![One::Y(8, Some(group))];
        let h = h.trim_end_matches('-');
        let h = match h.strip_suffix("3-thio") {
            Some(h) => {
                c.centres[0].twos = vec![Two::Y(16)];
                h.trim_end_matches('-')
            }
            None => h,
        };
        for (ls, t) in pieces(h, true) {
            let gs = groups(&t, Some(ls.len().max(1)))?;
            if gs.len() != ls.len().max(1) || gs.iter().any(|g| g.starts_with(['=', '#', '-'])) {
                return None;
            }
            for (i, g) in gs.iter().enumerate() {
                let place = match ls.get(i) {
                    None | Some(("" | "n", Place::Number(4))) | Some(("n", Place::None)) => 1,
                    Some(("" | "n", Place::Number(2))) => 3,
                    _ => return None,
                };
                put_on(&mut c, place, g)?;
            }
        }
        return formats::parse_smiles(&c.smiles()).ok();
    }
    // "diethyl xanthogen disulfide", "diisopropylxanthogen disulfide", "diethyl dixanthogen".
    // ("O,O-diethyl dithiobis(thioformate)".)
    let head = t.strip_suffix("dixanthogen").or_else(|| t.strip_suffix("xanthogen disulfide")).or_else(|| t.strip_suffix("xanthogen disulphide")).or_else(|| t.strip_suffix("dithiobis(thioformate)"))?;
    let head = head.strip_prefix("o,o-").or_else(|| head.strip_prefix("o,o′-")).unwrap_or(head);
    let gs = one_bond(head.trim(), None)?;
    let g = gs.first().filter(|g| gs.iter().all(|x| x == *g) && gs.len() <= 2)?;
    formats::parse_smiles(&format!("S=C(O({g}))SSC(=S)O{g}")).ok()
}

/// The places of an ester's groups with the letters first, as in the other acids of this kind:
/// "1-s,3-s-diethyl" as "s¹,s³-diethyl".
pub(super) fn letter_first(w: &str) -> Option<String> {
    let mut out: Vec<String> = Vec::new();
    let mut rest = w;
    loop {
        let (k, after) = number(rest)?;
        let after = after.strip_prefix('-')?;
        let l = ["se", "te", "oo", "ss", "o", "s"].into_iter().find(|l| after.strip_prefix(l).is_some_and(|r| r.starts_with(['-', ','])))?;
        out.push(format!("{l}{k}"));
        let after = &after[l.len()..];
        match after.strip_prefix(',') {
            Some(r) => rest = r,
            None => return Some(format!("{}{after}", out.join(","))),
        }
    }
}

/// Whether an ester's word begins with the number of a place on the acid, not of the group's:
/// "3-ethyl", but not "2-methylpropyl".
pub(super) fn numbered(w: &str) -> bool {
    let Some((l, rest)) = w.split_once('-') else { return false };
    l.split(',').all(|x| matches!(x.parse::<usize>(), Ok(k) if k % 2 == 1)) && (rest.starts_with(['(', '[', '{']) || one_bond(rest, Some(l.split(',').count())).is_some_and(|g| g.len() == l.split(',').count()))
}
