//! Anhydrides of a noncarbon acid with several acid groups and as many acids with one
//! (P-65.7.6.3, P-67.1.3.3, P-67.2.5.3): "acetic boric trianhydride", "tetraacetic
//! hypodiphosphoric tetraanhydride", "acetic dithionous propanoic dianhydride". And those of
//! acids that carry no group on their central atom and so cannot be the parent of the name where
//! an acid group is left: "acetic sulfuric monoanhydride", "selenic sulfuric anhydride".

use crate::doc::{Doc, Selection, Stereo};
use crate::iupac::{acid_hydroxys, alpha_cmp, name_part, nest_enclosures, substituted_acid};
use crate::rules::MULT;
use crate::thiocarbonic::{checked, order};

#[path = "anhydrides.rs"]
mod anhydrides;

/// The atoms on one side of a bond, `from` among them, not going over `to`. None where a ring
/// leads back.
fn side(d: &Doc, from: usize, to: usize) -> Option<Vec<usize>> {
    let mut out = vec![from];
    let mut at = 0;
    while at < out.len() {
        for y in d.neighbors(out[at]) {
            if y == to {
                if out[at] != from {
                    return None;
                }
            } else if !out.contains(&y) {
                out.push(y);
            }
        }
        at += 1;
    }
    Some(out)
}

/// The centre of a carbon or sulfur acid with one acid group, seen from the oxygen atom `o` on it:
/// of a carboxylic, a sulfonic or a sulfinic acid, and of cyanic acid.
fn acyl(d: &Doc, c: usize, o: usize) -> bool {
    if d.atoms[c].charge != 0 {
        return false;
    }
    let others: Vec<usize> = d.neighbors(c).into_iter().filter(|&x| x != o).collect();
    let double = |x: &&usize| order(d, c, **x) == 2 && matches!(d.atoms[**x].el, 8 | 16) && d.neighbors(**x).len() == 1;
    let oxo = others.iter().filter(double).count();
    let carbon = others.iter().filter(|&&x| order(d, c, x) == 1 && d.atoms[x].el == 6).count();
    match d.atoms[c].el {
        6 => oxo == 1 && (others.len() == 1 || others.len() == 2 && carbon == 1) || others.len() == 1 && d.atoms[others[0]].el == 7 && order(d, c, others[0]) == 3,
        16 => (1..=2).contains(&oxo) && carbon == 1 && others.len() == oxo + 1,
        _ => false,
    }
}

/// An acid by its name, without the word "acid".
fn acid_word(d: &Doc, atoms: &[usize], links: &[usize]) -> Option<String> {
    let mut atoms = atoms.to_vec();
    atoms.extend(links);
    atoms.sort_unstable();
    atoms.dedup();
    let part = d.extract(&Selection { atoms: atoms.iter().copied().collect(), ..Default::default() });
    let n = name_part(d, &part, &atoms).filter(|n| n.ends_with(" acid")).or_else(|| crate::iupac::retained_acid_name(&part))?;
    n.strip_suffix(" acid").map(str::to_string)
}

/// The name of such an anhydride, or of another with several links.
pub(crate) fn name(d: &Doc) -> Option<String> {
    noncarbon_name(d).or_else(|| anhydrides::name(d))
}

fn noncarbon_name(d: &Doc) -> Option<String> {
    if d.atoms.len() > 250 || crate::smallacids::off() || crate::iupac::names_a_unit() || d.fragments().len() != 1 || d.atoms.iter().any(|a| a.isotope != 0 || a.radical != 0) || d.atoms.iter().map(|a| a.charge as i32).sum::<i32>() != 0 {
        return None;
    }
    let bridge = |o: usize| d.atoms[o].el == 8 && d.atoms[o].charge == 0 && d.neighbors(o).len() == 2;
    let central = |c: usize| matches!(d.atoms[c].el, 5 | 14 | 15 | 16 | 33 | 34 | 51 | 52) && d.atoms[c].charge == 0 && !crate::iupac::atom_in_ring(d, c);
    // Every oxygen atom between a carbon acid and a noncarbon one: itself, the first, the other.
    let links: Vec<(usize, usize, usize)> = (0..d.atoms.len())
        .filter(|&o| bridge(o))
        .filter_map(|o| {
            let n = d.neighbors(o);
            [(n[0], n[1]), (n[1], n[0])].into_iter().find(|&(a, b)| acyl(d, a, o) && central(b) && !acyl(d, b, o)).map(|(a, b)| (o, a, b))
        })
        .collect();
    if links.is_empty() {
        return two_chalcogen_acids(d, &bridge);
    }
    // One noncarbon acid that all of them are on.
    let mut core: Vec<usize> = side(d, links[0].2, links[0].0)?;
    core.push(links[0].0);
    let mut ends: Vec<Vec<usize>> = Vec::new();
    for &(o, a, _) in &links {
        let far = side(d, a, o)?;
        core.retain(|x| !far.contains(x));
        ends.push(far);
    }
    if core.is_empty() || core.iter().any(|&x| d.atoms[x].el == 6) || links.iter().any(|l| !core.contains(&l.2)) || ends.iter().map(|e| e.len()).sum::<usize>() + core.len() != d.atoms.len() {
        return None;
    }
    let ohs: usize = core.iter().filter(|&&o| !links.iter().any(|l| l.0 == o) && d.neighbors(o).len() == 1 && order(d, o, d.neighbors(o)[0]) == 1 && matches!(d.atoms[o].el, 8 | 16 | 34 | 52)).count();
    let chalcogen = core.iter().all(|&x| matches!(d.atoms[x].el, 8 | 16 | 34 | 52)) && core.iter().any(|&x| matches!(d.atoms[x].el, 16 | 34 | 52));
    // (With an acid group left, the acids of phosphorus, arsenic, antimony and boron are the
    // parents: "(acetyloxy)phosphonic acid". One link needs no number then.)
    if ohs > 0 && !chalcogen || ohs == 0 && links.len() < 2 {
        return None;
    }
    let os: Vec<usize> = links.iter().map(|l| l.0).collect();
    let centre = acid_word(d, &core, &os)?;
    if centre.contains(' ') {
        return None;
    }
    let mut acids: Vec<(String, usize)> = Vec::new();
    for (e, l) in ends.iter().zip(&links) {
        let w = acid_word(d, e, &[l.0])?;
        if w.contains(' ') {
            return None;
        }
        match acids.iter_mut().find(|a| a.0 == w) {
            Some(a) => a.1 += 1,
            None => acids.push((w, 1)),
        }
    }
    // An acid with one centre has no number before the acid that all its groups are joined to
    // (P-67.1.3.3), one with several has it (P-67.2.5.3).
    let centres = core.iter().filter(|&&x| central(x)).count();
    let said = |(w, k): &(String, usize)| -> Option<String> {
        if *k == 1 || centres == 1 && acids.len() == 1 && ohs == 0 {
            return Some(w.clone());
        }
        Some(if substituted_acid(w) { format!("{}({w})", crate::rules::MULT_COMPLEX.get(*k)?) } else { format!("{}{w}", MULT.get(*k)?) })
    };
    let mut words: Vec<(String, String)> = vec![(centre.clone(), centre.clone())];
    for a in &acids {
        words.push((a.0.clone(), said(a)?));
    }
    words.sort_by(|a, b| alpha_cmp(&a.0, &b.0));
    let end = match (links.len(), ohs) {
        (1, _) => "mono",
        (k, _) => MULT.get(k)?,
    };
    let words: Vec<String> = words.into_iter().map(|w| w.1).collect();
    checked(d, nest_enclosures(&format!("{} {end}anhydride", words.join(" "))))
}

/// Two unlike acids of sulfur, selenium or tellurium with one oxygen atom between them.
fn two_chalcogen_acids(d: &Doc, bridge: &dyn Fn(usize) -> bool) -> Option<String> {
    if d.atoms.iter().any(|a| !matches!(a.el, 8 | 16 | 34 | 52)) {
        return None;
    }
    let is_centre = |x: usize| matches!(d.atoms[x].el, 16 | 34 | 52) && d.neighbors(x).len() > 2;
    let [o] = (0..d.atoms.len()).filter(|&o| bridge(o) && d.neighbors(o).into_iter().all(is_centre)).collect::<Vec<_>>()[..] else { return None };
    let n = d.neighbors(o);
    let mut words = [acid_word(d, &side(d, n[0], o)?, &[o])?, acid_word(d, &side(d, n[1], o)?, &[o])?];
    words.sort_by(|a, b| alpha_cmp(a, b));
    if words[0] == words[1] || words.iter().any(|w| w.contains(' ')) {
        return None;
    }
    checked(d, format!("{} {} anhydride", words[0], words[1]))
}

/// The words of a name, marks kept whole.
fn words(name: &str) -> Vec<&str> {
    let (mut depth, mut start, mut out) = (0i32, 0, Vec::new());
    for (i, c) in name.char_indices() {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            ' ' if depth == 0 => {
                out.push(&name[start..i]);
                start = i + 1;
            }
            _ => {}
        }
    }
    out.push(&name[start..]);
    out
}

/// The structure of "triacetic boric trianhydride", "acetic boric trianhydride", "tetraacetic
/// hypodiphosphoric tetraanhydride", "acetic sulfuric monoanhydride".
pub(crate) fn structure(plain: &str) -> Option<Doc> {
    of_noncarbon_acid(plain).or_else(|| anhydrides::structure(plain))
}

fn of_noncarbon_acid(plain: &str) -> Option<Doc> {
    if plain.contains('\'') {
        return of_noncarbon_acid(&plain.replace("''", "″").replace('\'', "′"));
    }
    let head = plain.strip_suffix("anhydride")?;
    let k = (1..MULT.len().min(9)).rev().find(|&k| head.ends_with(&format!(" {}", if k == 1 { "mono" } else { MULT[k] })))?;
    let head = head.strip_suffix(if k == 1 { "mono" } else { MULT[k] })?.trim_end();
    let parts = words(head);
    if !(2..=6).contains(&parts.len()) {
        return None;
    }
    let read = |w: &str| crate::names::name_to_structure(&format!("{w} acid")).map(|d| crate::formats::expand_labels(&d)).filter(|d| d.fragments().len() == 1);
    // One of the words is the acid with several groups, the others have one each.
    let mut out: Option<Doc> = None;
    for (i, w) in parts.iter().enumerate() {
        let Some(core) = read(w) else { continue };
        let ohs = acid_hydroxys(&core);
        if core.atoms.iter().any(|a| a.el == 6) && !matches!(*w, "carbonic") || (if k == 1 { ohs.len() < 2 } else { ohs.len() != k }) {
            continue;
        }
        let mut ends: Vec<Doc> = Vec::new();
        for (j, e) in parts.iter().enumerate().filter(|x| x.0 != i) {
            let _ = j;
            let many = (2..=k).find_map(|n| {
                let plain = e.strip_prefix(MULT[n]).map(str::to_string);
                let marked = crate::rules::MULT_COMPLEX.get(n).and_then(|m| e.strip_prefix(m)).and_then(|r| r.strip_prefix(['(', '[', '{'])).and_then(|r| r.strip_suffix([')', ']', '}'])).map(str::to_string);
                marked.or(plain).and_then(|r| read(&r)).map(|d| (d, n))
            });
            let (acid, n) = match read(e) {
                Some(d) => (d, if parts.len() == 2 { k } else { 1 }),
                None => many?,
            };
            if acid_hydroxys(&acid).len() != 1 {
                return None;
            }
            ends.extend(vec![acid; n]);
        }
        if ends.len() != k {
            continue;
        }
        // Every way of sharing out the acids must give the same compound.
        let mut first: Option<Doc> = None;
        for turn in 0..if parts.len() == 2 || k == 1 { 1 } else { k } {
            let mut m = core.clone();
            for (n, end) in ends.iter().enumerate() {
                m = joined(&m, ohs[(n + turn) % ohs.len()], end, *acid_hydroxys(end).first()?)?;
            }
            match &first {
                Some(f) if !crate::names::same_structure(f, &m) => return None,
                Some(_) => {}
                None => first = Some(m),
            }
        }
        if out.is_some() {
            return None;
        }
        out = first;
    }
    let d = out?;
    crate::formats::parse_smiles(&crate::formats::write_smiles_stereo(&d)).ok()
}

/// The second acid without its hydroxy group on the oxygen atom of the first one's. The atoms of
/// the first keep their numbers.
fn joined(a: &Doc, on: usize, b: &Doc, oh: usize) -> Option<Doc> {
    let mut out = a.clone();
    let off = out.atoms.len();
    let centre = *b.neighbors(oh).first()?;
    let place = |x: usize| off + x - usize::from(x > oh);
    out.atoms.extend(b.atoms.iter().enumerate().filter(|x| x.0 != oh).map(|x| x.1.clone()));
    for k in &b.bonds {
        if k.a == oh || k.b == oh {
            continue;
        }
        let mut n = k.clone();
        n.a = place(k.a);
        n.b = place(k.b);
        out.bonds.push(n);
    }
    out.atoms[on].hydrogens = None;
    out.add_bond(on, place(centre), 1, Stereo::None)?;
    Some(out)
}
