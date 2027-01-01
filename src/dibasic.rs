//! Esters of one diol or polyol with several molecules of one dibasic acid of carbon, carbonic
//! acid among them (P-65.6.3.3.4): "dimethyl ethane-1,2-diyl dibutanedioate", "ethyl methyl
//! 1,4-phenylene dipropanedioate", "diethyl ethane-1,2-diyl bis(carbonate)". A row of such acids
//! and diols without rings has the name of a chain with "a" prefixes instead: "dimethyl
//! 4,9,12,17-tetraoxo-5,8,13,16-tetraoxaicosane-1,20-dioate" (P-65.6.3.3.4.3).
//!
//! The words of each acid are those of its ester with a bromomethyl group in the place of the
//! diol, as in the parent module, `polyesters`.

use super::*;

thread_local! {
    /// Set while a compound is named to see which of its acids is the senior one.
    static OFF: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// An ester group: the acid's oxygen atom or the like, the alcohol's atom, and which acid and
/// which alcohol they are of.
struct Tie {
    o: usize,
    x: usize,
    acid: usize,
    alcohol: usize,
}

/// Whether `c` is the carbon atom of an acid's group on the oxygen atom `o`, or on one like it.
fn acyl(d: &Doc, c: usize, o: usize) -> bool {
    let nb = d.neighbors(c);
    let two = |y: usize| order(d, c, y) == 2 && matches!(d.atoms[y].el, 8 | 16 | 34) && d.atoms[y].charge == 0 && d.neighbors(y).len() == 1;
    d.atoms[c].el == 6 && d.atoms[c].charge == 0 && nb.len() == 3 && order(d, c, o) == 1 && nb.iter().filter(|&&y| two(y)).count() == 1 && nb.iter().all(|&y| two(y) || order(d, c, y) == 1 && (matches!(d.atoms[y].el, 6 | 7) || chalcogen(d, y)))
}

/// Every ester group of a compound, and the part each atom belongs to when all are cut.
fn ties(d: &Doc) -> (Vec<Tie>, Vec<usize>) {
    let alcohol = |x: usize| matches!(d.atoms[x].el, 6 | 14 | 32 | 50 | 82) && d.atoms[x].charge == 0 && (crate::iupac::atom_in_ring(d, x) || !d.neighbors(x).into_iter().any(|y| d.atoms[y].el != 6 && order(d, x, y) > 1));
    let mut out = Vec::new();
    for o in (0..d.atoms.len()).filter(|&o| chalcogen(d, o) && d.atoms[o].charge == 0) {
        let [p, q] = d.neighbors(o)[..] else { continue };
        for (c, x) in [(p, q), (q, p)] {
            if acyl(d, c, o) && alcohol(x) && order(d, o, x) == 1 && sides_of(d, o, x).is_some() {
                out.push(Tie { o, x, acid: 0, alcohol: 0 });
            }
        }
    }
    let mut part = vec![usize::MAX; d.atoms.len()];
    let mut n = 0;
    for s in 0..d.atoms.len() {
        if part[s] != usize::MAX {
            continue;
        }
        let mut line = vec![s];
        part[s] = n;
        while let Some(a) = line.pop() {
            for b in d.neighbors(a) {
                let cut = out.iter().any(|t| t.o == a && t.x == b || t.o == b && t.x == a);
                if !cut && part[b] == usize::MAX {
                    part[b] = n;
                    line.push(b);
                }
            }
        }
        n += 1;
    }
    for t in &mut out {
        (t.acid, t.alcohol) = (part[t.o], part[t.x]);
    }
    (out, part)
}

/// The acid of an ester by its words: its other groups with their numbers or letters, the place
/// of the bromomethyl group, whether it has a hydrogen atom left, and the acid itself.
#[derive(Clone, PartialEq, Debug)]
struct Acid {
    groups: Vec<(String, String)>,
    on: String,
    hydrogen: bool,
    word: String,
}

/// A word with the number or letter before it: "1-(bromomethyl)" → ("1", "(bromomethyl)").
fn placed(word: &str) -> (Vec<String>, &str) {
    let (ls, rest) = lettered(word);
    if !ls.is_empty() {
        return (ls, rest);
    }
    let number = |l: &str| {
        let l = l.trim_end_matches(['′', '″', '‴']);
        !l.is_empty() && l.chars().all(|c| c.is_ascii_digit())
    };
    match word.split_once('-') {
        // ("2-methylpropyl" is a group: a place stands before marks or before a word that is a
        // group by itself.)
        Some((l, rest)) if l.split(',').all(number) => (l.split(',').map(str::to_string).collect(), rest),
        _ => (Vec::new(), word),
    }
}

/// The words of the ester `name`, which has `n` groups beside the bromomethyl group.
fn acid_of(name: &str, n: usize) -> Option<Acid> {
    let all = split_words(name);
    let (word, front) = all.split_last()?;
    let mut out = Acid { groups: Vec::new(), on: String::new(), hydrogen: false, word: word.to_string() };
    if !word.ends_with("ate") {
        return None;
    }
    let mut found = false;
    let mut others: Vec<&str> = Vec::new();
    for w in front {
        let (l, g) = placed(w);
        if bare(g) == STAND_IN && l.len() < 2 && !found {
            found = true;
            out.on = l.into_iter().next().unwrap_or_default();
        } else if is_hydrogen(w) {
            out.hydrogen = true;
        } else {
            others.push(w);
        }
    }
    // (The groups have places where the bromomethyl group has one.)
    for w in others {
        let (l, g): (Vec<String>, &str) = if out.on.is_empty() { (Vec::new(), w) } else { placed(w) };
        let k = if out.on.is_empty() { if front.len() == n + 1 { 1 } else { (2..=n).find(|&k| one_of(g, k).is_some())? } } else { l.len() };
        let one = if k == 1 { bare(g).to_string() } else { one_of(g, k)? };
        out.groups.extend((0..k).map(|i| (l.get(i).cloned().unwrap_or_default(), one.clone())));
    }
    out.groups.sort_by(|a, b| a.0.cmp(&b.0).then_with(|| alpha_cmp(&a.1, &b.1)));
    (found && out.groups.len() == n).then_some(out)
}

/// The part of a structure `kept` with a bromomethyl group on each of the atoms `on`.
fn with_stand_in(d: &Doc, kept: &[usize], on: &[usize]) -> Option<Doc> {
    let mut g = d.extract(&Selection { atoms: kept.iter().copied().collect(), ..Default::default() });
    for &o in on {
        let at = kept.iter().position(|&i| i == o)?;
        g.atoms[at].hydrogens = None;
        let pos = d.atoms[o].pos;
        let c = g.add_atom(pos + egui::vec2(crate::doc::BOND_LEN, 0.0), 6);
        g.add_bond(at, c, 1, Stereo::None)?;
        let x = g.add_atom(pos + egui::vec2(2.0 * crate::doc::BOND_LEN, 0.0), 35);
        g.add_bond(c, x, 1, Stereo::None)?;
    }
    Some(g)
}

/// The name of a compound with two or more molecules of one dibasic acid of carbon.
pub(super) fn name(d: &Doc) -> Option<String> {
    if OFF.with(|o| o.get()) || d.atoms.len() > 400 || crate::smallacids::off() || crate::iupac::names_a_unit() || d.atoms.iter().any(|a| a.isotope != 0 || a.radical != 0) || d.fragments().len() != 1 {
        return None;
    }
    joined_acids(d).or_else(|| one_carbonate(d))
}

/// The name of a compound with several carbonate groups that no group joins alike, or with the
/// halide of carbonic acid beside one: the ester of one of them, the others being groups of it,
/// "1-[(ethoxycarbonyl)oxy]propan-2-yl methyl carbonate".
fn one_carbonate(d: &Doc) -> Option<String> {
    let plain = |i: usize| d.atoms[i].charge == 0;
    // (Or a cyano group or an azido group in its place.)
    let halogen = |y: usize| matches!(d.atoms[y].el, 9 | 17 | 35 | 53)
        || d.neighbors(y).into_iter().any(|z| d.atoms[z].el == 7 && (d.atoms[y].el == 6 && order(d, y, z) == 3 || d.atoms[y].el == 7 && order(d, y, z) == 2 && d.atoms[z].charge == 1));
    // Carbonic acid or its half halide, and whether all its atoms are oxygen.
    let centre = |c: usize| {
        let nb = d.neighbors(c);
        d.atoms[c].el == 6 && plain(c) && nb.len() == 3 && !crate::iupac::atom_in_ring(d, c) && nb.iter().all(|&y| plain(y) && (chalcogen(d, y) || halogen(y))) && nb.iter().filter(|&&y| order(d, c, y) == 2).count() == 1 && nb.iter().filter(|&&y| halogen(y)).count() < 2
    };
    let group = |c: usize, o: usize| d.neighbors(o).into_iter().find(|&r| r != c);
    let ester = |o: usize, r: usize| matches!(d.atoms[r].el, 6 | 14 | 32 | 50 | 82) && plain(r) && order(d, o, r) == 1 && (crate::iupac::atom_in_ring(d, r) || !d.neighbors(r).into_iter().any(|y| d.atoms[y].el != 6 && order(d, r, y) > 1));
    let all: Vec<usize> = (0..d.atoms.len()).filter(|&c| centre(c)).collect();
    let singles = |c: usize| d.neighbors(c).into_iter().filter(move |&o| order(d, c, o) == 1);
    let mut whole: Vec<usize> = all.iter().copied().filter(|&c| d.neighbors(c).into_iter().all(|y| d.atoms[y].el == 8) && singles(c).all(|o| group(c, o).is_none_or(|r| ester(o, r)))).collect();
    if whole.is_empty() || all.len() < 2 {
        return None;
    }
    // (An acid is senior to an ester.)
    let acid = |c: usize| singles(c).any(|o| group(c, o).is_none());
    if whole.iter().any(|&c| acid(c)) {
        whole.retain(|&c| acid(c));
    }
    let mut names: Vec<(bool, String)> = Vec::new();
    for &c in whole.iter().take(8) {
        // With a methyl group in the place of the others it is the ester of carbonic acid.
        let mut gone: Vec<usize> = Vec::new();
        let mut on: Vec<usize> = Vec::new();
        for &z in all.iter().filter(|&&z| z != c) {
            let (o, side) = singles(z).filter(|&o| chalcogen(d, o)).find_map(|o| sides_of(d, o, z).filter(|s| s.0.contains(&c)).map(|s| (o, s.1)))?;
            gone.extend(side);
            on.push(o);
        }
        gone.sort_unstable();
        gone.dedup();
        let kept: Vec<usize> = (0..d.atoms.len()).filter(|i| gone.binary_search(i).is_err()).collect();
        let mut g = d.extract(&Selection { atoms: kept.iter().copied().collect(), ..Default::default() });
        for o in on {
            let Some(at) = kept.iter().position(|&i| i == o) else { continue };
            g.atoms[at].el = 8;
            g.atoms[at].hydrogens = None;
            let m = g.add_atom(d.atoms[o].pos + egui::vec2(crate::doc::BOND_LEN, crate::doc::BOND_LEN), 6);
            g.add_bond(at, m, 1, Stereo::None)?;
        }
        let one = apart(|| name_part(d, &g, &kept))?;
        if split_words(&one).last() != Some(&"carbonate") {
            return None;
        }
        let mut groups = Vec::new();
        let mut ring = false;
        for o in singles(c) {
            if let Some(r) = group(c, o) {
                let far = sides_of(d, o, r)?.1;
                ring |= crate::iupac::atom_in_ring(d, r) && all.iter().any(|z| far.contains(z));
                groups.push(crate::thiocarbonic::group_name(d, o, r)?);
            }
        }
        let mut words = ester_words(groups);
        if acid(c) {
            words.push("hydrogen".to_string());
        }
        words.push("carbonate".to_string());
        // (A ring with a hydroxy group is senior to such a chain.)
        names.push((!ring, words.join(" ")));
    }
    names.sort_by(|a, b| a.0.cmp(&b.0).then_with(|| alpha_cmp(&a.1, &b.1)));
    names.into_iter().find_map(|n| checked(d, n.1))
}

/// The names of like acids at the ends of a compound.
fn joined_acids(d: &Doc) -> Option<String> {
    // The ion of hydrogen carbonates as the acid: "disodium ethane-1,2-diyl bis(carbonate)".
    let mut n = d.clone();
    let mut charges = 0;
    let carbonic = |d: &Doc, c: usize| d.atoms[c].el == 6 && d.neighbors(c).len() == 3 && d.neighbors(c).iter().all(|&y| chalcogen(d, y)) && d.neighbors(c).iter().any(|&y| order(d, c, y) == 2);
    for o in 0..d.atoms.len() {
        if d.atoms[o].charge == -1 && chalcogen(d, o) && matches!(d.neighbors(o)[..], [c] if carbonic(d, c)) {
            n.atoms[o].charge = 0;
            n.atoms[o].hydrogens = None;
            charges += 1;
        }
    }
    if n.atoms.iter().map(|a| a.charge as i32).sum::<i32>() != 0 {
        return None;
    }
    let n = &n;
    let (ties, part) = ties(n);
    if ties.len() < 2 {
        return None;
    }
    let of = |acid: usize| ties.iter().filter(move |t| t.acid == acid);
    let half = |acid: usize| of(acid).count() == 1 && of(acid).all(|t| n.neighbors(t.o).into_iter().any(|c| c != t.x && carbonic(n, c) && n.neighbors(c).into_iter().any(|y| order(n, c, y) == 1 && n.neighbors(y).len() == 1)));
    let mut acids: Vec<usize> = ties.iter().map(|t| t.acid).collect();
    acids.sort_unstable();
    acids.dedup();
    acids.retain(|&a| of(a).count() >= 2 || half(a));
    if acids.len() < 2 {
        return None;
    }
    // The acids at the ends of the compound: all their groups but one have none of these behind.
    let behind = |t: &Tie| -> Option<bool> { Some(sides_of(n, t.o, t.x)?.1.iter().any(|&i| part[i] != t.acid && acids.contains(&part[i]))) };
    let mut ends: Vec<(&Tie, Vec<&Tie>)> = Vec::new();
    for &a in &acids {
        let (inner, outer): (Vec<&Tie>, Vec<&Tie>) = of(a).partition(|t| behind(t) == Some(true));
        if let [t] = inner[..] {
            ends.push((t, outer));
        }
    }
    if ends.len() < 2 {
        return None;
    }
    if charges == 0 {
        if let [(_, a), (_, b)] = &ends[..] {
            if let ([a], [b]) = (&a[..], &b[..]) {
                if let Some(n) = chain_name(n, [a, b]) {
                    return Some(n);
                }
            }
        }
    }
    // The ends alike.
    let mut links: Vec<Link> = Vec::new();
    let mut words: Vec<Acid> = Vec::new();
    for (t, outer) in &ends {
        let (acid, _) = sides_of(n, t.o, t.x)?;
        let g = with_stand_in(n, &acid, &[t.o])?;
        words.push(acid_of(&apart(|| name_part(n, &g, &acid))?, outer.len())?);
        links.push(Link { o: t.o, x: t.x, acid });
    }
    // (One carbonic acid with its hydrogen atom, another with a group: "ethyl hydrogen
    // ethane-1,2-diyl bis(carbonate)".)
    if words.iter().any(|w| w.hydrogen) && words.iter().any(|w| !w.hydrogen && w.on.is_empty()) {
        for w in words.iter_mut().filter(|w| w.hydrogen && w.on.is_empty() && w.groups.is_empty()) {
            w.hydrogen = false;
            w.groups.push((String::new(), "hydrogen".to_string()));
        }
    }
    let places = |w: &Acid| (w.word.clone(), w.on.clone(), w.hydrogen, w.groups.iter().map(|g| g.0.clone()).collect::<Vec<_>>());
    let mut kinds: Vec<_> = words.iter().map(places).collect();
    kinds.sort();
    kinds.dedup();
    for kind in kinds {
        let main: Vec<usize> = (0..links.len()).filter(|&i| places(&words[i]) == kind).collect();
        if main.len() < 2 {
            continue;
        }
        for (head, set) in crate::polyol::heads(n, &links, &main) {
            let own = set.iter().flat_map(|&l| &links[l].acid).filter(|&&i| d.atoms[i].charge == -1).count();
            let mine: Vec<&Acid> = set.iter().map(|&l| &words[l]).collect();
            let alike = mine.iter().all(|w| w.groups == mine[0].groups) || even(n, &links, &set);
            if set.len() < 2 || own != charges || charges != 0 && charges != set.len() || !alike || !senior_acid(n, &links, &set, &main, &kind.0) {
                continue;
            }
            if let Some(n) = checked(d, say(&head, &mine, charges > 0)?) {
                return Some(n);
            }
        }
    }
    None
}

/// What `f` gives with the names of this module left out.
fn apart<T>(f: impl FnOnce() -> T) -> T {
    let old = OFF.with(|o| o.replace(true));
    let out = f();
    OFF.with(|o| o.set(old));
    out
}

/// The row of acids and diols between two ester groups as one chain with "a" prefixes: the name
/// of its acid with both groups off, "…tetraoxa…dioic acid", as that of the ester.
fn chain_name(d: &Doc, outer: [&Tie; 2]) -> Option<String> {
    let mut names = Vec::new();
    let mut gone: Vec<usize> = Vec::new();
    for t in outer {
        let (_, group) = sides_of(d, t.o, t.x)?;
        names.push(outer_group(d, t, &group)?);
        gone.extend(group);
    }
    let kept: Vec<usize> = (0..d.atoms.len()).filter(|i| !gone.contains(i)).collect();
    let mut g = d.extract(&Selection { atoms: kept.iter().copied().collect(), ..Default::default() });
    let at: Vec<usize> = outer.iter().filter_map(|t| kept.iter().position(|&i| i == t.o)).collect();
    for &i in &at {
        g.atoms[i].hydrogens = None;
    }
    let acid = name_part(d, &g, &kept)?;
    let stem = acid.strip_suffix("dioic acid").filter(|s| s.contains("oxa") && s.contains("oxo"))?;
    let ion = format!("{stem}dioate");
    let kinds = crate::polyacid::kinds_of_atoms(&g);
    let [a, b] = &names[..] else { return None };
    if a == b || kinds[*at.first()?] == kinds[*at.last()?] {
        return checked(d, format!("{} {ion}", ester_words(names.clone()).join(" ")));
    }
    // (Unlike groups on a chain with unlike halves have the numbers of its ends.)
    let last = stem.rsplit_once(',')?.1.trim_end_matches('-').to_string();
    let mut both = [(a.clone(), "1".to_string()), (b.clone(), last.clone())];
    for _ in 0..2 {
        let mut words = both.to_vec();
        words.sort_by(|a, b| alpha_cmp(&a.0, &b.0));
        let front: Vec<String> = words.iter().map(|(g, l)| crate::thiocarbonic::after_letter(l, g)).collect();
        if let Some(n) = checked(d, format!("{} {ion}", front.join(" "))) {
            return Some(n);
        }
        both = [(a.clone(), last.clone()), (b.clone(), "1".to_string())];
    }
    None
}

/// The name of a group on the acid at the end of a row, which has nothing senior to that acid.
fn outer_group(d: &Doc, t: &Tie, group: &[usize]) -> Option<String> {
    let mut kept = group.to_vec();
    kept.push(t.o);
    kept.sort_unstable();
    let mut g = d.extract(&Selection { atoms: kept.iter().copied().collect(), ..Default::default() });
    let at = kept.iter().position(|&i| i == t.o)?;
    g.atoms[at].hydrogens = None;
    g.atoms[at].el = 8;
    // (As the ester of butanedioic acid.)
    let mut on = at;
    let pos = d.atoms[t.o].pos;
    for (i, el) in [6u8, 6, 6, 6, 8, 6, 35].into_iter().enumerate() {
        let a = g.add_atom(pos + egui::vec2((i + 1) as f32 * crate::doc::BOND_LEN, 0.0), el);
        g.add_bond(on, a, 1, Stereo::None)?;
        if i == 0 || i == 3 {
            let o = g.add_atom(pos + egui::vec2((i + 1) as f32 * crate::doc::BOND_LEN, crate::doc::BOND_LEN), 8);
            g.add_bond(a, o, 2, Stereo::None)?;
        }
        on = a;
    }
    let a = acid_of(&apart(|| name_part(d, &g, &kept))?, 1)?;
    (a.word == "butanedioate").then(|| a.groups[0].1.clone())
}

/// Whether the acid is the senior one of the compound: with methyl groups in place of the like
/// acids `main`, but the first of the set, the compound is named as its ester.
fn senior_acid(d: &Doc, links: &[Link], set: &[usize], main: &[usize], acid: &str) -> bool {
    let named = || -> Option<bool> {
        let first = set.first()?;
        let others: Vec<usize> = main.iter().copied().filter(|l| l != first && !links[*l].acid.contains(&links[*first].o)).collect();
        let others = &others[..];
        let mut gone: Vec<usize> = others.iter().flat_map(|&l| links[l].acid.iter().copied().filter(move |&i| i != links[l].o)).collect();
        gone.sort_unstable();
        gone.dedup();
        let kept: Vec<usize> = (0..d.atoms.len()).filter(|i| gone.binary_search(i).is_err()).collect();
        let mut g = d.extract(&Selection { atoms: kept.iter().copied().collect(), ..Default::default() });
        for &l in others {
            let at = kept.iter().position(|&i| i == links[l].o)?;
            g.atoms[at].el = 8;
            g.atoms[at].hydrogens = None;
            let c = g.add_atom(d.atoms[links[l].o].pos + egui::vec2(crate::doc::BOND_LEN, crate::doc::BOND_LEN), 6);
            g.add_bond(at, c, 1, Stereo::None)?;
        }
        let n = apart(|| name_part(d, &g, &kept))?;
        Some(split_words(&n).last() == Some(&acid))
    };
    named().unwrap_or(false)
}

/// The words of the name: the groups of all acids, the group between them, and the acid with its
/// number.
fn say(head: &str, acids: &[&Acid], ion: bool) -> Option<String> {
    let k = acids.len();
    let first = acids[0];
    let mut all: Vec<(String, String, usize)> = acids.iter().enumerate().flat_map(|(i, w)| w.groups.iter().map(move |g| (g.1.clone(), g.0.clone(), i))).collect();
    let alike = acids.iter().all(|w| w.groups == first.groups);
    let mut places = !first.on.is_empty();
    // (To tell which groups are on one acid.)
    let mut on = first.on.clone();
    if !places && first.groups.len() > 1 && !alike {
        places = true;
        on = "O".to_string();
        all.iter_mut().for_each(|g| g.1 = "O".to_string());
    }
    // (The acid of the group cited first is the one without primes.)
    all.sort_by(|a, b| (a.0 == "hydrogen").cmp(&(b.0 == "hydrogen")).then_with(|| alpha_cmp(&a.0, &b.0)).then_with(|| a.2.cmp(&b.2)).then_with(|| a.1.cmp(&b.1)));
    let turned = all.first().map_or(0, |g| g.2);
    let place = |i: usize| if alike { i } else { (i + k - turned) % k };
    let mut front: Vec<String> = Vec::new();
    let mut i = 0;
    while i < all.len() {
        let n = all[i..].iter().take_while(|g| g.0 == all[i].0).count();
        let word = ester_words(vec![all[i].0.clone(); n]).join("");
        let mut at: Vec<(usize, String)> = all[i..i + n].iter().map(|g| (place(g.2), g.1.clone())).collect();
        at.sort_by(|a, b| a.1.cmp(&b.1).then(a.0.cmp(&b.0)));
        let marks: Vec<String> = at.iter().map(|(p, l)| primed(l, *p)).collect();
        front.push(if places { crate::thiocarbonic::after_letter(&marks.join(","), &word) } else { word });
        i += n;
    }
    // ("dicarbonate" is of dicarbonic acid.)
    let one = if first.hydrogen && !ion { format!("hydrogen {}", first.word) } else { first.word.clone() };
    let acid = if one.contains("carbon") && !one.contains("carboxyl") || one.contains(' ') { format!("{}({one})", TIMES.get(k)?) } else { crate::salts::multiplied_anion(&one, k) };
    let marks: Vec<String> = (0..k).filter(|_| places).map(|i| primed(&on, i)).collect();
    let marked = head.contains(|c: char| !c.is_ascii_lowercase()) || crate::multiplic::acyl_with_groups(head);
    front.push(match (marks.is_empty(), marked) {
        (true, _) => format!("{head} {acid}"),
        (_, true) => format!("{}-({head}) {acid}", marks.join(",")),
        _ => format!("{}-{head} {acid}", marks.join(",")),
    });
    Some(front.join(" "))
}

/// The number an acid's word has, and the acid: "dibutanedioate", "bis(carbonate)",
/// "di(benzene-1,4-dicarboxylate)", "bis(methyl butanedioate)".
fn counted(word: &str) -> Option<(usize, &str)> {
    for k in (2..TIMES.len()).rev() {
        if let Some(r) = word.strip_prefix(TIMES[k]).filter(|r| bare(r) != *r) {
            return Some((k, bare(r)));
        }
    }
    (2..=12).rev().find_map(|k| {
        let r = word.strip_prefix(*crate::rules::MULT.get(k)?)?;
        // ("dicarbonate" is of dicarbonic acid.)
        (!r.is_empty() && !r.starts_with("carbon")).then(|| (k, bare(r)))
    })
}

/// The structure of such a name.
pub(super) fn structure(plain: &str) -> Option<Doc> {
    if plain.contains('\'') {
        return structure(&plain.replace("''", "″").replace('\'', "′"));
    }
    if !plain.trim_end_matches([')', ']', '}']).ends_with("ate") || !plain.contains(' ') {
        return None;
    }
    let all = split_words(plain);
    let (last, front) = all.split_last()?;
    let (k, inner) = counted(last)?;
    const OTHERS: [&str; 9] = ["phosph", "ars", "stib", "bor", "sulf", "selen", "tell", "silic", "nitr"];
    if !inner.ends_with("ate") || inner.split(' ').next_back().is_some_and(|a| OTHERS.iter().any(|o| a.contains(o)) && !a.contains("carbo")) {
        return None;
    }
    let polyvalent = |w: &str| {
        let (letters, rest) = lettered(w);
        let g = bare(placed(w).1);
        let g = if g.ends_with("yl") || g.ends_with("ylene") || g.ends_with("ylidene") { g } else if letters.is_empty() { bare(w) } else { bare(rest) };
        crate::multiplic::is_joined(g, k) || ["diyl", "triyl", "tetrayl", "pentayl", "hexayl", "ylene", "ylidene"].iter().any(|e| g.trim_end_matches([')', ']', '}']).ends_with(e))
    };
    let mut heads = front.iter().enumerate().filter(|w| polyvalent(w.1)).map(|w| w.0);
    let head = heads.next()?;
    if heads.next().is_some() {
        return None;
    }
    // ("1,1′-(ethane-1,2-diyl)": the places of the acids; "1,4-phenylene" has those of its own.)
    let (on, group) = match placed(front[head]) {
        (l, g) if l.len() == k && bare(g) != g || l.len() == k && l.iter().any(|x| x.ends_with(['′', '″', '‴'])) => (l, bare(g)),
        _ => (Vec::new(), bare(front[head])),
    };
    let mut each: Vec<Vec<String>> = vec![Vec::new(); k];
    let mut loose: Vec<String> = Vec::new();
    for w in front.iter().enumerate().filter(|w| w.0 != head).map(|w| w.1) {
        if let Some(n) = hydrogens_in(w).filter(|_| lettered(w).0.is_empty()) {
            loose.extend(vec!["hydrogen".to_string(); n]);
            continue;
        }
        let (letters, rest) = if on.is_empty() && lettered(w).0.is_empty() { (Vec::new(), *w) } else { placed(w) };
        let gs = many_groups(rest, letters.len())?;
        if letters.is_empty() {
            loose.extend(gs);
            continue;
        }
        if letters.len() != gs.len() {
            return None;
        }
        for (l, g) in letters.iter().zip(gs) {
            let (l, i) = unprimed(l);
            each.get_mut(i)?.push(format!("{l}-({g})"));
        }
    }
    if loose.len() % k != 0 {
        return None;
    }
    let per = loose.len() / k;
    let mut counts: Vec<(String, usize)> = Vec::new();
    for g in &loose {
        match counts.iter_mut().find(|c| c.0 == *g) {
            Some(c) => c.1 += 1,
            None => counts.push((g.clone(), 1)),
        }
    }
    let same = counts.iter().all(|c| c.1 % k == 0);
    if !same && per > 1 {
        return None;
    }
    for (i, e) in each.iter_mut().enumerate() {
        if same {
            e.extend(counts.iter().flat_map(|c| std::iter::repeat_n(c.0.clone(), c.1 / k)));
        } else {
            e.extend(loose[i * per..(i + 1) * per].iter().cloned());
        }
    }
    let (own, acid) = inner.rsplit_once(' ').map_or(("", inner), |x| x);
    // Without groups of its own only the ion of carbonic acid is meant.
    let ion = own.is_empty() && each.iter().all(|e| e.is_empty());
    if ion && !(acid.contains("carbon") && last.starts_with(TIMES[k]) && bare(&last[TIMES[k].len()..]) != &last[TIMES[k].len()..]) {
        return None;
    }
    let on = on.first().map(|l| format!("{}-", unprimed(l).0)).unwrap_or_default();
    let residue = |mine: &[String]| -> Option<(Doc, usize)> {
        let mut words: Vec<String> = if on.is_empty() || mine.iter().all(|g| lettered(g).0.is_empty()) { if on.is_empty() { ester_words(mine.to_vec()) } else { mine.to_vec() } } else { ester_words_of(mine) };
        words.push(format!("{on}({STAND_IN})"));
        words.extend(split_words(own).into_iter().map(str::to_string));
        words.sort_by_key(|w| is_hydrogen(w));
        words.push(acid.to_string());
        let d = formats::expand_labels(&crate::names::name_to_structure(&words.join(" "))?);
        let mut found = None;
        for x in (0..d.atoms.len()).filter(|&x| d.atoms[x].el == 35) {
            let [c] = d.neighbors(x)[..] else { continue };
            let Some(o) = d.neighbors(c).into_iter().find(|&o| o != x && d.neighbors(c).len() == 2 && chalcogen(&d, o)) else { continue };
            if d.neighbors(o).into_iter().any(|p| p != c && acyl(&d, p, o)) && found.replace((x, c, o)).is_some() {
                return None;
            }
        }
        let (x, c, o) = found?;
        let mut r = d.clone();
        r.remove_atoms(&[x, c].into_iter().collect());
        let site = o - usize::from(x < o) - usize::from(c < o);
        r.atoms[site].hydrogens = None;
        Some((r, site))
    };
    let residues: Vec<(Doc, usize)> = if each.windows(2).all(|w| w[0] == w[1]) { vec![residue(&each[0])?; k] } else { each.iter().map(|e| residue(e)).collect::<Option<_>>()? };
    // (An acid with a group left that the name has none for is another compound; the ion has its
    // charges on carbonic acid.)
    let charged = |d: &Doc| d.atoms.iter().filter(|a| a.charge != 0).count();
    if residues.iter().any(|r| charged(&r.0) != usize::from(ion)) {
        return None;
    }
    super::joined(group, k, &residues)
}

#[cfg(test)]
mod tests {
    #[test]
    fn dibasic_acids_on_one_diol() {
        for (smi, want) in [
            ("CCOC(=O)CCC(=O)OCCCOC(=O)CCC(=O)OCC", "diethyl propane-1,3-diyl dibutanedioate"),
            ("CCCOC(=O)CC(=O)Oc1ccc(OC(=O)CC(=O)OCC)cc1", "ethyl propyl 1,4-phenylene dipropanedioate"),
            ("COC(=O)OCCCCOC(=O)OC", "dimethyl butane-1,4-diyl bis(carbonate)"),
            ("CCOC(=S)SCCSC(=S)OCC", "O,O′-diethyl S,S′-(ethane-1,2-diyl) bis(carbonodithioate)"),
            ("COC(=O)CCCC(=O)OCCOCCOC(=O)CCCC(=O)OC", "dimethyl oxydi(ethane-2,1-diyl) di(pentanedioate)"),
            ("COC(=O)/C=C/C(=O)OCCOC(=O)/C=C/C(=O)OC", "dimethyl ethane-1,2-diyl di[(2E)-but-2-enedioate]"),
            ("COC(=O)c1ccc(cc1)C(=O)OCCOC(=O)c1ccc(cc1)C(=O)OC", "dimethyl ethane-1,2-diyl di(benzene-1,4-dicarboxylate)"),
            ("COC(=O)OCC(COC(=O)OC)(COC(=O)OC)COC(=O)OC", "dimethyl 2,2-bis{[(methoxycarbonyl)oxy]methyl}propane-1,3-diyl bis(carbonate)"),
            ("CCOC(=O)CCC(=O)Oc1cccc(OC(=O)CCC(=O)Oc2cccc(OC(=O)CCC(=O)OCC)c2)c1", "diethyl butanedioylbis(oxy-3,1-phenylene) dibutanedioate"),
            ("CCOC(=O)CCC(=O)OCCCOC(=O)CCC(=O)OCCCOC(=O)CCC(=O)OCC", "diethyl 4,10,13,19-tetraoxo-5,9,14,18-tetraoxadocosane-1,22-dioate"),
            // Carbonates that are not all alike.
            ("CCOC(=O)OCCCOC(=O)OC(C)C", "ethyl propan-2-yl propane-1,3-diyl bis(carbonate)"),
            ("CCOC(=O)OCc1ccc(OC(=O)OC)cc1", "4-{[(ethoxycarbonyl)oxy]methyl}phenyl methyl carbonate"),
            ("COC(=O)OC1CCC(CC1)COC(=O)OCC", "4-{[(ethoxycarbonyl)oxy]methyl}cyclohexyl methyl carbonate"),
        ] {
            let d = crate::formats::parse_smiles(smi).unwrap();
            assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(want), "{smi}");
            let back = crate::names::name_to_structure(want).unwrap_or_else(|| panic!("{want} is not read"));
            assert!(crate::names::same_structure(&crate::formats::expand_labels(&back), &crate::formats::expand_labels(&d)), "{want}");
        }
    }
}
