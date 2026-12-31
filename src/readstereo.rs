//! The configuration a typed name states, where the reader has drawn the compound without it
//! (P-91, P-93): "trans-4-(trans-4-propylcyclohexyl)cyclohexan-1-ol", "(1r)-1,3,5-trimethyl-
//! cyclohexane", "(2Z,2′E)-3,3′-(1,4-phenylene)diacrylic acid". Only for a name as it is typed
//! (`names::read_copied`), and only where no letter came out: a drawing that shows what its
//! name says is left as it is.
//!
//! The letters are tried on every configuration the compound has, and drawn where one alone
//! fits. A configuration the compound cannot have ("(1E)-cyclohex-1-ene", "(2E)-butane") leaves
//! the name unread, for as a compound without a stated configuration it would say less than it
//! was given.

use crate::doc::{Doc, Stereo};
use crate::readmore::Reader;

/// Unlike letters or words of the double bonds of a chain that have no numbers of their own, with
/// the numbers the chain's name gives, in their order: "(E,Z)-2,4-decadienoic acid", "trans,cis-
/// 2,6-nonadienal", "cis-9,trans-11-octadecadienoic acid". Where the chain has more double bonds
/// than letters, "(Z,E)-3,7,11-trimethyl-2,6,10-dodecatrien-1-ol", the letters are those of the
/// bonds that can have them.
pub(crate) fn polyene(name: &str, reader: Reader) -> Option<String> {
    if !["dien", "trien", "tetraen", "pentaen", "hexaen"].iter().any(|w| name.contains(w)) {
        return None;
    }
    let (from, to, letters, own) = (0..name.len()).filter(|&i| name.is_char_boundary(i) && (i == 0 || matches!(name.as_bytes()[i - 1], b' ' | b'-' | b'(' | b'['))).find_map(|i| letters_at(&name[i..]).map(|(n, l, own)| (i, i + n, l, own)))?;
    let (front, rest) = (&name[..from], &name[to..]);
    let said = |at: &[&str]| -> String { at.iter().zip(letters.iter().cycle()).map(|(l, c)| format!("{l}{c}")).collect::<Vec<_>>().join(",") };
    if !own.is_empty() {
        let at: Vec<&str> = own.iter().map(String::as_str).collect();
        let new = format!("{front}({})-{}-{rest}", said(&at), own.join(","));
        return reader(&new).map(|_| new);
    }
    let every = letters.len() == 1;
    if !every && letters.iter().all(|c| *c == letters[0]) {
        return None;
    }
    // The numbers of the double bonds: "2,4-decadien…" or "deca-2,4-dien…".
    let b = rest.as_bytes();
    let at: Vec<&str> = (0..b.len()).filter(|&j| b[j].is_ascii_digit() && (j == 0 || matches!(b[j - 1], b'-' | b' ' | b'(' | b'['))).find_map(|j| {
        let end = j + rest[j..].find(|c: char| !(c.is_ascii_digit() || c == ','))?;
        let list: Vec<&str> = rest[j..end].split(',').collect();
        let many = ["", "", "di", "tri", "tetra", "penta", "hexa"].get(list.len()).filter(|m| !m.is_empty())?;
        let text = rest[end..].strip_prefix('-')?;
        let bonds = format!("a{many}en");
        let older = || text.find(&bonds).is_some_and(|k| (3..=9).contains(&k) && !text.starts_with("cyclo") && text[..k].chars().all(|c| c.is_ascii_alphabetic()));
        let newer = || rest[..j].ends_with("a-") && text.starts_with(&bonds[1..]);
        (list.iter().all(|l| !l.is_empty()) && (older() || newer())).then_some(list)
    })?;
    if at.len() < letters.len() {
        return None;
    }
    // ("all-cis-": of all that can have a letter.)
    let counts: Vec<usize> = if every { (2..=at.len()).rev().collect() } else { vec![letters.len()] };
    for n in counts {
        let mut found = None;
        for pick in (0u32..1 << at.len()).filter(|p| p.count_ones() as usize == n) {
            let some: Vec<&str> = at.iter().enumerate().filter(|(k, _)| pick >> k & 1 == 1).map(|x| *x.1).collect();
            // (In front of the groups too: "N-isobutyl-(E,Z)-2,4-decadienamide".)
            let ways = [Some(format!("{front}({})-{rest}", said(&some))), (!front.is_empty() && !front.contains([' ', '(', '['])).then(|| format!("({})-{front}{rest}", said(&some)))];
            let new = ways.into_iter().flatten().find(|w| reader(w).is_some_and(|d| letters_of(&d).len() >= n));
            if new.is_some() && std::mem::replace(&mut found, new).is_some() {
                return None;
            }
        }
        if found.is_some() {
            return found;
        }
    }
    None
}

/// The letters of double bonds at the start of a text, how long that part is, and the numbers of
/// the bonds where they stand among the words: "(E,Z)-", "trans,cis-", "cis-9,trans-11-". One
/// letter alone is that of every bond: "all-cis-", "(all-Z)-".
fn letters_at(text: &str) -> Option<(usize, Vec<char>, Vec<String>)> {
    const EVERY: [(&str, char); 8] = [("all-cis-", 'Z'), ("all-trans-", 'E'), ("(all-Z)-", 'Z'), ("(all-E)-", 'E'), ("(all-cis)-", 'Z'), ("(all-trans)-", 'E'), ("all-(Z)-", 'Z'), ("all-(E)-", 'E')];
    if let Some((w, c)) = EVERY.iter().find(|w| text.starts_with(w.0)) {
        return Some((w.len(), vec![*c], Vec::new()));
    }
    if let Some(inner) = text.strip_prefix('(') {
        let e = inner.find(")-")?;
        let letters: Vec<char> = inner[..e].split(',').map(|l| match l.trim() { "E" => Some('E'), "Z" => Some('Z'), _ => None }).collect::<Option<_>>()?;
        return (letters.len() > 1).then_some((e + 3, letters, Vec::new()));
    }
    let (mut letters, mut own, mut at) = (Vec::new(), Vec::new(), 0);
    loop {
        let (word, c) = [("cis", 'Z'), ("trans", 'E')].into_iter().find(|w| text[at..].starts_with(w.0))?;
        letters.push(c);
        at += word.len();
        let after = &text[at..];
        if let Some(n) = after.strip_prefix('-').map(|r| r.len() - r.trim_start_matches(|c: char| c.is_ascii_digit()).len()).filter(|n| (1..=2).contains(n)) {
            // ("trans-2,cis-6-nonadienal"; but "trans,cis-2,6-nonadienal" has its numbers behind.)
            let more = text[at + 1 + n..].starts_with(",cis-") || text[at + 1 + n..].starts_with(",trans-");
            if more || !own.is_empty() && own.len() + 1 == letters.len() {
                own.push(after[1..=n].to_string());
                at += n + 1;
            }
        }
        match text.as_bytes().get(at)? {
            b',' => at += 1,
            b'-' => break,
            _ => return None,
        }
    }
    (letters.len() > 1 && (own.is_empty() || own.len() == letters.len())).then_some((at + 1, letters, own))
}

/// The drawing with the configuration of its name, or none where it cannot have it.
pub(crate) fn settled(name: &str, d: Doc, reader: Reader) -> Option<Doc> {
    if !name.contains('-') || d.atoms.len() > 120 {
        return Some(d);
    }
    // (The number of the compound copied with its name has letters of its own: "… ((E)-18f)",
    // "… [(E)-39]".)
    let whole = name.trim_end();
    let number = [(" (", ')'), (" [", ']')].into_iter().find_map(|(open, close)| whole.rfind(open).filter(|&k| whole.len() - k < 20 && whole.ends_with(close)));
    let name = number.map_or(name, |k| &name[..k]);
    let said = crate::iupac::letters_stated(name);
    // (A group named alone, "(1S)-1-hydroxyethyl", has its centre only when it is joined.)
    if said.is_empty() || d.atoms.iter().any(|a| crate::doc::is_metal_el(a.el) || a.el == 0 || a.radical != 0) || d.fragments().len() != 1 {
        return Some(d);
    }
    let shown = letters_of(&d);
    if shown.len() >= said.len() {
        return Some(d);
    }
    let low = name.to_ascii_lowercase();
    // (Places in the letters' own way: a drawing says more than "rel-", "rac-" and the marks of
    // an axis or a plane here.)
    if ["rel", "rac", "ent-", "meso", "syn", "anti", "endo", "exo", "seqcis", "seqtrans"].iter().any(|w| low.contains(w)) || said.iter().any(|c| crate::cip::is_axis(*c)) || name.contains('*') {
        return Some(d);
    }
    let words = words_said(&low);
    if words.len() == said.len() {
        return by_words(name, &words, d, &shown, reader);
    }
    if !words.is_empty() {
        return Some(d);
    }
    let double = |v: &[char], c: char| v.iter().filter(|x| crate::cip::usual(**x) == c).count();
    let Some(all) = crate::iupac::every_configuration(&d, 64) else { return Some(d) };
    let forms: Vec<(Vec<char>, &Doc)> = all.iter().map(|x| (letters_of(x), x)).collect();
    // The letters as they are; then with r and s for R and S, as many authors write them.
    let small_only = said.iter().all(|c| matches!(c, 'r' | 's'));
    for exact in [true, false] {
        let fits: Vec<&Doc> = forms.iter().filter(|(l, _)| (l.len() == said.len() || small_only && exact) && within(&said, l, exact)).map(|x| x.1).collect();
        if let Some(one) = only(&fits) {
            return Some(one.clone());
        }
        if !fits.is_empty() {
            break;
        }
    }
    // R and S for a pair of mirror-image places beside a small letter, "(1R,3S,5r)-1,3,5-tri-
    // methylcyclohexane": Formula gives the letter of the third place alone.
    let small: Vec<char> = said.iter().copied().filter(|c| matches!(c, 'r' | 's')).collect();
    if !small.is_empty() && small.len() + 2 * double_of(&said, 'R') == said.len() && double_of(&said, 'R') == double_of(&said, 'S') {
        let fits: Vec<&Doc> = forms.iter().filter(|(l, _)| l.len() == small.len() && within(&small, l, true)).map(|x| x.1).collect();
        if let Some(one) = only(&fits) {
            return Some(one.clone());
        }
    }
    // What no configuration of the compound shows: an E in a small ring or without a double
    // bond, a small letter no centre has, a letter where nothing is a centre.
    let centres = said.iter().filter(|c| crate::cip::is_centre(**c)).count();
    let impossible = double(&said, 'E') > double(&shown, 'E') && held_in_rings(&d)
        || small_only && !forms.iter().any(|(l, _)| within(&said, l, true))
        || centres > 0 && no_centre(&d, &forms);
    (!impossible).then_some(d)
}

/// How often a letter is in a list, as it stands.
fn double_of(v: &[char], c: char) -> usize {
    v.iter().filter(|x| **x == c).count()
}

/// Whether the double bonds a letter could be about are all in small rings, with hydrogen at
/// both ends, so that they are Z (P-93.5.1.4.1), or there is none. (A double bond outside the
/// rings with two like groups is left alone: data collections give such ones letters.)
fn held_in_rings(d: &Doc) -> bool {
    let rings = crate::chem::sssr(d);
    let aromatic = crate::chem::aromatic_bonds(d);
    d.bonds.iter().enumerate().filter(|(k, b)| b.order == 2 && !aromatic.contains(k)).all(|(_, b)| {
        let hetero = |x: usize| matches!(d.atoms[x].el, 8 | 16 | 34) && d.neighbors(x).len() == 1;
        if hetero(b.a) || hetero(b.b) || crate::cip::descriptors(d).bond(b.a, b.b).is_some_and(|c| c != crate::cip::UNDEFINED) {
            return true;
        }
        let inside = rings.iter().any(|r| r.len() < 9 && r.contains(&b.a) && r.contains(&b.b));
        inside && d.implicit_h(b.a) == 1 && d.implicit_h(b.b) == 1
    })
}

/// The descriptors a drawing shows.
fn letters_of(d: &Doc) -> Vec<char> {
    crate::cip::descriptors(d).all().copied().filter(|c| *c != crate::cip::UNDEFINED).collect()
}

/// Whether every letter of the first list is in the second, each as often.
fn within(said: &[char], has: &[char], exact: bool) -> bool {
    let mut left = has.to_vec();
    said.iter().all(|s| {
        let at = left.iter().position(|x| if exact { x == s } else { crate::cip::agrees(*s, *x) });
        at.map(|k| left.remove(k)).is_some()
    })
}

/// The one compound among drawings that may show it several times over.
fn only<'a>(fits: &[&'a Doc]) -> Option<&'a Doc> {
    let first = fits.first()?;
    if fits.len() > 1 {
        let name = |d: &Doc| crate::names::structure_names(d).0;
        let one = name(first)?;
        if !fits[1..].iter().all(|d| name(d).as_deref() == Some(&one)) {
            return None;
        }
    }
    Some(first)
}

/// Whether nothing in a compound can be R or S: no centre, no axis between rings that hold
/// each other, no atom that could be one with a fourth group or a lone pair.
fn no_centre(d: &Doc, forms: &[(Vec<char>, &Doc)]) -> bool {
    let plain = |el: u8| matches!(el, 1 | 6 | 7 | 8 | 9 | 17 | 35 | 53);
    forms.iter().all(|f| !f.0.iter().any(|c| crate::cip::is_centre(*c)))
        && d.atoms.iter().all(|a| plain(a.el) && a.charge == 0)
        // (Rings that hold each other, and those of eight atoms, can have an axis or a plane.)
        && !(crate::chem::sssr(d).iter().any(|r| r.len() > 7 || d.bonds.iter().any(|b| b.order == 2 && r.contains(&b.a) && r.contains(&b.b))))
        && !d.atoms.iter().enumerate().any(|(i, _)| d.bonds.iter().filter(|b| b.order == 2 && (b.a == i || b.b == i)).count() > 1)
}

/// The words "cis" and "trans" of a name, in its order: true for "trans".
fn words_said(low: &str) -> Vec<bool> {
    places_said(low).into_iter().map(|x| x.1).collect()
}

/// The same with the place of each.
fn places_said(low: &str) -> Vec<(usize, bool)> {
    let start = |k: usize| k == 0 || matches!(low.as_bytes()[k - 1], b' ' | b'(' | b'[' | b'{' | b'-' | b',');
    let mut at: Vec<(usize, bool)> = low.match_indices("cis-").map(|x| (x.0, false)).chain(low.match_indices("trans-").map(|x| (x.0, true))).filter(|x| start(x.0)).collect();
    at.sort();
    at
}

/// A ring with two atoms that have one group and one hydrogen atom each: the ring from the
/// first of them on, and the place of the second in it.
struct Pair {
    ring: Vec<usize>,
    second: usize,
}

/// The rings of a compound whose configuration is "cis" or "trans". None where a ring has
/// other places that need a word, or shares atoms with another ring.
fn pairs(d: &Doc) -> Option<Vec<Pair>> {
    let rings = crate::chem::sssr(d);
    let mut out = Vec::new();
    for ring in &rings {
        let single = |k: usize| d.find_bond(ring[k], ring[(k + 1) % ring.len()]).is_some_and(|b| d.bonds[b].order == 1);
        let bearing: Vec<usize> = centres_of(d, ring);
        if bearing.len() < 2 || !(0..ring.len()).all(single) {
            continue;
        }
        if bearing.len() != 2 {
            return None;
        }
        // Two rings with a bond in common, "trans-decahydronaphthalene": the word is about its
        // two atoms, and is said of one ring of the two.
        let beside: Vec<&Vec<usize>> = rings.iter().filter(|r| *r != ring && r.iter().any(|a| ring.contains(a))).collect();
        if let Some(other) = beside.first() {
            let shared: Vec<usize> = ring.iter().copied().filter(|a| other.contains(a)).collect();
            if beside.len() > 1 || shared.len() != 2 || !bearing.iter().all(|&k| shared.contains(&ring[k])) || centres_of(d, other).len() != 2 {
                return None;
            }
            if out.iter().any(|p: &Pair| p.ring.iter().filter(|a| shared.contains(a)).count() == 2) {
                continue;
            }
        }
        let mut turned = ring.clone();
        turned.rotate_left(bearing[0]);
        out.push(Pair { ring: turned, second: bearing[1] - bearing[0] });
    }
    Some(out)
}

/// The places in a ring of the carbon atoms with one group and one hydrogen atom.
fn centres_of(d: &Doc, ring: &[usize]) -> Vec<usize> {
    (0..ring.len()).filter(|&k| d.atoms[ring[k]].el == 6 && d.neighbors(ring[k]).len() == 3 && d.implicit_h(ring[k]) == 1).collect()
}

/// On which side of its ring a centre has its group, as seen going round the ring.
fn side(d: &Doc, ring: &[usize], k: usize) -> Option<bool> {
    let n = ring.len();
    let (a, before, after) = (ring[k], ring[(k + n - 1) % n], ring[(k + 1) % n]);
    let group = d.neighbors(a).into_iter().find(|&x| x != before && x != after)?;
    let got = crate::cip::arrangement(d).get(&a).copied()?;
    Some(crate::cip::same_arrangement(&([before, after, group, crate::digraph::HYDROGEN], true), &got))
}

/// Draws the groups at places of a ring on the sides asked for, the first of them where it falls.
fn draw_sides(d: &mut Doc, ring: &[usize], places: &[(usize, bool)]) -> Option<()> {
    let mut first = None;
    for &(k, over) in places {
        let clean = d.clone();
        let done = [Stereo::Wedge, Stereo::Hash].into_iter().any(|mark| {
            let mut t = clean.clone();
            if !crate::iupac::wedge_at(&mut t, ring[k], mark) {
                return false;
            }
            let Some(now) = side(&t, ring, k) else { return false };
            let good = first.is_none_or(|f: bool| (now == f) != over);
            if good {
                first.get_or_insert(now);
                *d = t;
            }
            good
        });
        if !done {
            return None;
        }
    }
    // Every centre as asked, after the marks of the others were drawn.
    let f = side(d, ring, places[0].0)?;
    places[1..].iter().all(|&(k, over)| side(d, ring, k).is_some_and(|s| (s == f) != over)).then_some(())
}

/// "cis-" and "trans-" in a name with several rings, or said twice of one ring. A word inside
/// enclosing marks is that of the ring its group begins with; one at the start of a word of
/// the name is that of the ring that is left.
fn by_words(name: &str, words: &[bool], d: Doc, shown: &[char], reader: Reader) -> Option<Doc> {
    if !shown.is_empty() {
        return Some(d);
    }
    let Some(ps) = pairs(&d) else { return Some(d) };
    if ps.is_empty() {
        // "trans-cyclohexanol": nothing it could be about. (Not so sure where there are double
        // bonds, whose configuration the reader knows, or centres.)
        let none = !d.bonds.iter().any(|b| b.order == 2 || !matches!(b.stereo, Stereo::None)) && crate::iupac::every_configuration(&d, 64).is_some_and(|f| f.len() == 1);
        return (!none).then_some(d);
    }
    // (A double bond that can be cis or trans as well: the words may be about it.)
    if d.bonds.iter().any(|b| b.order == 2 && matches!(b.stereo, Stereo::Wavy)) {
        return Some(d);
    }
    let mut out = d.clone();
    if words.windows(2).all(|w| w[0] == w[1]) && words.len() >= ps.len() {
        for p in &ps {
            draw_sides(&mut out, &p.ring, &[(0, false), (p.second, words[0])])?;
        }
        return Some(relative(out));
    }
    let low = name.to_ascii_lowercase();
    let mut asked: Vec<Option<bool>> = vec![None; ps.len()];
    let mut outer = Vec::new();
    for (at, trans) in places_said(&low) {
        // (A group in marks, or a word of its own before that of an acid.)
        let word_end = low[at..].find(' ').map(|k| at + k).filter(|&e| (at == 0 || low.as_bytes()[at - 1] == b' ') && low[..e].ends_with("yl"));
        let end = match at.checked_sub(1).filter(|&k| matches!(low.as_bytes()[k], b'(' | b'[' | b'{')) {
            Some(open) => open + crate::readwords::level_end(&name[open..], 1),
            None => match word_end {
                Some(e) => e,
                None => {
                    outer.push(trans);
                    continue;
                }
            },
        };
        // The group's own ring: the compound cut behind it is the group with a halogen.
        let text = name.get(at..end)?.replace("trans-", "").replace("cis-", "");
        let group = reader(&format!("1-iodo-{}ane", text.strip_suffix("yl")?))?;
        let its: Vec<usize> = (0..ps.len()).filter(|&k| cut(&d, &ps[k]).iter().any(|c| crate::names::same_structure(c, &group))).collect();
        let [k] = its[..] else { return None };
        if asked[k].is_some_and(|w| w != trans) {
            return None;
        }
        asked[k] = Some(trans);
    }
    if let Some(w) = outer.first() {
        let free: Vec<usize> = (0..ps.len()).filter(|&k| asked[k].is_none()).collect();
        match free[..] {
            _ if outer.len() > 1 => return None,
            [k] => asked[k] = Some(*w),
            // ("cis-4-(trans-4-pentylcyclohexyl)benzonitrile" says two things of one ring.)
            [] if asked.iter().all(|x| *x == Some(*w)) => {}
            _ => return None,
        }
    }
    for (p, w) in ps.iter().zip(&asked) {
        if let Some(w) = w {
            draw_sides(&mut out, &p.ring, &[(0, false), (p.second, *w)])?;
        }
    }
    Some(relative(out))
}

/// The compound with one of the two groups of a ring replaced by iodine.
fn cut(d: &Doc, p: &Pair) -> Vec<Doc> {
    [0, p.second].into_iter().filter_map(|k| {
        let (n, a) = (p.ring.len(), p.ring[k]);
        let group = d.neighbors(a).into_iter().find(|&x| x != p.ring[(k + n - 1) % n] && x != p.ring[(k + 1) % n])?;
        let (mut gone, mut todo) = (std::collections::HashSet::from([group]), vec![group]);
        while let Some(x) = todo.pop() {
            for y in d.neighbors(x) {
                if y != a && gone.insert(y) {
                    todo.push(y);
                }
            }
        }
        if gone.iter().any(|x| p.ring.contains(x)) {
            return None;
        }
        gone.remove(&group);
        let mut out = d.clone();
        out.atoms[group] = crate::doc::Atom::new(d.atoms[group].pos, 53);
        out.remove_atoms(&gone);
        Some(out)
    }).collect()
}

/// The drawing with the words of a relative configuration where it is not its own mirror image.
fn relative(d: Doc) -> Doc {
    crate::relative::with_words(d, crate::relative::Kind::Relative, false, false)
}

/// "trans,trans-4′-propyl[1,1′-bi(cyclohexane)]-4-ol", "cis,cis-1,3,5-trimethylcyclohexane",
/// "all-cis-cyclohexane-1,3,5-tricarboxylic acid": a word for each ring, or for the groups of
/// one ring after the first.
pub(crate) fn words_in_front(name: &str, reader: Reader) -> Option<Doc> {
    let low = name.to_ascii_lowercase();
    if let Some(rest) = low.strip_prefix("meso-") {
        return meso(&name[name.len() - rest.len()..], reader);
    }
    let bare = low.strip_prefix('(').filter(|_| low.contains(")-")).unwrap_or(&low);
    let (words, rest) = if let Some(r) = bare.strip_prefix("all-cis-") {
        (Vec::new(), r)
    } else {
        let end = bare.find('-')?;
        let ws: Option<Vec<bool>> = bare[..end].trim_end_matches(')').split(',').map(|w| match w.trim() {
            "cis" | "c" => Some(false),
            "trans" | "t" => Some(true),
            _ => None,
        }).collect();
        (ws.filter(|w| w.len() > 1)?, &bare[end + 1..])
    };
    let rest = &name[name.len() - rest.len()..];
    let read = |n: &str| reader(n).or_else(|| crate::readmore::read(n, reader));
    let d = read(rest).filter(|d| d.fragments().len() == 1 && letters_of(d).is_empty())?;
    let mut out = crate::formats::expand_labels(&d);
    // "trans,trans-1,4-distyrylbenzene": a word for each double bond, with one hydrogen atom at
    // either end, so that trans is E.
    let open = crate::cip::descriptors(&out).bonds;
    if !open.is_empty() {
        let plain = open.keys().all(|&(a, b)| [a, b].iter().all(|&x| out.atoms[x].el == 6 && out.implicit_h(x) == 1));
        if !plain || open.len() != words.len() || words.windows(2).any(|w| w[0] != w[1]) {
            return None;
        }
        let want = if words[0] { 'E' } else { 'Z' };
        let all = crate::iupac::every_configuration(&out, 64)?;
        let fits: Vec<&Doc> = all.iter().filter(|f| letters_of(f).len() == words.len() && letters_of(f).iter().all(|c| *c == want)).collect();
        return only(&fits).cloned();
    }
    if !words.is_empty() {
        if let Some(ps) = pairs(&out).filter(|p| p.len() == words.len()) {
            if words.windows(2).any(|w| w[0] != w[1]) {
                return None;
            }
            for p in &ps {
                draw_sides(&mut out, &p.ring, &[(0, false), (p.second, words[0])])?;
            }
            return Some(relative(out));
        }
    }
    // One ring with three groups or more.
    let rings = crate::chem::sssr(&out);
    let mut on: Vec<&Vec<usize>> = rings.iter().filter(|r| centres_of(&out, r).len() > 1).collect();
    let ring = on.pop().filter(|_| on.is_empty())?.clone();
    let places = centres_of(&out, &ring);
    if places.len() < 3 || !words.is_empty() && places.len() != words.len() + 1 {
        return None;
    }
    let apart = words.iter().filter(|w| **w).count();
    if apart > 0 {
        // "cis,trans-1,3,5-…": which of them is on the other side is said only for like groups.
        let classes = crate::multiplic::atom_classes(&out);
        if apart != 1 || places.len() != 3 || !places.iter().all(|&k| classes[ring[k]] == classes[ring[places[0]]]) {
            return None;
        }
    }
    let sides: Vec<(usize, bool)> = places.iter().enumerate().map(|(i, &k)| (k, apart == 1 && i + 1 == places.len())).collect();
    draw_sides(&mut out, &ring, &sides)?;
    Some(relative(out))
}

/// "meso-2,3-dibromobutane": the one form with centres that is its own mirror image.
fn meso(rest: &str, reader: Reader) -> Option<Doc> {
    let d = reader(rest).or_else(|| crate::readmore::read(rest, reader)).filter(|d| d.fragments().len() == 1 && letters_of(d).is_empty())?;
    let d = crate::formats::expand_labels(&d);
    let name = |x: &Doc| crate::names::structure_names(x).0;
    let all = crate::iupac::every_configuration(&d, 64)?;
    let fits: Vec<&Doc> = all
        .iter()
        .filter(|f| {
            let l = letters_of(f);
            let mut turned = (*f).clone();
            for b in &mut turned.bonds {
                b.stereo = match b.stereo {
                    Stereo::Wedge => Stereo::Hash,
                    Stereo::Hash => Stereo::Wedge,
                    s => s,
                };
            }
            double_of(&l, 'R') > 0 && double_of(&l, 'R') == double_of(&l, 'S') && l.iter().all(|c| matches!(c, 'R' | 'S')) && name(f).is_some_and(|n| Some(n) == name(&turned))
        })
        .collect();
    only(&fits).cloned()
}
