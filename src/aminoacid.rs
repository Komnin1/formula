//! Amino acids: the retained names of the less common ones (P-103.1.1.2, Table 10.5) and the
//! descriptors D, L and DL (P-103.1.3).
//!
//! L is the configuration of the α-carbon atom that has its amino group, carboxy group and
//! side chain placed as in L-alanine. That is S, unless the side chain comes before the
//! carboxy group in the CIP order, as in cysteine: then it is R. DL is the racemate.
//! Isoleucine and threonine have a second centre; "allo" names the other arrangement of it,
//! and the names without D or L state the relative configuration of the two.

use crate::doc::Doc;
use crate::relative::Kind;
use std::cmp::Ordering;

/// Retained names of less common amino acids, and a few others in wide use. They are read,
/// and given as usual names in English.
pub const NAMES: &[(&str, &str)] = &[
    ("β-alanine", "NCCC(O)=O"),
    ("allysine", "NC(CCCC=O)C(O)=O"),
    ("citrulline", "NC(CCCNC(N)=O)C(O)=O"),
    ("cystathionine", "NC(CCSCC(N)C(O)=O)C(O)=O"),
    ("cysteic acid", "NC(CS(O)(=O)=O)C(O)=O"),
    ("cystine", "NC(CSSCC(N)C(O)=O)C(O)=O"),
    ("homocysteine", "NC(CCS)C(O)=O"),
    ("homoserine", "NC(CCO)C(O)=O"),
    ("homoserine lactone", "NC1CCOC1=O"),
    ("lanthionine", "NC(CSCC(N)C(O)=O)C(O)=O"),
    ("ornithine", "NCCCC(N)C(O)=O"),
    ("5-oxoproline", "OC(=O)C1CCC(=O)N1"),
    ("sarcosine", "CNCC(O)=O"),
    ("thyroxine", "NC(Cc1cc(I)c(Oc2cc(I)c(O)c(I)c2)c(I)c1)C(O)=O"),
    ("selenocysteine", "NC(C[SeH])C(O)=O"),
    ("4-hydroxyproline", "OC1CNC(C1)C(O)=O"),
    ("3-hydroxyproline", "OC1CCNC1C(O)=O"),
    // (The other tautomer of the ring: the same compound.)
    ("histidine", "NC(Cc1cnc[nH]1)C(O)=O"),
];

/// Other natural compounds whose usual name says the configuration with a letter.
pub const LETTERED: &[(&str, &str)] = &[
    ("l-ascorbic acid", "C([C@@H]([C@@H]1C(=C(C(=O)O1)O)O)O)O"),
    ("l-menthol", "C[C@@H]1CC[C@H]([C@@H](C1)O)C(C)C"),
    ("d-camphor", "CC1(C)[C@@H]2CC[C@@]1(C)C(=O)C2"),
    ("d-limonene", "CC1=CC[C@@H](CC1)C(C)=C"),
    ("d-biotin", "OC(=O)CCCC[C@@H]1SC[C@@H]2NC(=O)N[C@H]12"),
    ("l-carnitine", "C[N+](C)(C)C[C@H](O)CC(=O)[O-]"),
    ("d-pantothenic acid", "CC(C)(CO)[C@@H](O)C(=O)NCCC(O)=O"),
];

/// Names that are read only: other spellings, the "allo" names (given with D or L, never
/// alone for a drawing without configuration), and names that are no longer recommended.
pub const READ: &[(&str, &str)] = &[
    ("beta-alanine", "NCCC(O)=O"),
    ("alloisoleucine", "CCC(C)C(N)C(O)=O"),
    ("allothreonine", "CC(O)C(N)C(O)=O"),
    ("dopa", "NC(Cc1ccc(O)c(O)c1)C(O)=O"),
    ("pyroglutamic acid", "OC(=O)C1CCC(=O)N1"),
    ("hydroxyproline", "OC1CNC(C1)C(O)=O"),
    ("norvaline", "CCCC(N)C(O)=O"),
    ("norleucine", "CCCCC(N)C(O)=O"),
];

/// The usual names that take D and L.
const WITH_DL: &[&str] = &[
    "alanine",
    "arginine",
    "asparagine",
    "aspartic acid",
    "cysteine",
    "glutamine",
    "glutamic acid",
    "histidine",
    "isoleucine",
    "leucine",
    "lysine",
    "methionine",
    "phenylalanine",
    "proline",
    "serine",
    "threonine",
    "tryptophan",
    "tyrosine",
    "valine",
    "allysine",
    "citrulline",
    "cystathionine",
    "cysteic acid",
    "cystine",
    "homocysteine",
    "homoserine",
    "homoserine lactone",
    "lanthionine",
    "ornithine",
    "5-oxoproline",
    "thyroxine",
    "selenocysteine",
];

/// The α-carbon atoms of a structure, each with its nitrogen, the carbon of its carboxy group
/// (or of the ester, amide or salt made from it) and the first carbon of its side chain: a
/// carbon with one hydrogen and these three.
pub fn alpha_centres(d: &Doc) -> Vec<[usize; 4]> {
    let carboxy = |x: usize| {
        d.atoms[x].el == 6
            && d.bonds.iter().any(|b| b.order == 2 && ((b.a == x && d.atoms[b.b].el == 8) || (b.b == x && d.atoms[b.a].el == 8)))
            && d.bonds.iter().any(|b| b.order == 1 && ((b.a == x && matches!(d.atoms[b.b].el, 7 | 8 | 16 | 9 | 17 | 35)) || (b.b == x && matches!(d.atoms[b.a].el, 7 | 8 | 16 | 9 | 17 | 35))))
    };
    let mut out = Vec::new();
    for c in 0..d.atoms.len() {
        if d.atoms[c].el != 6 || d.atoms[c].label.is_some() || d.implicit_h(c) != 1 {
            continue;
        }
        let nb = d.neighbors(c);
        if nb.len() != 3 || d.bond_order_sum(c) != 3 {
            continue;
        }
        let n: Vec<usize> = nb.iter().copied().filter(|&x| d.atoms[x].el == 7).collect();
        let acid: Vec<usize> = nb.iter().copied().filter(|&x| carboxy(x)).collect();
        let side: Vec<usize> = nb.iter().copied().filter(|&x| d.atoms[x].el == 6 && !acid.contains(&x)).collect();
        if let ([n], [a], [s]) = (&n[..], &acid[..], &side[..]) {
            out.push([c, *n, *a, *s]);
        }
    }
    out
}

/// The CIP letter of the L configuration at an α-carbon atom.
fn l_letter(d: &Doc, c: [usize; 4]) -> Option<char> {
    match crate::cip::branch_order(d, c[0], c[2], c[3]) {
        Ordering::Greater => Some('S'),
        Ordering::Less => Some('R'),
        Ordering::Equal => None,
    }
}

fn flip(l: char) -> char {
    if l == 'R' {
        'S'
    } else {
        'R'
    }
}

/// The letter of the second centre in the L form of isoleucine, threonine and their "allo"
/// forms (P-103.1.3.2.2), for a name that has one of them.
fn beta_of(low: &str) -> Option<char> {
    if low.contains("alloisoleuc") {
        Some('R')
    } else if low.contains("isoleuc") {
        Some('S')
    } else if low.contains("allothreon") {
        Some('S')
    } else if low.contains("threon") {
        Some('R')
    } else {
        None
    }
}

const HYPHENS: [char; 6] = ['-', '\u{2010}', '\u{2011}', '\u{2012}', '\u{2013}', '\u{2212}'];

/// A descriptor D, L or DL at the start of `cs`, with its hyphen: how many characters it
/// takes, and 'D', 'L' or 'B' for both. Small capitals are the form the recommendations
/// print; they reach a text as capitals or, as often, as small letters, so "l-" before an
/// amino acid's name is read as L. (In texts from before 1950 "l-" and "d-" were signs of
/// rotation; those are not told apart.)
fn marker_len(cs: &[char]) -> Option<(usize, char)> {
    let letter = |c: char| match c {
        'L' | '\u{29f}' | 'l' => Some('L'),
        'D' | '\u{1d05}' | 'd' => Some('D'),
        _ => None,
    };
    let (open, mut k) = if cs.first() == Some(&'(') { (true, 1) } else { (false, 0) };
    let mut m = letter(*cs.get(k)?)?;
    k += 1;
    if m == 'D' {
        let j = if cs.get(k) == Some(&',') { k + 1 } else { k };
        if cs.get(j).and_then(|&c| letter(c)) == Some('L') {
            m = 'B';
            k = j + 1;
        }
    }
    if open {
        if cs.get(k) != Some(&')') {
            return None;
        }
        k += 1;
    }
    // A sign of rotation written with it: "L(+)-".
    if cs.get(k) == Some(&'(') && cs.get(k + 1).is_some_and(|c| matches!(c, '+' | '-' | '\u{2212}')) && cs.get(k + 2) == Some(&')') {
        k += 3;
    }
    if !cs.get(k).is_some_and(|c| HYPHENS.contains(c)) {
        return None;
    }
    Some((k + 1, m))
}

fn marker_at(cs: &[char]) -> Option<(usize, char)> {
    let (k, m) = marker_len(cs)?;
    let next = *cs.get(k)?;
    (!next.is_whitespace() && !HYPHENS.contains(&next)).then_some((k, m))
}

/// The descriptors D, L and DL of a name, and the name without them: "N-acetyl-L-alanine"
/// gives "N-acetylalanine" and L.
fn markers(name: &str) -> Option<(String, Vec<char>)> {
    let cs: Vec<char> = name.chars().collect();
    let mut out = String::new();
    let mut marks = Vec::new();
    let mut i = 0;
    while i < cs.len() {
        let boundary = i == 0 || HYPHENS.contains(&cs[i - 1]) || matches!(cs[i - 1], ' ' | '(' | '[' | '{');
        if boundary {
            if let Some((len, m)) = marker_at(&cs[i..]) {
                // The hyphen that joined a prefix to the descriptor goes with it. (It stays
                // after a prefix with a Greek letter: "β-phenyl-L-alanine" is not
                // "β-phenylalanine", the isomer of phenylalanine.)
                let greek = {
                    let w: Vec<char> = out.chars().collect();
                    let end = w.len().saturating_sub(1);
                    let start = w[..end].iter().rposition(|c| HYPHENS.contains(c)).unwrap_or(0);
                    start >= 1 && ('\u{3b1}'..='\u{3c9}').contains(&w[start - 1]) && (start == 1 || HYPHENS.contains(&w[start - 2]) || w[start - 2] == ',')
                };
                if !greek && out.chars().last().is_some_and(|c| HYPHENS.contains(&c)) && out.chars().rev().nth(1).is_some_and(|c| c.is_lowercase() || matches!(c, ')' | ']' | '}')) {
                    out.pop();
                }
                marks.push(m);
                i += len;
                continue;
            }
        }
        out.push(cs[i]);
        i += 1;
    }
    (!marks.is_empty()).then_some((out, marks))
}

/// Whether a name has a descriptor D, L or DL.
pub fn marked(name: &str) -> bool {
    markers(name.trim()).is_some()
}

/// The drawing with its α-carbon atoms in the L or the D configuration, and the second
/// centre of an isoleucine or a threonine. `pair`: the name's "cis" or "trans" was drawn as
/// one of two mirror images, which D or L now tells apart.
fn configured(mut d: Doc, cs: &[([usize; 4], bool)], beta: Option<char>, pair: bool) -> Option<Doc> {
    let want_of = |d: &Doc, c: [usize; 4], d_form: bool| l_letter(d, c).map(|l| if d_form { flip(l) } else { l });
    for (k, (c, d_form)) in cs.iter().enumerate() {
        let want = want_of(&d, *c, *d_form)?;
        match crate::iupac::centre_letter(&d, c[0]) {
            Some(x) if x == want => {}
            Some(_) if pair && k == 0 => d = crate::relative::mirror(&d),
            Some(_) => return None,
            None if pair => return None,
            None => d = crate::iupac::centre_drawn(&d, c[0], want)?,
        }
        if crate::iupac::centre_letter(&d, c[0]) != Some(want) {
            return None;
        }
    }
    if let (Some(b), [(c, d_form)]) = (beta, cs) {
        let want = if *d_form { flip(b) } else { b };
        if crate::iupac::centre_letter(&d, c[3]) != Some(want) {
            d = crate::iupac::centre_drawn(&d, c[3], want)?;
        }
    }
    // (A wedge drawn at one centre must not have turned another.)
    cs.iter().all(|(c, f)| crate::iupac::centre_letter(&d, c[0]) == want_of(&d, *c, *f)).then_some(d)
}

/// The drawing of a name with D, L or DL before an amino acid's name, with its configuration:
/// "L-alanine", "N-acetyl-D-alanine", "L-alloisoleucine", "DL-leucine" (one enantiomer, the
/// L form, with the words "and enantiomer"). The names "isoleucine", "threonine" and their
/// "allo" forms alone state a relative configuration: the L form with "or enantiomer".
/// `read` reads a name as it is written, and says whether a "cis" or "trans" in it was drawn
/// as one of two mirror images. None where the name has no such descriptor, or the structure
/// it names does not have as many α-carbon atoms as descriptors.
pub fn read(name: &str, read: &dyn Fn(&str, bool) -> (Option<Doc>, bool)) -> Option<Doc> {
    // "L-hydroxyproline" is the natural one, trans-4-hydroxy-L-proline; "D-" its mirror image.
    let natural = ["L-hydroxyprolin", "l-hydroxyprolin", "D-hydroxyprolin", "d-hydroxyprolin"].iter().find_map(|w| {
        let rest = name.trim().strip_prefix(w)?;
        Some(if w.starts_with(['L', 'l']) { format!("(4R)-4-hydroxy-L-prolin{rest}") } else { format!("(4S)-4-hydroxy-D-prolin{rest}") })
    });
    let name = natural.as_deref().unwrap_or(name);
    let t = name.trim();
    // A sign of rotation before the descriptor adds nothing: "(+)-L-alanine".
    let t = ["(+)-", "(-)-", "(\u{2212})-"].iter().find_map(|p| t.strip_prefix(p)).filter(|r| marker_at(&r.chars().collect::<Vec<_>>()).is_some()).unwrap_or(t);
    let low = t.to_lowercase();
    if matches!(low.as_str(), "isoleucine" | "alloisoleucine" | "threonine" | "allothreonine") {
        let d = read(&low, false).0?;
        let [c] = alpha_centres(&d)[..] else { return None };
        let d = configured(d, &[(c, false)], beta_of(&low), false)?;
        return Some(crate::relative::with_words(d, Kind::Relative, true, false));
    }
    // "meso-cystine": one half L, the other D.
    if let Some(rest) = low.strip_prefix("meso-").filter(|r| matches!(*r, "cystine" | "lanthionine")) {
        let d = read(rest, false).0?;
        let [a, b] = alpha_centres(&d)[..] else { return None };
        return configured(d, &[(a, false), (b, true)], None, false);
    }
    // A name built on an amino acid's name, each D or L at its own residue.
    if markers(t).is_some() {
        for c in candidates(t) {
            let Some(mut d) = read(&c.text, true).0 else { continue };
            if let Some(m) = c.loose {
                let [a] = alpha_centres(&d)[..] else { continue };
                let Some(x) = configured(d, &[(a, m == 'D')], None, false) else { continue };
                d = x;
            }
            return Some(if c.racemic { crate::relative::with_words(d, Kind::Racemic, true, true) } else { d });
        }
    }
    // ("levodopa" is L-dopa.)
    let (plain, marks) = if low == "levodopa" { ("dopa".to_string(), vec!['L']) } else { markers(t)? };
    let m = marks[0];
    if marks.iter().any(|&x| x != m) || (m == 'B' && marks.len() > 1) {
        return None;
    }
    let mut plain = plain;
    for h in HYPHENS {
        plain = plain.replace(&format!("allo{h}"), "allo");
    }
    let (d, pair) = read(&plain, true);
    let d = d?;
    let cs = alpha_centres(&d);
    // A group in place of the hydrogen atom of C-2: "α-methyl-L-valine".
    if cs.is_empty() && marks.len() == 1 {
        let x = quaternary(&d, &plain, m == 'D', read)?;
        return Some(if m == 'B' { crate::relative::with_words(x, Kind::Racemic, true, true) } else { x });
    }
    let plain_low = plain.to_lowercase();
    // (One descriptor for the two alike halves of cystine.)
    let halves = ["cystin", "lanthionin", "cystathionin"].iter().any(|s| plain_low.contains(s));
    if cs.is_empty() || !(cs.len() == marks.len() || (marks.len() == 1 && cs.len() == 2 && halves)) {
        return None;
    }
    let cs: Vec<([usize; 4], bool)> = cs.into_iter().map(|c| (c, m == 'D')).collect();
    let d = configured(d, &cs, beta_of(&plain_low), pair)?;
    Some(if m == 'B' { crate::relative::with_words(d, Kind::Racemic, true, true) } else { d })
}

/// What the branch of `c` that starts at `y` is made of: the element, the number of bonded
/// atoms and of hydrogen atoms of each of its atoms.
fn branch(d: &Doc, c: usize, y: usize) -> Vec<(u8, usize, i32)> {
    let mut seen = vec![c, y];
    let mut k = 1;
    while k < seen.len() {
        for x in d.neighbors(seen[k]) {
            if !seen.contains(&x) {
                seen.push(x);
            }
        }
        k += 1;
    }
    let mut out: Vec<(u8, usize, i32)> = seen[1..].iter().map(|&x| (d.atoms[x].el, d.neighbors(x).len(), d.implicit_h(x))).collect();
    out.sort();
    out
}

/// An amino acid with a group in place of the hydrogen atom of C-2, drawn as its L or D form:
/// the amino group, the carboxy group and the side chain are placed as in the amino acid
/// itself, the group where the hydrogen atom was ("α-methyl-L-valine"). `plain` is the name
/// without its descriptor.
fn quaternary(d: &Doc, plain: &str, d_form: bool, read: &dyn Fn(&str, bool) -> (Option<Doc>, bool)) -> Option<Doc> {
    // The side chain is the branch that the name without the groups on C-2 has.
    let base = candidates(plain).into_iter().find_map(|c| c.base)?;
    let b = read(&base, false).0?;
    let [bc] = alpha_centres(&b)[..] else { return None };
    let side = branch(&b, bc[0], bc[3]);
    let carboxy = |x: usize| {
        d.atoms[x].el == 6
            && d.bonds.iter().any(|b| b.order == 2 && ((b.a == x && d.atoms[b.b].el == 8) || (b.b == x && d.atoms[b.a].el == 8)))
            && d.bonds.iter().any(|b| b.order == 1 && ((b.a == x && matches!(d.atoms[b.b].el, 7 | 8 | 16)) || (b.b == x && matches!(d.atoms[b.a].el, 7 | 8 | 16))))
    };
    let mut found = None;
    for c in 0..d.atoms.len() {
        if d.atoms[c].el != 6 || d.atoms[c].label.is_some() || d.implicit_h(c) != 0 {
            continue;
        }
        let nb = d.neighbors(c);
        if nb.len() != 4 || d.bond_order_sum(c) != 4 {
            continue;
        }
        let n: Vec<usize> = nb.iter().copied().filter(|&x| d.atoms[x].el == 7).collect();
        let acid: Vec<usize> = nb.iter().copied().filter(|&x| carboxy(x)).collect();
        let others: Vec<usize> = nb.iter().copied().filter(|x| !n.contains(x) && !acid.contains(x)).collect();
        if let ([n], [a], [y, z]) = (&n[..], &acid[..], &others[..]) {
            if found.is_some() {
                return None;
            }
            found = Some((c, *n, *a, *y, *z));
        }
    }
    let (c, n, a, y, z) = found?;
    let (r, x) = match (branch(d, c, y) == side, branch(d, c, z) == side) {
        (true, false) => (y, z),
        (false, true) => (z, y),
        _ => return None,
    };
    // In the L form the amino group, the carboxy group and the side chain turn anticlockwise
    // seen with the fourth group behind. That is S where they rank in this order and the
    // fourth group last; each pair that ranks the other way round turns the letter.
    let order = [n, a, r, x];
    let mut turns = 0;
    for i in 0..4 {
        for j in i + 1..4 {
            match crate::cip::branch_order(d, c, order[i], order[j]) {
                Ordering::Less => turns += 1,
                Ordering::Equal => return None,
                Ordering::Greater => {}
            }
        }
    }
    let l = if turns % 2 == 0 { 'S' } else { 'R' };
    let want = if d_form { flip(l) } else { l };
    let out = crate::iupac::centre_drawn(d, c, want)?;
    (crate::iupac::centre_letter(&out, c) == Some(want)).then_some(out)
}

/// The usual name of a structure that is an amino acid, with D or L where its configuration
/// is drawn: "alanine" for a drawing without it, "L-alanine", "D-alanine"; "L-isoleucine" or
/// "L-alloisoleucine" by the second centre; "meso-cystine". None where the name does not fit
/// what is drawn ("levodopa" for the D form).
pub fn usual(d: &Doc, trivial: String) -> Option<String> {
    let ds = crate::cip::descriptors(d);
    let drawn = |a: usize| ds.centres.get(&a).copied().filter(|c| matches!(c, 'R' | 'S'));
    let form = |c: &[usize; 4]| Some(drawn(c[0])? == l_letter(d, *c)?);
    let cs = alpha_centres(d);
    let dl = |l: bool| if l { "L" } else { "D" };
    // "levodopa" is the L form of dopa only.
    if trivial == "levodopa" {
        return Some(match cs.as_slice() {
            [c] => match form(c) {
                Some(true) => trivial,
                Some(false) => "D-dopa".to_string(),
                None => "dopa".to_string(),
            },
            _ => trivial,
        });
    }
    // "(4R)-4-hydroxy-L-proline": D or L for the α-carbon atom, R or S for the other centre
    // (P-103.1.3.2.1).
    if let Some(loc) = ["3", "4"].into_iter().find(|l| trivial == format!("{l}-hydroxyproline")) {
        let [c] = cs.as_slice() else { return Some(trivial) };
        let Some(l) = form(c) else { return Some(trivial) };
        let mut other: Vec<char> = ds.centres.iter().filter(|(a, x)| **a != c[0] && matches!(**x, 'R' | 'S')).map(|(_, x)| *x).collect();
        return Some(match (other.pop(), other.is_empty()) {
            (None, _) => format!("{loc}-hydroxy-{}-proline", dl(l)),
            (Some(x), true) => format!("({loc}{x})-{loc}-hydroxy-{}-proline", dl(l)),
            _ => trivial,
        });
    }
    if !WITH_DL.contains(&trivial.as_str()) {
        return Some(trivial);
    }
    Some(match cs.as_slice() {
        [c] => {
            let Some(l) = form(c) else { return Some(trivial) };
            let family = match trivial.as_str() {
                "isoleucine" => Some(('S', "alloisoleucine")),
                "threonine" => Some(('R', "allothreonine")),
                _ => None,
            };
            match family {
                None => format!("{}-{trivial}", dl(l)),
                Some((beta, allo)) => {
                    // (Half a configuration is none: the name of the constitution stays.)
                    let Some(b) = drawn(c[3]) else { return Some(trivial) };
                    let own = if l { beta } else { flip(beta) };
                    format!("{}-{}", dl(l), if b == own { trivial.as_str() } else { allo })
                }
            }
        }
        [a, b] => match (form(a), form(b)) {
            (Some(x), Some(y)) if x == y => format!("{}-{trivial}", dl(x)),
            (Some(_), Some(_)) if matches!(trivial.as_str(), "cystine" | "lanthionine") => format!("meso-{trivial}"),
            _ => trivial,
        },
        _ => trivial,
    })
}

/// The usual name of an amino acid drawn with the words "and enantiomer" or "or enantiomer",
/// from the usual name of the enantiomer drawn: "DL-alanine" for the racemate (preferred to
/// "rac", P-103.1.3.1); "isoleucine" for the relative configuration of its two centres.
pub fn usual_with_words(trivial: &str, kind: Kind) -> Option<String> {
    let base = if trivial == "levodopa" { "dopa" } else { trivial.strip_prefix("L-").or_else(|| trivial.strip_prefix("D-"))? };
    match kind {
        Kind::Racemic => Some(format!("DL-{base}")),
        Kind::Relative => matches!(base, "isoleucine" | "alloisoleucine" | "threonine" | "allothreonine").then(|| base.to_string()),
    }
}

// Names of derivatives (P-103.2): esters and salts ("methyl L-alaninate", "L-alanine methyl
// ester"), amides ("glycinamide"), acyl groups ("L-alanyl-L-proline"), and groups on the
// nitrogen, oxygen and sulfur atoms ("N-acetyl-L-leucine", "O-benzyl-L-serine"). A group cited
// without a letter locant is on the nitrogen atom, as other programs write such names. The
// name is rewritten as a systematic one, which is then read as any other.

/// An amino acid as the parent of such names.
struct Parent {
    /// Its name without the ending: "alanin" of alanine, alaninate and alaninamide.
    stem: &'static str,
    /// The ending of the acid's own name.
    acid: &'static str,
    /// The name of its acyl group; empty where none is read.
    acyl: &'static str,
    /// The systematic name of the acid, with a place for each group that can carry another.
    form: &'static str,
    /// The CIP letter of the L form at C-2 ('-' where that is no centre), and at C-3.
    l: char,
    beta: char,
}

const fn parent(stem: &'static str, acid: &'static str, acyl: &'static str, form: &'static str, l: char, beta: char) -> Parent {
    Parent { stem, acid, acyl, form, l, beta }
}

const PARENTS: &[Parent] = &[
    parent("homophenylalanin", "e", "homophenylalanyl", "2-{N}-4-({R}phenyl)butanoic acid", 'S', ' '),
    parent("phenylalanin", "e", "phenylalanyl", "2-{N}-3-({R}phenyl)propanoic acid", 'S', ' '),
    parent("β-alanin", "e", "β-alanyl", "3-{N}propanoic acid", '-', ' '),
    parent("beta-alanin", "e", "beta-alanyl", "3-{N}propanoic acid", '-', ' '),
    parent("alanin", "e", "alanyl", "2-{N}propanoic acid", 'S', ' '),
    parent("phenylglycin", "e", "phenylglycyl", "2-{N}-2-({R}phenyl)acetic acid", 'S', ' '),
    parent("glycin", "e", "glycyl", "2-{N}acetic acid", '-', ' '),
    parent("norvalin", "e", "norvalyl", "2-{N}pentanoic acid", 'S', ' '),
    parent("valin", "e", "valyl", "2-{N}-3-methylbutanoic acid", 'S', ' '),
    parent("alloisoleucin", "e", "alloisoleucyl", "2-{N}-3-methylpentanoic acid", 'S', 'R'),
    parent("isoleucin", "e", "isoleucyl", "2-{N}-3-methylpentanoic acid", 'S', 'S'),
    parent("norleucin", "e", "norleucyl", "2-{N}hexanoic acid", 'S', ' '),
    parent("tert-leucin", "e", "tert-leucyl", "2-{N}-3,3-dimethylbutanoic acid", 'S', ' '),
    parent("leucin", "e", "leucyl", "2-{N}-4-methylpentanoic acid", 'S', ' '),
    parent("homoserin", "e", "homoseryl", "2-{N}-4-{O}butanoic acid", 'S', ' '),
    parent("serin", "e", "seryl", "2-{N}-3-{O}propanoic acid", 'S', ' '),
    parent("allothreonin", "e", "allothreonyl", "2-{N}-3-{O}butanoic acid", 'S', 'S'),
    parent("threonin", "e", "threonyl", "2-{N}-3-{O}butanoic acid", 'S', 'R'),
    parent("homocystein", "e", "homocysteinyl", "2-{N}-4-{S}butanoic acid", 'S', ' '),
    parent("selenocystein", "e", "selenocysteinyl", "2-{N}-3-selanylpropanoic acid", 'R', ' '),
    parent("cystein", "e", "cysteinyl", "2-{N}-3-{S}propanoic acid", 'R', ' '),
    parent("penicillamin", "e", "", "2-{N}-3-methyl-3-{S}butanoic acid", 'R', ' '),
    parent("methionin", "e", "methionyl", "2-{N}-4-(methylsulfanyl)butanoic acid", 'S', ' '),
    parent("tyrosin", "e", "tyrosyl", "2-{N}-3-({R}4-{O}phenyl)propanoic acid", 'S', ' '),
    parent("tryptophan", "", "tryptophyl", "2-{N}-3-({R}1H-indol-3-yl)propanoic acid", 'S', ' '),
    parent("prolin", "e", "prolyl", "{P}pyrrolidine-2-carboxylic acid", 'S', ' '),
    parent("histidin", "e", "histidyl", "2-{N}-3-({R}1H-imidazol-4-yl)propanoic acid", 'S', ' '),
    parent("lysin", "e", "lysyl", "2-{N}-6-{M}hexanoic acid", 'S', ' '),
    parent("ornithin", "e", "ornithyl", "2-{N}-5-{M}pentanoic acid", 'S', ' '),
    parent("arginin", "e", "arginyl", "2-{N}-5-{W}pentanoic acid", 'S', ' '),
    parent("citrullin", "e", "citrullyl", "2-{N}-5-(carbamoylamino)pentanoic acid", 'S', ' '),
    parent("asparagin", "e", "asparaginyl", "2-{N}-4-{M}-4-oxobutanoic acid", 'S', ' '),
    parent("glutamin", "e", "glutaminyl", "2-{N}-5-{M}-5-oxopentanoic acid", 'S', ' '),
    parent("pyroglutam", "ic acid", "pyroglutamyl", "5-oxopyrrolidine-2-carboxylic acid", 'S', ' '),
    parent("aspart", "ic acid", "aspartyl", "2-{N}butanedioic acid", 'S', ' '),
    parent("glutam", "ic acid", "glutamyl", "2-{N}pentanedioic acid", 'S', ' '),
];

#[derive(Clone, Copy, PartialEq)]
enum Ending {
    Acid,
    Ate,
    Amide,
    Acyl,
}

/// How a name of this kind ends: "alanine", "alaninate", "alaninamide", "alanyl".
fn tail_of(p: &Parent, e: Ending) -> Option<String> {
    match e {
        Ending::Acid => Some(format!("{}{}", p.stem, p.acid)),
        Ending::Ate => Some(format!("{}ate", p.stem)),
        Ending::Amide => (p.acid != "ic acid").then(|| format!("{}amide", p.stem)),
        Ending::Acyl => (!p.acyl.is_empty()).then(|| p.acyl.to_string()),
    }
}

/// The systematic name of the acid with the ending of its ester or salt, amide or acyl group.
fn with_ending(form: &str, e: Ending) -> Option<String> {
    let k = e as usize;
    if let Some(start) = form.strip_suffix("dioic acid") {
        return match e {
            Ending::Acid => Some(form.to_string()),
            Ending::Ate => Some(format!("{start}dioate")),
            _ => None,
        };
    }
    const ENDS: [(&str, [&str; 4]); 3] = [
        ("acetic acid", ["acetic acid", "acetate", "acetamide", "acetyl"]),
        ("carboxylic acid", ["carboxylic acid", "carboxylate", "carboxamide", "carbonyl"]),
        ("oic acid", ["oic acid", "oate", "amide", "oyl"]),
    ];
    ENDS.iter().find_map(|(a, to)| form.strip_suffix(a).map(|start| format!("{start}{}", to[k])))
}

/// The acyl group's name a text ends with, the longest: its amino acid and the name's length.
fn acyl_at_end(lowered: &str) -> Option<(&'static Parent, usize)> {
    PARENTS.iter().filter(|p| !p.acyl.is_empty() && lowered.ends_with(p.acyl)).max_by_key(|p| p.acyl.len()).map(|p| (p, p.acyl.len()))
}

/// The letters before a group that say which atom it is on: N for the nitrogen atom at C-2,
/// M for the other amino group of lysine or ornithine, O and S for the side chain.
const LABELS: &[(&str, char)] = &[
    ("N,N-", 'N'),
    ("N2-", 'N'),
    ("N\u{b2}-", 'N'),
    ("N\u{3b1}-", 'N'),
    ("N6-", 'M'),
    ("N\u{2076}-", 'M'),
    ("N\u{3b5}-", 'M'),
    ("N5-", 'M'),
    ("N\u{2075}-", 'M'),
    ("N\u{3b4}-", 'M'),
    ("N4-", 'M'),
    ("N\u{2074}-", 'M'),
    ("N\u{3b3}-", 'M'),
    ("N-", 'N'),
    ("O-", 'O'),
    ("S-", 'S'),
];

/// The locants of such a name, without their hyphen: the letters of the nitrogen, oxygen and
/// sulfur atoms (P-103.2.1) with the place each stands for. 'W' is the nitrogen atom at the
/// end of arginine, 'T' and 'Q' the ring nitrogen atoms of histidine far from the side chain
/// and near it, 'J' the ring nitrogen atom of tryptophan.
const PLACES: &[(&str, char)] = &[
    ("N\u{3b1}", 'N'),
    ("Nalpha", 'N'),
    ("N2", 'N'),
    ("N\u{b2}", 'N'),
    ("N\u{3b5}", 'M'),
    ("Nepsilon", 'M'),
    ("N6", 'M'),
    ("N\u{2076}", 'M'),
    ("N\u{3b4}", 'M'),
    ("Ndelta", 'M'),
    ("N5", 'M'),
    ("N\u{2075}", 'M'),
    ("N\u{3b3}", 'M'),
    ("Ngamma", 'M'),
    ("N4", 'M'),
    ("N\u{2074}", 'M'),
    ("N\u{3c9}", 'W'),
    ("Nomega", 'W'),
    ("NG", 'W'),
    ("N\u{3c4}", 'T'),
    ("N\u{3c0}", 'Q'),
    ("Nin", 'J'),
    ("N1", 'J'),
    ("N\u{b9}", 'J'),
    ("N", 'N'),
    ("O", 'O'),
    ("S", 'S'),
];

/// The Greek letters of the chain's carbon atoms, C-2 being α (P-103.1.2).
const GREEK: &[(&str, &str)] = &[("\u{3b1}", "2"), ("alpha", "2"), ("\u{3b2}", "3"), ("beta", "3"), ("\u{3b3}", "4"), ("gamma", "4"), ("\u{3b4}", "5"), ("delta", "5"), ("\u{3b5}", "6"), ("epsilon", "6")];

/// The locants at the start of `s`, up to their hyphen: how much of `s` they take, and for
/// each its place, the number of its carbon atom ('C' places), and whether that was written
/// as a Greek letter.
fn places_at(s: &str) -> Option<(usize, Vec<(char, String, bool)>)> {
    let mut out = Vec::new();
    let mut k = 0;
    loop {
        let rest = &s[k..];
        let (len, item) = if let Some((t, slot)) = PLACES.iter().find(|(t, _)| rest.strip_prefix(t).is_some_and(|r| r.starts_with([',', '-']))) {
            (t.len(), (*slot, String::new(), false))
        } else if let Some((g, n)) = GREEK.iter().find(|(g, _)| rest.strip_prefix(g).is_some_and(|r| r.starts_with([',', '-']))) {
            (g.len(), ('C', n.to_string(), true))
        } else {
            let d = rest.chars().take_while(|c| c.is_ascii_digit()).count();
            if d == 0 {
                return None;
            }
            (d, ('C', rest[..d].to_string(), false))
        };
        out.push(item);
        k += len;
        match s[k..].chars().next() {
            Some(',') => k += 1,
            Some('-') => {
                k += 1;
                break;
            }
            _ => return None,
        }
    }
    (!s[k..].is_empty() && !s[k..].starts_with('-')).then_some((k, out))
}

/// A group cited before an amino acid's name, with the place it is on: a letter as in
/// `PLACES`, 'C' for carbon atoms (`at` their locants, `greek` as they were written), 'U'
/// where no locant is given.
struct Item {
    slot: char,
    at: String,
    greek: bool,
    text: String,
}

/// The groups before an amino acid's name, with numbers and Greek letters read as places on
/// the amino acid: "3,5-diiodo", "β-hydroxy", "Nα,Nτ-dimethyl", "N-acetyl-4-chloro".
fn items(head: &str) -> Option<Vec<Item>> {
    let mut out = Vec::new();
    let mut rest = head;
    while !rest.is_empty() {
        if let Some((a, _)) = SHORT.iter().find(|(a, _)| rest.strip_prefix(a).is_some_and(|r| r.starts_with('-'))) {
            out.push(Item { slot: 'N', at: String::new(), greek: false, text: a.to_string() });
            rest = &rest[a.len() + 1..];
            continue;
        }
        let (places, after) = match places_at(rest) {
            Some((len, ps)) => (ps, &rest[len..]),
            None => (vec![('U', String::new(), false)], rest),
        };
        // The group runs to the next locant that is not inside enclosing marks.
        let mut depth = 0i32;
        let mut end = after.len();
        for (i, c) in after.char_indices() {
            match c {
                '(' | '[' | '{' => depth += 1,
                ')' | ']' | '}' => depth -= 1,
                '-' if depth == 0 && i > 0 && places_at(&after[i + 1..]).is_some() => {
                    end = i;
                    break;
                }
                _ => {}
            }
        }
        let g = after[..end].trim_end_matches('-');
        if g.is_empty() {
            return None;
        }
        rest = after[end..].strip_prefix('-').unwrap_or("");
        // Carbon atoms cited together keep their group as it is written: "3,5-diiodo".
        if places.iter().all(|x| x.0 == 'C' && x.2 == places[0].2) {
            let at: Vec<&str> = places.iter().map(|x| x.1.as_str()).collect();
            out.push(Item { slot: 'C', at: at.join(","), greek: places[0].2, text: g.to_string() });
            continue;
        }
        // Other places share one group, cited with its multiplying prefix: "N,N-dimethyl",
        // "Nα,Nτ-dimethyl", "N,O-bis(trimethylsilyl)".
        let one = match places.len() {
            1 => g.to_string(),
            n @ 2..=4 => {
                let (simple, complex) = [("di", "bis"), ("tri", "tris"), ("tetra", "tetrakis")][n - 2];
                match g.strip_prefix(complex).filter(|r| r.starts_with(['(', '['])) {
                    Some(r) => r.to_string(),
                    None => g.strip_prefix(simple)?.trim_start_matches('-').to_string(),
                }
            }
            _ => return None,
        };
        if one.is_empty() {
            return None;
        }
        for (slot, at, greek) in places {
            out.push(Item { slot, at, greek, text: one.clone() });
        }
    }
    Some(out)
}

/// The Greek letter before the name of the acyl group of aspartic or glutamic acid, and what
/// stands before it: "α" for the carboxy group next to the amino group, "β" (aspartic) or "γ"
/// (glutamic) for the other (P-103.2.5).
fn acyl_place(head: &str, stem: &str) -> Option<(String, bool)> {
    let far: &[&str] = if stem == "aspart" { &["\u{3b2}", "beta"] } else { &["\u{3b3}", "gamma"] };
    let h = head.strip_suffix('-').unwrap_or(head);
    let cut = |l: &str| h.strip_suffix(l).filter(|r| r.is_empty() || r.ends_with('-')).map(str::to_string);
    if let Some(r) = far.iter().find_map(|l| cut(l)) {
        return Some((r, true));
    }
    ["\u{3b1}", "alpha"].iter().find_map(|l| cut(l)).map(|r| (r, false))
}

/// A Greek letter alone before an amino acid's name, and what stands before it: the place of
/// the amino group. "α" is the name itself ("L-α-alanine"); "β" (true) is the isomer with the
/// amino group on C-3, as in β-alanine ("β-leucine").
fn bare_greek(head: &str) -> Option<(String, bool)> {
    let h = head.strip_suffix('-')?;
    let cut = |l: &str| h.strip_suffix(l).filter(|r| r.is_empty() || r.ends_with('-')).map(str::to_string);
    if let Some(r) = ["\u{3b2}", "beta"].iter().find_map(|l| cut(l)) {
        return Some((r, true));
    }
    ["\u{3b1}", "alpha"].iter().find_map(|l| cut(l)).map(|r| (r, false))
}

/// The amino acids that have a known isomer with the amino group on C-3.
const BETA_FORMS: &[&str] = &["valin", "leucin", "isoleucin", "norvalin", "norleucin", "lysin", "phenylalanin", "tyrosin", "tryptophan", "methionin", "arginin", "glutam"];

/// Short forms of protecting groups, as they are written in such names.
const SHORT: &[(&str, &str)] = &[
    ("Boc", "(tert-butoxycarbonyl)"),
    ("Cbz", "((benzyloxy)carbonyl)"),
    ("Fmoc", "(((9H-fluoren-9-yl)methoxy)carbonyl)"),
    ("Ac", "(acetyl)"),
    ("Bz", "(benzoyl)"),
    ("Bn", "(benzyl)"),
    ("Ts", "(4-methylbenzenesulfonyl)"),
    ("Trt", "(triphenylmethyl)"),
];

/// What is inside a text that is one group in enclosing marks.
fn inside(g: &str) -> Option<&str> {
    if !g.starts_with(['(', '[', '{']) {
        return None;
    }
    let mut depth = 0i32;
    for (i, c) in g.char_indices() {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => {
                depth -= 1;
                if depth == 0 {
                    return (i + 1 == g.len()).then(|| &g[1..i]);
                }
            }
            _ => {}
        }
    }
    None
}

/// The groups cited before an amino acid's name, each with the letter of the atom it is on
/// ('U': no letter), and whether it stands for two alike ("N,N-dimethyl").
fn groups(head: &str) -> Option<Vec<(char, String, bool)>> {
    let mut out = Vec::new();
    let mut rest = head;
    while !rest.is_empty() {
        // ("Boc-" before another group.)
        if let Some((a, _)) = SHORT.iter().find(|(a, _)| rest.strip_prefix(a).is_some_and(|r| r.starts_with('-'))) {
            out.push(('N', a.to_string(), false));
            rest = &rest[a.len() + 1..];
            continue;
        }
        let (slot, both, after) = match LABELS.iter().find(|(l, _)| rest.starts_with(l)) {
            Some((l, s)) => (*s, *l == "N,N-", &rest[l.len()..]),
            None => ('U', false, rest),
        };
        // The group runs to the next letter locant that is not inside enclosing marks.
        let mut depth = 0i32;
        let mut end = after.len();
        for (i, c) in after.char_indices() {
            match c {
                '(' | '[' | '{' => depth += 1,
                ')' | ']' | '}' => depth -= 1,
                '-' if depth == 0 && i > 0 && LABELS.iter().any(|(l, _)| after[i + 1..].starts_with(l)) => {
                    end = i;
                    break;
                }
                _ => {}
            }
        }
        let g = after[..end].trim_end_matches('-');
        if g.is_empty() {
            return None;
        }
        out.push((slot, g.to_string(), both));
        rest = after[end..].strip_prefix('-').unwrap_or("");
    }
    Some(out)
}

/// What the rewriting of one name has met.
#[derive(Clone, Copy, Default)]
struct Met {
    /// Residues inside the one being read.
    depth: usize,
    /// Descriptors D, L and DL, and those that are DL.
    marks: usize,
    racemates: usize,
    /// A descriptor left to be drawn by the structure: the CIP letter depends on the group.
    loose: Option<char>,
    /// Groups were cited on C-2; and they are to be left out (to tell the side chain from them).
    alpha: bool,
    skip_alpha: bool,
}

/// A group as it is written in the systematic name: in enclosing marks, a short form spelt
/// out, an acyl group of an amino acid by its systematic name.
fn written(g: &str, met: &mut Met, carbon: bool) -> Option<String> {
    let core = inside(g).unwrap_or(g);
    if let Some((_, full)) = SHORT.iter().find(|(a, _)| *a == core) {
        return Some(full.to_string());
    }
    let lowered = core.to_lowercase();
    if lowered.len() == core.len() {
        if let Some((q, len)) = acyl_at_end(&lowered) {
            let before = *met;
            met.depth += 1;
            let t = unit(&core[..core.len() - len], q, Ending::Acyl, met, carbon, None);
            met.depth -= 1;
            match t {
                Some(t) => return Some(format!("({t})")),
                None => *met = before,
            }
        }
    }
    if inside(g).is_some() {
        return Some(g.to_string());
    }
    // A locant or a Greek letter would be a position on the amino acid itself: not read here.
    // (Where such locants are read as places, one after a letter locant is the group's own.)
    let first = g.chars().next()?;
    if !carbon && (first.is_ascii_digit() || ('\u{3b1}'..='\u{3c9}').contains(&first)) {
        return None;
    }
    // ("dimethyl", "bis(2-hydroxyethyl)": two groups, written as they are.)
    let many = ["bis(", "bis[", "tris("].iter().any(|m| g.starts_with(m)) || (g.starts_with("di") && g[2..].chars().all(|c| c.is_ascii_lowercase()) && g.len() > 4);
    Some(if many { g.to_string() } else { format!("({g})") })
}

/// The descriptor D, L or DL of one residue, which stands right before the amino acid's name
/// ("N-acetyl-L-") or, failing that, alone among its groups ("L-N-acetyl"), and the rest.
fn take_marker(head: &str, inner: bool) -> Option<(String, Option<char>)> {
    let cs: Vec<char> = head.chars().collect();
    let boundary = |i: usize| i == 0 || HYPHENS.contains(&cs[i - 1]);
    if !inner {
        for i in (0..cs.len()).rev() {
            if !boundary(i) {
                continue;
            }
            if let Some((len, m)) = marker_len(&cs[i..]) {
                if i + len == cs.len() {
                    let mut rest: String = cs[..i].iter().collect();
                    if rest.ends_with('-') {
                        rest.pop();
                    }
                    return Some((rest, Some(m)));
                }
            }
        }
        return Some((head.to_string(), None));
    }
    let mut found: Vec<(usize, usize, char)> = Vec::new();
    let mut depth = 0i32;
    let mut i = 0;
    while i < cs.len() {
        if depth == 0 && boundary(i) {
            if let Some((len, m)) = marker_len(&cs[i..]) {
                found.push((i, len, m));
                i += len;
                continue;
            }
        }
        match cs[i] {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            _ => {}
        }
        i += 1;
    }
    match found[..] {
        [] => Some((head.to_string(), None)),
        [(i, len, m)] => Some((cs[..i].iter().chain(&cs[i + len..]).collect(), Some(m))),
        _ => None,
    }
}

/// CIP descriptors written before a residue's groups ("(3R)-", "(βR)-"), with numbers for
/// the Greek letters, and the rest.
fn cip_front(head: &str) -> (String, &str) {
    if let Some(end) = head.strip_prefix('(').and_then(|r| r.find(")-")) {
        let mut out = Vec::new();
        for it in head[1..1 + end].split(',') {
            let t = it.trim();
            let Some(letter) = t.chars().last().filter(|c| matches!(c, 'R' | 'S')) else { return (String::new(), head) };
            let loc = &t[..t.len() - 1];
            let loc = GREEK.iter().find(|(g, _)| *g == loc).map(|x| x.1).unwrap_or(loc);
            if !loc.chars().all(|c| c.is_ascii_digit()) {
                return (String::new(), head);
            }
            out.push(format!("{loc}{letter}"));
        }
        if end > 0 {
            return (format!("({})-", out.join(",")), &head[end + 3..]);
        }
    }
    (String::new(), head)
}

/// The systematic name of one residue: `head` is what stands before its name in the word.
/// `carbon`: numbers and Greek letters before a group are places on the amino acid ("4-chloro",
/// "β-hydroxy", P-103.2.3). `alt`: a form of the acid to use in place of its own.
fn unit(head: &str, p: &Parent, e: Ending, met: &mut Met, carbon: bool, alt: Option<&str>) -> Option<String> {
    // The acyl groups of aspartic and glutamic acid: "aspartyl" and "α-aspartyl" of the carboxy
    // group next to the amino group, "β-aspartyl" and "γ-glutamyl" of the other (P-103.2.5).
    let diacyl = e == Ending::Acyl && matches!(p.stem, "aspart" | "glutam");
    let mut far = false;
    let mut head = head.to_string();
    if diacyl {
        if let Some((r, f)) = acyl_place(&head, p.stem) {
            (head, far) = (r, f);
        }
    }
    // A Greek letter alone before the name: the place of the amino group.
    let mut shift = false;
    if !diacyl {
        if let Some((r, beta)) = bare_greek(&head) {
            if beta && !(BETA_FORMS.contains(&p.stem) && e != Ending::Acyl) {
                return None;
            }
            (head, shift) = (r, beta);
        }
    }
    let (rest, mut mark) = take_marker(&head, false)?;
    let mut head = rest;
    // D and L are not defined for the isomer with the amino group on C-3.
    if shift && mark.is_some() {
        return None;
    }
    // ("γ-L-glutamyl": the letter before the descriptor.)
    if diacyl && mark.is_some() {
        if let Some((r, f)) = acyl_place(&head, p.stem) {
            (head, far) = (r, f);
        }
    }
    let (front, rest) = cip_front(&head);
    let lowered = rest.to_lowercase();
    if lowered.len() != rest.len() {
        return None;
    }
    let ring = p.form.contains("{P}");
    // The groups, as they are written, by the atom each is on.
    let mut on: Vec<(char, String)> = Vec::new();
    // Groups on the ring of the side chain and on the carbon atoms of the chain, with their
    // locants.
    let mut on_ring: Vec<String> = Vec::new();
    let mut on_chain: Vec<String> = Vec::new();
    let mut pros = false;
    let mut chain = None;
    if acyl_at_end(&lowered).is_some() {
        // A peptide: all that stands before is the residue on the nitrogen atom.
        let before = *met;
        match written(&format!("({rest})"), met, carbon) {
            Some(w) if w != format!("({rest})") => chain = Some(w),
            _ => *met = before,
        }
    }
    let mut c_group = None;
    match chain {
        Some(w) => on.push(('N', w)),
        None if !carbon => {
            let (rest, inner) = if mark.is_none() { take_marker(rest, true)? } else { (rest.to_string(), None) };
            mark = mark.or(inner);
            let rest = if ring { rest.strip_prefix("1-").map(|r| format!("N-{r}")).unwrap_or(rest) } else { rest };
            for (slot, g, both) in groups(&rest)? {
                let w = if both { g.clone() } else { written(&g, met, false)? };
                // ("L-propargylglycine": with D or L, the group of a glycine is on the carbon atom.)
                if slot == 'U' && p.stem == "glycin" && mark.is_some() {
                    if c_group.is_some() || met.depth > 0 {
                        return None;
                    }
                    c_group = Some(w);
                    continue;
                }
                on.push((if slot == 'U' { 'N' } else { slot }, w));
            }
        }
        None => {
            let (rest, inner) = if mark.is_none() { take_marker(rest, true)? } else { (rest.to_string(), None) };
            mark = mark.or(inner);
            // The rings of phenylalanine, tyrosine, tryptophan and histidine are numbered; the
            // carbon atoms of their chains are α and β (P-103.1.2).
            let aromatic = p.form.contains("{R}");
            let (mut tele, mut near) = (None, None);
            for it in items(&rest)? {
                match it.slot {
                    'C' if !it.greek && aromatic => on_ring.push(format!("{}-{}", it.at, it.text)),
                    'C' if p.stem == "glycin" && mark.is_some() => {
                        if it.at != "2" || c_group.is_some() || met.depth > 0 {
                            return None;
                        }
                        c_group = Some(written(&it.text, met, true)?);
                    }
                    'C' => {
                        // (The groups on C-2 are left out to find the side chain: see `read`.)
                        let alpha = it.at.split(',').all(|l| l == "2");
                        met.alpha |= alpha;
                        if !(alpha && met.skip_alpha) {
                            on_chain.push(format!("{}-{}", it.at, it.text));
                        }
                    }
                    'J' if p.stem == "tryptophan" => on_ring.push(format!("1-{}", written(&it.text, met, true)?)),
                    'T' if p.stem == "histidin" && tele.is_none() => tele = Some(written(&it.text, met, true)?),
                    'Q' if p.stem == "histidin" && near.is_none() => near = Some(written(&it.text, met, true)?),
                    'J' | 'T' | 'Q' => return None,
                    'U' if p.stem == "glycin" && mark.is_some() => {
                        if c_group.is_some() || met.depth > 0 {
                            return None;
                        }
                        c_group = Some(written(&it.text, met, true)?);
                    }
                    slot => on.push((if slot == 'U' { 'N' } else { slot }, written(&it.text, met, true)?)),
                }
            }
            match (tele, near) {
                (Some(_), Some(_)) => return None,
                (Some(t), None) => on_ring.push(format!("1-{t}")),
                // The ring numbered from the nitrogen atom next to the side chain, which is then
                // on C-5: histidine's C-5 is C-4 there.
                (None, Some(q)) => {
                    for g in on_ring.iter_mut() {
                        if let Some((locs, text)) = g.split_once('-') {
                            let locs: Vec<&str> = locs.split(',').map(|l| if l == "5" { "4" } else { l }).collect();
                            *g = format!("{}-{text}", locs.join(","));
                        }
                    }
                    on_ring.push(format!("1-{q}"));
                    pros = true;
                }
                (None, None) => {}
            }
        }
    }
    if !front.is_empty() && mark.is_some() {
        return None;
    }
    // D or L beside a group on the chain: the letter of C-2 can depend on the group, so the
    // structure is drawn first and the descriptor after it (see `read`).
    if mark.is_some() && !on_chain.is_empty() {
        return None;
    }
    let form = match (&c_group, alt) {
        (Some(w), _) => format!("2-{{N}}-2-{w}acetic acid"),
        (None, Some(f)) => f.to_string(),
        (None, None) if diacyl => match (p.stem, far) {
            ("aspart", false) => "2-{N}-3-carboxypropanoic acid",
            ("aspart", true) => "3-{N}-3-carboxypropanoic acid",
            (_, false) => "2-{N}-4-carboxybutanoic acid",
            (_, true) => "4-{N}-4-carboxybutanoic acid",
        }
        .to_string(),
        (None, None) if pros => p.form.replace("imidazol-4-yl", "imidazol-5-yl"),
        (None, None) => p.form.to_string(),
    };
    // ("β-leucine": the amino group on C-3.)
    let form = match (shift, form.strip_prefix("2-{N}")) {
        (false, _) => form,
        (true, Some(r)) if c_group.is_none() && on_chain.is_empty() => format!("3-{{N}}{}{r}", if r.starts_with('-') { "" } else { "-" }),
        _ => return None,
    };
    // The locant of the carbon atom that has the amino group.
    let at: String = form.find("{N}").map(|k| form[..k].trim_end_matches('-').chars().rev().take_while(|c| c.is_ascii_digit()).collect::<Vec<_>>().into_iter().rev().collect()).filter(|x: &String| !x.is_empty()).unwrap_or_else(|| "2".to_string());
    let mut text = with_ending(&form, e)?;
    // The groups on the ring of the side chain, before the ring's own name.
    if text.contains("{R}") {
        let k = text.find("{R}").map_or(0, |k| k + 3);
        let hyphen = if !on_ring.is_empty() && text[k..].starts_with(|c: char| c.is_ascii_digit()) { "-" } else { "" };
        text = text.replace("{R}", &format!("{}{hyphen}", on_ring.join("-")));
    } else if !on_ring.is_empty() {
        return None;
    }
    let of = |slot: char| on.iter().filter(|x| x.0 == slot).map(|x| x.1.as_str()).collect::<Vec<_>>();
    let places: [(char, &str, &str, &str); 6] = [('N', "{N}", "amino", "amino"), ('M', "{M}", "amino", "amino"), ('O', "{O}", "hydroxy", "oxy"), ('S', "{S}", "sulfanyl", "sulfanyl"), ('W', "{W}", "(carbamimidoylamino)", ""), ('N', "{P}", "", "")];
    for (slot, key, alone, with) in places {
        if !text.contains(key) {
            if key != "{P}" && !(slot == 'N' && ring) && !of(slot).is_empty() {
                return None;
            }
            continue;
        }
        let gs = of(slot);
        let filled = match (&gs[..], key) {
            ([], _) => alone.to_string(),
            ([g], "{P}") => format!("1-{g}"),
            // On the nitrogen atom at the end of arginine: "Nω-nitro".
            ([g], "{W}") => format!("((N-{g}carbamimidoyl)amino)"),
            ([a, b], "{W}") => format!("((N-{a}-N-{b}carbamimidoyl)amino)"),
            ([g], _) => format!("[{g}{with}]"),
            ([a, b], "{N}") => format!("[{a}{b}{with}]"),
            _ => return None,
        };
        text = text.replace(key, &filled);
    }
    for (a, b) in [("2-amino-6-amino", "2,6-diamino"), ("2-amino-5-amino", "2,5-diamino"), ("2-amino-4-amino", "2,4-diamino")] {
        text = text.replace(a, b);
    }
    // The groups on the carbon atoms of the chain, before all else.
    if !on_chain.is_empty() {
        let hyphen = if text.starts_with(|c: char| c.is_ascii_digit() || matches!(c, '(' | '[' | '{')) { "-" } else { "" };
        text = format!("{}{hyphen}{text}", on_chain.join("-"));
    }
    let descriptor = match mark {
        None => String::new(),
        Some(m) => {
            met.marks += 1;
            if m == 'B' {
                met.racemates += 1;
            }
            if c_group.is_some() {
                met.loose = Some(m);
                String::new()
            } else {
                if p.l == '-' {
                    return None;
                }
                let turn = |l: char| if m == 'D' { flip(l) } else { l };
                match p.beta {
                    ' ' => format!("({at}{})-", turn(p.l)),
                    b => format!("(2{},3{})-", turn(p.l), turn(b)),
                }
            }
        }
    };
    Some(format!("{front}{descriptor}{text}"))
}

/// A name built on an amino acid's name, as a systematic name.
struct Reading {
    text: String,
    /// One residue has DL: the L form is drawn, with the words "and enantiomer".
    racemic: bool,
    /// A descriptor that the structure's own α-carbon atom takes.
    loose: Option<char>,
    /// The same name without the groups cited on C-2, where it has such groups.
    base: Option<String>,
}

/// An ester of one carboxy group of aspartic or glutamic acid, the group cited with its locant
/// before the name ("4-tert-butyl L-aspartate", "γ-benzyl L-glutamate", "1-methyl hydrogen
/// L-aspartate"): the acid's form with the alkoxy group in place, and `before` without the
/// group. Two groups with Greek letters get their numbers.
fn half_ester(p: &Parent, e: Ending, before: &mut Vec<String>) -> Option<String> {
    if e != Ending::Ate || !matches!(p.stem, "aspart" | "glutam") {
        return None;
    }
    let far_at = if p.stem == "aspart" { "4" } else { "5" };
    // The place a word's locant names: the carboxy group next to the amino group, or the other.
    let place = |w: &str| -> Option<(bool, String)> {
        let (loc, group) = w.split_once('-')?;
        let far = match loc {
            "1" | "\u{3b1}" | "alpha" => false,
            "\u{3b2}" | "beta" if p.stem == "aspart" => true,
            "\u{3b3}" | "gamma" if p.stem == "glutam" => true,
            l if l == far_at => true,
            _ => return None,
        };
        (!group.is_empty()).then(|| (far, group.to_string()))
    };
    let cited: Vec<usize> = (0..before.len()).filter(|&k| place(&before[k]).is_some()).collect();
    match cited[..] {
        [k] if before.iter().enumerate().all(|(j, w)| j == k || w.eq_ignore_ascii_case("hydrogen")) => {
            let (far, group) = place(&before[k])?;
            before.clear();
            let alkoxy = format!("[({group})oxy]");
            Some(match (p.stem, far) {
                ("aspart", true) => format!("2-{{N}}-4-{alkoxy}-4-oxobutanoic acid"),
                ("aspart", false) => format!("3-{{N}}-4-{alkoxy}-4-oxobutanoic acid"),
                (_, true) => format!("2-{{N}}-5-{alkoxy}-5-oxopentanoic acid"),
                (_, false) => format!("4-{{N}}-5-{alkoxy}-5-oxopentanoic acid"),
            })
        }
        [a, b] => {
            for k in [a, b] {
                let (far, group) = place(&before[k])?;
                before[k] = format!("{}-{group}", if far { far_at } else { "1" });
            }
            None
        }
        _ => None,
    }
}

/// The systematic forms of a name whose last amino acid's name is the parent: one for each
/// amino acid the word could end in, the longest name first ("N-phenylalanine" is
/// phenylalanine with nothing on the nitrogen atom, or alanine with a phenyl group there).
fn candidates(name: &str) -> Vec<Reading> {
    let mut plain = name.trim().to_string();
    for h in &HYPHENS[1..] {
        plain = plain.replace(*h, "-");
    }
    let words: Vec<&str> = plain.split_whitespace().collect();
    let lower: Vec<String> = words.iter().map(|w| w.to_lowercase()).collect();
    for i in (0..words.len()).rev() {
        if lower[i].len() != words[i].len() {
            continue;
        }
        // (The amino acid, the ending, the length of its name in this word, the words taken.)
        let mut found: Vec<(&Parent, Ending, usize, usize)> = Vec::new();
        for p in PARENTS {
            for e in [Ending::Acid, Ending::Ate, Ending::Amide] {
                let Some(tail) = tail_of(p, e) else { continue };
                match tail.strip_suffix(" acid") {
                    Some(first) => {
                        if lower[i].ends_with(first) && lower.get(i + 1).is_some_and(|w| w == "acid") {
                            found.push((p, e, first.len(), 2));
                        }
                    }
                    None => {
                        if lower[i].ends_with(&tail) {
                            found.push((p, e, tail.len(), 1));
                        }
                    }
                }
            }
        }
        if found.is_empty() {
            continue;
        }
        found.sort_by_key(|f| std::cmp::Reverse(f.2));
        // "β-phenylalanine" is phenylalanine with a letter before it, not alanine with a
        // phenyl group on C-3 (which is written "β-phenyl-L-alanine", or "phenylalanine").
        let longest = found[0].2;
        if bare_greek(&words[i][..words[i].len() - longest]).is_some() {
            found.retain(|f| f.2 == longest);
        }
        let mut out = Vec::new();
        for (p, e, len, taken) in found {
            let head = &words[i][..words[i].len() - len];
            let after = &words[i + taken..];
            // "L-alanine methyl ester": the ester's name, the alkyl group first.
            let ester = if e == Ending::Acid { lower[i + taken..].iter().position(|w| w == "ester").filter(|k| *k >= 1) } else { None };
            let (e, moved, rest) = match ester {
                Some(k) => (Ending::Ate, &after[..k], &after[k + 1..]),
                None => (e, &after[..0], after),
            };
            // The words before: the groups of an ester, the cations of a salt.
            let mut before: Vec<String> = words[..i].iter().chain(moved).map(|w| w.to_string()).collect();
            let (alt, e) = match half_ester(p, e, &mut before) {
                Some(f) => (Some(f), Ending::Acid),
                None => (None, e),
            };
            // A number or a Greek letter before a group is read as part of the group first
            // ("N-prop-2-enyl"), then as a place on the amino acid ("4-chloro", "β-hydroxy").
            for carbon in [false, true] {
                let mut met = Met::default();
                let Some(text) = unit(head, p, e, &mut met, carbon, alt.as_deref()) else { continue };
                if met.racemates > 0 && met.marks > 1 {
                    continue;
                }
                let whole = |text: String| {
                    let mut all = before.clone();
                    all.push(text);
                    all.extend(rest.iter().map(|w| w.to_string()));
                    all.join(" ")
                };
                let base = if met.alpha { unit(head, p, e, &mut Met { skip_alpha: true, ..Met::default() }, carbon, alt.as_deref()).map(whole) } else { None };
                let text = whole(text);
                if out.iter().all(|r: &Reading| r.text != text) {
                    out.push(Reading { text, racemic: met.racemates == 1 && met.loose.is_none(), loose: met.loose, base });
                }
            }
        }
        return out;
    }
    Vec::new()
}

/// The drawing of a name built on an amino acid's name that has no D or L: "methyl
/// alaninate", "glycinamide", "N-benzyl-O-methylserine", "glycylglycine".
pub fn derivative(name: &str) -> Option<Doc> {
    if marked(name) {
        return None;
    }
    candidates(name).into_iter().find_map(|c| crate::names::name_to_structure(&c.text))
}
