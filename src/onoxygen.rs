//! Suffixes on the oxygen atom of hydroxylamine, the one functional parent that takes them there
//! (P-68.3.1.1.1.4): "hydroxylamine-O-carboxylic acid", "hydroxylamine-O-carboxamide", "methyl
//! N-methylhydroxylamine-O-carboxylate", "hydroxylamine-O-sulfonic acid".
//!
//! The compound is named, and its name read, with a silyl group in place of the amino-oxy group
//! on a carbon atom and a methyl group in place of that on sulfur: silanecarboxylic acid and
//! methanesulfonic acid have the same suffixes and nothing else in their names.

use crate::doc::{Doc, Selection, Stereo};
use crate::formats;
use crate::iupac::{atom_in_ring, locant_prefixes, name_part, sides_of};
use crate::phosphorus::{hang, split_words};
use crate::thiocarbonic::{checked, on_nitrogen, order};

const PARENT: &str = "hydroxylamine-O-";

/// What stands for hydroxylamine before a suffix: the atom, its hydride, and the beginning of the
/// suffixes.
const STANDS: [(u8, &str, u8, &str); 2] = [(14, "silane", 6, "carb"), (6, "methane", 16, "sulf")];

/// The oxygen atom, the nitrogen atom on it, and the atom of the suffix.
struct Site {
    o: usize,
    n: usize,
    x: usize,
}

/// Whether an atom with the amino-oxy group on it is that of a suffix: –C(=O)OH, –C(=NH)NH₂,
/// –C≡N, –SO₂OH, with no other atom of carbon on it.
fn suffix_atom(d: &Doc, x: usize, o: usize) -> bool {
    let others: Vec<usize> = d.neighbors(x).into_iter().filter(|&y| y != o).collect();
    !others.is_empty() && others.iter().all(|&y| matches!(d.atoms[y].el, 7 | 8 | 9 | 16 | 17 | 34 | 35 | 52 | 53)) && others.iter().any(|&y| order(d, x, y) > 1)
}

fn site(d: &Doc) -> Option<Site> {
    let plain = |a: usize| d.atoms[a].charge == 0 && d.atoms[a].label.is_none() && !atom_in_ring(d, a);
    let mut all = (0..d.atoms.len()).filter(|&o| d.atoms[o].el == 8 && plain(o)).filter_map(|o| {
        let [a, b] = d.neighbors(o)[..] else { return None };
        let (n, x) = match (d.atoms[a].el, d.atoms[b].el) {
            (7, 6 | 16) => (a, b),
            (6 | 16, 7) => (b, a),
            _ => return None,
        };
        (plain(n) && plain(x) && order(d, o, n) == 1 && order(d, o, x) == 1 && suffix_atom(d, x, o)).then_some(Site { o, n, x })
    });
    let first = all.next()?;
    all.next().is_none().then_some(first)
}

/// The groups on the nitrogen atom with their letters: "N,N-dimethyl", "N-(propan-2-ylidene)".
/// They are those of the amide with acetic acid.
fn groups_on_nitrogen(d: &Doc, s: &Site) -> Option<String> {
    let on: Vec<usize> = d.neighbors(s.n).into_iter().filter(|&y| y != s.o).collect();
    if on.is_empty() {
        return Some(String::new());
    }
    if on.iter().any(|&y| !matches!(d.atoms[y].el, 6 | 14 | 15 | 16)) {
        return None;
    }
    let (_, side) = sides_of(d, s.o, s.n)?;
    let mut g = d.extract(&Selection { atoms: side.iter().copied().collect(), ..Default::default() });
    let (at, pos) = (side.iter().filter(|&&i| i < s.n).count(), d.atoms[s.o].pos);
    let place = |k: f32| pos + egui::vec2(k * crate::doc::BOND_LEN, 0.0);
    let [c, o, m] = [(0.0, 6u8), (1.0, 8), (2.0, 6)].map(|(k, el)| g.add_atom(place(k), el));
    for (a, b, k) in [(at, c, 1), (c, o, 2), (c, m, 1)] {
        g.add_bond(a, b, k, Stereo::None)?;
    }
    if let Some(h) = name_part(d, &g, &side).and_then(|n| n.strip_suffix("acetamide").map(str::to_string)).filter(|h| h.contains("N-")) {
        return Some(h.trim_end_matches('-').to_string());
    }
    // (An acyl group, whose own amide is as senior.)
    let [y] = on[..] else { return None };
    (order(d, s.n, y) == 1).then(|| on_nitrogen(d, s.n, y)).flatten().map(|g| format!("N-{g}"))
}

/// The name of such a compound.
pub(crate) fn name(d: &Doc) -> Option<String> {
    if d.atoms.len() > 200 || crate::smallacids::off() || crate::iupac::names_a_unit() || d.fragments().len() != 1 || d.atoms.iter().any(|a| a.isotope != 0 || a.radical != 0) {
        return None;
    }
    let s = site(d)?;
    let groups = groups_on_nitrogen(d, &s)?;
    // (Two nitrogen atoms with groups would have the same letter.)
    if !groups.is_empty() && d.neighbors(s.x).iter().any(|&y| d.atoms[y].el == 7 && order(d, s.x, y) < 3) {
        return None;
    }
    let (_, side) = sides_of(d, s.o, s.x)?;
    let &(el, hydride, _, start) = STANDS.iter().find(|t| t.2 == d.atoms[s.x].el)?;
    let mut part = d.extract(&Selection { atoms: side.iter().copied().collect(), ..Default::default() });
    let at = side.iter().filter(|&&i| i < s.x).count();
    let stand = part.add_atom(d.atoms[s.o].pos, el);
    part.add_bond(stand, at, 1, Stereo::None)?;
    let n = name_part(d, &part, &side)?;
    let words = split_words(&n);
    let k = words.iter().rposition(|w| w.strip_prefix(hydride).is_some_and(|t| t.starts_with(start)))?;
    if k + 2 < words.len() {
        return None;
    }
    let out: Vec<String> = words.iter().enumerate().map(|(i, w)| if i == k { format!("{groups}{PARENT}{}", &w[hydride.len()..]) } else { w.to_string() }).collect();
    checked(d, out.join(" "))
}

/// The structure of such a name.
pub(crate) fn structure(name: &str) -> Option<Doc> {
    let low = crate::iupac::normalize(name);
    let parent = PARENT.to_lowercase();
    if crate::smallacids::off() || low.matches(&parent).count() != 1 {
        return None;
    }
    let (head, suffix) = low.split_once(&parent)?;
    let &(el, hydride, on, _) = STANDS.iter().find(|t| suffix.starts_with(t.3))?;
    let mut words = split_words(head);
    let groups = if head.is_empty() || head.ends_with(' ') { "" } else { words.pop()? };
    let esters: String = words.iter().map(|w| format!("{w} ")).collect();
    let mut piece = "N".to_string();
    for (l, g) in locant_prefixes(groups.trim_end_matches('-'), &["n"])? {
        if !l.is_empty() && l != "n" {
            return None;
        }
        piece.push_str(&format!("({g})"));
    }
    let mut d = crate::names::name_to_structure(&format!("{esters}{hydride}{suffix}"))?;
    let stands: Vec<usize> = (0..d.atoms.len()).filter(|&a| d.atoms[a].el == el && matches!(d.neighbors(a)[..], [x] if d.atoms[x].el == on && order(&d, a, x) == 1)).collect();
    let [a] = stands[..] else { return None };
    d.atoms[a].el = 8;
    let open = d.add_atom(d.atoms[a].pos + egui::vec2(crate::doc::BOND_LEN, 0.0), 85);
    d.add_bond(a, open, 1, Stereo::None)?;
    formats::parse_smiles(&hang(&formats::write_smiles(&d), &[piece])?).ok()
}
