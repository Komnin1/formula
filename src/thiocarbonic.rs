//! Carbonic and carbamic acid with sulfur, selenium or tellurium in place of oxygen: the acids,
//! their esters, salts, halides and the compounds with several of them (P-65.2.1, P-65.6.3.3.7.2,
//! P-66.1.6.1). "S-ethyl phenylcarbamothioate", "ethyl dimethylcarbamodithioate", "O-ethyl
//! S-methyl carbonodithioate", "O-phenyl carbonochloridothioate", "diethyl
//! (ethane-1,2-diyl)bis(carbamodithioate)", "N¹,N¹,N³,N³-tetramethyl-1,2,3-trithiodicarbonic
//! diamide". A compound is named through the one with oxygen in every place, whose name says
//! which group is the senior one; a name is read by the parts of the acid's word, and its groups
//! go to their places.

use crate::doc::Doc;
use crate::formats;
use crate::iupac::{assemble_list, atom_in_ring, chalc_pair_infix, stated_descriptors, descriptor_count, enclosed, ester_words, join_infixes, name_part, sides_of};
use crate::phosphorus::{bare, centre, ester_word, groups, hang, lettered, multiplied, split_words, OPEN};

const CHALC: [u8; 4] = [8, 16, 34, 52];

/// The halogens and pseudohalogens on the carbon atom of an acid: the infix and the group.
const HALIDES: [(&str, &str); 6] = [("bromid", "Br"), ("chlorid", "Cl"), ("fluorid", "F"), ("iodid", "I"), ("azid", "N=[N+]=[N-]"), ("cyanid", "C#N")];

fn letter(el: u8) -> &'static str {
    crate::elements::symbol(el)
}

// ---------------------------------------------------------------- structure to name

thread_local! {
    /// Set while a stand-in is named that has another group of the same kind, which is then a
    /// prefix ("2-{2-[(chlorocarbonyl)oxy]ethoxy}ethyl formate").
    static OFF: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// What stands on a single bond of the acid's carbon atom.
#[derive(Clone, PartialEq)]
enum Side {
    /// A halogen or pseudohalogen: its row in `HALIDES` and its atoms.
    Hal(usize, Vec<usize>),
    /// An amino nitrogen atom.
    N(usize),
    /// A chalcogen atom and the atom of the group on it; none for a hydrogen atom.
    Y(usize, Option<usize>),
}

/// A carbon atom of carbonic acid or a derivative: the atom, the chalcogen on its double bond,
/// and the two others in the order of `Side`.
struct Site {
    x: usize,
    a: Side,
    b: Side,
}

impl Site {
    /// The chalcogens of the acid group.
    fn chalcogens(&self, d: &Doc) -> Vec<u8> {
        let mut v = vec![d.atoms[self.x].el];
        for s in [&self.a, &self.b] {
            if let Side::Y(y, _) = s {
                v.push(d.atoms[*y].el);
            }
        }
        v
    }
}

pub(crate) fn order(d: &Doc, a: usize, b: usize) -> u8 {
    d.find_bond(a, b).map_or(0, |k| d.bonds[k].order)
}

fn site_at(d: &Doc, c: usize) -> Option<Site> {
    let plain = |i: usize| d.atoms[i].charge == 0;
    let nb = d.neighbors(c);
    if d.atoms[c].el != 6 || !plain(c) || nb.len() != 3 || nb.iter().any(|&a| d.atoms[a].el == 6 && order(d, c, a) != 1) {
        return None;
    }
    let x = *nb.iter().find(|&&x| CHALC.contains(&d.atoms[x].el) && order(d, c, x) == 2 && plain(x) && d.neighbors(x).len() == 1)?;
    let side = |a: usize| -> Option<Side> {
        if order(d, c, a) != 1 {
            return None;
        }
        let far: Vec<usize> = d.neighbors(a).into_iter().filter(|&r| r != c).collect();
        match d.atoms[a].el {
            35 | 17 | 9 | 53 if far.is_empty() => Some(Side::Hal([35, 17, 9, 53].iter().position(|&e| e == d.atoms[a].el)?, vec![a])),
            7 if far.len() == 1 && d.atoms[far[0]].el == 7 && d.atoms[far[0]].charge == 1 => {
                let end = d.neighbors(far[0]).into_iter().find(|&z| z != a)?;
                Some(Side::Hal(4, vec![a, far[0], end]))
            }
            6 if far.len() == 1 && d.atoms[far[0]].el == 7 && order(d, a, far[0]) == 3 => Some(Side::Hal(5, vec![a, far[0]])),
            7 if plain(a) && far.iter().all(|&r| order(d, a, r) == 1) => Some(Side::N(a)),
            e if CHALC.contains(&e) && plain(a) => match far[..] {
                [] if d.implicit_h(a) == 1 => Some(Side::Y(a, None)),
                // (An acyl group there makes an anhydride.)
                // (A silyl group makes an ester as an alkyl group does: "trimethylsilyl
                // carbonochloridate", P-65.6.3.2.1.)
                [r] if matches!(d.atoms[r].el, 6 | 14 | 32 | 50 | 82) && order(d, a, r) == 1 && (atom_in_ring(d, r) || !d.neighbors(r).iter().any(|&z| d.atoms[z].el != 6 && order(d, r, z) > 1)) => Some(Side::Y(a, Some(r))),
                _ => None,
            },
            _ => None,
        }
    };
    let mut two: Vec<Side> = nb.iter().filter(|&&a| a != x).map(|&a| side(a)).collect::<Option<_>>()?;
    let rank = |s: &Side| match s {
        Side::Hal(..) => 0,
        Side::N(_) => 1,
        Side::Y(..) => 2,
    };
    two.sort_by_key(rank);
    if atom_in_ring(d, c) {
        return None;
    }
    let b = two.pop()?;
    Some(Site { x, a: two.pop()?, b })
}

/// The name of a group with one free valence: the side of the bond from–to that `to` is on.
pub(crate) fn group_name(d: &Doc, from: usize, to: usize) -> Option<String> {
    let (_, side) = sides_of(d, from, to)?;
    let mut g = d.extract(&crate::doc::Selection { atoms: side.iter().copied().collect(), ..Default::default() });
    let k = side.iter().filter(|&&i| i < to).count();
    // (Tin and lead have no radicals with names of their own: as on the ring of an acid,
    // "4-(pentamethyldistannoxanyl)benzoic acid".)
    if matches!(d.atoms[to].el, 50 | 82) && !crate::smallacids::off() {
        let pos = d.atoms[from].pos;
        let at: Vec<usize> = (0..9).map(|k| g.add_atom(pos + egui::vec2((k + 1) as f32 * crate::doc::BOND_LEN, 3.0 * k as f32), if k < 7 { 6 } else { 8 })).collect();
        for (a, b, order) in [(0, 1, 2), (1, 2, 1), (2, 3, 2), (3, 4, 1), (4, 5, 2), (5, 0, 1), (3, 6, 1), (6, 7, 2), (6, 8, 1)] {
            g.add_bond(at[a], at[b], order, crate::doc::Stereo::None)?;
        }
        g.add_bond(k, at[0], 1, crate::doc::Stereo::None)?;
        let said = name_part(d, &g, &side)?;
        return said.strip_prefix("4-")?.strip_suffix("benzoic acid").map(|n| bare(n).to_string()).filter(|n| n.ends_with("yl") && !n.contains(' '));
    }
    g.atoms[k].radical = 1;
    name_part(d, &g, &side).filter(|n| n.ends_with("yl") && !n.contains(' '))
}

/// A group in enclosing marks, where it has a locant or a group of its own: "(chloromethyl)".
pub(crate) fn marked(group: &str) -> String {
    let m = crate::iupac::paren_if_complex(group);
    let stem = group.trim_end_matches("yl");
    if m == group && ["yl", "fluoro", "chloro", "bromo", "iodo", "cyano", "nitro", "oxy", "amino", "azido"].iter().any(|w| stem.contains(w)) && group != "cyano" {
        return enclosed(group);
    }
    m
}

/// The group from–to on a nitrogen atom with the marks it needs: "phenyl", "cyano",
/// "(4-chlorophenyl)".
pub(crate) fn on_nitrogen(d: &Doc, from: usize, to: usize) -> Option<String> {
    let nb = d.neighbors(to);
    if d.atoms[to].el == 6 && nb.len() == 2 && nb.iter().any(|&n| order(d, to, n) == 3) && nb.iter().all(|&n| d.atoms[n].el == 7) {
        return Some("cyano".to_string());
    }
    if d.atoms[to].el != 6 {
        // "hydroxy", "(benzoyloxy)", "(morpholin-4-yl)", "(trimethylsilyl)": as on the nitrogen
        // atom of an amide.
        let (_, side) = sides_of(d, from, to)?;
        let mut g = d.extract(&crate::doc::Selection { atoms: side.iter().copied().collect(), ..Default::default() });
        let (at, pos) = (side.iter().filter(|&&i| i < to).count(), d.atoms[from].pos);
        let place = |k: f32| pos + egui::vec2(k * crate::doc::BOND_LEN, 0.0);
        let [n, c, o, m] = [(1.0, 7u8), (2.0, 6), (3.0, 8), (4.0, 6)].map(|(k, el)| g.add_atom(place(k), el));
        for (a, b, k) in [(at, n, 1), (n, c, 1), (c, o, 2), (c, m, 1)] {
            g.add_bond(a, b, k, crate::doc::Stereo::None)?;
        }
        return name_part(d, &g, &side)?.strip_prefix("N-")?.strip_suffix("acetamide").map(str::to_string);
    }
    group_name(d, from, to).map(|g| marked(&g))
}

/// The group from=to on the amino group of a hydrazone: "benzylidene", "(propan-2-ylidene)", named
/// on that of acetohydrazide.
pub(crate) fn ylidene_on_nitrogen(d: &Doc, from: usize, to: usize) -> Option<String> {
    let (_, side) = sides_of(d, from, to)?;
    let atoms: Vec<usize> = (0..d.atoms.len()).filter(|i| side.contains(i) || *i == from).collect();
    let mut g = d.extract(&crate::doc::Selection { atoms: atoms.iter().copied().collect(), ..Default::default() });
    let (at, pos) = (atoms.iter().position(|&i| i == from)?, d.atoms[from].pos);
    let away = pos - d.atoms[to].pos;
    let [n, c, o, m] = [(1.0, 7u8), (2.0, 6), (3.0, 8), (4.0, 6)].map(|(k, el)| g.add_atom(pos + k * away, el));
    for (a, b, k) in [(at, n, 1), (n, c, 1), (c, o, 2), (c, m, 1)] {
        g.add_bond(a, b, k, crate::doc::Stereo::None)?;
    }
    name_part(d, &g, &atoms)?.strip_prefix("N′-")?.strip_suffix("acetohydrazide").map(str::to_string)
}

/// A group after a letter: "S-ethyl", "O-(propan-2-yl)", "S-[(4-chlorophenyl)methyl]".
pub(crate) fn after_letter(l: &str, group: &str) -> String {
    let marked = group.contains('-') || group.contains(['(', '[', '{']) || group.contains(|c: char| c.is_ascii_digit());
    // (One group with a group of its own is enclosed as well: "S-(trifluoromethyl)",
    // "S-(trimethylgermyl)", P-16.5.1.)
    let marked = marked || !l.contains(',') && !crate::smallacids::off() && (crate::iupac::paren_if_complex(group) != group || crate::iupac::substituted_alkyl(group));
    // ("bis(2-chloroethyl)", "di(propan-2-yl)": several groups, the last of them in marks. The group
    // "bis(4-chlorophenyl)methyl" is one.)
    let many = ["bis", "tris", "tetrakis", "di", "tri", "tetra"].iter().any(|m| group.strip_prefix(m).is_some_and(|r| bare(r) != r));
    if marked && bare(group) == group && !(group.starts_with("di-") || many || group == "tert-butyl") {
        format!("{l}-{}", enclosed(group))
    } else {
        format!("{l}-{group}")
    }
}

/// The name, where it reads back as the structure and says every descriptor of the drawing.
pub(crate) fn checked(d: &Doc, cand: String) -> Option<String> {
    let cand = crate::iupac::nest_enclosures(&cand);
    if stated_descriptors(&cand) != descriptor_count(d) {
        return None;
    }
    let plain = crate::iupac::without_descriptors(&cand);
    // (While a labelled compound is named its nuclides are set aside, and the name has them.)
    let back = match crate::iupac::p8() {
        true => crate::names::nuclides_off(&crate::iupac::p8_back(&plain)?).0,
        false => formats::expand_labels(&crate::names::name_to_structure(&plain)?),
    };
    crate::names::same_structure(&back, &formats::expand_labels(d)).then_some(cand)
}

/// The preferred name of an ester, an acid, a halide or an amide of a replaced carbonic acid.
pub(crate) fn name(d: &Doc) -> Option<String> {
    if d.atoms.len() > 250 || OFF.with(|x| x.get()) || crate::iupac::names_a_unit() || d.atoms.iter().any(|a| a.isotope != 0 || a.radical != 0) {
        return None;
    }
    let mut sites: Vec<Site> = (0..d.atoms.len()).filter_map(|c| site_at(d, c)).collect();
    // (A urea is junior to the acids: "carbamoylcarbamothioic S-acid".)
    let urea = |s: &Site| matches!((&s.a, &s.b), (Side::N(_), Side::N(_)));
    if !crate::smallacids::off() && sites.iter().any(|s| !urea(s)) {
        sites.retain(|s| !urea(s));
    }
    if sites.is_empty() {
        return diamide_name(d).or_else(|| imidate_name(d)).or_else(|| hydrazonic_diamide_name(d));
    }
    if d.fragments().len() != 1 || !balanced(d) {
        return None;
    }
    // An ester of an acid with a suffix is senior to the esters of carbonic acid and its kin (P-41,
    // P-65.2.1.4), which are groups beside it. (Those on a ring's nitrogen atom have a suffix too.)
    let whole = |s: &Site| [&s.a, &s.b].iter().any(|x| matches!(x, Side::Y(_, None)));
    if !crate::smallacids::off() && !sites.iter().any(whole) {
        let own: Vec<usize> = sites.iter().filter_map(|s| d.neighbors(s.x).first().copied()).collect();
        let best = own.iter().filter_map(|&c| crate::iupac::acid_standing(d, c)).min();
        if (0..d.atoms.len()).any(|c| !own.contains(&c) && !atom_in_ring(d, c) && crate::iupac::acid_standing(d, c).zip(best).is_some_and(|(k, b)| k < b)) {
            return None;
        }
    }
    // (An acid of its own gives way to a senior one: "[1-(sulfanylcarbonyl)piperidin-4-yl]acetic acid".)
    if sites.iter().any(whole) && sites.iter().all(|s| d.neighbors(s.x).first().is_some_and(|&c| crate::iupac::beside_better_acid(d, c))) {
        return None;
    }
    if sites.len() > 1 {
        if let Some(n) = several(d, &sites).or_else(|| on_centre(d, &sites)).or_else(|| several_halides(d, &sites)) {
            return Some(n);
        }
    }
    let hal = |s: &Site| matches!(s.a, Side::Hal(..));
    let replaced = |s: &Site| s.chalcogens(d).iter().any(|&e| e != 8);
    // The acids of oxygen are senior, and the others are prefixes beside them.
    if sites.iter().any(|s| !replaced(s) && !hal(s)) {
        return None;
    }
    // Of several, the acid that has kept a hydrogen atom, a carbamic one before a carbonic one,
    // and one with a ring on its other side; then the name that comes first in the alphabet.
    let rings: Vec<usize> = if sites.len() > 1 { crate::chem::sssr(d).into_iter().flatten().collect() } else { Vec::new() };
    let key = |s: &Site| {
        let sides = [&s.a, &s.b];
        let acid = sides.iter().any(|x| matches!(x, Side::Y(_, None)));
        let amide = sides.iter().any(|x| matches!(x, Side::N(_)));
        let ring = sides.iter().any(|x| matches!(x, Side::Y(_, Some(r)) if rings.contains(r)));
        (hal(s), s.chalcogens(d).iter().filter(|&&e| e != 8).count(), !acid, !amide, !ring)
    };
    let mut order: Vec<&Site> = sites.iter().collect();
    order.sort_by_key(|s| key(s));
    let first = order.chunk_by(|a, b| key(a) == key(b)).find_map(|alike| {
        let mut names: Vec<String> = alike.iter().filter_map(|s| single(d, s)).collect();
        names.sort_by(|a, b| crate::iupac::alpha_cmp(a, b));
        names.into_iter().next()
    });
    first.or_else(|| diamide_name(d))
}

/// The ion of a half ester of a thio acid of carbon beside an ester, to which the ion is senior
/// (P-41): "O-(3-methoxy-3-oxopropyl) carbonodithioate". Named through the ion with oxygen in every
/// place.
pub(crate) fn ion_name(p: &Doc) -> Option<String> {
    if crate::smallacids::off() || p.fragments().len() != 1 || p.atoms.iter().any(|a| a.isotope != 0 || a.radical != 0) {
        return None;
    }
    let of_carbon = |i: usize| p.atoms[i].charge == -1 && CHALC.contains(&p.atoms[i].el) && matches!(p.neighbors(i)[..], [c] if p.atoms[c].el == 6 && p.neighbors(c).len() == 3);
    let charged: Vec<usize> = (0..p.atoms.len()).filter(|&i| of_carbon(i)).collect();
    let [a] = charged[..] else { return None };
    let c = p.neighbors(a)[0];
    let end = |k: u8| p.neighbors(c).into_iter().find(|&x| x != a && CHALC.contains(&p.atoms[x].el) && p.atoms[x].charge == 0 && order(p, c, x) == k && p.neighbors(x).len() == 3 - k as usize);
    let (x, y) = (end(2)?, end(1)?);
    let (ex, ea, ey) = (p.atoms[x].el, p.atoms[a].el, p.atoms[y].el);
    if (ex, ea, ey) == (8, 8, 8) {
        return None;
    }
    let mut u = p.clone();
    for i in [x, a, y] {
        u.atoms[i].el = 8;
    }
    let said = name_part(p, &u, &(0..p.atoms.len()).collect::<Vec<_>>())?;
    let alkyl = said.strip_suffix(" carbonate").filter(|g| split_words(g).len() == 1)?;
    let alkyl = if ex == ea && ea == ey { alkyl.to_string() } else { after_letter(letter(ey), alkyl) };
    Some(crate::iupac::nest_enclosures(&format!("{alkyl} carbono{}ate", carbonic_infixes(&[ex, ea, ey]))))
}

/// The ion of `ion_name` with its charge on the other of the two atoms that share it.
pub(crate) fn charge_moved(d: &Doc) -> Option<Doc> {
    let a = (0..d.atoms.len()).find(|&i| d.atoms[i].charge == -1 && CHALC.contains(&d.atoms[i].el) && d.neighbors(i).len() == 1 && d.atoms[d.neighbors(i)[0]].el == 6)?;
    let c = d.neighbors(a)[0];
    let x = d.neighbors(c).into_iter().find(|&x| x != a && CHALC.contains(&d.atoms[x].el) && order(d, c, x) == 2)?;
    let mut u = d.clone();
    (u.atoms[a].el, u.atoms[x].el) = (d.atoms[x].el, d.atoms[a].el);
    Some(u)
}

/// The ion of a half ester of such an acid, "O-ethyl carbonodithioate", "ethyl carbonotrithioate":
/// what the half ester is without its hydrogen atom, the charge on the heavier atom.
pub(crate) fn read_half_ester_ion(name: &str) -> Option<Doc> {
    if crate::smallacids::off() {
        return None;
    }
    let t = name.trim().to_lowercase();
    let [group, acid] = split_words(&t)[..] else { return None };
    if !acid.starts_with("carbono") || !["thioate", "selenoate", "telluroate"].iter().any(|e| acid.ends_with(e)) || group == "hydrogen" {
        return None;
    }
    let mut d = structure(&format!("{group} hydrogen {acid}"))?;
    let free: Vec<usize> = (0..d.atoms.len()).filter(|&i| CHALC.contains(&d.atoms[i].el) && d.implicit_h(i) == 1 && matches!(d.neighbors(i)[..], [c] if d.atoms[c].el == 6 && d.neighbors(c).iter().all(|&x| CHALC.contains(&d.atoms[x].el)))).collect();
    let [a] = free[..] else { return None };
    d.atoms[a].charge = -1;
    d.atoms[a].hydrogens = None;
    let c = d.neighbors(a)[0];
    let heavier = d.neighbors(c).into_iter().any(|x| order(&d, c, x) == 2 && d.atoms[x].el > d.atoms[a].el);
    if heavier { charge_moved(&d) } else { Some(d) }
}

/// The ion of two or three such acids on one group of several free valences: "O,O′-(ethane-1,2-
/// diyl) bis(carbonodithioate)", "ethane-1,2-diyl bis(carbonotrithioate)".
pub(crate) fn read_ions_on_one_group(name: &str) -> Option<Doc> {
    if crate::smallacids::off() {
        return None;
    }
    let t = name.trim().to_lowercase().replace(['\'', '’'], "′").replace('″', "′′");
    let [group, acids] = split_words(&t)[..] else { return None };
    let (k, unit) = [("bis(", 2), ("tris(", 3)].iter().find_map(|(m, k)| Some((*k, acids.strip_prefix(m)?.strip_suffix(')')?)))?;
    let c = core(unit.strip_suffix("ate")?, false)?;
    if !matches!(c.on, On::Bare) || c.other.is_empty() || !c.esters.is_empty() {
        return None;
    }
    let mut atoms = c.other.clone();
    atoms.resize(3, "O");
    // The atom that each acid has on the group: by its letter, or any where the three are alike.
    let said = group.split_once('-').filter(|(l, _)| l.split(',').count() == k).and_then(|(l, rest)| {
        let of: Vec<&str> = l.split(',').map(|x| x.trim_end_matches('′')).collect();
        let el = [("o", "O"), ("s", "S"), ("se", "[Se]"), ("te", "[Te]")].iter().find(|x| of.iter().all(|o| *o == x.0))?.1;
        Some((el, rest))
    });
    let (y, group) = match said {
        Some(x) => x,
        None if atoms.iter().all(|a| *a == atoms[0]) => (atoms[0], group),
        None => return None,
    };
    atoms.remove(atoms.iter().position(|a| *a == y)?);
    // (The charge on the heavier of the other two.)
    let (x, a) = if atoms[0] == "O" { (atoms[0], atoms[1]) } else { (atoms[1], atoms[0]) };
    let piece = format!("{y}(C(={x})[{}-])", a.trim_matches(['[', ']']));
    formats::parse_smiles(&hang(&centre(group, k)?, &vec![piece; k])?).ok()
}

/// Whether every charge stands beside its opposite, as in a nitro group.
pub(crate) fn balanced(d: &Doc) -> bool {
    (0..d.atoms.len()).all(|i| d.atoms[i].charge == 0 || d.neighbors(i).iter().any(|&j| d.atoms[j].charge.signum() == -d.atoms[i].charge.signum()))
}

fn single(d: &Doc, s: &Site) -> Option<String> {
    let all: Vec<usize> = (0..d.atoms.len()).collect();
    let ex = d.atoms[s.x].el;
    let mut u = d.clone();
    u.atoms[s.x].el = 8;
    let infix = |v: &[u8]| -> String {
        match v {
            [a, b] => if (*a, *b) == (8, 8) { String::new() } else { chalc_pair_infix(*a, *b) },
            _ => String::new(),
        }
    };
    match (&s.a, &s.b) {
        // Carbamic acid, and the acids on a nitrogen atom of a ring or of hydrazine.
        (Side::N(_), Side::Y(y, r)) => {
            let ey = d.atoms[*y].el;
            u.atoms[*y].el = 8;
            let n = name_part(d, &u, &all)?;
            let i = infix(&[ex, ey]);
            let stem = |t: &str, end: [&str; 2]| -> Option<String> {
                let (h, w) = t.strip_suffix(end[0]).map(|h| (h, "carbamo")).or_else(|| t.strip_suffix(end[1]).filter(|h| !h.ends_with("di") && !h.ends_with("tri")).map(|h| (h, "carbo")))?;
                Some(format!("{h}{w}{i}"))
            };
            if r.is_none() {
                let t = stem(&n, ["carbamic acid", "carboxylic acid"])?;
                return checked(d, if ex == ey { format!("{t}ic acid") } else { format!("{t}ic {}-acid", letter(ey)) });
            }
            let words = split_words(&n);
            let [alkyl, acid] = words[..] else { return None };
            let t = stem(acid, ["carbamate", "carboxylate"])?;
            let alkyl = if ex == ey { alkyl.to_string() } else { after_letter(letter(ey), alkyl) };
            checked(d, format!("{alkyl} {t}ate"))
        }
        // The diesters and half esters of carbonic acid.
        (Side::Y(y, r), Side::Y(z, q)) => {
            let (ey, ez) = (d.atoms[*y].el, d.atoms[*z].el);
            u.atoms[*y].el = 8;
            u.atoms[*z].el = 8;
            let n = name_part(d, &u, &all)?;
            if !(n.ends_with(" carbonate") || n == "carbonic acid") {
                return None;
            }
            let infixes = carbonic_infixes(&[ex, ey, ez]);
            let uniform = ex == ey && ey == ez;
            let mut gs: Vec<(String, u8)> = Vec::new();
            let mut hs: Vec<u8> = Vec::new();
            for (at, far, e) in [(*y, r, ey), (*z, q, ez)] {
                match far {
                    Some(f) => gs.push((group_name(d, at, *f)?, e)),
                    None => hs.push(e),
                }
            }
            let mut words: Vec<String> = Vec::new();
            match &gs[..] {
                [] => {
                    hs.sort();
                    let l = if uniform { "acid".to_string() } else if (ex, hs[0], hs[1]) == (8, 8, 16) || ex == 8 && hs[0] == 8 { format!("{}-acid", letter(hs[1])) } else { format!("{},{}-acid", letter(hs[0]), letter(hs[1])) };
                    return checked(d, format!("carbono{infixes}ic {l}"));
                }
                [(g, e)] => {
                    words.push(if uniform { g.clone() } else { after_letter(letter(*e), g) });
                    // (The hydrogen's letter only where the two atoms left are unlike.)
                    words.push(if ex == hs[0] { "hydrogen".to_string() } else { format!("{}-hydrogen", letter(hs[0])) });
                }
                [(g, e), (h, f)] if g == h => {
                    let w = ester_words(vec![g.clone(), h.clone()]);
                    let [w] = &w[..] else { return None };
                    let mut l = [*e, *f];
                    l.sort();
                    words.push(if uniform { w.clone() } else { format!("{},{}-{w}", letter(l[0]), letter(l[1])) });
                }
                _ => {
                    for w in ester_words(gs.iter().map(|g| g.0.clone()).collect()) {
                        let e = gs.iter().find(|g| bare(&g.0) == bare(&w))?.1;
                        words.push(if uniform { w } else { after_letter(letter(e), bare(&w)) });
                    }
                }
            }
            checked(d, format!("{} carbono{infixes}ate", words.join(" ")))
        }
        // A cyanide: "phenylcarbamothioyl cyanide", as "carbamoyl cyanide" (P-66.5.3).
        (Side::Hal(5, _), Side::N(_)) => {
            if ex == 8 {
                return None;
            }
            let n = name_part(d, &u, &all)?;
            let i = chalc_pair_infix(8, ex);
            let (h, w) = n.strip_suffix("carbamoyl cyanide").map(|h| (h, "carbamo")).or_else(|| n.strip_suffix("carbonyl cyanide").map(|h| (h, "carbo")))?;
            checked(d, format!("{h}{w}{i}yl cyanide"))
        }
        // The amides of the halogen acids: "N,N-dimethylcarbonochloridothioic amide".
        (Side::Hal(k, atoms), Side::N(n)) => {
            if *k > 3 || atom_in_ring(d, *n) {
                return None;
            }
            // (The amide of a sulfonic acid is senior: "N-carbonochloridoylmethanesulfonamide".)
            let of_sulfur = |a: usize| matches!(d.atoms[a].el, 16 | 34 | 52) && d.neighbors(a).iter().any(|&o| d.atoms[o].el == 8 && order(d, a, o) == 2) && d.neighbors(a).iter().any(|&c| d.atoms[c].el == 6);
            if !crate::smallacids::off() && d.neighbors(*n).into_iter().any(of_sulfur) {
                return None;
            }
            // (Beside another one it is named by its acetamide, which is senior to that.)
            let more = !crate::smallacids::off() && (0..d.atoms.len()).any(|c| c != d.neighbors(s.x)[0] && site_at(d, c).is_some_and(|o| matches!((&o.a, &o.b), (Side::Hal(..), Side::N(_)))));
            let name = if more {
                u.atoms[atoms[0]].el = 6;
                u.atoms[atoms[0]].hydrogens = None;
                let was = OFF.with(|x| x.replace(true));
                let name = name_part(d, &u, &all);
                OFF.with(|x| x.set(was));
                name?
            } else {
                without(d, &u, atoms)?
            };
            let h = name.strip_suffix(if more { "acetamide" } else { "formamide" })?;
            let mut parts = vec![HALIDES[*k].0.to_string()];
            if ex != 8 {
                parts.push(chalc_pair_infix(8, ex));
            }
            checked(d, format!("{h}{}ic amide", join_infixes("carbon", &parts)))
        }
        // Their esters: "O-phenyl carbonochloridothioate", "methyl carbonochloridate".
        (Side::Hal(k, atoms), Side::Y(y, Some(_))) => {
            let ey = d.atoms[*y].el;
            u.atoms[*y].el = 8;
            let several = *k < 4 && (0..d.atoms.len()).any(|c| c != d.neighbors(s.x)[0] && site_at(d, c).is_some());
            let name = if several {
                // (The acetate, which is senior to the ester of the other one.)
                u.atoms[atoms[0]].el = 6;
                u.atoms[atoms[0]].hydrogens = None;
                let was = OFF.with(|x| x.replace(true));
                let name = name_part(d, &u, &all);
                OFF.with(|x| x.set(was));
                name?
            } else {
                without(d, &u, atoms)?
            };
            let words = split_words(&name);
            let alkyl = match words[..] {
                [alkyl, "formate"] if !several => alkyl,
                [alkyl, "acetate"] if several => alkyl,
                _ => return None,
            };
            let mut parts = vec![HALIDES[*k].0.to_string()];
            let i = infix(&[ex, ey]);
            if !i.is_empty() {
                parts.push(i);
            }
            let alkyl = if ex == ey { alkyl.to_string() } else { after_letter(letter(ey), alkyl) };
            checked(d, format!("{alkyl} {}ate", join_infixes("carbon", &parts)))
        }
        _ => None,
    }
}

/// The name of `u`, a stand-in of `d`, without some of its atoms.
fn without(d: &Doc, u: &Doc, gone: &[usize]) -> Option<String> {
    let kept: Vec<usize> = (0..u.atoms.len()).filter(|i| !gone.contains(i)).collect();
    let v = u.extract(&crate::doc::Selection { atoms: kept.iter().copied().collect(), ..Default::default() });
    name_part(d, &v, &kept)
}

/// The infixes of the three chalcogens: "dithio", "trithio", "selenothio".
fn carbonic_infixes(v: &[u8]) -> String {
    let mut out = String::new();
    for (e, w) in [(34, "seleno"), (52, "telluro"), (16, "thio")] {
        match v.iter().filter(|&&x| x == e).count() {
            0 => {}
            1 => out += w,
            2 => out += &format!("di{w}"),
            _ => out += &format!("tri{w}"),
        }
    }
    out
}

/// The letters of `k` ester groups on different acids: "S,S′,S″" (P-67.1.3.2).
pub(crate) fn primed(letter: &str, k: usize) -> String {
    if crate::smallacids::off() {
        return vec![letter; k].join(",");
    }
    (0..k).map(|i| format!("{letter}{}", ["", "′", "″", "‴", "⁗"].get(i).copied().unwrap_or(""))).collect::<Vec<_>>().join(",")
}

/// Two or more carbamic acids alike on one centre: "dimethyl (ethane-1,2-diyl)dicarbamate",
/// "S,S′-diethyl (hexane-1,6-diyl)bis(carbamothioate)" (P-15.3). The centre is named by the
/// amides of acetic acid that have it.
fn several(d: &Doc, sites: &[Site]) -> Option<String> {
    let k = sites.len();
    if k > 4 {
        return None;
    }
    let mut u = d.clone();
    let mut gone: Vec<usize> = Vec::new();
    let mut alkyls: Vec<String> = Vec::new();
    let mut kind = None;
    for s in sites {
        let (Side::N(n), Side::Y(y, r)) = (&s.a, &s.b) else { return None };
        if atom_in_ring(d, *n) {
            return None;
        }
        let now = (d.atoms[s.x].el, d.atoms[*y].el, r.is_some());
        if *kind.get_or_insert(now) != now {
            return None;
        }
        u.atoms[s.x].el = 8;
        u.atoms[*y].el = 6;
        u.atoms[*y].hydrogens = None;
        if let Some(r) = r {
            alkyls.push(group_name(d, *y, *r)?);
            gone.extend(sides_of(d, *y, *r)?.1);
        }
    }
    let (ex, ey, esters) = kind?;
    if alkyls.iter().any(|a| *a != alkyls[0]) {
        return None;
    }
    let n = without(d, &u, &gone)?;
    let rest = n.strip_prefix(["", "", "N,N′-", "N,N′,N″-", "N,N′,N″,N‴-"][k])?;
    let (di, bis) = [("", ""), ("", ""), ("di", "bis"), ("tri", "tris"), ("tetra", "tetrakis")][k];
    let (head, unit) = match rest.strip_suffix(&format!("{di}acetamide")) {
        Some(h) => (h.to_string(), String::new()),
        None => {
            let (_, m, unit) = multiplied(rest)?;
            let head = rest.strip_suffix(&format!("({unit})")).or_else(|| rest.strip_suffix(&format!("[{unit}]"))).or_else(|| rest.strip_suffix(&format!("{{{unit}}}")))?;
            let on_n = unit.strip_suffix("acetamide")?.strip_prefix("N-")?;
            if m != k {
                return None;
            }
            (head.strip_suffix(bis)?.to_string(), on_n.to_string())
        }
    };
    let infix = if (ex, ey) == (8, 8) { String::new() } else { chalc_pair_infix(ex, ey) };
    let word = if infix.is_empty() { "carbam".to_string() } else { format!("carbamo{infix}") };
    let end = match (esters, ex == ey) {
        (true, _) => "ate".to_string(),
        (false, true) => "ic acid".to_string(),
        (false, false) => format!("ic {}-acid", letter(ey)),
    };
    let tail = if infix.is_empty() && unit.is_empty() { format!("{di}{word}{end}") } else { format!("{bis}{}", enclosed(&format!("{unit}{word}{end}"))) };
    let mut out = format!("{head}{tail}");
    if esters {
        let w = ester_words(alkyls);
        let [w] = &w[..] else { return None };
        let l = if ex == ey { String::new() } else { format!("{}-", primed(letter(ey), k)) };
        out = format!("{l}{w} {out}");
    }
    checked(d, out)
}

/// Two or more halides of carbamic acid alike on one centre, which are amides of the halogen acid:
/// "N,N′-(ethane-1,2-diyl)bis(N-methylcarbonochloridic amide)" (P-15.3, P-66.1.1.1.2.2). The centre
/// is named by the amides of acetic acid that have it.
fn several_halides(d: &Doc, sites: &[Site]) -> Option<String> {
    if crate::smallacids::off() || !(2..=4).contains(&sites.len()) {
        return None;
    }
    let mut u = d.clone();
    let mut kind = None;
    for s in sites {
        let (Side::Hal(h, atoms), Side::N(n)) = (&s.a, &s.b) else { return None };
        let now = (d.atoms[s.x].el, *h);
        if *h > 3 || atom_in_ring(d, *n) || *kind.get_or_insert(now) != now {
            return None;
        }
        u.atoms[s.x].el = 8;
        u.atoms[atoms[0]].el = 6;
        u.atoms[atoms[0]].hydrogens = None;
    }
    let (ex, h) = kind?;
    let n = name_part(d, &u, &(0..d.atoms.len()).collect::<Vec<_>>())?;
    let mut parts = vec![HALIDES[h].0.to_string()];
    if ex != 8 {
        parts.push(chalc_pair_infix(8, ex));
    }
    let amide = format!("{}ic amide", join_infixes("carbon", &parts));
    let (di, bis) = [("", ""), ("", ""), ("di", "bis"), ("tri", "tris"), ("tetra", "tetrakis")][sites.len()];
    if let Some(head) = n.strip_suffix(&format!("{di}acetamide")) {
        return checked(d, format!("{head}{bis}({amide})"));
    }
    let core = n.trim_end_matches([')', ']', '}']);
    let (marks, body) = (&n[core.len()..], core.strip_suffix("acetamide")?);
    (!marks.is_empty() && body.contains(bis)).then(|| checked(d, format!("{body}{amide}{marks}")))?
}

/// The esters of two or more alike carbamic acids with one group of several free valences:
/// "ethane-1,2-diyl bis(dimethylcarbamodithioate)" (P-65.6.3.3.2.2). The group is named by its
/// acetates, the acid by its methyl ester.
fn on_centre(d: &Doc, sites: &[Site]) -> Option<String> {
    let k = sites.len();
    if k > 4 {
        return None;
    }
    let mut u = d.clone();
    let mut gone: Vec<usize> = Vec::new();
    let mut kind = None;
    let mut acid: Option<String> = None;
    for s in sites {
        let ((Side::N(n), Side::Y(y, Some(r))), hal) = (match &s.a {
            Side::Hal(k, atoms) if *k < 4 => ((Side::N(atoms[0]), s.b.clone()), true),
            _ => ((s.a.clone(), s.b.clone()), false),
        }) else {
            return None;
        };
        let (n, y, r) = (&n, &y, &r);
        let now = (d.atoms[s.x].el, d.atoms[*y].el);
        if *kind.get_or_insert(now) != now {
            return None;
        }
        // The acid with a methyl group in place of the centre.
        let (_, far) = sides_of(d, *y, *r)?;
        // (All the acids on the one group: it is on the far side of every bond.)
        if sites.iter().any(|o| o.x != s.x && !far.contains(&o.x)) {
            return None;
        }
        let kept: Vec<usize> = (0..d.atoms.len()).filter(|i| *i == *r || !far.contains(i)).collect();
        let mut one = d.extract(&crate::doc::Selection { atoms: kept.iter().copied().collect(), ..Default::default() });
        let at = kept.iter().position(|i| i == r)?;
        one.atoms[at].hydrogens = None;
        let n1 = name_part(d, &one, &kept)?;
        let w = ["methyl ".to_string(), format!("{}-methyl ", letter(now.1))].iter().find_map(|m| n1.strip_prefix(m.as_str()).map(str::to_string)).filter(|w| w.ends_with("ate") && !w.contains(' '))?;
        if acid.as_ref().is_some_and(|a| *a != w) {
            return None;
        }
        acid = Some(w);
        u.atoms[s.x].el = 8;
        u.atoms[*y].el = 8;
        u.atoms[*n].el = 6;
        u.atoms[*n].hydrogens = None;
        if !hal {
            let c = d.neighbors(s.x)[0];
            gone.extend(sides_of(d, c, *n)?.1.into_iter().filter(|i| i != n));
        }
    }
    let (ex, ey) = kind?;
    if gone.iter().any(|g| sites.iter().any(|s| *g == s.x)) {
        return None;
    }
    let n = without(d, &u, &gone)?;
    let group = n.strip_suffix(["", "", " diacetate", " triacetate", " tetraacetate"][k])?;
    let l = if ex == ey { String::new() } else { format!("{}-", primed(letter(ey), k)) };
    let group = if l.is_empty() { group.to_string() } else { format!("{l}{}", enclosed(group)) };
    // ("dicarbon…" begins another acid's name.)
    let acid = acid?;
    let acids = if acid.starts_with("carbono") { format!("{}({acid})", ["", "", "bis", "tris", "tetrakis"][k]) } else { crate::salts::multiplied_anion(&acid, k) };
    checked(d, format!("{group} {acids}"))
}

/// The diamides of dicarbonic acid with replaced oxygens, the thiuram sulfides among them
/// (P-66.1.6.1): "N¹,N¹,N³,N³-tetramethyl-1,2,3-trithiodicarbonic diamide".
fn diamide_name(d: &Doc) -> Option<String> {
    // R₂N–C(=X)–: the carbon atom, X, the nitrogen atom, and the atom that joins the halves.
    let half = |c: usize| -> Option<(usize, usize, usize)> {
        let nb = d.neighbors(c);
        if d.atoms[c].el != 6 || nb.len() != 3 {
            return None;
        }
        let x = *nb.iter().find(|&&x| matches!(d.atoms[x].el, 8 | 16 | 34) && order(d, c, x) == 2 && d.neighbors(x).len() == 1)?;
        let n = *nb.iter().find(|&&n| d.atoms[n].el == 7 && order(d, c, n) == 1)?;
        let y = nb.into_iter().find(|&y| y != x && y != n)?;
        (matches!(d.atoms[y].el, 8 | 16 | 34) && d.neighbors(y).len() == 2 && !atom_in_ring(d, n)).then_some((x, n, y))
    };
    let halves: Vec<(usize, (usize, usize, usize))> = (0..d.atoms.len()).filter_map(|c| half(c).map(|h| (c, h))).collect();
    let [(c1, h1), (c2, h2)] = halves[..] else { return None };
    if d.fragments().len() != 1 || d.atoms.iter().any(|a| a.charge != 0) {
        return None;
    }
    // One atom between the halves, or two alike.
    let link = if h1.2 == h2.2 {
        chalc_word(d.atoms[h1.2].el, false)?
    } else if d.find_bond(h1.2, h2.2).is_some() && d.atoms[h1.2].el == d.atoms[h2.2].el {
        chalc_word(d.atoms[h1.2].el, true)?
    } else {
        return None;
    };
    let core = [c1, c2, h1.0, h1.1, h1.2, h2.0, h2.1, h2.2];
    let ends = |h: (usize, usize, usize), c: usize| -> Option<Vec<String>> { d.neighbors(h.1).into_iter().filter(|&r| r != c).map(|r| if d.atoms[r].el == 6 && order(d, h.1, r) == 1 && !core.contains(&r) { group_name(d, h.1, r) } else { None }).collect() };
    let (g1, g2) = (ends(h1, c1)?, ends(h2, c2)?);
    let (x1, x2) = (d.atoms[h1.0].el, d.atoms[h2.0].el);
    // Nothing senior elsewhere: groups of hydrocarbons and their halogen derivatives.
    if (0..d.atoms.len()).any(|i| !core.contains(&i) && !matches!(d.atoms[i].el, 6 | 9 | 17 | 35 | 53)) {
        return None;
    }
    let form = |x1: u8, g1: &[String], x2: u8, g2: &[String]| -> Option<(Vec<usize>, String)> {
        let mut items: Vec<(&str, usize)> = Vec::new();
        for (at, w) in [(1, chalc_word(x1, false)?), (2, link), (3, chalc_word(x2, false)?)] {
            if !w.is_empty() {
                items.push((w, at));
            }
        }
        let mut words: Vec<&str> = items.iter().map(|i| i.0).collect();
        words.sort();
        words.dedup();
        let front: Vec<String> = words
            .iter()
            .map(|w| {
                let at: Vec<String> = items.iter().filter(|i| i.0 == *w).map(|i| i.1.to_string()).collect();
                format!("{}-{}{w}", at.join(","), ["", "", "di", "tri"][at.len()])
            })
            .collect();
        let prefixes: Vec<(String, String)> = g1.iter().map(|g| ("N¹".to_string(), g.clone())).chain(g2.iter().map(|g| ("N³".to_string(), g.clone()))).collect();
        let mut prefixes = prefixes;
        for p in &mut prefixes {
            p.1 = marked(&p.1);
        }
        prefixes.sort_by(|p, q| crate::iupac::alpha_cmp(&p.1, &q.1).then(p.0.cmp(&q.0)));
        let groups = assemble_list(&prefixes, false);
        let sep = if groups.is_empty() || front.is_empty() { "" } else { "-" };
        let mut at: Vec<usize> = items.iter().map(|i| i.1).collect();
        at.sort();
        at.extend(prefixes.iter().map(|p| if p.0 == "N¹" { 1 } else { 3 }));
        Some((at, format!("{groups}{sep}{}dicarbonic diamide", front.join("-"))))
    };
    let best = [form(x1, &g1, x2, &g2)?, form(x2, &g2, x1, &g1)?].into_iter().min()?;
    checked(d, crate::iupac::nest_enclosures(&best.1))
}

/// An aminoguanidine with the double bond at the amino group, and with groups on it:
/// "N″-benzylidenecarbonohydrazonic diamide", N and N′ for the two amides, N″ for the hydrazone's
/// amino group (P-66.4.2.1).
fn hydrazonic_diamide_name(d: &Doc) -> Option<String> {
    if crate::smallacids::off() || d.fragments().len() != 1 || !balanced(d) {
        return None;
    }
    let nitrogen = |n: usize| d.atoms[n].el == 7 && d.atoms[n].charge == 0 && !atom_in_ring(d, n);
    let at = |c: usize| -> Option<[usize; 5]> {
        let nb = d.neighbors(c);
        if d.atoms[c].el != 6 || d.atoms[c].charge != 0 || nb.len() != 3 || atom_in_ring(d, c) || !nb.iter().all(|&n| nitrogen(n)) {
            return None;
        }
        let x = *nb.iter().find(|&&x| order(d, c, x) == 2)?;
        let amides: Vec<usize> = nb.into_iter().filter(|&n| n != x).collect();
        let far: Vec<usize> = d.neighbors(x).into_iter().filter(|&z| z != c).collect();
        let (&[a, b], &[z]) = (&amides[..], &far[..]) else { return None };
        let on = |n: usize, from: usize, most: u8| d.neighbors(n).into_iter().all(|r| r == from || order(d, n, r) == 1 && d.atoms[r].el != 7 || order(d, n, r) == 2 && most == 2 && d.atoms[r].el == 6);
        (nitrogen(z) && on(z, x, 2) && on(a, c, 1) && on(b, c, 1)).then_some([c, x, a, b, z])
    };
    let found: Vec<[usize; 5]> = (0..d.atoms.len()).filter_map(at).collect();
    let [[c, x, a, b, z]] = found[..] else { return None };
    // (Acids, their derivatives and other amides have the name.)
    if crate::iupac::has_amide_or_senior(d) {
        return None;
    }
    let groups_on = |n: usize, from: usize| -> Option<Vec<String>> {
        d.neighbors(n).into_iter().filter(|&r| r != from).map(|r| Some(crate::iupac::round_marks(if order(d, n, r) == 2 { ylidene_on_nitrogen(d, n, r)? } else { on_nitrogen(d, n, r)? }))).collect()
    };
    let (mut first, mut second, far) = (groups_on(a, c)?, groups_on(b, c)?, groups_on(z, x)?);
    if first.is_empty() && second.is_empty() && far.is_empty() {
        return None;
    }
    // The lower letter to the nitrogen atom with more groups, then to the group named first.
    let lead = |v: &[String]| v.iter().map(|g| bare(g).to_string()).min();
    if second.len() > first.len() || second.len() == first.len() && lead(&second) < lead(&first) {
        std::mem::swap(&mut first, &mut second);
    }
    let mut prefixes: Vec<(String, String)> = [("N", first), ("N′", second), ("N″", far)].into_iter().flat_map(|(l, v)| v.into_iter().map(move |g| (l.to_string(), g))).collect();
    prefixes.sort_by(|p, q| crate::iupac::alpha_cmp(&p.1, &q.1).then(p.0.cmp(&q.0)));
    let ez = crate::iupac::bond_descriptor(d, c, x).map(|l| format!("({l})-")).unwrap_or_default();
    checked(d, crate::iupac::nest_enclosures(&format!("{ez}{}carbonohydrazonic diamide", assemble_list(&prefixes, false))))
}

/// The reverse of `hydrazonic_diamide_name`.
fn hydrazonic_diamide(t: &str) -> Option<String> {
    let head = t.strip_suffix("carbonohydrazonic diamide")?.trim_end_matches('-');
    let mut on: [Vec<String>; 3] = Default::default();
    for (ls, text) in lettered(head) {
        let far = ls.len() == 1 && ls[0] == "n′′";
        let gs = groups(&text, Some(ls.len())).or_else(|| crate::iupac::group_fragments_marked(&text).filter(|g| far && g.len() == 1 && g[0].starts_with('=')))?;
        if ls.is_empty() || gs.len() != ls.len() {
            return None;
        }
        for (l, g) in ls.iter().zip(gs) {
            on[["n", "n′", "n′′"].iter().position(|w| w == l)?].push(format!("({g})"));
        }
    }
    (on.iter().all(|v| v.len() <= 2)).then(|| format!("C(=NN{})(N{})N{}", on[2].concat(), on[0].concat(), on[1].concat()))
}

/// The diesters and dihalides of carbonimidic acid (P-65.2.1.3): "dimethyl
/// N-cyanocarbonimidodithioate", "N-phenylcarbonimidoyl dichloride".
fn imidate_name(d: &Doc) -> Option<String> {
    if d.fragments().len() != 1 || !balanced(d) {
        return None;
    }
    let at = |c: usize| -> Option<(usize, [usize; 2])> {
        let nb = d.neighbors(c);
        if d.atoms[c].el != 6 || nb.len() != 3 || d.atoms[c].charge != 0 || atom_in_ring(d, c) {
            return None;
        }
        let x = *nb.iter().find(|&&x| d.atoms[x].el == 7 && d.atoms[x].charge == 0 && order(d, c, x) == 2)?;
        let ys: Vec<usize> = nb.into_iter().filter(|&y| y != x).collect();
        // (One of the two may be an acid group: "methyl hydrogen carbonimidate".)
        let half = ys.iter().any(|&y| d.neighbors(y).len() == 2) && !crate::smallacids::off();
        let kind = |y: usize| matches!(d.atoms[y].el, 8 | 16 | 34) && (d.neighbors(y).len() == 2 || half && d.atoms[y].charge == 0 && d.implicit_h(y) == 1) && order(d, c, y) == 1;
        let hal = |y: usize| matches!(d.atoms[y].el, 9 | 17 | 35 | 53);
        let amino = |y: usize| d.atoms[y].el == 7 && d.atoms[y].charge == 0 && order(d, c, y) == 1 && !atom_in_ring(d, y);
        (ys.iter().all(|&y| kind(y)) || ys.iter().any(|&y| hal(y)) && ys.iter().any(|&y| amino(y) || kind(y)) || ys.iter().all(|&y| crate::iupac::acyl_class_group(d, y, c).is_some())).then(|| (x, [ys[0], ys[1]]))
    };
    let found: Vec<(usize, (usize, [usize; 2]))> = (0..d.atoms.len()).filter_map(|c| at(c).map(|f| (c, f))).collect();
    let [(c, (x, ys))] = found[..] else { return None };
    if crate::iupac::beside_senior_acid(d, &[c, x, ys[0], ys[1]]) {
        return None;
    }
    // "N,N-dimethyl-N′-phenylcarbamimidoyl chloride".
    let at_hal = |y: usize| [35u8, 17, 9, 53].iter().position(|&e| e == d.atoms[y].el);
    let amino_group = |a: usize| d.atoms[a].el == 7 && !atom_in_ring(d, a) && d.neighbors(a).iter().all(|&r| order(d, a, r) == 1);
    if let [Some(n), Some(h)] = [ys.iter().find(|&&y| d.atoms[y].el == 7), ys.iter().find(|&&y| d.atoms[y].el != 7)] {
        let k = [35u8, 17, 9, 53].iter().position(|&e| e == d.atoms[*h].el)?;
        let mut prefixes: Vec<(String, String)> = Vec::new();
        for (l, a) in [("N", *n), ("N′", x)] {
            for r in d.neighbors(a).into_iter().filter(|&r| r != c) {
                if amino_group(r) || order(d, a, r) != 1 {
                    return None;
                }
                prefixes.push((l.to_string(), crate::iupac::round_marks(on_nitrogen(d, a, r)?)));
            }
        }
        prefixes.sort_by(|p, q| crate::iupac::alpha_cmp(&p.1, &q.1).then(p.0.cmp(&q.0)));
        let ez = crate::iupac::bond_descriptor(d, c, x).map(|l| format!("({l})-")).unwrap_or_default();
        return checked(d, crate::iupac::nest_enclosures(&format!("{ez}{}carbamimidoyl {}ide", assemble_list(&prefixes, false), HALIDES[k].0.trim_end_matches("id"))));
    }
    let on_n: Vec<usize> = d.neighbors(x).into_iter().filter(|&r| r != c).collect();
    // An amino group there makes a hydrazonic acid, whose groups are on that nitrogen atom.
    // (One with a double bond to carbon is a hydrazone of both: "dimethyl
    // N-benzylidenecarbonohydrazonodithioate".)
    let azine = |a: usize| !crate::smallacids::off() && d.atoms[a].el == 7 && d.atoms[a].charge == 0 && !atom_in_ring(d, a) && d.neighbors(a).iter().all(|&r| r == x && order(d, a, r) == 1 || d.atoms[r].el == 6 && order(d, a, r) == 2);
    let (holder, hydrazone) = match on_n[..] {
        [r] if amino_group(r) || azine(r) && order(d, x, r) == 1 => (r, true),
        [] => (x, false),
        [r] if order(d, x, r) == 1 => (x, false),
        _ => return None,
    };
    let mut prefixes: Vec<(String, String)> = Vec::new();
    for r in d.neighbors(holder).into_iter().filter(|&r| r != c && r != x) {
        prefixes.push(("N".to_string(), if order(d, holder, r) == 2 { crate::iupac::round_marks(ylidene_on_nitrogen(d, holder, r)?) } else { on_nitrogen(d, holder, r)? }));
    }
    prefixes.sort_by(|p, q| crate::iupac::alpha_cmp(&p.1, &q.1));
    let front = assemble_list(&prefixes, false);
    let base = if hydrazone { "carbonohydrazon" } else { "carbonimid" };
    let ez = crate::iupac::bond_descriptor(d, c, x).map(|l| format!("({l})-")).unwrap_or_default();
    if let [Some((k, _)), Some((l, _))] = ys.map(|y| crate::iupac::acyl_class_group(d, y, c)) {
        // A halogen and a pseudohalogen: the pseudohalogen is a part of the acid
        // ("N-methylcarbonazidimidoyl fluoride").
        let (k, l) = (k.min(l), k.max(l));
        let cand = if k < 4 && l >= 4 {
            let infix = crate::iupac::ACYL_CLASSES[l].1;
            format!("{ez}{front}carbon{}{infix}{}oyl {}", if infix.starts_with(['a', 'i']) { "" } else { "o" }, if hydrazone { "ohydrazon" } else { "imid" }, crate::iupac::ACYL_CLASSES[k].0)
        } else {
            format!("{ez}{front}{base}oyl {}", crate::iupac::acyl_class_words(&[k, l]))
        };
        return checked(d, crate::iupac::nest_enclosures(&cand));
    }
    // "ethyl N-hydroxycarbonochloridimidate": the halogen is a part of the acid.
    if let Some((h, y)) = [(ys[0], ys[1]), (ys[1], ys[0])].into_iter().find_map(|(h, y)| at_hal(h).map(|h| (h, y))) {
        let r = d.neighbors(y).into_iter().find(|&r| r != c).filter(|&r| d.atoms[r].el == 6)?;
        let infix = match d.atoms[y].el { 8 => "", 16 => "othio", _ => "oseleno" };
        let word = if hydrazone { "ohydrazon" } else { "imid" };
        return checked(d, crate::iupac::nest_enclosures(&format!("{} {ez}{front}carbono{}{word}{infix}ate", group_name(d, y, r)?, HALIDES[h].0)));
    }
    let mut gs: Vec<(String, u8)> = Vec::new();
    let mut acid: Option<u8> = None;
    for y in ys {
        let Some(r) = d.neighbors(y).into_iter().find(|&r| r != c) else {
            acid = Some(d.atoms[y].el);
            continue;
        };
        if d.atoms[r].el != 6 {
            return None;
        }
        gs.push((group_name(d, y, r)?, d.atoms[y].el));
    }
    gs.sort_by_key(|g| g.1);
    let (a, b) = match acid {
        Some(h) => (h.min(gs[0].1), h.max(gs[0].1)),
        None => (gs[0].1, gs[1].1),
    };
    let infix = if (a, b) == (8, 8) { String::new() } else { format!("o{}", chalc_pair_infix(a, b)) };
    let alkyls = if let Some(h) = acid {
        let (g, e) = &gs[0];
        if a == b { format!("{g} hydrogen") } else { format!("{} {}-hydrogen", after_letter(letter(*e), g), letter(h)) }
    } else if gs[0].0 == gs[1].0 {
        let w = ester_words(vec![gs[0].0.clone(), gs[1].0.clone()]);
        if a == b { w.join(" ") } else { format!("{},{}-{}", letter(a), letter(b), w.join(" ")) }
    } else {
        let words = ester_words(gs.iter().map(|g| g.0.clone()).collect());
        let words: Option<Vec<String>> = words.into_iter().map(|w| if a == b { Some(w) } else { gs.iter().find(|g| bare(&g.0) == bare(&w)).map(|g| after_letter(letter(g.1), bare(&w))) }).collect();
        words?.join(" ")
    };
    checked(d, crate::iupac::nest_enclosures(&format!("{alkyls} {ez}{front}{base}{infix}ate")))
}

fn chalc_word(el: u8, two: bool) -> Option<&'static str> {
    Some(match (el, two) {
        (8, false) => "",
        (16, false) => "thio",
        (34, false) => "seleno",
        (8, true) => "peroxy",
        (16, true) => "dithioperoxy",
        _ => return None,
    })
}

// ---------------------------------------------------------------- name to structure

/// The older words of these acids as the rules write them now: "dithiocarbamate" →
/// "carbamodithioate", "thiocarbamoyl" → "carbamothioyl", "chlorothionoformate" →
/// "carbonochloridothioate" with the letter O, "potassium ethyl xanthate" → "potassium O-ethyl
/// carbonodithioate".
pub(crate) fn older_words(name: &str) -> Option<String> {
    const WORDS: &[(&str, &str, &str)] = &[
        ("dithiocarbam", "carbamodithio", ""),
        ("thionothiolcarbam", "carbamodithio", ""),
        ("thionocarbam", "carbamothio", "O"),
        ("thiolocarbam", "carbamothio", "S"),
        ("thiolcarbam", "carbamothio", "S"),
        ("monothiocarbam", "carbamothio", ""),
        ("thiocarbam", "carbamothio", ""),
        ("diselenocarbam", "carbamodiseleno", ""),
        ("selenocarbam", "carbamoseleno", ""),
        ("trithiocarbon", "carbonotrithio", ""),
        ("dithiocarbon", "carbonodithio", ""),
        ("thionocarbon", "carbonothio", "O"),
        ("thiolcarbon", "carbonothio", "S"),
        ("thiocarbon", "carbonothio", ""),
        ("dithiocarbaz", "hydrazinecarbodithio", ""),
        ("thiocarbaz", "hydrazinecarbothio", ""),
        ("chlorodithioform", "carbonochloridodithio", ""),
        ("dithiochloroform", "carbonochloridodithio", ""),
        ("chlorothionoform", "carbonochloridothio", "O"),
        ("thionochloroform", "carbonochloridothio", "O"),
        ("chlorothiolform", "carbonochloridothio", "S"),
        ("thiolchloroform", "carbonochloridothio", "S"),
        ("chlorothioform", "carbonochloridothio", ""),
        ("thiochloroform", "carbonochloridothio", ""),
    ];
    let low = name.to_ascii_lowercase();
    if low.ends_with("semicarbazide") {
        return isothiosemicarbazide(name).or_else(|| semicarbazide(name));
    }
    if low.ends_with("urea") {
        return isothiourea(name);
    }
    if let Some(n) = imidocarbonate(name, &low) {
        return Some(n);
    }
    if !["thio", "xanthate", "seleno"].iter().any(|w| low.contains(w)) {
        return None;
    }
    if let Some(n) = xanthate(name, &low) {
        return Some(n);
    }
    let mut out = String::new();
    let mut said = "";
    let mut i = 0;
    while i < name.len() {
        let hit = WORDS.iter().find_map(|(w, new, l)| {
            let rest = low.get(i..)?.strip_prefix(w)?;
            // The ending: "-ate", "-ic acid", "-oyl"; "thiocarbonyl" and "thiocarbazone" are others.
            let (end, len) = [("ate", "ate"), ("ic", "ic"), ("oyl", "yl")].iter().find_map(|(e, to)| rest.starts_with(e).then_some((*to, e.len())))?;
            (end != "yl" || w.ends_with("carbam")).then(|| (format!("{new}{}{end}", if end == "ate" || end == "ic" || end == "yl" { "" } else { "o" }), w.len() + len, *l))
        });
        match hit {
            Some((new, len, l)) => {
                // "piperidinedithiocarbamate", "pyrrolidinedithiocarbamate": on the ring's nitrogen.
                let ring = [("pyrrolidine", "1"), ("piperidine", "1"), ("morpholine", "4"), ("piperazine", "1")].iter().find(|(r, _)| out.to_ascii_lowercase().trim_end_matches('-').ends_with(r));
                if let Some((_, at)) = ring.filter(|_| new.starts_with("carbamo")) {
                    out = format!("{}-{at}-{}", out.trim_end_matches('-'), new.replacen("carbamo", "carbo", 1));
                } else {
                    out.push_str(&new);
                }
                if !new.ends_with("yl") {
                    said = if l.is_empty() { said } else { l };
                }
                i += len;
            }
            None => {
                let c = name[i..].chars().next()?;
                out.push(c);
                i += c.len_utf8();
            }
        }
    }
    if out == name {
        return None;
    }
    // "S-benzyl hydrazinecarbodithioate": both atoms are sulfur, and no letter is needed.
    if out.ends_with("carbodithioate") && out.matches(' ').count() == 1 {
        if let Some(r) = out.strip_prefix("S-").or_else(|| out.strip_prefix("s-")) {
            out = r.to_string();
        }
    }
    // "ethyl thionocarbamate": the word says which atom has the group.
    if !said.is_empty() && out.contains(' ') && !["O-", "S-", "o-", "s-"].iter().any(|l| out.starts_with(l)) {
        out = format!("{said}-{out}");
    }
    Some(out)
}

/// The diesters of a thiocarbonic acid with every choice of letters its name leaves open:
/// "diphenyl carbonothioate" → "O,O-diphenyl carbonothioate", "O,S-diphenyl carbonothioate".
pub(crate) fn lettered_diesters(name: &str) -> Option<Vec<String>> {
    let (words, acid) = name.rsplit_once(' ')?;
    let low = acid.to_ascii_lowercase();
    if !(low.starts_with("carbono") && low.ends_with("ate")) || HALIDES.iter().any(|h| low.contains(h.0)) {
        return None;
    }
    let words = split_words(words);
    const TWO: [(&str, &str); 6] = [("O", "O"), ("O", "S"), ("S", "S"), ("O", "Se"), ("S", "Se"), ("Se", "Se")];
    Some(match words[..] {
        [w] => TWO.iter().map(|(a, b)| format!("{a},{b}-{w} {acid}")).collect(),
        [v, w] => TWO.iter().flat_map(|(a, b)| [format!("{a}-{v} {b}-{w} {acid}"), format!("{b}-{v} {a}-{w} {acid}")]).collect(),
        _ => return None,
    })
}

/// The usual words for a halogen acid of carbon, which the other languages write still: "methyl
/// carbonochloridate" as "methyl chloroformate", "N,N-dimethylcarbonochloridic amide" as
/// "dimethylcarbamoyl chloride".
pub(crate) fn usual_words(name: &str) -> String {
    // (And the acids of arsenic, "arsoric acid" and its salts and esters, as "arsenic acid".)
    for (w, usual) in [("arsoric acid", "arsenic acid"), ("arsorous acid", "arsenous acid"), ("arsorate", "arsenate"), ("arsorite", "arsenite")] {
        if let Some(h) = name.strip_suffix(w).filter(|h| h.is_empty() || h.ends_with(' ')) {
            return format!("{h}{usual}");
        }
    }
    for (w, usual) in [("carbonochloridate", "chloroformate"), ("carbonofluoridate", "fluoroformate"), ("carbonobromidate", "bromoformate"), ("carbonoiodidate", "iodoformate"), ("carbonocyanidate", "cyanoformate"), ("carbonazidate", "azidoformate"), ("carbonotrithioate", "trithiocarbonate")] {
        if let Some(h) = name.strip_suffix(w).filter(|h| h.ends_with(' ') && (w != "carbonotrithioate" || !h.contains("yl"))) {
            return format!("{h}{usual}");
        }
    }
    let Some(h) = name.strip_suffix("ic amide") else { return name.to_string() };
    for (_, (hal, end)) in HALIDES.iter().zip([("bromid", "bromide"), ("chlorid", "chloride"), ("fluorid", "fluoride"), ("iodid", "iodide")]) {
        for (infix, mid) in [("", "o"), ("othio", "othio")] {
            let Some(g) = h.strip_suffix(&format!("carbono{hal}{infix}")) else { continue };
            let two = g.strip_prefix("N,N-").map(str::to_string).or_else(|| match g.strip_prefix("N-")?.split_once("-N-") {
                Some((a, b)) => Some(format!("{a}{}", if b.starts_with(['(', '[', '{']) { b.to_string() } else { format!("({b})") })),
                None => g.strip_prefix("N-").map(str::to_string),
            });
            if let Some(g) = two.or_else(|| g.is_empty().then(String::new)) {
                return format!("{g}carbam{mid}yl {end}");
            }
        }
    }
    name.to_string()
}

/// "potassium ethyl xanthate", "potassium ethylxanthate", "S-benzyl O-ethyl xanthate".
fn xanthate(name: &str, low: &str) -> Option<String> {
    let h = low.strip_suffix("xanthate")?;
    let head = &name[..h.len()];
    let mut words = split_words(head);
    let last = words.pop()?.trim_end_matches('-');
    let lettered = |w: &str| ["o-", "s-", "O-", "S-"].iter().any(|l| w.starts_with(l));
    let last = if lettered(last) { last.to_string() } else { format!("O-{last}") };
    let mut out: Vec<String> = words.iter().map(|w| w.to_string()).collect();
    out.push(last);
    Some(format!("{} carbonodithioate", out.join(" ")))
}

/// What the acid's carbon atom has beside its chalcogens.
#[derive(Clone, Debug)]
enum On {
    /// A nitrogen atom with its groups, as SMILES.
    N(String),
    /// A halogen or pseudohalogen.
    Hal(&'static str),
    /// Nothing: carbonic acid.
    Bare,
}

/// An acid by the parts of its word: what is on the carbon atom and the chalcogens in place of
/// oxygen.
#[derive(Clone, Debug)]
struct Core {
    on: On,
    other: Vec<&'static str>,
    /// Groups of the acid's own word that belong to its ester: "n-phenyl-s-methylcarbamothioate".
    esters: Vec<Ester>,
}

/// The acid of a word without its ending: "phenylcarbamothio", "n,n-dimethylcarbamodithio",
/// "carbonochloridothio", "carbam". `open` leaves a place on the nitrogen atom.
fn core(word: &str, open: bool) -> Option<Core> {
    let (k, stem) = [("carbam", 6), ("carbon", 6)].iter().filter_map(|(w, n)| word.rfind(w).map(|k| (k, *n))).max()?;
    let carbamic = word[k..].starts_with("carbam");
    let (head, mut rest) = (&word[..k], &word[k + stem..]);
    let mut other: Vec<&'static str> = Vec::new();
    let mut hal = None;
    while !rest.is_empty() {
        rest = rest.strip_prefix('o').unwrap_or(rest);
        if rest.is_empty() {
            break;
        }
        if let Some((w, x)) = HALIDES.iter().find(|h| rest.starts_with(h.0)) {
            if hal.replace(*x).is_some() || carbamic {
                return None;
            }
            rest = &rest[w.len()..];
            continue;
        }
        let (m, r) = [("tri", 3), ("di", 2)].iter().find_map(|(w, m)| rest.strip_prefix(w).map(|r| (*m, r))).unwrap_or((1, rest));
        let (w, x) = [("thio", "S"), ("seleno", "[Se]"), ("telluro", "[Te]")].into_iter().find(|(w, _)| r.starts_with(w))?;
        other.extend(std::iter::repeat_n(x, m));
        rest = &r[w.len()..];
    }
    let mut on_n: Vec<String> = Vec::new();
    let mut esters: Vec<Ester> = Vec::new();
    for (ls, text) in lettered(head.trim_end_matches('-')) {
        if let ["s" | "o"] = ls.iter().map(String::as_str).collect::<Vec<_>>()[..] {
            if !esters.is_empty() {
                return None;
            }
            esters.extend(groups(&text, Some(1))?.into_iter().map(|g| (Some(if ls[0] == "s" { "S" } else { "O" }), Some(g))));
            continue;
        }
        if ls.iter().any(|l| l != "n") || ls.len() > 2 {
            return None;
        }
        // (The letter once for two groups, "n-diethyl", is an error of the paper's.)
        let gs = groups(&text, (ls.len() == 2).then_some(2))?;
        if !ls.is_empty() && gs.len() != ls.len() {
            return None;
        }
        on_n.extend(gs);
    }
    if on_n.len() + open as usize > 2 || on_n.iter().any(|g| g.is_empty() || g.starts_with(['=', '#']) || g.contains('.')) {
        return None;
    }
    let n = format!("N{}{}", on_n.iter().map(|g| format!("({g})")).collect::<String>(), if open { format!("({OPEN})") } else { String::new() });
    let on = match hal {
        // (The amides of the halogen acids carry the groups of the nitrogen atom in front.)
        Some(x) if head.is_empty() => On::Hal(x),
        Some(_) => return None,
        None if carbamic => On::N(n),
        None if head.is_empty() => On::Bare,
        None => return None,
    };
    let places = if matches!(on, On::Bare) { 3 } else { 2 };
    (other.len() <= places && esters.len() < 2).then_some(Core { on, other, esters })
}

/// One group of an ester: the letter it is cited with and its SMILES; none for hydrogen.
pub(crate) type Ester = (Option<&'static str>, Option<String>);

pub(crate) fn esters_of(word: &str) -> Option<Vec<Ester>> {
    for (l, x) in [("se", "[Se]"), ("te", "[Te]")] {
        if word == format!("{l}-hydrogen") {
            return Some(vec![(Some(x), None)]);
        }
        if let Some(r) = word.strip_prefix(&format!("{l}-")) {
            return Some(groups(bare(r), Some(1))?.into_iter().map(|g| (Some(x), Some(g))).collect());
        }
        for many in [format!("{l},{l}-"), format!("{l},{l}′-")] {
            if let Some(r) = word.strip_prefix(&many) {
                return Some(groups(r, Some(2))?.into_iter().map(|g| (Some(x), Some(g))).collect());
            }
        }
    }
    // "s,s′-diethyl": the primes count the acids of the compound.
    let plain;
    let word = match word.split_once('-') {
        Some((ls, r)) if ls.contains('′') && ls.chars().all(|c| matches!(c, 's' | 'o' | ',' | '′')) => {
            plain = format!("{}-{r}", ls.replace('′', ""));
            plain.as_str()
        }
        _ => word,
    };
    let at = |l: Option<char>| match l {
        Some('s') => Some("S"),
        Some(_) => Some("O"),
        None => None,
    };
    Some(ester_word(if word.starts_with(['(', '[', '{']) { bare(word) } else { word })?.into_iter().map(|(l, g)| (at(l), g)).collect())
}

impl Core {
    /// The acid with its groups in their places. What the name leaves without a group has a
    /// hydrogen atom in an acid; it is on the heavier atom where no letter says otherwise.
    /// `link` keeps one place for a bond of the caller's and begins the SMILES there.
    fn filled(&self, esters: &[Ester], acid: bool, link: bool) -> Option<String> {
        let singles = if matches!(self.on, On::Bare) { 2 } else { 1 };
        let mut pool: Vec<&'static str> = self.other.clone();
        pool.resize(singles + 1, "O");
        let mut put: Vec<(&'static str, Option<String>)> = Vec::new();
        let mut take = |x: &'static str, pool: &mut Vec<&'static str>| pool.iter().position(|p| *p == x).map(|k| pool.remove(k));
        for (l, g) in esters {
            if let Some(l) = l {
                put.push((take(l, &mut pool)?, g.clone()));
            }
        }
        for (_, g) in esters.iter().filter(|e| e.0.is_none() && e.1.is_some()) {
            // Without a letter the group's place must be the only one there is.
            if pool.iter().any(|p| *p != pool[0]) {
                return None;
            }
            put.push((pool.pop()?, g.clone()));
        }
        let mut hydrogens = esters.iter().filter(|e| e.0.is_none() && e.1.is_none()).count();
        let mut bridge = None;
        if link {
            if pool.iter().any(|p| *p != pool[0]) {
                return None;
            }
            bridge = Some(pool.pop()?);
        }
        let left = singles.checked_sub(put.len() + link as usize)?;
        if acid {
            hydrogens = left;
        }
        if hydrogens != left {
            return None;
        }
        const WEIGHT: [&str; 4] = ["O", "S", "[Se]", "[Te]"];
        pool.sort_by_key(|p| WEIGHT.iter().position(|w| w == p));
        for _ in 0..hydrogens {
            put.push((pool.pop()?, None));
        }
        let [x] = pool[..] else { return None };
        let side = |(a, g): &(&'static str, Option<String>)| match g {
            Some(g) => format!("({a}({g}))"),
            None if a.starts_with('[') => format!("([{}H])", &a[1..a.len() - 1]),
            None => format!("({a})"),
        };
        let sides: String = put.iter().map(side).collect();
        let on = match &self.on {
            On::N(n) => n.clone(),
            On::Hal(h) => h.to_string(),
            On::Bare => String::new(),
        };
        Some(match bridge {
            Some(y) => format!("{y}(C(={x})({on}){sides})"),
            None if on.is_empty() => format!("C(={x}){sides}"),
            None if matches!(self.on, On::N(_)) => format!("{on}(C(={x}){sides})"),
            None => format!("C(={x})({on}){sides}"),
        })
    }
}

/// The esters and halides of carbamimidic and carbonimidic acid: "ethyl
/// n,n′-dimethylcarbamimidothioate", "dimethyl n-cyanocarbonimidodithioate",
/// "n-phenylcarbonimidoyl dichloride", "n,n,n′-trimethylcarbamimidic fluoride".
fn imidic(t: &str) -> Option<String> {
    let mut words = split_words(t);
    let mut last = words.pop()?;
    let mut hal: Option<(&str, usize)> = None;
    const HAL: [(&str, &str); 6] = [("chloride", "Cl"), ("fluoride", "F"), ("bromide", "Br"), ("iodide", "I"), ("azide", "N=[N+]=[N-]"), ("cyanide", "C#N")];
    let mut second = None;
    if let (Some(b), Some(a)) = (HAL.iter().find(|h| h.0 == last), words.last().and_then(|w| HAL.iter().find(|h| h.0 == *w))) {
        second = Some(b.1);
        last = a.0;
        words.pop();
    }
    if let Some((h, n)) = HAL.iter().find_map(|(w, x)| match last.strip_suffix(w)? { "" => Some((*x, 1)), "di" => Some((*x, 2)), _ => None }) {
        hal = Some((h, n));
        last = words.pop()?;
        if !words.is_empty() {
            return None;
        }
    }
    // "carbonimid", "carbonohydrazon", "carbonochloridimid", "carbonochloridohydrazon".
    let find = |w: &str| last.rfind(w).map(|k| (k, k + w.len()));
    let mut on_acid: Option<&str> = None;
    let mut hydrazone = false;
    let (k, after) = find("carbamimid")
        .or_else(|| find("carbonimid"))
        .or_else(|| {
            hydrazone = true;
            find("carbonohydrazon").or_else(|| find("carbamohydrazon").filter(|_| !crate::smallacids::off()))
        })
        .or_else(|| {
            HALIDES.iter().find_map(|(w, g)| {
                on_acid = Some(*g);
                hydrazone = false;
                let o = if w.starts_with('a') { "" } else { "o" };
                find(&format!("carbon{o}{w}imid")).or_else(|| {
                    hydrazone = true;
                    find(&format!("carbon{o}{w}ohydrazon"))
                })
            })
        })?;
    let (head, rest) = (last[..k].trim_end_matches('-'), &last[after..]);
    let carbamic = last[k..].starts_with("carbam");
    let rest = if hal.is_some() { rest.strip_suffix("ic").or_else(|| rest.strip_suffix("oyl"))? } else { rest.strip_suffix("ate")? };
    let ys: Vec<&str> = match rest.strip_prefix('o').unwrap_or(rest) { "" => vec!["O", "O"], "thio" => vec!["O", "S"], "dithio" => vec!["S", "S"], "seleno" => vec!["O", "[Se]"], "diseleno" => vec!["[Se]", "[Se]"], _ => return None };
    let (mut amino, mut imino) = (Vec::new(), Vec::new());
    for (ls, text) in lettered(head) {
        // (A group with a double bond stands on the amino group of a hydrazone alone.)
        let amino_group = hydrazone && ls.len() == 1 && ls[0] == if carbamic { "n′" } else { "n" } && !crate::smallacids::off();
        let ylidene = || crate::iupac::group_fragments_marked(&text).filter(|g| amino_group && g.len() == 1 && g[0].starts_with('='));
        let gs = groups(&text, Some(ls.len().max(1))).or_else(ylidene)?;
        if gs.len() != ls.len().max(1) || gs.iter().any(|g| g.is_empty() || g.starts_with('=') && !amino_group || g.starts_with('#') || g.contains('.')) {
            return None;
        }
        for (i, g) in gs.into_iter().enumerate() {
            match ls.get(i).map(String::as_str) {
                Some("n′") if carbamic => imino.push(g),
                Some("n") | None if carbamic => amino.push(g),
                Some("n") | None => imino.push(g),
                Some("n′") if hydrazone => imino.push(g),
                _ => return None,
            }
        }
    }
    if amino.len() > 2 || imino.len() > 1 + hydrazone as usize {
        return None;
    }
    let on = |v: &[String]| v.iter().map(|g| format!("({g})")).collect::<String>();
    let c = format!("C(=N{}{})", if hydrazone { "N" } else { "" }, on(&imino));
    let n = if carbamic { format!("(N{})", on(&amino)) } else { String::new() };
    let one = carbamic || on_acid.is_some();
    if let Some((x, m)) = hal {
        if let Some(own) = on_acid {
            return (rest.is_empty() && m == 1).then(|| format!("{c}({own})({x})"));
        }
        if let Some(y) = second {
            return (rest.is_empty() && m == 1 && !carbamic).then(|| format!("{c}({x})({y})"));
        }
        return (rest.is_empty() && m == if carbamic { 1 } else { 2 }).then(|| format!("{c}{n}{}", format!("({x})").repeat(m)));
    }
    let mut esters: Vec<Ester> = Vec::new();
    for w in &words {
        esters.extend(esters_of(w)?);
    }
    let acids = esters.iter().filter(|e| e.1.is_none()).count();
    if acids > usize::from(!one && !crate::smallacids::off()) || esters.len() != if one { 1 } else { 2 } {
        return None;
    }
    let mut pool: Vec<&str> = if one { ys.into_iter().rev().take(1).collect() } else { ys };
    let mut put = String::new();
    esters.sort_by_key(|e| e.0.is_none());
    for (l, g) in &esters {
        let i = match l {
            Some(l) => pool.iter().position(|p| p == l)?,
            None if pool.iter().all(|p| *p == pool[0]) => 0,
            None => return None,
        };
        let y = pool.remove(i);
        put += &match g {
            Some(g) => format!("({y}({g}))"),
            None if y == "[Se]" => "([SeH])".to_string(),
            None => format!("({y})"),
        };
    }
    let own = on_acid.map(|g| format!("({g})")).unwrap_or_default();
    Some(format!("{c}{n}{own}{put}"))
}

/// "dimethyl N-cyanodithioimidocarbonate", "dimethyl cyanoimidodithiocarbonate" → "dimethyl
/// N-cyanocarbonimidodithioate"; "diphenyl N-cyanoimidocarbonate" → "… N-cyanocarbonimidate".
fn imidocarbonate(name: &str, low: &str) -> Option<String> {
    let mut hit = None;
    for imide in ["imido", "imino"] {
        for (old, new) in [
            (format!("dithio{imide}carbonate"), "carbonimidodithioate"),
            (format!("{imide}dithiocarbonate"), "carbonimidodithioate"),
            (format!("{imide}carbonodithioate"), "carbonimidodithioate"),
            (format!("{imide}carbonate"), "carbonimidate"),
        ] {
            if hit.is_none() && low.ends_with(&old) {
                hit = Some((low.len() - old.len(), new));
            }
        }
    }
    let (at, new) = hit?;
    let (esters, group) = name.get(..at)?.rsplit_once(' ')?;
    // ("S,S-dimethyl …dithio…": both atoms are sulfur.)
    let esters = if new.ends_with("dithioate") { esters.strip_prefix("S,S′-").or_else(|| esters.strip_prefix("S,S'-")).or_else(|| esters.strip_prefix("S,S-")).unwrap_or(esters) } else { esters };
    let group = group.trim_end_matches('-');
    let group = group.strip_prefix("N-").or_else(|| group.strip_prefix("n-")).unwrap_or(group);
    Some(if group.is_empty() { format!("{esters} {new}") } else { format!("{esters} N-{group}{new}") })
}

/// The numbers of a urea's atoms that stand outside brackets as letters: "1,3-dibenzyl-2-methyl"
/// as "n,n′-dibenzyl-s-methyl".
fn by_letters(t: &str, on_two: &str) -> String {
    let mut out = String::new();
    let (mut depth, mut i, mut begins) = (0i32, 0, true);
    while i < t.len() {
        let rest = &t[i..];
        let n = rest.find(|c: char| !(c.is_ascii_digit() || c == ',')).unwrap_or(rest.len());
        if depth == 0 && begins && n > 0 && rest[n..].starts_with('-') {
            let ls: Option<Vec<&str>> = rest[..n].split(',').map(|l| match l { "1" => Some("n"), "2" => Some(on_two), "3" => Some("n′"), _ => None }).collect();
            out += &ls.map_or(rest[..n].to_string(), |ls| ls.join(","));
            i += n;
            begins = false;
            continue;
        }
        let Some(c) = rest.chars().next() else { break };
        depth += i32::from("([{".contains(c)) - i32::from(")]}".contains(c));
        begins = c == '-';
        out.push(c);
        i += c.len_utf8();
    }
    out
}

/// "S-methylisothiourea", "2-ethyl-2-thiopseudourea", "1,3-diphenyl-2-methylisothiourea": the
/// esters of carbamimidothioic acid by their older names. (1 and 3 are the nitrogen atoms.)
fn isothiourea(name: &str) -> Option<String> {
    let low = name.to_lowercase().replace(['\'', '’'], "′");
    let low = if low.matches("-2-").count() + low.matches("2-").count() > 0 && ["1-", "3-", "1,", "3,"].iter().any(|p| low.contains(p)) { by_letters(&low, if low.contains("thio") { "s" } else { "o" }) } else { low };
    let (h, word) = [("isothiourea", "carbamimidothioate"), ("-2-thiopseudourea", "carbamimidothioate"), ("-s-thiopseudourea", "carbamimidothioate"), ("isoselenourea", "carbamimidoselenoate"), ("isourea", "carbamimidate"), ("pseudourea", "carbamimidate")].iter().find_map(|(w, new)| low.strip_suffix(w).map(|h| (h.trim_end_matches(['-', ' ']), *new)))?;
    let (mut on_y, mut on_n) = (Vec::new(), Vec::new());
    for (ls, text) in lettered(h) {
        match ls.iter().map(String::as_str).collect::<Vec<_>>()[..] {
            ["s" | "o"] => on_y.push(text),
            [] => on_y.push(text.strip_prefix("2-").or_else(|| text.strip_prefix("se-"))?.to_string()),
            _ => on_n.push(format!("{}-{text}", ls.join(",").replace('n', "N"))),
        }
    }
    let [y] = &on_y[..] else { return None };
    Some(format!("{y} {}{word}", on_n.join("-")))
}

/// "S-methylisothiosemicarbazide", "4-phenyl-S-benzylisothiosemicarbazide",
/// "S-methylthiosemicarbazide": the esters of hydrazinecarboximidothioic acid by their older
/// names, with the numbers of a semicarbazide.
fn isothiosemicarbazide(name: &str) -> Option<String> {
    if crate::smallacids::off() {
        return None;
    }
    let low = name.to_ascii_lowercase();
    let h = low.strip_suffix("isothiosemicarbazide").or_else(|| low.strip_suffix("thiosemicarbazide"))?;
    let head = name.get(..h.len())?.trim_end_matches(['-', ' ']);
    let head = head.strip_suffix("-3").unwrap_or(head);
    // The groups at the top of the name, each with its places.
    let mut pieces: Vec<(Vec<String>, String)> = Vec::new();
    let (mut depth, mut i, mut begins) = (0i32, 0, true);
    while i < head.len() {
        let rest = &head[i..];
        let n = rest.find(|c: char| !(matches!(c, '1' | '2' | '4' | ',' | 'S' | 's'))).unwrap_or(rest.len());
        if depth == 0 && begins && n > 0 && rest[n..].starts_with('-') {
            let places: Option<Vec<String>> = rest[..n].split(',').map(|l| match l { "1" => Some("2"), "2" => Some("1"), "4" => Some("N"), "s" | "S" => Some("S"), _ => None }.map(str::to_string)).collect();
            pieces.push((places?, String::new()));
            i += n + 1;
            begins = false;
            continue;
        }
        let c = rest.chars().next()?;
        depth += i32::from("([{".contains(c)) - i32::from(")]}".contains(c));
        begins = c == '-';
        pieces.last_mut()?.1.push(c);
        i += c.len_utf8();
    }
    let k = pieces.iter().position(|p| p.0 == ["S"])?;
    let ester = pieces.remove(k).1;
    if pieces.is_empty() {
        return Some(format!("{} hydrazinecarboximidothioate", ester.trim_end_matches('-')));
    }
    let groups: Vec<String> = pieces.iter().map(|(at, g)| format!("{}-{}", at.join(","), g.trim_end_matches('-'))).collect();
    Some(format!("{} {}hydrazine-1-carboximidothioate", ester.trim_end_matches('-'), groups.join("-")))
}

/// "4-phenylthiosemicarbazide", "1-acetyl-4-methyl-3-thiosemicarbazide": numbered along the
/// chain, N¹ the free end of the hydrazine; now "N-phenylhydrazine-1-carbothioamide".
fn semicarbazide(name: &str) -> Option<String> {
    let low = name.to_ascii_lowercase();
    let h = low.strip_suffix("semicarbazide")?;
    let (h, word) = match h.strip_suffix("thio") {
        Some(h) => (h, "carbothioamide"),
        None => (h.strip_suffix("seleno").unwrap_or(h), if h.ends_with("seleno") { "carboselenoamide" } else { "carboxamide" }),
    };
    let head = name[..h.len()].trim_end_matches('-');
    let head = head.strip_suffix("-3").unwrap_or(head);
    if head.is_empty() || !head.starts_with(|c: char| c.is_ascii_digit()) {
        return None;
    }
    let mut out = String::new();
    let mut depth = 0i32;
    let mut i = 0;
    let mut begins = true;
    while i < head.len() {
        let rest = &head[i..];
        let n = rest.find(|c: char| !(c.is_ascii_digit() || c == ',')).unwrap_or(rest.len());
        if depth == 0 && begins && n > 0 && rest[n..].starts_with('-') {
            let ls: Option<Vec<&str>> = rest[..n].split(',').map(|l| match l { "1" => Some("2"), "2" => Some("1"), "4" => Some("N"), _ => None }).collect();
            out += &ls?.join(",");
            i += n;
            begins = false;
            continue;
        }
        let c = rest.chars().next()?;
        depth += i32::from("([{".contains(c)) - i32::from(")]}".contains(c));
        begins = c == '-';
        out.push(c);
        i += c.len_utf8();
    }
    Some(format!("{out}hydrazine-1-{word}"))
}

/// The structure of one of these names, lower-cased.
pub(crate) fn structure(plain: &str) -> Option<Doc> {
    if !["carbam", "carbono", "carbonazid", "carbonimid", "thiuram", "dicarbonic"].iter().any(|w| plain.contains(w)) {
        return None;
    }
    let t = plain.replace(['\'', '’'], "′").replace('″', "′′");
    if t.ends_with("carbonohydrazonic diamide") && t.len() > 25 && !crate::smallacids::off() {
        return formats::parse_smiles(&hydrazonic_diamide(&t)?).ok();
    }
    // (Such a word may also be that of a group on the nitrogen atom of an ordinary acid:
    // "O-ethyl (carbamohydrazonoyl)carbamothioate".)
    let of_imide = ["carbamimid", "carbonimid", "carbonohydrazon", "carbamohydrazon"].iter().any(|w| t.contains(w)) || t.contains("carbon") && (t.contains("idimid") || t.contains("idohydrazon"));
    let smi = of_imide.then(|| imidic(&t)).flatten().or_else(|| diamide(&t)).or_else(|| smiles(&t))?;
    formats::parse_smiles(&smi).ok()
}

/// The end of an acid's word: "ate", "ic" and what follows it, with the letters of its
/// hydrogen atoms.
fn smiles(t: &str) -> Option<String> {
    let mut words = split_words(t);
    let mut last = words.pop()?;
    let mut hydrogens: Vec<Ester> = Vec::new();
    let mut acid = false;
    let mut class: Option<&'static str> = None;
    if let Some(ls) = last.strip_suffix("acid") {
        acid = true;
        if let Some(ls) = ls.strip_suffix('-') {
            for l in ls.split(',') {
                hydrogens.push((Some(match l { "o" => "O", "s" => "S", "se" => "[Se]", "te" => "[Te]", _ => return None }), None));
            }
        } else if !ls.is_empty() {
            return None;
        }
        last = words.pop()?;
    } else if last == "amide" || ["chloride", "fluoride", "bromide", "iodide", "azide", "cyanide"].contains(&last) {
        class = Some(match last { "amide" => "N", "chloride" => "Cl", "fluoride" => "F", "bromide" => "Br", "iodide" => "I", "azide" => "N=[N+]=[N-]", _ => "C#N" });
        last = words.pop()?;
    }
    // "n,n-dimethylcarbonochloridothioic amide", "dimethylcarbamothioic chloride".
    if let Some(class) = class {
        let body = last.strip_suffix("ic")?;
        if !words.is_empty() {
            return None;
        }
        let (n, hal, other) = if class == "N" {
            let k = body.rfind("carbon")?;
            let c = core(&body[k..], false)?;
            let On::Hal(h) = c.on else { return None };
            let On::N(n) = core(&format!("{}carbam", &body[..k]), false)?.on else { return None };
            (n, h, c.other)
        } else {
            let c = core(body, false)?;
            let On::N(n) = c.on else { return None };
            (n, class, c.other)
        };
        let x = match other[..] { [] => "O", [x] => x, _ => return None };
        return Some(format!("{n}(C(={x})({hal}))"));
    }
    let last = bare(last);
    // Several acids alike: "(ethane-1,2-diyl)bis(carbamodithioate)", "hexane-1,6-diyldicarbamate".
    let ending = |w: &str| -> Option<(String, bool, Vec<Ester>)> {
        let inside = split_words(w);
        let (w, a) = match inside[..] {
            [w] => (w, None),
            [w, a] => (w, Some(a)),
            _ => return None,
        };
        let mut hs = Vec::new();
        if let Some(ls) = a.map(|a| a.strip_suffix("acid")) {
            for l in ls?.trim_end_matches('-').split(',').filter(|l| !l.is_empty()) {
                hs.push((Some(match l { "o" => "O", "s" => "S", "se" => "[Se]", "te" => "[Te]", _ => return None }), None));
            }
        }
        let full = a.is_some();
        let body = if full || acid { w.strip_suffix("ic")? } else { w.strip_suffix("ate")? };
        Some((body.to_string(), full || acid, hs))
    };
    let many = multiplied(last).map(|(h, k, u)| (h.to_string(), k, u.to_string())).or_else(|| {
        [("dicarbamate", 2), ("dicarbamic", 2), ("biscarbamate", 2), ("tricarbamate", 3), ("tricarbamic", 3)].iter().find_map(|(w, k)| {
            let h = last.strip_suffix(w)?;
            (h.ends_with([')', ']', '}']) || ["diyl", "triyl", "ylene", "ylidene"].iter().any(|e| h.ends_with(e))).then(|| (h.to_string(), *k, w.trim_start_matches("di").trim_start_matches("tri").trim_start_matches("bis").to_string()))
        })
    });
    let mut esters: Vec<Ester> = Vec::new();
    if let Some((head, k, unit)) = many {
        let (body, acid, hs) = ending(&unit)?;
        // "1,4-phenylene bis(carbamic acid)": an acid has no ester group, so the word before is
        // what the nitrogen atoms are on.
        let head = match words[..] {
            [w] if acid && head.is_empty() && bare(&unit).ends_with(" acid") => {
                words.clear();
                bare(w).to_string()
            }
            _ => head,
        };
        if head.is_empty() {
            // "ethane-1,2-diyl bis(dimethylcarbamodithioate)": the group of the esters is one.
            let [w] = words[..] else { return None };
            let w = ["s,s-", "s,s′-", "o,o-", "o,o′-"].iter().find_map(|l| w.strip_prefix(l).map(|r| (r, &l[..1]))).unwrap_or((w, ""));
            let c = core(&body, false)?;
            let piece = if w.1.is_empty() { c.filled(&[], false, true)? } else { linked(&c, if w.1 == "s" { "S" } else { "O" })? };
            return hang(&centre(w.0, k)?, &vec![piece; k]);
        }
        for w in &words {
            esters.extend(esters_of(w)?);
        }
        let c = core(&body, true)?;
        // (Without a group of an ester it is the ion: "(ethane-1,2-diyl)bis(methylcarbamodithioate)".)
        let ion = !acid && esters.is_empty() && words.is_empty() && !c.other.is_empty() && !crate::smallacids::off();
        if !matches!(c.on, On::N(_)) || !((acid || ion) && esters.is_empty() || esters.len() == k) {
            return None;
        }
        // (Unlike groups could be on either acid of an unsymmetrical centre.)
        if esters.iter().any(|e| *e != esters[0]) {
            return None;
        }
        let open = format!("({OPEN})");
        let ps: Option<Vec<String>> = (0..k).map(|i| c.filled(if acid || ion { &hs } else { &esters[i..=i] }, acid || ion, false).map(|p| p.replacen(&open, "", 1))).collect();
        let whole = hang(&centre(&head, k)?, &ps?)?;
        if !ion {
            return Some(whole);
        }
        let mut d = formats::parse_smiles(&whole).ok()?;
        let end = |d: &Doc, i: usize| matches!(d.atoms[i].el, 16 | 34 | 52) && d.neighbors(i).len() == 1 && d.implicit_h(i) == 1 && d.neighbors(i).iter().any(|&c| d.atoms[c].el == 6 && d.neighbors(c).iter().any(|&x| x != i && CHALC.contains(&d.atoms[x].el) && order(d, c, x) == 2));
        let ends: Vec<usize> = (0..d.atoms.len()).filter(|&i| end(&d, i)).collect();
        if ends.len() != k {
            return None;
        }
        for i in ends {
            d.atoms[i].charge = -1;
            d.atoms[i].hydrogens = None;
        }
        return Some(formats::write_smiles(&d));
    }
    let body = if acid { last.strip_suffix("ic")? } else { last.strip_suffix("ate")? };
    for w in &words {
        esters.extend(esters_of(w)?);
    }
    // (The acids of oxygen alone are read by the general rules.)
    let c = core(body, false)?;
    esters.extend(c.esters.iter().cloned());
    if !acid && esters.is_empty() || acid && !esters.is_empty() {
        return None;
    }
    if c.other.is_empty() && !matches!(c.on, On::Hal(_)) {
        return None;
    }
    esters.extend(hydrogens);
    c.filled(&esters, acid, false)
}

/// The acid with a bond of the caller's on the atom named.
fn linked(c: &Core, y: &'static str) -> Option<String> {
    let mut left = c.other.clone();
    left.resize(2, "O");
    let k = left.iter().position(|x| *x == y)?;
    left.remove(k);
    let On::N(n) = &c.on else { return None };
    Some(format!("{y}(C(={})({n}))", left[0]))
}

/// The diamides of dicarbonic acid by the rules, and the thiuram sulfides: "tetramethylthiuram
/// disulfide", "n¹,n¹,n³,n³-tetraethyl-2-dithioperoxy-1,3-dithiodicarbonic diamide".
fn diamide(t: &str) -> Option<String> {
    let build = |n: &[Vec<String>; 2], x: [&str; 2], link: &str| -> Option<String> {
        if n.iter().any(|g| g.len() > 2) {
            return None;
        }
        let half = |g: &[String], x: &str| format!("C(={x})(N{})", g.iter().map(|g| format!("({g})")).collect::<String>());
        Some(format!("{}{link}{}", half(&n[0], x[0]).replacen("C(", "C(", 1), half(&n[1], x[1])))
    };
    let shared = |gs: Vec<String>| -> Option<[Vec<String>; 2]> {
        // Four groups, or two alike pairs.
        let [a, b, c, d] = <[String; 4]>::try_from(gs).ok()?;
        if a == b && b == c && c == d { Some([vec![a, b], vec![c, d]]) } else if a == c && b == d || a == d && b == c { Some([vec![a, b], vec![c, d]]) } else if a == b && c == d { Some([vec![a.clone(), c.clone()], vec![b, d]]) } else { None }
    };
    if let Some((head, class)) = t.split_once("thiuram") {
        let link = match class.trim_start() { "monosulfide" | "monosulphide" | "sulfide" => "S", "disulfide" | "disulphide" => "SS", "tetrasulfide" => "SSSS", "hexasulfide" => "SSSSSS", _ => return None };
        return build(&shared(groups(head.trim_end_matches(['-', ' ']), Some(4))?)?, ["S", "S"], link);
    }
    let mut s = t.strip_suffix("dicarbonic diamide")?;
    let mut at = [None::<&str>; 4];
    loop {
        let s0 = s;
        for (w, x, n) in [("trithio", "S", 3), ("dithioperoxy", "SS", 1), ("(dithioperoxy)", "SS", 1), ("dithio", "S", 2), ("thio", "S", 1), ("diseleno", "[Se]", 2), ("seleno", "[Se]", 1), ("peroxy", "OO", 1)] {
            let Some(h) = s.strip_suffix(w).and_then(|h| h.strip_suffix('-')) else { continue };
            let k = h.trim_end_matches(|c: char| matches!(c, '1' | '2' | '3' | ',')).len();
            let ls: Vec<usize> = h[k..].split(',').map(|l| l.parse().ok()).collect::<Option<_>>()?;
            if ls.len() != n || ls.iter().any(|&l| l >= at.len() || at[l].is_some() || x.len() > 1 && !x.starts_with('[') && l != 2) {
                return None;
            }
            for l in ls {
                at[l] = Some(x);
            }
            s = h[..k].trim_end_matches('-');
            break;
        }
        if s == s0 {
            break;
        }
    }
    let mut n = [Vec::new(), Vec::new()];
    let plain = ["n¹", "n1"].iter().fold(s.to_string(), |s, l| s.replace(&format!("{l},"), "n,").replace(&format!("{l}-"), "n-"));
    let plain = ["n³", "n3"].iter().fold(plain, |s, l| s.replace(&format!("{l},"), "n′,").replace(&format!("{l}-"), "n′-"));
    for (ls, text) in lettered(&plain) {
        let gs = groups(&text, Some(ls.len()))?;
        if gs.len() != ls.len() {
            return None;
        }
        for (l, g) in ls.iter().zip(gs) {
            match l.as_str() { "n" => n[0].push(g), "n′" => n[1].push(g), _ => return None }
        }
    }
    build(&n, [at[1].unwrap_or("O"), at[3].unwrap_or("O")], at[2].unwrap_or("O"))
}
