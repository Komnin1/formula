//! Salts and oxides by name, both ways.
//!
//! Name to structure: "sodium nitrate", "vanadium(V) oxide", "vanadium pentoxide", "copper(II)
//! sulfate pentahydrate", "sodium benzoate", "potassium hydrogen phthalate". A salt is drawn as
//! its ions; an oxide or halide of a non-metal, or of a metal in a state of +4 or more, as a
//! molecule (O=V(=O)–O–V(=O)=O).
//!
//! Structure to name: a drawing made of ions, or of an alkali or alkaline-earth metal bonded to
//! an acid's oxygen, is named as one salt; a molecule such as an oxide or halide is named from
//! its formula.

use crate::doc::{Doc, Selection};
use crate::elements;
use crate::formats;

/// Oxidation states of elements as cations and in oxides and halides. A metal with more than
/// one is named with it in Roman numerals ("iron(III)").
const STATES: &[(&str, &[i32])] = &[
    ("Li", &[1]), ("Be", &[2]), ("B", &[3]), ("C", &[2, 4]), ("N", &[1, 2, 3, 4, 5]),
    ("Na", &[1]), ("Mg", &[2]), ("Al", &[3]), ("Si", &[4]), ("P", &[3, 5]), ("S", &[4, 6]), ("Cl", &[1, 4, 7]),
    ("K", &[1]), ("Ca", &[2]), ("Sc", &[3]), ("Ti", &[2, 3, 4]), ("V", &[2, 3, 4, 5]), ("Cr", &[2, 3, 4, 6]),
    ("Mn", &[2, 3, 4, 7]), ("Fe", &[2, 3]), ("Co", &[2, 3]), ("Ni", &[2, 3]), ("Cu", &[1, 2]), ("Zn", &[2]),
    ("Ga", &[3]), ("Ge", &[4]), ("As", &[3, 5]), ("Se", &[4, 6]), ("Br", &[1]),
    ("Rb", &[1]), ("Sr", &[2]), ("Y", &[3]), ("Zr", &[4]), ("Nb", &[2, 4, 5]), ("Mo", &[4, 6]), ("Tc", &[4, 7]),
    ("Ru", &[3, 4, 8]), ("Rh", &[3, 4]), ("Pd", &[2, 4]), ("Ag", &[1]), ("Cd", &[2]), ("In", &[1, 3]), ("Sn", &[2, 4]),
    ("Sb", &[3, 5]), ("Te", &[4, 6]), ("I", &[5]),
    ("Cs", &[1]), ("Ba", &[2]), ("La", &[3]), ("Ce", &[3, 4]), ("Pr", &[3, 4]), ("Nd", &[3]), ("Pm", &[3]), ("Sm", &[2, 3]),
    ("Eu", &[2, 3]), ("Gd", &[3]), ("Tb", &[3, 4]), ("Dy", &[3]), ("Ho", &[3]), ("Er", &[3]), ("Tm", &[3]), ("Yb", &[2, 3]),
    ("Lu", &[3]), ("Hf", &[4]), ("Ta", &[5]), ("W", &[4, 6]), ("Re", &[4, 6, 7]), ("Os", &[4, 8]), ("Ir", &[3, 4]),
    ("Pt", &[2, 4]), ("Au", &[1, 3]), ("Hg", &[1, 2]), ("Tl", &[1, 3]), ("Pb", &[2, 4]), ("Bi", &[3, 5]), ("Po", &[2, 4]),
    ("Fr", &[1]), ("Ra", &[2]), ("Ac", &[3]), ("Th", &[4]), ("Pa", &[5]), ("U", &[4, 6]), ("Np", &[4]), ("Pu", &[4]), ("Am", &[3, 4]),
];

/// The oxidation states of an element (empty if it isn't in the table).
pub fn states(z: u8) -> &'static [i32] {
    STATES.iter().find(|(s, _)| elements::by_symbol(s) == Some(z)).map(|x| x.1).unwrap_or(&[])
}

/// Metals: named as cations, and ionic in their low states.
pub fn is_metal(z: u8) -> bool {
    crate::doc::is_metal_el(z) || matches!(z, 84 | 88)
}

/// Can be the cation of a salt named from its formula ("antimony(III) oxide"): metals, and
/// germanium and antimony.
pub fn cation_like(z: u8) -> bool {
    is_metal(z) || matches!(z, 32 | 51)
}

/// The element's name as used in compound names ("aluminium", "caesium").
pub fn element_name(z: u8) -> String {
    elements::ELEMENTS[z as usize].name.to_lowercase()
}

/// The cation's name: "sodium", "iron(III)".
pub fn cation_name(z: u8, q: i32) -> String {
    let st = states(z);
    if st.len() == 1 && st[0] == q {
        element_name(z)
    } else {
        format!("{}({})", element_name(z), roman(q))
    }
}

pub fn roman(q: i32) -> &'static str {
    ["0", "I", "II", "III", "IV", "V", "VI", "VII", "VIII"].get(q as usize).copied().unwrap_or("?")
}

/// Anions by name: (names, the first being the usual one; SMILES; charge).
const ANIONS: &[(&[&str], &str, i32)] = &[
    (&["oxide"], "[O-2]", 2),
    (&["peroxide"], "[O-][O-]", 2),
    (&["hydroxide"], "[OH-]", 1),
    (&["hydride"], "[H-]", 1),
    (&["fluoride"], "[F-]", 1),
    (&["chloride"], "[Cl-]", 1),
    (&["bromide"], "[Br-]", 1),
    (&["iodide"], "[I-]", 1),
    (&["sulfide", "sulphide"], "[S-2]", 2),
    (&["hydrogen sulfide", "hydrosulfide", "bisulfide"], "[SH-]", 1),
    (&["selenide"], "[Se-2]", 2),
    (&["telluride"], "[Te-2]", 2),
    (&["nitride"], "[N-3]", 3),
    (&["phosphide"], "[P-3]", 3),
    (&["azide"], "[N-]=[N+]=[N-]", 1),
    (&["cyanide"], "[C-]#N", 1),
    (&["cyanate"], "[O-]C#N", 1),
    (&["thiocyanate"], "[S-]C#N", 1),
    (&["nitrate"], "[O-][N+](=O)[O-]", 1),
    (&["nitrite"], "[O-]N=O", 1),
    (&["sulfate", "sulphate"], "[O-]S(=O)(=O)[O-]", 2),
    (&["hydrogen sulfate", "hydrogensulfate", "bisulfate"], "OS(=O)(=O)[O-]", 1),
    (&["sulfite", "sulphite"], "[O-]S(=O)[O-]", 2),
    (&["hydrogen sulfite", "hydrogensulfite", "bisulfite"], "OS(=O)[O-]", 1),
    (&["thiosulfate"], "[O-]S(=O)(=S)[O-]", 2),
    (&["disulfite", "metabisulfite"], "[O-]S(=O)S(=O)(=O)[O-]", 2),
    (&["peroxydisulfate", "persulfate"], "[O-]S(=O)(=O)OOS(=O)(=O)[O-]", 2),
    (&["phosphate", "orthophosphate"], "[O-]P(=O)([O-])[O-]", 3),
    (&["hydrogen phosphate", "hydrogenphosphate"], "OP(=O)([O-])[O-]", 2),
    (&["dihydrogen phosphate", "dihydrogenphosphate"], "OP(=O)(O)[O-]", 1),
    (&["diphosphate", "pyrophosphate"], "[O-]P(=O)([O-])OP(=O)([O-])[O-]", 4),
    (&["phosphonate", "phosphite"], "[O-][PH](=O)[O-]", 2),
    (&["carbonate"], "[O-]C(=O)[O-]", 2),
    (&["hydrogen carbonate", "hydrogencarbonate", "bicarbonate"], "OC(=O)[O-]", 1),
    (&["oxalate"], "[O-]C(=O)C(=O)[O-]", 2),
    (&["acetate"], "CC(=O)[O-]", 1),
    (&["formate"], "[O-]C=O", 1),
    (&["borate", "orthoborate"], "[O-]B([O-])[O-]", 3),
    (&["tetrafluoroborate"], "F[B-](F)(F)F", 1),
    (&["triiodide"], "I[I-]I", 1),
    (&["bis(trifluoromethanesulfonyl)azanide", "bis(trifluoromethanesulfonyl)imide", "triflimide"], "FC(F)(F)S(=O)(=O)[N-]S(=O)(=O)C(F)(F)F", 1),
    (&["trifluoromethanesulfonate", "triflate"], "[O-]S(=O)(=O)C(F)(F)F", 1),
    (&["aluminate"], "[O-][Al]=O", 1),
    (&["silicate", "metasilicate"], "[O-][Si](=O)[O-]", 2),
    (&["hexafluorosilicate"], "F[Si-2](F)(F)(F)(F)F", 2),
    (&["hexafluorophosphate"], "F[P-](F)(F)(F)(F)F", 1),
    (&["perchlorate"], "[O-]Cl(=O)(=O)=O", 1),
    (&["chlorate"], "[O-]Cl(=O)=O", 1),
    (&["chlorite"], "[O-]Cl=O", 1),
    (&["hypochlorite"], "[O-]Cl", 1),
    (&["perbromate"], "[O-]Br(=O)(=O)=O", 1),
    (&["bromate"], "[O-]Br(=O)=O", 1),
    (&["hypobromite"], "[O-]Br", 1),
    (&["periodate"], "[O-]I(=O)(=O)=O", 1),
    (&["iodate"], "[O-]I(=O)=O", 1),
    (&["permanganate"], "[O-][Mn](=O)(=O)=O", 1),
    (&["manganate"], "[O-][Mn](=O)(=O)[O-]", 2),
    (&["chromate"], "[O-][Cr](=O)(=O)[O-]", 2),
    (&["dichromate"], "[O-][Cr](=O)(=O)O[Cr](=O)(=O)[O-]", 2),
    (&["molybdate"], "[O-][Mo](=O)(=O)[O-]", 2),
    (&["tungstate"], "[O-][W](=O)(=O)[O-]", 2),
    (&["vanadate", "orthovanadate"], "[O-][V](=O)([O-])[O-]", 3),
    (&["arsenate"], "[O-][As](=O)([O-])[O-]", 3),
    (&["arsenite"], "[O-][As]([O-])[O-]", 3),
    (&["selenate"], "[O-][Se](=O)(=O)[O-]", 2),
    (&["selenite"], "[O-][Se](=O)[O-]", 2),
];

/// Anions of one atom that can also be bonded in a molecule: (name stem, symbol, bond order,
/// charge as an ion).
const ATOMIC: &[(&str, &str, u8, i32)] = &[
    ("oxide", "O", 2, 2),
    ("sulfide", "S", 2, 2),
    ("selenide", "Se", 2, 2),
    ("telluride", "Te", 2, 2),
    ("fluoride", "F", 1, 1),
    ("chloride", "Cl", 1, 1),
    ("bromide", "Br", 1, 1),
    ("iodide", "I", 1, 1),
];

/// Multiplying prefixes, longest first, with the shortened forms used before "oxide"
/// ("pentoxide", "monoxide", "tetroxide").
const MULT: &[(&str, u32)] = &[
    ("dodeca", 12), ("undeca", 11), ("deca", 10), ("dec", 10), ("nona", 9), ("non", 9), ("octa", 8), ("oct", 8),
    ("hepta", 7), ("hept", 7), ("hexa", 6), ("hex", 6), ("penta", 5), ("pent", 5), ("tetra", 4), ("tetr", 4),
    ("tri", 3), ("di", 2), ("mono", 1), ("mon", 1),
];

const HYDRATES: &[(&str, u32)] = &[
    ("monohydrate", 1), ("dihydrate", 2), ("trihydrate", 3), ("tetrahydrate", 4), ("pentahydrate", 5), ("hexahydrate", 6),
    ("heptahydrate", 7), ("octahydrate", 8), ("nonahydrate", 9), ("decahydrate", 10), ("dodecahydrate", 12), ("hydrate", 1),
];

/// Traditional names of cations: (name, symbol, charge).
const TRADITIONAL: &[(&str, &str, i32)] = &[
    ("ferrous", "Fe", 2), ("ferric", "Fe", 3), ("cuprous", "Cu", 1), ("cupric", "Cu", 2), ("stannous", "Sn", 2),
    ("stannic", "Sn", 4), ("plumbous", "Pb", 2), ("plumbic", "Pb", 4), ("mercurous", "Hg", 1), ("mercuric", "Hg", 2),
    ("cobaltous", "Co", 2), ("cobaltic", "Co", 3), ("chromous", "Cr", 2), ("chromic", "Cr", 3), ("manganous", "Mn", 2),
    ("nickelous", "Ni", 2), ("aurous", "Au", 1), ("auric", "Au", 3), ("cerous", "Ce", 3), ("ceric", "Ce", 4),
];

#[derive(Clone, Copy, Debug, PartialEq)]
enum Cat {
    Element(u8),
    Ammonium,
    /// An organic cation named by "-ium" ("1-methylpyridin-1-ium"): its SMILES and charge.
    Organic(&'static str, i32),
}

/// One cation word: what it is, how many (from "di", "tri"), and its charge if named.
#[derive(Clone, Copy, Debug)]
struct CatWord {
    cat: Cat,
    count: Option<u32>,
    q: Option<i32>,
}

fn element_by_name(w: &str) -> Option<u8> {
    let w = match w {
        "aluminum" => "aluminium",
        "cesium" => "caesium",
        "sulphur" => "sulfur",
        w => w,
    };
    (1..=95u8).find(|&z| element_name(z) == w)
}

fn roman_value(r: &str) -> Option<i32> {
    let r = r.trim();
    if let Some(n) = r.strip_suffix('+') {
        return n.parse().ok().filter(|v| (1..=8).contains(v));
    }
    ["i", "ii", "iii", "iv", "v", "vi", "vii", "viii"].iter().position(|x| *x == r).map(|i| i as i32 + 1)
}

/// "disodium", "iron(iii)", "ferric", "ammonium", "dinitrogen".
fn cation_word(w: &str) -> Option<CatWord> {
    // "iron(III)": a charge in Roman numerals; other brackets belong to an organic name.
    let (base, q) = match w.rsplit_once('(').and_then(|(b, r)| Some((b, roman_value(r.strip_suffix(')')?)?))) {
        Some((b, q)) => (b, Some(q)),
        None => (w, None),
    };
    if let Some(&(_, sym, tq)) = TRADITIONAL.iter().find(|(n, _, _)| *n == base) {
        return q.is_none().then(|| CatWord { cat: Cat::Element(elements::by_symbol(sym).unwrap()), count: None, q: Some(tq) });
    }
    let read = |b: &str| -> Option<Cat> {
        if b == "ammonium" {
            return Some(Cat::Ammonium);
        }
        element_by_name(b).filter(|&z| !matches!(z, 1 | 2 | 8 | 9 | 10 | 18 | 36 | 54 | 86)).map(Cat::Element)
    };
    if let Some(cat) = read(base) {
        return Some(CatWord { cat, count: None, q });
    }
    // An organic cation: "1-methylpyridin-1-ium", "1-ethyl-3-methyl-1H-imidazol-3-ium".
    if q.is_none() && base.ends_with("ium") && base.len() > 6 {
        if let Some((smi, charge)) = organic_cation(base) {
            return Some(CatWord { cat: Cat::Organic(smi, charge), count: None, q: Some(charge) });
        }
    }
    for &(p, n) in MULT {
        if let Some(cat) = base.strip_prefix(p).and_then(read) {
            // "mono" only in full ("monosodium glutamate"); "mon" is the form before "oxide".
            if n > 1 || p == "mono" {
                return Some(CatWord { cat, count: Some(n), q });
            }
        }
    }
    None
}

/// What the anion words name.
enum Anion {
    /// An ion from the table: SMILES and charge.
    Ion(&'static str, i32),
    /// One atom ("oxide", "pentoxide", "trichloride"): its row in `ATOMIC` and how many.
    Atomic(usize, Option<u32>),
    /// The anion of an organic acid or alcohol: the acid, the oxygens that can lose their
    /// hydrogen, and how many keep it ("hydrogen phthalate").
    Organic(Doc, Vec<usize>, u32),
}

fn anion_words(s: &str, orig: &str) -> Option<Anion> {
    for &(names, smi, q) in ANIONS {
        if names.contains(&s) {
            // Single atoms can also be bonded in a molecule ("vanadium(V) oxide").
            if let Some(i) = ATOMIC.iter().position(|a| a.0 == s) {
                return Some(Anion::Atomic(i, None));
            }
            return Some(Anion::Ion(smi, q));
        }
    }
    for &(p, n) in MULT {
        if let Some(rest) = s.strip_prefix(p) {
            // "pentoxide": the prefix's vowel is dropped before "oxide".
            for (i, a) in ATOMIC.iter().enumerate() {
                if rest == a.0 || (a.0 == "oxide" && rest == "xide" && p.ends_with('o')) {
                    return Some(Anion::Atomic(i, Some(n)));
                }
            }
        }
    }
    organic_anion(orig)
}

/// The acid (or alcohol) an organic anion comes from: "benzoate" → benzoic acid,
/// "hexanoate" → hexanoic acid, "phenolate" / "phenoxide" → phenol.
fn organic_anion(s: &str) -> Option<Anion> {
    let low = s.to_lowercase();
    let (keep, s) = if low.starts_with("dihydrogen ") {
        (2, &s[11..])
    } else if low.starts_with("hydrogen ") {
        (1, &s[9..])
    } else {
        (0, s)
    };
    let s_low = s.to_lowercase();
    if s.contains(' ') && !s.contains(',') && !s.contains('-') && !s.ends_with(" phosphate") && !s.ends_with(" sulfate") && !s.ends_with("phosphonate") {
        return None;
    }
    // N⁻ anions are read with their charge: "bis(trifluoromethanesulfonyl)azanide"; so are
    // anions named with "oxido" ("…[methyl(oxido)phosphoryl]acetamide").
    if (s_low.contains("oxido") || s_low.contains("sulfonato") || s_low.contains("phosphonato") || s_low.ends_with("azanide") || s_low.ends_with("uide") || s_low.contains("uida") || ring_ide(&s_low)) && keep == 0 {
        let d = formats::expand_labels(&crate::names::name_to_structure(s)?);
        return Some(Anion::Organic(d, Vec::new(), 0));
    }
    let mut acids: Vec<(String, bool)> = Vec::new();
    const ALKOXIDES: &[(&str, &str)] = &[
        ("methoxide", "methanol"), ("ethoxide", "ethanol"), ("propoxide", "propan-1-ol"), ("isopropoxide", "propan-2-ol"),
        ("butoxide", "butan-1-ol"), ("tert-butoxide", "2-methylpropan-2-ol"), ("t-butoxide", "2-methylpropan-2-ol"),
        ("phenoxide", "phenol"), ("benzyloxide", "phenylmethanol"),
    ];
    if let Some((_, alc)) = ALKOXIDES.iter().find(|(a, _)| *a == s_low) {
        acids.push((alc.to_string(), true));
    }
    if s_low == "tartrate" {
        acids.push(("tartaric acid".into(), false));
    }
    // A phosphoric monoester that keeps one H: "sodium methyl hydrogen phosphate" from methyl
    // dihydrogen phosphate.
    if let Some(head) = s.strip_suffix(" hydrogen phosphate").filter(|h| keep == 0 && !h.ends_with("di")) {
        if let Some(d) = crate::names::name_to_structure(&format!("{} dihydrogen phosphate", head)) {
            let d = formats::expand_labels(&d);
            let sites = acid_sites(&d, false);
            if sites.len() == 2 {
                return Some(Anion::Organic(d, sites, 1));
            }
        }
    }
    // Phosphoric esters' anions: "diethyl phosphate" from diethyl hydrogen phosphate.
    if let Some(head) = s.strip_suffix(" phosphate").filter(|h| !h.ends_with("hydrogen")) {
        acids.push((format!("{} hydrogen phosphate", head), false));
        acids.push((format!("{} dihydrogen phosphate", head), false));
    }
    // Sulfuric monoesters' anions: "propyl sulfate" from propyl hydrogen sulfate.
    if let Some(head) = s.strip_suffix(" sulfate").filter(|h| !h.ends_with("hydrogen")) {
        acids.push((format!("{} hydrogen sulfate", head), false));
    }
    // Phosphonic esters' anions: "ethyl methylphosphonate" from ethyl hydrogen methylphosphonate.
    if let Some((head, last)) = s.rsplit_once(' ').filter(|(h, l)| l.ends_with("phosphonate") && !h.ends_with("hydrogen")) {
        acids.push((format!("{} hydrogen {}", head, last), false));
    }
    if let Some(stem) = s.strip_suffix("olate") {
        acids.push((format!("{}ol", stem), true));
    }
    if let Some(stem) = s.strip_suffix("ate") {
        acids.push((format!("{}ic acid", stem), false));
    }
    if let Some(stem) = s.strip_suffix("ite") {
        acids.push((format!("{}ous acid", stem), false));
    }
    for (acid, alcohol) in acids {
        let Some(d) = crate::names::name_to_structure(&acid) else { continue };
        let d = formats::expand_labels(&d);
        let mut sites = if acid.ends_with("thiol") { acid_sites_of(&d, true, 16) } else { acid_sites(&d, alcohol) };
        // An "-olate" takes the H off the OH groups of the "-ol" suffix only, those on the
        // parent: "4-(hydroxymethyl)phenolate" keeps its CH₂OH.
        if alcohol && acid.ends_with("ol") && !acid.ends_with("thiol") && sites.len() > 1 {
            // The one O⁻ whose anion has this very name: "…-1,3-benzothiazol-4-olate".
            let named: Vec<usize> = sites
                .iter()
                .copied()
                .filter(|&o| {
                    let mut a = d.clone();
                    a.atoms[o].charge = -1;
                    crate::iupac::structure_to_name(&a).is_some_and(|n| n.eq_ignore_ascii_case(s))
                })
                .collect();
            if keep == 0 && named.len() == 1 {
                sites = named;
            } else if let Some((_, map)) = crate::iupac::structure_to_name_raw(&d) {
                let on_parent: Vec<usize> = sites.iter().copied().filter(|&o| d.neighbors(o).first().is_some_and(|c| map.contains_key(c))).collect();
                if !on_parent.is_empty() {
                    sites = on_parent;
                }
            }
        }
        if sites.len() > keep as usize {
            return Some(Anion::Organic(d, sites, keep));
        }
    }
    None
}

/// Oxygens whose hydrogen an acid gives up: O–H on a carbon, sulfur, phosphorus or other atom
/// that also carries a double-bonded oxygen (or, for an alcohol or phenol, any O–H on carbon).
fn acid_sites(d: &Doc, alcohol: bool) -> Vec<usize> {
    acid_sites_of(d, alcohol, elements::O)
}

/// As `acid_sites`, for S–H too: a thiol's ("ethoxy(sulfanylidene)methanethiolate").
fn acid_sites_of(d: &Doc, alcohol: bool, el: u8) -> Vec<usize> {
    let mut out = Vec::new();
    for i in 0..d.atoms.len() {
        let a = &d.atoms[i];
        if a.el != el || a.charge != 0 || d.implicit_h(i) != 1 || d.degree(i) != 1 {
            continue;
        }
        let Some(b) = d.bonds.iter().find(|b| b.a == i || b.b == i) else { continue };
        if b.order != 1 {
            continue;
        }
        let x = b.other(i);
        let oxo = d.bonds.iter().any(|c| (c.a == x || c.b == x) && c.order == 2 && matches!(d.atoms[c.other(x)].el, 8 | 16));
        let ok = if alcohol { d.atoms[x].el == elements::C && (!oxo || el == 16) } else { oxo && matches!(d.atoms[x].el, 5 | 6 | 15 | 16 | 33 | 34) };
        if ok {
            out.push(i);
        }
    }
    out
}

fn gcd(a: u32, b: u32) -> u32 {
    if b == 0 { a } else { gcd(b, a % b) }
}

/// A cation's SMILES and charge.
/// The SMILES and charge of an organic cation's name, kept for the rest of the program.
fn organic_cation(name: &str) -> Option<(&'static str, i32)> {
    static KEPT: std::sync::Mutex<Option<std::collections::HashMap<String, Option<(&'static str, i32)>>>> = std::sync::Mutex::new(None);
    if let Some(hit) = KEPT.lock().ok()?.get_or_insert_with(Default::default).get(name) {
        return *hit;
    }
    let found = crate::iupac::name_to_smiles(name).and_then(|smi| {
        let d = formats::parse_smiles(&smi).ok()?;
        let q: i32 = d.atoms.iter().map(|a| a.charge as i32).sum();
        (q > 0).then(|| (&*Box::leak(smi.into_boxed_str()), q))
    });
    KEPT.lock().ok()?.get_or_insert_with(Default::default).insert(name.to_string(), found);
    found
}

fn cation_smiles(c: Cat, q: i32) -> (String, i32) {
    match c {
        Cat::Organic(smi, q) => (smi.to_string(), q),
        Cat::Ammonium => ("[NH4+]".into(), 1),
        // Mercury(I) is the pair Hg₂²⁺.
        Cat::Element(80) if q == 1 => ("[Hg+][Hg+]".into(), 2),
        Cat::Element(z) => {
            let sym = elements::symbol(z);
            (if q == 1 { format!("[{}+]", sym) } else { format!("[{}+{}]", sym, q) }, q)
        }
    }
}

/// A binary compound as a molecule: `x` atoms of `z` with `y` atoms of the anion in `ATOMIC`.
/// One central atom carries them all (O=S(=O)=O, Cl[Ti](Cl)(Cl)Cl); two are joined through an
/// oxygen (O=V(=O)OV(=O)=O) or to each other (ClSSCl). None when no such structure fits the
/// element's usual valences.
fn molecule(z: u8, x: u32, a: usize, y: u32) -> Option<String> {
    let (_, lig, order, _) = ATOMIC[a];
    let m = format!("[{}]", elements::symbol(z));
    let bond = if order == 2 { "=" } else { "" };
    let branch = |k: u32| (0..k).map(|_| format!("({}{})", bond, lig)).collect::<String>();
    let (smi, used) = match (x, order) {
        (1, _) => (format!("{}{}", m, branch(y)), y * order as u32),
        (2, 2) if y % 2 == 1 => {
            let k = (y - 1) / 2;
            (format!("{}{}{}{}{}", m, branch(k), lig, m, branch(k)), 2 * k + 1)
        }
        (2, 1) if y % 2 == 0 => {
            let k = y / 2;
            (format!("{}{}{}{}", m, branch(k), m, branch(k)), k + 1)
        }
        _ => return None,
    };
    let v = elements::valences(z);
    if !v.is_empty() && !v.contains(&(used as i32)) {
        return None;
    }
    if is_metal(z) && order == 2 && x == 1 && y > 4 {
        return None;
    }
    Some(smi)
}

/// "sodium nitrate" → the salt's structure; None if the name isn't one of these.
pub fn name_to_structure(name: &str) -> Option<Doc> {
    formats::parse_smiles(&name_smiles(name)?).ok()
}

/// The SMILES of a salt, oxide or binary compound named in words.
pub fn name_smiles(name: &str) -> Option<String> {
    // "vanadium (V) oxide" → "vanadium(V) oxide"; other brackets ("(2E,4E)-") are kept.
    let mut s = name.split_whitespace().collect::<Vec<_>>().join(" ");
    let mut from = 0;
    while let Some(i) = s[from..].find(" (").map(|i| i + from) {
        let inner = s[i + 2..].split(')').next().unwrap_or("");
        if s[i + 2..].contains(')') && roman_value(&inner.to_lowercase()).is_some() {
            s.remove(i);
        }
        from = i + 1;
    }
    // Lower case for matching; the anion keeps its case for the acid's name ("(2E,4E)").
    let orig = s.strip_prefix("anhydrous ").or_else(|| s.strip_prefix("Anhydrous ")).unwrap_or(&s).to_string();
    let s = orig.to_lowercase();
    // Water of crystallisation.
    let (s, water) = match s.rsplit_once(' ').and_then(|(rest, w)| HYDRATES.iter().find(|h| h.0 == w).map(|h| (rest.to_string(), h.1))) {
        Some(x) => x,
        None => (s, 0),
    };
    let words: Vec<&str> = s.split(' ').collect();
    let owords: Vec<&str> = orig.split(' ').collect();
    for i in 1..words.len() {
        let Some(cats) = words[..i].iter().map(|w| cation_word(w)).collect::<Option<Vec<_>>>() else { break };
        let Some(an) = anion_words(&words[i..].join(" "), &owords[i..owords.len().min(words.len())].join(" ")) else { continue };
        if let Some(mut smi) = assemble(&cats, an) {
            for _ in 0..water {
                smi.push_str(".O");
            }
            return Some(smi);
        }
    }
    None
}

/// Join cations and anion in the right numbers.
fn assemble(cats: &[CatWord], an: Anion) -> Option<String> {
    // One element with a one-atom anion: an ionic solid or a molecule.
    if let (&[c], Anion::Atomic(a, ny)) = (cats, &an) {
        let Cat::Element(z) = c.cat else { return ionic(cats, &an) };
        let aq = ATOMIC[*a].3;
        let st = states(z);
        // Non-metals: one atom of the anion takes no prefix ("dichlorine oxide").
        let ny = &if ny.is_none() && c.count.is_some() && !cation_like(z) { Some(1) } else { *ny };
        // The state: named, worked out from the numbers, or the element's only one. With only
        // the anion counted ("vanadium pentoxide"), the state that needs the fewest atoms of
        // the element (V₂O₅).
        let q = match (c.q, c.count, ny) {
            (Some(q), _, _) => q,
            (None, Some(x), Some(y)) if (*y as i32 * aq) % x as i32 == 0 => *y as i32 * aq / x as i32,
            (None, None, Some(y)) => {
                let fits = |q: &&i32| (*y as i32 * aq) % **q == 0;
                match st.iter().filter(fits).min_by_key(|q| (*y as i32 * aq) / **q) {
                    Some(&q) => q,
                    None if st.is_empty() => *y as i32 * aq,
                    None => return None,
                }
            }
            (None, _, None) if st.len() == 1 => st[0],
            _ => return None,
        };
        if q <= 0 || (!st.is_empty() && is_metal(z) && !st.contains(&q) && c.q.is_some()) {
            return None;
        }
        let (x, y) = match (c.count, ny) {
            (Some(x), Some(y)) => (x, *y),
            (Some(x), None) => (x, (x as i32 * q / aq) as u32),
            (None, Some(y)) => ((*y as i32 * aq / q).max(1) as u32, *y),
            (None, None) => {
                let l = (q * aq) as u32 / gcd(q as u32, aq as u32);
                (l / q as u32, l / aq as u32)
            }
        };
        if x == 0 || y == 0 || x as i32 * q != y as i32 * aq {
            // Counts that don't balance ("nitrogen dioxide" is a radical): only as a molecule.
            if !is_metal(z) {
                return molecule(z, x, *a, y);
            }
            return None;
        }
        if !is_metal(z) || q >= 4 {
            if let Some(m) = molecule(z, x, *a, y) {
                return Some(m);
            }
            if !cation_like(z) {
                return None;
            }
        }
        // Mercury(I) comes in pairs, Hg₂²⁺.
        let units = if z == 80 && q == 1 { x.div_ceil(2) } else { x };
        let cat = CatWord { cat: c.cat, count: Some(units), q: Some(q) };
        return ionic(&[cat], &Anion::Atomic(*a, Some(y)));
    }
    ionic(cats, &an)
}

/// A salt drawn as its ions.
fn ionic(cats: &[CatWord], an: &Anion) -> Option<String> {
    // Every cation must be a metal (or ammonium) with a known charge.
    let mut cs: Vec<(String, i32, Option<u32>)> = Vec::new();
    for c in cats {
        let q = match c.cat {
            Cat::Ammonium => 1,
            Cat::Organic(_, q) => q,
            Cat::Element(z) => {
                if !cation_like(z) {
                    return None;
                }
                let st = states(z);
                match c.q {
                    Some(q) => q,
                    None if st.len() == 1 => st[0],
                    _ => return None,
                }
            }
        };
        let (smi, charge) = cation_smiles(c.cat, q);
        cs.push((smi, charge, c.count));
    }
    // The anion: its SMILES for a given charge (organic anions lose as many hydrogens as the
    // cations need, up to all of their acid groups).
    let organic = |n_minus: u32| -> Option<String> {
        let Anion::Organic(d, sites, _) = an else { return None };
        let mut d = d.clone();
        for &i in sites.iter().take(n_minus as usize) {
            d.atoms[i].charge = -1;
        }
        Some(formats::write_smiles(&d))
    };
    let (asmi, aq): (String, u32) = match an {
        Anion::Ion(smi, q) => (smi.to_string(), *q as u32),
        Anion::Atomic(a, _) => {
            let (_, sym, _, q) = ATOMIC[*a];
            (format!("[{}-{}]", sym, q).replace("-1]", "-]"), q as u32)
        }
        Anion::Organic(d0, sites, keep) => {
            // O⁻ already in the name ("…(4-oxidophenyl)propanoate") adds to the charge.
            let already: u32 = (-d0.atoms.iter().map(|a| a.charge as i32).sum::<i32>()).max(0) as u32;
            let full = sites.len() as u32 - keep;
            // "disodium succinate", "monosodium glutamate": the cations say how many go.
            let given: Option<u32> = if cs.len() == 1 { cs[0].2.map(|n| n * cs[0].1 as u32) } else { None };
            let n = match given {
                Some(n) if n <= full && n > 0 => n,
                Some(_) => return None,
                None => full,
            };
            (organic(n)?, n + already)
        }
    };
    // The fewest ions that balance: counts the name gives are kept.
    let mut best: Option<(Vec<u32>, u32)> = None;
    let given = cs.iter().any(|c| c.2.is_some());
    let max = if given { 1 } else { 6 };
    for k in 1..=max {
        let counts: Vec<u32> = cs.iter().map(|c| c.2.unwrap_or(1) * if cs.len() == 1 { k } else { 1 }).collect();
        let sum: u32 = counts.iter().zip(&cs).map(|(n, c)| n * c.1 as u32).sum();
        if sum % aq == 0 {
            best = Some((counts, sum / aq));
            break;
        }
    }
    if best.is_none() && cs.len() > 1 && !given {
        // Two kinds of cation: the smallest numbers of each that balance.
        'outer: for t in 2..=6u32 {
            for a in 1..t {
                let counts = vec![a, t - a];
                if cs.len() != 2 {
                    break 'outer;
                }
                let sum = counts[0] * cs[0].1 as u32 + counts[1] * cs[1].1 as u32;
                if sum % aq == 0 {
                    best = Some((counts, sum / aq));
                    break 'outer;
                }
            }
        }
    }
    let (counts, na) = best?;
    let mut parts: Vec<String> = Vec::new();
    for (c, n) in cs.iter().zip(counts) {
        for _ in 0..n {
            parts.push(c.0.clone());
        }
    }
    for _ in 0..na {
        parts.push(asmi.clone());
    }
    Some(parts.join("."))
}

// ---------------------------------------------------------------------------------------------
// Structure to name

/// Bonds from an alkali or alkaline-earth metal to oxygen, nitrogen, sulfur or a halogen are
/// ionic: drawn as bonds, they are taken apart into ions ("Na–O–C(=O)Ph" is sodium benzoate).
fn ionize(d: &Doc) -> Doc {
    let mut d = d.clone();
    let ionic_metal = |z: u8| matches!(elements::category(z), 2 | 3);
    let mut k = 0;
    while k < d.bonds.len() {
        let b = &d.bonds[k];
        let (a, c) = (b.a, b.b);
        let (m, x) = if ionic_metal(d.atoms[a].el) { (a, c) } else { (c, a) };
        if ionic_metal(d.atoms[m].el) && matches!(d.atoms[x].el, 7 | 8 | 9 | 16 | 17 | 34 | 35 | 52 | 53) && b.order == 1 {
            d.atoms[m].charge += 1;
            d.atoms[x].charge -= 1;
            d.bonds.remove(k);
        } else {
            k += 1;
        }
    }
    d
}

/// A salt's name from a drawing of its ions (and water of crystallisation): "sodium nitrate",
/// "iron(III) oxide", "sodium benzoate", "copper(II) sulfate pentahydrate". None when the
/// drawing isn't a salt.
pub fn structure_name(d: &Doc) -> Option<String> {
    let d = ionize(&formats::expand_labels(d));
    let frags = d.fragments();
    let part = |f: &Vec<usize>| d.extract(&Selection { atoms: f.iter().copied().collect(), ..Default::default() });
    let mut cations: Vec<String> = Vec::new();
    let mut anions: Vec<String> = Vec::new();
    let mut water = 0;
    let mut total = 0;
    for f in &frags {
        let q: i32 = f.iter().map(|&i| d.atoms[i].charge as i32).sum();
        total += q;
        let p = part(f);
        if q == 0 {
            if p.atoms.len() == 1 && p.atoms[0].el == elements::O && p.implicit_h(0) == 2 {
                water += 1;
                continue;
            }
            return None;
        }
        if q > 0 {
            cations.push(name_cation(&p, q)?);
        } else {
            anions.push(name_anion(&p, -q)?);
        }
    }
    if cations.is_empty() || anions.is_empty() || total != 0 {
        return None;
    }
    let distinct = |mut v: Vec<String>| {
        v.sort();
        v.dedup();
        v.join(" ")
    };
    let mut name = format!("{} {}", distinct(cations), distinct(anions));
    if water > 0 {
        let h = HYDRATES.iter().find(|h| h.1 == water && h.0 != "hydrate").map(|h| h.0)?;
        name = format!("{} {}", name, h);
    }
    Some(name)
}

fn name_cation(p: &Doc, q: i32) -> Option<String> {
    // An organic cation by its "-ium" name.
    if p.atoms.len() > 1 && p.atoms.iter().any(|a| a.el == elements::C) {
        return crate::iupac::structure_to_name(p).filter(|n| n.ends_with("ium"));
    }
    if p.atoms.len() == 1 {
        let z = p.atoms[0].el;
        if z == elements::N && p.implicit_h(0) == 4 {
            return Some("ammonium".into());
        }
        return cation_like(z).then(|| cation_name(z, q));
    }
    // Hydroxyazanium (hydroxylammonium), NH₃OH⁺.
    if q == 1 && same_ion(p, "O[NH3+]") {
        return Some("hydroxyazanium".into());
    }
    // Mercury(I): Hg₂²⁺.
    if p.atoms.len() == 2 && p.atoms.iter().all(|a| a.el == 80) && q == 2 {
        return Some("mercury(I)".into());
    }
    None
}

fn same_ion(p: &Doc, smi: &str) -> bool {
    let Ok(t) = formats::parse_smiles(smi) else { return false };
    let n = p.atoms.len();
    let all = |d: &Doc| crate::chem::atoms_formula(d, &(0..d.atoms.len()).collect::<Vec<_>>());
    n == t.atoms.len() && all(p) == all(&t) && crate::names::same_structure(p, &t)
}

/// The name of a lone organic anion, as a salt would have it ("…methanethiolate").
pub(crate) fn anion_name(p: &Doc) -> Option<String> {
    let q = -p.atoms.iter().map(|a| a.charge as i32).sum::<i32>();
    (q > 0 && p.atoms.iter().any(|a| a.el == elements::C)).then(|| name_anion(p, q)).flatten()
}

/// "…-1H-tetrazol-1-ide": a ring N⁻ anion.
fn ring_ide(n: &str) -> bool {
    n.strip_suffix("-ide").is_some_and(|h| h.ends_with(|c: char| c.is_ascii_digit()))
}

fn name_anion(p: &Doc, q: i32) -> Option<String> {
    for &(names, smi, aq) in ANIONS {
        if aq == q && same_ion(p, smi) {
            return Some(names[0].to_string());
        }
    }
    // An N⁻ anion: "bis(trifluoromethanesulfonyl)azanide".
    if q == 1 && p.atoms.iter().any(|a| matches!(a.el, 5 | 7) && a.charge == -1) {
        if let Some(n) = crate::iupac::structure_to_name(p).filter(|n| n.ends_with("azanide") || n.ends_with("uide") || n.contains("uida") || ring_ide(n)) {
            return Some(n);
        }
    }
    // An organic anion: the acid it comes from, by name.
    let mut acid = p.clone();
    let mut charged = 0;
    for a in &mut acid.atoms {
        if a.charge < 0 && matches!(a.el, 8 | 16) {
            charged += -a.charge as i32;
            a.charge = 0;
        }
    }
    if charged != q {
        return None;
    }
    let (iupac, trivial) = crate::names::structure_names(&acid);
    let pick = [iupac.as_deref(), trivial.as_deref()].into_iter().flatten().find(|n| n.ends_with(" acid")).map(str::to_string);
    // The charge must sit on the group the name turns into "-ate": a sulfonate's O on S, a
    // carboxylate's or phenolate's O on C ("sodium 4-sulfophenolate" is the phenol's salt).
    let on = match pick.as_deref() {
        Some(a) if a.ends_with("sulfonic acid") || a.ends_with("sulfinic acid") => 16,
        Some(a) if a.ends_with("phosphonic acid") || a.ends_with("phosphinic acid") => 15,
        _ => 6,
    };
    let adj = p.adjacency();
    // On an acid the O⁻ must be on its acid group (a carbon with C=O), not a phenol's O.
    let is_acid = pick.is_some();
    let acid_c = |j: usize| !is_acid || on != 6 || adj[j].iter().any(|&(k, bi)| p.bonds[bi].order == 2 && p.atoms[k].el == 8);
    if p.atoms.iter().enumerate().any(|(i, a)| a.charge < 0 && a.el == 8 && !adj[i].iter().all(|&(j, _)| p.atoms[j].el == on && acid_c(j))) {
        // Not the acid's anion: maybe a phenolate with its acid group kept ("2-carboxyphenolate").
        return if on == 6 { crate::iupac::structure_to_name(p).filter(|n| n.ends_with("ate") || n.contains("oxido") || n.contains("sulfonato") || n.contains("phosphonato")) } else { None };
    }
    let base = if let Some(a) = pick {
        if a == "tartaric acid" {
            "tartrate".to_string()
        } else if let Some(s) = a.strip_suffix("ic acid") {
            format!("{}ate", s)
        } else if let Some(s) = a.strip_suffix("ous acid") {
            format!("{}ite", s)
        } else {
            return None;
        }
    } else {
        match iupac.filter(|n| n.ends_with("ol")) {
            Some(alc) => format!("{}ate", alc),
            // An enolate named by its anion: "3-acetyl-6-methyl-2-oxo-2H-pyran-4-olate".
            None => crate::iupac::structure_to_name(p).filter(|n| n.ends_with("olate"))?,
        }
    };
    // Acid groups that keep their hydrogen: "hydrogen phthalate".
    let alcohol = base.ends_with("olate");
    let thiol = base.ends_with("thiolate") && p.atoms.iter().any(|a| a.charge < 0 && a.el == 16);
    // For an olate only the OH groups of the "-ol" suffix count: a "4-hydroxy…" prefix is no
    // acid hydrogen of the name ("…-4-olate", not "hydrogen …-4-olate").
    let suffix_ols = if base.ends_with("tetrolate") { 4 } else if base.ends_with("triolate") { 3 } else if base.ends_with("diolate") { 2 } else { 1 };
    let keep = if thiol {
        acid_sites_of(&acid, true, 16).len() as i32 - q
    } else if alcohol {
        (acid_sites(&acid, alcohol).len() as i32).min(suffix_ols) - q
    } else {
        acid_sites(&acid, alcohol).len() as i32 - q
    };
    Some(match keep {
        0 => base,
        1 => format!("hydrogen {}", base),
        2 => format!("dihydrogen {}", base),
        _ => return None,
    })
}

/// A molecule's formula written the way inorganic formulae are (the metal or less
/// electronegative element first): "V2O5", "SiO2", "TiCl4". None for organic compounds
/// (carbon bonded to carbon or hydrogen).
pub fn inorganic_formula(d: &Doc) -> Option<String> {
    for b in &d.bonds {
        let (x, y) = (d.atoms[b.a].el, d.atoms[b.b].el);
        if x == 6 && y == 6 {
            return None;
        }
    }
    for i in 0..d.atoms.len() {
        if d.atoms[i].el == 6 && d.implicit_h(i) > 0 {
            return None;
        }
        if d.atoms[i].el == 0 || d.atoms[i].label.is_some() {
            return None;
        }
    }
    let (f, q) = crate::chem::atoms_formula(d, &(0..d.atoms.len()).collect::<Vec<_>>());
    if q != 0 {
        return None;
    }
    const ORDER: [&str; 15] = ["B", "Si", "C", "As", "P", "N", "H", "Te", "Se", "S", "I", "Br", "Cl", "O", "F"];
    let rank = |z: u8| ORDER.iter().position(|s| elements::by_symbol(s) == Some(z)).map(|p| p + 200).unwrap_or(z as usize);
    let mut els: Vec<(u8, i32)> = f.into_iter().filter(|(_, n)| *n > 0).collect();
    els.sort_by_key(|(z, _)| if cation_like(*z) { *z as usize } else { rank(*z) });
    Some(els.iter().map(|(z, n)| if *n == 1 { elements::symbol(*z).to_string() } else { format!("{}{}", elements::symbol(*z), n) }).collect())
}
