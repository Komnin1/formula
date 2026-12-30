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
    (&["amide", "azanide"], "[NH2-]", 1),
    (&["dinitroazanide", "dinitramide"], "O=[N+]([O-])[N-][N+](=O)[O-]", 1),
    (&["carbonotrithioate", "trithiocarbonate"], "[S-]C(=S)[S-]", 2),
    (&["sulfamate", "amidosulfate"], "NS(=O)(=O)[O-]", 1),
    (&["chlorosulfamate"], "ClNS(=O)(=O)[O-]", 1),
    (&["hydride"], "[H-]", 1),
    (&["deuteride"], "[2H-]", 1),
    (&["tritide"], "[3H-]", 1),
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
    (&["phosphinate", "hypophosphite"], "[O-][PH2]=O", 1),
    (&["trioxidophosphate(3−)", "trioxidophosphate(3-)"], "[O-]P([O-])[O-]", 3),
    (&["hydrogen diphosphate", "hydrogendiphosphate"], "OP(=O)([O-])OP(=O)([O-])[O-]", 3),
    (&["triphosphate"], "[O-]P(=O)([O-])OP(=O)([O-])OP(=O)([O-])[O-]", 5),
    (&["phosphorochloridate"], "ClP(=O)([O-])[O-]", 2),
    (&["phosphorodichloridite"], "ClP(Cl)[O-]", 1),
    (&["phosphoramidite"], "NP([O-])[O-]", 2),
    (&["phosphorodithioate"], "[O-]P(=S)([O-])[S-]", 3),
    (&["hexafluoroantimonate"], "F[Sb-](F)(F)(F)(F)F", 1),
    (&["hexafluoroarsenate"], "F[As-](F)(F)(F)(F)F", 1),
    (&["tetrahydridoborate", "borohydride"], "[BH4-]", 1),
    (&["(²H₄)borohydride", "(²h₄)borohydride", "borodeuteride"], "[2H][B-]([2H])([2H])[2H]", 1),
    (&["tetrahydridoaluminate", "aluminium hydride", "aluminum hydride"], "[AlH4-]", 1),
    (&["tris(acetyloxy)hydridoborate", "triacetoxyborohydride"], "CC(=O)O[BH-](OC(C)=O)OC(C)=O", 1),
    (&["cyanotrihydridoborate", "cyanoborohydride"], "[BH3-]C#N", 1),
    (&["carbonate"], "[O-]C(=O)[O-]", 2),
    (&["hydrogen carbonate", "hydrogencarbonate", "bicarbonate"], "OC(=O)[O-]", 1),
    (&["oxalate"], "[O-]C(=O)C(=O)[O-]", 2),
    (&["acetate"], "CC(=O)[O-]", 1),
    (&["formate"], "[O-]C=O", 1),
    (&["borate", "orthoborate"], "[O-]B([O-])[O-]", 3),
    (&["tetrafluoroborate"], "F[B-](F)(F)F", 1),
    (&["triiodide"], "I[I-]I", 1),
    (&["tribromide"], "Br[Br-]Br", 1),
    (&["trichloride"], "Cl[Cl-]Cl", 1),
    (&["bis(trifluoromethanesulfonyl)azanide", "bis(trifluoromethanesulfonyl)imide", "triflimide", "bis(trifluoromethanesulfonyl)amide", "bis(trifluoromethylsulfonyl)amide", "bis(trifluoromethylsulfonyl)imide", "bis((trifluoromethyl)sulfonyl)amide", "bis((trifluoromethyl)sulfonyl)imide", "bis[(trifluoromethyl)sulfonyl]amide", "bis[(trifluoromethyl)sulfonyl]imide"], "FC(F)(F)S(=O)(=O)[N-]S(=O)(=O)C(F)(F)F", 1),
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
    (&["pertechnetate"], "[O-][Tc](=O)(=O)=O", 1),
    (&["perrhenate"], "[O-][Re](=O)(=O)=O", 1),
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
    cation_word_or_base(w, false)
}

/// With `basey`, the unaltered name of a base is taken for the cation it gives (P-77.1.3).
fn cation_word_or_base(w: &str, basey: bool) -> Option<CatWord> {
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
    if q.is_none() && base.len() > 6 && (base.ends_with("ium") || basey || base.trim_end_matches([')', ']', '}']).ends_with("ium")) {
        if let Some((smi, charge)) = organic_cation(base, basey) {
            return Some(CatWord { cat: Cat::Organic(smi, charge), count: None, q: Some(charge) });
        }
    }
    // An organic cation with a multiplying prefix: "bis(1H-imidazol-3-ium)",
    // "bis(tetramethylammonium)".
    // (In marks of any kind: "bis[4-(dimethylamino)pyridin-1-ium]".)
    for n in 2..=20usize {
        let Some(rest) = times(n, true).and_then(|p| base.strip_prefix(p)) else { continue };
        let Some(inner) = [('(', ')'), ('[', ']'), ('{', '}')].iter().find_map(|&(a, b)| rest.strip_prefix(a).and_then(|r| r.strip_suffix(b))) else { continue };
        let mut w = cation_word_or_base(inner, basey)?;
        w.count = Some(n as u32);
        return Some(w);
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
    /// hydrogen, and how many keep it ("hydrogen phthalate"). The first of them, as many as the
    /// last number says, are those the name's own suffix stands for: they alone are charged
    /// where the cations give no number ("sodium 3-carboxybenzene-1-sulfonate").
    Organic(Doc, Vec<usize>, u32, usize),
}

/// The places of a neutral compound that its name's suffix stands for, where a prefix names
/// others of the kind: the oxygen of "-ol" in "2-hydroxyethan-1-ol", the sulfur of "-thiol" in
/// "2-sulfanylbenzene-1-thiol", the S–O–H of "3-carboxybenzene-1-sulfonic acid". The name is read
/// once more with another suffix in its place, and the atoms that differ are the ones.
pub(crate) fn suffix_sites(name: &str, d: &Doc, sites: &[usize]) -> Option<Vec<usize>> {
    suffix_sites_with(name, d, sites, true)
}

/// As `suffix_sites`, for the reader of acid halides, which must not be asked for one itself.
pub(crate) fn suffix_sites_plain(name: &str, d: &Doc, sites: &[usize]) -> Option<Vec<usize>> {
    suffix_sites_with(name, d, sites, false)
}

/// The amide of an acid's name without its " acid": "3-carboxypentanedioic" gives
/// "3-carboxypentanediamide", "benzene-1,3-disulfonic" "benzene-1,3-disulfonamide".
fn amide_of(acid: &str) -> Option<String> {
    let ending = |w: &str, to: &str| acid.strip_suffix(w).map(|h| format!("{h}{to}"));
    ending("carboxylic", "carboxamide")
        .or_else(|| ending("sulfonic", "sulfonamide"))
        .or_else(|| ending("sulfinic", "sulfinamide"))
        .or_else(|| ["acetic", "acrylic", "propionic", "butyric", "salicylic", "nicotinic", "cinnamic"].iter().find_map(|w| ending(w, &format!("{}amide", w.strip_suffix("ic")?))))
        .or_else(|| ending("oic", "amide").filter(|_| !acid.ends_with("thioic") && !acid.ends_with("selenoic") && !acid.ends_with("telluroic")))
}

fn suffix_sites_with(name: &str, d: &Doc, sites: &[usize], halides: bool) -> Option<Vec<usize>> {
    const PREFIXES: &[&str] = &["hydroxy", "sulfanyl", "mercapto", "selanyl", "tellanyl", "carboxy", "sulfo", "sulfino", "oxal", "phosphono", "arsono"];
    // An acid of phosphorus, arsenic, antimony or boron: the places on that atom, whatever other
    // acid group is a prefix ("hydrogen (3-carboxypropyl)phosphonate").
    let bare = name.trim_end_matches([')', ']', '}']);
    let oxoacid = [("phosphon", 15u8), ("phosphin", 15), ("arson", 33), ("arsin", 33), ("stibon", 51), ("stibin", 51), ("boron", 5), ("borin", 5)].iter().find_map(|&(w, el)| {
        ["ic acid", "ous acid"].iter().any(|e| bare.strip_suffix(e).is_some_and(|h| h.ends_with(w))).then_some((w, el)).filter(|_| d.atoms.iter().any(|a| a.el == el))
    });
    if sites.len() < 2 || sites.len() > 8 || oxoacid.is_none() && !PREFIXES.iter().any(|p| name.contains(p)) {
        return None;
    }
    let mut other: Vec<(String, u8)> = Vec::new();
    if let Some((w, el)) = oxoacid {
        let centre = |i: usize| d.neighbors(i).first().copied().unwrap_or(i);
        let own: Vec<usize> = sites.iter().copied().filter(|&i| matches!(d.atoms[centre(i)].el, 5 | 15 | 33 | 51)).collect();
        let several = own.iter().any(|&i| centre(i) != centre(own[0]));
        // Two such atoms, of which the suffix may be only one ("[2-(phosphonooxy)ethyl]phosphonic
        // acid"): it is the one with the chlorine atoms in the chloride of that name.
        if several && el != 5 {
            let (head, marks) = name.split_at(bare.len());
            let chloride = format!("{}{}{marks}", head.strip_suffix("acid")?, if w.ends_with("on") { "dichloride" } else { "chloride" });
            if let Some(v) = places_of_halide(&chloride, 17, d, &own) {
                return Some(v);
            }
        }
        return (!own.is_empty() && own.len() < sites.len()).then_some(own);
    }
    if let Some(h) = name.strip_suffix(" acid") {
        other.extend(amide_of(h).map(|a| (a, 7)));
    }
    if let Some(h) = name.strip_suffix(" acid").filter(|_| halides) {
        for (acid, acyl) in [("ic", "yl"), ("oic", "oyl"), ("carboxylic", "carbonyl")] {
            let Some(stem) = h.strip_suffix(acid) else { continue };
            if acid == "ic" && !(stem.ends_with("sulfon") || stem.ends_with("sulfin") || stem.ends_with("acet")) {
                continue;
            }
            let many = if stem.ends_with("di") && acid != "ic" || stem.ends_with("disulfon") || stem.ends_with("disulfin") {
                "di"
            } else if stem.ends_with("tri") && acid != "ic" || stem.ends_with("trisulfon") || stem.ends_with("trisulfin") {
                "tri"
            } else {
                ""
            };
            other.push((format!("{stem}{acyl} {many}chloride"), 17));
        }
    } else if name.ends_with(" acid") {
    } else if let Some(h) = name.strip_suffix("thiol").or_else(|| name.strip_suffix("selenol")) {
        other.push((format!("{h}tellurol"), 52));
    } else if let Some(h) = name.strip_suffix("tellurol") {
        other.push((format!("{h}selenol"), 34));
    } else if let Some(h) = name.strip_suffix("phenol") {
        other.push((format!("{h}benzenetellurol"), 52));
    } else if let Some(h) = name.strip_suffix("ol") {
        other.push((format!("{h}tellurol"), 52));
        // The vowel that "-ol" drops: "ethan-1-ol", "but-2-en-1-ol".
        let at = h.rfind(|c: char| c.is_ascii_lowercase()).map(|i| i + 1)?;
        let (stem, loc) = h.split_at(at);
        other.push((format!("{stem}e{loc}tellurol"), 52));
    }
    other.into_iter().find_map(|(n, el)| places_of_halide(&n, el, d, sites))
}

/// Of the acid's sites, those that are the element `el` in the compound of the given name, which
/// is the acid's with another suffix ("…carbonyl chloride" for "…carboxylic acid").
fn places_of_halide(n: &str, el: u8, d: &Doc, sites: &[usize]) -> Option<Vec<usize>> {
    {
        let m = crate::names::name_to_structure(n)?;
        let m = formats::expand_labels(&m);
        if m.atoms.len() != d.atoms.len() {
            return None;
        }
        let count = |x: &Doc, e: u8| x.atoms.iter().filter(|a| a.el == e).count();
        let k = count(&m, el).checked_sub(count(d, el)).filter(|k| (1..=sites.len()).contains(k))?;
        // The other suffix can change the order of the groups at a centre, and so its letter:
        // where no choice agrees with its configuration, the one that agrees without it is it.
        let flat = |x: &Doc| {
            let mut x = x.clone();
            for b in &mut x.bonds {
                b.stereo = crate::doc::Stereo::None;
            }
            x
        };
        let bare = flat(&m);
        let mut without: Option<Vec<usize>> = None;
        for mask in 1u32..1 << sites.len() {
            if mask.count_ones() as usize != k {
                continue;
            }
            let set: Vec<usize> = (0..sites.len()).filter(|i| mask >> i & 1 == 1).map(|i| sites[i]).collect();
            let mut t = d.clone();
            for &i in &set {
                t.atoms[i].el = el;
                t.atoms[i].hydrogens = None;
            }
            if crate::names::same_structure(&t, &m) {
                return Some(set);
            }
            if without.is_none() && crate::names::same_structure(&flat(&t), &bare) {
                without = Some(set);
            }
        }
        without
    }
}

/// Usual names of the anions of amines, imides and phosphanes, which name an ion only behind a
/// cation: "potassium phthalimide", "lithium anilide". Formula gives the anion its own name.
const SALT_ANIONS: &[(&[&str], &str)] = &[
    (&["anilide", "phenylamide"], "[NH-]c1ccccc1"),
    (&["succinimide", "succinimidide"], "O=C1CCC(=O)[N-]1"),
    (&["maleimide"], "O=C1C=CC(=O)[N-]1"),
    (&["phthalimide", "phthalimidide"], "O=C1c2ccccc2C(=O)[N-]1"),
    (&["saccharin", "saccharinate"], "O=C1[N-]S(=O)(=O)c2ccccc12"),
    (&["2,2,6,6-tetramethylpiperidide", "tetramethylpiperidide"], "CC1(C)CCCC(C)(C)[N-]1"),
    (&["diphenylphosphide"], "c1ccccc1[P-]c1ccccc1"),
];

fn anion_words(s: &str, orig: &str) -> Option<Anion> {
    if let Some((_, smi)) = SALT_ANIONS.iter().find(|x| x.0.contains(&s)) {
        return Some(Anion::Ion(smi, 1));
    }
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

/// The indicated hydrogen of a name that has come in lower case, "1h,1′h-[2,2′-biindole]…",
/// with its capital again.
fn capital_hydrogen(s: &str) -> String {
    let c: Vec<char> = s.chars().collect();
    let locant = |k: usize| {
        let mut j = k;
        while j > 0 && matches!(c[j - 1], '′' | '″' | '‴' | '\'') {
            j -= 1;
        }
        if j > 1 && matches!(c[j - 1], 'a'..='g') && c[j - 2].is_ascii_digit() {
            j -= 1;
        }
        j > 0 && c[j - 1].is_ascii_digit()
    };
    (0..c.len()).map(|k| if c[k] == 'h' && matches!(c.get(k + 1), Some(',' | '-' | ')')) && locant(k) { 'H' } else { c[k] }).collect()
}

/// The acid (or alcohol) an organic anion comes from: "benzoate" → benzoic acid,
/// "hexanoate" → hexanoic acid, "phenolate" / "phenoxide" → phenol.
fn organic_anion(s: &str) -> Option<Anion> {
    // ("ethane-1,2-bis(olate)" is read as "ethane-1,2-diolate", P-72.2.2.2.2.)
    let plain = capital_hydrogen(&crate::iupac::ion_suffix_plain(s));
    let s: &str = &plain;
    let low = s.to_lowercase();
    // ("sodium trihydrogen (4-amino-1-hydroxybutane-1,1-diyl)bis(phosphonate)")
    let kept = |n: usize| low.strip_prefix(crate::rules::MULT.get(n).copied()?)?.strip_prefix("hydrogen ").map(|r| (n as u32, low.len() - r.len()));
    let (keep, s) = match (2..=8).rev().find_map(kept).or_else(|| low.strip_prefix("hydrogen ").map(|r| (1, low.len() - r.len()))) {
        Some((n, from)) if low.len() == s.len() => (n, &s[from..]),
        _ => (0, s),
    };
    let s_low = s.to_lowercase();
    // The anion of an acid ester, "ethyl butanedioate" in "sodium ethyl butanedioate"
    // (P-65.6.3.2.3): the ester that keeps its last hydrogen, "ethyl hydrogen butanedioate".
    if keep == 0 && !s_low.ends_with(" phosphate") && !s_low.ends_with(" sulfate") && !s_low.ends_with("phosphonate") {
        if let Some((head, last)) = s.rsplit_once(' ').filter(|(h, l)| (l.to_lowercase().ends_with("ate") || l.eq_ignore_ascii_case("sulfite")) && !h.to_lowercase().ends_with("hydrogen")) {
            if let Some(d) = crate::names::name_to_structure(&format!("{head} hydrogen {last}")) {
                let d = formats::expand_labels(&d);
                // ("O-ethyl hydrogen carbonodithioate": the hydrogen atom is on sulfur.)
                let sites = [8u8, 16, 34, 52].into_iter().map(|e| acid_sites_of(&d, false, e)).find(|v| !v.is_empty()).unwrap_or_default();
                // (An ester, in one piece and with no charge: "sodium carbonate" after another
                // cation is no ester of sodium.)
                if sites.len() == 1 && d.atoms.iter().all(|a| a.charge == 0 && !is_metal(a.el)) {
                    let n = sites.len();
                    return Some(Anion::Organic(d, sites, 0, n));
                }
            }
        }
    }
    if s.contains(' ') && !s.contains(',') && !s.contains('-') && !s.ends_with(" phosphate") && !s.ends_with(" sulfate") && !s.ends_with("phosphonate") {
        return None;
    }
    // (Two of an anion are counted, not read as one: "bis(dinitroazanide)".)
    if s.ends_with([')', ']', '}']) && counted_anion(s).is_some_and(|(_, one)| hydride_anion(one)) {
        return None;
    }
    // N⁻ anions are read with their charge: "bis(trifluoromethanesulfonyl)azanide"; so are
    // anions named with "oxido" ("…[methyl(oxido)phosphoryl]acetamide").
    if (["silanolate", "germanolate", "stannanolate"].iter().any(|w| s_low.ends_with(w)) || s_low.contains("oxido") || s_low.contains("sulfonato") || s_low.contains("sulfinato") || s_low.contains("phosphonato") || s_low.ends_with("fluoridodithioate") || hydride_anion(&s_low)) && keep == 0 {
        let d = formats::expand_labels(&crate::names::name_to_structure(s)?);
        return Some(Anion::Organic(d, Vec::new(), 0, 0));
    }
    if s_low.ends_with("aminoxide") {
        return Some(Anion::Organic(formats::expand_labels(&crate::ionwords::read(s)?), Vec::new(), 0, 0));
    }
    // The hydroxy groups of a multiplied name have all lost their hydrogen:
    // "4,4′-(propane-2,2-diyl)diphenolate" is read with its charges.
    if keep == 0 && s_low.trim_end_matches([')', ']', '}']).ends_with("olate") && multiplied_units(s) > 1 {
        let charge = |d: &Doc| d.atoms.iter().map(|a| a.charge as i32).sum::<i32>();
        if let Some(d) = crate::names::name_to_structure(s).map(|d| formats::expand_labels(&d)).filter(|d| charge(d) <= -2 && d.fragments().len() == 1) {
            return Some(Anion::Organic(d, Vec::new(), 0, 0));
        }
    }
    // Ascorbic acid gives up the hydrogen of its 3-hydroxy group, which its name does not say.
    if keep == 0 && matches!(s_low.as_str(), "ascorbate" | "l-ascorbate") {
        return Some(Anion::Organic(formats::parse_smiles("C([C@@H]([C@@H]1C(=C(C(=O)O1)O)[O-])O)O").ok()?, Vec::new(), 0, 0));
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
                return Some(Anion::Organic(d, sites, 1, 2));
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
        // A thio acid's anion: the acid with its hydrogen on the sulfur, "ethanethioate" from
        // "ethanethioic S-acid" (P-65.6.2.1).
        for (infix, letter) in [("thio", "S"), ("seleno", "Se"), ("telluro", "Te")] {
            if stem.ends_with(infix) {
                acids.push((format!("{stem}ic {letter}-acid"), false));
            }
        }
    }
    // A thio suffix set off in parentheses: "propane(dithioate)" from "propane(dithioic acid)".
    if let Some(stem) = s.strip_suffix("ate)") {
        acids.push((format!("{}ic acid)", stem), false));
    }
    if let Some(stem) = s.strip_suffix("ite") {
        acids.push((format!("{}ous acid", stem), false));
    }
    for (acid, alcohol) in acids {
        let Some(d) = crate::names::name_to_structure(&acid) else { continue };
        let d = formats::expand_labels(&d);
        let mut sites = match [("thiol", 16), ("selenol", 34), ("tellurol", 52)].iter().find(|x| acid.ends_with(x.0)) {
            Some(&(_, e)) => acid_sites_of(&d, true, e),
            None => acid_sites(&d, alcohol),
        };
        // A thioacid gives up the hydrogen on sulfur: "benzenecarbodithioate" from
        // benzenecarbodithioic acid (P-65.1.5.1).
        if sites.is_empty() && !alcohol {
            sites = [16, 34, 52].into_iter().map(|e| acid_sites_of(&d, false, e)).find(|v| !v.is_empty()).unwrap_or_default();
        }
        // An "-olate" takes the H off the OH groups of the "-ol" suffix only, those on the
        // parent: "4-(hydroxymethyl)phenolate" keeps its CH₂OH.
        // A monosalt named substitutively, the group that keeps its hydrogen being a prefix on
        // the name ("3-carboxypropanoate", "2-hydroxyethan-1-olate", P-65.6.2.3.1): the site
        // whose anion alone has this very name, so that one cation is read and not two; how many
        // such anions the salt holds is then settled by the cations named.
        // The suffix says which: its own places first, those of the prefixes after them.
        // (With a hydrogen kept as well: "sodium hydrogen (3-carboxypropyl)phosphonate".)
        let mut own = None;
        if sites.len() > 1 {
            if let Some(v) = suffix_sites(&acid, &d, &sites).filter(|v| v.len() > keep as usize) {
                own = Some(v.len());
                let rest: Vec<usize> = sites.iter().copied().filter(|o| !v.contains(o)).collect();
                // (A hydroxy group that a prefix names is no acid place of the salt.)
                sites = if alcohol { v } else { v.into_iter().chain(rest).collect() };
            }
        }
        if keep == 0 && sites.len() > 1 && own.is_none() {
            // Any one of them: where several bear it the molecule is symmetrical and they are
            // the same place ("3-carboxypropanoate" from either end of butanedioic acid).
            if let Some(&o) = named_sites(&d, &sites, s).first() {
                sites = vec![o];
            }
        }
        if alcohol && acid.ends_with("ol") && !acid.ends_with("thiol") && sites.len() > 1 && own.is_none() {
            // The one O⁻ whose anion has this very name: "…-1,3-benzothiazol-4-olate".
            let named: Vec<usize> = named_sites(&d, &sites, s);
            if keep == 0 && named.len() == 1 {
                sites = named;
            } else if let Some((_, map)) = crate::iupac::structure_to_name_raw_plain(&d) {
                let on_parent: Vec<usize> = sites.iter().copied().filter(|&o| d.neighbors(o).first().is_some_and(|c| map.contains_key(c))).collect();
                if !on_parent.is_empty() {
                    sites = on_parent;
                }
            }
        }
        if sites.len() > keep as usize {
            let own = own.unwrap_or(sites.len());
            return Some(Anion::Organic(d, sites, keep, own));
        }
    }
    None
}

/// Of the acid's sites, those whose anion alone bears the given name: the hydrogen the name
/// leaves on the others is then kept ("3-carboxypropanoate", "4-(hydroxymethyl)phenolate").
fn named_sites(d: &Doc, sites: &[usize], s: &str) -> Vec<usize> {
    sites
        .iter()
        .copied()
        .filter(|&o| {
            let mut a = d.clone();
            a.atoms[o].charge = -1;
            crate::iupac::structure_to_name(&a).is_some_and(|n| n.eq_ignore_ascii_case(s) || without_stereo(&n).eq_ignore_ascii_case(&without_stereo(s)))
        })
        .collect()
}

/// A name without its R/S/E/Z descriptors ("(2R)-2-[(1S)-…" → "2-[…"): the anion read back
/// from the acid may differ only there (sodium ascorbate).
fn without_stereo(name: &str) -> String {
    let mut out = String::new();
    let mut rest = name;
    while let Some(o) = rest.find('(') {
        let Some(c) = rest[o..].find(")-").map(|c| o + c) else { break };
        let inner = &rest[o + 1..c];
        let stereo = !inner.is_empty()
            && inner.split(',').all(|t| {
                let t = t.trim().trim_start_matches(|ch: char| ch.is_ascii_digit() || ch == '′' || ch == '\'');
                let t = if t.len() == 2 && t.starts_with(|ch: char| ('a'..='h').contains(&ch.to_ascii_lowercase())) { &t[1..] } else { t };
                matches!(t.to_ascii_uppercase().as_str(), "R" | "S" | "E" | "Z" | "M" | "P" | "SEQCIS" | "SEQTRANS" | "\u{39e}" | "\u{3be}")
            });
        out.push_str(&rest[..o]);
        rest = if stereo { &rest[c + 2..] } else {
            out.push('(');
            &rest[o + 1..]
        };
    }
    out.push_str(rest);
    // Enclosing marks change once a descriptor is gone ("[(1S)-1,2-…]" → "(1,2-…)").
    out.replace(['[', '{'], "(").replace([']', '}'], ")")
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
        let oxo = d.bonds.iter().any(|c| (c.a == x || c.b == x) && c.order == 2 && matches!(d.atoms[c.other(x)].el, 8 | 16 | 34 | 52));
        // The acids of boron and of the pnictogens in their lower state carry no double bond
        // ("methylphosphonous acid", "boric acid"), and their OH groups are acid places too.
        let ok = if alcohol { d.atoms[x].el == elements::C && (!oxo || el == 16) } else { matches!(d.atoms[x].el, 5 | 6 | 15 | 16 | 33 | 34 | 51) && (oxo || matches!(d.atoms[x].el, 5 | 15 | 33 | 51)) };
        if ok {
            out.push(i);
        }
    }
    // Two or more like acids with several places each give one up in turn: "disodium
    // methylenebis(hydrogen phosphonate)" has a charge on either phosphorus acid.
    let on = |i: usize| d.neighbors(i).first().copied().unwrap_or(i);
    if out.iter().all(|&i| d.atoms[on(i)].el != elements::C && d.atoms[on(i)].el == d.atoms[on(out[0])].el) {
        let turn: Vec<usize> = out.iter().enumerate().map(|(k, &i)| out[..k].iter().filter(|&&j| on(j) == on(i)).count()).collect();
        let mut order: Vec<usize> = (0..out.len()).collect();
        order.sort_by_key(|&k| turn[k]);
        return order.into_iter().map(|k| out[k]).collect();
    }
    out
}

/// The multiplying prefix for `n` like ions, "di" or (`complex`) "bis"; nothing for one ion, or
/// for more than the numerical terms go.
fn times(n: usize, complex: bool) -> Option<&'static str> {
    let word = if complex { crate::rules::MULT_COMPLEX.get(n) } else { crate::rules::MULT.get(n) };
    word.copied().filter(|w| n > 1 && !w.is_empty())
}

/// Whether a cation's name has its charge in it, "iron(III)", "ferrocenium(1+)", which says how
/// many of the other ions there are.
fn states_charge(name: &str) -> bool {
    name.ends_with("+)") || name.rsplit_once('(').is_some_and(|(_, r)| roman_value(&r.trim_end_matches(')').to_lowercase()).is_some())
}

fn gcd(a: u32, b: u32) -> u32 {
    if b == 0 { a } else { gcd(b, a % b) }
}

/// A cation's SMILES and charge.
/// The SMILES and charge of an organic cation's name, kept for the rest of the program.
fn organic_cation(name: &str, base: bool) -> Option<(&'static str, i32)> {
    // (The name of a group is no base: "diethyl(pyridin-2-yl)stannyl acetate" is an ester.)
    if base && name.ends_with("yl") {
        return None;
    }
    static KEPT: std::sync::Mutex<Option<std::collections::HashMap<(String, bool), Option<(&'static str, i32)>>>> = std::sync::Mutex::new(None);
    let key = (name.to_string(), base);
    if let Some(hit) = KEPT.lock().ok()?.get_or_insert_with(Default::default).get(&key) {
        return *hit;
    }
    let found = IN_BASE.with(|f| {
        let was = f.replace(f.get() || base);
        // ("benzenecarboximidamidium", "acetamidinium": by the neutral compound.)
        let ion = crate::amidium::is_one(name).then(|| crate::amidium::read(name)).flatten().map(|d| formats::write_smiles_stereo(&d));
        let got = ion.or_else(|| crate::iupac::name_to_smiles(name)).or_else(|| {
            // An amine's or amidine's usual name: "benzylamine sulfate", "formamidine acetate".
            let usual = base && ["amine", "amidine", "imidamide", "guanidine"].iter().any(|e| name.ends_with(e));
            usual.then(|| crate::names::name_to_structure(name)).flatten().map(|d| formats::write_smiles(&d))
        });
        f.set(was);
        got
    })
    .and_then(|smi| {
        let d = formats::parse_smiles(&smi).ok()?;
        let q: i32 = d.atoms.iter().map(|a| a.charge as i32).sum();
        // A whole molecule of its own: the name of a group ("pyridine-2-carbonyl",
        // "3-(trimethylazaniumyl)propyl", each leaving a free valence) is no base and no cation
        // of a salt, whatever nitrogen or charge it has.
        if base && (d.atoms.iter().any(|a| a.radical != 0) || d.fragments().len() != 1) {
            return None;
        }
        if q > 0 {
            return Some((&*Box::leak(smi.into_boxed_str()), q));
        }
        // The unaltered name of a base, which a traditional salt name cites in place of the
        // cation's ("aniline sulfate", "bis(methanamine) sulfate", P-77.1.3 method (2)): the one
        // nitrogen of it that can take a hydron does so.
        if q != 0 || !base {
            return None;
        }
        let [n] = (0..d.atoms.len()).filter(|&i| basic_n(&d, i)).collect::<Vec<usize>>()[..] else { return None };
        let mut e = d.clone();
        e.atoms[n].charge = 1;
        Some((&*Box::leak(formats::write_smiles(&e).into_boxed_str()), 1))
    });
    KEPT.lock().ok()?.get_or_insert_with(Default::default).insert(key, found);
    found
}

thread_local! {
    /// Set while the name of a base is being read for the cation it gives, so that the reading
    /// does not come back here and try the same thing again (P-77.1.3).
    static IN_BASE: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// A nitrogen that can take a hydron: an amine's, or one in a ring with a double bond
/// (pyridine's). Not an amide's or a nitro group's, which are no bases.
fn basic_n(d: &Doc, i: usize) -> bool {
    if d.atoms[i].el != 7 || d.atoms[i].charge != 0 || d.atoms[i].label.is_some() {
        return false;
    }
    let ns = d.neighbors(i);
    if ns.is_empty() || ns.iter().any(|&j| d.atoms[j].el != elements::C) {
        return false;
    }
    // Nothing doubly bonded to a heteroatom beside it: an amide, an imide or a urea is no base.
    let acyl = ns.iter().any(|&j| {
        d.neighbors(j).iter().any(|&k| k != i && matches!(d.atoms[k].el, 7 | 8 | 16) && d.find_bond(j, k).is_some_and(|b| d.bonds[b].order == 2))
    });
    if acyl {
        return false;
    }
    let orders: Vec<u8> = ns.iter().filter_map(|&j| d.find_bond(i, j).map(|b| d.bonds[b].order)).collect();
    // (A bare =NH is one too: an amidine's, guanidine's.)
    orders.iter().all(|&o| o == 1) || orders == [2] || (orders.len() == 2 && orders.contains(&2))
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
    // The traditional form that ends in the word "salt", the cations named after the acid:
    // "butanedioic acid monopotassium salt", "butanedioic acid dipotassium salt" (P-77.3.2).
    if let Some(head) = s.strip_suffix(" salt") {
        let w: Vec<&str> = head.split(' ').collect();
        for i in (1..w.len()).rev() {
            let Some(cats) = w[i..].iter().map(|x| cation_word(x)).collect::<Option<Vec<_>>>() else { continue };
            let head = w[..i].join(" ");
            let Some(acid) = crate::names::name_to_structure(&head).map(|d| formats::expand_labels(&d)) else { continue };
            let alcohol = !head.ends_with(" acid");
            // (The hydrogen of an acid goes before that of an alcohol: "2-hydroxyethyl
            // dihydrogen phosphate sodium salt".)
            let sites = acid_sites(&acid, false);
            let sites = if sites.is_empty() && alcohol { acid_sites(&acid, true) } else { sites };
            // As many hydrogens gone as the cations ask for: the whole salt first.
            for keep in 0..sites.len() as u32 {
                let an = Anion::Organic(acid.clone(), sites.clone(), keep, sites.len());
                if let Some(mut smi) = assemble(&cats, an) {
                    for _ in 0..water {
                        smi.push_str(".O");
                    }
                    return Some(smi);
                }
            }
        }
    }
    let words: Vec<&str> = s.split(' ').collect();
    let owords: Vec<&str> = orig.split(' ').collect();
    // The second pass reads the unaltered name of a base for the cation it gives ("aniline
    // sulfate", P-77.1.3 method (2)); the first takes the cations as they are named.
    // Reading a base's own name may lead back here: that pass is not made inside itself.
    for basey in [false, !IN_BASE.with(|f| f.get())] {
        for i in 1..words.len() {
            let Some(cats) = words[..i].iter().map(|w| cation_word_or_base(w, basey)).collect::<Option<Vec<_>>>() else { break };
            // Another cation follows: "potassium aluminium sulfate" is no potassium salt of an
            // "aluminium sulfate". (But "lithium aluminium hydride" is in the table of anions.)
            let rest = words[i..].join(" ");
            if words.len() > i + 1 && !ANIONS.iter().any(|a| a.0.contains(&rest.as_str())) && cation_word(words[i]).is_some() {
                continue;
            }
            // A counted anion on one metal: "calcium diacetate". Tried when the words do not
            // read as they stand.
            let counted = || -> Option<String> {
                let mut smi = (!basey).then(|| multiplied_anion_salt(&cats, &owords[i..owords.len().min(words.len())].join(" "))).flatten()?;
                for _ in 0..water {
                    smi.push_str(".O");
                }
                Some(smi)
            };
            let Some(an) = anion_words(&words[i..].join(" "), &owords[i..owords.len().min(words.len())].join(" ")) else {
                if let Some(smi) = counted() {
                    return Some(smi);
                }
                // More than one kind of anion: "ethane-1,2-bis(aminium) bromide chloride".
                if let Some(mut smi) = (!basey).then(|| several_anions(&cats, &owords[i..owords.len().min(words.len())])).flatten() {
                    for _ in 0..water {
                        smi.push_str(".O");
                    }
                    return Some(smi);
                }
                continue;
            };
            // A base's name stands before a halide or an oxoanion, never before a word that is
            // also the class word of a neutral compound: "phosphine oxide" and "dimethyl
            // sulfide" are no salts of a base.
            if basey {
                // An amine beside a metal's salt is its ligand, not a second cation.
                if cats.len() > 1 && cats.iter().any(|c| matches!(c.cat, Cat::Element(_))) {
                    continue;
                }
                if let Anion::Atomic(k, _) = an {
                    if ATOMIC[k].3 != 1 {
                        continue;
                    }
                }
            }
            if let Some(mut smi) = assemble(&cats, an) {
                for _ in 0..water {
                    smi.push_str(".O");
                }
                return Some(smi);
            }
            if let Some(smi) = counted() {
                return Some(smi);
            }
        }
    }
    None
}

/// The cations with a charge for each metal that has several, so that all of them together have
/// the charge `total`; none where no choice of charges, or more than one, comes to it.
fn charges_adding_to(cats: &[CatWord], total: i32) -> Option<Vec<CatWord>> {
    let options = |c: &CatWord| -> Vec<i32> {
        match (c.cat, c.q) {
            (_, Some(q)) => vec![q],
            (Cat::Ammonium, _) => vec![1],
            (Cat::Organic(_, q), _) => vec![q],
            (Cat::Element(z), None) => if cation_like(z) { states(z).to_vec() } else { Vec::new() },
        }
    };
    let mut ways: Vec<(i32, Vec<CatWord>)> = vec![(0, Vec::new())];
    for c in cats {
        ways = ways
            .iter()
            .flat_map(|(sum, done)| options(c).into_iter().map(move |q| {
                let mut next = done.clone();
                next.push(CatWord { q: Some(q), ..*c });
                (sum + q * c.count.unwrap_or(1) as i32, next)
            }))
            .filter(|w| w.0 <= total)
            .collect();
    }
    ways.retain(|w| w.0 == total);
    match &mut ways[..] {
        [one] => Some(std::mem::take(&mut one.1)),
        _ => None,
    }
}

/// Join cations and anion in the right numbers.
fn assemble(cats: &[CatWord], an: Anion) -> Option<String> {
    // "boron triiodide", "iron triiodide": three iodine atoms. The ion I₃⁻ stands beside an
    // element of one charge only, or beside an organic cation, unless that has three charges:
    // "1,1′,1″-(benzene-1,3,5-triyl)tri(pyridin-1-ium) tribromide" has three bromide ions.
    let three = |c: CatWord| match c.cat {
        Cat::Element(z) => states(z) != [1] && c.q != Some(1),
        Cat::Organic(_, q) => q * c.count.unwrap_or(1) as i32 == 3,
        Cat::Ammonium => false,
    };
    let an = match (cats, an) {
        (&[c], Anion::Ion(x @ ("I[I-]I" | "Br[Br-]Br" | "Cl[Cl-]Cl"), _)) if three(c) => {
            let one = if x.starts_with('I') { "iodide" } else if x.starts_with('B') { "bromide" } else { "chloride" };
            Anion::Atomic(ATOMIC.iter().position(|a| a.0 == one)?, Some(3))
        }
        // On more than one kind of cation as well, where their charges come to three:
        // "methylammonium lead triiodide", "potassium magnesium trichloride".
        (many, Anion::Ion(x @ ("I[I-]I" | "Br[Br-]Br" | "Cl[Cl-]Cl"), _)) if many.len() > 1 && charges_adding_to(many, 3).is_some() => {
            let one = if x.starts_with('I') { "iodide" } else if x.starts_with('B') { "bromide" } else { "chloride" };
            Anion::Atomic(ATOMIC.iter().position(|a| a.0 == one)?, Some(3))
        }
        (_, an) => an,
    };
    if let (true, Anion::Atomic(a, Some(n))) = (cats.len() > 1, &an) {
        let known = charges_adding_to(cats, *n as i32 * ATOMIC[*a].3)?;
        return ionic(&known, &an);
    }
    // Two halogens: "iodine chloride" is ICl, "iodine trichloride" ICl₃.
    if let (&[c], Anion::Atomic(a, ny)) = (cats, &an) {
        if let Cat::Element(z @ (9 | 17 | 35 | 53)) = c.cat {
            if ATOMIC[*a].3 == 1 && c.q.is_none() && c.count.is_none_or(|n| n == 1) {
                return molecule(z, 1, *a, ny.unwrap_or(1));
            }
        }
    }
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
            // ("dicopper oxide": one atom of the anion.)
            (None, Some(x), None) if aq % x as i32 == 0 && st.contains(&(aq / x as i32)) => aq / x as i32,
            _ => return None,
        };
        if q <= 0 || (!st.is_empty() && is_metal(z) && !st.contains(&q) && c.q.is_some()) {
            return None;
        }
        // (A halide's number tells the charge of one metal atom: "sodium dichloride" is no name.)
        // (Nor "magnesium dioxide", which is not two of magnesium oxide.)
        if let (None, Some(y), true) = (c.count, ny, is_metal(z))
            && *y as i32 * aq != q
            && (aq == 1 || *y as i32 * aq % q == 0 && gcd((*y as i32 * aq / q) as u32, *y) > 1)
        {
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
        let y = if z == 80 && q == 1 && x % 2 == 1 { 2 * y } else { y };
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
    // "tetrabutylammonium tribromide", "caesium tribromide": three halogen atoms beside one
    // charge are the anion Br₃⁻, as in a triiodide.
    let lone = matches!(cs[..], [(_, 1, None | Some(1))]);
    let trihalide = match an {
        Anion::Atomic(a, Some(3)) if lone => match ATOMIC[*a].1 {
            "Br" => Some(Anion::Ion("Br[Br-]Br", 1)),
            "Cl" => Some(Anion::Ion("Cl[Cl-]Cl", 1)),
            _ => return None,
        },
        _ => None,
    };
    let an = trihalide.as_ref().unwrap_or(an);
    // The anion: its SMILES for a given charge (organic anions lose as many hydrogens as the
    // cations need, up to all of their acid groups).
    let organic = |n_minus: u32| -> Option<String> {
        let Anion::Organic(d, sites, ..) = an else { return None };
        let mut d = d.clone();
        for &i in sites.iter().take(n_minus as usize) {
            d.atoms[i].charge = -1;
        }
        Some(formats::write_smiles_stereo(&d))
    };
    let (asmi, aq): (String, u32) = match an {
        Anion::Ion(smi, q) => (smi.to_string(), *q as u32),
        Anion::Atomic(a, _) => {
            let (_, sym, _, q) = ATOMIC[*a];
            (format!("[{}-{}]", sym, q).replace("-1]", "-]"), q as u32)
        }
        Anion::Organic(d0, sites, keep, own) => {
            // O⁻ already in the name ("…(4-oxidophenyl)propanoate") adds to the charge.
            let net: i32 = d0.atoms.iter().map(|a| a.charge as i32).sum();
            let already = (-net).max(0) as u32;
            // (A cationic centre takes one away: "sodium 2-azaniumylbutanedioate".)
            let lent = net.max(0) as u32;
            let full = sites.len() as u32 - keep;
            // "disodium succinate", "monosodium glutamate": the cations say how many go.
            let given: Option<u32> = if cs.len() == 1 { cs[0].2.map(|n| n * cs[0].1 as u32) } else { None };
            // The charges already written in the name count towards what the cations need
            // ("disodium 3-(4-oxidophenyl)propanoate": one O⁻ named, one carboxyl to lose).
            let n = match given {
                Some(n) if n + lent >= already && n + lent - already <= full => n + lent - already,
                Some(_) => return None,
                None => (*own as u32).saturating_sub(*keep),
            };
            (organic(n)?, (n + already).saturating_sub(lent))
        }
    };
    // (An anion without a charge of its own balances nothing.)
    if aq == 0 {
        return None;
    }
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
    // (A number that the charges do not bear out: "ethanaminium dichloride".)
    if matches!(an, Anion::Atomic(_, Some(n)) if *n != na) {
        return None;
    }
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
/// So are those to a phosphide's phosphorus and a silanide's silicon ("Li–PPh₂" is lithium
/// diphenylphosphanide); a phosphane that lends its lone pair to the metal keeps its bond.
fn ionize(d: &Doc) -> Doc {
    let mut d = d.clone();
    let ionic_metal = |z: u8| matches!(elements::category(z), 2 | 3);
    let takes = |d: &Doc, x: usize| match d.atoms[x].el {
        7 | 8 | 9 | 16 | 17 | 34 | 35 | 52 | 53 => true,
        15 | 33 => d.atoms[x].charge == 0 && d.bond_order_sum(x) <= 3,
        14 | 32 | 50 => d.atoms[x].charge == 0 && d.bond_order_sum(x) <= 4,
        _ => false,
    };
    let mut k = 0;
    while k < d.bonds.len() {
        let b = &d.bonds[k];
        let (a, c) = (b.a, b.b);
        let (m, x) = if ionic_metal(d.atoms[a].el) { (a, c) } else { (c, a) };
        if ionic_metal(d.atoms[m].el) && takes(&d, x) && b.order == 1 {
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
    structure_name_with(d, true)
}

/// The same salt as people usually write it, with no multiplying prefix on the cation ("sodium
/// sulfate" beside the preferred "disodium sulfate"). None when it is the preferred name itself.
pub fn structure_name_common(d: &Doc) -> Option<String> {
    let plain = structure_name_with(d, false)?;
    (Some(&plain) != structure_name_with(d, true).as_ref()).then_some(plain)
}

fn structure_name_with(d: &Doc, multiply: bool) -> Option<String> {
    let d = ionize(&formats::expand_labels(d));
    let mut frags = d.fragments();
    // An ionic ferrocene (Fe²⁺ and two C₅ rings drawn apart) is one ion of the salt.
    let fe: Vec<usize> = (0..frags.len()).filter(|&k| frags[k].len() == 1 && d.atoms[frags[k][0]].el == 26 && d.atoms[frags[k][0]].charge == 2).collect();
    // (Several of them, joined by their rings, are no salt: "1,3-diferrocenylpropane-1,3-dione",
    // nor are those of the other metals that make such compounds.)
    let sandwich = frags.iter().filter(|f| f.len() == 1 && matches!(d.atoms[f[0]].el, 21..=28 | 39..=46 | 72..=78) && d.atoms[f[0]].charge > 0).count();
    if sandwich > 1 && d.atoms.iter().enumerate().any(|(i, a)| a.el == 6 && a.charge == -1 && d.neighbors(i).len() >= 2) {
        return None;
    }
    if fe.len() == 1 {
        // (A cyclopentadienide ring: five carbons or more, one C⁻; not a cyanide.)
        let ring_c = |f: &Vec<usize>| f.iter().filter(|&&i| d.atoms[i].el == 6).count() >= 5 && f.iter().any(|&i| d.atoms[i].el == 6 && d.atoms[i].charge == -1);
        let cps: Vec<usize> = (0..frags.len()).filter(|&k| ring_c(&frags[k])).collect();
        if cps.len() == 2 {
            let mut unit: Vec<usize> = frags[fe[0]].clone();
            for &k in &cps {
                unit.extend(frags[k].iter().copied());
            }
            let mut rest: Vec<Vec<usize>> = (0..frags.len()).filter(|k| *k != fe[0] && !cps.contains(k)).map(|k| frags[k].clone()).collect();
            rest.push(unit);
            frags = rest;
        }
    }
    let part = |f: &Vec<usize>| d.extract(&Selection { atoms: f.iter().copied().collect(), ..Default::default() });
    let mut cations: Vec<String> = Vec::new();
    let mut anions: Vec<String> = Vec::new();
    let mut water = 0;
    let mut total = 0;
    // A cation with carbon (an "-ium" ion): then the numbers of mixed ions are written.
    let mut organic_cation = false;
    let mut organic_anions = true;
    let mut acids: std::collections::HashSet<String> = Default::default();
    for f in &frags {
        let q: i32 = f.iter().map(|&i| d.atoms[i].charge as i32).sum();
        total += q;
        let p = part(f);
        if q == 0 {
            if p.atoms.len() == 1 && p.atoms[0].el == elements::O && p.atoms[0].isotope == 0 && p.implicit_h(0) == 2 {
                water += 1;
                continue;
            }
            return None;
        }
        if q > 0 {
            organic_cation |= p.atoms.iter().any(|a| a.el == elements::C);
            cations.push(if inorganic_labelled(&p) { crate::names::labelled_ion_word(&p, &|u| name_cation(u, q))? } else { name_cation(&p, q)? });
        } else {
            // The anion of an organic acid: a carbon with hydrogen on it or with another
            // carbon beside it (not cyanide, carbonate or oxalate).
            let of_acid = (0..p.atoms.len()).any(|i| p.atoms[i].el == elements::C && (p.implicit_h(i) > 0 || p.neighbors(i).iter().any(|&j| p.atoms[j].el == elements::C)));
            let n = if inorganic_labelled(&p) { crate::names::labelled_ion_word(&p, &|u| name_anion(u, -q))? } else { name_anion(&p, -q)? };
            // Acids, and the anions of parent hydrides and amines: alkoxides and oxalate keep
            // the plain form.
            // (The ending may stand inside the marks of a multiplied unit: "…bis(phosphonate)".)
            let ending = n.trim_end_matches([')', ']', '}']);
            let of_acid = (of_acid && ending.ends_with("ate") && !ending.ends_with("olate") && n != "oxalate") || hydride_anion(ending);
            organic_anions &= of_acid;
            if of_acid {
                acids.insert(n.clone());
            }
            anions.push(n);
        }
    }
    if cations.is_empty() || anions.is_empty() || total != 0 {
        return None;
    }
    // Several formula units drawn side by side: one of them is named.
    if cations.iter().all(|c| *c == cations[0]) && anions.iter().all(|a| *a == anions[0]) {
        let units = gcd(gcd(cations.len() as u32, anions.len() as u32), water);
        if units > 1 {
            cations.truncate(cations.len() / units as usize);
            anions.truncate(anions.len() / units as usize);
            water /= units;
        }
    }
    let distinct = |mut v: Vec<String>| {
        v.sort();
        v.dedup();
        v.join(" ")
    };
    // With more than one kind of cation or anion the numbers can't be worked out from the
    // charges, so they are written: "bis(1H-imidazol-3-ium) 2-methylprop-2-enoate
    // trifluoromethanesulfonate".
    // The same holds for a double salt of two metals: "aluminium potassium bis(sulfate)".
    let kinds = |v: &[String]| v.iter().collect::<std::collections::HashSet<_>>().len();
    let organic = organic_cation;
    let numbers = multiply && !UNCOUNTED_ANIONS.with(|c| c.get());
    if (organic || numbers) && (kinds(&cations) > 1 || kinds(&anions) > 1) {
        let counted = |v: &[String]| -> Vec<(String, u32)> {
            let mut out: Vec<(String, u32)> = Vec::new();
            for n in v {
                match out.iter_mut().find(|x| x.0 == *n) {
                    Some(x) => x.1 += 1,
                    None => out.push((n.clone(), 1)),
                }
            }
            // (By letters: the "N,N,N-" of an ammonium ion and its locants do not count.)
            out.sort_by(|a, b| crate::iupac::alpha_cmp(&a.0, &b.0));
            out
        };
        let (cs, as_) = (counted(&cations), counted(&anions));
        let g = cs.iter().chain(as_.iter()).map(|x| x.1).fold(0, gcd).max(1);
        if cs.iter().chain(as_.iter()).any(|x| x.1 / g > 1 && times((x.1 / g) as usize, true).is_none()) {
            return None;
        }
        // "diammonium", "tripotassium", "bis(methanaminium)"; "dichloride", "bis(sulfate)".
        let cation = |(n, k): &(String, u32)| match (k / g) as usize {
            1 => n.clone(),
            k if numbers && !n.contains("ium-") && !n.contains('-') && (n == "ammonium" || element_by_name(n.split('(').next().unwrap_or(n)).is_some()) => format!("{}{n}", times(k, false).unwrap_or("")),
            k => crate::iupac::nest_enclosures(&format!("{}({n})", times(k, true).unwrap_or(""))),
        };
        let anion = |(n, k): &(String, u32)| match (k / g) as usize {
            1 => n.clone(),
            k if numbers && acids.contains(n) => multiplied_anion(n, k),
            k if numbers => multiplied_inorganic(n, k),
            k => crate::iupac::nest_enclosures(&format!("{}({n})", times(k, true).unwrap_or(""))),
        };
        let mut name = cs.iter().map(cation).chain(as_.iter().map(anion)).collect::<Vec<_>>().join(" ");
        if water > 0 {
            let h = HYDRATES.iter().find(|h| h.1 == water && h.0 != "hydrate").map(|h| h.0)?;
            name = format!("{} {}", name, h);
        }
        return Some(name);
    }
    // Ions of one kind drawn more than once: the preferred name writes how many, with a
    // multiplying prefix on the cation ("disodium methylphosphonite", P-67.1.3.1). The anion's
    // number follows from the cation's charge, so it is not written ("iron(III) chloride").
    let multiplied = |mut v: Vec<String>| {
        v.sort();
        let n = v.len();
        v.dedup();
        // A name with the charge in it already says how many ("titanium(III) oxide"), so it
        // takes no prefix. (Not one that ends in marks for another reason:
        // "tris[ethane-1,2-bis(aminium)] bis(phosphate)".)
        if v.len() != 1 || n == 1 || !multiply || states_charge(&v[0]) {
            return v.join(" ");
        }
        // (A substituted inorganic cation as well: "bis(hydroxyazanium) sulfate".)
        let compound = !organic_cation && ["hydroxy", "chloro", "fluoro", "amino"].iter().any(|g| v[0].starts_with(g));
        match times(n, organic_cation || compound) {
            Some(w) if organic_cation => crate::iupac::nest_enclosures(&format!("{}({})", w, v[0])),
            Some(w) if compound => format!("{w}({})", v[0]),
            Some(w) => format!("{}{}", w, v[0]),
            None => v.join(" "),
        }
    };
    // An organic cation with two or more charges: the number of its anions is written, whatever
    // they are, "ethane-1,2-bis(aminium) dibromide", "…-1,1′-diium bis(tetrafluoroborate)"
    // (P-77.1.1). Not that of a complex, whose name holds the oxidation number.
    let numbered = cations.iter().any(|c| states_charge(c));
    // Several anions of one organic acid on a metal: their number is written on the anion,
    // and the metal then needs no charge number (P-65.6.2.1: "calcium diacetate", "antimony
    // tris(3-carboxypropanoate)").
    let mut name = if !UNCOUNTED_ANIONS.with(|c| c.get()) && organic_cation && !numbered && anions.len() > 1 && kinds(&anions) == 1 && kinds(&cations) == 1 {
        let n = anions.len();
        let counted = if organic_anions { multiplied_anion(&anions[0], n) } else { multiplied_inorganic(&anions[0], n) };
        format!("{} {}", multiplied(cations), counted)
    } else if multiply && !UNCOUNTED_ANIONS.with(|c| c.get()) && !organic_cation && organic_anions && anions.len() > 1 && kinds(&anions) == 1 && kinds(&cations) == 1 {
        let bare: Vec<String> = cations.iter().map(|c| c.rsplit_once('(').filter(|(_, r)| roman_value(&r.trim_end_matches(')').to_lowercase()).is_some()).map_or(c.clone(), |(b, _)| b.to_string())).collect();
        format!("{} {}", multiplied(bare), multiplied_anion(&anions[0], anions.len()))
    } else if numbers && !numbered && cations.len() > 1 && anions.len() > 1 && kinds(&anions) == 1 && kinds(&cations) == 1 {
        // The metal has its number, so the anion has one as well: "dialuminium tris(sulfate)".
        let n = anions.len();
        format!("{} {}", multiplied(cations), multiplied_inorganic(&anions[0], n))
    } else {
        format!("{} {}", multiplied(cations), distinct(anions))
    };
    if water > 0 {
        let h = HYDRATES.iter().find(|h| h.1 == water && h.0 != "hydrate").map(|h| h.0)?;
        name = format!("{} {}", name, h);
    }
    Some(name)
}

thread_local! {
    /// Set while a name is made for another language: those keep the anion uncounted
    /// ("ацетат кальция") until their own forms are settled.
    static UNCOUNTED_ANIONS: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Runs `f` with the anions of salts left uncounted.
pub(crate) fn with_uncounted_anions<T>(f: impl FnOnce() -> T) -> T {
    struct Back(bool);
    impl Drop for Back {
        fn drop(&mut self) {
            UNCOUNTED_ANIONS.with(|c| c.set(self.0));
        }
    }
    let _back = Back(UNCOUNTED_ANIONS.with(|c| c.replace(true)));
    f()
}

/// An anion's name with its number: "diacetate", "tribenzoate", "dimethanesulfonate" for an
/// acid with nothing on its parent hydride, in marks where the name has locants or starts with
/// a numerical term ("di(prop-2-enoate)", "di[(2E)-but-2-enoate]", "di(octadecanoate)", P-16.3.4),
/// "bis(chloroacetate)", "tris(3-carboxypropanoate)" for a substituted one.
pub(crate) fn multiplied_anion(name: &str, n: usize) -> String {
    // The anions of parent hydrides and amines: "bis(diphenylphosphanide)", "di(pyrrolidin-1-ide)".
    if hydride_anion(name) {
        let bare = crate::iupac::without_descriptors(name).replace("oxol", "").replace("oxoc", "");
        const GROUPS: &[&str] = &["yl", "oxo", "oxy", "chloro", "bromo", "fluoro", "iodo", "amino", "nitro", "nitroso", "cyano", "azido", "imino", "sulfan", "selan"];
        return match times(n, GROUPS.iter().any(|w| bare.contains(w))) {
            Some(w) => crate::iupac::nest_enclosures(&format!("{w}({name})")),
            None => name.to_string(),
        };
    }
    let stem = name.strip_suffix("carboxylate").unwrap_or(name);
    let plain = name.chars().all(|c| c.is_ascii_lowercase())
        && !stem.contains("yl")
        && !name.ends_with("carboxylate")
        && !name.ends_with("sulfonate")
        // ("diethanethioate" would read as a diethane: "bis(ethanethioate)".)
        && !name.ends_with("thioate")
        && !name.ends_with("selenoate")
        && !name.ends_with("telluroate")
        && !["chloro", "bromo", "fluoro", "iodo", "hydroxy", "amino", "nitro", "oxo", "cyano", "sulfanyl", "cyclo", "di", "tri", "tetra", "oxy", "azido", "cyanato", "amido", "imino", "sulfo", "phosphono"].iter().any(|w| stem.contains(w));
    let bare = crate::iupac::without_descriptors(name);
    let plain = plain || (bare != name || !name.ends_with("thioate")) && crate::iupac::unsubstituted_acid(&bare);
    match (plain, times(n, false), times(n, true)) {
        (true, Some(w), _) if name.contains(|c: char| !c.is_ascii_lowercase()) || crate::iupac::numeral_word(name) => crate::iupac::nest_enclosures(&format!("{w}({name})")),
        (true, Some(w), _) => format!("{w}{name}"),
        (false, _, Some(w)) => crate::iupac::nest_enclosures(&format!("{w}({name})")),
        _ => name.to_string(),
    }
}

/// A counted anion word taken apart: "diacetate" gives (2, "acetate"), "bis(chloroacetate)"
/// (2, "chloroacetate"), "di(prop-2-enoate)" (2, "prop-2-enoate").
pub(crate) fn counted_anion(words: &str) -> Option<(u32, &str)> {
    let marked = |n: usize, complex: bool| {
        let r = words.strip_prefix(times(n, complex)?)?;
        [('(', ')'), ('[', ']'), ('{', '}')].iter().find_map(|&(a, b)| r.strip_prefix(a).and_then(|r| r.strip_suffix(b))).map(|r| (n as u32, r))
    };
    // An anion with groups on it has its number in front of a bracket, "tris(fluoroacetate)":
    // "trifluoroacetate", "dimethyldithiocarbamate" and "dithiocarbonate" are one anion each.
    const ITS_OWN: [&str; 38] = [
        "fluoro", "chloro", "bromo", "iodo", "nitro", "amino", "hydroxy", "cyano", "azido", "oxo", "methoxy", "ethoxy", "phenoxy", "methyl", "ethyl", "propyl", "butyl", "pentyl", "hexyl", "heptyl", "octyl", "nonyl", "decyl",
        "phenyl", "benzyl", "allyl", "vinyl", "cyclohexyl", "cyclopentyl", "isopropyl", "isobutyl", "thiocarb", "thiophosph", "thiobenz",
        "thioacet", "thioform", "thioprop", "thiobut",
    ];
    // ("tin diethylhexanoate" is said of two 2-ethylhexanoates.)
    let its_own = |r: &str| ITS_OWN.iter().any(|w| r.starts_with(w)) && r != "ethylhexanoate";
    // ("octanoate" is no eight anions, nor is "decanedioate" ten.)
    let bare = |n: usize| words.strip_prefix(times(n, false)?).filter(|r| !r.starts_with(['(', '[', '{', '-']) && !["noate", "ne", "decan", "can"].iter().any(|w| r.starts_with(w)) && !its_own(r)).map(|r| (n as u32, r));
    (2..=20).find_map(|n| marked(n, true).or_else(|| marked(n, false))).or_else(|| (2..=20).rev().find_map(bare))
}

/// An inorganic anion's name with its number: "dibromide", "bis(tetrafluoroborate)",
/// "bis(hydrogen sulfate)".
fn multiplied_inorganic(name: &str, n: usize) -> String {
    const SIMPLE: &[&str] = &[
        "fluoride", "chloride", "bromide", "iodide", "hydroxide", "hydride", "azide", "cyanide", "nitrate", "nitrite", "chlorate", "perchlorate", "bromate", "iodate", "periodate", "oxide", "sulfide", "selenide", "telluride",
        "nitride", "phosphide", "arsenide",
    ];
    // (Three iodide ions are "tris(iodide)", "triiodide" being the ion I₃⁻: P-16.3.6.)
    let simple = SIMPLE.contains(&name) && !(name == "iodide" && n == 3);
    match times(n, !simple) {
        Some(w) if simple => format!("{w}{name}"),
        Some(w) => crate::iupac::nest_enclosures(&format!("{w}({name})")),
        None => name.to_string(),
    }
}

/// The reverse of `multiplied_anion`, for one metal: "calcium diacetate", "germanium
/// tetraacetate", "antimony tris(3-carboxypropanoate)". The number of anions gives the metal
/// its charge. An organic cation has the charge its name says, and the number must fit it:
/// "1,1′-dimethyl[4,4′-bipyridine]-1,1′-diium bis(tetrafluoroborate)".
pub(crate) fn multiplied_anion_salt(cats: &[CatWord], words: &str) -> Option<String> {
    let &[c] = cats else { return counted_ions(cats, &[words]) };
    let (z, named) = match c.cat {
        Cat::Element(z) => (z, None),
        Cat::Organic(_, q) => (0, Some(q)),
        Cat::Ammonium => return None,
    };
    let (k, inner) = counted_anion(words)?;
    let an = anion_words(&inner.to_lowercase(), inner)?;
    let aq = match &an {
        // (Read with its charge: "bis(trifluoromethanesulfonyl)azanide".)
        Anion::Organic(d, sites, _, 0) if sites.is_empty() => u32::try_from(-d.atoms.iter().map(|a| a.charge as i32).sum::<i32>()).ok().filter(|q| *q > 0)?,
        // (Less the charge of a cationic centre: "calcium bis(2-azaniumylbutanedioate)".)
        Anion::Organic(d, _, keep, own) => u32::try_from(*own as i32 - *keep as i32 - d.atoms.iter().map(|a| a.charge as i32).sum::<i32>()).ok().filter(|q| *q > 0)?,
        // "acetate" and its like stand in the table of anions.
        Anion::Ion(smi, q) if smi.contains('C') || named.is_some() => *q as u32,
        // An inorganic ion on a metal, both counted: "dialuminium tris(sulfate)".
        Anion::Ion(_, q) if states(z).iter().any(|s| c.count.unwrap_or(1) as i32 * s == k as i32 * q) => *q as u32,
        Anion::Atomic(a, None) if named.is_some() => ATOMIC[*a].3 as u32,
        // "dialuminium tris(oxide)", "bismuth tris(iodide)".
        Anion::Atomic(a, None) if states(z).iter().any(|s| c.count.unwrap_or(1) as i32 * s == k as i32 * ATOMIC[*a].3) => ATOMIC[*a].3 as u32,
        _ => return None,
    };
    let x = c.count.unwrap_or(1);
    if (k * aq) % x != 0 {
        return None;
    }
    let q = (k * aq / x) as i32;
    // (An alkali metal has one charge and no more: "sodium diacetate" is no salt of Na²⁺.)
    if matches!(z, 3 | 11 | 19 | 37 | 55 | 87) && q != 1 {
        return None;
    }
    if c.q.is_some_and(|given| given != q) || named.is_none() && !cation_like(z) {
        return None;
    }
    // (Any charge the count gives: the name states it, as "rhodium diacetate" does.)
    if q > 8 {
        return None;
    }
    // The numbers are all given, so the ions are written out as they are counted.
    let asmi = match &an {
        Anion::Organic(d, sites, keep, own) => {
            let mut d = d.clone();
            for &i in sites.iter().take(*own - *keep as usize) {
                d.atoms[i].charge = -1;
            }
            formats::write_smiles_stereo(&d)
        }
        Anion::Ion(smi, _) => smi.to_string(),
        Anion::Atomic(a, _) => format!("[{}-{}]", ATOMIC[*a].1, ATOMIC[*a].3).replace("-1]", "-]"),
    };
    let (csmi, _) = cation_smiles(c.cat, q);
    let mut parts: Vec<String> = vec![csmi; x as usize];
    parts.extend(std::iter::repeat_n(asmi, k as usize));
    Some(parts.join("."))
}

/// A salt whose name counts its ions, with more than one kind of cation or of anion:
/// "aluminium potassium bis(sulfate)", "ethane-1,2-bis(aminium) bromide chloride",
/// "pentacalcium hydroxide tris(phosphate)". The ions are taken as they are counted, and read
/// only where their charges cancel.
fn counted_ions(cats: &[CatWord], anions: &[&str]) -> Option<String> {
    let mut charge = 0i32;
    let mut parts: Vec<String> = Vec::new();
    for words in anions {
        let lone = || Some((1, anion_words(&words.to_lowercase(), words)?));
        let counted = || counted_anion(words).and_then(|(k, inner)| Some((k, anion_words(&inner.to_lowercase(), inner)?)));
        let (k, an) = match lone() {
            Some((_, Anion::Atomic(a, n))) => (n.unwrap_or(1), Anion::Atomic(a, None)),
            Some(x) => x,
            None => counted()?,
        };
        let (smi, q) = match &an {
            Anion::Ion(smi, q) => (smi.to_string(), *q),
            Anion::Atomic(a, _) => (format!("[{}-{}]", ATOMIC[*a].1, ATOMIC[*a].3).replace("-1]", "-]"), ATOMIC[*a].3),
            Anion::Organic(d, sites, keep, own) => {
                let mut d = d.clone();
                for &i in sites.iter().take(own.saturating_sub(*keep as usize)) {
                    d.atoms[i].charge = -1;
                }
                (formats::write_smiles_stereo(&d), -d.atoms.iter().map(|a| a.charge as i32).sum::<i32>())
            }
        };
        if q <= 0 {
            return None;
        }
        charge += k as i32 * q;
        parts.extend(std::iter::repeat_n(smi, k as usize));
    }
    let known = charges_adding_to(cats, charge)?;
    let mut all: Vec<String> = Vec::new();
    for c in &known {
        let (smi, q) = cation_smiles(c.cat, c.q?);
        if q != c.q? {
            return None;
        }
        all.extend(std::iter::repeat_n(smi, c.count.unwrap_or(1) as usize));
    }
    all.extend(parts);
    Some(all.join("."))
}

/// The words after the cations taken as several anions, each of one word or more
/// ("bromide chloride", "hydrogen carbonate chloride").
fn several_anions(cats: &[CatWord], words: &[&str]) -> Option<String> {
    let mut cut: Vec<Vec<String>> = vec![Vec::new()];
    // (Few words: each split of them into runs is tried.)
    if !(2..=6).contains(&words.len()) {
        return None;
    }
    for (i, w) in words.iter().enumerate() {
        cut = cut
            .into_iter()
            .flat_map(|done| {
                let mut out = Vec::new();
                if i > 0 {
                    let mut joined = done.clone();
                    if let Some(last) = joined.last_mut() {
                        *last = format!("{last} {w}");
                    }
                    out.push(joined);
                }
                let mut apart = done;
                apart.push(w.to_string());
                out.push(apart);
                out
            })
            .collect();
    }
    cut.iter().filter(|c| c.len() > 1).find_map(|c| counted_ions(cats, &c.iter().map(|s| s.as_str()).collect::<Vec<_>>()))
}

/// A labelled ion that the organic namer has no part in: ammonium, hydroxide, cyanide.
fn inorganic_labelled(p: &Doc) -> bool {
    p.atoms.iter().any(|a| a.isotope != 0) && !crate::names::organic_part(p)
}

/// The same salt with its nuclides on the same atoms, drawn as ions or with bonds.
pub(crate) fn same_labelled_salt(a: &Doc, b: &Doc) -> bool {
    let (a, b) = (formats::expand_labels(a), formats::expand_labels(b));
    crate::names::same_labelled(&a, &b) || crate::names::same_labelled(&ionize(&a), &ionize(&b))
}

fn name_cation(p: &Doc, q: i32) -> Option<String> {
    // An ionic ferrocene with an onium group: "…(ferrocenyl)…phosphonium".
    if p.atoms.iter().any(|a| a.el == 26) && p.atoms.iter().any(|a| a.el == elements::C) {
        return crate::names::ionic_ferrocene(p).filter(|n| n.ends_with("ium"));
    }
    // An organic cation by its "-ium" name.
    if p.atoms.len() > 1 && p.atoms.iter().any(|a| a.el == elements::C) {
        // (Also a multiplicative name of cation units: "1,1′-methylenedi(pyridin-1-ium)".)
        // (And a suffix multiplied with "bis": "ethane-1,2-bis(aminium)", P-73.1.2.2.)
        return crate::iupac::structure_to_name(p).filter(|n| n.trim_end_matches([')', ']', '}']).ends_with("ium"));
    }
    if p.atoms.len() == 1 {
        let z = p.atoms[0].el;
        if z == elements::N && p.implicit_h(0) == 4 {
            return Some("ammonium".into());
        }
        // (Not a metal hydride ion, HMg⁺: its name would have to say the hydrogen.)
        return (cation_like(z) && p.implicit_h(0) == 0).then(|| cation_name(z, q));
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

pub(crate) fn same_ion(p: &Doc, smi: &str) -> bool {
    let Ok(t) = formats::parse_smiles(smi) else { return false };
    let n = p.atoms.len();
    let all = |d: &Doc| crate::chem::atoms_formula(d, &(0..d.atoms.len()).collect::<Vec<_>>());
    n == t.atoms.len() && all(p) == all(&t) && crate::names::same_structure(p, &t)
}

/// The name of a lone organic anion, as a salt would have it ("…methanethiolate").
pub(crate) fn anion_name(p: &Doc) -> Option<String> {
    let q = -p.atoms.iter().map(|a| a.charge as i32).sum::<i32>();
    if q > 0 && !p.atoms.iter().any(|a| a.el == elements::C) {
        // An inorganic anion drawn alone: "hexafluorophosphate", "phosphate".
        return ANIONS.iter().find(|&&(_, smi, aq)| aq == q && same_ion(p, smi)).map(|x| x.0[0].to_string());
    }
    (q > 0 && p.atoms.iter().any(|a| a.el == elements::C)).then(|| name_anion(p, q)).flatten()
}

/// A lone anion of the table read by its name: "hexafluorophosphate".
pub(crate) fn lone_anion_smiles(name: &str) -> Option<&'static str> {
    ANIONS.iter().find(|x| x.0.contains(&name)).map(|x| x.1)
}

/// Whether a name is that of an anion of a parent hydride or of an amine, which carries its own
/// charge: "…-1H-tetrazol-1-ide", "di(acetyl)azanide", "N-(propan-2-yl)propan-2-aminide",
/// "diphenylphosphanide", "tetramethylboranuide", "ethane-1,2-bis(aminide)" (P-72.2, P-72.3).
fn hydride_anion(n: &str) -> bool {
    let n = n.trim_end_matches([')', ']', '}']);
    const WORDS: &[&str] = &[
        "aminide", "aminediide", "iminide", "azanide", "azanediide", "methanide", "methanediide", "ethanide", "ethenide", "ethynide", "ethynediide", "benzenide", "phosphanide", "phosphanediide", "arsanide",
        "stibanide", "silanide", "germanide", "stannanide", "uide",
    ];
    n.contains("uida")
        || WORDS.iter().any(|w| n.ends_with(w))
        || ["-ide", "-diide"].iter().any(|w| n.strip_suffix(w).is_some_and(crate::iupac::ends_in_locant))
}

/// How many like units a multiplied name says, by the locants it starts with: 2 for
/// "4,4′-methylenediphenol" and "(1R,1′R)-1,1′-…"; 1 for any other name.
fn multiplied_units(name: &str) -> usize {
    let rest = match name.strip_prefix('(').and_then(|r| r.split_once(")-")) {
        Some((letters, rest)) if letters.chars().all(|c| c.is_ascii_digit() || ",′″‴'RSEZrs".contains(c)) => rest,
        _ => name,
    };
    let first = rest.split('-').next().unwrap_or("");
    let locants = first.contains(',') && first.contains(['′', '\'']) && first.chars().all(|c| c.is_ascii_digit() || ",′″‴'NOS".contains(c));
    if locants { first.split(',').count() } else { 1 }
}

/// Whether a name has an acid group with its hydrogen as a prefix: "4-(carboxymethyl)…",
/// "3-sulfopropyl", "phosphonomethyl".
fn has_acid_prefix(name: &str) -> bool {
    let then = |word: &str, not: &[char]| name.match_indices(word).any(|(i, w)| !name[i + w.len()..].starts_with(not));
    then("carboxy", &['l']) || then("sulfo", &['n', 'x']) || then("phosphono", &['t', 'd', 's', 'n', 'c', 'f', 'p'])
}

/// The anion of an acid of phosphorus or its kin that has another acid group as a prefix. The word
/// "hydrogen" counts the places of the suffix only (P-65.6.2.3.2); what the prefix keeps or has
/// lost it says itself ("phosphono", "[hydroxy(oxido)phosphoryl]", "phosphonato"), and a group with
/// a charge is the suffix before one without (P-41).
fn ion_of_one_suffix(p: &Doc, acid: &Doc, name: &str, q: usize) -> Option<String> {
    let sites = acid_sites(acid, false);
    let own = suffix_sites(name, acid, &sites).filter(|v| v.len() < sites.len())?;
    let (here, there): (Vec<usize>, Vec<usize>) = sites.iter().copied().filter(|&i| p.atoms[i].charge < 0).partition(|i| own.contains(i));
    if here.len() + there.len() != q {
        return None;
    }
    let ion = |acid_name: &str, keep: usize| -> Option<String> {
        let bare = acid_name.trim_end_matches([')', ']', '}']);
        let ate = bare.strip_suffix("ic acid").map(|h| format!("{h}ate")).or_else(|| bare.strip_suffix("ous acid").map(|h| format!("{h}ite")))?;
        let ate = format!("{ate}{}", &acid_name[bare.len()..]);
        let n = match keep {
            0 => ate,
            1 => format!("hydrogen {ate}"),
            _ => format!("{}hydrogen {ate}", times(keep, false)?),
        };
        let back = formats::expand_labels(&crate::names::name_to_structure(&n)?);
        crate::names::same_structure(&back, p).then_some(n)
    };
    if there.is_empty() {
        return ion(name, own.len() - q);
    }
    let mut d = p.clone();
    if !here.is_empty() {
        for &i in &own {
            d.atoms[i].charge = 0;
        }
        return ion(&crate::iupac::structure_to_name(&d)?, own.len() - here.len());
    }
    // The charge is on a group that the neutral acid's name has as a prefix: that one is named as
    // the suffix, by exchanging the two.
    for &i in &own {
        d.atoms[i].charge = -1;
    }
    for &i in &there {
        d.atoms[i].charge = 0;
    }
    let centre = |i: usize| acid.neighbors(i).first().copied();
    let all = sites.iter().filter(|&&i| there.iter().any(|&t| centre(t) == centre(i))).count();
    ion(&crate::iupac::structure_to_name(&d)?.replace("phosphonato", "phosphono"), all - there.len())
}

fn name_anion(p: &Doc, q: i32) -> Option<String> {
    for &(names, smi, aq) in ANIONS {
        if aq == q && same_ion(p, smi) {
            return Some(names[0].to_string());
        }
    }
    // An anion of nitrogen, carbon or another atom that is no chalcogen:
    // "bis(trifluoromethanesulfonyl)azanide", "N-(propan-2-yl)propan-2-aminide".
    if p.atoms.iter().any(|a| matches!(a.el, 5 | 6 | 7 | 14 | 15 | 32 | 33 | 50 | 51) && a.charge < 0) {
        if let Some(n) = crate::iupac::structure_to_name(p).filter(|n| hydride_anion(n)) {
            return Some(n);
        }
    }
    // An ionic ferrocene anion: "ferrocenylphosphonofluoridodithioate".
    if p.atoms.iter().any(|a| a.el == 26) && p.atoms.iter().any(|a| a.el == elements::C) {
        return crate::names::ionic_ferrocene(p).filter(|n| n.ends_with("ate"));
    }
    // An ester's anion with sulfur in place of oxygen, "O-methyl phenylphosphonothioate", and one
    // whose phosphorus or sulfur atom has a configuration: the namer writes those as they are.
    let own_centre = p.bonds.iter().any(|b| matches!(b.stereo, crate::doc::Stereo::Wedge | crate::doc::Stereo::Hash) && crate::cip::hetero_centre(p, b.a).is_some());
    let thio_ester = p.atoms.iter().filter(|a| matches!(a.el, 15 | 33)).count() == 1
        && p.bonds.iter().any(|b| matches!((p.atoms[b.a].el, p.atoms[b.b].el), (15 | 33, 16 | 34 | 52) | (16 | 34 | 52, 15 | 33)))
        && p.atoms.iter().all(|a| a.charge <= 0);
    if own_centre || thio_ester {
        let ends = |n: &str| {
            let n = n.trim_end_matches([')', ']', '}']);
            if own_centre { n.ends_with("ate") || n.ends_with("ite") } else { n.contains(' ') && ["thioate", "selenoate", "telluroate"].iter().any(|w| n.ends_with(w)) }
        };
        if let Some(n) = crate::iupac::structure_to_name(p).filter(|n| ends(n)) {
            return Some(n);
        }
    }
    // An anion the namer writes with its charge: "(4-phenoxyphenyl)phosphonofluoridodithioate".
    if q == 1 {
        if let Some(n) = crate::iupac::structure_to_name(p).filter(|n| n.ends_with("fluoridodithioate") || n.ends_with(" sulfate") || n.ends_with(" sulfite") || n.ends_with(" phosphate")) {
            return Some(n);
        }
    }
    // A thiolate or its kin beside a group the neutral compound's name would put first: the anion
    // is senior, so the anion's own name is taken ("4-hydroxybenzene-1-thiolate",
    // "2-carboxybenzene-1-thiolate", P-41).
    let lone_s = |i: usize| {
        let nb = p.neighbors(i);
        matches!(p.atoms[i].el, 16 | 34 | 52) && p.atoms[i].charge == -1 && nb.len() == 1 && p.atoms[nb[0]].el == 6
            && !p.bonds.iter().any(|b| (b.a == nb[0] || b.b == nb[0]) && b.order == 2 && !matches!(p.atoms[b.other(nb[0])].el, 6))
    };
    let other_h = |i: usize| matches!(p.atoms[i].el, 8 | 16 | 34 | 52) && p.atoms[i].charge == 0 && p.degree(i) == 1 && p.implicit_h(i) == 1;
    if (0..p.atoms.len()).any(lone_s) && ((0..p.atoms.len()).any(other_h) || p.atoms.iter().any(|a| a.el == 8 && a.charge == -1)) {
        if let Some(n) = crate::iupac::structure_to_name(p).filter(|n| n.ends_with("ate") || n.ends_with("ate)")) {
            return Some(n);
        }
    }
    // The anion of a hydroxylamine: "sodium diethylaminoxide" (P-72.2.2.2.2).
    if q == 1 && p.atoms.iter().enumerate().any(|(i, a)| a.el == 8 && a.charge == -1 && p.neighbors(i).iter().any(|&n| p.atoms[n].el == 7 && p.atoms[n].charge == 0)) {
        if let Some(n) = crate::ionwords::name(p) {
            return Some(n);
        }
    }
    // An organic anion: the acid it comes from, by name.
    let mut acid = p.clone();
    let mut charged = 0;
    // (Not the O⁻ of a nitro group, which keeps its charge.)
    let nitro_o: Vec<usize> = (0..p.atoms.len()).filter(|&i| p.atoms[i].el == 8 && p.atoms[i].charge == -1 && p.neighbors(i).iter().any(|&n| p.atoms[n].el == 7 && p.atoms[n].charge == 1)).collect();
    for (i, a) in acid.atoms.iter_mut().enumerate() {
        if a.charge < 0 && matches!(a.el, 8 | 16 | 34 | 52) && !nitro_o.contains(&i) {
            charged += -a.charge as i32;
            a.charge = 0;
        }
    }
    if charged != q {
        // (With a cationic centre in it as well the ion has a name of its own:
        // "1-(2-carboxylatoethyl)pyridin-1-ium-3-carboxylate".)
        let own = charged > q && p.atoms.iter().any(|a| a.charge > 0);
        return own.then(|| crate::iupac::structure_to_name(p)).flatten().filter(|n| !n.contains(' ') && n.trim_end_matches([')', ']', '}']).ends_with("ate"));
    }
    // Two acids of sulfur in one ion: the acid's name says one of them as a prefix that keeps its
    // hydrogen ("4-sulfinobenzene-1-sulfonic acid"), the ion's own that both are ionized
    // ("4-sulfinatobenzene-1-sulfonate", P-72.6.1).
    if q >= 2 && p.atoms.iter().enumerate().any(|(i, a)| a.el == 16 && p.neighbors(i).len() == 3 && p.neighbors(i).iter().any(|&o| p.atoms[o].charge == -1)) {
        if let Some(n) = crate::iupac::structure_to_name(p).filter(|n| n.contains("sulfinato") && n.ends_with("ate")) {
            return Some(n);
        }
    }
    let (iupac, trivial) = crate::names::structure_names(&acid);
    // The half esters of the thiocarbonic acids: "O-ethyl hydrogen carbonodithioate" gives
    // "potassium O-ethyl carbonodithioate" (P-65.6.2.2).
    if let Some((head, last)) = iupac.as_deref().filter(|_| q == 1).and_then(|n| n.rsplit_once(' ')).filter(|(_, l)| l.starts_with("carbono") && l.ends_with("ate") || *l == "carbonate") {
        if let Some(h) = ["", "O-", "S-", "Se-", "Te-"].iter().find_map(|l| head.strip_suffix(&format!(" {l}hydrogen"))) {
            return Some(format!("{h} {last}"));
        }
    }
    // A thio suffix set off in parentheses, "propane(dithioic acid)", is read here without the
    // closing one, which goes back on the anion: "propane(dithioate)"; so is a name enclosed for
    // its configuration, "(R)-[methyl(phenyl)phosphinothioic acid]".
    let set_off = iupac.as_deref().and_then(|n| [")", "]", "}"].into_iter().find(|c| n.strip_suffix(c).is_some_and(|m| ["ic acid", "ous acid", "-acid"].iter().any(|w| m.ends_with(w))))).unwrap_or("");
    let pick = [iupac.as_deref().map(|n| n.strip_suffix(set_off).unwrap_or(n)), trivial.as_deref()].into_iter().flatten().find(|n| n.ends_with(" acid") || n.ends_with("-acid")).map(str::to_string);
    // The charge must sit on the group the name turns into "-ate": a sulfonate's O on S, a
    // carboxylate's or phenolate's O on C ("sodium 4-sulfophenolate" is the phenol's salt).
    let on = match pick.as_deref() {
        Some(a) if a.ends_with("sulfonic acid") || a.ends_with("sulfinic acid") => 16,
        Some(a) if a.ends_with("phosphonic acid") || a.ends_with("phosphinic acid") => 15,
        // The oxoacids of the other elements, by the centre the charge sits on: "potassium
        // dimethylarsinate", "sodium methylphosphonite" (P-67.1.3.1). Not where a carbon acid
        // group is there as well, since that one is the senior acid and names the compound.
        Some(_) if !(0..p.atoms.len()).any(|i| {
            p.atoms[i].el == 6
                && p.neighbors(i).iter().any(|&j| p.atoms[j].el == 8 && p.find_bond(i, j).is_some_and(|k| p.bonds[k].order == 2))
                && p.neighbors(i).iter().any(|&j| matches!(p.atoms[j].el, 8 | 16) && p.degree(j) == 1 && p.find_bond(i, j).is_some_and(|k| p.bonds[k].order == 1))
        }) => {
            let centres: Vec<u8> = (0..p.atoms.len())
                .filter(|&i| p.atoms[i].el == 8 && p.atoms[i].charge == -1 && !nitro_o.contains(&i))
                .filter_map(|i| p.neighbors(i).first().map(|&j| p.atoms[j].el))
                .collect();
            match centres.first() {
                Some(&e) if matches!(e, 5 | 15 | 16 | 33 | 51) && centres.iter().all(|&x| x == e) => e,
                _ => 6,
            }
        }
        _ => 6,
    };
    let adj = p.adjacency();
    // On an acid the O⁻ must be on its acid group (a carbon with C=O), not a phenol's O.
    let is_acid = pick.is_some();
    let acid_c = |j: usize| !is_acid || on != 6 || adj[j].iter().any(|&(k, bi)| p.bonds[bi].order == 2 && matches!(p.atoms[k].el, 8 | 16 | 34 | 52));
    if p.atoms.iter().enumerate().any(|(i, a)| a.charge < 0 && a.el == 8 && !nitro_o.contains(&i) && !adj[i].iter().all(|&(j, _)| p.atoms[j].el == on && acid_c(j))) {
        // Not the acid's anion: maybe a phenolate with its acid group kept ("2-carboxyphenolate").
        return if on == 6 { crate::iupac::structure_to_name(p).filter(|n| n.ends_with("ate") || n.contains("oxido") || n.contains("sulfonato") || n.contains("sulfinato") || n.contains("phosphonato")) } else { None };
    }
    if matches!(on, 5 | 15 | 33 | 51) {
        if let Some(n) = pick.as_deref().and_then(|a| ion_of_one_suffix(p, &acid, a, q as usize)) {
            return Some(n);
        }
    }
    let base = if let Some(a) = pick {
        if a == "tartaric acid" {
            "tartrate".to_string()
        } else if let Some(s) = a.strip_suffix("ic acid") {
            format!("{s}ate{set_off}")
        } else if let Some(s) = [" S-acid", " O-acid", " Se-acid", " Te-acid"].iter().find_map(|w| a.strip_suffix(w)).and_then(|s| s.strip_suffix("ic")) {
            // A thio acid names the atom with its hydrogen, its anion does not:
            // "ethanethioic S-acid", "sodium ethanethioate" (P-65.6.2.1).
            format!("{s}ate{set_off}")
        } else if let Some(s) = a.strip_suffix("ous acid") {
            format!("{s}ite{set_off}")
        } else {
            return None;
        }
    } else {
        match iupac.filter(|n| n.ends_with("ol")) {
            Some(alc) => format!("{}ate", alc),
            // An enolate named by its anion: "3-acetyl-6-methyl-2-oxo-2H-pyran-4-olate".
            // So is an alcohol of like units: "2,2′-oxydi(ethan-1-olate)".
            None => crate::iupac::structure_to_name(p).filter(|n| n.trim_end_matches([')', ']', '}']).ends_with("olate"))?,
        }
    };
    // The retained names of the simple alkoxides and of phenoxide, which are the preferred ones
    // (P-72.2.2.2.2): "sodium methoxide", not "sodium methanolate". Isopropoxide is not among
    // them, propan-2-olate being the preferred name there.
    const RETAINED: &[(&str, &str)] = &[
        ("methoxide", "C[O-]"),
        ("ethoxide", "CC[O-]"),
        ("propoxide", "CCC[O-]"),
        ("butoxide", "CCCC[O-]"),
        ("tert-butoxide", "CC(C)(C)[O-]"),
        ("phenoxide", "c1ccccc1[O-]"),
    ];
    if q == 1 {
        if let Some((word, _)) = RETAINED.iter().find(|(_, smi)| same_ion(p, smi)) {
            return Some(word.to_string());
        }
    }
    // Acid groups that keep their hydrogen: "hydrogen phthalate".
    // (The ending may stand inside the marks of a multiplied unit: "…di(ethan-1-olate)".)
    let ending = base.trim_end_matches([')', ']', '}']);
    let alcohol = ending.ends_with("olate");
    let thiol = ending.ends_with("thiolate") && p.atoms.iter().any(|a| a.charge < 0 && a.el == 16);
    // For an olate only the OH groups of the "-ol" suffix count: a "4-hydroxy…" prefix is no
    // acid hydrogen of the name ("…-4-olate", not "hydrogen …-4-olate").
    let suffix_ols = if ending.ends_with("tetrolate") { 4 } else if ending.ends_with("triolate") { 3 } else if ending.ends_with("diolate") { 2 } else { 1 };
    // (Every unit of a multiplied name has its own: "4,4′-methylenediphenolate" has two.)
    let suffix_ols = suffix_ols * multiplied_units(&base) as i32;
    let keep = if thiol {
        acid_sites_of(&acid, true, 16).len() as i32 - q
    } else if alcohol {
        (acid_sites(&acid, alcohol).len() as i32).min(suffix_ols) - q
    } else {
        // A thioacid's hydrogen sits on sulfur: "benzenecarbodithioate" (P-65.1.5.1).
        (acid_sites(&acid, alcohol).len() + [16, 34, 52].iter().map(|&e| acid_sites_of(&acid, false, e).len()).sum::<usize>()) as i32 - q
    };
    if keep == 0 {
        // A second acid group that is a prefix has lost its hydrogen as well, which the acid's
        // name with its ending changed does not say: "disodium 4-(carboxylatomethoxy)benzoate",
        // not "disodium 4-(carboxymethoxy)benzoate" (P-72.6.1).
        if q >= 2 && has_acid_prefix(&base) {
            if let Some(n) = crate::iupac::structure_to_name(p).filter(|n| n.trim_end_matches([')', ']', '}']).ends_with("ate") && !has_acid_prefix(n)) {
                return Some(n);
            }
        }
        return Some(crate::iupac::ion_suffix_multiplier(base));
    }
    // An acid salt of a polybasic organic acid, and a monosalt of a polyol: the group that keeps
    // its hydrogen is cited as a prefix on the anion's own name, which is the preferred form —
    // "3-carboxypropanoate", "2-hydroxyethan-1-olate", not "hydrogen butanedioate" or "hydrogen
    // ethane-1,2-diolate" (P-65.6.2.3.1 method (1), P-77.2.2, P-77.3.2). The hydrogen salts of
    // the organic derivatives of the inorganic oxoacids keep the word "hydrogen" instead, which
    // is their own preferred form (P-65.6.2.3.2), and so they are left to it here.
    // The sulfonic and sulfinic acids are named as the carboxylic acids are: "sodium
    // 3-sulfobenzene-1-sulfonate" (P-65.6.2.3.1).
    let of_sulfur = on == 16 && ["sulfonate", "sulfinate"].iter().any(|w| ending.ends_with(w));
    if on == 6 || of_sulfur {
        if let Some(n) = crate::iupac::structure_to_name(p).filter(|n| !n.ends_with(" acid")) {
            return Some(n);
        }
    }
    Some(match keep {
        1 => format!("hydrogen {}", base),
        // (A bis(phosphonic acid) can keep three: "sodium trihydrogen methylenebis(phosphonate)".)
        2..=8 => format!("{}hydrogen {}", times(keep as usize, false)?, base),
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

#[cfg(test)]
mod charge_tests {
    use crate::{formats, names};

    /// The charge of a metal salt stays on the atom that carries it, and the anion names the
    /// compound: a thiolate beside a hydroxy group, a carboxylate beside a sulfur anion
    /// (P-72.2.2.2.2, P-41).
    #[test]
    fn charges_stay_where_they_are_drawn() {
        for (smiles, name) in [
            ("[Na+].[S-]CCO", "sodium 2-hydroxyethane-1-thiolate"),
            ("[Na+].[S-]c1ccc(O)cc1", "sodium 4-hydroxybenzene-1-thiolate"),
            ("[Na+].[O-]c1ccc(S)cc1", "sodium 4-sulfanylphenolate"),
            ("[K+].[Se-]CCO", "potassium 2-hydroxyethane-1-selenolate"),
            ("[Na+].[Na+].[S-]c1ccccc1C(=O)[O-]", "disodium 2-sulfidobenzoate"),
            ("[Na+].[Na+].[Se-]CCC(=O)[O-]", "disodium 3-selenidopropanoate"),
            ("[Na+].[S-]c1ccccc1C(=O)O", "sodium 2-carboxybenzene-1-thiolate"),
        ] {
            let d = formats::parse_smiles(smiles).unwrap();
            assert_eq!(names::structure_names(&d).0.as_deref(), Some(name), "{smiles}");
            let back = names::name_to_structure(name).unwrap_or_else(|| panic!("{name}"));
            assert!(names::same_structure(&back, &d), "{name}");
        }
    }
}
