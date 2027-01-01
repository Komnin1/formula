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
    (&["hydrogen thiosulfate"], "O=S(=O)([O-])S", 1),
    (&["disulfite", "metabisulfite", "pyrosulfite"], "[O-]S(=O)S(=O)(=O)[O-]", 2),
    (&["peroxydisulfate", "persulfate", "peroxodisulfate"], "[O-]S(=O)(=O)OOS(=O)(=O)[O-]", 2),
    // The ions of the peroxy acids, with the hydrogen atom on the peroxy group where one is left.
    (&["hydrogen sulfuroperoxoate", "hydrogen peroxymonosulfate", "hydrogen peroxomonosulfate", "hydrogen monopersulfate", "hydrogen persulfate", "peroxymonosulfate", "peroxomonosulfate", "monopersulfate"], "OOS(=O)(=O)[O-]", 1),
    (&["sulfuroperoxoate"], "[O-]OS(=O)(=O)[O-]", 2),
    (&["hydrogen carbonoperoxoate"], "OOC(=O)[O-]", 1),
    (&["carbonoperoxoate"], "[O-]OC(=O)[O-]", 2),
    (&["dihydrogen phosphoroperoxoate"], "OOP(=O)(O)[O-]", 1),
    (&["hydrogen phosphoroperoxoate"], "OOP(=O)([O-])[O-]", 2),
    (&["phosphoroperoxoate"], "[O-]OP(=O)([O-])[O-]", 3),
    (&["peroxynitrite"], "[O-]ON=O", 1),
    (&["peroxynitrate"], "[O-]O[N+](=O)[O-]", 1),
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
    (&["tetrachloridoaluminate", "tetrachloroaluminate"], "Cl[Al-](Cl)(Cl)Cl", 1),
    (&["tetrabromidoaluminate", "tetrabromoaluminate"], "Br[Al-](Br)(Br)Br", 1),
    (&["tetrafluoridoaluminate", "tetrafluoroaluminate"], "F[Al-](F)(F)F", 1),
    (&["hexafluoridoaluminate", "hexafluoroaluminate"], "F[Al-3](F)(F)(F)(F)F", 3),
    (&["tetrahydroxidoaluminate", "tetrahydroxoaluminate"], "O[Al-](O)(O)O", 1),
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
    (&["arsorate", "arsenate", "orthoarsenate"], "[O-][As](=O)([O-])[O-]", 3),
    (&["arsorite", "arsenite", "orthoarsenite"], "[O-][As]([O-])[O-]", 3),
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

/// Whether a word names a metal or ammonium as the cation of a salt.
pub(crate) fn is_cation(w: &str) -> bool {
    cation_word(w).is_some()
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

/// The element an acid's or an anion's last word is built on, where it is an oxoacid of
/// phosphorus, arsenic, antimony, boron or sulfur itself: "(2-carboxyethyl)(methyl)phosphinate",
/// "phosphorothioic", "sulfate". ("phosphonoacetate" has that acid as a prefix.)
fn oxoacid_element(word: &str) -> Option<u8> {
    let word = word.trim_end_matches([')', ']', '}']);
    let word = word.rsplit(|c: char| !c.is_ascii_alphabetic()).next()?;
    let stem = ["ic", "ous", "ate", "ite"].iter().find_map(|e| word.strip_suffix(e))?;
    const STEMS: [(&str, u8); 15] = [
        ("phosphor", 15), ("phosphon", 15), ("phosphin", 15), ("phosph", 15), ("arsor", 33), ("arson", 33), ("arsin", 33), ("arsen", 33), ("stibor", 51), ("stibon", 51), ("stibin", 51), ("bor", 5), ("borin", 5), ("sulfur", 16), ("sulf", 16),
    ];
    let whole = |tail: &str| tail.is_empty() || ["othio", "oseleno", "otelluro", "id", "ohydrazon", "operoxo"].iter().any(|e| tail.ends_with(e)) || tail.ends_with("thio") && !tail.starts_with("on");
    STEMS.iter().chain(&[("boron", 5)]).find(|(s, _)| stem.rfind(s).is_some_and(|k| whole(&stem[k + s.len()..]))).map(|s| s.1)
}

/// Of several acid centres the one that the acid's own word names, by what is on it: that of
/// "phosphorothioic" has sulfur and no carbon atom, that of "phosphoramidic" nitrogen, that of
/// "phosphonic" one atom of carbon or hydrogen.
fn centre_by_word(d: &Doc, centres: &[usize], word: &str) -> Option<usize> {
    if crate::smallacids::off() {
        return None;
    }
    let word = word.trim_end_matches([')', ']', '}']);
    let word = word.rsplit(|c: char| !c.is_ascii_alphabetic()).next()?;
    const STEMS: [(&str, usize); 12] = [("phosphor", 0), ("phosphon", 1), ("phosphin", 2), ("arsor", 0), ("arson", 1), ("arsin", 2), ("stibor", 0), ("stibon", 1), ("stibin", 2), ("sulfur", 0), ("phosph", 0), ("arsen", 0)];
    let (carbons, rest) = STEMS.iter().find_map(|(s, n)| word.rfind(s).map(|k| (*n, &word[k + s.len()..])))?;
    let has = |w: &str| rest.contains(w);
    let lower = word.ends_with("ous") || word.ends_with("ite");
    let fits = |c: usize| {
        let nb = d.neighbors(c);
        let on = |e: u8| nb.iter().filter(|&&n| d.atoms[n].el == e).count();
        on(6) + d.implicit_h(c).max(0) as usize == carbons
            && (on(16) > 0) == has("thio")
            && (on(34) > 0) == has("seleno")
            && (on(52) > 0) == has("telluro")
            && (on(7) > 0) == (has("amid") || has("imid") || has("nitrid") || has("hydraz"))
            && lower != d.bonds.iter().any(|b| b.order == 2 && (b.a == c || b.b == c))
    };
    let mut found = centres.iter().copied().filter(|&c| fits(c));
    let c = found.next()?;
    found.next().is_none().then_some(c)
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
    // (So with its thio acids and the half esters: "(carboxymethyl)(methyl)phosphinothioic acid",
    // "2-carboxyethyl methyl hydrogen borate", "S-(carboxymethyl) hydrogen sulfurothioate".)
    if oxoacid.is_none() && sites.len() > 1 && !crate::smallacids::off() {
        let words: Vec<&str> = bare.split(' ').collect();
        let acid = match words[..] {
            [.., w, last] if last == "acid" || last.ends_with("-acid") => Some(w).filter(|w| w.ends_with("ic") || w.ends_with("ous")),
            [.., h, last] if h.ends_with("hydrogen") && (last.ends_with("ate") || last.ends_with("ite")) => Some(last),
            _ => None,
        };
        if let Some(el) = acid.and_then(oxoacid_element) {
            let centre = |i: usize| d.neighbors(i).first().copied().unwrap_or(i);
            let own: Vec<usize> = sites.iter().copied().filter(|&i| d.atoms[centre(i)].el == el).collect();
            if own.first().is_some_and(|&a| own.iter().all(|&i| centre(i) == centre(a))) && own.len() < sites.len() {
                return Some(own);
            }
            let mut centres: Vec<usize> = own.iter().map(|&i| centre(i)).collect();
            centres.sort_unstable();
            centres.dedup();
            if let Some(c) = acid.and_then(|w| centre_by_word(d, &centres, w)) {
                return Some(own.into_iter().filter(|&i| centre(i) == c).collect());
            }
            // (Two of a kind, by the chloride: "N-[2-(phosphonoamino)ethyl]phosphoramidic acid".)
            let chloride = name.strip_suffix(" acid").filter(|_| centres.len() > 1).and_then(|h| {
                let thio = |h: &str| h.strip_suffix(" phosphorothioic").map(|g| format!("{g} phosphorodichloridothioate"));
                if h.ends_with("amidic") { Some(format!("{h} dichloride")) } else { thio(h) }
            });
            if let Some(v) = chloride.and_then(|n| places_of_halide(&n, 17, d, &own)) {
                return Some(v);
            }
        }
    }
    if sites.len() < 2 || sites.len() > 8 || oxoacid.is_none() && !PREFIXES.iter().any(|p| name.contains(p)) {
        return None;
    }
    let mut other: Vec<(String, u8)> = Vec::new();
    if let Some((w, el)) = oxoacid {
        let centre = |i: usize| d.neighbors(i).first().copied().unwrap_or(i);
        let own: Vec<usize> = sites.iter().copied().filter(|&i| matches!(d.atoms[centre(i)].el, 5 | 15 | 33 | 51)).collect();
        let several = own.iter().any(|&i| centre(i) != centre(own[0]));
        // (Of unlike elements the one the acid's word names: "(2-phosphonoethyl)boronic acid".)
        let named: Vec<usize> = own.iter().copied().filter(|&i| d.atoms[centre(i)].el == el).collect();
        if several && !crate::smallacids::off() && named.first().is_some_and(|&a| named.iter().all(|&i| centre(i) == centre(a))) {
            return Some(named);
        }
        // (Or the one that has on it what the word says: "[2-(phosphonooxy)ethyl]phosphonic acid".)
        if several {
            let mut centres: Vec<usize> = named.iter().map(|&i| centre(i)).collect();
            centres.sort_unstable();
            centres.dedup();
            let word = bare.strip_suffix(" acid").unwrap_or(bare);
            if let Some(c) = centre_by_word(d, &centres, word) {
                return Some(named.into_iter().filter(|&i| centre(i) == c).collect());
            }
        }
        // Two such atoms, of which the suffix may be only one ("[2-(phosphonooxy)ethyl]phosphonic
        // acid"): it is the one with the chlorine atoms in the chloride of that name.
        if several && el != 5 {
            let (head, marks) = name.split_at(bare.len());
            let chloride = format!("{}{}{marks}", head.strip_suffix("acid")?, if w.ends_with("on") { "dichloride" } else { "chloride" });
            if let Some(v) = places_of_halide(&chloride, 17, d, &own) {
                return Some(v);
            }
        }
        // (Of two boron atoms by the ester of that name: "(2-boronoethyl)boronic acid".)
        if several && !crate::smallacids::off() {
            let ester = format!("dimethyl {}ate", name.strip_suffix("ic acid")?);
            let m = formats::expand_labels(&crate::names::name_to_structure(&ester)?);
            let mut centres: Vec<usize> = own.iter().map(|&i| centre(i)).collect();
            centres.dedup();
            return centres.into_iter().map(|c| own.iter().copied().filter(|&i| centre(i) == c).collect::<Vec<_>>()).find(|v| {
                let mut t = d.clone();
                for &o in v {
                    let c = t.add_atom(d.atoms[o].pos, 6);
                    t.add_bond(o, c, 1, crate::doc::Stereo::None);
                    t.atoms[o].hydrogens = None;
                }
                v.len() == 2 && crate::names::same_structure(&t, &m)
            });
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

/// The ion of phosphorous acid without its three hydrogen atoms, as three metal ions of one charge
/// ask for it: "trisodium phosphite". ("Sodium phosphite" by itself is the salt of phosphonic acid.)
const PHOSPHITE: &str = "[O-]P([O-])[O-]";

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

fn organic_anion(s: &str) -> Option<Anion> {
    ion_with_peroxy_group(s).or_else(|| organic_anion_of(s)).or_else(|| ion_of_like_esters(s))
}

/// The ion of a peroxy acid or a hydroperoxide, or of one with other chalcogens: "sodium
/// ethaneperoxoate", "potassium ethane(OS-thioperoxoate)", "sodium methanesulfenate".
fn ion_with_peroxy_group(s: &str) -> Option<Anion> {
    let end = s.trim_end_matches(')');
    let word = end.rfind("perox").map_or("", |at| &end[at..]);
    if crate::smallacids::off() || s.contains(' ') || !(word.len() < 20 && word.ends_with("ate") || s.ends_with("sulfenate")) {
        return None;
    }
    let d = crate::names::name_to_structure(s).map(|d| formats::expand_labels(&d))?;
    let charge: i32 = d.atoms.iter().map(|a| a.charge as i32).sum();
    (d.fragments().len() == 1 && charge < 0).then(|| Anion::Organic(d, Vec::new(), 0, 0))
}

/// The ion of two or more like esters without a hydrogen atom, where nothing else reads it:
/// "disodium ethane-1,2-diyl bis(sulfate)", "calcium diethyl ethane-1,2-diyl bis(phosphate)".
fn ion_of_like_esters(s: &str) -> Option<Anion> {
    if crate::smallacids::off() || !s.ends_with([')', ']', '}']) || s.to_lowercase().contains("hydrogen") || crate::phosphorus::split_words(s).len() < 2 {
        return None;
    }
    let d = crate::polyesters::structure(s).map(|d| formats::expand_labels(&d))?;
    (d.fragments().len() == 1 && d.atoms.iter().map(|a| a.charge as i32).sum::<i32>() < 0).then(|| Anion::Organic(d, Vec::new(), 0, 0))
}

/// The acid (or alcohol) an organic anion comes from: "benzoate" → benzoic acid,
/// "hexanoate" → hexanoic acid, "phenolate" / "phenoxide" → phenol.
fn organic_anion_of(s: &str) -> Option<Anion> {
    // ("ethane-1,2-bis(olate)" is read as "ethane-1,2-diolate", P-72.2.2.2.2.)
    let mut plain = capital_hydrogen(&crate::iupac::ion_suffix_plain(s));
    // ("S-butyl phenylphosphonothioite" may have its first letter small here, and is no sec-butyl.)
    if let Some((small, large)) = [("s-", "S-"), ("o-", "O-"), ("se-", "Se-"), ("te-", "Te-")].iter().find(|x| plain.starts_with(x.0)).filter(|_| !crate::smallacids::off() && of_thio_acid(&plain.to_lowercase())) {
        plain = format!("{large}{}", &plain[small.len()..]);
    }
    let s: &str = &plain;
    // ("sodium 4-(sulfanylcarbonyl)benzene-1-carbothioate")
    // ("dipotassium O,O′-(ethane-1,2-diyl) bis(carbonodithioate)")
    if let Some(d) = crate::iupac::read_thio_ion(s).or_else(|| crate::thiocarbonic::read_ions_on_one_group(s)).or_else(|| crate::thiocarbonic::read_half_ester_ion(s)) {
        return Some(Anion::Organic(d, Vec::new(), 0, 0));
    }
    let low = s.to_lowercase();
    // ("sodium trihydrogen (4-amino-1-hydroxybutane-1,1-diyl)bis(phosphonate)")
    let kept = |n: usize| low.strip_prefix(crate::rules::MULT.get(n).copied()?)?.strip_prefix("hydrogen ").map(|r| (n as u32, low.len() - r.len()));
    let (keep, s) = match (2..=8).rev().find_map(kept).or_else(|| low.strip_prefix("hydrogen ").map(|r| (1, low.len() - r.len()))) {
        Some((n, from)) if low.len() == s.len() => (n, &s[from..]),
        _ => (0, s),
    };
    let s_low = s.to_lowercase();
    // ("sodium trihydrogen diborate" is the salt of the acid itself.)
    if crate::polyacid::mineral(&s_low) && (keep == 0 || crate::smallacids::off()) {
        return None;
    }
    // "dihydrogen diphosphate", "methyl triphosphate": acids with several acid atoms in a row.
    if let Some((d, sites, kept)) = crate::polyacid::acid_of_ion(&low) {
        let n = sites.len();
        return Some(Anion::Organic(d, sites, kept as u32, n));
    }
    // Two or more like acid groups with ester groups or hydrogen atoms of their own, as their ion is
    // read alone: "calcium ethane-1,2-diyl bis(hydrogen phosphate)", "disodium dimethyl
    // methylenebis(phosphonate)", "sodium hydrogen ethane-1,2-diyl bis(sulfate)".
    if low.ends_with([')', ']', '}']) && !crate::smallacids::off() {
        let words = crate::phosphorus::split_words(&plain);
        let on_the_acid = words.last().is_some_and(|w| !["bis(", "tris(", "tetrakis(", "bis[", "tris["].iter().any(|m| w.starts_with(m)));
        if words.len() > 1 && (low.contains("hydrogen") || on_the_acid) || low.contains("(hydrogen ") {
            let ion = crate::polyesters::structure(&plain).map(|d| formats::expand_labels(&d));
            if let Some(d) = ion.filter(|d| d.fragments().len() == 1 && d.atoms.iter().map(|a| a.charge as i32).sum::<i32>() < 0) {
                return Some(Anion::Organic(d, Vec::new(), 0, 0));
            }
        }
    }
    // The ions of the thio acids of phosphorus and its kin with groups of their own, and those that
    // keep a hydrogen atom: "phenylphosphonodithioate", "S-hydrogen propylphosphonothioate". (A
    // hydrogen atom without its letter is on oxygen.)
    if !crate::smallacids::off() && of_thio_acid(&low) && low.rsplit_once(' ').is_none_or(|x| matches!(x.0, "hydrogen" | "dihydrogen" | "o-hydrogen" | "s-hydrogen" | "se-hydrogen" | "te-hydrogen" | "o,s-dihydrogen" | "o,se-dihydrogen")) {
        let whole = plain.as_str();
        if let Some(d) = ester_ion_of_thio_acid(whole).or_else(|| ion_of_thio_acid(whole)) {
            return Some(Anion::Organic(d, Vec::new(), 0, 0));
        }
    }
    // A half ester that keeps a hydrogen atom, as its ion is read alone: "sodium O-ethyl hydrogen
    // phosphorothioate", "sodium O-ethyl S-hydrogen phosphorothioate" (P-67.1.3.2).
    // (So all esters of the thio acids of arsenic and antimony: "disodium S-ethyl arsorothioate".)
    let of_arsenic = s.contains(' ') && ["arsor", "arson", "stibor", "stibon"].iter().any(|w| s_low.rsplit(' ').next().is_some_and(|l| l.contains(w)));
    if keep == 0 && !crate::smallacids::off() && (s_low.contains("hydrogen ") || of_arsenic) && ["thioate", "selenoate", "telluroate", "thioite", "selenoite", "telluroite", "imidate"].iter().any(|w| s_low.ends_with(w)) {
        if let Some(d) = ester_ion_of_thio_acid(s) {
            return Some(Anion::Organic(d, Vec::new(), 0, 0));
        }
    }
    // The half ester of an acid of carbon with more than two acid groups: "potassium 3-ethyl
    // hydrogen 2-hydroxypropane-1,2,3-tricarboxylate", "disodium 3-ethyl …" (P-65.6.3.3.5).
    if keep == 0 && !crate::smallacids::off() && ["carboxylate", "oate", "citrate", "ellitate"].iter().any(|w| s_low.ends_with(w)) && !s_low.ends_with("thioate") {
        let words = crate::phosphorus::split_words(s);
        if let [groups @ .., last] = &words[..] {
            let left = groups.last().and_then(|w| crate::rules::MULT.iter().take(5).position(|m| w.to_lowercase() == format!("{m}hydrogen"))).map_or(0, |k| k.max(1));
            let groups = &groups[..groups.len() - usize::from(left > 0)];
            let whole = || {
                (1..=4usize).filter(|n| left > 0 || *n > 1).find_map(|n| {
                    let acid = format!("{} {}hydrogen {last}", groups.join(" "), crate::rules::MULT.get(n + left).filter(|_| n + left > 1).copied().unwrap_or(""));
                    let d = formats::expand_labels(&acid_by_name(&acid)?);
                    let sites = acid_sites(&d, false);
                    let whole = d.fragments().len() == 1 && (0..d.atoms.len()).all(|i| d.atoms[i].charge == 0 || of_nitro(&d, i));
                    (whole && sites.len() == n + left && sites.iter().all(|&o| d.neighbors(o).iter().all(|&c| d.atoms[c].el == 6))).then(|| Anion::Organic(d, sites, left as u32, n + left))
                })
            };
            if let Some(an) = (!groups.is_empty() && groups.iter().all(|w| w.to_lowercase().trim_end_matches([')', ']', '}']).ends_with("yl"))).then(whole).flatten() {
                return Some(an);
            }
        }
    }
    // (Of the acids of three-bonded phosphorus and its kin too: "sodium diethyl phosphite".)
    const LOWER: [&str; 12] = ["phosphorochloridite", "arsorochloridite", "stiborochloridite", "phosphite", "phosphoramidite", "phosphonite", "arsorite", "arsenite", "arsonite", "stiborite", "antimonite", "stibonite"];
    // The anion of an acid ester, "ethyl butanedioate" in "sodium ethyl butanedioate"
    // (P-65.6.3.2.3): the ester that keeps its last hydrogen, "ethyl hydrogen butanedioate".
    if keep == 0 && !s_low.ends_with(" phosphate") && !s_low.ends_with(" sulfate") && !s_low.ends_with("phosphonate") {
        if let Some((head, last)) = s.rsplit_once(' ').filter(|(h, l)| (l.to_lowercase().ends_with("ate") || l.eq_ignore_ascii_case("sulfite") || LOWER.iter().any(|w| l.to_lowercase().ends_with(w))) && !h.to_lowercase().ends_with("hydrogen")) {
            let acid = format!("{head} hydrogen {last}");
            if let Some(d) = acid_by_name(&acid) {
                let d = formats::expand_labels(&d);
                // ("O-ethyl hydrogen carbonodithioate": the hydrogen atom is on sulfur.)
                // (On the acid the name ends in, not on a carboxy group in it.)
                let hetero = !crate::smallacids::off() && ["phosph", "ars", "stib", "antimon", "sulf"].iter().any(|w| last.to_lowercase().contains(w));
                // (And of carbonic acid: "sodium 2-carboxyethyl carbonate".)
                let carbonic = !crate::smallacids::off() && last.to_lowercase().starts_with("carbon");
                let of_carbonic = |o: usize| d.neighbors(o).iter().any(|&c| d.atoms[c].el == 6 && d.neighbors(c).iter().all(|&x| d.atoms[x].el != 6));
                let own = |e: u8| -> Vec<usize> { acid_sites_of(&d, false, e).into_iter().filter(|&o| (!hetero || d.neighbors(o).iter().any(|&c| d.atoms[c].el != 6)) && (!carbonic || of_carbonic(o))).collect() };
                let sites = [8u8, 16, 34, 52].into_iter().map(own).find(|v| !v.is_empty()).unwrap_or_default();
                // (Beside another acid of sulfur, phosphorus or boron, that of the last word: "potassium
                // S-(2-sulfoethyl) sulfurothioate", "sodium bis(2-phosphonoethyl) phosphite".)
                let apart = sites.windows(2).any(|w| d.neighbors(w[0]) != d.neighbors(w[1]));
                let sites = suffix_sites(&acid, &d, &sites).filter(|_| !hetero || apart).unwrap_or(sites);
                // (An ester, in one piece and with no charge: "sodium carbonate" after another
                // cation is no ester of sodium.)
                // (A cationic centre of organic chemistry may be in it, in an inner salt.)
                let own_ion = !crate::smallacids::off() && d.fragments().len() == 1;
                let neutral = |i: usize| d.atoms[i].charge == 0 || own_ion && (d.atoms[i].charge > 0 || of_nitro(&d, i));
                if sites.len() == 1 && (0..d.atoms.len()).all(|i| neutral(i) && !is_metal(d.atoms[i].el)) {
                    let n = sites.len();
                    return Some(Anion::Organic(d, sites, 0, n));
                }
            }
        }
    }
    // The esters of such acids of three-bonded phosphorus: "S-(2-acetamidoethyl) phosphorodithioite".
    if keep == 0 && !crate::smallacids::off() && s.contains(' ') && s_low.ends_with("ite") && of_thio_acid(&s_low) {
        if let Some(d) = ester_ion_of_thio_acid(s) {
            return Some(Anion::Organic(d, Vec::new(), 0, 0));
        }
    }
    // (Of arsenic and antimony as of phosphorus: "disodium methyl arsorate".)
    const KIN: [&str; 10] = [" arsorate", " arsenate", " stiborate", " antimonate", " phosphite", " arsorite", " arsenite", " stiborite", " antimonite", " borate"];
    if s.contains(' ') && !s.contains(',') && !s.contains('-') && !s.ends_with(" phosphate") && !s.ends_with(" sulfate") && !s.ends_with("phosphonate") && !KIN.iter().any(|w| s.ends_with(w)) && (crate::smallacids::off() || !s.ends_with(" phosphorimidate")) {
        return None;
    }
    // (Two of an anion are counted, not read as one: "bis(dinitroazanide)".)
    if s.ends_with([')', ']', '}']) && counted_anion(s).is_some_and(|(_, one)| hydride_anion(one)) {
        return None;
    }
    // N⁻ anions are read with their charge: "bis(trifluoromethanesulfonyl)azanide"; so are
    // anions named with "oxido" ("…[methyl(oxido)phosphoryl]acetamide").
    if (["silanolate", "germanolate", "stannanolate"].iter().any(|w| s_low.ends_with(w)) || s_low.contains("oxido") || s_low.contains("sulfonato") || s_low.contains("sulfinato") || s_low.contains("phosphonato") || ["thioato", "selenoato", "selenonato", "seleninato", "telluronato", "tellurinato", "carboxylato"].iter().any(|w| s_low.contains(w)) && !crate::smallacids::off() || s_low.ends_with("fluoridodithioate") || hydride_anion(&s_low)) && keep == 0 {
        let d = formats::expand_labels(&acid_by_name(s)?);
        return Some(Anion::Organic(d, Vec::new(), 0, 0));
    }
    if s_low.ends_with("aminoxide") {
        return Some(Anion::Organic(formats::expand_labels(&crate::ionwords::read(s)?), Vec::new(), 0, 0));
    }
    // The hydroxy groups of a multiplied name have all lost their hydrogen:
    // "4,4′-(propane-2,2-diyl)diphenolate" is read with its charges.
    if keep == 0 && s_low.trim_end_matches([')', ']', '}']).ends_with("olate") && multiplied_units(s) > 1 {
        let charge = |d: &Doc| d.atoms.iter().map(|a| a.charge as i32).sum::<i32>();
        if let Some(d) = acid_by_name(s).map(|d| formats::expand_labels(&d)).filter(|d| charge(d) <= -2 && d.fragments().len() == 1) {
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
    let one_left = [" phosphate"].into_iter().chain(KIN).find_map(|w| s.strip_suffix(w)?.strip_suffix(" hydrogen").map(|h| (h, w)));
    // ("sodium ethyl hydrogen N-methylphosphorimidate")
    let imidate = || s.rsplit_once(' ').filter(|x| x.1.ends_with("phosphorimidate") && !crate::smallacids::off()).and_then(|(h, w)| h.strip_suffix(" hydrogen").map(|h| (h, format!(" {w}"))));
    if let Some((head, w)) = one_left.map(|(h, w)| (h, w.to_string())).or_else(imidate).filter(|x| keep == 0 && !x.0.ends_with("di")) {
        if let Some(d) = acid_by_name(&format!("{head} dihydrogen{w}")) {
            let d = formats::expand_labels(&d);
            let sites = places_of_the_acid(&d, head, &w);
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
    if let Some((head, w)) = KIN.iter().find_map(|w| s.strip_suffix(w).map(|h| (h, w))).filter(|x| !x.0.ends_with("hydrogen")) {
        acids.push((format!("{head} dihydrogen{w}"), false));
    }
    // ("dipotassium benzyl N-methylphosphorimidate")
    if let Some((head, last)) = s.rsplit_once(' ').filter(|(h, l)| l.ends_with("phosphorimidate") && !h.ends_with("hydrogen") && !crate::smallacids::off()) {
        acids.push((format!("{head} dihydrogen {last}"), false));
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
    // (An ester that keeps hydrogen atoms has been read by now: "2-sulfoethyl hydrogen phosphate"
    // is no salt of an acid of that name.)
    let half = s.contains(" hydrogen phosph") && s.ends_with("phosphate") && !crate::smallacids::off();
    if let Some(stem) = s.strip_suffix("ate").filter(|_| !half) {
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
        let Some(d) = acid_by_name(&acid) else { continue };
        let d = formats::expand_labels(&d);
        let mut sites = match [("thiol", 16), ("selenol", 34), ("tellurol", 52)].iter().find(|x| acid.ends_with(x.0)) {
            Some(&(_, e)) => acid_sites_of(&d, true, e),
            None => acid_sites(&d, alcohol),
        };
        // (An ester of a thio acid of phosphorus gives up that on oxygen and that on sulfur, before a
        // carboxy group in it: "diammonium S-(4-carboxyphenyl) phosphorotrithioate".)
        if !alcohol && !crate::smallacids::off() && of_thio_acid(&s_low) {
            let on_centre = |&i: &usize| d.neighbors(i).first().is_some_and(|&c| matches!(d.atoms[c].el, 15 | 33 | 51));
            let heavy: Vec<usize> = [16, 34, 52].into_iter().flat_map(|e| acid_sites_of(&d, false, e)).filter(on_centre).collect();
            sites.extend(heavy.into_iter().filter(|_| sites.iter().any(on_centre)).collect::<Vec<_>>());
        }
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
        // (A thio acid of carbon or sulfur gives up its own hydrogen, before that of an acid group
        // among its prefixes: "4-carboxybenzene-1-sulfonothioate".)
        let of_thio = !alcohol && !crate::smallacids::off() && !of_thio_acid(&s_low) && ["thioate", "selenoate", "telluroate"].iter().any(|w| s_low.trim_end_matches(')').ends_with(w));
        let heavy: Vec<usize> = if of_thio { [16, 34, 52].into_iter().flat_map(|e| acid_sites_of(&d, false, e)).collect() } else { Vec::new() };
        // (So many of them as the ending says: "dipotassium benzene-1,4-dicarbodithioate".)
        let said = crate::iupac::thio_groups_said(&s_low).filter(|k| of_thio && *k == heavy.len() && *k > keep as usize);
        if let Some(k) = said {
            own = Some(k);
            sites = heavy.iter().copied().chain(sites.iter().copied().filter(|i| !heavy.contains(i))).collect();
        } else if heavy.len() > keep as usize && sites.iter().any(|i| !heavy.contains(i)) {
            own = Some(heavy.len());
            sites = heavy.iter().copied().chain(sites.iter().copied().filter(|i| !heavy.contains(i))).collect();
        } else if sites.len() > 1 {
            if let Some(v) = suffix_sites(&acid, &d, &sites).filter(|v| v.len() > keep as usize) {
                own = Some(v.len());
                let rest: Vec<usize> = sites.iter().copied().filter(|o| !v.contains(o)).collect();
                // (A hydroxy group that a prefix names is no acid place of the salt.)
                sites = if alcohol { v } else { v.into_iter().chain(rest).collect() };
            }
        }
        // (All places on the one atom of phosphorus, boron or their kin lose their hydrogen; to ask
        // the namer for each of them would lead back here.)
        let centre = |i: usize| d.neighbors(i).first().copied();
        if sites.len() > 1 && own.is_none() && !crate::smallacids::off() && centre(sites[0]).is_some_and(|c| d.atoms[c].el != elements::C) && sites.iter().all(|&i| centre(i) == centre(sites[0])) {
            own = Some(sites.len());
        }
        if keep == 0 && sites.len() > 1 && own.is_none() {
            // Any one of them: where several bear it the molecule is symmetrical and they are
            // the same place ("3-carboxypropanoate" from either end of butanedioic acid).
            // (Or by the name that the ion had before: "sodium (2-carboxyethoxy)formate".)
            let older = || if crate::smallacids::off() { None } else { crate::smallacids::without(|| named_sites(&d, &sites, s)).first().copied() };
            if let Some(o) = named_sites(&d, &sites, s).first().copied().or_else(older) {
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
        // "sodium hydrogen 2-(carboxylatomethyl)benzoate" (P-65.6.2.3.1): the charge is on the group
        // that a prefix names, and the hydrogen atom then on the other.
        let charged = (0..d.atoms.len()).filter(|&i| d.atoms[i].charge < 0 && !of_nitro(&d, i)).count();
        if keep > 0 && sites.len() == keep as usize && charged > 0 && !crate::smallacids::off() {
            return Some(Anion::Organic(d, sites, keep, keep as usize));
        }
    }
    // Other esters of such thio acids.
    if keep == 0 && !crate::smallacids::off() && s.contains(' ') && of_thio_acid(&s_low) {
        return ester_ion_of_thio_acid(s).map(|d| Anion::Organic(d, Vec::new(), 0, 0));
    }
    None
}

/// The acid places of the acid that an ester's name ends in (`word`), not those of another acid
/// group among the ester's groups (`head`): "2-sulfoethyl dihydrogen phosphate",
/// "1-(phosphonooxy)propan-2-yl dihydrogen phosphate".
fn places_of_the_acid(d: &Doc, head: &str, word: &str) -> Vec<usize> {
    let all = acid_sites(d, false);
    if crate::smallacids::off() {
        return all;
    }
    let el = [("ars", 33u8), ("stib", 51), ("antimon", 51), ("borate", 5)].iter().find(|x| word.contains(x.0)).map_or(15, |x| x.1);
    let centre = |o: usize| d.neighbors(o).first().copied().unwrap_or(o);
    let own: Vec<usize> = all.into_iter().filter(|&o| d.atoms[centre(o)].el == el && !d.neighbors(centre(o)).iter().any(|&n| d.atoms[n].el == 6)).collect();
    if own.iter().all(|&o| centre(o) == centre(own[0])) {
        return own;
    }
    // (By what the word says of its atom: "2-(phosphonoamino)ethyl hydrogen phosphite".)
    let mut centres: Vec<usize> = own.iter().map(|&o| centre(o)).collect();
    centres.sort_unstable();
    centres.dedup();
    if let Some(c) = centre_by_word(d, &centres, word) {
        return own.into_iter().filter(|&o| centre(o) == c).collect();
    }
    let halide = match el {
        15 if word.trim() == "phosphate" => "phosphorodichloridate",
        33 => "arsorodichloridate",
        _ => return Vec::new(),
    };
    places_of_halide(&format!("{head} {halide}"), 17, d, &own).unwrap_or_default()
}

/// The ion of such a half ester as the full one, with the hydrogen atoms that the name leaves out
/// taken from oxygen: "S-ethyl hydrogen phosphoroselenothioate".
fn from_the_full_ester(s: &str) -> Option<Doc> {
    let (head, word) = s.rsplit_once(' ').filter(|x| !crate::smallacids::off() && x.1.contains("selenothio"))?;
    let (groups, held) = head.strip_suffix(" hydrogen").map_or((head, 0), |g| (g, 1));
    if groups.contains("hydrogen") {
        return None;
    }
    let full = crate::names::name_to_structure(&format!("{groups} dihydrogen {word}"))?;
    let mut d = formats::expand_labels(&full);
    let sites = acid_sites(&d, false);
    let [first, second] = sites[..] else { return None };
    for o in [first, second].into_iter().skip(held) {
        d.atoms[o].charge = -1;
        d.atoms[o].hydrogens = None;
    }
    Some(d)
}

/// The ion of an ester of a thio acid of phosphorus, arsenic or antimony, in one piece.
fn ester_ion_of_thio_acid(s: &str) -> Option<Doc> {
    let written = s;
    let s = &s.to_lowercase();
    let d = crate::phosphorus::structure(s).or_else(|| crate::phosphorus::kin(s)).map(|d| formats::expand_labels(&d)).or_else(|| from_the_full_ester(written))?;
    (d.fragments().len() == 1 && d.atoms.iter().map(|a| a.charge as i32).sum::<i32>() < 0 && !d.atoms.iter().any(|a| is_metal(a.el))).then_some(d)
}

/// Whether a name ends in the word of an ion of a thio, seleno or telluro acid of phosphorus,
/// arsenic or antimony.
fn of_thio_acid(low: &str) -> bool {
    let last = low.rsplit(' ').next().unwrap_or_default();
    ["phosphor", "phosphon", "phosphin", "arsor", "arson", "arsin", "stibor", "stibon", "stibin"].iter().any(|w| last.contains(w))
        && ["thioate", "selenoate", "telluroate", "thioite", "selenoite", "telluroite"].iter().any(|w| last.ends_with(w))
}

/// The ion of a phosphinothioic acid or one of its kin with its two groups in one word, the second
/// in marks, which is no ester: "methyl(phenyl)phosphinothioate".
pub(crate) fn two_groups_on_thio_acid(name: &str) -> Option<Doc> {
    let name = name.trim();
    let rest = &name[name.rfind([')', ']', '}'])? + 1..];
    let acid = ["phosphin", "arsin", "stibin"].iter().any(|w| rest.strip_prefix(w).is_some_and(|r| ["othio", "odithio", "oseleno", "odiseleno", "otelluro"].iter().any(|x| r.starts_with(x))));
    // (One word: a space outside the marks makes the first group an ester's.)
    if !acid || crate::smallacids::off() || !of_thio_acid(rest) || crate::phosphorus::split_words(name).len() != 1 || name.starts_with(['(', '[', '{']) && !name.contains(")(") && !name.contains("](") && !name.contains(")[") {
        return None;
    }
    ion_of_thio_acid(name)
}

/// The ion of such an acid without its acid hydrogen atoms: "phenylphosphonodithioate". One that
/// the name keeps is on oxygen, or on the atom of its letter: "S-hydrogen P-ethylphosphonimidothioate".
pub(crate) fn ion_of_thio_acid(s: &str) -> Option<Doc> {
    if let Some((front, last)) = s.rsplit_once(' ') {
        const FRONTS: [(&str, &[u8]); 8] =
            [("hydrogen", &[8]), ("dihydrogen", &[8, 8]), ("O-hydrogen", &[8]), ("S-hydrogen", &[16]), ("Se-hydrogen", &[34]), ("Te-hydrogen", &[52]), ("O,S-dihydrogen", &[8, 16]), ("O,Se-dihydrogen", &[8, 34])];
        let held = FRONTS.iter().find(|x| x.0.eq_ignore_ascii_case(front))?.1;
        let mut d = ion_of_thio_acid(last)?;
        // (The heavier atom may have the double bond there: the hydrogen atom is on it all the same.)
        let doubled = |b: &crate::doc::Bond, d: &Doc| b.order == 2 && held.iter().any(|&e| e != 8 && (d.atoms[b.a].el == e || d.atoms[b.b].el == e));
        if let Some(k) = d.bonds.iter().position(|b| doubled(b, &d)).filter(|_| !(0..d.atoms.len()).any(|i| d.atoms[i].charge == -1 && d.atoms[i].el != 8)) {
            let heavy = if d.atoms[d.bonds[k].a].el == 8 || matches!(d.atoms[d.bonds[k].a].el, 15 | 33 | 51) { d.bonds[k].b } else { d.bonds[k].a };
            let centre = d.bonds[k].other(heavy);
            let o = d.neighbors(centre).into_iter().find(|&o| d.atoms[o].el == 8 && d.atoms[o].charge == -1)?;
            let to_oxygen = d.find_bond(centre, o)?;
            d.bonds[k].order = 1;
            d.bonds[to_oxygen].order = 2;
            d.atoms[o].charge = 0;
            d.atoms[heavy].charge = -1;
        }
        for &el in held {
            let i = (0..d.atoms.len()).find(|&i| d.atoms[i].el == el && d.atoms[i].charge == -1 && !of_nitro(&d, i))?;
            d.atoms[i].charge = 0;
        }
        return d.atoms.iter().any(|a| a.charge < 0 && a.el != 8 || a.charge < 0).then_some(d);
    }
    let acid = match s.strip_suffix("ate") {
        Some(h) => format!("{h}ic acid"),
        None => format!("{}ous acid", s.strip_suffix("oite")?),
    };
    let mut d = formats::expand_labels(&acid_by_name(&acid)?);
    let own = |d: &Doc, i: usize| {
        matches!(d.atoms[i].el, 8 | 16 | 34 | 52) && d.atoms[i].charge == 0 && d.implicit_h(i) == 1 && matches!(d.neighbors(i)[..], [c] if matches!(d.atoms[c].el, 15 | 33 | 51))
    };
    let sites: Vec<usize> = (0..d.atoms.len()).filter(|&i| own(&d, i)).collect();
    for &i in &sites {
        d.atoms[i].charge = -1;
        d.atoms[i].hydrogens = None;
    }
    (!sites.is_empty()).then_some(d)
}

/// The name of a thio acid without the atoms its hydrogen is on: "propanethioic" of
/// "propanethioic S-acid", "phenylphosphonothioic" of "phenylphosphonothioic O,O-acid".
fn without_acid_letters(a: &str) -> Option<&str> {
    let (stem, last) = a.rsplit_once(' ')?;
    let letters = last.strip_suffix("-acid")?;
    let several = letters.contains(',') && crate::smallacids::off();
    (!several && letters.split(',').all(|l| ["O", "S", "Se", "Te"].contains(&l))).then_some(stem)
}

/// Whether an oxygen atom is one of a nitro group.
fn of_nitro(d: &Doc, i: usize) -> bool {
    d.atoms[i].el == 8 && d.neighbors(i).iter().any(|&n| d.atoms[n].el == 7 && d.atoms[n].charge == 1 && d.neighbors(n).iter().filter(|&&o| d.atoms[o].el == 8).count() == 2)
}

thread_local! {
    /// Set while a name is tried as an ion by itself, which is the last thing it can be: the acids
    /// it may come from are then read by the rules alone, not in every way a name can be meant.
    static BY_RULES: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
    /// Set while the places of a group without a number are looked for, which takes many readings.
    static NO_LONE_ION: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Reads without trying the names as ions by themselves.
/// The switches of this reader, as a number.
pub(crate) fn reading_state() -> u64 {
    [BY_RULES.with(|b| b.get()), NO_LONE_ION.with(|b| b.get()), IN_BASE.with(|b| b.get())].iter().fold(0, |n, b| 2 * n + u64::from(*b))
}

pub(crate) fn without_lone_ions<T>(f: impl FnOnce() -> T) -> T {
    let before = NO_LONE_ION.with(|b| b.replace(true));
    let r = f();
    NO_LONE_ION.with(|b| b.set(before));
    r
}

/// The structure of an acid an ion may come from.
fn acid_by_name(name: &str) -> Option<Doc> {
    if !BY_RULES.with(|b| b.get()) {
        return crate::names::name_to_structure(name);
    }
    // (The usual words of the acids of arsenic are not among the rules: "diethyl hydrogen arsenate".)
    if name.contains("arsen") {
        return crate::names::name_to_structure(name);
    }
    crate::polyesters::structure(name).or_else(|| crate::iupac::name_to_structure(name)).or_else(|| crate::phosphorus::structure(&name.to_lowercase().replace('\'', "′")))
}

/// The anion of an acid of phosphorus and its kin or of boron by its name alone, read as its salts
/// have it: "ethylboronate", "hydrogen ethylboronate", "N-ethylphosphoramidate", "diethyl borate".
pub(crate) fn lone_ion(name: &str) -> Option<Doc> {
    let last = name.rsplit(' ').next()?.trim_end_matches([')', ']', '}']).to_lowercase();
    let acid = ["phosph", "ars", "stib", "boron", "borin", "borate", "borothio", "sulfurothio", "sulfurodithio", "sulfuroseleno"].iter().any(|w| last.contains(w));
    // ("N-ethyl-N-methylcarbamate": with both letters it is no ester without its space.)
    let acid = acid || last.contains("carbam") && last.starts_with("n-") && last.matches("n-").count() == 2;
    // ("benzene-1,4-dicarbodithioate", "butanebis(thioate)")
    let acid = acid || !name.contains(' ') && crate::iupac::thio_groups_said(name).is_some();
    if !acid || !last.ends_with("ate") && !last.ends_with("ite") || crate::smallacids::off() || NO_LONE_ION.with(|b| b.get()) {
        return None;
    }
    let before = BY_RULES.with(|b| b.replace(true));
    let anion = organic_anion(name);
    BY_RULES.with(|b| b.set(before));
    let Anion::Organic(mut d, sites, keep, own) = anion? else { return None };
    if sites.is_empty() && of_thio_acid(&name.to_lowercase()) && d.atoms.iter().map(|a| a.charge as i32).sum::<i32>() < 0 {
        return Some(d);
    }
    // (The hydrogen atoms the name counts have to be there.)
    if keep == 0 && name.to_lowercase().split(' ').any(|w| w.ends_with("hydrogen")) {
        return None;
    }
    // (With a cation in it, "disodium phosphate", it is no anion by itself.)
    let charges = own.checked_sub(keep as usize).filter(|n| (1..=sites.len()).contains(n) && d.fragments().len() == 1)?;
    for &o in &sites[..charges] {
        d.atoms[o].charge = -1;
        d.atoms[o].hydrogens = None;
    }
    Some(d)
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
        // (A thiol's on silicon and its kin too: "sodium trimethylsilanethiolate".)
        let on_silane = el != elements::O && matches!(d.atoms[x].el, 14 | 32 | 50) && !crate::smallacids::off();
        let ok = if alcohol { d.atoms[x].el == elements::C && (!oxo || el == 16) || on_silane } else { matches!(d.atoms[x].el, 5 | 6 | 15 | 16 | 33 | 34 | 51) && (oxo || matches!(d.atoms[x].el, 5 | 15 | 33 | 51)) };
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
pub(crate) fn states_charge(name: &str) -> bool {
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
            let three = words[i..] == ["phosphite"] && cats.iter().any(|c| c.count == Some(3)) && charges_adding_to(&cats, 3).is_some();
            let an = if three && !crate::smallacids::off() { Anion::Ion(PHOSPHITE, 3) } else { an };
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
    with_hydrogen_ions(&owords[..owords.len().min(words.len())]).map(|smi| smi + &".O".repeat(water as usize))
}

/// A salt that keeps hydrogen atoms between its anions: "potassium trihydrogen dioxalate",
/// "sodium hydrogen diacetate". The hydrogen ions are counted as those of caesium, and each is then
/// put on the anion with the most charges left.
fn with_hydrogen_ions(words: &[&str]) -> Option<String> {
    if crate::smallacids::off() {
        return None;
    }
    let at = words.iter().position(|w| w.to_lowercase().ends_with("hydrogen")).filter(|&k| k > 0 && k + 1 < words.len())?;
    let h = crate::rules::MULT.iter().take(13).position(|m| words[at].to_lowercase() == format!("{m}hydrogen"))?.max(1);
    let mut cats = words[..at].iter().map(|w| cation_word(&w.to_lowercase())).collect::<Option<Vec<_>>>()?;
    const STAND_IN: u8 = 55;
    if cats.iter().any(|c| matches!(c.cat, Cat::Element(STAND_IN))) {
        return None;
    }
    cats.push(CatWord { cat: Cat::Element(STAND_IN), count: Some(h as u32), q: Some(1) });
    let after = words[at + 1..].join(" ");
    counted_anion(&after)?;
    let mut d = formats::parse_smiles(&counted_ions(&cats, &[&after])?).ok()?;
    let stand: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].el == STAND_IN).collect();
    if stand.len() != h {
        return None;
    }
    let parts = d.fragments();
    for _ in 0..h {
        let open = |f: &Vec<usize>| -> Vec<usize> { f.iter().copied().filter(|&i| d.atoms[i].charge == -1 && matches!(d.atoms[i].el, 8 | 16 | 34) && !of_nitro(&d, i)).collect() };
        let most = parts.iter().map(|f| open(f).len()).max().filter(|n| *n > 0)?;
        let o = *parts.iter().map(open).find(|v| v.len() == most)?.last()?;
        d.atoms[o].charge = 0;
        d.atoms[o].hydrogens = None;
    }
    d.remove_atoms(&stand.into_iter().collect());
    Some(formats::write_smiles_stereo(&d))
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
    let frags = d.fragments();
    // (Rings of a metallocene that could not be joined to their metal are no ions of a salt.)
    if (0..d.atoms.len()).any(|i| crate::metallocene::rank(d.atoms[i].el).is_some() && d.atoms[i].charge == 2 && d.neighbors(i).is_empty()) && crate::chem::sssr(&d).iter().filter(|r| r.len() == 5 && r.iter().all(|&i| d.atoms[i].el == 6) && r.iter().any(|&i| d.atoms[i].charge == -1)).count() > 1 {
        return None;
    }
    let part = |f: &Vec<usize>| d.extract(&Selection { atoms: f.iter().copied().collect(), ..Default::default() });
    let mut cations: Vec<String> = Vec::new();
    let mut anions: Vec<String> = Vec::new();
    let mut water = 0;
    let mut total = 0;
    // Hydrogen ions drawn apart from the acid, where it is not known which group has them: "sodium
    // hydrogen 2-(carboxylatomethyl)benzoate" (P-65.6.2.3.1).
    let mut hydrons = 0u32;
    // A cation with carbon (an "-ium" ion): then the numbers of mixed ions are written.
    let mut organic_cation = false;
    let mut organic_anions = true;
    let mut complex = false;
    let mut acids: std::collections::HashSet<String> = Default::default();
    for f in &frags {
        let q: i32 = f.iter().map(|&i| d.atoms[i].charge as i32).sum();
        total += q;
        let p = part(f);
        if q == 1 && p.atoms.len() == 1 && p.atoms[0].el == 1 && p.atoms[0].isotope == 0 && !crate::smallacids::off() {
            hydrons += 1;
            continue;
        }
        if q == 0 {
            if p.atoms.len() == 1 && p.atoms[0].el == elements::O && p.atoms[0].isotope == 0 && p.implicit_h(0) == 2 {
                water += 1;
                continue;
            }
            return None;
        }
        if q > 0 {
            organic_cation |= p.atoms.iter().any(|a| a.el == elements::C);
            complex |= complex_ion(&p);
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
            // (With "-ite" too: "calcium bis(ethyl hydrogen phosphite)".)
            // (So those of alcohols and thiols: "lead tetraphenoxide", P-63.8.1.)
            let of_alcohol = of_acid && !crate::smallacids::off() && ["olate", "ethoxide", "propoxide", "butoxide", "phenoxide"].iter().any(|w| ending.ends_with(w));
            let of_acid = (of_acid && (ending.ends_with("ate") && !ending.ends_with("olate") || ending.ends_with("ite") && !crate::smallacids::off()) && n != "oxalate") || of_alcohol || hydride_anion(ending);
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
        let units = gcd(gcd(gcd(cations.len() as u32, anions.len() as u32), water), hydrons);
        if units > 1 {
            cations.truncate(cations.len() / units as usize);
            anions.truncate(anions.len() / units as usize);
            water /= units;
            hydrons /= units;
        }
    }
    // The hydrogen ions are shared out to the anions, "antimony tris(hydrogen butanedioate)", or
    // are counted beside the cations, "sodium hydrogen diacetate".
    let mut between = String::new();
    if hydrons > 0 {
        if anions.iter().any(|a| *a != anions[0] || a.contains("hydrogen")) {
            return None;
        }
        let word = |n: u32| Some(format!("{}hydrogen", if n == 1 { "" } else { times(n as usize, false)? }));
        if hydrons % anions.len() as u32 == 0 {
            let name = format!("{} {}", word(hydrons / anions.len() as u32)?, anions[0]);
            if acids.contains(&anions[0]) {
                acids.insert(name.clone());
            }
            anions.iter_mut().for_each(|a| *a = name.clone());
        } else {
            between = format!("{} ", word(hydrons)?);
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
        let mut name = cs.iter().map(cation).chain((!between.is_empty()).then(|| between.trim_end().to_string())).chain(as_.iter().map(anion)).collect::<Vec<_>>().join(" ");
        if water > 0 {
            let h = HYDRATES.iter().find(|h| h.1 == water && h.0 != "hydrate").map(|h| h.0)?;
            name = format!("{} {}", name, h);
        }
        return Some(name);
    }
    // Ions of one kind drawn more than once: the preferred name writes how many, with a
    // multiplying prefix on the cation ("disodium methylphosphonite", P-67.1.3.1). The anion's
    // number follows from the cation's charge, so it is not written ("iron(III) chloride").
    let complex_anion = anions.iter().any(|a| states_charge(a));
    let multiplied = |mut v: Vec<String>| {
        v.sort();
        let n = v.len();
        v.dedup();
        // A name with the charge in it already says how many ("titanium(III) oxide"), so it
        // takes no prefix. (Not one that ends in marks for another reason:
        // "tris[ethane-1,2-bis(aminium)] bis(phosphate)".)
        // (Nor does it beside a complex ion: "potassium hexacyanidoferrate(II)".)
        if v.len() != 1 || n == 1 || !multiply || states_charge(&v[0]) || complex_anion {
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
        format!("{} {between}{}", multiplied(cations), counted)
    } else if multiply && !UNCOUNTED_ANIONS.with(|c| c.get()) && !organic_cation && !complex && organic_anions && anions.len() > 1 && kinds(&anions) == 1 && kinds(&cations) == 1 {
        let bare: Vec<String> = cations.iter().map(|c| c.rsplit_once('(').filter(|(_, r)| roman_value(&r.trim_end_matches(')').to_lowercase()).is_some()).map_or(c.clone(), |(b, _)| b.to_string())).collect();
        format!("{} {between}{}", multiplied(bare), multiplied_anion(&anions[0], anions.len()))
    } else if numbers && !numbered && cations.len() > 1 && anions.len() > 1 && kinds(&anions) == 1 && kinds(&cations) == 1 {
        // The metal has its number, so the anion has one as well: "dialuminium tris(sulfate)".
        let n = anions.len();
        format!("{} {between}{}", multiplied(cations), multiplied_inorganic(&anions[0], n))
    } else if !between.is_empty() {
        let n = anions.len();
        format!("{} {between}{}", multiplied(cations), if organic_anions { multiplied_anion(&anions[0], n) } else { multiplied_inorganic(&anions[0], n) })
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
    // "di-tert-butoxide", "di(propan-2-olate)", "bis(ethanethiolate)".
    if let ("tert-butoxide", Some(w)) = (name, times(n, false)) {
        return format!("{w}-{name}");
    }
    let of_alcohol = name.strip_suffix("olate").filter(|h| !["thi", "selen", "tellur"].iter().any(|w| h.ends_with(w)));
    if let Some(h) = of_alcohol.filter(|h| h.ends_with('-') || h.ends_with("an")) {
        let plain = crate::iupac::unsubstituted_alkyl(&if h.ends_with('-') { format!("{h}yl") } else { format!("{h}-1-yl") });
        return times(n, !plain).map_or(name.to_string(), |w| crate::iupac::nest_enclosures(&format!("{w}({name})")));
    }
    let stem = name.strip_suffix("carboxylate").unwrap_or(name);
    let plain = name.chars().all(|c| c.is_ascii_lowercase())
        && !["thiolate", "selenolate", "tellurolate"].iter().any(|w| name.ends_with(w))
        && !stem.contains("yl")
        && !name.ends_with("carboxylate")
        && !name.ends_with("sulfonate")
        // ("diethanethioate" would read as a diethane: "bis(ethanethioate)".)
        && !name.ends_with("thioate")
        && !name.ends_with("selenoate")
        && !name.ends_with("telluroate")
        // ("bis(thionitrate)", beside the prefix "dithio".)
        && !name.starts_with("thionitr")
        && !["chloro", "bromo", "fluoro", "iodo", "hydroxy", "amino", "nitro", "oxo", "cyano", "sulfanyl", "cyclo", "di", "tri", "tetra", "oxy", "azido", "cyanato", "amido", "imino", "sulfo", "phosphono"].iter().any(|w| stem.contains(w) && name != "nitrite");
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
    let mut q = (k * aq / x) as i32;
    // A metal of one charge only: with too many anions these keep hydrogen atoms, "aluminium
    // tris(ethyl phosphate)" being that of the half ester; "calcium tris(chloroacetate)" is none.
    let own = match z {
        4 | 12 | 20 | 30 | 38 | 48 | 56 | 88 => Some(2),
        13 | 21 | 31 | 39 | 57 => Some(3),
        _ => None,
    };
    let mut kept = 0;
    if let Some(own) = own.filter(|o| *o != q) {
        let each = own as u32 * x / k;
        if each == 0 || each * k != own as u32 * x || each > aq || !matches!(an, Anion::Organic(..)) {
            return None;
        }
        (q, kept) = (own, aq - each);
    }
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
            for &i in sites.iter().take((*own - *keep as usize).checked_sub(kept as usize)?) {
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

/// Whether an ion is a complex: a transition metal with its ligands. (Ferrocene in an organic ion
/// is a ring of it, and permanganate, chromate and mercury(I) have names of their own.)
fn complex_ion(p: &Doc) -> bool {
    let metal = |i: usize| elements::category(p.atoms[i].el) == 9;
    let q = -p.atoms.iter().map(|a| a.charge as i32).sum::<i32>();
    (0..p.atoms.len()).any(|i| metal(i) && p.neighbors(i).into_iter().any(|j| !metal(j)) && !crate::metallocene::is_centre(p, i)) && !ANIONS.iter().any(|a| a.2 == q && same_ion(p, a.1))
}

fn name_cation(p: &Doc, q: i32) -> Option<String> {
    // A complex: "tris(2,2′-bipyridine)ruthenium(II) hexafluorophosphate",
    // "bis(η⁵-cyclopentadienyl)iron(1+) tetrafluoroborate".
    if complex_ion(p) {
        return crate::complex::complex_name(p).filter(|n| states_charge(n) && !n.contains([' ', '—']));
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
        // ("(carboxymethyl)(methyl)phosphinothioic O-acid": its letter goes with the hydrogen.)
        let bare_acid = bare.strip_suffix("-acid").and_then(|h| h.rsplit_once(' ')).filter(|_| !crate::smallacids::off()).map(|x| format!("{} acid", x.0));
        let whole = bare_acid.as_deref().unwrap_or(bare);
        let ate = whole.strip_suffix("ic acid").map(|h| format!("{h}ate")).or_else(|| whole.strip_suffix("ous acid").map(|h| format!("{h}ite")))?;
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

pub(crate) fn name_anion(p: &Doc, q: i32) -> Option<String> {
    if complex_ion(p) {
        return crate::complex::complex_name(p).filter(|n| states_charge(n) && !n.contains([' ', '—']));
    }
    crate::iupac::without_acid_ions(|| {
        let mut usual = anion_of_acid(p, q);
        // An anion on phosphorus or its kin comes before every neutral group, an acid of carbon as
        // well: "sodium (2-carboxyethyl)(methyl)phosphinate" (P-41).
        let centres: Vec<u8> = (0..p.atoms.len()).filter(|&i| p.atoms[i].charge < 0).filter_map(|i| p.neighbors(i).first().map(|&j| p.atoms[j].el)).collect();
        // (Or a name of another kind that no such acid gives: "trioxidophosphate(3−)", "thiosulfate".)
        let on_centre = |n: &String| {
            let last = n.trim_end_matches([')', ']', '}']);
            let last = last.rsplit(|c: char| !c.is_ascii_alphabetic()).next().unwrap_or(last);
            oxoacid_element(last).is_some_and(|e| centres.contains(&e)) || !n.contains("ox") && !n.ends_with(" acid") && ["ate", "ite"].iter().any(|e| last.ends_with(e)) && last.contains("id")
        };
        // Of several such acids the one with the charge is the parent: "sodium 2-boronoethyl
        // hydrogen phosphate", "disodium 2-(phosphonooxy)ethyl phosphate". The name says how many
        // hydrogen atoms this one has left, so it is read back.
        if let Some(c) = one_charged_acid(p) {
            let fits = |n: &String| ion_reads(n, p, q);
            // (Its hydrogen atoms alone are counted before it, those of a prefix are not.)
            let held = p.neighbors(c).into_iter().filter(|&o| matches!(p.atoms[o].el, 8 | 16 | 34 | 52) && p.atoms[o].charge == 0 && p.degree(o) == 1 && p.implicit_h(o) == 1).count();
            let counted = |n: &String| n.ends_with([')', ']', '}']) || hydrogens_said(n) == held;
            // (A charge that a prefix says is on another acid than the parent.)
            let in_prefix = |n: &String| ["(oxido", "oxido)", "oxido(", "onato)", "onatoo", "onatoa", "onatos", "onatom", "onatoe", "onatop", "onatob"].iter().any(|w| n.contains(w))
                // (Or its hydroxy group: "[(hydroxyphosphanediyl)bis(oxyethane-2,1-diyl)]bis(phosphonate)".)
                || n.contains(")bis(") && ["(hydroxyphosph", "(hydroxyars", "(hydroxybor", "(hydroxystib"].iter().any(|w| n.contains(w));
            if !usual.as_ref().is_some_and(|n| on_centre(n) && !in_prefix(n) && counted(n) && fits(n)) {
                if let Some(n) = crate::iupac::named_from_centre(p, c, || anion_of_acid(p, q)).filter(|n| on_centre(n) && counted(n) && fits(n)) {
                    return Some(n);
                }
                usual = usual.filter(fits);
            }
        }
        if crate::iupac::acid_parent() || usual.as_ref().is_some_and(on_centre) {
            return usual;
        }
        // Several of them with charges that no multiplied name takes together: the one on which the
        // acid itself is named, "tetrasodium 4-[(phosphonatooxy)methyl]phenyl phosphate" (P-41).
        if let Some(c) = parent_of_charged_acids(p) {
            if let Some(n) = crate::iupac::named_from_centre(p, c, || anion_of_acid(p, q)).filter(|n| on_centre(n) && ion_reads(n, p, q)) {
                return Some(n);
            }
        }
        crate::iupac::named_on_acid(p).or(usual)
    })
}

/// Of two or more noncarbon acids that have all the charges of an ion, the one that the neutral
/// compound has as its parent.
fn parent_of_charged_acids(p: &Doc) -> Option<usize> {
    if crate::smallacids::off() || crate::iupac::own_centre().is_some() {
        return None;
    }
    let mut acid = p.clone();
    let mut centres: Vec<usize> = Vec::new();
    for i in (0..p.atoms.len()).filter(|&i| p.atoms[i].charge < 0 && !of_nitro(p, i)) {
        let [c] = p.neighbors(i)[..] else { return None };
        if !matches!(p.atoms[i].el, 8 | 16 | 34 | 52) || !crate::polyesters::acid_centre(p, c) || crate::iupac::atom_in_ring(p, c) {
            return None;
        }
        acid.atoms[i].charge = 0;
        acid.atoms[i].hydrogens = None;
        centres.push(c);
    }
    centres.sort_unstable();
    centres.dedup();
    if centres.len() < 2 || centres.len() > 8 {
        return None;
    }
    let own = crate::iupac::structure_to_name(&acid)?;
    centres.into_iter().find(|&c| crate::iupac::named_from_centre(&acid, c, || crate::iupac::structure_to_name(&acid)).as_deref() == Some(own.as_str()))
}

/// The centre of the noncarbon acid with all the negative charges of an ion that has another such
/// acid apart from it.
fn one_charged_acid(p: &Doc) -> Option<usize> {
    if crate::smallacids::off() || crate::iupac::own_centre().is_some() {
        return None;
    }
    let negative: Vec<usize> = (0..p.atoms.len()).filter(|&i| p.atoms[i].charge < 0 && !of_nitro(p, i)).collect();
    let centre = |i: usize| match p.neighbors(i)[..] {
        [c] if matches!(p.atoms[i].el, 8 | 16 | 34 | 52) => Some(c),
        _ => None,
    };
    let c = centre(*negative.first()?)?;
    if !negative.iter().all(|&i| centre(i) == Some(c)) || !crate::polyesters::acid_centre(p, c) || crate::iupac::atom_in_ring(p, c) {
        return None;
    }
    let other = |x: usize| x != c && matches!(p.atoms[x].el, 5 | 15 | 16 | 33 | 51) && crate::polyesters::acid_centre(p, x);
    // (Not one that shares an atom with it, as in diphosphoric acid.)
    let beside = |x: usize| p.neighbors(x).iter().any(|&o| o == c || p.neighbors(o).contains(&c) && p.atoms[o].el != 6);
    let others: Vec<usize> = (0..p.atoms.len()).filter(|&x| other(x)).collect();
    (!others.is_empty() && !others.iter().any(|&x| beside(x))).then_some(c)
}

/// How many hydrogen atoms the name of an acid salt or a half ester says in a word of its own.
fn hydrogens_said(n: &str) -> usize {
    let word = crate::phosphorus::split_words(n).into_iter().find_map(|w| w.strip_suffix("hydrogen"));
    let Some(front) = word else { return 0 };
    let times = front.rsplit('-').next().unwrap_or(front);
    if times.is_empty() { 1 } else { crate::rules::MULT.iter().position(|m| *m == times).unwrap_or(1) }
}

/// Whether the name of an ion is read as this ion, alone or in its sodium salt.
fn ion_reads(n: &str, p: &Doc, q: i32) -> bool {
    let own = formats::expand_labels(p);
    if crate::names::name_to_structure(n).is_some_and(|d| crate::names::same_structure(&formats::expand_labels(&d), &own)) {
        return true;
    }
    let Some(times) = crate::rules::MULT.get(q as usize) else { return false };
    let salt = formats::parse_smiles(&format!("{}{}", formats::write_smiles(&own), ".[Na+]".repeat(q as usize)));
    let read = crate::names::name_to_structure(&format!("{times}sodium {n}"));
    matches!((salt, read), (Ok(a), Some(b)) if crate::names::same_structure(&a, &formats::expand_labels(&b)))
}

/// An ion with the charges of its thio acids of carbon on sulfur, where they are written: –C(=S)–O⁻
/// is the same ion as –C(=O)–S⁻ (P-65.6.2.1).
fn charge_on_the_heavier_atom(p: &Doc) -> Option<Doc> {
    if crate::smallacids::off() {
        return None;
    }
    let mut u = p.clone();
    for c in (0..p.atoms.len()).filter(|&c| p.atoms[c].el == 6) {
        let end = |order: u8, charge: i8, heavy: bool| {
            p.neighbors(c).into_iter().find(|&x| {
                let bond = p.find_bond(c, x).map_or(0, |k| p.bonds[k].order);
                p.degree(x) == 1 && p.atoms[x].charge == charge && bond == order && if heavy { matches!(p.atoms[x].el, 16 | 34 | 52) } else { p.atoms[x].el == 8 }
            })
        };
        if let (Some(s), Some(o)) = (end(2, 0, true), end(1, -1, false)) {
            u.atoms[s].charge = -1;
            u.atoms[o].charge = 0;
            let (bs, bo) = (p.find_bond(c, s)?, p.find_bond(c, o)?);
            u.bonds[bs].order = 1;
            u.bonds[bo].order = 2;
        }
    }
    Some(u)
}

/// Whether an ion has charges on two acid groups of unlike kinds, one of them a thio acid: the
/// neutral acid's name says the junior one as a group with its hydrogen atom.
fn charges_on_unlike_thio_acids(p: &Doc) -> bool {
    let order = |a: usize, b: usize| p.find_bond(a, b).map_or(0, |k| p.bonds[k].order);
    let ends = |c: usize| -> Vec<u8> {
        let mut e: Vec<u8> = p.neighbors(c).into_iter().filter(|&x| matches!(p.atoms[x].el, 8 | 16 | 34 | 52) && p.degree(x) == 1).map(|x| p.atoms[x].el).collect();
        e.sort();
        e
    };
    let charged = |c: usize| p.neighbors(c).into_iter().any(|x| p.atoms[x].charge == -1 && p.degree(x) == 1) && p.neighbors(c).into_iter().any(|x| order(c, x) == 2 && matches!(p.atoms[x].el, 8 | 16 | 34 | 52));
    let kinds: Vec<(u8, Vec<u8>)> = (0..p.atoms.len()).filter(|&c| matches!(p.atoms[c].el, 6 | 16 | 34 | 52) && p.degree(c) > 1 && charged(c)).map(|c| (p.atoms[c].el, ends(c))).collect();
    kinds.iter().any(|k| *k != kinds[0]) && kinds.iter().any(|k| k.1.iter().any(|&e| e != 8))
}

/// Whether an ion has a charge on the sulfur, selenium or tellurium atom of an acid of carbon or
/// sulfur, or on an acid of selenium or tellurium, and another acid group besides.
fn thio_ion_beside_an_acid(p: &Doc) -> bool {
    let order = |a: usize, b: usize| p.find_bond(a, b).map_or(0, |k| p.bonds[k].order);
    let end = |c: usize, x: usize, o: u8| matches!(p.atoms[x].el, 8 | 16 | 34 | 52) && p.degree(x) == 1 && order(c, x) == o;
    let acid = |c: usize| matches!(p.atoms[c].el, 6 | 16 | 34 | 52) && p.neighbors(c).iter().any(|&x| end(c, x, 2)) && p.neighbors(c).iter().any(|&x| end(c, x, 1));
    let acids: Vec<usize> = (0..p.atoms.len()).filter(|&c| p.atoms[c].charge == 0 && acid(c)).collect();
    acids.len() > 1 && acids.iter().any(|&c| p.neighbors(c).iter().any(|&x| p.atoms[x].charge == -1 && end(c, x, 1) && (p.atoms[x].el != 8 || matches!(p.atoms[c].el, 34 | 52))))
}

/// The ion of an acid with a multiplied name whose other acid groups have lost their hydrogen atoms
/// too: "2,2′-[(carbodithioato)azanediyl]diacetate" from "2,2′-[(dithiocarboxy)azanediyl]diacetic
/// acid" (P-72.6.1).
fn charged_prefixes(p: &Doc, q: i32) -> Option<String> {
    let mut acid = p.clone();
    for a in acid.atoms.iter_mut().filter(|a| a.charge == -1 && matches!(a.el, 8 | 16 | 34 | 52)) {
        a.charge = 0;
        a.hydrogens = None;
    }
    if acid.atoms.iter().any(|a| a.charge != 0) {
        return None;
    }
    let n = crate::iupac::structure_to_name(&acid)?;
    let base = n.strip_suffix("ic acid").filter(|b| b.contains("′-") && !b.ends_with("thio"))?;
    let mut out = format!("{base}ate");
    for (group, ion) in [("dithiocarboxy", "carbodithioato"), ("sulfanylcarbonyl", "carbothioato"), ("hydroxycarbonothioyl", "carbothioato")] {
        out = out.replace(group, ion);
    }
    (!out.starts_with(base) && ion_reads(&out, p, q)).then_some(out)
}

fn anion_of_acid(p: &Doc, q: i32) -> Option<String> {
    if let Some(n) = crate::polyesters::name(p).or_else(|| crate::polyacid::name(p)).or_else(|| crate::thioperoxy::name(p)) {
        return Some(n);
    }
    if q == 3 && !crate::smallacids::off() && same_ion(p, PHOSPHITE) {
        return Some("phosphite".to_string());
    }
    // A thio acid of carbon or sulfur, or its kin, with a charge beside another acid group: the
    // group with the charge is the suffix, and a second one with a charge says so itself
    // ("4-carboxybenzene-1-sulfonothioate", "4-(sulfonothioato)benzoate", P-41, P-72.6.1).
    if q > 1 && crate::smallacids::off() && charges_on_unlike_thio_acids(p) {
        return None;
    }
    if let Some(u) = charge_on_the_heavier_atom(p).filter(thio_ion_beside_an_acid) {
        if let Some(n) = charged_prefixes(&u, q) {
            return Some(n);
        }
        // (A "…methanethiolate" is a dithiocarbamate, which the name of its acid says better:
        // "(ethane-1,2-diyl)bis(carbamodithioate)".)
        let of_acid = |n: &String| n.trim_end_matches([')', ']', '}']).ends_with("ate") && !n.ends_with("olate");
        if let Some(n) = crate::iupac::structure_to_name(&u).filter(|n| of_acid(n) && ion_reads(n, &u, q)) {
            return Some(n);
        }
    }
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
    // An ester's anion with sulfur in place of oxygen, "O-methyl phenylphosphonothioate", and one
    // whose phosphorus or sulfur atom has a configuration: the namer writes those as they are.
    let own_centre = p.bonds.iter().any(|b| matches!(b.stereo, crate::doc::Stereo::Wedge | crate::doc::Stereo::Hash) && crate::cip::hetero_centre(p, b.a).is_some());
    // (A phosphonium centre is a group on it.)
    let thio_ester = p.atoms.iter().filter(|a| matches!(a.el, 15 | 33) && (a.charge <= 0 || !crate::iupac::acid_parent())).count() == 1
        && p.bonds.iter().any(|b| matches!((p.atoms[b.a].el, p.atoms[b.b].el), (15 | 33, 16 | 34 | 52) | (16 | 34 | 52, 15 | 33)))
        && (crate::iupac::acid_parent() || p.atoms.iter().all(|a| a.charge <= 0));
    let thio_ester = thio_ester || !crate::smallacids::off() && crate::iupac::thiosulfuric_centre(p).is_some();
    if own_centre || thio_ester {
        let ends = |n: &str| {
            let n = n.trim_end_matches([')', ']', '}']);
            if own_centre { n.ends_with("ate") || n.ends_with("ite") } else { n.contains(' ') && ["thioate", "selenoate", "telluroate", "thioite", "selenoite", "telluroite"].iter().any(|w| n.ends_with(w)) }
        };
        if let Some(n) = crate::iupac::structure_to_name(p).filter(|n| ends(n)) {
            return Some(n);
        }
    }
    // An anion the namer writes with its charge: "(4-phenoxyphenyl)phosphonofluoridodithioate".
    if q == 1 {
        if let Some(n) = crate::iupac::structure_to_name(p).filter(|n| n.ends_with("fluoridodithioate") || n.ends_with(" sulfate") || n.ends_with(" sulfite") || n.ends_with(" phosphate") || n.ends_with(" carbonate") && !crate::smallacids::off()) {
            return Some(n);
        }
    }
    // A thiolate or its kin beside a group the neutral compound's name would put first: the anion
    // is senior, so the anion's own name is taken ("4-hydroxybenzene-1-thiolate",
    // "2-carboxybenzene-1-thiolate", P-41).
    let lone_s = |i: usize| {
        let nb = p.neighbors(i);
        matches!(p.atoms[i].el, 16 | 34 | 52) && p.atoms[i].charge == -1 && nb.len() == 1 && (p.atoms[nb[0]].el == 6 || matches!(p.atoms[nb[0]].el, 14 | 32 | 50) && !crate::smallacids::off())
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
        if let Some(n) = own.then(|| crate::iupac::named_on_acid(p)).flatten() {
            return Some(n);
        }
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
    // (Beside an ester, whose name the acid's would be: "O-(3-methoxy-3-oxopropyl) carbonodithioate".)
    let half = iupac.as_deref().is_some_and(|n| n.ends_with(" acid") && !n.contains("yl]formic") || n.contains(" hydrogen "));
    if let Some(n) = (q == 1 && !half).then(|| crate::thiocarbonic::ion_name(p)).flatten().filter(|n| ion_reads(n, &charge_on_the_heavier_atom(p).unwrap_or_else(|| p.clone()), q)) {
        return Some(n);
    }
    // Two of them alike: "O,O′-(ethane-1,2-diyl) bis(hydrogen carbonodithioate)" gives
    // "disodium O,O′-(ethane-1,2-diyl) bis(carbonodithioate)".
    if let Some((head, acid)) = iupac.as_deref().filter(|_| !crate::smallacids::off()).and_then(|n| n.split_once(if q == 2 { " bis(hydrogen " } else { " tris(hydrogen " })).filter(|x| x.1.starts_with("carbono") && x.1.ends_with("ate)") && (q == 2 || q == 3)) {
        return Some(format!("{head} {}({acid}", if q == 2 { "bis" } else { "tris" }));
    }
    // The half esters of the thiocarbonic acids: "O-ethyl hydrogen carbonodithioate" gives
    // "potassium O-ethyl carbonodithioate" (P-65.6.2.2).
    if let Some((head, last)) = iupac.as_deref().filter(|_| q == 1).and_then(|n| n.rsplit_once(' ')).filter(|(_, l)| l.starts_with("carbono") && l.ends_with("ate") || *l == "carbonate") {
        if let Some(h) = ["", "O-", "S-", "Se-", "Te-"].iter().find_map(|l| head.strip_suffix(&format!(" {l}hydrogen"))) {
            return Some(format!("{h} {last}"));
        }
    }
    // And those of the acids of three-bonded phosphorus and its kin, and of arsoric acid: "diethyl
    // hydrogen phosphite" gives "sodium diethyl phosphite".
    const HALF: [&str; 18] = ["phosphorimidate", "phosphonimidate", "sulfurothioate", "sulfurodithioate", "sulfuroselenoate", "phosphorochloridite", "arsorochloridite", "stiborochloridite", "phosphite", "phosphoramidite", "phosphonite", "arsorite", "arsonite", "stiborite", "stibonite", "arsorate", "stiborate", "borate"];
    let half = iupac.as_deref().filter(|_| !crate::smallacids::off()).and_then(|n| n.rsplit_once(' ')).filter(|x| HALF.iter().any(|w| x.1.ends_with(w)));
    if let Some((groups, word, last)) = half.and_then(|(head, last)| head.rsplit_once(' ').map(|(g, w)| (g, w, last))) {
        let there = ["", "hydrogen", "dihydrogen"].iter().position(|w| *w == word).unwrap_or(0) as i32;
        if there >= q {
            let left = ["", "hydrogen "].get((there - q) as usize)?;
            return Some(format!("{groups} {left}{last}"));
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
        // (Unless the ion is named on its own acid.)
        Some(_) if crate::iupac::acid_parent() || !(0..p.atoms.len()).any(|i| {
            p.atoms[i].el == 6
                && p.neighbors(i).iter().any(|&j| p.atoms[j].el == 8 && p.find_bond(i, j).is_some_and(|k| p.bonds[k].order == 2))
                && p.neighbors(i).iter().any(|&j| matches!(p.atoms[j].el, 8 | 16) && p.degree(j) == 1 && p.find_bond(i, j).is_some_and(|k| p.bonds[k].order == 1))
        }) => {
            let centres: Vec<u8> = (0..p.atoms.len())
                .filter(|&i| p.atoms[i].charge == -1 && !nitro_o.contains(&i))
                .filter_map(|i| p.neighbors(i).first().map(|&j| p.atoms[j].el).filter(|&e| p.atoms[i].el == 8 || !crate::smallacids::off() && matches!(p.atoms[i].el, 16 | 34 | 52) && matches!(e, 15 | 33 | 51)))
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
        // (Or the ion of two acids, of which that of sulfur is the parent: "2-(phosphonatooxy)ethane-1-
        // sulfonate".)
        return if on == 6 || on == 16 && !crate::smallacids::off() { crate::iupac::structure_to_name(p).filter(|n| n.ends_with("ate") || n.contains("oxido") || n.contains("sulfonato") || n.contains("sulfinato") || n.contains("phosphonato")) } else { None };
    }
    if matches!(on, 5 | 15 | 33 | 51) {
        if let Some(n) = pick.as_deref().and_then(|a| ion_of_one_suffix(p, &acid, a, q as usize)) {
            return Some(n);
        }
    }
    let base = if let Some(a) = pick {
        if a == "tartaric acid" {
            "tartrate".to_string()
        } else if a == "thiosulfuric acid" && !crate::smallacids::off() {
            "thiosulfate".to_string()
        } else if let Some(s) = a.strip_suffix("ic acid") {
            format!("{s}ate{set_off}")
        } else if let Some(s) = without_acid_letters(&a).and_then(|s| s.strip_suffix("ic")) {
            // A thio acid names the atom with its hydrogen, its anion does not:
            // "ethanethioic S-acid", "sodium ethanethioate" (P-65.6.2.1).
            format!("{s}ate{set_off}")
        } else if let Some(s) = a.strip_suffix("ous acid") {
            // ("phenylphosphonothious acid": its ion is the "phosphonothioite".)
            let o = if !crate::smallacids::off() && (s.ends_with("othi") || s.ends_with("oselen") || s.ends_with("otellur") || s.ends_with("idithi")) { "o" } else { "" };
            // ("phosphorous acid": its ions are the phosphites.)
            let s = s.strip_suffix("or").filter(|s| s.ends_with("phosph") && !crate::smallacids::off()).unwrap_or(s);
            format!("{s}{o}ite{set_off}")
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
        // (Those of the acid named, not of a carboxy group in it.)
        let hetero = matches!(on, 15 | 33 | 51) && !crate::smallacids::off();
        let own = crate::iupac::own_centre();
        let count = |v: Vec<usize>| v.into_iter().filter(|&o| !hetero && own.is_none() || acid.neighbors(o).iter().any(|&c| own.map_or(acid.atoms[c].el != 6, |w| w == c))).count();
        (count(acid_sites(&acid, alcohol)) + [16, 34, 52].iter().map(|&e| count(acid_sites_of(&acid, false, e))).sum::<usize>()) as i32 - q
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
    // (One on sulfur beside a charged oxygen atom has its letter: "S-hydrogen propylphosphonothioate".)
    let letter = [(16u8, "S-"), (34, "Se-"), (52, "Te-")].iter().find(|x| {
        let there = |i: usize| p.atoms[i].el == x.0 && p.atoms[i].charge == 0 && p.implicit_h(i) == 1 && p.neighbors(i).iter().any(|&c| matches!(p.atoms[c].el, 15 | 33 | 51) && p.neighbors(c).iter().any(|&o| p.atoms[o].charge < 0));
        (keep == 1 || keep == 2) && !crate::smallacids::off() && of_thio_acid(&base) && (0..p.atoms.len()).any(there)
    });
    if let (2, Some((_, letter))) = (keep, letter) {
        return Some(format!("O,{letter}dihydrogen {base}"));
    }
    Some(match keep {
        1 => format!("{}hydrogen {}", letter.map_or("", |x| x.1), base),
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
