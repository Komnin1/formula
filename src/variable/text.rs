//! Names of drawings with a group at an unstated place, both ways ("chlorobenzoic acid").
//!
//! A name that leaves the numbers out is taken apart in words only: the groups without a number
//! ("chloro"), and the name without them ("benzoic acid"). Which atoms they may be on is then
//! asked of the reader itself, with a marker at each number ("2-iodobenzoic acid",
//! "3-iodobenzoic acid"…), so whatever it knows of numbering holds here too.

use super::*;
use crate::formats;
use std::cell::{Cell, RefCell};
use std::collections::HashMap;

/// What a name with an unstated place gives.
pub enum Said {
    /// The drawing of it.
    Drawn(Box<Doc>),
    /// The places are on more than one ring, or on a chain too: no one drawing shows that.
    Missing,
}

/// The ring that stands in for whatever a group is on.
const RING: &str = "cyclotridecane";
const RING_YL: &str = "cyclotridecyl";
const RING_SIZE: usize = 13;
/// Compounds a drawing may stand for before they are no longer told apart.
const MANY: usize = 300;
/// Names within names ("(chlorophenyl)pyridinecarboxamide") are followed this far.
const DEEP: usize = 4;

/// Old names of rings with groups whose places they leave out: the group, how many, the parent.
const OLD: &[(&str, &str, usize, &str)] = &[
    ("cresol", "methyl", 1, "phenol"),
    ("xylenol", "methyl", 2, "phenol"),
    ("toluidine", "methyl", 1, "aniline"),
    ("xylidine", "methyl", 2, "aniline"),
    ("anisidine", "methoxy", 1, "aniline"),
    ("phenetidine", "ethoxy", 1, "aniline"),
    ("xylene", "methyl", 2, "benzene"),
    ("toluic acid", "methyl", 1, "benzoic acid"),
    ("toluate", "methyl", 1, "benzoate"),
    ("toluamide", "methyl", 1, "benzamide"),
    ("tolunitrile", "methyl", 1, "benzonitrile"),
    ("tolualdehyde", "methyl", 1, "benzaldehyde"),
    ("toluoyl", "methyl", 1, "benzoyl"),
    ("picoline", "methyl", 1, "pyridine"),
    ("lutidine", "methyl", 2, "pyridine"),
    ("collidine", "methyl", 3, "pyridine"),
    ("naphthol", "hydroxy", 1, "naphthalene"),
    ("naphthylamine", "amino", 1, "naphthalene"),
    ("naphthoic acid", "carboxy", 1, "naphthalene"),
    ("phenylenediamine", "amino", 2, "benzene"),
    ("tolyl", "methyl", 1, "phenyl"),
    ("xylyl", "methyl", 2, "phenyl"),
];

/// What joins two like rings in names that do not say where: "methylenedianiline".
const LINKS: &[(&str, &str)] = &[
    ("methylene", "methylene"),
    ("oxy", "oxy"),
    ("thio", "sulfanediyl"),
    ("dithio", "disulfanediyl"),
    ("sulfanediyl", "sulfanediyl"),
    ("disulfanediyl", "disulfanediyl"),
    ("sulfonyl", "sulfonyl"),
    ("sulfinyl", "sulfinyl"),
    ("carbonyl", "carbonyl"),
    ("azanediyl", "azanediyl"),
    ("imino", "azanediyl"),
    ("ethylene", "(ethane-1,2-diyl)"),
    ("(ethane-1,2-diyl)", "(ethane-1,2-diyl)"),
    ("isopropylidene", "(propane-2,2-diyl)"),
    ("(propane-2,2-diyl)", "(propane-2,2-diyl)"),
];

/// Groups that are chains, and acetyl: beside another one each is a group of its own.
const CHAINS: &[&str] = &[
    "isopropyl", "isobutyl", "sec-butyl", "tert-butyl", "methyl", "ethyl", "propyl", "butyl", "pentyl", "hexyl", "heptyl", "octyl", "nonyl", "decyl", "dodecyl", "allyl", "vinyl", "acetyl",
];

/// Groups that stand on the ring in "hydroxyphenylacetic acid".
const ON_PHENYL: &[&str] = &["chloro", "bromo", "fluoro", "iodo", "hydroxy", "nitro", "amino", "methoxy", "ethoxy", "cyano", "trifluoromethyl", "di", "tri"];

/// Parents before which "chlorophenyl" is two groups: "dichlorophenylphosphane".
const NOT_AFTER_PHENYL: &[&str] = &["silan", "silyl", "phosph", "stann", "german", "bor", "sulf", "thio", "seleno", "telluro", "amin", "ars", "stib", "bismut", "ketone", "ether", "iod", "met", "eth"];

/// Rings as groups, named without the number of their free valence.
const RING_GROUPS: &[(&str, &str)] = &[
    ("pyridinyl", "pyridine"),
    ("pyridyl", "pyridine"),
    ("naphthalenyl", "naphthalene"),
    ("naphthyl", "naphthalene"),
    ("furanyl", "furan"),
    ("furyl", "furan"),
    ("thienyl", "thiophene"),
    ("isoquinolinyl", "isoquinoline"),
    ("isoquinolyl", "isoquinoline"),
    ("quinolinyl", "quinoline"),
    ("quinolyl", "quinoline"),
    ("quinoxalinyl", "quinoxaline"),
    ("quinazolinyl", "quinazoline"),
    ("indazolyl", "1H-indazole"),
    ("indolyl", "1H-indole"),
    ("pyrimidinyl", "pyrimidine"),
    ("pyrimidyl", "pyrimidine"),
    ("pyridazinyl", "pyridazine"),
    ("pyrazinyl", "pyrazine"),
    ("pyrazolyl", "1H-pyrazole"),
    ("pyrrolyl", "1H-pyrrole"),
    ("benzimidazolyl", "1H-benzimidazole"),
    ("imidazolyl", "1H-imidazole"),
    ("isoxazolyl", "1,2-oxazole"),
    ("oxazolyl", "1,3-oxazole"),
    ("isothiazolyl", "1,2-thiazole"),
    ("thiazolyl", "1,3-thiazole"),
    ("piperidinyl", "piperidine"),
    ("piperidyl", "piperidine"),
    ("piperazinyl", "piperazine"),
    ("morpholinyl", "morpholine"),
    ("pyrrolidinyl", "pyrrolidine"),
    ("azetidinyl", "azetidine"),
    ("anthracenyl", "anthracene"),
    ("anthryl", "anthracene"),
    ("phenanthrenyl", "phenanthrene"),
    ("phenanthryl", "phenanthrene"),
    ("benzofuranyl", "1-benzofuran"),
    ("benzothienyl", "1-benzothiophene"),
    ("fluorenyl", "9H-fluorene"),
    ("biphenylyl", "1,1'-biphenyl"),
];

/// Suffixes a ring's name may carry without a number ("pyridinecarboxylic acid").
const SUFFIXES: &[&str] = &[
    "carboxylic acid", "carboxylate", "carboxamide", "carbonitrile", "carbaldehyde", "carboxaldehyde", "carbonyl chloride", "carbothioamide", "carbohydrazide", "sulfonic acid", "sulfonate", "sulfonamide", "sulfonyl chloride", "ol", "thiol", "amine", "acetic acid",
    "acetate", "acetonitrile", "acetamide", "methanol", "methanamine", "ethanol", "ethanamine",
];

const TIMES: &[(&str, usize)] = &[("di", 2), ("tri", 3), ("tetra", 4), ("penta", 5), ("hexa", 6), ("hepta", 7), ("octa", 8), ("bis", 2), ("tris", 3), ("tetrakis", 4)];

/// A group taken off a name, on a point of its own, and how many of it there are. `sure`: the
/// name itself says that it is on the ring ("cresol", "pyridinecarboxamide").
#[derive(Clone)]
struct Unit {
    group: Doc,
    count: usize,
    sure: bool,
}

/// Where in the name without them the groups stood.
struct Site {
    at: usize,
    units: Vec<Unit>,
}

/// A drawing in the making: whether a group has been bonded to it, so that it has to be laid out
/// anew, the places one more group could have (those of the name's first ring), and whether the
/// reader, asked for a group without a number, changes the parent itself.
struct Made {
    d: Doc,
    places: Vec<usize>,
    fixed: bool,
    poor: bool,
}

/// Why a name has no drawing with open places: it leaves nothing open, or what it leaves open
/// cannot be shown.
enum Fail {
    Closed,
    Missing,
}

type Tried<T> = Result<T, Fail>;

fn or_closed<T>(x: Option<T>) -> Tried<T> {
    x.ok_or(Fail::Closed)
}

thread_local! {
    /// What has been read for the name at hand: its parts come up again and again.
    static READ: RefCell<HashMap<String, Option<Doc>>> = RefCell::default();
    static GROUPS: RefCell<HashMap<String, Option<Doc>>> = RefCell::default();
    /// Whether it is read in no other way.
    static UNREAD: Cell<bool> = const { Cell::new(false) };
    /// Whether "dimethylaniline" may stand for the ring's compounds: in a name Formula gives, for
    /// want of a better one.
    static LOOSE: Cell<bool> = const { Cell::new(false) };
    /// Letters that may still be read for it.
    static LEFT: Cell<usize> = const { Cell::new(0) };
}

/// Letters read for one name before it is given up: the longest names leave nothing open. A
/// millisecond of reading counts as five of them, so that no name takes long.
const ENOUGH: usize = 15_000;

fn read(text: &str) -> Option<Doc> {
    if let Some(d) = READ.with_borrow(|m| m.get(text).cloned()) {
        return d;
    }
    let left = LEFT.get();
    if left < text.len() {
        LEFT.set(0);
        return None;
    }
    let start = std::time::Instant::now();
    let d = crate::salts::without_lone_ions(|| names::name_to_structure(text));
    LEFT.set(left.saturating_sub(text.len() + start.elapsed().as_millis() as usize * 5));
    READ.with_borrow_mut(|m| m.insert(text.to_string(), d.clone()));
    d
}

/// The drawing of a name that does not say where its groups are: "chlorobenzoic acid",
/// "bromochlorobenzene", "pyridinecarboxylic acid", "cresol". None for a name that says it all, or
/// that is read as something else.
pub fn from_name(name: &str) -> Option<Said> {
    LEFT.set(ENOUGH);
    from_variant(&names::even_letters(name))
}

/// The same for one more way to write the name given to `from_name` last.
pub fn from_variant(name: &str) -> Option<Said> {
    let name = name.trim();
    if !(5..=300).contains(&name.len()) || !name.contains(|c: char| c.is_alphabetic()) {
        return None;
    }
    let foreign = crate::localname::english_readings(name);
    if !foreign.is_empty() {
        // (One with a letter of that alphabet left in it would come back here for ever.)
        return foreign.iter().filter(|n| crate::localname::english_readings(n).is_empty()).find_map(|n| from_variant(n));
    }
    // "Chlorobenzoic acid" at the start of a sentence.
    let mut ch = name.chars();
    let (first, second) = (ch.next()?, ch.next()?);
    let text = if first.is_ascii_uppercase() && second.is_ascii_lowercase() { format!("{}{}", first.to_ascii_lowercase(), &name[1..]) } else { name.to_string() }.replace(['′', '’'], "'");
    if !text.is_ascii() {
        return None;
    }
    // ("4- toluenesulfonyl chloride": a line ended after the hyphen.)
    let text = text.replace("- ", "-");
    // The name of one known compound ("methyltestosterone"), unless it is an old name of several.
    if !OLD.iter().any(|o| o.0 == text) && names::all_names().any(|n| n.0.eq_ignore_ascii_case(&text)) {
        return None;
    }
    // ("diethylbenzylphosphonate" is an ester without its space.)
    // (The places of a metallocene are on two rings, which one bond into a ring cannot show.)
    if LEFT.get() == 0 || crate::metallocene::word_in(&text).is_some() || crate::polyacid::numbered(&text) || crate::readmarks::one_word_ester(&text).is_some_and(|n| n.ends_with("phosphonate")) {
        return None;
    }
    let said = told(&text).filter(|_| !says_it_all(&text));
    READ.with_borrow_mut(HashMap::clear);
    GROUPS.with_borrow_mut(HashMap::clear);
    said
}

/// Whether a name is the one written here for the structure it is read as: the numbers it leaves
/// out are those that say nothing, where every free place has the same group (P-14.3.4.5),
/// "tetramethyl[2,2'-bipyrimidine]-5,5'-dicarboxylic acid". So is a name that leaves out only the
/// numbers in front of this one, where no ring has a hydrogen atom left:
/// "hexafluoro-2,2'-bipyrimidine".
fn says_it_all(text: &str) -> bool {
    let plain = |n: &str| n.replace('′', "'").replace('″', "''").to_lowercase();
    let Some(d) = read(text) else { return false };
    let Some(own) = names::structure_names(&d).0.map(|n| plain(&n)) else { return false };
    let behind = own.trim_start_matches(|c: char| c.is_ascii_digit() || matches!(c, ',' | '\'')).strip_prefix('-');
    // (With or without the brackets of a pair of rings: "…-2,2'-bipyrazine-3,3'-dicarboxylic acid".)
    let bare = |n: &str| n.chars().filter(|c| !matches!(c, '[' | ']' | '-')).collect::<String>();
    let text = bare(&plain(text));
    let rings = chem::sssr(&d);
    bare(&own) == text || behind.is_some_and(|n| bare(n) == text) && !rings.is_empty() && rings.iter().flatten().all(|&a| d.implicit_h(a) == 0)
}

fn told(text: &str) -> Option<Said> {
    // ("4-methylthiocyanobenzene": methylthio and cyano, or methyl and thiocyano.)
    if text.contains("ylthiocyano") {
        return None;
    }
    // "Octylmethoxycinnamate": an ester without its space.
    if !text.contains(' ') && text.ends_with("ate") {
        let ester = CHAINS.iter().find_map(|a| text.strip_prefix(a).filter(|r| r.starts_with(|c: char| c.is_ascii_lowercase())).map(|r| format!("{a} {r}")));
        if let Some(Said::Drawn(d)) = ester.and_then(|n| told(&n)) {
            if d.atoms.iter().map(|a| a.charge as i32).sum::<i32>() == 0 {
                return Some(Said::Drawn(d));
            }
        }
    }
    // Names whose usual meaning is another than the one they are read with otherwise.
    let written = text;
    let parent = usual_parent(text);
    let text = parent.as_deref().unwrap_or(text);
    let pair = match two_chains(text) {
        Ok(p) => p,
        Err(()) => return Some(Said::Missing),
    };
    let text = pair.as_deref().unwrap_or(text);
    let split = plainer(text).or_else(|| pair.clone());
    let text = split.as_deref().unwrap_or(text);
    let bracketed = on_nitrogen(text);
    let text = bracketed.as_deref().unwrap_or(text);
    let ring = on_the_ring(text);
    let text = ring.as_deref().unwrap_or(text);
    let usual = split.is_some() || ring.is_some() || on_amino_acid(text) || linked(text, 0).is_ok();
    let present = if usual { None } else { read(text) };
    if present.is_some() && on_ring_nitrogen(text) {
        return None;
    }
    UNREAD.set(present.is_none() && !usual);
    // "chloro" + "thiophenol", or "chlorothio" + "phenol": as the name is read otherwise.
    for pick in 0..5 {
        let m = match open(text, 0, pick) {
            _ if LEFT.get() == 0 => return None,
            Ok(m) => m,
            Err(Fail::Closed) => return None,
            Err(Fail::Missing) => return Some(Said::Missing),
        };
        let mut d = m.d;
        if text.contains("ium") && read(written).is_some_and(|p| on_cation(&d, &p)) {
            return None;
        }
        match known_compounds(&d, MANY) {
            // Read as something else: that reading stands.
            Some(all) if !m.poor && present.as_ref().is_some_and(|p| !all.iter().any(|x| names::same_structure(&x.d, p))) => continue,
            // Only one compound after all ("chloro-1,4-dimethylbenzene").
            Some(all) if all.len() == 1 => {
                if present.is_some() {
                    return None;
                }
                let mut one = all.into_iter().next()?.d;
                if one.bonds.iter().any(|b| b.stereo != crate::doc::Stereo::None) {
                    one = formats::parse_smiles(&formats::write_smiles_stereo(&one)).ok()?;
                } else {
                    chem::layout(&mut one);
                }
                return Some(Said::Drawn(Box::new(one)));
            }
            None if opens(&d).iter().any(|o| o.places.is_empty()) => continue,
            _ => {}
        }
        if !m.fixed && any(&d) {
            gather(&mut d);
        } else {
            d = formats::parse_smiles(&formats::write_smiles_stereo(&d)).ok()?;
        }
        return Some(Said::Drawn(Box::new(d)));
    }
    None
}

/// Whether the group without a number is on the ring nitrogen of proline or a like acid, or of
/// an imide ("acetylproline", "ethyl tosylprolinate", "phenylmaleimide", "bromosuccinimide"):
/// all but the few that are only met on carbon. ("Hydroxyproline" is the one known compound.)
fn on_ring_nitrogen(text: &str) -> bool {
    const ACID: &[&str] = &["fluoro", "chloro", "bromo", "iodo", "amino", "azido", "oxo", "cyano"];
    const RING: &[&str] = &["fluoro", "chloro", "bromo", "iodo", "amino", "azido", "nitro", "methoxy", "cyano"];
    [("prolin", ACID), ("prolyl", ACID), ("pipecol", ACID), ("nipecot", ACID), ("succinimid", &[]), ("glutarimid", &[]), ("maleimid", RING), ("phthalimid", RING)].iter().any(|(w, not)| {
        text.find(w).is_some_and(|f| {
            let before = text[..f].trim_end_matches("iso");
            before.ends_with([')', 'l', 'y', 'o']) && !not.iter().any(|g| before.ends_with(g))
        })
    })
}

/// Whether the groups of a ring cation that have no number are read on its nitrogen atoms, the
/// charge then being theirs: "cetylpyridinium chloride", "butylmethylimidazolium chloride" are
/// never meant otherwise. (`p`: the name as it is read without open places.)
fn on_cation(d: &Doc, p: &Doc) -> bool {
    let ends = |x: &Doc| -> (usize, bool, bool) {
        let rings = chem::sssr(x);
        let own = |i: usize| rings.iter().any(|r| r.contains(&i));
        let ns: Vec<usize> = (0..x.atoms.len()).filter(|&i| x.atoms[i].el == elements::N && own(i)).collect();
        let out = ns.iter().map(|&i| x.neighbors(i).into_iter().filter(|&j| !is_point(x, j) && !rings.iter().any(|r| r.contains(&i) && r.contains(&j))).count()).sum();
        let plus = |h: bool| ns.iter().any(|&i| x.atoms[i].charge > 0 && (room(x, i) > 0) == h);
        (out, plus(true), plus(false))
    };
    let ((few, loose, _), (all, _, bound)) = (ends(d), ends(p));
    let n = opens(d).len();
    loose && bound && n > 0 && all == few + n
}

/// Whether a group may as well be meant on the nitrogen atom of an amine or amide whose name
/// leaves its place out: "dimethylaniline", "benzylaniline", "methylbenzamide" ("chloroaniline"
/// is on the ring).
fn nitrogen_too(group: &Doc, base: &Doc) -> bool {
    let Some(p) = (0..group.atoms.len()).find(|&i| is_point(group, i) && listed(group, i).is_none()) else { return false };
    let [c] = group.neighbors(p)[..] else { return false };
    let order = |a: usize, b: usize| group.find_bond(a, b).map_or(1, |k| group.bonds[k].order);
    let near: Vec<usize> = group.neighbors(c).into_iter().filter(|&i| i != p).collect();
    let in_ring = chem::sssr(group).iter().any(|r| r.contains(&c));
    let like = group.atoms[c].el == elements::C
        && near.iter().all(|&i| match group.atoms[i].el {
            elements::C => in_ring || order(c, i) == 1,
            elements::O => order(c, i) == 2,
            _ => false,
        });
    let rings = chem::sssr(base);
    like && (0..base.atoms.len()).any(|n| base.atoms[n].el == elements::N && room(base, n) > 0 && !rings.iter().any(|r| r.contains(&n)))
}

/// Whether a plain group stands before an amino acid with a ring, "chlorophenylalanine methyl
/// ester", "iodotyrosyl": on the ring, not on the nitrogen atom.
fn on_amino_acid(text: &str) -> bool {
    ["phenylalan", "tyros", "tryptoph", "histid"].iter().any(|w| {
        text.find(w).is_some_and(|f| {
            let from = level_start(text, f);
            let from = from + descriptors(&text[from..]);
            f > from && plain_groups(&text[from..f]) == f - from
        })
    })
}

/// How long the descriptors are that a name begins with: "(E)-", "(2R,3S)-", "trans-", "DL-".
fn descriptors(s: &str) -> usize {
    let mut n = 0;
    loop {
        let r = &s[n..];
        let mark = |x: &str| {
            let x = x.trim_start_matches(|c: char| c.is_ascii_digit()).trim_start_matches(['a', 'b', 'c', '\'']).trim_end_matches('*');
            matches!(x, "R" | "S" | "r" | "s" | "E" | "Z" | "M" | "P" | "+" | "-" | "+/-" | "RS" | "SR")
        };
        n += if let Some(w) = ["cis-", "trans-", "rac-", "rel-", "meso-", "DL-", "D-", "L-"].iter().find(|w| r.starts_with(**w)) {
            w.len()
        } else if let Some(e) = r.starts_with('(').then(|| closing(r, 0)).flatten().filter(|&e| r[e + 1..].starts_with('-') && r[1..e].split(',').all(|x| mark(x.trim()))) {
            e + 2
        } else {
            return n;
        };
    }
}

/// Where the part of a name begins that `at` is in: after its opening bracket or the space
/// before the word.
fn level_start(s: &str, at: usize) -> usize {
    let mut depth = 0;
    for (k, c) in s[..at].char_indices().rev() {
        match c {
            ')' | ']' | '}' => depth += 1,
            '(' | '[' | '{' if depth == 0 => return k + 1,
            '(' | '[' | '{' => depth -= 1,
            ' ' if depth == 0 => return k + 1,
            _ => {}
        }
    }
    0
}

/// Whether the word or bracket `at` is in begins with a number.
fn numbered(s: &str, at: usize) -> bool {
    let from = level_start(s, at);
    s[from + descriptors(&s[from..])..].starts_with(|c: char| c.is_ascii_digit())
}

/// How long the groups of `ON_PHENYL` are that a text begins with.
fn plain_groups(s: &str) -> usize {
    let mut left = s;
    while let Some(r) = ON_PHENYL.iter().find_map(|w| left.strip_prefix(w)) {
        left = r;
    }
    s.len() - left.len()
}

/// "hydroxymethoxybenzaldehyde" as "hydroxy(methoxy)benzaldehyde", for a group HOCH2O is hardly
/// ever meant, and names of several rings alike as they are taken apart here: "tricresyl
/// phosphate" as "tris(tolyl) phosphate".
fn plainer(text: &str) -> Option<String> {
    if ["methylenediphenyl diisocyanate", "methylene diphenyl diisocyanate", "diphenylmethane diisocyanate"].contains(&text) {
        return Some("methylenebis(isocyanatobenzene)".to_string());
    }
    let mut out = text.replace("tolylene diisocyanate", "diisocyanatotoluene").replace("toluene diisocyanate", "diisocyanatotoluene").replace("phenylene diisocyanate", "diisocyanatobenzene");
    for (word, new) in [("tricresyl", "tris(tolyl)"), ("tritolyl", "tris(tolyl)"), ("trixylyl", "tris(xylyl)"), ("ditolyl", "bis(tolyl)"), ("dicresyl", "bis(tolyl)"), ("dixylyl", "bis(xylyl)"), ("cresyl", "tolyl")] {
        out = out.replace(word, new);
    }
    for word in ["hydroxy", "amino", "nitro", "chloro", "bromo", "iodo", "fluoro"] {
        if let Some(f) = out.find(&format!("{word}methoxy"))
            && !numbered(&out, f)
            && !out[..f].ends_with(['i', '-'])
            && out[f + word.len() + 7..].starts_with(|c: char| c.is_ascii_lowercase())
        {
            out.insert(f + word.len() + 7, ')');
            out.insert(f + word.len(), '(');
        }
    }
    (out != text).then_some(out)
}

/// "ethylmethylphenol" as "ethyl(methyl)phenol": two chains side by side are two groups, for one
/// chain made of both has a name of its own ("propyl"). "Hydroxyethylpyridine" as "(2-hydroxy-
/// ethyl)pyridine". Error: a group on a longer chain or on the ring, "chloropropylbenzene".
fn two_chains(text: &str) -> Result<Option<String>, ()> {
    const SECOND: &[&str] = &["isopropyl", "isobutyl", "methyl", "ethyl", "propyl", "butyl", "pentyl", "hexyl", "heptyl", "octyl", "nonyl", "decyl", "dodecyl", "isopropoxy", "methoxy", "ethoxy", "propoxy", "butoxy"];
    const ATOMS: &[&str] = &["hydroxy", "amino", "chloro", "bromo", "iodo", "fluoro", "mercapto", "cyano", "methoxy", "ethoxy"];
    // What follows is a compound with a ring. ("Ethylmethylbenzoate" may be an ester without its
    // space.)
    let ring = |rest: &str| rest.starts_with(|c: char| c.is_ascii_lowercase()) && (text.contains(' ') || !rest.ends_with("ate")) && read(rest).is_some_and(|d| !chem::sssr(&d).is_empty());
    // Atoms or small groups that may be on the chain after them or on the ring.
    let atoms = |head: &str| ATOMS.iter().any(|a| head.ends_with(a));
    for b in SECOND {
        for (f, _) in text.match_indices(b) {
            let (head, rest) = (&text[..f], &text[f + b.len()..]);
            if numbered(text, f) || !head.ends_with(|c: char| c.is_ascii_lowercase()) || SECOND.iter().chain(CHAINS).any(|w| w.len() > b.len() && w.ends_with(b) && head.ends_with(&w[..w.len() - b.len()])) {
                continue;
            }
            if let Some(a) = CHAINS.iter().find(|a| head.ends_with(**a) && !head[..head.len() - a.len()].ends_with("cyclo")) {
                // ("Ethylhexyl" is the 2-ethylhexyl group.)
                if (*a == "ethyl" && !head.ends_with("methyl") && *b == "hexyl") || !ring(rest) {
                    continue;
                }
                return if atoms(&head[..head.len() - a.len()]) { Err(()) } else { Ok(Some(format!("{head}({b}){rest}"))) };
            }
            let Some((a, before)) = ATOMS.iter().find_map(|a| Some((*a, head.strip_suffix(*a)?))) else { continue };
            if b.ends_with("oxy") || *b == "methyl" || !ring(rest) {
                continue;
            }
            // ("Trifluoroethyl" and "trichloroethyl" have them all on the last atom.)
            if let Some(h) = before.strip_suffix("tri").filter(|h| h.is_empty() || h.ends_with([' ', '('])) {
                if *b == "ethyl" && ["fluoro", "chloro"].contains(&a) {
                    return Ok(Some(format!("{h}(2,2,2-tri{a}{b}){rest}")));
                }
            }
            return if *b == "ethyl" && (before.is_empty() || before.ends_with([' ', '('])) { Ok(Some(format!("{before}(2-{a}{b}){rest}"))) } else { Err(()) };
        }
    }
    Ok(None)
}

/// "bromovanillin" as "bromo-4-hydroxy-3-methoxybenzaldehyde": parents whose usual names the
/// reader takes with nothing before them only.
fn usual_parent(text: &str) -> Option<String> {
    const PARENTS: &[(&str, &str)] = &[
        ("pyrocatechol", "benzene-1,2-diol"),
        ("catechol", "benzene-1,2-diol"),
        ("resorcinol", "benzene-1,3-diol"),
        ("hydroquinone", "benzene-1,4-diol"),
        ("guaiacol", "2-methoxyphenol"),
        ("isovanillin", "3-hydroxy-4-methoxybenzaldehyde"),
        ("vanillin", "4-hydroxy-3-methoxybenzaldehyde"),
        ("thymol", "5-methyl-2-(propan-2-yl)phenol"),
        ("cumene", "(propan-2-yl)benzene"),
        ("cumenesulfonic acid", "(propan-2-yl)benzenesulfonic acid"),
        ("cumenesulfonate", "(propan-2-yl)benzenesulfonate"),
        ("diphenylamine", "-N-phenylaniline"),
        ("diphenyl ether", "(phenoxy)benzene"),
    ];
    let (word, new) = PARENTS.iter().filter(|p| text.ends_with(p.0)).max_by_key(|p| p.0.len())?;
    let head = &text[..text.len() - word.len()];
    // (The groups stand right before it, or none does and the parent is open itself.)
    let from = head.rfind(' ').map_or(0, |k| k + 1);
    let groups = &head[from..];
    let plain = groups.replace("tert-", "").replace("sec-", "").replace("di-", "di").replace("tri-", "tri");
    if groups.is_empty() && !word.starts_with("cumenesulf") || !plain.chars().all(|c| c.is_ascii_lowercase() || "()".contains(c)) {
        return None;
    }
    // ("Acetylguaiacol", "ethylvanillin": on oxygen, or in place of the methyl group.)
    let oxygen = !word.starts_with("cumene") && !word.starts_with("diphenyl");
    if oxygen && ["acetyl", "benzoyl", "tosyl", "allyl", "benzyl"].iter().any(|g| groups.ends_with(g)) || word.ends_with("vanillin") && groups.ends_with("yl") {
        return None;
    }
    let gap = if new.starts_with(|c: char| c.is_ascii_digit()) { "-" } else { "" };
    Some(format!("{head}{gap}{new}"))
}

/// "N-chlorophenyl-4-nitrobenzamide" as "N-(chlorophenyl)-4-nitrobenzamide".
fn on_nitrogen(text: &str) -> Option<String> {
    let mut out = text.to_string();
    let mut p = 0;
    while let Some(k) = out[p..].find("N-") {
        let from = p + k + 2;
        p = from;
        let n = plain_groups(&out[from..]);
        let Some(w) = ["phenyl", "benzyl", "benzoyl", "pyridyl", "pyridinyl", "naphthyl"].iter().find(|w| n > 0 && out[from + n..].starts_with(**w)) else { continue };
        out.insert(from + n + w.len(), ')');
        out.insert(from, '(');
    }
    (out != text).then_some(out)
}

/// "hydroxyphenylacetic acid" as "(hydroxyphenyl)acetic acid", and "chlorophenoxyacetic acid" as
/// "(chlorophenoxy)acetic acid": the group is meant to be on the ring, on the chain it would have
/// a letter ("α-hydroxy…") or a number.
fn on_the_ring(text: &str) -> Option<String> {
    let mut w = 0;
    for word in text.split(' ') {
        let d = descriptors(word);
        let own = |f: usize, n: usize| {
            let mut left = &word[d..f];
            // (Methyl is on the ring of "methylphenoxyacetic acid", but not surely on that of
            // "methylphenylacetic acid".)
            while n == 7 && let Some(k) = left.find("methyl") {
                if plain_groups(&left[..k]) != k {
                    return false;
                }
                left = &left[k + 6..];
            }
            plain_groups(left) == left.len()
        };
        let ring = ["phenyl", "phenoxy"].iter().filter_map(|p| Some((word.find(p)?, p.len()))).min().filter(|&(f, n)| f > d && own(f, n));
        if let Some((f, n)) = ring {
            let rest = &word[f + n..];
            let parent = rest.starts_with(|c: char| c.is_ascii_lowercase()) && !rest.starts_with("alan") && (["methan", "ethan"].iter().any(|w| rest.starts_with(w)) || !NOT_AFTER_PHENYL.iter().any(|w| rest.starts_with(w)));
            // (Alone, "chlorophenylacetate" may be an ester without its space.)
            if parent && (w > 0 || !rest.ends_with("ate")) {
                // ("Phenoxyethanol" has its ring at the other end.)
                let at = if n == 7 && rest.starts_with("ethan") {
                    "2-"
                } else if rest.starts_with("ethanone") {
                    "1-"
                } else {
                    ""
                };
                return Some(format!("{}{at}({}){}", &text[..w + d], &word[d..f + n], &text[w + f + n..]));
            }
        }
        w += word.len() + 1;
    }
    None
}

fn is_open(c: char) -> bool {
    matches!(c, '(' | '[' | '{')
}

/// The end of the bracket that opens at `i`.
fn closing(s: &str, i: usize) -> Option<usize> {
    let mut depth = 0;
    for (k, c) in s[i..].char_indices() {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => {
                depth -= 1;
                if depth == 0 {
                    return Some(i + k);
                }
            }
            _ => {}
        }
    }
    None
}

/// Where the part of a name that begins at `q` ends: at its closing bracket, or at the end of
/// the word.
fn level_end(s: &str, q: usize) -> usize {
    let mut depth = 0;
    for (k, c) in s[q..].char_indices() {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' if depth == 0 => return q + k,
            ')' | ']' | '}' => depth -= 1,
            ' ' if depth == 0 => return q + k,
            _ => {}
        }
    }
    s.len()
}

/// "N-", "N,N'-", "O-": how long the locants of groups on other atoms than the ring's are.
fn hetero_locants(s: &str) -> usize {
    let b = s.as_bytes();
    let mut i = 0;
    loop {
        if !matches!(b.get(i), Some(b'N' | b'O' | b'S')) {
            return 0;
        }
        i += 1;
        while b.get(i) == Some(&b'\'') {
            i += 1;
        }
        match b.get(i) {
            Some(b',') => i += 1,
            Some(b'-') => return i + 1,
            _ => return 0,
        }
    }
}

/// "4-", "2,6-", "3'-": how long the numbers of groups are.
fn number_locants(s: &str) -> usize {
    let n = s.find(|c: char| !(c.is_ascii_digit() || matches!(c, ',' | '\''))).unwrap_or(0);
    if n > 0 && s[n..].starts_with('-') { n + 1 } else { 0 }
}

/// Where the parent may begin after the groups at `p` that stand on nitrogen and the like
/// ("N-methyl-N-(4-tolyl)…"), or have a number: after a bracket, or after any end of a group.
fn after_groups(s: &str, p: usize, end: usize, locants: fn(&str) -> usize) -> Vec<usize> {
    let h = locants(&s[p..end]);
    if h == 0 {
        return Vec::new();
    }
    let q = p + h + TIMES.iter().find(|(w, _)| s[p + h..end].starts_with(w)).map_or(0, |x| x.0.len());
    let ends: Vec<usize> = if s[q..end].starts_with(is_open) {
        closing(s, q).map(|e| e + 1).into_iter().collect()
    } else {
        let from = q + ["tert-", "sec-"].into_iter().find(|w| s[q..end].starts_with(w)).map_or(0, str::len);
        let letters = s[from..end].find(|c: char| !c.is_ascii_lowercase()).unwrap_or(end - from);
        (from + 3..=from + letters).filter(|&e| s[..e].ends_with(['o', 'l', 'y'])).collect()
    };
    let mut out = Vec::new();
    for e in ends {
        let e = e + usize::from(s[e..end].starts_with('-'));
        if e >= end {
            continue;
        }
        if locants(&s[e..end]) > 0 { out.extend(after_groups(s, e, end, locants)) } else { out.push(e) }
    }
    out
}

/// A name with `new` put at `at`, with the hyphens it needs there.
fn with(s: &str, at: usize, new: &str) -> String {
    let (before, after) = s.split_at(at);
    let a = if before.is_empty() || before.ends_with(|c: char| is_open(c) || matches!(c, ' ' | '-')) { "" } else { "-" };
    let b = if after.starts_with(|c: char| c.is_ascii_digit()) || hetero_locants(after) > 0 { "-" } else { "" };
    format!("{before}{a}{new}{b}{after}")
}

/// The drawing of a group that hangs on the stand-in ring, on a point.
fn off_ring(d: &Doc) -> Option<Doc> {
    let rings = stand_ins(d);
    let [ring] = &rings[..] else { return None };
    let out: Vec<(usize, usize)> = d.bonds.iter().filter(|b| ring.contains(&b.a) != ring.contains(&b.b)).map(|b| if ring.contains(&b.a) { (b.a, b.b) } else { (b.b, b.a) }).collect();
    let [(r, _)] = out[..] else { return None };
    let mut g = d.clone();
    make_point(&mut g, r);
    g.remove_atoms(&ring.iter().copied().filter(|&i| i != r).collect());
    Some(g)
}

fn stand_ins(d: &Doc) -> Vec<Vec<usize>> {
    chem::sssr(d).into_iter().filter(|r| r.len() == RING_SIZE && r.iter().all(|&i| d.atoms[i].el == elements::C && d.atoms[i].label.is_none())).collect()
}

fn make_point(d: &mut Doc, i: usize) {
    let a = &mut d.atoms[i];
    a.el = 0;
    a.hydrogens = None;
    a.show = false;
    a.label = Some(STAR.into());
    a.among = Some(Box::default());
}

/// The group a prefix names: "chloro", "tert-butyl", "(trifluoromethyl)", "(chlorophenyl)".
fn group(prefix: &str, deep: usize) -> Option<Doc> {
    if let Some(d) = GROUPS.with_borrow(|m| m.get(prefix).cloned()) {
        return d;
    }
    let text = if prefix.starts_with(is_open) { format!("{prefix}{RING}") } else { format!("({prefix}){RING}") };
    // (Inside it groups may be without a number too, but it is not itself to be taken off.)
    let inner = if deep < DEEP { build(&text, 1, deep + 1, 0).ok().map(|m| m.d) } else { None };
    let d = inner.or_else(|| read(&text)).as_ref().and_then(off_ring);
    GROUPS.with_borrow_mut(|m| m.insert(prefix.to_string(), d.clone()));
    d
}

/// The groups without a number that may begin at `j`, each with its multiplier and where it
/// ends: the longest first ("methylamino" before "methyl").
fn units_at<'a>(s: &'a str, j: usize, end: usize, deep: usize) -> Box<dyn Iterator<Item = (Unit, usize)> + 'a> {
    let t = &s[j..end];
    let times = || std::iter::once(("", 1)).chain(TIMES.iter().copied());
    for (word, count) in times() {
        if let Some(u) = t.strip_prefix(word).filter(|u| u.starts_with(is_open)) {
            let e = closing(u, 0).map_or(u.len(), |e| e + 1);
            // (Not a ring system's own bracket: "[2,2'-bipyridine]-4-carboxylate".)
            let unit = if e < u.len() && u[..e - 1].ends_with(['o', 'l', 'y', ')', ']']) { group(&u[..e], deep) } else { None };
            return Box::new(unit.map(|group| (Unit { group, count, sure: false }, j + word.len() + e)).into_iter());
        }
    }
    let from = ["tert-", "sec-", "di-tert-", "di-sec-", "tri-tert-"].into_iter().find(|w| t.starts_with(w)).map_or(0, str::len);
    let letters = from + t[from..].find(|c: char| !c.is_ascii_lowercase()).unwrap_or(t.len() - from);
    let ends = (3..=letters).rev().filter(move |&e| t[..e].ends_with(['o', 'l', 'y']) && e < t.len());
    Box::new(ends.flat_map(move |e| {
        times().filter_map(move |(word, count)| {
            let p = t[..e].strip_prefix(word)?;
            let p = if word.is_empty() { p } else { p.strip_prefix('-').unwrap_or(p) };
            let group = if p.len() >= 3 { group(p, deep) } else { None }?;
            Some((Unit { group, count, sure: false }, j + e))
        })
    }))
}

/// The groups without a number that begin at `q`: the name without them, where in it they
/// stood, and the groups. `pick`: how many ways to cut them off are to be passed over.
fn run_at(s: &str, q: usize, deep: usize, pick: &mut usize) -> Option<(String, Site)> {
    let end = level_end(s, q);
    if !s[q..end].starts_with(|c: char| c.is_ascii_lowercase() || is_open(c)) {
        return None;
    }
    // ("bromo-chlorobenzene".)
    let next = |j: usize| j + usize::from(s[j..end].starts_with('-') && s[j + 1..end].starts_with(|c: char| c.is_ascii_lowercase()));
    let first = units_at(s, q, end, deep).take(4).map(Some);
    // (With none taken, an old name may still stand there: "cresol". "Tolylpyridine" has two
    // places open, so there the group is taken off whole.)
    let whole = OLD.iter().any(|o| o.3 == "phenyl" && s[q..end].starts_with(o.0) && ring_site(&format!("{}{}", &s[..q], &s[q + o.0.len()..]), q));
    let (before, after) = if whole { (None, Some(None)) } else { (Some(None), None) };
    for start in before.into_iter().chain(first).chain(after) {
        let Some((u, e)) = start else {
            let old_alone = without(s, q, q, end, &[], deep);
            if old_alone.is_some() {
                return old_alone;
            }
            continue;
        };
        let single = u.count == 1;
        let (mut units, mut cuts) = (vec![u], vec![next(e)]);
        while units.len() < 5 {
            let j = *cuts.last().unwrap();
            let Some((u, e)) = units_at(s, j, end, deep).next() else { break };
            units.push(u);
            cuts.push(next(e));
        }
        for n in (1..=units.len()).rev() {
            let Some((joined, site)) = without(s, q, cuts[n - 1], end, &units[..n], deep) else { continue };
            // Cut where the reader cuts it: "chlorothiophenol" has a chlorine atom, not a
            // chlorothio group.
            if n == 1 && single && !cut_alike(s, q, &joined, &site) {
                continue;
            }
            if *pick == 0 {
                return Some((joined, site));
            }
            *pick -= 1;
        }
    }
    None
}

/// The name with the groups between `q` and `e` left out, if numbers in their place lead to a ring.
fn without(s: &str, q: usize, e: usize, end: usize, units: &[Unit], deep: usize) -> Option<(String, Site)> {
    let rest = s[e..end].strip_prefix('-').unwrap_or(&s[e..end]);
    if s[e..].starts_with(|c: char| c.is_ascii_digit()) && !s[..e].ends_with('-') {
        return None;
    }
    // The letter before a group on nitrogen stays with a group: "N-(chloro)phenyl…", not
    // "N-(benzenesulfonyl)-1-phenyl…".
    let word = level_start(s, q);
    if q > word && s[..q].ends_with('-') && hetero_locants(&s[s[..q - 1].rfind('-').map_or(word, |i| (i + 1).max(word))..]) > 0 && !(s[e..].starts_with(|c: char| c.is_ascii_lowercase()) && (e == q || s.as_bytes()[e - 1] != b'-')) {
        return None;
    }
    let (mut at, mut units) = (q, units.to_vec());
    // An old name after them: "cresol", "tolyl".
    let whole = &s[end - rest.len()..];
    let joined = if let Some(&(old, g, count, parent)) = OLD.iter().find(|o| whole.starts_with(o.0)) {
        units.push(Unit { group: group(g, deep)?, count, sure: true });
        let left = &whole[old.len()..];
        if parent == "phenyl" && !left.starts_with(')') {
            at += 1;
            format!("{}({parent}){left}", &s[..q])
        } else {
            format!("{}{parent}{left}", &s[..q])
        }
    } else if units.is_empty() || rest.is_empty() {
        return None;
    } else {
        // ("N-methyl" + "benzamide" have no hyphen between them, "2-bromo" + "4-methylphenol" do.)
        let hyphen = rest.starts_with(|c: char| c.is_ascii_digit()) && s[..q].ends_with(|c: char| c.is_ascii_lowercase() || c == ')');
        at += usize::from(hyphen);
        format!("{}{}{whole}", &s[..q], if hyphen { "-" } else { "" })
    };
    // Inside a bracket its content alone tells: "…(chloro·phenyl)…" as a group, or a parent.
    let near = joined[..at].rfind(is_open).filter(|&o| closing(&joined, o).is_some_and(|c| c >= at)).map(|o| (&joined[o + 1..closing(&joined, o).unwrap()], at - o));
    let ring = match near {
        Some((inside, k)) => ring_site(&format!("({inside}){RING}"), k) || ring_site(inside, k - 1),
        None => ring_site(&joined, at),
    };
    ring.then_some((joined, Site { at, units }))
}

/// Whether the reader, given a number, takes the same group off the name `s` at `q`.
fn cut_alike(s: &str, q: usize, joined: &str, site: &Site) -> bool {
    let Some(base) = read(joined) else { return false };
    let Some(k) = (1..=6).find(|k| marked(joined, site.at, &k.to_string(), &base).is_some()) else { return false };
    let Some(numbered) = read(&with(s, q, &format!("{k}-"))) else { return true };
    let Some(on) = marked(joined, site.at, &k.to_string(), &base) else { return false };
    let mut d = base;
    for i in on {
        let n = d.atoms.len();
        d.merge(&site.units[0].group, Vec2::ZERO);
        let Some(p) = (n..d.atoms.len()).find(|&x| is_point(&d, x) && listed(&d, x).is_none()) else { return false };
        for b in &mut d.bonds {
            if b.a == p {
                b.a = i;
            } else if b.b == p {
                b.b = i;
            }
        }
        d.remove_atoms(&HashSet::from([p]));
    }
    // (With further groups open in it, the group cannot be compared.)
    any(&d) || names::same_structure(&d, &numbered)
}

/// Whether numbers put at `at` lead to the atoms of a ring.
fn ring_site(s: &str, at: usize) -> bool {
    let Some(base) = read(s) else { return false };
    let rings: Vec<Vec<usize>> = chem::sssr(&base).into_iter().filter(|r| r.len() != RING_SIZE).collect();
    !rings.is_empty() && (1..=5).any(|k| marked(s, at, &k.to_string(), &base).is_some_and(|p| p.iter().any(|i| rings.iter().any(|r| r.contains(i)))))
}

/// An element that neither the name nor its compound has, for the marker, and its prefix.
fn marker(s: &str, base: &Doc) -> Option<(u8, &'static str)> {
    [(53u8, "iodo"), (35, "bromo"), (17, "chloro"), (9, "fluoro")].into_iter().find(|(z, w)| !base.atoms.iter().any(|a| a.el == *z) && !s.contains(&w[..w.len() - 1]))
}

/// The atoms of `base`, the compound of `s`, that carry the marker when it is put at `at` with the
/// number `k`.
fn marked(s: &str, at: usize, k: &str, base: &Doc) -> Option<Vec<usize>> {
    let (el, word) = marker(s, base)?;
    let d = read(&with(s, at, &if k.is_empty() { word.to_string() } else { format!("{k}-{word}") }))?;
    let on: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].el == el).collect();
    if on.is_empty() {
        return None;
    }
    let at: Vec<usize> = on.iter().map(|&i| d.neighbors(i).first().copied()).collect::<Option<_>>()?;
    let kept: Vec<usize> = (0..d.atoms.len()).filter(|i| !on.contains(i)).collect();
    let mut bare = d.clone();
    bare.remove_atoms(&on.iter().copied().collect());
    let map = same_atoms(&bare, base)?;
    at.iter().map(|a| Some(map[kept.iter().position(|k| k == a)?])).collect()
}

/// Whether the reader, given a group at `at` without a number, puts it where the parent has no
/// hydrogen, moving double bonds ("chloroisatin").
fn changes_parent(s: &str, at: usize, base: &Doc) -> bool {
    let Some((el, word)) = marker(s, base) else { return false };
    let Some(d) = read(&with(s, at, word)) else { return false };
    let on: HashSet<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].el == el).collect();
    let mut bare = d.clone();
    bare.remove_atoms(&on);
    !on.is_empty() && bare.atoms.len() == base.atoms.len() && bare.bonds.len() == base.bonds.len() && same_atoms(&bare, base).is_none()
}

/// For each atom of `a` the atom of `b` it is, two drawings of one compound. The reader builds
/// both alike, so the order is nearly always the same.
fn same_atoms(a: &Doc, b: &Doc) -> Option<Vec<usize>> {
    let n = a.atoms.len();
    if n != b.atoms.len() || a.bonds.len() != b.bonds.len() {
        return None;
    }
    // (With as many double bonds on each atom: the same hydrogens, however a benzene ring is drawn.)
    let more = |d: &Doc| {
        let mut m = vec![0u8; n];
        for x in &d.bonds {
            m[x.a] += x.order.saturating_sub(1);
            m[x.b] += x.order.saturating_sub(1);
        }
        m
    };
    let (ma, mb) = (more(a), more(b));
    let like = |i: usize, j: usize| a.atoms[i].el == b.atoms[j].el && a.atoms[i].charge == b.atoms[j].charge && a.atoms[i].label == b.atoms[j].label && ma[i] == mb[j];
    let pairs: HashSet<(usize, usize)> = b.bonds.iter().map(|x| (x.a.min(x.b), x.a.max(x.b))).collect();
    if (0..n).all(|i| like(i, i)) && a.bonds.iter().all(|x| pairs.contains(&(x.a.min(x.b), x.a.max(x.b)))) {
        return Some((0..n).collect());
    }
    // Otherwise atom by atom along the bonds.
    let (na, nb) = (a.adjacency(), b.adjacency());
    fn go(k: usize, order: &[usize], na: &[Vec<(usize, usize)>], nb: &[Vec<(usize, usize)>], map: &mut Vec<Option<usize>>, used: &mut Vec<bool>, like: &dyn Fn(usize, usize) -> bool, left: &mut usize) -> bool {
        let Some(&i) = order.get(k) else { return true };
        let near = na[i].iter().find_map(|x| map[x.0]);
        let tries: Vec<usize> = match near {
            Some(j) => nb[j].iter().map(|x| x.0).collect(),
            None => (0..nb.len()).collect(),
        };
        for j in tries {
            if *left == 0 {
                return false;
            }
            *left -= 1;
            if used[j] || !like(i, j) || na[i].len() != nb[j].len() || !na[i].iter().all(|x| map[x.0].is_none_or(|m| nb[j].iter().any(|y| y.0 == m))) {
                continue;
            }
            map[i] = Some(j);
            used[j] = true;
            if go(k + 1, order, na, nb, map, used, like, left) {
                return true;
            }
            map[i] = None;
            used[j] = false;
        }
        false
    }
    // Each atom after a neighbour of its own.
    let mut order: Vec<usize> = Vec::new();
    for s in 0..n {
        if order.contains(&s) {
            continue;
        }
        let from = order.len();
        order.push(s);
        let mut k = from;
        while k < order.len() {
            for x in &na[order[k]] {
                if !order.contains(&x.0) {
                    order.push(x.0);
                }
            }
            k += 1;
        }
    }
    let mut map = vec![None; n];
    go(0, &order, &na, &nb, &mut map, &mut vec![false; n], &like, &mut 20_000).then(|| map.into_iter().flatten().collect())
}

/// The places numbers put at `at` lead to: for each unit of the name that stands there (two in
/// "bis(phenyl)methane") the atoms, all of one ring system. `alone`: one group is all the name
/// leaves open.
fn site_places(s: &str, at: usize, base: &Doc, alone: bool) -> Tried<Vec<Vec<usize>>> {
    let rings = chem::sssr(base);
    // Ring atoms joined through shared atoms are one system.
    let mut system: Vec<usize> = (0..base.atoms.len()).collect();
    let in_ring = |i: usize| rings.iter().any(|r| r.contains(&i));
    for _ in 0..rings.len() {
        for r in &rings {
            let low = r.iter().map(|&i| system[i]).min().unwrap_or(0);
            r.iter().for_each(|&i| system[i] = low);
        }
    }
    let most = rings.iter().flatten().collect::<HashSet<_>>().len().min(30);
    let mut found: Vec<Vec<usize>> = Vec::new();
    let mut misses = 0;
    for k in 1..=most {
        match marked(s, at, &k.to_string(), base) {
            Some(p) => {
                found.push(p);
                misses = 0;
            }
            None => misses += 1,
        }
        // (Numbers of ring atoms with no hydrogen lie between the others.)
        if misses > 8 {
            break;
        }
    }
    if system.iter().enumerate().filter(|(i, _)| in_ring(*i)).map(|x| x.1).collect::<HashSet<_>>().len() > 1 {
        found.extend((1..=6).filter_map(|k| marked(s, at, &format!("{k}'"), base)));
    }
    let units = found.iter().map(Vec::len).max().unwrap_or(0);
    if units == 0 {
        return Err(Fail::Closed);
    }
    if found.iter().flatten().any(|&i| !in_ring(i)) {
        return Err(Fail::Missing);
    }
    let mut by: Vec<(usize, Vec<usize>)> = Vec::new();
    for &i in found.iter().flatten() {
        match by.iter_mut().find(|x| x.0 == system[i]) {
            Some(x) if x.1.contains(&i) => {}
            Some(x) => x.1.push(i),
            None => by.push((system[i], vec![i])),
        }
    }
    let mut out: Vec<Vec<usize>> = by.into_iter().map(|x| x.1).collect();
    if units == 1 && out.len() > 1 {
        // On either of two rings that are alike ("chlorobiphenyl"): on one of them.
        let with_marker = |p: &[usize]| p.iter().map(|&i| Known::new(put(base, i))).collect::<Vec<_>>();
        let first = with_marker(&out[0]);
        if !alone || !out[1..].iter().all(|o| with_marker(o).iter().all(|x| first.iter().any(|y| y.same(x)))) {
            return Err(Fail::Missing);
        }
        out.truncate(1);
    }
    // The numbers put on two like units may lead to every atom of the second ring and only to
    // half of the first, whose atoms are alike in pairs. With several groups on a ring the
    // others count as well: "oxybis(pentafluorobenzene)" leaves nothing open.
    if !alone {
        for list in &mut out {
            let known: Vec<Known> = list.iter().map(|&i| Known::new(put(base, i))).collect();
            let own = list.first().map(|&i| system[i]);
            let others = (0..base.atoms.len()).filter(|&i| in_ring(i) && Some(system[i]) == own && !list.contains(&i) && room(base, i) >= 1);
            let like: Vec<usize> = others.filter(|&i| { let k = Known::new(put(base, i)); known.iter().any(|x| x.same(&k)) }).collect();
            list.extend(like);
            list.sort_unstable();
        }
    }
    if units != out.len() { Err(Fail::Missing) } else { Ok(out) }
}

/// The drawing with a marker on the atom `i`.
fn put(d: &Doc, i: usize) -> Doc {
    let mut d = d.clone();
    let m = d.add_atom(d.atoms[i].pos, MARK);
    d.add_bond(i, m, 1, crate::doc::Stereo::None);
    d
}

/// Whether a group makes the same compound on each of these atoms.
fn all_alike(d: &Doc, places: &[usize]) -> bool {
    let Some(&f) = places.first() else { return false };
    let part: BTreeSet<usize> = d.pieces().into_iter().find(|x| x.contains(&f)).unwrap_or_default().into_iter().collect();
    let sub = d.extract(&Selection { atoms: part.clone(), ..Default::default() });
    let on = |i: usize| Some(Known::new(put(&sub, part.iter().position(|&k| k == i)?)));
    on(f).is_some_and(|x| places[1..].iter().all(|&i| on(i).is_some_and(|y| y.same(&x))))
}

/// Give the group at the point `p` its places: a bond where they are all alike, and none of the
/// others is open yet; else the list. True for a bond.
fn settle_group(d: &mut Doc, p: usize, places: &[usize]) -> bool {
    let order = d.bonds.iter().find(|b| b.a == p || b.b == p).map_or(1, |b| b.order as i32);
    let free: Vec<usize> = places.iter().copied().filter(|&i| room(d, i) >= order).collect();
    let alike = all_alike(d, &free);
    if alike {
        // (The group is moved, so that every direction on it stays what it was.)
        let by = d.atoms[free[0]].pos - d.atoms[p].pos;
        for i in d.pieces().into_iter().find(|x| x.contains(&p)).unwrap_or_default() {
            d.atoms[i].pos += by;
        }
        for b in &mut d.bonds {
            if b.a == p {
                b.a = free[0];
            } else if b.b == p {
                b.b = free[0];
            }
        }
        d.atoms[p].among = None;
        d.remove_atoms(&HashSet::from([p]));
    } else {
        d.atoms[p].among = Some(Box::new(places.to_vec()));
    }
    alike
}

/// Take the groups without a number off a name, from `from` on: what is left of it, and where
/// the groups stood.
fn strip(text: &str, from: usize, deep: usize, mut pick: usize) -> (String, Vec<Site>) {
    let mut s = text.to_string();
    let mut sites: Vec<Site> = Vec::new();
    let mut p = from;
    let mut after = None;
    while p < s.len() {
        let mut starts = p == 0 || s[..p].ends_with(|c: char| c == ' ' || is_open(c));
        if starts && descriptors(&s[p..]) > 0 {
            after = Some(p + descriptors(&s[p..]));
            starts = false;
        }
        starts |= after == Some(p);
        let mut here = Vec::new();
        if starts {
            let end = level_end(&s, p);
            let h = hetero_locants(&s[p..]);
            if h == 0 {
                here.push(p);
                // A group in brackets after one with a number: "2-bromo(chloro)phenol".
                if s[p..].starts_with(|c: char| c.is_ascii_digit()) {
                    here.extend((p + 3..end).filter(|&e| is_open(s.as_bytes()[e] as char) && level_end(&s[..e], p) == e && s[..e].ends_with(['o', 'l', 'y'])));
                    // Or one that has no hydrogen for the first: "2-methylnitroimidazole".
                    if UNREAD.get() {
                        let bare = |r: &str| ["nitro", "fluoro", "chloro", "bromo", "iodo", "cyano", "azido"].iter().any(|w| r.starts_with(w));
                        here.extend(after_groups(&s, p, end, number_locants).into_iter().filter(|&e| bare(s[e..].strip_prefix("di").or(s[e..].strip_prefix("tri")).unwrap_or(&s[e..]))));
                    }
                }
            } else {
                // After groups on nitrogen: "N-methylchlorobenzamide", "N-(4-tolyl)-nitrobenzamide".
                here.push(p + h);
                here.extend(after_groups(&s, p, end, hetero_locants));
            }
        }
        for q in here {
            let q = q + usize::from(q > 0 && q < s.len() && s[q..].starts_with('-') && !s[..q].ends_with('-'));
            // (A hyphen before a number there belongs to the next group.)
            if q >= s.len() || s[q..].starts_with(|c: char| c.is_ascii_digit()) {
                continue;
            }
            if let Some((rest, site)) = run_at(&s, q, deep, &mut pick) {
                s = rest;
                sites.push(site);
                break;
            }
        }
        p += 1;
    }
    (s, sites)
}

/// Read a name whose groups without a number are at `from` or after it.
fn build(text: &str, from: usize, deep: usize, pick: usize) -> Tried<Made> {
    let (s, sites) = strip(text, from, deep, pick);
    assemble(&s, sites)
}

/// Put the groups on the compound of the name `s`, each at the places its site has. The atoms
/// of that compound come first.
fn assemble(s: &str, sites: Vec<Site>) -> Tried<Made> {
    if sites.is_empty() {
        return Err(Fail::Closed);
    }
    // (Read as a radical, "phenoxy" is a group that belongs to what was cut off.)
    let base = or_closed(read(s).filter(|d| d.atoms.iter().all(|a| a.radical == 0)))?;
    let alone = sites.iter().flat_map(|x| &x.units).map(|u| u.count).sum::<usize>() == 1;
    let mut m = Made { d: base.clone(), places: Vec::new(), fixed: false, poor: false };
    for site in sites {
        m.poor |= changes_parent(s, site.at, &base);
        let mut lists = site_places(s, site.at, &base, alone)?;
        // (Where it is, a systematic name says: "methylpyridinamine" is no "N-methyl…".)
        let word = &s[site.at..level_end(s, site.at)];
        if !LOOSE.get()
            && ["anilin", "anilid", "amid", "hydrazid", "ylamine"].iter().any(|w| word.contains(w))
            && !["N-", "N,"].iter().any(|w| s.contains(w))
            && site.units.iter().any(|u| !u.sure && nitrogen_too(&u.group, &base))
        {
            return Err(Fail::Missing);
        }
        // On a benzene ring with no other number 1, "chloro-4-nitrobenzene" means 1-chloro.
        if (s[site.at..].starts_with(|c: char| c.is_ascii_digit()) || numbered(s, site.at))
            && lists.iter().any(|l| plain_ring(&base, l))
            && let Some(one) = marked(s, site.at, "1", &base)
        {
            if one.len() != 1 || site.units.len() != 1 || site.units[0].count != 1 {
                return Err(Fail::Closed);
            }
            lists = vec![one];
        }
        if m.places.is_empty() {
            m.places = lists[0].clone();
        }
        // The largest group first: it is the one to be fixed where one is.
        let mut units = site.units;
        units.sort_by_key(|u| std::cmp::Reverse(u.group.atoms.len()));
        for list in lists {
            for u in &units {
                for _ in 0..u.count {
                    let n = m.d.atoms.len();
                    m.d.merge(&u.group, Vec2::ZERO);
                    let p = or_closed((n..m.d.atoms.len()).find(|&i| is_point(&m.d, i) && listed(&m.d, i).is_none()))?;
                    m.fixed |= settle_group(&mut m.d, p, &list);
                }
            }
        }
    }
    Ok(m)
}

/// A ring of carbon atoms alone, with nothing on it but one group.
fn plain_ring(d: &Doc, places: &[usize]) -> bool {
    let rings = chem::sssr(d);
    rings.iter().any(|r| places.iter().all(|i| r.contains(i)) && r.iter().all(|&i| d.atoms[i].el == elements::C) && !rings.iter().any(|x| x != r && fused(x, r)))
}

/// Read a name that leaves places open.
fn open(text: &str, deep: usize, pick: usize) -> Tried<Made> {
    if deep > DEEP {
        return Err(Fail::Closed);
    }
    if let Ok(m) = linked(text, deep) {
        return Ok(m);
    }
    // A ring as a group with no number for its free valence: "(pyridinyl)", "naphthyl".
    for q in 0..text.len() {
        let after = hetero_locants(&text[q..]);
        if !(q == 0 || text[..q].ends_with(|c: char| c == ' ' || is_open(c))) {
            continue;
        }
        let q = q + after;
        let end = level_end(text, q);
        let Some((a, token, ring)) = RING_GROUPS.iter().filter_map(|&(t, r)| Some((text[q..end].find(t)?, t, r))).min_by_key(|x| (x.0, std::cmp::Reverse(x.1.len()))) else { continue };
        // ("Dichloroindolyl": "dichloro-1H-indole", with its hyphen.)
        let joint = if ring.starts_with(|c: char| c.is_ascii_digit()) && text[q..q + a].ends_with(|c: char| c.is_ascii_lowercase() || c == ')') { "-" } else { "" };
        let own = format!("{}{joint}{ring}", &text[q..q + a]);
        let rest = format!("{}{RING_YL}{}", &text[..q], &text[q + a + token.len()..]);
        let Some(rest) = whole(&rest, deep) else { continue };
        let Some(part) = ring_part(&own, deep) else { continue };
        return on_rings(rest, &part);
    }
    if pick == 0
        && let Some(x) = suffixed(text, deep)
    {
        return x;
    }
    build(text, 0, deep, pick.saturating_sub(1))
}

/// Two like rings with something between them, "methylenedianiline", "oxybis(chlorobenzene)".
fn linked(text: &str, deep: usize) -> Tried<Made> {
    for (link, now) in LINKS {
        let Some(r) = text.strip_prefix(link) else { continue };
        let own = match r.strip_prefix("bis") {
            Some(x) if x.starts_with(is_open) && closing(x, 0) == Some(x.len() - 1) => &x[1..x.len() - 1],
            _ => match r.strip_prefix("di") {
                Some(x) if x.starts_with(|c: char| c.is_ascii_lowercase()) => x,
                _ => continue,
            },
        };
        // ("methylenedibenzene-4,1-diyl diisocyanate": bound at both ends, no unit of its own.)
        if own.split(' ').next().is_some_and(|w| w.len() < own.len() && w.ends_with("yl")) {
            continue;
        }
        // (Ethylenedianiline is joined by its nitrogen atoms.)
        if own == "aniline" && now.contains("ethane") && !crate::smallacids::off() {
            continue;
        }
        let Some(part) = ring_part(own, deep) else { continue };
        // (On other rings such names mean the nitrogen atom: "carbonyldiimidazole". Beside a
        // number the link is at place 1: "oxybis(2-methylbenzene)".)
        if !plain_ring(&part.d, &part.places) || numbered(own, 0) {
            continue;
        }
        let Some(rest) = read(&format!("1,1'-{now}bis({RING})")) else { continue };
        return on_rings(rest, &part);
    }
    Err(Fail::Closed)
}

/// A ring with a suffix that has no number: "pyridinecarboxylic acid", "benzenediol". None where
/// the suffix leaves nothing open ("benzenesulfonic acid").
fn suffixed(text: &str, deep: usize) -> Option<Tried<Made>> {
    for suffix in SUFFIXES {
        for (f, _) in text.match_indices(suffix).filter(|(f, _)| f + suffix.len() == text.len() || text[f + suffix.len()..].starts_with(' ')) {
            let w = text[..f].rfind(' ').map_or(0, |i| i + 1);
            let word = &text[w..f];
            if !word.ends_with(|c: char| c.is_ascii_lowercase()) || word.contains(&RING[..RING.len() - 1]) || OLD.iter().any(|o| text[w..f + suffix.len()].ends_with(o.0)) {
                continue;
            }
            let (word, count) = TIMES[..3].iter().find_map(|(t, n)| Some((word.strip_suffix(t)?, *n))).unwrap_or((word, 1));
            let mut starts = vec![0];
            if hetero_locants(word) > 0 {
                starts = after_groups(word, 0, word.len(), hetero_locants);
            }
            for h in starts {
                // The ring without its own groups that have no number.
                let part = [word[h..].to_string(), format!("{}e", &word[h..])].into_iter().filter(|r| r.len() > 4).find_map(|r| {
                    let (s, sites) = strip(&r, 0, deep + 1, 0);
                    let d = read(&s).filter(|d| !chem::sssr(d).is_empty() && d.atoms.iter().all(|a| a.radical == 0))?;
                    Some((s, sites, d))
                });
                let Some((ring, mut sites, base)) = part else { continue };
                let front = descriptors(&ring);
                let Ok(places) = site_places(&ring, front, &base, true) else { continue };
                if count == 1 && all_alike(&base, &places[0]) {
                    continue;
                }
                // "4-methylbenzenesulfonamide": on the first atom.
                let digits = number_locants(&ring[front..]);
                // "4-toluenesulfonamide": the number is the suffix's own (the ring's name is read
                // the same with another one).
                let another = if ring[front..].starts_with("2-") { "3-" } else { "2-" };
                if digits > 0 && read(&format!("{}{another}{}", &ring[..front], &ring[front + digits..])).is_some_and(|d| names::same_structure(&d, &base)) {
                    continue;
                }
                if numbered(&ring, 0) && plain_ring(&base, &places[0]) && marked(&ring, front, "1", &base).is_some() {
                    continue;
                }
                // On another atom of the parent the suffix is a word of its own: "pyridylmethanol".
                let conjoined = ["acet", "methan", "ethan"].iter().any(|x| suffix.starts_with(x));
                let stand = if conjoined { RING_YL } else if suffix.starts_with(['a', 'o']) { &RING[..RING.len() - 1] } else { RING };
                // The words and the groups on nitrogen belong to the suffix ("methyl pyridinecarboxylate").
                let mut before = text[..w].to_string();
                if count > 1 {
                    let t = TIMES[count - 2].0;
                    if h > 0 || !(before.is_empty() || before.starts_with(t)) {
                        continue;
                    }
                    before = before.strip_prefix(t).unwrap_or(&before).to_string();
                }
                let Some(group) = whole(&format!("{before}{}{stand}{suffix}{}", &word[..h], &text[f + suffix.len()..]), deep).as_ref().and_then(off_ring) else { continue };
                let unit = Unit { group, count, sure: true };
                match sites.first_mut().filter(|x| x.at == front) {
                    Some(x) => x.units.push(unit),
                    None => sites.insert(0, Site { at: front, units: vec![unit] }),
                }
                return Some(assemble(&ring, sites));
            }
        }
    }
    None
}

/// A name read with whatever it leaves open, or as it is read otherwise.
fn whole(text: &str, deep: usize) -> Option<Doc> {
    match open(text, deep + 1, 0) {
        Ok(m) => Some(m.d),
        Err(_) => read(text),
    }
}

/// A ring by its own name ("pyridine", "chloropyridine"), and the atoms one more group may be on.
fn ring_part(own: &str, deep: usize) -> Option<Made> {
    if let Ok(x) = build(own, 0, deep + 1, 0) {
        return Some(x);
    }
    let d = read(own)?;
    let mut lists = site_places(own, 0, &d, true).ok()?;
    (lists.len() == 1).then(|| Made { d, places: lists.remove(0), fixed: false, poor: false })
}

/// Put the ring `part` in place of each stand-in ring of `rest`, bonded at one of its places.
fn on_rings(rest: Doc, part: &Made) -> Tried<Made> {
    let mut m = Made { d: rest, places: Vec::new(), fixed: part.fixed, poor: false };
    let d = &mut m.d;
    while let Some(ring) = stand_ins(d).into_iter().next() {
        let out: Vec<usize> = d.bonds.iter().filter(|b| ring.contains(&b.a) != ring.contains(&b.b)).map(|b| if ring.contains(&b.a) { b.a } else { b.b }).collect();
        let [r] = out[..] else { return Err(Fail::Closed) };
        make_point(d, r);
        let gone: HashSet<usize> = ring.iter().copied().filter(|&i| i != r).collect();
        let p = r - gone.iter().filter(|&&i| i < r).count();
        d.remove_atoms(&gone);
        let n = d.atoms.len();
        d.merge(&part.d, Vec2::ZERO);
        m.fixed |= settle_group(d, p, &part.places.iter().map(|i| i + n).collect::<Vec<_>>());
    }
    Ok(m)
}

// ---------------------------------------------------------------------------
// From the drawing to the name

/// The most compounds a drawing may stand for to be named, and the most atoms it may have.
const NAMED: usize = 100;
const NAMED_ATOMS: usize = 60;
/// How many of the compounds are named to find what their names have in common, and how many
/// at the most when all their names are given.
const SAMPLE: usize = 5;
const LISTED: usize = 10;

/// The name of a drawing with groups at unstated places: that of the compounds it stands for
/// without the numbers that tell them apart ("chlorobenzoic acid"), where such a name is read as
/// the same compounds; else the names of them all ("5-, 6-, 7- or 8-…"). `name_of` names one;
/// `kind` tells apart the namers it stands for.
pub fn structure_name(d: &Doc, kind: u8, name_of: &dyn Fn(&Doc) -> Option<String>) -> Option<String> {
    thread_local! {
        /// The drawing named last: its name is asked for more than once.
        static LAST: RefCell<Option<(String, Option<String>)>> = const { RefCell::new(None) };
    }
    let key = format!("{kind} {} {}", formats::write_smiles_stereo(d), d.captions.iter().map(|c| c.text.as_str()).collect::<Vec<_>>().join("|"));
    if let Some(n) = LAST.with_borrow(|l| l.as_ref().filter(|l| l.0 == key).map(|l| l.1.clone())) {
        return n;
    }
    let name = name_anew(d, name_of);
    LAST.set(Some((key, name.clone())));
    name
}

fn name_anew(d: &Doc, name_of: &dyn Fn(&Doc) -> Option<String>) -> Option<String> {
    // (A group written as a label, "COOH", is compared by its atoms.)
    let d = &formats::expand_labels(d);
    if d.atoms.len() > NAMED_ATOMS {
        return None;
    }
    // An asterisk without a bond says nothing yet.
    let bare: HashSet<usize> = (0..d.atoms.len()).filter(|&i| is_point(d, i) && d.degree(i) == 0).collect();
    if !bare.is_empty() {
        let mut d = d.clone();
        d.remove_atoms(&bare);
        return if d.atoms.is_empty() {
            None
        } else if any(&d) {
            name_anew(&d, name_of)
        } else {
            name_of(&d)
        };
    }
    let all = known_compounds(d, NAMED)?;
    let sample: Vec<usize> = if all.len() <= SAMPLE { (0..all.len()).collect() } else { (0..SAMPLE).map(|k| k * (all.len() - 1) / (SAMPLE - 1)).collect() };
    let mut names: Vec<Option<String>> = vec![None; all.len()];
    for &k in &sample {
        names[k] = Some(name_of(&all[k].d)?);
    }
    let some: Vec<String> = sample.iter().filter_map(|&k| names[k].clone()).collect();
    if all.len() == 1 {
        return some.into_iter().next();
    }
    if let Some(n) = unnumbered(&some, &all) {
        return Some(n);
    }
    if all.len() <= LISTED {
        let names = names.into_iter().zip(&all).map(|(n, x)| n.or_else(|| name_of(&x.d))).collect::<Option<Vec<String>>>()?;
        if let Some(n) = alternatives(names, " or ") {
            return Some(n);
        }
    }
    LOOSE.set(true);
    let name = unnumbered(&some, &all);
    LOOSE.set(false);
    name
}

/// The numbers in a name that say where groups are ("2,4-", "1′-"): where each begins and where
/// its hyphen ends.
fn numbers(name: &str) -> Vec<(usize, usize)> {
    let ch: Vec<(usize, char)> = name.char_indices().collect();
    let mut out = Vec::new();
    let mut square = 0;
    let mut i = 0;
    while i < ch.len() {
        let (at, c) = ch[i];
        match c {
            '[' => square += 1,
            ']' => square -= 1,
            _ => {}
        }
        let begins = c.is_ascii_digit() && (i == 0 || matches!(ch[i - 1].1, '-' | '(' | '[' | '{' | ' '));
        if !begins {
            i += 1;
            continue;
        }
        let mut k = i;
        while k < ch.len() && (ch[k].1.is_ascii_digit() || matches!(ch[k].1, ',' | '\'' | '′' | 'a'..='c')) {
            k += 1;
        }
        // (Not "1H-", nor the letters of a fusion name, "[1,2-b]".)
        if k < ch.len() && ch[k].1 == '-' && !(square > 0 && ch.get(k + 2).is_none_or(|c| matches!(c.1, ']' | ':' | ','))) {
            out.push((at, ch[k].0 + 1));
        }
        i = k.max(i + 1);
    }
    out
}

/// Whether the text after a number is a suffix or the free valence of a ring
/// ("carboxylic acid", "diol", "yl"), not a group.
fn is_suffix(rest: &str) -> bool {
    let bare = TIMES[..5].iter().find_map(|(t, _)| rest.strip_prefix(t)).unwrap_or(rest);
    ["yl", "carboxylic", "carboxylate", "carboxamide", "carbonitrile", "carbaldehyde", "carbonyl", "carbothio", "carbodithio", "carbohydraz", "carboximid", "sulfonic", "sulfonate", "sulfonamide", "sulfonyl ", "sulfinic", "sulfinate", "ol", "one", "thiol", "thione", "amine", "imine", "ene", "yne"]
        .iter()
        .any(|x| bare.starts_with(x))
}

/// A name without the numbers at these places in it. A group that follows another one is put in
/// brackets: "bromo(chloro)benzene", "chlorodi(methyl)benzene".
fn without_numbers(name: &str, drop: &[(usize, usize)]) -> Option<String> {
    let mut out = String::new();
    let mut from = 0;
    for &(a, b) in drop {
        // (None for a number inside a group that has been copied: "2-(propan-2-yl)".)
        out.push_str(name.get(from..a)?);
        from = b;
        if !out.ends_with('-') {
            continue;
        }
        out.pop();
        let rest = &name[b..];
        if is_suffix(rest) {
            // ("cyclohexan-1-one": "cyclohexanone".)
            continue;
        }
        if rest.starts_with(is_open) {
            continue;
        }
        let end = level_end(rest, 0);
        let (unit, e) = units_at(rest, 0, end, DEEP).next()?;
        let word = TIMES.iter().find(|(w, n)| *n == unit.count && unit.count > 1 && rest.starts_with(w)).map_or("", |x| x.0);
        out.push_str(&format!("{word}({})", &rest[word.len()..e]));
        from = b + e;
    }
    out.push_str(&name[from..]);
    Some(out)
}

/// The names of these compounds with the numbers left out that tell them apart, if the name
/// still means just them.
fn unnumbered(names: &[String], all: &[Known]) -> Option<String> {
    let at: Vec<Vec<(usize, usize)>> = names.iter().map(|n| numbers(n)).collect();
    // The same words with other numbers.
    let words = |k: usize| {
        let mut out = String::new();
        let mut from = 0;
        for &(a, b) in &at[k] {
            out.push_str(&names[k][from..a]);
            out.push('#');
            from = b;
        }
        out + &names[k][from..]
    };
    let mut forms: Vec<(String, Vec<usize>)> = Vec::new();
    for k in 0..names.len() {
        let w = words(k);
        match forms.iter_mut().find(|f| f.0 == w) {
            Some(f) => f.1.push(k),
            None => forms.push((w, vec![k])),
        }
    }
    forms.sort_by_key(|f| (std::cmp::Reverse(f.1.len()), f.0.len()));
    forms.iter().take(3).find_map(|(_, like)| unnumbered_of(names, &at, like, all))
}

/// The same for names that differ in nothing but their numbers.
fn unnumbered_of(names: &[String], at: &[Vec<(usize, usize)>], like: &[usize], all: &[Known]) -> Option<String> {
    let columns = at[like[0]].len();
    if columns == 0 || columns > 12 {
        return None;
    }
    let value = |k: usize, c: usize| &names[k][at[k][c].0..at[k][c].1];
    let varied: Vec<usize> = (0..columns).map(|c| like.iter().map(|&k| value(k, c)).collect::<HashSet<_>>().len()).collect();
    // The bracket each number stands in.
    let level = |c: usize| {
        let (name, to) = (&names[like[0]], at[like[0]][c].0);
        let mut open = Vec::new();
        for (i, ch) in name[..to].char_indices() {
            match ch {
                '(' | '[' | '{' | ' ' => open.push(i),
                ')' | ']' | '}' => drop(open.pop()),
                _ => {}
            }
        }
        open
    };
    let levels: Vec<Vec<usize>> = (0..columns).map(level).collect();
    let mut sets: Vec<Vec<usize>> = (1u32..1 << columns).filter(|m| m.count_ones() <= 3).map(|m| (0..columns).filter(|c| m >> c & 1 == 1).collect()).collect();
    // Numbers that are the same in every name are no part of what is left open, unless the
    // others alone will not do.
    sets.sort_by_key(|x: &Vec<usize>| (x.iter().filter(|&&c| varied[c] < 2).count(), x.len(), std::cmp::Reverse(x.iter().map(|&c| varied[c]).sum::<usize>())));
    let as_numbers = |k: usize, drop: &[usize]| -> Vec<u32> { (0..columns).filter(|c| !drop.contains(c)).flat_map(|c| value(k, c).split(|x: char| !x.is_ascii_digit()).filter_map(|x| x.parse().ok()).collect::<Vec<u32>>()).collect() };
    let first = |drop: &[usize]| like.iter().copied().min_by_key(|&k| as_numbers(k, drop));
    // A "1-" beside numbers that are left out says nothing: "1-bromo(chloro)benzene".
    let needless = |c: usize, drop: &[usize]| !drop.contains(&c) && first(drop).is_some_and(|k| value(k, c) == "1-") && drop.iter().any(|&x| levels[x] == levels[c]);
    let name_without = |drop: &[usize]| {
        let k = first(drop)?;
        let name = crate::iupac::nest_enclosures(&without_numbers(&names[k], &drop.iter().map(|&c| at[k][c]).collect::<Vec<_>>())?);
        let Some(Said::Drawn(d)) = from_name(&name) else { return None };
        let read = known_compounds(&formats::expand_labels(&d), NAMED)?;
        (read.len() == all.len() && read.iter().all(|x| all.iter().any(|y| y.same(x)))).then_some(name)
    };
    for drop in sets.into_iter().take(12) {
        let ones: Vec<usize> = (0..columns).filter(|&c| needless(c, &drop)).collect();
        if !ones.is_empty() {
            let mut more: Vec<usize> = drop.iter().copied().chain(ones).collect();
            more.sort();
            if let Some(name) = name_without(&more) {
                return Some(name);
            }
        }
        if let Some(name) = name_without(&drop) {
            return Some(name);
        }
    }
    None
}

/// Names one after another, "5-, 6-, 7- or 8-chloronaphthalene-1-carboxylic acid": in full where
/// they differ in more than their first number.
fn alternatives(names: Vec<String>, or: &str) -> Option<String> {
    let mut cut: Vec<(Vec<u32>, &str, &str)> = names.iter().filter_map(|n| numbers(n).first().filter(|x| x.0 == 0).map(|x| (n[..x.1 - 1].split(|c: char| !c.is_ascii_digit()).filter_map(|x| x.parse().ok()).collect(), &n[..x.1], &n[x.1..]))).collect();
    if cut.len() == names.len() && cut.iter().all(|x| x.2 == cut[0].2) {
        cut.sort();
        let (last, others) = cut.split_last()?;
        return Some(format!("{}{or}{}{}", others.iter().map(|x| x.1).collect::<Vec<_>>().join(", "), last.1, last.2));
    }
    // ("(thiophen-2-yl)acetic acid or (thiophen-3-yl)acetic acid": the lower numbers first.)
    let mut names = names;
    names.sort_by_cached_key(|n| (n.split(|c: char| !c.is_ascii_digit()).filter_map(|x| x.parse().ok()).collect::<Vec<u32>>(), n.clone()));
    (names.len() <= 4).then(|| names.join(or))
}

/// The names in "5-, 6- or 7-chloro…", each in full. None for one name.
pub fn each_alternative(name: &str) -> Option<Vec<String>> {
    // (Not "octane or one of its isomers", for a formula.)
    if name.contains(" or one of ") {
        return None;
    }
    let parts: Vec<&str> = name.split(" or ").collect();
    let [firsts, last] = parts[..] else { return (parts.len() > 2).then(|| parts.iter().map(|x| x.to_string()).collect()) };
    let locants: Vec<&str> = firsts.split(", ").collect();
    if locants.iter().all(|l| l.ends_with('-') && l.starts_with(|c: char| c.is_ascii_digit())) {
        let tail = &last[numbers(last).first().filter(|x| x.0 == 0)?.1..];
        return Some(locants.iter().map(|l| format!("{l}{tail}")).chain([last.to_string()]).collect());
    }
    Some(vec![firsts.to_string(), last.to_string()])
}

/// The names of `each_alternative` in another language, put together again with its "or".
pub fn joined(names: Vec<String>, code: &str) -> Option<String> {
    let or = match code {
        "ru" => " или ",
        "de" => " oder ",
        "fr" | "pt-BR" => " ou ",
        "es" => " o ",
        "ja" => "または",
        "ko" => " 또는 ",
        "zh-CN" => "或",
        _ => " or ",
    };
    alternatives(names, or)
}
