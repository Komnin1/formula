//! Carbohydrate names (P-102): the retained names of the monosaccharides with D and L, their
//! ring forms with α and β, glycosides, glycosyl groups, deoxy and amino sugars, alditols and
//! the acids, with the groups cited before them ("2,3,4,6-tetra-O-acetyl-α-D-glucopyranosyl
//! bromide").
//!
//! A name is read by building the sugar from its Fischer projection. Each carbon atom of the
//! chain is written with what stands on it, and the side of its hydroxy group gives the mark
//! of its configuration whatever the groups are, so nothing has to be known of their rank.

use crate::doc::Doc;
use crate::formats;

/// A parent monosaccharide: the stem of its name, its carbon atoms, whether it is a ketose
/// (the carbonyl group on C-2), the side of the hydroxy group on each stereocentre of the D
/// form from the top of the Fischer projection (R right, L left), and the positions that have
/// no hydroxy group.
struct Parent {
    stem: &'static str,
    n: usize,
    keto: bool,
    config: &'static str,
    deoxy: &'static [usize],
}

const fn parent(stem: &'static str, n: usize, keto: bool, config: &'static str, deoxy: &'static [usize]) -> Parent {
    Parent { stem, n, keto, config, deoxy }
}

/// (P-102.2: the aldoses to the hexoses, the ketoses, and fucose, quinovose and rhamnose.)
const PARENTS: &[Parent] = &[
    parent("glycer", 3, false, "R", &[]),
    parent("erythr", 4, false, "RR", &[]),
    parent("thre", 4, false, "LR", &[]),
    parent("rib", 5, false, "RRR", &[]),
    parent("arabin", 5, false, "LRR", &[]),
    parent("xyl", 5, false, "RLR", &[]),
    parent("lyx", 5, false, "LLR", &[]),
    parent("all", 6, false, "RRRR", &[]),
    parent("altr", 6, false, "LRRR", &[]),
    parent("gluc", 6, false, "RLRR", &[]),
    parent("mann", 6, false, "LLRR", &[]),
    parent("gul", 6, false, "RRLR", &[]),
    parent("id", 6, false, "LRLR", &[]),
    parent("galact", 6, false, "RLLR", &[]),
    parent("tal", 6, false, "LLLR", &[]),
    parent("erythrul", 4, true, "R", &[]),
    parent("ribul", 5, true, "RR", &[]),
    parent("xylul", 5, true, "LR", &[]),
    parent("psic", 6, true, "RRR", &[]),
    parent("fruct", 6, true, "LRR", &[]),
    parent("sorb", 6, true, "RLR", &[]),
    parent("tagat", 6, true, "LLR", &[]),
    parent("fuc", 6, false, "RLLR", &[6]),
    parent("rhamn", 6, false, "LLRR", &[6]),
    parent("quinov", 6, false, "RLRR", &[6]),
];

/// The configurational prefixes of the systematic names (P-102.3.5), as the sides of the
/// hydroxy groups of the D form.
const CONFIGS: &[(&str, &str)] = &[
    ("glycero", "R"),
    ("erythro", "RR"),
    ("threo", "LR"),
    ("ribo", "RRR"),
    ("arabino", "LRR"),
    ("xylo", "RLR"),
    ("lyxo", "LLR"),
    ("allo", "RRRR"),
    ("altro", "LRRR"),
    ("gluco", "RLRR"),
    ("manno", "LLRR"),
    ("gulo", "RRLR"),
    ("ido", "LRLR"),
    ("galacto", "RLLR"),
    ("talo", "LLLR"),
];

/// The stems of the systematic names by the length of the chain.
const CHAINS: &[(&str, usize)] = &[("tetr", 4), ("pent", 5), ("hex", 6), ("hept", 7), ("oct", 8), ("non", 9)];

const MULTS: &[(&str, usize)] = &[("tetrakis", 4), ("tris", 3), ("bis", 2), ("hexa", 6), ("penta", 5), ("tetra", 4), ("tri", 3), ("di", 2)];

/// The class words after a glycosyl group, as what stands on the anomeric carbon atom.
const CLASSES: &[(&str, &str)] = &[
    ("fluoride", "F"),
    ("chloride", "Cl"),
    ("bromide", "Br"),
    ("iodide", "I"),
    ("azide", "N=[N+]=[N-]"),
    ("cyanide", "C#N"),
    ("isothiocyanate", "N=C=S"),
    ("isocyanate", "N=C=O"),
    ("thiocyanate", "SC#N"),
    ("trichloroacetimidate", "OC(=N)C(Cl)(Cl)Cl"),
    ("phosphate", "OP(=O)(O)O"),
    ("acetate", "OC(C)=O"),
    ("benzoate", "OC(=O)c1ccccc1"),
];

/// Names that stand for one compound, as the names this reader reads.
const ALIASES: &[(&str, &str)] = &[
    ("sucrose", "β-D-fructofuranosyl α-D-glucopyranoside"),
    ("saccharose", "β-D-fructofuranosyl α-D-glucopyranoside"),
    ("lactose", "4-O-β-D-galactopyranosyl-D-glucopyranose"),
    ("maltose", "4-O-α-D-glucopyranosyl-D-glucopyranose"),
    ("cellobiose", "4-O-β-D-glucopyranosyl-D-glucopyranose"),
    ("trehalose", "α-D-glucopyranosyl α-D-glucopyranoside"),
    ("sorbitol", "D-glucitol"),
    ("dulcitol", "galactitol"),
    ("adonitol", "ribitol"),
    ("deoxyribose", "2-deoxyribose"),
    ("gluconolactone", "D-glucono-1,5-lactone"),
    ("adenosine", "9-(β-D-ribofuranosyl)-9H-purin-6-amine"),
    ("guanosine", "2-amino-9-(β-D-ribofuranosyl)-1,9-dihydro-6H-purin-6-one"),
    ("inosine", "9-(β-D-ribofuranosyl)-1,9-dihydro-6H-purin-6-one"),
    ("cytidine", "4-amino-1-(β-D-ribofuranosyl)pyrimidin-2(1H)-one"),
    ("uridine", "1-(β-D-ribofuranosyl)pyrimidine-2,4(1H,3H)-dione"),
    ("thymidine", "1-(2-deoxy-β-D-erythro-pentofuranosyl)-5-methylpyrimidine-2,4(1H,3H)-dione"),
    ("2′-deoxyadenosine", "9-(2-deoxy-β-D-erythro-pentofuranosyl)-9H-purin-6-amine"),
    ("2′-deoxyguanosine", "2-amino-9-(2-deoxy-β-D-erythro-pentofuranosyl)-1,9-dihydro-6H-purin-6-one"),
    ("2′-deoxycytidine", "4-amino-1-(2-deoxy-β-D-erythro-pentofuranosyl)pyrimidin-2(1H)-one"),
    ("2′-deoxyuridine", "1-(2-deoxy-β-D-erythro-pentofuranosyl)pyrimidine-2,4(1H,3H)-dione"),
];

/// Endings of other names for the same parents.
const SUFFIX_ALIASES: &[(&str, &str)] = &[("sorbitol", "glucitol"), ("dulcitol", "galactitol"), ("adonitol", "ribitol"), ("arabitol", "arabinitol")];

/// What stands on a carbon atom in place of the hydroxy group.
#[derive(Clone, PartialEq, Debug)]
enum Slot {
    /// A hydrogen atom (a deoxy position, or the carbon atom of a carbonyl group).
    H,
    /// A group, as SMILES from the atom on the carbon.
    Text(String),
    /// An atom written elsewhere, by the number of the bond that joins them.
    Link(u32),
    /// The atom written just before this carbon atom.
    Before,
}

#[derive(Clone, Debug)]
struct Carbon {
    /// The side of the group in the Fischer projection, true for the right.
    side: Option<bool>,
    x: Slot,
    /// What stands in place of the hydrogen atom.
    y: Option<String>,
    /// A carbonyl oxygen atom.
    oxo: bool,
    /// The bond to the ring oxygen atom, where this is the anomeric carbon atom (or the
    /// carbonyl carbon atom of a lactone).
    link: Option<u32>,
    /// A double bond to the next carbon atom of the chain (a glycal).
    ene: bool,
    /// An end of that double bond.
    flat: bool,
}

/// What is written above a carbon atom of the chain.
enum Above {
    Nothing,
    /// The carbon atom written before it.
    Chain,
    /// The carbon atoms above it as a branch (C-1 of a ketose).
    Branch(String),
}

/// One carbon atom of the chain as SMILES, with its branches. The four places of the Fischer
/// projection are top, left, right and bottom; read in that order they are "@".
fn carbon(c: &Carbon, above: &Above, below: bool) -> String {
    const TOP: u8 = 0;
    const LEFT: u8 = 1;
    const RIGHT: u8 = 2;
    const BOTTOM: u8 = 3;
    let (near, far) = if c.side == Some(true) { (RIGHT, LEFT) } else { (LEFT, RIGHT) };
    // The neighbours in the order they are written.
    let mut order: Vec<u8> = Vec::new();
    let (mut closures, mut branches) = (String::new(), String::new());
    if c.x == Slot::Before {
        order.push(near);
    } else if matches!(above, Above::Chain) {
        order.push(TOP);
    }
    let h_at = order.len();
    // The ring oxygen atom is formally at the top of the anomeric carbon atom; in a ketose
    // C-1 then stands where the hydrogen atom of an aldose does.
    if let Some(k) = c.link {
        closures += &format!("%({k})");
        order.push(TOP);
    }
    if let Slot::Link(k) = c.x {
        closures += &format!("%({k})");
        order.push(near);
    }
    if let Above::Branch(b) = above {
        branches += &format!("({b})");
        order.push(if c.link.is_some() { far } else { TOP });
    }
    if let Some(y) = &c.y {
        branches += &format!("({y})");
        order.push(far);
    }
    if let Slot::Text(x) = &c.x {
        branches += &format!("({x})");
        order.push(near);
    }
    if c.oxo {
        branches += "(=O)";
    }
    if below {
        order.push(BOTTOM);
    }
    let hydrogens = 4usize.saturating_sub(order.len() + if c.oxo { 2 } else { 0 });
    let mark = (|| {
        if c.oxo || c.flat || c.side.is_none() || hydrogens > 1 {
            return None;
        }
        let mut o = order.clone();
        if hydrogens == 1 {
            o.insert(h_at, (0..4u8).find(|p| !o.contains(p))?);
        }
        if o.len() != 4 || (0..4u8).any(|p| !o.contains(&p)) {
            return None;
        }
        let inversions = (0..4).flat_map(|i| (i + 1..4).map(move |j| (i, j))).filter(|&(i, j)| o[i] > o[j]).count();
        Some(if inversions % 2 == 0 { "@" } else { "@@" })
    })();
    match mark {
        Some(m) => format!("[C{m}{}]{closures}{branches}", if hydrogens == 1 { "H" } else { "" }),
        None => format!("C{closures}{branches}"),
    }
}

/// The chain as SMILES from its first carbon atom downward (from C-2 for a ketose, C-1 its
/// branch).
fn chain(cs: &[Carbon], start: usize) -> String {
    let mut out = String::new();
    for i in start..cs.len() {
        let above = if i > start {
            Above::Chain
        } else if start > 0 {
            Above::Branch(carbon(&cs[0], &Above::Nothing, false))
        } else {
            Above::Nothing
        };
        out += &carbon(&cs[i], &above, i + 1 < cs.len());
        if cs[i].ene {
            out.push('=');
        }
    }
    out
}

/// What the reading of one name keeps: the next free bond number, the parts written apart
/// (the carbon atoms of acetals), and what the name said of D and L.
#[derive(Clone, Default)]
struct St {
    next: u32,
    tails: Vec<String>,
    unstated: bool,
    racemic: bool,
}

impl St {
    fn bond(&mut self) -> u32 {
        self.next += 1;
        900 + self.next
    }
}

#[derive(Clone, Copy, PartialEq, Debug)]
enum Shape {
    Open,
    Ring(usize),
    /// A glycoside or glycosyl group named without the size of its ring.
    RingAny,
}

#[derive(Clone, Copy, PartialEq, Debug)]
enum Role {
    Free,
    Glycoside,
    Glycosyl,
}

#[derive(Clone, Copy, Debug)]
struct Ending {
    shape: Shape,
    role: Role,
    alditol: bool,
    /// C-1 is a carboxy group.
    onic: bool,
    /// The last carbon atom is a carboxy group.
    uronic: bool,
    /// The position of the hydroxy group that closes a lactone.
    lactone: Option<usize>,
    /// An amino group in place of the hydroxy group on C-2.
    amino: bool,
    /// An ester (or the acid): the word before the name is its group.
    ester: bool,
    /// A glycal: the ring with a double bond between C-1 and C-2 ("D-glucal").
    glycal: bool,
    /// An alditol with a double bond between C-1 and C-2 ("hex-1-enitol").
    enitol: bool,
}

const PLAIN: Ending = Ending { shape: Shape::Open, role: Role::Free, alditol: false, onic: false, uronic: false, lactone: None, amino: false, ester: false, glycal: false, enitol: false };

/// The ending of a sugar's name, with the text before it.
fn ending(w: &str) -> Option<(&str, Ending)> {
    let ring = |n| Shape::Ring(n);
    let table: &[(&str, Ending)] = &[
        ("opyranosiduronic acid", Ending { shape: ring(6), role: Role::Glycoside, uronic: true, ..PLAIN }),
        ("ofuranosiduronic acid", Ending { shape: ring(5), role: Role::Glycoside, uronic: true, ..PLAIN }),
        ("opyranuronic acid", Ending { shape: ring(6), uronic: true, ..PLAIN }),
        ("ofuranuronic acid", Ending { shape: ring(5), uronic: true, ..PLAIN }),
        ("opyranuronate", Ending { shape: ring(6), uronic: true, ester: true, ..PLAIN }),
        ("ofuranuronate", Ending { shape: ring(5), uronic: true, ester: true, ..PLAIN }),
        ("uronic acid", Ending { uronic: true, ..PLAIN }),
        ("uronate", Ending { uronic: true, ester: true, ..PLAIN }),
        ("ono-1,4-lactone", Ending { onic: true, lactone: Some(4), ..PLAIN }),
        ("ono-1,5-lactone", Ending { onic: true, lactone: Some(5), ..PLAIN }),
        ("ono-γ-lactone", Ending { onic: true, lactone: Some(4), ..PLAIN }),
        ("ono-δ-lactone", Ending { onic: true, lactone: Some(5), ..PLAIN }),
        ("ono-gamma-lactone", Ending { onic: true, lactone: Some(4), ..PLAIN }),
        ("ono-delta-lactone", Ending { onic: true, lactone: Some(5), ..PLAIN }),
        ("onic acid", Ending { onic: true, ..PLAIN }),
        ("onate", Ending { onic: true, ester: true, ..PLAIN }),
        ("aric acid", Ending { onic: true, uronic: true, ..PLAIN }),
        ("-1-enitol", Ending { alditol: true, enitol: true, ..PLAIN }),
        ("itol", Ending { alditol: true, ..PLAIN }),
        ("opyranoside", Ending { shape: ring(6), role: Role::Glycoside, ..PLAIN }),
        ("ofuranoside", Ending { shape: ring(5), role: Role::Glycoside, ..PLAIN }),
        ("oseptanoside", Ending { shape: ring(7), role: Role::Glycoside, ..PLAIN }),
        ("osaminide", Ending { shape: Shape::RingAny, role: Role::Glycoside, amino: true, ..PLAIN }),
        ("oside", Ending { shape: Shape::RingAny, role: Role::Glycoside, ..PLAIN }),
        ("opyranosyl", Ending { shape: ring(6), role: Role::Glycosyl, ..PLAIN }),
        ("ofuranosyl", Ending { shape: ring(5), role: Role::Glycosyl, ..PLAIN }),
        ("oseptanosyl", Ending { shape: ring(7), role: Role::Glycosyl, ..PLAIN }),
        ("osaminyl", Ending { shape: Shape::RingAny, role: Role::Glycosyl, amino: true, ..PLAIN }),
        ("osyl", Ending { shape: Shape::RingAny, role: Role::Glycosyl, ..PLAIN }),
        ("opyranosamine", Ending { shape: ring(6), amino: true, ..PLAIN }),
        ("opyranose", Ending { shape: ring(6), ..PLAIN }),
        ("ofuranose", Ending { shape: ring(5), ..PLAIN }),
        ("oseptanose", Ending { shape: ring(7), ..PLAIN }),
        ("osamine", Ending { amino: true, ..PLAIN }),
        ("ose", PLAIN),
        ("al", Ending { glycal: true, ..PLAIN }),
    ];
    table.iter().find_map(|(s, e)| strip_end(w, s).map(|rest| (rest, *e)))
}

/// `s` without `pat` at its end, the case of ASCII letters aside.
fn strip_end<'a>(s: &'a str, pat: &str) -> Option<&'a str> {
    let at = s.len().checked_sub(pat.len())?;
    (s.is_char_boundary(at) && s[at..].eq_ignore_ascii_case(pat)).then(|| &s[..at])
}

fn strip_start<'a>(s: &'a str, pat: &str) -> Option<&'a str> {
    (s.len() >= pat.len() && s.is_char_boundary(pat.len()) && s[..pat.len()].eq_ignore_ascii_case(pat)).then(|| &s[pat.len()..])
}

/// Whether a symbol (D, L, α) can stand after this text: at its start or after a mark.
fn boundary(s: &str) -> bool {
    s.chars().next_back().is_none_or(|c| !c.is_alphanumeric())
}

#[derive(Clone, Copy, PartialEq, Debug)]
enum Dl {
    D,
    L,
    Both,
    Unstated,
}

/// D, L or DL at the end of `s`, with the text before it.
fn dl(s: &str) -> (&str, Dl) {
    for (p, v) in [("DL-", Dl::Both), ("D,L-", Dl::Both), ("meso-", Dl::D), ("D-", Dl::D), ("L-", Dl::L)] {
        if let Some(rest) = strip_end(s, p).filter(|r| boundary(r)) {
            return (rest, v);
        }
    }
    (s, Dl::Unstated)
}

#[derive(Clone, Copy, PartialEq, Debug)]
enum Anomer {
    Alpha,
    Beta,
    Unstated,
}

/// A sugar's name taken apart: what is written before it in the same word, α or β, the
/// configurational prefixes from the one next to the stem outward, and the parent.
struct Word<'a> {
    prefix: &'a str,
    anomer: Anomer,
    groups: Vec<(Dl, &'static str)>,
    trivial: Option<&'static Parent>,
    n: usize,
    keto: bool,
    end: Ending,
}

fn word(w: &str) -> Option<Word<'_>> {
    let (rest, end) = match strip_end(w, "glyceraldehyde") {
        Some(r) => (&w[..r.len() + 6], PLAIN),
        None => ending(w)?,
    };
    // The parent: a retained name, or the stem of a systematic name with its prefixes.
    let mut stems: Vec<&'static Parent> = PARENTS.iter().collect();
    stems.sort_by_key(|p| std::cmp::Reverse(p.stem.len()));
    let (mut before, trivial, n, keto) = match stems.into_iter().find_map(|p| strip_end(rest, p.stem).map(|b| (b, p))) {
        Some((b, p)) => (b, Some(p), p.n, p.keto),
        None => {
            let (r, keto) = match strip_end(rest, "-2-ul").or_else(|| strip_end(rest, "ul")) {
                Some(r) => (r, true),
                None => (rest, false),
            };
            let (b, n) = CHAINS.iter().find_map(|(s, n)| strip_end(r, s).map(|b| (b, *n)))?;
            (b, None, n, keto)
        }
    };
    if trivial.is_some_and(|p| p.keto) && (end.alditol || end.onic || end.uronic || end.amino) {
        return None;
    }
    if end.glycal && !trivial.is_some_and(|p| ["gluc", "galact", "rhamn", "fuc", "xyl", "arabin", "all", "gul"].contains(&p.stem)) {
        return None;
    }
    let mut groups = Vec::new();
    let mut early = None;
    match trivial {
        Some(p) => {
            let (b, d) = dl(before);
            before = b;
            groups.push((d, p.config));
        }
        None => {
            loop {
                let Some((b, cfg)) = CONFIGS.iter().find_map(|(name, cfg)| {
                    let b = strip_end(before, name.to_string().as_str()).or_else(|| strip_end(before, &format!("{name}-")))?;
                    boundary(b).then_some((b, *cfg))
                }) else {
                    break;
                };
                let (b, d) = dl(b);
                before = b;
                groups.push((d, cfg));
                // ("D-glycero-α-D-gluco-heptopyranose": α and β stand before the prefix next
                // to the stem.)
                if groups.len() == 1 {
                    if let Some((b, a)) = anomer_at(before) {
                        before = b;
                        early = Some(a);
                    }
                }
            }
            if groups.is_empty() {
                return None;
            }
        }
    }
    let anomer = match early.or_else(|| anomer_at(before).map(|(b, a)| {
        before = b;
        a
    })) {
        Some(a) => a,
        None => Anomer::Unstated,
    };
    Some(Word { prefix: before, anomer, groups, trivial, n, keto, end })
}

/// α or β at the end of `s`, with the text before it.
fn anomer_at(s: &str) -> Option<(&str, Anomer)> {
    [("α,β-", Anomer::Unstated), ("α/β-", Anomer::Unstated), ("α-", Anomer::Alpha), ("β-", Anomer::Beta), ("alpha-", Anomer::Alpha), ("beta-", Anomer::Beta), ("aldehydo-", Anomer::Unstated), ("keto-", Anomer::Unstated)]
        .into_iter()
        .find_map(|(p, v)| strip_end(s, p).filter(|b| boundary(b)).map(|b| (b, v)))
}

/// What a prefix of the name does to the sugar.
#[derive(Clone, Debug)]
enum Kind {
    Deoxy,
    /// Sulfur or selenium in place of an oxygen atom.
    Thio(&'static str),
    Anhydro,
    /// A group on an oxygen, sulfur or nitrogen atom, or in place of a hydrogen atom of the
    /// chain ("C-methyl").
    On(char, String),
    /// A group in place of a hydroxy group ("2-amino-2-deoxy").
    Group(String),
}

#[derive(Clone, Debug)]
struct Item {
    /// The locants, in the sets a colon divides ("1,2:5,6").
    locs: Vec<Vec<usize>>,
    kind: Kind,
}

fn locants(s: &str) -> Option<Vec<Vec<usize>>> {
    s.split(':').map(|set| set.split(',').map(|l| l.trim_end_matches('′').parse::<usize>().ok().filter(|&n| n > 0)).collect::<Option<Vec<usize>>>()).collect()
}

/// The first atom of a SMILES text: where its symbol ends, and where the bond numbers after
/// it end.
fn first_atom(s: &str) -> Option<(usize, usize)> {
    let b = s.as_bytes();
    let en = match *b.first()? {
        b'[' => s.find(']')? + 1,
        c if c.is_ascii_alphabetic() => {
            if s.starts_with("Cl") || s.starts_with("Br") {
                2
            } else {
                1
            }
        }
        _ => return None,
    };
    let mut k = en;
    loop {
        if k < b.len() && b[k].is_ascii_digit() {
            k += 1;
        } else if k < b.len() && b[k] == b'%' {
            if s[k + 1..].starts_with('(') {
                k += 1 + s[k + 1..].find(')')? + 1;
            } else {
                k = (k + 3).min(b.len());
            }
        } else {
            break;
        }
    }
    Some((en, k))
}

/// A group written from its free valence, as it is written before the atom it is on: its
/// first atom, the rest as a branch.
fn lead(frag: &str) -> Option<String> {
    let (_, k) = first_atom(frag)?;
    Some(if k == frag.len() { frag.to_string() } else { format!("{}({})", &frag[..k], &frag[k..]) })
}

/// Text without the enclosing marks around all of it.
fn bare(s: &str) -> &str {
    let s = s.trim_matches('-');
    let Some(first) = s.chars().next() else { return s };
    let close = match first {
        '(' => ')',
        '[' => ']',
        '{' => '}',
        _ => return s,
    };
    if !s.ends_with(close) {
        return s;
    }
    let mut depth = 0;
    for (i, c) in s.char_indices() {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => {
                depth -= 1;
                if depth == 0 && i + c.len_utf8() < s.len() {
                    return s;
                }
            }
            _ => {}
        }
    }
    &s[1..s.len() - 1]
}

/// The group a word names, as SMILES from its free valence: a glycosyl group, or any group
/// the reader of names knows.
fn group(text: &str, st: &mut St) -> Option<String> {
    let t = bare(text);
    if t.is_empty() {
        return None;
    }
    if t.to_lowercase().ends_with("osyl") {
        let saved = st.clone();
        if let Some(w) = word(t) {
            if let Some(f) = items(w.prefix, st).and_then(|its| build(&w, &its, Top::Before, None, st)) {
                return Some(f);
            }
        }
        *st = saved;
    }
    crate::iupac::group_fragment(t).or_else(|| crate::iupac::group_fragment(&crate::readfix::rewrite(t)?))
}

/// The prefixes written before a sugar's name: "2-acetamido-3,4,6-tri-O-acetyl-2-deoxy".
fn items(p: &str, st: &mut St) -> Option<Vec<Item>> {
    let p = p.trim_start_matches('-');
    if p.trim_end_matches('-').is_empty() {
        return Some(Vec::new());
    }
    let lend = p.find(|c: char| !(c.is_ascii_digit() || c == ',' || c == ':' || c == '′')).unwrap_or(p.len());
    let (locs, rest) = if lend > 0 { (locants(&p[..lend])?, p[lend..].strip_prefix('-')?) } else { (Vec::new(), p) };
    // With a multiplier or without ("tri-O-acetyl", "trityl").
    let mut opts: Vec<(usize, &str)> = MULTS.iter().filter_map(|(m, k)| strip_start(rest, m).map(|r| (*k, r.strip_prefix('-').unwrap_or(r)))).collect();
    opts.push((1, rest));
    for (k, r) in opts {
        let (on, r) = match ["O-", "S-", "N-", "C-"].iter().find_map(|m| r.strip_prefix(m).map(|x| (m.chars().next(), x))) {
            Some((c, x)) => (c, x),
            None => (None, r),
        };
        // ("3,4,6-O-tribenzoyl": the multiplier after the letter.)
        let mut after: Vec<(usize, &str)> = Vec::new();
        if on.is_some() && k == 1 {
            after.extend(MULTS.iter().filter_map(|(m, n)| strip_start(r, m).map(|x| (*n, x.strip_prefix('-').unwrap_or(x)))));
        }
        after.push((k, r));
        for (k, r) in after {
        // Where the group's name can end: before the locants of the next prefix, or at the end.
        let mut cuts = Vec::new();
        let mut depth = 0;
        let cs: Vec<(usize, char)> = r.char_indices().collect();
        for (j, &(i, c)) in cs.iter().enumerate() {
            match c {
                '(' | '[' | '{' => depth += 1,
                ')' | ']' | '}' => depth -= 1,
                '-' if depth == 0 => {
                    let next = cs.get(j + 1).map(|x| x.1);
                    if next.is_some_and(|n| n.is_ascii_digit()) || r[i + 1..].starts_with("N-") || r[i + 1..].starts_with("O-") {
                        cuts.push(i);
                    }
                }
                _ => {}
            }
        }
        cuts.push(r.len());
        for cut in cuts {
            let saved = st.clone();
            if let Some(item) = item(&locs, k, on, &r[..cut], st) {
                if let Some(mut more) = items(&r[cut..], st) {
                    more.insert(0, item);
                    return Some(more);
                }
            }
            *st = saved;
        }
        }
    }
    None
}

fn item(locs: &[Vec<usize>], k: usize, on: Option<char>, g: &str, st: &mut St) -> Option<Item> {
    let g = g.trim_matches('-');
    let count: usize = locs.iter().map(Vec::len).sum();
    let pairs = locs.iter().all(|s| s.len() == 2) && locs.len() == k;
    let lower = g.to_lowercase();
    let kind = match (on, lower.as_str()) {
        (None, "deoxy") if count == k && count > 0 => Kind::Deoxy,
        (None, "thio") if count == k && count > 0 => Kind::Thio("S"),
        (None, "seleno") if count == k && count > 0 => Kind::Thio("[Se]"),
        (None, "anhydro") if pairs => Kind::Anhydro,
        (None, "deoxy" | "thio" | "seleno" | "anhydro") => return None,
        (Some(c), _) => {
            // A group on two oxygen atoms: an acetal, a carbonate, a silanediyl group.
            let f = match lower.as_str() {
                "carbonyl" if pairs => "=C=O".to_string(),
                "thiocarbonyl" | "carbonothioyl" if pairs => "=C=S".to_string(),
                "methylene" if pairs => "=C".to_string(),
                _ if pairs && lower.ends_with("silylene") => group(&format!("{}silylidene", &g[..g.len() - 8]), st)?,
                _ => group(g, st)?,
            };
            // (An acetal group stands on two oxygen atoms; a group on nitrogen needs no locant.)
            let fits = if f.starts_with('=') { c == 'O' && pairs } else { count == k || (c == 'N' && count == 0 && k == 1) };
            if !fits {
                return None;
            }
            Kind::On(c, f)
        }
        (None, _) => {
            if count != k || count == 0 {
                return None;
            }
            let f = group(g, st)?;
            if f.starts_with('=') {
                return None;
            }
            Kind::Group(f)
        }
    };
    Some(Item { locs: locs.to_vec(), kind })
}

/// What the anomeric carbon atom of a ring form is written after.
enum Top<'a> {
    /// A group written from its free valence ("O" for the free sugar).
    Atom(&'a str),
    /// The atom the text will be put after.
    Before,
    /// An atom written elsewhere.
    Link(u32),
}

/// The sugar as SMILES. `ester`: the group on the oxygen atom of the carboxy group.
fn build(w: &Word, its: &[Item], top: Top, ester: Option<&str>, st: &mut St) -> Option<String> {
    let (n, start) = (w.n, if w.keto { 1 } else { 0 });
    let e = w.end;
    let free = || Slot::Text("O".to_string());
    let mut cs: Vec<Carbon> = (0..n).map(|_| Carbon { side: None, x: free(), y: None, oxo: false, link: None, ene: false, flat: false }).collect();
    if let Some(p) = w.trivial {
        for &k in p.deoxy {
            cs[k - 1].x = Slot::H;
        }
    }
    if e.amino {
        cs[1].x = Slot::Text("N".to_string());
    }
    // The ring: its size, and the carbon atom that carries its oxygen atom.
    let size = match e.shape {
        // ("β-D-glucose" is the pyranose.)
        Shape::Open if w.anomer != Anomer::Unstated && e.role == Role::Free && !e.alditol && !e.onic => Some(if start + 4 < n { 6 } else { 5 }),
        Shape::Open => None,
        Shape::Ring(k) => Some(k),
        Shape::RingAny => Some(if w.keto || n == 4 || w.trivial.is_some_and(|p| p.stem == "rib") { 5 } else { 6 }),
    };
    let ring = match size {
        Some(k) => Some(start + k - 2).filter(|&r| r < n && r > start + 1)?.into(),
        None => None::<usize>,
    };
    // What stands on the anomeric carbon atom, where it is a group of the name.
    let mut atom: Option<String> = None;
    if let Some(r) = ring {
        if e.onic || e.alditol || cs[r].x != free() {
            return None;
        }
        let k = st.bond();
        cs[start].link = Some(k);
        cs[r].x = Slot::Text(format!("O%({k})"));
        cs[start].x = match top {
            Top::Atom(a) => {
                atom = Some(a.to_string());
                Slot::Before
            }
            Top::Before => Slot::Before,
            Top::Link(m) => Slot::Link(m),
        };
    } else if e.glycal {
        // (1,5-Anhydro-2-deoxy-…-1-enitol.)
        if n < 5 || cs[4].x != free() {
            return None;
        }
        let k = st.bond();
        cs[0].link = Some(k);
        cs[4].x = Slot::Text(format!("O%({k})"));
        (cs[0].x, cs[1].x) = (Slot::H, Slot::H);
        (cs[0].ene, cs[0].flat, cs[1].flat) = (true, true, true);
    } else if e.onic {
        cs[0].oxo = true;
        if let Some(l) = e.lactone {
            if l > n || cs[l - 1].x != free() {
                return None;
            }
            let k = st.bond();
            cs[0].link = Some(k);
            cs[0].x = Slot::H;
            cs[l - 1].x = Slot::Text(format!("O%({k})"));
        }
    } else if !e.alditol {
        cs[start].oxo = true;
        cs[start].x = Slot::H;
    }
    if e.enitol {
        (cs[0].ene, cs[0].flat, cs[1].flat) = (true, true, true);
    }
    if e.uronic {
        if cs[n - 1].x != free() {
            return None;
        }
        cs[n - 1].oxo = true;
    }
    if let Some(g) = ester {
        // (The ester of the one carboxy group there is.)
        let at = match (e.onic && e.lactone.is_none(), e.uronic) {
            (true, false) => 0,
            (false, true) => n - 1,
            _ => return None,
        };
        cs[at].x = Slot::Text(format!("O{g}"));
    }
    // The groups of the name. The anomeric position of a ring form is the atom before it.
    let anomeric = |l: usize| ring.is_some() && l == start + 1;
    let flat = |it: &Item| it.locs.iter().flatten().copied().collect::<Vec<usize>>();
    if its.iter().any(|it| flat(it).iter().any(|&l| l > n)) {
        return None;
    }
    let mut deoxy: Vec<usize> = its.iter().filter(|it| matches!(it.kind, Kind::Deoxy)).flat_map(flat).collect();
    let mut replaced: Vec<usize> = Vec::new();
    for it in its {
        if let Kind::Group(f) = &it.kind {
            for l in flat(it) {
                // In place of the hydroxy group the name takes away: "2-amino-2-deoxy". A
                // second group on the same carbon atom is in place of its hydrogen atom
                // ("2-deoxy-2,2-difluoro").
                let Some(at) = deoxy.iter().position(|&d| d == l) else {
                    if !replaced.contains(&l) || cs[l - 1].y.is_some() {
                        return None;
                    }
                    cs[l - 1].y = Some(f.clone());
                    continue;
                };
                deoxy.remove(at);
                if anomeric(l) || cs[l - 1].x != free() {
                    return None;
                }
                cs[l - 1].x = Slot::Text(f.clone());
                replaced.push(l);
            }
        }
    }
    for l in deoxy {
        if anomeric(l) || cs[l - 1].x != free() {
            return None;
        }
        cs[l - 1].x = Slot::H;
    }
    let mut on_n: Vec<(usize, String)> = Vec::new();
    for it in its {
        match &it.kind {
            Kind::On('O', f) if f.starts_with('=') => {
                // An acetal: its carbon atom is written apart, with a bond to each oxygen atom.
                let (en, _) = first_atom(&f[1..])?;
                for pair in &it.locs {
                    let (a, b) = (st.bond(), st.bond());
                    for (&l, k) in pair.iter().zip([a, b]) {
                        if anomeric(l) {
                            if atom.as_deref() != Some("O") {
                                return None;
                            }
                            atom = Some(format!("O%({k})"));
                        } else if cs[l - 1].x == free() {
                            cs[l - 1].x = Slot::Text(format!("O%({k})"));
                        } else {
                            return None;
                        }
                    }
                    st.tails.push(format!("{}%({a})%({b}){}", &f[1..1 + en], &f[1 + en..]));
                }
            }
            Kind::On('O', f) => {
                for l in flat(it) {
                    if anomeric(l) {
                        if atom.as_deref() != Some("O") {
                            return None;
                        }
                        atom = Some(format!("O{f}"));
                    } else if cs[l - 1].x == free() {
                        cs[l - 1].x = Slot::Text(format!("O{f}"));
                    } else {
                        return None;
                    }
                }
            }
            Kind::On('S', f) => {
                for l in flat(it) {
                    if anomeric(l) || cs[l - 1].x != free() {
                        return None;
                    }
                    cs[l - 1].x = Slot::Text(format!("S{f}"));
                }
            }
            Kind::On('C', f) => {
                for l in flat(it) {
                    if cs[l - 1].y.is_some() || cs[l - 1].oxo {
                        return None;
                    }
                    cs[l - 1].y = Some(f.clone());
                }
            }
            Kind::On('N', f) => {
                // On the amino group: the one the locant names, or the only one.
                let amino: Vec<usize> = (0..n).filter(|&i| matches!(&cs[i].x, Slot::Text(t) if t == "N")).collect();
                let at = match flat(it).as_slice() {
                    [] => (amino.len() == 1).then(|| amino[0])?,
                    [l] => amino.contains(&(l - 1)).then_some(l - 1)?,
                    _ => return None,
                };
                on_n.push((at, f.clone()));
            }
            Kind::Anhydro => {
                for pair in &it.locs {
                    let (a, b) = (pair[0].min(pair[1]), pair[0].max(pair[1]));
                    let k = st.bond();
                    if anomeric(a) {
                        if atom.as_deref() != Some("O") {
                            return None;
                        }
                        atom = Some(format!("O%({k})"));
                    } else if cs[a - 1].x == free() {
                        cs[a - 1].x = Slot::Text(format!("O%({k})"));
                    } else {
                        return None;
                    }
                    if a == b || anomeric(b) || cs[b - 1].x != free() {
                        return None;
                    }
                    cs[b - 1].x = Slot::Link(k);
                }
            }
            _ => {}
        }
    }
    for i in 0..n {
        let gs: Vec<&String> = on_n.iter().filter(|(at, _)| *at == i).map(|(_, f)| f).collect();
        cs[i].x = match gs.as_slice() {
            [] => continue,
            [f] => Slot::Text(format!("N{f}")),
            [f, g] => Slot::Text(format!("N({f}){g}")),
            _ => return None,
        };
    }
    // Sulfur in place of oxygen, the oxygen atom of the ring included ("5-thio").
    for it in its {
        let Kind::Thio(el) = it.kind else { continue };
        for l in flat(it) {
            let text = if anomeric(l) {
                atom.as_mut()?
            } else {
                match &mut cs[l - 1].x {
                    Slot::Text(t) => t,
                    _ => return None,
                }
            };
            if !text.starts_with('O') {
                return None;
            }
            text.replace_range(..1, el);
        }
    }
    // The configuration: the stereocentres from the top, each prefix of the name in turn from
    // the one next to the stem (the carbon atoms without a group of their own have none).
    // (Two like groups on a carbon atom, "2,2-difluoro", leave no centre there either.)
    let like = |i: usize| matches!((&cs[i].x, &cs[i].y), (Slot::Text(a), Some(b)) if a == b);
    let centres: Vec<usize> = (start + 1..n.saturating_sub(1)).filter(|&i| !cs[i].oxo && (w.trivial.is_some() || !cs[i].flat && !like(i) && (cs[i].x != Slot::H || cs[i].y.is_some()))).collect();
    if centres.len() != w.groups.iter().map(|g| g.1.len()).sum::<usize>() {
        return None;
    }
    let mut at = 0;
    let mut reference = None;
    // (One centre and neither D nor L: its configuration is not stated at all.)
    let open = centres.len() == 1 && ring.is_none() && w.groups.iter().all(|g| g.0 == Dl::Unstated);
    for (d, cfg) in w.groups.iter().filter(|_| !open) {
        match d {
            Dl::Both => st.racemic = true,
            Dl::Unstated => st.unstated = true,
            _ => {}
        }
        for c in cfg.chars() {
            cs[centres[at]].side = Some((c == 'R') != (*d == Dl::L));
            at += 1;
        }
        reference = reference.or(Some(centres[at - 1]));
    }
    if ring.is_some() {
        let r = cs[reference?].side?;
        cs[start].side = match w.anomer {
            Anomer::Alpha => Some(r),
            Anomer::Beta => Some(!r),
            Anomer::Unstated => None,
        };
    }
    let text = chain(&cs, start);
    Some(match atom {
        Some(a) => format!("{}{text}", lead(&a)?),
        None => text,
    })
}

/// The words of a name, divided at the spaces outside enclosing marks.
fn words(t: &str) -> Vec<&str> {
    let mut out = Vec::new();
    let (mut depth, mut from) = (0, 0);
    for (i, c) in t.char_indices() {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            ' ' if depth == 0 => {
                if i > from {
                    out.push(&t[from..i]);
                }
                from = i + 1;
            }
            _ => {}
        }
    }
    if from < t.len() {
        out.push(&t[from..]);
    }
    out
}

/// The places and the group of an acid with all it carries said (P-102.5.6.1.2):
/// "6-(dihydrogen phosphate)", "1,6-bis(phosphate)", "1-(trihydrogen diphosphate)".
fn said_ester(word: &str) -> Option<(Vec<Vec<usize>>, String)> {
    let (l, rest) = word.split_once('-')?;
    let l = locants(l)?;
    let count: usize = l.iter().map(Vec::len).sum();
    let rest = if count == 1 { rest } else { MULTS.iter().filter(|x| x.1 == count).find_map(|x| rest.strip_prefix(x.0))? };
    let inner = crate::phosphorus::bare(rest);
    if crate::smallacids::off() || l.len() != 1 || inner == rest {
        return None;
    }
    let f = match inner {
        "sulfate" | "hydrogen sulfate" => "S(=O)(=O)O".to_string(),
        _ => crate::phosphorus::on_oxygen(inner).or_else(|| crate::polyesters::on_oxygen(inner))?,
    };
    Some((l, f))
}

/// A name whose parent is a sugar: "methyl 2,3-di-O-benzyl-α-D-glucopyranoside".
fn whole(t: &str, st: &mut St) -> Option<String> {
    // ("β-L-rhamnose-1-phosphate": the ester written on.)
    let apart = ["phosphate", "sulfate"].iter().find_map(|word| {
        let lower = t.to_ascii_lowercase();
        let head = lower.strip_suffix(word)?;
        let head = MULTS.iter().find_map(|(m, _)| head.strip_suffix(m)).unwrap_or(head).strip_suffix('-')?;
        let from = head.trim_end_matches(|c: char| c.is_ascii_digit() || c == ',').strip_suffix('-').filter(|h| h.ends_with("ose"))?.len();
        (from + 1 < head.len()).then(|| format!("{} {}", &t[..from], &t[from + 1..]))
    });
    let t = apart.as_deref().unwrap_or(t);
    let ws = words(t);
    let mut k = ws.len();
    let mut class = None;
    let mut esters: Vec<Item> = Vec::new();
    let mut acid = false;
    if k >= 2 && ws[k - 1].eq_ignore_ascii_case("acid") {
        acid = true;
        k -= 1;
    } else if k >= 2 {
        let last = ws[k - 1].to_lowercase();
        if let Some((_, f)) = CLASSES.iter().find(|(c, _)| *c == last).filter(|_| ws[k - 2].to_lowercase().ends_with("osyl")) {
            class = Some(*f);
            k -= 1;
        } else if let Some((locs, f)) = [("phosphate", "P(=O)(O)O"), ("sulfate", "S(=O)(=O)O")].iter().find_map(|(word, f)| {
            // "6-phosphate", "1,6-bisphosphate".
            let head = last.strip_suffix(word)?;
            let (l, m) = head.split_once('-')?;
            let l = locants(l)?;
            let count = l.iter().map(Vec::len).sum::<usize>();
            (l.len() == 1 && ((m.is_empty() && count == 1) || MULTS.iter().any(|(x, n)| *x == m && *n == count))).then_some((l, *f))
        }) {
            esters.push(Item { locs, kind: Kind::On('O', f.to_string()) });
            k -= 1;
        } else if let Some((locs, f)) = said_ester(&last) {
            esters.push(Item { locs, kind: Kind::On('O', f) });
            k -= 1;
        }
    }
    let mut name = if acid { format!("{} acid", ws[k - 1]) } else { ws[k - 1].to_string() };
    // "β-D-glucopyranosylamine".
    if class.is_none() && name.to_lowercase().ends_with("osylamine") {
        name.truncate(name.len() - 5);
        class = Some("N");
    }
    let before = &ws[..k - 1];
    let w = word(&name)?;
    if before.len() > 1 {
        return None;
    }
    let mut prefix = w.prefix;
    let mut ester = None;
    let x = match w.end.role {
        // ("dibenzyl α-D-glucopyranosyl phosphate": the groups of the phosphate.)
        Role::Glycosyl if class == Some("OP(=O)(O)O") && before.len() == 1 => match crate::iupac::group_fragments(before[0])?.as_slice() {
            [g] => Some(format!("OP(=O)(O)O{g}")),
            [g, h] => Some(format!("OP(=O)(O{g})O{h}")),
            _ => return None,
        },
        Role::Glycosyl => Some(class?.to_string()),
        Role::Glycoside => {
            // The group of the glycoside: the word before, or the first part of the word
            // ("methyl-α-D-glucopyranoside").
            if let Some(s) = before.first().and_then(|g| configured_glycoside(g, &w, st)) {
                return Some(s);
            }
            let g = match before.first() {
                Some(g) => group(g, st)?,
                None => {
                    if prefix.contains(|c: char| c.is_ascii_digit()) || prefix.starts_with("N-") || prefix.starts_with("O-") {
                        return None;
                    }
                    let g = group(prefix, st)?;
                    prefix = "";
                    g
                }
            };
            Some(format!("O{g}"))
        }
        Role::Free => {
            match (before.first(), w.end.ester) {
                (Some(g), true) => ester = Some(group(g, st)?),
                (None, false) => {}
                _ => return None,
            }
            Some("O".to_string())
        }
    };
    if class.is_some() != (w.end.role == Role::Glycosyl) || (!before.is_empty() && w.end.role == Role::Glycosyl && class != Some("OP(=O)(O)O")) {
        return None;
    }
    let mut its = items(prefix, st)?;
    its.extend(esters);
    build(&w, &its, Top::Atom(x.as_deref()?), ester.as_deref(), st)
}

/// A glycoside whose group has a configuration of its own, "(2R)-butan-2-yl β-D-glucopyranoside".
/// The group is read as its fluoride, which ranks beside carbon as the oxygen atom does, and the
/// sugar's oxygen atom is written in the place of the fluorine atom.
fn configured_glycoside(group: &str, w: &Word, st: &mut St) -> Option<String> {
    let low = group.to_lowercase();
    if crate::iupac::without_descriptors(group) == group && !["cis-", "trans-"].iter().any(|x| low.contains(x)) || low.contains("fluor") || ["thio", "selen"].iter().any(|x| w.prefix.contains(x)) {
        return None;
    }
    let mut host = crate::names::name_to_structure(&format!("{} fluoride", bare(group)))?;
    let f: Vec<usize> = (0..host.atoms.len()).filter(|&i| host.atoms[i].el == 9).collect();
    let [f] = f[..] else { return None };
    if host.fragments().len() != 1 || host.neighbors(f).len() != 1 || !host.bonds.iter().any(|b| b.order == 2 || !matches!(b.stereo, crate::doc::Stereo::None)) {
        return None;
    }
    let (_, token) = MARKS[0];
    (host.atoms[f].el, host.atoms[f].hydrogens) = (32, Some(3));
    let s = renumber(&formats::write_smiles_stereo(&host));
    let i = s.find(token)?;
    let j = i + s[i..].find(']')? + 1;
    let saved = st.clone();
    let its = items(w.prefix, st);
    // (As the fluoride again, whose letters are those the name states.)
    let host = format!("{}F{}", &s[..i], &s[j..]);
    let at = atoms_of(&s[..i]).len();
    let text = its.and_then(|its| {
        if i > 0 {
            let sugar = build(w, &its, Top::Before, None, st)?;
            let extra = 1 + atoms_of(&sugar).len();
            return Some(settled(&host, at, format!("{}O{sugar}{}", &s[..i], &s[j..]), extra, &st.tails));
        }
        let k = st.bond();
        let sugar = build(w, &its, Top::Link(k), None, st)?;
        Some(settled(&host, at, format!("O%({k}){}.{sugar}", &s[j..]), 1, &st.tails))
    });
    if text.is_none() {
        *st = saved;
    }
    text
}

/// Where the atoms of a SMILES text stand in it, in their order.
fn atoms_of(s: &str) -> Vec<(usize, usize)> {
    let b = s.as_bytes();
    let mut out = Vec::new();
    let mut i = 0;
    while i < b.len() {
        let end = match b[i] {
            b'[' => i + s[i..].find(']').map_or(s.len() - i, |k| k + 1),
            // (A bond number of more than one digit.)
            b'%' => {
                i += if s[i + 1..].starts_with('(') { s[i..].find(')').map_or(s.len() - i, |k| k + 1) } else { 3 };
                continue;
            }
            _ if s[i..].starts_with("Cl") || s[i..].starts_with("Br") => i + 2,
            c if c.is_ascii_alphabetic() || c == b'*' => i + 1,
            _ => {
                i += 1;
                continue;
            }
        };
        out.push((i, end));
        i = end;
    }
    out
}

/// The text of the finished compound with the letters its name states. The group that marked the
/// sugar's place may rank otherwise than the sugar does ("CH2–O–" with another atom on it), so a
/// centre that has another letter now is turned over. `at` is the marker's place among the host's
/// atoms, and `extra` how many atoms stand there now.
fn settled(host: &str, at: usize, text: String, extra: usize, tails: &[String]) -> String {
    let whole = std::iter::once(text.as_str()).chain(tails.iter().map(String::as_str)).collect::<Vec<_>>().join(".");
    let (Ok(h), Ok(f)) = (formats::parse_smiles(host), formats::parse_smiles(&whole)) else { return text };
    let (stated, now) = (crate::cip::descriptors(&h).centres, crate::cip::descriptors(&f).centres);
    let spans = atoms_of(&text);
    let mut turned: Vec<(usize, usize)> = stated
        .iter()
        .filter(|x| *x.0 != at)
        .filter_map(|(&x, c)| {
            let y = if x < at { x } else { x - 1 + extra };
            (now.get(&y)?.to_ascii_uppercase() != c.to_ascii_uppercase()).then(|| spans.get(y).copied()).flatten()
        })
        .collect();
    turned.sort_unstable_by(|a, b| b.cmp(a));
    let mut out = text;
    for (a, b) in turned {
        let atom = &out[a..b];
        let other = if atom.contains("@@") { atom.replacen("@@", "@", 1) } else { atom.replacen('@', "@@", 1) };
        out.replace_range(a..b, &other);
    }
    out
}

/// The groups that mark the place of a glycosyl group while the rest of the name is read, one
/// for each depth of names within names.
const MARKS: &[(&str, &str)] = &[("germyl", "[Ge"), ("stannyl", "[Sn"), ("plumbyl", "[Pb")];

thread_local! {
    static DEPTH: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

/// How many glycosyl groups of the name being read have a mark in their place.
pub(crate) fn depth() -> usize {
    DEPTH.with(|d| d.get())
}

/// A name with a glycosyl group among its prefixes: "1-(β-D-ribofuranosyl)uracil". The rest
/// of the name is read with another group in its place, and the sugar is then put there.
fn embedded(t: &str, st: &mut St) -> Option<String> {
    // The glycosyl groups of the name: in enclosing marks, or written on ("…osyladenine").
    let mut spans: Vec<(usize, usize, &str)> = Vec::new();
    let mut open: Vec<usize> = Vec::new();
    for (i, c) in t.char_indices() {
        match c {
            '(' | '[' | '{' => open.push(i),
            ')' | ']' | '}' => {
                if let Some(a) = open.pop() {
                    if t[a + 1..i].to_lowercase().ends_with("osyl") {
                        spans.push((a, i + 1, &t[a + 1..i]));
                    }
                }
            }
            _ => {}
        }
    }
    let lower = t.to_lowercase();
    if lower.len() == t.len() {
        for (i, _) in lower.match_indices("osyl") {
            let end = i + 4;
            if !t[end..].starts_with(|c: char| c.is_ascii_alphabetic() || c == '-') {
                continue;
            }
            let from = t[..end].rfind([' ', '(', '[', '{']).map_or(0, |j| j + 1);
            if let Some(w) = word(&t[from..end]) {
                // (The locant before it is the place on the rest of the name.)
                spans.push((from + w.prefix.len(), end, &t[from + w.prefix.len()..end]));
            }
        }
    }
    let depth = depth();
    let &(mark, token) = MARKS.get(depth)?;
    for (a, b, inner) in spans {
        let saved = st.clone();
        let got = (|| {
            let w = word(bare(inner))?;
            if w.end.role != Role::Glycosyl {
                return None;
            }
            let its = items(w.prefix, st)?;
            // ("9-N-(β-D-ribofuranosyl)": the locant alone says where it is.)
            let head = match t[..a].strip_suffix("N-") {
                Some(h) if h.ends_with(|c: char| c == '-') && h[..h.len() - 1].ends_with(|c: char| c.is_ascii_digit()) => h,
                _ => &t[..a],
            };
            let rest = format!("{head}{mark}{}", &t[b..]);
            // The rest of the name has to stand for a compound that can be named.
            let read = |name: &str| {
                DEPTH.with(|d| d.set(depth + 1));
                let host = crate::names::name_to_structure(name);
                DEPTH.with(|d| d.set(depth));
                host.filter(|h| crate::names::structure_names(h).0.is_some())
            };
            let host = read(&rest).or_else(|| {
                // A purine with the group on N-9 or N-7 and no indicated hydrogen: it is there.
                let lower = rest.to_ascii_lowercase();
                let at = lower.find("purin").filter(|_| !lower.contains("h-purin"))?;
                let loc = ["9", "7"].into_iter().find(|l| lower.starts_with(&format!("{l}-{mark}")) || lower.contains(&format!("-{l}-{mark}")))?;
                let join = if rest[..at].ends_with(|c: char| c.is_alphanumeric() || c == ')') { "-" } else { "" };
                read(&format!("{}{join}{loc}H-{}", &rest[..at], &rest[at..]))
            });
            let s = renumber(&formats::write_smiles_stereo(&host?));
            let i = s.find(token)?;
            let j = i + s[i..].find(']')? + 1;
            if s[j..].contains(token) {
                return None;
            }
            if i > 0 && !s[..i].ends_with('.') {
                // After the atom it is on.
                let f = build(&w, &its, Top::Before, None, st)?;
                let extra = atoms_of(&f).len();
                return Some(settled(&s, atoms_of(&s[..i]).len(), format!("{}{f}{}", &s[..i], &s[j..]), extra, &st.tails));
            }
            // At the start of the text: the atom after it gets a bond to the sugar, which is
            // written apart.
            let k = st.bond();
            let (_, en) = first_atom(&s[j..])?;
            let f = build(&w, &its, Top::Link(k), None, st)?;
            Some(settled(&s, atoms_of(&s[..i]).len(), format!("{}{}%({k}){}.{f}", &s[..i], &s[j..j + en], &s[j + en..]), 0, &st.tails))
        })();
        if got.is_some() {
            return got;
        }
        *st = saved;
    }
    None
}

/// A SMILES text with numbers of their own for its ring bonds, so that text put into it can
/// use the single digits.
fn renumber(s: &str) -> String {
    let cs: Vec<char> = s.chars().collect();
    let mut out = String::new();
    let mut i = 0;
    while i < cs.len() {
        match cs[i] {
            '[' => {
                while i < cs.len() && cs[i] != ']' {
                    out.push(cs[i]);
                    i += 1;
                }
                continue;
            }
            '%' if cs.get(i + 1) == Some(&'(') => {
                let end = (i..cs.len()).find(|&j| cs[j] == ')').unwrap_or(cs.len() - 1);
                let n: String = cs[i + 2..end].iter().collect();
                out += &format!("%({})", 5000 + n.parse::<u32>().unwrap_or(0));
                i = end + 1;
                continue;
            }
            '%' => {
                let n: String = cs[i + 1..(i + 3).min(cs.len())].iter().collect();
                out += &format!("%({})", 500 + n.parse::<u32>().unwrap_or(0));
                i = (i + 3).min(cs.len());
                continue;
            }
            c if c.is_ascii_digit() => out += &format!("%({})", 500 + c.to_digit(10).unwrap_or(0)),
            c => out.push(c),
        }
        i += 1;
    }
    out
}

/// The name as this reader takes it: one kind of hyphen, capital D and L for the small
/// capitals, no signs of rotation.
fn tidy(name: &str) -> String {
    let mut s: String = name
        .trim()
        .chars()
        .map(|c| match c {
            '\u{2010}' | '\u{2011}' | '\u{2012}' | '\u{2013}' | '\u{2212}' => '-',
            'ᴅ' => 'D',
            'ʟ' => 'L',
            '\'' | '’' => '′',
            _ => c,
        })
        .collect();
    // (Line breaks leave a space after a hyphen or a comma: "β-D- glucopyranoside", "α, β-".)
    for (from, to) in [("- ", "-"), ("α, β", "α,β"), (", ", ",")] {
        let cs: Vec<char> = s.chars().collect();
        let mut out = String::new();
        let mut i = 0;
        let f: Vec<char> = from.chars().collect();
        while i < cs.len() {
            let fits = cs[i..].starts_with(&f) && i > 0 && !cs[i - 1].is_whitespace() && cs.get(i + f.len()).is_some_and(|c| c.is_alphanumeric() || *c == 'β');
            if fits && (from != ", " || cs[i - 1].is_ascii_digit() && cs[i + f.len()].is_ascii_digit()) {
                out.push_str(to);
                i += f.len();
            } else {
                out.push(cs[i]);
                i += 1;
            }
        }
        s = out;
    }
    // ("β-D-ribofuranos-1-yl" is the glycosyl group written with its locant.)
    for (from, to) in [("pyranos-1-yl", "pyranosyl"), ("furanos-1-yl", "furanosyl")] {
        s = s.replace(from, to);
    }
    for sign in ["(+)", "(-)", "(±)"] {
        s = s.replace(&format!("-{sign}-"), "-").replace(&format!("{sign}-"), "").replace(sign, "");
    }
    s
}

/// The structure a carbohydrate name stands for. A name without D or L gives the D form with
/// the words "or enantiomer"; "DL" gives it with "and enantiomer".
pub fn read(name: &str) -> Option<Doc> {
    let mut t = tidy(name);
    let lower = t.to_lowercase();
    if let Some((_, to)) = ALIASES.iter().find(|(from, _)| *from == lower) {
        t = to.to_string();
    } else if let Some((from, to)) = SUFFIX_ALIASES.iter().find(|(from, _)| lower.ends_with(from)) {
        if lower.len() == t.len() {
            t = format!("{}{to}", &t[..t.len() - from.len()]);
        }
    }
    let lower = t.to_lowercase();
    if !["ose", "osid", "osyl", "itol", "onic acid", "onate", "aric acid", "lactone", "osamin", "glyceraldehyde", "glucal", "galactal", "rhamnal", "fucal", "xylal", "arabinal", "allal", "gulal"].iter().any(|k| lower.contains(k)) {
        return None;
    }
    let mut st = St::default();
    let main = match whole(&t, &mut st) {
        Some(s) => s,
        None => {
            st = St::default();
            embedded(&t, &mut st)?
        }
    };
    let mut smi = main;
    for tail in &st.tails {
        smi += ".";
        smi += tail;
    }
    let d = formats::parse_smiles(&smi).ok()?;
    if d.atoms.is_empty() || (0..d.atoms.len()).any(|i| d.valence_error(i)) || d.fragments().len() != 1 {
        return None;
    }
    Some(if st.racemic {
        crate::relative::with_words(d, crate::relative::Kind::Racemic, true, true)
    } else if st.unstated {
        crate::relative::with_words(d, crate::relative::Kind::Relative, true, false)
    } else {
        d
    })
}

// The usual names of the monosaccharides, for structures drawn with their configuration.

/// A name this module gives: the SMILES it stands for, what kind of compound that is (carbon
/// and oxygen atoms, double bonds, rings), and a word for the compound itself where two names
/// stand for one ("D-glucitol" and "L-gulitol").
struct Candidate {
    name: String,
    smiles: String,
    kind: [usize; 4],
    compound: String,
}

fn candidates() -> &'static [Candidate] {
    static ALL: std::sync::OnceLock<Vec<Candidate>> = std::sync::OnceLock::new();
    ALL.get_or_init(|| {
        let mut names: Vec<(String, String)> = Vec::new();
        // In the alphabetical order of the stems, D before L: of two names for one compound
        // the first is the one to give (P-102.4).
        let mut ps: Vec<&Parent> = PARENTS.iter().collect();
        ps.sort_by_key(|p| p.stem);
        for p in ps {
            let stem = p.stem;
            for l in [false, true] {
                let dl = if l { "L" } else { "D" };
                if stem == "glycer" {
                    names.push((format!("{dl}-glyceraldehyde"), String::new()));
                    continue;
                }
                names.push((format!("{dl}-{stem}ose"), String::new()));
                let start = if p.keto { 1 } else { 0 };
                for (ring, word) in [(6, "opyranose"), (5, "ofuranose")] {
                    if start + ring - 2 < p.n && !p.deoxy.contains(&(start + ring - 1)) {
                        for anomer in ["α-", "β-", ""] {
                            names.push((format!("{anomer}{dl}-{stem}{word}"), String::new()));
                        }
                    }
                }
                if p.keto || !p.deoxy.is_empty() {
                    continue;
                }
                if p.n >= 4 {
                    names.push((format!("{dl}-{stem}onic acid"), String::new()));
                }
                if p.n >= 5 {
                    names.push((format!("{dl}-{stem}uronic acid"), String::new()));
                }
                // The alditols and aldaric acids: the same compound when the projection is
                // turned upside down, and a meso compound when that gives its mirror image.
                let sides: String = p.config.chars().map(|c| if (c == 'R') != l { 'R' } else { 'L' }).collect();
                let turned: String = sides.chars().rev().map(|c| if c == 'R' { 'L' } else { 'R' }).collect();
                let meso = p.config.chars().eq(p.config.chars().rev());
                if meso && l {
                    continue;
                }
                let pre = if meso { "meso" } else { dl };
                let same = sides.clone().min(turned);
                names.push((format!("{pre}-{stem}itol"), format!("itol {same}")));
                if p.n >= 5 {
                    names.push((format!("{pre}-{stem}aric acid"), format!("aric {same}")));
                }
            }
        }
        names
            .into_iter()
            .filter_map(|(name, compound)| {
                let smiles = whole(&name, &mut St::default())?;
                let count = |c: char| smiles.chars().filter(|x| *x == c).count();
                let kind = [count('C'), count('O'), count('='), count('%') / 2];
                let compound = if compound.is_empty() { name.clone() } else { compound };
                Some(Candidate { name, smiles, kind, compound })
            })
            .collect()
    })
}

/// The names this module gives to drawn structures (for the tests).
#[cfg(test)]
pub(crate) fn candidate_names() -> Vec<String> {
    candidates().iter().map(|c| c.name.clone()).collect()
}

thread_local! {
    /// While the names of the candidates are made, they are not looked up themselves.
    static BUILDING: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
    /// By kind of compound: systematic name → usual name (None where two compounds have one
    /// systematic name and so are not told apart).
    static NAMES: std::cell::RefCell<std::collections::HashMap<[usize; 4], std::collections::HashMap<String, Option<String>>>> = std::cell::RefCell::new(std::collections::HashMap::new());
    /// The systematic name of what a usual name stands for.
    static READ: std::cell::RefCell<std::collections::HashMap<String, Option<String>>> = std::cell::RefCell::new(std::collections::HashMap::new());
}

fn systematic_of(d: &Doc) -> Option<String> {
    let was = BUILDING.with(|b| b.replace(true));
    let name = crate::names::structure_names(d).0;
    BUILDING.with(|b| b.set(was));
    name
}

/// The kind of compound a drawing is, as the candidates are sorted: None where it has other
/// atoms than carbon, oxygen and hydrogen, or is no single uncharged compound.
fn kind_of(d: &Doc) -> Option<[usize; 4]> {
    if d.atoms.iter().any(|a| !matches!(a.el, 1 | 6 | 8) || a.charge != 0 || a.isotope != 0 || a.radical != 0 || a.label.is_some()) || d.fragments().len() != 1 {
        return None;
    }
    let heavy = |i: usize| d.atoms[i].el != 1;
    let atoms = (0..d.atoms.len()).filter(|&i| heavy(i)).count();
    let bonds: Vec<_> = d.bonds.iter().filter(|b| heavy(b.a) && heavy(b.b)).collect();
    let c = d.atoms.iter().filter(|a| a.el == 6).count();
    (3..=7).contains(&c).then(|| [c, d.atoms.iter().filter(|a| a.el == 8).count(), bonds.iter().filter(|b| b.order == 2).count(), (bonds.len() + 1).saturating_sub(atoms)])
}

/// The usual name of a structure: that of a monosaccharide drawn with its configuration
/// ("D-glucose", "β-D-glucopyranose", "D-mannitol"), or `trivial`, the name the table of
/// compounds has for a structure built like it. A carbohydrate name of the table is not
/// given to a drawing whose configuration is another one.
pub fn usual(d: &Doc, systematic: Option<&str>, trivial: Option<String>) -> Option<String> {
    if BUILDING.with(|b| b.get()) {
        return trivial;
    }
    let Some(sys) = systematic else { return trivial };
    // (As the finished name is written: "tetrol" for "tetraol".)
    let sys = &crate::iupac::elide_suffix_a(sys);
    // (The configuration drawn is in the name: nothing to look for in a name without it.)
    if !sys.contains('(') || !sys.chars().any(|c| matches!(c, 'R' | 'S')) {
        return trivial;
    }
    if let Some(kind) = kind_of(d).filter(|k| candidates().iter().any(|c| c.kind == *k)) {
        let known = NAMES.with(|m| m.borrow().get(&kind).cloned());
        let map = known.unwrap_or_else(|| {
            let mut found: std::collections::HashMap<String, (Option<String>, String)> = std::collections::HashMap::new();
            for c in candidates().iter().filter(|c| c.kind == kind) {
                let Some(name) = formats::parse_smiles(&c.smiles).ok().and_then(|x| systematic_of(&x)) else { continue };
                match found.get_mut(&name) {
                    None => {
                        found.insert(name, (Some(c.name.clone()), c.compound.clone()));
                    }
                    Some((n, compound)) if *compound != c.compound => *n = None,
                    _ => {}
                }
            }
            let map: std::collections::HashMap<String, Option<String>> = found.into_iter().map(|(k, v)| (k, v.0)).collect();
            NAMES.with(|m| m.borrow_mut().insert(kind, map.clone()));
            map
        });
        if let Some(Some(name)) = map.get(sys.as_str()) {
            return Some(name.clone());
        }
    }
    // A carbohydrate name from the table: kept where it stands for this configuration.
    let t = trivial?;
    let known = READ.with(|m| m.borrow().get(&t).cloned());
    let back = known.unwrap_or_else(|| {
        let was = BUILDING.with(|b| b.replace(true));
        let back = read(&t).and_then(|x| systematic_of(&x));
        BUILDING.with(|b| b.set(was));
        READ.with(|m| m.borrow_mut().insert(t.clone(), back.clone()));
        back
    });
    match back {
        Some(b) if b != *sys => None,
        _ => Some(t),
    }
}

/// The usual name of a sugar drawn with the words "and enantiomer" or "or enantiomer", from
/// the name of the enantiomer drawn: "DL-glucose" (P-102.3.7.1), "glucose".
pub fn usual_with_words(trivial: &str, kind: crate::relative::Kind) -> Option<String> {
    let w = word(trivial).filter(|w| w.prefix.is_empty() && w.groups.len() == 1)?;
    let _ = w;
    let (pre, rest) = ["α-", "β-", ""].iter().find_map(|p| {
        let r = trivial.strip_prefix(p)?;
        Some((*p, r.strip_prefix("D-").or_else(|| r.strip_prefix("L-"))?))
    })?;
    Some(match kind {
        crate::relative::Kind::Racemic => format!("{pre}DL-{rest}"),
        crate::relative::Kind::Relative => format!("{pre}{rest}"),
    })
}
