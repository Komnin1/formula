//! Systematic (IUPAC-style) chemical names, worked out on this computer.
//!
//! Reading (`name_to_smiles`): a name such as "3-(4-chlorophenyl)-2-methylpropanoic acid" is
//! taken apart into substituent prefixes, a parent (a chain, a ring or benzene) with its double
//! and triple bonds, and a suffix for the main group. The structure is then written as SMILES
//! and drawn by the SMILES reader.
//!
//! Writing (`structure_to_name`): for a drawn structure the main group, the parent chain or
//! ring and the numbering are chosen by the usual rules: most main groups, rings before chains,
//! longest chain, most multiple bonds, lowest locants for the main group, then for multiple
//! bonds, then for prefixes, then in alphabetical order. The name is then put together.
//!
//! Covered: chains, single carbocyclic rings and benzene, with halogens, alcohols, ethers,
//! amines, aldehydes, ketones, carboxylic acids, esters, amides, nitriles, thiols and nitro
//! groups. Fused or heterocyclic rings and stereodescriptors (R/S, E/Z) are not named here;
//! well-known compounds of that kind come from the built-in list in `names`.

use crate::chem;
use crate::doc::Doc;
use crate::formats;
use std::collections::HashSet;

pub const STEMS: [&str; 61] = [
    "", "meth", "eth", "prop", "but", "pent", "hex", "hept", "oct", "non", "dec", "undec", "dodec", "tridec", "tetradec", "pentadec", "hexadec",
    "heptadec", "octadec", "nonadec", "icos", "henicos", "docos", "tricos", "tetracos", "pentacos", "hexacos", "heptacos", "octacos", "nonacos",
    "triacont", "hentriacont", "dotriacont", "tritriacont", "tetratriacont", "pentatriacont", "hexatriacont", "heptatriacont", "octatriacont",
    "nonatriacont", "tetracont", "hentetracont", "dotetracont", "tritetracont", "tetratetracont", "pentatetracont", "hexatetracont", "heptatetracont", "octatetracont", "nonatetracont", "pentacont", "henpentacont", "dopentacont", "tripentacont", "tetrapentacont", "pentapentacont", "hexapentacont", "heptapentacont", "octapentacont", "nonapentacont", "hexacont",
];
/// Multiplying prefixes (P-14.2.1): up to 30, for "undecafluoropentyl" and the like.
const MULT: [&str; 31] = [
    "", "", "di", "tri", "tetra", "penta", "hexa", "hepta", "octa", "nona", "deca", "undeca", "dodeca", "trideca", "tetradeca", "pentadeca", "hexadeca",
    "heptadeca", "octadeca", "nonadeca", "icosa", "henicosa", "docosa", "tricosa", "tetracosa", "pentacosa", "hexacosa", "heptacosa", "octacosa", "nonacosa",
    "triaconta",
];
/// Multipliers up to 20, for "tetradecahydro".
const MANY: [&str; 21] = [
    "", "", "di", "tri", "tetra", "penta", "hexa", "hepta", "octa", "nona", "deca", "undeca", "dodeca", "trideca", "tetradeca", "pentadeca", "hexadeca",
    "heptadeca", "octadeca", "nonadeca", "icosa",
];
const MULT_COMPLEX: [&str; 21] = [
    "", "", "bis", "tris", "tetrakis", "pentakis", "hexakis", "heptakis", "octakis", "nonakis", "decakis", "undecakis", "dodecakis", "tridecakis",
    "tetradecakis", "pentadecakis", "hexadecakis", "heptadecakis", "octadecakis", "nonadecakis", "icosakis",
];

// ===========================================================================
// Reading names
// ===========================================================================

/// The kind of main group a name's suffix gives.
#[derive(Clone, Copy, PartialEq, Debug)]
enum Suf {
    Ol,
    One,
    Al,
    Acid,
    Amine,
    Nitrile,
    Amide,
    Thiol,
    Selenol,
    Tellurol,
    Oate,
    Aminium,
    Yl,
    /// An acyl group: "propanoyl" (attached through its C=O carbon).
    Oyl,
    // On a ring atom, the group's carbon outside the ring.
    CarboxylicAcid,
    Carbaldehyde,
    Carbonitrile,
    Carboxamide,
    Carboxylate,
    Hydrazide,
    Carbohydrazide,
    Thione,
    Thioamide,
    Carbothioamide,
    Imidamide,
    Carboximidamide,
    Sulfonamide,
    Sulfinamide,
    SulfonicAcid,
    Sulfonate,
}

/// A parent skeleton being built: atoms in order, the bonds between neighbours, and the
/// groups hanging from each atom (as SMILES starting with the attached atom).
#[derive(Clone)]
struct Skel {
    atoms: Vec<&'static str>,
    /// `bonds[i]` joins atom i and atom i+1 (for a ring, the last one closes it); 0 = aromatic.
    bonds: Vec<u8>,
    ring: bool,
    branches: Vec<Vec<String>>,
}

impl Skel {
    fn chain(n: usize) -> Skel {
        Skel { atoms: vec!["C"; n], bonds: vec![1; n.saturating_sub(1)], ring: false, branches: vec![Vec::new(); n] }
    }
    fn cyclo(n: usize) -> Skel {
        Skel { atoms: vec!["C"; n], bonds: vec![1; n], ring: true, branches: vec![Vec::new(); n] }
    }
    fn benzene() -> Skel {
        Skel { atoms: vec!["c"; 6], bonds: vec![0; 6], ring: true, branches: vec![Vec::new(); 6] }
    }
    fn len(&self) -> usize {
        self.atoms.len()
    }

    fn bond_text(o: u8) -> &'static str {
        match o {
            2 => "=",
            3 => "#",
            _ => "",
        }
    }

    fn atom_text(&self, i: usize) -> String {
        let mut s = self.atoms[i].to_string();
        for b in &self.branches[i] {
            s.push('(');
            s.push_str(b);
            s.push(')');
        }
        s
    }

    /// SMILES starting at atom `root` (so it can hang from another atom as a group).
    fn smiles(&self, root: usize, depth: usize) -> String {
        let n = self.len();
        if self.ring {
            let digit = ring_num(if depth < 10 { 90 + depth } else { 1000 + depth });
            let mut s = String::new();
            for k in 0..n {
                let i = (root + k) % n;
                if k > 0 {
                    s.push_str(Self::bond_text(self.bonds[(i + n - 1) % n]));
                }
                s.push_str(self.atoms[i]);
                if k == 0 {
                    s.push_str(&digit);
                }
                for b in &self.branches[i] {
                    s.push('(');
                    s.push_str(b);
                    s.push(')');
                }
                if k == n - 1 {
                    s.push_str(Self::bond_text(self.bonds[i]));
                    s.push_str(&digit);
                }
            }
            return s;
        }
        // A chain: the root, then the part before it as a branch and the part after it.
        let walk = |from: usize, forward: bool| -> String {
            let mut s = String::new();
            let mut i = from;
            loop {
                let prev = if forward { i - 1 } else { i + 1 };
                s.push_str(Self::bond_text(self.bonds[prev.min(i)]));
                s.push_str(&self.atom_text(i));
                if forward {
                    if i + 1 >= n {
                        break;
                    }
                    i += 1;
                } else {
                    if i == 0 {
                        break;
                    }
                    i -= 1;
                }
            }
            s
        };
        let mut s = self.atom_text(root);
        let left = if root > 0 { Some(walk(root - 1, false)) } else { None };
        let right = if root + 1 < n { Some(walk(root + 1, true)) } else { None };
        match (left, right) {
            (Some(l), Some(r)) => {
                s.push('(');
                s.push_str(&l);
                s.push(')');
                s.push_str(&r);
            }
            (Some(l), None) => s.push_str(&l),
            (None, Some(r)) => s.push_str(&r),
            (None, None) => {}
        }
        s
    }
}

/// A position-by-position reader over a name.
struct Cur<'a> {
    s: &'a str,
    i: usize,
}

impl<'a> Cur<'a> {
    fn new(s: &'a str) -> Self {
        Cur { s, i: 0 }
    }
    fn rest(&self) -> &'a str {
        &self.s[self.i..]
    }
    fn done(&self) -> bool {
        self.i >= self.s.len()
    }
    fn starts(&self, lit: &str) -> bool {
        self.rest().starts_with(lit)
    }
    fn eat(&mut self, lit: &str) -> bool {
        if self.starts(lit) {
            self.i += lit.len();
            true
        } else {
            false
        }
    }
    /// "1,2,4" (numbers, or "n" for a nitrogen); nothing is consumed if there is none.
    fn locant_list(&mut self) -> Option<Vec<String>> {
        let save = self.i;
        let mut out = Vec::new();
        loop {
            let r = self.rest();
            let digits: String = r.chars().take_while(|c| c.is_ascii_digit()).collect();
            if !digits.is_empty() {
                self.i += digits.len();
                // Primes are kept ("3'"): spiro names number their second component that way.
                let mut l = digits;
                while self.eat("'") {
                    l.push('\'');
                }
                // A fusion atom's letter: "6a", "3a'" ("6,6,6a-trimethyl").
                let r2 = self.rest();
                let mut ch = r2.chars();
                if let (Some(c), Some(next)) = (ch.next(), ch.next()) {
                    if ('a'..='h').contains(&c) && matches!(next, ',' | '-' | '\'') {
                        self.i += 1;
                        l.push(c);
                        while self.eat("'") {
                            l.push('\'');
                        }
                    }
                }
                out.push(l);
            } else if r.starts_with('n') && matches!(r.as_bytes().get(1), Some(b',') | Some(b'-')) {
                self.i += 1;
                out.push("N".into());
            } else if r.starts_with("n''") && matches!(r.as_bytes().get(3), Some(b',') | Some(b'-')) {
                self.i += 3;
                out.push("N''".into());
            } else if r.starts_with("n'") && matches!(r.as_bytes().get(2), Some(b',') | Some(b'-')) {
                self.i += 2;
                out.push("N'".into());
            } else if let Some(k) = r.strip_prefix('n').map(n_number).filter(|k| k.1 > 0) {
                // "N¹", "N4": which nitrogen of a diamine.
                self.i += 1 + k.1;
                out.push(format!("N{}", k.0));
            } else {
                break;
            }
            if !self.eat(",") {
                break;
            }
        }
        if out.is_empty() {
            self.i = save;
            None
        } else {
            Some(out)
        }
    }
    /// "-1,2-" as numbers; restores the position if not there.
    fn dash_locs(&mut self) -> Option<Vec<usize>> {
        let save = self.i;
        if !self.eat("-") {
            return None;
        }
        let Some(l) = self.locant_list() else {
            self.i = save;
            return None;
        };
        if !self.eat("-") {
            self.i = save;
            return None;
        }
        let nums: Option<Vec<usize>> = l.iter().map(|x| x.trim_end_matches('\'').parse().ok()).collect();
        if nums.is_none() {
            self.i = save;
        }
        nums
    }
    /// di, tri, … (1 when there is none).
    fn mult(&mut self) -> usize {
        for (k, m) in MULT.iter().enumerate().rev() {
            if k >= 2 && self.eat(m) {
                return k;
            }
        }
        1
    }
}

/// One stereodescriptor with its locant, lower-cased: "2e", "s", "7'r", "8'ar", "4as", "1''s".
fn stereo_token(t: &str) -> bool {
    let t = t.trim_start_matches(|c: char| c.is_ascii_digit());
    let t = t.trim_start_matches('\'');
    // A letter locant ("4a", "8'a") before the descriptor.
    let t = match t.as_bytes() {
        [l, _] if (b'a'..=b'd').contains(l) => &t[1..],
        _ => t,
    };
    let t = t.trim_start_matches('\'');
    matches!(t, "e" | "z" | "r" | "s")
}

/// "λ³" written "λ3", as names are read.
fn lambda_digits(s: &str) -> String {
    let mut s = s.to_string();
    for (i, d) in "⁰¹²³⁴⁵⁶⁷⁸⁹".chars().enumerate() {
        s = s.replace(&format!("λ{}", d), &format!("λ{}", i));
    }
    s
}

/// Lower-case, single spaces, plain hyphens, without stereodescriptors such as "(2e)-" or "(s)-".
fn normalize(name: &str) -> String {
    let mut s: String = name
        .trim()
        .to_lowercase()
        .chars()
        .map(|c| match c {
            '\u{2010}' | '\u{2011}' | '\u{2012}' | '\u{2013}' | '\u{2014}' | '\u{2212}' => '-',
            '′' => '\'',
            '″' => '\u{1}',
            '‴' => '\u{2}',
            '[' | '{' => '(',
            ']' | '}' => ')',
            _ => c,
        })
        .collect();
    // Double and triple primes as plain ones: "2″" → "2''".
    s = s.replace('\u{1}', "''").replace('\u{2}', "'''");
    // "λ⁴" as typed or copied, read as "λ4".
    for (i, d) in "⁰¹²³⁴⁵⁶⁷⁸⁹".chars().enumerate() {
        s = s.replace(&format!("λ{}", d), &format!("λ{}", i));
    }
    while s.contains("  ") {
        s = s.replace("  ", " ");
    }
    loop {
        let before = s.clone();
        if s.starts_with('(') {
            if let Some(end) = s.find(")-") {
                let inner = &s[1..end];
                let stereo = !inner.is_empty()
                    && inner.split(',').all(|t| {
                        let t = t.trim();
                        matches!(t, "+" | "-" | "±" | "rs" | "sr") || stereo_token(t) || matches!(t.trim_start_matches(|c: char| c.is_ascii_digit()), "rs" | "sr")
                    });
                if stereo {
                    s = s[end + 2..].to_string();
                }
            }
        }
        for p in ["dl-", "d-", "l-", "(+)-", "(-)-", "(±)-", "cis-", "trans-", "e-", "z-"] {
            if let Some(r) = s.strip_prefix(p) {
                s = r.to_string();
            }
        }
        if s == before {
            break;
        }
    }
    // Descriptors at the start of a later word: "methyl (2r)-2-aminopropanoate".
    let words: Vec<String> = s.split(' ').map(|w| strip_word_stereo(w).to_string()).collect();
    words.join(" ")
}

/// A word without its leading stereodescriptors: "(2r,3'r,3as)-…", "(1e)-…", "(r*)-…".
fn strip_word_stereo(mut w: &str) -> &str {
    loop {
        let Some(rest) = w.strip_prefix('(') else { return w };
        let Some(end) = rest.find(")-") else { return w };
        let inner = &rest[..end];
        let ok = !inner.is_empty()
            && inner.split(',').all(|t| {
                let t = t.trim().trim_start_matches(|c: char| c.is_ascii_digit());
                let t = t.trim_start_matches('\'');
                let t = if t.len() >= 2 && ('a'..='h').contains(&t.chars().next().unwrap_or(' ')) && !matches!(t, "rs" | "sr") { &t[1..] } else { t };
                let t = t.trim_start_matches('\'').trim_end_matches('*');
                matches!(t, "e" | "z" | "r" | "s" | "+" | "-" | "±" | "rs" | "sr" | "m" | "p")
            });
        if !ok {
            return w;
        }
        w = &rest[end + 2..];
    }
}

thread_local! {
    /// Naming the substituted ring of an ionic ferrocene: a five-carbon ring with C⁻ is the
    /// "ferrocene" template.
    static FERROCENE_MODE: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
    /// How deep name reading is: the iron of a ferrocene is added by the outermost read only.
    static READ_DEPTH: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

/// Whether cyclopentadienide rings are being named as ferrocene now.
pub fn ferrocene_mode() -> bool {
    FERROCENE_MODE.with(|m| m.get())
}

/// Run `f` with a cyclopentadienide ring named as ferrocene.
pub fn with_ferrocene<R>(f: impl FnOnce() -> R) -> R {
    FERROCENE_MODE.with(|m| m.set(true));
    let r = f();
    FERROCENE_MODE.with(|m| m.set(false));
    r
}

/// SMILES for a name, or None when the name can't be read.
pub fn name_to_smiles(name: &str) -> Option<String> {
    if name.to_lowercase().ends_with("thioic s-acid") {
        return read_thioic_acid(name);
    }
    if ["²H", "³H", "²h", "³h"].iter().any(|w| name.contains(w)) {
        let n = name.replace("²h", "²H").replace("³h", "³H");
        return read_hydrogen_isotopes(&n).or_else(|| read_side_isotopes(&n));
    }
    // A ferrocene with a group on each ring: "1-(1′-acetylferrocen-1-yl)ethan-1-one".
    let prime = name.replace('\'', "′");
    if let Some(at) = prime.find("1′-").filter(|_| prime.contains("ferrocen")) {
        let rest = &prime[at + "1′-".len()..];
        let plen = if rest.starts_with('(') || rest.starts_with('[') {
            let mut depth = 0;
            let mut end = None;
            for (k, c) in rest.char_indices() {
                match c {
                    '(' | '[' | '{' => depth += 1,
                    ')' | ']' | '}' => {
                        depth -= 1;
                        if depth == 0 {
                            end = Some(k + 1);
                            break;
                        }
                    }
                    _ => {}
                }
            }
            end?
        } else {
            rest.find("ferrocen")?
        };
        let p2 = &rest[..plen];
        if !rest[plen..].starts_with("ferrocen") || prime[at + 1..].contains("1′-") && prime[at + "1′-".len() + plen..].contains("1′-") {
            return None;
        }
        let main = format!("{}{}", &prime[..at], &rest[plen..]);
        let inner = p2.strip_prefix('(').and_then(|x| x.strip_suffix(')')).or_else(|| p2.strip_prefix('[').and_then(|x| x.strip_suffix(']'))).unwrap_or(p2);
        let ring_a = name_to_smiles_inner(&main)?;
        let ring_b = name_to_smiles_inner(&format!("1-({})ferrocene", inner))?;
        if !(ring_a.contains("[C-]") || ring_a.contains("[CH-]")) || !(ring_b.contains("[C-]") || ring_b.contains("[CH-]")) {
            return None;
        }
        return Some(format!("{}.{}.[Fe+2]", ring_a, ring_b));
    }
    let lower = name.to_lowercase();
    // "ferrocenylmethanol", "ferrocenecarboxylic acid": the one group is at position 1.
    let name = &if lower.contains("ferrocen") {
        let mut t = lower.replace("(ferrocenyl)", "ferrocenyl").replace("ferrocenyl", "(ferrocen-1-yl)");
        for (a, b) in [("ferrocenec", "ferrocene-1-c"), ("ferrocenes", "ferrocene-1-s"), ("ferrocenea", "ferrocen-1-a"), ("ferrocenol", "ferrocen-1-ol"), ("ferrocenamine", "ferrocen-1-amine")] {
            t = t.replace(a, b);
        }
        t
    } else {
        name.to_string()
    };
    // Diazonium ions, read as the sulfonic acid of the same name.
    if let Some(head) = name.strip_suffix("diazonium") {
        if !head.contains("sulfon") {
            let smi = name_to_smiles_inner(&format!("{}sulfonic acid", head))?;
            let mut d = formats::parse_smiles(&smi).ok()?;
            let ss: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].el == 16).collect();
            let [sx] = ss[..] else { return None };
            let os: Vec<usize> = d.neighbors(sx).into_iter().filter(|&o| d.atoms[o].el == 8 && d.neighbors(o).len() == 1).collect();
            if os.len() != 3 {
                return None;
            }
            d.atoms[sx].el = 7;
            d.atoms[sx].charge = 1;
            let keep = os[0];
            d.atoms[keep].el = 7;
            if let Some(b) = d.find_bond(sx, keep) {
                d.bonds[b].order = 3;
            }
            d.remove_atoms(&os[1..].iter().copied().collect());
            return Some(formats::write_smiles(&d));
        }
    }
    // Azolides: "5-phenyl-1H-tetrazol-1-ide", read as the NH compound with that H taken off.
    if let Some(head) = name.strip_suffix("-ide") {
        let digits: String = head.chars().rev().take_while(|c| c.is_ascii_digit()).collect();
        let base = &head[..head.len() - digits.len()];
        if !digits.is_empty() && base.ends_with('-') && base[..base.len() - 1].ends_with(|c: char| c.is_ascii_alphabetic()) {
            let stem = &base[..base.len() - 1];
            let smi = name_to_smiles_inner(&if stem.ends_with("ium") { stem.to_string() } else { format!("{}e", stem) })?;
            let mut d = formats::parse_smiles(&smi).ok()?;
            let nh: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].el == 7 && d.atoms[i].charge == 0 && d.neighbors(i).len() == 2 && d.bond_order_sum(i) == 2 && d.implicit_h(i) == 1 && doc_in_ring(&d, i)).collect();
            let [x] = nh[..] else { return None };
            d.atoms[x].charge = -1;
            return Some(formats::write_smiles(&d));
        }
    }
    READ_DEPTH.with(|c| c.set(c.get() + 1));
    let smi = name_to_smiles_inner(name);
    let outer = READ_DEPTH.with(|c| {
        c.set(c.get() - 1);
        c.get() == 0
    });
    let smi = smi?;
    // A ferrocene: the substituted ring read here, the iron and the other ring added — once,
    // for the whole name (a complex's ferrocenyl ligands are read inside it).
    if outer && name.to_lowercase().contains("ferrocen") && (smi.contains("[C-]") || smi.contains("[CH-]")) {
        let k = smi.matches("[C-]").count() + smi.matches("[CH-]").count();
        return Some(format!("{}{}", smi, ".[Fe+2].[cH-]1cccc1".repeat(k)));
    }
    Some(smi)
}

fn name_to_smiles_inner(name: &str) -> Option<String> {
    let mut s = normalize(name);
    if s.is_empty() {
        return None;
    }
    // Ureas: "phenylurea", "n,n'-dimethylthiourea"; guanidines, with N″ on the =N.
    for (word, x) in [("selenourea", "[Se]"), ("thiourea", "S"), ("urea", "O"), ("guanidine", "N"), ("guanidinium", "[NH2+]")] {
        let Some(head) = s.strip_suffix(word) else { continue };
        if word.starts_with("guanidin") && head.ends_with(|c: char| c.is_ascii_alphabetic()) && !head.ends_with("yl") {
            continue;
        }
        let prefs = parse_prefixes(head, 0)?;
        if prefs.parent_locs.is_some() {
            return None;
        }
        let (mut a, mut b) = (String::from("N"), String::from("N"));
        let mut imino = String::from(x);
        let (mut ka, mut kb, mut ki) = (0, 0, 0);
        for p in &prefs.list {
            let locs: Vec<&str> = if p.locs.is_empty() { vec!["N"; p.count] } else { p.locs.iter().map(|l| l.as_str()).collect() };
            if locs.len() != p.count {
                return None;
            }
            for l in locs {
                let g = format!("({})", p.smiles);
                match l {
                    "N" => {
                        a.push_str(&g);
                        ka += 1;
                    }
                    "N'" => {
                        b.push_str(&g);
                        kb += 1;
                    }
                    "N''" if word == "guanidine" => {
                        imino.push_str(&g);
                        ki += 1;
                    }
                    _ => return None,
                }
            }
        }
        if ka > 2 || kb > 2 || ki > 1 {
            return None;
        }
        return Some(format!("{}C(={}){}", a, imino, b));
    }
    // Carbamic acid and its esters, read as substituted formates: "tert-butyl
    // (2-hydroxyethyl)carbamate" → "tert-butyl ((2-hydroxyethyl)amino)formate".
    for (carb, form) in [("carbamate", "formate"), ("carbamic acid", "formic acid")] {
        if let Some(head) = s.strip_suffix(carb) {
            let cut = head.rfind(' ').map(|k| k + 1).unwrap_or(0);
            let (before, x) = head.split_at(cut);
            let x = x.strip_prefix("n-").unwrap_or(x);
            let t = if x.is_empty() { format!("{}amino{}", before, form) } else { format!("{}({}amino){}", before, x, form) };
            if let Some(smi) = name_to_smiles(&t) {
                return Some(smi);
            }
        }
    }
    // Metal complexes: "tetraamminecopper(ii)", "bis(η⁵-cyclopentadienyl)iron".
    if s.ends_with(')') || s.contains('η') || s == "ferrocene" {
        if let Some(smi) = crate::complex::read(&s) {
            return Some(smi);
        }
    }
    // Retained names with prefixes: "2-phenylacetic acid", "methyl chloroacetate".
    for (old, new) in [
        ("acetic acid", "ethanoic acid"),
        ("formic acid", "methanoic acid"),
        ("acetate", "ethanoate"),
        ("formate", "methanoate"),
        ("acetamide", "ethanamide"),
        ("acetohydrazide", "ethanehydrazide"),
        ("formohydrazide", "methanehydrazide"),
        ("formamide", "methanamide"),
        ("acetaldehyde", "ethanal"),
        ("formaldehyde", "methanal"),
        ("acetonitrile", "ethanenitrile"),
    ] {
        if let Some(head) = s.strip_suffix(old) {
            s = format!("{}{}", head, new);
            break;
        }
    }
    // Iminium ions: "[amino(ethylsulfanyl)methylidene]azanium", "(…ylidene)dipropylazanium";
    // ylidene groups take two bonds, hydrogen fills the rest of N⁺'s four.
    if let Some(head_text) = s.strip_suffix("azanium").filter(|h| h.contains("ylidene")) {
        let mut c = Cur::new(head_text);
        let mut groups = String::new();
        let mut used = 0;
        while !c.done() {
            c.eat("-");
            if c.done() {
                break;
            }
            let (count, g) = substituent(&mut c, 0)?;
            for _ in 0..count {
                used += if g.starts_with('=') { 2 } else { 1 };
                groups.push('(');
                groups.push_str(&g);
                groups.push(')');
            }
        }
        let h = match 4i32 - used {
            0 => "",
            1 => "H",
            2 => "H2",
            _ => return None,
        };
        if !groups.contains("(=") {
            return None;
        }
        return Some(format!("[N{}+]{}", h, groups));
    }
    // Onium ions and phosphines: every group sits on the central P or N.
    for (end, head, need) in [("phosphonium", "[P+]", 4), ("ammonium", "[N+]", 4), ("sulfanium", "[S+]", 3), ("iodanium", "[I+]", 2), ("phosphanium", "[PH+]", 3), ("phosphine oxide", "P(=O)", 3), ("phosphine sulfide", "P(=S)", 3), ("phosphine selenide", "P(=[Se])", 3), ("arsane oxide", "[As](=O)", 3), ("arsane selenide", "[As](=[Se])", 3), ("arsane sulfide", "[As](=S)", 3), ("phosphane oxide", "P(=O)", 3), ("λ5-phosphanone", "P(=O)", 3), ("λ⁵-phosphanone", "P(=O)", 3), ("l5-phosphanone", "P(=O)", 3), ("phosphine", "P", 3), ("phosphane", "P", 3)] {
        if let Some(head_text) = s.strip_suffix(end) {
            let mut c = Cur::new(head_text);
            let mut out = head.to_string();
            let mut k = 0;
            while !c.done() {
                c.eat("-");
                if c.done() {
                    break;
                }
                let (count, g) = substituent(&mut c, 0)?;
                for _ in 0..count {
                    out.push('(');
                    out.push_str(&g);
                    out.push(')');
                    k += 1;
                }
            }
            if k == need || (need == 3 && k < 3 && head != "P(=O)") {
                return Some(out);
            }
            // A secondary phosphine oxide: "diphenylphosphine oxide" (P–H).
            if head == "P(=O)" && k == 2 {
                return Some(out.replacen("P(=O)", "[PH](=O)", 1));
            }
            return None;
        }
    }
    // Chains: "hexamethyldisilane", "1,1,3,3-tetramethyldisiloxane".
    if let Some(smi) = chain_smiles(&s, false, 0) {
        return Some(smi);
    }
    // Azanium ions with an O on N: "butoxy(methyl)azanium".
    if let Some(head) = s.strip_suffix("azanium") {
        // Also with carbon groups only: "triethylazanium" (P-73.1.1.2).
        if let Some((k, groups)) = groups_on_atom(head, 0).filter(|(k, _)| (1..=4).contains(k)) {
            return Some(format!("{}{}", ["", "[NH3+]", "[NH2+]", "[NH+]", "[N+]"][k], groups));
        }
    }
    // Boranuide anions: "trifluoro(phenyl)boranuide".
    if let Some(head) = s.strip_suffix("boranuide") {
        let (k, groups) = groups_on_atom(head, 0)?;
        return (k == 4).then(|| format!("[B-]{}", groups));
    }
    // Azanide anions: "bis(trifluoromethanesulfonyl)azanide".
    if let Some(head) = s.strip_suffix("azanide") {
        if !head.is_empty() {
            let (k, groups) = groups_on_atom(head, 0)?;
            return match k {
                1 => Some(format!("[NH-]{}", groups)),
                2 => Some(format!("[N-]{}", groups)),
                _ => None,
            };
        }
    }
    // λ⁴-selane, λ⁴-tellane: "dichlorobis(2-chlorocyclopentyl)-λ4-selane".
    for (end, sym, n) in [("-λ4-selane", "Se", 4), ("-λ4-tellane", "Te", 4), ("-λ3-iodane", "I", 3)] {
        if let Some(head) = s.strip_suffix(end) {
            let (k, groups) = groups_on_atom(head, 0)?;
            return (k == n).then(|| format!("[{}]{}", sym, groups));
        }
    }
    // Mononuclear parent hydrides: "tetramethylsilane", "trimethyl(phenyl)silane",
    // "triphenylarsane"; the hydrogens fill the standard bonding number.
    for (end, sym, val) in HYDRIDES {
        // With OH on the atom: "methyl(diphenyl)silanol", "dimethylsilanediol".
        let stem = end.strip_suffix('e').unwrap_or(end);
        for (suffix, oh) in [(end.to_string(), 0), (format!("{}ol", stem), 1), (format!("{}diol", end), 2), (format!("{}triol", end), 3)] {
            if let Some(head_text) = s.strip_suffix(suffix.as_str()) {
                let (k, groups) = if head_text.is_empty() && oh > 0 { (0, String::new()) } else { groups_on_atom(head_text, 0)? };
                if (k == 0 && oh == 0) || k + oh > val {
                    return None;
                }
                return Some(format!("{}{}{}", bracket_atom(sym, val - k - oh), groups, "(O)".repeat(oh)));
            }
        }
    }
    let words: Vec<&str> = s.split(' ').collect();
    // Phosphonic acids: "methylphosphonic acid", "(2-aminoethyl)phosphonic acid".
    if let Some(r) = s.strip_suffix("phosphonic acid").filter(|r| !r.is_empty() && !r.ends_with(' ')) {
        return Some(format!("P(=O)(O)(O){}", substituent_whole(r, 0)?));
    }
    // Phosphoric and phosphonic esters: "triethyl phosphate", "diethyl hydrogen phosphate",
    // "bis(…) phosphate", "diethyl benzylphosphonate".
    let last = words[words.len() - 1];
    let phosphonate = last.strip_suffix("phosphonate").filter(|r| !r.is_empty()).and_then(|r| substituent_whole(r, 0));
    let phosphite = last == "phosphite";
    // H-phosphonates: "propan-2-yl phosphonate", "diethyl phosphonate".
    let h_phos = last == "phosphonate";
    let sulfate = last == "sulfate";
    if words.len() >= 2 && (last == "phosphate" || phosphite || phosphonate.is_some() || h_phos || sulfate) {
        let mut body: Vec<&str> = words[..words.len() - 1].to_vec();
        let h = match body.last() {
            Some(&"hydrogen") => 1,
            Some(&"dihydrogen") => 2,
            _ => 0,
        };
        if h > 0 {
            body.pop();
        }
        let mut groups: Vec<String> = Vec::new();
        for w in body {
            // "diethyl", "bis(diphenylmethyl)"; or one group, "4-acetylphenyl".
            let mut c = Cur::new(w);
            match substituent(&mut c, 0).filter(|_| c.done()) {
                Some((k, g)) => {
                    for _ in 0..k {
                        groups.push(g.clone());
                    }
                }
                None => groups.push(substituent_whole(w, 0)?),
            }
        }
        let slots = if phosphonate.is_some() || h_phos || sulfate { 2 } else { 3 };
        if groups.is_empty() || groups.len() + h > slots {
            return None;
        }
        if phosphite && (groups.len() != 3 || h > 0) {
            return None;
        }
        let mut smi = String::from(if phosphite { "P" } else if h_phos { "O=[PH]" } else if sulfate { "O=S(=O)" } else { "O=P" });
        if let Some(r) = &phosphonate {
            smi.push_str(&format!("({})", r));
        }
        for g in &groups {
            smi.push_str(&format!("(O{})", g));
        }
        // "hydrogen": that many O–H, the other free O are O⁻ ("methyl hydrogen phosphate").
        for k in 0..(slots - groups.len()) {
            smi.push_str(if k < h { "(O)" } else { "([O-])" });
        }
        return Some(smi);
    }
    // Esters: "ethyl propanoate", "methyl 4-hydroxybenzoate".
    if words.len() == 2 && (words[1].ends_with("oate") || words[1].ends_with("carboxylate") || words[1].ends_with("sulfonate")) {
        let r = substituent_whole(words[0], 0)?;
        let (sk, root) = compound(words[1], false, Some(&r), 0)?;
        return Some(sk.smiles(root, 0));
    }
    // Anions named alone: "benzoate", "propanoate", "pyridine-3-carboxylate": the ester's
    // alkyl group is a marker turned into "[O-]".
    if words.len() == 1 && (s.ends_with("oate") || s.ends_with("carboxylate") || s.ends_with("sulfonate") || s.ends_with("ate")) {
        if let Some((sk, root)) = compound(&s, false, Some("~"), 0) {
            return Some(sk.smiles(root, 0).replace("O~", "[O-]"));
        }
    }
    // Alkoxides and phenoxides: "phenolate", "ethanolate" read as the alcohol, its O charged.
    if words.len() == 1 && s.ends_with("olate") {
        let (sk, root) = compound(&s[..s.len() - 3], false, None, 0)?;
        let mut d = formats::parse_smiles(&sk.smiles(root, 0)).ok()?;
        // The O–H of an alcohol or phenol, not of an acid group.
        let acid_c = |c: usize| d.bonds.iter().any(|b| (b.a == c || b.b == c) && b.order == 2 && d.atoms[b.other(c)].el == 8);
        // "…thiolate": the S–H of a thiol ("(dimethylamino)(sulfanylidene)methanethiolate").
        let x = if s.ends_with("thiolate") { 16 } else { 8 };
        let os: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].el == x && d.implicit_h(i) == 1 && d.neighbors(i).len() == 1 && d.atoms[d.neighbors(i)[0]].el == 6 && (x == 16 || !acid_c(d.neighbors(i)[0]))).collect();
        let [o] = os[..] else { return None };
        d.atoms[o].charge = -1;
        return Some(formats::write_smiles(&d));
    }
    let (sk, root) = compound(&s, false, None, 0)?;
    Some(sk.smiles(root, 0))
}

/// An amine N written as a protonated one: "N(C)C" → "[NH+](C)C", "N" → "[NH3+]". The N's own
/// groups are the branches right after it and the chain that goes on.
fn charged_n(g: &str) -> String {
    let Some((k, rest)) = n_groups(g) else { return g.to_string() };
    let head = match k {
        0 => "[NH3+]",
        1 => "[NH2+]",
        2 => "[NH+]",
        _ => "[N+]",
    };
    format!("{}{}", head, rest)
}

/// The number of groups on the N that starts `g` ("N(C)C" → 2), and the text after the N.
fn n_groups(g: &str) -> Option<(usize, &str)> {
    let rest = g.strip_prefix('N')?;
    let mut level = 0;
    let mut k = 0;
    let mut goes_on = false;
    for c in rest.chars() {
        match c {
            '(' => {
                if level == 0 && !goes_on {
                    k += 1;
                }
                level += 1;
            }
            ')' => level -= 1,
            _ if level == 0 => goes_on = true,
            _ => {}
        }
    }
    if goes_on {
        k += 1;
    }
    Some((k, rest))
}

/// A chain of Si, Ge, Sn, Pb, As, Sb or Bi atoms, joined directly or by O, S, Se or Te, read
/// as a parent ("hexamethyldisilane", "1,1,3,3-tetramethyldisiloxane") or, with `yl`, as a
/// group bound at atom 1 ("pentamethyldisilanyl", "trisilan-1-yl").
fn chain_smiles(s: &str, yl: bool, depth: usize) -> Option<String> {
    const ELS: [(&str, &str, &str, usize); 7] = [
        ("Si", "silane", "sila", 4),
        ("Ge", "germane", "germa", 4),
        ("Sn", "stannane", "stanna", 4),
        ("Pb", "plumbane", "plumba", 4),
        ("As", "arsane", "arsa", 3),
        ("Sb", "stibane", "stiba", 3),
        ("Bi", "bismuthane", "bisma", 3),
    ];
    const LINKS: [(&str, &str); 4] = [("oxane", "O"), ("thiane", "S"), ("selenane", "[Se]"), ("tellurane", "[Te]")];
    // The longest parent name the text ends with: (head, symbol, bonding number, centres, link).
    let mut best: Option<(&str, &str, usize, usize, Option<&str>)> = None;
    for k in 2..MANY.len() {
        for (sym, word, a, val) in ELS {
            let mut forms: Vec<(String, Option<&str>)> = vec![(format!("{}{}", MANY[k], word), None)];
            for (x, xs) in LINKS {
                let a = if x.starts_with('o') { &a[..a.len() - 1] } else { a };
                forms.push((format!("{}{}{}", MANY[k], a, x), Some(xs)));
            }
            for (f, link) in forms {
                let f = f.strip_suffix('e').unwrap_or(&f).to_string();
                let head = if yl {
                    s.strip_suffix(&format!("{}-1-yl", f)).or_else(|| if k == 2 { s.strip_suffix(&format!("{}yl", f)) } else { None })
                } else {
                    s.strip_suffix(&format!("{}e", f))
                };
                if let Some(head) = head {
                    if best.as_ref().is_none_or(|b| head.len() < b.0.len()) {
                        best = Some((head, sym, val, k, link));
                    }
                }
            }
        }
    }
    let (head, sym, val, k, link) = best?;
    // Positions 1…n; with a link, the odd ones are the centres.
    let n = if link.is_some() { 2 * k - 1 } else { k };
    let centre = |p: usize| link.is_none() || p % 2 == 1;
    let chain_bonds = |p: usize| (if p > 1 { 1 } else { 0 }) + (if p < n { 1 } else { 0 }) + (if yl && p == 1 { 1 } else { 0 });
    let sites: usize = (1..=n).filter(|&p| centre(p)).map(|p| val - chain_bonds(p)).sum();
    let mut groups: Vec<Vec<String>> = vec![Vec::new(); n + 1];
    let prefs = parse_prefixes(head, depth + 1)?;
    if prefs.parent_locs.is_some() {
        return None;
    }
    for p in &prefs.list {
        if p.locs.is_empty() {
            if prefs.list.len() == 1 && p.count == sites {
                // "hexamethyl": every hydrogen replaced.
                for q in (1..=n).filter(|&q| centre(q)) {
                    for _ in 0..val - chain_bonds(q) {
                        groups[q].push(p.smiles.clone());
                    }
                }
            } else if prefs.list.len() == 1 && p.count == 1 && k == 2 && !yl {
                groups[1].push(p.smiles.clone());
            } else {
                return None;
            }
            continue;
        }
        if p.locs.len() != p.count {
            return None;
        }
        for l in &p.locs {
            let q: usize = l.parse().ok()?;
            if q == 0 || q > n || !centre(q) {
                return None;
            }
            groups[q].push(p.smiles.clone());
        }
    }
    let mut out = String::new();
    for q in 1..=n {
        if centre(q) {
            let h = (val - chain_bonds(q)).checked_sub(groups[q].len())?;
            out.push_str(&bracket_atom(sym, h));
            for g in &groups[q] {
                out.push('(');
                out.push_str(g);
                out.push(')');
            }
        } else {
            out.push_str(link?);
        }
    }
    Some(out)
}

/// Mononuclear parent hydrides read from names: (ending, symbol, standard bonding number).
const HYDRIDES: [(&str, &str, usize); 7] = [
    ("silane", "Si", 4),
    ("germane", "Ge", 4),
    ("stannane", "Sn", 4),
    ("plumbane", "Pb", 4),
    ("arsane", "As", 3),
    ("stibane", "Sb", 3),
    ("bismuthane", "Bi", 3),
];

/// Their substituent prefixes, and the selenium and tellurium ones: (ending, symbol, bonding
/// number).
const HYDRIDE_GROUPS: [(&str, &str, usize); 10] = [
    ("boranyl", "B", 3),
    ("silyl", "Si", 4),
    ("germyl", "Ge", 4),
    ("stannyl", "Sn", 4),
    ("plumbyl", "Pb", 4),
    ("arsanyl", "As", 3),
    ("stibanyl", "Sb", 3),
    ("bismuthanyl", "Bi", 3),
    ("selanyl", "Se", 2),
    ("tellanyl", "Te", 2),
];

/// "[SiH3]", "[Se]": an atom outside the SMILES organic subset with `h` hydrogens.
fn bracket_atom(sym: &str, h: usize) -> String {
    match h {
        0 => format!("[{}]", sym),
        1 => format!("[{}H]", sym),
        _ => format!("[{}H{}]", sym, h),
    }
}

/// The groups named in `text` ("trimethyl(phenyl)"), each as a SMILES branch: (how many,
/// "(C)(C)(C)(c1ccccc1)").
fn groups_on_atom(text: &str, depth: usize) -> Option<(usize, String)> {
    let mut c = Cur::new(text);
    let mut out = String::new();
    let mut k = 0;
    while !c.done() {
        c.eat("-");
        if c.done() {
            break;
        }
        let (count, g) = substituent(&mut c, depth)?;
        for _ in 0..count {
            out.push('(');
            out.push_str(&g);
            out.push(')');
            k += 1;
        }
    }
    Some((k, out))
}

/// The structure for a systematic name, checked for impossible valences.
pub fn name_to_structure(name: &str) -> Option<Doc> {
    // "… N-oxide": the amine with an O⁻ on its one tertiary N.
    if let Some(base) = name.strip_suffix(" N-oxide").or_else(|| name.strip_suffix(" n-oxide")) {
        let mut d = name_to_structure(base)?;
        let [n] = tertiary_amines(&d)[..] else { return None };
        d.atoms[n].charge = 1;
        let p = d.atoms[n].pos;
        let mut oxygen = crate::doc::Atom::new(p + egui::vec2(0.0, 1.0), 8);
        oxygen.charge = -1;
        d.atoms.push(oxygen);
        let o = d.atoms.len() - 1;
        d.bonds.push(crate::doc::Bond { a: n, b: o, order: 1, stereo: Default::default(), dbl: Default::default(), color: None, extra: None });
        return Some(d);
    }
    let smi = name_to_smiles(name)?;
    let d = formats::parse_smiles(&smi).ok()?;
    // Atoms bonded to a metal carry one bond more than their valence allows (a donor N has
    // four), as does the O of a carbonyl ligand drawn M–C≡O: they aren't checked.
    let metal = |j: usize| crate::complex::is_metal(d.atoms[j].el);
    let near_metal = |i: usize| metal(i) || d.neighbors(i).iter().any(|&j| metal(j) || d.neighbors(j).iter().any(|&k| metal(k)));
    if d.atoms.is_empty() || (0..d.atoms.len()).any(|i| d.valence_error(i) && !near_metal(i)) {
        return None;
    }
    Some(d)
}

/// A whole word naming a group (the alkyl part of an ester): "ethyl", "tert-butyl", "benzyl".
fn substituent_whole(word: &str, depth: usize) -> Option<String> {
    let mut c = Cur::new(word);
    if let Some((1, smi)) = substituent(&mut c, depth) {
        if c.done() {
            return Some(smi);
        }
    }
    // A complex alkyl group without parentheses: "2-methylpropyl".
    let (sk, root) = compound(word, true, None, depth + 1)?;
    Some(sk.smiles(root, depth + 1))
}

/// Retained parents with a benzene ring: (name, group on atom 1; "*" = the ester's alkyl).
const BENZENE_PARENTS: &[(&str, &str)] = &[
    ("benzene", ""),
    ("phenol", "O"),
    ("aniline", "N"),
    ("anilinium", "N+"),
    ("benzenamine", "N"),
    ("toluene", "C"),
    ("benzoic acid", "C(=O)O"),
    ("benzaldehyde", "C=O"),
    ("anisole", "OC"),
    ("benzonitrile", "C#N"),
    ("benzamide", "C(N)=O"),
    ("benzohydrazide", "C(=O)NN"),
    ("benzenecarbothioamide", "C(N)=S"),
    ("benzenecarboximidamide", "C(N)=N"),
    ("benzenesulfonamide", "S(N)(=O)=O"),
    ("benzenesulfinamide", "S(N)=O"),
    ("benzenesulfonic acid", "S(=O)(=O)O"),
    ("benzenesulfonate", "S(=O)(=O)O*"),
    ("acetophenone", "C(C)=O"),
    ("styrene", "C=C"),
    ("benzenethiol", "S"),
    ("thiophenol", "S"),
    ("benzeneselenol", "[SeH]"),
    ("benzenetellurol", "[TeH]"),
    ("benzoate", "C(=O)O*"),
];

/// Group texts for benzene suffixes ("benzene-1,2-diol").
const RING_SUFFIXES: &[(&str, &str)] = &[
    ("carboxylic acid", "C(=O)O"),
    ("carbaldehyde", "C=O"),
    ("carbonitrile", "C#N"),
    ("carboxamide", "C(N)=O"),
    ("carbohydrazide", "C(=O)NN"),
    ("carbothioamide", "C(N)=S"),
    ("carboximidamide", "C(N)=N"),
    ("sulfonamide", "S(N)(=O)=O"),
    ("sulfinamide", "S(N)=O"),
    ("sulfonic acid", "S(=O)(=O)O"),
    ("sulfonate", "S(=O)(=O)O*"),
    ("carboxylate", "C(=O)O*"),
    ("amine", "N"),
    ("thiol", "S"),
    ("selenol", "[SeH]"),
    ("tellurol", "[TeH]"),
    ("ol", "O"),
];

/// A ring-closure number in SMILES: "%12", or "%(123)" past 99.
fn ring_num(n: usize) -> String {
    if n < 100 { format!("%{}", n) } else { format!("%({})", n) }
}

/// Parse a whole compound name (or, with `yl`, a group name such as "2-methylpropyl").
/// Returns the skeleton and the atom the group hangs from (or 0).
fn compound(s: &str, yl: bool, ester: Option<&str>, depth: usize) -> Option<(Built, usize)> {
    if depth > 40 {
        return None;
    }
    if let Some((sk, r)) = benzene_compound(s, yl, ester, depth) {
        return Some((Built::S(sk), r));
    }
    if let Some((g, r)) = template_compound(s, yl, ester, depth) {
        return Some((Built::G(g), r));
    }
    chain_compound(s, yl, ester, depth).map(|(sk, r)| (Built::S(sk), r))
}

/// A parsed parent: a chain, ring or benzene (`Skel`) or a named ring system (`GSkel`).
enum Built {
    S(Skel),
    G(GSkel),
}

impl Built {
    fn smiles(&self, root: usize, depth: usize) -> String {
        match self {
            Built::S(s) => s.smiles(root, depth),
            Built::G(g) => g.smiles(root, depth),
        }
    }
}

/// Chains and carbocycles ("2-methylbutan-2-ol", "cyclohex-2-en-1-one").
fn chain_compound(s: &str, yl: bool, ester: Option<&str>, depth: usize) -> Option<(Skel, usize)> {
    // Chains and carbocycles: try each place a stem could start, rightmost first.
    let mut starts: Vec<(usize, usize)> = Vec::new();
    for i in 0..s.len() {
        if !s.is_char_boundary(i) {
            continue;
        }
        let r = &s[i..];
        for (k, st) in STEMS.iter().enumerate().skip(1) {
            if r.starts_with(st) {
                starts.push((i, k));
            }
        }
    }
    // Rightmost start first; at one place, the longest stem first.
    starts.sort_by(|a, b| b.0.cmp(&a.0).then(STEMS[b.1].len().cmp(&STEMS[a.1].len())));
    for &(i, k) in &starts {
        let stem_end = i + STEMS[k].len();
        let (ring, pre_end) = if s[..i].ends_with("cyclo") { (true, i - 5) } else { (false, i) };
        let prefix = &s[..pre_end];
        let tail = &s[stem_end..];
        let Some(t) = parse_tail(tail, ring, yl) else { continue };
        let Some(prefs) = parse_prefixes(prefix, depth) else { continue };
        if let Some(r) = build(k, ring, &t, &prefs, ester) {
            return Some(r);
        }
    }
    None
}

/// What follows the stem: double/triple bonds and the suffix.
struct Tail {
    unsat: Vec<(usize, u8)>,
    suffix: Option<(Suf, Vec<usize>, usize)>,
}

fn parse_tail(t: &str, ring: bool, yl: bool) -> Option<Tail> {
    let mut c = Cur::new(t);
    let mut unsat = Vec::new();
    let mut segs = 0;
    loop {
        let save = c.i;
        if c.starts("a-") {
            c.i += 1;
        }
        let locs = c.dash_locs();
        let m = c.mult();
        let kind = if c.eat("an") {
            1
        } else if c.eat("en") {
            2
        } else if c.eat("yn") {
            3
        } else {
            c.i = save;
            break;
        };
        if kind == 1 {
            if segs > 0 || locs.is_some() || m > 1 {
                c.i = save;
                break;
            }
            // "-an-" (saturated) is never followed by double or triple bonds: what comes next
            // is the suffix ("pentanenitrile", not a double bond in "-enitrile").
            segs += 1;
            break;
        } else {
            // Only the first double/triple bond part may leave out its locants ("propene");
            // a later "en" without locants is the start of the suffix ("prop-2-enenitrile").
            if segs > 0 && locs.is_none() {
                c.i = save;
                break;
            }
            let ls = locs.unwrap_or_else(|| (1..=m).collect());
            if ls.len() != m {
                return None;
            }
            for l in ls {
                unsat.push((l, kind));
            }
        }
        segs += 1;
    }
    if segs == 0 {
        // Plain alkyl groups: "methyl", "cyclohexyl".
        if yl && c.rest() == "yl" {
            return Some(Tail { unsat, suffix: Some((Suf::Yl, vec![1], 1)) });
        }
        return None;
    }
    let after = c.i;
    for with_e in [false, true] {
        c.i = after;
        if with_e && !c.eat("e") {
            continue;
        }
        if c.done() {
            if with_e && !yl {
                return Some(Tail { unsat: unsat.clone(), suffix: None });
            }
            continue;
        }
        let locs = c.dash_locs();
        let m = c.mult();
        let words: &[(&str, Suf)] = &[
            ("carboxylic acid", Suf::CarboxylicAcid),
            ("carbaldehyde", Suf::Carbaldehyde),
            ("carbonitrile", Suf::Carbonitrile),
            ("carboxamide", Suf::Carboxamide),
            ("carbohydrazide", Suf::Carbohydrazide),
            ("hydrazide", Suf::Hydrazide),
            ("carbothioamide", Suf::Carbothioamide),
            ("thioamide", Suf::Thioamide),
            ("carboximidamide", Suf::Carboximidamide),
            ("imidamide", Suf::Imidamide),
            ("sulfonamide", Suf::Sulfonamide),
            ("sulfinamide", Suf::Sulfinamide),
            ("sulfonic acid", Suf::SulfonicAcid),
            ("sulfonate", Suf::Sulfonate),
            ("thione", Suf::Thione),
            ("carboxylate", Suf::Carboxylate),
            ("oic acid", Suf::Acid),
            ("oate", Suf::Oate),
            ("aminium", Suf::Aminium),
            ("amine", Suf::Amine),
            ("amide", Suf::Amide),
            ("nitrile", Suf::Nitrile),
            ("thiol", Suf::Thiol),
            ("selenol", Suf::Selenol),
            ("tellurol", Suf::Tellurol),
            ("one", Suf::One),
            ("ol", Suf::Ol),
            ("al", Suf::Al),
            ("oyl", Suf::Oyl),
            ("yl", Suf::Yl),
        ];
        for (w, k) in words {
            if c.rest() == *w {
                if matches!(k, Suf::Yl | Suf::Oyl) != yl {
                    break;
                }
                let exo = matches!(k, Suf::CarboxylicAcid | Suf::Carbaldehyde | Suf::Carbonitrile | Suf::Carboxamide | Suf::Carboxylate | Suf::Carbohydrazide | Suf::Carbothioamide | Suf::Carboximidamide);
                if exo && !ring {
                    break;
                }
                let ls = locs.clone().unwrap_or_default();
                if !ls.is_empty() && ls.len() != m {
                    return None;
                }
                return Some(Tail { unsat: unsat.clone(), suffix: Some((*k, ls, m)) });
            }
        }
    }
    None
}

/// The number after an "N" locant, written as superscript or plain digits ("¹", "4"), followed
/// by "," or "-": (number, bytes read). (0, 0) when there is none.
fn n_number(r: &str) -> (usize, usize) {
    let mut v = 0;
    let mut len = 0;
    for c in r.chars() {
        let d = "⁰¹²³⁴⁵⁶⁷⁸⁹".chars().position(|x| x == c).or_else(|| c.to_digit(10).map(|d| d as usize));
        match d {
            Some(d) => {
                v = v * 10 + d;
                len += c.len_utf8();
            }
            None => break,
        }
    }
    if len == 0 || !matches!(r[len..].chars().next(), Some(',') | Some('-')) {
        return (0, 0);
    }
    (v, len)
}

/// A locant on a nitrogen: "N", or "N1", "N4" (as read from "N¹", "N⁴").
fn on_n(l: &str) -> bool {
    l.strip_prefix('N').is_some_and(|r| r == "'" || r.chars().all(|c| c.is_ascii_digit()))
}

/// The nitrogens of a hydrazide with their "N-" and "N′-" groups: "N(C)N=Cc1ccccc1".
fn hyd_group(n_prefs: &[Pref]) -> Option<String> {
    let mut out = String::new();
    for (at, cap) in [("N", 1), ("N'", 2)] {
        out.push('N');
        let mut k = 0;
        for p in n_prefs {
            let times = if p.locs.len() == 1 { if p.locs[0] == at { p.count } else { 0 } } else { p.locs.iter().filter(|l| *l == at).count() };
            for _ in 0..times {
                out.push_str(&format!("({})", p.smiles));
                k += if p.smiles.starts_with('=') { 2 } else { 1 };
            }
        }
        if k > cap {
            return None;
        }
    }
    Some(out)
}

/// One prefix: where it goes (empty = not given), how many, and its SMILES.
#[derive(Clone)]
struct Pref {
    locs: Vec<String>,
    count: usize,
    smiles: String,
}

struct Prefixes {
    list: Vec<Pref>,
    /// Locants written just before the parent ("2-butanol", "1,3-butadiene").
    parent_locs: Option<Vec<usize>>,
}

fn parse_prefixes(s: &str, depth: usize) -> Option<Prefixes> {
    let mut c = Cur::new(s);
    let mut list = Vec::new();
    let mut parent_locs = None;
    while !c.done() {
        c.eat("-");
        if c.done() {
            break;
        }
        let save = c.i;
        let mut locs = Vec::new();
        if let Some(l) = c.locant_list() {
            if c.eat("-") {
                locs = l;
            } else {
                c.i = save;
            }
        } else {
            for (p, l) in [("o-", "o"), ("m-", "m"), ("p-", "p")] {
                if c.starts(p) && c.rest().len() > 2 {
                    c.i += 2;
                    locs = vec![l.to_string()];
                    break;
                }
            }
        }
        if c.done() {
            parent_locs = Some(locs.iter().filter_map(|l| l.trim_end_matches('\'').parse().ok()).collect());
            break;
        }
        let (count, smiles) = substituent(&mut c, depth)?;
        // "N,2-dimethyl": one group on the nitrogen, one on carbon 2.
        let (nl, cl): (Vec<String>, Vec<String>) = locs.iter().cloned().partition(|l| on_n(l));
        if !nl.is_empty() && !cl.is_empty() && locs.len() == count {
            list.push(Pref { count: nl.len(), locs: nl, smiles: smiles.clone() });
            list.push(Pref { count: cl.len(), locs: cl, smiles });
        } else {
            list.push(Pref { locs, count, smiles });
        }
    }
    Some(Prefixes { list, parent_locs })
}

/// Named groups and their SMILES (the first atom is the one attached).
const GROUPS: &[(&str, &str)] = &[
    ("fluoro", "F"),
    ("chloro", "Cl"),
    ("bromo", "Br"),
    ("iodo", "I"),
    ("hydroxy", "O"),
    ("oxo", "=O"),
    ("oxido", "[O-]"),
    ("amino", "N"),
    ("azaniumyl", "[NH3+]"),
    ("imino", "=N"),
    ("nitro", "[N+](=O)[O-]"),
    ("nitrooxy", "O[N+](=O)[O-]"),
    ("phosphono", "P(=O)(O)O"),
    ("phosphonato", "P(=O)([O-])[O-]"),
    ("hydroperoxy", "OO"),
    ("nitroimino", "=N[N+](=O)[O-]"),
    ("isocyano", "[N+]#[C-]"),
    ("isoselenocyanato", "N=C=[Se]"),
    ("diazo", "=[N+]=[N-]"),
    ("nitroso", "N=O"),
    ("azido", "N=[N+]=[N-]"),
    ("cyano", "C#N"),
    ("carboxy", "C(=O)O"),
    ("formyl", "C=O"),
    ("acetyl", "C(C)=O"),
    ("benzoyl", "C(=O)c1ccccc1"),
    ("carbamoyl", "C(N)=O"),
    ("carbamothioyl", "C(N)=S"),
    ("carbamimidoyl", "C(N)=N"),
    ("carbamimidamido", "NC(N)=N"),
    ("sulfanyl", "S"),
    ("mercapto", "S"),
    ("silyl", "[SiH3]"),
    ("germyl", "[GeH3]"),
    ("stannyl", "[SnH3]"),
    ("plumbyl", "[PbH3]"),
    ("arsanyl", "[AsH2]"),
    ("stibanyl", "[SbH2]"),
    ("bismuthanyl", "[BiH2]"),
    ("selanyl", "[SeH]"),
    ("tellanyl", "[TeH]"),
    ("disulfanyl", "SS"),
    ("diselanyl", "[Se][SeH]"),
    ("ditellanyl", "[Te][TeH]"),
    ("disilanyl", "[SiH2][SiH3]"),
    ("digermanyl", "[GeH2][GeH3]"),
    ("distannanyl", "[SnH2][SnH3]"),
    ("diplumbanyl", "[PbH2][PbH3]"),
    ("disiloxanyl", "[SiH2]O[SiH3]"),
    ("digermoxanyl", "[GeH2]O[GeH3]"),
    ("distannoxanyl", "[SnH2]O[SnH3]"),
    ("diplumboxanyl", "[PbH2]O[PbH3]"),
    ("sulfo", "S(=O)(=O)O"),
    ("sulfonato", "S(=O)(=O)[O-]"),
    ("sulfamoyl", "S(N)(=O)=O"),
    ("hydrazinyl", "NN"),
    ("methoxy", "OC"),
    ("ethoxy", "OCC"),
    ("propoxy", "OCCC"),
    ("isopropoxy", "OC(C)C"),
    ("butoxy", "OCCCC"),
    ("tert-butoxy", "OC(C)(C)C"),
    ("phenoxy", "Oc1ccccc1"),
    ("benzyloxy", "OCc1ccccc1"),
    ("acetoxy", "OC(C)=O"),
    ("acetyloxy", "OC(C)=O"),
    ("benzoyloxy", "OC(=O)c1ccccc1"),
    ("acetamido", "NC(C)=O"),
    ("acetylamino", "NC(C)=O"),
    ("methylamino", "NC"),
    ("dimethylamino", "N(C)C"),
    ("ethylamino", "NCC"),
    ("diethylamino", "N(CC)CC"),
    ("methylsulfanyl", "SC"),
    ("methylsulfonyl", "S(C)(=O)=O"),
    ("trifluoromethyl", "C(F)(F)F"),
    ("trichloromethyl", "C(Cl)(Cl)Cl"),
    ("methoxycarbonyl", "C(=O)OC"),
    ("ethoxycarbonyl", "C(=O)OCC"),
    ("isopropyl", "C(C)C"),
    ("isobutyl", "CC(C)C"),
    ("sec-butyl", "C(C)CC"),
    ("tert-butyl", "C(C)(C)C"),
    ("t-butyl", "C(C)(C)C"),
    ("neopentyl", "CC(C)(C)C"),
    ("isopentyl", "CCC(C)C"),
    ("vinyl", "C=C"),
    ("ethenyl", "C=C"),
    ("allyl", "CC=C"),
    ("ethynyl", "C#C"),
    ("propargyl", "CC#C"),
    ("phenyl", "c1ccccc1"),
    ("benzyl", "Cc1ccccc1"),
    ("phenethyl", "CCc1ccccc1"),
    ("benzylidene", "=Cc1ccccc1"),
    ("sulfanylidene", "=S"),
    ("selanylidene", "=[Se]"),
    ("silylidene", "=[SiH2]"),
    ("sulfinylamino", "N=S=O"),
    ("seleninylamino", "N=[Se]=O"),
    ("pentafluoro-λ6-sulfanyl", "S(F)(F)(F)(F)F"),
    ("isothiocyanato", "N=C=S"),
    ("isocyanato", "N=C=O"),
    ("sulfino", "S(=O)O"),
    ("thioxo", "=S"),
    ("hydrazinylidene", "=NN"),
    ("isopropylidene", "=C(C)C"),
];

/// One prefix group at the cursor, with its multiplier: (count, SMILES).
fn substituent(c: &mut Cur, depth: usize) -> Option<(usize, String)> {
    let save = c.i;
    if let Some(r) = one_group(c, depth) {
        return Some((1, r));
    }
    c.i = save;
    // A multiplied group in parentheses: "(diphenyl)" in "(4-methoxyphenyl)(diphenyl)methyl".
    if c.starts("(") {
        let r = c.rest();
        if let Some(end) = r.find(')') {
            let inner = &r[1..end];
            if !inner.contains('(') {
                for (k, m) in MULT.iter().enumerate().skip(2).rev() {
                    if let Some(g) = inner.strip_prefix(m).and_then(|x| group_word(x, depth + 1).or_else(|| {
                        let mut cc = Cur::new(x);
                        one_group(&mut cc, depth + 1).filter(|_| cc.done())
                    })) {
                        c.i += end + 1;
                        return Some((k, g));
                    }
                }
            }
        }
    }
    for (k, m) in MULT_COMPLEX.iter().enumerate().rev() {
        if k >= 2 && c.starts(m) && c.rest()[m.len()..].starts_with('(') {
            c.i += m.len();
            let g = one_group(c, depth)?;
            return Some((k, g));
        }
    }
    for (k, m) in MULT.iter().enumerate().rev() {
        if k >= 2 && c.eat(m) {
            // "di-tert-butyl".
            if c.starts("-tert-") || c.starts("-sec-") {
                c.eat("-");
            }
            if let Some(g) = one_group(c, depth) {
                return Some((k, g));
            }
            c.i = save;
        }
    }
    None
}

/// A single group name (no multiplier), with "-oxy", "-amino", "-sulfanyl" endings.
fn one_group(c: &mut Cur, depth: usize) -> Option<String> {
    let start = c.i;
    c.eat("n-");
    let base = if c.starts("(") {
        // A group in parentheses: "(2-methylpropyl)", "(4-chlorophenyl)", "(dimethylamino)".
        let r = c.rest();
        let mut level = 0;
        let mut end = None;
        for (k, ch) in r.char_indices() {
            match ch {
                '(' => level += 1,
                ')' => {
                    level -= 1;
                    if level == 0 {
                        end = Some(k);
                        break;
                    }
                }
                _ => {}
            }
        }
        let end = end?;
        let inner = &r[1..end];
        c.i += end + 1;
        group_word(inner, depth)?
    } else {
        // The longest known name, or a plain alkyl / cycloalkyl group.
        let r = c.rest();
        let mut best: Option<(usize, String)> = None;
        for (n, smi) in GROUPS {
            // Not the "disulfanyl" of "disulfanylidene" (= two sulfanylidene).
            if r.starts_with(n) && !r[n.len()..].starts_with("idene") && best.as_ref().is_none_or(|b| n.len() > b.0) {
                best = Some((n.len(), smi.to_string()));
            }
        }
        let cyc = r.starts_with("cyclo");
        let rr = if cyc { &r[5..] } else { r };
        for (k, st) in STEMS.iter().enumerate().skip(1) {
            // Acyl groups: "propanoyl", "butanoyl", "cyclohexanecarbonyl" aside.
            let acyl = format!("{}anoyl", st);
            if !cyc && k >= 3 && rr.starts_with(&acyl) && best.as_ref().is_none_or(|b| acyl.len() > b.0) {
                best = Some((acyl.len(), format!("C(=O){}", "C".repeat(k - 1))));
            }
            // "methyl", and joined by a double bond "methylidene", "cyclohexylidene".
            for (end, head) in [("yl", ""), ("ylidene", "=")] {
                let word = format!("{}{}", st, end);
                if rr.starts_with(&word) {
                    let len = word.len() + if cyc { 5 } else { 0 };
                    if best.as_ref().is_none_or(|b| len > b.0) && !(cyc && k < 3) {
                        let sk = if cyc { Skel::cyclo(k) } else { Skel::chain(k) };
                        best = Some((len, format!("{}{}", head, sk.smiles(0, depth + 1))));
                    }
                }
            }
        }
        let Some((len, smi)) = best else {
            c.i = start;
            return None;
        };
        c.i += len;
        smi
    };
    // Endings that turn a carbon group into an ether, amine or sulfide group.
    if c.eat("oxycarbonyl") {
        return Some(format!("C(=O)O{}", base));
    }
    if c.eat("oxy") {
        return Some(format!("O{}", base));
    }
    if c.eat("amino") {
        return Some(format!("N{}", base));
    }
    if c.eat("imino") {
        return Some(format!("=N{}", base));
    }
    // Chains of like chalcogens: "methyldisulfanyl", "(propan-2-yl)diselanyl".
    for (word, atom) in [("sulfanyl", "S"), ("selanyl", "[Se]"), ("tellanyl", "[Te]")] {
        for k in (2..=4).rev() {
            if c.eat(&format!("{}{}", MULT[k], word)) {
                return Some(format!("{}{}", atom.repeat(k), base));
            }
        }
    }
    // "(methylthio)" in older names; not the "thio" of "methylthiomorpholine".
    let thio_ends = c.starts("thio") && matches!(c.rest()[4..].chars().next(), None | Some(')') | Some('-') | Some(','));
    if c.eat("sulfanyl") || (thio_ends && c.eat("thio")) {
        return Some(format!("S{}", base));
    }
    if c.eat("selanyl") {
        return Some(format!("[Se]{}", base));
    }
    if c.eat("tellanyl") {
        return Some(format!("[Te]{}", base));
    }
    if c.eat("sulfinyl") {
        return Some(format!("S(=O){}", base));
    }
    if c.eat("sulfonyl") {
        return Some(format!("S(=O)(=O){}", base));
    }
    for (word, head) in ACYL_WORDS {
        if c.eat(word) {
            return Some(format!("{}{}", head, base));
        }
    }
    Some(base)
}

/// Acid-derived prefixes of S, Se and Te with their SMILES heads.
const ACYL_WORDS: [(&str, &str); 8] = [
    ("sulfonimidoyl", "S(=O)(=N)"),
    ("sulfinimidoyl", "S(=N)"),
    ("sulfinyl", "S(=O)"),
    ("sulfonyl", "S(=O)(=O)"),
    ("seleninyl", "[Se](=O)"),
    ("selenonyl", "[Se](=O)(=O)"),
    ("tellurinyl", "[Te](=O)"),
    ("telluronyl", "[Te](=O)(=O)"),
];

/// "methanesulfinyl", "propane-2-sulfonyl", "4-methylbenzene-1-sulfonyl", "benzeneseleninyl":
/// the group R is read from the name of its parent hydride (P-65.3.2.3).
fn acyl_group(w: &str, depth: usize) -> Option<String> {
    let (word, head) = ACYL_WORDS.iter().find(|a| w.ends_with(a.0))?;
    let parent = &w[..w.len() - word.len()];
    let yl = if let Some(p) = parent.strip_suffix('-') {
        // "propane-2-" → "propan-2-yl"; "4-methylbenzene-1-" → "4-methylphenyl";
        // "2-methylpropane-1-" → "2-methylpropyl".
        let cut = p.rfind('-')?;
        let (stem, loc) = (&p[..cut], &p[cut + 1..]);
        if let Some(pre) = stem.strip_suffix("benzene").filter(|_| loc == "1") {
            format!("{}phenyl", pre)
        } else if let Some(pre) = stem.strip_suffix("ane").filter(|_| loc == "1" && STEMS.iter().skip(1).any(|st| stem.ends_with(&format!("{}ane", st)))) {
            format!("{}yl", pre)
        } else {
            format!("{}-{}-yl", stem.strip_suffix('e').unwrap_or(stem), loc)
        }
    } else if let Some(pre) = parent.strip_suffix("benzene") {
        format!("{}phenyl", pre)
    } else {
        format!("{}yl", parent.strip_suffix("ane")?)
    };
    if yl == "yl" || yl.starts_with('-') {
        return None;
    }
    let g = group_word(&yl, depth + 1).or_else(|| {
        let mut c = Cur::new(&yl);
        let (1, g) = substituent(&mut c, depth + 1)? else { return None };
        c.done().then_some(g)
    })?;
    Some(format!("{}{}", head, g))
}

/// Without a leading stereodescriptor: "(s)-1-hydroxyethyl" → "1-hydroxyethyl".
fn strip_stereo(w: &str) -> &str {
    if let Some(rest) = w.strip_prefix('(') {
        if let Some(end) = rest.find(")-") {
            let inner = &rest[..end];
            let stereo = !inner.is_empty()
                && inner.split(',').all(|t| {
                    // "s", "2r", "3ae" (a lettered locant), "4e", "7'r", "8'ar".
                    stereo_token(t.trim())
                });
            if stereo {
                return &rest[end + 2..];
            }
        }
    }
    w
}

/// The text inside parentheses: a group name ("dimethylamino") or a group with its own
/// prefixes ("2-methylpropyl", "4-chlorophenyl", "propan-2-yl", "2-chloroethoxy").
fn group_word(w: &str, depth: usize) -> Option<String> {
    // The group's own stereodescriptors ("(s)-1-hydroxyethyl") don't change its atoms.
    let w = strip_stereo(w);
    // "N-(trifluoroacetyl)methanesulfonimidoyl": a group on the sulfonimidoyl N.
    if let Some(rest) = w.strip_prefix("n-").filter(|r| r.ends_with("sulfonimidoyl") || r.ends_with("sulfinimidoyl")) {
        for (k, _) in rest.char_indices().skip(1) {
            let (g, acyl) = rest.split_at(k);
            let (Some(x), Some(a)) = (substituent_whole(g, depth + 1), acyl_group(acyl, depth + 1)) else { continue };
            if let Some(t) = a.strip_prefix("S(=O)(=N)") {
                return Some(format!("S(=O)(=N{}){}", x, t));
            }
            if let Some(t) = a.strip_prefix("S(=N)") {
                return Some(format!("S(=N{}){}", x, t));
            }
        }
    }
    // "dimethyl(oxo)-λ6-sulfanylidene": a sulfoxonium ylide's =S(=O)R₂.
    for (end, sym, k, dbl) in [("-λ4-selanyl", "Se", 3, false), ("-λ4-tellanyl", "Te", 3, false), ("-λ6-tellanylidene", "Te", 4, true), ("-λ3-iodanyl", "I", 2, false)] {
        if let Some(head) = w.strip_suffix(end) {
            let (n, groups) = groups_on_atom(head, depth + 1)?;
            if n == k {
                return Some(format!("{}[{}]{}", if dbl { "=" } else { "" }, sym, groups));
            }
        }
    }
    if let Some(head) = w.strip_suffix("-λ6-sulfanylidene") {
        let (k, groups) = groups_on_atom(head, depth + 1)?;
        if k == 3 {
            return Some(format!("=S{}", groups.replacen("(=O)", "(=O)", 1)));
        }
    }
    // Joined by a double bond: "(4-fluorophenyl)methylidene", "propan-2-ylidene".
    if let Some(head) = w.strip_suffix("ylidene").filter(|_| !w.ends_with("-λ5-phosphanylidene")) {
        let yl = format!("{}yl", head);
        let g = group_word(&yl, depth + 1).or_else(|| {
            let mut c = Cur::new(&yl);
            let (1, g) = substituent(&mut c, depth + 1)? else { return None };
            c.done().then_some(g)
        })?;
        return (!g.starts_with('=')).then(|| format!("={}", g));
    }
    if let Some(g) = acyl_group(w, depth) {
        return Some(g);
    }
    if let Some(g) = chain_smiles(w, true, depth) {
        return Some(g);
    }
    // Nitrogen chains: "3-(…)triaz-2-en-1-yl", "phenyldiazenyl".
    if let Some(head) = w.strip_suffix("triaz-2-en-1-yl") {
        let prefs = parse_prefixes(head, depth + 1)?;
        let mut s = String::from("NN=N");
        for p in &prefs.list {
            if !p.locs.iter().all(|l| l == "3") || p.count != 1 {
                return None;
            }
            s.push('(');
            s.push_str(&p.smiles);
            s.push(')');
        }
        return Some(s);
    }
    // Azoxy groups: "(phenyl-NNO-azoxy)" has its O on the N next to the parent, "-ONN-" on the far one.
    for (end, n_first) in [("-nno-azoxy", true), ("-onn-azoxy", false)] {
        if let Some(head) = w.strip_suffix(end) {
            let mut c = Cur::new(head);
            let (1, g) = substituent(&mut c, depth + 1)? else { return None };
            if !c.done() {
                return None;
            }
            return Some(if n_first { format!("[N+]([O-])=N{}", g) } else { format!("N=[N+]([O-]){}", g) });
        }
    }
    if let Some(head) = w.strip_suffix("diazenyl") {
        if head.is_empty() {
            return Some("N=N".into());
        }
        let mut c = Cur::new(head);
        let (1, g) = substituent(&mut c, depth + 1)? else { return None };
        return c.done().then(|| format!("N=N{}", g));
    }
    // Groups on one Si, Ge, Sn, Pb, As, Sb, Bi, Se or Te: "trimethylsilyl",
    // "tert-butyldi(methyl)silyl", "methylselanyl".
    for (end, sym, val) in HYDRIDE_GROUPS {
        if let Some(head) = w.strip_suffix(end) {
            if let Some((k, groups)) = groups_on_atom(head, depth + 1) {
                if k < val {
                    return Some(format!("{}{}", bracket_atom(sym, val - 1 - k), groups));
                }
            }
        }
    }
    // Several groups on one P: "diphenylphosphoryl", "diphenylphosphanyl".
    for (end, head_atom) in [("-λ5-phosphanylidene", "=P"), ("-λ5-phosphanyl", "P"), ("phosphorothioyl", "P(=S)"), ("phosphoryl", "P(=O)"), ("phosphanyl", "P"), ("phosphino", "P")] {
        if let Some(head) = w.strip_suffix(end) {
            let mut c = Cur::new(head);
            let mut s = head_atom.to_string();
            let mut k = 0;
            while !c.done() {
                let (count, g) = substituent(&mut c, depth + 1)?;
                for _ in 0..count {
                    s.push('(');
                    s.push_str(&g);
                    s.push(')');
                    k += 1;
                }
            }
            if k > 0 {
                return Some(s);
            }
        }
    }
    let mut c = Cur::new(w);
    if let Some((1, g)) = substituent(&mut c, depth + 1) {
        if c.done() {
            return Some(g);
        }
    }
    if let Some((sk, root)) = compound(w, true, None, depth + 1) {
        return Some(sk.smiles(root, depth + 1));
    }
    // "pyridin-2-ylmethyl", "furan-2-ylmethoxy": a ring group on a short chain, written
    // without inner parentheses.
    for chain in ["methyl", "ethyl", "propyl", "methoxy", "ethoxy", "methylamino"] {
        if let Some(head) = w.strip_suffix(chain) {
            // "cyclohexylmethyl" = (cyclohexyl)methyl; not "2-phenylethoxy", whose locant
            // belongs to the ethoxy.
            if head.ends_with("yl") && !head.starts_with('(') && !head.starts_with(|c: char| c.is_ascii_digit()) {
                if let Some(g) = group_word(&format!("({}){}", head, chain), depth + 1) {
                    return Some(g);
                }
            }
        }
    }
    // Acyl groups with prefixes: "2,2-dichloroacetyl" (= ethanoyl), "4-methylbenzoyl".
    for (old, new) in [("acetyl", "ethanoyl"), ("formyl", "methanoyl")] {
        if let Some(head) = w.strip_suffix(old) {
            if let Some((sk, root)) = compound(&format!("{}{}", head, new), true, None, depth + 1) {
                return Some(sk.smiles(root, depth + 1));
            }
        }
    }
    if let Some(head) = w.strip_suffix("benzoyl") {
        let prefs = parse_prefixes(head, depth + 1)?;
        let mut sk = Skel::benzene();
        place_prefixes(&mut sk, &prefs.list, true)?;
        return Some(format!("C(=O){}", sk.smiles(0, depth + 1)));
    }
    if let Some(head) = w.strip_suffix("carbamoyl") {
        // "methylcarbamoyl", "dimethylcarbamoyl".
        let mut c = Cur::new(head);
        let mut n = String::from("C(=O)N");
        while !c.done() {
            let (count, g) = substituent(&mut c, depth + 1)?;
            for _ in 0..count {
                n.push('(');
                n.push_str(&g);
                n.push(')');
            }
        }
        return Some(n);
    }
    if let Some(head) = w.strip_suffix("carbonyl") {
        if let Some(g) = group_word(head, depth + 1) {
            return Some(format!("C(=O){}", g));
        }
        // A ring acid's acyl group: "pyridine-3-carbonyl" (pyridin-3-yl), "cyclohexanecarbonyl".
        if let Some((x, loc)) = head.strip_suffix('-').and_then(|h| h.rsplit_once('-')) {
            // "furan-2-carbonyl", "pyran" keep no final "e".
            if let Some(x) = x.strip_suffix('e').or_else(|| (x.ends_with("furan") || x.ends_with("pyran")).then_some(x)) {
                if let Some(g) = group_word(&format!("{}-{}-yl", x, loc), depth + 1) {
                    return Some(format!("C(=O){}", g));
                }
            }
        }
        if let Some(stem) = head.strip_prefix("cyclo").and_then(|x| x.strip_suffix("ane")) {
            if let Some(g) = group_word(&format!("cyclo{}yl", stem), depth + 1) {
                return Some(format!("C(=O){}", g));
            }
        }
    }
    // Hydrazinyl groups: "2-phenylhydrazinyl", "1-methyl-2-phenylhydrazin-1-yl",
    // "2-((e)-benzylidene)hydrazinyl"; and as acyl, "2-benzoylhydrazine-1-carbonyl".
    if w == "hydrazinecarbonyl" {
        return Some("C(=O)NN".into());
    }
    if let Some(head) = w.strip_suffix("hydrazine-1-carbonyl") {
        return Some(format!("C(=O){}", group_word(&format!("{}hydrazinyl", head), depth + 1)?));
    }
    if let Some(head) = w.strip_suffix("hydrazin-1-yl").or_else(|| w.strip_suffix("hydrazinyl")).filter(|h| !h.is_empty()) {
        let prefs = parse_prefixes(head, depth + 1)?;
        if prefs.parent_locs.is_some() {
            return None;
        }
        let (mut n1, mut n2) = (String::new(), String::new());
        let (mut k1, mut k2) = (0, 0);
        for p in &prefs.list {
            let locs: Vec<&str> = if p.locs.is_empty() { vec!["2"; p.count] } else { p.locs.iter().map(|x| x.as_str()).collect() };
            if locs.len() != p.count {
                return None;
            }
            for l in locs {
                let g = format!("({})", p.smiles);
                match l {
                    "1" => { n1.push_str(&g); k1 += 1; }
                    "2" => { n2.push_str(&g); k2 += if p.smiles.starts_with('=') { 2 } else { 1 }; }
                    _ => return None,
                }
            }
        }
        if k1 > 1 || k2 > 2 {
            return None;
        }
        return Some(format!("N{}N{}", n1, n2));
    }
    // "=N–R": "(4-chlorophenyl)imino", "2-phenylhydrazinylidene".
    if let Some(head) = w.strip_suffix("imino").filter(|h| !h.is_empty() && !h.ends_with("am")) {
        if let Some(g) = group_word(head, depth + 1).filter(|g| !g.starts_with('=')) {
            return Some(format!("=N{}", g));
        }
    }
    if let Some(head) = w.strip_suffix("hydrazinylidene").filter(|h| !h.is_empty()) {
        let g = group_word(&format!("{}hydrazinyl", head), depth + 1)?;
        return g.strip_prefix('N').map(|rest| format!("=N{}", rest));
    }
    // "methylazaniumyl", "(dimethyl)azaniumyl": a protonated amino group.
    if let Some(head) = w.strip_suffix("azaniumyl").filter(|h| !h.is_empty()) {
        let g = group_word(&format!("{}amino", head), depth + 1)?;
        // The groups on the N: branches at the top level after it, and the chain that goes on.
        let mut level = 0;
        let mut k = 0;
        let mut goes_on = false;
        for c in g.chars().skip(1) {
            match c {
                '(' => {
                    // Branches after the chain went on belong to the chain.
                    if level == 0 && !goes_on {
                        k += 1;
                    }
                    level += 1;
                }
                ')' => level -= 1,
                _ if level == 0 => goes_on = true,
                _ => {}
            }
        }
        if goes_on {
            k += 1;
        }
        let k = k.min(3);
        return g.strip_prefix('N').map(|rest| format!("{}{}", ["[NH3+]", "[NH2+]", "[NH+]", "[N+]"][k], rest));
    }
    // "[methyl(oxido)azaniumylidene]": a nitrone's =N⁺(O⁻)R.
    if let Some(head) = w.strip_suffix("azaniumylidene").filter(|h| !h.is_empty()) {
        let g = group_word(&format!("{}amino", head), depth + 1)?;
        let (k, rest) = n_groups(&g)?;
        let h = ["[NH2+]", "[NH+]", "[N+]"].get(k)?;
        return Some(format!("={}{}", h, rest));
    }
    // "methylcarbamoyl", "dimethylcarbamoyl", "(4-chlorophenyl)carbamoyl".
    if let Some(head) = w.strip_suffix("carbamoyl").filter(|h| !h.is_empty()) {
        if let Some(g) = group_word(&format!("{}amino", head), depth + 1) {
            return Some(format!("C(=O){}", g));
        }
    }
    // "diethylsulfamoyl", "(1,3-thiazol-2-yl)sulfamoyl", "methyl(phenyl)sulfamoyl".
    if let Some(head) = w.strip_suffix("sulfamoyl").filter(|h| !h.is_empty()) {
        if let Some(g) = group_word(&format!("{}amino", head), depth + 1) {
            return Some(format!("S(=O)(=O){}", g));
        }
    }
    // An amino group with several groups on it: "ethyl(methyl)amino",
    // "bis(2-chloroethyl)amino", "(2-aminoethyl)(carboxymethyl)amino".
    if let Some(head) = w.strip_suffix("amino") {
        let mut c = Cur::new(head);
        let mut n = String::from("N");
        while !c.done() {
            let (count, g) = substituent(&mut c, depth + 1)?;
            for _ in 0..count {
                n.push('(');
                n.push_str(&g);
                n.push(')');
            }
        }
        if n.len() > 1 {
            return Some(n);
        }
    }
    // "…oxy", "…amino" and "…sulfanyl" after a complex group ("2-chloroethoxy").
    // "tert-butylperoxy": R–O–O–.
    if let Some(stem) = w.strip_suffix("peroxy").filter(|h| !h.is_empty()) {
        let mut c = Cur::new(stem);
        if let Some((1, g)) = substituent(&mut c, depth + 1) {
            if c.done() {
                return Some(format!("OO{}", g));
            }
        }
    }
    for (end, head) in [("oxy", "O"), ("amino", "N"), ("sulfanyl", "S")] {
        if let Some(stem) = w.strip_suffix(end) {
            for word in [format!("{}yl", stem), stem.to_string()] {
                if let Some((sk, root)) = compound(&word, true, None, depth + 1) {
                    return Some(format!("{}{}", head, sk.smiles(root, depth + 1)));
                }
            }
        }
    }
    None
}

/// Benzene parents: "4-nitrophenol", "1,3-dichlorobenzene", "benzene-1,2-diol", "(4-methylphenyl)".
fn benzene_compound(s: &str, yl: bool, ester: Option<&str>, depth: usize) -> Option<(Skel, usize)> {
    let parents: Vec<(&str, &str)> = if yl { vec![("phenyl", "")] } else { BENZENE_PARENTS.to_vec() };
    for (word, group) in parents {
        let Some(prefix) = s.strip_suffix(word) else { continue };
        if !prefix.is_empty() && !prefix.ends_with(|c: char| c.is_alphabetic() || c == ')' || c == '-') {
            continue;
        }
        let Some(prefs) = parse_prefixes(prefix, depth) else { continue };
        let mut sk = Skel::benzene();
        let fixed = !group.is_empty();
        if group.contains('*') != ester.is_some() {
            return None;
        }
        // "N,N-dimethylaniline", "N-methylbenzamide": groups on the nitrogen.
        let (n_prefs, c_prefs): (Vec<Pref>, Vec<Pref>) = prefs.list.iter().cloned().partition(|p| p.locs.iter().any(|l| on_n(l)));
        let group = if n_prefs.is_empty() {
            if group == "N+" { "[NH3+]".to_string() } else { fill_ester(group, ester)? }
        } else {
            match group {
                "N" => n_group(&n_prefs),
                "N+" => charged_n(&n_group(&n_prefs)),
                "C(N)=O" => format!("C(=O){}", n_group(&n_prefs)),
                "C(=O)NN" => format!("C(=O){}", hyd_group(&n_prefs)?),
                "C(N)=S" => format!("C(=S){}", n_group(&n_prefs)),
                "C(N)=N" => format!("C(=N){}", n_group(&n_prefs)),
                "S(N)(=O)=O" => format!("S(=O)(=O){}", n_group(&n_prefs)),
                "S(N)=O" => format!("S(=O){}", n_group(&n_prefs)),
                _ => return None,
            }
        };
        if fixed {
            sk.branches[0].push(group);
        }
        place_prefixes(&mut sk, &c_prefs, fixed || yl)?;
        return Some((sk, 0));
    }
    // "benzene-1,4-dicarboxylic acid", "benzene-1,2-diol".
    if !yl {
        if let Some(pos) = s.rfind("benzene-") {
            let prefix = &s[..pos];
            let mut c = Cur::new(&s[pos + "benzene".len()..]);
            let locs = c.dash_locs()?;
            let m = c.mult();
            let (_, g) = RING_SUFFIXES.iter().find(|(w, _)| c.rest() == *w)?;
            if locs.len() != m || locs.iter().any(|&l| l == 0 || l > 6) || g.contains('*') != ester.is_some() {
                return None;
            }
            let prefs = parse_prefixes(prefix, depth)?;
            let (n_prefs, c_prefs): (Vec<Pref>, Vec<Pref>) = prefs.list.iter().cloned().partition(|p| p.locs.iter().any(|l| on_n(l)));
            let mut sk = Skel::benzene();
            for &l in &locs {
                // "N¹,N⁴-dimethylbenzene-1,4-diamine", "N¹-phenylbenzene-1,3-dicarboxamide".
                let at = (locs.len() > 1).then_some(l);
                let grp = match (*g, n_prefs.is_empty()) {
                    ("N+", true) => "[NH3+]".to_string(),
                    (_, true) => fill_ester(g, ester)?,
                    ("N", false) => n_group_at(&n_prefs, at),
                    ("N+", false) => charged_n(&n_group_at(&n_prefs, at)),
                    ("C(N)=O", false) => format!("C(=O){}", n_group_at(&n_prefs, at)),
                    ("C(=O)NN", false) if locs.len() == 1 => format!("C(=O){}", hyd_group(&n_prefs)?),
                    ("C(N)=S", false) => format!("C(=S){}", n_group_at(&n_prefs, at)),
                    ("C(N)=N", false) => format!("C(=N){}", n_group_at(&n_prefs, at)),
                    ("S(N)(=O)=O", false) => format!("S(=O)(=O){}", n_group_at(&n_prefs, at)),
                    ("S(N)=O", false) => format!("S(=O){}", n_group_at(&n_prefs, at)),
                    _ => return None,
                };
                sk.branches[l - 1].push(grp);
            }
            place_prefixes(&mut sk, &c_prefs, true)?;
            return Some((sk, 0));
        }
    }
    None
}

/// Put the ester's alkyl group in place of the "*" in a group text.
fn fill_ester(g: &str, ester: Option<&str>) -> Option<String> {
    if g.contains('*') {
        Some(g.replace('*', ester?))
    } else {
        Some(g.to_string())
    }
}

/// Hang the prefixes on a skeleton. Without locants, groups go to the first places (on a
/// benzene with a group at atom 1, "o-/m-/p-" mean 2, 3 and 4).
fn place_prefixes(sk: &mut Skel, list: &[Pref], first_taken: bool) -> Option<()> {
    let n = sk.len();
    for p in list {
        let mut locs: Vec<usize> = Vec::new();
        for l in &p.locs {
            match l.as_str() {
                "o" | "m" | "p" => {
                    let k = match l.as_str() {
                        "o" => 2,
                        "m" => 3,
                        _ => 4,
                    };
                    if !first_taken {
                        locs.push(1);
                    }
                    locs.push(k);
                }
                "N" => return None,
                x => locs.push(x.trim_end_matches('\'').parse().ok()?),
            }
        }
        if locs.is_empty() {
            if n == 1 {
                // All on the single carbon: "dichloromethane", "diphenylmethanone".
                locs = vec![1; p.count];
            } else {
                let start = if first_taken && sk.ring { 2 } else { 1 };
                locs = (start..start + p.count).collect();
            }
        }
        if locs.len() != p.count {
            return None;
        }
        for l in locs {
            if l == 0 || l > n {
                return None;
            }
            sk.branches[l - 1].push(p.smiles.clone());
        }
    }
    Some(())
}

/// An amine or amide nitrogen with the groups named by "N-" prefixes on it.
fn n_group(n_prefs: &[Pref]) -> String {
    n_group_at(n_prefs, None)
}

/// The nitrogen at locant `at` of a diamine: its "N¹-" groups (and those written plain "N-").
fn n_group_at(n_prefs: &[Pref], at: Option<usize>) -> String {
    let mut a = String::from("N");
    let mine = |l: &String| l == "N" || at.is_some_and(|k| *l == format!("N{}", k)) || (at.is_none() && on_n(l) && l != "N'");
    for p in n_prefs {
        let times = if p.locs.len() == 1 { if mine(&p.locs[0]) { p.count } else { 0 } } else { p.locs.iter().filter(|l| mine(l)).count() };
        for _ in 0..times {
            a.push('(');
            a.push_str(&p.smiles);
            a.push(')');
        }
    }
    a
}

/// Make the skeleton for stem `k` with its bonds, suffix and prefixes.
fn build(k: usize, ring: bool, t: &Tail, prefs: &Prefixes, ester: Option<&str>) -> Option<(Skel, usize)> {
    if ring && k < 3 {
        return None;
    }
    let n = k;
    let mut sk = if ring { Skel::cyclo(n) } else { Skel::chain(n) };
    // Locants written before the parent apply to the suffix (or else the multiple bonds).
    let mut parent_locs = prefs.parent_locs.clone().filter(|l| !l.is_empty());
    let mut unsat = t.unsat.clone();
    let suffix_has_locs = t.suffix.as_ref().is_some_and(|s| !s.1.is_empty() || matches!(s.0, Suf::Yl | Suf::Oyl));
    if t.suffix.is_none() || suffix_has_locs {
        if let Some(pl) = parent_locs.take() {
            if unsat.len() != pl.len() {
                return None;
            }
            for (u, l) in unsat.iter_mut().zip(pl) {
                u.0 = l;
            }
        }
    }
    for (l, o) in &unsat {
        if *l == 0 || *l > sk.bonds.len() {
            return None;
        }
        sk.bonds[l - 1] = *o;
    }
    let mut root = 0;
    // Nitrogen-locant prefixes go onto the amine nitrogen.
    let (n_prefs, c_prefs): (Vec<Pref>, Vec<Pref>) = prefs.list.iter().cloned().partition(|p| p.locs.iter().any(|l| on_n(l)));
    if let Some((suf, locs, m)) = &t.suffix {
        let terminal = matches!(suf, Suf::Al | Suf::Acid | Suf::Nitrile | Suf::Amide | Suf::Oate | Suf::Hydrazide | Suf::Thioamide | Suf::Imidamide);
        let mut ls = locs.clone();
        if ls.is_empty() {
            ls = parent_locs.take().unwrap_or_default();
        }
        if ls.is_empty() {
            ls = if terminal && *m == 2 { vec![1, n] } else { (1..=*m).collect() };
        }
        if ls.len() != *m {
            return None;
        }
        // Two amines on one carbon: "N,N′-dimethylethene-1,1-diamine", the first N, the second N′.
        let gem_pair = matches!(suf, Suf::Amine) && ls.len() == 2 && ls[0] == ls[1];
        for (li, &l) in ls.iter().enumerate() {
            if l == 0 || l > n {
                return None;
            }
            if gem_pair {
                let tag = if li == 0 { "N" } else { "N'" };
                let mut a = String::from("N");
                for p in &n_prefs {
                    let times = p.locs.iter().filter(|x| x.as_str() == tag).count();
                    for _ in 0..times {
                        a.push('(');
                        a.push_str(&p.smiles);
                        a.push(')');
                    }
                }
                sk.branches[l - 1].push(a);
                continue;
            }
            if terminal && !ring && l != 1 && l != n {
                return None;
            }
            let b = &mut sk.branches[l - 1];
            match suf {
                Suf::Ol => b.push("O".into()),
                Suf::One | Suf::Al => b.push("=O".into()),
                Suf::Acid => {
                    b.push("=O".into());
                    b.push("O".into());
                }
                Suf::Amine => b.push(n_group_at(&n_prefs, (*m > 1).then_some(l))),
                Suf::Aminium => b.push(charged_n(&n_group_at(&n_prefs, (*m > 1).then_some(l)))),
                Suf::Nitrile => b.push("#N".into()),
                Suf::Amide => {
                    b.push("=O".into());
                    b.push(n_group_at(&n_prefs, (*m > 1).then_some(l)));
                }
                Suf::Thiol => b.push("S".into()),
                Suf::Selenol => b.push("[SeH]".into()),
                Suf::Tellurol => b.push("[TeH]".into()),
                Suf::Oate => {
                    b.push("=O".into());
                    b.push(format!("O{}", ester?));
                }
                Suf::Yl => root = l - 1,
                Suf::Oyl => {
                    b.push("=O".into());
                    root = l - 1;
                }
                Suf::CarboxylicAcid => b.push("C(=O)O".into()),
                Suf::Carbaldehyde => b.push("C=O".into()),
                Suf::Carbonitrile => b.push("C#N".into()),
                Suf::Carboxamide => b.push(format!("C(=O){}", n_group_at(&n_prefs, (*m > 1).then_some(l)))),
                Suf::Thione => b.push("=S".into()),
                Suf::Thioamide => {
                    b.push("=S".into());
                    b.push(n_group_at(&n_prefs, (*m > 1).then_some(l)));
                }
                Suf::Carbothioamide => b.push(format!("C(=S){}", n_group_at(&n_prefs, (*m > 1).then_some(l)))),
                Suf::Imidamide => {
                    b.push("=N".into());
                    b.push(n_group_at(&n_prefs, (*m > 1).then_some(l)));
                }
                Suf::Carboximidamide => b.push(format!("C(=N){}", n_group_at(&n_prefs, (*m > 1).then_some(l)))),
                Suf::Sulfonamide => b.push(format!("S(=O)(=O){}", n_group_at(&n_prefs, (*m > 1).then_some(l)))),
                Suf::Sulfinamide => b.push(format!("S(=O){}", n_group_at(&n_prefs, (*m > 1).then_some(l)))),
                Suf::SulfonicAcid => b.push("S(=O)(=O)O".into()),
                Suf::Sulfonate => b.push(format!("S(=O)(=O)O{}", ester?)),
                Suf::Hydrazide => {
                    if *m > 1 {
                        return None;
                    }
                    b.push("=O".into());
                    b.push(hyd_group(&n_prefs)?);
                }
                Suf::Carbohydrazide => {
                    if *m > 1 {
                        return None;
                    }
                    b.push(format!("C(=O){}", hyd_group(&n_prefs)?));
                }
                Suf::Carboxylate => b.push(format!("C(=O)O{}", ester?)),
            }
        }
        if !n_prefs.is_empty() && !matches!(suf, Suf::Amine | Suf::Aminium | Suf::Amide | Suf::Carboxamide | Suf::Hydrazide | Suf::Carbohydrazide | Suf::Thioamide | Suf::Carbothioamide | Suf::Imidamide | Suf::Carboximidamide | Suf::Sulfonamide | Suf::Sulfinamide) {
            return None;
        }
        // With two amines every N-group says which nitrogen ("N¹,N⁴-dimethyl").
        let gem_pair = matches!(suf, Suf::Amine) && ls.len() == 2 && ls[0] == ls[1];
        if !n_prefs.is_empty() && ls.len() > 1 && !gem_pair {
            let numbered = n_prefs.iter().all(|p| p.locs.iter().all(|l| l.len() > 1 && ls.iter().any(|k| *l == format!("N{}", k))));
            if !numbered || !matches!(suf, Suf::Amine | Suf::Aminium | Suf::Amide | Suf::Carboxamide | Suf::Thioamide | Suf::Carbothioamide | Suf::Imidamide | Suf::Carboximidamide | Suf::Sulfonamide | Suf::Sulfinamide) {
                return None;
            }
        }
        if matches!(suf, Suf::Oate | Suf::Carboxylate | Suf::Sulfonate) != ester.is_some() {
            return None;
        }
    } else if ester.is_some() || !n_prefs.is_empty() {
        return None;
    }
    place_prefixes(&mut sk, &c_prefs, false)?;
    Some((sk, root))
}

// ===========================================================================
// Writing names
// ===========================================================================

// ---------------------------------------------------------------------------
// Reading names of named ring systems ("pyridin-3-yl", "4,5-dihydrothiazole-4-carboxylic acid",
// "imidazo[1,2-a]pyrazin-3(7H)-one")

/// A named ring system being built: atoms, ring bonds with orders, groups on each atom.
struct GSkel {
    atoms: Vec<String>,
    bonds: Vec<(usize, usize, u8)>,
    branches: Vec<Vec<String>>,
}

impl GSkel {
    /// SMILES starting at atom `root`, walking the ring bonds depth first.
    fn smiles(&self, root: usize, depth: usize) -> String {
        let n = self.atoms.len();
        let mut adj = vec![Vec::new(); n];
        for &(a, b, o) in &self.bonds {
            adj[a].push((b, o));
            adj[b].push((a, o));
        }
        // Spanning tree and ring closures.
        let mut seen = vec![false; n];
        let mut kids: Vec<Vec<(usize, u8)>> = vec![Vec::new(); n];
        let mut closures: Vec<(usize, usize, u8)> = Vec::new();
        let mut stack = vec![(root, usize::MAX)];
        let mut order = Vec::new();
        while let Some((u, parent)) = stack.pop() {
            if seen[u] {
                continue;
            }
            seen[u] = true;
            order.push(u);
            if parent != usize::MAX {
                let o = adj[u].iter().find(|x| x.0 == parent).map(|x| x.1).unwrap_or(1);
                kids[parent].push((u, o));
            }
            for &(v, _) in adj[u].iter().rev() {
                if !seen[v] {
                    stack.push((v, u));
                }
            }
        }
        // Every ring bond not in the tree closes a ring.
        for &(a, b, o) in &self.bonds {
            let tree = kids[a].iter().any(|x| x.0 == b) || kids[b].iter().any(|x| x.0 == a);
            if !tree {
                closures.push((a, b, o));
            }
        }
        // Ring-closure numbers by depth, so a nested group never reuses an open one:
        // 10–89 here (eight per level), 90–99 for chains and benzene rings; deeper levels
        // go on past 99 ("%(130)").
        let base = if depth < 10 { 10 + depth * 8 } else { 100 + depth * 8 };
        let pos: Vec<usize> = (0..n).map(|i| order.iter().position(|&x| x == i).unwrap_or(0)).collect();
        fn write(u: usize, s: &GSkel, kids: &[Vec<(usize, u8)>], closures: &[(usize, usize, u8)], pos: &[usize], base: usize) -> String {
            let mut t = s.atoms[u].clone();
            // A ring C⁻ (ferrocene): "[C-]", "[CH-]".
            if t == "C-" {
                let bonds: i32 = s.bonds.iter().filter(|b| b.0 == u || b.1 == u).map(|b| b.2 as i32).sum();
                let branches: i32 = s.branches[u].iter().map(|br| if br.starts_with('=') { 2 } else { 1 }).sum();
                t = if bonds + branches >= 3 { "[C-]".into() } else { "[CH-]".into() };
            }
            // A ring N⁺ with the hydrogens that fill four bonds: "[N+]", "[NH+]", "[NH2+]".
            if t == "N+" {
                let bonds: i32 = s.bonds.iter().filter(|b| b.0 == u || b.1 == u).map(|b| b.2 as i32).sum();
                let branches: i32 = s.branches[u].iter().map(|br| if br.starts_with('=') { 2 } else if br.starts_with('#') { 3 } else { 1 }).sum();
                t = match 4 - bonds - branches {
                    0 => "[N+]".into(),
                    1 => "[NH+]".into(),
                    2 => "[NH2+]".into(),
                    _ => "[N+]".into(),
                };
            }
            // Elements outside the SMILES organic subset go in brackets with their hydrogens:
            // "[Se]", "[SiH2]".
            if let Some(z) = crate::elements::by_symbol(&t).filter(|z| matches!(z, 14 | 32 | 50 | 82 | 33 | 51 | 83 | 34 | 52)) {
                let bonds: i32 = s.bonds.iter().filter(|b| b.0 == u || b.1 == u).map(|b| b.2 as i32).sum();
                let branches: i32 = s.branches[u].iter().map(|br| if br.starts_with('=') { 2 } else if br.starts_with('#') { 3 } else { 1 }).sum();
                let used = bonds + branches;
                let h = std_valences(z).iter().find(|&&v| v >= used).map_or(0, |v| v - used);
                t = match h {
                    0 => format!("[{}]", t),
                    1 => format!("[{}H]", t),
                    _ => format!("[{}H{}]", t, h),
                };
            }
            for (k, &(a, b, o)) in closures.iter().enumerate() {
                if a == u || b == u {
                    let other = if a == u { b } else { a };
                    // The bond order goes on the end written first.
                    if pos[u] < pos[other] {
                        t.push_str(Skel::bond_text(o));
                    }
                    t.push_str(&ring_num(base + k));
                }
            }
            for br in &s.branches[u] {
                t.push('(');
                t.push_str(br);
                t.push(')');
            }
            let ks = &kids[u];
            for (i, &(v, o)) in ks.iter().enumerate() {
                let part = format!("{}{}", Skel::bond_text(o), write(v, s, kids, closures, pos, base));
                if i + 1 < ks.len() {
                    t.push('(');
                    t.push_str(&part);
                    t.push(')');
                } else {
                    t.push_str(&part);
                }
            }
            t
        }
        write(root, self, &kids, &closures, &pos, base)
    }
}

/// Ring suffixes after a named ring system.
const RING_WORDS: &[&str] = &["carboxylic acid", "carbaldehyde", "carbonitrile", "carbohydrazide", "carbothioamide", "carboximidamide", "sulfonamide", "sulfinamide", "sulfonic acid", "thione", "sulfonate", "carboxamide", "carboxylate", "aminium", "amine", "thiol", "selenol", "tellurol", "one", "ol", "yl", "ium", "uide"];

/// Locants that may carry a letter ("3a", "8a").
fn ring_locants(s: &str) -> Option<Vec<String>> {
    let mut out = Vec::new();
    for part in s.split(',') {
        let digits: String = part.chars().take_while(|c| c.is_ascii_digit()).collect();
        let rest = part[digits.len()..].replace('\'', "");
        if digits.is_empty() || rest.len() > 1 || !rest.chars().all(|c| ('a'..='d').contains(&c)) {
            return None;
        }
        out.push(part.to_string());
    }
    Some(out)
}

/// A named ring system as the parent or as a group: (skeleton, root atom).
/// The ring name `f`, found after `pre`, is the end of a longer ring name ("morpholine" in
/// "thiomorpholine", "chromane" in "thiochromane"): it isn't the parent there.
fn inside_longer_name(pre: &str, f: &str) -> bool {
    static NAMES: std::sync::OnceLock<Vec<String>> = std::sync::OnceLock::new();
    let names = NAMES.get_or_init(|| {
        let mut v: Vec<String> = Vec::new();
        for t in hetero::TEMPLATES {
            for n in std::iter::once(t.name).chain(hetero::OLDER_NAMES.iter().filter(|x| x.0 == t.name).map(|x| x.1)) {
                let full = lambda_digits(&n.replace('[', "(").replace(']', ")").replace('′', "'"));
                v.push(hetero::stem(&full).to_string());
                v.push(full);
            }
        }
        for (_, sat, _) in SATURATED_NAMES {
            v.push(sat.to_string());
            v.push(hetero::stem(sat).to_string());
        }
        v
    });
    names.iter().any(|g| g.len() > f.len() && g.ends_with(f) && pre.ends_with(&g[..g.len() - f.len()]) && g[..g.len() - f.len()].chars().last().is_some_and(|c| c.is_alphabetic()))
}

fn template_compound(s: &str, yl: bool, ester: Option<&str>, depth: usize) -> Option<(GSkel, usize)> {
    // Bridged and spiro parents: "8-azabicyclo(3.2.1)octan-3-ol", "spiro(4.5)decane".
    for r in crate::bridged::read(s).into_iter().rev() {
        if let Some((mut sk, root)) = template_parse(r.template, r.full, &s[..r.start], &s[r.end..], yl, ester, depth, &[]) {
            for (list, o) in [(&r.doubles, 2), (&r.triples, 3)] {
                for &(a, b) in list {
                    for bd in sk.bonds.iter_mut() {
                        if (bd.0 == a && bd.1 == b) || (bd.0 == b && bd.1 == a) {
                            bd.2 = o;
                        }
                    }
                }
            }
            return Some((sk, root));
        }
    }
    // Fused bicycles named by fusion nomenclature: "pyrazolo(1,5-a)pyrimidine".
    for r in crate::fused::read(s).into_iter().rev() {
        if let Some(r) = template_parse(r.template, r.full, &s[..r.start], &s[r.end..], yl, ester, depth, &[]) {
            return Some(r);
        }
    }
    // Spiro parents with fused components: "spiro(cyclopentane-1,1'-indene)".
    for r in crate::spirofused::read(s).into_iter().rev() {
        if let Some((mut sk, root)) = template_parse(r.template, r.full, &s[..r.start], &s[r.end..], yl, ester, depth, &[]) {
            for &(a, b) in &r.doubles {
                for bd in sk.bonds.iter_mut() {
                    if (bd.0 == a && bd.1 == b) || (bd.0 == b && bd.1 == a) {
                        bd.2 = 2;
                    }
                }
            }
            return Some((sk, root));
        }
    }
    // The substituted ring of a ferrocene: "ferrocen-1-yl", "ferrocene-1-carboxylic acid".
    for (f, full) in [("ferrocene", true), ("ferrocen", false)] {
        if let Some(i) = s.rfind(f) {
            if let Some(r) = template_parse(&hetero::FERROCENE, full, &s[..i], &s[i + f.len()..], yl, ester, depth, &[]) {
                return Some(r);
            }
        }
    }
    for t in hetero::TEMPLATES {
        // Names are read with square brackets turned into round ones ("benzo(d)thiazole"),
        // under the current name and any older one ("thiazole", "benzo(d)thiazole").
        let names: Vec<String> = std::iter::once(t.name).chain(hetero::OLDER_NAMES.iter().filter(|x| x.0 == t.name).map(|x| x.1)).map(|n| lambda_digits(&n.replace('[', "(").replace(']', ")").replace('′', "'"))).collect();
        let mut forms: Vec<(String, bool)> = Vec::new();
        for full in &names {
            let short = hetero::stem(full).to_string();
            forms.push((full.clone(), true));
            if short != *full {
                forms.push((short, false));
            }
        }
        // Longer forms first, so "1,3-thiazole" is found before the "thiazole" inside it.
        forms.sort_by_key(|f| std::cmp::Reverse(f.0.len()));
        for (f, is_full) in &forms {
            let f = f.as_str();
            let mut from = 0;
            let mut hits = Vec::new();
            while let Some(i) = s[from..].find(f) {
                hits.push(from + i);
                from += i + 1;
            }
            for &i in hits.iter().rev() {
                let pre = &s[..i];
                let post = &s[i + f.len()..];
                if inside_longer_name(pre, f) {
                    continue;
                }
                if let Some(r) = template_parse(t, *is_full, pre, post, yl, ester, depth, &[]) {
                    return Some(r);
                }
                // Written without its indicated hydrogen ("indole", "benzo[d][1,3]dioxole"):
                // assume the usual place, a ring nitrogen, or else a carbon next to a ring
                // O, N or S ("2H-1,3-benzodioxole", "2H-pyran"). No guess otherwise.
                if t.indicated == 1 && !pre.ends_with("h-") {
                    for l in usual_indicated(t) {
                        let sep = if pre.is_empty() || pre.ends_with('-') || pre.ends_with(')') { "" } else { "-" };
                        if let Some(r) = template_parse(t, *is_full, &format!("{}{}{}h-", pre, sep, l), post, yl, ester, depth, &[]) {
                            return Some(r);
                        }
                    }
                }
            }
        }
        // Retained names of the saturated forms: "chroman-3-one", "indolin-2-yl".
        for (tn, sat_name, positions) in SATURATED_NAMES {
            if *tn != t.name {
                continue;
            }
            let short = hetero::stem(sat_name);
            for f in [*sat_name, &*short] {
                let mut from = 0;
                let mut hits = Vec::new();
                while let Some(i) = s[from..].find(f) {
                    hits.push(from + i);
                    from += i + 1;
                }
                for &i in hits.iter().rev() {
                    if inside_longer_name(&s[..i], f) {
                        continue;
                    }
                    if let Some(r) = template_parse(t, f == *sat_name, &s[..i], &s[i + f.len()..], yl, ester, depth, positions) {
                        return Some(r);
                    }
                }
            }
        }
    }
    // Hantzsch–Widman names with no retained name: "oxocane", "2,3-dihydro-1,4-dioxine".
    for r in crate::spirofused::read_monocycle(s).into_iter().rev() {
        if let Some(found) = template_parse(r.template, r.full, &s[..r.start], &s[r.end..], yl, ester, depth, &[]) {
            return Some(found);
        }
    }
    None
}

#[allow(clippy::too_many_arguments)]
fn template_parse(t: &Template, full: bool, pre: &str, post: &str, yl: bool, ester: Option<&str>, depth: usize, presat: &[&str]) -> Option<(GSkel, usize)> {
    let n = t.atoms.len();
    // Labels are read with "′" typed as "'".
    let at = |label: &str| t.atoms.iter().position(|a| a.1 == label || a.1.replace('′', "'").replace('″', "''").replace('‴', "'''") == label);
    // The suffix: "-3-carboxylic acid", "-3(7h)-one", "-2,6(3h,7h)-dione", "-2-yl".
    let mut suffix: Option<(&str, Vec<usize>)> = None;
    let mut added: Vec<usize> = Vec::new();
    // A ring cation as a group: "pyridin-1-ium-1-yl", "1H-benzimidazol-3-ium-1-yl".
    let mut cations: Vec<usize> = Vec::new();
    let mut post = post;
    // Also before another suffix: "1-methylpyridin-1-ium-3-ol" (read for "…-3-olate").
    {
        if let Some(p) = post.strip_prefix('-') {
            if let Some(end) = p.find('-') {
                let rest = &p[end + 1..];
                let mult_ium = ["ium-", "diium-", "triium-"].iter().find(|w| rest.starts_with(**w));
                if let Some(w) = mult_ium {
                    let locs = ring_locants(&p[..end])?;
                    for l in &locs {
                        let k = at(l)?;
                        if t.atoms[k].0 != 7 {
                            return None;
                        }
                        cations.push(k);
                    }
                    post = &rest[w.len() - 1..];
                }
            }
        }
    }
    if post.is_empty() {
        if yl || !full {
            return None;
        }
    } else {
        let p = post.strip_prefix('-')?;
        let end = p.find('-')?;
        let mut loc_text = &p[..end];
        if let Some(open) = loc_text.find('(') {
            let inner = loc_text[open + 1..].strip_suffix(')')?;
            for h in inner.split(',') {
                added.push(at(h.strip_suffix('h')?)?);
            }
            loc_text = &loc_text[..open];
        }
        let locs: Vec<usize> = ring_locants(loc_text)?.iter().map(|l| at(l)).collect::<Option<_>>()?;
        let mut c = Cur::new(&p[end + 1..]);
        let m = c.mult();
        let w = RING_WORDS.iter().find(|w| c.rest() == **w)?;
        if (*w == "yl") != yl || locs.len() != m {
            return None;
        }
        // "e" is dropped before a vowel only.
        // After "-1-ium-" the "e" went before the "i" of "ium": "pyridin-1-ium-3-sulfonate".
        let vowel = !cations.is_empty() || MULT[m].chars().next().or_else(|| w.chars().next()).is_some_and(|ch| "aeiouy".contains(ch));
        if full == vowel && t.name.ends_with('e') {
            return None;
        }
        suffix = Some((w, locs));
    }
    // Before the name: fixed prefix, indicated hydrogen ("2h-"), hydro ("4,5-dihydro-").
    let mut rest = pre;
    if let Some(fp) = t.fixed_prefix {
        // Also as plain text, where λ is written "l" ("5h-4l4,5l4-").
        // Names are read with "λ⁴" turned into "λ4".
        let fpl: String = fp.to_lowercase().chars().map(|c| "⁰¹²³⁴⁵⁶⁷⁸⁹".chars().position(|d| d == c).map_or(c, |i| char::from(b'0' + i as u8))).collect();
        let plain = fpl.replace('λ', "l");
        rest = rest.strip_suffix(fpl.as_str()).or_else(|| rest.strip_suffix(plain.as_str()))?;
    }
    let mut indicated = Vec::new();
    if let Some(body) = rest.strip_suffix("h-") {
        let start = body.rfind(['-', ')']).map(|x| x + 1).unwrap_or(0);
        // "1h,1'h-": an "h" after each locant.
        let tok = body[start..].split(',').map(|p| p.strip_suffix('h').unwrap_or(p)).collect::<Vec<_>>().join(",");
        if let Some(ls) = ring_locants(&tok) {
            for l in ls {
                indicated.push(at(&l)?);
            }
            rest = &body[..start];
        }
    }
    let mut hydro: Vec<usize> = Vec::new();
    let mut hydro_count = 0;
    // Longest first: "tetradecahydro" before "decahydro".
    let mut words: Vec<(usize, &str)> = MANY.iter().copied().enumerate().skip(2).collect();
    words.sort_by_key(|w| std::cmp::Reverse(w.1.len()));
    for (k, word) in words {
        let hw = format!("{}hydro", word);
        if let Some(body) = rest.strip_suffix(hw.as_str()).or_else(|| rest.strip_suffix(&format!("{}-", hw))) {
            hydro_count = k;
            let body = body.strip_suffix('-').unwrap_or(body);
            let start = body.rfind(['-', ')']).map(|x| x + 1).unwrap_or(0);
            if let Some(ls) = ring_locants(&body[start..]) {
                for l in ls {
                    hydro.push(at(&l)?);
                }
                rest = &body[..start];
            } else {
                rest = body;
            }
            break;
        }
    }
    let all_prefs = parse_prefixes(rest, depth)?;
    // "N,N-dimethylpyridin-4-amine": groups on the amine nitrogen.
    let (n_prefs, c_list): (Vec<Pref>, Vec<Pref>) = all_prefs.list.iter().cloned().partition(|p| p.locs.iter().any(|l| on_n(l)));
    let many = suffix.as_ref().is_some_and(|s| s.1.len() > 1);
    if !n_prefs.is_empty() && !suffix.as_ref().is_some_and(|s| matches!(s.0, "amine" | "aminium" | "carboxamide" | "carbohydrazide" | "carbothioamide" | "carboximidamide" | "sulfonamide" | "sulfinamide") && (s.1.len() == 1 || s.0 != "carbohydrazide")) {
        return None;
    }
    let prefs = Prefixes { list: c_list, parent_locs: all_prefs.parent_locs };
    // Build the ring with its groups.
    let mut sk = GSkel { atoms: t.atoms.iter().map(|a| if a.0 == crate::bridged::BORANUIDA { "[B-]".to_string() } else { crate::elements::symbol(a.0).to_string() }).collect(), bonds: t.bonds.iter().map(|&(a, b)| (a as usize, b as usize, 1)).collect(), branches: vec![Vec::new(); n] };
    let mut root = 0;
    let mut sat: Vec<bool> = (0..n).map(|k| {
        let el = t.atoms[k].0;
        let tdeg = t.bonds.iter().filter(|b| b.0 as usize == k || b.1 as usize == k).count();
        !crate::spirofused::needs_double(el, tdeg)
    }).collect();
    if std::ptr::eq(t, &hetero::FERROCENE) {
        // Its carbanion is the substituted carbon, position 1.
        sk.atoms[0] = "C-".into();
        sat[0] = true;
    }
    if t.name == "1λ⁶,2-benzothiazine" {
        // The λ⁶ sulfoximine ring: S1 takes the S=N double bond.
        sat[0] = false;
    } else if t.fixed_prefix.is_some() {
        // The boron–dipyrrole core: N4 carries the double bond and the + charge, B5 the −.
        for (k, a) in t.atoms.iter().enumerate() {
            if a.0 == 5 {
                sk.atoms[k] = "[B-]".into();
            }
            if a.0 == 7 && a.1 == "4" {
                sk.atoms[k] = "[N+]".into();
                sat[k] = false;
            }
        }
    }
    for &k in indicated.iter().chain(hydro.iter()).chain(added.iter()) {
        sat[k] = true;
    }
    for k in crate::spirofused::fixed(t).unwrap_or_default() {
        sat[k] = true;
    }
    // A retained saturated name ("chromane") fixes these positions as saturated.
    for l in presat {
        sat[at(l)?] = true;
    }
    for &k in &cations {
        sk.atoms[k] = "N+".into();
    }
    if let Some((w, locs)) = &suffix {
        for &k in locs {
            // With two or more amines or amides, "N²-…" goes on the one at position 2.
            let num: Option<usize> = if many { t.atoms[k].1.parse().ok() } else { None };
            if many && !n_prefs.is_empty() && num.is_none() {
                return None;
            }
            let n_group = |p: &[Pref]| n_group_at(p, num);
            let g = match *w {
                "carboxylic acid" => "C(=O)O".to_string(),
                "carbaldehyde" => "C=O".to_string(),
                "carbonitrile" => "C#N".to_string(),
                "carboxamide" => format!("C(=O){}", n_group(&n_prefs)),
                "carbohydrazide" => format!("C(=O){}", hyd_group(&n_prefs)?),
                "carbothioamide" => format!("C(=S){}", n_group(&n_prefs)),
                "carboximidamide" => format!("C(=N){}", n_group(&n_prefs)),
                "sulfonamide" => format!("S(=O)(=O){}", n_group(&n_prefs)),
                "sulfinamide" => format!("S(=O){}", n_group(&n_prefs)),
                "sulfonic acid" => "S(=O)(=O)O".to_string(),
                "sulfonate" => format!("S(=O)(=O)O{}", ester?),
                "thione" => {
                    sat[k] = true;
                    "=S".to_string()
                }
                "carboxylate" => format!("C(=O)O{}", ester?),
                "amine" => n_group(&n_prefs),
                "aminium" => charged_n(&n_group(&n_prefs)),
                "thiol" => "S".to_string(),
                "selenol" => "[SeH]".to_string(),
                "tellurol" => "[TeH]".to_string(),
                "ol" => "O".to_string(),
                "one" => {
                    sat[k] = true;
                    "=O".to_string()
                }
                // A ring B⁻ ("…-3-ium-2-uide").
                "uide" => {
                    if t.atoms[k].0 != 5 {
                        return None;
                    }
                    sk.atoms[k] = "[B-]".into();
                    continue;
                }
                // A ring cation: the N carries the charge ("pyridin-1-ium").
                "ium" if matches!(t.atoms[k].0, 8 | 16 | 34) => {
                    sk.atoms[k] = match t.atoms[k].0 { 16 => "[S+]".into(), 8 => "[O+]".into(), _ => "[Se+]".into() };
                    // S⁺ with no group on it carries a ring double bond ("phenothiazin-5-ium").
                    if !t.saturated && !hydro.contains(&k) && !top_level_locants(pre).iter().any(|l| l == t.atoms[k].1) {
                        sat[k] = false;
                    }
                    continue;
                }
                "ium" => {
                    if t.atoms[k].0 != 7 {
                        return None;
                    }
                    sk.atoms[k] = "N+".into();
                    // A fusion N⁺ carries a ring double bond ("quinolizin-5-ium"), unless a
                    // hydro prefix says otherwise.
                    let tdeg = t.bonds.iter().filter(|b| b.0 as usize == k || b.1 as usize == k).count();
                    if tdeg == 3 && !hydro.contains(&k) && !indicated.contains(&k) && !added.contains(&k) {
                        sat[k] = false;
                    }
                    continue;
                }
                _ => {
                    root = k;
                    // With added hydrogen the group is an ylidene, its atom saturated in the
                    // ring: "pyridin-4(1H)-ylidene" read as "pyridin-4(1H)-yl".
                    if !added.is_empty() {
                        sat[k] = true;
                    }
                    continue;
                }
            };
            sk.branches[k].push(g);
        }
    }
    let w = *suffix.as_ref().map(|s| &s.0).unwrap_or(&"");
    if (w.contains("carboxylate") || w == "sulfonate") != ester.is_some() {
        return None;
    }
    for p in &prefs.list {
        let mut locs: Vec<usize> = Vec::new();
        for l in &p.locs {
            locs.push(at(l)?);
        }
        if locs.is_empty() {
            // Without locants: the first ring atoms that can take a group.
            locs = (0..n).filter(|&k| t.atoms[k].0 == 6 && sk.branches[k].is_empty()).take(p.count).collect();
        }
        if locs.len() != p.count {
            return None;
        }
        for k in locs {
            // (The λ⁶ ring S keeps its S=N with an oxo on it.)
            if p.smiles.starts_with('=') && !(k == 0 && t.name == "1λ⁶,2-benzothiazine") {
                sat[k] = true;
            }
            sk.branches[k].push(p.smiles.clone());
        }
    }
    if prefs.parent_locs.is_some_and(|l| !l.is_empty()) {
        return None;
    }
    // "tetrahydro" without locants: every remaining position that could carry a double bond.
    if hydro_count > 0 && hydro.is_empty() {
        let free: Vec<usize> = (0..n).filter(|&k| !sat[k]).collect();
        // "Hexahydro" with no locants: every position left is saturated (a C=O carbon may
        // already be among those counted).
        if free.len() > hydro_count || free.len() + 1 < hydro_count {
            return None;
        }
        for k in free {
            sat[k] = true;
        }
    }
    // Double bonds: a perfect pairing of the remaining atoms along ring bonds.
    if !t.saturated {
        let free: Vec<usize> = (0..n).filter(|&k| !sat[k]).collect();
        let mut pairs = Vec::new();
        if !pair_up(&free, &sk.bonds, &mut vec![false; n], &mut pairs) {
            return None;
        }
        for (a, b) in pairs {
            for bd in sk.bonds.iter_mut() {
                if (bd.0 == a && bd.1 == b) || (bd.0 == b && bd.1 == a) {
                    bd.2 = 2;
                }
            }
        }
    }
    Some((sk, root))
}

/// Pair every atom in `free` with a neighbour in `free` (a Kekulé structure).
fn pair_up(free: &[usize], bonds: &[(usize, usize, u8)], used: &mut Vec<bool>, out: &mut Vec<(usize, usize)>) -> bool {
    let Some(&a) = free.iter().find(|&&a| !used[a]) else { return true };
    used[a] = true;
    for &(x, y, _) in bonds {
        let other = if x == a { y } else if y == a { x } else { continue };
        if free.contains(&other) && !used[other] {
            used[other] = true;
            out.push((a, other));
            if pair_up(free, bonds, used, out) {
                return true;
            }
            out.pop();
            used[other] = false;
        }
    }
    used[a] = false;
    false
}

use crate::cip::Descriptors;
use crate::hetero::{self, Template, locant_key};

/// Main groups, lowest priority first.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Debug)]
enum Fg {
    Amine,
    Tellurol,
    Selenol,
    Thiol,
    Alcohol,
    /// C=S: "-thione".
    Thione,
    Ketone,
    Aldehyde,
    Nitrile,
    /// R–C(=O)–NH–NH₂, named "-hydrazide" (P-66.3); the nitrogens are N and N′.
    Hydrazide,
    /// R–S(=O)–N: "-sulfinamide".
    Sulfinamide,
    /// R–S(=O)₂–N: "-sulfonamide" (the group is on the atom `c` carrying the S).
    Sulfonamide,
    /// R–C(=S)–N: "-thioamide", "-carbothioamide".
    Thioamide,
    /// R–C(=NH)–N: "-imidamide", "-carboximidamide" (amidines, P-66.4.1).
    Amidine,
    Amide,
    /// R–S(=O)₂–O–R′: "R′ …-sulfonate" (an ester of a sulfonic acid, after carboxylic esters).
    SulfonicEster,
    Ester,
    /// R–S(=O)₂–OH: "-sulfonic acid" (on the atom `c` carrying the S).
    SulfonicAcid,
    Acid,
    /// R–N⁺H: "-aminium", a cation, above acids (P-41); after anions.
    Aminium,
    /// C–O⁻: "-olate", above acids as anions are (P-41).
    Olate,
}

#[derive(Clone, Debug)]
struct Group {
    kind: Fg,
    /// The carbon the group belongs to.
    c: usize,
    /// Its other atoms (O, N, S), named by the suffix.
    atoms: Vec<usize>,
    /// Ester: the first carbon of the alkyl part. Amine and amide: the nitrogen.
    extra: Option<usize>,
}

/// A ring system in the drawing.
enum SysKind {
    /// A single carbon ring, atoms in walking order.
    Carbo { order: Vec<usize>, aromatic: bool },
    /// A named ring system: the template and every allowed numbering.
    Tpl { tpl: &'static Template, maps: Vec<Vec<usize>> },
}

struct Sys {
    atoms: Vec<usize>,
    kind: SysKind,
}

struct Mol {
    el: Vec<u8>,
    chg: Vec<i32>,
    /// Mass number of an isotope-labelled atom ("¹⁸F"), 0 otherwise.
    iso: Vec<u16>,
    /// Neighbours with bond order (as drawn: 1, 2, 3).
    adj: Vec<Vec<(usize, u8)>>,
    /// Bonds in aromatic rings.
    aro: HashSet<(usize, usize)>,
    sys_of: Vec<Option<usize>>,
    systems: Vec<Sys>,
}

impl Mol {
    fn new(d: &Doc) -> Option<Mol> {
        let n = d.atoms.len();
        let aro_b = chem::aromatic_bonds(d);
        let mut adj = vec![Vec::new(); n];
        let mut aro = HashSet::new();
        for (bi, b) in d.bonds.iter().enumerate() {
            if b.order == 0 || b.order > 3 {
                return None;
            }
            adj[b.a].push((b.b, b.order));
            adj[b.b].push((b.a, b.order));
            if aro_b.contains(&bi) {
                aro.insert((b.a.min(b.b), b.a.max(b.b)));
            }
        }
        let mut el = Vec::with_capacity(n);
        let mut chg = Vec::with_capacity(n);
        let mut iso = Vec::with_capacity(n);
        for a in &d.atoms {
            if a.label.is_some() || a.radical != 0 {
                return None;
            }
            iso.push(a.isotope);
            if !matches!(a.el, 5 | 6 | 7 | 8 | 15 | 16 | 9 | 17 | 35 | 53 | 14 | 32 | 50 | 82 | 33 | 51 | 83 | 34 | 52) {
                return None;
            }
            el.push(a.el);
            chg.push(a.charge as i32);
        }
        // Ring systems: rings that share atoms belong together.
        let rings = chem::sssr(d);
        let mut sys_id: Vec<Option<usize>> = vec![None; n];
        let mut groups: Vec<Vec<usize>> = Vec::new();
        for r in &rings {
            let hit: Vec<usize> = r.iter().filter_map(|&a| sys_id[a]).collect();
            let target = match hit.first() {
                Some(&g) => g,
                None => {
                    groups.push(Vec::new());
                    groups.len() - 1
                }
            };
            // Merge any other systems this ring touches.
            for &g in &hit {
                if g != target {
                    let moved = std::mem::take(&mut groups[g]);
                    for &a in &moved {
                        sys_id[a] = Some(target);
                    }
                    groups[target].extend(moved);
                }
            }
            for &a in r {
                if sys_id[a] != Some(target) {
                    sys_id[a] = Some(target);
                    groups[target].push(a);
                }
            }
        }
        let mut systems = Vec::new();
        let mut sys_of = vec![None; n];
        for atoms in groups.into_iter().filter(|g| !g.is_empty()) {
            let set: HashSet<usize> = atoms.iter().copied().collect();
            let ring_nbs = |i: usize| -> Vec<usize> {
                // Neighbours in the system joined by a ring bond (not a bond between two
                // rings' atoms that isn't in any ring).
                adj[i].iter().map(|x| x.0).filter(|&j| set.contains(&j) && rings.iter().any(|r| r.contains(&i) && r.contains(&j) && adjacent_in(r, i, j))).collect()
            };
            let all_c = atoms.iter().all(|&a| el[a] == 6);
            let one_ring = rings.iter().filter(|r| r.iter().all(|a| set.contains(a))).count() == 1;
            let ferro = FERROCENE_MODE.with(|m| m.get()) && all_c && one_ring && atoms.len() == 5 && atoms.iter().any(|&a| chg[a] == -1);
            let kind = if ferro {
                let mut walk = vec![atoms[0]];
                while walk.len() < 5 {
                    let next = ring_nbs(*walk.last()?).into_iter().find(|v| !walk.contains(v))?;
                    walk.push(next);
                }
                let maps: Vec<Vec<usize>> = (0..5).flat_map(|st| [(0..5).map(|k| walk[(st + k) % 5]).collect::<Vec<_>>(), (0..5).map(|k| walk[(st + 5 - k) % 5]).collect()]).collect();
                SysKind::Tpl { tpl: &hetero::FERROCENE, maps }
            } else if all_c && one_ring {
                // Walk the ring.
                let mut order = vec![atoms[0]];
                let mut cur = atoms[0];
                while order.len() < atoms.len() {
                    let next = ring_nbs(cur).into_iter().find(|v| !order.contains(v))?;
                    cur = next;
                    order.push(next);
                }
                let k = order.len();
                let aromatic = k == 6 && (0..k).all(|i| aro.contains(&(order[i].min(order[(i + 1) % k]), order[i].max(order[(i + 1) % k]))));
                SysKind::Carbo { order, aromatic }
            } else {
                let saturated = atoms.iter().all(|&a| ring_nbs(a).iter().all(|&b| adj[a].iter().any(|x| x.0 == b && x.1 == 1) && !aro.contains(&(a.min(b), a.max(b)))));
                let any_aro = atoms.iter().any(|&a| ring_nbs(a).iter().any(|&b| aro.contains(&(a.min(b), a.max(b)))));
                let order = |a: usize, b: usize| if aro.contains(&(a.min(b), a.max(b))) { 4 } else { adj[a].iter().find(|x| x.0 == b).map_or(0, |x| x.1) };
                // Spiro systems with a fused component: "spiro[cyclopentane-1,1′-indene]".
                let spiro_fused = || crate::spirofused::name_system(&atoms, &|i| el[i], &ring_nbs, &order);
                // B⁻ in a von Baeyer system: "2,6,7-trioxa-1-boranuidabicyclo[2.2.2]octane".
                let bridged_el = |i: usize| if el[i] == 5 && chg[i] == -1 { crate::bridged::BORANUIDA } else { el[i] };
                // Heteromonocycles with no retained name: "oxocane", "oxacyclododecane".
                let mono = || crate::spirofused::monocycle(&atoms, &|i| el[i], &ring_nbs, &order);
                // Two rings sharing a bond, with no retained name: "pyrazolo[1,5-a]pyrimidine".
                let fused = || crate::fused::name_system(&atoms, &|i| el[i], &ring_nbs);
                // The λ⁶ sulfoximine ring only with its S=N drawn: otherwise a 1,2-benzothiazine
                // is named as usual ("2H-1,2-benzothiazine").
                let sulfoximine_ok = |ti: usize, maps: &Vec<Vec<usize>>| {
                    hetero::TEMPLATES[ti].name != "1λ⁶,2-benzothiazine"
                        || maps.first().is_some_and(|mp| adj[mp[0]].iter().any(|x| x.0 == mp[1] && x.1 == 2))
                };
                let (tpl, maps) = match hetero::match_system(&atoms, &|i| el[i], &ring_nbs, saturated).filter(|(ti, maps)| sulfoximine_ok(*ti, maps)) {
                    Some((ti, maps)) => (&hetero::TEMPLATES[ti], maps),
                    // Bridged, caged and spiro systems: a von Baeyer or spiro name.
                    None if !any_aro => mono().or_else(fused).or_else(|| crate::bridged::name_system(&atoms, &bridged_el, &ring_nbs)).or_else(spiro_fused)?,
                    // A benzene ring fused to a three- or four-membered ring: fusion names
                    // need two rings of five or more members (IUPAC P-52.2.4.1), so the name is
                    // a von Baeyer one with double bonds: "bicyclo[4.2.0]octa-1,3,5-triene".
                    None if rings.iter().filter(|r| r.iter().all(|a| set.contains(a)) && r.len() >= 5).count() <= 1
                        && rings.iter().any(|r| r.iter().all(|a| set.contains(a)) && r.len() <= 4) =>
                    {
                        crate::bridged::name_system(&atoms, &bridged_el, &ring_nbs)?
                    }
                    // Any other ring system: a von Baeyer name with its double bonds as "ene"
                    // endings ("tetracyclo[8.4.0.0²,⁷.0³,⁸]tetradeca-…-heptaene", P-23.2), which
                    // IUPAC allows for every polycycle even where a fusion name is preferred.
                    None => mono().or_else(fused).or_else(spiro_fused).or_else(|| crate::bridged::name_system(&atoms, &bridged_el, &ring_nbs))?,
                };
                SysKind::Tpl { tpl, maps }
            };
            let si = systems.len();
            for &a in &atoms {
                sys_of[a] = Some(si);
            }
            systems.push(Sys { atoms, kind });
        }
        // Aromatic bonds only inside benzene rings or named ring systems.
        for &(a, b) in &aro {
            if sys_of[a].is_none() || sys_of[a] != sys_of[b] {
                return None;
            }
        }
        Some(Mol { el, chg, iso, adj, aro, sys_of, systems })
    }

    fn deg(&self, i: usize) -> usize {
        self.adj[i].len()
    }
    fn order(&self, a: usize, b: usize) -> u8 {
        self.adj[a].iter().find(|x| x.0 == b).map(|x| x.1).unwrap_or(0)
    }
    fn is_c(&self, i: usize) -> bool {
        self.el[i] == 6
    }
    fn is_aromatic_bond(&self, a: usize, b: usize) -> bool {
        self.aro.contains(&(a.min(b), a.max(b)))
    }
    /// A benzene ring.
    fn benzene(&self, s: usize) -> bool {
        matches!(self.systems[s].kind, SysKind::Carbo { aromatic: true, .. })
    }
    fn template(&self, s: usize) -> Option<&'static Template> {
        match &self.systems[s].kind {
            SysKind::Tpl { tpl, .. } => Some(*tpl),
            _ => None,
        }
    }
    /// The =O on a carbon (an oxygen with no other bond).
    fn double_o(&self, c: usize) -> Option<usize> {
        self.adj[c].iter().find(|&&(o, b)| b == 2 && self.el[o] == 8 && self.deg(o) == 1 && self.chg[o] == 0).map(|x| x.0)
    }
    fn is_nitro(&self, n: usize) -> bool {
        self.el[n] == 7
            && self.chg[n] == 1
            && self.adj[n].iter().filter(|&&(o, _)| self.el[o] == 8 && self.deg(o) == 1).count() == 2
            && self.adj[n].iter().any(|&(o, b)| self.el[o] == 8 && b == 2)
            && self.adj[n].iter().any(|&(o, b)| self.el[o] == 8 && b == 1 && self.chg[o] == -1)
    }
    /// The middle nitrogen of an azide: R–N=N⁺=N⁻ or R–N⁻–N⁺≡N.
    fn is_azide_centre(&self, n: usize) -> bool {
        if self.el[n] != 7 || self.chg[n] != 1 || self.adj[n].len() != 2 {
            return false;
        }
        let (a, oa) = self.adj[n][0];
        let (b, ob) = self.adj[n][1];
        let form = |r: usize, or: u8, t: usize, ot: u8| {
            self.el[r] == 7 && self.el[t] == 7 && self.adj[t].len() == 1 && self.adj[r].len() == 2
                && ((or == 2 && self.chg[r] == 0 && ot == 2 && self.chg[t] == -1) || (or == 1 && self.chg[r] == -1 && ot == 3 && self.chg[t] == 0))
        };
        form(a, oa, b, ob) || form(b, ob, a, oa)
    }
    /// The atom is one of the three nitrogens of an azide.
    fn in_azide(&self, n: usize) -> bool {
        self.is_azide_centre(n) || self.adj[n].iter().any(|x| self.is_azide_centre(x.0))
    }
    /// The atom carries a double bond to another atom of its ring system (or an aromatic one).
    fn ring_unsaturated(&self, a: usize) -> bool {
        let s = self.sys_of[a];
        // Drawn double bonds only: an aromatic ring's NH ("1H-indole") has none.
        self.adj[a].iter().any(|&(b, o)| self.sys_of[b] == s && s.is_some() && o == 2)
    }
}

/// Atoms i and j are next to each other around ring `r` (a list of atoms in ring order or not).
fn adjacent_in(r: &[usize], i: usize, j: usize) -> bool {
    let _ = (i, j);
    // SSSR rings come as atom sets; a bond between two atoms of the same small ring is a ring
    // bond unless it bridges the ring (not possible in an SSSR ring).
    r.contains(&i) && r.contains(&j)
}

/// A protonated amine N⁺ outside rings, with carbon groups only: "…aminium", "azaniumyl".
/// B⁻ with four single bonds in a named ring system that also holds a ring cation: the
/// "-uide" of "2,2-difluoro-…-1,3,2-oxazaborinin-3-ium-2-uide" (P-72.3, P-74).
fn ring_uide(m: &Mol, i: usize) -> bool {
    m.el[i] == 5
        && m.chg[i] == -1
        && m.deg(i) == 4
        && m.adj[i].iter().all(|y| y.1 == 1)
        && m.sys_of[i].is_some_and(|s| m.template(s).is_some_and(|t| t.fixed_prefix.is_none() && !t.name.contains("boranuida")) && (0..m.el.len()).any(|j| m.sys_of[j] == Some(s) && ring_cation(m, j)))
}

/// An S(=O)₂ on carbon, outside rings (a sulfonyl group).
fn sulfonyl_s(m: &Mol, s: usize) -> bool {
    m.el[s] == 16 && m.chg[s] == 0 && m.sys_of[s].is_none() && m.deg(s) == 4 && m.adj[s].iter().filter(|y| y.1 == 2 && m.el[y.0] == 8).count() == 2 && m.adj[s].iter().any(|y| y.1 == 1 && m.is_c(y.0))
}

/// R–O–N⁺H₂R′: an azanium N with an O on it (and carbons); also an N, as in a protonated
/// hydrazine or hydrazone: "phenyl(propan-2-ylideneamino)azanium".
fn oxy_azanium(m: &Mol, i: usize) -> bool {
    m.chg[i] == 1
        && m.el[i] == 7
        && m.sys_of[i].is_none()
        && (1..=3).contains(&m.deg(i))
        && m.adj[i].iter().all(|x| x.1 == 1 && (m.is_c(x.0) || (matches!(m.el[x.0], 7 | 8) && m.chg[x.0] == 0 && m.sys_of[x.0].is_none())))
        && m.adj[i].iter().filter(|x| matches!(m.el[x.0], 7 | 8)).count() == 1
}

/// –NH₃⁺ on a nitrogen: "(1-azaniumylpiperidin-4-yl)".
fn nh3_on_n(m: &Mol, i: usize) -> bool {
    m.chg[i] == 1 && m.el[i] == 7 && m.sys_of[i].is_none() && m.deg(i) == 1 && m.adj[i][0].1 == 1 && m.el[m.adj[i][0].0] == 7 && m.chg[m.adj[i][0].0] == 0
}

fn aminium(m: &Mol, i: usize) -> bool {
    m.chg[i] == 1 && m.el[i] == 7 && m.sys_of[i].is_none() && m.deg(i) <= 3 && m.adj[i].iter().all(|x| m.is_c(x.0) && x.1 == 1)
}

/// N⁺ in a named ring system, named by "-ium" ("pyridin-1-ium").
fn ring_cation(m: &Mol, i: usize) -> bool {
    // N⁺, and S⁺ or Se⁺ with three bonds ("1-methylthiolan-1-ium", "phenothiazin-5-ium").
    // Also O⁺ and Se⁺: "2,6-diphenylpyran-1-ium" (pyrylium), "selenopyran-1-ium".
    let s_ium = matches!(m.el[i], 8 | 16 | 34) && m.adj[i].iter().map(|x| x.1 as usize).sum::<usize>() == 3;
    m.chg[i] == 1 && (m.el[i] == 7 || s_ium) && m.sys_of[i].and_then(|s| m.template(s)).is_some_and(|t| t.fixed_prefix.is_none())
}

/// Locants written at the top level of a prefix text ("3,5-dimethyl-2-(2-chlorophenyl)": 3, 5, 2).
fn top_level_locants(pre: &str) -> Vec<String> {
    let mut out = Vec::new();
    let mut depth = 0;
    let mut cur = String::new();
    for ch in pre.chars() {
        match ch {
            '(' | '[' | '{' => {
                depth += 1;
                cur.clear();
            }
            ')' | ']' | '}' => {
                depth -= 1;
                cur.clear();
            }
            '-' if depth == 0 => {
                if !cur.is_empty() && cur.chars().all(|c| c.is_ascii_alphanumeric() || c == ',' || c == '\'') && cur.chars().next().is_some_and(|c| c.is_ascii_digit()) {
                    out.extend(cur.split(',').map(str::to_string));
                }
                cur.clear();
            }
            _ if depth == 0 => cur.push(ch),
            _ => {}
        }
    }
    out
}

/// Find the groups a suffix can name. None for structures this namer doesn't handle.
fn find_groups(m: &Mol) -> Option<Vec<Group>> {
    let n = m.el.len();
    let mut out = Vec::new();
    for i in 0..n {
        if m.chg[i] != 0 {
            // Charges: nitro groups, onium ions (R4P+, R4N+) and charges inside a named ring
            // system (the boron–dipyrrole core).
            let nitro = (m.el[i] == 7 && m.is_nitro(i)) || (m.el[i] == 8 && m.chg[i] == -1 && m.adj[i].len() == 1 && m.is_nitro(m.adj[i][0].0));
            let p_alkoxy = |x: usize| m.el[i] == 15 && m.el[x] == 8 && m.chg[x] == 0 && m.deg(x) == 2 && m.sys_of[x].is_none() && m.adj[x].iter().all(|y| y.0 == i || m.is_c(y.0));
            let onium = m.chg[i] == 1 && ((matches!(m.el[i], 7 | 15) && m.deg(i) == 4) || (matches!(m.el[i], 15 | 16) && m.deg(i) == 3) || (m.el[i] == 53 && m.deg(i) == 2)) && m.sys_of[i].is_none() && m.adj[i].iter().all(|x| (m.is_c(x.0) || p_alkoxy(x.0)) && x.1 == 1);
            let in_named = m.sys_of[i].and_then(|s| m.template(s)).is_some_and(|t| t.fixed_prefix.is_some() || (m.el[i] == 5 && m.chg[i] == -1 && t.name.contains("boranuida")));
            // Also anions of acids and alcohols ("benzoate", "phenolate", "…sulfonate") and
            // protonated amines ("…aminium", "azaniumyl").
            let anion_o = m.chg[i] == -1 && m.el[i] == 8 && m.deg(i) == 1 && m.adj[i][0].1 == 1 && (m.is_c(m.adj[i][0].0) || (matches!(m.el[m.adj[i][0].0], 15 | 16) && m.chg[m.adj[i][0].0] == 0));
            // The O⁻ of a ring N-oxide.
            let n_oxide = m.chg[i] == -1 && m.el[i] == 8 && m.deg(i) == 1 && m.adj[i][0].1 == 1 && ring_cation(m, m.adj[i][0].0);
            // An isocyanide R–N⁺≡C⁻, and a nitrone C=N⁺(–O⁻)R outside rings.
            let isocyano = |n: usize, c: usize| m.el[n] == 7 && m.chg[n] == 1 && m.el[c] == 6 && m.chg[c] == -1 && m.deg(c) == 1 && m.order(n, c) == 3 && m.deg(n) == 2;
            let iso = m.adj[i].iter().any(|x| isocyano(i, x.0) || isocyano(x.0, i));
            let nitrone_n = |n: usize| m.el[n] == 7 && m.chg[n] == 1 && m.sys_of[n].is_none() && m.adj[n].iter().filter(|y| y.1 == 2 && m.is_c(y.0)).count() == 1
                && m.adj[n].iter().filter(|y| m.el[y.0] == 8 && y.1 == 1 && m.chg[y.0] == -1 && m.deg(y.0) == 1).count() == 1 && m.deg(n) <= 3;
            let nitrone = nitrone_n(i) || (m.el[i] == 8 && m.chg[i] == -1 && m.deg(i) == 1 && nitrone_n(m.adj[i][0].0));
            // A diazo group C=N⁺=N⁻.
            let diazo_n = |n: usize| m.el[n] == 7 && m.chg[n] == 1 && m.deg(n) == 2 && m.adj[n].iter().any(|y| y.1 == 2 && m.is_c(y.0)) && m.adj[n].iter().any(|y| y.1 == 2 && m.el[y.0] == 7 && m.chg[y.0] == -1 && m.deg(y.0) == 1);
            let diazo = diazo_n(i) || (m.el[i] == 7 && m.chg[i] == -1 && m.deg(i) == 1 && diazo_n(m.adj[i][0].0));
            // The =NH₂⁺ of a guanidinium ion.
            let guanidinium = m.el[i] == 7 && m.chg[i] == 1 && m.deg(i) == 1 && m.sys_of[i].is_none() && m.adj[i][0].1 == 2 && {
                let c = m.adj[i][0].0;
                m.is_c(c) && m.sys_of[c].is_none() && m.deg(c) == 3 && m.adj[c].iter().filter(|y| y.1 == 1 && m.el[y.0] == 7 && m.chg[y.0] == 0).count() == 2
            };
            // An amine oxide's N⁺ (three carbons and O⁻) and its O⁻.
            let amine_oxide_n = |n: usize| m.el[n] == 7 && m.chg[n] == 1 && m.deg(n) == 4 && m.sys_of[n].is_none() && m.adj[n].iter().filter(|y| m.is_c(y.0) && y.1 == 1).count() == 3 && m.adj[n].iter().any(|y| m.el[y.0] == 8 && m.chg[y.0] == -1 && m.deg(y.0) == 1);
            let amine_oxide = amine_oxide_n(i) || (m.el[i] == 8 && m.chg[i] == -1 && m.deg(i) == 1 && amine_oxide_n(m.adj[i][0].0));
            // An iminium N⁺ outside rings: R₂C=N⁺R₂ ("…methylidene]azanium").
            let iminium = m.el[i] == 7 && m.chg[i] == 1 && m.sys_of[i].is_none() && m.deg(i) <= 3 && m.adj[i].iter().filter(|x| x.1 == 2 && m.is_c(x.0)).count() == 1 && m.adj[i].iter().all(|x| m.is_c(x.0) && x.1 <= 2);
            // B⁻ in a named ring with a ring cation: "…-1,3,2-oxazaborinin-3-ium-2-uide".
            let ring_uide = ring_uide(m, i);
            // An azanide N⁻ outside rings ("bis(trifluoromethanesulfonyl)azanide").
            let azanide = m.el[i] == 7 && m.chg[i] == -1 && m.sys_of[i].is_none() && (1..=2).contains(&m.deg(i)) && m.adj[i].iter().all(|y| y.1 == 1 && (m.chg[y.0] == 0 || ring_cation(m, y.0)));
            let boranuide = m.el[i] == 5 && m.chg[i] == -1 && m.sys_of[i].is_none() && m.deg(i) == 4 && m.adj[i].iter().all(|y| y.1 == 1 && m.chg[y.0] == 0);
            // An azoxy group –N⁺(–O⁻)=N– outside rings.
            let azoxy_n = |n: usize| m.el[n] == 7 && m.chg[n] == 1 && m.deg(n) == 3 && m.sys_of[n].is_none() && m.adj[n].iter().any(|y| y.1 == 2 && m.el[y.0] == 7 && m.chg[y.0] == 0 && m.deg(y.0) == 2) && m.adj[n].iter().any(|y| m.el[y.0] == 8 && m.chg[y.0] == -1 && m.deg(y.0) == 1);
            let azoxy = azoxy_n(i) || (m.el[i] == 8 && m.chg[i] == -1 && m.deg(i) == 1 && azoxy_n(m.adj[i][0].0));
            if !(nitro || onium || in_named || m.in_azide(i) || ring_cation(m, i) || anion_o || n_oxide || aminium(m, i) || nh3_on_n(m, i) || iso || nitrone || diazo || guanidinium || amine_oxide || iminium || azoxy || azanide || boranuide || ring_uide || oxy_azanium(m, i)) {
                return None;
            }
        }
        match m.el[i] {
            7 => {
                if m.chg[i] != 0 && !aminium(m, i) {
                    continue;
                }
                if m.adj[i].len() == 1 && m.adj[i][0].1 == 3 && m.is_c(m.adj[i][0].0) {
                    continue; // nitrile N
                }
                // Amines: nitrogen bonded only to carbons by single bonds, not in a ring
                // system's double bonds and not next to a C=O.
                // A nitrogen in a ring is part of the ring ("1-methylpyrrolidine"), not an amine.
                // N-halogen and N-silyl amines too: "N-chloroaniline", "N-(trimethylsilyl)aniline".
                // And N=PR₃: "N-(triphenyl-λ⁵-phosphanylidene)aniline".
                let ylide_p = |x: &(usize, u8)| x.1 == 2 && m.el[x.0] == 15 && m.chg[x.0] == 0 && m.deg(x.0) == 4 && m.sys_of[x.0].is_none();
                if m.adj[i].iter().any(|x| (x.1 != 1 && !ylide_p(x)) || (!m.is_c(x.0) && !ylide_p(x) && !matches!(m.el[x.0], 17 | 35 | 53 | 14 | 32 | 50))) || m.sys_of[i].is_some() || !m.adj[i].iter().any(|x| m.is_c(x.0)) {
                    continue;
                }
                // Nor next to C=S, C=Se or C=N outside rings (thioureas, amidines, guanidines).
                let hetero_double = |c: usize| m.is_c(c) && m.sys_of[c].is_none() && m.adj[c].iter().any(|y| y.1 == 2 && matches!(m.el[y.0], 7 | 16 | 34));
                if m.adj[i].iter().any(|x| m.double_o(x.0).is_some() || hetero_double(x.0)) {
                    continue;
                }
                for &(c, _) in &m.adj[i] {
                    // An NH in a named ring is part of the ring, not an amine.
                    if (m.sys_of[i].is_some() && m.sys_of[i] == m.sys_of[c]) || !m.is_c(c) {
                        continue;
                    }
                    let kind = if m.chg[i] == 1 { Fg::Aminium } else { Fg::Amine };
                    out.push(Group { kind, c, atoms: vec![i], extra: Some(i) });
                }
            }
            6 => {
                let dbl_o = m.double_o(i);
                let mut oh = None;
                let mut or = None;
                let mut amide_n = None;
                let mut hydrazide = None;
                let mut sh = None;
                let mut seh = None;
                let mut teh = None;
                let mut nitrile = None;
                let mut dbl_s = None;
                let mut other_hetero = false;
                for &(x, b) in &m.adj[i] {
                    match (m.el[x], b) {
                        (16, 2) if m.deg(x) == 1 && m.chg[x] == 0 => dbl_s = Some(x),
                        (8, 1) if m.deg(x) == 1 && (m.chg[x] == 0 || m.chg[x] == -1) => oh = Some(x),
                        (8, 1) if m.deg(x) == 2 => {
                            let other = m.adj[x].iter().map(|y| y.0).find(|&y| y != i)?;
                            // Also an ester of an N-hydroxy ring: "1H-benzotriazol-1-yl benzoate".
                            if m.is_c(other) || (m.el[other] == 7 && m.sys_of[other].is_some() && m.chg[other] == 0) {
                                or = Some((x, other));
                            } else {
                                other_hetero = true;
                            }
                        }
                        // An N outside rings is preferred ("pyrrolidine-1-carboxamide", not a ketone).
                        // The N may carry an OH or OR too: "N-hydroxyacetamide", "N-methoxy-N-methyl…".
                        // Or a saturated ring N: "N-(morpholin-4-yl)acetamide".
                        (7, 1) if m.chg[x] == 0
                            && m.adj[x].iter().all(|y| (y.1 == 2 && m.el[y.0] == 15 && m.chg[y.0] == 0 && m.deg(y.0) == 4 && m.sys_of[y.0].is_none()) || y.1 == 1 && (m.is_c(y.0) || (m.el[y.0] == 8 && m.chg[y.0] == 0 && m.sys_of[y.0].is_none() && m.adj[y.0].iter().all(|z| z.0 == x || m.is_c(z.0))) || (m.el[y.0] == 7 && m.chg[y.0] == 0 && m.sys_of[x].is_none() && m.sys_of[y.0].is_some() && m.adj[y.0].iter().all(|z| z.1 == 1)) || (matches!(m.el[y.0], 17 | 35 | 53) && m.deg(y.0) == 1) || (m.el[y.0] == 16 && m.chg[y.0] == 0 && m.deg(y.0) == 2 && m.sys_of[y.0].is_none() && m.adj[y.0].iter().all(|z| z.0 == x || m.is_c(z.0)))))
                            && m.adj[x].iter().filter(|y| matches!(m.el[y.0], 7 | 8 | 16 | 17 | 35 | 53)).count() <= 1 => {
                            if amide_n.is_none_or(|n: usize| m.sys_of[n].is_some()) {
                                amide_n = Some(x);
                            }
                        }
                        // A hydrazide: C(=O)–N–N, both nitrogens outside rings, carrying only
                        // carbon groups (one may be joined by a double bond: a hydrazone).
                        (7, 1) if m.chg[x] == 0
                            && m.sys_of[x].is_none()
                            && m.adj[x].iter().filter(|y| m.el[y.0] == 7).count() == 1
                            && m.adj[x].iter().all(|y| y.1 == 1 && (m.is_c(y.0) || m.el[y.0] == 7))
                            && m.adj[x].iter().find(|y| m.el[y.0] == 7).is_some_and(|&(n2, _)| {
                                // N′ may carry a sulfonyl group: "N′-(benzenesulfonyl)acetohydrazide".
                                let sulfonyl = |j: usize| m.el[j] == 16 && m.sys_of[j].is_none() && m.adj[j].iter().filter(|w| m.el[w.0] == 8 && w.1 == 2).count() == 2 && m.deg(j) == 4;
                                m.chg[n2] == 0 && m.sys_of[n2].is_none() && m.adj[n2].iter().all(|z| z.0 == x || (m.is_c(z.0) && z.1 <= 2) || (z.1 == 1 && sulfonyl(z.0))) && m.adj[n2].iter().filter(|z| z.1 == 2).count() <= 1
                            }) =>
                        {
                            hydrazide = m.adj[x].iter().find(|y| m.el[y.0] == 7).map(|y| (x, y.0));
                        }
                        (7, 3) if m.deg(x) == 1 => nitrile = Some(x),
                        (16, 1) if m.deg(x) == 1 => sh = Some(x),
                        (34, 1) if m.deg(x) == 1 => seh = Some(x),
                        (52, 1) if m.deg(x) == 1 => teh = Some(x),
                        (6, _) => {}
                        (8, 2) => {}
                        _ => other_hetero = true,
                    }
                }
                let carbons = m.adj[i].iter().filter(|x| m.is_c(x.0)).count();
                if let Some(o) = dbl_o {
                    let ring = m.sys_of[i];
                    if ring.is_some_and(|s| m.benzene(s)) {
                        return None;
                    }
                    // A C=O in a ring next to a ring O or N: named as a ring ketone
                    // ("pyridin-2(1H)-one", "2H-chromen-2-one").
                    let hetero_in_ring = |x: Option<usize>| x.is_some_and(|x| ring.is_some() && m.sys_of[x] == ring);
                    let other_hetero = other_hetero || (hydrazide.is_some() && amide_n.is_none() && ring.is_some());
                    if ring.is_some() && (hetero_in_ring(amide_n) || hetero_in_ring(or.map(|r| r.0)) || m.adj[i].iter().all(|x| x.0 == o || m.sys_of[x.0] == ring)) {
                        out.push(Group { kind: Fg::Ketone, c: i, atoms: vec![o], extra: None });
                        continue;
                    }
                    if let Some(h) = oh {
                        out.push(Group { kind: Fg::Acid, c: i, atoms: vec![o, h], extra: None });
                    } else if let Some((eo, r)) = or {
                        // An anhydride or carbonate is named by prefixes ("[(methoxycarbonyl)oxy]").
                        if !(m.double_o(r).is_some() || m.adj[i].iter().filter(|x| m.el[x.0] == 8).count() > 2) {
                            out.push(Group { kind: Fg::Ester, c: i, atoms: vec![o, eo], extra: Some(r) });
                        }
                    } else if let Some(nn) = amide_n {
                        if m.sys_of[nn].is_some() {
                            // C=O on a ring nitrogen: "(piperazin-1-yl)methanone". The ring
                            // nitrogen may also be next to a ring C=O (an N-acyl lactam), which
                            // is then a ring ketone: "1-acetylpyrrolidin-2-one".
                            out.push(Group { kind: Fg::Ketone, c: i, atoms: vec![o], extra: None });
                        } else if m.adj[nn].iter().filter(|y| m.double_o(y.0).is_some()).count() > 1 {
                            // Open-chain imides: named by prefixes ("ethyl (chloroacetyl)carbamate").
                        } else {
                            out.push(Group { kind: Fg::Amide, c: i, atoms: vec![o, nn], extra: Some(nn) });
                        }
                    } else if let Some((nn, n2)) = hydrazide.filter(|_| ring.is_none() && oh.is_none() && or.is_none()) {
                        out.push(Group { kind: Fg::Hydrazide, c: i, atoms: vec![o, nn, n2], extra: Some(nn) });
                    } else if carbons <= 1 && m.deg(i) == carbons + 1 {
                        out.push(Group { kind: Fg::Aldehyde, c: i, atoms: vec![o], extra: None });
                    } else if carbons == 2 && m.deg(i) == 3 {
                        out.push(Group { kind: Fg::Ketone, c: i, atoms: vec![o], extra: None });
                    } else if !other_hetero {
                        return None;
                    }
                    // Otherwise a C=O on another kind of nitrogen (a triazene, a hydrazine…):
                    // named as an acyl prefix from that side.
                } else {
                    if let Some(h) = oh {
                        let kind = if m.chg[h] == -1 { Fg::Olate } else { Fg::Alcohol };
                        out.push(Group { kind, c: i, atoms: vec![h], extra: None });
                    }
                    if let Some(s) = sh {
                        out.push(Group { kind: Fg::Thiol, c: i, atoms: vec![s], extra: None });
                    }
                    if let Some(s) = seh {
                        out.push(Group { kind: Fg::Selenol, c: i, atoms: vec![s], extra: None });
                    }
                    if let Some(s) = teh {
                        out.push(Group { kind: Fg::Tellurol, c: i, atoms: vec![s], extra: None });
                    }
                    if let Some(nn) = nitrile {
                        if m.deg(i) > 2 {
                            return None;
                        }
                        out.push(Group { kind: Fg::Nitrile, c: i, atoms: vec![nn], extra: None });
                    }
                    // C=NH with an amino N: an amidine ("ethanimidamide", "benzenecarboximidamide").
                    if dbl_s.is_none() && m.sys_of[i].is_none() {
                        let imine = m.adj[i].iter().find(|y| y.1 == 2 && m.el[y.0] == 7 && m.deg(y.0) == 1 && m.chg[y.0] == 0).map(|y| y.0);
                        let ns = m.adj[i].iter().filter(|x| m.el[x.0] == 7).count();
                        if let (Some(xn), Some(nn)) = (imine, amide_n) {
                            // The amino N may carry OH or OR: "N-hydroxybenzenecarboximidamide".
                            let o_ok = |y: usize| m.el[y] == 8 && m.chg[y] == 0 && m.sys_of[y].is_none() && m.adj[y].iter().all(|z| z.0 == nn || (m.is_c(z.0) && m.double_o(z.0).is_none()));
                            if ns == 2 && m.sys_of[nn].is_none() && carbons + 2 == m.deg(i) && m.adj[nn].iter().all(|y| y.0 == i || m.is_c(y.0) || o_ok(y.0)) && m.adj[nn].iter().filter(|y| m.el[y.0] == 8).count() <= 1 {
                                out.push(Group { kind: Fg::Amidine, c: i, atoms: vec![xn, nn], extra: Some(nn) });
                            }
                        }
                    }
                    // C=S: a thione ("imidazolidine-2-thione", "propane-2-thione") or a
                    // thioamide ("ethanethioamide", "pyridine-3-carbothioamide").
                    if let Some(sx) = dbl_s {
                        let ring = m.sys_of[i];
                        let ns: Vec<usize> = m.adj[i].iter().filter(|x| m.el[x.0] == 7).map(|x| x.0).collect();
                        let others_ok = m.adj[i].iter().all(|x| x.0 == sx || m.is_c(x.0) || m.el[x.0] == 7);
                        if ring.is_some() && m.aro.iter().all(|&(p, q)| p != i && q != i) && (m.adj[i].iter().all(|x| x.0 == sx || m.sys_of[x.0] == ring)) {
                            out.push(Group { kind: Fg::Thione, c: i, atoms: vec![sx], extra: None });
                        } else if ring.is_none() && others_ok && ns.len() == 1 && amide_n == Some(ns[0]) && m.sys_of[ns[0]].is_none() && carbons + 2 == m.deg(i) {
                            out.push(Group { kind: Fg::Thioamide, c: i, atoms: vec![sx, ns[0]], extra: Some(ns[0]) });
                        } else if ring.is_none() && carbons == 2 && m.deg(i) == 3 {
                            out.push(Group { kind: Fg::Thione, c: i, atoms: vec![sx], extra: None });
                        }
                    }
                }
            }
            8 => {
                // O–O only inside a ring system ("1,2,4-trioxane"); chains: "(tert-butylperoxy)".
                let ring_oo = |x: usize| m.sys_of[i].is_some() && m.sys_of[i] == m.sys_of[x];
                let peroxy = |x: usize| m.sys_of[i].is_none() && m.sys_of[x].is_none() && (1..=2).contains(&m.deg(i)) && (1..=2).contains(&m.deg(x)) && m.deg(i) + m.deg(x) >= 3 && m.chg[i] == 0 && m.chg[x] == 0 && m.adj[x].iter().all(|y| y.0 == i || (m.is_c(y.0) && m.double_o(y.0).is_none())) && m.adj[i].iter().all(|y| y.0 == x || (m.is_c(y.0) && m.double_o(y.0).is_none()));
                if m.adj[i].iter().any(|x| m.el[x.0] == 8 && !ring_oo(x.0) && !peroxy(x.0)) {
                    return None;
                }
            }
            16 => {
                // Sulfonic acids and sulfonamides: R–S(=O)₂–OH, R–S(=O)₂–N.
                let oxo: Vec<usize> = m.adj[i].iter().filter(|x| x.1 == 2 && m.el[x.0] == 8 && m.deg(x.0) == 1).map(|x| x.0).collect();
                let singles: Vec<usize> = m.adj[i].iter().filter(|x| x.1 == 1).map(|x| x.0).collect();
                if oxo.len() == 2 && singles.len() == 2 && m.chg[i] == 0 && m.sys_of[i].is_none() {
                    let c = singles.iter().copied().find(|&x| m.is_c(x));
                    let other = singles.iter().copied().find(|&x| Some(x) != c);
                    if let (Some(c), Some(x)) = (c, other) {
                        let alkyl = |x: usize| m.adj[x].iter().map(|y| y.0).find(|&y| y != i).filter(|&y| (m.is_c(y) && m.double_o(y).is_none()) || (m.el[y] == 7 && m.sys_of[y].is_some() && m.chg[y] == 0));
                        if m.el[x] == 8 && m.deg(x) == 2 && m.chg[x] == 0 && alkyl(x).is_some() {
                            out.push(Group { kind: Fg::SulfonicEster, c, atoms: vec![i, oxo[0], oxo[1], x], extra: alkyl(x) });
                        } else if m.el[x] == 8 && m.deg(x) == 1 && (m.chg[x] == 0 || m.chg[x] == -1) {
                            out.push(Group { kind: Fg::SulfonicAcid, c, atoms: vec![i, oxo[0], oxo[1], x], extra: None });
                        } else if m.el[x] == 7 && m.chg[x] == 0 && m.sys_of[x].is_none() && m.adj[x].iter().all(|y| (y.1 == 1 && (y.0 == i || m.is_c(y.0) || (y.0 > i && sulfonyl_s(m, y.0)))) || (y.1 == 2 && m.is_c(y.0))) {
                            // Also N=C: "N-(propan-2-ylidene)benzenesulfonamide"; and a second
                            // sulfonyl on the N, named as its prefix: "N-(methanesulfonyl)methanesulfonamide".
                            out.push(Group { kind: Fg::Sulfonamide, c, atoms: vec![i, oxo[0], oxo[1], x], extra: Some(x) });
                        }
                    }
                }
                // Sulfinamides: R–S(=O)–N, with N=C too ("N-benzylidene-2-methylpropane-2-sulfinamide").
                if oxo.len() == 1 && singles.len() == 2 && m.deg(i) == 3 && m.chg[i] == 0 && m.sys_of[i].is_none() {
                    let c = singles.iter().copied().find(|&x| m.is_c(x));
                    let x = singles.iter().copied().find(|&x| Some(x) != c);
                    if let (Some(c), Some(x)) = (c, x) {
                        if m.el[x] == 7 && m.chg[x] == 0 && m.sys_of[x].is_none() && m.adj[x].iter().all(|y| (y.1 == 1 && (y.0 == i || m.is_c(y.0))) || (y.1 == 2 && m.is_c(y.0))) {
                            out.push(Group { kind: Fg::Sulfinamide, c, atoms: vec![i, oxo[0], x], extra: Some(x) });
                        }
                    }
                }
                // S–S only in open chains of single bonds ("(methyldisulfanyl)methane").
                let plain = |j: usize| m.sys_of[j].is_none() && m.chg[j] == 0 && m.adj[j].iter().all(|x| x.1 == 1);
                // Also in rings ("1,2-dithiane") and as S–SO₂ ("[(methanesulfonyl)sulfanyl]").
                let same_ring = |j: usize| m.sys_of[i].is_some() && m.sys_of[i] == m.sys_of[j];
                // S(=O)₂ or S(=O): "[(methanesulfonyl)sulfanyl]", "[(4-methylbenzene-1-sulfinyl)sulfanyl]".
                let sulfonyl = |j: usize| matches!(m.adj[j].iter().filter(|y| m.el[y.0] == 8 && y.1 == 2).count(), 1 | 2) && m.sys_of[j].is_none();
                if m.adj[i].iter().any(|x| m.el[x.0] == 16 && !(plain(i) && plain(x.0)) && !same_ring(x.0) && !(plain(i) && sulfonyl(x.0)) && !(sulfonyl(i) && plain(x.0))) {
                    return None;
                }
            }
            9 | 17 | 35 | 53 => {
                // Also on N ("1-bromopyrrolidine-2,5-dione"); I⁺ with two aryl groups is an iodanium ion.
                let iodanium = m.el[i] == 53 && m.chg[i] == 1 && m.deg(i) == 2 && m.adj[i].iter().all(|x| m.is_c(x.0) && x.1 == 1);
                // λ³-iodine in a named ring, with one group: "1-hydroxy-1λ³,2-benziodoxol-3(1H)-one".
                let ring_iodine = m.el[i] == 53 && m.chg[i] == 0 && m.deg(i) == 3 && m.sys_of[i].and_then(|s| m.template(s)).is_some() && m.adj[i].iter().all(|x| x.1 == 1);
                // On a λ⁴ Se or Te: "(tribromo-λ⁴-tellanyl)".
                let on_hyper = m.deg(i) == 1 && matches!(m.el[m.adj[i][0].0], 34 | 52) && m.deg(m.adj[i][0].0) >= 4;
                // Iodine(III) with one carbon and two halogen or acyloxy groups: "dichloro(phenyl)-λ³-iodane".
                let iodane = m.el[i] == 53 && m.chg[i] == 0 && m.deg(i) == 3 && m.sys_of[i].is_none() && m.adj[i].iter().all(|x| x.1 == 1) && m.adj[i].iter().filter(|x| m.is_c(x.0)).count() == 1;
                let on_iodane = m.deg(i) == 1 && m.el[m.adj[i][0].0] == 53 && m.deg(m.adj[i][0].0) == 3;
                if !iodanium && !ring_iodine && !on_hyper && !iodane && !on_iodane && (m.deg(i) != 1 || !matches!(m.el[m.adj[i][0].0], 6 | 5 | 7 | 15 | 16 | 14 | 32 | 50 | 82 | 33 | 51 | 83)) {
                    return None;
                }
            }
            5 | 15 => {}
            // Selenium and tellurium as in sulfides ("(methylselanyl)benzene", "selenane") or
            // selenols; never next to another heteroatom.
            // Also Se–Se chains ("(methyldiselanyl)methane") and Se=O ("(methaneseleninyl)").
            34 | 52 => {
                // C=Se of a selenourea, named by urea_name.
                // C=Se elsewhere is the prefix "selanylidene".
                let seleno_urea = m.el[i] == 34 && m.deg(i) == 1 && m.adj[i][0].1 == 2 && m.chg[i] == 0 && (m.is_c(m.adj[i][0].0) || matches!(m.el[m.adj[i][0].0], 15 | 33));
                if seleno_urea {
                    continue;
                }
                let oxo = m.adj[i].iter().filter(|x| m.el[x.0] == 8 && x.1 == 2 && m.deg(x.0) == 1).count();
                let chain = m.sys_of[i].is_none() && oxo == 0 && (m.adj[i].iter().all(|x| x.1 == 1) || (m.el[i] == 52 && m.deg(i) == 5));
                // Bonds inside a ring system are the ring's ("1,2-benzoselenazol-3(2H)-one").
                // λ⁴ and λ⁶ atoms may carry halogen atoms: "(tribromo-λ⁴-tellanyl)".
                let hyper = chain && m.deg(i) >= 4;
                let p_acyl = |x: usize| m.el[x] == 15 && m.chg[x] == 0 && m.sys_of[x].is_none() && m.deg(x) == 4 && m.adj[x].iter().any(|y| y.1 == 2 && matches!(m.el[y.0], 8 | 16));
                // And R–Se–S–R: "[(phenylsulfanyl)selanyl]".
                let sulfide = |x: usize| m.el[x] == 16 && m.chg[x] == 0 && m.sys_of[x].is_none() && m.deg(x) == 2 && m.adj[x].iter().all(|y| y.1 == 1 && (y.0 == i || m.is_c(y.0)));
                let ok = |x: &(usize, u8)| (x.1 == 1 && (m.is_c(x.0) || (chain && (p_acyl(x.0) || sulfide(x.0))))) || (x.1 == 2 && m.el[x.0] == 8 && m.deg(x.0) == 1) || (chain && x.1 == 1 && m.el[x.0] == m.el[i] && m.sys_of[x.0].is_none()) || (m.sys_of[i].is_some() && m.sys_of[i] == m.sys_of[x.0]) || (hyper && x.1 == 1 && matches!(m.el[x.0], 9 | 17 | 35 | 53)) || (m.sys_of[i].is_none() && m.el[i] == 52 && m.deg(i) == 5 && x.1 == 2 && m.is_c(x.0));
                // –N=Se=O: "(seleninylamino)".
                let n_seleninyl = m.el[i] == 34 && m.chg[i] == 0 && m.deg(i) == 2 && oxo == 1 && m.adj[i].iter().any(|x| x.1 == 2 && m.el[x.0] == 7 && m.sys_of[x.0].is_none());
                // A ring Se⁺: "selenopyran-1-ium" (its bonds are the ring's).
                if ring_cation(m, i) && m.adj[i].iter().all(|x| m.sys_of[x.0].is_some() && m.sys_of[x.0] == m.sys_of[i] || (x.1 == 1 && m.is_c(x.0))) {
                    continue;
                }
                if !n_seleninyl && !chain_bridge(m, i) && (m.chg[i] != 0 || oxo > 2 || (oxo > 0 && m.deg(i) != 2 + oxo) || !m.adj[i].iter().all(ok)) {
                    return None;
                }
            }
            // Si, Ge, Sn, Pb, As, Sb, Bi: single bonds to carbon or halogen atoms only
            // ("trimethyl(phenyl)silane", "chloro(trimethyl)silane", "1,1-dimethylsilinane").
            14 | 32 | 50 | 82 | 33 | 51 | 83 => {
                // Arsine oxides and selenides: As=O, As=Se.
                let as_chalcogen = |x: &(usize, u8)| m.el[i] == 33 && x.1 == 2 && matches!(m.el[x.0], 8 | 16 | 34) && m.deg(x.0) == 1;
                // =SiH₂ on a carbon: "silylidene".
                let silylidene = m.el[i] == 14 && m.deg(i) == 1 && m.adj[i][0].1 == 2 && m.is_c(m.adj[i][0].0) && m.sys_of[i].is_none();
                if m.chg[i] != 0 || (!silylidene && m.adj[i].iter().any(|x| x.1 != 1 && !as_chalcogen(x) && m.sys_of[x.0].is_none_or(|s| Some(s) != m.sys_of[i]))) {
                    return None;
                }
                // Also alkoxy groups ("tert-butyl(ethoxy)di(methyl)silane"), but no Si–O–Si.
                // And R–S: "{[tert-butyl(dimethyl)silyl]sulfanyl}".
                let alkoxy = |o: usize| (m.el[o] == 8 && m.chg[o] == 0 && (m.deg(o) == 1 || (m.deg(o) == 2 && m.adj[o].iter().all(|y| y.0 == i || m.is_c(y.0)))))
                    || (m.el[o] == 16 && m.chg[o] == 0 && m.deg(o) == 2 && m.sys_of[o].is_none() && m.adj[o].iter().all(|y| y.0 == i || m.is_c(y.0)));
                // And chains: Si–Si, Si–O–Si ("hexamethyldisilane", "hexamethyldisiloxane").
                // Also Si–Ge, Si–Sn ("trimethyl(trimethylgermyl)silane"), Si–N ("N-(trimethylsilyl)"),
                // Si–O–N ("[(tert-butyldimethylsilyl)oxy]amino").
                let group14 = |e: u8| matches!(e, 14 | 32 | 50 | 82);
                let amino_n = |j: usize| m.el[j] == 7 && m.chg[j] == 0 && m.adj[j].iter().all(|y| y.1 == 1);
                let oxy_n = |j: usize| m.el[j] == 8 && m.chg[j] == 0 && m.deg(j) == 2 && m.sys_of[j].is_none() && m.adj[j].iter().all(|y| y.0 == i || (m.el[y.0] == 7 && m.chg[y.0] == 0));
                let link = |j: usize| (m.sys_of[i].is_none() && m.sys_of[j].is_none() && (m.el[j] == m.el[i] || chain_bridge(m, j) || (group14(m.el[i]) && group14(m.el[j])))) || (group14(m.el[i]) && (amino_n(j) || oxy_n(j)))
                    // A silyl group on a ring Si or Ge: "1,1-bis(trimethylsilyl)hexasilinane".
                    || (m.sys_of[i].is_some() && m.sys_of[j].is_none() && group14(m.el[i]) && group14(m.el[j]));
                if m.adj[i].iter().any(|x| !m.is_c(x.0) && !as_chalcogen(x) && !matches!(m.el[x.0], 9 | 17 | 35 | 53) && !alkoxy(x.0) && !link(x.0) && m.sys_of[x.0].is_none_or(|s| Some(s) != m.sys_of[i]) && !(m.sys_of[i].is_none() && m.sys_of[x.0].is_some())) {
                    return None;
                }
            }
            _ => return None,
        }
    }
    Some(out)
}

/// The atoms on the far side of `start` (coming from `from`), not crossing `stop`.
fn side(m: &Mol, from: usize, start: usize, stop: &HashSet<usize>) -> Vec<usize> {
    let mut seen: HashSet<usize> = HashSet::from([from, start]);
    let mut out = vec![start];
    let mut k = 0;
    while k < out.len() {
        let u = out[k];
        for &(v, _) in &m.adj[u] {
            if !stop.contains(&v) && seen.insert(v) {
                out.push(v);
            }
        }
        k += 1;
    }
    out
}

fn subscript_number(n: usize) -> String {
    const SUB: [char; 10] = ['₀', '₁', '₂', '₃', '₄', '₅', '₆', '₇', '₈', '₉'];
    n.to_string().chars().map(|c| SUB[c.to_digit(10).unwrap_or(0) as usize]).collect()
}

/// A nuclide such as "¹⁸F": superscript mass number, then an element symbol (unlike the
/// superscript locants of von Baeyer names, "[3.3.1.1³,⁷]").
fn is_nuclide(seg: &str) -> bool {
    let rest = seg.trim_start_matches(|c: char| "⁰¹²³⁴⁵⁶⁷⁸⁹".contains(c));
    rest.len() < seg.len() && rest.starts_with(|c: char| c.is_ascii_uppercase())
}

/// A name that has a nuclide descriptor in it ("[¹⁸F]fluoro").
fn has_nuclide(n: &str) -> bool {
    n.split('[').skip(1).any(|part| part.split(']').next().unwrap_or("").split(',').any(|seg| is_nuclide(seg.rsplit('-').next().unwrap_or(seg))))
}

/// How many labelled atoms of each nuclide ("¹⁸F", "¹³C") a finished name accounts for:
/// "[¹⁸F]" counts one, "[1,2-¹³C₂]" two.
fn nuclides_in_name(name: &str) -> Vec<(String, usize)> {
    const SUB: &str = "₀₁₂₃₄₅₆₇₈₉";
    let mut out: Vec<(String, usize)> = Vec::new();
    let mut rest = name;
    while let Some(i) = rest.find('[') {
        let after = &rest[i + 1..];
        let Some(j) = after.find(']') else { break };
        for seg in after[..j].split(',') {
            let seg = seg.rsplit('-').next().unwrap_or(seg);
            if !is_nuclide(seg) {
                continue;
            }
            let nuc: String = seg.chars().filter(|c| !SUB.contains(*c)).collect();
            let count: String = seg.chars().filter(|c| SUB.contains(*c)).map(|c| char::from(b'0' + SUB.chars().position(|x| x == c).unwrap_or(0) as u8)).collect();
            let n = count.parse().unwrap_or(1);
            match out.iter_mut().find(|x| x.0 == nuc) {
                Some(x) => x.1 += n,
                None => out.push((nuc, n)),
            }
        }
        rest = &after[j..];
    }
    out
}

/// The nuclide descriptor of a labelled atom: "[¹⁸F]".
fn nuclide(el: u8, mass: u16) -> String {
    format!("[{}{}]", crate::elements::superscript_number(mass), crate::elements::symbol(el))
}

thread_local! {
    /// The parent numbering of the last name made: (atoms, their locants). Read by the names
    /// of metal complexes for the κ locants of donor atoms.
    static LAST_NUMBERING: std::cell::RefCell<Option<(Vec<usize>, Vec<String>)>> = const { std::cell::RefCell::new(None) };
    /// How deep the namer is: names made inside another name don't record their numbering.
    static NAME_DEPTH: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    /// The parent's own text in the last name made ("oxirane", "ethan-1-ol").
    static LAST_PARENT: std::cell::RefCell<Option<String>> = const { std::cell::RefCell::new(None) };
}

const SUBSCRIPT: [char; 10] = ['₀', '₁', '₂', '₃', '₄', '₅', '₆', '₇', '₈', '₉'];

/// Hydrogen isotopes drawn on the parent (P-82.2): "2-tridecyl(2-²H₁)oxirane",
/// "trichloro(²H₁)methane". The name is that of the compound without them, with the
/// nuclide descriptor before the parent, and it is kept only if it reads back.
fn hydrogen_isotope_name(d: &Doc) -> Option<String> {
    let hs: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].el == 1 && matches!(d.atoms[i].isotope, 2 | 3) && d.neighbors(i).len() == 1 && d.atoms[i].charge == 0).collect();
    if hs.is_empty() || d.atoms.iter().enumerate().any(|(i, a)| a.isotope != 0 && !hs.contains(&i)) {
        return None;
    }
    let mut u = d.clone();
    u.remove_atoms(&hs.iter().copied().collect());
    let new_index = |old: usize| old - hs.iter().filter(|&&h| h < old).count();
    LAST_PARENT.with(|l| *l.borrow_mut() = None);
    let (name, plain_map) = structure_to_name_raw(&u)?;
    let parent = LAST_PARENT.with(|l| l.borrow_mut().take())?;
    // The labelled atoms take the lowest locants left (P-31.1.4.3.5): numbered as if each
    // carried a fluorine, which comes to the same where nothing else decides the numbering.
    let carriers: Vec<usize> = {
        let mut c: Vec<usize> = hs.iter().map(|&h| new_index(d.neighbors(h)[0])).collect();
        c.sort();
        c.dedup();
        c
    };
    let mut f = u.clone();
    for &x in &carriers {
        if u.atoms[x].el == 6 && u.implicit_h(x) >= 1 {
            let a = f.add_atom(f.atoms[x].pos, 9);
            f.add_bond(x, a, 1, Default::default())?;
        }
    }
    let map = if f.atoms.len() > u.atoms.len() { structure_to_name_raw(&f).map(|x| x.1).filter(|m| carriers.iter().all(|c| m.contains_key(c))).unwrap_or(plain_map) } else { plain_map };
    let name = nest_enclosures(&carbamates(&name));
    let at = name.rfind(&parent)?;
    // Labels outside the parent: in the groups' names ("tris[phenyl(²H₁)methoxy]").
    if hs.iter().any(|&h| !map.contains_key(&new_index(d.neighbors(h)[0]))) {
        return side_isotope_name(d, &hs);
    }
    let mut parts = Vec::new();
    for iso in [2u16, 3] {
        let mut locs: Vec<String> = Vec::new();
        for &h in hs.iter().filter(|&&h| d.atoms[h].isotope == iso) {
            let x = d.neighbors(h)[0];
            locs.push(map.get(&new_index(x))?.clone());
        }
        if locs.is_empty() {
            continue;
        }
        let n = locs.len();
        let sub: String = n.to_string().chars().map(|c| SUBSCRIPT[c as usize - '0' as usize]).collect();
        let nu = format!("{}H{}", crate::elements::superscript_number(iso), sub);
        if map.len() == 1 {
            parts.push(nu);
        } else {
            locs.sort_by(|a, b| natural_locant_cmp(a, b));
            parts.push(format!("{}-{}", locs.join(","), nu));
        }
    }
    let cand = format!("{}({}){}", &name[..at], parts.join(","), &name[at..]);
    let back = name_to_structure(&cand)?;
    crate::names::same_structure(&formats::expand_labels(&back), &formats::expand_labels(d)).then_some(cand)
}

const STAND_INS: [(&str, u8); 4] = [("fluoro", 9), ("chloro", 17), ("bromo", 35), ("iodo", 53)];

/// ²H on atoms of groups: the name with a halogen the drawing doesn't have in their place,
/// each "fluoro(phenyl)methoxy" then written "phenyl(²H₁)methoxy" and "fluoromethyl"
/// "(²H₁)methyl" (P-82.2.1). Only ²H; kept only if it reads back.
fn side_isotope_name(d: &Doc, hs: &[usize]) -> Option<String> {
    if hs.iter().any(|&h| d.atoms[h].isotope != 2) {
        return None;
    }
    let (word, el) = STAND_INS.into_iter().find(|&(_, e)| d.atoms.iter().all(|a| a.el != e))?;
    let mut f = d.clone();
    for &h in hs {
        f.atoms[h].el = el;
        f.atoms[h].isotope = 0;
    }
    // The name before its enclosures are set: ( ) everywhere, then nested again.
    let name = structure_to_name_any(&f)?;
    let cand = nest_enclosures(&carbamates(&stand_in_to_isotope(&name, word)?));
    let back = name_to_structure(&cand)?;
    crate::names::same_structure(&formats::expand_labels(&back), &formats::expand_labels(d)).then_some(cand)
}

/// "fluoro(phenyl)methoxy" → "phenyl(²H₁)methoxy", "difluoromethyl" → "(²H₂)methyl".
fn stand_in_to_isotope(name: &str, word: &str) -> Option<String> {
    let mut out = String::new();
    let mut rest = name;
    let mut any = false;
    while let Some(at) = rest.find(word) {
        let (mut head, tail) = rest.split_at(at);
        let mut count = 1;
        for (k, m) in [(4, "tetra"), (3, "tri"), (2, "di")] {
            if let Some(h) = head.strip_suffix(m) {
                head = h;
                count = k;
                break;
            }
        }
        // A locant before it means the parent: not handled here.
        if head.ends_with('-') && head[..head.len() - 1].ends_with(|c: char| c.is_ascii_digit() || c == '′') {
            return None;
        }
        let after = &tail[word.len()..];
        let sub: String = count.to_string().chars().map(|c| SUBSCRIPT[c as usize - '0' as usize]).collect();
        let desc = format!("(²H{})", sub);
        // "phenyl(fluoro)methoxy" (another language's order): "phenyl(²H₁)methoxy".
        if let (Some(h), Some(a)) = (head.strip_suffix('('), after.strip_prefix(')')) {
            out.push_str(h);
            out.push_str(&desc);
            rest = a;
            any = true;
            continue;
        }
        out.push_str(head);
        if let Some(inner_end) = after.strip_prefix('(').and_then(|a| a.find(')').filter(|&e| !a[..e].contains(['(', '[']))) {
            let inner = &after[1..1 + inner_end];
            out.push_str(inner);
            out.push_str(&desc);
            rest = &after[inner_end + 2..];
        } else if after.starts_with(|c: char| c.is_ascii_lowercase()) {
            // Before the stem the label is on, after the group's other prefixes:
            // "fluoromethoxymethyl" → "methoxy(²H₁)methyl".
            let mut depth = 0i32;
            let mut end = after.len();
            for (k, c) in after.char_indices() {
                match c {
                    '(' | '[' | '{' => depth += 1,
                    ')' | ']' | '}' if depth == 0 => {
                        end = k;
                        break;
                    }
                    ')' | ']' | '}' => depth -= 1,
                    _ => {}
                }
            }
            let seg = &after[..end];
            let stem = ["meth", "eth", "prop", "but", "pent", "hex", "hept", "oct"].iter().filter_map(|w| seg.rfind(w).filter(|&i| !(w == &"eth" && i > 0 && seg[..i].ends_with('m')))).max().unwrap_or(0);
            out.push_str(&after[..stem]);
            out.push_str(&desc);
            rest = &after[stem..];
        } else {
            return None;
        }
        any = true;
    }
    out.push_str(rest);
    any.then_some(out)
}

/// The reverse: "phenyl(²H₁)methoxy" → "fluoro(phenyl)methoxy", with the stand-in turned back
/// into ²H once read.
fn read_side_isotopes(name: &str) -> Option<String> {
    let (word, el) = STAND_INS.into_iter().find(|(w, _)| !name.to_lowercase().contains(w))?;
    let mut out = String::new();
    let mut rest = name;
    while let Some(at) = rest.find("(²H") {
        let close = at + rest[at..].find(')')?;
        let digits: String = rest[at + "(²H".len()..close].chars().filter_map(|c| SUBSCRIPT.iter().position(|x| *x == c)).map(|i| char::from(b'0' + i as u8)).collect();
        let count: usize = if digits.is_empty() { 1 } else { digits.parse().ok()? };
        let mult = ["", "", "di", "tri", "tetra"].get(count)?;
        let head = &rest[..at];
        let start = head.rfind(|c: char| !c.is_alphabetic()).map_or(0, |k| k + head[k..].chars().next().map_or(1, |c| c.len_utf8()));
        let inner = &head[start..];
        out.push_str(&head[..start]);
        if inner.is_empty() {
            out.push_str(&format!("{}{}", mult, word));
        } else {
            out.push_str(&format!("{}{}({})", mult, word, inner));
        }
        rest = &rest[close + 1..];
    }
    out.push_str(rest);
    let smi = name_to_smiles(&out)?;
    let mut d = formats::parse_smiles(&smi).ok()?;
    let xs: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].el == el).collect();
    if xs.is_empty() {
        return None;
    }
    for i in xs {
        d.atoms[i].el = 1;
        d.atoms[i].isotope = 2;
    }
    Some(formats::write_smiles(&d))
}

/// Locants in order: "2" before "10", "1" before "1′".
fn natural_locant_cmp(a: &str, b: &str) -> std::cmp::Ordering {
    let num = |s: &str| s.chars().take_while(|c| c.is_ascii_digit()).collect::<String>().parse::<u32>().unwrap_or(0);
    num(a).cmp(&num(b)).then(a.cmp(b))
}

/// Reads "2-tridecyl(2-²H₁)oxirane": the name without the descriptor, numbered as this namer
/// numbers it, with the hydrogen isotopes put on the atoms of those locants.
fn read_hydrogen_isotopes(name: &str) -> Option<String> {
    let mut found = None;
    let mut k = 0;
    while let Some(o) = name[k..].find('(').map(|x| x + k) {
        let close = o + name[o..].find(')')?;
        let inner = &name[o + 1..close];
        if inner.contains("²H") || inner.contains("³H") {
            found = Some((o, close, inner.to_string()));
            break;
        }
        k = o + 1;
    }
    let (o, close, inner) = found?;
    let base = format!("{}{}", &name[..o], &name[close + 1..]);
    let smi = name_to_smiles(&base)?;
    let b = formats::parse_smiles(&smi).ok()?;
    let (_, map) = structure_to_name_raw(&b)?;
    let mut d = b.clone();
    // Parts: "2-²H₁", "1,1-²H₂", "²H₁", joined by commas: "1-²H₁,2-³H₁".
    let mut rest = inner.as_str();
    while !rest.is_empty() {
        let (p, isotope, len) = [("²H", 2u16), ("³H", 3)].iter().filter_map(|&(w, iso)| rest.find(w).map(|p| (p, iso, w.len()))).min_by_key(|x| x.0)?;
        let locs_txt = rest[..p].trim_end_matches('-');
        let after = &rest[p + len..];
        let digits: String = after.chars().take_while(|c| SUBSCRIPT.contains(c)).collect();
        let n: usize = if digits.is_empty() { 1 } else { digits.chars().map(|c| char::from(b'0' + SUBSCRIPT.iter().position(|x| *x == c).unwrap_or(0) as u8)).collect::<String>().parse().ok()? };
        rest = after[digits.len()..].trim_start_matches(',');
        let atoms: Vec<usize> = if locs_txt.is_empty() {
            if map.len() != 1 {
                return None;
            }
            vec![*map.keys().next()?; n]
        } else {
            let locs: Vec<&str> = locs_txt.split(',').collect();
            if locs.len() != n {
                return None;
            }
            locs.iter().map(|l| map.iter().find(|(_, v)| v.as_str() == *l).map(|(k, _)| *k)).collect::<Option<_>>()?
        };
        for x in atoms {
            if d.implicit_h(x) < 1 {
                return None;
            }
            let h = d.add_atom(d.atoms[x].pos, 1);
            d.atoms[h].isotope = isotope;
            d.add_bond(x, h, 1, Default::default())?;
        }
    }
    Some(formats::write_smiles(&d))
}

/// A name with every enclosing pair written ( ) (before `nest_enclosures`) and the locant of
/// each parent atom, for a structure with no isotope labels.
pub(crate) fn structure_to_name_raw(d: &Doc) -> Option<(String, std::collections::HashMap<usize, String>)> {
    if d.atoms.iter().any(|a| a.isotope != 0) {
        return None;
    }
    LAST_NUMBERING.with(|l| *l.borrow_mut() = None);
    let name = structure_to_name_any(d)?;
    let map = LAST_NUMBERING.with(|l| l.borrow_mut().take()).map(|(a, l)| a.into_iter().zip(l).collect()).unwrap_or_default();
    Some((name, map))
}

/// A name for a drawn structure, or None when it is outside what this namer handles.
/// Isotope-labelled atoms are named where they are a one-atom group ("2-[¹⁸F]fluoroethyl");
/// a labelled atom anywhere else (in the parent chain or ring, or in the main group) isn't
/// handled yet, and then there is no name rather than a name that leaves the label out.
pub fn structure_to_name(d: &Doc) -> Option<String> {
    if let Some(n) = hydrogen_isotope_name(d) {
        return Some(n);
    }
    let name = structure_to_name_any(d)?;
    // Every labelled atom must be accounted for in the name: otherwise (a label in the main
    // group, or one a multiplied prefix such as "di[¹⁸F]fluoro" would hide) there is no name
    // rather than one that leaves a label out.
    let mut need: Vec<(String, usize)> = Vec::new();
    for a in d.atoms.iter().filter(|a| a.isotope != 0) {
        let nu = format!("{}{}", crate::elements::superscript_number(a.isotope), crate::elements::symbol(a.el));
        match need.iter_mut().find(|x| x.0 == nu) {
            Some(x) => x.1 += 1,
            None => need.push((nu, 1)),
        }
    }
    let mut got = nuclides_in_name(&name);
    need.sort();
    got.sort();
    if need != got || need.iter().any(|(nu, _)| ["di", "tri", "tetra"].iter().any(|mlt| name.contains(&format!("{}[{}", mlt, nu)))) {
        return None;
    }
    Some(nest_enclosures(&carbamates(&name)))
}

/// As `structure_to_name`, with every enclosing mark still ( ), and a change to the text made
/// before the marks are set: the ferrocene names drop their locants this way.
pub fn structure_to_name_with(d: &Doc, change: impl Fn(String) -> String) -> Option<String> {
    let name = structure_to_name_any(d)?;
    if d.atoms.iter().any(|a| a.isotope != 0) {
        return None;
    }
    Some(nest_enclosures(&change(carbamates(&name))))
}

/// Esters and the acid of carbamic acid by its retained name (P-66.1.1.4.3): "tert-butyl
/// (2-hydroxyethyl)carbamate", "methyl dimethylcarbamate", not "…aminoformate". The name is
/// still written with ( ) only.
fn carbamates(name: &str) -> String {
    for (form, carb) in [("formate", "carbamate"), ("formic acid", "carbamic acid")] {
        let Some(head) = name.strip_suffix(form) else { continue };
        if let Some(before) = head.strip_suffix("amino") {
            if before.is_empty() || before.ends_with(' ') {
                return format!("{}{}", before, carb);
            }
        }
        let Some(h) = head.strip_suffix(')') else { continue };
        // The "(" that the last ")" closes.
        let mut level = 0;
        let mut open = None;
        for (k, c) in h.char_indices().rev() {
            match c {
                ')' => level += 1,
                '(' if level == 0 => {
                    open = Some(k);
                    break;
                }
                '(' => level -= 1,
                _ => {}
            }
        }
        let Some(o) = open else { continue };
        let (before, inner) = (&h[..o], &h[o + 1..]);
        if !(before.is_empty() || before.ends_with(' ')) {
            continue;
        }
        if let Some(x) = inner.strip_suffix("amino") {
            if !x.is_empty() && !x.ends_with('-') {
                return format!("{}{}{}", before, x, carb);
            }
        }
    }
    name.to_string()
}

/// Enclosing marks in IUPAC nesting order (P-16.5.4): the innermost pair is ( ), then [ ],
/// then { }, then ( ) again: "3-[4-(2-fluoroethoxy)phenyl]". The namer writes every pair as
/// ( ); this sets each one by how deep it encloses others. Square brackets that are part of
/// a descriptor (nuclides "[¹⁸F]", von Baeyer and spiro "[2.2.1]") are left as they are and
/// don't count as a level.
pub(crate) fn nest_enclosures(name: &str) -> String {
    let ch: Vec<char> = name.chars().collect();
    let mut out = ch.clone();
    // Open parentheses: (position, deepest level found inside so far).
    let mut stack: Vec<(usize, usize)> = Vec::new();
    let mut i = 0;
    while i < ch.len() {
        match ch[i] {
            '[' => {
                // Skip the descriptor.
                while i < ch.len() && ch[i] != ']' {
                    i += 1;
                }
            }
            '(' => stack.push((i, 0)),
            ')' => {
                if let Some((open, inner)) = stack.pop() {
                    let level = inner + 1;
                    let (o, c) = match level % 3 {
                        1 => ('(', ')'),
                        2 => ('[', ']'),
                        _ => ('{', '}'),
                    };
                    out[open] = o;
                    out[i] = c;
                    if let Some(top) = stack.last_mut() {
                        top.1 = top.1.max(level);
                    }
                }
            }
            _ => {}
        }
        i += 1;
    }
    out.into_iter().collect()
}

/// The tertiary amine N's of a structure: N with three carbons by single bonds, not next to a
/// C=O, C=S or C=N, outside rings.
fn tertiary_amines(d: &Doc) -> Vec<usize> {
    let rings = crate::chem::sssr(d);
    (0..d.atoms.len())
        .filter(|&i| {
            let a = &d.atoms[i];
            let nb = d.neighbors(i);
            a.el == 7 && a.charge == 0 && nb.len() == 3 && !rings.iter().any(|r| r.contains(&i))
                && d.bonds.iter().filter(|b| b.a == i || b.b == i).all(|b| b.order == 1)
                && nb.iter().all(|&c| d.atoms[c].el == 6 && !d.bonds.iter().any(|b| (b.a == c || b.b == c) && b.order == 2 && matches!(d.atoms[b.other(c)].el, 7 | 8 | 16)))
        })
        .collect()
}

/// An amine oxide R₃N⁺–O⁻: "N,N-dimethyl-1-phenylmethanamine N-oxide" (P-74.2.1.1), the amine
/// named, when it is the only tertiary amine; also when another group is the main one
/// ("4-{[dimethylamino]methyl}phenol N-oxide"): the functional class name is the usual one.
fn amine_oxide_name(d: &Doc) -> Option<String> {
    let oxides: Vec<(usize, usize)> = (0..d.atoms.len())
        .filter(|&i| d.atoms[i].el == 7 && d.atoms[i].charge == 1 && d.neighbors(i).len() == 4)
        .filter_map(|i| {
            let o = d.neighbors(i).into_iter().find(|&o| d.atoms[o].el == 8 && d.atoms[o].charge == -1 && d.neighbors(o).len() == 1)?;
            Some((i, o))
        })
        .collect();
    let [(n, o)] = oxides[..] else { return None };
    let mut amine = d.clone();
    amine.atoms[n].charge = 0;
    let keep: std::collections::BTreeSet<usize> = (0..d.atoms.len()).filter(|&i| i != o).collect();
    let amine = amine.extract(&crate::doc::Selection { atoms: keep, ..Default::default() });
    if tertiary_amines(&amine).len() != 1 {
        return None;
    }
    let name = structure_to_name_any(&amine)?;
    Some(format!("{} N-oxide", name))
}

/// Diazonium ions R–N⁺≡N (P-73.3.1): "benzenediazonium", "4-methylbenzene-1-diazonium". The
/// name is that of the sulfonic acid with "diazonium" for "sulfonic acid", which has the same
/// numbering (both are suffixes of one attached group).
fn diazonium_name(d: &Doc) -> Option<String> {
    let sites: Vec<(usize, usize)> = (0..d.atoms.len())
        .filter(|&i| d.atoms[i].el == 7 && d.atoms[i].charge == 1 && d.neighbors(i).len() == 2)
        .filter_map(|i| {
            let t = d.neighbors(i).into_iter().find(|&t| d.atoms[t].el == 7 && d.atoms[t].charge == 0 && d.neighbors(t).len() == 1 && d.find_bond(i, t).is_some_and(|b| d.bonds[b].order == 3))?;
            let c = d.neighbors(i).into_iter().find(|&c| c != t)?;
            (d.atoms[c].el == 6 && d.find_bond(i, c).is_some_and(|b| d.bonds[b].order == 1)).then_some((i, t))
        })
        .collect();
    let [(n, t)] = sites[..] else { return None };
    if d.atoms.iter().any(|a| a.el == 16) {
        return None;
    }
    let mut acid = d.clone();
    acid.atoms[n].el = 16;
    acid.atoms[n].charge = 0;
    acid.atoms[t].el = 8;
    if let Some(b) = acid.find_bond(n, t) {
        acid.bonds[b].order = 2;
    }
    let pos = acid.atoms[n].pos;
    let o1 = acid.add_atom(pos, 8);
    acid.add_bond(n, o1, 2, Default::default())?;
    let o2 = acid.add_atom(pos, 8);
    acid.add_bond(n, o2, 1, Default::default())?;
    let name = structure_to_name_any(&acid)?;
    let head = name.strip_suffix("sulfonic acid")?;
    if head.contains("sulfon") {
        return None;
    }
    Some(format!("{}diazonium", head))
}

/// Whether atom `i` lies on a ring: two of its neighbours are joined without it.
fn doc_in_ring(d: &Doc, i: usize) -> bool {
    let nb = d.neighbors(i);
    for (k, &s) in nb.iter().enumerate() {
        let mut seen = vec![false; d.atoms.len()];
        seen[i] = true;
        seen[s] = true;
        let mut stack = vec![s];
        while let Some(x) = stack.pop() {
            for y in d.neighbors(x) {
                if y == i && x != s {
                    continue;
                }
                if !seen[y] {
                    if nb[k + 1..].contains(&y) {
                        return true;
                    }
                    seen[y] = true;
                    stack.push(y);
                }
            }
        }
    }
    false
}

/// Ring N⁻ of an azolide (P-72.2.2.2): "5-phenyl-1H-tetrazol-1-ide", "1H-1,2,4-triazol-1-ide".
/// The name is that of the NH compound, with "-1-ide" on the ring name whose indicated
/// hydrogen it was, and it is kept only if it reads back.
fn ring_ide_name(d: &Doc) -> Option<String> {
    let sites: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].el == 7 && d.atoms[i].charge == -1 && d.atoms[i].label.is_none() && d.neighbors(i).len() == 2 && d.bond_order_sum(i) == 2 && doc_in_ring(d, i)).collect();
    let [n] = sites[..] else { return None };
    ring_ide_plain(d, n).or_else(|| ring_ide_with_cation_group(d, n))
}

/// The atoms of the ring system holding `n`: all atoms joined to it through ring bonds.
fn doc_ring_system(d: &Doc, n: usize) -> Vec<usize> {
    let rings = chem::sssr(d);
    let mut sys: Vec<usize> = vec![n];
    loop {
        let before = sys.len();
        for r in &rings {
            if r.iter().any(|a| sys.contains(a)) {
                for &a in r {
                    if !sys.contains(&a) {
                        sys.push(a);
                    }
                }
            }
        }
        if sys.len() == before {
            return sys;
        }
    }
}

/// A ring N⁻ anion with one group that holds a ring cation, which the NH compound would
/// take as its parent: "3-(4-azido-2-oxido-1,2,5-oxadiazol-2-ium-3-yl)-1H-1,2,4-triazol-1-ide".
/// The anion ring is named with a methyl in the group's place, and the group's prefix comes
/// from a benzoate (an anion, so the cation stays a prefix there too).
fn ring_ide_with_cation_group(d: &Doc, n: usize) -> Option<String> {
    let sys = doc_ring_system(d, n);
    let out: Vec<(usize, usize)> = sys.iter().flat_map(|&r| d.neighbors(r).into_iter().filter(|x| !sys.contains(x)).map(move |x| (r, x))).collect();
    let [(r, g)] = out[..] else { return None };
    let mut group = vec![g];
    let mut k = 0;
    while k < group.len() {
        for y in d.neighbors(group[k]) {
            if y != r && !group.contains(&y) {
                group.push(y);
            }
        }
        k += 1;
    }
    if !group.iter().any(|&i| d.atoms[i].charge > 0) || d.find_bond(r, g).is_none_or(|b| d.bonds[b].order != 1) {
        return None;
    }
    let pick = |atoms: &[usize]| -> (Doc, std::collections::HashMap<usize, usize>) {
        let mut c = Doc::default();
        let mut map = std::collections::HashMap::new();
        for &a in atoms {
            map.insert(a, c.atoms.len());
            c.atoms.push(d.atoms[a].clone());
        }
        for b in &d.bonds {
            if let (Some(&x), Some(&y)) = (map.get(&b.a), map.get(&b.b)) {
                let mut nb = b.clone();
                nb.a = x;
                nb.b = y;
                nb.stereo = Default::default();
                c.bonds.push(nb);
            }
        }
        (c, map)
    };
    // The ring with a methyl for the group.
    let (mut ring, rmap) = pick(&sys);
    let me = ring.add_atom(Default::default(), 6);
    ring.add_bond(rmap[&r], me, 1, Default::default())?;
    let ring_name = ring_ide_plain(&ring, rmap[&n])?;
    if ring_name.matches("methyl").count() != 1 {
        return None;
    }
    // The group on a benzoate, para to the carboxylate.
    let mut host = formats::parse_smiles("C1=CC=C(C=C1)C(=O)[O-]").ok()?;
    let base = host.atoms.len();
    let (gd, gmap) = pick(&group);
    for a in gd.atoms {
        host.atoms.push(a);
    }
    for mut b in gd.bonds {
        b.a += base;
        b.b += base;
        host.bonds.push(b);
    }
    host.add_bond(0, base + gmap[&g], 1, Default::default())?;
    let hname = structure_to_name_any(&host)?;
    let p = hname.strip_suffix("benzoate")?.strip_prefix("4-")?;
    let p = if p.starts_with(['(', '[', '{']) { p.to_string() } else { format!("({})", p) };
    let at = ring_name.find("methyl")?;
    let cand = format!("{}{}{}", &ring_name[..at], p, &ring_name[at + "methyl".len()..]);
    let back = name_to_structure(&cand)?;
    crate::names::same_structure(&formats::expand_labels(&back), &formats::expand_labels(d)).then_some(cand)
}

/// The ring N⁻ name made from the NH compound's own name.
fn ring_ide_plain(d: &Doc, n: usize) -> Option<String> {
    let mut nh = d.clone();
    nh.atoms[n].charge = 0;
    let name = structure_to_name_any(&nh)?;
    // "…-5-ium-4-ide" on a ring cation; "…tetrazol-2-ide" otherwise.
    let head = if name.ends_with("-ium") { name.as_str() } else { name.strip_suffix('e')? };
    // The indicated hydrogen of the parent ring: the last "kH-" outside any enclosure.
    let mut depth = 0i32;
    let mut at = None;
    let b = head.as_bytes();
    for k in 0..b.len() {
        match b[k] {
            b'(' | b'[' | b'{' => depth += 1,
            b')' | b']' | b'}' => depth -= 1,
            b'H' if depth == 0 && k > 0 && b[k - 1].is_ascii_digit() && b.get(k + 1) == Some(&b'-') => at = Some(k),
            _ => {}
        }
    }
    let digits: String = match at {
        Some(at) => head[..at].chars().rev().take_while(|c| c.is_ascii_digit()).collect::<Vec<_>>().into_iter().rev().collect(),
        // No indicated hydrogen (a von Baeyer name with a ring cation): the N's own locant,
        // "…-pentaen-6-ium-7-ide".
        // (Only there: a named ring gets its olate or other resonance form's name instead,
        // "…-1,2,3-oxadiazol-3-ium-5-olate".)
        None if name.ends_with("-ium") && name.contains("cyclo[") => {
            let (_, map) = structure_to_name_raw(&nh)?;
            let l = map.get(&n)?.clone();
            if !l.chars().all(|c| c.is_ascii_digit()) {
                return None;
            }
            l
        }
        None => return None,
    };
    let cand = format!("{}-{}-ide", head, digits);
    let back = name_to_structure(&cand)?;
    crate::names::same_structure(&formats::expand_labels(&back), &formats::expand_labels(d)).then_some(cand)
}

/// Thioic S-acids R–C(=O)–SH (P-65.1.5.1): "benzenecarbothioic S-acid", "ethanethioic S-acid".
/// Named as the carboxylic acid, with the endings changed; kept only if it reads back.
fn thioic_acid_name(d: &Doc) -> Option<String> {
    let sites: Vec<usize> = (0..d.atoms.len())
        .filter(|&s| d.atoms[s].el == 16 && d.atoms[s].charge == 0 && d.atoms[s].label.is_none() && d.neighbors(s).len() == 1 && d.implicit_h(s) == 1)
        .filter(|&s| {
            let c = d.neighbors(s)[0];
            d.atoms[c].el == 6 && d.neighbors(c).into_iter().any(|o| d.atoms[o].el == 8 && d.find_bond(c, o).is_some_and(|b| d.bonds[b].order == 2))
        })
        .collect();
    let [sx] = sites[..] else { return None };
    let mut acid = d.clone();
    acid.atoms[sx].el = 8;
    let name = structure_to_name_any(&acid)?;
    if name.matches("acid").count() != 1 {
        return None;
    }
    let cand = if let Some(h) = name.strip_suffix("acetic acid") {
        format!("{}ethanethioic S-acid", h)
    } else if let Some(h) = name.strip_suffix("benzoic acid") {
        format!("{}benzenecarbothioic S-acid", h)
    } else if let Some(h) = name.strip_suffix("formic acid") {
        format!("{}methanethioic S-acid", h)
    } else if let Some(h) = name.strip_suffix("carboxylic acid") {
        format!("{}carbothioic S-acid", h)
    } else if let Some(h) = name.strip_suffix("oic acid") {
        // The "e" comes back before a consonant: "pentanethioic", "hex-2-enethioic".
        format!("{}{}thioic S-acid", h, if h.ends_with('n') { "e" } else { "" })
    } else {
        return None;
    };
    let back = name_to_structure(&cand)?;
    crate::names::same_structure(&formats::expand_labels(&back), &formats::expand_labels(d)).then_some(cand)
}

/// Reads "…thioic S-acid" as the carboxylic acid with S for its OH.
fn read_thioic_acid(name: &str) -> Option<String> {
    let low = name.to_lowercase();
    let head_len = low.strip_suffix("thioic s-acid")?.len();
    let head = &name[..head_len];
    let acid = if let Some(h) = head.strip_suffix("ethane").filter(|h| h.is_empty() || h.ends_with(|c: char| !c.is_ascii_alphabetic()) || h.ends_with("chloro") || h.ends_with("fluoro") || h.ends_with("bromo") || h.ends_with("iodo") || h.ends_with("yl") || h.ends_with("oxy") || h.ends_with("amino")) {
        format!("{}acetic acid", h)
    } else if let Some(h) = head.strip_suffix("benzenecarbo") {
        format!("{}benzoic acid", h)
    } else if let Some(h) = head.strip_suffix("methane").filter(|h| h.is_empty()) {
        format!("{}formic acid", h)
    } else if let Some(h) = head.strip_suffix("carbo") {
        format!("{}carboxylic acid", h)
    } else {
        format!("{}oic acid", head.strip_suffix("ne").map_or(head.to_string(), |h| format!("{}n", h)))
    };
    let smi = name_to_smiles(&acid)?;
    let mut d = formats::parse_smiles(&smi).ok()?;
    let oh: Vec<usize> = (0..d.atoms.len())
        .filter(|&o| d.atoms[o].el == 8 && d.atoms[o].charge == 0 && d.neighbors(o).len() == 1 && d.implicit_h(o) == 1)
        .filter(|&o| {
            let c = d.neighbors(o)[0];
            d.atoms[c].el == 6 && d.neighbors(c).into_iter().any(|x| x != o && d.atoms[x].el == 8 && d.find_bond(c, x).is_some_and(|b| d.bonds[b].order == 2))
        })
        .collect();
    let [o] = oh[..] else { return None };
    d.atoms[o].el = 16;
    Some(formats::write_smiles(&d))
}

fn structure_to_name_any(d: &Doc) -> Option<String> {
    if let Some(n) = thioic_acid_name(d) {
        return Some(n);
    }
    if let Some(n) = amine_oxide_name(d) {
        return Some(n);
    }
    if let Some(n) = diazonium_name(d) {
        return Some(n);
    }
    NAME_DEPTH.with(|c| c.set(c.get() + 1));
    let r = structure_to_name_core(d);
    NAME_DEPTH.with(|c| c.set(c.get() - 1));
    // A ring N⁻ that the namer has no other name for: "1H-1,2,4-triazol-1-ide".
    r.or_else(|| ring_ide_name(d))
}

/// The namer itself, for one molecule; the numbering of the outermost name is recorded.
fn structure_to_name_core(d: &Doc) -> Option<String> {
    if d.atoms.len() > 250 || d.fragments().len() != 1 {
        return None;
    }
    let m = Mol::new(d)?;
    if !m.el.iter().any(|&e| e == 6) {
        return None;
    }
    // No name for a structure with an impossible valence: carbon with more than four bonds,
    // neutral boron with more than three (a drawn N→B or O→B dative bond).
    let bonds = |i: usize| m.adj[i].iter().map(|x| x.1 as i32).sum::<i32>();
    // Also neutral N with four bonds unless one is N=O (the old nitro drawing).
    let n_oxo = |i: usize| m.adj[i].iter().any(|x| x.1 == 2 && m.el[x.0] == 8);
    if (0..m.el.len()).any(|i| (m.el[i] == 6 && bonds(i) > 4) || (m.el[i] == 5 && m.chg[i] == 0 && bonds(i) > 3) || (m.el[i] == 7 && m.chg[i] == 0 && bonds(i) > 3 && !n_oxo(i))) {
        return None;
    }
    let groups = find_groups(&m)?;
    // Anions come before cations ("2-azaniumylacetate"), cations before the rest (P-41).
    let anion = |g: &Group| match g.kind {
        Fg::Acid => m.chg[g.atoms[1]] < 0,
        Fg::SulfonicAcid => m.chg[g.atoms[3]] < 0,
        Fg::Olate => true,
        _ => false,
    };
    // Among anions, the one from the senior acid: carboxylate, sulfonate, then olate.
    let anion_rank = |k: Fg| match k {
        Fg::Acid => 3,
        Fg::SulfonicAcid => 2,
        _ => 1,
    };
    let principal = groups.iter().filter(|g| anion(g)).map(|g| g.kind).max_by_key(|&k| anion_rank(k)).or_else(|| groups.iter().map(|g| g.kind).max());
    let desc = crate::cip::descriptors(d);
    // Ring cations: N⁺ in a named ring system ("1-methylpyridin-1-ium", "1H-imidazol-3-ium").
    let ium_atoms: Vec<usize> = (0..m.el.len()).filter(|&i| ring_cation(&m, i)).collect();
    let mut ium_systems: Vec<usize> = ium_atoms.iter().filter_map(|&i| m.sys_of[i]).collect::<HashSet<_>>().into_iter().collect();
    ium_systems.sort();
    // An anion is senior to the ring cations: they are then named as groups
    // ("3-(pyridin-1-ium-1-yl)propane-1-sulfonate").
    let has_anion = groups.iter().any(anion);
    // Olates on the ring cation's own ring: both charges in the parent's name
    // ("1-methylpyridin-1-ium-3-olate", the sydnones).
    let on_ium = |g: &Group, si: usize| m.sys_of[g.c] == Some(si) || (g.kind == Fg::Acid && m.adj[g.c].iter().any(|y| m.sys_of[y.0] == Some(si)));
    let mut anion_kinds: Vec<Fg> = groups.iter().filter(|g| anion(g)).map(|g| g.kind).collect();
    anion_kinds.sort();
    anion_kinds.dedup();
    if has_anion && ium_systems.len() == 1 && anion_kinds.len() == 1 && groups.iter().filter(|g| anion(g)).all(|g| on_ium(g, ium_systems[0])) {
        let kind = anion_kinds[0];
        let namer = Namer { m: &m, groups: &groups, principal: Some(kind), desc: &desc, main_ester: None, ium: Some(ium_systems[0]) };
        if let Some(n) = namer.name() {
            return Some(n);
        }
    }
    if !has_anion && ium_systems.len() > 1 {
        // Several ring cations: the parent is one of them, the larger, the others its groups.
        let mut best: Option<(std::cmp::Reverse<usize>, String)> = None;
        for &si in &ium_systems {
            let namer = Namer { m: &m, groups: &groups, principal: None, desc: &desc, main_ester: None, ium: Some(si) };
            if let Some(n) = namer.name() {
                let key = (std::cmp::Reverse(m.systems[si].atoms.len()), n);
                if best.as_ref().is_none_or(|b| key < *b) {
                    best = Some(key);
                }
            }
        }
        return best.map(|b| b.1);
    }
    let ium = if has_anion { None } else { ium_systems.first().copied() };
    let principal = if ium.is_some() { None } else { principal };
    let namer = Namer { m: &m, groups: &groups, principal, desc: &desc, main_ester: None, ium };
    // Esters of phosphoric acid, below carboxylic and sulfonic esters (P-41, P-67.1.3.1):
    // "triethyl phosphate", "diethyl hydrogen phosphate", "bis[phenyl(thiophen-2-yl)methyl] phosphate".
    // Phosphonic acids are acids, senior to all esters.
    if ium.is_none() && !has_anion && principal.is_none_or(|k| k < Fg::SulfonicAcid) {
        if let Some(n) = phosphate_ester_name(&m, &namer).filter(|n| principal.is_none_or(|k| k < Fg::SulfonicEster) || n.ends_with(" acid")) {
            return Some(n);
        }
        if let Some(n) = sulfate_ester_name(&m, &namer).filter(|_| principal.is_none_or(|k| k < Fg::SulfonicEster)) {
            return Some(n);
        }
    }
    // An N⁻ outside rings with no other anion: the parent is "azanide" (P-72.2.2.2),
    // "bis(trifluoromethanesulfonyl)azanide", "(trifluoromethanesulfonyl)azanide".
    if !has_anion {
        let azanide: Vec<usize> = (0..m.el.len()).filter(|&i| m.el[i] == 7 && m.chg[i] == -1 && m.sys_of[i].is_none() && (1..=2).contains(&m.deg(i)) && m.adj[i].iter().all(|y| y.1 == 1 && (m.chg[y.0] == 0 || ring_cation(&m, y.0)))).collect();
        // Also B⁻ with four single bonds: "trifluoro(phenyl)boranuide" (P-72.3).
        let boranuide: Vec<usize> = (0..m.el.len()).filter(|&i| m.el[i] == 5 && m.chg[i] == -1 && m.sys_of[i].is_none() && m.deg(i) == 4 && m.adj[i].iter().all(|y| y.1 == 1 && m.chg[y.0] == 0)).collect();
        let single = match (&azanide[..], &boranuide[..]) {
            ([p], []) => Some((*p, "azanide")),
            ([], [p]) => Some((*p, "boranuide")),
            _ => None,
        };
        if let Some((p, word)) = single {
            if (0..m.el.len()).all(|i| i == p || m.chg[i] >= 0) {
                let blocked = HashSet::from([p]);
                let mut names = Vec::new();
                for &(x, _) in &m.adj[p] {
                    names.push(namer.sub_name(p, x, &blocked)?);
                }
                return Some(format!("{}{}", mononuclear(&names), word));
            }
        }
    }
    // Onium ions: "(4-…phenyl)triphenylphosphonium", "tetramethylammonium".
    // An anion is senior: "(trimethylazaniumyl)acetate".
    // Also alkoxy groups on P⁺: "triethoxy(…)phosphonium".
    let p_alkoxy = |i: usize, x: usize| m.el[i] == 15 && m.el[x] == 8 && m.chg[x] == 0 && m.deg(x) == 2 && m.sys_of[x].is_none() && m.adj[x].iter().all(|y| y.0 == i || m.is_c(y.0));
    if let Some(p) = (0..m.el.len()).find(|&i| m.chg[i] == 1 && ((matches!(m.el[i], 7 | 15) && m.deg(i) == 4) || (matches!(m.el[i], 15 | 16) && m.deg(i) == 3) || (m.el[i] == 53 && m.deg(i) == 2)) && m.sys_of[i].is_none() && m.adj[i].iter().all(|x| m.is_c(x.0) || p_alkoxy(i, x.0))) {
        if !has_anion && (principal.is_none() || principal == Some(Fg::Amine) || m.sys_of[p].is_none()) {
            let blocked = HashSet::from([p]);
            let mut prefixes = Vec::new();
            for &(x, _) in &m.adj[p] {
                prefixes.push(("1".to_string(), namer.sub_name(p, x, &blocked)?));
            }
            // "dimethyl(2-oxo-2-phenylethyl)sulfanium" (P-73.1.1.2).
            // "triphenylphosphanium" (P–H), "diphenyliodanium".
            let base = match m.el[p] {
                15 if m.deg(p) == 3 => "phosphanium",
                15 => "phosphonium",
                16 => "sulfanium",
                53 => "iodanium",
                _ => "ammonium",
            };
            return Some(format!("{}{}", assemble_list_with(&prefixes, true, false), base));
        }
    }
    // An N⁺ outside rings with an O on it: "butoxy(methyl)azanium", "(benzyloxy)azanium".
    if !has_anion && ium.is_none() {
        let oxy: Vec<usize> = (0..m.el.len()).filter(|&i| oxy_azanium(&m, i)).collect();
        let others = (0..m.el.len()).any(|i| m.chg[i] > 0 && !oxy.contains(&i) && !m.in_azide(i));
        if let ([p], false) = (&oxy[..], others) {
            let blocked = HashSet::from([*p]);
            let mut names = Vec::new();
            for &(x, _) in &m.adj[*p] {
                names.push(namer.sub_name(*p, x, &blocked)?);
            }
            return Some(format!("{}azanium", mononuclear(&names)));
        }
    }
    // Iminium ions, R₂C=N⁺R₂ with the N outside rings: "[amino(ethylsulfanyl)methylidene]azanium",
    // "[…-ylidene]di(propyl)azanium" (P-73.1.1.2). An anion is senior.
    if !has_anion && ium.is_none() {
        let iminium: Vec<usize> = (0..m.el.len())
            .filter(|&i| m.el[i] == 7 && m.chg[i] == 1 && m.sys_of[i].is_none() && m.adj[i].iter().filter(|x| x.1 == 2 && m.is_c(x.0)).count() == 1 && m.adj[i].iter().all(|x| m.is_c(x.0) && x.1 <= 2))
            // Not a guanidinium ion's =NH₂⁺ (named by guanidine_name).
            .filter(|&i| m.deg(i) > 1 || m.adj[i].iter().filter(|x| x.1 == 2).all(|x| m.sys_of[x.0].is_some() || m.adj[x.0].iter().filter(|y| y.0 != i && m.el[y.0] == 7 && y.1 == 1 && m.chg[y.0] == 0).count() < 2))
            .collect();
        // (An azide's N⁺ is no other cation.)
        let others = (0..m.el.len()).any(|i| m.chg[i] > 0 && !iminium.contains(&i) && !m.in_azide(i) && !(m.el[i] == 7 && m.adj[i].iter().any(|x| x.1 == 2 && m.el[x.0] == 8)));
        if let ([p], false) = (&iminium[..], others) {
            let blocked = HashSet::from([*p]);
            let mut names = Vec::new();
            for &(x, _) in &m.adj[*p] {
                names.push(namer.sub_name(*p, x, &blocked)?);
            }
            return Some(format!("{}azanium", mononuclear(&names)));
        }
    }
    // Phosphines and phosphine oxides with no other main group: "triphenylphosphine",
    // "triphenylphosphine oxide". Not with a ring cation, which is senior.
    if principal.is_none() && ium.is_none() {
        // Also arsines, and sulfides and selenides: "triethylphosphine selenide".
        if let Some(p) = (0..m.el.len()).find(|&i| matches!(m.el[i], 15 | 33) && m.chg[i] == 0 && m.sys_of[i].is_none() && m.adj[i].iter().filter(|x| m.is_c(x.0)).count() >= 2) {
            let chalcogen = m.adj[p].iter().find(|&&(o, k)| matches!(m.el[o], 8 | 16 | 34) && k == 2 && m.deg(o) == 1).map(|x| m.el[x.0]);
            let oxide = chalcogen.is_some();
            let tail = match chalcogen {
                Some(8) => " oxide",
                Some(16) => " sulfide",
                Some(34) => " selenide",
                _ => "",
            };
            // Arsenic: "triethylarsane oxide"; plain arsanes are named below as parent hydrides.
            let hydride = if m.el[p] == 15 { "phosphine" } else { "arsane" };
            if (m.el[p] == 15 || oxide) && m.adj[p].iter().all(|&(x, k)| m.is_c(x) && k == 1 || (oxide && matches!(m.el[x], 8 | 16 | 34) && k == 2)) {
                let blocked = HashSet::from([p]);
                let mut prefixes = Vec::new();
                for &(x, _) in &m.adj[p] {
                    if m.is_c(x) {
                        prefixes.push(("1".to_string(), namer.sub_name(p, x, &blocked)?));
                    }
                }
                return Some(format!("{}{}{}", assemble_list(&prefixes, true), hydride, tail));
            }
        }
    }
    // Si, Ge, Sn, Pb, As, Sb, Bi with no suffix group: the parent hydride, "tetramethylsilane",
    // "trimethyl(phenyl)silane", "triphenylarsane" (P-68.2, P-68.3), unless a ring holds a
    // more senior heteroatom (P-44.1.2: N, P, As, Sb, Bi, Si, Ge, Sn, Pb), or a ring cation.
    if principal.is_none() && ium.is_none() {
        const SENIOR: [u8; 9] = [7, 15, 33, 51, 83, 14, 32, 50, 82];
        let rank = |e: u8| SENIOR.iter().position(|&x| x == e);
        let centres: Vec<usize> = (0..m.el.len()).filter(|&i| m.sys_of[i].is_none() && matches!(m.el[i], 14 | 32 | 50 | 82 | 33 | 51 | 83)).collect();
        if let Some(best) = centres.iter().filter_map(|&i| rank(m.el[i])).min() {
            let top: Vec<usize> = centres.iter().copied().filter(|&i| rank(m.el[i]) == Some(best)).collect();
            let ring_senior = (0..m.el.len()).any(|i| m.sys_of[i].is_some() && rank(m.el[i]).is_some_and(|r| r <= best));
            if !ring_senior {
                // Chains: "hexamethyldisilane", "1,1,3,3-tetramethyldisiloxane" (P-21.2.2,
                // P-21.2.3.1).
                // One centre with OH: "methyl(diphenyl)silanol", "dimethylsilanediol".
                let mono = |p: usize| -> Option<String> {
                    let blocked = HashSet::from([p]);
                    let mut names = Vec::new();
                    let mut oh = 0;
                    for &(x, _) in &m.adj[p] {
                        if m.el[x] == 8 && m.deg(x) == 1 {
                            oh += 1;
                            continue;
                        }
                        names.push(namer.sub_name(p, x, &blocked)?);
                    }
                    let word = hydride_word(m.el[p], false)?;
                    let end = ["", "ol", "diol", "triol"].get(oh)?;
                    let word = if oh == 1 { word.strip_suffix('e').unwrap_or(word).to_string() } else { word.to_string() };
                    Some(format!("{}{}{}", mononuclear(&names), word, end))
                };
                if top.len() > 1 {
                    if let Some((path, bridge)) = hydride_chain(&m, top[0], None) {
                        if path.iter().filter(|&&i| m.el[i] == m.el[top[0]]).count() == top.len() && !path.iter().any(|&i| m.adj[i].iter().any(|y| m.el[y.0] == 8 && m.deg(y.0) == 1)) {
                            return chain_name(&namer, &path, bridge, None);
                        }
                    }
                    // A branched chain: the longest chain of directly bonded centres is the
                    // parent, the rest its silyl groups (P-68.2.1): "2,2-bis(trimethylsilyl)trisilane".
                    if let Some(n) = branched_hydride_name(&namer, &top) {
                        return Some(n);
                    }
                    // Separate centres joined through carbon keep a carbon parent
                    // ("1,4-bis(trimethylsilyl)benzene"), unless they hang on another Ge, Sn
                    // or Pb atom, or the carbon parent has no name.
                    let mixed = top.iter().any(|&p| m.adj[p].iter().any(|y| matches!(m.el[y.0], 14 | 32 | 50 | 82) && m.el[y.0] != m.el[p]));
                    if !mixed {
                        if let Some(n) = namer.name() {
                            return Some(n);
                        }
                    }
                    // Separate centres: one is the parent, the others its groups' silyl
                    // prefixes; the name with the most prefixes, then the one cited first.
                    let mut names: Vec<(std::cmp::Reverse<usize>, String)> = top
                        .iter()
                        .filter(|&&p| !m.adj[p].iter().any(|y| m.el[y.0] == m.el[p] || chain_bridge(&m, y.0)))
                        .filter_map(|&p| mono(p).map(|n| (std::cmp::Reverse(m.deg(p)), n)))
                        .collect();
                    names.sort();
                    if let Some((_, n)) = names.into_iter().next() {
                        return Some(n);
                    }
                    return namer.name();
                }
                let [p] = top.as_slice() else { return None };
                return mono(*p);
            }
        }
        // One Se(IV) or Te(IV) with four single bonds, and no ring with a more senior
        // heteroatom: "dichlorobis(2-chlorocyclopentyl)-λ⁴-selane" (P-68.4, P-14.4).
        let centres: Vec<usize> = (0..m.el.len()).filter(|&i| ((matches!(m.el[i], 34 | 52) && m.deg(i) == 4) || (m.el[i] == 53 && m.deg(i) == 3)) && m.chg[i] == 0 && m.sys_of[i].is_none() && m.adj[i].iter().all(|y| y.1 == 1)).collect();
        if let [p] = centres[..] {
            let senior_ring = (0..m.el.len()).any(|i| m.sys_of[i].is_some() && !m.is_c(i));
            let other_hetero = (0..m.el.len()).any(|i| i != p && matches!(m.el[i], 7 | 15 | 33 | 51 | 83 | 14 | 32 | 50 | 82 | 5 | 8 | 16 | 34 | 52));
            if !senior_ring && !other_hetero {
                let blocked = HashSet::from([p]);
                let mut names = Vec::new();
                for &(x, _) in &m.adj[p] {
                    names.push(namer.sub_name(p, x, &blocked)?);
                }
                let parent = match m.el[p] {
                    34 => "λ⁴-selane",
                    52 => "λ⁴-tellane",
                    _ => "λ³-iodane",
                };
                return Some(format!("{}-{}", mononuclear(&names), parent));
            }
        }
    }
    namer.name()
}

/// How senior a ring system is as a parent (P-44.2.1.2): one with nitrogen first; without, the
/// one with the earliest heteroatom of O, S, Se, Te, P, As, Sb, Bi, Si, Ge, Sn, Pb, B; then the
/// one with more rings. Chains get the lowest value (rings are already preferred to them).
fn ring_seniority(m: &Mol, p: &Parent) -> (usize, usize, usize) {
    if p.sys.is_none() {
        return (0, 0, 0);
    }
    const ORDER: [u8; 13] = [5, 82, 50, 32, 14, 83, 51, 33, 15, 52, 34, 16, 8];
    let set: HashSet<usize> = p.atoms.iter().copied().collect();
    let has_n = p.atoms.iter().any(|&i| m.el[i] == 7);
    let hetero = p.atoms.iter().filter_map(|&i| ORDER.iter().position(|&e| e == m.el[i]).map(|k| k + 1)).max().unwrap_or(0);
    let bonds = p.atoms.iter().map(|&i| m.adj[i].iter().filter(|y| set.contains(&y.0)).count()).sum::<usize>() / 2;
    let rings = (bonds + 1).saturating_sub(p.atoms.len());
    (usize::from(has_n), hetero, rings)
}

/// Alkyl words in alphabetical order, alike ones multiplied: "diethyl", "bis[(…)methyl]".
fn ester_words(mut alkyls: Vec<String>) -> Vec<String> {
    alkyls.sort_by(|a, b| alpha_cmp(a, b));
    let mut words: Vec<String> = Vec::new();
    let mut i = 0;
    while i < alkyls.len() {
        let k = alkyls[i..].iter().take_while(|a| **a == alkyls[i]).count();
        let a = &alkyls[i];
        words.push(match k {
            1 => a.clone(),
            // "bis(diphenylmethyl)": a group that starts with a multiplier is enclosed.
            _ if is_complex(a) || a.contains('(') || MULT.iter().any(|m| m.len() > 1 && a.starts_with(m)) => format!("{}({})", MULT_COMPLEX[k], a),
            _ => format!("{}{}", MULT[k], a),
        });
        i += k;
    }
    words
}

/// The name of a phosphoric ester: its one P(=O) with three O, each O–H, O⁻ or O–C (an ester
/// group outside rings), at least one an ester.
/// Esters of sulfuric acid: "propyl hydrogen sulfate", "dimethyl sulfate", and the anion of a
/// monoester, "3-(trimethylazaniumyl)propyl sulfate" (P-67.1.3.1).
fn sulfate_ester_name(m: &Mol, namer: &Namer) -> Option<String> {
    let centres: Vec<usize> = (0..m.el.len())
        .filter(|&s| m.el[s] == 16 && m.chg[s] == 0 && m.sys_of[s].is_none() && m.deg(s) == 4 && m.adj[s].iter().all(|x| m.el[x.0] == 8) && m.adj[s].iter().filter(|x| x.1 == 2 && m.deg(x.0) == 1).count() == 2)
        .collect();
    let [s] = centres[..] else { return None };
    let mut alkyls = Vec::new();
    let mut hydrogens = 0;
    for &(o, k) in &m.adj[s] {
        if k == 2 {
            continue;
        }
        if m.sys_of[o].is_some() {
            return None;
        }
        match (m.deg(o), m.chg[o]) {
            (1, 0) => hydrogens += 1,
            (1, -1) => {}
            (2, 0) => {
                let c = m.adj[o].iter().map(|y| y.0).find(|&y| y != s)?;
                if !m.is_c(c) {
                    return None;
                }
                alkyls.push(strip_paren(&namer.sub_name(o, c, &HashSet::from([o, s]))?).to_string());
            }
            _ => return None,
        }
    }
    if alkyls.is_empty() {
        return None;
    }
    let h = if hydrogens == 1 { "hydrogen " } else { "" };
    Some(format!("{} {}sulfate", ester_words(alkyls).join(" "), h))
}

fn phosphate_ester_name(m: &Mol, namer: &Namer) -> Option<String> {
    let ps: Vec<usize> = (0..m.el.len()).filter(|&i| m.el[i] == 15).collect();
    let [p] = ps[..] else { return None };
    // A phosphite triester P(OR)₃: "triethyl phosphite", "diethyl 2-…phenyl phosphite".
    if m.chg[p] == 0 && m.sys_of[p].is_none() && m.deg(p) == 3 && m.adj[p].iter().all(|x| x.1 == 1 && m.el[x.0] == 8 && m.deg(x.0) == 2 && m.chg[x.0] == 0 && m.sys_of[x.0].is_none()) {
        let mut alkyls = Vec::new();
        for &(o, _) in &m.adj[p] {
            let c = m.adj[o].iter().map(|y| y.0).find(|&y| y != p)?;
            if !m.is_c(c) {
                return None;
            }
            alkyls.push(strip_paren(&namer.sub_name(o, c, &HashSet::from([o, p]))?).to_string());
        }
        return Some(format!("{} phosphite", ester_words(alkyls).join(" ")));
    }
    // An H-phosphonate, H–P(=O)(OR)O⁻: "propan-2-yl phosphonate" (the P–H of phosphonic acid).
    let h_on_p = m.deg(p) == 3 && m.adj[p].iter().map(|x| x.1 as usize).sum::<usize>() == 4 && m.adj[p].iter().all(|x| m.el[x.0] == 8);
    if m.chg[p] != 0 || m.sys_of[p].is_some() || (m.deg(p) != 4 && !h_on_p) {
        return None;
    }
    // A phosphonic acid: one carbon group on P ("methylphosphonic acid", "diethyl benzylphosphonate").
    let carbons: Vec<usize> = m.adj[p].iter().map(|x| x.0).filter(|&x| m.is_c(x)).collect();
    let phosphono = match carbons[..] {
        [] => None,
        [c] => Some(paren_if_complex(&namer.sub_name(p, c, &HashSet::from([p]))?)),
        _ => return None,
    };
    let oxo = m.adj[p].iter().filter(|x| x.1 == 2 && m.el[x.0] == 8 && m.deg(x.0) == 1).count();
    if oxo != 1 {
        return None;
    }
    let mut alkyls = Vec::new();
    let mut hydrogens = 0;
    for &(o, k) in &m.adj[p] {
        if k == 2 || carbons.contains(&o) {
            continue;
        }
        if m.el[o] != 8 || m.sys_of[o].is_some() {
            return None;
        }
        match (m.deg(o), m.chg[o]) {
            (1, 0) => hydrogens += 1,
            (1, -1) => {}
            (2, 0) => {
                let c = m.adj[o].iter().map(|y| y.0).find(|&y| y != p)?;
                if !m.is_c(c) {
                    return None;
                }
                alkyls.push(strip_paren(&namer.sub_name(o, c, &HashSet::from([o, p]))?).to_string());
            }
            _ => return None,
        }
    }
    if let Some(r) = &phosphono {
        if alkyls.is_empty() && hydrogens == 2 {
            return Some(format!("{}phosphonic acid", r));
        }
    }
    if alkyls.is_empty() && (phosphono.is_none() || h_on_p) {
        return None;
    }
    let words = ester_words(alkyls);
    let h = match hydrogens {
        0 => "",
        1 => "hydrogen ",
        2 => "dihydrogen ",
        _ => return None,
    };
    let acid = match &phosphono {
        Some(r) => format!("{}phosphonate", r),
        None if h_on_p => "phosphonate".to_string(),
        None => "phosphate".to_string(),
    };
    if words.is_empty() {
        // The anion: "methylphosphonate", "hydrogen methylphosphonate".
        return Some(format!("{}{}", h, acid));
    }
    Some(format!("{} {}{}", words.join(" "), h, acid))
}

/// Prefixes on a mononuclear parent or group (P-16.5.1.3.1): in alphanumerical order, the
/// first without enclosing marks, each later one in parentheses with any "di", "tri" outside:
/// "trimethyl(phenyl)", "chlorotri(methyl)", "tert-butyldi(methyl)".
fn mononuclear(names: &[String]) -> String {
    let mut groups: Vec<(String, usize)> = Vec::new();
    for n in names {
        match groups.iter_mut().find(|g| g.0 == *n) {
            Some(g) => g.1 += 1,
            None => groups.push((n.clone(), 1)),
        }
    }
    groups.sort_by(|a, b| alpha_cmp(&a.0, &b.0));
    let mut out = String::new();
    for (i, (name, k)) in groups.iter().enumerate() {
        let bare = strip_paren(name).to_string();
        let complex = bare != *name || is_complex(&bare) || is_compound_prefix(&bare) || (*k > 1 && chalcogen_word(&bare));
        let mult = if *k == 1 { "" } else if complex { MULT_COMPLEX.get(*k).copied().unwrap_or("") } else { MULT.get(*k).copied().unwrap_or("") };
        // "di-tert-butyl": a hyphen before an italic prefix (not before a bracket).
        let italic = !mult.is_empty() && !complex && i == 0 && (bare.starts_with("tert-") || bare.starts_with("sec-"));
        let mult = if italic { format!("{}-", mult) } else { mult.to_string() };
        if i == 0 && !complex {
            out.push_str(&format!("{}{}", mult, bare));
        } else {
            out.push_str(&format!("{}({})", mult, bare));
        }
    }
    out
}

/// An O, S, Se or Te atom between two like Si, Ge, Sn, Pb, As, Sb or Bi atoms of an open
/// chain, as in disiloxane.
fn chain_bridge(m: &Mol, j: usize) -> bool {
    matches!(m.el[j], 8 | 16 | 34 | 52)
        && m.sys_of[j].is_none()
        && m.chg[j] == 0
        && m.deg(j) == 2
        && m.adj[j].iter().all(|x| x.1 == 1 && m.sys_of[x.0].is_none() && hydride_word(m.el[x.0], false).is_some() && m.el[x.0] == m.el[m.adj[j][0].0])
}

/// The open chain of like Si, Ge, Sn, Pb, As, Sb or Bi atoms through `start`, joined directly
/// (disilane) or by one kind of chalcogen atom (disiloxane): its atoms in order, from `start`
/// when it is an end, and the bridging element. With `from`, the chain is a substituent group
/// bound to `from`, and `start` must be an end.
fn hydride_chain(m: &Mol, start: usize, from: Option<usize>) -> Option<(Vec<usize>, Option<u8>)> {
    let el = m.el[start];
    // Links of a chain atom: (next chain atom, bridging atom).
    let links = |i: usize| -> Vec<(usize, Option<usize>)> {
        let mut out = Vec::new();
        for &(x, k) in &m.adj[i] {
            if Some(x) == from || k != 1 || m.sys_of[x].is_some() {
                continue;
            }
            if m.el[x] == el {
                out.push((x, None));
            } else if chain_bridge(m, x) {
                if let Some(y) = m.adj[x].iter().map(|z| z.0).find(|&z| z != i) {
                    out.push((y, Some(x)));
                }
            }
        }
        out
    };
    // Walk to one end, then along the chain.
    let mut end = start;
    if from.is_none() {
        let (mut prev, mut cur) = (usize::MAX, start);
        loop {
            let l = links(cur);
            if l.len() > 2 {
                return None;
            }
            match l.iter().find(|x| x.0 != prev) {
                Some(&(n, _)) if l.len() == 2 || prev == usize::MAX => {
                    prev = cur;
                    cur = n;
                    if cur == start {
                        return None;
                    }
                }
                _ => break,
            }
        }
        end = cur;
    }
    let mut path = vec![end];
    let mut bridge: Option<Option<u8>> = None;
    let (mut prev, mut cur) = (usize::MAX, end);
    loop {
        let l = links(cur);
        if l.len() > 2 || (cur == end && l.len() > 1) {
            return None;
        }
        let Some(&(n, via)) = l.iter().find(|x| x.0 != prev) else { break };
        let kind = via.map(|v| m.el[v]);
        if bridge.is_some_and(|b| b != kind) {
            return None;
        }
        bridge = Some(kind);
        if let Some(v) = via {
            path.push(v);
        }
        path.push(n);
        prev = cur;
        cur = n;
        if path.len() > 41 {
            return None;
        }
    }
    let bridge = bridge?;
    Some((path, bridge))
}

/// The name of a chain from `hydride_chain`, as the parent hydride or (bound to `from`) as a
/// substituent group: "hexamethyldisilane", "1,1,3,3-tetramethyldisiloxane",
/// "pentamethyldisilanyl", "trisilan-1-yl". Locants are left out when every hydrogen is
/// replaced by the same group (P-14.3.4.5) or when a two-centre chain has one group
/// (P-14.3.4.2, P-14.3.4.3).
/// The longest chains of directly bonded like centres outside rings, named as chains with their
/// branches as groups; with a choice, the chain with the most groups on it, then the first name.
fn branched_hydride_name(namer: &Namer, top: &[usize]) -> Option<String> {
    let m = namer.m;
    let set: HashSet<usize> = top.iter().copied().filter(|&i| m.sys_of[i].is_none()).collect();
    let next = |i: usize| -> Vec<usize> { m.adj[i].iter().filter(|y| y.1 == 1 && set.contains(&y.0)).map(|y| y.0).collect() };
    // Every simple path from each end atom (the centres form trees).
    let mut best: Vec<Vec<usize>> = Vec::new();
    for &s0 in &set {
        if next(s0).len() > 1 {
            continue;
        }
        let mut stack = vec![vec![s0]];
        while let Some(p) = stack.pop() {
            let last = *p.last()?;
            let more: Vec<usize> = next(last).into_iter().filter(|x| !p.contains(x)).collect();
            if more.is_empty() {
                if p.len() > best.first().map_or(1, |b| b.len()) {
                    best.clear();
                }
                if p.len() > 1 && best.first().is_none_or(|b| b.len() == p.len()) {
                    best.push(p);
                }
                continue;
            }
            for x in more {
                let mut q = p.clone();
                q.push(x);
                stack.push(q);
            }
        }
    }
    let groups = |p: &Vec<usize>| p.iter().map(|&i| m.adj[i].iter().filter(|y| !p.contains(&y.0)).count()).sum::<usize>();
    let most = best.iter().map(groups).max()?;
    best.iter().filter(|p| groups(p) == most).filter_map(|p| chain_name(namer, p, None, None)).min_by(|a, b| a.len().cmp(&b.len()).then(a.cmp(b)))
}

fn chain_name(namer: &Namer, path: &[usize], bridge: Option<u8>, from: Option<usize>) -> Option<String> {
    let m = namer.m;
    let el = m.el[path[0]];
    let centres = path.iter().filter(|&&i| m.el[i] == el).count();
    let stem = match bridge {
        None => format!("{}{}", MANY.get(centres)?, hydride_word(el, false)?),
        Some(x) => {
            let a = match el {
                14 => "sila",
                32 => "germa",
                50 => "stanna",
                82 => "plumba",
                33 => "arsa",
                51 => "stiba",
                83 => "bisma",
                _ => return None,
            };
            let b = match x {
                8 => "oxane",
                16 => "thiane",
                34 => "selenane",
                52 => "tellurane",
                _ => return None,
            };
            let a = if b.starts_with('o') { &a[..a.len() - 1] } else { a };
            format!("{}{}{}", MANY.get(centres)?, a, b)
        }
    };
    let bonds = if matches!(el, 33 | 51 | 83) { 3 } else { 4 };
    let on_chain: HashSet<usize> = path.iter().copied().chain(from).collect();
    let mut sites = 0;
    // Groups for each numbering direction (a substituent is numbered from its free valence).
    let mut options: Vec<Vec<(String, String)>> = Vec::new();
    let orders: Vec<Vec<usize>> = if from.is_some() { vec![path.to_vec()] } else { vec![path.to_vec(), path.iter().rev().copied().collect()] };
    for (o, order) in orders.iter().enumerate() {
        let mut list = Vec::new();
        for (k, &i) in order.iter().enumerate() {
            if m.el[i] != el {
                continue;
            }
            if o == 0 {
                let used = m.adj[i].iter().filter(|x| on_chain.contains(&x.0)).count();
                sites += bonds - used.min(bonds);
            }
            for &(x, _) in &m.adj[i] {
                if !on_chain.contains(&x) {
                    list.push(((k + 1).to_string(), namer.sub_name(i, x, &on_chain)?));
                }
            }
        }
        options.push(list);
    }
    // Lowest locants, then the first-cited group lowest (P-31.1.4).
    let key = |l: &Vec<(String, String)>| {
        let mut locs: Vec<usize> = l.iter().map(|p| p.0.parse().unwrap_or(0)).collect();
        locs.sort();
        let mut by_name = l.clone();
        by_name.sort_by(|a, b| alpha_cmp(&a.1, &b.1).then(a.0.parse::<usize>().unwrap_or(0).cmp(&b.0.parse::<usize>().unwrap_or(0))));
        (locs, by_name.iter().map(|p| p.0.parse::<usize>().unwrap_or(0)).collect::<Vec<_>>())
    };
    let prefixes = options.into_iter().min_by_key(key)?;
    let same = prefixes.iter().all(|p| p.1 == prefixes[0].1);
    let omit = !prefixes.is_empty() && ((prefixes.len() == sites && same) || (prefixes.len() == 1 && centres == 2 && from.is_none()));
    let body = format!("{}{}", assemble_list(&prefixes, omit), stem);
    Some(match from {
        None => body,
        Some(_) => {
            let head = body.strip_suffix('e')?;
            let g = if centres == 2 { format!("{}yl", head) } else { format!("{}-1-yl", head) };
            // A substituted group is a compound prefix: "(pentamethyldisilanyl)".
            if prefixes.is_empty() && centres == 2 { g } else { format!("({})", g) }
        }
    })
}

/// The mononuclear parent hydride ("silane", "arsane") or its substituent prefix ("silyl",
/// "arsanyl"), P-21.1 and P-29.
fn hydride_word(el: u8, prefix: bool) -> Option<&'static str> {
    Some(match (el, prefix) {
        (14, false) => "silane",
        (14, true) => "silyl",
        (32, false) => "germane",
        (32, true) => "germyl",
        (50, false) => "stannane",
        (50, true) => "stannyl",
        (82, false) => "plumbane",
        (82, true) => "plumbyl",
        (33, false) => "arsane",
        (33, true) => "arsanyl",
        (51, false) => "stibane",
        (51, true) => "stibanyl",
        (83, false) => "bismuthane",
        (83, true) => "bismuthanyl",
        (5, true) => "boranyl",
        _ => return None,
    })
}

/// Valences assumed when writing SMILES for a name: the standard bonding numbers (P-14.1),
/// also for the metals the editor leaves without hydrogens.
fn std_valences(z: u8) -> &'static [i32] {
    match z {
        50 | 82 => &[4],
        51 | 83 => &[3, 5],
        _ => crate::elements::valences(z),
    }
}

struct Namer<'a> {
    m: &'a Mol,
    groups: &'a [Group],
    principal: Option<Fg>,
    desc: &'a Descriptors,
    /// With several esters: the one named as the ester ("methyl …carboxylate"); the others
    /// become prefixes ("benzoyloxy", "methoxycarbonyl").
    main_ester: Option<usize>,
    /// A ring cation ("pyridin-1-ium"): the ring system that is the parent. Cations come
    /// before every other class (P-41), so all groups are then prefixes.
    ium: Option<usize>,
}

/// A candidate parent: a chain (atoms in order) or a ring system.
struct Parent {
    atoms: Vec<usize>,
    sys: Option<usize>,
}

/// One numbering of a parent, with what it needs to be compared and named.
struct Numbered {
    atoms: Vec<usize>,
    /// The locant of each atom ("1", "3a").
    labels: Vec<String>,
    sys: Option<usize>,
    /// Main groups: (position in `atoms`, group index).
    principal: Vec<(usize, usize)>,
    doubles: Vec<usize>,
    /// How many of the double bonds need a compound locant ("1(8)"): fewer is better.
    compound: usize,
    triples: Vec<usize>,
    /// Prefixes: (locant text, name).
    prefixes: Vec<(String, String)>,
    /// Named ring systems: indicated hydrogen, added hydrogen ("3(7H)-one") and hydro positions.
    indicated: Vec<usize>,
    added: Option<usize>,
    hydro: Vec<usize>,
    /// Ring cation positions ("-1-ium"), which take low locants as a suffix does.
    ium: Vec<usize>,
}

type Key = (Vec<u32>, Vec<u32>, Vec<u32>, Vec<u32>, Vec<u32>, Vec<u32>);

impl Numbered {
    fn lk(&self, pos: usize) -> u32 {
        locant_key(&self.labels[pos])
    }
    fn key(&self) -> Key {
        let sorted = |mut v: Vec<u32>| {
            v.sort();
            v
        };
        let ind = sorted(self.indicated.iter().map(|&p| self.lk(p)).collect());
        let pl = sorted(self.principal.iter().map(|x| self.lk(x.0)).chain(self.ium.iter().map(|&p| self.lk(p))).collect());
        let hy = sorted(self.hydro.iter().chain(self.added.iter()).map(|&p| self.lk(p)).collect());
        // Fewest compound locants first ("oct-6-ene", not "oct-1(8)-ene"), then the lowest.
        let mut ml = vec![self.compound as u32];
        ml.extend(sorted(self.doubles.iter().chain(self.triples.iter()).map(|&p| self.lk(p)).collect()));
        let prl = sorted(self.prefixes.iter().filter(|p| !is_n_loc(&p.0)).map(|p| locant_key(&p.0)).collect());
        // Alphabetical order decides last: the locants in the order the prefixes are cited.
        let mut cited: Vec<&(String, String)> = self.prefixes.iter().filter(|p| !is_n_loc(&p.0)).collect();
        cited.sort_by(|a, b| alpha_cmp(&a.1, &b.1).then(locant_key(&a.0).cmp(&locant_key(&b.0))));
        let mut al: Vec<u32> = cited.iter().map(|p| locant_key(&p.0)).collect();
        // Groups on the nitrogens of a diamine decide last: lowest N locants, then the one
        // cited first ("N¹,N¹-dimethyl", "N¹-methyl-N²-phenyl").
        let mut nl: Vec<&(String, String)> = self.prefixes.iter().filter(|p| p.0 != "N" && is_n_loc(&p.0)).collect();
        al.extend(sorted(nl.iter().map(|p| n_loc_key(&p.0)).collect()));
        nl.sort_by(|a, b| alpha_cmp(&a.1, &b.1).then(n_loc_key(&a.0).cmp(&n_loc_key(&b.0))));
        al.extend(nl.iter().map(|p| n_loc_key(&p.0)));
        (ind, pl, hy, ml, prl, al)
    }
}

impl<'a> Namer<'a> {
    fn name(&self) -> Option<String> {
        let m = self.m;
        let principal = self.principal;
        if let Some(u) = self.urea_name() {
            return Some(u);
        }
        // Ester: the alkyl part is named separately, as the first word.
        let mut excluded: HashSet<usize> = HashSet::new();
        let mut ester_alkyl = None;
        let is_ester = |k: Fg| matches!(k, Fg::Ester | Fg::SulfonicEster);
        // The O between the acid part and the alkyl group.
        let ester_o = |g: &Group| if g.kind == Fg::Ester { g.atoms[1] } else { g.atoms[3] };
        if principal.is_some_and(is_ester) {
            let esters: Vec<usize> = (0..self.groups.len()).filter(|&gi| Some(self.groups[gi].kind) == principal && self.main_ester.is_none_or(|e| e == gi)).collect();
            if esters.len() > 1 {
                // Several esters: name the one with the smallest alcohol part as the ester
                // (cocaine: "methyl …-3-(benzoyloxy)…-2-carboxylate").
                let mut order: Vec<(usize, usize)> = esters
                    .iter()
                    .filter_map(|&gi| {
                        let g = &self.groups[gi];
                        let (o, r) = (ester_o(g), g.extra?);
                        Some((side(m, o, r, &HashSet::from([o])).len(), gi))
                    })
                    .collect();
                order.sort();
                return order.into_iter().find_map(|(_, gi)| Namer { main_ester: Some(gi), ..*self }.name());
            }
            if esters.len() != 1 {
                return None;
            }
            let g = &self.groups[esters[0]];
            let o = ester_o(g);
            let r = g.extra?;
            for a in side(m, o, r, &HashSet::from([o])) {
                excluded.insert(a);
            }
            let alkyl = self.sub_name(o, r, &HashSet::from([o]))?;
            ester_alkyl = Some(strip_paren(&alkyl).to_string());
        }
        // Nitrile carbons that are not the main group are named "cyano" and stay out of the
        // parent; amide and ester carbons stay in the chain as "-oxo" with "amino"/"methoxy".
        for g in self.groups {
            if Some(g.kind) != principal && matches!(g.kind, Fg::Nitrile | Fg::Acid) {
                excluded.insert(g.c);
            }
        }
        // Candidate parents: ring systems, and every path between two carbons outside rings.
        let mut parents: Vec<Parent> = Vec::new();
        for (si, s) in m.systems.iter().enumerate() {
            if s.atoms.iter().all(|a| !excluded.contains(a)) && self.ium.is_none_or(|x| x == si) {
                parents.push(Parent { atoms: s.atoms.clone(), sys: Some(si) });
            }
        }
        let acyclic: Vec<usize> = (0..m.el.len()).filter(|&i| self.ium.is_none() && m.is_c(i) && m.sys_of[i].is_none() && !excluded.contains(&i)).collect();
        let acyc_set: HashSet<usize> = acyclic.iter().copied().collect();
        for &s in &acyclic {
            let mut prev = vec![usize::MAX; m.el.len()];
            let mut seen = HashSet::from([s]);
            let mut q = std::collections::VecDeque::from([s]);
            while let Some(u) = q.pop_front() {
                for &(v, _) in &m.adj[u] {
                    if acyc_set.contains(&v) && seen.insert(v) {
                        prev[v] = u;
                        q.push_back(v);
                    }
                }
            }
            for &t in &acyclic {
                if t < s || !seen.contains(&t) {
                    continue;
                }
                let mut p = vec![t];
                let mut c = t;
                while c != s {
                    c = prev[c];
                    p.push(c);
                }
                parents.push(Parent { atoms: p, sys: None });
            }
        }
        if parents.is_empty() {
            return None;
        }
        // Choose the parent: most main groups, rings first, most atoms, most multiple bonds,
        // most prefixes; then the numbering with the lowest locants.
        // Isotope labels decide only when all else is equal: lowest locants for the labelled
        // atoms (IUPAC P-82.5.2, "(2-¹⁴C)butane", not "(3-¹⁴C)butane").
        let iso_key = |nb: &Numbered| -> Vec<u32> {
            let mut v: Vec<u32> = (0..nb.atoms.len()).filter(|&k| m.iso[nb.atoms[k]] != 0).map(|k| nb.lk(k)).collect();
            v.extend(nb.prefixes.iter().filter(|p| !is_n_loc(&p.0) && has_nuclide(&p.1)).map(|p| locant_key(&p.0)));
            v.sort();
            v
        };
        let mut best: Option<((usize, usize, (usize, usize, usize), usize, usize, usize), (Key, Vec<u32>), Numbered)> = None;
        for p in &parents {
            for (atoms, labels) in self.numberings(p) {
                let Some(nb) = self.describe(atoms, labels, p.sys) else { continue };
                let terminal_inside = p.sys.is_none()
                    && nb.principal.iter().any(|&(pos, gi)| matches!(self.groups[gi].kind, Fg::Acid | Fg::Aldehyde | Fg::Nitrile | Fg::Hydrazide | Fg::Thioamide | Fg::Amidine | Fg::Amide | Fg::Ester) && pos != 0 && pos + 1 != nb.atoms.len());
                if terminal_inside {
                    continue;
                }
                let score = (nb.principal.len(), usize::from(p.sys.is_some()), ring_seniority(m, p), nb.atoms.len(), nb.doubles.len() + nb.triples.len(), nb.prefixes.len());
                let key = (nb.key(), iso_key(&nb));
                let better = match &best {
                    None => true,
                    Some((s, k, _)) => score > *s || (score == *s && key < *k),
                };
                if better {
                    best = Some((score, key, nb));
                }
            }
        }
        let (_, _, nb) = best?;
        // A parent must carry as many main groups as some parent could: when the one that
        // could is not named here, a parent without them ("…(2-carboxyethylidene)…benzene")
        // is no name.
        let principal_on = |p: &Parent| {
            let set: HashSet<usize> = p.atoms.iter().copied().collect();
            (0..self.groups.len())
                .filter(|&gi| Some(self.groups[gi].kind) == principal && self.main_ester.is_none_or(|e| e == gi || !is_ester(self.groups[gi].kind)) && set.contains(&self.groups[gi].c))
                .count()
        };
        if principal.is_some() && parents.iter().map(principal_on).max().unwrap_or(0) > nb.principal.len() {
            return None;
        }
        // The ester named as "methyl …-oate" must be on the parent; otherwise its alkyl word
        // would be there besides a "(methoxycarbonyl)" prefix.
        if ester_alkyl.is_some() && !nb.principal.iter().any(|&(_, gi)| matches!(self.groups[gi].kind, Fg::Ester | Fg::SulfonicEster)) {
            return None;
        }
        let outer = NAME_DEPTH.with(|c| c.get()) <= 1;
        if outer {
            LAST_NUMBERING.with(|l| *l.borrow_mut() = Some((nb.atoms.clone(), nb.labels.clone())));
        }
        let mut parent = self.parent_name(&nb)?;
        if outer {
            LAST_PARENT.with(|l| *l.borrow_mut() = Some(parent.text.clone()));
        }
        // Ions: "…-oate", "…carboxylate", "…sulfonate", "…olate" for anions of the main group,
        // "…aminium" for protonated amines (P-72, P-73).
        let charged: Vec<i32> = nb
            .principal
            .iter()
            .map(|&(_, gi)| {
                let g = &self.groups[gi];
                match g.kind {
                    Fg::Acid => m.chg[g.atoms[1]],
                    Fg::SulfonicAcid => m.chg[g.atoms[3]],


                    _ => 0,
                }
            })
            .collect();
        if charged.iter().any(|&q| q != 0) {
            if charged.iter().any(|&q| q != charged[0]) {
                return None;
            }
            let t = parent.text.clone();
            let ion = if charged[0] < 0 {
                [("carboxylic acid", "carboxylate"), ("sulfonic acid", "sulfonate"), ("oic acid", "oate"), ("ic acid", "ate")]
                    .iter()
                    .find_map(|(a, b)| t.strip_suffix(a).map(|h| format!("{}{}", h, b)))
                    // Already written with the ring cation: "pyridin-1-ium-3-carboxylate".
                    .or_else(|| (!nb.ium.is_empty() && (t.ends_with("carboxylate") || t.ends_with("sulfonate"))).then(|| t.clone()))
            } else {
                None
            };
            parent.text = ion?;
        }
        let stereo = self.stereo_prefix(&nb.atoms, &nb.labels, nb.sys.is_none() || nb.sys.is_some_and(|s| matches!(m.systems[s].kind, SysKind::Carbo { aromatic: false, .. })));
        let labels = self.parent_nuclides(&nb);
        if !labels.is_empty() && parent.text.starts_with(|c: char| c.is_ascii_digit()) {
            // "1H-indole" and the like: where the label goes isn't settled here.
            return None;
        }
        // Groups on N and on carbon together keep all locants: "N-methyl-1-phenylmethanamine".
        let mixed = nb.prefixes.iter().any(|p| is_n_loc(&p.0)) && nb.prefixes.iter().any(|p| !is_n_loc(&p.0));
        let whole = format!("{}{}", stereo, cat(&assemble_list(&nb.prefixes, parent.omit_prefix_locants && !mixed), &format!("{}{}", labels, parent.text)));
        Some(match ester_alkyl {
            Some(a) => format!("{} {}", a, whole),
            None => whole,
        })
    }

    /// Isotope labels on the parent chain or ring, as the descriptor written just before the
    /// parent's name (IUPAC P-83.1.2): "[1-¹³C]", "[1,2-¹³C₂]", "[2-¹³C,1-¹⁵N]". Nuclides are
    /// cited by symbol, then mass number. A one-atom parent needs no locant ("[¹³C]methane").
    fn parent_nuclides(&self, nb: &Numbered) -> String {
        let m = self.m;
        let mut by: Vec<((&'static str, u16), Vec<usize>)> = Vec::new();
        for k in 0..nb.atoms.len() {
            let a = nb.atoms[k];
            if m.iso[a] == 0 {
                continue;
            }
            let key = (crate::elements::symbol(m.el[a]), m.iso[a]);
            match by.iter_mut().find(|x| x.0 == key) {
                Some(x) => x.1.push(k),
                None => by.push((key, vec![k])),
            }
        }
        if by.is_empty() {
            return String::new();
        }
        by.sort_by(|a, b| a.0.cmp(&b.0));
        let parts: Vec<String> = by
            .iter()
            .map(|((sym, mass), ks)| {
                let mut ks = ks.clone();
                ks.sort_by_key(|&k| nb.lk(k));
                let count = if ks.len() > 1 { subscript_number(ks.len()) } else { String::new() };
                let nuc = format!("{}{}{}", crate::elements::superscript_number(*mass), sym, count);
                if nb.atoms.len() == 1 {
                    nuc
                } else {
                    format!("{}-{}", ks.iter().map(|&k| nb.labels[k].clone()).collect::<Vec<_>>().join(","), nuc)
                }
            })
            .collect();
        format!("[{}]", parts.join(","))
    }

    /// "(2S)-", "(2R,3E)-": the descriptors of these atoms (and the double bonds between
    /// neighbours in the list, when `chain`), each with its locant, as IUPAC names cite them.
    fn stereo_prefix(&self, atoms: &[usize], labels: &[String], chain: bool) -> String {
        let mut items: Vec<(u32, String)> = Vec::new();
        for (k, &a) in atoms.iter().enumerate() {
            if let Some(c) = self.desc.centres.get(&a) {
                items.push((locant_key(&labels[k]), format!("{}{}", labels[k], c)));
            }
            if chain {
                let next = if k + 1 < atoms.len() { Some(k + 1) } else { None };
                if let Some(j) = next {
                    if let Some(c) = self.desc.bond(a, atoms[j]) {
                        items.push((locant_key(&labels[k]), format!("{}{}", labels[k], c)));
                    }
                }
            }
        }
        if items.is_empty() {
            return String::new();
        }
        items.sort();
        format!("({})-", items.iter().map(|x| x.1.clone()).collect::<Vec<_>>().join(","))
    }

    /// All numberings of a parent: (atoms in locant order, their locants).
    fn numberings(&self, p: &Parent) -> Vec<(Vec<usize>, Vec<String>)> {
        let m = self.m;
        let plain = |v: Vec<usize>| {
            let l = (1..=v.len()).map(|k| k.to_string()).collect();
            (v, l)
        };
        match p.sys.map(|s| &m.systems[s].kind) {
            Some(SysKind::Carbo { order, .. }) => {
                let n = order.len();
                let mut out = Vec::new();
                for s in 0..n {
                    out.push(plain((0..n).map(|k| order[(s + k) % n]).collect()));
                    out.push(plain((0..n).map(|k| order[(s + n - k) % n]).collect()));
                }
                out
            }
            Some(SysKind::Tpl { tpl, maps }) => {
                let t = *tpl;
                maps.iter().map(|mp| (mp.clone(), t.atoms.iter().map(|a| a.1.to_string()).collect())).collect()
            }
            None => {
                if p.atoms.len() == 1 {
                    vec![plain(p.atoms.clone())]
                } else {
                    let mut r = p.atoms.clone();
                    r.reverse();
                    vec![plain(p.atoms.clone()), plain(r)]
                }
            }
        }
    }

    /// Main groups, multiple bonds, ring hydrogen and prefixes for one numbering.
    fn describe(&self, atoms: Vec<usize>, labels: Vec<String>, sys: Option<usize>) -> Option<Numbered> {
        let m = self.m;
        let set: HashSet<usize> = atoms.iter().copied().collect();
        let pos = |a: usize| atoms.iter().position(|&x| x == a);
        let mut principal = Vec::new();
        // Atoms named by the suffix (left out of the prefixes).
        let mut consumed: HashSet<usize> = HashSet::new();
        let mut amine_ns: Vec<usize> = Vec::new();
        for (gi, g) in self.groups.iter().enumerate() {
            if Some(g.kind) != self.principal || self.main_ester.is_some_and(|e| e != gi && matches!(g.kind, Fg::Ester | Fg::SulfonicEster)) {
                continue;
            }
            if set.contains(&g.c) {
                if matches!(g.kind, Fg::Amine | Fg::Aminium) {
                    let nn = g.extra?;
                    if amine_ns.contains(&nn) {
                        continue;
                    }
                    amine_ns.push(nn);
                }
                principal.push((pos(g.c)?, gi));
                consumed.extend(g.atoms.iter().copied());
            } else if sys.is_some() && matches!(g.kind, Fg::Acid | Fg::Aldehyde | Fg::Nitrile | Fg::Hydrazide | Fg::Thioamide | Fg::Amidine | Fg::Amide | Fg::Ester) {
                // On a ring: the group's carbon sits outside it ("…carboxylic acid").
                if let Some(&(r, _)) = m.adj[g.c].iter().find(|x| set.contains(&x.0)) {
                    principal.push((pos(r)?, gi));
                    consumed.insert(g.c);
                    consumed.extend(g.atoms.iter().copied());
                }
            }
        }
        if matches!(self.principal, Some(Fg::Ester | Fg::SulfonicEster)) {
            for (_, g) in self.groups.iter().enumerate().filter(|(gi, g)| Some(g.kind) == self.principal && self.main_ester.is_none_or(|e| e == *gi)) {
                if let Some(r) = g.extra {
                    consumed.insert(r);
                }
            }
        }
        let mut doubles = Vec::new();
        let mut triples = Vec::new();
        let n = atoms.len();
        let tpl = sys.and_then(|s| m.template(s));
        let plain_ring = sys.is_some_and(|s| matches!(m.systems[s].kind, SysKind::Carbo { aromatic: false, .. }));
        if sys.is_none() || plain_ring {
            for k in 0..n {
                let next = if k + 1 < n {
                    k + 1
                } else if plain_ring && n > 2 {
                    0
                } else {
                    break;
                };
                match m.order(atoms[k], atoms[next]) {
                    2 => doubles.push(k),
                    3 => triples.push(k),
                    _ => {}
                }
            }
        }
        // Bridged and spiro systems: their ring double bonds ("hept-2-ene").
        let mut compound = 0;
        if let Some(t) = tpl.filter(|t| crate::bridged::is_generated(t)) {
            let d = generated_doubles(m, t, &atoms);
            compound = d.iter().filter(|p| p.1 != p.0 + 1).count();
            doubles = d.into_iter().map(|p| p.0).collect();
        }
        // Spiro systems with fused components: double bonds in carbon-named components ("-2′-ene").
        if let Some(info) = tpl.and_then(crate::spirofused::info) {
            let d = spiro_doubles(m, tpl?, &atoms, &info.ene);
            compound = d.iter().filter(|p| p.1 != p.0 + 1).count();
            doubles = d.into_iter().map(|p| p.0).collect();
        }
        // Named ring systems: indicated, added and "hydro" hydrogen.
        let (mut indicated, mut added, mut hydro) = (Vec::new(), None, Vec::new());
        if let Some(t) = tpl {
            let ketones: Vec<usize> = principal.iter().filter(|x| matches!(self.groups[x.1].kind, Fg::Ketone | Fg::Thione)).map(|x| x.0).collect();
            let (i, a, h) = self.ring_hydrogen(t, &atoms, &ketones)?;
            indicated = i;
            added = a;
            hydro = h;
        }
        let mut prefixes = Vec::new();
        for (k, &a) in atoms.iter().enumerate() {
            for &(b, _) in &m.adj[a] {
                if set.contains(&b) {
                    continue;
                }
                if amine_ns.contains(&b) {
                    // N-substituents of the main amine; with two or more amines, the locant
                    // says which nitrogen ("N¹,N⁴-bis(3-aminopropyl)butane-1,4-diamine").
                    // Two amino groups on one carbon can't be told apart this way.
                    // With only those two, they are N and N′: "N,N′-dimethylethene-1,1-diamine".
                    let mut gem: Vec<usize> = m.adj[a].iter().filter(|x| amine_ns.contains(&x.0)).map(|x| x.0).collect();
                    // N goes to the nitrogen with more groups, then the alphabetically first.
                    if gem.len() == 2 {
                        let names = |nn: usize| -> Vec<String> {
                            let mut bl = set.clone();
                            bl.insert(nn);
                            let mut v: Vec<String> = m.adj[nn].iter().filter(|y| y.0 != a).filter_map(|y| self.sub_name(nn, y.0, &bl)).collect();
                            v.sort_by(|x, y| alpha_cmp(x, y));
                            v
                        };
                        let (n0, n1) = (names(gem[0]), names(gem[1]));
                        if n1.len() > n0.len() || (n1.len() == n0.len() && n1.first().zip(n0.first()).is_some_and(|(x, y)| alpha_cmp(x, y) == std::cmp::Ordering::Less)) {
                            gem.swap(0, 1);
                        }
                    }
                    let pair = gem.len() == 2 && amine_ns.len() == 2;
                    if amine_ns.len() > 1 && gem.len() > 1 && m.adj[b].len() > 1 && !pair {
                        return None;
                    }
                    let nloc = match labels[k].parse::<u16>() {
                        _ if pair => if b == gem[0] { "N".to_string() } else { "N′".to_string() },
                        Ok(n) if amine_ns.len() > 1 => format!("N{}", crate::elements::superscript_number(n)),
                        _ => "N".to_string(),
                    };
                    for &(x, _) in &m.adj[b] {
                        if x != a && !set.contains(&x) {
                            let mut bl = set.clone();
                            bl.insert(b);
                            prefixes.push((nloc.clone(), self.sub_name(b, x, &bl)?));
                        }
                    }
                    continue;
                }
                if consumed.contains(&b) {
                    continue;
                }
                prefixes.push((labels[k].clone(), self.sub_name(a, b, &set)?));
            }
        }
        // Groups on the nitrogen of the main amide: "N-methyl", "N,N-diethyl"; with two or
        // more amides the locant says which ("N¹,N³-diphenylbenzene-1,3-dicarboxamide").
        let is_amide = |k: Fg| matches!(k, Fg::Amide | Fg::Thioamide | Fg::Amidine | Fg::Sulfonamide | Fg::Sulfinamide);
        let amides = principal.iter().filter(|x| is_amide(self.groups[x.1].kind)).count();
        // Two amides on one carbon ("cyclopropane-1,1-dicarboxamide"): N¹ can't tell them apart.
        if amides > 1 {
            let mut ls: Vec<&String> = principal.iter().filter(|x| is_amide(self.groups[x.1].kind)).map(|x| &labels[x.0]).collect();
            let n = ls.len();
            ls.sort();
            ls.dedup();
            let substituted = principal.iter().filter(|x| is_amide(self.groups[x.1].kind)).any(|x| self.groups[x.1].extra.is_some_and(|nn| m.adj[nn].len() > 1));
            if ls.len() != n && substituted {
                return None;
            }
        }
        for &(p, gi) in &principal {
            let g = &self.groups[gi];
            if !is_amide(g.kind) {
                continue;
            }
            let Some(nn) = g.extra else { continue };
            // The atom the N hangs from: the C=O / C=S carbon, or the sulfonyl S.
            let head = if matches!(g.kind, Fg::Sulfonamide | Fg::Sulfinamide) { g.atoms[0] } else { g.c };
            let nloc = match labels[p].parse::<u16>() {
                Ok(n) if amides > 1 => format!("N{}", crate::elements::superscript_number(n)),
                Err(_) if amides > 1 => return None,
                _ => "N".to_string(),
            };
            for &(x, _) in &m.adj[nn] {
                if x != head {
                    let mut bl = set.clone();
                    bl.insert(nn);
                    bl.insert(g.c);
                    bl.extend(g.atoms.iter().copied());
                    prefixes.push((nloc.clone(), self.sub_name(nn, x, &bl)?));
                }
            }
        }
        // Groups on a hydrazide's nitrogens: "N′-[(E)-benzylidene]", "N-methyl".
        let hydrazides: Vec<usize> = principal.iter().filter(|x| self.groups[x.1].kind == Fg::Hydrazide).map(|x| x.1).collect();
        if hydrazides.len() > 1 {
            return None;
        }
        for &gi in &hydrazides {
            let g = &self.groups[gi];
            let (nn, n2) = (g.atoms[1], g.atoms[2]);
            let mut bl = set.clone();
            bl.extend([nn, n2, g.c]);
            for (at, from, skip) in [("N", nn, [g.c, n2]), ("N′", n2, [nn, nn])] {
                for &(x, _) in &m.adj[from] {
                    if !skip.contains(&x) {
                        prefixes.push((at.to_string(), self.sub_name(from, x, &bl)?));
                    }
                }
            }
        }
        let ium: Vec<usize> = (0..atoms.len()).filter(|&k| ring_cation(m, atoms[k])).collect();
        // A ring cation named in the parent only when it is the cation the name is built on.
        if !ium.is_empty() && (self.ium != sys || sys.is_none()) {
            return None;
        }
        Some(Numbered { atoms, labels, sys, principal, doubles, compound, triples, prefixes, indicated, added, hydro, ium })
    }

    /// Ureas and thioureas as the parent (P-66.1.6.1): "phenylurea", "N,N′-dimethylurea",
    /// "N-(4-chlorophenyl)-N′-methylthiourea", when they are the main group: a urea is an amide
    /// of carbonic acid, after carboxamides; a thiourea after thioamides.
    fn urea_name(&self) -> Option<String> {
        let m = self.m;
        let plain_n = |n: usize| m.el[n] == 7 && m.chg[n] == 0 && m.sys_of[n].is_none() && m.adj[n].iter().all(|y| y.1 == 1 && (m.is_c(y.0) || (m.el[y.0] == 16 && m.deg(y.0) == 4) || (m.el[y.0] == 8 && m.sys_of[y.0].is_none() && m.adj[y.0].iter().all(|z| z.0 == n || m.is_c(z.0)))));
        let centres: Vec<(usize, usize, u8)> = (0..m.el.len())
            .filter_map(|c| {
                if !m.is_c(c) || m.sys_of[c].is_some() || m.deg(c) != 3 {
                    return None;
                }
                let x = m.adj[c].iter().find(|y| y.1 == 2 && matches!(m.el[y.0], 8 | 16 | 34) && m.deg(y.0) == 1)?;
                let ns = m.adj[c].iter().filter(|y| y.1 == 1 && plain_n(y.0)).count();
                (ns == 2).then_some((c, x.0, m.el[x.0]))
            })
            .collect();
        if centres.is_empty() {
            return self.guanidine_name(&plain_n);
        }
        let [(c, x, xel)] = centres[..] else { return None };
        let thio = xel != 8;
        // A more senior group elsewhere names the urea as a prefix instead.
        let others = self.groups.iter().filter(|g| g.c != c).map(|g| g.kind).max();
        let limit = if thio { Fg::Thioamide } else { Fg::Amide };
        if others.is_some_and(|k| k >= limit) || self.ium.is_some() {
            return None;
        }
        let ns: Vec<usize> = m.adj[c].iter().filter(|y| y.0 != x).map(|y| y.0).collect();
        let blocked: HashSet<usize> = [c, x, ns[0], ns[1]].into_iter().collect();
        let mut per: Vec<Vec<String>> = Vec::new();
        for &n in &ns {
            let mut v = Vec::new();
            for &(y, _) in &m.adj[n] {
                if y != c {
                    v.push(self.sub_name(n, y, &blocked)?);
                }
            }
            v.sort_by(|a, b| alpha_cmp(a, b));
            per.push(v);
        }
        // N is the nitrogen with more groups; with as many, the one whose first group is cited
        // first (lowest locants, then alphabetical order).
        if per[1].len() > per[0].len() || (per[1].len() == per[0].len() && per[1].first().is_some_and(|b| per[0].first().is_none_or(|a| alpha_cmp(b, a) == std::cmp::Ordering::Less))) {
            per.swap(0, 1);
        }
        let mut prefixes = Vec::new();
        for (loc, v) in [("N", &per[0]), ("N′", &per[1])] {
            for g in v {
                prefixes.push((loc.to_string(), g.clone()));
            }
        }
        let word = match xel {
            16 => "thiourea",
            34 => "selenourea",
            _ => "urea",
        };
        if prefixes.len() == 1 {
            return Some(format!("{}{}", paren_if_complex(&prefixes[0].1), word));
        }
        Some(format!("{}{}", assemble_list(&prefixes, false), word))
    }

    /// Guanidines, (R)N–C(=NR)–N(R): "N-phenylguanidine", "N,N-dimethyl-N″-phenylguanidine",
    /// named like ureas (after amides); N″ is the nitrogen joined by the double bond.
    fn guanidine_name(&self, plain_n: &dyn Fn(usize) -> bool) -> Option<String> {
        let m = self.m;
        // Also =NH₂⁺: "guanidinium".
        let imine_n = |n: usize| m.el[n] == 7 && (m.chg[n] == 0 || (m.chg[n] == 1 && m.deg(n) == 1)) && m.sys_of[n].is_none() && m.adj[n].iter().filter(|y| y.1 == 2).count() == 1 && m.adj[n].iter().all(|y| y.1 == 2 || m.is_c(y.0));
        let centres: Vec<(usize, usize)> = (0..m.el.len())
            .filter_map(|c| {
                if !m.is_c(c) || m.sys_of[c].is_some() || m.deg(c) != 3 {
                    return None;
                }
                let x = m.adj[c].iter().find(|y| y.1 == 2 && imine_n(y.0))?;
                let ns = m.adj[c].iter().filter(|y| y.1 == 1 && plain_n(y.0)).count();
                (ns == 2).then_some((c, x.0))
            })
            .collect();
        // Several (biguanides): the centre that takes the most prefixes, then the name cited first.
        if centres.len() > 1 {
            let mut names: Vec<(std::cmp::Reverse<usize>, String)> = centres.iter().filter_map(|&cx| self.guanidine_at(cx).map(|(k, n)| (std::cmp::Reverse(k), n))).collect();
            names.sort();
            return names.into_iter().next().map(|x| x.1);
        }
        let [cx] = centres[..] else { return None };
        self.guanidine_at(cx).map(|x| x.1)
    }

    /// The guanidine named at centre `c` with its imine N `x`: (number of prefixes, name).
    fn guanidine_at(&self, (c, x): (usize, usize)) -> Option<(usize, String)> {
        let m = self.m;
        let others = self.groups.iter().filter(|g| g.c != c).map(|g| g.kind).max();
        let cation = m.chg[x] == 1;
        // A guanidinium cation is senior to the neutral groups (P-41).
        let anion = self.groups.iter().any(|g| match g.kind {
            Fg::Acid => m.chg[g.atoms[1]] < 0,
            Fg::SulfonicAcid => m.chg[g.atoms[3]] < 0,
            Fg::Olate => true,
            _ => false,
        });
        if (!cation && others.is_some_and(|k| k >= Fg::Amide)) || (cation && anion) || self.ium.is_some() {
            return None;
        }
        let ns: Vec<usize> = m.adj[c].iter().filter(|y| y.0 != x).map(|y| y.0).collect();
        let blocked: HashSet<usize> = [c, x, ns[0], ns[1]].into_iter().collect();
        let groups_on = |n: usize| -> Option<Vec<String>> {
            let mut v = Vec::new();
            for &(y, _) in &m.adj[n] {
                if y != c {
                    v.push(self.sub_name(n, y, &blocked)?);
                }
            }
            v.sort_by(|a, b| alpha_cmp(a, b));
            Some(v)
        };
        let mut per = vec![groups_on(ns[0])?, groups_on(ns[1])?];
        if per[1].len() > per[0].len() || (per[1].len() == per[0].len() && per[1].first().is_some_and(|b| per[0].first().is_none_or(|a| alpha_cmp(b, a) == std::cmp::Ordering::Less))) {
            per.swap(0, 1);
        }
        let imino = groups_on(x)?;
        let mut prefixes = Vec::new();
        for (loc, v) in [("N", &per[0]), ("N′", &per[1]), ("N″", &imino)] {
            for g in v {
                prefixes.push((loc.to_string(), g.clone()));
            }
        }
        let word = if cation { "guanidinium" } else { "guanidine" };
        if prefixes.is_empty() {
            return Some((0, word.into()));
        }
        Some((prefixes.len(), format!("{}{}", assemble_list(&prefixes, false), word)))
    }

    /// Indicated hydrogen, added hydrogen and hydro positions of a named ring system, compared
    /// with its fully unsaturated form. `ketones`: positions with a main C=O.
    fn ring_hydrogen(&self, t: &Template, atoms: &[usize], ketones: &[usize]) -> Option<(Vec<usize>, Option<usize>, Vec<usize>)> {
        if t.saturated || t.fixed_prefix.is_some() {
            return Some((Vec::new(), None, Vec::new()));
        }
        let m = self.m;
        // Spiro systems with a fused component: the spiro atom and saturated components
        // ("cyclohexane") take no part.
        let fixed = crate::spirofused::fixed(t).unwrap_or_default();
        let parent_exists = |t: &Template, ind: &[usize]| parent_exists(t, &ind.iter().chain(fixed.iter()).copied().collect::<Vec<_>>());
        let tdeg = |k: usize| t.bonds.iter().filter(|b| b.0 as usize == k || b.1 as usize == k).count();
        let mut r: Vec<usize> = (0..atoms.len())
            .filter(|&k| {
                let el = t.atoms[k].0;
                let can = !matches!(el, 8 | 16 | 34 | 52 | 5) && !(matches!(el, 7 | 15 | 33 | 51 | 83) && tdeg(k) == 3);
                can && !fixed.contains(&k) && !m.ring_unsaturated(atoms[k]) && !ketones.contains(&k)
            })
            .collect();
        r.sort_by_key(|&k| locant_key(t.atoms[k].1));
        // A fusion N⁺ with a ring double bond takes the place of the indicated hydrogen:
        // "4H-quinolizine", but "quinolizin-5-ium".
        let fusion_cations = (0..atoms.len()).filter(|&k| ((t.atoms[k].0 == 7 && tdeg(k) == 3) || (matches!(t.atoms[k].0, 8 | 16 | 34) && tdeg(k) == 2)) && m.chg[atoms[k]] == 1 && m.ring_unsaturated(atoms[k])).count();
        // It changes how many ring atoms need a double bond by one: "quinolizin-5-ium" needs
        // none, "1H-imidazo[1,2-a]pyridin-4-ium" one more than the neutral parent.
        let ti = t.indicated.abs_diff(fusion_cations);
        if r.len() < ti {
            // The indicated hydrogen sits on the C=O carbon itself ("2H-chromen-2-one").
            let mut ks: Vec<usize> = ketones.to_vec();
            ks.sort_by_key(|&k| locant_key(t.atoms[k].1));
            let need = ti - r.len();
            if ks.len() < need {
                return None;
            }
            let mut ind = r.clone();
            ind.extend(ks.into_iter().take(need));
            ind.sort_by_key(|&k| locant_key(t.atoms[k].1));
            return Some((ind, None, Vec::new()));
        }
        // IUPAC P-31.1.4.2.4: indicated hydrogen goes on the C=O carbon when it can, and the
        // other saturated positions are "hydro": "2,3-dihydro-4H-1-benzopyran-4-one",
        // "1,3-dihydro-2H-indol-2-one". Added hydrogen ("pyridin-2(1H)-one") is only for rings
        // that have no indicated hydrogen.
        if ti > 0 && !ketones.is_empty() {
            let mut ks: Vec<usize> = ketones.to_vec();
            ks.sort_by_key(|&k| locant_key(t.atoms[k].1));
            let mut ind: Vec<usize> = ks.into_iter().take(ti).collect();
            let mut rest = r.clone();
            while ind.len() < ti && !rest.is_empty() {
                ind.push(rest.remove(0));
            }
            if ind.len() == ti && rest.len() % 2 == 0 && (fusion_cations > 0 || parent_exists(t, &ind)) {
                ind.sort_by_key(|&k| locant_key(t.atoms[k].1));
                return Some((ind, None, rest));
            }
        }
        let indicated = r[..ti].to_vec();
        let mut rest = r[ti..].to_vec();
        let mut added = None;
        if !ketones.is_empty() && rest.len() % 2 == 1 {
            added = Some(rest.remove(0));
        }
        if rest.len() % 2 == 1 {
            return None;
        }
        Some((indicated, added, rest))
    }

    /// The name of the group that starts at `b` (attached to `a`), not entering `blocked`.
    /// A one-atom group with an isotope label gets the nuclide in front, the way labelled
    /// compounds are named: "[¹⁸F]fluoro", "[¹³C]methyl", "[¹⁸O]oxo".
    /// A chain of like chalcogen atoms from `b` (bound to `a`), ending in hydrogen or a carbon
    /// group: "disulfanyl", "(methyldisulfanyl)", "[(propan-2-yl)diselanyl]" (P-63.3, P-63.4).
    fn chalcogen_chain(&self, a: usize, b: usize, blocked: &HashSet<usize>, word: &str) -> Option<String> {
        let m = self.m;
        let el = m.el[b];
        let mut bl = blocked.clone();
        let (mut prev, mut cur, mut k) = (a, b, 1);
        let end = loop {
            bl.insert(cur);
            if m.chg[cur] != 0 || m.sys_of[cur].is_some() || m.adj[cur].iter().any(|x| x.1 != 1) {
                return None;
            }
            let next: Vec<usize> = m.adj[cur].iter().map(|x| x.0).filter(|&x| x != prev).collect();
            match next.as_slice() {
                [] => break None,
                [x] if m.el[*x] == el => {
                    prev = cur;
                    cur = *x;
                    k += 1;
                }
                [x] if m.is_c(*x) => break Some(*x),
                // An alkoxy end: "(ethoxydisulfanyl)".
                [x] if el == 16 && m.el[*x] == 8 && m.chg[*x] == 0 && m.sys_of[*x].is_none() && m.deg(*x) == 2 && m.adj[*x].iter().all(|y| y.0 == cur || m.is_c(y.0)) => break Some(*x),
                _ => return None,
            }
        };
        let chain = format!("{}{}", *MULT.get(k)?, word);
        match end {
            None => Some(chain),
            Some(x) => Some(format!("{}{}", paren_if_complex(&self.sub_name(cur, x, &bl)?), chain)),
        }
    }

    fn sub_name(&self, a: usize, b: usize, blocked: &HashSet<usize>) -> Option<String> {
        let m = self.m;
        let name = self.sub_name_unlabelled(a, b, blocked)?;
        if m.iso[b] != 0 && m.sys_of[b].is_none() && m.deg(b) == 1 {
            return Some(format!("{}{}", nuclide(m.el[b], m.iso[b]), name));
        }
        Some(name)
    }

    fn sub_name_unlabelled(&self, a: usize, b: usize, blocked: &HashSet<usize>) -> Option<String> {
        let m = self.m;
        let ob = m.order(a, b);
        let mut bl = blocked.clone();
        bl.insert(b);
        bl.insert(a);
        let others: Vec<usize> = m.adj[b].iter().map(|x| x.0).filter(|&x| x != a).collect();
        // Any atom of a ring system (a ring nitrogen too) is named through its ring:
        // "(piperazin-1-yl)", "(pyridin-3-yl)".
        if let Some(si) = m.sys_of[b] {
            return self.ring_group(si, a, b, blocked);
        }
        match m.el[b] {
            9 => return Some("fluoro".into()),
            17 => return Some("chloro".into()),
            35 => return Some("bromo".into()),
            // "(dichloro-λ³-iodanyl)", "[bis(acetyloxy)-λ³-iodanyl]".
            53 if others.len() == 2 && m.chg[b] == 0 => {
                let mut names = Vec::new();
                for &x in &others {
                    names.push(self.sub_name(b, x, &bl)?);
                }
                return Some(format!("({}-λ³-iodanyl)", mononuclear(&names)));
            }
            53 => return Some("iodo".into()),
            8 => {
                if ob == 2 {
                    return Some("oxo".into());
                }
                if others.is_empty() {
                    // "oxido": the O⁻ of an N-oxide ("1-oxidopyridin-1-ium") or of an enolate
                    // in a ring named by another group.
                    // Also on a P or S group's atom: "[methyl(oxido)phosphoryl]" (P-72.6).
                    if m.chg[b] == -1 && ((m.el[a] == 7 && m.chg[a] == 1) || (m.is_c(a) && m.chg[a] == 0) || (matches!(m.el[a], 15 | 16) && m.chg[a] == 0)) {
                        return Some("oxido".into());
                    }
                    return if m.chg[b] == 0 { Some("hydroxy".into()) } else { None };
                }
                let x = others[0];
                if others.len() == 1 && m.sys_of[x].is_none() && hydride_word(m.el[x], true).is_some() {
                    // "[tert-butyldi(methyl)silyl]oxy", "(trimethylsilyl)oxy".
                    let r = self.sub_name(b, x, &bl)?;
                    let bare = hydride_word(m.el[x], true).unwrap_or("");
                    let r = if r != bare && !r.starts_with('(') { format!("({})", r) } else { r };
                    return Some(format!("{}oxy", r));
                }
                // R–O–NO₂: "(nitrooxy)".
                if others.len() == 1 && m.is_nitro(x) {
                    return Some("(nitrooxy)".into());
                }
                // R–O–OH: "hydroperoxy".
                if others.len() == 1 && m.el[x] == 8 && m.deg(x) == 1 && m.chg[x] == 0 {
                    return Some("hydroperoxy".into());
                }
                // R–O–O–: "(tert-butylperoxy)".
                if others.len() == 1 && m.el[x] == 8 && m.sys_of[x].is_none() {
                    let ys: Vec<usize> = m.adj[x].iter().map(|y| y.0).filter(|&y| y != b).collect();
                    if let [y] = ys[..] {
                        let mut bl2 = bl.clone();
                        bl2.insert(x);
                        let r = self.sub_name(x, y, &bl2)?;
                        // "(tert-butylperoxy)", "[(2-methyloxan-2-yl)peroxy]".
                        let inner = strip_paren(&r);
                        let r = if inner.contains(|c: char| c.is_ascii_digit() || c == '(') { format!("({})", inner) } else { inner.to_string() };
                        return Some(format!("({}peroxy)", r));
                    }
                }
                // "aminooxy", "[(4-methylbenzene-1-sulfonyl)oxy]", "[(diethoxyphosphoryl)oxy]".
                // Also P(III): "[(diphenylphosphanyl)oxy]".
                let acid_like = |x: usize| (m.el[x] == 16 && m.adj[x].iter().any(|y| y.1 == 2 && m.el[y.0] == 8)) || (m.el[x] == 15 && m.adj[x].iter().any(|y| y.1 == 2 && matches!(m.el[y.0], 8 | 16))) || (m.el[x] == 15 && m.deg(x) == 3 && m.adj[x].iter().all(|y| y.1 == 1 && (m.is_c(y.0) || y.0 == b)));
                // Also an oxime ether's O–N=C: "{[(E)-benzylideneamino]oxy}".
                let n_ok = |x: usize| m.adj[x].iter().all(|y| y.1 == 1) || (m.sys_of[x].is_none() && m.deg(x) == 2 && m.adj[x].iter().any(|y| y.1 == 2 && m.is_c(y.0)));
                if others.len() == 1 && m.chg[x] == 0 && ((m.el[x] == 7 && n_ok(x) && m.sys_of[x].is_none_or(|_| !m.aro.iter().any(|&(p, q)| p == x || q == x))) || (m.sys_of[x].is_none() && acid_like(x))) {
                    let r = self.sub_name(b, x, &bl)?;
                    // "(phosphonooxy)", "(sulfooxy)": enclosed like other compound prefixes.
                    if matches!(r.as_str(), "phosphono" | "phosphonato" | "sulfo") {
                        return Some(format!("({}oxy)", r));
                    }
                    return Some(format!("{}oxy", paren_if_complex(&r)));
                }
                // O–S–R (a sulfenate seen from its O): "[(ethoxydisulfanyl)oxy]".
                if others.len() == 1 && m.el[x] == 16 && m.chg[x] == 0 && m.sys_of[x].is_none() && m.deg(x) == 2 && m.adj[x].iter().all(|y| y.1 == 1) {
                    let r = self.sub_name(b, x, &bl)?;
                    let r = if r.starts_with(['(', '[', '{']) { r } else { format!("({})", r) };
                    return Some(format!("({}oxy)", r));
                }
                // Also a ring P, Si, B…: "[(2-oxo-1,3,2-dioxaphosphinan-2-yl)oxy]".
                if others.len() == 1 && !m.is_c(x) && m.sys_of[x].is_some() && m.chg[x] == 0 && !matches!(m.el[x], 7 | 8 | 16) {
                    let r = self.sub_name(b, x, &bl)?;
                    return Some(format!("{}oxy", paren_if_complex(&r)));
                }
                if !m.is_c(x) || others.len() > 1 {
                    return None;
                }
                let r = self.sub_name(b, x, &bl)?;
                if m.double_o(x).is_some() && m.sys_of[x].is_none() {
                    // O-C(=O)R: acyloxy ("acetyloxy").
                    return Some(format!("{}oxy", paren_if_complex(&r)));
                }
                return Some(oxy(&r));
            }
            7 => {
                if m.is_nitro(b) {
                    return Some("nitro".into());
                }
                // –N=S=O, –N=Se=O: "(sulfinylamino)", "(seleninylamino)".
                if ob == 1 && others.len() == 1 && m.chg[b] == 0 && m.order(b, others[0]) == 2 {
                    let x = others[0];
                    if matches!(m.el[x], 16 | 34) && m.chg[x] == 0 && m.deg(x) == 2 && m.sys_of[x].is_none() && m.adj[x].iter().any(|y| m.el[y.0] == 8 && y.1 == 2 && m.deg(y.0) == 1) {
                        return Some(if m.el[x] == 16 { "(sulfinylamino)" } else { "(seleninylamino)" }.into());
                    }
                }
                // Azido: –N=N⁺=N⁻ (or –N⁻–N⁺≡N).
                if ob == 1 && others.len() == 1 && m.el[others[0]] == 7 && m.chg[others[0]] == 1 && m.deg(others[0]) == 2 {
                    let n2 = others[0];
                    let o12 = m.order(b, n2);
                    let n3 = m.adj[n2].iter().map(|x| x.0).find(|&x| x != b);
                    if let Some(n3) = n3 {
                        let o23 = m.order(n2, n3);
                        let ok = m.el[n3] == 7
                            && m.deg(n3) == 1
                            && ((m.chg[b] == 0 && o12 == 2 && m.chg[n3] == -1 && o23 == 2) || (m.chg[b] == -1 && o12 == 1 && m.chg[n3] == 0 && o23 == 3));
                        if ok {
                            return Some("azido".into());
                        }
                    }
                }
                // A protonated amine as a prefix: "azaniumyl", "(dimethylazaniumyl)".
                // Also an amine oxide: "[dimethyl(oxido)azaniumyl]".
                let o_minus = |x: usize| m.el[x] == 8 && m.chg[x] == -1 && m.deg(x) == 1;
                let quaternary = m.chg[b] == 1 && m.el[b] == 7 && m.deg(b) == 4 && m.sys_of[b].is_none() && m.adj[b].iter().all(|x| (m.is_c(x.0) || o_minus(x.0)) && x.1 == 1) && m.adj[b].iter().filter(|x| o_minus(x.0)).count() <= 1;
                // Also an NH₃⁺ on a ring N: "1-azaniumylpiperidine".
                if (aminium(m, b) || quaternary || nh3_on_n(m, b)) && ob == 1 {
                    let mut names = Vec::new();
                    for &x in &others {
                        names.push(if o_minus(x) { "oxido".to_string() } else { self.sub_name(b, x, &bl)? });
                    }
                    return Some(if names.is_empty() { "azaniumyl".into() } else { group_on(&names, "azaniumyl") });
                }
                // =N⁺=N⁻: "diazo".
                if ob == 2 && m.chg[b] == 1 && others.len() == 1 && m.chg[others[0]] == -1 && m.el[others[0]] == 7 && m.order(b, others[0]) == 2 {
                    return Some("diazo".into());
                }
                // R–N⁺≡C⁻: "isocyano".
                if ob == 1 && m.chg[b] == 1 && others.len() == 1 && m.chg[others[0]] == -1 && m.order(b, others[0]) == 3 {
                    return Some("isocyano".into());
                }
                // A nitrone joined by its C=N: "[methyl(oxido)azaniumylidene]".
                // Also an iminium N joined by its C=N: "(dimethylazaniumylidene)".
                if ob == 2 && m.chg[b] == 1 && m.sys_of[b].is_none() && (others.iter().any(|&x| m.el[x] == 8 && m.chg[x] == -1) || (!others.is_empty() && others.iter().all(|&x| m.is_c(x)))) && others.iter().all(|&x| m.order(b, x) == 1) {
                    let mut names = Vec::new();
                    for &x in &others {
                        names.push(if m.el[x] == 8 && m.chg[x] == -1 { "oxido".to_string() } else { self.sub_name(b, x, &bl)? });
                    }
                    let inner = group_on(&names, "azaniumylidene");
                    let inner = if inner.starts_with(['(', '[', '{']) { inner } else { format!("({})", inner) };
                    return Some(match self.desc.bond(a, b) {
                        Some(c) => format!("(({})-{})", c, strip_paren(&inner)),
                        None => inner,
                    });
                }
                // An azoxy group with its O on this N, the one next to the parent: "(phenyl-NNO-azoxy)"
                // (P-68.3.1.3.3.1; "NNO" read from the group R towards the parent).
                if ob == 1 && m.chg[b] == 1 && m.sys_of[b].is_none() && others.len() == 2 && others.iter().any(|&x| o_minus(x)) {
                    if let Some(&n2) = others.iter().find(|&&x| m.el[x] == 7 && m.chg[x] == 0 && m.order(b, x) == 2 && m.deg(x) == 2) {
                        let mut bl = bl.clone();
                        bl.extend(others.iter().copied());
                        let x = m.adj[n2].iter().map(|y| y.0).find(|&y| y != b)?;
                        return self.azoxy_word(b, n2, x, "NNO", &bl);
                    }
                }
                if m.chg[b] != 0 {
                    return None;
                }
                // "nitroso", "isocyanato", "isothiocyanato".
                if ob == 1 && others.len() == 1 && m.order(b, others[0]) == 2 {
                    let x = others[0];
                    if m.el[x] == 8 && m.deg(x) == 1 {
                        return Some("nitroso".into());
                    }
                    if m.is_c(x) && m.deg(x) == 2 {
                        if let Some(&(y, 2)) = m.adj[x].iter().find(|z| z.0 != b) {
                            if m.deg(y) == 1 && m.el[y] == 16 {
                                return Some("isothiocyanato".into());
                            }
                            if m.deg(y) == 1 && m.el[y] == 8 {
                                return Some("isocyanato".into());
                            }
                            if m.deg(y) == 1 && m.el[y] == 34 {
                                return Some("isoselenocyanato".into());
                            }
                        }
                    }
                }
                // =N–R: "imino", "(hydroxyimino)", "(phenylimino)", "(2-phenylhydrazinylidene)".
                if ob == 2 {
                    let ez = |inner: String| match self.desc.bond(a, b) {
                        Some(c) => format!("(({})-{})", c, strip_paren(&inner)),
                        None => inner,
                    };
                    return match others.as_slice() {
                        [] => Some("imino".into()),
                        [x] if m.order(b, *x) == 1 && m.is_nitro(*x) => Some(ez("(nitroimino)".into())),
                        [x] if m.order(b, *x) == 1 && m.el[*x] == 7 && m.sys_of[*x].is_none() && m.chg[*x] == 0 => {
                            let mut subs = Vec::new();
                            for &(y, k) in &m.adj[*x] {
                                if y != b {
                                    // An azine's N=C: "(2-benzylidenehydrazinylidene)".
                                    if k != 1 && !(k == 2 && m.is_c(y)) {
                                        return None;
                                    }
                                    let mut bl2 = bl.clone();
                                    bl2.insert(*x);
                                    subs.push(("2".to_string(), self.sub_name(*x, y, &bl2)?));
                                }
                            }
                            Some(ez(if subs.is_empty() { "hydrazinylidene".into() } else { format!("({}hydrazinylidene)", assemble_list(&subs, false)) }))
                        }
                        // Also a ring N: "[(4H-1,2,4-triazol-4-yl)imino]".
                        // And a sulfonyl or sulfinyl S: "[(4-methylbenzene-1-sulfonyl)imino]".
                        [x] if m.order(b, *x) == 1 && (m.is_c(*x) || m.el[*x] == 8 || (m.el[*x] == 7 && m.sys_of[*x].is_some() && m.chg[*x] == 0) || (m.el[*x] == 16 && m.chg[*x] == 0 && m.sys_of[*x].is_none() && m.adj[*x].iter().any(|y| y.1 == 2 && m.el[y.0] == 8))) => {
                            let r = self.sub_name(b, *x, &bl)?;
                            Some(ez(format!("({}imino)", paren_if_complex(&r))))
                        }
                        _ => None,
                    };
                }
                // Nitrogen chains: triazenyl (N–N=N), diazenyl (N=N). An N-nitro group is a
                // "nitro" on the amino group ("nitroamino", "[methyl(nitro)amino]").
                // A ring nitrogen there is a group on the amino N: "[(morpholin-4-yl)amino]".
                let ring_n = |x: usize| m.el[x] == 7 && m.sys_of[x].is_some() && m.chg[x] == 0 && m.order(b, x) == 1;
                if let Some(&n2) = others.iter().find(|&&x| m.el[x] == 7 && !m.is_nitro(x) && !ring_n(x)) {
                    return self.nitrogen_chain(a, b, n2, &bl);
                }
                if ob != 1 {
                    return None;
                }
                // N=C: "{[(thiophen-2-yl)methylidene]amino}", "[(1-ethoxyethylidene)amino]".
                if ob == 1 && others.len() == 1 && m.order(b, others[0]) == 2 && (m.is_c(others[0]) || m.el[others[0]] == 15) {
                    let r = self.sub_name(b, others[0], &bl)?;
                    return Some(format!("({}amino)", paren_if_complex(&r)));
                }
                // Carbon groups, and sulfonyl groups ("(methanesulfonyl)amino",
                // "[(4-methylbenzene-1-sulfonyl)amino]").
                let sulfonyl = |x: usize| {
                    let oxo = m.adj[x].iter().filter(|y| m.el[y.0] == 8 && y.1 == 2).count();
                    m.el[x] == 16 && m.chg[x] == 0 && m.sys_of[x].is_none() && ((oxo == 2 && m.deg(x) == 4) || (oxo == 1 && m.deg(x) == 3))
                };
                // Also one OH or OR: "(hydroxyamino)", "[methoxy(methyl)amino]".
                let oxy_on_n = |x: usize| m.el[x] == 8 && m.chg[x] == 0 && m.sys_of[x].is_none() && m.adj[x].iter().all(|y| y.0 == b || (m.is_c(y.0) && m.double_o(y.0).is_none()) || (matches!(m.el[y.0], 14 | 32 | 50) && m.chg[y.0] == 0));
                // And silyl groups: "bis(trimethylsilyl)amino".
                let silyl = |x: usize| matches!(m.el[x], 14 | 32 | 50) && m.chg[x] == 0 && m.order(b, x) == 1;
                // And R–S–N: "{[(2-nitrophenyl)sulfanyl]amino}" (a sulfenamide).
                let sulfanyl_on_n = |x: usize| m.el[x] == 16 && m.chg[x] == 0 && m.sys_of[x].is_none() && m.deg(x) == 2 && m.adj[x].iter().all(|y| y.0 == b || m.is_c(y.0));
                // And phosphorus groups: "{[phenoxy(…)phosphoryl]amino}", "bis(diphenylphosphanyl)amino".
                let phosphorus = |x: usize| m.el[x] == 15 && m.chg[x] == 0 && m.sys_of[x].is_none() && m.order(b, x) == 1;
                if others.iter().filter(|&&x| m.el[x] == 8).count() > 1 || others.iter().any(|&x| !m.is_c(x) && !sulfonyl(x) && !m.is_nitro(x) && !oxy_on_n(x) && !sulfanyl_on_n(x) && !phosphorus(x) && !ring_n(x) && !silyl(x)) || m.adj[b].iter().any(|x| x.1 != 1) {
                    return None;
                }
                if others.is_empty() {
                    return Some("amino".into());
                }
                if others.len() == 1 && m.is_nitro(others[0]) {
                    return Some("(nitroamino)".into());
                }
                let mut names: Vec<String> = Vec::new();
                for &x in &others {
                    let n = self.sub_name(b, x, &bl)?;
                    // "{[(2-nitrophenyl)sulfanyl]amino}": a compound prefix stays enclosed; so does
                    // "{[tert-butyl(dimethyl)silyl]oxy}".
                    let n = if (sulfanyl_on_n(x) || (oxy_on_n(x) && n.contains(['(', '[']))) && strip_paren(&n) == n { format!("({})", n) } else { n };
                    names.push(n);
                }
                if names.len() == 1 && names[0] == "acetyl" {
                    return Some("acetamido".into());
                }
                // H₂N–C(=NH)–NH–: "carbamimidamido" (P-66.4.1.2.1.3).
                if names.len() == 1 && names[0] == "carbamimidoyl" {
                    return Some("carbamimidamido".into());
                }
                return Some(group_on(&names, "amino"));
            }
            16 => {
                // =S: "sulfanylidene" (P-66.? "thioxo" in older names).
                if ob == 2 && others.is_empty() && m.chg[b] == 0 {
                    return Some("sulfanylidene".into());
                }
                // A sulfoxonium ylide =S(=O)R₂: "[dimethyl(oxo)-λ⁶-sulfanylidene]".
                if m.chg[b] == 0 && ob == 2 && m.is_c(a) && m.deg(b) == 4 {
                    let oth: Vec<(usize, u8)> = m.adj[b].iter().copied().filter(|x| x.0 != a).collect();
                    let oxo = oth.iter().filter(|x| m.el[x.0] == 8 && x.1 == 2 && m.deg(x.0) == 1).count();
                    let cs: Vec<usize> = oth.iter().filter(|x| x.1 == 1 && m.is_c(x.0)).map(|x| x.0).collect();
                    if oxo == 1 && cs.len() == 2 {
                        let mut names = vec!["oxo".to_string()];
                        for &c in &cs {
                            names.push(self.sub_name(b, c, &bl)?);
                        }
                        return Some(format!("({}-λ⁶-sulfanylidene)", mononuclear(&names)));
                    }
                }
                if ob != 1 {
                    return None;
                }
                if others.is_empty() {
                    return Some("sulfanyl".into());
                }
                let oth: Vec<(usize, u8)> = m.adj[b].iter().copied().filter(|x| x.0 != a).collect();
                // R–S(=O)(=NH)–: "(methanesulfonimidoyl)" (P-65.3.2.3).
                // R–S(=NX)–: "[N-(trifluoroacetyl)methanesulfinimidoyl]".
                if m.chg[b] == 0 && ob == 1 && oth.len() == 2 {
                    let imino: Vec<usize> = oth.iter().filter(|x| m.el[x.0] == 7 && x.1 == 2 && m.chg[x.0] == 0 && m.sys_of[x.0].is_none() && m.deg(x.0) <= 2).map(|x| x.0).collect();
                    if let ([n], Some(&(c, 1))) = (&imino[..], oth.iter().find(|x| m.is_c(x.0))) {
                        let r = self.sub_name(b, c, &bl)?;
                        let acyl = acyl_prefix(&r, "sulfinimidoyl");
                        let Some(&(x, 1)) = m.adj[*n].iter().find(|y| y.0 != b) else { return Some(acyl) };
                        let mut bl2 = bl.clone();
                        bl2.insert(*n);
                        let g = self.sub_name(*n, x, &bl2)?;
                        let g = if is_complex(strip_paren(&g)) || g.contains('(') { format!("({})", strip_paren(&g)) } else { g };
                        return Some(format!("(N-{}{})", g, strip_paren(&acyl)));
                    }
                }
                if m.chg[b] == 0 && oth.len() == 3 {
                    let oxo = oth.iter().filter(|x| m.el[x.0] == 8 && x.1 == 2 && m.deg(x.0) == 1).count();
                    let imino: Vec<usize> = oth.iter().filter(|x| m.el[x.0] == 7 && x.1 == 2 && m.chg[x.0] == 0 && m.sys_of[x.0].is_none() && m.deg(x.0) <= 2).map(|x| x.0).collect();
                    // Also on a ring N: "(N-phenylazepane-1-sulfonimidoyl)".
                    let ring_n = |x: usize| m.el[x] == 7 && m.chg[x] == 0 && m.sys_of[x].is_some() && m.adj[x].iter().all(|y| y.1 == 1);
                    if let (1, [n], Some(&(c, 1))) = (oxo, &imino[..], oth.iter().find(|x| x.1 == 1 && (m.is_c(x.0) || ring_n(x.0)))) {
                        let r = self.sub_name(b, c, &bl)?;
                        let acyl = acyl_prefix(&r, "sulfonimidoyl");
                        // A group on the N: "[N-(trifluoroacetyl)methanesulfonimidoyl]".
                        let Some(&(x, 1)) = m.adj[*n].iter().find(|y| y.0 != b) else { return Some(acyl) };
                        let mut bl2 = bl.clone();
                        bl2.insert(*n);
                        let g = self.sub_name(*n, x, &bl2)?;
                        let g = if is_complex(strip_paren(&g)) || g.contains('(') { format!("({})", strip_paren(&g)) } else { g };
                        return Some(format!("(N-{}{})", g, strip_paren(&acyl)));
                    }
                }
                // S=N, S=C (sulfilimines, sulfoximines, ylides) aren't named here.
                if oth.iter().any(|x| x.1 != 1 && !(m.el[x.0] == 8 && x.1 == 2)) {
                    return None;
                }
                let dbl_os = oth.iter().filter(|x| m.el[x.0] == 8 && x.1 == 2).count();
                let singles: Vec<usize> = oth.iter().filter(|x| x.1 == 1).map(|x| x.0).collect();
                // SF₅: "pentafluoro-λ⁶-sulfanyl".
                if oth.len() == 5 && oth.iter().all(|y| m.el[y.0] == 9 && y.1 == 1) {
                    return Some("(pentafluoro-λ⁶-sulfanyl)".into());
                }
                if dbl_os == 2 && singles.len() == 1 {
                    let x = singles[0];
                    if m.el[x] == 8 && m.deg(x) == 1 {
                        // "sulfo"; with O⁻, "sulfonato" (P-72.6).
                        return match m.chg[x] {
                            0 => Some("sulfo".into()),
                            -1 => Some("sulfonato".into()),
                            _ => None,
                        };
                    }
                    // "(methoxysulfonyl)": a sulfonate ester's S.
                    if m.el[x] == 8 && m.deg(x) == 2 {
                        let y = m.adj[x].iter().map(|z| z.0).find(|&z| z != b)?;
                        if m.is_c(y) || (m.el[y] == 7 && m.sys_of[y].is_some() && m.chg[y] == 0) {
                            let mut bl2 = bl.clone();
                            bl2.insert(x);
                            let r = self.sub_name(x, y, &bl2)?;
                            return Some(format!("({}sulfonyl)", paren_if_complex(strip_paren(&oxy(&r)))));
                        }
                    }
                    // "fluorosulfonyl", "chlorosulfonyl".
                    if let Some(h) = [(9, "fluoro"), (17, "chloro"), (35, "bromo")].iter().find(|h| h.0 == m.el[x]) {
                        return Some(format!("({}sulfonyl)", h.1));
                    }
                    if m.is_c(x) {
                        let r = self.sub_name(b, x, &bl)?;
                        return Some(acyl_prefix(&r, "sulfonyl"));
                    }
                    if m.el[x] == 7 && m.deg(x) == 1 {
                        return Some("sulfamoyl".into());
                    }
                    // S(=O)₂–N–N: "(hydrazinylsulfonyl)", "{[2-(1,3-thiazol-2-yl)hydrazinyl]sulfonyl}".
                    if m.el[x] == 7 && m.chg[x] == 0 && m.sys_of[x].is_none() && m.adj[x].iter().any(|y| m.el[y.0] == 7 && m.sys_of[y.0].is_none()) {
                        let r = self.sub_name(b, x, &bl)?;
                        return Some(format!("({}sulfonyl)", paren_if_complex(strip_paren(&r))));
                    }
                    // S(=O)₂–N=C: "[(diaminomethylidene)sulfamoyl]".
                    if m.el[x] == 7 && m.chg[x] == 0 && m.sys_of[x].is_none() && m.deg(x) == 2 {
                        if let Some(&(y, 2)) = m.adj[x].iter().find(|y| y.0 != b) {
                            if m.is_c(y) {
                                let mut bl2 = bl.clone();
                                bl2.insert(x);
                                let r = self.sub_name(x, y, &bl2)?;
                                let r = if r.starts_with(['(', '[', '{']) { r } else { format!("({})", r) };
                                return Some(format!("({}sulfamoyl)", r));
                            }
                        }
                    }
                    // Groups on the N: "(diethylsulfamoyl)", "[(1,3-thiazol-2-yl)sulfamoyl]"; a ring
                    // N: "(piperidine-1-sulfonyl)".
                    if m.el[x] == 7 && m.chg[x] == 0 && m.adj[x].iter().all(|y| y.1 == 1) {
                        let mut bl2 = bl.clone();
                        bl2.insert(x);
                        if m.sys_of[x].is_some() {
                            let r = self.sub_name(b, x, &bl)?;
                            return Some(acyl_prefix(&r, "sulfonyl"));
                        }
                        let mut names = Vec::new();
                        for &(y, _) in &m.adj[x] {
                            if y != b {
                                if !m.is_c(y) {
                                    return None;
                                }
                                names.push(self.sub_name(x, y, &bl2)?);
                            }
                        }
                        return Some(format!("({})", strip_paren(&group_on(&names, "sulfamoyl"))));
                    }
                    return None;
                }
                if dbl_os == 1 && singles.len() == 1 && m.is_c(singles[0]) {
                    let r = self.sub_name(b, singles[0], &bl)?;
                    return Some(acyl_prefix(&r, "sulfinyl"));
                }
                // "sulfino": S(=O)OH.
                if dbl_os == 1 && singles.len() == 1 && m.el[singles[0]] == 8 && m.deg(singles[0]) == 1 {
                    return Some("sulfino".into());
                }
                // S–SO₂R: "[(methanesulfonyl)sulfanyl]".
                if dbl_os == 0 && singles.len() == 1 && m.el[singles[0]] == 16 && matches!(m.adj[singles[0]].iter().filter(|y| m.el[y.0] == 8 && y.1 == 2).count(), 1 | 2) {
                    let r = self.sub_name(b, singles[0], &bl)?;
                    return Some(format!("{}sulfanyl", paren_if_complex(&r)));
                }
                if dbl_os == 0 && singles.len() == 1 && m.el[singles[0]] == 16 {
                    return self.chalcogen_chain(a, b, &bl, "sulfanyl");
                }
                // S–C, and S–P(=O)/S–P(=S): "[(dimethoxyphosphorothioyl)sulfanyl]".
                let p_acid = |x: usize| m.el[x] == 15 && m.chg[x] == 0 && m.sys_of[x].is_none() && m.adj[x].iter().any(|y| y.1 == 2 && matches!(m.el[y.0], 8 | 16));
                // And S–N(ring): "[(1,3-dioxo-1,3-dihydro-2H-isoindol-2-yl)sulfanyl]".
                let ring_n = |x: usize| m.el[x] == 7 && m.sys_of[x].is_some() && m.chg[x] == 0 && m.order(b, x) == 1;
                // And S–O–R (a sulfenate): "(methoxysulfanyl)".
                let alkoxy = |x: usize| m.el[x] == 8 && m.chg[x] == 0 && m.sys_of[x].is_none() && m.deg(x) == 2 && m.adj[x].iter().all(|y| y.0 == b || m.is_c(y.0));
                if dbl_os == 0 && singles.len() == 1 && (m.is_c(singles[0]) || p_acid(singles[0]) || ring_n(singles[0]) || alkoxy(singles[0])) {
                    let r = self.sub_name(b, singles[0], &bl)?;
                    return Some(format!("{}sulfanyl", paren_if_complex(&r)));
                }
                return None;
            }
            15 => {
                // Phosphorus: (diphenylphosphoryl) P(=O)R2, (diphenylphosphanyl) PR2.
                // An ylide or iminophosphorane, =PR3: "(triphenyl-λ⁵-phosphanylidene)".
                // Also with alkoxy groups: "(triethoxy-λ⁵-phosphanylidene)".
                let alkoxy = |x: usize| m.el[x] == 8 && m.chg[x] == 0 && m.deg(x) == 2 && m.sys_of[x].is_none() && m.adj[x].iter().all(|y| y.0 == b || m.is_c(y.0));
                if ob == 2 && m.chg[b] == 0 && others.len() == 3 && m.adj[b].iter().all(|&(x, k)| x == a || (k == 1 && (m.is_c(x) || alkoxy(x)))) {
                    let mut names = Vec::new();
                    for &x in &others {
                        names.push(self.sub_name(b, x, &bl)?);
                    }
                    return Some(format!("({}-λ⁵-phosphanylidene)", mononuclear(&names)));
                }
                if ob != 1 || m.chg[b] != 0 {
                    return None;
                }
                let oxo = m.adj[b].iter().any(|&(o, k)| m.el[o] == 8 && k == 2 && m.deg(o) == 1);
                // P=S: "(diethoxyphosphorothioyl)".
                let thio = !oxo && m.adj[b].iter().filter(|&&(x, k)| m.el[x] == 16 && k == 2 && m.deg(x) == 1).count() == 1;
                // R₃P=N–X from a carbon: "[(benzoylimino)diphenyl-λ⁵-phosphanyl]".
                let imino: Vec<usize> = m.adj[b].iter().filter(|&&(x, k)| k == 2 && m.el[x] == 7 && m.chg[x] == 0 && m.sys_of[x].is_none() && m.deg(x) <= 2).map(|x| x.0).collect();
                if let ([n], false, 4) = (&imino[..], oxo || thio, m.deg(b)) {
                    if m.adj[b].iter().all(|&(x, k)| x == *n || (k == 1 && m.is_c(x))) {
                        let mut names = Vec::new();
                        for &x in &others {
                            names.push(self.sub_name(b, x, &bl)?);
                        }
                        return Some(format!("({}-λ⁵-phosphanyl)", mononuclear(&names)));
                    }
                }
                // P=C (λ⁵ ylidenes) aren't named here.
                if m.adj[b].iter().any(|&(x, k)| k != 1 && !(matches!(m.el[x], 8 | 16) && k == 2 && m.deg(x) == 1)) || (thio && m.deg(b) != 4) {
                    return None;
                }
                let mut names = Vec::new();
                for &(x, k) in &m.adj[b] {
                    if x == a || (matches!(m.el[x], 8 | 16) && k == 2) {
                        continue;
                    }
                    if m.el[x] == 8 && m.deg(x) == 1 {
                        // "[methyl(oxido)phosphoryl]": an O⁻ (P-72.6).
                        names.push(match m.chg[x] {
                            0 => "hydroxy".to_string(),
                            -1 => "oxido".to_string(),
                            _ => return None,
                        });
                        continue;
                    }
                    names.push(self.sub_name(b, x, &bl)?);
                }
                // P(=O)(OH)₂: "phosphono" (P-67.1.4.1.1); P(=O)(O⁻)₂: "phosphonato" (P-72.6).
                if oxo && names.len() == 2 && names.iter().all(|n| n == "hydroxy") {
                    return Some("phosphono".into());
                }
                if oxo && names.len() == 2 && names.iter().all(|n| n == "oxido") {
                    return Some("phosphonato".into());
                }
                let word = if oxo { "phosphoryl" } else if thio { "phosphorothioyl" } else { "phosphanyl" };
                if names.is_empty() {
                    return Some(word.into());
                }
                return Some(group_on(&names, word));
            }
            34 | 52 => {
                // "selanyl", "(methylselanyl)", as for sulfur.
                let word = if m.el[b] == 34 { "selanyl" } else { "tellanyl" };
                if ob == 2 && others.is_empty() && m.chg[b] == 0 && m.el[b] == 34 {
                    return Some("selanylidene".into());
                }
                // Se(IV), Te(IV), Te(VI) with single bonds: "(tribromo-λ⁴-tellanyl)",
                // "(tetrabromo-λ⁶-tellanylidene)".
                let all_single = m.adj[b].iter().all(|x| x.0 == a || x.1 == 1);
                if m.chg[b] == 0 && all_single && ((ob == 1 && m.deg(b) == 4) || (ob == 2 && m.deg(b) == 5 && m.el[b] == 52)) {
                    let mut names = Vec::new();
                    for &x in &others {
                        names.push(self.sub_name(b, x, &bl)?);
                    }
                    let (lam, end) = if ob == 1 { ("λ⁴", "yl") } else { ("λ⁶", "ylidene") };
                    let stem = if m.el[b] == 34 { "selan" } else { "tellan" };
                    return Some(format!("({}-{}-{}{})", mononuclear(&names), lam, stem, end));
                }
                if ob != 1 {
                    return None;
                }
                // Selenoxides and selenones: "(methaneseleninyl)", "(benzeneselenonyl)" (P-63.6).
                let oxo = m.adj[b].iter().filter(|x| m.el[x.0] == 8 && x.1 == 2).count();
                let singles: Vec<usize> = m.adj[b].iter().filter(|x| x.0 != a && x.1 == 1).map(|x| x.0).collect();
                if oxo > 0 {
                    let (Some(&x), true) = (singles.first(), singles.len() == 1 && oxo <= 2 && m.is_c(singles[0])) else { return None };
                    let r = self.sub_name(b, x, &bl)?;
                    let w = match (m.el[b], oxo) {
                        (34, 1) => "seleninyl",
                        (34, _) => "selenonyl",
                        (_, 1) => "tellurinyl",
                        _ => "telluronyl",
                    };
                    return Some(acyl_prefix(&r, w));
                }
                if let [x] = others.as_slice() {
                    if m.el[*x] == m.el[b] {
                        return self.chalcogen_chain(a, b, &bl, word);
                    }
                }
                return match others.as_slice() {
                    [] => Some(word.into()),
                    [x] if m.is_c(*x) || m.el[*x] == 15 => Some(format!("{}{}", paren_if_complex(&self.sub_name(b, *x, &bl)?), word)),
                    // "[(phenylsulfanyl)selanyl]".
                    [x] if m.el[*x] == 16 && m.chg[*x] == 0 && m.deg(*x) == 2 && m.sys_of[*x].is_none() => Some(format!("{}{}", paren_if_complex(&self.sub_name(b, *x, &bl)?), word)),
                    _ => None,
                };
            }
            14 | 32 | 50 | 82 | 33 | 51 | 83 | 5 => {
                // "trimethylsilyl", "(dichloro(methyl)silyl)", "diphenylarsanyl" (P-68.2, P-68.3),
                // "(dihydroxyboranyl)" (a boronic acid as a prefix).
                if m.el[b] == 5 && (m.chg[b] != 0 || others.iter().any(|&x| m.el[x] == 5)) {
                    return None;
                }
                // =SiH₂: "silylidene" (P-68.2.2).
                if ob == 2 && m.el[b] == 14 && others.is_empty() && m.chg[b] == 0 {
                    return Some("silylidene".into());
                }
                if ob != 1 {
                    return None;
                }
                // "pentamethyldisilanyl", "(pentamethyldisiloxanyl)" (P-29.2, P-68.2.2).
                // A branched chain of like atoms is named as groups on groups:
                // "[tris(trimethylsilyl)silyl]".
                if others.iter().any(|&x| m.el[x] == m.el[b] || chain_bridge(m, x)) {
                    match hydride_chain(m, b, Some(a)) {
                        Some((path, bridge)) if path[0] == b => return chain_name(self, &path, bridge, Some(a)),
                        _ if others.iter().any(|&x| chain_bridge(m, x)) => return None,
                        _ => {}
                    }
                }
                let mut names = Vec::new();
                for &x in &others {
                    names.push(self.sub_name(b, x, &bl)?);
                }
                let word = hydride_word(m.el[b], true)?;
                if names.is_empty() {
                    return Some(word.into());
                }
                let body = mononuclear(&names);
                return Some(if body.contains('(') || m.el[b] == 5 { format!("({}{})", body, word) } else { format!("{}{}", body, word) });
            }
            6 => {}
            _ => return None,
        }
        // Carbon groups.
        if let Some(si) = m.sys_of[b] {
            return self.ring_group(si, a, b, blocked);
        }
        // A cumulated =C=N–: "[(2-carbamothioylhydrazinylidene)methylidene]".
        if ob == 2 && m.deg(b) == 2 {
            if let Some(&(nn, 2)) = m.adj[b].iter().find(|x| x.0 != a) {
                if m.el[nn] == 7 && m.chg[nn] == 0 && m.sys_of[nn].is_none() {
                    let x = self.sub_name(b, nn, &bl)?;
                    let x = if x.starts_with(['(', '[', '{']) { x } else { format!("({})", x) };
                    return Some(format!("({}methylidene)", x));
                }
            }
        }
        // A carbon joined by a double bond: "methylidene", "benzylidene", "propan-2-ylidene".
        if ob == 2 && m.adj[b].iter().any(|&(o, k)| k == 2 && o != a) {
            return None;
        }
        if ob > 2 {
            return None;
        }
        // Whole groups on one carbon: cyano, carboxy, carbamoyl, alkoxycarbonyl, formyl.
        if let Some(g) = self.groups.iter().find(|g| g.c == b && !matches!(g.kind, Fg::Amine | Fg::Aminium)) {
            let carbons_besides = m.adj[b].iter().filter(|x| m.is_c(x.0) && x.0 != a).count();
            match g.kind {
                Fg::Nitrile => return Some("cyano".into()),
                Fg::Acid if carbons_besides == 0 => return (m.chg[g.atoms[1]] == 0).then(|| "carboxy".into()),
                Fg::Amide if carbons_besides == 0 => {
                    let nn = g.extra?;
                    if nn == a || blocked.contains(&nn) {
                        return self.alkyl_name(a, b, blocked);
                    }
                    let on_n: Vec<usize> = m.adj[nn].iter().map(|x| x.0).filter(|&x| x != b).collect();
                    if on_n.is_empty() {
                        return Some("carbamoyl".into());
                    }
                    bl.insert(nn);
                    let mut names = Vec::new();
                    for x in on_n {
                        names.push(self.sub_name(nn, x, &bl)?);
                    }
                    return Some(format!("({})", strip_paren(&group_on(&names, "carbamoyl"))));
                }
                Fg::Ester if carbons_besides == 0 && !blocked.contains(&g.atoms[1]) => {
                    let o = g.atoms[1];
                    let r = g.extra?;
                    bl.insert(o);
                    let alk = self.sub_name(o, r, &bl)?;
                    // "(methoxycarbonyl)", "[(2-chloroethoxy)carbonyl]".
                    let ox = oxy(&alk);
                    // Enclosed unless already one bracketed group: "{[(9H-fluoren-9-yl)methoxy]carbonyl}".
                    let inner = strip_paren(&ox);
                    let one_group = inner.starts_with('(') && strip_paren(inner) != inner;
                    let ox = if is_complex(inner) && !one_group { format!("({})", inner) } else { inner.to_string() };
                    return Some(format!("({}carbonyl)", ox));
                }
                Fg::Aldehyde if carbons_besides == 0 => return Some("formyl".into()),
                _ => {}
            }
        }
        self.alkyl_name(a, b, blocked)
    }

    /// A group that starts in ring system `si` at `b`. Joined by a double bond, a carbocycle
    /// is an "-ylidene" ("cyclohexylidene"); other ring systems that way aren't named.
    fn ring_group(&self, si: usize, a: usize, b: usize, blocked: &HashSet<usize>) -> Option<String> {
        let m = self.m;
        let ob = m.order(a, b);
        match m.systems[si].kind {
            SysKind::Carbo { aromatic, .. } if ob == 2 => {
                if aromatic || !m.is_c(b) {
                    return None;
                }
                let name = self.ring_sub_name(si, b, a, blocked)?;
                let (body, close) = match name.strip_suffix(')') {
                    Some(x) => (x, ")"),
                    None => (name.as_str(), ""),
                };
                let body = body.strip_suffix("yl")?;
                let inner = format!("{}ylidene{}", body, close);
                Some(match self.desc.bond(a, b) {
                    Some(c) => format!("(({})-{})", c, strip_paren(&inner)),
                    None => inner,
                })
            }
            SysKind::Tpl { .. } if ob == 2 && m.is_c(b) => {
                let inner = self.tpl_group(si, b, a, blocked, true)?;
                Some(match self.desc.bond(a, b) {
                    Some(c) => format!("(({})-{})", c, strip_paren(&inner)),
                    None => inner,
                })
            }
            _ if ob != 1 => None,
            SysKind::Carbo { .. } => self.ring_sub_name(si, b, a, blocked),
            SysKind::Tpl { .. } => self.tpl_sub_name(si, b, a, blocked),
        }
    }

    /// An azoxy group b=N2 with R on N2: "(phenyl-NNO-azoxy)" (O on b), "(phenyl-ONN-azoxy)" (O on N2).
    fn azoxy_word(&self, b: usize, n2: usize, x: usize, kind: &str, bl: &HashSet<usize>) -> Option<String> {
        let r = self.sub_name(n2, x, bl)?;
        let ez = self.desc.bond(b, n2).map(|c| format!("({})-", c)).unwrap_or_default();
        let r = if r.starts_with('(') { r } else { paren_if_complex(&r) };
        Some(format!("({}{}-{}-azoxy)", ez, r, kind))
    }

    /// N–N=N–R as "(3-R-triaz-2-en-1-yl)", N=N–R as "(R-diazenyl)" (attached at `b`).
    fn nitrogen_chain(&self, a: usize, b: usize, n2: usize, bl: &HashSet<usize>) -> Option<String> {
        let m = self.m;
        // An azide on the amino N: "(azidoamino)", "[azido(methyl)amino]".
        if m.in_azide(n2) && m.order(b, n2) == 1 && m.adj[b].iter().all(|x| x.1 == 1) {
            let mut names = vec!["azido".to_string()];
            for &(x, _) in &m.adj[b] {
                if x != a && x != n2 {
                    names.push(self.sub_name(b, x, bl)?);
                }
            }
            let inner = group_on(&names, "amino");
            return Some(if inner.starts_with(['(', '[', '{']) { inner } else { format!("({})", inner) });
        }
        let o12 = m.order(b, n2);
        let mut bl = bl.clone();
        bl.insert(n2);
        let beyond: Vec<usize> = m.adj[n2].iter().map(|x| x.0).filter(|&x| x != b).collect();
        if o12 == 2 && m.chg[n2] == 1 {
            // An azoxy group with its O on the N next to R: "(phenyl-ONN-azoxy)".
            let o_minus = |x: usize| m.el[x] == 8 && m.chg[x] == -1 && m.deg(x) == 1;
            let o = beyond.iter().copied().find(|&x| o_minus(x))?;
            let [x] = beyond.iter().copied().filter(|&x| x != o).collect::<Vec<_>>()[..] else { return None };
            bl.insert(o);
            return self.azoxy_word(b, n2, x, "ONN", &bl);
        }
        if o12 == 2 {
            // Diazenyl: b=N2–X.
            if beyond.len() != 1 {
                return Some("diazenyl".into());
            }
            let x = beyond[0];
            let r = self.sub_name(n2, x, &bl)?;
            let ez = self.desc.bond(b, n2).map(|c| format!("({})-", c)).unwrap_or_default();
            // "[(E)-(2,3-dichlorophenyl)diazenyl]": the group's locants stay with it.
            let r = if r.starts_with('(') && !ez.is_empty() { r } else if ez.is_empty() { strip_paren(&r).to_string() } else { paren_if_complex(&r) };
            return Some(format!("({}{}diazenyl)", ez, r));
        }
        if o12 == 1 && m.adj[b].iter().all(|x| x.1 == 1) {
            if let Some(&n3) = beyond.iter().find(|&&x| m.el[x] == 7 && m.order(n2, x) == 2) {
                bl.insert(n3);
                let after: Vec<usize> = m.adj[n3].iter().map(|x| x.0).filter(|&x| x != n2).collect();
                let others_on_b: Vec<usize> = m.adj[b].iter().map(|x| x.0).filter(|&x| x != a && x != n2).collect();
                if !others_on_b.is_empty() {
                    return None;
                }
                // The N=N bond's own E/Z goes inside the group's parentheses.
                let ez = self.desc.bond(n2, n3).map(|c| format!("(2{})-", c)).unwrap_or_default();
                return Some(match after.as_slice() {
                    [] if ez.is_empty() => "triaz-2-en-1-yl".to_string(),
                    [] => format!("({}triaz-2-en-1-yl)", ez),
                    [x] => format!("({}3-{}triaz-2-en-1-yl)", ez, self.sub_name(n3, *x, &bl)?),
                    _ => return None,
                });
            }
            // Hydrazinyl: b–N2H2, with groups on either nitrogen: "(2-phenylhydrazinyl)",
            // "(1-methyl-2-phenylhydrazinyl)", "{2-[(E)-benzylidene]hydrazinyl}".
            let mut subs: Vec<(String, String)> = Vec::new();
            for &(x, _) in &m.adj[b] {
                if x != a && x != n2 {
                    subs.push(("1".to_string(), self.sub_name(b, x, &bl)?));
                }
            }
            for &x in &beyond {
                subs.push(("2".to_string(), self.sub_name(n2, x, &bl)?));
            }
            if subs.is_empty() {
                return Some("hydrazinyl".into());
            }
            return Some(format!("({}hydrazinyl)", assemble_list(&subs, false)));
        }
        let _ = a;
        None
    }

    /// Put a group's own stereodescriptors inside its parentheses: "((S)-1-hydroxyethyl)".
    fn with_stereo(&self, name: String, atoms: &[usize], labels: &[String], chain: bool) -> String {
        let st = self.stereo_prefix(atoms, labels, chain);
        if st.is_empty() {
            return name;
        }
        format!("({}{})", st, strip_paren(&name))
    }

    /// A carbon chain group starting at `b`: methyl, (2-chloroethyl), (prop-2-en-1-yl), acetyl…
    fn alkyl_name(&self, a: usize, b: usize, blocked: &HashSet<usize>) -> Option<String> {
        let m = self.m;
        let usable = |v: usize| v != a && m.is_c(v) && m.sys_of[v].is_none() && !blocked.contains(&v) && !self.groups.iter().any(|g| g.c == v && matches!(g.kind, Fg::Nitrile | Fg::Acid));
        // Chains from b through carbons outside rings.
        let mut best: Vec<usize> = vec![b];
        let mut ends: Vec<Vec<usize>> = Vec::new();
        let mut stack = vec![vec![b]];
        let mut steps = 0;
        while let Some(path) = stack.pop() {
            steps += 1;
            if steps > 20000 {
                return None;
            }
            let u = *path.last()?;
            if path.len() > best.len() {
                best = path.clone();
            }
            let mut grew = false;
            for &(v, _) in &m.adj[u] {
                if usable(v) && !path.contains(&v) {
                    let mut np = path.clone();
                    np.push(v);
                    stack.push(np);
                    grew = true;
                }
            }
            if !grew || path.len() == 1 {
                ends.push(path);
            }
        }
        let ob = m.order(a, b);
        // An acyl group is named from its C=O carbon. Otherwise the chain is the longest one
        // through b, b anywhere in it (P-29.2, P-44.3): "propan-2-yl", "3-methylbutan-2-yl";
        // then the most multiple bonds, the lowest locant for the free valence, for the
        // multiple bonds, for the double bonds and for the substituents.
        let acyl = m.adj[b].iter().any(|&(o, k)| k == 2 && m.el[o] == 8);
        let mut at = 1;
        let chain = if acyl || ends.len() > 400 {
            best
        } else {
            let mut options: Vec<(Vec<usize>, usize)> = Vec::new();
            for p in &ends {
                for q in &ends {
                    if q.len() > 1 && p.len() > 1 && q[1] == p[1] {
                        continue;
                    }
                    if q.iter().skip(1).any(|x| p.contains(x)) {
                        continue;
                    }
                    let mut c: Vec<usize> = q.iter().skip(1).rev().copied().collect();
                    c.extend(p.iter().copied());
                    options.push((c, q.len()));
                }
            }
            let key = |o: &(Vec<usize>, usize)| {
                let c = &o.0;
                let mut mult = Vec::new();
                let mut dbl = Vec::new();
                for k in 0..c.len().saturating_sub(1) {
                    let ord = m.order(c[k], c[k + 1]);
                    if ord > 1 {
                        mult.push(k + 1);
                    }
                    if ord == 2 {
                        dbl.push(k + 1);
                    }
                }
                let mut subs = Vec::new();
                for (k, &x) in c.iter().enumerate() {
                    for &(y, _) in &m.adj[x] {
                        if y != a && !c.contains(&y) && !blocked.contains(&y) {
                            subs.push(k + 1);
                        }
                    }
                }
                (std::cmp::Reverse(c.len()), std::cmp::Reverse(mult.len()), o.1, mult, dbl, subs)
            };
            let (c, l) = options.into_iter().min_by_key(key)?;
            at = l;
            c
        };
        let n = chain.len();
        if n >= STEMS.len() {
            return None;
        }
        let labels: Vec<String> = (1..=n).map(|k| k.to_string()).collect();
        let set: HashSet<usize> = chain.iter().copied().collect();
        let mut bl = blocked.clone();
        bl.extend(chain.iter().copied());
        bl.insert(a);
        let mut subs: Vec<(String, String)> = Vec::new();
        for (k, &c) in chain.iter().enumerate() {
            for &(x, _) in &m.adj[c] {
                if x == a || set.contains(&x) {
                    continue;
                }
                subs.push(((k + 1).to_string(), self.sub_name(c, x, &bl)?));
            }
        }
        let mut doubles = Vec::new();
        let mut triples = Vec::new();
        for k in 0..n.saturating_sub(1) {
            match m.order(chain[k], chain[k + 1]) {
                2 => doubles.push(k + 1),
                3 => triples.push(k + 1),
                _ => {}
            }
        }
        // The double bond to the parent: its E/Z goes inside the group, "((E)-benzylidene)".
        let fin = |name: String| {
            let name = self.with_stereo(name, &chain, &labels, true);
            Some(match self.desc.bond(a, b).filter(|_| ob == 2) {
                Some(c) => format!("(({})-{})", c, strip_paren(&name)),
                None => name,
            })
        };
        let yl = if ob == 2 { "ylidene" } else { "yl" };
        let unsat_text = |doubles: &[usize], triples: &[usize]| {
            let mut u = String::new();
            if !doubles.is_empty() {
                if doubles.len() > 1 {
                    u.push('a');
                }
                u.push_str(&format!("-{}-{}en", join(doubles), MULT[doubles.len()]));
            }
            if !triples.is_empty() {
                if doubles.is_empty() && triples.len() > 1 {
                    u.push('a');
                }
                u.push_str(&format!("-{}-{}yn", join(triples), MULT[triples.len()]));
            }
            u
        };
        // H₂N–C(=S)– and H₂N–C(=NH)–: "carbamothioyl", "carbamimidoyl" (P-65.2.1.5, P-66.4.1).
        if n == 1 && at == 1 && ob == 1 && subs.len() == 2 && subs.iter().any(|s| s.1 == "amino") {
            if subs.iter().any(|s| s.1 == "sulfanylidene") {
                return Some("carbamothioyl".into());
            }
            if subs.iter().any(|s| s.1 == "imino") {
                return Some("carbamimidoyl".into());
            }
        }
        // Acyl groups: an oxo on the attached carbon.
        if let Some(i) = subs.iter().position(|s| s.0 == "1" && s.1 == "oxo").filter(|_| at == 1) {
            if ob != 1 {
                return None;
            }
            let mut rest = subs.clone();
            rest.remove(i);
            if !doubles.is_empty() || !triples.is_empty() {
                let base = format!("{}{}oyl", STEMS[n], unsat_text(&doubles, &triples));
                return fin(if rest.is_empty() { format!("({})", base) } else { format!("({}{})", assemble_list(&rest, false), base) });
            }
            if n == 1 && rest.len() == 1 {
                // A ring on the C=O carbon: benzoyl, (4-methylbenzoyl), (piperidine-1-carbonyl).
                let r = &rest[0].1;
                if r == "phenyl" {
                    return Some("benzoyl".into());
                }
                if let Some(head) = r.strip_prefix('(').and_then(|x| x.strip_suffix("phenyl)")) {
                    return Some(format!("({}benzoyl)", head));
                }
                // Hydrazides: "hydrazinecarbonyl", "(2-benzoylhydrazine-1-carbonyl)".
                if r == "hydrazinyl" {
                    return Some("hydrazinecarbonyl".into());
                }
                if let Some(head) = strip_paren(r).strip_suffix("hydrazinyl") {
                    return Some(format!("({}hydrazine-1-carbonyl)", head));
                }
                // On an N: "(methylcarbamoyl)", "(phenylcarbamoyl)", not "(methylaminocarbonyl)".
                if let Some(head) = strip_paren(r).strip_suffix("amino").filter(|h| !h.is_empty() && !h.ends_with('-')) {
                    return Some(format!("({}carbamoyl)", head));
                }
                // A ring named "…-3-yl": its carboxylic acid's acyl group, "(pyridine-3-carbonyl)",
                // "(4H-thieno[3,2-b]pyrrole-5-carbonyl)", "cyclohexanecarbonyl" (P-65.1.7.2.2).
                let inner = strip_paren(r);
                if let Some(head) = inner.strip_suffix("-yl") {
                    if let Some((x, loc)) = head.rsplit_once('-') {
                        if x.ends_with(['n', 'l']) && loc.chars().next().is_some_and(|c| c.is_ascii_digit()) {
                            // "furan", "pyran" keep no final "e": "(furan-2-carbonyl)".
                            let e = if x.ends_with("furan") || x.ends_with("pyran") { "" } else { "e" };
                            return Some(format!("({}{}-{}-carbonyl)", x, e, loc));
                        }
                    }
                }
                if let Some(stem) = inner.strip_prefix("cyclo").and_then(|x| x.strip_suffix("yl")).filter(|x| STEMS.contains(x)) {
                    return Some(format!("cyclo{}anecarbonyl", stem));
                }
                // A substituted cycloalkyl: "(2-ethenylcyclopropane-1-carbonyl)".
                for (k, st) in STEMS.iter().enumerate().skip(3) {
                    if let Some(head) = inner.strip_suffix(&format!("cyclo{}yl", st)) {
                        if !head.is_empty() && k <= 12 {
                            return Some(format!("({}cyclo{}ane-1-carbonyl)", head, st));
                        }
                    }
                }
                return Some(format!("({}carbonyl)", strip_paren(r)));
            }
            let base = match n {
                1 => "formyl".to_string(),
                2 => "acetyl".to_string(),
                _ => format!("{}anoyl", STEMS[n]),
            };
            if rest.is_empty() {
                return fin(base);
            }
            return fin(format!("({}{})", assemble_list(&rest, n == 1), base));
        }
        // Common short names.
        let chiral = chain.iter().any(|c| self.desc.centres.contains_key(c));
        if doubles.is_empty() && triples.is_empty() && !chiral {
            let names: Vec<&str> = subs.iter().map(|s| s.1.as_str()).collect();
            let locs: Vec<&str> = subs.iter().map(|s| s.0.as_str()).collect();
            if n == 1 && names == ["phenyl"] {
                return fin(if ob == 2 { "benzylidene".into() } else { "benzyl".into() });
            }
            // "tert-butyl" is kept (P-29.6.1); not "isopropyl", "isobutyl", "sec-butyl".
            if ob == 1 && n == 3 && at == 2 && names == ["methyl"] && locs == ["2"] {
                return Some("tert-butyl".into());
            }
        }
        let mut base = STEMS[n].to_string();
        if at > 1 {
            // The free valence inside the chain: "propan-2-yl", "but-3-en-2-yl".
            let u = unsat_text(&doubles, &triples);
            base = if u.is_empty() { format!("{}an-{}-{}", base, at, yl) } else { format!("{}{}-{}-{}", base, u, at, yl) };
        } else if doubles.is_empty() && triples.is_empty() {
            base.push_str(yl);
        } else if n == 2 && ob == 1 {
            base.push_str(if doubles.is_empty() { "ynyl" } else { "enyl" });
        } else {
            base = format!("{}{}-1-{}", base, unsat_text(&doubles, &triples), yl);
        }
        if subs.is_empty() {
            return fin(if base.contains('-') { format!("({})", base) } else { base });
        }
        // On a one-carbon group the locant is left out: "(carboxymethyl)", "(methoxymethyl)".
        fin(format!("({}{})", assemble_list(&subs, n == 1), base))
    }

    /// A carbon ring group: phenyl, (4-methylphenyl), cyclohexyl, (2-hydroxycyclopentyl).
    fn ring_sub_name(&self, si: usize, b: usize, a: usize, blocked: &HashSet<usize>) -> Option<String> {
        let m = self.m;
        let SysKind::Carbo { order: ring, aromatic } = &m.systems[si].kind else { return None };
        let n = ring.len();
        let start = ring.iter().position(|&x| x == b)?;
        let set: HashSet<usize> = ring.iter().copied().collect();
        let mut bl = blocked.clone();
        bl.extend(ring.iter().copied());
        bl.insert(a);
        let mut best: Option<((Vec<usize>, Vec<usize>), Vec<(String, String)>, Vec<usize>, Vec<usize>)> = None;
        for dir in [1usize, n - 1] {
            let order: Vec<usize> = (0..n).map(|k| ring[(start + k * dir) % n]).collect();
            let mut subs = Vec::new();
            for (k, &c) in order.iter().enumerate() {
                for &(x, _) in &m.adj[c] {
                    if set.contains(&x) || x == a || blocked.contains(&x) {
                        continue;
                    }
                    subs.push(((k + 1).to_string(), self.sub_name(c, x, &bl)?));
                }
            }
            let mut doubles = Vec::new();
            if !aromatic {
                for k in 0..n {
                    if m.order(order[k], order[(k + 1) % n]) == 2 {
                        doubles.push(k + 1);
                    }
                }
            }
            let mut locs: Vec<usize> = doubles.clone();
            let mut sl: Vec<usize> = subs.iter().filter_map(|s| s.0.parse().ok()).collect();
            sl.sort();
            locs.extend(sl);
            // Then the prefix cited first gets the lower locant: "3-chloro-5-methylphenyl".
            let mut cited: Vec<&(String, String)> = subs.iter().collect();
            cited.sort_by(|a, b| alpha_cmp(&a.1, &b.1).then(locant_key(&a.0).cmp(&locant_key(&b.0))));
            let key = (locs, cited.iter().filter_map(|s| s.0.parse().ok()).collect());
            if best.as_ref().is_none_or(|bst| key < bst.0) {
                best = Some((key, subs, doubles, order));
            }
        }
        let (_, subs, doubles, order) = best?;
        let base = if *aromatic {
            "phenyl".to_string()
        } else if doubles.is_empty() {
            format!("cyclo{}yl", STEMS.get(n)?)
        } else {
            format!("cyclo{}{}-{}-{}en-1-yl", STEMS.get(n)?, if doubles.len() > 1 { "a" } else { "" }, join(&doubles), MULT[doubles.len()])
        };
        let labels: Vec<String> = (1..=n).map(|k| k.to_string()).collect();
        let name = if subs.is_empty() {
            if base.contains('-') { format!("({})", base) } else { base }
        } else {
            format!("({}{})", assemble_list(&subs, false), base)
        };
        Some(self.with_stereo(name, &order, &labels, false))
    }

    /// A named ring system as a group: (furan-2-yl), (6-aminobenzo[d]thiazol-2-yl),
    /// (4,5-dihydrothiazol-2-yl), (piperazin-1-yl).
    fn tpl_sub_name(&self, si: usize, b: usize, a: usize, blocked: &HashSet<usize>) -> Option<String> {
        self.tpl_group(si, b, a, blocked, false)
    }

    /// As tpl_sub_name; with `ylidene`, joined by a double bond: "(2-oxo-1,2-dihydro-3H-indol-3-ylidene)",
    /// "(5-methyl-3-oxo-2-phenyl-2,3-dihydro-4H-pyrazol-4-ylidene)".
    fn tpl_group(&self, si: usize, b: usize, a: usize, blocked: &HashSet<usize>, ylidene: bool) -> Option<String> {
        let m = self.m;
        let yl = if ylidene { "ylidene" } else { "yl" };
        let SysKind::Tpl { tpl, maps } = &m.systems[si].kind else { return None };
        let t = *tpl;
        let set: HashSet<usize> = m.systems[si].atoms.iter().copied().collect();
        let mut bl = blocked.clone();
        bl.extend(set.iter().copied());
        bl.insert(a);
        let mut best: Option<(Key, String)> = None;
        for mp in maps {
            let labels: Vec<String> = t.atoms.iter().map(|x| x.1.to_string()).collect();
            let at = mp.iter().position(|&x| x == b)?;
            let mut subs = Vec::new();
            for (k, &c) in mp.iter().enumerate() {
                for &(x, _) in &m.adj[c] {
                    if set.contains(&x) || x == a || blocked.contains(&x) {
                        continue;
                    }
                    subs.push((labels[k].clone(), self.sub_name(c, x, &bl)?));
                }
            }
            // The ylidene atom has its double bond outside the ring, as a C=O carbon has.
            let own: Vec<usize> = if ylidene { vec![at] } else { Vec::new() };
            let Some((indicated, added, hydro)) = self.ring_hydrogen(t, mp, &own) else { continue };
            let mut hy: Vec<usize> = hydro.clone();
            // An ylidene keeps added hydrogen as such: "pyridin-4(1H)-ylidene" (P-31.1.4.3.4).
            let added_text = match added.filter(|_| ylidene) {
                Some(p) => format!("({}H)", labels[p]),
                None => {
                    hy.extend(added);
                    String::new()
                }
            };
            let nb = Numbered { atoms: mp.clone(), labels: labels.clone(), sys: Some(si), principal: vec![(at, 0)], doubles: vec![], compound: 0, triples: vec![], prefixes: subs.clone(), indicated: indicated.clone(), added: None, hydro: hy.clone() , ium: Vec::new()};
            // Lowest locant for the attachment first, then indicated hydrogen, hydro, prefixes.
            let k = nb.key();
            let key = (k.1, k.0, k.2, k.3, k.4, k.5);
            let all_sat: Vec<usize> = indicated.iter().chain(hy.iter()).copied().collect();
            let base = match saturated_name(t, &all_sat, &labels) {
                Some(nm) => format!("{}-{}{}-{}", hetero::stem(nm), labels[at], added_text, yl),
                // With the template's own prefix: "5H-4λ⁴,5λ⁴-dipyrrolo[…]diazaborinin-3-yl".
                None => cat(&cat(&cat(&hydro_text_for(m, t, mp, &hy, &labels), t.fixed_prefix.unwrap_or("")), &indicated_text(t, &indicated, &labels)), &format!("{}-{}{}-{}", hetero::stem(&ring_system_text(m, t, mp, &labels)), labels[at], added_text, yl)),
            };
            // A ring cation in the group: "(pyridin-1-ium-1-yl)", "(4-carbamoylpyridin-1-ium-1-yl)".
            let ium: Vec<usize> = (0..mp.len()).filter(|&k| ring_cation(m, mp[k])).collect();
            let base = if ium.is_empty() {
                base
            } else {
                let mut ps = ium.clone();
                ps.sort_by_key(|&p| locant_key(&labels[p]));
                let locs = ps.iter().map(|&p| labels[p].clone()).collect::<Vec<_>>().join(",");
                let mult = if ps.len() > 1 { MULT[ps.len().min(10)] } else { "" };
                let tail = format!("-{}{}-{}", labels[at], added_text, yl);
                let head = base.strip_suffix(&tail)?;
                format!("{}-{}-{}ium{}", head, locs, mult, tail)
            };
            let name = if subs.is_empty() { format!("({})", base) } else { format!("({})", cat(&assemble_list(&subs, false), &base)) };
            let name = self.with_stereo(name, mp, &labels, false);
            if best.as_ref().is_none_or(|b| key < b.0) {
                best = Some((key, name));
            }
        }
        best.map(|b| b.1)
    }

    /// The parent's name with its suffix, e.g. "butan-2-ol", "4,5-dihydrothiazole-4-carboxylic
    /// acid", "imidazo[1,2-a]pyrazin-3(7H)-one".
    fn parent_name(&self, nb: &Numbered) -> Option<ParentText> {
        let m = self.m;
        let n = nb.atoms.len();
        let kind = nb.principal.first().map(|&(_, gi)| self.groups[gi].kind);
        let count = nb.principal.len();
        let mut pidx: Vec<usize> = nb.principal.iter().map(|x| x.0).collect();
        pidx.sort_by_key(|&p| nb.lk(p));
        let plocs = pidx.iter().map(|&p| nb.labels[p].clone()).collect::<Vec<_>>().join(",");
        // Prefixes on carbon atoms (N-substituents don't count for leaving out locants).
        let any_prefix = nb.prefixes.iter().any(|p| !is_n_loc(&p.0));
        let ring_word = |k: Fg| match k {
            Fg::Alcohol => Some("ol"),
            Fg::Olate => Some("olate"),
            Fg::Amine => Some("amine"),
            Fg::Aminium => Some("aminium"),
            Fg::Acid => Some("carboxylic acid"),
            Fg::Aldehyde => Some("carbaldehyde"),
            Fg::Nitrile => Some("carbonitrile"),
            Fg::Amide => Some("carboxamide"),
            Fg::Hydrazide => Some("carbohydrazide"),
            Fg::Thiol => Some("thiol"),
            Fg::Selenol => Some("selenol"),
            Fg::Tellurol => Some("tellurol"),
            Fg::Ester => Some("carboxylate"),
            Fg::Ketone => Some("one"),
            Fg::Thione => Some("thione"),
            Fg::Thioamide => Some("carbothioamide"),
            Fg::Amidine => Some("carboximidamide"),
            Fg::Sulfonamide => Some("sulfonamide"),
            Fg::Sulfinamide => Some("sulfinamide"),
            Fg::SulfonicAcid => Some("sulfonic acid"),
            Fg::SulfonicEster => Some("sulfonate"),
        };
        // Named ring systems.
        if let Some(t) = nb.sys.and_then(|s| m.template(s)) {
            // Retained names for a fully saturated ring fused to benzene: "chroman-3-one".
            let ketones: Vec<usize> = nb.principal.iter().filter(|x| matches!(self.groups[x.1].kind, Fg::Ketone | Fg::Thione)).map(|x| x.0).collect();
            let saturated: Vec<usize> = nb.indicated.iter().chain(nb.hydro.iter()).chain(nb.added.iter()).chain(ketones.iter()).copied().collect();
            if let Some(nm) = saturated_name(t, &saturated, &nb.labels).filter(|_| WRITE_SATURATED_NAMES) {
                let Some(kind) = kind else {
                    return Some(ParentText { text: nm.to_string(), omit_prefix_locants: false });
                };
                let w = ring_word(kind)?;
                let mult = MULT[count.min(30)];
                let first = mult.chars().next().or_else(|| w.chars().next()).unwrap_or('a');
                let base = if "aeiouy".contains(first) { hetero::stem(nm) } else { nm.into() };
                return Some(ParentText { text: format!("{}-{}-{}{}", base, plocs, mult, w), omit_prefix_locants: false });
            }
            let mut text = hydro_text_for(m, t, &nb.atoms, &nb.hydro, &nb.labels);
            if let Some(fp) = t.fixed_prefix {
                text = cat(&text, fp);
            }
            text = cat(&text, &indicated_text(t, &nb.indicated, &nb.labels));
            let tname = ring_system_text(m, t, &nb.atoms, &nb.labels);
            // A ring B⁻ is named only with the ring cation, as "-ium-…-uide".
            if (kind.is_some() || nb.ium.is_empty()) && nb.atoms.iter().any(|&a| ring_uide(m, a)) {
                return None;
            }
            let Some(kind) = kind else {
                if !nb.ium.is_empty() {
                    // "pyridin-1-ium", "1H-imidazol-3-ium", "1,4-diazabicyclo…-1,4-diium".
                    let mut ps = nb.ium.clone();
                    ps.sort_by_key(|&p| nb.lk(p));
                    let locs = ps.iter().map(|&p| nb.labels[p].clone()).collect::<Vec<_>>().join(",");
                    let mult = if ps.len() > 1 { MULT[ps.len().min(10)] } else { "" };
                    // The final "e" goes only before a vowel: "pyridin-1-ium", "piperazine-1,4-diium".
                    let stem = if mult.is_empty() { hetero::stem(&tname) } else { tname.as_str().into() };
                    text = cat(&text, &format!("{}-{}-{}ium", stem, locs, mult));
                    // A ring B⁻ as well: "1,3,2-oxazaborinin-3-ium-2-uide".
                    let mut us: Vec<usize> = (0..n).filter(|&k| ring_uide(m, nb.atoms[k])).collect();
                    if !us.is_empty() {
                        us.sort_by_key(|&p| nb.lk(p));
                        let ul = us.iter().map(|&p| nb.labels[p].clone()).collect::<Vec<_>>().join(",");
                        let umult = if us.len() > 1 { MULT[us.len().min(10)] } else { "" };
                        text.push_str(&format!("-{}-{}uide", ul, umult));
                    }
                    return Some(ParentText { text, omit_prefix_locants: false });
                }
                text = cat(&text, &tname);
                return Some(ParentText { text, omit_prefix_locants: false });
            };
            let w = ring_word(kind)?;
            let mult = MULT[count.min(30)];
            if !nb.ium.is_empty() {
                // A zwitterion with both charges in the ring's name: "1-methylpyridin-1-ium-3-olate",
                // "3-phenyl-1,2,3-oxadiazol-3-ium-5-olate" (P-74.1).
                let w = match kind {
                    Fg::Olate => "olate",
                    Fg::Acid => "carboxylate",
                    Fg::SulfonicAcid => "sulfonate",
                    _ => return None,
                };
                let mut ps = nb.ium.clone();
                ps.sort_by_key(|&p| nb.lk(p));
                let locs = ps.iter().map(|&p| nb.labels[p].clone()).collect::<Vec<_>>().join(",");
                let imult = if ps.len() > 1 { MULT[ps.len().min(10)] } else { "" };
                let stem = if imult.is_empty() { hetero::stem(&tname) } else { tname.as_str().into() };
                text = cat(&text, &format!("{}-{}-{}ium-{}-{}{}", stem, locs, imult, plocs, mult, w));
                return Some(ParentText { text, omit_prefix_locants: false });
            }
            let first = mult.chars().next().or_else(|| w.chars().next()).unwrap_or('a');
            text = cat(&text, &if "aeiouy".contains(first) { hetero::stem(&tname) } else { tname.as_str().into() });
            let added = nb.added.map(|p| format!("({}H)", nb.labels[p])).unwrap_or_default();
            text.push_str(&format!("-{}{}-{}{}", plocs, added, mult, w));
            return Some(ParentText { text, omit_prefix_locants: false });
        }
        // Benzene.
        if nb.sys.is_some_and(|s| m.benzene(s)) {
            let lone = count + nb.prefixes.len() <= 1;
            let lone_c = count + nb.prefixes.iter().filter(|p| !is_n_loc(&p.0)).count() <= 1;
            let text = match (kind, count) {
                (None, _) => "benzene".to_string(),
                (Some(k), 1) => match k {
                    Fg::Alcohol => "phenol".into(),
                    Fg::Olate => "phenolate".into(),
                    Fg::Amine => "aniline".into(),
                    Fg::Aminium => "anilinium".into(),
                    Fg::Acid => "benzoic acid".into(),
                    Fg::Aldehyde => "benzaldehyde".into(),
                    Fg::Nitrile => "benzonitrile".into(),
                    Fg::Amide => "benzamide".into(),
                    Fg::Hydrazide => "benzohydrazide".into(),
                    Fg::Thioamide => "benzenecarbothioamide".into(),
                    Fg::Amidine => "benzenecarboximidamide".into(),
                    Fg::Sulfonamide if lone_c => "benzenesulfonamide".into(),
                    Fg::Sulfinamide if lone_c => "benzenesulfinamide".into(),
                    Fg::Sulfinamide => format!("benzene-{}-sulfinamide", plocs),
                    Fg::SulfonicAcid if lone_c => "benzenesulfonic acid".into(),
                    Fg::SulfonicEster if lone_c => "benzenesulfonate".into(),
                    Fg::SulfonicEster => format!("benzene-{}-sulfonate", plocs),
                    Fg::Sulfonamide => format!("benzene-{}-sulfonamide", plocs),
                    Fg::SulfonicAcid => format!("benzene-{}-sulfonic acid", plocs),
                    Fg::Thione => return None,
                    Fg::Thiol => "benzenethiol".into(),
                    Fg::Selenol => "benzeneselenol".into(),
                    Fg::Tellurol => "benzenetellurol".into(),
                    Fg::Ester => "benzoate".into(),
                    Fg::Ketone => return None,
                },
                (Some(k), c) => {
                    if matches!(k, Fg::Ester | Fg::SulfonicEster | Fg::Ketone | Fg::Thione) {
                        return None;
                    }
                    format!("benzene-{}-{}{}", plocs, MULT[c], ring_word(k)?)
                }
            };
            return Some(ParentText { text, omit_prefix_locants: lone && kind.is_none() });
        }
        let stem = STEMS.get(n).filter(|s| !s.is_empty())?;
        let ring = nb.sys.is_some();
        let lab = |v: &[usize]| {
            let mut v: Vec<usize> = v.to_vec();
            v.sort_by_key(|&p| nb.lk(p));
            v.iter().map(|&p| nb.labels[p].clone()).collect::<Vec<_>>().join(",")
        };
        let d = &nb.doubles;
        let t = &nb.triples;
        // Locants of multiple bonds are left out for ethene/ethyne and a ring's lone double bond.
        let show_unsat_locs = !(n == 2 || (ring && d.len() + t.len() == 1 && count == 0 && !any_prefix));
        let mut body = format!("{}{}", if ring { "cyclo" } else { "" }, stem);
        if d.is_empty() && t.is_empty() {
            body.push_str("an");
        } else {
            if !d.is_empty() {
                if d.len() > 1 {
                    body.push('a');
                }
                if show_unsat_locs {
                    body.push_str(&format!("-{}-{}en", lab(d), MULT[d.len()]));
                } else {
                    body.push_str(&format!("{}en", MULT[d.len()]));
                }
            }
            if !t.is_empty() {
                if d.is_empty() && t.len() > 1 {
                    body.push('a');
                }
                if show_unsat_locs {
                    body.push_str(&format!("-{}-{}yn", lab(t), MULT[t.len()]));
                } else {
                    body.push_str(&format!("{}yn", MULT[t.len()]));
                }
            }
        }
        let Some(kind) = kind else {
            let lone_ring_sub = ring && nb.prefixes.len() == 1 && d.is_empty() && t.is_empty();
            return Some(ParentText { text: format!("{}e", body), omit_prefix_locants: n == 1 || lone_ring_sub });
        };
        // The suffix word; for a ring, groups whose carbon is outside it.
        let exo = ring && matches!(kind, Fg::Acid | Fg::Aldehyde | Fg::Nitrile | Fg::Hydrazide | Fg::Thioamide | Fg::Amidine | Fg::Amide | Fg::Ester);
        let word = match (kind, exo) {
            (Fg::Acid, false) => "oic acid",
            (Fg::Aldehyde, false) => "al",
            (Fg::Nitrile, false) => "nitrile",
            (Fg::Amide, false) => "amide",
            (Fg::Hydrazide, false) => "hydrazide",
            (Fg::Thioamide, false) => "thioamide",
            (Fg::Amidine, false) => "imidamide",
            (Fg::Ester, false) => "oate",
            (k, _) => ring_word(k)?,
        };
        // Retained names: formic and acetic acid and their relatives.
        if !ring && d.is_empty() && t.is_empty() && count == 1 {
            let retained = match (kind, n) {
                (Fg::Acid, 1) => Some(("formic acid", true)),
                (Fg::Acid, 2) => Some(("acetic acid", false)),
                (Fg::Ester, 1) => Some(("formate", true)),
                (Fg::Ester, 2) => Some(("acetate", false)),
                (Fg::Amide, 1) => Some(("formamide", true)),
                (Fg::Amide, 2) => Some(("acetamide", false)),
                (Fg::Hydrazide, 1) => Some(("formohydrazide", true)),
                (Fg::Hydrazide, 2) => Some(("acetohydrazide", false)),
                (Fg::Aldehyde, 1) => Some(("formaldehyde", true)),
                (Fg::Aldehyde, 2) => Some(("acetaldehyde", false)),
                (Fg::Nitrile, 2) => Some(("acetonitrile", false)),
                _ => None,
            };
            if let Some((text, omit)) = retained {
                return Some(ParentText { text: text.into(), omit_prefix_locants: omit });
            }
        }
        let terminal = !ring && matches!(kind, Fg::Acid | Fg::Aldehyde | Fg::Nitrile | Fg::Hydrazide | Fg::Thioamide | Fg::Amidine | Fg::Amide | Fg::Ester);
        let mult = MULT[count.min(30)];
        let first = mult.chars().next().or_else(|| word.chars().next()).unwrap_or('a');
        let keep_e = !"aeiouy".contains(first);
        // The suffix locant is left out on one-carbon parents and on a bare two-carbon chain
        // ("ethanol"), but kept when there are prefixes ("2-chloroethan-1-ol") or an isotope
        // label on the parent ("[2-¹³C]ethan-1-ol", IUPAC P-82.6.1.1).
        let labelled = nb.atoms.iter().any(|&a| self.m.iso[a] != 0);
        let bare = !any_prefix && !labelled;
        let show_locs = !(terminal || n == 1 || (n == 2 && count == 1 && bare) || (ring && count == 1 && d.is_empty() && t.is_empty() && bare));
        let mut text = body;
        if keep_e {
            text.push('e');
        }
        if show_locs {
            text.push_str(&format!("-{}-", plocs));
        }
        text.push_str(mult);
        text.push_str(word);
        Some(ParentText { text, omit_prefix_locants: n == 1 })
    }
}

struct ParentText {
    text: String,
    omit_prefix_locants: bool,
}

/// The double bonds in a bridged or spiro system: (lower, higher) positions. A benzene ring
/// in the system may be drawn in either Kekulé form; its double bonds are placed the way that
/// gives the fewest compound locants, then the lowest locants (IUPAC P-31.1.4.2:
/// "bicyclo[4.1.0]hepta-1,3,5-triene", not "hepta-1(6),2,4-triene").
fn generated_doubles(m: &Mol, t: &Template, atoms: &[usize]) -> Vec<(usize, usize)> {
    let pos = |i: u8, j: u8| (i.min(j) as usize, i.max(j) as usize);
    let aro = |i: u8, j: u8| m.is_aromatic_bond(atoms[i as usize], atoms[j as usize]);
    let mut fixed: Vec<(usize, usize)> = t.bonds.iter().filter(|&&(i, j)| !aro(i, j) && m.order(atoms[i as usize], atoms[j as usize]) == 2).map(|&(i, j)| pos(i, j)).collect();
    let aro_bonds: Vec<(usize, usize)> = t.bonds.iter().filter(|&&(i, j)| aro(i, j)).map(|&(i, j)| pos(i, j)).collect();
    if aro_bonds.is_empty() {
        fixed.sort();
        return fixed;
    }
    // Every way of pairing the aromatic atoms along aromatic bonds.
    // Only atoms with a double bond as drawn take part: a ring NH, O or S has none.
    let drawn_double = |k: usize| t.bonds.iter().any(|&(i, j)| (i as usize == k || j as usize == k) && aro(i, j) && m.order(atoms[i as usize], atoms[j as usize]) == 2);
    let mut aro_atoms: Vec<usize> = aro_bonds.iter().flat_map(|p| [p.0, p.1]).filter(|&k| drawn_double(k)).collect();
    aro_atoms.sort();
    aro_atoms.dedup();
    fn pairings(left: &[usize], bonds: &[(usize, usize)], cur: &mut Vec<(usize, usize)>, out: &mut Vec<Vec<(usize, usize)>>) {
        let Some(&a) = left.first() else {
            out.push(cur.clone());
            return;
        };
        for &(x, y) in bonds {
            let b = if x == a { y } else if y == a { x } else { continue };
            if !left.contains(&b) {
                continue;
            }
            let rest: Vec<usize> = left.iter().copied().filter(|&v| v != a && v != b).collect();
            cur.push((a.min(b), a.max(b)));
            pairings(&rest, bonds, cur, out);
            cur.pop();
            if out.len() > 64 {
                return;
            }
        }
    }
    let mut all = Vec::new();
    pairings(&aro_atoms, &aro_bonds, &mut Vec::new(), &mut all);
    let rank = |d: &Vec<(usize, usize)>| (d.iter().filter(|p| p.1 != p.0 + 1).count(), d.iter().map(|p| p.0).collect::<Vec<_>>());
    let best = all
        .into_iter()
        .map(|k| {
            let mut d = fixed.clone();
            d.extend(k);
            d.sort();
            d
        })
        .min_by_key(|d| rank(d));
    best.unwrap_or(fixed)
}

/// The drawn double bonds between `ene` positions of a spiro template: (lower, higher).
fn spiro_doubles(m: &Mol, t: &Template, atoms: &[usize], ene: &[usize]) -> Vec<(usize, usize)> {
    let mut d: Vec<(usize, usize)> = t
        .bonds
        .iter()
        .map(|&(i, j)| (i.min(j) as usize, i.max(j) as usize))
        // In a von Baeyer component aromatic rings are written in their Kekulé form.
        .filter(|&(i, j)| ene.contains(&i) && ene.contains(&j) && m.order(atoms[i], atoms[j]) == 2)
        .collect();
    d.sort();
    d
}

/// A double bond's locant: "2", or a compound locant "1(8)" when its atoms aren't numbered
/// one after the other (IUPAC P-31.1.4.2).
fn ene_locant(labels: &[String], (lo, hi): (usize, usize)) -> String {
    if hi == lo + 1 { labels[lo].clone() } else { format!("{}({})", labels[lo], labels[hi]) }
}

/// A ring system's name with its double bonds: "bicyclo[3.1.1]hept-2-ene",
/// "bicyclo[2.2.1]hepta-2,5-diene"; the template's name otherwise.
fn ring_system_text(m: &Mol, t: &Template, atoms: &[usize], labels: &[String]) -> String {
    if let Some(info) = crate::spirofused::info(t) {
        // "spiro[[1]benzofuran-2,1′-cyclohexan]-2′-ene" (IUPAC P-31.1.5.2.1).
        let d = spiro_doubles(m, t, atoms, &info.ene);
        if d.is_empty() {
            return t.name.to_string();
        }
        let locs = d.iter().map(|&p| ene_locant(labels, p)).collect::<Vec<_>>().join(",");
        // A large heteromonocycle: "1-oxacycloundeca-2,4,6,8,10-pentaene", "1-oxacyclododec-2-ene"
        // (P-22.2.3, P-31.1.4.2.4), with the heteroatom's locant written out.
        if let Some(base) = t.name.strip_suffix("ane").filter(|b| b.contains("cyclo") && !b.contains(['[', '{'])) {
            let one = if base.starts_with(|c: char| c.is_ascii_digit()) { "" } else { "1-" };
            return if d.len() == 1 { format!("{}{}-{}-ene", one, base, locs) } else { format!("{}{}a-{}-{}ene", one, base, locs, MULT[d.len().min(30)]) };
        }
        return format!("{}-{}-{}ene", hetero::stem(t.name), locs, if d.len() > 1 { MULT[d.len().min(30)] } else { "" });
    }
    if !crate::bridged::is_generated(t) {
        return t.name.to_string();
    }
    let d = generated_doubles(m, t, atoms);
    let Some(base) = t.name.strip_suffix("ane") else { return t.name.to_string() };
    // Triple bonds too: "…pentadeca-1(15),3,5,7,11,13-hexaen-9-yne" (P-31.1.4.2.4).
    let mut tr: Vec<(usize, usize)> = t.bonds.iter().map(|&(i, j)| (i.min(j) as usize, i.max(j) as usize)).filter(|&(i, j)| m.order(atoms[i], atoms[j]) == 3).collect();
    tr.sort();
    if d.is_empty() && tr.is_empty() {
        return t.name.to_string();
    }
    let locs = d.iter().map(|&p| ene_locant(labels, p)).collect::<Vec<_>>().join(",");
    let tlocs = tr.iter().map(|&p| ene_locant(labels, p)).collect::<Vec<_>>().join(",");
    let a = if d.len() + tr.len() > 1 { "a" } else { "" };
    match (d.is_empty(), tr.is_empty()) {
        (false, true) => format!("{}{}-{}-{}ene", base, a, locs, if d.len() > 1 { MULT[d.len().min(30)] } else { "" }),
        (true, false) => format!("{}{}-{}-{}yne", base, a, tlocs, if tr.len() > 1 { MULT[tr.len().min(30)] } else { "" }),
        _ => format!("{}{}-{}-{}en-{}-{}yne", base, a, locs, if d.len() > 1 { MULT[d.len().min(30)] } else { "" }, tlocs, if tr.len() > 1 { MULT[tr.len().min(30)] } else { "" }),
    }
}

/// Whether the ring system with indicated hydrogen at `ind` (template positions) exists: the
/// other atoms that need a double bond (carbons, and nitrogens with two ring bonds) can all be
/// paired along ring bonds. "4H-1-benzopyran" exists; "3H-1-benzopyran" does not, as C-2 would
/// be left without a double bond.
fn parent_exists(t: &Template, ind: &[usize]) -> bool {
    let n = t.atoms.len();
    let deg = |k: usize| t.bonds.iter().filter(|b| b.0 as usize == k || b.1 as usize == k).count();
    let need: Vec<bool> = (0..n).map(|k| !ind.contains(&k) && crate::spirofused::needs_double(t.atoms[k].0, deg(k))).collect();
    fn pair(k: usize, need: &[bool], used: &mut Vec<bool>, bonds: &[(u8, u8)]) -> bool {
        let Some(i) = (k..need.len()).find(|&i| need[i] && !used[i]) else { return true };
        used[i] = true;
        for &(a, b) in bonds {
            let j = if a as usize == i { b as usize } else if b as usize == i { a as usize } else { continue };
            if need[j] && !used[j] {
                used[j] = true;
                if pair(i + 1, need, used, bonds) {
                    return true;
                }
                used[j] = false;
            }
        }
        used[i] = false;
        false
    }
    pair(0, &need, &mut vec![false; n], t.bonds)
}

/// Where a ring system's indicated hydrogen usually is when a name leaves it out: its ring
/// nitrogens, then carbons next to a ring heteroatom (not fusion atoms), lowest locant first.
fn usual_indicated(t: &Template) -> Vec<&'static str> {
    let nbs = |k: usize| t.bonds.iter().filter_map(move |b| if b.0 as usize == k { Some(b.1 as usize) } else if b.1 as usize == k { Some(b.0 as usize) } else { None });
    let deg = |k: usize| nbs(k).count();
    let mut out: Vec<&'static str> = (0..t.atoms.len()).filter(|&k| t.atoms[k].0 == 7 && deg(k) == 2).map(|k| t.atoms[k].1).collect();
    out.extend((0..t.atoms.len()).filter(|&k| t.atoms[k].0 == 6 && deg(k) == 2 && nbs(k).any(|j| t.atoms[j].0 != 6)).map(|k| t.atoms[k].1));
    out
}

/// Retained names for a ring fused to benzene whose own ring is fully saturated:
/// (template, name, the positions that are then saturated).
/// IUPAC 2013 no longer uses these in preferred names ("2,3-dihydro-1H-indole", not
/// "indoline"), so they are only read, not written.
const SATURATED_NAMES: &[(&str, &str, &[&str])] = &[
    ("1-benzopyran", "chromane", &["2", "3", "4"]),
    ("2-benzopyran", "isochromane", &["1", "3", "4"]),
    ("1-benzothiopyran", "thiochromane", &["2", "3", "4"]),
    ("indole", "indoline", &["1", "2", "3"]),
];

const WRITE_SATURATED_NAMES: bool = false;

/// "chromane" when exactly the ring's positions 2, 3 and 4 are saturated, and so on.
fn saturated_name(t: &Template, saturated: &[usize], labels: &[String]) -> Option<&'static str> {
    let (_, name, need) = SATURATED_NAMES.iter().find(|x| x.0 == t.name)?;
    let mut have: Vec<&str> = saturated.iter().map(|&p| labels[p].as_str()).collect();
    have.sort();
    have.dedup();
    let mut want: Vec<&str> = need.to_vec();
    want.sort();
    (have == want).then_some(*name)
}

/// Join a prefix part and what follows, with a hyphen before a locant
/// ("6-(hydroxymethyl)" + "3,4-dihydro…" → "6-(hydroxymethyl)-3,4-dihydro…").
fn cat(a: &str, b: &str) -> String {
    if !a.is_empty() && !a.ends_with('-') && b.starts_with(|c: char| c.is_ascii_digit()) {
        format!("{}-{}", a, b)
    } else {
        format!("{}{}", a, b)
    }
}

/// The hydro prefixes of a ring system, always with their locants, also when no double bond
/// is left ("2,3,4,5,6,7-hexahydro-1H-indole", IUPAC P-31.1.4.2.4).
fn hydro_text_for(_m: &Mol, _t: &Template, _atoms: &[usize], hydro: &[usize], labels: &[String]) -> String {
    hydro_text(hydro, labels)
}

/// "4,5-dihydro" for the hydro positions of a ring system.
fn hydro_text(hydro: &[usize], labels: &[String]) -> String {
    if hydro.is_empty() {
        return String::new();
    }
    let mut v: Vec<&String> = hydro.iter().map(|&p| &labels[p]).collect();
    v.sort_by_key(|l| locant_key(l));
    format!("{}-{}hydro", v.iter().map(|s| s.as_str()).collect::<Vec<_>>().join(","), MANY[hydro.len().min(20)])
}

/// "2H-" for the indicated hydrogen of a ring system.
fn indicated_text(_t: &Template, ind: &[usize], labels: &[String]) -> String {
    if ind.is_empty() {
        return String::new();
    }
    format!("{}-", ind.iter().map(|&p| format!("{}H", labels[p])).collect::<Vec<_>>().join(","))
}

/// Groups on one atom: "dimethylamino", "ethyl(methyl)amino", "diphenylphosphoryl".
fn group_on(names: &[String], word: &str) -> String {
    let mut names = names.to_vec();
    names.sort_by_key(|x| alpha_key(x));
    let all_same = names.iter().all(|x| *x == names[0]);
    let body = if all_same {
        let n0 = &names[0];
        if names.len() == 1 && is_compound_prefix(n0) && !n0.starts_with('(') && word == "amino" {
            // "(cyclohexanecarbonyl)amino", "[(methylsulfanyl)]…": the group stays whole.
            format!("({})", n0)
        } else if names.len() == 1 {
            n0.clone()
        } else if is_complex(n0) || MULT.iter().any(|m| m.len() > 1 && strip_paren(n0).starts_with(m)) {
            // "bis(diphenylphosphanyl)": a group that starts with a multiplier is enclosed.
            format!("{}({})", MULT_COMPLEX[names.len().min(20)], strip_paren(n0))
        } else {
            format!("{}{}", MULT[names.len()], n0)
        }
    } else {
        // "ethyl(methyl)", "(2-chloroethyl)(methyl)", "methyl(diphenyl)": a complex first
        // group keeps its parentheses so the name reads back unambiguously; like groups go
        // together with a multiplier.
        let mut grouped: Vec<(String, usize)> = Vec::new();
        for x in &names {
            match grouped.iter_mut().find(|g| g.0 == *x) {
                Some(g) => g.1 += 1,
                None => grouped.push((x.clone(), 1)),
            }
        }
        let one = |(x, k): &(String, usize)| -> String {
            if *k == 1 {
                x.clone()
            } else if is_complex(x) {
                format!("{}({})", MULT_COMPLEX[(*k).min(20)], strip_paren(x))
            } else {
                format!("{}{}", MULT[(*k).min(30)], x)
            }
        };
        let mut s = one(&grouped[0]);
        // "(diphenylphosphanyl)(phenyl)": a first group that starts with a multiplier is enclosed.
        if grouped[0].1 == 1 && MULT.iter().any(|m| m.len() > 1 && s.starts_with(m)) {
            s = format!("({})", s);
        }
        for g in &grouped[1..] {
            s.push_str(&format!("({})", strip_paren(&one(g))));
        }
        s
    };
    if is_complex(&body) || !all_same {
        format!("({}{})", body, word)
    } else {
        format!("{}{}", body, word)
    }
}

/// "methoxy" for methyl, "pentyloxy" for pentyl, "(2-chloroethoxy)" for (2-chloroethyl).
fn oxy(r: &str) -> String {
    let short = [
        ("methyl", "methoxy"),
        ("ethyl", "ethoxy"),
        ("propyl", "propoxy"),
        ("butyl", "butoxy"),
        ("phenyl", "phenoxy"),
        ("isopropyl", "isopropoxy"),
        ("tert-butyl", "tert-butoxy"),
        ("benzyl", "benzyloxy"),
    ];
    if let Some((_, ox)) = short.iter().find(|(yl, _)| *yl == r) {
        return ox.to_string();
    }
    if let Some(inner) = r.strip_prefix('(').and_then(|x| x.strip_suffix(')')) {
        for (yl, ox) in &short[..4] {
            if let Some(head) = inner.strip_suffix(yl) {
                if !STEMS.iter().any(|s| !s.is_empty() && head.ends_with(s)) {
                    return format!("({}{})", head, ox);
                }
            }
        }
        // A substituted phenyl: "(4-chlorophenoxy)" (P-63.2.2.2).
        if let Some(head) = inner.strip_suffix("phenyl") {
            return format!("({}phenoxy)", head);
        }
        // A group named with a locant is enclosed first: "[(propan-2-yl)oxy]" (P-16.5.1.2).
        if inner.strip_suffix("-yl").is_some_and(|h| h.ends_with(|c: char| c.is_ascii_digit())) {
            return format!("(({})oxy)", inner);
        }
        return format!("({}oxy)", inner);
    }
    // A group with locants ("6-oxohexyl") is enclosed: "[(6-oxohexyl)oxy]".
    if r.contains(|c: char| c.is_ascii_digit()) {
        return format!("(({})oxy)", r);
    }
    format!("{}oxy", r)
}

fn join(v: &[usize]) -> String {
    v.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(",")
}

/// A prefix made of a group on a group, written in parentheses ("(dimethylamino)",
/// "(methylsulfanyl)", "(pentyloxy)", "(diphenylphosphoryl)"); simple ones like "amino",
/// "methoxy" or "acetamido" are not.
fn is_compound_prefix(name: &str) -> bool {
    let simple = ["phosphono", "phosphonato", "sulfonato", "carbamothioyl", "carbamimidoyl", "carbamimidamido", "silyl", "germyl", "stannyl", "plumbyl", "arsanyl", "stibanyl", "bismuthanyl", "selanyl", "tellanyl", "amino", "azaniumyl", "acetamido", "sulfanyl", "carbamoyl", "methoxy", "ethoxy", "propoxy", "butoxy", "phenoxy", "isopropoxy", "tert-butoxy", "benzyloxy", "phosphoryl", "phosphanyl", "sulfamoyl", "hydrazinyl", "diazenyl"];
    if simple.contains(&name) {
        return false;
    }
    ["amino", "azaniumyl", "aminooxy", "sulfanyl", "sulfinyl", "sulfonyl", "carbamoyl", "carbonyl", "yloxy", "oyloxy", "phosphoryl", "phosphanyl", "phosphorothioyl", "diazenyl", "silyl", "germyl", "stannyl", "plumbyl", "arsanyl", "stibanyl", "bismuthanyl", "selanyl", "tellanyl"].iter().any(|e| name.ends_with(e))
}

/// A group name that needs parentheses when used inside another name ("2-chloroethyl",
/// "bis(carboxymethyl)amino").
fn is_complex(name: &str) -> bool {
    name.starts_with('(') || name.contains(|c: char| c.is_ascii_digit() || c == '(')
}

fn strip_paren(name: &str) -> &str {
    if name.starts_with('(') && name.ends_with(')') {
        // Only when the outer pair encloses the whole name.
        let mut level = 0;
        for (i, ch) in name.char_indices() {
            match ch {
                '(' => level += 1,
                ')' => {
                    level -= 1;
                    if level == 0 && i + 1 < name.len() {
                        return name;
                    }
                }
                _ => {}
            }
        }
        &name[1..name.len() - 1]
    } else {
        name
    }
}

/// The prefix of a sulfinic, sulfonic, seleninic… acid ("methanesulfinyl", "propane-2-sulfonyl",
/// "4-methylbenzene-1-sulfonyl"), from the name of the group R on the S or Se atom, always in
/// parentheses (P-63.6, P-65.3.2.3, P-16.5.1.4). Falls back to "(methylsulfinyl)" form.
fn acyl_prefix(r: &str, word: &str) -> String {
    let r = strip_paren(r);
    let parent: Option<String> = (|| {
        let special = match r {
            "methyl" => Some("methane"),
            "ethyl" => Some("ethane"),
            "phenyl" => Some("benzene"),
            "benzyl" => Some("phenylmethane"),
            "cyclohexyl" => Some("cyclohexane"),
            "isopropyl" => Some("propane-2-"),
            "sec-butyl" => Some("butane-2-"),
            "isobutyl" => Some("2-methylpropane-1-"),
            "tert-butyl" => Some("2-methylpropane-2-"),
            _ => None,
        };
        if let Some(p) = special {
            return Some(p.to_string());
        }
        // "propan-2-yl" → "propane-2-", "furan-2-yl" → "furan-2-".
        if let Some(head) = r.strip_suffix("-yl") {
            let cut = head.rfind('-')?;
            let (stem, loc) = (&head[..cut], &head[cut + 1..]);
            if loc.is_empty() || !loc.starts_with(|c: char| c.is_ascii_digit()) || loc.contains(['(', ')']) {
                return None;
            }
            let e = if stem.ends_with("furan") || stem.ends_with("pyran") { "" } else { "e" };
            return Some(format!("{}{}-{}-", stem, e, loc));
        }
        // "4-methylphenyl" → "4-methylbenzene-1-".
        if let Some(pre) = r.strip_suffix("phenyl") {
            return Some(format!("{}benzene-1-", pre));
        }
        // Alkyl and cycloalkyl: "2-methylpropyl" → "2-methylpropane-1-".
        let head = r.strip_suffix("yl")?;
        let k = (1..STEMS.len()).filter(|&k| head.ends_with(STEMS[k])).max_by_key(|&k| STEMS[k].len())?;
        let pre = &head[..head.len() - STEMS[k].len()];
        let plain = pre.is_empty() || pre == "cyclo";
        if !plain && !pre.ends_with(|c: char| c.is_ascii_alphabetic() || c == ')') {
            return None;
        }
        let one = if k == 1 || (plain && (k == 2 || pre == "cyclo")) { "" } else { "-1-" };
        Some(format!("{}{}ane{}", pre, STEMS[k], one))
    })();
    match parent {
        Some(p) => format!("({}{})", p, word),
        None => format!("{}{}", paren_if_complex(r), word),
    }
}

/// Prefixes that would read as a chain of like atoms after "di", "tri": "sulfanyl".
fn chalcogen_word(name: &str) -> bool {
    matches!(name, "sulfanyl" | "selanyl" | "tellanyl")
}

fn paren_if_complex(name: &str) -> String {
    // "(trimethylsilyl)oxy" starts with a bracket but is not enclosed by it. A compound group
    // ("cyclopentanecarbonyl") is enclosed too: "(cyclopentanecarbonyl)sulfanyl".
    if (is_complex(name) || (is_compound_prefix(name) && !name.starts_with('('))) && strip_paren(name) == name {
        format!("({})", name)
    } else {
        name.to_string()
    }
}

/// Sort key for alphabetical order: ignores parentheses, locants, stereodescriptors,
/// "tert-"/"sec-" and hydro/indicated hydrogen.
fn alpha_key(name: &str) -> String {
    // In the language the name is for: "methyl" comes after "ethyl", "метил" before "этил".
    let spelled = crate::localname::spelling(name);
    let mut s = spelled.as_str();
    loop {
        let t = s.trim_start_matches(|c: char| c == '(' || c == ')' || c.is_ascii_digit() || c == ',' || c == '-');
        // Stereodescriptors such as "(S)-", "(2R,3E)-".
        let t = t.trim_start_matches(|c: char| matches!(c, 'R' | 'S' | 'E' | 'Z'));
        let t = ["tert-", "sec-", "terc-", "трет-", "втор-"].iter().find_map(|p| t.strip_prefix(p)).unwrap_or(t);
        // Indicated hydrogen ("1H-indol-3-yl" sorts under "i").
        let t = t.strip_prefix("H-").unwrap_or(t);
        // Heteroatom locants: "(N-phenylazepane-1-sulfonimidoyl)" sorts under "p".
        let t = match t.strip_prefix(['N', 'O', 'S']) {
            Some(r) => {
                let r = r.trim_start_matches(|c: char| "′″⁰¹²³⁴⁵⁶⁷⁸⁹".contains(c));
                if r.starts_with(['-', ',']) { r } else { t }
            }
            None => t,
        };
        // A nuclide descriptor ("[¹⁸F]fluoro" sorts under "f").
        let t = match t.strip_prefix('[').and_then(|r| r.split_once(']')) {
            Some((_, rest)) => rest,
            None => t,
        };
        if t == s {
            break;
        }
        s = t;
    }
    s.to_string()
}

/// Alphabetical order of prefixes. Of two that differ only in an isotope label, the labelled
/// one comes first (IUPAC P-82.2.2.1: "2-(¹³C)methyl-3-methylpyridine").
fn alpha_cmp(a: &str, b: &str) -> std::cmp::Ordering {
    alpha_key(a).cmp(&alpha_key(b)).then(has_nuclide(b).cmp(&has_nuclide(a)))
}

/// "N", or "N¹", "N⁴"…: a locant on a nitrogen.
fn is_n_loc(l: &str) -> bool {
    l.strip_prefix('N').is_some_and(|r| r == "′" || r.chars().all(|c| "⁰¹²³⁴⁵⁶⁷⁸⁹".contains(c)))
}

/// The number of an "N⁴" locant (0 for a plain "N").
fn n_loc_key(l: &str) -> u32 {
    if l == "N′" {
        return 1;
    }
    l.chars().filter_map(|c| "⁰¹²³⁴⁵⁶⁷⁸⁹".chars().position(|d| d == c)).fold(0, |v, d| v * 10 + d as u32)
}

/// Prefixes in alphabetical order, with multipliers and locants: "2-chloro-3,3-dimethyl".
fn assemble_list(prefixes: &[(String, String)], omit_locants: bool) -> String {
    assemble_list_with(prefixes, omit_locants, true)
}

/// As `assemble_list`; `wrap_multiplied`: a multiplied group after another goes in
/// parentheses too ("(4-methoxyphenyl)(diphenyl)methyl"), as on carbon; onium ions keep
/// "(4-…phenyl)triphenylphosphonium".
fn assemble_list_with(prefixes: &[(String, String)], omit_locants: bool, wrap_multiplied: bool) -> String {
    if prefixes.is_empty() {
        return String::new();
    }
    let mut groups: Vec<(String, Vec<String>)> = Vec::new();
    for (l, n) in prefixes {
        match groups.iter_mut().find(|g| g.0 == *n) {
            Some(g) => g.1.push(l.clone()),
            None => groups.push((n.clone(), vec![l.clone()])),
        }
    }
    groups.sort_by(|a, b| alpha_cmp(&a.0, &b.0));
    let parts: Vec<String> = groups
        .into_iter()
        .map(|(name, mut locs)| {
            // Compound prefixes go in parentheses: "(diethylamino)", "(methylsulfanyl)".
            let enclosed = name.starts_with('(') && strip_paren(&name) != name;
            let name = if !enclosed && (is_compound_prefix(&name) || name.contains('(') || (is_complex(&name) && omit_locants)) { format!("({})", name) } else { name };
            locs.sort_by(|a, b| match (is_n_loc(a), is_n_loc(b)) {
                (false, false) => locant_key(a).cmp(&locant_key(b)),
                (false, true) => std::cmp::Ordering::Greater,
                (true, false) => std::cmp::Ordering::Less,
                _ => n_loc_key(a).cmp(&n_loc_key(b)),
            });
            let k = locs.len();
            let multiplied = if k == 1 {
                name.clone()
            } else if is_complex(&name) || chalcogen_word(&name) {
                // "bis(sulfanyl)", not "disulfanyl" (that is –S–SH).
                format!("{}({})", MULT_COMPLEX.get(k).copied().unwrap_or(""), strip_paren(&name))
            } else {
                // "di-tert-butyl": a hyphen before an italic prefix.
                let hy = if k > 1 && (name.starts_with("tert-") || name.starts_with("sec-")) { "-" } else { "" };
                format!("{}{}{}", MULT.get(k).copied().unwrap_or(""), hy, name)
            };
            if omit_locants && locs.iter().all(|l| !is_n_loc(l)) {
                multiplied
            } else {
                format!("{}-{}", locs.join(","), multiplied)
            }
        })
        .collect();
    // Without locants the prefixes run together ("trifluorosulfomethane"). A group that
    // follows one able to carry it goes in parentheses, so the two can't be read as one:
    // "cyclohexyl(phenyl)methoxy", not "cyclohexylphenylmethoxy".
    if omit_locants {
        let ends = ["fluoro", "chloro", "bromo", "iodo", "oxo", "nitro", "nitroso", "cyano", "sulfo", "carboxy", "azido", "formyl"];
        let mut out = String::new();
        // Groups on N keep their locant and hyphens: "N-ethyl-N-methylformamide".
        let located = |p: &str| p.split_once('-').is_some_and(|(l, _)| l.split(',').all(is_n_loc));
        for (k, p) in parts.iter().enumerate() {
            if k > 0 && (located(p) || located(&parts[k - 1])) {
                out.push('-');
                out.push_str(p);
                continue;
            }
            // A multiplied group can't join the one before ("(…phenyl)triphenylphosphonium").
            // "bis(…)" is enclosed already; "diphenyl" is wrapped only on carbon.
            let multiplied = MULT_COMPLEX.iter().any(|m| m.len() > 1 && p.starts_with(m) && p[m.len()..].starts_with('(')) || (!wrap_multiplied && MULT.iter().any(|m| m.len() > 1 && p.starts_with(m)));
            let prev_open = k > 0 && !multiplied && !ends.iter().any(|e| parts[k - 1].ends_with(e));
            if prev_open && !p.starts_with('(') && !p.starts_with('[') && !p.starts_with('{') {
                out.push_str(&format!("({})", p));
            } else {
                out.push_str(p);
            }
        }
        return out;
    }
    parts.join("-")
}
