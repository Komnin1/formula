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
use crate::doc::Stereo;
use crate::formats;
use std::collections::HashSet;

/// Alkane stems, P-21.2.1 (from src/iupac_rules.txt).
pub use crate::rules::STEMS;
/// Multiplying prefixes, P-14.2.1: up to 30, for "undecafluoropentyl" and the like.
use crate::rules::MULT;
/// Multipliers up to 20, for "tetradecahydro" (the first entries of P-14.2.1).
const MANY: [&str; 21] = {
    let mut m = [""; 21];
    let mut k = 0;
    while k < 21 {
        m[k] = MULT[k];
        k += 1;
    }
    m
};
/// Multiplying prefixes for compound prefixes, P-14.2.2.
use crate::rules::MULT_COMPLEX;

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
    /// C=N: "pentan-2-imine", "N-hydroxypentan-2-imine".
    Imine,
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
    /// An acyl group of a chalcogen acid: "ethanethioyl", "methaneselenoyl".
    Chalcoyl(u8),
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
    /// The amidrazones of P-66.4.2: a nitrogen of its own on the imino nitrogen
    /// ("ethanehydrazonamide"), on the amide nitrogen ("benzenecarboximidohydrazide"), or both
    /// ("thiophene-3-carbohydrazonohydrazide").
    Hydrazonamide,
    Carbohydrazonamide,
    Imidohydrazide,
    Carboximidohydrazide,
    Hydrazonohydrazide,
    Carbohydrazonohydrazide,
    Sulfonamide,
    Sulfinamide,
    SulfonicAcid,
    SulfinicAcid,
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
                    if ('a'..='h').contains(&c) && matches!(next, ',' | '-' | '\'' | '¹' | '²' | '³') {
                        self.i += 1;
                        l.push(c);
                        while self.eat("'") {
                            l.push('\'');
                        }
                        // An interior atom of a fused system: "3a¹" (P-25.3.3.3.1).
                        for sup in ["¹", "²", "³"] {
                            if self.eat(sup) {
                                l.push_str(sup);
                            }
                        }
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
                // "N¹", "N4", "N⁴′": which nitrogen of a diamine.
                let primes: String = r[1..1 + k.1].chars().filter(|c| *c == '\'').collect();
                self.i += 1 + k.1;
                out.push(format!("N{}{}", k.0, primes));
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

/// Every stereodescriptor of a name, in the order it is written, letters only: the parent's and
/// those of its substituent prefixes alike. "(2S)-2-[(2R)-2-aminopropanamido]propanoic acid"
/// gives ['S', 'R'].
pub(crate) fn descriptor_letters(name: &str) -> Vec<char> {
    scan_descriptors(name).0.into_iter().map(|x| x.1).collect()
}

/// The name with every stereodescriptor taken out, so that two names can be compared by what they
/// say about the constitution alone.
pub(crate) fn without_descriptors(name: &str) -> String {
    scan_descriptors(name).1
}

/// The descriptors of a name, each with the place it stands in the name read without them, and
/// that name itself. A descriptor group is a parenthesis holding nothing but descriptor items
/// ("(2S)", "(1R,2E)", "(S)"), or one of the older words ("cis-", "trans-"), followed by a hyphen.
/// The place is counted in letters and digits alone, so that two names which say the same thing
/// about the constitution give their descriptors the same places, whatever marks they are
/// written with: "[(2r)-2-aminopropanamido]" and "(2-aminopropanamido)" count alike.
fn scan_descriptors(name: &str) -> (Vec<(usize, char)>, String) {
    let lower = name.to_lowercase();
    let b = lower.as_bytes();
    let (mut letters, mut out, mut i) = (Vec::new(), String::new(), 0);
    // The place of the next descriptor: the letters and digits written so far.
    let mut place = 0usize;
    let word_start = |k: usize| k == 0 || matches!(b[k - 1], b' ' | b'(' | b'[' | b'{' | b'-' | b',');
    while i < lower.len() {
        if !lower.is_char_boundary(i) {
            i += 1;
            continue;
        }
        if word_start(i) {
            if let Some((w, letter)) = [("cis-", 'Z'), ("trans-", 'E')].iter().find(|(w, _)| lower[i..].starts_with(w)) {
                letters.push((place, *letter));
                i += w.len();
                continue;
            }
        }
        if b[i] == b'(' {
            if let Some(end) = lower[i + 1..].find(')').map(|k| i + 1 + k) {
                let inner = &name[i + 1..end];
                let items: Vec<&str> = inner.split(',').map(str::trim).collect();
                let found: Vec<char> = items
                    .iter()
                    .map_while(|it| {
                        let t = it.trim_end_matches('*');
                        // A capital xi: the configuration is not specified, which states nothing.
                        if let Some(loc) = t.strip_suffix(['\u{39e}', '\u{3be}']) {
                            return loc.chars().all(|c| c.is_ascii_digit() || matches!(c, '\'' | '\u{2032}' | '\u{2033}' | 'a'..='h')).then_some('\u{39e}');
                        }
                        let k = t.rfind(|c: char| c.is_ascii_uppercase()).filter(|&k| k + 1 == t.len())?;
                        let (loc, letter) = (&t[..k], t.as_bytes()[k] as char);
                        let plain = loc.chars().all(|c| c.is_ascii_digit() || matches!(c, '\'' | '′' | '″' | 'a'..='h'));
                        (matches!(letter, 'R' | 'S' | 'E' | 'Z') && plain && !matches!(t, "RS" | "SR")).then_some(letter)
                    })
                    .collect();
                // The whole parenthesis must be descriptors, and a hyphen must follow it.
                if found.len() == items.len() && !found.is_empty() && lower[end + 1..].starts_with('-') {
                    letters.extend(found.into_iter().filter(|&c| c != '\u{39e}').map(|c| (place, c)));
                    i = end + 2;
                    continue;
                }
            }
        }
        let c = name[i..].chars().next().unwrap_or(' ');
        if c.is_alphanumeric() {
            place += 1;
        }
        out.push(c);
        i += c.len_utf8();
    }
    (letters, out)
}

/// Draw the configuration a name states, its prefixes' descriptors among them. The name of the
/// unmarked structure must be the name given, descriptors apart; then each descriptor of the name
/// stands in the same place as one of that name's, so marking one site at a time and naming the
/// structure again says which site each descriptor belongs to — the prefixes' included, which no
/// numbering of the parent could reach. Nothing is kept unless the marked structure names itself
/// with the same descriptors, in the same order.
/// The name of a structure, a salt's or a mixture's included, which are named a level above.
fn name_with_salts(d: &Doc) -> Option<String> {
    structure_to_name(d).or_else(|| match d.fragments().len() > 1 {
        true => crate::names::structure_names(d).0,
        false => None,
    })
}

fn draw_by_renaming(d: &Doc, name: &str) -> Option<Doc> {
    let want = scan_descriptors(name).0;
    // The names must say the same thing about the constitution, letters and digits alone.
    // (A unit that gains a descriptor is multiplied with "bis" where it had "di".)
    let bare = |n: &str| normalize(&without_descriptors(n)).chars().filter(|c| c.is_alphanumeric()).collect::<String>().replace("tetrakis", "tetra").replace("tris", "tri").replace("bis", "di");
    let n0 = name_with_salts(d)?;
    if want.is_empty() || bare(&n0) != bare(name) {
        return None;
    }
    let base = scan_descriptors(&n0).0;
    // What is still to be drawn: the descriptors of the name that the structure does not state
    // yet, or states with another letter. The parent's own are usually drawn already.
    let mut open: Vec<(usize, char)> = want.iter().filter(|x| !base.contains(x)).copied().collect();
    if open.is_empty() {
        return (base == want).then(|| d.clone());
    }
    let centres_open = open.iter().any(|x| matches!(x.1, 'R' | 'S'));
    let bonds_open = open.iter().any(|x| matches!(x.1, 'E' | 'Z'));
    // Every place a mark could still stand: a centre to wedge, or a double bond to lay out. Each
    // costs a naming to place, so only the kinds the name still asks for are looked at.
    let ring_bonds = crate::chem::ring_bonds(d, &crate::chem::sssr(d));
    // (All the drawing's double bonds, the N=N ones the name leaves without a descriptor too.)
    let drawn = crate::cip::descriptors(d);
    let mut sites: Vec<(usize, bool)> = Vec::new();
    if centres_open {
        for a in 0..d.atoms.len() {
            let around: Vec<&crate::doc::Bond> = d.bonds.iter().filter(|b| b.a == a || b.b == a).collect();
            if drawn.centres.contains_key(&a) || around.len() < 3 || around.iter().any(|b| b.order != 1) {
                continue;
            }
            let mut t = d.clone();
            if draw_centre(&mut t, a, 'R') || draw_centre(&mut t, a, 'S') {
                sites.push((a, true));
            }
        }
    }
    if bonds_open {
        for bi in 0..d.bonds.len() {
            if d.bonds[bi].order == 2 && !ring_bonds.contains(&bi) && drawn.bond(d.bonds[bi].a, d.bonds[bi].b).is_some() {
                sites.push((d.bonds[bi].a, false));
            }
        }
    }
    if sites.is_empty() || sites.len() > 12 {
        return None;
    }
    // Which descriptor of the name each site stands for: marking the site writes a descriptor in
    // the name, or changes the letter of one, and its place in the name says which it is.
    let mut out = d.clone();
    let mut unplaced: Vec<usize> = Vec::new();
    for &(a, centre) in &sites {
        if open.is_empty() {
            break;
        }
        if centre {
            unplaced.push(a);
        }
        let mut t = d.clone();
        let tried = if drawn.bond(a, d.bonds.iter().find(|b| b.order == 2 && b.a == a).map_or(a, |b| b.b)) == Some('E') { 'Z' } else { 'E' };
        let marked = match centre {
            true => draw_centre(&mut t, a, 'R') || draw_centre(&mut t, a, 'S'),
            // A double bond always has a letter, so it is turned over to see which one moves.
            false => match drawn.bond(a, d.bonds.iter().find(|b| b.order == 2 && b.a == a).map_or(a, |b| b.b)) {
                Some('E') => draw_double_bond(&mut t, a, 'Z'),
                Some('Z') | Some(crate::cip::UNDEFINED) => draw_double_bond(&mut t, a, 'E'),
                _ => false,
            },
        };
        if !marked {
            continue;
        }
        let Some(n) = name_with_salts(&t) else { continue };
        let Some(&(place, named)) = scan_descriptors(&n).0.iter().find(|x| !base.contains(x)) else {
            continue;
        };
        let Some(k) = open.iter().position(|x| x.0 == place) else { continue };
        let letter = open.remove(k).1;
        unplaced.retain(|&u| u != a);
        // A name may state a double bond by other groups than the drawing's own senior ones
        // (an azoxy compound is named on its diazene), so the letter drawn is the one that
        // makes the name say what is wanted.
        let other = |c: char| if c == 'E' { 'Z' } else { 'E' };
        let to_draw = if !centre && matches!(named, 'E' | 'Z') && named != tried { other(letter) } else { letter };
        match centre {
            true if matches!(letter, 'R' | 'S') => draw_centre(&mut out, a, letter),
            false if matches!(letter, 'E' | 'Z') => draw_double_bond(&mut out, a, to_draw),
            _ => false,
        };
    }
    // The marked structure must say what the name said, in the same places.
    if let Some(got) = name_with_salts(&out).map(|n| scan_descriptors(&n).0) {
        if got == want {
            return Some(out);
        }
    }
    // The centres of a unit the name multiplies ("bis[(2S)-2-chloropropanoate]") show in the
    // name only when all the units are drawn alike, so a centre marked alone found no place:
    // those are tried together.
    if unplaced.len() < 2 || unplaced.len() > 4 || !["is[(", "is{[(", "is{(", "is((", "di[(", "ri[("].iter().any(|m| name.contains(m)) {
        return None;
    }
    for code in 0..(1u32 << unplaced.len()) {
        let mut t = out.clone();
        if !unplaced.iter().enumerate().all(|(k, &a)| draw_centre(&mut t, a, if code >> k & 1 == 0 { 'R' } else { 'S' })) {
            continue;
        }
        if name_with_salts(&t).map(|n| scan_descriptors(&n).0).is_some_and(|got| got == want) {
            return Some(t);
        }
    }
    None
}

/// The stereodescriptors a name states for its own parent, with their locants as written:
/// "(2R,3S)-2,3-dihydroxybutanedioic acid" gives [("2", 'R'), ("3", 'S')], and
/// "1-tert-butyl 13-methyl (3R,6S)-…" the descriptors of its third word. Only the first word that
/// carries numbered descriptors is read: any others belong to a substituent's own numbering.
pub(crate) fn parent_descriptors(name: &str) -> Vec<(String, char)> {
    // The older words for the same thing, which name no locant (P-93.5.1.4.2.3).
    for (w, letter) in [("cis-", 'Z'), ("trans-", 'E')] {
        if name.to_lowercase().starts_with(w) {
            return vec![(String::new(), letter)];
        }
    }
    for w in name.split(' ') {
        let Some(rest) = w.strip_prefix(['(', '[']) else { continue };
        let Some(end) = rest.find([')', ']']) else { continue };
        if !rest[end + 1..].starts_with('-') {
            continue;
        }
        let items: Vec<&str> = rest[..end].split(',').map(str::trim).collect();
        let mut out = Vec::new();
        let mut unspecified = 0;
        for it in &items {
            // A xi: not specified, so there is nothing to draw.
            if it.ends_with(['\u{39e}', '\u{3be}']) {
                unspecified += 1;
                continue;
            }
            // The locant stands before the letter: "2R", "4aS", "1′R", "11bS".
            let cut = it.rfind(|c: char| c.is_ascii_uppercase()).filter(|&k| k + 1 == it.len());
            let (loc, letter) = match cut {
                Some(k) => (&it[..k], it.as_bytes()[k] as char),
                None => break,
            };
            // "RS" and the like say the compound is a mixture, not which way it is drawn.
            if items.len() == 1 && matches!(*it, "RS" | "SR" | "EZ" | "ZE") {
                break;
            }
            // A descriptor with no locant ("(S)-", "(Z)-") belongs to the only centre or double
            // bond the structure has, which `draw_descriptors` looks for.
            if !matches!(letter, 'R' | 'S' | 'E' | 'Z') || !(loc.is_empty() || loc.starts_with(|c: char| c.is_ascii_digit())) {
                break;
            }
            out.push((loc.replace('′', "'"), letter));
        }
        if out.len() + unspecified == items.len() && !out.is_empty() {
            return out;
        }
    }
    Vec::new()
}

/// Draw the configuration a name states (P-91): each centre gets a wedge drawn so that its
/// descriptor is the letter the name gives it, and each double bond is laid out cis or trans to
/// match. The locants are read through the numbering the namer gives this very structure, and the
/// marks are kept only where naming the marked structure states the same letters again; anything
/// else is left as it was drawn, which is how Formula read these names before.
pub(crate) fn apply_descriptors(d: &Doc, want: &[(String, char)]) -> Doc {
    if want.is_empty() || d.atoms.len() > 300 || NAME_DEPTH.with(|c| c.get()) > 0 || DRAWING_STEREO.with(|c| c.get()) {
        return d.clone();
    }
    DRAWING_STEREO.with(|c| c.set(true));
    let out = draw_descriptors(d, want);
    DRAWING_STEREO.with(|c| c.set(false));
    out
}

/// Draw the configuration the whole name states, prefixes and all; the parent's own descriptors
/// are drawn on their own where that cannot be done.
pub(crate) fn apply_name_descriptors(d: &Doc, name: &str) -> Doc {
    if d.atoms.len() > 300 || NAME_DEPTH.with(|c| c.get()) > 0 || DRAWING_STEREO.with(|c| c.get()) {
        return d.clone();
    }
    // The parent's own descriptors first, through its numbering: that is cheap, and for most
    // names it is all there is.
    let parent = parent_descriptors(name);
    let first = apply_descriptors(d, &parent);
    let want = scan_descriptors(name).0;
    if want.is_empty() {
        return first;
    }
    // Where that drew all the name states, it is done. It does not where a descriptor stands in
    // another word than the parent's, as in an ester's ("(4Z)-hex-4-en-1-yl benzoate").
    if want.len() <= parent.len() && name_with_salts(&first).is_some_and(|n| scan_descriptors(&n).0 == want) {
        return first;
    }
    // Then those of the prefixes, which only naming the structure again can place.
    DRAWING_STEREO.with(|c| c.set(true));
    let out = draw_by_renaming(&first, name);
    DRAWING_STEREO.with(|c| c.set(false));
    out.unwrap_or(first)
}

fn draw_descriptors(d: &Doc, want: &[(String, char)]) -> Doc {
    let Some((_, map)) = structure_to_name_raw(d) else {
        return d.clone();
    };
    let mut out = d.clone();
    let mut touched = false;
    for (loc, letter) in want {
        let atom = match loc.is_empty() {
            false => match map.iter().find(|(_, l)| l.as_str() == loc.as_str()) {
                Some((&a, _)) => a,
                None => continue,
            },
            // No locant: the one centre or double bond of the structure, if there is just one.
            true => {
                let fits: Vec<usize> = match letter {
                    'R' | 'S' => (0..out.atoms.len())
                        .filter(|&a| {
                            let mut t = out.clone();
                            draw_centre(&mut t, a, 'R') || draw_centre(&mut t, a, 'S')
                        })
                        .collect(),
                    // Either end of the double bond will do, so the bonds are counted, not the atoms.
                    _ => (0..out.bonds.len())
                        .filter(|&bi| out.bonds[bi].order == 2)
                        .filter(|&bi| {
                            let mut t = out.clone();
                            draw_double_bond(&mut t, out.bonds[bi].a, 'E') || draw_double_bond(&mut t, out.bonds[bi].a, 'Z')
                        })
                        .map(|bi| out.bonds[bi].a)
                        .collect(),
                };
                match fits.len() {
                    1 => fits[0],
                    _ => continue,
                }
            }
        };
        let done = match letter {
            'R' | 'S' => draw_centre(&mut out, atom, *letter),
            _ => draw_double_bond(&mut out, atom, *letter),
        };
        touched |= done;
    }
    if !touched {
        return d.clone();
    }
    // The marked drawing must name itself with the letters the name gave, or it is not kept: a
    // descriptor with a locant must come back on that locant, and one without a locant must be
    // the only descriptor of its kind.
    let Some(got) = structure_to_name(&out).map(|n| parent_descriptors(&n)) else {
        return d.clone();
    };
    let kind = |c: char| matches!(c, 'E' | 'Z');
    let ok = want.iter().all(|(loc, letter)| match loc.is_empty() {
        false => got.contains(&(loc.clone(), *letter)),
        true => {
            let same: Vec<char> = got.iter().filter(|g| kind(g.1) == kind(*letter)).map(|g| g.1).collect();
            same == vec![*letter]
        }
    });
    match ok {
        true => out,
        false => d.clone(),
    }
}

/// Wedge or hash one bond of a stereocentre so that its descriptor is `letter`.
fn draw_centre(d: &mut Doc, atom: usize, letter: char) -> bool {
    let ring_bonds = crate::chem::ring_bonds(d, &crate::chem::sssr(d));
    let sizes: Vec<usize> = (0..d.atoms.len()).map(|i| d.neighbors(i).len()).collect();
    // The narrow end of the bond is the centre; a bond outside the rings and to the smallest
    // neighbour is the one a chemist would draw, as the SMILES reader picks it too.
    let mut cand: Vec<usize> = (0..d.bonds.len())
        .filter(|&bi| {
            let b = &d.bonds[bi];
            b.order == 1 && matches!(b.stereo, Stereo::None) && (b.a == atom || b.b == atom)
        })
        .collect();
    cand.sort_by_key(|&bi| {
        let other = if d.bonds[bi].a == atom { d.bonds[bi].b } else { d.bonds[bi].a };
        (ring_bonds.contains(&bi), sizes[other], other)
    });
    for bi in cand {
        if d.bonds[bi].b == atom {
            let a = d.bonds[bi].a;
            d.bonds[bi].a = atom;
            d.bonds[bi].b = a;
        }
        for mark in [Stereo::Wedge, Stereo::Hash] {
            d.bonds[bi].stereo = mark;
            if descs(d).centres.get(&atom) == Some(&letter) {
                return true;
            }
        }
        d.bonds[bi].stereo = Stereo::None;
    }
    false
}

/// Lay out a double bond cis or trans so that its descriptor is `letter`.
fn draw_double_bond(d: &mut Doc, atom: usize, letter: char) -> bool {
    let ring_bonds = crate::chem::ring_bonds(d, &crate::chem::sssr(d));
    let Some(bi) = (0..d.bonds.len()).find(|&bi| d.bonds[bi].order == 2 && (d.bonds[bi].a == atom || d.bonds[bi].b == atom)) else {
        return false;
    };
    let in_ring = ring_bonds.contains(&bi);
    let (a, b) = (d.bonds[bi].a, d.bonds[bi].b);
    // A bond drawn as unspecified gets its configuration from the layout once the wavy bond goes.
    let kept = d.clone();
    crate::cip::define_double_bond(d, a, b);
    if crate::cip::descriptors(d).bond(a, b) == Some(letter) {
        return true;
    }
    // A ring holds its double bond the way it is drawn; it is not turned over.
    if in_ring || !matches!(crate::cip::descriptors(d).bond(a, b), Some('E' | 'Z')) {
        *d = kept;
        return false;
    }
    mirror_side(d, a, b);
    if crate::cip::descriptors(d).bond(a, b) == Some(letter) {
        return true;
    }
    *d = kept;
    false
}

/// Mirror everything reached from `b` without passing `a` across the a–b line, which turns a cis
/// double bond into a trans one and back.
fn mirror_side(d: &mut Doc, a: usize, b: usize) {
    let mut side = vec![b];
    let mut k = 0;
    while k < side.len() {
        for v in d.neighbors(side[k]) {
            if v != a && !side.contains(&v) {
                side.push(v);
            }
        }
        k += 1;
    }
    if side.contains(&a) {
        return;
    }
    let (pa, pb) = (d.atoms[a].pos, d.atoms[b].pos);
    let axis = pb - pa;
    let len2 = axis.length_sq();
    if len2 < 1e-6 {
        return;
    }
    for &u in &side {
        let p = d.atoms[u].pos - pa;
        let t = (p.x * axis.x + p.y * axis.y) / len2;
        let foot = axis * t;
        d.atoms[u].pos = pa + (foot * 2.0 - p);
    }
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
    /// The λ marks of the name being read, as (locant, bonding number). A ring built while
    /// these are set lets the atom of such a locant carry a ring double bond its element's
    /// standard bonding number would not allow ("3H-1λ⁴-thiophene", P-22.2.7.1).
    static LAMBDA_READ: std::cell::RefCell<Vec<(String, i32)>> = const { std::cell::RefCell::new(Vec::new()) };
    /// Set while a skeleton read without its λ marks is being named to find its locants: the
    /// names that naming reads are not read through the λ path, which would come back here.
    static LAM_NAMING: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
    /// Set while the configuration a name states is being drawn, so that the naming this does
    /// (for the numbering, and to check the marks) does not come back here through the names the
    /// namer itself reads.
    static DRAWING_STEREO: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
    /// Set while a molecule is being named again without the skeletal replacement chains, after
    /// no name could be built on one of them (P-51.4.1.1 asks for them, but a name must come out).
    static NO_REPL: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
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
/// Whether a name ends in one of the peroxide suffixes, however it is capitalised.
fn low_ends_with_peroxy(name: &str) -> bool {
    let low = name.to_lowercase();
    low.ends_with("peroxoic acid") || low.ends_with("peroxol") || low.ends_with("peroxol)")
}

/// The name without the descriptors that say a configuration is not specified: "(2\u{39e})-but-2-ene"
/// is "but-2-ene" and "(2E,4\u{39e})-hexa-2,4-diene" is "(2E)-hexa-2,4-diene" (P-91.2.1.2.1). None where
/// the name has none.
pub(crate) fn without_unspecified(name: &str) -> Option<String> {
    if !name.contains(['\u{39e}', '\u{3be}']) {
        return None;
    }
    let mut out = String::new();
    let mut rest = name;
    let mut changed = false;
    while let Some(open) = rest.find('(') {
        out.push_str(&rest[..open]);
        let Some(close) = rest[open..].find(')').map(|k| open + k) else { break };
        let items: Vec<&str> = rest[open + 1..close].split(',').collect();
        let xi = |it: &&str| {
            it.trim().strip_suffix(['\u{39e}', '\u{3be}']).is_some_and(|l| l.chars().all(|c| c.is_ascii_digit() || matches!(c, '\'' | '\u{2032}' | '\u{2033}' | 'a'..='h')))
        };
        if items.iter().any(xi) && rest[close + 1..].starts_with('-') {
            let kept: Vec<&str> = items.iter().filter(|it| !xi(it)).copied().collect();
            changed = true;
            match kept.is_empty() {
                true => rest = &rest[close + 2..],
                false => {
                    out.push_str(&format!("({})", kept.join(",")));
                    rest = &rest[close + 1..];
                }
            }
        } else {
            out.push('(');
            rest = &rest[open + 1..];
        }
    }
    out.push_str(rest);
    changed.then_some(out)
}

/// The thio suffixes set off in parentheses (P-65.1.5.1), written the way the rest of the reader
/// takes them: "hexane(dithioic acid)" and "hexane(dithioic) acid" as "hexanedithioic acid",
/// "hexanebis(dithioic acid)" as "hexanedidithioic acid", "butanebis(thioic O-acid)" as
/// "butanedithioic O-acid", "propane(dithioate)" as "propanedithioate". A "bis(thioic acid)"
/// that does not say where its hydrogens are is read as the O-acid.
fn without_set_off_thio(name: &str) -> Option<String> {
    if !name.contains("thio") {
        return None;
    }
    for (from, to) in [
        ("tris(dithioic acid)", "tridithioic acid"),
        ("bis(dithioic acid)", "didithioic acid"),
        ("(dithioic acid)", "dithioic acid"),
        ("(dithioic) acid", "dithioic acid"),
        ("bis(thioic O-acid)", "dithioic O-acid"),
        ("bis(thioic S-acid)", "dithioic S-acid"),
        ("bis(thioic acid)", "dithioic O-acid"),
        ("(dithioate)", "dithioate"),
    ] {
        if name.len() >= from.len() && name.is_char_boundary(name.len() - from.len()) && name[name.len() - from.len()..].eq_ignore_ascii_case(from) {
            return Some(format!("{}{to}", &name[..name.len() - from.len()]));
        }
    }
    None
}

pub fn name_to_smiles(name: &str) -> Option<String> {
    if let Some(plain) = without_unspecified(name) {
        return name_to_smiles(&plain);
    }
    if let Some(plain) = without_set_off_thio(name) {
        return name_to_smiles(&plain);
    }
    if name.contains("ol-5-ium") {
        if let Some(smi) = read_halolium(name) {
            return Some(smi);
        }
    }
    // Carbonic acid with its oxygens replaced, and the oxoacids of phosphorus, arsenic,
    // antimony and boron: before the suffixes of a chain are looked for, or
    // "carbonimidothioic acid" is read as a thioic acid of a chain called "carbonimido".
    // (The name as the rest of the reader sees it, its enclosing marks all parentheses.)
    let norm = normalize(name);
    if norm.starts_with("carbon") || norm.starts_with("carbam") {
        if let Some(smi) = read_carbonic_replacement(&norm) {
            return Some(smi);
        }
    }
    if norm.ends_with("formazan") {
        if let Some(smi) = read_formazan(&norm) {
            return Some(smi);
        }
    }
    if norm.ends_with("oxide") {
        if let Some(smi) = read_diazene_oxide(&norm) {
            return Some(smi);
        }
    }
    if norm.ends_with("hydroxylamine") {
        if let Some(smi) = read_hydroxylamine(&norm) {
            return Some(smi);
        }
    }
    if norm.ends_with("imine") {
        if let Some(smi) = read_hetero_imine(&norm) {
            return Some(smi);
        }
    }
    // The oxygen of a chain heteroatom, named by the suffix ("phenylphosphanone",
    // "1,2-dimethyl-1λ⁴,2λ⁴-disulfane-1,2-dione", P-64.4.1, P-68.4.3.2).
    if norm.ends_with("one") {
        if let Some(smi) = read_hetero_one(&norm) {
            return Some(smi);
        }
    }
    if norm.ends_with(" acid")
        || norm.ends_with(" amide")
        || norm.ends_with(" diamide")
        || norm.ends_with(" triamide")
        || OXO_HALIDES.iter().any(|(w, _, _)| norm.ends_with(w))
        // The esters of those acids, whose groups are words of their own ("methyl
        // diphenylphosphinite").
        || (norm.contains(' ') && (norm.ends_with("ate") || norm.ends_with("ite")))
    {
        if let Some(smi) = read_oxoacid(&norm) {
            return Some(smi);
        }
    }
    if norm.contains(' ') && HALOGEN_ESTERS.iter().any(|e| norm.ends_with(e.2)) {
        if let Some(smi) = read_halogen_ester(&norm) {
            return Some(smi);
        }
    }
    if norm.ends_with("nitrite") || norm.ends_with("nitrate") || norm.ends_with("nitramide") || norm.ends_with("nitrous amide") || norm.ends_with("hydrazide") {
        if let Some(smi) = read_nitrogen_acid(&norm) {
            return Some(smi);
        }
    }
    // Multiplicative names: "2,2′-oxydi(ethan-1-amine)" (P-15.3).
    if let Some(smi) = crate::multiplic::read(name) {
        return Some(smi);
    }
    if name.ends_with("sulfonimidamide") || name.ends_with("sulfonimidate") {
        if let Some(smi) = read_sulfonimidic(name) {
            return Some(smi);
        }
    }
    if name.ends_with("amide") && name.contains("sulf") {
        if let Some(smi) = read_sulfur_imidamide(name) {
            return Some(smi);
        }
    }
    if low_ends_with_peroxy(name) {
        if let Some(smi) = read_peroxy(name) {
            return Some(smi);
        }
    }
    if name.to_lowercase().ends_with("thioate") {
        if let Some(smi) = read_thio_ester(name) {
            return Some(smi);
        }
    }
    let low_name = name.to_lowercase();
    if low_name.ends_with("imidic acid") || low_name.ends_with("imidothioic acid") || low_name.ends_with("hydrazonic acid") {
        if let Some(smi) = read_imidic(name) {
            return Some(smi);
        }
    }
    if name.ends_with("ate") || name.ends_with("ate)") || name.ends_with("ate]") {
        if let Some(smi) = read_polyol_ester(name) {
            return Some(smi);
        }
        if let Some(smi) = read_carbamimidate(name) {
            return Some(smi);
        }
        if let Some(smi) = read_replaced_ester(name) {
            return Some(smi);
        }
        if let Some(smi) = read_assembly_ester(name) {
            return Some(smi);
        }
    }
    if name.ends_with("anhydride") || name.ends_with(" peroxide") {
        if let Some(smi) = read_anhydride_or_peroxide(name) {
            return Some(smi);
        }
    }
    if ACYL_CLASSES.iter().any(|c| name.ends_with(c.0)) && name.contains(' ') {
        if let Some(smi) = read_acyl_class(name) {
            return Some(smi);
        }
    }
    if ACYL_HALIDES.iter().any(|h| name.ends_with(h.1)) {
        if let Some(smi) = read_acyl_halide(name) {
            return Some(smi);
        }
    }
    if name.ends_with("cyanide") {
        if let Some(smi) = read_acyl_cyanide(name) {
            return Some(smi);
        }
    }
    if name.ends_with("lithium") || name.ends_with("magnesium") || name.ends_with("zinc") {
        if let Some(smi) = read_organometal(name) {
            return Some(smi);
        }
    }
    // "benzyl(di-tert-butyl)phosphine": the same as "benzyldi(tert-butyl)phosphine".
    // Only the plain groups: "(tri-tert-butoxysilyl)" is another thing.
    for m in ["di", "tri", "tetra"] {
        for t in ["tert-butyl", "tert-butoxy", "tert-pentyl", "sec-butyl"] {
            let from = format!("({m}-{t})");
            if name.contains(&from) {
                return name_to_smiles(&name.replace(&from, &format!("{m}({t})")));
            }
        }
    }
    if ["thioic s-acid", "thioic o-acid", "dithioic acid", "dithioate"].iter().any(|e| name.to_lowercase().ends_with(e)) {
        // Only when it reads: "…dithioate" is also the ending of the phosphorus acids'
        // esters ("O-phenyl phosphorofluoridodithioate"), which are read further down.
        if let Some(smi) = read_thioic_acid(name) {
            return Some(smi);
        }
    }
    // Other nuclides ("[¹³C]methoxy", "[1-¹³C]acetate", "[¹⁸F]fluoro"): the name without them,
    // then the labelled atoms that give the name back.
    if !["²H", "³H", "²h", "³h"].iter().any(|w| name.contains(w)) {
        if let Some(smi) = read_nuclides(name) {
            return Some(smi);
        }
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
            // The S of the stand-in: the one with three O atoms (others are "methylsulfanyl" etc.).
            let ss: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].el == 16 && d.neighbors(i).iter().filter(|&&o| d.atoms[o].el == 8 && d.neighbors(o).len() == 1).count() == 3).collect();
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
    // It gives way to the other rules for an "-ide" name, the anions of a carbon or of a
    // parent hydride among them, so a name it cannot read is read further down.
    let azolide = || -> Option<String> {
        let head = name.strip_suffix("-ide")?;
        let digits: String = head.chars().rev().take_while(|c| c.is_ascii_digit()).collect();
        let base = &head[..head.len() - digits.len()];
        if digits.is_empty() || !base.ends_with('-') || !base[..base.len() - 1].ends_with(|c: char| c.is_ascii_alphabetic()) {
            return None;
        }
        let stem = &base[..base.len() - 1];
        let smi = name_to_smiles_inner(&if stem.ends_with("ium") { stem.to_string() } else { format!("{}e", stem) })?;
        let mut d = formats::parse_smiles(&smi).ok()?;
        let nh: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].el == 7 && d.atoms[i].charge == 0 && d.neighbors(i).len() == 2 && d.bond_order_sum(i) == 2 && d.implicit_h(i) == 1 && doc_in_ring(&d, i)).collect();
        let [x] = nh[..] else { return None };
        d.atoms[x].charge = -1;
        Some(formats::write_smiles(&d))
    };
    if let Some(smi) = azolide() {
        return Some(smi);
    }
    // The ions of a single atom, whose names say the hydride and what became of it: read before
    // the rest, since "oxidanium" is H₃O⁺ and not an oxidane that merely gained a charge.
    if let Some(smi) = read_atom_ion(name) {
        return Some(smi);
    }
    // A doubly charged centre, read before the rest as well: the hydrogens the parser leaves on
    // it are those of the hydride, one too many for each charge.
    if name.ends_with("bis(ylium)") {
        if let Some(smi) = read_bis_ylium(name) {
            return Some(smi);
        }
    }
    READ_DEPTH.with(|c| c.set(c.get() + 1));
    let smi = name_to_smiles_inner(name).or_else(|| {
        // A skeleton whose own atoms carry λ marks, read without them.
        name.contains('λ').then(|| read_lambda_marks(name)).flatten()
    });
    let outer = READ_DEPTH.with(|c| {
        c.set(c.get() - 1);
        c.get() == 0
    });
    // A group's name on its own is the radical of that name (P-71.1): "propyl", "benzoyl",
    // "cyclohexylidene". Last of all, so that no compound's name is read this way.
    let smi = match smi {
        Some(s) => s,
        None if outer => {
            return read_alkyl_class(name)
                .or_else(|| read_radical(name))
                .or_else(|| read_atom_ion(name))
                .or_else(|| read_suffix_radical(name))
                .or_else(|| read_suffix_anion(name))
                .or_else(|| read_multi_suffix_anion(name))
                .or_else(|| read_suffix_ylium(name))
                .or_else(|| read_multi_suffix_ylium(name))
                .or_else(|| read_bis_ylium(name))
                .or_else(|| read_multi_suffix_radical(name))
                .or_else(|| read_acyl_polyradical(name))
                .or_else(|| crate::multiplic::read_radical_assembly(name))
                .or_else(|| read_sites_name(name, "diylidene", 2, 2))
                .or_else(|| read_sites_name(name, "triylidene", 3, 2))
                .or_else(|| read_sites_name(name, "tetrayl", 4, 1))
                .or_else(|| read_sites_name(name, "triyl", 3, 1))
                .or_else(|| read_sites_name(name, "diyl", 2, 1))
                .or_else(|| read_sites_name(name, "triide", 3, 0))
                .or_else(|| read_sites_name(name, "diide", 2, 0))
                .or_else(|| read_sites_name(name, "diide", 1, 0))
                .or_else(|| read_sites_name(name, "ide", 1, 0))
                // A radical centre on an ion, the ionic suffix before the radical one
                // ("trimethylboranuidyl", "ethan-2-id-1-yl", "propyloxidaniumyl", P-75.2).
                .or_else(|| read_sites_name(name, "ylidene", 1, 2))
                .or_else(|| read_sites_name(name, "yl", 1, 1))
                .or_else(|| read_delocalized(name))
                .or_else(|| read_ide_as_group(name))
                .or_else(|| read_ylium(name))
                .or_else(|| read_ring_ylium(name))
                .or_else(|| read_bis_ylium(name));
        }
        None => return None,
    };
    // A ferrocene: the substituted ring read here, the iron and the other ring added — once,
    // for the whole name (a complex's ferrocenyl ligands are read inside it).
    if outer && name.to_lowercase().contains("ferrocen") && (smi.contains("[C-]") || smi.contains("[CH-]")) {
        let k = smi.matches("[C-]").count() + smi.matches("[CH-]").count();
        return Some(format!("{}{}", smi, ".[Fe+2].[cH-]1cccc1".repeat(k)));
    }
    Some(smi)
}

/// A ring or chain name with λ marks on its own skeletal atoms ("1λ⁴,2,3-trithiane",
/// "6λ⁵-phosphaspiro[4.5]decane", "λ⁴-thiane"): the name without the marks says the skeleton,
/// and the hydrogens the marks stand for go on the atoms of those locants (P-14.1.3). The
/// locants come from naming the plain skeleton again, as the hydrogen isotopes' reader does.
/// A ring cation named "-ylium" (P-73.3): the same ring as the "-ium" name, the λ marks of its
/// own atoms left out, since the ring and the charge say the same. Also the four retained names
/// of Table 7.5 ("pyrylium").
fn read_ring_ylium(name: &str) -> Option<String> {
    for (word, ring) in [("pyrylium", "pyran"), ("thiopyrylium", "thiopyran"), ("selenopyrylium", "selenopyran"), ("telluropyrylium", "telluropyran")] {
        if let Some(head) = name.strip_suffix(word) {
            return name_to_smiles(&format!("{}{}-1-ium", head, ring));
        }
    }
    let head = name.strip_suffix("ylium")?;
    // Not a group's own "-ylium" name, which `read_ylium` takes: this one has the locant of a
    // ring atom before it ("…-1-ylium").
    let plain: String = head.strip_suffix('-').and_then(|h| h.rsplit_once('-')).filter(|(_, l)| l.chars().all(|c| c.is_ascii_digit()))?.0.to_string();
    let locant = head.strip_suffix('-')?.rsplit_once('-')?.1.to_string();
    // The marks come out two ways: with the locant each stands on and without it, since a ring
    // name may own that locant itself ("1λ⁴-benzopyran" is "1-benzopyran", "1λ⁴-pyran" is
    // "pyran").
    let mut keep = String::new();
    let mut drop = String::new();
    let mut rest = plain.as_str();
    while let Some(p) = rest.find('λ') {
        let (h, tail) = rest.split_at(p);
        let after = &tail['λ'.len_utf8()..];
        let c = after.chars().next()?;
        if !"⁰¹²³⁴⁵⁶⁷⁸⁹".contains(c) && !c.is_ascii_digit() {
            return None;
        }
        let without_loc = h.trim_end_matches(|c: char| c.is_ascii_digit());
        keep.push_str(h);
        drop.push_str(without_loc);
        rest = &after[c.len_utf8()..];
    }
    let tail = rest.strip_prefix('-').unwrap_or(rest);
    let candidates = [format!("{}{}", keep, rest), format!("{}{}", keep, tail), format!("{}{}", drop, tail), format!("{}{}", drop.trim_end_matches('-'), tail)];
    candidates.iter().find_map(|base| name_to_smiles(&format!("{}-{}-ium", base.trim_end_matches('-'), locant)))
}

fn read_lambda_marks(name: &str) -> Option<String> {
    let mut marks: Vec<(String, i32)> = Vec::new();
    // Which marks the whole structure's numbering does not reach: those inside a substituent's
    // own brackets, or in any but the last word, which are their own part's locants. Only the
    // ring builder can place those.
    let mut nested: Vec<bool> = Vec::new();
    let mut depth = 0i32;
    // The name without the marks, in two forms: keeping each mark's locant, as a name whose
    // skeleton owns it does ("1λ⁴,2,3-trithiane"), and dropping it, as one where the mark
    // brought its own does ("5λ⁴-thianthrene").
    let mut keep = String::new();
    let mut drop = String::new();
    let mut drop_hyphen = false;
    let mut rest = name;
    while let Some(p) = rest.find('λ') {
        let (head, tail) = rest.split_at(p);
        let after = &tail['λ'.len_utf8()..];
        let c = after.chars().next()?;
        let n = "⁰¹²³⁴⁵⁶⁷⁸⁹".chars().position(|d| d == c).map(|i| i as i32).or_else(|| c.to_digit(10).map(|d| d as i32))?;
        // The locant the mark belongs to, written just before it.
        let loc: String = head.chars().rev().take_while(|c| c.is_ascii_digit() || *c == '\'' || *c == '′').collect::<Vec<char>>().into_iter().rev().collect();
        keep.push_str(head);
        // Dropping the locant would leave the hyphen before it beside the one after the mark
        // ("…-dioxo--thiomorpholin-4-yl"), so one of the two goes.
        let piece = &head[..head.len() - loc.len()];
        let piece = if drop_hyphen { piece.strip_prefix('-').unwrap_or(piece) } else { piece };
        drop.push_str(piece);
        depth += head.chars().filter(|c| "([{".contains(*c)).count() as i32 - head.chars().filter(|c| ")]}".contains(*c)).count() as i32;
        // The same goes for a mark in any but the last word of the name: in an ester or a salt
        // ("1λ⁴-thian-3-yl acetate") each word has a numbering of its own.
        nested.push(depth > 0 || after.contains(' '));
        drop_hyphen = !loc.is_empty() && drop.ends_with('-');
        marks.push((loc.clone(), n));
        rest = &after[c.len_utf8()..];
        // A mark with no locant of its own stands before the name: "λ⁴-thiane".
        if loc.is_empty() {
            rest = rest.strip_prefix('-').unwrap_or(rest);
        }
    }
    keep.push_str(rest);
    // Without the locant one hyphen is left over, either the one before it ("…phenyl)-thianthrene")
    // or the one after the mark ("…-5H--dipyrido…"): both ways are tried.
    let tail = rest.strip_prefix('-').unwrap_or(rest);
    let joined = format!("{}{}", drop, tail);
    let dehyphen = format!("{}{}", drop.trim_end_matches('-'), tail);
    if marks.is_empty() || marks.len() > 4 {
        return None;
    }
    // The skeleton read without the marks is a mancude ring whose λ atom takes no double bond,
    // while these names often have one there ("3H-1λ⁴-thiophene", "1λ⁴,3-dithiole", and
    // "1λ⁶-thiopyran", which needs no indicated hydrogen at all): the marks go to the ring
    // builder first, so that the λ atom is among the atoms a double bond can go to, and the
    // name is read without them only where that fails.
    if marks.iter().any(|(l, _)| !l.is_empty()) {
        let bases = [keep.clone(), joined.clone(), dehyphen.clone()];
        let out = LAMBDA_READ.with(|m| {
            if !m.borrow().is_empty() {
                return None;
            }
            *m.borrow_mut() = marks.clone();
            let got = bases.iter().find_map(|base| lambda_marks_on(base, &marks, &nested));
            m.borrow_mut().clear();
            got
        });
        if out.is_some() {
            return out;
        }
    }
    for base in [keep, joined, dehyphen] {
        if let Some(smi) = lambda_marks_on(&base, &marks, &nested) {
            return Some(smi);
        }
    }
    None
}

/// The structure of `base` with the hydrogens the λ marks stand for on the atoms of their
/// locants, as this namer numbers that structure.
fn lambda_marks_on(base: &str, marks: &[(String, i32)], nested: &[bool]) -> Option<String> {
    // Naming the skeleton below reads names of its own, which would come back here: the locants
    // of one of those names are not the ones being placed, so that way round is not read.
    if LAM_NAMING.with(|f| f.get()) {
        return None;
    }
    let smi = name_to_smiles(base)?;
    // A mark inside a substituent's own brackets carries that group's ring locants, not the
    // whole structure's, so only the ring builder can place it.
    let marks: Vec<(String, i32)> = marks.iter().enumerate().filter(|(k, _)| !nested.get(*k).copied().unwrap_or(false)).map(|(_, m)| m.clone()).collect();
    if marks.is_empty() {
        return Some(smi);
    }
    let b = formats::parse_smiles(&smi).ok()?;
    LAM_NAMING.with(|f| f.set(true));
    let raw = structure_to_name_raw(&b);
    LAM_NAMING.with(|f| f.set(false));
    let (_, map) = raw?;
    let mut d = b.clone();
    for (loc, n) in &marks {
        let at = if loc.is_empty() {
            // The only heteroatom of the skeleton.
            let hetero: Vec<usize> = (0..b.atoms.len()).filter(|&i| b.atoms[i].el != 6 && b.atoms[i].el != 1).collect();
            match hetero[..] {
                [i] => i,
                _ => return None,
            }
        } else {
            *map.iter().find(|(_, v)| *v == loc)?.0
        };
        let h = n - d.bond_order_sum(at);
        // Nothing to do where the atom already holds the bonds the mark gives it: the ring
        // builder has counted the mark in, and its hydrogens are set from it ("1H-1λ⁴-thiophene").
        if h == 0 {
            continue;
        }
        if !(1..=8).contains(&h) || !crate::elements::valences(d.atoms[at].el).contains(n) {
            return None;
        }
        d.atoms[at].hydrogens = Some(h as u8);
    }
    Some(formats::write_smiles(&d))
}

fn name_to_smiles_inner(name: &str) -> Option<String> {
    let mut s = normalize(name);
    if s.is_empty() {
        return None;
    }
    // Ureas: "phenylurea", "n,n'-dimethylthiourea"; guanidines, with N″ on the =N.
    // Cyanamide (P-66.1.6.2): "diethylcyanamide", "(propan-2-yl)cyanamide".
    if let Some(head) = s.strip_suffix("cyanamide") {
        if head.is_empty() {
            return Some("NC#N".into());
        }
        if let Some(prefs) = parse_prefixes(head, 0).filter(|p| p.parent_locs.is_none() && p.list.iter().all(|x| x.locs.is_empty() || x.locs.iter().all(|l| l == "N"))) {
            let n: usize = prefs.list.iter().map(|x| x.count).sum();
            if (1..=2).contains(&n) {
                let groups: String = prefs.list.iter().map(|x| format!("({})", x.smiles).repeat(x.count)).collect();
                return Some(format!("N{groups}C#N"));
            }
        }
    }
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
    // A protonated nitrile: "benzonitrilium", "acetonitrilium" (P-73.1.2.1).
    if let Some(head) = s.strip_suffix("nitrilium") {
        if let Some(smi) = name_to_smiles_inner(&format!("{}nitrile", head)) {
            if let Some(at) = smi.rfind("#N") {
                return Some(format!("{}#[NH+]{}", &smi[..at], &smi[at + 2..]));
            }
            if let Some(at) = smi.rfind("N#") {
                return Some(format!("{}[NH+]#{}", &smi[..at], &smi[at + 2..]));
            }
        }
        return None;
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
    // A parent hydride with a λ mark: "triphenyl-λ⁵-phosphane", "methyl-λ⁶-sulfane".
    if s.contains('λ') {
        if let Some(g) = lambda_hydride(&s, "", 0) {
            return Some(g);
        }
    }
    // Onium ions and phosphines: every group sits on the central P or N.
    // Onium ions named from a parent hydride (P-73.1.1): "trimethylsulfanium",
    // "chlorotri(methyl)phosphanium", "acetyl(methyl)chloranium". The PINs end in "-anium"; the
    // older "-onium" names are read as well. Hydrogens the name leaves out are filled in, so
    // "dimethylsulfanium" is Me₂SH⁺.
    for (end, sym, std) in [
        ("azanium", "N", 4), ("ammonium", "N", 4),
        ("phosphanium", "P", 4), ("phosphonium", "P", 4),
        ("arsanium", "As", 4), ("arsonium", "As", 4),
        ("stibanium", "Sb", 4), ("stibonium", "Sb", 4),
        ("bismuthanium", "Bi", 4),
        ("oxidanium", "O", 3), ("oxonium", "O", 3),
        ("sulfanium", "S", 3), ("sulfonium", "S", 3),
        ("selanium", "Se", 3), ("selenonium", "Se", 3),
        ("telluranium", "Te", 3), ("telluronium", "Te", 3),
        ("fluoranium", "F", 2), ("chloranium", "Cl", 2), ("bromanium", "Br", 2), ("iodanium", "I", 2),
    ] {
        let Some(head_text) = s.strip_suffix(end) else { continue };
        // Not a word that only ends in one of these ("…ylammonium" is this, "…diazonium" is not).
        let mut c = Cur::new(head_text);
        let mut groups = Vec::new();
        let mut ok = true;
        while !c.done() {
            c.eat("-");
            if c.done() {
                break;
            }
            match substituent(&mut c, 0) {
                Some((count, g)) => {
                    for _ in 0..count {
                        groups.push(g.clone());
                    }
                }
                None => {
                    ok = false;
                    break;
                }
            }
        }
        // A ylidene or ylidyne group takes two or three of the centre's bonds
        // ("ethylideneoxidanium", "ethylidyneoxidanium").
        let used: usize = groups.iter().map(|g: &String| if g.starts_with('=') { 2 } else if g.starts_with('#') { 3 } else { 1 }).sum();
        if !ok || groups.is_empty() || used > std {
            continue;
        }
        let h = std - used;
        let atom = match h {
            0 => format!("[{}+]", sym),
            1 => format!("[{}H+]", sym),
            n => format!("[{}H{}+]", sym, n),
        };
        return Some(format!("{}{}", atom, groups.iter().map(|g| format!("({})", g)).collect::<String>()));
    }
    for (end, head, need) in [("phosphonium", "[P+]", 4), ("arsonium", "[As+]", 4), ("ammonium", "[N+]", 4), ("sulfanium", "[S+]", 3), ("oxidanium", "[O+]", 3), ("iodanium", "[I+]", 2), ("phosphanium", "[PH+]", 3), ("phosphine oxide", "P(=O)", 3), ("phosphine sulfide", "P(=S)", 3), ("phosphine selenide", "P(=[Se])", 3), ("arsane oxide", "[As](=O)", 3), ("arsane selenide", "[As](=[Se])", 3), ("arsane sulfide", "[As](=S)", 3), ("phosphane oxide", "P(=O)", 3), ("phosphane sulfide", "P(=S)", 3), ("phosphane selenide", "P(=[Se])", 3), ("λ5-phosphanone", "P(=O)", 3), ("λ⁵-phosphanone", "P(=O)", 3), ("l5-phosphanone", "P(=O)", 3), ("λ⁵-phosphane", "P", 5), ("λ⁵-phosphane", "P", 4), ("λ⁵-arsane", "[As]", 5), ("λ⁵-stibane", "[Sb]", 5), ("λ⁵-bismuthane", "[Bi]", 5), ("λ5-phosphane", "P", 5), ("λ5-arsane", "[As]", 5), ("λ5-stibane", "[Sb]", 5), ("λ5-bismuthane", "[Bi]", 5), ("phosphine", "P", 3), ("phosphane", "P", 3)] {
        if let Some(head_text) = s.strip_suffix(end) {
            let mut c = Cur::new(head_text);
            let mut out = head.to_string();
            let mut k = 0;
            // What stands before the word may be no list of groups at all, as the "di" of
            // "diphosphane" is not: the name is then left to the paths that follow.
            let mut ok = true;
            while !c.done() {
                c.eat("-");
                if c.done() {
                    break;
                }
                let Some((count, g)) = substituent(&mut c, 0) else {
                    ok = false;
                    break;
                };
                for _ in 0..count {
                    out.push('(');
                    out.push_str(&g);
                    out.push(')');
                    k += 1;
                }
            }
            if !ok {
                continue;
            }
            // Two groups on a phosphanium: R₂PH₂⁺.
            if head == "[PH+]" && k == 2 {
                return Some(out.replacen("[PH+]", "[PH2+]", 1));
            }
            // An oxide, sulfide or selenide with places left: the hydrogens are written out,
            // since the bonds alone would make the atom trivalent instead
            // ("(propan-2-yl)phosphane sulfide" is PH₂(=S)R, a λ⁵ phosphorus).
            let chalc = head.contains("(=");
            if k == need && !(chalc && need == 3) {
                return Some(out);
            }
            if chalc && need == 3 && k >= 1 && k <= 3 {
                let (sym, rest) = head.split_once("(=")?;
                let plain = sym.trim_start_matches('[').trim_end_matches(']');
                let fill = match 3 - k {
                    0 => return Some(out),
                    1 => format!("[{}H]", plain),
                    n => format!("[{}H{}]", plain, n),
                };
                return Some(out.replacen(head, &format!("{}(={}", fill, rest), 1));
            }
            if need == 3 && k < 3 {
                return Some(out);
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
    // Methanide anions: "dicyano(trifluoromethanesulfonyl)methanide".
    if let Some(head) = s.strip_suffix("methanide").filter(|h| !h.is_empty()) {
        let (k, groups) = groups_on_atom(head, 0)?;
        return (k == 3).then(|| format!("[C-]{}", groups));
    }
    // The anions of a hydride ion's addition: "trifluoro(phenyl)boranuide",
    // "difluoro(phenyl)sulfanuide", "diphenyliodanuide" (P-72.3). The groups fill the atom's
    // standard bonding number and one more; any hydrogens left are written out, since a bare
    // bracket's own count is the standard one.
    for &(el, word, std) in UIDE_WORDS {
        if let Some(head) = s.strip_suffix(word).filter(|h| !h.is_empty()) {
            let (k, groups) = groups_on_atom(head, 0)?;
            if k > std as usize + 1 {
                return None;
            }
            let sym = crate::elements::symbol(el);
            let h = std as usize + 1 - k;
            let atom = match h {
                0 => format!("[{sym}-]"),
                1 => format!("[{sym}H-]"),
                _ => format!("[{sym}H{h}-]"),
            };
            return Some(format!("{atom}{groups}"));
        }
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
                // A name this does not fit is left to the rest ("dimethyldisulfane" is a chain
                // of two sulfurs, not one bearing a "dimethyldi" group).
                let Some((k, groups)) = (if head_text.is_empty() && oh > 0 { Some((0, String::new())) } else { groups_on_atom(head_text, 0) }) else { continue };
                if (k == 0 && oh == 0) || k + oh > val {
                    continue;
                }
                return Some(format!("{}{}{}", bracket_atom(sym, val - k - oh), groups, "(O)".repeat(oh)));
            }
        }
    }
    let words: Vec<&str> = s.split(' ').collect();
    if let Some(smi) = read_phosphorous_amide_halide_ester(&words) {
        return Some(smi);
    }
    if let Some(head) = s.strip_suffix("phosphonofluoridodithioate").filter(|h| !h.is_empty() && !h.contains(' ')) {
        return Some(format!("P(=S)([S-])(F){}", substituent_whole(head, 0)?));
    }
    if let [first, "phosphorofluoridodithioate"] = words[..] {
        let g = first.strip_prefix("o-")?;
        let g = substituent_whole(g, 0).or_else(|| substituent_whole(&format!("({})", g), 0))?;
        return Some(format!("P(=S)([S-])(F)O{}", g));
    }
    // Phosphonic acids: "methylphosphonic acid", "(2-aminoethyl)phosphonic acid".
    if let Some(r) = s.strip_suffix("phosphonic acid").filter(|r| !r.is_empty() && !r.ends_with(' ')) {
        return Some(format!("P(=O)(O)(O){}", substituent_whole(r, 0)?));
    }
    // Arsonic and arsinic acids: "phenylarsonic acid", "diphenylarsinic acid".
    if let Some(r) = s.strip_suffix("arsonic acid").filter(|r| !r.is_empty() && !r.ends_with(' ')) {
        return Some(format!("[As](=O)(O)(O){}", substituent_whole(r, 0)?));
    }
    if let Some(r) = s.strip_suffix("arsinic acid").filter(|r| !r.is_empty() && !r.ends_with(' ')) {
        let (k, groups) = groups_on_atom(r, 0)?;
        return (k == 2).then(|| format!("[As](=O)(O){}", groups));
    }
    // Phosphoric and phosphonic esters: "triethyl phosphate", "diethyl hydrogen phosphate",
    // "bis(…) phosphate", "diethyl benzylphosphonate".
    let last = words[words.len() - 1];
    let phosphonate = last.strip_suffix("phosphonate").filter(|r| !r.is_empty()).and_then(|r| substituent_whole(r, 0));
    let phosphite = last == "phosphite";
    // H-phosphonates: "propan-2-yl phosphonate", "diethyl phosphonate".
    let h_phos = last == "phosphonate";
    let sulfite = last == "sulfite";
    let sulfate = last == "sulfate" || sulfite;
    // Carbonic acid, the chains of it, and their esters: "dimethyl carbonate", "methyl hydrogen
    // carbonate", "dicarbonic acid", "dimethyl dicarbonate".
    let carbons = |w: &str, tail: &str| MULT.iter().take(9).position(|m| w == format!("{m}{tail}")).map(|k| k.max(1));
    if let Some(n) = s.strip_suffix(" acid").and_then(|a| carbons(a, "carbonic")) {
        return Some(format!("OC(=O){}O", "OC(=O)".repeat(n - 1)));
    }
    let carbonate = carbons(last, "carbonate");
    if (words.len() >= 2 || phosphonate.is_some()) && (last == "phosphate" || phosphite || phosphonate.is_some() || h_phos || sulfate || carbonate.is_some()) {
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
        let slots = if phosphonate.is_some() || h_phos || sulfate || carbonate.is_some() { 2 } else { 3 };
        if (groups.is_empty() && phosphonate.is_none()) || groups.len() + h > slots {
            return None;
        }
        if phosphite && (groups.len() != 3 || h > 0) {
            return None;
        }
        // A chain of carbonyl carbons bridged by oxygen, with an end group at each end.
        if let Some(n) = carbonate {
            let ends: Vec<String> = groups
                .iter()
                .map(|g| format!("O{}", g))
                .chain((0..slots - groups.len()).map(|k| if k < h { "O".to_string() } else { "[O-]".to_string() }))
                .collect();
            let [t1, t2] = &ends[..] else { return None };
            return Some(format!("O=C({}){}{}", t1, "OC(=O)".repeat(n - 1), t2));
        }
        let mut smi = String::from(if phosphite { "P" } else if h_phos { "O=[PH]" } else if sulfite { "O=S" } else if sulfate { "O=S(=O)" } else { "O=P" });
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
    // Esters of a polybasic acid with every acid group esterified, each alkyl group its own
    // word (P-65.6.3.2.1).
    if let Some(r) = read_poly_ester(&words) {
        return Some(r);
    }
    // Esters: "ethyl propanoate", "methyl 4-hydroxybenzoate".
    if words.len() == 2 && (words[1].ends_with("oate") || words[1].ends_with("carboxylate") || words[1].ends_with("sulfonate")) {
        // "methyl(pentyl)amino benzoate": a group with prefixes in parentheses reads enclosed.
        let r = substituent_whole(words[0], 0).or_else(|| substituent_whole(&format!("({})", words[0]), 0))?;
        let (sk, root) = compound(words[1], false, Some(&r), 0)?;
        return Some(sk.smiles(root, 0));
    }
    // Anions named alone: "benzoate", "propanoate", "pyridine-3-carboxylate": the ester's
    // alkyl group is a marker turned into "[O-]".
    if words.len() == 1 && (s.ends_with("oate") || s.ends_with("carboxylate") || s.ends_with("sulfonate") || s.ends_with("ate")) {
        if let Some((sk, root)) = compound(&s, false, Some("~"), 0) {
            // A thioacid's anion carries the charge on sulfur: "benzenecarbodithioate".
            return Some(sk.smiles(root, 0).replace("O~", "[O-]").replace("S~", "[S-]"));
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

/// Esters of a polybasic acid with every acid group esterified, the alkyl groups cited as
/// separate words in alphanumerical order (P-65.6.3.2.1): "dimethyl butanedioate",
/// "ethyl methyl propanedioate", "bis(2-ethylhexyl) benzene-1,2-dicarboxylate".
fn read_poly_ester(words: &[&str]) -> Option<String> {
    let last = words.split_last()?.0;
    // The alkyl groups, a multiplier standing for that many of them.
    // Without locants the alkyl words stand in the order of the acid groups; with them
    // ("1-benzyl 2-tert-butyl"), written when the groups differ and the acid groups are not
    // alike, they go by the locant, lowest first, as the marks do.
    let one = |w: &str| -> Option<Vec<String>> {
        let mut c = Cur::new(w);
        match substituent(&mut c, 0).filter(|_| c.done()) {
            Some((k, g)) => Some(vec![g; k]),
            None => substituent_whole(w, 0).map(|g| vec![g]),
        }
    };
    let mut groups: Vec<String> = Vec::new();
    let plain: Option<Vec<Vec<String>>> = words[..words.len() - 1].iter().map(|w| one(w)).collect();
    match plain {
        Some(gs) => groups = gs.concat(),
        None => {
            let mut with: Vec<(u32, String)> = Vec::new();
            for w in &words[..words.len() - 1] {
                let (loc, rest) = w.split_once('-').filter(|(l, _)| !l.is_empty() && l.chars().all(|c| c.is_ascii_digit() || c == ',' || c == '′'))?;
                let bare = strip_paren(rest);
                let gs = one(bare).or_else(|| one(rest))?;
                let ls: Vec<&str> = loc.split(',').collect();
                if ls.len() != gs.len() {
                    return None;
                }
                with.extend(ls.into_iter().zip(gs).map(|(l, g)| (locant_key(l), g)));
            }
            with.sort_by(|a, b| a.0.cmp(&b.0));
            groups = with.into_iter().map(|p| p.1).collect();
        }
    }
    if groups.len() < 2 {
        return None;
    }
    // The acid groups are marked, as they are for an anion named alone, and each mark
    // becomes an alkyl group. The marks come in the order of the parent's own locants.
    let (sk, root) = compound(last, false, Some("~"), 0)?;
    let mut smi = sk.smiles(root, 0);
    if smi.matches('~').count() != groups.len() {
        return None;
    }
    for g in &groups {
        smi = smi.replacen('~', g, 1);
    }
    Some(smi)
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
    // S, Se or Te atoms joined by oxygen: "dithioxane", "diselenoxane" (P-21.2.3.1, P-68.4.2).
    // Joined directly they are chains read elsewhere ("trisulfane").
    const CHALCOGENS: [(&str, &str, &str, usize); 3] = [("S", "sulfane", "thia", 2), ("Se", "selane", "selena", 2), ("Te", "tellane", "tellura", 2)];
    // The longest parent name the text ends with: (head, symbol, bonding number, centres, link).
    let mut best: Option<(&str, &str, usize, usize, Option<&str>)> = None;
    for k in 2..MANY.len() {
        for (sym, word, a, val) in ELS.into_iter().chain(CHALCOGENS) {
            let mut forms: Vec<(String, Option<&str>)> = if val == 2 { Vec::new() } else { vec![(format!("{}{}", MANY[k], word), None)] };
            for (x, xs) in LINKS {
                if val == 2 && x != "oxane" {
                    continue;
                }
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
    // Where every centre has one place and all are taken, the groups need no locants
    // ("methyl(phenyl)dithioxane").
    let one_each = (1..=n).filter(|&p| centre(p)).all(|p| val - chain_bonds(p) == 1);
    let mut next_site = (1..=n).filter(|&p| centre(p));
    let unlocated = one_each && prefs.list.len() > 1 && prefs.list.iter().all(|p| p.locs.is_empty()) && prefs.list.iter().map(|p| p.count).sum::<usize>() == sites;
    for p in &prefs.list {
        if unlocated {
            for _ in 0..p.count {
                groups[next_site.next()?].push(p.smiles.clone());
            }
            continue;
        }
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
const HYDRIDES: [(&str, &str, usize); 8] = [
    // "methyl(phenyl)sulfane" (ChemDraw).
    ("sulfane", "S", 2),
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
/// A parent hydride or group whose name carries a λ mark: the text before the mark holds the
/// groups on the atom, and hydrogens fill it to the bonding number the mark gives
/// ("triphenyl-λ⁵-phosphane" is P with two hydrogens, "λ⁵-phosphanyl" is PH₄–), P-14.1.3.
fn lambda_hydride(name: &str, suffix: &str, depth: usize) -> Option<String> {
    const WORDS: &[(&str, &str, i32)] = &[
        ("phosphane", "P", 15), ("arsane", "[As]", 33), ("stibane", "[Sb]", 51), ("bismuthane", "[Bi]", 83),
        ("azane", "N", 7), ("sulfane", "S", 16), ("selane", "[Se]", 34), ("tellane", "[Te]", 52),
        ("oxidane", "O", 8), ("iodane", "I", 53), ("bromane", "Br", 35), ("chlorane", "Cl", 17), ("borane", "B", 5),
    ];
    // The hydride's own word, or with "yl" in place of its "e" for a group's name.
    let stem_of = |w: &str| if suffix.is_empty() { w.to_string() } else { format!("{}{}", w.strip_suffix('e').unwrap_or(w), suffix) };
    let (word, sym, _) = WORDS.iter().find(|(w, _, _)| name.ends_with(&stem_of(w)))?;
    let stem = stem_of(word);
    let head = name.strip_suffix(&stem)?.strip_suffix('-')?;
    // The mark itself, "λ" and one digit, plain or superscript.
    let (text, mark) = head.rsplit_once('λ')?;
    let n: i32 = mark.chars().next().and_then(|c| "⁰¹²³⁴⁵⁶⁷⁸⁹".chars().position(|d| d == c).map(|i| i as i32).or_else(|| c.to_digit(10).map(|d| d as i32))).filter(|_| mark.chars().count() == 1)?;
    let text = text.strip_suffix('-').unwrap_or(text);
    let (k, groups) = groups_on_atom(text, depth + 1)?;
    // One bond of a group's atom goes to the parent.
    let h = n - k as i32 - i32::from(!suffix.is_empty());
    if !(0..=8).contains(&h) {
        return None;
    }
    let plain = sym.trim_start_matches('[').trim_end_matches(']');
    let atom = match h {
        0 => sym.to_string(),
        1 => format!("[{}H]", plain),
        _ => format!("[{}H{}]", plain, h),
    };
    Some(format!("{}{}", atom, groups))
}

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
    DELOC_READ.with(|f| f.set(false));
    let smi = name_to_smiles(name)?;
    let mut d = formats::parse_smiles(&smi).ok()?;
    // A delocalized name says that the centre belongs to no one place of the ring or chain: it
    // is drawn with the conjugated bonds dashed, which is what the namer reads it back from
    // (P-76). Without that the drawing would be a localized one and keep its locants.
    if DELOC_READ.with(|f| f.replace(false)) {
        let mut dashed = d.clone();
        for b in dashed.bonds.iter_mut() {
            b.order = 1;
            b.stereo = crate::doc::Stereo::Dashed;
        }
        // Only where that drawing stands for this very structure: a fused system's delocalized
        // name is read, but drawn and named in its localized form, there being no one run of
        // dashed bonds to put the centre on.
        if delocalized_kekule(&dashed).is_some_and(|k| formats::write_smiles(&k) == smi) {
            d = dashed;
        }
    }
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
    if let Some((sk, root)) = compound(word, true, None, depth + 1) {
        return Some(sk.smiles(root, depth + 1));
    }
    read_acylamino(word, depth + 1).or_else(|| read_acylhydrazido(word, depth + 1))
}

/// An acyl group on an amine nitrogen is written as the amide it comes from, its "-amide"
/// becoming "-amido" (P-66.1.1.4.2.1): "benzamido", "propanamido", "cyclohexanecarboxamido",
/// "methanesulfonamido". This reads them; `acylamino_word` writes them.
fn read_acylamino(word: &str, depth: usize) -> Option<String> {
    let acyl = acyl_of_amido(word)?;
    Some(format!("N{}", substituent_whole(&acyl, depth)?))
}

/// The acyl group of a hydrazide's prefix, R–CO–NH–NH– (P-66.3.2.3): "acetyl" of
/// "acetohydrazido", "hydrazinecarbonyl" of "hydrazinecarbohydrazido", "ethanimidoyl" of
/// "ethanimidohydrazido".
fn acyl_of_hydrazido(word: &str) -> Option<String> {
    let b = word.strip_suffix("hydrazido").filter(|b| !b.is_empty())?;
    match b {
        "aceto" => return Some("acetyl".into()),
        "formo" => return Some("formyl".into()),
        "benzo" => return Some("benzoyl".into()),
        _ => {}
    }
    for (from, to) in [("carbo", "carbonyl"), ("imido", "imidoyl"), ("sulfono", "sulfonyl")] {
        if let Some(h) = b.strip_suffix(from) {
            return (!h.is_empty()).then(|| format!("{h}{to}"));
        }
    }
    // "propanehydrazido" from "propanoyl".
    let h = b.strip_suffix('e').filter(|h| h.ends_with(|c: char| c.is_ascii_lowercase()))?;
    Some(format!("{h}oyl"))
}

/// The other way about: the prefix an acyl group makes with hydrazine. None where the group has
/// no such name, or the word would not be read as the same group.
fn acylhydrazido_word(acyl: &str) -> Option<String> {
    let word = match acyl {
        "acetyl" => "acetohydrazido".to_string(),
        "formyl" => "formohydrazido".to_string(),
        "benzoyl" => "benzohydrazido".to_string(),
        _ => {
            if let Some(h) = acyl.strip_suffix("carbonyl") {
                format!("{h}carbohydrazido")
            } else if let Some(h) = acyl.strip_suffix("imidoyl") {
                format!("{h}imidohydrazido")
            } else if let Some(h) = acyl.strip_suffix("sulfonyl") {
                format!("{h}sulfonohydrazido")
            } else if let Some(h) = acyl.strip_suffix("oyl").filter(|h| !h.ends_with("carbam") && !h.ends_with("sulfam") && !h.ends_with("oxam") && !h.ends_with("hydrazon") && !["thi", "selen", "tellur"].iter().any(|w| h.ends_with(w))) {
                format!("{h}ehydrazido")
            } else {
                return None;
            }
        }
    };
    (!acyl.contains(['(', '[', ' ']) && acyl_of_hydrazido(&word).as_deref() == Some(acyl)).then_some(word)
}

/// Reads such a prefix: the two nitrogens, then the acyl group.
fn read_acylhydrazido(word: &str, depth: usize) -> Option<String> {
    let acyl = acyl_of_hydrazido(word)?;
    Some(format!("NN{}", substituent_whole(&acyl, depth)?))
}

/// The acyl group an "-amido" prefix is built from, and the other way about.
fn acyl_of_amido(word: &str) -> Option<String> {
    if let Some(b) = word.strip_suffix("carboxamido") {
        return (!b.is_empty()).then(|| format!("{b}carbonyl"));
    }
    if let Some(b) = word.strip_suffix("imidamido") {
        return (!b.is_empty()).then(|| format!("{b}imidoyl"));
    }
    if let Some(b) = word.strip_suffix("hydrazonamido") {
        return (!b.is_empty()).then(|| format!("{b}hydrazonoyl"));
    }
    for w in ["sulfonamido", "sulfinamido"] {
        if let Some(b) = word.strip_suffix(w) {
            return (!b.is_empty()).then(|| format!("{b}{}", w.trim_end_matches("amido") .to_string() + "yl"));
        }
    }
    let b = word.strip_suffix("amido").filter(|b| !b.is_empty())?;
    if b.ends_with("acet") || b.ends_with("form") {
        Some(format!("{b}yl"))
    } else {
        Some(format!("{b}oyl"))
    }
}

/// The prefix of an acyl group on an amine nitrogen, from the acyl group's own name: "acetyl"
/// gives "acetamido", "benzoyl" "benzamido", "cyclohexanecarbonyl" "cyclohexanecarboxamido"
/// (P-66.1.1.4.2.1). None where the acyl group has no such name.
fn acylamino_word(acyl: &str) -> Option<String> {
    let word = if let Some(b) = acyl.strip_suffix("carbonyl") {
        format!("{b}carboxamido")
    } else if let Some(b) = acyl.strip_suffix("imidoyl") {
        format!("{b}imidamido")
    } else if let Some(b) = acyl.strip_suffix("hydrazonoyl") {
        format!("{b}hydrazonamido")
    } else if let Some(b) = acyl.strip_suffix("sulfonyl") {
        format!("{b}sulfonamido")
    } else if let Some(b) = acyl.strip_suffix("sulfinyl") {
        format!("{b}sulfinamido")
    } else if let Some(b) = acyl.strip_suffix("oyl").filter(|b| !b.ends_with("carbam") && !b.ends_with("sulfam") && !b.ends_with("oxam") && !["thi", "selen", "tellur"].iter().any(|w| b.ends_with(w))) {
        // Not a carbamoyl or sulfamoyl group: those already name an amide of their own, and
        // "phenylcarbamamido" would be read as one. Not an acyl group of a chalcogen acid
        // either: the book cites those as prefixes on the nitrogen instead
        // ("N-(ethanethioyl)ethanethioamide", P-66.1.4.2).
        format!("{b}amido")
    } else if let Some(b) = acyl.strip_suffix("yl").filter(|b| b.ends_with("acet") || b.ends_with("form")) {
        format!("{b}amido")
    } else {
        return None;
    };
    // The name must say the same group when it is read again.
    (acyl_of_amido(&word).as_deref() == Some(acyl)).then_some(word)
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
    ("benzenecarbohydrazonamide", "C(N)=NN"),
    ("benzenecarboximidohydrazide", "C(NN)=N"),
    ("benzenecarbohydrazonohydrazide", "C(NN)=NN"),
    ("benzenesulfonamide", "S(N)(=O)=O"),
    ("benzenesulfinamide", "S(N)=O"),
    ("benzenesulfonic acid", "S(=O)(=O)O"),
    ("benzenesulfonate", "S(=O)(=O)O*"),
    ("benzenesulfinic acid", "S(=O)O"),
    ("benzenesulfinate", "S(=O)O*"),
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
    ("carbohydrazonamide", "C(N)=NN"),
    ("carboximidohydrazide", "C(NN)=N"),
    ("carbohydrazonohydrazide", "C(NN)=NN"),
    ("sulfonamide", "S(N)(=O)=O"),
    ("sulfinamide", "S(N)=O"),
    ("sulfonic acid", "S(=O)(=O)O"),
    ("sulfonate", "S(=O)(=O)O*"),
    ("sulfinic acid", "S(=O)O"),
    ("sulfinate", "S(=O)O*"),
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
    // Naming a compound asks the reader about the same piece of a name over and over — one
    // structure of the test set asked about the same 28 texts 295,000 times — so the answers are
    // kept. The depth belongs in the key because it is what stops the recursion.
    thread_local! {
        #[allow(clippy::type_complexity)]
        static MEMO: std::cell::RefCell<std::collections::HashMap<(String, bool, Option<String>, usize, String), Option<(Built, usize)>>> =
            std::cell::RefCell::new(std::collections::HashMap::new());
    }
    // The λ marks of the name being read belong in the key: the same text is read one way
    // without them and another with them ("1,3-thiazine" for "1λ⁴,3-thiazine").
    let lam = LAMBDA_READ.with(|m| m.borrow().iter().map(|(l, v)| format!("{l}λ{v}")).collect::<Vec<_>>().join(","));
    let key = (s.to_string(), yl, ester.map(str::to_string), depth, lam);
    if let Some(hit) = MEMO.with(|m| m.borrow().get(&key).cloned()) {
        return hit;
    }
    let got = compound_uncached(s, yl, ester, depth);
    MEMO.with(|m| {
        let mut m = m.borrow_mut();
        if m.len() > 20_000 {
            m.clear();
        }
        m.insert(key, got.clone());
    });
    got
}

fn compound_uncached(s: &str, yl: bool, ester: Option<&str>, depth: usize) -> Option<(Built, usize)> {
    if let Some((sk, r)) = benzene_compound(s, yl, ester, depth) {
        return Some((Built::S(sk), r));
    }
    if let Some((g, r)) = template_compound(s, yl, ester, depth) {
        return Some((Built::G(g), r));
    }
    if let Some((sk, r)) = hetero_chain_compound(s, yl, ester, depth) {
        return Some((Built::S(sk), r));
    }
    chain_compound(s, yl, ester, depth).map(|(sk, r)| (Built::S(sk), r))
}

/// The roots of the chains of like heteroatoms, with the atom each stands for.
const HETERO_ROOTS: &[(&str, &str)] = &[("azan", "N"), ("az", "N"), ("oxidan", "O"), ("phosphan", "P"), ("sulfan", "S"), ("arsan", "[As]"), ("selan", "[Se]"), ("stiban", "[Sb]"), ("tellan", "[Te]")];

/// Chains of like heteroatoms as parent hydrides (P-68.3.1, P-68.4.1): "dimethyltrisulfane",
/// "1,2-dimethylhydrazine", "diphenyldiazene", "1,3-diphenyltriaz-1-ene",
/// "1,2-dimethyltetraazane", "tetraazan-1-yl". One heteroatom alone is no parent here: it stays
/// a prefix on the carbon ("methoxymethane", "(methylsulfanyl)methane").
fn hetero_chain_compound(s: &str, yl: bool, ester: Option<&str>, depth: usize) -> Option<(Skel, usize)> {
    // Where the name's own prefixes end, how many atoms, which, and the text after the root.
    let mut cands: Vec<(usize, usize, &'static str, &str)> = Vec::new();
    for i in 0..s.len() {
        if !s.is_char_boundary(i) {
            continue;
        }
        let (head, r) = (&s[..i], &s[i..]);
        for (root, el) in HETERO_ROOTS {
            let Some(rest) = r.strip_prefix(root) else { continue };
            for (k, m) in MULT.iter().enumerate() {
                if k >= 2 && !m.is_empty() && head.ends_with(m) {
                    cands.push((i - m.len(), k, el, rest));
                }
            }
            // One chalcogen atom with the suffix of a chalcogen chain: "methoxysulfaneselenol",
            // "methoxysulfanediselenoperoxol" (P-68.4.2).
            if matches!(*el, "O" | "S" | "[Se]" | "[Te]") && ["ol", "ethiol", "eselenol", "etellurol", "eperoxol", "edithioperoxol", "ediselenoperoxol", "editelluroperoxol"].contains(&rest) {
                cands.push((i, 1, el, rest));
            }
        }
        // Hydrazine keeps its own name (P-68.3.1.1.1), where "diazane" would stand.
        if let Some(rest) = r.strip_prefix("hydrazin") {
            cands.push((i, 2, "N", rest));
        }
    }
    // The rightmost root first, and at one place the longest one.
    cands.sort_by(|a, b| b.0.cmp(&a.0).then(a.3.len().cmp(&b.3.len())));
    for (pre_end, n, el, rest) in cands {
        let Some((sk, root)) = hetero_skeleton(n, el, rest, yl, &s[..pre_end], ester, depth) else { continue };
        return Some((sk, root));
    }
    None
}

/// The skeleton of one such chain: `rest` is what follows the root ("e", "ene", "-1-ene",
/// "yl", "-1-yl"), `pre` the substituent prefixes before it.
fn hetero_skeleton(n: usize, el: &'static str, rest: &str, yl: bool, pre: &str, ester: Option<&str>, depth: usize) -> Option<(Skel, usize)> {
    let mut sk = Skel { atoms: vec![el; n], bonds: vec![1; n - 1], ring: false, branches: vec![Vec::new(); n] };
    let mut c = Cur::new(rest);
    let locs = c.dash_locs();
    // "-ene" for a chain with a double bond ("diazene", "triaz-1-ene"); "-ane" is saturated.
    if c.eat("ene") || (locs.is_some() && c.eat("en")) {
        if el != "N" {
            return None;
        }
        for l in locs.clone().unwrap_or_else(|| vec![1]) {
            *sk.bonds.get_mut(l.checked_sub(1)?)? = 2;
        }
    } else if locs.is_some() && !c.rest().contains("ium") {
        return None;
    } else {
        c.eat("e");
    }
    // The hydrons the chain took, by their locants: "trisulfan-2-ium", "diazene-1,2-diium"
    // (P-73.1.1.2). The chain's own "e" stands before a multiplier, and goes before "ium".
    let mut cations: Vec<usize> = Vec::new();
    let mut anions: Vec<usize> = Vec::new();
    if c.rest().contains("ium") {
        // The locants stand before the ending, after an "-ene" where there is one
        // ("diazene-1,2-diium").
        let ilocs = c.dash_locs().or_else(|| locs.clone());
        let times = c.mult().max(1);
        if !c.eat("ium") {
            return None;
        }
        // An anion of the same chain follows the cation (P-74.1.1):
        // "1,2,2,2-tetramethylhydrazin-2-ium-1-ide". Anything else after the cation is a suffix
        // group of its own ("hydrazin-1-ium-2-sulfonate"), read further down.
        if !c.done() {
            let save = c.i;
            let ok = (|| {
                let alocs = c.dash_locs()?;
                let atimes = c.mult().max(1);
                if !c.eat("ide") || !c.done() || alocs.len() != atimes {
                    return None;
                }
                let a: Vec<usize> = alocs.iter().map(|l| l.checked_sub(1)).collect::<Option<_>>()?;
                (!a.iter().any(|&k| k >= n)).then_some(a)
            })();
            match ok {
                Some(a) => anions = a,
                None => c.i = save,
            }
        }
        match &ilocs {
            Some(v) if v.len() == times => cations = v.iter().map(|l| l.checked_sub(1)).collect::<Option<_>>()?,
            // "pentamethylhydrazinium" cites no locant: the places the groups leave answer it,
            // so each is tried in turn.
            None if times == 1 && anions.is_empty() => {
                for i in 1..=n {
                    if let Some(r) = hetero_skeleton(n, el, &format!("-{i}-ium"), yl, pre, ester, depth) {
                        return Some(r);
                    }
                }
                return None;
            }
            _ => return None,
        }
        if cations.iter().any(|&k| k >= n) {
            return None;
        }
    }
    // A group of its own ("tetraazan-1-yl", "trisulfanyl") or a suffix on the chain
    // ("hydrazine-1-carboxamide", "methyldisulfanol", "diazenedicarbaldehyde").
    let ylocs = c.dash_locs();
    let mut root = 0;
    let mut suffix: Option<(usize, &'static str)> = None;
    if c.eat("yl") {
        if !yl {
            return None;
        }
        if !c.done() {
            return None;
        }
        match ylocs.as_deref() {
            Some([l]) => root = l.checked_sub(1)?,
            None => root = 0,
            _ => return None,
        }
    } else if !c.done() {
        if yl {
            return None;
        }
        let save = c.i;
        const PEROXOLS: [(&str, &str); 4] = [("peroxol", "OO"), ("dithioperoxol", "SS"), ("diselenoperoxol", "[Se][Se]"), ("ditelluroperoxol", "[Te][Te]")];
        // The "di" of "dithioperoxol" is the suffix's own, no multiplier.
        let whole = PEROXOLS.iter().any(|(w, _)| c.rest() == *w);
        let times = if whole { 1 } else { c.mult() };
        let rest = c.rest().to_string();
        let g = RING_SUFFIXES.iter().chain(PEROXOLS.iter()).find(|(w, _)| rest == *w).map(|p| p.1);
        let Some(g) = g else {
            c.i = save;
            return None;
        };
        suffix = Some((times, g));
    } else if yl || ylocs.is_some() {
        return None;
    }
    // The substituent prefixes. Without locants they fill the chain's ends, which is where
    // the only free places of a chalcogen chain are ("methyl(phenyl)triselane").
    let prefs = parse_prefixes(pre, depth)?;
    if prefs.parent_locs.is_some() {
        return None;
    }
    let mut free = vec![0usize, n - 1];
    let mut on_nitrogen: Vec<String> = Vec::new();
    let mut place: Vec<Pref> = Vec::new();
    for p in &prefs.list {
        // "N" names the suffix group's own nitrogen, not an atom of the chain.
        if p.locs.iter().all(|l| l == "N") && !p.locs.is_empty() {
            for _ in 0..p.count {
                on_nitrogen.push(p.smiles.clone());
            }
            continue;
        }
        if p.locs.iter().any(|l| l == "N") {
            let mut rest = p.clone();
            rest.locs.retain(|l| l != "N");
            rest.count = rest.locs.len();
            for _ in 0..p.count - rest.count {
                on_nitrogen.push(p.smiles.clone());
            }
            if rest.count == 0 {
                continue;
            }
            place.push(rest);
            continue;
        }
        place.push(p.clone());
    }
    for p in place.iter().filter(|p| !p.locs.is_empty()) {
        if p.locs.len() != p.count {
            return None;
        }
        for l in &p.locs {
            let k: usize = l.trim_end_matches('\'').parse().ok()?;
            if k == 0 || k > n {
                return None;
            }
            sk.branches[k - 1].push(p.smiles.clone());
            free.retain(|&x| x != k - 1);
        }
    }
    // An ester's alkyl word belongs to a suffix; a bare parent hydride has none.
    if suffix.is_none() && ester.is_some() {
        return None;
    }
    if let Some((times, g)) = suffix {
        // The nitrogen prefixes go inside the suffix group: "C(N)=O" becomes "C(NC)=O".
        let g: String = if on_nitrogen.is_empty() {
            g.to_string()
        } else if g.contains("(N)") {
            g.replacen("(N)", &format!("(N{})", on_nitrogen.iter().map(|x| format!("({})", x)).collect::<String>()), 1)
        } else {
            return None;
        };
        // An ester's alkyl word goes in place of the mark in the suffix ("methyl
        // hydrazine-1-carboxylate").
        if g.contains('*') != ester.is_some() {
            return None;
        }
        let g = fill_ester(&g, ester)?;
        let g = g.as_str();
        let mut ls: Vec<usize> = ylocs.unwrap_or_default();
        if ls.is_empty() {
            // Without locants the suffix takes a free end of the chain, which on a chalcogen
            // chain is the only place there is ("methyldisulfanol").
            if free.len() < times {
                return None;
            }
            ls = free[free.len() - times..].iter().map(|&x| x + 1).collect();
        }
        if ls.len() != times {
            return None;
        }
        for l in ls {
            sk.branches.get_mut(l.checked_sub(1)?)?.push(g.to_string());
            // One place of the atom: a chain of one atom has two.
            if let Some(k) = free.iter().position(|&x| x == l - 1) {
                free.remove(k);
            }
            if n > 1 {
                free.retain(|&x| x != l - 1);
            }
        }
    }
    // Where the chain carries a hydron the places are not only its ends: an atom takes as many
    // groups as it has room for ("pentamethylhydrazinium").
    if !cations.is_empty() {
        let base = match el {
            "N" | "P" | "[As]" | "[Sb]" => 3,
            _ => 2,
        };
        free.clear();
        for i in 0..n {
            let chain: usize = (i.checked_sub(1).map(|k| sk.bonds[k]).unwrap_or(0) + sk.bonds.get(i).copied().unwrap_or(0)) as usize;
            let room = (base + usize::from(cations.contains(&i))).saturating_sub(chain + sk.branches[i].len() + usize::from(anions.contains(&i)));
            free.extend(std::iter::repeat(i).take(room));
        }
    }
    for p in place.iter().filter(|p| p.locs.is_empty()) {
        for _ in 0..p.count {
            if free.is_empty() {
                return None;
            }
            sk.branches[free.remove(0)].push(p.smiles.clone());
        }
    }
    // Every atom must still fit its own valence: a neutral chain atom holds one group inside
    // the chain and, on nitrogen, two altogether; a hydron on it adds one more.
    let base = match el {
        "N" | "P" | "[As]" | "[Sb]" => 3,
        _ => 2,
    };
    let val = |i: usize| (base + usize::from(cations.contains(&i))).saturating_sub(usize::from(anions.contains(&i)));
    for i in 0..n {
        let chain: usize = (i.checked_sub(1).map(|k| sk.bonds[k]).unwrap_or(0) + sk.bonds.get(i).copied().unwrap_or(0)) as usize;
        if chain + sk.branches[i].len() + usize::from(root == i && yl) > val(i) {
            return None;
        }
    }
    // The charge itself, with the hydrogens written out: a charged atom's own bonding number is
    // not to be guessed from the brackets.
    for (&i, sign) in cations.iter().map(|i| (i, '+')).chain(anions.iter().map(|i| (i, '-'))) {
        let plain = el.trim_start_matches('[').trim_end_matches(']');
        let chain: usize = (i.checked_sub(1).map(|k| sk.bonds[k]).unwrap_or(0) + sk.bonds.get(i).copied().unwrap_or(0)) as usize;
        let h = val(i).saturating_sub(chain + sk.branches[i].len() + usize::from(root == i && yl));
        let text = match h {
            0 => format!("[{plain}{sign}]"),
            1 => format!("[{plain}H{sign}]"),
            _ => format!("[{plain}H{h}{sign}]"),
        };
        sk.atoms[i] = Box::leak(text.into_boxed_str());
    }
    Some((sk, root))
}

/// A parsed parent: a chain, ring or benzene (`Skel`) or a named ring system (`GSkel`).
#[derive(Clone)]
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

/// The skeletal replacement ("a") prefixes at the end of a name's prefix part, read off one at a
/// time from the right: "1-amino-13-oxa-3,6,9-triaza" leaves "1-amino-" and says that 13 is an
/// oxygen and 3, 6 and 9 are nitrogens (P-15.4.3.1). A locant may carry the bonding number of the
/// atom ("11λ4-thia"), which the reader keeps with ASCII digits.
fn parse_replacement(prefix: &str) -> (&str, Vec<(usize, u8, Option<usize>)>) {
    let mut rest = prefix;
    let mut out: Vec<(usize, u8, Option<usize>)> = Vec::new();
    loop {
        let body = rest.strip_suffix('-').unwrap_or(rest);
        let Some((head, el)) = crate::rules::REPLACEMENT_PREFIXES
            .iter()
            .filter_map(|&(el, word)| body.strip_suffix(word).map(|h| (h, el)))
            // The longest prefix that fits, so "selena" is not read as "aza" would be.
            .max_by_key(|x| body.len() - x.0.len())
        else {
            break;
        };
        // The multiplier before it, which the locants must match in number.
        let (head, mult) = (2..=30)
            .rev()
            .find_map(|k| head.strip_suffix(MULT.get(k).copied().unwrap_or("")).filter(|_| k > 1).map(|h| (h, k)))
            .unwrap_or((head, 1));
        let Some(head) = head.strip_suffix('-') else { break };
        // The locants: digits, each with an optional λ mark, separated by commas.
        let start = head.rfind(|c: char| !(c.is_ascii_digit() || c == ',' || c == '\u{3bb}')).map_or(0, |k| k + c_len(head, k));
        let locs: Vec<&str> = head[start..].split(',').filter(|x| !x.is_empty()).collect();
        if locs.len() != mult {
            break;
        }
        let mut items = Vec::new();
        for l in &locs {
            let (num, lam) = match l.find('\u{3bb}') {
                Some(k) => (&l[..k], lambda_number(&l[k + '\u{3bb}'.len_utf8()..])),
                None => (&l[..], None),
            };
            match num.parse::<usize>() {
                Ok(v) if v > 0 => items.push((v, el, lam)),
                _ => return (prefix, Vec::new()),
            }
        }
        out.extend(items);
        rest = &head[..start];
    }
    (rest, out)
}

/// The byte length of the character at `k`.
fn c_len(s: &str, k: usize) -> usize {
    s[k..].chars().next().map_or(1, char::len_utf8)
}

/// The text a skeletal heteroatom takes in a skeleton the reader builds: the elements SMILES
/// fills the hydrogens of are written bare, the rest with the hydrogens counted out.
fn skeletal_atom(el: u8, h: usize, explicit: bool) -> Option<&'static str> {
    // An atom whose name gives it a bonding number of its own writes its hydrogens out, whatever
    // the element ("2,5,8-trioxa-11λ⁴-thiadodecane" is an S with two of them).
    if explicit {
        return Some(match (el, h) {
            (8, 0) => "[O]",
            (8, 1) => "[OH]",
            (8, 2) => "[OH2]",
            (16, 0) => "[S]",
            (16, 1) => "[SH]",
            (16, 2) => "[SH2]",
            (16, 3) => "[SH3]",
            (16, 4) => "[SH4]",
            (7, 0) => "[N]",
            (7, 1) => "[NH]",
            (7, 2) => "[NH2]",
            (7, 3) => "[NH3]",
            (15, 0) => "[P]",
            (15, 1) => "[PH]",
            (15, 2) => "[PH2]",
            (15, 3) => "[PH3]",
            (15, 4) => "[PH4]",
            (5, 0) => "[B]",
            (5, 1) => "[BH]",
            (5, 2) => "[BH2]",
            _ => return skeletal_atom(el, h, false),
        });
    }
    Some(match (el, h) {
        (8, _) => "O",
        (16, _) => "S",
        (7, _) => "N",
        (15, _) => "P",
        (5, _) => "B",
        (34, 0) => "[Se]",
        (34, 1) => "[SeH]",
        (34, 2) => "[SeH2]",
        (52, 0) => "[Te]",
        (52, 1) => "[TeH]",
        (52, 2) => "[TeH2]",
        (14, 0) => "[Si]",
        (14, 1) => "[SiH]",
        (14, 2) => "[SiH2]",
        (14, 3) => "[SiH3]",
        (32, 0) => "[Ge]",
        (32, 1) => "[GeH]",
        (32, 2) => "[GeH2]",
        (32, 3) => "[GeH3]",
        (50, 0) => "[Sn]",
        (50, 1) => "[SnH]",
        (50, 2) => "[SnH2]",
        (50, 3) => "[SnH3]",
        (82, 0) => "[Pb]",
        (82, 1) => "[PbH]",
        (82, 2) => "[PbH2]",
        (82, 3) => "[PbH3]",
        (33, 0) => "[As]",
        (33, 1) => "[AsH]",
        (33, 2) => "[AsH2]",
        (51, 0) => "[Sb]",
        (51, 1) => "[SbH]",
        (51, 2) => "[SbH2]",
        (83, 0) => "[Bi]",
        (83, 1) => "[BiH]",
        (83, 2) => "[BiH2]",
        _ => return None,
    })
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
        // A chain may be a skeletal replacement name, whose "a" prefixes stand last before the
        // stem ("1-amino-13-oxa-3,6,9-triazahenicosan-11-ol", P-15.4.3.1).
        let (prefix, repl) = if ring { (prefix, Vec::new()) } else { parse_replacement(prefix) };
        let Some(prefs) = parse_prefixes(prefix, depth) else { continue };
        if let Some(r) = build(k, ring, &t, &prefs, ester, &repl) {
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
            ("carbohydrazonohydrazide", Suf::Carbohydrazonohydrazide),
            ("hydrazonohydrazide", Suf::Hydrazonohydrazide),
            ("carboximidohydrazide", Suf::Carboximidohydrazide),
            ("imidohydrazide", Suf::Imidohydrazide),
            ("carbohydrazonamide", Suf::Carbohydrazonamide),
            ("hydrazonamide", Suf::Hydrazonamide),
            ("carboximidamide", Suf::Carboximidamide),
            ("imidamide", Suf::Imidamide),
            ("sulfonamide", Suf::Sulfonamide),
            ("sulfinamide", Suf::Sulfinamide),
            ("sulfonic acid", Suf::SulfonicAcid),
            ("sulfinic acid", Suf::SulfinicAcid),
            ("sulfonate", Suf::Sulfonate),
            ("thione", Suf::Thione),
            ("carboxylate", Suf::Carboxylate),
            ("oic acid", Suf::Acid),
            ("oate", Suf::Oate),
            ("aminium", Suf::Aminium),
            ("amine", Suf::Amine),
            ("imine", Suf::Imine),
            ("amide", Suf::Amide),
            ("nitrile", Suf::Nitrile),
            ("thiol", Suf::Thiol),
            ("selenol", Suf::Selenol),
            ("tellurol", Suf::Tellurol),
            ("one", Suf::One),
            ("ol", Suf::Ol),
            ("al", Suf::Al),
            ("oyl", Suf::Oyl),
            ("thioyl", Suf::Chalcoyl(16)),
            ("selenoyl", Suf::Chalcoyl(34)),
            ("telluroyl", Suf::Chalcoyl(52)),
            ("yl", Suf::Yl),
        ];
        for (w, k) in words {
            if c.rest() == *w {
                if matches!(k, Suf::Yl | Suf::Oyl | Suf::Chalcoyl(_)) != yl {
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
    // Primes may follow the number, a place of the parent being itself primed ("N⁴′").
    let mut len = len;
    while r[len..].starts_with('\'') {
        len += 1;
    }
    if len == 0 || !matches!(r[len..].chars().next(), Some(',') | Some('-')) {
        return (0, 0);
    }
    (v, len)
}

/// A locant on a nitrogen: "N", or "N1", "N4" (as read from "N¹", "N⁴").
fn on_n(l: &str) -> bool {
    // "N", "N′", "N′′" and so on, or "N¹" and its like where several groups need telling apart.
    // A primed locant as well, where a place of the parent is itself primed ("N⁴′" on a ring
    // assembly's second ring).
    l.strip_prefix('N').is_some_and(|r| {
        (!r.is_empty() && r.chars().all(|c| c == '\''))
            || r.chars().all(|c| c.is_ascii_digit())
            || (r.starts_with(|c: char| c.is_ascii_digit()) && r.chars().all(|c| c.is_ascii_digit() || c == '\''))
    })
}

/// The nitrogens of a hydrazide with their "N-" and "N′-" groups: "N(C)N=Cc1ccccc1".
/// A carboximidamide's imino nitrogen carries its own group, written "N′"
/// ("N′-ethyl-N-methylbenzenecarboximidamide", P-66.4.1.2.1.2). Returns that group's text and
/// the prefixes left for the amino nitrogen, which is "N".
fn imid_split(n_prefs: &[Pref]) -> Option<(String, Vec<Pref>)> {
    let mut imino = String::new();
    let mut rest: Vec<Pref> = Vec::new();
    let mut k = 0;
    for p in n_prefs {
        let times = if p.locs.len() == 1 {
            if p.locs[0] == "N'" { p.count } else { 0 }
        } else {
            p.locs.iter().filter(|l| l.as_str() == "N'").count()
        };
        for _ in 0..times {
            imino.push_str(&format!("({})", p.smiles));
            k += if p.smiles.starts_with('=') { 2 } else { 1 };
        }
        if times < p.count {
            let mut q = p.clone();
            q.locs.retain(|l| l != "N'");
            q.count = p.count - times;
            rest.push(q);
        }
    }
    (k <= 1).then_some((imino, rest))
}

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

/// The groups a name's N mark carries, as SMILES branches ("(C)(CC)"), or None if more of them
/// than the nitrogen has room for.
fn mark_groups(n_prefs: &[Pref], at: &str, cap: usize) -> Option<String> {
    let mut out = String::new();
    let mut k = 0;
    for p in n_prefs {
        let times = if p.locs.len() == 1 {
            if p.locs[0] == at { p.count } else { 0 }
        } else {
            p.locs.iter().filter(|l| *l == at).count()
        };
        for _ in 0..times {
            out.push_str(&format!("({})", p.smiles));
            k += if p.smiles.starts_with('=') { 2 } else { 1 };
        }
    }
    (k <= cap).then_some(out)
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
    ("arsono", "[As](=O)(O)O"),
    ("stibono", "[Sb](=O)(O)O"),
    ("borono", "B(O)O"),
    ("phosphinoyl", "[PH2]=O"),
    ("boranyl", "B"),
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
    ("oxamoyl", "C(=O)C(N)=O"),
    ("carbamothioyl", "C(N)=S"),
    ("carbamoselenoyl", "C(N)=[Se]"),
    ("carbamotelluroyl", "C(N)=[Te]"),
    ("carbamimidoyl", "C(N)=N"),
    ("carbamohydrazonoyl", "C(N)=NN"),
    ("hydrazinecarboximidoyl", "C(NN)=N"),
    ("hydrazinecarbohydrazonoyl", "C(NN)=NN"),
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
    ("s-aminosulfinimidoyl", "S(N)(=N)"),
    ("s-aminosulfonimidoyl", "S(N)(=N)(=O)"),
    ("hydrazinyl", "NN"),
    ("methoxy", "OC"),
    ("ethoxy", "OCC"),
    ("propoxy", "OCCC"),
    ("isopropoxy", "OC(C)C"),
    ("butoxy", "OCCCC"),
    ("tert-butoxy", "OC(C)(C)C"),
    ("phenoxy", "Oc1ccccc1"),
    ("anilino", "Nc1ccccc1"),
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
            // The imidoyl groups of the imidic acids and their hydrazones: "ethanimidoyl",
            // "ethanehydrazonoyl" (P-66.4.1.2.2).
            for (end, head) in [(format!("{}animidoyl", st), "C(=N)"), (format!("{}anehydrazonoyl", st), "C(=NN)")] {
                if !cyc && rr.starts_with(&end) && best.as_ref().is_none_or(|b| end.len() > b.0) {
                    best = Some((end.len(), format!("{}{}", head, "C".repeat(k - 1))));
                }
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
        // An acid group of an oxoacid cited as a prefix: "2-phosphorodichloridoylethyl",
        // "(phosphoramidochloridoyloxy)" (P-67.1.4.4).
        for (i, _) in r.match_indices("yl") {
            let w = &r[..i + 2];
            if best.as_ref().is_none_or(|b| w.len() > b.0) {
                if let Some(g) = read_oxoacyl(w) {
                    best = Some((w.len(), g));
                }
            }
        }
        let Some((len, smi)) = best else {
            // "benzamido", "propanamido": an acyl group on an amine nitrogen, named as the amide
            // it comes from (P-66.1.1.4.2.1). The acyl group's own name says the rest.
            for k in (1..=r.len()).rev() {
                if !r.is_char_boundary(k) || !r[..k].ends_with("amido") {
                    continue;
                }
                if let Some(g) = acyl_of_amido(&r[..k]).and_then(|a| acyl_group(&a, depth + 1).or_else(|| group_word(&a, depth + 1))) {
                    c.i += k;
                    return Some(format!("N{}", g));
                }
            }
            // "acetohydrazido", "ethanimidohydrazido": the same with hydrazine (P-66.3.2.3).
            for k in (1..=r.len()).rev() {
                if !r.is_char_boundary(k) || !r[..k].ends_with("hydrazido") {
                    continue;
                }
                if let Some(g) = acyl_of_hydrazido(&r[..k]).and_then(|a| acyl_group(&a, depth + 1).or_else(|| group_word(&a, depth + 1))) {
                    c.i += k;
                    return Some(format!("NN{}", g));
                }
            }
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
    // "phenylhydrazinyl", "(propan-2-ylidene)hydrazinylidene": with no locant of its own the
    // group sits on the far nitrogen (P-68.3.1.2.2).
    if c.eat("hydrazinylidene") {
        return Some(format!("=NN{}", base));
    }
    if c.eat("hydrazinyl") {
        return Some(format!("NN{}", base));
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
const ACYL_WORDS: [(&str, &str); 12] = [
    ("sulfonodihydrazonoyl", "S(=NN)(=NN)"),
    ("sulfonohydrazonoyl", "S(=O)(=NN)"),
    ("sulfinohydrazonoyl", "S(=NN)"),
    ("sulfonodiimidoyl", "S(=N)(=N)"),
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
        for (h, sym) in [("fluorosulfonimidoyl", "F"), ("chlorosulfonimidoyl", "Cl")] {
            if let Some(g) = rest.strip_suffix(h).filter(|g| !g.is_empty()) {
                if let Some(x) = substituent_whole(g, depth + 1) {
                    return Some(format!("S(=O)(=N{}){}", x, sym));
                }
            }
        }
        for (k, _) in rest.char_indices().skip(1) {
            let (g, acyl) = rest.split_at(k);
            // "N-methyl-2-methylpropane-1-sulfonimidoyl": a hyphen before the locant.
            let acyl = acyl.strip_prefix('-').filter(|a| a.starts_with(|c: char| c.is_ascii_digit())).unwrap_or(acyl);
            // A compound group on S: "N-propyl[(1E)-2-phenylethenyl]sulfonimidoyl".
            for (word, head) in [("sulfonimidoyl", "S(=O)"), ("sulfinimidoyl", "S")] {
                if let Some(r) = acyl.strip_suffix(word).filter(|r| r.starts_with(['(', '[']) && r.ends_with([')', ']'])) {
                    if let (Some(x), Some(r)) = (substituent_whole(g, depth + 1), substituent_whole(r, depth + 1)) {
                        return Some(format!("{head}(=N{x}){r}"));
                    }
                }
            }
            let (Some(x), Some(a)) = (substituent_whole(g, depth + 1), acyl_group(acyl, depth + 1)) else { continue };
            if let Some(t) = a.strip_prefix("S(=O)(=N)") {
                return Some(format!("S(=O)(=N{}){}", x, t));
            }
            if let Some(t) = a.strip_prefix("S(=N)") {
                return Some(format!("S(=N{}){}", x, t));
            }
        }
    }
    // A group with a λ mark: "(λ⁵-phosphanyl)", "(tetraphenyl-λ⁵-phosphanyl)", "(λ⁶-sulfanyl)".
    if w.contains('λ') && !w.ends_with("ylidene") {
        if let Some(g) = lambda_hydride(w, "yl", depth) {
            return Some(g);
        }
    }
    // "dimethyl(oxo)-λ6-sulfanylidene": a sulfoxonium ylide's =S(=O)R₂.
    for (end, sym, k, dbl) in [("-λ6-sulfanyl", "S", 5, false), ("-λ4-selanyl", "Se", 3, false), ("-λ4-tellanyl", "Te", 3, false), ("-λ6-tellanylidene", "Te", 4, true), ("-λ3-iodanyl", "I", 2, false)] {
        if let Some(head) = w.strip_suffix(end) {
            let (n, groups) = groups_on_atom(head, depth + 1)?;
            if n == k {
                return Some(format!("{}[{}]{}", if dbl { "=" } else { "" }, sym, groups));
            }
        }
    }
    if let Some(head) = w.strip_suffix("-λ4-sulfanylidene") {
        let (k, groups) = groups_on_atom(head, depth + 1)?;
        return (k == 2).then(|| format!("=S{}", groups));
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
    // An acid group of an oxoacid as a prefix (P-67.1.4.4): the acid of the same name with its
    // own OH taken off, the free valence on the centre ("phosphorodichloridoyl",
    // "phosphoramidochloridoyl", "phosphorodichloridothioyl").
    if let Some(g) = read_oxoacyl(w) {
        return Some(g);
    }
    // Several groups on one P: "diphenylphosphoryl", "diphenylphosphanyl".
    for (end, head_atom) in [("-λ5-phosphanylidene", "=P"), ("-λ5-phosphanyl", "P"), ("phosphorothioyl", "P(=S)"), ("phosphinothioyl", "P(=S)"), ("phosphinoyl", "P(=O)"), ("phosphoryl", "P(=O)"), ("phosphanyl", "P"), ("phosphino", "P")] {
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
    // An acyl group on an amine nitrogen, named as the amide it comes from with "-amide"
    // giving "-amido" (P-66.1.1.4.2.1): "benzamido", "2-phenylacetamido".
    if let Some(acyl) = acyl_of_amido(&w) {
        if let Some(g) = acyl_group(&acyl, depth + 1).or_else(|| group_word(&acyl, depth + 1)).or_else(|| substituent_whole(&acyl, depth + 1)) {
            return Some(format!("N{}", g));
        }
    }
    if let Some(acyl) = acyl_of_hydrazido(&w) {
        if let Some(g) = acyl_group(&acyl, depth + 1).or_else(|| group_word(&acyl, depth + 1)).or_else(|| substituent_whole(&acyl, depth + 1)) {
            return Some(format!("NN{}", g));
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
    for (tail, dbl) in [("carbamoyl", "=O"), ("carbamothioyl", "=S"), ("carbamoselenoyl", "=[Se]"), ("carbamotelluroyl", "=[Te]")] {
    if let Some(head) = w.strip_suffix(tail).filter(|h| !h.is_empty()) {
        // "methylcarbamoyl", "dimethylcarbamoyl", "(dimethylcarbamoselenoyl)".
        let mut c = Cur::new(head);
        let mut n = format!("C({})N", dbl);
        let mut ok = true;
        while !c.done() {
            let Some((count, g)) = substituent(&mut c, depth + 1) else { ok = false; break };
            for _ in 0..count {
                n.push('(');
                n.push_str(&g);
                n.push(')');
            }
        }
        if ok {
            return Some(n);
        }
    }
    }
    // The acyl group of a ring acid, and the imidoyl groups of its imidic acid and that acid's
    // hydrazone: "pyridine-3-carbonyl", "pyridine-2-carboximidoyl", "benzenecarbohydrazonoyl".
    for (tail, atom) in [("carbonyl", "C(=O)"), ("carbonothioyl", "C(=S)"), ("carbonoselenoyl", "C(=[Se])"), ("carbonotelluroyl", "C(=[Te])"), ("carbothioyl", "C(=S)"), ("carboselenoyl", "C(=[Se])"), ("carbotelluroyl", "C(=[Te])"), ("carboximidoyl", "C(=N)"), ("carbohydrazonoyl", "C(=NN)")] {
        let Some(head) = w.strip_suffix(tail) else { continue };
        if let Some(g) = group_word(head, depth + 1) {
            return Some(format!("{}{}", atom, g));
        }
        // "pyridine-3-carbonyl" (pyridin-3-yl), "cyclohexanecarbonyl", "benzenecarboximidoyl".
        if let Some((x, loc)) = head.strip_suffix('-').and_then(|h| h.rsplit_once('-')) {
            // "4-(trifluoromethyl)benzene-1-carboximidoyl" is a group on the phenyl ring.
            if let Some(pre) = x.strip_suffix("benzene").filter(|_| loc == "1") {
                if let Some(g) = group_word(&format!("{}phenyl", pre), depth + 1) {
                    return Some(format!("{}{}", atom, g));
                }
            }
            // "furan-2-carbonyl", "pyran" keep no final "e".
            if let Some(x) = x.strip_suffix('e').or_else(|| (x.ends_with("furan") || x.ends_with("pyran")).then_some(x)) {
                if let Some(g) = group_word(&format!("{}-{}-yl", x, loc), depth + 1) {
                    return Some(format!("{}{}", atom, g));
                }
            }
        }
        if let Some(pre) = head.strip_suffix("benzene") {
            if let Some(g) = group_word(&format!("{}phenyl", pre), depth + 1) {
                return Some(format!("{}{}", atom, g));
            }
        }
        if let Some(stem) = head.strip_prefix("cyclo").and_then(|x| x.strip_suffix("ane")) {
            if let Some(g) = group_word(&format!("cyclo{}yl", stem), depth + 1) {
                return Some(format!("{}{}", atom, g));
            }
        }
    }
    // Hydrazinyl groups: "2-phenylhydrazinyl", "1-methyl-2-phenylhydrazin-1-yl",
    // "2-((e)-benzylidene)hydrazinyl"; and as acyl, "2-benzoylhydrazine-1-carbonyl".
    for (tail, atom) in [("carbonyl", "C(=O)"), ("carbothioyl", "C(=S)"), ("carboselenoyl", "C(=[Se])"), ("carbotelluroyl", "C(=[Te])")] {
        if w == format!("hydrazine{}", tail) {
            return Some(format!("{}NN", atom));
        }
        if let Some(head) = w.strip_suffix(&format!("hydrazine-1-{}", tail)) {
            return Some(format!("{}{}", atom, group_word(&format!("{}hydrazinyl", head), depth + 1)?));
        }
    }
    // "dimethylhydrazinylidene", "methyl(phenyl)hydrazinylidene": with no locant of its own every
    // group sits on the far nitrogen (P-68.3.1.2.2).
    for (end, head_atom) in [("hydrazinylidene", "=NN"), ("hydrazinyl", "NN")] {
        let Some(head) = w.strip_suffix(end).filter(|h| !h.is_empty() && !h.starts_with("1-") && !h.contains("-1-")) else { continue };
        if let Some((k, groups)) = groups_on_atom(head, depth + 1) {
            if (1..=2).contains(&k) {
                return Some(format!("{}{}", head_atom, groups));
            }
        }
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
    // An onium centre as a prefix, which the betaines and the ylides carry:
    // "triphenylphosphaniumyl", "dimethylsulfaniumyl", "dimethyloxidaniumyl" (P-74.1.3,
    // P-74.2.1.1). The groups fill the centre's own bonding number but for the bond it makes
    // here, and the rest is hydrogen.
    for &(el, word, want) in ONIUM_PREFIXES {
        if let Some(head) = w.strip_suffix(word).filter(|h| !h.is_empty()) {
            let (k, groups) = groups_on_atom(head, depth + 1)?;
            if k + 1 > want as usize {
                return None;
            }
            let sym = crate::elements::symbol(el);
            let h = want as usize - 1 - k;
            let atom = match h {
                0 => format!("[{sym}+]"),
                1 => format!("[{sym}H+]"),
                _ => format!("[{sym}H{h}+]"),
            };
            return Some(format!("{atom}{groups}"));
        }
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
    // The amidrazone prefixes with their N marks: "N′-ethyl-N,N-dimethylcarbamimidoyl".
    for (k, word) in ["carbamimidoyl", "carbamohydrazonoyl", "hydrazinecarboximidoyl", "hydrazinecarbohydrazonoyl"].iter().enumerate() {
        let Some(head) = w.strip_suffix(word).filter(|h| !h.is_empty()) else { continue };
        let Some(prefs) = parse_prefixes(head, depth + 1) else { continue };
        if prefs.list.is_empty() || !prefs.list.iter().all(|p| p.locs.iter().all(|l| on_n(l))) {
            continue;
        }
        let n_prefs = prefs.list.clone();
        let g = match k {
            0 => format!("C(=N{})N{}", mark_groups(&n_prefs, "N'", 1)?, mark_groups(&n_prefs, "N", 2)?),
            1 => format!("C(=NN{})N{}", mark_groups(&n_prefs, "N'", 2)?, mark_groups(&n_prefs, "N", 2)?),
            2 => format!("C(=N{})N{}N{}", mark_groups(&n_prefs, "N''", 1)?, mark_groups(&n_prefs, "N", 1)?, mark_groups(&n_prefs, "N'", 2)?),
            _ => format!("C(=NN{})N{}N{}", mark_groups(&n_prefs, "N''", 2)?, mark_groups(&n_prefs, "N", 1)?, mark_groups(&n_prefs, "N'", 2)?),
        };
        return Some(g);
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
    // "N-methylanilino": a group on the nitrogen as well.
    if let Some(g) = w.strip_prefix("n-").and_then(|r| r.strip_suffix("anilino")).filter(|g| !g.is_empty()) {
        if let Some(x) = substituent_whole(g, depth + 1) {
            return Some(format!("N({})c%91ccccc%91", x));
        }
    }
    // "anilino", "2,6-dichloroanilino": the phenyl group, with what it carries, on NH.
    if let Some(head) = w.strip_suffix("anilino") {
        if let Some(g) = group_word(&format!("{head}phenyl"), depth + 1) {
            return Some(format!("N({})", g));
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
                "C(N)=N" => {
                    let (imino, rest) = imid_split(&n_prefs)?;
                    format!("C(=N{}){}", imino, n_group(&rest))
                }
                // The amidrazones, whose marks run over the nitrogens that can carry a group.
                "C(N)=NN" => format!("C(=NN{})N{}", mark_groups(&n_prefs, "N'", 2)?, mark_groups(&n_prefs, "N", 2)?),
                "C(NN)=N" => format!("C(=N{})N{}N{}", mark_groups(&n_prefs, "N''", 1)?, mark_groups(&n_prefs, "N", 1)?, mark_groups(&n_prefs, "N'", 2)?),
                "C(NN)=NN" => format!("C(=NN{})N{}N{}", mark_groups(&n_prefs, "N''", 2)?, mark_groups(&n_prefs, "N", 1)?, mark_groups(&n_prefs, "N'", 2)?),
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
                let at = (locs.len() > 1).then(|| l.to_string());
                let at = at.as_deref();
                let grp = match (*g, n_prefs.is_empty()) {
                    ("N+", true) => "[NH3+]".to_string(),
                    (_, true) => fill_ester(g, ester)?,
                    ("N", false) => n_group_first(&n_prefs, at, locs.iter().min() == Some(&l)),
                    ("N+", false) => charged_n(&n_group_at(&n_prefs, at)),
                    ("C(N)=O", false) => format!("C(=O){}", n_group_at(&n_prefs, at)),
                    ("C(=O)NN", false) if locs.len() == 1 => format!("C(=O){}", hyd_group(&n_prefs)?),
                    ("C(N)=S", false) => format!("C(=S){}", n_group_at(&n_prefs, at)),
                    ("C(N)=N", false) => {
                        let (imino, rest) = imid_split(&n_prefs)?;
                        format!("C(=N{}){}", imino, n_group_at(&rest, at))
                    }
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
            } else if !sk.ring || p.count > 1 {
                // A chain (or several groups on a ring): the first atoms with hydrogen left take
                // them, as when the Blue Book
                // leaves the locants out (P-14.3.4.5, P-14.3.4.6): "aminoacetic acid",
                // "difluoroacetic acid", "tetrachloroethene".
                let mut room: Vec<i32> = (0..n)
                    .map(|k| {
                        let a = sk.atoms[k].trim_start_matches('[');
                        let v = if a.starts_with("Si") || a.starts_with("Ge") || a.starts_with("Sn") || a.starts_with('C') || a.starts_with('c') {
                            4
                        } else if a.starts_with('N') || a.starts_with('n') || a.starts_with('P') || a.starts_with('B') {
                            3
                        } else if a.starts_with('O') || a.starts_with('o') || a.starts_with('S') || a.starts_with('s') {
                            2
                        } else {
                            4
                        };
                        // Ring bonds: the one before (the last closes the ring) and the one after.
                        let before = if k > 0 { Some(sk.bonds[k - 1]) } else if sk.ring { sk.bonds.last().copied() } else { None };
                        let after = if sk.ring || k + 1 < n { sk.bonds.get(k).copied() } else { None };
                        let chain: i32 = [before, after].iter().flatten().map(|&b| b.max(1) as i32).sum();
                        let branches: i32 = sk.branches[k].iter().map(|b| if b.starts_with('=') { 2 } else if b.starts_with('#') { 3 } else { 1 }).sum();
                        // The hydrogen of a formyl group is not substitutable (P-14.3.4.5); the
                        // suffix sits on the first atom ("acetaldehyde", "acetic acid").
                        let formyl = if k == 0 && sk.branches[k].iter().any(|b| b.starts_with("=O")) { 1 } else { 0 };
                        v - chain - branches - formyl
                    })
                    .collect();
                for _ in 0..p.count {
                    let k = (0..n).find(|&k| room[k] > 0)?;
                    room[k] -= 1;
                    locs.push(k + 1);
                }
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
fn n_group_at(n_prefs: &[Pref], at: Option<&str>) -> String {
    n_group_first(n_prefs, at, true)
}

/// As `n_group_at`; a plain "N-" group goes only on the `first` nitrogen of a diamine
/// ("N-benzylbenzene-1,2-diamine" is N¹-benzyl, not a benzyl on each N).
fn n_group_first(n_prefs: &[Pref], at: Option<&str>, first: bool) -> String {
    let mut a = String::from("N");
    let mine = |l: &String| (l == "N" && (at.is_none() || first)) || at.is_some_and(|k| *l == format!("N{}", k)) || (at.is_none() && on_n(l) && !l.contains('\''));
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
fn build(k: usize, ring: bool, t: &Tail, prefs: &Prefixes, ester: Option<&str>, repl: &[(usize, u8, Option<usize>)]) -> Option<(Skel, usize)> {
    if ring && k < 3 {
        return None;
    }
    let n = k;
    let mut sk = if ring { Skel::cyclo(n) } else { Skel::chain(n) };
    // Locants written before the parent apply to the suffix (or else the multiple bonds).
    let mut parent_locs = prefs.parent_locs.clone().filter(|l| !l.is_empty());
    let mut unsat = t.unsat.clone();
    let suffix_has_locs = t.suffix.as_ref().is_some_and(|s| !s.1.is_empty() || matches!(s.0, Suf::Yl | Suf::Oyl | Suf::Chalcoyl(_)));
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
        let terminal = matches!(suf, Suf::Al | Suf::Acid | Suf::Nitrile | Suf::Amide | Suf::Oate | Suf::Hydrazide | Suf::Thioamide | Suf::Imidamide | Suf::Hydrazonamide | Suf::Imidohydrazide | Suf::Hydrazonohydrazide);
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
            let lstr = l.to_string();
            match suf {
                Suf::Ol => b.push("O".into()),
                Suf::One | Suf::Al => b.push("=O".into()),
                Suf::Acid => {
                    b.push("=O".into());
                    b.push("O".into());
                }
                Suf::Amine => b.push(n_group_first(&n_prefs, (*m > 1).then_some(lstr.as_str()), ls.iter().min() == Some(&l))),
                Suf::Imine => b.push(format!("={}", n_group_at(&n_prefs, (*m > 1).then_some(lstr.as_str())))),
                Suf::Aminium => b.push(charged_n(&n_group_at(&n_prefs, (*m > 1).then_some(lstr.as_str())))),
                Suf::Nitrile => b.push("#N".into()),
                Suf::Amide => {
                    b.push("=O".into());
                    b.push(n_group_at(&n_prefs, (*m > 1).then_some(lstr.as_str())));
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
                Suf::Chalcoyl(el) => {
                    b.push(match el {
                        16 => "=S".into(),
                        34 => "=[Se]".to_string(),
                        _ => "=[Te]".to_string(),
                    });
                    root = l - 1;
                }
                Suf::CarboxylicAcid => b.push("C(=O)O".into()),
                Suf::Carbaldehyde => b.push("C=O".into()),
                Suf::Carbonitrile => b.push("C#N".into()),
                Suf::Carboxamide => b.push(format!("C(=O){}", n_group_at(&n_prefs, (*m > 1).then_some(lstr.as_str())))),
                Suf::Thione => b.push("=S".into()),
                Suf::Thioamide => {
                    b.push("=S".into());
                    b.push(n_group_at(&n_prefs, (*m > 1).then_some(lstr.as_str())));
                }
                Suf::Carbothioamide => b.push(format!("C(=S){}", n_group_at(&n_prefs, (*m > 1).then_some(lstr.as_str())))),
                Suf::Imidamide => {
                    let (imino, rest) = imid_split(&n_prefs)?;
                    b.push(format!("=N{}", imino));
                    b.push(n_group_at(&rest, (*m > 1).then_some(lstr.as_str())));
                }
                Suf::Carboximidamide => {
                    let (imino, rest) = imid_split(&n_prefs)?;
                    b.push(format!("C(=N{}){}", imino, n_group_at(&rest, (*m > 1).then_some(lstr.as_str()))));
                }
                // The amidrazones: the marks run over the nitrogens that can carry a group, the
                // amide or hydrazide nitrogen first (P-66.4.2.2.1).
                Suf::Hydrazonamide => {
                    b.push(format!("=NN{}", mark_groups(&n_prefs, "N'", 2)?));
                    b.push(format!("N{}", mark_groups(&n_prefs, "N", 2)?));
                }
                Suf::Carbohydrazonamide => {
                    b.push(format!("C(=NN{})N{}", mark_groups(&n_prefs, "N'", 2)?, mark_groups(&n_prefs, "N", 2)?));
                }
                Suf::Imidohydrazide => {
                    b.push(format!("=N{}", mark_groups(&n_prefs, "N''", 1)?));
                    b.push(format!("N{}N{}", mark_groups(&n_prefs, "N", 1)?, mark_groups(&n_prefs, "N'", 2)?));
                }
                Suf::Carboximidohydrazide => {
                    b.push(format!("C(=N{})N{}N{}", mark_groups(&n_prefs, "N''", 1)?, mark_groups(&n_prefs, "N", 1)?, mark_groups(&n_prefs, "N'", 2)?));
                }
                Suf::Hydrazonohydrazide => {
                    b.push(format!("=NN{}", mark_groups(&n_prefs, "N''", 2)?));
                    b.push(format!("N{}N{}", mark_groups(&n_prefs, "N", 1)?, mark_groups(&n_prefs, "N'", 2)?));
                }
                Suf::Carbohydrazonohydrazide => {
                    b.push(format!("C(=NN{})N{}N{}", mark_groups(&n_prefs, "N''", 2)?, mark_groups(&n_prefs, "N", 1)?, mark_groups(&n_prefs, "N'", 2)?));
                }
                Suf::Sulfonamide => b.push(format!("S(=O)(=O){}", n_group_at(&n_prefs, (*m > 1).then_some(lstr.as_str())))),
                Suf::Sulfinamide => b.push(format!("S(=O){}", n_group_at(&n_prefs, (*m > 1).then_some(lstr.as_str())))),
                Suf::SulfonicAcid => b.push("S(=O)(=O)O".into()),
                Suf::SulfinicAcid => b.push("S(=O)O".into()),
                Suf::Sulfonate => b.push(format!("S(=O)(=O)O{}", ester?)),
                // Several hydrazides in one name carry no marks of their own
                // ("butanedihydrazide"), so none of them may hold a group.
                Suf::Hydrazide => {
                    if *m > 1 && !n_prefs.is_empty() {
                        return None;
                    }
                    b.push("=O".into());
                    b.push(hyd_group(&n_prefs)?);
                }
                Suf::Carbohydrazide => {
                    if *m > 1 && !n_prefs.is_empty() {
                        return None;
                    }
                    b.push(format!("C(=O){}", hyd_group(&n_prefs)?));
                }
                Suf::Carboxylate => b.push(format!("C(=O)O{}", ester?)),
            }
        }
        if !n_prefs.is_empty() && !matches!(suf, Suf::Amine | Suf::Aminium | Suf::Imine | Suf::Amide | Suf::Carboxamide | Suf::Hydrazide | Suf::Carbohydrazide | Suf::Thioamide | Suf::Carbothioamide | Suf::Imidamide | Suf::Carboximidamide | Suf::Hydrazonamide | Suf::Carbohydrazonamide | Suf::Imidohydrazide | Suf::Carboximidohydrazide | Suf::Hydrazonohydrazide | Suf::Carbohydrazonohydrazide | Suf::Sulfonamide | Suf::Sulfinamide) {
            return None;
        }
        // With two amines every N-group says which nitrogen ("N¹,N⁴-dimethyl").
        let gem_pair = matches!(suf, Suf::Amine) && ls.len() == 2 && ls[0] == ls[1];
        if !n_prefs.is_empty() && ls.len() > 1 && !gem_pair {
            let numbered = n_prefs.iter().all(|p| p.locs.iter().all(|l| l.len() > 1 && ls.iter().any(|k| *l == format!("N{}", k))));
            if !numbered || !matches!(suf, Suf::Amine | Suf::Aminium | Suf::Imine | Suf::Amide | Suf::Carboxamide | Suf::Thioamide | Suf::Carbothioamide | Suf::Imidamide | Suf::Carboximidamide | Suf::Hydrazonamide | Suf::Carbohydrazonamide | Suf::Imidohydrazide | Suf::Carboximidohydrazide | Suf::Hydrazonohydrazide | Suf::Carbohydrazonohydrazide | Suf::Sulfonamide | Suf::Sulfinamide) {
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
    // The skeletal heteroatoms of a replacement name take the place of the carbon at their
    // locant, with the hydrogens their bonding number leaves them (P-15.4.3.1, P-15.4.3.2.5).
    for &(loc, el, lam) in repl {
        if loc > sk.len() || sk.atoms[loc - 1] != "C" {
            return None;
        }
        let bonds: usize = [loc.checked_sub(2), (loc < sk.len()).then_some(loc - 1)]
            .iter()
            .filter_map(|x| x.map(|b| sk.bonds[b] as usize))
            .sum::<usize>()
            + sk.branches[loc - 1].iter().map(|b| if b.starts_with('=') { 2 } else { 1 }).sum::<usize>()
            + usize::from(root == loc - 1 && t.suffix.as_ref().is_some_and(|s| matches!(s.0, Suf::Yl)));
        let std = *crate::elements::valences(el).first()?;
        let total = lam.unwrap_or(std as usize);
        if lam.is_some_and(|v| !crate::elements::valences(el).contains(&(v as i32))) {
            return None;
        }
        sk.atoms[loc - 1] = skeletal_atom(el, total.checked_sub(bonds)?, lam.is_some())?;
    }
    Some((sk, root))
}

// ===========================================================================
// Writing names
// ===========================================================================

// ---------------------------------------------------------------------------
// Reading names of named ring systems ("pyridin-3-yl", "4,5-dihydrothiazole-4-carboxylic acid",
// "imidazo[1,2-a]pyrazin-3(7H)-one")

/// A named ring system being built: atoms, ring bonds with orders, groups on each atom.
#[derive(Clone)]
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
            // A ring P⁺ or As⁺ with the hydrogens that fill four bonds.
            if t == "P+" || t == "As+" {
                let bonds: i32 = s.bonds.iter().filter(|b| b.0 == u || b.1 == u).map(|b| b.2 as i32).sum();
                let branches: i32 = s.branches[u].iter().map(|br| if br.starts_with('=') { 2 } else if br.starts_with('#') { 3 } else { 1 }).sum();
                let sym = &t[..t.len() - 1];
                t = match 4 - bonds - branches {
                    1 => format!("[{sym}H+]"),
                    2 => format!("[{sym}H2+]"),
                    _ => format!("[{sym}+]"),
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
const RING_WORDS: &[&str] = &["carboxylic acid", "carbaldehyde", "carbonitrile", "carbohydrazide", "carbothioamide", "carbohydrazonohydrazide", "carboximidohydrazide", "carbohydrazonamide", "carboximidamide", "sulfonamide", "sulfinamide", "sulfonic acid", "sulfinic acid", "thione", "sulfonate", "sulfinate", "carboxamide", "carboxylate", "aminium", "amine", "imine", "thiol", "selenol", "tellurol", "one", "ol", "yl", "ium", "uide"];

/// Locants that may carry a letter ("3a", "8a").
fn ring_locants(s: &str) -> Option<Vec<String>> {
    let mut out = Vec::new();
    for part in s.split(',') {
        let digits: String = part.chars().take_while(|c| c.is_ascii_digit()).collect();
        let rest = part[digits.len()..].replace('\'', "");
        let rest = rest.trim_end_matches(['¹', '²', '³']);
        if digits.is_empty() || rest.chars().count() > 1 || !rest.chars().all(|c| ('a'..='d').contains(&c)) {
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
    // The polycyclic carbocycles whose names the book retains: "perylene", "coronene".
    for r in crate::fusedn::read(s).into_iter().rev() {
        if let Some(r) = template_parse(r.template, r.full, &s[..r.start], &s[r.end..], yl, ester, depth, &[]) {
            return Some(r);
        }
    }
    // Bridged fused systems: "1,4-epoxynaphthalene", "9,10-ethanoanthracene".
    for r in crate::bridgefuse::read(s).into_iter().rev() {
        if let Some(r) = template_parse(r.template, r.full, &s[..r.start], &s[r.end..], yl, ester, depth, &[]) {
            return Some(r);
        }
    }
    // Ring assemblies: "(1,1'-biphenyl)-4,4'-diamine", "2,2'-bipyridine".
    for r in crate::assembly::read(s).into_iter().rev() {
        if let Some(r) = template_parse(r.template, r.full, &s[..r.start], &s[r.end..], yl, ester, depth, &[]) {
            return Some(r);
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
    let at = |label: &str| {
        let label = crate::hetero::former_locant(t.name, label).unwrap_or(label);
        t.atoms.iter().position(|a| a.1 == label || a.1.replace('′', "'").replace('″', "''").replace('‴', "'''") == label)
    };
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
    if !n_prefs.is_empty()
        && !suffix.as_ref().is_some_and(|s| {
            matches!(
                s.0,
                "amine"
                    | "imine"
                    | "aminium"
                    | "carboxamide"
                    | "carbohydrazide"
                    | "carbothioamide"
                    | "carboximidamide"
                    | "carbohydrazonamide"
                    | "carboximidohydrazide"
                    | "carbohydrazonohydrazide"
                    | "sulfonamide"
                    | "sulfinamide"
            ) && (s.1.len() == 1 || s.0 != "carbohydrazide")
        })
    {
        return None;
    }
    let prefs = Prefixes { list: c_list, parent_locs: all_prefs.parent_locs };
    // Build the ring with its groups.
    let mut sk = GSkel { atoms: t.atoms.iter().map(|a| if a.0 == crate::bridged::BORANUIDA { "[B-]".to_string() } else { crate::elements::symbol(a.0).to_string() }).collect(), bonds: t.bonds.iter().map(|&(a, b)| (a as usize, b as usize, 1)).collect(), branches: vec![Vec::new(); n] };
    let mut root = 0;
    // Ring atoms that have taken a hydride ion, whose hydrogens are counted once the groups and
    // the double bonds are in place.
    let mut uide_sites: Vec<usize> = Vec::new();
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
    // The λ atoms of the name being read: an atom whose bonding number is higher than its
    // element's standard one can carry a ring double bond, so it joins the atoms the mancude
    // ring pairs up unless the name says it is saturated (P-22.2.7.1). Its hydrogens are set
    // once the ring bonds and the groups are in place.
    let lam: Vec<(usize, i32)> = LAMBDA_READ.with(|m| {
        m.borrow()
            .iter()
            .filter(|(l, _)| !l.is_empty())
            .filter_map(|(l, v)| at(l).map(|k| (k, *v)))
            .collect()
    });
    let mut lam_free: Vec<usize> = Vec::new();
    for &(k, v) in &lam {
        let tdeg = t.bonds.iter().filter(|b| b.0 as usize == k || b.1 as usize == k).count() as i32;
        if v > tdeg && !indicated.contains(&k) && !hydro.contains(&k) && !added.contains(&k) {
            sat[k] = false;
            lam_free.push(k);
        }
    }
    // A retained saturated name ("chromane") fixes these positions as saturated.
    for l in presat {
        sat[at(l)?] = true;
    }
    lam_free.retain(|&k| !sat[k]);
    for &k in &cations {
        sk.atoms[k] = "N+".into();
    }
    if let Some((w, locs)) = &suffix {
        for &k in locs {
            // With two or more amines or amides, "N²-…" goes on the one at position 2.
            // The place's own locant, a prime written as the plain mark the reader sees
            // ("N⁴′-methyl[1,1′-biphenyl]-4,4′-diamine").
            let num: Option<String> = if many {
                let l = t.atoms[k].1;
                l.chars().all(|c| c.is_ascii_digit() || c == '′').then(|| l.replace('′', "'"))
            } else {
                None
            };
            if many && !n_prefs.is_empty() && num.is_none() {
                return None;
            }
            let n_group = |p: &[Pref]| n_group_at(p, num.as_deref());
            let g = match *w {
                "carboxylic acid" => "C(=O)O".to_string(),
                "carbaldehyde" => "C=O".to_string(),
                "carbonitrile" => "C#N".to_string(),
                "carboxamide" => format!("C(=O){}", n_group(&n_prefs)),
                "carbohydrazide" => format!("C(=O){}", hyd_group(&n_prefs)?),
                "carbothioamide" => format!("C(=S){}", n_group(&n_prefs)),
                "carboximidamide" => {
                    let (imino, rest) = imid_split(&n_prefs)?;
                    format!("C(=N{}){}", imino, n_group(&rest))
                }
                "carbohydrazonamide" => format!("C(=NN{})N{}", mark_groups(&n_prefs, "N'", 2)?, mark_groups(&n_prefs, "N", 2)?),
                "carboximidohydrazide" => format!("C(=N{})N{}N{}", mark_groups(&n_prefs, "N''", 1)?, mark_groups(&n_prefs, "N", 1)?, mark_groups(&n_prefs, "N'", 2)?),
                "carbohydrazonohydrazide" => format!("C(=NN{})N{}N{}", mark_groups(&n_prefs, "N''", 2)?, mark_groups(&n_prefs, "N", 1)?, mark_groups(&n_prefs, "N'", 2)?),
                "sulfonamide" => format!("S(=O)(=O){}", n_group(&n_prefs)),
                "sulfinamide" => format!("S(=O){}", n_group(&n_prefs)),
                "sulfonic acid" => "S(=O)(=O)O".to_string(),
                "sulfonate" => format!("S(=O)(=O)O{}", ester?),
                "sulfinic acid" => "S(=O)O".to_string(),
                "sulfinate" => format!("S(=O)O{}", ester?),
                "thione" => {
                    sat[k] = true;
                    "=S".to_string()
                }
                "carboxylate" => format!("C(=O)O{}", ester?),
                "amine" => n_group(&n_prefs),
                "imine" => {
                    sat[k] = true;
                    format!("={}", n_group(&n_prefs))
                }
                "aminium" => charged_n(&n_group(&n_prefs)),
                "thiol" => "S".to_string(),
                "selenol" => "[SeH]".to_string(),
                "tellurol" => "[TeH]".to_string(),
                "ol" => "O".to_string(),
                "one" => {
                    sat[k] = true;
                    "=O".to_string()
                }
                // A ring atom that has taken a hydride ion: "1,1-dimethylborinan-1-uide",
                // "…-3-ium-2-uide" (P-72.3).
                "uide" => {
                    let (_, std) = uide_word(t.atoms[k].0)?;
                    sk.atoms[k] = format!("[{}-]", crate::elements::symbol(t.atoms[k].0));
                    let _ = std;
                    uide_sites.push(k);
                    continue;
                }
                // A ring cation: the N carries the charge ("pyridin-1-ium").
                "ium" if matches!(t.atoms[k].0, 8 | 16 | 34 | 52) => {
                    // S⁺ with no group on it carries a ring double bond ("phenothiazin-5-ium").
                    let subbed = top_level_locants(pre).iter().any(|l| l == t.atoms[k].1);
                    let dbl = !t.saturated && !hydro.contains(&k) && !subbed;
                    // With neither a group nor a double bond, the centre carries the hydrogen
                    // the name leaves out ("1,4-dioxane-1,4-diium" is the diprotonated ring).
                    let h = if dbl || subbed { "" } else { "H" };
                    sk.atoms[k] = match t.atoms[k].0 {
                        16 => format!("[S{}+]", h),
                        8 => format!("[O{}+]", h),
                        52 => format!("[Te{}+]", h),
                        _ => format!("[Se{}+]", h),
                    };
                    if dbl {
                        sat[k] = false;
                    }
                    continue;
                }
                // A ring P⁺ or As⁺ with four single bonds: "1-butyl-1-methylphospholan-1-ium".
                "ium" if matches!(t.atoms[k].0, 15 | 33) => {
                    sk.atoms[k] = if t.atoms[k].0 == 15 { "P+".into() } else { "As+".into() };
                    sat[k] = true;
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
    if (w.contains("carboxylate") || w == "sulfonate" || w == "sulfinate") != ester.is_some() {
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
            // Not enough of those: every substitutable position fully substituted (P-14.3.4.5),
            // several groups on one atom where it has room: "octamethyl-1,3,5,7,2,4,6,8-
            // tetroxatetrasilocane".
            if locs.len() != p.count {
                let mut room: Vec<i32> = (0..n)
                    .map(|k| {
                        let v = match t.atoms[k].0 {
                            6 | 14 | 32 | 50 | 82 => 4,
                            5 | 7 | 15 | 33 => 3,
                            _ => 0,
                        };
                        let tdeg = t.bonds.iter().filter(|b| b.0 as usize == k || b.1 as usize == k).count() as i32;
                        let branches: i32 = sk.branches[k].iter().map(|b| if b.starts_with('=') { 2 } else { 1 }).sum();
                        // An atom still to take a ring double bond has one valence less.
                        v - tdeg - branches - if sat[k] { 0 } else { 1 }
                    })
                    .collect();
                locs.clear();
                for _ in 0..p.count {
                    let Some(k) = (0..n).find(|&k| room[k] > 0) else { break };
                    room[k] -= 1;
                    locs.push(k);
                }
            }
        }
        if locs.len() != p.count {
            return None;
        }
        for k in locs {
            if p.smiles.starts_with('=') {
                sat[k] = true;
            }
            sk.branches[k].push(p.smiles.clone());
        }
    }
    // Whether a λ atom carrying a doubly bonded oxygen still takes a ring double bond, which
    // the oxygen's "oxo" prefix or "one" suffix has just marked the position saturated for:
    // its bonding number says, once the ring bonds and the groups have taken their share
    // ("1λ⁶,2-benzothiazin-1-one" keeps its ring S=N, "1H-1λ⁴-thiophen-1-one" cannot).
    for &k in &lam_free {
        let v = lam.iter().find(|x| x.0 == k).map_or(0, |x| x.1);
        let tdeg = t.bonds.iter().filter(|b| b.0 as usize == k || b.1 as usize == k).count() as i32;
        let branches: i32 = sk.branches[k].iter().map(|b| if b.starts_with('=') { 2 } else { 1 }).sum();
        // A free valence at the atom is a bond of its own ("2-oxo-1,3,2λ⁵-dioxaphosphinan-2-yl").
        let free = i32::from(yl && root == k);
        sat[k] = v < tdeg + 1 + branches + free;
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
        let pairs = best_pairing(&free, &sk.bonds, t)?;
        for (a, b) in pairs {
            for bd in sk.bonds.iter_mut() {
                if (bd.0 == a && bd.1 == b) || (bd.0 == b && bd.1 == a) {
                    bd.2 = 2;
                }
            }
        }
    }
    // A ring atom that took a hydride ion holds one bond more than its element's standard
    // number; what the ring and the groups leave is hydrogen ("borinan-1-uide" is [BH2-]).
    for &k in &uide_sites {
        let (_, std) = uide_word(t.atoms[k].0)?;
        let ring: usize = sk.bonds.iter().filter(|b| b.0 == k || b.1 == k).map(|b| b.2 as usize).sum();
        let h = (std as usize + 1).saturating_sub(ring + sk.branches[k].len());
        let sym = crate::elements::symbol(t.atoms[k].0);
        sk.atoms[k] = match h {
            0 => format!("[{sym}-]"),
            1 => format!("[{sym}H-]"),
            _ => format!("[{sym}H{h}-]"),
        };
    }
    // A λ atom's own hydrogens: what its bonding number leaves once the ring bonds and the
    // groups have taken their share ("1λ⁴,3-dithiole" has none, "1H-1λ⁴-thiophene" has two).
    for &(k, v) in &lam {
        let ring: i32 = sk.bonds.iter().filter(|b| b.0 == k || b.1 == k).map(|b| b.2 as i32).sum();
        let branches: i32 = sk.branches[k].iter().map(|b| if b.starts_with('=') { 2 } else { 1 }).sum();
        let h = v - ring - branches - i32::from(yl && root == k);
        if !(0..=8).contains(&h) || !crate::elements::valences(t.atoms[k].0).contains(&v) {
            return None;
        }
        let sym = crate::elements::symbol(t.atoms[k].0);
        sk.atoms[k] = match h {
            0 => format!("[{sym}]"),
            1 => format!("[{sym}H]"),
            _ => format!("[{sym}H{h}]"),
        };
    }
    // A ring B⁻ ("boranuida") with fewer than four bonds carries H: [BH-].
    for k in 0..n {
        if sk.atoms[k] == "[B-]" {
            let ring: usize = sk.bonds.iter().filter(|b| b.0 == k || b.1 == k).map(|b| b.2 as usize).sum();
            let h = 4usize.saturating_sub(ring + sk.branches[k].len());
            if h > 0 {
                sk.atoms[k] = format!("[B{}-]", if h == 1 { "H".to_string() } else { format!("H{h}") });
            }
        }
    }
    Some((sk, root))
}

/// Every ring of up to eight atoms with no chord of its own, each as its atoms. The smallest set
/// of rings will not do here: in a bridged fused system it holds the small rings the bridge makes
/// and leaves out the benzene rings the double bonds have to fill.
fn small_rings(adj: &[Vec<usize>]) -> Vec<Vec<usize>> {
    let n = adj.len();
    let mut out: Vec<Vec<usize>> = Vec::new();
    for start in 0..n {
        let mut stack = vec![vec![start]];
        while let Some(path) = stack.pop() {
            let last = *path.last().unwrap();
            for &nb in &adj[last] {
                if nb == start && path.len() >= 3 {
                    let mut set = path.clone();
                    set.sort_unstable();
                    // A ring with a chord is two smaller rings: leave it out.
                    let chord = set.iter().any(|&a| adj[a].iter().filter(|&&b| set.contains(&b)).count() > 2);
                    if !chord && !out.contains(&set) {
                        out.push(set);
                    }
                } else if nb > start && !path.contains(&nb) && path.len() < 8 {
                    let mut p = path.clone();
                    p.push(nb);
                    stack.push(p);
                }
            }
        }
    }
    out
}

/// The double bonds of a mancude system, where there is more than one way to place them: the
/// book's criteria decide (P-31.1.4.2) — the fewest compound locants first, a double bond whose
/// two locants are not consecutive needing one, and then the lowest locants. So
/// "1,4-epoxy-5,8-methanonaphthalene" has its double bonds at 1,2 and 3,4 and not at 1(8a).
fn best_pairing(free: &[usize], bonds: &[(usize, usize, u8)], t: &Template) -> Option<Vec<(usize, usize)>> {
    let n = t.atoms.len();
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by_key(|&k| locant_key(t.atoms[k].1));
    let mut rank = vec![0usize; n];
    for (i, &k) in order.iter().enumerate() {
        rank[k] = i;
    }
    // The rings of the system, so that each one can be asked for a full set of double bonds of
    // its own: the book draws every ring of a mancude system that can be a benzene as one.
    let mut adj = vec![Vec::new(); n];
    for &(a, b) in t.bonds {
        adj[a as usize].push(b as usize);
        adj[b as usize].push(a as usize);
    }
    let rings = small_rings(&adj);
    let key = |pairs: &[(usize, usize)]| {
        let mut compound = 0;
        let mut lows: Vec<usize> = Vec::with_capacity(pairs.len());
        for &(a, b) in pairs {
            let (x, y) = (rank[a].min(rank[b]), rank[a].max(rank[b]));
            if y - x != 1 {
                compound += 1;
            }
            lows.push(x);
        }
        lows.sort_unstable();
        // How many rings have every one of their own atoms in a double bond of their own — the
        // book draws as many rings as benzenes as it can — and then how many double bonds lie
        // inside a ring at all, one on a fusion bond counting for both of its rings, which is
        // what puts the double bonds of oxanthrene and naphthalene on their fusion bonds.
        let whole = rings
            .iter()
            .filter(|r| r.iter().all(|&a| pairs.iter().any(|&(x, y)| (x == a && r.contains(&y)) || (y == a && r.contains(&x)))))
            .count();
        let inside: usize = rings
            .iter()
            .map(|r| pairs.iter().filter(|&&(x, y)| r.contains(&x) && r.contains(&y)).count())
            .sum();
        let mut k = vec![rings.len() - whole, pairs.len() * rings.len() - inside, compound];
        k.extend(lows);
        k
    };
    struct Walk<'a> {
        free: &'a [usize],
        bonds: &'a [(usize, usize, u8)],
        budget: usize,
        best: Option<(Vec<usize>, Vec<(usize, usize)>)>,
    }
    fn walk(w: &mut Walk, used: &mut Vec<bool>, out: &mut Vec<(usize, usize)>, key: &dyn Fn(&[(usize, usize)]) -> Vec<usize>) {
        if w.budget == 0 {
            return;
        }
        w.budget -= 1;
        let Some(&a) = w.free.iter().find(|&&a| !used[a]) else {
            let k = key(out);
            if w.best.as_ref().is_none_or(|(b, _)| k < *b) {
                w.best = Some((k, out.clone()));
            }
            return;
        };
        used[a] = true;
        for &(x, y, _) in w.bonds {
            let other = if x == a { y } else if y == a { x } else { continue };
            if w.free.contains(&other) && !used[other] {
                used[other] = true;
                out.push((a, other));
                walk(w, used, out, key);
                out.pop();
                used[other] = false;
            }
        }
        used[a] = false;
    }
    let mut w = Walk { free, bonds, budget: 60_000, best: None };
    walk(&mut w, &mut vec![false; n], &mut Vec::new(), &key);
    if let Some((_, pairs)) = w.best {
        return Some(pairs);
    }
    // Too many ways to try them all: the first pairing found will do.
    let mut pairs = Vec::new();
    pair_up(free, bonds, &mut vec![false; n], &mut pairs).then_some(pairs)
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
    /// C=N: "-imine", "N-hydroxy…-imine" for an oxime (P-66.4.1, P-68.3.1.1.2). Imines come
    /// last in the seniority order of P-41.
    Imine,
    Amine,
    /// R–O–OH: "-peroxol" (P-63.4), below the hydroxy compounds in P-41.
    Peroxol,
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
    /// R–C(=O)–S–R′: "S-R′ …thioate", "S-R′ …carbothioate" (P-65.6.3.3).
    ThioEster,
    Ester,
    /// R–S(=O)–OH: "-sulfinic acid", below sulfonic acids (P-41).
    SulfinicAcid,
    /// R–S(=O)₂–OH: "-sulfonic acid" (on the atom `c` carrying the S).
    SulfonicAcid,
    /// R–C(=NH)–SH: "-imidothioic acid", "-carboximidothioic acid" (P-65.1.3.1).
    ImidoThioic,
    /// R–C(=NH)–OH: "-imidic acid", "-carboximidic acid" (P-65.1.3.1). The nitrogen may carry
    /// a group, which the name cites with an N-locant ("N-hydroxyethanimidic acid").
    Imidic,
    /// R–C(=N–NH₂)–OH: "-hydrazonic acid", "-carbohydrazonic acid" (P-65.1.3.2.2).
    Hydrazonic,
    /// R–C(=O)–O–OH: "-peroxoic acid", "-carboperoxoic acid" (P-65.1.6).
    Peroxoic,
    /// R–C(=S)–SH: "-dithioic acid", "-carbodithioic acid" (P-65.1.5.1).
    Dithioic,
    /// R–C(=S)–OH: "-thioic O-acid"; the O keeps the hydrogen.
    ThioicO,
    /// R–C(=O)–SH: "-thioic S-acid"; the S keeps the hydrogen.
    ThioicS,
    Acid,
    /// R–N⁺H: "-aminium", a cation, above acids (P-41); after anions.
    Aminium,
    /// C–O⁻: "-olate", above acids as anions are (P-41).
    Olate,
}

/// Whether an acid group has lost its hydron, so that the suffix names it "-ate" and not
/// "-ic acid": the charge sits on the group's own oxygen.
fn acid_anion(m: &Mol, g: &Group) -> bool {
    match g.kind {
        Fg::Acid => m.chg[g.atoms[1]] < 0,
        Fg::SulfonicAcid => m.chg[g.atoms[3]] < 0,
        Fg::SulfinicAcid => m.chg[g.atoms[2]] < 0,
        Fg::Olate => true,
        _ => false,
    }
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
    /// Hydrogens on each atom, the drawing's own count where it states one.
    h: Vec<i32>,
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
        // A ring assembly: two identical ring systems joined by a single bond make one parent
        // hydride, each component numbered its own way and one of them primed (P-28.2.1). The
        // junction has to be the only one each component has, three and more rings in a row
        // being named another way.
        let mut live: Vec<Vec<usize>> = groups.into_iter().filter(|g| !g.is_empty()).collect();
        let links_of = |g: &[usize], h: &[usize]| -> Vec<(usize, usize)> {
            let mut out = Vec::new();
            for &x in g {
                for y in &adj[x] {
                    if y.1 == 1 && h.contains(&y.0) && !aro.contains(&(x.min(y.0), x.max(y.0))) && !rings.iter().any(|r| r.contains(&x) && r.contains(&y.0)) {
                        out.push((x, y.0));
                    }
                }
            }
            out
        };
        // Only a junction to a ring system that could be the same one counts: a benzene ring
        // joined to a pyridine and to another benzene is still half of a biphenyl.
        let alike = |g: &[usize], h: &[usize]| -> bool {
            let key = |x: &[usize]| {
                let mut v: Vec<u8> = x.iter().map(|&i| el[i]).collect();
                v.sort();
                v
            };
            g.len() == h.len() && key(g) == key(h)
        };
        let junctions = |k: usize, live: &[Vec<usize>]| -> usize {
            (0..live.len()).filter(|&m| m != k && alike(&live[k], &live[m]) && !links_of(&live[k], &live[m]).is_empty()).count()
        };
        let mut found: Vec<(Vec<usize>, &'static Template, Vec<Vec<usize>>)> = Vec::new();
        let mut taken: Vec<bool> = vec![false; live.len()];
        for i in 0..live.len() {
            for j in i + 1..live.len() {
                if taken[i] || taken[j] || junctions(i, &live) != 1 || junctions(j, &live) != 1 {
                    continue;
                }
                let [(ja, jb)] = links_of(&live[i], &live[j])[..] else { continue };
                if let Some((tpl, maps)) = crate::assembly::name_system(d, &live[i], &live[j], ja, jb) {
                    let atoms: Vec<usize> = live[i].iter().chain(live[j].iter()).copied().collect();
                    found.push((atoms, tpl, maps));
                    taken[i] = true;
                    taken[j] = true;
                }
            }
        }
        let mut groups: Vec<(Vec<usize>, Option<(&'static Template, Vec<Vec<usize>>)>)> = Vec::new();
        for (k, g) in live.drain(..).enumerate() {
            if !taken[k] {
                groups.push((g, None));
            }
        }
        for (atoms, tpl, maps) in found {
            groups.push((atoms, Some((tpl, maps))));
        }
        let mut systems = Vec::new();
        let mut sys_of = vec![None; n];
        for (atoms, ready) in groups.into_iter() {
            if let Some((tpl, maps)) = ready {
                let si = systems.len();
                for &a in &atoms {
                    sys_of[a] = Some(si);
                }
                systems.push(Sys { atoms, kind: SysKind::Tpl { tpl, maps } });
                continue;
            }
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
                // B⁻ in a von Baeyer system: the preferred name puts the charge in a "uide"
                // suffix and the boron in a plain "bora" prefix ("1-borabicyclo[3.2.0]heptan-1-uide",
                // not "1-boranuidabicyclo[3.2.0]heptane"); the older prefix is still read (P-72.4).
                let bridged_el = |i: usize| el[i];
                // Heteromonocycles with no retained name: "oxocane", "oxacyclododecane".
                let mono = || crate::spirofused::monocycle(&atoms, &|i| el[i], &ring_nbs, &order);
                // Polycyclic carbocycles whose names the book retains: "perylene", "coronene".
                let retained = || crate::fusedn::retained_system(&atoms, &|i| el[i], &ring_nbs);
                // A ring triple bond can be written in a von Baeyer name and in no fusion name:
                // a mancude system has none, and hydro prefixes cannot put one back.
                let ring_triple = atoms
                    .iter()
                    .any(|&a| ring_nbs(a).iter().any(|&b| adj[a].iter().any(|x| x.0 == b && x.1 == 3)));
                // Two rings sharing a bond, with no retained name: "pyrazolo[1,5-a]pyrimidine".
                let fused = || (!ring_triple).then(|| crate::fused::name_system(&atoms, &|i| el[i], &ring_nbs)).flatten();
                // A fused ring system with a bridge across it: "1,4-epoxynaphthalene".
                let sat_at = |a: usize| ring_nbs(a).iter().all(|&b| adj[a].iter().any(|x| x.0 == b && x.1 == 1) && !aro.contains(&(a.min(b), a.max(b))));
                let bridge_fused = || (!ring_triple).then(|| crate::bridgefuse::name_system(&atoms, &|i| el[i], &ring_nbs, &sat_at, &order)).flatten();
                // The λ⁶ sulfoximine ring only with its S=N drawn: otherwise a 1,2-benzothiazine
                // is named as usual ("2H-1,2-benzothiazine").
                let sulfoximine_ok = |ti: usize, maps: &Vec<Vec<usize>>| {
                    hetero::TEMPLATES[ti].name != "1λ⁶,2-benzothiazine"
                        || maps.first().is_some_and(|mp| adj[mp[0]].iter().any(|x| x.0 == mp[1] && x.1 == 2))
                };
                let (tpl, maps) = match hetero::match_system(&atoms, &|i| el[i], &ring_nbs, saturated).filter(|(ti, maps)| sulfoximine_ok(*ti, maps)) {
                    Some((ti, maps)) => (&hetero::TEMPLATES[ti], maps),
                    // Bridged, caged and spiro systems: a von Baeyer or spiro name.
                    None if !any_aro => mono().or_else(retained).or_else(fused).or_else(bridge_fused).or_else(|| crate::bridged::name_system(&atoms, &bridged_el, &ring_nbs)).or_else(spiro_fused)?,
                    // A benzene ring fused to a three- or four-membered ring: fusion names
                    // need two rings of five or more members (IUPAC P-52.2.4.1), so the name is
                    // a von Baeyer one with double bonds: "bicyclo[4.2.0]octa-1,3,5-triene".
                    None if rings.iter().filter(|r| r.iter().all(|a| set.contains(a)) && r.len() >= 5).count() <= 1
                        && rings.iter().any(|r| r.iter().all(|a| set.contains(a)) && r.len() <= 4) =>
                    {
                        retained().map_or_else(|| crate::bridged::name_system(&atoms, &bridged_el, &ring_nbs), Some)?
                    }
                    // Any other ring system: a von Baeyer name with its double bonds as "ene"
                    // endings ("tetracyclo[8.4.0.0²,⁷.0³,⁸]tetradeca-…-heptaene", P-23.2), which
                    // IUPAC allows for every polycycle even where a fusion name is preferred.
                    None => mono().or_else(retained).or_else(fused).or_else(bridge_fused).or_else(spiro_fused).or_else(|| crate::bridged::name_system(&atoms, &bridged_el, &ring_nbs))?,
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
        let h = (0..n).map(|i| d.implicit_h(i)).collect();
        Some(Mol { el, chg, iso, adj, aro, sys_of, systems, h })
    }

    fn deg(&self, i: usize) -> usize {
        self.adj[i].len()
    }
    /// The atom's bonding number: its bonds and its hydrogens (P-14.1).
    fn bonding(&self, i: usize) -> i32 {
        self.adj[i].iter().map(|x| x.1 as i32).sum::<i32>() + self.h[i]
    }
    /// Whether the atom's bonding number is past the standard one for its element, which a name
    /// says with a λ mark instead of naming it as an ordinary group.
    fn hypervalent(&self, i: usize) -> bool {
        let std = match self.el[i] {
            5 | 7 | 15 | 33 | 51 | 83 => 3,
            8 | 16 | 34 | 52 => 2,
            9 | 17 | 35 | 53 => 1,
            14 | 32 | 50 | 82 => 4,
            _ => return false,
        };
        self.chg[i] == 0 && self.bonding(i) > std
    }

    /// The bonding number a λ mark states. A cation counts its charge, since the ion comes from
    /// the λ atom of that number by taking a hydride from it ("1λ⁴-benzopyran-1-ylium" is the
    /// λ⁴ oxygen's cation, and its oxygen carries three bonds).
    fn lambda_n(&self, i: usize) -> i32 {
        self.bonding(i) + self.chg[i].max(0)
    }

    /// A ring cation that comes of taking a hydride ion from a skeletal atom, named "-ylium"
    /// rather than "-ium" (P-73.3): the atom carries no bond outside the ring and more bonds
    /// than its element takes. Adding a proton gives the other kind ("pyridin-1-ium"), whose
    /// nitrogen does carry an outside bond.
    fn ring_ylium(&self, i: usize) -> bool {
        let std = match self.el[i] {
            5 | 7 | 15 | 33 | 51 | 83 => 3,
            8 | 16 | 34 | 52 => 2,
            9 | 17 | 35 | 53 => 1,
            14 | 32 | 50 | 82 => 4,
            _ => return false,
        };
        self.chg[i] == 1
            && self.sys_of[i].is_some()
            && self.h[i] == 0
            && self.adj[i].iter().all(|x| self.sys_of[x.0] == self.sys_of[i])
            && self.bonding(i) > std
            // A ring that also holds an anion is named with "-ium" and "-ide", with no mark
            // ("…-6-ium-7-ide").
            && !self.chg.iter().any(|&c| c < 0)
            && !ANION_PARENT.with(|a| a.get())

    }

    /// Whether an atom's bonding number needs a λ mark. A ring atom's own double bond to an
    /// oxygen counts towards the number like any other, whether the name gives that oxygen as a
    /// suffix ("1λ⁶,2-thiazinane-1,1-dione") or as a prefix where a senior group takes the
    /// suffix ("3,5,7-trioxo-2,4,6,8-tetraoxa-3λ⁴,5λ⁴,7λ⁴-trithiadecan-10-oic acid", P-64.4).
    fn needs_lambda(&self, i: usize) -> bool {
        let std = match self.el[i] {
            5 | 7 | 15 | 33 | 51 | 83 => 3,
            8 | 16 | 34 | 52 => 2,
            9 | 17 | 35 | 53 => 1,
            14 | 32 | 50 | 82 => 4,
            _ => return false,
        };
        (self.hypervalent(i) || self.ring_ylium(i)) && self.lambda_n(i) > std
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
/// The words for an atom that has taken a hydride ion, by element (P-72.3). The atom holds one
/// bond more than its element's standard bonding number, which the "uide" suffix says.
const UIDE_WORDS: &[(u8, &str, u8)] = &[
    (5, "boranuide", 3),
    (13, "alumanuide", 3),
    (14, "silanuide", 4),
    (32, "germanuide", 4),
    (50, "stannanuide", 4),
    (7, "azanuide", 3),
    (15, "phosphanuide", 3),
    (33, "arsanuide", 3),
    (51, "stibanuide", 3),
    (8, "oxidanuide", 2),
    (16, "sulfanuide", 2),
    (34, "selanuide", 2),
    (52, "tellanuide", 2),
    (9, "fluoranuide", 1),
    (17, "chloranuide", 1),
    (35, "bromanuide", 1),
    (53, "iodanuide", 1),
];

/// The word and the standard bonding number of an element that can take a hydride ion.
fn uide_word(el: u8) -> Option<(&'static str, u8)> {
    UIDE_WORDS.iter().find(|w| w.0 == el).map(|w| (w.1, w.2))
}

/// An atom outside any ring that has taken a hydride ion: one bond more than its element's
/// standard bonding number, all of them single, and a charge of −1 ("difluoro(phenyl)sulfanuide",
/// "tetramethylphosphanuide", "diphenyliodanuide", P-72.3).
fn uide_atom(m: &Mol, i: usize) -> bool {
    let Some((_, std)) = uide_word(m.el[i]) else {
        return false;
    };
    m.chg[i] == -1
        && m.sys_of[i].is_none()
        && m.bonding(i) == std as i32 + 1
        && m.adj[i].iter().all(|y| y.1 == 1 && m.chg[y.0] == 0)
}

/// The prefix words of the onium centres, with the bonding number each centre has: an onium
/// group's own bond to the parent is one of them (P-74.1.3).
const ONIUM_PREFIXES: &[(u8, &str, u8)] = &[
    (15, "phosphaniumyl", 4),
    (15, "phosphoniumyl", 4),
    (33, "arsaniumyl", 4),
    (51, "stibaniumyl", 4),
    (8, "oxidaniumyl", 3),
    (8, "oxoniumyl", 3),
    (16, "sulfaniumyl", 3),
    (16, "sulfoniumyl", 3),
    (34, "selaniumyl", 3),
    (52, "telluraniumyl", 3),
    (53, "iodaniumyl", 2),
    (35, "bromaniumyl", 2),
    (17, "chloraniumyl", 2),
    (9, "fluoraniumyl", 2),
];

/// An onium centre outside any ring, carrying single bonds only: the cation of its own parent
/// hydride, which a zwitterion names as the prefix "…iumyl" ("trimethylphosphaniumyl",
/// "dimethylsulfaniumyl", P-74.2.1.1).
fn onium_prefix_atom(m: &Mol, i: usize) -> bool {
    onium_centre(m, i) && m.sys_of[i].is_none() && m.adj[i].iter().all(|y| y.1 == 1 && m.chg[y.0] <= 0)
}

/// A ring atom that has taken a hydride ion, named with the "-uide" suffix on the ring's own
/// name: "1,1-dimethylborinan-1-uide", "1-phosphabicyclo[2.2.2]octan-1-uide" (P-72.3), and with a
/// ring cation "2,2-difluoro-…-1,3,2-oxazaborinin-3-ium-2-uide" (P-74).
fn ring_uide(m: &Mol, i: usize) -> bool {
    let Some((_, std)) = uide_word(m.el[i]) else {
        return false;
    };
    m.chg[i] == -1
        && m.bonding(i) == std as i32 + 1
        && m.adj[i].iter().all(|y| y.1 == 1)
        && m.sys_of[i].is_some_and(|s| m.template(s).is_some_and(|t| t.fixed_prefix.is_none() && !t.name.contains("boranuida")))
}

/// A ring atom that has lost a hydron: one bond fewer than its element's standard bonding
/// number and a charge of −1, which the "ide" suffix says beside a ring cation
/// ("1-methylpyridin-1-ium-2-ide", P-74.1.1).
fn ring_ide(m: &Mol, i: usize) -> bool {
    // Carbon only: a ring heteroatom's anion is named by the group it belongs to, as the
    // mesoionic compounds have it ("1,2,3-oxadiazol-3-ium-5-olate").
    let std = match m.el[i] {
        6 | 14 | 32 | 50 => 4,
        _ => return false,
    };
    m.chg[i] == -1
        && m.bonding(i) == std - 1
        && m.sys_of[i].is_some_and(|sy| m.template(sy).is_some_and(|t| t.fixed_prefix.is_none()))
        && (0..m.el.len()).any(|j| ring_cation(m, j))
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

/// An onium centre named by its hydride's name with "-ium" (P-73.1.1): a cation of one of these
/// elements, outside a ring system, with as many bonds as the ion has and nothing but carbon
/// (and the groups the phosphorus ions take) on it. Hydrogens left on it are not cited, so
/// Me₂SH⁺ is "dimethylsulfanium".
/// The "-ium" name of an onium centre, from the element's own hydride name (P-73.1.1).
fn onium_word(el: u8) -> &'static str {
    match el {
        15 => "phosphanium",
        33 => "arsanium",
        51 => "stibanium",
        83 => "bismuthanium",
        16 => "sulfanium",
        34 => "selanium",
        52 => "telluranium",
        8 => "oxidanium",
        9 => "fluoranium",
        17 => "chloranium",
        35 => "bromanium",
        53 => "iodanium",
        _ => "azanium",
    }
}

fn onium_centre(m: &Mol, i: usize) -> bool {
    let std = match m.el[i] {
        7 | 15 | 33 | 51 | 83 => 4,
        8 | 16 | 34 | 52 => 3,
        9 | 17 | 35 | 53 => 2,
        _ => return false,
    };
    m.chg[i] == 1 && m.deg(i) >= 1 && m.bonding(i) == std && m.sys_of[i].is_none() && m.adj[i].iter().all(|x| x.1 == 1)
}

fn aminium(m: &Mol, i: usize) -> bool {
    // A quaternary ammonium ion is named from its amine ("N,N,N-trimethylmethanaminium",
    // P-73.1.2.2), but not where an anion is there to be the parent: that is named as a salt or
    // an ester, with the cation as a prefix ("3-(trimethylazaniumyl)propyl sulfate").
    let quat = m.deg(i) == 4 && m.chg.iter().all(|&c| c >= 0);
    // Four bonds in all, hydrogens counted: a nitrogen short of one is a "-ylium" cation.
    m.chg[i] == 1 && m.el[i] == 7 && m.sys_of[i].is_none() && m.bonding(i) == 4 && (m.deg(i) <= 3 || quat) && m.adj[i].iter().all(|x| m.is_c(x.0) && x.1 == 1)
}

/// N⁺ in a named ring system, named by "-ium" ("pyridin-1-ium").
/// The namer's mark for a cation the parent chain carries, where a ring cation names its own
/// ring system: no system index can be this one.
const CHAIN_IUM: usize = usize::MAX;

/// A cationic centre on a chain, which the chain's own name takes "-ium" for (P-73.1.1.2):
/// "1,2,3-trimethyltrisulfan-2-ium", "pentamethylhydrazin-1-ium". The atom holds one bond more
/// than its element does neutral, which is what the added hydron left.
/// An atom of a chain of like heteroatoms that has lost a hydron: one bond fewer than its
/// element's standard bonding number and a charge of −1, which the "ide" suffix says
/// ("1,2,2,2-tetramethylhydrazin-2-ium-1-ide", P-74.1.1).
/// The anion of a characteristic group, which the name says as "-ate": a carboxylate, a
/// sulfonate, an olate. Such a charge is named by the group, so it leaves a cation of the
/// parent chain to be named on its own (P-74.1.2).
fn group_anion(m: &Mol, i: usize) -> bool {
    m.chg[i] == -1
        && matches!(m.el[i], 8 | 16 | 34)
        && m.deg(i) == 1
        && m.adj[i][0].1 == 1
        && m.adj[m.adj[i][0].0].iter().any(|y| y.1 == 2 && matches!(m.el[y.0], 7 | 8 | 16))
}

fn chain_anion(m: &Mol, i: usize) -> bool {
    let want = match m.el[i] {
        7 | 15 | 33 | 51 => 2,
        8 | 16 | 34 | 52 => 1,
        _ => return false,
    };
    m.chg[i] == -1
        && m.sys_of[i].is_none()
        && m.bonding(i) == want
        && m.adj[i].iter().all(|x| x.1 == 1)
        && m.adj[i].iter().any(|x| m.el[x.0] == m.el[i] && m.sys_of[x.0].is_none())
}

fn chain_cation(m: &Mol, i: usize) -> bool {
    let want = match m.el[i] {
        7 | 15 | 33 | 51 => 4,
        8 | 16 | 34 | 52 => 3,
        9 | 17 | 35 | 53 => 2,
        _ => return false,
    };
    // Only a chain of like heteroatoms is named this way, and only where nothing else in the
    // structure makes a name of its own out of the charge: an azide, a nitro group, an azoxy
    // compound or an N-oxide carries an anion with it, and a diazonium ion a triple bond.
    let in_chain = m.adj[i].iter().any(|x| m.el[x.0] == m.el[i] && m.sys_of[x.0].is_none() && (m.chg[x.0] >= 0 || chain_anion(m, x.0)));
    m.chg[i] == 1
        && m.sys_of[i].is_none()
        && m.bonding(i) == want
        && in_chain
        && m.adj[i].iter().all(|x| x.1 < 3)
        // An anion of the chain itself is named beside the cation ("…-2-ium-1-ide"); any other
        // negative charge belongs to a name of its own.
        && (0..m.el.len()).all(|j| m.chg[j] >= 0 || chain_anion(m, j) || group_anion(m, j))
        // A charge on a neighbour makes a name of its own: an N-oxide, a nitro group, an azoxy
        // compound.
        && m.adj[i].iter().all(|y| m.chg[y.0] >= 0 || chain_anion(m, y.0))
}

fn ring_cation(m: &Mol, i: usize) -> bool {
    // N⁺, and S⁺ or Se⁺ with three bonds ("1-methylthiolan-1-ium", "phenothiazin-5-ium").
    // Also O⁺ and Se⁺: "2,6-diphenylpyran-1-ium" (pyrylium), "selenopyran-1-ium".
    let s_ium = matches!(m.el[i], 8 | 16 | 34 | 52) && m.bonding(i) == 3;
    // Cl⁺, Br⁺, I⁺ with two ring bonds: "dibenzo[b,d]bromol-5-ium".
    let x_ium = matches!(m.el[i], 17 | 35 | 53) && m.deg(i) == 2 && m.adj[i].iter().all(|x| x.1 == 1 && m.sys_of[x.0] == m.sys_of[i]);
    // P⁺ and As⁺ with four single bonds: "1-butyl-1-methylphospholan-1-ium", "2,2-diphenyl-1,2-oxaphosphol-2-ium".
    let p_ium = matches!(m.el[i], 15 | 33) && m.deg(i) == 4 && m.adj[i].iter().all(|x| x.1 == 1);
    m.chg[i] == 1 && (m.el[i] == 7 || s_ium || x_ium || p_ium) && m.sys_of[i].and_then(|s| m.template(s)).is_some_and(|t| t.fixed_prefix.is_none())
}

/// A C⁻ outside rings with three single-bonded groups and no H: a "methanide" parent.
fn methanide_c(m: &Mol, i: usize) -> bool {
    // An onium centre may stand beside it: that is what an ylide is
    // ("3-(dimethylsulfaniumyl)pentan-3-ide", P-74.2.1.1).
    m.el[i] == 6 && m.chg[i] == -1 && m.sys_of[i].is_none() && m.deg(i) == 3 && m.adj[i].iter().all(|y| y.1 == 1 && (m.chg[y.0] == 0 || onium_prefix_atom(m, y.0)))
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
    // A chalcogen atom with hydrogen at the end of a chain of other chalcogens is the suffix of
    // that chain, a parent hydride (P-68.4.2): "methyldisulfanol", "methyldioxidanethiol",
    // "methyldisulfaneperoxol", "methoxysulfanediselenoperoxol".
    for (c, atoms) in chalcogen_suffixes(m) {
        let kind = match (atoms.len(), m.el[atoms[0]]) {
            (2, _) => Fg::Peroxol,
            (_, 8) => Fg::Alcohol,
            (_, 16) => Fg::Thiol,
            (_, 34) => Fg::Selenol,
            _ => Fg::Tellurol,
        };
        out.push(Group { kind, c, atoms, extra: None });
    }
    for i in 0..n {
        if m.chg[i] != 0 {
            // Charges: nitro groups, onium ions (R4P+, R4N+) and charges inside a named ring
            // system (the boron–dipyrrole core).
            let nitro = (m.el[i] == 7 && m.is_nitro(i)) || (m.el[i] == 8 && m.chg[i] == -1 && m.adj[i].len() == 1 && m.is_nitro(m.adj[i][0].0));
            // (As in the onium names: halogen, amino and N-oxy groups on P⁺ too.)
            let p_alkoxy = |x: usize| m.el[i] == 15 && ((m.el[x] == 8 && m.chg[x] == 0 && m.deg(x) == 2 && m.sys_of[x].is_none() && m.adj[x].iter().all(|y| y.0 == i || m.is_c(y.0) || (m.el[y.0] == 7 && m.sys_of[y.0].is_some()))) || (matches!(m.el[x], 17 | 35) && m.deg(x) == 1) || (m.el[x] == 7 && m.chg[x] == 0 && m.adj[x].iter().all(|y| y.1 == 1)));
            // An onium centre of any of the elements, counting the hydrogens the drawing leaves
            // on it ("dimethylsulfanium" is Me₂SH⁺).
            let onium_std = match m.el[i] {
                7 | 15 | 33 | 51 | 83 => 4,
                8 | 16 | 34 | 52 => 3,
                9 | 17 | 35 | 53 => 2,
                _ => 0,
            };
            let onium = m.chg[i] == 1 && m.deg(i) >= 1 && m.bonding(i) == onium_std && m.sys_of[i].is_none() && m.adj[i].iter().all(|x| (m.is_c(x.0) || p_alkoxy(x.0)) && x.1 == 1);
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
            // An iminium N⁺ outside rings: R₂C=N⁺R₂ ("…methylidene]azanium"), and the same shape
            // on another onium centre ("ethylideneoxidanium", "ethylidyneoxidanium").
            let iminium = onium_std > 0 && m.chg[i] == 1 && m.sys_of[i].is_none() && m.bonding(i) == onium_std && m.adj[i].iter().filter(|x| x.1 >= 2 && m.is_c(x.0)).count() == 1 && m.adj[i].iter().all(|x| m.is_c(x.0) && m.chg[x.0] == 0 && x.1 <= 3);
            // B⁻ in a named ring with a ring cation: "…-1,3,2-oxazaborinin-3-ium-2-uide".
            let ring_uide = ring_uide(m, i);
            // An azanide N⁻ outside rings ("bis(trifluoromethanesulfonyl)azanide").
            let azanide = m.el[i] == 7 && m.chg[i] == -1 && m.sys_of[i].is_none() && (1..=2).contains(&m.deg(i)) && m.adj[i].iter().all(|y| y.1 == 1 && (m.chg[y.0] == 0 || ring_cation(m, y.0) || chain_cation(m, y.0)));
            let boranuide = uide_atom(m, i) || methanide_c(m, i);
            // An azoxy group –N⁺(–O⁻)=N– outside rings.
            let azoxy_n = |n: usize| m.el[n] == 7 && m.chg[n] == 1 && m.deg(n) == 3 && m.sys_of[n].is_none() && m.adj[n].iter().any(|y| y.1 == 2 && m.el[y.0] == 7 && m.chg[y.0] == 0 && m.deg(y.0) == 2) && m.adj[n].iter().any(|y| m.el[y.0] == 8 && m.chg[y.0] == -1 && m.deg(y.0) == 1);
            let azoxy = azoxy_n(i) || (m.el[i] == 8 && m.chg[i] == -1 && m.deg(i) == 1 && azoxy_n(m.adj[i][0].0));
            // The S⁻ of a phosphorofluoridodithioate, R–O–P(=S)(F)S⁻.
            // Only that form (no carbon on P), which `fluoridodithioate_name` names with its charge.
            let s_on_p = m.chg[i] == -1 && m.el[i] == 16 && m.deg(i) == 1 && m.adj[i][0].1 == 1 && m.el[m.adj[i][0].0] == 15 && {
                let p = m.adj[i][0].0;
                m.adj[p].iter().any(|y| m.el[y.0] == 9) && ((!m.adj[p].iter().any(|y| m.is_c(y.0)) && m.adj[p].iter().filter(|y| m.el[y.0] == 8).count() == 1) || (m.adj[p].iter().filter(|y| m.is_c(y.0)).count() == 1 && !m.adj[p].iter().any(|y| m.el[y.0] == 8)))
            };
            if !(s_on_p || nitro || onium || chain_cation(m, i) || chain_anion(m, i) || ring_ide(m, i) || in_named || m.in_azide(i) || ring_cation(m, i) || anion_o || n_oxide || aminium(m, i) || nh3_on_n(m, i) || iso || nitrone || diazo || guanidinium || amine_oxide || iminium || azoxy || azanide || boranuide || ring_uide || oxy_azanium(m, i)) {
                return None;
            }
        }
        // A heterone: a skeletal atom of a named ring with a doubly bonded oxygen of its own
        // (or sulfur, or an imine nitrogen). The oxygen is named by the "one" suffix on the ring
        // name, the atom carrying it marked λ⁴ or λ⁶ (P-64.4, P-66.1.5.2): "1H-1λ⁴-thiophen-1-one",
        // "1λ⁶,2-thiazinane-1,1-dione", "1,3,2λ⁵-dioxaphosphepan-2-one", not the older names by
        // the class term "oxide" or by an "oxo" prefix.
        if matches!(m.el[i], 15 | 16 | 33 | 34 | 51 | 52 | 83) && m.chg[i] == 0 && m.sys_of[i].and_then(|s| m.template(s)).is_some() {
            // Oxygen, sulfur and an imine nitrogen only: a selone or a tellone has no suffix
            // here, so a =Se or =Te stays the "selanylidene" prefix it was (P-64.6).
            let own: Vec<usize> = m.adj[i].iter().filter(|x| x.1 == 2 && m.deg(x.0) == 1 && m.chg[x.0] == 0 && matches!(m.el[x.0], 7 | 8 | 16)).map(|x| x.0).collect();
            // Its other bonds are the ring's own and single ones to what it carries.
            let plain = m.adj[i].iter().all(|x| own.contains(&x.0) || x.1 == 1 || m.sys_of[x.0] == m.sys_of[i]);
            if !own.is_empty() && plain {
                for &o in &own {
                    let kind = match m.el[o] {
                        8 => Fg::Ketone,
                        7 => Fg::Imine,
                        _ => Fg::Thione,
                    };
                    out.push(Group { kind, c: i, atoms: vec![o], extra: (kind == Fg::Imine).then_some(o) });
                }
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
                // Imines, C=N, and the oximes and oxime ethers among them, whose oxygen is a
                // group on the nitrogen ("N-hydroxypentan-2-imine", P-66.4.1, P-68.3.1.1.2).
                // Not a nitrogen in a ring, not one carrying another nitrogen (a hydrazone is
                // named on its hydrazine), and not on a carbon that carries a hetero atom of
                // its own, which makes a group the suffix already names (an amidine, an
                // imidic acid, an isocyanate).
                if m.chg[i] == 0 && m.sys_of[i].is_none() && m.iso[i] == 0 {
                    if let Some(&(c, 2)) = m.adj[i].iter().find(|x| x.1 == 2) {
                        let others: Vec<usize> = m.adj[i].iter().filter(|x| x.0 != c).map(|x| x.0).collect();
                        let on_n = |x: usize| m.is_c(x) || (m.el[x] == 8 && m.chg[x] == 0 && m.adj[x].iter().all(|y| y.0 == i || m.is_c(y.0)));
                        // A nitro or nitroso group on the carbon is a prefix, not a group of
                        // its own ("N-hydroxy-1-nitropropan-1-imine").
                        let plain = |y: usize| m.is_c(y) || m.is_nitro(y) || (m.el[y] == 7 && m.deg(y) == 2 && m.adj[y].iter().any(|z| z.1 == 2 && m.el[z.0] == 8 && m.deg(z.0) == 1));
                        // In a ring, the carbon's other bonds are the ring's own ("thiolan-2-imine").
                        let same_ring = |y: usize| m.sys_of[c].is_some() && m.sys_of[c] == m.sys_of[y];
                        let other_imine = |y: &(usize, u8)| y.1 == 2 && m.el[y.0] == 7 && m.chg[y.0] == 0 && m.deg(y.0) <= 2
                            && m.adj[y.0].iter().all(|z| z.0 == c || (z.1 == 1 && m.is_c(z.0)));
                        let bare_c = m.is_c(c) && m.adj[c].iter().all(|y| y.0 == i || same_ring(y.0) || other_imine(y) || (y.1 == 1 && plain(y.0)));
                        if bare_c && m.deg(i) <= 2 && others.iter().all(|&x| on_n(x)) {
                            out.push(Group { kind: Fg::Imine, c, atoms: vec![i], extra: Some(i) });
                            continue;
                        }
                    }
                }
                // Amines: nitrogen bonded only to carbons by single bonds, not in a ring
                // system's double bonds and not next to a C=O.
                // A nitrogen in a ring is part of the ring ("1-methylpyrrolidine"), not an amine.
                // N-halogen and N-silyl amines too: "N-chloroaniline", "N-(trimethylsilyl)aniline".
                // And N=PR₃: "N-(triphenyl-λ⁵-phosphanylidene)aniline".
                let ylide_p = |x: &(usize, u8)| x.1 == 2 && m.el[x.0] == 15 && m.chg[x.0] == 0 && m.deg(x.0) == 4 && m.sys_of[x.0].is_none();
                // And N–OH, N–OR, N–SH: "N-hydroxymethanamine", "N-methoxymethanamine",
                // "N-sulfanylmethanamine" (P-68.3.1.1.1). One such group, on a neutral nitrogen.
                let chalcogen = |x: usize| {
                    m.chg[i] == 0 && m.chg[x] == 0 && m.sys_of[x].is_none() && m.iso[x] == 0
                        && ((m.el[x] == 8 && m.adj[x].iter().all(|y| y.0 == i || (y.1 == 1 && m.is_c(y.0) && m.double_o(y.0).is_none() && !m.adj[y.0].iter().any(|z| z.1 == 2 && !m.is_c(z.0))))) || (m.el[x] == 16 && m.deg(x) == 1))
                        && m.adj[i].iter().filter(|y| !m.is_c(y.0)).count() == 1
                };
                if m.adj[i].iter().any(|x| (x.1 != 1 && !ylide_p(x)) || (!m.is_c(x.0) && !ylide_p(x) && !chalcogen(x.0) && !matches!(m.el[x.0], 17 | 35 | 53 | 14 | 32 | 50))) || m.sys_of[i].is_some() || !m.adj[i].iter().any(|x| m.is_c(x.0)) {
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
                let mut sr = None;
                let mut seh = None;
                let mut teh = None;
                let mut nitrile = None;
                let mut dbl_s = None;
                let mut ooh = None;
                let mut two_ooh = false;
                // R–S–SH, R–Se–SeH, R–Te–TeH: "ethanedithioperoxol" (P-63.4.2.1).
                let mut xxh: Vec<(usize, usize)> = Vec::new();
                let mut other_hetero = false;
                for &(x, b) in &m.adj[i] {
                    match (m.el[x], b) {
                        (16, 2) if m.deg(x) == 1 && m.chg[x] == 0 => dbl_s = Some(x),
                        (16 | 34 | 52, 1)
                            if m.deg(x) == 2
                                && m.chg[x] == 0
                                && m.sys_of[x].is_none()
                                && m.iso[x] == 0
                                && m.adj[i].iter().all(|y| y.1 == 1 || m.is_c(y.0))
                                && m.adj[x].iter().any(|y| y.0 != i && y.1 == 1 && m.el[y.0] == m.el[x] && m.chg[y.0] == 0 && m.deg(y.0) == 1 && m.iso[y.0] == 0) =>
                        {
                            let outer = m.adj[x].iter().map(|y| y.0).find(|&y| y != i)?;
                            xxh.push((x, outer));
                            other_hetero = true;
                        }
                        // R–C(=O)–S–R′: the thio ester's sulfur (P-65.6.3.3).
                        (16, 1) if m.deg(x) == 2 && m.chg[x] == 0 && m.sys_of[x].is_none() => {
                            let other = m.adj[x].iter().map(|y| y.0).find(|&y| y != i)?;
                            if m.is_c(other) && m.double_o(other).is_none() {
                                sr = Some((x, other));
                            } else {
                                other_hetero = true;
                            }
                        }
                        (8, 1) if m.deg(x) == 1 && (m.chg[x] == 0 || m.chg[x] == -1) => oh = Some(x),
                        // R–O–OH: the peroxide suffixes (P-63.4, P-65.1.6), not an ether
                        // with a hydroxy prefix.
                        (8, 1) if m.deg(x) == 2 && m.chg[x] == 0 && m.adj[x].iter().any(|y| y.0 != i && m.el[y.0] == 8 && m.chg[y.0] == 0 && m.deg(y.0) == 1 && y.1 == 1) => {
                            let outer = m.adj[x].iter().map(|y| y.0).find(|&y| y != i)?;
                            // Two of them on one atom have no suffix name of their own: those
                            // keep their hydroperoxy prefixes ("dihydroperoxy(oxo)methane").
                            if ooh.is_some() {
                                ooh = None;
                                two_ooh = true;
                            } else if !two_ooh {
                                ooh = Some((x, outer));
                            }
                            other_hetero = true;
                        }
                        (8, 1) if m.deg(x) == 2 => {
                            let other = m.adj[x].iter().map(|y| y.0).find(|&y| y != i)?;
                            // Also an ester of an N-hydroxy ring: "1H-benzotriazol-1-yl benzoate".
                            // And of an open-chain N (O-acyl hydroxylamines): "{[(tert-butoxy)carbonyl](pentyl)amino} benzoate".
                            let chain_n = |n: usize| m.el[n] == 7 && m.sys_of[n].is_none() && m.chg[n] == 0 && m.adj[n].iter().all(|z| z.1 == 1 && (z.0 == x || m.is_c(z.0)));
                            // And of a silyl group or its like, or of a ring boron or phosphorus
                            // (P-65.6.3.2.1, P-65.6.3.4.1): "trimethylsilyl acetate",
                            // "borinan-1-yl acetate", "phosphinan-1-yl benzoate".
                            let silyl = |z: usize| matches!(m.el[z], 14 | 32 | 50 | 82) && m.sys_of[z].is_none() && m.chg[z] == 0 && m.adj[z].iter().all(|w| w.1 == 1 && (w.0 == x || m.is_c(w.0)));
                            let ring_bp = |z: usize| matches!(m.el[z], 5 | 15) && m.sys_of[z].is_some() && m.chg[z] == 0 && m.adj[z].iter().all(|w| w.1 == 1 && (w.0 == x || m.is_c(w.0)));
                            if m.is_c(other) || (m.el[other] == 7 && m.sys_of[other].is_some() && m.chg[other] == 0) || chain_n(other) || silyl(other) || ring_bp(other) {
                                or = Some((x, other));
                            } else {
                                other_hetero = true;
                            }
                        }
                        // An N outside rings is preferred ("pyrrolidine-1-carboxamide", not a ketone).
                        // The N may carry an OH or OR too: "N-hydroxyacetamide", "N-methoxy-N-methyl…".
                        // Or a saturated ring N: "N-(morpholin-4-yl)acetamide".
                        (7, 1) if m.chg[x] == 0
                            && m.adj[x].iter().all(|y| (y.1 == 2 && m.el[y.0] == 15 && m.chg[y.0] == 0 && m.deg(y.0) == 4 && m.sys_of[y.0].is_none())
                                // N=S of a sulfoximine or sulfilimine: "N-[methyl(oxo)phenyl-λ⁶-sulfanylidene]acetamide".
                                || (y.1 == 2 && m.el[y.0] == 16 && m.chg[y.0] == 0 && m.sys_of[y.0].is_none() && ((m.deg(y.0) == 4 && m.adj[y.0].iter().filter(|z| m.el[z.0] == 8 && z.1 == 2 && m.deg(z.0) == 1).count() == 1 && m.adj[y.0].iter().filter(|z| z.1 == 1 && (m.is_c(z.0) || (m.el[z.0] == 7 && z.0 != x && m.chg[z.0] == 0 && m.sys_of[z.0].is_none() && m.adj[z.0].iter().all(|w| w.1 == 1 && (w.0 == y.0 || m.is_c(w.0)))))).count() == 2 && m.adj[y.0].iter().any(|z| m.is_c(z.0) && z.1 == 1)) || (m.deg(y.0) == 3 && m.adj[y.0].iter().filter(|z| m.is_c(z.0) && z.1 == 1).count() == 2)))
                                || y.1 == 1 && (m.is_c(y.0) || (m.el[y.0] == 8 && m.chg[y.0] == 0 && m.sys_of[y.0].is_none() && m.adj[y.0].iter().all(|z| z.0 == x || m.is_c(z.0))) || (m.el[y.0] == 7 && m.chg[y.0] == 0 && m.sys_of[x].is_none() && m.sys_of[y.0].is_some() && m.adj[y.0].iter().all(|z| z.1 == 1)) || (matches!(m.el[y.0], 9 | 17 | 35 | 53) && m.deg(y.0) == 1) || (m.el[y.0] == 16 && m.chg[y.0] == 0 && m.deg(y.0) == 2 && m.sys_of[y.0].is_none() && m.adj[y.0].iter().all(|z| z.0 == x || m.is_c(z.0)))))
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
                        // A chalcogen past its bonding number is no thiol: the name says the
                        // λ mark on a parent hydride of its own ("methyl-λ⁶-sulfane").
                        (16, 1) if m.deg(x) == 1 && !m.hypervalent(x) => sh = Some(x),
                        (34, 1) if m.deg(x) == 1 && !m.hypervalent(x) => seh = Some(x),
                        (52, 1) if m.deg(x) == 1 && !m.hypervalent(x) => teh = Some(x),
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
                    } else if let Some((inner, outer)) = ooh.filter(|_| carbons <= 1 && m.deg(i) == carbons + 2) {
                        // R–C(=O)–O–OH: "ethaneperoxoic acid", "benzenecarboperoxoic acid".
                        out.push(Group { kind: Fg::Peroxoic, c: i, atoms: vec![o, inner, outer], extra: None });
                    } else if let Some(h) = sh.filter(|_| carbons <= 1 && m.deg(i) == carbons + 2) {
                        // R–C(=O)–SH: "ethanethioic S-acid", "benzenecarbothioic S-acid"
                        // (P-65.1.5.1); the sulfur that keeps the hydrogen is in the suffix.
                        out.push(Group { kind: Fg::ThioicS, c: i, atoms: vec![o, h], extra: None });
                    } else if let Some((es, r)) = sr.filter(|_| carbons <= 1 && m.deg(i) == carbons + 2) {
                        // R–C(=O)–S–R′: "S-ethyl hexanethioate", "S-methyl benzenecarbothioate".
                        out.push(Group { kind: Fg::ThioEster, c: i, atoms: vec![o, es], extra: Some(r) });
                    } else if let Some((eo, r)) = or {
                        // An anhydride or carbonate is named by prefixes ("[(methoxycarbonyl)oxy]").
                        if !(m.double_o(r).is_some() || m.adj[i].iter().filter(|x| m.el[x.0] == 8).count() > 2) {
                            out.push(Group { kind: Fg::Ester, c: i, atoms: vec![o, eo], extra: Some(r) });
                        }
                    } else if let Some(nn) = amide_n {
                        if let Some((hn, h2)) = hydrazide.filter(|_| m.sys_of[nn].is_some() && ring.is_none() && oh.is_none() && or.is_none()) {
                            // The hydrazide beats a ring nitrogen, which carries the parent:
                            // "piperidine-1-carbohydrazide" (P-66.3.1), not "…methanone".
                            out.push(Group { kind: Fg::Hydrazide, c: i, atoms: vec![o, hn, h2], extra: Some(hn) });
                        } else if m.sys_of[nn].is_some() {
                            // C=O on a ring nitrogen: "(piperazin-1-yl)methanone". The ring
                            // nitrogen may also be next to a ring C=O (an N-acyl lactam), which
                            // is then a ring ketone: "1-acetylpyrrolidin-2-one".
                            out.push(Group { kind: Fg::Ketone, c: i, atoms: vec![o], extra: None });
                        } else if m.adj[nn].iter().filter(|y| y.1 == 1 && m.double_o(y.0).is_some()).count() > 1 {
                            // (An N=S(=O) of a sulfoximine is no second acyl group: "N-[methyl(oxo)phenyl-λ⁶-sulfanylidene]acetamide".)
                            // Open-chain imides: the N-acyl derivative of the senior amide
                            // (P-66.1.2.1), "N-acetylbenzamide", "N-carbamoylbenzamide". With an
                            // ester, an acid or a sulfur acid on the nitrogen they are named by
                            // prefixes as before ("ethyl (chloroacetyl)carbamate").
                            if senior_acyl_of_imide(m, nn) == Some(i) {
                                out.push(Group { kind: Fg::Amide, c: i, atoms: vec![o, nn], extra: Some(nn) });
                            }
                        } else if m.adj[i].iter().filter(|y| m.el[y.0] == 7).count() == 2
                            && m.adj[i].iter().any(|y| m.el[y.0] == 7 && m.adj[y.0].iter().any(|z| m.el[z.0] == 16 && m.deg(z.0) == 4 && m.adj[z.0].iter().filter(|w| w.1 == 2 && m.el[w.0] == 8).count() == 2 && m.adj[z.0].iter().any(|w| m.is_c(w.0))))
                        {
                            // A urea on a sulfonamide's nitrogen: the sulfonamide is senior,
                            // "N-carbamoylbenzenesulfonamide" (P-66.1.6.1.1.3).
                        } else {
                            out.push(Group { kind: Fg::Amide, c: i, atoms: vec![o, nn], extra: Some(nn) });
                        }
                    } else if let Some((nn, n2)) = hydrazide.filter(|_| ring.is_none() && oh.is_none() && or.is_none()) {
                        out.push(Group { kind: Fg::Hydrazide, c: i, atoms: vec![o, nn, n2], extra: Some(nn) });
                    } else if carbons <= 1 && m.deg(i) == carbons + 1 {
                        out.push(Group { kind: Fg::Aldehyde, c: i, atoms: vec![o], extra: None });
                    } else if carbons == 2 && m.deg(i) == 3 {
                        out.push(Group { kind: Fg::Ketone, c: i, atoms: vec![o], extra: None });
                    } else if carbons == 1
                        && m.deg(i) == 3
                        && ring.is_none()
                        && m.adj[i].iter().any(|x| {
                            // An acyl group on a chain of chalcogens is a pseudoketone:
                            // "1-(acetyltetrasulfanyl)propan-1-one", "1-[(methylsulfanyl)peroxy]propan-1-one"
                            // (P-64.3, P-68.4.2.4).
                            let link = |a: usize| chalcogen(m.el[a]) && m.chg[a] == 0 && m.sys_of[a].is_none() && m.deg(a) == 2 && m.adj[a].iter().all(|y| y.1 == 1);
                            // A plain peroxy ester keeps the name it has, and so does a chain of
                            // oxygens alone ("propanoyltrioxidane", not yet "1-trioxidanylpropan-1-one").
                            let third = |a: usize, from: usize| m.adj[a].iter().any(|z| z.0 != from && z.1 == 1 && matches!(m.el[z.0], 16 | 34 | 52) && m.chg[z.0] == 0 && m.sys_of[z.0].is_none());
                            x.1 == 1 && link(x.0) && m.adj[x.0].iter().any(|y| y.0 != i && link(y.0) && (m.el[x.0] != 8 || m.el[y.0] != 8 || third(y.0, x.0)))
                        })
                    {
                        out.push(Group { kind: Fg::Ketone, c: i, atoms: vec![o], extra: None });
                    } else if !other_hetero {
                        return None;
                    }
                    // Otherwise a C=O on another kind of nitrogen (a triazene, a hydrazine…):
                    // named as an acyl prefix from that side.
                } else {
                    // R–C(=NH)–OH and R–C(=NH)–SH: "-imidic acid" and "-imidothioic acid"
                    // (P-65.1.3.1), not an alcohol or a thiol with an imino prefix. The
                    // nitrogen must be a bare =NH; with a substituent on it the name needs an
                    // N-locant, which these suffixes don't carry yet.
                    // Only a hydroxy, a sulfanyl or a bare amino group on that nitrogen
                    // ("N-hydroxyethanimidic acid", "N-sulfanylcyclopentanecarboximidic acid",
                    // "ethanehydrazonic acid"). A carbon group there belongs to a name this
                    // reader could not take back, and the enol form keeps its own name.
                    let n_group_ok = |nx: usize| {
                        m.adj[nx].iter().filter(|z| z.0 != i).all(|z| {
                            z.1 == 1 && m.chg[z.0] == 0 && matches!(m.el[z.0], 7 | 8 | 16) && m.deg(z.0) == 1
                        })
                    };
                    let imidic = m.adj[i].iter().find(|y| y.1 == 2 && m.el[y.0] == 7 && m.deg(y.0) <= 2 && m.chg[y.0] == 0 && n_group_ok(y.0)).map(|y| y.0)
                        .filter(|_| dbl_s.is_none() && carbons <= 1 && m.deg(i) == carbons + 2
                            && m.adj[i].iter().all(|x| m.is_c(x.0) || (matches!(m.el[x.0], 7 | 8 | 16) && m.chg[x.0] == 0 && (m.deg(x.0) == 1 || (m.el[x.0] == 7 && x.1 == 2 && m.deg(x.0) == 2)))));
                    // An amino group on that nitrogen makes it a hydrazonic acid, whose name
                    // says the hydrazone itself ("ethanehydrazonic acid", P-65.1.3.2.2).
                    let hydrazono = imidic.filter(|&nx| {
                        m.adj[nx].iter().any(|z| z.0 != i && m.el[z.0] == 7 && m.chg[z.0] == 0 && m.deg(z.0) == 1 && z.1 == 1)
                    });
                    let imid_claimed = imidic.is_some() && (oh.is_some_and(|h| m.chg[h] == 0) || sh.is_some());
                    if let Some(nx) = imidic {
                        // The nitrogen of a hydrazonic acid carries its own amino group, which
                        // belongs to the suffix; an imidothioic acid's takes no group yet.
                        let hz = hydrazono.map(|_| m.adj[nx].iter().find(|z| z.0 != i && m.el[z.0] == 7).map(|z| z.0));
                        if let Some(h) = oh.filter(|&h| m.chg[h] == 0) {
                            match hz {
                                Some(Some(n2)) => out.push(Group { kind: Fg::Hydrazonic, c: i, atoms: vec![nx, h, n2], extra: Some(nx) }),
                                _ => out.push(Group { kind: Fg::Imidic, c: i, atoms: vec![nx, h], extra: Some(nx) }),
                            }
                        } else if let Some(h) = sh.filter(|_| m.deg(nx) == 1) {
                            out.push(Group { kind: Fg::ImidoThioic, c: i, atoms: vec![nx, h], extra: None });
                        }
                    }
                    // R–C(=S)–OH and R–C(=S)–SH: "thioic O-acid" and "dithioic acid"
                    // (P-65.1.5.1), not an alcohol or a thiol with a sulfanylidene prefix.
                    let thioic = dbl_s.filter(|_| m.sys_of[i].is_none() && carbons <= 1 && m.deg(i) == carbons + 2
                        && m.adj[i].iter().all(|x| m.is_c(x.0) || (matches!(m.el[x.0], 8 | 16) && m.chg[x.0] == 0 && m.deg(x.0) == 1)));
                    let claimed = imid_claimed || (thioic.is_some() && (oh.is_some_and(|h| m.chg[h] == 0) || sh.is_some()));
                    if let Some(sx) = thioic {
                        if let Some(h) = oh.filter(|&h| m.chg[h] == 0) {
                            out.push(Group { kind: Fg::ThioicO, c: i, atoms: vec![sx, h], extra: None });
                        } else if let Some(h) = sh {
                            out.push(Group { kind: Fg::Dithioic, c: i, atoms: vec![sx, h], extra: None });
                        }
                    }
                    if let Some(h) = oh.filter(|_| !claimed) {
                        let kind = if m.chg[h] == -1 { Fg::Olate } else { Fg::Alcohol };
                        out.push(Group { kind, c: i, atoms: vec![h], extra: None });
                    }
                    if let Some((inner, outer)) = ooh {
                        // R–O–OH: "ethaneperoxol", "1,2,3,4-tetrahydronaphthalene-1-peroxol".
                        out.push(Group { kind: Fg::Peroxol, c: i, atoms: vec![inner, outer], extra: None });
                    }
                    if let (&[(inner, outer)], None, None) = (xxh.as_slice(), ooh, dbl_s) {
                        out.push(Group { kind: Fg::Peroxol, c: i, atoms: vec![inner, outer], extra: None });
                    }
                    if let Some(s) = sh.filter(|_| !claimed) {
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
                    if dbl_s.is_none() && m.sys_of[i].is_none() && !imid_claimed {
                        // The imino nitrogen may carry one group of its own, written "N′"
                        // ("N′-ethyl-N-methylbenzenecarboximidamide", P-66.4.1.2.1.2).
                        // The imino nitrogen may instead carry a nitrogen of its own, which makes
                        // the group a hydrazone of the acid ("ethanehydrazonamide", P-66.4.2).
                        let hydrazone_n = |y: usize| {
                            m.adj[y].iter().filter(|z| z.0 != i).count() == 1
                                && m.adj[y].iter().all(|z| {
                                    z.0 == i
                                        || (z.1 == 1
                                            && m.el[z.0] == 7
                                            && m.chg[z.0] == 0
                                            && m.sys_of[z.0].is_none()
                                            && m.adj[z.0].iter().all(|w| w.0 == y || m.is_c(w.0)))
                                })
                        };
                        let imine = m
                            .adj[i]
                            .iter()
                            .find(|y| {
                                y.1 == 2
                                    && m.el[y.0] == 7
                                    && m.chg[y.0] == 0
                                    && m.sys_of[y.0].is_none()
                                    && (m.deg(y.0) == 1
                                        || (m.deg(y.0) == 2 && m.adj[y.0].iter().all(|z| z.0 == i || m.is_c(z.0)))
                                        // An amidoxime or its ether, the oxygen on the imino
                                        // nitrogen: "N′-hydroxy-N-methylethanimidamide" (P-66.4.4).
                                        || (m.deg(y.0) == 2
                                            && m.adj[y.0].iter().all(|z| {
                                                z.0 == i || (m.el[z.0] == 8 && m.chg[z.0] == 0 && m.iso[z.0] == 0 && m.sys_of[z.0].is_none() && m.adj[z.0].iter().all(|w| w.0 == y.0 || (w.1 == 1 && m.is_c(w.0) && m.double_o(w.0).is_none())))
                                            }))
                                        || (m.deg(y.0) == 2 && hydrazone_n(y.0)))
                            })
                            .map(|y| y.0);
                        let ns = m.adj[i].iter().filter(|x| m.el[x.0] == 7).count();
                        let ring_ns = m.adj[i].iter().filter(|x| m.el[x.0] == 7 && m.sys_of[x.0].is_some() && m.chg[x.0] == 0 && x.1 == 1).count();
                        // The nitrogen next to the carbon may be a hydrazide's, which the amide's
                        // own test turns down: "benzenecarboximidohydrazide" (P-66.4.2).
                        if let (Some(xn), Some(nn)) = (imine, amide_n.or(hydrazide.map(|h| h.0))) {
                            // The amino N may carry OH or OR: "N-hydroxybenzenecarboximidamide".
                            let o_ok = |y: usize| m.el[y] == 8 && m.chg[y] == 0 && m.sys_of[y].is_none() && m.adj[y].iter().all(|z| z.0 == nn || (m.is_c(z.0) && m.double_o(z.0).is_none()));
                            // The amide nitrogen may instead carry a nitrogen of its own, which
                            // makes the group a hydrazide of the imidic acid
                            // ("benzenecarboximidohydrazide", P-66.4.2).
                            let hz_ok = |y: usize| {
                                m.el[y] == 7
                                    && m.chg[y] == 0
                                    && m.sys_of[y].is_none()
                                    && m.adj[y].iter().all(|z| z.0 == nn || m.is_c(z.0))
                            };
                            let far: Vec<usize> = m.adj[nn].iter().filter(|y| y.0 != i && m.el[y.0] == 7).map(|y| y.0).collect();
                            let hz_arm = far.len() == 1 && hz_ok(far[0]) && m.adj[nn].iter().all(|y| y.0 == i || y.0 == far[0] || m.is_c(y.0));
                            let amide_ok = m.adj[nn].iter().all(|y| y.0 == i || m.is_c(y.0) || o_ok(y.0)) && m.adj[nn].iter().filter(|y| m.el[y.0] == 8).count() <= 1;
                            if ns == 2 + ring_ns && m.sys_of[nn].is_none() && carbons + ring_ns + 2 == m.deg(i) && (amide_ok || hz_arm) {
                                // The nitrogens that hang on the two of them follow, so that the
                                // suffix and the N marks can be read off the group.
                                let mut atoms = vec![xn, nn];
                                atoms.extend(m.adj[xn].iter().filter(|y| y.0 != i && m.el[y.0] == 7).map(|y| y.0));
                                atoms.extend(far.iter().copied());
                                out.push(Group { kind: Fg::Amidine, c: i, atoms, extra: Some(nn) });
                            }
                        }
                        // Two hydrazine nitrogens on the carbon: one hydrazine carries the group
                        // of the other, "hydrazinecarboximidohydrazide",
                        // "hydrazinecarbohydrazonohydrazide" (P-66.4.2.2, P-66.4.3.3).
                        if let (Some(xn), true, None) = (imine, ns == 3 && m.deg(i) == 3 && ring_ns == 0, m.sys_of[i]) {
                            let arms: Vec<usize> = m.adj[i].iter().filter(|y| y.1 == 1 && m.el[y.0] == 7).map(|y| y.0).collect();
                            let plain_n = |y: usize| m.el[y] == 7 && m.chg[y] == 0 && m.sys_of[y].is_none() && m.iso[y] == 0;
                            let far_of = |n: usize| -> Option<usize> {
                                let f: Vec<usize> = m.adj[n].iter().filter(|y| y.0 != i).map(|y| y.0).collect();
                                match f[..] {
                                    [x] if plain_n(x) && m.deg(x) == 1 && m.order(n, x) == 1 => Some(x),
                                    _ => None,
                                }
                            };
                            if let [a, b] = arms[..] {
                                if let (true, Some(fa), Some(_)) = (plain_n(a) && plain_n(b) && !out.iter().any(|g| g.c == i), far_of(a), far_of(b)) {
                                    let mut atoms = vec![xn, a];
                                    atoms.extend(m.adj[xn].iter().filter(|y| y.0 != i && m.el[y.0] == 7).map(|y| y.0));
                                    atoms.push(fa);
                                    out.push(Group { kind: Fg::Amidine, c: i, atoms, extra: Some(a) });
                                }
                            }
                        }
                    }
                    // C=S: a thione ("imidazolidine-2-thione", "propane-2-thione") or a
                    // thioamide ("ethanethioamide", "pyridine-3-carbothioamide").
                    if let Some(sx) = dbl_s {
                        let ring = m.sys_of[i];
                        let ns: Vec<usize> = m.adj[i].iter().filter(|x| m.el[x.0] == 7).map(|x| x.0).collect();
                        // A halogen on the C as well: "1-fluoro-N,N-dipropylmethanethioamide" (as the
                        // C(=O) analogue is "1-fluoro-…formamide").
                        let halo = m.adj[i].iter().filter(|x| matches!(m.el[x.0], 9 | 17 | 35) && m.deg(x.0) == 1).count();
                        let others_ok = m.adj[i].iter().all(|x| x.0 == sx || m.is_c(x.0) || m.el[x.0] == 7 || (matches!(m.el[x.0], 9 | 17 | 35) && m.deg(x.0) == 1));
                        let ring_s = ns.iter().filter(|&&n| m.sys_of[n].is_some() && m.chg[n] == 0 && m.order(i, n) == 1).count();
                        let carbons = carbons + halo;
                        if ring.is_some() && m.aro.iter().all(|&(p, q)| p != i && q != i) && (m.adj[i].iter().all(|x| x.0 == sx || m.sys_of[x.0] == ring)) {
                            out.push(Group { kind: Fg::Thione, c: i, atoms: vec![sx], extra: None });
                        // A ring nitrogen on the same carbon carries the parent, as with the
                        // amide: "thiomorpholine-4-carbothioamide" (P-66.1.2.1).
                        } else if ring.is_none() && others_ok && amide_n.is_some_and(|n| ns.contains(&n) && m.sys_of[n].is_none())
                            && ns.len() == 1 + ring_s && carbons + ring_s + 2 == m.deg(i) {
                            let an = amide_n.unwrap();
                            out.push(Group { kind: Fg::Thioamide, c: i, atoms: vec![sx, an], extra: Some(an) });
                        // A thiosemicarbazide, H₂N–C(=S)–NH–NH₂: the hydrazine carries the
                        // thioamide, "hydrazinecarbothioamide" (P-68.3.1.2.5), as the oxygen
                        // compound is "hydrazinecarboxamide".
                        } else if ring.is_none() && ns.len() == 2 && m.deg(i) == 3 && ns.iter().all(|&n| m.sys_of[n].is_none() && m.chg[n] == 0 && m.order(i, n) == 1)
                            && ns.iter().filter(|&&n| m.adj[n].iter().any(|y| m.el[y.0] == 7 && m.sys_of[y.0].is_none())).count() == 1
                            && ns.iter().all(|&n| m.adj[n].iter().all(|y| y.0 == i || (y.1 == 1 && m.is_c(y.0) && m.double_o(y.0).is_none()) || (m.el[y.0] == 7 && m.sys_of[y.0].is_none() && m.chg[y.0] == 0)))
                        {
                            let an = *ns.iter().find(|&&n| !m.adj[n].iter().any(|y| m.el[y.0] == 7)).unwrap();
                            out.push(Group { kind: Fg::Thioamide, c: i, atoms: vec![sx, an], extra: Some(an) });
                        } else if ring.is_none() && m.deg(i) == 3 && carbons + ns.iter().filter(|&&n| m.sys_of[n].is_some() && m.chg[n] == 0).count() == 2 {
                            // Also on a ring N, as the C=O analogue: "fluoro(piperidin-1-yl)methanethione".
                            out.push(Group { kind: Fg::Thione, c: i, atoms: vec![sx], extra: None });
                        }
                    }
                }
            }
            8 => {
                // O–O only inside a ring system ("1,2,4-trioxane"); chains: "(tert-butylperoxy)".
                let ring_oo = |x: usize| m.sys_of[i].is_some() && m.sys_of[i] == m.sys_of[x];
                // One side may be an acyl group (a peroxy ester, "(tert-butylperoxy)(phenyl)methanone").
                let acyl = |j: usize, o: usize| m.adj[j].iter().any(|y| y.0 != o && m.is_c(y.0) && m.double_o(y.0).is_some());
                // A longer run of oxygens is a parent hydride of its own ("dimethyltrioxidane",
                // P-68.4.1), so a neighbouring chain oxygen is allowed as well.
                // And so is a chain of other chalcogens next to it ("methyldioxidanethiol",
                // "[(methylperoxy)sulfanyl]methane", P-68.4.2).
                let chain_o = |y: usize| (m.el[y] == 8 && (m.chg[y] == 0 || chain_cation(m, y)) && m.sys_of[y].is_none() && m.deg(y) <= 3) || (matches!(m.el[y], 16 | 34 | 52) && m.chg[y] == 0 && m.sys_of[y].is_none() && m.deg(y) <= 2 && m.adj[y].iter().all(|z| z.1 == 1));
                // A hydron on such a chain gives its oxygen a third bond ("2-benzoyldioxidan-1-ium").
                let room = |y: usize| (1..=2 + usize::from(chain_cation(m, y))).contains(&m.deg(y));
                let peroxy = |x: usize| m.sys_of[i].is_none() && m.sys_of[x].is_none() && room(i) && room(x) && m.deg(i) + m.deg(x) >= 3 && (m.chg[i] == 0 || chain_cation(m, i)) && (m.chg[x] == 0 || chain_cation(m, x)) && m.adj[x].iter().all(|y| y.0 == i || m.is_c(y.0) || chain_o(y.0)) && m.adj[i].iter().all(|y| y.0 == x || m.is_c(y.0) || chain_o(y.0)) && !(acyl(i, x) && acyl(x, i));
                if m.adj[i].iter().any(|x| m.el[x.0] == 8 && !ring_oo(x.0) && !peroxy(x.0)) {
                    return None;
                }
            }
            16 => {
                // Sulfonic acids and sulfonamides: R–S(=O)₂–OH, R–S(=O)₂–N.
                // The N may carry an OH or OR ("N-hydroxy-4-methylbenzene-1-sulfonamide") or a
                // silyl group ("N-[tri(propan-2-yl)silyl]…sulfinamide").
                let n_extra = |y: usize, n: usize| m.adj[n].iter().any(|z| z.0 == y && z.1 == 1) && ((m.el[y] == 8 && m.chg[y] == 0 && m.sys_of[y].is_none() && m.adj[y].iter().all(|z| z.0 == n || m.is_c(z.0)) && m.adj[n].iter().filter(|z| m.el[z.0] == 8).count() == 1) || (m.el[y] == 14 && m.chg[y] == 0 && m.adj[y].iter().all(|z| z.0 == n || m.is_c(z.0)))
                    // Or an R–S– group: "N-(methanesulfonyl)-N-[(pentafluoroethyl)sulfanyl]methanesulfonamide".
                    || (m.el[y] == 16 && m.chg[y] == 0 && m.deg(y) == 2 && m.sys_of[y].is_none() && m.adj[y].iter().all(|z| z.1 == 1 && (z.0 == n || m.is_c(z.0)))));
                let oxo: Vec<usize> = m.adj[i].iter().filter(|x| x.1 == 2 && m.el[x.0] == 8 && m.deg(x.0) == 1).map(|x| x.0).collect();
                let singles: Vec<usize> = m.adj[i].iter().filter(|x| x.1 == 1).map(|x| x.0).collect();
                if oxo.len() == 2 && singles.len() == 2 && m.chg[i] == 0 && m.sys_of[i].is_none() {
                    let c = singles.iter().copied().find(|&x| m.is_c(x));
                    let other = singles.iter().copied().find(|&x| Some(x) != c);
                    if let (Some(c), Some(x)) = (c, other) {
                        let alkyl = |x: usize| m.adj[x].iter().map(|y| y.0).find(|&y| y != i).filter(|&y| (m.is_c(y) && m.double_o(y).is_none()) || (m.el[y] == 7 && m.sys_of[y].is_some() && m.chg[y] == 0) || (m.el[y] == 7 && m.sys_of[y].is_none() && m.chg[y] == 0 && m.adj[y].iter().all(|z| z.1 == 1 && (z.0 == x || m.is_c(z.0)))));
                        if m.el[x] == 8 && m.deg(x) == 2 && m.chg[x] == 0 && alkyl(x).is_some() {
                            out.push(Group { kind: Fg::SulfonicEster, c, atoms: vec![i, oxo[0], oxo[1], x], extra: alkyl(x) });
                        } else if m.el[x] == 8 && m.deg(x) == 1 && (m.chg[x] == 0 || m.chg[x] == -1) {
                            out.push(Group { kind: Fg::SulfonicAcid, c, atoms: vec![i, oxo[0], oxo[1], x], extra: None });
                        // Also one halogen on the N: "N-fluoro-N-(2-ethylbutyl)…sulfonamide".
                        } else if m.el[x] == 7 && m.chg[x] == 0 && m.sys_of[x].is_none() && m.adj[x].iter().filter(|y| matches!(m.el[y.0], 9 | 17 | 35 | 53)).count() <= 1 && m.adj[x].iter().all(|y| (y.1 == 1 && (y.0 == i || m.is_c(y.0) || (y.0 > i && sulfonyl_s(m, y.0)) || (matches!(m.el[y.0], 9 | 17 | 35 | 53) && m.deg(y.0) == 1))) || (y.1 == 2 && m.is_c(y.0)) || (y.1 == 2 && m.el[y.0] == 15 && m.chg[y.0] == 0 && m.deg(y.0) == 4 && m.sys_of[y.0].is_none()) || n_extra(y.0, x)) {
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
                        if m.el[x] == 7 && m.chg[x] == 0 && m.sys_of[x].is_none() && m.adj[x].iter().all(|y| (y.1 == 1 && (y.0 == i || m.is_c(y.0))) || (y.1 == 2 && m.is_c(y.0)) || n_extra(y.0, x)) {
                            out.push(Group { kind: Fg::Sulfinamide, c, atoms: vec![i, oxo[0], x], extra: Some(x) });
                        } else if m.el[x] == 8 && m.deg(x) == 1 && (m.chg[x] == 0 || m.chg[x] == -1) {
                            // Sulfinic acids and sulfinates: "methanesulfinic acid", "sodium methanesulfinate".
                            out.push(Group { kind: Fg::SulfinicAcid, c, atoms: vec![i, oxo[0], x], extra: None });
                        }
                    }
                }
                // S–S only in open chains of single bonds ("(methyldisulfanyl)methane").
                // A chain cation stands in such a chain as well ("1,2,3-trimethyltrisulfan-2-ium").
                let plain = |j: usize| m.sys_of[j].is_none() && (m.chg[j] == 0 || chain_cation(m, j)) && m.adj[j].iter().all(|x| x.1 == 1);
                // Also in rings ("1,2-dithiane") and as S–SO₂ ("[(methanesulfonyl)sulfanyl]").
                let same_ring = |j: usize| m.sys_of[i].is_some() && m.sys_of[i] == m.sys_of[j];
                // S(=O)₂ or S(=O): "[(methanesulfonyl)sulfanyl]", "[(4-methylbenzene-1-sulfinyl)sulfanyl]".
                let sulfonyl = |j: usize| matches!(m.adj[j].iter().filter(|y| m.el[y.0] == 8 && y.1 == 2).count(), 1 | 2) && m.sys_of[j].is_none();
                // Two of them, each with its own oxygens, are a di- or polysulfoxide, named by
                // the "one" suffix on the chain hydride ("1,2-dimethyl-1λ⁴,2λ⁴-disulfane-1,2-dione",
                // P-68.4.3.2).
                if m.adj[i].iter().any(|x| m.el[x.0] == 16 && !(plain(i) && plain(x.0)) && !same_ring(x.0) && !(plain(i) && sulfonyl(x.0)) && !(sulfonyl(i) && plain(x.0)) && !(sulfonyl(i) && sulfonyl(x.0))) {
                    return None;
                }
            }
            9 | 17 | 35 | 53 => {
                // Also on N ("1-bromopyrrolidine-2,5-dione"); I⁺ with two aryl groups is an iodanium ion.
                // Any halogen onium ion, not iodine alone: "acetyl(methyl)chloranium",
                // "chloro(methyl)fluoranium" (P-73.1.1).
                let iodanium = onium_centre(m, i) && m.adj[i].iter().all(|x| m.is_c(x.0) || matches!(m.el[x.0], 9 | 17 | 35 | 53));
                // A halogen that is a skeletal atom of a named ring: its bonding number is never
                // the standard one, and the λ convention states it ("1λ³-iodinane", "1H-1λ⁵-iodole",
                // "1-hydroxy-1λ³,2-benziodoxol-3(1H)-one", P-22.2.7.1). Bonds that leave the ring
                // are single ones.
                let ring_iodine = m.chg[i] == 0
                    && m.sys_of[i].and_then(|s| m.template(s)).is_some()
                    && m.adj[i].iter().all(|x| x.1 == 1 || m.sys_of[x.0] == m.sys_of[i]);
                // On a λ⁴ Se or Te: "(tribromo-λ⁴-tellanyl)".
                let on_hyper = m.deg(i) == 1 && matches!(m.el[m.adj[i][0].0], 34 | 52) && m.deg(m.adj[i][0].0) >= 4;
                // Iodine(III) with one carbon and two halogen or acyloxy groups: "dichloro(phenyl)-λ³-iodane".
                let iodane = m.el[i] == 53 && m.chg[i] == 0 && m.deg(i) == 3 && m.sys_of[i].is_none() && m.adj[i].iter().all(|x| x.1 == 1) && m.adj[i].iter().filter(|x| m.is_c(x.0)).count() == 1;
                let on_iodane = m.deg(i) == 1 && m.el[m.adj[i][0].0] == 53 && m.deg(m.adj[i][0].0) == 3;
                // A halogen carrying oxygens of its own, one of which holds the rest of the
                // molecule: an ester of its oxoacid ("3-oxobutyl bromate").
                let oxo_ester = m.chg[i] == 0
                    && m.sys_of[i].is_none()
                    && m.adj[i].iter().all(|x| m.el[x.0] == 8 && m.chg[x.0] == 0 && m.sys_of[x.0].is_none())
                    && m.adj[i].iter().filter(|x| m.deg(x.0) == 2).count() == 1;
                // A halogen on a halogen onium ion: "chloro(methyl)fluoranium".
                let on_onium = m.deg(i) == 1 && onium_centre(m, m.adj[i][0].0);
                // A halogen that has taken a hydride ion: "diphenyliodanuide" (P-72.3).
                if !iodanium && !uide_atom(m, i) && !ring_iodine && !on_hyper && !iodane && !on_iodane && !oxo_ester && !on_onium && !ring_cation(m, i) && (m.deg(i) != 1 || !matches!(m.el[m.adj[i][0].0], 6 | 5 | 7 | 8 | 15 | 16 | 14 | 32 | 50 | 82 | 33 | 51 | 83)) {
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
                // A selenonium or telluronium ion ("trimethylselanium", P-73.1.1).
                if onium_centre(m, i) && m.adj[i].iter().all(|x| m.is_c(x.0)) {
                    continue;
                }
                let chain = m.sys_of[i].is_none() && oxo == 0 && (m.adj[i].iter().all(|x| x.1 == 1) || (m.el[i] == 52 && m.deg(i) == 5));
                let _ = chain_cation(m, i);
                // Bonds inside a ring system are the ring's ("1,2-benzoselenazol-3(2H)-one").
                // λ⁴ and λ⁶ atoms may carry halogen atoms: "(tribromo-λ⁴-tellanyl)".
                let hyper = chain && m.deg(i) >= 4;
                let p_acyl = |x: usize| m.el[x] == 15 && m.chg[x] == 0 && m.sys_of[x].is_none() && m.deg(x) == 4 && m.adj[x].iter().any(|y| y.1 == 2 && matches!(m.el[y.0], 8 | 16));
                // And R–Se–S–R: "[(phenylsulfanyl)selanyl]".
                let sulfide = |x: usize| m.el[x] == 16 && m.chg[x] == 0 && m.sys_of[x].is_none() && m.deg(x) == 2 && m.adj[x].iter().all(|y| y.1 == 1 && (y.0 == i || m.is_c(y.0)));
                // And any open chain of chalcogens, each with two single bonds (P-68.4.2).
                let sulfide = |x: usize| sulfide(x) || (m.deg(i) <= 2 && chalcogen(m.el[x]) && m.chg[x] == 0 && m.sys_of[x].is_none() && m.deg(x) <= 2 && m.adj[x].iter().all(|y| y.1 == 1));
                let ok = |x: &(usize, u8)| (x.1 == 1 && (m.is_c(x.0) || (chain && (p_acyl(x.0) || sulfide(x.0))))) || (x.1 == 2 && m.el[x.0] == 8 && m.deg(x.0) == 1) || (m.sys_of[i].is_none() && x.1 == 1 && m.el[x.0] == m.el[i] && m.sys_of[x.0].is_none()) || (m.sys_of[i].is_some() && m.sys_of[i] == m.sys_of[x.0]) || (hyper && x.1 == 1 && matches!(m.el[x.0], 9 | 17 | 35 | 53)) || (m.sys_of[i].is_none() && m.el[i] == 52 && m.deg(i) == 5 && x.1 == 2 && m.is_c(x.0));
                // –N=Se=O: "(seleninylamino)".
                let n_seleninyl = m.el[i] == 34 && m.chg[i] == 0 && m.deg(i) == 2 && oxo == 1 && m.adj[i].iter().any(|x| x.1 == 2 && m.el[x.0] == 7 && m.sys_of[x.0].is_none());
                // A ring Se⁺: "selenopyran-1-ium" (its bonds are the ring's).
                if ring_cation(m, i) && m.adj[i].iter().all(|x| m.sys_of[x.0].is_some() && m.sys_of[x.0] == m.sys_of[i] || (x.1 == 1 && m.is_c(x.0))) {
                    continue;
                }
                if !n_seleninyl && !chain_bridge(m, i) && ((m.chg[i] != 0 && !chain_cation(m, i)) || oxo > 2 || (oxo > 0 && m.deg(i) != 2 + oxo) || !m.adj[i].iter().all(ok)) {
                    return None;
                }
            }
            // Si, Ge, Sn, Pb, As, Sb, Bi: single bonds to carbon or halogen atoms only
            // ("trimethyl(phenyl)silane", "chloro(trimethyl)silane", "1,1-dimethylsilinane").
            14 | 32 | 50 | 82 | 33 | 51 | 83 => {
                // Arsine oxides and selenides: As=O, As=Se.
                // Also Sn=O: "dibutyl(oxo)stannane", and Si=O and Ge=O, which the "one" suffix
                // names on the hydride that carries them ("dimethylsilanone", P-64.4.1).
                let as_chalcogen = |x: &(usize, u8)| matches!(m.el[i], 14 | 32 | 33 | 50 | 51 | 83) && x.1 == 2 && matches!(m.el[x.0], 8 | 16 | 34 | 52) && m.deg(x.0) == 1;
                // A nitrogen doubly bonded to the centre is the imine of a hydride parent
                // ("1,1-dimethyl-N-phenylsilanimine", "As,As,As-trimethyl-λ⁵-arsanimine").
                let imine_n = |x: &(usize, u8)| x.1 == 2 && m.el[x.0] == 7 && m.chg[x.0] == 0 && m.deg(x.0) <= 2 && m.sys_of[x.0].is_none()
                    && m.adj[x.0].iter().all(|y| y.0 == i || (y.1 == 1 && m.is_c(y.0)));
                // =SiH₂ on a carbon: "silylidene".
                let silylidene = m.el[i] == 14 && m.deg(i) == 1 && m.adj[i][0].1 == 2 && m.is_c(m.adj[i][0].0) && m.sys_of[i].is_none();
                // An arsonium ion As⁺R₄ is named by the onium rule.
                if m.el[i] == 33 && m.chg[i] == 1 && m.deg(i) == 4 && m.sys_of[i].is_none() && m.adj[i].iter().all(|x| x.1 == 1 && m.is_c(x.0)) {
                    continue;
                }
                // An atom that has taken a hydride ion keeps its charge ("methylsilanuide").
                if (m.chg[i] != 0 && !uide_atom(m, i)) || (!silylidene && m.adj[i].iter().any(|x| x.1 != 1 && !as_chalcogen(x) && !imine_n(x) && m.sys_of[x.0].is_none_or(|s| Some(s) != m.sys_of[i]))) {
                    return None;
                }
                // Also alkoxy groups ("tert-butyl(ethoxy)di(methyl)silane"), but no Si–O–Si.
                // And R–S: "{[tert-butyl(dimethyl)silyl]sulfanyl}".
                // (Also the O of a silyl ester of a P or S acid: "bis(trimethylsilyl) sulfate".)
                let acid_atom = |y: usize| matches!(m.el[y], 15 | 16) && m.sys_of[y].is_none() && m.adj[y].iter().any(|z| z.1 == 2 && m.el[z.0] == 8);
                let alkoxy = |o: usize| (m.el[o] == 8 && m.chg[o] == 0 && (m.deg(o) == 1 || (m.deg(o) == 2 && m.adj[o].iter().all(|y| y.0 == i || m.is_c(y.0) || acid_atom(y.0)))))
                    || (m.el[o] == 16 && m.chg[o] == 0 && m.deg(o) == 2 && m.sys_of[o].is_none() && m.adj[o].iter().all(|y| y.0 == i || m.is_c(y.0)));
                // And chains: Si–Si, Si–O–Si ("hexamethyldisilane", "hexamethyldisiloxane").
                // Also Si–Ge, Si–Sn ("trimethyl(trimethylgermyl)silane"), Si–N ("N-(trimethylsilyl)"),
                // Si–O–N ("[(tert-butyldimethylsilyl)oxy]amino").
                let group14 = |e: u8| matches!(e, 14 | 32 | 50 | 82);
                // (Also the N of a diazene: "(4-…phenyl)(trimethylsilyl)diazene".)
                let amino_n = |j: usize| m.el[j] == 7 && m.chg[j] == 0 && (m.adj[j].iter().all(|y| y.1 == 1) || (m.deg(j) == 2 && m.adj[j].iter().any(|y| y.1 == 2 && m.el[y.0] == 7)));
                let oxy_n = |j: usize| m.el[j] == 8 && m.chg[j] == 0 && m.deg(j) == 2 && m.sys_of[j].is_none() && m.adj[j].iter().all(|y| y.0 == i || (m.el[y.0] == 7 && m.chg[y.0] == 0));
                let link = |j: usize| (m.sys_of[i].is_none() && m.sys_of[j].is_none() && (m.el[j] == m.el[i] || chain_bridge(m, j) || (group14(m.el[i]) && group14(m.el[j])))) || (group14(m.el[i]) && (amino_n(j) || oxy_n(j)))
                    // A silyl group on a ring Si or Ge: "1,1-bis(trimethylsilyl)hexasilinane".
                    || (m.sys_of[i].is_some() && m.sys_of[j].is_none() && group14(m.el[i]) && group14(m.el[j]));
                // The acids of arsenic, antimony and bismuth carry –SH groups and amide
                // nitrogens of their own ("diphenylarsinothious acid", P-67.1).
                let pnictogen_acid = |j: usize| matches!(m.el[i], 33 | 51 | 83)
                    && ((matches!(m.el[j], 16 | 34 | 52) && m.chg[j] == 0 && m.deg(j) == 1)
                        || amino_n(j)
                        // A pseudohalide group: –N=C=O, –N=C=S, –N₃.
                        || (m.el[j] == 7 && m.chg[j] == 0 && m.deg(j) == 2 && m.adj[j].iter().any(|y| y.1 >= 2)));
                if m.adj[i].iter().any(|x| !m.is_c(x.0) && !as_chalcogen(x) && !imine_n(x) && !matches!(m.el[x.0], 9 | 17 | 35 | 53) && !alkoxy(x.0) && !link(x.0) && !pnictogen_acid(x.0) && m.sys_of[x.0].is_none_or(|s| Some(s) != m.sys_of[i]) && !(m.sys_of[i].is_none() && m.sys_of[x.0].is_some())) {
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
    !nuclides_in_name(n).is_empty()
}

/// How many labelled atoms of each nuclide ("¹⁸F", "¹³C") a finished name accounts for:
/// "(¹⁸F)" counts one, "(1,2-¹³C₂)" two.
fn nuclides_in_name(name: &str) -> Vec<(String, usize)> {
    const SUB: &str = "₀₁₂₃₄₅₆₇₈₉";
    let mut out: Vec<(String, usize)> = Vec::new();
    let mut rest = name;
    while let Some(i) = rest.find(['[', '(']) {
        let after = &rest[i + 1..];
        // Up to the next mark of any kind: where another pair opens inside, these marks are a
        // group's and not a descriptor's.
        let Some(j) = after.find(['[', '(', ']', ')']) else { break };
        if after[j..].starts_with(['[', '(']) {
            rest = &after[j..];
            continue;
        }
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

thread_local! {
    /// Set while `read_nuclides` names its candidates, so that it doesn't call itself.
    static NUCLIDE_READING: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// The reverse of the nuclide descriptors of `structure_to_name` (other than ²H and ³H):
/// "methoxy[¹³C]methane", "tert-butyl …[1-¹³C]acetate", "2-[¹⁸F]fluoroethan-1-ol". The
/// descriptors are taken out, the rest is read, and the labels go on the atoms whose name
/// is the one given.
fn read_nuclides(name: &str) -> Option<String> {
    const SUP: &str = "⁰¹²³⁴⁵⁶⁷⁸⁹";
    const SUB: &str = "₀₁₂₃₄₅₆₇₈₉";
    if NUCLIDE_READING.with(|r| r.get()) || !name.contains(['[', '(']) || !name.chars().any(|c| SUP.contains(c)) {
        return None;
    }
    // Names come in lower case: the element symbol after the mass number is put right ("¹³c").
    let mut fixed = String::with_capacity(name.len());
    let mut after_sup = false;
    for c in name.chars() {
        if after_sup && c.is_ascii_lowercase() {
            fixed.extend(c.to_uppercase());
        } else {
            fixed.push(c);
        }
        after_sup = SUP.contains(c);
    }
    let name = fixed.as_str();
    // Take the descriptors out, counting the nuclides.
    let mut need: Vec<(u8, u16, usize)> = Vec::new();
    let mut plain = String::new();
    let mut rest = name;
    loop {
        // The innermost pair of marks: a descriptor holds no marks of its own, while a group's
        // name may hold a descriptor ("3-(2-(⁸¹Br)bromopropyl)").
        let mut from = 0;
        let found = loop {
            let Some(i) = rest[from..].find(['[', '(']).map(|k| from + k) else { break None };
            let after = &rest[i + 1..];
            let Some(j) = after.find(['[', '(', ']', ')']) else { break None };
            if after[j..].starts_with(['[', '(']) {
                from = i + 1 + j;
                continue;
            }
            break Some((i, j));
        };
        let Some((i, j)) = found else { break };
        let after = &rest[i + 1..];
        let inner = &after[..j];
        let nuc = inner.rsplit('-').next().unwrap_or(inner);
        let bare: String = nuc.chars().filter(|c| !SUB.contains(*c)).collect();
        if is_nuclide(&bare) {
            let mass: String = bare.chars().take_while(|c| SUP.contains(*c)).map(|c| char::from(b'0' + SUP.chars().position(|x| x == c).unwrap_or(0) as u8)).collect();
            let sym: String = bare.chars().skip_while(|c| SUP.contains(*c)).collect();
            let el = crate::elements::by_symbol(&sym)?;
            if el == 1 {
                return None;
            }
            let count: String = nuc.chars().filter(|c| SUB.contains(*c)).map(|c| char::from(b'0' + SUB.chars().position(|x| x == c).unwrap_or(0) as u8)).collect();
            let k: usize = count.parse().unwrap_or(1);
            let mass: u16 = mass.parse().ok()?;
            match need.iter_mut().find(|x| x.0 == el && x.1 == mass) {
                Some(x) => x.2 += k,
                None => need.push((el, mass, k)),
            }
            plain.push_str(&rest[..i]);
        } else {
            plain.push_str(&rest[..i + 1 + j + 1]);
        }
        rest = &after[j + 1..];
    }
    plain.push_str(rest);
    if need.is_empty() || need.iter().map(|x| x.2).sum::<usize>() > 4 {
        return None;
    }
    let base = crate::names::name_to_structure(&plain)?;
    // Compared without stereodescriptors: the structure read from a name has no wedges, so its
    // own name has none ("(2R,3R)-…").
    fn no_stereo(n: &str) -> String {
        let mut out = String::new();
        let mut rest = n;
        while let Some(i) = rest.find('(') {
            let after = &rest[i + 1..];
            let Some(j) = after.find(')') else { break };
            let inner = &after[..j];
            let stereo = !inner.is_empty() && inner.split(',').all(|t| {
                t.strip_suffix(['r', 's', 'e', 'z', '\u{3be}']).is_some_and(|l| l.chars().all(|c| c.is_ascii_digit() || c == '′' || c.is_ascii_lowercase())) && t.chars().count() <= 5
            });
            if stereo && after[j + 1..].starts_with('-') {
                out.push_str(&rest[..i]);
                rest = &after[j + 2..];
            } else {
                out.push_str(&rest[..i + 1]);
                rest = after;
            }
        }
        out.push_str(rest);
        out
    }
    // Compared with every enclosing mark read as a parenthesis: an older name may put the
    // descriptor in brackets ("[2-¹³C]butane") or nest the marks around it one level lower
    // ("1-(amino[¹⁴C]methyl)cyclopentan-1-ol"), and the structure is the same.
    fn loose(n: &str) -> String {
        n.replace(['[', '{'], "(").replace([']', '}'], ")")
    }
    let target = loose(&no_stereo(&name.to_lowercase()));
    // Every way of putting the labels on atoms of their elements, until one names back.
    fn place(d: &mut Doc, need: &[(u8, u16, usize)], k: usize, from: usize, tries: &mut usize, target: &str) -> bool {
        if *tries > 4000 {
            return false;
        }
        let Some(&(el, mass, left)) = need.get(k) else {
            *tries += 1;
            return structure_to_name(d).is_some_and(|n| loose(&no_stereo(&n.to_lowercase())) == target);
        };
        if left == 0 {
            return place(d, need, k + 1, 0, tries, target);
        }
        for i in from..d.atoms.len() {
            if d.atoms[i].el != el || d.atoms[i].isotope != 0 {
                continue;
            }
            d.atoms[i].isotope = mass;
            let mut rest = need.to_vec();
            rest[k].2 -= 1;
            if place(d, &rest, k, i + 1, tries, target) {
                return true;
            }
            d.atoms[i].isotope = 0;
        }
        false
    }
    NUCLIDE_READING.with(|r| r.set(true));
    let mut d = base;
    let mut tries = 0;
    let ok = place(&mut d, &need, 0, 0, &mut tries, &target);
    NUCLIDE_READING.with(|r| r.set(false));
    ok.then(|| formats::write_smiles(&d))
}

/// The nuclide descriptor of a labelled atom: "(¹⁸F)". The marks are parentheses, whatever
/// level the name is at (P-82.2.1, P-16.5.4.1.4).
fn nuclide(el: u8, mass: u16) -> String {
    format!("({}{})", crate::elements::superscript_number(mass), crate::elements::symbol(el))
}

thread_local! {
    /// The parent numbering of the last name made: (atoms, their locants). Read by the names
    /// of metal complexes for the κ locants of donor atoms.
    static LAST_NUMBERING: std::cell::RefCell<Option<(Vec<usize>, Vec<String>)>> = const { std::cell::RefCell::new(None) };
    /// How deep the namer is: names made inside another name don't record their numbering.
    static NAME_DEPTH: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    /// The parent's own text in the last name made ("oxirane", "ethan-1-ol").
    static LAST_PARENT: std::cell::RefCell<Option<String>> = const { std::cell::RefCell::new(None) };
    /// Set while the hydride of an anion is being named, where its own cation keeps the "-ium"
    /// form the whole name needs ("…-6-ium-7-ide", not "…-6-ylium-7-ide").
    static ANION_PARENT: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
    /// Set by the reading of a delocalized name, so that the structure it is read into can be
    /// drawn the way such a name means it: with the conjugated bonds dashed (P-76).
    static DELOC_READ: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
    /// Set while a "bis(ylium)" name's reading is being checked against the namer, so that the
    /// check is made once.
    static BIS_READING: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
    /// The atoms a "-ylium" or "bis(ylium)" name is built on, while the parent hydride of such
    /// a name is being named: they take low locants, as a suffix does (P-73.2.2).
    static YLIUM_SITES: std::cell::RefCell<Vec<usize>> = const { std::cell::RefCell::new(Vec::new()) };
    /// Set while a unit of a multiplicative name is being named: the suffix keeps its locant
    /// ("ethan-1-amine", not "ethanamine"), because in the compound the unit is substituted.
    static UNIT_LOCANTS: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

const SUBSCRIPT: [char; 10] = ['₀', '₁', '₂', '₃', '₄', '₅', '₆', '₇', '₈', '₉'];

/// Hydrogen isotopes drawn on the parent (P-82.2): "2-tridecyl(2-²H₁)oxirane",
/// "trichloro(²H₁)methane". The name is that of the compound without them, with the
/// nuclide descriptor before the parent, and it is kept only if it reads back.
fn hydrogen_isotope_name(d: &Doc) -> Option<String> {
    // Reading the candidate name back can come here again (a ²H name inside the name being
    // checked): one level only, or a ring-deuterated azobenzene recursed until the stack ran out.
    thread_local! {
        static ISO_DEPTH: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    }
    if ISO_DEPTH.with(|c| c.get()) > 0 {
        return None;
    }
    // Reset also when naming panics (the app catches panics and goes on naming).
    struct Reset;
    impl Drop for Reset {
        fn drop(&mut self) {
            ISO_DEPTH.with(|c| c.set(0));
        }
    }
    ISO_DEPTH.with(|c| c.set(1));
    let _reset = Reset;
    hydrogen_isotope_name_once(d)
}

fn hydrogen_isotope_name_once(d: &Doc) -> Option<String> {
    let hs: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].el == 1 && matches!(d.atoms[i].isotope, 2 | 3) && d.neighbors(i).len() == 1 && d.atoms[i].charge == 0).collect();
    if hs.is_empty() || d.atoms.iter().enumerate().any(|(i, a)| a.isotope != 0 && !hs.contains(&i)) {
        return None;
    }
    let mut u = d.clone();
    u.remove_atoms(&hs.iter().copied().collect());
    let new_index = |old: usize| old - hs.iter().filter(|&&h| h < old).count();
    LAST_PARENT.with(|l| *l.borrow_mut() = None);
    let (name, plain_map) = structure_to_name_raw(&u)?;
    let parent = LAST_PARENT.with(|l| l.borrow_mut().take());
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
    let f_map = if f.atoms.len() > u.atoms.len() { structure_to_name_raw(&f).map(|x| x.1).filter(|m| carriers.iter().all(|c| m.contains_key(c))) } else { None };
    // Labels outside the parent (in either numbering): in the groups' names
    // ("tris[phenyl(²H₁)methoxy]").
    let outside = |map: &std::collections::HashMap<usize, String>| hs.iter().any(|&h| !map.contains_key(&new_index(d.neighbors(h)[0])));
    if outside(&plain_map) && f_map.as_ref().is_none_or(|m| outside(m)) {
        return side_isotope_name(d, &hs);
    }
    let parent = parent?;
    let name = nest_enclosures(&carbamates(&name));
    let at = name.rfind(&parent)?;
    // The numbering of the compound itself first (the prefixes keep their locants:
    // "3,4-dimethoxy(6-²H₁)benzaldehyde"), then the one with the labels numbered low.
    if let Some(c) = f_map.and_then(|map| parent_isotope_candidate(d, &hs, &map, &name, at, &new_index)) {
        return Some(c);
    }
    let ok = |c: &str| name_to_structure(c).is_some_and(|back| crate::names::same_structure(&formats::expand_labels(&back), &formats::expand_labels(d)));
    // The plain name has no locants where the labels need them ("methylbenzene"): the name of
    // the compound with fluorine on the labelled atoms, its "fluoro" prefixes turned into the
    // descriptor: "1-fluoro-2-methylbenzene" → "2-methyl(1-²H₁)benzene".
    if hs.iter().all(|&h| d.atoms[h].isotope == 2) && f.atoms.len() > u.atoms.len() {
        LAST_PARENT.with(|l| *l.borrow_mut() = None);
        let fname = nest_enclosures(&carbamates(&structure_to_name_any(&f)?));
        let fparent = LAST_PARENT.with(|l| l.borrow_mut().take())?;
        let pat = fname.rfind(&fparent)?;
        let (head, tail) = fname.split_at(pat);
        // Top-level parts of the prefixes: "1-fluoro", "2-methyl", "3,5-difluoro".
        let mut parts: Vec<String> = Vec::new();
        let mut depth = 0i32;
        let mut cur = String::new();
        for c in head.chars() {
            match c {
                '(' | '[' | '{' => depth += 1,
                ')' | ']' | '}' => depth -= 1,
                _ => {}
            }
            cur.push(c);
            if depth == 0 && c.is_alphabetic() && cur.ends_with("fluoro") {
                parts.push(std::mem::take(&mut cur));
            }
        }
        let rest_prefix = cur;
        let mut locs: Vec<String> = Vec::new();
        let mut kept = String::new();
        for p in parts {
            let p = p.trim_start_matches('-');
            let core = p.strip_suffix("fluoro")?;
            let (l, mult) = match core.rsplit_once('-') {
                Some((l, m)) => (l, m),
                None => return None,
            };
            let ls: Vec<&str> = l.rsplit('-').next()?.split(',').collect();
            let before = &l[..l.len() - ls.join(",").len()];
            if !["", "di", "tri", "tetra", "penta", "hexa"].contains(&mult) || ls.len() != [1, 1, 2, 3, 4, 5, 6][["", "", "di", "tri", "tetra", "penta", "hexa"].iter().position(|x| *x == mult).unwrap_or(0).max(1)] {
                return None;
            }
            kept.push_str(before);
            locs.extend(ls.iter().map(|x| x.to_string()));
        }
        if locs.len() != hs.len() || locs.is_empty() {
            return None;
        }
        locs.sort_by(|a, b| natural_locant_cmp(a, b));
        let n = locs.len();
        let sub: String = if n > 1 || poly_h(d, &hs) { n.to_string().chars().map(|c| SUBSCRIPT[c as usize - '0' as usize]).collect() } else { String::new() };
        let prefixes = format!("{}{}", kept, rest_prefix).trim_matches('-').to_string();
        let cand2 = format!("{}({}-²H{}){}", prefixes, locs.join(","), sub, tail);
        if ok(&cand2) {
            return Some(cand2);
        }
    }
    parent_isotope_candidate(d, &hs, &plain_map, &name, at, &new_index)
}

/// Labels that need no locants: every atom of the element carries the same nuclide
/// ("(²H₄)methanol", "[¹⁵N]acetamide", "[¹⁵N₅]adenine"-like). The descriptor goes before the
/// parent's name; ²H and ³H in parentheses, other nuclides in brackets. Kept only if it reads back.
fn uniform_isotope_name(d: &Doc) -> Option<String> {
    if d.atoms.iter().all(|a| a.isotope == 0) || d.fragments().len() != 1 {
        return None;
    }
    let mut u = d.clone();
    let mut descriptors: Vec<(u8, String)> = Vec::new();
    // Hydrogen: all of them labelled, none left implicit.
    let hs: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].el == 1 && d.atoms[i].isotope != 0).collect();
    if !hs.is_empty() {
        let iso = d.atoms[hs[0]].isotope;
        if hs.iter().any(|&h| d.atoms[h].isotope != iso || d.neighbors(h).len() != 1) || (0..d.atoms.len()).any(|i| d.atoms[i].el != 1 && d.implicit_h(i) > 0) || d.atoms.iter().any(|a| a.el == 1 && a.isotope == 0) {
            return None;
        }
        u.remove_atoms(&hs.iter().copied().collect());
        let sub: String = hs.len().to_string().chars().map(|c| SUBSCRIPT[c as usize - '0' as usize]).collect();
        descriptors.push((1, format!("({}H{})", crate::elements::superscript_number(iso), sub)));
    }
    // Other elements: every atom of the element labelled alike.
    let mut els: Vec<u8> = u.atoms.iter().filter(|a| a.isotope != 0).map(|a| a.el).collect();
    els.sort();
    els.dedup();
    for el in els {
        let all: Vec<usize> = (0..u.atoms.len()).filter(|&i| u.atoms[i].el == el).collect();
        let iso = u.atoms[all[0]].isotope;
        if all.iter().any(|&i| u.atoms[i].isotope != iso) {
            return None;
        }
        for &i in &all {
            u.atoms[i].isotope = 0;
        }
        let sub: String = if all.len() > 1 { all.len().to_string().chars().map(|c| SUBSCRIPT[c as usize - '0' as usize]).collect() } else { String::new() };
        descriptors.push((el, format!("({}{}{})", crate::elements::superscript_number(iso), crate::elements::symbol(el), sub)));
    }
    // Labelled atoms all in the parent: the descriptor goes before it ("[¹⁵N]acetamide");
    // otherwise before the whole name ("(²H₆)(methanesulfinyl)methane").
    let carriers: Vec<usize> = {
        let mut c: Vec<usize> = Vec::new();
        for i in 0..d.atoms.len() {
            if d.atoms[i].isotope == 0 {
                continue;
            }
            let x = if d.atoms[i].el == 1 { d.neighbors(i)[0] } else { i };
            c.push(x - hs.iter().filter(|&&h| h < x).count());
        }
        c
    };
    let in_parent = structure_to_name_raw(&u).is_some_and(|(_, map)| carriers.iter().all(|c| map.contains_key(c)));
    // Other nuclides outside the parent have their own place in the groups' names
    // ("2,3-di[¹⁸F]fluoro…"), not a descriptor in front.
    if !in_parent && d.atoms.iter().any(|a| a.isotope != 0 && matches!(a.el, 9 | 17 | 35 | 53)) {
        return None;
    }
    LAST_PARENT.with(|l| *l.borrow_mut() = None);
    let name = structure_to_name(&u)?;
    let parent = LAST_PARENT.with(|l| l.borrow_mut().take());
    let text: String = descriptors.iter().map(|x| x.1.as_str()).collect();
    let at = if in_parent { parent.and_then(|p| name.rfind(&p)).unwrap_or(0) } else { 0 };
    let cand = format!("{}{}{}", &name[..at], text, &name[at..]);
    if NUCLIDE_READING.with(|r| r.get()) {
        return Some(cand);
    }
    let back = name_to_structure(&cand)?;
    crate::names::same_structure(&formats::expand_labels(&back), &formats::expand_labels(d)).then_some(cand)
}

/// The name with the ²H/³H descriptor before the parent, the carriers' locants taken from `map`;
/// kept only if it reads back.
/// Whether more than one hydrogen can sit at any of these labelled positions. Only then does
/// a lone label carry a count: "(2-²H₁)pentane" but "(3-³H)phenol", where the ring carbon holds
/// a single hydrogen (P-82.2.1, "when polysubstitution at a single position is possible").
/// Several labels of one nuclide are counted whatever the positions ("(3,4,5,6-³H₄)phenol").
fn poly_h(d: &Doc, hs: &[usize]) -> bool {
    hs.iter().any(|&h| match d.neighbors(h).first() {
        Some(&x) => d.implicit_h(x) as usize + d.neighbors(x).iter().filter(|&&y| d.atoms[y].el == 1).count() > 1,
        None => true,
    })
}

fn parent_isotope_candidate(d: &Doc, hs: &[usize], map: &std::collections::HashMap<usize, String>, name: &str, at: usize, new_index: &dyn Fn(usize) -> usize) -> Option<String> {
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
        let these: Vec<usize> = hs.iter().copied().filter(|&h| d.atoms[h].isotope == iso).collect();
        let sub: String = if n > 1 || poly_h(d, &these) { n.to_string().chars().map(|c| SUBSCRIPT[c as usize - '0' as usize]).collect() } else { String::new() };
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
        for (k, m) in [(5, "penta"), (4, "tetra"), (3, "tri"), (2, "di")] {
            if let Some(h) = head.strip_suffix(m) {
                head = h;
                count = k;
                break;
            }
        }
        let after = &tail[word.len()..];
        let sub: String = count.to_string().chars().map(|c| SUBSCRIPT[c as usize - '0' as usize]).collect();
        let desc = format!("(²H{})", sub);
        // A locant before it: inside a group's enclosure, that group's own numbering
        // ("[(4,5-difluoro)pentyl]" → "[(4,5-²H₂)pentyl]", P-82.2.1); at the outer level the
        // parent's, not handled here.
        if head.ends_with('-') && head[..head.len() - 1].ends_with(|c: char| c.is_ascii_digit() || c == '′') {
            let pos = name.len() - rest.len() + at;
            let depth: i32 = name[..pos].chars().map(|c| match c {
                '(' | '[' | '{' => 1,
                ')' | ']' | '}' => -1,
                _ => 0,
            }).sum();
            // At the outer level only in the alkyl word of an ester ("11-fluoro-…undecyl benzoate").
            let in_first_word = name[pos..].contains(' ');
            if depth <= 0 && !in_first_word {
                return None;
            }
            let h = &head[..head.len() - 1];
            let from = h.rfind(|c: char| !(c.is_ascii_digit() || c == ',' || c == '′')).map_or(0, |k| k + h[k..].chars().next().map_or(1, |c| c.len_utf8()));
            let locs = &h[from..];
            if locs.split(',').count() != count {
                return None;
            }
            let lead = &h[..from];
            let a = after.strip_prefix('-').unwrap_or(after);
            let mut depth2 = 0i32;
            let mut end = a.len();
            for (k, c) in a.char_indices() {
                match c {
                    '(' | '[' | '{' => depth2 += 1,
                    ')' | ']' | '}' if depth2 == 0 => {
                        end = k;
                        break;
                    }
                    ')' | ']' | '}' => depth2 -= 1,
                    ' ' if depth2 == 0 => {
                        end = k;
                        break;
                    }
                    _ => {}
                }
            }
            let seg = &a[..end];
            // The group's stem starts after its last other prefix: after the last enclosure
            // ("5-[1-(trifluoromethyl)cyclopropyl]pentyl"), else at the first stem
            // ("tetradecyloxy" is one stem, not "tetra" + "decyl").
            let last_close = {
                let mut dd = 0i32;
                let mut at = None;
                for (k, c) in seg.char_indices() {
                    match c {
                        '(' | '[' | '{' => dd += 1,
                        ')' | ']' | '}' => {
                            dd -= 1;
                            if dd == 0 {
                                at = Some(k + 1);
                            }
                        }
                        _ => {}
                    }
                }
                at
            };
            // Otherwise the last stem that isn't part of a longer one ("2-methylbutan-2-yl":
            // "but"; "tetradecyl": "tetradec", not its "dec").
            let stem = match last_close {
                Some(k) => k,
                None => {
                    let mut found: Vec<(usize, usize)> = Vec::new();
                    for w in STEMS.iter().filter(|w| !w.is_empty()) {
                        for (k, _) in seg.match_indices(*w) {
                            if !(*w == "eth" && k > 0 && seg[..k].ends_with('m')) {
                                found.push((k, k + w.len()));
                            }
                        }
                    }
                    found.iter().filter(|&&(a, b)| !found.iter().any(|&(c, d)| c <= a && d >= b && (d - c) > (b - a))).map(|x| x.0).max().unwrap_or(0)
                }
            };
            // Keep the hyphen after a stereodescriptor: "[(1E)-1-(…)(2-²H₁)prop-1-en-1-yl]".
            let lead = if lead.ends_with(")-") || a[..stem].starts_with(|c: char| c.is_ascii_digit()) { lead } else { lead.strip_suffix('-').unwrap_or(lead) };
            out.push_str(lead);
            out.push_str(&a[..stem]);
            out.push_str(&format!("({}-²H{})", locs, sub));
            rest = &a[stem..];
            any = true;
            continue;
        }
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
    // Descriptors with locants on a group: "(4,5-²H₂)pentyl" → "4,5-difluoropentyl".
    let mut name_l = String::new();
    let mut r0 = name;
    while let Some(at) = r0.find("-²H").and_then(|k| r0[..k].rfind('(').filter(|&o| r0[o + 1..k].chars().all(|c| c.is_ascii_digit() || c == ',' || c == '′') && k > o + 1)) {
        let close = at + r0[at..].find(')')?;
        let inner = &r0[at + 1..close];
        let (locs, tail) = inner.split_once("-²H")?;
        let digits: String = tail.chars().filter_map(|c| SUBSCRIPT.iter().position(|x| *x == c)).map(|i| char::from(b'0' + i as u8)).collect();
        let count: usize = if digits.is_empty() { 1 } else { digits.parse().ok()? };
        if locs.split(',').count() != count {
            return None;
        }
        let mult = ["", "", "di", "tri", "tetra", "penta"].get(count)?;
        let before = &r0[..at];
        name_l.push_str(before);
        // "3-methyl(4-²H₁)butyl" → "3-methyl-4-fluorobutyl": a hyphen after a prefix.
        if before.ends_with(|c: char| c.is_alphabetic() || c == ')' || c == ']') {
            name_l.push('-');
        }
        name_l.push_str(&format!("{}-{}{}", locs, mult, word));
        r0 = &r0[close + 1..];
    }
    name_l.push_str(r0);
    let name = name_l.as_str();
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
    // Nothing replaced (a "(1-²H₁)" descriptor with a locant, which read_hydrogen_isotopes
    // could not place): reading the same name again would never end.
    if out.contains("²H") || out.contains("³H") {
        return None;
    }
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
        // Only a descriptor of the parent, outside every group's enclosure; one inside a
        // group ("[(4-²H₁)phenyl]") is read by `read_side_isotopes`.
        let depth: i32 = name[..o].chars().map(|c| match c { '(' | '[' | '{' => 1, ')' | ']' | '}' => -1, _ => 0 }).sum();
        if depth > 0 {
            k = o + 1;
            continue;
        }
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
        let total_h: usize = (0..b.atoms.len()).map(|i| b.implicit_h(i).max(0) as usize).sum();
        let atoms: Vec<usize> = if locs_txt.is_empty() && n == total_h {
            // No locants and as many as there are hydrogens: all of them ("(²H₄)methanol").
            (0..b.atoms.len()).flat_map(|i| std::iter::repeat_n(i, b.implicit_h(i).max(0) as usize)).collect()
        } else if locs_txt.is_empty() {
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

/// Reads "2-cyanoethyl N,N-bis(propan-2-yl)phosphoramidochloridite" and the like (see
/// `phosphorous_amide_halide_ester`).
fn read_phosphorous_amide_halide_ester(words: &[&str]) -> Option<String> {
    let (last, esters) = words.split_last()?;
    if esters.is_empty() || !last.ends_with("ite") {
        return None;
    }
    let at = last.rfind("phosphor")?;
    let (n_text, rest) = (&last[..at], &last[at + "phosphor".len()..]);
    let mut body = rest.strip_suffix("ite")?.to_string();
    body.push('o');
    let body = body.strip_prefix('o').filter(|b| !b.starts_with("amido")).unwrap_or(&body).to_string();
    let (mut amides, mut halides) = (0usize, Vec::new());
    let mut b = body.as_str();
    while !b.is_empty() {
        let (k, after) = MULT.iter().enumerate().skip(2).filter(|(_, w)| b.starts_with(**w)).max_by_key(|(_, w)| w.len()).map_or((1, b), |(k, w)| (k, &b[w.len()..]));
        let (word, sym) = [("amido", ""), ("bromido", "Br"), ("chlorido", "Cl"), ("fluorido", "F")].into_iter().find(|(w, _)| after.starts_with(w))?;
        if word == "amido" {
            amides += k;
        } else {
            halides.extend(std::iter::repeat_n(sym, k));
        }
        b = &after[word.len()..];
    }
    let mut groups: Vec<String> = Vec::new();
    for w in esters {
        let mut c = Cur::new(w);
        match substituent(&mut c, 0).filter(|_| c.done()) {
            Some((k, g)) => groups.extend(std::iter::repeat_n(g, k)),
            None => groups.push(substituent_whole(w, 0)?),
        }
    }
    if groups.len() + amides + halides.len() != 3 || (amides == 0 && halides.is_empty()) || amides > 2 {
        return None;
    }
    let mut on: Vec<Vec<String>> = vec![Vec::new(); amides];
    if !n_text.is_empty() {
        for pf in parse_prefixes(n_text, 0)?.list {
            if pf.locs.len() != pf.count {
                return None;
            }
            for l in &pf.locs {
                let i = match l.as_str() {
                    "N" => 0,
                    "N′" | "N'" => 1,
                    _ => return None,
                };
                on.get_mut(i)?.push(pf.smiles.clone());
            }
        }
    }
    let mut smi = String::from("P");
    for g in &groups {
        smi.push_str(&format!("(O{})", g));
    }
    for n in &on {
        if n.len() > 2 {
            return None;
        }
        smi.push_str(&format!("(N{})", n.iter().map(|g| format!("({})", g)).collect::<String>()));
    }
    for h in &halides {
        smi.push_str(&format!("({})", h));
    }
    Some(smi)
}

/// Cyclic diaryl halonium ions, "dibenzo[b,d]bromol-5-ium" (Cl⁺, Br⁺, I⁺ joining two benzene
/// rings): named as the dibenzothiophene with S where the halogen is (the numbering is the same),
/// when that ring system is the parent.
const HALOLIUM: [(u8, &str); 3] = [(17, "dibenzo[b,d]chlorol-5-ium"), (35, "dibenzo[b,d]bromol-5-ium"), (53, "dibenzo[b,d]iodol-5-ium")];

fn halolium_name(d: &Doc) -> Option<String> {
    let xs: Vec<usize> = (0..d.atoms.len()).filter(|&i| matches!(d.atoms[i].el, 17 | 35 | 53) && d.atoms[i].charge == 1 && d.neighbors(i).len() == 2).collect();
    let [x] = xs[..] else { return None };
    if d.atoms.iter().any(|a| a.el == 16) {
        return None;
    }
    let word = HALOLIUM.iter().find(|h| h.0 == d.atoms[x].el)?.1;
    // As the 5-methyl sulfonium ion, so that the ring cation is the parent and all other groups
    // are prefixes, as they must be for a cation.
    let mut s = d.clone();
    s.atoms[x].el = 16;
    let me = s.add_atom(s.atoms[x].pos, 6);
    s.add_bond(x, me, 1, Default::default())?;
    let name = structure_to_name(&s)?;
    const PARENT: &str = "dibenzo[b,d]thiophen-5-ium";
    if name.matches("dibenzo[b,d]thiophen").count() != 1 || name.matches("5-methyl").count() != 1 {
        return None;
    }
    let (head, tail) = name.split_at(name.find(PARENT)?);
    let rest = &tail[PARENT.len()..];
    if !(rest.is_empty() || rest.starts_with(' ')) {
        return None;
    }
    // Take "5-methyl" out of the prefixes: "4,6-bis(ethoxycarbonyl)-5-methyl" → "4,6-bis(ethoxycarbonyl)".
    let head = if let Some(h) = head.strip_suffix("5-methyl") {
        h.strip_suffix('-').unwrap_or(h).to_string()
    } else if head.contains("-5-methyl-") {
        head.replacen("-5-methyl-", "-", 1)
    } else if let Some(h) = head.strip_prefix("5-methyl-") {
        h.to_string()
    } else {
        return None;
    };
    let cand = format!("{}{}{}", head, word, rest);
    let back = name_to_structure(&cand)?;
    crate::names::same_structure(&formats::expand_labels(&back), &formats::expand_labels(d)).then_some(cand)
}

/// Organometallic reagents of Li, Mg and Zn with carbon groups and halogen atoms only:
/// "butyllithium", "bromo(cyclopentylmethyl)magnesium" (P-69, substitutive names), named as
/// the silane with Si where the metal is.
const ORGANOMETALS: [(u8, &str); 3] = [(3, "lithium"), (12, "magnesium"), (30, "zinc")];

fn organometal_name(d: &Doc) -> Option<String> {
    let ms: Vec<usize> = (0..d.atoms.len()).filter(|&i| ORGANOMETALS.iter().any(|m| m.0 == d.atoms[i].el)).collect();
    let [x] = ms[..] else { return None };
    if d.atoms[x].charge != 0 || d.atoms.iter().any(|a| a.charge != 0) || d.fragments().len() != 1 {
        return None;
    }
    let nb = d.neighbors(x);
    let max = if d.atoms[x].el == 3 { 1 } else { 2 };
    if nb.is_empty() || nb.len() > max || !nb.iter().any(|&y| d.atoms[y].el == 6) || !nb.iter().all(|&y| matches!(d.atoms[y].el, 6 | 9 | 17 | 35 | 53)) {
        return None;
    }
    if d.bonds.iter().any(|b| (b.a == x || b.b == x) && b.order != 1) {
        return None;
    }
    let word = ORGANOMETALS.iter().find(|m| m.0 == d.atoms[x].el)?.1;
    let mut s = d.clone();
    s.atoms[x].el = 14;
    let name = structure_to_name(&s)?;
    let cand = format!("{}{}", name.strip_suffix("silane")?, word);
    let back = name_to_structure(&cand)?;
    crate::names::same_structure(&formats::expand_labels(&back), &formats::expand_labels(d)).then_some(cand)
}

/// The reverse of `organometal_name`: "butyllithium" → the silane's groups on the metal.
fn read_organometal(name: &str) -> Option<String> {
    let (el, word) = ORGANOMETALS.iter().find(|m| name.ends_with(m.1) && name.len() > m.1.len())?;
    let head = &name[..name.len() - word.len()];
    if head.ends_with(' ') {
        return None;
    }
    let smi = name_to_smiles(&format!("{head}silane"))?;
    let mut d = formats::parse_smiles(&smi).ok()?;
    let ss: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].el == 14).collect();
    let [x] = ss[..] else { return None };
    let max = if *el == 3 { 1 } else { 2 };
    if d.neighbors(x).len() > max {
        return None;
    }
    d.atoms[x].el = *el;
    Some(formats::write_smiles(&d))
}

/// Halide words of acid halides, by element.
const ACYL_HALIDES: [(u8, &str); 4] = [(9, "fluoride"), (17, "chloride"), (35, "bromide"), (53, "iodide")];

/// Halogen atoms that make an acid halide group: X on a carbonyl C (R–C(=O)–X) or a sulfonyl S
/// (R–S(=O)₂–X) whose other neighbour is a carbon atom.
fn acyl_halide_atoms(d: &Doc) -> Vec<usize> {
    let order = |a: usize, b: usize| d.find_bond(a, b).map(|k| d.bonds[k].order);
    let oxo = |y: usize| d.neighbors(y).into_iter().filter(|&o| d.atoms[o].el == 8 && d.neighbors(o).len() == 1 && order(y, o) == Some(2)).count();
    // The halides of the chalcogen acids too: "cyclohexanecarbothioyl chloride" (P-65.5.1).
    let chalc = |y: usize| d.neighbors(y).into_iter().filter(|&o| matches!(d.atoms[o].el, 8 | 16 | 34 | 52) && d.neighbors(o).len() == 1 && order(y, o) == Some(2)).count();
    (0..d.atoms.len())
        .filter(|&x| {
            let a = &d.atoms[x];
            if !ACYL_HALIDES.iter().any(|h| h.0 == a.el) || a.charge != 0 {
                return false;
            }
            let [y] = d.neighbors(x)[..] else { return false };
            if order(x, y) != Some(1) {
                return false;
            }
            let nb = d.neighbors(y);
            let rest: Vec<usize> = nb.iter().copied().filter(|&z| z != x && !(matches!(d.atoms[z].el, 8 | 16 | 34 | 52) && order(y, z) == Some(2))).collect();
            let [r] = rest[..] else { return false };
            d.atoms[r].el == 6 && order(y, r) == Some(1) && match d.atoms[y].el {
                6 => nb.len() == 3 && chalc(y) == 1,
                // A sulfinic acid's halide as well as a sulfonic one's, and the halides of the
                // selenium and tellurium acids: "benzenesulfinyl chloride".
                16 | 34 | 52 => (nb.len() == 4 && oxo(y) == 2) || (nb.len() == 3 && oxo(y) == 1),
                _ => false,
            }
        })
        .collect()
}

/// Acid halides (P-65.5.1): "acetyl chloride", "butanedioyl dichloride", "cyclohexanecarbonyl
/// chloride", "benzenesulfonyl fluoride". Named from the acid with OH where each halogen is;
/// only when no acid, ester or anhydride group (all senior to acid halides) is there, and all the
/// halide groups become the acid's suffix.
fn acyl_halide_name(d: &Doc) -> Option<String> {
    let xs = acyl_halide_atoms(d);
    if xs.is_empty() || xs.iter().any(|&x| d.atoms[x].el != d.atoms[xs[0]].el) {
        return None;
    }
    if d.atoms.iter().any(|a| a.charge != 0 || a.isotope != 0) || d.fragments().len() != 1 {
        return None;
    }
    // An acid, ester, anhydride or thio acid: O or S on a C, S, Se or P that has a double bond to
    // O or S, or O on B. Those are senior, and the halide group is then a prefix.
    for (y, a) in d.atoms.iter().enumerate() {
        let nb = d.neighbors(y);
        let single_os = nb.iter().any(|&z| matches!(d.atoms[z].el, 8 | 16) && d.find_bond(y, z).map(|k| d.bonds[k].order) == Some(1));
        let double_os = nb.iter().any(|&z| matches!(d.atoms[z].el, 8 | 16) && d.find_bond(y, z).map(|k| d.bonds[k].order) == Some(2));
        if (matches!(a.el, 6 | 15 | 16 | 33 | 34) && single_os && double_os) || (a.el == 5 && single_os) {
            return None;
        }
    }
    let mut s = d.clone();
    for &x in &xs {
        s.atoms[x].el = 8;
    }
    let name = structure_to_name(&s)?;
    // A thio acid's name says where its hydrogen sits ("ethanethioic O-acid"); a halide has no
    // hydrogen, so the mark goes.
    let base = ["O-", "S-", "Se-", "Te-"].iter().find_map(|m| name.strip_suffix(&format!(" {m}acid"))).or_else(|| name.strip_suffix(" acid"))?;
    let (stem, before) = if let Some(b) = base.strip_suffix("carboxylic") {
        (format!("{b}carbonyl"), b)
    } else if let Some(b) = base.strip_suffix("sulfonic") {
        (format!("{b}sulfonyl"), b)
    } else if let Some((b, word)) = CHALC_ACIDS.iter().find_map(|w| base.strip_suffix(w).map(|b| (b, *w))) {
        // A sulfinic acid, or a selenium or tellurium acid of either kind. The whole word comes
        // off, so that a multiplier before it is left where the count is read from.
        (format!("{b}{}yl", w_stem(word)), b)
    } else if let Some(b) = base.strip_suffix("oic") {
        (format!("{b}oyl"), b)
    } else if base.ends_with("acetic") || base.ends_with("formic") {
        (format!("{}yl", &base[..base.len() - 2]), "")
    } else {
        return None;
    };
    let n = [("tetra", 4), ("tri", 3), ("di", 2)].iter().find(|m| before.ends_with(m.0)).map_or(1, |m| m.1);
    if n != xs.len() {
        return None;
    }
    let word = ACYL_HALIDES.iter().find(|h| h.0 == d.atoms[xs[0]].el)?.1;
    let mult = ["", "", "di", "tri", "tetra"][n];
    let cand = format!("{stem} {mult}{word}");
    let back = name_to_structure(&cand)?;
    crate::names::same_structure(&formats::expand_labels(&back), &formats::expand_labels(d)).then_some(cand)
}

/// The carbon of a C≡N group sitting where an acid halide carries its halogen, with that
/// group's nitrogen: an acyl cyanide (P-66.6.3).
fn acyl_cyanide_atoms(d: &Doc) -> Vec<(usize, usize)> {
    let order = |a: usize, b: usize| d.find_bond(a, b).map(|k| d.bonds[k].order);
    let oxo = |y: usize| d.neighbors(y).into_iter().filter(|&o| d.atoms[o].el == 8 && d.neighbors(o).len() == 1 && order(y, o) == Some(2)).count();
    (0..d.atoms.len())
        .filter_map(|x| {
            if d.atoms[x].el != 6 || d.atoms[x].charge != 0 || d.atoms[x].isotope != 0 {
                return None;
            }
            let nb = d.neighbors(x);
            let [_, _] = nb[..] else { return None };
            let n = *nb.iter().find(|&&z| d.atoms[z].el == 7 && d.atoms[z].charge == 0 && d.neighbors(z).len() == 1 && order(x, z) == Some(3))?;
            let y = *nb.iter().find(|&&z| z != n)?;
            if order(x, y) != Some(1) {
                return None;
            }
            // What is left of the group once the oxo oxygens and the cyanide are set aside is
            // the carbon the acid group hangs from, as it is for an acid halide.
            let ynb = d.neighbors(y);
            let rest: Vec<usize> = ynb.iter().copied().filter(|&z| z != x && !(d.atoms[z].el == 8 && order(y, z) == Some(2))).collect();
            let [r] = rest[..] else { return None };
            (d.atoms[r].el == 6
                && order(y, r) == Some(1)
                && match d.atoms[y].el {
                    6 => ynb.len() == 3 && oxo(y) == 1,
                    16 => ynb.len() == 4 && oxo(y) == 2,
                    _ => false,
                })
                .then_some((x, n))
        })
        .collect()
}

/// Acyl cyanides (P-66.6.3): "acetyl cyanide", "carbonyl dicyanide", "methanesulfonyl cyanide".
/// Named as an acid halide is, the C≡N group standing where the halogen would, and only when no
/// acid, ester or anhydride group is there to be senior to it.
fn acyl_cyanide_name(d: &Doc) -> Option<String> {
    let xs = acyl_cyanide_atoms(d);
    if xs.is_empty() || d.atoms.iter().any(|a| a.charge != 0 || a.isotope != 0) || d.fragments().len() != 1 {
        return None;
    }
    for (y, a) in d.atoms.iter().enumerate() {
        let nb = d.neighbors(y);
        let single_os = nb.iter().any(|&z| matches!(d.atoms[z].el, 8 | 16) && d.find_bond(y, z).map(|k| d.bonds[k].order) == Some(1));
        let double_os = nb.iter().any(|&z| matches!(d.atoms[z].el, 8 | 16) && d.find_bond(y, z).map(|k| d.bonds[k].order) == Some(2));
        if (matches!(a.el, 6 | 15 | 16 | 33 | 34) && single_os && double_os) || (a.el == 5 && single_os) {
            return None;
        }
    }
    // The acid the name is built from: an OH where each cyanide was.
    let mut s = d.clone();
    for &(x, _) in &xs {
        s.atoms[x].el = 8;
    }
    s.remove_atoms(&xs.iter().map(|x| x.1).collect());
    let name = structure_to_name(&s)?;
    let base = name.strip_suffix(" acid")?;
    let (stem, before) = if let Some(b) = base.strip_suffix("carboxylic") {
        (format!("{b}carbonyl"), b)
    } else if let Some(b) = base.strip_suffix("sulfonic") {
        (format!("{b}sulfonyl"), b)
    } else if let Some((b, word)) = CHALC_ACIDS.iter().find_map(|w| base.strip_suffix(w).map(|b| (b, *w))) {
        // A sulfinic acid, or a selenium or tellurium acid of either kind. The whole word comes
        // off, so that a multiplier before it is left where the count is read from.
        (format!("{b}{}yl", w_stem(word)), b)
    } else if let Some(b) = base.strip_suffix("oic") {
        (format!("{b}oyl"), b)
    } else if base.ends_with("acetic") || base.ends_with("formic") {
        (format!("{}yl", &base[..base.len() - 2]), "")
    } else if base == "carbonic" && xs.len() == 2 {
        // Both cyanides on one carbonyl carbon: "carbonyl dicyanide".
        ("carbonyl".to_string(), "di")
    } else {
        return None;
    };
    let n = [("tetra", 4), ("tri", 3), ("di", 2)].iter().find(|m| before.ends_with(m.0)).map_or(1, |m| m.1);
    if n != xs.len() {
        return None;
    }
    let cand = format!("{stem} {}cyanide", ["", "", "di", "tri", "tetra"][n]);
    let back = name_to_structure(&cand)?;
    crate::names::same_structure(&formats::expand_labels(&back), &formats::expand_labels(d)).then_some(cand)
}

/// The reverse of `acyl_cyanide_name`: "acetyl cyanide" → the acid with a C≡N group in place of
/// each OH of its acid groups.
fn read_acyl_cyanide(name: &str) -> Option<String> {
    let (head, tail) = name.rsplit_once(' ')?;
    let n = ["", "di", "tri", "tetra"].iter().position(|m| tail == format!("{m}cyanide"))? + 1;
    // "carbonyl dicyanide" is carbonic acid with both of its OH groups replaced.
    let acid = if head == "carbonyl" { "carbonic acid".to_string() } else { acid_of_acyl(head)? };
    let smi = name_to_smiles(&acid)?;
    let mut d = formats::parse_smiles(&smi).ok()?;
    let os: Vec<usize> = (0..d.atoms.len())
        .filter(|&o| d.atoms[o].el == 8 && d.atoms[o].charge == 0 && d.neighbors(o).len() == 1 && d.find_bond(o, d.neighbors(o)[0]).map(|k| d.bonds[k].order) == Some(1))
        .filter(|&o| {
            let mut t = d.clone();
            t.atoms[o].el = 17;
            acyl_halide_atoms(&t).contains(&o)
        })
        .collect();
    if os.len() != n {
        return None;
    }
    for &o in &os {
        d.atoms[o].el = 6;
        let pos = d.atoms[o].pos + egui::vec2(crate::doc::BOND_LEN, 0.0);
        let nn = d.add_atom(pos, 7);
        d.add_bond(o, nn, 3, crate::doc::Stereo::None)?;
    }
    Some(formats::write_smiles(&d))
}

/// The chalcogen acids whose own name gives an acyl group by "yl" for the "ic" of the acid:
/// "benzenesulfinic acid" gives "benzenesulfinyl". The sulfonic acids have their own arm above;
/// phosphinic and the other acids spell their halides otherwise.
const CHALC_ACIDS: [&str; 5] = ["sulfinic", "seleninic", "selenonic", "tellurinic", "telluronic"];

/// The acid word without its "ic": "sulfinic" gives "sulfin", which an acyl group's "yl"
/// follows.
fn w_stem(word: &str) -> &str {
    word.strip_suffix("ic").unwrap_or(word)
}

/// The acyl group of an acid's name: "benzoic acid" → "benzoyl", "butanedioic acid" →
/// "butanedioyl", "pyridine-2-carboxylic acid" → "pyridine-2-carbonyl".
fn acyl_word(acid: &str) -> Option<String> {
    let base = acid.strip_suffix(" acid")?;
    if let Some(b) = base.strip_suffix("carboxylic") {
        Some(format!("{b}carbonyl"))
    } else if let Some(b) = base.strip_suffix("sulfonic") {
        Some(format!("{b}sulfonyl"))
    } else if let Some((b, word)) = CHALC_ACIDS.iter().find_map(|w| base.strip_suffix(w).map(|b| (b, *w))) {
        Some(format!("{b}{}yl", w_stem(word)))
    } else if let Some(b) = base.strip_suffix("oic") {
        Some(format!("{b}oyl"))
    } else if base.ends_with("acetic") || base.ends_with("formic") {
        Some(format!("{}yl", &base[..base.len() - 2]))
    } else {
        None
    }
}

/// The reverse of `acyl_word`.
fn acid_of_acyl(head: &str) -> Option<String> {
    if let Some(b) = head.strip_suffix("carbonyl") {
        Some(format!("{b}carboxylic acid"))
    } else if let Some(b) = head.strip_suffix("sulfonyl") {
        Some(format!("{b}sulfonic acid"))
    } else if let Some((b, word)) = CHALC_ACIDS.iter().find_map(|w| head.strip_suffix(&format!("{}yl", w_stem(w))).map(|b| (b, *w))) {
        Some(format!("{b}{word} acid"))
    } else if let Some(b) = head.strip_suffix("oyl") {
        Some(format!("{b}oic acid"))
    } else if head.ends_with("acetyl") || head.ends_with("formyl") {
        Some(format!("{}ic acid", &head[..head.len() - 2]))
    } else {
        None
    }
}

/// Whether the drawing has a configuration to cite. The class names built from parts
/// (an acid and its groups, named apart) do not carry descriptors yet, so such a structure is
/// left to the names that do.
fn has_configuration(d: &Doc) -> bool {
    let x = descs(d);
    !x.centres.is_empty() || !x.bonds.is_empty()
}

thread_local! {
    /// The descriptors of a whole structure for a part of it that is being named apart: the
    /// positions of the part's atoms, and the whole's descriptors on the part's numbers.
    static PART_DESCRIPTORS: std::cell::RefCell<Vec<(Vec<egui::Pos2>, crate::cip::Descriptors)>> = const { std::cell::RefCell::new(Vec::new()) };
}

/// The descriptors of a drawing. A part cut from a structure (an ester's acid, its alkyl group)
/// gets those of the whole: its own could differ, the cut having changed what its centres see.
fn descs(d: &Doc) -> crate::cip::Descriptors {
    let given = PART_DESCRIPTORS.with(|p| {
        p.borrow().iter().rev().find(|(pos, _)| (d.atoms.len() == pos.len() || d.atoms.len() == pos.len() + 1) && pos.iter().zip(&d.atoms).all(|(p, a)| *p == a.pos)).map(|x| crate::cip::Descriptors { centres: x.1.centres.clone(), bonds: x.1.bonds.clone() })
    });
    let mut out = given.unwrap_or_else(|| crate::cip::descriptors(d));
    // An N=N bond whose configuration the drawing leaves open is named without a descriptor,
    // as the Blue Book writes its azo compounds and triazenes ("diphenyldiazene",
    // "1,3-diphenyltriaz-1-ene", P-68.3.1.3); a stated one keeps its E or Z.
    out.bonds.retain(|&(a, b), c| *c != crate::cip::UNDEFINED || !(d.atoms.get(a).is_some_and(|x| x.el == 7) && d.atoms.get(b).is_some_and(|x| x.el == 7)));
    out
}

/// Name a part of `whole` with the whole's descriptors. `kept` are the whole's atoms the part
/// is made of, in the part's order.
fn name_part(whole: &Doc, part: &Doc, kept: &[usize]) -> Option<String> {
    let all = descs(whole);
    let at = |a: usize| kept.iter().position(|&k| k == a);
    let mine = crate::cip::Descriptors {
        centres: all.centres.iter().filter_map(|(&a, &c)| Some((at(a)?, c))).collect(),
        bonds: all.bonds.iter().filter_map(|(&(a, b), &c)| { let (a, b) = (at(a)?, at(b)?); Some(((a.min(b), a.max(b)), c)) }).collect(),
    };
    // The part is known again by where its atoms stand, so it is moved to a place of its own:
    // a structure read from a name can be laid out just as the part was drawn.
    let mut part = part.clone();
    let shift = PART_DESCRIPTORS.with(|p| egui::vec2(4096.0 + 64.0 * p.borrow().len() as f32, 8192.0));
    for a in &mut part.atoms {
        a.pos += shift;
    }
    let part = &part;
    PART_DESCRIPTORS.with(|p| p.borrow_mut().push((part.atoms.iter().take(kept.len()).map(|a| a.pos).collect(), mine)));
    let name = structure_to_name(part);
    PART_DESCRIPTORS.with(|p| p.borrow_mut().pop());
    name
}

/// A group's name inside the next enclosing marks: ( ), then [ ], then { }.
fn enclosed(name: &str) -> String {
    if !name.contains('(') {
        format!("({name})")
    } else if !name.contains('[') {
        format!("[{name}]")
    } else if !name.contains('{') {
        format!("{{{name}}}")
    } else {
        format!("({name})")
    }
}

/// A name's leading descriptors and the rest: "(2R,3R)-" and "butane-2,3-diyl".
fn split_descriptors(name: &str) -> (&str, &str) {
    if let Some(end) = name.strip_prefix('(').and_then(|r| r.find(")-")) {
        let inner = &name[1..end + 1];
        if is_descriptor_list(inner) {
            return name.split_at(end + 3);
        }
    }
    ("", name)
}

fn is_descriptor_list(inner: &str) -> bool {
    inner.chars().any(|c| "RSEZrsΞ".contains(c)) && inner.chars().all(|c| c.is_ascii_digit() || "RSEZrsΞ,′abN".contains(c))
}

/// How many descriptors a name cites.
fn cited_descriptors(name: &str) -> usize {
    let mut n = 0;
    let mut rest = name;
    while let Some(i) = rest.find('(') {
        rest = &rest[i + 1..];
        if let Some(j) = rest.find(')') {
            if is_descriptor_list(&rest[..j]) {
                n += rest[..j].split(',').count();
            }
        }
    }
    n
}

/// A class name made from parts is kept when it says the constitution again on reading and
/// cites every descriptor the drawing has.
fn checked_class_name(d: &Doc, cand: String, cited: usize) -> Option<String> {
    if cited != descs(d).count() {
        return None;
    }
    let back = name_to_structure(&without_descriptors(&cand))?;
    let same = crate::names::same_structure(&formats::expand_labels(&back), &formats::expand_labels(d));
    same.then_some(cand)
}

/// The acyl group an open-chain imide's nitrogen is the amide of: the one of the senior amide,
/// a ring's before a chain's, then the larger. None where the nitrogen carries anything but
/// plain carbon acyl groups and carbamoyl groups, or only carbamoyl groups.
fn senior_acyl_of_imide(m: &Mol, n: usize) -> Option<usize> {
    let acyls: Vec<usize> = m.adj[n].iter().filter(|y| y.1 == 1 && m.double_o(y.0).is_some()).map(|y| y.0).collect();
    let mut best: Option<((bool, usize), usize)> = None;
    for &c in &acyls {
        if m.el[c] != 6 || m.sys_of[c].is_some() {
            return None;
        }
        let o = m.double_o(c)?;
        let rest: Vec<usize> = m.adj[c].iter().map(|x| x.0).filter(|&x| x != o && x != n).collect();
        if rest.len() > 1 {
            return None;
        }
        match rest.first() {
            // A carbamoyl group: a substituent on the amide of the other acid.
            Some(&x) if m.el[x] == 7 && m.sys_of[x].is_none() && m.adj[x].iter().all(|y| y.1 == 1 && (y.0 == c || m.double_o(y.0).is_none())) => continue,
            Some(&x) if m.el[x] != 6 => return None,
            _ => {}
        }
        let size = match rest.first() {
            None => 0,
            Some(&r) => {
                let mut seen = vec![false; m.el.len()];
                seen[c] = true;
                seen[r] = true;
                let mut f = vec![r];
                let mut at = 0;
                while at < f.len() {
                    let i = f[at];
                    at += 1;
                    for y in &m.adj[i] {
                        if !seen[y.0] {
                            seen[y.0] = true;
                            f.push(y.0);
                        }
                    }
                }
                f.len()
            }
        };
        let key = (rest.first().is_some_and(|&r| m.sys_of[r].is_some()), size);
        if best.is_none_or(|b| key > b.0) {
            best = Some((key, c));
        }
    }
    best.map(|b| b.1)
}

/// The classes an acid halide or pseudohalide is named by (P-65.5, table 6.3), each with the
/// infix it has inside an acid's name ("carbonocyanidoyl").
const ACYL_CLASSES: [(&str, &str); 11] = [
    ("fluoride", "fluorid"),
    ("chloride", "chlorid"),
    ("bromide", "bromid"),
    ("iodide", "iodid"),
    ("azide", "azid"),
    ("cyanide", "cyanid"),
    ("isocyanide", "isocyanid"),
    ("isocyanate", "isocyanatid"),
    ("isothiocyanate", "isothiocyanatid"),
    ("isoselenocyanate", "isoselenocyanatid"),
    ("isotellurocyanate", "isotellurocyanatid"),
];

/// The halogen or pseudohalogen group that starts at `x`, a neighbour of the acid atom `y`:
/// its class (an index into `ACYL_CLASSES`) and its atoms, `x` first.
fn acyl_class_group(d: &Doc, x: usize, y: usize) -> Option<(usize, Vec<usize>)> {
    let order = |a: usize, b: usize| d.find_bond(a, b).map(|k| d.bonds[k].order);
    if order(x, y) != Some(1) || d.atoms[x].isotope != 0 {
        return None;
    }
    let a = &d.atoms[x];
    let nb: Vec<usize> = d.neighbors(x).into_iter().filter(|&z| z != y).collect();
    let end = |z: usize| d.neighbors(z).len() == 1;
    match (a.el, a.charge, &nb[..]) {
        (9, 0, []) => Some((0, vec![x])),
        (17, 0, []) => Some((1, vec![x])),
        (35, 0, []) => Some((2, vec![x])),
        (53, 0, []) => Some((3, vec![x])),
        (6, 0, &[n]) if d.atoms[n].el == 7 && d.atoms[n].charge == 0 && order(x, n) == Some(3) && end(n) => Some((5, vec![x, n])),
        (7, 1, &[c]) if d.atoms[c].el == 6 && d.atoms[c].charge == -1 && order(x, c) == Some(3) && end(c) => Some((6, vec![x, c])),
        (7, 0, &[m]) if order(x, m) == Some(2) => {
            let far: Vec<usize> = d.neighbors(m).into_iter().filter(|&z| z != x).collect();
            let &[t] = &far[..] else { return None };
            if order(m, t) != Some(2) || !end(t) {
                return None;
            }
            match (d.atoms[m].el, d.atoms[m].charge, d.atoms[t].el, d.atoms[t].charge) {
                (7, 1, 7, -1) => Some((4, vec![x, m, t])),
                (6, 0, 8, 0) => Some((7, vec![x, m, t])),
                (6, 0, 16, 0) => Some((8, vec![x, m, t])),
                (6, 0, 34, 0) => Some((9, vec![x, m, t])),
                (6, 0, 52, 0) => Some((10, vec![x, m, t])),
                _ => None,
            }
        }
        _ => None,
    }
}

/// Turn the hydroxy oxygen `o` into the group of class `k`.
fn put_acyl_class(d: &mut Doc, o: usize, k: usize) -> Option<()> {
    let at = |d: &Doc, n: f32| d.atoms[o].pos + egui::vec2(crate::doc::BOND_LEN * n, 0.0);
    let none = crate::doc::Stereo::None;
    match k {
        0..=3 => d.atoms[o].el = [9, 17, 35, 53][k],
        4 => {
            d.atoms[o].el = 7;
            let (p1, p2) = (at(d, 1.0), at(d, 2.0));
            let m = d.add_atom(p1, 7);
            let t = d.add_atom(p2, 7);
            d.atoms[m].charge = 1;
            d.atoms[t].charge = -1;
            d.add_bond(o, m, 2, none)?;
            d.add_bond(m, t, 2, none)?;
        }
        5 => {
            d.atoms[o].el = 6;
            let p1 = at(d, 1.0);
            let n = d.add_atom(p1, 7);
            d.add_bond(o, n, 3, none)?;
        }
        6 => {
            d.atoms[o].el = 7;
            d.atoms[o].charge = 1;
            let p1 = at(d, 1.0);
            let c = d.add_atom(p1, 6);
            d.atoms[c].charge = -1;
            d.add_bond(o, c, 3, none)?;
        }
        7..=10 => {
            d.atoms[o].el = 7;
            let (p1, p2) = (at(d, 1.0), at(d, 2.0));
            let m = d.add_atom(p1, 6);
            let t = d.add_atom(p2, [8, 16, 34, 52][k - 7]);
            d.add_bond(o, m, 2, none)?;
            d.add_bond(m, t, 2, none)?;
        }
        _ => return None,
    }
    Some(())
}

/// The class words of a name, in alphabetical order, each with its multiplier: "bromide
/// chloride", "dichloride", "isocyanide isothiocyanate".
fn acyl_class_words(classes: &[usize]) -> String {
    let mut kinds: Vec<usize> = classes.to_vec();
    kinds.sort_by_key(|&k| ACYL_CLASSES[k].0);
    kinds.dedup();
    kinds
        .iter()
        .map(|&k| {
            let n = classes.iter().filter(|&&c| c == k).count();
            format!("{}{}", ["", "", "di", "tri", "tetra", "penta", "hexa"].get(n).copied().unwrap_or(""), ACYL_CLASSES[k].0)
        })
        .collect::<Vec<_>>()
        .join(" ")
}

/// The acid groups of a structure that carry a halogen or pseudohalogen where the acid has its
/// OH: for each, the acid atom, what is double-bonded to it, the groups, and its other
/// neighbours.
struct AcylCentre {
    y: usize,
    double: Vec<usize>,
    groups: Vec<(usize, Vec<usize>)>,
    rest: Vec<usize>,
}

fn acyl_centres(d: &Doc) -> Vec<AcylCentre> {
    let order = |a: usize, b: usize| d.find_bond(a, b).map(|k| d.bonds[k].order);
    (0..d.atoms.len())
        .filter(|&y| matches!(d.atoms[y].el, 6 | 16 | 34 | 52) && d.atoms[y].charge == 0)
        .filter_map(|y| {
            let nb = d.neighbors(y);
            let double: Vec<usize> = nb.iter().copied().filter(|&z| order(y, z) == Some(2) && matches!(d.atoms[z].el, 7 | 8 | 16 | 34 | 52)).collect();
            let groups: Vec<(usize, Vec<usize>)> = nb.iter().filter(|z| !double.contains(z)).filter_map(|&z| acyl_class_group(d, z, y)).collect();
            if double.is_empty() || groups.is_empty() {
                return None;
            }
            let rest: Vec<usize> = nb.iter().copied().filter(|z| !double.contains(z) && !groups.iter().any(|g| g.1[0] == *z)).collect();
            Some(AcylCentre { y, double, groups, rest })
        })
        .collect()
}

/// Acid halides and pseudohalides (P-65.5.1 to P-65.5.3.1): the name of the acyl group and
/// then the classes as separate words in alphabetical order. "acetyl isocyanate", "benzoyl
/// azide", "butanedioyl bromide chloride", "oxalyl dichloride", "formyl bromide", "carbonyl
/// dichloride", "carbonocyanidoyl chloride", "carbamoyl isocyanate", "ethanimidoyl chloride".
/// Only when no acid, ester or anhydride is there to be senior, and only when every acid group
/// is such a halide; anything else is left to the older routines and to substitutive names.
fn acyl_class_name(d: &Doc) -> Option<String> {
    if d.fragments().len() != 1 || d.atoms.iter().any(|a| a.isotope != 0) {
        return None;
    }
    // A unit of a multiplicative name is marked with a halogen or an azido group to find its
    // locants, and is wanted by its substitutive name.
    if UNIT_LOCANTS.with(|x| x.get()) {
        return None;
    }
    let centres = acyl_centres(d);
    if centres.is_empty() {
        return None;
    }
    // An imidoyl group whose nitrogen carries a group has a configuration to cite
    // ("{chloro[(Z)-hydroxyimino]methyl}benzene"); the substitutive name keeps it.
    if centres.iter().any(|c| c.rest.len() == 1 && c.double.iter().any(|&n| d.atoms[n].el == 7 && d.neighbors(n).len() == 2)) {
        return None;
    }
    // The acids of sulfur, selenium and tellurium that hang from no carbon are named as the
    // inorganic acids are ("sulfuramidimidic bromide").
    if centres.iter().any(|c| d.atoms[c.y].el != 6 && !c.rest.iter().any(|&r| d.atoms[r].el == 6)) {
        return None;
    }
    let in_group: Vec<usize> = centres.iter().flat_map(|c| c.groups.iter().flat_map(|g| g.1.clone())).collect();
    if (0..d.atoms.len()).any(|i| d.atoms[i].charge != 0 && !in_group.contains(&i)) {
        return None;
    }
    let order = |a: usize, b: usize| d.find_bond(a, b).map(|k| d.bonds[k].order);
    // An acid, ester, anhydride or thio acid is senior, and the halide is then a prefix.
    for (y, a) in d.atoms.iter().enumerate() {
        let nb = d.neighbors(y);
        let single_os = nb.iter().any(|&z| matches!(d.atoms[z].el, 8 | 16) && order(y, z) == Some(1));
        let double_os = nb.iter().any(|&z| matches!(d.atoms[z].el, 8 | 16) && order(y, z) == Some(2) && !in_group.contains(&y));
        if (matches!(a.el, 6 | 15 | 16 | 33 | 34) && single_os && double_os) || (a.el == 5 && single_os) {
            return None;
        }
    }
    let finish = |cand: String| { let n = cited_descriptors(&cand); checked_class_name(d, cand, n) };
    // Carbonic acid's own halides: both of its OH groups replaced, nothing else on the carbon.
    if let [c] = &centres[..] {
        let whole = 1 + c.double.len() + c.groups.iter().map(|g| g.1.len()).sum::<usize>();
        let top = c.double[0];
        let imino_tail: Vec<usize> = d.neighbors(top).into_iter().filter(|&z| z != c.y).collect();
        let stem = match (d.atoms[top].el, &imino_tail[..]) {
            (8, []) => Some(("carbonyl", "oyl")),
            (16, []) => Some(("carbonothioyl", "othioyl")),
            (34, []) => Some(("carbonoselenoyl", "oselenoyl")),
            (52, []) => Some(("carbonotelluroyl", "otelluroyl")),
            (7, []) => Some(("carbonimidoyl", "imidoyl")),
            (7, &[n]) if d.atoms[n].el == 7 && d.neighbors(n).len() == 1 && order(top, n) == Some(1) => Some(("carbonohydrazonoyl", "ohydrazonoyl")),
            _ => None,
        };
        if d.atoms[c.y].el == 6 && c.double.len() == 1 && c.groups.len() == 2 && c.rest.is_empty() && whole + imino_tail.len() == d.atoms.len() {
            let (stem, tail) = stem?;
            let ks: Vec<usize> = c.groups.iter().map(|g| g.0).collect();
            let halides = ks.iter().filter(|&&k| k < 4).count();
            if halides == 1 {
                // A halogen and a pseudohalogen: the pseudohalogen goes into the acid's name.
                let (hal, pseudo) = if ks[0] < 4 { (ks[0], ks[1]) } else { (ks[1], ks[0]) };
                let infix = ACYL_CLASSES[pseudo].1;
                let front = if infix.starts_with(['a', 'i']) { "carbon" } else { "carbono" };
                return finish(format!("{front}{infix}{tail} {}", ACYL_CLASSES[hal].0));
            }
            return finish(format!("{stem} {}", acyl_class_words(&ks)));
        }
    }
    // The acid: an OH where each group was.
    let mut s = d.clone();
    let mut classes: Vec<usize> = Vec::new();
    let mut gone: Vec<usize> = Vec::new();
    for c in &centres {
        let [(k, atoms)] = &c.groups[..] else { return None };
        s.atoms[atoms[0]].el = 8;
        s.atoms[atoms[0]].charge = 0;
        gone.extend(&atoms[1..]);
        classes.push(*k);
    }
    s.remove_atoms(&gone.iter().copied().collect());
    let kept: Vec<usize> = (0..d.atoms.len()).filter(|i| !gone.contains(i)).collect();
    let name = name_part(d, &s, &kept)?;
    let base = ["O-", "S-", "Se-", "Te-"].iter().find_map(|m| name.strip_suffix(&format!(" {m}acid"))).or_else(|| name.strip_suffix(" acid"))?;
    let (stem, n) = acyl_stem(base)?;
    if n != centres.len() {
        return None;
    }
    // Carbamic acid gives "carbamoyl" with a pseudohalogen only; its halides are named as
    // amides of the halogen acid ("carbonochloridic amide").
    if stem.ends_with("carbamoyl") && classes.iter().any(|&k| k < 4) {
        return None;
    }
    finish(format!("{stem} {}", acyl_class_words(&classes)))
}

/// The esters of cyanic acid and its analogues: the class word, the element that links, and
/// the group written from its far end.
const CYANATES: [(&str, u8, &str); 4] = [("cyanate", 8, "N#CO"), ("thiocyanate", 16, "N#CS"), ("selenocyanate", 34, "N#C[Se]"), ("tellurocyanate", 52, "N#C[Te]")];

/// Esters of cyanic acid and its chalcogen analogues on a hydrocarbon group
/// (P-65.6.3.3.7.2): "propan-2-yl thiocyanate", "phenyl cyanate". With anything else in the
/// compound the group stays a prefix.
fn cyanate_ester_name(d: &Doc) -> Option<String> {
    if d.fragments().len() != 1 || d.atoms.iter().any(|a| a.charge != 0 || a.isotope != 0 || a.radical != 0) || UNIT_LOCANTS.with(|x| x.get()) {
        return None;
    }
    let order = |a: usize, b: usize| d.find_bond(a, b).map(|k| d.bonds[k].order);
    let sites: Vec<(usize, usize, usize, usize)> = (0..d.atoms.len())
        .filter(|&y| CYANATES.iter().any(|c| c.1 == d.atoms[y].el))
        .filter_map(|y| {
            let nb = d.neighbors(y);
            let [a, b] = nb[..] else { return None };
            let cyano = |c: usize| d.atoms[c].el == 6 && order(y, c) == Some(1) && d.neighbors(c).len() == 2 && d.neighbors(c).iter().any(|&n| d.atoms[n].el == 7 && order(c, n) == Some(3) && d.neighbors(n).len() == 1);
            let (c, r) = if cyano(a) { (a, b) } else if cyano(b) { (b, a) } else { return None };
            let n = d.neighbors(c).into_iter().find(|&n| n != y)?;
            (d.atoms[r].el == 6 && order(y, r) == Some(1)).then_some((y, c, n, r))
        })
        .collect();
    let [(y, c, n, r)] = sites[..] else { return None };
    if (0..d.atoms.len()).any(|i| ![y, c, n].contains(&i) && !matches!(d.atoms[i].el, 6 | 9 | 17 | 35 | 53)) {
        return None;
    }
    let (_, side) = sides_of(d, y, r)?;
    let mut g = d.extract(&crate::doc::Selection { atoms: side.iter().copied().collect(), ..Default::default() });
    g.atoms[side.iter().filter(|&&i| i < r).count()].radical = 1;
    let alkyl = name_part(d, &g, &side).filter(|g| g.ends_with("yl") && !g.contains(' '))?;
    let cand = format!("{alkyl} {}", CYANATES.iter().find(|x| x.1 == d.atoms[y].el)?.0);
    checked_class_name(d, cand, cited_descriptors(&alkyl))
}

/// A name of the older functional class kind, a group and then a halide or pseudohalide class:
/// "methyl isocyanate", "benzyl cyanide", "ethyl bromide", "phenyl isothiocyanate". Read only;
/// such compounds are named substitutively.
fn read_alkyl_class(name: &str) -> Option<String> {
    let (head, tail) = name.split_once(' ')?;
    let front = match ACYL_CLASSES.iter().position(|c| c.0 == tail) {
        Some(k) => ["F", "Cl", "Br", "I", "[N-]=[N+]=N", "N#C", "[C-]#[N+]", "O=C=N", "S=C=N", "[Se]=C=N", "[Te]=C=N"][k],
        // The esters of cyanic acid and its chalcogen analogues (P-65.6.3.3.7.2).
        None => CYANATES.iter().find(|c| c.0 == tail)?.2,
    };
    if !head.ends_with("yl") {
        return None;
    }
    let group = substituent_whole(strip_paren(head), 0)?;
    let smi = format!("{front}{group}");
    formats::parse_smiles(&smi).ok().map(|d| formats::write_smiles(&d))
}

/// The acyl group of an acid's name without its " acid", and how many acid groups the name
/// expresses: "butanedioic" gives ("butanedioyl", 2).
fn acyl_stem(base: &str) -> Option<(String, usize)> {
    let count = |before: &str| [("tetra", 4), ("tri", 3), ("di", 2)].iter().find(|m| before.ends_with(m.0)).map_or(1, |m| m.1);
    if base == "ethanedioic" || base == "oxalic" {
        return Some(("oxalyl".to_string(), 2));
    }
    if base == "amino(oxo)acetic" || base == "oxamic" {
        return Some(("oxamoyl".to_string(), 1));
    }
    if let Some(b) = base.strip_suffix("carbamic") {
        return Some((format!("{b}carbamoyl"), 1));
    }
    if let Some(b) = base.strip_suffix("carboxylic") {
        Some((format!("{b}carbonyl"), count(b)))
    } else if let Some(b) = base.strip_suffix("sulfonic") {
        Some((format!("{b}sulfonyl"), count(b)))
    } else if let Some((b, word)) = CHALC_ACIDS.iter().find_map(|w| base.strip_suffix(w).map(|b| (b, *w))) {
        Some((format!("{b}{}yl", w_stem(word)), count(b)))
    } else if let Some(b) = base.strip_suffix("imidic") {
        Some((format!("{b}imidoyl"), count(b.strip_suffix("carbox").unwrap_or(b))))
    } else if let Some(b) = base.strip_suffix("oic") {
        Some((format!("{b}oyl"), count(b)))
    } else if base.ends_with("acetic") || base.ends_with("formic") {
        Some((format!("{}yl", &base[..base.len() - 2]), 1))
    } else {
        None
    }
}

/// The reverse of `acyl_class_name`.
fn read_acyl_class(name: &str) -> Option<String> {
    // The class words at the end, each with its multiplier.
    let mut words: Vec<&str> = name.split(' ').collect();
    let mut classes: Vec<usize> = Vec::new();
    while words.len() > 1 {
        let w = words[words.len() - 1];
        let Some((k, n)) = ACYL_CLASSES.iter().enumerate().find_map(|(k, c)| {
            let m = w.strip_suffix(c.0)?;
            ["", "di", "tri", "tetra", "penta", "hexa"].iter().position(|x| *x == m).map(|i| (k, i + 1))
        }) else {
            break;
        };
        // "di" is 2 and so on; the bare word is 1.
        for _ in 0..n {
            classes.insert(0, k);
        }
        words.pop();
    }
    if classes.is_empty() || words.len() != 1 {
        return None;
    }
    let head = words[0];
    let group = |k: usize| -> &'static str {
        ["F", "Cl", "Br", "I", "N=[N+]=[N-]", "C#N", "[N+]#[C-]", "N=C=O", "N=C=S", "N=C=[Se]", "N=C=[Te]"][k]
    };
    // Carbonic acid's own: "carbonyl dichloride", "carbonimidoyl dicyanide".
    let carbonic = [("carbonyl", "=O"), ("carbonothioyl", "=S"), ("carbonoselenoyl", "=[Se]"), ("carbonotelluroyl", "=[Te]"), ("carbonimidoyl", "=N"), ("carbonohydrazonoyl", "=NN")];
    if let Some(c) = carbonic.iter().find(|c| c.0 == head) {
        let [a, b] = classes[..] else { return None };
        return Some(format!("C({})({})({})", c.1, group(a), group(b)));
    }
    // "carbonocyanidoyl chloride", "carbonazidoyl fluoride".
    for (tail, dbl) in [("othioyl", "=S"), ("oyl", "=O")] {
        let Some(front) = head.strip_suffix(tail) else { continue };
        let Some(infix) = front.strip_prefix("carbono").or_else(|| front.strip_prefix("carbon")) else { continue };
        let Some(pseudo) = ACYL_CLASSES.iter().position(|c| c.1 == infix).filter(|&k| k >= 4) else { continue };
        let [hal] = classes[..] else { return None };
        return (hal < 4).then(|| format!("C({dbl})({})({})", group(pseudo), group(hal)));
    }
    let acid = if head == "oxalyl" {
        "ethanedioic acid".to_string()
    } else if head == "oxamoyl" {
        "amino(oxo)acetic acid".to_string()
    } else if let Some(b) = head.strip_suffix("carbamoyl") {
        format!("{b}carbamic acid")
    } else if let Some(b) = head.strip_suffix("imidoyl") {
        format!("{b}imidic acid")
    } else {
        acid_of_acyl(head)?
    };
    let smi = name_to_smiles(&acid).or_else(|| {
        let a = acid.strip_suffix(" acid")?;
        ["thioic", "selenoic", "telluroic"].iter().any(|w| a.ends_with(w)).then(|| name_to_smiles(&format!("{a} O-acid")))?
    })?;
    let mut d = formats::parse_smiles(&smi).ok()?;
    let order = |d: &Doc, a: usize, b: usize| d.find_bond(a, b).map(|k| d.bonds[k].order);
    // The OH atoms of the acid groups.
    let os: Vec<usize> = (0..d.atoms.len())
        .filter(|&o| d.atoms[o].el == 8 && d.atoms[o].charge == 0 && d.neighbors(o).len() == 1)
        .filter(|&o| {
            let y = d.neighbors(o)[0];
            order(&d, o, y) == Some(1)
                && matches!(d.atoms[y].el, 6 | 16 | 34 | 52)
                && d.neighbors(y).iter().any(|&z| order(&d, y, z) == Some(2) && matches!(d.atoms[z].el, 7 | 8 | 16 | 34 | 52))
        })
        .collect();
    if os.len() != classes.len() {
        return None;
    }
    for (&o, &k) in os.iter().zip(&classes) {
        put_acyl_class(&mut d, o, k)?;
    }
    Some(formats::write_smiles(&d))
}

/// The ester groups of a structure: for each, the carbonyl carbon, the oxygen that links it,
/// and the atom on the alcohol's side.
fn ester_links(d: &Doc) -> Vec<(usize, usize, usize)> {
    let order = |a: usize, b: usize| d.find_bond(a, b).map(|k| d.bonds[k].order);
    (0..d.atoms.len())
        .filter(|&c| d.atoms[c].el == 6 && d.atoms[c].charge == 0)
        .filter_map(|c| {
            let nb = d.neighbors(c);
            if !nb.iter().any(|&o| d.atoms[o].el == 8 && order(c, o) == Some(2) && d.neighbors(o).len() == 1) {
                return None;
            }
            let links: Vec<usize> = nb.iter().copied().filter(|&o| d.atoms[o].el == 8 && order(c, o) == Some(1) && d.neighbors(o).len() == 2 && d.atoms[o].charge == 0).collect();
            let [o] = links[..] else { return None };
            let x = d.neighbors(o).into_iter().find(|&x| x != c)?;
            (d.atoms[x].el == 6 && order(o, x) == Some(1)).then_some((c, o, x))
        })
        .collect()
}

/// Esters of a diol or polyol with one acid (P-65.6.3.2.2): the group of the alcohol with all
/// its attachments, then the acid's anion with its number. "ethane-1,2-diyl diacetate",
/// "propane-1,2,3-triyl triacetate", "propane-1,3-diyl bis(chloroacetate)", "1,4-phenylene
/// diacetate", "ethane-1,1-diyl dibutanoate".
fn polyol_ester_name(d: &Doc) -> Option<String> {
    if d.fragments().len() != 1 || d.atoms.len() > 120 || d.atoms.iter().any(|a| a.charge != 0 || a.isotope != 0 || a.radical != 0) || UNIT_LOCANTS.with(|x| x.get()) {
        return None;
    }
    let links = ester_links(d);
    let k = links.len();
    if !(2..=6).contains(&k) {
        return None;
    }
    // Cut each ester between its oxygen and the alcohol's atom: the acids and the rest.
    // (Worked out here: taking a bond out of the drawing would also drop an atom left alone.)
    let frags: Vec<Vec<usize>> = {
        let mut seen = vec![false; d.atoms.len()];
        let mut out = Vec::new();
        for s0 in 0..d.atoms.len() {
            if seen[s0] {
                continue;
            }
            let mut f = vec![s0];
            seen[s0] = true;
            let mut at = 0;
            while at < f.len() {
                let i = f[at];
                at += 1;
                for j in d.neighbors(i) {
                    if !seen[j] && !links.iter().any(|l| (l.1 == i && l.2 == j) || (l.1 == j && l.2 == i)) {
                        seen[j] = true;
                        f.push(j);
                    }
                }
            }
            f.sort();
            out.push(f);
        }
        out
    };
    if frags.len() != k + 1 {
        return None;
    }
    let core = frags.iter().find(|f| links.iter().all(|l| f.contains(&l.2)))?;
    if links.iter().any(|l| core.contains(&l.0)) {
        return None;
    }
    // A hydrocarbon or halo hydrocarbon group only (asked first: naming the parts is the costly
    // step, and the acetates of a sugar come here too).
    if core.iter().any(|&i| !matches!(d.atoms[i].el, 6 | 9 | 17 | 35 | 53)) {
        return None;
    }
    let part = |f: &Vec<usize>| d.extract(&crate::doc::Selection { atoms: f.iter().copied().collect(), ..Default::default() });
    // One acid, the same in every group, and a plain one: nothing in it that is an acid or an
    // ester itself.
    let mut acid: Option<String> = None;
    for f in frags.iter().filter(|f| !std::ptr::eq(*f, core)) {
        if links.iter().filter(|l| f.contains(&l.0)).count() != 1 {
            return None;
        }
        let n = name_part(d, &part(f), f)?;
        if acid.as_ref().is_some_and(|a| *a != n) {
            return None;
        }
        acid = Some(n);
    }
    let acid = acid?;
    let stem = acid.strip_suffix("ic acid").filter(|s| s.ends_with("o") || s.ends_with("acet") || s.ends_with("form") || s.ends_with("carboxyl"))?;
    if stem.contains(' ') {
        return None;
    }
    let ate = format!("{stem}ate");
    // The alcohol's part as a group with all its free valences.
    let mut group = part(core);
    let place = |a: usize| core.iter().filter(|&&i| i < a).count();
    for &(_, _, x) in &links {
        let i = place(x);
        group.atoms[i].radical += 1;
    }
    let whole_word = name_part(d, &group, core)?;
    let (cited, word) = split_descriptors(&whole_word);
    let mut cited = cited.to_string();
    // A group with several free valences is named without its centres' descriptors; they are
    // those of the alcohol, where its name numbers the atoms the same way ("butane-2,3-diol").
    let inside = { let x = descs(d); x.centres.keys().filter(|a| core.contains(a)).count() + x.bonds.keys().filter(|b| core.contains(&b.0) && core.contains(&b.1)).count() };
    if cited_descriptors(&cited) < inside {
        let mut with_o: Vec<usize> = core.iter().copied().chain(links.iter().map(|l| l.1)).collect();
        with_o.sort();
        let alcohol = name_part(d, &part(&with_o), &with_o)?;
        let (c2, rest) = split_descriptors(&alcohol);
        if word.strip_suffix("yl").map(|w| format!("{w}ol")).as_deref() != Some(rest) {
            return None;
        }
        cited = c2.to_string();
    }
    let mut word = word.to_string();
    // The forms a name uses for such a group as a prefix: "1,4-phenylene", "methylene",
    // "ethane-1,1-diyl".
    if let Some(locs) = word.strip_prefix("benzene-").and_then(|r| r.strip_suffix("-diyl")) {
        word = format!("{locs}-phenylene");
    } else if word == "methylidene" {
        word = "methylene".to_string();
    } else if let Some(body) = word.strip_suffix("ylidene") {
        word = match body.rsplit_once("-") {
            Some((chain, loc)) if loc.chars().all(|c| c.is_ascii_digit()) && !chain.contains('-') => format!("{chain}e-{loc},{loc}-diyl"),
            None if body.chars().all(|c| c.is_ascii_lowercase()) => format!("{body}ane-1,1-diyl"),
            _ => return None,
        };
    }
    // A hydrocarbon or halo hydrocarbon group only: one with a group of its own ("2-hydroxy…")
    // or made of several parts keeps the name by prefixes.
    if core.iter().any(|&i| !matches!(d.atoms[i].el, 6 | 9 | 17 | 35 | 53)) || word.contains(['(', '[']) {
        return None;
    }
    // A substituted benzene ring would need its numbers turned round for "phenylene".
    if word.contains("benzene-") {
        return None;
    }
    if !(word.ends_with("yl") || word.ends_with("ylene")) || word.contains("ylidene") || word.contains(' ') {
        return None;
    }
    let cand = format!("{cited}{word} {}", crate::salts::multiplied_anion(&ate, k));
    checked_class_name(d, cand, k * cited_descriptors(&acid) + cited_descriptors(&cited))
}

/// The reverse of `polyol_ester_name`.
fn read_polyol_ester(name: &str) -> Option<String> {
    let (head, tail) = name.rsplit_once(' ')?;
    if head.contains(' ') {
        return None;
    }
    let (k, ate) = crate::salts::counted_anion(tail)?;
    let acid_smi = name_to_smiles(&format!("{}ic acid", ate.strip_suffix("ate")?))?;
    let acid = formats::parse_smiles(&acid_smi).ok()?;
    let order = |d: &Doc, a: usize, b: usize| d.find_bond(a, b).map(|k| d.bonds[k].order);
    let ohs: Vec<usize> = (0..acid.atoms.len())
        .filter(|&o| acid.atoms[o].el == 8 && acid.atoms[o].charge == 0 && acid.neighbors(o).len() == 1)
        .filter(|&o| {
            let c = acid.neighbors(o)[0];
            order(&acid, o, c) == Some(1) && acid.atoms[c].el == 6 && acid.neighbors(c).iter().any(|&z| acid.atoms[z].el == 8 && order(&acid, c, z) == Some(2))
        })
        .collect();
    let [oh] = ohs[..] else { return None };
    // The group, in the spelling the radical reader takes.
    let word = if let Some(locs) = head.strip_suffix("-phenylene") {
        format!("benzene-{locs}-diyl")
    } else if head == "methylene" {
        "methylidene".to_string()
    } else if let Some((chain, locs)) = head.strip_suffix("-diyl").and_then(|h| h.rsplit_once('-')).filter(|(_, l)| l.split_once(',').is_some_and(|(a, b)| a == b)) {
        format!("{}-{}-ylidene", chain.strip_suffix('e').unwrap_or(chain), locs.split(',').next()?)
    } else {
        head.to_string()
    };
    if !(word.ends_with("yl") || word.ends_with("ylidene")) {
        return None;
    }
    let mut d = formats::parse_smiles(&name_to_smiles(&word)?).ok()?;
    let sites: Vec<(usize, u8)> = (0..d.atoms.len()).filter(|&i| d.atoms[i].radical > 0).map(|i| (i, d.atoms[i].radical)).collect();
    if sites.iter().map(|s| s.1 as u32).sum::<u32>() != k || d.atoms.iter().any(|a| a.charge != 0) {
        return None;
    }
    for (i, n) in sites {
        d.atoms[i].radical = 0;
        for _ in 0..n {
            let base = d.atoms.len();
            d.merge(&acid, egui::vec2(0.0, 0.0));
            d.add_bond(i, base + oh, 1, crate::doc::Stereo::None)?;
        }
    }
    Some(formats::write_smiles(&d))
}

/// The atoms on each side of the bond a–b, when taking it away parts the structure in two.
fn sides_of(d: &Doc, a: usize, b: usize) -> Option<(Vec<usize>, Vec<usize>)> {
    let walk = |from: usize, not: usize| -> Vec<usize> {
        let mut seen = vec![false; d.atoms.len()];
        let mut f = vec![from];
        seen[from] = true;
        let mut at = 0;
        while at < f.len() {
            let i = f[at];
            at += 1;
            for j in d.neighbors(i) {
                if !seen[j] && !(i == from && j == not) {
                    seen[j] = true;
                    f.push(j);
                }
            }
        }
        f.sort();
        f
    };
    let (fa, fb) = (walk(a, b), walk(b, a));
    (!fa.contains(&b) && !fb.contains(&a)).then_some((fa, fb))
}

/// Esters of the acids made by functional replacement (P-65.6.3.3.7): imidic, hydrazonic and
/// imidothioic acids, thioic O-acids and dithioic acids. "methyl ethanimidate", "ethyl
/// propanehydrazonate", "methyl benzenecarboximidothioate", "O-ethyl propanethioate", "methyl
/// propane(dithioate)". One such group, and no acid or ester besides.
fn replaced_ester_name(d: &Doc) -> Option<String> {
    if d.fragments().len() != 1 || d.atoms.len() > 120 || d.atoms.iter().any(|a| a.charge != 0 || a.isotope != 0 || a.radical != 0) || UNIT_LOCANTS.with(|x| x.get()) {
        return None;
    }
    let order = |a: usize, b: usize| d.find_bond(a, b).map(|k| d.bonds[k].order);
    let sites: Vec<(usize, usize, usize)> = (0..d.atoms.len())
        .filter(|&c| d.atoms[c].el == 6)
        .filter_map(|c| {
            let nb = d.neighbors(c);
            // The atom in place of the acid's =O: =NH, =N–NH₂ or =S.
            let x = *nb.iter().find(|&&x| order(c, x) == Some(2))?;
            let plain = match d.atoms[x].el {
                16 => d.neighbors(x).len() == 1,
                7 => d.neighbors(x).iter().all(|&z| z == c || (d.atoms[z].el == 7 && d.neighbors(z).len() == 1 && order(x, z) == Some(1))),
                _ => false,
            };
            if !plain {
                return None;
            }
            let ys: Vec<usize> = nb.iter().copied().filter(|&y| matches!(d.atoms[y].el, 8 | 16) && order(c, y) == Some(1)).collect();
            let [y] = ys[..] else { return None };
            let far: Vec<usize> = d.neighbors(y).into_iter().filter(|&r| r != c).collect();
            let [r] = far[..] else { return None };
            (d.atoms[r].el == 6 && order(y, r) == Some(1) && nb.iter().all(|&z| z == x || z == y || d.atoms[z].el == 6)).then_some((c, y, r))
        })
        .collect();
    let [(c, y, r)] = sites[..] else { return None };
    // No ordinary acid or ester besides: those are senior or share the name.
    if (0..d.atoms.len()).any(|i| i != c && matches!(d.atoms[i].el, 6 | 15 | 16) && d.neighbors(i).iter().any(|&z| matches!(d.atoms[z].el, 8 | 16) && order(i, z) == Some(2)) && d.neighbors(i).iter().any(|&z| matches!(d.atoms[z].el, 8 | 16) && order(i, z) == Some(1))) {
        return None;
    }
    let (acid_side, group_side) = sides_of(d, y, r)?;
    let part = |f: &Vec<usize>| d.extract(&crate::doc::Selection { atoms: f.iter().copied().collect(), ..Default::default() });
    let acid = name_part(d, &part(&acid_side), &acid_side)?;
    let mut group = part(&group_side);
    let at = group_side.iter().filter(|&&i| i < r).count();
    group.atoms[at].radical = 1;
    let alkyl = name_part(d, &group, &group_side).filter(|g| g.ends_with("yl") && !g.contains(' '))?;
    let cand = if let Some(base) = acid.strip_suffix("ic O-acid") {
        // After the letter a group with locants of its own is enclosed: "O-(propan-2-yl)".
        if alkyl.contains(|ch: char| ch == '-' || ch.is_ascii_digit()) {
            format!("O-{} {base}ate", enclosed(&alkyl))
        } else {
            format!("O-{alkyl} {base}ate")
        }
    } else if let Some(base) = acid.strip_suffix("(dithioic acid)") {
        format!("{alkyl} {base}(dithioate)")
    } else if let Some(base) = ["imidic acid", "hydrazonic acid", "imidothioic acid", "carbodithioic acid"].iter().find(|e| acid.ends_with(*e)).and_then(|_| acid.strip_suffix("ic acid")) {
        format!("{alkyl} {base}ate")
    } else {
        return None;
    };
    checked_class_name(d, cand, cited_descriptors(&acid) + cited_descriptors(&alkyl))
}

/// Esters of carbamimidic and carbamimidothioic acid (P-66.1.6.1.2, P-66.1.6.1.3.2): "ethyl
/// N-phenylcarbamimidate", "ethyl N,N-dimethylcarbamimidothioate". N is the amino nitrogen and
/// N′ the imino one. Hydrocarbon groups only.
fn carbamimidate_name(d: &Doc) -> Option<String> {
    if d.fragments().len() != 1 || d.atoms.len() > 80 || d.atoms.iter().any(|a| a.charge != 0 || a.isotope != 0 || a.radical != 0) || UNIT_LOCANTS.with(|x| x.get()) {
        return None;
    }
    let order = |a: usize, b: usize| d.find_bond(a, b).map(|k| d.bonds[k].order);
    let sites: Vec<[usize; 4]> = (0..d.atoms.len())
        .filter_map(|c| {
            let nb = d.neighbors(c);
            if d.atoms[c].el != 6 || nb.len() != 3 {
                return None;
            }
            let x = *nb.iter().find(|&&x| d.atoms[x].el == 7 && order(c, x) == Some(2))?;
            let a = *nb.iter().find(|&&a| d.atoms[a].el == 7 && order(c, a) == Some(1))?;
            let y = *nb.iter().find(|&&y| matches!(d.atoms[y].el, 8 | 16) && order(c, y) == Some(1) && d.neighbors(y).len() == 2)?;
            Some([c, x, a, y])
        })
        .collect();
    let [[c, x, a, y]] = sites[..] else { return None };
    let core = [c, x, a, y];
    if (0..d.atoms.len()).any(|i| !core.contains(&i) && !matches!(d.atoms[i].el, 6 | 9 | 17 | 35 | 53)) {
        return None;
    }
    let group = |from: usize, to: usize| -> Option<String> {
        if order(from, to) != Some(1) {
            return None;
        }
        let (_, side) = sides_of(d, from, to)?;
        let mut g = d.extract(&crate::doc::Selection { atoms: side.iter().copied().collect(), ..Default::default() });
        g.atoms[side.iter().filter(|&&i| i < to).count()].radical = 1;
        name_part(d, &g, &side).filter(|g| g.ends_with("yl") && !g.contains(' '))
    };
    let alkyl = group(y, d.neighbors(y).into_iter().find(|&r| r != c)?)?;
    let mut prefixes: Vec<(String, String)> = Vec::new();
    for (loc, n) in [("N", a), ("N′", x)] {
        for r in d.neighbors(n).into_iter().filter(|&r| r != c) {
            prefixes.push((loc.to_string(), group(n, r)?));
        }
    }
    prefixes.sort_by(|p, q| alpha_cmp(&p.1, &q.1).then(p.0.cmp(&q.0)));
    let word = if d.atoms[y].el == 16 { "carbamimidothioate" } else { "carbamimidate" };
    let cand = format!("{alkyl} {}{word}", assemble_list(&prefixes, false));
    let cited = cited_descriptors(&cand);
    checked_class_name(d, cand, cited)
}

/// The reverse of `carbamimidate_name`.
fn read_carbamimidate(name: &str) -> Option<String> {
    let low = name.to_lowercase().replace(['′', '’'], "'");
    let (alkyl, tail) = low.split_once(' ')?;
    if tail.contains(' ') {
        return None;
    }
    let (head, link) = match tail.strip_suffix("carbamimidothioate") {
        Some(h) => (h, "S"),
        None => (tail.strip_suffix("carbamimidate")?, "O"),
    };
    let one = parse_prefixes(strip_paren(alkyl), 0).filter(|p| p.parent_locs.is_none() && p.list.len() == 1 && p.list[0].count == 1 && p.list[0].locs.is_empty())?;
    let (mut amino, mut imino) = (String::new(), String::new());
    if !head.is_empty() {
        let prefs = parse_prefixes(head, 0).filter(|p| p.parent_locs.is_none())?;
        for p in &prefs.list {
            if p.locs.len() != p.count {
                return None;
            }
            for l in &p.locs {
                match l.as_str() {
                    "N" => amino.push_str(&format!("({})", p.smiles)),
                    "N'" => imino.push_str(&format!("({})", p.smiles)),
                    _ => return None,
                }
            }
        }
    }
    Some(format!("N{amino}C(=N{imino}){link}({})", one.list[0].smiles))
}

/// The reverse of `replaced_ester_name`.
fn read_replaced_ester(name: &str) -> Option<String> {
    let (alkyl, tail) = name.split_once(' ')?;
    if tail.contains(' ') {
        return None;
    }
    let (alkyl, acid) = if let Some(a) = alkyl.strip_prefix("O-").or_else(|| alkyl.strip_prefix("o-")).filter(|_| tail.ends_with("thioate") && !tail.ends_with("dithioate")) {
        (a, format!("{}ic O-acid", tail.strip_suffix("ate")?))
    } else if let Some(base) = tail.strip_suffix("(dithioate)") {
        (alkyl, format!("{base}dithioic acid"))
    } else if ["imidate", "hydrazonate", "imidothioate", "dithioate"].iter().any(|e| tail.ends_with(e)) {
        (alkyl, format!("{}ic acid", tail.strip_suffix("ate")?))
    } else {
        return None;
    };
    let alkyl = alkyl.strip_prefix('[').and_then(|a| a.strip_suffix(']')).or_else(|| alkyl.strip_prefix('{').and_then(|a| a.strip_suffix('}'))).unwrap_or(alkyl);
    let alkyl = strip_paren(alkyl);
    if alkyl.is_empty() || !alkyl.ends_with("yl") {
        return None;
    }
    let mut d = formats::parse_smiles(&name_to_smiles(&acid)?).ok()?;
    let order = |d: &Doc, a: usize, b: usize| d.find_bond(a, b).map(|k| d.bonds[k].order);
    // The acid's hydrogen: on the O or S joined by a single bond to the carbon of the group.
    let hs: Vec<usize> = (0..d.atoms.len())
        .filter(|&y| matches!(d.atoms[y].el, 8 | 16) && d.atoms[y].charge == 0 && d.neighbors(y).len() == 1)
        .filter(|&y| {
            let c = d.neighbors(y)[0];
            order(&d, y, c) == Some(1) && d.atoms[c].el == 6 && d.neighbors(c).iter().any(|&x| matches!(d.atoms[x].el, 7 | 16) && order(&d, c, x) == Some(2))
        })
        .collect();
    let [y] = hs[..] else { return None };
    let group = formats::parse_smiles(&name_to_smiles(alkyl)?).ok()?;
    let sites: Vec<usize> = (0..group.atoms.len()).filter(|&i| group.atoms[i].radical > 0).collect();
    let [at] = sites[..] else { return None };
    if group.atoms[at].radical != 1 {
        return None;
    }
    let base = d.atoms.len();
    d.merge(&group, egui::vec2(0.0, 0.0));
    d.atoms[base + at].radical = 0;
    d.add_bond(y, base + at, 1, crate::doc::Stereo::None)?;
    Some(formats::write_smiles(&d))
}

/// Esters of an acid with a multiplicative name (P-65.6.3.2.3, P-15.3): "dimethyl
/// 3,3′-oxydibenzoate", "ethyl methyl 3,3′-oxydibenzoate". Every acid group an ester.
fn assembly_ester_name(d: &Doc) -> Option<String> {
    if d.fragments().len() != 1 || d.atoms.len() > 150 || d.atoms.iter().any(|a| a.charge != 0 || a.isotope != 0 || a.radical != 0) || UNIT_LOCANTS.with(|x| x.get()) {
        return None;
    }
    let links = ester_links(d);
    if !(2..=4).contains(&links.len()) {
        return None;
    }
    let part = |f: &Vec<usize>| d.extract(&crate::doc::Selection { atoms: f.iter().copied().collect(), ..Default::default() });
    // The alkyl groups, each one cut away whole; what is left is the acid.
    let mut gone: HashSet<usize> = HashSet::new();
    let mut alkyls: Vec<String> = Vec::new();
    for &(_, o, x) in &links {
        let (_, side) = sides_of(d, o, x)?;
        if side.iter().any(|i| gone.contains(i)) || links.iter().any(|l| side.contains(&l.0)) {
            return None;
        }
        let mut g = part(&side);
        g.atoms[side.iter().filter(|&&i| i < x).count()].radical = 1;
        alkyls.push(name_part(d, &g, &side).filter(|g| g.ends_with("yl") && !g.contains(' '))?);
        gone.extend(side);
    }
    let mut acid = d.clone();
    acid.remove_atoms(&gone);
    let kept: Vec<usize> = (0..d.atoms.len()).filter(|i| !gone.contains(i)).collect();
    let name = name_part(d, &acid, &kept)?;
    // Every acid group in the suffix: with one of them a "carboxy" prefix the name would
    // call that one a free acid.
    let stem = name.strip_suffix("ic acid").filter(|s| s.contains('′') && !s.contains(' ') && !s.contains("carboxy"))?;
    let mut kinds = alkyls.clone();
    kinds.sort_by_key(|k| (split_descriptors(k).1.to_string(), k.clone()));
    kinds.dedup();
    let words: Vec<String> = kinds
        .iter()
        .map(|k| {
            let n = alkyls.iter().filter(|a| *a == k).count();
            let simple = k.chars().all(|c| c.is_ascii_lowercase());
            match (n, simple) {
                (1, _) => k.clone(),
                (n, true) => format!("{}{k}", ["", "", "di", "tri", "tetra"][n]),
                (n, false) => format!("{}{}", mult_enclosed(n, k), enclosed(k)),
            }
        })
        .collect();
    let cand = format!("{} {stem}ate", words.join(" "));
    checked_class_name(d, cand, cited_descriptors(&name) + alkyls.iter().map(|a| cited_descriptors(a)).sum::<usize>())
}

/// The reverse of `assembly_ester_name`: the groups go on the acid groups in the order the
/// name gives both.
fn read_assembly_ester(name: &str) -> Option<String> {
    let (head, last) = name.rsplit_once(' ')?;
    if !last.contains('′') || !last.ends_with("ate") {
        return None;
    }
    let mut groups: Vec<Doc> = Vec::new();
    for w in head.split(' ') {
        let one = |w: &str| name_to_smiles(strip_paren(w)).and_then(|s| formats::parse_smiles(&s).ok()).filter(|g| g.atoms.iter().map(|a| a.radical as u32).sum::<u32>() == 1);
        if let Some(g) = one(w) {
            groups.push(g);
            continue;
        }
        let (n, inner) = [("bis", 2usize), ("tris", 3), ("tetrakis", 4)]
            .iter()
            .find_map(|(p, n)| w.strip_prefix(p).filter(|r| (r.starts_with('(') && r.ends_with(')')) || (r.starts_with('[') && r.ends_with(']'))).map(|r| (*n, &r[1..r.len() - 1])))
            .or_else(|| [("di", 2usize), ("tri", 3), ("tetra", 4)].iter().find_map(|(p, n)| w.strip_prefix(p).map(|r| (*n, r))))?;
        let g = one(inner)?;
        groups.extend(std::iter::repeat_n(g, n));
    }
    let mut d = formats::parse_smiles(&name_to_smiles(&format!("{}ic acid", last.strip_suffix("ate")?))?).ok()?;
    let order = |d: &Doc, a: usize, b: usize| d.find_bond(a, b).map(|k| d.bonds[k].order);
    let ohs: Vec<usize> = (0..d.atoms.len())
        .filter(|&o| d.atoms[o].el == 8 && d.atoms[o].charge == 0 && d.neighbors(o).len() == 1)
        .filter(|&o| {
            let c = d.neighbors(o)[0];
            order(&d, o, c) == Some(1) && d.atoms[c].el == 6 && d.neighbors(c).iter().any(|&z| d.atoms[z].el == 8 && order(&d, c, z) == Some(2))
        })
        .collect();
    if ohs.len() != groups.len() {
        return None;
    }
    for (o, g) in ohs.into_iter().zip(groups) {
        let at = (0..g.atoms.len()).find(|&i| g.atoms[i].radical == 1)?;
        let base = d.atoms.len();
        d.merge(&g, egui::vec2(0.0, 0.0));
        d.atoms[base + at].radical = 0;
        d.add_bond(o, base + at, 1, crate::doc::Stereo::None)?;
    }
    Some(formats::write_smiles(&d))
}

/// Sulfonimidamides and sulfonimidates, R–S(=O)(=N–R′)–NR″₂ and –OR″ (P-66.1.1.4.5):
/// named from the sulfonamide or sulfonate with O for the =N–R′, its suffix then
/// "sulfonimidamide" / "sulfonimidate" and the group on the imine N cited as N′ (amides) or N
/// (esters): "4-fluoro-N-methyl-N′-(triphenylmethyl)benzene-1-sulfonimidamide",
/// "1H-benzotriazol-1-yl N-(triphenylmethyl)-4-cyanobenzene-1-sulfonimidate".
fn sulfonimidic_name(d: &Doc) -> Option<String> {
    if d.fragments().len() != 1 || d.atoms.iter().any(|a| a.charge != 0 || a.isotope != 0) {
        return None;
    }
    let order = |a: usize, b: usize| d.find_bond(a, b).map(|k| d.bonds[k].order);
    let ring: std::collections::HashSet<usize> = crate::chem::sssr(d).into_iter().flatten().collect();
    let centres: Vec<(usize, usize, usize, usize)> = (0..d.atoms.len())
        .filter(|&i| d.atoms[i].el == 16 && !ring.contains(&i) && d.neighbors(i).len() == 4)
        .filter_map(|i| {
            let nb = d.neighbors(i);
            let o = *nb.iter().find(|&&x| d.atoms[x].el == 8 && order(i, x) == Some(2) && d.neighbors(x).len() == 1)?;
            let n = *nb.iter().find(|&&x| d.atoms[x].el == 7 && order(i, x) == Some(2) && !ring.contains(&x))?;
            let c = *nb.iter().find(|&&x| d.atoms[x].el == 6 && order(i, x) == Some(1))?;
            let y = *nb.iter().find(|&&x| x != c && matches!(d.atoms[x].el, 7 | 8) && order(i, x) == Some(1))?;
            Some((i, o, n, y))
        })
        .collect();
    let [(sx, _, n, y)] = centres[..] else { return None };
    if d.neighbors(n).len() > 2 {
        return None;
    }
    // An acyl group on the imine N makes the compound an amide, which is senior:
    // "N-[anilino(4-methylphenyl)oxo-λ⁶-sulfanylidene]benzamide".
    if d.neighbors(n).into_iter().any(|x| x != sx && d.atoms[x].el == 6 && d.neighbors(x).iter().any(|&o| d.atoms[o].el == 8 && order(x, o) == Some(2))) {
        return None;
    }
    // The group on the imine N, as a prefix: from "N-R′-methanesulfonamide".
    let r_atom = d.neighbors(n).into_iter().find(|&x| x != sx);
    let mut cut = d.clone();
    let mut drop: std::collections::HashSet<usize> = std::collections::HashSet::new();
    if let Some(r) = r_atom {
        let mut st = vec![r];
        while let Some(x) = st.pop() {
            if x == n || !drop.insert(x) {
                continue;
            }
            st.extend(d.neighbors(x));
        }
        if drop.contains(&sx) {
            return None;
        }
    }
    let prefix = match r_atom {
        Some(r) => {
            let mut t = crate::formats::parse_smiles("CS(=O)(=O)N").ok()?;
            let base = t.atoms.len();
            let keep: Vec<usize> = drop.iter().copied().collect();
            let idx: std::collections::HashMap<usize, usize> = keep.iter().enumerate().map(|(k, &a)| (a, base + k)).collect();
            for &a in &keep {
                t.atoms.push(d.atoms[a].clone());
            }
            for b in &d.bonds {
                if let (Some(&x), Some(&z)) = (idx.get(&b.a), idx.get(&b.b)) {
                    let mut nb = b.clone();
                    nb.a = x;
                    nb.b = z;
                    t.bonds.push(nb);
                }
            }
            t.add_bond(4, idx[&r], 1, Default::default())?;
            let name = structure_to_name(&t)?;
            let g = name.strip_prefix("N-")?.strip_suffix("methanesulfonamide")?.trim_end_matches('-').to_string();
            Some(paren_if_complex(&g))
        }
        None => None,
    };
    // The O compound: the imine N (and its group) as =O.
    cut.atoms[n].el = 8;
    cut.remove_atoms(&drop);
    let ester = d.atoms[y].el == 8;
    LAST_PARENT.with(|l| *l.borrow_mut() = None);
    let base = structure_to_name(&cut)?;
    let parent = LAST_PARENT.with(|l| l.borrow_mut().take());
    let cand = if ester {
        let (alkyl, acid) = base.rsplit_once(' ')?;
        let acid = acid.strip_suffix("sulfonate").map(|h| format!("{h}sulfonimidate"))?;
        match &prefix {
            // A hyphen only before a locant: "N-(triphenylmethyl)quinoline-6-sulfonimidate",
            // "N-(triphenylmethyl)-4-cyanobenzene-1-sulfonimidate".
            Some(p) => format!("{alkyl} N-{p}{}{acid}", if acid.starts_with(|c: char| c.is_ascii_digit()) { "-" } else { "" }),
            None => format!("{alkyl} {acid}"),
        }
    } else {
        if base.matches("sulfonamide").count() != 1 || !base.ends_with("sulfonamide") {
            return None;
        }
        let base = format!("{}sulfonimidamide", base.strip_suffix("sulfonamide")?);
        match &prefix {
            Some(p) => {
                let parent = parent.map(|p| p.replace("sulfonamide", "sulfonimidamide"));
                let at = parent.and_then(|q| base.rfind(&q)).unwrap_or(0);
                let head = &base[..at];
                if head.is_empty() { format!("N′-{p}{}", &base[at..]) } else { format!("{}-N′-{p}{}", head.trim_end_matches('-'), &base[at..]) }
            }
            None => base,
        }
    };
    if cand.contains("sulfonimid") && !cand.contains("sulfonimidoyl") {
        let back = name_to_structure(&cand)?;
        return crate::names::same_structure(&formats::expand_labels(&back), &formats::expand_labels(d)).then_some(cand);
    }
    None
}

/// The amides of sulfinimidic, sulfonodiimidic and the sulfur hydrazonic acids (P-66.4.1.1,
/// P-66.4.2.1): the suffix word, the amide it is written from, how many of that amide's =O are
/// nitrogen, and whether each such nitrogen carries NH₂.
const SULFUR_IMIDAMIDES: &[(&str, &str, usize, bool)] = &[
    ("sulfinimidamide", "sulfinamide", 1, false),
    ("sulfinohydrazonamide", "sulfinamide", 1, true),
    ("sulfonodiimidamide", "sulfonamide", 2, false),
    ("sulfonodihydrazonamide", "sulfonamide", 2, true),
    ("sulfonohydrazonamide", "sulfonamide", 1, true),
];

/// R–S(=NH)–N, R–S(=NH)₂–N and the forms with =N–NH₂: "methanesulfinimidamide",
/// "ethanesulfonodiimidamide", "benzenesulfinohydrazonamide". Named from the amide with O in
/// place of each such nitrogen.
fn sulfur_imidamide_name(d: &Doc) -> Option<String> {
    if d.fragments().len() != 1 || d.atoms.iter().any(|a| a.charge != 0 || a.isotope != 0) {
        return None;
    }
    let order = |a: usize, b: usize| d.find_bond(a, b).map(|k| d.bonds[k].order);
    let centres: Vec<usize> = (0..d.atoms.len())
        .filter(|&i| d.atoms[i].el == 16 && d.neighbors(i).iter().any(|&x| d.atoms[x].el == 7 && order(i, x) == Some(2)))
        .collect();
    let [sx] = centres[..] else { return None };
    let nb = d.neighbors(sx);
    let imines: Vec<usize> = nb.iter().copied().filter(|&x| d.atoms[x].el == 7 && order(sx, x) == Some(2)).collect();
    let oxo = nb.iter().filter(|&&x| d.atoms[x].el == 8 && order(sx, x) == Some(2) && d.neighbors(x).len() == 1).count();
    let singles: Vec<usize> = nb.iter().copied().filter(|&x| order(sx, x) == Some(1)).collect();
    if singles.len() != 2 || imines.len() + oxo + 2 != nb.len() || !singles.iter().any(|&x| d.atoms[x].el == 6) || !singles.iter().any(|&x| d.atoms[x].el == 7) {
        return None;
    }
    // Each =N bare, or each with NH₂ on it.
    let amino = |n: usize| -> Option<Option<usize>> {
        match d.neighbors(n).into_iter().filter(|&x| x != sx).collect::<Vec<_>>()[..] {
            [] => Some(None),
            [x] if d.atoms[x].el == 7 && d.neighbors(x).len() == 1 && order(n, x) == Some(1) => Some(Some(x)),
            _ => None,
        }
    };
    let tails: Vec<Option<usize>> = imines.iter().map(|&n| amino(n)).collect::<Option<_>>()?;
    let hydrazono = tails[0].is_some();
    if tails.iter().any(|t| t.is_some() != hydrazono) {
        return None;
    }
    let &(word, from, _, _) = SULFUR_IMIDAMIDES.iter().find(|&&(_, from, k, h)| k == imines.len() && h == hydrazono && (from == "sulfinamide") == (oxo == 0 && k == 1) && (from == "sulfonamide") == (oxo + k == 2))?;
    let mut cut = d.clone();
    for &n in &imines {
        cut.atoms[n].el = 8;
    }
    cut.remove_atoms(&tails.iter().flatten().copied().collect());
    let base = structure_to_name(&cut)?;
    if base.matches(from).count() != 1 {
        return None;
    }
    let cand = format!("{}{}", base.strip_suffix(from)?, word);
    let back = name_to_structure(&cand)?;
    crate::names::same_structure(&formats::expand_labels(&back), &formats::expand_labels(d)).then_some(cand)
}

/// The reverse of `sulfur_imidamide_name`.
fn read_sulfur_imidamide(name: &str) -> Option<String> {
    let &(word, from, count, hydrazono) = SULFUR_IMIDAMIDES.iter().find(|t| name.ends_with(t.0))?;
    let smi = name_to_smiles(&format!("{}{}", name.strip_suffix(word)?, from))?;
    let mut d = formats::parse_smiles(&smi).ok()?;
    let terminal_o = |d: &Doc, s: usize| -> Vec<usize> {
        d.neighbors(s).into_iter().filter(|&o| d.atoms[o].el == 8 && d.neighbors(o).len() == 1 && d.find_bond(s, o).is_some_and(|k| d.bonds[k].order == 2)).collect()
    };
    // The suffix's own sulfur is the one with a nitrogen and the right number of =O.
    let want = if from == "sulfinamide" { 1 } else { 2 };
    let centres: Vec<usize> = (0..d.atoms.len())
        .filter(|&i| d.atoms[i].el == 16 && terminal_o(&d, i).len() == want && d.neighbors(i).iter().any(|&x| d.atoms[x].el == 7))
        .collect();
    let [sx] = centres[..] else { return None };
    for o in terminal_o(&d, sx).into_iter().take(count) {
        d.atoms[o].el = 7;
        if hydrazono {
            let mut a = d.atoms[o].clone();
            a.pos.x += 1.0;
            d.atoms.push(a);
            let n = d.atoms.len() - 1;
            d.add_bond(o, n, 1, Default::default())?;
        }
    }
    Some(formats::write_smiles(&d))
}

/// The reverse of `sulfonimidic_name`.
fn read_sulfonimidic(name: &str) -> Option<String> {
    let ester = name.ends_with("sulfonimidate");
    if !ester && !name.ends_with("sulfonimidamide") {
        return None;
    }
    // The imine N's group: "N′-(…)" (amides) or "N-(…)" at the start of the acid word (esters).
    let key = if ester { " n-" } else { "n′-" };
    let low = name.to_lowercase();
    let (plain, group) = match low.find(key) {
        Some(k) => {
            let start = k + key.len();
            let rest = &name[start..];
            if !rest.starts_with(['(', '[', '{']) {
                // A plain group ("N′-methyl…"): the first split that reads.
                let before = if ester { &name[..k + 1] } else { name[..k].trim_end_matches('-') };
                for (j, _) in rest.char_indices().skip(1) {
                    let (g, after) = rest.split_at(j);
                    let after = after.strip_prefix('-').unwrap_or(after);
                    let Some(gs) = substituent_whole(g, 0) else { continue };
                    let joined = if ester || before.is_empty() || after.starts_with(|c: char| c.is_ascii_digit()) { format!("{before}{}{after}", if !ester && !before.is_empty() { "-" } else { "" }) } else { format!("{before}{after}") };
                    let plain = if ester { joined.replace("sulfonimidate", "sulfonate") } else { joined.replace("sulfonimidamide", "sulfonamide") };
                    if let Some(smi) = name_to_smiles(&plain) {
                        if let Some(out) = attach_imine_group(&smi, Some(&gs)) {
                            return Some(out);
                        }
                    }
                }
                return None;
            }
            let mut depth = 0;
            let mut end = 0;
            for (j, c) in rest.char_indices() {
                match c {
                    '(' | '[' | '{' => depth += 1,
                    ')' | ']' | '}' => {
                        depth -= 1;
                        if depth == 0 {
                            end = j + c.len_utf8();
                            break;
                        }
                    }
                    _ => {}
                }
            }
            let g = &rest[1..end - 1];
            let after = rest[end..].strip_prefix('-').unwrap_or(&rest[end..]);
            let before = if ester { &name[..k + 1] } else { name[..k].trim_end_matches('-') };
            let joiner = if !ester && !before.is_empty() && !after.starts_with(|c: char| c.is_ascii_digit()) && before.ends_with(|c: char| c.is_alphanumeric() || c == ')' || c == ']') { "-" } else { "" };
            let joiner = if !ester && !before.is_empty() && after.starts_with(|c: char| c.is_alphabetic()) && before.ends_with(|c: char| c.is_alphanumeric() || c == ')' || c == ']') { "" } else { joiner };
            (format!("{before}{joiner}{after}"), Some(g.to_string()))
        }
        None => (name.to_string(), None),
    };
    let plain = if ester { plain.replace("sulfonimidate", "sulfonate") } else { plain.replace("sulfonimidamide", "sulfonamide") };
    let smi = name_to_smiles(&plain)?;
    let gs = match group {
        Some(g) => Some(substituent_whole(&g, 0).or_else(|| substituent_whole(&format!("({g})"), 0))?),
        None => None,
    };
    attach_imine_group(&smi, gs.as_deref())
}

/// A sulfonamide's or sulfonate's S(=O)₂ made S(=O)(=N–R): one O becomes the N, with the group.
fn attach_imine_group(smi: &str, gs: Option<&str>) -> Option<String> {
    let mut d = formats::parse_smiles(smi).ok()?;
    let s = (0..d.atoms.len()).find(|&i| d.atoms[i].el == 16 && d.neighbors(i).iter().filter(|&&o| d.atoms[o].el == 8 && d.neighbors(o).len() == 1 && d.find_bond(i, o).is_some_and(|k| d.bonds[k].order == 2)).count() == 2)?;
    let o = d.neighbors(s).into_iter().find(|&o| d.atoms[o].el == 8 && d.neighbors(o).len() == 1)?;
    d.atoms[o].el = 7;
    if let Some(gs) = gs {
        let frag = formats::parse_smiles(gs).ok()?;
        let base = d.atoms.len();
        for a in &frag.atoms {
            d.atoms.push(a.clone());
        }
        for b in &frag.bonds {
            let mut nb = b.clone();
            nb.a += base;
            nb.b += base;
            d.bonds.push(nb);
        }
        d.add_bond(o, base, 1, Default::default())?;
    }
    Some(formats::write_smiles(&d))
}

/// Anhydrides and diacyl peroxides (P-65.7.1, P-65.7.7, P-65.6.3.3): "acetic anhydride",
/// "hexanoic anhydride", "trifluoromethanesulfonic anhydride", the mixed ones with both acids
/// in alphanumerical order ("acetic benzoic anhydride"), and "dibenzoyl peroxide". Each half is
/// named as its acid. A cyclic anhydride keeps its ring name ("2-benzofuran-1,3-dione").
fn anhydride_or_peroxide_name(d: &Doc) -> Option<String> {
    if d.fragments().len() != 1 || d.atoms.iter().any(|a| a.charge != 0 || a.isotope != 0) {
        return None;
    }
    let order = |a: usize, b: usize| d.find_bond(a, b).map(|k| d.bonds[k].order);
    // In an anhydride the acyl atom carries nothing but its two oxygens and carbon or a
    // halogen: a half-ester of carbonic acid is no acid of its own, and keeps the ester or
    // dicarbonate name ("di-tert-butyl dicarbonate", not "tert-butoxyformic anhydride").
    let plain_acyl = |y: usize| {
        let os = d.neighbors(y).iter().filter(|&&o| chalcogen(d.atoms[o].el)).count();
        match d.atoms[y].el {
            // Cyanic acid's carbon carries its nitrogen in place of the second oxygen.
            6 if d.neighbors(y).len() == 2 => true,
            6 | 16 => os == if d.atoms[y].el == 16 { 3 } else { 2 },
            // The centre of an inorganic acid carries its own oxygens and its groups.
            _ => true,
        }
    };
    let acyl_centre = |y: usize| match d.atoms[y].el {
        // A thioacid's carbon carries =S instead of =O ("propanethioic anhydride"); the carbon
        // of cyanic acid carries its nitrogen instead ("cyanic methylphosphinic anhydride").
        6 => {
            (d.neighbors(y).iter().filter(|&&o| chalcogen(d.atoms[o].el) && order(y, o) == Some(2)).count() == 1 && d.neighbors(y).len() == 3)
                || (d.neighbors(y).len() == 2 && d.neighbors(y).iter().any(|&n| d.atoms[n].el == 7 && order(y, n) == Some(3)))
        }
        16 => d.neighbors(y).iter().filter(|&&o| d.atoms[o].el == 8 && order(y, o) == Some(2)).count() == 2 && d.neighbors(y).len() == 4,
        // The centre of an inorganic acid: phosphorus, arsenic, antimony, boron, or a halogen
        // of a hypohalous acid ("acetic dimethylarsinic anhydride", "benzoic hypoiodous
        // anhydride"). Its own groups are named with it when the half is named as its acid.
        15 | 33 | 51 | 5 => {
            d.neighbors(y).iter().all(|&x| chalcogen(d.atoms[x].el) || d.atoms[x].el == 6 || d.atoms[x].el == 1)
                // With an acid group of its own left, the acyl group on the oxygen is a
                // substituent and the compound is named as that acid ("(propanoyloxy)boronic
                // acid", P-67.1.2.2).
                && !d.neighbors(y).iter().any(|&x| {
                    chalcogen(d.atoms[x].el) && d.atoms[x].charge == 0 && d.neighbors(x).len() == 1 && d.find_bond(y, x).is_some_and(|k| d.bonds[k].order == 1)
                })
        }
        9 | 17 | 35 | 53 => d.neighbors(y).len() == 1,
        _ => false,
    };
    // The link: one O (anhydride, sulfonyl only) or O–O (peroxide, carbonyl only).
    for i in 0..d.atoms.len() {
        if !chalcogen(d.atoms[i].el) {
            continue;
        }
        let nb = d.neighbors(i);
        let (left, right, link): (usize, usize, Vec<usize>) = match nb[..] {
            // An anhydride of any two acids, the sulfonic ones and the mixed ones included.
            [a, b] if acyl_centre(a) && acyl_centre(b) && plain_acyl(a) && plain_acyl(b) && bridges(d, i, a, b) => (a, b, vec![i]),
            [a, o2] if chalcogen(d.atoms[o2].el) && acyl_centre(a) && o2 > i => {
                let Some(&b) = d.neighbors(o2).iter().find(|&&x| x != i) else { continue };
                if d.neighbors(o2).len() != 2 || !acyl_centre(b) || d.atoms[a].el != d.atoms[b].el {
                    continue;
                }
                (a, b, vec![i, o2])
            }
            _ => continue,
        };
        // Each half as its acid: cut one bond of the link; the half keeps an OH.
        let half = |keep_o: usize, cut_to: usize| -> Option<String> {
            let mut h = d.clone();
            let mut seen = vec![false; h.atoms.len()];
            seen[keep_o] = true;
            let mut st = vec![cut_to];
            let mut drop = std::collections::HashSet::new();
            while let Some(x) = st.pop() {
                if seen[x] {
                    continue;
                }
                seen[x] = true;
                drop.insert(x);
                st.extend(h.neighbors(x));
            }
            h.remove_atoms(&drop);
            // The half is named as the acid it is, so the bridge atom becomes its O–H
            // ("…SC(C)=O" is acetic acid, "…OC(C)=S" is ethanethioic O-acid).
            let kept = keep_o - drop.iter().filter(|&&x| x < keep_o).count();
            h.atoms[kept].el = 8;
            // The inorganic acids are named by their own retained names ("hypoiodous acid",
            // "cyanic acid"), which the namer above does not hold.
            structure_to_name(&h).or_else(|| retained_acid_name(&h))
        };
        // One half at least is a carbon acid: an oxygen between two inorganic centres belongs
        // to a diphosphoric or disulfuric acid, or to an ester, which keep their own names.
        if d.atoms[left].el != 6 && d.atoms[right].el != 6 && !(d.atoms[left].el == 16 && d.atoms[right].el == 16) {
            continue;
        }
        let (ka, kb) = if link.len() == 1 { ((link[0], right), (link[0], left)) } else { ((link[0], link[1]), (link[1], link[0])) };
        let (a1, a2) = (half(ka.0, ka.1)?, half(kb.0, kb.1)?);
        if a1 != a2 && link.len() == 2 {
            return None;
        }
        // The bridge says which word the name ends in (P-65.7.1.2, P-65.7.7).
        let els: Vec<u8> = link.iter().map(|&x| d.atoms[x].el).collect();
        let word = match els[..] {
            [8] => "anhydride",
            [16] => "thioanhydride",
            [34] => "selenoanhydride",
            [52] => "telluroanhydride",
            [8, 8] => "peroxyanhydride",
            [16, 16] => "dithioperoxyanhydride",
            _ => return None,
        };
        // "ethanethioic O-acid" is cited as "ethanethioic": the bridge is in the word.
        fn stem(a: &str) -> Option<&str> {
            a.strip_suffix(" acid").or_else(|| a.strip_suffix(" O-acid")).or_else(|| a.strip_suffix(" S-acid"))
        }
        let (s1, s2) = (stem(&a1)?, stem(&a2)?);
        let cand = if s1 == s2 {
            // A substituted acid's own anhydride takes "bis" (P-65.7.1.2.2).
            if substituted_acid(s1) { format!("bis({s1}) {word}") } else { format!("{s1} {word}") }
        } else {
            // A mixed anhydride cites both acids in alphanumerical order (P-65.7.1.2.1).
            let (f, l) = if alpha_cmp(s1, s2).is_le() { (s1, s2) } else { (s2, s1) };
            format!("{f} {l} {word}")
        };
        let back = name_to_structure(&cand)?;
        return crate::names::same_structure(&formats::expand_labels(&back), &formats::expand_labels(d)).then_some(cand);
    }
    None
}

/// O, S, Se or Te: the chalcogens an acid group and an anhydride bridge are built of.
fn chalcogen(el: u8) -> bool {
    matches!(el, 8 | 16 | 34 | 52)
}

/// An acid whose name carries a substituent prefix of its own ("chloroacetic acid",
/// "6-aminohexanoic acid"), so that its own anhydride takes "bis" (P-65.7.1.2.2). A locant or
/// a prefix in the name says so; a glued one ("chloro-") is found by cutting the name in two
/// and reading the tail as an acid of its own and the head as a substituent.
fn substituted_acid(stem: &str) -> bool {
    if stem.contains(['(', '-']) || stem.contains(|c: char| c.is_ascii_digit()) {
        return true;
    }
    (1..stem.len()).filter(|&k| stem.is_char_boundary(k)).any(|k| {
        let mut c = Cur::new(&stem[..k]);
        substituent(&mut c, 0).is_some_and(|_| c.done()) && name_to_smiles(&format!("{} acid", &stem[k..])).is_some()
    })
}

/// True when the two acyl centres hang off the link atom and nothing else joins them: the
/// anhydride is open, not a ring ("2-benzofuran-1,3-dione" is named as its ring).
/// The retained name of a small inorganic acid, matched against the built-in list
/// ("hypoiodous acid", "cyanic acid", "boric acid").
fn retained_acid_name(h: &Doc) -> Option<String> {
    let e = formats::expand_labels(h);
    crate::inorganic::NAMES
        .iter()
        .filter(|(n, _)| n.ends_with(" acid"))
        .find(|(_, smi)| formats::parse_smiles(smi).ok().is_some_and(|d| crate::names::same_structure(&formats::expand_labels(&d), &e)))
        .map(|(n, _)| (*n).to_string())
}

fn bridges(d: &Doc, link: usize, a: usize, b: usize) -> bool {
    let mut seen = vec![false; d.atoms.len()];
    seen[link] = true;
    let mut st = vec![a];
    while let Some(x) = st.pop() {
        if std::mem::replace(&mut seen[x], true) {
            continue;
        }
        if x == b {
            return false;
        }
        st.extend(d.neighbors(x));
    }
    true
}

/// The reverse of `anhydride_or_peroxide_name`.
fn read_anhydride_or_peroxide(name: &str) -> Option<String> {
    // The bridge each closing word stands for (P-65.7.1.2, P-65.7.7).
    const BRIDGES: [(&str, &[u8]); 6] = [
        (" anhydride", &[8]),
        (" thioanhydride", &[16]),
        (" selenoanhydride", &[34]),
        (" telluroanhydride", &[52]),
        (" peroxyanhydride", &[8, 8]),
        (" dithioperoxyanhydride", &[16, 16]),
    ];
    if let Some((head, link)) = BRIDGES.iter().find_map(|(w, l)| name.strip_suffix(w).map(|h| (h, *l))) {
        // The acid of that name, trivial ones ("maleic acid") included. A thioacid is cited
        // without its "O-" mark, the bridge being in the closing word instead.
        let acid = |stem: &str| {
            let full = if stem.ends_with("thioic") { format!("{stem} O-acid") } else { format!("{stem} acid") };
            crate::names::name_to_structure(&full).map(|d| formats::expand_labels(&d))
        };
        // A substituted acid's own anhydride: "bis(chloroacetic) anhydride".
        let head = head.strip_prefix("bis(").and_then(|h| h.strip_suffix(')')).unwrap_or(head);
        if let Some(d) = acid(head) {
            return match acid_ohs(&d).len() {
                1 => join_halves(&d, acid_ohs(&d)[0], link),
                // A diacid's own anhydride closes a five- or six-membered ring, as the usage
                // these names come from means it ("succinic anhydride", "maleic anhydride").
                2 if link == [8] => close_anhydride(&d),
                _ => None,
            };
        }
        // A mixed anhydride names both acids ("acetic benzoic anhydride").
        let (s1, s2) = head.split_once(' ')?;
        let (d1, d2) = (acid(s1)?, acid(s2)?);
        let (o1, o2) = (*acid_ohs(&d1).first()?, *acid_ohs(&d2).first()?);
        return join_two(&d1, o1, &d2, o2, link);
    }
    if let Some(head) = name.strip_suffix(" peroxide") {
        let acyl = head.strip_prefix("bis(").and_then(|h| h.strip_suffix(')')).or_else(|| head.strip_prefix("di"))?;
        let smi = name_to_smiles(&acid_of_acyl(acyl)?)?;
        let d = formats::parse_smiles(&smi).ok()?;
        let oh = (0..d.atoms.len()).find(|&o| d.atoms[o].el == 8 && d.neighbors(o).len() == 1 && d.find_bond(o, d.neighbors(o)[0]).is_some_and(|k| d.bonds[k].order == 1) && d.atoms[d.neighbors(o)[0]].el == 6 && d.neighbors(d.neighbors(o)[0]).iter().any(|&z| d.atoms[z].el == 8 && z != o))?;
        return join_halves(&d, oh, &[8, 8]);
    }
    None
}

/// The O–H atoms of a molecule's acid groups: an OH on a carbon, phosphorus or sulfur that
/// also carries a double-bonded oxygen.
fn acid_ohs(d: &Doc) -> Vec<usize> {
    (0..d.atoms.len())
        .filter(|&o| {
            d.atoms[o].el == 8
                && d.atoms[o].charge == 0
                && d.neighbors(o).len() == 1
                && d.find_bond(o, d.neighbors(o)[0]).is_some_and(|k| d.bonds[k].order == 1)
                && matches!(d.atoms[d.neighbors(o)[0]].el, 6 | 15 | 16 | 33 | 51 | 5 | 9 | 17 | 35 | 53)
                // On a carbon or a sulfur the double-bonded oxygen is what tells an acid group
                // from an alcohol; the centres of the inorganic acids need not have one
                // ("dimethylborinic acid", "hypoiodous acid"). A thioacid carries =S instead
                // of =O ("ethanethioic O-acid").
                && (!matches!(d.atoms[d.neighbors(o)[0]].el, 6 | 16)
                    || d.neighbors(d.neighbors(o)[0]).iter().any(|&z| {
                        z != o && chalcogen(d.atoms[z].el) && d.find_bond(d.neighbors(o)[0], z).is_some_and(|k| d.bonds[k].order == 2)
                    }))
        })
        .collect()
}

/// Two different acids joined at their OH, water lost: a mixed anhydride.
fn join_two(d1: &Doc, oh1: usize, d2: &Doc, oh2: usize, link: &[u8]) -> Option<String> {
    let [el] = link[..] else { return None };
    let mut out = d1.clone();
    let off = out.atoms.len();
    for a in &d2.atoms {
        out.atoms.push(a.clone());
    }
    for b in &d2.bonds {
        let mut nb = b.clone();
        nb.a += off;
        nb.b += off;
        out.bonds.push(nb);
    }
    let c2 = out.neighbors(off + oh2)[0];
    out.remove_atoms(&std::iter::once(off + oh2).collect());
    let c2 = if c2 > off + oh2 { c2 - 1 } else { c2 };
    out.atoms[oh1].el = el;
    out.add_bond(oh1, c2, 1, Default::default())?;
    Some(formats::write_smiles(&out))
}

/// A diacid's two acid groups joined into a ring of five or six atoms, water lost.
fn close_anhydride(d: &Doc) -> Option<String> {
    let ohs = acid_ohs(d);
    let (o1, o2) = (ohs[0], ohs[1]);
    let (c1, c2) = (d.neighbors(o1)[0], d.neighbors(o2)[0]);
    // The ring is the two acid atoms, the kept oxygen and the chain between them: three or
    // four atoms apart at most (a succinic or glutaric anhydride).
    let mut dist = vec![usize::MAX; d.atoms.len()];
    dist[c1] = 0;
    let mut q = std::collections::VecDeque::from([c1]);
    while let Some(x) = q.pop_front() {
        for y in d.neighbors(x) {
            if dist[y] == usize::MAX && y != o1 && y != o2 {
                dist[y] = dist[x] + 1;
                q.push_back(y);
            }
        }
    }
    if !matches!(dist[c2], 2 | 3) {
        return None;
    }
    let mut out = d.clone();
    out.remove_atoms(&std::iter::once(o2).collect());
    let (o1, c2) = (if o1 > o2 { o1 - 1 } else { o1 }, if c2 > o2 { c2 - 1 } else { c2 });
    out.add_bond(o1, c2, 1, Default::default())?;
    Some(formats::write_smiles(&out))
}

/// Two copies of an acid joined at its OH: by that O (an anhydride) or O–O (a peroxide).
fn join_halves(d: &Doc, oh: usize, link: &[u8]) -> Option<String> {
    let mut two = d.clone();
    let off = two.atoms.len();
    for a in &d.atoms {
        two.atoms.push(a.clone());
    }
    for b in &d.bonds {
        let mut nb = b.clone();
        nb.a += off;
        nb.b += off;
        two.bonds.push(nb);
    }
    match link[..] {
        [el] => {
            // The second copy's OH goes; its acid atom bonds to the first copy's bridge atom.
            let c2 = two.neighbors(off + oh)[0];
            two.remove_atoms(&std::iter::once(off + oh).collect());
            let c2 = if c2 > off + oh { c2 - 1 } else { c2 };
            two.atoms[oh].el = el;
            two.add_bond(oh, c2, 1, Default::default())?;
        }
        [e1, e2] => {
            two.atoms[oh].el = e1;
            two.atoms[off + oh].el = e2;
            two.add_bond(oh, off + oh, 1, Default::default())?;
        }
        _ => return None,
    }
    Some(formats::write_smiles(&two))
}

/// The reverse of `acyl_halide_name`: "pyridine-2-carbonyl chloride" → the acid with the
/// halogen in place of each OH of its acid groups.
fn read_acyl_halide(name: &str) -> Option<String> {
    let (head, tail) = name.rsplit_once(' ')?;
    let (el, n) = ACYL_HALIDES.iter().find_map(|h| {
        ["", "di", "tri", "tetra"].iter().enumerate().find(|m| tail == format!("{}{}", m.1, h.1)).map(|(k, _)| (h.0, k + 1))
    })?;
    let acid = acid_of_acyl(head)?;
    // A thio acid is read with the mark that says where its hydrogen sits; for a halide that
    // place is the halogen's, so the O-acid is the one to start from.
    let smi = name_to_smiles(&acid).or_else(|| {
        let a = acid.strip_suffix(" acid")?;
        ["thioic", "selenoic", "telluroic"].iter().any(|w| a.ends_with(w)).then(|| name_to_smiles(&format!("{a} O-acid")))?
    })?;
    let mut d = formats::parse_smiles(&smi).ok()?;
    // The OH atoms of the acid groups: those that would be an acid halide group as a halogen.
    let os: Vec<usize> = (0..d.atoms.len())
        .filter(|&o| d.atoms[o].el == 8 && d.atoms[o].charge == 0 && d.neighbors(o).len() == 1 && d.find_bond(o, d.neighbors(o)[0]).map(|k| d.bonds[k].order) == Some(1))
        .filter(|&o| {
            let mut t = d.clone();
            t.atoms[o].el = 17;
            acyl_halide_atoms(&t).contains(&o)
        })
        .collect();
    if os.len() != n {
        return None;
    }
    for &o in &os {
        d.atoms[o].el = el;
    }
    Some(formats::write_smiles(&d))
}

/// S⁺–O⁻ (S with three bonds, the O with one) as S=O, or None when there is none.
pub(crate) fn neutral_sulfoxide(d: &Doc) -> Option<Doc> {
    let mut u = d.clone();
    let mut changed = false;
    for bi in 0..d.bonds.len() {
        let b = &d.bonds[bi];
        let (s, o) = match (d.atoms[b.a].el, d.atoms[b.b].el) {
            (16, 8) => (b.a, b.b),
            (8, 16) => (b.b, b.a),
            _ => continue,
        };
        if b.order == 1 && d.atoms[s].charge == 1 && d.atoms[o].charge == -1 && d.neighbors(o).len() == 1 && d.neighbors(s).len() == 3 && d.bond_order_sum(s) == 3 {
            u.bonds[bi].order = 2;
            u.atoms[s].charge = 0;
            u.atoms[o].charge = 0;
            changed = true;
        }
    }
    changed.then_some(u)
}

/// The neutral form of an N⁺=C–S⁻ drawing, or None.
pub(crate) fn neutral_thioamide(d: &Doc) -> Option<Doc> {
    let mut u = d.clone();
    let mut changed = false;
    for bi in 0..d.bonds.len() {
        let b = &d.bonds[bi];
        if b.order != 2 {
            continue;
        }
        let (n, c) = match (d.atoms[b.a].el, d.atoms[b.b].el) {
            (7, 6) => (b.a, b.b),
            (6, 7) => (b.b, b.a),
            _ => continue,
        };
        if d.atoms[n].charge != 1 || d.atoms[c].charge != 0 {
            continue;
        }
        let Some(sb) = d.bonds.iter().position(|x| x.order == 1 && ((x.a == c && d.atoms[x.b].el == 16 && d.atoms[x.b].charge == -1) || (x.b == c && d.atoms[x.a].el == 16 && d.atoms[x.a].charge == -1))) else { continue };
        let s = if d.bonds[sb].a == c { d.bonds[sb].b } else { d.bonds[sb].a };
        if d.neighbors(s).len() != 1 {
            continue;
        }
        u.bonds[bi].order = 1;
        u.bonds[sb].order = 2;
        u.atoms[n].charge = 0;
        u.atoms[s].charge = 0;
        changed = true;
    }
    changed.then_some(u)
}

/// The reverse of `halolium_name`.
fn read_halolium(name: &str) -> Option<String> {
    let (el, word) = HALOLIUM.iter().find(|h| name.contains(h.1))?;
    let smi = name_to_smiles(&name.replacen(word, "dibenzo[b,d]thiophene", 1))?;
    let mut d = formats::parse_smiles(&smi).ok()?;
    let ss: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].el == 16).collect();
    let [x] = ss[..] else { return None };
    d.atoms[x].el = *el;
    d.atoms[x].charge = 1;
    Some(formats::write_smiles(&d))
}

/// A name with every enclosing pair written ( ) (before `nest_enclosures`) and the locant of
/// each parent atom, for a structure with no isotope labels.
/// Whether the structure has a characteristic group the namer would write as a suffix
/// (P-15.1.2.3): used to tell a functionalized parent hydride from a plain hydrocarbon.
/// Names a unit of a multiplicative name: suffix locants are kept (P-15.3.2.1 d).
pub(crate) fn with_unit_locants<T>(f: impl FnOnce() -> T) -> T {
    struct Back;
    impl Drop for Back {
        fn drop(&mut self) {
            UNIT_LOCANTS.with(|x| x.set(false));
        }
    }
    UNIT_LOCANTS.with(|x| x.set(true));
    let _back = Back;
    f()
}

/// The parent's own text in the name just made ("benzene", "ethan-1-ol").
pub(crate) fn last_parent() -> Option<String> {
    LAST_PARENT.with(|l| l.borrow().clone())
}

/// The atoms of every group a suffix could name, in the structure's own numbering. Used to
/// keep a multiplicative central group clear of suffix groups (P-15.3).
pub(crate) fn principal_group_atoms(d: &Doc) -> Vec<usize> {
    let Some(groups) = Mol::new(d).and_then(|m| find_groups(&m)) else { return Vec::new() };
    // Only the senior class is named by a suffix; the rest become prefixes, and a central
    // group may hold them ("azanediyl" in a bis(phosphonic acid)).
    let Some(senior) = groups.iter().map(|g| g.kind).max() else { return Vec::new() };
    let mut out = Vec::new();
    for g in groups.into_iter().filter(|g| g.kind == senior) {
        out.push(g.c);
        out.extend(g.atoms);
        out.extend(g.extra);
    }
    out
}

pub(crate) fn has_principal_group(d: &Doc) -> bool {
    Mol::new(d).and_then(|m| find_groups(&m)).is_some_and(|g| !g.is_empty())
}

/// The name of a piece drawn on its own, taken in the middle of naming something else: the
/// numbering the outer naming is keeping is left as it was.
pub(crate) fn ring_name_only(d: &Doc) -> Option<String> {
    let keep = LAST_NUMBERING.with(|l| l.borrow_mut().take());
    let out = structure_to_name_any(d);
    LAST_NUMBERING.with(|l| *l.borrow_mut() = keep);
    out
}

/// The locants of a ring system's own numbering, and every numbering it allows: the atoms in
/// each come back in the numbering's order. For one ring system drawn on its own, which is how a
/// ring assembly's components are weighed (P-28.2.1).
pub(crate) fn ring_numberings(d: &Doc) -> Option<(Vec<String>, Vec<Vec<usize>>)> {
    let m = Mol::new(d)?;
    let [sys] = &m.systems[..] else { return None };
    if sys.atoms.len() != d.atoms.len() {
        return None;
    }
    match &sys.kind {
        SysKind::Tpl { tpl, maps } => Some((tpl.atoms.iter().map(|a| a.1.to_string()).collect(), maps.clone())),
        SysKind::Carbo { order, .. } => {
            let k = order.len();
            let maps = (0..k)
                .flat_map(|st| {
                    [
                        (0..k).map(|x| order[(st + x) % k]).collect::<Vec<_>>(),
                        (0..k).map(|x| order[(st + k - x) % k]).collect(),
                    ]
                })
                .collect();
            Some(((1..=k).map(|x| x.to_string()).collect(), maps))
        }
    }
}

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
    if let Some(n) = halolium_name(d) {
        return Some(n);
    }
    if let Some(n) = organometal_name(d) {
        return Some(n);
    }
    if let Some(n) = acyl_class_name(d) {
        return Some(n);
    }
    if let Some(n) = polyol_ester_name(d) {
        return Some(n);
    }
    if let Some(n) = replaced_ester_name(d) {
        return Some(n);
    }
    if let Some(n) = carbamimidate_name(d) {
        return Some(n);
    }
    if let Some(n) = assembly_ester_name(d) {
        return Some(n);
    }
    if let Some(n) = cyanate_ester_name(d) {
        return Some(n);
    }
    if let Some(n) = acyl_halide_name(d) {
        return Some(n);
    }
    if let Some(n) = acyl_cyanide_name(d) {
        return Some(n);
    }
    if let Some(n) = anhydride_or_peroxide_name(d) {
        return Some(n);
    }
    if let Some(n) = sulfonimidic_name(d) {
        return Some(n);
    }
    if let Some(n) = sulfur_imidamide_name(d) {
        return Some(n);
    }
    // S⁺–O⁻ drawn charge-separated (a sulfoxide, sulfinamide): named as S=O.
    if let Some(u) = neutral_sulfoxide(d) {
        if let Some(n) = structure_to_name(&u) {
            return Some(n);
        }
    }
    // R₂N⁺=C(X)–S⁻ drawn charge-separated: named as its neutral form R₂N–C(X)=S (the same
    // compound, a resonance form).
    if let Some(n) = neutral_thioamide(d).and_then(|u| structure_to_name(&u)) {
        return Some(n);
    }
    // Every hydrogen labelled: no locants are needed ("(²H₆)benzene", "(²H₄)methanol").
    if d.atoms.iter().any(|a| a.el == 1 && a.isotope != 0) && (0..d.atoms.len()).all(|i| d.atoms[i].el == 1 || d.implicit_h(i) == 0) {
        if let Some(n) = uniform_isotope_name(d) {
            return Some(n);
        }
    }
    if let Some(n) = hydrogen_isotope_name(d) {
        return Some(n);
    }
    let Some(name) = structure_to_name_any(d) else { return uniform_isotope_name(d) };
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
    if need != got || need.iter().any(|(nu, _)| ["di", "tri", "tetra"].iter().any(|mlt| name.contains(&format!("{}({}", mlt, nu)) || name.contains(&format!("{}[{}", mlt, nu)))) {
        return uniform_isotope_name(d);
    }
    Some(retained_ylium(&nest_enclosures(&carbamates(&name))))
}

/// The retained names of the pyrylium cations, which are the preferred ones (P-73.3.2,
/// Table 7.5): "pyrylium" for "1λ⁴-pyran-1-ylium", and the same for its chalcogen kin.
fn retained_ylium(name: &str) -> String {
    for (word, ring) in [("pyrylium", "pyran"), ("thiopyrylium", "thiopyran"), ("selenopyrylium", "selenopyran"), ("telluropyrylium", "telluropyran")] {
        for mark in ["1λ⁴-", "1λ4-"] {
            let long = format!("{}{}-1-ylium", mark, ring);
            if let Some(head) = name.strip_suffix(&long) {
                return format!("{}{}", head.trim_end_matches('-'), word);
            }
        }
    }
    name.to_string()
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
    // Several –S–SH groups are counted with "bis": "benzene-1,4-bis(dithioperoxol)".
    let mut counted = name.to_string();
    for w in ["dithioperoxol", "diselenoperoxol", "ditelluroperoxol"] {
        for (m, b) in [("di", "bis"), ("tri", "tris"), ("tetra", "tetrakis")] {
            counted = counted.replace(&format!("-{m}{w}"), &format!("-{b}({w})"));
        }
    }
    let name = counted.as_str();
    for (form, carb) in [("formate", "carbamate"), ("formic acid", "carbamic acid")] {
        let Some(head) = name.strip_suffix(form) else { continue };
        if let Some(before) = head.strip_suffix("amino") {
            if before.is_empty() || before.ends_with(' ') {
                return format!("{}{}", before, carb);
            }
        }
        // "anilino" is phenyl on that nitrogen: "phenylcarbamic acid".
        if let Some(before) = head.strip_suffix("anilino") {
            if before.is_empty() || before.ends_with(' ') {
                return format!("{}phenyl{}", before, carb);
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
        if let Some(x) = inner.strip_suffix("anilino").filter(|x| !x.is_empty()) {
            return match x.strip_prefix("N-") {
                Some(other) => format!("{}{}(phenyl){}", before, other, carb),
                None => format!("{}({}phenyl){}", before, x, carb),
            };
        }
    }
    name.to_string()
}

/// Enclosing marks in IUPAC nesting order (P-16.5.4): the innermost pair is ( ), then [ ],
/// then { }, then ( ) again: "3-[4-(2-fluoroethoxy)phenyl]". The namer writes every pair as
/// ( ); this sets each one by how deep it encloses others. Square brackets that are part of
/// a descriptor (nuclides "[¹⁸F]", von Baeyer and spiro "[2.2.1]") are left as they are and
/// don't count as a level.
/// A name with no locant of its own cites the one configuration without a locant too:
/// "(Z)-cyclooctene", "(S)-cyclobutyl(cyclopropyl)methanol", "(Z)-diphenyldiazene" (P-91.2).
fn bare_stereo(stereo: &str, rest: &str) -> String {
    if stereo.contains(',') || rest.contains(|c: char| c.is_ascii_digit()) {
        return stereo.to_string();
    }
    let Some(inner) = stereo.strip_prefix('(').and_then(|x| x.strip_suffix(")-")) else { return stereo.to_string() };
    let mut cs = inner.chars().rev();
    match (cs.next(), cs.all(|c| c.is_ascii_digit() || c == '′')) {
        (Some(d), true) if matches!(d, 'R' | 'S' | 'E' | 'Z' | '\u{39e}') && inner.chars().count() > 1 => format!("({})-", d),
        _ => stereo.to_string(),
    }
}

/// Whether the text inside enclosing marks is a nuclide descriptor and nothing else:
/// "¹⁸F", "1,2-¹³C₂", "⁸¹Br".
fn is_nuclide_text(cs: &[char]) -> bool {
    const SUP: &str = "⁰¹²³⁴⁵⁶⁷⁸⁹";
    const SUB: &str = "₀₁₂₃₄₅₆₇₈₉";
    !cs.is_empty()
        && cs.iter().any(|c| SUP.contains(*c))
        && cs.iter().all(|c| c.is_ascii_alphanumeric() || SUP.contains(*c) || SUB.contains(*c) || matches!(c, ',' | '-' | '′'))
}

pub(crate) fn nest_enclosures(name: &str) -> String {
    let ch: Vec<char> = name.chars().collect();
    let mut out = ch.clone();
    // Open parentheses: (position, deepest level found inside so far).
    let mut stack: Vec<(usize, usize)> = Vec::new();
    let mut i = 0;
    while i < ch.len() {
        match ch[i] {
            '[' => {
                // Skip the descriptor, which may hold brackets of its own: a ring assembly's
                // name keeps its own square brackets ("[1,1′-bi(bicyclo[1.1.1]pentane)]-3-yl").
                let mut depth = 0;
                while i < ch.len() {
                    match ch[i] {
                        '[' => depth += 1,
                        ']' => {
                            depth -= 1;
                            if depth == 0 {
                                break;
                            }
                        }
                        _ => {}
                    }
                    i += 1;
                }
            }
            '(' => {
                // A nuclide descriptor keeps its parentheses whatever level it sits at, and
                // they count as that level for the marks around it: "1-[amino(¹⁴C)methyl]…",
                // "3-[1-(⁸¹Br)bromopropyl]…" (P-16.5.4.1.4).
                match ch[i + 1..].iter().position(|&c| c == ')' || c == '(') {
                    Some(k) if ch[i + 1 + k] == ')' && is_nuclide_text(&ch[i + 1..i + 1 + k]) => {
                        if let Some(top) = stack.last_mut() {
                            top.1 = top.1.max(1);
                        }
                        i += k + 1;
                    }
                    _ => stack.push((i, 0)),
                }
            }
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
    // The stand-in is a sulfonic acid, so no S(=O)₂ may be there already (other S is fine:
    // "4-(methylsulfanyl)benzene-1-diazonium").
    if (0..d.atoms.len()).any(|i| d.atoms[i].el == 16 && d.neighbors(i).iter().filter(|&&o| d.atoms[o].el == 8).count() >= 2) {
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
    // The anion is still there as far as the whole name goes, so a ring cation in it keeps the
    // "-ium" form ("…-pentaen-6-ium-7-ide").
    let name = {
        ANION_PARENT.with(|a| a.set(true));
        let r = structure_to_name_any(&nh);
        ANION_PARENT.with(|a| a.set(false));
        r?
    };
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
        // Substituted, the ring cites the suffix's locant (P-31.1.4.3.4).
        format!("{}benzene{}carbothioic S-acid", h, if h.is_empty() { "" } else { "-1-" })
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
/// "…thioic S-acid", "…thioic O-acid" and "…dithioic acid" (P-65.1.5.1): read the carboxylic
/// acid of the same name, then put sulfur in place of the oxygen the suffix names — the S-acid
/// keeps its C=O and gives up the OH, the O-acid keeps the OH, the dithioic acid gives up both.
fn read_thioic_acid(name: &str) -> Option<String> {
    let low = name.to_lowercase();
    // "…dithioate" is the anion of the acid of the same name: read that, then take the
    // hydrogen off its sulfur. (Other names end that way too — the phosphorus acids' esters,
    // "O-phenyl phosphorofluoridodithioate" — and those give None here, to be read elsewhere.)
    if low.ends_with("dithioate") {
        let head = &name[..name.len() - "dithioate".len()];
        let smi = read_thioic_acid(&format!("{head}dithioic acid"))?;
        let mut d = formats::parse_smiles(&smi).ok()?;
        let s = (0..d.atoms.len()).find(|&i| {
            d.atoms[i].el == 16 && d.atoms[i].charge == 0 && d.neighbors(i).len() == 1 && d.implicit_h(i) == 1
        })?;
        d.atoms[s].charge = -1;
        return Some(formats::write_smiles(&d));
    }
    let (end, swap_oh, swap_dbl) = ["thioic s-acid", "thioic o-acid", "dithioic acid"]
        .iter()
        .zip([(true, false), (false, true), (true, true)])
        .find(|(e, _)| low.ends_with(*e))
        .map(|(e, (a, b))| (*e, a, b))?;
    // One acid group, or several alike ("benzene-1,4-dicarbodithioic acid"); a name that also
    // carries an acid prefix is left alone, since only some of its groups would change.
    if low.matches("acid").count() != 1 || low.contains("carboxy") {
        return None;
    }
    let head_len = low.strip_suffix(end)?.len();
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
    if oh.is_empty() {
        return None;
    }
    for o in oh {
        let c = d.neighbors(o)[0];
        let dbl = d.neighbors(c).into_iter().find(|&x| x != o && d.atoms[x].el == 8 && d.find_bond(c, x).is_some_and(|b| d.bonds[b].order == 2))?;
        if swap_oh {
            d.atoms[o].el = 16;
        }
        if swap_dbl {
            d.atoms[dbl].el = 16;
        }
    }
    Some(formats::write_smiles(&d))
}

/// "…peroxoic acid" and "…peroxol" (P-65.1.6, P-63.4): the acid or the alcohol of the same
/// name with one oxygen more in the group, R–C(=O)–O–OH and R–O–OH.
fn read_peroxy(name: &str) -> Option<String> {
    let low = name.to_lowercase();
    // "ethanedithioperoxol", "benzene-1,4-bis(dithioperoxol)": the thiol, selenol or tellurol of
    // the same name with one atom more in each group, R–S–SH (P-63.4.2.1).
    for (word, ol, el) in [("dithioperoxol", "thiol", 16u8), ("diselenoperoxol", "selenol", 34), ("ditelluroperoxol", "tellurol", 52)] {
        let found = [("", 1usize), ("di", 2), ("tri", 3), ("tetra", 4)].into_iter().find_map(|(m, k)| {
            let tail = if k == 1 { word.to_string() } else { format!("{}({word})", ["bis", "tris", "tetrakis"][k - 2]) };
            low.strip_suffix(&tail).map(|h| (format!("{}{m}{ol}", &name[..h.len()]), k))
        });
        let Some((base, want)) = found else { continue };
        let smi = name_to_smiles(&base)?;
        let mut d = formats::parse_smiles(&smi).ok()?;
        let ends: Vec<usize> = (0..d.atoms.len()).filter(|&a| d.atoms[a].el == el && d.atoms[a].charge == 0 && d.neighbors(a).len() == 1 && d.implicit_h(a) == 1).collect();
        if ends.len() != want {
            return None;
        }
        for a in ends {
            let parent = d.neighbors(a)[0];
            let extra = d.add_atom(d.atoms[a].pos, el);
            let b = d.find_bond(parent, a)?;
            if d.bonds[b].a == parent {
                d.bonds[b].a = extra;
            } else {
                d.bonds[b].b = extra;
            }
            d.add_bond(parent, extra, 1, Default::default())?;
        }
        return Some(formats::write_smiles(&d));
    }
    let mut alt = None;
    // "ethane-1,2-diperoxol": as many groups as the multiplying prefix says.
    let want = ["di", "tri", "tetra"]
        .iter()
        .position(|m| low.strip_suffix("peroxol").is_some_and(|h| h.ends_with(m)))
        .map_or(1, |k| k + 2);
    let (base, acidic) = if let Some(head) = low.strip_suffix("peroxoic acid").map(|h| &name[..h.len()]) {
        // One group, named by the suffix: a name with an acid prefix is left to other rules.
        if low.matches("acid").count() != 1 || low.contains("carboxy") {
            return None;
        }
        // The acid of the same parent, by the name Formula itself gives it.
        let b = if let Some(h) = head.strip_suffix("benzenecarbo") {
            format!("{h}benzoic acid")
        } else if let Some(h) = head.strip_suffix("carbo") {
            format!("{h}carboxylic acid")
        } else {
            format!("{}oic acid", head.strip_suffix("ne").map_or(head.to_string(), |h| format!("{h}n")))
        };
        (b, true)
    } else if let Some(head) = low.strip_suffix("peroxol").map(|h| &name[..h.len()]) {
        // "ethaneperoxol" is the peroxide of ethanol; with a locant the parent keeps its
        // shape, "…naphthalene-1-peroxol" against "…naphthalen-1-ol".
        let (b, other) = match head.strip_suffix('-') {
            Some(h) => {
                let (stem, loc) = h.rsplit_once('-')?;
                if !loc.starts_with(|c: char| c.is_ascii_digit()) {
                    return None;
                }
                (format!("{}-{loc}-ol", stem.strip_suffix('e').unwrap_or(stem)), Some(format!("{stem}-{loc}-ol")))
            }
            None => (format!("{}ol", head.strip_suffix('e').unwrap_or(head)), None),
        };
        alt = other;
        (b, false)
    } else {
        return None;
    };
    // The parent's own spelling may keep its final "e" ("benzene-1-ol" against "naphthalen-1-ol").
    let smi = name_to_smiles(&base).or_else(|| alt.and_then(|a| name_to_smiles(&a)))?;
    let mut d = formats::parse_smiles(&smi).ok()?;
    // The group's own O–H: on an acid carbon for a peroxy acid, on the parent otherwise.
    let ohs: Vec<usize> = (0..d.atoms.len())
        .filter(|&o| d.atoms[o].el == 8 && d.atoms[o].charge == 0 && d.neighbors(o).len() == 1 && d.implicit_h(o) == 1)
        .filter(|&o| {
            let c = d.neighbors(o)[0];
            let oxo = d.neighbors(c).into_iter().any(|x| x != o && d.atoms[x].el == 8 && d.find_bond(c, x).is_some_and(|b| d.bonds[b].order == 2));
            oxo == acidic
        })
        .collect();
    if ohs.len() != want {
        return None;
    }
    // An oxygen goes in between at each site: parent–O becomes parent–O–O.
    for o in ohs {
        let parent = d.neighbors(o)[0];
        let extra = d.add_atom(d.atoms[o].pos, crate::elements::O);
        let b = d.find_bond(parent, o)?;
        // The old bond becomes the new oxygen's to the group's own O; the parent takes the new one.
        if d.bonds[b].a == parent {
            d.bonds[b].a = extra;
        } else {
            d.bonds[b].b = extra;
        }
        d.add_bond(parent, extra, 1, Default::default())?;
    }
    Some(formats::write_smiles(&d))
}

/// "…imidic acid" and "…imidothioic acid" (P-65.1.3.1): the acid of the same name with its
/// doubly bonded oxygen turned into =NH, R–C(=NH)–OH and R–C(=NH)–SH.
/// A group on the nitrogen of an imidic acid read from its name: the =NH of `smiles` carries it.
fn group_on_imine_n(smiles: &str, group: &str) -> Option<String> {
    let mut d = formats::parse_smiles(smiles).ok()?;
    let n = (0..d.atoms.len()).find(|&n| {
        d.atoms[n].el == 7
            && d.atoms[n].charge == 0
            && d.neighbors(n).len() == 1
            && d.implicit_h(n) > 0
            && d.find_bond(n, d.neighbors(n)[0]).is_some_and(|b| d.bonds[b].order == 2)
    })?;
    let piece = formats::parse_smiles(group).ok()?;
    let base = d.atoms.len();
    for a in piece.atoms {
        d.atoms.push(a);
    }
    for mut b in piece.bonds {
        b.a += base;
        b.b += base;
        d.bonds.push(b);
    }
    d.add_bond(n, base, 1, Default::default())?;
    Some(formats::write_smiles(&d))
}

fn read_imidic(name: &str) -> Option<String> {
    // Groups on the imidic nitrogen, which the name cites first ("N-hydroxyethanimidic acid",
    // "N-phenylbenzenecarboximidic acid"). The group's word runs up to the parent with no mark
    // between them, so every split is tried and the rest must read as the acid itself.
    if let Some(rest) = name.strip_prefix("N-").or_else(|| name.strip_prefix("n-")) {
        for k in 2..rest.len() {
            if !rest.is_char_boundary(k) {
                continue;
            }
            let (word, tail) = (&rest[..k], &rest[k..]);
            if !(tail.to_lowercase().ends_with("imidic acid") || tail.starts_with("N-") || tail.starts_with("n-")) || word.contains(['(', '[', ',']) {
                continue;
            }
            let Some(g) = substituent_whole(word, 0) else { continue };
            if let Some(smi) = read_imidic(tail).and_then(|base| group_on_imine_n(&base, &g)) {
                return Some(smi);
            }
        }
        return None;
    }
    let low = name.to_lowercase();
    let (head, thio, hydrazono) = match (low.strip_suffix("imidic acid"), low.strip_suffix("imidothioic acid"), low.strip_suffix("hydrazonic acid")) {
        // The name's own spelling, since its stereodescriptors are capitals.
        (Some(h), _, _) => (&name[..h.len()], false, false),
        (_, Some(h), _) => (&name[..h.len()], true, false),
        // "ethanehydrazonic acid", "benzenecarbohydrazonic acid" (P-65.1.3.2.2): the acid of
        // the same shape, its own oxygen made the hydrazone's nitrogen.
        (_, _, Some(h)) => (&name[..h.len()], false, true),
        _ => return None,
    };
    if hydrazono && !head.is_empty() {
        let acid = match head.strip_suffix("carbo") {
            Some(_) => format!("{}xylic acid", head),
            None => format!("{}oic acid", head.strip_suffix('e').unwrap_or(head)),
        };
        let smi = {
                // Through the acid itself, as the imidic path does.
                let smi = name_to_smiles(&acid).or_else(|| name_to_smiles(acid.strip_prefix("benzenecarboxylic acid").map(|_| "benzoic acid").unwrap_or("")))?;
                let mut d = formats::parse_smiles(&smi).ok()?;
                let o = (0..d.atoms.len()).find(|&o| {
                    d.atoms[o].el == 8 && d.neighbors(o).len() == 1 && d.find_bond(o, d.neighbors(o)[0]).is_some_and(|b| d.bonds[b].order == 2) && {
                        let c = d.neighbors(o)[0];
                        d.atoms[c].el == 6 && d.neighbors(c).iter().any(|&x| x != o && d.atoms[x].el == 8 && d.neighbors(x).len() == 1)
                    }
                })?;
                d.atoms[o].el = crate::elements::N;
                let n2 = d.add_atom(Default::default(), crate::elements::N);
                d.add_bond(o, n2, 1, Default::default())?;
                formats::write_smiles(&d)
        };
        return Some(smi);
    }
    // One group, named by the suffix.
    if low.matches("acid").count() != 1 || low.contains("carboxy") || head.is_empty() {
        return None;
    }
    let tail = if thio { "thioic S-acid" } else { "oic acid" };
    let base = if let Some(h) = head.strip_suffix("benzenecarbox") {
        if thio { format!("{h}benzenecarbothioic S-acid") } else { format!("{h}benzoic acid") }
    } else if let Some(h) = head.strip_suffix("carbox") {
        if thio { format!("{h}carbothioic S-acid") } else { format!("{h}carboxylic acid") }
    } else {
        format!("{head}{tail}")
    };
    let smi = name_to_smiles(&base)?;
    let mut d = formats::parse_smiles(&smi).ok()?;
    // The acid carbon's own =O becomes =NH.
    let os: Vec<usize> = (0..d.atoms.len())
        .filter(|&o| d.atoms[o].el == 8 && d.atoms[o].charge == 0 && d.neighbors(o).len() == 1 && d.find_bond(o, d.neighbors(o)[0]).is_some_and(|b| d.bonds[b].order == 2))
        .filter(|&o| {
            let c = d.neighbors(o)[0];
            d.atoms[c].el == 6 && d.neighbors(c).iter().any(|&x| x != o && matches!(d.atoms[x].el, 8 | 16) && d.neighbors(x).len() == 1)
        })
        .collect();
    // As many groups as the multiplying prefix says ("benzene-1,2-dicarboximidic acid").
    let want = ["di", "tri", "tetra"].iter().position(|k| head.ends_with(&format!("{k}carbox")) || head.ends_with(*k)).map_or(1, |k| k + 2);
    if os.len() != want {
        return None;
    }
    for o in os {
        d.atoms[o].el = crate::elements::N;
    }
    Some(formats::write_smiles(&d))
}

/// "S-ethyl hexanethioate", "S-methyl benzenecarbothioate" (P-65.6.3.3): the ester of the
/// same name with the ester oxygen turned into sulfur.
fn read_thio_ester(name: &str) -> Option<String> {
    let low = name.to_lowercase();
    if !low.starts_with("s-") || !low.ends_with("thioate") || low.matches(' ').count() != 1 {
        return None;
    }
    // The name's own spelling from here on: its stereodescriptors are capitals.
    let (alkyl, acid) = name[2..].split_once(' ')?;
    if alkyl.is_empty() {
        return None;
    }
    let head = acid.strip_suffix("thioate")?;
    let base = if let Some(h) = head.strip_suffix("benzenecarbo") {
        format!("{alkyl} {h}benzoate")
    } else if let Some(h) = head.strip_suffix("carbo") {
        format!("{alkyl} {h}carboxylate")
    } else {
        format!("{alkyl} {}oate", head.strip_suffix("ne").map_or(head.to_string(), |h| format!("{h}n")))
    };
    let smi = name_to_smiles(&base)?;
    let mut d = formats::parse_smiles(&smi).ok()?;
    // The ester's own single-bonded oxygen becomes sulfur. A lactone's oxygen is in a ring,
    // and the sulfur of this name never is, so those are left alone.
    let rings = crate::chem::sssr(&d);
    let in_ring: std::collections::HashSet<usize> = rings.iter().flatten().copied().collect();
    let os: Vec<usize> = (0..d.atoms.len())
        .filter(|&o| d.atoms[o].el == 8 && d.atoms[o].charge == 0 && d.neighbors(o).len() == 2 && !in_ring.contains(&o))
        .filter(|&o| {
            d.neighbors(o).into_iter().any(|c| {
                d.atoms[c].el == 6 && d.neighbors(c).into_iter().any(|x| x != o && d.atoms[x].el == 8 && d.neighbors(x).len() == 1 && d.find_bond(c, x).is_some_and(|b| d.bonds[b].order == 2))
            })
        })
        .collect();
    let [o] = os[..] else { return None };
    d.atoms[o].el = crate::elements::S;
    Some(formats::write_smiles(&d))
}

/// The oxoacids of phosphorus, arsenic, antimony, boron and sulfur that carry no carbon at all
/// ("phosphorodichloridic acid", "phosphoramidochloridothioic acid"). The general namer needs a
/// carbon for its parent hydride, so these never reached the oxoacid namer; they are named here
/// instead, and nowhere else (P-67.1).
pub fn inorganic_oxoacid_name(d: &Doc) -> Option<String> {
    if d.atoms.len() > 40 || d.fragments().len() != 1 || d.atoms.iter().any(|a| a.el == 6) {
        return None;
    }
    let m = Mol::new(d)?;
    let groups = find_groups(&m)?;
    let desc = descs(d);
    let subs = std::cell::RefCell::new(std::collections::HashMap::new());
    let namer = Namer { subs: &subs, m: &m, groups: &groups, principal: None, desc: &desc, doc: d, main_ester: None, ester_set: None, all_esters: false, ium: None };
    let name = oxoacid_name(&m, &namer, d)?;
    // Only where the name says the same compound when it is read again.
    let back = name_to_structure(&name)?;
    crate::names::same_structure(&formats::expand_labels(&back), &formats::expand_labels(d)).then_some(name)
}

/// Whether the structure holds a chain that skeletal replacement ("a") nomenclature must name,
/// which comes before a multiplicative name (P-51.4.1.1).
fn wants_replacement(d: &Doc) -> bool {
    let Some(m) = Mol::new(d) else { return false };
    let a_prefix = |e: u8| crate::rules::REPLACEMENT_PREFIXES.iter().any(|x| x.0 == e);
    if (0..m.el.len()).filter(|&i| m.sys_of[i].is_none() && m.chg[i] == 0 && !m.is_c(i) && a_prefix(m.el[i])).count() < 4 {
        return false;
    }
    let Some(groups) = find_groups(&m) else { return false };
    let principal = groups.iter().map(|g| g.kind).max();
    let desc = descs(d);
    let subs = std::cell::RefCell::new(std::collections::HashMap::new());
    let namer = Namer { subs: &subs, m: &m, groups: &groups, principal, desc: &desc, doc: d, main_ester: None, ester_set: None, all_esters: false, ium: None };
    // Every chain of carbon and heteroatoms, as the parent machinery builds them.
    let set: Vec<usize> = (0..m.el.len()).filter(|&i| m.sys_of[i].is_none() && m.chg[i] == 0 && (m.is_c(i) || a_prefix(m.el[i]))).collect();
    for &s in &set {
        let mut prev = vec![usize::MAX; m.el.len()];
        let mut seen = HashSet::from([s]);
        let mut q = std::collections::VecDeque::from([s]);
        while let Some(u) = q.pop_front() {
            for &(v, _) in &m.adj[u] {
                if set.contains(&v) && seen.insert(v) {
                    prev[v] = u;
                    q.push_back(v);
                }
            }
        }
        for &t in &set {
            if t <= s || !seen.contains(&t) {
                continue;
            }
            let mut path = vec![t];
            let mut c = t;
            while c != s {
                c = prev[c];
                path.push(c);
            }
            if path.len() >= 5 && namer.replacement_units(&path).is_some() {
                return true;
            }
        }
    }
    false
}

pub(crate) fn structure_to_name_any(d: &Doc) -> Option<String> {
    // Identical parents linked by a symmetrical central group (P-15.3): the multiplicative name
    // is the preferred one, unless a chain of four or more heterounits runs through them, which
    // skeletal replacement names instead (P-51.4.1.1).
    let mut multiplied = None;
    if let Some(n) = crate::multiplic::name(d) {
        if !wants_replacement(d) {
            return Some(n);
        }
        // Kept, in case the replacement name the chain asks for cannot be built after all.
        multiplied = Some(n);
    }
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
    let r = structure_to_name_core(d).or(multiplied);
    NAME_DEPTH.with(|c| c.set(c.get() - 1));
    // The anion of an amine is named on the amine's own suffix, which is the preferred name:
    // "methanaminide" and "ethanaminediide", not "methylazanide" or "methylamide" (P-72.2.2.2.3).
    let r = match r {
        Some(n) if n.ends_with("azanide") || n.ends_with("azanediide") || n.ends_with("amide") => keep_numbering(|| suffix_anion_name(d)).or(Some(n)),
        other => other,
    };
    // A ring N⁻ that the namer has no other name for: "1H-1,2,4-triazol-1-ide".
    // These name their species by naming another structure (the parent hydride, or the group
    // of the same shape), which would leave that one's numbering behind as if it were this
    // name's, so each is run with the recorded numbering kept as it was.
    r.or_else(|| ring_ide_name(d))
        .or_else(|| keep_numbering(|| radical_name(d)))
        .or_else(|| keep_numbering(|| suffix_radical_name(d)))
        .or_else(|| keep_numbering(|| polyradical_name(d)))
        .or_else(|| keep_numbering(|| multi_suffix_radical_name(d)))
        .or_else(|| keep_numbering(|| suffix_anion_name(d)))
        .or_else(|| keep_numbering(|| multi_suffix_anion_name(d)))
        .or_else(|| keep_numbering(|| suffix_ylium_name(d)))
        .or_else(|| keep_numbering(|| multi_suffix_ylium_name(d)))
        .or_else(|| keep_numbering(|| radical_ion_name(d)))
        .or_else(|| keep_numbering(|| acyl_polyradical_name(d)))
        .or_else(|| keep_numbering(|| crate::multiplic::radical_assembly(d)))
        .or_else(|| keep_numbering(|| atom_ion_name(d)))
        .or_else(|| keep_numbering(|| hydride_ide_name(d)))
        .or_else(|| keep_numbering(|| ylium_name(d)))
        .or_else(|| keep_numbering(|| bis_ylium_name(d)))
        .or_else(|| keep_numbering(|| nitrilium_name(d)))
}

/// A protonated nitrile, R–C≡NH⁺ (P-73.1.2.1): the nitrile's own name with "-ium" after it,
/// "benzonitrilium", "acetonitrilium", "cyclohexanecarbonitrilium". Kept only if it reads back.
fn nitrilium_name(d: &Doc) -> Option<String> {
    let sites: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].charge != 0).collect();
    let [n] = sites[..] else { return None };
    let a = &d.atoms[n];
    if a.el != 7 || a.charge != 1 || a.label.is_some() || a.radical != 0 || d.implicit_h(n) != 1 {
        return None;
    }
    let nb = d.neighbors(n);
    let [c] = nb[..] else { return None };
    if d.bonds.iter().find(|b| (b.a == n && b.b == c) || (b.a == c && b.b == n))?.order != 3 {
        return None;
    }
    let mut plain = d.clone();
    plain.atoms[n].charge = 0;
    plain.atoms[n].hydrogens = Some(0);
    let name = structure_to_name_any(&plain)?;
    let stem = name.strip_suffix("nitrile")?;
    let cand = format!("{}nitrilium", stem);
    crate::names::name_to_structure(&cand)
        .is_some_and(|b| same_with_dots(&b, d))
        .then_some(cand)
}

/// The nitrogen an amine, imine or amide suffix stands for: the one bearing a hydrogen whose
/// bonds fit that group — an amide's is bonded to a doubled chalcogen or nitrogen, an imine's
/// is doubled itself. Nothing where more than one would do, since then the name says no more
/// than the drawing does.
fn suffix_nitrogen(d: &Doc, kind: &str, h: u8) -> Option<usize> {
    let found = suffix_nitrogens(d, kind, h);
    let [one] = found[..] else { return None };
    Some(one)
}

/// Every nitrogen such a suffix could stand for; a multiplied name says a radical at each.
fn suffix_nitrogens(d: &Doc, kind: &str, h: u8) -> Vec<usize> {
    let fits = |n: usize| -> bool {
        if d.atoms[n].el != 7 || d.atoms[n].charge != 0 || d.atoms[n].radical != 0 || d.implicit_h(n) < h as i32 {
            return false;
        }
        let bonds: Vec<_> = d.bonds.iter().filter(|b| b.a == n || b.b == n).collect();
        let doubled = bonds.iter().any(|b| b.order == 2);
        let acyl = bonds.iter().any(|b| {
            let other = if b.a == n { b.b } else { b.a };
            b.order == 1
                && d.bonds.iter().any(|c| {
                    let (x, y) = (c.a, c.b);
                    c.order == 2 && (x == other || y == other) && matches!(d.atoms[if x == other { y } else { x }].el, 7 | 8 | 16 | 34 | 52)
                })
        });
        match kind {
            "imin" => doubled,
            "amid" => !doubled && acyl,
            _ => !doubled && !acyl,
        }
    };
    (0..d.atoms.len()).filter(|&n| fits(n)).collect()
}

/// A multiplied radical of amide or imine groups (P-71.3.3): the compound's own name with
/// "bis(amidyl)" or "bis(iminyl)" in place of its "diamide" or "diimine" ending —
/// "butanebis(amidyl)", "benzene-1,2-bis(carboxamidyl)", "methanebis(iminyl)". A hydrogen
/// comes off each of the nitrogens the suffix stands for.
fn read_multi_suffix_radical(name: &str) -> Option<String> {
    for k in 2..=4usize {
        for (word, dots) in [("yl)", 1u8), ("ylidene)", 2)] {
            let Some(head) = name.strip_suffix(word) else { continue };
            let Some((head, inner)) = crate::rules::MULT_COMPLEX.get(k).and_then(|m| head.rsplit_once(&format!("{m}("))) else { continue };
            let Some(kind) = ["amid", "imin"].into_iter().find(|x| inner.ends_with(x)) else { continue };
            // The compound's own name has the multiplier in place of the "bis(…)".
            let Some(mult) = crate::rules::MULT.get(k) else { continue };
            let Some(mut d) = crate::names::name_to_structure(&format!("{head}{mult}{inner}e")) else { continue };
            let sites = suffix_nitrogens(&d, kind, dots);
            if sites.len() != k {
                continue;
            }
            for n in sites {
                let h = d.implicit_h(n).max(0) as u8;
                d.atoms[n].hydrogens = Some(h - dots);
                d.atoms[n].radical = dots;
            }
            return Some(formats::write_smiles(&d));
        }
    }
    None
}

/// An acyl group's own name, standing for the radical at its centres (P-71.3.1):
/// "benzene-1,4-dicarbonyl", "benzene-1,4-disulfinyl". That group is the one the acid's
/// chloride carries, so the chloride is read here and each chlorine becomes a free valence.
fn read_acyl_polyradical(name: &str) -> Option<String> {
    // Only an acyl group's own name, and never one that already carries the halide word: the
    // name of the chloride is read again here, and a name that grows would never end.
    if name.contains(' ') || !["carbonyl", "oyl", "sulfinyl", "sulfonyl"].iter().any(|e| name.ends_with(e)) {
        return None;
    }
    for k in 2..=4usize {
        let Some(mult) = crate::rules::MULT.get(k) else { continue };
        let Some(mut d) = crate::names::name_to_structure(&format!("{name} {mult}chloride")) else { continue };
        let cls: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].el == 17 && d.neighbors(i).len() == 1).collect();
        if cls.len() != k {
            continue;
        }
        if let Some(out) = chlorines_as_dots(&d, k) {
            return Some(out);
        }
    }
    None
}

/// A radical species by any of its own kinds of name: a group's name, or the cumulative suffix
/// of an amine, imine or amide.
pub(crate) fn read_radical_any(name: &str) -> Option<String> {
    read_radical(name).or_else(|| read_suffix_radical(name)).or_else(|| read_multi_suffix_radical(name))
}

/// A radical at the nitrogen of an amine, imine or amide (P-71.3.2 and Table 7.2): the
/// compound's own name with the cumulative suffix "yl" or "ylidene" on the basic one —
/// "benzenaminyl", "formamidyl", "pyridine-2-carboxamidyl", "propan-1-iminyl",
/// "trimethyl-λ⁵-phosphaniminyl". The name without that ending names the compound, and the
/// hydrogen comes off the nitrogen the suffix stands for.
fn read_suffix_radical(name: &str) -> Option<String> {
    let (stem, dots) = match name.strip_suffix("ylidene") {
        Some(stem) => (stem, 2u8),
        None => (name.strip_suffix("yl")?, 1),
    };
    let kind = ["amin", "imin", "amid"].into_iter().find(|k| stem.ends_with(k))?;
    let mut d = crate::names::name_to_structure(&format!("{stem}e"))?;
    let n = suffix_nitrogen(&d, kind, dots)?;
    let h = d.implicit_h(n).max(0) as u8;
    d.atoms[n].hydrogens = Some(h - dots);
    d.atoms[n].radical = dots;
    Some(formats::write_smiles(&d))
}

/// The reverse of `ylium_name`: the group of that name, the charge where its free valence is.
fn read_ylium(name: &str) -> Option<String> {
    // "-yl" + "ium", and the groups whose name ends in "-oxy" + "lium" ("methoxylium"); both
    // splits are tried, since "methoxylium" ends in "ylium" too.
    let groups = [
        name.strip_suffix("ium").filter(|g| g.ends_with("yl")),
        name.strip_suffix("lium").filter(|g| g.ends_with("oxy")),
    ];
    let smi = groups.into_iter().flatten().find_map(read_radical)?;
    let mut d = formats::parse_smiles(&smi).ok()?;
    let r = (0..d.atoms.len()).find(|&i| d.atoms[i].radical == 1)?;
    // The hydrogens stay as they are and the charge takes the free valence, which the drawing
    // must say: without the count the atom would fill up from its charged valence instead.
    let h = d.implicit_h(r).max(0) as u8;
    d.atoms[r].radical = 0;
    d.atoms[r].charge = 1;
    d.atoms[r].hydrogens = Some(h);
    Some(formats::write_smiles(&d))
}

/// An anion whose locant follows its own numbering, not the parent hydride's
/// ("cyclopenta-2,4-dien-1-ide", "propan-2-ide"): read as the group of the same name, the
/// charge where the group's free valence is.
fn read_ide_as_group(name: &str) -> Option<String> {
    let head = name.strip_suffix("ide")?;
    // Only with a locant of its own: "methanide" and "benzenide" are read from their hydride.
    let (stem, last) = head.strip_suffix('-')?.rsplit_once('-')?;
    if !last.starts_with(|c: char| c.is_ascii_digit()) || stem.is_empty() {
        return None;
    }
    let smi = read_radical(&format!("{stem}-{last}-yl"))?;
    let mut d = formats::parse_smiles(&smi).ok()?;
    let r = (0..d.atoms.len()).find(|&i| d.atoms[i].radical == 1)?;
    d.atoms[r].radical = 0;
    d.atoms[r].charge = -1;
    Some(formats::write_smiles(&d))
}

/// A name built on a parent hydride, with the sites' locants before the ending: the reverse of
/// `sites_name` ("ethane-1,2-diyl", "cyclopenta-2,4-dien-1-ide", "methanide"). `sites` is how
/// many sites the ending names and `dots` how many free valences each has, 0 for an anion.
/// A cation two bonds short, by its hydride's name with "bis(ylium)" (P-73.2.2):
/// "ethane-1,2-bis(ylium)", "propane-2,2-bis(ylium)", "cyclobut-3-ene-1,2-bis(ylium)". The two
/// sites may be one atom, which then carries both charges.
fn read_bis_ylium(name: &str) -> Option<String> {
    let head = name.strip_suffix("bis(ylium)")?;
    let (parent_text, cited): (&str, Vec<String>) = match head.strip_suffix('-') {
        Some(h) => {
            let (p, l) = h.rsplit_once('-')?;
            if l.is_empty() || !l.chars().all(|c| c.is_ascii_digit() || c == ',') || l.split(',').count() != 2 {
                return None;
            }
            (p, l.split(',').map(str::to_string).collect())
        }
        None => (head, Vec::new()),
    };
    let parent = crate::names::name_to_structure(parent_text)?;
    if parent.fragments().len() != 1 || parent.atoms.len() > 30 {
        return None;
    }
    // Where two charges can sit: one atom holding both, or two atoms holding one each.
    let room = |i: usize, c: i32| parent.atoms[i].label.is_none() && parent.implicit_h(i) >= c;
    let mut picks: Vec<Vec<usize>> = Vec::new();
    if cited.len() == 2 && cited[0] != cited[1] {
        for i in 0..parent.atoms.len() {
            for j in i + 1..parent.atoms.len() {
                if room(i, 1) && room(j, 1) {
                    picks.push(vec![i, j]);
                }
            }
        }
    } else {
        picks.extend((0..parent.atoms.len()).filter(|&i| room(i, 2)).map(|i| vec![i]));
    }
    let lone = picks.len() == 1;
    for pick in picks.into_iter().take(200) {
        let charge = 2 / pick.len() as i8;
        let mut ion = parent.clone();
        let mut hyd = parent.clone();
        for &i in &pick {
            ion.atoms[i].hydrogens = Some((parent.implicit_h(i) - charge as i32).max(0) as u8);
            ion.atoms[i].charge = charge;
            hyd.atoms[i].hydrogens = None;
        }
        // The name this placement would be given, worked out as the namer does rather than by
        // asking it, since asking would read this name again.
        let sites: Vec<usize> = pick.iter().flat_map(|&i| std::iter::repeat(i).take(charge as usize)).collect();
        YLIUM_SITES.with(|y| *y.borrow_mut() = pick.clone());
        let named = structure_to_name_raw(&hyd);
        YLIUM_SITES.with(|y| y.borrow_mut().clear());
        let Some((stem, map)) = named else { continue };
        let Some(mut locants) = sites.iter().map(|i| map.get(i).cloned()).collect::<Option<Vec<String>>>() else { continue };
        locants.sort_by_key(|l| locant_key(l));
        if format!("{stem}-{}-bis(ylium)", locants.join(",")) == name || (cited.is_empty() && lone && stem == parent_text) {
            return Some(formats::write_smiles(&ion));
        }
    }
    None
}

/// Whether a radical or ionic centre is drawn delocalized: its conjugation dashed instead of
/// drawn out, which is how such a centre is put on paper (P-76). A drawing like that is named
/// through its localized form alone, for read as the single bonds they are drawn as its dashed
/// bonds would make it a saturated compound and give it a name that is simply wrong.
pub(crate) fn is_delocalized_drawing(d: &Doc) -> bool {
    dashed_skeleton(d).is_some_and(|(atoms, _)| atoms.iter().any(|&i| d.atoms[i].charge != 0 || d.atoms[i].radical != 0))
}

/// The atoms a drawing's dashed bonds go through: any ring or chain, fused systems included.
fn dashed_skeleton(d: &Doc) -> Option<(Vec<usize>, Vec<usize>)> {
    // Most structures have no dashed bond at all: counted before anything is set up, so that
    // naming them costs nothing.
    let is_dashed = |b: &crate::doc::Bond| b.stereo == crate::doc::Stereo::Dashed && b.order == 1;
    if d.bonds.iter().filter(|b| is_dashed(b)).count() < 2 {
        return None;
    }
    let dashed: Vec<usize> = (0..d.bonds.len()).filter(|&k| is_dashed(&d.bonds[k])).collect();
    let mut adj: Vec<Vec<usize>> = vec![Vec::new(); d.atoms.len()];
    for &k in &dashed {
        adj[d.bonds[k].a].push(d.bonds[k].b);
        adj[d.bonds[k].b].push(d.bonds[k].a);
    }
    let atoms: Vec<usize> = (0..d.atoms.len()).filter(|&i| !adj[i].is_empty()).collect();
    // Nothing of a metal's, and no hydrogen: a dashed bond also draws a coordination bond or a
    // hydrogen bond, and the ring of a sandwich compound is no delocalized ion of its own.
    if atoms.iter().any(|&i| {
        adj[i].len() > 3
            || d.atoms[i].el <= 1
            || d.atoms[i].label.is_some()
            || crate::complex::is_metal(d.atoms[i].el)
            || d.neighbors(i).iter().any(|&j| crate::complex::is_metal(d.atoms[j].el))
    }) {
        return None;
    }
    // One system, not two drawn apart.
    let mut seen: HashSet<usize> = HashSet::from([atoms[0]]);
    let mut stack = vec![atoms[0]];
    while let Some(i) = stack.pop() {
        for &j in &adj[i] {
            if seen.insert(j) {
                stack.push(j);
            }
        }
    }
    if seen.len() != atoms.len() {
        return None;
    }
    Some((atoms, dashed))
}

/// The localized form of a delocalized drawing: the dashed bonds become double bonds, every
/// place but the centre's taking one, which is what gives the structure a name at all. The name
/// of that form, with its locants dropped, is the delocalized name (P-76).
pub(crate) fn delocalized_kekule(d: &Doc) -> Option<Doc> {
    let (atoms, dashed) = dashed_skeleton(d)?;
    // How many of its dashed bonds each place of the system takes as a double bond, at least and
    // at most. A place of a conjugated system takes one; a charged or radical carbon takes none,
    // being the delocalized centre itself, which keeps the hydrogen it is drawn with; a charged
    // heteroatom may take one or not, the oxygen of a carboxylate taking none while the nitrogen
    // of a nitro group drawn with two dashed bonds takes one. An atom that bonds more than four
    // times takes as many as carry it to the highest bonding number its dashed bonds reach: two
    // for the sulfur of a sulfonate drawn with three dashed S–O bonds, three for the iodine of a
    // periodate, one for the phosphorus of a phosphonate or of a dashed phosphinine ring.
    let count = |i: usize| -> (u32, u32) {
        let a = &d.atoms[i];
        let t = d.bonds.iter().filter(|b| (b.a == i || b.b == i) && b.stereo == crate::doc::Stereo::Dashed && b.order == 1).count() as u32;
        let used = d.bond_order_sum(i).max(0) as u32;
        let vals = crate::elements::charged_valences(a.el, a.charge as i32);
        let top = vals.iter().copied().max().unwrap_or(0);
        if a.el == crate::elements::C && (a.charge != 0 || a.radical != 0) {
            return (0, 0);
        }
        if top > 4 {
            let reach = vals.iter().copied().filter(|&v| v as u32 <= used + t).max().unwrap_or(0).max(0) as u32;
            let k = reach.saturating_sub(used);
            return (k, k);
        }
        if a.charge != 0 || a.radical != 0 {
            return (0, 1);
        }
        (1, 1)
    };
    let mut lo = vec![0u32; d.atoms.len()];
    let mut hi = vec![0u32; d.atoms.len()];
    let mut left = vec![0u32; d.atoms.len()];
    for &i in &atoms {
        let (l, h) = count(i);
        lo[i] = l;
        hi[i] = h;
    }
    for &k in &dashed {
        left[d.bonds[k].a] += 1;
        left[d.bonds[k].b] += 1;
    }
    #[allow(clippy::too_many_arguments)]
    fn solve(d: &Doc, dashed: &[usize], at: usize, got: &mut [u32], left: &mut [u32], lo: &[u32], hi: &[u32], out: &mut Vec<usize>, steps: &mut usize) -> bool {
        *steps += 1;
        if *steps > 50_000 {
            return false;
        }
        let Some(&k) = dashed.get(at) else {
            return (0..got.len()).all(|i| got[i] >= lo[i]);
        };
        let (x, y) = (d.bonds[k].a, d.bonds[k].b);
        for double in [true, false] {
            left[x] -= 1;
            left[y] -= 1;
            if double {
                got[x] += 1;
                got[y] += 1;
                out.push(k);
            }
            let fits = [x, y].iter().all(|&i| got[i] <= hi[i] && got[i] + left[i] >= lo[i]);
            if fits && solve(d, dashed, at + 1, got, left, lo, hi, out, steps) {
                return true;
            }
            if double {
                got[x] -= 1;
                got[y] -= 1;
                out.pop();
            }
            left[x] += 1;
            left[y] += 1;
        }
        false
    }
    let mut got = vec![0u32; d.atoms.len()];
    let mut doubles = Vec::new();
    let mut steps = 0;
    if !solve(d, &dashed, 0, &mut got, &mut left, &lo, &hi, &mut doubles, &mut steps) {
        return None;
    }
    let mut out = d.clone();
    for b in out.bonds.iter_mut() {
        if b.stereo == crate::doc::Stereo::Dashed && b.order == 1 {
            b.stereo = crate::doc::Stereo::None;
        }
    }
    for k in doubles {
        out.bonds[k].order = 2;
    }
    // And it must be a structure that can exist at all: a dashed bond is drawn for a hydrogen
    // bond or a transition state too, and a double bond in such a place overfills its atoms.
    (0..out.atoms.len()).all(|i| !out.valence_error(i)).then_some(out)
}

/// The name of a delocalized radical or ion: one centre in an otherwise conjugated structure
/// takes its suffix with no locants at all, and no indicated hydrogen or double-bond
/// descriptor either (P-76). "cyclopenta-2,4-dien-1-ide" is written "cyclopentadienide",
/// "1H-benzo[7]annulen-1-ylium" "benzo[7]annulenylium", "(2E)-penta-2,4-dien-1-yl"
/// "pentadienyl". The shorter name stands only where it reads back to this same species.
pub(crate) fn delocalized_name(d: &Doc, name: &str) -> Option<String> {
    let places: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].charge != 0 || d.atoms[i].radical != 0).collect();
    let [site] = places[..] else { return None };
    if d.atoms[site].el != crate::elements::C || d.atoms[site].label.is_some() || d.fragments().len() != 1 || d.atoms.len() < 5 {
        return None;
    }
    // Conjugation throughout: every other skeletal atom takes part in a double bond, and two
    // of them at least, so that "propenyl" and the like are left as they are.
    let doubles = |i: usize| d.bonds.iter().filter(|b| b.order == 2 && (b.a == i || b.b == i)).count();
    if (0..d.atoms.len()).any(|i| doubles(i) > 1 || (i != site && doubles(i) == 0)) || d.bonds.iter().filter(|b| b.order == 2).count() < 2 {
        return None;
    }
    // The whole structure is that one conjugated parent: with a group on it the locants are
    // needed again ("2-methylcyclopenta-2,4-dien-1-ide"), and so they are with a second ring.
    // The ring systems are read off the structure with its centre filled in, a free valence
    // being no part of the skeleton's own shape.
    let mut plain = d.clone();
    for a in plain.atoms.iter_mut() {
        a.radical = 0;
        a.charge = 0;
    }
    let m = Mol::new(&plain)?;
    if m.el.iter().any(|&e| e != crate::elements::C) {
        return None;
    }
    // The name without its locants: a run of digits and commas between dashes goes, and so does
    // an indicated hydrogen or a stereodescriptor at the front. Digits inside enclosing marks
    // belong to the ring system's own name ("benzo[7]annulene") and stay.
    let bytes: Vec<char> = name.chars().collect();
    let mut out = String::new();
    let mut depth = 0usize;
    let mut i = 0usize;
    while i < bytes.len() {
        let c = bytes[i];
        if depth == 0 && (c == '-' || i == 0) && bytes.get(i + usize::from(c == '-')).is_some_and(|x| x.is_ascii_digit()) {
            let mut j = i + usize::from(c == '-');
            while bytes.get(j).is_some_and(|x| x.is_ascii_digit() || *x == ',' || *x == 'H') {
                j += 1;
            }
            if bytes.get(j) == Some(&'-') {
                i = j + 1;
                continue;
            }
        }
        if matches!(c, '(' | '[' | '{') {
            depth += 1;
        }
        if matches!(c, ')' | ']' | '}') {
            depth = depth.saturating_sub(1);
        }
        out.push(c);
        i += 1;
    }
    // A stereodescriptor of the double bonds says nothing once they are not located.
    if let Some(rest) = out.strip_prefix('(') {
        if let Some((inside, after)) = rest.split_once(")-") {
            if !inside.is_empty() && inside.chars().all(|c| c.is_ascii_digit() || matches!(c, 'E' | 'Z' | '\u{39e}' | ',' | '*')) {
                out = after.to_string();
            }
        }
    }
    if out == name || out.contains('-') {
        return None;
    }
    // The shorter name stands only where reading it back gives this very species: a structure
    // whose own full name differs is another one ("naphthalenyl" would not say whether the
    // centre is at position 1 or 2).
    let back = formats::parse_smiles(&read_delocalized(&out)?).ok()?;
    let back = formats::expand_labels(&back);
    let dots = |x: &Doc| x.atoms.iter().filter(|a| a.radical != 0).count();
    // (Descriptors apart: the structure read back states no configuration, P-76.)
    (dots(&back) == dots(d) && structure_to_name(&back).map(|n| without_descriptors(&n)) == Some(without_descriptors(name))).then_some(out)
}

/// A radical or ionic centre in an otherwise conjugated structure: its suffix is cited without
/// locants, the delocalization being understood (P-76). "cyclopentadienyl",
/// "cyclopentadienide", "cyclopentadienylium", "benzo[7]annulenylium", "pentadienyl".
fn read_delocalized(name: &str) -> Option<String> {
    if name.contains(' ') || name.len() < 8 {
        return None;
    }
    let (stem, dots, charge) = ["ylium", "ylidene", "ide", "yl"]
        .iter()
        .find_map(|e| {
            let stem = name.strip_suffix(e)?;
            let (dots, charge) = match *e {
                "ylium" => (0u8, 1i8),
                "ylidene" => (2, 0),
                "ide" => (0, -1),
                _ => (1, 0),
            };
            Some((stem, dots, charge))
        })?;
    if stem.is_empty() || stem.ends_with('-') || stem.ends_with(|c: char| c.is_ascii_digit()) {
        return None;
    }
    // The parent the name is built on: a mancude ring system, whose own name says where the
    // indicated hydrogen is, or a chain or ring with two or more double bonds whose locants the
    // delocalized name leaves out.
    let mut parents: Vec<String> = Vec::new();
    // A mancude ring system, whose indicated hydrogen the delocalized name leaves out: the low
    // positions only, which is where such a name's own hydrogen stands.
    if !stem.ends_with("en") || stem.ends_with("annulen") {
        for k in 1..=4 {
            parents.push(format!("{k}H-{stem}e"));
        }
    }
    for (word, count) in [("dien", 2usize), ("trien", 3), ("tetraen", 4)] {
        let Some(base) = stem.strip_suffix(word) else { continue };
        if base.is_empty() {
            break;
        }
        // Conjugated means the double bonds alternate, so their locants are 1,3,5… or 2,4,6…
        for start in [1usize, 2] {
            let set: Vec<String> = (0..count).map(|k| (start + 2 * k).to_string()).collect();
            parents.push(format!("{base}-{}-{word}e", set.join(",")));
        }
        break;
    }
    for cand in parents {
        let Some(h) = crate::names::name_to_structure(&cand) else { continue };
        let h = formats::expand_labels(&h);
        if h.atoms.iter().any(|a| a.charge != 0 || a.radical != 0 || a.label.is_some()) || h.fragments().len() != 1 {
            continue;
        }
        // Every skeletal atom but one takes part in a double bond, and that one, which carries
        // the hydrogen the suffix speaks of, is where the centre goes.
        let doubles = |i: usize| h.bonds.iter().filter(|b| b.order == 2 && (b.a == i || b.b == i)).count();
        // Noncumulative: each atom takes part in one double bond, not two
        // ("cycloocta-1,3,5,7-tetraene", not the allene form of "cycloocta-1,2,4,6-tetraene").
        if (0..h.atoms.len()).any(|i| doubles(i) > 1) {
            continue;
        }
        let free: Vec<usize> = (0..h.atoms.len()).filter(|&i| doubles(i) == 0).collect();
        let [site] = free[..] else { continue };
        if h.atoms[site].el != crate::elements::C || h.implicit_h(site) < 1 + i32::from(dots == 2) {
            continue;
        }
        let mut d = h.clone();
        d.atoms[site].radical = dots;
        d.atoms[site].charge += charge;
        DELOC_READ.with(|f| f.set(true));
        return Some(formats::write_smiles(&d));
    }
    None
}

fn read_sites_name(name: &str, end: &str, sites: usize, dots: u8) -> Option<String> {
    let head = name.strip_suffix(end)?;
    let (stem, locants) = match head.strip_suffix('-').and_then(|h| h.rsplit_once('-')) {
        Some((stem, locs)) => {
            let locants: Vec<String> = locs.split(',').map(str::to_string).collect();
            if locants.len() != sites || !locants.iter().all(|l| l.starts_with(|c: char| c.is_ascii_digit())) {
                return None;
            }
            (stem.to_string(), locants)
        }
        // "methanide", "benzenide", "ethynediide": no locant, so where the sites stand must be
        // beyond doubt.
        None => (head.to_string(), Vec::new()),
    };
    // The hydride keeps the "e" the ending ate ("ethane-1,2-diyl", "methanide" → "methane").
    // One site bearing the whole charge ("methanediide" is CH₂²⁻), or one charge on each of
    // them ("propane-1,3-diide", P-73.1).
    let charge = if dots == 0 {
        if end == "diide" && sites == 1 { -2 } else { -1 }
    } else {
        0
    };
    for hyd in [format!("{stem}e"), stem.clone()] {
        let Some(h) = crate::names::name_to_structure(&hyd) else { continue };
        let h = formats::expand_labels(&h);
        // A cationic parent stands where the name carries both centres, as a zwitterion does
        // ("hydrazin-2-ium-1-ide", "pyridin-1-ium-2-ide", P-74.1.1); a negative charge of its
        // own, or an unpaired electron, is another matter.
        // A cationic parent stands where the name carries both centres, as a zwitterion does
        // ("hydrazin-2-ium-1-ide", "pyridin-1-ium-2-ide", P-74.1.1); an anionic one where a
        // radical centre follows the ionic one ("ethan-2-id-1-yl", "trimethylboranuidyl",
        // P-75.2). An unpaired electron of its own is another matter.
        if h.atoms.iter().any(|a| a.radical != 0) || (dots == 0 && h.atoms.iter().any(|a| a.charge < 0)) {
            continue;
        }
        let put = |d: &mut Doc, i: usize| {
            d.atoms[i].radical = dots;
            d.atoms[i].charge += charge as i8;
        };
        if locants.is_empty() {
            // With no locant the site must be beyond doubt: the one heteroatom the hydride is
            // named after ("dimethylphosphanide"), or a parent whose atoms are all alike
            // ("methanide", "benzenide", "ethanide").
            let cand: Vec<usize> = (0..h.atoms.len()).filter(|&i| h.implicit_h(i) > 0 && h.atoms[i].label.is_none()).collect();
            let hetero: Vec<usize> = cand.iter().copied().filter(|&i| h.atoms[i].el != crate::elements::C).collect();
            let alike = |i: usize, j: usize| {
                h.atoms[i].el == h.atoms[j].el && h.implicit_h(i) == h.implicit_h(j) && h.degree(i) == h.degree(j)
            };
            // As many places as there are centres, each with just the one hydrogen to give: they
            // can stand nowhere else ("ethynediide").
            if sites > 1 {
                if cand.len() != sites || cand.iter().any(|&i| h.implicit_h(i) != 1) {
                    continue;
                }
                let mut d = h.clone();
                for &i in &cand {
                    put(&mut d, i);
                }
                return Some(formats::write_smiles(&d));
            }
            let site = match hetero[..] {
                [x] => x,
                [] if cand.iter().all(|&i| alike(i, cand[0])) => *cand.first()?,
                _ => continue,
            };
            let mut d = h.clone();
            put(&mut d, site);
            return Some(formats::write_smiles(&d));
        }
        if stem.contains(|c: char| c.is_ascii_digit())
            && let Some(out) = by_chloro(&stem, &locants, dots, charge)
        {
            return Some(out);
        }
        let (_, map) = structure_to_name_raw(&h)?;
        let mut d = h.clone();
        let mut hit = 0;
        for l in &locants {
            // The site gives up a hydrogen, so it must have one to give.
            let Some((&i, _)) = map.iter().find(|(j, v)| *v == l && h.implicit_h(**j) > 0) else { continue };
            put(&mut d, i);
            hit += 1;
        }
        if hit == locants.len() {
            return Some(formats::write_smiles(&d));
        }
    }
    // The locants of such a name follow the parent the name itself chose, which need not be the
    // parent Formula gives the plain hydride ("1-phenyldodecane" it names as dodecylbenzene).
    // Naming those same places as chlorine atoms leaves the locants to the reader of an
    // ordinary name, and each chlorine then becomes a free valence.
    by_chloro(&stem, &locants, dots, charge)
}

/// The locants of such a name follow the parent the name itself chose, which need not be the one
/// Formula gives the plain hydride: where the stem carries locants of its own
/// ("cycloocta-3,5,7-triene-1,2-diide") its numbering is the name's, not the hydride's. Naming
/// those same places as chlorine atoms leaves the locants to the reader of an ordinary name, and
/// each chlorine then becomes a free valence or an anionic centre.
fn by_chloro(stem: &str, locants: &[String], dots: u8, charge: i8) -> Option<String> {
    if locants.is_empty() || (dots != 1 && charge == 0) || (dots == 1 && charge != 0) {
        return None;
    }
    let mult = crate::rules::MULT.get(locants.len()).copied()?;
    // A stereo descriptor of the whole name stays at its head ("(3Z,5Z,7Z)-1,2-dichloro…").
    let (pre, body) = match stem.strip_prefix('(').and_then(|r| r.split_once(")-")) {
        Some((desc, rest)) => (format!("({desc})-"), rest.to_string()),
        None => (String::new(), stem.to_string()),
    };
    for hyd in [format!("{body}e"), body.clone()] {
        let sep = if hyd.starts_with(|c: char| c.is_ascii_digit()) { "-" } else { "" };
        let cand = format!("{pre}{}-{mult}chloro{sep}{hyd}", locants.join(","));
        let Some(d) = crate::names::name_to_structure(&cand) else { continue };
        let got = match dots {
            1 => chlorines_as_dots(&d, locants.len()),
            _ => chlorines_as_charges(&d, locants.len(), charge),
        };
        if got.is_some() {
            return got;
        }
    }
    None
}

/// A structure with its chlorine atoms taken off and a free valence left in each one's place.
/// The same for the anionic centres of an "-ide" name: each chlorine's place gives up a hydron
/// instead, keeping the hydrogens the chlorine left.
fn chlorines_as_charges(d: &Doc, k: usize, charge: i8) -> Option<String> {
    let mut d = d.clone();
    let cls: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].el == 17 && d.neighbors(i).len() == 1).collect();
    if cls.len() != k {
        return None;
    }
    for &cl in &cls {
        let [centre] = d.neighbors(cl)[..] else { return None };
        d.atoms[centre].hydrogens = Some(d.implicit_h(centre).max(0) as u8);
        d.atoms[centre].charge += charge;
    }
    let keep = crate::doc::Selection { atoms: (0..d.atoms.len()).filter(|i| !cls.contains(i)).collect(), ..Default::default() };
    let out = d.extract(&keep);
    (out.atoms.iter().filter(|a| a.charge != 0).count() == k).then(|| formats::write_smiles(&out))
}

fn chlorines_as_dots(d: &Doc, k: usize) -> Option<String> {
    let mut d = d.clone();
    let cls: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].el == 17 && d.neighbors(i).len() == 1).collect();
    if cls.len() != k {
        return None;
    }
    for &cl in &cls {
        let [centre] = d.neighbors(cl)[..] else { return None };
        // The free valence stands where the chlorine was, so the hydrogens stay as they are:
        // counted before the dot goes on, which the count itself answers to.
        d.atoms[centre].hydrogens = Some(d.implicit_h(centre).max(0) as u8);
        d.atoms[centre].radical = 1;
    }
    let keep = crate::doc::Selection { atoms: (0..d.atoms.len()).filter(|i| !cls.contains(i)).collect(), ..Default::default() };
    let out = d.extract(&keep);
    (out.atoms.iter().filter(|a| a.radical != 0).count() == k).then(|| formats::write_smiles(&out))
}


/// The cations of the nitrogen characteristic groups (P-73.2.3): a hydride ion off the group's
/// nitrogen leaves "aminylium", "iminylium" or "amidylium" in place of the compound's suffix,
/// "methanaminylium", "acetamidylium", "1H-pyrrole-2-carboxamidylium".
const YLIUM_SUFFIXES: &[(&str, &str)] = &[("amine", "aminylium"), ("imine", "iminylium"), ("amide", "amidylium")];

fn suffix_ylium_name(d: &Doc) -> Option<String> {
    let sites: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].charge != 0).collect();
    let [i] = sites[..] else { return None };
    if d.atoms[i].charge != 1 || d.atoms[i].el != 7 || d.atoms.iter().any(|a| a.radical != 0) || d.atoms[i].label.is_some() || d.fragments().len() != 1 {
        return None;
    }
    // The compound the cation comes from carries the hydride ion that went.
    let mut parent = d.clone();
    parent.atoms[i].charge = 0;
    parent.atoms[i].hydrogens = Some(d.implicit_h(i).max(0) as u8 + 1);
    let name = structure_to_name_any(&parent)?;
    let name = match name.strip_suffix("aniline") {
        Some(head) => format!("{head}benzenamine"),
        None => name,
    };
    for &(word, ionic) in YLIUM_SUFFIXES {
        let Some(head) = name.strip_suffix(word) else { continue };
        let cand = format!("{head}{ionic}");
        if crate::names::name_to_structure(&cand).is_some_and(|b| same_with_dots(&b, d)) {
            return Some(cand);
        }
    }
    None
}

/// The same cation on more than one such group (P-73.5.1): "silanebis(aminylium)".
fn multi_suffix_ylium_name(d: &Doc) -> Option<String> {
    let sites: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].charge != 0).collect();
    let k = sites.len();
    if !(2..=4).contains(&k)
        || d.atoms.iter().any(|a| a.radical != 0)
        || d.fragments().len() != 1
        || sites.iter().any(|&i| d.atoms[i].charge != 1 || d.atoms[i].el != 7 || d.atoms[i].label.is_some())
    {
        return None;
    }
    let mut parent = d.clone();
    for &i in &sites {
        parent.atoms[i].charge = 0;
        parent.atoms[i].hydrogens = Some(d.implicit_h(i).max(0) as u8 + 1);
    }
    let name = structure_to_name_any(&parent)?;
    let mult = crate::rules::MULT.get(k).copied()?;
    let bis = crate::rules::MULT_COMPLEX.get(k).copied()?;
    for &(word, ionic) in YLIUM_SUFFIXES {
        let Some(head) = name.strip_suffix(word) else { continue };
        let Some(at) = head.rfind(mult) else { continue };
        let infix = &head[at + mult.len()..];
        if !infix.chars().all(|c| c.is_ascii_alphabetic()) {
            continue;
        }
        let cand = format!("{}{bis}({infix}{ionic})", &head[..at]);
        if crate::names::name_to_structure(&cand).is_some_and(|b| same_with_dots(&b, d)) {
            return Some(cand);
        }
    }
    None
}

/// The reverse of the two namers above.
fn read_suffix_ylium(name: &str) -> Option<String> {
    for &(word, ionic) in YLIUM_SUFFIXES {
        let Some(stem) = name.strip_suffix(ionic) else { continue };
        let Some(mut d) = crate::names::name_to_structure(&format!("{stem}{word}")) else { continue };
        let places = suffix_nitrogens(&d, &word[..word.len() - 1], 1);
        let [i] = places[..] else { continue };
        let h = d.implicit_h(i).max(0) as u8;
        if h < 1 {
            continue;
        }
        d.atoms[i].hydrogens = Some(h - 1);
        d.atoms[i].charge = 1;
        return Some(formats::write_smiles(&d));
    }
    None
}

fn read_multi_suffix_ylium(name: &str) -> Option<String> {
    let head = name.strip_suffix(')')?;
    for k in 2..=4usize {
        let (Some(bis), Some(mult)) = (crate::rules::MULT_COMPLEX.get(k), crate::rules::MULT.get(k)) else { continue };
        let Some((head, inner)) = head.rsplit_once(&format!("{bis}(")) else { continue };
        for &(word, ionic) in YLIUM_SUFFIXES {
            let Some(infix) = inner.strip_suffix(ionic) else { continue };
            if !infix.chars().all(|c| c.is_ascii_alphabetic()) {
                continue;
            }
            let Some(mut d) = crate::names::name_to_structure(&format!("{head}{mult}{infix}{word}")) else { continue };
            let places = suffix_nitrogens(&d, &word[..word.len() - 1], 1);
            if places.len() != k {
                continue;
            }
            for i in places {
                let h = d.implicit_h(i).max(0) as u8;
                d.atoms[i].hydrogens = Some(h - 1);
                d.atoms[i].charge = 1;
            }
            return Some(formats::write_smiles(&d));
        }
    }
    None
}

/// The anions of characteristic groups (P-72.2.2.2): the suffix the neutral compound takes, the
/// word the anion puts in its place, and the element the charge sits on. An amine gives
/// "aminide" and an imine "iminide", while a hydroxy compound and its chalcogen kin give "olate",
/// "thiolate", "selenolate" and "tellurolate". An amide is left out on purpose, the book holding
/// "amidide" too close to "amide" to be told apart; those anions are named as azanides.
const ANION_SUFFIXES: &[(&str, &str, u8)] = &[
    ("amine", "aminide", 7),
    ("imine", "iminide", 7),
    ("thiol", "thiolate", 16),
    ("selenol", "selenolate", 34),
    ("tellurol", "tellurolate", 52),
    ("ol", "olate", 8),
];

/// The word such an anion takes for the charge it carries: one hydron off gives "aminide" and
/// "thiolate", while both of a nitrogen's give "aminediide" (P-72.2.2.2.3). No hydroxy compound
/// has two to lose, so the chalcogens stop at one.
fn anion_word(word: &str, ionic: &str, el: u8, charge: i8) -> Option<String> {
    match charge {
        -1 => Some(ionic.to_string()),
        -2 if el == 7 => Some(format!("{}ediide", &word[..word.len() - 1])),
        _ => None,
    }
}

/// Where such an anion's charge can sit: the nitrogen an amine or imine suffix stands for, or
/// the chalcogen of a hydroxy compound, which carries a hydrogen and one single bond.
fn anion_sites(d: &Doc, word: &str, el: u8) -> Vec<usize> {
    if el == 7 {
        return suffix_nitrogens(d, &word[..word.len() - 1], 1);
    }
    (0..d.atoms.len())
        .filter(|&i| {
            let a = &d.atoms[i];
            let bonds: Vec<_> = d.bonds.iter().filter(|b| b.a == i || b.b == i).collect();
            a.el == el && a.charge == 0 && a.radical == 0 && a.label.is_none() && d.implicit_h(i) >= 1 && bonds.len() == 1 && bonds[0].order == 1
        })
        .collect()
}

/// An anion on the group a suffix stands for: "ethanaminide", "benzenethiolate",
/// "propan-2-olate" (P-72.2.2.2). The compound itself is named first, since its own name settles
/// the parent and the locants, and the suffix is then exchanged for the anion's word.
fn suffix_anion_name(d: &Doc) -> Option<String> {
    let sites: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].charge != 0).collect();
    let [i] = sites[..] else { return None };
    let charge = d.atoms[i].charge;
    if !(-2..0).contains(&charge) || d.atoms.iter().any(|a| a.radical != 0) || d.atoms[i].label.is_some() || d.fragments().len() != 1 {
        return None;
    }
    let mut parent = d.clone();
    parent.atoms[i].charge = 0;
    parent.atoms[i].hydrogens = Some(d.implicit_h(i).max(0) as u8 + (-charge) as u8);
    let name = structure_to_name_any(&parent)?;
    let name = match name.strip_suffix("aniline") {
        Some(head) => format!("{head}benzenamine"),
        None => name,
    };
    for &(word, ionic, el) in ANION_SUFFIXES {
        let Some(head) = name.strip_suffix(word) else { continue };
        let Some(tail) = anion_word(word, ionic, el, charge) else { continue };
        let cand = format!("{head}{tail}");
        if crate::names::name_to_structure(&cand).is_some_and(|b| same_with_dots(&b, d)) {
            return Some(cand);
        }
    }
    None
}

/// The same anion on more than one such group, the suffix multiplied (P-72.5.1):
/// "ethane-1,2-bis(aminide)", "benzene-1,2-bis(thiolate)".
fn multi_suffix_anion_name(d: &Doc) -> Option<String> {
    let sites: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].charge != 0).collect();
    let k = sites.len();
    if !(2..=4).contains(&k)
        || d.atoms.iter().any(|a| a.radical != 0)
        || d.fragments().len() != 1
        || sites.iter().any(|&i| d.atoms[i].charge != -1 || d.atoms[i].label.is_some())
    {
        return None;
    }
    let mut parent = d.clone();
    for &i in &sites {
        parent.atoms[i].charge = 0;
        parent.atoms[i].hydrogens = Some(d.implicit_h(i).max(0) as u8 + 1);
    }
    let name = structure_to_name_any(&parent)?;
    let mult = crate::rules::MULT.get(k).copied()?;
    let bis = crate::rules::MULT_COMPLEX.get(k).copied()?;
    for &(word, ionic, _) in ANION_SUFFIXES {
        let Some(head) = name.strip_suffix(word) else { continue };
        // The multiplier of the compound's name gives way to "bis", "tris" and the rest of the
        // suffix's own word follows it: "benzene-1,2-di|thiol" to "benzene-1,2-bis(thiolate)".
        let Some(at) = head.rfind(mult) else { continue };
        let infix = &head[at + mult.len()..];
        if !infix.chars().all(|c| c.is_ascii_alphabetic()) {
            continue;
        }
        let cand = format!("{}{bis}({infix}{ionic})", &head[..at]);
        if crate::names::name_to_structure(&cand).is_some_and(|b| same_with_dots(&b, d)) {
            return Some(cand);
        }
    }
    None
}

/// The reverse of `suffix_anion_name`: the compound is read and a hydron taken off the group.
fn read_suffix_anion(name: &str) -> Option<String> {
    for &(word, ionic, el) in ANION_SUFFIXES {
        for charge in [-1i8, -2] {
            let Some(tail) = anion_word(word, ionic, el, charge) else { continue };
            let Some(stem) = name.strip_suffix(&tail) else { continue };
            let Some(mut d) = crate::names::name_to_structure(&format!("{stem}{word}")) else { continue };
            let places = anion_sites(&d, word, el);
            let [i] = places[..] else { continue };
            let h = d.implicit_h(i).max(0) as u8;
            if (h as i8) < -charge {
                continue;
            }
            d.atoms[i].hydrogens = Some(h - (-charge) as u8);
            d.atoms[i].charge = charge;
            return Some(formats::write_smiles(&d));
        }
    }
    None
}

/// The reverse of `multi_suffix_anion_name`.
fn read_multi_suffix_anion(name: &str) -> Option<String> {
    let Some(head) = name.strip_suffix(')') else { return None };
    for k in 2..=4usize {
        let (Some(bis), Some(mult)) = (crate::rules::MULT_COMPLEX.get(k), crate::rules::MULT.get(k)) else { continue };
        let Some((head, inner)) = head.rsplit_once(&format!("{bis}(")) else { continue };
        for &(word, ionic, el) in ANION_SUFFIXES {
            let Some(infix) = inner.strip_suffix(ionic) else { continue };
            if !infix.chars().all(|c| c.is_ascii_alphabetic()) {
                continue;
            }
            let Some(mut d) = crate::names::name_to_structure(&format!("{head}{mult}{infix}{word}")) else { continue };
            let places = anion_sites(&d, word, el);
            if places.len() != k || places.iter().any(|&i| d.implicit_h(i) < 1) {
                continue;
            }
            for i in places {
                let h = d.implicit_h(i).max(0) as u8;
                d.atoms[i].hydrogens = Some(h - 1);
                d.atoms[i].charge = -1;
            }
            return Some(formats::write_smiles(&d));
        }
    }
    None
}

/// The ions of a single atom of a parent hydride, named after that hydride (P-72.2.2.2 (2),
/// P-73.1.1): the name, the element, the charge and the hydrogens it holds. An "-ide" says a
/// hydron was taken off, "-ium" that one was added and "-ylium" that a hydride ion went
/// instead. The hydroxide, amide and oxide ions keep the names they are known by, which the
/// reader takes alongside these.
const ATOM_IONS: &[(&str, u8, i8, u8)] = &[
    ("azanide", 7, -1, 2),
    ("azanediide", 7, -2, 1),
    ("azanium", 7, 1, 4),
    ("azanylium", 7, 1, 2),
    ("oxidanide", 8, -1, 1),
    ("oxidanium", 8, 1, 3),
    ("oxidanylium", 8, 1, 1),
    ("sulfanide", 16, -1, 1),
    ("sulfanium", 16, 1, 3),
    ("sulfanylium", 16, 1, 1),
    ("selanide", 34, -1, 1),
    ("selanium", 34, 1, 3),
    ("selanylium", 34, 1, 1),
    ("tellanide", 52, -1, 1),
    ("tellanylium", 52, 1, 1),
    ("phosphanide", 15, -1, 2),
    ("phosphanediide", 15, -2, 1),
    ("phosphanium", 15, 1, 4),
    ("phosphanylium", 15, 1, 2),
    ("arsanide", 33, -1, 2),
    ("arsanium", 33, 1, 4),
    ("arsanylium", 33, 1, 2),
    ("stibanide", 51, -1, 2),
    ("silanide", 14, -1, 3),
    ("silanylium", 14, 1, 3),
    ("germanide", 32, -1, 3),
    ("boranuide", 5, -1, 4),
    ("iodanium", 53, 1, 2),
    ("bromanium", 35, 1, 2),
    ("chloranium", 17, 1, 2),
    ("fluoranium", 9, 1, 2),
];

/// An ion of one atom by its hydride's name: "phosphanide", "oxidanylium", "azanium". The ions
/// whose own name Formula already gives (hydroxide, amide, oxide) are left to it.
fn atom_ion_name(d: &Doc) -> Option<String> {
    let [a] = &d.atoms[..] else { return None };
    if a.radical != 0 || a.label.is_some() || a.charge == 0 {
        return None;
    }
    let h = d.implicit_h(0).max(0) as u8;
    let word = ATOM_IONS.iter().find(|x| x.1 == a.el && x.2 == a.charge && x.3 == h)?.0;
    Some(word.to_string())
}

/// The reverse: the ion a hydride's own ionic name stands for.
fn read_atom_ion(name: &str) -> Option<String> {
    let &(_, el, charge, h) = ATOM_IONS.iter().find(|x| x.0 == name)?;
    let mut d = Doc::default();
    d.add_atom(Default::default(), el);
    d.atoms[0].charge = charge;
    d.atoms[0].hydrogens = Some(h);
    Some(formats::write_smiles(&d))
}

/// The radicals of an atom on its own, named after its hydride (P-71.1.1): the name, the
/// element and how many free valences it has.
const ATOM_RADICALS: &[(&str, u8, u8)] = &[
    ("oxidanyl", 8, 1),
    ("oxidanylidene", 8, 2),
    ("azanyl", 7, 1),
    ("azanylidene", 7, 2),
    ("sulfanyl", 16, 1),
    ("sulfanylidene", 16, 2),
    ("selanyl", 34, 1),
    ("selanylidene", 34, 2),
    ("tellanyl", 52, 1),
    ("phosphanyl", 15, 1),
    ("phosphanylidene", 15, 2),
    ("arsanyl", 33, 1),
    ("silanyl", 14, 1),
    ("fluoranyl", 9, 1),
    ("chloranyl", 17, 1),
    ("bromanyl", 35, 1),
    ("iodanyl", 53, 1),
];

/// The reverse of `radical_name`: the group of that name, its free valence as the radical.
fn read_radical(name: &str) -> Option<String> {
    // The polyvalent endings name a site each, with locants, and are read from the hydride;
    // the group parser would take "ethane-1,2-diyl" for a group of one attachment.
    if name.contains(' ') || name.len() < 5 || ["diyl", "triyl", "tetrayl", "diylidene", "triylidene"].iter().any(|e| name.ends_with(e)) {
        return None;
    }
    if let Some(&(_, el, dots)) = ATOM_RADICALS.iter().find(|x| x.0 == name) {
        let mut d = Doc::default();
        d.add_atom(Default::default(), el);
        d.atoms[0].radical = dots;
        return Some(formats::write_smiles(&d));
    }
    // A group's name on its own stands one enclosure level above the same group inside a
    // name, where the marks alternate ( → [ → { outwards: both spellings are read, enclosed
    // as a name writes them ("(diphenylmethylidene)") and a level down
    // ("2-phenyl-2-[(propan-2-yl)oxy]ethyl" as "…-2-((propan-2-yl)oxy)ethyl").
    let down: String = name.chars().map(|c| match c {
        '[' => '(',
        ']' => ')',
        '{' => '[',
        '}' => ']',
        c => c,
    }).collect();
    // The radical of a hydroxy group or its chalcogen analogue takes "oxyl" or "peroxyl" from
    // the prefix "oxy" or "peroxy" (P-71.3.4), so the prefix is the name without its final
    // letter: "methoxyl" is read as "methoxy" with the dot on the oxygen. "Aminoxyl" is the
    // book's own contraction of "aminooxyl", and its substituted forms want the enclosing
    // marks the prefix is written with ("[bis(chloromethyl)amino]oxy").
    let mut spellings = vec![name.to_string(), format!("({name})"), down.clone(), format!("({down})")];
    if let Some(head) = name.strip_suffix('l').filter(|h| h.ends_with("oxy")) {
        spellings.push(head.to_string());
        spellings.push(format!("({head})"));
        if let Some(sub) = head.strip_suffix("aminoxy") {
            spellings.push(format!("{sub}aminooxy"));
            spellings.push(format!("({sub}amino)oxy"));
        }
    }
    let smi = spellings.iter().find_map(|n| substituent_whole(n, 0))?;
    // An "-ylidene" group writes the double bond to the parent in front of it: that bond is
    // the two dots of a carbene.
    let (dots, smi) = match smi.strip_prefix('=') {
        Some(rest) => (2, rest.to_string()),
        None => (1, smi),
    };
    let mut d = formats::parse_smiles(&smi).ok()?;
    // The group's name attaches by its first atom. A prefix whose attachment is written as a
    // bracket atom ("[Se]C" for "methylselanyl") already carries the free valence the dot
    // stands for, which is this same species and no other.
    let had = d.atoms.first()?.radical;
    if d.atoms[0].charge != 0 || (had != 0 && had != dots) || d.fragments().len() != 1 {
        return None;
    }
    d.atoms[0].radical = dots;
    Some(formats::write_smiles(&d))
}

/// Run `f` and put the recorded numbering and parent back as they were: a name made inside
/// another name must not pass its own numbering off as the outer one's.
fn keep_numbering<T>(f: impl FnOnce() -> T) -> T {
    let numbering = LAST_NUMBERING.with(|l| l.borrow().clone());
    let parent = LAST_PARENT.with(|l| l.borrow().clone());
    let out = f();
    LAST_NUMBERING.with(|l| *l.borrow_mut() = numbering);
    LAST_PARENT.with(|l| *l.borrow_mut() = parent);
    out
}

/// `same_structure`, with the free valences counted too: that test compares the element, the
/// charge and the bonds, so two radicals of one skeleton would otherwise look alike. The dots
/// go in as a label, which it does compare.
pub(crate) fn same_with_dots(a: &Doc, b: &Doc) -> bool {
    let charges = |d: &Doc| {
        let mut v: Vec<(u8, i8)> = formats::expand_labels(d).atoms.iter().filter(|x| x.charge != 0).map(|x| (x.el, x.charge)).collect();
        v.sort_unstable();
        v
    };
    // A charge stays on the atom it is drawn on: "prop-1-en-2-olate" is not "propan-2-onide".
    if charges(a) != charges(b) {
        return false;
    }
    let mark = |d: &Doc| {
        let mut x = formats::expand_labels(d);
        for at in &mut x.atoms {
            if at.radical != 0 {
                at.label = Some(format!("\u{7}{}:{}", at.el, at.radical));
            }
        }
        x
    };
    crate::names::same_structure(&mark(a), &mark(b))
}

/// Every locant of a parent hydride's name, lowest first.
fn hydride_locants(map: &std::collections::HashMap<usize, String>) -> Vec<String> {
    let mut all: Vec<String> = map.values().cloned().collect();
    all.sort_by_key(|l| crate::hetero::locant_key(l));
    all.dedup();
    all
}

/// Sets of `k` locants out of `all`, lowest first.
fn locant_sets(all: &[String], k: usize) -> Vec<Vec<String>> {
    let mut out: Vec<Vec<String>> = Vec::new();
    let mut idx: Vec<usize> = (0..k).collect();
    if k == 0 || k > all.len() {
        return out;
    }
    loop {
        out.push(idx.iter().map(|&i| all[i].clone()).collect());
        if out.len() >= 200 {
            return out;
        }
        let mut i = k;
        loop {
            if i == 0 {
                return out;
            }
            i -= 1;
            if idx[i] != i + all.len() - k {
                break;
            }
        }
        idx[i] += 1;
        for j in i + 1..k {
            idx[j] = idx[j - 1] + 1;
        }
    }
}

/// A name built on a parent hydride: its name, the sites' locants and a suffix
/// ("ethane-1,2-diyl", "cyclopenta-2,4-dien-1-ide"). The lowest locants that give this very
/// structure back win, which is the rule for the free valences and the anion centres
/// (P-71.3, P-72.2). `d` is the species itself, `hydride` the parent it is named after.
fn sites_name(d: &Doc, hydride: &Doc, sites: usize, suffix: &str) -> Option<String> {
    if sites == 0 || sites > 4 {
        return None;
    }
    // The flag says an anion stands outside this sub-naming; a radical centre on a cation
    // leaves none, and that cation is the parent's own suffix ("propyloxidaniumyl", P-75.3.2).
    let anion = matches!(suffix, "ide" | "diide" | "uide") || d.atoms.iter().any(|a| a.charge < 0);
    let (name, map) = {
        ANION_PARENT.with(|a| a.set(anion));
        let r = structure_to_name_raw(hydride);
        ANION_PARENT.with(|a| a.set(false));
        r?
    };
    // A parent hydride alone: a name that already carries a suffix is not built on here.
    if name.contains(' ') || name.contains("acid") {
        return None;
    }
    let same = |cand: &str| crate::names::name_to_structure(cand).is_some_and(|b| same_with_dots(&b, d));
    let stem = match suffix.starts_with(|c: char| "aeiouy".contains(c)) {
        true => name.strip_suffix('e').unwrap_or(&name),
        false => &name,
    };
    // A site on a parent with one kind of position takes no locant: "methanide", "benzenide".
    // Nor do several anionic ones, where the parent has just as many places with one hydrogen
    // each, so that where they stand is beyond doubt: "ethynediide" (P-72.2.2.1). The reader
    // holds to that rule, so a name it will not take on those terms is not kept here. The
    // radicals of the characteristic groups have a form of their own ("methanebis(iminyl)",
    // P-71.3), so only the anions are written this way.
    if sites == 1 || suffix.ends_with("ide") {
        let cand = format!("{stem}{suffix}");
        if same(&cand) {
            return Some(cand);
        }
    }
    // The places such a name is built on are senior to the unsaturation and take the lower
    // locants (P-31.1.4.2.4), which the hydride's own numbering does not give them: where the
    // parent carries locants of its own, the name that cites those places as a suffix says which
    // they are ("cycloocta-3,5,7-triene-1,2-diide", not "cycloocta-1,3,5-triene-7,8-diide").
    if name.contains('-')
        && let Some(cand) = alcohol_sites_name(d, hydride, sites, suffix, &same)
    {
        return Some(cand);
    }
    let mut all = hydride_locants(&map);
    // A parent whose own numbering this namer did not record (the ylides' parent is named with
    // the cation as a prefix) still has its locants in the name: each is tried in turn, lowest
    // first, and only the one that reads back to this structure stands.
    if all.is_empty() && sites == 1 {
        all = (1..=12).map(|k| k.to_string()).collect();
    }
    if all.len() > 14 {
        return None;
    }
    for set in locant_sets(&all, sites) {
        let cand = format!("{stem}-{}-{suffix}", set.join(","));
        if same(&cand) {
            return Some(cand);
        }
    }
    // An ion whose own name needed no locant may need one here, the radical centre making its
    // places differ ("ethanide" alone, "ethan-2-id-1-yl" with the radical, P-75.2). Both
    // locants are then written, the radical's last, and each pair is tried in turn.
    if sites == 1 && matches!(suffix, "yl" | "ylidene") && !name.contains('-') && all.len() <= 12 {
        for (end, mid) in [("uide", "uid"), ("ide", "id"), ("ylium", "ylium"), ("ium", "ium")] {
            let Some(base) = name.strip_suffix(end) else { continue };
            for i in &all {
                for j in &all {
                    if i == j {
                        continue;
                    }
                    let cand = format!("{base}-{i}-{mid}-{j}-{suffix}");
                    if same(&cand) {
                        return Some(cand);
                    }
                }
            }
            break;
        }
    }
    // A free valence or an anion centre is senior to everything else the choice of parent
    // weighs (P-41), so the parent must be the one that carries the sites. Naming the hydride
    // on its own can pick another ("1-phenyldodecane" it names as dodecylbenzene), while a
    // hydroxy group at each site is a suffix, which the parent has to carry: that name says
    // which parent and which locants, and its own ending is exchanged for this one's.
    alcohol_sites_name(d, hydride, sites, suffix, &same)
}

/// The part of `sites_name` that reads the parent and the locants off the name of the alcohol
/// with a hydroxy group at each site.
fn alcohol_sites_name(d: &Doc, hydride: &Doc, sites: usize, suffix: &str, same: &dyn Fn(&str) -> bool) -> Option<String> {
    let places: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].radical != 0 || d.atoms[i].charge != 0).collect();
    if places.len() != sites || places.iter().any(|&i| hydride.implicit_h(i) < 1) {
        return None;
    }
    let mut alc = hydride.clone();
    for &i in &places {
        let o = alc.add_atom(alc.atoms[i].pos, 8);
        alc.add_bond(o, i, 1, Default::default())?;
    }
    let name = crate::names::structure_names(&alc).0?;
    let mult = crate::rules::MULT.get(sites).copied()?;
    let (head, locants) = name.strip_suffix("ol")?.strip_suffix(mult)?.strip_suffix('-')?.rsplit_once('-')?;
    if locants.split(',').count() != sites || !locants.chars().all(|c| c.is_ascii_digit() || c == ',') {
        return None;
    }
    let stem = match suffix.starts_with(|c: char| "aeiouy".contains(c)) {
        true => head.strip_suffix('e').unwrap_or(head),
        false => head,
    };
    let cand = format!("{stem}-{locants}-{suffix}");
    same(&cand).then_some(cand)
}

/// Radicals with more than one free valence, named after the parent hydride (P-71.2):
/// "ethane-1,2-diyl", "benzene-1,4-diyl", "propane-1,2,3-triyl", "pentane-2,4-diylidene".
/// The reverse of `read_suffix_radical`: a radical at the nitrogen of an amine, imine or amide
/// is named by putting the hydrogen back, naming that compound and writing "yl" or "ylidene"
/// after its suffix (P-71.3.2). The amine's systematic name carries the suffix, so aniline is
/// named as benzenamine here, as the book names its radical "benzenaminyl".
fn suffix_radical_name(d: &Doc) -> Option<String> {
    let sites: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].radical != 0).collect();
    let [r] = sites[..] else { return None };
    let dots = d.atoms[r].radical;
    if d.atoms[r].el != 7 || dots > 2 || d.atoms.iter().any(|a| a.charge != 0) || d.atoms[r].label.is_some() || d.fragments().len() != 1 {
        return None;
    }
    let mut parent = d.clone();
    parent.atoms[r].radical = 0;
    parent.atoms[r].hydrogens = Some(d.implicit_h(r).max(0) as u8 + dots);
    let name = structure_to_name_any(&parent)?;
    let name = match name.strip_suffix("aniline") {
        Some(head) => format!("{head}benzenamine"),
        None => name,
    };
    let stem = ["amine", "imine", "amide"].into_iter().find_map(|w| name.strip_suffix(w).map(|h| format!("{h}{}", &w[..w.len() - 1])))?;
    let cand = format!("{stem}{}", if dots == 1 { "yl" } else { "ylidene" });
    crate::names::name_to_structure(&cand).is_some_and(|b| same_with_dots(&b, d)).then_some(cand)
}

/// Acyl radicals at two or more centres (P-71.3.1): the name is the acyl group's own, the one
/// the acid's chloride carries — "benzene-1,4-dicarbonyl", "benzene-1,4-disulfinyl". So the
/// chloride is named here and the halide word taken off again.
fn acyl_polyradical_name(d: &Doc) -> Option<String> {
    let sites: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].radical != 0).collect();
    let k = sites.len();
    if !(2..=4).contains(&k) || d.atoms.iter().any(|a| a.charge != 0) || d.fragments().len() != 1 {
        return None;
    }
    // Every centre an acyl one: a chalcogen or nitrogen on it by a double bond (P-71.3.1).
    let acyl = |i: usize| {
        d.atoms[i].radical == 1
            && d.bonds.iter().any(|b| {
                let (x, y) = (b.a, b.b);
                b.order == 2 && (x == i || y == i) && matches!(d.atoms[if x == i { y } else { x }].el, 7 | 8 | 16 | 34 | 52)
            })
    };
    if !sites.iter().all(|&i| acyl(i)) {
        return None;
    }
    let mut chloride = d.clone();
    for &i in &sites {
        chloride.atoms[i].radical = 0;
        let cl = chloride.add_atom(chloride.atoms[i].pos, 17);
        chloride.add_bond(cl, i, 1, Default::default())?;
    }
    // The whole namer, since an acid halide's name is not built here.
    let name = crate::names::structure_names(&chloride).0?;
    let halide = format!(" {}chloride", crate::rules::MULT.get(k).copied()?);
    let cand = name.strip_suffix(&halide)?.to_string();
    crate::names::name_to_structure(&cand).is_some_and(|b| same_with_dots(&b, d)).then_some(cand)
}

/// The reverse of `read_multi_suffix_radical`: radicals at the nitrogens of two or more amide
/// or imine groups are named from the compound itself, with "bis(amidyl)" in place of its
/// "diamide" ending (P-71.3.3, method 1, which the book prefers where such a suffix exists).
/// Amines are not named this way: for those the book writes the assembly of P-71.4,
/// "(ethane-1,2-diyl)bis(aminyl)".
fn multi_suffix_radical_name(d: &Doc) -> Option<String> {
    let sites: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].radical != 0).collect();
    let k = sites.len();
    if !(2..=4).contains(&k) || d.atoms.iter().any(|a| a.charge != 0) || d.fragments().len() != 1 {
        return None;
    }
    let dots = d.atoms[sites[0]].radical;
    if sites.iter().any(|&i| d.atoms[i].radical != dots || d.atoms[i].el != 7 || d.atoms[i].label.is_some()) || dots > 2 {
        return None;
    }
    let mut parent = d.clone();
    for &i in &sites {
        parent.atoms[i].radical = 0;
        parent.atoms[i].hydrogens = Some(d.implicit_h(i).max(0) as u8 + dots);
    }
    let name = structure_to_name_any(&parent)?;
    let mult = crate::rules::MULT.get(k).copied()?;
    let bis = crate::rules::MULT_COMPLEX.get(k).copied()?;
    for word in ["amide", "imine"] {
        let Some(head) = name.strip_suffix(word) else { continue };
        // The multiplier sits before the suffix, with the rest of the suffix's own word after
        // it: "butanedi|amide", "benzene-1,2-di|carbox|amide".
        let Some(at) = head.rfind(mult) else { continue };
        let infix = &head[at + mult.len()..];
        if !infix.chars().all(|c| c.is_ascii_alphabetic()) {
            continue;
        }
        let stem = &word[..word.len() - 1];
        let cand = format!("{}{bis}({infix}{stem}{})", &head[..at], if dots == 1 { "yl" } else { "ylidene" });
        if crate::names::name_to_structure(&cand).is_some_and(|b| same_with_dots(&b, d)) {
            return Some(cand);
        }
    }
    None
}

/// A radical ion: both a radical and an ionic centre (P-75.2). The ion is named first, as a
/// parent of its own, and the radical suffix follows it with the final "e" elided:
/// "trimethylboranuidyl", "ethan-2-id-1-yl", "methyliumyl", "propyloxidaniumyl". The radical
/// centres take the lower locants, the ionic ones what is left.
fn radical_ion_name(d: &Doc) -> Option<String> {
    let rads: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].radical != 0).collect();
    if rads.is_empty() || rads.len() > 2 || d.fragments().len() != 1 {
        return None;
    }
    if !d.atoms.iter().any(|a| a.charge != 0) || d.atoms.iter().any(|a| a.label.is_some()) {
        return None;
    }
    let dots = d.atoms[rads[0]].radical;
    if rads.iter().any(|&i| d.atoms[i].radical != dots) {
        return None;
    }
    let word = match (rads.len(), dots) {
        (1, 1) => "yl",
        (1, _) => "ylidene",
        (2, 1) => "diyl",
        (2, _) => "diylidene",
        _ => return None,
    };
    let mut ion = d.clone();
    for &i in &rads {
        ion.atoms[i].radical = 0;
    }
    sites_name(d, &ion, rads.len(), word)
}

fn polyradical_name(d: &Doc) -> Option<String> {
    let sites: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].radical != 0).collect();
    if sites.len() < 2 || d.atoms.iter().any(|a| a.charge != 0) || d.fragments().len() != 1 {
        return None;
    }
    let dots = d.atoms[sites[0]].radical;
    if sites.iter().any(|&i| d.atoms[i].radical != dots) {
        return None;
    }
    let mut hydride = d.clone();
    for &i in &sites {
        hydride.atoms[i].radical = 0;
    }
    let word = match (sites.len(), dots) {
        (2, 1) => "diyl",
        (3, 1) => "triyl",
        (4, 1) => "tetrayl",
        (2, _) => "diylidene",
        (3, _) => "triylidene",
        _ => return None,
    };
    sites_name(d, &hydride, sites.len(), word)
}

/// Carbanions and the other anions of a parent hydride (P-72.2): "methanide", "benzenide",
/// "cyclopenta-2,4-dien-1-ide", "diphenylmethanediide". The hydride is the species with its
/// hydrogen back, so the namer's own numbering carries the locants.
fn hydride_ide_name(d: &Doc) -> Option<String> {
    let sites: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].charge < 0).collect();
    if sites.is_empty() || sites.len() > 2 || d.atoms.iter().any(|a| a.radical != 0) || d.fragments().len() != 1 {
        return None;
    }
    // A cation may stand beside the anion, as the ylides have it, where its own group names it:
    // the anion is the parent, the cation a prefix ("2-(trimethylphosphaniumyl)propan-2-ide",
    // P-74.1.3, P-74.2.1.1). Its charge then stays out of the parent's own count.
    if d.atoms.iter().any(|a| a.charge > 0) {
        let m = Mol::new(d)?;
        if !(0..m.el.len()).all(|i| m.chg[i] <= 0 || (onium_prefix_atom(&m, i) && m.el[i] != 7)) {
            return None;
        }
    }
    // Only a carbon or another atom the hydride names as itself; a ring nitrogen has its own
    // rule, and an oxygen anion is an olate.
    if sites.iter().any(|&i| !matches!(d.atoms[i].el, 6 | 14 | 15 | 32 | 33 | 50 | 51) || d.atoms[i].label.is_some()) {
        return None;
    }
    let charge: i32 = sites.iter().map(|&i| -(d.atoms[i].charge as i32)).sum();
    if charge > 2 || (sites.len() == 2 && charge != 2) {
        return None;
    }
    let mut hydride = d.clone();
    for &i in &sites {
        hydride.atoms[i].charge = 0;
    }
    // The anion centre decides the numbering (P-72.2), as the free valence does in a group of
    // the same shape: that group names it, its "-yl" made "-ide"
    // ("cyclopenta-2,4-dien-1-yl" → "cyclopenta-2,4-dien-1-ide").
    if sites.len() == 1 && charge == 1 {
        let mut rad = hydride.clone();
        rad.atoms[sites[0]].radical = 1;
        if let Some(cand) = radical_name(&rad)
            .and_then(|g| {
                let (stem, last) = g.strip_suffix("yl")?.strip_suffix('-')?.rsplit_once('-')?;
                last.starts_with(|c: char| c.is_ascii_digit()).then(|| format!("{stem}-{last}-ide"))
            })
            .filter(|cand| crate::names::name_to_structure(cand).is_some_and(|b| same_with_dots(&b, d)))
        {
            return Some(cand);
        }
    }
    // A contracted group name ("methyl", "phenyl") says no locant, so the parent hydride
    // names those: "methanide", "benzenide", "dimethylphosphanide".
    let word = if charge == 2 { "diide" } else { "ide" };
    sites_name(d, &hydride, sites.len(), word)
}

/// Cations two bonds short, named from the parent hydride with "bis(ylium)" (P-73.2.2):
/// "ethane-1,2-bis(ylium)", "propane-2,2-bis(ylium)". Kept only if the name reads back.
fn bis_ylium_name(d: &Doc) -> Option<String> {
    let sites: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].charge > 0).collect();
    if sites.is_empty() || d.atoms.iter().any(|a| a.charge < 0 || a.radical != 0) || d.fragments().len() != 1 {
        return None;
    }
    if sites.iter().map(|&i| d.atoms[i].charge as i32).sum::<i32>() != 2 {
        return None;
    }
    // The hydride the cation comes from: each charge gives its atom a hydrogen back.
    let mut h = d.clone();
    for &i in &sites {
        h.atoms[i].charge = 0;
        h.atoms[i].hydrogens = None;
    }
    let (parent, map) = {
        YLIUM_SITES.with(|y| *y.borrow_mut() = sites.clone());
        let r = structure_to_name_raw(&h);
        YLIUM_SITES.with(|y| y.borrow_mut().clear());
        r?
    };
    // A name of several words is no parent for this ("…yl …oate").
    if parent.contains(' ') {
        return None;
    }
    let mut locants: Vec<(u32, String)> = Vec::new();
    for &i in &sites {
        let l = map.get(&i)?;
        for _ in 0..d.atoms[i].charge {
            locants.push((locant_key(l), l.clone()));
        }
    }
    locants.sort();
    let cand = format!("{}-{}-bis(ylium)", parent, locants.iter().map(|x| x.1.clone()).collect::<Vec<_>>().join(","));
    let back = crate::names::name_to_structure(&cand)?;
    same_with_dots(&formats::expand_labels(&back), d).then_some(cand)
}

/// A cation that has lost a hydride ion, named with "-ylium" (P-73.2): "methylium",
/// "propan-2-ylium", "cyclohexylium", "methoxylium". The centre stands where a free valence
/// would, so the group of the same shape names it, with "ium" after it.
fn ylium_name(d: &Doc) -> Option<String> {
    let sites: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].charge > 0).collect();
    let [c] = sites[..] else { return None };
    if d.atoms[c].charge != 1 || d.atoms.iter().any(|a| a.charge < 0 || a.radical != 0) || d.fragments().len() != 1 {
        return None;
    }
    // Only a centre short of a bond, not an onium ion with a bond too many: those have their
    // own names ("trimethylsulfanium", "tetramethylammonium").
    let full = match d.atoms[c].el {
        6 | 14 | 32 | 50 | 82 => 4,
        7 | 15 | 33 | 51 | 83 | 5 => 3,
        8 | 16 | 34 | 52 => 2,
        9 | 17 | 35 | 53 => 1,
        _ => return None,
    };
    if d.bond_order_sum(c) + d.implicit_h(c) as i32 != full - 1 {
        return None;
    }
    // The name of the group the cation is short a bond of. `radical_name` would refuse the
    // substitutive prefixes, which name no radical (P-71.1.1), but a cation does take them
    // ("methoxylium"), so the group's name is made here.
    let group = {
        let mut h = d.clone();
        h.atoms[c].charge = 0;
        let dummy = h.add_atom(h.atoms[c].pos, crate::elements::C);
        h.add_bond(dummy, c, 1, Default::default())?;
        let m = Mol::new(&h)?;
        let groups = find_groups(&m)?;
        let desc = descs(&h);
        let subs = std::cell::RefCell::new(std::collections::HashMap::new());
        let namer = Namer { subs: &subs, m: &m, groups: &groups, principal: None, desc: &desc, doc: &h, main_ester: None, ester_set: None, all_esters: false, ium: None };
        let name = namer.sub_name(dummy, c, &HashSet::new())?;
        // A group's name is written enclosed inside a larger name; on its own it stands bare,
        // but only where the marks enclose the whole of it ("(2-chloroacetyl)oxy" keeps its).
        strip_paren(&name).to_string()
    };
    // "-yl" takes "ium"; a group whose name ends in "-oxy" takes "lium" ("methoxylium",
    // "tert-butylperoxylium", "(chloroacetyl)oxylium", P-73.2.2).
    let cand = if group.ends_with("yl") {
        format!("{group}ium")
    } else if group.ends_with("oxy") {
        format!("{group}lium")
    } else {
        return None;
    };
    let back = crate::names::name_to_structure(&cand)?;
    same_with_dots(&back, d).then_some(cand)
}

/// A free radical, named as the group of the same structure (P-71.1): "propyl", "benzoyl",
/// "naphthalen-2-yl", and with two dots on one atom "cyclohexylidene", "diphenylmethylidene".
/// The group's own namer does the work: a carbon is put where the free valence is, and the
/// group named from there.
/// The inside of a name that is wholly enclosed in one pair of marks, "(propan-2-yl)" giving
/// "propan-2-yl"; nothing where the first mark closes again before the end, as in
/// "(chloroacetyl)oxy", or where the name bears no marks at all.
fn enclosure_inner(name: &str) -> Option<&str> {
    let shut = match name.chars().next()? {
        '(' => ')',
        '[' => ']',
        '{' => '}',
        _ => return None,
    };
    let inner = name.strip_suffix(shut)?.strip_prefix(|_| true)?;
    let mut depth = 0i32;
    for c in inner.chars() {
        depth += i32::from("([{".contains(c)) - i32::from(")]}".contains(c));
        if depth < 0 {
            return None;
        }
    }
    (depth == 0).then_some(inner)
}

fn radical_name(d: &Doc) -> Option<String> {
    let sites: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].radical != 0).collect();
    let [r] = sites[..] else { return None };
    // A cation elsewhere in the structure is named by a prefix on this radical, the radical
    // centre being senior (P-75.4): "(1-methylpyridin-1-ium-2-yl)methyl". A charge on the
    // radical atom itself, or an anion anywhere, belongs to a name of its own (P-75.2).
    if d.atoms.iter().any(|a| a.charge < 0) || d.atoms[r].charge != 0 || d.atoms[r].label.is_some() || d.fragments().len() != 1 {
        return None;
    }
    // An atom on its own is named after its hydride (P-71.1.1): HO• is "oxidanyl", not the
    // substitutive prefix "hydroxy", and •O• is "oxidanylidene".
    if d.atoms.len() == 1 {
        if let Some(word) = ATOM_RADICALS.iter().find(|x| x.1 == d.atoms[r].el && x.2 == d.atoms[r].radical).map(|x| x.0) {
            return Some(word.to_string());
        }
    }
    // A chain of like chalcogens is named as that many of the hydride (P-71.1.1): HOO• is
    // "dioxidanyl", HSS• "disulfanyl".
    if d.atoms.len() >= 2 && d.atoms.len() <= 4 && d.atoms.iter().all(|a| a.el == d.atoms[r].el && a.label.is_none()) && d.bonds.iter().all(|b| b.order == 1) {
        if let Some(word) = ATOM_RADICALS.iter().find(|x| x.1 == d.atoms[r].el && x.2 == d.atoms[r].radical).map(|x| x.0) {
            let cand = format!("{}{word}", crate::rules::MULT.get(d.atoms.len()).copied().unwrap_or(""));
            if crate::names::name_to_structure(&cand).is_some_and(|b| same_with_dots(&b, d)) {
                return Some(cand);
            }
        }
    }
    let order = if d.atoms[r].radical >= 2 { 2 } else { 1 };
    let mut h = d.clone();
    h.atoms[r].radical = 0;
    let dummy = h.add_atom(h.atoms[r].pos, crate::elements::C);
    h.add_bond(dummy, r, order, Default::default())?;
    let m = Mol::new(&h)?;
    let groups = find_groups(&m)?;
    let desc = descs(&h);
    let subs = std::cell::RefCell::new(std::collections::HashMap::new());
    let namer = Namer { subs: &subs, m: &m, groups: &groups, principal: None, desc: &desc, doc: &h, main_ester: None, ester_set: None, all_esters: false, ium: None };
    let name = namer.sub_name(dummy, r, &HashSet::new())?;
    // A group's name is written enclosed inside a larger name; on its own it stands bare. Only
    // marks that enclose the whole of it come off: "(chloroacetyl)oxy" opens with one that
    // closes again in the middle, and is written as it stands.
    let bare = enclosure_inner(&name).map(str::to_string).unwrap_or(name);
    // A radical at the oxygen of a hydroxy group, an acid or a peroxide is named from that
    // group's own prefix, with "oxyl" or "peroxyl" in place of "oxy" or "peroxy" (P-71.3.4):
    // "methoxyl", "butanoyloxyl", "hexanoylperoxyl". "Aminooxyl" is written contracted, as
    // the book writes it: "aminoxyl", "bis(chloromethyl)aminoxyl".
    let bare = match bare.strip_suffix("oxy") {
        Some(head) if !head.is_empty() => {
            // The contraction leaves the amino prefix's own enclosing marks out, as the book
            // writes it: "[bis(chloromethyl)amino]oxy" gives "bis(chloromethyl)aminoxyl".
            let inner = enclosure_inner(head).filter(|h| h.ends_with("amino")).unwrap_or(head);
            let stem = inner.strip_suffix('o').filter(|h| h.ends_with("amin")).unwrap_or(inner);
            format!("{stem}oxyl")
        }
        _ => bare,
    };
    // Only the names that say a free valence: "methyl", "benzoyl", "sulfanyl",
    // "cyclohexylidene". The substitutive prefixes of an element ("chloro", "oxo", "hydroxy")
    // are no radical names — those species are named after their hydride (P-71.1.1), which is
    // another rule, so Formula leaves them unnamed rather than writing a prefix.
    if !["yl", "ylidene", "ylidyne"].iter().any(|e| bare.ends_with(e)) {
        return None;
    }
    // Only a name the reader gives the same structure back for.
    let back = crate::names::name_to_structure(&bare)?;
    same_with_dots(&back, d).then_some(bare)
}

/// The namer itself, for one molecule; the numbering of the outermost name is recorded. A chain
/// that skeletal replacement nomenclature asks for is tried first and, where no name can be built
/// on it after all, the molecule is named again without it.
fn structure_to_name_core(d: &Doc) -> Option<String> {
    if let Some(n) = structure_to_name_core_inner(d) {
        return Some(n);
    }
    if NO_REPL.with(|c| c.get()) {
        return None;
    }
    NO_REPL.with(|c| c.set(true));
    let r = structure_to_name_core_inner(d);
    NO_REPL.with(|c| c.set(false));
    r
}

fn structure_to_name_core_inner(d: &Doc) -> Option<String> {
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
        Fg::SulfinicAcid => m.chg[g.atoms[2]] < 0,
        Fg::Olate => true,
        _ => false,
    };
    // Among anions, the one from the senior acid: carboxylate, sulfonate, then olate.
    let anion_rank = |k: Fg| match k {
        Fg::Acid => 3,
        Fg::SulfonicAcid => 2,
        Fg::SulfinicAcid => 2,
        _ => 1,
    };
    let principal = groups.iter().filter(|g| anion(g)).map(|g| g.kind).max_by_key(|&k| anion_rank(k)).or_else(|| groups.iter().map(|g| g.kind).max());
    let desc = descs(d);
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
        let subs = std::cell::RefCell::new(std::collections::HashMap::new());
        let namer = Namer { subs: &subs, m: &m, groups: &groups, principal: Some(kind), desc: &desc, doc: d, main_ester: None, ester_set: None, all_esters: false, ium: Some(ium_systems[0]) };
        if let Some(n) = namer.name() {
            return Some(n);
        }
    }
    if !has_anion && ium_systems.len() > 1 {
        // Several ring cations: the parent is one of them, the larger, the others its groups.
        let mut best: Option<(std::cmp::Reverse<usize>, String)> = None;
        for &si in &ium_systems {
            let subs = std::cell::RefCell::new(std::collections::HashMap::new());
            let namer = Namer { subs: &subs, m: &m, groups: &groups, principal: None, desc: &desc, doc: d, main_ester: None, ester_set: None, all_esters: false, ium: Some(si) };
            if let Some(n) = namer.name() {
                let key = (std::cmp::Reverse(m.systems[si].atoms.len()), n);
                if best.as_ref().is_none_or(|b| key < *b) {
                    best = Some(key);
                }
            }
        }
        return best.map(|b| b.1);
    }
    let ium = if has_anion {
        None
    } else {
        // With no ring cation, a cation the parent chain carries names itself the same way.
        ium_systems.first().copied().or_else(|| (0..m.el.len()).any(|i| chain_cation(&m, i)).then_some(CHAIN_IUM))
    };
    let principal = if ium.is_some() { None } else { principal };
    let subs = std::cell::RefCell::new(std::collections::HashMap::new());
    let namer = Namer { subs: &subs, m: &m, groups: &groups, principal, desc: &desc, doc: d, main_ester: None, ester_set: None, all_esters: false, ium };
    // Esters of phosphoric acid, below carboxylic and sulfonic esters (P-41, P-67.1.3.1):
    // "triethyl phosphate", "diethyl hydrogen phosphate", "bis[phenyl(thiophen-2-yl)methyl] phosphate".
    // Phosphonic acids are acids, senior to all esters.
    if let Some(n) = fluoridodithioate_name(&m, &namer) {
        return Some(n);
    }
    // (A cation is senior to the ester: "(3-{[…phosphoryl]oxy}propyl)trimethylammonium".)
    // (Only a net cation: with an anion in the molecule too, the anion is senior.)
    let cation = m.chg.iter().sum::<i32>() > 0 && (0..m.el.len()).any(|i| m.chg[i] > 0 && !m.in_azide(i) && !(m.el[i] == 7 && m.adj[i].iter().any(|x| m.el[x.0] == 8 && m.chg[x.0] < 0)));
    if ium.is_none() && !cation {
        if let Some(n) = carbonate_name(&m, &namer) {
            return Some(n);
        }
        if let Some(n) = carbonic_replacement_name(&m, d) {
            return Some(n);
        }
        if let Some(n) = oxoacid_name(&m, &namer, d) {
            return Some(n);
        }
        if let Some(n) = nitrogen_acid_name(&m, &namer, d) {
            return Some(n);
        }
        if let Some(n) = halogen_ester_name(&m, &namer, d) {
            return Some(n);
        }
        if let Some(n) = hetero_imine_name(&m, &namer, d) {
            return Some(n);
        }
        if let Some(n) = hetero_one_name(&m, &namer, d) {
            return Some(n);
        }
        if let Some(n) = hydroxylamine_name(&m, &namer, d) {
            return Some(n);
        }
        if let Some(n) = diazene_oxide_name(&m, d) {
            return Some(n);
        }
        if let Some(n) = formazan_name(&m, &namer, d) {
            return Some(n);
        }
    }
    if ium.is_none() && !has_anion && !cation && principal.is_none_or(|k| k < Fg::SulfonicAcid) {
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
        // Also an atom that has taken a hydride ion: "trifluoro(phenyl)boranuide",
        // "difluoro(phenyl)sulfanuide", "tetramethylphosphanuide" (P-72.3).
        let uide: Vec<usize> = (0..m.el.len()).filter(|&i| uide_atom(&m, i)).collect();
        // And C⁻ with three groups outside rings: "dicyano(trifluoromethanesulfonyl)methanide" (P-72.2.2.1).
        let methanide: Vec<usize> = (0..m.el.len()).filter(|&i| methanide_c(&m, i)).collect();
        let single = match (&azanide[..], &uide[..], &methanide[..]) {
            ([p], [], []) => Some((*p, "azanide")),
            ([], [p], []) => Some((*p, uide_word(m.el[*p])?.0)),
            ([], [], [p]) => Some((*p, "methanide")),
            _ => None,
        };
        // A carbanion whose neighbours carry no characteristic group of their own takes its own
        // chain as the parent: the book names (CH₃)₂C⁻ "propan-2-ide" and keeps "methanide" for a
        // carbon whose groups make no parent chain ("dicyano(trifluoromethanesulfonyl)methanide",
        // P-72.2.2.1, P-74.2.1.1).
        if let ([], [], [c]) = (&azanide[..], &uide[..], &methanide[..]) {
            let plain = m.adj[*c].iter().all(|&(x, _)| groups.iter().all(|g| g.c != x && !g.atoms.contains(&x)));
            if plain {
                if let Some(n) = hydride_ide_name(d) {
                    return Some(n);
                }
            }
        }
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
    // Also halogen and amino groups on P⁺, and an O joined to a ring N:
    // "chloro(ethyl)di(phenyl)phosphonium", "[(1H-benzotriazol-1-yl)oxy]tri(pyrrolidin-1-yl)phosphonium".
    let p_alkoxy = |i: usize, x: usize| m.el[i] == 15 && ((m.el[x] == 8 && m.chg[x] == 0 && m.deg(x) == 2 && m.sys_of[x].is_none() && m.adj[x].iter().all(|y| y.0 == i || m.is_c(y.0) || (m.el[y.0] == 7 && m.sys_of[y.0].is_some()))) || (matches!(m.el[x], 17 | 35) && m.deg(x) == 1) || (m.el[x] == 7 && m.chg[x] == 0 && m.adj[x].iter().all(|y| y.1 == 1)));
    let onium_std = |el: u8| match el {
        7 | 15 | 33 | 51 | 83 => 4,
        8 | 16 | 34 | 52 => 3,
        9 | 17 | 35 | 53 => 2,
        _ => 0,
    };
    // An anion is senior to the cation (P-74.1), so while the parent hydride of one is being
    // named the onium centre stays a prefix: "2-(trimethylphosphaniumyl)propan-2-ide".
    if let Some(p) = (0..m.el.len()).filter(|_| !ANION_PARENT.with(|a| a.get())).find(|&i| {
        m.chg[i] == 1
            && m.deg(i) >= 1
            // A P⁺ with two bonds and nothing else is a phosphenium ion, named the same way.
            && (m.bonding(i) == onium_std(m.el[i]) || (m.el[i] == 15 && m.deg(i) == 2))
            && m.sys_of[i].is_none()
            && m.adj[i].iter().all(|x| x.1 == 1 && (m.is_c(x.0) || p_alkoxy(i, x.0) || (matches!(m.el[i], 9 | 17 | 35 | 53) && matches!(m.el[x.0], 9 | 17 | 35 | 53) && m.deg(x.0) == 1)))
    }) {
        // A quaternary ammonium ion is named from its amine, not as an "…ammonium"
        // ("N,N,N-trimethylmethanaminium", P-73.1.2.2).
        let from_amine = m.el[p] == 7 && principal == Some(Fg::Aminium) && m.adj[p].iter().all(|x| m.is_c(x.0) && x.1 == 1);
        // A second onium centre joined by a double bond is lost in a prefix (the protonated
        // carbonyl of "(1-oxidaniumylethylidene)oxidanium"), so that ion is left unnamed.
        let other_ylidene = (0..m.el.len()).any(|i| {
            i != p
                && m.chg[i] == 1
                && onium_std(m.el[i]) > 0
                && m.bonding(i) == onium_std(m.el[i])
                && m.adj[i].iter().any(|x| x.1 >= 2 && m.is_c(x.0))
                && m.adj[i].iter().all(|x| m.is_c(x.0))
        });
        if !has_anion && !from_amine && !other_ylidene && (principal.is_none() || principal == Some(Fg::Amine) || m.sys_of[p].is_none()) {
            let blocked = HashSet::from([p]);
            let mut prefixes = Vec::new();
            for &(x, _) in &m.adj[p] {
                prefixes.push(("1".to_string(), namer.sub_name(p, x, &blocked)?));
            }
            // "dimethyl(2-oxo-2-phenylethyl)sulfanium" (P-73.1.1.2).
            // "triphenylphosphanium" (P–H), "diphenyliodanium".
            // The hydride name with "-ium" is the PIN throughout (P-73.1.1): "phosphanium", not
            // "phosphonium"; "azanium", not "ammonium"; "trimethyloxidanium" (P-73.1.1.2).
            let base = onium_word(m.el[p]);
            // A halogen would run into the next group ("chloroethyl…"): each group enclosed.
            if m.adj[p].iter().any(|x| matches!(m.el[x.0], 9 | 17 | 35 | 53)) {
                let names: Vec<String> = prefixes.into_iter().map(|x| x.1).collect();
                return Some(format!("{}{}", mononuclear(&names), base));
            }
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
    // The other onium centres take the same shape, with a double or a triple bond to carbon:
    // "ethylideneoxidanium", "ethyl(propan-2-ylidene)oxidanium", "ethylidyneoxidanium".
    if !has_anion && ium.is_none() {
        let iminium: Vec<usize> = (0..m.el.len())
            .filter(|&i| onium_std(m.el[i]) > 0 && m.chg[i] == 1 && m.sys_of[i].is_none() && m.bonding(i) == onium_std(m.el[i]) && m.adj[i].iter().filter(|x| x.1 >= 2 && m.is_c(x.0)).count() == 1 && m.adj[i].iter().all(|x| m.is_c(x.0) && m.chg[x.0] == 0 && x.1 <= 3))
            // Not a guanidinium ion's =NH₂⁺ (named by guanidine_name).
            .filter(|&i| m.el[i] != 7 || m.deg(i) > 1 || m.adj[i].iter().filter(|x| x.1 == 2).all(|x| m.sys_of[x.0].is_some() || m.adj[x.0].iter().filter(|y| y.0 != i && m.el[y.0] == 7 && y.1 == 1 && m.chg[y.0] == 0).count() < 2))
            .collect();
        // (An azide's N⁺ is no other cation.)
        let others = (0..m.el.len()).any(|i| m.chg[i] > 0 && !iminium.contains(&i) && !m.in_azide(i) && !(m.el[i] == 7 && m.adj[i].iter().any(|x| x.1 == 2 && m.el[x.0] == 8)));
        if let ([p], false) = (&iminium[..], others) {
            let blocked = HashSet::from([*p]);
            let mut names = Vec::new();
            for &(x, _) in &m.adj[*p] {
                names.push(namer.sub_name(*p, x, &blocked)?);
            }
            return Some(format!("{}{}", mononuclear(&names), onium_word(m.el[*p])));
        }
    }
    // Phosphanes and phosphane oxides with no other main group: "triphenylphosphane",
    // "triphenylphosphane oxide". Not with a ring cation, which is senior.
    if principal.is_none() && ium.is_none() {
        // Also arsines, and sulfides and selenides: "triethylphosphine selenide".
        // Pentavalent P with single bonds to carbon and halogen atoms: "pentaphenyl-λ⁵-phosphane",
        // "trifluorodi(phenyl)-λ⁵-phosphane" (P-14.1.3).
        if let Some(p) = (0..m.el.len()).find(|&i| m.el[i] == 15 && m.chg[i] == 0 && m.sys_of[i].is_none() && ((m.deg(i) == 5 && m.adj[i].iter().all(|&(x, k)| k == 1 && (m.is_c(x) || matches!(m.el[x], 9 | 17 | 35 | 53) || alkoxy_on(&m, i, x)))) || (m.deg(i) == 4 && m.adj[i].iter().filter(|x| x.1 == 2 && m.el[x.0] == 7 && m.sys_of[x.0].is_none()).count() == 1 && m.adj[i].iter().all(|&(x, k)| (k == 2 && m.el[x] == 7) || (k == 1 && (m.is_c(x) || matches!(m.el[x], 9 | 17 | 35 | 53))))))) {
            // (Also with an =N group: "trichloro[(trimethylsilyl)imino]-λ⁵-phosphane".)
            if m.adj[p].iter().any(|x| m.is_c(x.0) || alkoxy_on(&m, p, x.0)) || m.deg(p) == 4 {
                let blocked = HashSet::from([p]);
                let mut names = Vec::new();
                for &(x, _) in &m.adj[p] {
                    names.push(namer.sub_name(p, x, &blocked)?);
                }
                return Some(format!("{}-λ⁵-phosphane", mononuclear(&names)));
            }
        }
        // One carbon group is enough: "phenylphosphane", "(propan-2-yl)phosphane oxide"
        // (phosphane ranks above carbon as a parent, P-44.1.2).
        if let Some(p) = (0..m.el.len()).find(|&i| matches!(m.el[i], 15 | 33) && m.chg[i] == 0 && m.sys_of[i].is_none() && m.adj[i].iter().filter(|x| m.is_c(x.0)).count() >= if m.el[i] == 15 { 1 } else { 2 }) {
            let chalcogen = m.adj[p].iter().find(|&&(o, k)| matches!(m.el[o], 8 | 16 | 34) && k == 2 && m.deg(o) == 1).map(|x| m.el[x.0]);
            let oxide = chalcogen.is_some();
            let tail = match chalcogen {
                Some(8) => " oxide",
                Some(16) => " sulfide",
                Some(34) => " selenide",
                _ => "",
            };
            // Arsenic: "triethylarsane oxide"; plain arsanes are named below as parent hydrides.
            // The PIN is "phosphane" (P-21.1.1, Table 21.1); the reader still takes "phosphine".
            let hydride = if m.el[p] == 15 { "phosphane" } else { "arsane" };
            if (m.el[p] == 15 || oxide) && m.adj[p].iter().all(|&(x, k)| m.is_c(x) && k == 1 || (oxide && matches!(m.el[x], 8 | 16 | 34) && k == 2)) {
                let blocked = HashSet::from([p]);
                let mut prefixes = Vec::new();
                for &(x, _) in &m.adj[p] {
                    if m.is_c(x) {
                        prefixes.push(("1".to_string(), namer.sub_name(p, x, &blocked)?));
                    }
                }
                // "triphenyl-λ⁵-phosphane": five bonds on the phosphorus, the hydrogens the
                // drawing states counted in (P-14.1.3).
                let head = assemble_list(&prefixes, true);
                let lam = namer.lambda_of(p).filter(|_| !oxide).map(|l| format!("{}{}-", if head.is_empty() { "" } else { "-" }, l)).unwrap_or_default();
                return Some(format!("{}{}{}{}", head, lam, hydride, tail));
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
                    for &(x, k) in &m.adj[p] {
                        if m.el[x] == 8 && m.deg(x) == 1 && k == 1 {
                            oh += 1;
                            continue;
                        }
                        names.push(namer.sub_name(p, x, &blocked)?);
                    }
                    // Arsonic and arsinic acids: "phenylarsonic acid", "diphenylarsinic acid"
                    // (P-67.1.1.1), not "phenyl-λ⁵-arsanetriol".
                    if m.el[p] == 33 && (1..=2).contains(&oh) && m.adj[p].iter().filter(|x| m.el[x.0] == 8 && x.1 == 2 && m.deg(x.0) == 1).count() == 1 {
                        let carbons: Vec<String> = names.iter().filter(|n| *n != "oxo").cloned().collect();
                        if carbons.len() == 3 - oh && names.len() == carbons.len() + 1 {
                            return Some(format!("{}{}", mononuclear(&carbons), if oh == 2 { "arsonic acid" } else { "arsinic acid" }));
                        }
                    }
                    let word = hydride_word(m.el[p], false)?;
                    // Five bonds on As, Sb or Bi: "difluorotri(phenyl)-λ⁵-bismuthane".
                    let word = if matches!(m.el[p], 33 | 51 | 83) && m.adj[p].iter().map(|x| x.1 as usize).sum::<usize>() == 5 { format!("-λ⁵-{word}") } else { word.to_string() };
                    let word = word.as_str();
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
        // Two S, Se or Te atoms joined by an oxygen, each with a carbon group and nothing else in
        // the molecule: "dimethyldithioxane", "methyl(phenyl)dithioxane" (P-21.2.3.1, P-68.4.2).
        {
            let plain = |a: usize| m.chg[a] == 0 && m.sys_of[a].is_none() && m.deg(a) == 2 && m.iso[a] == 0 && m.adj[a].iter().all(|y| y.1 == 1);
            let hetero: Vec<usize> = (0..m.el.len()).filter(|&i| !m.is_c(i) && m.el[i] != 1).collect();
            let mid = hetero.iter().copied().find(|&o| m.el[o] == 8);
            if let (3, Some(o)) = (hetero.len(), mid) {
                let (x1, x2) = (m.adj[o][0].0, m.adj[o].get(1).map(|y| y.0).unwrap_or(o));
                let word = match m.el[x1] {
                    16 => "dithioxane",
                    34 => "diselenoxane",
                    52 => "ditelluroxane",
                    _ => "",
                };
                let carbon = |x: usize| m.adj[x].iter().map(|y| y.0).find(|&y| y != o).filter(|&c| m.is_c(c));
                let end = |x: usize| m.chg[x] == 0 && m.sys_of[x].is_none() && m.iso[x] == 0 && m.adj[x].iter().all(|y| y.1 == 1) && ((m.deg(x) == 2 && carbon(x).is_some()) || m.deg(x) == 1);
                if !word.is_empty() && x1 != x2 && m.el[x1] == m.el[x2] && plain(o) && end(x1) && end(x2) && m.chg.iter().all(|&c| c == 0) {
                    let mut items = Vec::new();
                    for x in [x1, x2] {
                        if let Some(c) = carbon(x) {
                            items.push((String::new(), namer.sub_name(x, c, &HashSet::from([x]))?));
                        }
                    }
                    if !items.is_empty() {
                        return Some(format!("{}{}", locant_head(&items), word));
                    }
                }
            }
        }
        // One chalcogen past its bonding number, carrying nothing but carbon groups:
        // "methyl-λ⁶-sulfane", "diphenyl-λ⁴-sulfane" (P-14.1.3, P-21.1.1).
        let chalc: Vec<usize> = (0..m.el.len())
            .filter(|&i| matches!(m.el[i], 16 | 34 | 52) && m.sys_of[i].is_none() && m.hypervalent(i) && m.h[i] > 0 && m.adj[i].iter().all(|y| m.is_c(y.0) && y.1 == 1))
            .collect();
        if let [p] = chalc[..] {
            if !(0..m.el.len()).any(|i| i != p && m.el[i] != 6 && !matches!(m.el[i], 1)) {
                let blocked = HashSet::from([p]);
                let mut prefixes = Vec::new();
                for &(x, _) in &m.adj[p] {
                    prefixes.push(("1".to_string(), namer.sub_name(p, x, &blocked)?));
                }
                let word = match m.el[p] {
                    16 => "sulfane",
                    34 => "selane",
                    _ => "tellane",
                };
                let lam = namer.lambda_of(p)?;
                let head = assemble_list(&prefixes, true);
                return Some(format!("{}{}{}-{}", head, if head.is_empty() { "" } else { "-" }, lam, word));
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
    // A carboxylic ester whose other groups can't all be prefixes (a carbamate on an
    // N–O–SO₂R): the sulfonic ester as the ester instead, "butyl(methoxycarbonyl)amino
    // methanesulfonate".
    namer.name().or_else(|| {
        (principal == Some(Fg::Ester) && groups.iter().any(|g| g.kind == Fg::SulfonicEster)).then(|| Namer { subs: &subs, principal: Some(Fg::SulfonicEster), ..namer }.name()).flatten()
    })
}

/// How senior a ring system is as a parent (P-44.2.1.2): one with nitrogen first; without, the
/// one with the earliest heteroatom of O, S, Se, Te, P, As, Sb, Bi, Si, Ge, Sn, Pb, B; then the
/// one with more rings. Chains get the lowest value (rings are already preferred to them).
fn ring_seniority(m: &Mol, p: &Parent) -> (usize, usize, usize) {
    // Rings and chains in one order (P-44.1.2.2): rings with nitrogen, chains with nitrogen,
    // rings with another heteroatom (in the order below), chains with one, carbocycles, then
    // chains of carbon.
    const ORDER: [u8; 13] = [5, 82, 50, 32, 14, 83, 51, 33, 15, 52, 34, 16, 8];
    let set: HashSet<usize> = p.atoms.iter().copied().collect();
    let ring = p.sys.is_some();
    let has_n = p.atoms.iter().any(|&i| m.el[i] == 7);
    let hetero = p.atoms.iter().filter_map(|&i| ORDER.iter().position(|&e| e == m.el[i]).map(|k| k + 1)).max().unwrap_or(0);
    let group = match (has_n, hetero > 0, ring) {
        (true, _, true) => 5,
        (true, _, false) => 4,
        (false, true, true) => 3,
        (false, true, false) => 2,
        (false, false, true) => 1,
        (false, false, false) => 0,
    };
    let bonds = p.atoms.iter().map(|&i| m.adj[i].iter().filter(|y| set.contains(&y.0)).count()).sum::<usize>() / 2;
    let rings = (bonds + 1).saturating_sub(p.atoms.len());
    (group, hetero, rings)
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
            _ if is_complex(a) || a.contains('(') || MULT.iter().any(|m| m.len() > 1 && a.starts_with(m)) || substituted_alkyl(a) => format!("{}({})", mult_enclosed(k, a), a),
            // A hyphen before an italicised prefix: "di-tert-butyl dicarbonate" (P-16.3.3).
            _ if a.starts_with("tert-") || a.starts_with("sec-") => format!("{}-{}", MULT[k], a),
            _ => format!("{}{}", MULT[k], a),
        });
        i += k;
    }
    words
}

/// Alkyl words with the locant of their own acid group, alike ones multiplied and their
/// locants together: "1-benzyl 2-tert-butyl", "1,1-diethyl 3-methyl" (P-65.6.3.2.1).
fn ester_words_at(mut alkyls: Vec<(String, String)>) -> Vec<String> {
    alkyls.sort_by(|a, b| alpha_cmp(&a.1, &b.1).then_with(|| locant_key(&a.0).cmp(&locant_key(&b.0))));
    let mut words: Vec<String> = Vec::new();
    let mut i = 0;
    while i < alkyls.len() {
        let k = alkyls[i..].iter().take_while(|a| a.1 == alkyls[i].1).count();
        let locs: Vec<String> = alkyls[i..i + k].iter().map(|a| a.0.clone()).collect();
        // A composite group name is enclosed when a locant is written before it:
        // "5-[(2E)-3,7-dimethylocta-2,6-dien-1-yl]", but "1-tert-butyl".
        let g = ester_words(vec![alkyls[i].1.clone(); k]).join("");
        let g = if k == 1 && is_complex(&g) { format!("({g})") } else { g };
        words.push(format!("{}-{}", locs.join(","), g));
        i += k;
    }
    words
}

/// Symmetry classes of the atoms outside `skip`, by refining atom invariants: two acid groups
/// in one class are alike, so an ester of them needs no locants.
fn symmetry_classes(m: &Mol, skip: &HashSet<usize>) -> Vec<u64> {
    use std::hash::{Hash, Hasher};
    let hash = |v: &dyn Fn(&mut std::collections::hash_map::DefaultHasher)| {
        let mut h = std::collections::hash_map::DefaultHasher::new();
        v(&mut h);
        h.finish()
    };
    let n = m.el.len();
    let nb_of = |i: usize| m.adj[i].iter().filter(|x| !skip.contains(&x.0)).copied().collect::<Vec<_>>();
    let mut c: Vec<u64> = (0..n).map(|i| hash(&|h| (m.el[i], m.chg[i], m.iso[i], nb_of(i).len()).hash(h))).collect();
    for _ in 0..n.max(1) {
        let next: Vec<u64> = (0..n)
            .map(|i| {
                let mut nb: Vec<(u64, u8)> = nb_of(i).iter().map(|&(j, o)| (c[j], if m.aro.contains(&(i.min(j), i.max(j))) { 4 } else { o })).collect();
                nb.sort_unstable();
                hash(&|h| (c[i], &nb).hash(h))
            })
            .collect();
        let classes = |v: &[u64]| v.iter().enumerate().filter(|(i, _)| !skip.contains(i)).map(|x| x.1).collect::<HashSet<_>>().len();
        let stop = classes(&next) == classes(&c);
        c = next;
        if stop {
            break;
        }
    }
    c
}

/// An alkyl group with a prefix of its own and no locant ("cyanomethyl", "cyclohexylmethyl"):
/// multiplied with "bis" (P-16.9.2), as "dicyanomethyl" would be CH(CN)₂.
fn substituted_alkyl(a: &str) -> bool {
    let Some(stem) = STEMS.iter().filter(|s| !s.is_empty() && a.ends_with(&format!("{s}yl"))).max_by_key(|s| s.len()) else { return false };
    let before = &a[..a.len() - stem.len() - 2];
    !before.is_empty() && !["iso", "cyclo", "tert-", "sec-", "neo", "tert-butyl", "n-"].contains(&before)
}

/// The name of a phosphoric ester: its one P(=O) with three O, each O–H, O⁻ or O–C (an ester
/// group outside rings), at least one an ester.
/// Esters of sulfuric acid: "propyl hydrogen sulfate", "dimethyl sulfate", and the anion of a
/// monoester, "3-(trimethylazaniumyl)propyl sulfate" (P-67.1.3.1).
fn sulfate_ester_name(m: &Mol, namer: &Namer) -> Option<String> {
    let centres: Vec<usize> = (0..m.el.len())
        .filter(|&s| m.el[s] == 16 && m.chg[s] == 0 && m.sys_of[s].is_none() && m.adj[s].iter().all(|x| m.el[x.0] == 8) && ((m.deg(s) == 4 && m.adj[s].iter().filter(|x| x.1 == 2 && m.deg(x.0) == 1).count() == 2) || (m.deg(s) == 3 && m.adj[s].iter().filter(|x| x.1 == 2 && m.deg(x.0) == 1).count() == 1)))
        .collect();
    let [s] = centres[..] else { return None };
    // A sulfite diester R–O–S(=O)–O–R′: "2-fluoroethyl … sulfite".
    let sulfite = m.deg(s) == 3;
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
                // Also a silyl ester: "bis(trimethylsilyl) sulfate".
                if !m.is_c(c) && m.el[c] != 14 {
                    return None;
                }
                alkyls.push(strip_paren(&namer.sub_name(o, c, &HashSet::from([o, s]))?).to_string());
            }
            _ => return None,
        }
    }
    if alkyls.is_empty() || (sulfite && (alkyls.len() != 2 || hydrogens > 0)) {
        return None;
    }
    let h = if hydrogens == 1 { "hydrogen " } else { "" };
    Some(format!("{} {}{}", ester_words(alkyls).join(" "), h, if sulfite { "sulfite" } else { "sulfate" }))
}

/// The oxoacids of phosphorus, arsenic, antimony and boron, by the names the recommendations
/// keep for them, and their replacement forms (P-67.1): "methylphosphonic acid",
/// "diethylphosphinic acid", "phenylboronic acid", "methylphosphonothioic acid",
/// "phenylphosphonochloridic acid", "diphenylphosphinothious acid", "ethylstibinic acid". How
/// many acid groups the centre carries says which name: three "phosphoric", two "phosphonic",
/// one "phosphinic"; a double bond makes it "-ic", none "-ous" (boron, which has none, is "-ic").
const OXOACID_STEMS: &[(u8, [&str; 4])] = &[
    (15, ["", "phosphin", "phosphon", "phosphor"]),
    (33, ["", "arsin", "arson", "arsor"]),
    (51, ["", "stibin", "stibon", "stibor"]),
    (5, ["", "borin", "boron", "bor"]),
    // Sulfur's own two-slot acids; a carbon group on the centre makes it a sulfonic or sulfinic
    // acid, which is named as a chain or ring instead.
    (16, ["", "", "sulfur", ""]),
];

/// Formazan, a retained name for HN=N–CH=N–NH₂ whose five places are numbered along the chain
/// (P-68.3.1.3.5): the nitrogens doubly bonded to each other are 1 and 2, the carbon 3, and the
/// nitrogens of the arm doubly bonded to it 4 and 5. "3,5-diphenylformazan".
fn formazan_name(m: &Mol, namer: &Namer, d: &Doc) -> Option<String> {
    if m.el.iter().filter(|&&e| e == 7).count() != 4 {
        return None;
    }
    let plain = |i: usize| m.el[i] == 7 && m.chg[i] == 0 && m.iso[i] == 0 && m.sys_of[i].is_none();
    for c3 in (0..m.el.len()).filter(|&i| m.is_c(i) && m.sys_of[i].is_none() && m.deg(i) <= 3) {
        // The arm doubly bonded to the carbon, and the one whose nitrogens are doubly bonded.
        let Some(n4) = m.adj[c3].iter().find(|y| y.1 == 2 && plain(y.0) && m.deg(y.0) == 2).map(|y| y.0) else { continue };
        let Some(n5) = m.adj[n4].iter().find(|y| y.0 != c3 && y.1 == 1 && plain(y.0)).map(|y| y.0) else { continue };
        let Some(n2) = m.adj[c3].iter().find(|y| y.1 == 1 && plain(y.0) && m.deg(y.0) == 2 && m.adj[y.0].iter().any(|z| z.0 != c3 && z.1 == 2 && plain(z.0))).map(|y| y.0) else { continue };
        let Some(n1) = m.adj[n2].iter().find(|y| y.0 != c3 && y.1 == 2 && plain(y.0)).map(|y| y.0) else { continue };
        let chain = HashSet::from([n1, n2, c3, n4, n5]);
        if m.deg(n1) > 2 || m.deg(n5) > 2 {
            continue;
        }
        // The nitrogens of the chain are the parent's own; a characteristic group anywhere else
        // names the parent instead.
        if namer.groups.iter().any(|g| g.atoms.iter().any(|a| !chain.contains(a))) {
            return None;
        }
        let mut items: Vec<(String, String)> = Vec::new();
        for (centre, loc) in [(n1, "1"), (n2, "2"), (c3, "3"), (n5, "5")] {
            for &(x, k) in &m.adj[centre] {
                if chain.contains(&x) {
                    continue;
                }
                if k != 1 || !m.is_c(x) {
                    return None;
                }
                items.push((loc.to_string(), namer.sub_name(centre, x, &chain)?));
            }
        }
        let cand = format!("{}formazan", locant_head(&items));
        let back = name_to_structure(&cand)?;
        if crate::names::same_structure(&formats::expand_labels(&back), &formats::expand_labels(d)) {
            return Some(cand);
        }
    }
    None
}

/// The reverse of `formazan_name`.
fn read_formazan(name: &str) -> Option<String> {
    let head = name.strip_suffix("formazan")?;
    let head = head.strip_suffix('-').unwrap_or(head);
    let mut on: [String; 4] = Default::default();
    for (loc, g) in locant_prefixes(head, &["1", "2", "3", "5"])? {
        let i = match loc.as_str() {
            "1" => 0,
            "2" => 1,
            "3" => 2,
            "5" => 3,
            _ => return None,
        };
        on[i].push_str(&format!("({})", g));
    }
    Some(format!("N{}=N{}C{}=NN{}", on[0], on[1], on[2], on[3]))
}

/// Azoxy compounds are named as the oxides of their diazenes (P-68.3.1.3.3.1):
/// "diphenyldiazene oxide", "1-(1-chloronaphthalen-2-yl)-2-phenyldiazene 2-oxide". The diazene
/// itself is named without the oxygen, and the locant of the oxide is the one that reads back.
fn diazene_oxide_name(m: &Mol, d: &Doc) -> Option<String> {
    let charged: Vec<usize> = (0..m.el.len()).filter(|&i| m.chg[i] != 0).collect();
    let [np, oi] = charged[..] else { return None };
    let (np, oi) = if m.el[np] == 7 { (np, oi) } else { (oi, np) };
    if m.el[np] != 7 || m.chg[np] != 1 || m.deg(np) != 3 || m.sys_of[np].is_some() || m.iso[np] != 0 {
        return None;
    }
    if m.el[oi] != 8 || m.chg[oi] != -1 || m.deg(oi) != 1 || m.adj[oi][0].0 != np || m.iso[oi] != 0 {
        return None;
    }
    let n2 = m.adj[np].iter().find(|y| y.1 == 2 && m.el[y.0] == 7 && m.chg[y.0] == 0 && m.deg(y.0) == 2 && m.sys_of[y.0].is_none())?.0;
    if m.adj[np].iter().any(|y| y.0 != oi && y.0 != n2 && !m.is_c(y.0)) || m.adj[n2].iter().any(|y| y.0 != np && !m.is_c(y.0)) {
        return None;
    }
    // The same structure with the oxygen taken off the nitrogen.
    if d.atoms.len() != m.el.len() || d.atoms.iter().zip(&m.el).any(|(a, &e)| a.el != e) {
        return None;
    }
    let mut plain = d.clone();
    plain.atoms[np].charge = 0;
    plain.atoms.remove(oi);
    plain.bonds.retain(|b| b.a != oi && b.b != oi);
    for b in &mut plain.bonds {
        b.a -= usize::from(b.a > oi);
        b.b -= usize::from(b.b > oi);
    }
    let inner = structure_to_name(&plain)?;
    if !inner.ends_with("diazene") {
        return None;
    }
    // "oxide" with no locant where the two sides are alike, and otherwise the locant of the
    // nitrogen that carries it, which only the reading back can tell.
    for cand in [format!("{} oxide", inner), format!("{} 1-oxide", inner), format!("{} 2-oxide", inner)] {
        if let Some(back) = name_to_structure(&cand) {
            if crate::names::same_structure(&formats::expand_labels(&back), &formats::expand_labels(d)) {
                return Some(cand);
            }
        }
    }
    None
}

/// The reverse of `diazene_oxide_name`: the diazene with its oxygen put back on.
fn read_diazene_oxide(name: &str) -> Option<String> {
    let (body, loc) = ["1-oxide", "2-oxide", "oxide"]
        .iter()
        .find_map(|w| name.strip_suffix(w).map(|b| (b.trim_end(), w.as_bytes()[0])))?;
    // A name with descriptors is read without them first and they are drawn afterwards.
    if !body.ends_with("diazene") || without_descriptors(body) != body {
        return None;
    }
    let smi = name_to_smiles(body)?;
    if !smi.starts_with('N') {
        return None;
    }
    // The second nitrogen of the chain: the one the double bond outside any branch leads to.
    let mut depth = 0i32;
    let mut n2 = None;
    for (i, c) in smi.char_indices() {
        match c {
            '(' => depth += 1,
            ')' => depth -= 1,
            '=' if depth == 0 && smi[i..].starts_with("=N") => {
                n2 = Some(i + 1);
                break;
            }
            _ => {}
        }
    }
    // Where the two sides are alike either nitrogen carries it.
    let at = if loc == b'2' { n2? } else { 0 };
    Some(format!("{}[N+]([O-]){}", &smi[..at], &smi[at + 1..]))
}

/// Hydroxylamine and its substituted forms, a retained name whose two atoms take the italic
/// locants N and O (P-68.3.1.1.1): "O-methylhydroxylamine", "N,O-dimethylhydroxylamine",
/// "O-(methanesulfinyl)hydroxylamine".
fn hydroxylamine_name(m: &Mol, namer: &Namer, d: &Doc) -> Option<String> {
    let ns: Vec<usize> = (0..m.el.len()).filter(|&i| m.el[i] == 7).collect();
    let [n] = ns[..] else { return None };
    if m.chg[n] != 0 || m.iso[n] != 0 || m.sys_of[n].is_some() || m.adj[n].iter().any(|x| x.1 != 1) {
        return None;
    }
    // Only the amine group of the nitrogen itself; anything more senior names the parent.
    if namer.groups.iter().any(|g| !matches!(g.kind, Fg::Amine)) {
        return None;
    }
    let o = m.adj[n].iter().find(|x| m.el[x.0] == 8).map(|x| x.0)?;
    if m.chg[o] != 0 || m.iso[o] != 0 || m.deg(o) != 2 || m.sys_of[o].is_some() {
        return None;
    }
    let mut items: Vec<(String, String)> = Vec::new();
    for (centre, letter) in [(n, "N"), (o, "O")] {
        for &(x, _) in &m.adj[centre] {
            if x == n || x == o {
                continue;
            }
            if !m.is_c(x) {
                return None;
            }
            items.push((letter.to_string(), namer.sub_name(centre, x, &HashSet::from([n, o]))?));
        }
    }
    // With a group on the nitrogen the compound is an amine, "N-methoxymethanamine"
    // (P-68.3.1.1.1.3); hydroxylamine is the parent for groups on the oxygen alone.
    if items.is_empty() || items.iter().any(|x| x.0 == "N") {
        return None;
    }
    let cand = format!("{}hydroxylamine", locant_head(&items));
    let back = name_to_structure(&cand)?;
    crate::names::same_structure(&formats::expand_labels(&back), &formats::expand_labels(d)).then_some(cand)
}

/// The reverse of `hydroxylamine_name`.
fn read_hydroxylamine(name: &str) -> Option<String> {
    let head = name.strip_suffix("hydroxylamine")?;
    let head = head.strip_suffix('-').unwrap_or(head);
    let mut on_n = String::new();
    let mut on_o = String::new();
    for (loc, g) in locant_prefixes(head, &["n", "o"])? {
        match loc.as_str() {
            "n" => on_n.push_str(&format!("({})", g)),
            "o" => on_o.push_str(&format!("({})", g)),
            _ => return None,
        }
    }
    Some(format!("N{}O{}", on_n, on_o))
}

/// The mononuclear hydride parents that take the imine suffix: the element, its hydride name,
/// its italic locant letter and its standard bonding number (P-68.3.2.3.1, P-68.4.3).
const HETERO_IMINES: &[(u8, &str, &str, usize)] = &[
    // Carbon only for the carbodiimides, where two imines and nothing else sit on the carbon.
    (6, "methane", "C", 4),
    (15, "phosphane", "P", 3),
    (33, "arsane", "As", 3),
    (51, "stibane", "Sb", 3),
    (83, "bismuthane", "Bi", 3),
    (14, "silane", "Si", 4),
    (32, "germane", "Ge", 4),
    (50, "stannane", "Sn", 4),
    (82, "plumbane", "Pb", 4),
    (16, "sulfane", "S", 2),
    (34, "selane", "Se", 2),
    (52, "tellane", "Te", 2),
];

/// The chalcogen atoms that end a chain of other chalcogens and carry hydrogen: the atom of
/// the chain they sit on, and the one or two atoms of the suffix (–OH, –SH, –O–OH, –S–SH).
/// Only where the chain atom's other neighbour is a chalcogen as well: with a carbon there the
/// group belongs to the carbon compound.
fn chalcogen_suffixes(m: &Mol) -> Vec<(usize, Vec<usize>)> {
    let plain = |a: usize, deg: usize| chalcogen(m.el[a]) && m.chg[a] == 0 && m.sys_of[a].is_none() && m.deg(a) == deg && m.iso[a] == 0 && m.adj[a].iter().all(|x| x.1 == 1);
    let other = |a: usize, not: usize| m.adj[a].iter().map(|x| x.0).find(|&x| x != not);
    let mut out = Vec::new();
    for y in 0..m.el.len() {
        if !plain(y, 1) {
            continue;
        }
        let x = m.adj[y][0].0;
        if !plain(x, 2) {
            continue;
        }
        let Some(w) = other(x, y) else { continue };
        if m.el[x] != m.el[y] {
            // An oxygen between two like atoms is the middle of a hydride of its own
            // ("ethyldithioxane"), not a chain that carries a thiol.
            if m.el[x] == 8 && m.el[w] == m.el[y] {
                continue;
            }
            if chalcogen(m.el[w]) && plain(w, 2) {
                out.push((x, vec![y]));
            }
        } else if plain(w, 2) && m.el[w] != m.el[x] && other(w, x).is_some_and(|z| chalcogen(m.el[z]) && plain(z, 2)) {
            out.push((w, vec![x, y]));
        }
    }
    out
}

/// The suffix of R–X–X–H by its element: "peroxol", "dithioperoxol" (P-63.4.2).
fn peroxol_word(el: u8) -> &'static str {
    match el {
        16 => "dithioperoxol",
        34 => "diselenoperoxol",
        52 => "ditelluroperoxol",
        _ => "peroxol",
    }
}

/// "-λ⁴-", "-λ⁵-", "-λ⁶-": a centre with more bonds than its standard number says so (P-14.1.2).
fn lambda_text(bonds: usize) -> Option<&'static str> {
    Some(match bonds {
        4 => "-\u{3bb}\u{2074}-",
        5 => "-\u{3bb}\u{2075}-",
        6 => "-\u{3bb}\u{2076}-",
        _ => return None,
    })
}

/// The prefixes of a name assembled from the places they sit: alike groups cited once, in
/// alphabetical order, each with its locants, and no locant written where a group has none.
fn locant_head(items: &[(String, String)]) -> String {
    if items.iter().all(|(l, _)| l.is_empty()) {
        let mut words: Vec<String> = items.iter().map(|(_, w)| w.clone()).collect();
        words.sort_by(|a, b| alpha_cmp(a, b));
        return mononuclear(&words);
    }
    let mut groups: Vec<(String, Vec<String>)> = Vec::new();
    for (loc, w) in items {
        match groups.iter_mut().find(|g| g.0 == *w) {
            Some(g) => g.1.push(loc.clone()),
            None => groups.push((w.clone(), vec![loc.clone()])),
        }
    }
    groups.sort_by(|a, b| alpha_cmp(&a.0, &b.0));
    let mut head = String::new();
    for (w, locs) in &groups {
        let mut locs = locs.clone();
        locs.sort_by_key(|l| oxo_locant_key(l));
        let word = mononuclear(&vec![w.clone(); locs.len()]);
        if locs.iter().all(|l| l.is_empty()) {
            head.push_str(&word);
        } else {
            head.push_str(&format!("{}-{}-", locs.join(","), word));
        }
    }
    head.strip_suffix('-').map(|h| h.to_string()).unwrap_or(head)
}

/// Imines of the mononuclear hydrides of phosphorus, arsenic, silicon, sulfur and their like
/// (P-68.3.2.3.1, P-68.4.3): "N-methylphosphanimine", "1,1-dimethyl-N-phenylsilanimine",
/// "As,As,As-trimethyl-λ⁵-arsanimine", "ethyl(methyl)-λ⁴-sulfanediimine". A centre with more
/// bonds than its standard number says so with λ, and its own groups then take its italic letter
/// in place of the locant 1. With nothing on the centre and more than one nitrogen, any of them
/// could be N, so none of them is written.
fn hetero_imine_name(m: &Mol, namer: &Namer, d: &Doc) -> Option<String> {
    let centres: Vec<usize> = (0..m.el.len())
        .filter(|&p| {
            HETERO_IMINES.iter().any(|x| x.0 == m.el[p])
                && m.chg[p] == 0
                && m.iso[p] == 0
                && m.sys_of[p].is_none()
                && m.adj[p].iter().any(|y| y.1 == 2 && m.el[y.0] == 7 && m.deg(y.0) <= 2 && m.chg[y.0] == 0)
        })
        .collect();
    let [p] = centres[..] else { return None };
    // A characteristic group of its own names the parent instead. The nitrogen of the imine
    // itself is no amine, whatever the groups say: "N-(triphenyl-λ⁵-phosphanylidene)ethanamine"
    // is the same compound as "N-ethyl-P,P,P-triphenyl-λ⁵-phosphanimine", which the
    // recommendations prefer (P-68.3.2.3.1).
    let imine_ns: HashSet<usize> = m.adj[p].iter().filter(|y| y.1 == 2 && m.el[y.0] == 7).map(|y| y.0).collect();
    let mine = |g: &Group| matches!(g.kind, Fg::Amine | Fg::Aminium) && g.atoms.iter().chain(g.extra.iter()).any(|a| imine_ns.contains(a));
    if namer.groups.iter().any(|g| g.kind > Fg::Imine && !mine(g)) {
        return None;
    }
    let &(_, word, letter, val) = HETERO_IMINES.iter().find(|x| x.0 == m.el[p])?;
    let mut carbons: Vec<String> = Vec::new();
    let mut nitrogens: Vec<Vec<String>> = Vec::new();
    let mut bonds = 0;
    for &(x, k) in &m.adj[p] {
        bonds += k as usize;
        if m.iso[x] != 0 || m.chg[x] != 0 {
            return None;
        }
        if m.el[x] == 1 {
            continue;
        }
        if m.is_c(x) && k == 1 {
            carbons.push(namer.sub_name(p, x, &HashSet::from([p]))?);
            continue;
        }
        if m.el[x] == 7 && k == 2 && m.deg(x) <= 2 && m.sys_of[x].is_none() {
            let mut subs = Vec::new();
            for &(y, k2) in &m.adj[x] {
                if y == p {
                    continue;
                }
                if k2 != 1 || !m.is_c(y) {
                    return None;
                }
                subs.push(namer.sub_name(x, y, &HashSet::from([x, p]))?);
            }
            nitrogens.push(subs);
            continue;
        }
        return None;
    }
    let n = nitrogens.len();
    if n == 0 || n > 3 || bonds > 6 {
        return None;
    }
    // A carbon parent only for "dicyclohexylmethanediimine" and its like (P-62.3.1.4); every
    // other imine of a carbon takes the suffix on its own chain or ring.
    if m.el[p] == 6 && (n < 2 || !carbons.is_empty()) {
        return None;
    }
    let lam = if bonds > val { lambda_text(bonds)? } else { "" };
    let stem = if n == 1 { word.strip_suffix('e')?.to_string() } else { format!("{}{}", word, MULT[n]) };
    nitrogens.sort_by(|a, b| a.is_empty().cmp(&b.is_empty()).then_with(|| alpha_cmp(&a.join(","), &b.join(","))));
    let write_n = !carbons.is_empty() || n == 1;
    let mut items: Vec<(String, String)> = Vec::new();
    for (i, subs) in nitrogens.iter().enumerate() {
        for w in subs {
            items.push((if write_n { format!("N{}", "\u{2032}".repeat(i)) } else { String::new() }, w.clone()));
        }
    }
    let on_centre = if lam.is_empty() { "1" } else { letter };
    for w in &carbons {
        items.push((on_centre.to_string(), w.clone()));
    }
    let cand = format!("{}{}{}imine", locant_head(&items), lam, stem);
    let back = name_to_structure(&cand)?;
    crate::names::same_structure(&formats::expand_labels(&back), &formats::expand_labels(d)).then_some(cand)
}

/// The oxygen a chain heteroatom carries, named by the "one" suffix on the hydride that holds
/// it, with the λ mark its bonding number asks for (P-64.4.1, P-68.4.3.2): "phenylphosphanone",
/// "dimethylsilanone", "triphenyl-λ⁵-phosphanone", "1,2-dimethyl-1λ⁴,2λ⁴-disulfane-1,2-dione",
/// "1-ethyl-2-methyl-1λ⁶,2λ⁶-disulfane-1,1,2,2-tetrone". A chalcogen on its own keeps the class
/// names of P-63.6 instead ("(methanesulfinyl)methane", "dimethyl sulfoxide"), so sulfur,
/// selenium and tellurium come in only as a chain of two or more.
fn hetero_one_name(m: &Mol, namer: &Namer, d: &Doc) -> Option<String> {
    // The sulfur, selenium and tellurium ones take "thione", "selone" and "tellone" in the same
    // way ("phenylarsanethione", "trimethyl-λ⁵-arsanetellone", P-68.3.2.3.1).
    [8u8, 16, 34, 52].into_iter().find_map(|chal| hetero_one_name_of(m, namer, d, chal))
}

fn hetero_one_name_of(m: &Mol, namer: &Namer, d: &Doc, chal: u8) -> Option<String> {
    let oxo = |p: usize| m.adj[p].iter().filter(|x| x.1 == 2 && m.el[x.0] == chal && m.deg(x.0) == 1 && m.chg[x.0] == 0 && m.iso[x.0] == 0).count();
    let any_double = |p: usize| m.adj[p].iter().filter(|x| x.1 == 2 && matches!(m.el[x.0], 8 | 16 | 34 | 52) && m.deg(x.0) == 1).count();
    let plain = |p: usize| m.chg[p] == 0 && m.iso[p] == 0 && m.sys_of[p].is_none();
    let chalcogen = |e: u8| matches!(e, 16 | 34 | 52);
    let centres: Vec<usize> = (0..m.el.len()).filter(|&p| m.el[p] != 6 && HETERO_IMINES.iter().any(|x| x.0 == m.el[p]) && plain(p) && oxo(p) > 0).collect();
    let first = *centres.first()?;
    // The heavier chalcogens only on a centre of another family, and only where every doubly
    // bonded atom of the centre is of the one kind.
    if chal != 8 && (chalcogen(m.el[first]) || centres.iter().any(|&p| any_double(p) != oxo(p))) {
        return None;
    }
    if chal == 8 && centres.iter().any(|&p| !chalcogen(m.el[p]) && any_double(p) != oxo(p)) {
        return None;
    }
    // The core: a chain of like chalcogens, or the one centre of another element.
    let core: Vec<usize> = if chalcogen(m.el[first]) {
        // The whole run of that element, in chain order: from one end to the other.
        let like = |y: usize| m.el[y] == m.el[first] && plain(y);
        let step = |at: usize, from: Option<usize>| m.adj[at].iter().map(|x| x.0).find(|&y| Some(y) != from && like(y));
        let mut end = first;
        let mut seen = vec![first];
        while let Some(y) = step(end, seen.iter().rev().nth(1).copied()).filter(|y| !seen.contains(y)) {
            seen.push(y);
            end = y;
        }
        let mut chain = vec![end];
        while let Some(y) = step(*chain.last()?, chain.iter().rev().nth(1).copied()).filter(|y| !chain.contains(y)) {
            chain.push(y);
        }
        // One of them is a sulfoxide or a sulfone, whose class names P-63.6 keeps, unless it
        // carries a doubly bonded carbon: the oxide of a thioketone, named by the suffix on
        // "sulfane" with the carbon as an ylidene prefix ("propylidene-λ⁴-sulfanone", P-64.4.2).
        if chain.len() < 2 && !m.adj[first].iter().any(|x| x.1 == 2 && m.is_c(x.0)) {
            return None;
        }
        if chain.iter().any(|&y| m.adj[y].iter().filter(|x| like(x.0)).count() > 2) {
            return None;
        }
        chain
    } else {
        if centres.len() > 1 {
            return None;
        }
        vec![first]
    };
    // Every oxygen of the core is a suffix; a group senior to a ketone names the parent instead,
    // and so does a ring or chain with as many ketones of its own (P-41, P-44.1).
    // Only where the oxygen is the one suffix the name has to give: another characteristic
    // group names the parent instead, whether it is senior to a ketone or not
    // ("1-amino-3-phosphinoylpropan-2-ol", "diethyl hydrogen phosphate").
    if namer.groups.iter().any(|g| !matches!(g.kind, Fg::Ketone | Fg::Thione)) {
        return None;
    }
    let core_oxo: usize = core.iter().map(|&p| oxo(p)).sum();
    // A thione on a carbon the core itself carries is that double bond, not a suffix of its own
    // (the oxide of a thioketone, "propylidene-λ⁴-sulfanone").
    let others = namer
        .groups
        .iter()
        .filter(|g| matches!(g.kind, Fg::Ketone | Fg::Thione) && !core.contains(&g.c) && !g.atoms.iter().any(|a| core.contains(a)))
        .count();
    if core_oxo == 0 || core_oxo <= others {
        return None;
    }
    let poly = core.len() > 1;
    // Either way along the chain: the oxygens take the lower locants, and where they are alike
    // the group cited first alphabetically does ("1-ethyl-2-methyl-1λ⁶,2λ⁶-disulfane-1,1,2,2-tetrone",
    // "diethyl-1λ⁶,2λ⁴-diselane-1,1,2-trione", P-14.4, P-31.1.4).
    let mut best: Option<(Vec<usize>, Vec<usize>, Vec<usize>, String)> = None;
    for turn in 0..if poly { 2 } else { 1 } {
        let mut core = core.clone();
        if turn == 1 {
            core.reverse();
        }
        let mut items: Vec<(String, String)> = Vec::new();
        let mut lams: Vec<String> = Vec::new();
        let mut suffix_locs: Vec<String> = Vec::new();
        for (i, &p) in core.iter().enumerate() {
            let &(_, _, _, val) = HETERO_IMINES.iter().find(|x| x.0 == m.el[p])?;
            let loc = (i + 1).to_string();
            let bonds = m.bonding(p) as usize;
            for &(x, k) in &m.adj[p] {
                if core.contains(&x) || (k == 2 && m.el[x] == chal && m.deg(x) == 1) || m.el[x] == 1 {
                    continue;
                }
                if !(1..=2).contains(&k) || m.iso[x] != 0 || m.chg[x] != 0 {
                    return None;
                }
                // A carbon doubly bonded to the centre is an ylidene prefix of its own: the
                // oxide of a thioketone, "propylidene-λ⁴-sulfanone" (P-64.4.2).
                if k == 2 && !m.is_c(x) {
                    return None;
                }
                // A hydroxy or an alkoxy group on the centre makes it the centre of an oxoacid
                // or of its ester instead, which P-67 names by the acid ("diethyl hydrogen
                // phosphate", "propan-2-yl hydrogen phosphonate"), and so does a thio one.
                if matches!(m.el[x], 8 | 16 | 34 | 52) {
                    return None;
                }
                items.push((loc.clone(), namer.sub_name(p, x, &HashSet::from([p]))?));
            }
            if bonds > val {
                let mark = lambda_text(bonds)?.trim_matches('-');
                lams.push(format!("{}{}", if poly { loc.clone() } else { String::new() }, mark));
            } else if poly {
                lams.push(String::new());
            }
            for _ in 0..oxo(p) {
                suffix_locs.push(loc.clone());
            }
        }
        // The groups of a mononuclear parent take no locant at all ("triphenyl-λ⁵-phosphanone").
        if !poly {
            items.iter_mut().for_each(|x| x.0 = String::new());
        }
        let &(_, word, _, _) = HETERO_IMINES.iter().find(|x| x.0 == m.el[core[0]])?;
        let word = if poly { format!("{}{}", MULT[core.len().min(10)], word) } else { word.to_string() };
        let stem = if core_oxo == 1 && chal == 8 { word.strip_suffix('e')?.to_string() } else { word.clone() };
        let head = locant_head(&items);
        let lam: String = if lams.iter().all(|l| l.is_empty()) { String::new() } else { lams.join(",") };
        let mut name = String::new();
        name.push_str(&head);
        if !lam.is_empty() {
            if !name.is_empty() {
                name.push('-');
            }
            name.push_str(&lam);
            name.push('-');
        } else if !name.is_empty() && poly {
            name.push('-');
        }
        name.push_str(&stem);
        if poly {
            name.push('-');
            name.push_str(&suffix_locs.join(","));
            name.push('-');
        }
        name.push_str(&chalcogen_suffix(core_oxo, chal));
        let nums = |v: &[String]| v.iter().filter_map(|l| l.parse::<usize>().ok()).collect::<Vec<_>>();
        // The locants of the group cited first in alphanumerical order.
        let mut first: Vec<String> = items.iter().map(|x| x.1.clone()).collect();
        first.sort_by(|a, b| alpha_cmp(a, b));
        let firsts: Vec<usize> = match first.first() {
            Some(w) => nums(&items.iter().filter(|x| x.1 == *w).map(|x| x.0.clone()).collect::<Vec<_>>()),
            None => Vec::new(),
        };
        let key = (nums(&suffix_locs), nums(&lams), firsts, name);
        if best.as_ref().is_none_or(|b| key < *b) {
            best = Some(key);
        }
    }
    let name = best?.3;
    let back = name_to_structure(&name)?;
    crate::names::same_structure(&formats::expand_labels(&back), &formats::expand_labels(d)).then_some(name)
}

/// The "one" suffix with its multiplier, whose final "a" the vowel elides (P-16.3.3):
/// "disulfane-1,2-dione", but "1λ⁶,2λ⁶-disulfane-1,1,2,2-tetrone".
/// An alkoxy or aryloxy oxygen on `p`: "pentamethoxy-λ⁵-phosphane" (P-68.3.2.3.2.1).
fn alkoxy_on(m: &Mol, p: usize, o: usize) -> bool {
    m.el[o] == 8 && m.chg[o] == 0 && m.sys_of[o].is_none() && m.deg(o) == 2 && m.adj[o].iter().all(|y| y.0 == p || (y.1 == 1 && m.is_c(y.0) && m.double_o(y.0).is_none()))
}

/// "one", "dione"; "thione", "dithione"; "selone"; "tellone".
fn chalcogen_suffix(count: usize, chal: u8) -> String {
    match chal {
        16 => format!("{}thione", MULT.get(count).copied().unwrap_or("")),
        34 => format!("{}selone", MULT.get(count).copied().unwrap_or("")),
        52 => format!("{}tellone", MULT.get(count).copied().unwrap_or("")),
        _ => one_suffix(count),
    }
}

fn one_suffix(count: usize) -> String {
    format!("{}one", MULT.get(count).copied().unwrap_or("").trim_end_matches('a'))
}

/// The bonding number a λ mark writes, its digits as typed ("λ⁴") or as the reader keeps them
/// ("λ4").
fn lambda_number(after: &str) -> Option<usize> {
    let digit = |c: char| c.to_digit(10).map(|d| d as usize).or_else(|| "\u{2070}\u{b9}\u{b2}\u{b3}\u{2074}\u{2075}\u{2076}\u{2077}\u{2078}\u{2079}".chars().position(|d| d == c));
    let mut n = 0usize;
    let mut any = false;
    for c in after.chars() {
        match digit(c) {
            Some(d) => {
                n = n * 10 + d;
                any = true;
            }
            None => break,
        }
    }
    any.then_some(n)
}

/// The reverse of `hetero_one_name`.
fn read_hetero_one(name: &str) -> Option<String> {
    [52u8, 34, 16, 8].into_iter().find_map(|chal| read_hetero_one_of(name, chal))
}

fn read_hetero_one_of(name: &str, chal: u8) -> Option<String> {
    let (body, count) = (1..=8).rev().find_map(|k| name.strip_suffix(&chalcogen_suffix(k, chal)).map(|b| (b, k)))?;
    let double = match chal {
        16 => "(=S)",
        34 => "(=[Se])",
        52 => "(=[Te])",
        _ => "(=O)",
    };
    // A chain parent writes the locants of its oxygens after the parent word ("-1,1,2,2-tetrone").
    let tail: Vec<String> = body
        .strip_suffix('-')
        .and_then(|b| b.rfind('-').map(|k| b[k + 1..].to_string()))
        .filter(|l| !l.is_empty() && l.chars().all(|c| c.is_ascii_digit() || c == ','))
        .map(|l| l.split(',').map(str::to_string).collect())
        .unwrap_or_default();
    for &(el, word, letter, val) in HETERO_IMINES {
        if el == 6 {
            continue;
        }
        for n in 1..=4usize {
            // The parent is one atom of the element or a chain of them ("disulfane").
            let w = if n == 1 { word.to_string() } else { format!("{}{}", MULT[n], word) };
            let stem = if count == 1 && chal == 8 { w.strip_suffix('e')?.to_string() } else { w.clone() };
            let (head, locs) = match body.strip_suffix(&stem) {
                Some(h) => (h, Vec::new()),
                None if !tail.is_empty() => {
                    let cut = body.len() - tail.join(",").len() - 2;
                    match body[..cut].strip_suffix(&stem) {
                        Some(h) => (h, tail.clone()),
                        None => continue,
                    }
                }
                None => continue,
            };
            if (n > 1) != !locs.is_empty() || locs.len() != if n > 1 { count } else { 0 } {
                continue;
            }
            // The λ marks, written together before the parent word.
            let mut head = head.strip_suffix('-').unwrap_or(head);
            let mut bonds: Vec<Option<usize>> = vec![None; n];
            if let Some(k) = head.rfind(|c: char| c == '-') {
                let (h, marks) = (&head[..k], &head[k + 1..]);
                let ok = !marks.is_empty() && marks.split(',').all(|x| x.contains('\u{3bb}'));
                if ok {
                    for x in marks.split(',') {
                        let (loc, mk) = x.split_at(x.find('\u{3bb}')?);
                        let b = lambda_number(&mk['\u{3bb}'.len_utf8()..])?;
                        let i = if n == 1 { 0 } else { loc.parse::<usize>().ok()?.checked_sub(1)? };
                        *bonds.get_mut(i)? = Some(b);
                    }
                    head = h;
                }
            }
            // A mark may also stand at the very start of the name ("λ⁵-phosphanone").
            if head.starts_with('\u{3bb}') && n == 1 {
                bonds[0] = Some(lambda_number(&head['\u{3bb}'.len_utf8()..])?);
                head = "";
            }
            let letters: Vec<String> = (1..=n).map(|i| i.to_string()).chain(std::iter::once(letter.to_lowercase())).collect();
            let refs: Vec<&str> = letters.iter().map(String::as_str).collect();
            let Some(prefixes) = locant_prefixes(head, &refs) else { continue };
            let mut on: Vec<Vec<String>> = vec![Vec::new(); n];
            let mut loose: Vec<String> = Vec::new();
            for (loc, g) in prefixes {
                if loc.is_empty() || loc == letter.to_lowercase() {
                    loose.push(g);
                } else {
                    let i = loc.parse::<usize>().ok()?.checked_sub(1)?;
                    on.get_mut(i)?.push(g);
                }
            }
            // Groups with no locant are spread over the atoms of the chain, as many each.
            if !loose.is_empty() {
                if !on.iter().all(|x| x.is_empty()) || loose.len() % n != 0 {
                    continue;
                }
                let each = loose.len() / n;
                for (i, g) in loose.into_iter().enumerate() {
                    on[i / each].push(g);
                }
            }
            let mut smi = String::new();
            let mut ok = true;
            for (i, subs) in on.iter().enumerate() {
                let os = if n == 1 { count } else { locs.iter().filter(|l| l.parse::<usize>() == Ok(i + 1)).count() };
                let ring = if n == 1 { 0 } else { usize::from(i > 0) + usize::from(i + 1 < n) };
                let total = bonds[i].unwrap_or(val);
                let Some(h) = total.checked_sub(2 * os + subs.len() + ring) else {
                    ok = false;
                    break;
                };
                if total < val || h > 8 {
                    ok = false;
                    break;
                }
                smi.push_str(&bracket_atom(crate::elements::symbol(el), h));
                for _ in 0..os {
                    smi.push_str(double);
                }
                for g in subs {
                    smi.push_str(&format!("({})", g));
                }
            }
            if ok && !smi.is_empty() {
                return Some(smi);
            }
        }
    }
    None
}

/// The reverse of `hetero_imine_name`.
fn read_hetero_imine(name: &str) -> Option<String> {
    let (body, n) = (1..=3).rev().find_map(|k| name.strip_suffix(&format!("{}imine", MULT[k])).map(|b| (b, k)))?;
    for &(el, word, letter, val) in HETERO_IMINES {
        let stem = if n == 1 { word.strip_suffix('e')?.to_string() } else { word.to_string() };
        let Some(head) = body.strip_suffix(&stem) else { continue };
        // The bonding number the name writes, with the hyphens around it.
        let (head, bonds) = match (4..=6).find_map(|b| head.strip_suffix(&normalize(lambda_text(b)?)).map(|h| (h, b))) {
            Some((h, b)) => (h, b),
            None => (head, val),
        };
        let head = head.strip_suffix('-').unwrap_or(head);
        let low = letter.to_lowercase();
        let Some(prefixes) = locant_prefixes(head, &[&low, "n"]) else { continue };
        let centre = if bonds == val { "1" } else { low.as_str() };
        let mut on_n: Vec<Vec<String>> = vec![Vec::new(); n];
        let mut on_centre: Vec<String> = Vec::new();
        let mut loose: Vec<String> = Vec::new();
        for (loc, g) in prefixes {
            if loc == centre {
                on_centre.push(g);
            } else if loc.starts_with('n') {
                let i = loc.matches('\'').count();
                if i >= n {
                    return None;
                }
                on_n[i].push(g);
            } else if loc.is_empty() {
                loose.push(g);
            } else {
                return None;
            }
        }
        // Groups cited with no locant sit on the centre when its bonding number leaves room for
        // them ("diphenyl-λ⁶-sulfanediimine"), and otherwise one on each nitrogen
        // ("ethyl(methyl)-λ⁴-sulfanediimine").
        if !loose.is_empty() {
            if !on_n.iter().all(|x| x.is_empty()) || !on_centre.is_empty() {
                return None;
            }
            if loose.len() == bonds - 2 * n {
                on_centre = loose;
            } else if loose.len() == n {
                for (i, g) in loose.into_iter().enumerate() {
                    on_n[i].push(g);
                }
            } else {
                return None;
            }
        }
        let h = bonds.checked_sub(2 * n + on_centre.len())?;
        let sym = crate::elements::symbol(el);
        let centre_atom = if h == 0 && matches!(el, 15 | 16) { sym.to_string() } else { bracket_atom(sym, h) };
        let body = on_n
            .iter()
            .map(|subs| format!("(=N{})", subs.join("")))
            .chain(on_centre.iter().map(|g| format!("({})", g)))
            .collect::<String>();
        return Some(format!("{}{}", centre_atom, body));
    }
    None
}

/// The acid halides and pseudohalides of these acids: the word that names the class, the infix
/// that cites the same group beside an acid group, and the group itself.
const OXO_HALIDES: &[(&str, &str, &str)] = &[
    ("fluoride", "fluorid", "F"),
    ("chloride", "chlorid", "Cl"),
    ("bromide", "bromid", "Br"),
    ("iodide", "iodid", "I"),
    ("cyanide", "cyanid", "C#N"),
    ("azide", "azid", "N=[N+]=[N-]"),
    ("isocyanate", "isocyanatid", "N=C=O"),
    ("isothiocyanate", "isothiocyanatid", "N=C=S"),
];

/// What the centre of an oxoacid carries.
#[derive(Default)]
struct Oxo {
    /// The groups on the centre itself, which the name writes with its italic letter.
    carbons: Vec<String>,
    /// What replaced an acid group or the double-bonded oxygen.
    infixes: Vec<&'static str>,
    /// Acid groups that keep their hydrogen.
    acids: usize,
    /// One word for each acid group a halogen or a pseudohalogen took.
    halides: Vec<&'static str>,
    /// The groups on each amide nitrogen.
    amides: Vec<Vec<String>>,
    /// The groups on a doubly bonded nitrogen, if there is one.
    imino: Option<Vec<String>>,
    /// The groups on the ester atoms, each with the chalcogen it sits on ("O-methyl", "S-ethyl").
    esters: Vec<(&'static str, String)>,
    slots: usize,
    plain_double: bool,
    has_double: bool,
    /// How many of the centre's bonds are double, which says the ending of a sulfur acid.
    doubles: usize,
}

/// Sorts the places a group of an oxoacid sits: the nitrogens in order, then the centre.
fn oxo_locant_key(l: &str) -> (String, usize) {
    // Italic letters go in alphabetical order ("B,N-dimethylboronamidic acid", "N,P-dimethyl…").
    (l.trim_end_matches('\u{2032}').to_lowercase(), l.chars().filter(|c| *c == '\u{2032}').count())
}

/// Reads the centre of an oxoacid of phosphorus, arsenic, antimony or boron.
fn oxoacid_at(m: &Mol, namer: &Namer, p: usize) -> Option<Oxo> {
    let mut o = Oxo::default();
    let hydro = |x: usize| m.deg(x) == 1 && (m.chg[x] == 0 || m.chg[x] == -1);
    // The groups on a nitrogen of the acid, which the name cites with that nitrogen's locant.
    let on_n = |x: usize| -> Option<Vec<String>> {
        let mut subs = Vec::new();
        for &(y, k) in &m.adj[x] {
            if y == p {
                continue;
            }
            if k != 1 || !m.is_c(y) {
                return None;
            }
            subs.push(namer.sub_name(x, y, &HashSet::from([x, p]))?);
        }
        subs.sort_by(|a, b| alpha_cmp(a, b));
        Some(subs)
    };
    for &(x, k) in &m.adj[p] {
        if m.iso[x] != 0 {
            return None;
        }
        // A carbon group on the centre is a prefix; everything else is an acid group of its own,
        // or what replaced one.
        if m.is_c(x) && k == 1 {
            o.carbons.push(namer.sub_name(p, x, &HashSet::from([p]))?);
            continue;
        }
        let infix: Option<&'static str> = match (m.el[x], k) {
            // A hydrogen the drawing spells out is neither a group nor an acid group.
            (1, 1) => None,
            (8, 2) if hydro(x) => {
                o.has_double = true;
                o.doubles += 1;
                o.plain_double = true;
                None
            }
            (16, 2) if hydro(x) => {
                o.has_double = true;
                o.doubles += 1;
                Some("thio")
            }
            (34, 2) if hydro(x) => {
                o.has_double = true;
                o.doubles += 1;
                Some("seleno")
            }
            (52, 2) if hydro(x) => {
                o.has_double = true;
                o.doubles += 1;
                Some("telluro")
            }
            // A doubly bonded nitrogen, which may carry a group of its own.
            (7, 2) if m.chg[x] == 0 && m.deg(x) <= 2 => {
                o.has_double = true;
                o.doubles += 1;
                o.imino = Some(on_n(x)?);
                Some("imid")
            }
            // A nitrido group takes the double bond and one of the acid groups with it.
            (7, 3) if m.chg[x] == 0 && m.deg(x) == 1 => {
                o.has_double = true;
                o.doubles += 1;
                o.slots += 1;
                Some("nitrid")
            }
            (8, 1) if hydro(x) => {
                o.slots += 1;
                o.acids += 1;
                None
            }
            (16, 1) if hydro(x) => {
                o.slots += 1;
                o.acids += 1;
                Some("thio")
            }
            (34, 1) if hydro(x) => {
                o.slots += 1;
                o.acids += 1;
                Some("seleno")
            }
            (52, 1) if hydro(x) => {
                o.slots += 1;
                o.acids += 1;
                Some("telluro")
            }
            // A peroxy acid group, –O–OH, or a cyanato group, –O–C≡N. An acyl group on the
            // oxygen is a substituent instead ("(propanoyloxy)boronic acid").
            (8, 1) if m.deg(x) == 2 && m.chg[x] == 0 => {
                let y = m.adj[x].iter().map(|y| y.0).find(|&y| y != p)?;
                if m.is_c(y) && m.adj[y].iter().any(|z| z.1 == 2 && matches!(m.el[z.0], 8 | 16)) {
                    o.carbons.push(namer.sub_name(p, x, &HashSet::from([p]))?);
                    continue;
                }
                o.slots += 1;
                if m.el[y] == 8 && hydro(y) {
                    o.acids += 1;
                    Some("peroxo")
                } else if m.is_c(y) && m.deg(y) == 2 && m.adj[y].iter().any(|z| z.1 == 3 && m.el[z.0] == 7 && m.deg(z.0) == 1) {
                    o.acids += 1;
                    Some("cyanatid")
                } else if m.is_c(y) {
                    // An ester of the acid: the group on the oxygen is a word of its own
                    // ("methyl diphenylphosphinite", P-65.6.3.2).
                    o.esters.push(("O", namer.sub_name(x, y, &HashSet::from([x, p]))?));
                    None
                } else {
                    return None;
                }
            }
            // An ester on a sulfur, selenium or tellurium of the acid: "S-methyl
            // dimethylarsinothioate".
            (16, 1) | (34, 1) | (52, 1) if m.deg(x) == 2 && m.chg[x] == 0 => {
                let y = m.adj[x].iter().map(|y| y.0).find(|&y| y != p)?;
                if !m.is_c(y) || m.adj[y].iter().any(|z| z.1 == 2 && matches!(m.el[z.0], 8 | 16)) {
                    return None;
                }
                o.slots += 1;
                let (mark, infix) = match m.el[x] {
                    16 => ("S", "thio"),
                    34 => ("Se", "seleno"),
                    _ => ("Te", "telluro"),
                };
                o.esters.push((mark, namer.sub_name(x, y, &HashSet::from([x, p]))?));
                Some(infix)
            }
            (9, 1) => {
                o.slots += 1;
                o.halides.push("fluoride");
                None
            }
            (17, 1) => {
                o.slots += 1;
                o.halides.push("chloride");
                None
            }
            (35, 1) => {
                o.slots += 1;
                o.halides.push("bromide");
                None
            }
            (53, 1) => {
                o.slots += 1;
                o.halides.push("iodide");
                None
            }
            // An acyl cyanide of the acid: the C≡N group stands where a halogen would.
            (6, 1) if m.deg(x) == 2 && m.adj[x].iter().any(|z| z.1 == 3 && m.el[z.0] == 7 && m.deg(z.0) == 1) => {
                o.slots += 1;
                o.halides.push("cyanide");
                None
            }
            // An azide, an isocyanate or an isothiocyanate; otherwise an amide nitrogen.
            (7, 1) if m.chg[x] == 0 => {
                o.slots += 1;
                if m.in_azide(x) {
                    o.halides.push("azide");
                } else if let Some(&(y, 2)) = m.adj[x].iter().find(|y| y.0 != p) {
                    let tail = m.adj[y].iter().find(|z| z.0 != x)?;
                    if !m.is_c(y) || m.deg(y) != 2 || tail.1 != 2 {
                        return None;
                    }
                    o.halides.push(match m.el[tail.0] {
                        8 => "isocyanate",
                        16 => "isothiocyanate",
                        _ => return None,
                    });
                } else {
                    o.amides.push(on_n(x)?);
                }
                None
            }
            _ => return None,
        };
        if let Some(i) = infix {
            o.infixes.push(i);
        }
    }
    Some(o)
}

/// The oxoacids of phosphorus, arsenic, antimony and boron, their acid halides and their amides
/// (P-67.1, P-65.6): "methylphosphonic acid", "diethylphosphinic acid", "phenylboronic acid",
/// "phenylphosphonic dichloride", "hexamethylphosphoric triamide", "dimethylphosphinous azide".
/// How many acid groups the centre carries says which name: three "phosphoric", two "phosphonic",
/// one "phosphinic"; a double bond makes it "-ic", none "-ous" (boron, which has none, is "-ic").
fn oxoacid_name(m: &Mol, namer: &Namer, d: &Doc) -> Option<String> {
    let ok = |p: usize| m.chg[p] == 0 && m.iso[p] == 0 && m.sys_of[p].is_none();
    // Phosphorus, arsenic, antimony and boron are senior to sulfur, whose own acids are named
    // here only when none of them is there; a sulfur anywhere else is just a group.
    let main: Vec<usize> = (0..m.el.len()).filter(|&p| OXOACID_STEMS.iter().any(|s| s.0 == m.el[p] && s.0 != 16) && ok(p)).collect();
    let centres: Vec<usize> = if main.is_empty() { (0..m.el.len()).filter(|&p| m.el[p] == 16 && ok(p)).collect() } else { main };
    match centres[..] {
        [p] => oxoacid_name_at(m, namer, d, p),
        // Several acid centres: one of them bears the suffix and the others are cited as
        // prefixes (P-41, P-67.1.4.4). The senior acid takes the suffix — the one with the most
        // oxygens on it — and between equals the name that comes first alphanumerically.
        [] => None,
        _ => centres
            .iter()
            .filter_map(|&p| {
                let os = m.adj[p].iter().filter(|x| m.el[x.0] == 8).count();
                oxoacid_name_at(m, namer, d, p).map(|n| (std::cmp::Reverse(os), n))
            })
            .min()
            .map(|x| x.1),
    }
}

/// `oxoacid_name` with the centre to name the acid on.
fn oxoacid_name_at(m: &Mol, namer: &Namer, d: &Doc, p: usize) -> Option<String> {
    let o = oxoacid_at(m, namer, p)?;
    if o.slots == 0 || o.slots > 3 || o.carbons.len() > 2 {
        return None;
    }
    // A carboxylic acid or the like is senior to these, and the name is built on it instead
    // ("arsonoacetic acid", P-41).
    if namer.groups.iter().any(|g| g.kind >= Fg::Amide) {
        return None;
    }
    // A chalcogen must not be able to have replaced the double-bonded oxygen just as well
    // ("phosphonothioic O-acid", which these names cannot tell apart).
    // (With an ester the italic marks say which atom is which, so the name is unambiguous.)
    if o.plain_double && o.esters.is_empty() && o.infixes.iter().any(|i| ["thio", "seleno", "telluro"].contains(i)) {
        return None;
    }
    // The retained acyl names, where nothing but halides (and for sulfur one amide) fills the
    // acid's places: the acyl group names the compound (P-67.1.2.1, P-67.1.2.4.1).
    if o.carbons.is_empty() && o.esters.is_empty() && o.acids == 0 && o.imino.is_none() && o.plain_double && o.infixes.iter().all(|i| *i == "amid") {
        // Only when every place carries the same group; a mixture is named on the acid, one of
        // them as an infix ("sulfurisocyanatidic fluoride").
        let alike = o.halides.windows(2).all(|w| w[0] == w[1]);
        let word = match (m.el[p], o.slots, o.amides.len(), o.halides.len(), o.doubles) {
            _ if !alike => None,
            (15, 3, 0, 3, 1) => Some("phosphoryl"),
            (16, 2, 0, 2, 2) => Some("sulfuryl"),
            (16, 2, 1, 1, 2) => Some("sulfamoyl"),
            _ => None,
        };
        if let Some(word) = word {
            // The groups on the amide's nitrogen, which only "sulfamoyl" has.
            let head = match o.amides.first() {
                Some(subs) if !subs.is_empty() => {
                    let mut groups: Vec<(String, usize)> = Vec::new();
                    for w in subs {
                        match groups.iter_mut().find(|g| g.0 == *w) {
                            Some(g) => g.1 += 1,
                            None => groups.push((w.clone(), 1)),
                        }
                    }
                    groups.sort_by(|a, b| alpha_cmp(&a.0, &b.0));
                    groups
                        .iter()
                        .map(|(w, k)| format!("{}-{}{}", vec!["N"; *k].join(","), MULT[(*k).min(4)], w))
                        .collect::<Vec<String>>()
                        .join("-")
                }
                _ => String::new(),
            };
            let mut words: Vec<(&str, usize)> = Vec::new();
            for h in &o.halides {
                match words.iter_mut().find(|w| w.0 == *h) {
                    Some(w) => w.1 += 1,
                    None => words.push((h, 1)),
                }
            }
            words.sort_by(|a, b| alpha_cmp(a.0, b.0));
            let tail: String = words.iter().map(|(w, k)| format!(" {}{}", MULT[(*k).min(4)], w)).collect();
            let cand = format!("{}{}{}", head, word, tail);
            if let Some(back) = name_to_structure(&cand) {
                if crate::names::same_structure(&formats::expand_labels(&back), &formats::expand_labels(d)) {
                    return Some(cand);
                }
            }
        }
    }
    let stem = OXOACID_STEMS.iter().find(|s| s.0 == m.el[p])?.1[o.slots];
    if stem.is_empty() {
        return None;
    }
    if m.el[p] == 5 && o.has_double {
        return None;
    }
    // Sulfur's acids take their ending from how many double bonds the centre has: two for
    // "sulfuric", one for "sulfurous" (P-67.1.1).
    let ending = if m.el[p] == 16 {
        match o.doubles {
            2 => "ic",
            1 => "ous",
            _ => return None,
        }
    } else if m.el[p] == 5 || o.has_double {
        "ic"
    } else {
        "ous"
    };
    // The class of the name: the acid itself, one of its halides, or one of its amides.
    let mut infixes = o.infixes.clone();
    // An ester: the groups on the acid's own chalcogens are words of their own and the ending
    // says the class ("methyl phenylphosphonochloridate", P-65.6.3.2, P-67.1.4.1.1).
    let ester = !o.esters.is_empty() && o.acids == 0;
    // A group of a ferrocene is written "ferrocenyl" here but read only with its locant, so
    // such an ester name would not read back; the substituted hydride's name does.
    if ester && ferrocene_mode() {
        return None;
    }
    // The esters of the parent acids themselves keep their contracted names, which another
    // namer writes ("triethyl phosphite", "trimethyl borate", P-67.1.4.1.1).
    if ester && o.carbons.is_empty() && o.halides.is_empty() && o.amides.is_empty() && o.imino.is_none() && o.infixes.is_empty() {
        return None;
    }
    let class = if ester {
        for h in &o.halides {
            infixes.push(OXO_HALIDES.iter().find(|x| x.0 == *h)?.1);
        }
        for _ in 0..o.amides.len() {
            infixes.push("amid");
        }
        String::new()
    } else if o.acids > 0 {
        // Beside an acid group of its own, a halide or an amide is cited as an infix
        // ("phenylphosphonochloridic acid", "phosphoramidic acid").
        for h in &o.halides {
            infixes.push(OXO_HALIDES.iter().find(|x| x.0 == *h)?.1);
        }
        for _ in 0..o.amides.len() {
            infixes.push("amid");
        }
        String::from(" acid")
    } else if o.slots == 0 {
        return None;
    } else if !o.halides.is_empty() {
        // A halogen names the class, and so does a pseudohalogen when it is the only kind there
        // ("phenylphosphonous bromide chloride", "N,N-dimethylphosphoramidisocyanatidic
        // chloride"). Amide groups beside them are cited as infixes.
        let halogens: Vec<&str> = o.halides.iter().copied().filter(|h| ["fluoride", "chloride", "bromide", "iodide"].contains(h)).collect();
        let class_of: Vec<&str> = if halogens.is_empty() { o.halides.clone() } else { halogens };
        for h in o.halides.iter().filter(|h| !class_of.contains(h)) {
            infixes.push(OXO_HALIDES.iter().find(|x| x.0 == *h)?.1);
        }
        for _ in 0..o.amides.len() {
            infixes.push("amid");
        }
        let mut words: Vec<(&str, usize)> = Vec::new();
        for h in &class_of {
            match words.iter_mut().find(|w| w.0 == *h) {
                Some(w) => w.1 += 1,
                None => words.push((h, 1)),
            }
        }
        words.sort_by(|a, b| alpha_cmp(a.0, b.0));
        words.iter().map(|(w, k)| format!(" {}{}", MULT[(*k).min(4)], w)).collect::<String>()
    } else {
        format!(" {}amide", MULT[o.amides.len().min(4)])
    };
    let mut parts: Vec<String> = Vec::new();
    for (word, _, _) in [&("amid", false, "N")].into_iter().chain(CARBONIC_INFIXES.iter()).chain([&("nitrid", true, "#N"), &("cyanatid", false, "OC#N")]) {
        let k = infixes.iter().filter(|i| *i == word).count();
        if k > 0 {
            parts.push(format!("{}{}", MULT[k.min(4)], word));
        }
    }
    let body = join_infixes(stem, &parts);
    // "diphenylphosphinothious acid": the infix loses its own "o" before that ending.
    let body = if ending == "ous" && !ester { body.strip_suffix('o').map(|b| b.to_string()).unwrap_or(body) } else { body };
    // The ending of an ester stands for the class: "-ic acid" gives "-ate", "-ous acid" "-ite".
    let ending = if ester {
        if o.has_double || m.el[p] == 5 { "ate" } else { "ite" }
    } else {
        ending
    };
    // The groups of the ester, each with the atom it sits on where the acid offers more than one
    // kind ("S-ethyl O-methyl phenylphosphonothioate"); alike groups are cited once.
    let ester_words = {
        // The marks are needed where the centre carries more than one kind of chalcogen, which
        // is what they tell apart.
        let mut kinds: Vec<u8> = m.adj[p].iter().map(|x| m.el[x.0]).filter(|e| matches!(e, 8 | 16 | 34 | 52)).collect();
        kinds.sort();
        kinds.dedup();
        let marked = kinds.len() > 1;
        let mut groups: Vec<(String, Vec<&str>)> = Vec::new();
        for (mark, w) in &o.esters {
            match groups.iter_mut().find(|g| g.0 == *w) {
                Some(g) => g.1.push(mark),
                None => groups.push((w.clone(), vec![mark])),
            }
        }
        groups.sort_by(|a, b| alpha_cmp(&a.0, &b.0));
        groups
            .iter()
            .map(|(w, ms)| {
                let word = mononuclear(&vec![w.clone(); ms.len()]);
                if marked {
                    format!("{}-{} ", ms.join(","), word)
                } else {
                    format!("{} ", word)
                }
            })
            .collect::<String>()
    };
    // The nitrogens take N, N′, N″ in the order the name cites their groups, the doubly bonded
    // one last; with any of them in the name the groups on the centre need its own italic letter
    // ("N,N,P,P-tetramethylphosphinic amide", P-67.1.2.5).
    let mut nitrogens = o.amides.clone();
    nitrogens.sort_by(|a, b| a.is_empty().cmp(&b.is_empty()).then_with(|| alpha_cmp(&a.join(","), &b.join(","))));
    nitrogens.extend(o.imino.clone());
    let mut items: Vec<(String, String)> = Vec::new();
    for (i, subs) in nitrogens.iter().enumerate() {
        for w in subs {
            items.push((format!("N{}", "\u{2032}".repeat(i)), w.clone()));
        }
    }
    let letter = match m.el[p] {
        15 => "P",
        33 => "As",
        51 => "Sb",
        16 => "S",
        _ => "B",
    };
    let on_centre = if items.is_empty() { "" } else { letter };
    for w in &o.carbons {
        items.push((on_centre.to_string(), w.clone()));
    }
    // Alike groups are cited once, with every place they sit ("N,N′-dimethyl").
    let mut groups: Vec<(String, Vec<String>)> = Vec::new();
    for (loc, w) in items {
        match groups.iter_mut().find(|g| g.0 == w) {
            Some(g) => g.1.push(loc),
            None => groups.push((w, vec![loc])),
        }
    }
    groups.sort_by(|a, b| alpha_cmp(&a.0, &b.0));
    // An amide whose nitrogens carry nothing but one and the same group needs no locants at all
    // ("hexamethylphosphoric triamide", P-16.3.3).
    // (Only when every acid group is an amide: an amidic acid keeps its locants,
    // "N,N-dimethylphosphoramidic acid".)
    if o.halides.is_empty() && o.carbons.is_empty() && !ester && o.acids == 0 {
        if let [(w, locs)] = &groups[..] {
            let plain = format!("{}{}{}{}{}", ester_words, mononuclear(&vec![w.clone(); locs.len()]), body, ending, class);
            if let Some(back) = name_to_structure(&plain) {
                if crate::names::same_structure(&formats::expand_labels(&back), &formats::expand_labels(d)) {
                    return Some(plain);
                }
            }
        }
    }
    // With no locants at all the groups are cited as they are on any mononuclear hydride, which
    // encloses what has to be told apart ("methyl(phenyl)arsinic acid").
    if on_centre.is_empty() && groups.iter().all(|g| g.1.iter().all(|l| l.is_empty())) {
        let cand = format!("{}{}{}{}{}", ester_words, mononuclear(&o.carbons), body, ending, class);
        let back = name_to_structure(&cand)?;
        return crate::names::same_structure(&formats::expand_labels(&back), &formats::expand_labels(d)).then_some(cand);
    }
    let mut head = String::new();
    for (w, locs) in &groups {
        let mut locs = locs.clone();
        locs.sort_by_key(|l| oxo_locant_key(l));
        let word = mononuclear(&vec![w.clone(); locs.len()]);
        if locs.iter().all(|l| l.is_empty()) {
            head.push_str(&word);
        } else {
            head.push_str(&format!("{}-{}-", locs.join(","), word));
        }
    }
    // The hyphen after the last prefix belongs between prefixes only.
    let head = head.strip_suffix('-').map(|h| h.to_string()).unwrap_or(head);
    let cand = format!("{}{}{}{}{}", ester_words, head, body, ending, class);
    let back = name_to_structure(&cand)?;
    crate::names::same_structure(&formats::expand_labels(&back), &formats::expand_labels(d)).then_some(cand)
}

/// The prefixes before an oxoacid's stem with the places they sit: "n,n-diethyl-as-phenyl".
/// Returns one entry per group, the locants as the name writes them, lowercase and with plain
/// primes, and an empty locant for a group on the centre of an acid with no nitrogen in it.
fn oxoacid_prefixes(head: &str) -> Option<Vec<(String, String)>> {
    locant_prefixes(head, &["as", "sb", "n", "p", "b"])
}

/// The prefixes before a stem with the places they sit, the locants being the given italic
/// letters with their primes, or the numeral of a mononuclear hydride's own atom.
fn locant_prefixes(head: &str, letters: &[&str]) -> Option<Vec<(String, String)>> {
    let mut out: Vec<(String, String)> = Vec::new();
    let mut c = Cur::new(head);
    while !c.done() {
        // A list of italic locants, each a letter with its primes, ending in a hyphen.
        let mut locs: Vec<String> = Vec::new();
        let rest = &c.s[c.i..];
        let mut j = 0;
        loop {
            let Some(letter) = letters.iter().chain(["1"].iter()).find(|l| rest[j..].starts_with(**l)) else { break };
            let mut k = j + letter.len();
            while rest[k..].starts_with('\'') {
                k += 1;
            }
            match rest[k..].chars().next() {
                Some(',') => {
                    locs.push(rest[j..k].to_string());
                    j = k + 1;
                }
                Some('-') => {
                    locs.push(rest[j..k].to_string());
                    j = k + 1;
                    break;
                }
                _ => break,
            }
        }
        if locs.is_empty() {
            let (k, g) = substituent(&mut c, 0)?;
            for _ in 0..k {
                out.push((String::new(), g.clone()));
            }
            continue;
        }
        c.i += j;
        let (k, g) = substituent(&mut c, 0)?;
        if k != locs.len() {
            return None;
        }
        for l in locs {
            out.push((l, g.clone()));
        }
        // Another prefix follows the hyphen between them.
        if c.s[c.i..].starts_with('-') {
            c.i += 1;
        }
    }
    Some(out)
}

/// The reverse of `oxoacid_name`.
/// An oxoacid's acyl group as a prefix: the acid with its own OH gone ("phosphorodichloridoyl"
/// ← "phosphorodichloridic acid", "phosphorodichloridothioyl" ← "…thioic acid").
fn read_oxoacyl(w: &str) -> Option<String> {
    // "-oyl" for the oxygen acids, "-thioyl" and its kin keeping the chalcogen's own o.
    let bases = [w.strip_suffix("yl").filter(|b| ["thio", "seleno", "telluro"].iter().any(|t| b.ends_with(t))), w.strip_suffix("oyl")];
    let base = bases.into_iter().flatten().find(|base| {
        OXOACID_STEMS.iter().any(|st| st.1.iter().any(|t| !t.is_empty() && base.starts_with(t)))
            && read_oxoacid(&format!("{base}ic acid")).is_some()
    })?;
    let smi = read_oxoacid(&format!("{base}ic acid"))?;
    // The acid's own OH, which the group has in place of the bond to its parent. The acid is
    // written from its centre out, so taking that oxygen away leaves the centre first.
    let i = smi.find("(O)")?;
    Some(format!("{}{}", &smi[..i], &smi[i + 3..]))
}

fn read_oxoacid(name: &str) -> Option<String> {
    // The class of the name, and how many groups of it the centre carries.
    let mut body = name;
    let mut halide: Vec<&'static str> = Vec::new();
    let mut amides = 0;
    // An ester: the groups on the acid's own chalcogens are words of their own before it, each
    // with the atom it sits on where the acid offers more than one kind ("S-ethyl O-methyl
    // phenylphosphonothioate", P-65.6.3.2).
    let mut esters: Vec<(String, String)> = Vec::new();
    if let Some(sp) = name.rfind(' ') {
        let (pre, last) = (&name[..sp], &name[sp + 1..]);
        // Not the class words that end that way ("phosphonic diisocyanate").
        if (last.ends_with("ate") || last.ends_with("ite")) && !OXO_HALIDES.iter().any(|(w, _, _)| last.ends_with(w)) {
            for w in pre.split(' ') {
                // The marks, each naming the atom one of the word's groups sits on, and then
                // the whole of the rest as one group, which may be a composite name
                // ("(9H-fluoren-9-yl)methyl").
                let (marks, rest) = match w.split_once('-') {
                    Some((ms, r)) if !ms.is_empty() && ms.split(',').all(|x| ["o", "s", "se", "te"].contains(&x)) => {
                        (ms.split(',').map(String::from).collect::<Vec<String>>(), r)
                    }
                    _ => (Vec::new(), w),
                };
                let mut c = Cur::new(rest);
                let gs = match substituent(&mut c, 0).filter(|_| c.done()) {
                    Some((k, g)) => vec![g; k],
                    None => vec![substituent_whole(rest, 0)?],
                };
                if !marks.is_empty() && marks.len() != gs.len() {
                    return None;
                }
                for (i, g) in gs.into_iter().enumerate() {
                    esters.push((marks.get(i).cloned().unwrap_or_default(), g));
                }
            }
            if esters.is_empty() {
                return None;
            }
            body = last;
        }
    }
    let ester = !esters.is_empty();
    if ester {
        // The body is the last word, already taken above.
    } else if let Some(b) = name.strip_suffix(" acid") {
        body = b;
    } else {
        // The class words the name ends in, which may be more than one
        // ("phenylphosphonous bromide chloride").
        loop {
            let mut found = None;
            for (word, smi) in OXO_HALIDES.iter().map(|(w, _, s)| (*w, Some(*s))).chain([("amide", None)]) {
                for (k, mult) in MULT.iter().enumerate().take(4) {
                    if k == 0 {
                        continue;
                    }
                    let Some(b) = body.strip_suffix(&format!(" {}{}", mult, word)) else { continue };
                    if found.is_none_or(|(_, _, _, len): (&str, _, _, usize)| b.len() < len) {
                        found = Some((b, smi, k, b.len()));
                    }
                }
            }
            let Some((b, smi, k, _)) = found else { break };
            body = b;
            match smi {
                Some(x) => halide.extend(std::iter::repeat_n(x, k)),
                None => amides += k,
            }
        }
        if halide.is_empty() && amides == 0 {
            return None;
        }
    }
    // The retained acyl names of these acids, which carry no "-ic" or "-ous" ending.
    for (word, el, slots, am) in [("phosphoryl", 15u8, 3usize, 0usize), ("sulfuryl", 16, 2, 0), ("sulfamoyl", 16, 2, 1)] {
        let Some(head) = body.strip_suffix(word) else { continue };
        if esters.len() + amides != 0 || halide.len() + am != slots {
            return None;
        }
        let subs: Vec<String> = locant_prefixes(head, &["n"])?.into_iter().map(|(_, g)| g).collect();
        if am == 0 && !subs.is_empty() {
            return None;
        }
        let sym = if el == 16 { "S(=O)(=O)" } else { "P(=O)" };
        let amide = (am == 1).then(|| format!("(N{})", subs.iter().map(|g| format!("({})", g)).collect::<String>())).unwrap_or_default();
        let hs: String = halide.iter().map(|h| format!("({})", h)).collect();
        return Some(format!("{}{}{}", sym, amide, hs));
    }
    let (body, ending) = if ester {
        let (b, e) = ["ate", "ite"].iter().find_map(|e| body.strip_suffix(*e).map(|b| (b, *e)))?;
        (b, if e == "ate" { "ic" } else { "ous" })
    } else {
        ["ic", "ous"].iter().find_map(|e| body.strip_suffix(*e).map(|b| (b, *e)))?
    };
    // The longest stem first, or "bor" is found inside "boronothio".
    let mut stems: Vec<(u8, usize, &str)> = OXOACID_STEMS
        .iter()
        .flat_map(|(el, ss)| ss.iter().enumerate().skip(1).map(move |(k, w)| (*el, k, *w)))
        .filter(|s| !s.2.is_empty())
        .collect();
    stems.sort_by_key(|s| std::cmp::Reverse(s.2.len()));
    for (el, slots, stem) in stems {
        let Some(pos) = body.rfind(stem) else { continue };
        let (head, tail) = (&body[..pos], &body[pos + stem.len()..]);
        // The infix that lost its "o" before "ous" gets it back.
        // The infix that lost its "o" before "ous" gets it back; some keep it ("sulfurimidous").
        let owned = (ending == "ous" && !ester && !tail.is_empty()).then(|| format!("{}o", tail));
        let Some((doubles, mut singles)) = owned.as_deref().and_then(parse_infixes).or_else(|| parse_infixes(tail)) else { continue };
        if doubles.len() > 1 {
            continue;
        }
        let mut doubles = doubles;
        // A chalcogen fills the double bond before an acid group ("dimethylphosphinoselenoic
        // acid" is R₂P(=Se)OH, not R₂P(=O)SeH).
        // A chalcogen an ester group sits on stays where it is, the mark having said so.
        let marked = |x: &str| esters.iter().any(|(mk, _)| matches!((mk.as_str(), x), ("s", "S") | ("se", "[Se]") | ("te", "[Te]")));
        if doubles.is_empty() && ending == "ic" && el != 5 {
            if let Some(k) = singles.iter().position(|x| ["S", "[Se]", "[Te]"].contains(x) && !marked(x)) {
                doubles.push(match singles.remove(k) {
                    "S" => "=S",
                    "[Se]" => "=[Se]",
                    _ => "=[Te]",
                });
            }
        }
        let nitrid = doubles.first().is_some_and(|x| *x == "#N");
        // The amide groups: cited by the class word, or as infixes beside a halide.
        let mut amides = amides;
        while let Some(k) = singles.iter().position(|x| *x == "N") {
            singles.remove(k);
            amides += 1;
        }
        let halides = halide.len();
        let Some(left) = slots.checked_sub(usize::from(nitrid) + singles.len() + amides + halides) else { continue };
        if left > 0 && !halide.is_empty() {
            continue;
        }
        let double = match (doubles.first(), ending) {
            (Some(x), _) => (*x).to_string(),
            (None, "ic") if el != 5 => "=O".to_string(),
            (None, _) => String::new(),
        };
        // Sulfur's acids carry two double bonds for "-ic" and one for "-ous"; the name spells
        // out only what replaced an oxygen, so the rest are oxygens ("sulfurimidic diamide").
        let want = if el == 16 { usize::from(ending == "ic") + 1 } else { 1 };
        if el == 16 && doubles.len() > want {
            continue;
        }
        let extra: String = match el {
            16 => std::iter::repeat_n("(=O)", want.saturating_sub(usize::from(!double.is_empty()))).collect(),
            _ => String::new(),
        };
        if el == 5 && !double.is_empty() {
            continue;
        }
        let Some(prefixes) = oxoacid_prefixes(head) else { continue };
        // Every group sits either on the centre or on one of the nitrogens, in the order the
        // name cites them: the amide nitrogens first, a doubly bonded one last.
        let n_names: Vec<String> = (0..amides + usize::from(double.starts_with("=N") && !nitrid)).map(|i| format!("n{}", "'".repeat(i))).collect();
        let mut on_n: Vec<Vec<String>> = vec![Vec::new(); n_names.len()];
        let mut on_centre: Vec<String> = Vec::new();
        // With no locants, an amide's own groups fill its nitrogens, two to each and one to a
        // doubly bonded one ("hexamethylphosphoric triamide", "pentamethylsulfurimidous diamide").
        let room: usize = 2 * amides + usize::from(n_names.len() > amides);
        let spread = halide.is_empty() && amides > 0 && prefixes.len() == room && prefixes.iter().all(|(l, _)| l.is_empty());
        for (loc, g) in prefixes {
            if spread {
                // An amide nitrogen holds two groups, a doubly bonded one holds a single group.
                match (0..on_n.len()).find(|&i| on_n[i].len() < if i < amides { 2 } else { 1 }) {
                    Some(i) => on_n[i].push(g),
                    None => return None,
                }
            } else if loc.is_empty() || !loc.starts_with('n') {
                on_centre.push(g);
            } else if let Some(i) = n_names.iter().position(|n| *n == loc) {
                on_n[i].push(g);
            } else {
                return None;
            }
        }
        if on_centre.len() + slots > 4 {
            continue;
        }
        let sym = match el {
            15 => "P",
            33 => "[As]",
            51 => "[Sb]",
            16 => "S",
            _ => "B",
        };
        // The double-bonded nitrogen, which is the last of them, may carry a group.
        let double = match (double.starts_with("=N") && !nitrid, on_n.last()) {
            (true, Some(subs)) => format!("=N{}", subs.join("")),
            _ => double,
        };
        let amide_groups = on_n.iter().take(amides).map(|subs| format!("N{}", subs.iter().map(|g| format!("({})", g)).collect::<String>()));
        let mut singles: Vec<String> = singles.iter().map(|x| (*x).to_string()).collect();
        // Each group of the ester sits on the atom its mark names, and an unmarked one on an
        // oxygen of the acid while there is one.
        let mut left = left;
        let mut ester_groups: Vec<String> = Vec::new();
        for (mark, g) in &esters {
            let want = match mark.as_str() {
                "s" => Some("S"),
                "se" => Some("[Se]"),
                "te" => Some("[Te]"),
                _ => None,
            };
            let atom = match want {
                Some(w) => {
                    let k = singles.iter().position(|x| x == w)?;
                    singles.remove(k)
                }
                // A mark of "O" says the group sits on an oxygen of the acid and nowhere else;
                // with none to spare the name is an acid or a salt, not an ester
                // ("O-phenyl phosphorofluoridodithioate" is the anion).
                _ if left > 0 => {
                    left -= 1;
                    "O".to_string()
                }
                Some(_) | None if !mark.is_empty() => return None,
                _ => {
                    let k = singles.iter().position(|x| ["S", "[Se]", "[Te]"].contains(&x.as_str()))?;
                    singles.remove(k)
                }
            };
            ester_groups.push(format!("{}({})", atom, g));
        }
        // An ester name leaves no acid group free: with one left over the name is an acid or a
        // salt of it ("O-phenyl hydrogen phosphorofluoridodithioate", or the anion).
        if ester && (left > 0 || singles.iter().any(|x| ["S", "[Se]", "[Te]"].contains(&x.as_str()))) {
            continue;
        }
        let mut groups: Vec<String> = singles;
        groups.extend(amide_groups);
        groups.extend(halide.iter().map(|h| (*h).to_string()));
        groups.extend(std::iter::repeat_n("O".to_string(), left));
        groups.extend(ester_groups);
        let body = groups.iter().chain(on_centre.iter()).map(|g| format!("({})", g)).collect::<String>();
        // The double bond is a branch of its own, or what follows would hang from its atom.
        let double = if double.is_empty() { String::new() } else { format!("({})", double) };
        return Some(format!("{}{}{}{}", sym, double, extra, body));
    }
    None
}

/// The esters, amides and hydrazides of nitrous and nitric acid (P-67.1.4.1.1, P-66.1):
/// "pentyl nitrite", "S-methyl thionitrate", "dipropylnitrous amide",
/// "(chloromethyl)(methyl)nitramide", "N′-hexylidenenitrous hydrazide". The acids themselves,
/// their salts and the nitro group as a substituent are named elsewhere.
fn nitrogen_acid_name(m: &Mol, namer: &Namer, d: &Doc) -> Option<String> {
    // A carboxylic acid or the like is senior to these and the name is built on it instead.
    if namer.groups.iter().any(|g| g.kind >= Fg::Amide) {
        return None;
    }
    // The centre: a nitrogen carrying one oxygen of its own (nitrous) or two (nitric), and one
    // chalcogen or nitrogen beside them that holds the rest of the molecule.
    let mut found: Option<(usize, bool, usize)> = None;
    for p in 0..m.el.len() {
        if m.el[p] != 7 || m.iso[p] != 0 || m.sys_of[p].is_some() {
            continue;
        }
        let oxys: Vec<usize> = m.adj[p].iter().map(|x| x.0).filter(|&x| m.el[x] == 8 && m.deg(x) == 1 && m.iso[x] == 0).collect();
        let rest: Vec<(usize, u8)> = m.adj[p].iter().copied().filter(|x| !oxys.contains(&x.0)).collect();
        let [(x, 1)] = rest[..] else { continue };
        let nitric = match oxys.len() {
            // One oxygen, doubly bonded: nitrous acid.
            1 => {
                if m.chg[p] != 0 || !m.adj[p].iter().any(|y| y.0 == oxys[0] && y.1 == 2) {
                    continue;
                }
                false
            }
            2 => {
                if m.chg[p] != 1 || !oxys.iter().any(|&o| m.chg[o] == -1) {
                    continue;
                }
                true
            }
            _ => continue,
        };
        if !matches!(m.el[x], 7 | 8 | 16 | 34 | 52) || m.iso[x] != 0 {
            continue;
        }
        if found.is_some() {
            return None;
        }
        found = Some((p, nitric, x));
    }
    let (p, nitric, x) = found?;
    let blocked: HashSet<usize> = HashSet::from([p, x]);
    // Which of the acid's own atoms the group sits on, where it is not the oxygen.
    let (mark, infix) = match m.el[x] {
        16 => ("S", "thio"),
        34 => ("Se", "seleno"),
        52 => ("Te", "telluro"),
        _ => ("", ""),
    };
    let stem = match (nitric, m.el[x] == 7) {
        (true, true) => "nitramide".to_string(),
        (true, false) => format!("{}nitrate", infix),
        (false, true) => "nitrous".to_string(),
        (false, false) => format!("{}nitrite", infix),
    };
    let cand = if m.el[x] == 7 {
        // An amide of the acid, or a hydrazide when the nitrogen carries one of its own; the
        // far nitrogen's groups are cited with N′.
        let mut items: Vec<(&str, String)> = Vec::new();
        let mut far: Option<usize> = None;
        for &(y, k) in &m.adj[x] {
            if y == p {
                continue;
            }
            if m.el[y] == 7 && k == 1 && m.iso[y] == 0 {
                if far.is_some() {
                    return None;
                }
                far = Some(y);
                continue;
            }
            items.push(("N", namer.sub_name(x, y, &blocked)?));
        }
        if let Some(f) = far {
            let mut fb = blocked.clone();
            fb.insert(f);
            for &(y, _) in &m.adj[f] {
                if y != x {
                    items.push(("N\u{2032}", namer.sub_name(f, y, &fb)?));
                }
            }
        }
        let class = match (nitric, far.is_some()) {
            (true, false) => "nitramide",
            (true, true) => "nitric hydrazide",
            (false, false) => "nitrous amide",
            (false, true) => "nitrous hydrazide",
        };
        // With the amide nitrogen the only place a group can sit, no locants are needed at all
        // ("dipropylnitrous amide", P-16.3.3).
        let head = if far.is_none() {
            mononuclear(&items.iter().map(|i| i.1.clone()).collect::<Vec<String>>())
        } else {
            let mut groups: Vec<(String, Vec<&str>)> = Vec::new();
            for (loc, w) in &items {
                match groups.iter_mut().find(|g| g.0 == *w) {
                    Some(g) => g.1.push(loc),
                    None => groups.push((w.clone(), vec![loc])),
                }
            }
            groups.sort_by(|a, b| alpha_cmp(&a.0, &b.0));
            let mut head = String::new();
            for (w, locs) in &groups {
                head.push_str(&format!("{}-{}-", locs.join(","), mononuclear(&vec![w.clone(); locs.len()])));
            }
            head.strip_suffix('-').map(|h| h.to_string()).unwrap_or(head)
        };
        format!("{}{}", head, class)
    } else {
        // An ester: the group on the acid's own oxygen, sulfur, selenium or tellurium.
        let y = m.adj[x].iter().map(|y| y.0).find(|&y| y != p)?;
        if !m.is_c(y) || m.deg(x) != 2 {
            return None;
        }
        let word = namer.sub_name(x, y, &blocked)?;
        if mark.is_empty() {
            format!("{} {}", word, stem)
        } else {
            format!("{}-{} {}", mark, word, stem)
        }
    };
    let back = name_to_structure(&cand)?;
    crate::names::same_structure(&formats::expand_labels(&back), &formats::expand_labels(d)).then_some(cand)
}

/// The esters of the oxoacids of the halogens, by how many oxygens the halogen carries
/// (P-67.1.4.1.1, the retained names of P-67.1.1).
const HALOGEN_ESTERS: &[(u8, usize, &str)] = &[
    (9, 1, "hypofluorite"),
    (17, 1, "hypochlorite"),
    (17, 2, "chlorite"),
    (17, 3, "chlorate"),
    (17, 4, "perchlorate"),
    (35, 1, "hypobromite"),
    (35, 2, "bromite"),
    (35, 3, "bromate"),
    (35, 4, "perbromate"),
    (53, 1, "hypoiodite"),
    (53, 2, "iodite"),
    (53, 3, "iodate"),
    (53, 4, "periodate"),
];

/// Esters of those acids: "3-oxobutyl bromate", "phenyl hypofluorite". The acids themselves and
/// their salts are named elsewhere.
fn halogen_ester_name(m: &Mol, namer: &Namer, d: &Doc) -> Option<String> {
    if namer.groups.iter().any(|g| g.kind >= Fg::Amide) {
        return None;
    }
    let xs: Vec<usize> = (0..m.el.len()).filter(|&i| matches!(m.el[i], 9 | 17 | 35 | 53) && m.chg[i] == 0 && m.iso[i] == 0 && m.sys_of[i].is_none()).collect();
    let [x] = xs[..] else { return None };
    // The oxygen that carries the group, and the halogen's own oxygens beside it.
    let mut ester: Option<(usize, usize)> = None;
    let mut own = 0;
    for &(o, k) in &m.adj[x] {
        if m.el[o] != 8 || m.iso[o] != 0 || m.chg[o] != 0 {
            return None;
        }
        match (k, m.deg(o)) {
            (1, 2) => {
                let c = m.adj[o].iter().map(|y| y.0).find(|&y| y != x)?;
                if !m.is_c(c) || ester.is_some() {
                    return None;
                }
                ester = Some((o, c));
            }
            (_, 1) => own += 1,
            _ => return None,
        }
    }
    let (o, c) = ester?;
    let word = HALOGEN_ESTERS.iter().find(|e| e.0 == m.el[x] && e.1 == own + 1)?.2;
    let cand = format!("{} {}", strip_paren(&namer.sub_name(o, c, &HashSet::from([o, x]))?), word);
    let back = name_to_structure(&cand)?;
    crate::names::same_structure(&formats::expand_labels(&back), &formats::expand_labels(d)).then_some(cand)
}

/// SMILES for an ester of one of those acids: "3-oxobutyl bromate".
fn read_halogen_ester(name: &str) -> Option<String> {
    let (pre, last) = name.rsplit_once(' ')?;
    let (el, n, _) = HALOGEN_ESTERS.iter().find(|e| e.2 == last)?;
    let mut c = Cur::new(pre);
    let g = match substituent(&mut c, 0).filter(|_| c.done()) {
        Some((1, g)) => g,
        _ => substituent_whole(pre, 0)?,
    };
    let sym = match el {
        9 => "F",
        17 => "Cl",
        35 => "Br",
        _ => "I",
    };
    let doubles: String = std::iter::repeat_n("(=O)", n - 1).collect();
    Some(format!("{}{}(O({}))", sym, doubles, g))
}

/// SMILES for an ester, amide or hydrazide of nitrous or nitric acid: "pentyl nitrite",
/// "S-methyl thionitrate", "dipropylnitrous amide", "(chloromethyl)(methyl)nitramide".
fn read_nitrogen_acid(name: &str) -> Option<String> {
    let centre = |nitric: bool| if nitric { "[N+](=O)([O-])" } else { "N(=O)" };
    // An ester: the group on the acid's own chalcogen is a word of its own.
    if let Some(sp) = name.rfind(' ') {
        let (pre, last) = (&name[..sp], &name[sp + 1..]);
        for (word, nitric) in [("nitrite", false), ("nitrate", true)] {
            for (infix, atom) in [("", "O"), ("thio", "S"), ("seleno", "[Se]"), ("telluro", "[Te]")] {
                if *last != format!("{}{}", infix, word) {
                    continue;
                }
                let gs = locant_prefixes(pre, &["se", "te", "o", "s"])?;
                let [(_, g)] = &gs[..] else { return None };
                return Some(format!("{}({}({}))", centre(nitric), atom, g));
            }
        }
    }
    // An amide or a hydrazide, whose groups sit on its nitrogens.
    for (word, nitric, hydrazide) in [
        ("nitrous amide", false, false),
        ("nitramide", true, false),
        ("nitrous hydrazide", false, true),
        ("nitric hydrazide", true, true),
    ] {
        let Some(head) = name.strip_suffix(word) else { continue };
        let prefixes = locant_prefixes(head, &["n"])?;
        let (mut near, mut far): (Vec<String>, Vec<String>) = (Vec::new(), Vec::new());
        for (loc, g) in prefixes {
            match loc.as_str() {
                "n'" if hydrazide => far.push(g),
                "" | "n" => near.push(g),
                _ => return None,
            }
        }
        if !hydrazide && (near.len() > 2 || !far.is_empty()) {
            return None;
        }
        let arm = if hydrazide {
            format!("N({})", far.iter().map(|g| format!("({})", g)).collect::<String>())
        } else {
            String::new()
        };
        let body = near.iter().map(|g| format!("({})", g)).collect::<String>();
        return Some(format!("{}(N{}{})", centre(nitric), body, if arm.is_empty() { String::new() } else { format!("({})", arm) }));
    }
    None
}

/// Carbonic acid, the chains of it, and their esters (P-65.2.1.1, P-65.2.2, P-67.1.3.1):
/// "carbonic acid", "dimethyl carbonate", "methyl hydrogen carbonate", "methyl phenyl carbonate",
/// "dicarbonic acid", "dimethyl dicarbonate". A ring is named as a ring, so the oxygens must lie
/// outside one, and an acyl group on an oxygen makes an anhydride, which is named as one.
fn carbonate_name(m: &Mol, namer: &Namer) -> Option<String> {
    let centre = |c: usize| {
        m.is_c(c)
            && m.chg[c] == 0
            && m.iso[c] == 0
            && m.sys_of[c].is_none()
            && m.deg(c) == 3
            && m.adj[c].iter().all(|x| m.el[x.0] == 8 && m.iso[x.0] == 0 && m.sys_of[x.0].is_none())
            && m.adj[c].iter().filter(|x| x.1 == 2 && m.deg(x.0) == 1).count() == 1
    };
    let centres: Vec<usize> = (0..m.el.len()).filter(|&c| centre(c)).collect();
    if centres.is_empty() {
        return None;
    }
    // An oxygen bridging two of them belongs to the chain; the rest are its two ends.
    let bridge = |o: usize| m.el[o] == 8 && m.chg[o] == 0 && m.deg(o) == 2 && m.adj[o].iter().all(|y| centre(y.0) && y.1 == 1);
    let mut ends: Vec<usize> = Vec::new();
    for &c in &centres {
        let bridges = m.adj[c].iter().filter(|x| bridge(x.0)).count();
        let oxo = m.adj[c].iter().filter(|x| x.1 == 2).count();
        if bridges + oxo + ends.len() > centres.len() + 2 {
            return None;
        }
        for &(o, k) in &m.adj[c] {
            if k == 1 && !bridge(o) {
                ends.push(o);
            }
        }
    }
    // One chain, with an end at each of its two ends.
    if ends.len() != 2 {
        return None;
    }
    let mut seen = HashSet::from([centres[0]]);
    let mut stack = vec![centres[0]];
    while let Some(c) = stack.pop() {
        for &(o, _) in &m.adj[c] {
            if bridge(o) {
                for &(y, _) in &m.adj[o] {
                    if seen.insert(y) {
                        stack.push(y);
                    }
                }
            }
        }
    }
    if seen.len() != centres.len() {
        return None;
    }
    let n = centres.len();
    let set: HashSet<usize> = centres.iter().copied().collect();
    // Nothing elsewhere may be as senior as the group these carbons carry, or that group is the
    // one the name is built on ("2-[(methoxycarbonyl)oxy]acetic acid").
    if namer.groups.iter().any(|g| !set.contains(&g.c) && g.kind >= Fg::Amide) {
        return None;
    }
    let mut alkyls = Vec::new();
    let mut hydrogens = 0;
    let mut anions = 0;
    for &o in &ends {
        match (m.deg(o), m.chg[o]) {
            (1, 0) => hydrogens += 1,
            (1, -1) => anions += 1,
            (2, 0) => {
                let c = m.adj[o].iter().map(|y| y.0).find(|&y| set.contains(&y))?;
                let x = m.adj[o].iter().map(|y| y.0).find(|&y| y != c)?;
                // Also a silyl ester, as sulfuric acid has. An acyl group on the oxygen makes an
                // anhydride, which is named as one ("2-fluoropropanoic carbonic anhydride").
                if (!m.is_c(x) && m.el[x] != 14) || m.adj[x].iter().any(|y| y.1 == 2 && matches!(m.el[y.0], 7 | 8 | 16 | 34)) {
                    return None;
                }
                alkyls.push(strip_paren(&namer.sub_name(o, x, &HashSet::from([o, c]))?).to_string());
            }
            _ => return None,
        }
    }
    // The recommendations name these chains up to four carbons; a longer one is named as an
    // oxa chain with its ketone groups (P-65.2.2).
    let mult = MULT.get(n).filter(|x| n <= 4 && (n == 1 || !x.is_empty()))?;
    // The acid itself, with nothing on either end.
    if alkyls.is_empty() && anions == 0 {
        return Some(format!("{}carbonic acid", mult));
    }
    let h = if hydrogens == 1 { "hydrogen " } else { "" };
    let words = ester_words(alkyls);
    let body = format!("{}{}carbonate", h, mult);
    Some(if words.is_empty() { body } else { format!("{} {}", words.join(" "), body) })
}

/// The functional replacement infixes of carbonic acid (P-65.2.1): the infix, whether it fills
/// the carbon's double bond, and the SMILES of the group it stands for.
const CARBONIC_INFIXES: &[(&str, bool, &str)] = &[
    ("chlorid", false, "Cl"),
    ("bromid", false, "Br"),
    ("fluorid", false, "F"),
    ("iodid", false, "I"),
    ("cyanid", false, "C#N"),
    ("azid", false, "N=[N+]=[N-]"),
    ("isocyanatid", false, "N=C=O"),
    ("isothiocyanatid", false, "N=C=S"),
    ("imid", true, "=N"),
    ("hydrazono", true, "=NN"),
    ("peroxo", false, "OO"),
    ("thio", false, "S"),
    ("seleno", false, "[Se]"),
    ("telluro", false, "[Te]"),
];

/// The infixes of a name, joined as the recommendations write them: a linking "o" where the next
/// part begins with a consonant, none where it begins with a vowel or the last one ends in "o"
/// ("carbonochloridimidic", "carbonohydrazonodiselenoic", "carbonazidic").
fn join_infixes(stem: &str, parts: &[String]) -> String {
    let mut out = stem.to_string();
    for p in parts {
        if !p.starts_with(['a', 'e', 'i', 'o', 'u', 'y']) && !out.ends_with('o') {
            out.push('o');
        }
        out.push_str(p);
    }
    out
}

/// Carbonic acid with its oxygens replaced (P-65.2.1, P-66.1.1): "carbonotrithioic acid",
/// "carbonimidothioic acid", "carbonoperoxoic acid", "carbonochloridic acid",
/// "carbonohydrazonic acid", "carbamimidothioic acid", "carbonochloridic amide". The name says
/// nothing about which oxygen a lone chalcogen replaced, so it is used only where no choice is
/// left (the recommendations write "O-acid" or "S-acid" for the rest).
fn carbonic_replacement_name(m: &Mol, d: &Doc) -> Option<String> {
    // A pseudohalogen group brings a carbon of its own, so each is tried as the centre.
    (0..m.el.len())
        .filter(|&c| m.is_c(c) && m.chg[c] == 0 && m.iso[c] == 0 && m.sys_of[c].is_none() && (2..=3).contains(&m.deg(c)))
        .find_map(|c| carbonic_replacement_at(m, d, c))
}

fn carbonic_replacement_at(m: &Mol, d: &Doc, c: usize) -> Option<String> {
    let hydro = |x: usize| m.deg(x) == 1 && (m.chg[x] == 0 || m.chg[x] == -1);
    let mut infixes: Vec<&'static str> = Vec::new();
    let mut acids = 0;
    let mut amides = 0;
    let mut plain_double = false;
    let mut plain_single = 0;
    for &(x, k) in &m.adj[c] {
        if m.iso[x] != 0 || m.sys_of[x].is_some() {
            return None;
        }
        let kind: Option<&'static str> = match (m.el[x], k) {
            // The double bond: =O, or what stands in its place.
            (8, 2) if hydro(x) => {
                plain_double = true;
                None
            }
            (16, 2) if hydro(x) => Some("thio"),
            (34, 2) if hydro(x) => Some("seleno"),
            (52, 2) if hydro(x) => Some("telluro"),
            (7, 2) if m.deg(x) == 1 && m.chg[x] == 0 => Some("imid"),
            (7, 2) if m.chg[x] == 0 && m.deg(x) == 2 && m.adj[x].iter().all(|y| y.0 == c || (m.el[y.0] == 7 && m.deg(y.0) == 1 && m.chg[y.0] == 0)) => Some("hydrazono"),
            // A single bond: the acid groups, the halogens and the pseudohalogens.
            (8, 1) if hydro(x) => {
                plain_single += 1;
                acids += 1;
                None
            }
            (16, 1) if hydro(x) => {
                acids += 1;
                Some("thio")
            }
            (34, 1) if hydro(x) => {
                acids += 1;
                Some("seleno")
            }
            (52, 1) if hydro(x) => {
                acids += 1;
                Some("telluro")
            }
            // A peroxy acid group, –O–OH.
            (8, 1) if m.deg(x) == 2 && m.chg[x] == 0 => {
                let o2 = m.adj[x].iter().map(|y| y.0).find(|&y| y != c)?;
                if m.el[o2] != 8 || !hydro(o2) {
                    return None;
                }
                acids += 1;
                Some("peroxo")
            }
            (9, 1) => Some("fluorid"),
            (17, 1) => Some("chlorid"),
            (35, 1) => Some("bromid"),
            (53, 1) => Some("iodid"),
            // The amide group, and the pseudohalogens on nitrogen or carbon.
            (7, 1) if m.deg(x) == 1 && m.chg[x] == 0 => {
                amides += 1;
                None
            }
            (7, 1) if m.in_azide(x) => Some("azid"),
            (7, 1) if m.deg(x) == 2 && m.chg[x] == 0 => {
                // –N=C=O and –N=C=S.
                let y = m.adj[x].iter().find(|y| y.0 != c).filter(|y| y.1 == 2)?.0;
                let z = m.adj[y].iter().find(|z| z.0 != x).filter(|z| z.1 == 2 && m.deg(z.0) == 1)?.0;
                if !m.is_c(y) || m.deg(y) != 2 {
                    return None;
                }
                match m.el[z] {
                    8 => Some("isocyanatid"),
                    16 => Some("isothiocyanatid"),
                    _ => return None,
                }
            }
            (6, 1) => {
                // A cyanide group, –C≡N.
                let n = m.adj[x].iter().find(|y| y.0 != c).filter(|y| y.1 == 3 && m.el[y.0] == 7 && m.deg(y.0) == 1)?.0;
                let _ = n;
                (m.deg(x) == 2).then_some("cyanid")?.into()
            }
            _ => return None,
        };
        if let Some(k) = kind {
            infixes.push(k);
        }
    }
    // With nothing replaced the compound has a name of its own: carbonic acid, carbamic acid,
    // urea. So have the diamides of a single replacement: guanidine, thiourea, selenourea.
    if infixes.is_empty() || acids + amides == 0 || (acids == 0 && plain_single > 0) {
        return None;
    }
    if amides == 2 && infixes.len() == 1 && ["imid", "thio", "seleno", "telluro"].contains(&infixes[0]) {
        return None;
    }
    // A chalcogen could have replaced the double-bonded oxygen just as well, and the name would
    // not say which ("carbonothioic S-acid").
    if plain_double && infixes.iter().any(|i| ["thio", "seleno", "telluro"].contains(i)) {
        return None;
    }
    let stem = if acids > 0 && amides == 1 { "carbam" } else { "carbon" };
    if amides > 1 && acids > 0 {
        return None;
    }
    // Alike infixes are multiplied, in the order the recommendations cite them.
    let mut parts: Vec<String> = Vec::new();
    for (word, _, _) in CARBONIC_INFIXES {
        let k = infixes.iter().filter(|i| *i == word).count();
        if k > 0 {
            parts.push(format!("{}{}", MULT[k.min(4)], word));
        }
    }
    let class = match (acids, amides) {
        (0, 1) => " amide",
        (0, 2) => " diamide",
        (_, _) => " acid",
    };
    let body = join_infixes(stem, &parts);
    let body = body.strip_suffix("hydrazono").map(|b| format!("{b}hydrazon")).unwrap_or(body);
    let cand = format!("{}ic{}", body, class);
    let back = name_to_structure(&cand)?;
    crate::names::same_structure(&formats::expand_labels(&back), &formats::expand_labels(d)).then_some(cand)
}

/// The replacement infixes of a name, in order: what they replace on a double bond and what on
/// a single one. Alike infixes come multiplied, and a linking "o" may stand before them.
fn parse_infixes(mut rest: &str) -> Option<(Vec<&'static str>, Vec<&'static str>)> {
    let mut doubles: Vec<&'static str> = Vec::new();
    let mut singles: Vec<&'static str> = Vec::new();
    let extra: [(&str, bool, &str); 3] = [("amid", false, "N"), ("nitrid", true, "#N"), ("cyanatid", false, "OC#N")];
    while !rest.is_empty() {
        let mut hit = false;
        for (word, double, smi) in CARBONIC_INFIXES.iter().chain(extra.iter()) {
            for (k, mult) in MULT.iter().enumerate().take(4) {
                let w = format!("{}{}{}", if rest.starts_with('o') && !mult.is_empty() { "o" } else { "" }, mult, word);
                let w = if rest.starts_with(&w) { w } else { format!("o{}{}", mult, word) };
                if k == 0 || !rest.starts_with(&w) {
                    continue;
                }
                for _ in 0..k.max(1) {
                    if *double {
                        doubles.push(smi);
                    } else {
                        singles.push(smi);
                    }
                }
                rest = &rest[w.len()..];
                hit = true;
                break;
            }
            if hit {
                break;
            }
        }
        if !hit {
            return None;
        }
    }
    Some((doubles, singles))
}

/// The reverse of `carbonic_replacement_name`: "carbonimidothioic acid" → the carbon with each
/// replacement in place.
fn read_carbonic_replacement(name: &str) -> Option<String> {
    let (body, class) = ["ic acid", "ic amide", "ic diamide"].iter().find_map(|t| name.strip_suffix(t).map(|b| (b, *t)))?;
    // "carbonohydrazonic acid": the infix loses its own "o" before the ending.
    let owned = body.strip_suffix("hydrazon").map(|b| format!("{b}hydrazono"));
    let body = owned.as_deref().unwrap_or(body);
    let stem = ["carbono", "carbon", "carbamo", "carbam"].iter().find(|st| body.starts_with(**st))?;
    let amides = match class {
        "ic acid" => usize::from(stem.starts_with("carbam")),
        "ic amide" => 1,
        _ => 2,
    };
    let (mut doubles, mut singles) = parse_infixes(&body[stem.len()..])?;
    // More chalcogens than the single bonds can hold: one of them is the double bond
    // ("carbonotrithioic acid").
    if doubles.is_empty() && singles.len() + amides == 3 {
        let k = singles.iter().position(|s| ["S", "[Se]", "[Te]"].contains(s))?;
        doubles.push(match singles.remove(k) {
            "S" => "=S",
            "[Se]" => "=[Se]",
            _ => "=[Te]",
        });
    }
    if doubles.len() > 1 || singles.len() + amides > 2 {
        return None;
    }
    // What is left of carbonic acid: the double bond, then the two single bonds.
    let double = doubles.first().copied().unwrap_or("=O");
    let mut parts: Vec<String> = singles.iter().map(|s| s.to_string()).collect();
    for _ in 0..amides {
        parts.push("N".to_string());
    }
    while parts.len() < 2 {
        parts.push("O".to_string());
    }
    // A lone chalcogen on a single bond would say nothing about the double-bonded oxygen.
    if double == "=O" && singles.iter().any(|s| ["S", "[Se]", "[Te]"].contains(s)) {
        return None;
    }
    Some(format!("C({}){}", parts.join(")("), double))
}

/// R–O–P(=S)(F)S⁻: "O-phenyl phosphorofluoridodithioate" (functional replacement, P-67.1.2.4).
fn fluoridodithioate_name(m: &Mol, namer: &Namer) -> Option<String> {
    let ps: Vec<usize> = (0..m.el.len()).filter(|&i| m.el[i] == 15).collect();
    let [p] = ps[..] else { return None };
    if m.chg[p] == 0 && m.sys_of[p].is_none() && m.deg(p) == 4 {
        let has = |el: u8, k: u8, chg: i32| m.adj[p].iter().filter(|&&(x, o)| m.el[x] == el && o == k && m.deg(x) == 1 && m.chg[x] == chg).count();
        let ester: Vec<usize> = m.adj[p].iter().filter(|&&(x, o)| o == 1 && m.el[x] == 8 && m.deg(x) == 2 && m.chg[x] == 0 && m.sys_of[x].is_none()).map(|x| x.0).collect();
        if has(16, 2, 0) == 1 && has(16, 1, -1) == 1 && has(9, 1, 0) == 1 && ester.len() == 1 {
            let o = ester[0];
            let c = m.adj[o].iter().map(|y| y.0).find(|&y| y != p)?;
            if m.is_c(c) {
                let r = strip_paren(&namer.sub_name(o, c, &HashSet::from([o, p]))?).to_string();
                let r = if is_complex(&r) || r.contains('(') { format!("({r})") } else { r };
                return Some(format!("O-{r} phosphorofluoridodithioate"));
            }
        }
    }
    // A carbon group on P: "(4-phenoxyphenyl)phosphonofluoridodithioate".
    if m.chg[p] == 0 && m.sys_of[p].is_none() && m.deg(p) == 4 {
        let has = |el: u8, k: u8, chg: i32| m.adj[p].iter().filter(|&&(x, o)| m.el[x] == el && o == k && m.deg(x) == 1 && m.chg[x] == chg).count();
        let cs: Vec<usize> = m.adj[p].iter().filter(|&&(x, o)| o == 1 && m.is_c(x)).map(|x| x.0).collect();
        if has(16, 2, 0) == 1 && has(16, 1, -1) == 1 && has(9, 1, 0) == 1 && cs.len() == 1 {
            let r = strip_paren(&namer.sub_name(p, cs[0], &HashSet::from([p]))?).to_string();
            let r = if is_complex(&r) || r.contains('(') || r.contains('-') { format!("({r})") } else { r };
            return Some(format!("{r}phosphonofluoridodithioate"));
        }
    }
    None
}

fn phosphate_ester_name(m: &Mol, namer: &Namer) -> Option<String> {
    let ps: Vec<usize> = (0..m.el.len()).filter(|&i| m.el[i] == 15).collect();
    let [p] = ps[..] else { return None };
    if let Some(n) = phosphorous_amide_halide_ester(m, namer, p) {
        return Some(n);
    }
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
                // Also silyl esters: "bis(trimethylsilyl) (…)phosphonate".
                if !m.is_c(c) && m.el[c] != 14 {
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

/// Esters of phosphorous acid with an amide or halide in place of OH (P-67.1.2.4, functional
/// replacement): "2-cyanoethyl phosphorodichloridite", "2-cyanoethyl
/// N,N-bis(propan-2-yl)phosphoramidochloridite", "2-cyanoethyl
/// N,N,N′,N′-tetrakis(propan-2-yl)phosphorodiamidite" (the reagents of DNA synthesis).
fn phosphorous_amide_halide_ester(m: &Mol, namer: &Namer, p: usize) -> Option<String> {
    if m.chg[p] != 0 || m.sys_of[p].is_some() || m.deg(p) != 3 || m.adj[p].iter().any(|x| x.1 != 1) {
        return None;
    }
    let (mut alkyls, mut amides, mut halides) = (Vec::new(), Vec::new(), Vec::new());
    for &(x, _) in &m.adj[p] {
        match m.el[x] {
            8 if m.deg(x) == 2 && m.chg[x] == 0 && m.sys_of[x].is_none() => {
                let c = m.adj[x].iter().map(|y| y.0).find(|&y| y != p)?;
                if !m.is_c(c) {
                    return None;
                }
                alkyls.push(strip_paren(&namer.sub_name(x, c, &HashSet::from([x, p]))?).to_string());
            }
            7 if m.chg[x] == 0 && m.sys_of[x].is_none() && m.adj[x].iter().all(|y| y.1 == 1) => {
                let mut groups = Vec::new();
                for &(c, _) in m.adj[x].iter().filter(|y| y.0 != p) {
                    if !m.is_c(c) {
                        return None;
                    }
                    groups.push(strip_paren(&namer.sub_name(x, c, &HashSet::from([x, p]))?).to_string());
                }
                amides.push(groups);
            }
            9 | 17 | 35 if m.deg(x) == 1 => halides.push(m.el[x]),
            _ => return None,
        }
    }
    if alkyls.is_empty() || (amides.is_empty() && halides.is_empty()) {
        return None;
    }
    // The amide with more (or alphabetically earlier) groups takes N, the other N′.
    amides.sort_by(|a, b| b.len().cmp(&a.len()).then_with(|| a.join(",").cmp(&b.join(","))));
    let mut on_n: Vec<(String, Vec<String>)> = Vec::new();
    for (k, groups) in amides.iter().enumerate() {
        let loc = if k == 0 { "N" } else { "N′" };
        for g in groups {
            match on_n.iter_mut().find(|e| e.0 == *g) {
                Some(e) => e.1.push(loc.to_string()),
                None => on_n.push((g.clone(), vec![loc.to_string()])),
            }
        }
    }
    on_n.sort_by(|a, b| alpha_cmp(&a.0, &b.0));
    let n_prefix: Vec<String> = on_n
        .iter()
        .map(|(g, locs)| {
            let k = locs.len();
            let complex = is_complex(g) || is_compound_prefix(g) || substituted_alkyl(g);
            let mult = if k == 1 { String::new() } else if complex { mult_enclosed(k, g).to_string() } else { MULT[k].to_string() };
            let g = if k > 1 && complex { format!("({})", g) } else { g.clone() };
            format!("{}-{}{}", locs.join(","), mult, g)
        })
        .collect();
    let mut infixes: Vec<(&str, usize)> = Vec::new();
    if !amides.is_empty() {
        infixes.push(("amido", amides.len()));
    }
    for (el, word) in [(35u8, "bromido"), (17, "chlorido"), (9, "fluorido")] {
        let k = halides.iter().filter(|&&h| h == el).count();
        if k > 0 {
            infixes.push((word, k));
        }
    }
    let mut body: String = infixes.iter().map(|(w, k)| format!("{}{}", MULT[*k], w)).collect();
    body.pop(); // the last "o" gives way to "ite"
    let link = if body.starts_with('a') { "" } else { "o" };
    let acid = format!("{}phosphor{}{}ite", n_prefix.join("-") + if n_prefix.is_empty() { "" } else { "" }, link, body);
    Some(format!("{} {}", ester_words(alkyls).join(" "), acid))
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
        let mult = if *k == 1 { "" } else if complex { mult_enclosed(*k, &bare) } else { MULT.get(*k).copied().unwrap_or("") };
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
    /// Names of substituents already worked out, shared by every Namer over this molecule. The
    /// namer asks for the same substituent again and again while it weighs one name against
    /// another; the key carries what it was asked, and which Namer asked.
    subs: &'a std::cell::RefCell<std::collections::HashMap<(usize, usize, Vec<usize>, String), Option<String>>>,
    /// The structure itself, to read a name back and see that it says the same
    /// (an ester of a polybasic acid, whose alkyl words have an order of their own).
    doc: &'a Doc,
    groups: &'a [Group],
    principal: Option<Fg>,
    desc: &'a Descriptors,
    /// With several esters: the one named as the ester ("methyl …carboxylate"); the others
    /// become prefixes ("benzoyloxy", "methoxycarbonyl").
    main_ester: Option<usize>,
    /// The ester groups to cite as words, one bit each, when only some of them belong to the
    /// acid that gives the name ("2-(acetyloxy)ethyl methyl butanedioate").
    ester_set: Option<u64>,
    /// Every ester of a polybasic acid named at once, each alkyl group its own word
    /// (P-65.6.3.2.1): "ethyl methyl butanedioate".
    all_esters: bool,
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
    /// The anionic centres of a chain's own name, which the "ide" suffix says (P-74.1.1).
    ide: Vec<usize>,
    /// The λ atoms: the locant of each with its bonding number, lowest locant first. Low locants
    /// go to them, and between two of them the higher bonding number comes first (P-14.4).
    lam: Vec<u32>,
    /// The positions a "-ylium" name is built on, which number as a suffix does.
    ylium: Vec<usize>,
}

type Key = (Vec<u32>, Vec<u32>, Vec<u32>, Vec<u32>, Vec<u32>, Vec<u32>, Vec<u32>, Vec<u32>);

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
        // An anionic centre of a zwitterion is senior to the cationic one for low locants
        // (P-74.1.1), so its locants are weighed before the rest.
        let an = sorted(self.ide.iter().map(|&p| self.lk(p)).collect());
        let pl = sorted(self.principal.iter().map(|x| self.lk(x.0)).chain(self.ium.iter().map(|&p| self.lk(p))).chain(self.ylium.iter().map(|&p| self.lk(p))).collect());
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
        (ind, an, pl, hy, ml, prl, al, self.lam.clone())
    }
}

impl<'a> Namer<'a> {
    /// Whether the suffix of this name is an anion's: an acid salt of a polybasic acid is named
    /// from the group that has lost its hydron (P-65.6.2.3.1, P-77.3.2).
    fn anion_suffix(&self) -> bool {
        // Only the carboxylic acids: a sulfonic or sulfinic group that keeps its hydrogen beside
        // an ionized one is named by the word "hydrogen" (P-65.6.2.3.2), and where such a group
        // is not the one the suffix names it has no prefix of its own to fall back on.
        self.principal == Some(Fg::Acid)
            && self.groups.iter().any(|g| Some(g.kind) == self.principal && acid_anion(self.m, g))
    }

    /// Whether a group is one the suffix names. Where one acid group of the senior kind has lost
    /// its hydron, only such groups are named by the suffix and the ones that keep theirs are
    /// cited as "carboxy" (or "sulfo") prefixes, which is the preferred way of naming an acid
    /// salt: "potassium 3-carboxypropanoate", not "potassium hydrogen butanedioate"
    /// (P-65.6.2.3.1 method (1), P-77.3.2).
    fn suffix_group(&self, g: &Group) -> bool {
        // Amidines of different kinds take no suffix between them: the senior kind is named by
        // the suffix and the others by prefixes, "2-hydrazinyl-2-iminoethanehydrazonamide"
        // (P-66.4.2.1). The amides come before the hydrazides, the imidic acid's before the
        // hydrazonic acid's (P-41).
        if g.kind == Fg::Amidine && self.principal == Some(Fg::Amidine) {
            let rank = |g: &Group| {
                let on = |p: usize| g.atoms.iter().skip(2).any(|&a| self.m.adj[p].iter().any(|y| y.0 == a));
                2 * usize::from(on(g.atoms[1])) + usize::from(on(g.atoms[0]))
            };
            let best = self.groups.iter().filter(|x| x.kind == Fg::Amidine).map(rank).min();
            return Some(rank(g)) == best;
        }
        Some(g.kind) == self.principal && (!self.anion_suffix() || acid_anion(self.m, g))
    }

    /// Whether an ester group is one of those the name cites as a word; the rest are prefixes.
    fn ester_cited(&self, gi: usize) -> bool {
        self.main_ester.is_none_or(|e| e == gi) && self.ester_set.is_none_or(|s| gi < 64 && s >> gi & 1 == 1)
    }

    fn name(&self) -> Option<String> {
        let m = self.m;
        let principal = self.principal;
        if let Some(u) = self.urea_name() {
            return Some(u);
        }
        if let Some(u) = self.cyanamide_name() {
            return Some(u);
        }
        // Ester: the alkyl part is named separately, as the first word.
        let mut excluded: HashSet<usize> = HashSet::new();
        // The alkyl group of each ester, by the group it belongs to; as many esters must end
        // up on the parent.
        let mut ester_alkyls: Vec<(usize, String)> = Vec::new();
        let is_ester = |k: Fg| matches!(k, Fg::Ester | Fg::SulfonicEster | Fg::ThioEster);
        // The O (of a thio ester, the S) between the acid part and the alkyl group.
        let ester_o = |g: &Group| if matches!(g.kind, Fg::Ester | Fg::ThioEster) { g.atoms[1] } else { g.atoms[3] };
        if principal.is_some_and(is_ester) {
            let esters: Vec<usize> = (0..self.groups.len()).filter(|&gi| Some(self.groups[gi].kind) == principal && self.ester_cited(gi)).collect();
            if esters.len() > 1 && !self.all_esters {
                // Every acid group of one polybasic acid esterified: all of the alkyl groups
                // are cited as separate words before the name of the acid (P-65.6.3.2.1),
                // "ethyl methyl butanedioate", "dimethyl benzene-1,4-dicarboxylate". The
                // thio esters' own "S-" marks are not written that way yet.
                if principal != Some(Fg::ThioEster) {
                    if let Some(n) = (Namer { all_esters: true, ..*self }).name() {
                        return Some(n);
                    }
                    // Only some of the esters belong to the acid the name is built on; the rest
                    // are cited as prefixes inside the words ("2-(acetyloxy)ethyl methyl
                    // butanedioate", P-65.6.3.3.4.2). The most that can be cited as words wins.
                    if esters.len() <= 8 {
                        let mut sets: Vec<(usize, u64)> = (0..1u64 << esters.len())
                            .map(|b| ((0..esters.len()).filter(|k| b >> k & 1 == 1).map(|k| 1u64 << esters[k]).sum::<u64>(), b.count_ones() as usize))
                            .filter(|x| x.1 >= 2 && x.1 < esters.len())
                            .map(|(mask, k)| (k, mask))
                            .collect();
                        sets.sort_by(|a, b| b.0.cmp(&a.0).then(a.1.cmp(&b.1)));
                        for (_, mask) in sets {
                            // Only a name that reads back as the same compound: citing some of
                            // the esters as words can leave a group whose place the name does
                            // not say.
                            if let Some(n) = (Namer { all_esters: true, ester_set: Some(mask), ..*self }).name() {
                                let ok = name_to_structure(&n).is_some_and(|b| {
                                    crate::names::same_structure(&formats::expand_labels(&b), &formats::expand_labels(self.doc))
                                });
                                if ok {
                                    return Some(n);
                                }
                            }
                        }
                    }
                }
                // Otherwise one of them is the ester and the rest are prefixes: name the one
                // with the smallest alcohol part as the ester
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
            if esters.is_empty() {
                return None;
            }
            for &gi in &esters {
                let g = &self.groups[gi];
                let o = ester_o(g);
                let r = g.extra?;
                for a in side(m, o, r, &HashSet::from([o])) {
                    excluded.insert(a);
                }
                let alkyl = self.sub_name(o, r, &HashSet::from([o]))?;
                // The sulfur is cited in the name: "S-ethyl ethanethioate" (P-65.6.3.3).
                let mark = if g.kind == Fg::ThioEster { "S-" } else { "" };
                ester_alkyls.push((gi, format!("{mark}{}", strip_paren(&alkyl))));
            }
        }
        // Nitrile carbons that are not the main group are named "cyano" and stay out of the
        // parent; amide and ester carbons stay in the chain as "-oxo" with "amino"/"methoxy".
        for g in self.groups {
            if !self.suffix_group(g) && matches!(g.kind, Fg::Nitrile | Fg::Acid) {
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
        // Every path between two atoms of the given set is a candidate chain.
        let mut chains = |set: &HashSet<usize>, least: usize, parents: &mut Vec<Parent>| {
            let mut ends: Vec<usize> = set.iter().copied().collect();
            ends.sort_unstable();
            for &s in &ends {
                let mut prev = vec![usize::MAX; m.el.len()];
                let mut seen = HashSet::from([s]);
                let mut q = std::collections::VecDeque::from([s]);
                while let Some(u) = q.pop_front() {
                    for &(v, _) in &m.adj[u] {
                        if set.contains(&v) && seen.insert(v) {
                            prev[v] = u;
                            q.push_back(v);
                        }
                    }
                }
                for &t in &ends {
                    if t < s || !seen.contains(&t) {
                        continue;
                    }
                    let mut p = vec![t];
                    let mut c = t;
                    while c != s {
                        c = prev[c];
                        p.push(c);
                    }
                    if p.len() >= least {
                        parents.push(Parent { atoms: p, sys: None });
                    }
                }
            }
        };
        let chain_ium = self.ium == Some(CHAIN_IUM);
        let acyclic: HashSet<usize> = (0..m.el.len()).filter(|&i| (self.ium.is_none() || chain_ium) && m.is_c(i) && m.sys_of[i].is_none() && !excluded.contains(&i)).collect();
        chains(&acyclic, 1, &mut parents);
        // Skeletal replacement ("a") names: a chain of carbon and heteroatoms with four or more
        // heterounits, which P-51.4.1.1 asks for in place of a substitutive or multiplicative name.
        let a_prefix = |e: u8| crate::rules::REPLACEMENT_PREFIXES.iter().any(|x| x.0 == e);
        let hetero_atoms = (0..m.el.len()).filter(|&i| m.sys_of[i].is_none() && m.chg[i] == 0 && !m.is_c(i) && a_prefix(m.el[i])).count();
        if (self.ium.is_none() || chain_ium) && hetero_atoms >= 4 && !NO_REPL.with(|c| c.get()) {
            let set: HashSet<usize> = (0..m.el.len())
                .filter(|&i| m.sys_of[i].is_none() && m.chg[i] == 0 && !excluded.contains(&i) && (m.is_c(i) || a_prefix(m.el[i])))
                .collect();
            let mut cand: Vec<Parent> = Vec::new();
            chains(&set, 5, &mut cand);
            for p in cand {
                if self.replacement_units(&p.atoms).is_some() {
                    parents.push(p);
                }
            }
        }
        // A chain of two or more like heteroatoms is a parent hydride of its own and senior to
        // a carbon chain (P-68.3.1, P-68.4.1): "dimethyltrisulfane", "1,2-dimethylhydrazine",
        // "diphenyldiazene". One heteroatom alone is not; it stays a prefix on the carbon
        // ("methoxymethane", "(methylsulfanyl)methane").
        if self.ium.is_none() || chain_ium {
            for el in [7u8, 8, 15, 16, 33, 34, 51, 52] {
                let set: HashSet<usize> = (0..m.el.len())
                    .filter(|&i| m.el[i] == el && m.sys_of[i].is_none() && (m.chg[i] == 0 || (chain_ium && (chain_cation(m, i) || chain_anion(m, i)))) && m.iso[i] == 0 && !excluded.contains(&i))
                    .collect();
                chains(&set, 2, &mut parents);
            }
        }
        // One chalcogen atom that carries the suffix of a chalcogen chain is a parent as well:
        // "[(methylsulfanyl)oxy]sulfanol", "methoxysulfanediselenoperoxol" (P-68.4.2).
        for g in self.groups {
            if chalcogen(m.el[g.c]) && m.sys_of[g.c].is_none() && matches!(g.kind, Fg::Alcohol | Fg::Thiol | Fg::Selenol | Fg::Tellurol | Fg::Peroxol) && !parents.iter().any(|p| p.atoms.contains(&g.c)) {
                parents.push(Parent { atoms: vec![g.c], sys: None });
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
        // The last word: the name that comes first in alphanumerical order (P-45.5),
        // "[(methylperoxy)sulfanyl]methane", not "[(methylsulfanyl)peroxy]methane".
        // Applied only to chains of unlike chalcogens so far: as a general rule it needs the
        // criteria that come before it (lowest locants in the order of citation, P-45.2.3).
        let unlike = (0..m.el.len()).any(|a| chalcogen(m.el[a]) && m.sys_of[a].is_none() && m.adj[a].iter().any(|y| chalcogen(m.el[y.0]) && m.el[y.0] != m.el[a] && y.1 == 1));
        let spelled = |nb: &Numbered| -> String {
            if !unlike {
                return String::new();
            }
            // The prefixes as the name will cite them: alike ones once, with their multiplier.
            let mut words: Vec<(&str, usize)> = Vec::new();
            for p in &nb.prefixes {
                match words.iter_mut().find(|w| w.0 == p.1) {
                    Some(w) => w.1 += 1,
                    None => words.push((p.1.as_str(), 1)),
                }
            }
            words.sort_by(|a, b| alpha_cmp(a.0, b.0));
            let mut text = String::new();
            for (w, k) in words {
                let complex = w.starts_with(['(', '[', '{']) || w.contains(|c: char| c.is_ascii_digit());
                text.push_str(match (k, complex) {
                    (1, _) => "",
                    (2, false) => "di",
                    (3, false) => "tri",
                    (4, false) => "tetra",
                    (2, true) => "bis",
                    (3, true) => "tris",
                    (4, true) => "tetrakis",
                    _ => "",
                });
                text.push_str(w);
            }
            text.chars().filter(|c| c.is_ascii_alphabetic()).map(|c| c.to_ascii_lowercase()).collect()
        };
        let mut best: Option<((usize, (usize, usize, usize), usize, usize, usize, usize, usize), (Key, Vec<u32>, Vec<u32>, String), Numbered)> = None;
        for p in &parents {
            for (atoms, labels) in self.numberings(p) {
                let Some(nb) = self.describe(atoms, labels, p.sys) else { continue };
                let terminal_inside = p.sys.is_none()
                    && nb.principal.iter().filter(|&&(_, gi)| nb.atoms.contains(&self.groups[gi].c)).any(|&(pos, gi)| matches!(self.groups[gi].kind, Fg::Acid | Fg::ThioEster | Fg::Peroxoic | Fg::Imidic | Fg::Hydrazonic | Fg::ImidoThioic | Fg::ThioicS | Fg::ThioicO | Fg::Dithioic | Fg::Aldehyde | Fg::Nitrile | Fg::Hydrazide | Fg::Thioamide | Fg::Amidine | Fg::Amide | Fg::Ester) && pos != 0 && pos + 1 != nb.atoms.len());
                if terminal_inside {
                    continue;
                }
                // The carbon of an isocyanate or isothiocyanate group is a parent only when
                // nothing else is: "isocyanatomethane", not "(methylimino)(oxo)methane".
                let cumulated = p.sys.is_none() && p.atoms.len() == 1 && m.is_c(p.atoms[0]) && {
                    let adj = &m.adj[p.atoms[0]];
                    adj.len() == 2
                        && adj.iter().any(|y| y.1 == 2 && m.el[y.0] == 7 && m.adj[y.0].len() == 2)
                        && adj.iter().any(|y| y.1 == 2 && matches!(m.el[y.0], 8 | 16 | 34 | 52) && m.adj[y.0].len() == 1)
                };
                // A chain of two chalcogens is a parent only when it carries the principal
                // group ("methyldioxidanethiol"); with substituents alone the compound is
                // named as a sulfide or peroxide is, by prefixes ("(methyldisulfanyl)methane",
                // P-63.3.1). Three or more are always the parent ("dimethyltrisulfane").
                if p.sys.is_none() && p.atoms.len() == 2 && !m.is_c(p.atoms[0]) && !matches!(m.el[p.atoms[0]], 7 | 15 | 33 | 51) && nb.principal.is_empty() && nb.ium.is_empty() {
                    continue;
                }
                // The parent holds as much of the principal groups as it can (P-44.1.1): a
                // group's carbon goes outside it only where it must ("propane-1,2,3-tricarboxylic
                // acid"), after the seniority of the parent itself is settled.
                let inside = nb.principal.iter().filter(|&&(_, gi)| nb.atoms.contains(&self.groups[gi].c)).count();
                // A chain that skeletal replacement must name comes before any substitutive
                // parent, once the seniority of the parent itself is settled (P-51.4.1.1).
                let repl = usize::from(p.sys.is_none() && p.atoms.iter().any(|&a| !m.is_c(a)) && p.atoms.iter().any(|&a| m.is_c(a)) && self.replacement_units(&p.atoms).is_some());
                let score = (2 * nb.principal.len() + usize::from(!cumulated), ring_seniority(m, p), repl, inside, nb.atoms.len(), nb.doubles.len() + nb.triples.len(), nb.prefixes.len());
                let key = (nb.key(), iso_key(&nb), self.stereo_key(&nb), spelled(&nb));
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
                .filter(|&gi| Some(self.groups[gi].kind) == principal && (self.groups[gi].kind != Fg::Amidine || self.suffix_group(&self.groups[gi])) && (!is_ester(self.groups[gi].kind) || self.ester_cited(gi)) && set.contains(&self.groups[gi].c))
                .count()
        };
        if principal.is_some() && parents.iter().map(principal_on).max().unwrap_or(0) > nb.principal.len() {
            return None;
        }
        // The ester named as "methyl …-oate" must be on the parent; otherwise its alkyl word
        // would be there besides a "(methoxycarbonyl)" prefix.
        if !ester_alkyls.is_empty() && nb.principal.iter().filter(|&&(_, gi)| is_ester(self.groups[gi].kind)).count() != ester_alkyls.len() {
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
                    Fg::SulfinicAcid => m.chg[g.atoms[2]],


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
                [("carboxylic acid", "carboxylate"), ("sulfonic acid", "sulfonate"), ("sulfinic acid", "sulfinate"), ("oic acid", "oate"), ("ic acid", "ate")]
                    .iter()
                    .find_map(|(a, b)| t.strip_suffix(a).map(|h| format!("{}{}", h, b)))
                    // Already written with the ring cation: "pyridin-1-ium-3-carboxylate".
                    .or_else(|| (!nb.ium.is_empty() && (t.ends_with("carboxylate") || t.ends_with("sulfonate"))).then(|| t.clone()))
            } else {
                None
            };
            parent.text = ion?;
        }
        // The double bond from a parent atom to the nitrogen of its suffix has a configuration of
        // its own, cited with the locant of that atom: "(2E,3Z)-N²,N³-dihydroxypentane-2,3-diimine"
        // (P-93.5.1.4.2).
        let suffix_bonds: Vec<(u32, String)> = nb
            .principal
            .iter()
            .filter_map(|&(_, gi)| {
                // The imine suffix alone: an amidine's or an imidic acid's nitrogens change places
                // too readily for their names to state one form.
                // An amidoxime's oxygen holds its nitrogen in place, so a configuration that is
                // drawn is cited ("(Z)-N′-hydroxybenzenecarboximidamide"); an undefined one is not.
                let oxime = |g: &Group| g.kind == Fg::Amidine && m.adj[g.atoms[0]].iter().any(|y| m.el[y.0] == 8);
                let g = self.groups.get(gi).filter(|g| g.kind == Fg::Imine || oxime(g))?;
                let n = g.atoms.iter().copied().find(|&x| !nb.atoms.contains(&x) && m.el[x] == 7 && m.adj[g.c].iter().any(|y| y.0 == x && y.1 == 2))?;
                let c = self.desc.bond(g.c, n)?;
                if g.kind == Fg::Amidine {
                    if c == crate::cip::UNDEFINED || nb.principal.len() != 1 {
                        return None;
                    }
                    // The group's carbon may stand outside the parent, with no locant of its own.
                    return Some(match nb.atoms.iter().position(|&a| a == g.c) {
                        Some(k) => (locant_key(&nb.labels[k]), format!("{}{}", nb.labels[k], c)),
                        None => (0, c.to_string()),
                    });
                }
                let k = nb.atoms.iter().position(|&a| a == g.c)?;
                Some((locant_key(&nb.labels[k]), format!("{}{}", nb.labels[k], c)))
            })
            .collect();
        let stereo = self.stereo_prefix(&nb.atoms, &nb.labels, nb.sys.is_none() || nb.sys.is_some_and(|s| matches!(m.systems[s].kind, SysKind::Carbo { aromatic: false, .. })), suffix_bonds);
        let labels = self.parent_nuclides(&nb);
        if !labels.is_empty() && parent.text.starts_with(|c: char| c.is_ascii_digit()) {
            // "1H-indole" and the like: where the label goes isn't settled here.
            return None;
        }
        // Groups on N and on carbon together keep all locants: "N-methyl-1-phenylmethanamine".
        let mixed = nb.prefixes.iter().any(|p| is_n_loc(&p.0)) && nb.prefixes.iter().any(|p| !is_n_loc(&p.0));
        let omit = parent.omit_prefix_locants || self.locants_needless(&nb);
        let rest = cat(&assemble_list(&nb.prefixes, omit && !mixed), &format!("{}{}", labels, parent.text));
        let whole = format!("{}{}", bare_stereo(&stereo, &rest), rest);
        if ester_alkyls.is_empty() {
            return Some(whole);
        }
        // Alike alkyl groups are multiplied ("dimethyl", "bis(2-ethylhexyl)"). Groups that
        // differ need the locant of their own acid group, unless the acid groups are alike
        // ("ethyl methyl butanedioate", but "1-benzyl 2-tert-butyl …-1,2-dicarboxylate").
        let alike = ester_alkyls.iter().all(|a| a.1 == ester_alkyls[0].1);
        let same_place = || {
            let cl = symmetry_classes(m, &excluded);
            ester_alkyls.iter().all(|a| cl[self.groups[a.0].c] == cl[self.groups[ester_alkyls[0].0].c])
        };
        let words = if alike || same_place() {
            ester_words(ester_alkyls.into_iter().map(|a| a.1).collect())
        } else {
            let mut with: Vec<(String, String)> = Vec::new();
            for (gi, name) in ester_alkyls {
                let pos = nb.principal.iter().find(|p| p.1 == gi)?.0;
                with.push((nb.labels.get(pos)?.clone(), name));
            }
            ester_words_at(with)
        };
        // The alkyl words stand in an order of their own, so the name is read back to see
        // that it says the same structure; if it does not, one ester is named and the rest
        // are prefixes instead.
        let cand = format!("{} {}", words.join(" "), whole);
        // Alike alkyl groups may go in any order, so only a name whose groups differ is read
        // back to see that it says the same structure.
        if alike {
            return Some(cand);
        }
        let back = name_to_structure(&cand)?;
        crate::names::same_structure(&formats::expand_labels(&back), &formats::expand_labels(self.doc)).then_some(cand)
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
        format!("({})", parts.join(","))
    }

    /// "(2S)-", "(2R,3E)-": the descriptors of these atoms (and the double bonds between
    /// neighbours in the list, when `chain`), each with its locant, as IUPAC names cite them.
    fn stereo_prefix(&self, atoms: &[usize], labels: &[String], chain: bool, more: Vec<(u32, String)>) -> String {
        let mut items: Vec<(u32, String)> = more;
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

    /// The configurations in locant order, Z before E and R before S: where a numbering is open
    /// the one giving these the lower locants is the name's (P-31.1.4.3.4).
    fn stereo_key(&self, nb: &Numbered) -> Vec<u32> {
        let rank = |c: char| match c {
            'Z' | 'R' => 0,
            'E' | 'S' => 1,
            _ => 2,
        };
        let chain = nb.sys.is_none();
        let mut items: Vec<u32> = Vec::new();
        for (k, &a) in nb.atoms.iter().enumerate() {
            if let Some(&c) = self.desc.centres.get(&a) {
                items.push(locant_key(&nb.labels[k]) * 4 + rank(c));
            }
            if chain && k + 1 < nb.atoms.len() {
                if let Some(c) = self.desc.bond(a, nb.atoms[k + 1]) {
                    items.push(locant_key(&nb.labels[k]) * 4 + rank(c));
                }
            }
        }
        items.sort();
        items
    }

    /// All numberings of a parent: (atoms in locant order, their locants).
    /// The heterounits of a chain that skeletal replacement ("a") nomenclature could name, or
    /// None where it may not be used (P-51.4.1.1, P-51.4.1.4): four or more of them, at least one
    /// carbon, both ends a carbon or one of the elements that may end a heterochain, and no
    /// heteroatom part of the principal characteristic group. A run of two like heteroatoms is one
    /// unit (-SS-, "disulfanediyl"); three in a row are a parent hydride of their own
    /// ("trisulfane"), which may not be a unit at all, so such a chain is left to its own name.
    fn replacement_units(&self, path: &[usize]) -> Option<usize> {
        let m = self.m;
        let a_prefix = |e: u8| crate::rules::REPLACEMENT_PREFIXES.iter().any(|x| x.0 == e);
        if !path.iter().any(|&a| m.is_c(a)) || path.iter().any(|&a| !m.is_c(a) && !a_prefix(m.el[a])) {
            return None;
        }
        // The chain ends in a carbon or in one of the elements of P-15.4.3.1.
        let ends_ok = |&a: &usize| m.is_c(a) || matches!(m.el[a], 15 | 33 | 51 | 83 | 14 | 32 | 50 | 82 | 5);
        if !path.first().is_some_and(ends_ok) || !path.last().is_some_and(ends_ok) {
            return None;
        }
        // Every bond of the chain is a single or a double one, and no atom of it carries a charge.
        if path.iter().any(|&a| m.chg[a] != 0) {
            return None;
        }
        // A heteroatom that the principal group is built on is named by the suffix, not by an
        // "a" prefix ("methoxymethyl methyl phosphonate", not "2,4,6-trioxa-3λ⁵-phosphaheptan-3-one").
        for g in self.groups {
            if Some(g.kind) == self.principal && (g.atoms.iter().chain(std::iter::once(&g.c))).any(|a| path.contains(a) && !m.is_c(*a)) {
                return None;
            }
        }
        let mut units = 0;
        let mut k = 0;
        while k < path.len() {
            if m.is_c(path[k]) {
                k += 1;
                continue;
            }
            let mut j = k;
            while j + 1 < path.len() && !m.is_c(path[j + 1]) {
                j += 1;
            }
            let run = &path[k..=j];
            match run.len() {
                1 => units += 1,
                2 if m.el[run[0]] == m.el[run[1]] => units += 1,
                // Three or more in a row, or two of different elements, make a unit of their own
                // whose name the recommendations give ("trisulfane", "dithioxanediyl"): those
                // chains keep the names they have.
                _ => return None,
            }
            k = j + 1;
        }
        (units >= 4).then_some(units)
    }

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
                    return vec![plain(p.atoms.clone())];
                }
                let mut r = p.atoms.clone();
                r.reverse();
                let both = vec![p.atoms.clone(), r];
                // A chain named by skeletal replacement has a fixed numbering, which the
                // heteroatoms settle before anything else: the lower locant set for all of them
                // together, then for those cited first in the seniority order of the "a"
                // prefixes, then the lower locants for a higher bonding number (P-15.4.3.2.1,
                // P-15.4.3.2.5). The rest of the name follows it.
                if p.atoms.iter().any(|&a| !m.is_c(a)) && p.atoms.iter().any(|&a| m.is_c(a)) {
                    let key = |v: &Vec<usize>| {
                        let at = |f: &dyn Fn(usize) -> bool| v.iter().enumerate().filter(|x| f(*x.1)).map(|(k, _)| k as u32 + 1).collect::<Vec<u32>>();
                        let all = at(&|a| !m.is_c(a));
                        let by_el: Vec<Vec<u32>> = crate::rules::REPLACEMENT_PREFIXES.iter().map(|&(el, _)| at(&|a| m.el[a] == el)).collect();
                        // The higher bonding number first, so its locant is weighed as the
                        // negative of the number ("2λ⁴,5,8,11-tetrathiadodecane").
                        let mut lam: Vec<(i32, u32)> = v
                            .iter()
                            .enumerate()
                            .filter(|x| !m.is_c(*x.1) && m.hypervalent(*x.1))
                            .map(|(k, &a)| (-(m.bonding(a)), k as u32 + 1))
                            .collect();
                        lam.sort();
                        (all, by_el, lam)
                    };
                    let best = both.iter().map(key).min();
                    return both.into_iter().filter(|v| Some(key(v)) == best).map(plain).collect();
                }
                both.into_iter().map(plain).collect()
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
            if !self.suffix_group(g) || (matches!(g.kind, Fg::Ester | Fg::SulfonicEster | Fg::ThioEster) && !self.ester_cited(gi)) {
                continue;
            }
            if set.contains(&g.c) {
                if matches!(g.kind, Fg::Amine | Fg::Aminium | Fg::Imine) {
                    let nn = g.extra?;
                    if amine_ns.contains(&nn) {
                        continue;
                    }
                    amine_ns.push(nn);
                }
                principal.push((pos(g.c)?, gi));
                consumed.extend(g.atoms.iter().copied());
            } else if matches!(g.kind, Fg::Acid | Fg::ThioEster | Fg::Peroxoic | Fg::Imidic | Fg::Hydrazonic | Fg::ImidoThioic | Fg::ThioicS | Fg::ThioicO | Fg::Dithioic | Fg::Aldehyde | Fg::Nitrile | Fg::Hydrazide | Fg::Thioamide | Fg::Amidine | Fg::Amide | Fg::Ester) {
                // The group's carbon sits outside the parent: on a ring, on a chain of
                // heteroatoms, or on a carbon chain that could not hold them all at its ends
                // ("benzenecarboxamide", "hydrazinecarbothioamide",
                // "propane-1,2,3-tricarboxylic acid"). The group's own atoms
                // must lie outside too, or the suffix would name them twice ("H₂N–NH–CHO" is
                // formohydrazide, not "hydrazinecarbaldehyde").
                let apart = g.atoms.iter().chain(g.extra.iter()).all(|a| !set.contains(a));
                if let Some(&(r, _)) = m.adj[g.c].iter().find(|x| set.contains(&x.0)).filter(|_| apart) {
                    principal.push((pos(r)?, gi));
                    consumed.insert(g.c);
                    consumed.extend(g.atoms.iter().copied());
                }
            }
        }
        if principal.len() > 1 && principal.iter().any(|&(_, gi)| set.contains(&self.groups[gi].c)) && principal.iter().any(|&(_, gi)| !set.contains(&self.groups[gi].c)) {
            return None;
        }
        if matches!(self.principal, Some(Fg::Ester | Fg::SulfonicEster | Fg::ThioEster)) {
            for (_, g) in self.groups.iter().enumerate().filter(|(gi, g)| Some(g.kind) == self.principal && self.ester_cited(*gi)) {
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
            let ketones: Vec<usize> = principal.iter().filter(|x| matches!(self.groups[x.1].kind, Fg::Ketone | Fg::Thione | Fg::Imine)).map(|x| x.0).collect();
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
                    // The locant of the nitrogen's own place, primes and all: "N⁴" on
                    // benzene-1,4-diamine, "N⁴′" on the primed ring of a ring assembly (P-14.3.5).
                    let digits: String = labels[k].chars().take_while(|c| c.is_ascii_digit()).collect();
                    let primes: String = labels[k].chars().skip(digits.len()).collect();
                    let nloc = match digits.parse::<u16>() {
                        _ if pair => if b == gem[0] { "N".to_string() } else { "N′".to_string() },
                        Ok(n) if amine_ns.len() > 1 && primes.chars().all(|c| c == '′') => {
                            format!("N{}{}", crate::elements::superscript_number(n), primes)
                        }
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
        let is_amide = |k: Fg| matches!(k, Fg::Amide | Fg::Thioamide | Fg::Amidine | Fg::Sulfonamide | Fg::Sulfinamide | Fg::Imidic);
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
                // A nitrogen of the group's own, such as a hydrazide's, is part of the suffix.
                if x != head && !g.atoms.contains(&x) {
                    let mut bl = set.clone();
                    bl.insert(nn);
                    bl.insert(g.c);
                    bl.extend(g.atoms.iter().copied());
                    prefixes.push((nloc.clone(), self.sub_name(nn, x, &bl)?));
                }
            }
        }
        // Groups on the imino nitrogen of an amidine, written "N′" (P-66.4.1.2.1.2); those on
        // its amino nitrogen are "N", written by the block above.
        let amidines: Vec<usize> = principal.iter().filter(|x| self.groups[x.1].kind == Fg::Amidine).map(|x| x.1).collect();
        // Several of them in one name carry no marks of the imino side's own, so none of those
        // nitrogens may hold a group ("ethanediimidamide", "ethanedihydrazonamide"); the amide
        // nitrogens are told apart by the block above.
        let outside = |gi: usize| {
            let g: &Group = &self.groups[gi];
            g.atoms
                .iter()
                .enumerate()
                .filter(|(k, _)| *k != 1)
                .any(|(_, &p)| m.adj[p].iter().any(|y| y.0 != g.c && !g.atoms.contains(&y.0)))
        };
        if amidines.len() > 1 && amidines.iter().any(|&gi| outside(gi)) {
            return None;
        }
        for &gi in &amidines {
            let g = &self.groups[gi];
            let (xn, nn) = (g.atoms[0], g.atoms[1]);
            let near = |p: usize| g.atoms.iter().skip(2).copied().find(|&a| m.adj[p].iter().any(|y| y.0 == a));
            let mut bl = set.clone();
            bl.extend(g.atoms.iter().copied());
            bl.insert(g.c);
            // The marks go to the nitrogens that can carry a group of their own, the amide or
            // hydrazide nitrogen first, then the imino side (P-66.4.2.2.1): in
            // "N′′-ethyl-N-methyl-N′-phenylbenzenecarboximidohydrazide" the methyl sits on the
            // nitrogen next to the carbon, the phenyl on the end of the hydrazide and the ethyl
            // on the imino nitrogen. A nitrogen doubly bonded to the carbon and carrying the
            // other one has no room for a group, so it takes no mark.
            let mut marks: Vec<(usize, &str)> = Vec::new();
            match (near(xn), near(nn)) {
                (None, None) => marks.push((xn, "N′")),
                (Some(z), None) => marks.push((z, "N′")),
                (None, Some(h)) => {
                    marks.push((h, "N′"));
                    marks.push((xn, "N′′"));
                }
                (Some(z), Some(h)) => {
                    marks.push((h, "N′"));
                    marks.push((z, "N′′"));
                }
            }
            for (at, mark) in marks {
                for &(x, _) in &m.adj[at] {
                    if x != g.c && !g.atoms.contains(&x) {
                        prefixes.push((mark.to_string(), self.sub_name(at, x, &bl)?));
                    }
                }
            }
        }
        // Groups on a hydrazide's nitrogens: "N′-[(E)-benzylidene]", "N-methyl".
        let hydrazides: Vec<usize> = principal.iter().filter(|x| self.groups[x.1].kind == Fg::Hydrazide).map(|x| x.1).collect();
        // Several of them are named together while none carries a group of its own
        // ("butanedihydrazide", "ethane-1,1,1-tricarbohydrazide"); with groups on the
        // nitrogens the marks would have to say which hydrazide they belong to.
        if hydrazides.len() > 1 && hydrazides.iter().any(|&gi| m.deg(self.groups[gi].atoms[1]) > 2 || m.deg(self.groups[gi].atoms[2]) > 1) {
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
        let chain_ium = self.ium == Some(CHAIN_IUM) && sys.is_none();
        let ium: Vec<usize> = (0..atoms.len()).filter(|&k| ring_cation(m, atoms[k]) || (chain_ium && chain_cation(m, atoms[k]))).collect();
        // The anions of such a chain, which the same name carries after the cation and which
        // take the lower locants (P-74.1.1).
        let ide: Vec<usize> = (0..atoms.len()).filter(|&k| (chain_ium && chain_anion(m, atoms[k])) || ring_ide(m, atoms[k])).collect();
        if chain_ium && (0..m.el.len()).filter(|&i| chain_anion(m, i)).any(|i| !atoms.contains(&i)) {
            return None;
        }
        // A ring anion of a zwitterion belongs to the parent, as its cation does.
        if !ium.is_empty() && (0..m.el.len()).filter(|&i| ring_ide(m, i)).any(|i| !atoms.contains(&i)) {
            return None;
        }
        // The sites a "-ylium" name will be built on (the namer is inside such a name).
        let ylium: Vec<usize> = YLIUM_SITES.with(|y| {
            let y = y.borrow();
            (0..atoms.len()).filter(|&k| y.contains(&atoms[k])).collect()
        });
        // A ring cation named in the parent only when it is the cation the name is built on, and
        // a chain cation only when the name is built on the chain.
        if !ium.is_empty() && !chain_ium && (self.ium != sys || sys.is_none()) {
            return None;
        }
        // Every cation of such a name must be on the parent itself.
        if chain_ium && (0..m.el.len()).filter(|&i| chain_cation(m, i)).any(|i| !atoms.contains(&i)) {
            return None;
        }
        // So must an atom that has taken a hydride ion: only the parent's own name carries the
        // "uide" suffix, and a prefix would lose the charge altogether.
        if (0..m.el.len()).filter(|&i| ring_uide(m, i)).any(|i| !atoms.contains(&i)) {
            return None;
        }
        // The λ atoms of this numbering, for the choice between numberings.
        let mut lam: Vec<u32> = (0..atoms.len())
            .filter(|&k| m.needs_lambda(atoms[k]))
            .map(|k| locant_key(&labels[k]) * 16 + (9 - m.bonding(atoms[k]).clamp(0, 9)) as u32)
            .collect();
        lam.sort();
        Some(Numbered { atoms, labels, sys, principal, doubles, compound, triples, prefixes, indicated, added, hydro, ium, ide, lam, ylium })
    }

    /// Ureas and thioureas as the parent (P-66.1.6.1): "phenylurea", "N,N′-dimethylurea",
    /// "N-(4-chlorophenyl)-N′-methylthiourea", when they are the main group: a urea is an amide
    /// of carbonic acid, after carboxamides; a thiourea after thioamides.
    fn urea_name(&self) -> Option<String> {
        let m = self.m;
        // (A nitrogen may carry an ylidene group: "N-(propan-2-ylidene)urea".)
        let plain_n = |n: usize| m.el[n] == 7 && m.chg[n] == 0 && m.sys_of[n].is_none() && m.adj[n].iter().all(|y| (y.1 == 1 || (y.1 == 2 && m.is_c(y.0) && m.adj[y.0].iter().all(|z| z.0 == n || m.is_c(z.0)))) && (m.is_c(y.0) || (m.el[y.0] == 16 && m.deg(y.0) == 4) || (m.el[y.0] == 8 && m.sys_of[y.0].is_none() && m.adj[y.0].iter().all(|z| z.0 == n || m.is_c(z.0)))));
        let single_n = |n: usize| m.el[n] == 7 && m.chg[n] == 0 && m.sys_of[n].is_none() && m.adj[n].iter().all(|y| y.1 == 1 && (m.is_c(y.0) || (m.el[y.0] == 16 && m.deg(y.0) == 4) || (m.el[y.0] == 8 && m.sys_of[y.0].is_none() && m.adj[y.0].iter().all(|z| z.0 == n || m.is_c(z.0)))));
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
            return self.guanidine_name(&single_n);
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
        // A sulfonamide is senior to the amide of carbonic acid: "N-carbamoylbenzenesulfonamide"
        // (P-66.1.6.1.1.3).
        if !thio && ns.iter().any(|&n| m.adj[n].iter().any(|y| m.el[y.0] == 16 && m.deg(y.0) == 4 && m.adj[y.0].iter().filter(|z| z.1 == 2 && m.el[z.0] == 8).count() == 2 && m.adj[y.0].iter().any(|z| m.is_c(z.0)))) {
            return None;
        }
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
            // One simple group needs no locant ("methylurea"); a compound one is written with
            // it ("N-(butan-2-yl)selenourea", "N-(propan-2-ylidene)urea").
            let g = paren_if_complex(&prefixes[0].1);
            // (and so is an acyl-like one, "N-carbamimidoylurea", P-66.4.1.2.1.3)
            return Some(if g.starts_with(['(', '[', '{']) || g.ends_with("oyl") { format!("N-{g}{word}") } else { format!("{g}{word}") });
        }
        Some(format!("{}{}", assemble_list(&prefixes, false), word))
    }

    /// Cyanamide and its N-substituted forms, the amide of cyanic acid (P-66.1.6.2):
    /// "cyanamide", "diethylcyanamide", "(propan-2-yl)cyanamide". With an acyl group on the
    /// nitrogen, or a group as senior as an amide elsewhere, the cyano group is a prefix.
    fn cyanamide_name(&self) -> Option<String> {
        let m = self.m;
        let sites: Vec<(usize, usize, usize)> = (0..m.el.len())
            .filter_map(|n| {
                if m.el[n] != 7 || m.chg[n] != 0 || m.sys_of[n].is_some() || m.adj[n].iter().any(|y| y.1 != 1) {
                    return None;
                }
                let c = m.adj[n].iter().map(|y| y.0).find(|&c| m.is_c(c) && m.deg(c) == 2 && m.adj[c].iter().any(|z| z.1 == 3 && m.el[z.0] == 7 && m.deg(z.0) == 1 && m.chg[z.0] == 0))?;
                let tip = m.adj[c].iter().find(|z| z.1 == 3)?.0;
                Some((n, c, tip))
            })
            .collect();
        let [(n, c, tip)] = sites[..] else { return None };
        let rest: Vec<usize> = m.adj[n].iter().map(|y| y.0).filter(|&y| y != c).collect();
        if rest.iter().any(|&y| !m.is_c(y) || m.adj[y].iter().any(|z| z.1 > 1 && !m.is_c(z.0))) {
            return None;
        }
        if self.groups.iter().any(|g| g.c != c && g.kind >= Fg::Nitrile) || self.ium.is_some() {
            return None;
        }
        let blocked: HashSet<usize> = [n, c, tip].into_iter().collect();
        let mut prefixes = Vec::new();
        for &y in &rest {
            prefixes.push((String::new(), self.sub_name(n, y, &blocked)?));
        }
        prefixes.sort_by(|a, b| alpha_cmp(&a.1, &b.1));
        match &prefixes[..] {
            [] => Some("cyanamide".into()),
            [one] => Some(format!("{}cyanamide", paren_if_complex(&one.1))),
            _ => Some(format!("{}cyanamide", assemble_list(&prefixes, true))),
        }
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
            Fg::SulfinicAcid => m.chg[g.atoms[2]] < 0,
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
        // A position the template holds saturated — a saturated spiro component, the bridge of a
        // bridged fused system — has to be saturated in the drawing too. Where it is not, this
        // way of laying the template over the drawing is the wrong one: a bicyclo[2.2.2] part
        // lets the bridge and a path of the ring change places (P-25.4.1.1).
        if crate::bridgefuse::is_bridged(t.name) && fixed.iter().any(|&k| m.ring_unsaturated(atoms[k])) {
            return None;
        }
        let tdeg = |k: usize| t.bonds.iter().filter(|b| b.0 as usize == k || b.1 as usize == k).count();
        // A skeletal atom whose bonding number is not the standard one for its element can carry
        // a ring double bond where the standard number allows none: a λ⁴ sulfur can, so
        // "1λ⁴-thiophene" has one position left saturated where thiophene has none, and
        // "1λ⁶-thiopyran" has a double bond at every position (P-22.2.7.1). The bonds that leave
        // the ring stand for the hydrogens of the parent hydride, so the capacity is the bonding
        // number less the ring bonds.
        let lam_double = |k: usize| {
            let a = atoms[k];
            // A ring cation's own double bond is counted with the cations below, not here.
            m.chg[a] == 0 && !crate::spirofused::needs_double(t.atoms[k].0, tdeg(k)) && m.needs_lambda(a) && m.bonding(a) > tdeg(k) as i32
        };
        let lam: Vec<usize> = (0..atoms.len()).filter(|&k| lam_double(k)).collect();
        let parent_exists = |t: &Template, ind: &[usize]| parent_exists(t, &ind.iter().chain(fixed.iter()).copied().collect::<Vec<_>>(), &lam);
        let mut r: Vec<usize> = (0..atoms.len())
            .filter(|&k| {
                let el = t.atoms[k].0;
                let can = crate::spirofused::needs_double(el, tdeg(k)) || lam.contains(&k);
                can && !fixed.contains(&k) && !m.ring_unsaturated(atoms[k]) && !ketones.contains(&k)
            })
            .collect();
        r.sort_by_key(|&k| locant_key(t.atoms[k].1));
        // A fusion N⁺ with a ring double bond takes the place of the indicated hydrogen:
        // "4H-quinolizine", but "quinolizin-5-ium".
        let fusion_cations = (0..atoms.len()).filter(|&k| ((t.atoms[k].0 == 7 && tdeg(k) == 3) || (matches!(t.atoms[k].0, 8 | 16 | 34) && tdeg(k) == 2)) && m.chg[atoms[k]] == 1 && m.ring_unsaturated(atoms[k])).count();
        // It changes how many ring atoms need a double bond by one: "quinolizin-5-ium" needs
        // none, "1H-imidazo[1,2-a]pyridin-4-ium" one more than the neutral parent.
        // A λ atom of this drawing is not in the template's own count, which knows the elements
        // only: the count is taken again with the λ atoms among those that want a double bond.
        let base = if lam.is_empty() {
            t.indicated
        } else {
            let want: Vec<usize> = (0..atoms.len()).filter(|&k| !fixed.contains(&k) && (crate::spirofused::needs_double(t.atoms[k].0, tdeg(k)) || lam.contains(&k))).collect();
            let bonds: Vec<(usize, usize)> = t.bonds.iter().map(|&(a, b)| (a as usize, b as usize)).collect();
            crate::spirofused::indicated_for(&want, &bonds)?
        };
        let ti = base.abs_diff(fusion_cations);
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
                // Or an oxygen that goes on to another chalcogen: "{[(methylsulfanyl)oxy]selanyl}".
                [x] if matches!(el, 16 | 34 | 52)
                    && m.el[*x] == 8
                    && m.chg[*x] == 0
                    && m.sys_of[*x].is_none()
                    && m.deg(*x) == 2
                    && m.adj[*x].iter().all(|y| y.0 == cur || m.is_c(y.0) || (matches!(m.el[y.0], 16 | 34 | 52) && m.chg[y.0] == 0 && m.sys_of[y.0].is_none() && m.deg(y.0) <= 2 && m.adj[y.0].iter().all(|z| z.1 == 1))) =>
                {
                    break Some(*x)
                }
                _ => return None,
            }
        };
        let chain = format!("{}{}", *MULT.get(k)?, word);
        match end {
            None => Some(chain),
            Some(x) => Some(format!("{}{}", paren_if_complex(&self.sub_name(cur, x, &bl)?), chain)),
        }
    }

    /// An acid group of an oxoacid cited as a prefix (P-67.1.4.4): the acid's own name with
    /// "-oyl" in place of "-ic acid" ("phosphorodichloridoyl", "phosphoramidochloridoyl",
    /// "phosphorodichloridothioyl"). The acid is named by cutting the group out of the molecule
    /// and putting an OH where the parent was.
    fn oxoacyl_prefix(&self, a: usize, b: usize) -> Option<String> {
        let m = self.m;
        let keep = side(m, a, b, &HashSet::new());
        // One centre of its own, and a halide or amide on it: those are the groups the book
        // names this way, the others keeping their "phosphoryl" and "phosphono" prefixes.
        if keep.iter().filter(|&&i| m.el[i] == m.el[b]).count() != 1 {
            return None;
        }
        let amide = |x: usize| m.el[x] == 7 && m.chg[x] == 0 && m.sys_of[x].is_none() && m.adj[x].iter().all(|y| y.0 == b || (y.1 == 1 && m.is_c(y.0)));
        if !m.adj[b].iter().any(|&(x, k)| k == 1 && (matches!(m.el[x], 9 | 17 | 35 | 53) || amide(x))) {
            return None;
        }
        let sel = crate::doc::Selection { atoms: keep.iter().copied().collect(), ..Default::default() };
        let mut g = self.doc.extract(&sel);
        let centre = keep.iter().filter(|&&i| i < b).count();
        let pos = g.atoms.get(centre)?.pos + egui::vec2(crate::doc::BOND_LEN, 0.0);
        let o = g.add_atom(pos, 8);
        g.add_bond(centre, o, 1, Default::default())?;
        let acid = structure_to_name(&g).or_else(|| inorganic_oxoacid_name(&g))?;
        let base = acid.strip_suffix("ic acid")?;
        if !OXOACID_STEMS.iter().filter(|st| st.0 == m.el[b]).any(|st| st.1.iter().any(|w| !w.is_empty() && base.starts_with(w))) {
            return None;
        }
        Some(if base.ends_with('o') { format!("{}yl", base) } else { format!("{}oyl", base) })
    }

    /// The λ mark of an atom whose bonding number is not the standard one for its element
    /// (P-14.1.3): "λ⁵" for a phosphorus with five bonds, "λ⁴" for a sulfur with four. The
    /// hydrogens the drawing states count towards it.
    fn lambda_of(&self, b: usize) -> Option<String> {
        let std = match self.m.el[b] {
            5 | 7 | 15 | 33 | 51 | 83 => 3,
            8 | 16 | 34 | 52 => 2,
            9 | 17 | 35 | 53 => 1,
            14 | 32 | 50 | 82 => 4,
            _ => return None,
        };
        if self.m.chg[b] != 0 || self.m.iso[b] != 0 {
            return None;
        }
        let n: i32 = self.m.adj[b].iter().map(|x| x.1 as i32).sum::<i32>() + self.m.h[b];
        // Antimony, bismuth, tin and lead are drawn without their hydrogens being counted:
        // fewer bonds than the standard number is the hydride with hydrogens, not a λ atom
        // ("(4-stibanylphenyl)arsane").
        if n < std && crate::elements::valences(self.m.el[b]).is_empty() {
            return None;
        }
        (n != std && (1..=8).contains(&n)).then(|| format!("λ{}", "⁰¹²³⁴⁵⁶⁷⁸⁹".chars().nth(n as usize).unwrap_or('?')))
    }

    /// A group's name with the λ mark of its own atom before the hydride stem:
    /// "(λ⁵-phosphanyl)", "(tetraphenyl-λ⁵-phosphanyl)", "(λ⁶-sulfanyl)" (P-14.1.3, P-29).
    fn sub_name(&self, a: usize, b: usize, blocked: &HashSet<usize>) -> Option<String> {
        let mut bl: Vec<usize> = blocked.iter().copied().collect();
        bl.sort_unstable();
        let key = (a, b, bl, format!("{:?}", (self.principal, self.main_ester, self.ester_set, self.all_esters, self.ium)));
        if let Some(hit) = self.subs.borrow().get(&key) {
            return hit.clone();
        }
        let got = self.sub_name_uncached(a, b, blocked);
        let mut m = self.subs.borrow_mut();
        if m.len() > 50_000 {
            m.clear();
        }
        m.insert(key, got.clone());
        got
    }

    fn sub_name_uncached(&self, a: usize, b: usize, blocked: &HashSet<usize>) -> Option<String> {
        let name = self.sub_name_plain(a, b, blocked)?;
        if name.contains('λ') {
            return Some(name);
        }
        let stem = match self.m.el[b] {
            15 => "phosphanyl",
            33 => "arsanyl",
            51 => "stibanyl",
            83 => "bismuthanyl",
            16 => "sulfanyl",
            34 => "selanyl",
            52 => "tellanyl",
            53 => "iodanyl",
            35 => "bromanyl",
            17 => "chloranyl",
            5 => "boranyl",
            _ => return Some(name),
        };
        let bare = strip_paren(&name);
        let Some(head) = bare.strip_suffix(stem) else { return Some(name) };
        let Some(lam) = self.lambda_of(b) else { return Some(name) };
        let head = head.strip_suffix('-').unwrap_or(head);
        let sep = if head.is_empty() { "" } else { "-" };
        Some(format!("({}{}{}-{})", head, sep, lam, stem))
    }

    fn sub_name_plain(&self, a: usize, b: usize, blocked: &HashSet<usize>) -> Option<String> {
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
        // An onium centre of any element as a prefix, which a zwitterion needs:
        // "trimethylphosphaniumyl", "dimethylsulfaniumyl", "dimethyloxidaniumyl" (P-74.2.1.1).
        // Only where the structure carries an anion as well, which is what makes the cation a
        // prefix: elsewhere the onium centre has a name of its own.
        if ob == 1 && onium_prefix_atom(m, b) && m.el[b] != 7 && (m.chg.iter().any(|&c| c < 0) || ANION_PARENT.with(|a| a.get())) {
            let mut names = Vec::new();
            for &x in &others {
                names.push(self.sub_name(b, x, &bl)?);
            }
            return Some(format!("({}{}yl)", mononuclear(&names), onium_word(m.el[b])));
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
                        // Also a substituted group: "[(triphenylmethyl)peroxy]".
                        let r = if inner.contains(|c: char| c.is_ascii_digit() || c == '(') || is_complex(inner) || is_compound_prefix(inner) || inner.matches("yl").count() > 1 { format!("({})", inner) } else { inner.to_string() };
                        return Some(format!("({}peroxy)", r));
                    }
                }
                // "aminooxy", "[(4-methylbenzene-1-sulfonyl)oxy]", "[(diethoxyphosphoryl)oxy]".
                // Also P(III): "[(diphenylphosphanyl)oxy]".
                let acid_like = |x: usize| (m.el[x] == 16 && m.adj[x].iter().any(|y| y.1 == 2 && m.el[y.0] == 8)) || (m.el[x] == 15 && m.adj[x].iter().any(|y| y.1 == 2 && matches!(m.el[y.0], 8 | 16))) || (m.el[x] == 15 && m.deg(x) == 3 && m.adj[x].iter().all(|y| y.1 == 1 && (m.is_c(y.0) || y.0 == b || matches!(m.el[y.0], 7 | 8 | 9 | 17 | 35))));
                // (P(III) with alkoxy, amino or halogen groups too: phosphoramidites,
                // "{[(2-cyanoethoxy)di(propan-2-yl)aminophosphanyl]oxy}".)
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
                // Also O–Se–R and O–Te–R: "[(methylselanyl)oxy]".
                if others.len() == 1 && matches!(m.el[x], 16 | 34 | 52) && m.chg[x] == 0 && m.sys_of[x].is_none() && m.deg(x) <= 2 && m.adj[x].iter().all(|y| y.1 == 1) {
                    let r = self.sub_name(b, x, &bl)?;
                    // "(…)sulfanyl" starts with a bracket but isn't enclosed by it:
                    // "{[(1,1,2,2-tetrafluoroethyl)sulfanyl]oxy}".
                    let r = if strip_paren(&r) != r { r } else { format!("({})", r) };
                    return Some(format!("({}oxy)", r));
                }
                // Also a ring P, Si, B…: "[(2-oxo-1,3,2-dioxaphosphinan-2-yl)oxy]".
                if others.len() == 1 && !m.is_c(x) && m.sys_of[x].is_some() && m.chg[x] == 0 && !matches!(m.el[x], 7 | 8 | 16) {
                    let r = self.sub_name(b, x, &bl)?;
                    return Some(format!("{}oxy", paren_if_complex(&r)));
                }
                // A halogen on the oxygen: "(fluorooxy)benzene", "(chlorooxy)" (P-68.3.1.1).
                if others.len() == 1 && m.deg(x) == 1 && m.chg[x] == 0 && matches!(m.el[x], 9 | 17 | 35 | 53) {
                    let w = match m.el[x] {
                        9 => "fluoro",
                        17 => "chloro",
                        35 => "bromo",
                        _ => "iodo",
                    };
                    return Some(format!("({}oxy)", w));
                }
                if !m.is_c(x) || others.len() > 1 {
                    return None;
                }
                let r = self.sub_name(b, x, &bl)?;
                // O-C(=O)R: acyloxy ("acetyloxy"); the same with a chalcogen in place of the
                // oxygen ("(methanethioyl)oxy", "{[(sulfanylcarbonyl)oxy]carbonothioyl}oxy").
                let acyl_chalc = m.adj[x].iter().any(|y| y.1 == 2 && matches!(m.el[y.0], 16 | 34 | 52) && m.deg(y.0) == 1) && m.is_c(x);
                if (m.double_o(x).is_some() || acyl_chalc) && m.sys_of[x].is_none() {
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
                                    subs.push((String::new(), self.sub_name(*x, y, &bl2)?));
                                }
                            }
                            // The near nitrogen is doubly bonded, so a group can only sit on the
                            // far one and needs no locant of its own ("(phenylhydrazinylidene)",
                            // "(dimethylhydrazinylidene)", P-68.3.1.2.2).
                            let names: Vec<String> = subs.iter().map(|s| s.1.clone()).collect();
                            if names.len() > 1 {
                                subs = names.iter().map(|x| ("2".to_string(), x.clone())).collect();
                            }
                            Some(ez(match &names[..] {
                                [] => "hydrazinylidene".into(),
                                [_] => format!("({}hydrazinylidene)", mononuclear(&names)),
                                _ => format!("({}hydrazinylidene)", assemble_list(&subs, false)),
                            }))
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
                // Also N=S(=O)R₂ (a sulfoximine N): "{[dimethyl(oxo)-λ⁶-sulfanylidene]amino}".
                if ob == 1 && others.len() == 1 && m.order(b, others[0]) == 2 && (m.is_c(others[0]) || m.el[others[0]] == 15 || (m.el[others[0]] == 16 && m.sys_of[others[0]].is_none())) {
                    let r = self.sub_name(b, others[0], &bl)?;
                    return Some(format!("({}amino)", paren_if_complex(&r)));
                }
                // Carbon groups, and sulfonyl groups ("(methanesulfonyl)amino",
                // "[(4-methylbenzene-1-sulfonyl)amino]").
                // Their =O may be =NH or =N–NH₂: "(ethanesulfonodiimidamido)",
                // "(benzenesulfinohydrazonamido)" (P-66.4.1.3.5, P-66.4.2.3.5).
                let sulfonyl = |x: usize| {
                    let oxo = m.adj[x].iter().filter(|y| y.1 == 2 && (m.el[y.0] == 8 || (m.el[y.0] == 7 && m.chg[y.0] == 0 && m.sys_of[y.0].is_none() && (m.deg(y.0) == 1 || amino_tail(m, y.0, x))))).count();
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
                // An acyl group alone on the nitrogen: "acetamido", "benzamido",
                // "cyclohexanecarboxamido" (P-66.1.1.4.2.1).
                // Only on a carbon: an "-amido" word names the nitrogen's own place, so nothing
                // else may hang from it ("[(formylamino)oxy]", not "formamidooxy").
                if names.len() == 1 && m.is_c(a) {
                    if let Some(w) = acylamino_word(strip_paren(&names[0])) {
                        // The book encloses the prefixes built on a parent hydride
                        // ("2-(methanesulfonamido)benzoic acid") and leaves the plain ones bare
                        // ("4-formamidobenzoic acid", "7,14,21,28-tetraacetamido…").
                        let compound_word = ["carboxamido", "sulfonamido", "sulfinamido", "hydrazonamido"].iter().any(|e| w.ends_with(e)) || w.contains("sulfon") || w.contains("sulfin");
                        return Some(if compound_word { format!("({})", w) } else { paren_if_complex(&w) });
                    }
                }
                // An acyl group and a hydrocarbon group: "(N-methylpropanamido)" (P-66.1.1.4.3).
                if names.len() == 2 && m.is_c(a) && m.double_o(a).is_none() && others.iter().all(|&x| m.is_c(x)) {
                    let acyl: Vec<usize> = (0..2).filter(|&k| m.double_o(others[k]).is_some()).collect();
                    if let [k] = acyl[..] {
                        // A plain acyl group of a carbon acid and a simple hydrocarbon group;
                        // anything more is written out as two groups on the nitrogen.
                        let other = paren_if_complex(strip_paren(&names[1 - k]));
                        let simple = !strip_paren(&other).contains(['(', '[', '{']) && m.adj[others[1 - k]].iter().all(|y| y.0 == b || (m.is_c(y.0) && y.1 == 1) || m.sys_of[others[1 - k]].is_some());
                        let plain_acyl = m.adj[others[k]].iter().all(|y| y.0 == b || m.is_c(y.0) || (m.el[y.0] == 8 && y.1 == 2));
                        if let Some(w) = acylamino_word(strip_paren(&names[k])).filter(|w| simple && plain_acyl && w.chars().all(|c| c.is_ascii_lowercase()) && !w.ends_with("carboxamido")) {
                            return Some(format!("(N-{other}{w})"));
                        }
                    }
                }
                // H₂N–C(=NH)–NH–: "carbamimidamido" (P-66.4.1.2.1.3).
                if names.len() == 1 && names[0] == "carbamimidoyl" {
                    return Some("carbamimidamido".into());
                }
                // C₆H₅–NH– is "anilino", and so with groups on its ring: "3-anilinobenzoic acid",
                // "(4-chloroanilino)" (P-62.2.1.1.1).
                if let [one] = &names[..] {
                    let r = strip_paren(one);
                    if r == "phenyl" {
                        return Some("anilino".into());
                    }
                    if let Some(head) = r.strip_suffix("phenyl").filter(|h| h.ends_with(|c: char| c.is_ascii_lowercase() || c == ')') && h.starts_with(|c: char| c.is_ascii_digit())) {
                        return Some(format!("({}anilino)", head));
                    }
                }
                // With one hydrocarbon group on the nitrogen: "(N-methylanilino)".
                if let [x, y] = &names[..] {
                    let other = if x == "phenyl" { y } else { x };
                    if (x == "phenyl") != (y == "phenyl") && hydrocarbyl_word(other) {
                        return Some(format!("(N-{}anilino)", other));
                    }
                }
                return Some(group_on(&names, "amino"));
            }
            16 => {
                // =S: "sulfanylidene" (P-66.? "thioxo" in older names).
                if ob == 2 && others.is_empty() && m.chg[b] == 0 {
                    return Some("sulfanylidene".into());
                }
                // A sulfoxonium ylide =S(=O)R₂: "[dimethyl(oxo)-λ⁶-sulfanylidene]".
                // Also on N (a sulfoximine or sulfonimidamide N): "{[dimethyl(oxo)-λ⁶-sulfanylidene]amino}",
                // "{[amino(tert-butyl)oxo-λ⁶-sulfanylidene]amino}".
                if m.chg[b] == 0 && ob == 2 && (m.is_c(a) || (m.el[a] == 7 && m.sys_of[a].is_none())) && m.deg(b) == 4 {
                    let oth: Vec<(usize, u8)> = m.adj[b].iter().copied().filter(|x| x.0 != a).collect();
                    let oxo = oth.iter().filter(|x| m.el[x.0] == 8 && x.1 == 2 && m.deg(x.0) == 1).count();
                    // Also amino groups on S: "[anilino(4-methylphenyl)oxo-λ⁶-sulfanylidene]".
                    let nh2 = |x: usize| m.el[x] == 7 && m.chg[x] == 0 && m.el[a] == 7 && m.sys_of[x].is_none() && m.adj[x].iter().all(|z| z.1 == 1 && (z.0 == b || m.is_c(z.0)));
                    let cs: Vec<usize> = oth.iter().filter(|x| x.1 == 1 && (m.is_c(x.0) || nh2(x.0))).map(|x| x.0).collect();
                    if oxo == 1 && cs.len() == 2 {
                        let mut names = vec!["oxo".to_string()];
                        for &c in &cs {
                            names.push(self.sub_name(b, c, &bl)?);
                        }
                        return Some(format!("({}-λ⁶-sulfanylidene)", mononuclear(&names)));
                    }
                }
                // A sulfilimine N=SR₂ on N: "N-[methyl(phenyl)-λ⁴-sulfanylidene]acetamide".
                if m.chg[b] == 0 && ob == 2 && m.el[a] == 7 && m.sys_of[a].is_none() && m.deg(b) == 3 && others.len() == 2 && others.iter().all(|&x| m.is_c(x) && m.order(b, x) == 1) {
                    let mut names = Vec::new();
                    for &c in &others {
                        names.push(self.sub_name(b, c, &bl)?);
                    }
                    return Some(format!("({}-λ⁴-sulfanylidene)", mononuclear(&names)));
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
                    // H₂N–S(=NH)–: "(S-aminosulfinimidoyl)" (P-66.4.1.3.4).
                    if let ([n], Some(_)) = (&imino[..], oth.iter().find(|x| x.1 == 1 && m.el[x.0] == 7 && m.deg(x.0) == 1 && m.chg[x.0] == 0)) {
                        if m.deg(*n) == 1 {
                            return Some("(S-aminosulfinimidoyl)".into());
                        }
                    }
                    if let ([n], Some(&(c, 1))) = (&imino[..], oth.iter().find(|x| m.is_c(x.0))) {
                        let r = self.sub_name(b, c, &bl)?;
                        // =N–NH₂: "(benzenesulfinohydrazonoyl)" (P-66.4.2.3.5).
                        if amino_tail(m, *n, b) {
                            return Some(acyl_prefix(&r, "sulfinohydrazonoyl"));
                        }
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
                    // H₂N–S(=O)(=NH)–: "(S-aminosulfonimidoyl)".
                    if let (1, [n], Some(_)) = (oxo, &imino[..], oth.iter().find(|x| x.1 == 1 && m.el[x.0] == 7 && m.deg(x.0) == 1 && m.chg[x.0] == 0)) {
                        if m.deg(*n) == 1 {
                            return Some("(S-aminosulfonimidoyl)".into());
                        }
                    }
                    // R–S(=NH)₂–, and the forms with =N–NH₂: "(ethanesulfonodiimidoyl)",
                    // "(ethanesulfonohydrazonoyl)" (P-66.4.1.3.5, P-66.4.2.3.5).
                    if let Some(&(c, 1)) = oth.iter().find(|x| x.1 == 1 && m.is_c(x.0)) {
                        let word = match (oxo, &imino[..]) {
                            (0, [p, q]) if m.deg(*p) == 1 && m.deg(*q) == 1 => Some("sulfonodiimidoyl"),
                            (0, [p, q]) if amino_tail(m, *p, b) && amino_tail(m, *q, b) => Some("sulfonodihydrazonoyl"),
                            (1, [p]) if amino_tail(m, *p, b) => Some("sulfonohydrazonoyl"),
                            _ => None,
                        };
                        if let Some(word) = word {
                            let r = self.sub_name(b, c, &bl)?;
                            return Some(acyl_prefix(&r, word));
                        }
                    }
                    // Sulfonimidoyl halides: "(fluorosulfonimidoyl)", "[N-(2,2-dimethylpropanoyl)fluorosulfonimidoyl]".
                    if let (1, [n], Some(h)) = (oxo, &imino[..], oth.iter().find(|x| x.1 == 1 && matches!(m.el[x.0], 9 | 17) && m.deg(x.0) == 1).map(|x| if m.el[x.0] == 9 { "fluoro" } else { "chloro" })) {
                        let Some(&(x, 1)) = m.adj[*n].iter().find(|y| y.0 != b) else { return Some(format!("({}sulfonimidoyl)", h)) };
                        let mut bl2 = bl.clone();
                        bl2.insert(*n);
                        let g = self.sub_name(*n, x, &bl2)?;
                        let g = if is_complex(strip_paren(&g)) || g.contains('(') { format!("({})", strip_paren(&g)) } else { g };
                        return Some(format!("(N-{}{}sulfonimidoyl)", g, h));
                    }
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
                        let acyl = strip_paren(&acyl);
                        let dash = if acyl.starts_with(|c: char| c.is_ascii_digit()) { "-" } else { "" };
                        return Some(format!("(N-{}{}{})", g, dash, acyl));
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
                // SF₄ with one more group: "[tetrafluoro(phenylethynyl)-λ⁶-sulfanyl]".
                if oth.len() == 5 && oth.iter().all(|y| y.1 == 1) && oth.iter().filter(|y| m.el[y.0] == 9).count() == 4 {
                    let c = oth.iter().map(|y| y.0).find(|&y| m.el[y] != 9)?;
                    if !m.is_c(c) {
                        return None;
                    }
                    let mut names = vec!["fluoro".to_string(); 4];
                    names.push(self.sub_name(b, c, &bl)?);
                    return Some(format!("({}-λ⁶-sulfanyl)", mononuclear(&names)));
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
                // The oxygen may go on to another chalcogen: "[(methylperoxy)sulfanyl]" (P-68.4.2).
                let alkoxy = |x: usize| m.el[x] == 8 && m.chg[x] == 0 && m.sys_of[x].is_none() && m.deg(x) == 2 && m.adj[x].iter().all(|y| y.0 == b || m.is_c(y.0) || (y.1 == 1 && chalcogen(m.el[y.0]) && m.chg[y.0] == 0 && m.sys_of[y.0].is_none() && m.deg(y.0) == 2 && m.adj[y.0].iter().all(|z| z.1 == 1)));
                // And S–Si: "{[tris(trimethylsilyl)silyl]sulfanyl}", "[(trimethylsilyl)sulfanyl]".
                let silyl = |x: usize| matches!(m.el[x], 14 | 32 | 50) && m.chg[x] == 0 && m.sys_of[x].is_none() && m.order(b, x) == 1;
                if dbl_os == 0 && singles.len() == 1 && (m.is_c(singles[0]) || p_acid(singles[0]) || ring_n(singles[0]) || alkoxy(singles[0]) || silyl(singles[0])) {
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
                // A phosphonium ion as a prefix (a betaine): "2-(triphenylphosphaniumyl)benzoate".
                if ob == 1 && m.chg[b] == 1 && m.deg(b) == 4 && m.sys_of[b].is_none() && m.adj[b].iter().all(|&(x, k)| k == 1 && m.is_c(x)) {
                    let mut names = Vec::new();
                    for &x in &others {
                        names.push(self.sub_name(b, x, &bl)?);
                    }
                    return Some(format!("({}phosphaniumyl)", mononuclear(&names)));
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
                // An acid group with a halide or amide on it: the acid's own name as a prefix.
                if (oxo || thio) && m.chg[b] == 0 {
                    if let Some(w) = self.oxoacyl_prefix(a, b) {
                        return Some(w);
                    }
                }
                // P(=O)(OH)₂: "phosphono" (P-67.1.4.1.1); P(=O)(O⁻)₂: "phosphonato" (P-72.6).
                if oxo && names.len() == 2 && names.iter().all(|n| n == "hydroxy") {
                    return Some("phosphono".into());
                }
                if oxo && names.len() == 2 && names.iter().all(|n| n == "oxido") {
                    return Some("phosphonato".into());
                }
                // With H left on P(=O): "phosphinoyl" H₂P(=O)–, "methylphosphinoyl" (P-68.3.2.3);
                // "phosphoryl" is P(=O) with no H.
                // Carbon groups alone stand on the phosphinic form: "dimethylphosphinoyl",
                // "(dimethylphosphinothioyl)" (P-68.3.2.3.2.2, P-71.3.1); a hydroxy or an alkoxy
                // group makes it "phosphoryl", "phosphorothioyl".
                let carbon_only = m.adj[b].iter().all(|&(x, k)| x == a || (k == 2 && matches!(m.el[x], 8 | 16)) || m.is_c(x));
                let word = if oxo && (names.len() < 2 || carbon_only) { "phosphinoyl" } else if oxo { "phosphoryl" } else if thio && carbon_only { "phosphinothioyl" } else if thio { "phosphorothioyl" } else { "phosphanyl" };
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
                    // "(methoxyselanyl)", "{[(methylsulfanyl)oxy]selanyl}" (P-68.4.2).
                    [x] if m.el[*x] == 8 && m.chg[*x] == 0 && m.deg(*x) == 2 && m.sys_of[*x].is_none() && m.adj[*x].iter().all(|y| y.1 == 1) => Some(format!("{}{}", paren_if_complex(&self.sub_name(b, *x, &bl)?), word)),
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
                // As(=O)(OH)₂, Sb(=O)(OH)₂ and B(OH)₂ as prefixes: "arsono", "stibono",
                // "borono" (P-67.1.4.1.1), not "[dihydroxy(oxo)arsanyl]".
                let oxo_on = m.adj[b].iter().filter(|x| m.el[x.0] == 8 && x.1 == 2 && m.deg(x.0) == 1).count();
                let ohs = names.iter().filter(|n| *n == "hydroxy").count();
                if ohs == 2 && names.len() == 2 + oxo_on && oxo_on == usize::from(m.el[b] != 5) {
                    if let Some(w) = match m.el[b] {
                        33 => Some("arsono"),
                        51 => Some("stibono"),
                        5 => Some("borono"),
                        _ => None,
                    } {
                        return Some(w.into());
                    }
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
        if let Some(g) = self.groups.iter().find(|g| g.c == b && !matches!(g.kind, Fg::Amine | Fg::Aminium | Fg::Imine)) {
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
                // R–C(=NH)–NH₂ and its hydrazone and hydrazide: "carbamimidoyl",
                // "carbamohydrazonoyl", "hydrazinecarboximidoyl", "hydrazinecarbohydrazonoyl"
                // (P-66.4.1.2.2, P-66.4.2). The marks run over the nitrogens as in the suffix.
                Fg::Amidine if carbons_besides == 0 => {
                    let (xn, nn) = (g.atoms[0], g.atoms[1]);
                    if [xn, nn].contains(&a) || blocked.contains(&nn) || blocked.contains(&xn) {
                        return self.alkyl_name(a, b, blocked);
                    }
                    let near = |p: usize| g.atoms.iter().skip(2).copied().find(|&q| m.adj[p].iter().any(|y| y.0 == q));
                    let (hz, hy) = (near(xn), near(nn));
                    let word = match (hy.is_some(), hz.is_some()) {
                        (false, false) => "carbamimidoyl",
                        (false, true) => "carbamohydrazonoyl",
                        (true, false) => "hydrazinecarboximidoyl",
                        (true, true) => "hydrazinecarbohydrazonoyl",
                    };
                    let mut marks: Vec<(usize, &str)> = vec![(nn, "N")];
                    match (hz, hy) {
                        (None, None) => marks.push((xn, "N′")),
                        (Some(z), None) => marks.push((z, "N′")),
                        (None, Some(h)) => {
                            marks.push((h, "N′"));
                            marks.push((xn, "N′′"));
                        }
                        (Some(z), Some(h)) => {
                            marks.push((h, "N′"));
                            marks.push((z, "N′′"));
                        }
                    }
                    bl.extend(g.atoms.iter().copied());
                    bl.insert(b);
                    let mut items: Vec<(String, String)> = Vec::new();
                    for (at, mark) in marks {
                        for &(x, _) in &m.adj[at] {
                            if x != b && !g.atoms.contains(&x) {
                                items.push((mark.to_string(), self.sub_name(at, x, &bl)?));
                            }
                        }
                    }
                    let text = format!("{}{}", marks_text(&items), word);
                    // A prefix built on a parent hydride is enclosed; the plain ones are not.
                    let plain = items.is_empty() && !word.starts_with("hydrazine");
                    return Some(if plain { text } else { format!("({})", text) });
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
            let r = if r.starts_with('(') && !ez.is_empty() { r } else if ez.is_empty() { paren_if_complex(strip_paren(&r)) } else { paren_if_complex(&r) };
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
                    [] if ez.is_empty() => "(triaz-2-en-1-yl)".to_string(),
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
            let mut far: Vec<String> = Vec::new();
            for &x in &beyond {
                far.push(self.sub_name(n2, x, &bl)?);
            }
            // An ylidene group needs both of a nitrogen's free valences, so with nothing on the
            // near nitrogen it can only sit on the far one and needs no locant
            // ("(propan-2-ylidene)hydrazinyl", P-68.3.1.2.2).
            if subs.is_empty() && far.len() == 1 && far.iter().all(|f| strip_paren(f).ends_with("ylidene")) {
                return Some(format!("({}hydrazinyl)", mononuclear(&far)));
            }
            // An acyl group alone on the far nitrogen: the hydrazide's own prefix,
            // "acetohydrazido", "(hydrazinecarbohydrazido)", "(ethanimidohydrazido)"
            // (P-66.3.2.3, P-66.4.2.3.6). Only on a carbon that is no acyl carbon itself.
            if subs.is_empty() && far.len() == 1 && m.is_c(a) && m.adj[a].iter().all(|y| y.1 == 1 || m.is_c(y.0)) {
                if let Some(w) = acylhydrazido_word(strip_paren(&far[0])) {
                    let retained = ["acetohydrazido", "formohydrazido", "benzohydrazido"].contains(&w.as_str());
                    return Some(if retained { w } else { format!("({})", w) });
                }
            }
            for f in far {
                subs.push(("2".to_string(), f));
            }
            if subs.is_empty() {
                return Some("hydrazinyl".into());
            }
            // With the groups' locants the free valence has its own as well: "(2-carbamoylhydrazin-1-yl)"
            // (P-68.3.1.2.4, P-31.1.4.3.4).
            return Some(format!("({}hydrazin-1-yl)", assemble_list(&subs, false)));
        }
        let _ = a;
        None
    }

    /// Put a group's own stereodescriptors inside its parentheses: "((S)-1-hydroxyethyl)".
    fn with_stereo(&self, name: String, atoms: &[usize], labels: &[String], chain: bool) -> String {
        let st = self.stereo_prefix(atoms, labels, chain, Vec::new());
        if st.is_empty() {
            return name;
        }
        let st = bare_stereo(&st, &name);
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
        let acyl = m.adj[b].iter().any(|&(o, k)| k == 2 && m.el[o] == 8 && o != a);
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
        // The imidoyl groups, which stand to the imidic acids as the acyl groups do to the
        // carboxylic ones (P-66.4.1.2.2): on a nitrogen they are written that way, so that the
        // whole becomes an "-imidamido" prefix ("4-ethanimidamidobenzoic acid").
        if m.el[a] == 7 && ob == 1 && at == 1 && doubles.is_empty() && triples.is_empty() {
            fn bare(t: &str) -> &str {
                let t = t.trim_start_matches(['(', '[', '{']).trim_end_matches([')', ']', '}']);
                // The nitrogens of such a group change places too readily for one form to be
                // stated: "3-(ethanehydrazonamido)propanoic acid" (P-66.4.2.3.5).
                let t = ["E)-", "Z)-", "Ξ)-"].iter().find_map(|p| t.strip_prefix(p)).unwrap_or(t);
                strip_stereo(t).trim_start_matches(['(', '[', '{']).trim_end_matches([')', ']', '}'])
            }
            let imino = subs.iter().position(|s| s.0 == "1" && matches!(bare(&s.1), "imino" | "hydrazinylidene"));
            if let Some(i) = imino {
                let hz = bare(&subs[i].1) == "hydrazinylidene";
                let mut rest = subs.clone();
                rest.remove(i);
                let base = if hz { format!("{}anehydrazonoyl", STEMS[n]) } else { format!("{}animidoyl", STEMS[n]) };
                if rest.is_empty() {
                    return fin(base);
                }
                if n == 1 && rest.len() == 1 {
                    let r = strip_paren(&rest[0].1);
                    let tail = if hz { "carbohydrazonoyl" } else { "carboximidoyl" };
                    if r == "phenyl" {
                        return Some(format!("(benzene{})", tail));
                    }
                    if let Some(head) = r.strip_suffix("phenyl").filter(|h| !h.is_empty()) {
                        return Some(format!("({}benzene-1-{})", head, tail));
                    }
                    if r == "hydrazinyl" {
                        return Some(format!("(hydrazine{})", tail));
                    }
                    if let Some(head) = r.strip_suffix("-yl") {
                        if let Some((x, loc)) = head.rsplit_once('-') {
                            if x.ends_with(['n', 'l']) && loc.chars().next().is_some_and(|c| c.is_ascii_digit()) {
                                let e = if x.ends_with("furan") || x.ends_with("pyran") { "" } else { "e" };
                                return Some(format!("({}{}-{}-{})", x, e, loc, tail));
                            }
                        }
                    }
                }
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
                if let Some(head) = strip_paren(r).strip_suffix("hydrazin-1-yl").or_else(|| strip_paren(r).strip_suffix("hydrazinyl")) {
                    return Some(format!("({}hydrazine-1-carbonyl)", head));
                }
                if r == "amino" {
                    return Some("carbamoyl".into());
                }
                // On an N: "(methylcarbamoyl)", "(phenylcarbamoyl)", not "(methylaminocarbonyl)".
                if let Some(head) = amino_head(strip_paren(r)).filter(|h| !h.is_empty() && !h.ends_with('-')) {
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
            // H₂N–CO–CO–: "oxamoyl" (P-66.1.1.4.1.2).
            if n == 2 && rest.len() == 2 && rest.iter().any(|r| r.0 == "2" && r.1 == "amino") && rest.iter().any(|r| r.0 == "2" && r.1 == "oxo") {
                return fin("oxamoyl".to_string());
            }
            return fin(format!("({}{})", assemble_list(&rest, n == 1), base));
        }
        // The acyl groups of the chalcogen acids, the same shapes with "thioyl" in place of
        // "oyl" (P-65.1.5.1, P-66.6.3): "ethanethioyl", "(methaneselenoyl)",
        // "cyclohexanecarbothioyl", "(dimethylcarbamoselenoyl)".
        for (ylidene, oyl, carbo) in [("sulfanylidene", "thioyl", "carbothioyl"), ("selanylidene", "selenoyl", "carboselenoyl"), ("tellanylidene", "telluroyl", "carbotelluroyl")] {
            let Some(i) = subs.iter().position(|s| s.0 == "1" && s.1 == ylidene).filter(|_| at == 1) else { continue };
            if ob != 1 {
                return None;
            }
            let mut rest = subs.clone();
            rest.remove(i);
            if !doubles.is_empty() || !triples.is_empty() {
                let base = format!("{}{}{}", STEMS[n], unsat_text(&doubles, &triples), oyl);
                return fin(if rest.is_empty() { format!("({})", base) } else { format!("({}{})", assemble_list(&rest, false), base) });
            }
            if n == 1 && rest.len() == 1 {
                let inner = strip_paren(&rest[0].1);
                if inner == "phenyl" {
                    return Some(format!("(benzene{})", carbo));
                }
                if let Some(head) = inner.strip_suffix("phenyl").filter(|h| !h.is_empty() && !h.ends_with('-')) {
                    return Some(format!("({}benzene-1-{})", head, carbo));
                }
                // Hydrazides and amides of the chalcogen acids.
                if inner == "hydrazinyl" {
                    return Some(format!("(hydrazine{})", carbo));
                }
                if let Some(head) = inner.strip_suffix("hydrazin-1-yl").or_else(|| inner.strip_suffix("hydrazinyl")).filter(|h| !h.is_empty()) {
                    return Some(format!("({}hydrazine-1-{})", head, carbo));
                }
                if let Some(head) = amino_head(inner).filter(|h| !h.is_empty() && !h.ends_with('-')) {
                    return Some(format!("({}carbamo{})", head, oyl));
                }
                // A ring on the carbon: "(pyridine-3-carbothioyl)", "cyclohexanecarbothioyl".
                if let Some(head) = inner.strip_suffix("-yl") {
                    if let Some((x, loc)) = head.rsplit_once('-') {
                        if x.ends_with(['n', 'l']) && loc.chars().next().is_some_and(|c| c.is_ascii_digit()) {
                            let e = if x.ends_with("furan") || x.ends_with("pyran") { "" } else { "e" };
                            return Some(format!("({}{}-{}-{})", x, e, loc, carbo));
                        }
                    }
                }
                if let Some(stem) = inner.strip_prefix("cyclo").and_then(|x| x.strip_suffix("yl")).filter(|x| STEMS.contains(x)) {
                    return Some(format!("cyclo{}ane{}", stem, carbo));
                }
                for (k, st) in STEMS.iter().enumerate().skip(3) {
                    if let Some(head) = inner.strip_suffix(&format!("cyclo{}yl", st)) {
                        if !head.is_empty() && k <= 12 {
                            return Some(format!("({}cyclo{}ane-1-{})", head, st, carbo));
                        }
                    }
                }
                // A group joined through a chalcogen: the carbon is then a "carbonothioyl"
                // ("4-(hydroxycarbonothioyl)…", "2-[(methylsulfanyl)carbonothioyl]…").
                if ["hydroxy", "oxy", "sulfanyl", "selanyl", "tellanyl"].iter().any(|e| inner.ends_with(e)) && !inner.ends_with("ylidene") {
                    return Some(format!("({}carbono{})", paren_if_complex(inner), oyl));
                }
                // Anything else on the carbon (cyano) is named with an infix in the acid's own
                // name, which this namer does not write, so the group keeps its
                // substituted-hydride name ("[cyano(sulfanylidene)methyl]").
                break;
            }
            // These are composite prefixes, so they are enclosed: "4-(ethanethioyl)benzoic acid".
            let base = format!("{}ane{}", STEMS[n], oyl);
            if rest.is_empty() {
                return fin(format!("({})", base));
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
            let nb = Numbered { atoms: mp.clone(), labels: labels.clone(), sys: Some(si), principal: vec![(at, 0)], doubles: vec![], compound: 0, triples: vec![], prefixes: subs.clone(), indicated: indicated.clone(), added: None, hydro: hy.clone() , ium: Vec::new(), ide: Vec::new(), lam: Vec::new(), ylium: Vec::new()};
            // Lowest locant for the attachment first, then indicated hydrogen, hydro, prefixes.
            let k = nb.key();
            let key = (k.2, k.0, k.1, k.3, k.4, k.5, k.6, k.7);
            let all_sat: Vec<usize> = indicated.iter().chain(hy.iter()).copied().collect();
            let base = match saturated_name(t, &all_sat, &labels) {
                Some(nm) => format!("{}-{}{}-{}", hetero::stem(nm), labels[at], added_text, yl),
                // With the template's own prefix: "5H-4λ⁴,5λ⁴-dipyrrolo[…]diazaborinin-3-yl".
                None => {
                    // A ring assembly's name is enclosed before the free valence as before a
                    // suffix: "[1,1′-biphenyl]-4-yl" (P-29.3.5).
                    let pre = cat(&cat(&hydro_text_for(m, t, mp, &hy, &labels), t.fixed_prefix.unwrap_or("")), &indicated_text(t, &indicated, &labels));
                    // A skeletal atom with a nonstandard bonding number carries its mark here as
                    // it does in a parent name: "1λ⁴-thian-3-yl" (P-45.2.1), "1λ⁶,2-benzothiazol-5-yl".
                    let rs = with_lambda_marks(&ring_system_text(m, t, mp, &labels), &pre, m, mp, &labels);
                    let rs = if crate::assembly::is_assembly(t) { format!("[{}]", hetero::stem(&rs)) } else { hetero::stem(&rs).to_string() };
                    cat(&pre, &format!("{}-{}{}-{}", rs, labels[at], added_text, yl))
                }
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
    /// Which of the four suffixes an amidine takes (P-66.4.1, P-66.4.2): the imino nitrogen may
    /// carry a nitrogen of its own, which makes the group a hydrazone ("ethanehydrazonamide"),
    /// and so may the amide nitrogen, which makes it a hydrazide
    /// ("benzenecarboximidohydrazide"); with both, "carbohydrazonohydrazide".
    fn amidine_word(&self, m: &Mol, gi: usize, ring: bool) -> &'static str {
        let g = &self.groups[gi];
        let (xn, nn) = (g.atoms[0], g.atoms[1]);
        let on = |p: usize| g.atoms.iter().skip(2).any(|&a| m.adj[p].iter().any(|y| y.0 == a));
        match (ring, on(xn), on(nn)) {
            (false, false, false) => "imidamide",
            (false, true, false) => "hydrazonamide",
            (false, false, true) => "imidohydrazide",
            (false, true, true) => "hydrazonohydrazide",
            (true, false, false) => "carboximidamide",
            (true, true, false) => "carbohydrazonamide",
            (true, false, true) => "carboximidohydrazide",
            (true, true, true) => "carbohydrazonohydrazide",
        }
    }

    /// acid", "imidazo[1,2-a]pyrazin-3(7H)-one".
    fn parent_name(&self, nb: &Numbered) -> Option<ParentText> {
        let m = self.m;
        let n = nb.atoms.len();
        let kind = nb.principal.first().map(|&(_, gi)| self.groups[gi].kind);
        // Several of them take one suffix between them, so they must all be the same kind:
        // an imidohydrazide and a hydrazonamide on one chain have no name of this form.
        let amid = |ring: bool| {
            let mut ws = nb.principal.iter().map(|&(_, gi)| self.amidine_word(m, gi, ring));
            let first = ws.next()?;
            ws.all(|w| w == first).then_some(first)
        };
        let count = nb.principal.len();
        let mut pidx: Vec<usize> = nb.principal.iter().map(|x| x.0).collect();
        pidx.sort_by_key(|&p| nb.lk(p));
        let plocs = pidx.iter().map(|&p| nb.labels[p].clone()).collect::<Vec<_>>().join(",");
        // Prefixes on carbon atoms (N-substituents don't count for leaving out locants).
        let any_prefix = nb.prefixes.iter().any(|p| !is_n_loc(&p.0));
        // "peroxol", or "dithioperoxol" and its like for R–S–SH.
        let perox = nb.principal.first().map(|&(_, gi)| peroxol_word(m.el[self.groups[gi].atoms[0]])).unwrap_or("peroxol");
        let ring_word = |k: Fg| match k {
            Fg::Alcohol => Some("ol"),
            Fg::Peroxol => Some(perox),
            Fg::Peroxoic => Some("carboperoxoic acid"),
            Fg::Imidic => Some("carboximidic acid"),
            Fg::Hydrazonic => Some("carbohydrazonic acid"),
            Fg::ThioEster => Some("carbothioate"),
            Fg::ImidoThioic => Some("carboximidothioic acid"),
            Fg::Olate => Some("olate"),
            Fg::Imine => Some("imine"),
            Fg::Amine => Some("amine"),
            Fg::Aminium => Some("aminium"),
            Fg::Acid => Some("carboxylic acid"),
            Fg::ThioicS => Some("carbothioic S-acid"),
            Fg::ThioicO => Some("carbothioic O-acid"),
            Fg::Dithioic => Some("carbodithioic acid"),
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
            Fg::Amidine => amid(true),
            Fg::Sulfonamide => Some("sulfonamide"),
            Fg::Sulfinamide => Some("sulfinamide"),
            Fg::SulfonicAcid => Some("sulfonic acid"),
            Fg::SulfinicAcid => Some("sulfinic acid"),
            Fg::SulfonicEster => Some("sulfonate"),
        };
        // Named ring systems.
        if let Some(t) = nb.sys.and_then(|s| m.template(s)) {
            // Retained names for a fully saturated ring fused to benzene: "chroman-3-one".
            let ketones: Vec<usize> = nb.principal.iter().filter(|x| matches!(self.groups[x.1].kind, Fg::Ketone | Fg::Thione | Fg::Imine)).map(|x| x.0).collect();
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
            let mut tname = with_lambda_marks(&ring_system_text(m, t, &nb.atoms, &nb.labels), &text, m, &nb.atoms, &nb.labels);
            // A ring assembly's name carries the junction locants of its own, so it is enclosed
            // where a suffix with locants follows it: "[1,1′-biphenyl]-4,4′-diamine" (P-16.3.3).
            if kind.is_some() && crate::assembly::is_assembly(t) {
                tname = format!("[{}]", tname);
            }
            // A ring atom that has taken a hydride ion is named by "-uide" on the ring, alone or
            // after a ring cation; with a principal group as well the name is left unwritten.
            let uides: Vec<usize> = (0..nb.atoms.len()).filter(|&k| ring_uide(m, nb.atoms[k])).collect();
            if kind.is_some() && !uides.is_empty() {
                return None;
            }
            let Some(kind) = kind else {
                if nb.ium.is_empty() && !uides.is_empty() {
                    // "1,1-dimethylborinan-1-uide", "1-phosphabicyclo[2.2.2]octan-1-uide".
                    let mut us = uides.clone();
                    us.sort_by_key(|&p| nb.lk(p));
                    let ul = us.iter().map(|&p| nb.labels[p].clone()).collect::<Vec<_>>().join(",");
                    let umult = if us.len() > 1 { MULT[us.len().min(10)] } else { "" };
                    let stem = if umult.is_empty() { hetero::stem(&tname) } else { tname.as_str().into() };
                    text = cat(&text, &format!("{}-{}-{}uide", stem, ul, umult));
                    return Some(ParentText { text, omit_prefix_locants: false });
                }
                if !nb.ium.is_empty() {
                    // "pyridin-1-ium", "1H-imidazol-3-ium", "1,4-diazabicyclo…-1,4-diium".
                    let mut ps = nb.ium.clone();
                    ps.sort_by_key(|&p| nb.lk(p));
                    let locs = ps.iter().map(|&p| nb.labels[p].clone()).collect::<Vec<_>>().join(",");
                    let mult = if ps.len() > 1 { MULT[ps.len().min(10)] } else { "" };
                    // The final "e" goes only before a vowel: "pyridin-1-ium", "piperazine-1,4-diium".
                    let stem = if mult.is_empty() { hetero::stem(&tname) } else { tname.as_str().into() };
                    // A cation that comes of taking a hydride from a skeletal atom is "-ylium"
                    // ("3H-1λ⁴-thiophen-1-ylium", P-73.3); adding a proton gives "-ium".
                    // A ring anion in the same name keeps the "-ium" form ("…-6-ium-7-ide").
                    let anion = (0..n).any(|k| m.chg[nb.atoms[k]] < 0);
                    let word = if !anion && ps.iter().all(|&p| m.ring_ylium(nb.atoms[p])) { "ylium" } else { "ium" };
                    text = cat(&text, &format!("{}-{}-{}{}", stem, locs, mult, word));
                    // A ring B⁻ as well: "1,3,2-oxazaborinin-3-ium-2-uide".
                    let mut us: Vec<usize> = uides.clone();
                    if !us.is_empty() {
                        us.sort_by_key(|&p| nb.lk(p));
                        let ul = us.iter().map(|&p| nb.labels[p].clone()).collect::<Vec<_>>().join(",");
                        let umult = if us.len() > 1 { MULT[us.len().min(10)] } else { "" };
                        text.push_str(&format!("-{}-{}uide", ul, umult));
                    }
                    // A ring atom that lost a hydron: "1-methylpyridin-1-ium-2-ide" (P-74.1.1).
                    let mut ds: Vec<usize> = (0..n).filter(|&k| ring_ide(m, nb.atoms[k])).collect();
                    if !ds.is_empty() {
                        // Not where the name adds hydrogen of its own: such a ring has a form
                        // whose own group names the charge ("1,2,3-oxadiazol-3-ium-5-olate").
                        if !us.is_empty() || !nb.hydro.is_empty() || nb.added.is_some() {
                            return None;
                        }
                        ds.sort_by_key(|&p| nb.lk(p));
                        let dl = ds.iter().map(|&p| nb.labels[p].clone()).collect::<Vec<_>>().join(",");
                        let dmult = if ds.len() > 1 { MULT[ds.len().min(10)] } else { "" };
                        text.push_str(&format!("-{}-{}ide", dl, dmult));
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
                    Fg::SulfinicAcid => "sulfinate",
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
            let unit_locants = UNIT_LOCANTS.with(|x| x.get());
            let lone_c = count + nb.prefixes.iter().filter(|p| !is_n_loc(&p.0)).count() <= 1 && !unit_locants;
            let carbo = |word: &str| if lone_c { format!("benzene{word}") } else { format!("benzene-{plocs}-{word}") };
            let text = match (kind, count) {
                (None, _) => "benzene".to_string(),
                (Some(k), 1) => match k {
                    // A benzene ring cannot carry an imine.
                    Fg::Imine => return None,
                    Fg::Alcohol => "phenol".into(),
                    Fg::Olate => "phenolate".into(),
                    Fg::Amine => "aniline".into(),
                    Fg::Aminium => "anilinium".into(),
                    Fg::Acid => "benzoic acid".into(),
                    Fg::Aldehyde => "benzaldehyde".into(),
                    Fg::Nitrile => "benzonitrile".into(),
                    Fg::Amide => "benzamide".into(),
                    Fg::Hydrazide => "benzohydrazide".into(),
                    // With anything else on the ring the suffix has its locant:
                    // "2-(thiocarboxy)benzene-1-carbothioic S-acid" (P-31.1.4.3.4).
                    Fg::ThioicS => carbo("carbothioic S-acid"),
                    Fg::ThioicO => carbo("carbothioic O-acid"),
                    Fg::Dithioic => carbo("carbodithioic acid"),
                    Fg::Peroxoic => carbo("carboperoxoic acid"),
                    Fg::Imidic => carbo("carboximidic acid"),
                    Fg::Hydrazonic => carbo("carbohydrazonic acid"),
                    Fg::ThioEster => carbo("carbothioate"),
                    Fg::ImidoThioic => carbo("carboximidothioic acid"),
                    Fg::Peroxol if perox != "peroxol" => carbo(perox),
                    Fg::Peroxol => "benzene-1-peroxol".into(),
                    Fg::Thioamide => carbo("carbothioamide"),
                    Fg::Amidine => carbo(amid(true)?),
                    Fg::Sulfonamide if lone_c => "benzenesulfonamide".into(),
                    Fg::Sulfinamide if lone_c => "benzenesulfinamide".into(),
                    Fg::Sulfinamide => format!("benzene-{}-sulfinamide", plocs),
                    Fg::SulfonicAcid if lone_c => "benzenesulfonic acid".into(),
                    Fg::SulfonicEster if lone_c => "benzenesulfonate".into(),
                    Fg::SulfonicEster => format!("benzene-{}-sulfonate", plocs),
                    Fg::Sulfonamide => format!("benzene-{}-sulfonamide", plocs),
                    Fg::SulfonicAcid => format!("benzene-{}-sulfonic acid", plocs),
                    Fg::SulfinicAcid if lone_c => "benzenesulfinic acid".into(),
                    Fg::SulfinicAcid => format!("benzene-{}-sulfinic acid", plocs),
                    Fg::Thione => return None,
                    // Substituted, the ring cites the suffix's locant as well: the "1" is left
                    // out of a monosubstituted ring only (P-14.3.4.2), which is why the book
                    // writes "4-methylbenzene-1-thiol" (P-77.2.1).
                    Fg::Thiol if lone_c => "benzenethiol".into(),
                    Fg::Selenol if lone_c => "benzeneselenol".into(),
                    Fg::Tellurol if lone_c => "benzenetellurol".into(),
                    Fg::Thiol => format!("benzene-{}-thiol", plocs),
                    Fg::Selenol => format!("benzene-{}-selenol", plocs),
                    Fg::Tellurol => format!("benzene-{}-tellurol", plocs),
                    Fg::Ester => "benzoate".into(),
                    Fg::Ketone => return None,
                },
                (Some(k), c) => {
                    // Several esters of one benzene acid are named together
                    // ("dimethyl benzene-1,4-dicarboxylate"); the thio esters' own "S-"
                    // marks are not written that way yet.
                    if matches!(k, Fg::ThioEster | Fg::Ketone | Fg::Thione | Fg::Imine) {
                        return None;
                    }
                    format!("benzene-{}-{}{}", plocs, MULT[c], ring_word(k)?)
                }
            };
            return Some(ParentText { text, omit_prefix_locants: lone && kind.is_none() && !unit_locants });
        }
        // A chain of like heteroatoms (P-68.3.1, P-68.4.1): "dimethyltrisulfane", "hydrazine",
        // "diphenyldiazene", "1,3-diphenyltriaz-1-ene", "hydrazinecarbothioamide". The suffix
        // groups hang off the chain and are named as a ring's are ("-carboxamide").
        // Only a chain that is all of one element: a chain of carbon and heteroatoms together is
        // a skeletal replacement name, named below.
        if nb.sys.is_none() && !m.is_c(nb.atoms[0]) && nb.atoms.iter().all(|&a| m.el[a] == m.el[nb.atoms[0]]) {
            if !nb.triples.is_empty() || !nb.hydro.is_empty() || !nb.indicated.is_empty() || nb.added.is_some() {
                return None;
            }
            // The cation the chain carries is written as its suffix (P-73.1.1.2); an anionic
            // group may stand with it, as the zwitterions have it (P-74.1.2), and nothing else.
            if !nb.ium.is_empty() && kind.is_some_and(|k| !matches!(k, Fg::Olate | Fg::Acid | Fg::SulfonicAcid | Fg::SulfinicAcid)) {
                return None;
            }
            let el = m.el[nb.atoms[0]];
            // One chalcogen atom alone is a parent where it carries the suffix ("…sulfanol").
            let mult = MULT.get(n).filter(|x| !x.is_empty() || (n == 1 && chalcogen(el)))?;
            let locs = |v: &[usize]| {
                let mut v: Vec<usize> = v.to_vec();
                v.sort_by_key(|&p| nb.lk(p));
                v.iter().map(|&p| nb.labels[p].clone()).collect::<Vec<_>>().join(",")
            };
            let mut body = match el {
                7 if nb.doubles.is_empty() && n == 2 => "hydrazin".to_string(),
                7 if nb.doubles.is_empty() => format!("{}azan", mult),
                // "diazene" needs no locant, there being one bond; "triaz-1-ene" does.
                7 if n == 2 && nb.doubles.len() == 1 => format!("{}azen", mult),
                7 => format!("{}az{}-{}-{}en", mult, if nb.doubles.len() > 1 { "a" } else { "" }, locs(&nb.doubles), MULT[nb.doubles.len()]),
                8 => format!("{}oxidan", mult),
                15 => format!("{}phosphan", mult),
                16 => format!("{}sulfan", mult),
                33 => format!("{}arsan", mult),
                34 => format!("{}selan", mult),
                51 => format!("{}stiban", mult),
                52 => format!("{}tellan", mult),
                _ => return None,
            };
            // How many places the chain has for substituents at all: a chalcogen holds two
            // bonds and a nitrogen three. Where every place is taken, or there is one
            // substituent and nothing else, the locants say nothing and are left out
            // ("dimethyltrisulfane", "phenylhydrazine", "diphenyldiazene").
            let base = if matches!(el, 7 | 15 | 33 | 51) { 3 } else { 2 };
            let val = |a: usize| base + usize::from(chain_cation(m, a));
            let inside: HashSet<usize> = nb.atoms.iter().copied().collect();
            let slots: usize = nb.atoms.iter().map(|&a| val(a) - m.adj[a].iter().filter(|y| inside.contains(&y.0)).map(|y| usize::from(y.1)).sum::<usize>().min(val(a))).sum();
            let n_subs = nb.prefixes.iter().filter(|p| !is_n_loc(&p.0)).count();
            // A locant says nothing where every place is taken, or where the chain has two
            // atoms and one substituent, those being alike ("phenylhydrazine"); past two
            // nitrogens the places differ and the locant is written ("1-methyltetraazane").
            // Where the chain carries a cation the places differ, so the locants are written
            // ("1,2,3-trimethyltrisulfan-2-ium").
            let omit = nb.ium.is_empty() && (!matches!(el, 7 | 15 | 33 | 51) || slots <= 2 || (n_subs <= 1 && count == 0 && n == 2));
            let Some(kind) = kind else {
                // "1,2,3-trimethyltrisulfan-2-ium", "tetramethyldiazene-1,2-diium": the hydrons
                // the chain took, by their locants, with the final "e" kept before a consonant.
                if !nb.ium.is_empty() {
                    let mut ps = nb.ium.clone();
                    ps.sort_by_key(|&p| nb.lk(p));
                    let imult = if ps.len() > 1 { MULT[ps.len().min(10)] } else { "" };
                    if !imult.is_empty() {
                        body.push('e');
                    }
                    let mut text = format!("{}-{}-{}ium", body, locs(&ps), imult);
                    // An anion of the same chain follows the cation in the name, with its own
                    // locants ("1,2,2,2-tetramethylhydrazin-2-ium-1-ide", P-74.1.1).
                    let mut ns: Vec<usize> = nb.ide.clone();
                    if !ns.is_empty() {
                        ns.sort_by_key(|&p| nb.lk(p));
                        let nmult = if ns.len() > 1 { MULT[ns.len().min(10)] } else { "" };
                        text.push_str(&format!("-{}-{}ide", locs(&ns), nmult));
                    }
                    return Some(ParentText { text, omit_prefix_locants: omit });
                }
                return Some(ParentText { text: format!("{}e", body), omit_prefix_locants: omit });
            };
            let w = ring_word(kind)?;
            let smult = MULT[count.min(30)];
            // A cation on the chain with an anionic group on it: both are named, the cation
            // first ("1,1,1-trimethylhydrazin-1-ium-2-sulfonate", P-74.1.2).
            if !nb.ium.is_empty() {
                let w = match kind {
                    Fg::Olate => "olate",
                    Fg::Acid => "carboxylate",
                    Fg::SulfonicAcid => "sulfonate",
                    Fg::SulfinicAcid => "sulfinate",
                    _ => return None,
                };
                let mut ps = nb.ium.clone();
                ps.sort_by_key(|&p| nb.lk(p));
                let ilocs = ps.iter().map(|&p| nb.labels[p].clone()).collect::<Vec<_>>().join(",");
                let imult = if ps.len() > 1 { MULT[ps.len().min(10)] } else { "" };
                if !imult.is_empty() {
                    body.push('e');
                }
                let text = format!("{}-{}-{}ium-{}-{}{}", body, ilocs, imult, plocs, smult, w);
                return Some(ParentText { text, omit_prefix_locants: false });
            }
            let first = smult.chars().next().or_else(|| w.chars().next()).unwrap_or('a');
            if !"aeiouy".contains(first) {
                body.push('e');
            }
            // The suffix locant goes the same way: one group on a chain with alike ends, or a
            // group on every place there is, needs none ("diazenedicarbaldehyde").
            // Nor on a chain of chalcogens, which has a place at each end and no other
            // ("methyldisulfanol").
            let show = !(!any_prefix && (count == 1 || count == slots)) && !(chalcogen(el) && matches!(kind, Fg::Alcohol | Fg::Thiol | Fg::Selenol | Fg::Tellurol | Fg::Peroxol));
            let text = if show { format!("{}-{}-{}{}", body, plocs, smult, w) } else { format!("{}{}{}", body, smult, w) };
            return Some(ParentText { text, omit_prefix_locants: omit });
        }
        let stem = STEMS.get(n).filter(|s| !s.is_empty())?;
        // A cation on a carbon chain ("methanium") is not named here, and must not be dropped.
        if !nb.ium.is_empty() {
            return None;
        }
        let ring = nb.sys.is_some();
        // The skeletal replacement ("a") prefixes, in the seniority order of P-15.4.1.2, each
        // with its locants and the λ mark a nonstandard bonding number asks for (P-15.4.3.1,
        // P-15.4.3.2.5): "3,6,9,12-tetraoxa", "8-thia-2,4,6-trisila", "2,5,8-trioxa-11λ⁴-thia".
        let mut repl = String::new();
        if !ring && nb.atoms.iter().any(|&a| !m.is_c(a)) && nb.atoms.iter().any(|&a| m.is_c(a)) {
            for &(el, word) in crate::rules::REPLACEMENT_PREFIXES.iter() {
                let locs: Vec<String> = (0..n)
                    .filter(|&k| m.el[nb.atoms[k]] == el)
                    .map(|k| match m.hypervalent(nb.atoms[k]) {
                        true => format!("{}{}", nb.labels[k], lambda_text(m.bonding(nb.atoms[k]) as usize).unwrap_or("").trim_matches('-')),
                        false => nb.labels[k].clone(),
                    })
                    .collect();
                if locs.is_empty() {
                    continue;
                }
                repl.push_str(&format!("{}-{}{}-", locs.join(","), MULT[locs.len().min(30)], word));
            }
            repl = repl.strip_suffix('-').map(|r| r.to_string()).unwrap_or(repl);
        }
        // The numbering of a replacement chain is fixed, so every locant of the name is written,
        // the suffix's "1" included (P-15.4.3.2.1, P-15.4.3.2.3).
        let fixed = !repl.is_empty();
        let lab = |v: &[usize]| {
            let mut v: Vec<usize> = v.to_vec();
            v.sort_by_key(|&p| nb.lk(p));
            v.iter().map(|&p| nb.labels[p].clone()).collect::<Vec<_>>().join(",")
        };
        let d = &nb.doubles;
        let t = &nb.triples;
        // Locants of multiple bonds are left out for ethene/ethyne and a ring's lone double bond.
        let show_unsat_locs = fixed || !(n == 2 || (ring && d.len() + t.len() == 1 && count == 0 && !any_prefix));
        let mut body = format!("{}{}{}", if ring { "cyclo" } else { "" }, repl, stem);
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
            return Some(ParentText { text: format!("{}e", body), omit_prefix_locants: !fixed && (n == 1 || lone_ring_sub) });
        };
        // The suffix word; for a ring, groups whose carbon is outside it.
        let all_exo = !nb.principal.is_empty() && nb.principal.iter().all(|&(_, gi)| !nb.atoms.contains(&self.groups[gi].c));
        let exo = (ring || all_exo) && matches!(kind, Fg::Acid | Fg::ThioEster | Fg::Peroxoic | Fg::Imidic | Fg::Hydrazonic | Fg::ImidoThioic | Fg::ThioicS | Fg::ThioicO | Fg::Dithioic | Fg::Aldehyde | Fg::Nitrile | Fg::Hydrazide | Fg::Thioamide | Fg::Amidine | Fg::Amide | Fg::Ester);
        let word = match (kind, exo) {
            (Fg::Acid, false) => "oic acid",
            (Fg::ThioicS, false) => "thioic S-acid",
            (Fg::ThioicO, false) => "thioic O-acid",
            (Fg::Dithioic, false) => "dithioic acid",
            // The chain carries the acid carbon: "ethaneperoxoic acid" (P-65.1.6).
            (Fg::Peroxoic, false) => "peroxoic acid",
            (Fg::Imidic, false) => "imidic acid",
            (Fg::Hydrazonic, false) => "hydrazonic acid",
            (Fg::ImidoThioic, false) => "imidothioic acid",
            (Fg::Aldehyde, false) => "al",
            (Fg::Nitrile, false) => "nitrile",
            (Fg::Amide, false) => "amide",
            (Fg::Hydrazide, false) => "hydrazide",
            (Fg::Thioamide, false) => "thioamide",
            (Fg::Amidine, false) => amid(false)?,
            (Fg::Ester, false) => "oate",
            (Fg::ThioEster, false) => "thioate",
            (k, _) => ring_word(k)?,
        };
        // Retained names: formic and acetic acid and their relatives.
        if !ring && !exo && d.is_empty() && t.is_empty() && count == 1 {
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
        let terminal = !ring && !exo && matches!(kind, Fg::Acid | Fg::ThioEster | Fg::Peroxoic | Fg::Imidic | Fg::Hydrazonic | Fg::ImidoThioic | Fg::ThioicS | Fg::ThioicO | Fg::Dithioic | Fg::Aldehyde | Fg::Nitrile | Fg::Hydrazide | Fg::Thioamide | Fg::Amidine | Fg::Amide | Fg::Ester);
        let mult = MULT[count.min(30)];
        let first = mult.chars().next().or_else(|| word.chars().next()).unwrap_or('a');
        let keep_e = !"aeiouy".contains(first);
        // The suffix locant is left out on one-carbon parents and on a bare two-carbon chain
        // ("ethanol"), but kept when there are prefixes ("2-chloroethan-1-ol") or an isotope
        // label on the parent ("[2-¹³C]ethan-1-ol", IUPAC P-82.6.1.1).
        let labelled = nb.atoms.iter().any(|&a| self.m.iso[a] != 0);
        let bare = !any_prefix && !labelled && !UNIT_LOCANTS.with(|x| x.get());
        let show_locs = fixed || !(terminal || n == 1 || (n == 2 && count == 1 && bare) || (ring && count == 1 && d.is_empty() && t.is_empty() && bare));
        let mut text = body;
        if keep_e {
            text.push('e');
        }
        if show_locs {
            text.push_str(&format!("-{}-", plocs));
        }
        // The thio suffixes of a chain are set off where a multiplier would run into their own
        // "di" (P-65.1.5.1): "hexane(dithioic acid)", "butanebis(thioic O-acid)",
        // "hexanebis(dithioic acid)", "ethanebis(thioate)".
        let thio = !ring && !exo && matches!(kind, Fg::ThioicS | Fg::ThioicO | Fg::Dithioic | Fg::ThioEster);
        if thio && (count > 1 || kind == Fg::Dithioic) {
            if !keep_e && !show_locs && !text.ends_with('e') {
                text.push('e');
            }
            let many = ["", "", "bis", "tris", "tetrakis"].get(count).copied()?;
            text.push_str(&format!("{many}({word})"));
            return Some(ParentText { text, omit_prefix_locants: !fixed && n == 1 });
        }
        text.push_str(mult);
        text.push_str(word);
        Some(ParentText { text, omit_prefix_locants: !fixed && n == 1 })
    }
}

struct ParentText {
    text: String,
    omit_prefix_locants: bool,
}

impl Namer<'_> {
    /// P-14.3.4.5 and P-14.3.4.6: no prefix locants when every substitutable hydrogen of the
    /// parent is on one atom ("difluoroacetic acid", "chlorotrioxetane"), or when every
    /// substitutable position carries the same prefix ("heptafluorobutanoic acid"). Hydrogen on
    /// a formyl carbon is not substitutable. Prefixes on N keep their locants.
    fn locants_needless(&self, nb: &Numbered) -> bool {
        let m = self.m;
        if nb.prefixes.is_empty() || nb.prefixes.iter().any(|p| is_n_loc(&p.0)) || nb.labels.iter().any(|l| l.contains(['H', 'h'])) {
            return false;
        }
        // An amide's nitrogen is a place of its own, so a group on the chain is told from one
        // on it: "2-hydrazinyl-2-iminoethanehydrazonamide", "2-hydrazinyl-2-sulfanylideneacetohydrazide"
        // (P-66.4.2.1, P-66.3.1.2.1).
        if nb.principal.iter().any(|x| matches!(self.groups[x.1].kind, Fg::Amide | Fg::Hydrazide | Fg::Thioamide | Fg::Amidine)) {
            return false;
        }
        let formyl: HashSet<usize> = nb.principal.iter().filter(|x| self.groups[x.1].kind == Fg::Aldehyde).map(|x| nb.atoms[x.0]).collect();
        let hydrogens = |a: usize| -> i32 {
            // A hydron on a chain gives its atom one bond more, hydrogens among them
            // ("2-benzoyldioxidan-1-ium" has two on the charged oxygen).
            let cat = chain_cation(m, a);
            let v: i32 = match m.el[a] {
                6 | 14 | 32 | 50 | 82 => 4,
                7 | 15 | 33 | 5 => 3 + if m.chg[a] > 0 && m.el[a] != 5 { 1 } else { 0 },
                8 | 16 | 34 | 52 => 2 + i32::from(cat),
                _ => 0,
            };
            let penalty = if cat { 0 } else { m.chg[a].abs().min(1) * if m.el[a] == 7 || m.el[a] == 15 { 0 } else { 1 } };
            (v - m.adj[a].iter().map(|x| x.1 as i32).sum::<i32>() - penalty).max(0)
        };
        let mut with_h: HashSet<String> = HashSet::new();
        for (k, &a) in nb.atoms.iter().enumerate() {
            if !formyl.contains(&a) && hydrogens(a) > 0 {
                with_h.insert(nb.labels[k].clone());
            }
        }
        let mut with_prefix: HashSet<String> = HashSet::new();
        for (locs, _) in &nb.prefixes {
            for l in locs.split(',') {
                with_prefix.insert(l.to_string());
            }
        }
        let positions: HashSet<&String> = with_h.iter().chain(with_prefix.iter()).collect();
        // P-14.3.4.2 (b): the locant 1 is left out of a monosubstituted chain of two identical
        // atoms with no suffix ("ethoxyethane", "chlorohydrazine").
        // A hydron on one of the two tells them apart, so its locant is written
        // ("2-benzoyldioxidan-1-ium").
        let two_alike = nb.atoms.len() == 2 && m.el[nb.atoms[0]] == m.el[nb.atoms[1]] && nb.ium.is_empty();
        if two_alike && nb.principal.is_empty() && nb.prefixes.len() == 1 && !nb.prefixes[0].0.contains(',') {
            return true;
        }
        // Only when every substitutable hydrogen and every prefix is on one position
        // ("difluoroacetic acid", "chloroacetamide"). P-14.3.4.5 would also drop the locants
        // when every position of a longer parent carries the same prefix
        // ("heptafluorobutanoic acid"), but the reader cannot place those yet.
        positions.len() == 1
    }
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
/// A ring system's name with the λ marks of its own atoms (P-14.1.3): the mark goes after the
/// locant of the atom it belongs to ("1λ⁴,2,3-trithiane", "4λ⁴-thiaspiro[3.5]nonane"), and
/// before the name where a lone heteroatom's place needs no locant ("λ⁴-thiane"). Locants inside
/// brackets belong to the ring skeleton's own description, not to its atoms.
fn with_lambda_marks(name: &str, before: &str, m: &Mol, atoms: &[usize], labels: &[String]) -> String {
    let mut out = name.to_string();
    let mut marks: Vec<(u32, String, i32)> = atoms
        .iter()
        .enumerate()
        .filter(|&(k, &a)| m.needs_lambda(a) && k < labels.len())
        .map(|(k, &a)| (locant_key(&labels[k]), labels[k].clone(), m.lambda_n(a)))
        .collect();
    marks.sort();
    marks.reverse();
    // In a ring the mark always carries the locant of its atom, also where the ring has only
    // the one heteroatom and the name writes no locant for it: "1λ⁴-thiane", "1λ⁶-thiopyran"
    // (P-14.1.3, P-22.2.7.1). Only an acyclic mononuclear hydride goes without ("λ⁴-sulfane"),
    // and that name is built elsewhere.
    let lone = false;
    for (_, loc, n) in &marks {
        let (loc, n) = (loc.clone(), *n);
        let lam = format!("λ{}", "⁰¹²³⁴⁵⁶⁷⁸⁹".chars().nth(n as usize).unwrap_or('?'));
        // A ring name that carries the mark itself ("1λ³,2-benziodoxole") needs none added.
        let mark_there = |t: &str| t.contains(&format!("{}λ", loc)) || (lone && t.contains('λ'));
        if mark_there(&out) || mark_there(before) {
            continue;
        }
        // The locant as the name writes it, outside any bracket and before a comma or hyphen.
        let mut depth = 0;
        let mut at = None;
        let b = out.as_bytes();
        let mut i = 0;
        while i < out.len() {
            if !out.is_char_boundary(i) {
                i += 1;
                continue;
            }
            match b[i] {
                b'[' | b'{' | b'(' => depth += 1,
                b']' | b'}' | b')' => depth -= 1,
                _ if depth == 0 && out[i..].starts_with(&loc) && (i == 0 || !b[i - 1].is_ascii_alphanumeric()) => {
                    let j = i + loc.len();
                    if out[j..].starts_with(',') || out[j..].starts_with('-') {
                        at = Some(j);
                        break;
                    }
                }
                _ => {}
            }
            i += 1;
        }
        // Only one place the mark could belong to: it needs no locant ("λ⁴-thiane"). Where the
        // name writes no locant for it but the skeleton has other heteroatoms, the mark takes
        // its own ("5λ⁴-thianthrene").
        match at {
            Some(j) => out.insert_str(j, &lam),
            None if lone => out = format!("{}-{}", lam, out),
            None => out = format!("{}{}-{}", loc, lam, out),
        }
    }
    out
}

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
fn parent_exists(t: &Template, ind: &[usize], lam: &[usize]) -> bool {
    let n = t.atoms.len();
    let deg = |k: usize| t.bonds.iter().filter(|b| b.0 as usize == k || b.1 as usize == k).count();
    let need: Vec<bool> = (0..n).map(|k| !ind.contains(&k) && (crate::spirofused::needs_double(t.atoms[k].0, deg(k)) || lam.contains(&k))).collect();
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
            format!("{}({})", mult_enclosed(names.len().min(20), n0), strip_paren(n0))
        } else {
            // "di-tert-butyl": a hyphen before an italic prefix.
            let hy = if n0.starts_with("tert-") || n0.starts_with("sec-") { "-" } else { "" };
            format!("{}{}{}", MULT[names.len()], hy, n0)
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
                format!("{}({})", mult_enclosed((*k).min(20), x), strip_paren(x))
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
            if g.1 > 1 && hydrocarbyl_word(&g.0) {
                // "tert-butoxytri(phenyl)", "methyldi(phenyl)".
                s.push_str(&format!("{}({})", MULT[g.1.min(30)], g.0));
            } else {
                s.push_str(&format!("({})", strip_paren(&one(g))));
            }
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
    // A labelled group: "(¹³C)methoxy", "(¹¹C)methoxy" (the descriptor, then the short form).
    for (open, shut) in [('(', ')'), ('[', ']')] {
        if let Some((label, rest)) = r.strip_prefix(open).and_then(|x| x.split_once(shut)) {
            if is_nuclide(label) {
                if let Some((_, ox)) = short.iter().find(|(yl, _)| *yl == rest) {
                    return format!("{open}{label}{shut}{ox}");
                }
            }
        }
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
    let simple = ["phosphono", "phosphonato", "sulfonato", "carbamothioyl", "carbamimidoyl", "carbamimidamido", "silyl", "germyl", "stannyl", "plumbyl", "arsanyl", "stibanyl", "bismuthanyl", "selanyl", "tellanyl", "amino", "azaniumyl", "acetamido", "sulfanyl", "carbamoyl", "methoxy", "ethoxy", "propoxy", "butoxy", "phenoxy", "isopropoxy", "tert-butoxy", "benzyloxy", "phosphoryl", "phosphinoyl", "phosphanyl", "sulfamoyl", "hydrazinyl", "diazenyl"];
    if simple.contains(&name) {
        return false;
    }
    ["amino", "azaniumyl", "aminooxy", "anilinooxy", "sulfanyl", "sulfinyl", "sulfonyl", "carbamoyl", "carbonyl", "yloxy", "oyloxy", "phosphoryl", "phosphinoyl", "phosphanyl", "phosphorothioyl", "phosphinothioyl", "diazenyl", "silyl", "germyl", "stannyl", "plumbyl", "arsanyl", "stibanyl", "bismuthanyl", "selanyl", "tellanyl"].iter().any(|e| name.ends_with(e))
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

/// Prefixes with their N marks before a group word, the marks of one prefix cited together and
/// the prefixes in alphabetical order: "N′-ethyl-N,N-dimethyl" before "carbamimidoyl".
fn marks_text(items: &[(String, String)]) -> String {
    let mut names: Vec<&String> = items.iter().map(|x| &x.1).collect();
    names.sort_by(|a, b| alpha_cmp(a, b));
    names.dedup();
    let mut out = String::new();
    for name in names {
        let mut ms: Vec<&String> = items.iter().filter(|x| &x.1 == name).map(|x| &x.0).collect();
        ms.sort();
        let mult = if ms.len() > 1 { MULT[ms.len().min(10)] } else { "" };
        out.push_str(&format!("{}-{}{}-", ms.iter().map(|x| x.as_str()).collect::<Vec<_>>().join(","), mult, strip_paren(name)));
    }
    // The last prefix runs straight into the word it stands before.
    out.pop();
    out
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
/// An imine nitrogen on `s` whose one other neighbour is NH₂: the =N–NH₂ of a hydrazonic acid.
fn amino_tail(m: &Mol, n: usize, s: usize) -> bool {
    m.deg(n) == 2 && m.adj[n].iter().all(|y| y.0 == s || (y.1 == 1 && m.el[y.0] == 7 && m.deg(y.0) == 1 && m.chg[y.0] == 0 && m.sys_of[y.0].is_none()))
}

/// What stands on the nitrogen of an amino group's name: "methyl" of "methylamino", "phenyl" of
/// "anilino", "(4-chlorophenyl)" of "4-chloroanilino".
fn amino_head(group: &str) -> Option<String> {
    match group.strip_suffix("anilino") {
        Some("") => Some("phenyl".into()),
        Some(h) => Some(format!("({}phenyl)", h)),
        None => group.strip_suffix("amino").map(str::to_string),
    }
}

/// A plain hydrocarbon group's name, one word: "methyl", "phenyl", "cyclohexyl".
fn hydrocarbyl_word(name: &str) -> bool {
    name.len() > 3 && name.ends_with("yl") && name.chars().all(|c| c.is_ascii_lowercase()) && !chalcogen_word(name) && !is_compound_prefix(name)
}

thread_local! {
    static UNSUBSTITUTED: std::cell::RefCell<std::collections::HashMap<String, bool>> = std::cell::RefCell::new(std::collections::HashMap::new());
}

/// The multiplier before a group that is written in parentheses: "di", "tri" for a group with
/// no substituents of its own, whose locants are only those of its free valence, its double
/// bonds and its ring ("di(propan-2-yl)", "di(naphthalen-2-yl)", "tri(pyridin-2-yl)"), and
/// "bis", "tris" for a substituted one ("bis(2-chloroethyl)"), P-16.3.
fn mult_enclosed(k: usize, name: &str) -> &'static str {
    if unsubstituted_group(name) { MULT.get(k).copied().unwrap_or("") } else { MULT_COMPLEX.get(k).copied().unwrap_or("") }
}

fn unsubstituted_group(name: &str) -> bool {
    let bare = strip_paren(name);
    if bare.contains(['(', '[', '{', ' ', '\u{3bb}', '\u{2032}'])
        || !(bare.contains(|c: char| c.is_ascii_digit()) || (bare.ends_with("carbonyl") && bare != "carbonyl"))
        || bare.contains("hydro")
        || bare.starts_with("tert-")
        || bare.starts_with("sec-")
        || chalcogen_word(bare)
    {
        return false;
    }
    if let Some(hit) = UNSUBSTITUTED.with(|c| c.borrow().get(bare).copied()) {
        return hit;
    }
    let found = (|| {
        // An acyl group of a ring's carboxylic acid is as simple as the ring is
        // ("di(cyclohexanecarbonyl)", "di(furan-2-carbonyl)").
        let smi = match bare.strip_suffix("carbonyl") {
            Some(ring) => {
                let ring = ring.strip_suffix('-').and_then(|r| r.rsplit_once('-')).filter(|x| x.1.chars().all(|c| c.is_ascii_digit())).map_or(ring, |x| x.0);
                if ring.len() < 4 || ring.contains('-') && !ring.contains(|c: char| c.is_ascii_digit()) {
                    return Some(false);
                }
                name_to_smiles(&normalize(ring))?
            }
            None => substituent_whole(&normalize(bare), 0)?,
        };
        let smi = smi.trim_start_matches(['=', '#']);
        let d = formats::parse_smiles(smi).ok()?;
        if d.atoms.is_empty() || d.atoms.iter().any(|a| a.charge != 0 || a.isotope != 0 || a.radical != 0 || a.label.is_some()) {
            return Some(false);
        }
        let rings = crate::chem::sssr(&d);
        if rings.is_empty() {
            // An unbranched carbon chain, with or without multiple bonds.
            return Some(d.atoms.iter().all(|a| a.el == 6) && (0..d.atoms.len()).all(|i| d.neighbors(i).len() <= 2));
        }
        // One ring system and nothing on it.
        let ring_bonds = crate::chem::ring_bonds(&d, &rings);
        Some(ring_bonds.len() == d.bonds.len())
    })()
    .unwrap_or(false);
    UNSUBSTITUTED.with(|c| {
        let mut c = c.borrow_mut();
        if c.len() > 20_000 {
            c.clear();
        }
        c.insert(bare.to_string(), found);
    });
    found
}

fn chalcogen_word(name: &str) -> bool {
    // Also a group whose own name opens with a multiplying syllable: "bis(diazenyl)".
    matches!(name, "sulfanyl" | "selanyl" | "tellanyl" | "diazenyl")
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
        // A nuclide descriptor ("(¹⁸F)fluoro" sorts under "f", and so does "[¹⁸F]fluoro").
        let t = match s.strip_prefix('(').and_then(|r| r.split_once(')')).filter(|(inner, _)| is_nuclide_text(&inner.chars().collect::<Vec<char>>())) {
            Some((_, rest)) => rest,
            None => s,
        };
        let t = t.trim_start_matches(|c: char| c == '(' || c == ')' || c.is_ascii_digit() || c == ',' || c == '-');
        // Stereodescriptors such as "(S)-", "(2R,3E)-".
        let t = t.trim_start_matches(|c: char| matches!(c, 'R' | 'S' | 'E' | 'Z' | '\u{39e}'));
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
    // Primes as well as superscript figures, and any number of them ("N′′" of an
    // imidohydrazide): a letter left to the skeletal locants' own key is no locant of theirs.
    l.strip_prefix('N')
        .is_some_and(|r| r.chars().all(|c| c == '′') || r.chars().all(|c| "⁰¹²³⁴⁵⁶⁷⁸⁹".contains(c)))
}

/// The number of an "N⁴" locant (0 for a plain "N").
fn n_loc_key(l: &str) -> u32 {
    let primes = l.chars().filter(|&c| c == '′').count() as u32;
    if primes > 0 {
        return primes;
    }
    l.chars().filter_map(|c| "⁰¹²³⁴⁵⁶⁷⁸⁹".chars().position(|d| d == c)).fold(0, |v, d| v * 10 + d as u32)
}

/// Prefixes in alphabetical order, with multipliers and locants: "2-chloro-3,3-dimethyl".
/// A name with its nuclide descriptors taken out, so that they weigh nothing where a name is
/// asked whether it is a compound prefix: "(⁸¹Br)bromo" → "bromo".
fn without_nuclides(name: &str) -> String {
    let mut out = String::new();
    let mut rest = name;
    while let Some(i) = rest.find('(') {
        let after = &rest[i + 1..];
        let Some(j) = after.find([')', '(']) else { break };
        out.push_str(&rest[..i]);
        if after[j..].starts_with(')') && is_nuclide_text(&after[..j].chars().collect::<Vec<char>>()) {
            rest = &after[j + 1..];
        } else {
            out.push('(');
            rest = after;
        }
    }
    out.push_str(rest);
    out
}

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
    let both: Vec<(String, Option<String>)> = groups
        .into_iter()
        .map(|(name, mut locs)| {
            // Compound prefixes go in parentheses: "(diethylamino)", "(methylsulfanyl)".
            let enclosed = name.starts_with('(') && strip_paren(&name) != name;
            // A nuclide descriptor leaves a prefix as simple as it was: "5-(⁸¹Br)bromo", not
            // "5-((⁸¹Br)bromo)" (P-82.2.1).
            let bare = without_nuclides(&name);
            let name = if !enclosed && (is_compound_prefix(&bare) || bare.contains('(') || (is_complex(&bare) && omit_locants)) { format!("({})", name) } else { name };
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
                format!("{}({})", mult_enclosed(k, &name), strip_paren(&name))
            } else {
                // "di-tert-butyl": a hyphen before an italic prefix.
                let hy = if k > 1 && (name.starts_with("tert-") || name.starts_with("sec-")) { "-" } else { "" };
                format!("{}{}{}", MULT.get(k).copied().unwrap_or(""), hy, name)
            };
            if omit_locants && locs.iter().all(|l| !is_n_loc(l)) {
                // After another prefix a multiplied hydrocarbon group is written "di(methyl)",
                // "tri(phenyl)": "hydroxydi(phenyl)acetic acid", "chlorotri(methyl)phosphanium".
                let after = (k > 1 && hydrocarbyl_word(&name)).then(|| format!("{}({})", MULT.get(k).copied().unwrap_or(""), name));
                (multiplied, after)
            } else {
                (format!("{}-{}", locs.join(","), multiplied), None)
            }
        })
        .collect();
    let parts: Vec<String> = both.iter().map(|x| x.0.clone()).collect();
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
            if let (true, Some(after)) = (k > 0, &both[k].1) {
                out.push_str(after);
                continue;
            }
            // A multiplied group can't join the one before ("(…phenyl)triphenylphosphonium").
            // "bis(…)" is enclosed already; "diphenyl" is wrapped only on carbon.
            let multiplied = MULT_COMPLEX.iter().chain(MULT.iter()).any(|m| m.len() > 1 && p.starts_with(m) && p[m.len()..].starts_with('(')) || (!wrap_multiplied && MULT.iter().any(|m| m.len() > 1 && p.starts_with(m)));
            // "cyano(sulfanylidene)methyl": "cyanosulfanyl…" would read as an NC–S– group.
            let chalcogen_after = ["sulfanyl", "selanyl", "tellanyl"].iter().any(|w| p.starts_with(w));
            let prev_open = k > 0 && !multiplied && (!ends.iter().any(|e| parts[k - 1].ends_with(e)) || chalcogen_after);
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

#[cfg(test)]
mod p41 {
    use super::Fg;

    /// The namer's order of the groups it can make the principal one (`Fg`, lowest first)
    /// keeps the P-41 order of their classes (Table 4.1, src/iupac_rules.txt).
    #[test]
    fn group_order_follows_p41() {
        let classes = crate::rules::CLASS_SENIORITY;
        let class = |name: &str| classes.iter().position(|c| *c == name).expect(name) + 1;
        let groups: [(Fg, usize); 31] = [
            (Fg::Amine, class("amines")),
            (Fg::Peroxol, class("hydroperoxides")),
            (Fg::Tellurol, class("hydroxy compounds")),
            (Fg::Selenol, class("hydroxy compounds")),
            (Fg::Thiol, class("hydroxy compounds")),
            (Fg::Alcohol, class("hydroxy compounds")),
            (Fg::Thione, class("ketones, pseudoketones and heterones")),
            (Fg::Ketone, class("ketones, pseudoketones and heterones")),
            (Fg::Aldehyde, class("aldehydes")),
            (Fg::Nitrile, class("nitriles")),
            (Fg::Hydrazide, class("hydrazides")),
            (Fg::Sulfinamide, class("amides")),
            (Fg::Sulfonamide, class("amides")),
            (Fg::Thioamide, class("amides")),
            (Fg::Amidine, class("amides")),
            (Fg::Amide, class("amides")),
            (Fg::SulfonicEster, class("esters")),
            (Fg::ThioEster, class("esters")),
            (Fg::Ester, class("esters")),
            (Fg::SulfinicAcid, class("acids")),
            (Fg::SulfonicAcid, class("acids")),
            (Fg::ImidoThioic, class("acids")),
            (Fg::Imidic, class("acids")),
            (Fg::Hydrazonic, class("acids")),
            (Fg::Peroxoic, class("acids")),
            (Fg::Dithioic, class("acids")),
            (Fg::ThioicO, class("acids")),
            (Fg::ThioicS, class("acids")),
            (Fg::Acid, class("acids")),
            (Fg::Aminium, class("cations")),
            (Fg::Olate, class("anions")),
        ];
        for w in groups.windows(2) {
            assert!(w[0].0 < w[1].0, "{:?} before {:?} in Fg", w[0].0, w[1].0);
            assert!(w[0].1 >= w[1].1, "{:?} (class {}) ranks above {:?} (class {}) in Fg but not in P-41", w[1].0, w[1].1, w[0].0, w[0].1);
        }
    }
}
