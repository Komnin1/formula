//! Atoms, nuclei and groups are counted in whole numbers from 1 on, and a place has a number that
//! the compound can have. A typed name with another number is not read: it would be drawn as a
//! compound that nobody meant.

use crate::doc::Doc;
use crate::elements;

/// The value of a raised, lowered or plain figure.
fn figure(c: char) -> Option<u32> {
    let raised = "⁰¹²³⁴⁵⁶⁷⁸⁹".chars().position(|x| x == c);
    raised.or_else(|| "₀₁₂₃₄₅₆₇₈₉".chars().position(|x| x == c)).map(|k| k as u32).or(c.to_digit(10))
}

/// The number at `i`, where one stands there, and where it ends. (A very large one stays large.)
fn number(ch: &[char], i: usize, of: impl Fn(char) -> bool) -> (Option<u32>, usize) {
    let mut n = None;
    let mut k = i;
    while let Some(v) = ch.get(k).filter(|c| of(**c)).and_then(|c| figure(*c)) {
        n = Some(n.unwrap_or(0u32).saturating_mul(10).saturating_add(v));
        k += 1;
    }
    (n, k)
}

fn raised(c: char) -> bool {
    "⁰¹²³⁴⁵⁶⁷⁸⁹".contains(c)
}

/// Whether a number may be the mass number of an element where it could be a place as well: no
/// fewer than the protons, and not many more than twice as many (⁷H, ²⁸O and ²³⁸U are within this).
fn mass_of(z: u8, mass: u32) -> bool {
    (z as u32..=3 * z as u32 + 7).contains(&mass)
}

/// Whether a name counts something by zero, a fraction or an impossible number: "(²H₀)methane",
/// "(⁵C)methane", "(…-κ⁰O)", "λ⁰-sulfane", "zinc chloride—ethanol (1/0)".
pub(crate) fn impossible(name: &str) -> bool {
    let ch: Vec<char> = name.chars().collect();
    proportion(name) || (0..ch.len()).any(|i| nuclide(&ch, i) || bound(&ch, i))
}

/// A proportion at the end, "(1/2)" or "(2:1)", that is none.
fn proportion(name: &str) -> bool {
    let Some(inner) = name.trim_end().strip_suffix(')').and_then(|n| n.rsplit_once('(')).map(|x| x.1) else { return false };
    let parts: Vec<&str> = inner.split(['/', ':']).map(str::trim).collect();
    let numbers = parts.iter().all(|p| p.starts_with(|c: char| c.is_ascii_digit()) && p.chars().all(|c| c.is_ascii_digit() || c == '.'));
    parts.len() > 1 && numbers && !parts.iter().all(|p| p.parse::<u32>().is_ok_and(|k| (1..=100).contains(&k)))
}

/// A nuclide at `i` that can't be: "⁰H", "⁵C", "²H₀".
fn nuclide(ch: &[char], i: usize) -> bool {
    if !raised(ch[i]) || i > 0 && !"([{,- ".contains(ch[i - 1]) {
        return false;
    }
    let (mass, k) = number(ch, i, raised);
    if ch.get(k) == Some(&'.') && ch.get(k + 1).is_some_and(|c| raised(*c)) {
        return true;
    }
    // ("(3-³²p)diphosphate": a small letter that stands alone is meant too.)
    let alone = !ch.get(k + 1).is_some_and(|c| c.is_alphabetic());
    let Some(first) = ch.get(k).filter(|c| c.is_ascii_uppercase() || alone && c.is_ascii_lowercase()).map(|c| c.to_ascii_uppercase()) else { return false };
    let two = ch.get(k + 1).filter(|c| c.is_ascii_lowercase()).and_then(|c| elements::by_symbol(&format!("{first}{c}")));
    let Some(z) = two.or_else(|| elements::by_symbol(&first.to_string())) else { return false };
    let (count, _) = number(ch, k + 1 + usize::from(two.is_some()), |c| !raised(c));
    // (No nucleus has fewer particles than protons, and none has more than 300. Between these the
    // printed number is taken, also where it is a slip, "(¹²⁵F)" for ¹²⁵I.)
    !mass.is_some_and(|m| (z as u32..=300).contains(&m)) || count == Some(0)
}

/// A number of bound or bridged atoms, or of bonds, at `i` that is none: "κ⁰", "η⁰", "κ¹.⁵", "λ⁰".
fn bound(ch: &[char], i: usize) -> bool {
    let most = match ch[i] {
        'κ' | 'η' | 'μ' => 99,
        'λ' => 12,
        _ => return false,
    };
    let (Some(n), k) = number(ch, i + 1, |_| true) else { return false };
    !(1..=most).contains(&n) || ch.get(k) == Some(&'.') && ch.get(k + 1).is_some_and(|c| figure(*c).is_some())
}

/// Whether a name says a place beyond all atoms of the compound, or the place 0: "(99R)-butan-2-ol",
/// "N99-methyladenine", "pyridine 0-oxide".
pub(crate) fn beyond(name: &str, d: &Doc) -> bool {
    let ch: Vec<char> = name.chars().collect();
    let most = (0..d.atoms.len()).map(|i| 1 + d.implicit_h(i).max(0) as u32).sum::<u32>();
    let mut i = 0;
    while i < ch.len() {
        let (Some(n), mut k) = number(&ch, i, |c| !raised(c)) else {
            // (The places of an atom on a hetero atom, "O⁹⁹-"; not a nuclide, "³⁵S".)
            let (small, k) = number(&ch, i, raised);
            if small.is_some_and(|n| !(1..=most).contains(&n)) && i > 0 && ch[i - 1].is_alphanumeric() && ch.get(k).is_some_and(|c| "-,".contains(*c)) {
                return true;
            }
            i = k.max(i + 1);
            continue;
        };
        let before = match i.checked_sub(1).map(|j| ch[j]) {
            None => true,
            Some(')' | ']' | '}') => ch.get(k) == Some(&'H'),
            Some('N' | 'O' | 'S' | 'P' | 'C') => i < 2 || !ch[i - 2].is_alphabetic(),
            Some(c) => "([{,-‐‑ ".contains(c),
        };
        // ("99a-", "2a¹R", "3²S": the raised number counts within a part of the compound.)
        k += usize::from(ch.get(k).is_some_and(|c| ('a'..='h').contains(c)));
        let (small, k) = number(&ch, k, raised);
        // ("N99-", "(99R)", "99,3′-", "99H-", "99λ⁵-"; not "PEG 400", "C60" or "bicyclo[1.1.0]".)
        let next_small = ch.get(k + 1).is_some_and(|c| c.is_ascii_lowercase());
        let after = ch.get(k).is_some_and(|&c| match c {
            '-' | '‐' | '‑' | ',' | '\'' | '′' | '″' | 'λ' | 'Ξ' => true,
            'r' | 's' => !ch.get(k + 1).is_some_and(|c| c.is_alphabetic()),
            // (The nuclide of "(35S)methionine", "(32P)phosphoric acid", "(75Se)selane".)
            'H' | 'P' | 'S' if elements::by_symbol(&c.to_string()).is_some_and(|z| mass_of(z, n)) => false,
            'H' | 'R' | 'S' | 'E' | 'Z' | 'M' | 'P' => !next_small,
            // ("[3(3′)Ξ]", "-1(15)-ene": the two ends of a double bond.)
            '(' => i > 0 && ch[i - 1] == '[' && ch.get(k + 1).is_some_and(|c| c.is_ascii_digit()),
            ')' => i > 1 && ch[i - 1] == '(' && ch[i - 2].is_ascii_digit(),
            _ => false,
        });
        if before && after && (!(1..=most).contains(&n) || small.is_some_and(|s| !(1..=most).contains(&s))) {
            return true;
        }
        i = k;
    }
    false
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn atoms_and_groups_are_counted_from_one_on() {
        let read = |n: &str| crate::names::typed_name(n).ok().map(|d| crate::formats::write_smiles(&d));
        for n in [
            "(²H₀)methane", "(²H0)methane", "toluene-d0", "(⁰H)ethane", "(⁵C)methane", "(⁹⁹⁹C)methane", "(9-⁰H)anthracene", "zinc chloride—ethanol (1/0)", "zinc chloride—ethanol (1/0.5)",
            "zinc chloride—ethanol (1/4294967296)", "hydrazine, sulfate (0:1)", "bis(pentane-2,4-dionato-κ⁰O)copper(II)", "Na0Cl", "CuSO4·0H2O", "(99R)-butan-2-ol",
            "N99-methyladenine", "quinolin-8-ol 99-oxide", "2-(99,3′-dimethyl[1,1′-biphenyl]-2-yl)pyridine", "(2Z,99E)-octa-2,4-diene", "sodium 5-methoxyethoxide",
            "(3⁰S,3⁴S)-3(2,4)-[1,3]dioxolana-1,5(1)-dibenzenapentaphane", "(0²S,3⁴S)-3(2,4)-[1,3]dioxolana-1,5(1)-dibenzenapentaphane", "1-thiodicarbonic O⁹⁹-acid",
            "(3⁹⁹S,3⁴S)-3(2,4)-[1,3]dioxolana-1,5(1)-dibenzenapentaphane", "[1(99)Ξ]-4-azabicyclo[8.5.1]hexadec-1(15)-ene",
            "λ⁰-sulfane", "1-methyl-1λ⁰-diphosphane", "quinolin-8-ol 0-oxide", "(0R)-butan-2-ol", "N0-methyladenine", "0H-carbazole", "0-chlorobutane", "(2,4-²H₂,¹.⁵N)pyridine",
        ] {
            assert_eq!(read(n), None, "{n}");
        }
        for n in [
            "(²H₂)methane", "toluene-d8", "(¹³C)methane", "(9-²H)anthracene", "zinc chloride—ethanol (1/2)", "hydrazine, sulfate (2:1)", "bis(pentane-2,4-dionato-κ²O)copper(II)",
            "CuSO4·5H2O", "calcium sulfate hemihydrate", "(3R)-butan-2-ol", "N6-methyladenine", "quinolin-8-ol 1-oxide", "sodium 2-methoxyethoxide", "bicyclo[1.1.0]butane",
            "tetrakis(triphenylphosphane)palladium(0)", "18-crown-6", "N¹-ethylpropane-1,3-diamine", "(¹H)ethane", "(⁸¹Br)bromobenzene", "λ⁶-sulfane",
            "(³⁵S)sulfane", "(35S)sulfane", "(³²P)phosphane", "(32P)phosphane", "(⁷⁵Se)selane", "(75Se)selane", "[35S]methionine", "[18F]fluorobenzene", "(¹²⁵F)fluorobenzene",
            "(3²S,3⁴S)-3(2,4)-[1,3]dioxolana-1,5(1)-dibenzenapentaphane", "1-thiodicarbonic O¹-acid", "[⁷⁵Se]selenourea",
            "[1(15)Ξ]-4-azabicyclo[8.5.1]hexadec-1(15)-ene", "pyrimidin-2(1H)-one", "benzaldehyde (12a)",
            "tricyclo[5.2.1.0²,⁶]decane", "6,6-dimethyl-3-azabicyclo[3.1.0]hexane", "9-pentyl-9H-carbazole",
        ] {
            assert!(read(n).is_some(), "{n}");
        }
    }

    #[test]
    fn numbers_of_codes_are_in_range() {
        for s in ["[Pb+4294967296]", "[Ba+1000]", "[99999CH4]", "[13C2]", "[CH4294967297]"] {
            assert!(crate::formats::parse_smiles(s).is_err(), "{s}");
        }
        for s in ["[Pb+2]", "[13CH4]", "[2H]O[2H]", "[238U]", "[CH3:1]C", "[1*]C", "[CH0]", "[C@@H](F)(Cl)Br", "[0CH4]"] {
            assert!(crate::formats::parse_smiles(s).is_ok(), "{s}");
        }
    }
}
