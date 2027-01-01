//! Complex ions and their salts as textbooks name them: "tetraamminecopper(II) sulfate", "sodium
//! tetrahydroxoaluminate", "potassium hexachloroplatinate(IV)", "tris(ethylenediamine)cobalt(III)
//! chloride", and the same in Russian. Ligands may have their older names, and the oxidation
//! state may be left out where the metal and the number of its ligands allow only one.

use crate::elements::ELEMENTS;

/// A ligand: its English and its Russian names (the first is the recommended one), how it is
/// drawn on the metal ("*" closes a ring on it), its charge, and the atoms that hold it.
type Ligand = (&'static str, &'static str, &'static str, i32, usize);

const LIGANDS: [Ligand; 19] = [
    ("aqua;aquo", "аква;акво", "[OH2]", 0, 1),
    ("ammine;ammino", "аммин;аммино", "[NH3]", 0, 1),
    ("carbonyl", "карбонил", "C#O", 0, 1),
    ("nitrosyl", "нитрозил", "N=O", 0, 1),
    ("hydroxido;hydroxo;hydroxy", "гидроксидо;гидроксо;гидрокси", "O", -1, 1),
    ("fluorido;fluoro", "фторидо;фторо;фтор", "F", -1, 1),
    ("chlorido;chloro", "хлоридо;хлоро;хлор", "Cl", -1, 1),
    ("bromido;bromo", "бромидо;бромо;бром", "Br", -1, 1),
    ("iodido;iodo", "иодидо;иодо;иод", "I", -1, 1),
    ("cyanido;cyano", "цианидо;циано;циан", "C#N", -1, 1),
    ("nitrito-κn;nitro", "нитрито-κN;нитро", "[N+](=O)[O-]", -1, 1),
    ("oxalato;ethanedioato", "оксалато;этандиоато", "OC(=O)C(=O)O*", -2, 2),
    ("ethane-1,2-diamine;1,2-ethanediamine;ethylenediamine", "этан-1,2-диамин;этилендиамин", "[NH2]CC[NH2]*", 0, 2),
    ("2,2'-bipyridine;2,2′-bipyridine;2,2'-bipyridyl;2,2′-bipyridyl;2,2'-bipyridinyl;2,2′-bipyridinyl;[2,2']bipyridine;[2,2′]bipyridine;[2,2']bipyridinyl;[2,2′]bipyridinyl;[2,2']bipyridyl;[2,2′]bipyridyl;2,2'-dipyridyl;2,2′-dipyridyl;bipyridine;bipyridyl", "2,2′-бипиридин;2,2'-бипиридин;2,2′-бипиридил;2,2'-бипиридил;2,2′-дипиридил;бипиридин;бипиридил;дипиридил", "N1=CC=CC=C1C1=CC=CC=N1*", 0, 2),
    ("1,10-phenanthroline;phenanthroline;o-phenanthroline", "1,10-фенантролин;фенантролин;о-фенантролин", "N1=CC=CC2=C1C1=N*C=CC=C1C=C2", 0, 2),
    ("pyridine", "пиридин", "N1=CC=CC=C1", 0, 1),
    ("acetonitrile", "ацетонитрил", "N#CC", 0, 1),
    ("benzonitrile", "бензонитрил", "N#CC1=CC=CC=C1", 0, 1),
    ("triphenylphosphane;triphenylphosphine", "трифенилфосфан;трифенилфосфин", "P(C1=CC=CC=C1)(C1=CC=CC=C1)C1=CC=CC=C1", 0, 1),
];

/// English and Russian multipliers, those for names in brackets after the simple ones.
const MANY: [(&str, &str, usize); 13] = [
    ("di", "ди", 2), ("tri", "три", 3), ("tetra", "тетра", 4), ("penta", "пента", 5), ("hexa", "гекса", 6), ("hepta", "гепта", 7), ("octa", "окта", 8),
    ("bis", "бис", 2), ("tris", "трис", 3), ("tetrakis", "тетракис", 4), ("pentakis", "пентакис", 5), ("hexakis", "гексакис", 6), ("mono", "моно", 1),
];

/// Where the bracket ends that the text begins with.
fn closing(text: &str) -> Option<usize> {
    let mut depth = 0;
    text.char_indices().find_map(|(k, c)| {
        depth += i32::from("([{".contains(c)) - i32::from(")]}".contains(c));
        (depth == 0).then_some(k)
    })
}

/// The ligands in the order of the name: which one and how many.
fn ligands(text: &str, russian: bool) -> Option<Vec<(usize, usize)>> {
    if text.is_empty() {
        return Some(Vec::new());
    }
    let ammine = if russian { "ммин" } else { "mmin" };
    let starts = MANY.iter().rev().filter_map(|m| {
        let word = if russian { m.1 } else { m.0 };
        let rest = text.strip_prefix(word)?;
        // "hexamminecobalt": one "a" for two.
        let shared = word.ends_with(['a', 'а']) && rest.starts_with(ammine);
        Some((m.2, if shared { &text[word.len() - if russian { 2 } else { 1 }..] } else { rest }))
    });
    for (n, rest) in starts.chain([(1, text)]) {
        let named = |l: &Ligand| if russian { l.1 } else { l.0 }.split(';');
        let mut found: Vec<(usize, &str)> = Vec::new();
        if let Some(inside) = rest.strip_prefix(['(', '[']) {
            let Some(end) = closing(rest) else { continue };
            let word = &inside[..end - 1];
            found.extend(LIGANDS.iter().position(|l| named(l).any(|w| w == word)).map(|k| (k, &rest[end + 1..])));
        } else {
            found.extend(LIGANDS.iter().enumerate().flat_map(|(k, l)| named(l).filter_map(move |w| rest.strip_prefix(w).map(|r| (k, r)))));
            found.sort_by_key(|f| f.1.len());
        }
        for (k, after) in found {
            if let Some(mut more) = ligands(after, russian) {
                more.insert(0, (k, n));
                return Some(more);
            }
        }
    }
    None
}

/// The words for a metal in a complex: alone and as an anion.
fn metals() -> impl Iterator<Item = (u8, String, String)> {
    (1..ELEMENTS.len() as u8).filter(|&z| crate::complex::is_metal(z) || matches!(z, 4 | 12 | 13 | 20 | 50 | 51 | 82)).map(|z| {
        let anion = match z {
            13 => "aluminate".to_string(),
            50 => "stannate".to_string(),
            51 => "antimonate".to_string(),
            82 => "plumbate".to_string(),
            _ => crate::complex::metal_word(z, true),
        };
        (z, ELEMENTS[z as usize].name.to_lowercase(), anion)
    })
}

/// How many ligands of one kind the complex has.
fn count(set: &[(usize, usize)], ligand: &str) -> usize {
    set.iter().filter(|&&(k, _)| LIGANDS[k].0.starts_with(ligand)).map(|x| x.1).sum()
}

/// The oxidation state that goes without saying.
fn usual_state(z: u8, set: &[(usize, usize)]) -> Option<i32> {
    let atoms: usize = set.iter().map(|&(k, n)| n * LIGANDS[k].4).sum();
    // A complex of carbon monoxide or of a phosphane is a neutral molecule, whatever else the
    // metal has: "tricarbonyltris(pyridine)chromium", "chlorotris(triphenylphosphine)copper".
    // (With neutral ligands alone: the metals from vanadium to nickel and below them, for
    // "tetrakis(triphenylphosphine)silver" is an ion.)
    if ["carbonyl", "nitrosyl", "triphenylphosphane"].iter().any(|l| count(set, l) > 0) {
        let given: i32 = set.iter().map(|&(k, n)| LIGANDS[k].3 * n as i32).sum();
        return (given < 0 || matches!(z, 23..=28 | 41..=46 | 73..=78)).then_some(-given);
    }
    // "tetrakis(acetonitrile)copper hexafluorophosphate" is the copper(I) compound.
    if z == 29 && set.iter().all(|&(k, _)| LIGANDS[k].0.ends_with("nitrile")) {
        return Some(1);
    }
    // Copper(I) and copper(II) both have four cyanides, and nickel(IV) has six fluorides.
    if z == 29 && count(set, "cyanido") > 0 || z == 28 && count(set, "fluorido") == 6 {
        return None;
    }
    Some(match (z, atoms) {
        (13, _) | (24, 6) | (79, 4) => 3,
        (4 | 12 | 20 | 30 | 48, _) | (28, 4 | 6) | (29, 4) | (46 | 78, 4) | (80, 4) => 2,
        (46 | 78, 6) | (50 | 82, 6) => 4,
        (47, 2) | (79, 2) => 1,
        (51, 6) => 5,
        _ => return None,
    })
}

/// A complex with ligands of the list.
struct Complex {
    metal: u8,
    ligands: Vec<(usize, usize)>,
    charge: i32,
}

impl Complex {
    /// How many atoms hold the metal.
    fn held(&self) -> usize {
        self.ligands.iter().map(|&(k, n)| n * LIGANDS[k].4).sum()
    }

    fn state(&self) -> i32 {
        self.charge - self.ligands.iter().map(|&(k, n)| LIGANDS[k].3 * n as i32).sum::<i32>()
    }

    /// The drawing as SMILES, with `more` anions on the metal. No ligand has a charge.
    fn smiles(&self, more: &[&str]) -> Option<String> {
        // (Ring numbers from 20 on: the ligands use the small ones.)
        let mut rings = String::new();
        let mut arms = Vec::new();
        for &(k, n) in &self.ligands {
            for _ in 0..n {
                let mark = format!("%{}", 20 + rings.len() / 3);
                if LIGANDS[k].2.contains('*') {
                    rings.push_str(&mark);
                }
                arms.push(LIGANDS[k].2.replace('*', &mark));
            }
        }
        arms.extend(more.iter().map(|m| m.to_string()));
        let last = arms.pop()?;
        let sign = match self.charge - more.len() as i32 {
            0 => String::new(),
            q => format!("{q:+}"),
        };
        let arms: String = arms.iter().map(|a| format!("({a})")).collect();
        Some(format!("[{}{sign}]{rings}{arms}{last}", ELEMENTS[self.metal as usize].sym))
    }
}

/// The complex that a word names. None: a ligand is not in the list. Some(None): the name says
/// too little, or what cannot be.
fn complex(word: &str) -> Option<Option<Complex>> {
    let (body, tail) = match word.strip_suffix(')').and_then(|w| w.rfind('(')) {
        Some(k) if word[k + 1..].chars().all(|c| "0ivIV+-−123456789)".contains(c)) => (&word[..k], Some(&word[k + 1..word.len() - 1])),
        _ => (word, None),
    };
    let (metal, ligands, anionic) = metals().find_map(|(z, plain, anion)| {
        let names = [(plain.as_str(), false), (anion.as_str(), true), (if z == 13 { "aluminum" } else { "" }, false)];
        names.iter().filter(|n| !n.0.is_empty()).find_map(|&(w, a)| Some((z, ligands(body.strip_suffix(w)?, false).filter(|s| !s.is_empty())?, a)))
    })?;
    let given: i32 = ligands.iter().map(|&(k, n)| LIGANDS[k].3 * n as i32).sum();
    let state = |t: &str| ["0", "i", "ii", "iii", "iv", "v", "vi", "vii", "viii"].iter().position(|r| r.eq_ignore_ascii_case(t)).map(|q| q as i32);
    // "pentacyanonitrosylferrate(II)": older names count the nitrosyl as a cation.
    let nitroprusside = metal == 26 && ligands.len() == 2 && count(&ligands, "cyanido") == 5 && count(&ligands, "nitrosyl") == 1;
    // (Whether it is one in another complex, "pentaamminenitrosylcobalt(III)", the name does not
    // say.)
    let nitrosyl = count(&ligands, "nitrosyl") > 0 && !ligands.iter().all(|&(k, _)| ["carbonyl", "nitrosyl", "triphenylphosphane;triphenylphosphine"].contains(&LIGANDS[k].0));
    let charge = match tail {
        _ if nitroprusside && matches!(tail, None | Some("ii")) => Some(-2),
        _ if nitrosyl && !nitroprusside && !tail.is_some_and(|t| t.ends_with(['+', '-', '−'])) => None,
        Some(t) => state(t).map(|q| q + given).or_else(|| {
            let number = |d: &str| if d.is_empty() { Some(1) } else { d.parse::<i32>().ok() };
            t.strip_suffix('+').and_then(number).or_else(|| t.strip_suffix(['-', '−']).and_then(number).map(|n| -n))
        }),
        None => usual_state(metal, &ligands).map(|q| q + given),
    };
    Some(charge.filter(|q| anionic == (*q < 0)).map(|charge| Complex { metal, ligands, charge }).filter(|c| c.held() <= 9))
}

/// The anions that a metal binds, and how they are drawn on it.
const BOUND: [(&str, &str); 6] = [("fluoride", "F"), ("chloride", "Cl"), ("bromide", "Br"), ("iodide", "I"), ("hydroxide", "O"), ("acetate", "OC(C)=O")];

/// Whether the anions that are a word of their own are on the metal: two chlorides take the free
/// places of palladium in "bis(triphenylphosphine)palladium(II) dichloride", and none is free in
/// "tetraamminepalladium(II) chloride". None where neither fits: "pentaamminecobalt(III)
/// chloride" does not say which chloride is where.
fn on_metal(c: &Complex, anion: Option<&str>, many: usize) -> Option<bool> {
    let places: &[usize] = match (c.metal, c.state()) {
        (79, 1) => &[2],
        (29 | 47, 1) | (80, 2) => &[2, 4],
        (4 | 46 | 78, 2) | (45 | 77, 1) | (79, 3) => &[4],
        (27..=30 | 48, 2) => &[4, 6],
        _ => &[6],
    };
    let binds = anion.is_some_and(|a| BOUND.iter().any(|b| b.0 == a));
    let only = |names: &[&str]| c.ligands.iter().all(|&(k, _)| names.iter().any(|n| LIGANDS[k].0.starts_with(n)));
    let phosphane = count(&c.ligands, "triphenylphosphane") > 0;
    // Cobalt(II), nickel(II) and copper(II) with four atoms take two chlorides more, unless they
    // are those of ammonia or of ethane-1,2-diamine; copper(I) with two phosphanes takes one.
    let free = binds && c.held() == 4 && matches!((c.metal, c.state()), (27..=29, 2)) && !only(&["ammine", "ethane-1,2-diamine"]) && !(c.metal == 29 && only(&["aqua"]))
        || phosphane && c.held() == 2 && matches!(c.metal, 29 | 47);
    if places.contains(&c.held()) && !free {
        return Some(false);
    }
    let all = c.held() + many;
    (binds && (places.contains(&all) || c.metal == 44 && phosphane && all == 5)).then_some(true)
}

/// The ions that stand beside a complex.
const OTHERS: [(&str, &str, i32); 41] = [
    ("lithium", "[Li+]", 1), ("sodium", "[Na+]", 1), ("potassium", "[K+]", 1), ("rubidium", "[Rb+]", 1), ("caesium", "[Cs+]", 1), ("cesium", "[Cs+]", 1), ("silver", "[Ag+]", 1),
    ("ammonium", "[NH4+]", 1), ("tetramethylammonium", "C[N+](C)(C)C", 1), ("tetraethylammonium", "CC[N+](CC)(CC)CC", 1), ("tetrabutylammonium", "CCCC[N+](CCCC)(CCCC)CCCC", 1),
    ("magnesium", "[Mg+2]", 2), ("calcium", "[Ca+2]", 2), ("strontium", "[Sr+2]", 2), ("barium", "[Ba+2]", 2), ("zinc", "[Zn+2]", 2), ("copper(ii)", "[Cu+2]", 2), ("iron(ii)", "[Fe+2]", 2), ("iron(iii)", "[Fe+3]", 3),
    ("fluoride", "[F-]", -1), ("chloride", "[Cl-]", -1), ("bromide", "[Br-]", -1), ("iodide", "[I-]", -1), ("hydroxide", "[OH-]", -1), ("nitrate", "[O-][N+](=O)[O-]", -1), ("nitrite", "[O-]N=O", -1),
    ("perchlorate", "[O-]Cl(=O)(=O)=O", -1), ("tetrafluoroborate", "F[B-](F)(F)F", -1), ("hexafluorophosphate", "F[P-](F)(F)(F)(F)F", -1), ("tetraphenylborate", "c1ccccc1[B-](c1ccccc1)(c1ccccc1)c1ccccc1", -1),
    ("acetate", "CC(=O)[O-]", -1), ("triflate", "FC(F)(F)S(=O)(=O)[O-]", -1), ("thiocyanate", "[S-]C#N", -1), ("hydrogensulfate", "OS(=O)(=O)[O-]", -1),
    ("sulfate", "[O-]S(=O)(=O)[O-]", -2), ("carbonate", "[O-]C(=O)[O-]", -2), ("oxalate", "[O-]C(=O)C(=O)[O-]", -2), ("chromate", "[O-][Cr](=O)(=O)[O-]", -2), ("dichromate", "[O-][Cr](=O)(=O)O[Cr](=O)(=O)[O-]", -2), ("sulfide", "[S-2]", -2),
    ("phosphate", "[O-]P(=O)([O-])[O-]", -3),
];

/// An ion that is none of the list, from its salt with sodium or chloride: its charge, and its
/// number where the word says one, "tris(benzoate)".
fn other_ion(word: &str, sign: i32) -> Option<(String, i32, Option<usize>)> {
    if let Some(x) = other_ion_alone(word, sign) {
        return Some((x.0, x.1, None));
    }
    MANY.iter().find_map(|m| {
        let one = word.strip_prefix(m.0)?;
        let one = [('(', ')'), ('[', ']'), ('{', '}')].iter().find_map(|(a, b)| one.strip_prefix(*a)?.strip_suffix(*b)).unwrap_or(one);
        other_ion_alone(one, sign).map(|x| (x.0, x.1, Some(m.2)))
    })
}

fn other_ion_alone(word: &str, sign: i32) -> Option<(String, i32)> {
    let bare = word.trim_end_matches([')', ']', '}']);
    let ends: &[&str] = if sign > 0 { &["ium"] } else { &["ate", "ide"] };
    if crate::smallacids::off() || !ends.iter().any(|e| bare.ends_with(e)) {
        return None;
    }
    let (salt, other) = if sign > 0 { (format!("{word} chloride"), 17) } else { (format!("sodium {word}"), 11) };
    let d = crate::formats::expand_labels(&crate::names::name_to_structure(&salt)?);
    let parts: Vec<Vec<usize>> = d.fragments().into_iter().filter(|f| !(f.len() == 1 && d.atoms[f[0]].el == other)).collect();
    let [part] = &parts[..] else { return None };
    let ion = d.extract(&crate::doc::Selection { atoms: part.iter().copied().collect(), ..Default::default() });
    let charge: i32 = ion.atoms.iter().map(|a| a.charge as i32).sum();
    (charge * sign > 0).then(|| (crate::formats::write_smiles_stereo(&ion), charge.abs()))
}

/// A complex ion with anions of two kinds beside it, one of each or as many as their numbers say:
/// "hexaamminecobalt(III) benzoate dichloride", "hexaamminecobalt(III) chloride sulfate".
fn two_anions(front: &str, back: &str) -> Option<String> {
    let words = crate::phosphorus::split_words(back);
    let [a, b] = words[..] else { return None };
    let c = complex(front)?.filter(|c| c.charge > 1)?;
    let mut out = vec![c.smiles(&[])?];
    let mut given = 0;
    for w in [a, b] {
        let (ion, q, n) = match listed_ion(w, -1) {
            Some((o, n)) => {
                let n = n.unwrap_or(1);
                // (None of them may be on the metal.)
                if on_metal(&c, Some(o.0), n)? {
                    return None;
                }
                (o.1.to_string(), -o.2, n)
            }
            None => other_ion(w, -1).map(|x| (x.0, x.1, x.2.unwrap_or(1)))?,
        };
        given += q * n as i32;
        out.extend(std::iter::repeat_n(ion, n));
    }
    (given == c.charge && a != b).then(|| out.join("."))
}

/// One of the ions of the list, with its number: "disodium", "bis(tetrafluoroborate)".
fn listed_ion(word: &str, sign: i32) -> Option<(&'static (&'static str, &'static str, i32), Option<usize>)> {
    let listed = |w: &str| OTHERS.iter().find(|o| o.0 == w && o.2 * sign > 0);
    let bare = |w: &str| listed(w.trim_start_matches('(').trim_end_matches(')'));
    // ("disulfate" and "diphosphate" are other anions, not two of one.)
    let of_two = ["sulfate", "phosphate", "sulfide", "carbonate", "chromate"].iter().any(|a| word.strip_prefix("di").or(word.strip_prefix("tri")).or(word.strip_prefix("tetra")) == Some(a));
    listed(word).map(|o| (o, None)).or_else(|| MANY.iter().filter(|_| !of_two).find_map(|m| Some((bare(word.strip_prefix(m.0)?)?, Some(m.2)))))
}

/// The structure for the name of a complex or of its salt, given in small letters.
pub(crate) fn read(low: &str) -> Option<String> {
    // "… trihydrate": water stands beside the salt.
    if let Some((salt, water)) = low.rsplit_once(' ').and_then(|(s, w)| Some((s, w.strip_suffix("hydrate")?))) {
        let n = if water.is_empty() { 1 } else { MANY.iter().find(|m| m.0 == water)?.2 };
        return read(salt).filter(|_| salt.contains(' ')).map(|s| s + &".O".repeat(n));
    }
    let Some((front, back)) = low.split_once(' ') else {
        return complex(low)?.filter(|c| c.held() > 1)?.smiles(&[]);
    };
    if back.contains(' ') {
        return two_anions(front, back);
    }
    let (cation, anion) = (listed_ion(front, 1), listed_ion(back, -1));
    if cation.is_some() && anion.is_some() {
        return None;
    }
    let name = anion.map(|a| a.0.0);
    // A complex as SMILES, with its charge; as a cation also as a complex of the list.
    let ion = |word: &str, sign: i32| -> Option<(String, i32, Option<Complex>)> {
        if let Some(c) = complex(word) {
            return c.filter(|c| c.charge * sign > 0).and_then(|c| Some((c.smiles(&[]).unwrap_or_default(), c.charge.abs(), Some(c))));
        }
        // A complex that Formula reads by its own name, "bis(η⁵-cyclopentadienyl)iron(1+)". With
        // the oxidation state alone it is not known what is on the metal.
        let free = ["perchlorate", "tetrafluoroborate", "hexafluorophosphate", "tetraphenylborate", "triflate"];
        if sign > 0 && !word.ends_with("+)") && (word.contains("pentadienyl") || !name.is_some_and(|a| free.contains(&a))) {
            return None;
        }
        let smi = crate::complex::read(word)?;
        let charge: i32 = crate::formats::parse_smiles(&smi).ok()?.atoms.iter().map(|a| a.charge as i32).sum();
        (charge * sign > 0).then_some((smi, charge.abs(), None))
    };
    // (Another ion, where the one beside it is a complex: "N,N,N-tributylbutan-1-aminium
    // tetrachloridoaurate(III)".)
    let (front, p, held, back, q, said) = {
        let first = match cation {
            Some((o, _)) => Some((o.1.to_string(), o.2, None)),
            None => ion(front, 1),
        };
        let second = match anion {
            Some((o, _)) => Some((o.1.to_string(), -o.2, None)),
            None if first.is_some() || front.trim_end_matches([')', ']', '}']).ends_with("ium") => ion(back, -1),
            None => None,
        };
        match (first, second) {
            (Some(a), Some(b)) => (a.0, a.1, a.2, b.0, b.1, [None, None]),
            (Some(a), None) if cation.is_none() => {
                let b = other_ion(back, -1)?;
                (a.0, a.1, a.2, b.0, b.1, [None, b.2])
            }
            (None, Some(b)) if anion.is_none() => {
                let a = other_ion(front, 1)?;
                (a.0, a.1, None, b.0, b.1, [a.2, None])
            }
            _ => return None,
        }
    };
    let common = (1..=p.min(q)).rev().find(|k| p % k == 0 && q % k == 0)?;
    let (n, m) = ((q / common) as usize, (p / common) as usize);
    // A number in the name has to be the one the charges ask for.
    if cation.and_then(|c| c.1).or(said[0]).is_some_and(|x| x != n) || anion.and_then(|a| a.1).or(said[1]).is_some_and(|x| x != m) {
        return None;
    }
    if let Some(c) = held {
        if on_metal(&c, name, m)? {
            let arm = BOUND.iter().find(|b| Some(b.0) == name)?.1;
            return c.smiles(&vec![arm; m]);
        }
    }
    Some(std::iter::repeat_n(front, n).chain(std::iter::repeat_n(back, m)).collect::<Vec<_>>().join("."))
}

/// The English name of a complex named in Russian: "тетрахлороплатинат(II)", with the metal in
/// the genitive "гексаамминкобальта(III)". `metal` is the list of the elements' Russian words.
pub(crate) fn from_russian(word: &str, genitive: bool, metal: &[(&str, &str, &str, &str)]) -> Option<String> {
    let (body, state) = match word.strip_suffix(')').and_then(|w| w.rfind('(')) {
        Some(k) if word[k + 1..].chars().all(|c| "0IV+-−123456789)".contains(c)) => word.split_at(k),
        _ => (word, ""),
    };
    for (z, plain, anion) in metals() {
        let Some(e) = metal.iter().find(|e| ELEMENTS[z as usize].name.eq_ignore_ascii_case(e.0)) else { continue };
        for (ru, en) in if genitive { [(e.2, &plain), ("", &plain)] } else { [(e.1, &plain), (e.3, &anion)] } {
            let Some(set) = body.strip_suffix(ru).filter(|b| !ru.is_empty() && !b.is_empty()).and_then(|b| ligands(b, true)) else { continue };
            let mut out = String::new();
            for (k, n) in set {
                let name = LIGANDS[k].0.split(';').next()?;
                let many = MANY.iter().find(|m| m.2 == n && m.0.ends_with('s') == (LIGANDS[k].4 > 1)).map_or("", |m| m.0);
                out.push_str(&if name.contains(['-', ',']) || name.starts_with("tri") || name == "pyridine" { format!("{many}({name})") } else if n == 1 { name.to_string() } else { format!("{many}{name}") });
            }
            return Some(format!("{out}{en}{}", state.to_lowercase()));
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn complexes_and_their_salts_are_read() {
        for (name, smiles) in [
            ("tetraamminezinc(ii) chloride", "[Zn+2]([NH3])([NH3])([NH3])[NH3].[Cl-].[Cl-]"),
            ("tricarbonyltris(pyridine)molybdenum", "[Mo](C#O)(C#O)(C#O)(N1=CC=CC=C1)(N1=CC=CC=C1)N1=CC=CC=C1"),
            ("iodotris(triphenylphosphine)copper", "[Cu](I)(P(C1=CC=CC=C1)(C1=CC=CC=C1)C1=CC=CC=C1)(P(C1=CC=CC=C1)(C1=CC=CC=C1)C1=CC=CC=C1)P(C1=CC=CC=C1)(C1=CC=CC=C1)C1=CC=CC=C1"),
            ("tetrakis(acetonitrile)copper tetrafluoroborate", "[Cu+1](N#CC)(N#CC)(N#CC)N#CC.F[B-](F)(F)F"),
            ("hexaammineplatinum(iv) dichromate", "[Pt+4]([NH3])([NH3])([NH3])([NH3])([NH3])[NH3].[O-][Cr](=O)(=O)O[Cr](=O)(=O)[O-].[O-][Cr](=O)(=O)O[Cr](=O)(=O)[O-]"),
            ("hexamminenickel(ii) bromide", "[Ni+2]([NH3])([NH3])([NH3])([NH3])([NH3])[NH3].[Br-].[Br-]"),
            ("sodium tetrahydroxozincate", "[Na+].[Na+].[Zn-2](O)(O)(O)O"),
            ("potassium tetrabromoplatinate(ii)", "[K+].[K+].[Pt-2](Br)(Br)(Br)Br"),
            ("dipotassium tetrabromidoplatinate(ii)", "[K+].[K+].[Pt-2](Br)(Br)(Br)Br"),
            ("pentaamminebromocobalt(iii) nitrate", "[Co+2]([NH3])([NH3])([NH3])([NH3])([NH3])Br.[O-][N+](=O)[O-].[O-][N+](=O)[O-]"),
            ("sodium tetrachlorocuprate(ii) dihydrate", "[Na+].[Na+].[Cu-2](Cl)(Cl)(Cl)Cl.O.O"),
            ("dicarbonylbis(triphenylphosphine)nickel", "[Ni](C#O)(C#O)(P(C1=CC=CC=C1)(C1=CC=CC=C1)C1=CC=CC=C1)P(C1=CC=CC=C1)(C1=CC=CC=C1)C1=CC=CC=C1"),
            ("dibromobis(pyridine)palladium(ii)", "[Pd](Br)(Br)(N1=CC=CC=C1)N1=CC=CC=C1"),
            ("sodium pentacyanonitrosylferrate(ii)", "[Na+].[Na+].[Fe-2](C#N)(C#N)(C#N)(C#N)(C#N)N=O"),
            ("sodium pentacyanonitrosylferrate(iii)", "[Na+].[Na+].[Fe-2](C#N)(C#N)(C#N)(C#N)(C#N)N=O"),
            ("tetrakis(triphenylphosphine)platinum", "[Pt](P(C1=CC=CC=C1)(C1=CC=CC=C1)C1=CC=CC=C1)(P(C1=CC=CC=C1)(C1=CC=CC=C1)C1=CC=CC=C1)(P(C1=CC=CC=C1)(C1=CC=CC=C1)C1=CC=CC=C1)P(C1=CC=CC=C1)(C1=CC=CC=C1)C1=CC=CC=C1"),
            ("barium trioxalatochromate(iii)", "[Ba+2].[Ba+2].[Ba+2].[Cr-3]%20%21%22(OC(=O)C(=O)O%20)(OC(=O)C(=O)O%21)OC(=O)C(=O)O%22.[Cr-3]%20%21%22(OC(=O)C(=O)O%20)(OC(=O)C(=O)O%21)OC(=O)C(=O)O%22"),
        ] {
            assert_eq!(read(name).as_deref(), Some(smiles), "{name}");
            crate::formats::parse_smiles(smiles).unwrap();
        }
        // The anions take the free places of the metal, or all are taken.
        for (name, smiles) in [
            ("bis(triphenylphosphine)palladium(ii) dibromide", "[Pd](P(C1=CC=CC=C1)(C1=CC=CC=C1)C1=CC=CC=C1)(P(C1=CC=CC=C1)(C1=CC=CC=C1)C1=CC=CC=C1)(Br)Br"),
            ("bis(acetonitrile)palladium(ii) chloride", "[Pd](N#CC)(N#CC)(Cl)Cl"),
            ("(2,2'-bipyridine)platinum(ii) chloride", "[Pt]%20(N1=CC=CC=C1C1=CC=CC=N1%20)(Cl)Cl"),
            ("(triphenylphosphine)gold(i) chloride", "[Au](P(C1=CC=CC=C1)(C1=CC=CC=C1)C1=CC=CC=C1)Cl"),
            ("tetrakis(pyridine)nickel(ii) bromide", "[Ni](N1=CC=CC=C1)(N1=CC=CC=C1)(N1=CC=CC=C1)(N1=CC=CC=C1)(Br)Br"),
            ("tetraamminepalladium(ii) bromide", "[Pd+2]([NH3])([NH3])([NH3])[NH3].[Br-].[Br-]"),
            ("diamminesilver(i) bromide", "[Ag+1]([NH3])[NH3].[Br-]"),
            ("tetrakis(acetonitrile)copper(i) perchlorate", "[Cu+1](N#CC)(N#CC)(N#CC)N#CC.[O-]Cl(=O)(=O)=O"),
        ] {
            assert_eq!(read(name).as_deref(), Some(smiles), "{name}");
            crate::formats::parse_smiles(smiles).unwrap();
        }
        // A count that the charges do not allow, a state that is not known, a metal without ligands,
        // and an anion that is on the metal or beside it.
        for name in ["tripotassium tetrabromidoplatinate(ii)", "potassium hexacyanoferrate", "hexaamminecobalt chloride", "potassium tetracyanocuprate", "potassium hexafluoronickelate", "tetrakis(triphenylphosphine)silver", "copper(ii) chloride", "chlorobenzene", "pentaamminecobalt(iii) chloride", "(η⁶-benzene)ruthenium(ii) dichloride", "bis(η⁵-cyclopentadienyl)cobalt(iii) chloride"] {
            assert_eq!(read(name), None, "{name}");
        }
    }

    #[test]
    fn russian_complexes_are_read() {
        let metals = [("zinc", "цинк", "цинка", "цинкат"), ("cobalt", "кобальт", "кобальта", "кобальтат"), ("osmium", "осмий", "осмия", "осмат")];
        for (word, genitive, english) in [
            ("тетрамминцинка", true, "tetraamminezinc"),
            ("тетрагидроксоцинкат", false, "tetrahydroxidozincate"),
            ("гексанитрокобальтат(III)", false, "hexa(nitrito-κn)cobaltate(iii)"),
            ("трис(этилендиамин)кобальта(III)", true, "tris(ethane-1,2-diamine)cobalt(iii)"),
            ("гексахлоросмат(IV)", false, "hexachloridoosmate(iv)"),
        ] {
            assert_eq!(from_russian(word, genitive, &metals).as_deref(), Some(english), "{word}");
        }
    }
}
