//! Inorganic compounds: the usual names of common acids, oxides, halides and hydrides, drawn
//! as structures, and names for formulae written as text ("H2SO4", "K2SO4", "Ca(OH)2",
//! "CuSO4·5H2O", "N2O5", "C2H6").

/// Structures of common inorganic compounds, by their usual names (IUPAC recommendations of
/// 2005 where they keep the traditional names). Added to the built-in list of names.
pub const NAMES: &[(&str, &str)] = &[
    // Oxoacids of sulfur.
    ("sulfuric acid", "OS(=O)(=O)O"),
    ("sulfurous acid", "OS(O)=O"),
    ("thiosulfuric acid", "OS(=O)(=S)O"),
    ("disulfuric acid", "OS(=O)(=O)OS(=O)(=O)O"),
    ("peroxymonosulfuric acid", "OOS(=O)(=O)O"),
    ("peroxydisulfuric acid", "OS(=O)(=O)OOS(=O)(=O)O"),
    ("dithionous acid", "OS(=O)S(=O)O"),
    ("dithionic acid", "OS(=O)(=O)S(=O)(=O)O"),
    ("trithionic acid", "OS(=O)(=O)SS(=O)(=O)O"),
    ("tetrathionic acid", "OS(=O)(=O)SSS(=O)(=O)O"),
    ("pentathionic acid", "OS(=O)(=O)SSSS(=O)(=O)O"),
    ("disulfurous acid", "OS(=O)S(=O)(=O)O"),
    // Nitrogen.
    ("nitric acid", "O[N+](=O)[O-]"),
    ("nitrous acid", "ON=O"),
    ("hydrazoic acid", "N=[N+]=[N-]"),
    ("hydrazine", "NN"),
    ("hydroxylamine", "NO"),
    ("nitrous oxide", "[N-]=[N+]=O"),
    ("dinitrogen tetraoxide", "[O-][N+](=O)[N+]([O-])=O"),
    ("dinitrogen pentaoxide", "[O-][N+](=O)O[N+]([O-])=O"),
    // Phosphorus and arsenic.
    ("phosphoric acid", "OP(=O)(O)O"),
    ("phosphonic acid", "O[PH](=O)O"),
    ("phosphorous acid", "OP(O)O"),
    ("phosphinic acid", "O[PH2]=O"),
    ("diphosphoric acid", "OP(=O)(O)OP(=O)(O)O"),
    ("arsenic acid", "O[As](=O)(O)O"),
    ("arsenous acid", "O[As](O)O"),
    ("phosphine", "P"),
    ("arsine", "[AsH3]"),
    ("phosphorus trichloride", "ClP(Cl)Cl"),
    ("phosphorus pentachloride", "ClP(Cl)(Cl)(Cl)Cl"),
    ("phosphoryl chloride", "ClP(Cl)(Cl)=O"),
    // Carbon.
    ("carbonic acid", "OC(=O)O"),
    ("hydrogen cyanide", "C#N"),
    ("cyanic acid", "OC#N"),
    ("isocyanic acid", "N=C=O"),
    ("thiocyanic acid", "SC#N"),
    ("carbon disulfide", "S=C=S"),
    ("phosgene", "ClC(Cl)=O"),
    // Halogens.
    ("hydrogen fluoride", "F"),
    ("hydrogen bromide", "Br"),
    ("hydrogen iodide", "I"),
    ("hypochlorous acid", "OCl"),
    ("chlorous acid", "OCl=O"),
    ("chloric acid", "OCl(=O)=O"),
    ("perchloric acid", "OCl(=O)(=O)=O"),
    ("hypobromous acid", "OBr"),
    ("bromic acid", "OBr(=O)=O"),
    ("perbromic acid", "OBr(=O)(=O)=O"),
    ("hypoiodous acid", "OI"),
    ("iodic acid", "OI(=O)=O"),
    ("periodic acid", "OI(=O)(=O)=O"),
    ("orthoperiodic acid", "OI(O)(O)(O)(O)=O"),
    // Boron, silicon, selenium.
    ("boric acid", "OB(O)O"),
    ("boron trifluoride", "FB(F)F"),
    ("boron trichloride", "ClB(Cl)Cl"),
    ("silicic acid", "O[Si](O)(O)O"),
    ("silane", "[SiH4]"),
    ("silicon tetrachloride", "Cl[Si](Cl)(Cl)Cl"),
    ("selenic acid", "O[Se](=O)(=O)O"),
    ("selenous acid", "O[Se](O)=O"),
    ("hydrogen selenide", "[SeH2]"),
    // Sulfur oxides and halides.
    ("sulfur dioxide", "O=S=O"),
    ("sulfur trioxide", "O=S(=O)=O"),
    ("thionyl chloride", "ClS(Cl)=O"),
    ("sulfuryl chloride", "ClS(Cl)(=O)=O"),
    ("sulfur hexafluoride", "FS(F)(F)(F)(F)F"),
    ("ozone", "[O-][O+]=O"),
];

/// Formulae as people write them, with the compound's name. Looked up before the general
/// rules below, because acids are named as acids ("sulfuric acid", not "dihydrogen sulfate").
const WRITTEN: &[(&str, &str)] = &[
    ("H2O", "water"),
    ("H2O2", "hydrogen peroxide"),
    ("NH3", "ammonia"),
    ("H2S", "hydrogen sulfide"),
    ("HF", "hydrogen fluoride"),
    ("HCl", "hydrogen chloride"),
    ("HBr", "hydrogen bromide"),
    ("HI", "hydrogen iodide"),
    ("H2SO4", "sulfuric acid"),
    ("H2SO3", "sulfurous acid"),
    ("H2S2O3", "thiosulfuric acid"),
    ("H2S2O7", "disulfuric acid"),
    ("H2SO5", "peroxymonosulfuric acid"),
    ("H2S2O8", "peroxydisulfuric acid"),
    ("H2S2O4", "dithionous acid"),
    ("H2S2O5", "disulfurous acid"),
    ("H2S2O6", "dithionic acid"),
    ("H2S3O6", "trithionic acid"),
    ("H2S4O6", "tetrathionic acid"),
    ("H2S5O6", "pentathionic acid"),
    ("HNO3", "nitric acid"),
    ("HNO2", "nitrous acid"),
    ("HN3", "hydrazoic acid"),
    ("N2H4", "hydrazine"),
    ("NH2OH", "hydroxylamine"),
    ("H3PO4", "phosphoric acid"),
    ("H3PO3", "phosphonic acid"),
    ("H3PO2", "phosphinic acid"),
    ("H4P2O7", "diphosphoric acid"),
    ("H3AsO4", "arsenic acid"),
    ("H3AsO3", "arsenous acid"),
    ("PH3", "phosphine"),
    ("AsH3", "arsine"),
    ("H2CO3", "carbonic acid"),
    ("HCN", "hydrogen cyanide"),
    ("HOCN", "cyanic acid"),
    ("HNCO", "isocyanic acid"),
    ("HSCN", "thiocyanic acid"),
    ("COCl2", "phosgene"),
    ("HClO", "hypochlorous acid"),
    ("HOCl", "hypochlorous acid"),
    ("HClO2", "chlorous acid"),
    ("HClO3", "chloric acid"),
    ("HClO4", "perchloric acid"),
    ("HBrO", "hypobromous acid"),
    ("HOBr", "hypobromous acid"),
    ("HBrO3", "bromic acid"),
    ("HBrO4", "perbromic acid"),
    ("HIO", "hypoiodous acid"),
    ("HIO3", "iodic acid"),
    ("HIO4", "periodic acid"),
    ("H5IO6", "orthoperiodic acid"),
    ("H3BO3", "boric acid"),
    ("B(OH)3", "boric acid"),
    ("H4SiO4", "silicic acid"),
    ("SiH4", "silane"),
    ("H2SeO4", "selenic acid"),
    ("H2SeO3", "selenous acid"),
    ("H2Se", "hydrogen selenide"),
    ("H2CrO4", "chromic acid"),
    ("HMnO4", "permanganic acid"),
    ("SOCl2", "thionyl chloride"),
    ("SO2Cl2", "sulfuryl chloride"),
    ("POCl3", "phosphoryl chloride"),
    ("O3", "ozone"),
    ("NO", "nitric oxide"),
    ("NO2", "nitrogen dioxide"),
    ("N2O", "nitrous oxide"),
    ("CO", "carbon monoxide"),
    ("CH4", "methane"),
    ("C2H4", "ethene"),
    ("C2H2", "ethyne"),
    ("NH4OH", "ammonium hydroxide"),
    ("H2", "hydrogen"),
    ("O2", "oxygen"),
    ("N2", "nitrogen"),
    ("F2", "fluorine"),
    ("Cl2", "chlorine"),
    ("Br2", "bromine"),
    ("I2", "iodine"),
];

/// Cations with one charge: (as written, name, charge).
const CATIONS: &[(&str, &str, i32)] = &[
    ("NH4", "ammonium", 1),
    ("Li", "lithium", 1),
    ("Na", "sodium", 1),
    ("K", "potassium", 1),
    ("Rb", "rubidium", 1),
    ("Cs", "caesium", 1),
    ("Ag", "silver", 1),
    ("Be", "beryllium", 2),
    ("Mg", "magnesium", 2),
    ("Ca", "calcium", 2),
    ("Sr", "strontium", 2),
    ("Ba", "barium", 2),
    ("Zn", "zinc", 2),
    ("Cd", "cadmium", 2),
    ("Al", "aluminium", 3),
    ("Ga", "gallium", 3),
    ("Sc", "scandium", 3),
    ("La", "lanthanum", 3),
];

/// Metals whose charge varies, named with the charge in Roman numerals ("iron(III)"):
/// (as written, name, the charges they take).
const METALS: &[(&str, &str, &[i32])] = &[
    ("Fe", "iron", &[2, 3]),
    ("Cu", "copper", &[1, 2]),
    ("Co", "cobalt", &[2, 3]),
    ("Ni", "nickel", &[2, 3]),
    ("Mn", "manganese", &[2, 3, 4, 7]),
    ("Cr", "chromium", &[2, 3, 6]),
    ("Pb", "lead", &[2, 4]),
    ("Sn", "tin", &[2, 4]),
    ("Hg", "mercury", &[1, 2]),
    ("Ti", "titanium", &[2, 3, 4]),
    ("V", "vanadium", &[2, 3, 4, 5]),
    ("Au", "gold", &[1, 3]),
    ("Pt", "platinum", &[2, 4]),
    ("Pd", "palladium", &[2, 4]),
    ("Ru", "ruthenium", &[2, 3, 4]),
    ("Rh", "rhodium", &[3]),
    ("Ir", "iridium", &[3, 4]),
    ("Os", "osmium", &[4, 8]),
    ("Mo", "molybdenum", &[4, 6]),
    ("W", "tungsten", &[4, 6]),
    ("Ce", "cerium", &[3, 4]),
    ("Tl", "thallium", &[1, 3]),
    ("Bi", "bismuth", &[3, 5]),
    ("Sb", "antimony", &[3, 5]),
    ("Zr", "zirconium", &[4]),
    ("Hf", "hafnium", &[4]),
    ("Ge", "germanium", &[2, 4]),
    ("In", "indium", &[1, 3]),
    ("Y", "yttrium", &[3]),
];

/// Anions: (as written, name, charge). Longer spellings come first so "HSO4" is read before
/// "SO4".
const ANIONS: &[(&str, &str, i32)] = &[
    ("Cr2O7", "dichromate", 2),
    ("S2O3", "thiosulfate", 2),
    ("S2O8", "peroxydisulfate", 2),
    ("S2O5", "disulfite", 2),
    ("C2O4", "oxalate", 2),
    ("CH3COO", "acetate", 1),
    ("CH3CO2", "acetate", 1),
    ("OAc", "acetate", 1),
    ("HCOO", "formate", 1),
    ("H2PO4", "dihydrogen phosphate", 1),
    ("HPO4", "hydrogen phosphate", 2),
    ("HSO4", "hydrogen sulfate", 1),
    ("HSO3", "hydrogen sulfite", 1),
    ("HCO3", "hydrogen carbonate", 1),
    ("PO4", "phosphate", 3),
    ("SO4", "sulfate", 2),
    ("SO3", "sulfite", 2),
    ("CO3", "carbonate", 2),
    ("NO3", "nitrate", 1),
    ("NO2", "nitrite", 1),
    ("ClO4", "perchlorate", 1),
    ("ClO3", "chlorate", 1),
    ("ClO2", "chlorite", 1),
    ("ClO", "hypochlorite", 1),
    ("BrO3", "bromate", 1),
    ("IO3", "iodate", 1),
    ("IO4", "periodate", 1),
    ("MnO4", "permanganate", 1),
    ("CrO4", "chromate", 2),
    ("SiO3", "silicate", 2),
    ("BF4", "tetrafluoroborate", 1),
    ("PF6", "hexafluorophosphate", 1),
    ("SCN", "thiocyanate", 1),
    ("CN", "cyanide", 1),
    ("OCN", "cyanate", 1),
    ("N3", "azide", 1),
    ("OH", "hydroxide", 1),
    ("O2", "peroxide", 2),
    ("HS", "hydrogen sulfide", 1),
    ("F", "fluoride", 1),
    ("Cl", "chloride", 1),
    ("Br", "bromide", 1),
    ("I", "iodide", 1),
    ("H", "hydride", 1),
    ("O", "oxide", 2),
    ("S", "sulfide", 2),
    ("Se", "selenide", 2),
    ("Te", "telluride", 2),
    ("N", "nitride", 3),
    ("P", "phosphide", 3),
    ("C", "carbide", 4),
];

/// Non-metals in binary compounds, in the order IUPAC writes them (the less electronegative
/// first), with the stem of their "-ide" name.
const NONMETALS: &[(&str, &str, &str)] = &[
    ("B", "boron", "boride"),
    ("Si", "silicon", "silicide"),
    ("C", "carbon", "carbide"),
    ("As", "arsenic", "arsenide"),
    ("P", "phosphorus", "phosphide"),
    ("N", "nitrogen", "nitride"),
    ("H", "hydrogen", "hydride"),
    ("Te", "tellurium", "telluride"),
    ("Se", "selenium", "selenide"),
    ("S", "sulfur", "sulfide"),
    ("I", "iodine", "iodide"),
    ("Br", "bromine", "bromide"),
    ("Cl", "chlorine", "chloride"),
    ("O", "oxygen", "oxide"),
    ("F", "fluorine", "fluoride"),
    ("Xe", "xenon", "xenide"),
];

const MULT: [&str; 13] = ["", "mono", "di", "tri", "tetra", "penta", "hexa", "hepta", "octa", "nona", "deca", "undeca", "dodeca"];
const ROMAN: [&str; 9] = ["", "I", "II", "III", "IV", "V", "VI", "VII", "VIII"];
const ALKANES: [&str; 21] = [
    "", "methane", "ethane", "propane", "butane", "pentane", "hexane", "heptane", "octane", "nonane", "decane", "undecane", "dodecane",
    "tridecane", "tetradecane", "pentadecane", "hexadecane", "heptadecane", "octadecane", "nonadecane", "icosane",
];
/// How many alkanes share the formula CnH2n+2 (constitutional isomers), for n up to 10.
const ALKANE_ISOMERS: [u32; 11] = [0, 1, 1, 1, 2, 3, 5, 9, 18, 35, 75];

/// The formula written in plain ASCII: subscript digits made digits, spaces and charges
/// dropped, and a middle dot (hydrates) kept as '·'.
fn plain(text: &str) -> String {
    let mut s = String::new();
    for c in text.trim().chars() {
        match c {
            '₀'..='₉' => s.push(char::from_digit(c as u32 - '₀' as u32, 10).unwrap()),
            '·' | '•' | '∙' | '⋅' | '*' => s.push('·'),
            ' ' | '\u{a0}' => {}
            _ => s.push(c),
        }
    }
    s
}

/// True when the text looks like a formula: element symbols, digits, brackets and at most one
/// hydrate dot, starting with a capital letter.
fn looks_like_formula(s: &str) -> bool {
    s.chars().next().is_some_and(|c| c.is_ascii_uppercase() || c == '(')
        && s.chars().all(|c| c.is_ascii_alphanumeric() || c == '(' || c == ')' || c == '·')
        && s.chars().filter(|&c| c == '·').count() <= 1
}

/// Element counts of a formula ("Ca(OH)2" → Ca 1, O 2, H 2); None if it isn't one.
pub fn composition(s: &str) -> Option<Vec<(String, u32)>> {
    fn group(ch: &[char], i: &mut usize, out: &mut Vec<(String, u32)>, mult: u32, depth: usize) -> Option<()> {
        while *i < ch.len() {
            let c = ch[*i];
            if c == ')' {
                return if depth > 0 { Some(()) } else { None };
            }
            if c == '(' {
                *i += 1;
                let mut inner = Vec::new();
                group(ch, i, &mut inner, 1, depth + 1)?;
                if ch.get(*i) != Some(&')') {
                    return None;
                }
                *i += 1;
                let n = number(ch, i).unwrap_or(1);
                for (e, k) in inner {
                    add(out, &e, k * n * mult);
                }
                continue;
            }
            if !c.is_ascii_uppercase() {
                return None;
            }
            let mut sym = c.to_string();
            *i += 1;
            if let Some(&l) = ch.get(*i) {
                if l.is_ascii_lowercase() {
                    sym.push(l);
                    *i += 1;
                }
            }
            crate::elements::by_symbol(&sym)?;
            let n = number(ch, i).unwrap_or(1);
            add(out, &sym, n * mult);
        }
        if depth == 0 { Some(()) } else { None }
    }
    fn number(ch: &[char], i: &mut usize) -> Option<u32> {
        let st = *i;
        while *i < ch.len() && ch[*i].is_ascii_digit() {
            *i += 1;
        }
        (st < *i).then(|| ch[st..*i].iter().collect::<String>().parse().ok()).flatten()
    }
    fn add(out: &mut Vec<(String, u32)>, e: &str, n: u32) {
        match out.iter_mut().find(|(x, _)| x == e) {
            Some(x) => x.1 += n,
            None => out.push((e.to_string(), n)),
        }
    }
    let mut out = Vec::new();
    let mut parts = s.split('·');
    let first = parts.next()?;
    let ch: Vec<char> = first.chars().collect();
    let mut i = 0;
    group(&ch, &mut i, &mut out, 1, 0)?;
    for p in parts {
        // A hydrate "·5H2O": a leading number multiplies the part.
        let digits: String = p.chars().take_while(|c| c.is_ascii_digit()).collect();
        let n: u32 = if digits.is_empty() { 1 } else { digits.parse().ok()? };
        let ch: Vec<char> = p[digits.len()..].chars().collect();
        let mut inner = Vec::new();
        let mut i = 0;
        group(&ch, &mut i, &mut inner, 1, 0)?;
        for (e, k) in inner {
            add(&mut out, &e, k * n);
        }
    }
    (!out.is_empty()).then_some(out)
}

/// The name of a compound written as a formula, or None when Formula can't tell.
pub fn formula_name(text: &str) -> Option<String> {
    let s = plain(text);
    if s.len() < 2 || !looks_like_formula(&s) {
        // A single capital letter is an atom label, not a compound.
        return None;
    }
    composition(&s)?;
    // Hydrates: "CuSO4·5H2O" → "copper(II) sulfate pentahydrate".
    if let Some((salt, water)) = s.split_once('·') {
        let digits: String = water.chars().take_while(|c| c.is_ascii_digit()).collect();
        if &water[digits.len()..] != "H2O" {
            return None;
        }
        let n: usize = if digits.is_empty() { 1 } else { digits.parse().ok()? };
        let base = formula_name(salt)?;
        let m = if n == 1 { "mono" } else { MULT.get(n).copied().filter(|m| !m.is_empty())? };
        return Some(format!("{} {}hydrate", base, m));
    }
    if let Some((_, n)) = WRITTEN.iter().find(|(f, _)| *f == s) {
        return Some(n.to_string());
    }
    salt_name(&s).or_else(|| binary_name(&s)).or_else(|| hydrocarbon_name(&s))
}

/// A structure for a formula that names one compound (for the name box): the formula's name,
/// looked up in the built-in list.
pub fn formula_smiles(text: &str) -> Option<&'static str> {
    let s = plain(text);
    let name = WRITTEN.iter().find(|(f, _)| *f == s)?.1;
    crate::names::all_names().find(|(n, _)| *n == name).map(|x| x.1)
}

/// One ion read from the front of `s`: the ion, how many there are, and what is left.
/// Accepts "SO4", "(SO4)3", "NH4" and "(NH4)2".
fn take<'a, T: Copy>(s: &'a str, table: &[(&str, T)]) -> Vec<(T, u32, &'a str)> {
    let count = |rest: &'a str| -> (u32, &'a str) {
        let d: String = rest.chars().take_while(|c| c.is_ascii_digit()).collect();
        if d.is_empty() { (1, rest) } else { (d.parse().unwrap_or(0), &rest[d.len()..]) }
    };
    let mut out = Vec::new();
    for &(w, t) in table {
        if let Some(rest) = s.strip_prefix('(').and_then(|r| r.strip_prefix(w)).and_then(|r| r.strip_prefix(')')) {
            let (n, rest) = count(rest);
            if n > 1 {
                out.push((t, n, rest));
            }
        } else if let Some(rest) = s.strip_prefix(w) {
            // A symbol followed by a lower-case letter is a longer symbol ("C" in "Cl").
            if rest.starts_with(|c: char| c.is_ascii_lowercase()) {
                continue;
            }
            let (n, rest) = count(rest);
            out.push((t, n, rest));
        }
    }
    out
}

/// Salts of a metal (or ammonium) and one anion: "K2SO4", "Fe2(SO4)3", "NaHCO3", "FeCl3".
fn salt_name(s: &str) -> Option<String> {
    let anions: Vec<(&str, (&str, i32))> = ANIONS.iter().map(|&(w, n, q)| (w, (n, q))).collect();
    // Every way the rest reads as one anion ("O2" is a peroxide or two oxides).
    let anion = |rest: &str| -> Vec<(&str, i32, u32)> {
        take(rest, &anions).into_iter().filter(|(_, _, r)| r.is_empty()).map(|((n, q), k, _)| (n, q, k)).collect()
    };
    let fixed: Vec<(&str, (&str, i32))> = CATIONS.iter().map(|&(w, n, q)| (w, (n, q))).collect();
    for ((cname, cq), cn, rest) in take(s, &fixed) {
        for (aname, aq, an) in anion(rest) {
            if cq * cn as i32 == aq * an as i32 {
                return Some(format!("{} {}", cname, aname));
            }
        }
    }
    // Metals whose charge varies: "MnO2" and "PbO2" are oxides of the metal in a higher
    // state, not peroxides.
    let var: Vec<(&str, (&str, &[i32]))> = METALS.iter().map(|&(w, n, q)| (w, (n, q))).collect();
    for ((mname, charges), mn, rest) in take(s, &var) {
        for (aname, aq, an) in anion(rest) {
            if aname == "peroxide" {
                continue;
            }
            let total = aq * an as i32;
            if total % mn as i32 == 0 && charges.contains(&(total / mn as i32)) {
                let q = (total / mn as i32) as usize;
                return Some(if charges.len() == 1 { format!("{} {}", mname, aname) } else { format!("{}({}) {}", mname, ROMAN[q], aname) });
            }
        }
    }
    None
}

/// Binary compounds of two non-metals, with multiplying prefixes: "N2O5" → "dinitrogen
/// pentaoxide", "CCl4" → "carbon tetrachloride", "SF6" → "sulfur hexafluoride".
fn binary_name(s: &str) -> Option<String> {
    let nm: Vec<(&str, usize)> = NONMETALS.iter().enumerate().map(|(i, &(w, _, _))| (w, i)).collect();
    for (a, na, rest) in take(s, &nm) {
        for (b, nb, rest2) in take(rest, &nm) {
            if !rest2.is_empty() || a == b || a > b || NONMETALS[a].0 == "H" || NONMETALS[b].0 == "H" {
                continue;
            }
            let (na, nb) = (na as usize, nb as usize);
            if na >= MULT.len() || nb >= MULT.len() {
                return None;
            }
            let first = if na == 1 { NONMETALS[a].1.to_string() } else { format!("{}{}", MULT[na], NONMETALS[a].1) };
            let ide = NONMETALS[b].2;
            // "carbon monoxide": "mono" only for a lone oxygen, and the one prefix whose vowel
            // is dropped (IUPAC 2005); otherwise one atom takes no prefix ("dichlorine oxide").
            let second = match nb {
                1 if ide == "oxide" && na == 1 => "monoxide".to_string(),
                1 => ide.to_string(),
                _ => format!("{}{}", MULT[nb], ide),
            };
            return Some(format!("{} {}", first, second));
        }
    }
    None
}

/// Alkanes written as formulae: one compound up to propane; from butane on, several share a
/// formula, so the name says so.
fn hydrocarbon_name(s: &str) -> Option<String> {
    let comp = composition(s)?;
    let get = |e: &str| comp.iter().find(|(x, _)| x == e).map(|x| x.1).unwrap_or(0);
    if comp.len() != 2 || get("C") == 0 || get("H") == 0 {
        return None;
    }
    let (c, h) = (get("C") as usize, get("H") as usize);
    if h != 2 * c + 2 || c >= ALKANES.len() {
        return None;
    }
    // Only a plain molecular formula ("C4H10"), not a condensed one ("CH3CH2CH3").
    if s != format!("C{}H{}", if c == 1 { String::new() } else { c.to_string() }, h) {
        return None;
    }
    match ALKANE_ISOMERS.get(c).copied() {
        Some(1) => Some(ALKANES[c].to_string()),
        Some(2) => Some(format!("{} or 2-methylpropane", ALKANES[c])),
        Some(k) => Some(format!("{} or one of its isomers ({} alkanes are {})", ALKANES[c], k, s)),
        None => Some(format!("{} or one of its isomers", ALKANES[c])),
    }
}
