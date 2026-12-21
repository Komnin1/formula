//! On Windows, puts Formula's icon and version details into formula.exe so Explorer, the
//! taskbar and the installer show them. Elsewhere it does nothing.

fn main() {
    println!("cargo:rerun-if-changed=installer/windows/formula.ico");
    naming_rules();
    #[cfg(windows)]
    windows_resources();
}

/// The tables of src/iupac_rules.txt (Blue Book rules kept as data) as Rust constants in
/// OUT_DIR/rules.rs, included by src/rules.rs.
fn naming_rules() {
    use std::collections::BTreeMap;
    println!("cargo:rerun-if-changed=src/iupac_rules.txt");
    let text = std::fs::read_to_string("src/iupac_rules.txt").expect("src/iupac_rules.txt");
    let mut tables: BTreeMap<String, Vec<Vec<String>>> = BTreeMap::new();
    let mut cur = String::new();
    for line in text.lines() {
        let l = line.trim();
        if l.is_empty() || l.starts_with('#') {
            continue;
        }
        if let Some(name) = l.strip_prefix('[').and_then(|x| x.strip_suffix(']')) {
            cur = name.to_string();
            tables.entry(cur.clone()).or_default();
            continue;
        }
        tables.get_mut(&cur).expect("an entry before its table").push(l.split('|').map(|f| f.trim().to_string()).collect());
    }
    const SYMBOLS: [&str; 87] = [
        "", "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg", "Al", "Si", "P", "S", "Cl", "Ar", "K", "Ca", "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni",
        "Cu", "Zn", "Ga", "Ge", "As", "Se", "Br", "Kr", "Rb", "Sr", "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn", "Sb", "Te", "I", "Xe", "Cs",
        "Ba", "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg", "Tl", "Pb",
        "Bi", "Po", "At", "Rn",
    ];
    let z = |s: &str| SYMBOLS.iter().position(|x| *x == s).unwrap_or_else(|| panic!("unknown element {s} in iupac_rules.txt"));
    let numbered = |name: &str, len: usize| -> String {
        let mut v = vec![String::new(); len];
        for row in &tables[name] {
            let n: usize = row[0].parse().expect("a number");
            v[n] = row[1].clone();
        }
        v.iter().map(|x| format!("{x:?}")).collect::<Vec<_>>().join(", ")
    };
    let mut out = String::from("// Made by build.rs from src/iupac_rules.txt; do not edit.\n");
    let n_mult = tables["multiplying"].len() + 2;
    out += &format!("/// Multiplying prefixes, P-14.2.1 (index = number; 0 and 1 empty).\npub const MULT: [&str; {n_mult}] = [{}];\n", numbered("multiplying", n_mult));
    let n_cx = tables["multiplying_complex"].len() + 2;
    out += &format!("/// Multiplying prefixes for compound prefixes, P-14.2.2.\npub const MULT_COMPLEX: [&str; {n_cx}] = [{}];\n", numbered("multiplying_complex", n_cx));
    let n_as = tables["assembly_numerals"].len() + 2;
    out += &format!("/// Ring assembly numerals, P-28.2.1 (index = number of units).\npub const ASSEMBLY_NUMERALS: [&str; {n_as}] = [{}];\n", numbered("assembly_numerals", n_as));
    let n_st = tables["alkane_stems"].len() + 1;
    out += &format!("/// Alkane stems, P-21.2.1 (index = number of carbons).\npub const STEMS: [&str; {n_st}] = [{}];\n", numbered("alkane_stems", n_st));
    let rp: Vec<String> = tables["replacement_prefixes"].iter().map(|r| format!("({}, {:?})", z(&r[0]), r[1])).collect();
    out += &format!("/// Replacement ('a') prefixes in decreasing seniority, P-21.2.4 and P-22.2.2.1.\npub const REPLACEMENT_PREFIXES: [(u8, &str); {}] = [{}];\n", rp.len(), rp.join(", "));
    let hs: Vec<String> = tables["hydride_seniority"].iter().map(|r| z(&r[0]).to_string()).collect();
    out += &format!("/// Senior atoms of parent hydrides, most senior first, P-44.1.2.\npub const HYDRIDE_SENIORITY: [u8; {}] = [{}];\n", hs.len(), hs.join(", "));
    let cs: Vec<String> = tables["class_seniority"].iter().map(|r| format!("{:?}", r[1])).collect();
    out += &format!("/// Compound classes in decreasing seniority, P-41 Table 4.1 (index + 1 = class number).\npub const CLASS_SENIORITY: [&str; {}] = [{}];\n", cs.len(), cs.join(", "));
    let ac: Vec<String> = tables["acid_suffix_seniority"].iter().map(|r| format!("{:?}", r[0])).collect();
    out += &format!("/// Suffix acids in decreasing seniority, P-41 class 7a.\npub const ACID_SUFFIX_SENIORITY: [&str; {}] = [{}];\n", ac.len(), ac.join(", "));
    let ho: Vec<String> = tables["halogen_order"].iter().map(|r| z(&r[0]).to_string()).collect();
    out += &format!("/// Halogens of acid halides in order, P-41 class 10.\npub const HALOGEN_ORDER: [u8; {}] = [{}];\n", ho.len(), ho.join(", "));
    let dir = std::env::var("OUT_DIR").expect("OUT_DIR");
    std::fs::write(std::path::Path::new(&dir).join("rules.rs"), out).expect("rules.rs");
}

#[cfg(windows)]
fn windows_resources() {
    if std::env::var("CARGO_CFG_TARGET_OS").as_deref() != Ok("windows") {
        return;
    }
    let mut res = winresource::WindowsResource::new();
    res.set_icon("installer/windows/formula.ico")
        .set("ProductName", "Formula")
        .set("FileDescription", "Formula chemical structure editor")
        .set("LegalCopyright", "Copyright (c) Arkadiy Bazhin. MIT License.");
    // A missing resource compiler should not stop the build: the program still works,
    // it just shows the default program icon in Explorer.
    if let Err(e) = res.compile() {
        println!("cargo:warning=could not add the Windows icon: {e}");
    }
}
