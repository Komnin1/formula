//! Peptides written with the three-letter symbols of the amino acids (P-103.3.3): "Gly-Gly-Gly",
//! "H-Ala-Phe-OH", "Boc-D-Ala-OMe", "Fmoc-Lys(Boc)-OH", "cyclo(Ala-Gly)".
//!
//! A symbol stands for the L form; "D-" before it gives the D form (P-103.3.4). A hyphen on
//! the left of a symbol takes a hydrogen atom from the amino group, one on the right the OH of
//! the carboxy group, so the group written before the first symbol is on the nitrogen atom
//! ("H" where it is free) and the one after the last symbol is on the carbonyl group ("OH"
//! for the acid, "OMe" for the methyl ester, "NH2" for the amide). A group on the side chain
//! stands in parentheses after the symbol: "Ser(tBu)", "Asp(OtBu)".
//!
//! The symbols are read as they are written, with their capitals.

use crate::doc::Doc;
use crate::formats;

/// An amino acid residue: its symbol and the L form as SMILES, from the nitrogen atom to the
/// carbonyl group. `{G}` is where a group on the nitrogen atom goes; `{X}` a group on the side
/// chain's nitrogen, oxygen or sulfur atom; `{nX}` a ring nitrogen that has a hydrogen atom
/// or such a group; `{SeX}` the same for selenium.
const RESIDUES: &[(&str, &str)] = &[
    ("Ala", "N{G}[C@@H](C)C(=O)"),
    ("Arg", "N{G}[C@@H](CCCNC(=N)N{X})C(=O)"),
    ("Asn", "N{G}[C@@H](CC(=O)N{X})C(=O)"),
    ("Asp", "N{G}[C@@H](CC(=O)O{X})C(=O)"),
    ("Cys", "N{G}[C@@H](CS{X})C(=O)"),
    ("Gln", "N{G}[C@@H](CCC(=O)N{X})C(=O)"),
    ("Glu", "N{G}[C@@H](CCC(=O)O{X})C(=O)"),
    ("Gly", "N{G}CC(=O)"),
    ("His", "N{G}[C@@H](Cc1c{nX}cn1)C(=O)"),
    ("Ile", "N{G}[C@@H]([C@@H](C)CC)C(=O)"),
    ("Leu", "N{G}[C@@H](CC(C)C)C(=O)"),
    ("Lys", "N{G}[C@@H](CCCCN{X})C(=O)"),
    ("Met", "N{G}[C@@H](CCSC)C(=O)"),
    ("Phe", "N{G}[C@@H](Cc1ccccc1)C(=O)"),
    ("Pro", "N1{G}CCC[C@H]1C(=O)"),
    ("Ser", "N{G}[C@@H](CO{X})C(=O)"),
    ("Thr", "N{G}[C@@H]([C@H](O{X})C)C(=O)"),
    ("Trp", "N{G}[C@@H](Cc1c{nX}c2ccccc12)C(=O)"),
    ("Tyr", "N{G}[C@@H](Cc1ccc(O{X})cc1)C(=O)"),
    ("Val", "N{G}[C@@H](C(C)C)C(=O)"),
    // Less common ones (Table 10.5 and wide use).
    ("aIle", "N{G}[C@@H]([C@H](C)CC)C(=O)"),
    ("aThr", "N{G}[C@@H]([C@@H](O{X})C)C(=O)"),
    ("Abu", "N{G}[C@@H](CC)C(=O)"),
    ("Aib", "N{G}C(C)(C)C(=O)"),
    ("βAla", "N{G}CCC(=O)"),
    ("bAla", "N{G}CCC(=O)"),
    ("Cha", "N{G}[C@@H](CC1CCCCC1)C(=O)"),
    ("Chg", "N{G}[C@@H](C1CCCCC1)C(=O)"),
    ("Cit", "N{G}[C@@H](CCCNC(N)=O)C(=O)"),
    ("Dab", "N{G}[C@@H](CCN{X})C(=O)"),
    ("Dap", "N{G}[C@@H](CN{X})C(=O)"),
    ("Glp", "N1{G}C(=O)CC[C@H]1C(=O)"),
    ("pGlu", "N1{G}C(=O)CC[C@H]1C(=O)"),
    ("Hcy", "N{G}[C@@H](CCS{X})C(=O)"),
    ("Hph", "N{G}[C@@H](CCc1ccccc1)C(=O)"),
    ("hPhe", "N{G}[C@@H](CCc1ccccc1)C(=O)"),
    ("Hse", "N{G}[C@@H](CCO{X})C(=O)"),
    ("hSer", "N{G}[C@@H](CCO{X})C(=O)"),
    ("Hyp", "N1{G}C[C@H](O{X})C[C@H]1C(=O)"),
    ("Nle", "N{G}[C@@H](CCCC)C(=O)"),
    ("Nva", "N{G}[C@@H](CCC)C(=O)"),
    ("Orn", "N{G}[C@@H](CCCN{X})C(=O)"),
    ("Pen", "N{G}[C@@H](C(C)(C)S{X})C(=O)"),
    ("Phg", "N{G}[C@@H](c1ccccc1)C(=O)"),
    ("Sar", "N(C){G}CC(=O)"),
    ("Sec", "N{G}[C@@H](C{SeX})C(=O)"),
    ("Tle", "N{G}[C@@H](C(C)(C)C)C(=O)"),
];

/// Groups on a nitrogen, oxygen or sulfur atom by their short forms, as SMILES from the atom
/// that is bonded. Their rings are numbered 5 and 6: a group can stand inside a ring of the
/// residue that is still open (the trityl group on the ring of histidine).
const GROUPS: &[(&str, &str)] = &[
    ("Ac", "C(C)=O"),
    ("Acm", "CNC(C)=O"),
    ("All", "CC=C"),
    ("Alloc", "C(=O)OCC=C"),
    ("Bn", "Cc5ccccc5"),
    ("Boc", "C(=O)OC(C)(C)C"),
    ("But", "C(C)(C)C"),
    ("Bz", "C(=O)c5ccccc5"),
    ("Bzl", "Cc5ccccc5"),
    ("Cbz", "C(=O)OCc5ccccc5"),
    ("Dnp", "c5c([N+](=O)[O-])cc(cc5)[N+](=O)[O-]"),
    ("Et", "CC"),
    ("Fmoc", "C(=O)OCC5c6ccccc6-c6ccccc56"),
    ("For", "C=O"),
    ("iPr", "C(C)C"),
    ("Me", "C"),
    ("Mob", "Cc5ccc(OC)cc5"),
    ("Ms", "S(C)(=O)=O"),
    ("Mtr", "S(=O)(=O)c5c(C)c(C)c(OC)cc5C"),
    ("NO2", "[N+](=O)[O-]"),
    ("Ns", "S(=O)(=O)c5ccccc5[N+](=O)[O-]"),
    ("Pbf", "S(=O)(=O)c5c(C)c(C)c6OC(C)(C)Cc6c5C"),
    ("Ph", "c5ccccc5"),
    ("Piv", "C(=O)C(C)(C)C"),
    ("PMB", "Cc5ccc(OC)cc5"),
    ("Pmc", "S(=O)(=O)c5c(C)c(C)c6OC(C)(C)CCc6c5C"),
    ("TBDMS", "[Si](C)(C)C(C)(C)C"),
    ("TBS", "[Si](C)(C)C(C)(C)C"),
    ("tBu", "C(C)(C)C"),
    ("Tfa", "C(=O)C(F)(F)F"),
    ("Tos", "S(=O)(=O)c5ccc(C)cc5"),
    ("Troc", "C(=O)OCC(Cl)(Cl)Cl"),
    ("Trt", "C(c5ccccc5)(c5ccccc5)c5ccccc5"),
    ("Ts", "S(=O)(=O)c5ccc(C)cc5"),
    ("Z", "C(=O)OCc5ccccc5"),
];

/// What stands after the last symbol, as SMILES from the atom bonded to the carbonyl group.
const ENDS: &[(&str, &str)] = &[
    ("OH", "O"),
    ("NH2", "N"),
    ("NHMe", "NC"),
    ("NMe2", "N(C)C"),
    ("NHEt", "NCC"),
    ("NHNH2", "NN"),
    ("OSu", "ON5C(=O)CCC5=O"),
    ("ONp", "Oc5ccc(cc5)[N+](=O)[O-]"),
    ("OPfp", "Oc5c(F)c(F)c(F)c(F)c5F"),
    ("pNA", "Nc5ccc(cc5)[N+](=O)[O-]"),
];

const HYPHENS: [char; 6] = ['-', '\u{2010}', '\u{2011}', '\u{2012}', '\u{2013}', '\u{2212}'];

fn group(short: &str) -> Option<&'static str> {
    GROUPS.iter().find(|(a, _)| *a == short).map(|x| x.1)
}

/// The end of the chain: the acid, an amide, or an ester "OMe", "OtBu", "OBzl".
fn end(short: &str) -> Option<String> {
    if let Some((_, s)) = ENDS.iter().find(|(a, _)| *a == short) {
        return Some(s.to_string());
    }
    let alkyl = short.strip_prefix('O')?;
    Some(format!("O{}", group(alkyl)?))
}

/// One residue as it is written between hyphens.
struct Residue {
    smiles: &'static str,
    /// 'L', 'D', or 'B' for both.
    form: char,
    methyl: bool,
    side: Option<String>,
    /// Whether the residue has a centre of chirality.
    chiral: bool,
}

/// A symbol with what may be written onto it: "Ala", "MeAla", "Lys(Boc)", "Asp(OtBu)".
fn residue(token: &str, form: char, methyl: bool) -> Option<Residue> {
    let (name, side) = match token.find('(') {
        Some(k) if k > 0 && token.ends_with(')') => (&token[..k], Some(&token[k + 1..token.len() - 1])),
        Some(_) => return None,
        None => (token, None),
    };
    let find = |n: &str| RESIDUES.iter().find(|(s, _)| *s == n).map(|x| x.1);
    // "MeAla", "NMeAla": a methyl group on the nitrogen atom.
    let (smiles, methyl) = match find(name) {
        Some(s) => (s, methyl),
        None => {
            let rest = name.strip_prefix("NMe").or_else(|| name.strip_prefix("Me"))?;
            if methyl {
                return None;
            }
            (find(rest)?, true)
        }
    };
    let chiral = smiles.contains('@');
    if (form != 'L' && !chiral) || (methyl && smiles.starts_with("N(C)")) {
        return None;
    }
    let side = match side {
        None => None,
        Some(g) => {
            // The group of an ester on the second carboxy group is written with its oxygen
            // atom: "Asp(OtBu)", "Glu(OBzl)".
            let acid = smiles.contains("O{X}") && smiles.contains("C(=O)O{X}");
            let g = if acid { g.strip_prefix('O')? } else { g };
            if !smiles.contains("{X}") && !smiles.contains("{nX}") && !smiles.contains("{SeX}") {
                return None;
            }
            // A disulfide on cysteine: "Cys(StBu)".
            let on_s = smiles.contains("S{X}");
            Some(match g.strip_prefix('S').filter(|_| on_s).and_then(group) {
                Some(x) => format!("S{x}"),
                None => group(g)?.to_string(),
            })
        }
    };
    Some(Residue { smiles, form, methyl, side, chiral })
}

/// The residue as SMILES: `first` is what the nitrogen atom carries, in parentheses.
fn written(r: &Residue, first: &str) -> String {
    let mut s = r.smiles.to_string();
    // The D form is the mirror image: every centre turned. (DL is drawn as the L form.)
    if r.form == 'D' {
        s = s.replace("@@", "\u{1}").replace('@', "@@").replace('\u{1}', "@");
    }
    let on_n = format!("{}{}", if r.methyl { "(C)" } else { "" }, first);
    s = s.replace("{G}", &on_n);
    let x = r.side.as_deref().unwrap_or("");
    s = s.replace("{nX}", &if x.is_empty() { "[nH]".to_string() } else { format!("n({x})") });
    s = s.replace("{SeX}", &if x.is_empty() { "[SeH]".to_string() } else { format!("[Se]{x}") });
    s.replace("{X}", x)
}

/// The parts of a name between hyphens that are not inside parentheses.
fn tokens(name: &str) -> Vec<String> {
    let mut out = vec![String::new()];
    let mut depth = 0i32;
    for c in name.chars() {
        match c {
            '(' | '[' => depth += 1,
            ')' | ']' => depth -= 1,
            _ => {}
        }
        if depth == 0 && HYPHENS.contains(&c) {
            out.push(String::new());
        } else if let Some(last) = out.last_mut() {
            last.push(c);
        }
    }
    out
}

/// A peptide written with symbols, as SMILES, and whether its one centre is given as DL.
/// The names of the acyl groups of the amino acids, with their symbols ("valinyl" is often
/// written for "valyl").
const ACYLS: &[(&str, &str)] = &[
    ("glycyl", "Gly"),
    ("glycinyl", "Gly"),
    ("alanyl", "Ala"),
    ("alaninyl", "Ala"),
    ("valyl", "Val"),
    ("valinyl", "Val"),
    ("leucyl", "Leu"),
    ("leucinyl", "Leu"),
    ("isoleucyl", "Ile"),
    ("isoleucinyl", "Ile"),
    ("alloisoleucyl", "aIle"),
    ("norleucyl", "Nle"),
    ("norvalyl", "Nva"),
    ("prolyl", "Pro"),
    ("prolinyl", "Pro"),
    ("phenylalanyl", "Phe"),
    ("phenylalaninyl", "Phe"),
    ("tyrosyl", "Tyr"),
    ("tyrosinyl", "Tyr"),
    ("tryptophyl", "Trp"),
    ("tryptophanyl", "Trp"),
    ("seryl", "Ser"),
    ("serinyl", "Ser"),
    ("threonyl", "Thr"),
    ("threoninyl", "Thr"),
    ("allothreonyl", "aThr"),
    ("cysteinyl", "Cys"),
    ("methionyl", "Met"),
    ("methioninyl", "Met"),
    ("asparaginyl", "Asn"),
    ("glutaminyl", "Gln"),
    ("aspartyl", "Asp"),
    ("glutamyl", "Glu"),
    ("lysyl", "Lys"),
    ("lysinyl", "Lys"),
    ("arginyl", "Arg"),
    ("argininyl", "Arg"),
    ("histidyl", "His"),
    ("histidinyl", "His"),
    ("ornithyl", "Orn"),
    ("sarcosyl", "Sar"),
];

/// A chain of residues written with the names of their acyl groups, in symbols:
/// "glycyl-L-prolyl" → "Gly-L-Pro".
fn symbols_of(body: &str) -> Option<String> {
    let mut out = Vec::new();
    let mut any = false;
    for t in tokens(body.trim_matches(|c| HYPHENS.contains(&c))) {
        let low = t.to_lowercase();
        match ACYLS.iter().find(|(a, _)| *a == low) {
            Some((_, s)) => {
                any = true;
                out.push(s.to_string());
            }
            None if matches!(low.as_str(), "d" | "l" | "dl") => out.push(t.to_uppercase()),
            None => return None,
        }
    }
    any.then(|| out.join("-"))
}

fn smiles(name: &str) -> Option<(String, bool)> {
    let name = name.trim();
    // "cyclo(Ala-Gly)", "cyclo(-Ala-Gly-)": the last carbonyl group is on the first nitrogen.
    let ring = ["cyclo(", "cyclo[", "cyclo-(", "cyclo-[", "Cyclo(", "Cyclo[", "Cyclo-(", "Cyclo-["].iter().find_map(|p| name.strip_prefix(p)).and_then(|r| r.strip_suffix([')', ']']));
    // ("cyclo(glycyl-L-prolyl)": the residues by the names of their acyl groups.)
    let spelled = ring.and_then(symbols_of);
    let ring = spelled.as_deref().or(ring);
    let body = ring.unwrap_or(name).trim_matches(|c| HYPHENS.contains(&c));
    if body.is_empty() || body.contains(char::is_whitespace) {
        return None;
    }
    let ts = tokens(body);
    let mut i = 0;
    // The group on the first nitrogen atom: "H" where it is free.
    let mut first = String::new();
    if ring.is_none() && ts.len() > 1 {
        if ts[0] == "H" {
            i = 1;
        } else if let Some(g) = group(&ts[0]) {
            first = format!("({g})");
            i = 1;
        }
    }
    let mut residues: Vec<Residue> = Vec::new();
    let mut last = None;
    while i < ts.len() {
        // What stands before a symbol: "D", "DL", "allo", "N-Me".
        let mut form = 'L';
        let mut marked = false;
        let mut methyl = false;
        let mut allo = false;
        let mut beta = false;
        let mut k = i;
        loop {
            match ts.get(k).map(String::as_str) {
                Some("D") if !marked => (form, marked) = ('D', true),
                Some("L") if !marked => marked = true,
                Some("DL") if !marked => (form, marked) = ('B', true),
                Some("allo") if !allo => allo = true,
                Some("β") | Some("beta") if !beta => beta = true,
                Some("NMe") if !methyl => methyl = true,
                Some("N") if !methyl && ts.get(k + 1).is_some_and(|t| t == "Me") => {
                    methyl = true;
                    k += 1;
                }
                _ => break,
            }
            k += 1;
        }
        let Some(t) = ts.get(k) else { return None };
        let symbol = match (allo, beta) {
            (true, false) => format!("a{t}"),
            (false, true) => format!("β{t}"),
            (false, false) => t.clone(),
            _ => return None,
        };
        match residue(&symbol, form, methyl) {
            Some(r) => {
                residues.push(r);
                i = k + 1;
            }
            // The end of the chain, after the last symbol.
            None if k == i && k + 1 == ts.len() && ring.is_none() && !residues.is_empty() => {
                last = Some(t.clone());
                i = k + 1;
            }
            None => return None,
        }
    }
    if residues.is_empty() || (ring.is_some() && residues.len() < 2) {
        return None;
    }
    // "DL" names a racemate, which only a compound with one centre can be (P-103.3.4).
    let both = residues.iter().filter(|r| r.form == 'B').count();
    let centres: usize = residues.iter().map(|r| r.smiles.matches("[C@").count()).sum();
    if both > 0 && centres > 1 {
        return None;
    }
    let mut out = String::new();
    let n = residues.len();
    for (k, r) in residues.iter().enumerate() {
        let mut s = written(r, if k == 0 { &first } else { "" });
        if ring.is_some() && k == 0 {
            // The ring bond, after the nitrogen atom's symbol.
            s.insert(1, '9');
        }
        if k + 1 == n {
            let cut = s.len() - "C(=O)".len();
            let tail = match (&ring, last.as_deref()) {
                (Some(_), _) => "C9(=O)".to_string(),
                (None, None) => "C(=O)O".to_string(),
                // An aldehyde and an alcohol in place of the acid: "Leu-H", "Phe-ol".
                (None, Some("H")) => "C=O".to_string(),
                (None, Some("ol")) => "CO".to_string(),
                (None, Some(e)) => format!("C(=O){}", end(e)?),
            };
            s.truncate(cut);
            s.push_str(&tail);
        }
        out.push_str(&s);
    }
    Some((out, both == 1))
}

/// The drawing of a peptide, or of one amino acid, written with three-letter symbols.
pub fn read(name: &str) -> Option<Doc> {
    let (smi, racemic) = smiles(name)?;
    let d = formats::parse_smiles(&smi).ok()?;
    // (A racemate: the L form with the words "and enantiomer".)
    Some(if racemic { crate::relative::with_words(d, crate::relative::Kind::Racemic, true, true) } else { d })
}
