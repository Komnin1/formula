//! Small acids with retained names, and the names made from them: oxalic and oxamic acid
//! (P-65.1.1.1, P-65.1.6.1, P-66.1.1.1.2.1), cyanic acid and its chalcogen analogues
//! (P-65.2.2), sulfamic acid (P-67.1.2.4.1.1), formic anhydride (P-65.7.1); and acetylene
//! (P-31.1.1.1). The namer builds these compounds as it builds any other; here the finished
//! name gets the retained one, and a typed name the words the reader knows.

/// Whole names: as the namer builds them (with every mark a round one), and the retained name.
const WHOLE: &[(&str, &str)] = &[
    ("ethyne", "acetylene"),
    ("(1Ξ)-triaz-1-ene", "triazene"),
    ("triaz-1-ene", "triazene"),
    ("ethanedioic acid", "oxalic acid"),
    ("ethanedioate", "oxalate"),
    ("ethanedinitrile", "oxalonitrile"),
    ("hydrazinecarbonitrile", "cyanohydrazide"),
    ("hydroxymethanenitrile", "cyanic acid"),
    ("sulfanylmethanenitrile", "thiocyanic acid"),
    ("selanylmethanenitrile", "selenocyanic acid"),
    ("tellanylmethanenitrile", "tellurocyanic acid"),
    ("dioxidanecarbonitrile", "peroxycyanic acid"),
    ("disulfanecarbonitrile", "dithioperoxycyanic acid"),
    ("fluoromethanenitrile", "carbononitridic fluoride"),
    ("chloromethanenitrile", "carbononitridic chloride"),
    ("bromomethanenitrile", "carbononitridic bromide"),
    ("iodomethanenitrile", "carbononitridic iodide"),
    ("azidomethanenitrile", "carbononitridic azide"),
    ("(formyloxy)(oxo)methane", "formic anhydride"),
    ("cyanatosilanetriol", "cyanatosilicic acid"),
];

/// Names read only: the compound, and its structure.
const READ: &[(&str, &str)] = &[
    ("acetylene", "C#C"),
    ("triazene", "N=NN"),
    ("oxalic acid", "OC(=O)C(=O)O"),
    ("formic anhydride", "O=COC=O"),
    ("cyanic acid", "OC#N"),
    ("thiocyanic acid", "SC#N"),
    ("selenocyanic acid", "[SeH]C#N"),
    ("tellurocyanic acid", "[TeH]C#N"),
    ("cyanohydrazide", "NNC#N"),
    ("carbononitridic hydrazide", "NNC#N"),
    ("carbononitridic acid", "OC#N"),
    ("carbononitridothioic acid", "SC#N"),
    ("peroxycyanic acid", "OOC#N"),
    ("carbononitridoperoxoic acid", "OOC#N"),
    ("dithioperoxycyanic acid", "SSC#N"),
    ("carbononitridic fluoride", "FC#N"),
    ("carbononitridic chloride", "ClC#N"),
    ("carbononitridic bromide", "BrC#N"),
    ("carbononitridic iodide", "IC#N"),
    ("carbononitridic azide", "N(=[N+]=[N-])C#N"),
    ("cyanic fluoride", "FC#N"),
    ("cyanic chloride", "ClC#N"),
    ("cyanic bromide", "BrC#N"),
    ("cyanic iodide", "IC#N"),
    ("cyanic azide", "N(=[N+]=[N-])C#N"),
    ("cyanogen fluoride", "FC#N"),
    ("cyanogen chloride", "ClC#N"),
    ("cyanogen bromide", "BrC#N"),
    ("cyanogen iodide", "IC#N"),
    ("cyanogen azide", "N(=[N+]=[N-])C#N"),
    ("cyanatosilicic acid", "O[Si](O)(O)OC#N"),
    ("sulfamothioic s-acid", "NS(=O)(=O)S"),
    ("sulfuramidothioic s-acid", "NS(=O)(=O)S"),
    ("sulfamothioic o-acid", "NS(O)(=O)=S"),
    ("sulfuramidothioic o-acid", "NS(O)(=O)=S"),
];

thread_local! {
    /// Set while another language names a compound for which it has no words of these classes, or
    /// no way to write them: an oxide of a ring pair by its class, an ester of two alcohols with
    /// the locants of both on a ring pair.
    static OFF: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Names something without the newer names that not every language has words for: the
/// hydrazides of phosphorus acids, the amides of halogen acids, two cyanates on one group.
pub(crate) fn without<T>(f: impl FnOnce() -> T) -> T {
    struct Back(bool);
    impl Drop for Back {
        fn drop(&mut self) {
            OFF.with(|o| o.set(self.0));
        }
    }
    let _back = Back(OFF.with(|o| o.replace(true)));
    f()
}

pub(crate) fn off() -> bool {
    OFF.with(|o| o.get())
}

/// The retained name for a finished one, where the compound has it. `carbamates` writes the
/// derivatives of carbamic acid by their retained name; those of oxamic acid follow it.
pub(crate) fn retained(name: &str, carbamates: &dyn Fn(&str) -> String) -> Option<String> {
    if off() {
        return None;
    }
    if let Some(w) = WHOLE.iter().find(|w| w.0 == name) {
        return Some(w.1.to_string());
    }
    // "diethyl oxalate", "N¹,N²-dimethyloxamide", "oxalohydrazide".
    for (long, short) in [(" ethanedioate", " oxalate"), ("ethanediamide", "oxamide"), ("ethanedihydrazide", "oxalohydrazide")] {
        if let Some(head) = name.strip_suffix(long).filter(|h| !h.ends_with('m')) {
            return Some(format!("{head}{short}"));
        }
    }
    // "N-methylsulfamic acid", "benzyl sulfamate".
    for (long, short) in [("sulfuramidic acid", "sulfamic acid"), ("sulfuramidate", "sulfamate")] {
        if let Some(head) = name.strip_suffix(long).filter(|h| !h.ends_with("di")) {
            return Some(format!("{head}{short}"));
        }
    }
    cyanohydrazide(name).or_else(|| halocarbonic(name)).or_else(|| oxamic(name, carbamates))
}

/// "2-methylhydrazine-1-carbonitrile" is "N′-methylcyanohydrazide", and "(2E)-2-ethylidene-
/// hydrazine-1-carbonitrile" "N′-((E)-ethylidene)cyanohydrazide" (P-66.3.1.2.1).
fn cyanohydrazide(name: &str) -> Option<String> {
    let mut head = name.strip_suffix("hydrazine-1-carbonitrile")?;
    let mut mark = None;
    for (start, e) in [("(2E)-", "E"), ("(2Z)-", "Z"), ("(2Ξ)-", "Ξ")] {
        if let Some(h) = head.strip_prefix(start) {
            (mark, head) = (Some(e), h);
        }
    }
    let mut out = Vec::new();
    for (locants, group) in numbered_groups(head)? {
        let on: Vec<&str> = locants.split(',').map(|l| match l { "1" => Some("N"), "2" => Some("N′"), _ => None }).collect::<Option<_>>()?;
        let bare = group.strip_prefix('(').and_then(|g| g.strip_suffix(')')).filter(|g| closed(g)).unwrap_or(group);
        out.push(match mark {
            Some(e) if on == ["N′"] && bare.ends_with("ylidene") => {
                mark = None;
                format!("N′-(({e})-{bare})")
            }
            _ => format!("{}-{group}", on.join(",")),
        });
    }
    (mark.is_none() && !out.is_empty()).then(|| format!("{}cyanohydrazide", out.join("-")))
}

/// "bromo(sulfanylidene)methanol" is "carbonobromidothioic O-acid", "chloro(oxo)(sulfanyl)-
/// methane" "carbonochloridothioic S-acid" (P-65.2.1.5).
fn halocarbonic(name: &str) -> Option<String> {
    let (halogen, rest) = ["fluor", "chlor", "brom", "iod"].iter().find_map(|h| Some((*h, name.strip_prefix(h)?.strip_prefix('o')?)))?;
    let letter = match rest {
        "(sulfanylidene)methanol" => 'O',
        "(oxo)(sulfanyl)methane" => 'S',
        _ => return None,
    };
    Some(format!("carbono{halogen}idothioic {letter}-acid"))
}

/// Whether every mark opened in a text is closed in it, and none before it is opened.
fn closed(text: &str) -> bool {
    let mut depth = 0i32;
    for c in text.chars() {
        depth += match c { '(' | '[' | '{' => 1, ')' | ']' | '}' => -1, _ => 0 };
        if depth < 0 {
            return false;
        }
    }
    depth == 0
}

/// The groups in front of a parent with their numbers: "1-methyl-2-phenyl" gives ("1", "methyl")
/// and ("2", "phenyl"). None where a group has no number.
fn numbered_groups(head: &str) -> Option<Vec<(&str, &str)>> {
    let mut starts = Vec::new();
    let mut depth = 0i32;
    for (k, c) in head.char_indices() {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            _ if depth == 0 && (k == 0 || head[..k].ends_with('-')) && (c.is_ascii_digit() || c == 'n' && head[k + 1..].starts_with(['-', ',', '′'])) => starts.push(k),
            _ => {}
        }
    }
    if starts.first() != Some(&0) {
        return None;
    }
    starts
        .iter()
        .enumerate()
        .map(|(i, &from)| {
            let to = starts.get(i + 1).map_or(head.len(), |&k| k - 1);
            head[from..to].split_once('-').filter(|p| !p.1.is_empty())
        })
        .collect()
}

/// "(dimethylamino)(oxo)acetic acid" is "dimethyloxamic acid", and "ethyl oxo(propylamino)acetate"
/// "ethyl propyloxamate": the groups on the nitrogen need no locant (P-65.1.6.1). The anilide of
/// oxalic acid keeps its systematic name, "anilino(oxo)acetic acid" (P-65.1.6.2).
fn oxamic(name: &str, carbamates: &dyn Fn(&str) -> String) -> Option<String> {
    const ENDS: [[&str; 4]; 2] = [["acetic acid", "formic acid", "carbamic acid", "oxamic acid"], ["acetate", "formate", "carbamate", "oxamate"]];
    let (head, end) = ENDS.iter().find_map(|w| Some((name.strip_suffix(w[0])?, w)))?;
    let at = last_word(head);
    let (before, core) = head.split_at(at);
    let amine = core.strip_suffix("(oxo)").or_else(|| core.strip_prefix("oxo"))?;
    if amine.is_empty() || amine.starts_with(|c: char| c.is_ascii_digit()) || amine.trim_end_matches([')', ']', '}']).ends_with("anilino") {
        return None;
    }
    let groups = match amine.strip_suffix("amido").filter(|b| b.chars().all(|c| c.is_ascii_lowercase())) {
        // An acyl group on the nitrogen: "acetyloxamic acid".
        Some(b) if b == "acet" || b == "form" => format!("{b}yl"),
        Some(b) if b == "benz" || b.ends_with("an") => format!("{b}oyl"),
        Some(_) => return None,
        None => {
            let as_carbamic = carbamates(&format!("{amine}{}", end[1]));
            as_carbamic.strip_suffix(end[2])?.to_string()
        }
    };
    Some(format!("{before}{groups}{}", end[3]))
}

/// Where the last word of a text begins, the spaces inside marks aside.
fn last_word(text: &str) -> usize {
    let (mut depth, mut at) = (0i32, 0);
    for (k, c) in text.char_indices() {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            ' ' if depth == 0 => at = k + 1,
            _ => {}
        }
    }
    at
}

/// The compound of a name in the table above.
pub(crate) fn structure(name: &str) -> Option<crate::doc::Doc> {
    let smi = READ.iter().find(|r| r.0 == name)?.1;
    crate::formats::parse_smiles(smi).ok()
}

/// Whether a text is a group of several free valences with the number of acids on it:
/// "(ethane-1,2-diyl)di", "methylenedi", "(propane-1,2,3-triyl)tri".
fn joined_front(text: &str) -> bool {
    [("di", 2), ("tri", 3), ("tetra", 4)].iter().any(|(m, k)| {
        let head = text.strip_suffix(m).map(|h| h.trim_end_matches([')', ']', '}']));
        head.is_some_and(|h| ["", "", "diyl", "triyl", "tetrayl"][*k].len() < h.len() && (h.ends_with(["", "", "diyl", "triyl", "tetrayl"][*k]) || *k == 2 && (h.ends_with("ylene") || h.ends_with("ylidene"))))
    })
}

/// Oxamic acids joined by their nitrogen atoms, which need no letters: "(ethane-1,2-diyl)dioxamic
/// acid" as "n,n′-(ethane-1,2-diyl)dioxamic acid", "(butane-1,4-diyl)bis(ethyloxamate)" as
/// "n,n′-(butane-1,4-diyl)bis(n-ethyloxamate)".
fn joined_oxamic(name: &str) -> Option<String> {
    let letters = |k: usize| ["", "", "n,n′-", "n,n′,n″-", "n,n′,n″,n‴-"][k];
    let front = |text: &str| -> Option<(usize, usize)> {
        let k = [("di", 2), ("tri", 3), ("tetra", 4)].iter().find(|m| text.ends_with(m.0))?.1;
        let at = last_word(text);
        (joined_front(&text[at..]) && !text[at..].starts_with("n,")).then_some((k, at))
    };
    for end in ["oxamic acid", "oxamate"] {
        if let Some(h) = name.strip_suffix(end) {
            let (k, at) = front(h)?;
            return Some(format!("{}{}{}{end}", &h[..at], letters(k), &h[at..]));
        }
        for (open, close) in [('(', ')'), ('[', ']'), ('{', '}')] {
            let Some(h) = name.strip_suffix(close).and_then(|n| n.strip_suffix(end)) else { continue };
            // The bracket that holds the acid.
            let mut depth = 1;
            let at = h.char_indices().rev().find(|&(_, c)| {
                depth += i32::from(matches!(c, ')' | ']' | '}')) - i32::from(matches!(c, '(' | '[' | '{'));
                depth == 0
            })?;
            let (head, group) = (&h[..at.0], &h[at.0 + 1..]);
            if at.1 != open || group.is_empty() || group.starts_with("n-") || group.starts_with("n,") {
                return None;
            }
            let (word, di) = [("bis", "di"), ("tris", "tri"), ("tetrakis", "tetra")].iter().find_map(|m| Some((head.strip_suffix(m.0)?, m)))?;
            let (k, at) = front(&format!("{word}{}", di.1))?;
            return Some(format!("{}{}{}{}{open}n-{group}{end}{close}", &word[..at], letters(k), &word[at..], di.0));
        }
    }
    None
}

/// A typed name with the retained words written out as the reader knows them: "ethyl
/// phenyloxamate" is "ethyl (phenylcarbamoyl)formate", "oxalonitrile" "ethanedinitrile".
pub(crate) fn written_out(name: &str) -> Option<String> {
    if let Some(n) = joined_oxamic(name) {
        return Some(n);
    }
    if let Some(head) = name.strip_suffix("cyanohydrazide").filter(|h| !h.is_empty()) {
        let head = head.replace('\'', "′");
        let groups = numbered_groups(&head)?;
        let mut out = Vec::new();
        for (locants, group) in groups {
            let on: Vec<&str> = locants.split(',').map(|l| match l { "n" => Some("1"), "n′" => Some("2"), _ => None }).collect::<Option<_>>()?;
            out.push(format!("{}-{group}", on.join(",")));
        }
        return Some(format!("{}hydrazine-1-carbonitrile", out.join("-")));
    }
    if !name.contains("oxal") && !name.contains("oxam") {
        return None;
    }
    if name == "oxalonitrile" {
        return Some("ethanedinitrile".into());
    }
    if let Some(head) = name.strip_suffix("oxalohydrazide").or_else(|| name.strip_suffix("oxalic dihydrazide")) {
        return Some(format!("{head}ethanedihydrazide"));
    }
    if name == "oxanilic acid" {
        return Some("(phenylcarbamoyl)formic acid".into());
    }
    if matches!(name, "oxamohydrazide" | "oxamic hydrazide" | "semioxamazide") {
        return Some("2-hydrazinyl-2-oxoacetamide".into());
    }
    let (head, end) = [("oxamic acid", "formic acid"), ("oxamate", "formate")].iter().find_map(|w| Some((name.strip_suffix(w.0)?, w.1)))?;
    let (before, groups) = head.split_at(last_word(head));
    // (Two units joined, "(ethane-1,2-diyl)dioxamic acid", are read as other multiplied names.)
    if joined_front(groups) || groups.ends_with("yl)bis(") {
        return None;
    }
    Some(if groups.is_empty() { format!("{before}carbamoyl{end}") } else { format!("{before}({groups}carbamoyl){end}") })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn name(smi: &str) -> String {
        crate::names::structure_names(&crate::formats::parse_smiles(smi).unwrap()).0.unwrap_or_default()
    }

    /// Each compound has the retained name, and the name reads as that compound.
    #[test]
    fn retained_names_of_small_acids() {
        for (smi, want) in [
            ("C#C", "acetylene"),
            ("OC(=O)C(=O)O", "oxalic acid"),
            ("CCCOC(=O)C(=O)OCCC", "dipropyl oxalate"),
            ("NC(=O)C(=O)N", "oxamide"),
            ("CCNC(=O)C(=O)N", "N¹-ethyloxamide"),
            ("CCNC(=O)C(=O)NC1CC1", "N¹-cyclopropyl-N²-ethyloxamide"),
            ("NNC(=O)C(=O)NN", "oxalohydrazide"),
            ("NNC#N", "cyanohydrazide"),
            ("CNNC#N", "N′-methylcyanohydrazide"),
            ("CCN(C)N(C)C#N", "N′-ethyl-N,N′-dimethylcyanohydrazide"),
            ("CC(C)=NNC#N", "N′-(propan-2-ylidene)cyanohydrazide"),
            ("Clc1ccc(cc1)/C=N/NC#N", "N′-[(E)-(4-chlorophenyl)methylidene]cyanohydrazide"),
            ("OC(=S)Cl", "carbonochloridothioic O-acid"),
            ("SC(=O)F", "carbonofluoridothioic S-acid"),
            ("N#CC#N", "oxalonitrile"),
            ("NC(=O)C(=O)O", "oxamic acid"),
            ("CCNC(=O)C(=O)O", "ethyloxamic acid"),
            ("CCCOC(=O)C(=O)N(CC)CC", "propyl diethyloxamate"),
            ("COC(=O)C(=O)Nc1ccc(F)cc1", "methyl (4-fluoroanilino)(oxo)acetate"),
            ("OC(=O)C(=O)NCc1ccccc1", "benzyloxamic acid"),
            ("OC(=O)C(=O)NC1CC1", "cyclopropyloxamic acid"),
            ("OC#N", "cyanic acid"),
            ("SC#N", "thiocyanic acid"),
            ("[SeH]C#N", "selenocyanic acid"),
            ("OOC#N", "peroxycyanic acid"),
            ("BrC#N", "carbononitridic bromide"),
            ("NS(=O)(=O)O", "sulfamic acid"),
            ("CCNS(=O)(=O)O", "N-ethylsulfamic acid"),
            ("CCNS(=O)(=O)OC", "methyl N-ethylsulfamate"),
            ("O=COC=O", "formic anhydride"),
        ] {
            assert_eq!(name(smi), want, "{smi}");
            let back = crate::names::name_to_structure(want).unwrap_or_else(|| panic!("{want} is not read"));
            assert_eq!(crate::names::structure_names(&back).0.as_deref(), Some(want), "{want} read back");
        }
    }

    /// Esters of cyanic acid and its analogues name the compound unless a senior class is there.
    #[test]
    fn cyanates_and_thiocyanates() {
        for (smi, want) in [
            ("N#CSCC(=O)CC", "2-oxobutyl thiocyanate"),
            ("N#CSc1ccncc1", "pyridin-4-yl thiocyanate"),
            ("N#CSCCCCSC#N", "butane-1,4-diyl bis(thiocyanate)"),
            ("N#COc1cccc(OC#N)c1", "1,3-phenylene dicyanate"),
            ("N#CSCCCC(=O)O", "4-(thiocyanato)butanoic acid"),
            ("N#COc1cccc(c1)C(=O)O", "3-cyanatobenzoic acid"),
            ("N#C[Se]CCC(=O)OC", "methyl 3-(selenocyanato)propanoate"),
            ("N#CSCCOC(=O)CC", "2-(thiocyanato)ethyl propanoate"),
        ] {
            assert_eq!(name(smi), want, "{smi}");
            let back = crate::names::name_to_structure(want).unwrap_or_else(|| panic!("{want} is not read"));
            assert_eq!(crate::names::structure_names(&back).0.as_deref(), Some(want), "{want} read back");
        }
    }

    /// The groups made from oxalic and oxamic acid as prefixes.
    #[test]
    fn oxalo_and_oxamoyl() {
        for (smi, want) in [
            ("OC(=O)C(=O)c1cccc(c1)C(=O)O", "3-oxalobenzoic acid"),
            ("OC(=O)C(=O)Nc1cccc(c1)C(=O)O", "3-(oxaloamino)benzoic acid"),
            ("NC(=O)C(=O)c1cccc(c1)C(=O)O", "3-oxamoylbenzoic acid"),
            ("CCNC(=O)C(=O)c1cccc(c1)C(=O)O", "3-(ethyloxamoyl)benzoic acid"),
            ("CCNC(=O)C(=O)Nc1cccc(c1)C(=O)O", "3-[(ethyloxamoyl)amino]benzoic acid"),
            ("CCNC(=O)C(=O)Cl", "ethyloxamoyl chloride"),
            ("Clc1cccc(c1)NC(=O)C(=O)c1cccc(c1)C(=O)O", "3-[(3-chloroanilino)(oxo)acetyl]benzoic acid"),
            ("OC(=O)C(=O)CCC(=O)O", "2-oxopentanedioic acid"),
        ] {
            assert_eq!(name(smi), want, "{smi}");
            let back = crate::names::name_to_structure(want).unwrap_or_else(|| panic!("{want} is not read"));
            assert_eq!(crate::names::structure_names(&back).0.as_deref(), Some(want), "{want} read back");
        }
    }
}
