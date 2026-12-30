use super::super::back;
use super::*;

/// The parts of a language with the English ones they stand for.
fn parts<const L: usize>() -> back::Parts {
    let mut out = Vec::new();
    for &(en, local) in &table()["parts"] {
        // Portuguese names are read with "-h" joins undone ("carbo-hidrazida"), so are the parts.
        let un = |t: String| if L == PT { t.replace("o-hi", "ohi") } else { t };
        let full = un(local[L].to_string());
        let less = un(short::<L>(local[L]));
        match en.strip_suffix("(e)") {
            Some(stem) if less != full => out.extend([(less, stem.to_string()), (full, format!("{stem}e"))]),
            _ => out.push((full, en.to_string())),
        }
    }
    out
}

/// English readings of a whole name.
fn english<const L: usize>(name: &str, parts: &back::Parts) -> Vec<String> {
    let mut s = name.to_string();
    match L {
        DE => {
            // "3-Ethyl…" → "3-ethyl…"; "N" and "1H" stay.
            let ch: Vec<char> = s.chars().collect();
            if let Some(k) = (0..ch.len()).find(|&k| ch[k].is_uppercase() && ch.get(k + 1).is_some_and(|c| c.is_lowercase())) {
                s = ch[..k].iter().copied().chain(ch[k].to_lowercase()).chain(ch[k + 1..].iter().copied()).collect();
            }
        }
        PT => {
            let ch: Vec<char> = s.chars().collect();
            let letter = |k: usize| ch.get(k).is_some_and(|c| c.is_lowercase());
            let vowel = |k: usize| ch.get(k).is_some_and(|c| "aeiouôí".contains(*c));
            s = (0..ch.len())
                .filter(|&k| {
                    let hyphen = ch[k] == '-' && k > 1 && letter(k - 1) && letter(k - 2) && matches!(ch.get(k + 1), Some('h' | 'i' | 'o')) && letter(k + 2);
                    let double = ch[k] == 's' && k > 1 && ch[k - 1] == 's' && vowel(k - 2) && vowel(k + 1);
                    !hyphen && !double
                })
                .map(|k| ch[k])
                .collect();
        }
        _ => {}
    }
    let read = |s: &str| -> Vec<String> { back::pieces(s, parts).into_iter().map(|p| p.replace("furane", "furan").replace("pyrane", "pyran")).collect() };
    if L == DE {
        if s.ends_with("säure") {
            return read(&s).into_iter().map(|p| format!("{p} acid")).collect();
        }
        let mut out = read(&s);
        if s.ends_with("at") {
            out.extend(back::glued_ester(&s, "yl", parts).into_iter().map(|p| p.replace("furane", "furan").replace("pyrane", "pyran")));
            // "Methyl-(2-phenylethyl)-ethenylphosphonat": groups apart, then the acid.
            if let Some((groups, acid)) = de_groups(&s) {
                let gs: Option<Vec<String>> = groups.iter().map(|g| read(g).into_iter().next()).collect();
                if let (Some(gs), Some(a)) = (gs, read(&acid).into_iter().next()) {
                    out.push(format!("{} {}", gs.join(" "), a));
                }
            }
        }
        return out;
    }
    if let Some(a) = s.strip_prefix(["", "acide ", "ácido ", "ácido "][L]) {
        return read(a).into_iter().map(|p| format!("{p} acid")).collect();
    }
    // "phosphate de méthyle et de 2-phényléthyle" (several groups).
    for and in [" et de ", " et d’", " y ", " e "] {
        // The first group may be the one written "d’" ("…dicarboxylate d’éthyle et de méthyle"),
        // so both joins are tried as the split.
        for sep in [" de ", " d’"] {
        if let Some((acid, groups)) = s.split_once(sep).filter(|(_, g)| g.contains(and)) {
            let gs: Option<Vec<String>> = groups.split(and).map(|g| g.trim_start_matches("d’")).map(|g| read(&g[..g.len() - 1]).into_iter().next()).collect();
            if let (Some(gs), Some(a)) = (gs, read(acid).into_iter().next()) {
                return vec![format!("{} {}", gs.join(" "), a)];
            }
        }
        }
    }
    if let Some((acid, group)) = s.split_once(" de ").or_else(|| s.split_once(" d’")) {
        let group = &group[..group.len() - 1];
        return read(group).iter().take(12).flat_map(|g| read(acid).into_iter().take(40).map(move |a| format!("{g} {a}"))).collect();
    }
    read(&s)
}

fn check<const L: usize>(code: &str) {
    let parts = parts::<L>();
    back::check(code, &|n| english::<L>(n, &parts), &|en| {
        let words: Vec<&str> = en.split(' ').collect();
        let other_class = words.len() > 1 && !en.ends_with("ate") && !en.ends_with(" acid");
        find::<L>("common", en).is_some() || other_class || en.starts_with("cyano ") || salt::<L>(&words).is_some() || complex::<L>(en).is_some()
    });
}

#[test]
fn german_names_read_back() {
    check::<DE>("de");
}

#[test]
fn french_names_read_back() {
    check::<FR>("fr");
}

#[test]
fn spanish_names_read_back() {
    check::<ES>("es");
}

#[test]
fn portuguese_names_read_back() {
    check::<PT>("pt-BR");
}

/// Names of each kind in the four languages. The English one stands for a name Formula made.
#[test]
fn names_in_four_languages() {
    for (en, local) in [
        ("3-methylbutanoic acid", ["3-Methylbutansäure", "acide 3-méthylbutanoïque", "ácido 3-metilbutanoico", "ácido 3-metilbutanoico"]),
        ("ethyl 3-methylbutanoate", ["Ethyl-3-methylbutanoat", "3-méthylbutanoate d’éthyle", "3-metilbutanoato de etilo", "3-metilbutanoato de etila"]),
        ("propan-2-yl acetate", ["(Propan-2-yl)acetat", "acétate de propan-2-yle", "acetato de propan-2-ilo", "acetato de propan-2-ila"]),
        ("hexyl benzoate", ["Hexylbenzoat", "benzoate d’hexyle", "benzoato de hexilo", "benzoato de hexila"]),
        ("dimethyl benzene-1,4-dicarboxylate", ["Dimethyl-benzol-1,4-dicarboxylat", "benzène-1,4-dicarboxylate de diméthyle", "benceno-1,4-dicarboxilato de dimetilo", "benzeno-1,4-dicarboxilato de dimetila"]),
        ("but-3-enal", ["But-3-enal", "but-3-énal", "but-3-enal", "but-3-enal"]),
        ("3-tert-butyl-1H-indole", ["3-tert-Butyl-1H-indol", "3-tert-butyl-1H-indole", "3-terc-butil-1H-indol", "3-terc-butil-1H-indol"]),
        ("tert-butyl acetate", ["tert-Butylacetat", "acétate de tert-butyle", "acetato de terc-butilo", "acetato de terc-butila"]),
        ("N,N-dimethylmethanamine", ["N,N-Dimethylmethanamin", "N,N-diméthylméthanamine", "N,N-dimetilmetanamina", "N,N-dimetilmetanamina"]),
        ("2,3-dihydrofuran", ["2,3-Dihydrofuran", "2,3-dihydrofurane", "2,3-dihidrofurano", "2,3-di-hidrofurano"]),
        ("furan-2-carboxylic acid", ["Furan-2-carbonsäure", "acide furane-2-carboxylique", "ácido furano-2-carboxílico", "ácido furano-2-carboxílico"]),
        ("2-(furan-2-yl)ethan-1-ol", ["2-(Furan-2-yl)ethan-1-ol", "2-(furan-2-yl)éthan-1-ol", "2-(furan-2-il)etan-1-ol", "2-(furan-2-il)etan-1-ol"]),
        ("benzenesulfonic acid", ["Benzolsulfonsäure", "acide benzènesulfonique", "ácido bencenosulfónico", "ácido benzenossulfônico"]),
        ("3-methylhexane", ["3-Methylhexan", "3-méthylhexane", "3-metilhexano", "3-metil-hexano"]),
        ("1,3-diiodobenzene", ["1,3-Diiodbenzol", "1,3-diiodobenzène", "1,3-diyodobenceno", "1,3-di-iodobenzeno"]),
        ("cyclooctane", ["Cyclooctan", "cyclooctane", "ciclooctano", "ciclo-octano"]),
        ("thiirane", ["Thiiran", "thiirane", "tiirano", "tiirano"]),
        ("8-azaspiro[4.5]decane", ["8-Azaspiro[4.5]decan", "8-azaspiro[4.5]décane", "8-azaespiro[4.5]decano", "8-azaespiro[4.5]decano"]),
        ("iron(III) chloride", ["Eisen(III)-chlorid", "chlorure de fer(III)", "cloruro de hierro(III)", "cloreto de ferro(III)"]),
        ("copper(II) sulfate pentahydrate", ["Kupfer(II)-sulfat-Pentahydrat", "sulfate de cuivre(II) pentahydraté", "sulfato de cobre(II) pentahidrato", "sulfato de cobre(II) penta-hidratado"]),
        ("sodium hydrogen carbonate", ["Natriumhydrogencarbonat", "hydrogénocarbonate de sodium", "hidrogenocarbonato de sodio", "hidrogenocarbonato de sódio"]),
        ("sodium 3-methylbutanoate", ["Natrium-3-methylbutanoat", "3-méthylbutanoate de sodium", "3-metilbutanoato de sodio", "3-metilbutanoato de sódio"]),
        ("ammonium iron(II) sulfate", ["Ammoniumeisen(II)-sulfat", "sulfate d’ammonium et de fer(II)", "sulfato de amonio y hierro(II)", "sulfato de amônio e ferro(II)"]),
        ("dinitrogen pentaoxide", ["Distickstoffpentaoxid", "pentaoxyde de diazote", "pentaóxido de dinitrógeno", "pentaóxido de dinitrogênio"]),
        ("carbon disulfide", ["Kohlenstoffdisulfid", "disulfure de carbone", "disulfuro de carbono", "dissulfeto de carbono"]),
        ("tetraamminecopper(II)", ["Tetraamminkupfer(II)", "tétraamminecuivre(II)", "tetraamminacobre(II)", "tetraamincobre(II)"]),
        ("hexacyanidoferrate(II)", ["Hexacyanidoferrat(II)", "hexacyanidoferrate(II)", "hexacianidoferrato(II)", "hexacianidoferrato(II)"]),
        ("acetyl chloride", ["Acetylchlorid", "chlorure d’acétyle", "cloruro de acetilo", "cloreto de acetila"]),
        ("triphenylphosphine oxide", ["Triphenylphosphinoxid", "oxyde de triphénylphosphine", "óxido de trifenilfosfina", "óxido de trifenilfosfina"]),
        ("p-xylene", ["p-Xylol", "p-xylène", "p-xileno", "p-xileno"]),
        // Retained names and classes of 0.0.210.
        ("4′-chlorochalcone", ["4′-Chlorchalkon", "4′-chlorochalcone", "4′-clorochalcona", "4′-clorochalcona"]),
        ("cyclohexyl thiocyanate", ["Cyclohexylthiocyanat", "thiocyanate de cyclohexyle", "tiocianato de ciclohexilo", "tiocianato de ciclo-hexila"]),
        ("N-methylsulfamic acid", ["N-Methylsulfamidsäure", "acide N-méthylsulfamique", "ácido N-metilsulfámico", "ácido N-metilsulfâmico"]),
        ("pyridine-3-carbothiohydrazide", ["Pyridin-3-carbothiohydrazid", "pyridine-3-carbothiohydrazide", "piridina-3-carbotiohidrazida", "piridina-3-carbotio-hidrazida"]),
        ("tert-butyl ethaneperoxoate", ["tert-Butylethanperoxoat", "éthaneperoxoate de tert-butyle", "etanoperoxoato de terc-butilo", "etanoperoxoato de terc-butila"]),
        ("potassium tert-butoxide", ["Kalium-tert-butoxid", "tert-butoxyde de potassium", "terc-butóxido de potasio", "terc-butóxido de potássio"]),
        ("1,4-dihydro-1,4-methanonaphthalene", ["1,4-Dihydro-1,4-methanonaphthalin", "1,4-dihydro-1,4-méthanonaphtalène", "1,4-dihidro-1,4-metanonaftaleno", "1,4-di-hidro-1,4-metanonaftaleno"]),
        ("butane or 2-methylpropane", ["Butan oder 2-Methylpropan", "butane ou 2-méthylpropane", "butano o 2-metilpropano", "butano ou 2-metilpropano"]),
    ] {
        assert_eq!([whole::<DE>(en), whole::<FR>(en), whole::<ES>(en), whole::<PT>(en)].map(|n| n.unwrap_or_default()), local, "{en}");
    }
    assert_eq!(whole::<DE>("3-ethyl-4-unknownylhexane"), None);
    assert_eq!(whole::<FR>("butanoic"), None);
}

/// The prefixes come in the alphabetical order of each language, without its accents, and the
/// numbering follows.
#[test]
fn prefixes_in_their_own_order() {
    for (smiles, local) in [
        ("CCC(CC)C(C)CC", ["3-Ethyl-4-methylhexan", "3-éthyl-4-méthylhexane", "3-etil-4-metilhexano", "3-etil-4-metil-hexano"]),
        ("Clc1ccc(I)cc1", ["1-Chlor-4-iodbenzol", "1-chloro-4-iodobenzène", "1-cloro-4-yodobenceno", "1-cloro-4-iodobenzeno"]),
        ("Cc1ccc(I)cc1", ["1-Iod-4-methylbenzol", "1-iodo-4-méthylbenzène", "1-metil-4-yodobenceno", "1-iodo-4-metilbenzeno"]),
        ("C1CCCCC1c1ccc(Br)cc1", ["1-Brom-4-cyclohexylbenzol", "1-bromo-4-cyclohexylbenzène", "1-bromo-4-ciclohexilbenceno", "1-bromo-4-ciclo-hexilbenzeno"]),
    ] {
        let d = crate::formats::parse_smiles(smiles).unwrap();
        let got = ["de", "fr", "es", "pt-BR"].map(|c| super::super::names(super::super::grammar(c), || crate::names::structure_names(&d)).0.unwrap_or_default());
        assert_eq!(got, local, "{smiles}");
    }
}

/// Which parts of English names have no translation: FORMULA_NAMES_IN (one English name per
/// line), counts printed per part.
#[test]
#[ignore]
fn debug_untranslated_parts() {
    let Some(f) = std::env::var_os("FORMULA_NAMES_IN") else { return };
    let mut count: std::collections::HashMap<String, usize> = Default::default();
    for n in std::fs::read_to_string(f).unwrap().lines() {
        if whole::<FR>(n).is_some() {
            *count.entry("(whole now ok)".into()).or_default() += 1;
            continue;
        }
        let mut found = false;
        for w in n.split(|c: char| " -,()[]{}′'".contains(c) || c.is_ascii_digit()).filter(|w| w.len() > 2) {
            if piece::<FR>(w).is_none() && piece::<FR>(&format!("{w}e")).is_none() {
                *count.entry(w.to_string()).or_default() += 1;
                found = true;
            }
        }
        if !found {
            *count.entry("(each part ok, whole fails)".into()).or_default() += 1;
        }
    }
    let mut v: Vec<_> = count.into_iter().collect();
    v.sort_by(|a, b| b.1.cmp(&a.1));
    for (w, k) in v.iter().take(60) {
        println!("{k:5} {w}");
    }
}

#[test]
#[ignore]
fn debug_untranslated_list() {
    let Some(f) = std::env::var_os("FORMULA_NAMES_IN") else { return };
    for n in std::fs::read_to_string(f).unwrap().lines() {
        if whole::<FR>(n).is_none() {
            println!("LEFT {n}");
        }
    }
}

/// German ester groups written apart: "methyl-(2-phenylethyl)-ethenylphosphonat" →
/// (["methyl", "2-phenylethyl"], "ethenylphosphonat").
fn de_groups(s: &str) -> Option<(Vec<String>, String)> {
    let mut parts: Vec<String> = Vec::new();
    let mut depth = 0i32;
    let mut cur = String::new();
    for c in s.chars() {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            _ => {}
        }
        if c == '-' && depth == 0 && (cur.ends_with("yl") || cur.ends_with(')') || cur.ends_with(']')) {
            parts.push(std::mem::take(&mut cur));
        } else {
            cur.push(c);
        }
    }
    let acid = cur;
    if parts.len() < 2 {
        return None;
    }
    let unwrap = |g: &str| g.strip_prefix(['(', '[']).and_then(|x| x.strip_suffix([')', ']'])).map(str::to_string).unwrap_or_else(|| g.to_string());
    Some((parts.iter().map(|g| unwrap(g)).collect(), acid))
}
