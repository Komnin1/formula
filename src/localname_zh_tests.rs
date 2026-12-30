use super::super::back;
use super::*;

/// The words a Chinese name is made of, with what each can be in English. "(e)" is an "e" that
/// English drops before a vowel. Chains are read by `chain`, which looks at what follows them.
fn words() -> Vec<(String, Vec<String>)> {
    let mut all: HashMap<String, Vec<String>> = HashMap::new();
    let mut add = |zh: String, en: String| {
        let e = all.entry(zh).or_default();
        if !e.contains(&en) {
            e.push(en);
        }
    };
    for &(en, zh) in &table()["parts"] {
        let en = en.trim_end_matches(['$', '&']);
        // Chains and rings with other atoms are read on their own; so are the numbers.
        if zh.contains(['~', '^', '*', '@', '#', '·']) || zh.chars().count() == 1 && CHAINS.contains(zh) || zh.starts_with('%') || matches!(en, "tert" | "sec") {
            continue;
        }
        let zh = zh.trim_start_matches(['+', '!']);
        add(zh.to_string(), en.to_string());
        if let Some(short) = zh.strip_suffix('基').filter(|s| !s.is_empty()) {
            for (o, e) in [("氧", "oxy"), ("硫", "sulfanyl"), ("硒", "selanyl"), ("碲", "tellanyl")] {
                add(format!("{short}{o}基"), format!("{en}{e}"));
            }
        }
    }
    for (zh, en) in [
        ("氧基", "oxy"), ("硫基", "sulfanyl"), ("硒基", "selanyl"), ("碲基", "tellanyl"), ("巯基", "sulfanyl"), ("氢硒基", "selanyl"), ("氢碲基", "tellanyl"), ("羟甲基", "hydroxymethyl"), ("氨甲基", "aminomethyl"),
        ("酚", "ol"), ("硫酚", "thiol"), ("硒酚", "selenol"), ("铵", "aminium"), ("叔", "tert-"), ("仲", "sec-"), ("五", "penta"), ("六", "hexa"), ("七", "hepta"), ("八", "octa"), ("九", "nona"),
        ("十", "deca"), ("十一", "undeca"), ("十二", "dodeca"), ("十四", "tetradeca"), ("十六", "hexadeca"), ("甲酸", "formic"), ("甲醛", "formaldehyde"),
    ] {
        add(zh.into(), en.into());
    }
    // Rings with other atoms, under the names `ring` gives them.
    const ATOMS: &[(&str, char)] = &[("ox", '氧'), ("thi", '硫'), ("selen", '硒'), ("tellur", '碲'), ("az", '氮'), ("phosph", '磷'), ("ars", '砷'), ("stib", '锑'), ("sil", '硅'), ("germ", '锗'), ("stann", '锡'), ("plumb", '铅'), ("bor", '硼')];
    const ENDS: &[(&str, usize, char)] = &[
        ("irane", 3, 's'), ("iridine", 3, 's'), ("irene", 3, 'u'), ("irine", 3, 'u'), ("etane", 4, 's'), ("etidine", 4, 's'), ("ete", 4, 'u'), ("olane", 5, 's'), ("olidine", 5, 'i'), ("ole", 5, 'u'), ("ane", 6, 's'), ("inane", 6, 's'),
        ("ine", 6, 'u'), ("inine", 6, 'u'), ("epane", 7, 's'), ("epine", 7, 'u'), ("ocane", 8, 's'), ("ocine", 8, 'u'), ("onane", 9, 's'), ("onine", 9, 'u'), ("ecane", 10, 's'), ("ecine", 10, 'u'),
    ];
    let of = |n: usize| ["", "", "di", "tri", "tetra"][n];
    for (k, a) in ATOMS.iter().enumerate() {
        add(format!("{}杂", a.1), format!("{}a", a.0));
        for n in 1..=4 {
            for (end, size, kind) in ENDS {
                let nitrogen = end.contains("id") || *end == "irine" || *end == "ine";
                let en = |first: &str, last: &str| format!("{first}{last}{}(e)", end.trim_end_matches('e'));
                // All ways the double bonds can fall.
                let mut put = |atoms: &[(usize, char)], en: String| {
                    if *kind == 'u' && ring(atoms, *size, 's', &[]).is_some() {
                        let sat = ring(atoms, *size, 's', &[]).unwrap();
                        for d in 1..=4 {
                            add(format!("{}{}烯", sat.trim_end_matches('烷'), times(d)), en.clone());
                        }
                    }
                    if let Some(zh) = ring(atoms, *size, *kind, &[]) {
                        add(zh, en);
                    }
                };
                if n == 1 && (!nitrogen || a.0 == "az") || n > 1 && (!nitrogen || a.0 == "az" || *end == "ine" && k < 4) {
                    put(&[(n, a.1)], en(of(n), a.0));
                }
                for b in &ATOMS[k + 1..] {
                    for m in 1..=3 {
                        if n < 3 && (!nitrogen || b.0 == "az" || *end == "ine") {
                            put(&[(n, a.1), (m, b.1)], en(&format!("{}{}{}", of(n), a.0, if m == 1 && b.0 == "az" { "" } else { "a" }), &format!("{}{}", of(m), b.0)));
                        }
                    }
                }
            }
        }
    }
    for (m, en) in [("硅", "sil"), ("锗", "germ"), ("锡", "stann"), ("铅", "plumb"), ("砷", "ars"), ("锑", "stib")] {
        add(format!("{m}烷"), format!("{en}an(e)"));
        add(format!("{m}基"), format!("{en}yl"));
        add(format!("{m}氧基"), format!("{en}yloxy"));
        for n in 2..=4 {
            let di = of(n);
            add(format!("{}{m}烷", nth(CHAINS, n).unwrap()), format!("{di}{en}an(e)"));
            add(format!("{}{m}氧烷", times(n)), format!("{di}{en}oxan(e)"));
            add(format!("{}{m}硫烷", times(n)), format!("{di}{en}athian(e)"));
        }
    }
    let mut all: Vec<_> = all.into_iter().collect();
    all.sort_by_key(|w| std::cmp::Reverse(w.0.chars().count()));
    all
}

/// A chain at the start of `s`: its English, and the rest. "丁-2-醇" is "butan-2-ol", "丁-1,3-二烯"
/// "buta-1,3-diene".
fn chain(s: &str) -> Option<(String, &str)> {
    const LONG: &[(&str, &str)] = &[
        ("二十一", "henicos"), ("二十二", "docos"), ("二十三", "tricos"), ("二十四", "tetracos"), ("二十五", "pentacos"), ("二十六", "hexacos"), ("二十七", "heptacos"), ("二十八", "octacos"), ("二十九", "nonacos"), ("三十一", "hentriacont"), ("三十二", "dotriacont"), ("三十三", "tritriacont"), ("三十四", "tetratriacont"), ("三十五", "pentatriacont"), ("三十六", "hexatriacont"), ("三十七", "heptatriacont"), ("三十八", "octatriacont"), ("三十九", "nonatriacont"), ("四十一", "hentetracont"), ("四十二", "dotetracont"), ("四十三", "tritetracont"), ("四十四", "tetratetracont"), ("四十五", "pentatetracont"), ("四十六", "hexatetracont"), ("四十七", "heptatetracont"), ("四十八", "octatetracont"), ("四十九", "nonatetracont"), ("五十一", "henpentacont"), ("五十二", "dopentacont"), ("五十三", "tripentacont"), ("五十四", "tetrapentacont"), ("五十五", "pentapentacont"), ("五十六", "hexapentacont"), ("五十七", "heptapentacont"), ("五十八", "octapentacont"), ("五十九", "nonapentacont"), ("三十", "triacont"), ("四十", "tetracont"), ("五十", "pentacont"), ("六十", "hexacont"),
        ("二十", "icos"), ("十一", "undec"), ("十二", "dodec"), ("十三", "tridec"), ("十四", "tetradec"), ("十五", "pentadec"), ("十六", "hexadec"), ("十七", "heptadec"), ("十八", "octadec"), ("十九", "nonadec"),
        ("甲", "meth"), ("乙", "eth"), ("丙", "prop"), ("丁", "but"), ("戊", "pent"), ("己", "hex"), ("庚", "hept"), ("辛", "oct"), ("壬", "non"), ("癸", "dec"),
    ];
    let (zh, en) = LONG.iter().find(|l| s.starts_with(l.0))?;
    let mut rest = &s[zh.len()..];
    let long = zh.chars().count() >= 2;
    if let Some(r) = rest.strip_prefix('碳').filter(|_| long) {
        rest = r;
    } else if let Some(r) = rest.strip_prefix('烷') {
        for (o, e) in [("基", "yl"), ("氧基", "yloxy"), ("硫基", "ylsulfanyl")] {
            if let Some(r) = r.strip_prefix(o).filter(|_| long) {
                return Some((format!("{en}{e}"), r));
            }
        }
        return Some((format!("{en}an(e)"), r));
    } else if long {
        return None;
    }
    if rest.starts_with('并') {
        return Some((format!("{en}a"), &rest["并".len()..]));
    }
    for (o, e) in [("基", "yl"), ("氧基", "yloxy"), ("硫基", "ylsulfanyl"), ("硒基", "ylselanyl"), ("碲基", "yltellanyl")] {
        if let Some(r) = rest.strip_prefix(o) {
            return Some((format!("{en}{e}"), r));
        }
    }
    // What the chain has: a double bond, or an ending.
    let mut far = rest;
    if let Some(r) = rest.strip_prefix('-') {
        far = &r[r.find('-')? + 1..];
    }
    let bare = far.trim_start_matches(|c| NUMBERS.contains(c));
    if bare.starts_with(['烯', '炔']) {
        return Some((format!("{en}{}", if bare.len() < far.len() { "a" } else { "" }), rest));
    }
    // "甲亚基" is "methylidene".
    if rest.starts_with("亚基") { Some((en.to_string(), rest)) } else { Some((format!("{en}an(e)"), rest)) }
}

/// English readings of a name or a part of one, the likeliest first.
fn read(s: &str, words: &[(String, Vec<String>)], known: &mut HashMap<String, Vec<String>>) -> Vec<String> {
    if s.is_empty() {
        return vec![String::new()];
    }
    if let Some(r) = known.get(s) {
        return r.clone();
    }
    let mut out: Vec<String> = Vec::new();
    let mut heads: Vec<(String, &str)> = Vec::new();
    let c = s.chars().next().unwrap();
    if c.is_ascii() || "′″‴⁰¹²³⁴⁵⁶⁷⁸⁹λ".contains(c) {
        heads.push((c.to_string(), &s[c.len_utf8()..]));
    } else {
        for (zh, en) in words {
            if let Some(rest) = s.strip_prefix(zh.as_str()) {
                for e in en {
                    // "bis" and "tris" only stand before a bracket.
                    if matches!(&e[..], "bis" | "tris" | "tetrakis" | "pentakis" | "hexakis") && !rest.starts_with(['(', '[', '{']) {
                        continue;
                    }
                    heads.push((e.clone(), rest));
                }
            }
        }
        heads.extend(chain(s));
    }
    for (head, rest) in heads {
        for tail in read(rest, words, known) {
            let t = format!("{head}{tail}");
            if !out.contains(&t) {
                out.push(t);
            }
        }
        if out.len() > 60 {
            break;
        }
    }
    out.truncate(60);
    known.insert(s.to_string(), out.clone());
    out
}

/// English readings of a whole name.
fn english(name: &str, words: &[(String, Vec<String>)]) -> Vec<String> {
    let finish = |o: String| {
        let mut o = o;
        while let Some(k) = o.find("(e)") {
            let next = o[k + 3..].replace("H)", "").chars().find(|c| c.is_ascii_lowercase() || ")]} ".contains(*c));
            o.replace_range(k..k + 3, if next.is_some_and(|c| "aeiouy".contains(c)) { "" } else { "e" });
        }
        o.replace("furane", "furan").replace("pyrane", "pyran")
    };
    let mut known = HashMap::new();
    let mut read = |s: &str| -> Vec<String> { read(s, words, &mut known).into_iter().map(finish).collect() };
    if let Some(ester) = name.strip_suffix('酯') {
        let mut out = Vec::new();
        for (k, _) in ester.match_indices('酸') {
            let (acid, group) = ester.split_at(k + '酸'.len_utf8());
            let group = if group.ends_with('基') { group.to_string() } else { format!("{group}基") };
            for g in read(&group).iter().take(12) {
                out.extend(read(acid).iter().filter_map(|a| Some(format!("{g} {}ate", a.strip_suffix("ic")?))).take(20));
            }
        }
        return out;
    }
    let all = read(name);
    if name.ends_with('酸') { all.into_iter().map(|p| format!("{p} acid")).collect() } else { all }
}

#[test]
fn chinese_names_read_back() {
    let words = words();
    back::check("zh-CN", &|n| english(n, &words), &|en| {
        let words: Vec<&str> = en.split(' ').collect();
        let other_class = words.len() > 1 && !en.ends_with("ate") && !en.ends_with(" acid");
        find("common", en).is_some() || other_class || en.starts_with("cyano ") || salt(&words).is_some() || complex(en).is_some()
    });
}

/// Names of each kind. The English one stands for a name Formula made.
#[test]
fn names_in_chinese() {
    for (en, zh) in [
        // Chains: 烷 goes before an ending; 碳 comes before a double bond after a number.
        ("butane", "丁烷"),
        ("butan-2-ol", "丁-2-醇"),
        ("ethanol", "乙醇"),
        ("ethane-1,2-diol", "乙-1,2-二醇"),
        ("propan-2-one", "丙-2-酮"),
        ("butane-2-thiol", "丁-2-硫醇"),
        ("N,N-dimethylmethanamine", "N,N-二甲基甲胺"),
        ("but-2-ene", "丁-2-烯"),
        ("buta-1,3-diene", "丁-1,3-二烯"),
        ("hexa-1,3,5-triene", "己-1,3,5-三烯"),
        ("deca-1,3-diene", "癸-1,3-二烯"),
        ("tetradeca-1,3-diene", "十四碳-1,3-二烯"),
        ("dodecan-1-ol", "十二烷-1-醇"),
        ("octadec-9-enoic acid", "十八碳-9-烯酸"),
        ("1-(dodecyloxy)dodecane", "1-(十二烷氧基)十二烷"),
        ("didodecyl benzene-1,2-dicarboxylate", "苯-1,2-二甲酸二(十二烷基)酯"),
        ("cyclohexan-1-ol", "环己-1-醇"),
        ("cyclohex-2-en-1-one", "环己-2-烯-1-酮"),
        ("cyclohexane-1-carboxylic acid", "环己烷-1-甲酸"),
        ("bicyclo[2.2.1]hept-2-ene", "双环[2.2.1]庚-2-烯"),
        ("8-azaspiro[4.5]decane", "8-氮杂螺[4.5]癸烷"),
        // Groups.
        ("3-tert-butyl-1H-indole", "3-叔丁基-1H-吲哚"),
        ("1,1-ditert-butylcyclopentane", "1,1-二叔丁基环戊烷"),
        ("4-(methylsulfanyl)aniline", "4-(甲硫基)苯胺"),
        ("2-sulfanylbenzoic acid", "2-巯基苯甲酸"),
        ("2-(hydroxymethyl)phenol", "2-(羟甲基)苯酚"),
        ("pentafluorobenzene", "五氟苯"),
        ("benzene-1,4-diol", "苯-1,4-二酚"),
        ("benzenethiol", "苯硫酚"),
        ("naphthalen-1-ol", "萘-1-酚"),
        ("phenylmethanol", "苯基甲醇"),
        // Rings.
        ("1,2,3,4-tetrahydroquinoline", "1,2,3,4-四氢喹啉"),
        ("1,2,3,4,4a,5,6,7,8,8a,9,10,10a,10b-tetradecahydrophenanthrene", "1,2,3,4,4a,5,6,7,8,8a,9,10,10a,10b-十四氢菲"),
        ("cyclopenta[b]pyridine", "环戊并[b]吡啶"),
        ("thieno[3,4-d]imidazole", "噻吩并[3,4-d]咪唑"),
        ("oxirane", "氧杂环丙烷"),
        ("2H-azirine", "2H-氮杂环丙烯"),
        ("thiolane", "硫杂环戊烷"),
        ("1,4-dioxane", "1,4-二氧杂环己烷"),
        ("1,4-dioxine", "1,4-二噁英"),
        ("4H-1,3-dioxine", "4H-1,3-二噁英"),
        ("2H-1,3-benzodioxole", "2H-1,3-苯并二氧杂环戊烯"),
        ("1,3-dithiol-2-one", "1,3-二硫杂环戊烯-2-酮"),
        ("ethane-1,2-dithiol", "乙-1,2-二硫醇"),
        ("1,2,4-oxadiazole", "1,2,4-噁二唑"),
        ("1,3-thiazolidin-2-one", "1,3-噻唑烷-2-酮"),
        ("1,3,5-triazine", "1,3,5-三嗪"),
        ("1H-1,4-benzodiazepine", "1H-1,4-苯并二氮杂䓬"),
        ("azocine", "氮杂环辛四烯"),
        ("1,4-dithiocine", "1,4-二硫杂环辛三烯"),
        ("1,5-dithiocine", "1,5-二硫杂环辛二烯"),
        ("trimethyl(phenyl)silane", "三甲基(苯基)硅烷"),
        ("hexamethyldisiloxane", "六甲基二硅氧烷"),
        ("pyridinium", "吡啶鎓"),
        ("N,N,N-trimethylmethanaminium", "N,N,N-三甲基甲铵"),
        // Acids, esters, ions.
        ("3-methylbutanoic acid", "3-甲基丁酸"),
        ("hexanedioic acid", "己二酸"),
        ("prop-2-enoic acid", "丙-2-烯酸"),
        ("methanesulfonic acid", "甲磺酸"),
        ("phenylboronic acid", "苯基硼酸"),
        ("ethyl 3-methylbutanoate", "3-甲基丁酸乙酯"),
        ("2-chloroethyl acetate", "乙酸2-氯乙酯"),
        ("propan-2-yl acetate", "乙酸丙-2-基酯"),
        ("dimethyl benzene-1,4-dicarboxylate", "苯-1,4-二甲酸二甲酯"),
        ("ethane-1,2-diyl diacetate", "二乙酸乙-1,2-二基酯"),
        ("butanoate", "丁酸根"),
        // Salts and other inorganic compounds.
        ("iron(III) chloride", "氯化铁(III)"),
        ("copper(II) sulfate pentahydrate", "五水合硫酸铜(II)"),
        ("sodium hydrogen carbonate", "碳酸氢钠"),
        ("potassium dihydrogen phosphate", "磷酸二氢钾"),
        ("aluminium potassium sulfate", "硫酸铝钾"),
        ("sodium 3-methylbutanoate", "3-甲基丁酸钠"),
        ("sodium ethanolate", "乙醇钠"),
        ("sodium phenolate", "苯酚钠"),
        ("dinitrogen pentaoxide", "五氧化二氮"),
        ("carbon disulfide", "二硫化碳"),
        // Complexes.
        ("tetraamminecopper(II)", "四氨合铜(II)"),
        ("dichloridobis(triphenylphosphine)palladium(II)", "二氯·双(三苯基膦)合钯(II)"),
        ("(η⁶-benzene)tricarbonylchromium", "(η⁶-苯)·三羰基合铬"),
        ("hexacyanidoferrate(II)", "六氰合铁(II)酸根"),
        ("potassium hexacyanidoferrate(II)", "六氰合铁(II)酸钾"),
        // Names of two organic parts.
        ("acetyl chloride", "乙酰氯"),
        ("3-methylbutanoyl chloride", "3-甲基丁酰氯"),
        ("benzyl cyanide", "苄基氰"),
        ("triphenylphosphine oxide", "三苯基氧化膦"),
        ("p-xylene", "对二甲苯"),
        // Retained names and classes of 0.0.210.
        ("4′-chlorochalcone", "4′-氯查耳酮"),
        ("cyclohexyl thiocyanate", "硫氰酸环己酯"),
        ("N-methylsulfamic acid", "N-甲基氨基磺酸"),
        ("pyridine-3-carbothiohydrazide", "吡啶-3-硫代甲酰肼"),
        ("sodium methoxide", "甲醇钠"),
        ("methoxide", "甲醇根"),
        ("1,4-dihydro-1,4-methanonaphthalene", "1,4-二氢-1,4-甲桥萘"),
        ("butane or 2-methylpropane", "丁烷或2-甲基丙烷"),
    ] {
        assert_eq!(whole(en).unwrap_or_default(), zh, "{en}");
    }
    assert_eq!(whole("3-ethyl-4-unknownylhexane"), None);
    assert_eq!(whole("butanoic"), None);
}

/// The prefixes stay in the English order, and so does the numbering.
#[test]
fn prefixes_in_the_english_order() {
    for (smiles, zh) in [("CCC(CC)C(C)CC", "3-乙基-4-甲基己烷"), ("Cc1ccc(I)cc1", "1-碘-4-甲基苯"), ("Clc1ccc(Br)cc1", "1-溴-4-氯苯")] {
        let d = crate::formats::parse_smiles(smiles).unwrap();
        assert_eq!(super::super::names(super::super::grammar("zh-CN"), || crate::names::structure_names(&d)).0.as_deref(), Some(zh), "{smiles}");
    }
}

/// Two compounds never share a name.
#[test]
fn different_names_stay_different() {
    let mut seen: HashMap<String, String> = HashMap::new();
    for s in back::structures() {
        let Ok(d) = crate::formats::parse_smiles(&s) else { continue };
        let Some(en) = crate::names::structure_names(&d).0 else { continue };
        let Some(zh) = whole(&en) else { continue };
        if let Some(other) = seen.insert(zh.clone(), en.clone()) {
            assert_eq!(other, en, "{zh}");
        }
    }
}
