use super::super::back;
use super::*;

/// Kana, Korean syllables and the few Chinese characters as small letters, so that parts meeting
/// inside a syllable can be told apart again: a consonant and its vowel are two letters.
fn letters<const L: usize>(s: &str) -> String {
    let mut out = String::new();
    for c in s.chars() {
        if let Some((first, vowel, last)) = jamo(c) {
            out.push(char::from_u32('а' as u32 + first).unwrap());
            out.push(char::from_u32('a' as u32 + vowel).unwrap());
            if last > 0 {
                out.push(char::from_u32('ա' as u32 + last).unwrap());
            }
            continue;
        }
        const ROWS: &[(&str, &str)] = &[
            ("アイウエオ", ""), ("カキクケコ", "k"), ("ガギグゲゴ", "g"), ("サシスセソ", "s"), ("ザジズゼゾ", "z"), ("タチツテト", "t"), ("ダヂヅデド", "d"), ("ナニヌネノ", "n"), ("ハヒフヘホ", "h"),
            ("バビブベボ", "b"), ("パピプペポ", "p"), ("マミムメモ", "m"), ("ラリルレロ", "r"), ("ヤ ユ ヨ", "y"),
        ];
        if let Some((k, row)) = ROWS.iter().find_map(|(r, k)| Some((r.chars().position(|x| x == c)?, k))) {
            out += row;
            out.push("aiueo".as_bytes()[k] as char);
        } else if let Some(k) = "ァィゥェォ".chars().position(|x| x == c) {
            // "ファ" is "f" and "a"; "ホ" stands for both "ho" and "fo".
            out.truncate(out.len() - 2);
            out.push('h');
            out.push("aiueo".as_bytes()[k] as char);
        } else if c == 'ン' {
            out.push('ñ');
        } else if c == 'ー' {
            out.push('ō');
        } else if (c as u32) >= 0x4E00 {
            for k in [12, 8, 4, 0] {
                out.push(char::from_u32('ა' as u32 + ((c as u32 >> k) & 15)).unwrap());
            }
            out.push('ß');
        } else {
            out.push(c);
        }
    }
    out
}

/// The parts with the English ones they stand for, in every form they take beside other parts.
fn parts<const L: usize>() -> back::Parts {
    let mut out = Vec::new();
    for (en, local) in &table()["parts"] {
        let local = local[L];
        if local == "-" {
            continue;
        }
        if local.is_ascii() && local.len() > 2 {
            out.push((local.to_string(), en.to_string()));
            continue;
        }
        let forms = match en.strip_suffix("(e)") {
            Some(stem) if short::<L>(local) != local => vec![(short::<L>(local), stem.to_string()), (local.to_string(), format!("{stem}e"))],
            _ => vec![(local.to_string(), en.to_string())],
        };
        for (local, en) in forms {
            for before in FOLLOWERS[L] {
                // The part after a consonant that waits for it, without that consonant.
                let mut w = before.to_string();
                join::<L>(&mut w, &local);
                let start = if L == KO { 'а'.len_utf8() } else { before.len() };
                for after in NEXT[L] {
                    let mut w = w.clone();
                    join::<L>(&mut w, after);
                    if after.is_empty() {
                        w = settled::<L>(w);
                    }
                    let w = letters::<L>(&w);
                    let end = letters::<L>(&settled::<L>(after.to_string()));
                    let end = if L == KO { end.get('а'.len_utf8()..).unwrap_or("") } else { &end[..] };
                    let cut = if after.is_empty() { Some(&w[..]) } else { w.strip_suffix(end) };
                    let cut = cut.map(|c| if before.is_empty() { c } else { c.get(start..).unwrap_or("") });
                    if let Some(c) = cut.filter(|c| !c.is_empty()) {
                        if !out.contains(&(c.to_string(), en.clone())) {
                            out.push((c.to_string(), en.clone()));
                        }
                    }
                }
            }
        }
    }
    out
}

/// What a part can come after and before: nothing, and a consonant that waits or a vowel.
const FOLLOWERS: [&[&str]; 2] = [&["", "p"], &["", "ㅍ"]];
const NEXT: [&[&str]; 2] = [&["", "a", "i", "e", "o"], &["", "아", "일", "엔", "안"]];

/// English readings of a whole name.
fn english<const L: usize>(name: &str, parts: &back::Parts) -> Vec<String> {
    let read = |s: &str| -> Vec<String> { back::pieces(&letters::<L>(s), parts).into_iter().map(|p| p.replace("furane", "furan").replace("pyrane", "pyran")).collect() };
    let acid = ["酸", "산"][L];
    let mut out = Vec::new();
    if let Some(a) = name.strip_suffix(["イオン", " 이온"][L]) {
        return read(a).into_iter().map(|p| format!("{}ate", p.trim_end_matches("ic"))).collect();
    }
    if name.ends_with(acid) {
        out.extend(read(name).into_iter().map(|p| format!("{p} acid")));
    }
    // An ester: the group follows the acid.
    for (k, _) in name.match_indices(acid) {
        let group = name[k + acid.len()..].trim_start();
        if group.is_empty() {
            continue;
        }
        for g in read(group).iter().take(12) {
            out.extend(read(&name[..k + acid.len()]).iter().filter_map(|a| Some(format!("{g} {}ate", a.strip_suffix("ic")?))).take(40));
        }
    }
    out.extend(read(name));
    out
}

fn check<const L: usize>(code: &str) {
    let parts = parts::<L>();
    back::check(code, &|n| english::<L>(n, &parts), &|en| {
        let words: Vec<&str> = en.split(' ').collect();
        let other_class = words.len() > 1 && !en.ends_with("ate") && !en.ends_with(" acid");
        // An ester of a polybasic acid, every alkyl group its own word ("ethyl methyl
        // butanedioate"): these two languages have no name of their own for it yet.
        let poly_ester = words.len() > 2 && en.ends_with("ate");
        find::<L>("common", en).is_some() || other_class || poly_ester || en.starts_with("cyano ") || salt::<L>(&words).is_some() || complex::<L>(en).is_some()
    });
}

#[test]
fn japanese_names_read_back() {
    check::<JA>("ja");
}

#[test]
fn korean_names_read_back() {
    check::<KO>("ko");
}

/// Names of each kind in the two languages. The English one stands for a name Formula made.
#[test]
fn names_in_japanese_and_korean() {
    for (en, local) in [
        // Parts meeting inside a syllable, and parts that keep to themselves.
        ("butan-2-ol", ["ブタン-2-オール", "뷰탄-2-올"]),
        ("ethanol", ["エタノール", "에탄올"]),
        ("methanamine", ["メタンアミン", "메탄아민"]),
        ("hexanal", ["ヘキサナール", "헥산알"]),
        ("cyclohexane", ["シクロヘキサン", "사이클로헥세인"]),
        ("decane", ["デカン", "데케인"]),
        ("2-decylfuran", ["2-デシルフラン", "2-데실퓨란"]),
        ("ethyne", ["エチン", "에타인"]),
        ("ethane-1,2-diol", ["エタン-1,2-ジオール", "에테인-1,2-다이올"]),
        // A stem before a locant.
        ("but-2-ene", ["ブタ-2-エン", "뷰트-2-엔"]),
        ("non-1-ene", ["ノナ-1-エン", "논-1-엔"]),
        ("cyclohex-2-en-1-one", ["シクロヘキサ-2-エン-1-オン", "사이클로헥스-2-엔-1-온"]),
        ("buta-1,3-diene", ["ブタ-1,3-ジエン", "뷰타-1,3-다이엔"]),
        ("1,1-ditert-butylcyclopentane", ["1,1-ジtert-ブチルシクロペンタン", "1,1-다이tert-뷰틸사이클로펜테인"]),
        // Rings.
        ("oxolane", ["オキソラン", "옥솔레인"]),
        ("thiolane", ["チオラン", "싸이올레인"]),
        ("2-(oxiran-2-yl)-1,3-thiazole", ["2-(オキシラン-2-イル)-1,3-チアゾール", "2-(옥시란-2-일)-1,3-싸이아졸"]),
        ("1,3-benzoxazole", ["1,3-ベンゾオキサゾール", "1,3-벤족사졸"]),
        ("1,4-dioxane", ["1,4-ジオキサン", "1,4-다이옥세인"]),
        ("silole", ["シロール", "실롤"]),
        ("phosphinine", ["ホスフィニン", "포스피닌"]),
        // Acids, esters, ions.
        ("3-methylbutanoic acid", ["3-メチルブタン酸", "3-메틸뷰탄산"]),
        ("hexanedioic acid", ["ヘキサン二酸", "헥세인다이오산"]),
        ("prop-2-enoic acid", ["プロパ-2-エン酸", "프로프-2-엔산"]),
        ("4-nitrobenzoic acid", ["4-ニトロ安息香酸", "4-나이트로벤조산"]),
        ("ethyl 3-methylbutanoate", ["3-メチルブタン酸エチル", "3-메틸뷰탄산 에틸"]),
        ("propan-2-yl acetate", ["酢酸プロパン-2-イル", "아세트산 프로판-2-일"]),
        ("dimethyl benzene-1,4-dicarboxylate", ["ベンゼン-1,4-ジカルボン酸ジメチル", "벤젠-1,4-다이카복실산 다이메틸"]),
        ("ethane-1,2-diyl diacetate", ["二酢酸エタン-1,2-ジイル", "다이아세트산 에테인-1,2-다이일"]),
        ("butanoate", ["ブタン酸イオン", "뷰탄산 이온"]),
        ("2-(trimethylammonium)acetate", ["2-(トリメチルアンモニウム)アセタート", "2-(트라이메틸암모늄)아세테이트"]),
        ("pyridinium", ["ピリジニウム", "피리디늄"]),
        ("imidazolium", ["イミダゾリウム", "이미다졸륨"]),
        ("N-methylacetamide", ["N-メチルアセトアミド", "N-메틸아세트아마이드"]),
        // Salts and other inorganic compounds.
        ("iron(III) chloride", ["塩化鉄(III)", "염화 철(III)"]),
        ("copper(II) sulfate pentahydrate", ["硫酸銅(II)五水和物", "황산 구리(II) 오수화물"]),
        ("sodium hydrogen carbonate", ["炭酸水素ナトリウム", "탄산수소 소듐"]),
        ("potassium dihydrogen phosphate", ["リン酸二水素カリウム", "인산이수소 포타슘"]),
        ("sodium 3-methylbutanoate", ["3-メチルブタン酸ナトリウム", "3-메틸뷰탄산 소듐"]),
        ("aluminium potassium sulfate", ["硫酸アルミニウムカリウム", "황산 알루미늄 포타슘"]),
        ("dinitrogen pentaoxide", ["五酸化二窒素", "오산화 이질소"]),
        ("carbon disulfide", ["二硫化炭素", "이황화 탄소"]),
        ("sodium ethanolate", ["ナトリウムエタノラート", "소듐 에탄올레이트"]),
        ("potassium 2-methylpropan-2-olate", ["カリウム=2-メチルプロパン-2-オラート", "포타슘 2-메틸프로판-2-올레이트"]),
        // Complexes.
        ("tetraamminecopper(II)", ["テトラアンミン銅(II)", "테트라암민구리(II)"]),
        ("hexacyanidoferrate(II)", ["ヘキサシアニド鉄(II)酸イオン", "헥사사이아니도철(II)산 이온"]),
        ("potassium hexacyanidoferrate(II)", ["ヘキサシアニド鉄(II)酸カリウム", "헥사사이아니도철(II)산 포타슘"]),
        // Names of two organic parts.
        ("acetyl chloride", ["塩化アセチル", "염화 아세틸"]),
        ("3-methylbutanoyl chloride", ["3-メチルブタノイル=クロリド", "염화 3-메틸뷰탄오일"]),
        ("4-ethanoylphenol", ["4-エタノイルフェノール", "4-에탄오일페놀"]),
        ("triphenylphosphine oxide", ["トリフェニルホスフィンオキシド", "트라이페닐포스핀 옥사이드"]),
        ("p-xylene", ["p-キシレン", "p-자일렌"]),
        // Retained names and classes of 0.0.210.
        ("4′-chlorochalcone", ["4′-クロロカルコン", "4′-클로로칼콘"]),
        ("cyclohexyl thiocyanate", ["チオシアン酸シクロヘキシル", "싸이오사이안산 사이클로헥실"]),
        ("N-methylsulfamic acid", ["N-メチルスルファミン酸", "N-메틸설팜산"]),
        ("pyridine-3-carbothiohydrazide", ["ピリジン-3-カルボチオヒドラジド", "피리딘-3-카보싸이오하이드라자이드"]),
        ("sodium methoxide", ["ナトリウムメトキシド", "소듐 메톡사이드"]),
        ("1,4-dihydro-1,4-methanonaphthalene", ["1,4-ジヒドロ-1,4-メタノナフタレン", "1,4-다이하이드로-1,4-메타노나프탈렌"]),
        ("butane or 2-methylpropane", ["ブタンまたは2-メチルプロパン", "뷰테인 또는 2-메틸프로페인"]),
    ] {
        assert_eq!([whole::<JA>(en), whole::<KO>(en)].map(|n| n.unwrap_or_default()), local, "{en}");
    }
    assert_eq!(whole::<JA>("3-ethyl-4-unknownylhexane"), None);
    assert_eq!(whole::<KO>("butanoic"), None);
    // Japanese would write it as it writes pyrrolidine.
    assert_eq!(whole::<JA>("1H-pyrrolizine"), None);
}

/// The prefixes stay in the English order, and so does the numbering.
#[test]
fn prefixes_in_the_english_order() {
    for (smiles, local) in [
        ("CCC(CC)C(C)CC", ["3-エチル-4-メチルヘキサン", "3-에틸-4-메틸헥세인"]),
        ("Cc1ccc(I)cc1", ["1-ヨード-4-メチルベンゼン", "1-아이오도-4-메틸벤젠"]),
        ("Clc1ccc(Br)cc1", ["1-ブロモ-4-クロロベンゼン", "1-브로모-4-클로로벤젠"]),
    ] {
        let d = crate::formats::parse_smiles(smiles).unwrap();
        let got = ["ja", "ko"].map(|c| super::super::names(super::super::grammar(c), || crate::names::structure_names(&d)).0.unwrap_or_default());
        assert_eq!(got, local, "{smiles}");
    }
}

/// Two compounds never share a name: Japanese has one syllable for "di" and "zi", "ra" and "la".
#[test]
fn different_names_stay_different() {
    let mut seen = [HashMap::new(), HashMap::new()];
    for s in back::structures() {
        let Ok(d) = crate::formats::parse_smiles(&s) else { continue };
        let Some(en) = crate::names::structure_names(&d).0 else { continue };
        for (k, local) in [whole::<JA>(&en), whole::<KO>(&en)].into_iter().enumerate() {
            let Some(local) = local else { continue };
            if let Some(other) = seen[k].insert(local.clone(), en.clone()) {
                assert_eq!(other, en, "{local}");
            }
        }
    }
}
