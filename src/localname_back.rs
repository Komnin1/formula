//! Names in other languages turned back into English ones, for Formula to read: what is read must
//! be the structure that was named. This finds parts that were translated wrongly, lost, or
//! can't be told apart.

/// The parts of a language with the English ones they can stand for.
pub type Parts = Vec<(String, String)>;

/// Every way to cut `w` into parts, those with the fewest first.
fn cuts<'a>(w: &str, parts: &'a Parts) -> Vec<Vec<&'a str>> {
    fn go<'a>(w: &str, parts: &'a Parts, done: &mut Vec<&'a str>, out: &mut Vec<Vec<&'a str>>) {
        if w.is_empty() {
            out.push(done.clone());
            return;
        }
        if done.len() > 9 || out.len() > 400 {
            return;
        }
        for (local, en) in parts {
            let Some(rest) = w.strip_prefix(local.as_str()) else { continue };
            if en.ends_with('$') && !rest.is_empty() {
                continue;
            }
            done.push(en);
            go(rest, parts, done, out);
            done.pop();
        }
    }
    let mut out = Vec::new();
    go(w, parts, &mut Vec::new(), &mut out);
    // (A bridge, "metano&", is told from the chain by what the name reads as: it comes last.)
    out.sort_by_key(|c| (c.iter().filter(|p| p.ends_with('&')).count(), c.len()));
    // ("phenyl" and "phen" + "yl" are one reading, "tetraphenyl" and "tetraphen(e)" + "yl" too.)
    let mut seen = std::collections::HashSet::new();
    out.retain(|c| {
        let mut name = String::new();
        for p in c {
            if let Some(stem) = name.strip_suffix("(e)").map(str::len) {
                let drop = p.starts_with(|c: char| "aeiouy".contains(c)) && !name[..stem].ends_with("yliden");
                name.truncate(stem);
                name.push_str(if drop { "" } else { "e" });
            }
            name.push_str(p);
        }
        seen.insert(name)
    });
    out.truncate(16);
    out
}

/// Whether an ending with a vowel comes next, after its locants: "]-2,2′(1H,1′H)-dione" has none,
/// "]-2-one" and "-2-amine" have one, and "-2-oxo" and "-2-amino" are groups.
fn ending_follows(rest: &str) -> bool {
    let Some(rest) = rest.trim_start_matches([']', ')']).strip_prefix('-') else { return false };
    let word = rest.trim_start_matches(|c: char| !c.is_lowercase());
    let word = word.strip_prefix("a-").or_else(|| word.strip_prefix("b-")).unwrap_or(word);
    ["on", "ol", "yl", "amin", "imin"].iter().any(|w| word.strip_prefix(w).is_some_and(|t| !t.starts_with('o')))
}

/// English readings of one word of a name.
pub fn pieces(s: &str, parts: &Parts) -> Vec<String> {
    let mut out = vec![String::new()];
    let ch: Vec<char> = s.chars().collect();
    let small = |c: char| c.is_lowercase() && !"κημ".contains(c);
    let mut i = 0;
    while i < ch.len() {
        let from = i;
        while i < ch.len() && small(ch[i]) {
            i += 1;
        }
        // A letter on its own is a locant ("4a", "[2,3-b]").
        if i - from < 2 {
            i = i.max(from + 1);
            out.iter_mut().for_each(|o| o.extend(&ch[from..i]));
            continue;
        }
        let w: String = ch[from..i].iter().collect();
        // Several sides of a ring: "бензо[de]антрацен".
        if super::fusion_letters(&w, from.checked_sub(1).map(|k| ch[k]), ch.get(i).copied()) || w == "as" && ch.get(i) == Some(&'-') {
            out.iter_mut().for_each(|o| o.push_str(&w));
            continue;
        }
        let mut next = Vec::new();
        for c in cuts(&w, parts) {
            for o in &out {
                let mut t = o.clone();
                for p in &c {
                    t.push_str(p.trim_end_matches(['$', '&']));
                }
                next.push(t);
            }
        }
        next.truncate(300);
        out = next;
    }
    // "indol(e)": the "e" stays at the end and before a consonant.
    out.iter_mut().for_each(|o| {
        while let Some(k) = o.find("(e)") {
            let next = o[k + 3..].replace("H)", "").chars().find(|c| c.is_ascii_lowercase() || ")]} ".contains(*c));
            // (That of a group stays: "3-methylideneoxolane", "4-methylidene-2-oxo…"; the
            // "ylidene" of two joined rings loses it before an ending.)
            let drop = if o[..k].ends_with("yliden") { ending_follows(&o[k + 3..]) } else { next.is_some_and(|c| "aeiouy".contains(c)) };
            o.replace_range(k..k + 3, if drop { "" } else { "e" });
        }
    });
    out
}

/// Where a group can end in a name written as one word: after `yl` or a bracket, outside all
/// brackets, and not at the end of the name.
pub fn group_ends(name: &str, yl: &str) -> Vec<usize> {
    let mut out = Vec::new();
    let mut level = 0;
    for (k, c) in name.char_indices() {
        match c {
            '(' | '[' | '{' => level += 1,
            ')' | ']' | '}' => level -= 1,
            _ => {}
        }
        let head = &name[..k + c.len_utf8()];
        if level == 0 && head.len() < name.len() && (head.ends_with(yl) || head.ends_with([')', ']', '}'])) {
            out.push(head.len());
        }
    }
    out
}

/// Two unlike groups at the start of a name written as one word, with what follows them:
/// "метил|этил|карбонат", "метил|трет-бутил|". Each is one group: no multiplier, no number
/// before it.
pub fn two_groups<'a>(name: &'a str, yl: &str, parts: &Parts) -> Vec<(String, &'a str)> {
    let mut ends = group_ends(name, yl);
    ends.push(name.len());
    let group = |g: &str| -> Option<String> {
        let g = g.strip_prefix('-').unwrap_or(g);
        let inner = g.strip_prefix(['(', '[', '{']).and_then(|h| h.strip_suffix([')', ']', '}'])).unwrap_or(g);
        let many = ["di", "tri", "tetra", "bis", "tris"].iter().any(|m| inner == g && pieces(g, parts).first().is_some_and(|r| r.starts_with(m)));
        (!g.starts_with(|c: char| c.is_ascii_digit()) && !many).then(|| pieces(inner, parts)).and_then(|r| r.into_iter().find(|x| x.ends_with("yl")))
    };
    let mut out = Vec::new();
    for (i, &a) in ends.iter().enumerate() {
        for &b in &ends[i + 1..] {
            if let (Some(x), Some(y)) = (group(&name[..a]), group(&name[a..b])) {
                out.push((format!("{x} {y}"), name[b..].trim_start_matches('-')));
            }
        }
    }
    out
}

/// Readings of an ester written as one word, the group first. It ends in `yl` or a bracket,
/// outside all brackets.
pub fn glued_ester(name: &str, yl: &str, parts: &Parts) -> Vec<String> {
    let mut out = Vec::new();
    for k in group_ends(name, yl) {
        let (head, tail) = name.split_at(k);
        let tail = tail.strip_prefix('-').unwrap_or(tail);
        // A group in brackets is written without them in English: "[(9Z)-…-3-ил]бензоат" →
        // "(9Z)-…-3-yl benzoate".
        let mut heads = pieces(head, parts);
        if let Some(inner) = head.strip_prefix(['(', '[', '{']).and_then(|h| h.strip_suffix([')', ']', '}'])) {
            heads.splice(0..0, pieces(inner, parts));
        }
        for a in heads.iter().take(12) {
            for b in pieces(tail, parts).iter().take(40) {
                out.push(format!("{a} {b}"));
            }
        }
    }
    out
}

/// Structures of common kinds: every group on every parent.
#[cfg(test)]
pub fn structures() -> Vec<String> {
    const GROUPS: &[&str] = &[
        "C", "CC", "C(C)C", "C(C)(C)C", "CC(C)C", "CCCCC", "F", "Cl", "Br", "I", "O", "OC", "OCC", "OC(C)C", "Oc9ccccc9", "N", "NC", "N(C)CC", "NC(C)=O", "[N+](=O)[O-]", "C#N", "C(=O)O",
        "C(=O)OC", "C(=O)OCC", "C(N)=O", "C(=O)N(C)C", "C=O", "C(C)=O", "c9ccccc9", "Cc9ccccc9", "C=C", "CC=C", "C#C", "S", "SC", "S(C)(=O)=O", "C(F)(F)F", "CO", "CCO", "CN", "OC(C)=O", "c9ccc(Cl)cc9",
        "C9CCCCC9", "c9ccncc9", "c9ccco9", "N9CCOCC9", "N9CCCCC9", "C(=O)c9ccccc9", "CC(=O)O",
    ];
    const PARENTS: &[&str] = &[
        "c1ccc({})cc1{}", "C1CCC({})CC1{}", "C1CCCC1({}){}", "CC({})CC({})CC", "CCC({})C({})CCC", "CC({})C(=O)O{}", "CC({})C=CC{}", "CC({})C#CC{}", "OCC({})CC{}", "O=C(C{})C{}", "c1cc({})nc({})c1",
        "c1cc({})oc1{}", "c1c({})[nH]cc1{}", "c1nc({})sc1{}", "c1ccc2c(c1)c({})cn2{}", "c1ccc2nc({})cc({})c2c1", "c1ccc2c({})c({})ccc2c1", "C1CN({})CCC1{}", "C1CC2CCC1C({})C2{}", "C1=CC({})CCC1{}",
        "OC(=O)CC({})CC{}", "COC(=O)c1ccc({})cc1{}", "NC(=O)c1cc({})ccc1{}", "O=C1CCC({})C({})O1", "C[C@H]({})C{}", "Oc1cc({})cc({})c1", "N#CCC({})C{}",
    ];
    let mut out: Vec<String> = crate::names::all_names().map(|x| x.1.to_string()).collect();
    for (p, parent) in PARENTS.iter().enumerate() {
        for (g, group) in GROUPS.iter().enumerate() {
            let other = GROUPS[(g * 7 + p * 5 + 3) % GROUPS.len()];
            out.push(parent.replacen("{}", &group.replace('9', "8"), 1).replacen("{}", other, 1));
        }
    }
    out
}


/// Write the names of many structures in a language and read them back through `english`.
/// FORMULA_SMILES_IN names a file with other structures. `skip` says which English names aren't
/// put together from parts.
#[cfg(test)]
pub fn check(code: &str, english: &dyn Fn(&str) -> Vec<String>, skip: &dyn Fn(&str) -> bool) {
    let smiles: Vec<String> = match std::env::var_os("FORMULA_SMILES_IN") {
        Some(f) => std::fs::read_to_string(f).unwrap().lines().map(str::to_string).collect(),
        None => structures(),
    };
    let g = super::grammar(code);
    let (mut read, mut unread, mut wrong) = (0, Vec::new(), Vec::new());
    let same = |d: &crate::doc::Doc, name: &str| {
        let r = crate::names::name_to_structure(name)?;
        let n = |d: &crate::doc::Doc| crate::chem::atoms_formula(d, &(0..d.atoms.len()).collect::<Vec<_>>());
        Some(r.atoms.len() == d.atoms.len() && n(&r) == n(d) && crate::names::same_structure(d, &r))
    };
    for s in smiles {
        let Ok(d) = crate::formats::parse_smiles(&s) else { continue };
        let d = crate::formats::expand_labels(&d);
        let Some(en) = crate::names::structure_names(&d).0 else { continue };
        // Only names that Formula reads in English.
        // Mixtures ("A—B (1/1)") are their parts, each checked on its own.
        if same(&d, &en) != Some(true) || skip(&en) || en.contains('—') {
            continue;
        }
        let Some(local) = super::names(g, || crate::names::structure_names(&d)).0 else { continue };
        // FORMULA_LANG_SHOW prints each name as the language writes it.
        if std::env::var_os("FORMULA_LANG_SHOW").is_some() {
            println!("SHOW\t{code}\t{en}\t{local}");
        }
        // A name the language has no words for yet is shown in English, and that name reads as
        // it is (checked above): a multiplicative name, a bridged fusion name
        // ("…-4,12-methano[1]benzofuro[3,2-e]isoquinoline-7,9-diol").
        if local == en && (en.contains('\u{2032}') || english(&local).is_empty()) {
            read += 1;
            continue;
        }
        // A descriptor that says the configuration is not specified states nothing to read back.
        let tries = english(&crate::iupac::without_unspecified(&local).unwrap_or_else(|| local.clone()));
        // (A usual word the language keeps for the former English name: "acide trithionique" for
        // "2-thiodisulfuric acid".)
        let usual = || crate::smallacids::without(|| crate::names::structure_names(&d)).0.is_some_and(|former| former != en && skip(&former));
        match tries.iter().find_map(|t| same(&d, t)) {
            _ if tries.iter().any(|t| same(&d, t) == Some(true)) || usual() => read += 1,
            Some(_) => wrong.push(format!("{s}: {en} = {local}; read {:?}", tries.first())),
            None => unread.push(format!("{s}: {en} = {local}; tried {:?}", tries.first())),
        }
    }
    println!("{code}: {read} names read back, {} read as another structure, {} not read", wrong.len(), unread.len());
    // All of them, for a closer look: FORMULA_LANG_OUT=dir writes <code>.txt there.
    if let Some(dir) = std::env::var_os("FORMULA_LANG_OUT") {
        let text: String = wrong.iter().map(|w| format!("WRONG\t{w}\n")).chain(unread.iter().map(|u| format!("UNREAD\t{u}\n"))).collect();
        std::fs::write(std::path::Path::new(&dir).join(format!("{code}.txt")), text).unwrap();
    }
    let some = |v: &[String]| v.iter().take(25).cloned().collect::<Vec<_>>().join("\n");
    assert!(wrong.is_empty() && unread.is_empty() && read > 1000, "{}\n{}", some(&wrong), some(&unread));
}
