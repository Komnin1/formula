//! Ylides. R₃P=CR₂ and R₃P⁺–C⁻R₂ are two ways to draw one compound, and so are R₂S=CR₂ and
//! R₂S⁺–C⁻R₂ (P-74.2.1.1). The preferred name of a phosphorus ylide is that of the zwitterion,
//! "2-(trimethylphosphaniumyl)propan-2-ide", however it is drawn. For a sulfur ylide drawn with a
//! double bond the λ convention gives the preferred name, "dimethyl(methylidene)-λ⁴-sulfane"
//! (P-68.4.3.1), so that name follows the drawing.

use crate::doc::Doc;

/// The structure with its phosphorus, arsenic, antimony and bismuth ylides drawn as zwitterions;
/// none where it has no such ylide with a double bond.
pub(crate) fn apart(d: &Doc) -> Option<Doc> {
    drawn_apart(d, false)
}

/// The same with the ylides of sulfur, selenium and tellurium too, to compare two drawings.
pub(crate) fn all_apart(d: &Doc) -> Option<Doc> {
    drawn_apart(d, true)
}

/// The older names of ylides in words that the readers know: "triphenylphosphonium benzylide",
/// "dimethylsulfoxonium methylide", "acetylmethylenetriphenylphosphorane",
/// "(triphenylphosphoranylidene)ketene", "hexaphenylcarbodiphosphorane".
pub(crate) fn said(name: &str) -> Option<String> {
    let low = name.to_ascii_lowercase();
    [onium_ylide, joined_ylidene, older_ylidene, ylidene_ketene, carbodiphosphorane].iter().find_map(|r| r(&low))
}

/// "triphenylphosphonium benzylide" → "(benzylidene)triphenyl-λ⁵-phosphane".
fn onium_ylide(low: &str) -> Option<String> {
    const ONIUM: &[(&str, usize, &str)] = &[
        ("phosphonium", 3, "λ⁵-phosphane"),
        ("phosphanium", 3, "λ⁵-phosphane"),
        ("arsonium", 3, "λ⁵-arsane"),
        ("arsanium", 3, "λ⁵-arsane"),
        ("stibonium", 3, "λ⁵-stibane"),
        ("oxosulfonium", 2, "λ⁶-sulfanone"),
        ("sulfoxonium", 2, "λ⁶-sulfanone"),
        ("sulfoxonium", 2, "λ⁶-sulfanone"),
        ("sulfonium", 2, "λ⁴-sulfane"),
        ("sulfanium", 2, "λ⁴-sulfane"),
        ("selenonium", 2, "λ⁴-selane"),
    ];
    let (onium, ylide) = low.rsplit_once(' ').or_else(|| low.rsplit_once("ium-").map(|(a, b)| (&low[..a.len() + 3], b)))?;
    let ylide = crate::phosphorus::bare(ylide.trim());
    // (An acetylide is a salt.)
    if !ylide.ends_with("ylide") || ylide.ends_with("etylide") || ylide.ends_with("ynylide") {
        return None;
    }
    let (groups, n, hydride) = ONIUM.iter().find_map(|(w, n, h)| onium.strip_suffix(w).map(|g| (g.trim_end_matches([' ', '-']), *n, *h)))?;
    let groups = marked_groups(groups, n)?;
    Some(format!("{groups}({}ylidene)-{hydride}", &ylide[..ylide.len() - "ylide".len()]))
}

/// `n` groups on one atom, those after the first in marks: "methyldiphenyl" → "methyldi(phenyl)".
fn marked_groups(text: &str, n: usize) -> Option<String> {
    if text.contains(['(', '[', '{']) {
        return crate::phosphorus::groups(text, Some(n)).filter(|g| g.len() == n).map(|_| text.to_string());
    }
    let words = group_words(text, n)?;
    Some(words.iter().enumerate().map(|(i, (m, w))| if i == 0 { format!("{m}{w}") } else { format!("{m}({w})") }).collect())
}

/// The words of `n` groups written one after another, each with the "di" or "tri" before it.
fn group_words(text: &str, n: usize) -> Option<Vec<(&'static str, String)>> {
    let one = |t: &str| crate::phosphorus::groups(t, None).is_some_and(|g| g.len() == 1);
    // (Three groups "phenylmethyl" are "tris(phenylmethyl)": "triphenylmethyl" is one, or two.)
    let whole = |t: &str, k: usize| k == 1 || t.matches("yl").count() == 1 || ["cyclohexyl", "cyclopentyl", "tert-butyl"].contains(&t);
    let times = |t: &str| [("di", 2), ("tri", 3), ("", 1)].into_iter().find_map(|(m, k)| t.strip_prefix(m).filter(|r| one(r) && whole(r, k)).map(|r| (m, r.to_string(), k)));
    if let Some((m, word, _)) = times(text).filter(|x| x.2 == n) {
        return Some(vec![(m, word)]);
    }
    // ("methylphenyl" is one group where one is asked for, and two groups here.)
    (1..text.len()).filter(|&k| text.is_char_boundary(k) && text[..k].ends_with("yl")).find_map(|k| {
        let (m, word, used) = times(&text[..k]).filter(|x| x.2 < n)?;
        let mut out = vec![(m, word)];
        out.extend(group_words(text[k..].trim_start_matches('-'), n - used)?);
        Some(out)
    })
}

/// The same where the name would be read as a salt: "triphenylphosphonium cyclopentadienylide".
pub(crate) fn first(name: &str) -> Option<String> {
    let low = name.to_ascii_lowercase();
    ["cyclopentadienylide", "fluorenylide", "indenylide", "phenacylide"].iter().any(|w| low.ends_with(w)).then(|| onium_ylide(&low)).flatten().and_then(|n| older_ylidene(&n))
}

/// "acetylmethylenetriphenylphosphorane" → "(acetylmethylene)triphenylphosphorane".
fn joined_ylidene(low: &str) -> Option<String> {
    let head = low.strip_suffix("phosphorane").or_else(|| low.strip_suffix("arsorane"))?;
    let k = ["methylene", "ylidene"].iter().filter_map(|w| head.rfind(w).map(|k| k + w.len())).max()?;
    let open = head[..k].chars().fold(0i32, |n, c| n + i32::from(matches!(c, '(' | '[' | '{')) - i32::from(matches!(c, ')' | ']' | '}')));
    if open != 0 {
        return None;
    }
    let (front, groups) = (&head[..k], head[k..].trim_start_matches('-'));
    if front == "methylene" || !["triphenyl", "tributyl", "trimethyl", "triethyl", "tri-n-butyl", "tricyclohexyl"].contains(&groups) {
        return None;
    }
    Some(format!("({front}){groups}{}", &low[head.len()..]))
}

fn older_ylidene(low: &str) -> Option<String> {
    if !["phosph", "arsor", "arsan", "sulf", "λ"].iter().any(|w| low.contains(w)) {
        return None;
    }
    let words = [
        ("phenacylidene", "2-oxo-2-phenylethylidene"),
        ("cyclopentadienylidene", "cyclopenta-2,4-dien-1-ylidene"),
        ("9-fluorenylidene", "9H-fluoren-9-ylidene"),
        ("fluorenylidene", "9H-fluoren-9-ylidene"),
        ("allylidene", "prop-2-en-1-ylidene"),
    ];
    words.iter().find_map(|(old, new)| {
        let k = low.find(old).filter(|&k| k == 0 || !low.as_bytes()[k - 1].is_ascii_alphanumeric() && low.as_bytes()[k - 1] != b'-')?;
        let after = &low[k + old.len()..];
        let new = if low[..k].ends_with(['(', '[', '{']) && after.starts_with([')', ']', '}']) { new.to_string() } else { format!("({new})") };
        Some(format!("{}{new}{after}", &low[..k]))
    })
}

fn ylidene_ketene(low: &str) -> Option<String> {
    let head = low.strip_suffix("ketene").filter(|h| h.ends_with("ylidene)") || h.ends_with("ylidene]"))?;
    Some(format!("{head}ethenone"))
}

fn carbodiphosphorane(low: &str) -> Option<String> {
    let g = low.strip_suffix("carbodiphosphorane")?.strip_prefix("hexa")?;
    let g = crate::phosphorus::bare(g.trim_start_matches("kis"));
    crate::phosphorus::groups(g, None).filter(|x| x.len() == 1)?;
    let three = if g.contains(['(', '-', ',']) { format!("tris({g})") } else { format!("tri{g}") };
    Some(format!("bis({three}-λ⁵-phosphanylidene)methane"))
}

fn drawn_apart(d: &Doc, chalcogens: bool) -> Option<Doc> {
    if crate::smallacids::off() {
        return None;
    }
    // The bonds first: most structures have none.
    let plain = |i: usize| d.atoms[i].charge == 0 && d.atoms[i].radical == 0 && d.atoms[i].label.is_none();
    let double = |i: usize| d.bonds.iter().filter(|b| (b.a == i || b.b == i) && b.order != 1).count();
    let ends = |k: usize| -> Option<(usize, usize)> {
        let b = &d.bonds[k];
        if b.order != 2 {
            return None;
        }
        let (x, c) = match (d.atoms[b.a].el, d.atoms[b.b].el) {
            (6, _) => (b.b, b.a),
            (_, 6) => (b.a, b.b),
            _ => return None,
        };
        let full = match d.atoms[x].el {
            15 | 33 | 51 | 83 => 5,
            16 | 34 | 52 if chalcogens => 4,
            _ => return None,
        };
        // (One double bond on either atom: no cumulated one, no sulfoxonium ylide.)
        let fits = plain(x) && plain(c) && double(x) == 1 && double(c) == 1 && d.bond_order_sum(x) + d.implicit_h(x) == full;
        fits.then_some((x, c))
    };
    let found: Vec<(usize, usize, usize)> = (0..d.bonds.len()).filter_map(|k| ends(k).map(|(x, c)| (k, x, c))).collect();
    if found.is_empty() {
        return None;
    }
    let rings = crate::chem::sssr(d);
    let parts = d.fragments();
    let mut out = d.clone();
    let mut any = false;
    for (k, x, c) in found {
        // An ion or a complex keeps its drawing: its charge is spread over more than two atoms.
        // (A nitro group or an azide has charges on two atoms side by side.)
        let part = parts.iter().find(|p| p.contains(&x))?;
        let paired = |i: usize| d.neighbors(i).into_iter().any(|j| d.atoms[j].charge as i32 * (d.atoms[i].charge as i32) < 0);
        if part.iter().any(|&i| crate::doc::is_metal_el(d.atoms[i].el) && !matches!(d.atoms[i].el, 50 | 51 | 82 | 83) || d.atoms[i].charge != 0 && !paired(i)) {
            continue;
        }
        // In a ring of its own with other double bonds it is one of a conjugated ring's:
        // "1,1-diphenyl-1λ⁵-phosphinine".
        let conjugated = |r: &Vec<usize>| r.contains(&x) && r.contains(&c) && d.bonds.iter().enumerate().any(|(j, b)| j != k && b.order == 2 && r.contains(&b.a) && r.contains(&b.b));
        if rings.iter().any(conjugated) {
            continue;
        }
        for i in [x, c] {
            out.atoms[i].hydrogens = u8::try_from(d.implicit_h(i)).ok();
        }
        out.atoms[x].charge = 1;
        out.atoms[c].charge = -1;
        out.bonds[k].order = 1;
        out.bonds[k].stereo = Default::default();
        out.bonds[k].dbl = Default::default();
        // (The usual number of hydrogen atoms is left unsaid: a part cut out of the compound
        // has one more.)
        for i in [x, c] {
            let said = out.atoms[i].hydrogens.take();
            if u8::try_from(out.implicit_h(i)).ok() != said {
                out.atoms[i].hydrogens = said;
            }
        }
        any = true;
    }
    any.then_some(out)
}

/// Older names of ylides are read, a drawing with charges is the same compound as one with a
/// double bond, and the name of a phosphorus ylide is the same for both.
#[cfg(test)]
#[test]
fn older_ylide_names_and_both_drawings() {
    let plain = |s: &str| crate::formats::expand_labels(&crate::formats::parse_smiles(s).unwrap());
    let wrong: Vec<String> = [
        ("methylenetriphenylphosphorane", "C=P(c1ccccc1)(c1ccccc1)c1ccccc1"),
        ("triphenylphosphonium methylide", "C=P(c1ccccc1)(c1ccccc1)c1ccccc1"),
        ("triphenylmethylenephosphorane", "C=P(c1ccccc1)(c1ccccc1)c1ccccc1"),
        ("isopropylidenetriphenylphosphorane", "CC(C)=P(c1ccccc1)(c1ccccc1)c1ccccc1"),
        ("benzylidenetriphenylphosphorane", "c1ccccc1C=P(c1ccccc1)(c1ccccc1)c1ccccc1"),
        ("triphenylphosphonium benzylide", "c1ccccc1C=P(c1ccccc1)(c1ccccc1)c1ccccc1"),
        ("acetylmethylenetriphenylphosphorane", "CC(=O)C=P(c1ccccc1)(c1ccccc1)c1ccccc1"),
        ("phenacylidenetriphenylphosphorane", "O=C(c1ccccc1)C=P(c1ccccc1)(c1ccccc1)c1ccccc1"),
        ("(ethoxycarbonylmethylene)triphenylphosphorane", "CCOC(=O)C=P(c1ccccc1)(c1ccccc1)c1ccccc1"),
        ("(carbomethoxymethylene)triphenylphosphorane", "COC(=O)C=P(c1ccccc1)(c1ccccc1)c1ccccc1"),
        ("ethyl (triphenylphosphoranylidene)acetate", "CCOC(=O)C=P(c1ccccc1)(c1ccccc1)c1ccccc1"),
        ("(triphenylphosphoranylidene)acetaldehyde", "O=CC=P(c1ccccc1)(c1ccccc1)c1ccccc1"),
        ("(cyanomethylene)tributylphosphorane", "N#CC=P(CCCC)(CCCC)CCCC"),
        ("(triphenylphosphoranylidene)ketene", "O=C=C=P(c1ccccc1)(c1ccccc1)c1ccccc1"),
        ("hexaphenylcarbodiphosphorane", "C(=P(c1ccccc1)(c1ccccc1)c1ccccc1)=P(c1ccccc1)(c1ccccc1)c1ccccc1"),
        ("triphenylarsonium methylide", "C=[As](c1ccccc1)(c1ccccc1)c1ccccc1"),
        ("benzyldimethylphosphonium ethylide", "CC=P(C)(C)Cc1ccccc1"),
        ("dimethylsulfonium methylide", "C=S(C)C"),
        ("dimethylsulfoxonium methylide", "C=S(C)(C)=O"),
        ("dimethyloxosulfonium methylide", "C=S(C)(C)=O"),
        ("diphenylsulfonium cyclopropylide", "C1CC1=S(c1ccccc1)c1ccccc1"),
        ("dimethylsulfonium phenacylide", "O=C(c1ccccc1)C=S(C)C"),
        ("diphenylsulfonium isopropylide", "CC(C)=S(c1ccccc1)c1ccccc1"),
    ]
    .into_iter()
    .filter_map(|(name, smiles)| {
        let Ok(d) = crate::names::typed_name(name) else { return Some(format!("{name} is not read")) };
        let same = crate::names::same_structure(&crate::formats::expand_labels(&d), &plain(smiles));
        (!same).then(|| format!("{name} is read as {}", crate::formats::write_smiles(&d)))
    })
    .collect();
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
    for (double, charged, one_name) in [
        ("CCP(CC)(CC)=CC", "CC[P+](CC)(CC)[CH-]C", true),
        ("CC[As](CC)(CC)=C", "CC[As+](CC)(CC)[CH2-]", true),
        ("CCS(CC)=C", "CC[S+](CC)[CH2-]", false),
    ] {
        let (a, b) = (plain(double), plain(charged));
        assert!(crate::names::same_structure(&a, &b), "{double}");
        let (x, y) = (crate::names::structure_names(&a).0.unwrap(), crate::names::structure_names(&b).0.unwrap());
        assert_eq!(x == y, one_name, "{x} and {y}");
    }
    // A salt of an acetylide or of a cyclopentadienide is no ylide.
    assert!(said("sodium acetylide").is_none() && said("tetraphenylphosphonium cyclopentadienide").is_none());
}
