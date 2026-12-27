//! Relative configuration and racemates (P-93.1.2, P-93.1.3).
//!
//! One enantiomer is drawn, with words beside it: "or enantiomer" where only the relative
//! configuration is known, "and enantiomer" for a racemate (the 2006 recommendations on the
//! drawing of configuration, ST-6.3). A name says the same with "rel-" or "rac-" in front of
//! the name of one enantiomer, the one whose first centre is R.
//!
//! The words are a caption of the drawing. They belong to the structure they are grouped with,
//! or else to the nearest one.

use crate::doc::{Caption, Doc, Selection, Stereo};
use std::collections::HashMap;

#[derive(Clone, Copy, PartialEq, Eq, Debug, Hash)]
pub enum Kind {
    /// The relative configuration is known, not which enantiomer it is.
    Relative,
    /// Both enantiomers, in equal amounts.
    Racemic,
}

impl Kind {
    /// The words drawn beside the structure.
    pub fn words(self) -> &'static str {
        match self {
            Kind::Relative => "or enantiomer",
            Kind::Racemic => "and enantiomer",
        }
    }

    /// The prefix of the name.
    pub fn prefix(self) -> &'static str {
        match self {
            Kind::Relative => "rel",
            Kind::Racemic => "rac",
        }
    }
}

/// What a caption says of the structure beside it, if it is one of these statements. The words
/// of the recommendations, and the short labels that are common in print though the
/// recommendations advise against them (ST-6.5).
pub fn kind_of_words(text: &str) -> Option<Kind> {
    if text.len() > 40 {
        return None;
    }
    let t = text.trim().trim_matches(|c| matches!(c, '(' | ')' | '[' | ']' | '.' | ',' | ';')).to_lowercase();
    let t = t.split_whitespace().collect::<Vec<_>>().join(" ");
    match t.as_str() {
        "or enantiomer" | "or its enantiomer" | "or the enantiomer" | "rel" | "relative" | "relative configuration" => Some(Kind::Relative),
        "and enantiomer" | "and its enantiomer" | "and the enantiomer" | "rac" | "racemic" | "racemate" | "±" | "+/-" | "+/−" => Some(Kind::Racemic),
        _ => None,
    }
}

/// `t` without the prefix `p`, letters compared without case and any kind of hyphen taken for
/// a hyphen.
fn strip_prefix_loose<'a>(t: &'a str, p: &str) -> Option<&'a str> {
    let mut it = t.char_indices();
    for pc in p.chars() {
        let (_, tc) = it.next()?;
        let same = if pc == '-' { matches!(tc, '-' | '\u{2010}'..='\u{2013}' | '\u{2212}') } else { tc.to_lowercase().eq(pc.to_lowercase()) };
        if !same {
            return None;
        }
    }
    Some(&t[it.next().map_or(t.len(), |(i, _)| i)..])
}

/// What one item of a descriptor group is: 0 a plain R or S, 1 a starred one, 2 "RS" or "SR",
/// 3 any other descriptor (E, Z, r, s, a xi). None: not a descriptor.
fn item_kind(item: &str) -> Option<u8> {
    let it = item.trim();
    let (body, star) = match it.strip_suffix('*') {
        Some(b) => (b, true),
        None => (it, false),
    };
    let (loc, kind) = if let Some(l) = body.strip_suffix("RS").or_else(|| body.strip_suffix("SR")) {
        (l, 2)
    } else if let Some(l) = body.strip_suffix(['R', 'S']) {
        (l, if star { 1 } else { 0 })
    } else if let Some(l) = ["seqCis", "seqTrans"].iter().find_map(|w| body.strip_suffix(w)).or_else(|| body.strip_suffix(['M', 'P', 'm', 'p']).filter(|l| !l.is_empty() || !body.starts_with(['m', 'p']))) {
        (l, 3)
    } else if let Some(l) = body.strip_suffix("EZ").or_else(|| body.strip_suffix("ZE")).or_else(|| body.strip_suffix(['E', 'Z', 'r', 's', '\u{39e}', '\u{3be}'])) {
        (l, 3)
    } else {
        return None;
    };
    if kind == 2 && star {
        return None;
    }
    let plain = loc.chars().all(|c| c.is_ascii_digit() || c.is_ascii_lowercase() || matches!(c, '\'' | '′' | '″' | '‴'));
    (plain && (loc.is_empty() || loc.starts_with(|c: char| c.is_ascii_digit()))).then_some(kind)
}

/// The descriptor groups of a name: the bytes between "(" and ")-" (or "[" and "]-") where
/// every item is a descriptor.
fn descriptor_groups(t: &str) -> Vec<(usize, usize)> {
    let mut out = Vec::new();
    let mut open: Option<(usize, char)> = None;
    for (i, c) in t.char_indices() {
        match c {
            '(' | '[' => open = Some((i + 1, c)),
            ')' | ']' => {
                if let Some((from, o)) = open.take() {
                    let closes = (o == '(') == (c == ')');
                    let hyphen = t[i + 1..].chars().next().is_some_and(|n| matches!(n, '-' | '\u{2010}'..='\u{2013}' | '\u{2212}'));
                    if closes && hyphen && from < i && t[from..i].split(',').all(|x| item_kind(x).is_some()) {
                        out.push((from, i));
                    }
                }
            }
            _ => {}
        }
    }
    out
}

/// A name as it would name one enantiomer, what it says of the other, and whether it states
/// R or S of its own.
///
/// "rel-(1R,2R)-…", "(1R*,2R*)-…" → "(1R,2R)-…", relative. "rac-(1R,2R)-…", "(1RS,2RS)-…",
/// "(±)-…" → the same name, racemic. A name with starred and plain descriptors side by side
/// (a set of centres of known relative configuration beside centres that are known,
/// P-93.1.2.2) is left as it is written.
pub fn absolute_form(name: &str) -> (String, Option<Kind>, bool) {
    let mut t = name.trim();
    let mut kind: Option<Kind> = None;
    const PREFIXES: [(&str, Kind); 12] = [
        ("rel-", Kind::Relative),
        ("(rel)-", Kind::Relative),
        ("rac-", Kind::Racemic),
        ("(rac)-", Kind::Racemic),
        ("racemic ", Kind::Racemic),
        ("(±)-", Kind::Racemic),
        ("(±) ", Kind::Racemic),
        ("±-", Kind::Racemic),
        ("(+/-)-", Kind::Racemic),
        ("(+/-) ", Kind::Racemic),
        ("(+-)-", Kind::Racemic),
        ("(±)", Kind::Racemic),
    ];
    while let Some((rest, k)) = PREFIXES.iter().find_map(|(p, k)| strip_prefix_loose(t, p).map(|r| (r, *k))) {
        if kind != Some(Kind::Racemic) {
            kind = Some(k);
        }
        t = rest.trim_start();
    }
    // After the first word of an ester's or a salt's name: "ethyl rac-(2R)-…".
    let mut inner = String::new();
    for (p, k) in [(" rel-(", Kind::Relative), (" rac-(", Kind::Racemic)] {
        if let Some(i) = t.find(p) {
            inner = format!("{} {}", &t[..i], &t[i + p.len() - 1..]);
            kind = Some(k);
            break;
        }
    }
    let t = if inner.is_empty() { t } else { inner.as_str() };
    let groups = descriptor_groups(t);
    let mut counts = [0usize; 4];
    for &(a, b) in &groups {
        for it in t[a..b].split(',') {
            if let Some(k) = item_kind(it) {
                counts[k as usize] += 1;
            }
        }
    }
    let [plain, starred, pairs, _] = counts;
    let typed = plain + starred + pairs > 0;
    let rewrite = if starred > 0 && plain == 0 && pairs == 0 {
        kind = kind.or(Some(Kind::Relative));
        1
    } else if pairs > 0 && plain == 0 && starred == 0 {
        kind = Some(Kind::Racemic);
        2
    } else {
        0
    };
    if rewrite == 0 {
        return (t.to_string(), kind, typed);
    }
    let mut out = String::with_capacity(t.len());
    let mut at = 0;
    for &(a, b) in &groups {
        out.push_str(&t[at..a]);
        let items: Vec<String> = t[a..b]
            .split(',')
            .map(|it| match (rewrite, item_kind(it)) {
                (1, Some(1)) => it.replace('*', ""),
                (2, Some(2)) => {
                    let s = it.trim_end();
                    format!("{}{}", &s[..s.len() - 2], &s[s.len() - 2..s.len() - 1])
                }
                _ => it.to_string(),
            })
            .collect();
        out.push_str(&items.join(","));
        at = b;
    }
    out.push_str(&t[at..]);
    (out, kind, typed)
}

/// The mirror image of a drawing: what is in front of the paper goes behind it.
pub fn mirror(d: &Doc) -> Doc {
    let mut m = d.clone();
    for b in &mut m.bonds {
        b.stereo = match b.stereo {
            Stereo::Wedge => Stereo::Hash,
            Stereo::Hash => Stereo::Wedge,
            s => s,
        };
    }
    m
}

/// Of the names of two mirror images, whether the first is the one to cite: the one that has
/// R where the two first differ (the centre with the lowest locant, P-93.1.2.1).
pub fn cited_first(a: &str, b: &str) -> bool {
    for (x, y) in a.chars().zip(b.chars()) {
        if x != y {
            return match (x, y) {
                ('R', 'S') => true,
                ('S', 'R') => false,
                _ => a <= b,
            };
        }
    }
    a.len() <= b.len()
}

/// The enantiomer that the name of a drawing with the words cites, and its name without the
/// prefix: the drawing or its mirror image. None where the drawing is its own mirror image
/// (the words then say nothing), or has no name.
pub fn cited(d: &Doc, namer: &dyn Fn(&Doc) -> Option<String>) -> Option<(Doc, String)> {
    if !d.bonds.iter().any(|b| matches!(b.stereo, Stereo::Wedge | Stereo::Hash)) {
        return None;
    }
    let a = namer(d)?;
    let m = mirror(d);
    let b = namer(&m)?;
    if a == b {
        return None;
    }
    Some(if cited_first(&a, &b) { (d.clone(), a) } else { (m, b) })
}

/// The name of several structures taken together, each compound with the words that belong
/// to it. `frags`: the atoms of each structure. `words`: as `words_of_atoms` gives them.
/// `raw` names a drawing of one structure or of several together, in English; `local` gives
/// the same name in the language of the names.
///
/// One statement for all of it, where every structure that is drawn with a configuration has
/// the same words: "rac-(1R)-1-phenylethan-1-aminium chloride". Otherwise the structures that
/// share their words are one compound each, the rest another, one name to a line.
pub fn joint_name(doc: &Doc, frags: &[Vec<usize>], words: &HashMap<usize, usize>, raw: &dyn Fn(&Doc) -> Option<String>, local: &dyn Fn(&Doc) -> Option<String>) -> Option<String> {
    let sub = |fs: &[usize]| doc.extract(&Selection { atoms: fs.iter().flat_map(|&k| frags[k].iter().copied()).collect(), ..Default::default() });
    let caps: Vec<Option<usize>> = frags.iter().map(|f| f.iter().find_map(|a| words.get(a).copied())).collect();
    let all: Vec<usize> = (0..frags.len()).collect();
    if caps.iter().all(|c| c.is_none()) {
        return local(&sub(&all));
    }
    let named = |fs: &[usize], cap: Option<usize>| -> Option<String> {
        let d = sub(fs);
        let kind = cap.and_then(|c| kind_of_words(&doc.captions[c].text));
        match kind.and_then(|k| cited(&d, raw).map(|(c, _)| (k, c))) {
            Some((k, c)) => local(&c).map(|n| format!("{}-{}", k.prefix(), n)),
            None => local(&d),
        }
    };
    let wedged = |k: usize| doc.bonds.iter().any(|b| matches!(b.stereo, Stereo::Wedge | Stereo::Hash) && frags[k].contains(&b.a));
    let mut distinct: Vec<usize> = caps.iter().flatten().copied().collect();
    distinct.sort_unstable();
    distinct.dedup();
    if distinct.len() == 1 && (0..frags.len()).all(|k| caps[k].is_some() || !wedged(k)) {
        return named(&all, Some(distinct[0]));
    }
    let mut out = Vec::new();
    let mut seen: Vec<Option<usize>> = Vec::new();
    for k in 0..frags.len() {
        if seen.contains(&caps[k]) {
            continue;
        }
        seen.push(caps[k]);
        let fs: Vec<usize> = (0..frags.len()).filter(|&j| caps[j] == caps[k]).collect();
        out.push(named(&fs, caps[k])?);
    }
    Some(out.join("\n"))
}

/// A plain caption with this text.
pub(crate) fn caption(text: &str, pos: egui::Pos2) -> Caption {
    Caption { pos, text: text.into(), size: 12.0, bold: false, italic: false, serif: false, formula: false, color: None, extra: None, seq: None, align: Default::default(), marks: Vec::new(), grouped: 0 }
}

/// The words, set under the structure and grouped with it.
fn add_words(d: &mut Doc, kind: Kind) {
    let mut r = egui::Rect::NOTHING;
    for a in &d.atoms {
        r.extend_with(a.pos);
    }
    if !r.is_finite() {
        return;
    }
    let mut c = caption(kind.words(), egui::pos2(0.0, 0.0));
    let size = crate::doc::caption_rect(&c).size();
    c.pos = egui::pos2(r.center().x - size.x / 2.0, r.max.y + crate::doc::BOND_LEN * 0.7);
    let g = d.max_group() + 1;
    for a in &mut d.atoms {
        a.grouped = g;
    }
    c.grouped = g;
    d.captions.push(c);
}

/// The drawing a relative or racemic name stands for: one enantiomer with the words. `typed`:
/// the name stated R or S itself, so the enantiomer drawn is the one it wrote; otherwise it
/// is the one a name cites. A structure whose configuration the name left open gets no words,
/// unless it has one centre only and `lone` is set (the name said "rac-" or the like in so
/// many words): then that centre is drawn R.
pub fn with_words(d: Doc, kind: Kind, typed: bool, lone: bool) -> Doc {
    let name = |x: &Doc| crate::names::structure_names(x).0;
    let drawn = d.bonds.iter().any(|b| matches!(b.stereo, Stereo::Wedge | Stereo::Hash));
    let mut out = d;
    if drawn {
        let m = mirror(&out);
        match (name(&out), name(&m)) {
            // Its own mirror image: nothing to add.
            (Some(a), Some(b)) if a == b => return out,
            (Some(a), Some(b)) => {
                if !typed && !cited_first(&a, &b) {
                    out = m;
                }
            }
            _ => {
                if crate::iupac::drawn_centres(&out) == 0 {
                    return out;
                }
            }
        }
    } else {
        match lone.then(|| crate::iupac::only_centre_as_r(&out)).flatten() {
            Some(t) => out = t,
            None => return out,
        }
    }
    add_words(&mut out, kind);
    out
}

/// Which caption says "or enantiomer" or "and enantiomer" of which atoms: every atom of the
/// structures a caption belongs to, with the caption's number. A caption belongs to the
/// structures it is grouped with; one that is in no group, to the nearest structure, if that
/// is no further away than three bond lengths.
pub fn words_of_atoms(doc: &Doc) -> HashMap<usize, usize> {
    let mut out = HashMap::new();
    let caps: Vec<usize> = (0..doc.captions.len()).filter(|&i| kind_of_words(&doc.captions[i].text).is_some()).collect();
    if caps.is_empty() {
        return out;
    }
    let frags = doc.fragments();
    let rects: Vec<egui::Rect> = frags
        .iter()
        .map(|f| {
            let mut r = egui::Rect::NOTHING;
            for &a in f {
                r.extend_with(doc.atoms[a].pos);
            }
            r
        })
        .collect();
    for ci in caps {
        let c = &doc.captions[ci];
        let grouped: Vec<usize> = if c.grouped == 0 { Vec::new() } else { (0..frags.len()).filter(|&k| frags[k].iter().any(|&a| doc.atoms[a].grouped == c.grouped)).collect() };
        if !grouped.is_empty() {
            for k in grouped {
                for &a in &frags[k] {
                    out.entry(a).or_insert(ci);
                }
            }
            continue;
        }
        let cr = crate::doc::caption_rect(c);
        let gap = |r: &egui::Rect| {
            let dx = (cr.min.x - r.max.x).max(r.min.x - cr.max.x).max(0.0);
            let dy = (cr.min.y - r.max.y).max(r.min.y - cr.max.y).max(0.0);
            dx.hypot(dy)
        };
        let near = (0..frags.len()).map(|k| (gap(&rects[k]), k)).min_by(|a, b| a.0.total_cmp(&b.0));
        if let Some((dist, k)) = near {
            if dist <= crate::doc::BOND_LEN * 3.0 {
                for &a in &frags[k] {
                    out.entry(a).or_insert(ci);
                }
            }
        }
    }
    out
}
