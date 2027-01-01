//! Names that leave their marks and places unsaid, as catalogues, papers and databases write
//! them: "chloromethoxyethane" for (chloromethoxy)ethane, "N-hydroxymethylurea" for
//! N-(hydroxymethyl)urea, "methylpyridinium iodide" for the 1-methyl ion, "dimethylacetamide"
//! for the N,N-dimethyl amide. Each gets the spelling the rules ask for before it is read
//! (P-14.3.4, P-16.5.1), so that no group ends up on an atom the name does not mean.

use crate::readwords::level_end;

/// What a word in a run of groups does with the words beside it.
#[derive(Clone, Copy, PartialEq, Debug)]
enum Kind {
    /// An alkyl or acyl group: it stands beside other groups on one atom.
    Chain,
    /// A ring: a "methyl" written after it carries it.
    Ring,
    /// An atom, or a group that is joined through one: "chloro", "hydroxy", "(acetyloxy)".
    Atom,
    /// One carbon atom, which carries what is written before it: "methyl", "methoxy".
    One,
    /// An atom that carries up to so many of the groups written before it: "amino", "silyl".
    Link(usize),
}

const WORDS: &[(&str, Kind)] = &[
    ("methyl", Kind::One),
    ("methylidene", Kind::One),
    ("methylene", Kind::One),
    ("methoxy", Kind::One),
    ("ethyl", Kind::Chain),
    ("propyl", Kind::Chain),
    ("isopropyl", Kind::Chain),
    ("butyl", Kind::Chain),
    ("isobutyl", Kind::Chain),
    ("sec-butyl", Kind::Chain),
    ("tert-butyl", Kind::Chain),
    ("pentyl", Kind::Chain),
    ("isopentyl", Kind::Chain),
    ("neopentyl", Kind::Chain),
    ("hexyl", Kind::Chain),
    ("heptyl", Kind::Chain),
    ("octyl", Kind::Chain),
    ("nonyl", Kind::Chain),
    ("decyl", Kind::Chain),
    ("undecyl", Kind::Chain),
    ("dodecyl", Kind::Chain),
    ("tridecyl", Kind::Chain),
    ("tetradecyl", Kind::Chain),
    ("hexadecyl", Kind::Chain),
    ("cetyl", Kind::Chain),
    ("octadecyl", Kind::Chain),
    ("allyl", Kind::Chain),
    ("vinyl", Kind::Chain),
    ("propargyl", Kind::Chain),
    ("benzyl", Kind::Chain),
    ("phenethyl", Kind::Chain),
    ("trityl", Kind::Chain),
    ("acetyl", Kind::Chain),
    ("benzoyl", Kind::Chain),
    ("formyl", Kind::Chain),
    ("tosyl", Kind::Chain),
    ("mesyl", Kind::Chain),
    ("phenyl", Kind::Ring),
    ("cyclopropyl", Kind::Ring),
    ("cyclobutyl", Kind::Ring),
    ("cyclopentyl", Kind::Ring),
    ("cyclohexyl", Kind::Ring),
    ("cycloheptyl", Kind::Ring),
    ("cyclooctyl", Kind::Ring),
    ("fluoro", Kind::Atom),
    ("chloro", Kind::Atom),
    ("bromo", Kind::Atom),
    ("iodo", Kind::Atom),
    ("astato", Kind::Atom),
    ("hydroxy", Kind::Atom),
    ("cyano", Kind::Atom),
    ("nitro", Kind::Atom),
    ("nitroso", Kind::Atom),
    ("azido", Kind::Atom),
    ("carboxy", Kind::Atom),
    ("phosphono", Kind::Atom),
    ("sulfo", Kind::Atom),
    ("mercapto", Kind::Atom),
    ("borono", Kind::Atom),
    ("oxo", Kind::Atom),
    ("thioxo", Kind::Atom),
    ("ethoxy", Kind::Atom),
    ("propoxy", Kind::Atom),
    ("isopropoxy", Kind::Atom),
    ("butoxy", Kind::Atom),
    ("isobutoxy", Kind::Atom),
    ("tert-butoxy", Kind::Atom),
    ("phenoxy", Kind::Atom),
    ("benzyloxy", Kind::Atom),
    ("acetoxy", Kind::Atom),
    ("benzoyloxy", Kind::Atom),
    ("acetamido", Kind::Atom),
    ("benzamido", Kind::Atom),
    ("amino", Kind::Link(2)),
    ("imino", Kind::Link(1)),
    ("oxy", Kind::Link(1)),
    ("thio", Kind::Link(1)),
    ("sulfanyl", Kind::Link(1)),
    ("sulfinyl", Kind::Link(1)),
    ("sulfonyl", Kind::Link(1)),
    ("carbonyl", Kind::Link(1)),
    ("carbamoyl", Kind::Link(2)),
    ("thiocarbamoyl", Kind::Link(2)),
    ("carbamothioyl", Kind::Link(2)),
    ("sulfamoyl", Kind::Link(2)),
    ("ethynyl", Kind::Link(1)),
    ("silyl", Kind::Link(3)),
    ("stannyl", Kind::Link(3)),
    ("germyl", Kind::Link(3)),
    ("phosphoryl", Kind::Link(2)),
    ("phosphinothioyl", Kind::Link(2)),
    ("phosphorothioyl", Kind::Link(2)),
    ("phosphinoyl", Kind::Link(2)),
    ("phosphino", Kind::Link(2)),
    ("phosphanyl", Kind::Link(2)),
];

/// The links that take a group of their own even where another atom beside them could: the
/// words after them stand on them, "(methylcarbamoyl)amino".
const DEEP: &[&str] = &["ethynyl", "carbamoyl", "thiocarbamoyl", "carbamothioyl", "sulfamoyl", "silyl", "stannyl", "germyl", "phosphoryl", "phosphinothioyl", "phosphorothioyl", "phosphinoyl", "phosphino", "phosphanyl"];

/// The parents of one atom that takes all the groups before it: how many.
const CENTRES: &[(&str, usize)] = &[
    ("silane", 4),
    ("silanol", 3),
    ("stannane", 4),
    ("germane", 4),
    ("plumbane", 4),
    ("borane", 3),
    ("phosphane", 3),
    ("phosphine", 3),
    ("arsane", 3),
    ("arsine", 3),
    ("stibane", 3),
    ("stibine", 3),
];

/// A word of a run at the start of `low`: its length with a multiplier, how many groups it
/// stands for, and what it does.
fn word(low: &str) -> Option<(usize, usize, Kind)> {
    let longest = |t: &str| WORDS.iter().filter(|w| t.starts_with(w.0)).max_by_key(|w| w.0.len()).copied();
    let (skip, count, (w, kind)) = longest(low).map(|w| (0, 1, w)).or_else(|| {
        [("di-", 2), ("tri-", 3), ("di", 2), ("tri", 3), ("tetra", 4)].iter().find_map(|&(m, k)| {
            let t = low.strip_prefix(m)?;
            longest(t).filter(|w| !m.ends_with('-') || w.0.starts_with("tert-") || w.0.starts_with("sec-")).map(|w| (m.len(), k, w))
        })
    })?;
    let after = &low[skip + w.len()..];
    // Not the beginning of a longer word: "hydroxylamine", "phenylene", "thiophenol".
    let cut = match w {
        "hydroxy" => after.starts_with('l'),
        "sulfo" => after.starts_with(['n', 'l', 'x']),
        "oxo" => after.starts_with(['l', 'n']),
        "thio" => after.starts_with(|c: char| c.is_ascii_alphabetic()) && word(after).is_none(),
        "oxy" => after.starts_with("gen"),
        "nitro" => after.starts_with("gen"),
        "phosphino" => ["thio", "dithio", "seleno", "diseleno", "telluro", "imid", "amid", "us", "yl", "line", "lin-", "lin", "di", "tri"].iter().any(|t| after.starts_with(t)),
        _ => w.ends_with("yl") && ["ene", "idene", "idyne", "ium"].iter().any(|t| after.starts_with(t)) || w == "methylene" && after.starts_with("di"),
    };
    // (Only "amino" is multiplied as it stands: "diamino", not "dioxy", "disulfanyl".)
    let many = matches!(kind, Kind::Link(_)) && count > 1 && w != "amino";
    (!cut && !many).then_some((skip + w.len(), count, kind))
}

/// The class of a group in enclosing marks, by its last word.
fn enclosed_kind(inner: &str) -> Kind {
    let t = inner.trim_end_matches([')', ']', '}']);
    if ["oyl", "carbonyl", "acetyl", "benzyl", "sulfonyl", "formyl"].iter().any(|e| t.ends_with(e)) {
        return Kind::Chain;
    }
    if t.ends_with("phenyl") || t.rfind("cyclo").is_some_and(|k| t[k..].ends_with("yl") && t[k..].chars().all(|c| c.is_ascii_lowercase())) {
        return Kind::Ring;
    }
    // "(pyridin-4-yl)", "(5-nitrofuran-2-yl)": a ring named with the place of its free valence.
    if let Some(head) = t.strip_suffix("-yl") {
        let stem = head.trim_end_matches(|c: char| c.is_ascii_digit() || c == 'h' || c == '(').trim_end_matches('-');
        if !["an", "en", "yn"].iter().any(|e| stem.ends_with(e)) || stem.contains("cyclo") || stem.ends_with("furan") || stem.ends_with("thiophen") || stem.ends_with("pyran") {
            return Kind::Ring;
        }
        return Kind::Chain;
    }
    if t.ends_with("yl") { Kind::Chain } else { Kind::Atom }
}

/// One of the groups on the atom that comes next.
#[derive(Clone, Debug)]
struct Piece {
    text: String,
    count: usize,
    kind: Kind,
    /// Put together from others, so that it needs marks of its own.
    made: bool,
}

/// The run of groups that starts at `at` in a name (`low`: in small letters).
struct Run {
    /// Where the words end, and with them the run.
    end: usize,
    pieces: Vec<Piece>,
    /// Whether the groups had to be told apart by marks the name does not have.
    told: bool,
    /// How many of the first word there were ("2,6-dichloromethyl").
    first: usize,
}

fn joined(on: &[Piece], apart: bool) -> String {
    let mut out = String::new();
    for (k, p) in on.iter().enumerate() {
        let bare = ["", "bis", "tris", "di", "tri"].iter().any(|m| p.text.strip_prefix(m).is_some_and(|t| t.starts_with(['(', '[', '{'])));
        if p.made || apart && k > 0 && !bare {
            out += &format!("({})", p.text);
        } else {
            out += &p.text;
        }
    }
    out
}

fn run(name: &str, low: &str, at: usize, lettered: bool) -> Option<Run> {
    let mut on: Vec<Piece> = Vec::new();
    let mut told = false;
    let mut first = 0;
    let mut p = at;
    while p < low.len() {
        let rest = &low[p..];
        // A group in marks, with "bis" or "tris" before it.
        let (mult, k) = [("bis", 2), ("tris", 3), ("di", 2), ("tri", 3)].into_iter().find(|(m, _)| rest.strip_prefix(m).is_some_and(|t| t.starts_with(['(', '['])) ).map_or(("", 1), |x| x);
        if rest[mult.len()..].starts_with(['(', '[', '{']) {
            let open = p + mult.len();
            let shut = level_end(low, open + 1);
            if shut >= low.len() || !matches!(low.as_bytes()[shut], b')' | b']' | b'}') {
                return None;
            }
            let inner = &low[open + 1..shut];
            // (Not a descriptor or the letters of a fusion name.)
            if low[shut + 1..].starts_with('-') || !inner.contains(|c: char| c.is_ascii_lowercase()) || inner.len() < 3 {
                break;
            }
            if first == 0 {
                first = k;
            }
            on.push(Piece { text: name[p..=shut].to_string(), count: k, kind: enclosed_kind(inner), made: false });
            p = shut + 1;
            continue;
        }
        // ("diisopropylphosphino-methyl": the phosphorus atom has all its groups, so the methyl
        // group after the hyphen carries it.)
        if rest.starts_with("-methyl") && on.len() == 1 && on[0].made && ["phosphino", "phosphanyl"].iter().any(|w| on[0].text.to_ascii_lowercase().ends_with(w)) && !rest["-methyl".len()..].starts_with(|c: char| c.is_ascii_alphabetic()) {
            on = vec![Piece { text: format!("({})methyl", on[0].text), count: 1, kind: Kind::Chain, made: true }];
            told = true;
            p += "-methyl".len();
            continue;
        }
        let Some((len, count, kind)) = word(rest) else { break };
        let text = &name[p..p + len];
        let after = &low[p + len..];
        let total: usize = on.iter().map(|x| x.count).sum();
        let bare = &low[p..p + len];
        if first == 0 {
            first = count;
        }
        match kind {
            Kind::Link(max) if !on.is_empty() && count == 1 => {
                let amino = |x: &Piece| x.text.to_ascii_lowercase().trim_end_matches([')', ']', '}']).ends_with("amino");
                if bare == "imino" && on.last().is_some_and(amino) || bare == "amino" && on.last().is_some_and(|x| x.text.to_ascii_lowercase().trim_end_matches([')', ']', '}']).ends_with("imino")) {
                    // "aminoiminomethyl": two groups on the carbon atom, not one on nitrogen.
                    on.push(Piece { text: text.into(), count: 1, kind: Kind::Atom, made: false });
                    told = true;
                } else if total <= max {
                    // (The letter N in front is that of the amino group: "N-methylaminomethyl".)
                    if lettered && bare == "amino" && on.len() == 1 && !on[0].made {
                        return None;
                    }
                    let t = joined(&on, false) + text;
                    told |= DEEP.contains(&bare) && after.starts_with(|c: char| c.is_ascii_alphabetic());
                    on = vec![Piece { text: t, count: 1, kind: Kind::Atom, made: true }];
                } else if bare == "amino" && on.iter().all(|x| x.text.starts_with("tris") || x.text.starts_with("bis")) {
                    on.push(Piece { text: text.into(), count: 1, kind: Kind::Atom, made: false });
                    told = true;
                } else {
                    return None;
                }
            }
            Kind::One if !on.is_empty() && count == 1 => {
                // How many groups the next atom would get if this one stood beside the others.
                let (room, others) = room_after(low, p + len);
                let beside = total + 1 + others;
                let heavy = room.is_some_and(|r| r.1);
                let last = on.last()?;
                let carried = on.iter().all(|x| matches!(x.kind, Kind::Atom | Kind::Ring));
                let nest = match room {
                    Some((r, true)) => beside > r,
                    Some((r, false)) => carried || beside > r,
                    None => carried,
                };
                if nest {
                    // (Not "chlorophenylmethyl", where the ring's own group has no place.)
                    let ring_word = |x: &Piece| x.kind == Kind::Ring && !x.text.starts_with(['(', '[']) && !x.text.contains(['(', '-']);
                    let mixed = on.windows(2).any(|w| w[0].kind == Kind::Atom && w[1].count == 1 && ring_word(&w[1]));
                    if mixed || total > if bare == "methyl" || bare == "methoxy" { 3 } else { 2 } {
                        return None;
                    }
                    let t = joined(&on, true) + text;
                    on = vec![Piece { text: t, count: 1, kind: if bare == "methoxy" { Kind::Atom } else { Kind::Chain }, made: true }];
                    told = true;
                } else if heavy && last.kind != Kind::Chain {
                    on.push(Piece { text: text.into(), count: 1, kind: Kind::Chain, made: false });
                    told = true;
                } else if last.kind == Kind::Atom {
                    return None;
                } else {
                    on.push(Piece { text: text.into(), count: 1, kind: Kind::Chain, made: false });
                }
            }
            _ => {
                let kind = match kind {
                    Kind::One if bare.ends_with("methoxy") => Kind::Atom,
                    Kind::One => Kind::Chain,
                    Kind::Link(_) => Kind::Atom,
                    k => k,
                };
                // "hydroxyethyl", "chlorophenyl": a group with one of its own and no place for it.
                if let Some(last) = on.last().filter(|x| x.kind == Kind::Atom && count == 1 && matches!(kind, Kind::Chain | Kind::Ring) && !x.text.ends_with(')')) {
                    if lettered && on.len() == 1 && bare == "ethyl" && last.count == 1 {
                        let t = if last.made { format!("2-({})ethyl", last.text) } else { format!("2-{}ethyl", last.text) };
                        on = vec![Piece { text: t, count: 1, kind: Kind::Chain, made: true }];
                        told = true;
                        p += len;
                        continue;
                    }
                    return None;
                }
                on.push(Piece { text: text.into(), count, kind, made: false });
            }
        }
        p += len;
    }
    (!on.is_empty()).then_some(Run { end: p, pieces: on, told, first })
}

/// What the words from `at` on lead to: how many groups the atom after them takes and whether
/// that is a parent of one atom, and the number of groups that stand between.
fn room_after(low: &str, at: usize) -> (Option<(usize, bool)>, usize) {
    let mut p = at;
    let mut others = 0;
    loop {
        let rest = &low[p..];
        if let Some(c) = CENTRES.iter().find(|c| rest.starts_with(c.0)) {
            return (Some((c.1, true)), others);
        }
        match word(rest) {
            Some((_, 1, Kind::Link(max))) => return (Some((max, false)), others),
            Some((len, count, _)) => {
                others += count;
                p += len;
            }
            None => return (None, others),
        }
    }
}

/// The locants at the start of `t` with their hyphen: how long, how many, and whether they are
/// letters of nitrogen atoms.
fn lead(t: &str) -> Option<(usize, usize, bool)> {
    let end = t.find('-')?;
    let list = &t[..end];
    let plain = |x: &str| x.trim_end_matches(['\'', '′', '″']).to_string();
    let number = |x: &str| {
        let x = plain(x);
        !x.is_empty() && x.starts_with(|c: char| c.is_ascii_digit()) && x.trim_start_matches(|c: char| c.is_ascii_digit()).len() <= 1
    };
    let letter = |x: &str| {
        let x = plain(x);
        x == "n" || x.strip_prefix('n').is_some_and(|d| d.chars().all(|c| c.is_ascii_digit()))
    };
    let items: Vec<&str> = list.split(',').collect();
    if items.iter().all(|x| number(x)) {
        return Some((end + 1, items.len(), false));
    }
    if items.iter().all(|x| letter(x)) {
        return Some((end + 1, items.len(), true));
    }
    (matches!(list, "o" | "m" | "p")).then_some((end + 1, 1, false))
}

/// Marks round the groups that are put together from others: "2-(cyanomethylamino)ethanol" →
/// "2-((cyanomethyl)amino)ethanol", "N-hydroxymethylurea" → "N-(hydroxymethyl)urea".
fn nested(name: &str) -> Option<String> {
    let low = name.to_ascii_lowercase();
    if !["meth", "carbamoyl", "sulfamoyl", "silyl", "phosph", "stannyl", "ethynyl", "n-", "n'-"].iter().any(|w| low.contains(w)) {
        return None;
    }
    let b = low.as_bytes();
    for i in 0..b.len() {
        if !(b[i].is_ascii_lowercase() || b[i].is_ascii_digit() || b[i] == b'(' || b[i] == b'[') || !low.is_char_boundary(i) {
            continue;
        }
        let begins = i == 0 || matches!(b[i - 1], b' ' | b'(' | b'[' | b'{') || b[i - 1] == b'-' && i >= 2 && (b[i - 2].is_ascii_alphabetic() || matches!(b[i - 2], b')' | b']' | b'}'));
        if !begins || i > 0 && b[i - 1] == b'-' && lead(&low[word_start(&low, i - 1)..]).is_some_and(|l| word_start(&low, i - 1) + l.0 == i) {
            continue;
        }
        let mut at = i;
        let (mut places, mut lettered) = (0, false);
        if let Some((len, n, letters)) = lead(&low[at..]) {
            at += len;
            places = n;
            lettered = letters;
            if letters && n > 1 {
                continue;
            }
            // ("1-hydroxy-1-phenylmethyl": both groups are on the one carbon atom.)
            if n == 1 && i > 0 && low[..i].contains(&low[i..at]) {
                continue;
            }
        } else if i > 0 && b[i - 1] == b'-' {
            // ("tert-butoxymethyl", "perfluoro-tert-butoxymethyl")
            continue;
        }
        // "N-4-methoxybenzylacetamide", "(4-chlorophenylmethyl)amino": a ring with a group whose
        // place is said, as the first of the run.
        let own = lead(&low[at..]).filter(|l| !l.2).map(|l| (at, l)).or_else(|| (places > 0 && !lettered && (i == 0 || matches!(b[i - 1], b'(' | b'[' | b'{'))).then_some((i, (at - i, places, false))));
        if let Some((from, (len, n, _))) = own {
            let ring = ring_unit(&low, from + len, n);
            if let Some(end) = ring {
                let unit = &name[from..end];
                let next = &low[end..];
                let benzyl = low[..end].ends_with("benzyl") || low[..end].ends_with("phenethyl");
                if lettered && from > i && next.starts_with(|c: char| c.is_ascii_lowercase()) && word(next).is_none() {
                    return Some(format!("{}({unit}){}", &name[..from], &name[end..]));
                }
                if !benzyl && next.starts_with("methyl") && word(next).is_some_and(|w| w.0 == 6) && !next[6..].starts_with(')') && !next[6..].starts_with(']') {
                    let tail = &next[6..];
                    let whole = i > 0 && matches!(b[i - 1], b'(' | b'[' | b'{');
                    if (whole || lettered) && word(tail).is_some() {
                        return Some(format!("{}(({unit})methyl){}", &name[..from], &name[end + 6..]));
                    }
                }
            }
            if from > i {
                continue;
            }
        }
        let Some(r) = run(name, &low, at, lettered) else { continue };
        if !r.told {
            continue;
        }
        let rest = &low[r.end..];
        let shut = rest.starts_with([')', ']', '}']);
        let whole = (i > 0 && matches!(b[i - 1], b'(' | b'[' | b'{') && shut || rest.is_empty() || rest.starts_with(' ')) && at == i;
        // (The amines and the acids of sulfur have ways of their own, and so have the esters
        // written as one word: "fluoromethyltosylate".)
        if ["amine", "sulfon", "sulfin", "sulfam", "carb", "tosylate", "mesylate", "triflate"].iter().any(|t| rest.starts_with(t)) {
            continue;
        }
        // "(1-hydroxymethyl)benzene": the only place there is.
        if let [one] = &r.pieces[..] {
            if at > i && &low[i..at] == "1-" && shut && i > 0 && matches!(b[i - 1], b'(' | b'[' | b'{') && low[..r.end].ends_with("methyl") {
                return Some(format!("{}{}{}", &name[..i], one.text, &name[r.end..]));
            }
        }
        let made = match &r.pieces[..] {
            [one] if whole => one.text.clone(),
            [one] if places > 1 => {
                // "2,6-dichloromethyl…": two of the whole group.
                let word = ["", "", "di", "tri", "tetra"].get(places)?;
                let many = ["", "", "bis", "tris", "tetrakis"].get(places)?;
                let bare = one.text.strip_prefix(word).filter(|_| r.first == places);
                match bare {
                    Some(t) => format!("{many}({t})"),
                    None => continue,
                }
            }
            all => joined(all, r.pieces.iter().any(|p| p.kind == Kind::Chain && !p.made && low[r.end..].starts_with(|c: char| c.is_ascii_lowercase()) && CENTRES.iter().any(|c| rest.starts_with(c.0)))),
        };
        if made == name[at..r.end] {
            continue;
        }
        return Some(format!("{}{made}{}", &name[..at], &name[r.end..]));
    }
    None
}

/// Where the word that ends before `end` begins: after a space, an enclosing mark or a hyphen.
fn word_start(low: &str, end: usize) -> usize {
    low[..end].rfind([' ', '(', '[', '{', '-', ')', ']', '}']).map_or(0, |k| k + 1)
}

/// The end of "chlorophenyl", "dimethoxybenzyl" at `at`, where the atoms before the ring are as
/// many as the `places` in front.
fn ring_unit(low: &str, at: usize, places: usize) -> Option<usize> {
    let mut p = at;
    let mut n = 0;
    loop {
        let (len, count, kind) = word(&low[p..])?;
        let w = &low[p..p + len];
        p += len;
        if ["phenyl", "benzyl", "phenethyl"].contains(&w) {
            return (n == places && n > 0).then_some(p);
        }
        if count == 1 && kind == Kind::Chain && n > 0 || matches!(kind, Kind::Link(_)) && !["amino", "diamino"].contains(&w) {
            return None;
        }
        n += count;
        if n > places {
            return None;
        }
    }
}

/// The first word of a name and what follows it: "methylpyridinium", " iodide".
fn first_word(low: &str) -> (&str, &str) {
    let mut depth = 0i32;
    for (i, c) in low.char_indices() {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            ' ' if depth == 0 => return (&low[..i], &low[i..]),
            _ => {}
        }
    }
    (low, "")
}

/// The groups that make up all of `head`, each with its number; none where a word is unknown or
/// has a place of its own.
fn groups(head: &str) -> Option<Vec<Piece>> {
    if head.is_empty() {
        return None;
    }
    let r = run(head, head, 0, false)?;
    (r.end == head.len()).then_some(r.pieces)
}

/// The cations of nitrogen rings, with the places of the groups that make the nitrogen
/// quaternary: "methylpyridinium", "butylmethylimidazolium", "dimethylpyrrolidinium".
fn onium_rings(low: &str) -> Option<String> {
    const RINGS: &[(&str, &[&str], &str)] = &[
        ("isoquinolinium", &["2"], "isoquinolin-2-ium"),
        ("quinolinium", &["1"], "quinolin-1-ium"),
        ("bipyridinium", &[], ""),
        ("pyridinium", &["1"], "pyridin-1-ium"),
        ("acridinium", &["10"], "acridin-10-ium"),
        ("pyrazinium", &["1"], "pyrazin-1-ium"),
        ("pyridazinium", &["1"], "pyridazin-1-ium"),
        ("pyrimidinium", &["1"], "pyrimidin-1-ium"),
        ("pyrrolidinium", &["1", "1"], "pyrrolidin-1-ium"),
        ("piperidinium", &["1", "1"], "piperidin-1-ium"),
        ("azepanium", &["1", "1"], "azepan-1-ium"),
        ("thiomorpholinium", &["4", "4"], "thiomorpholin-4-ium"),
        ("morpholinium", &["4", "4"], "morpholin-4-ium"),
        ("benzimidazolium", &["1", "3"], "benzimidazol-3-ium"),
        ("imidazolium", &["1", "3"], "imidazol-3-ium"),
        ("benzothiazolium", &["3"], "1,3-benzothiazol-3-ium"),
        ("thiazolium", &["3"], "1,3-thiazol-3-ium"),
    ];
    if !low.contains("inium") && !low.contains("olium") && !low.contains("anium") {
        return None;
    }
    let (w, rest) = first_word(low);
    let (_, places, ring) = RINGS.iter().find(|r| w.ends_with(r.0))?;
    let head = &w[..w.len() - RINGS.iter().find(|r| w.ends_with(r.0))?.0.len()];
    if places.is_empty() || head.contains(|c: char| c.is_ascii_digit()) {
        return None;
    }
    let gs = groups(head)?;
    // (An atom on such a ring is on carbon, and its place would have to be said.)
    if gs.iter().any(|g| matches!(g.kind, Kind::Atom)) {
        return None;
    }
    let total: usize = gs.iter().map(|g| g.count).sum();
    let both = places.len() == 2 && places[0] != places[1];
    if total > places.len() || both && total != 2 {
        return None;
    }
    let mut at = 0;
    let mut parts = Vec::new();
    for g in &gs {
        let text = if g.made { format!("({})", g.text) } else { g.text.clone() };
        parts.push(format!("{}-{text}", places[at..at + g.count].join(",")));
        at += g.count;
    }
    // ("1-butyl-1-methyl", with a hyphen where the ring begins with a number.)
    let sep = if ring.starts_with(|c: char| c.is_ascii_digit()) { "-" } else { "" };
    Some(format!("{}{sep}{ring}{rest}", parts.join("-")))
}

/// The cations of rings with several nitrogen atoms, whose charge is on the second of the two that
/// carry groups: "2,3,5-triphenyltetrazolium", "1,4-dimethyl-1,2,4-triazolium",
/// "1,2-dimethylpyrazolium".
fn azolium(low: &str) -> Option<String> {
    const RINGS: &[(&str, &str)] = &[("1,2,4-triazol", "124"), ("1,2,3-triazol", "123"), ("benzotriazol", "123"), ("tetrazol", "1234"), ("indazol", "12"), ("pyrazol", "12")];
    let (w, rest) = first_word(low);
    let stem = w.strip_suffix("ium")?;
    let (ring, nitrogens) = RINGS.iter().find(|r| stem.ends_with(r.0))?;
    let head = stem[..stem.len() - ring.len()].trim_end_matches('-');
    let head = ["-1h", "-2h", "-4h"].iter().find_map(|h| head.strip_suffix(h)).unwrap_or(head);
    // The places at the top of the name that are nitrogen atoms.
    let chars: Vec<char> = head.chars().collect();
    let mut on: Vec<char> = Vec::new();
    let (mut depth, mut i, mut begins) = (0i32, 0, true);
    while i < chars.len() {
        if depth == 0 && begins && chars[i].is_ascii_digit() {
            let end = (i..chars.len()).find(|&k| !(chars[k].is_ascii_digit() || chars[k] == ','))?;
            if chars[end] == '-' {
                let list: String = chars[i..end].iter().collect();
                on.extend(list.split(',').filter(|l| l.len() == 1 && nitrogens.contains(l)).filter_map(|l| l.chars().next()));
            }
            i = end;
            begins = false;
            continue;
        }
        depth += i32::from("([{".contains(chars[i])) - i32::from(")]}".contains(chars[i]));
        begins = chars[i] == '-';
        i += 1;
    }
    on.sort_unstable();
    let [a, b] = on[..] else { return None };
    (a != b).then(|| format!("{head}-{a}h-{ring}-{b}-ium{rest}"))
}

/// "1,1'-dimethyl-4,4'-bipyridinium dichloride" → "…-4,4'-bipyridine-1,1'-diium dichloride".
fn bipyridinium(low: &str) -> Option<String> {
    let k = low.find("-bipyridinium").or_else(|| low.find("-bipyridylium"))?;
    let (head, tail) = (&low[..k], &low[k + "-bipyridinium".len()..]);
    let (front, joint) = head.split_at(head.len() - head.chars().rev().take_while(|c| c.is_ascii_digit() || matches!(c, ',' | '\'' | '′')).map(char::len_utf8).sum::<usize>());
    let front = front.replace("n,n'-", "1,1'-").replace("n,n′-", "1,1′-");
    if front.starts_with("1,1'-") || front.starts_with("1,1′-") || front.contains("1'-") || front.contains("1′-") {
        return Some(format!("{front}{joint}-bipyridine-1,1'-diium{tail}"));
    }
    Some(format!("{front}{joint}-bipyridin-1-ium{tail}"))
}

/// Groups on a nitrogen heterocycle whose usual meaning is the nitrogen atom: "methylpiperazine",
/// "acetylpiperidine", "bromosuccinimide", "vinylcarbazole", "hydroxybenzotriazole".
fn ring_nitrogen(low: &str) -> Option<String> {
    const RINGS: &[(&str, &str)] = &[
        ("piperazine", "1"),
        ("thiomorpholine", "4"),
        ("morpholine", "4"),
        ("pyrrolidine", "1"),
        ("piperidine", "1"),
        ("azetidine", "1"),
        ("aziridine", "1"),
        ("succinimide", "n"),
        ("maleimide", "n"),
        ("phthalimide", "n"),
        ("carbazole", "9"),
        ("benzotriazole", "1"),
        ("imidazole", "1"),
    ];
    let (w, rest) = first_word(low);
    if w == "dimethylaminopyridine" {
        return Some(format!("4-(dimethylamino)pyridine{rest}"));
    }
    let (ring, place) = RINGS.iter().find(|r| w.ends_with(r.0))?;
    let head = &w[..w.len() - ring.len()];
    let (head, short) = match head.strip_suffix('-') {
        Some(h) if ["boc", "cbz", "fmoc", "z"].contains(&h) => (h, true),
        Some(_) => return None,
        None => (head, false),
    };
    if short {
        return Some(format!("{place}-{head}-{ring}{rest}"));
    }
    if head.is_empty() || head.contains(|c: char| c.is_ascii_digit()) {
        return None;
    }
    let gs = if head == "hydroxyethyl" { vec![Piece { text: "2-hydroxyethyl".into(), count: 1, kind: Kind::Chain, made: true }] } else { groups(head)? };
    let [g] = &gs[..] else { return None };
    if g.count != 1 {
        return None;
    }
    let acyl = ["acetyl", "benzoyl", "formyl", "tosyl", "mesyl", "nitroso", "nitro", "trityl"].contains(&g.text.as_str()) || g.text.ends_with("sulfonyl") || g.text.ends_with("carbonyl") || g.text.ends_with("silyl");
    let fits = match *ring {
        "piperazine" | "morpholine" | "thiomorpholine" => g.kind != Kind::Atom || acyl,
        "succinimide" | "maleimide" | "phthalimide" => true,
        "carbazole" => acyl || ["vinyl", "ethyl", "phenyl", "benzyl"].contains(&g.text.as_str()),
        "benzotriazole" => g.text == "hydroxy" || acyl,
        "imidazole" => acyl,
        _ => acyl || g.text == "benzyl" || g.text == "2-hydroxyethyl",
    };
    let text = if g.made { format!("({})", g.text) } else { g.text.clone() };
    fits.then(|| format!("{place}-{text}{ring}{rest}"))
}

/// The letters N and N′ on hydrazine as its numbers: "N-methyl-N-phenylhydrazine" →
/// "1-methyl-1-phenylhydrazine".
fn hydrazine_letters(low: &str) -> Option<String> {
    let (w, rest) = first_word(low);
    if !w.ends_with("hydrazine") || !w.contains('n') {
        return None;
    }
    let b = w.as_bytes();
    let mut out = String::new();
    let mut depth = 0i32;
    let mut i = 0;
    let mut changed = false;
    while i < w.len() {
        if depth == 0 && (i == 0 || b[i - 1] == b'-') {
            if let Some((len, _, true)) = lead(&w[i..]) {
                let list: Vec<String> = w[i..i + len - 1].split(',').map(|x| if x.ends_with(['\'', '′', '2']) { "2".to_string() } else { "1".to_string() }).collect();
                out += &format!("{}-", list.join(","));
                i += len;
                changed = true;
                continue;
            }
        }
        let c = w[i..].chars().next()?;
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            _ => {}
        }
        out.push(c);
        i += c.len_utf8();
    }
    // ("N-Boc-hydrazine")
    changed.then(|| out.replace("boc-hydrazine", "(tert-butoxycarbonyl)hydrazine") + rest)
}

/// The parent amine of the last group an amine is named by.
fn amine_parent(group: &str) -> Option<&'static str> {
    Some(match group {
        "methyl" => "methanamine",
        "ethyl" => "ethanamine",
        "propyl" => "propan-1-amine",
        "isopropyl" => "propan-2-amine",
        "butyl" => "butan-1-amine",
        "isobutyl" => "2-methylpropan-1-amine",
        "tert-butyl" => "2-methylpropan-2-amine",
        "pentyl" => "pentan-1-amine",
        "hexyl" => "hexan-1-amine",
        "octyl" => "octan-1-amine",
        "decyl" => "decan-1-amine",
        "dodecyl" => "dodecan-1-amine",
        "tetradecyl" => "tetradecan-1-amine",
        "hexadecyl" => "hexadecan-1-amine",
        "octadecyl" => "octadecan-1-amine",
        "allyl" => "prop-2-en-1-amine",
        "benzyl" => "1-phenylmethanamine",
        "phenethyl" => "2-phenylethan-1-amine",
        "phenyl" => "aniline",
        "cyclopropyl" => "cyclopropanamine",
        "cyclopentyl" => "cyclopentanamine",
        "cyclohexyl" => "cyclohexanamine",
        _ => return None,
    })
}

/// Amines named by two or three groups on their nitrogen atom: "dimethylethylamine",
/// "N-nitrosomethylethylamine", "bis(2-hydroxyethyl)methylamine", "benzylidenemethylamine".
fn amine_groups(low: &str) -> Option<String> {
    let (w, rest) = first_word(low);
    let head = w.strip_suffix("amine")?;
    if let Some(r) = head.strip_prefix("benzylidene") {
        let g = groups(r)?;
        return match &g[..] {
            [one] if one.count == 1 && !one.made && one.kind != Kind::Atom => Some(format!("n-{}-1-phenylmethanimine{rest}", one.text)),
            _ => None,
        };
    }
    if head == "phenylethyl" {
        return Some(format!("2-phenylethan-1-amine{rest}"));
    }
    // The groups cited with the letter N, then the rest.
    let mut lettered = false;
    let mut on: Vec<Piece> = Vec::new();
    let mut text = head;
    while let Some((len, _, true)) = lead(text) {
        lettered = true;
        text = &text[len..];
        // Up to the next letter, or all of what is left.
        let end = ["-n-", "-n,n-"].iter().filter_map(|m| text.find(m)).min().unwrap_or(text.len());
        let part = &text[..end];
        let part = if let Some(r) = part.strip_prefix("boc-") {
            on.push(Piece { text: "(tert-butoxycarbonyl)".into(), count: 1, kind: Kind::Atom, made: false });
            r
        } else if part == "boc" {
            on.push(Piece { text: "(tert-butoxycarbonyl)".into(), count: 1, kind: Kind::Atom, made: false });
            ""
        } else {
            part
        };
        on.extend(plain_groups(part)?);
        text = text[end..].strip_prefix('-').unwrap_or("");
    }
    on.extend(plain_groups(text)?);
    let total: usize = on.iter().map(|g| g.count).sum();
    if on.len() < 2 || !(2..=3).contains(&total) {
        return None;
    }
    let atom = on.iter().any(|g| g.kind == Kind::Atom && !g.text.starts_with('('));
    let last = on.last()?.clone();
    if !lettered {
        // "phenylmethylamine", "diphenylmethylamine", "cyclohexylethylamine": one group.
        let rings_first = on[0].kind == Kind::Ring && last.count == 1 && last.kind == Kind::Chain && !(on[0].count == 2 && on[0].text.contains("cyclo"));
        let two_chains = on.len() == 2 && on.iter().all(|g| g.kind == Kind::Chain && g.count == 1);
        if atom || rings_first || two_chains {
            return None;
        }
    }
    // The parent is the last group that has one, and the others are on its nitrogen atom.
    let parent = (0..on.len()).rev().find(|&k| on[k].count == 1 && amine_parent(&on[k].text).is_some());
    if let Some(k) = parent {
        let p = amine_parent(&on[k].text)?;
        let mut others: Vec<String> = Vec::new();
        for (_, g) in on.iter().enumerate().filter(|x| x.0 != k) {
            others.push(format!("{}-{}", vec!["n"; g.count].join(","), g.text));
        }
        let sep = if p.starts_with(|c: char| c.is_ascii_digit()) { "-" } else { "" };
        return Some(format!("{}{sep}{p}{rest}", others.join("-")));
    }
    let mut out = String::new();
    for (k, g) in on.iter().enumerate() {
        out += &if k == 0 || g.text.contains('(') { g.text.clone() } else { format!("({})", g.text) };
    }
    Some(format!("{out}amine{rest}"))
}

/// The groups of `t` one by one, none joined to another: "methylethyl", "bis(2-chloroethyl)methyl".
fn plain_groups(t: &str) -> Option<Vec<Piece>> {
    let mut out = Vec::new();
    let mut p = 0;
    while p < t.len() {
        let rest = &t[p..];
        if let Some(r) = rest.strip_prefix('-') {
            p = t.len() - r.len();
            continue;
        }
        let (mult, k) = [("bis", 2), ("tris", 3)].into_iter().find(|(m, _)| rest.strip_prefix(m).is_some_and(|t| t.starts_with(['(', '[']))).map_or(("", 1), |x| x);
        if rest[mult.len()..].starts_with(['(', '[']) {
            let shut = level_end(t, p + mult.len() + 1);
            if shut >= t.len() {
                return None;
            }
            let inner = &t[p + mult.len() + 1..shut];
            if t[shut + 1..].starts_with('-') && !inner.ends_with("yl") {
                return None;
            }
            out.push(Piece { text: t[p..=shut].to_string(), count: k, kind: enclosed_kind(inner), made: false });
            p = shut + 1;
            continue;
        }
        let (len, count, kind) = word(rest)?;
        let kind = match kind {
            Kind::One if rest[..len].ends_with("methyl") => Kind::Chain,
            Kind::Chain | Kind::Ring => kind,
            Kind::Atom if ["nitroso", "nitro", "chloro", "bromo", "fluoro", "iodo", "astato"].contains(&&rest[..len]) => Kind::Atom,
            _ => return None,
        };
        out.push(Piece { text: rest[..len].to_string(), count, kind, made: false });
        p += len;
    }
    Some(out)
}

/// "p-chloro-L-phenylalanine" → "4-chloro-L-phenylalanine": the letters of the ring's places
/// before an amino acid with a phenyl ring.
fn phenyl_letters(name: &str) -> Option<String> {
    let low = name.to_ascii_lowercase();
    let k = ["phenylalan", "phenylglyc"].iter().filter_map(|w| low.find(w)).min()?;
    let start = word_start_before(&low[..k]);
    let n = [("p-", "4-"), ("m-", "3-"), ("o-", "2-")].iter().find(|m| low[start..].starts_with(m.0))?;
    let between = &low[start + 2..k];
    between.chars().all(|c| c.is_ascii_lowercase() || c == '-').then(|| format!("{}{}{}", &name[..start], n.1, &name[start + 2..]))
}

/// Where the text at one level of marks that ends `head` begins.
fn word_start_before(head: &str) -> usize {
    head.rfind([' ', '(', '[', '{']).map_or(0, |k| k + 1)
}

/// Groups on the usual atom of an amino acid's side chain: "nitrotyrosine", "hydroxylysine",
/// "cyclohexylalanine", "allylglycine".
fn amino_acid_groups(name: &str) -> Option<String> {
    const PLACES: &[(&str, &str)] = &[
        ("dihydroxyphenylalanin", "3,4-"),
        ("hydroxylysin", "5-"),
        ("diiodotyrosin", "3,5-"),
        ("dibromotyrosin", "3,5-"),
        ("nitrotyrosin", "3-"),
        ("iodotyrosin", "3-"),
        ("bromotyrosin", "3-"),
        ("chlorotyrosin", "3-"),
        ("hydroxytryptophan", "5-"),
        ("nitroarginin", "Nω-"),
        ("cyclohexylalanin", "3-"),
        ("cyclopropylalanin", "3-"),
        ("trifluoroalanin", "3,3,3-"),
        ("chloroalanin", "3-"),
        ("bromoalanin", "3-"),
        ("fluoroalanin", "3-"),
        ("tert-butylglycin", "2-"),
        ("cyclohexylglycin", "2-"),
        ("cyclopropylglycin", "2-"),
        ("cyclopentylglycin", "2-"),
        ("propargylglycin", "2-"),
        ("allylglycin", "2-"),
        ("vinylglycin", "2-"),
    ];
    let low = name.to_ascii_lowercase();
    PLACES.iter().find_map(|(w, place)| {
        let k = low.find(w)?;
        // (At the beginning of a word; the letters D and L stand before the parent, or before all.)
        let head = &low[..k];
        let free = head.is_empty() || head.ends_with(' ') || ["l-", "d-", "dl-", "(±)-"].iter().any(|m| head.ends_with(m) && matches!(head[..head.len() - m.len()].chars().next_back(), None | Some(' ' | '(')));
        free.then(|| format!("{}{place}{}", &name[..k], &name[k..]))
    })
}

/// "nitro-L-arginine" and the like, with the letter between the group and the acid.
fn nitro_arginine(name: &str) -> Option<String> {
    let low = name.to_ascii_lowercase();
    ["nitro-l-arginin", "nitro-d-arginin"].iter().any(|w| low.starts_with(w)).then(|| format!("Nω-{name}"))
}

/// Alkyl groups on the nitrogen atom of a small amide: "dimethylacetamide",
/// "isopropylacrylamide", "phenylbenzamide".
fn amide_groups(low: &str) -> Option<String> {
    let (w, rest) = first_word(low);
    let amide = ["formamide", "methacrylamide", "acrylamide", "acetamide", "benzamide"].into_iter().find(|a| w.ends_with(a))?;
    let head = &w[..w.len() - amide.len()];
    if head.is_empty() || head.contains(|c: char| c.is_ascii_digit() || "([{".contains(c)) {
        return None;
    }
    let gs = plain_groups(head)?;
    let total: usize = gs.iter().map(|g| g.count).sum();
    let alkyl = |g: &Piece| {
        let bare = g.text.trim_start_matches("di");
        let acyl = ["acetyl", "benzoyl", "formyl", "tosyl", "mesyl", "trityl"].contains(&bare);
        match g.kind {
            Kind::Chain => !acyl && (amide != "benzamide" || !["methyl", "ethyl"].contains(&bare) || g.count == 2 && bare == "ethyl"),
            Kind::Ring => amide == "formamide" || amide == "benzamide" || amide.ends_with("acrylamide") || bare != "phenyl",
            _ => false,
        }
    };
    if total > 2 || !gs.iter().all(alkyl) {
        return None;
    }
    let parts: Vec<String> = gs.iter().map(|g| format!("{}-{}", vec!["n"; g.count].join(","), g.text)).collect();
    Some(format!("{}{amide}{rest}", parts.join("-")))
}

/// One number before a ring and its parent: "2-chlorophenylhydrazine" is (2-chlorophenyl)-
/// hydrazine, "4-morpholinylaniline" 4-(morpholin-4-yl)aniline.
fn ring_number(low: &str) -> Option<String> {
    let (w, rest) = first_word(low);
    let (len, n, false) = lead(w)? else { return None };
    let tail = &w[len..];
    for parent in ["hydrazine", "thiourea", "urea", "guanidine", "thiosemicarbazide", "semicarbazide"] {
        let Some(head) = tail.strip_suffix(parent) else { continue };
        if w[..len - 1] == *"1" || head.contains(['-', '(', '[']) {
            return None;
        }
        if ring_unit(tail, 0, n) == Some(head.len()) {
            return Some(format!("({}){parent}{rest}", &w[..len + head.len()]));
        }
        // "2-hydroxyethylhydrazine"
        if let Some(g) = head.strip_suffix("ethyl").filter(|_| &w[..len - 1] == "2") {
            if word(g).is_some_and(|x| x.0 == g.len() && x.1 == 1 && x.2 == Kind::Atom || g == "amino" || g == "methoxy") {
                return Some(format!("({}){parent}{rest}", &w[..len + head.len()]));
            }
        }
        return None;
    }
    const RINGS: &[(&str, &str)] = &[
        ("thiomorpholinyl", "thiomorpholin-4-yl"),
        ("morpholinyl", "morpholin-4-yl"),
        ("piperidinyl", "piperidin-1-yl"),
        ("piperazinyl", "piperazin-1-yl"),
        ("pyrrolidinyl", "pyrrolidin-1-yl"),
        ("imidazolyl", "1h-imidazol-1-yl"),
        ("pyrazolyl", "1h-pyrazol-1-yl"),
        ("pyrrolyl", "1h-pyrrol-1-yl"),
        ("thienyl", "thiophen-2-yl"),
        ("furyl", "furan-2-yl"),
        ("furanyl", "furan-2-yl"),
        ("indolyl", "1h-indol-3-yl"),
    ];
    // The parents that need the number themselves.
    const PARENTS: &[&str] = &["aniline", "phenol", "benzoic acid", "benzaldehyde", "benzonitrile", "benzamide", "ethanol", "ethanamine", "ethylamine", "propanol", "propanoic acid", "propionic acid", "propanamine", "butanoic acid", "butyric acid", "propanamide", "propanenitrile"];
    let (ring, full) = RINGS.iter().find(|r| tail.starts_with(r.0))?;
    let parent = &tail[ring.len()..];
    let all = format!("{parent}{rest}");
    (n == 1 && PARENTS.iter().any(|p| all.starts_with(p))).then(|| format!("{}({full}){all}", &w[..len]))
}

/// A nuclide mark at the end of `head`, "…(1,2-¹³C₂)" or "…[2-13C]": where it starts, and the
/// locants in it as they are written.
fn label_at_end(head: &str) -> Option<(usize, Vec<String>)> {
    let close = head.chars().next_back().filter(|c| ")]".contains(*c))?;
    let at = head.rfind(if close == ')' { '(' } else { '[' })?;
    let label = &head[at + 1..head.len() - 1];
    let nuclide = |t: &str| ["13C", "14C", "¹³C", "¹⁴C", "2H", "3H", "²H", "³H"].iter().any(|n| t.starts_with(n));
    let (locants, rest) = label.split_once('-').unwrap_or(("", label));
    // (No other marks inside, and nothing but the nuclide after its locants.)
    let whole = nuclide(rest) && !label.contains(['(', ')', '[', ']', ' ']) && rest.chars().skip_while(|c| !c.is_ascii_uppercase()).skip(1).all(|c| c.is_ascii_digit() || "₀₁₂₃₄₅₆₇₈₉".contains(c));
    whole.then(|| (at, locants.split(',').filter(|l| !l.is_empty()).map(str::to_string).collect()))
}

/// "(1,2-¹³C₂)acetophenone", "4′-fluoro[2-¹³C]acetophenone": the carbonyl carbon atom and the
/// methyl one are its places 1 and 2, written without a prime; the ring's have one, and a mark
/// that speaks of them stays before the word.
pub(crate) fn labelled_acetophenone(name: &str) -> Option<String> {
    const WORD: &str = "acetophenone";
    let k = name.find(WORD)?;
    let start = name[..k].rfind(' ').map_or(0, |i| i + 1);
    let head = &name[start..k];
    let (at, locants) = label_at_end(head)?;
    if locants.is_empty() || !locants.iter().all(|l| l == "1" || l == "2") {
        return None;
    }
    let (groups, label) = head.split_at(at);
    if groups.is_empty() {
        return Some(format!("{}1-phenyl{label}ethan-1-one{}", &name[..start], &name[k + WORD.len()..]));
    }
    // With groups before the mark: the unlabelled name first, "1-(4-fluorophenyl)ethan-1-one".
    let plain = acetophenone(&format!("{}{WORD}", groups.trim_end_matches('-').to_lowercase()))?;
    let stem = plain.strip_suffix("ethan-1-one")?;
    Some(format!("{}{stem}{label}ethan-1-one{}", &name[..start], &name[k + WORD.len()..]))
}

/// "(1-¹³C)phenylalanine", "L-[¹³C₆]phenylalanine": the amino acid, no alanine with a labelled
/// phenyl group on it. Its places 1 to 3 are the chain's; six carbon atoms or five hydrogen
/// atoms without locants, and primed locants, are the ring's.
pub(crate) fn labelled_phenylalanine(name: &str) -> Option<String> {
    let k = name.find("phenylalanin")?;
    let rest = &name[k + "phenylalanin".len()..];
    if !matches!(rest, "e" | "e hydrochloride") {
        return None;
    }
    let (config, head) = [("DL-", ""), ("L-", "(2S)-"), ("D-", "(2R)-"), ("", "")].iter().find_map(|(w, c)| name[..k].strip_prefix(w).map(|h| (*c, h)))?;
    let (at, locants) = label_at_end(head).filter(|x| x.0 == 0)?;
    let _ = at;
    let ring = locants.iter().all(|l| l.ends_with(['′', '\''])) && ["C6", "C₆", "H5", "H₅"].iter().any(|w| head.contains(w)) || !locants.is_empty() && locants.iter().all(|l| l.ends_with(['′', '\'']));
    let chain = !locants.is_empty() && locants.iter().all(|l| ["1", "2", "3"].contains(&l.as_str()));
    let label = head.replace(['′', '\''], "");
    let word = if ring {
        format!("{config}2-amino-3-[{label}phenyl]propanoic acid")
    } else if chain {
        format!("{config}2-amino-3-phenyl{label}propanoic acid")
    } else {
        return None;
    };
    Some(format!("{word}{}", &rest[1..]))
}

/// Acetophenones with groups on the chain: the plain 2 is the methyl carbon atom and the primed
/// numbers are the ring's (P-64.2.1.2): "2-bromo-4'-chloroacetophenone" →
/// "2-bromo-1-(4-chlorophenyl)ethan-1-one".
fn acetophenone(low: &str) -> Option<String> {
    let k = low.find("acetophenone")?;
    // (From the last space or open mark that is not closed again before it.)
    let mut depth = 0i32;
    let start = low[..k]
        .char_indices()
        .rev()
        .find(|&(_, c)| {
            match c {
                ')' | ']' | '}' => depth += 1,
                '(' | '[' | '{' => depth -= 1,
                _ => {}
            }
            depth < 0 || depth == 0 && c == ' '
        })
        .map_or(0, |(i, _)| i + 1);
    if start > 0 && !low[..start].ends_with(' ') {
        return None;
    }
    let head = &low[start..k];
    // The groups with their places.
    let mut chain: Vec<String> = Vec::new();
    let mut ring: Vec<String> = Vec::new();
    let mut p = 0;
    let primed = head.contains(['\'', '′']);
    while p < head.len() {
        let (len, _, false) = lead(&head[p..])? else { return None };
        let list = &head[p..p + len - 1];
        p += len;
        // To the next place, or the end.
        let mut depth = 0i32;
        let end = head[p..]
            .char_indices()
            .find(|&(i, c)| {
                match c {
                    '(' | '[' | '{' => depth += 1,
                    ')' | ']' | '}' => depth -= 1,
                    _ => {}
                }
                depth == 0 && c == '-' && lead(&head[p + i + 1..]).is_some_and(|l| !l.2)
            })
            .map_or(head.len(), |(i, _)| p + i);
        let group = &head[p..end];
        let items: Vec<&str> = list.split(',').collect();
        let (on_ring, on_chain): (Vec<&str>, Vec<&str>) = items.iter().copied().partition(|x| x.ends_with(['\'', '′']));
        let plain = |v: &[&str]| v.iter().map(|x| x.trim_end_matches(['\'', '′'])).collect::<Vec<_>>().join(",");
        if !on_chain.iter().all(|x| *x == "2") {
            return None;
        }
        // "2,4'-dibromo": one on each.
        let single = |g: &str| ["di", "tri"].iter().find_map(|m| g.strip_prefix(m)).unwrap_or(g).to_string();
        match (on_ring.len(), on_chain.len()) {
            (_, 0) => ring.push(format!("{}-{group}", plain(&on_ring))),
            (0, _) => chain.push(format!("{}-{group}", plain(&on_chain))),
            (1, 1) => {
                ring.push(format!("{}-{}", plain(&on_ring), single(group)));
                chain.push(format!("2-{}", single(group)));
            }
            _ => return None,
        }
        p = if end < head.len() { end + 1 } else { end };
    }
    if chain.is_empty() && !primed || chain.is_empty() && ring.is_empty() {
        return None;
    }
    // (Without a prime, only a group the methyl carbon atom usually has: "2-bromoacetophenone";
    // an alkyl group is on the ring.)
    if !primed && chain.iter().any(|g| g.ends_with("methyl") || g.ends_with("ethyl") || g.ends_with("butyl") || g.ends_with("propyl")) {
        return None;
    }
    let aryl = if ring.is_empty() { "phenyl".to_string() } else { format!("({}phenyl)", ring.join("-")) };
    let front = if chain.is_empty() { String::new() } else { format!("{}-", chain.join("-")) };
    Some(format!("{}{front}1-{aryl}ethan-1-one{}", &low[..start], &low[k + "acetophenone".len()..]))
}

/// "tris(hydroxymethyl)aminomethane" → "1,1,1-tris(hydroxymethyl)methanamine".
fn aminomethane(low: &str) -> Option<String> {
    let k = low.find(")aminomethane")?;
    let (mult, n) = [("tris(", "1,1,1"), ("bis(", "1,1")].into_iter().find(|m| low.starts_with(m.0))?;
    (level_end(low, mult.len()) == k).then(|| format!("{n}-{}methanamine{}", &low[..=k], &low[k + ")aminomethane".len()..]))
}

/// Two like groups on urea, thiourea or guanidine: one on each nitrogen, as "diphenylurea".
fn urea_places(low: &str) -> Option<String> {
    let (w, rest) = first_word(low);
    let parent = ["thiourea", "urea", "guanidine"].into_iter().find(|p| w.ends_with(p))?;
    let head = &w[..w.len() - parent.len()];
    // "di-o-tolylguanidine", "di-1-naphthylurea": the letter or number is that of the group.
    let own = |g: &&str| g.split_once('-').is_some_and(|(at, g)| ["o", "m", "p", "1", "2", "3", "4"].contains(&at) && ["tolyl", "anisyl", "phenetyl", "xylyl", "naphthyl", "pyridyl", "biphenylyl"].contains(&g));
    if head.strip_prefix("di-").filter(own).is_some() {
        return Some(format!("1,3-{w}{rest}"));
    }
    let gs = plain_groups(head).or_else(|| ["diamino", "dinitro"].contains(&head).then(|| vec![Piece { text: head.into(), count: 2, kind: Kind::Atom, made: false }]))?;
    let [g] = &gs[..] else { return None };
    let fits = g.count == 2 && if parent == "guanidine" { g.kind != Kind::Chain } else { g.kind != Kind::Atom };
    fits.then(|| format!("1,3-{w}{rest}"))
}

/// The number 6 of adenine before an alkyl group is that of its amino group: "6-benzyladenine".
fn adenine(low: &str) -> Option<String> {
    let (w, rest) = first_word(low);
    let g = w.strip_prefix("6-")?.strip_suffix("adenine")?;
    if g == "furfuryl" {
        return Some(format!("n-[(furan-2-yl)methyl]-9h-purin-6-amine{rest}"));
    }
    let gs = plain_groups(g)?;
    let [one] = &gs[..] else { return None };
    (one.kind != Kind::Atom && one.count <= 2).then(|| format!("{}-{g}-9h-purin-6-amine{rest}", vec!["n"; one.count].join(",")))
}

/// The esters of phosphono acids by their short name, "ethyl diethylphosphonoacetate": the alkyl
/// groups are on the phosphonic acid's oxygen atoms.
fn phosphono_esters(low: &str) -> Option<String> {
    let k = low.find("phosphonoacet")?;
    let start = word_start_before(&low[..k]);
    let alkyl = low[start..k].strip_prefix("di")?;
    let alkoxy = match alkyl {
        "methyl" => "methoxy",
        "ethyl" => "ethoxy",
        "propyl" => "propoxy",
        "isopropyl" => "isopropoxy",
        "butyl" => "butoxy",
        "phenyl" => "phenoxy",
        "benzyl" => "benzyloxy",
        _ => return None,
    };
    let group = if alkoxy == "benzyloxy" { "bis(benzyloxy)".to_string() } else { format!("di{alkoxy}") };
    Some(format!("{}({group}phosphoryl){}", &low[..start], &low[k + "phosphono".len()..]))
}

/// A group at the end of the chain of a carboxylic acid whose number the name leaves out, for
/// the groups that are known there and from the length on at which nobody means another place:
/// "mercaptoundecanoic acid", "aminocaprylic acid", "phenylvaleric acid". (Of bromohexanoic and
/// hydroxydecanoic acids more than one is in use.)
fn acid_end(name: &str, low: &str) -> Option<String> {
    const ACIDS: &[(&str, usize)] = &[
        ("propion", 3), ("propano", 3), ("butyr", 4), ("butano", 4), ("valer", 5), ("pentano", 5), ("capro", 6), ("hexano", 6), ("heptano", 7), ("capryl", 8), ("octano", 8), ("nonano", 9), ("decano", 10), ("undecano", 11),
        ("dodecano", 12), ("laur", 12), ("tetradecano", 14), ("hexadecano", 16), ("palmit", 16),
    ];
    const GROUPS: &[(&str, usize)] = &[("maleimido", 3), ("phenyl", 3), ("azido", 5), ("amino", 6), ("mercapto", 6), ("sulfanyl", 6), ("bromo", 11)];
    if name.len() != low.len() {
        return None;
    }
    GROUPS.iter().find_map(|(g, least)| {
        low.match_indices(g).find_map(|(k, _)| {
            let after = &low[k + g.len()..];
            let free = k == 0 || low.as_bytes()[k - 1] == b' ';
            let (stem, n) = ACIDS.iter().find(|a| after.strip_prefix(a.0).is_some_and(|t| t.starts_with("ic acid") || t.starts_with("ate")) && a.1 >= *least)?;
            let end = after[stem.len()..].strip_prefix("ic acid").or_else(|| after[stem.len()..].strip_prefix("ate"))?;
            (free && (end.is_empty() || end.starts_with(' '))).then(|| format!("{}{n}-{}", &name[..k], &name[k..]))
        })
    })
}

/// A group at the end of a chain that no number places: "6-aminohexanol" for "aminohexanol",
/// "4-hydroxybutyl acrylate" for "hydroxybutyl acrylate", "(3-phenylpropyl)…". On the chain's
/// first atom it would share the carbon atom with the other group, which nobody means.
fn chain_end(name: &str) -> Option<String> {
    const GROUPS: &[&str] = &[
        "dimethylamino", "diethylamino", "diisopropylamino", "methylamino", "ethylamino", "acetamido", "benzamido", "amino", "tert-butoxy", "benzyloxy", "phenoxy", "acetoxy", "methoxy", "ethoxy", "hydroxy",
        "chloro", "bromo", "iodo", "fluoro", "mercapto", "sulfanyl", "azido", "cyano", "phenyl",
    ];
    const STEMS: &[(&str, usize)] = &[("undec", 11), ("dodec", 12), ("prop", 3), ("but", 4), ("pent", 5), ("hex", 6), ("hept", 7), ("oct", 8), ("non", 9), ("dec", 10)];
    let low = name.to_ascii_lowercase();
    let newer = !crate::smallacids::off();
    if let Some(n) = acid_end(name, &low) {
        return Some(n);
    }
    for g in GROUPS.iter().chain(crate::readwords::AT_CHAIN_END.iter().filter(|_| newer)) {
        for (k, _) in low.match_indices(g) {
            let head = &low[..k];
            let opens = head.is_empty() || head.ends_with(['(', '[', '{', ' ']);
            if !(opens || head.ends_with("n-")) || name.len() != low.len() {
                continue;
            }
            let after = &low[k + g.len()..];
            let Some((stem, n)) = STEMS.iter().filter(|s| after.starts_with(s.0)).max_by_key(|s| s.0.len()) else { continue };
            let end = &after[stem.len()..];
            let group = end.strip_prefix("yl").is_some_and(|t| t.is_empty() || t.starts_with([')', ']', '}', ' ', '(']) || ["amino", "oxy", "sulf", "thio", "carbam", "phosph"].iter().any(|w| t.starts_with(w)));
            let oxy = end.starts_with("oxy") && end[3..].starts_with([')', ']', '}']);
            let sulfonic = newer && ["anesulfonic acid", "anesulfonate", "anesulfonamide", "anesulfonyl chloride"].contains(&end);
            let parent = sulfonic && opens || head.is_empty() && ["anol", "an-1-ol", "ylamine", "anamine", "an-1-amine", "anethiol", "ane-1-thiol"].contains(&end);
            // (Hydroxypropyl groups are as often the 2-hydroxy ones: `unclear`.)
            if !(group || oxy || parent) || *g == "hydroxy" && (*n == 3 || parent) {
                continue;
            }
            let made = format!("{n}-{}", crate::readwords::after_number(&name[k..k + g.len()]));
            let stop = k + g.len() + stem.len();
            if group && !opens {
                return Some(format!("{}({made}{}yl){}", &name[..k], &name[k + g.len()..stop], &name[stop + 2..]));
            }
            return Some(format!("{}{made}{}", &name[..k], &name[k + g.len()..]));
        }
    }
    None
}

/// The reagents for surfaces and the like, whose group is written before the silane without
/// marks: "3-aminopropyltriethoxysilane" → "(3-aminopropyl)triethoxysilane".
fn silane_group(low: &str) -> Option<String> {
    let (w, rest) = first_word(low);
    let tail = ["trimethoxysilane", "triethoxysilane", "trichlorosilane", "trimethylsilane", "triethylsilane", "dimethoxymethylsilane", "diethoxymethylsilane", "dimethylchlorosilane", "dimethylethoxysilane"].into_iter().find(|t| w.ends_with(t))?;
    let head = &w[..w.len() - tail.len()];
    if head.is_empty() || head.contains(['(', '[', '{']) {
        return None;
    }
    let (from, places) = lead(head).filter(|l| !l.2).map_or((0, 0), |l| (l.0, l.1));
    // "4-chlorophenyl", "3-aminopropyl", "glycidoxypropyl".
    if ring_unit(head, from, places) == Some(head.len()) && places > 0 {
        return Some(format!("({head}){tail}{rest}"));
    }
    let stem = ["propyl", "ethyl", "butyl", "hexyl", "octyl", "undecyl", "decyl"].into_iter().find(|t| head.ends_with(t))?;
    let g = &head[from..head.len() - stem.len()];
    if g == "glycidoxy" {
        return Some(format!("(3-((oxiran-2-yl)methoxy)propyl){tail}{rest}"));
    }
    let known = ["amino", "mercapto", "chloro", "bromo", "iodo", "azido", "cyano", "hydroxy", "acetoxy", "methacryloyloxy", "methacryloxy", "acryloyloxy", "isocyanato"].contains(&g);
    let g = if g == "methacryloxy" { "methacryloyloxy" } else { g };
    let place = if places == 1 { low[..from].to_string() } else { format!("{}-", [("propyl", 3), ("ethyl", 2), ("butyl", 4), ("hexyl", 6), ("octyl", 8), ("undecyl", 11), ("decyl", 10)].iter().find(|x| x.0 == stem)?.1) };
    let g = if g.ends_with("oxy") && g != "hydroxy" { format!("({g})") } else { g.to_string() };
    (known && places <= 1).then(|| format!("({place}{g}{stem}){tail}{rest}"))
}

/// A group after its letter N, "N'-benzylidene-4-…" or "N'-(1-phenylethylidene)benzene…": the
/// group as it is written and what follows it.
fn lettered_group(t: &str) -> Option<(&str, &str)> {
    if t.starts_with(['(', '[', '{']) {
        let shut = level_end(t, 1);
        return (shut < t.len()).then(|| (&t[..=shut], t[shut + 1..].trim_start_matches('-')));
    }
    let stop = t.find('-').unwrap_or(t.len());
    if let Some(k) = t[..stop].find("ylidene") {
        return Some((&t[..k + 7], t[k + 7..].trim_start_matches('-')));
    }
    let (len, count, _) = word(t)?;
    (count == 1).then(|| (&t[..len], t[len..].trim_start_matches('-')))
}

/// Class names of hydrazides, peroxy esters and iminium ions, by another name of the same
/// compound: "N'-benzylidene-4-methylbenzenesulfonohydrazide" →
/// "1-(4-methylbenzenesulfonyl)-2-(benzylidene)hydrazine", "tert-butyl benzoperoxoate" →
/// "benzoyl tert-butyl peroxide", "N,N-dimethylmethaniminium iodide" →
/// "dimethyl(methylidene)azanium iodide".
fn other_classes(name: &str) -> Option<String> {
    let low = name.to_ascii_lowercase();
    if low.len() != name.len() {
        return None;
    }
    if let Some(h) = low.strip_suffix("sulfonohydrazide") {
        let stem = &name[..h.len()];
        // "(E)-" before all of it is the double bond's.
        let (desc, stem) = ["(E)-", "(Z)-", "(e)-", "(z)-"].iter().find_map(|d| stem.strip_prefix(*d).map(|t| (*d, t))).unwrap_or(("", stem));
        let small = stem.to_ascii_lowercase();
        let (k, len) = small.find("n'-").map(|k| (k, 3)).or_else(|| small.find("n-").map(|k| (k, 2)))?;
        if k > 0 && !small[..k].ends_with('-') || small[..k].contains("n-") {
            return None;
        }
        let (group, rest) = lettered_group(&stem[k + len..])?;
        // (On the nitrogen atom next to sulfur there is no room for a double bond.)
        if len == 2 && !group.trim_end_matches([')', ']', '}']).ends_with("ylidene") || rest.to_ascii_lowercase().contains("n-") {
            return None;
        }
        let marked = if group.starts_with(['(', '[', '{']) { group.to_string() } else { format!("({group})") };
        return Some(format!("{desc}1-({}{rest}sulfonyl)-2-{marked}hydrazine", &stem[..k]));
    }
    // "N'-phenylhydrazinecarbohydrazide", "N'-benzylidene-2-phenyldiazene-1-carbothiohydrazide".
    let acyl = [("carbohydrazide", "carbonyl"), ("carbothiohydrazide", "carbothioyl")].iter().find_map(|e| low.strip_suffix(e.0).map(|h| (h.strip_suffix("-1-").unwrap_or(h), e.1)));
    if let Some((h, acyl)) = acyl.filter(|h| (h.0.ends_with("hydrazine") || h.0.ends_with("diazene")) && h.0.starts_with("n'")) {
        let stem = &name[..h.len()];
        let list = &low[..low.find('-')?];
        let after = stem.get(list.len() + 1..)?;
        let (group, rest) = match list {
            "n'" => lettered_group(after).map(|(g, r)| (g.to_string(), r.to_string()))?,
            // "N',2-diphenylhydrazine…": one on each.
            "n',2" => {
                let t = after.strip_prefix("di")?;
                let (g, r) = lettered_group(t)?;
                (g.to_string(), format!("2-{g}{r}"))
            }
            _ => return None,
        };
        let group = if group.starts_with('(') && crate::readwords::level_end(&group, 1) + 1 == group.len() { &group[1..group.len() - 1] } else { &group[..] };
        // (On the double bond of diazene the group is "(phenyldiazenyl)carbonothioyl".)
        if let Some(r) = rest.strip_suffix("diazene") {
            let on = r.strip_prefix("2-").unwrap_or(r);
            return Some(format!("1-({group})-2-[({on}diazenyl){}]hydrazine", if acyl == "carbonyl" { acyl } else { "carbonothioyl" }));
        }
        return Some(format!("1-({group})-2-({rest}-1-{acyl})hydrazine"));
    }
    // The amides of hydrazine- and diazenedicarboxylic acid with like groups on both.
    let ends: [(&str, &str); 5] = [("hydrazine-1,2-dicarboxamide", "hydrazine"), ("hydrazinedicarboxamide", "hydrazine"), ("diazene-1,2-dicarboxamide", "diazene"), ("diazenedicarboxamide", "diazene"), ("azodicarboxamide", "diazene")];
    if let Some((h, parent)) = ends.iter().find_map(|e| low.strip_suffix(e.0).map(|h| (h, e.1))) {
        let (list, groups) = h.split_once('-')?;
        let two = ["n1,n2", "n,n'"].contains(&list);
        if !two && !["n1,n1,n2,n2", "n,n,n',n'"].contains(&list) {
            return None;
        }
        let g = [("di", "tetra"), ("bis", "tetrakis")].into_iter().find_map(|(a, b)| groups.strip_prefix(if two { a } else { b }).filter(|g| !g.is_empty() && (a == "di" || g.starts_with('('))))?;
        let on_n = if two { g.to_string() } else if g.starts_with('(') { format!("bis{g}") } else { format!("di{g}") };
        return Some(if parent == "diazene" { format!("bis({on_n}carbamoyl)diazene") } else { format!("1,2-bis({on_n}carbamoyl)hydrazine") });
    }
    if let Some(h) = low.strip_suffix("benzoperoxoic acid") {
        return Some(format!("{}benzene-1-carboperoxoic acid", &name[..h.len()]));
    }
    // Peroxy esters.
    // (Those with several groups are read by `moreesters`, or as those of a multiplied acid,
    // "dimethyl 3,3′-oxydipropaneperoxoate", and a salt is no ester.)
    let many = |g: &str, acid: &str| ["di", "tri", "tetra", "bis(", "tris("].iter().any(|m| g.starts_with(m)) && acid.contains(['\'', '′']) && !crate::smallacids::off();
    if let Some((group, acid)) = low.rsplit_once(' ').filter(|x| !x.0.contains(' ') && x.1.contains("per") && !many(x.0, x.1) && !crate::salts::is_cation(x.0) && !["di", "tri", "tetra"].iter().any(|k| x.1.contains(&format!("{k}carboperoxoate")))) {
        let ends = [
            ("benzoperoxoate", "benzoyl"),
            ("benzene-1-carboperoxoate", "benzoyl"),
            ("benzenecarboperoxoate", "benzoyl"),
            ("carboperoxoate", "carbonyl"),
            ("ethaneperoxoate", "acetyl"),
            ("eperoxoate", "oyl"),
            ("peroxybenzoate", "benzoyl"),
            ("perbenzoate", "benzoyl"),
            ("peroxyacetate", "acetyl"),
            ("peracetate", "acetyl"),
            ("peroxypivalate", "pivaloyl"),
            ("perpivalate", "pivaloyl"),
        ];
        // (The bare acid alone for "ethane…", not "methane…".)
        let (h, acyl) = ends.iter().find_map(|e| acid.strip_suffix(e.0).filter(|h| e.0 != "ethaneperoxoate" || !h.ends_with('m')).map(|h| (h, e.1)))?;
        let from = group.len() + 1;
        return Some(format!("{}{acyl} {} peroxide", &name[from..from + h.len()], &name[..group.len()]));
    }
    // Iminium ions, by the ammonium ion they are.
    let (w, rest) = first_word(&low);
    if w.ends_with("iminium") {
        const PARENTS: &[(&str, &str)] = &[
            ("phenylmethan-1-iminium", "benzylidene"),
            ("phenylmethaniminium", "benzylidene"),
            ("diphenylmethaniminium", "diphenylmethylidene"),
            ("methan-1-iminium", "methylidene"),
            ("methaniminium", "methylidene"),
            ("methyleneiminium", "methylidene"),
            ("ethan-1-iminium", "ethylidene"),
            ("ethaniminium", "ethylidene"),
            ("propan-1-iminium", "propylidene"),
            ("propan-2-iminium", "propan-2-ylidene"),
            ("butan-1-iminium", "butylidene"),
            ("butan-2-iminium", "butan-2-ylidene"),
            ("prop-2-en-1-iminium", "prop-2-en-1-ylidene"),
            ("cyclopentaniminium", "cyclopentylidene"),
            ("cyclohexaniminium", "cyclohexylidene"),
        ];
        let (parent, group) = PARENTS.iter().filter(|p| w.ends_with(p.0)).max_by_key(|p| p.0.len())?;
        let head = w[..w.len() - parent.len()].trim_end_matches('-');
        let on_n = match head {
            "" => String::new(),
            _ => {
                let mut out = String::new();
                for part in head.split("-n-") {
                    let t = part.strip_prefix("n,n-").or_else(|| part.strip_prefix("n-")).unwrap_or(part);
                    let gs = groups(t)?;
                    for g in &gs {
                        out.push_str(&if g.count > 1 { g.text.clone() } else { format!("({})", g.text) });
                    }
                }
                out
            }
        };
        return Some(format!("{on_n}({group})azanium{rest}"));
    }
    None
}

/// Aluminium alkyls, their halides and hydrides: "triethylaluminium", "diisobutylaluminium
/// hydride", "ethylaluminum dichloride", "trimethylalumane". Read as the borane with the same
/// groups, with aluminium in the place of boron.
pub(crate) fn alumane(name: &str) -> Option<crate::doc::Doc> {
    let low = name.trim().to_ascii_lowercase();
    let (w, class) = low.split_once(' ').map_or((low.as_str(), ""), |x| x);
    let head = ["aluminium", "aluminum", "alumane"].iter().find_map(|t| w.strip_suffix(t)).filter(|h| !h.is_empty())?;
    let gs = groups(head).or_else(|| plain_groups(head))?;
    let count: usize = gs.iter().map(|g| g.count).sum();
    let (more, n) = match class {
        "" => (String::new(), 0),
        "hydride" => (String::new(), 1),
        "dihydride" => (String::new(), 2),
        _ => ["chlor", "brom", "iod", "fluor"].iter().find_map(|x| {
            let t = class.strip_suffix("ide")?;
            if t == *x { Some((format!("{x}o"), 1)) } else if t.strip_prefix("di") == Some(x) { Some((format!("di{x}o"), 2)) } else { None }
        })?,
    };
    if count + n != 3 {
        return None;
    }
    let mut borane = more;
    for g in &gs {
        borane.push_str(&if g.count > 1 { g.text.clone() } else { format!("({})", g.text) });
    }
    let mut d = crate::names::name_to_structure(&format!("{borane}borane"))?;
    let on: Vec<usize> = (0..d.atoms.len()).filter(|&a| d.atoms[a].el == 5).collect();
    let [b] = on[..] else { return None };
    d.atoms[b].el = 13;
    // (A metal has no hydrogen atoms but those that are stated.)
    if class.ends_with("hydride") {
        d.atoms[b].hydrogens = u8::try_from(n).ok();
    }
    Some(d)
}

/// Whole names, and words with one meaning only.
fn fixed(low: &str) -> Option<String> {
    const NAMES: &[(&str, &str)] = &[
        ("butanedione", "butane-2,3-dione"),
        ("trimethylsilyldiazomethane", "(diazomethyl)tri(methyl)silane"),
        ("chloropropanone", "1-chloropropan-2-one"),
        ("bromopropanone", "1-bromopropan-2-one"),
        ("methylpropane", "2-methylpropane"),
        ("methylbutane", "2-methylbutane"),
        ("methylpropene", "2-methylprop-1-ene"),
        ("methylpropenal", "2-methylprop-2-enal"),
        ("dimethylpropane", "2,2-dimethylpropane"),
        ("dimethoxyethane", "1,2-dimethoxyethane"),
        ("hexafluoro-2-propanol", "1,1,1,3,3,3-hexafluoropropan-2-ol"),
        ("diazoaminobenzene", "1,3-diphenyltriaz-1-ene"),
        ("diphenylphosphoryl azide", "diphenyl phosphorazidate"),
        ("sodium diethyl malonate", "sodium 1,3-diethoxy-1,3-dioxopropan-2-ide"),
        ("sodium dimethyl malonate", "sodium 1,3-dimethoxy-1,3-dioxopropan-2-ide"),
        ("2,3-dihydropyran", "3,4-dihydro-2h-pyran"),
        ("thiofuran", "thiophene"),
        ("tetrahydrothiofuran", "tetrahydrothiophene"),
        // The solvents and reagents these short names stand for.
        ("dichloroethane", "1,2-dichloroethane"),
        ("dibromoethane", "1,2-dibromoethane"),
        ("diiodoethane", "1,2-diiodoethane"),
        ("tetrachloroethane", "1,1,2,2-tetrachloroethane"),
        ("tetrabromoethane", "1,1,2,2-tetrabromoethane"),
        ("trichloroethane", "1,1,1-trichloroethane"),
        ("trichloropropane", "1,2,3-trichloropropane"),
        ("dimethoxypropane", "2,2-dimethoxypropane"),
        ("diethoxypropane", "2,2-diethoxypropane"),
        ("tetraphenylethane", "1,1,2,2-tetraphenylethane"),
        ("diphenylbutadiene", "1,4-diphenylbuta-1,3-diene"),
        ("diphenylbutadiyne", "1,4-diphenylbuta-1,3-diyne"),
        ("butadiyne", "buta-1,3-diyne"),
        ("tetraphenylbutadiene", "1,1,4,4-tetraphenylbuta-1,3-diene"),
        ("diphenylhexatriene", "1,6-diphenylhexa-1,3,5-triene"),
        ("diphenyloctatetraene", "1,8-diphenylocta-1,3,5,7-tetraene"),
        ("butanetriol", "butane-1,2,4-triol"),
        ("hexanetriol", "hexane-1,2,6-triol"),
        ("butynediol", "but-2-yne-1,4-diol"),
        ("butenediol", "but-2-ene-1,4-diol"),
        // The fluorinated refrigerants and alcohols.
        ("difluoroethane", "1,1-difluoroethane"),
        ("trifluoroethane", "1,1,1-trifluoroethane"),
        ("tetrafluoroethane", "1,1,1,2-tetrafluoroethane"),
        ("heptafluoropropane", "1,1,1,2,3,3,3-heptafluoropropane"),
        ("chlorodifluoroethane", "1-chloro-1,1-difluoroethane"),
        ("dichlorofluoroethane", "1,1-dichloro-1-fluoroethane"),
        ("dichlorotrifluoroethane", "2,2-dichloro-1,1,1-trifluoroethane"),
        ("chlorotetrafluoroethane", "2-chloro-1,1,1,2-tetrafluoroethane"),
        ("dichlorotetrafluoroethane", "1,2-dichloro-1,1,2,2-tetrafluoroethane"),
        ("trichlorotrifluoroethane", "1,1,2-trichloro-1,2,2-trifluoroethane"),
        ("tetrafluoropropanol", "2,2,3,3-tetrafluoropropan-1-ol"),
        ("pentafluoropropanol", "2,2,3,3,3-pentafluoropropan-1-ol"),
        ("difluoroethanol", "2,2-difluoroethan-1-ol"),
        ("difluoroethylamine", "2,2-difluoroethan-1-amine"),
        ("dichloroethanol", "2,2-dichloroethan-1-ol"),
        ("dibromoethanol", "2,2-dibromoethan-1-ol"),
        // Acids and a thiol known by one place each.
        ("diaminopropionic acid", "2,3-diaminopropanoic acid"),
        ("diaminopropanoic acid", "2,3-diaminopropanoic acid"),
        ("diaminobutyric acid", "2,4-diaminobutanoic acid"),
        ("diaminobutanoic acid", "2,4-diaminobutanoic acid"),
        ("diaminopimelic acid", "2,6-diaminoheptanedioic acid"),
        ("diaminosuccinic acid", "2,3-diaminobutanedioic acid"),
        ("dimercaptosuccinic acid", "2,3-bis(sulfanyl)butanedioic acid"),
        ("dihydroxysuccinic acid", "2,3-dihydroxybutanedioic acid"),
        ("dibromosuccinic acid", "2,3-dibromobutanedioic acid"),
        ("dimercaptopropanol", "2,3-bis(sulfanyl)propan-1-ol"),
        ("aminoadipic acid", "2-aminohexanedioic acid"),
        ("hydroxymethylglutaric acid", "3-hydroxy-3-methylpentanedioic acid"),
        ("acetonedicarboxylic acid", "3-oxopentanedioic acid"),
        ("butanediol dimethanesulfonate", "butane-1,4-diyl dimethanesulfonate"),
        ("dichloroethyl ether", "1-chloro-2-(2-chloroethoxy)ethane"),
        ("dichlorodiethyl ether", "1-chloro-2-(2-chloroethoxy)ethane"),
        ("sodium diacetate", "sodium acetate—acetic acid (1/1)"),
        ("phenylpropionic acid", "3-phenylpropanoic acid"),
        ("phenylpropanoic acid", "3-phenylpropanoic acid"),
        ("phenylbutyric acid", "4-phenylbutanoic acid"),
        ("phenylbutanoic acid", "4-phenylbutanoic acid"),
        ("aminohexanoic acid", "6-aminohexanoic acid"),
        ("aminocaproic acid", "6-aminohexanoic acid"),
        ("trimethylsilyl azide", "azidotri(methyl)silane"),
    ];
    let t = low.trim();
    if let Some(n) = NAMES.iter().find(|n| n.0 == t) {
        return Some(n.1.to_string());
    }
    // "N,N′-dimethylformamide", written for the N,N compound: there is one nitrogen atom only.
    const GROUPS: &[&str] = &["dimethyl", "diethyl", "dipropyl", "diisopropyl", "dibutyl", "diallyl", "dibenzyl", "diphenyl"];
    const PARENTS: &[&str] = &[
        "formamide", "acetamide", "propionamide", "propanamide", "benzamide", "trifluoroacetamide", "aniline", "benzylamine", "ethanolamine", "acrylamide",
        "pyridin-4-amine", "-4-aminopyridine", "-p-toluidine", "-m-toluamide", "-2-chloroacetamide", "methacrylamide",
    ];
    let one = t.strip_prefix("n,n'-").or_else(|| t.strip_prefix("n,n′-")).filter(|r| GROUPS.iter().any(|g| r.strip_prefix(g).is_some_and(|p| PARENTS.contains(&p))));
    if let Some(r) = one {
        return Some(format!("N,N-{r}"));
    }
    // Acids with a group that is always next to the carboxy group, and their esters and salts.
    for (old, new) in [
        ("cyanoacryl", "2-cyanoacryl"),
        ("trifluoromethylacryl", "2-(trifluoromethyl)acryl"),
        ("ketoglutar", "2-oxoglutar"),
        ("oxoglutar", "2-oxoglutar"),
    ] {
        let Some(k) = t.find(old).filter(|&k| k == 0 || t.as_bytes()[k - 1] == b' ') else { continue };
        let end = &t[k + old.len()..];
        if ["ic acid", "ate"].iter().any(|e| end.strip_prefix(e).is_some_and(|r| r.is_empty() || r.starts_with(' '))) {
            return Some(format!("{}{new}{end}", &t[..k]));
        }
    }
    // The diols of polymers, "hexanediol diacrylate": at the two ends of the chain.
    if let Some((chain, ester)) = t.split_once("anediol di") {
        const CHAINS: &[(&str, usize)] = &[("but", 4), ("pent", 5), ("hex", 6), ("hept", 7), ("oct", 8), ("non", 9), ("dec", 10), ("dodec", 12)];
        if let Some((_, n)) = CHAINS.iter().find(|c| c.0 == chain) {
            match ester {
                "acrylate" | "methacrylate" => return Some(format!("{chain}ane-1,{n}-diyl di{ester}")),
                "glycidyl ether" => return Some(format!("1,{n}-bis((oxiran-2-yl)methoxy){chain}ane")),
                "vinyl ether" => return Some(format!("1,{n}-bis(ethenyloxy){chain}ane")),
                _ => {}
            }
        }
    }
    // The one place that keeps the class the name states: "propenal", "propanone".
    const ENDS: &[(&str, &str)] = &[("propenal", "prop-2-enal"), ("butenal", "but-2-enal"), ("propenol", "prop-2-en-1-ol"), ("propynol", "prop-2-yn-1-ol"), ("propanone", "propan-2-one"), ("propenone", "prop-2-en-1-one")];
    let (w, rest) = first_word(low);
    if let Some((old, new)) = ENDS.iter().find(|e| w.ends_with(e.0)) {
        let head = &w[..w.len() - old.len()];
        if head.is_empty() || head.ends_with(|c: char| c.is_ascii_alphabetic() || c == ')' || c == ']') && !head.ends_with("cyclo") && !head.ends_with("iso") {
            return Some(format!("{head}{new}{rest}"));
        }
    }
    // The cyano group of these amides is on their one carbon atom, and "thiophosphoryl" is the
    // group P(=S) with what stands before it.
    for (old, new) in [("cyanothioformamide", "carbonocyanidothioic amide"), ("cyanoformamide", "carbonocyanidic amide")] {
        if let Some(k) = low.find(old) {
            // ("1-cyanoformamide": there is no other place.)
            let head = low[..k].strip_suffix("1-").filter(|h| h.is_empty() || h.ends_with(['-', '(', '[', ' '])).unwrap_or(&low[..k]);
            return Some(format!("{}{new}{}", head.trim_end_matches('-').to_string() + if head.ends_with('-') { "-" } else { "" }, &low[k + old.len()..]));
        }
    }
    if let Some(k) = low.find("ylthiophosphoryl").or_else(|| low.find("oxythiophosphoryl")) {
        let at = k + low[k..].find("thiophosphoryl")?;
        return Some(format!("{}phosphorothioyl{}", &low[..at], &low[at + "thiophosphoryl".len()..]));
    }
    // "N6-phenylethyladenosine": the phenethyl group.
    for mark in ["n-phenylethyl", "n6-phenylethyl"] {
        if let Some(k) = low.find(mark).filter(|&k| k == 0 || !low.as_bytes()[k - 1].is_ascii_alphanumeric()) {
            let at = k + mark.len() - "phenylethyl".len();
            if !low[at + "phenylethyl".len()..].starts_with(['i', 'e']) {
                return Some(format!("{}(2-phenylethyl){}", &low[..at], &low[at + "phenylethyl".len()..]));
            }
        }
    }
    // Three halogens on an ethyl group, and the ethylhexyl group of plasticisers.
    for (old, places) in [("trifluoroethan", "2,2,2-"), ("trifluoroethyl", "2,2,2-"), ("trichloroethan", "2,2,2-"), ("trichloroethyl", "2,2,2-"), ("tribromoethan", "2,2,2-"), ("ethylhexyl", "2-"), ("difluoroethyl ", "2,2-")] {
        let Some(k) = low.find(old) else { continue };
        let free = k == 0 || matches!(low.as_bytes()[k - 1], b' ' | b'(' | b'[' | b'{');
        let suffix = &low[k + old.len()..];
        if free && !suffix.starts_with("ene") && !suffix.starts_with("e") {
            return Some(format!("{}{places}{}", &low[..k], &low[k..]));
        }
    }
    None
}

/// "phenylethylammonium iodide" → "(2-phenylethyl)ammonium iodide".
fn phenylethyl(low: &str) -> Option<String> {
    ["ammonium", "azanium"].iter().find_map(|w| low.strip_prefix("phenylethyl").filter(|t| t.starts_with(w)).map(|t| format!("(2-phenylethyl){t}")))
}

/// The thio parents of benzene and uracil, whose "thio" is no part of the group before it:
/// "propylthiouracil".
fn thio_uracil(low: &str) -> Option<String> {
    let (w, rest) = first_word(low);
    let head = w.strip_suffix("thiouracil")?;
    let group = head.strip_prefix("6-").unwrap_or(head);
    let gs = plain_groups(group)?;
    let [one] = &gs[..] else { return None };
    (one.count == 1 && one.kind != Kind::Atom).then(|| format!("6-{group}-2-sulfanylidene-2,3-dihydropyrimidin-4(1h)-one{rest}"))
}

/// Two like rings in marks of their own with the hydrogen they need: "3,3'-bi(1H-indole)" →
/// "1H,1'H-3,3'-biindole", "2,2'-bi(4,5-dihydrooxazole)" → "4,4',5,5'-tetrahydro-2,2'-bioxazole"
/// (P-28.2.3).
fn ring_pairs(name: &str) -> Option<String> {
    let low = name.to_ascii_lowercase();
    let k = low.find("-bi(").or_else(|| low.find("-bi["))?;
    let joint = low[..k].rfind(|c: char| !(c.is_ascii_digit() || matches!(c, ',' | '\'' | '′' | 'a' | 'b'))).map_or(0, |i| i + low[i..].chars().next().map_or(1, char::len_utf8));
    let (one, two) = low[joint..k].split_once(',')?;
    if one.is_empty() || !two.ends_with(['\'', '′']) {
        return None;
    }
    let prime = if two.ends_with('′') { "′" } else { "'" };
    let open = k + "-bi(".len();
    let shut = level_end(&low, open);
    if shut >= low.len() {
        return None;
    }
    let inner = &name[open..shut];
    let inner_low = &low[open..shut];
    let marks = |ring: &str| if ring.chars().all(|c| c.is_ascii_lowercase()) && !ring.starts_with("cyclo") { ring.to_string() } else { format!("({ring})") };
    let (front, joint, rest) = (&name[..joint], &name[joint..k], &name[shut + 1..]);
    // (The hydrogen stands before the marks round the assembly: "1H,1'H-[3,3'-biindole]-…".)
    let (front, mark) = match front.strip_suffix(['[', '(']).filter(|_| rest.starts_with([']', ')'])) {
        Some(f) => (f, &front[f.len()..]),
        None => (front, ""),
    };
    let joint = format!("{mark}{joint}");
    // ("4,5-dihydro[1,1'-bi(1H-pyrrol)]-…")
    let front = if front.is_empty() || front.ends_with(['-', '(', '[', '{', ' ']) { front.to_string() } else { format!("{front}-") };
    let end = inner.find('-')?;
    let places: Vec<&str> = inner[..end].split(',').collect();
    // The indicated hydrogen.
    if let [h] = places[..] {
        if let Some(n) = h.strip_suffix(['H', 'h']).filter(|n| n.starts_with(|c: char| c.is_ascii_digit())) {
            return Some(format!("{front}{n}H,{n}{prime}H-{joint}-bi{}{rest}", marks(&inner[end + 1..])));
        }
    }
    // Hydro prefixes, twice as many.
    let tail = &inner_low[end + 1..];
    let (word, twice) = [("dihydro", "tetrahydro"), ("tetrahydro", "octahydro"), ("hexahydro", "dodecahydro")].into_iter().find(|w| tail.strip_prefix(w.0).is_some_and(|r| !r.starts_with("xy")))?;
    let n = [("dihydro", 2), ("tetrahydro", 4), ("hexahydro", 6)].iter().find(|w| w.0 == word)?.1;
    if places.len() != n || !places.iter().all(|p| p.starts_with(|c: char| c.is_ascii_digit())) {
        return None;
    }
    let all: Vec<String> = places.iter().map(|p| format!("{p},{p}{prime}")).collect();
    let ring = inner[end + 1 + word.len()..].trim_start_matches('-');
    // ("4,5-dihydro-1H-imidazole": the hydrogen too.)
    if let Some((h, ring)) = ring.split_once("H-").filter(|(h, _)| h.chars().all(|c| c.is_ascii_digit())) {
        return Some(format!("{front}{}-{twice}-{h}H,{h}{prime}H-{joint}-bi{}{rest}", all.join(","), marks(ring)));
    }
    Some(format!("{front}{}-{twice}-{joint}-bi{}{rest}", all.join(","), marks(ring)))
}

/// Before the name of an amino acid: the places its usual name leaves out (`phenyl_letters`,
/// `amino_acid_groups`).
pub(crate) fn amino_acid(name: &str) -> Option<String> {
    if !["alanin", "tyrosin", "lysin", "arginin", "glycin", "tryptophan"].iter().any(|w| name.contains(w)) {
        return None;
    }
    phenyl_letters(name).or_else(|| amino_acid_groups(name)).or_else(|| nitro_arginine(name))
}

/// A name that leaves out a place and has no usual meaning: "fluorophenylalanine" may be any of
/// three compounds, "methylbenzotriazole" is sold as a mixture of two.
pub(crate) fn unclear(name: &str) -> bool {
    let low = name.trim().to_ascii_lowercase();
    if ["methylbenzotriazole", "chlorobenzotriazole", "tolyltriazole", "dichloroethene", "dichloroethylene", "dibromoethene", "dibromoethylene"].contains(&low.as_str()) {
        return true;
    }
    // "hydroxypropyl", which is the 2-hydroxy group as often as the 3-hydroxy one, and the acids
    // that have the group on one place or another.
    let word_at = |w: &str| low.match_indices(w).any(|(k, _)| k == 0 || matches!(low.as_bytes()[k - 1], b' ' | b'(' | b'[' | b'{'));
    if word_at("hydroxypropyl") && !low.contains("cellulose") {
        return true;
    }
    const GROUPS: &[&str] = &["amino", "hydroxy", "chloro", "bromo", "iodo", "mercapto"];
    if GROUPS.iter().any(|g| low.strip_prefix(g).is_some_and(|t| ["propionic acid", "propanoic acid", "butyric acid", "butanoic acid", "valeric acid", "pentanoic acid", "hexanol", "butanol", "propanol"].contains(&t) && !(t.ends_with('l') && *g != "hydroxy"))) {
        return true;
    }
    const ATOMS: &[&str] = &["fluoro", "chloro", "bromo", "iodo", "nitro", "hydroxy", "methoxy", "azido", "cyano", "amino", "trifluoromethyl"];
    const ACIDS: &[&str] = &["phenylalanine", "phenylglycine", "tryptophan", "tyrosine", "leucine", "isoleucine", "valine", "histidine", "lysine", "glutamic acid", "aspartic acid"];
    let bare = |t: &str| ATOMS.iter().any(|a| t.strip_prefix("di").unwrap_or(t) == *a || t == *a);
    ACIDS.iter().any(|acid| {
        low.strip_suffix(acid).is_some_and(|h| {
            let h = ["-l-", "-d-", "-dl-"].iter().find_map(|m| h.strip_suffix(m)).unwrap_or(h);
            let h = ["l-", "d-", "dl-"].iter().find_map(|m| h.strip_prefix(m)).unwrap_or(h);
            bare(h) && !amino_acid(&low).is_some_and(|n| n != low)
        })
    })
}

/// A carbamate with a hyphen for its space: "methyl-N-phenylcarbamate". (With a small "n" the
/// letter would say that a chain is unbranched.)
fn carbamate_with_hyphen(name: &str) -> Option<String> {
    if name.contains(' ') || !name.ends_with("carbamate") {
        return None;
    }
    let k = ["-N-", "-N,N-"].iter().filter_map(|w| name.find(w)).min()?;
    let head = &name[..k];
    // ("N-ethyl-N-methylcarbamate": both groups are on the nitrogen atom.)
    if head.starts_with("N-") {
        return None;
    }
    let depth = head.matches(['(', '[', '{']).count() == head.matches([')', ']', '}']).count();
    (depth && (head.ends_with("yl") || head.ends_with(')'))).then(|| format!("{head} {}", &name[k + 1..]))
}

/// An ester written as one word: "ethylacetate", "methylbenzoate". By the letters these are the
/// ions of butanoic and of a methylbenzoic acid, which nobody means who names no other ion with
/// them. (Not "phenylacetate" or "methylmalonate", which are the ions' names.)
pub(crate) fn one_word_ester(low: &str) -> Option<String> {
    const GROUPS: &[&str] = &[
        "methyl", "ethyl", "propyl", "n-propyl", "isopropyl", "butyl", "n-butyl", "isobutyl", "sec-butyl", "tert-butyl", "t-butyl", "pentyl", "amyl",
        "isoamyl", "hexyl", "octyl", "vinyl", "allyl", "benzyl",
    ];
    const ACIDS: &[&str] = &[
        "formate", "acetate", "propionate", "propanoate", "butyrate", "butanoate", "benzoate", "acrylate", "methacrylate", "mesylate", "methanesulfonate",
        "chloroformate", "chloroacetate", "bromoacetate", "trifluoroacetate", "cyanoacetate", "acetoacetate", "salicylate", "lactate", "cinnamate",
        "nicotinate", "laurate", "palmitate", "stearate", "oleate",
    ];
    const DIACIDS: &[&str] = &[
        "malonate", "oxalate", "succinate", "glutarate", "adipate", "maleate", "fumarate", "phthalate", "terephthalate", "isophthalate", "sebacate", "carbonate",
        "sulfate",
    ];
    // The esters of phosphorus acids with a group of their own, of phosphonoacetic acid and of
    // acids with three or four acid groups: "diethylvinylphosphonate", "triethylphosphonoacetate",
    // "tetraethylorthosilicate". Every ester group is counted, so none is left for the acid.
    const PHOSPHONATES: &[&str] = &[
        "methylphosphonate", "ethylphosphonate", "vinylphosphonate", "allylphosphonate", "benzylphosphonate", "phenylphosphonate", "cyanomethylphosphonate",
        "cyanophosphonate", "acetylphosphonate", "hydroxymethylphosphonate", "chlorophosphate", "phosphorochloridate", "chlorophosphite", "fluorophosphate",
        "phosphorofluoridate", "phosphoramidate",
    ];
    const THREE: &[&str] = &["phosphonoacetate", "phosphonopropionate", "phosphonoformate", "citrate", "orthoformate", "orthoacetate", "orthobenzoate", "borate", "arsenate", "arsenite"];
    const FOUR: &[&str] = &["orthosilicate", "orthocarbonate", "orthotitanate", "titanate", "methylenediphosphonate", "methylenebisphosphonate"];
    for (many, acids) in [("di", PHOSPHONATES), ("tri", THREE), ("tetra", FOUR)] {
        let Some(t) = low.strip_prefix(many).map(|t| t.strip_prefix('-').unwrap_or(t)) else { continue };
        let found = GROUPS.iter().chain(&["phenyl"]).find_map(|g| {
            // ("diphenylmethylphosphonate" may be the acid of diphenylmethane.)
            t.strip_prefix(g).filter(|a| acids.contains(a) && !(*g == "phenyl" && (a.starts_with("methyl") || a.starts_with("phosphorami"))))
        });
        if let Some(a) = found {
            let acid = if a == "citrate" { "2-hydroxypropane-1,2,3-tricarboxylate" } else { a };
            return Some(format!("{} {acid}", &low[..low.len() - a.len()]));
        }
    }
    // ("dimethylphthalate": both ester groups.)
    if let Some(t) = low.strip_prefix("di").map(|t| t.strip_prefix('-').unwrap_or(t)) {
        return GROUPS.iter().find_map(|g| t.strip_prefix(g).filter(|a| DIACIDS.contains(a)).map(|a| format!("{} {a}", &low[..low.len() - a.len()])));
    }
    GROUPS.iter().find_map(|g| low.strip_prefix(g).filter(|a| ACIDS.contains(a)).map(|a| format!("{g} {a}")))
}

/// Two words of a class name written as one: "sodium dodecylsulfate" (sulfuric acid has no group on
/// its sulfur atom), "triphenylphosphineoxide", "methyltriphenylphosphoniumbromide",
/// "phenylphosphonicdichloride".
fn words_run_together(low: &str) -> Option<String> {
    let (front, last) = low.rsplit_once(' ').map_or(("", low), |(f, l)| (f, l));
    let split = |k: usize| Some(format!("{}{}{} {}", front, if front.is_empty() { "" } else { " " }, &last[..k], &last[k..]));
    if let Some(h) = last.strip_suffix("sulfate").filter(|h| h.ends_with("yl") && h.len() > 4) {
        return split(h.len());
    }
    if !front.is_empty() {
        return None;
    }
    for w in ["oxide", "sulfide", "selenide", "dioxide", "disulfide", "imide"] {
        if let Some(h) = last.strip_suffix(w).filter(|h| h.len() > 9 && ["phosphine", "arsine", "stibine"].iter().any(|p| h.ends_with(p))) {
            // (The words of arsenic and antimony go on to their λ⁵ hydrides, and so does an imide.)
            let further = if w == "imide" {
                [("phosphine", "phosphan"), ("arsine", "arsan"), ("stibine", "stiban")].iter().find_map(|(old, new)| h.strip_suffix(old).map(|g| format!("{g}-λ⁵-{new}imine")))
            } else {
                crate::readmore::pnictogens(&format!("{h} {w}"))
            };
            return further.filter(|_| !crate::smallacids::off()).or_else(|| split(h.len()));
        }
    }
    const HALIDES: [&str; 4] = ["chloride", "bromide", "iodide", "fluoride"];
    for w in HALIDES {
        let Some(h) = last.strip_suffix(w) else { continue };
        let h = h.strip_suffix("di").or_else(|| h.strip_suffix("tri")).filter(|h| !h.ends_with("ium")).unwrap_or(h);
        if h.len() > 9 && ["onium", "inium", "olium", "phonic", "phinic", "phonous", "phinous", "sulfonic", "sulfinic"].iter().any(|e| h.ends_with(e)) {
            return split(h.len());
        }
    }
    None
}

/// The name with what it leaves unsaid, where one of these ways of writing is found in it.
pub(crate) fn said(name: &str) -> Option<String> {
    // (Hyphens and primes as papers set them.)
    let plain: String = name.chars().filter(|c| *c != '\u{ad}').map(|c| match c {
        '\u{2010}' | '\u{2011}' | '\u{2012}' | '\u{2212}' => '-',
        '\u{2019}' | '\u{2018}' | '\u{b4}' | '`' => '\'',
        c => c,
    }).collect();
    let name = plain.as_str();
    if let Some(n) = other_classes(&name.replace("N¹", "N1").replace("N²", "N2").replace("n¹", "n1").replace("n²", "n2").replace('′', "'")).filter(|n| n != name) {
        return Some(n);
    }
    if !name.is_ascii() && name.chars().any(|c| !c.is_ascii() && !"′″‴λ⁴⁵⁶αβγδω·—–".contains(c)) {
        return None;
    }
    let low = name.to_ascii_lowercase();
    let low = low.trim();
    fixed(low)
        .or_else(|| carbamate_with_hyphen(name))
        .or_else(|| one_word_ester(low))
        .or_else(|| words_run_together(low))
        .or_else(|| onium_rings(low))
        .or_else(|| azolium(low))
        .or_else(|| bipyridinium(low))
        .or_else(|| ring_nitrogen(low))
        .or_else(|| hydrazine_letters(low))
        .or_else(|| amine_groups(low))
        .or_else(|| amide_groups(low))
        .or_else(|| ring_pairs(name))
        .or_else(|| ring_number(low))
        .or_else(|| acetophenone(low))
        .or_else(|| aminomethane(low))
        .or_else(|| urea_places(low))
        .or_else(|| adenine(low))
        .or_else(|| phosphono_esters(low))
        .or_else(|| phenylethyl(low))
        .or_else(|| thio_uracil(low))
        .or_else(|| silane_group(low))
        .or_else(|| chain_end(name))
        .or_else(|| nested(name))
        .filter(|n| n != name && n != low)
}
