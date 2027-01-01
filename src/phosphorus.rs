//! Acids of phosphorus and their esters and amides as papers name them: "tetraethyl
//! methylenebis(phosphonate)", "O,O-diethyl S-phenyl phosphorodithioate", "dibutyl
//! octane-1,8-diyl bis(vinylphosphonate)", "2-cyanoethyl N,N-diisopropylchlorophosphoramidite",
//! "pyridine-3-phosphonic acid". The acid is built from the parts of its word, the groups of the
//! words before it go to its places, and what comes out is parsed as SMILES. All of it is tried
//! only for a name that is not read as it stands.

use crate::doc::Doc;
use crate::formats;
use crate::readwords::{groups_of, level_end};

/// Where something is put later: a terminal atom no name of these compounds has.
pub(crate) const OPEN: &str = "[At]";

thread_local! {
    /// Set while a name made here is read, so that a centre that isn't read does not come back
    /// as the centre of that name.
    static READING: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Whether a name made here is being read.
pub(crate) fn reading() -> bool {
    READING.with(|r| r.get())
}

/// The structure of a name made here.
fn read(name: &str) -> Option<Doc> {
    let before = READING.with(|r| r.replace(true));
    let d = crate::names::name_to_structure(name);
    READING.with(|r| r.set(before));
    d
}

/// An acid of phosphorus without its acid groups filled.
#[derive(Clone, Debug, Default)]
struct Core {
    /// "-ate": the phosphorus has a double bond; "-ite": it has none.
    oxo: bool,
    /// How many acid groups are left on single bonds.
    sites: usize,
    /// The chalcogen in place of oxygen, and how many of it.
    other: Option<(&'static str, usize)>,
    /// What else the phosphorus carries, as SMILES from the atom on it.
    on: Vec<String>,
    /// Groups the word of the acid has that belong to its acid groups: "bis(4-cyanophenyl)
    /// phosphate" written as one word.
    esters: Vec<Ester>,
}

/// One acid group's own group: the letter it is cited with and the group; no group is a
/// hydrogen atom.
type Ester = (Option<char>, Option<String>);

/// `text` cut at the letter locants that stand outside brackets: "o,o-diethyl", "n-methyl-p-
/// phenyl". Each piece with its letters (primes kept), the pieces without any first.
pub(crate) fn lettered(text: &str) -> Vec<(Vec<String>, String)> {
    let run = |t: &str| -> Option<(Vec<String>, usize)> {
        let k = t.find('-')?;
        let ls: Vec<&str> = t[..k].split(',').map(str::trim).collect();
        let one = |l: &str| {
            let mut c = l.chars();
            c.next().is_some_and(|x| matches!(x, 'n' | 'o' | 's' | 'p')) && c.all(|x| x == '′')
        };
        (!ls.is_empty() && ls.iter().all(|l| one(l))).then(|| (ls.iter().map(|l| l.to_string()).collect(), k + 1))
    };
    // "o-tolyl", "o-nitrophenyl": ortho, not the letter of an oxygen atom.
    let ortho = |t: &str| {
        t.strip_prefix("o-").is_some_and(|r| {
            ["tolyl", "cresyl", "anisyl", "xylyl"].iter().any(|w| r.starts_with(w)) || (!r.starts_with(['(', '[']) && ["phenyl", "benzyl"].iter().any(|w| r.find(w).is_some_and(|k| k > 0 && r[..k].chars().all(|c| c.is_ascii_lowercase()) && !r[..k].ends_with("di"))))
        })
    };
    let mut out: Vec<(Vec<String>, String)> = Vec::new();
    let mut now: (Vec<String>, String) = Default::default();
    let mut depth = 0i32;
    let mut i = 0;
    while i < text.len() {
        let c = text[i..].chars().next().unwrap_or(' ');
        let begins = i == 0 || matches!(text.as_bytes()[i - 1], b'-' | b' ');
        if depth == 0 && begins && !ortho(&text[i..]) {
            if let Some((ls, n)) = run(&text[i..]) {
                if !now.1.is_empty() {
                    out.push(std::mem::take(&mut now));
                }
                now.0 = ls;
                i += n;
                continue;
            }
        }
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            _ => {}
        }
        now.1.push(c);
        i += c.len_utf8();
    }
    if !now.1.is_empty() {
        out.push(now);
    }
    for p in &mut out {
        p.1 = p.1.trim_matches(|c| c == '-' || c == ' ').to_string();
    }
    out
}

/// The groups a run of prefixes names, `want` of them where the run can be cut in more ways
/// than one ("ethylphenyl" on phosphinic acid is two groups).
pub(crate) fn groups(text: &str, want: Option<usize>) -> Option<Vec<String>> {
    // (Marks of the whole: "(2-cyanoethyl)".)
    let whole = || groups_of(text);
    let cut = || {
        crate::iupac::atom_fragments(text)
            .or_else(|| crate::iupac::atom_fragments(&crate::readfix::rewrite(text)?))
            .filter(|gs| gs.iter().all(|g| !g.is_empty() && !g.starts_with(['=', '#', '-']) && !g.contains('.')))
    };
    let Some(n) = want else { return whole().or_else(cut) };
    let w = whole();
    if w.as_ref().is_some_and(|g| g.len() == n) {
        return w;
    }
    let c = cut();
    if c.as_ref().is_some_and(|g| g.len() == n) {
        return c;
    }
    // "(difluoromethyl)pyrrolidin-2-yl" on phosphinic acid: the group in enclosing marks is one.
    if n > 1 && text.starts_with(['(', '[', '{']) {
        let close = level_end(text, 1);
        if close + 1 < text.len() {
            let two = groups(&text[1..close], None).and_then(|mut a| {
                a.extend(groups(text[close + 1..].trim_start_matches('-'), Some(n - 1))?);
                Some(a)
            });
            if two.as_ref().is_some_and(|g| g.len() == n) {
                return two;
            }
        }
    }
    w.or(c)
}

/// The acid the word names, its ending "-ate" or "-ite": "phosphorodithioate",
/// "diphenylphosphinate", "n,n-diisopropylchlorophosphoramidite", "thiophosphate".
fn core(word: &str) -> Option<Core> {
    let k = word.rfind("phosph")?;
    let (mut head, tail) = (&word[..k], &word[k + 6..]);
    let (oxo, body) = match (tail.strip_suffix("ate"), tail.strip_suffix("ite")) {
        (Some(b), _) => (true, b),
        (_, Some(b)) => (false, b),
        _ => return None,
    };
    let (own, mut rest) = if body.is_empty() {
        (3usize, "")
    } else if let Some(r) = body.strip_prefix("or") {
        (3, r)
    } else if let Some(r) = body.strip_prefix("on") {
        (2, r)
    } else {
        (1, body.strip_prefix("in")?)
    };
    let mut sites = own;
    let mut other: Option<(&'static str, usize)> = None;
    let mut amides = 0;
    let mut on: Vec<String> = Vec::new();
    // What the infixes put in place of the acid groups.
    const HALIDES: [(&str, &str); 6] = [("fluorid", "F"), ("chlorid", "Cl"), ("bromid", "Br"), ("iodid", "I"), ("azid", "N=[N+]=[N-]"), ("cyanid", "C#N")];
    const MANY: [(&str, usize); 3] = [("di", 2), ("tri", 3), ("tetra", 4)];
    while !rest.is_empty() {
        rest = rest.strip_prefix('o').unwrap_or(rest);
        if rest.is_empty() {
            break;
        }
        let (m, r) = MANY.iter().find_map(|(w, m)| rest.strip_prefix(w).map(|r| (*m, r))).unwrap_or((1, rest));
        if let Some(r) = r.strip_prefix("amid") {
            amides += m;
            sites = sites.checked_sub(m)?;
            rest = r;
        } else if let Some((x, r)) = HALIDES.iter().find_map(|(w, x)| r.strip_prefix(w).map(|r| (*x, r))) {
            on.extend(std::iter::repeat_n(x.to_string(), m));
            sites = sites.checked_sub(m)?;
            rest = r;
        } else if let Some((x, r)) = [("thio", "S"), ("seleno", "[Se]")].iter().find_map(|(w, x)| r.strip_prefix(w).map(|r| (*x, r))) {
            if other.is_some() {
                return None;
            }
            other = Some((x, m));
            rest = r;
        } else {
            return None;
        }
    }
    // The same said in front, as the older names had it: "dithiophosphate", "chlorophosphite".
    loop {
        if let Some(h) = head.strip_suffix("thio").or_else(|| head.strip_suffix("thiono")).filter(|h| other.is_none() && (own == 3 || !h.ends_with("yl"))) {
            let (m, h) = MANY.iter().find_map(|(w, m)| h.strip_suffix(w).map(|r| (*m, r))).unwrap_or((1, h));
            other = Some(("S", m));
            head = h;
            continue;
        }
        let halide = [("fluoro", "F"), ("chloro", "Cl"), ("bromo", "Br"), ("iodo", "I")].iter().find_map(|(w, x)| head.strip_suffix(w).map(|h| (h, *x)));
        if let Some((h, x)) = halide.filter(|_| own == 3) {
            let (m, h) = MANY.iter().find_map(|(w, m)| h.strip_suffix(w).map(|r| (*m, r))).unwrap_or((1, h));
            on.extend(std::iter::repeat_n(x.to_string(), m));
            sites = sites.checked_sub(m)?;
            head = h;
            continue;
        }
        break;
    }
    if other.is_some_and(|(_, m)| m > sites + oxo as usize) {
        return None;
    }
    // "n,n-diisopropylaminophosphoramidite" says the nitrogen atom twice.
    if amides == 1 {
        head = head.strip_suffix("amino").unwrap_or(head);
    }
    let pieces = lettered(head.trim_end_matches('-'));
    let by_letter = pieces.iter().any(|p| p.0.iter().any(|l| l.starts_with('n')));
    // The groups on the phosphorus atom, on each nitrogen atom and on the acid groups.
    let on_p = 3 - own;
    let mut p_groups: Vec<String> = Vec::new();
    let mut n_groups: Vec<Vec<String>> = vec![Vec::new(); amides];
    let mut esters: Vec<Ester> = Vec::new();
    for (ls, text) in &pieces {
        if text.is_empty() {
            return None;
        }
        if ls.is_empty() {
            let left = on_p - p_groups.len().min(on_p);
            let want = if left > 0 { Some(left) } else { None };
            let gs = groups(text, want)?;
            // (Those next to the word are on the phosphorus atom, an ester's stand before them:
            // "dihexyl(phenylethynyl)phosphonate".)
            let before = if amides == 0 { gs.len().saturating_sub(left) } else { 0 };
            for (i, g) in gs.into_iter().enumerate() {
                if i < before {
                    esters.push((None, Some(g)));
                } else if p_groups.len() < on_p {
                    p_groups.push(g);
                } else if amides > 0 && !by_letter {
                    let slot = n_groups.iter_mut().min_by_key(|x| x.len())?;
                    if slot.len() == 2 {
                        return None;
                    }
                    slot.push(g);
                } else {
                    esters.push((None, Some(g)));
                }
            }
            continue;
        }
        let gs = groups(text, Some(ls.len()))?;
        if gs.len() != ls.len() {
            return None;
        }
        for (l, g) in ls.iter().zip(gs) {
            match l.chars().next() {
                Some('p') => p_groups.push(g),
                Some('n') => n_groups.get_mut(l.chars().count() - 1)?.push(g),
                Some(c) => esters.push((Some(c), Some(g))),
                None => return None,
            }
        }
    }
    if p_groups.len() > on_p || n_groups.iter().any(|g| g.len() > 2) || esters.len() > sites {
        return None;
    }
    // (One nitrogen of a diamide with both groups: "n,n-dimethylphosphorodiamidate" has them on
    // one, "dimethyl…" without letters on neither for certain.)
    if amides > 1 && !by_letter && n_groups.iter().any(|g| g.len() == 1) && n_groups.iter().any(|g| g.is_empty()) {
        return None;
    }
    on.extend(p_groups);
    on.extend(n_groups.iter().map(|gs| format!("N{}", gs.iter().map(|g| format!("({g})")).collect::<String>())));
    Some(Core { oxo, sites, other, on, esters })
}

/// The groups of one word before the acid: "o,o-diethyl", "bis(2-ethylhexyl)", "hydrogen".
pub(crate) fn ester_word(word: &str) -> Option<Vec<Ester>> {
    if let Some(n) = ["hydrogen", "dihydrogen", "trihydrogen"].iter().position(|h| *h == word) {
        return Some(vec![(None, None); n + 1]);
    }
    if word == "s-hydrogen" || word == "o-hydrogen" {
        return Some(vec![(word.chars().next(), None)]);
    }
    let mut out = Vec::new();
    // (An ester's group is on the oxygen atom by a carbon or silicon atom.)
    let sound = |gs: Vec<String>| gs.iter().all(|g| !g.starts_with(['O', 'N', 'S', 'P']) || g.starts_with("[Si")).then_some(gs);
    for (ls, text) in lettered(word) {
        if ls.is_empty() {
            out.extend(sound(groups(&text, None)?)?.into_iter().map(|g| (None, Some(g))));
            continue;
        }
        if ls.iter().any(|l| l != "o" && l != "s") {
            return None;
        }
        let gs = groups(&text, Some(ls.len()))?;
        // ("o-diethyl phosphorothioate": the letter once for all the groups.)
        if gs.len() != ls.len() && ls.len() != 1 {
            return None;
        }
        for (i, g) in gs.into_iter().enumerate() {
            out.push((ls[i.min(ls.len() - 1)].chars().next(), Some(g)));
        }
    }
    Some(out)
}

impl Core {
    /// The acid with its groups put on: SMILES from the phosphorus atom. What has no group is
    /// an anion's oxygen or sulfur; `open` leaves one oxygen's place to a bond of the caller's
    /// (the piece then stands on that oxygen atom, which is not written).
    fn filled(&self, esters: &[Ester], open: bool) -> Option<String> {
        let (x, many) = self.other.unwrap_or(("O", 0));
        let on_x = esters.iter().filter(|e| e.0 == Some('s')).count();
        let mut left = many.checked_sub(on_x)?;
        let double = if !self.oxo {
            ""
        } else if left > 0 {
            left -= 1;
            x
        } else {
            "O"
        };
        let bare = |a: &str, end: &str| if a.starts_with('[') { format!("[{}{end}]", &a[1..a.len() - 1]) } else if end == "-" { format!("[{a}-]") } else { a.to_string() };
        let mut at_o = self.sites.checked_sub(on_x + left + open as usize)?;
        let mut at_x = left;
        let mut parts: Vec<String> = Vec::new();
        let put = |a: &str, g: &Option<String>| match g {
            Some(g) => format!("({a}({g}))"),
            None => format!("({})", bare(a, if a.starts_with('[') { "H" } else { "" })),
        };
        // Those with a letter first, then the groups without, and the hydrogen atoms last.
        for (l, g) in esters.iter().filter(|e| e.0.is_some()) {
            if *l == Some('s') {
                parts.push(put(x, g));
            } else {
                at_o = at_o.checked_sub(1)?;
                parts.push(put("O", g));
            }
        }
        // Like groups without a letter are on like atoms, on sulfur where there are too few oxygen
        // atoms: "sodium dibutyl phosphorotrithioate".
        let plain: Vec<&Ester> = esters.iter().filter(|e| e.0.is_none() && e.1.is_some()).collect();
        let on_heavy = !crate::smallacids::off() && plain.len() > at_o && plain.len() <= at_x && plain.windows(2).all(|w| w[0] == w[1]);
        if on_heavy {
            for (_, g) in &plain {
                at_x -= 1;
                parts.push(put(x, g));
            }
        }
        for hydrogens in if on_heavy { &[true][..] } else { &[false, true] } {
            let hydrogens = *hydrogens;
            for (_, g) in esters.iter().filter(|e| e.0.is_none() && e.1.is_none() == hydrogens) {
                if at_o > 0 {
                    at_o -= 1;
                    parts.push(put("O", g));
                } else {
                    at_x = at_x.checked_sub(1)?;
                    parts.push(put(x, g));
                }
            }
        }
        for _ in 0..at_o {
            parts.push("([O-])".to_string());
        }
        for _ in 0..at_x {
            parts.push(format!("({})", bare(x, "-")));
        }
        let mut out = String::from("P");
        if !double.is_empty() {
            out.push_str(&format!("(={double})"));
        }
        for g in &self.on {
            out.push_str(&format!("({g})"));
        }
        for p in parts {
            out.push_str(&p);
        }
        Some(out)
    }
}

/// The ring numbers of `smi` with `by` added to each, and the highest of them all: what is
/// written inside an open ring must not use its number.
pub(crate) fn rings_moved(smi: &str, by: u32) -> (String, u32) {
    let cs: Vec<char> = smi.chars().collect();
    let mut out = String::new();
    let mut most = 0;
    let mut i = 0;
    while i < cs.len() {
        let number = match cs[i] {
            // (An atom in brackets has digits of its own.)
            '[' => {
                let end = cs[i..].iter().position(|c| *c == ']').map_or(cs.len(), |k| i + k + 1);
                out.extend(&cs[i..end]);
                i = end;
                continue;
            }
            '%' if cs.get(i + 1) == Some(&'(') => {
                let end = cs[i..].iter().position(|c| *c == ')').map_or(cs.len(), |k| i + k);
                let n = cs[i + 2..end].iter().collect::<String>().parse::<u32>().ok();
                i = end + 1;
                n
            }
            '%' if i + 2 < cs.len() => {
                let n = cs[i + 1..i + 3].iter().collect::<String>().parse::<u32>().ok();
                i += 3;
                n
            }
            c => {
                i += 1;
                match c.to_digit(10) {
                    Some(n) => Some(n),
                    None => {
                        out.push(c);
                        continue;
                    }
                }
            }
        };
        let n = number.unwrap_or(0) + by;
        most = most.max(n);
        out.push_str(&if n < 10 { n.to_string() } else if n < 100 { format!("%{n}") } else { format!("%({n})") });
    }
    (out, most)
}

/// `smi` with `piece` in every open place, the pieces taken in turn. A place at the beginning
/// is moved behind the atom it is on.
pub(crate) fn hang(smi: &str, pieces: &[String]) -> Option<String> {
    let most = pieces.iter().map(|p| rings_moved(p, 0).1).max().unwrap_or(0);
    let mut s = rings_moved(smi, most).0;
    let mut next = pieces.iter();
    if let Some(r) = s.strip_prefix(OPEN) {
        let end = if r.starts_with('[') { r.find(']')? + 1 } else if r.starts_with("Cl") || r.starts_with("Br") { 2 } else { 1 };
        let (mut rings, mut closures) = (0, 0);
        while let Some(c) = r[end + rings..].chars().next().filter(|c| c.is_ascii_digit() || *c == '%') {
            closures += 1;
            rings += if c != '%' { 1 } else if r[end + rings + 1..].starts_with('(') { r[end + rings..].find(')')? + 1 } else { 3 };
        }
        let mut atom = r[..end].to_string();
        // (The hydrogen of a centre and the bonds that close its rings now come before the
        // piece: an odd number of them turns the mark round.)
        if atom.contains('@') && (usize::from(atom.contains('H')) + closures) % 2 == 1 {
            atom = if atom.contains("@@") { atom.replace("@@", "@") } else { atom.replace('@', "@@") };
        }
        s = format!("{atom}{}({}){}", &r[end..end + rings], next.next()?, &r[end + rings..]);
        // (What was just put in has no open place of its own unless it is meant to have one.)
        if pieces.iter().any(|p| p.contains(OPEN)) {
            return hang_nested(smi, pieces);
        }
    }
    while let Some(k) = s.find(OPEN) {
        s = format!("{}{}{}", &s[..k], next.next()?, &s[k + OPEN.len()..]);
        if pieces.iter().any(|p| p.contains(OPEN)) {
            return hang_nested(smi, pieces);
        }
    }
    next.next().is_none().then_some(s)
}

/// The same for pieces that have open places themselves, which stay open.
fn hang_nested(smi: &str, pieces: &[String]) -> Option<String> {
    let covered: Vec<String> = pieces.iter().map(|p| p.replace(OPEN, "[Ts]")).collect();
    Some(hang(smi, &covered)?.replace("[Ts]", OPEN))
}

/// The text without enclosing marks around all of it.
pub(crate) fn bare(t: &str) -> &str {
    let t = t.trim();
    if !t.starts_with(['(', '[', '{']) {
        return t;
    }
    let mut depth = 0i32;
    let close = t.char_indices().find_map(|(i, c)| {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            _ => {}
        }
        (depth == 0).then_some(i)
    });
    if close == Some(t.len() - 1) { bare(&t[1..t.len() - 1]) } else { t }
}

/// "…bis(x)", "…tris(x)": what stands before, how many, and what is multiplied. The last such
/// multiplication of the text, outside brackets and reaching its end.
pub(crate) fn multiplied(t: &str) -> Option<(&str, usize, &str)> {
    if !t.ends_with([')', ']', '}']) {
        return None;
    }
    let mut depth = 0i32;
    let mut opened = None;
    for (i, c) in t.char_indices() {
        match c {
            '(' | '[' | '{' => {
                if depth == 0 {
                    opened = Some(i);
                }
                depth += 1;
            }
            ')' | ']' | '}' => depth -= 1,
            _ => {}
        }
    }
    let k = opened.filter(|_| depth == 0)?;
    let h = &t[..k];
    let h = h.strip_suffix('-').unwrap_or(h);
    let (m, n) = [("tetrakis", 4), ("tris", 3), ("bis", 2)].into_iter().find(|(m, _)| h.ends_with(m))?;
    Some((h[..h.len() - m.len()].trim_end_matches('-'), n, &t[k + 1..t.len() - 1]))
}

/// A group with two free valences between a centre and what the centre joins: SMILES from the
/// end that is nearer the centre, the other end open. "methylene", "ethane-2,1-diyl",
/// "4,1-phenylene", "azanediyl", "phenylmethylene".
fn between(t: &str) -> Option<String> {
    let t = bare(t);
    let iodo = |name: String| -> Option<String> {
        let g = crate::readwords::groups_of(&name)?;
        let [g] = g.as_slice() else { return None };
        // (The iodine atom marks the end; a name with another one is not read this way.)
        let at: Vec<usize> = g.char_indices().filter(|&(i, c)| c == 'I' && !g[i + 1..].starts_with(|c: char| c.is_ascii_lowercase())).map(|(i, _)| i).collect();
        let [k] = at[..] else { return None };
        Some(format!("{}{OPEN}{}", &g[..k], &g[k + 1..]))
    };
    for (w, x) in [("oxy", "O"), ("sulfanediyl", "S"), ("thio", "S"), ("sulfonyl", "S(=O)(=O)"), ("carbonyl", "C(=O)"), ("azanediyl", "N"), ("imino", "N"), ("methylene", "C")] {
        if t == w {
            return Some(format!("{x}{OPEN}"));
        }
        // Several parts in one mark, "oxyethane-2,1-diyl": the linking atom, then the rest.
        // (Not a ring's own name, "thiophene-…".)
        if let Some(rest) = t.strip_prefix(w).map(|r| r.trim_start_matches('-')).filter(|r| w != "thio" || r.starts_with(|c: char| c.is_ascii_digit() || c == '(') || ["ethane", "propane", "butane", "methylene"].iter().any(|s| r.starts_with(s))) {
            if rest.ends_with("diyl") || rest.ends_with("ylene") || ["oxy", "thio", "imino", "carbonyl", "sulfonyl"].contains(&rest) {
                return between(rest).map(|b| format!("{x}{b}"));
            }
        }
        let Some(h) = t.strip_suffix(w).filter(|_| matches!(w, "azanediyl" | "imino" | "methylene")) else { continue };
        let parent = if w == "methylene" { "methyl" } else { "amino" };
        // ("n-benzylaminomethylene": the letter of the only nitrogen atom.)
        let h = bare(h.trim_end_matches('-'));
        let h = h.strip_prefix("n-").unwrap_or(h);
        // ("α-hydroxybenzyl"-like runs of two groups are read one after another.)
        return iodo(format!("(iodo)({h}){parent}")).or_else(|| iodo(format!("(iodo){h}{parent}")));
    }
    // "4,1-phenylene", "ethane-2,1-diyl": the first locant is the end nearer the centre.
    let (front, end) = if let Some(h) = t.strip_suffix("-phenylene") { (h, "phenyl") } else { (t.strip_suffix("-diyl")?, "yl") };
    let cut = front.len() - (front.len() - front.trim_end_matches(|c: char| c.is_ascii_digit() || c == ',' || c == '′').len());
    let (a, b) = front[cut..].split_once(',')?;
    if end == "phenyl" {
        // (The far end is the iodine's place, seen from the near one at 1.)
        let place = match (a, b) {
            ("1", "4") | ("4", "1") => 4,
            ("1", "3") | ("3", "1") => 3,
            ("1", "2") | ("2", "1") => 2,
            _ => return None,
        };
        return front[..cut].is_empty().then(|| iodo(format!("{place}-iodophenyl"))).flatten();
    }
    let parent = front[..cut].strip_suffix('-')?;
    let sep = if parent.starts_with(|c: char| c.is_ascii_digit() || "([{".contains(c)) { "-" } else { "" };
    let stem = if parent.ends_with('e') && !parent.ends_with("ene-e") { &parent[..parent.len() - 1] } else { parent };
    iodo(format!("{b}-iodo{sep}{stem}-{a}-yl"))
}

/// A centre with `k` free valences as SMILES with as many open places: "methylene",
/// "quinoxaline-2,3-diyl", "(ethane-1,2-diylbis(azanediyl))bis(phenylmethylene)".
pub(crate) fn centre(t: &str, k: usize) -> Option<String> {
    let t = bare(t);
    if t.is_empty() || t.contains("phosph") || t.contains(' ') {
        return None;
    }
    // A linking atom or group alone: "oxy", "sulfanediyl", "nitrilo".
    if let Some(x) = [("oxy", "O"), ("sulfanediyl", "S"), ("thio", "S"), ("disulfanediyl", "SS"), ("dithio", "SS"), ("sulfonyl", "S(=O)(=O)"), ("carbonyl", "C(=O)"), ("azanediyl", "N"), ("imino", "N")].iter().find(|x| k == 2 && x.0 == t) {
        return Some(format!("{OPEN}{}{OPEN}", x.1));
    }
    if k == 3 && matches!(t, "nitrilo" | "azanetriyl") {
        return Some(format!("{OPEN}N({OPEN}){OPEN}"));
    }
    // "oxydi(ethane-2,1-diyl)", as the rules write it.
    let as_bis = ["di", "tri", "tetra"].iter().zip(["bis", "tris", "tetrakis"]).find_map(|(m, b)| {
        let i = t.find(&format!("{m}("))?;
        let word = &t[..i];
        (["oxy", "sulfanediyl", "azanediyl", "nitrilo", "methylene", "carbonyl", "sulfonyl", "thio", "imino", "-diyl)", "-diyl"].iter().any(|w| word.ends_with(w))).then(|| format!("{word}{b}{}", &t[i + m.len()..]))
    });
    let t = as_bis.as_deref().unwrap_or(t);
    // A core with arms, one shell upon another: read once for all names that have such groups.
    if let Some((mut d, ends)) = crate::multiplic::joined_group(t, k) {
        for e in ends {
            let off = d.atoms.len();
            d.merge(&formats::parse_smiles(OPEN).ok()?, egui::vec2(0.0, 0.0));
            d.add_bond(e, off, 1, Default::default())?;
        }
        let smi = formats::write_smiles(&d);
        return (smi.matches(OPEN).count() == k).then_some(smi);
    }
    if let Some((inner, n, unit)) = multiplied(t).filter(|m| !m.0.is_empty()) {
        if n != k {
            return None;
        }
        let unit = between(unit)?;
        return hang_nested(&centre(inner, k)?, &vec![unit; k]);
    }
    let word = ["", "", "bis", "tris", "tetrakis"].get(k).filter(|w| !w.is_empty())?;
    // "(ethylimino)bis(methylene)": both valences on the nitrogen atom.
    if k == 2 && (t.ends_with("imino") || t.ends_with("azanediyl")) {
        return between(t).map(|b| format!("{OPEN}{b}"));
    }
    // "ethylidene", "cyclohexylidene": both valences on one atom.
    let t = match t.strip_suffix("ylidene") {
        Some("eth") => "ethane-1,1-diyl".to_string(),
        Some("prop") => "propane-1,1-diyl".to_string(),
        Some("but") => "butane-1,1-diyl".to_string(),
        Some("isoprop") => "propane-2,2-diyl".to_string(),
        Some("cyclohex") => "cyclohexane-1,1-diyl".to_string(),
        Some("cyclopent") => "cyclopentane-1,1-diyl".to_string(),
        Some("benz") => "phenylmethylene".to_string(),
        // "10-amino-1-hydroxydecylidene", "propan-2-ylidene".
        Some(h) if h.ends_with('-') => {
            let (stem, loc) = h[..h.len() - 1].rsplit_once('-')?;
            format!("{stem}e-{loc},{loc}-diyl")
        }
        Some(h) if ["meth", "eth", "prop", "but", "pent", "hex", "hept", "oct", "non", "dec"].iter().any(|w| h.ends_with(w)) => format!("{h}ane-1,1-diyl"),
        _ => t.to_string(),
    };
    let t = match t.as_str() {
        "ethylene" => "ethane-1,2-diyl",
        "trimethylene" => "propane-1,3-diyl",
        "tetramethylene" => "butane-1,4-diyl",
        "o-phenylene" => "1,2-phenylene",
        "m-phenylene" => "1,3-phenylene",
        "p-phenylene" => "1,4-phenylene",
        x => x,
    };
    if !(t.ends_with("yl") || t.ends_with("ylene") || t.ends_with("methylene")) {
        return None;
    }
    // A centre with groups of its own that the readers do not take there: by its two ends.
    let Some(mut d) = read(&format!("({t}){word}(phosphonic acid)")) else {
        return (k == 2).then(|| between(t).map(|b| format!("{OPEN}{b}"))).flatten();
    };
    let ps: Vec<usize> = (0..d.atoms.len()).filter(|&a| d.atoms[a].el == 15).collect();
    if ps.len() != k || d.fragments().len() != 1 {
        return None;
    }
    let mut gone = std::collections::BTreeSet::new();
    for &p in &ps {
        let os: Vec<usize> = d.neighbors(p).into_iter().filter(|&o| d.atoms[o].el == 8 && d.neighbors(o).len() == 1).collect();
        if os.len() != 3 || d.neighbors(p).len() != 4 {
            return None;
        }
        gone.extend(os);
    }
    for &p in &ps {
        d.atoms[p].el = 85;
        d.atoms[p].hydrogens = None;
    }
    let keep = (0..d.atoms.len()).filter(|a| !gone.contains(a)).collect();
    let left = d.extract(&crate::doc::Selection { atoms: keep, ..Default::default() });
    let smi = formats::write_smiles_stereo(&left);
    (smi.matches(OPEN).count() == k).then_some(smi)
}

/// What a phosphonic acid named with a suffix has its phosphorus on: "pyridine-3-phosphonic",
/// "methanephosphonic", "3,6-dioxaoctane-1,8-diphosphonic". Read as the sulfonic acid, whose
/// names have the same form; SMILES with the places of the phosphorus atoms open.
fn suffixed(head: &str, k: usize) -> Option<String> {
    let mult = ["", "", "di", "tri"].get(k)?;
    let mut d = read(&format!("{head}{mult}sulfonic acid"))?;
    let acid = |d: &Doc, s: usize| {
        let nb = d.neighbors(s);
        let os: Vec<usize> = nb.iter().copied().filter(|&o| d.atoms[o].el == 8 && d.atoms[o].charge == 0 && d.neighbors(o).len() == 1).collect();
        (d.atoms[s].el == 16 && nb.len() == 4 && os.len() == 3).then_some(os)
    };
    let at: Vec<(usize, Vec<usize>)> = (0..d.atoms.len()).filter_map(|s| acid(&d, s).map(|o| (s, o))).collect();
    if at.len() != k || d.fragments().len() != 1 {
        return None;
    }
    let gone: std::collections::BTreeSet<usize> = at.iter().flat_map(|x| x.1.iter().copied()).collect();
    for (s, _) in &at {
        d.atoms[*s].el = 85;
        d.atoms[*s].hydrogens = None;
    }
    let keep = (0..d.atoms.len()).filter(|a| !gone.contains(a)).collect();
    let left = d.extract(&crate::doc::Selection { atoms: keep, ..Default::default() });
    let smi = formats::write_smiles_stereo(&left);
    (smi.matches(OPEN).count() == k).then_some(smi)
}

/// The ester groups shared out among `k` acids alike of `sites` places each; none where the
/// name leaves open which acid has which group.
fn shared(esters: &[Ester], k: usize, sites: usize) -> Option<Vec<Vec<Ester>>> {
    if esters.len() != k * sites {
        return None;
    }
    if k > 1 && sites > 0 {
        let mut kinds: Vec<(&Ester, usize)> = Vec::new();
        for e in esters {
            match kinds.iter_mut().find(|x| x.0 == e) {
                Some(x) => x.1 += 1,
                None => kinds.push((e, 1)),
            }
        }
        // One unlike the others can only be in one place; more could be in several.
        let odd: usize = kinds.iter().map(|x| x.1).sum::<usize>() - kinds.iter().map(|x| x.1).max().unwrap_or(0);
        if odd > 1 && sites > 1 {
            return None;
        }
    }
    Some(if sites == 0 { vec![Vec::new(); k] } else { esters.chunks(sites).map(|c| c.to_vec()).collect() })
}

/// The words of a name, cut at the spaces outside brackets.
pub(crate) fn split_words(s: &str) -> Vec<&str> {
    let mut out = Vec::new();
    let (mut depth, mut from) = (0i32, 0);
    for (i, c) in s.char_indices() {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            ' ' if depth == 0 => {
                out.push(&s[from..i]);
                from = i + 1;
            }
            _ => {}
        }
    }
    out.push(&s[from..]);
    out.retain(|w| !w.is_empty());
    out
}

/// One phosphorus acid with one place left open to an oxygen atom of the caller's: SMILES from
/// the phosphorus atom. "2-cyanoethyl n,n-diisopropylphosphoramidite", "monophosphate",
/// "triphosphate", "h-phosphonate".
pub(crate) fn on_oxygen(name: &str) -> Option<String> {
    let name = bare(name).trim();
    let chain = |n: usize| format!("{}P(=O)(O)O", "P(=O)(O)O".repeat(n - 1));
    match name {
        "phosphate" | "monophosphate" | "phosphoric acid" => return Some(chain(1)),
        "diphosphate" | "pyrophosphate" => return Some(chain(2)),
        "triphosphate" => return Some(chain(3)),
        "tetraphosphate" => return Some(chain(4)),
        "phosphorothioate" | "monophosphorothioate" | "monothiophosphate" | "thiophosphate" => return Some("P(=S)(O)O".to_string()),
        "h-phosphonate" => return Some("[PH](=O)O".to_string()),
        _ => {}
    }
    let mut words = split_words(name);
    let c = core(words.pop()?)?;
    let mut esters = c.esters.clone();
    for w in words {
        esters.extend(ester_word(bare(w))?);
    }
    (esters.len() + 1 == c.sites).then(|| c.filled(&esters, true)).flatten()
}

/// The structure of an acid of phosphorus, its esters and amides, from a lower-cased name.
pub(crate) fn structure(plain: &str) -> Option<Doc> {
    if !plain.contains("phosph") || READING.with(|r| r.get()) {
        return None;
    }
    let written = heavy_letters(plain)?;
    let plain = written.as_str();
    let smi = smiles(plain).or_else(|| phosphine(plain)).or_else(|| phosphazene(plain))?;
    formats::parse_smiles(&smi).ok()
}

/// The name with the letters of selenium or tellurium atoms, "O-ethyl Se-hydrogen
/// phosphoroselenoate", written as those of sulfur: the acid's word says which element the one
/// letter besides O stands for. None where the two do not agree.
fn heavy_letters(plain: &str) -> Option<String> {
    let acid = &plain[plain.rfind(' ').map_or(0, |k| k + 1)..];
    let letter = |l: &str| plain.match_indices(l).map(|m| m.0).filter(|&k| (k == 0 || matches!(plain.as_bytes()[k - 1], b' ' | b',' | b'(' | b'[')) && plain[k + l.len()..].starts_with([',', '-'])).collect::<Vec<usize>>();
    for (l, word) in [("se", "selen"), ("te", "tellur")] {
        let at = letter(l);
        if at.is_empty() {
            continue;
        }
        if !acid.contains(word) || acid.contains("thio") || !letter("s").is_empty() {
            return None;
        }
        let mut out = plain.to_string();
        for k in at.into_iter().rev() {
            out.replace_range(k..k + l.len(), "s");
        }
        return Some(out);
    }
    Some(plain.to_string())
}

/// The anion of a half ester of an arsenic or antimony acid, "methyl arsorate", "methyl
/// phenylarsonate": read as that of phosphorus, whose atom then gives way.
pub(crate) fn kin(plain: &str) -> Option<Doc> {
    if plain.contains("phosph") || crate::smallacids::off() || !plain.trim_end_matches([')', ']', '}']).ends_with(['e']) {
        return None;
    }
    let (stem, el) = [("ars", 33u8), ("stib", 51)].into_iter().find(|s| plain.matches(s.0).count() == 1)?;
    let at = plain.find(stem)?;
    let rest = &plain[at + stem.len()..];
    let word = match (rest.strip_prefix("orate"), rest.strip_prefix("orite")) {
        (Some(r), _) => format!("phosphate{r}"),
        (_, Some(r)) => format!("phosphite{r}"),
        _ if ["or", "on", "in"].iter().any(|w| rest.starts_with(w)) && ["ate", "ite"].iter().any(|w| rest.contains(w)) => format!("phosph{rest}"),
        _ => return None,
    };
    let mut d = structure(&format!("{}{word}", &plain[..at]))?;
    let centres: Vec<usize> = (0..d.atoms.len()).filter(|&a| d.atoms[a].el == 15).collect();
    let [p] = centres[..] else { return None };
    d.atoms[p].el = el;
    Some(d)
}

/// Whether an acid's or an anion's word is that of phosphoric or phosphorous acid, whose
/// phosphorus atom has no place for a carbon atom: "phosphate", "phosphoric acid",
/// "phosphorothioate" (and "phosphic acid", made from "phosphate" on the way).
fn of_phosphoric(unit: &str) -> bool {
    let word = bare(unit).trim_end_matches(" acid");
    word.contains("phosphor") || ["phosphate", "phosphite", "phosphic", "phosphous"].iter().any(|w| word.ends_with(w))
}

fn smiles(plain: &str) -> Option<String> {
    let mut words = split_words(plain);
    // "… acid": every place left has its hydrogen atom.
    let acid = words.last() == Some(&"acid");
    if acid {
        words.pop();
    }
    let last = words.pop()?;
    let owned;
    let mut last = last;
    if acid {
        // "(…)bis(phosphonic acid)" has the word inside its brackets and does not come here.
        owned = last.strip_suffix("ic").map(|h| format!("{h}ate")).or_else(|| last.strip_suffix("ous").map(|h| format!("{h}ite")))?;
        last = &owned;
    } else if !(last.ends_with("ate") || last.ends_with("ite") || last.ends_with([')', ']', '}'])) {
        return None;
    }
    if let Some(s) = chain_ester(&words, last) {
        return Some(s);
    }
    // "ethyl phosphinate": the ester of H₂P(=O)–OH. ("phenyl phosphinic acid" is phenylphosphinic
    // acid in two words.)
    if let ("phosphinate", [w], false) = (last, &words[..], acid || crate::smallacids::off()) {
        let [(None, Some(g))] = &ester_word(bare(w))?[..] else { return None };
        return Some(format!("[PH2](=O)O({g})"));
    }
    let mono = words.first() == Some(&"mono");
    if mono {
        words.remove(0);
    }
    // "methylene diphosphonate", "ethane-1,2-diyl bisphosphonate": the centre in a word of its own.
    let joined;
    if ["diphosphonate", "bisphosphonate"].contains(&last) && words.last().is_some_and(|w| w.ends_with("ylene") || w.ends_with("ylidene") || w.ends_with("-diyl")) {
        joined = format!("{}{last}", words.pop()?);
        last = &joined;
    }
    // Two or more acids alike on one centre, or one acid.
    let last = bare(last);
    // "methylene bis(phosphonic acid)": an acid has no ester group, so the word before is what
    // the phosphorus atoms are on.
    let apart;
    let last = match (multiplied(last), &words[..]) {
        // (Not phosphoric acid, whose phosphorus atom has no place for a carbon atom: that is
        // its ester, "ethane-1,2-diyl bis(phosphate)".)
        (Some((h, k, u)), [w]) if h.is_empty() && bare(u).ends_with(" acid") && !of_phosphoric(u) && centre(w, k).is_some() => {
            apart = format!("({}){last}", bare(w));
            words.clear();
            apart.as_str()
        }
        _ => last,
    };
    let (head, k, unit) = match multiplied(last) {
        Some((h, k, u)) => (h, k, bare(u).to_string()),
        None => match last.strip_suffix("phosphonate").and_then(|h| [("bis", 2), ("di", 2), ("tris", 3)].iter().find_map(|(m, k)| h.strip_suffix(m).map(|h| (h, *k)))) {
            // (Not "diphenylphosphonate", whose "di" is not before the word.)
            Some((h, k)) if h.ends_with("yl") || h.ends_with("ylene") || h.ends_with("ylidene") || h.ends_with([')', '-', 'e']) => (h, k, "phosphonate".to_string()),
            _ => ("", 1, last.to_string()),
        },
    };
    // "(…)bis(phosphonic acid)", "bis(hydrogen phosphate)": words inside the brackets.
    let mut inside = split_words(&unit);
    let full = inside.last() == Some(&"acid");
    if full {
        inside.pop();
    }
    let unit = inside.pop()?;
    let unit = if full { unit.strip_suffix("ic").map(|h| format!("{h}ate")).or_else(|| unit.strip_suffix("ous").map(|h| format!("{h}ite")))? } else { unit.to_string() };
    let mut within: Vec<Ester> = Vec::new();
    for w in inside {
        within.extend(ester_word(bare(w))?);
    }
    // What the phosphorus is on, where the name has it as a parent: "pyridine-3-phosphonate".
    let mut frame: Option<String> = None;
    // The nitrogen atom of phosphoramidic acid, with a group it may have, where the centre is on it:
    // "tetraethyl ethane-1,2-diylbis(phosphoramidate)".
    let mut on_amide: Option<String> = None;
    let c = if k > 1 && !head.is_empty() {
        // "methylenebis(phosphoric acid)": the ester, the centre being on oxygen.
        if of_phosphoric(&unit) && !unit.contains("amid") && (head.ends_with("yl") || head.ends_with("ylene") || head.ends_with([')', ']', '}'])) {
            return smiles(&format!("{} {}{}", bare(head), last[head.len()..].trim_start(), if acid { " acid" } else { "" })).filter(|_| words.is_empty());
        }
        let mut c = core(&unit)?;
        if unit.contains("phosphor") && unit.contains("amid") {
            let at = c.on.iter().position(|g| g == "N" || g.starts_with("N(") && groups_in(g) == 1)?;
            on_amide = Some(c.on.remove(at));
        }
        let h = head.trim_end_matches('-');
        frame = Some(if h.ends_with("yl") || h.ends_with("ylene") || h.ends_with("ylidene") || h.ends_with([')', ']', '}']) { centre(h, k)? } else { suffixed(head, k)? });
        if on_amide.is_none() {
            c.on.push(OPEN.to_string());
        }
        c
    } else {
        let parent = unit.strip_suffix("phosphonate").filter(|h| {
            let t = h.trim_end_matches('-');
            k == 1 && (["ane", "ene", "yne", "ine", "ole"].iter().any(|e| t.ends_with(e)) || t.trim_end_matches(|c: char| c.is_ascii_digit() || c == '′').len() < t.len())
        });
        match parent {
            Some(h) => {
                frame = Some(suffixed(h, 1)?);
                let mut c = core("phosphonate")?;
                c.on.push(OPEN.to_string());
                c
            }
            None => core(&unit)?,
        }
    };
    let framed = frame.is_some();
    // "ethyl phenylphosphinic acid": an acid named as one has its groups on phosphorus.
    let mut c = c;
    if acid && k == 1 && !framed {
        let room = if unit.contains("phosphin") { 2 } else if unit.contains("phosphon") { 1 } else { 0 };
        while c.on.len() < room && !words.is_empty() && !unit.contains("amid") {
            let gs = groups(bare(words[0]), Some(1))?;
            c.on.extend(gs);
            words.remove(0);
        }
        if c.on.len() > room && room > 0 && !unit.contains("id") {
            return None;
        }
    }
    // ("diethylphosphonic acid" has a group too many: only an ester can do without its space. But
    // "diethylphosphoric acid" is the half ester: its phosphorus atom has no place for a group.)
    if acid && !c.esters.is_empty() && !unit.contains("amid") && !of_phosphoric(&unit) && !crate::smallacids::off() {
        return None;
    }
    // A phosphonic acid has one group on phosphorus, a phosphinic acid two.
    let on_p = c.on.iter().filter(|g| g.as_str() != OPEN).count() + framed as usize;
    if unit.contains("phosphon") && on_p > 1 && !unit.contains("amid") && !unit.contains("id") || on_p > 4 {
        return None;
    }
    // The words before: a group with a free valence for each acid, and the groups of one.
    let mut linker: Option<String> = None;
    let mut esters: Vec<Ester> = c.esters.clone();
    for w in &words {
        let two = w.ends_with("diyl") || w.ends_with("ylene") || w.ends_with("triyl") || w.ends_with("ylidene") || multiplied(bare(w)).is_some_and(|m| !m.0.is_empty());
        if two && k == 1 && c.sites < 2 {
            return None;
        }
        if two && k > 1 && linker.is_none() && !framed {
            if let Some(c) = centre(w, k) {
                linker = Some(c);
                continue;
            }
        }
        let w = w.strip_prefix("mono").filter(|r| r.ends_with("yl") || r.ends_with(')')).unwrap_or(w);
        esters.extend(ester_word(if w.starts_with(['(', '[', '{']) { bare(w) } else { w })?);
    }
    if !esters.is_empty() && !within.is_empty() && !within.iter().all(|e| e.1.is_none()) {
        return None;
    }
    let taken = linker.is_some() as usize;
    let left = c.sites.checked_sub(taken + within.len())?;
    let filled = |es: &[Ester], open: bool| -> Option<String> {
        let mut es = es.to_vec();
        es.extend(within.iter().cloned());
        let have = es.len() + open as usize;
        if acid || full || mono {
            es.extend(std::iter::repeat_n((None, None), c.sites.checked_sub(have)?));
        }
        c.filled(&es, open)
    };
    // One acid.
    if k == 1 {
        if esters.is_empty() && within.is_empty() && !acid && !full && !framed {
            return None;
        }
        let p = filled(&esters, false)?;
        return match frame {
            Some(f) => framed_piece(&f, &[p]),
            None => Some(p),
        };
    }
    let each = if esters.is_empty() { vec![Vec::new(); k] } else { shared(&esters, k, left)? };
    let ps: Option<Vec<String>> = each.iter().map(|es| filled(es, taken == 1)).collect();
    let ps = ps?;
    if let Some(l) = linker {
        return hang(&l, &ps.iter().map(|p| format!("O({p})")).collect::<Vec<_>>());
    }
    if let Some(n) = on_amide {
        return hang(&frame?, &ps.iter().map(|p| format!("{n}({p})")).collect::<Vec<_>>());
    }
    framed_piece(&frame?, &ps)
}

/// How many branches the first atom of a piece of SMILES has.
fn groups_in(smi: &str) -> usize {
    let mut depth = 0i32;
    smi.chars().filter(|&c| {
        let opens = c == '(' && depth == 0;
        depth += i32::from(c == '(') - i32::from(c == ')');
        opens
    }).count()
}

/// The acids put on the atoms of the frame: each piece has its own open place, which the bond
/// to the frame fills.
fn framed_piece(frame: &str, ps: &[String]) -> Option<String> {
    let open = format!("({OPEN})");
    let ps: Vec<String> = ps.iter().map(|p| p.replacen(&open, "", 1)).collect();
    if ps.iter().any(|p| p.contains(OPEN)) {
        return None;
    }
    hang(frame, &ps)
}

/// Esters of diphosphoric acid with a group on every place, or one group and hydrogen atoms:
/// "tetraethyl pyrophosphate".
fn chain_ester(words: &[&str], last: &str) -> Option<String> {
    if !matches!(last, "diphosphate" | "pyrophosphate") {
        return None;
    }
    let mut es: Vec<Ester> = Vec::new();
    for w in words {
        es.extend(ester_word(bare(w))?);
    }
    // (All alike, or one group with the hydrogen atoms named.)
    let gs: Vec<&String> = es.iter().filter_map(|e| e.1.as_ref()).collect();
    if es.len() != 4 || !(gs.iter().all(|g| *g == gs[0]) && gs.len() == 4 || gs.len() == 1) {
        return None;
    }
    let one = |e: &Ester| e.1.as_ref().map_or("O".to_string(), |g| format!("O({g})"));
    Some(format!("P(=O)({})({})OP(=O)({})({})", one(&es[0]), one(&es[1]), one(&es[2]), one(&es[3])))
}

/// Phosphines and their oxides, sulfides and selenides by the groups on the phosphorus atom,
/// the groups in words of their own or not in enclosing marks: "methyl (diphenyl)phosphane",
/// "ethane-1,2-diylbis(diphenylphosphine oxide)".
fn phosphine(plain: &str) -> Option<String> {
    let mut words = split_words(plain);
    let on = |w: &str| [("oxide", "=O"), ("sulfide", "=S"), ("sulphide", "=S"), ("selenide", "=[Se]")].iter().find(|x| x.0 == w).map(|x| x.1);
    let many = |w: &str| ["di", "bis", "tri", "tris"].iter().find_map(|m| on(w.strip_prefix(m)?).map(|x| (x, if m.starts_with("di") || m.starts_with('b') { 2 } else { 3 })));
    let mut last = words.pop()?;
    // What the phosphorus atoms have besides their groups, and how many of them have it.
    let mut said = None;
    if let Some(x) = on(last).map(|x| (x, 1)).or_else(|| many(last)) {
        said = Some(x);
        last = words.pop()?;
    }
    let ends = |w: &str| ["phosphine", "phosphane"].iter().find_map(|e| w.strip_suffix(e)).map(str::to_string);
    let last = bare(last);
    let mut gs: Vec<String> = Vec::new();
    let add = |gs: &mut Vec<String>, t: &str, want: usize| -> Option<()> {
        gs.extend(groups(t.trim_matches('-'), Some(want))?);
        Some(())
    };
    if let Some((head, k, unit)) = multiplied(last).filter(|m| !m.0.is_empty()) {
        // "(…)bis(diphenylphosphine oxide)", "(…)bis(diphenylphosphine) dioxide" — and "oxide",
        // which is written for both.
        let mut inside = split_words(unit);
        // How many of the phosphorus atoms have the oxygen: all of them where it stands with
        // the word or has the multiplying prefix, otherwise one.
        let mut each = said;
        if let Some(x) = inside.last().and_then(|w| on(w)) {
            if said.is_some() {
                return None;
            }
            each = Some((x, k));
            inside.pop();
        } else if said.is_some_and(|s| s.1 > k) {
            return None;
        }
        let [word] = inside[..] else { return None };
        if !words.is_empty() {
            return None;
        }
        add(&mut gs, &ends(word)?, 2)?;
        if gs.len() != 2 {
            return None;
        }
        let ps: Vec<String> = (0..k).map(|i| format!("P{}({})({})", each.filter(|e| i < e.1).map(|x| format!("({})", x.0)).unwrap_or_default(), gs[0], gs[1])).collect();
        return hang(&centre(head, k)?, &ps);
    }
    let head = ends(last)?;
    for w in &words {
        // (A cation or another compound is no group.)
        if !w.ends_with(['l', ')', ']', '}']) {
            return None;
        }
        gs.extend(groups_of(bare(w)).or_else(|| groups(w, None))?);
    }
    if !head.is_empty() {
        let want = 3usize.checked_sub(gs.len())?;
        add(&mut gs, &head, want)?;
    }
    if gs.len() != 3 || said.is_some_and(|s| s.1 != 1) {
        return None;
    }
    Some(format!("P{}{}", said.map(|x| format!("({})", x.0)).unwrap_or_default(), gs.iter().map(|g| format!("({g})")).collect::<String>()))
}

/// The letter of the phosphorus atom beside the usual name of a natural compound, whose other
/// centres have their configuration without being written: "(Rp)-adenosine 5'-O-(1-thio-
/// triphosphate)", "adenosine 5'-[(Sp)-1-thiotriphosphate]", "Rp-cAMPS".
pub(crate) fn letter_alone(name: &str) -> Option<Doc> {
    if crate::smallacids::off() || !(name.contains("phosph") || name.contains("cAMPS")) || name.contains("ferrocen") || name.contains("phane-") {
        return None;
    }
    let mark = |r: &str| -> Option<(String, char)> {
        let front = [("Rp-", 'R'), ("Sp-", 'S'), ("RP-", 'R'), ("SP-", 'S')].into_iter().find(|m| r.starts_with(m.0)).map(|(m, c)| (r[m.len()..].to_string(), c));
        front.or_else(|| {
            [("(Rp)-", 'R'), ("(Sp)-", 'S'), ("(RP)-", 'R'), ("(SP)-", 'S'), ("(R\u{209a})-", 'R'), ("(S\u{209a})-", 'S')].into_iter().find(|m| r.contains(m.0)).map(|(m, c)| (r.replacen(m, "", 1), c))
        })
    };
    let (bare, letter) = mark(name.trim())?;
    if mark(&bare).is_some() || !crate::iupac::letters_stated(&bare).is_empty() {
        return None;
    }
    let usual = || crate::usualnames::compound(&bare.to_lowercase().replace('\u{2032}', "'")).and_then(|n| crate::formats::parse_smiles(n.strip_prefix("smi:")?).ok());
    let d = crate::names::name_to_structure(&bare).or_else(usual)?;
    // (Where the name says all there is, the letter is read with the others.)
    if crate::cip::descriptors(&d).centres.values().all(|c| *c == crate::cip::UNDEFINED) {
        return None;
    }
    let mut found: Vec<Doc> = Vec::new();
    let mut centres = 0;
    for a in (0..d.atoms.len()).filter(|&a| d.atoms[a].el == 15) {
        let at = |t: &Doc| crate::cip::descriptors(t).centres.get(&a).copied().filter(|c| *c != crate::cip::UNDEFINED);
        if at(&d).is_some() {
            return None;
        }
        let ways: Vec<(Option<char>, Doc)> = crate::iupac::both_at(&d, a).into_iter().map(|t| (at(&t), t)).collect();
        centres += usize::from(ways.iter().any(|w| w.0.is_some()));
        found.extend(ways.into_iter().filter(|w| w.0.map(crate::cip::usual) == Some(letter)).map(|w| w.1));
    }
    (centres == 1 && found.len() == 1).then(|| found.remove(0))
}

/// "(Rp)-", "(Sₚ,2R)-": the letter of a phosphorus centre as many authors write it, without
/// its mark. (On a ferrocene or a cyclophane that says something else, planar chirality.)
pub(crate) fn centre_letters(name: &str) -> Option<String> {
    if !name.contains("phosph") || name.contains("ferrocen") || name.contains("phane-") || name.contains("cyclophane") {
        return None;
    }
    let mut out = name.to_string();
    for (a, b) in [("Rp", "R"), ("Sp", "S"), ("RP", "R"), ("SP", "S"), ("R\u{209a}", "R"), ("S\u{209a}", "S")] {
        for (o, c) in [("(", ")-"), ("(", ","), (",", ")-"), (",", ",")] {
            out = out.replace(&format!("{o}{a}{c}"), &format!("{o}{b}{c}"));
        }
    }
    (out != name).then_some(out)
}

/// The spellings of papers in the words the readers know: "α-hydroxybenzylphosphonate",
/// "(dimethylphosphono)acetate", "phenanthren-9-yldiphenylphosphine", "…propyl]-phosphonate",
/// "bis(4-cyanophenyl)phosphate".
pub(crate) fn spelled(s: &str) -> String {
    let mut s = alpha_places(s);
    if !s.contains("phosph") {
        return s;
    }
    // "O,O′-diethyl dithiophosphate": the phosphorodithioic acid, by an older name.
    for (a, b) in [("dithiophosphate", "phosphorodithioate"), ("trithiophosphate", "phosphorotrithioate"), ("dithiophosphoric", "phosphorodithioic")] {
        if let Some(k) = s.find(a).filter(|&k| k == 0 || s[..k].ends_with([' ', ')'])) {
            s = format!("{}{b}{}", s[..k].replace("o,o'-", "o,o-").replace("o,o′-", "o,o-").replace("s,s'-", "s,s-").replace("s,s′-", "s,s-"), &s[k + a.len()..]);
        }
    }
    for (a, b) in [("dihydrogenphosphate", "dihydrogen phosphate"), ("hydrogenphosphate", "hydrogen phosphate")] {
        if !s.contains("dihydrogen phosphate") {
            s = s.replace(a, b);
        }
    }
    // "1,3-diphenylbenzophosphole oxide": the ring's phosphorus is its atom 1.
    for (a, b) in [("benzophosphole oxide", "1-benzophosphole 1-oxide"), ("benzophosphole sulfide", "1-benzophosphole 1-sulfide")] {
        if let Some(h) = s.strip_suffix(a).filter(|h| !h.ends_with("di") && !h.ends_with(|c: char| c.is_ascii_digit() || matches!(c, '-' | ']'))) {
            s = format!("{h}-{b}").trim_start_matches('-').to_string();
        }
    }
    for (a, b) in [("phosphonio", "phosphaniumyl"), ("phosphaneyl", "phosphanyl"), ("phosphonicacid", "phosphonic acid"), ("phosphor-amid", "phosphoramid"), ("phosphate ester", "phosphate")] {
        // (Not "phosphonioc…": the prefix ends there.)
        let mut from = 0;
        while let Some(k) = s[from..].find(a).map(|k| k + from) {
            from = k + a.len();
            if a == "phosphonio" && s[from..].starts_with(|c: char| c.is_ascii_lowercase()) && !["phenyl", "methyl", "ethyl", "propyl", "butyl", "benz", "acet", "alk"].iter().any(|w| s[from..].starts_with(w)) {
                continue;
            }
            s = format!("{}{b}{}", &s[..k], &s[from..]);
            from = k + b.len();
        }
    }
    // "bis(2-chloroethyl)phosphoramidic dichloride": the groups on the nitrogen atom.
    if s.ends_with("phosphoramidic dichloride") && (s.starts_with("di") || s.starts_with("bis(")) {
        s = format!("n,n-{s}");
    }
    // "2-phosphoniaspiro[4.5]dec-3-ene": the cation's ending in the place of the prefix.
    if let Some(k) = s.find("-phosphoniaspiro[") {
        let loc: String = s[..k].chars().rev().take_while(|c| c.is_ascii_digit()).collect::<Vec<_>>().into_iter().rev().collect();
        let end = s[k..].find(' ').map_or(s.len(), |e| k + e);
        if let Some(h) = s[k..end].strip_suffix('e').filter(|_| !loc.is_empty()) {
            s = format!("{}{}-{loc}-ium{}", &s[..k], h.replacen("phosphonia", "phospha", 1), &s[end..]);
        }
    }
    s = joined_acid(&all_oxides(&s));
    s = phosphono_esters(&s);
    s = three_esters(&s).unwrap_or(s);
    s = amino_methyl(&s);
    s = enclosed_first(&s);
    spaced_ester(&s)
}

/// "…propyl]-phosphonate" → "…propyl]phosphonate", "…phenyl) phosphinic amide": the acid's
/// word set apart from its groups by a hyphen or a space.
fn joined_acid(s: &str) -> String {
    let mut s = s.to_string();
    for w in ["phosphonate", "phosphonic", "phosphinate", "phosphinic", "phosphoramidate", "phosphoramidite", "phosphine", "phosphane", "phosphonium"] {
        let mut from = 0;
        while let Some(k) = s[from..].find(w).map(|k| k + from) {
            from = k + w.len();
            let Some(h) = s[..k].strip_suffix('-') else { continue };
            if h.ends_with([')', ']', '}']) || h.ends_with("yl") {
                s = format!("{h}{}", &s[k..]);
                from -= 1;
            }
        }
    }
    // "(4-azidobutyl) triphenyl phosphonium bromide": the cation's groups in words of their own.
    if let Some(k) = s.find(" phosphonium") {
        let words = split_words(&s[..k]).join("\u{1}");
        let parts: Vec<&str> = words.split('\u{1}').collect();
        if parts.iter().all(|w| w.ends_with("yl") || w.ends_with([')', ']', '}'])) {
            let joined: String = parts.iter().map(|w| if w.starts_with(['(', '[']) || w.chars().all(|c| c.is_ascii_lowercase()) { w.to_string() } else { format!("({w})") }).collect();
            s = format!("{joined}{}", &s[k + 1..]);
        }
    }
    for w in [" phosphinic amide", " phosphonic diamide", " phosphonic amide", " phosphinic chloride", " phosphonic dichloride"] {
        if let Some(k) = s.find(w).filter(|&k| s[..k].ends_with([')', ']']) || s[..k].ends_with("yl")) {
            s = format!("{}{}", &s[..k], &s[k + 1..]);
        }
    }
    s
}

/// "1,2-bis(diphenylphosphino)ethane dioxide" → "1,2-bis(diphenylphosphoryl)ethane": an oxide
/// of every phosphorus atom the name has.
fn all_oxides(s: &str) -> String {
    for (w, n) in [(" oxide", 1), (" monoxide", 1), (" dioxide", 2), (" trioxide", 3)] {
        let Some(h) = s.strip_suffix(w) else { continue };
        // (The multiplying prefixes before the groups say how many there are.)
        let count: usize = h
            .match_indices("phosphino")
            .map(|(k, _)| {
                let open = crate::readfix::top_start(&h[..k]);
                let front = h[..open].trim_end_matches(['(', '[', '{']);
                if front.ends_with("bis") { 2 } else if front.ends_with("tris") { 3 } else { 1 }
            })
            .sum();
        let other = ["phosphane", "phosphine", "phosphol", "phosphor", "pyridine", "quinoline"].iter().any(|x| h.contains(x));
        if count == n && !other && !h.contains(' ') {
            return h.replace("phosphino", "phosphoryl");
        }
    }
    s.to_string()
}

/// Where the group begins that ends at `end`: a run of letters or a whole in enclosing marks,
/// with the multiplying prefix before it.
fn group_start(s: &str, end: usize) -> usize {
    let mut i = crate::readfix::prefix_start(s, end);
    for w in ["tert-", "sec-", "n-", "iso-"] {
        if s[..i].ends_with(w) {
            i -= w.len();
            for m in ["di-", "tri-"] {
                if s[..i].ends_with(m) {
                    i -= m.len();
                }
            }
            break;
        }
    }
    i
}

/// "(dimethylphosphono)acetate" → "(bis(methyloxy)phosphoryl)acetate": groups written before
/// "phosphono" are those of its two acid groups.
fn phosphono_esters(s: &str) -> String {
    let mut s = s.to_string();
    let mut from = 0;
    while let Some(k) = s[from..].find("phosphono").map(|k| k + from) {
        from = k + 9;
        let g = group_start(&s, k);
        let text = s[g..k].to_string();
        let one = |m: &str| text.strip_prefix(m).filter(|r| r.ends_with("yl") || r.ends_with(')')).map(|r| bare(r.trim_start_matches('-')).to_string());
        let Some(group) = one("bis").or_else(|| one("di")) else { continue };
        let new = format!("bis(({group})oxy)phosphoryl");
        let tail = &s[k + 9..];
        // Part of a longer group: "dimethylphosphonomethoxy".
        let new = if tail.starts_with(|c: char| c.is_ascii_lowercase()) { format!("({new})") } else { new };
        let after = tail.to_string();
        s = format!("{}{new}{after}", &s[..g]);
        from = g + new.len();
    }
    s
}

/// "triethyl phosphonoacetate" → "ethyl (bis((ethyl)oxy)phosphoryl)acetate": all the acid
/// groups esterified alike, those of the phosphono group with the others.
fn three_esters(s: &str) -> Option<String> {
    let words = split_words(s);
    let [groups, acid] = words[..] else { return None };
    let k = acid.find("phosphono")?;
    let others = [("dioate", 2), ("dicarboxylate", 2), ("succinate", 2), ("malonate", 2), ("glutarate", 2), ("ate", 1)].iter().find(|w| acid.ends_with(w.0))?.1;
    let (group, mult) = match others {
        1 => (groups.strip_prefix("tris").or_else(|| groups.strip_prefix("tri"))?, ""),
        _ => (groups.strip_prefix("tetrakis").or_else(|| groups.strip_prefix("tetra"))?, "di"),
    };
    let group = bare(group);
    (acid.matches("phosphono").count() == 1).then(|| format!("{mult}{group} {}(bis(({group})oxy)phosphoryl){}", &acid[..k], &acid[k + 9..]))
}

/// "n-phenylamino(2-thienyl)methylphosphonate" → "[(phenylamino)(2-thienyl)methyl]
/// phosphonate": the amine's own letter, and the three groups on one carbon atom.
fn amino_methyl(s: &str) -> String {
    let words = split_words(s);
    let Some(last) = words.last().filter(|_| !s.ends_with(' ')) else { return s.to_string() };
    let Some(body) = last.strip_suffix("methylphosphonate") else { return s.to_string() };
    let Some(rest) = body.strip_prefix("n-") else { return s.to_string() };
    let Some(k) = crate::readwords::outside(rest, &["amino("]).filter(|&k| k > 0) else { return s.to_string() };
    let (aryl, other) = (&rest[..k], &rest[k + 5..]);
    let head = &s[..s.len() - last.len()];
    format!("{head}[({}amino){other}methyl]phosphonate", if aryl.ends_with(')') { aryl.to_string() } else { format!("({aryl})") })
}

/// "phenanthren-9-yldiphenylphosphine oxide" → "(phenanthren-9-yl)diphenylphosphine oxide",
/// "hydroxymethyl(octyl)phosphinate" → "(hydroxymethyl)(octyl)phosphinate".
fn enclosed_first(s: &str) -> String {
    let mut s = s.to_string();
    const AFTER: [&str; 7] = ["phosphonium", "phosphanium", "phosphine", "phosphane", "phosphaniumyl", "phosphinate", "phosphinic"];
    const SIMPLE: [&str; 12] = ["phenyl", "methyl", "ethyl", "propyl", "isopropyl", "butyl", "octyl", "hexyl", "cyclohexyl", "tolyl", "tert-butyl", "allyl"];
    for m in ["di", "tri"] {
        for g in SIMPLE {
            for p in AFTER {
                let w = format!("{m}{g}{p}");
                let mut from = 0;
                while let Some(k) = s[from..].find(&w).map(|k| k + from) {
                    from = k + w.len();
                    let t = crate::readfix::top_start(&s[..k]);
                    let part = s[t..k].trim_end_matches('-').to_string();
                    let plain = part.chars().all(|c| c.is_ascii_lowercase());
                    if part.is_empty() || !part.ends_with("yl") || bare(&part) != part || plain && SIMPLE.iter().chain(["benzyl", "vinyl", "ethynyl", "dodecyl", "decyl"].iter()).any(|x| *x == part) {
                        continue;
                    }
                    // (Several groups already: "(4-tolyl)methyldiphenyl…" is one, "(…)(…)" is read.)
                    let cut = level_end(&part, 0);
                    if cut != part.len() || part.starts_with("n-") {
                        continue;
                    }
                    s = format!("{}({part}){}", &s[..t], &s[k..]);
                    from = t + part.len() + 2 + w.len();
                }
            }
        }
    }
    // A substituted group in front of one in enclosing marks.
    for p in AFTER {
        let Some(k) = s.find(p) else { continue };
        let t = crate::readfix::top_start(&s[..k]);
        for lead in ["hydroxymethyl", "chloromethyl", "1-hydroxyethyl", "2-hydroxyethyl", "cyanomethyl"] {
            if s[t..k].starts_with(&format!("{lead}(")) {
                s = format!("{}({lead}){}", &s[..t], &s[t + lead.len()..]);
                break;
            }
        }
        // "1-hydroxy(phenyl)methyl(phenylcarbamoyl)phosphinic acid": the group on phosphorus
        // built on one carbon atom, whose locant says nothing.
        if let Some(r) = s[t..k].strip_prefix("1-hydroxy(").map(|r| t + (k - t - r.len())) {
            let close = level_end(&s, r);
            if s[close..].starts_with(")methyl(") {
                s = format!("{}(hydroxy({})methyl){}", &s[..t], &s[r..close], &s[close + 7..]);
            }
        }
        break;
    }
    s
}

/// "sodium bis(4-methylphenyl)phosphate" → "sodium bis(4-methylphenyl) phosphate": phosphoric
/// and phosphorous acid have no groups on their phosphorus atom, so the groups are an ester's.
fn spaced_ester(s: &str) -> String {
    let mut out: Vec<String> = Vec::new();
    for w in split_words(s) {
        let cut = ["phosphate", "phosphite", "diphosphate", "pyrophosphate", "triphosphate"].iter().filter_map(|a| w.strip_suffix(a)).min_by_key(|h| h.len());
        match cut.filter(|h| (h.ends_with("yl") || h.ends_with([')', ']', '}'])) && level_end(w, 0) == w.len()) {
            Some(h) => {
                out.push(h.to_string());
                out.push(w[h.len()..].to_string());
            }
            None => out.push(w.to_string()),
        }
    }
    out.join(" ")
}

/// "α-hydroxybenzyl" → "(hydroxy(phenyl)methyl)", "α,α-difluoro-4-methylbenzyl", "α-acetyloxy-
/// α-methyl-propyl" → "(1-acetyloxy-1-methylpropyl)": the atom next to what the group is on.
fn alpha_places(s: &str) -> String {
    let mut s = s.to_string();
    let mut from = 0;
    while let Some(k) = s[from..].find('α').map(|k| k + from) {
        from = k + 'α'.len_utf8();
        if !(k == 0 || s[..k].ends_with([' ', '(', '[', '{', '-'])) {
            continue;
        }
        let end = level_end(&s, k);
        let text = s[k..end].to_string();
        // The base: "benzyl", or an alkyl group at the end of the level or before the acid.
        let base = crate::readwords::outside(&text, &["benzyl"]).map(|b| (b, "benzyl")).or_else(|| {
            let stop = crate::readwords::outside(&text, &["phosphon", "phosphin"]).unwrap_or(text.len());
            ["ethyl", "propyl", "butyl", "pentyl", "hexyl"].iter().find_map(|w| text[..stop].strip_suffix(w).filter(|h| h.ends_with('-')).map(|h| (h.len(), *w)))
        });
        let Some((b, base)) = base else { continue };
        // The groups between, each with its locants.
        let mut alpha: Vec<String> = Vec::new();
        let mut ring: Vec<String> = Vec::new();
        let mut ok = true;
        let mut depth = 0i32;
        let mut cuts = vec![0];
        let b_text = text.as_bytes();
        for (i, c) in text[..b].char_indices() {
            match c {
                '(' | '[' | '{' => depth += 1,
                ')' | ']' | '}' => depth -= 1,
                '-' if depth == 0 && i + 1 < b && (b_text[i + 1].is_ascii_digit() || text[i + 1..].starts_with('α')) && i > 0 && (b_text[i - 1].is_ascii_lowercase() || b_text[i - 1] == b')') => cuts.push(i + 1),
                _ => {}
            }
        }
        cuts.push(b);
        for c in cuts.windows(2) {
            let piece = text[c[0]..c[1]].trim_end_matches('-');
            match piece.strip_prefix("α,α-").or_else(|| piece.strip_prefix("α-")) {
                Some(g) if g.len() > 3 => alpha.push(g.to_string()),
                Some(_) => ok = false,
                None if !piece.is_empty() => ring.push(piece.to_string()),
                None => {}
            }
        }
        if !ok || alpha.is_empty() {
            continue;
        }
        let new = if base == "benzyl" {
            let bracketed = |g: &String| if g.ends_with(')') || g.starts_with("di") { g.clone() } else { format!("({g})") };
            format!("({}({}phenyl)methyl)", alpha.iter().map(bracketed).collect::<String>(), ring.join("-"))
        } else {
            let all: Vec<String> = alpha.iter().map(|g| format!("1-{g}")).chain(ring).collect();
            format!("({}{base})", all.join("-"))
        };
        let new = if text.len() == b + base.len() && s[..k].ends_with(['(', '[', '{']) { new[1..new.len() - 1].to_string() } else { new };
        s = format!("{}{new}{}", &s[..k], &s[k + b + base.len()..]);
        from = k + new.len();
    }
    s
}

/// "hexakis(4-formylphenoxy)cyclotriphosphazene", "hexachlorocyclotriphosphazene": two groups
/// alike on every phosphorus atom of the ring of phosphorus and nitrogen atoms.
fn phosphazene(plain: &str) -> Option<String> {
    let h = plain.strip_suffix("phosphazene")?;
    let (h, n) = [("cyclotri", 3usize, ["hexakis", "hexa"]), ("cyclotetra", 4, ["octakis", "octa"])].iter().find_map(|(c, n, m)| {
        let h = h.strip_suffix(c)?;
        let h = h.strip_suffix('-').unwrap_or(h);
        m.iter().find_map(|m| h.strip_prefix(m)).map(|g| (g.trim_start_matches('-'), *n))
    })?;
    let gs = groups(bare(h), Some(1))?;
    let [g] = gs.as_slice() else { return None };
    let unit = format!("P({g})({g})");
    let ring = rings_moved("1", rings_moved(g, 0).1).0;
    Some(format!("P{ring}({g})({g})=N{}{unit}=N{ring}", format!("{unit}=N").repeat(n - 2)))
}
