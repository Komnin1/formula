//! Older ways to say where something is: the number after the word it belongs to ("butanol-1",
//! "2-methylbutene-2", "butyne-2-diol-1,4", "buten-2-oic acid"), as in many textbooks, and a
//! Greek letter for an atom of a chain ("β-phenylethylamine", "γ-chloropropyl").

/// The endings that a number may follow, the longer ones first.
const ENDINGS: [&str; 27] = [
    "disulfonic acid", "sulfonic acid", "dicarboxylic acid", "carboxylic acid", "tetraene", "triamine", "dithiol", "diamine", "triene", "trione", "triol", "tetrol", "trien", "diene", "diyne", "dione", "thiol",
    "amine", "dien", "diyn", "diol", "ene", "yne", "one", "en", "yn", "ol",
];

/// Parents with a usual name, whose number goes in front: "naphthol-1", "pyrrolidone-2".
const PARENTS: [&str; 11] = ["naphthol", "naphthylamine", "phenylenediamine", "pyridone", "pyrrolidone", "piperidone", "quinolone", "tetralone", "indanone", "anthrol", "benzoquinone"];

fn numbers(s: &str) -> bool {
    !s.is_empty() && s.split(',').all(|l| l.trim_end_matches(['\'', '′']).parse::<usize>().is_ok_and(|n| n > 0 && n < 100))
}

/// The word cut before its ending; the stem may be empty.
fn cut(word: &str) -> Option<(&str, &str)> {
    ENDINGS.iter().find_map(|e| word.strip_suffix(e).map(|stem| (stem, *e)))
}

/// "butanol-1" → "butan-1-ol", "butadiene-1,3" → "buta-1,3-diene", "butyne-2-diol-1,4" →
/// "but-2-yne-1,4-diol", "buten-2-oic acid" → "but-2-enoic acid", "4-chloronaphthol-1" →
/// "4-chloro-1-naphthol".
pub(crate) fn number_last(name: &str) -> Option<String> {
    let low = name.to_ascii_lowercase();
    // The parts between hyphens that are outside all marks.
    let (mut parts, mut from, mut depth) = (Vec::new(), 0, 0i32);
    for (k, c) in low.char_indices() {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            '-' if depth == 0 => {
                parts.push(&low[from..k]);
                from = k + 1;
            }
            _ => {}
        }
    }
    parts.push(&low[from..]);
    if parts.len() < 2 {
        return None;
    }
    // What may follow a double or triple bond and needs no number itself.
    let acid = |s: &str| ["oic acid", "oate", "amide", "enitrile", "oyl"].iter().any(|e| s.starts_with(e)) || s == "al";
    let mut out = String::new();
    let (mut moved, mut taken) = (false, false);
    let mut k = 0;
    while k < parts.len() {
        let word = parts[k];
        let after = parts.get(k + 2).copied();
        let place = parts.get(k + 1).copied().filter(|l| numbers(l));
        let last = place.is_some() && after.is_none();
        let unsaturated = |e: &str| e.ends_with("ene") || e.ends_with("en") || e.ends_with("yne") || e.ends_with("yn");
        let before_ending = after.is_some_and(|a| acid(a) || cut(a).is_some_and(|x| x.0.is_empty()) && parts.get(k + 3).is_some_and(|l| numbers(l)));
        // (In "but-2-en-1-ol" the ending has its number in front.)
        let own = k > 0 && numbers(parts[k - 1]) && !taken;
        let made = place.and_then(|l| {
            if last {
                if let Some(head) = PARENTS.iter().find_map(|p| word.strip_suffix(p)) {
                    let joint = if head.is_empty() || head.ends_with('-') { "" } else { "-" };
                    return Some(format!("{head}{joint}{l}-{}", &word[head.len()..]));
                }
            }
            let (stem, end) = cut(word)?;
            if stem.is_empty() && own || !(last || before_ending && unsaturated(end)) {
                return None;
            }
            let vowel = |s: &str| s.starts_with(['a', 'e', 'i', 'o', 'u', 'y']);
            // "butandiol" → "butane…diol", "butene…ol" → "buten…ol".
            let stem = if !vowel(end) && (stem.ends_with("an") || stem.ends_with("en") || stem.ends_with("in") || stem.ends_with("yn")) { format!("{stem}e") } else { stem.to_string() };
            let end = match (unsaturated(end), after) {
                (true, Some(a)) if vowel(a) => end.trim_end_matches('e').to_string(),
                (true, _) => format!("{}e", end.trim_end_matches('e')),
                _ => end.to_string(),
            };
            Some(format!("{stem}-{l}-{end}"))
        });
        let joint = |out: &str, word: &str, moved: bool| if out.is_empty() || moved && acid(word) { "" } else { "-" };
        match made {
            Some(new) => {
                let new = new.strip_prefix('-').map_or(new.clone(), str::to_string);
                out.push_str(joint(&out, word, taken));
                out.push_str(&new);
                moved = true;
                taken = true;
                k += 2;
            }
            None => {
                out.push_str(joint(&out, word, taken));
                out.push_str(word);
                taken = false;
                k += 1;
            }
        }
    }
    moved.then_some(out)
}

/// "β-phenylethylamine" → "(2-phenylethyl)amine", "bis(β-chloroethyl) ether", "α-phenylethyl
/// alcohol": α is the atom of the chain that is joined on.
pub(crate) fn greek_chain(word: &str) -> Option<String> {
    // (In "β-naphthyl" and "β-pyridyl" the letter may be meant for the ring.)
    const GROUPS: [&str; 13] = ["phenyl", "chloro", "bromo", "iodo", "fluoro", "hydroxy", "amino", "cyano", "methoxy", "ethoxy", "phenoxy", "mercapto", "nitro"];
    const CHAINS: [(&str, usize); 5] = [("ethyl", 2), ("propyl", 3), ("butyl", 4), ("pentyl", 5), ("hexyl", 6)];
    for (letter, n) in [('α', 1), ('β', 2), ('γ', 3), ('δ', 4), ('ε', 5)] {
        for (k, _) in word.match_indices(letter) {
            let before = &word[..k];
            let Some(rest) = word[k + letter.len_utf8()..].strip_prefix('-') else { continue };
            // (In "5-α-…" the letter says on which side of a ring something is.)
            if before.trim_end_matches('-').ends_with(|c: char| c.is_ascii_digit()) || before.ends_with(|c: char| c.is_alphanumeric() || c == ',') {
                continue;
            }
            let Some(chain) = GROUPS.iter().find_map(|g| rest.strip_prefix(g)) else { continue };
            let Some((name, long)) = CHAINS.iter().find(|c| chain.starts_with(c.0)) else { continue };
            let end = rest.len() - chain.len() + name.len();
            let after = &rest[end..];
            if n > *long || ["ene", "idene", "idyne"].iter().any(|e| after.starts_with(e)) {
                continue;
            }
            let group = format!("{n}-{}", &rest[..end]);
            let alone = after.is_empty() || after.starts_with([' ', ')', ']', '}']);
            return Some(if alone { format!("{before}{group}{after}") } else { format!("{before}({group}){after}") });
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn numbers_after_their_word_are_moved() {
        for (old, new) in [
            ("butanol-1", "butan-1-ol"),
            ("3-methylpentene-2", "3-methylpent-2-ene"),
            ("butadiene-1,3", "buta-1,3-diene"),
            ("pentandiol-1,5", "pentane-1,5-diol"),
            ("hexyne-3-diol-2,5", "hex-3-yne-2,5-diol"),
            ("penten-3-one-2", "pent-3-en-2-one"),
            ("cyclohexene-2-one-1", "cyclohex-2-en-1-one"),
            ("penten-4-oic acid", "pent-4-enoic acid"),
            ("4-chloronaphthol-1", "4-chloro-1-naphthol"),
            ("anthracenesulfonic acid-2", "anthracene-2-sulfonic acid"),
        ] {
            assert_eq!(number_last(old).as_deref(), Some(new), "{old}");
        }
        for modern in ["but-2-en-1-ol", "hexa-2,4-dien-1-ol", "18-crown-6", "hex-1-en-3-yne", "2-(2-methoxyethoxy)ethan-1-ol", "pent-3-en-2-one", "but-2-enoic acid", "hexane-2,5-dione"] {
            assert_eq!(number_last(modern), None, "{modern}");
        }
    }

    #[test]
    fn greek_letters_count_the_atoms_of_a_chain() {
        for (old, new) in [("β-phenylethylamine", "(2-phenylethyl)amine"), ("bis(β-chloroethyl)amine", "bis(2-chloroethyl)amine"), ("γ-bromopropyl", "3-bromopropyl"), ("α-phenylethyl", "1-phenylethyl")] {
            assert_eq!(greek_chain(old).as_deref(), Some(new), "{old}");
        }
        for other in ["β-alanine", "γ-chloroethyl", "β-phenylethylidene", "5-α-chloroethyl", "β-pyridylethylamine", "β-naphthylethyl"] {
            assert_eq!(greek_chain(other), None, "{other}");
        }
    }
}
