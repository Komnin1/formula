//! Nucleosides, nucleotides and glycerophospholipids by the names built on their usual ones:
//! "5′-O-tritylthymidine", "2-chloroadenosine 5′-monophosphate", "7-deaza-2′-deoxyguanosine",
//! "1,2-dimyristoyl-sn-glycero-3-phosphocholine". The parts are written into the structure of
//! the parent as SMILES. Tried only for a name that is not read as it stands.

use crate::doc::Doc;
use crate::formats;
use crate::phosphorus::{bare, on_oxygen, rings_moved, OPEN};
use crate::readwords::groups_of;

/// What the parts of a name have put on the nucleoside so far.
#[derive(Default)]
struct Parts {
    /// The sugar's carbon atoms 2′, 3′ and 5′ (by those numbers): what is on them in place of
    /// the hydroxy group; no entry is the hydroxy group itself.
    sugar: std::collections::BTreeMap<u8, String>,
    deoxy: std::collections::BTreeSet<u8>,
    /// Groups on the atoms of the base, by its numbering.
    ring: std::collections::BTreeMap<u8, String>,
    /// Groups on the amino group (or on the oxygen atom) at a place of the base.
    amine: Vec<(u8, String)>,
    oxygen: std::collections::BTreeMap<u8, String>,
    /// Ring atoms that are carbon or nitrogen in place of the usual one.
    deaza: std::collections::BTreeSet<u8>,
    aza: std::collections::BTreeSet<u8>,
    /// Carbonyl groups with sulfur, and one the base has besides its own.
    thio: std::collections::BTreeSet<u8>,
    oxo: std::collections::BTreeSet<u8>,
}

/// One locant: the atom's letter where it has one ("n6", "o6", "5′-o"), its number, and whether
/// it is one of the sugar.
#[derive(Clone, Copy, PartialEq, Debug)]
struct Place {
    letter: Option<char>,
    number: u8,
    sugar: bool,
}

fn place(t: &str) -> Option<Place> {
    let (letter, rest) = match t.chars().next()? {
        c @ ('n' | 'o' | 'c') => (Some(c), &t[1..]),
        _ => (None, t),
    };
    let (rest, sugar) = match rest.strip_suffix('′') {
        Some(r) => (r, true),
        None => (rest, false),
    };
    let number: u8 = rest.parse().ok()?;
    (1..=9).contains(&number).then_some(Place { letter, number, sugar })
}

/// `s` cut into its parts, each a list of places and what is there: "2′,3′,5′-tri-o-acetyl-8-
/// bromo" → ([2′,3′,5′], "tri-o-acetyl"), ([8], "bromo").
fn parts(s: &str) -> Option<Vec<(Vec<Place>, String)>> {
    let list = |t: &str| -> Option<(Vec<Place>, usize)> {
        let k = t.find('-')?;
        let ps: Option<Vec<Place>> = t[..k].split(',').map(|x| place(x.trim())).collect();
        Some((ps?, k + 1))
    };
    let mut out: Vec<(Vec<Place>, String)> = Vec::new();
    let mut i = 0;
    let mut depth = 0i32;
    while i < s.len() {
        let c = s[i..].chars().next()?;
        if depth == 0 && (i == 0 || s.as_bytes()[i - 1] == b'-') {
            if let Some((ps, n)) = list(&s[i..]) {
                out.push((ps, String::new()));
                i += n;
                continue;
            }
        }
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            _ => {}
        }
        out.last_mut()?.1.push(c);
        i += c.len_utf8();
    }
    for p in &mut out {
        p.1 = p.1.trim_matches(['-', ' ']).to_string();
        if p.1.is_empty() {
            return None;
        }
    }
    Some(out)
}

/// The group a word names, as SMILES from its free valence, protecting groups by their usual
/// short names too.
fn group(t: &str) -> Option<String> {
    let t = t.trim();
    let inner = bare(t);
    const SHORT: &[(&str, &str)] = &[
        ("dimethoxytrityl", "C(c1ccccc1)(c1ccc(OC)cc1)c1ccc(OC)cc1"),
        ("4,4′-dimethoxytrityl", "C(c1ccccc1)(c1ccc(OC)cc1)c1ccc(OC)cc1"),
        ("4,4′dimethoxytrityl", "C(c1ccccc1)(c1ccc(OC)cc1)c1ccc(OC)cc1"),
        ("dmt", "C(c1ccccc1)(c1ccc(OC)cc1)c1ccc(OC)cc1"),
        ("monomethoxytrityl", "C(c1ccccc1)(c1ccccc1)c1ccc(OC)cc1"),
        ("4-methoxytrityl", "C(c1ccccc1)(c1ccccc1)c1ccc(OC)cc1"),
        ("cyanoethyl", "CCC#N"),
        ("phospho", "P(=O)(O)O"),
        ("phosphono", "P(=O)(O)O"),
        ("tbdms", "[Si](C)(C)C(C)(C)C"),
        ("tbs", "[Si](C)(C)C(C)(C)C"),
    ];
    if let Some(x) = SHORT.iter().find(|x| x.0 == inner.replace(' ', "")) {
        return Some(x.1.to_string());
    }
    let gs = groups_of(inner).or_else(|| groups_of(t))?;
    match gs.as_slice() {
        [g] => Some(g.clone()),
        _ => None,
    }
}

impl Parts {
    /// Puts one part of the name on.
    fn add(&mut self, at: &[Place], what: &str) -> Option<()> {
        // "tri-o-acetyl", "o-(…)", "n-acetyl": the letter after the number.
        let mut text = what;
        let many = ["", "", "di", "tri", "tetra"].get(at.len()).copied().unwrap_or("");
        if at.len() > 1 {
            text = text.strip_prefix(["", "", "bis", "tris", "tetrakis"][at.len().min(4)]).or_else(|| text.strip_prefix(many)).unwrap_or(text);
            text = text.trim_start_matches('-');
        }
        let mut letter = None;
        for l in ['o', 'n', 'c'] {
            if let Some(r) = text.strip_prefix(l).and_then(|r| r.strip_prefix('-')) {
                letter = Some(l);
                text = r;
                break;
            }
        }
        for p in at {
            let l = p.letter.or(letter);
            match (p.sugar, text) {
                (true, "deoxy") => {
                    if !matches!(p.number, 2 | 3 | 5) {
                        return None;
                    }
                    self.deoxy.insert(p.number);
                }
                (true, _) => {
                    if !matches!(p.number, 2 | 3 | 5) || self.sugar.contains_key(&p.number) {
                        return None;
                    }
                    let g = group(text)?;
                    // A silyl or trityl group without the letter is on the oxygen atom.
                    let on_oxygen = l == Some('o') || l.is_none() && (g.starts_with("[Si]") || g.starts_with("P(") || g.starts_with("C(c1ccccc1)"));
                    let x = match l {
                        Some('n') => format!("N({g})"),
                        _ if on_oxygen => format!("O({g})"),
                        _ => {
                            // ("2′-fluorouridine" has no "deoxy", and means the same.)
                            self.deoxy.insert(p.number);
                            g
                        }
                    };
                    if on_oxygen && self.deoxy.contains(&p.number) {
                        return None;
                    }
                    self.sugar.insert(p.number, x);
                }
                (false, "deaza") => drop(self.deaza.insert(p.number)),
                (false, "aza") => drop(self.aza.insert(p.number)),
                (false, "thio") => drop(self.thio.insert(p.number)),
                (false, "oxo") => drop(self.oxo.insert(p.number)),
                // (Said with "8-oxo".)
                (false, "hydro") if at.iter().map(|p| p.number).eq([7, 8]) => {}
                (false, _) => match l {
                    Some('n') => self.amine.push((p.number, group(text)?)),
                    Some('o') => {
                        self.oxygen.insert(p.number, group(text)?);
                    }
                    _ => {
                        if self.ring.insert(p.number, group(text)?).is_some() {
                            return None;
                        }
                    }
                },
            }
        }
        Some(())
    }

    /// The groups on the amino group at `n`, as SMILES of that group.
    fn amino(&self, n: u8) -> String {
        format!("N{}", self.amine.iter().filter(|a| a.0 == n).map(|a| format!("({})", a.1)).collect::<String>())
    }

    /// The base with the place of the sugar open; none for a part the base has no place for.
    fn base(&self, stem: &str) -> Option<String> {
        let on = |n: u8| self.ring.get(&n).map(|g| format!("({g})")).unwrap_or_default();
        let x = |n: u8| if self.thio.contains(&n) { "S" } else { "O" };
        let purine = matches!(stem, "adenosine" | "guanosine" | "inosine" | "xanthosine");
        // What the base can carry at all.
        let ring: &[u8] = match stem {
            "adenosine" | "inosine" => &[2, 7, 8],
            "guanosine" | "xanthosine" => &[7, 8],
            "pseudouridine" => &[],
            _ => &[5, 6],
        };
        let amines: &[u8] = match stem {
            "adenosine" => &[6],
            "guanosine" => &[1, 2],
            "inosine" => &[1],
            "cytidine" => &[4],
            "uridine" => &[3],
            _ => &[],
        };
        let thio: &[u8] = match stem {
            "guanosine" | "inosine" => &[6],
            "uridine" => &[2, 4],
            "cytidine" => &[2],
            _ => &[],
        };
        let carbon7 = self.deaza.contains(&7);
        if self.ring.keys().any(|k| !ring.contains(k))
            || self.amine.iter().any(|a| !amines.contains(&a.0))
            || self.thio.iter().any(|k| !thio.contains(k))
            || self.oxo.iter().any(|&k| !(purine && k == 8))
            || self.oxygen.keys().any(|&k| !(k == 6 && matches!(stem, "guanosine" | "inosine")))
            || self.deaza.iter().any(|&k| !(purine && k == 7))
            || self.aza.iter().any(|&k| !(purine && k == 8 && carbon7))
            || self.ring.contains_key(&7) && !carbon7 && stem != "guanosine"
            || (self.oxo.contains(&8) || self.aza.contains(&8)) && self.ring.contains_key(&8)
        {
            return None;
        }
        if purine {
            // Atoms 7 and 8 of the five-membered ring. (A group on nitrogen 7 of guanosine is
            // that of the cation.)
            let seven = match (carbon7, self.ring.get(&7)) {
                (true, g) => format!("c{}", g.map(|g| format!("({g})")).unwrap_or_default()),
                (false, Some(g)) => format!("[n+]({g})"),
                (false, None) if self.oxo.contains(&8) => "[nH]".to_string(),
                (false, None) => "n".to_string(),
            };
            let eight = if self.oxo.contains(&8) { "c(=O)".to_string() } else if self.aza.contains(&8) { "n".to_string() } else { format!("c{}", on(8)) };
            let five = format!("{seven}{eight}nβ{OPEN}");
            let one = |n: u8| self.amine.iter().find(|a| a.0 == n).map_or("[nH]".to_string(), |a| format!("n({})", a.1));
            return Some(match stem {
                "adenosine" => format!("{}cαnc{}ncβcα{five}", self.amino(6), on(2)),
                "guanosine" | "inosine" => {
                    let two = if stem == "guanosine" { format!("({})", self.amino(2)) } else { on(2) };
                    match self.oxygen.get(&6) {
                        Some(g) => format!("O({g})cαnc{two}ncβcα{five}"),
                        None => format!("{}=cα{}c{two}ncβcα{five}", x(6), one(1)),
                    }
                }
                _ => format!("O=cα[nH]c(=O)[nH]cβcα{five}"),
            });
        }
        Some(match stem {
            "cytidine" => format!("{}cαnc(={})n({OPEN})c{}cα{}", self.amino(4), x(2), on(6), on(5)),
            "pseudouridine" => format!("O=cα[nH]c(=O)[nH]ccα{OPEN}"),
            _ => {
                let three = self.amine.iter().find(|a| a.0 == 3).map_or("[nH]".to_string(), |a| format!("n({})", a.1));
                format!("{}=cα{three}c(={})n({OPEN})c{}cα{}", x(4), x(2), on(6), on(5))
            }
        })
    }

    /// The sugar from its atom 1′.
    fn sugar(&self) -> String {
        let on = |n: u8| -> Option<String> {
            match (self.sugar.get(&n), self.deoxy.contains(&n)) {
                (Some(x), _) => Some(x.clone()),
                (None, true) => None,
                (None, false) => Some("O".to_string()),
            }
        };
        let five = on(5).map(|x| format!("({x})")).unwrap_or_default();
        let three = on(3).map_or("C".to_string(), |x| format!("[C@@H]({x})"));
        let two = on(2).map_or("Cγ".to_string(), |x| format!("[C@H]γ{x}"));
        format!("[C@@H]γO[C@H](C{five}){three}{two}")
    }
}

/// "3-thiotriphosphate" in the usual names of nucleotides: the number is that of the phosphorus
/// atom, and the third is the atom 5 of the chain. SMILES from the first of them. (A larger number
/// is the chain's, and so are the numbers of a name that says its hydrogen atoms.)
fn by_atoms(acid: &str) -> Option<String> {
    let (h, n) = [("diphosphate", 2), ("triphosphate", 3), ("tetraphosphate", 4), ("pentaphosphate", 5)].iter().rev().find_map(|(w, n)| acid.strip_suffix(w).map(|h| (h, *n)))?;
    let (at, group) = h.split_once('-')?;
    let at = at.split(',').map(|l| l.parse::<usize>().ok().filter(|&k| (1..=n).contains(&k))).collect::<Option<Vec<_>>>()?;
    let group = match at.len() {
        1 => group,
        2 => group.strip_prefix("di")?,
        _ => return None,
    };
    let (double, single) = match group {
        "thio" => ("=S", "S"),
        "seleno" => ("=[Se]", "[SeH]"),
        "fluoro" => ("", "F"),
        "chloro" => ("", "Cl"),
        "bromo" => ("", "Br"),
        "azido" => ("", "N=[N+]=[N-]"),
        "amino" | "amido" => ("", "N"),
        _ => return None,
    };
    let mut out = String::new();
    for i in 1..=n {
        let here = at.iter().filter(|&&k| k == i).count();
        let first = if here > 0 && !double.is_empty() { double } else { "=O" };
        let left = here - usize::from(first == double);
        let mut free = vec!["O"; 1 + usize::from(i == n)];
        for x in 0..left {
            *free.get_mut(x)? = single;
        }
        out.push_str(if i > 1 { "OP" } else { "P" });
        out.push_str(&format!("({first})"));
        out.extend(free.iter().map(|f| format!("({f})")));
    }
    Some(out)
}

/// The structure a lower-cased name built on a nucleoside or on glycerophosphoric acid stands
/// for.
pub(crate) fn structure(plain: &str) -> Option<Doc> {
    let smi = nucleotide(plain).or_else(|| phospholipid(plain)).or_else(|| glyceride(plain))?;
    formats::parse_smiles(&smi).ok()
}

fn nucleotide(plain: &str) -> Option<String> {
    const STEMS: [&str; 8] = ["pseudouridine", "adenosine", "guanosine", "xanthosine", "cytidine", "thymidine", "uridine", "inosine"];
    let (k, stem) = STEMS.iter().filter_map(|s| crate::readwords::outside(plain, &[s]).map(|k| (k, *s))).min_by_key(|x| x.0)?;
    let (head, tail) = (&plain[..k], &plain[k + stem.len()..]);
    // "n 6-methyladenosine", "5-fluoro cytidine", "6-n-acetyl…", "2′- deoxy".
    let mut h = head.trim().to_string();
    for l in ["n ", "o "] {
        if h.starts_with(l) && h[2..].starts_with(|c: char| c.is_ascii_digit()) {
            h.remove(1);
        }
    }
    let h = h.replace("- ", "-").replace(" -", "-").replace(", ", ",").replace("′o-", "′-o-");
    let mut p = Parts::default();
    if stem == "thymidine" {
        p.deoxy.insert(2);
        p.ring.insert(5, "C".to_string());
    }
    if !h.is_empty() {
        let mut left = h.trim_end_matches('-').to_string();
        // "deoxyadenosine" by itself is the 2′ compound.
        for (w, at) in [("dideoxy", vec![2, 3]), ("deoxy", vec![2])] {
            if left == w {
                p.deoxy.extend(at);
                left.clear();
            }
        }
        if !left.is_empty() {
            for (at, what) in parts(&left)? {
                // "6-n-acetyl", "4-n-benzoyl": the amino group of that place.
                p.add(&at, &what)?;
            }
        }
    }
    // What is written after the parent: the acid on an oxygen atom. (A salt of it is read with
    // the salts, which ask for the acid here.)
    let tail = tail.trim().trim_start_matches('-').trim();
    let is_place = |w: &str| w.split_once('-').is_some_and(|(l, _)| l.split(',').all(|x| place(x).is_some()));
    let mut tails = crate::phosphorus::split_words(tail);
    // ("5′-acetate 3′-(trihydrogen diphosphate)": each acid with its place.)
    if tails.len() < 2 || !tails.iter().all(|w| is_place(w)) {
        tails = vec![tail];
    }
    for tail in tails.into_iter().filter(|t| !t.is_empty()) {
        let (at, acid) = match tail.split_once('-').and_then(|(l, r)| Some((l.split(',').map(place).collect::<Option<Vec<_>>>()?, r))) {
            Some((at, r)) => (at, r),
            // "adenosine triphosphate": on 5′.
            None => (vec![Place { letter: None, number: 5, sugar: true }], tail),
        };
        let acid = acid.strip_prefix("o-").unwrap_or(acid);
        // ("tetrahydrogen triphosphate": all the acid's groups are said, P-106.2.)
        let on = |acid: &str| {
            let simple = [("acetate", "C(C)=O"), ("benzoate", "C(=O)c1ccccc1")].iter().find(|a| a.0 == acid && !crate::smallacids::off()).map(|a| a.1.to_string());
            let acid = crate::phosphorus::bare(acid);
            simple.or_else(|| on_oxygen(acid)).or_else(|| by_atoms(acid).filter(|_| !crate::smallacids::off())).or_else(|| crate::polyesters::on_oxygen(acid))
        };
        let fragments: Vec<String> = if at.len() == 1 {
            vec![on(acid)?]
        } else {
            // "3′,5′-diacetate", "3′,5′-bisphosphate".
            let one = match acid {
                "diacetate" | "triacetate" => "C(C)=O".to_string(),
                "dibenzoate" | "tribenzoate" => "C(=O)c1ccccc1".to_string(),
                "diphosphate" | "bisphosphate" | "bis(phosphate)" => "P(=O)(O)O".to_string(),
                // "3′,5′-bis(dihydrogen phosphate)".
                _ => on(acid.strip_prefix(*["", "", "bis", "tris"].get(at.len())?).filter(|a| crate::phosphorus::bare(a) != *a)?)?,
            };
            vec![one; at.len()]
        };
        for (a, f) in at.iter().zip(fragments) {
            if !a.sugar || !matches!(a.number, 2 | 3 | 5) || p.sugar.contains_key(&a.number) || p.deoxy.contains(&a.number) {
                return None;
            }
            p.sugar.insert(a.number, format!("O({f})"));
        }
    }
    assembled(&p, stem)
}

/// SMILES of a nucleoside with all its groups.
fn assembled(p: &Parts, stem: &str) -> Option<String> {
    let base = p.base(if stem == "thymidine" { "uridine" } else { stem })?;
    let mut smi = base.replace(&format!("({OPEN})"), OPEN).replace(OPEN, &format!("({})", p.sugar()));
    // The rings of the parent have numbers of their own, which none of the groups uses.
    let most = rings_moved(&smi, 0).1;
    for (k, letter) in ['α', 'β', 'γ'].into_iter().enumerate() {
        smi = smi.replace(letter, &rings_moved(&(k + 1).to_string(), most).0);
    }
    Some(smi)
}

/// The abbreviations of nucleotides and their analogues, "dGMP", "ddCTP", "ATPγS", "AMP-PNP", and
/// the names of the analogues, "adenosine 5'-[γ-thio]triphosphate", "guanosine 5'-[β,γ-imido]-
/// triphosphate", with the nuclide of one phosphorus or sulfur atom: "[γ-32P]ATP". (Not "TMP",
/// "TDP" and "TTP", which have other meanings.)
pub(crate) fn abbreviated(name: &str) -> Option<Doc> {
    if crate::smallacids::off() || name.len() > 90 || name.contains(' ') && !name.contains("phosph") {
        return None;
    }
    let mut t = name.trim().replace('\u{2032}', "'");
    for (word, letter) in [("alpha", "α"), ("beta", "β"), ("gamma", "γ"), ("Alpha", "α"), ("Beta", "β"), ("Gamma", "γ")] {
        t = t.replace(word, letter);
    }
    let greek = |c: char| "αβγδ".chars().position(|g| g == c);
    // "[γ-32P]", "[α-³⁵S]", "[35S]" before the sulfur atom's own place.
    let mut nuclide: Option<(Option<usize>, u16, char)> = None;
    if let Some((open, close)) = t.find('[').and_then(|o| Some((o, o + t[o..].find(']')?))) {
        let inner: String = t[open + 1..close].chars().filter(|c| !"()".contains(*c)).map(|c| "⁰¹²³⁴⁵⁶⁷⁸⁹".chars().position(|u| u == c).map_or(c, |k| (b'0' + k as u8) as char)).collect();
        let (at, rest) = match inner.chars().next().and_then(greek) {
            Some(k) => (Some(k), inner.chars().skip(1).collect::<String>().trim_start_matches('-').to_string()),
            None => (None, inner),
        };
        let mass = rest.trim_end_matches(['P', 'S']);
        if let (Some(el), Ok(m @ (32 | 33 | 35))) = (rest.chars().last().filter(|c| matches!(c, 'P' | 'S') && rest.len() == mass.len() + 1), mass.parse::<u16>()) {
            nuclide = Some((at, m, el));
            t = format!("{}{}", &t[..open], t[close + 1..].trim_start_matches(['-', ' ']));
        }
    }
    let n_of = |w: &str| ["mono", "di", "tri", "tetra"].iter().position(|m| *m == w).map(|k| k + 1);
    // The nucleoside, the hydroxy groups it lacks, and how the acid is said.
    let (deoxy, stem, n, said): (Vec<u8>, &str, usize, String) = if !t.contains("phosph") {
        let (head, less) = t.strip_prefix("dd").map(|r| (r, vec![2, 3])).or_else(|| t.strip_prefix('d').map(|r| (r, vec![2]))).unwrap_or((&t, Vec::new()));
        // "α,β-methylene-ATP"
        let (front, head) = head.rsplit_once("ene-").map(|(f, h)| (format!("{f}ene"), h)).or_else(|| head.rsplit_once("imido-").map(|(f, h)| (format!("{f}imido"), h))).unwrap_or((String::new(), head));
        const LETTERS: [(char, &str); 7] = [('A', "adenosine"), ('G', "guanosine"), ('C', "cytidine"), ('U', "uridine"), ('T', "thymidine"), ('I', "inosine"), ('X', "xanthosine")];
        let stem = LETTERS.iter().find(|l| head.starts_with(l.0))?.1;
        if stem == "thymidine" && less.is_empty() {
            return None;
        }
        let mut rest = head[1..].to_string();
        for (short, long) in [("ppNHp", "TP(β,γ-imido)"), ("ppCH2p", "TP(β,γ-methylene)"), ("ppCp", "TP(β,γ-methylene)"), ("pCpp", "TP(α,β-methylene)"), ("MP-PNP", "TP(β,γ-imido)"), ("MPPNP", "TP(β,γ-imido)"), ("MP-PCP", "TP(β,γ-methylene)"), ("MPPCP", "TP(β,γ-methylene)"), ("MP-CPP", "TP(α,β-methylene)"), ("MPCPP", "TP(α,β-methylene)"), ("MP-CP", "DP(α,β-methylene)"), ("MPCP", "DP(α,β-methylene)")] {
            if rest == short {
                rest = long.to_string();
            }
        }
        let n = ["MP", "DP", "TP"].iter().position(|w| rest.starts_with(w))? + 1;
        let mut said = rest[2..].trim_matches(['-', '(', ')', '[', ']']).to_string();
        if let Some(g) = said.strip_suffix('S').map(|g| g.trim_end_matches('-').to_string()).filter(|g| g.chars().count() == 1) {
            said = format!("{g}-thio");
        }
        if !front.is_empty() {
            if !said.is_empty() {
                return None;
            }
            said = front;
        }
        (less, stem, n, said)
    } else {
        let low = t.to_lowercase();
        let (head, tail) = if let Some(r) = low.strip_suffix(" imidodiphosphate") { (r.to_string(), "β,γ-imidotriphosphate".to_string()) } else {
            let k = low.find(" 5'-").or_else(|| low.find("-5'-"))?;
            (low[..k].to_string(), low[k + 4..].to_string())
        };
        let (less, stem) = [("2',3'-dideoxy", vec![2, 3]), ("dideoxy", vec![2, 3]), ("2'-deoxy", vec![2]), ("deoxy", vec![2])].into_iter().find_map(|(w, l)| head.strip_prefix(w).map(|r| (l, r.to_string()))).unwrap_or((Vec::new(), head.clone()));
        let stem = ["adenosine", "guanosine", "cytidine", "uridine", "thymidine", "inosine", "xanthosine"].into_iter().find(|s| *s == stem || matches!((stem.as_str(), *s), ("adenylyl", "adenosine") | ("guanylyl", "guanosine")))?;
        let bare: String = tail.strip_prefix("o-").unwrap_or(&tail).chars().filter(|c| !"()[]{}".contains(*c)).collect();
        let word = bare.strip_suffix("phosphate")?;
        let (m, n) = ["mono", "di", "tri", "tetra"].iter().find_map(|m| Some((word.strip_suffix(m)?, n_of(m)?))).or((word == "o-" || word.is_empty()).then_some(("", 1)))?;
        (less, stem, n, m.trim_end_matches('-').to_string())
    };
    // What stands in the chain: "γ-thio", "β,γ-imido".
    let (mut links, mut sulfur) = (vec!["O"; n], None);
    if !said.is_empty() {
        let (at, what) = said.split_once('-')?;
        // ("3-thiotriphosphate": the number is that of the phosphorus atom, as the letters are.)
        let place = |c: char| greek(c).or_else(|| c.to_digit(10).and_then(|k| (k as usize).checked_sub(1)));
        let at: Vec<usize> = at.split(',').map(|g| g.chars().next().and_then(place).filter(|&k| k < n && g.chars().count() == 1)).collect::<Option<_>>()?;
        match (&at[..], what) {
            ([k], "thio") => sulfur = Some(*k),
            ([a, b], "imido" | "imino") if b - a.min(b) == 1 => links[*b] = "N",
            ([a, b], "methylene" | "methyleno") if b - a.min(b) == 1 => links[*b] = "C",
            _ => return None,
        }
    } else if nuclide.is_none() && t.contains("phosph") {
        return None;
    }
    let mut on_p = None;
    match nuclide {
        Some((at, m, 'P')) => on_p = Some((at.or((n == 1).then_some(0)).filter(|&k| k < n)?, m)),
        // ("[α-35S]dATP": the sulfur atom is said with its nuclide.)
        Some((at, 35, 'S')) => sulfur = Some(at.or(sulfur).filter(|&k| k < n && sulfur.is_none_or(|s| s == k))?),
        Some(_) => return None,
        None => {}
    }
    let mut acid = String::new();
    for (i, link) in links.iter().enumerate() {
        let p = on_p.filter(|x| x.0 == i).map_or("P".to_string(), |x| format!("[{}P]", x.1));
        let double = match (sulfur == Some(i), nuclide) {
            (true, Some((_, 35, _))) => "=[35S]",
            (true, _) => "=S",
            _ => "=O",
        };
        acid.push_str(&format!("{}{p}({double})(O)", if i > 0 { link } else { "" }));
    }
    let mut p = Parts::default();
    p.deoxy.extend(deoxy);
    if stem == "thymidine" {
        p.deoxy.insert(2);
        p.ring.insert(5, "C".to_string());
    }
    p.sugar.insert(5, format!("O({acid}O)"));
    formats::parse_smiles(&assembled(&p, stem)?).ok()
}

/// A group on an oxygen atom of glycerol, `None` inside where the word says a hydroxy group.
fn on_glycerol(t: &str) -> Option<Option<String>> {
    let t = t.trim_matches('-');
    let t = t.strip_prefix("o-").unwrap_or(t);
    if matches!(t, "hydroxy" | "lyso") {
        return Some(None);
    }
    const ACIDS: &[(&str, &str)] = &[
        ("palmitoyl", "C(=O)CCCCCCCCCCCCCCC"),
        ("stearoyl", "C(=O)CCCCCCCCCCCCCCCCC"),
        ("myristoyl", "C(=O)CCCCCCCCCCCCC"),
        ("lauroyl", "C(=O)CCCCCCCCCCC"),
        ("oleoyl", "C(=O)CCCCCCC/C=C\\CCCCCCCC"),
        ("linoleoyl", "C(=O)CCCCCCC/C=C\\C/C=C\\CCCCC"),
        ("linolenoyl", "C(=O)CCCCCCC/C=C\\C/C=C\\C/C=C\\CC"),
        ("arachidonoyl", "C(=O)CCC/C=C\\C/C=C\\C/C=C\\C/C=C\\CCCCC"),
        ("docosahexaenoyl", "C(=O)CC/C=C\\C/C=C\\C/C=C\\C/C=C\\C/C=C\\C/C=C\\CC"),
        ("palmitoleoyl", "C(=O)CCCCCCC/C=C\\CCCCCC"),
        ("veratroyl", "C(=O)c1ccc(OC)c(OC)c1"),
    ];
    if let Some(x) = ACIDS.iter().find(|x| x.0 == t) {
        return Some(Some(x.1.to_string()));
    }
    group(t).filter(|g| g.starts_with('C') || g.starts_with('c')).map(Some)
}

/// "1,2-dipalmitoyl-sn-glycerol", "1-palmitoyl-2-oleoyl-3-stearoylglycerol", "2-oleoylglycerol",
/// "trioleoylglycerol".
fn glyceride(plain: &str) -> Option<String> {
    if crate::smallacids::off() {
        return None;
    }
    let head = plain.strip_suffix("glycerol")?;
    let (head, sn) = match head.strip_suffix("-sn-") {
        Some(h) => (h, true),
        None => (head.strip_suffix("-rac-").unwrap_or(head).trim_end_matches('-'), false),
    };
    let mut rest = head.strip_prefix("rac-").unwrap_or(head);
    let mut on: [Option<String>; 3] = [None, None, None];
    if let Some(r) = rest.strip_prefix("tri") {
        let g = on_glycerol(r)??;
        on = [Some(g.clone()), Some(g.clone()), Some(g)];
        rest = "";
    } else if !rest.starts_with(['1', '2', '3']) {
        return None;
    }
    let mut taken = [false; 3];
    while !rest.is_empty() {
        let (at, text) = rest.split_once('-')?;
        let at: Vec<usize> = at.split(',').map(|n| ["1", "2", "3"].iter().position(|x| *x == n)).collect::<Option<_>>()?;
        // The next group begins with the number of its place.
        let next = (1..=3).filter_map(|n| [format!("-{n}-"), format!("-{n},")].iter().filter_map(|w| crate::readwords::outside(text, &[w.as_str()])).min()).min();
        let (word, after) = next.map_or((text, ""), |j| (&text[..j], &text[j + 1..]));
        let word = match at.len() {
            1 => word.strip_prefix("mono").unwrap_or(word),
            2 => word.strip_prefix("bis").or_else(|| word.strip_prefix("di"))?,
            _ => word.strip_prefix("tris").or_else(|| word.strip_prefix("tri"))?,
        };
        let g = on_glycerol(word)?;
        for &k in &at {
            if std::mem::replace(&mut taken[k], true) {
                return None;
            }
            on[k] = g.clone();
        }
        rest = after;
    }
    if on.iter().all(|g| g.is_none()) {
        return None;
    }
    let o = |g: &Option<String>| g.as_ref().map_or("O".to_string(), |g| format!("O({g})"));
    let centre = if sn { "[C@H]" } else { "C" };
    Some(format!("{}C{centre}(C{}){}", o(&on[0]), o(&on[2]), o(&on[1])))
}

/// "1-palmitoyl-2-oleoyl-sn-glycero-3-phosphocholine", "sn-glycero-3-phosphoethanolamine".
fn phospholipid(plain: &str) -> Option<String> {
    let k = plain.rfind("glycero-3-phosph")?;
    let end = match &plain[k + 16..] {
        "ocholine" => "([O-])OCC[N+](C)(C)C",
        "oethanolamine" => "([O-])OCC[NH3+]",
        "oserine" | "o-l-serine" => "([O-])OC[C@H]([NH3+])C(=O)[O-]",
        "oglycerol" | "o-(1′-rac-glycerol)" => "(O)OCC(O)CO",
        "oric acid" | "ate" | "atidic acid" => "(O)O",
        _ => return None,
    };
    let head = &plain[..k];
    let (head, sn) = match head.strip_suffix("sn-") {
        Some(h) => (h, true),
        None => (head, false),
    };
    let head = head.trim_end_matches('-');
    let mut on: [Option<String>; 2] = [None, None];
    // The groups with their places: "1,2-dipalmitoyl", "1-o-hexadecyl-2-acetyl".
    let acyl = on_glycerol;
    if let Some(r) = head.strip_prefix("1,2-") {
        let r = r.strip_prefix("bis").or_else(|| r.strip_prefix("di"))?;
        let g = acyl(r)?;
        on = [g.clone(), g];
    } else if !head.is_empty() {
        let r = head.strip_prefix("1-");
        let (a, b) = match r {
            Some(r) => match crate::readwords::outside(r, &["-2-"]) {
                Some(j) => (Some(&r[..j]), Some(&r[j + 3..])),
                None => (Some(r), None),
            },
            None => (None, Some(head.strip_prefix("2-")?)),
        };
        if let Some(a) = a {
            on[0] = acyl(a)?;
        }
        if let Some(b) = b {
            on[1] = acyl(b)?;
        }
    }
    let o = |g: &Option<String>| g.as_ref().map_or("O".to_string(), |g| format!("O({g})"));
    let centre = if sn { "[C@H]" } else { "C" };
    Some(format!("{}C{centre}(COP(=O){end}){}", o(&on[0]), o(&on[1])))
}
