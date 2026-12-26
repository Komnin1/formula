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

/// The structure a lower-cased name built on a nucleoside or on glycerophosphoric acid stands
/// for.
pub(crate) fn structure(plain: &str) -> Option<Doc> {
    let smi = nucleotide(plain).or_else(|| phospholipid(plain))?;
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
    if !tail.is_empty() {
        let (at, acid) = match tail.split_once('-').and_then(|(l, r)| Some((l.split(',').map(place).collect::<Option<Vec<_>>>()?, r))) {
            Some((at, r)) => (at, r),
            // "adenosine triphosphate": on 5′.
            None => (vec![Place { letter: None, number: 5, sugar: true }], tail),
        };
        let acid = acid.strip_prefix("o-").unwrap_or(acid);
        let fragments: Vec<String> = if at.len() == 1 {
            vec![on_oxygen(acid)?]
        } else {
            // "3′,5′-diacetate", "3′,5′-bisphosphate".
            let one = match acid {
                "diacetate" | "triacetate" => "C(C)=O".to_string(),
                "dibenzoate" | "tribenzoate" => "C(=O)c1ccccc1".to_string(),
                "diphosphate" | "bisphosphate" | "bis(phosphate)" => "P(=O)(O)O".to_string(),
                _ => return None,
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
    let base = p.base(if stem == "thymidine" { "uridine" } else { stem })?;
    let mut smi = base.replace(&format!("({OPEN})"), OPEN).replace(OPEN, &format!("({})", p.sugar()));
    // The rings of the parent have numbers of their own, which none of the groups uses.
    let most = rings_moved(&smi, 0).1;
    for (k, letter) in ['α', 'β', 'γ'].into_iter().enumerate() {
        smi = smi.replace(letter, &rings_moved(&(k + 1).to_string(), most).0);
    }
    Some(smi)
}

/// "1-palmitoyl-2-oleoyl-sn-glycero-3-phosphocholine", "sn-glycero-3-phosphoethanolamine".
fn phospholipid(plain: &str) -> Option<String> {
    let k = plain.rfind("glycero-3-phospho")?;
    let end = match &plain[k + 17..] {
        "choline" => "([O-])OCC[N+](C)(C)C",
        "ethanolamine" => "([O-])OCC[NH3+]",
        "serine" | "-l-serine" => "([O-])OC[C@H]([NH3+])C(=O)[O-]",
        "glycerol" => "(O)OCC(O)CO",
        "ric acid" | "phate" | "ate" => "(O)O",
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
    let acyl = |t: &str| -> Option<Option<String>> {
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
            ("palmitoleoyl", "C(=O)CCCCCCC/C=C\\CCCCCC"),
            ("veratroyl", "C(=O)c1ccc(OC)c(OC)c1"),
        ];
        if let Some(x) = ACIDS.iter().find(|x| x.0 == t) {
            return Some(Some(x.1.to_string()));
        }
        group(t).filter(|g| g.starts_with('C') || g.starts_with('c')).map(Some)
    };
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
