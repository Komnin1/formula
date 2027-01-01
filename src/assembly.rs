//! Ring assemblies: two identical ring systems joined by a single bond, named with the prefix
//! "bi" before the name of the component ("1,1′-biphenyl", "2,2′-bipyridine", "1,2′-binaphthalene",
//! "1,1′-bi(cyclopropane)"), each component numbered its own way, one plain and one primed, with
//! the lowest locants the junction can take (P-28.1, P-28.2.1).
//!
//! The rings are identical where their atoms are: they may differ in hydrogen (P-28.7). Such an
//! assembly is the fully unsaturated one with hydro prefixes ("1,2,3,4,5,6-hexahydro-2,2′-
//! bipyridine", P-31.2.3.3.5, P-54.3), or, for carbon rings without a benzene ring among them,
//! the saturated one with endings ("[1,1′-bi(cyclohexane)]-1,2′-diene", P-31.1.7).

use crate::doc::Doc;
use crate::hetero::{locant_key, Template};
use std::collections::HashMap;
use std::sync::Mutex;

thread_local! {
    /// Set while a group is being named by putting it on a host molecule, where an assembly
    /// parent would swallow the host's own name ("4-phenylbenzoic acid" is the name wanted
    /// there, not "[1,1′-biphenyl]-4-carboxylic acid").
    static OFF: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Names the structure with no ring assembly taken as a parent.
pub(crate) fn without<T>(f: impl FnOnce() -> T) -> T {
    let was = OFF.with(|o| o.replace(true));
    let out = f();
    OFF.with(|o| o.set(was));
    out
}

/// One component of an assembly, weighed on its own.
pub(crate) struct Part {
    pub name: String,
    pub locs: Vec<String>,
    pub maps: Vec<Vec<usize>>,
    /// No double bonds of its own, so the assembly takes no hydro prefixes either.
    pub saturated: bool,
    /// Named as the hydrocarbon ring, its heteroatoms cited by 'a' prefixes in front of the
    /// assembly's name (P-28.4).
    replaced: bool,
    /// Taken as the fully unsaturated ring whatever hydrogen the drawing gives it: the assembly
    /// has to account for the hydrogen itself, by indicated hydrogen (P-28.2.3) and hydro prefixes.
    mancude: bool,
}

impl Part {
    /// Whether the assembly's double bonds are endings of its name.
    fn endings(&self) -> bool {
        self.saturated && (self.replaced || self.name.starts_with("cyclo") || self.name.contains("cyclo[") || self.name.contains("spiro["))
    }
}

/// The 'a' prefixes of an assembly's heteroatoms, in the order of the elements' seniority, each
/// with its locants: "3′-oxa-2-thia-", "5,6′-diaza-" (P-28.4.2).
pub(crate) fn a_text(els: &[u8], locants: &[String]) -> Option<String> {
    let table = crate::spirofused::HETERO;
    let mut hs: Vec<(usize, u32, &str)> = Vec::new();
    for (k, &e) in els.iter().enumerate() {
        if e != 6 {
            hs.push((table.iter().position(|h| h.0 == e)?, locant_key(&locants[k]), locants[k].as_str()));
        }
    }
    hs.sort();
    let mut out = String::new();
    let mut k = 0;
    while k < hs.len() {
        let group: Vec<&str> = hs.iter().filter(|h| h.0 == hs[k].0).map(|h| h.2).collect();
        out += &format!("{}-{}{}-", group.join(","), crate::rules::MULT.get(group.len())?, table[hs[k].0].1);
        k += group.len();
    }
    Some(out)
}

/// The template and the numberings for an assembly of two ring systems joined at `ja`–`jb`, by
/// a single bond or a double one ("1,1′-bi(cyclopentylidene)", P-28.2.2). `a` and `b` are the
/// two systems' atoms, and the bonds come from the document itself.
pub(crate) fn name_system(d: &Doc, a: &[usize], b: &[usize], ja: usize, jb: usize) -> Option<(&'static Template, Vec<Vec<usize>>)> {
    name_system_as(d, a, b, ja, jb, true)
}

/// A number of the second component, whose own numbers are `locs`. The prime stands after the
/// number and before a letter: "3′a" (P-28.2.3). A metallocene has a 1′ of its own, and the
/// second one goes on from there: "1,1″-biferrocene", with a 1‴.
fn second_number(l: &str, locs: &[String]) -> String {
    if locs.iter().any(|x| x.contains('′')) {
        return if l.contains('′') { l.replace('′', "‴") } else { format!("{l}″") };
    }
    let k = l.find(|c: char| !c.is_ascii_digit()).unwrap_or(l.len());
    format!("{}′{}", &l[..k], &l[k..])
}

/// `strict`: the drawing's own hydrogens have to be the ones the name states. The reader builds
/// its template from two rings drawn any way, and asks without.
fn name_system_as(d: &Doc, a: &[usize], b: &[usize], ja: usize, jb: usize, strict: bool) -> Option<(&'static Template, Vec<Vec<usize>>)> {
    if a.len() != b.len() || a.len() < 3 || a.len() > LARGEST || OFF.with(|o| o.get()) {
        return None;
    }
    let dbl = d.find_bond(ja, jb).is_some_and(|k| d.bonds[k].order == 2);
    // The components must be the same ring system, which is what makes this an assembly.
    let both = parts(d, &[a, b], dbl, strict)?;
    let [pa, pb] = &both[..] else { return None };
    let (name_a, locs_a) = (&pa.name, &pa.locs);
    // The junction takes the lowest locant each component's own numbering allows, and the one
    // with the lower of the two is the component written without primes.
    let junction = |maps: &[Vec<usize>], j: usize| -> Option<String> {
        maps.iter().filter_map(|m| m.iter().position(|&x| x == j).map(|k| locs_a[k].clone())).min_by_key(|l| locant_key(l))
    };
    let la = junction(&pa.maps, ja)?;
    let lb = junction(&pb.maps, jb)?;
    let swap = locant_key(&lb) < locant_key(&la);
    let (lf, ls) = if swap { (lb, la) } else { (la, lb) };
    let (jf, js) = if swap { (jb, ja) } else { (ja, jb) };
    let (mf, ms) = if swap { (&pb.maps, &pa.maps) } else { (&pa.maps, &pb.maps) };
    // "biphenyl" is the retained name of the assembly of two benzene rings (P-28.2.1); the
    // others take the name of the parent hydride, in parentheses where it could be read as a
    // von Baeyer name or carries locants of its own. Joined by a double bond the components
    // are "ylidene" groups: "bi(cyclopentylidene)", "bi(bicyclo[2.2.1]heptanylidene)",
    // "bifuranylidene".
    // ("2,2′-bi-3,1,5-benzoxadiarsepine", "3,3′-bipyrano[3,2-e][1,4]dioxepine", "5,5′-bi-1,2-oxazole",
    // but "2,2′-bi(bicyclo[2.2.2]octane)".)
    let enclosed = name_a.contains("cyclo[") || name_a.starts_with("cyclo") && !name_a.contains('[') || name_a.contains("spiro") || dbl && (name_a.contains('[') || name_a.contains('-'));
    let word = if dbl {
        let base = match name_a.strip_suffix("ane").filter(|_| name_a.starts_with("cyclo")) {
            Some(x) => x,
            None => name_a.strip_suffix('e').unwrap_or(name_a),
        };
        if enclosed { format!("({}ylidene)", base) } else { format!("{}ylidene", base) }
    } else if name_a == "benzene" {
        "phenyl".to_string()
    } else if enclosed {
        format!("({})", name_a)
    } else if name_a.starts_with(|c: char| c.is_ascii_digit()) {
        format!("-{}", name_a)
    } else {
        name_a.clone()
    };
    let n = locs_a.len();
    let primed = |l: &str| second_number(l, locs_a);
    let most = if locs_a.iter().any(|l| l.contains('′')) { 800 } else { 48 };
    let locants: Vec<String> = locs_a.iter().cloned().chain(locs_a.iter().map(|l| primed(l))).collect();
    // Every numbering the junction locants allow: the first component's atoms in its numbering
    // order, then the second's with primed locants. Where both junctions take the same locant
    // either component may be the primed one.
    let at = |m: &[usize], j: usize, l: &str| m.iter().position(|&x| x == j).is_some_and(|k| locs_a[k] == l);
    let mut cands: Vec<Vec<usize>> = Vec::new();
    let mut pairs: Vec<(&Vec<Vec<usize>>, usize, &Vec<Vec<usize>>, usize)> = vec![(mf, jf, ms, js)];
    if lf == ls {
        pairs.push((ms, js, mf, jf));
    }
    for (m0s, j0, m1s, j1) in pairs {
        for m0 in m0s.iter().filter(|m| at(m, j0, &lf)) {
            for m1 in m1s.iter().filter(|m| at(m, j1, &ls)) {
                let whole: Vec<usize> = m0.iter().chain(m1.iter()).copied().collect();
                if !cands.contains(&whole) && cands.len() < most.max(400) {
                    cands.push(whole);
                }
            }
        }
    }
    let replaced = pa.replaced || pb.replaced;
    let maps: Vec<Vec<usize>> = if replaced { low_heteroatoms(d, cands, &locants) } else { cands }.into_iter().take(most).collect();
    let whole = maps.first()?.clone();
    // The template: the atoms in that order, each component's own bonds and the junction.
    let els: Vec<u8> = whole.iter().map(|&i| d.atoms[i].el).collect();
    let mut bonds: Vec<(u8, u8)> = Vec::new();
    for off in [0, n] {
        let order = &whole[off..off + n];
        for (x, &i) in order.iter().enumerate() {
            for (y, &j) in order.iter().enumerate() {
                if x < y && d.find_bond(i, j).is_some() {
                    bonds.push(((off + x) as u8, (off + y) as u8));
                }
            }
        }
    }
    let inner: Vec<(usize, usize)> = bonds.iter().map(|&(x, y)| (x as usize, y as usize)).collect();
    let pf = whole.iter().position(|&x| x == ja)?;
    let ps = whole.iter().position(|&x| x == jb)?;
    let (pf, ps) = (pf.min(ps), pf.max(ps));
    bonds.push((pf as u8, ps as u8));
    let prefix = if replaced { a_text(&els, &locants)? } else { String::new() };
    let name = format!("{}{},{}-bi{}", prefix, lf, primed(&ls), word);
    // Indicated hydrogen is the assembly's own: the components are taken without theirs, the
    // double bonds are laid in with the junction where it is, and what stays saturated is
    // cited in front of the whole name ("6H,6′H-2,2′-bipyran", "1,1′-bipyrrole", P-28.2.3).
    let sat = pa.saturated;
    let tdeg = |k: usize| bonds.iter().filter(|b| b.0 as usize == k || b.1 as usize == k).count();
    let wants = |k: usize| crate::spirofused::needs_double(els[k], tdeg(k)) && !(dbl && (k == pf || k == ps));
    let indicated = if sat {
        0
    } else {
        let want: Vec<usize> = (0..2 * n).filter(|&k| wants(k)).collect();
        crate::spirofused::indicated_for(&want, &inner)?
    };
    let tpl = kept(&name, &els, &locants, bonds, sat, indicated, dbl.then_some((pf, ps)), pa.endings());
    Some((tpl, maps))
}

/// The numberings that give heteroatoms cited by 'a' prefixes the lowest locants the junctions
/// leave them, all together first and then in the order of the elements' seniority:
/// "3′-oxa-2-thia-…", the set 2,3′ being lower than 2′,3 (P-28.4.2).
fn low_heteroatoms(d: &Doc, ways: Vec<Vec<usize>>, locants: &[String]) -> Vec<Vec<usize>> {
    let rank = |e: u8| crate::spirofused::HETERO.iter().position(|h| h.0 == e).unwrap_or(99);
    let key = |w: &[usize]| -> (Vec<u32>, Vec<(usize, u32)>) {
        let mut hs: Vec<(usize, u32)> = w.iter().enumerate().filter(|&(_, &i)| d.atoms[i].el != 6).map(|(k, &i)| (rank(d.atoms[i].el), locant_key(&locants[k]))).collect();
        hs.sort();
        let mut set: Vec<u32> = hs.iter().map(|h| h.1).collect();
        set.sort();
        (set, hs)
    };
    let Some(best) = ways.iter().map(|w| key(w)).min() else { return ways };
    ways.into_iter().filter(|w| key(w) == best).collect()
}

/// The numerals of assemblies of three and more ring systems (P-14.2.3).
pub(crate) const NUMERALS: [&str; 11] = ["", "", "bi", "ter", "quater", "quinque", "sexi", "septi", "octi", "novi", "deci"];

/// Whether a ring system's name is that of an assembly, with its joint in front:
/// "2,2′-bi-1,3-dithiole", "1¹,2¹:2³,3¹-terphenyl".
pub(crate) fn is_assembly_name(name: &str) -> bool {
    let joint = name.trim_start_matches(|c: char| c.is_ascii_digit() || matches!(c, ',' | ':' | 'a' | 'b' | '\'' | '(' | ')') || "′″‴⁰¹²³⁴⁵⁶⁷⁸⁹".contains(c));
    let Some(rest) = joint.strip_prefix('-') else { return false };
    name[..name.len() - joint.len()].contains(',') && NUMERALS[2..].iter().any(|n| rest.strip_prefix(n).is_some_and(|t| !t.starts_with("cyclo") && !t.starts_with('s')))
}

/// A name that ends with an assembly, with the assembly in square brackets:
/// "5′-fluoro-6H,6′H-3,3′-bi-1,4-oxazin" as "5′-fluoro-6H,6′H-[3,3′-bi-1,4-oxazin]".
pub(crate) fn in_marks(name: &str) -> Option<String> {
    let in_joint = |c: char| c.is_ascii_digit() || matches!(c, ',' | ':' | '\'') || "′″‴⁰¹²³⁴⁵⁶⁷⁸⁹".contains(c);
    let at = NUMERALS[2..].iter().filter_map(|n| name.rfind(&format!("-{n}"))).max()?;
    let head = &name[..at];
    // (The letter of an atom of two rings belongs to the joint: "4a,4'a".)
    let from = head.char_indices().rev().take_while(|&(i, c)| in_joint(c) || matches!(c, 'a' | 'b') && head[..i].ends_with(in_joint)).last()?.0;
    let (front, tail) = name.split_at(from);
    let whole = tail.matches(['(', '[', '{']).count() == tail.matches([')', ']', '}']).count();
    let apart = front.is_empty() || front.ends_with(['-', ']', ')', '}']);
    (apart && whole && is_assembly_name(tail)).then(|| format!("{front}[{tail}]"))
}

/// The most atoms a ring system of an assembly has.
const LARGEST: usize = 60;

/// The longest assembly named: P-28.5 leaves those of more than six ring systems to phane
/// nomenclature in preferred names, and keeps these numerals for general ones.
pub(crate) const LONGEST: usize = 10;

/// A composite locant: the ring's number and, raised, the place in that ring (P-28.3.1).
fn composite(ring: usize, at: &str) -> Option<String> {
    let mut out = (ring + 1).to_string();
    for c in at.chars() {
        match c.to_digit(10) {
            Some(d) => out.push("⁰¹²³⁴⁵⁶⁷⁸⁹".chars().nth(d as usize)?),
            None => out.push(crate::hetero::SUP_LETTERS.iter().find(|x| x.0 == c)?.1),
        }
    }
    Some(out)
}

/// What makes two ring systems components of one assembly: the same ring system with the same
/// numbering, whatever hydrogen each of them holds.
pub(crate) fn kind_of(d: &Doc, atoms: &[usize]) -> Option<String> {
    if atoms.len() < 3 || atoms.len() > LARGEST || OFF.with(|o| o.get()) {
        return None;
    }
    let p = mancude_part(d, atoms).or_else(|| saturated_part(d, atoms)).or_else(|| component(d, atoms, false, true))?;
    // (A ring with an 'a' prefix goes by its hydrocarbon's name, P-28.4.2.)
    Some(format!("{}|{}|{}", p.name, p.locs.join(","), p.saturated))
}

/// Whether rings of this kind (`kind_of`) make assemblies that take their double bonds as
/// endings, the bonds from ring to ring among them: "[1¹,2¹:2⁴,3¹-tercyclohexan]-1¹(2¹)-ene"
/// (P-31.1.7.2).
pub(crate) fn may_join_double(kind: &str) -> bool {
    kind.starts_with("benzene|") || kind.starts_with("cyclo") || kind.contains("cyclo[") && !kind.contains("spiro[")
}

/// The rings of an assembly as one and the same parent hydride. Rings in one state keep the name
/// of that state: "1,1′-bi(cyclohexane)", "4,4′-bipiperidine". Where they differ the assembly is
/// that of the fully unsaturated ring: "1,2,3,4,5,6-hexahydro-2,2′-bipyridine" (P-54.3). Carbon
/// rings need a benzene ring among them for that, and are named on the saturated ring without
/// one; and a benzene ring with one cyclohexane ring is no assembly but "cyclohexylbenzene"
/// (P-31.2.3.3.5.1).
fn parts(d: &Doc, rings: &[&[usize]], dbl: bool, strict: bool) -> Option<Vec<Part>> {
    let same = |v: &[Part]| v.iter().all(|p| p.name == v[0].name && p.locs == v[0].locs && p.saturated == v[0].saturated);
    let own: Option<Vec<Part>> = rings.iter().map(|r| component(d, r, dbl, strict)).collect();
    if let Some(v) = own.filter(|v| same(v)) {
        return Some(v);
    }
    if !strict {
        return None;
    }
    let as_saturated = || rings.iter().map(|r| saturated_part(d, r)).collect::<Option<Vec<Part>>>().filter(|v| same(v));
    if rings.iter().all(|r| carbon_ring(&cut(d, r))) {
        let benzene = |r: &[usize]| r.len() == 6 && r.iter().all(|&i| unsaturated(d, r, i));
        let plain = |r: &[usize]| saturated(d, r);
        if dbl || !rings.iter().any(|r| benzene(r)) {
            return as_saturated();
        }
        if rings.len() == 2 && rings.iter().any(|r| plain(r)) {
            return None;
        }
        return rings.iter().map(|r| mancude_part(d, r)).collect();
    }
    rings.iter().map(|r| mancude_part(d, r)).collect::<Option<Vec<Part>>>().filter(|v| same(v)).or_else(as_saturated)
}

/// An unbranched assembly of three or more ring systems, with the key its junction locants are
/// compared by.
pub(crate) struct Chain {
    pub template: &'static Template,
    pub maps: Vec<Vec<usize>>,
    /// The junction locants: all together in ascending order, then as they are cited.
    pub key: (Vec<u32>, Vec<u32>),
}

/// The template and the numberings of ring systems joined in a row by single bonds: "1¹,2¹:2⁴,3¹-
/// terphenyl", "1²,2²:2⁶,3²-terpyridine" (P-28.3). `rings` in their order along the row, `joints`
/// the atoms each is joined to the next by.
pub(crate) fn name_chain(d: &Doc, rings: &[Vec<usize>], joints: &[(usize, usize)]) -> Option<Chain> {
    let k = rings.len();
    if k < 3 || k > LONGEST || joints.len() + 1 != k || OFF.with(|o| o.get()) {
        return None;
    }
    let parts = parts(d, &rings.iter().map(|r| &r[..]).collect::<Vec<_>>(), false, true)?;
    let first = &parts[0];
    // Joined by double bonds only as one of the assembly's own endings (P-31.1.7.2).
    if !first.endings() && joints.iter().any(|&(a, b)| d.find_bond(a, b).is_some_and(|k| d.bonds[k].order == 2)) {
        return None;
    }
    // (A benzene ring has no room for two others on one atom: 1,1-diphenylcyclohexane is no
    // terphenyl.)
    if first.name == "benzene" && joints.windows(2).any(|w| w[0].1 == w[1].0) {
        return None;
    }
    let (n, sat) = (first.locs.len(), first.saturated);
    let place = |m: &[usize], a: usize| m.iter().position(|&x| x == a).map(|p| locant_key(&first.locs[p]));
    // One direction along the row: for each ring the numberings that give its junctions the
    // lowest locants, together first and then in the order they are cited.
    let way = |back: bool| -> Option<((Vec<u32>, Vec<u32>), Vec<Vec<Vec<usize>>>)> {
        let order: Vec<usize> = if back { (0..k).rev().collect() } else { (0..k).collect() };
        let enter = |x: usize| -> Option<usize> {
            let r = order[x];
            (x > 0).then(|| if back { joints[r].0 } else { joints[r - 1].1 })
        };
        let leave = |x: usize| -> Option<usize> {
            let r = order[x];
            (x + 1 < k).then(|| if back { joints[r - 1].1 } else { joints[r].0 })
        };
        let (mut set, mut cited, mut maps) = (Vec::new(), Vec::new(), Vec::new());
        for x in 0..k {
            let at: Vec<usize> = enter(x).into_iter().chain(leave(x)).collect();
            let keyed: Vec<((Vec<u32>, Vec<u32>), &Vec<usize>)> = parts[order[x]]
                .maps
                .iter()
                .filter_map(|m| {
                    let c: Vec<u32> = at.iter().map(|&a| place(m, a)).collect::<Option<_>>()?;
                    let mut s = c.clone();
                    s.sort();
                    Some(((s, c), m))
                })
                .collect();
            let best = keyed.iter().map(|x| &x.0).min()?.clone();
            let mut mine: Vec<Vec<usize>> = Vec::new();
            for (key, m) in &keyed {
                if *key == best && !mine.contains(m) {
                    mine.push((*m).clone());
                }
            }
            // A ring with nothing on it but its neighbours reads the same whichever way round.
            let bare = |a: usize| {
                let own = &rings[order[x]];
                d.atoms[a].el == 6 && d.atoms[a].isotope == 0 && d.atoms[a].charge == 0 && (at.contains(&a) || d.neighbors(a).iter().all(|b| own.contains(b)))
            };
            if !sat && rings[order[x]].iter().all(|&a| bare(a) && (at.contains(&a) || unsaturated(d, &rings[order[x]], a))) {
                mine.truncate(1);
            }
            let ring = |v: &Vec<u32>| -> Vec<u32> { v.iter().map(|q| (x as u32 + 1) * 128 * 32 + q).collect() };
            set.extend(ring(&best.0));
            cited.extend(ring(&best.1));
            maps.push(mine);
        }
        Some(((set, cited), maps))
    };
    let (one, two) = (way(false)?, way(true)?);
    let key = one.0.clone().min(two.0.clone());
    let mut whole: Vec<Vec<usize>> = Vec::new();
    for (own, per_ring) in [one, two] {
        if own != key {
            continue;
        }
        let mut all: Vec<Vec<usize>> = vec![Vec::new()];
        for ring in &per_ring {
            all = all.iter().flat_map(|head| ring.iter().map(move |m| head.iter().chain(m.iter()).copied().collect::<Vec<usize>>())).take(256).collect();
        }
        for m in all {
            if !whole.contains(&m) {
                whole.push(m);
            }
        }
    }
    let locants: Vec<String> = (0..k).flat_map(|r| first.locs.iter().map(move |l| composite(r, l))).collect::<Option<_>>()?;
    let replaced = parts.iter().any(|p| p.replaced);
    if replaced {
        whole = low_heteroatoms(d, whole, &locants);
    }
    let lead = whole.first()?.clone();
    let mut links: Vec<(usize, usize)> = joints
        .iter()
        .map(|&(a, b)| {
            let (x, y) = (lead.iter().position(|&q| q == a)?, lead.iter().position(|&q| q == b)?);
            Some((x.min(y), x.max(y)))
        })
        .collect::<Option<_>>()?;
    links.sort();
    let junctions = links.iter().map(|&(x, y)| format!("{},{}", locants[x], locants[y])).collect::<Vec<_>>().join(":");
    let front = if replaced { a_text(&lead.iter().map(|&i| d.atoms[i].el).collect::<Vec<u8>>(), &locants)? } else { String::new() };
    let name = format!("{}{}-{}{}", front, junctions, NUMERALS[k], repeated(&first.name));
    let template = chain_template(d, &lead, n, &links, &name, &locants, sat, first.endings())?;
    Some(Chain { template, maps: whole, key })
}

/// Two rings of a branched assembly that has no longer row, in the form of `name_chain`.
pub(crate) fn name_pair(d: &Doc, a: &[usize], b: &[usize], ja: usize, jb: usize) -> Option<Chain> {
    let (template, maps) = name_system(d, a, b, ja, jb)?;
    let lead = maps.first()?;
    let mut key: Vec<u32> = [ja, jb].iter().map(|j| lead.iter().position(|x| x == j).map(|p| locant_key(template.atoms[p].1))).collect::<Option<_>>()?;
    key.sort();
    Some(Chain { template, maps, key: (key.clone(), key) })
}

/// The name of the ring as it follows the numeral: "phenyl" for benzene (P-28.3.2), "pyridine",
/// "cyclohexane", and in enclosing marks a name that begins with locants of its own.
fn repeated(name: &str) -> String {
    if name == "benzene" {
        "phenyl".to_string()
    } else if name.starts_with(|c: char| c.is_ascii_digit()) {
        format!("({name})")
    } else {
        name.to_string()
    }
}

/// The template of an assembly of three or more rings, its atoms in the order of `whole` (each
/// ring's `n` atoms together).
#[allow(clippy::too_many_arguments)]
fn chain_template(d: &Doc, whole: &[usize], n: usize, links: &[(usize, usize)], name: &str, locants: &[String], sat: bool, endings: bool) -> Option<&'static Template> {
    let els: Vec<u8> = whole.iter().map(|&i| d.atoms[i].el).collect();
    let mut inner: Vec<(usize, usize)> = Vec::new();
    for off in (0..whole.len()).step_by(n) {
        for x in off..off + n {
            for y in x + 1..off + n {
                if d.find_bond(whole[x], whole[y]).is_some() {
                    inner.push((x, y));
                }
            }
        }
    }
    let bonds: Vec<(u8, u8)> = inner.iter().chain(links).map(|&(x, y)| (x as u8, y as u8)).collect();
    let tdeg = |q: usize| bonds.iter().filter(|b| b.0 as usize == q || b.1 as usize == q).count();
    let wants = |q: usize| crate::spirofused::needs_double(els[q], tdeg(q));
    let indicated = if sat {
        0
    } else {
        // (Ring by ring: no double bond goes from one to the next.)
        let mut sum = 0;
        for off in (0..whole.len()).step_by(n) {
            let want: Vec<usize> = (off..off + n).filter(|&q| wants(q)).collect();
            let own: Vec<(usize, usize)> = inner.iter().copied().filter(|b| b.0 >= off && b.0 < off + n).collect();
            sum += crate::spirofused::indicated_for(&want, &own)?;
        }
        sum
    };
    Some(kept(name, &els, locants, bonds, sat, indicated, None, endings))
}

/// Whether the component ring has no double bonds of its own, so that the assembly takes no
/// hydro prefixes either ("1,1′-bi(cyclopropane)", "1,1′-bipiperidine").
pub(crate) fn saturated(d: &Doc, atoms: &[usize]) -> bool {
    !atoms.iter().any(|&i| {
        atoms.iter().any(|&j| {
            d.find_bond(i, j).is_some_and(|k| d.bonds[k].order > 1 || d.bonds[k].stereo == crate::doc::Stereo::Dashed)
        })
    })
}

/// Whether a ring atom has a double bond in its own ring system.
fn unsaturated(d: &Doc, ring: &[usize], i: usize) -> bool {
    ring.iter().any(|&j| d.find_bond(i, j).is_some_and(|k| d.bonds[k].order > 1 || d.bonds[k].stereo == crate::doc::Stereo::Dashed))
}

/// A ring system cut out of a drawing, its atoms in the order given here, so that numberings can
/// be read back to the drawing's own atoms.
fn cut(d: &Doc, atoms: &[usize]) -> Doc {
    let mut sub = Doc::default();
    for &i in atoms {
        let mut a = d.atoms[i].clone();
        a.hydrogens = None;
        // The component is weighed as the plain ring: a charge on it is the assembly's own,
        // written as a suffix on the whole ("[4,4′-bipyridine]-1,1′-diium", P-73.2.1).
        a.charge = 0;
        sub.atoms.push(a);
    }
    for (x, &i) in atoms.iter().enumerate() {
        for (y, &j) in atoms.iter().enumerate() {
            if x < y && let Some(k) = d.find_bond(i, j) {
                let mut b = d.bonds[k].clone();
                b.a = x;
                b.b = y;
                sub.bonds.push(b);
            }
        }
    }
    sub
}

/// Whether a cut-out ring system is one ring of carbon atoms.
fn carbon_ring(sub: &Doc) -> bool {
    sub.bonds.len() == sub.atoms.len() && sub.atoms.iter().all(|a| a.el == 6)
}

/// The ring as the fully unsaturated ring of its kind, whatever hydrogen it holds: piperidine as
/// pyridine, tetrahydronaphthalene as naphthalene, cyclohexene as benzene. The assembly's name
/// says the rest with hydro prefixes.
fn mancude_part(d: &Doc, atoms: &[usize]) -> Option<Part> {
    let mut sub = cut(d, atoms);
    let part = |name: &str, (locs, maps): (Vec<String>, Vec<Vec<usize>>)| Part {
        name: name.to_string(),
        locs,
        maps: maps.into_iter().map(|m| m.into_iter().map(|k| atoms[k]).collect()).collect(),
        saturated: false,
        replaced: false,
        mancude: true,
    };
    if carbon_ring(&sub) {
        return if atoms.len() == 6 { Some(part("benzene", crate::iupac::ring_numberings(&sub)?)) } else { None };
    }
    let fits = |t: &&'static Template| {
        !t.saturated
            && t.fixed_prefix.is_none()
            && !t.name.contains([' ', 'λ'])
            && !t.name.contains("H-")
            && !crate::bridged::is_generated(t)
            && !crate::bridgefuse::is_bridged(t.name)
            && !crate::phane::is_phane(t)
            && crate::spirofused::fixed(t).is_none_or(|f| f.is_empty())
    };
    let mut found = crate::iupac::ring_template(&sub).filter(fits);
    if found.is_none() && saturated(d, atoms) {
        // A ring without double bonds has a name of its own, "piperidine"; with one of them put
        // in it goes by that of the fully unsaturated ring.
        let wants = |k: usize| crate::spirofused::needs_double(sub.atoms[k].el, sub.bonds.iter().filter(|b| b.a == k || b.b == k).count());
        let at = sub.bonds.iter().position(|b| wants(b.a) && wants(b.b))?;
        sub.bonds[at].order = 2;
        found = crate::iupac::ring_template(&sub).filter(fits);
    }
    Some(part(found?.name, crate::iupac::ring_numberings(&sub)?))
}

/// The ring as the saturated one, where its double bonds are endings of the assembly's name:
/// "[1,1′-bi(cyclohexane)]-1,2′-diene" (P-31.1.7.1).
fn saturated_part(d: &Doc, atoms: &[usize]) -> Option<Part> {
    let mut sub = cut(d, atoms);
    for b in &mut sub.bonds {
        b.order = 1;
        b.stereo = Default::default();
    }
    component_of(sub, atoms, false, true).filter(Part::endings)
}

/// A component's own name, the locants of its numbering and every numbering it allows. The atoms
/// come back in each numbering's order.
fn component(d: &Doc, atoms: &[usize], dbl: bool, strict: bool) -> Option<Part> {
    component_of(cut(d, atoms), atoms, dbl, strict)
}

/// As `component`, for a ring system already cut out, `back` its atoms in the drawing.
fn component_of(sub: Doc, back: &[usize], dbl: bool, strict: bool) -> Option<Part> {
    let name = crate::iupac::ring_name_only(&sub)?;
    let own = |maps: Vec<Vec<usize>>| -> Vec<Vec<usize>> { maps.into_iter().map(|m| m.into_iter().map(|k| back[k]).collect()).collect() };
    let plain = saturated(&sub, &(0..back.len()).collect::<Vec<_>>());
    // A heterocycle named by replacement, a von Baeyer system or a ring of more than ten
    // members, is weighed as its hydrocarbon: the assembly is the hydrocarbon's, and the 'a'
    // prefixes go in front of it ("3,3′-dioxa-1,1′-bi(cyclotetradecane)", P-28.4.1).
    if plain && sub.atoms.iter().any(|a| a.el != 6) {
        let mut c = sub.clone();
        for a in c.atoms.iter_mut() {
            a.el = 6;
        }
        if let Some(cname) = crate::iupac::ring_name_only(&c)
            && cname != name
            && name.ends_with(&cname)
            && (cname.starts_with("cyclo") || cname.contains('['))
        {
            let pre = &name[..name.len() - cname.len()];
            if !pre.contains("H-") && !pre.contains("hydro") && !pre.contains('λ') && !pre.contains(' ') {
                let (locs, maps) = crate::iupac::ring_numberings(&c)?;
                return Some(Part { name: cname, locs, maps: own(maps), saturated: true, replaced: true, mancude: false });
            }
        }
    }
    let clean = !(name.contains("H-") || name.contains(' ') || name.contains("hydro"));
    // A ring with indicated hydrogen of its own, or one that is a dihydro compound only while
    // it stands alone ("2H-1,2′-bipyridine", "3a,3′a-biindene"), goes in under the name of the
    // fully unsaturated ring; and so does a ring joined by a double bond.
    let tpl = crate::iupac::ring_template(&sub).filter(|t| !t.saturated && t.fixed_prefix.is_none() && !t.name.contains(' ') && !t.name.contains("H-"));
    if let Some(t) = tpl.filter(|t| (!clean || dbl) && !name.contains('λ') && name.ends_with(t.name)) {
        let (locs, maps) = crate::iupac::ring_numberings(&sub)?;
        return Some(Part { name: t.name.to_string(), locs, maps: own(maps), saturated: false, replaced: false, mancude: true });
    }
    if !clean || (dbl && strict && !plain) {
        return None;
    }
    // (Rings of this kind are assembled as the saturated ring, `saturated_part`.)
    let links = sub.bonds.len();
    // ("(Z)-cyclooctene" is such a ring as well.)
    let cage = |w: &str| name.split_once(w).and_then(|x| x.1.split_once(']')).is_some_and(|x| x.0.contains('.') && !x.0.contains(|c: char| c.is_ascii_lowercase()));
    if !plain && !dbl && (cage("cyclo[") || cage("spiro[") || (crate::iupac::split_descriptors(&name).1.starts_with("cyclo") && links == sub.atoms.len())) {
        return None;
    }
    let (locs, maps) = crate::iupac::ring_numberings(&sub)?;
    Some(Part { name, locs, maps: own(maps), saturated: plain, replaced: false, mancude: false })
}

/// A ring system of a larger drawing under its own name, as a phane parent takes it.
pub(crate) fn ring_part(d: &Doc, atoms: &[usize]) -> Option<Part> {
    component(d, atoms, false, true)
}

/// Whether this template is a ring assembly's, whose name carries the junction locants and is
/// therefore enclosed where a suffix or a free valence follows it (P-16.3.3).
pub(crate) fn is_assembly(t: &Template) -> bool {
    made(t, |_| ()).is_some()
}

/// Whether this template is an assembly of saturated carbon rings, or of rings named by
/// replacement, whose double and triple bonds are endings of its name (P-31.1.7).
pub(crate) fn takes_endings(t: &Template) -> bool {
    made(t, |x| x.endings).unwrap_or(false)
}

/// An assembly's name in the marks it takes before a suffix, a free valence or an ending:
/// "[1,1′-biphenyl]". 'a' prefixes stay in front of them: "1²,2³,3³-trithia[1¹,2¹:2⁴,3¹-
/// terbicyclo[2.2.2]octane]" (P-31.1.7.3). A name with endings has its marks already.
pub(crate) fn enclosed(name: &str) -> String {
    let front = a_prefix_length(name);
    match name[front..].strip_prefix('-') {
        Some(rest) if front > 0 => format!("{}[{rest}]", &name[..front]),
        _ if front > 0 || name.starts_with('[') => name.to_string(),
        _ => format!("[{name}]"),
    }
}

/// How much of an assembly's name are its 'a' prefixes: "3′-oxa-2-thia" of "3′-oxa-2-thia-1,1′-…".
fn a_prefix_length(name: &str) -> usize {
    let mut at = 0;
    loop {
        let rest = &name[at..];
        let from = usize::from(at > 0 && rest.starts_with('-'));
        let Some(dash) = rest[from..].find('-').map(|k| k + from) else { return at };
        let word = rest[dash + 1..].find(|c: char| !c.is_ascii_lowercase()).unwrap_or(rest.len() - dash - 1);
        let text = &rest[dash + 1..dash + 1 + word];
        let named = crate::spirofused::HETERO.iter().any(|h| text.strip_suffix(h.1).is_some_and(|m| crate::rules::MULT.contains(&m)));
        if !named || !rest[from..].starts_with(|c: char| c.is_ascii_digit()) {
            return at;
        }
        at += dash + 1 + word;
    }
}

/// The two junction positions of an assembly joined by a double bond: they hold that bond, and
/// take no ring double bond, hydro prefix or indicated hydrogen.
pub(crate) fn ylidene(t: &Template) -> Option<(usize, usize)> {
    made(t, |x| x.double).flatten()
}

/// A template made here.
struct Made {
    template: &'static Template,
    /// The junction of an assembly joined by a double bond.
    double: Option<(usize, usize)>,
    /// Whether its double bonds are endings of its name.
    endings: bool,
}

static MADE: Mutex<Option<Vec<Made>>> = Mutex::new(None);

/// What is known of a template made here.
fn made<T>(t: &Template, of: impl Fn(&Made) -> T) -> Option<T> {
    MADE.lock().unwrap_or_else(|e| e.into_inner()).as_ref()?.iter().find(|x| std::ptr::eq(x.template, t)).map(of)
}

/// The bonds of a template that a double bond of the fully unsaturated parent may take: all of
/// them, but not those from ring to ring of an assembly (P-28.2.3).
pub(crate) fn inner_bonds(t: &Template) -> Vec<(u8, u8)> {
    let ring = |k: u8| -> (Option<u32>, usize) {
        let l = t.atoms[k as usize].1;
        (crate::hetero::composite(l).map(|c| c.0), l.chars().filter(|c| matches!(c, '′' | '\'')).count())
    };
    let whole = !is_assembly(t);
    t.bonds.iter().copied().filter(|b| whole || ring(b.0) == ring(b.1)).collect()
}

/// The kept template for an assembly's name, made the first time it is wanted.
#[allow(clippy::too_many_arguments)]
fn kept(name: &str, elements: &[u8], locants: &[String], mut bonds: Vec<(u8, u8)>, saturated: bool, indicated: usize, double: Option<(usize, usize)>, endings: bool) -> &'static Template {
    static KEPT: Mutex<Option<HashMap<String, &'static Template>>> = Mutex::new(None);
    let mut kept = KEPT.lock().unwrap_or_else(|e| e.into_inner());
    let kept = kept.get_or_insert_with(HashMap::new);
    let key = format!("{}|{:?}|{:?}|{:?}|{:?}", name, elements, locants, bonds, double);
    if let Some(t) = kept.get(&key) {
        return t;
    }
    bonds.sort();
    let atoms: Vec<(u8, &'static str)> = elements
        .iter()
        .zip(locants)
        .map(|(&e, l)| (e, &*Box::leak(l.clone().into_boxed_str())))
        .collect();
    let t: &'static Template = Box::leak(Box::new(Template {
        name: Box::leak(name.to_string().into_boxed_str()),
        atoms: Box::leak(atoms.into_boxed_slice()),
        bonds: Box::leak(bonds.into_boxed_slice()),
        indicated,
        saturated,
        fixed_prefix: None,
    }));
    kept.insert(key, t);
    MADE.lock().unwrap_or_else(|e| e.into_inner()).get_or_insert_with(Vec::new).push(Made { template: t, double, endings });
    t
}

/// An assembly's name found in a name being read, with the template it stands for.
pub struct Reading {
    pub template: &'static Template,
    pub start: usize,
    pub end: usize,
    pub full: bool,
    /// The junction of an assembly joined by a double bond, as template positions.
    pub double: Option<(usize, usize)>,
    /// The double and the triple bonds its endings say.
    pub doubles: Vec<(usize, usize)>,
    pub triples: Vec<(usize, usize)>,
    /// The places the word for its ring says are saturated ("3,3'-biindoline": 1, 2 and 3).
    pub hydrogen: Vec<&'static str>,
}

/// The ring an assembly doubles, by its own name. The words of partly hydrogenated rings lose
/// their "e" before "yl" and in older names.
fn ring_named(cname: &str) -> Option<Doc> {
    // ("4,4'-bis(…": no ring "s(…".)
    if ["s(", "s[", "s{"].iter().any(|m| cname.starts_with(m)) {
        return None;
    }
    // A name that can't be read asks for the same word hundreds of times ("peridyl"), and each
    // answer takes longer than most whole names: the words that are no ring are kept.
    thread_local! {
        static NO_RING: std::cell::RefCell<std::collections::HashSet<String>> = std::cell::RefCell::new(std::collections::HashSet::new());
    }
    let plain = cname.bytes().all(|b| b.is_ascii_lowercase()) && !cname.contains("ocen");
    if plain && NO_RING.with(|n| n.borrow().contains(cname)) {
        return None;
    }
    let word = match cname {
        "indan" | "chroman" | "isochroman" | "thiochroman" => format!("{cname}e"),
        _ => cname.to_string(),
    };
    let read = |n: &str| crate::names::name_to_structure(n);
    let found = read(&word).or_else(|| ["1H-", "2H-", "3H-", "4H-"].iter().find_map(|h| read(&format!("{h}{word}"))));
    // (Not where the reader went too deep to say.)
    if plain && found.is_none() && !crate::apart::too_deep() {
        NO_RING.with(|n| {
            let mut n = n.borrow_mut();
            if n.len() > 2_000 {
                n.clear();
            }
            n.insert(cname.to_string());
        });
    }
    found
}

/// The atoms of a ring that its own name says are saturated: all of the small ring of
/// "indoline", place 4 of "4H-pyran". None where the name leaves the hydrogen to the assembly
/// ("indole", with one place for it that the assembly's name gives), and for a saturated ring;
/// none either where the ring, joined at `joints`, has no place for it: "3a,3'a-biindene", said
/// with its ring as 1H-indene.
fn own_hydrogen(one: &Doc, cname: &str, joints: &[usize]) -> Vec<usize> {
    let n = one.atoms.len();
    let bonds: Vec<(usize, usize, u8)> = one.bonds.iter().map(|b| (b.a, b.b, 1)).collect();
    let deg = |k: usize| bonds.iter().filter(|b| b.0 == k || b.1 == k).count();
    let open: Vec<usize> = (0..n).filter(|&k| crate::spirofused::needs_double(one.atoms[k].el, deg(k))).collect();
    let single = |k: usize| one.bonds.iter().filter(|b| b.a == k || b.b == k).all(|b| b.order == 1);
    let own: Vec<usize> = open.iter().copied().filter(|&k| single(k)).collect();
    let stated = cname.as_bytes().windows(3).any(|w| w[0].is_ascii_digit() && w[1].eq_ignore_ascii_case(&b'h') && w[2] == b'-');
    let left = |gone: &[usize]| {
        let joined = |k: usize| joints.contains(&k) && !crate::spirofused::needs_double(one.atoms[k].el, deg(k) + 1);
        let free: Vec<usize> = open.iter().copied().filter(|&k| !gone.contains(&k) && !joined(k)).collect();
        crate::iupac::unpaired(&free, &bonds, n)
    };
    let said = own.len() < open.len() && (stated || own.len() > crate::iupac::unpaired(&open, &bonds, n));
    if said && left(&own) <= left(&[]) { own } else { Vec::new() }
}

/// An assembly's name with the endings that follow it: "(1,1'-bi(cyclohexane))-1,2'-diene",
/// "(1,1':4',1''-tercyclohexan)-1(1')-ene", "(1,1'-bi(cyclohexan))-1-en-3-yne".
fn with_endings(s: &str, r: Reading) -> Reading {
    let t = r.template;
    if !takes_endings(t) {
        return r;
    }
    let at = |l: &str| t.atoms.iter().position(|a| a.1.replace('′', "'") == l);
    let joined = |a: usize, b: usize| t.bonds.iter().any(|&(i, j)| (i as usize, j as usize) == (a, b) || (i as usize, j as usize) == (b, a));
    // The place after this one in its ring, the last being followed by the first.
    let next = |l: &str| -> Option<usize> {
        let k = l.find(|c: char| !c.is_ascii_digit()).unwrap_or(l.len());
        let n: usize = l[..k].parse().ok()?;
        at(&format!("{}{}", n + 1, &l[k..])).or_else(|| at(&format!("1{}", &l[k..])))
    };
    let mut lists: [Vec<(usize, usize)>; 2] = Default::default();
    let (mut end, mut full) = (r.end, r.full);
    for (k, word) in ["en", "yn"].iter().enumerate() {
        let Some(p) = s[end..].strip_prefix('-') else { break };
        let Some(dash) = p.find('-') else { break };
        let one: Option<Vec<(usize, usize)>> = p[..dash]
            .split(',')
            .map(|l| {
                let (a, b) = match l.split_once('(') {
                    Some((a, b)) => (at(a)?, at(b.strip_suffix(')')?)?),
                    None => (at(l)?, next(l)?),
                };
                (joined(a, b) && a != b).then_some((a, b))
            })
            .collect();
        let Some(one) = one else { continue };
        let many = if one.len() > 1 { crate::rules::MULT.get(one.len()).copied().unwrap_or("?") } else { "" };
        let Some(rest) = p[dash + 1..].strip_prefix(many).and_then(|x| x.strip_prefix(word)) else { continue };
        let whole = rest.starts_with('e') && !rest[1..].starts_with(|c: char| c.is_ascii_alphabetic());
        if !whole && !rest.starts_with('-') {
            continue;
        }
        lists[k] = one;
        end += 1 + dash + 1 + many.len() + word.len() + usize::from(whole);
        full = whole;
        if whole {
            break;
        }
    }
    let [doubles, triples] = lists;
    Reading { end, full, doubles, triples, ..r }
}

/// Where an assembly's name begins whose junction locants begin at `st`, whether a mark is open
/// before it that has to close after it, and its 'a' prefixes, which may stand before that mark:
/// "3'-oxa-2-thia-1,1'-bi(…)", "2,3',3''-trithia(1,1':4',1''-ter…)-…".
fn beginning(s: &str, st: usize) -> (usize, bool, Vec<(String, u8)>) {
    if s[..st].ends_with('(') {
        let (p, list) = a_prefixes(s, st - 1, true);
        return if list.is_empty() { (st - 1, true, list) } else { (p, true, list) };
    }
    let (p, list) = a_prefixes(s, st, false);
    let open = s[..p].ends_with('(');
    (p - usize::from(open), open, list)
}

/// The 'a' prefixes written before an assembly's junction locants, which begin at `st`:
/// "3'-oxa-2-thia-1,1'-bi(cyclotetradecane)". Where they begin, and each locant's element.
/// `mark`: an enclosing mark stands there, and needs no hyphen before it.
fn a_prefixes(s: &str, st: usize, mark: bool) -> (usize, Vec<(String, u8)>) {
    let mut p = st;
    let mut out = Vec::new();
    loop {
        let Some(h) = s[..p].strip_suffix('-').or(Some(&s[..p]).filter(|_| mark && out.is_empty())) else { break };
        let Some(&(el, w)) = crate::spirofused::HETERO.iter().find(|x| h.ends_with(x.1)) else { break };
        let mut body = &h[..h.len() - w.len()];
        for m in ["tetra", "tri", "di"] {
            if let Some(x) = body.strip_suffix(m) {
                body = x;
                break;
            }
        }
        let Some(body) = body.strip_suffix('-') else { break };
        let q = body.len() - body.chars().rev().take_while(|c| c.is_ascii_digit() || *c == ',' || *c == '\'').count();
        let locs: Vec<&str> = body[q..].split(',').collect();
        if locs.iter().any(|l| l.is_empty() || !l.starts_with(|c: char| c.is_ascii_digit())) {
            break;
        }
        out.extend(locs.iter().map(|l| (l.to_string(), el)));
        p = q;
    }
    (p, out)
}

/// The ring assemblies a name holds: "(1,1'-biphenyl)-4,4'-diamine", "4-methoxy-1,1'-biphenyl",
/// "2,2'-bipyridine", "1,1'-bi(cyclopropane)". The name comes in with its enclosing marks written
/// as parentheses and its primes as apostrophes.
pub fn read(s: &str) -> Vec<Reading> {
    let mut out = read_chains(s);
    let b = s.as_bytes();
    for pos in s.match_indices("bi").map(|x| x.0) {
        // The junction locants stand before it: "1,1'-bi…", "2,3'-bi…".
        let Some(h) = s[..pos].strip_suffix('-') else { continue };
        // Two locants, the second primed, a letter after the number and its prime: "3a,3'a".
        let hb = h.as_bytes();
        let mut st = hb.len();
        for _ in 0..2 {
            if st >= 2 && hb[st - 1].is_ascii_lowercase() && (hb[st - 2].is_ascii_digit() || hb[st - 2] == b'\'') {
                st -= 1;
            }
            while st > 0 && hb[st - 1] == b'\'' {
                st -= 1;
            }
            while st > 0 && hb[st - 1].is_ascii_digit() {
                st -= 1;
            }
            if st > 0 && hb[st - 1] == b',' && !h[st..].contains(',') {
                st -= 1;
            }
        }
        let Some((l1, l2)) = h[st..].split_once(',') else { continue };
        if l1.is_empty() || l1.contains('\'') || !l2.contains('\'') || l2.len() < 2 || !l1.starts_with(|c: char| c.is_ascii_digit()) || !l2.starts_with(|c: char| c.is_ascii_digit()) {
            continue;
        }
        let (l1, l2) = (l1.to_string(), l2.replace('\'', ""));
        let (start, open, hetero) = beginning(s, st);
        // The component's own name, in parentheses where it holds locants or could be read as a
        // von Baeyer name, and with or without its final "e" before a suffix.
        let tail = &s[pos + 2..];
        let mut forms: Vec<(String, usize)> = Vec::new();
        if let Some(inner) = tail.strip_prefix('(') {
            // The component's own name may hold parentheses ("bi(bicyclo(1.1.1)pentane)", as the
            // reader sees "bi(bicyclo[1.1.1]pentane)"), so the closing one is the matching one.
            let mut depth = 1usize;
            let mut k = None;
            for (x, c) in inner.char_indices() {
                match c {
                    '(' => depth += 1,
                    ')' => {
                        depth -= 1;
                        if depth == 0 {
                            k = Some(x);
                            break;
                        }
                    }
                    _ => {}
                }
            }
            if let Some(k) = k {
                forms.push((inner[..k].to_string(), k + 2));
            }
        } else {
            let k = tail.find(|c: char| !c.is_ascii_alphabetic()).unwrap_or(tail.len());
            if k >= 3 {
                forms.push((tail[..k].to_string(), k));
            }
            // A name with numbers or fusion letters of its own, without marks round it:
            // "2,2'-bi-3,1,5-benzoxadiarsepine", "3,3'-bipyrano(3,2-e)(1,4)dioxepine".
            let from = usize::from(tail.starts_with('-'));
            if tail[from..].starts_with(|c: char| c.is_ascii_digit()) && from == 1 || tail[k..].starts_with('(') || tail.starts_with('(') {
                let mut depth = 0i32;
                for (x, c) in tail.char_indices().skip(from) {
                    match c {
                        '(' => depth += 1,
                        ')' => depth -= 1,
                        _ => {}
                    }
                    let last = x + c.len_utf8() == tail.len() || !tail[x + c.len_utf8()..].starts_with(|n: char| n.is_ascii_alphabetic());
                    if depth < 0 || forms.len() > 12 {
                        break;
                    }
                    if depth == 0 && c.is_ascii_alphabetic() && last && x + 1 > k.max(from + 3) {
                        forms.push((tail[from..=x].to_string(), x + 1));
                    }
                }
            }
        }
        for (word, len) in forms {
            // With the component's final "e", without it before a vowel suffix, and the "e" kept
            // where the suffix should have dropped it, which is read as well
            // ("[1,1′-bipiperidine]-4-yl" beside "[1,1′-bipiperidin]-4-yl").
            let mut tries = vec![(word.clone(), true, false), (format!("{}e", word), false, false)];
            if word.ends_with('e') {
                tries.push((word.clone(), false, false));
            }
            // Joined by a double bond: "bi(cyclopentylidene)", "bifuranylidene".
            if let Some(base) = word.strip_suffix("ylidene").or_else(|| word.strip_suffix("yliden")) {
                tries.clear();
                // A cycloalkane loses its "ane", any other ring only its "e"
                // ("cyclopenta[2,1-b:3,4-b']dithiophenylidene").
                let rings = if base.starts_with("cyclo") && !base.contains('(') { vec![format!("{}ane", base)] } else { vec![format!("{}e", base), base.to_string()] };
                for c in rings {
                    tries.push((c.clone(), true, true));
                    tries.push((c, false, true));
                }
            }
            for (cname, full, dbl) in tries {
                let cname = if cname == "phenyl" { "benzene".to_string() } else if cname == "phenyle" { continue } else { cname };
                let mut end = pos + 2 + len;
                if end > s.len() || !s.is_char_boundary(end) {
                    continue;
                }
                if open {
                    if s[end..].starts_with(')') {
                        end += 1;
                    } else {
                        continue;
                    }
                }
                if full && s[end..].starts_with(|c: char| c.is_ascii_alphabetic()) {
                    continue;
                }
                let Some((tpl, hydrogen)) = built(&cname, &l1, &l2, dbl, &hetero) else { continue };
                if out.iter().any(|r: &Reading| r.start == start && r.end == end && r.full == full && std::ptr::eq(r.template, tpl)) {
                    continue;
                }
                out.push(with_endings(s, Reading { template: tpl, start, end, full, double: ylidene(tpl), doubles: Vec::new(), triples: Vec::new(), hydrogen }));
            }
        }
    }
    out
}

/// The assemblies of three and more rings a name holds, with primed locants: "4-bromo-1,1':4',1''-
/// terphenyl", "(2,2':6',2''-terpyridin)-4'-yl". (Composite locants are written as primed ones
/// before a name comes here, `with_primes`.)
fn read_chains(s: &str) -> Vec<Reading> {
    let mut out: Vec<Reading> = Vec::new();
    for (k, word) in NUMERALS.iter().enumerate().skip(3) {
        for pos in s.match_indices(word).map(|x| x.0) {
            let Some(h) = s[..pos].strip_suffix('-') else { continue };
            // The junction locants: k − 1 pairs with a colon between them.
            let st = h.len() - h.chars().rev().take_while(|c| c.is_ascii_digit() || matches!(c, '\'' | ',' | ':') || matches!(c, 'a'..='h')).count();
            let joints: Option<Vec<((usize, String), (usize, String))>> = h[st..]
                .split(':')
                .map(|pair| {
                    let (x, y) = pair.split_once(',')?;
                    let one = |l: &str| -> Option<(usize, String)> {
                        let at: String = l.chars().filter(|c| *c != '\'').collect();
                        at.starts_with(|c: char| c.is_ascii_digit()).then(|| (l.matches('\'').count(), at))
                    };
                    Some((one(x)?, one(y)?))
                })
                .collect();
            let Some(joints) = joints.filter(|j| j.len() + 1 == k && j.iter().enumerate().all(|(x, p)| p.0.0 == x && p.1.0 == x + 1)) else { continue };
            let (start, open, hetero) = beginning(s, st);
            let tail = &s[pos + word.len()..];
            // The ring's own name: in enclosing marks, or up to whatever is no part of it. A
            // von Baeyer name has a bracket of its own.
            let mut forms: Vec<(String, usize)> = Vec::new();
            if tail.starts_with('(') {
                if let Some(e) = closing(tail) {
                    forms.push((tail[1..e].to_string(), e + 1));
                }
            } else {
                let mut e = tail.find(|c: char| !c.is_ascii_alphabetic()).unwrap_or(tail.len());
                if tail[..e].ends_with("cyclo") && tail[e..].starts_with('(') {
                    if let Some(c) = closing(&tail[e..]) {
                        let from = e + c + 1;
                        e = from + tail[from..].find(|c: char| !c.is_ascii_alphabetic()).unwrap_or(tail.len() - from);
                    }
                }
                forms.push((tail[..e].to_string(), e));
            }
            for (ring, len) in forms {
                // As a parent hydride, without its final "e" before a suffix, and with it there
                // all the same.
                let mut tries = vec![(ring.clone(), true), (format!("{ring}e"), false)];
                if ring.ends_with('e') {
                    tries.push((ring.clone(), false));
                }
                if ring == "phenyl" {
                    tries.push((ring.clone(), false));
                }
                for (cname, full) in tries {
                    let cname = if cname == "phenyl" { "benzene".to_string() } else { cname };
                    let mut end = pos + word.len() + len;
                    if open {
                        if !s[end..].starts_with(')') {
                            continue;
                        }
                        end += 1;
                    }
                    if full && s[end..].starts_with(|c: char| c.is_ascii_alphabetic()) {
                        continue;
                    }
                    let Some((template, hydrogen)) = built_chain(&cname, &joints).and_then(|(t, h)| Some((with_heteroatoms(t, &hetero)?, h))) else { continue };
                    out.push(with_endings(s, Reading { template, start, end, full, double: None, doubles: Vec::new(), triples: Vec::new(), hydrogen }));
                }
            }
        }
    }
    out
}

/// Where the mark closes that a text opens with.
fn closing(s: &str) -> Option<usize> {
    let mut depth = 0i32;
    for (i, c) in s.char_indices() {
        match c {
            '(' => depth += 1,
            ')' => {
                depth -= 1;
                if depth == 0 {
                    return Some(i);
                }
            }
            _ => {}
        }
    }
    None
}

/// Whether a text ends with indicated hydrogen: "1H-", "2'H-", "7'aH-". (The unit of a longer
/// name comes in small letters: "2'h-".)
fn says_hydrogen(text: &str) -> bool {
    let place = text.strip_suffix("H-").or_else(|| text.strip_suffix("h-"));
    place.is_some_and(|p| p.trim_end_matches(['\'', '′', '″', '‴', 'a', 'b', 'c']).ends_with(|c: char| c.is_ascii_digit()))
}

/// A ring assembly whose name leaves out the indicated hydrogen of its rings, or writes a ring
/// with locants of its own without enclosing marks: "2,2'-biimidazole" is 2,2′-bi(1H-imidazole),
/// not the compound with a double bond between the rings, and "2,2'-bi-1,3-benzoxazole" is
/// 2,2′-bi-1,3-benzoxazole.
pub(crate) fn usual_hydrogen(name: &str) -> Option<String> {
    for (at, _) in name.match_indices("-bi") {
        // The joint before it: "2,2'", "3a,3'a".
        let head = &name[..at];
        let from = head.len() - head.chars().rev().take_while(|c| c.is_ascii_digit() || matches!(c, ',' | '\'' | '′') || c.is_ascii_lowercase()).map(char::len_utf8).sum::<usize>();
        let Some((l1, l2)) = head[from..].rsplit_once(',') else { continue };
        let l1 = l1.rsplit(',').next().unwrap_or(l1);
        let number = |l: &str| l.starts_with(|c: char| c.is_ascii_digit());
        if !number(l1) || !number(l2) || l1.contains(['\'', '′']) || !l2.contains(['\'', '′']) || says_hydrogen(head[..from].trim_end_matches(['(', '['])) {
            continue;
        }
        let tail = &name[at + 3..];
        // The ring's own name, and what stands in the text for it.
        let (ring, len, marks) = if tail.starts_with('(') {
            let Some(e) = closing(tail) else { continue };
            (&tail[1..e], e + 1, true)
        } else if let Some(t) = tail.strip_prefix('-') {
            // "1H-", "1,3-", "4aH-", "1H-1,2,4-".
            let b = t.as_bytes();
            let mut locs = 0;
            let small_h = |k: usize| b[k] == b'h' && b.get(k + 1) == Some(&b'-') && says_hydrogen(&t[..k + 2]);
            while locs < b.len() && (b[locs].is_ascii_digit() || matches!(b[locs], b',' | b'-' | b'H') || small_h(locs) || matches!(b[locs], b'a' | b'b') && locs > 0 && b[locs - 1].is_ascii_digit()) {
                locs += 1;
            }
            let word = t[locs..].find(|c: char| !c.is_ascii_alphabetic()).unwrap_or(t.len() - locs);
            if locs == 0 || !t[..locs].ends_with('-') {
                continue;
            }
            (&t[..locs + word], 1 + locs + word, false)
        } else {
            let k = tail.find(|c: char| !c.is_ascii_alphabetic()).unwrap_or(tail.len());
            (&tail[..k], k, false)
        };
        if ring.len() < 4 || ring.contains("yliden") || ring.contains(['(', '[', '\'', '′']) {
            continue;
        }
        // ("3,3'-biindolyl", the old name of the compound.)
        let whole = at + 3 + len == name.len();
        let bare = ring.strip_suffix("yl").filter(|_| whole && !marks).map(|r| format!("{r}e"));
        let ring = bare.as_deref().unwrap_or(ring);
        let full = if ring.ends_with('e') { ring.to_string() } else { format!("{ring}e") };
        let Some(one) = crate::names::name_to_structure(&full).map(|d| crate::formats::expand_labels(&d)) else { continue };
        let in_rings: std::collections::HashSet<usize> = crate::chem::sssr(&one).into_iter().flatten().collect();
        if in_rings.len() != one.atoms.len() || one.fragments().len() != 1 {
            continue;
        }
        let stated = ring.contains("H-") || ring.match_indices("h-").any(|(k, w)| says_hydrogen(&ring[..k + w.len()]));
        let own = crate::names::structure_names(&one).0.unwrap_or_default();
        // (A λ mark in front changes which atoms need one: "[1λ⁶,1'λ⁶-2,2'-bi-1,3-dithiole]".)
        let marked = |t: &str| t.contains('λ') && t.ends_with(|c: char| "⁰¹²³⁴⁵⁶⁷⁸⁹".contains(c));
        let stated = stated || head[..from].strip_suffix('-').is_some_and(marked);
        let h = own.split_once("H-").map(|x| x.0).filter(|h| !stated && h.starts_with(|c: char| c.is_ascii_digit()) && h.chars().all(|c| c.is_ascii_digit() || c.is_ascii_lowercase()));
        // (Rings joined by nitrogen atoms have the hydrogen there: "4,4'-bi(4H-1,2,4-triazole)".)
        let plain: String = l2.chars().filter(|c| !matches!(c, '\'' | '′')).collect();
        let on_nitrogen = |l: &str| {
            crate::iupac::ring_numberings(&one).is_some_and(|(locs, maps)| maps.first().is_some_and(|m| locs.iter().position(|x| x == l).is_some_and(|k| one.atoms[m[k]].el == 7)))
        };
        let h = h.map(|h| if l1 == plain && l1 != h && on_nitrogen(l1) { l1 } else { h });
        // (One of them joined at another nitrogen atom than the one that has the hydrogen, or at
        // an atom of two rings: "1,4'-bi-1,2,4-triazole" and "4a,9'-bicarbazole" have none left,
        // "2,4'-bipyrazole" is 1'H-2,4'-bipyrazole.)
        let fused = |l: &str| l.ends_with(|c: char| c.is_ascii_lowercase());
        let elsewhere = |l: &str| on_nitrogen(l) && h.is_some_and(|h| h != l);
        if l1 != plain && h.is_some() && (elsewhere(l1) || elsewhere(&plain) || fused(l1) && on_nitrogen(&plain) || fused(&plain) && on_nitrogen(l1)) {
            let hs: Vec<String> = [(l1, ""), (plain.as_str(), "'")].iter().filter(|x| !on_nitrogen(x.0) && !fused(x.0)).filter_map(|x| h.map(|h| format!("{h}{}H", x.1))).collect();
            let front = head[..from].trim_end_matches(['(', '[']);
            let hyphen = if hs.is_empty() || front.is_empty() || front.ends_with(['-', '(', '[', '{', ' ']) { "" } else { "-" };
            let hs = if hs.is_empty() { String::new() } else { format!("{}-", hs.join(",")) };
            let ring = if ring.contains(|c: char| c.is_ascii_digit()) { format!("({ring})") } else { ring.to_string() };
            let new = format!("{front}{hyphen}{hs}{}-bi{ring}{}", &name[front.len()..at], &tail[len..]);
            if new == name {
                continue;
            }
            return Some(new);
        }
        let text = match h {
            Some(h) => format!("({h}H-{ring})"),
            // (Nothing to add to a ring that is written as it should be.)
            None if marks || !ring.contains(|c: char| c.is_ascii_digit()) => continue,
            None => format!("({ring})"),
        };
        return Some(format!("{}{text}{}", &name[..at + 3], &tail[len..]));
    }
    None
}

/// The template of an assembly of three or more of the named ring, joined where the name says
/// and with the locants the name gives its rings: none, one, two primes.
fn built_chain(cname: &str, joints: &[((usize, String), (usize, String))]) -> Option<(&'static Template, Vec<&'static str>)> {
    let one = crate::formats::expand_labels(&ring_named(cname)?);
    let n = one.atoms.len();
    if n < 3 || n > LARGEST || one.atoms.iter().any(|a| a.el == 1) || crate::chem::sssr(&one).is_empty() {
        return None;
    }
    let (locs, maps) = crate::iupac::ring_numberings(&one)?;
    let mp = maps.first().filter(|m| m.len() == n)?;
    let k = joints.len() + 1;
    let at = |r: usize, l: &str| locs.iter().position(|x| x == l).map(|p| r * n + p);
    let mut d = Doc::default();
    for r in 0..k {
        for &a in mp {
            let mut x = one.atoms[a].clone();
            x.hydrogens = None;
            d.atoms.push(x);
        }
        for bd in &one.bonds {
            let mut nb = bd.clone();
            nb.a = r * n + mp.iter().position(|&x| x == bd.a)?;
            nb.b = r * n + mp.iter().position(|&x| x == bd.b)?;
            d.bonds.push(nb);
        }
    }
    let links: Vec<(usize, usize)> = joints.iter().map(|(x, y)| Some((at(x.0, &x.1)?, at(y.0, &y.1)?))).collect::<Option<_>>()?;
    let atoms: Vec<usize> = (0..n).collect();
    let sat = saturated(&d, &atoms);
    let whole: Vec<usize> = (0..k * n).collect();
    // The prime stands after the number and before a letter: "3''a".
    let locants: Vec<String> = (0..k)
        .flat_map(|r| {
            locs.iter().map(move |l| {
                let e = l.find(|c: char| !c.is_ascii_digit()).unwrap_or(l.len());
                format!("{}{}{}", &l[..e], "'".repeat(r), &l[e..])
            })
        })
        .collect();
    let junctions = links.iter().map(|&(x, y)| format!("{},{}", locants[x], locants[y])).collect::<Vec<_>>().join(":");
    let endings = sat && (cname.starts_with("cyclo") || cname.contains("cyclo(") || cname.contains("cyclo[") || cname.contains("spiro"));
    let t = chain_template(&d, &whole, n, &links, &format!("{}-{}{}", junctions, NUMERALS[k], repeated(cname)), &locants, sat, endings)?;
    let own: Vec<Vec<usize>> = (0..k)
        .map(|r| {
            let joints: Vec<usize> = links.iter().flat_map(|&(x, y)| [x, y]).filter(|x| x / n == r).map(|x| mp[x % n]).collect();
            if t.saturated { Vec::new() } else { own_hydrogen(&one, cname, &joints) }
        })
        .collect();
    let said = |l: &str| (0..k).any(|r| mp.iter().zip(&locants[r * n..]).any(|(a, x)| own[r].contains(a) && x == l));
    Some((t, t.atoms.iter().map(|a| a.1).filter(|l| said(&l.replace('′', "'").replace('″', "''"))).collect()))
}

/// A name with its composite locants written as primed ones, the way it is read: "[1¹,2¹:2⁴,3¹-
/// terphenyl]-1⁴,3³-diol" → "[1,1′:4′,1″-terphenyl]-4,3″-diol", "N¹⁴,N³⁴-diphenyl…" →
/// "N⁴,N⁴″-diphenyl…". None for a name with no such assembly.
pub(crate) fn with_primes(name: &str) -> Option<String> {
    const SUP: &str = "⁰¹²³⁴⁵⁶⁷⁸⁹";
    let c: Vec<char> = name.chars().collect();
    // The numeral of an assembly, right after a composite locant and a hyphen.
    let raised = |x: char| SUP.chars().position(|s| s == x).map(|d| char::from(b'0' + d as u8)).or_else(|| crate::hetero::SUP_LETTERS.iter().find(|l| l.1 == x).map(|l| l.0));
    let lower = name.to_lowercase();
    // (Not "N³-tert-butyl…" and "1¹-tert-butyl…": a butyl group.)
    let numeral = |i: usize, w: &str| {
        let head = lower[..i].trim_end_matches(|x| raised(x).is_some());
        head.len() < i && head.ends_with(|x: char| x.is_ascii_digit()) && !lower[i + 1 + w.len()..].starts_with("t-")
    };
    let rings = NUMERALS.iter().enumerate().skip(3).filter_map(|(k, w)| lower.match_indices(&format!("-{w}")).any(|(i, _)| numeral(i, w)).then_some(k)).max()?;
    let mut out = String::new();
    let mut i = 0;
    // Inside the descriptor of a von Baeyer or spiro name the raised numbers are bridgeheads.
    let mut skip = 0i32;
    while i < c.len() {
        let x = c[i];
        if skip > 0 {
            skip += i32::from("[(".contains(x)) - i32::from("])".contains(x));
            out.push(x);
            i += 1;
            continue;
        }
        if x == '[' && (out.ends_with("cyclo") || out.ends_with("spiro")) {
            skip = 1;
            out.push(x);
            i += 1;
            continue;
        }
        let digit = x.is_ascii_digit() && x != '0' && !(i > 0 && (c[i - 1].is_ascii_digit() || c[i - 1] == 'λ'));
        let mut e = i + 1;
        while e < c.len() && raised(c[e]).is_some() {
            e += 1;
        }
        if digit && e > i + 1 && raised(c[i + 1]).is_some_and(|r| r.is_ascii_digit()) {
            let ring = x.to_digit(10)? as usize;
            if ring <= rings {
                let at: String = c[i + 1..e].iter().filter_map(|&y| raised(y)).collect();
                let n = at.find(|y: char| !y.is_ascii_digit()).unwrap_or(at.len());
                out += &at[..n];
                out.extend(std::iter::repeat_n('′', ring - 1));
                out += &at[n..];
                i = e;
                continue;
            }
        }
        // "N¹⁴": the nitrogen atom on place 4 of ring 1.
        if x == 'N' && e > i + 2 && raised(c[i + 1]).is_some_and(|r| matches!(r, '1'..='9')) && raised(c[i + 1])?.to_digit(10)? as usize <= rings {
            out.push('N');
            out.extend(&c[i + 2..e]);
            out.extend(std::iter::repeat_n('′', raised(c[i + 1])?.to_digit(10)? as usize - 1));
            i = e;
            continue;
        }
        out.push(x);
        i += 1;
    }
    (out != name).then_some(out)
}

/// A name on an assembly with its rings counted from the other end, where the assembly is the
/// same from both ends: "2′-methyl(1,1′-biphenyl)-3,3′-diyl" → "2-methyl(1,1′-biphenyl)-3′,3-diyl".
/// (Only single primes, as many as the ring has.)
pub(crate) fn turned(name: &str) -> Option<String> {
    let (k, at) = NUMERALS.iter().enumerate().skip(2).find_map(|(k, w)| name.find(&format!("-{w}")).map(|i| (k, i)))?;
    let from = name[..at].len() - name[..at].chars().rev().take_while(|c| c.is_ascii_digit() || matches!(c, ',' | ':' | '′')).map(char::len_utf8).sum::<usize>();
    let flip = |l: &str| -> Option<String> {
        let n = l.find('′').unwrap_or(l.len());
        let primes = l[n..].chars().count();
        (primes < k).then(|| format!("{}{}", &l[..n], "′".repeat(k - 1 - primes)))
    };
    let mut ends: Vec<Vec<String>> = Vec::new();
    for joint in name[from..at].split(':') {
        ends.push(joint.split(',').map(str::to_string).collect());
    }
    let mut other: Vec<Vec<String>> = Vec::new();
    for joint in ends.iter().rev() {
        other.push(joint.iter().rev().map(|l| flip(l)).collect::<Option<_>>()?);
    }
    if ends.len() + 1 != k || ends != other {
        return None;
    }
    let mut out = String::new();
    let mut depth = 0i32;
    let mut run = String::new();
    for (i, c) in name.char_indices().chain([(name.len(), ' ')]) {
        if depth == 0 && !(from..at).contains(&i) && (c.is_ascii_digit() || (c == '′' && !run.is_empty())) {
            run.push(c);
            continue;
        }
        if !run.is_empty() {
            out.push_str(&flip(&run)?);
            run.clear();
        }
        depth += i32::from(matches!(c, '(' | '[' | '{')) - i32::from(matches!(c, ')' | ']' | '}'));
        if i < name.len() {
            out.push(c);
        }
    }
    Some(out)
}

/// A composite locant written as the primed one the reader works with: "1⁴" → "4", "3³ᵃ" → "3″a".
pub(crate) fn primed(label: &str) -> Option<String> {
    let (ring, at) = crate::hetero::composite(label)?;
    let n = at.find(|c: char| !c.is_ascii_digit()).unwrap_or(at.len());
    Some(format!("{}{}{}", &at[..n], "′".repeat(ring as usize - 1), &at[n..]))
}

/// Usual words for assemblies, said with their locants: "p-terphenyl" → "1,1′:4′,1″-terphenyl",
/// "terpyridine" → "2,2′:6′,2″-terpyridine", "terthiophene" → "2,2′:5′,2″-terthiophene"; and
/// the locants of one put where they belong: "[2,2′:5′,2″]-terthiophene", "2,2′;6′,2″-…",
/// "1(1),2(1):2(4),3(1)-terphenyl".
pub(crate) fn words(name: &str) -> Option<String> {
    let lower = name.to_lowercase();
    if !NUMERALS[3..].iter().any(|w| lower.contains(w)) || lower.len() != name.len() {
        return None;
    }
    const RINGS: [(&str, &str); 6] = [("phenyl", ""), ("pyridin", "26"), ("thiophen", "25"), ("thien", "25"), ("furan", "25"), ("pyrrol", "25")];
    let mut out = name.to_string();
    let mut changed = false;
    for (k, numeral) in NUMERALS.iter().enumerate().skip(3) {
        // The locants the wrong side of a mark, or with another sign between them.
        let word = format!("-{numeral}");
        let mut from = 0;
        while let Some(i) = out.to_lowercase().get(from..).and_then(|t| t.find(&word)).map(|i| i + from) {
            from = i + word.len();
            // (A mark that closes round the locants, not round the last raised figure.)
            let closed = out[..i].ends_with(']') || (out[..i].ends_with(')') && !out[..i - 1].rfind('(').is_some_and(|o| out[..o].ends_with(|c: char| c.is_ascii_digit())));
            let stop = if closed { i - 1 } else { i };
            let is = |c: char| c.is_ascii_digit() || matches!(c, ',' | ':' | ';' | '\'' | '′' | '″' | '‴' | '’' | '”' | '"') || matches!(c, '(' | ')');
            let mut st = stop;
            while let Some(c) = out[..st].chars().next_back().filter(|&c| is(c)) {
                if closed && matches!(c, '(' | ')') {
                    break;
                }
                st -= c.len_utf8();
            }
            let given = out[st..stop].to_string();
            let mut given_at = st;
            let mut text = given.clone();
            // "1(1),2(1):2(4),3(1)-": the raised figures of composite locants in marks.
            if !closed && given.contains('(') {
                let t = given.trim_start_matches('(');
                given_at += given.len() - t.len();
                let plain: Option<Vec<String>> = t
                    .split([',', ':', ';'])
                    .map(|l| {
                        let (r, at) = l.strip_suffix(')')?.split_once('(')?;
                        let r: usize = r.parse().ok().filter(|r| (1..=k).contains(r))?;
                        at.chars().all(|c| c.is_ascii_digit()).then(|| format!("{at}{}", "′".repeat(r - 1)))
                    })
                    .collect();
                let Some(v) = plain.filter(|v| v.len() == 2 * (k - 1)) else { continue };
                text = v.chunks(2).map(|p| p.join(",")).collect::<Vec<_>>().join(":");
            }
            text = text.replace(';', ":");
            if text.matches(':').count() + 2 != k || text.matches(',').count() + 1 != k {
                continue;
            }
            // "[2,2′:5′,2″]-terthiophene"
            let open = closed && out[..given_at].ends_with(['[', '(']);
            if closed && !open || text == given && !open {
                continue;
            }
            let start = if open { given_at - 1 } else { given_at };
            let new = format!("{}{text}{}", &out[..start], &out[i..]);
            from = start + text.len() + word.len();
            out = new;
            changed = true;
        }
        for (ring, places) in RINGS {
            let word = format!("{numeral}{ring}");
            let mut from = 0;
            while let Some(i) = out.to_lowercase().get(from..).and_then(|t| t.find(&word)).map(|i| i + from) {
                from = i + word.len();
                let before = &out[..i];
                // ("quaterpyridine" is no "terpyridine".)
                if *numeral == "ter" && before.to_lowercase().ends_with("qua") {
                    continue;
                }
                // "tetraterphenyl", "terpyridine" in a longer word: only at the start of a name
                // part, or after a prefix.
                let bare = before.strip_suffix('-').unwrap_or(before);
                let letter = ["o", "m", "p"].iter().copied().find(|l| before.ends_with('-') && bare.strip_suffix(l).is_some_and(|r| !r.ends_with(|c: char| c.is_alphanumeric()))).or_else(|| ["α", "alpha"].iter().copied().find(|l| before.ends_with('-') && bare.ends_with(l)));
                let (first, second) = match (places, letter) {
                    ("", Some("o")) => ("1", "2"),
                    ("", Some("m")) => ("1", "3"),
                    ("", Some("p")) => ("1", "4"),
                    ("26", None) => ("2", "6"),
                    ("25", None | Some("α" | "alpha")) => ("2", "5"),
                    _ => continue,
                };
                let head = match letter {
                    Some(l) => &bare[..bare.len() - l.len()],
                    None => before,
                };
                // "2,2′:5′,2″-terthienyl": the word alone is another.
                if ring == "thien" && letter.is_none() && head.ends_with('-') {
                    if let Some(r) = out[i + word.len()..].strip_prefix("yl").filter(|r| !r.starts_with(|c: char| c.is_alphabetic())) {
                        let new = format!("{head}{numeral}thiophene{r}");
                        out = new;
                        changed = true;
                        continue;
                    }
                }
                if letter.is_none() && head.ends_with('-') && !head[..head.len() - 1].ends_with(|c: char| c.is_alphabetic() || c == ')' || c == ']') || head.ends_with(|c: char| c.is_ascii_digit() || matches!(c, '\'' | '′' | '″' | '’')) {
                    continue;
                }
                let joints: Vec<String> = (0..k - 1).map(|r| format!("{}{},{first}{}", if r == 0 { first } else { second }, "′".repeat(r), "′".repeat(r + 1))).collect();
                let hyphen = if head.ends_with(|c: char| c.is_alphabetic() || c == ')' || c == ']') { "-" } else { "" };
                // Before a suffix or "yl" the assembly stands in marks of its own.
                let mut end = i + word.len();
                let rest = &out[end..];
                let suffixed = rest.starts_with("-") && rest[1..].starts_with(|c: char| c.is_ascii_digit()) && !head.ends_with('[');
                let ring_text = if ring == "thien" { "terthiophen".replace("ter", numeral) } else { word.clone() };
                // ("terthienyl" by itself is the compound; the group has a locant, "-5-yl".)
                if ring == "thien" {
                    match out[end..].strip_prefix("yl") {
                        Some(r) if !r.starts_with(|c: char| c.is_alphabetic()) => end += 2,
                        _ => continue,
                    }
                }
                let ring_text = if ring == "thien" { format!("{ring_text}e") } else { ring_text };
                let text = format!("{hyphen}{}{}-{ring_text}{}", if suffixed { "[" } else { "" }, joints.join(":"), if suffixed { "]" } else { "" });
                let new = format!("{head}{text}{}", &out[end..]);
                from = head.len() + text.len();
                out = new;
                changed = true;
            }
        }
    }
    changed.then_some(out)
}

/// The template for an assembly of the named ring joined at the given locants.
fn built(cname: &str, l1: &str, l2: &str, dbl: bool, hetero: &[(String, u8)]) -> Option<(&'static Template, Vec<&'static str>)> {
    // A carbocycle that needs indicated hydrogen is drawn with it somewhere: only the ring
    // itself is wanted here ("3a,3'a-biindene", "2,2'-bi(1,3-dithiolylidene)").
    let one = crate::formats::expand_labels(&ring_named(cname)?);
    if one.atoms.iter().any(|a| a.el == 1) || one.atoms.len() < 3 {
        return None;
    }
    let (locs, maps) = crate::iupac::ring_numberings(&one)?;
    let mp = maps.first()?;
    let site = |l: &str| -> Option<usize> { locs.iter().position(|x| x.replace('′', "'") == l).map(|k| mp[k]) };
    let (sa, sb) = (site(l1)?, site(l2)?);
    // Two of them, joined: the whole assembly drawn out, so that its own naming settles the
    // template and the numberings.
    let n = one.atoms.len();
    let mut d = one.clone();
    for a in one.atoms.iter() {
        d.atoms.push(a.clone());
    }
    for bd in one.bonds.iter() {
        let mut nb = bd.clone();
        nb.a += n;
        nb.b += n;
        d.bonds.push(nb);
    }
    d.bonds.push(crate::doc::Bond { a: sa, b: n + sb, order: if dbl { 2 } else { 1 }, stereo: Default::default(), dbl: Default::default(), color: None, extra: None });
    let a: Vec<usize> = (0..n).collect();
    let bb: Vec<usize> = (n..2 * n).collect();
    let (tpl, orders) = name_system_as(&d, &a, &bb, sa, n + sb, false)?;
    // The rings keep the numbers this name gives them, where the joint does not have the lowest
    // ones: the groups of "2,2′-dichloro-5,5′-bipyridine" are beside the nitrogen atoms.
    let said = |x: usize| -> Option<String> {
        let l = &locs[mp.iter().position(|&y| y == x % n)?];
        Some(if x < n { l.clone() } else { second_number(l, &locs) })
    };
    let given: Vec<String> = orders.first()?.iter().map(|&x| said(x)).collect::<Option<_>>()?;
    let same = |w: &Vec<usize>| w.iter().enumerate().all(|(k, &x)| said(x).is_some_and(|l| l == tpl.atoms[k].1));
    let tpl = if orders.iter().any(same) {
        tpl
    } else {
        let els: Vec<u8> = tpl.atoms.iter().map(|x| x.0).collect();
        kept(tpl.name, &els, &given, tpl.bonds.to_vec(), tpl.saturated, tpl.indicated, ylidene(tpl), takes_endings(tpl))
    };
    let own: Vec<String> = if tpl.saturated {
        Vec::new()
    } else {
        let in_ring = |x: usize, joint: usize| own_hydrogen(&one, cname, &[joint]).into_iter().filter_map(move |k| said(k + x)).collect::<Vec<_>>();
        [in_ring(0, sa), in_ring(n, sb)].concat()
    };
    let tpl = with_heteroatoms(tpl, hetero)?;
    Some((tpl, tpl.atoms.iter().map(|a| a.1).filter(|l| own.iter().any(|x| x == l)).collect()))
}

/// The hydrocarbon assembly with the named positions replaced.
fn with_heteroatoms(tpl: &'static Template, hetero: &[(String, u8)]) -> Option<&'static Template> {
    if hetero.is_empty() {
        return Some(tpl);
    }
    let mut els: Vec<u8> = tpl.atoms.iter().map(|x| x.0).collect();
    if els.iter().any(|&e| e != 6) {
        return None;
    }
    for (l, e) in hetero {
        let k = tpl.atoms.iter().position(|x| x.1.replace('′', "'") == *l)?;
        if els[k] != 6 {
            return None;
        }
        els[k] = *e;
    }
    let locants: Vec<String> = tpl.atoms.iter().map(|x| x.1.to_string()).collect();
    let name = format!("{}{}", a_text(&els, &locants)?, tpl.name);
    Some(kept(&name, &els, &locants, tpl.bonds.to_vec(), tpl.saturated, 0, ylidene(tpl), takes_endings(tpl)))
}

#[cfg(test)]
mod tests {
    use crate::{formats, names};

    /// Each structure gets the name, and the name gives the structure back.
    fn both_ways(list: &[(&str, &str)]) {
        let mut wrong = Vec::new();
        for (smiles, name) in list {
            let d = formats::expand_labels(&formats::parse_smiles(smiles).unwrap());
            let given = names::structure_names(&d).0.unwrap_or_default();
            if given != *name {
                wrong.push(format!("{smiles}: {given}, not {name}"));
            }
            match names::name_to_structure(name) {
                Some(back) if names::same_structure(&formats::expand_labels(&back), &d) => {}
                Some(_) => wrong.push(format!("{name} reads as another structure")),
                None => wrong.push(format!("{name} is not read")),
            }
        }
        assert!(wrong.is_empty(), "{}", wrong.join("\n"));
    }

    /// Two like rings of which one is more hydrogenated than the other, or both in part
    /// (P-31.1.4.2.4, P-31.1.7, P-31.2.3.3.5).
    #[test]
    fn pairs_of_rings_with_systematic_names() {
        both_ways(&[
            ("C1COC(O1)C1OC=CO1", "4,5-dihydro-2H,2′H-2,2′-bi-1,3-dioxole"),
            ("O1CCOC(C1)C1=COCCO1", "2,3,5,5′,6,6′-hexahydro-2,2′-bi-1,4-dioxine"),
        ]);
    }

    #[test]
    fn pairs_of_rings_with_unlike_hydrogenation() {
        both_ways(&[
            // One benzene ring is left: hydro prefixes; a ring without one beside it, a group.
            ("CC1CCC(=CC1)c1ccccc1", "4-methyl-2,3,4,5-tetrahydro-1,1′-biphenyl"),
            ("O=C1C=C(CCC1)c1ccc(F)cc1", "4′-fluoro-5,6-dihydro[1,1′-biphenyl]-3(4H)-one"),
            ("O=C1C=CC(=O)C(=C1)c1ccc(Cl)cc1", "4′-chloro[1,1′-biphenyl]-2,5-dione"),
            ("FC1CCC(CC1)c1ccccc1", "(4-fluorocyclohexyl)benzene"),
            // None is left: the saturated assembly with endings.
            ("CC1CCC(=CC1)C1=CCCCC1", "4-methyl[1,1′-bi(cyclohexane)]-1,1′-diene"),
            ("OC1CCCCC1C1=CCCCC1", "[1,1′-bi(cyclohexan)]-1′-en-2-ol"),
            ("BrC1=CC(C=C1)=C1C=CC=C1", "3-bromo[1,1′-bi(cyclopentylidene)]-2,2′,4,4′-tetraene"),
            // Rings with heteroatoms and rings of several rings.
            ("CN1CCC(CC1)c1ccccn1", "1′-methyl-1′,2′,3′,4′,5′,6′-hexahydro-2,4′-bipyridine"),
            ("OC(=O)C1CCN(CC1)c1ccc(Cl)cn1", "5′-chloro-3,4,5,6-tetrahydro-2H-[1,2′-bipyridine]-4-carboxylic acid"),
            ("O=C1NC=C(C=C1)c1ccncc1", "[3,4′-bipyridin]-6(1H)-one"),
            ("C1CCC(N1)c1cccn1C", "1′-methyl-2,3,4,5-tetrahydro-1H,1′H-2,2′-bipyrrole"),
            // Indicated hydrogen on the atom the rings are joined at, where that is the lowest.
            ("C1CC=NC1c1ccc[nH]1", "3′,4′-dihydro-1H,2′H-2,2′-bipyrrole"),
            ("C1Cc2ccccc2C1C1CCc2ccccc12", "2,2′,3,3′-tetrahydro-1H,1′H-1,1′-biindene"),
            ("C1CC(Oc2ccccc12)C1=CC(=O)c2ccccc2O1", "3,4-dihydro-2H,4′H-[2,2′-bi-1-benzopyran]-4′-one"),
            // Rings of a spiro system with double bonds of their own.
            ("C1CC2(CC1)CC=C(CC2)C1=CCC2(CCCC2)CC1", "[8,8′-bi(spiro[4.5]decane)]-7,7′-diene"),
            // Two rings joined at nitrogen atoms.
            ("O=C1CCCN1n1cccc1", "4,5-dihydro[1,1′-bipyrrol]-2(3H)-one"),
            ("c1ncnn1-n1cnnc1", "1,4′-bi-1,2,4-triazole"),
            ("C1CN(N=N1)n1nccn1", "4,5-dihydro-1,2′-bi-1,2,3-triazole"),
            // Joined at an atom of two rings.
            ("C1c2ccccc2-c2ccc(cc12)C12C=CC=CC1=Cc1ccccc21", "9H-2,4′a-bifluorene"),
            ("N=1N(C=C2C=CC=CC12)C34C=NN=C4C=CC=C3", "2,3′a-biindazole"),
            ("Cc1ccc2NC(=O)C(O)(c2c1)c1c[nH]c2ccccc12", "3′-hydroxy-5′-methyl-1′,3′-dihydro-1H,2′H-[3,3′-biindol]-2′-one"),
            ("O=C1C=C(C(=O)c2ccccc12)c1cccc2ccccc12", "[1,2′-binaphthalene]-1′,4′-dione"),
            // Joined where no hydrogen is left to name.
            ("C12(C=CC=C1C=CC=C2)C12C=CC=C1C=CC=C2", "3a,3′a-biindene"),
            // Joined by a double bond.
            ("C1(=C2c3ccsc3-c3sccc23)c2ccsc2-c2sccc12", "4,4′-bi(cyclopenta[1,2-b:5,4-b′]dithiophenylidene)"),
            ("Cc1ccc2NC(=O)C(c2c1)=C1C(=O)Nc2ccccc12", "[3(3′)Ξ]-5-methyl[3,3′-biindolylidene]-2,2′(1H,1′H)-dione"),
            ("Cc1ccc2NC(=O)/C(c2c1)=C1/C(=O)c2ccccc2N1", "[2(3′)Z]-5′-methyl[2,3′-biindolylidene]-2′,3(1H,1′H)-dione"),
            ("CN1C2C(CCC=C2c2ccccc12)=C1CCC=C2C1=Nc1ccccc12", "[1(1′)Ξ]-9-methyl-2,2′,3,3′,9,9a-hexahydro-1,1′-bicarbazolylidene"),
        ]);
    }

    /// Rows of rings, heteroatoms written before the brackets, and more than twenty hydro atoms.
    #[test]
    fn rows_of_rings_with_unlike_hydrogenation() {
        both_ways(&[
            ("Fc1ccc(cc1)C1CCC(CC1)c1ccccc1", "1⁴-fluoro-2¹,2²,2³,2⁴,2⁵,2⁶-hexahydro-1¹,2¹:2⁴,3¹-terphenyl"),
            ("O=C1C(C)=C(C(=O)C(=C1)c1ccccc1)c1ccccc1", "2⁴-methyl[1¹,2¹:2³,3¹-terphenyl]-2²,2⁵-dione"),
            ("C1CCC(CC1)(C1=CCCCC1)C1=CCCCC1", "[1¹,2¹:2¹,3¹-tercyclohexane]-1¹,3¹-diene"),
            // Two rings on one atom: groups on the ring between them.
            ("Cc1ccc(cc1)C1(CCCCC1)c1ccccc1", "1-methyl-4-(1-phenylcyclohexyl)benzene"),
        ]);
    }

    /// One oxide of a ring nitrogen is named by its class (P-62.5), in an assembly too.
    #[test]
    fn oxides_of_ring_pairs() {
        both_ways(&[
            ("[O-][n+]1ccccc1-c1ccccn1", "2,2′-bipyridine 1-oxide"),
            ("[O-][n+]1ccccc1C1CCCCN1", "1′,2′,3′,4′,5′,6′-hexahydro-2,2′-bipyridine 1-oxide"),
            ("[O-][n+]1c(cccc1-c1ccccn1)-c1ccccn1", "1²,2²:2⁶,3²-terpyridine 2¹-oxide"),
            ("[O-][n+]1ccsc1-c1nccs1", "2,2′-bi-1,3-thiazole 3-oxide"),
            ("[O-][N+]1=CCOC(F)=C1C1=COCC=N1", "2-fluoro-6H,6′H-3,3′-bi-1,4-oxazine 4-oxide"),
            ("[O-][N+]1=NN(C=C1)n1cc(C)nn1", "4′-methyl-1,1′-bi-1,2,3-triazole 3-oxide"),
        ]);
        for (name, smiles) in [
            ("4,4'-bipyridine 1,1'-dioxide", "[O-][n+]1ccc(cc1)-c1cc[n+]([O-])cc1"),
            ("2,2'-bipyridyl N,N'-dioxide", "[O-][n+]1ccccc1-c1cccc[n+]1[O-]"),
            ("2,2'-bipyridine N-oxide", "[O-][n+]1ccccc1-c1ccccn1"),
            ("quinoxaline 1,4-dioxide", "[O-][n+]1cc[n+]([O-])c2ccccc12"),
        ] {
            let d = names::typed_name(name).ok().unwrap_or_else(|| panic!("{name} is not read"));
            assert!(names::same_structure(&formats::expand_labels(&d), &formats::expand_labels(&formats::parse_smiles(smiles).unwrap())), "{name}");
        }
        // (Which of two unlike nitrogen atoms is not said.)
        assert!(names::typed_name("2,4'-bipyridine N-oxide").is_err());
    }

    /// The λ marks of the rings of a pair stand in front of its name (P-14.1.3), and belong to
    /// the ring they are given for in a name that is no pair's.
    #[test]
    fn sulfones_of_ring_pairs() {
        both_ways(&[
            ("O=S1(=O)C=CSC1C1SC=CS1(=O)=O", "[1λ⁶,1′λ⁶-2,2′-bi-1,3-dithiole]-1,1,1′,1′(2H,2′H)-tetrone"),
            ("O=S1(=O)C(C)=CSC1C1SC=CS1", "5′-methyl-2H-[1′λ⁶-2,2′-bi-1,3-dithiole]-1′,1′(2′H)-dione"),
            ("O=S1(=O)CCC(C1)C1CCS(=O)(=O)C1", "[1λ⁶,1′λ⁶-3,3′-bithiolane]-1,1,1′,1′-tetrone"),
            ("O=S1CCC(C1)C1CCSC1", "[1λ⁴-3,3′-bithiolan]-1-one"),
        ]);
        for (name, smiles) in [
            ("[1′λ⁶-2,2′-bi-1λ⁶,3-dithiole]-1,1,1′,1′(2H,2′H)-tetrone", "O=S1(=O)C=CSC1C1SC=CS1(=O)=O"),
            ("2,2'-bi(1λ⁶,3-dithiane)-1,1,1',1'-tetrone", "O=S1(=O)CCCSC1C1SCCCS1(=O)=O"),
            ("3-(5-chlorothiophen-2-yl)-1λ⁶-thiolane-1,1-dione", "Clc1ccc(s1)C1CCS(=O)(=O)C1"),
            ("2-(thiolan-3-yl)-1H-1λ⁶-thiophene-1,1-dione", "O=S1(=O)C=CC=C1C1CCSC1"),
            ("1,1-dimethyl-3-[(1λ⁴-thian-3-yl)oxy]-1λ⁴-thiane", "CS1(C)CCCC(C1)OC1CCC[SH2]C1"),
            // (A double bond between the rings only where the hydrogen stated leaves no other way.)
            ("[1λ⁶,1'λ⁶-2,2'-bi-1,3-dithiole]-1,1,1',1'-tetrone", "O=S1(=O)C=CSC1C1SC=CS1(=O)=O"),
            ("1,1'-diethyl-1,1'-dihydro-4,4'-bipyridine", "CCN1C=CC(C=C1)=C1C=CN(CC)C=C1"),
        ] {
            let d = names::typed_name(name).ok().unwrap_or_else(|| panic!("{name} is not read"));
            assert!(names::same_structure(&formats::expand_labels(&d), &formats::expand_labels(&formats::parse_smiles(smiles).unwrap())), "{name}");
        }
    }

    /// A charged nitrogen atom with four single bonds, at the joint of two rings or where two
    /// rings meet, has no part in the double bonds of its ring (P-73.1.2).
    #[test]
    fn cations_of_ring_pairs() {
        both_ways(&[
            ("C[N+]1(C=Cc2cc(F)ccc12)c1cccc2[nH]ccc12", "5-fluoro-1-methyl-1′H-[1,4′-biindol]-1-ium"),
            ("[NH+]1(C=Cc2ccccc12)c1cccc2[nH]ccc12", "1′H-[1,4′-biindol]-1-ium"),
            ("C[N+]1(CC=CC=C1)[N+]1(C)CC=CC=C1", "1,1′-dimethyl-2H,2′H-[1,1′-bipyridine]-1,1′-diium"),
            ("Clc1cccnc1-c1ccc[n+](C)c1", "3-chloro-1′-methyl[2,3′-bipyridin]-1′-ium"),
            ("C1C=CC=C2C=CC=C[NH+]12", "4H-quinolizin-5-ium"),
        ]);
    }

    /// Names in small letters, as the units of a longer name come to the reader.
    #[test]
    fn hydrogen_of_ring_pairs_in_small_letters() {
        for (name, smiles) in [
            ("2'h-1,4'-bi-1,2,3-triazole", "C1=CN(N=N1)C2=NNN=C2"),
            ("1h,3'h-2,4'-bibenzimidazole", "N1C(=NC=2C=CC=CC12)C3=CC=CC=4N=CNC34"),
            ("7'ah-3a,4'-bibenzimidazole", "N1=CN=C2C=CC=CC12C3=CC=CC4N=CN=C34"),
            ("4,4'-sulfanediylbis(2'H-1,4'-bi-1,2,3-triazole)", "S(C1=CN(N=N1)C2=NNN=C2)C3=CN(N=N3)C4=NNN=C4"),
            ("5',5'''-oxybis(2,5-dihydro-2'H-1,3'-bipyrazole)", "O(C1=NNC(=C1)N2NC=CC2)C3=NNC(=C3)N4NC=CC4"),
        ] {
            let d = crate::names::typed_name(name).unwrap_or_else(|_| panic!("{name} is not read"));
            assert_eq!(crate::names::structure_names(&d).0, crate::names::structure_names(&crate::formats::parse_smiles(smiles).unwrap()).0, "{name}");
        }
    }

    /// A nuclide right in front of a ring without a retained name, and a configuration stated for
    /// such a ring as a group.
    #[test]
    fn marks_in_front_of_systematic_ring_names() {
        both_ways(&[
            ("O1[13CH2]NCCC1", "(2-¹³C)-1,3-oxazinane"),
            ("C1(C)[13CH2]SCCS1", "2-methyl(3-¹³C)-1,4-dithiane"),
        ]);
        for (name, smiles) in [
            ("2-methyl-2-[(6S)-1,3-oxazinan-6-yl]-2H-1,3-oxazine", "CC1(OC=CC=N1)[C@@H]1CCNCO1"),
            ("3-[(2S)-1,4-dithian-2-yl]pyridine", "S1CCSC[C@@H]1c1cccnc1"),
        ] {
            let d = names::typed_name(name).ok().unwrap_or_else(|| panic!("{name} is not read"));
            let want = names::structure_names(&formats::expand_labels(&formats::parse_smiles(smiles).unwrap())).0;
            assert_eq!(names::structure_names(&formats::expand_labels(&d)).0, want, "{name}");
        }
    }

    /// Two ester groups with unlike alcohols on an assembly: each word goes to its own place.
    #[test]
    fn unlike_esters_on_ring_pairs() {
        both_ways(&[
            ("CCOC(=O)c1ccccc1-c1cccc(c1)C(=O)OC", "2-ethyl 3′-methyl [1,1′-biphenyl]-2,3′-dicarboxylate"),
            ("COC(=O)c1ccccc1-c1cccc(c1)C(=O)OCC", "3′-ethyl 2-methyl [1,1′-biphenyl]-2,3′-dicarboxylate"),
            ("CC(C)(C)OC(=O)N1CCC(CC1)C1=NC=C(C=C1)C(=O)OC", "1′-tert-butyl 5-methyl 3′,4′,5′,6′-tetrahydro[2,4′-bipyridine]-1′,5(2′H)-dicarboxylate"),
        ]);
    }
}
