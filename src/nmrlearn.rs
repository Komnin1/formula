//! Learning measured ¹H and ¹³C shifts from a report of published spectra (the format of
//! docs/NMR-DATA-REPORT-TEMPLATE.md): read each compound's SMILES and peak lists, match the
//! measured peaks to the atoms by aligning them with the rule-based prediction, and keep the
//! measured shift of each atom under the keys of its surroundings (`nmr::ShiftDb`).

use crate::formats;
use crate::nmr::{self, DbChoice, Options, ShiftDb};
use std::collections::HashMap;

/// One compound of the report.
#[derive(Clone, Debug, Default)]
pub struct Entry {
    pub id: String,
    /// DOI or reference, without the compound number.
    pub source: String,
    pub smiles: String,
    pub solvent: String,
    pub h: String,
    pub c: String,
    /// ¹⁹F, ³¹P and ¹⁵N lists (ppm from CFCl3, 85 % H3PO4 and liquid NH3).
    pub f: String,
    pub p: String,
    pub n: String,
}

/// The compound blocks of a report ("### COMPOUND" followed by "Key: value" lines).
pub fn parse_report(text: &str) -> Vec<Entry> {
    let mut out = Vec::new();
    let mut cur: Option<Entry> = None;
    for line in text.lines() {
        let l = line.trim();
        if l.starts_with("### COMPOUND") {
            if let Some(e) = cur.take() {
                out.push(e);
            }
            cur = Some(Entry::default());
            continue;
        }
        let Some(e) = cur.as_mut() else { continue };
        let Some((k, v)) = l.split_once(':') else { continue };
        let v = v.trim().to_string();
        match k.trim() {
            "ID" => e.id = v,
            "Source" => e.source = v.split(',').next().unwrap_or("").trim().to_string(),
            "SMILES" => e.smiles = v,
            "Solvent" => e.solvent = v,
            "1H" => e.h = v,
            "13C" => e.c = v,
            "19F" => e.f = v,
            "31P" => e.p = v,
            "15N" => e.n = v,
            // Printed on the nitromethane scale: the report adds the line on the NH3 scale. Unless
            // the printed values are mostly positive: then they were on the NH3 scale already.
            k if k.starts_with("15N on the liquid-NH3 scale") => {
                let printed = parse_peaks(&e.n);
                if printed.iter().filter(|x| x.lo < 0.0).count() * 2 > printed.len() {
                    e.n = v;
                }
            }
            _ => {}
        }
    }
    out.extend(cur);
    out.into_iter().filter(|e| !e.smiles.is_empty()).collect()
}

/// One measured peak: its shift (or range lo–hi) and number of nuclei (0 when not given).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ExpPeak {
    pub lo: f64,
    pub hi: f64,
    pub n: usize,
}

/// Decimal numbers in a piece of text (page numbers such as "S15" are skipped).
fn decimals(s: &str) -> Vec<f64> {
    let mut out = Vec::new();
    let b: Vec<char> = s.chars().collect();
    let mut i = 0;
    while i < b.len() {
        if b[i].is_ascii_digit() && (i == 0 || !b[i - 1].is_ascii_alphanumeric()) {
            let start = i;
            while i < b.len() && (b[i].is_ascii_digit() || b[i] == '.') {
                i += 1;
            }
            let t: String = b[start..i].iter().collect();
            if t.contains('.') {
                if let Ok(v) = t.trim_end_matches('.').parse::<f64>() {
                    // A minus sign right before the number (19F, 31P).
                    let neg = start > 0 && matches!(b[start - 1], '-' | '−') && (start < 2 || b[start - 2] == ' ' || b[start - 2] == 'δ');
                    out.push(if neg { -v } else { v });
                }
            }
        } else {
            i += 1;
        }
    }
    out
}

/// A peak list as printed ("δ 7.99 (s, 1H), 7.46–7.37 (m, 1H), …"). Anything after a ";" (a
/// following nucleus pasted on) is ignored.
pub fn parse_peaks(text: &str) -> Vec<ExpPeak> {
    let t = text.split(';').next().unwrap_or("");
    let t = t.split("NMR").next().unwrap_or(t);
    let t = t.trim_start_matches(|c: char| c == 'δ' || c.is_whitespace());
    // Items are separated by commas outside parentheses.
    let mut items = Vec::new();
    let mut depth = 0;
    let mut cur = String::new();
    for ch in t.chars() {
        match ch {
            '(' => depth += 1,
            ')' => depth -= 1,
            ',' if depth <= 0 => {
                items.push(std::mem::take(&mut cur));
                continue;
            }
            _ => {}
        }
        cur.push(ch);
    }
    items.push(cur);
    let mut out = Vec::new();
    for it in items {
        let (head, inner) = match it.find('(') {
            Some(p) => (&it[..p], &it[p..]),
            None => (it.as_str(), ""),
        };
        let mut nums = decimals(head);
        // A shift printed without decimals ("166").
        if let (true, Ok(v)) = (nums.is_empty(), head.trim().parse::<u16>()) {
            nums.push(v as f64);
        }
        let Some(&last) = nums.last() else { continue };
        // A range of negative shifts printed "−120.64–120.77": the second sign is the dash.
        let last = if nums.len() >= 2 && head.contains(['–', '-', '—']) && nums[nums.len() - 2] < 0.0 && last > 0.0 && (nums[nums.len() - 2] + last).abs() < 3.0 { -last } else { last };
        // A range "7.46–7.37": the last two numbers of the head.
        let ranged = nums.len() >= 2 && head.contains(['–', '-', '—']) && (nums[nums.len() - 2] - last).abs() < 3.0;
        let (lo, hi) = if ranged { let a = nums[nums.len() - 2]; (a.min(last), a.max(last)) } else { (last, last) };
        // Number of nuclei: the first "2H", "3H" (or "2C") that isn't part of a formula such as
        // "C6H4" or "CO2H".
        let ib: Vec<char> = inner.chars().collect();
        let mut n = 0;
        for k in 1..ib.len() {
            if !matches!(ib[k], 'H' | 'C') || !ib[k - 1].is_ascii_digit() || ib.get(k + 1).is_some_and(|c| c.is_ascii_alphanumeric()) {
                continue;
            }
            let mut s = k;
            while s > 0 && ib[s - 1].is_ascii_digit() {
                s -= 1;
            }
            if s > 0 && (ib[s - 1].is_alphanumeric() || matches!(ib[s - 1], '.' | '₂' | '₃')) {
                continue;
            }
            n = ib[s..k].iter().collect::<String>().parse().unwrap_or(0);
            break;
        }
        out.push(ExpPeak { lo, hi, n });
    }
    out
}

/// Monotonic alignment of two lists sorted from high to low: (index in `a`, index in `b`) pairs,
/// at the least total |difference|, where leaving an item unmatched costs `skip`.
fn align(a: &[f64], b: &[f64], skip: f64) -> Vec<(usize, usize)> {
    let (n, m) = (a.len(), b.len());
    let mut dp = vec![vec![f64::INFINITY; m + 1]; n + 1];
    let mut how = vec![vec![0u8; m + 1]; n + 1];
    dp[0][0] = 0.0;
    for i in 0..=n {
        for j in 0..=m {
            let d = dp[i][j];
            if !d.is_finite() {
                continue;
            }
            if i < n && j < m {
                let c = d + (a[i] - b[j]).abs();
                if c < dp[i + 1][j + 1] {
                    dp[i + 1][j + 1] = c;
                    how[i + 1][j + 1] = 1;
                }
            }
            if i < n && d + skip < dp[i + 1][j] {
                dp[i + 1][j] = d + skip;
                how[i + 1][j] = 2;
            }
            if j < m && d + skip < dp[i][j + 1] {
                dp[i][j + 1] = d + skip;
                how[i][j + 1] = 3;
            }
        }
    }
    let (mut i, mut j) = (n, m);
    let mut out = Vec::new();
    while i > 0 || j > 0 {
        match how[i][j] {
            1 => {
                out.push((i - 1, j - 1));
                i -= 1;
                j -= 1;
            }
            2 => i -= 1,
            _ => j -= 1,
        }
    }
    out.reverse();
    out
}

/// The alignment, and then what it left over: when the same few predicted and measured peaks (up
/// to 3 of each) stay unmatched in a compound that fits otherwise, they belong together, in
/// order, however far the rules are off. That is how unusual shifts are learnt.
fn align_all(a: &[f64], b: &[f64], skip: f64) -> Vec<(usize, usize)> {
    let mut pairs = align(a, b, skip);
    let left_a: Vec<usize> = (0..a.len()).filter(|i| !pairs.iter().any(|p| p.0 == *i)).collect();
    let left_b: Vec<usize> = (0..b.len()).filter(|j| !pairs.iter().any(|p| p.1 == *j)).collect();
    if left_a.len() == left_b.len() && left_a.len() <= 3 {
        pairs.extend(left_a.into_iter().zip(left_b));
        pairs.sort();
    }
    pairs
}

/// Error of an alignment as a whole: the middle of the differences, so that one unusual shift
/// doesn't make a good match look bad.
fn median_error(pairs: &[(usize, usize)], a: &[f64], b: &[f64]) -> f64 {
    let mut v: Vec<f64> = pairs.iter().map(|&(i, j)| (a[i] - b[j]).abs()).collect();
    v.sort_by(f64::total_cmp);
    v.get(v.len() / 2).copied().unwrap_or(0.0)
}

/// One learnt measurement: what it was learnt for, its surroundings, measured and rule-based shift.
#[derive(Clone, Debug)]
pub struct Sample {
    /// 1 or 13.
    pub nucleus: u8,
    pub solvent: u8,
    pub keys: nmr::EnvKeys,
    pub measured: f64,
    /// By the rules alone.
    pub rules: f64,
    /// By the rules and the corrections the peaks were matched with.
    pub predicted: f64,
    /// What the rules call the group ("CH3", "OH", …).
    pub what: String,
    /// How much it counts in the learning.
    pub weight: f64,
}

/// A predicted signal of a compound: rule-based shift, number of nuclei, surroundings.
struct Site {
    shift: f64,
    count: usize,
    keys: nmr::EnvKeys,
    what: String,
}

/// A compound of the report made ready for matching: its predicted signals and measured peaks.
pub struct Compound {
    pub source: String,
    pub id: String,
    solvent: u8,
    /// How much its measurements count: the reports hold few small molecules, which the rules are
    /// mostly used for, so these count more.
    weight: f64,
    c: Vec<Site>,
    h: Vec<Site>,
    /// Measured ¹³C shifts, from high to low.
    exp_c: Vec<f64>,
    /// Measured ¹H shifts, proton by proton from high to low, and whether the peak is narrow.
    exp_h: Vec<(f64, bool)>,
    /// ¹⁹F, ³¹P and ¹⁵N: predicted signals and measured shifts (one per signal, high to low).
    x: Vec<(u8, Vec<Site>, Vec<f64>)>,
}

/// Reads a compound of the report. None when its structure can't be used.
pub fn prepare(e: &Entry) -> Option<Compound> {
    let doc = formats::parse_smiles(&e.smiles).ok()?;
    if doc.atoms.iter().any(|a| a.label.is_some()) || doc.atoms.len() > 150 {
        return None;
    }
    let all: Vec<usize> = (0..doc.atoms.len()).collect();
    let solvent = nmr::solvent_class(&e.solvent);
    let exchange = matches!(e.solvent.as_str(), "CD3OD" | "D2O" | "TFA-d");
    let p = nmr::predict_with(&doc, &all, Options { db: DbChoice::None, exchange, solvent, all_n: true, ..Default::default() });
    let env = nmr::atom_keys(&doc);
    let sites = |peaks: &[nmr::Peak]| -> Vec<Site> {
        (peaks.iter().filter(|x| x.frac > 0.99))
            .map(|x| {
                let a = x.atoms[0];
                // Two signals of one atom (=CH2, CONH2): the one further downfield is the first.
                let more = peaks.iter().any(|y| y.atoms[0] == a && y.shift > x.shift + 1e-6);
                let less = peaks.iter().any(|y| y.atoms[0] == a && y.shift < x.shift - 1e-6);
                let which = if more { 2 } else if less { 1 } else { 0 };
                Site { shift: x.shift, count: x.count, keys: nmr::site_keys(&env[a], &x.what, which), what: x.what.clone() }
            })
            .collect()
    };
    let mut exp_c: Vec<f64> = parse_peaks(&e.c).iter().map(|x| (x.lo + x.hi) / 2.0).filter(|s| (-60.0..420.0).contains(s)).collect();
    exp_c.sort_by(|a, b| b.total_cmp(a));
    let mut exp_h = Vec::new();
    for x in parse_peaks(&e.h) {
        let n = x.n.clamp(1, 60);
        for q in 0..n {
            let s = if n == 1 { (x.lo + x.hi) / 2.0 } else { x.hi - (x.hi - x.lo) * q as f64 / (n - 1) as f64 };
            exp_h.push((s, x.hi - x.lo <= 0.12));
        }
    }
    exp_h.sort_by(|a, b| b.0.total_cmp(&a.0));
    let weight = match doc.atoms.iter().filter(|a| a.el != 1).count() {
        0..=7 => 25.0,
        8..=12 => 4.0,
        _ => 1.0,
    };
    let mut x = Vec::new();
    // ¹⁹F/³¹P/¹⁵N lists only from the report made for them (IDs FPS-), where the reference, the
    // scale (¹⁵N converted to liquid NH3) and the range of each value were checked; the other
    // reports print them as found.
    let checked = e.id.starts_with("FPS-");
    for (nucleus, list, peaks, range) in [(19u8, &e.f, &p.f, -320.0..200.0), (31, &e.p, &p.p, -500.0..400.0), (15, &e.n, &p.n, -400.0..1000.0)] {
        if !checked || list.is_empty() || peaks.is_empty() {
            continue;
        }
        let mut v: Vec<f64> = parse_peaks(list).iter().map(|x| (x.lo + x.hi) / 2.0).filter(|s| range.contains(s)).collect();
        v.sort_by(|a, b| b.total_cmp(a));
        v.dedup_by(|a, b| (*a - *b).abs() < 0.02);
        if !v.is_empty() {
            x.push((nucleus, sites(peaks), v));
        }
    }
    Some(Compound { source: e.source.clone(), id: e.id.clone(), solvent, weight, c: sites(&p.c), h: sites(&p.h), exp_c, exp_h, x })
}

/// The measurements of a compound, matched to its signals with the help of the corrections
/// learnt so far.
pub fn samples(m: &Compound, db: &ShiftDb) -> Vec<Sample> {
    let mut out = Vec::new();
    let now = |nucleus: u8, s: &Site| s.shift + db.lookup(nucleus, m.solvent, &s.keys).map_or(0.0, |x| x.0);
    let sample = |nucleus: u8, s: &Site, predicted: f64, measured: f64| Sample { nucleus, solvent: m.solvent, keys: s.keys.clone(), measured, rules: s.shift, predicted, what: s.what.clone(), weight: m.weight };

    // ¹³C: one measured line per set of equivalent carbons.
    let mut pc: Vec<(f64, &Site)> = m.c.iter().map(|s| (now(13, s), s)).collect();
    pc.sort_by(|a, b| b.0.total_cmp(&a.0));
    if !pc.is_empty() && !m.exp_c.is_empty() {
        let ps: Vec<f64> = pc.iter().map(|x| x.0).collect();
        let pairs = align_all(&ps, &m.exp_c, 6.0);
        // A poor overall match means the structure or the list is likely wrong.
        if pairs.len() * 10 >= ps.len() * 8 && median_error(&pairs, &ps, &m.exp_c) < 4.0 {
            for (i, j) in pairs {
                if (ps[i] - m.exp_c[j]).abs() < 60.0 {
                    out.push(sample(13, pc[i].1, ps[i], m.exp_c[j]));
                }
            }
        }
    }

    // ¹⁹F, ³¹P, ¹⁵N: one measured line per set of equivalent atoms, as for ¹³C, with wider limits:
    // the rules are rougher, and the corrections are what is to be learnt. A compound is used only
    // when the number of lines matches the number of predicted signals (else which is which is a guess).
    for (nucleus, sites, exp) in &m.x {
        let (skip, med, far) = match nucleus {
            19 => (40.0, 15.0, 80.0),
            31 => (40.0, 15.0, 80.0),
            _ => (60.0, 30.0, 150.0),
        };
        let mut pc: Vec<(f64, &Site)> = sites.iter().map(|s| (now(*nucleus, s), s)).collect();
        pc.sort_by(|a, b| b.0.total_cmp(&a.0));
        if pc.len() != exp.len() {
            continue;
        }
        let ps: Vec<f64> = pc.iter().map(|x| x.0).collect();
        let pairs = align_all(&ps, exp, skip);
        if pairs.len() == ps.len() && median_error(&pairs, &ps, exp) < med {
            for (i, j) in pairs {
                if (ps[i] - exp[j]).abs() < far {
                    out.push(sample(*nucleus, pc[i].1, ps[i], exp[j]));
                }
            }
        }
    }

    // ¹H: aligned proton by proton; a site is learnt when all its protons fall on narrow peaks.
    let mut px: Vec<(f64, usize)> = Vec::new();
    for (k, s) in m.h.iter().enumerate() {
        let v = now(1, s);
        px.extend(std::iter::repeat_n((v, k), s.count));
    }
    px.sort_by(|a, b| b.0.total_cmp(&a.0));
    if !px.is_empty() && !m.exp_h.is_empty() && m.exp_h.len().abs_diff(px.len()) <= 4 {
        let ps: Vec<f64> = px.iter().map(|x| x.0).collect();
        let es: Vec<f64> = m.exp_h.iter().map(|x| x.0).collect();
        let pairs = align_all(&ps, &es, 0.6);
        if pairs.len() * 10 >= ps.len() * 8 && median_error(&pairs, &ps, &es) < 0.35 {
            let mut per: std::collections::BTreeMap<usize, Vec<(f64, bool, f64)>> = Default::default();
            for (i, j) in pairs {
                per.entry(px[i].1).or_default().push((es[j], m.exp_h[j].1, ps[i]));
            }
            for (k, v) in per {
                if v.len() != m.h[k].count || !v.iter().all(|x| x.1) {
                    continue;
                }
                let mean = v.iter().map(|x| x.0).sum::<f64>() / v.len() as f64;
                if v.iter().all(|x| (x.0 - mean).abs() <= 0.1) {
                    out.push(sample(1, &m.h[k], v[0].2, mean));
                }
            }
        }
    }
    out
}

/// How corrections are learnt.
#[derive(Clone, Copy, Debug)]
pub struct Learning {
    /// How much evidence a correction needs before it counts (about that many measurements
    /// halve it): for the atoms around, the same in one solvent, and single paths.
    pub doubt: [f64; 3],
    /// Differences beyond this (ppm, ¹H and ¹³C) lose weight: likely a peak matched wrongly.
    pub outlier: [f64; 2],
    pub passes: usize,
    /// Articles a correction must come from at least.
    pub articles: u32,
    /// Corrections smaller than this (ppm, ¹H and ¹³C) aren't kept.
    pub least: [f64; 2],
    /// How much each shift of `known_compounds` counts.
    pub known: f64,
    /// For ¹⁹F, ³¹P and ¹⁵N: evidence needed (as `doubt`), outlier limit and smallest correction
    /// kept (ppm, one per nucleus).
    pub doubt_x: [f64; 3],
    pub outlier_x: [f64; 3],
    pub least_x: [f64; 3],
    /// ¹⁹F/³¹P/¹⁵N corrections start at this level of surroundings (0: the kind of group), per
    /// nucleus: measured best on held-out articles (³¹P and ¹⁵N from the first level).
    pub x_from: [usize; 3],
    /// ¹⁹F/³¹P/¹⁵N: largest correction of one key (ppm). A wrongly matched series of compounds
    /// can't then pull everything that shares its surroundings far off.
    pub cap_x: [f64; 3],
    /// ¹⁹F/³¹P/¹⁵N: `doubt_x` times this, per nucleus.
    pub scale_x: [f64; 3],
}

impl Default for Learning {
    fn default() -> Self {
        Learning { doubt: [2.0, 10.0, 50.0], outlier: [0.3, 4.0], passes: 15, articles: 2, least: [0.005, 0.05], known: 5.0, doubt_x: [2.0, 10.0, 50.0], outlier_x: [6.0, 6.0, 12.0], least_x: [0.1, 0.1, 0.2], x_from: [0, 1, 1], cap_x: [10.0, 10.0, 30.0], scale_x: [1.0, 10.0, 1.0] }
    }
}

/// The "article" of `known_compounds`.
const KNOWN: &str = "well-known shifts";

/// Corrections from samples (grouped by article). All corrections are fitted together so that
/// their sums come as close as possible to measured − rules (ridge regression, one correction
/// after the other, several passes). Samples with the same surroundings in one article share
/// their weight, so that a long series of similar compounds doesn't count more than others.
pub fn build_db(articles: &[(&str, &[Sample])], o: Learning) -> ShiftDb {
    let fit = |nucleus: u8| {
        let xi = match nucleus {
            19 => Some(0),
            31 => Some(1),
            15 => Some(2),
            _ => None,
        };
        let doubt = match xi {
            Some(i) => o.doubt_x.map(|d| d * o.scale_x[i]),
            None => o.doubt,
        };
        let mut index: HashMap<u64, u32> = HashMap::new();
        let mut keys: Vec<(u64, f64, u32, u32, u32)> = Vec::new(); // key, doubt, articles, last article, real articles
        let mut rows: Vec<(u32, u32)> = Vec::new(); // (correction, sample)
        let (mut left, mut share) = (Vec::new(), Vec::new());
        for (art, (name, ss)) in articles.iter().enumerate() {
            let mut same: HashMap<u64, usize> = HashMap::new();
            for s in ss.iter().filter(|s| s.nucleus == nucleus) {
                *same.entry(s.keys.tree[3]).or_default() += 1;
            }
            for s in ss.iter().filter(|s| s.nucleus == nucleus) {
                let row = left.len() as u32;
                left.push(s.measured - s.rules);
                share.push(s.weight / (same[&s.keys.tree[3]] as f64).sqrt());
                let solvent = if s.solvent != 0 { nmr::LEVELS } else { 0 };
                for (i, k) in nmr::db_keys(nucleus, s.solvent, &s.keys).enumerate() {
                    // ¹⁹F/³¹P/¹⁵N: no correction for the kind of group alone (level 0, and the same in
                    // one solvent): the rules' groups are broad, and one value for all of them pulls
                    // the subtypes the wrong way.
                    if let Some(n) = xi.map(|x| o.x_from[x]).filter(|n| *n > 0) && (i < n || (nmr::LEVELS..nmr::LEVELS + n).contains(&i)) {
                        continue;
                    }
                    let kind = if i < nmr::LEVELS { 0 } else if i < nmr::LEVELS + solvent { 1 } else { 2 };
                    let j = *index.entry(k).or_insert_with(|| {
                        keys.push((k, doubt[kind], 0, u32::MAX, 0));
                        keys.len() as u32 - 1
                    });
                    let e = &mut keys[j as usize];
                    if e.3 != art as u32 {
                        e.2 += 1;
                        e.3 = art as u32;
                        e.4 += (*name != KNOWN) as u32;
                    }
                    rows.push((j, row));
                }
            }
        }
        // What only a single article shows is left out: it may be a mistake, and says little about
        // other compounds.
        rows.retain(|r| keys[r.0 as usize].2 >= o.articles);
        // The samples of each correction.
        let mut start = vec![0usize; keys.len() + 1];
        rows.iter().for_each(|r| start[r.0 as usize + 1] += 1);
        (0..keys.len()).for_each(|j| start[j + 1] += start[j]);
        let mut at = start.clone();
        let mut of = vec![0u32; rows.len()];
        for (j, r) in rows {
            of[at[j as usize]] = r;
            at[j as usize] += 1;
        }
        let mut value = vec![0.0; keys.len()];
        let mut weight = share.clone();
        let far = xi.map_or(o.outlier[(nucleus == 13) as usize], |i| o.outlier_x[i]);
        for _ in 0..o.passes {
            for j in 0..keys.len() {
                let mine = &of[start[j]..start[j + 1]];
                let (mut a, mut b) = (0.0, 0.0);
                for &r in mine {
                    a += weight[r as usize] * left[r as usize];
                    b += weight[r as usize];
                }
                let mut step = (a - keys[j].1 * value[j]) / (b + keys[j].1);
                if let Some(i) = xi {
                    step = (value[j] + step).clamp(-o.cap_x[i], o.cap_x[i]) - value[j];
                }
                value[j] += step;
                mine.iter().for_each(|&r| left[r as usize] -= step);
            }
            for (w, (s, l)) in weight.iter_mut().zip(share.iter().zip(&left)) {
                *w = s * (far / f64::abs(*l).max(far));
            }
        }
        let least = xi.map_or(o.least[(nucleus == 13) as usize], |i| o.least_x[i]);
        let kept = keys.into_iter().zip(value).filter(|(k, v)| k.2 >= o.articles && v.abs() >= least);
        kept.map(|(k, v)| (k.0, (v as f32, k.4.min(255) as u8))).collect::<Vec<_>>()
    };
    let mut db = ShiftDb::default();
    std::thread::scope(|s| {
        let hs: Vec<_> = [1u8, 13, 19, 31, 15].into_iter().map(|n| s.spawn(move || fit(n))).collect();
        for h in hs {
            db.map.extend(h.join().unwrap());
        }
    });
    db
}

/// Samples of many compounds, on all processors.
pub fn samples_of(m: &[Compound], db: &ShiftDb) -> Vec<Vec<Sample>> {
    let threads = std::thread::available_parallelism().map_or(4, |n| n.get());
    let part = m.len().div_ceil(threads).max(1);
    std::thread::scope(|s| {
        let hs: Vec<_> = m.chunks(part).map(|c| s.spawn(move || c.iter().map(|x| samples(x, db)).collect::<Vec<_>>())).collect();
        hs.into_iter().flat_map(|h| h.join().unwrap()).collect()
    })
}

/// Well-known shifts in CDCl3 of acids, H-bonded phenols and ammonium ions (O–H, N–H) and of
/// methyl compounds: hardly any article reports such simple ones, and what is learnt from others
/// doesn't fit them.
fn known_compounds(weight: f64) -> Vec<Sample> {
    let mut out = Vec::new();
    for (smiles, shift) in [
        ("CC(C)=[NH+]C", 13.0),
        ("C[NH+](C)C", 11.5),
        ("CC[NH+](CC)CC", 11.7),
        ("c1cc[nH+]cc1", 14.5),
        ("CC(O)=CC(C)=O", 15.5),
        ("O=Cc1ccccc1O", 11.0),
        ("CC(=O)c1ccccc1O", 12.2),
        ("COC(=O)c1ccccc1O", 10.8),
        ("CS(=O)(=O)O", 11.0),
        ("CC=NO", 9.5),
        ("CC(O)=O", 11.5),
        ("CCC(O)=O", 11.5),
        ("OC(=O)c1ccccc1", 12.0),
    ] {
        let Some(m) = prepare(&Entry { smiles: smiles.into(), solvent: "CDCl3".into(), ..Default::default() }) else { continue };
        let Some(s) = m.h.iter().max_by(|a, b| a.shift.total_cmp(&b.shift)) else { continue };
        out.push(Sample { nucleus: 1, solvent: m.solvent, keys: s.keys.clone(), measured: shift, rules: s.shift, predicted: s.shift, what: s.what.clone(), weight });
    }
    // Iminium C–H, unlike that of the nitrones the articles report.
    for smiles in ["C[N+](C)=Cc1ccccc1", "C[N+](C)=CC"] {
        let Some(m) = prepare(&Entry { smiles: smiles.into(), solvent: "CDCl3".into(), ..Default::default() }) else { continue };
        for (what, measured) in [("CH=N⁺", 9.0), ("CH3", 3.8)] {
            let Some(s) = m.h.iter().find(|s| s.what == what && (what != "CH3" || s.count == 6 || s.shift > 2.8)) else { continue };
            out.push(Sample { nucleus: 1, solvent: m.solvent, keys: s.keys.clone(), measured, rules: s.shift, predicted: s.shift, what: s.what.clone(), weight });
        }
    }
    // ¹⁹F and ³¹P of simple compounds (CDCl3; from CFCl3 and 85 % H3PO4): articles seldom report
    // them, and what is learnt from larger molecules shouldn't move them.
    for (smiles, nucleus, measured) in [
        ("Fc1ccccc1", 19u8, -113.1),
        ("COc1ccc(F)cc1", 19, -124.0),
        ("FC(F)(F)c1ccccc1", 19, -63.0),
        ("OC(=O)C(F)(F)F", 19, -76.5),
        ("FCCCCCC", 19, -218.0),
        ("Cc1ccc(F)cc1", 19, -118.4),
        ("FC1CCCCC1", 19, -172.6),
        ("OCC(F)(F)F", 19, -77.3),
        ("c1ccc(cc1)P(c1ccccc1)c1ccccc1", 31, -6.0),
        ("O=P(c1ccccc1)(c1ccccc1)c1ccccc1", 31, 29.0),
        // Diphenylphosphine oxides: a long series of α-amino ones (27–34) otherwise moves the
        // shared correction so that simple ones come out 5–13 ppm too high.
        ("CP(=O)(c1ccccc1)c1ccccc1", 31, 29.6),
        ("O=P(Cc1ccccc1)(c1ccccc1)c1ccccc1", 31, 29.9),
        ("CCCCP(=O)(c1ccccc1)c1ccccc1", 31, 32.8),
        ("O=[PH](c1ccccc1)c1ccccc1", 31, 21.5),
        ("CCOP(OCC)OCC", 31, 139.0),
        ("CCOP(=O)(OCC)OCC", 31, -1.0),
        ("CP(C)C", 31, -62.0),
        ("C[P+](c1ccccc1)(c1ccccc1)c1ccccc1", 31, 22.0),
    ] {
        let Ok(doc) = formats::parse_smiles(smiles) else { continue };
        let all: Vec<usize> = (0..doc.atoms.len()).collect();
        let p = nmr::predict_with(&doc, &all, Options { db: DbChoice::None, ..Default::default() });
        let env = nmr::atom_keys(&doc);
        let peaks = if nucleus == 19 { &p.f } else { &p.p };
        let Some(x) = peaks.first() else { continue };
        let keys = nmr::site_keys(&env[x.atoms[0]], &x.what, 0);
        out.push(Sample { nucleus, solvent: 1, keys, measured, rules: x.shift, predicted: x.shift, what: x.what.clone(), weight });
    }
    for (smiles, h, c) in [("CI", 2.16, -21.0), ("CBr", 2.68, 9.6), ("CCl", 3.05, 25.6), ("CF", 4.26, 71.6), ("CO", 3.49, 50.4), ("CN", 2.45, 28.3)] {
        let Some(m) = prepare(&Entry { smiles: smiles.into(), solvent: "CDCl3".into(), ..Default::default() }) else { continue };
        for (nucleus, sites, measured) in [(1, &m.h, h), (13, &m.c, c)] {
            let Some(s) = sites.iter().find(|s| s.what == "CH3") else { continue };
            out.push(Sample { nucleus, solvent: m.solvent, keys: s.keys.clone(), measured, rules: s.shift, predicted: s.shift, what: s.what.clone(), weight });
        }
    }
    out
}

/// Learns from compounds: matches the peaks with the rules, learns corrections, matches again
/// with them, and so on.
pub fn learn(m: &[Compound], rounds: usize, o: Learning) -> ShiftDb {
    let mut db = ShiftDb::default();
    let known = known_compounds(o.known);
    for _ in 0..rounds {
        let per = samples_of(m, &db);
        let mut by: std::collections::BTreeMap<&str, Vec<Sample>> = Default::default();
        for (c, s) in m.iter().zip(per) {
            by.entry(&c.source).or_default().extend(s);
        }
        let mut arts: Vec<(&str, &[Sample])> = by.iter().map(|(k, v)| (*k, v.as_slice())).collect();
        // Twice, as what rests on one article is left out.
        arts.extend([(KNOWN, known.as_slice()); 2]);
        db = build_db(&arts, o);
    }
    db
}

/// Is this article kept out of the learning to measure errors? One in five, whole articles, so
/// that close analogues don't sit on both sides. `part` 0–4 picks which fifth.
pub fn held_out(source: &str, part: u32) -> bool {
    source.bytes().fold(0u32, |h, b| h.wrapping_mul(31).wrapping_add(b as u32)) % 5 == part
}

/// ¹⁹F/³¹P/¹⁵N predicted (rules, rules with corrections) and measured shifts of a compound, one
/// line per nucleus, for a script that compares them: id, article, nucleus, then the lists.
pub fn comparison_x(m: &Compound, db: &ShiftDb) -> String {
    let mut out = String::new();
    for (nucleus, sites, exp) in &m.x {
        let rules: Vec<String> = sites.iter().map(|s| format!("{:.2}|{}", s.shift, s.what)).collect();
        let with: Vec<String> = sites.iter().map(|s| format!("{:.2}", s.shift + db.lookup(*nucleus, m.solvent, &s.keys).map_or(0.0, |x| x.0))).collect();
        let e: Vec<String> = exp.iter().map(|x| format!("{x:.2}")).collect();
        out += &format!("{}\t{}\t{}\t{}\t{}\t{}\n", m.id, m.source, nucleus, rules.join(" ; "), with.join(" ; "), e.join(" ; "));
    }
    out
}

/// Predicted and measured shifts of a compound as text, for a script that compares them: id,
/// article, solvent, then ¹³C predicted, measured, ¹H predicted, measured (proton by proton).
pub fn comparison(m: &Compound, db: &ShiftDb) -> String {
    let list = |nucleus: u8, sites: &[Site]| {
        let mut v: Vec<(f64, &str)> = Vec::new();
        for s in sites {
            let x = s.shift + db.lookup(nucleus, m.solvent, &s.keys).map_or(0.0, |x| x.0);
            v.extend(std::iter::repeat_n((x, s.what.as_str()), if nucleus == 1 { s.count } else { 1 }));
        }
        v.iter().map(|(x, w)| format!("{x:.3}|{w}")).collect::<Vec<_>>().join(" ; ")
    };
    let exp = |v: Vec<f64>| v.iter().map(|x| format!("{x:.3}")).collect::<Vec<_>>().join(" ; ");
    format!("{}\t{}\t{}\t{}\t{}\t{}\t{}\n", m.id, m.source, m.solvent, list(13, &m.c), exp(m.exp_c.clone()), list(1, &m.h), exp(m.exp_h.iter().map(|x| x.0).collect()))
}
