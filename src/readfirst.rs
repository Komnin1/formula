//! What is looked at before a typed name is read as it stands (`names::read_copied`): names the
//! reader would draw as another compound, and names that would lose what they say of the
//! configuration.
//!
//! "ethanol-d" has its deuterium atom on oxygen; "N,N″-(ethane-1,2-diyl)diacetohydrazide" is
//! joined at the inner nitrogen atoms; "(chloroacetyl)amino" is often written without its marks;
//! "ethyl cinnamate" is an E compound. A name that fits several compounds is refused.

use std::collections::HashMap;

use crate::doc::Doc;
use crate::formats;
use crate::readmore::{certain, lead, parts, Part, Reader};

/// What is to be done with a name instead of reading it as it stands.
pub(crate) enum First {
    /// Another name, which says the same without the trap.
    Read(String),
    /// The same, where the name as it stands would be read as another compound: this or nothing.
    Only(String),
    Drawn(Doc),
    /// It fits several compounds, or none.
    Refused,
}

/// Salts of glutamic and aspartic acid. Each molecule of the acid gives one hydrogen ion, that of
/// the carboxy group beside nitrogen, unless the name says "disodium": "sodium glutamate" is the
/// flavour enhancer, and "magnesium aspartate" has two molecules of the acid.
fn amino_diacid_salt(low: &str) -> Option<Doc> {
    let (low, water) = [" monohydrate", " hydrate"].iter().find_map(|w| low.strip_suffix(w)).map_or((low, ""), |l| (l, ".O"));
    let (metal, acid) = low.split_once(' ')?;
    let (metal, one) = metal.strip_prefix("mono").map_or((metal, false), |m| (m, true));
    let (cation, many) = match metal {
        "sodium" => ("[Na+]", 1),
        "potassium" => ("[K+]", 1),
        "lithium" => ("[Li+]", 1),
        "ammonium" => ("[NH4+]", 1),
        "magnesium" => ("[Mg+2]", 2),
        "calcium" => ("[Ca+2]", 2),
        "zinc" => ("[Zn+2]", 2),
        _ => return None,
    };
    let acid = acid.strip_prefix("hydrogen ").filter(|_| many == 1).unwrap_or(acid);
    let (centre, acid) = [("l-", "N[C@@H]"), ("d-", "N[C@H]"), ("dl-", "NC")].iter().find_map(|f| Some((f.1, acid.strip_prefix(f.0)?))).unwrap_or(("NC", acid));
    let arm = match acid.strip_prefix("di").filter(|_| many == 2).unwrap_or(acid) {
        "glutamate" => "CCC(=O)O",
        "aspartate" => "CC(=O)O",
        _ => return None,
    };
    let anion = format!(".{centre}({arm})C(=O)[O-]").repeat(many);
    (many == 1 || !one).then(|| formats::parse_smiles(&format!("{cation}{anion}{water}")).ok())?
}

/// Salts of two metals of which one holds the anions: "potassium nickel cyanide" is
/// K₂[Ni(CN)₄], "potassium iron(III) oxalate" K₃[Fe(C₂O₄)₃], "sodium aluminium fluoride"
/// cryolite. The words do not say how many ions there are, and one of each kind with the anions
/// they need would be another compound. A cyanide or nitrite that is not in the list is refused.
fn double_salt(low: &str) -> Option<First> {
    // The metal, the anion, and the complex ion they make.
    const HELD: &[(&str, &str, &str)] = &[
        ("nickel;nickel(ii)", "cyanide", "tetracyanidonickelate(ii)"),
        ("zinc", "cyanide", "tetracyanidozincate(ii)"),
        ("cadmium", "cyanide", "tetracyanidocadmate(ii)"),
        ("mercury(ii);mercuric", "cyanide", "tetracyanidomercurate(ii)"),
        ("platinum(ii)", "cyanide", "tetracyanidoplatinate(ii)"),
        ("palladium;palladium(ii)", "cyanide", "tetracyanidopalladate(ii)"),
        ("silver;silver(i)", "cyanide", "dicyanidoargentate(i)"),
        ("gold(i);aurous", "cyanide", "dicyanidoaurate(i)"),
        ("gold(iii);auric", "cyanide", "tetracyanidoaurate(iii)"),
        ("iron(iii);ferric", "cyanide", "hexacyanidoferrate(iii)"),
        ("iron(ii);ferrous", "cyanide", "hexacyanidoferrate(ii)"),
        ("cobalt;cobalt(iii);cobaltic", "cyanide", "hexacyanidocobaltate(iii)"),
        ("chromium(iii);chromic", "cyanide", "hexacyanidochromate(iii)"),
        ("cobalt;cobalt(iii);cobaltic", "nitrite", "hexanitrocobaltate(iii)"),
        ("iron(iii);ferric", "oxalate", "tris(oxalato)ferrate(iii)"),
        ("chromium;chromium(iii);chromic", "oxalate", "tris(oxalato)chromate(iii)"),
        ("cobalt(iii);cobaltic", "oxalate", "tris(oxalato)cobaltate(iii)"),
        ("aluminium;aluminum", "oxalate", "tris(oxalato)aluminate"),
        ("titanium;titanium(iv)", "fluoride", "hexafluoridotitanate(iv)"),
        ("zirconium;zirconium(iv)", "fluoride", "hexafluoridozirconate(iv)"),
        ("platinum(ii)", "chloride", "tetrachloridoplatinate(ii)"),
        ("platinum(iv)", "chloride", "hexachloridoplatinate(iv)"),
        ("palladium;palladium(ii)", "chloride", "tetrachloridopalladate(ii)"),
        ("palladium(iv)", "chloride", "hexachloridopalladate(iv)"),
        ("iridium(iv)", "chloride", "hexachloridoiridate(iv)"),
        ("iridium(iii)", "chloride", "hexachloridoiridate(iii)"),
        ("rhodium(iii)", "chloride", "hexachloridorhodate(iii)"),
        ("copper(ii);cupric", "chloride", "tetrachloridocuprate(ii)"),
        ("mercury(ii);mercuric", "chloride", "tetrachloridomercurate(ii)"),
        ("tin(iv);stannic", "chloride", "hexachloridostannate(iv)"),
        ("titanium(iv)", "chloride", "hexachloridotitanate(iv)"),
        ("platinum(ii)", "bromide", "tetrabromidoplatinate(ii)"),
        ("platinum(iv)", "bromide", "hexabromidoplatinate(iv)"),
        ("palladium;palladium(ii)", "bromide", "tetrabromidopalladate(ii)"),
        ("mercury;mercury(ii);mercuric", "iodide", "tetraiodidomercurate(ii)"),
        ("cadmium", "iodide", "tetraiodidocadmate(ii)"),
    ];
    const FIRM: [&str; 13] = ["iron", "ferr", "cobalt", "nickel", "copper(ii)", "cupric", "chrom", "mangan", "zinc", "cadmium", "platinum", "palladium", "mercur"];
    let (metals, last) = low.split_once(' ').and_then(|(a, r)| r.split_once(' ').map(|(b, l)| ([a, b], l)))?;
    let (anion, water) = last.split_once(' ').map_or((last, String::new()), |(a, w)| (a, format!(" {w}")));
    if water.contains(' ') && !water.ends_with("hydrate") {
        return None;
    }
    let one = |k: usize| (metals[k], metals[1 - k]);
    let base = |m: &str| ["lithium", "sodium", "potassium", "rubidium", "caesium", "cesium", "ammonium", "barium", "calcium", "magnesium", "strontium"].contains(&m);
    let (cation, held) = (0..2).map(one).find(|(c, h)| base(c) && !base(h))?;
    // (With potassium it is KAlF₄ as well, and a zinc chloride of every kind there is.)
    let complex = match (held, anion) {
        ("aluminium" | "aluminum", "fluoride") if ["sodium", "lithium", "ammonium"].contains(&cation) => Some("hexafluoridoaluminate"),
        ("zinc", "chloride") if cation == "ammonium" => Some("tetrachloridozincate(ii)"),
        _ => HELD.iter().find(|h| h.1 == anion && h.0.split(';').any(|m| m == held)).map(|h| h.2),
    };
    if let Some(c) = complex {
        return Some(crate::readcomplex::read(&format!("{cation} {c}{water}")).and_then(|s| formats::parse_smiles(&s).ok()).map_or(First::Refused, First::Drawn));
    }
    if ["cyanide", "nitrite", "thiocyanate"].contains(&anion) && FIRM.iter().any(|f| held.starts_with(f)) {
        return Some(First::Refused);
    }
    // Copper is copper(II) in a double sulfate. ("copper ammonium sulfate" is tetraammine-
    // copper(II) sulfate, too.)
    (held == "copper" && anion == "sulfate").then(|| if cation == "ammonium" { First::Refused } else { First::Only(format!("copper(II) {cation} sulfate{water}")) })
}

/// Names whose groups are where the usual name has them and not where its words would put them:
/// "indolylbutyric acid", with "β" or "3" for the place on indole; the salts of acetylene.
fn usual_places(low: &str) -> Option<First> {
    let bare = ["β-", "beta-", "3-"].iter().find_map(|p| low.strip_prefix(p)).or_else(|| ["γ-", "gamma-"].iter().find_map(|p| low.strip_prefix(p)).filter(|r| r.contains("but"))).unwrap_or(low);
    if let Some(acid) = bare.strip_prefix("indolyl").map(|r| r.strip_prefix("-3-").unwrap_or(r)) {
        let new = match acid {
            "acetic acid" => "(1H-indol-3-yl)acetic acid",
            "propionic acid" | "propanoic acid" => "3-(1H-indol-3-yl)propanoic acid",
            "butyric acid" | "butanoic acid" => "4-(1H-indol-3-yl)butanoic acid",
            _ => return None,
        };
        return Some(First::Only(new.to_string()));
    }
    let salt = match low {
        "calcium acetylide" => "[Ca+2].[C-]#[C-]",
        "barium acetylide" => "[Ba+2].[C-]#[C-]",
        "strontium acetylide" => "[Sr+2].[C-]#[C-]",
        "magnesium acetylide" => "[Mg+2].[C-]#[C-]",
        "silver acetylide" | "silver(i) acetylide" | "disilver acetylide" => "[Ag+].[Ag+].[C-]#[C-]",
        "copper(i) acetylide" | "cuprous acetylide" | "dicopper(i) acetylide" => "[Cu+].[Cu+].[C-]#[C-]",
        "disodium acetylide" => "[Na+].[Na+].[C-]#[C-]",
        "dilithium acetylide" => "[Li+].[Li+].[C-]#[C-]",
        "dipotassium acetylide" => "[K+].[K+].[C-]#[C-]",
        "monosodium acetylide" => "[Na+].[C-]#C",
        "monolithium acetylide" => "[Li+].[C-]#C",
        // (The ester's enolate, and not a salt of 2-ethyl-3-oxobutanoic acid.)
        _ => return low.strip_suffix(" ethylacetoacetate").filter(|m| !m.ends_with("yl")).map(|_| First::Refused),
    };
    formats::parse_smiles(salt).ok().map(First::Drawn)
}

/// Whether it goes without saying which hydrogen atoms an acid keeps in its half ester.
fn sure_of_place(h: &crate::readmore::AcidHydrogens, acid: &str) -> bool {
    h.centres == 1 || h.alike || acid.ends_with("phosphate") || acid.ends_with("phosphoric")
}

/// The acid of an ion: "phosphate" → "phosphoric acid", "phosphonite" → "phosphonous acid",
/// "methylenebis(phosphonate)" → "methylenebis(phosphonic acid)".
fn acid_of(ion: &str) -> Option<String> {
    let low = ion.to_ascii_lowercase();
    let (stem, mark) = low.strip_suffix(')').map_or((low.as_str(), ""), |s| (s, ")"));
    let (stem, ous) = stem.strip_suffix("ate").map(|s| (s, false)).or_else(|| stem.strip_suffix("ite").map(|s| (s, true)))?;
    let more = if stem.ends_with("phosph") { "or" } else if stem.ends_with("sulf") || stem.ends_with("sulph") { "ur" } else { "" };
    Some(format!("{}{more}{} acid{mark}", ion.get(..stem.len())?, if ous { "ous" } else { "ic" }))
}

/// Whether one ester group of this acid can be at one kind of place only: "malonate",
/// "propylphosphonate", but not "itaconate".
pub(crate) fn one_kind_of_place(ion: &str) -> bool {
    acid_of(ion).is_some_and(|acid| {
        let h = crate::readmore::acid_hydrogens(&acid);
        h.n > 0 && sure_of_place(&h, &ion.to_ascii_lowercase())
    })
}

/// An ester that leaves hydrogen atoms of its acid: "monoethyl phosphate", "mono(2-ethylhexyl)
/// phenylphosphonate", "monododecyl sulfate", "mono-tert-butyl succinate". Without "mono" the
/// words are those of the ion (P-65.6.3.2.3). "phosphoric acid dibutyl ester" is the acid too, as
/// with a comma in an index.
fn half_ester(name: &str, low: &str) -> Option<First> {
    if crate::smallacids::off() {
        return None;
    }
    let count = crate::readmore::acid_hydrogens;
    if let Some((acid, groups)) = low.strip_suffix(" ester").and_then(|l| l.rsplit_once(" acid ")) {
        let (head, tail) = (name.get(..acid.len())?, name.get(acid.len() + " acid ".len()..low.len() - " ester".len())?);
        // (Not "pinacol ester", of a diol.)
        if groups.contains(',') || !groups.trim_end_matches([')', ']', '}']).ends_with("yl") {
            return None;
        }
        let h = count(&format!("{head} acid"));
        let named = crate::readmore::groups_of_ester(groups);
        // ("phthalic acid methyl ester", with no number, is as a rule the ester of both groups.)
        if h.n <= named || !sure_of_place(&h, acid) || h.centres > 1 && named == 1 && !groups.starts_with("mono") {
            return None;
        }
        // (With its hydrogen atom on phosphorus, as "monoethyl phosphite".)
        if acid == "phosphorous" && named == 1 {
            let one = if groups.starts_with("mono") { tail["mono".len()..].trim_start_matches('-') } else { tail };
            return Some(First::Only(format!("{one} hydrogen phosphonate")));
        }
        let tail = ["bis", "tris", "di"].iter().find_map(|m| groups.starts_with(&format!("{m}-(")).then(|| format!("{}{}", &tail[..m.len()], &tail[m.len() + 1..]))).unwrap_or_else(|| tail.to_string());
        return Some(First::Only(format!("{head} acid, {tail} ester")));
    }
    if !low.starts_with("mono") && !low.contains(" mono") {
        return None;
    }
    let words = crate::phosphorus::split_words(name);
    let (acid, groups) = words.split_last()?;
    // The groups, without "mono".
    let mut bare: Vec<&str> = Vec::new();
    let mut of_one = false;
    for (k, g) in groups.iter().enumerate() {
        let one = g.get(..4).is_some_and(|m| m.eq_ignore_ascii_case("mono"));
        let b = if one { g[4..].trim_start_matches('-') } else { g };
        // ("monomethyl hydrogen phthalate" says itself what is left.)
        if of_one && k + 1 == groups.len() && ["hydrogen", "dihydrogen", "trihydrogen"].contains(&b) {
            return Some(First::Only(format!("{} {b} {acid}", bare.join(" "))));
        }
        // (Nor a metal with its charge: "copper(II) monobutyl phosphate" is a salt.)
        if !b.ends_with("yl") && !b.ends_with([')', ']', '}']) || crate::salts::states_charge(b) {
            return None;
        }
        of_one |= one;
        bare.push(b);
    }
    if !of_one {
        return None;
    }
    let ion = acid.to_ascii_lowercase();
    let in_marks = |g: &str| if g.starts_with(|c: char| c.is_ascii_digit()) { format!("({g})") } else { g.to_string() };
    // "monoethyl phenyl phosphonate": the second group belongs to the acid.
    if let ([one, more], true) = (&bare[..], !low.contains(" mono") && ["phosphonate", "phosphonite", "arsonate", "boronate"].contains(&ion.as_str())) {
        return Some(First::Only(format!("{one} hydrogen {}{ion}", in_marks(more))));
    }
    // "monomethyl arsonate": what is meant is methylarsonate, with the group on arsenic.
    if let ([one], "arsonate") = (&bare[..], ion.as_str()) {
        return Some(First::Only(format!("{}arsonate", in_marks(one))));
    }
    // (A phosphite with a hydrogen atom left has it on phosphorus.)
    let acid = if ion == "phosphite" { "phosphonate" } else { acid };
    let h = count(&acid_of(acid)?);
    let named: usize = bare.iter().map(|g| crate::readmore::groups_of_ester(g)).sum();
    let left = ["", "hydrogen", "dihydrogen", "trihydrogen", "tetrahydrogen"].get(h.n.checked_sub(named)?).filter(|w| !w.is_empty() && sure_of_place(&h, &acid.to_ascii_lowercase()))?;
    Some(First::Only(format!("{} {left} {acid}", bare.join(" "))))
}

pub(crate) fn first(name: &str, reader: Reader) -> Option<First> {
    let plain = crate::readmore::tidy(name);
    let low = plain.to_lowercase();
    if low.len() != plain.len() || low.len() > 600 {
        return None;
    }
    if open_places(&low) {
        return Some(First::Refused);
    }
    if carbon_without_place(&plain) {
        return Some(First::Refused);
    }
    if let Some(n) = crate::readstereo::polyene(&plain, reader) {
        return Some(First::Read(n));
    }
    if let Some(f) = front_label(&plain, reader).or_else(|| label_of_an_ion(&plain, reader)).or_else(|| labelled(&plain, reader)).or_else(|| hydrazides(&plain, reader)) {
        return Some(f);
    }
    // The usual names whose words say something else.
    const WHOLE: &[(&str, &str)] = &[
        // Ethers of glycols, as they are sold.
        ("methoxypropanol", "1-methoxypropan-2-ol"),
        // (The methyl groups are on silicon.)
        ("hexamethylcyclotrisilazane", "2,2,4,4,6,6-hexamethyl-1,3,5,2,4,6-triazatrisilinane"),
        ("octamethylcyclotetrasilazane", "2,2,4,4,6,6,8,8-octamethyl-1,3,5,7,2,4,6,8-tetrazatetrasilocane"),
        // (With sulfur between its halves, as "thiodicarbonic acid" is used.)
        ("thiodicarbonic dichloride", "2-thiodicarbonic dichloride"),
        ("thiodicarbonyl dichloride", "2-thiodicarbonic dichloride"),
        ("ethoxypropanol", "1-ethoxypropan-2-ol"),
        ("propoxypropanol", "1-propoxypropan-2-ol"),
        ("butoxypropanol", "1-butoxypropan-2-ol"),
        ("phenoxypropanol", "1-phenoxypropan-2-ol"),
        ("methoxypropyl acetate", "1-methoxypropan-2-yl acetate"),
        ("methoxybutanol", "3-methoxybutan-1-ol"),
        ("methoxyethoxymethyl chloride", "1-(chloromethoxy)-2-methoxyethane"),
        ("trimethylsilylethoxymethyl chloride", "[2-(chloromethoxy)ethyl]tri(methyl)silane"),
        ("methoxybutyl acetate", "3-methoxybutyl acetate"),
        ("tributoxyethyl phosphate", "tris(2-butoxyethyl) phosphate"),
        ("dimethoxyethyl phthalate", "bis(2-methoxyethyl) phthalate"),
        ("diethoxyethyl phthalate", "bis(2-ethoxyethyl) phthalate"),
        ("dibutoxyethyl phthalate", "bis(2-butoxyethyl) phthalate"),
        ("dibutoxyethyl adipate", "bis(2-butoxyethyl) hexanedioate"),
        ("dibutoxyethyl sebacate", "bis(2-butoxyethyl) decanedioate"),
        ("tetramethylethylenediamine", "N1,N1,N2,N2-tetramethylethane-1,2-diamine"),
        ("tetraacetylethylenediamine", "N,N'-(ethane-1,2-diyl)bis(N-acetylacetamide)"),
        // (Its four groups are on the nitrogen atoms, not on the ring.)
        ("o-phenylenediaminetetraacetic acid", "N1,N1,N2,N2-tetrakis(carboxymethyl)benzene-1,2-diamine"),
        ("m-phenylenediaminetetraacetic acid", "N1,N1,N3,N3-tetrakis(carboxymethyl)benzene-1,3-diamine"),
        ("p-phenylenediaminetetraacetic acid", "N1,N1,N4,N4-tetrakis(carboxymethyl)benzene-1,4-diamine"),
        ("1,2-phenylenediaminetetraacetic acid", "N1,N1,N2,N2-tetrakis(carboxymethyl)benzene-1,2-diamine"),
        ("1,3-phenylenediaminetetraacetic acid", "N1,N1,N3,N3-tetrakis(carboxymethyl)benzene-1,3-diamine"),
        ("1,4-phenylenediaminetetraacetic acid", "N1,N1,N4,N4-tetrakis(carboxymethyl)benzene-1,4-diamine"),
        ("indoleacetic acid", "(1H-indol-3-yl)acetic acid"),
        ("indole acetic acid", "(1H-indol-3-yl)acetic acid"),
        ("indolepropionic acid", "3-(1H-indol-3-yl)propanoic acid"),
        ("indolebutyric acid", "4-(1H-indol-3-yl)butanoic acid"),
        ("bis(trimethylsilyl)acetamide", "trimethylsilyl N-(trimethylsilyl)ethanimidate"),
        ("chloral hydrate", "2,2,2-trichloroethane-1,1-diol"),
        // (With one halogen atom in the words, and three in the compound.)
        ("thiophosphoryl chloride", "phosphorothioic trichloride"),
        ("thiophosphoryl bromide", "phosphorothioic tribromide"),
        ("thiophosphoryl fluoride", "phosphorothioic trifluoride"),
        ("thiophosphoryl trichloride", "phosphorothioic trichloride"),
        ("phosphorothioyl chloride", "phosphorothioic trichloride"),
        ("phosphorothioyl bromide", "phosphorothioic tribromide"),
        ("phosphorothioyl trichloride", "phosphorothioic trichloride"),
        ("phosphorus sulfochloride", "phosphorothioic trichloride"),
        ("phosphorus thiochloride", "phosphorothioic trichloride"),
        // (Reagents: the esters of phosphorus acids, not compounds with silicon or carbon on phosphorus.)
        ("bis(trimethylsilyl)phosphonite", "bis(trimethylsilyl) phosphonite"),
        ("diethylphosphoryl cyanide", "diethyl phosphorocyanidate"),
        // (A small "l" in front is taken for a capital "I" or a one that was copied badly.)
        ("lindane", "(1r,2R,3S,4r,5R,6S)-1,2,3,4,5,6-hexachlorocyclohexane"),
    ];
    if let Some((_, new)) = WHOLE.iter().find(|w| w.0 == low) {
        return Some(First::Read(new.to_string()));
    }
    if let Some(n) = crate::ylides::first(&low) {
        return Some(First::Read(n));
    }
    if let Some(d) = crate::nucleic::abbreviated(&plain) {
        return Some(First::Drawn(d));
    }
    if let Some(n) = crate::oldwords::other_compound(&plain, &low) {
        return Some(First::Read(n));
    }
    if let Some(d) = crate::readusual::with_configuration(&low, reader) {
        return Some(First::Drawn(d));
    }
    if let Some(d) = amino_diacid_salt(&low) {
        return Some(First::Drawn(d));
    }
    if let Some(f) = half_ester(&plain, &low) {
        return Some(f);
    }
    if let Some(f) = double_salt(&low).or_else(|| usual_places(&low)) {
        return Some(f);
    }
    // (Two ammonium ions and six nitrate ions, which the words do not say; thiamine is an ion
    // that has its chloride besides the hydrogen chloride.)
    // (And its diphosphate is an ester, not a salt.)
    if low == "thiamine tetraphosphate" {
        return Some(First::Refused);
    }
    // (And "BOP-Cl" is no chain of four atoms.)
    if ["bop-cl", "bopcl", "thiamine pyrophosphate", "thiamine diphosphate", "thiamin pyrophosphate", "thiamin diphosphate", "thiamine triphosphate", "thiamin triphosphate", "thiamine phosphate", "thiamin phosphate", "ceric ammonium nitrate", "ammonium cerium(iv) nitrate", "ammonium ceric nitrate", "thiamine hydrochloride", "thiamin hydrochloride", "vitamin b1 hydrochloride"].contains(&low.as_str()) {
        let d = crate::usualnames::compound(&low).and_then(|n| crate::formats::parse_smiles(n.strip_prefix("smi:")?).ok());
        return d.map(First::Drawn);
    }
    if let Some(f) = phthalic(&low).or_else(|| two_groups(&low)).or_else(|| four_groups(&plain, reader)) {
        return Some(f);
    }
    // ("methyl citrate" is the trimethyl ester in a catalogue and the salt of 2-methylcitric
    // acid in biochemistry.)
    if low.split_once(' ').is_some_and(|(g, a)| a == "citrate" && g.ends_with("yl") && !["mono", "di", "tri"].iter().any(|m| g.starts_with(m))) {
        return Some(First::Refused);
    }
    // "caffeine citrate": a base with one molecule of the acid, as its drugs are sold.
    if let Some(base) = low.strip_suffix(" citrate").filter(|b| !b.contains(' ') && *b != "piperazine") {
        let d = crate::readusual::with_configuration(base, reader).or_else(|| reader(base)).or_else(|| crate::readmore::read(base, reader)).map(|d| formats::expand_labels(&d));
        if let Some(d) = d.filter(|d| d.fragments().len() == 1 && d.atoms.iter().any(|a| a.el == 7) && d.atoms.iter().all(|a| matches!(a.el, 1 | 6..=9 | 16 | 17) && a.charge == 0)) {
            let both = format!("{}.OC(CC(=O)O)(CC(=O)O)C(=O)O", formats::write_smiles_stereo(&d));
            return formats::parse_smiles(&both).ok().map(First::Drawn);
        }
    }
    // "1,4-phenylenebis(oxydecane-10,1-diyl) diacrylate": put together from its parts, which
    // takes some milliseconds. The reader would look for a mark at every place of the arms.
    if low.contains("bis(") && low.contains("yl) ") {
        if let Some(d) = crate::readunits::esters(&plain, reader) {
            return Some(First::Drawn(d));
        }
    }
    // "2-chlorobenzeneethanol": the numbers are the ring's, whatever chain follows it.
    if low.contains("benzene") && low.contains(|c: char| c.is_ascii_digit()) {
        if let Some(n) = crate::readmore::by_word(&plain, crate::readmore::conjunctive) {
            return Some(First::Only(n));
        }
    }
    let mut now = plain.clone();
    if let Some(d) = crate::everyday::protected(&plain, reader) {
        return Some(First::Drawn(d));
    }
    // "N-methylthioacetamide", "Boc-methylamine", "ethylmethylcarbamic chloride".
    let mut sure = false;
    if let Some((n, only)) = crate::everyday::first(&now) {
        (now, sure) = (n, only);
    }
    if let Some(n) = on_ring_cation(&now) {
        now = n;
    }
    while let Some(n) = at_place_one(&now) {
        now = n;
    }
    for _ in 0..6 {
        match acyl_amino(&now) {
            Some(First::Read(n)) if n != now => now = n,
            Some(First::Refused) => return Some(First::Refused),
            _ => break,
        }
    }
    if let Some(n) = crate::readusual::stated(&now) {
        now = n;
    }
    (now != plain).then(|| if sure { First::Only(now) } else { First::Read(now) })
}

/// "(4-nitrobenzyl)pyridinium bromide", "phenacylpyridinium bromide": the one group is on the
/// nitrogen atom, which has its charge from it.
fn on_ring_cation(name: &str) -> Option<String> {
    let low = name.to_ascii_lowercase();
    let word = low.split(' ').next()?;
    let (ring, n) = [("isoquinolinium", 2), ("quinolinium", 1), ("pyridinium", 1)].into_iter().find(|r| word.ends_with(r.0))?;
    let head = &word[..word.len() - ring.len()];
    let marked = head.starts_with(['(', '[']) && crate::readwords::level_end(head, 1) + 1 == head.len() && head[..head.len() - 1].ends_with("yl");
    if !marked && head != "phenacyl" {
        return None;
    }
    let group = if marked { &name[..head.len()] } else { "(2-oxo-2-phenylethyl)" };
    Some(format!("{n}-{group}{}", &name[head.len()..]))
}

/// A ring whose one group has no number of its own is numbered from it (P-14.3.4.2): the numbers
/// in "chlorobenzene-4-sulfonic acid" and "4,4'-oxybis(chlorobenzene)" are those of
/// chlorobenzene, and "toluene-4-sulfonyl" has its methyl group at place 1. The name with the
/// place written out: with one number the ring is the same counted from the suffix, "4-methyl-
/// benzene-1-sulfonyl".
fn at_place_one(name: &str) -> Option<String> {
    const RINGS: [&str; 7] = ["benzene", "cyclohexane", "cyclopentane", "cyclobutane", "cyclopropane", "cycloheptane", "cyclooctane"];
    const NAMED: [(&str, &str); 7] = [
        ("toluene", "1-methylbenzene"),
        ("anisole", "1-methoxybenzene"),
        ("phenetole", "1-ethoxybenzene"),
        ("phenol", "1-hydroxybenzene"),
        ("aniline", "1-aminobenzene"),
        ("styrene", "1-ethenylbenzene"),
        ("cumene", "1-(propan-2-yl)benzene"),
    ];
    let low = name.to_ascii_lowercase();
    // "2-toluenesulfonyl": the number in front is the suffix's, too.
    if let Some(k) = low.find("-toluenesulfon").filter(|&k| k > 0 && low.get(k - 1..k).is_some_and(|n| ["2", "3", "4"].contains(&n)) && !low[..k - 1].ends_with(|c: char| c == ',' || c.is_ascii_digit())) {
        return Some(format!("{}-methylbenzene-1-{}", &name[..k], &name[k + 8..]));
    }
    let group = |g: &str| certain(&Part { at: vec!["1".into()], group: g.to_string() }).map(|p| p.group);
    // The numbers of a suffix after the ring's name, without a 1 among them.
    let suffix_at = |k: usize| {
        let (at, rest) = low[k..].strip_prefix('-').and_then(lead)?;
        (at.iter().all(|l| l != "1" && l.chars().all(|c| c.is_ascii_digit())) && rest.starts_with(|c: char| c.is_ascii_lowercase())).then_some(at)
    };
    let numbers_after = |k: usize| suffix_at(k).is_some();
    for ring in RINGS {
        for (k, _) in low.match_indices(ring).filter(|x| numbers_after(x.0 + ring.len())) {
            let head = &low[..k];
            // The group, "(trifluoromethyl)" with its marks, from the start of the word or bracket.
            let mut depth = 0i32;
            let start = head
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
            if let Some(g) = Some(&head[start..]).filter(|g| !g.is_empty()).and_then(group) {
                let end = k + ring.len();
                return Some(match suffix_at(end)?.as_slice() {
                    [one] => format!("{}{one}-{g}{ring}-1{}", &name[..start], &name[end + 1 + one.len()..]),
                    _ => format!("{}1-{g}{}", &name[..start], &name[k..]),
                });
            }
        }
    }
    for (word, new) in NAMED {
        if let Some((k, _)) = low.match_indices(word).find(|x| numbers_after(x.0 + word.len())) {
            let more = low[..k].ends_with(|c: char| c.is_ascii_lowercase() || c == ')');
            let end = k + word.len();
            return Some(match suffix_at(end)?.as_slice() {
                [one] if !more => format!("{}{one}{}-1{}", &name[..k], &new[1..], &name[end + 1 + one.len()..]),
                _ => format!("{}{}{new}{}", &name[..k], if more { "-" } else { "" }, &name[end..]),
            });
        }
    }
    // Two or three such rings on one link.
    let front = crate::readmore::descriptors(name).0.len();
    let (at, _) = lead(&low[front..])?;
    if at.len() < 2 || at.iter().any(|l| l.trim_end_matches('\'') == "1" || !l.starts_with(|c: char| c.is_ascii_digit())) {
        return None;
    }
    let open = ["bis(", "tris(", "di(", "tri("].iter().filter_map(|m| low.rfind(m).map(|k| k + m.len())).max()?;
    let unit = low[open..].strip_suffix(')')?;
    let ring = RINGS.iter().find(|r| unit.ends_with(**r))?;
    let g = group(&unit[..unit.len() - ring.len()])?;
    Some(format!("{}1-{g}{ring})", &name[..open]))
}

/// "(4-chlorophenyl)methyldiphenylphosphonium bromide": four groups on phosphorus, and not a
/// benzyl group and two more with a hydrogen atom (P-73.1.2.1), wherever the four are there.
fn four_groups(name: &str, reader: Reader) -> Option<First> {
    let low = name.to_ascii_lowercase();
    let (el, groups) = [("phosphonium", 15u8, 4), ("phosphanium", 15, 4), ("arsonium", 33, 4), ("arsanium", 33, 4), ("stibonium", 51, 4), ("sulfonium", 16, 3), ("sulfanium", 16, 3)].into_iter().find(|w| low.contains(w.0)).map(|w| (w.1, w.2))?;
    let k = [")methyl", "]methyl"].iter().find_map(|m| low.find(m)).filter(|&k| low[k + 7..].starts_with(|c: char| c.is_ascii_alphabetic()))?;
    let apart = format!("{}(methyl){}", &name[..k + 1], &name[k + 7..]);
    let d = reader(&apart).or_else(|| crate::readmore::read(&apart, reader))?;
    let d = formats::expand_labels(&d);
    let onium: Vec<usize> = (0..d.atoms.len()).filter(|&a| d.atoms[a].el == el && d.atoms[a].charge == 1).collect();
    let [a] = onium[..] else { return None };
    let methyl = d.neighbors(a).iter().any(|&c| d.atoms[c].el == 6 && d.neighbors(c).len() == 1);
    (methyl && d.implicit_h(a) == 0 && d.neighbors(a).len() == groups).then_some(First::Drawn(d))
}

/// "methylphenyl sulfide", "methylvinyl ether", "methylethyl ketone": two groups written
/// without the space between them (P-63.2.4.2, P-64.2.2.2). Taken for one, "methylphenyl" would
/// have to say where its methyl group is. "phenylmethyl ether" is a group as it stands too, and
/// "phenylethyl" is widely written for one: neither is drawn.
fn two_groups(low: &str) -> Option<First> {
    const CLASSES: [&str; 9] = ["ether", "sulfide", "sulphide", "sulfone", "sulphone", "sulfoxide", "sulphoxide", "ketone", "selenide"];
    const CHAINS: [&str; 13] = ["tert-butyl", "sec-butyl", "isobutyl", "isopropyl", "methyl", "ethyl", "propyl", "butyl", "pentyl", "hexyl", "heptyl", "octyl", "decyl"];
    const OTHERS: [&str; 7] = ["phenyl", "vinyl", "allyl", "benzyl", "cyclohexyl", "cyclopentyl", "cyclopropyl"];
    let (word, class) = low.split_once(' ')?;
    if !CLASSES.contains(&class) {
        return None;
    }
    let groups = || CHAINS.iter().chain(&OTHERS);
    // "methyl-2-naphthyl ether", "phenyl-2-thienyl ketone": the number begins the second group.
    // (But "propyl-2-yl ether" has one group.)
    let second = |r: &&str| r.starts_with(|c: char| c.is_ascii_digit()) && r.ends_with("yl") && !r.ends_with("diyl") && r.trim_start_matches(|c: char| c.is_ascii_digit() || c == '-') != "yl";
    if let Some((a, b)) = groups().find_map(|a| Some((a, word.strip_prefix(a)?.strip_prefix('-').filter(second)?))) {
        return Some(First::Only(format!("{a} {b} {class}")));
    }
    let (a, b) = groups().find_map(|a| word.strip_prefix(a).map(|r| r.trim_start_matches('-')).filter(|r| groups().any(|g| g == r)).map(|r| (*a, r)))?;
    if OTHERS.contains(&a) && CHAINS.contains(&b) {
        return Some(First::Refused);
    }
    Some(First::Only(format!("{a} {b} {class}")))
}

/// "4,4'-oxydiphthalic anhydride", "4,4'-(hexafluoroisopropylidene)diphthalic anhydride",
/// "4,4'-oxydiphthalimide": the numbers are those of phthalic acid, whose places 3 and 4 are 4
/// and 5 of the two rings together. "4,4'-biphthalic anhydride" is two of them joined.
fn phthalic(low: &str) -> Option<First> {
    const PAIRS: &[(&str, &str)] = &[
        ("4,4'-biphthalic anhydride", "O=C1OC(=O)c2cc(ccc12)-c1ccc2C(=O)OC(=O)c2c1"),
        ("4,4'-biphthalic dianhydride", "O=C1OC(=O)c2cc(ccc12)-c1ccc2C(=O)OC(=O)c2c1"),
        ("3,3'-biphthalic anhydride", "O=C1OC(=O)c2cccc(c12)-c1cccc2C(=O)OC(=O)c12"),
    ];
    if let Some((_, s)) = PAIRS.iter().find(|p| p.0 == low) {
        return formats::parse_smiles(s).ok().map(First::Drawn);
    }
    if low.contains("biphthal") {
        return Some(First::Refused);
    }
    const UNITS: [(&str, &str); 8] = [
        ("diphthalic anhydride", "2-benzofuran-1,3-dione"),
        ("diphthalic dianhydride", "2-benzofuran-1,3-dione"),
        ("bis(phthalic anhydride)", "2-benzofuran-1,3-dione"),
        ("bis[phthalic anhydride]", "2-benzofuran-1,3-dione"),
        ("bisphthalic anhydride", "2-benzofuran-1,3-dione"),
        ("diphthalimide", "1H-isoindole-1,3(2H)-dione"),
        ("bis(phthalimide)", "1H-isoindole-1,3(2H)-dione"),
        ("bisphthalimide", "1H-isoindole-1,3(2H)-dione"),
    ];
    let (head, unit) = UNITS.iter().find_map(|(e, u)| low.strip_suffix(e).map(|h| (h, *u)))?;
    let (at, link) = crate::readmore::lead(head)?;
    // (On the nitrogen atoms the numbers do not matter.)
    if at.iter().all(|l| l.starts_with('n')) {
        return None;
    }
    let place = match at.iter().map(String::as_str).collect::<Vec<_>>()[..] {
        ["3", "3'"] => "4,4'",
        ["4", "4'"] => "5,5'",
        _ => return Some(First::Refused),
    };
    Some(First::Only(format!("{place}-{link}bis({unit})")))
}

/// Names whose groups have no certain place, which the reader would give one: "4-chloromethyl-
/// benzene" may be 1-chloro-4-methylbenzene, "naphthaleneacetic acid" does not say where,
/// "hexanone" is no aldehyde, "dimethylpropanamide" may have its groups on nitrogen or carbon.
pub(crate) fn open_places(low: &str) -> bool {
    // One number before two words, of which either may be the group: only the benzene's own
    // other places tell ("1-chloro-4-methylbenzene").
    // ("2-nitro-4-chloromethylbenzene" the same way.)
    if let Some(ps) = low.strip_suffix("methylbenzene").or_else(|| low.strip_suffix("methoxybenzene")).and_then(parts) {
        let of_two = ps.last().is_some_and(|p| p.at.len() == 1 && ["fluoro", "chloro", "bromo", "iodo", "nitro", "amino", "hydroxy", "cyano", "mercapto", "azido"].contains(&p.group.as_str()));
        if of_two && ps.iter().all(|p| !p.at.is_empty() && !p.at.iter().any(|l| l == "1")) {
            return true;
        }
    }
    // ("citronitrile" is a perfumer's word for another nitrile.)
    if ["citronitrile", "naphthaleneacetic acid", "naphthylacetic acid", "naphthaleneacetonitrile", "naphthylacetonitrile", "pyridylacetic acid", "pyridineacetic acid", "thiopheneacetic acid", "thienylacetic acid", "furylacetic acid", "furanacetic acid", "nitrosomethylamine", "nitrosoethylamine"].contains(&low) {
        return true;
    }
    if !low.contains(|c: char| c.is_ascii_digit()) {
        // A ketone's place: "pentanone" (propanone and butanone have one only).
        if ["pentanone", "hexanone", "heptanone", "octanone", "nonanone", "decanone", "undecanone", "dodecanone"].iter().any(|k| low.strip_suffix(k).is_some_and(|h| !h.ends_with("cyclo") && !h.ends_with("bicyclo") && !h.contains([' ', '(']))) || low.ends_with("phenylbutanone") && low != "diphenylbutanone" {
            return true;
        }
        // Two groups of an amide with a chain: on nitrogen (as in "dimethylformamide") or carbon.
        if let Some(h) = ["propanamide", "propionamide", "butanamide", "butyramide", "pentanamide", "valeramide", "hexanamide", "octanamide"].iter().find_map(|a| low.strip_suffix(a)) {
            let two = ["dimethyl", "diethyl", "dipropyl", "diisopropyl", "dibutyl", "diphenyl", "dibenzyl", "methyl", "ethyl", "propyl", "isopropyl", "butyl", "benzyl", "phenyl"];
            return two.contains(&h);
        }
    }
    false
}

/// Whether a name that nothing reads leaves out a number of a ring: "dibromoferrocene",
/// "ferrocenedicarboxylic acid", "piperidinone", "4-methylcyclohexenone".
pub(crate) fn open_ring(low: &str) -> bool {
    if crate::metallocene::word_in(low).is_some() && !low.contains(|c: char| c.is_ascii_digit()) {
        return ["1,1'-", "1'-", "1,2,3,4,5-"].iter().any(|at| crate::names::name_to_structure(&format!("{at}{low}")).is_some());
    }
    !low.starts_with("poly") && crate::readwords::PARENTS.iter().any(|r| r.2.len() > 1 && low.strip_suffix(r.0).is_some_and(|h| h.strip_suffix('-').is_none_or(|h| !h.ends_with(|c: char| c.is_ascii_digit()))))
}

/// Groups that stand on the acetyl group they are written with: "chloroacetylamino" is
/// (chloroacetyl)amino. (On the nitrogen atom they would come after "acetyl", P-14.5.)
const ON_ACETYL: &[&str] = &[
    "chloro", "dichloro", "trichloro", "bromo", "dibromo", "tribromo", "fluoro", "difluoro", "trifluoro", "iodo", "cyano", "hydroxy", "amino", "azido", "nitro", "mercapto", "methoxy", "ethoxy",
    "phenoxy", "phenyl", "diphenyl", "triphenyl", "acetoxy", "benzyloxy", "thienyl", "(dimethylamino)", "dimethylamino",
];

/// "4-(chloroacetylamino)benzoic acid" → "4-{[(chloroacetyl)amino]}…", "phenylacetyloxy",
/// "N-chloroacetylaniline". A longer acyl group, "phenylpropanoylamino", does not say where its
/// group stands, or that it is not on nitrogen: refused.
fn acyl_amino(name: &str) -> Option<First> {
    let low = name.to_ascii_lowercase();
    let mut from = 0;
    while let Some(k) = low[from..].find("acetyl").map(|k| k + from) {
        from = k + 6;
        let after = &low[from..];
        let head = &low[..k];
        let Some(x) = ON_ACETYL.iter().filter(|x| head.ends_with(**x)).max_by_key(|x| x.len()) else { continue };
        let at = k - x.len();
        // (Nothing but a boundary or numbers of the chain before it.)
        let before = &low[..at];
        let numbers = before.len() - before.trim_end_matches(|c: char| c.is_ascii_digit() || c == ',').len();
        let (start, clear) = if before.ends_with('-') {
            let b = &before[..before.len() - 1];
            let n = b.len() - b.trim_end_matches(|c: char| c == '2' || c == ',').len();
            let outside = b.len() == n || b[..b.len() - n].ends_with(['(', '[', '{', '-', ' ']);
            if n > 0 && outside { (before.len() - 1 - n, true) } else { (at, true) }
        } else {
            (at, numbers == 0 && (before.is_empty() || before.ends_with(['(', '[', '{', ' '])))
        };
        if !clear {
            continue;
        }
        let word = if *x == "dimethylamino" { format!("(dimethylamino){}", &name[k..from]) } else { name[start..from].to_string() };
        if let Some(j) = ["amino", "oxy", "sulfanyl", "thio"].iter().find(|j| after.starts_with(**j)) {
            if after[j.len()..].starts_with("carbonyl") {
                continue;
            }
            return Some(First::Read(format!("{}[({word}){}]{}", &name[..start], &name[from..from + j.len()], &name[from + j.len()..])));
        }
        // "N-chloroacetylaniline": on the letter's own nitrogen atom.
        if name[..start].ends_with("N-") && after.starts_with(|c: char| c.is_ascii_lowercase()) {
            return Some(First::Read(format!("{}({word}){}", &name[..start], &name[from..])));
        }
    }
    const LONGER: &[&str] = &["propanoylamino", "propionylamino", "butanoylamino", "butyrylamino", "pentanoylamino", "benzoylamino"];
    for word in LONGER {
        for (k, _) in low.match_indices(word) {
            let head = &low[..k];
            for x in ["chloro", "bromo", "fluoro", "iodo", "phenyl", "methyl", "nitro", "hydroxy", "methoxy", "amino", "cyano"] {
                if head.strip_suffix(x).is_some_and(|b| b.is_empty() || b.ends_with(['(', '[', '{'])) {
                    return Some(First::Refused);
                }
            }
        }
    }
    None
}

/// A bis-hydrazide joined at the nitrogen atoms its acyl groups are on, "N,N″-…di…hydrazide"
/// (P-66.3.1.2.1): the letters of the second unit are N″ and N‴. It is the bisamide with an amino
/// group on each nitrogen atom. With "N,N′-" the two letters are those of one unit: refused.
fn hydrazides(name: &str, reader: Reader) -> Option<First> {
    let low = name.to_lowercase();
    let (rest, inner) = match name.strip_prefix("N,N''-") {
        Some(r) => (r, true),
        None => (name.strip_prefix("N,N'-")?, false),
    };
    let tail = low.trim_end_matches(')');
    let shut = &name[tail.len()..];
    let (hydrazide, amide) = [("carbohydrazide", "carboxamide"), ("acetohydrazide", "acetamide"), ("benzohydrazide", "benzamide"), ("formohydrazide", "formamide"), ("anehydrazide", "anamide"), ("enehydrazide", "enamide")]
        .into_iter()
        .find(|h| tail.ends_with(h.0))?;
    // What joins the units, before the word that says there are two.
    let body = &rest[..rest.len() - shut.len() - hydrazide.len()];
    let small = body.to_ascii_lowercase();
    let joined = ["diyl)", "diyl", "ylene)", "ylene", "carbonyl", "carbonyl)", "methylidene)", "oxy", "bis(oxy)]"].iter().any(|l| ["di", "bis("].iter().any(|m| small.contains(&format!("{l}{m}"))));
    if !joined {
        return None;
    }
    if !inner {
        return Some(First::Refused);
    }
    let twin = formats::expand_labels(&reader(&format!("N,N'-{body}{amide}{shut}"))?);
    let sites: Vec<usize> = (0..twin.atoms.len())
        .filter(|&n| {
            twin.atoms[n].el == 7 && twin.implicit_h(n) == 1 && twin.neighbors(n).len() == 2 && twin.neighbors(n).iter().any(|&c| twin.atoms[c].el == 6 && twin.neighbors(c).iter().any(|&o| twin.atoms[o].el == 8 && twin.find_bond(c, o).is_some_and(|b| twin.bonds[b].order == 2)))
        })
        .collect();
    let [a, b] = sites[..] else { return None };
    let mut d = twin.clone();
    crate::readusual::attach(&mut d, a, 7, 1);
    crate::readusual::attach(&mut d, b, 7, 1);
    crate::readusual::redrawn(&d).map(First::Drawn)
}

/// Deuterium said in the ways of catalogues, ChemDraw and PubChem: "ethanol-d", "methanol-OD",
/// "ethan(2H)ol", "toluene-d3", "trideuterio(deuteriooxy)methane".
fn labelled(name: &str, reader: Reader) -> Option<First> {
    let low = name.to_ascii_lowercase();
    if low.contains("deuterio") {
        return deuterio(name, reader);
    }
    for (mark, new) in [("(2h)ol", "(²H)ol"), ("(2h1)ol", "(²H)ol"), ("(²h₁)ol", "(²H)ol")] {
        if let Some(h) = low.strip_suffix(mark).filter(|h| h.ends_with(|c: char| c.is_ascii_alphabetic())) {
            return Some(First::Read(format!("{}{new}", &name[..h.len()])));
        }
    }
    let read = |t: &str| reader(t).or_else(|| crate::readmore::read(t, reader));
    let one_oxygen = |d: &Doc, h: &[usize]| {
        let on: Vec<usize> = (0..d.atoms.len()).filter(|&a| d.atoms[a].el == 8 && h[a] == 1).collect();
        <[usize; 1]>::try_from(on).ok().map(|[o]| HashMap::from([(o, 1)]))
    };
    for mark in ["-od", "-o-d", "-o-d1", "-(od)", "-[od]"] {
        if let Some(h) = low.strip_suffix(mark).filter(|h| h.ends_with("ol") || h.ends_with("acid") || h.ends_with("alcohol")) {
            let (s, d, hs) = plain(&read(&name[..h.len()])?)?;
            return Some(one_oxygen(&d, &hs).and_then(|at| with_deuterium(&s, &at)).map_or(First::Refused, First::Drawn));
        }
    }
    // "-d", "-d3" at the end, without a number of its own before it.
    let digits = name.len() - name.trim_end_matches(|c: char| c.is_ascii_digit()).len();
    let n: usize = if digits == 0 { 1 } else { name[name.len() - digits..].parse().ok()? };
    let stem = &name[..name.len() - digits];
    let parent = stem.strip_suffix("-d").or_else(|| stem.strip_suffix("-D").filter(|_| digits > 0))?;
    let last = parent.rsplit('-').next().unwrap_or("");
    let located = !last.is_empty() && last.chars().all(|c| c.is_ascii_digit() || matches!(c, ',' | 'N' | 'O' | 'α' | 'β' | '\''));
    if n == 0 || parent.is_empty() || located || !parent.ends_with(|c: char| c.is_ascii_alphabetic() || matches!(c, ')' | ']')) || parent.contains("-d") && parent.contains("(") && parent.contains("-d)") {
        return None;
    }
    // (A vitamin, a sugar: whatever is read with its "-d" as part of the name.)
    let (s, d, hs) = plain(&read(parent)?)?;
    if d.atoms.iter().any(|a| a.isotope != 0) || d.fragments().len() != 1 {
        return None;
    }
    let total: usize = hs.iter().sum();
    let word = parent.to_ascii_lowercase();
    let on_hetero: Vec<usize> = (0..d.atoms.len()).filter(|&a| d.atoms[a].el != 6 && hs[a] > 0).collect();
    let classes = crate::multiplic::atom_classes(&d);
    let bearing: Vec<usize> = (0..d.atoms.len()).filter(|&a| hs[a] > 0).collect();
    let alike = bearing.iter().all(|&a| classes[a] == classes[bearing[0]]);
    let mut sets: Vec<HashMap<usize, usize>> = Vec::new();
    if n == total {
        sets.push(bearing.iter().map(|&a| (a, hs[a])).collect());
    } else if n == 1 {
        // The usage of catalogues and ChemDraw: a mark after "ol", "acid", "amine" is about the
        // hydrogen atom of the group the ending names.
        let acidic = ["ol", "alcohol", "acid"].iter().any(|e| word.ends_with(e));
        if acidic && on_hetero.len() == 1 && d.atoms[on_hetero[0]].el == 8 {
            sets.push(HashMap::from([(on_hetero[0], 1)]));
        } else if (word.ends_with("amine") || word.ends_with("amide") || word.ends_with("methylaniline")) && on_hetero.len() == 1 && hs[on_hetero[0]] == 1 && d.atoms[on_hetero[0]].el == 7 {
            sets.push(HashMap::from([(on_hetero[0], 1)]));
        } else if word.ends_with("aldehyde") || (word.ends_with("formamide") || word.ends_with("formate")) && on_hetero.is_empty() {
            // (On a chain, "acetaldehyde-d", the mark may be about either carbon atom.)
            let formyl: Vec<usize> = (0..d.atoms.len())
                .filter(|&c| {
                    let nb = d.neighbors(c);
                    d.atoms[c].el == 6 && hs[c] == 1 && nb.len() == 2 && nb.iter().any(|&o| d.atoms[o].el == 8 && d.find_bond(c, o).is_some_and(|b| d.bonds[b].order == 2)) && nb.iter().any(|&r| d.atoms[r].el != 6 && d.find_bond(c, r).is_some_and(|b| d.bonds[b].order == 1) || crate::iupac::atom_in_ring(&d, r))
                })
                .collect();
            if let [c] = formyl[..] {
                sets.push(HashMap::from([(c, 1)]));
            }
        } else if word.ends_with("acetylene") || word.ends_with("yne") {
            let ends: Vec<usize> = (0..d.atoms.len()).filter(|&c| d.atoms[c].el == 6 && hs[c] == 1 && d.neighbors(c).iter().any(|&x| d.find_bond(c, x).is_some_and(|b| d.bonds[b].order == 3))).collect();
            if let [c] = ends[..] {
                sets.push(HashMap::from([(c, 1)]));
            }
        } else if alike && !acidic {
            sets.push(HashMap::from([(bearing[0], 1)]));
        }
    } else {
        sets = natural_sets(&d, &hs, &classes, n)?;
        if alike && n + 1 == total {
            sets.push(bearing.iter().enumerate().map(|(k, &a)| (a, if k == 0 { hs[a] - 1 } else { hs[a] })).filter(|x| x.1 > 0).collect());
        }
    }
    // The same atoms by symmetry are the same compound.
    let sign = |m: &HashMap<usize, usize>| {
        let mut v: Vec<(u64, usize)> = m.iter().map(|(&a, &k)| (classes[a], k)).collect();
        v.sort();
        v
    };
    sets.sort_by_key(sign);
    sets.dedup_by_key(|m| sign(m));
    Some(match &sets[..] {
        [one] => with_deuterium(&s, one).map_or(First::Refused, First::Drawn),
        _ => First::Refused,
    })
}

/// A nuclide without a locant at the very front of a name, "(²H₃)", "[13C2]": the element, how
/// many, and the rest of the name.
fn nuclide_in_front(name: &str) -> Option<(u8, usize, &str)> {
    let inner = name.strip_prefix(['(', '['])?;
    let end = inner.find([')', ']'])?;
    let (text, rest) = (&inner[..end], &inner[end + 1..]);
    let digit = |c: char| "⁰¹²³⁴⁵⁶⁷⁸⁹".chars().position(|x| x == c).or_else(|| "₀₁₂₃₄₅₆₇₈₉".chars().position(|x| x == c)).or(c.to_digit(10).map(|d| d as usize));
    let raised = text.starts_with(|c: char| "¹²³".contains(c));
    let mass: String = text.chars().take_while(|&c| digit(c).is_some()).filter_map(digit).map(|d| d.to_string()).collect();
    let tail: String = text.chars().skip_while(|&c| digit(c).is_some()).collect();
    let symbol: String = tail.chars().take_while(|c| c.is_ascii_alphabetic()).collect();
    let count = &tail[symbol.len()..];
    if mass.is_empty() || symbol.is_empty() || !count.chars().all(|c| digit(c).is_some()) {
        return None;
    }
    let mut s = symbol.to_ascii_lowercase();
    s[..1].make_ascii_uppercase();
    let el = crate::elements::by_symbol(&s)?;
    // (In plain figures "(2S)-…" is a configuration and "(2H)-…" a hydrogen atom of a ring.)
    let known = [(6, "13"), (6, "14"), (6, "11"), (7, "15"), (7, "13"), (8, "17"), (8, "18"), (9, "18")];
    if !raised && !(el == 1 && matches!(mass.as_str(), "2" | "3") && !count.is_empty() || known.contains(&(el, mass.as_str()))) {
        return None;
    }
    let n = if count.is_empty() { 1 } else { count.chars().filter_map(digit).fold(0, |a, d| a * 10 + d) };
    Some((el, n, rest))
}

/// "(¹³C₂)hexadecyltrimethylammonium", "(²H₃)-N,N-dimethyl…": a nuclide in front that does not
/// say its place among more atoms of the element than it counts (P-82.2.2.1). The reader would
/// try all places one after another, or take the lowest ones.
fn front_label(name: &str, reader: Reader) -> Option<First> {
    let (el, n, rest) = nuclide_in_front(name)?;
    if n == 0 {
        return Some(First::Refused);
    }
    let of_all = rest.starts_with('-') || rest.starts_with(|c: char| c.is_ascii_digit()) || ["N-", "N,", "O-", "S-"].iter().any(|l| rest.starts_with(l));
    let bare = rest.trim_start_matches('-');
    if el != 1 {
        if of_all {
            let d = formats::expand_labels(&reader(bare)?);
            return (d.atoms.iter().filter(|a| a.el == el).count() != n).then_some(First::Refused);
        }
        // "(¹³C₂)cholesterol", "(¹³C)stearic acid": a few atoms among many. (A label may also be
        // that of the group the name begins with, "(¹³C₂)acetyl…".)
        const SMALL: [&str; 17] = ["meth", "eth", "prop", "isoprop", "but", "isobut", "tert-but", "sec-but", "vinyl", "allyl", "acet", "form", "cyan", "carb", "trifluorometh", "tert.-but", "di"];
        let low = bare.to_ascii_lowercase();
        if el != 6 || n > 4 || SMALL.iter().any(|g| low.starts_with(g)) {
            return None;
        }
        let d = formats::expand_labels(&reader(bare)?);
        let carbons: Vec<usize> = (0..d.atoms.len()).filter(|&a| d.atoms[a].el == 6).collect();
        let classes = crate::multiplic::atom_classes(&d);
        let alike = n == 1 && carbons.iter().all(|&a| classes[a] == classes[carbons[0]]);
        return (carbons.len() > 7 && carbons.len() != n && !alike).then_some(First::Refused);
    }
    // Deuterium: the places the reader has chosen, held against those the name can mean.
    let d = formats::expand_labels(&reader(name)?);
    let marks: Vec<usize> = (0..d.atoms.len()).filter(|&a| d.atoms[a].el == 1 && d.atoms[a].isotope != 0).collect();
    if marks.len() != n || bare.contains(['²', '³']) {
        return None;
    }
    // The same compound without the label, whose like atoms are alike again.
    let mut on: HashMap<usize, usize> = HashMap::new();
    for &m in &marks {
        // ("(²H₂)hydrogen".)
        let a = d.neighbors(m).first().copied().filter(|a| !marks.contains(a))?;
        *on.entry(a - marks.iter().filter(|&&x| x < a).count()).or_insert(0) += 1;
    }
    let mut d = d;
    d.remove_atoms(&marks.iter().copied().collect());
    let hs: Vec<usize> = (0..d.atoms.len()).map(|a| d.implicit_h(a).max(0) as usize).collect();
    if on.iter().any(|(&a, &k)| hs[a] < k) {
        return None;
    }
    let classes = crate::multiplic::atom_classes(&d);
    let bearing: Vec<usize> = (0..d.atoms.len()).filter(|&a| hs[a] > 0).collect();
    let sign = |m: &HashMap<usize, usize>| {
        let mut v: Vec<(u64, usize)> = m.iter().map(|(&a, &k)| (classes[a], k)).collect();
        v.sort();
        v
    };
    let full = on.iter().all(|(&a, &k)| hs[a] == k);
    let all = full && on.len() == bearing.len();
    let alone = n == 1 && bearing.iter().all(|&a| classes[a] == classes[bearing[0]]);
    let mut sets = natural_sets(&d, &hs, &classes, n).unwrap_or_default();
    sets.sort_by_key(sign);
    sets.dedup_by_key(|m| sign(m));
    let one = matches!(&sets[..], [m] if sign(m) == sign(&on));
    if all || alone || one {
        return None;
    }
    // Right before the group or the parent it belongs to: the hydrogen atoms of one carbon
    // atom, "(²H₂)methyl", or all of a group, "(²H₅)ethyl".
    if !of_all {
        let carbons: Vec<usize> = bearing.iter().copied().filter(|&a| d.atoms[a].el == 6).collect();
        let methyl = on.len() == 1 && (bare.to_ascii_lowercase().starts_with("meth") || carbons.len() == 1);
        let out: usize = on.keys().map(|&a| d.neighbors(a).into_iter().filter(|x| !on.contains_key(x) && d.atoms[*x].el != 1).count()).sum();
        if methyl || full && out == 1 || on.keys().all(|&a| d.atoms[a].el != 6) {
            return None;
        }
    }
    Some(First::Refused)
}

/// "N,N,N-trimethyl(¹³C₂)hexadecan-1-aminium", "(¹³C)octadecyl(triphenyl)…": labelled carbon
/// atoms of a chain that has more of them, without their numbers.
fn carbon_without_place(name: &str) -> bool {
    let low = name.to_lowercase();
    ["¹³c", "¹⁴c", "¹¹c", "13c", "14c", "11c"].iter().any(|m| {
        low.match_indices(m).any(|(k, _)| {
            if !low[..k].ends_with(['(', '[']) {
                return false;
            }
            let tail = &low[k + m.len()..];
            let Some(end) = tail.find([')', ']']) else { return false };
            let digit = |c: char| "₀₁₂₃₄₅₆₇₈₉".chars().position(|x| x == c).or(c.to_digit(10).map(|d| d as usize));
            let count: Option<Vec<usize>> = tail[..end].chars().map(digit).collect();
            let Some(count) = count else { return false };
            let n = if count.is_empty() { 1 } else { count.iter().fold(0, |a, d| a * 10 + d) };
            // (The two atoms of ethane are alike; two methyl groups may be anywhere.)
            let rest = &tail[end + 1..];
            chain_atoms(rest).is_some_and(|c| c > n && (c > 2 || rest.starts_with("di")))
        })
    })
}

/// The carbon atoms of the chain a name begins with, "hexadecyl…", "hexadecan-1-…", "dimethyl…".
fn chain_atoms(low: &str) -> Option<usize> {
    const STEMS: [(&str, usize); 22] = [
        ("meth", 1), ("eth", 2), ("prop", 3), ("but", 4), ("pent", 5), ("hex", 6), ("hept", 7), ("oct", 8), ("non", 9), ("dec", 10), ("undec", 11),
        ("dodec", 12), ("tridec", 13), ("tetradec", 14), ("pentadec", 15), ("hexadec", 16), ("heptadec", 17), ("octadec", 18), ("nonadec", 19), ("icos", 20), ("docos", 22), ("cet", 16),
    ];
    let chain = |t: &str| STEMS.iter().filter(|s| t.strip_prefix(s.0).is_some_and(|r| r.starts_with("yl") && !r.starts_with("yle") || r.starts_with("an") && s.1 > 2)).map(|s| s.1).max();
    chain(low).or_else(|| [("di", 2), ("tri", 3), ("tetra", 4)].into_iter().find_map(|(m, k)| low.strip_prefix(m).and_then(chain).map(|c| c * k)))
}

/// "hexadecan-1-aminium-d3 chloride": the label of an ion or of a base with its acid, which has
/// to be as clear as that of the compound alone.
fn label_of_an_ion(name: &str, reader: Reader) -> Option<First> {
    let (front, _) = name.split_once(' ')?;
    let digits = front.len() - front.trim_end_matches(|c: char| c.is_ascii_digit()).len();
    if !front[..front.len() - digits].ends_with("-d") || name.contains('²') {
        return None;
    }
    match labelled(front, reader)? {
        First::Refused => Some(First::Refused),
        First::Drawn(one) => {
            let whole = formats::expand_labels(&reader(name)?);
            let same = whole.fragments().iter().any(|f| {
                let part = whole.extract(&crate::doc::Selection { atoms: f.iter().copied().collect(), ..Default::default() });
                crate::names::same_structure(&part, &one)
            });
            (!same).then_some(First::Refused)
        }
        _ => None,
    }
}

/// The SMILES of a drawing, the drawing read from it, whose atoms stand in the order of the
/// text, and the hydrogen atoms on each of them.
fn plain(d: &Doc) -> Option<(String, Doc, Vec<usize>)> {
    let s = formats::write_smiles_stereo(&formats::expand_labels(d));
    let d = formats::parse_smiles(&s).ok()?;
    let hs = (0..d.atoms.len()).map(|a| d.implicit_h(a).max(0) as usize).collect();
    Some((s, d, hs))
}

/// The sets of `n` hydrogen atoms a name without numbers can mean: all on carbon, all on other
/// atoms, those of a ring, those of the chains, those of one kind, of one atom. None where as
/// many atoms of one kind could have one each.
fn natural_sets(d: &Doc, hs: &[usize], classes: &[u64], n: usize) -> Option<Vec<HashMap<usize, usize>>> {
    let in_ring: Vec<bool> = (0..d.atoms.len()).map(|a| crate::iupac::atom_in_ring(d, a)).collect();
    let set = |f: &dyn Fn(usize) -> bool| -> HashMap<usize, usize> { (0..d.atoms.len()).filter(|&a| hs[a] > 0 && f(a)).map(|a| (a, hs[a])).collect() };
    let carbon = |a: usize| d.atoms[a].el == 6;
    let mut sets = vec![set(&|a| carbon(a)), set(&|a| !carbon(a)), set(&|a| carbon(a) && in_ring[a]), set(&|a| carbon(a) && !in_ring[a])];
    // (Glycine has an amino and a methylene group: its two atoms can be either's.)
    sets.extend((0..d.atoms.len()).filter(|&a| !carbon(a) && hs[a] > 0).map(|a| HashMap::from([(a, hs[a])])));
    // Each ring system, with bonds of rings between its atoms.
    let mut system = vec![usize::MAX; d.atoms.len()];
    for s in 0..d.atoms.len() {
        if !in_ring[s] || system[s] != usize::MAX {
            continue;
        }
        let mut todo = vec![s];
        while let Some(a) = todo.pop() {
            if std::mem::replace(&mut system[a], s) == s {
                continue;
            }
            todo.extend(d.neighbors(a).into_iter().filter(|&b| in_ring[b] && system[b] == usize::MAX && joined_twice(d, a, b)));
        }
        sets.push(set(&|a| carbon(a) && system[a] == s));
    }
    let mut kinds: Vec<u64> = classes.to_vec();
    kinds.sort();
    kinds.dedup();
    for k in kinds {
        let these: Vec<usize> = (0..d.atoms.len()).filter(|&a| classes[a] == k && carbon(a) && !in_ring[a] && hs[a] > 0).collect();
        if these.is_empty() {
            continue;
        }
        if these.len() == n && hs[these[0]] > 1 {
            return Some(Vec::new());
        }
        sets.push(these.iter().map(|&a| (a, hs[a])).collect());
        if hs[these[0]] > 1 {
            sets.push(HashMap::from([(these[0], hs[these[0]])]));
        }
    }
    Some(sets.into_iter().filter(|m| m.values().sum::<usize>() == n).collect())
}

/// Whether two joined atoms are also joined another way round: their bond is in a ring.
fn joined_twice(d: &Doc, a: usize, b: usize) -> bool {
    let mut seen = vec![false; d.atoms.len()];
    seen[a] = true;
    let mut todo: Vec<usize> = d.neighbors(a).into_iter().filter(|&x| x != b).collect();
    while let Some(x) = todo.pop() {
        if x == b {
            return true;
        }
        if !std::mem::replace(&mut seen[x], true) {
            todo.extend(d.neighbors(x));
        }
    }
    false
}

/// The compound with deuterium in place of hydrogen atoms: `at` counts them for the atoms in
/// the order of the SMILES. Each goes where the hydrogen atom stood in the order of a
/// stereocentre's neighbours, right after the atom before it.
fn with_deuterium(smiles: &str, at: &HashMap<usize, usize>) -> Option<Doc> {
    let (mut out, mut tail) = (String::new(), String::new());
    let (mut k, mut atom, mut ring) = (0, 0, 50);
    let mut marks = |n: usize| -> Option<String> {
        let mut t = String::new();
        for _ in 0..n {
            t.push_str(&format!("%{ring}"));
            tail.push_str(&format!(".[2H]%{ring}"));
            ring += 1;
        }
        (ring <= 100).then_some(t)
    };
    while k < smiles.len() {
        let rest = &smiles[k..];
        let c = rest.chars().next()?;
        if c == '[' {
            let end = rest.find(']')?;
            let inner = &rest[1..end];
            match at.get(&atom) {
                Some(&n) => {
                    // The count of hydrogen atoms after the symbol and the marks of a centre.
                    let h = inner.char_indices().skip(1).find(|(i, c)| *c == 'H' && inner[..*i].ends_with(|x: char| x.is_ascii_alphabetic() || x == '@')).map(|x| x.0)?;
                    let digits = inner[h + 1..].len() - inner[h + 1..].trim_start_matches(|c: char| c.is_ascii_digit()).len();
                    let have: usize = if digits == 0 { 1 } else { inner[h + 1..h + 1 + digits].parse().ok()? };
                    let left = have.checked_sub(n)?;
                    let kept = match left {
                        0 => String::new(),
                        1 => "H".to_string(),
                        l => format!("H{l}"),
                    };
                    out.push_str(&format!("[{}{kept}{}]", &inner[..h], &inner[h + 1 + digits..]));
                    out.push_str(&marks(n)?);
                }
                None => out.push_str(&rest[..=end]),
            }
            atom += 1;
            k += end + 1;
        } else if c.is_ascii_alphabetic() || c == '*' {
            let len = if rest.starts_with("Cl") || rest.starts_with("Br") { 2 } else { 1 };
            out.push_str(&rest[..len]);
            if let Some(&n) = at.get(&atom) {
                out.push_str(&marks(n)?);
            }
            atom += 1;
            k += len;
        } else {
            out.push(c);
            k += c.len_utf8();
        }
    }
    formats::parse_smiles(&format!("{out}{tail}")).ok()
}

/// PubChem's word for deuterium as a group, "trideuterio(deuteriooxy)methane", "2-deuterio-
/// pyridine": read with a halogen in its place, which is then the hydrogen isotope. A letter of
/// configuration that would change with it leaves the name unread.
fn deuterio(name: &str, reader: Reader) -> Option<First> {
    let low = name.to_ascii_lowercase();
    // "deuterio acetate": the acid with deuterium on oxygen.
    if let Some(acid) = low.strip_prefix("deuterio ").and_then(|a| a.strip_suffix("ate")) {
        if acid.contains(' ') || acid.contains("deuterio") {
            return Some(First::Refused);
        }
        let start = "deuterio ".len();
        return labelled(&format!("{}ic acid-d", &name[start..start + acid.len()]), reader);
    }
    let (word, el) = [("fluoro", 9u8), ("chloro", 17), ("bromo", 35), ("iodo", 53)].into_iter().find(|w| !low.contains(&w.0[..w.0.len() - 1]))?;
    let twin = name.replace("deuterio", word).replace("Deuterio", word);
    // (Without a number they are on the first atom, as "(²H₃)ethane" has them.)
    let mut d = formats::expand_labels(&crate::iupac::with_first_places(|| reader(&twin).or_else(|| crate::readmore::read(&twin, reader)))?);
    let before = crate::cip::descriptors(&d);
    for a in &mut d.atoms {
        if a.el == el {
            a.el = 1;
            a.isotope = 2;
        }
    }
    let after = crate::cip::descriptors(&d);
    if parts(name).is_some_and(|p| p.is_empty()) || before.centres != after.centres || before.bonds != after.bonds {
        return Some(First::Refused);
    }
    Some(First::Drawn(d))
}
