use super::*;
use crate::{cdx, formats};

fn drawn(name: &str) -> Doc {
    names::typed_name(name).unwrap_or_else(|open| panic!("{name} is not drawn (open: {open})"))
}

fn count(d: &Doc) -> usize {
    compounds(d, 200).unwrap_or_else(|| panic!("no compounds")).len()
}

/// The compounds of two drawings are the same ones.
fn same(a: &Doc, b: &Doc) -> bool {
    let (Some(x), Some(y)) = (compounds(a, 200), compounds(b, 200)) else { return false };
    x.len() == y.len() && x.iter().all(|p| y.iter().any(|q| names::same_structure(p, q)))
}

fn name(d: &Doc) -> Option<String> {
    names::structure_names(d).0
}

/// A ring of `n` atoms with its middle at the origin, double bonds from the first atom on where
/// `aromatic`.
fn ring(n: usize, aromatic: bool) -> Doc {
    let mut d = Doc::default();
    let r = BOND_LEN / (2.0 * (std::f32::consts::PI / n as f32).sin());
    for k in 0..n {
        let t = std::f32::consts::TAU * k as f32 / n as f32 - std::f32::consts::FRAC_PI_2;
        d.add_atom(egui::pos2(r * t.cos(), r * t.sin()), elements::C);
    }
    for k in 0..n {
        d.add_bond(k, (k + 1) % n, if aromatic && k % 2 == 0 { 2 } else { 1 }, crate::doc::Stereo::None);
    }
    d
}

/// The same with an asterisk in it and a bond from there to a group.
fn ring_with(n: usize, aromatic: bool, el: u8) -> Doc {
    let mut d = ring(n, aromatic);
    let i = add(&mut d, &BTreeSet::new()).ok().expect("a point");
    let q = way_out(&d, i, &[]).unwrap();
    let j = d.add_atom(q, el);
    d.add_bond(i, j, 1, crate::doc::Stereo::None);
    d
}

#[test]
fn a_name_without_numbers_is_drawn_with_open_places() {
    for (n, k, open) in [
        ("chlorobenzoic acid", 3, 1),
        ("Chlorobenzoic acid", 3, 1),
        ("bromo(iodo)benzoic acid", 10, 2),
        ("dibromobenzene", 3, 1),
        ("tribromobenzene", 3, 2),
        ("bromonaphthalene", 2, 1),
        ("bromo-2-methoxybenzoic acid", 4, 1),
        ("2-iodo(chloro)-4-methylphenol", 3, 1),
        ("ethyl fluorobenzoate", 3, 1),
        ("ethylfluorobenzoate", 3, 1),
        ("sodium nitrobenzoate", 3, 1),
        ("N-(iodophenyl)propanamide", 3, 1),
        ("N-iodophenylpropanamide", 3, 1),
        ("N-(bromophenyl)pyridinecarboxamide", 9, 2),
        ("quinolinecarbonitrile", 7, 1),
        ("pyridinedicarboxylic acid", 6, 2),
        ("cyclopentanediol", 3, 1),
        ("bromothiophenol", 3, 1),
        ("bromocyclopentene", 3, 1),
        ("cresol", 3, 1),
        ("bromocresol", 10, 2),
        ("naphthoic acid", 2, 1),
        ("N-tolylpropanamide", 3, 1),
        ("propyl pyridyl sulfide", 3, 1),
        ("bis(bromophenyl)methane", 6, 2),
        ("oxydianiline", 6, 2),
        ("nitrophenylacetic acid", 3, 1),
        ("(dibromophenyl)methanol", 6, 2),
        ("(dibromothiazolyl)methanol", 3, 3),
        ("(chloroindolyl)methanol", 42, 2),
        ("2-ethylnitroimidazole", 2, 1),
        // Old names, and groups that stand on the ring though they could stand elsewhere.
        ("tolylpyridine", 9, 2),
        ("ditolyl ether", 6, 2),
        ("cresyl acetate", 3, 1),
        ("iodophenylalanine methyl ester", 3, 1),
        ("bromophenoxyacetic acid", 3, 1),
        ("methylphenoxyacetic acid", 3, 1),
        ("bromophenoxyethanol", 3, 1),
        ("hydroxymethoxybenzaldehyde", 10, 2),
        ("vinylaniline", 3, 1),
        ("bromomaleimide", 2, 1),
        // Two chains side by side are two groups; one atom before "ethyl" is on its end.
        ("butylmethylphenol", 10, 2),
        ("methylpropylbenzene", 3, 1),
        ("allylmethoxyphenol", 10, 2),
        ("tert-butylmethylphenol", 10, 2),
        ("bromoethylpyridine", 3, 1),
        ("cyclopentylmethylphenol", 3, 1),
        // Parents under usual names.
        ("iodovanillin", 3, 1),
        ("bromocatechol", 2, 1),
        ("di-tert-butylresorcinol", 4, 2),
        ("iododiphenylamine", 3, 1),
        ("methylenediphenyl diisocyanate", 6, 2),
        ("octylmethoxybenzoate", 3, 1),
        // Beside a number or a descriptor.
        ("2-bromopyridinecarboxylic acid", 4, 1),
        ("(2S)-2-amino-3-(iodophenyl)propanoic acid", 3, 1),
        ("(E)-3-(bromophenyl)prop-2-enoic acid", 3, 1),
        ("бромбензойная кислота", 3, 1),
    ] {
        let Ok(d) = names::typed_name(n) else { panic!("{n} is not read") };
        assert_eq!((count(&d), opens(&d).len()), (k, open), "{n}: {}", formats::write_smiles_stereo(&d));
        // Each bond ends inside a ring, and its group stands outside all of them.
        let rings = chem::sssr(&d);
        for o in opens(&d) {
            assert!(home(&d, &rings, d.atoms[o.point].pos).is_some(), "{n}: the bond does not end in a ring");
            assert!(home(&d, &rings, d.atoms[o.group].pos).is_none(), "{n}: the group is in a ring");
            // What the drawing says needs no list.
            assert!(listed(&d, o.point).is_none(), "{n}");
        }
    }
}

#[test]
fn a_name_that_says_its_places_is_drawn_as_before() {
    for n in [
        "bromobenzene",
        "3-bromobenzoic acid",
        "bromocyclopentane",
        "hexafluorobenzene",
        "4-ethylbenzenesulfonamide",
        "N-ethyl-3-methylbenzenesulfonamide",
        "chloro(phenyl)methanol",
        "diphenylacetic acid",
        "dimethylphenylsilane",
        "N-phenylaniline",
        "N-bromosuccinimide",
        "acetylphenylalanine",
        "pentanol",
        "bromopropane",
        "caffeine",
        "trinitrotoluene",
        "[(1S)-1-bromopropyl]benzene",
        "ethyl-4-nitrobenzoate",
        "propanoylproline",
        "ethyl propanoylprolinate",
        "phenylmaleimide",
        "trifluoromethoxybenzene",
        "methylphenylacetic acid",
        "4-ethoxybenzenesulfonyl chloride",
        "(E)-4-(2-phenylethenyl)benzenesulfonamide",
        "bromomethyl[1,4'-bipiperidine]-1'-carboxylate",
        // The groups of a ring cation are on nitrogen.
        "dodecylpyridinium chloride",
        "hexylmethylimidazolium bromide",
        "ethylmethylpiperidinium iodide",
        "methylenedibenzene-4,1-diyl diisocyanate",
        "methylenedicyclohexane-4,1-diyl diisocyanate",
        "(4-bromobenzyl)pyridinium chloride",
        "phenacylpyridinium chloride",
        // Every place of both rings is taken.
        "1,1'-oxybis(pentafluorobenzene)",
        "4,4'-oxybis(tetrafluoropyridine)",
        "1,1'-methylenebis(pentachlorobenzene)",
    ] {
        let d = drawn(n);
        assert!(!any(&d), "{n}");
        let before = names::name_to_structure_copied(n).unwrap();
        assert!(names::same_structure(&d, &before), "{n}");
    }
    // One place only, or the first: names with no other reading.
    for (n, smiles) in [("4-bromonitrobenzene", "Brc1ccc(cc1)[N+](=O)[O-]"), ("bromo-4-nitrobenzene", "Brc1ccc(cc1)[N+](=O)[O-]"), ("pentafluorobenzene", "Fc1cc(F)c(F)c(F)c1F"), ("trichloroethylbenzene", "ClC(Cl)(Cl)Cc1ccccc1")] {
        let d = drawn(n);
        assert!(!any(&d) && names::same_structure(&d, &formats::parse_smiles(smiles).unwrap()), "{n}");
    }
}

#[test]
fn places_on_a_ring_and_a_chain_are_no_drawing() {
    // (On the ring or on the nitrogen atom: "dimethylaniline".)
    for n in ["bromoacetophenone", "dibromobiphenyl", "dimethylaniline", "ethylbenzamide"] {
        assert_eq!(names::typed_name(n).err(), Some(true), "{n}");
    }
    assert_eq!(names::typed_name("bromoxyzene").err(), Some(false));
}

#[test]
fn a_drawing_with_open_places_is_named_without_their_numbers() {
    for (smiles, n) in [
        ("OC(=O)c1ccccc1.*Br |m:9:4.5.6.7.8|", "bromobenzoic acid"),
        ("OC(=O)c1ccccc1.*Br.*I |m:9:4.5.6.7.8,11:4.5.6.7.8|", "bromo(iodo)benzoic acid"),
        ("c1ccccc1.*Br.*I |m:6:0.1.2.3.4.5,8:0.1.2.3.4.5|", "bromo(iodo)benzene"),
        ("c1ccncc1.*C(=O)O |m:6:0.1.2.4.5|", "pyridinecarboxylic acid"),
        ("CC(=O)Nc1ccccc1.*I |m:10:5.6.7.8.9|", "N-(iodophenyl)acetamide"),
        ("CCC(=O)OCc1ccccc1.*Br |m:12:7.8.9.10.11|", "(bromophenyl)methyl propanoate"),
        ("OC(=O)[C@@H](N)Cc1ccccc1.*I |m:12:7.8.9.10.11|", "(2S)-2-amino-3-(iodophenyl)propanoic acid"),
        ("[Na+].[O-]C(=O)c1ccccc1.*Br |m:10:5.6.7.8.9|", "sodium bromobenzoate"),
        ("C(c1ccccc1)c1ccccc1.*O.*O |m:13:2.3.4.5.6,15:8.9.10.11.12|", "methylenediphenol"),
        ("O=C1CCCC1.*Br |m:6:2.3.4.5|", "bromocyclopentanone"),
        ("O(c1ccccc1)c1ccccc1.*C.*C |m:13:2.3.4.5.6,15:8.9.10.11.12|", "oxybis(methylbenzene)"),
        // ("Methylaniline" might have its group on the nitrogen atom.)
        ("Nc1ccccc1.*C |m:7:2.3.4.5.6|", "2-, 3- or 4-methylaniline"),
        // Places the short name does not say.
        ("OC(=O)c1cccc2ccccc12.*Br |m:13:8.9.10.11|", "5-, 6-, 7- or 8-bromonaphthalene-1-carboxylic acid"),
        // One compound only.
        ("Cc1ccc(C)cc1.*Br |m:8:2.3.6.7|", "2-bromo-1,4-dimethylbenzene"),
    ] {
        let d = formats::parse_smiles(smiles).unwrap();
        assert_eq!(name(&d).as_deref(), Some(n), "{smiles}");
        // And read back the name means the same compounds.
        if !n.contains(" or ") && !n.starts_with("2-bromo-1") {
            assert!(same(&drawn(n), &d), "{n}");
        }
    }
    // Groups written as labels count as their atoms.
    let mut typed = ring_with(6, true, 17);
    for (k, label) in [(1usize, "COOH"), (3, "OMe")] {
        let p = typed.atoms[k].pos;
        let j = typed.add_atom(p + p.to_vec2().normalized() * BOND_LEN, elements::C);
        typed.atoms[j].label = Some(label.into());
        typed.add_bond(k, j, 1, crate::doc::Stereo::None);
        crate::labels::settle(&mut typed, j);
        if k == 1 {
            assert_eq!(name(&typed).as_deref(), Some("chlorobenzoic acid"));
        }
    }
    assert_eq!(name(&typed).as_deref(), Some("chloro-3-methoxybenzoic acid"));
    // In Russian, with the list of places too.
    let ru = |s: &str| crate::localname::names(crate::localname::grammar("ru"), || names::structure_names(&formats::parse_smiles(s).unwrap())).0;
    assert_eq!(ru("OC(=O)c1ccccc1.*Br |m:9:4.5.6.7.8|").as_deref(), Some("бромбензойная кислота"));
    assert_eq!(ru("OC(=O)c1cccc2ccccc12.*Br |m:13:8.9.10.11|").as_deref(), Some("5-, 6-, 7- или 8-бромнафталин-1-карбоновая кислота"));
}

#[test]
fn open_places_are_kept_in_files() {
    for n in ["bromobenzoic acid", "bromo(iodo)benzoic acid", "bromonaphthalene", "N-(bromophenyl)pyridinecarboxamide", "sodium nitrobenzoate", "bis(bromophenyl)methane", "chloro[(1R)-1-bromopropyl]benzene"] {
        let d = drawn(n);
        let k = opens(&d).len();
        let check = |what: &str, r: Result<Doc, String>| {
            let r = r.unwrap_or_else(|e| panic!("{n} as {what}: {e}"));
            assert_eq!(opens(&r).len(), k, "{n} as {what}");
            assert!(same(&d, &r), "{n} as {what}: {}", formats::write_smiles_stereo(&r));
        };
        check("CDX", cdx::read_cdx(&cdx::write_cdx(&d)));
        check("CDXML", cdx::read_cdxml(&cdx::write_cdxml(&d)));
        check("SMILES", formats::parse_smiles(&formats::write_smiles_stereo(&d)));
        check("molfile", formats::read_molfile(&formats::write_molfile_v2000(&d, "")));
        check("molfile V3000", formats::read_molfile(&formats::write_molfile_v3000(&d, "")));
        check("SDF", formats::read_sdf(&formats::write_sdf(&d)));
    }
    // On both sides of a reaction.
    let mut reaction = drawn("bromobenzoic acid");
    let x = reaction.bounds_of(None).unwrap().max.x;
    reaction.arrows.push(crate::doc::Arrow { from: egui::pos2(x + 20.0, 0.0), to: egui::pos2(x + 100.0, 0.0), kind: crate::doc::ArrowKind::Reaction, color: None, extra: None, style: Default::default(), grouped: 0 });
    let product = drawn("ethyl bromobenzoate");
    let by = x + 120.0 - product.bounds_of(None).unwrap().min.x;
    reaction.merge(&product, vec2(by, 0.0));
    for text in [formats::write_rxn_v2000(&reaction), formats::write_rxn_v3000(&reaction)] {
        let r = formats::read_rxn(&text).unwrap();
        assert_eq!((opens(&r).len(), r.arrows.len()), (2, 1));
        assert!(same(&reaction, &r), "{}", formats::write_smiles_stereo(&r));
    }
    // A choice of places that the drawing does not show stays one.
    let some = formats::parse_smiles("OC(=O)c1ccccc1.*Br |m:9:4.6|").unwrap();
    assert_eq!(count(&some), 2);
    for r in [cdx::read_cdx(&cdx::write_cdx(&some)), cdx::read_cdxml(&cdx::write_cdxml(&some)), formats::read_molfile(&formats::write_molfile_v2000(&some, ""))] {
        assert!(same(&some, &r.unwrap()));
    }
}

#[test]
fn an_asterisk_is_put_into_a_selected_ring() {
    // The only ring of the drawing, or the selected one.
    let mut d = ring(6, true);
    let i = add(&mut d, &BTreeSet::new()).ok().unwrap();
    assert!(d.atoms[i].pos.to_vec2().length() < 0.5, "not in the middle: {:?}", d.atoms[i].pos);
    assert_eq!(places(&d, i).len(), 6);
    // Its bond leaves the ring through the middle of a side.
    let q = way_out(&d, i, &[]).unwrap();
    let t = q.to_vec2().angle().to_degrees();
    assert!(((t / 60.0).round() * 60.0 - t).abs() < 1.0, "{t}");
    // Some atoms of a ring: the group is on one of those.
    let mut some = ring(6, true);
    let i = add(&mut some, &BTreeSet::from([1, 2, 3])).ok().unwrap();
    assert_eq!(places(&some, i), [1, 2, 3]);
    // One atom, or two rings apart, are no ring.
    let mut two = ring(6, true);
    two.merge(&ring(5, false), vec2(200.0, 0.0));
    assert!(matches!(add(&mut two.clone(), &BTreeSet::from([0])), Err(No::Ring)));
    assert!(matches!(add(&mut two.clone(), &(0..11).collect()), Err(No::Several)));
    assert!(add(&mut two, &(6..11).collect()).is_ok_and(|i| i == 11));
    // No hydrogen left to replace.
    let mut full = drawn("hexafluorobenzene");
    let atoms = chem::sssr(&full)[0].iter().copied().collect();
    assert!(matches!(add(&mut full, &atoms), Err(No::Hydrogen)));
}

#[test]
fn a_chain_from_an_asterisk_turns_off_beyond_the_ring() {
    let mut d = ring(6, true);
    let i = add(&mut d, &BTreeSet::new()).ok().unwrap();
    let from = d.atoms[i].pos;
    for (fixed, x, y) in [(true, 95.0, 20.0), (true, 95.0, -20.0), (true, 90.0, 0.0), (true, 60.0, 60.0), (false, 95.0, 30.0), (false, 90.0, -3.0), (true, -90.0, 10.0), (true, 10.0, 90.0)] {
        let pts = chain(&d, i, from + vec2(x, y), fixed).unwrap();
        assert!(pts.len() >= 2, "{x} {y}");
        let all: Vec<Pos2> = std::iter::once(from).chain(pts.iter().copied()).collect();
        for w in all.windows(3) {
            let (a, b) = ((w[0] - w[1]).normalized(), (w[2] - w[1]).normalized());
            let angle = a.dot(b).clamp(-1.0, 1.0).acos().to_degrees();
            assert!(if fixed { (angle - 120.0).abs() < 1.0 } else { (85.0..=155.0).contains(&angle) }, "{fixed} {x} {y}: {angle}");
        }
        for w in pts.windows(2) {
            assert!(((w[1] - w[0]).length() - BOND_LEN).abs() < 0.1, "{x} {y}");
        }
    }
}

#[test]
fn what_is_drawn_from_an_asterisk_is_on_any_atom_of_the_ring() {
    let d = ring_with(6, true, 17);
    assert_eq!(count(&d), 1);
    assert!(names::same_structure(&settled(&d).0, &drawn("chlorobenzene")));
    // A second one makes the three isomers; a third bond from an asterisk in use is independent.
    let mut d2 = d.clone();
    let p = (0..d2.atoms.len()).find(|&i| is_point(&d2, i)).unwrap();
    let p2 = start(&mut d2, p);
    assert_ne!(p, p2);
    let q = way_out(&d2, p2, &[]).unwrap();
    let j = d2.add_atom(q, 35);
    d2.add_bond(p2, j, 1, crate::doc::Stereo::None);
    assert_eq!(count(&d2), 3);
    // Formula and mass are those of the compounds.
    let all: Vec<usize> = (0..d2.atoms.len()).collect();
    let one = drawn("1-bromo-3-chlorobenzene");
    let (f, c) = chem::atoms_formula(&d2, &all);
    let (g, _) = chem::atoms_formula(&one, &(0..one.atoms.len()).collect::<Vec<_>>());
    assert_eq!((chem::formula_string(&f, c), c), (chem::formula_string(&g, 0), 0));
    assert_eq!(d2.fragments().len(), 1, "the groups belong to the ring");
    // Where every hydrogen is taken there is no place, and the drawing is marked.
    let mut none = drawn("hexafluorobenzene");
    let c = chem::centroid(&none, &chem::sssr(&none)[0]);
    let i = none.add_atom(c, 0);
    none.atoms[i].label = Some("*".into());
    none.atoms[i].among = Some(Box::default());
    let j = none.add_atom(c + vec2(BOND_LEN * 1.7, 0.0), 17);
    none.add_bond(i, j, 1, crate::doc::Stereo::None);
    assert_eq!(placeless(&none, &(0..none.atoms.len()).collect()), 1);
    assert!(name(&none).is_none());
}

#[test]
fn open_places_follow_their_ring() {
    let d = drawn("bromo(iodo)benzoic acid");
    let ring_atoms: BTreeSet<usize> = chem::sssr(&d)[0].iter().copied().collect();
    // Moved with the ring alone, the points go along.
    let mut moved = d.clone();
    let sel = Selection { atoms: ring_atoms.clone(), ..Default::default() };
    moved.translate(&sel, vec2(300.0, 40.0));
    assert!(same(&d, &moved) && opens(&moved).iter().all(|o| o.places.len() == 5));
    // Clean Up leaves the bonds crossing sides of the ring.
    let mut clean = d.clone();
    for (k, a) in clean.atoms.iter_mut().enumerate() {
        a.pos += vec2((k as f32 * 1.7).sin() * 3.0, (k as f32 * 2.3).cos() * 3.0);
    }
    let all: Vec<usize> = (0..clean.atoms.len()).collect();
    chem::clean(&mut clean, &all);
    assert!(same(&d, &clean));
    let rings = chem::sssr(&clean);
    for o in opens(&clean) {
        assert!(home(&clean, &rings, clean.atoms[o.point].pos).is_some());
        assert!(home(&clean, &rings, clean.atoms[o.group].pos).is_none());
    }
    // An atom of the ring that has got a group of its own is no place any more.
    let mut fewer = d.clone();
    let free = opens(&d)[0].places[0];
    let j = fewer.add_atom(fewer.atoms[free].pos + vec2(0.0, 30.0), 9);
    fewer.add_bond(free, j, 1, crate::doc::Stereo::None);
    assert!(opens(&fewer).iter().all(|o| o.places.len() == 4 && !o.places.contains(&free)));
    // Atoms taken away: the lists and the numbers of the rest stay right.
    let mut less = formats::parse_smiles("OC(=O)c1ccccc1.*Br |m:9:4.6|").unwrap();
    less.remove_atoms(&HashSet::from([0, 1, 2]));
    assert_eq!(count(&less), 1);
    assert!(names::same_structure(&settled(&less).0, &drawn("bromobenzene")));
}

#[test]
fn pictures_show_the_bond_across_the_side_of_the_ring() {
    let ctx = egui::Context::default();
    ctx.run_ui(Default::default(), |_| {}).textures_delta.clear();
    let lines = |d: &Doc| crate::render::to_svg(d, &ctx, false).matches("<line").count();
    let plain = lines(&ring(6, true));
    // The side it crosses is cut: one line more for a single bond, two for a double one.
    let d = ring_with(6, true, 6);
    let i = (0..d.atoms.len()).find(|&i| is_point(&d, i)).unwrap();
    let double = crossing(&d, &opens(&d), 0).len() + (1..6).map(|b| crossing(&d, &opens(&d), b).len()).sum::<usize>();
    assert_eq!(double, 1, "one side is crossed");
    assert!((plain + 2..=plain + 3).contains(&lines(&d)), "{} {}", plain, lines(&d));
    assert!(hidden(&d, i));
    // Without a bond the asterisk is there.
    let mut star = ring(6, true);
    let i = add(&mut star, &BTreeSet::new()).ok().unwrap();
    assert!(!hidden(&star, i) && lines(&star) > plain);
    // The other formats draw it as well.
    let (pdf, eps, emf) = (crate::export::to_pdf(&d, &ctx, false), crate::export::to_eps(&d, &ctx, false), crate::emf::to_emf(&d, &ctx, false, None));
    assert!(pdf.starts_with(b"%PDF") && eps.contains("lineto") | eps.contains(" l") && emf.len() > 200);
}

#[test]
fn hot_keys_on_an_asterisk_draw_the_bond() {
    let mut d = ring(6, true);
    let i = add(&mut d, &BTreeSet::new()).ok().unwrap();
    let j = crate::hotkeys::atom_key(&mut d, i, "l").unwrap().hotspot.unwrap();
    assert!(d.find_bond(i, j).is_some());
    assert_eq!(name(&d).as_deref(), Some("chlorobenzene"));
    // Another key on it: another group.
    let k = crate::hotkeys::atom_key(&mut d, i, "O").unwrap().hotspot.unwrap();
    assert!(d.find_bond(i, k).is_none() && d.degree(k) == 1);
    assert_eq!(name(&d).as_deref(), Some("chloro(methoxy)benzene"));
    let mut e = ring(6, true);
    let i = add(&mut e, &BTreeSet::new()).ok().unwrap();
    crate::hotkeys::atom_key(&mut e, i, "1").unwrap();
    assert_eq!(e.atoms.len(), 8);
    assert!(crate::hotkeys::atom_key(&mut e, i, "§").is_none());
}
